//! Split-block Bloom filters with exact endpoint exceptions for screen queries.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use crate::index::{AtPath, IndexError, OverflowFilter, SEED_HEADER_BYTES, SeedFile, bloom_place};
#[cfg(target_arch = "x86_64")]
use crate::index::{BLOOM_SALTS as SALTS, bloom_hash};
use crate::index::{LoadPlan, Location, Shard, ShardOptions};
use crate::seeds::{
    BlockScan, ExceptionTable, HASH_BATCH, KeyWidths, SeedScheme, Seeder, exception_slot,
};
use crate::storage::{LocalFile, ReadAt};
use rayon::prelude::*;
use std::os::unix::fs::FileExt;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::sync::atomic::{AtomicU32, AtomicU64, Ordering};

/// Bits of the filter per stored seed: about one false hit in 185 missing keys.
const BITS_PER_SEED: u64 = 12;

/// Bytes of one filter, about: the filter count is the next power of two that keeps them at most
/// this large.
const FILTER_BYTES: u64 = 64 << 20;

/// Filter files above this size draw a warning: filters are meant for indexes of small sequences.
/// The dense index of 853,462 plasmids (1.21 G seeds) needs 1.7 GiB.
pub const FILTER_WARNING_BYTES: u64 = 8 << 30;

/// Buckets read at once while a filter is built.
const CHUNK_BUCKETS: u32 = 4096;

/// Chunk size for single-pass filter preload so CRC-32 runs while bytes stay in L2/L3 cache.
const PRELOAD_CHUNK: usize = 2 << 20;

const EXTENSION: &str = "jamfilter";
const MAGIC: [u8; 8] = *b"JAMFILT1";
const VERSION: u32 = 3;
// The high byte of bits per seed was zero before the filters were partitioned by scheme.
const LAYOUT_AT: usize = 35;
const LAYOUT_TAG: u8 = 1;
/// Bytes of the file header; a copy of the seeds file header of the index follows, then the table
/// of filters (offset and CRC-32 of each, 16 bytes), then the filters, each on its own page, as
/// blocks of eight little-endian words.
const HEADER_BYTES: usize = 64;
/// Bytes of the seeds file header of the index: the size and CRC-32 of every section, the counts,
/// and its own CRC-32.
const INDEX_HEADER_BYTES: usize = SEED_HEADER_BYTES;
/// Where the table of filters starts.
const TABLE_AT: usize = HEADER_BYTES + INDEX_HEADER_BYTES;
const TABLE_ENTRY_BYTES: usize = 16;
const BLOCK_BYTES: usize = 32;
const PAGE: u64 = 4096;

/// Metadata validated while loading or preloading a filter mapping.
type MapMeta = (Layout, u64, bool, u32);

/// Split block Bloom filters: each key sets one bit in each of the eight words of one block of
/// the filter of its bucket range. They never miss a stored key.
pub struct KeyFilter {
    blocks: Blocks,
    layout: Layout,
    use_avx2: bool,
    scheme: SeedScheme,
    overflow: Arc<OverflowFilter>,
    exceptions: Vec<u64>,
    bits: Option<ExceptionBits>,
}

struct ExceptionBits {
    words: Vec<u32>,
    shift: u32,
}

impl ExceptionBits {
    fn build(scheme: SeedScheme, len: usize, key_at: impl Fn(usize) -> u64 + Sync) -> Option<Self> {
        if len == 0 {
            return None;
        }
        let bit_count = len
            .saturating_mul(16)
            .next_power_of_two()
            .clamp(65_536, 1 << 30);
        let word_count = bit_count / 32;
        let shift = 32 - bit_count.trailing_zeros();
        if len >= 4096 && rayon::current_thread_index().is_some() {
            let words = if word_count <= 32_768 {
                let empty = || vec![0u32; word_count];
                let fold = |mut local: Vec<u32>, index| {
                    let (left, right) = scheme.endpoint_orders(key_at(index));
                    let (word, bit) = exception_slot(left, right, shift);
                    local[word] |= bit;
                    local
                };
                let merge = |mut first: Vec<u32>, second: Vec<u32>| {
                    first.iter_mut().zip(second).for_each(|(a, b)| *a |= b);
                    first
                };
                (0..len)
                    .into_par_iter()
                    .fold(empty, fold)
                    .reduce(empty, merge)
            } else {
                let atomic: Vec<AtomicU32> = (0..word_count).map(|_| AtomicU32::new(0)).collect();
                (0..len).into_par_iter().for_each(|index| {
                    let (left, right) = scheme.endpoint_orders(key_at(index));
                    let (word, bit) = exception_slot(left, right, shift);
                    atomic[word].fetch_or(bit, Ordering::Relaxed);
                });
                atomic.into_iter().map(AtomicU32::into_inner).collect()
            };
            return Some(Self { words, shift });
        }
        let mut words = vec![0u32; word_count];
        for index in 0..len {
            let (left, right) = scheme.endpoint_orders(key_at(index));
            let (word, bit) = exception_slot(left, right, shift);
            words[word] |= bit;
        }
        Some(Self { words, shift })
    }

    fn table(&self) -> ExceptionTable<'_> {
        ExceptionTable::new(&self.words, self.shift)
    }
}

/// Detects whether this CPU supports AVX2 at runtime.
#[inline(always)]
fn has_avx2() -> bool {
    #[cfg(target_arch = "x86_64")]
    {
        std::arch::is_x86_feature_detected!("avx2")
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        false
    }
}

enum Blocks {
    /// The blocks of all filters, one filter after another.
    Built(Vec<[u32; 8]>),
    /// The filter file, mapped read-only, so processes share its pages.
    Mapped(memmap2::Mmap),
}

/// How the filters of a shard are cut and where they lie in the file.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct Layout {
    filters: u64,
    /// Blocks of each filter.
    blocks: u64,
    /// The key widths of the shard, by which keys are routed.
    widths: KeyWidths,
    /// Right shift of a main-tier and of an overflow-tier key that gives its filter.
    shifts: [u32; 2],
    /// Where the first filter starts in the file, and the bytes from one filter to the next.
    data_start: u64,
    stride: u64,
    file_bytes: u64,
}

impl Layout {
    /// The layout of the filters of a shard with `seeds` seeds, `bucket_bits` bucket bits and
    /// key widths `widths`; `None` when its sizes overflow.
    fn of(seeds: u64, bucket_bits: u32, widths: KeyWidths) -> Option<Self> {
        let total = seeds.checked_mul(BITS_PER_SEED)?.div_ceil(256).max(1);
        let wanted = total
            .checked_mul(BLOCK_BYTES as u64)?
            .div_ceil(FILTER_BYTES);
        // A key picks its filter by its top bits, so no tier may have fewer bits than that.
        let top_bits = match widths.overflow {
            0 => bucket_bits,
            overflow => bucket_bits.min(overflow),
        };
        let filters = wanted
            .checked_next_power_of_two()?
            .min(1u64.checked_shl(top_bits)?);
        let used = filters.trailing_zeros();
        let blocks = total.div_ceil(filters);
        let stride = blocks
            .checked_mul(BLOCK_BYTES as u64)?
            .checked_next_multiple_of(PAGE)?;
        let table = filters.checked_mul(TABLE_ENTRY_BYTES as u64)?;
        let data_start = table
            .checked_add(TABLE_AT as u64)?
            .checked_next_multiple_of(PAGE)?;
        let file_bytes = data_start.checked_add(filters.checked_mul(stride)?)?;
        Some(Self {
            filters,
            blocks,
            widths,
            shifts: [widths.main, widths.overflow].map(|bits| bits.saturating_sub(used)),
            data_start,
            stride,
            file_bytes,
        })
    }

    /// The layout of the filters of the shard with the seeds `seed_file`.
    fn of_shard(seed_file: &SeedFile, count: u64) -> Result<Self, IndexError> {
        Self::dimensions(identity(seed_file), seed_file.widths(), count)
    }

    fn dimensions(wanted: Identity, widths: KeyWidths, count: u64) -> Result<Self, IndexError> {
        let invalid = || IndexError::Input("invalid filter dimensions".into());
        let main = SeedFile::header_main(&wanted.index_header);
        let mut layout = Self::of(
            main.checked_sub(count).ok_or_else(invalid)?,
            wanted.bucket_bits,
            widths,
        )
        .ok_or_else(invalid)?;
        layout.file_bytes = layout
            .file_bytes
            .checked_add(count.checked_mul(8).ok_or_else(invalid)?)
            .ok_or_else(invalid)?;
        Ok(layout)
    }

    /// Capture routing once per probe loop. A shift of 64 only occurs with one filter,
    /// whose zero mask discards the wrapped shift's result.
    #[inline(always)]
    fn routing(self) -> impl Fn(u64) -> usize {
        let (shifts, widths, mask) = (self.shifts, self.widths, self.filters as usize - 1);
        move |key| {
            let shift = shifts[usize::from(widths.is_overflow(key))];
            (widths.payload(key).wrapping_shr(shift) as usize) & mask
        }
    }

    /// Where filter `filter` starts in the file.
    fn start(&self, filter: u64) -> u64 {
        self.data_start + filter * self.stride
    }
}

/// What a filter file must match: the shard it was built from, down to every byte of the header
/// of its seeds file, which holds the size and CRC-32 of every section.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct Identity {
    bucket_bits: u32,
    seeds: u64,
    index_header: [u8; INDEX_HEADER_BYTES],
}

impl KeyFilter {
    /// Partition main keys by anchor order and reuse the resident overflow filter.
    pub fn new(seed_file: &SeedFile) -> Result<Self, IndexError> {
        let scheme = seed_file.scheme()?;
        let exceptions = exceptions(seed_file, scheme)?;
        let layout = Layout::of_shard(seed_file, exceptions.len() as u64)?;
        let mut blocks = vec![[0; 8]; (layout.filters * layout.blocks) as usize];
        let build = |(filter, output): (usize, &mut [[u32; 8]])| {
            build_filter(seed_file, &layout, filter as u64, output, &exceptions)
        };
        let width = layout.blocks as usize;
        if rayon::current_thread_index().is_some() {
            blocks
                .par_chunks_mut(width)
                .enumerate()
                .try_for_each(build)?;
        } else {
            blocks.chunks_mut(width).enumerate().try_for_each(build)?;
        }
        Ok(Self {
            blocks: Blocks::Built(blocks),
            scheme,
            overflow: Arc::clone(&seed_file.overflow_filter),
            bits: ExceptionBits::build(scheme, exceptions.len(), |index| exceptions[index]),
            exceptions,
            layout,
            use_avx2: has_avx2(),
        })
    }

    /// The filter file of the index file `index` (`NAME.jam`): `NAME.jamfilter`. The filter is bound
    /// to the header of the seeds file as it was read when the shard was opened, never to the
    /// file at `index` now.
    pub fn path_of(index: &Path) -> PathBuf {
        index.with_extension(EXTENSION)
    }

    /// The size of the filter file of an index with the seeds `seed_file`.
    pub fn file_bytes(seed_file: &SeedFile) -> Result<u64, IndexError> {
        let keys = exceptions(seed_file, seed_file.scheme()?)?;
        Ok(Layout::of_shard(seed_file, keys.len() as u64)?.file_bytes)
    }

    /// Build and replace the filter file atomically so concurrent readers keep valid maps.
    /// Warn before writing more than `limit` bytes and return the final file path.
    pub fn write(
        index: &Path,
        seed_file: &SeedFile,
        limit: u64,
        warn: impl FnOnce(String),
    ) -> Result<PathBuf, IndexError> {
        let exceptions = exceptions(seed_file, seed_file.scheme()?)?;
        let layout = Layout::of_shard(seed_file, exceptions.len() as u64)?;
        if let Some(warning) = size_warning(layout.file_bytes, limit) {
            warn(warning);
        }
        let identity = identity(seed_file);
        let path = Self::path_of(index);
        let directory = match path.parent() {
            Some(parent) if !parent.as_os_str().is_empty() => parent,
            _ => Path::new("."),
        };
        let stage = tempfile::Builder::new()
            .prefix(&format!(".{EXTENSION}.partial-"))
            .tempdir_in(directory)?;
        let staged = stage.path().join("filter");
        let file = std::fs::File::create_new(&staged)?;
        file.set_len(layout.file_bytes)?;
        let write = |filter| {
            let mut blocks = vec![[0; 8]; layout.blocks as usize];
            build_filter(seed_file, &layout, filter, &mut blocks, &exceptions)?;
            #[cfg(target_endian = "big")]
            for word in blocks.iter_mut().flatten() {
                *word = word.to_le();
            }
            let bytes = bytemuck::cast_slice(&blocks);
            file.write_all_at(bytes, layout.start(filter))?;
            Ok::<_, IndexError>(crc32fast::hash(bytes))
        };
        let crcs = if rayon::current_thread_index().is_some() {
            (0..layout.filters)
                .into_par_iter()
                .map(write)
                .collect::<Result<Vec<_>, _>>()?
        } else {
            (0..layout.filters)
                .map(write)
                .collect::<Result<Vec<_>, _>>()?
        };
        #[cfg(target_endian = "big")]
        let exceptions: Vec<_> = exceptions.into_iter().map(u64::to_le).collect();
        let bytes = bytemuck::cast_slice(&exceptions);
        file.write_all_at(bytes, layout.start(layout.filters))?;
        file.write_all_at(&header(identity, &layout, &crcs, bytes), 0)?;
        file.sync_all()?;
        drop(file);
        std::fs::rename(&staged, &path)?;
        // The new name lasts only once the directory that holds it is on disk.
        std::fs::File::open(directory)?.sync_all()?;
        Ok(path)
    }

    /// Maps the filter file of the local index file `index`, whose seeds are `seed_file`, and
    /// checks every filter on all threads. Calls `warn` when the file is larger than `limit`
    /// bytes. `Ok(None)` when there is no filter file; an error names why it does not fit.
    pub fn open(
        index: &Path,
        seed_file: &SeedFile,
        limit: u64,
        warn: impl FnOnce(String),
    ) -> Result<Option<Self>, IndexError> {
        Self::open_with(index, seed_file, limit, 0, warn)
    }

    /// As [`Self::open`], preloading a CephFS filter file into huge-page anonymous RAM when it
    /// fits within `ram_budget` so screening avoids 4 KiB network faults and cache eviction.
    pub fn open_with(
        index: &Path,
        seed_file: &SeedFile,
        limit: u64,
        ram_budget: u64,
        warn: impl FnOnce(String),
    ) -> Result<Option<Self>, IndexError> {
        let wanted = identity(seed_file);
        let scheme = seed_file.scheme()?;
        let mut filter = Self::load(index, wanted, scheme, limit, ram_budget, warn)?;
        if let Some(filter) = &mut filter {
            filter.overflow = Arc::clone(&seed_file.overflow_filter);
        }
        Ok(filter)
    }

    pub(crate) fn open_shard(
        index: &Path,
        options: &ShardOptions,
    ) -> Result<(Shard, Result<Option<Self>, IndexError>), IndexError> {
        let location = Location::File(index.to_owned());
        let head = location.head()?;
        let scheme = head.manifest.parameters.scheme;
        let wanted = Identity {
            bucket_bits: head.manifest.parameters.bucket_bits.into(),
            seeds: head.manifest.stored_seeds,
            index_header: head.header,
        };
        let filter_path = Self::path_of(index);
        let filter_ram = LocalFile::open(&filter_path)
            .ok()
            .filter(|file| file.is_ceph() && file.size() > 0 && file.size() <= options.ram_budget)
            .map_or(0, |file| file.size());
        let tmpfs = LocalFile::open(index).is_ok_and(|file| file.is_tmpfs());
        let shard_budget = options.ram_budget.saturating_sub(filter_ram);
        let plan = LoadPlan::choose_for(&head, tmpfs, shard_budget, options.sketch_only);
        let budget = options.ram_budget.saturating_sub(plan.ram_bytes);
        let mut options = options.clone();
        options.ram_budget = plan.ram_bytes;
        let open = || Shard::open_with_head(&location, &options, head);
        let warn = |warning| eprintln!("jam: warning: {warning}");
        let load = || Self::load(index, wanted, scheme, FILTER_WARNING_BYTES, budget, warn);
        let (shard, filter) = if rayon::current_thread_index().is_some() {
            rayon::join(open, load)
        } else {
            (open(), load())
        };
        let shard = shard?;
        let filter = filter.and_then(|mut filter| {
            if let Some(filter) = &mut filter {
                if identity(shard.seed_file()) != wanted {
                    return Err(IndexError::Format(
                        "filter was built for another index".into(),
                    ));
                }
                filter.overflow = Arc::clone(&shard.seed_file().overflow_filter);
            }
            Ok(filter)
        });
        Ok((shard, filter))
    }

    fn load(
        index: &Path,
        wanted: Identity,
        scheme: SeedScheme,
        limit: u64,
        ram_budget: u64,
        warn: impl FnOnce(String),
    ) -> Result<Option<Self>, IndexError> {
        let path = Self::path_of(index);
        let file = match std::fs::File::open(&path) {
            Ok(file) => file,
            Err(error) if error.kind() == std::io::ErrorKind::NotFound => return Ok(None),
            Err(source) => return Err(IndexError::File { path, source }),
        };
        let failed = |why: &str| IndexError::Format(format!("{} {why}", path.display()));
        let file_size = file.metadata().at(&path)?.len();
        if file_size > 0
            && file_size <= ram_budget
            && LocalFile::open(&path).is_ok_and(|local| local.is_ceph())
        {
            let (map, meta) = Self::preload_map(&file, file_size, &path, wanted, scheme)?;
            if let Some(warning) = size_warning(meta.0.file_bytes, limit) {
                warn(warning);
            }
            return Self::finish_map(map, meta, scheme, &path).map(Some);
        }
        // The file must not change while it is mapped; it is written under another name and
        // renamed, so an old mapping keeps the old pages.
        let map = unsafe { memmap2::Mmap::map(&file) }.at(&path)?;
        #[cfg(target_os = "linux")]
        if map.len() >= (2 << 20) {
            let _ = map.advise(memmap2::Advice::HugePage);
        }
        #[cfg(target_os = "linux")]
        let _ = map.advise(memmap2::Advice::Sequential);
        let Some(head) = map.get(..HEADER_BYTES) else {
            return Err(failed("is cut short"));
        };
        let count = u64::from_le_bytes(head[52..60].try_into().unwrap());
        let layout = Layout::dimensions(wanted, scheme.tier_widths(), count)
            .map_err(|_| failed("is damaged"))?;
        let crcs = read_header(&map, wanted, &layout).map_err(failed)?;
        if map.len() as u64 != layout.file_bytes {
            return Err(failed("is cut short"));
        }
        if let Some(warning) = size_warning(layout.file_bytes, limit) {
            warn(warning);
        }
        let filter_bytes = (layout.blocks as usize) * BLOCK_BYTES;
        let check = |(filter, &crc): (usize, &u32)| {
            let start = layout.start(filter as u64) as usize;
            crc32fast::hash(&map[start..start + filter_bytes]) == crc
        };
        let intact = if rayon::current_thread_index().is_some() {
            crcs.par_iter().enumerate().all(check)
        } else {
            crcs.iter().enumerate().all(check)
        };
        let tail_crc = crc32fast::hash(&map[layout.start(layout.filters) as usize..]);
        #[cfg(target_os = "linux")]
        let _ = map.advise(memmap2::Advice::Random);
        Self::finish_map(map, (layout, count, intact, tail_crc), scheme, &path).map(Some)
    }

    fn finish_map(
        map: memmap2::Mmap,
        (layout, count, intact, tail_crc): MapMeta,
        scheme: SeedScheme,
        path: &Path,
    ) -> Result<Self, IndexError> {
        let tail = map[layout.start(layout.filters) as usize..]
            .as_chunks::<8>()
            .0;
        if !intact
            || (scheme.gate_ranks > 0 && count != 0)
            || map[44..48] != tail_crc.to_le_bytes()
            || !tail
                .windows(2)
                .all(|p| u64::from_le_bytes(p[0]) < u64::from_le_bytes(p[1]))
        {
            return Err(IndexError::Format(format!("{} is damaged", path.display())));
        }
        let bits = ExceptionBits::build(scheme, tail.len(), |i| u64::from_le_bytes(tail[i]));
        Ok(Self {
            bits,
            blocks: Blocks::Mapped(map),
            scheme,
            overflow: Arc::default(),
            exceptions: Vec::new(),
            layout,
            use_avx2: has_avx2(),
        })
    }

    /// Reads the filter into huge-page anonymous RAM and hashes each chunk while hot in cache.
    fn preload_map(
        file: &std::fs::File,
        file_size: u64,
        path: &Path,
        wanted: Identity,
        scheme: SeedScheme,
    ) -> Result<(memmap2::Mmap, MapMeta), IndexError> {
        let failed = |why: &str| IndexError::Format(format!("{} {why}", path.display()));
        if file_size < HEADER_BYTES as u64 {
            return Err(failed("is cut short"));
        }
        let mut head = [0u8; HEADER_BYTES];
        file.read_exact_at(&mut head, 0).at(path)?;
        let count = u64::from_le_bytes(head[52..60].try_into().unwrap());
        let layout = Layout::dimensions(wanted, scheme.tier_widths(), count)
            .map_err(|_| failed("is damaged"))?;
        if file_size != layout.file_bytes {
            return Err(failed("is cut short"));
        }
        let total = usize::try_from(layout.file_bytes).map_err(|_| failed("is damaged"))?;
        let mut map = memmap2::MmapMut::map_anon(total).at(path)?;
        #[cfg(target_os = "linux")]
        if total >= (2 << 20) {
            let _ = map.advise(memmap2::Advice::HugePage);
        }
        let data_start = layout.data_start as usize;
        map[..HEADER_BYTES].copy_from_slice(&head);
        file.read_exact_at(&mut map[HEADER_BYTES..data_start], HEADER_BYTES as u64)
            .at(path)?;
        let crcs = read_header(&map[..data_start], wanted, &layout).map_err(failed)?;
        let read_hashed = |base: u64, target: &mut [u8]| -> Result<u32, IndexError> {
            let mut hasher = crc32fast::Hasher::new();
            for (index, chunk) in target.chunks_mut(PRELOAD_CHUNK).enumerate() {
                file.read_exact_at(chunk, base + (index * PRELOAD_CHUNK) as u64)
                    .at(path)?;
                hasher.update(chunk);
            }
            Ok(hasher.finalize())
        };
        let (stride, filter_bytes) = (layout.stride as usize, layout.blocks as usize * BLOCK_BYTES);
        let (filters, tail) = map[data_start..].split_at_mut(layout.filters as usize * stride);
        let read_part = |(filter, part): (usize, &mut [u8])| -> Result<bool, IndexError> {
            let start = layout.start(filter as u64);
            Ok(read_hashed(start, &mut part[..filter_bytes])? == crcs[filter])
        };
        let intact = if rayon::current_thread_index().is_some() {
            filters
                .par_chunks_mut(stride)
                .enumerate()
                .map(read_part)
                .try_reduce(|| true, |a, b| Ok(a && b))?
        } else {
            filters
                .chunks_mut(stride)
                .enumerate()
                .try_fold(true, |ok, item| Ok::<_, IndexError>(ok & read_part(item)?))?
        };
        let tail_crc = read_hashed(layout.start(layout.filters), tail)?;
        Ok((
            map.make_read_only().at(path)?,
            (layout, count, intact, tail_crc),
        ))
    }

    /// Whether the shard may store `key`; `false` only for keys it does not store.
    #[inline]
    pub fn may_hold(&self, key: u64) -> bool {
        #[cfg(target_arch = "x86_64")]
        if self.use_avx2 {
            // SAFETY: `self.use_avx2` is set only when `is_x86_feature_detected!("avx2")` holds.
            return unsafe { self.may_hold_avx2(key) };
        }
        self.may_hold_scalar(key)
    }

    /// Only a main key passing the endpoint predicate needs a Bloom probe.
    #[inline]
    fn alternate(&self, key: u64) -> Option<bool> {
        let widths = self.layout.widths;
        if widths.is_overflow(key) {
            return Some(self.overflow.may_hold(widths.payload(key)));
        }
        if self.scheme.endpoint_wins(key) {
            return None;
        }
        Some(self.has_exception(key))
    }

    fn has_exception(&self, key: u64) -> bool {
        match &self.blocks {
            Blocks::Built(_) => self.exceptions.binary_search(&key).is_ok(),
            Blocks::Mapped(map) => map[self.layout.start(self.layout.filters) as usize..]
                .as_chunks::<8>()
                .0
                .binary_search_by_key(&key, |bytes| u64::from_le_bytes(*bytes))
                .is_ok(),
        }
    }

    pub(super) fn screen_endpoints(
        &self,
        seeder: &Seeder,
        bases: &[u8],
        scan: &mut BlockScan,
        hits: &mut Vec<u64>,
    ) {
        let scheme = seeder.scheme();
        if usize::from(scheme.k) == scheme.anchor_bases() {
            return seeder
                .query_key_batches::<HASH_BATCH>(bases, |keys| self.probe_main(keys, hits));
        }
        let table = self.bits.as_ref().map(ExceptionBits::table);
        let mut batch = [0; HASH_BATCH];
        let mut count = 0;
        seeder.endpoint_keys_with(bases, table, scan, |key, main| {
            if main {
                batch[count] = key;
                count += 1;
                if count == HASH_BATCH {
                    self.probe_main(&batch, hits);
                    count = 0;
                }
            } else if self.has_exception(key) {
                hits.push(key);
            }
        });
        self.probe_main(&batch[..count], hits);
    }

    /// Scalar reference block test used on non-AVX2 hosts and in parity tests.
    #[inline]
    fn may_hold_scalar(&self, key: u64) -> bool {
        if let Some(held) = self.alternate(key) {
            return held;
        }
        self.scalar_main(key)
    }

    fn scalar_main(&self, key: u64) -> bool {
        let layout = &self.layout;
        let filter = layout.routing()(key) as u64;
        let (block, bits) = bloom_place(key, layout.blocks);
        match &self.blocks {
            Blocks::Built(blocks) => {
                let words = &blocks[(filter * layout.blocks + block) as usize];
                (words.iter().zip(bits)).all(|(word, bit)| word & bit != 0)
            }
            Blocks::Mapped(map) => {
                let at = (layout.start(filter) + block * BLOCK_BYTES as u64) as usize;
                let (words, _) = map[at..at + BLOCK_BYTES].as_chunks::<4>();
                (words.iter().zip(bits)).all(|(word, bit)| u32::from_le_bytes(*word) & bit != 0)
            }
        }
    }

    pub(super) fn probe_main(&self, hashes: &[u64], hits: &mut Vec<u64>) {
        #[cfg(target_arch = "x86_64")]
        if self.use_avx2 {
            // SAFETY: Runtime detection selects the AVX2 kernel.
            return unsafe { self.probe_main_avx2(hashes, hits) };
        }
        hits.extend(hashes.iter().copied().filter(|&key| self.scalar_main(key)));
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    unsafe fn probe_main_avx2(&self, hashes: &[u64], hits: &mut Vec<u64>) {
        use std::arch::x86_64::*;

        let probe = self.probe();
        let prefetch = |key| {
            let (block, low) = probe(key);
            _mm_prefetch::<_MM_HINT_T0>(block.as_ptr().cast());
            (block, low)
        };
        // SAFETY: SALTS contains eight words.
        let salts = unsafe { _mm256_loadu_si256(SALTS.as_ptr().cast()) };
        let ones = _mm256_set1_epi32(1);
        let mut ring = [(&[0u8; BLOCK_BYTES], 0); 32];
        for (slot, &key) in ring.iter_mut().zip(hashes) {
            *slot = prefetch(key);
        }
        for (i, &key) in hashes.iter().enumerate() {
            let (block, low) = ring[i & 31];
            if let Some(&next) = hashes.get(i + 32) {
                ring[i & 31] = prefetch(next);
            }
            // SAFETY: The unaligned load spans exactly one block.
            let words = unsafe { _mm256_loadu_si256(block.as_ptr().cast()) };
            let products = _mm256_mullo_epi32(_mm256_set1_epi32(low as i32), salts);
            let mask = _mm256_sllv_epi32(ones, _mm256_srli_epi32::<27>(products));
            if _mm256_testc_si256(words, mask) != 0 {
                record_hit(hits, key);
            }
        }
    }

    #[cfg(test)]
    /// Appends every seed key of `hashes` that this filter may hold to `hits`, inside the
    /// prefetched probe loop without an intermediate staging copy.
    pub(crate) fn filter_hashes(&self, hashes: &[u64], hits: &mut Vec<u64>) {
        #[cfg(target_arch = "x86_64")]
        if self.use_avx2 {
            // SAFETY: Runtime detection selects the AVX2 kernel.
            unsafe { self.probe_avx2(hashes, hits) };
        } else {
            self.filter_ring(hashes, hits, test_scalar_block);
        }
        #[cfg(not(target_arch = "x86_64"))]
        for &key in hashes {
            if self.may_hold_scalar(key) {
                record_hit(hits, key);
            }
        }
    }

    /// The mapped stride includes page padding between filters.
    #[cfg(target_arch = "x86_64")]
    #[inline(always)]
    fn probe<'a>(&'a self) -> impl Fn(u64) -> (&'a [u8; BLOCK_BYTES], u32) + 'a {
        let (blocks, stride) = match &self.blocks {
            Blocks::Built(blocks) => (bytemuck::cast_slice(blocks), self.layout.blocks as usize),
            Blocks::Mapped(map) => {
                let (blocks, _) = map[self.layout.data_start as usize..].as_chunks::<BLOCK_BYTES>();
                (blocks, self.layout.stride as usize / BLOCK_BYTES)
            }
        };
        let route = self.layout.routing();
        move |key| {
            let (block, low) = bloom_hash(key, self.layout.blocks);
            let index = route(key) * stride + block as usize;
            // SAFETY: Routing and bloom_hash bound both indices. Open verifies the mapped length.
            (unsafe { blocks.get_unchecked(index) }, low)
        }
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    unsafe fn may_hold_avx2(&self, key: u64) -> bool {
        if let Some(held) = self.alternate(key) {
            return held;
        }
        let (block, low) = self.probe()(key);
        test_block_avx2(block, low)
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    #[cfg(test)]
    unsafe fn probe_avx2(&self, hashes: &[u64], hits: &mut Vec<u64>) {
        self.filter_ring(hashes, hits, |block, low| test_block_avx2(block, low));
    }

    #[cfg(target_arch = "x86_64")]
    #[inline(always)]
    #[cfg(test)]
    fn filter_ring(
        &self,
        hashes: &[u64],
        hits: &mut Vec<u64>,
        test: impl Fn(&[u8; BLOCK_BYTES], u32) -> bool,
    ) {
        use std::arch::x86_64::{_MM_HINT_T0, _mm_prefetch};

        const PREFETCH_AHEAD: usize = 24;
        const RING: usize = 32;
        let probe = self.probe();
        let prefetch = |key| {
            if let Some(held) = self.alternate(key) {
                return Err(held);
            }
            let (block, low) = probe(key);
            // SAFETY: SSE is available on x86_64 and the block is readable.
            unsafe { _mm_prefetch::<_MM_HINT_T0>(block.as_ptr().cast()) };
            Ok((block, low))
        };
        let mut ring = [Err(false); RING];
        let ahead = hashes.len().min(PREFETCH_AHEAD);
        for (slot, &key) in ring.iter_mut().zip(&hashes[..ahead]) {
            *slot = prefetch(key);
        }
        for (index, (&key, &next)) in hashes.iter().zip(&hashes[ahead..]).enumerate() {
            ring[(index + PREFETCH_AHEAD) % RING] = prefetch(next);
            if ring[index % RING].map_or_else(|held| held, |(block, low)| test(block, low)) {
                record_hit(hits, key);
            }
        }
        let start = hashes.len() - ahead;
        for (offset, &key) in hashes[start..].iter().enumerate() {
            if ring[(start + offset) % RING]
                .map_or_else(|held| held, |(block, low)| test(block, low))
            {
                record_hit(hits, key);
            }
        }
    }

    /// Whether the filter is mapped from a filter file.
    pub fn is_mapped(&self) -> bool {
        matches!(self.blocks, Blocks::Mapped(_))
    }
}

#[cfg(any(test, target_arch = "x86_64"))]
#[cold]
#[inline(never)]
fn record_hit(hits: &mut Vec<u64>, key: u64) {
    hits.push(key);
}

#[cfg(target_arch = "x86_64")]
#[inline(always)]
#[cfg(test)]
fn test_scalar_block(block: &[u8; BLOCK_BYTES], low: u32) -> bool {
    let (words, _) = block.as_chunks::<4>();
    words.iter().zip(SALTS).all(|(word, salt)| {
        u32::from_le_bytes(*word) & (1u32 << (low.wrapping_mul(salt) >> 27)) != 0
    })
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
fn test_block_avx2(block: &[u8; BLOCK_BYTES], low: u32) -> bool {
    use std::arch::x86_64::*;

    // SAFETY: Both inputs occupy exactly 32 bytes and the loads allow unaligned data.
    let (salts, words) = unsafe {
        (
            _mm256_loadu_si256(SALTS.as_ptr().cast()),
            _mm256_loadu_si256(block.as_ptr().cast()),
        )
    };
    let products = _mm256_mullo_epi32(_mm256_set1_epi32(low as i32), salts);
    let mask = _mm256_sllv_epi32(_mm256_set1_epi32(1), _mm256_srli_epi32::<27>(products));
    _mm256_testc_si256(words, mask) != 0
}

/// The warning for a filter file of `bytes` bytes above `limit`.
fn size_warning(bytes: u64, limit: u64) -> Option<String> {
    let gib = bytes as f64 / f64::from(1u32 << 30);
    (bytes > limit).then(|| {
        format!(
            "the filter will be about {gib:.1} GiB, filters are meant for indexes of small \
             sequences, not for assemblies"
        )
    })
}

/// Collect the complement exhaustively, including fallback seeds from short runs.
fn exceptions(file: &SeedFile, scheme: SeedScheme) -> Result<Vec<u64>, IndexError> {
    if scheme.gate_ranks > 0 || usize::from(scheme.k) <= scheme.anchor_bases() + 1 {
        return Ok(Vec::new());
    }
    let count = 1u32 << file.bucket_bits();
    let collect = |start| {
        let mut keys = Vec::new();
        main_keys(file, start..(start + CHUNK_BUCKETS).min(count), |key| {
            if !scheme.endpoint_wins(key) {
                keys.push(key);
            }
        })?;
        Ok::<_, IndexError>(keys)
    };
    let starts = (0..count).step_by(CHUNK_BUCKETS as usize);
    let groups = if rayon::current_thread_index().is_some() {
        (0..count)
            .into_par_iter()
            .step_by(CHUNK_BUCKETS as usize)
            .map(collect)
            .collect::<Result<Vec<_>, _>>()?
    } else {
        starts.map(collect).collect::<Result<Vec<_>, _>>()?
    };
    let mut keys: Vec<_> = groups.into_iter().flatten().collect();
    keys.sort_unstable();
    keys.dedup();
    Ok(keys)
}

fn main_keys(
    file: &SeedFile,
    range: std::ops::Range<u32>,
    mut visit: impl FnMut(u64),
) -> Result<(), IndexError> {
    let shift = file.widths().main - file.bucket_bits();
    let buckets: Vec<_> = range.collect();
    file.read_sketch_buckets(&buckets, |bucket, part| {
        let prefix = u64::from(bucket) << shift;
        part.for_each_check(|_, check| visit(prefix | check));
        Ok(())
    })
}

/// Each task owns its output when there are enough filters to occupy all workers.
fn build_filter(
    seed_file: &SeedFile,
    layout: &Layout,
    filter: u64,
    blocks: &mut [[u32; 8]],
    exceptions: &[u64],
) -> Result<(), IndexError> {
    let count = (1u32 << seed_file.bucket_bits()) / layout.filters as u32;
    let first = filter as u32 * count;
    let chunks: Vec<_> = (first..first + count)
        .step_by(CHUNK_BUCKETS as usize)
        .collect();
    let insert = |start, add: &mut dyn FnMut(usize, [u32; 8])| {
        let low = u64::from(start) << (layout.widths.main - seed_file.bucket_bits());
        let mut next = exceptions.partition_point(|&key| key < low);
        main_keys(
            seed_file,
            start..(start + CHUNK_BUCKETS).min(first + count),
            |key| {
                if exceptions.get(next) == Some(&key) {
                    next += 1;
                    return;
                }
                let (block, bits) = bloom_place(key, layout.blocks);
                add(block as usize, bits);
            },
        )
    };
    if rayon::current_thread_index().is_none()
        || layout.filters >= rayon::current_num_threads() as u64
    {
        for chunk in chunks {
            insert(chunk, &mut |block, bits| {
                for (word, bit) in blocks[block].iter_mut().zip(bits) {
                    *word |= bit;
                }
            })?;
        }
    } else {
        let shared: Vec<[AtomicU64; 4]> = (0..layout.blocks).map(|_| Default::default()).collect();
        chunks.into_par_iter().try_for_each(|chunk| {
            insert(chunk, &mut |block, bits| {
                let pairs = [
                    u64::from(bits[0]) | (u64::from(bits[1]) << 32),
                    u64::from(bits[2]) | (u64::from(bits[3]) << 32),
                    u64::from(bits[4]) | (u64::from(bits[5]) << 32),
                    u64::from(bits[6]) | (u64::from(bits[7]) << 32),
                ];
                for (word, mask) in shared[block].iter().zip(pairs) {
                    if (word.load(Ordering::Relaxed) & mask) != mask {
                        word.fetch_or(mask, Ordering::Relaxed);
                    }
                }
            })
        })?;
        for (block, words) in blocks.iter_mut().zip(shared) {
            let [a, b, c, d] = words.map(AtomicU64::into_inner);
            *block = [
                a as u32,
                (a >> 32) as u32,
                b as u32,
                (b >> 32) as u32,
                c as u32,
                (c >> 32) as u32,
                d as u32,
                (d >> 32) as u32,
            ];
        }
    }
    Ok(())
}

/// The identity of the shard with the seeds `seed_file`, from the header it read when it was
/// opened, so a file replaced since then cannot lend its identity.
fn identity(seed_file: &SeedFile) -> Identity {
    Identity {
        bucket_bits: seed_file.bucket_bits(),
        seeds: seed_file.seed_count(),
        index_header: *seed_file.header(),
    }
}

/// Store the filter layout and checksums, a copy of the seed header, and the offset
/// and CRC-32 of each filter.
fn header(identity: Identity, layout: &Layout, crcs: &[u32], exceptions: &[u8]) -> Vec<u8> {
    let mut table = Vec::with_capacity(crcs.len() * TABLE_ENTRY_BYTES);
    for (filter, crc) in crcs.iter().enumerate() {
        let offset = layout.start(filter as u64);
        table.extend_from_slice(&offset.to_le_bytes());
        table.extend_from_slice(&crc.to_le_bytes());
        table.extend_from_slice(&[0; 4]);
    }
    let mut head = vec![0u8; HEADER_BYTES];
    head[..8].copy_from_slice(&MAGIC);
    head[8..12].copy_from_slice(&VERSION.to_le_bytes());
    head[12..16].copy_from_slice(&identity.bucket_bits.to_le_bytes());
    head[16..24].copy_from_slice(&identity.seeds.to_le_bytes());
    head[24..32].copy_from_slice(&layout.filters.to_le_bytes());
    head[32..LAYOUT_AT].copy_from_slice(&BITS_PER_SEED.to_le_bytes()[..3]);
    head[LAYOUT_AT] = LAYOUT_TAG;
    head[36..44].copy_from_slice(&layout.blocks.to_le_bytes());
    head[44..48].copy_from_slice(&crc32fast::hash(exceptions).to_le_bytes());
    head[48..52].copy_from_slice(&crc32fast::hash(&table).to_le_bytes());
    head[52..60].copy_from_slice(&(exceptions.len() as u64 / 8).to_le_bytes());
    let crc = crc32fast::hash(&head[..60]);
    head[60..64].copy_from_slice(&crc.to_le_bytes());
    head.extend_from_slice(&identity.index_header);
    head.extend(table);
    head
}

/// The filter CRC-32 of a filter file whose header and table are whole, of this version, and fit
/// the shard of identity `wanted` and its layout: the dimensions of the header are compared with
/// those of the shard before any size is taken from them. Otherwise why the file does not fit.
fn read_header(bytes: &[u8], wanted: Identity, layout: &Layout) -> Result<Vec<u32>, &'static str> {
    const DAMAGED: &str = "is damaged";
    let u32_at = |bytes: &[u8], at: usize| -> Option<u32> {
        Some(u32::from_le_bytes(bytes.get(at..at + 4)?.try_into().ok()?))
    };
    let u64_at = |bytes: &[u8], at: usize| -> Option<u64> {
        Some(u64::from_le_bytes(bytes.get(at..at + 8)?.try_into().ok()?))
    };
    let head = bytes.get(..HEADER_BYTES).ok_or(DAMAGED)?;
    let field = |at: usize| u32_at(head, at).ok_or(DAMAGED);
    if head[..8] != MAGIC || field(8)? != VERSION {
        return Err(DAMAGED);
    }
    if head[LAYOUT_AT] != LAYOUT_TAG {
        return Err("uses an older layout and must be rebuilt with `jam index filter`");
    }
    if head[32..LAYOUT_AT] != BITS_PER_SEED.to_le_bytes()[..3]
        || field(60)? != crc32fast::hash(&head[..60])
    {
        return Err(DAMAGED);
    }
    let index_header = bytes.get(HEADER_BYTES..TABLE_AT).ok_or("is cut short")?;
    let found = Identity {
        bucket_bits: field(12)?,
        seeds: u64_at(head, 16).ok_or(DAMAGED)?,
        index_header: index_header.try_into().map_err(|_| DAMAGED)?,
    };
    if found != wanted {
        return Err("was built for another index");
    }
    if u64_at(head, 24) != Some(layout.filters) || u64_at(head, 36) != Some(layout.blocks) {
        return Err("does not have the filters of this index");
    }
    let table = (bytes.get(TABLE_AT..layout.data_start as usize))
        .and_then(|rest| rest.get(..layout.filters as usize * TABLE_ENTRY_BYTES))
        .ok_or("is cut short")?;
    if field(48)? != crc32fast::hash(table) {
        return Err(DAMAGED);
    }
    let mut crcs = Vec::with_capacity(layout.filters as usize);
    for (filter, entry) in table.chunks(TABLE_ENTRY_BYTES).enumerate() {
        if u64_at(entry, 0) != Some(layout.start(filter as u64)) {
            return Err(DAMAGED);
        }
        crcs.push(u32_at(entry, 8).ok_or(DAMAGED)?);
    }
    Ok(crcs)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::index::tagged_key;
    use crate::test_support::{gated_shard, random_bases, rng, shard_with_scheme, test_shard};

    #[test]
    fn partition_preserves_hits() {
        use crate::index::{Shard, build_shard};
        use crate::screen::{batch::read_batches, survey::found_seeds};
        use crate::seeds::{Seeder, kmer_order, reverse_complement};
        use crate::test_support::{build_options, no_stop, write_entries};

        let mut random = rng(346);
        let short = (0..100)
            .map(|_| random_bases(&mut random, 21))
            .find(|word| {
                let ends = kmer_order(&word[..11]).min(kmer_order(&word[10..]));
                word.windows(11).any(|anchor| kmer_order(anchor) < ends)
            })
            .unwrap();
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(3)
            .build()
            .unwrap();
        for scheme in [
            SeedScheme::for_window(21, 10),
            SeedScheme::for_window(25, 100),
        ] {
            let directory = tempfile::tempdir().unwrap();
            let root = directory.path();
            let seeder = Seeder::new(scheme).unwrap();
            let mut records = vec![
                short.clone(),
                random_bases(&mut random, 15_000),
                vec![b'A'; 500],
                b"AC".repeat(90),
            ];
            let inputs = write_entries(root, &[records.clone()]);
            let mut options = build_options(root, 2);
            options.parameters.scheme = scheme;
            options.singleton = scheme.gate_ranks == 0;
            let index = root.join("shard.jam");
            build_shard(&inputs, &index, &options).unwrap();
            let shard = Shard::open(&index).unwrap();
            let file = shard.seed_file();
            let mut stored = crate::FastSet::default();
            for record in &records {
                seeder.seeds(record, |seed| {
                    stored.insert(seed.hash);
                });
            }
            assert_eq!(stored.len() as u64, file.seed_count());
            let built = KeyFilter::new(file).unwrap();
            let sidecar = pool
                .install(|| KeyFilter::write(&index, file, u64::MAX, drop))
                .unwrap();
            assert_eq!(
                sidecar.metadata().unwrap().len(),
                KeyFilter::file_bytes(file).unwrap()
            );
            let mapped = KeyFilter::open(&index, file, u64::MAX, drop)
                .unwrap()
                .unwrap();
            if options.singleton {
                let mut hits = 0;
                seeder.query_kmers(&short, |seed| {
                    assert!(!scheme.endpoint_wins(seed.hash));
                    assert!(built.exceptions.binary_search(&seed.hash).is_ok());
                    hits += 1;
                });
                assert_eq!(hits, 1);
            } else {
                assert!(built.exceptions.is_empty());
                assert!(file.overflow_seed_count() > 0);
            }
            records.push(reverse_complement(&records[1]));
            records.push(random_bases(&mut random, 5000));
            let mut expected = Vec::new();
            for (piece, record) in records.iter().enumerate() {
                seeder.query_kmers(record, |seed| {
                    if stored.contains(&seed.hash) {
                        expected.push((piece as u32, seed.hash));
                    }
                });
            }
            expected.sort_unstable();
            expected.dedup();
            let query = root.join("query.fa");
            std::fs::write(&query, crate::test_support::fasta_text(0, &records)).unwrap();
            read_batches(
                &query,
                100_000,
                0,
                1,
                no_stop(),
                &mut |_, batch| {
                    for filter in [&built, &mapped] {
                        for &key in &stored {
                            assert!(filter.may_hold(key) && filter.may_hold_scalar(key));
                        }
                        let (found, _) =
                            pool.install(|| found_seeds(file, filter, &seeder, &batch, no_stop()))?;
                        let mut actual: Vec<_> =
                            found.iter().map(|seed| (seed.piece, seed.hash)).collect();
                        actual.sort_unstable();
                        assert!(expected == actual);
                    }
                    Ok(())
                },
                None,
            )
            .unwrap();
            drop(mapped);
            if options.singleton {
                let mut bytes = std::fs::read(&sidecar).unwrap();
                *bytes.last_mut().unwrap() ^= 1;
                std::fs::write(sidecar, bytes).unwrap();
                assert!(KeyFilter::open(&index, file, u64::MAX, drop).is_err());
            }
        }
    }

    #[test]
    fn streamed_keys_agree() {
        use crate::screen::survey::screen_keys;
        use crate::seeds::{Seeder, reverse_complement};

        let mut random = rng(847);
        let mut query = Vec::new();
        for length in (0..100).chain(4094..4135).chain([8300]) {
            query.extend(random_bases(&mut random, length));
            query.push(b'N');
        }
        query.extend(b"at".repeat(80));
        for (k, w) in [(21, 10), (22, 11), (21, 20), (25, 100)] {
            let scheme = SeedScheme::for_window(k, w);
            let seeder = Seeder::new(scheme).unwrap();
            if k as usize > scheme.anchor_bases() {
                let mut expected = Vec::new();
                seeder.query_kmers(&query, |seed| {
                    expected.push((seed.hash, scheme.endpoint_wins(seed.hash)));
                });
                let all_ones = vec![u32::MAX; 2048];
                let mut scan = BlockScan::new(scheme);
                let mut actual = Vec::new();
                seeder.endpoint_keys_with(
                    &query,
                    Some(ExceptionTable::new(&all_ones, 16)),
                    &mut scan,
                    |key, main| {
                        actual.push((key, main));
                    },
                );
                actual.sort_unstable();
                expected.sort_unstable();
                assert!(expected == actual);
            }
            let short = |winner: bool, random: &mut _| {
                (0..10000)
                    .find_map(|_| {
                        let mut word = random_bases(random, k as usize);
                        if k == 22 {
                            let reverse = reverse_complement(&word[..11]);
                            word[11..].copy_from_slice(&reverse);
                        }
                        let mut selected = false;
                        seeder.query_kmers(&word, |seed| {
                            selected = if scheme.gate_ranks > 0 {
                                winner != scheme.tier_widths().is_overflow(seed.hash)
                            } else {
                                winner == scheme.endpoint_wins(seed.hash)
                            };
                        });
                        selected.then_some(word)
                    })
                    .unwrap()
            };
            for winner in [true, false] {
                if !winner && w == 20 {
                    continue;
                }
                let word = short(winner, &mut random);
                let mut probe = query.clone();
                probe.extend_from_slice(&word);
                probe.push(b'N');
                probe.extend(reverse_complement(&word));
                let directory = tempfile::tempdir().unwrap();
                let shard = shard_with_scheme(directory.path(), &[vec![word]], scheme);
                let file = shard.seed_file();
                let index = directory.path().join("shard.jam");
                let built = KeyFilter::new(file).unwrap();
                assert_eq!(built.bits.is_some(), !winner && scheme.gate_ranks == 0);
                KeyFilter::write(&index, file, u64::MAX, drop).unwrap();
                let mapped = KeyFilter::open(&index, file, u64::MAX, drop)
                    .unwrap()
                    .unwrap();
                for filter in [&built, &mapped] {
                    let mut want = Vec::new();
                    seeder.query_key_batches::<64>(&probe, |keys| {
                        #[cfg(target_arch = "x86_64")]
                        filter.filter_ring(keys, &mut want, test_scalar_block);
                        #[cfg(not(target_arch = "x86_64"))]
                        filter.filter_hashes(keys, &mut want);
                    });
                    let mut scan = BlockScan::new(scheme);
                    let mut got = Vec::new();
                    screen_keys(file, filter, &seeder, &probe, &mut scan, &mut got);
                    assert!(want.len() >= 2);
                    got.sort_unstable();
                    want.sort_unstable();
                    assert!(want == got, "k={k}, w={w}, winner={winner}");
                }
            }
        }
    }

    #[test]
    fn rejects_legacy_layout() {
        let directory = tempfile::tempdir().unwrap();
        let shard = test_shard(directory.path(), &[vec![random_bases(&mut rng(7), 8_000)]]);
        let index = directory.path().join("shard.jam");
        let file = shard.seed_file();
        let path = KeyFilter::write(&index, file, u64::MAX, drop).unwrap();
        let open = || KeyFilter::open(&index, file, u64::MAX, drop);
        assert!(open().unwrap().is_some());
        let mut bytes = std::fs::read(&path).unwrap();
        assert_eq!(bytes[8..12], 3u32.to_le_bytes());
        assert_eq!(bytes[LAYOUT_AT], LAYOUT_TAG);
        for tag in [0, LAYOUT_TAG + 1] {
            bytes[LAYOUT_AT] = tag;
            // An old writer produced a valid header checksum for its own layout.
            let checksum = crc32fast::hash(&bytes[..60]);
            bytes[60..64].copy_from_slice(&checksum.to_le_bytes());
            std::fs::write(&path, &bytes).unwrap();
            assert!(matches!(open(), Err(IndexError::Format(message))
                if message.contains("older layout") && message.contains("jam index filter")));
        }
    }

    /// A filter file answers as the filter built from its shard, and a filter file of another
    /// shard or a damaged one is not used.
    #[test]
    fn filter_file_matches_its_index() {
        let mut rng = rng(17);
        let (one, other) = (tempfile::tempdir().unwrap(), tempfile::tempdir().unwrap());
        let entries = |rng: &mut _| {
            vec![
                vec![random_bases(rng, 20_000)],
                vec![random_bases(rng, 9_000)],
            ]
        };
        let shard = test_shard(one.path(), &entries(&mut rng));
        let index = one.path().join("shard.jam");
        let seed_file = shard.seed_file();
        let open = |index: &Path, seed_file| KeyFilter::open(index, seed_file, u64::MAX, drop);
        assert!(open(&index, seed_file).unwrap().is_none());
        let path = KeyFilter::write(&index, seed_file, u64::MAX, drop).unwrap();
        assert_eq!(path, one.path().join("shard.jamfilter"));
        let mapped = open(&index, seed_file).unwrap().unwrap();
        assert!(mapped.is_mapped());
        let built = KeyFilter::new(seed_file).unwrap();
        for key in (0..20_000u64).map(|at| at.wrapping_mul(0x2545_f491_4f6c_dd1d) >> 20) {
            assert_eq!(mapped.may_hold(key), built.may_hold(key));
        }
        // The filter file of another shard does not fit this one.
        let shard_two = test_shard(other.path(), &entries(&mut rng));
        let index_two = other.path().join("shard.jam");
        std::fs::copy(&path, KeyFilter::path_of(&index_two)).unwrap();
        assert!(open(&index_two, shard_two.seed_file()).is_err());
        // A changed bit in the header or in a filter is found.
        let length = std::fs::metadata(&path).unwrap().len() as usize;
        let layout = Layout::of_shard(seed_file, 0).unwrap();
        for at in [20, layout.data_start as usize + 5] {
            assert!(at < length);
            let mut bytes = std::fs::read(&path).unwrap();
            bytes[at] ^= 1;
            std::fs::write(&path, &bytes).unwrap();
            assert!(open(&index, seed_file).is_err(), "{at}");
            bytes[at] ^= 1;
            std::fs::write(&path, &bytes).unwrap();
        }
        assert!(open(&index, seed_file).unwrap().is_some());
        // An index file replaced at the path does not change which filter fits the open shard:
        // the filter of shard one still fits it, and does not fit the shard now at the path.
        let replacement = one.path().join("replacement.jam");
        std::fs::copy(&index_two, &replacement).unwrap();
        std::fs::rename(&replacement, &index).unwrap();
        assert!(open(&index, seed_file).unwrap().is_some());
        let now = crate::index::Shard::open(&index).unwrap();
        assert!(open(&index, now.seed_file()).is_err());
        // The same entries under another gate give another header, which the filter refuses.
        let (gated, low) = (tempfile::tempdir().unwrap(), tempfile::tempdir().unwrap());
        let same = entries(&mut rng);
        let shard_gated = gated_shard(gated.path(), &same);
        let scheme = SeedScheme {
            gate_ranks: 512,
            ..shard_gated.manifest().parameters.scheme
        };
        let shard_low = shard_with_scheme(low.path(), &same, scheme);
        let index_gated = gated.path().join("shard.jam");
        let filter = KeyFilter::write(&index_gated, shard_gated.seed_file(), u64::MAX, drop);
        let index_low = low.path().join("shard.jam");
        std::fs::copy(filter.unwrap(), KeyFilter::path_of(&index_low)).unwrap();
        assert!(
            open(&index_gated, shard_gated.seed_file())
                .unwrap()
                .is_some()
        );
        assert!(open(&index_low, shard_low.seed_file()).is_err());
    }

    #[test]
    fn routes_by_bucket() {
        use rand::RngExt;

        let widths = SeedScheme::default().tier_widths();
        let main_bits = 16;
        let layout = Layout::of(200_000_000, main_bits, widths).unwrap();
        assert_eq!(layout.filters, 8);
        let used = layout.filters.trailing_zeros();
        let route = layout.routing();
        let mut draws = rng(0x6302);
        for (overflow, bucket_bits) in [(false, main_bits), (true, 12)] {
            let check_bits = widths.bits(overflow) - bucket_bits;
            for _ in 0..1024 {
                let bucket = draws.random_range(0..1u64 << bucket_bits);
                let check = draws.random_range(0..1u64 << check_bits);
                let key = tagged_key(overflow, (bucket << check_bits) | check);
                assert_eq!(route(key) as u64, bucket >> (bucket_bits - used));
            }
        }
    }

    #[test]
    fn filter_bytes_match() {
        let directory = tempfile::tempdir().unwrap();
        let entry = random_bases(&mut rng(0x6301), 32_000);
        let shard = gated_shard(directory.path(), &[vec![entry]]);
        let index = directory.path().join("shard.jam");
        let seeds = shard.seed_file();
        let layout = Layout::of_shard(seeds, 0).unwrap();
        assert_eq!(layout.filters, 1);
        let write = |threads| {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap();
            let file = pool
                .install(|| KeyFilter::write(&index, seeds, u64::MAX, drop))
                .unwrap();
            std::fs::read(file).unwrap()
        };
        let plain = write(1);
        assert!(plain == write(2));
        let mut reference = vec![[0u32; 8]; layout.blocks as usize];
        for overflow in [false, true] {
            let bits = if overflow {
                seeds.overflow_bucket_bits()
            } else {
                seeds.bucket_bits()
            };
            assert!(bits > 0);
            let buckets: Vec<_> = (0..1 << bits).collect();
            let visit = |bucket: u32, part: crate::index::SketchBucket<'_>| {
                let prefix = u64::from(bucket) << (layout.widths.bits(overflow) - bits);
                for place in 0..part.len() {
                    let key = tagged_key(overflow, prefix | part.check(place));
                    if overflow {
                        assert!(seeds.may_hold_key(key));
                        continue;
                    }
                    let (block, mask) = bloom_place(key, layout.blocks);
                    for (word, bit) in reference[block as usize].iter_mut().zip(mask) {
                        *word |= bit;
                    }
                }
                Ok(())
            };
            if overflow {
                seeds.read_overflow_sketch_buckets(&buckets, visit).unwrap();
            } else {
                seeds.read_sketch_buckets(&buckets, visit).unwrap();
            }
        }
        let bytes: Vec<_> = reference
            .iter()
            .flatten()
            .flat_map(|word| word.to_le_bytes())
            .collect();
        let start = layout.data_start as usize;
        assert!(plain[start..start + bytes.len()] == bytes);
    }

    /// Two different indexes with the same seed count and bucket bits do not share a filter file:
    /// the same two entries in the other order give the same seeds but other sections.
    #[test]
    fn same_seed_count_refused() {
        let mut rng = rng(23);
        let (x, y) = (
            random_bases(&mut rng, 12_000),
            random_bases(&mut rng, 7_000),
        );
        let (one, two) = (tempfile::tempdir().unwrap(), tempfile::tempdir().unwrap());
        let shard_one = test_shard(one.path(), &[vec![x.clone()], vec![y.clone()]]);
        let shard_two = test_shard(two.path(), &[vec![y], vec![x]]);
        let (seeds_one, seeds_two) = (shard_one.seed_file(), shard_two.seed_file());
        assert_eq!(seeds_one.seed_count(), seeds_two.seed_count());
        assert_eq!(seeds_one.bucket_bits(), seeds_two.bucket_bits());
        assert_ne!(seeds_one.header(), seeds_two.header());
        let (index_one, index_two) = (one.path().join("shard.jam"), two.path().join("shard.jam"));
        let path = KeyFilter::write(&index_one, seeds_one, u64::MAX, drop).unwrap();
        std::fs::copy(&path, KeyFilter::path_of(&index_two)).unwrap();
        assert!(KeyFilter::open(&index_two, seeds_two, u64::MAX, drop).is_err());
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(2)
            .build()
            .unwrap();
        pool.install(|| {
            let options = ShardOptions {
                ram_budget: 1 << 20,
                ..Default::default()
            };
            let (_, wrong) = KeyFilter::open_shard(&index_two, &options).unwrap();
            assert!(wrong.is_err());
            let (_, right) = KeyFilter::open_shard(&index_one, &options).unwrap();
            assert!(right.unwrap().is_some());
        });
        assert!(
            KeyFilter::open(&index_one, seeds_one, u64::MAX, drop)
                .unwrap()
                .is_some()
        );
    }

    /// A header with a valid CRC-32 but dimensions that do not fit the index, even absurd ones,
    /// makes the file unusable instead of failing.
    #[test]
    fn absurd_header_unusable() {
        let directory = tempfile::tempdir().unwrap();
        let shard = test_shard(directory.path(), &[vec![random_bases(&mut rng(7), 8_000)]]);
        let (index, seed_file) = (directory.path().join("shard.jam"), shard.seed_file());
        let path = KeyFilter::write(&index, seed_file, u64::MAX, drop).unwrap();
        let good = std::fs::read(&path).unwrap();
        let (seeds, bucket_bits) = (seed_file.seed_count(), seed_file.bucket_bits());
        let u64s = |value: u64| value.to_le_bytes().to_vec();
        let u32s = |value: u32| value.to_le_bytes().to_vec();
        // Header fields: bucket bits at 12, seeds at 16, filters at 24, blocks at 36.
        let cases: Vec<Vec<(usize, Vec<u8>)>> = vec![
            vec![(24, u64s(1 << 60))],
            vec![(16, u64s(1)), (12, u32s(8)), (24, u64s(1 << 60))],
            vec![(16, u64s(u64::MAX))],
            vec![(36, u64s(u64::MAX))],
            vec![(12, u32s(64))],
            vec![(12, u32s(65))],
            vec![(16, u64s(0))],
            vec![(24, u64s(0))],
            vec![(36, u64s(0))],
            vec![(24, u64s(0)), (36, u64s(0)), (16, u64s(0))],
            vec![(24, u64s(1 << 20))],
            vec![
                (16, u64s(seeds)),
                (12, u32s(bucket_bits)),
                (24, u64s(u64::MAX)),
            ],
        ];
        for changes in cases {
            let mut bytes = good.clone();
            for (at, value) in &changes {
                bytes[*at..*at + value.len()].copy_from_slice(value);
            }
            let crc = crc32fast::hash(&bytes[..60]);
            bytes[60..64].copy_from_slice(&crc.to_le_bytes());
            std::fs::write(&path, &bytes).unwrap();
            let opened = KeyFilter::open(&index, seed_file, u64::MAX, drop);
            assert!(opened.is_err(), "{changes:?}");
        }
        // A file that ends inside its header, its table or a filter.
        let layout = Layout::of_shard(seed_file, 0).unwrap();
        for length in [
            0,
            30,
            HEADER_BYTES + 10,
            TABLE_AT + 8,
            layout.data_start as usize + 100,
        ] {
            std::fs::write(&path, &good[..length]).unwrap();
            let opened = KeyFilter::open(&index, seed_file, u64::MAX, drop);
            assert!(opened.is_err(), "{length}");
        }
        std::fs::write(&path, &good).unwrap();
        assert!(
            KeyFilter::open(&index, seed_file, u64::MAX, drop)
                .unwrap()
                .is_some()
        );
    }

    /// Two writers at the same time each publish a whole file and leave no temporary file.
    #[test]
    fn writers_at_once() {
        let directory = tempfile::tempdir().unwrap();
        let shard = test_shard(directory.path(), &[vec![random_bases(&mut rng(5), 30_000)]]);
        let (index, seed_file) = (directory.path().join("shard.jam"), shard.seed_file());
        // Both writers start together, so their writes overlap.
        let start = std::sync::Barrier::new(2);
        std::thread::scope(|scope| {
            for _ in 0..2 {
                scope.spawn(|| {
                    start.wait();
                    KeyFilter::write(&index, seed_file, u64::MAX, drop).unwrap()
                });
            }
        });
        let mapped = KeyFilter::open(&index, seed_file, u64::MAX, drop);
        let (mapped, built) = (mapped.unwrap().unwrap(), KeyFilter::new(seed_file).unwrap());
        for key in (0..20_000u64).map(|at| at.wrapping_mul(0x2545_f491_4f6c_dd1d) >> 20) {
            assert_eq!(mapped.may_hold(key), built.may_hold(key));
        }
        let names: Vec<String> = (std::fs::read_dir(directory.path()).unwrap())
            .map(|entry| entry.unwrap().file_name().to_string_lossy().into_owned())
            .filter(|name| name.contains("partial"))
            .collect();
        assert!(names.is_empty(), "{names:?}");
    }

    /// Writing and mapping a filter file above the limit warn, and below it do not.
    #[test]
    fn large_filter_warns() {
        let directory = tempfile::tempdir().unwrap();
        let shard = test_shard(directory.path(), &[vec![random_bases(&mut rng(3), 5_000)]]);
        let (index, seed_file) = (directory.path().join("shard.jam"), shard.seed_file());
        let bytes = KeyFilter::file_bytes(seed_file).unwrap();
        for (limit, warns) in [(bytes, false), (bytes - 1, true)] {
            let mut warned = None;
            KeyFilter::write(&index, seed_file, limit, |text| warned = Some(text)).unwrap();
            assert_eq!(warned.is_some(), warns);
            let mut warned = None;
            let opened = KeyFilter::open(&index, seed_file, limit, |text| warned = Some(text));
            assert!(opened.unwrap().is_some());
            assert_eq!(warned.is_some(), warns);
            if let Some(text) = warned {
                assert!(text.contains("GiB") && text.contains("not for assemblies"));
            }
        }
    }

    /// Dispatched and scalar tests agree for stored keys, misses and single missing lanes.
    #[test]
    fn avx2_matches_scalar() {
        use crate::seeds::Seeder;

        let mut r = rng(0xbf11_2026);
        let directory = tempfile::tempdir().unwrap();
        let entry0 = random_bases(&mut r, 35_000);
        let entry1 = random_bases(&mut r, 25_000);
        let shard = test_shard(
            directory.path(),
            &[vec![entry0.clone()], vec![entry1.clone()]],
        );
        let index = directory.path().join("shard.jam");
        let seed_file = shard.seed_file();
        KeyFilter::write(&index, seed_file, u64::MAX, drop).unwrap();
        let built = KeyFilter::new(seed_file).unwrap();
        let mapped = KeyFilter::open(&index, seed_file, u64::MAX, drop)
            .unwrap()
            .unwrap();
        assert!(!built.is_mapped() && mapped.is_mapped());

        // Collect true stored keys from both entries plus 120,000 pseudo-random keys spanning
        // main and overflow tiers.
        let seeder = Seeder::new(shard.manifest().parameters.scheme).unwrap();
        let mut stored_keys = Vec::new();
        for seq in [&entry0, &entry1] {
            seeder.seeds(seq, |kmer| {
                stored_keys.push(kmer.hash);
            });
        }
        assert!(!stored_keys.is_empty());

        let mut probe_keys = stored_keys.clone();
        probe_keys.reserve(120_000);
        for i in 0..120_000u64 {
            let hash = i
                .wrapping_mul(0x9e37_79b9_7f4a_7c15)
                .wrapping_add(0x517c_c1b7_2722_0a95);
            let raw = hash >> (64 - seed_file.widths().main);
            let key = tagged_key((i & 7) == 0, raw);
            probe_keys.push(key);
        }

        for filter in [&built, &mapped] {
            // Every stored seed must be reported as held by both scalar and dispatched paths.
            for &key in &stored_keys {
                assert!(filter.may_hold_scalar(key));
                assert!(filter.may_hold(key));
            }
            for &key in &probe_keys {
                assert_eq!(filter.may_hold(key), filter.may_hold_scalar(key));
            }
        }

        let layout = Layout::of(100, 8, SeedScheme::default().tier_widths()).unwrap();
        let test_key = tagged_key(false, 0x0123_4567_89ab);
        let filter_idx = layout.routing()(test_key);
        let (block_idx, bits) = bloom_place(test_key, layout.blocks);
        let flat = filter_idx * layout.blocks as usize + block_idx as usize;
        let mut full_blocks = vec![[0u32; 8]; (layout.filters * layout.blocks) as usize];
        full_blocks[flat] = bits;
        let full_filter = KeyFilter {
            scheme: SeedScheme::default(),
            overflow: Arc::default(),
            exceptions: Vec::new(),
            bits: None,
            blocks: Blocks::Built(full_blocks.clone()),
            layout,
            use_avx2: has_avx2(),
        };
        assert!(full_filter.may_hold(test_key));
        assert!(full_filter.may_hold_scalar(test_key));
        for drop_lane in 0..8 {
            let mut partial = full_blocks.clone();
            partial[flat][drop_lane] = 0;
            let partial_filter = KeyFilter {
                scheme: SeedScheme::default(),
                overflow: Arc::default(),
                exceptions: Vec::new(),
                bits: None,
                blocks: Blocks::Built(partial),
                layout,
                use_avx2: has_avx2(),
            };
            assert!(
                !partial_filter.may_hold(test_key),
                "missing lane {drop_lane} must return false"
            );
            let mut hits = Vec::new();
            partial_filter.filter_hashes(&[test_key], &mut hits);
            assert!(hits.is_empty(), "batch missing lane {drop_lane}");
        }
    }

    /// Continuous probes agree with individual key tests across batch and ring boundaries.
    #[test]
    fn hashes_match_scalar() {
        use crate::seeds::{HASH_BATCH, Seeder};

        let mut r = rng(0xfa57_2560);
        let directory = tempfile::tempdir().unwrap();
        let entry0 = random_bases(&mut r, 35_000);
        let entry1 = random_bases(&mut r, 25_000);
        let shard = test_shard(
            directory.path(),
            &[vec![entry0.clone()], vec![entry1.clone()]],
        );
        let index = directory.path().join("shard.jam");
        let seed_file = shard.seed_file();
        KeyFilter::write(&index, seed_file, u64::MAX, drop).unwrap();
        let built = KeyFilter::new(seed_file).unwrap();
        let mapped = KeyFilter::open(&index, seed_file, u64::MAX, drop)
            .unwrap()
            .unwrap();

        let seeder = Seeder::new(shard.manifest().parameters.scheme).unwrap();
        let mut raw_hashes = Vec::new();
        for seq in [&entry0, &entry1] {
            seeder.seeds(seq, |kmer| raw_hashes.push(kmer.hash));
        }
        for i in 0..2_000u64 {
            raw_hashes.push(
                i.wrapping_mul(0x9e37_79b9_7f4a_7c15)
                    .wrapping_add(0x517c_c1b7_2722_0a95),
            );
        }

        let probe_seq = [
            entry0[..700].to_vec(),
            vec![b'A'; 80],
            vec![b'N'; 10],
            entry1[..700].to_ascii_lowercase(),
        ]
        .concat();
        let mut exp_qhashes = Vec::new();
        seeder.query_kmers(&probe_seq, |kmer| exp_qhashes.push(kmer.hash));
        let mut got_qhashes = Vec::new();
        let mut saw_full_batch = false;
        seeder.query_key_batches::<HASH_BATCH>(&probe_seq, |chunk| {
            assert!(!chunk.is_empty() && chunk.len() <= HASH_BATCH);
            saw_full_batch |= chunk.len() == HASH_BATCH;
            got_qhashes.extend_from_slice(chunk);
        });
        assert!(saw_full_batch);
        assert_eq!(got_qhashes, exp_qhashes);

        let lengths = [
            0usize, 1, 2, 7, 23, 24, 25, 31, 32, 33, 64, 128, 255, 256, 257, 512, 513, 1023, 1024,
            1025, 2000,
        ];
        for filter in [&built, &mapped] {
            for &len in &lengths {
                let slice = &raw_hashes[..len];
                let expected_scalar: Vec<u64> = (slice.iter().copied())
                    .filter(|&key| filter.may_hold_scalar(key))
                    .collect();
                let mut got_hashes = Vec::new();
                filter.filter_hashes(slice, &mut got_hashes);
                assert_eq!(
                    got_hashes, expected_scalar,
                    "filter_hashes scalar len={len}"
                );
                #[cfg(target_arch = "x86_64")]
                {
                    let mut scalar = Vec::new();
                    filter.filter_ring(slice, &mut scalar, test_scalar_block);
                    assert_eq!(scalar, expected_scalar, "scalar ring len={len}");
                }
            }
        }
    }

    #[test]
    fn preload_matches_mapped() {
        let directory = tempfile::tempdir().unwrap();
        let records = vec![random_bases(&mut rng(991), 12_000), vec![b'A'; 400]];
        let shard = test_shard(directory.path(), &[records]);
        let (index, seed_file) = (directory.path().join("shard.jam"), shard.seed_file());
        let path = KeyFilter::write(&index, seed_file, u64::MAX, drop).unwrap();
        let (wanted, scheme) = (identity(seed_file), seed_file.scheme().unwrap());
        let load = |target: &Path| {
            let file = std::fs::File::open(target).unwrap();
            let size = file.metadata().unwrap().len();
            KeyFilter::preload_map(&file, size, target, wanted, scheme).unwrap()
        };
        let (map, (layout, _, intact, tail_crc)) = rayon::join(|| load(&path), || ()).0;
        assert!(intact && &*map == std::fs::read(&path).unwrap().as_slice());
        assert_eq!(map[44..48], tail_crc.to_le_bytes());
        let mut corrupt = map.to_vec();
        corrupt[layout.data_start as usize] ^= 0xff;
        let bad_path = directory.path().join("bad.jamfilter");
        std::fs::write(&bad_path, &corrupt).unwrap();
        assert!(!load(&bad_path).1.2);
    }

    #[test]
    fn parallel_exception_bits() {
        let scheme = SeedScheme::for_window(21, 10);
        let seeder = Seeder::new(scheme).unwrap();
        let mut keys = Vec::new();
        seeder.query_kmers(&random_bases(&mut rng(4242), 80_000), |kmer| {
            if !scheme.endpoint_wins(kmer.hash) {
                keys.push(kmer.hash);
            }
        });
        assert!(keys.len() >= 4096);
        let serial = ExceptionBits::build(scheme, keys.len(), |index| keys[index]).unwrap();
        let parallel = rayon::join(
            || ExceptionBits::build(scheme, keys.len(), |index| keys[index]).unwrap(),
            || (),
        )
        .0;
        assert_eq!(serial.shift, parallel.shift);
        assert_eq!(serial.words, parallel.words);
        assert!(serial.words.len() >= (keys.len() * 16).next_power_of_two() / 32);
    }
}
