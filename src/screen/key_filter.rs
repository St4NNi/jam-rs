//! A filter of the stored seed keys of a shard, so that most k-mers of an assembly are known to
//! be missing without reading a sketch bucket. It is built from the shard, or mapped from the
//! filter file `NAME.jamfilter` that `jam index build --filter` writes next to `NAME.jam`.
//!
//! The filter is split into independent filters of about 64 MiB, one for each range of sketch
//! buckets, so they are built and checked in parallel and a key is routed by its bucket. In the
//! file, each filter starts on its own page.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use crate::index::{IndexError, SEED_HEADER_BYTES, SeedFile, seed_key, tagged_key};
use crate::seeds::KeyWidths;
use crate::storage::{LocalFile, MappedFile, ReadAt};
use rayon::prelude::*;
use std::os::unix::fs::FileExt;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU32, Ordering};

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

/// Odd numbers that pick one bit in each word of a block from the same key.
const SALTS: [u32; 8] = [
    0x47b6_137b,
    0x4497_4d91,
    0x8824_ad5b,
    0xa2b7_289d,
    0x7054_95c7,
    0x2df1_424b,
    0x9efc_4947,
    0x5c6b_fb31,
];

const EXTENSION: &str = "jamfilter";
const MAGIC: [u8; 8] = *b"JAMFILT1";
const VERSION: u32 = 3;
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

/// Split block Bloom filters: each key sets one bit in each of the eight words of one block of
/// the filter of its bucket range. They never miss a stored key.
pub struct KeyFilter {
    blocks: Blocks,
    layout: Layout,
    use_avx2: bool,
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
    fn of_shard(seed_file: &SeedFile) -> Result<Self, IndexError> {
        Self::of(
            seed_file.seed_count(),
            seed_file.bucket_bits(),
            seed_file.widths(),
        )
        .ok_or_else(|| IndexError::Input("too many seeds for a filter".into()))
    }

    /// The filter of a seed key: the top bits of its key within its tier. The mask keeps every key
    /// within the filters, and picks the one filter after a shift of 64, which leaves all bits.
    #[inline(always)]
    fn filter_of(&self, key: u64) -> usize {
        let shift = self.shifts[usize::from(self.widths.is_overflow(key))];
        (self.widths.payload(key).wrapping_shr(shift) as usize) & (self.filters as usize - 1)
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
    /// Reads every sketch bucket of `seed_file` and adds the key of each stored seed.
    pub fn new(seed_file: &SeedFile) -> Result<Self, IndexError> {
        let layout = Layout::of_shard(seed_file)?;
        let filters = (0..layout.filters)
            .into_par_iter()
            .map(|filter| build_filter(seed_file, &layout, filter))
            .collect::<Result<Vec<_>, _>>()?;
        Ok(Self {
            blocks: Blocks::Built(filters.concat()),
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
        Ok(Layout::of_shard(seed_file)?.file_bytes)
    }

    /// Builds the filters of the local index file `index` on all threads and writes the filter
    /// file, through a temporary file of its own that is renamed at the end, so a mapped filter
    /// file is never changed and writers at the same time do not mix. Calls `warn` first when the
    /// file will be larger than `limit` bytes. Returns the path of the filter file.
    pub fn write(
        index: &Path,
        seed_file: &SeedFile,
        limit: u64,
        warn: impl FnOnce(String),
    ) -> Result<PathBuf, IndexError> {
        let layout = Layout::of_shard(seed_file)?;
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
        let crcs = (0..layout.filters)
            .into_par_iter()
            .map(|filter| {
                let blocks = build_filter(seed_file, &layout, filter)?;
                let bytes: Vec<u8> = (blocks.iter().flatten())
                    .flat_map(|word| word.to_le_bytes())
                    .collect();
                let offset = layout.start(filter);
                file.write_all_at(&bytes, offset)?;
                Ok(crc32fast::hash(&bytes))
            })
            .collect::<Result<Vec<u32>, IndexError>>()?;
        file.write_all_at(&header(identity, &layout, &crcs), 0)?;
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
    ) -> Result<Option<Self>, String> {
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
    ) -> Result<Option<Self>, String> {
        let path = Self::path_of(index);
        let file = match std::fs::File::open(&path) {
            Ok(file) => file,
            Err(error) if error.kind() == std::io::ErrorKind::NotFound => return Ok(None),
            Err(error) => return Err(format!("{}: {error}", path.display())),
        };
        let failed = |why: &str| format!("{} {why}", path.display());
        let wanted = identity(seed_file);
        let local = LocalFile::open(&path).ok();
        let preload = local
            .as_ref()
            .is_some_and(|f| f.is_ceph() && f.size() > 0 && f.size() <= ram_budget);
        // The file must not change while it is mapped; it is written under another name and
        // renamed, so an old mapping keeps the old pages.
        let map = if preload {
            let local = local.expect("checked above");
            let loaded = MappedFile::read_from(&local).map_err(|e| failed(&e.to_string()))?;
            loaded.into_mmap().ok_or_else(|| failed("is empty"))?
        } else {
            let map = unsafe { memmap2::Mmap::map(&file) }.map_err(|e| failed(&e.to_string()))?;
            #[cfg(target_os = "linux")]
            if map.len() >= (2 << 20) {
                let _ = map.advise(memmap2::Advice::HugePage);
            }
            map
        };
        let layout = (Layout::of(wanted.seeds, wanted.bucket_bits, seed_file.widths()))
            .ok_or_else(|| failed("cannot fit an index of this size"))?;
        let crcs = read_header(&map, wanted, &layout).map_err(failed)?;
        if map.len() as u64 != layout.file_bytes {
            return Err(failed("is cut short"));
        }
        if let Some(warning) = size_warning(layout.file_bytes, limit) {
            warn(warning);
        }
        let filter_bytes = (layout.blocks as usize) * BLOCK_BYTES;
        let intact = crcs.par_iter().enumerate().all(|(filter, &crc)| {
            let start = layout.start(filter as u64) as usize;
            crc32fast::hash(&map[start..start + filter_bytes]) == crc
        });
        if !intact {
            return Err(failed("is damaged"));
        }
        Ok(Some(Self {
            blocks: Blocks::Mapped(map),
            layout,
            use_avx2: has_avx2(),
        }))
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

    /// Scalar reference block test used on non-AVX2 hosts and in parity tests.
    #[inline]
    fn may_hold_scalar(&self, key: u64) -> bool {
        let layout = &self.layout;
        let filter = layout.filter_of(key) as u64;
        let (block, bits) = place_of(key, layout.blocks);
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

    /// Appends every `(seed_key(hash), hash)` pair from `hashes` whose key may be held by this
    /// filter to `hits`, computing `seed_key` inline inside the prefetched probe loop without an
    /// intermediate staging copy.
    pub(crate) fn filter_hashes(&self, hashes: &[u64], hits: &mut Vec<(u64, u64)>) {
        if hashes.is_empty() {
            return;
        }
        #[cfg(target_arch = "x86_64")]
        {
            if self.use_avx2 {
                // SAFETY: `self.use_avx2` is set only when `is_x86_feature_detected!("avx2")` holds.
                unsafe { self.filter_hashes_avx2(hashes, hits) };
            } else {
                self.filter_hashes_prefetch_scalar(hashes, hits);
            }
        }
        #[cfg(not(target_arch = "x86_64"))]
        for &hash in hashes {
            let key = seed_key(hash);
            if self.may_hold_scalar(key) {
                hits.push((key, hash));
            }
        }
    }

    /// Appends every `(key, hash)` pair in `batch` whose `key` may be held by this filter to
    /// `hits`, overlapping DRAM cache fills with software prefetching and testing 256-bit blocks
    /// with AVX2 when available.
    #[cfg(test)]
    pub(crate) fn filter_batch(&self, batch: &[(u64, u64)], hits: &mut Vec<(u64, u64)>) {
        if batch.is_empty() {
            return;
        }
        #[cfg(target_arch = "x86_64")]
        {
            if self.use_avx2 {
                // SAFETY: `self.use_avx2` is set only when `is_x86_feature_detected!("avx2")` holds.
                unsafe { self.filter_batch_avx2(batch, hits) };
            } else {
                self.filter_batch_prefetch_scalar(batch, hits);
            }
        }
        #[cfg(not(target_arch = "x86_64"))]
        for &pair in batch {
            if self.may_hold_scalar(pair.0) {
                hits.push(pair);
            }
        }
    }

    /// Base byte pointer of filter 0 and byte stride between consecutive filters on little-endian
    /// x86_64 where `[u32; 8]` and mapped little-endian filter bytes share identical layout.
    #[cfg(target_arch = "x86_64")]
    #[inline(always)]
    fn raw_blocks(&self) -> (*const u8, usize) {
        match &self.blocks {
            Blocks::Built(blocks) => (
                blocks.as_ptr().cast::<u8>(),
                (self.layout.blocks as usize) * BLOCK_BYTES,
            ),
            Blocks::Mapped(map) => (
                // SAFETY: `KeyFilter::open` verifies `map.len() as u64 == layout.file_bytes >= layout.data_start`.
                unsafe { map.as_ptr().add(self.layout.data_start as usize) },
                self.layout.stride as usize,
            ),
        }
    }

    /// Single-key AVX2 256-bit split-block Bloom test for both built and mapped filters.
    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    unsafe fn may_hold_avx2(&self, key: u64) -> bool {
        use std::arch::x86_64::*;

        let layout = &self.layout;
        let (base, filter_stride) = self.raw_blocks();
        let filter = layout.filter_of(key);
        let mixed = key.wrapping_mul(0x9e37_79b9_7f4a_7c15);
        let block = (((u128::from(mixed) * u128::from(layout.blocks)) >> 64) as u64) as usize;
        let low = (mixed as u32) ^ ((mixed >> 32) as u32);
        // SAFETY: `filter < layout.filters`, as `filter_of` masks it, and `block < layout.blocks`,
        // so `ptr..ptr + BLOCK_BYTES` lies strictly within the backing buffer.
        let ptr = unsafe { base.add(filter * filter_stride + block * BLOCK_BYTES) };
        let salts = unsafe { _mm256_loadu_si256(SALTS.as_ptr().cast()) };
        let ones = _mm256_set1_epi32(1);
        unsafe { test_block_avx2(ptr, low, salts, ones) }
    }

    /// Fused direct-hash software-prefetched AVX2 filter probe (`PROBE_CHUNK = 256`,
    /// `PREFETCH_AHEAD = 24`) computing `seed_key(hash)` inline in a compact 32-slot prefetch ring.
    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    unsafe fn filter_hashes_avx2(&self, hashes: &[u64], hits: &mut Vec<(u64, u64)>) {
        use std::arch::x86_64::*;

        const PROBE_CHUNK: usize = 256;
        const PREFETCH_AHEAD: usize = 24;
        const RING: usize = 32;
        const RING_MASK: usize = RING - 1;

        let layout = &self.layout;
        let (base, filter_stride) = self.raw_blocks();
        let blocks = layout.blocks;
        // SAFETY: `SALTS` is `[u32; 8]` (32 readable bytes).
        let salts = unsafe { _mm256_loadu_si256(SALTS.as_ptr().cast()) };
        let ones = _mm256_set1_epi32(1);

        let mut ptrs = [std::ptr::null::<u8>(); RING];
        let mut lows = [0u32; RING];

        for chunk in hashes.chunks(PROBE_CHUNK) {
            let len = chunk.len();
            let prime = len.min(PREFETCH_AHEAD);
            for (i, &hash) in chunk[..prime].iter().enumerate() {
                let key = seed_key(hash);
                let filter = layout.filter_of(key);
                let mixed = key.wrapping_mul(0x9e37_79b9_7f4a_7c15);
                let block = (((u128::from(mixed) * u128::from(blocks)) >> 64) as u64) as usize;
                // SAFETY: `filter < layout.filters` and `block < layout.blocks`, keeping
                // `ptr..ptr + BLOCK_BYTES` in bounds of `self.blocks`.
                let ptr = unsafe { base.add(filter * filter_stride + block * BLOCK_BYTES) };
                ptrs[i & RING_MASK] = ptr;
                lows[i & RING_MASK] = (mixed as u32) ^ ((mixed >> 32) as u32);
                _mm_prefetch::<_MM_HINT_T0>(ptr.cast());
            }
            let steady = len.saturating_sub(PREFETCH_AHEAD);
            for i in 0..steady {
                let next = i + PREFETCH_AHEAD;
                let next_key = seed_key(chunk[next]);
                let filter = layout.filter_of(next_key);
                let mixed = next_key.wrapping_mul(0x9e37_79b9_7f4a_7c15);
                let block = (((u128::from(mixed) * u128::from(blocks)) >> 64) as u64) as usize;
                // SAFETY: `filter < layout.filters` and `block < layout.blocks`.
                let ptr = unsafe { base.add(filter * filter_stride + block * BLOCK_BYTES) };
                ptrs[next & RING_MASK] = ptr;
                lows[next & RING_MASK] = (mixed as u32) ^ ((mixed >> 32) as u32);
                _mm_prefetch::<_MM_HINT_T0>(ptr.cast());

                let slot = i & RING_MASK;
                // SAFETY: `ptrs[slot]` points to 32 readable bytes within `self.blocks`.
                if unsafe { test_block_avx2(ptrs[slot], lows[slot], salts, ones) } {
                    let hash = chunk[i];
                    hits.push((seed_key(hash), hash));
                }
            }
            for (offset, &hash) in chunk[steady..].iter().enumerate() {
                let slot = (steady + offset) & RING_MASK;
                // SAFETY: `ptrs[slot]` points to 32 readable bytes within `self.blocks`.
                if unsafe { test_block_avx2(ptrs[slot], lows[slot], salts, ones) } {
                    hits.push((seed_key(hash), hash));
                }
            }
        }
    }

    /// Fused direct-hash software-prefetched scalar fallback for non-AVX2 x86_64 CPUs.
    #[cfg(target_arch = "x86_64")]
    fn filter_hashes_prefetch_scalar(&self, hashes: &[u64], hits: &mut Vec<(u64, u64)>) {
        use std::arch::x86_64::{_MM_HINT_T0, _mm_prefetch};

        const PROBE_CHUNK: usize = 256;
        const PREFETCH_AHEAD: usize = 24;
        const RING: usize = 32;
        const RING_MASK: usize = RING - 1;

        let layout = &self.layout;
        let (base, filter_stride) = self.raw_blocks();
        let blocks = layout.blocks;
        let mut ptrs = [std::ptr::null::<u8>(); RING];
        let mut lows = [0u32; RING];

        for chunk in hashes.chunks(PROBE_CHUNK) {
            let len = chunk.len();
            let prime = len.min(PREFETCH_AHEAD);
            for (i, &hash) in chunk[..prime].iter().enumerate() {
                let key = seed_key(hash);
                let filter = layout.filter_of(key);
                let mixed = key.wrapping_mul(0x9e37_79b9_7f4a_7c15);
                let block = (((u128::from(mixed) * u128::from(blocks)) >> 64) as u64) as usize;
                // SAFETY: `filter < layout.filters` and `block < layout.blocks`.
                let ptr = unsafe { base.add(filter * filter_stride + block * BLOCK_BYTES) };
                ptrs[i & RING_MASK] = ptr;
                lows[i & RING_MASK] = (mixed as u32) ^ ((mixed >> 32) as u32);
                // SAFETY: SSE is baseline on x86_64 and `_mm_prefetch` accepts any pointer.
                unsafe { _mm_prefetch::<_MM_HINT_T0>(ptr.cast()) };
            }
            let steady = len.saturating_sub(PREFETCH_AHEAD);
            for i in 0..steady {
                let next = i + PREFETCH_AHEAD;
                let next_key = seed_key(chunk[next]);
                let filter = layout.filter_of(next_key);
                let mixed = next_key.wrapping_mul(0x9e37_79b9_7f4a_7c15);
                let block = (((u128::from(mixed) * u128::from(blocks)) >> 64) as u64) as usize;
                // SAFETY: `filter < layout.filters` and `block < layout.blocks`.
                let ptr = unsafe { base.add(filter * filter_stride + block * BLOCK_BYTES) };
                ptrs[next & RING_MASK] = ptr;
                lows[next & RING_MASK] = (mixed as u32) ^ ((mixed >> 32) as u32);
                // SAFETY: SSE is baseline on x86_64 and `_mm_prefetch` accepts any pointer.
                unsafe { _mm_prefetch::<_MM_HINT_T0>(ptr.cast()) };

                let slot = i & RING_MASK;
                // SAFETY: `ptrs[slot]` points to 32 readable bytes on little-endian x86_64.
                let bytes = unsafe { std::slice::from_raw_parts(ptrs[slot], BLOCK_BYTES) };
                let (words, _) = bytes.as_chunks::<4>();
                let low = lows[slot];
                let hit = words.iter().zip(SALTS).all(|(word, salt)| {
                    u32::from_le_bytes(*word) & (1u32 << (low.wrapping_mul(salt) >> 27)) != 0
                });
                if hit {
                    let hash = chunk[i];
                    hits.push((seed_key(hash), hash));
                }
            }
            for (offset, &hash) in chunk[steady..].iter().enumerate() {
                let slot = (steady + offset) & RING_MASK;
                // SAFETY: `ptrs[slot]` points to 32 readable bytes on little-endian x86_64.
                let bytes = unsafe { std::slice::from_raw_parts(ptrs[slot], BLOCK_BYTES) };
                let (words, _) = bytes.as_chunks::<4>();
                let low = lows[slot];
                let hit = words.iter().zip(SALTS).all(|(word, salt)| {
                    u32::from_le_bytes(*word) & (1u32 << (low.wrapping_mul(salt) >> 27)) != 0
                });
                if hit {
                    hits.push((seed_key(hash), hash));
                }
            }
        }
    }

    /// Batched software-prefetched AVX2 filter probe overlapping DRAM cache fills across chunks.
    #[cfg(all(test, target_arch = "x86_64"))]
    #[target_feature(enable = "avx2")]
    unsafe fn filter_batch_avx2(&self, batch: &[(u64, u64)], hits: &mut Vec<(u64, u64)>) {
        use std::arch::x86_64::*;

        const PROBE_CHUNK: usize = 64;
        const PREFETCH_AHEAD: usize = 20;

        let layout = &self.layout;
        let (base, filter_stride) = self.raw_blocks();
        let blocks = layout.blocks;
        // SAFETY: `SALTS` is `[u32; 8]` (32 readable bytes).
        let salts = unsafe { _mm256_loadu_si256(SALTS.as_ptr().cast()) };
        let ones = _mm256_set1_epi32(1);

        let mut ptrs = [std::ptr::null::<u8>(); PROBE_CHUNK];
        let mut lows = [0u32; PROBE_CHUNK];

        for chunk in batch.chunks(PROBE_CHUNK) {
            let len = chunk.len();
            let prime = len.min(PREFETCH_AHEAD);
            for (i, &(key, _)) in chunk.iter().enumerate() {
                let filter = layout.filter_of(key);
                let mixed = key.wrapping_mul(0x9e37_79b9_7f4a_7c15);
                let block = (((u128::from(mixed) * u128::from(blocks)) >> 64) as u64) as usize;
                // SAFETY: `filter < layout.filters` and `block < layout.blocks`, keeping
                // `ptr..ptr + BLOCK_BYTES` in bounds of `self.blocks`.
                let ptr = unsafe { base.add(filter * filter_stride + block * BLOCK_BYTES) };
                ptrs[i] = ptr;
                lows[i] = (mixed as u32) ^ ((mixed >> 32) as u32);
                if i < prime {
                    _mm_prefetch::<_MM_HINT_T0>(ptr.cast());
                }
            }
            for (i, &pair) in chunk.iter().enumerate() {
                let next = i + PREFETCH_AHEAD;
                if next < len {
                    _mm_prefetch::<_MM_HINT_T0>(ptrs[next].cast());
                }
                // SAFETY: `ptrs[i]` points to 32 readable bytes within `self.blocks`.
                if unsafe { test_block_avx2(ptrs[i], lows[i], salts, ones) } {
                    hits.push(pair);
                }
            }
        }
    }

    /// Batched software-prefetched scalar fallback for non-AVX2 x86_64 CPUs.
    #[cfg(all(test, target_arch = "x86_64"))]
    fn filter_batch_prefetch_scalar(&self, batch: &[(u64, u64)], hits: &mut Vec<(u64, u64)>) {
        use std::arch::x86_64::{_MM_HINT_T0, _mm_prefetch};

        const PROBE_CHUNK: usize = 64;
        const PREFETCH_AHEAD: usize = 20;

        let layout = &self.layout;
        let (base, filter_stride) = self.raw_blocks();
        let blocks = layout.blocks;
        let mut ptrs = [std::ptr::null::<u8>(); PROBE_CHUNK];
        let mut lows = [0u32; PROBE_CHUNK];

        for chunk in batch.chunks(PROBE_CHUNK) {
            let len = chunk.len();
            let prime = len.min(PREFETCH_AHEAD);
            for (i, &(key, _)) in chunk.iter().enumerate() {
                let filter = layout.filter_of(key);
                let mixed = key.wrapping_mul(0x9e37_79b9_7f4a_7c15);
                let block = (((u128::from(mixed) * u128::from(blocks)) >> 64) as u64) as usize;
                // SAFETY: `filter < layout.filters` and `block < layout.blocks`.
                let ptr = unsafe { base.add(filter * filter_stride + block * BLOCK_BYTES) };
                ptrs[i] = ptr;
                lows[i] = (mixed as u32) ^ ((mixed >> 32) as u32);
                if i < prime {
                    // SAFETY: SSE is baseline on x86_64 and `_mm_prefetch` accepts any pointer.
                    unsafe { _mm_prefetch::<_MM_HINT_T0>(ptr.cast()) };
                }
            }
            for (i, &pair) in chunk.iter().enumerate() {
                let next = i + PREFETCH_AHEAD;
                if next < len {
                    // SAFETY: SSE is baseline on x86_64 and `_mm_prefetch` accepts any pointer.
                    unsafe { _mm_prefetch::<_MM_HINT_T0>(ptrs[next].cast()) };
                }
                // SAFETY: `ptrs[i]` points to 32 readable bytes on little-endian x86_64.
                let bytes = unsafe { std::slice::from_raw_parts(ptrs[i], BLOCK_BYTES) };
                let (words, _) = bytes.as_chunks::<4>();
                let low = lows[i];
                let hit = words.iter().zip(SALTS).all(|(word, salt)| {
                    u32::from_le_bytes(*word) & (1u32 << (low.wrapping_mul(salt) >> 27)) != 0
                });
                if hit {
                    hits.push(pair);
                }
            }
        }
    }

    /// Whether the filter is mapped from a filter file.
    pub fn is_mapped(&self) -> bool {
        matches!(self.blocks, Blocks::Mapped(_))
    }
}

/// Tests all 8 words of one 32-byte Bloom block at `block_ptr` against `low` in one `vptest`.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
unsafe fn test_block_avx2(
    block_ptr: *const u8,
    low: u32,
    salts: std::arch::x86_64::__m256i,
    ones: std::arch::x86_64::__m256i,
) -> bool {
    use std::arch::x86_64::*;

    let low_v = _mm256_set1_epi32(low as i32);
    let prod = _mm256_mullo_epi32(low_v, salts);
    let shift = _mm256_srli_epi32::<27>(prod);
    let mask = _mm256_sllv_epi32(ones, shift);
    // SAFETY: caller guarantees `block_ptr` points to 32 readable bytes.
    let block = unsafe { _mm256_loadu_si256(block_ptr.cast()) };
    _mm256_testc_si256(block, mask) != 0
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

/// The blocks of filter `filter`: the keys of the stored seeds of its buckets across both tiers.
fn build_filter(
    seed_file: &SeedFile,
    layout: &Layout,
    filter: u64,
) -> Result<Vec<[u32; 8]>, IndexError> {
    let blocks: Vec<[AtomicU32; 8]> = (0..layout.blocks).map(|_| Default::default()).collect();
    let insert_tier =
        |overflow: bool, tier_filters: u64, tier_index: u64| -> Result<(), IndexError> {
            let (bucket_bits, key_bits) = match overflow {
                true => (seed_file.overflow_bucket_bits(), layout.widths.overflow),
                false => (seed_file.bucket_bits(), layout.widths.main),
            };
            if bucket_bits == 0 {
                return Ok(());
            }
            let check_bits = key_bits - bucket_bits;
            let total_buckets = 1u64 << bucket_bits;
            let (first, count) = if total_buckets >= tier_filters {
                let per = (total_buckets / tier_filters) as u32;
                (tier_index as u32 * per, per)
            } else {
                let ratio = tier_filters / total_buckets;
                ((tier_index / ratio) as u32, 1)
            };
            (0..count.div_ceil(CHUNK_BUCKETS))
                .into_par_iter()
                .try_for_each(|chunk| {
                    let start = first + chunk * CHUNK_BUCKETS;
                    let end = (first + count).min(start + CHUNK_BUCKETS);
                    let list: Vec<u32> = (start..end).collect();
                    let mut visit = |bucket: u32, part: crate::index::SketchBucket<'_>| {
                        for place in 0..part.len() {
                            let raw = (u64::from(bucket) << check_bits) | part.check(place);
                            let key = tagged_key(overflow, raw);
                            if layout.filter_of(key) as u64 != filter {
                                continue;
                            }
                            let (block, bits) = place_of(key, layout.blocks);
                            for (word, bit) in blocks[block as usize].iter().zip(bits) {
                                word.fetch_or(bit, Ordering::Relaxed);
                            }
                        }
                        Ok(())
                    };
                    if overflow {
                        seed_file.read_overflow_sketch_buckets(&list, &mut visit)
                    } else {
                        seed_file.read_sketch_buckets(&list, &mut visit)
                    }
                })
        };
    insert_tier(false, layout.filters, filter)?;
    insert_tier(true, layout.filters, filter)?;
    Ok((blocks.into_iter())
        .map(|block| block.map(AtomicU32::into_inner))
        .collect())
}

/// The block of a key among `blocks` blocks and the bit to test in each of its words.
fn place_of(key: u64, blocks: u64) -> (u64, [u32; 8]) {
    let mixed = key.wrapping_mul(0x9e37_79b9_7f4a_7c15);
    let block = ((u128::from(mixed) * u128::from(blocks)) >> 64) as u64;
    let low = (mixed as u32) ^ ((mixed >> 32) as u32);
    (
        block,
        SALTS.map(|salt| 1u32 << (low.wrapping_mul(salt) >> 27)),
    )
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

/// The file header, the copy of the seeds file header and the table of filters. The header holds
/// magic, version, bucket bits, seeds, filters, bits per seed, blocks per filter, the CRC-32 of
/// the table, and the CRC-32 of the header before it; the table the offset and CRC-32 of each
/// filter.
fn header(identity: Identity, layout: &Layout, crcs: &[u32]) -> Vec<u8> {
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
    head[32..36].copy_from_slice(&(BITS_PER_SEED as u32).to_le_bytes());
    head[36..44].copy_from_slice(&layout.blocks.to_le_bytes());
    head[48..52].copy_from_slice(&crc32fast::hash(&table).to_le_bytes());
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
    if head[..8] != MAGIC
        || field(8)? != VERSION
        || field(32)? != BITS_PER_SEED as u32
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
    use crate::index::TIER_KEY_BITS;
    use crate::seeds::SeedScheme;
    use crate::test_support::{gated_shard, random_bases, rng, shard_with_scheme, test_shard};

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
        let layout = Layout::of_shard(seed_file).unwrap();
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
        let layout = Layout::of_shard(seed_file).unwrap();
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

    /// AVX2 `may_hold` and prefetched `filter_batch` match scalar `may_hold_scalar` across
    /// 120,000+ keys (stored seeds, both tiers, random misses, and boundary batch lengths) on
    /// both `Blocks::Built` and `Blocks::Mapped`, as well as single-missing-lane blocks.
    #[test]
    fn avx2_may_hold_and_filter_batch_match_scalar() {
        use crate::index::seed_key;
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
                stored_keys.push((seed_key(kmer.hash), kmer.hash));
            });
        }
        assert!(!stored_keys.is_empty());

        let mut probe_pairs = stored_keys.clone();
        probe_pairs.reserve(120_000);
        for i in 0..120_000u64 {
            let hash = i
                .wrapping_mul(0x9e37_79b9_7f4a_7c15)
                .wrapping_add(0x517c_c1b7_2722_0a95);
            let raw = hash >> (64 - TIER_KEY_BITS);
            let key = tagged_key((i & 7) == 0, raw);
            probe_pairs.push((key, hash));
        }

        for filter in [&built, &mapped] {
            // Every stored seed must be reported as held by both scalar and dispatched paths.
            for &(key, _) in &stored_keys {
                assert!(filter.may_hold_scalar(key));
                assert!(filter.may_hold(key));
            }
            // Exact scalar vs dispatched parity over all 120,000+ keys.
            let mut expected_all = Vec::new();
            for &(key, hash) in &probe_pairs {
                let s = filter.may_hold_scalar(key);
                let d = filter.may_hold(key);
                assert_eq!(d, s, "may_hold mismatch key={key:#x}");
                if s {
                    expected_all.push((key, hash));
                }
            }
            // Exact parity for `filter_batch` across empty, tiny, prefetch-boundary, exact-chunk,
            // partial-tail, and full-set batch sizes.
            for &len in &[0usize, 1, 2, 7, 19, 20, 21, 31, 63, 64, 65, 100, 128, 257] {
                let slice = &probe_pairs[..len];
                let expected: Vec<(u64, u64)> = slice
                    .iter()
                    .copied()
                    .filter(|&(key, _)| filter.may_hold_scalar(key))
                    .collect();
                let mut got = Vec::new();
                filter.filter_batch(slice, &mut got);
                assert_eq!(got, expected, "filter_batch len={len}");
                #[cfg(target_arch = "x86_64")]
                {
                    let mut got_scalar_pf = Vec::new();
                    filter.filter_batch_prefetch_scalar(slice, &mut got_scalar_pf);
                    assert_eq!(got_scalar_pf, expected, "scalar_prefetch len={len}");
                }
            }
            let mut got_all = Vec::new();
            filter.filter_batch(&probe_pairs, &mut got_all);
            assert_eq!(got_all, expected_all);
        }

        // Single-missing-lane check: verify that clearing any 1 of the 8 bits in a key's block
        // causes both `may_hold` and `filter_batch` to return false (catches lane-order or
        // testc argument-order bugs).
        let layout = Layout::of(100, 8, SeedScheme::default().tier_widths()).unwrap();
        let test_key = tagged_key(false, 0x0123_4567_89ab);
        let filter_idx = layout.filter_of(test_key);
        let (block_idx, bits) = place_of(test_key, layout.blocks);
        let flat = filter_idx * layout.blocks as usize + block_idx as usize;
        let mut full_blocks = vec![[0u32; 8]; (layout.filters * layout.blocks) as usize];
        full_blocks[flat] = bits;
        let full_filter = KeyFilter {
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
                blocks: Blocks::Built(partial),
                layout,
                use_avx2: has_avx2(),
            };
            assert!(
                !partial_filter.may_hold(test_key),
                "missing lane {drop_lane} must return false"
            );
            let mut hits = Vec::new();
            partial_filter.filter_batch(&[(test_key, 42)], &mut hits);
            assert!(hits.is_empty(), "batch missing lane {drop_lane}");
        }
    }

    /// Fused `filter_hashes` matches `filter_batch` and scalar `may_hold_scalar` across built and
    /// mapped filters for edge, prefetch-ring, chunk-boundary, and multi-chunk lengths, and
    /// `Seeder::query_kmer_hashes_batched::<HASH_BATCH>` emits exact 256-hash batches.
    #[test]
    fn filter_hashes_matches_filter_batch_and_scalar() {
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

        // Verify `query_kmer_hashes_batched::<HASH_BATCH>` (256) matches `query_kmers` bit-for-bit
        // including low-complexity salted runs and N breaks.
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
        seeder.query_kmer_hashes_batched::<HASH_BATCH>(&probe_seq, |chunk| {
            assert!(!chunk.is_empty() && chunk.len() <= HASH_BATCH);
            saw_full_batch |= chunk.len() == HASH_BATCH;
            got_qhashes.extend_from_slice(chunk);
        });
        assert!(saw_full_batch);
        assert_eq!(got_qhashes, exp_qhashes);

        let lengths = [
            0usize, 1, 2, 7, 23, 24, 25, 31, 32, 33, 64, 128, 255, 256, 257, 512, 513,
        ];
        for filter in [&built, &mapped] {
            for &len in &lengths {
                let slice = &raw_hashes[..len];
                let pairs: Vec<(u64, u64)> = slice.iter().map(|&h| (seed_key(h), h)).collect();
                let expected_scalar: Vec<(u64, u64)> = pairs
                    .iter()
                    .copied()
                    .filter(|&(key, _)| filter.may_hold_scalar(key))
                    .collect();
                let mut got_batch = Vec::new();
                filter.filter_batch(&pairs, &mut got_batch);
                let mut got_hashes = Vec::new();
                filter.filter_hashes(slice, &mut got_hashes);
                assert_eq!(
                    got_hashes, expected_scalar,
                    "filter_hashes scalar len={len}"
                );
                assert_eq!(got_hashes, got_batch, "filter_hashes batch len={len}");
                #[cfg(target_arch = "x86_64")]
                {
                    let mut got_scalar_pf = Vec::new();
                    filter.filter_hashes_prefetch_scalar(slice, &mut got_scalar_pf);
                    assert_eq!(
                        got_scalar_pf, expected_scalar,
                        "filter_hashes_prefetch_scalar len={len}"
                    );
                }
            }
        }
    }
}
