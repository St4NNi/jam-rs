//! Spill seed records by tier and key range, count locations and rank color sets,
//! then stream the encoded buckets to the seeds file.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::bits::BitWriter;
use super::buckets::{NO_POSTING, encode_locator_bucket, encode_posting, encode_sketch_bucket};
use super::color_table::{ColorCounter, ColorTable, LocalColorCounter};
use super::locator_sets::{SetCounter, SetTable, count_budget};
use super::manifest::{Parameters, choose_bucket_bits};
use super::order::{AnchorStore, ContigMap, ContigMaps, SketchStore, anchor_of};
use super::seed_file::OverflowFilter;
use super::seed_writer::{SeedFileShape, SeedWriter, WrittenSeeds};
use super::{AtPath, IndexError};
use crate::FastMap;
use crate::radix::{sort_keys, sort_positions};
use crate::seeds::KeyWidths;
use crate::storage::lock;
use rayon::prelude::*;
use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicU64, AtomicUsize, Ordering};
use std::sync::{Condvar, Mutex, PoisonError};

/// Main tier spill partitions: 2^12 = 4,096 files (top 12 bits of a main-tier key).
const PARTITION_BITS: u32 = 12;
/// Units that the counting pass may claim past the first unit whose postings are not merged.
/// It keeps a slow early unit from holding the counters of thousands behind it.
const COUNT_WINDOW: usize = 64;
/// Overflow tier spill partitions: 2^8 = 256 files (top 8 bits; next 4 bits live in run headers).
const OVERFLOW_PARTITION_BITS: u32 = 8;
/// Maximum records per overflow run header (28-bit count; top 4 bits carry the sub-partition).
const MAX_OVERFLOW_RUN: usize = (1 << 28) - 1;
/// Units encoded per parallel round, so encoded buckets wait in memory only briefly.
const WRITE_ROUND: usize = 64;
/// Limit encoded color sets retained by one worker before a merge.
const LOCAL_FLUSH_BYTES: usize = 16 << 20;
/// Limit dense location counts to eight megabytes per worker before switching to sparse counts.
const DENSE_ENTRIES: u64 = 1_000_000;
/// Minimum slice length for LSD radix sort of `SpillRecord` slices.
const SPILL_RADIX_THRESHOLD: usize = 256;
/// Minimum slice length for LSD radix sort of `(key, location)` slices in `push_entry`.
const ENTRY_RADIX_THRESHOLD: usize = 512;
/// Set in the entry of a run whose locations are bins although the spill holds positions: the
/// part of an entry past 2^32 bases.
pub(crate) const COARSE: u32 = 1 << 31;

/// How the locations of a spill that holds positions become bins: through the contig map of
/// their entry, by input entry, or else by their bin bits alone.
#[derive(Clone, Copy)]
struct Positions<'a> {
    bin_bits: u32,
    maps: Option<&'a ContigMaps>,
}

impl Positions<'_> {
    /// The bin of `value` in a run whose entry has the contig map `map`, or none, and that is
    /// `coarse` or not.
    #[inline]
    fn bin_of(&self, map: Option<&ContigMap>, coarse: bool, value: u32) -> u32 {
        match (coarse, map) {
            (true, _) => value,
            (false, Some(map)) => map.bin_of(u64::from(value), self.bin_bits),
            (false, None) => value >> self.bin_bits,
        }
    }
}

/// One globally deduplicated seed location read back from a spill partition.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd)]
struct SpillRecord {
    key: u64,
    entry: u32,
    location: u32,
}

/// Buffers shared by both tiers and successive batches of an entry worker.
#[derive(Default)]
pub(crate) struct SpillScratch {
    radix: Vec<(u64, u32)>,
    bytes: Vec<u8>,
    sketch: Vec<u64>,
}

/// Bounded memory cache holding sorted, deduplicated spill partitions between Pass 1 and Pass 2
/// so Pass 2 avoids re-reading and re-sorting spill files when free RAM permits.
struct SpillCache {
    tiers: [Vec<Mutex<Option<Vec<SpillRecord>>>>; 2],
    used: AtomicUsize,
    budget: usize,
}

impl SpillCache {
    fn new(counts: [usize; 2], budget: usize) -> Self {
        let make = |n| (0..n).map(|_| Mutex::new(None)).collect();
        Self {
            tiers: [make(counts[0]), make(counts[1])],
            used: AtomicUsize::new(0),
            budget,
        }
    }

    fn put(&self, tier: usize, part: usize, records: &mut Vec<SpillRecord>) {
        if records.is_empty() {
            *lock(&self.tiers[tier][part]) = Some(Vec::new());
            return;
        }
        // Take in place only with <= 25% slack; otherwise copy exact so budget matches capacity.
        let tight = records.capacity() <= records.len() + records.len() / 4 + 64;
        let need = if tight {
            records.capacity()
        } else {
            records.len()
        } * size_of::<SpillRecord>();
        let reserved = self
            .used
            .try_update(Ordering::Relaxed, Ordering::Relaxed, |cur| {
                cur.checked_add(need).filter(|&next| next <= self.budget)
            });
        if reserved.is_err() {
            return;
        }
        let saved = if tight {
            std::mem::take(records)
        } else {
            let mut exact = Vec::with_capacity(records.len());
            exact.extend_from_slice(records);
            exact
        };
        let actual = saved.capacity() * size_of::<SpillRecord>();
        match actual.cmp(&need) {
            std::cmp::Ordering::Greater => {
                self.used.fetch_add(actual - need, Ordering::Relaxed);
            }
            std::cmp::Ordering::Less => {
                self.used.fetch_sub(need - actual, Ordering::Relaxed);
            }
            std::cmp::Ordering::Equal => {}
        }
        *lock(&self.tiers[tier][part]) = Some(saved);
    }

    fn take(&self, tier: usize, part: usize) -> Option<Vec<SpillRecord>> {
        let records = lock(&self.tiers[tier][part]).take()?;
        let bytes = records.capacity() * size_of::<SpillRecord>();
        if bytes > 0 {
            self.used.fetch_sub(bytes, Ordering::Relaxed);
        }
        Some(records)
    }
}

/// Memory budget for caching sorted spill partitions between Pass 1 and Pass 2 (`<= 192 MiB`).
fn cache_budget(free: Option<u64>) -> usize {
    free.map_or(192 << 20, |free| (free / 6).min(192 << 20)) as usize
}

/// Reusable per-thread buffers for reading and radix-sorting spill partitions.
#[derive(Default)]
struct SpillReadScratch {
    bytes: Vec<u8>,
    records: Vec<SpillRecord>,
    radix: Vec<SpillRecord>,
}

/// Most keys are unique. Sort the secondary fields only within equal-key runs.
fn radix_sort_spill_records(records: &mut [SpillRecord], scratch: &mut Vec<SpillRecord>) {
    if records.len() < SPILL_RADIX_THRESHOLD || records.len() >= u32::MAX as usize {
        records.sort_unstable();
        return;
    }
    sort_keys(records, scratch, |record| record.key);
    let secondary = |record: &SpillRecord| (record.entry, record.location);
    for run in records.chunk_by_mut(|left, right| left.key == right.key) {
        match run {
            [left, right] if secondary(left) > secondary(right) => std::mem::swap(left, right),
            [_, _, _, ..] => run.sort_unstable_by_key(secondary),
            _ => {}
        }
    }
}

fn radix_sort_key_locs(records: &mut [(u64, u32)], scratch: &mut Vec<(u64, u32)>) {
    if records.len() < ENTRY_RADIX_THRESHOLD || records.len() >= u32::MAX as usize {
        records.sort_unstable();
        return;
    }
    sort_keys(records, scratch, |record| record.0);
    sort_positions(records);
}

/// Totals of a written seeds file.
#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub(crate) struct SeedTotals {
    /// Distinct seed keys across both tiers.
    pub(crate) seeds: u64,
    pub(crate) color_sets: u64,
    pub(crate) bucket_bits: u8,
    /// Globally deduplicated `(key, location)` count per entry.
    pub(crate) entry_seed_locations: Vec<u64>,
}

/// Seed records of a shard being built, in temporary files by tier and key range. Each flushed
/// batch writes an 8-byte run header, 8-byte `(key_low32 << 32) | loc` records (half the disk
/// traffic of 16-byte records), then the key bits above those of each record, bit-packed.
pub(crate) struct SeedSpill {
    directory: tempfile::TempDir,
    widths: KeyWidths,
    /// How the files of the main and of the overflow tier split their keys.
    splits: [KeySplit; 2],
    paths: [Vec<PathBuf>; 2],
    writers: [Vec<Mutex<BufWriter<File>>>; 2],
    /// Sketches of the spilled keys of each entry, when the build orders its entries.
    sketches: Option<SketchStore>,
    /// Whether records hold positions instead of bins.
    positions: bool,
    /// Anchors of each entry in a spill of positions, until taken.
    anchors: Option<AnchorStore>,
}

impl SeedSpill {
    /// Creates the spill files of keys of `widths` in `temporary_directory`, which also sketch
    /// the keys of each entry when `sketches` is set, and keep anchors when `positions` is set:
    /// records then hold positions in the entry, below 2^32, or bins in runs marked `COARSE`.
    pub(crate) fn create(
        temporary_directory: &Path,
        widths: KeyWidths,
        sketches: bool,
        positions: bool,
    ) -> Result<Self, IndexError> {
        let directory = tempfile::Builder::new()
            .prefix("jam-spill")
            .tempdir_in(temporary_directory)
            .at(temporary_directory)?;
        let make = |prefix: &str, count: usize, buf: usize| -> Result<_, IndexError> {
            let paths: Vec<PathBuf> = (0..count)
                .map(|part| directory.path().join(format!("{prefix}-{part:04}")))
                .collect();
            let writers = (paths.iter())
                .map(|path| {
                    let file = File::create_new(path).at(path)?;
                    Ok(Mutex::new(BufWriter::with_capacity(buf, file)))
                })
                .collect::<Result<Vec<_>, IndexError>>()?;
            Ok((paths, writers))
        };
        let splits = [
            KeySplit::new(widths.main, PARTITION_BITS),
            KeySplit::new(widths.overflow, OVERFLOW_PARTITION_BITS),
        ];
        let (main_paths, main_writers) = make("main", 1 << splits[0].file_bits, 1 << 14)?;
        let (overflow_paths, overflow_writers) =
            make("overflow", 1 << splits[1].file_bits, 1 << 14)?;
        Ok(Self {
            directory,
            widths,
            splits,
            paths: [main_paths, overflow_paths],
            writers: [main_writers, overflow_writers],
            sketches: sketches.then(SketchStore::new),
            positions,
            anchors: positions.then(AnchorStore::new),
        })
    }

    /// Flushes and closes all spill writers so buffers and descriptors drop before Pass 2.
    pub(crate) fn flush_writers(&mut self) -> Result<(), IndexError> {
        for (writers, paths) in self.writers.iter_mut().zip(&self.paths) {
            for (writer, path) in writers.drain(..).zip(paths) {
                let writer = writer.into_inner().unwrap_or_else(PoisonError::into_inner);
                writer
                    .into_inner()
                    .map_err(|error| error.into_error())
                    .at(path)?;
            }
        }
        Ok(())
    }

    /// The sorted anchors of each entry with any, empty when the spill keeps none.
    pub(crate) fn take_anchors(&mut self) -> FastMap<u32, Vec<u64>> {
        self.anchors
            .take()
            .map(AnchorStore::take)
            .unwrap_or_default()
    }

    /// The sketches of entries `0..entries`, empty when the spill keeps none.
    pub(crate) fn take_sketches(&mut self, entries: usize) -> Vec<Vec<u64>> {
        match self.sketches.take() {
            Some(store) => store.take(entries),
            None => vec![Vec::new(); entries],
        }
    }

    /// Sorts, deduplicates, and spills a batch of `(tagged_key, location)` pairs for `entry`,
    /// which carries `COARSE` when they are bins in a spill of positions, clearing `records`.
    pub(crate) fn push_entry(
        &self,
        entry: u32,
        records: &mut Vec<(u64, u32)>,
    ) -> Result<(), IndexError> {
        self.push_buffered(entry, records, &mut SpillScratch::default())
    }

    /// As [`Self::push_entry`], reusing the worker's sort and output buffers.
    pub(crate) fn push_buffered(
        &self,
        entry: u32,
        records: &mut Vec<(u64, u32)>,
        scratch: &mut SpillScratch,
    ) -> Result<(), IndexError> {
        if records.is_empty() {
            return Ok(());
        }
        let coarse = self.positions && entry & COARSE != 0;
        let input = if coarse { entry & !COARSE } else { entry };
        radix_sort_key_locs(records, &mut scratch.radix);
        records.dedup();
        if let Some(store) = &self.sketches {
            let keys = records.chunk_by(|a, b| a.0 == b.0).map(|run| run[0].0);
            store.add_keys(input, keys, &mut scratch.sketch);
        }
        if let Some(store) = self.anchors.as_ref().filter(|_| !coarse) {
            scratch.sketch.clear();
            let anchors = records.iter().filter_map(|&(key, at)| anchor_of(key, at));
            scratch.sketch.extend(anchors);
            store.add(entry, &scratch.sketch);
        }
        let split = records.partition_point(|&(key, _)| !self.widths.is_overflow(key));
        let (main, overflow) = records.split_at(split);
        self.push_tier(entry, main, 0, &mut scratch.bytes)?;
        self.push_tier(entry, overflow, 1, &mut scratch.bytes)?;
        records.clear();
        Ok(())
    }

    /// Spills the records of one tier, ascending by key, as runs in the files their keys pick.
    fn push_tier(
        &self,
        entry: u32,
        records: &[(u64, u32)],
        tier: usize,
        bytes: &mut Vec<u8>,
    ) -> Result<(), IndexError> {
        let split = self.splits[tier];
        let (paths, writers) = (&self.paths[tier], &self.writers[tier]);
        let prefix = |record: &(u64, u32)| self.widths.payload(record.0) >> split.rest();
        let most = match split.part_bits {
            0 => u32::MAX as usize,
            _ => MAX_OVERFLOW_RUN,
        };
        let high = split.high();
        for group in records.chunk_by(|a, b| prefix(a) == prefix(b)) {
            let top = prefix(&group[0]);
            let file = (top >> split.part_bits) as usize;
            let part = (top & ((1 << split.part_bits) - 1)) as u32;
            for chunk in group.chunks(most) {
                bytes.clear();
                let count = chunk.len();
                bytes.reserve(8 + 8 * count + (count * high as usize).div_ceil(8));
                bytes.extend_from_slice(&entry.to_le_bytes());
                bytes.extend_from_slice(&((part << 28) | chunk.len() as u32).to_le_bytes());
                for &(key, location) in chunk {
                    let packed = (u64::from(key as u32) << 32) | u64::from(location);
                    bytes.extend_from_slice(&packed.to_le_bytes());
                }
                if high != 0 {
                    let mut writer = BitWriter::new(bytes);
                    for &(key, _) in chunk {
                        writer.push(self.widths.payload(key) >> 32, high);
                    }
                    writer.finish();
                }
                lock(&writers[file]).write_all(bytes).at(&paths[file])?;
            }
        }
        Ok(())
    }

    /// Writes the seeds of the index file at `path` from the spilled records, up to the manifest,
    /// and returns their totals. Records take the physical entry ids of `remap`, so the order
    /// needs no second pass over the input, and positions the bins of the contig maps `maps`.
    pub(crate) fn write(
        self,
        path: &Path,
        forced_bucket_bits: Option<u8>,
        parameters: &Parameters,
        entries: u64,
        locators: bool,
        (remap, maps): (Option<&[u32]>, Option<&ContigMaps>),
    ) -> Result<(SeedTotals, WrittenSeeds), IndexError> {
        let budget = cache_budget(crate::cli::memory::free_room());
        self.write_cached(
            path,
            forced_bucket_bits,
            parameters,
            entries,
            locators,
            (remap, maps),
            budget,
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn write_cached(
        mut self,
        path: &Path,
        forced_bucket_bits: Option<u8>,
        parameters: &Parameters,
        entries: u64,
        locators: bool,
        (remap, maps): (Option<&[u32]>, Option<&ContigMaps>),
        spill_budget: usize,
    ) -> Result<(SeedTotals, WrittenSeeds), IndexError> {
        let positions = (self.positions).then_some(Positions {
            bin_bits: u32::from(parameters.bin_bits),
            maps,
        });
        if remap.is_some_and(|remap| remap.len() as u64 != entries) {
            return Err(IndexError::Input("an entry order of another shard".into()));
        }
        self.flush_writers()?;
        let tiers = self.paths.each_ref().map(Vec::as_slice);
        let cache = (spill_budget > 0)
            .then(|| SpillCache::new([tiers[0].len(), tiers[1].len()], spill_budget));
        let Counted {
            colors,
            postings,
            seeds: (main_seeds, overflow_seeds),
            entry_locations: entry_seed_locations,
        } = count_color_sets(
            (tiers, self.splits),
            (entries, locators),
            (remap, positions),
            count_budget(),
            cache.as_ref(),
        )?;
        let widths = self.widths;
        let bucket_bits = match forced_bucket_bits {
            Some(bits) => u32::from(bits),
            None => u32::from(choose_bucket_bits(main_seeds)).min(widths.main),
        };
        let overflow_bucket_bits = if overflow_seeds == 0 {
            0
        } else {
            u32::from(choose_bucket_bits(overflow_seeds)).min(widths.overflow)
        };
        let shape = SeedFileShape {
            bucket_bits,
            overflow_bucket_bits,
            widths,
            page_bits: u32::from(parameters.page_bits),
            locator_page_bits: u32::from(parameters.locator_page_bits),
            gate_ranks: parameters.scheme.gate_ranks,
            entries,
            locators,
        };
        let mut writer = SeedWriter::create(path, self.directory.path(), shape)?;
        let main_units = Units {
            tier: 0,
            paths: tiers[0],
            split: self.splits[0],
            bucket_bits,
            remap,
            positions,
            cache: cache.as_ref(),
        };
        let any_named = AtomicBool::new(false);
        let encoding = Encoding {
            colors: &colors,
            postings: locators.then_some(&postings),
            any_named: &any_named,
        };
        let written_main = stream_tier(&main_units, encoding, &mut writer, None)?;
        let mut overflow_filter = OverflowFilter::new(overflow_seeds);
        let mut written_overflow = 0u64;
        if overflow_bucket_bits > 0 {
            let overflow_units = Units {
                tier: 1,
                paths: tiers[1],
                split: self.splits[1],
                bucket_bits: overflow_bucket_bits,
                remap,
                positions,
                cache: cache.as_ref(),
            };
            written_overflow = stream_tier(
                &overflow_units,
                encoding,
                &mut writer,
                Some(&mut overflow_filter),
            )?;
        }
        drop(cache);
        let empty = SetTable::default();
        let active_postings = if any_named.load(Ordering::Relaxed) {
            &postings
        } else {
            &empty
        };
        let written = writer.finish(&overflow_filter, colors.sets(), active_postings)?;
        let totals = SeedTotals {
            seeds: written_main + written_overflow,
            color_sets: entries + colors.len() as u64,
            bucket_bits: bucket_bits as u8,
            entry_seed_locations,
        };
        Ok((totals, written))
    }
}

/// How the spill files of one tier split keys of `bits` bits: the top bits pick a file and, in the
/// overflow tier, a part that the run header names; a record holds the low 32 bits of the rest.
#[derive(Clone, Copy, Debug)]
struct KeySplit {
    bits: u32,
    file_bits: u32,
    part_bits: u32,
}

impl KeySplit {
    /// The split of keys of `bits` bits, with at most `file_bits` of their top 12 bits in files.
    fn new(bits: u32, file_bits: u32) -> Self {
        let prefix = PARTITION_BITS.min(bits);
        let file_bits = file_bits.min(prefix);
        Self {
            bits,
            file_bits,
            part_bits: prefix - file_bits,
        }
    }

    /// Bits of a key below its file and part.
    fn rest(self) -> u32 {
        self.bits - self.file_bits - self.part_bits
    }

    /// Bits of a key above the low 32 of its rest, packed after the records of a run.
    fn high(self) -> u32 {
        self.rest().saturating_sub(32)
    }
}

/// The spill files of one tier grouped into units.
struct Units<'a> {
    tier: usize,
    paths: &'a [PathBuf],
    split: KeySplit,
    bucket_bits: u32,
    /// Physical entry id of each spilled entry id.
    remap: Option<&'a [u32]>,
    /// How locations become bins in a spill of positions.
    positions: Option<Positions<'a>>,
    /// Optional Pass-1 sorted partition cache consumed once in Pass 2.
    cache: Option<&'a SpillCache>,
}

impl Units<'_> {
    fn count(&self) -> usize {
        1 << self.bucket_bits.min(self.split.file_bits)
    }

    fn read_into(&self, unit: usize, scratch: &mut SpillReadScratch) -> Result<(), IndexError> {
        let per_unit = self.paths.len() / self.count();
        let first = unit * per_unit;
        if per_unit == 1
            && let Some(cached) = self.cache.and_then(|cache| cache.take(self.tier, first))
        {
            scratch.records = cached;
            return Ok(());
        }
        scratch.records.clear();
        let mut any_disk = false;
        for partition in first..first + per_unit {
            if let Some(cached) = self
                .cache
                .and_then(|cache| cache.take(self.tier, partition))
            {
                scratch.records.extend_from_slice(&cached);
                continue;
            }
            any_disk = true;
            let start = scratch.records.len();
            read_spill_file(
                &self.paths[partition],
                partition,
                self.split,
                &mut scratch.bytes,
                &mut scratch.records,
                (self.remap, self.positions),
            )?;
            // Partitions are disjoint and strictly ascending in top key bits, so sorting each
            // partition slice in place produces a globally sorted unit before deduplication.
            radix_sort_spill_records(&mut scratch.records[start..], &mut scratch.radix);
        }
        if any_disk {
            scratch.records.dedup();
        }
        Ok(())
    }
}

fn read_spill_file(
    path: &Path,
    partition: usize,
    split: KeySplit,
    bytes: &mut Vec<u8>,
    out: &mut Vec<SpillRecord>,
    (remap, positions): (Option<&[u32]>, Option<Positions<'_>>),
) -> Result<(), IndexError> {
    bytes.clear();
    File::open(path)
        .and_then(|mut file| file.read_to_end(bytes))
        .at(path)?;
    let damaged = || IndexError::format("corrupt spill file");
    let (rest, high) = (split.rest(), split.high());
    let low_mask = (1u64 << rest.min(32)) - 1;
    let mut at = 0usize;
    while at < bytes.len() {
        let header = bytes.get(at..at + 8).ok_or_else(damaged)?;
        at += 8;
        let mut entry = u32::from_le_bytes(header[0..4].try_into().unwrap());
        let coarse = positions.is_some() && entry & COARSE != 0;
        if coarse {
            entry &= !COARSE;
        }
        let map = positions.and_then(|positions| positions.maps?.get(&entry));
        let bin = |value: u32| match positions {
            Some(positions) => positions.bin_of(map, coarse, value),
            None => value,
        };
        if let Some(remap) = remap {
            entry = *remap.get(entry as usize).ok_or_else(damaged)?;
        }
        let raw_count = u32::from_le_bytes(header[4..8].try_into().unwrap());
        let (part, count) = match split.part_bits {
            0 => (0, raw_count as usize),
            _ => (
                u64::from(raw_count >> 28),
                (raw_count & 0x0fff_ffff) as usize,
            ),
        };
        let key_prefix = (((partition as u64) << split.part_bits) | part) << rest;
        let pairs = count.checked_mul(8).ok_or_else(damaged)?;
        let tail = (count as u64 * u64::from(high)).div_ceil(8) as usize;
        let end = (at.checked_add(pairs + tail))
            .filter(|&end| end <= bytes.len())
            .ok_or_else(damaged)?;
        out.reserve(count);
        let (chunks, _) = bytes[at..at + pairs].as_chunks::<8>();
        if high == 0 {
            for &chunk in chunks {
                let packed = u64::from_le_bytes(chunk);
                out.push(SpillRecord {
                    key: key_prefix
                        | if rest < 32 {
                            (packed >> 32) & low_mask
                        } else {
                            packed >> 32
                        },
                    entry,
                    location: bin(packed as u32),
                });
            }
        } else {
            let mut reader = BitReader::new(&bytes[at + pairs..end], high);
            for &chunk in chunks {
                let packed = u64::from_le_bytes(chunk);
                out.push(SpillRecord {
                    key: key_prefix | (reader.read() << 32) | (packed >> 32),
                    entry,
                    location: bin(packed as u32),
                });
            }
        }
        at = end;
    }
    Ok(())
}

/// The run length check covers the entire high-bit stream. Only its last word can be short.
struct BitReader<'a> {
    bytes: &'a [u8],
    buffer: u64,
    fill: u32,
    width: u32,
    mask: u64,
}

impl<'a> BitReader<'a> {
    fn new(bytes: &'a [u8], width: u32) -> Self {
        Self {
            bytes,
            buffer: 0,
            fill: 0,
            width,
            mask: (1 << width) - 1,
        }
    }

    #[inline]
    fn read(&mut self) -> u64 {
        let mut value = self.buffer;
        if self.fill < self.width {
            let word = if let Some((head, tail)) = self.bytes.split_first_chunk::<8>() {
                self.bytes = tail;
                u64::from_le_bytes(*head)
            } else {
                let mut padded = [0; 8];
                padded[..self.bytes.len()].copy_from_slice(self.bytes);
                self.bytes = &[];
                u64::from_le_bytes(padded)
            };
            value |= word << self.fill;
            let used = self.width - self.fill;
            self.buffer = word >> used;
            self.fill = 64 - used;
        } else {
            self.buffer >>= self.width;
            self.fill -= self.width;
        }
        value & self.mask
    }
}

fn for_each_key(
    records: &[SpillRecord],
    entries: &mut Vec<u32>,
    mut visit: impl FnMut(u64, &[u32], &[SpillRecord]) -> Result<(), IndexError>,
) -> Result<(), IndexError> {
    for group in records.chunk_by(|a, b| a.key == b.key) {
        entries.clear();
        entries.extend(group.iter().map(|record| record.entry));
        entries.dedup();
        visit(group[0].key, entries, group)?;
    }
    Ok(())
}

/// The postings that the units of both tiers counted, merged in unit order whichever worker
/// finishes first, so a budget keeps the same postings for every thread count. Units are
/// claimed in order, up to `COUNT_WINDOW` past `next`, and only while few bytes wait.
struct OrderedPostings {
    /// The next unit to merge and the next to claim.
    next: usize,
    claimed: usize,
    waiting: BTreeMap<usize, SetCounter>,
    /// Bytes of the waiting counters, and the most past which no unit but `next` is claimed.
    queued: usize,
    queue: usize,
    total: SetCounter,
    stopped: bool,
}

impl OrderedPostings {
    /// Claims the next of `units` units once the window allows; `None` when all are claimed or
    /// the count stopped.
    fn claim(state: &(Mutex<Self>, Condvar), units: usize) -> Option<usize> {
        let mut ordered = lock(&state.0);
        loop {
            if ordered.stopped || ordered.claimed >= units {
                return None;
            }
            let ahead = ordered.claimed < ordered.next + COUNT_WINDOW;
            if ordered.claimed == ordered.next || (ahead && ordered.queued <= ordered.queue) {
                ordered.claimed += 1;
                return Some(ordered.claimed - 1);
            }
            ordered = (state.1.wait(ordered)).unwrap_or_else(PoisonError::into_inner);
        }
    }

    fn deposit(&mut self, unit: usize, counted: SetCounter) {
        self.queued += counted.held_bytes();
        self.waiting.insert(unit, counted);
        while let Some(counted) = self.waiting.remove(&self.next) {
            self.queued -= counted.held_bytes();
            self.total.merge(&counted);
            self.next += 1;
        }
    }

    /// Stops the claims of all workers.
    fn stop(state: &(Mutex<Self>, Condvar)) {
        lock(&state.0).stopped = true;
        state.1.notify_all();
    }
}

/// Stops the claims of all workers when the worker that holds it unwinds, so none waits on it.
struct ClaimGuard<'a>(&'a (Mutex<OrderedPostings>, Condvar));

impl Drop for ClaimGuard<'_> {
    fn drop(&mut self) {
        if std::thread::panicking() {
            OrderedPostings::stop(self.0);
        }
    }
}

/// The posting of the seed of `group`, records of one key sorted by entry and bin, or `None`
/// when the seed is simple: one pair with one bin.
fn posting_of<'a>(group: &[SpillRecord], scratch: &'a mut PostingScratch) -> Option<&'a [u8]> {
    if group.len() == 1 {
        return None;
    }
    let PostingScratch {
        lengths,
        values,
        deltas,
        bytes,
    } = scratch;
    lengths.clear();
    lengths.extend(
        group
            .chunk_by(|a, b| a.entry == b.entry)
            .map(|pair| pair.len() as u32),
    );
    values.clear();
    values.extend(group.iter().map(|record| record.location));
    bytes.clear();
    encode_posting(lengths, values, deltas, bytes);
    Some(bytes)
}

/// Buffers of the posting of one seed.
#[derive(Default)]
struct PostingScratch {
    lengths: Vec<u32>,
    values: Vec<u32>,
    deltas: Vec<u32>,
    bytes: Vec<u8>,
}

/// What the first pass over the spill counts.
struct Counted {
    colors: ColorTable,
    postings: SetTable,
    /// Distinct seeds of the main and of the overflow tier.
    seeds: (u64, u64),
    /// Globally deduplicated seed locations per entry.
    entry_locations: Vec<u64>,
}

/// Counts distinct multi-entry color sets across main and overflow partitions, exact distinct
/// seed counts per tier, globally deduplicated seed location counts per entry, and, when the
/// shard has `locators`, the postings of the seeds that are not simple within `budget` bytes.
fn count_color_sets(
    ([main_paths, overflow_paths], [main_split, overflow_split]): ([&[PathBuf]; 2], [KeySplit; 2]),
    (entries, locators): (u64, bool),
    (remap, positions): (Option<&[u32]>, Option<Positions<'_>>),
    budget: usize,
    cache: Option<&SpillCache>,
) -> Result<Counted, IndexError> {
    let counter = ColorCounter::new();
    // Half the budget for the table, half for the counters that wait to merge.
    let postings = (
        Mutex::new(OrderedPostings {
            next: 0,
            claimed: 0,
            waiting: BTreeMap::new(),
            queued: 0,
            queue: budget / 2,
            total: SetCounter::new(budget / 2),
            stopped: false,
        }),
        Condvar::new(),
    );
    let entry_locations: Vec<AtomicU64> =
        (0..entries as usize).map(|_| AtomicU64::new(0)).collect();
    #[derive(Default)]
    struct Pass1Scratch {
        read: SpillReadScratch,
        entries: Vec<u32>,
        encoded: Vec<u8>,
        local: LocalColorCounter,
        entry_counts: Vec<u64>,
        sparse: FastMap<u32, u64>,
        posting: PostingScratch,
    }
    let tiers = [
        (0, main_paths, main_split),
        (1, overflow_paths, overflow_split),
    ]
    .map(|(tier, paths, split)| Units {
        tier,
        paths,
        split,
        bucket_bits: split.file_bits,
        remap,
        positions,
        cache: None,
    });
    let main_units = tiers[0].count();
    let units = main_units + tiers[1].count();
    // Claim units in order of both tiers while keeping one counter per worker across them.
    let count = || {
        let _guard = ClaimGuard(&postings);
        let mut scratch = Pass1Scratch::default();
        if entries <= DENSE_ENTRIES {
            scratch.entry_counts.resize(entries as usize, 0);
        }
        let mut counts = [0u64; 2];
        let unit_budget = (budget / 2) / COUNT_WINDOW;
        while let Some(unit) = OrderedPostings::claim(&postings, units) {
            let tier = usize::from(unit >= main_units);
            let part = unit - tier * main_units;
            let seeds = &mut counts[tier];
            tiers[tier].read_into(part, &mut scratch.read)?;
            let mut counted = SetCounter::new(unit_budget);
            for_each_key(
                &scratch.read.records,
                &mut scratch.entries,
                |_, members, group| {
                    *seeds += 1;
                    if locators && let Some(posting) = posting_of(group, &mut scratch.posting) {
                        counted.add(posting, 1);
                    }
                    scratch
                        .local
                        .count(members, entries as u32, &mut scratch.encoded)?;
                    if scratch.local.arena_bytes() >= LOCAL_FLUSH_BYTES {
                        counter.merge_local(std::mem::take(&mut scratch.local));
                    }
                    for record in group {
                        if let Some(count) = scratch.entry_counts.get_mut(record.entry as usize) {
                            *count += 1;
                        } else {
                            *scratch.sparse.entry(record.entry).or_default() += 1;
                        }
                    }
                    Ok(())
                },
            )?;
            if let Some(cache) = cache {
                cache.put(tier, part, &mut scratch.read.records);
            }
            lock(&postings.0).deposit(unit, counted);
            postings.1.notify_all();
        }
        counter.merge_local(scratch.local);
        for (slot, count) in entry_locations.iter().zip(scratch.entry_counts) {
            if count != 0 {
                slot.fetch_add(count, Ordering::Relaxed);
            }
        }
        for (entry, count) in scratch.sparse {
            if let Some(slot) = entry_locations.get(entry as usize) {
                slot.fetch_add(count, Ordering::Relaxed);
            }
        }
        Ok::<_, IndexError>(counts)
    };
    let totals = rayon::broadcast(|_| count().inspect_err(|_| OrderedPostings::stop(&postings)));
    let (mut main_seeds, mut overflow_seeds) = (0, 0);
    for total in totals {
        let [main, overflow] = total?;
        main_seeds += main;
        overflow_seeds += overflow;
    }
    let per_entry: Vec<u64> = entry_locations
        .into_iter()
        .map(AtomicU64::into_inner)
        .collect();
    let postings = (postings.0)
        .into_inner()
        .unwrap_or_else(PoisonError::into_inner);
    Ok(Counted {
        colors: counter.finish(entries as u32)?,
        postings: postings.total.finish(),
        seeds: (main_seeds, overflow_seeds),
        entry_locations: per_entry,
    })
}

/// What the buckets of a tier encode with: the ids of the color sets, and the ids of the
/// posting table when the shard has locators.
#[derive(Clone, Copy)]
struct Encoding<'a> {
    colors: &'a ColorTable,
    postings: Option<&'a SetTable>,
    any_named: &'a AtomicBool,
}

struct EncodedBucket {
    bucket: usize,
    seeds: u64,
    sketch: Vec<u8>,
    locators: Vec<u8>,
    /// The seed locations of the locator bucket.
    locations: u64,
    keys: Vec<u64>,
}

fn stream_tier(
    units: &Units<'_>,
    encoding: Encoding<'_>,
    writer: &mut SeedWriter,
    mut filter: Option<&mut OverflowFilter>,
) -> Result<u64, IndexError> {
    let overflow = filter.is_some();
    let all: Vec<usize> = (0..units.count()).collect();
    let (send, receive) = std::sync::mpsc::sync_channel::<Vec<Vec<EncodedBucket>>>(1);
    let (encoded, pushed) = std::thread::scope(|scope| {
        let pushing = scope.spawn(move || {
            let mut seeds = 0u64;
            for unit in receive.into_iter().flatten() {
                for bucket in unit {
                    if let Some(filter) = &mut filter {
                        for key in bucket.keys {
                            filter.insert(key);
                        }
                        writer.push_overflow_bucket(
                            bucket.bucket,
                            &bucket.sketch,
                            &bucket.locators,
                            bucket.locations,
                        )?;
                    } else {
                        let (sketch, locators) = (&bucket.sketch, &bucket.locators);
                        writer.push_bucket(bucket.bucket, sketch, locators, bucket.locations)?;
                    }
                    seeds += bucket.seeds;
                }
            }
            Ok::<_, IndexError>(seeds)
        });
        let mut encoded = Ok(());
        for round in all.chunks(WRITE_ROUND) {
            let round = round
                .par_iter()
                .map_init(SpillReadScratch::default, |scratch, &unit| {
                    encode_unit(units, unit, encoding, overflow, scratch)
                })
                .collect::<Result<Vec<_>, IndexError>>();
            match round.map(|round| send.send(round)) {
                Ok(Ok(())) => {}
                Ok(Err(_)) => break,
                Err(error) => {
                    encoded = Err(error);
                    break;
                }
            }
        }
        drop(send);
        let pushed = (pushing.join()).unwrap_or_else(|panic| std::panic::resume_unwind(panic));
        (encoded, pushed)
    });
    encoded?;
    pushed
}

fn encode_unit(
    units: &Units<'_>,
    unit: usize,
    Encoding {
        colors,
        postings,
        any_named,
    }: Encoding<'_>,
    record_keys: bool,
    scratch: &mut SpillReadScratch,
) -> Result<Vec<EncodedBucket>, IndexError> {
    let locators = postings.is_some();
    let named = postings.filter(|table| !table.is_empty());
    let mut posting = PostingScratch::default();
    let mut ids = Vec::new();
    let mut used_named = false;
    units.read_into(unit, scratch)?;
    let check_bits = units.split.bits - units.bucket_bits;
    let bucket_of = |record: &SpillRecord| (record.key >> check_bits) as usize;
    let mut encoded = Vec::new();
    let mut set = Vec::new();
    let mut key_entries = Vec::new();
    let mut seeds = Vec::new();
    let mut seed_pairs = Vec::new();
    let mut pair_locations = Vec::new();
    let mut values = Vec::new();
    let mut widths = Vec::new();
    for group in scratch
        .records
        .chunk_by(|a, b| bucket_of(a) == bucket_of(b))
    {
        seeds.clear();
        seed_pairs.clear();
        pair_locations.clear();
        values.clear();
        ids.clear();
        let mut keys = Vec::new();
        for_each_key(group, &mut key_entries, |key, entries, records| {
            let id = colors.id_of(entries, &mut set)?;
            seeds.push((key & ((1 << check_bits) - 1), id));
            if record_keys {
                keys.push(key);
            }
            if locators {
                let pair_start = pair_locations.len();
                let val_start = values.len();
                seed_pairs.push(entries.len() as u32);
                for pair in records.chunk_by(|a, b| a.entry == b.entry) {
                    pair_locations.push(pair.len() as u32);
                    values.extend(pair.iter().map(|record| record.location));
                }
                if let Some(table) = named {
                    let id = if values.len() - val_start == 1 {
                        NO_POSTING
                    } else {
                        posting.bytes.clear();
                        encode_posting(
                            &pair_locations[pair_start..],
                            &values[val_start..],
                            &mut posting.deltas,
                            &mut posting.bytes,
                        );
                        table.id_of(&posting.bytes)
                    };
                    ids.push(id);
                }
            }
            Ok(())
        })?;
        let mut bucket = EncodedBucket {
            bucket: bucket_of(&group[0]),
            seeds: seeds.len() as u64,
            sketch: Vec::new(),
            locators: Vec::new(),
            locations: values.len() as u64,
            keys,
        };
        encode_sketch_bucket(&seeds, check_bits, &mut bucket.sketch, &mut widths);
        if locators {
            used_named |= encode_locator_bucket(
                &seed_pairs,
                &pair_locations,
                &values,
                &ids,
                &mut bucket.locators,
                &mut widths,
            );
        }
        encoded.push(bucket);
    }
    if used_named {
        any_named.store(true, Ordering::Relaxed);
    }
    Ok(encoded)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_support::rng;
    use rand::RngExt;

    /// Keys from 41 to 64 bits and repeated locations survive spills and both sort paths.
    /// Truncated runs fail even when the extra key bits occupy a partial byte.
    #[test]
    fn spill_keeps_keys() {
        use crate::index::buckets::LocatorBucket;
        use crate::index::seed_file::SeedFile;
        use std::collections::{BTreeMap, BTreeSet};
        let directory = tempfile::tempdir().unwrap();
        let mut random = rng(0x5a11_0003);
        for (case, (main, overflow)) in [(41, 0), (45, 49), (46, 49), (61, 61), (64, 0)]
            .into_iter()
            .enumerate()
        {
            let widths = KeyWidths { main, overflow };
            let spill = SeedSpill::create(directory.path(), widths, false, false).unwrap();
            // Half of the keys share two prefixes, so their files hold long runs.
            let pool: Vec<u64> = (0..2_000)
                .map(|_| {
                    let overflow = overflow > 0 && random.random_range(0..4) == 0;
                    let bits = if overflow {
                        widths.overflow
                    } else {
                        widths.main
                    };
                    let mut key = random.random::<u64>() >> (64 - bits);
                    if random.random::<bool>() {
                        let low = key & (u64::MAX >> (76 - bits));
                        key = (random.random_range(0..2u64) << (bits - 12)) | low;
                    }
                    (u64::from(overflow) << 63) | key
                })
                .collect();
            let mut expected: BTreeMap<u64, BTreeMap<u32, BTreeSet<u32>>> = BTreeMap::new();
            for entry in 0..3u32 {
                for batch in [300, 3_000] {
                    let mut records: Vec<(u64, u32)> = (0..batch)
                        .map(|_| {
                            (
                                pool[random.random_range(0..pool.len())],
                                random.random_range(0..64),
                            )
                        })
                        .collect();
                    for &(key, location) in &records {
                        let entries = expected.entry(key).or_default();
                        entries.entry(entry).or_default().insert(location);
                    }
                    spill.push_entry(entry, &mut records).unwrap();
                }
            }
            let first = *expected.keys().next().unwrap();
            let file = (first >> spill.splits[0].rest() >> spill.splits[0].part_bits) as usize;
            lock(&spill.writers[0][file]).flush().unwrap();
            let bytes = std::fs::read(&spill.paths[0][file]).unwrap();
            let cut = directory.path().join(format!("cut-{case}"));
            std::fs::write(&cut, &bytes[..bytes.len() - 1]).unwrap();
            let mut scratch = SpillReadScratch::default();
            assert!(
                read_spill_file(
                    &cut,
                    file,
                    spill.splits[0],
                    &mut scratch.bytes,
                    &mut scratch.records,
                    (None, None),
                )
                .is_err()
            );
            let path = directory.path().join(format!("seeds-{case}"));
            let parameters = Parameters {
                scheme: crate::seeds::SeedScheme {
                    gate_ranks: if overflow == 0 { 0 } else { 640 },
                    ..Default::default()
                },
                page_bits: 12,
                ..Parameters::default()
            };
            let entries = if main == 64 { DENSE_ENTRIES + 1 } else { 3 };
            let (totals, written) = spill
                .write(&path, None, &parameters, entries, true, (None, None))
                .unwrap();
            written.append_manifest(b"{}").unwrap();
            assert_eq!(totals.seeds, expected.len() as u64);
            let mut locations = [0u64; 3];
            for entries in expected.values() {
                for (&entry, bins) in entries {
                    locations[entry as usize] += bins.len() as u64;
                }
            }
            assert_eq!(&totals.entry_seed_locations[..3], &locations);
            assert!(
                totals.entry_seed_locations[3..]
                    .iter()
                    .all(|&count| count == 0)
            );
            let file = SeedFile::open(std::sync::Arc::new(std::fs::read(&path).unwrap())).unwrap();
            assert_eq!(file.widths(), widths);
            let keys: Vec<u64> = expected.keys().copied().collect();
            let found = file.find_seeds(&keys).unwrap();
            let ids = found.iter().flatten().map(|stored| stored.color_set);
            let sets = file.read_color_sets(ids).unwrap();
            for ((&key, entries), stored) in expected.iter().zip(found) {
                let stored = stored.unwrap();
                assert_eq!(stored.overflow, widths.is_overflow(key));
                let set = sets.entries(stored.color_set).unwrap();
                assert!(set.iter().eq(entries.keys()), "{key:#x}");
                for (rank, locations) in entries.values().enumerate() {
                    let mut values = Vec::new();
                    let mut visit = |_, bucket: LocatorBucket<'_>| {
                        bucket.locations(stored.place, rank as u32, &mut values)
                    };
                    match stored.overflow {
                        true => file.read_overflow_locator_buckets(&[stored.bucket], &mut visit),
                        false => file.read_locator_buckets(&[stored.bucket], &mut visit),
                    }
                    .unwrap();
                    assert!(values.iter().eq(locations), "{key:#x}");
                }
            }
        }
    }

    /// Seeds whose lists repeat across buckets or are long name postings of the table, and read
    /// back exactly; a damaged posting page fails their reads and a damaged row fails the open.
    #[test]
    fn postings_named_exact() {
        use crate::index::bits::u64_at;
        use crate::index::buckets::LocatorBucket;
        use crate::index::seed_file::{LOCATOR_DIRECTORY, POSTINGS, POSTINGS_AT, SeedFile};
        use crate::storage::{ReadAt, ReadCost};
        use std::collections::{BTreeMap, BTreeSet};
        let directory = tempfile::tempdir().unwrap();
        let mut random = rng(0x5a11_0007);
        let widths = KeyWidths {
            main: 41,
            overflow: 0,
        };
        let spill = SeedSpill::create(directory.path(), widths, false, false).unwrap();
        type Lists = BTreeMap<u32, BTreeSet<u32>>;
        let shape = |random: &mut rand::rngs::StdRng, long: bool| -> Lists {
            let mut lists = Lists::new();
            while lists.len() < 2 {
                let entry = random.random_range(0..3);
                let bins = if long { 6..12 } else { 1..3 };
                for _ in 0..random.random_range(bins) {
                    let bin = random.random_range(0..1 << 20);
                    lists.entry(entry).or_default().insert(bin);
                }
            }
            lists
        };
        let pool: Vec<Lists> = (0..12).map(|_| shape(&mut random, false)).collect();
        let mut expected: BTreeMap<u64, Lists> = BTreeMap::new();
        while expected.len() < 1_500 {
            let key = random.random::<u64>() >> 23;
            let lists = match random.random_range(0..3) {
                0 => [(0, [random.random_range(0..9)].into())].into(),
                1 => pool[random.random_range(0..pool.len())].clone(),
                _ => shape(&mut random, true),
            };
            expected.insert(key, lists);
        }
        for entry in 0..3u32 {
            let mut records: Vec<(u64, u32)> = (expected.iter())
                .flat_map(|(&key, lists)| {
                    let bins = lists.get(&entry).into_iter().flatten();
                    bins.map(move |&bin| (key, bin))
                })
                .collect();
            spill.push_entry(entry, &mut records).unwrap();
        }
        let path = directory.path().join("seeds");
        let parameters = Parameters {
            scheme: crate::seeds::SeedScheme {
                gate_ranks: 0,
                ..Default::default()
            },
            page_bits: 12,
            ..Parameters::default()
        };
        let (_, written) = spill
            .write(&path, Some(8), &parameters, 3, true, (None, None))
            .unwrap();
        written.append_manifest(b"{}").unwrap();
        let bytes = std::fs::read(&path).unwrap();
        let open = |bytes: Vec<u8>| SeedFile::open(std::sync::Arc::new(bytes));
        let file = open(bytes.clone()).unwrap();
        let postings = u64_at(file.header(), POSTINGS_AT).unwrap();
        assert!(postings >= 12, "{postings}");
        let keys: Vec<u64> = expected.keys().copied().collect();
        let read = |file: &SeedFile| -> Result<Vec<Vec<u32>>, IndexError> {
            let found = file.find_seeds(&keys)?;
            let mut lists = Vec::new();
            for (stored, entries) in found.iter().zip(expected.values()) {
                let stored = stored.unwrap();
                for rank in 0..entries.len() as u32 {
                    let mut values = Vec::new();
                    file.read_locator_buckets(&[stored.bucket], |_, bucket: LocatorBucket<'_>| {
                        bucket.locations(stored.place, rank, &mut values)
                    })?;
                    lists.push(values);
                }
            }
            Ok(lists)
        };
        let wanted: Vec<Vec<u32>> = (expected.values())
            .flat_map(|lists| lists.values().map(|bins| bins.iter().copied().collect()))
            .collect();
        assert_eq!(read(&file).unwrap(), wanted);
        struct Remote(Vec<u8>, ReadCost);
        impl ReadAt for Remote {
            fn size(&self) -> u64 {
                self.0.len() as u64
            }
            fn read_exact_at(&self, offset: u64, buffer: &mut [u8]) -> std::io::Result<()> {
                self.0.read_exact_at(offset, buffer)
            }
            fn read_cost(&self) -> ReadCost {
                self.1
            }
        }
        // Remote files fetch the named posting blocks of a read in one batch first.
        for cost in [ReadCost::Request, ReadCost::Network] {
            let remote = SeedFile::open(std::sync::Arc::new(Remote(bytes.clone(), cost))).unwrap();
            assert_eq!(read(&remote).unwrap(), wanted, "{cost:?}");
        }
        let section = file.section_range(POSTINGS);
        let mut damaged = bytes.clone();
        damaged[(section.start + section.end) as usize / 2] ^= 0x10;
        let file = open(damaged).unwrap();
        assert!(matches!(read(&file), Err(IndexError::Checksum(_))));
        let directory = SeedFile::open(std::sync::Arc::new(bytes.clone())).unwrap();
        let rows = directory.section_range(LOCATOR_DIRECTORY);
        let mut damaged = bytes;
        damaged[rows.end as usize - 3] ^= 1;
        assert!(open(damaged).is_err());
    }

    /// The posting table that a budget keeps is the same for every thread count, though each
    /// worker claims units as it finishes, and smaller than the table of an open budget.
    #[test]
    fn postings_thread_exact() {
        let directory = tempfile::tempdir().unwrap();
        let mut random = rng(0x5a11_0008);
        let widths = KeyWidths {
            main: 41,
            overflow: 0,
        };
        let spill = SeedSpill::create(directory.path(), widths, false, false).unwrap();
        let lists: Vec<Vec<u32>> = (0..400)
            .map(|_| {
                (0..random.random_range(2..9))
                    .map(|_| random.random())
                    .collect()
            })
            .collect();
        for entry in 0..3u32 {
            let mut records: Vec<(u64, u32)> = (0..12_000u64)
                .flat_map(|seed| {
                    let key = seed.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 23;
                    let list = &lists[(seed as usize * 7 + entry as usize) % lists.len()];
                    list.iter().map(move |&bin| (key, bin >> (entry * 3)))
                })
                .collect();
            spill.push_entry(entry, &mut records).unwrap();
        }
        for writer in spill.writers.iter().flatten() {
            lock(writer).flush().unwrap();
        }
        let tiers = spill.paths.each_ref().map(Vec::as_slice);
        let table = |threads: usize, budget: usize| -> Vec<Vec<u8>> {
            let pool = rayon::ThreadPoolBuilder::new().num_threads(threads);
            let counted = pool.build().unwrap().install(|| {
                let parts = ((tiers, spill.splits), (3, true), (None, None));
                count_color_sets(parts.0, parts.1, parts.2, budget, None).unwrap()
            });
            counted.postings.postings().map(<[u8]>::to_vec).collect()
        };
        let open = table(1, usize::MAX);
        let small = table(1, 40 << 10);
        assert!(
            !small.is_empty() && small.len() < open.len(),
            "{}",
            small.len()
        );
        for threads in [2, 3, 8] {
            assert!(table(threads, 40 << 10) == small, "{threads} threads");
            assert!(table(threads, usize::MAX) == open, "{threads} threads");
        }
    }

    /// Cached and uncached Pass-1 -> Pass-2 spill writes produce byte-for-byte identical files.
    #[test]
    fn cache_matches_disk() {
        let directory = tempfile::tempdir().unwrap();
        let mut random = rng(0x5a11_0009);
        let widths = KeyWidths {
            main: 45,
            overflow: 49,
        };
        let mut batches = Vec::new();
        for entry in 0..4u32 {
            let mut records = Vec::new();
            for _ in 0..2_500 {
                let ov = random.random_range(0..5) == 0;
                let bits = if ov { widths.overflow } else { widths.main };
                let key = (u64::from(ov) << 63) | (random.random::<u64>() >> (64 - bits));
                records.push((key, random.random_range(0..500)));
            }
            batches.push((entry, records));
        }
        let parameters = Parameters {
            scheme: crate::seeds::SeedScheme {
                gate_ranks: 640,
                ..Default::default()
            },
            page_bits: 12,
            ..Parameters::default()
        };
        let build = |name: &str, budget: usize| -> Vec<u8> {
            let spill = SeedSpill::create(directory.path(), widths, false, false).unwrap();
            for (entry, records) in &batches {
                let mut copy = records.clone();
                spill.push_entry(*entry, &mut copy).unwrap();
            }
            let path = directory.path().join(name);
            let (_, written) = spill
                .write_cached(&path, None, &parameters, 4, true, (None, None), budget)
                .unwrap();
            written.append_manifest(b"{}").unwrap();
            std::fs::read(&path).unwrap()
        };
        assert_eq!(build("disk", 0), build("cached", usize::MAX));
    }

    /// A spill of positions turns them into bins in the stored contig order of each entry's map,
    /// or by the bin bits alone, keeps the bins of coarse runs as they are, and keeps anchors of
    /// positions only.
    #[test]
    fn positions_become_bins() {
        use crate::index::buckets::LocatorBucket;
        use crate::index::seed_file::SeedFile;
        let directory = tempfile::tempdir().unwrap();
        let widths = KeyWidths {
            main: 41,
            overflow: 0,
        };
        let mut spill = SeedSpill::create(directory.path(), widths, false, true).unwrap();
        // Entry 0 stores its contigs of 1,000, 500 and 2,500 bases as the third, first, second.
        let map = ContigMap::new(&[0..1_000, 1_000..1_500, 1_500..4_000], vec![2, 0, 1]);
        let maps: ContigMaps = [(0, map)].into_iter().collect();
        let mut records = vec![(11, 10), (12, 1_200), (13, 1_600), (13, 3_999)];
        spill.push_entry(0, &mut records).unwrap();
        spill
            .push_entry(1, &mut vec![(11, 300), (12, 70_000)])
            .unwrap();
        spill.push_entry(2 | COARSE, &mut vec![(12, 77)]).unwrap();
        let anchors = spill.take_anchors();
        assert!(anchors.keys().all(|&entry| entry < 2));
        let path = directory.path().join("seeds");
        let parameters = Parameters {
            scheme: crate::seeds::SeedScheme {
                gate_ranks: 0,
                ..Default::default()
            },
            bin_bits: 8,
            page_bits: 12,
            ..Parameters::default()
        };
        let (totals, written) = spill
            .write(&path, None, &parameters, 3, true, (None, Some(&maps)))
            .unwrap();
        written.append_manifest(b"{}").unwrap();
        assert_eq!(totals.entry_seed_locations, [4, 2, 1]);
        let file = SeedFile::open(std::sync::Arc::new(std::fs::read(&path).unwrap())).unwrap();
        // Entry 0 moves its first contig to 2,500, its second to 3,500 and its third to 0.
        type Bins<'a> = &'a [(u32, &'a [u32])];
        let expected: [(u64, Bins<'_>); 3] = [
            (11, &[(0, &[2_510 >> 8]), (1, &[300 >> 8])]),
            (12, &[(0, &[3_700 >> 8]), (1, &[70_000 >> 8]), (2, &[77])]),
            (13, &[(0, &[100 >> 8, 2_499 >> 8])]),
        ];
        let keys: Vec<u64> = expected.iter().map(|&(key, _)| key).collect();
        let found = file.find_seeds(&keys).unwrap();
        let ids = found.iter().flatten().map(|stored| stored.color_set);
        let sets = file.read_color_sets(ids).unwrap();
        for ((key, wanted), stored) in expected.into_iter().zip(found) {
            let stored = stored.unwrap();
            let set = sets.entries(stored.color_set).unwrap();
            assert!(
                set.iter().eq(wanted.iter().map(|(entry, _)| entry)),
                "{key}"
            );
            for (rank, &(_, bins)) in wanted.iter().enumerate() {
                let mut values = Vec::new();
                let mut visit = |_, bucket: LocatorBucket<'_>| {
                    bucket.locations(stored.place, rank as u32, &mut values)
                };
                file.read_locator_buckets(&[stored.bucket], &mut visit)
                    .unwrap();
                assert_eq!(values, bins, "key {key} rank {rank}");
            }
        }
    }

    fn assert_spill_radix_matches(mut input: Vec<SpillRecord>, scratch: &mut Vec<SpillRecord>) {
        let mut expected = input.clone();
        expected.sort_unstable();
        radix_sort_spill_records(&mut input, scratch);
        assert_eq!(input, expected);
    }

    fn assert_entry_radix_matches(mut input: Vec<(u64, u32)>, scratch: &mut Vec<(u64, u32)>) {
        let mut expected = input.clone();
        expected.sort_unstable();
        radix_sort_key_locs(&mut input, scratch);
        assert_eq!(input, expected);
    }

    #[test]
    fn equal_key_partition() {
        let records: Vec<_> = (0..4_096)
            .rev()
            .map(|index| SpillRecord {
                key: 42,
                entry: index % 17,
                location: index / 2,
            })
            .collect();
        let pairs = records
            .iter()
            .map(|record| (record.key, record.location))
            .collect();
        assert_spill_radix_matches(records, &mut Vec::new());
        assert_entry_radix_matches(pairs, &mut Vec::new());
    }

    #[test]
    fn radix_sort_spill_records_parity() {
        let mut random = rng(0x5a11_0001);
        let mut scratch = Vec::new();
        // Empty, single, below threshold, boundary, medium, and large random slices.
        for len in [0usize, 1, 2, 17, 255, 256, 257, 4_095, 4_096, 12_345] {
            // Main-partition pattern: constant top 12 bits, 32 varying key bits.
            let prefix = 0xabc_u64 << 32;
            let main: Vec<SpillRecord> = (0..len)
                .map(|_| SpillRecord {
                    key: prefix | u64::from(random.random::<u32>()),
                    entry: random.random_range(0..50_000),
                    location: random.random_range(0..4_000),
                })
                .collect();
            assert_spill_radix_matches(main, &mut scratch);

            // Overflow-partition pattern: constant top 8 bits, 36 varying key bits.
            let ov_prefix = 0x5d_u64 << 36;
            let overflow: Vec<SpillRecord> = (0..len)
                .map(|_| SpillRecord {
                    key: ov_prefix | (random.random::<u64>() & ((1u64 << 36) - 1)),
                    entry: random.random::<u32>(),
                    location: random.random::<u32>(),
                })
                .collect();
            assert_spill_radix_matches(overflow, &mut scratch);
        }

        // Duplicate-heavy slice with many identical keys and tied (entry, location) pairs.
        let dup_keys = [0x10_0000_0001u64, 0x10_0000_0002, 0x1f_ffff_ffff];
        let dups: Vec<SpillRecord> = (0..4_096)
            .map(|_| SpillRecord {
                key: dup_keys[random.random_range(0..dup_keys.len())],
                entry: random.random_range(0..8),
                location: random.random_range(0..4),
            })
            .collect();
        assert_spill_radix_matches(dups, &mut scratch);

        // All-identical slice (0 varying bytes).
        let same = vec![
            SpillRecord {
                key: 0x0123_4567_89ab,
                entry: 42,
                location: 7,
            };
            1_024
        ];
        assert_spill_radix_matches(same, &mut scratch);

        // Full 64-bit random keys + full 32-bit entry and location.
        let full: Vec<SpillRecord> = (0..8_192)
            .map(|_| SpillRecord {
                key: random.random::<u64>(),
                entry: random.random::<u32>(),
                location: random.random::<u32>(),
            })
            .collect();
        assert_spill_radix_matches(full, &mut scratch);
    }

    #[test]
    fn radix_sort_key_locs_parity() {
        let mut random = rng(0x5a11_0002);
        let mut scratch = Vec::new();
        // Empty, small, threshold boundary, medium, and large overflow-mixed tagged keys.
        for len in [0usize, 1, 2, 100, 511, 512, 513, 4_095, 4_096, 15_000] {
            let mixed: Vec<(u64, u32)> = (0..len)
                .map(|_| {
                    let overflow = u64::from(random.random_range(0..4u32) == 0) << 63;
                    let raw = random.random::<u64>() >> 3;
                    (overflow | raw, random.random_range(0..10_000))
                })
                .collect();
            assert_entry_radix_matches(mixed, &mut scratch);
        }

        // Duplicate-heavy slice with identical keys and varying/duplicate locations.
        let pool: Vec<u64> = (0..16)
            .map(|i| {
                let overflow = u64::from(i % 2 == 0) << 63;
                overflow | (random.random::<u64>() >> 3)
            })
            .collect();
        let dups: Vec<(u64, u32)> = (0..5_000)
            .map(|_| {
                (
                    pool[random.random_range(0..pool.len())],
                    random.random_range(0..32),
                )
            })
            .collect();
        assert_entry_radix_matches(dups, &mut scratch);

        // All-identical slice (0 varying bytes).
        assert_entry_radix_matches(vec![(0x1_0000_0000_0042, 99); 1_024], &mut scratch);

        // Full 64-bit keys + full 32-bit locations.
        let full: Vec<(u64, u32)> = (0..2_048)
            .map(|_| (random.random::<u64>(), random.random::<u32>()))
            .collect();
        assert_entry_radix_matches(full, &mut scratch);
    }

    #[test]
    fn spill_cache_capacity() {
        assert_eq!(cache_budget(None), 192 << 20);
        assert_eq!(cache_budget(Some(16 << 30)), 192 << 20);
        assert_eq!(cache_budget(Some(600 << 20)), 100 << 20);
        let item = size_of::<SpillRecord>();
        let cache = SpillCache::new([4, 0], 100 * item);
        // Oversized buffer copies tightly so capacity stays within budget.
        let mut big = Vec::with_capacity(1_000);
        big.resize(
            40,
            SpillRecord {
                key: 1,
                entry: 0,
                location: 0,
            },
        );
        cache.put(0, 0, &mut big);
        assert_eq!(big.capacity(), 1_000);
        assert_eq!(cache.used.load(Ordering::Relaxed), 40 * item);
        // Tight buffer is taken in place and charged by full capacity.
        let mut tight = Vec::with_capacity(55);
        tight.resize(
            50,
            SpillRecord {
                key: 2,
                entry: 0,
                location: 1,
            },
        );
        cache.put(0, 1, &mut tight);
        assert_eq!(tight.capacity(), 0);
        assert_eq!(cache.used.load(Ordering::Relaxed), 95 * item);
        // A third insert exceeding the budget is skipped.
        let mut extra = vec![
            SpillRecord {
                key: 3,
                entry: 0,
                location: 2,
            };
            10
        ];
        cache.put(0, 2, &mut extra);
        assert!(cache.take(0, 2).is_none());
        assert_eq!(cache.take(0, 0).unwrap().len(), 40);
        assert_eq!(cache.take(0, 1).unwrap().len(), 50);
        assert_eq!(cache.used.load(Ordering::Relaxed), 0);
    }
}
