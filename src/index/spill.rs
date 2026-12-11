//! Builds the seeds file of a shard from 8-byte seed records spilled to temporary files by tier
//! and key range: Pass 1 counts per-entry seed locations and ranks multi-entry color sets, Pass 2
//! encodes and streams buckets directly to the output seeds file.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::buckets::{encode_locator_bucket, encode_sketch_bucket};
use super::color_table::{ColorCounter, ColorTable, LocalColorCounter};
use super::manifest::{Parameters, choose_bucket_bits};
use super::seed_file::{
    OverflowFilter, TIER_KEY_BITS, encode_color_set, is_overflow_key, tier_key,
};
use super::seed_writer::{SeedFileShape, SeedWriter, WrittenSeeds};
use super::{AtPath, IndexError};
use crate::FastMap;
use crate::storage::lock;
use rayon::prelude::*;
use std::fs::File;
use std::io::{BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Mutex, PoisonError};

/// Main tier spill partitions: 2^12 = 4,096 files (top 12 bits of the 44-bit tier key).
const PARTITION_BITS: u32 = 12;
/// Overflow tier spill partitions: 2^8 = 256 files (top 8 bits; next 4 bits live in run headers).
const OVERFLOW_PARTITION_BITS: u32 = 8;
/// Maximum records per overflow run header (28-bit count; top 4 bits carry the sub-partition).
const MAX_OVERFLOW_RUN: usize = (1 << 28) - 1;
/// Units encoded per parallel round, so encoded buckets wait in memory only briefly.
const WRITE_ROUND: usize = 64;
/// Minimum slice length for LSD radix sort of `SpillRecord` slices.
const SPILL_RADIX_THRESHOLD: usize = 256;
/// Minimum slice length for LSD radix sort of `(key, location)` slices in `push_entry`.
const ENTRY_RADIX_THRESHOLD: usize = 512;

/// One globally deduplicated seed location read back from a spill partition.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd)]
struct SpillRecord {
    key: u64,
    entry: u32,
    location: u32,
}

/// Reusable per-thread buffers for reading and radix-sorting spill partitions.
#[derive(Default)]
struct SpillReadScratch {
    bytes: Vec<u8>,
    records: Vec<SpillRecord>,
    radix: Vec<SpillRecord>,
}

/// Converts a 256-bucket frequency histogram into exclusive prefix sums in place.
#[inline]
fn prefix_sum_256(hist: &mut [u32; 256]) {
    let mut sum = 0u32;
    for slot in hist.iter_mut() {
        let count = *slot;
        *slot = sum;
        sum += count;
    }
}

/// LSD radix sort for `SpillRecord` in exact `(key, entry, location)` ascending order, skipping
/// bytes that are constant across the slice and reusing `scratch` as a ping-pong buffer.
fn radix_sort_spill_records(records: &mut [SpillRecord], scratch: &mut Vec<SpillRecord>) {
    let len = records.len();
    if len < SPILL_RADIX_THRESHOLD || len >= u32::MAX as usize {
        records.sort_unstable();
        return;
    }
    let first = records[0];
    let (mut loc_diff, mut entry_diff, mut key_diff) = (0u32, 0u32, 0u64);
    for rec in &records[1..] {
        loc_diff |= rec.location ^ first.location;
        entry_diff |= rec.entry ^ first.entry;
        key_diff |= rec.key ^ first.key;
    }
    let mut loc_shifts = [0u32; 4];
    let mut n_loc = 0usize;
    for byte in 0..4u32 {
        let shift = byte * 8;
        if (loc_diff >> shift) & 0xff != 0 {
            loc_shifts[n_loc] = shift;
            n_loc += 1;
        }
    }
    let mut entry_shifts = [0u32; 4];
    let mut n_entry = 0usize;
    for byte in 0..4u32 {
        let shift = byte * 8;
        if (entry_diff >> shift) & 0xff != 0 {
            entry_shifts[n_entry] = shift;
            n_entry += 1;
        }
    }
    let mut key_shifts = [0u32; 8];
    let mut n_key = 0usize;
    for byte in 0..8u32 {
        let shift = byte * 8;
        if (key_diff >> shift) & 0xff != 0 {
            key_shifts[n_key] = shift;
            n_key += 1;
        }
    }
    if n_loc == 0 && n_entry == 0 && n_key == 0 {
        return;
    }

    let mut loc_hists = [[0u32; 256]; 4];
    let mut entry_hists = [[0u32; 256]; 4];
    let mut key_hists = [[0u32; 256]; 8];
    for rec in records.iter() {
        for i in 0..n_loc {
            loc_hists[i][((rec.location >> loc_shifts[i]) & 0xff) as usize] += 1;
        }
        for i in 0..n_entry {
            entry_hists[i][((rec.entry >> entry_shifts[i]) & 0xff) as usize] += 1;
        }
        for i in 0..n_key {
            key_hists[i][((rec.key >> key_shifts[i]) & 0xff) as usize] += 1;
        }
    }
    for hist in &mut loc_hists[..n_loc] {
        prefix_sum_256(hist);
    }
    for hist in &mut entry_hists[..n_entry] {
        prefix_sum_256(hist);
    }
    for hist in &mut key_hists[..n_key] {
        prefix_sum_256(hist);
    }

    if scratch.len() < len {
        scratch.resize(len, first);
    }
    let buf = &mut scratch[..len];
    let mut in_scratch = false;

    for i in 0..n_loc {
        let shift = loc_shifts[i];
        let offsets = &mut loc_hists[i];
        let (src, dst): (&[SpillRecord], &mut [SpillRecord]) = if in_scratch {
            (buf, records)
        } else {
            (records, buf)
        };
        for &rec in src {
            let bucket = ((rec.location >> shift) & 0xff) as usize;
            let pos = offsets[bucket] as usize;
            offsets[bucket] = (pos + 1) as u32;
            dst[pos] = rec;
        }
        in_scratch = !in_scratch;
    }
    for i in 0..n_entry {
        let shift = entry_shifts[i];
        let offsets = &mut entry_hists[i];
        let (src, dst): (&[SpillRecord], &mut [SpillRecord]) = if in_scratch {
            (buf, records)
        } else {
            (records, buf)
        };
        for &rec in src {
            let bucket = ((rec.entry >> shift) & 0xff) as usize;
            let pos = offsets[bucket] as usize;
            offsets[bucket] = (pos + 1) as u32;
            dst[pos] = rec;
        }
        in_scratch = !in_scratch;
    }
    for i in 0..n_key {
        let shift = key_shifts[i];
        let offsets = &mut key_hists[i];
        let (src, dst): (&[SpillRecord], &mut [SpillRecord]) = if in_scratch {
            (buf, records)
        } else {
            (records, buf)
        };
        for &rec in src {
            let bucket = ((rec.key >> shift) & 0xff) as usize;
            let pos = offsets[bucket] as usize;
            offsets[bucket] = (pos + 1) as u32;
            dst[pos] = rec;
        }
        in_scratch = !in_scratch;
    }

    if in_scratch {
        records.copy_from_slice(buf);
    }
}

/// LSD radix sort for `(tagged_key, location)` pairs in exact ascending order, skipping constant
/// bytes and reusing `scratch` as a ping-pong buffer.
fn radix_sort_key_locs(records: &mut [(u64, u32)], scratch: &mut Vec<(u64, u32)>) {
    let len = records.len();
    if len < ENTRY_RADIX_THRESHOLD || len >= u32::MAX as usize {
        records.sort_unstable();
        return;
    }
    let first = records[0];
    let (mut key_diff, mut loc_diff) = (0u64, 0u32);
    for &(key, loc) in &records[1..] {
        key_diff |= key ^ first.0;
        loc_diff |= loc ^ first.1;
    }
    let mut loc_shifts = [0u32; 4];
    let mut n_loc = 0usize;
    for byte in 0..4u32 {
        let shift = byte * 8;
        if (loc_diff >> shift) & 0xff != 0 {
            loc_shifts[n_loc] = shift;
            n_loc += 1;
        }
    }
    let mut key_shifts = [0u32; 8];
    let mut n_key = 0usize;
    for byte in 0..8u32 {
        let shift = byte * 8;
        if (key_diff >> shift) & 0xff != 0 {
            key_shifts[n_key] = shift;
            n_key += 1;
        }
    }
    if n_loc == 0 && n_key == 0 {
        return;
    }

    let mut loc_hists = [[0u32; 256]; 4];
    let mut key_hists = [[0u32; 256]; 8];
    for &(key, loc) in records.iter() {
        for i in 0..n_loc {
            loc_hists[i][((loc >> loc_shifts[i]) & 0xff) as usize] += 1;
        }
        for i in 0..n_key {
            key_hists[i][((key >> key_shifts[i]) & 0xff) as usize] += 1;
        }
    }
    for hist in &mut loc_hists[..n_loc] {
        prefix_sum_256(hist);
    }
    for hist in &mut key_hists[..n_key] {
        prefix_sum_256(hist);
    }

    if scratch.len() < len {
        scratch.resize(len, first);
    }
    let buf = &mut scratch[..len];
    let mut in_scratch = false;

    for i in 0..n_loc {
        let shift = loc_shifts[i];
        let offsets = &mut loc_hists[i];
        let (src, dst) = if in_scratch {
            (&*buf, &mut *records)
        } else {
            (&*records, &mut *buf)
        };
        for &rec in src {
            let bucket = ((rec.1 >> shift) & 0xff) as usize;
            let pos = offsets[bucket] as usize;
            offsets[bucket] = (pos + 1) as u32;
            dst[pos] = rec;
        }
        in_scratch = !in_scratch;
    }
    for i in 0..n_key {
        let shift = key_shifts[i];
        let offsets = &mut key_hists[i];
        let (src, dst) = if in_scratch {
            (&*buf, &mut *records)
        } else {
            (&*records, &mut *buf)
        };
        for &rec in src {
            let bucket = ((rec.0 >> shift) & 0xff) as usize;
            let pos = offsets[bucket] as usize;
            offsets[bucket] = (pos + 1) as u32;
            dst[pos] = rec;
        }
        in_scratch = !in_scratch;
    }

    if in_scratch {
        records.copy_from_slice(buf);
    }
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

/// Seed records of a shard being built, in temporary files by tier and key range.
/// Each flushed batch writes an 8-byte run header followed by 8-byte `(key_low32 << 32) | loc`
/// records (half the disk traffic of 16-byte records).
pub(crate) struct SeedSpill {
    directory: tempfile::TempDir,
    main_paths: Vec<PathBuf>,
    main_writers: Vec<Mutex<BufWriter<File>>>,
    overflow_paths: Vec<PathBuf>,
    overflow_writers: Vec<Mutex<BufWriter<File>>>,
}

impl SeedSpill {
    /// Creates the spill files in `temporary_directory`.
    pub(crate) fn create(temporary_directory: &Path) -> Result<Self, IndexError> {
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
        let (main_paths, main_writers) = make("main", 1 << PARTITION_BITS, 1 << 16)?;
        let (overflow_paths, overflow_writers) =
            make("overflow", 1 << OVERFLOW_PARTITION_BITS, 1 << 14)?;
        Ok(Self {
            directory,
            main_paths,
            main_writers,
            overflow_paths,
            overflow_writers,
        })
    }

    /// Sorts, deduplicates, and spills a batch of `(tagged_key, location)` pairs for `entry`,
    /// clearing `records` afterwards.
    pub(crate) fn push_entry(
        &self,
        entry: u32,
        records: &mut Vec<(u64, u32)>,
    ) -> Result<(), IndexError> {
        let mut scratch = Vec::new();
        self.push_entry_with_scratch(entry, records, &mut scratch)
    }

    /// As [`Self::push_entry`], reusing `scratch` as the LSD radix-sort ping-pong buffer.
    pub(crate) fn push_entry_with_scratch(
        &self,
        entry: u32,
        records: &mut Vec<(u64, u32)>,
        scratch: &mut Vec<(u64, u32)>,
    ) -> Result<(), IndexError> {
        if records.is_empty() {
            return Ok(());
        }
        radix_sort_key_locs(records, scratch);
        records.dedup();
        let split = records.partition_point(|&(key, _)| !is_overflow_key(key));
        let (main, overflow) = records.split_at(split);
        Self::push_main(entry, main, &self.main_paths, &self.main_writers)?;
        Self::push_overflow(
            entry,
            overflow,
            &self.overflow_paths,
            &self.overflow_writers,
        )?;
        records.clear();
        Ok(())
    }

    fn push_main(
        entry: u32,
        records: &[(u64, u32)],
        paths: &[PathBuf],
        writers: &[Mutex<BufWriter<File>>],
    ) -> Result<(), IndexError> {
        if records.is_empty() {
            return Ok(());
        }
        let partition = |record: &(u64, u32)| (tier_key(record.0) >> 32) as usize;
        let mut bytes = Vec::new();
        for group in records.chunk_by(|a, b| partition(a) == partition(b)) {
            let index = partition(&group[0]);
            let path = &paths[index];
            for chunk in group.chunks(u32::MAX as usize) {
                bytes.clear();
                bytes.reserve(8 + 8 * chunk.len());
                bytes.extend_from_slice(&entry.to_le_bytes());
                bytes.extend_from_slice(&(chunk.len() as u32).to_le_bytes());
                for &(key, location) in chunk {
                    let packed = (u64::from(key as u32) << 32) | u64::from(location);
                    bytes.extend_from_slice(&packed.to_le_bytes());
                }
                lock(&writers[index]).write_all(&bytes).at(path)?;
            }
        }
        Ok(())
    }

    fn push_overflow(
        entry: u32,
        records: &[(u64, u32)],
        paths: &[PathBuf],
        writers: &[Mutex<BufWriter<File>>],
    ) -> Result<(), IndexError> {
        if records.is_empty() {
            return Ok(());
        }
        let part12 = |record: &(u64, u32)| (tier_key(record.0) >> 32) as usize;
        let mut bytes = Vec::new();
        for group in records.chunk_by(|a, b| part12(a) == part12(b)) {
            let p12 = part12(&group[0]);
            let file_index = p12 >> 4;
            let sub4 = (p12 & 0xf) as u32;
            let path = &paths[file_index];
            for chunk in group.chunks(MAX_OVERFLOW_RUN) {
                bytes.clear();
                bytes.reserve(8 + 8 * chunk.len());
                bytes.extend_from_slice(&entry.to_le_bytes());
                let header = (sub4 << 28) | (chunk.len() as u32);
                bytes.extend_from_slice(&header.to_le_bytes());
                for &(key, location) in chunk {
                    let packed = (u64::from(key as u32) << 32) | u64::from(location);
                    bytes.extend_from_slice(&packed.to_le_bytes());
                }
                lock(&writers[file_index]).write_all(&bytes).at(path)?;
            }
        }
        Ok(())
    }

    /// Writes the seeds of the index file at `path` from the spilled records, up to the manifest,
    /// and returns their totals.
    pub(crate) fn write(
        self,
        path: &Path,
        forced_bucket_bits: Option<u8>,
        parameters: &Parameters,
        entries: u64,
        locators: bool,
    ) -> Result<(SeedTotals, WrittenSeeds), IndexError> {
        for (writer, path) in self
            .main_writers
            .into_iter()
            .zip(&self.main_paths)
            .chain(self.overflow_writers.into_iter().zip(&self.overflow_paths))
        {
            let writer = writer.into_inner().unwrap_or_else(PoisonError::into_inner);
            writer
                .into_inner()
                .map_err(|error| error.into_error())
                .at(path)?;
        }
        let (colors, main_seeds, overflow_seeds, entry_seed_locations) =
            count_color_sets(&self.main_paths, &self.overflow_paths, entries)?;
        let widths = parameters.key_widths();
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
            gate_ranks: parameters.scheme.gate_ranks,
            entries,
            locators,
        };
        let writer = SeedWriter::create(path, self.directory.path(), shape)?;
        let main_units = Units {
            paths: self.main_paths,
            partition_bits: PARTITION_BITS,
            bucket_bits,
            overflow: false,
        };
        let (written_main, mut writer) = stream_tier(&main_units, &colors, locators, writer)?;
        let mut overflow_filter = OverflowFilter::default();
        let mut written_overflow = 0u64;
        if overflow_bucket_bits > 0 {
            let overflow_units = Units {
                paths: self.overflow_paths,
                partition_bits: OVERFLOW_PARTITION_BITS,
                bucket_bits: overflow_bucket_bits,
                overflow: true,
            };
            let (count, filter, returned_writer) =
                stream_overflow(&overflow_units, &colors, locators, writer, overflow_seeds)?;
            written_overflow = count;
            overflow_filter = filter;
            writer = returned_writer;
        }
        let written = writer.finish(&overflow_filter, colors.sets())?;
        let totals = SeedTotals {
            seeds: written_main + written_overflow,
            color_sets: entries + colors.len() as u64,
            bucket_bits: bucket_bits as u8,
            entry_seed_locations,
        };
        Ok((totals, written))
    }
}

/// The spill files of one tier grouped into units.
struct Units {
    paths: Vec<PathBuf>,
    partition_bits: u32,
    bucket_bits: u32,
    overflow: bool,
}

impl Units {
    fn count(&self) -> usize {
        1 << self.bucket_bits.min(self.partition_bits)
    }

    fn read_into(&self, unit: usize, scratch: &mut SpillReadScratch) -> Result<(), IndexError> {
        let per_unit = self.paths.len() / self.count();
        let first = unit * per_unit;
        scratch.records.clear();
        for part_idx in first..first + per_unit {
            let start = scratch.records.len();
            read_spill_file(
                &self.paths[part_idx],
                part_idx,
                self.overflow,
                &mut scratch.bytes,
                &mut scratch.records,
            )?;
            // Partitions are disjoint and strictly ascending in top key bits, so sorting each
            // partition slice in place produces a globally sorted unit before deduplication.
            radix_sort_spill_records(&mut scratch.records[start..], &mut scratch.radix);
        }
        scratch.records.dedup();
        Ok(())
    }
}

fn read_spill_file(
    path: &Path,
    part_idx: usize,
    overflow: bool,
    bytes: &mut Vec<u8>,
    out: &mut Vec<SpillRecord>,
) -> Result<(), IndexError> {
    bytes.clear();
    File::open(path)
        .and_then(|mut file| file.read_to_end(bytes))
        .at(path)?;
    let damaged = || IndexError::format("corrupt spill file");
    let mut at = 0usize;
    while at < bytes.len() {
        let header = bytes.get(at..at + 8).ok_or_else(damaged)?;
        at += 8;
        let entry = u32::from_le_bytes(header[0..4].try_into().unwrap());
        let raw_count = u32::from_le_bytes(header[4..8].try_into().unwrap());
        let (key_prefix, count) = if overflow {
            let sub4 = u64::from(raw_count >> 28);
            let count = (raw_count & 0x0fff_ffff) as usize;
            (((part_idx as u64) << 36) | (sub4 << 32), count)
        } else {
            ((part_idx as u64) << 32, raw_count as usize)
        };
        let payload_bytes = count.checked_mul(8).ok_or_else(damaged)?;
        let payload_end = at
            .checked_add(payload_bytes)
            .filter(|&end| end <= bytes.len())
            .ok_or_else(damaged)?;
        out.reserve(count);
        let (chunks, _) = bytes[at..payload_end].as_chunks::<8>();
        for &chunk in chunks {
            let packed = u64::from_le_bytes(chunk);
            out.push(SpillRecord {
                key: key_prefix | (packed >> 32),
                entry,
                location: packed as u32,
            });
        }
        at = payload_end;
    }
    Ok(())
}

fn read_path_records(
    path: &Path,
    part_idx: usize,
    overflow: bool,
    scratch: &mut SpillReadScratch,
) -> Result<(), IndexError> {
    scratch.records.clear();
    read_spill_file(
        path,
        part_idx,
        overflow,
        &mut scratch.bytes,
        &mut scratch.records,
    )?;
    radix_sort_spill_records(&mut scratch.records, &mut scratch.radix);
    scratch.records.dedup();
    Ok(())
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

/// Counts distinct multi-entry color sets across main and overflow partitions, exact distinct
/// seed counts per tier, and globally deduplicated seed location counts per entry.
fn count_color_sets(
    main_paths: &[PathBuf],
    overflow_paths: &[PathBuf],
    entries: u64,
) -> Result<(ColorTable, u64, u64, Vec<u64>), IndexError> {
    let counter = ColorCounter::new();
    let main_seeds = AtomicU64::new(0);
    let overflow_seeds = AtomicU64::new(0);
    let entry_locations: Vec<AtomicU64> =
        (0..entries as usize).map(|_| AtomicU64::new(0)).collect();
    #[derive(Default)]
    struct Pass1Scratch {
        read: SpillReadScratch,
        entries: Vec<u32>,
        encoded: Vec<u8>,
        local_entries: FastMap<u32, u64>,
    }
    let count_paths =
        |paths: &[PathBuf], overflow: bool, seed_counter: &AtomicU64| -> Result<(), IndexError> {
            paths
                .par_iter()
                .enumerate()
                .with_max_len(1)
                .try_for_each_init(Pass1Scratch::default, |scratch, (part_idx, path)| {
                    read_path_records(path, part_idx, overflow, &mut scratch.read)?;
                    if scratch.read.records.is_empty() {
                        return Ok(());
                    }
                    let mut local = LocalColorCounter::default();
                    scratch.local_entries.clear();
                    let mut seeds = 0u64;
                    let encoded = &mut scratch.encoded;
                    let local_entries = &mut scratch.local_entries;
                    for_each_key(
                        &scratch.read.records,
                        &mut scratch.entries,
                        |_, set_entries, group| {
                            seeds += 1;
                            if set_entries.len() > 1 {
                                encoded.clear();
                                encode_color_set(set_entries, encoded);
                                local.add(encoded, 1);
                            }
                            for rec in group {
                                *local_entries.entry(rec.entry).or_default() += 1;
                            }
                            Ok(())
                        },
                    )?;
                    seed_counter.fetch_add(seeds, Ordering::Relaxed);
                    for (&entry, &count) in scratch.local_entries.iter() {
                        if let Some(slot) = entry_locations.get(entry as usize) {
                            slot.fetch_add(count, Ordering::Relaxed);
                        }
                    }
                    counter.merge_local(local);
                    Ok(())
                })
        };
    count_paths(main_paths, false, &main_seeds)?;
    count_paths(overflow_paths, true, &overflow_seeds)?;
    let per_entry: Vec<u64> = entry_locations
        .into_iter()
        .map(AtomicU64::into_inner)
        .collect();
    Ok((
        counter.finish(entries as u32)?,
        main_seeds.load(Ordering::Relaxed),
        overflow_seeds.load(Ordering::Relaxed),
        per_entry,
    ))
}

struct EncodedBucket {
    bucket: usize,
    seeds: u64,
    sketch: Vec<u8>,
    locators: Vec<u8>,
    keys: Vec<u64>,
}

fn stream_tier(
    units: &Units,
    colors: &ColorTable,
    locators: bool,
    mut writer: SeedWriter,
) -> Result<(u64, SeedWriter), IndexError> {
    let all: Vec<usize> = (0..units.count()).collect();
    let (send, receive) = std::sync::mpsc::sync_channel::<Vec<Vec<EncodedBucket>>>(1);
    let (encoded, pushed) = std::thread::scope(|scope| {
        let pushing = scope.spawn(move || {
            let mut seeds = 0u64;
            for unit in receive.into_iter().flatten() {
                for bucket in unit {
                    writer.push_bucket(bucket.bucket, &bucket.sketch, &bucket.locators)?;
                    seeds += bucket.seeds;
                }
            }
            Ok::<_, IndexError>((seeds, writer))
        });
        let mut encoded = Ok(());
        for round in all.chunks(WRITE_ROUND) {
            let round = round
                .par_iter()
                .map_init(SpillReadScratch::default, |scratch, &unit| {
                    encode_unit(units, unit, colors, locators, false, scratch)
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

fn stream_overflow(
    units: &Units,
    colors: &ColorTable,
    locators: bool,
    mut writer: SeedWriter,
    overflow_seeds: u64,
) -> Result<(u64, OverflowFilter, SeedWriter), IndexError> {
    let all: Vec<usize> = (0..units.count()).collect();
    let (send, receive) = std::sync::mpsc::sync_channel::<Vec<Vec<EncodedBucket>>>(1);
    let (encoded, pushed) = std::thread::scope(|scope| {
        let pushing = scope.spawn(move || {
            let mut seeds = 0u64;
            let mut filter = OverflowFilter::new(overflow_seeds);
            for unit in receive.into_iter().flatten() {
                for bucket in unit {
                    for key in &bucket.keys {
                        filter.insert(*key);
                    }
                    writer.push_overflow_bucket(bucket.bucket, &bucket.sketch, &bucket.locators)?;
                    seeds += bucket.seeds;
                }
            }
            Ok::<_, IndexError>((seeds, filter, writer))
        });
        let mut encoded = Ok(());
        for round in all.chunks(WRITE_ROUND) {
            let round = round
                .par_iter()
                .map_init(SpillReadScratch::default, |scratch, &unit| {
                    encode_unit(units, unit, colors, locators, true, scratch)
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
    units: &Units,
    unit: usize,
    colors: &ColorTable,
    locators: bool,
    record_keys: bool,
    scratch: &mut SpillReadScratch,
) -> Result<Vec<EncodedBucket>, IndexError> {
    units.read_into(unit, scratch)?;
    let check_bits = TIER_KEY_BITS - units.bucket_bits;
    let bucket_of = |record: &SpillRecord| (record.key >> check_bits) as usize;
    let mut encoded = Vec::new();
    let mut set = Vec::new();
    let mut key_entries = Vec::new();
    for group in scratch
        .records
        .chunk_by(|a, b| bucket_of(a) == bucket_of(b))
    {
        let mut seeds = Vec::new();
        let (mut seed_pairs, mut pair_locations, mut values) = (Vec::new(), Vec::new(), Vec::new());
        let mut keys = Vec::new();
        for_each_key(group, &mut key_entries, |key, entries, records| {
            let id = if entries.len() == 1 {
                entries[0]
            } else {
                set.clear();
                encode_color_set(entries, &mut set);
                colors
                    .lookup(&set)
                    .ok_or_else(|| IndexError::format("a color set changed between two reads"))?
            };
            seeds.push((key & ((1 << check_bits) - 1), id));
            if record_keys {
                keys.push(key);
            }
            seed_pairs.push(entries.len() as u32);
            for pair in records.chunk_by(|a, b| a.entry == b.entry) {
                pair_locations.push(pair.len() as u32);
                values.extend(pair.iter().map(|record| record.location));
            }
            Ok(())
        })?;
        let mut bucket = EncodedBucket {
            bucket: bucket_of(&group[0]),
            seeds: seeds.len() as u64,
            sketch: Vec::new(),
            locators: Vec::new(),
            keys,
        };
        encode_sketch_bucket(&seeds, check_bits, &mut bucket.sketch);
        if locators {
            encode_locator_bucket(&seed_pairs, &pair_locations, &values, &mut bucket.locators);
        }
        encoded.push(bucket);
    }
    Ok(encoded)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_support::rng;
    use rand::RngExt;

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
    fn radix_sort_spill_records_parity() {
        let mut random = rng(0x5a11_0001);
        let mut scratch = Vec::new();
        // Empty, single, below threshold, boundary, medium, and large random slices.
        for len in [0usize, 1, 2, 17, 255, 256, 257, 1_000, 12_345] {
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

        // Full 64-bit random keys + full 32-bit entry and location (tests all 16 byte passes).
        let full: Vec<SpillRecord> = (0..2_048)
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
        for len in [0usize, 1, 2, 100, 511, 512, 513, 2_000, 15_000] {
            let mixed: Vec<(u64, u32)> = (0..len)
                .map(|_| {
                    let overflow = u64::from(random.random_range(0..4u32) == 0) << TIER_KEY_BITS;
                    let raw = random.random::<u64>() & ((1u64 << TIER_KEY_BITS) - 1);
                    (overflow | raw, random.random_range(0..10_000))
                })
                .collect();
            assert_entry_radix_matches(mixed, &mut scratch);
        }

        // Duplicate-heavy slice with identical keys and varying/duplicate locations.
        let pool: Vec<u64> = (0..16)
            .map(|i| {
                let overflow = u64::from(i % 2 == 0) << TIER_KEY_BITS;
                overflow | (random.random::<u64>() & ((1u64 << TIER_KEY_BITS) - 1))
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

        // Full 64-bit keys + full 32-bit locations (all 12 byte passes).
        let full: Vec<(u64, u32)> = (0..2_048)
            .map(|_| (random.random::<u64>(), random.random::<u32>()))
            .collect();
        assert_entry_radix_matches(full, &mut scratch);
    }
}
