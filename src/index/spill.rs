//! Spill seed records by tier and key range, count locations and rank color sets,
//! then stream the encoded buckets to the seeds file.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::bits::BitWriter;
use super::buckets::{encode_locator_bucket, encode_sketch_bucket};
use super::color_table::{ColorCounter, ColorTable, LocalColorCounter};
use super::manifest::{Parameters, choose_bucket_bits};
use super::seed_file::{OverflowFilter, encode_color_set};
use super::seed_writer::{SeedFileShape, SeedWriter, WrittenSeeds};
use super::{AtPath, IndexError};
use crate::FastMap;
use crate::seeds::KeyWidths;
use crate::storage::lock;
use rayon::prelude::*;
use std::fs::File;
use std::io::{BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Mutex, PoisonError};

/// Main tier spill partitions: 2^12 = 4,096 files (top 12 bits of a main-tier key).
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
    for run in records.chunk_by_mut(|left, right| left.0 == right.0) {
        if run.len() > 1 {
            run.sort_unstable_by_key(|record| record.1);
        }
    }
}

/// Stable least-significant-byte passes over the varying bytes of each key.
fn sort_keys<T: Copy>(records: &mut [T], scratch: &mut Vec<T>, key: impl Fn(&T) -> u64) {
    let first = key(&records[0]);
    let mut key_diff = 0u64;
    for record in &records[1..] {
        key_diff |= key(record) ^ first;
    }
    if key_diff == 0 {
        return;
    }

    let mut shifts = [0; 8];
    let mut passes = 0;
    for shift in (0..64).step_by(8) {
        if (key_diff >> shift) & 0xff != 0 {
            shifts[passes] = shift;
            passes += 1;
        }
    }
    let shifts = &shifts[..passes];
    let mut histograms = [[0u32; 256]; 8];
    for record in records.iter() {
        let value = key(record);
        for (index, &shift) in shifts.iter().enumerate() {
            histograms[index][((value >> shift) & 0xff) as usize] += 1;
        }
    }
    if scratch.len() < records.len() {
        scratch.resize(records.len(), records[0]);
    }
    let buffer = &mut scratch[..records.len()];
    let mut in_scratch = false;
    for (&shift, offsets) in shifts.iter().zip(&mut histograms) {
        prefix_sum_256(offsets);
        let (source, destination): (&[T], &mut [T]) = if in_scratch {
            (buffer, records)
        } else {
            (records, buffer)
        };
        for record in source {
            let bucket = ((key(record) >> shift) & 0xff) as usize;
            destination[offsets[bucket] as usize] = *record;
            offsets[bucket] += 1;
        }
        in_scratch = !in_scratch;
    }
    if in_scratch {
        records.copy_from_slice(buffer);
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
}

impl SeedSpill {
    /// Creates the spill files of keys of `widths` in `temporary_directory`.
    pub(crate) fn create(
        temporary_directory: &Path,
        widths: KeyWidths,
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
        let (main_paths, main_writers) = make("main", 1 << splits[0].file_bits, 1 << 16)?;
        let (overflow_paths, overflow_writers) =
            make("overflow", 1 << splits[1].file_bits, 1 << 14)?;
        Ok(Self {
            directory,
            widths,
            splits,
            paths: [main_paths, overflow_paths],
            writers: [main_writers, overflow_writers],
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
        let split = records.partition_point(|&(key, _)| !self.widths.is_overflow(key));
        let (main, overflow) = records.split_at(split);
        self.push_tier(entry, main, 0)?;
        self.push_tier(entry, overflow, 1)?;
        records.clear();
        Ok(())
    }

    /// Spills the records of one tier, ascending by key, as runs in the files their keys pick.
    fn push_tier(&self, entry: u32, records: &[(u64, u32)], tier: usize) -> Result<(), IndexError> {
        let split = self.splits[tier];
        let (paths, writers) = (&self.paths[tier], &self.writers[tier]);
        let prefix = |record: &(u64, u32)| self.widths.payload(record.0) >> split.rest();
        let most = match split.part_bits {
            0 => u32::MAX as usize,
            _ => MAX_OVERFLOW_RUN,
        };
        let high = split.high();
        let mut bytes = Vec::new();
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
                    let mut writer = BitWriter::new(&mut bytes);
                    for &(key, _) in chunk {
                        writer.push(self.widths.payload(key) >> 32, high);
                    }
                    writer.finish();
                }
                lock(&writers[file]).write_all(&bytes).at(&paths[file])?;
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
            .writers
            .into_iter()
            .flatten()
            .zip(self.paths.iter().flatten())
        {
            let writer = writer.into_inner().unwrap_or_else(PoisonError::into_inner);
            writer
                .into_inner()
                .map_err(|error| error.into_error())
                .at(path)?;
        }
        let tiers = self.paths.each_ref().map(Vec::as_slice);
        let (colors, main_seeds, overflow_seeds, entry_seed_locations) =
            count_color_sets(tiers, self.splits, entries)?;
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
            gate_ranks: parameters.scheme.gate_ranks,
            entries,
            locators,
        };
        let mut writer = SeedWriter::create(path, self.directory.path(), shape)?;
        let main_units = Units {
            paths: tiers[0],
            split: self.splits[0],
            bucket_bits,
        };
        let written_main = stream_tier(&main_units, &colors, locators, &mut writer, None)?;
        let mut overflow_filter = OverflowFilter::new(overflow_seeds);
        let mut written_overflow = 0u64;
        if overflow_bucket_bits > 0 {
            let overflow_units = Units {
                paths: tiers[1],
                split: self.splits[1],
                bucket_bits: overflow_bucket_bits,
            };
            written_overflow = stream_tier(
                &overflow_units,
                &colors,
                locators,
                &mut writer,
                Some(&mut overflow_filter),
            )?;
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
    paths: &'a [PathBuf],
    split: KeySplit,
    bucket_bits: u32,
}

impl Units<'_> {
    fn count(&self) -> usize {
        1 << self.bucket_bits.min(self.split.file_bits)
    }

    fn read_into(&self, unit: usize, scratch: &mut SpillReadScratch) -> Result<(), IndexError> {
        let per_unit = self.paths.len() / self.count();
        let first = unit * per_unit;
        scratch.records.clear();
        for partition in first..first + per_unit {
            let start = scratch.records.len();
            read_spill_file(
                &self.paths[partition],
                partition,
                self.split,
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
    partition: usize,
    split: KeySplit,
    bytes: &mut Vec<u8>,
    out: &mut Vec<SpillRecord>,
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
        let entry = u32::from_le_bytes(header[0..4].try_into().unwrap());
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
                    location: packed as u32,
                });
            }
        } else {
            let mut reader = BitReader::new(&bytes[at + pairs..end], high);
            for &chunk in chunks {
                let packed = u64::from_le_bytes(chunk);
                out.push(SpillRecord {
                    key: key_prefix | (reader.read() << 32) | (packed >> 32),
                    entry,
                    location: packed as u32,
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

/// Counts distinct multi-entry color sets across main and overflow partitions, exact distinct
/// seed counts per tier, and globally deduplicated seed location counts per entry.
fn count_color_sets(
    [main_paths, overflow_paths]: [&[PathBuf]; 2],
    [main_split, overflow_split]: [KeySplit; 2],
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
        |paths: &[PathBuf], split: KeySplit, seed_counter: &AtomicU64| -> Result<(), IndexError> {
            let units = Units {
                paths,
                split,
                bucket_bits: split.file_bits,
            };
            (0..units.count())
                .into_par_iter()
                .with_max_len(1)
                .try_for_each_init(Pass1Scratch::default, |scratch, unit| {
                    units.read_into(unit, &mut scratch.read)?;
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
                                encode_color_set(set_entries, entries as u32, encoded);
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
    count_paths(main_paths, main_split, &main_seeds)?;
    count_paths(overflow_paths, overflow_split, &overflow_seeds)?;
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
    units: &Units<'_>,
    colors: &ColorTable,
    locators: bool,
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
                        )?;
                    } else {
                        writer.push_bucket(bucket.bucket, &bucket.sketch, &bucket.locators)?;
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
                    encode_unit(units, unit, colors, locators, overflow, scratch)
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
    colors: &ColorTable,
    locators: bool,
    record_keys: bool,
    scratch: &mut SpillReadScratch,
) -> Result<Vec<EncodedBucket>, IndexError> {
    units.read_into(unit, scratch)?;
    let check_bits = units.split.bits - units.bucket_bits;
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
                encode_color_set(entries, colors.entries(), &mut set);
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
            let spill = SeedSpill::create(directory.path(), widths).unwrap();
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
                    &mut scratch.records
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
            let (totals, written) = spill.write(&path, None, &parameters, 3, true).unwrap();
            written.append_manifest(b"{}").unwrap();
            assert_eq!(totals.seeds, expected.len() as u64);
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
        let records: Vec<_> = (0..1024)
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

        // Full 64-bit random keys + full 32-bit entry and location.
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
}
