//! Builds the seeds file of a shard from 8-byte seed records spilled to temporary files by tier
//! and key range: Pass 1 counts per-entry seed locations and ranks multi-entry color sets, Pass 2
//! encodes and streams buckets directly to the output seeds file.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::buckets::{encode_locator_bucket, encode_sketch_bucket};
use super::color_table::{ColorCounter, ColorTable, LocalColorCounter};
use super::manifest::choose_bucket_bits;
use super::seed_file::{
    OverflowFilter, TIER_KEY_BITS, encode_color_set, is_overflow_key, tier_key,
};
use super::seed_writer::{SeedFileShape, SeedWriter, WrittenSeeds};
use super::{AtPath, IndexError};
use crate::storage::lock;
use rayon::prelude::*;
use rustc_hash::FxHashMap;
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

/// One globally deduplicated seed location read back from a spill partition.
#[derive(Clone, Copy, Eq, PartialEq, Ord, PartialOrd)]
struct SpillRecord {
    key: u64,
    entry: u32,
    location: u32,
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
        if records.is_empty() {
            return Ok(());
        }
        records.sort_unstable();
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
        page_bits: u32,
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
        let bucket_bits =
            u32::from(forced_bucket_bits.unwrap_or_else(|| choose_bucket_bits(main_seeds)));
        let overflow_bucket_bits = if overflow_seeds == 0 {
            0
        } else {
            u32::from(choose_bucket_bits(overflow_seeds))
        };
        let shape = SeedFileShape {
            bucket_bits,
            overflow_bucket_bits,
            page_bits,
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
        let (written_main, mut writer) =
            stream_tier(&main_units, &colors, locators, writer, false)?;
        let mut overflow_filter = OverflowFilter::new(overflow_seeds);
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

    fn read(&self, unit: usize) -> Result<Vec<SpillRecord>, IndexError> {
        let per_unit = self.paths.len() / self.count();
        let first = unit * per_unit;
        let mut records = Vec::new();
        for part_idx in first..first + per_unit {
            read_spill_file(&self.paths[part_idx], part_idx, self.overflow, &mut records)?;
        }
        records.sort_unstable();
        records.dedup();
        Ok(records)
    }
}

fn read_spill_file(
    path: &Path,
    part_idx: usize,
    overflow: bool,
    out: &mut Vec<SpillRecord>,
) -> Result<(), IndexError> {
    let mut bytes = Vec::new();
    File::open(path)
        .and_then(|mut file| file.read_to_end(&mut bytes))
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
) -> Result<Vec<SpillRecord>, IndexError> {
    let mut records = Vec::new();
    read_spill_file(path, part_idx, overflow, &mut records)?;
    records.sort_unstable();
    records.dedup();
    Ok(records)
}

fn for_each_key(
    records: &[SpillRecord],
    mut visit: impl FnMut(u64, &[u32], &[SpillRecord]) -> Result<(), IndexError>,
) -> Result<(), IndexError> {
    let mut entries = Vec::new();
    for group in records.chunk_by(|a, b| a.key == b.key) {
        entries.clear();
        entries.extend(group.iter().map(|record| record.entry));
        entries.dedup();
        visit(group[0].key, &entries, group)?;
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
    let count_paths =
        |paths: &[PathBuf], overflow: bool, seed_counter: &AtomicU64| -> Result<(), IndexError> {
            paths
                .par_iter()
                .enumerate()
                .with_max_len(1)
                .try_for_each(|(part_idx, path)| {
                    let records = read_path_records(path, part_idx, overflow)?;
                    if records.is_empty() {
                        return Ok(());
                    }
                    let mut local = LocalColorCounter::default();
                    let mut local_entries: FxHashMap<u32, u64> = FxHashMap::default();
                    let mut encoded = Vec::new();
                    let mut seeds = 0u64;
                    for_each_key(&records, |_, set_entries, group| {
                        seeds += 1;
                        if set_entries.len() > 1 {
                            encoded.clear();
                            encode_color_set(set_entries, &mut encoded);
                            local.add(&encoded, 1);
                        }
                        for rec in group {
                            *local_entries.entry(rec.entry).or_default() += 1;
                        }
                        Ok(())
                    })?;
                    seed_counter.fetch_add(seeds, Ordering::Relaxed);
                    for (entry, count) in local_entries {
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
        counter.finish(entries as u32),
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
    record_keys: bool,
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
            let round = (round.par_iter())
                .map(|&unit| encode_unit(units, unit, colors, locators, record_keys))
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
            let round = (round.par_iter())
                .map(|&unit| encode_unit(units, unit, colors, locators, true))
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
) -> Result<Vec<EncodedBucket>, IndexError> {
    let records = units.read(unit)?;
    let check_bits = TIER_KEY_BITS - units.bucket_bits;
    let bucket_of = |record: &SpillRecord| (record.key >> check_bits) as usize;
    let mut encoded = Vec::new();
    let mut set = Vec::new();
    for group in records.chunk_by(|a, b| bucket_of(a) == bucket_of(b)) {
        let mut seeds = Vec::new();
        let (mut seed_pairs, mut pair_locations, mut values) = (Vec::new(), Vec::new(), Vec::new());
        let mut keys = Vec::new();
        for_each_key(group, |key, entries, records| {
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
