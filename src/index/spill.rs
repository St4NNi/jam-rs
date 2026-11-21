//! Builds the seeds file of a shard from seed records spilled to temporary files by key range:
//! a first pass counts and ranks the color sets across both tiers, a second encodes the buckets.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::buckets::{encode_locator_bucket, encode_sketch_bucket};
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

/// Main tier spill partitions: 2^12 = 4,096 files.
const PARTITION_BITS: u32 = 12;
/// Overflow tier spill partitions: 2^8 = 256 files.
const OVERFLOW_PARTITION_BITS: u32 = 8;
/// Lock stripes of the color set counts, so threads rarely wait for each other.
const COUNT_STRIPES: usize = 64;
/// Units encoded per parallel round, so encoded buckets wait in memory only briefly.
const WRITE_ROUND: usize = 64;

/// Keys per distinct color set (encoded), in lock stripes.
type SetCounts = Vec<FxHashMap<Box<[u8]>, u64>>;

/// One seed location of one entry: the tagged seed key in bits 64 and up, then the entry, then
/// the seed location value. Sorting records sorts by tier, key, entry and seed location.
pub(crate) fn seed_record(key: u64, entry: u32, location: u32) -> u128 {
    (u128::from(key) << 64) | (u128::from(entry) << 32) | u128::from(location)
}

/// Totals of a written seeds file.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub(crate) struct SeedTotals {
    /// Distinct seed keys across both tiers.
    pub(crate) seeds: u64,
    pub(crate) color_sets: u64,
    pub(crate) bucket_bits: u8,
}

/// Seed records of a shard being built, in temporary files by tier and key range.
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

    /// Adds seed records made by `seed_record`, from any thread; they are sorted here.
    pub(crate) fn push(&self, records: &mut [u128]) -> Result<(), IndexError> {
        records.sort_unstable();
        let split = records.partition_point(|record| !is_overflow_key((*record >> 64) as u64));
        let (main, overflow) = records.split_at(split);
        Self::push_tier(main, PARTITION_BITS, &self.main_paths, &self.main_writers)?;
        Self::push_tier(
            overflow,
            OVERFLOW_PARTITION_BITS,
            &self.overflow_paths,
            &self.overflow_writers,
        )
    }

    fn push_tier(
        records: &[u128],
        partition_bits: u32,
        paths: &[PathBuf],
        writers: &[Mutex<BufWriter<File>>],
    ) -> Result<(), IndexError> {
        if records.is_empty() {
            return Ok(());
        }
        let partition = |record: &u128| {
            (tier_key((*record >> 64) as u64) >> (TIER_KEY_BITS - partition_bits)) as usize
        };
        let mut bytes = Vec::new();
        for group in records.chunk_by(|a, b| partition(a) == partition(b)) {
            bytes.clear();
            bytes.extend(group.iter().flat_map(|record| record.to_le_bytes()));
            let index = partition(&group[0]);
            let path = &paths[index];
            lock(&writers[index]).write_all(&bytes).at(path)?;
        }
        Ok(())
    }

    /// Writes the seeds of the index file at `path` from the records, up to the manifest, and
    /// returns their totals.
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
        let (counts, main_seeds, overflow_seeds) =
            count_color_sets(&self.main_paths, &self.overflow_paths)?;
        let ranked = rank(counts);
        let ids: FxHashMap<&[u8], u32> = (ranked.iter().enumerate())
            .map(|(id, set)| (&set[..], entries as u32 + id as u32))
            .collect();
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
        };
        let (written_main, mut writer) = stream_tier(&main_units, &ids, locators, writer, false)?;
        let mut overflow_filter = OverflowFilter::new(overflow_seeds);
        let mut written_overflow = 0u64;
        if overflow_bucket_bits > 0 {
            let overflow_units = Units {
                paths: self.overflow_paths,
                partition_bits: OVERFLOW_PARTITION_BITS,
                bucket_bits: overflow_bucket_bits,
            };
            let (count, filter, returned_writer) =
                stream_overflow(&overflow_units, &ids, locators, writer, overflow_seeds)?;
            written_overflow = count;
            overflow_filter = filter;
            writer = returned_writer;
        }
        let written = writer.finish(&overflow_filter, &ranked)?;
        let totals = SeedTotals {
            seeds: written_main + written_overflow,
            color_sets: entries + ranked.len() as u64,
            bucket_bits: bucket_bits as u8,
        };
        Ok((totals, written))
    }
}

/// The spill files of one tier grouped into units.
struct Units {
    paths: Vec<PathBuf>,
    partition_bits: u32,
    bucket_bits: u32,
}

impl Units {
    fn count(&self) -> usize {
        1 << self.bucket_bits.min(self.partition_bits)
    }

    fn read(&self, unit: usize) -> Result<Vec<u128>, IndexError> {
        let per_unit = self.paths.len() / self.count();
        let mut bytes = Vec::new();
        for path in &self.paths[unit * per_unit..(unit + 1) * per_unit] {
            File::open(path)
                .and_then(|mut file| file.read_to_end(&mut bytes))
                .at(path)?;
        }
        let mut records: Vec<u128> = (bytes.as_chunks::<16>().0.iter())
            .map(|chunk| u128::from_le_bytes(*chunk))
            .collect();
        records.sort_unstable();
        records.dedup();
        Ok(records)
    }
}

fn read_path_records(path: &Path) -> Result<Vec<u128>, IndexError> {
    let mut bytes = Vec::new();
    File::open(path)
        .and_then(|mut file| file.read_to_end(&mut bytes))
        .at(path)?;
    let mut records: Vec<u128> = (bytes.as_chunks::<16>().0.iter())
        .map(|chunk| u128::from_le_bytes(*chunk))
        .collect();
    records.sort_unstable();
    records.dedup();
    Ok(records)
}

fn for_each_key(
    records: &[u128],
    mut visit: impl FnMut(u64, &[u32], &[u128]) -> Result<(), IndexError>,
) -> Result<(), IndexError> {
    let mut entries = Vec::new();
    for group in records.chunk_by(|a, b| a >> 64 == b >> 64) {
        entries.clear();
        entries.extend(group.iter().map(|record| (record >> 32) as u32));
        entries.dedup();
        visit(tier_key((group[0] >> 64) as u64), &entries, group)?;
    }
    Ok(())
}

/// Counts distinct color sets across main and overflow partitions, plus exact distinct seed
/// counts per tier.
fn count_color_sets(
    main_paths: &[PathBuf],
    overflow_paths: &[PathBuf],
) -> Result<(SetCounts, u64, u64), IndexError> {
    let stripes: Vec<Mutex<FxHashMap<Box<[u8]>, u64>>> =
        (0..COUNT_STRIPES).map(|_| Mutex::default()).collect();
    let main_seeds = AtomicU64::new(0);
    let overflow_seeds = AtomicU64::new(0);
    let count_paths = |paths: &[PathBuf], counter: &AtomicU64| -> Result<(), IndexError> {
        paths.par_iter().with_max_len(1).try_for_each(|path| {
            let records = read_path_records(path)?;
            if records.is_empty() {
                return Ok(());
            }
            let mut local: FxHashMap<Box<[u8]>, u64> = FxHashMap::default();
            let mut encoded = Vec::new();
            let mut seeds = 0u64;
            for_each_key(&records, |_, entries, _| {
                seeds += 1;
                if entries.len() > 1 {
                    encoded.clear();
                    encode_color_set(entries, &mut encoded);
                    match local.get_mut(&encoded[..]) {
                        Some(count) => *count += 1,
                        None => drop(local.insert(encoded[..].into(), 1)),
                    }
                }
                Ok(())
            })?;
            counter.fetch_add(seeds, Ordering::Relaxed);
            for (set, count) in local {
                let stripe = jamhash::jamhash_bytes(&set) as usize % COUNT_STRIPES;
                *lock(&stripes[stripe]).entry(set).or_default() += count;
            }
            Ok(())
        })
    };
    count_paths(main_paths, &main_seeds)?;
    count_paths(overflow_paths, &overflow_seeds)?;
    let counts = stripes
        .into_iter()
        .map(|stripe| stripe.into_inner().unwrap_or_else(PoisonError::into_inner))
        .collect();
    Ok((
        counts,
        main_seeds.load(Ordering::Relaxed),
        overflow_seeds.load(Ordering::Relaxed),
    ))
}

fn rank(counts: SetCounts) -> Vec<Box<[u8]>> {
    let mut sets: Vec<(u64, Box<[u8]>)> = counts
        .into_iter()
        .flat_map(|stripe| stripe.into_iter().map(|(set, count)| (count, set)))
        .collect();
    sets.par_sort_unstable_by(|a, b| b.0.cmp(&a.0).then_with(|| a.1.cmp(&b.1)));
    sets.into_iter().map(|(_, set)| set).collect()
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
    ids: &FxHashMap<&[u8], u32>,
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
                .map(|&unit| encode_unit(units, unit, ids, locators, record_keys))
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
    ids: &FxHashMap<&[u8], u32>,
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
                .map(|&unit| encode_unit(units, unit, ids, locators, true))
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
    ids: &FxHashMap<&[u8], u32>,
    locators: bool,
    record_keys: bool,
) -> Result<Vec<EncodedBucket>, IndexError> {
    let records = units.read(unit)?;
    let check_bits = TIER_KEY_BITS - units.bucket_bits;
    let bucket_of = |record: &u128| (tier_key((*record >> 64) as u64) >> check_bits) as usize;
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
                *ids.get(&set[..])
                    .ok_or_else(|| IndexError::format("a color set changed between two reads"))?
            };
            seeds.push((key & ((1 << check_bits) - 1), id));
            if record_keys {
                keys.push(key);
            }
            seed_pairs.push(entries.len() as u32);
            for pair in records.chunk_by(|a, b| a >> 32 == b >> 32) {
                pair_locations.push(pair.len() as u32);
                values.extend(pair.iter().map(|record| *record as u32));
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
