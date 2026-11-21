//! Reshards an index: input shards into output shards of contiguous entry groups, balanced by their
//! seed locations, using a zero-spill streaming key-order merge over sorted input buckets.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

//! Entries keep their packed sequences; each output shard streams its seeds file directly from the
//! sorted sketch and locator buckets of the input shards without writing spill files. The output
//! depends only on the inputs and the split, never on the thread count.

use super::buckets::{encode_locator_bucket, encode_sketch_bucket};
use super::index_file::{INDEX_FILE, INDEX_FORMAT_VERSION, IndexFile, ShardRecord};
use super::manifest::{
    FORMAT_VERSION, FileRecord, Manifest, Parameters, check_names, choose_bucket_bits, sha256_hex,
};
use super::seed_file::{ColorSetId, OverflowFilter, SeedFile, TIER_KEY_BITS, encode_color_set};
use super::seed_writer::{SeedFileShape, SeedWriter};
use super::sequence_file::{
    INDEX_EXTENSION, Piece, place_entries, sequence_file_names, write_sequence_files,
};
use super::sources::Location;
use super::{AtPath, IndexError};
use crate::storage::{LocalFile, lock};
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use std::cmp::Reverse;
use std::collections::BinaryHeap;
use std::ops::Range;
use std::path::{Component, Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, Mutex, PoisonError};

/// Lock stripes of the multi-entry color set counts during Pass 1.
const COUNT_STRIPES: usize = 64;
/// Slices encoded per parallel round in Pass 2.
const WRITE_ROUND: usize = 64;

/// How the entries are split into output shards.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Split {
    /// This many output shards, as even in seed locations as contiguous groups allow.
    Shards(usize),
    /// As few output shards as hold at most this many seed locations each; an entry with more
    /// seed locations gets a shard of its own.
    MaxSeedLocations(u64),
}

/// How an index is resharded.
#[derive(Clone, Debug)]
pub struct ReshardOptions {
    /// How the entries are split into output shards.
    pub split: Split,
    /// Write a sequence file for each output shard instead of pointing into those of the inputs.
    pub copy_sequences: bool,
    /// Threads that write each seeds file.
    pub threads: usize,
    /// Directory for temporary files.
    pub temporary_directory: PathBuf,
}

/// Reshards `inputs`, in order, into the new index directory `output`. An input is an index file
/// or an index directory (with `index.json`), whose index files are taken in order.
pub fn reshard(
    inputs: &[PathBuf],
    output: &Path,
    options: &ReshardOptions,
) -> Result<IndexFile, IndexError> {
    let shards = open_inputs(inputs)?;
    let mut sources = Vec::new();
    for (shard, input) in shards.iter().enumerate() {
        let entries = 0..input.manifest.entries.len() as u32;
        sources.extend(entries.map(|entry| EntrySource { shard, entry }));
    }
    let weights: Vec<u64> = (sources.iter())
        .map(|source| shards[source.shard].manifest.entries[source.entry as usize].seed_locations)
        .collect();
    let groups = split_groups(&weights, options.split)?;
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(options.threads.max(1))
        .build()?;
    // Sequence files are named relative to where the output directory will be.
    let parent = (output.parent().filter(|p| !p.as_os_str().is_empty())).unwrap_or(Path::new("."));
    let parent = std::fs::canonicalize(parent).at(parent)?;
    let target = parent.join(output.file_name().unwrap_or_default());
    in_partial_directory(output, |directory| {
        let records = (groups.iter().enumerate())
            .map(|(number, group)| {
                let part = Part {
                    number,
                    first_entry: group.start,
                    sources: &sources[group.clone()],
                };
                let place = (directory, target.as_path());
                pool.install(|| output_shard(&shards, &part, place, options))
            })
            .collect::<Result<Vec<_>, IndexError>>()?;
        let index = IndexFile {
            format_version: INDEX_FORMAT_VERSION,
            shards: records,
        };
        index.write(directory)?;
        Ok(index)
    })
}

/// One input index file, opened for streaming its entries.
struct InputShard {
    path: PathBuf,
    manifest: Manifest,
    seeds: SeedFile,
}

/// The entries of one output shard, in index order.
struct Part<'a> {
    number: usize,
    first_entry: usize,
    sources: &'a [EntrySource],
}

/// An entry of an input shard.
#[derive(Clone, Copy)]
struct EntrySource {
    /// The input shard, by its place among the inputs.
    shard: usize,
    /// The entry in that shard.
    entry: u32,
}

/// An input shard contributing at least one entry to the current output shard.
struct ActiveInput<'a> {
    seeds: &'a SeedFile,
    /// Maps input entry id to output entry id, or `u32::MAX` if not in this output shard.
    new_entries: Vec<u32>,
    /// True when every entry of this input maps contiguously starting at `entry_offset`.
    keep_all: bool,
    entry_offset: u32,
}

/// Surviving seeds of one active input shard within a key-range slice, strictly ascending by key.
#[derive(Default)]
struct InputSlice {
    keys: Vec<u64>,
    /// Entry slice bounds in `entries` per surviving seed (length `keys.len() + 1`).
    entry_offsets: Vec<usize>,
    /// Mapped output entry ids for surviving seeds, strictly ascending per seed.
    entries: Vec<u32>,
    /// Location slice bounds in `loc_values` per kept `(seed, entry)` pair (empty in Pass 1).
    loc_pair_offsets: Vec<usize>,
    /// Stored location values (empty in Pass 1 or sketch-only).
    loc_values: Vec<u32>,
}

struct EncodedBucket {
    bucket: usize,
    seeds: u64,
    sketch: Vec<u8>,
    locators: Vec<u8>,
    keys: Vec<u64>,
}

/// Opens every input index file, expanding index directories, and checks that they fit
/// together.
fn open_inputs(inputs: &[PathBuf]) -> Result<Vec<InputShard>, IndexError> {
    let mut files = Vec::new();
    for input in inputs {
        if input.join(INDEX_FILE).exists() {
            let index = IndexFile::read(input)?;
            index.verify(input)?;
            files.extend(index.shard_files(input));
        } else {
            files.push(input.clone());
        }
    }
    let shards = files
        .into_iter()
        .map(|path| {
            let manifest = Location::File(path.clone()).head()?.manifest;
            let file = LocalFile::open(&path)?;
            let seeds = SeedFile::open(Arc::new(file))?;
            let packed = manifest
                .entries
                .iter()
                .all(|entry| entry.sequence.is_some());
            if seeds.entry_count() != manifest.entries.len() as u64
                || (seeds.has_locators() && !packed)
            {
                return Err(IndexError::format(format!(
                    "the seeds of {} differ from its manifest",
                    path.display()
                )));
            }
            let path = std::fs::canonicalize(&path).at(&path)?;
            Ok(InputShard {
                path,
                manifest,
                seeds,
            })
        })
        .collect::<Result<Vec<_>, IndexError>>()?;
    let first = shards
        .first()
        .ok_or_else(|| IndexError::Input("no shard to reshard".into()))?;
    let parameters = first.manifest.parameters;
    // Bucket bits follow each shard's size, and every output shard chooses its own.
    let same = |other: &Parameters| {
        Parameters {
            bucket_bits: parameters.bucket_bits,
            ..*other
        } == parameters
    };
    if shards.iter().any(|shard| !same(&shard.manifest.parameters)) {
        return Err(IndexError::Input(
            "shards with different parameters cannot be resharded together".into(),
        ));
    }
    let locators = first.seeds.has_locators();
    if shards
        .iter()
        .any(|shard| shard.seeds.has_locators() != locators)
    {
        return Err(IndexError::Input(
            "shards built with the sketch part only cannot be resharded with full shards".into(),
        ));
    }
    check_names(shards.iter().flat_map(|shard| {
        shard
            .manifest
            .entries
            .iter()
            .map(|entry| entry.name.as_str())
    }))?;
    Ok(shards)
}

/// Writes the index file of output shard `part` into `directory` and returns its record.
fn output_shard(
    shards: &[InputShard],
    part: &Part<'_>,
    place: (&Path, &Path),
    options: &ReshardOptions,
) -> Result<ShardRecord, IndexError> {
    let name = format!("shard-{:04}", part.number);
    let manifest = write_shard(shards, part.sources, place, &name, options)?;
    let manifest_digest = sha256_hex(&[&manifest.to_bytes()?]);
    Ok(ShardRecord {
        file: format!("{name}.{INDEX_EXTENSION}"),
        first_entry: part.first_entry as u64,
        entries: part.sources.len() as u64,
        seed_locations: manifest.seed_locations,
        manifest_sha256: manifest_digest,
    })
}

/// Writes the index file `NAME.jam` of the entries `part` into `directory`, the partial output
/// directory whose final path is `target`, by streaming a key-order merge directly from the
/// active input shards with zero spill files.
fn write_shard(
    shards: &[InputShard],
    part: &[EntrySource],
    (directory, target): (&Path, &Path),
    name: &str,
    options: &ReshardOptions,
) -> Result<Manifest, IndexError> {
    if u32::try_from(part.len()).is_err() {
        return Err(IndexError::Input(
            "a shard holds at most 2^32 - 1 entries".into(),
        ));
    }
    let locators = shards[0].seeds.has_locators();
    let mut entries = Vec::with_capacity(part.len());
    let mut files: Vec<FileRecord> = Vec::new();
    let mut pieces = Vec::new();
    for &EntrySource { shard, entry } in part {
        let input = &shards[shard];
        let mut record = input.manifest.entries[entry as usize].clone();
        if let Some(sequence) = &mut record.sequence {
            let file = &input.manifest.sequence_files[sequence.file];
            let source = normalized(&input.path.with_file_name("").join(&file.path));
            let path = relative_path(target, &source)?;
            pieces.push(Piece {
                path: source,
                offset: sequence.offset,
                bytes: sequence.bytes,
            });
            sequence.file = match files.iter().position(|known| known.path == path) {
                Some(known) => known,
                None => {
                    files.push(FileRecord {
                        path,
                        ..file.clone()
                    });
                    files.len() - 1
                }
            };
        }
        entries.push(record);
    }
    if options.copy_sequences && !pieces.is_empty() {
        let sizes: Vec<u64> = pieces.iter().map(|piece| piece.bytes).collect();
        let places = place_entries(&sizes, 1)?.0;
        let names = sequence_file_names(name, 1);
        let paths = [directory.join(&names[0])];
        files = write_sequence_files(&paths, &names, &pieces, &places, false)?;
        let sequences = entries
            .iter_mut()
            .filter_map(|entry| entry.sequence.as_mut());
        for (sequence, place) in sequences.zip(&places) {
            (sequence.file, sequence.offset) = (0, place.offset);
        }
    }
    let active = build_active_inputs(shards, part);
    let (ranked, main_seeds, overflow_seeds) = count_and_rank(&active)?;
    let entry_count = entries.len() as u64;
    let ids: FxHashMap<&[u8], u32> = (ranked.iter().enumerate())
        .map(|(id, set)| (&set[..], entry_count as u32 + id as u32))
        .collect();
    let parameters = shards[0].manifest.parameters;
    let bucket_bits = choose_bucket_bits(main_seeds);
    let overflow_bucket_bits = if overflow_seeds == 0 {
        0
    } else {
        choose_bucket_bits(overflow_seeds)
    };
    let shape = SeedFileShape {
        bucket_bits: u32::from(bucket_bits),
        overflow_bucket_bits: u32::from(overflow_bucket_bits),
        page_bits: u32::from(parameters.page_bits),
        entries: entry_count,
        locators,
    };
    let path = directory.join(format!("{name}.{INDEX_EXTENSION}"));
    let writer = SeedWriter::create(&path, &options.temporary_directory, shape)?;
    let (written_main, mut writer) = stream_merge_tier(
        &active,
        false,
        u32::from(bucket_bits),
        &ids,
        locators,
        writer,
    )?;
    let mut overflow_filter = OverflowFilter::new(overflow_seeds);
    let mut written_overflow = 0u64;
    if overflow_bucket_bits > 0 {
        let (count, filter, returned_writer) = stream_merge_overflow(
            &active,
            u32::from(overflow_bucket_bits),
            &ids,
            locators,
            writer,
            overflow_seeds,
        )?;
        written_overflow = count;
        overflow_filter = filter;
        writer = returned_writer;
    }
    let written = writer.finish(&overflow_filter, &ranked)?;
    let seed_locations = entries.iter().map(|entry| entry.seed_locations).sum();
    let manifest = Manifest {
        format_version: FORMAT_VERSION,
        parameters: Parameters {
            bucket_bits,
            ..parameters
        },
        entries,
        sequence_files: files,
        seeds_sha256: written.sha256.clone(),
        sketch_part: written.sketch_part.clone(),
        locator_part: written.locator_part.clone(),
        stored_seeds: written_main + written_overflow,
        color_sets: entry_count + ranked.len() as u64,
        seed_locations,
    };
    written.append_manifest(&manifest.to_bytes()?)?;
    Ok(manifest)
}

fn build_active_inputs<'a>(shards: &'a [InputShard], part: &[EntrySource]) -> Vec<ActiveInput<'a>> {
    let mut active = Vec::new();
    for (shard, input) in shards.iter().enumerate() {
        let mut new_entries = vec![u32::MAX; input.manifest.entries.len()];
        let mut kept = 0usize;
        let mut first_new = u32::MAX;
        for (new, source) in part.iter().enumerate() {
            if source.shard == shard {
                new_entries[source.entry as usize] = new as u32;
                if kept == 0 {
                    first_new = new as u32;
                }
                kept += 1;
            }
        }
        if kept > 0 {
            let keep_all = kept == input.manifest.entries.len()
                && new_entries
                    .iter()
                    .enumerate()
                    .all(|(index, &new)| new == first_new + index as u32);
            active.push(ActiveInput {
                seeds: &input.seeds,
                new_entries,
                keep_all,
                entry_offset: first_new,
            });
        }
    }
    active
}

/// Pass 1: sketch-only parallel k-way merge across key-range slices to count exact main and
/// overflow distinct seeds and frequency-rank shared multi-entry color sets.
fn count_and_rank(active: &[ActiveInput<'_>]) -> Result<(Vec<Box<[u8]>>, u64, u64), IndexError> {
    let stripes: Vec<Mutex<FxHashMap<Box<[u8]>, u64>>> =
        (0..COUNT_STRIPES).map(|_| Mutex::default()).collect();
    let main_seeds = AtomicU64::new(0);
    let overflow_seeds = AtomicU64::new(0);
    let main_bits = active
        .iter()
        .map(|input| input.seeds.bucket_bits())
        .max()
        .unwrap_or(8)
        .clamp(8, 12);
    count_tier(active, false, main_bits, &main_seeds, &stripes)?;
    let max_ov_bits = active
        .iter()
        .map(|input| input.seeds.overflow_bucket_bits())
        .max()
        .unwrap_or(0);
    if max_ov_bits > 0 {
        let ov_bits = max_ov_bits.clamp(8, 10);
        count_tier(active, true, ov_bits, &overflow_seeds, &stripes)?;
    }
    let mut sets: Vec<(u64, Box<[u8]>)> = stripes
        .into_iter()
        .flat_map(|stripe| {
            stripe
                .into_inner()
                .unwrap_or_else(PoisonError::into_inner)
                .into_iter()
                .map(|(set, count)| (count, set))
        })
        .collect();
    sets.par_sort_unstable_by(|a, b| b.0.cmp(&a.0).then_with(|| a.1.cmp(&b.1)));
    let ranked = sets.into_iter().map(|(_, set)| set).collect();
    Ok((
        ranked,
        main_seeds.load(Ordering::Relaxed),
        overflow_seeds.load(Ordering::Relaxed),
    ))
}

fn count_tier(
    active: &[ActiveInput<'_>],
    overflow: bool,
    slice_bits: u32,
    counter: &AtomicU64,
    stripes: &[Mutex<FxHashMap<Box<[u8]>, u64>>],
) -> Result<(), IndexError> {
    let slices = 1usize << slice_bits;
    let shift = TIER_KEY_BITS - slice_bits;
    (0..slices).into_par_iter().try_for_each(|slice| {
        let key_start = (slice as u64) << shift;
        let key_end = ((slice as u64) + 1) << shift;
        let inputs: Vec<InputSlice> = active
            .iter()
            .map(|input| read_input_slice(input, overflow, key_start..key_end, false))
            .collect::<Result<Vec<_>, _>>()?;
        let mut local: FxHashMap<Box<[u8]>, u64> = FxHashMap::default();
        let mut encoded = Vec::new();
        let mut merged_entries = Vec::new();
        let mut seeds = 0u64;
        merge_slices(&inputs, |_, members| {
            seeds += 1;
            merged_entries.clear();
            for &(input_idx, seed_idx) in members {
                let s = &inputs[input_idx];
                merged_entries.extend_from_slice(
                    &s.entries[s.entry_offsets[seed_idx]..s.entry_offsets[seed_idx + 1]],
                );
            }
            if merged_entries.len() > 1 {
                encoded.clear();
                encode_color_set(&merged_entries, &mut encoded);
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
}

/// Pass 2 (main tier): parallel streaming k-way merge directly into `SeedWriter`.
fn stream_merge_tier(
    active: &[ActiveInput<'_>],
    overflow: bool,
    out_bucket_bits: u32,
    ids: &FxHashMap<&[u8], u32>,
    locators: bool,
    mut writer: SeedWriter,
) -> Result<(u64, SeedWriter), IndexError> {
    let slice_bits = out_bucket_bits.min(12);
    let slices: Vec<usize> = (0..1usize << slice_bits).collect();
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
        for round in slices.chunks(WRITE_ROUND) {
            let round = round
                .par_iter()
                .map(|&slice| {
                    encode_merged_slice(
                        active,
                        overflow,
                        slice,
                        slice_bits,
                        out_bucket_bits,
                        ids,
                        locators,
                        false,
                    )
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
        let pushed = pushing
            .join()
            .unwrap_or_else(|panic| std::panic::resume_unwind(panic));
        (encoded, pushed)
    });
    encoded?;
    pushed
}

/// Pass 2 (overflow tier): parallel streaming k-way merge directly into `SeedWriter` +
/// `OverflowFilter`.
fn stream_merge_overflow(
    active: &[ActiveInput<'_>],
    out_bucket_bits: u32,
    ids: &FxHashMap<&[u8], u32>,
    locators: bool,
    mut writer: SeedWriter,
    overflow_seeds: u64,
) -> Result<(u64, OverflowFilter, SeedWriter), IndexError> {
    let slice_bits = out_bucket_bits.min(10);
    let slices: Vec<usize> = (0..1usize << slice_bits).collect();
    let (send, receive) = std::sync::mpsc::sync_channel::<Vec<Vec<EncodedBucket>>>(1);
    let (encoded, pushed) = std::thread::scope(|scope| {
        let pushing = scope.spawn(move || {
            let mut seeds = 0u64;
            let mut filter = OverflowFilter::new(overflow_seeds);
            for unit in receive.into_iter().flatten() {
                for bucket in unit {
                    for &key in &bucket.keys {
                        filter.insert(key);
                    }
                    writer.push_overflow_bucket(bucket.bucket, &bucket.sketch, &bucket.locators)?;
                    seeds += bucket.seeds;
                }
            }
            Ok::<_, IndexError>((seeds, filter, writer))
        });
        let mut encoded = Ok(());
        for round in slices.chunks(WRITE_ROUND) {
            let round = round
                .par_iter()
                .map(|&slice| {
                    encode_merged_slice(
                        active,
                        true,
                        slice,
                        slice_bits,
                        out_bucket_bits,
                        ids,
                        locators,
                        true,
                    )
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
        let pushed = pushing
            .join()
            .unwrap_or_else(|panic| std::panic::resume_unwind(panic));
        (encoded, pushed)
    });
    encoded?;
    pushed
}

#[allow(clippy::too_many_arguments)]
fn encode_merged_slice(
    active: &[ActiveInput<'_>],
    overflow: bool,
    slice: usize,
    slice_bits: u32,
    out_bucket_bits: u32,
    ids: &FxHashMap<&[u8], u32>,
    locators: bool,
    record_keys: bool,
) -> Result<Vec<EncodedBucket>, IndexError> {
    let shift = TIER_KEY_BITS - slice_bits;
    let key_start = (slice as u64) << shift;
    let key_end = ((slice as u64) + 1) << shift;
    let inputs: Vec<InputSlice> = active
        .iter()
        .map(|input| read_input_slice(input, overflow, key_start..key_end, locators))
        .collect::<Result<Vec<_>, _>>()?;
    let check_bits = TIER_KEY_BITS - out_bucket_bits;
    let check_mask = (1u64 << check_bits) - 1;
    let mut encoded_buckets = Vec::new();
    let mut cur_bucket: Option<usize> = None;
    let mut seeds: Vec<(u64, u32)> = Vec::new();
    let mut keys: Vec<u64> = Vec::new();
    let mut seed_pairs: Vec<u32> = Vec::new();
    let mut pair_locations: Vec<u32> = Vec::new();
    let mut values: Vec<u32> = Vec::new();
    let mut merged_entries: Vec<u32> = Vec::new();
    let mut set_bytes: Vec<u8> = Vec::new();
    let flush = |bucket: usize,
                 seeds: &mut Vec<(u64, u32)>,
                 keys: &mut Vec<u64>,
                 seed_pairs: &mut Vec<u32>,
                 pair_locations: &mut Vec<u32>,
                 values: &mut Vec<u32>,
                 out: &mut Vec<EncodedBucket>| {
        if seeds.is_empty() {
            return;
        }
        let mut sketch = Vec::new();
        encode_sketch_bucket(seeds, check_bits, &mut sketch);
        let mut loc = Vec::new();
        if locators {
            encode_locator_bucket(seed_pairs, pair_locations, values, &mut loc);
        }
        out.push(EncodedBucket {
            bucket,
            seeds: seeds.len() as u64,
            sketch,
            locators: loc,
            keys: std::mem::take(keys),
        });
        seeds.clear();
        seed_pairs.clear();
        pair_locations.clear();
        values.clear();
    };
    merge_slices(&inputs, |key, members| {
        let bucket = (key >> check_bits) as usize;
        if let Some(prev) = cur_bucket
            && prev != bucket
        {
            flush(
                prev,
                &mut seeds,
                &mut keys,
                &mut seed_pairs,
                &mut pair_locations,
                &mut values,
                &mut encoded_buckets,
            );
        }
        cur_bucket = Some(bucket);
        merged_entries.clear();
        for &(input_idx, seed_idx) in members {
            let s = &inputs[input_idx];
            let range = s.entry_offsets[seed_idx]..s.entry_offsets[seed_idx + 1];
            merged_entries.extend_from_slice(&s.entries[range.clone()]);
            if locators {
                for pair_idx in range {
                    let loc_range = s.loc_pair_offsets[pair_idx]..s.loc_pair_offsets[pair_idx + 1];
                    pair_locations.push((loc_range.end - loc_range.start) as u32);
                    values.extend_from_slice(&s.loc_values[loc_range]);
                }
            }
        }
        let id = if merged_entries.len() == 1 {
            merged_entries[0]
        } else {
            set_bytes.clear();
            encode_color_set(&merged_entries, &mut set_bytes);
            *ids.get(&set_bytes[..])
                .ok_or_else(|| IndexError::format("a color set changed between two reads"))?
        };
        seeds.push((key & check_mask, id));
        if record_keys {
            keys.push(key);
        }
        if locators {
            seed_pairs.push(merged_entries.len() as u32);
        }
        Ok(())
    })?;
    if let Some(prev) = cur_bucket {
        flush(
            prev,
            &mut seeds,
            &mut keys,
            &mut seed_pairs,
            &mut pair_locations,
            &mut values,
            &mut encoded_buckets,
        );
    }
    Ok(encoded_buckets)
}

/// Reads the surviving seeds (and optionally locators) of `input` whose raw tier key lies in
/// `key_range`.
fn read_input_slice(
    input: &ActiveInput<'_>,
    overflow: bool,
    key_range: Range<u64>,
    with_locators: bool,
) -> Result<InputSlice, IndexError> {
    let bucket_bits = if overflow {
        input.seeds.overflow_bucket_bits()
    } else {
        input.seeds.bucket_bits()
    };
    if bucket_bits == 0 || key_range.is_empty() {
        return Ok(InputSlice::default());
    }
    let check_bits = TIER_KEY_BITS - bucket_bits;
    let first_bucket = (key_range.start >> check_bits) as u32;
    let last_bucket = ((key_range.end - 1) >> check_bits) as u32;
    let buckets: Vec<u32> = (first_bucket..=last_bucket).collect();
    let mut raw_seeds: Vec<(u64, u32, u32, ColorSetId)> = Vec::new();
    let mut collect = |bucket: u32, part: super::buckets::SketchBucket<'_>| {
        let prefix = u64::from(bucket) << check_bits;
        for place in 0..part.len() {
            let key = prefix | part.check(place);
            if key >= key_range.start && key < key_range.end {
                raw_seeds.push((key, bucket, place, ColorSetId(part.color_set(place))));
            }
        }
        Ok(())
    };
    if overflow {
        input
            .seeds
            .read_overflow_sketch_buckets(&buckets, &mut collect)?;
    } else {
        input.seeds.read_sketch_buckets(&buckets, &mut collect)?;
    }
    if raw_seeds.is_empty() {
        return Ok(InputSlice::default());
    }
    let sets = input.seeds.read_color_sets(raw_seeds.iter().map(|s| s.3))?;
    let mut out = InputSlice {
        entry_offsets: vec![0],
        loc_pair_offsets: if with_locators { vec![0] } else { Vec::new() },
        ..InputSlice::default()
    };
    // Surviving seed metadata needed only when reading locators: (bucket, place, kept ranks range).
    let mut loc_meta: Vec<(u32, u32, usize, usize)> = Vec::new();
    let mut kept_ranks: Vec<u32> = Vec::new();
    for &(key, bucket, place, id) in &raw_seeds {
        let Some(entries) = sets.entries(id) else {
            return Err(IndexError::format("missing color set in input shard"));
        };
        let start_entries = out.entries.len();
        let start_ranks = kept_ranks.len();
        if input.keep_all {
            out.entries
                .extend(entries.iter().map(|&e| input.entry_offset + e));
            if with_locators {
                kept_ranks.extend(0..entries.len() as u32);
            }
        } else {
            for (rank, &entry) in entries.iter().enumerate() {
                if let Some(&new) = input
                    .new_entries
                    .get(entry as usize)
                    .filter(|&&new| new != u32::MAX)
                {
                    out.entries.push(new);
                    if with_locators {
                        kept_ranks.push(rank as u32);
                    }
                }
            }
        }
        if out.entries.len() > start_entries {
            out.keys.push(key);
            out.entry_offsets.push(out.entries.len());
            if with_locators {
                loc_meta.push((bucket, place, start_ranks, kept_ranks.len()));
            }
        }
    }
    if with_locators && !loc_meta.is_empty() {
        let mut loc_buckets: Vec<u32> = loc_meta.iter().map(|m| m.0).collect();
        loc_buckets.dedup();
        let mut next = 0usize;
        let mut scratch = Vec::new();
        let mut read_loc = |bucket: u32, part: super::buckets::LocatorBucket<'_>| {
            while let Some(&(_, place, r_start, r_end)) =
                loc_meta.get(next).filter(|m| m.0 == bucket)
            {
                next += 1;
                let ranks = kept_ranks[r_start..r_end].iter().copied();
                part.seed_locations(place, ranks, &mut scratch, |_, locs| {
                    out.loc_values.extend_from_slice(locs);
                    out.loc_pair_offsets.push(out.loc_values.len());
                })?;
            }
            Ok(())
        };
        if overflow {
            input
                .seeds
                .read_overflow_locator_buckets(&loc_buckets, &mut read_loc)?;
        } else {
            input
                .seeds
                .read_locator_buckets(&loc_buckets, &mut read_loc)?;
        }
        if next != loc_meta.len() {
            return Err(IndexError::format("seeds locator bucket count mismatch"));
        }
    }
    Ok(out)
}

/// K-way merges strictly ascending `InputSlice`s, calling `visit(raw_key, members)` where
/// `members` holds `(input_idx, seed_idx)` pairs in strictly ascending `input_idx` order.
fn merge_slices(
    inputs: &[InputSlice],
    mut visit: impl FnMut(u64, &[(usize, usize)]) -> Result<(), IndexError>,
) -> Result<(), IndexError> {
    if inputs.len() == 1 {
        let slice = &inputs[0];
        for (seed_idx, &key) in slice.keys.iter().enumerate() {
            visit(key, &[(0, seed_idx)])?;
        }
        return Ok(());
    }
    let mut heap: BinaryHeap<Reverse<(u64, usize, usize)>> =
        BinaryHeap::with_capacity(inputs.len());
    for (input_idx, slice) in inputs.iter().enumerate() {
        if let Some(&key) = slice.keys.first() {
            heap.push(Reverse((key, input_idx, 0)));
        }
    }
    let mut members: Vec<(usize, usize)> = Vec::with_capacity(inputs.len());
    while let Some(Reverse((key, input_idx, seed_idx))) = heap.pop() {
        members.clear();
        members.push((input_idx, seed_idx));
        let next = seed_idx + 1;
        if let Some(&next_key) = inputs[input_idx].keys.get(next) {
            heap.push(Reverse((next_key, input_idx, next)));
        }
        while let Some(&Reverse((peek_key, _, _))) = heap.peek() {
            if peek_key != key {
                break;
            }
            let Reverse((_, other_idx, other_seed)) = heap.pop().unwrap();
            members.push((other_idx, other_seed));
            let next = other_seed + 1;
            if let Some(&next_key) = inputs[other_idx].keys.get(next) {
                heap.push(Reverse((next_key, other_idx, next)));
            }
        }
        visit(key, &members)?;
    }
    Ok(())
}

/// `path` with its `.` and `..` parts resolved, without following links.
fn normalized(path: &Path) -> PathBuf {
    let mut result = PathBuf::new();
    for part in path.components() {
        match part {
            Component::CurDir => {}
            Component::ParentDir => drop(result.pop()),
            part => result.push(part),
        }
    }
    result
}

/// The path of the file `file` relative to the directory `directory`, both absolute, with `/`
/// between parts.
fn relative_path(directory: &Path, file: &Path) -> Result<String, IndexError> {
    let from: Vec<Component<'_>> = directory.components().collect();
    let to: Vec<Component<'_>> = file.components().collect();
    let common = from.iter().zip(&to).take_while(|(a, b)| a == b).count();
    let mut parts = vec![".."; from.len() - common];
    for part in &to[common..] {
        let text = part.as_os_str().to_str();
        parts.push(
            text.ok_or_else(|| {
                IndexError::Input(format!("{} is not a UTF-8 path", file.display()))
            })?,
        );
    }
    Ok(parts.join("/"))
}

/// Runs `build` on a fresh temporary directory next to `output`, and moves it to `output` when
/// it succeeds; a failed build leaves nothing behind.
fn in_partial_directory<T>(
    output: &Path,
    build: impl FnOnce(&Path) -> Result<T, IndexError>,
) -> Result<T, IndexError> {
    if output.exists() {
        return Err(IndexError::Input(format!(
            "{} already exists: remove it or choose another output",
            output.display()
        )));
    }
    if output.file_name().is_none() {
        return Err(IndexError::Input(
            "the output needs a directory name".into(),
        ));
    }
    let parent = output
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    let partial = tempfile::Builder::new()
        .prefix(".jam-reshard-")
        .tempdir_in(parent)
        .at(parent)?;
    let built = build(partial.path())?;
    std::fs::rename(partial.path(), output).at(output)?;
    let _ = partial.keep();
    Ok(built)
}

/// Cuts entries with these weights, in order, into contiguous non-empty groups by `split`.
pub(crate) fn split_groups(weights: &[u64], split: Split) -> Result<Vec<Range<usize>>, IndexError> {
    if weights.is_empty() {
        return Err(IndexError::Input("the inputs hold no entries".into()));
    }
    match split {
        Split::MaxSeedLocations(0) => Err(IndexError::Input(
            "the largest seed locations per shard must be at least 1".into(),
        )),
        Split::MaxSeedLocations(limit) => Ok(cut(weights, limit, usize::MAX)),
        Split::Shards(count) if count == 0 || count > weights.len() => {
            Err(IndexError::Input(format!(
                "the shard count must be 1 to {}, the entries of the inputs",
                weights.len()
            )))
        }
        Split::Shards(count) => {
            // The smallest limit whose greedy cut needs at most `count` groups.
            let (mut low, mut high) = (*weights.iter().max().unwrap_or(&0), weights.iter().sum());
            while low < high {
                let middle = low + (high - low) / 2;
                if cut(weights, middle, usize::MAX).len() <= count {
                    high = middle;
                } else {
                    low = middle + 1;
                }
            }
            Ok(cut(weights, low, count))
        }
    }
}

/// Fills each group up to `limit` weight. A group also ends when the entries left are just
/// enough to give each of the remaining groups one, so a count of groups is met exactly.
fn cut(weights: &[u64], limit: u64, groups: usize) -> Vec<Range<usize>> {
    let mut ranges = Vec::new();
    let (mut start, mut weight) = (0, 0u64);
    for (index, &next) in weights.iter().enumerate().skip(1) {
        weight += weights[index - 1];
        let groups_after = groups.saturating_sub(ranges.len() + 1);
        if weight + next > limit || weights.len() - index == groups_after {
            ranges.push(start..index);
            (start, weight) = (index, 0);
        }
    }
    ranges.push(start..weights.len());
    ranges
}

#[cfg(test)]
mod tests {
    use super::*;

    fn weights_of(weights: &[u64], groups: &[Range<usize>]) -> Vec<u64> {
        groups
            .iter()
            .map(|g| weights[g.clone()].iter().sum())
            .collect()
    }

    #[test]
    fn groups_stay_balanced() {
        let weights = [5, 1, 1, 1, 1, 1, 9, 2, 2, 2, 3, 1];
        for count in 1..=weights.len() {
            let groups = split_groups(&weights, Split::Shards(count)).unwrap();
            assert_eq!(groups.len(), count);
            assert_eq!(groups[0].start, 0);
            assert_eq!(groups.last().unwrap().end, weights.len());
            assert!(groups.windows(2).all(|pair| pair[0].end == pair[1].start));
            assert!(groups.iter().all(|group| !group.is_empty()));
        }
        let groups = split_groups(&weights, Split::Shards(3)).unwrap();
        assert_eq!(weights_of(&weights, &groups), [10, 9, 10]);
        let groups = split_groups(&[1, 1, 1, 1], Split::Shards(3)).unwrap();
        assert_eq!(groups, [0..2, 2..3, 3..4]);
        let groups = split_groups(&weights, Split::MaxSeedLocations(8)).unwrap();
        assert_eq!(weights_of(&weights, &groups), [8, 2, 9, 6, 4]);
        assert!(split_groups(&weights, Split::Shards(13)).is_err());
        assert!(split_groups(&weights, Split::Shards(0)).is_err());
        assert!(split_groups(&weights, Split::MaxSeedLocations(0)).is_err());
        assert!(split_groups(&[], Split::Shards(1)).is_err());
    }
}
