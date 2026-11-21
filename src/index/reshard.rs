//! Reshards an index: input shards into output shards of contiguous entry groups, balanced by their
//! seed locations.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

//! Entries keep their packed sequences; each output shard writes its seeds file from the seed
//! records of its entries, read from the seeds files of the inputs. The groups depend only on the
//! inputs and the split, never on the thread count.

use super::build::complete_shard;
use super::index_file::{INDEX_FILE, INDEX_FORMAT_VERSION, IndexFile, ShardRecord};
use super::manifest::{FileRecord, Manifest, Parameters, check_names, sha256_hex};
use super::seed_file::{ColorSetId, SeedFile, TIER_KEY_BITS, tagged_key};
use super::sequence_file::{
    INDEX_EXTENSION, Piece, place_entries, sequence_file_names, write_sequence_files,
};
use super::sources::Location;
use super::spill::{SeedSpill, seed_record};
use super::{AtPath, IndexError};
use crate::storage::LocalFile;
use rayon::prelude::*;
use std::ops::Range;
use std::path::{Component, Path, PathBuf};
use std::sync::Arc;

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

/// One input index file, opened for copying its entries.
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
/// directory whose final path is `target`. It points into the sequence files of the inputs, or
/// with `copy_sequences` copies the packed sequences into its own sequence file `NAME.jamseq`.
fn write_shard(
    shards: &[InputShard],
    part: &[EntrySource],
    (directory, target): (&Path, &Path),
    name: &str,
    options: &ReshardOptions,
) -> Result<Manifest, IndexError> {
    let locators = shards[0].seeds.has_locators();
    let mut entries = Vec::with_capacity(part.len());
    let mut tables = Vec::with_capacity(part.len());
    let mut files: Vec<FileRecord> = Vec::new();
    let mut pieces = Vec::new();
    for &EntrySource { shard, entry } in part {
        let input = &shards[shard];
        let mut record = input.manifest.entries[entry as usize].clone();
        if locators {
            tables.push(input.seeds.contig_table_bytes(entry)?);
        }
        if let Some(sequence) = &mut record.sequence {
            let file = &input.manifest.sequence_files[sequence.file];
            let source = normalized(&input.path.with_file_name("").join(&file.path));
            // The path from the output directory to the input's sequence file.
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
    let spill = SeedSpill::create(&options.temporary_directory)?;
    for (shard, input) in shards.iter().enumerate() {
        // The new entry of each input entry that this output shard holds.
        let mut new_entries = vec![u32::MAX; input.manifest.entries.len()];
        for (new, source) in part.iter().enumerate() {
            if source.shard == shard {
                new_entries[source.entry as usize] = new as u32;
            }
        }
        if new_entries.iter().any(|&new| new != u32::MAX) {
            spill_input(&input.seeds, &new_entries, &spill)?;
        }
    }
    let parameters = shards[0].manifest.parameters;
    let tables = locators.then_some(tables);
    let path = directory.join(format!("{name}.{INDEX_EXTENSION}"));
    complete_shard(&path, parameters, entries, files, spill, None, tables)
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

/// Runs `build` on a fresh partial directory next to `output`, and moves it to `output` when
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
    let name = output
        .file_name()
        .ok_or_else(|| IndexError::Input("the output needs a directory name".into()))?
        .to_string_lossy()
        .into_owned();
    let partial = output.with_file_name(format!("{name}.partial-{}", std::process::id()));
    std::fs::create_dir(&partial).at(&partial)?;
    match build(&partial) {
        Ok(built) => {
            std::fs::rename(&partial, output).at(output)?;
            Ok(built)
        }
        Err(error) => {
            let _ = std::fs::remove_dir_all(&partial);
            Err(error)
        }
    }
}

/// Buckets of an input that one parallel step reads.
const CHUNK_BUCKETS: u32 = 1 << 12;

/// Spills the seed records of the entries of an input seeds file that `new_entries` maps to an
/// entry of the output shard (others are `u32::MAX`).
fn spill_input(file: &SeedFile, new_entries: &[u32], spill: &SeedSpill) -> Result<(), IndexError> {
    spill_tier(file, new_entries, spill, false)?;
    if file.overflow_bucket_bits() > 0 {
        spill_tier(file, new_entries, spill, true)?;
    }
    Ok(())
}

fn spill_tier(
    file: &SeedFile,
    new_entries: &[u32],
    spill: &SeedSpill,
    overflow: bool,
) -> Result<(), IndexError> {
    let bucket_bits = if overflow {
        file.overflow_bucket_bits()
    } else {
        file.bucket_bits()
    };
    let buckets = 1u32 << bucket_bits;
    let check_bits = TIER_KEY_BITS - bucket_bits;
    (0..buckets.div_ceil(CHUNK_BUCKETS))
        .into_par_iter()
        .try_for_each(|chunk| {
            let first = chunk * CHUNK_BUCKETS;
            let list: Vec<u32> = (first..buckets.min(first + CHUNK_BUCKETS)).collect();
            let mut seeds: Vec<(u32, u64, ColorSetId)> = Vec::new();
            let mut collect = |bucket: u32, part: super::buckets::SketchBucket<'_>| {
                for place in 0..part.len() {
                    let raw = (u64::from(bucket) << check_bits) | part.check(place);
                    let key = tagged_key(overflow, raw);
                    seeds.push((bucket, key, ColorSetId(part.color_set(place))));
                }
                Ok(())
            };
            if overflow {
                file.read_overflow_sketch_buckets(&list, &mut collect)?;
            } else {
                file.read_sketch_buckets(&list, &mut collect)?;
            }
            let sets = file.read_color_sets(seeds.iter().map(|seed| seed.2))?;
            let mut records = Vec::new();
            if !file.has_locators() {
                for &(_, key, id) in &seeds {
                    for &entry in sets.entries(id).unwrap_or_default() {
                        if let Some(&new) = new_entries
                            .get(entry as usize)
                            .filter(|&&new| new != u32::MAX)
                        {
                            records.push(seed_record(key, new, 0));
                        }
                    }
                }
                return spill.push(&mut records);
            }
            let mut read_loc = |bucket: u32, part: super::buckets::LocatorBucket<'_>| {
                let first = seeds.partition_point(|seed| seed.0 < bucket);
                part.for_each(|place, rank, location| {
                    let damaged = || IndexError::format("seeds locator bucket");
                    let (_, key, id) = *seeds.get(first + place as usize).ok_or_else(damaged)?;
                    let entries = sets.entries(id).ok_or_else(damaged)?;
                    let entry = *entries.get(rank as usize).ok_or_else(damaged)?;
                    match new_entries.get(entry as usize) {
                        Some(&new) if new != u32::MAX => {
                            records.push(seed_record(key, new, location));
                        }
                        _ => {}
                    }
                    Ok(())
                })
            };
            if overflow {
                file.read_overflow_locator_buckets(&list, &mut read_loc)?;
            } else {
                file.read_locator_buckets(&list, &mut read_loc)?;
            }
            spill.push(&mut records)
        })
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
