//! Reshards an index: input shards into output shards of contiguous entry groups, balanced by their
//! seed locations, using a zero-spill streaming key-order merge over sorted input buckets.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

//! Entries keep their packed sequences; each output shard streams its seeds file directly from the
//! sorted sketch and locator buckets of the input shards without writing spill files. The output
//! depends only on the inputs and the split, never on the thread count.

use super::buckets::{encode_locator_bucket, encode_sketch_bucket};
use super::color_table::{ColorCounter, ColorTable, LocalColorCounter};
use super::index_file::{INDEX_FILE, INDEX_FORMAT_VERSION, IndexFile, ShardRecord};
use super::manifest::{
    FORMAT_VERSION, FileRecord, Manifest, Parameters, check_names, choose_bucket_bits, sha256_hex,
};
use super::seed_file::{ColorSetId, OverflowFilter, SeedFile, TIER_KEY_BITS, encode_color_set};
use super::seed_writer::{SeedFileShape, SeedWriter};
use super::sequence_file::{
    INDEX_EXTENSION, Piece, Place, place_entries, sequence_file_names, write_sequence_files,
};
use super::sources::Location;
use super::{AtPath, IndexError};
use crate::FastMap;
use crate::storage::{LocalFile, PinnedSource, ReadAt, ReadCost, checked_end, lock};
use rayon::prelude::*;
use sha2::{Digest, Sha256};
use std::cmp::Reverse;
use std::collections::BinaryHeap;
use std::io::{self, Write};
use std::ops::Range;
use std::path::{Component, Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, Mutex};

/// Slices encoded per parallel round in Pass 2.
const WRITE_ROUND: usize = 64;
/// Bytes read ahead per LRU window in `SequentialReader` (1 MiB).
const SEQUENTIAL_WINDOW_BYTES: usize = 1 << 20;
/// Number of LRU windows in `SequentialReader`: the four sections of each of up to 16 slices that
/// one parallel S3 round reads, twice over (128 x 1 MiB = 128 MiB cap per active S3 input shard),
/// so concurrent slices do not evict one another's windows.
const SEQUENTIAL_MAX_WINDOWS: usize = 4 * 16 * 2;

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

/// One cached read-ahead window inside [`SequentialReader`].
struct WindowSlot {
    start: u64,
    data: Vec<u8>,
    last_used: u64,
}

/// LRU window table guarded by [`SequentialReader`]'s mutex.
struct SequentialState {
    slots: Vec<WindowSlot>,
    tick: u64,
}

/// Bounded sequential read-ahead `ReadAt` wrapper used for streaming S3 inputs during resharding.
/// Keeps up to `max_windows` reusable LRU buffers of `window_bytes` each (default 128 x 1 MiB) so
/// sketch, color-set offset, color-set payload, and locator sections advance monotonically
/// without evicting one another.
struct SequentialReader {
    inner: Arc<dyn ReadAt>,
    size: u64,
    window_bytes: usize,
    max_windows: usize,
    state: Mutex<SequentialState>,
}

impl SequentialReader {
    fn new(inner: Arc<dyn ReadAt>) -> Self {
        Self::with_windows(inner, SEQUENTIAL_WINDOW_BYTES, SEQUENTIAL_MAX_WINDOWS)
    }

    fn with_windows(inner: Arc<dyn ReadAt>, window_bytes: usize, max_windows: usize) -> Self {
        let size = inner.size();
        Self {
            inner,
            size,
            window_bytes: window_bytes.max(1),
            max_windows: max_windows.max(1),
            state: Mutex::new(SequentialState {
                slots: Vec::new(),
                tick: 0,
            }),
        }
    }
}

impl ReadAt for SequentialReader {
    fn read_exact_at(&self, offset: u64, buffer: &mut [u8]) -> io::Result<()> {
        let _end = checked_end(offset, buffer.len(), self.size)?;
        if buffer.is_empty() {
            return Ok(());
        }
        let mut cur = offset;
        let mut rem = buffer;
        while !rem.is_empty() {
            let mut state = lock(&self.state);
            let hit = state
                .slots
                .iter()
                .enumerate()
                .find(|(_, slot)| {
                    !slot.data.is_empty()
                        && slot.start <= cur
                        && cur < slot.start + slot.data.len() as u64
                })
                .map(|(idx, _)| idx);
            if let Some(idx) = hit {
                state.tick += 1;
                let tick = state.tick;
                let slot = &mut state.slots[idx];
                slot.last_used = tick;
                let rel = (cur - slot.start) as usize;
                let avail = slot.data.len() - rel;
                let take = rem.len().min(avail);
                rem[..take].copy_from_slice(&slot.data[rel..rel + take]);
                cur += take as u64;
                rem = &mut rem[take..];
                continue;
            }
            if rem.len() >= self.window_bytes {
                drop(state);
                return self.inner.read_exact_at(cur, rem);
            }
            let fetch_len = (self.size - cur).min(self.window_bytes as u64) as usize;
            // Reuse a window whose end meets `cur` so advancing one sequential section does not
            // evict another active section's window.
            let slot_idx = if let Some((idx, _)) =
                state.slots.iter().enumerate().find(|(_, slot)| {
                    !slot.data.is_empty() && slot.start + slot.data.len() as u64 == cur
                }) {
                idx
            } else if state.slots.len() < self.max_windows {
                state.slots.push(WindowSlot {
                    start: 0,
                    data: Vec::new(),
                    last_used: 0,
                });
                state.slots.len() - 1
            } else {
                state
                    .slots
                    .iter()
                    .enumerate()
                    .min_by_key(|(_, slot)| slot.last_used)
                    .map_or(0, |(idx, _)| idx)
            };
            let slot = &mut state.slots[slot_idx];
            // Detach the slot buffer before reading so an error or panic unwind can never leave
            // zero-filled bytes visible through lock poison recovery.
            let mut buf = std::mem::take(&mut slot.data);
            slot.start = 0;
            slot.last_used = 0;
            // The fetch runs unlocked, so other reads of this input go on meanwhile.
            drop(state);
            buf.resize(fetch_len, 0);
            self.inner.read_exact_at(cur, &mut buf)?;
            let take = rem.len();
            rem.copy_from_slice(&buf[..take]);
            let mut state = lock(&self.state);
            state.tick += 1;
            let tick = state.tick;
            let slot = &mut state.slots[slot_idx];
            if slot.data.is_empty() {
                *slot = WindowSlot {
                    start: cur,
                    data: buf,
                    last_used: tick,
                };
            }
            return Ok(());
        }
        Ok(())
    }

    fn size(&self) -> u64 {
        self.size
    }

    fn version(&self) -> io::Result<u64> {
        self.inner.version()
    }

    fn read_cost(&self) -> ReadCost {
        self.inner.read_cost()
    }
}

/// Reshards `inputs`, in order, into the new index directory `output`. An input is a local index
/// file, a local index directory (with `index.json`), an `s3://bucket/prefix/NAME.jam` object, or
/// an `s3://` index directory (with `index.json`), whose index files are taken in order.
pub fn reshard(
    inputs: &[PathBuf],
    output: &Path,
    options: &ReshardOptions,
) -> Result<IndexFile, IndexError> {
    let mut _runtime = None;
    let mut s3_config = None;
    let mut locations = Vec::with_capacity(inputs.len());
    for input in inputs {
        let text = input.to_string_lossy();
        if text.starts_with("s3://") {
            let config = match &s3_config {
                Some(config) => config,
                None => {
                    let rt = tokio::runtime::Builder::new_multi_thread()
                        .enable_all()
                        .build()
                        .map_err(IndexError::Io)?;
                    let cfg = crate::storage::S3Config::from_environment(
                        crate::storage::S3Limits::default(),
                        rt.handle().clone(),
                    )?;
                    _runtime = Some(rt);
                    s3_config = Some(cfg);
                    s3_config.as_ref().unwrap()
                }
            };
            locations.push(s3_input_location(&text, config)?);
        } else {
            locations.push(Location::File(input.clone()));
        }
    }
    options.reshard_locations(&locations, output, None)
}

impl ReshardOptions {
    /// Reshards pre-resolved local or S3 [`Location`] inputs into the new local index directory
    /// `output`. When any S3 input holds packed sequences and `copy_sequences` is false,
    /// `sequence_base` must name the destination S3 directory prefix (for example
    /// `s3://bucket/prefix/shards/s00`) so relative sequence paths are computed accurately.
    pub fn reshard_locations(
        &self,
        inputs: &[Location],
        output: &Path,
        sequence_base: Option<&str>,
    ) -> Result<IndexFile, IndexError> {
        if let Some(base) = sequence_base {
            let (_, prefix) = split_s3_url(base)?;
            let _ = normalize_s3_segments(prefix)?;
        }
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(self.threads.max(1))
            .build()?;
        let shards = pool.install(|| open_input_locations(inputs))?;
        reshard_opened_shards(&shards, output, self, sequence_base, &pool)
    }
}

/// Validates S3 sequence-base constraints and reshards already-opened input shards into `output`.
fn reshard_opened_shards(
    shards: &[InputShard],
    output: &Path,
    options: &ReshardOptions,
    sequence_base: Option<&str>,
    pool: &rayon::ThreadPool,
) -> Result<IndexFile, IndexError> {
    if !options.copy_sequences {
        let has_local_seq = shards.iter().any(|shard| {
            matches!(shard.origin, InputOrigin::Local(_))
                && !shard.manifest.sequence_files.is_empty()
        });
        let has_s3_seq = shards.iter().any(|shard| {
            matches!(shard.origin, InputOrigin::S3 { .. })
                && !shard.manifest.sequence_files.is_empty()
        });
        if has_local_seq && has_s3_seq {
            return Err(IndexError::Input(
                "mixing local and s3:// inputs with sequence files requires --copy-sequences"
                    .into(),
            ));
        }
        for shard in shards {
            if let InputOrigin::S3 { url, .. } = &shard.origin
                && !shard.manifest.sequence_files.is_empty()
            {
                let base = sequence_base.ok_or_else(|| {
                    IndexError::Input(
                        "s3:// inputs without --copy-sequences require --sequence-base \
                         <s3://bucket/prefix> (or pass --copy-sequences)"
                            .into(),
                    )
                })?;
                for file in &shard.manifest.sequence_files {
                    let (bucket, key) = resolve_s3_sequence_url(url, &file.path)?;
                    let _ = relative_s3_url(base, &bucket, &key)?;
                }
            }
        }
    }
    let mut sources = Vec::new();
    for (shard, input) in shards.iter().enumerate() {
        let entries = 0..input.manifest.entries.len() as u32;
        sources.extend(entries.map(|entry| EntrySource { shard, entry }));
    }
    let weights: Vec<u64> = (sources.iter())
        .map(|source| shards[source.shard].manifest.entries[source.entry as usize].seed_locations)
        .collect();
    let groups = split_groups(&weights, options.split)?;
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
                pool.install(|| output_shard(shards, &part, place, options, sequence_base))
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

/// Where an opened input shard lives.
enum InputOrigin {
    Local(PathBuf),
    S3 { location: Location, url: String },
}

/// One input index file, opened for streaming its entries.
struct InputShard {
    origin: InputOrigin,
    manifest: Manifest,
    seeds: SeedFile,
}

impl InputShard {
    fn is_s3(&self) -> bool {
        matches!(self.origin, InputOrigin::S3 { .. })
    }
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
    is_s3: bool,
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

/// Normalizes a raw `s3://...` CLI input string into an S3 object [`Location`], turning directory
/// prefixes (without `.jam` or `/index.json`) into `.../index.json`.
fn s3_input_location(raw: &str, config: &crate::storage::S3Config) -> Result<Location, IndexError> {
    let rest = raw
        .strip_prefix("s3://")
        .unwrap_or(raw)
        .trim_end_matches('/');
    if rest.is_empty() {
        Location::s3("s3://", config)
    } else if rest.ends_with(".jam") || rest.ends_with(&format!("/{INDEX_FILE}")) {
        Location::s3(&format!("s3://{rest}"), config)
    } else {
        Location::s3(&format!("s3://{rest}/{INDEX_FILE}"), config)
    }
}

/// Parses and validates an `index.json` payload (matching [`IndexFile::read`]).
fn parse_index_file(bytes: &[u8]) -> Result<IndexFile, IndexError> {
    let index: IndexFile = serde_json::from_slice(bytes)
        .map_err(|error| IndexError::format(format!("index file: {error}")))?;
    if index.format_version != INDEX_FORMAT_VERSION {
        return Err(IndexError::format(format!(
            "index file format version {} is not {INDEX_FORMAT_VERSION}",
            index.format_version
        )));
    }
    let mut next = 0u64;
    for shard in &index.shards {
        let plain = Path::new(&shard.file)
            .components()
            .all(|part| matches!(part, Component::Normal(_)));
        if shard.first_entry != next || shard.entries == 0 || !plain {
            return Err(IndexError::format("index file shard list"));
        }
        next += shard.entries;
    }
    Ok(index)
}

/// Reads an S3 `index.json` object with a single plain GET request (never HEAD) through `config`.
fn read_s3_bytes(location: &str, config: &crate::storage::S3Config) -> Result<Vec<u8>, IndexError> {
    Ok(crate::storage::S3Object::read_whole(config, location)?)
}

/// Opens every input index file, expanding local and S3 index directories, and checks that they
/// fit together.
fn open_input_locations(inputs: &[Location]) -> Result<Vec<InputShard>, IndexError> {
    let mut expanded: Vec<(Location, Option<String>)> = Vec::new();
    for input in inputs {
        match input {
            Location::File(path) => {
                if path.join(INDEX_FILE).exists() {
                    let index = IndexFile::read(path)?;
                    index.verify(path)?;
                    for shard_path in index.shard_files(path) {
                        expanded.push((Location::File(shard_path), None));
                    }
                } else {
                    expanded.push((Location::File(path.clone()), None));
                }
            }
            Location::S3 { location, config } => {
                let trimmed = location.trim_end_matches('/');
                let is_index_dir = !trimmed.ends_with(".jam");
                if is_index_dir {
                    let (dir_prefix, index_url) =
                        if let Some(prefix) = trimmed.strip_suffix(&format!("/{INDEX_FILE}")) {
                            (prefix, trimmed.to_string())
                        } else {
                            (trimmed, format!("{trimmed}/{INDEX_FILE}"))
                        };
                    let bytes = read_s3_bytes(&index_url, config)?;
                    let index = parse_index_file(&bytes)?;
                    for shard in &index.shards {
                        let shard_url = format!("{dir_prefix}/{}", shard.file);
                        expanded.push((
                            Location::s3(&shard_url, config)?,
                            Some(shard.manifest_sha256.clone()),
                        ));
                    }
                } else {
                    expanded.push((input.clone(), None));
                }
            }
        }
    }
    let shards = expanded
        .into_par_iter()
        .map(|(location, expected_digest)| open_one_input(location, expected_digest.as_deref()))
        .collect::<Result<Vec<_>, IndexError>>()?;
    validate_input_shards(&shards)?;
    Ok(shards)
}

/// Holds the color sets of an S3 input in memory: slices look them up all over the section, which
/// would fetch a read-ahead window per lookup. One read takes them all.
fn pin_color_sets(seeds: SeedFile, reader: Arc<dyn ReadAt>) -> Result<SeedFile, IndexError> {
    let Some(range) = seeds.color_set_bytes() else {
        return Ok(seeds);
    };
    let mut bytes = vec![0u8; (range.end - range.start) as usize];
    reader.read_exact_at(range.start, &mut bytes)?;
    let pinned = PinnedSource::new(Arc::new(bytes), range, reader);
    SeedFile::open(Arc::new(pinned))
}

/// Opens one local or S3 shard input, wrapping S3 sources in a [`SequentialReader`].
fn open_one_input(
    location: Location,
    expected_digest: Option<&str>,
) -> Result<InputShard, IndexError> {
    let head = location.head()?;
    if let Some(expected) = expected_digest
        && head.digest != expected
    {
        return Err(IndexError::Checksum(format!(
            "the manifest of {} differs from the list",
            head.file
        )));
    }
    let manifest = head.manifest;
    let (origin, seeds) = match location {
        Location::File(path) => {
            let file = LocalFile::open(&path)?;
            let seeds = SeedFile::open(Arc::new(file))?;
            let canonical = std::fs::canonicalize(&path).at(&path)?;
            (InputOrigin::Local(canonical), seeds)
        }
        Location::S3 {
            location: ref url, ..
        } => {
            let url = url.clone();
            let source = location.open(&head.file, head.bytes)?;
            let reader: Arc<dyn ReadAt> = Arc::new(SequentialReader::new(source));
            let seeds = SeedFile::open(Arc::clone(&reader))?;
            (
                InputOrigin::S3 { location, url },
                pin_color_sets(seeds, reader)?,
            )
        }
    };
    let packed = manifest
        .entries
        .iter()
        .all(|entry| entry.sequence.is_some());
    if seeds.entry_count() != manifest.entries.len() as u64 || (seeds.has_locators() && !packed) {
        let display = match &origin {
            InputOrigin::Local(path) => path.display().to_string(),
            InputOrigin::S3 { url, .. } => url.clone(),
        };
        return Err(IndexError::format(format!(
            "the seeds of {display} differ from its manifest"
        )));
    }
    Ok(InputShard {
        origin,
        manifest,
        seeds,
    })
}

/// Checks that all opened input shards share compatible parameters, locator presence, and unique
/// entry names.
fn validate_input_shards(shards: &[InputShard]) -> Result<(), IndexError> {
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
    Ok(())
}

/// Writes the index file of output shard `part` into `directory` and returns its record.
fn output_shard(
    shards: &[InputShard],
    part: &Part<'_>,
    place: (&Path, &Path),
    options: &ReshardOptions,
    sequence_base: Option<&str>,
) -> Result<ShardRecord, IndexError> {
    let name = format!("shard-{:04}", part.number);
    let manifest = write_shard(shards, part.sources, place, &name, options, sequence_base)?;
    let manifest_digest = sha256_hex(&[&manifest.to_bytes()?]);
    Ok(ShardRecord {
        file: format!("{name}.{INDEX_EXTENSION}"),
        first_entry: part.first_entry as u64,
        entries: part.sources.len() as u64,
        seed_locations: manifest.seed_locations,
        manifest_sha256: manifest_digest,
    })
}

/// Source of one packed sequence piece when `--copy-sequences` copies entries from local or S3
/// inputs.
enum PieceOrigin {
    Local(PathBuf),
    S3 { shard: usize, file_idx: usize },
}

struct ReshardPiece {
    origin: PieceOrigin,
    offset: u64,
    bytes: u64,
}

/// Streams packed sequence pieces from local files and/or S3 sequence objects into a single output
/// `.jamseq` chunk, matching `write_sequence_files` byte for byte.
fn write_sequence_file_from_sources(
    path: &Path,
    name: &str,
    shards: &[InputShard],
    pieces: &[ReshardPiece],
    places: &[Place],
) -> Result<Vec<FileRecord>, IndexError> {
    let file = std::fs::File::create_new(path).at(path)?;
    let mut out = std::io::BufWriter::with_capacity(1 << 20, file);
    let mut digest = Sha256::new();
    let mut buffer = vec![0u8; 1 << 20];
    let mut written = 0u64;
    let mut active_s3_shard: Option<usize> = None;
    let mut s3_sources: FastMap<(usize, usize), Arc<dyn ReadAt>> = FastMap::default();
    let mut local_sources: FastMap<PathBuf, Arc<dyn ReadAt>> = FastMap::default();
    for (piece, place) in pieces.iter().zip(places) {
        let pad_len = (place.offset - written) as usize;
        if pad_len > 0 {
            let padding = vec![0u8; pad_len];
            digest.update(&padding);
            out.write_all(&padding).at(path)?;
        }
        let source: Arc<dyn ReadAt> = match &piece.origin {
            PieceOrigin::Local(src_path) => {
                if let Some(opened) = local_sources.get(src_path) {
                    Arc::clone(opened)
                } else {
                    let opened: Arc<dyn ReadAt> = Arc::new(LocalFile::open(src_path)?);
                    local_sources.insert(src_path.clone(), Arc::clone(&opened));
                    opened
                }
            }
            PieceOrigin::S3 { shard, file_idx } => {
                if active_s3_shard != Some(*shard) {
                    s3_sources.clear();
                    active_s3_shard = Some(*shard);
                }
                if let Some(opened) = s3_sources.get(&(*shard, *file_idx)) {
                    Arc::clone(opened)
                } else {
                    let input = &shards[*shard];
                    let InputOrigin::S3 { location, .. } = &input.origin else {
                        return Err(IndexError::Input("expected S3 shard for S3 piece".into()));
                    };
                    let rec = &input.manifest.sequence_files[*file_idx];
                    let raw = location.open(&rec.path, rec.bytes)?;
                    let opened: Arc<dyn ReadAt> = Arc::new(SequentialReader::new(raw));
                    s3_sources.insert((*shard, *file_idx), Arc::clone(&opened));
                    opened
                }
            }
        };
        let mut left = piece.bytes;
        let mut at = piece.offset;
        while left > 0 {
            let length = left.min(buffer.len() as u64) as usize;
            source.read_exact_at(at, &mut buffer[..length])?;
            digest.update(&buffer[..length]);
            out.write_all(&buffer[..length]).at(path)?;
            at += length as u64;
            left -= length as u64;
        }
        written = place.offset + piece.bytes;
    }
    let file = out
        .into_inner()
        .map_err(|error| error.into_error())
        .at(path)?;
    file.sync_all().at(path)?;
    Ok(vec![FileRecord {
        path: name.to_string(),
        bytes: written,
        sha256: hex::encode(digest.finalize()),
    }])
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
    sequence_base: Option<&str>,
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
    let mut any_s3_piece = false;
    for &EntrySource { shard, entry } in part {
        let input = &shards[shard];
        let mut record = input.manifest.entries[entry as usize].clone();
        if let Some(sequence) = &mut record.sequence {
            let file_idx = sequence.file;
            let file = &input.manifest.sequence_files[file_idx];
            match &input.origin {
                InputOrigin::Local(input_path) => {
                    let source = normalized(&input_path.with_file_name("").join(&file.path));
                    let path = relative_path(target, &source)?;
                    pieces.push(ReshardPiece {
                        origin: PieceOrigin::Local(source),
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
                InputOrigin::S3 { url, .. } => {
                    any_s3_piece = true;
                    pieces.push(ReshardPiece {
                        origin: PieceOrigin::S3 { shard, file_idx },
                        offset: sequence.offset,
                        bytes: sequence.bytes,
                    });
                    if !options.copy_sequences {
                        let base = sequence_base.ok_or_else(|| {
                            IndexError::Input(
                                "s3:// inputs without --copy-sequences require --sequence-base \
                                 <s3://bucket/prefix> (or pass --copy-sequences)"
                                    .into(),
                            )
                        })?;
                        let (bucket, key) = resolve_s3_sequence_url(url, &file.path)?;
                        let path = relative_s3_url(base, &bucket, &key)?;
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
                }
            }
        }
        entries.push(record);
    }
    if options.copy_sequences && !pieces.is_empty() {
        let sizes: Vec<u64> = pieces.iter().map(|piece| piece.bytes).collect();
        let places = place_entries(&sizes, 1)?.0;
        let names = sequence_file_names(name, 1);
        let paths = [directory.join(&names[0])];
        files = if any_s3_piece {
            write_sequence_file_from_sources(&paths[0], &names[0], shards, &pieces, &places)?
        } else {
            let local_pieces: Vec<Piece> = pieces
                .into_iter()
                .map(|piece| match piece.origin {
                    PieceOrigin::Local(path) => Piece {
                        path,
                        offset: piece.offset,
                        bytes: piece.bytes,
                    },
                    PieceOrigin::S3 { .. } => unreachable!(),
                })
                .collect();
            write_sequence_files(&paths, &names, &local_pieces, &places, false)?
        };
        let sequences = entries
            .iter_mut()
            .filter_map(|entry| entry.sequence.as_mut());
        for (sequence, place) in sequences.zip(&places) {
            (sequence.file, sequence.offset) = (0, place.offset);
        }
    }
    let active = build_active_inputs(shards, part);
    let entry_count = entries.len() as u64;
    let (colors, main_seeds, overflow_seeds) = count_and_rank(&active, entry_count as u32)?;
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
        u32::from(bucket_bits),
        main_seeds,
        &colors,
        locators,
        writer,
    )?;
    let mut overflow_filter = OverflowFilter::new(overflow_seeds);
    let mut written_overflow = 0u64;
    if overflow_bucket_bits > 0 {
        let (count, filter, returned_writer) = stream_merge_overflow(
            &active,
            u32::from(overflow_bucket_bits),
            &colors,
            locators,
            writer,
            overflow_seeds,
        )?;
        written_overflow = count;
        overflow_filter = filter;
        writer = returned_writer;
    }
    let written = writer.finish(&overflow_filter, colors.sets())?;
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
        color_sets: entry_count + colors.len() as u64,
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
                is_s3: input.is_s3(),
                new_entries,
                keep_all,
                entry_offset: first_new,
            });
        }
    }
    active
}

/// Target seeds per streaming merge slice (~32k seeds) so small shards read each 64 KiB page once
/// instead of thousands of times while huge multi-billion-seed shards stay bounded up to
/// `2^max_bits` slices.
const SEEDS_PER_SLICE: u64 = 32_768;

fn choose_slice_bits(estimated_seeds: u64, max_bits: u32) -> u32 {
    if max_bits == 0 || estimated_seeds < SEEDS_PER_SLICE {
        return 0;
    }
    (estimated_seeds / SEEDS_PER_SLICE)
        .next_power_of_two()
        .trailing_zeros()
        .min(max_bits)
}

/// Pass 1: sketch-only parallel k-way merge across key-range slices to count exact main and
/// overflow distinct seeds and frequency-rank shared multi-entry color sets.
fn count_and_rank(
    active: &[ActiveInput<'_>],
    base_id: u32,
) -> Result<(ColorTable, u64, u64), IndexError> {
    let counter = ColorCounter::new();
    let main_seeds = AtomicU64::new(0);
    let overflow_seeds = AtomicU64::new(0);
    let max_main_bits = active
        .iter()
        .map(|input| input.seeds.bucket_bits())
        .max()
        .unwrap_or(0)
        .min(12);
    let est_main: u64 = active
        .iter()
        .map(|input| input.seeds.main_seed_count())
        .sum();
    let main_bits = choose_slice_bits(est_main, max_main_bits);
    count_tier(active, false, main_bits, &main_seeds, &counter)?;
    let max_ov_bits = active
        .iter()
        .map(|input| input.seeds.overflow_bucket_bits())
        .max()
        .unwrap_or(0);
    if max_ov_bits > 0 {
        let est_ov: u64 = active
            .iter()
            .map(|input| input.seeds.overflow_seed_count())
            .sum();
        let ov_bits = choose_slice_bits(est_ov, max_ov_bits.min(10));
        count_tier(active, true, ov_bits, &overflow_seeds, &counter)?;
    }
    Ok((
        counter.finish(base_id)?,
        main_seeds.load(Ordering::Relaxed),
        overflow_seeds.load(Ordering::Relaxed),
    ))
}

fn slice_round_size(active: &[ActiveInput<'_>]) -> usize {
    if active.iter().any(|input| input.is_s3) {
        rayon::current_num_threads().clamp(4, 16)
    } else {
        WRITE_ROUND
    }
}

fn count_tier(
    active: &[ActiveInput<'_>],
    overflow: bool,
    slice_bits: u32,
    seed_counter: &AtomicU64,
    counter: &ColorCounter,
) -> Result<(), IndexError> {
    let slices = 1usize << slice_bits;
    let shift = TIER_KEY_BITS - slice_bits;
    let round_size = slice_round_size(active);
    for round_start in (0..slices).step_by(round_size) {
        let round_end = (round_start + round_size).min(slices);
        (round_start..round_end)
            .into_par_iter()
            .try_for_each(|slice| {
                let key_start = (slice as u64) << shift;
                let key_end = ((slice as u64) + 1) << shift;
                // Inputs of a slice are read at once: on S3 each read waits for its own request.
                let inputs: Vec<InputSlice> = active
                    .par_iter()
                    .map(|input| read_input_slice(input, overflow, key_start..key_end, false))
                    .collect::<Result<Vec<_>, _>>()?;
                let mut local = LocalColorCounter::default();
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
                        local.add(&encoded, 1);
                    }
                    Ok(())
                })?;
                seed_counter.fetch_add(seeds, Ordering::Relaxed);
                counter.merge_local(local);
                Ok::<(), IndexError>(())
            })?;
    }
    Ok(())
}

/// Pass 2 (main tier): parallel streaming k-way merge directly into `SeedWriter`.
fn stream_merge_tier(
    active: &[ActiveInput<'_>],
    out_bucket_bits: u32,
    main_seeds: u64,
    colors: &ColorTable,
    locators: bool,
    mut writer: SeedWriter,
) -> Result<(u64, SeedWriter), IndexError> {
    let slice_bits = choose_slice_bits(main_seeds, out_bucket_bits.min(12));
    let slices: Vec<usize> = (0..1usize << slice_bits).collect();
    let round_size = slice_round_size(active);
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
        for round in slices.chunks(round_size) {
            let round = round
                .par_iter()
                .map(|&slice| {
                    encode_merged_slice(
                        active,
                        false,
                        slice,
                        slice_bits,
                        out_bucket_bits,
                        colors,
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
    colors: &ColorTable,
    locators: bool,
    mut writer: SeedWriter,
    overflow_seeds: u64,
) -> Result<(u64, OverflowFilter, SeedWriter), IndexError> {
    let slice_bits = choose_slice_bits(overflow_seeds, out_bucket_bits.min(10));
    let slices: Vec<usize> = (0..1usize << slice_bits).collect();
    let round_size = slice_round_size(active);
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
        for round in slices.chunks(round_size) {
            let round = round
                .par_iter()
                .map(|&slice| {
                    encode_merged_slice(
                        active,
                        true,
                        slice,
                        slice_bits,
                        out_bucket_bits,
                        colors,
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
    colors: &ColorTable,
    locators: bool,
    record_keys: bool,
) -> Result<Vec<EncodedBucket>, IndexError> {
    let shift = TIER_KEY_BITS - slice_bits;
    let key_start = (slice as u64) << shift;
    let key_end = ((slice as u64) + 1) << shift;
    let inputs: Vec<InputSlice> = active
        .par_iter()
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
            colors
                .lookup(&set_bytes)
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

/// Splits `s3://bucket[/prefix]` into `(bucket, prefix)`.
fn split_s3_url(url: &str) -> Result<(&str, &str), IndexError> {
    let rest = url.strip_prefix("s3://").ok_or_else(|| {
        IndexError::Input(format!("{url:?} is not an S3 URL like s3://bucket/prefix"))
    })?;
    let (bucket, prefix) = rest.split_once('/').unwrap_or((rest, ""));
    if bucket.is_empty() {
        return Err(IndexError::Input(format!(
            "{url:?} is missing an S3 bucket name"
        )));
    }
    Ok((bucket, prefix))
}

/// Resolves `.` and `..` in an S3 key prefix, rejecting paths that escape above the bucket root.
fn normalize_s3_segments(path: &str) -> Result<Vec<&str>, IndexError> {
    let mut parts = Vec::new();
    for segment in path.split('/') {
        match segment {
            "" | "." => {}
            ".." => {
                if parts.pop().is_none() {
                    return Err(IndexError::Input(format!(
                        "S3 path {path:?} escapes above the bucket root"
                    )));
                }
            }
            seg => parts.push(seg),
        }
    }
    Ok(parts)
}

/// Resolves a sequence file path `relative` (from the manifest of `shard_s3_url`) into its
/// `(bucket, normalized_key)` pair on S3.
fn resolve_s3_sequence_url(
    shard_s3_url: &str,
    relative: &str,
) -> Result<(String, String), IndexError> {
    let (bucket, shard_key) = split_s3_url(shard_s3_url)?;
    let mut parts = normalize_s3_segments(shard_key)?;
    parts.pop();
    for segment in relative.split('/') {
        match segment {
            "" | "." => {}
            ".." => {
                if parts.pop().is_none() {
                    return Err(IndexError::Input(format!(
                        "sequence path {relative:?} escapes S3 bucket {bucket:?}"
                    )));
                }
            }
            seg => parts.push(seg),
        }
    }
    if parts.is_empty() {
        return Err(IndexError::Input(format!(
            "sequence path {relative:?} resolves to an empty S3 key"
        )));
    }
    Ok((bucket.to_string(), parts.join("/")))
}

/// Computes the relative S3 path from directory prefix `base_prefix` to object key `target_key`
/// within the same bucket.
fn relative_s3_path(base_prefix: &str, target_key: &str) -> Result<String, IndexError> {
    let from = normalize_s3_segments(base_prefix)?;
    let to = normalize_s3_segments(target_key)?;
    if to.is_empty() {
        return Err(IndexError::Input(format!(
            "target S3 key {target_key:?} must not be empty"
        )));
    }
    let to_dir = &to[..to.len() - 1];
    let common = from.iter().zip(to_dir).take_while(|(a, b)| a == b).count();
    let mut parts = vec![".."; from.len() - common];
    parts.extend_from_slice(&to[common..]);
    Ok(parts.join("/"))
}

/// Computes the relative S3 path from `sequence_base` (`s3://bucket/prefix`) to
/// `(target_bucket, target_key)`, failing cleanly when buckets differ.
fn relative_s3_url(
    sequence_base: &str,
    target_bucket: &str,
    target_key: &str,
) -> Result<String, IndexError> {
    let (base_bucket, base_prefix) = split_s3_url(sequence_base)?;
    if base_bucket != target_bucket {
        return Err(IndexError::Input(format!(
            "--sequence-base bucket {base_bucket:?} does not match input S3 bucket \
             {target_bucket:?}; use --copy-sequences to copy across buckets"
        )));
    }
    relative_s3_path(base_prefix, target_key)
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
    let stage = tempfile::Builder::new()
        .prefix(".jam-reshard-")
        .tempdir_in(parent)
        .at(parent)?;
    let staged = stage.path().join("out");
    std::fs::create_dir(&staged).at(&staged)?;
    let built = build(&staged)?;
    std::fs::rename(&staged, output).at(output)?;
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
    use crate::index::{BuildOptions, Shard, ShardOptions, build_shard};
    use crate::storage::{S3Config, S3Limits};
    use crate::test_support::{
        build_options, random_bases, random_bytes, rng, runtime, serve_seen, write_entries,
    };
    use rand::RngExt;
    use std::sync::atomic::{AtomicBool, AtomicUsize};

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

    struct CountingSource {
        data: Vec<u8>,
        reads: AtomicUsize,
        fail_next: AtomicBool,
    }

    impl CountingSource {
        fn new(data: Vec<u8>) -> Arc<Self> {
            Arc::new(Self {
                data,
                reads: AtomicUsize::new(0),
                fail_next: AtomicBool::new(false),
            })
        }
    }

    impl ReadAt for CountingSource {
        fn read_exact_at(&self, offset: u64, buffer: &mut [u8]) -> io::Result<()> {
            self.reads.fetch_add(1, Ordering::SeqCst);
            if self.fail_next.swap(false, Ordering::SeqCst) {
                return Err(io::Error::other("injected transient read failure"));
            }
            let end = checked_end(offset, buffer.len(), self.data.len() as u64)?;
            buffer.copy_from_slice(&self.data[offset as usize..end as usize]);
            Ok(())
        }

        fn size(&self) -> u64 {
            self.data.len() as u64
        }

        fn read_cost(&self) -> ReadCost {
            ReadCost::Request
        }
    }

    #[test]
    fn sequential_reader_correctness_and_coalescing() {
        let mut random = rng(0x5ec0_1234);
        let data = random_bytes(&mut random, 10_000);
        let backing = CountingSource::new(data.clone());
        let reader = Arc::new(SequentialReader::with_windows(
            Arc::clone(&backing) as Arc<dyn ReadAt>,
            512,
            4,
        ));
        assert_eq!(reader.size(), data.len() as u64);
        assert_eq!(reader.read_cost(), ReadCost::Request);

        // 1. Sequential small reads coalesce into ~512-byte fetches.
        let mut buf = [0u8; 64];
        for at in (0..4_096).step_by(64) {
            reader.read_exact_at(at as u64, &mut buf).unwrap();
            assert_eq!(buf, data[at..at + 64]);
        }
        let seq_reads = backing.reads.load(Ordering::SeqCst);
        assert_eq!(seq_reads, 8, "64x 64B reads should coalesce into 8x 512B");

        // 2. Straddling reads (both smaller and larger than window_bytes).
        let mut straddle_small = vec![0u8; 200];
        reader.read_exact_at(450, &mut straddle_small).unwrap();
        assert_eq!(straddle_small, data[450..650]);

        let mut straddle_large = vec![0u8; 1_400];
        reader.read_exact_at(1_000, &mut straddle_large).unwrap();
        assert_eq!(straddle_large, data[1_000..2_400]);

        // 3. Backward read and 4-section interleaved reads stay cached across sections.
        let mut back = vec![0u8; 128];
        reader.read_exact_at(12, &mut back).unwrap();
        assert_eq!(back, data[12..140]);

        let before_interleaved = backing.reads.load(Ordering::SeqCst);
        let sections = [0usize, 2_500, 5_000, 7_500];
        let mut small = [0u8; 64];
        // Advance each of 4 sections across >2 full 512-byte windows (24 * 64 = 1,536 B/section):
        // reusing each exhausted window in place prevents cross-section eviction.
        for step in 0..24 {
            for &base in &sections {
                let off = base + step * 64;
                reader.read_exact_at(off as u64, &mut small).unwrap();
                assert_eq!(small, data[off..off + 64]);
            }
        }
        let interleaved_reads = backing.reads.load(Ordering::SeqCst) - before_interleaved;
        assert_eq!(
            interleaved_reads, 12,
            "4 sections x 3 windows (1536 B / 512 B) should take 12 reads with zero evictions, took {interleaved_reads}"
        );

        // 4. EOF, zero-length, and out-of-bounds reads.
        let mut tail = vec![0u8; 100];
        reader.read_exact_at(9_900, &mut tail).unwrap();
        assert_eq!(tail, data[9_900..10_000]);
        reader.read_exact_at(10_000, &mut []).unwrap();
        assert_eq!(
            reader.read_exact_at(9_901, &mut tail).unwrap_err().kind(),
            io::ErrorKind::UnexpectedEof
        );
        assert_eq!(
            reader.read_exact_at(10_001, &mut []).unwrap_err().kind(),
            io::ErrorKind::UnexpectedEof
        );
        assert_eq!(
            reader
                .read_exact_at(u64::MAX, &mut [0; 1])
                .unwrap_err()
                .kind(),
            io::ErrorKind::UnexpectedEof
        );

        // 5. Failed underlying read must not poison the cache with zeroed data.
        backing.fail_next.store(true, Ordering::SeqCst);
        let mut retry_buf = [0u8; 50];
        assert!(reader.read_exact_at(4_500, &mut retry_buf).is_err());
        reader.read_exact_at(4_500, &mut retry_buf).unwrap();
        assert_eq!(retry_buf, data[4_500..4_550]);

        // 6. Tiny source smaller than window_bytes.
        let tiny_data = b"hello world".to_vec();
        let tiny = SequentialReader::with_windows(
            CountingSource::new(tiny_data.clone()) as Arc<dyn ReadAt>,
            4096,
            2,
        );
        let mut tiny_out = vec![0u8; tiny_data.len()];
        tiny.read_exact_at(0, &mut tiny_out).unwrap();
        assert_eq!(tiny_out, tiny_data);

        // 7. Parallel reads across 8 threads (sequential, straddling, and random).
        std::thread::scope(|scope| {
            for tid in 0..8usize {
                let reader = Arc::clone(&reader);
                let data = &data;
                scope.spawn(move || {
                    let mut thread_rng = rng(0x7000 + tid as u64);
                    for _ in 0..120 {
                        let len = thread_rng.random_range(1..900usize);
                        let off = thread_rng.random_range(0..=data.len() - len);
                        let mut out = vec![0u8; len];
                        reader.read_exact_at(off as u64, &mut out).unwrap();
                        assert_eq!(out, data[off..off + len]);
                    }
                });
            }
        });
    }

    /// A source whose reads end only once two of them run at the same time (or after a minute).
    struct Rendezvous {
        data: Vec<u8>,
        running: std::sync::Mutex<usize>,
        met: std::sync::Condvar,
        both: AtomicBool,
    }

    impl ReadAt for Rendezvous {
        fn read_exact_at(&self, offset: u64, buffer: &mut [u8]) -> io::Result<()> {
            let mut running = self.running.lock().unwrap();
            *running += 1;
            if *running >= 2 {
                self.both.store(true, Ordering::SeqCst);
            }
            self.met.notify_all();
            let wait = std::time::Duration::from_secs(60);
            let alone = |_: &mut usize| !self.both.load(Ordering::SeqCst);
            let (mut running, _) = self.met.wait_timeout_while(running, wait, alone).unwrap();
            *running -= 1;
            let start = offset as usize;
            buffer.copy_from_slice(&self.data[start..start + buffer.len()]);
            Ok(())
        }

        fn size(&self) -> u64 {
            self.data.len() as u64
        }
    }

    #[test]
    fn fetches_run_unlocked() {
        // Two misses on one input fetch at the same time: the window table is not locked while a
        // fetch waits for the source.
        let data: Vec<u8> = (0..1 << 16).map(|i| (i % 251) as u8).collect();
        let source = Arc::new(Rendezvous {
            data: data.clone(),
            running: std::sync::Mutex::new(0),
            met: std::sync::Condvar::new(),
            both: AtomicBool::new(false),
        });
        let reader =
            SequentialReader::with_windows(Arc::clone(&source) as Arc<dyn ReadAt>, 1024, 4);
        std::thread::scope(|scope| {
            for at in [0usize, 32_768] {
                let (reader, data) = (&reader, &data);
                scope.spawn(move || {
                    let mut buf = [0u8; 100];
                    reader.read_exact_at(at as u64, &mut buf).unwrap();
                    assert_eq!(buf, data[at..at + 100]);
                });
            }
        });
        assert!(source.both.load(Ordering::SeqCst));
    }

    #[test]
    fn concurrent_slices_cached() {
        // 16 slices x 4 sections read in turns, as one parallel S3 round does: each stream must keep
        // its 1 MiB window, so every stream is fetched once. A gap keeps streams from meeting.
        let streams = 4 * 16;
        let stride = SEQUENTIAL_WINDOW_BYTES + 4096;
        let data: Vec<u8> = (0..streams * stride).map(|i| (i % 251) as u8).collect();
        let backing = CountingSource::new(data.clone());
        let reader = SequentialReader::new(Arc::clone(&backing) as Arc<dyn ReadAt>);
        let mut buf = [0u8; 512];
        for step in 0..16 {
            for stream in 0..streams {
                let off = stream * stride + step * 60_000;
                reader.read_exact_at(off as u64, &mut buf).unwrap();
                assert_eq!(buf, data[off..off + buf.len()]);
            }
        }
        assert_eq!(backing.reads.load(Ordering::SeqCst), streams);
    }

    #[test]
    fn relative_s3_path_and_url_cases() {
        // Sibling directory layout matching spire-300k resharding.
        assert_eq!(
            relative_s3_path(
                "indexes/spire-300k/shards/s00",
                "indexes/spire-300k/batches/b0000/b0000.jamseq"
            )
            .unwrap(),
            "../../batches/b0000/b0000.jamseq"
        );
        // Trailing slash on base behaves identically.
        assert_eq!(
            relative_s3_path(
                "indexes/spire-300k/shards/s00/",
                "indexes/spire-300k/batches/b0000/b0000.jamseq"
            )
            .unwrap(),
            "../../batches/b0000/b0000.jamseq"
        );
        // Same directory.
        assert_eq!(
            relative_s3_path("indexes/s00", "indexes/s00/b0000.jamseq").unwrap(),
            "b0000.jamseq"
        );
        // Nested target under base.
        assert_eq!(
            relative_s3_path("indexes", "indexes/batches/b0000/b0000.jamseq").unwrap(),
            "batches/b0000/b0000.jamseq"
        );
        // Shared string prefix that is NOT a shared path component.
        assert_eq!(
            relative_s3_path("indexes/shard-1", "indexes/shard-10/b0000.jamseq").unwrap(),
            "../shard-10/b0000.jamseq"
        );
        // Bucket root as base, and object directly at bucket root.
        assert_eq!(
            relative_s3_path("", "batches/b0000.jamseq").unwrap(),
            "batches/b0000.jamseq"
        );
        assert_eq!(
            relative_s3_path("shards/s00", "b0000.jamseq").unwrap(),
            "../../b0000.jamseq"
        );
        // Resolving a relative manifest path containing `..` from an earlier reshard.
        let (bucket, key) = resolve_s3_sequence_url(
            "s3://pt-indexes/indexes/stage1/shard-0000.jam",
            "../batches/b0000/b0000.jamseq",
        )
        .unwrap();
        assert_eq!(bucket, "pt-indexes");
        assert_eq!(key, "indexes/batches/b0000/b0000.jamseq");
        assert_eq!(
            relative_s3_url("s3://pt-indexes/indexes/shards/s00", &bucket, &key).unwrap(),
            "../../batches/b0000/b0000.jamseq"
        );
        // Cross-bucket error and malformed URLs.
        assert!(relative_s3_url("s3://other-bucket/indexes/shards/s00", &bucket, &key).is_err());
        assert!(relative_s3_url("/local/path", &bucket, &key).is_err());
        assert!(relative_s3_url("s3:///no-bucket", &bucket, &key).is_err());
        assert!(resolve_s3_sequence_url("s3://pt-indexes/shard.jam", "../escape.jamseq").is_err());
    }

    fn sample_entries(count: usize) -> Vec<Vec<Vec<u8>>> {
        let mut random = rng(0x53_2e54);
        let shared = random_bases(&mut random, 16_000);
        (0..count)
            .map(|entry| {
                (0..1 + entry % 2)
                    .map(|contig| {
                        let mut seq = random_bases(&mut random, 2_500 + 1_500 * contig);
                        let from = random.random_range(0..12_000);
                        seq.extend_from_slice(&shared[from..from + 3_000]);
                        seq.extend(std::iter::repeat_n(b'A', 200));
                        seq[80..110].fill(b'N');
                        seq
                    })
                    .collect()
            })
            .collect()
    }

    #[test]
    fn color_sets_read_once() {
        // Pinned color sets answer every lookup from memory: no read reaches the source after
        // the one that pins them.
        let directory = tempfile::tempdir().unwrap();
        let inputs = write_entries(directory.path(), &sample_entries(6));
        let path = directory.path().join("b0000.jam");
        build_shard(&inputs, &path, &build_options(directory.path(), 2)).unwrap();
        let backing = CountingSource::new(std::fs::read(&path).unwrap());
        let reader: Arc<dyn ReadAt> = Arc::new(SequentialReader::with_windows(
            Arc::clone(&backing) as Arc<dyn ReadAt>,
            64,
            1,
        ));
        let seeds = SeedFile::open(Arc::clone(&reader)).unwrap();
        assert!(
            seeds
                .color_set_bytes()
                .is_some_and(|range| range.end - range.start > 64)
        );
        let seeds = pin_color_sets(seeds, reader).unwrap();
        let first = Location::File(path).head().unwrap().manifest.entries.len() as u32;
        let last = (first..).find(|&id| seeds.read_color_sets([ColorSetId(id)]).is_err());
        let multi: Vec<ColorSetId> = (first..last.unwrap()).map(ColorSetId).collect();
        assert!(multi.len() > 1, "the fixture needs multi-entry color sets");
        let before = backing.reads.load(Ordering::SeqCst);
        let sets = seeds.read_color_sets(multi.iter().rev().copied()).unwrap();
        assert!(
            multi
                .iter()
                .all(|&id| sets.entries(id).is_some_and(|e| e.len() > 1))
        );
        assert_eq!(backing.reads.load(Ordering::SeqCst), before);
    }

    #[test]
    fn reshard_parity_sequential_reader_and_s3_streaming() {
        let directory = tempfile::tempdir().unwrap();
        let entries = sample_entries(6);
        let inputs = write_entries(directory.path(), &entries);
        let store = directory.path().join("store");
        let b0_dir = store.join("indexes/batches/b0000");
        let b1_dir = store.join("indexes/batches/b0001");
        std::fs::create_dir_all(&b0_dir).unwrap();
        std::fs::create_dir_all(&b1_dir).unwrap();

        let base_opts = build_options(directory.path(), 2);
        let part0 = b0_dir.join("b0000.jam");
        let part1 = b1_dir.join("b0001.jam");
        build_shard(
            &inputs[0..3],
            &part0,
            &BuildOptions {
                bucket_bits: Some(8),
                ..base_opts.clone()
            },
        )
        .unwrap();
        build_shard(
            &inputs[3..6],
            &part1,
            &BuildOptions {
                bucket_bits: Some(11),
                ..base_opts
            },
        )
        .unwrap();

        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(2)
            .build()
            .unwrap();
        let reshard_opts = |copy_sequences| ReshardOptions {
            split: Split::Shards(2),
            copy_sequences,
            threads: 2,
            temporary_directory: directory.path().to_path_buf(),
        };

        // 1. Direct LocalFile vs SequentialReader-wrapped InputShards (small 2 KiB windows):
        // output .jam and .jamseq files must be 100% byte-identical.
        let local_out = directory.path().join("local-copy");
        let local_index = reshard(
            &[part0.clone(), part1.clone()],
            &local_out,
            &reshard_opts(true),
        )
        .unwrap();

        let seq_shards: Vec<InputShard> = [&part0, &part1]
            .into_iter()
            .map(|path| {
                let head = Location::File(path.clone()).head().unwrap();
                let raw: Arc<dyn ReadAt> = Arc::new(LocalFile::open(path).unwrap());
                let wrapped: Arc<dyn ReadAt> =
                    Arc::new(SequentialReader::with_windows(raw, 2048, 4));
                let seeds = SeedFile::open(wrapped).unwrap();
                InputShard {
                    origin: InputOrigin::Local(std::fs::canonicalize(path).unwrap()),
                    manifest: head.manifest,
                    seeds,
                }
            })
            .collect();
        let seq_out = directory.path().join("seq-copy");
        let seq_index =
            reshard_opened_shards(&seq_shards, &seq_out, &reshard_opts(true), None, &pool).unwrap();
        assert_eq!(seq_index, local_index);
        for record in &local_index.shards {
            let local_jam = std::fs::read(local_out.join(&record.file)).unwrap();
            let seq_jam = std::fs::read(seq_out.join(&record.file)).unwrap();
            assert_eq!(seq_jam, local_jam, "{}", record.file);
            let jamseq = record.file.replace(".jam", ".jamseq");
            assert_eq!(
                std::fs::read(seq_out.join(&jamseq)).unwrap(),
                std::fs::read(local_out.join(&jamseq)).unwrap(),
                "{jamseq}"
            );
        }

        // 2. End-to-end S3 streaming reshard against mock HTTP S3 server (refuses HEAD with 403).
        let (server, seen) = serve_seen(&store);
        let s3 = S3Config::new(
            "local",
            Some(&server.address),
            true,
            S3Limits::default(),
            runtime(),
        )
        .unwrap()
        .unsigned();
        let s3_inputs = [
            Location::s3("s3://bucket/indexes/batches/b0000/b0000.jam", &s3).unwrap(),
            Location::s3("s3://bucket/indexes/batches/b0001/b0001.jam", &s3).unwrap(),
        ];

        // 2a. S3 inputs without --sequence-base and with --copy-sequences OFF must fail cleanly.
        let err = reshard_opts(false)
            .reshard_locations(&s3_inputs, &directory.path().join("s3-missing-base"), None)
            .unwrap_err()
            .to_string();
        assert!(
            err.contains("--sequence-base") && err.contains("--copy-sequences"),
            "{err}"
        );

        // 2b. S3 inputs with --copy-sequences ON produce 100% byte-identical output to local.
        let s3_copy_out = directory.path().join("s3-copy");
        let s3_copy_index = reshard_opts(true)
            .reshard_locations(&s3_inputs, &s3_copy_out, None)
            .unwrap();
        assert_eq!(s3_copy_index, local_index);
        for record in &local_index.shards {
            let local_jam = std::fs::read(local_out.join(&record.file)).unwrap();
            let s3_jam = std::fs::read(s3_copy_out.join(&record.file)).unwrap();
            assert_eq!(s3_jam, local_jam, "S3 copy {}", record.file);
            let jamseq = record.file.replace(".jam", ".jamseq");
            assert_eq!(
                std::fs::read(s3_copy_out.join(&jamseq)).unwrap(),
                std::fs::read(local_out.join(&jamseq)).unwrap(),
                "S3 copy {jamseq}"
            );
        }

        // 2c. S3 inputs with --copy-sequences OFF and --sequence-base write exact relative S3
        // paths and verify cleanly when placed at that S3 prefix.
        let s3_ref_out = directory.path().join("s3-ref");
        let s3_ref_index = reshard_opts(false)
            .reshard_locations(
                &s3_inputs,
                &s3_ref_out,
                Some("s3://bucket/indexes/shards/s00"),
            )
            .unwrap();
        assert_eq!(s3_ref_index.shards.len(), 2);
        let published = store.join("indexes/shards/s00");
        std::fs::create_dir_all(&published).unwrap();
        std::fs::copy(s3_ref_out.join(INDEX_FILE), published.join(INDEX_FILE)).unwrap();
        for record in &s3_ref_index.shards {
            std::fs::copy(s3_ref_out.join(&record.file), published.join(&record.file)).unwrap();
            let loc = Location::s3(
                &format!("s3://bucket/indexes/shards/s00/{}", record.file),
                &s3,
            )
            .unwrap();
            let shard = Shard::open_with(&loc, &ShardOptions::default()).unwrap();
            for seq_file in &shard.manifest().sequence_files {
                assert!(
                    seq_file.path == "../../batches/b0000/b0000.jamseq"
                        || seq_file.path == "../../batches/b0001/b0001.jamseq",
                    "unexpected relative S3 path: {}",
                    seq_file.path
                );
            }
            shard.verify().unwrap();
        }

        // 2d. S3 index directory input (with index.json) expands shards and reshards identically.
        let s3_dir_in = [Location::s3("s3://bucket/indexes/shards/s00/index.json", &s3).unwrap()];
        let s3_dir_out = directory.path().join("s3-from-dir");
        let s3_dir_index = reshard_opts(true)
            .reshard_locations(&s3_dir_in, &s3_dir_out, None)
            .unwrap();
        assert_eq!(s3_dir_index, local_index);
        for record in &local_index.shards {
            assert_eq!(
                std::fs::read(s3_dir_out.join(&record.file)).unwrap(),
                std::fs::read(local_out.join(&record.file)).unwrap()
            );
        }

        // Verify ZERO HEAD requests were issued across all S3 operations.
        let requests = seen.lock().unwrap();
        assert!(!requests.is_empty());
        assert!(
            requests.iter().all(|req| req.method == "GET"),
            "unexpected non-GET S3 requests: {requests:?}"
        );
    }

    #[test]
    fn sequential_reader_panic_unwind_does_not_serve_zeroes() {
        struct PanicOnceSource {
            data: Vec<u8>,
            panic_next: AtomicBool,
        }

        impl ReadAt for PanicOnceSource {
            fn read_exact_at(&self, offset: u64, buffer: &mut [u8]) -> io::Result<()> {
                if self.panic_next.swap(false, Ordering::SeqCst) {
                    panic!("injected panic mid-read");
                }
                let end = checked_end(offset, buffer.len(), self.data.len() as u64)?;
                buffer.copy_from_slice(&self.data[offset as usize..end as usize]);
                Ok(())
            }

            fn size(&self) -> u64 {
                self.data.len() as u64
            }
        }

        let data: Vec<u8> = (0..4_096u32).map(|i| ((i % 250) + 1) as u8).collect();
        let backing = Arc::new(PanicOnceSource {
            data: data.clone(),
            panic_next: AtomicBool::new(true),
        });
        let reader = SequentialReader::with_windows(backing, 512, 2);

        let panicked = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            let mut buf = [0u8; 64];
            let _ = reader.read_exact_at(1_024, &mut buf);
        }));
        assert!(panicked.is_err());

        // After poison recovery, the detached slot must not serve zeroed bytes; it must refetch.
        let mut after = [0u8; 64];
        reader.read_exact_at(1_024, &mut after).unwrap();
        assert_eq!(after, data[1_024..1_088]);
    }

    #[test]
    fn mixed_local_and_s3_without_copy_sequences_rejected() {
        let directory = tempfile::tempdir().unwrap();
        let entries = sample_entries(4);
        let inputs = write_entries(directory.path(), &entries);
        let store = directory.path().join("store");
        let s3_dir = store.join("batches/b0001");
        std::fs::create_dir_all(&s3_dir).unwrap();

        let base_opts = build_options(directory.path(), 2);
        let local_part = directory.path().join("local.jam");
        let s3_part = s3_dir.join("b0001.jam");
        build_shard(&inputs[0..2], &local_part, &base_opts).unwrap();
        build_shard(&inputs[2..4], &s3_part, &base_opts).unwrap();

        let (server, seen) = serve_seen(&store);
        let s3 = S3Config::new(
            "local",
            Some(&server.address),
            true,
            S3Limits::default(),
            runtime(),
        )
        .unwrap()
        .unsigned();
        let mixed = [
            Location::File(local_part.clone()),
            Location::s3("s3://bucket/batches/b0001/b0001.jam", &s3).unwrap(),
        ];
        let opts = |copy_sequences| ReshardOptions {
            split: Split::Shards(1),
            copy_sequences,
            threads: 2,
            temporary_directory: directory.path().to_path_buf(),
        };

        // Mixed local + S3 with sequence files and copy_sequences = false must be rejected even
        // when --sequence-base is provided.
        let err = opts(false)
            .reshard_locations(
                &mixed,
                &directory.path().join("mixed-rejected"),
                Some("s3://bucket/shards/s00"),
            )
            .unwrap_err()
            .to_string();
        assert!(err.contains("--copy-sequences"), "{err}");

        // Mixed local + S3 with copy_sequences = true succeeds and matches local-only byte for byte.
        let mixed_copy_out = directory.path().join("mixed-copy");
        let local_copy_out = directory.path().join("local-only-copy");
        opts(true)
            .reshard_locations(&mixed, &mixed_copy_out, None)
            .unwrap();
        reshard(&[local_part, s3_part], &local_copy_out, &opts(true)).unwrap();
        assert_eq!(
            std::fs::read(mixed_copy_out.join("shard-0000.jam")).unwrap(),
            std::fs::read(local_copy_out.join("shard-0000.jam")).unwrap()
        );
        assert_eq!(
            std::fs::read(mixed_copy_out.join("shard-0000.jamseq")).unwrap(),
            std::fs::read(local_copy_out.join("shard-0000.jamseq")).unwrap()
        );

        // Mixed local + S3 sketch-only shards (no sequence files) stay allowed without copying.
        let sketch_opts = BuildOptions {
            sketch_only: true,
            ..base_opts
        };
        let local_sk = directory.path().join("local_sk.jam");
        let s3_sk = s3_dir.join("s3_sk.jam");
        build_shard(&inputs[0..2], &local_sk, &sketch_opts).unwrap();
        build_shard(&inputs[2..4], &s3_sk, &sketch_opts).unwrap();
        let mixed_sk = [
            Location::File(local_sk),
            Location::s3("s3://bucket/batches/b0001/s3_sk.jam", &s3).unwrap(),
        ];
        let sk_out = directory.path().join("mixed-sketch");
        let sk_index = opts(false)
            .reshard_locations(&mixed_sk, &sk_out, None)
            .unwrap();
        assert_eq!(sk_index.entries(), 4);

        // Malformed "s3://" input must fail as invalid S3 URL rather than trimming to "s3:".
        assert!(s3_input_location("s3://", &s3).is_err());
        assert!(s3_input_location("s3:///", &s3).is_err());

        let requests = seen.lock().unwrap();
        assert!(requests.iter().all(|req| req.method == "GET"));
    }
}
