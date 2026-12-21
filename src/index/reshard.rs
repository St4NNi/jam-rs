//! Merge sorted seed buckets into shards balanced by seed locations. Sketches and
//! locators stream in key order to local files or S3 without temporary files.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::buckets::{
    NO_POSTING, decode_joined, encode_locator_bucket, encode_posting, encode_sketch_bucket,
};
use super::color_table::{ColorCounter, ColorTable, LocalColorCounter};
use super::index_file::{INDEX_FILE, INDEX_FORMAT_VERSION, IndexFile, ShardRecord};
use super::locator_sets::{COUNT_BUDGET, LONE_BUDGET, SetCounter, SetTable};
use super::manifest::{
    ClusterRecord, FORMAT_VERSION, FileRecord, Manifest, Parameters, check_names,
    choose_bucket_bits, sha256_hex,
};
use super::order::OrderPlan;
use super::seed_file::{
    ColorSetId, OverflowFilter, PinnedColors, PostingRoom, SeedFile, check_parameters,
};
use super::seed_writer::{SeedFileShape, StreamingSeedWriter};
use super::sequence_file::{
    INDEX_EXTENSION, Piece, Place, place_entries, regions, sequence_file_names,
    write_sequence_files,
};
use super::sources::Location;
use super::{AtPath, IndexError};
use crate::FastMap;
use crate::seeds::KeyWidths;
use crate::storage::{LocalFile, ReadAt, ReadCost, S3Config, checked_end, lock};
use integer_encoding::VarInt;
use rayon::prelude::*;
use sha2::{Digest, Sha256};
use std::cell::RefCell;
use std::cmp::Reverse;
use std::collections::binary_heap::PeekMut;
use std::collections::{BTreeMap, BinaryHeap};
use std::io::{self, Write};
use std::ops::{Range, RangeInclusive};
use std::path::{Component, Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, Condvar, Mutex};

/// Sliding-window depth for local inputs.
const LOCAL_SLICE_WINDOW: usize = 16;
/// Maximum queued in-flight slice bytes waiting for ordered consumption.
const SLICE_MEMORY_CAP: usize = 128 << 20;
/// Maximum merged seeds in a tier to record 2-bit origin masks (~64 MiB cap).
const MASK_MAX_SEEDS: u64 = 256 << 20;
/// Maximum RAM kept by one compact locator replay store before spilling excess slices to disk.
const REPLAY_RAM_CAP: usize = 128 << 20;
/// Fast zstd level for temporary locator replay chunks.
const REPLAY_ZSTD_LEVEL: i32 = -1;
/// Maximum output shards per single-input fan-out wave for local outputs.
const FANOUT_WAVE: usize = 8;
/// Maximum output shards per single-input fan-out wave for S3 multipart outputs.
const S3_FANOUT_WAVE: usize = 4;
/// Sentinel owner index meaning an input entry is outside the current fan-out wave.
const NO_OWNER: u16 = u16::MAX;

thread_local! {
    static REPLAY_COMP: RefCell<Option<zstd::bulk::Compressor<'static>>> = const {
        RefCell::new(None)
    };
    static REPLAY_DECOMP: RefCell<Option<zstd::bulk::Decompressor<'static>>> = const {
        RefCell::new(None)
    };
}
/// Maximum concurrent slice workers for S3 inputs (balances 24-core scaling with slice RAM).
const S3_MAX_WORKERS: usize = 24;
/// Maximum sliding-window depth for S3 inputs (`workers + 4` hides straggler bubbles).
const S3_MAX_WINDOW: usize = 28;
/// Fixed aligned chunk size for [`PrefetchReader`] (4 MiB). Aligning requests eliminates
/// overlapping duplicate fetches across concurrent slices (`1.00x` per-pass S3 reads).
const PREFETCH_CHUNK_BYTES: usize = 4 << 20;
/// Cached chunks per active S3 input bounded so all active inputs together stay within one
/// eighth of free RAM (at least 2 chunks per input, at most `cap`).
fn prefetch_chunks(active: usize, cap: usize) -> usize {
    let inputs = active.max(1);
    let Some(free) = crate::cli::memory::free_room() else {
        return cap;
    };
    let room = usize::try_from((free / 8) / PREFETCH_CHUNK_BYTES as u64).unwrap_or(usize::MAX);
    (room / inputs).clamp(2, cap)
}

/// Cached chunks per active S3 input in Passes 1 and 2A.
const PREFETCH_MAX_CHUNKS: usize = 6;
/// Cached chunks per active S3 input in Pass 2B once `ColorTable` and pinned colors are dropped
/// (2 active sections x <= 4 live chunks + 2 lookahead -> ~4.0 GiB across 84 inputs).
const LOCATOR_PREFETCH_CHUNKS: usize = 12;
/// Maximum background lookahead fetches across all active S3 inputs in one reshard process.
const PREFETCH_BG_LIMIT: usize = 16;
/// Maximum main-tier slice bits (`8,192` slices halve per-slice RAM for wide parallel windows).
const MAIN_SLICE_BITS: u32 = 13;
const OVERFLOW_SLICE_BITS: u32 = 10;
/// Shared LRU posting-block budget cap across all reshard input shards.
const INPUT_POSTING_CAP: u64 = 256 << 20;
const INPUT_POSTING_MIN: u64 = 16 << 20;
/// Maximum section-4 size (256 MiB) to pre-decode into `PinnedColors` for local inputs.
const LOCAL_PIN_COLORS_MAX_BYTES: u64 = 256 << 20;
/// The most bytes that pinned color sets of all inputs of one reshard take together while they
/// decode, stored offsets and sets with the decoded ones: a quarter of the free RAM up to this.
/// Inputs past it read their sets on demand.
const PIN_COLORS_BYTES: u64 = 16 << 30;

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

type ChunkOutcome = Result<Arc<Vec<u8>>, (io::ErrorKind, String)>;

/// Shared synchronization slot for one in-flight aligned chunk fetch (single-flight dedup).
struct PendingChunk {
    result: Mutex<Option<ChunkOutcome>>,
    ready: Condvar,
}

impl PendingChunk {
    fn new() -> Arc<Self> {
        Arc::new(Self {
            result: Mutex::new(None),
            ready: Condvar::new(),
        })
    }

    fn complete(&self, value: Result<Arc<Vec<u8>>, (io::ErrorKind, String)>) {
        let mut guard = lock(&self.result);
        *guard = Some(value);
        self.ready.notify_all();
    }

    fn wait(&self) -> io::Result<Arc<Vec<u8>>> {
        let mut guard = lock(&self.result);
        while guard.is_none() {
            guard = self
                .ready
                .wait(guard)
                .unwrap_or_else(std::sync::PoisonError::into_inner);
        }
        match guard.as_ref().expect("ready result") {
            Ok(data) => Ok(Arc::clone(data)),
            Err((kind, msg)) => Err(io::Error::new(*kind, msg.clone())),
        }
    }
}

enum ChunkState {
    Loading(Arc<PendingChunk>),
    Ready(Arc<Vec<u8>>),
}

struct ChunkSlot {
    chunk_idx: u64,
    state: ChunkState,
    last_used: u64,
}

struct GateState {
    active: usize,
    limit: usize,
    stopped: bool,
}

/// Bounds background prefetch concurrency across all inputs and drains live tasks before shutdown.
struct PrefetchGate {
    state: Mutex<GateState>,
    idle: Condvar,
}

struct PrefetchPermit(Arc<PrefetchGate>);

impl Drop for PrefetchPermit {
    fn drop(&mut self) {
        let mut state = lock(&self.0.state);
        state.active -= 1;
        if state.active == 0 {
            self.0.idle.notify_all();
        }
    }
}

/// RAII guard stopping and draining all background prefetch tasks before the S3 runtime drops.
struct GateGuard(Arc<PrefetchGate>);

impl Drop for GateGuard {
    fn drop(&mut self) {
        self.0.drain();
    }
}

impl PrefetchGate {
    fn new(limit: usize) -> Arc<Self> {
        Arc::new(Self {
            state: Mutex::new(GateState {
                active: 0,
                limit: limit.max(1),
                stopped: false,
            }),
            idle: Condvar::new(),
        })
    }

    fn try_enter(self: &Arc<Self>) -> Option<PrefetchPermit> {
        let mut state = lock(&self.state);
        if state.stopped || state.active >= state.limit {
            return None;
        }
        state.active += 1;
        Some(PrefetchPermit(Arc::clone(self)))
    }

    fn is_stopped(&self) -> bool {
        lock(&self.state).stopped
    }

    fn drain(&self) {
        let mut state = lock(&self.state);
        state.stopped = true;
        while state.active > 0 {
            state = self
                .idle
                .wait(state)
                .unwrap_or_else(std::sync::PoisonError::into_inner);
        }
    }
}

struct PrefetchState {
    slots: Vec<ChunkSlot>,
    max_chunks: usize,
    tick: u64,
}

/// Aligned single-flight chunked read-ahead `ReadAt` wrapper used for streaming S3 inputs during
/// resharding. Multiple threads reading nearby offsets inside one aligned chunk share a single
/// underlying GET (`1.00x` read amplification), and touching chunk `k` asynchronously prefetches
/// chunk `k + 1` within the same section on the tokio runtime.
struct PrefetchReader {
    inner: Arc<dyn ReadAt>,
    size: u64,
    chunk_bytes: usize,
    runtime: Option<tokio::runtime::Handle>,
    gate: Arc<PrefetchGate>,
    bounds: Mutex<Vec<Range<u64>>>,
    state: Mutex<PrefetchState>,
}

/// RAII cleanup guard ensuring an error, panic unwind, or dropped background task removes the
/// `Loading` entry and wakes all waiting threads instead of deadlocking or serving zeroed bytes.
struct FlightGuard {
    reader: Arc<PrefetchReader>,
    chunk_idx: u64,
    pending: Arc<PendingChunk>,
    finished: bool,
}

impl FlightGuard {
    fn new(reader: Arc<PrefetchReader>, chunk_idx: u64, pending: Arc<PendingChunk>) -> Self {
        Self {
            reader,
            chunk_idx,
            pending,
            finished: false,
        }
    }
}

impl Drop for FlightGuard {
    fn drop(&mut self) {
        if self.finished {
            return;
        }
        let mut state = lock(&self.reader.state);
        state.slots.retain(|slot| match &slot.state {
            ChunkState::Loading(p) => {
                !(slot.chunk_idx == self.chunk_idx && Arc::ptr_eq(p, &self.pending))
            }
            ChunkState::Ready(_) => true,
        });
        drop(state);
        self.pending
            .complete(Err((io::ErrorKind::Other, "chunk fetch aborted".into())));
    }
}

impl PrefetchReader {
    fn new(
        inner: Arc<dyn ReadAt>,
        runtime: Option<tokio::runtime::Handle>,
        gate: Arc<PrefetchGate>,
    ) -> Arc<Self> {
        Self::with_gate(
            inner,
            PREFETCH_CHUNK_BYTES,
            PREFETCH_MAX_CHUNKS,
            runtime,
            gate,
        )
    }

    #[cfg(test)]
    fn with_chunks(
        inner: Arc<dyn ReadAt>,
        chunk_bytes: usize,
        max_chunks: usize,
        runtime: Option<tokio::runtime::Handle>,
    ) -> Arc<Self> {
        Self::with_gate(
            inner,
            chunk_bytes,
            max_chunks,
            runtime,
            PrefetchGate::new(PREFETCH_BG_LIMIT),
        )
    }

    fn with_gate(
        inner: Arc<dyn ReadAt>,
        chunk_bytes: usize,
        max_chunks: usize,
        runtime: Option<tokio::runtime::Handle>,
        gate: Arc<PrefetchGate>,
    ) -> Arc<Self> {
        let size = inner.size();
        Arc::new(Self {
            inner,
            size,
            chunk_bytes: chunk_bytes.max(1),
            runtime,
            gate,
            bounds: Mutex::new(Vec::new()),
            state: Mutex::new(PrefetchState {
                slots: Vec::new(),
                max_chunks: max_chunks.max(1),
                tick: 0,
            }),
        })
    }

    fn set_prefetch_bounds(&self, ranges: impl IntoIterator<Item = Range<u64>>) {
        *lock(&self.bounds) = ranges.into_iter().collect();
    }

    /// Drops cached ready chunks between passes while preserving any in-flight load.
    fn clear_ready(&self) {
        let mut state = lock(&self.state);
        state
            .slots
            .retain(|slot| matches!(slot.state, ChunkState::Loading(_)));
    }

    /// Adjusts the cached-chunk limit between passes, evicting oldest ready chunks if lowered.
    fn set_max_chunks(&self, max_chunks: usize) {
        let mut state = lock(&self.state);
        state.max_chunks = max_chunks.max(1);
        while state.slots.len() > state.max_chunks {
            if !Self::evict_one_ready(&mut state.slots) {
                break;
            }
        }
    }

    fn evict_one_ready(slots: &mut Vec<ChunkSlot>) -> bool {
        let victim = slots
            .iter()
            .enumerate()
            .filter(|(_, slot)| matches!(slot.state, ChunkState::Ready(_)))
            .min_by_key(|(_, slot)| slot.last_used)
            .map(|(idx, _)| idx);
        if let Some(idx) = victim {
            slots.swap_remove(idx);
            true
        } else {
            false
        }
    }

    fn same_bound(&self, chunk_idx: u64, next_idx: u64) -> bool {
        let chunk_len = self.chunk_bytes as u64;
        let cur_start = chunk_idx.saturating_mul(chunk_len);
        let cur_end = (cur_start.saturating_add(chunk_len)).min(self.size);
        let next_start = next_idx.saturating_mul(chunk_len);
        if next_start >= self.size || cur_end == 0 {
            return false;
        }
        let bounds = lock(&self.bounds);
        bounds
            .iter()
            .any(|r| !r.is_empty() && r.start < cur_end && next_start < r.end && cur_start < r.end)
    }

    fn maybe_prefetch_next(self: &Arc<Self>, chunk_idx: u64) {
        let Some(rt) = &self.runtime else {
            return;
        };
        let next_idx = chunk_idx + 1;
        if !self.same_bound(chunk_idx, next_idx) {
            return;
        }
        let Some(permit) = self.gate.try_enter() else {
            return;
        };
        let guard = {
            let mut state = lock(&self.state);
            if state.slots.iter().any(|slot| slot.chunk_idx == next_idx) {
                return;
            }
            if state.slots.len() >= state.max_chunks && !Self::evict_one_ready(&mut state.slots) {
                return;
            }
            state.tick += 1;
            let tick = state.tick;
            let pending = PendingChunk::new();
            state.slots.push(ChunkSlot {
                chunk_idx: next_idx,
                state: ChunkState::Loading(Arc::clone(&pending)),
                last_used: tick,
            });
            FlightGuard::new(Arc::clone(self), next_idx, pending)
        };
        let reader = Arc::clone(self);
        drop(rt.spawn_blocking(move || {
            let _permit = permit;
            if reader.gate.is_stopped() {
                return;
            }
            let _ = reader.fetch_into_slot(guard);
        }));
    }

    fn fetch_into_slot(&self, mut guard: FlightGuard) -> io::Result<Arc<Vec<u8>>> {
        let chunk_idx = guard.chunk_idx;
        let start = chunk_idx * self.chunk_bytes as u64;
        let len = (self.size - start).min(self.chunk_bytes as u64) as usize;
        let mut buf = vec![0u8; len];
        match self.inner.read_exact_at(start, &mut buf) {
            Ok(()) => {
                let data = Arc::new(buf);
                let mut state = lock(&self.state);
                state.tick += 1;
                let tick = state.tick;
                if let Some(slot) = state.slots.iter_mut().find(|slot| match &slot.state {
                    ChunkState::Loading(p) => {
                        slot.chunk_idx == chunk_idx && Arc::ptr_eq(p, &guard.pending)
                    }
                    ChunkState::Ready(_) => false,
                }) {
                    slot.state = ChunkState::Ready(Arc::clone(&data));
                    slot.last_used = tick;
                }
                drop(state);
                guard.pending.complete(Ok(Arc::clone(&data)));
                guard.finished = true;
                Ok(data)
            }
            Err(err) => {
                let mut state = lock(&self.state);
                state.slots.retain(|slot| match &slot.state {
                    ChunkState::Loading(p) => {
                        !(slot.chunk_idx == chunk_idx && Arc::ptr_eq(p, &guard.pending))
                    }
                    ChunkState::Ready(_) => true,
                });
                drop(state);
                guard.pending.complete(Err((err.kind(), err.to_string())));
                guard.finished = true;
                Err(err)
            }
        }
    }

    fn get_chunk(self: &Arc<Self>, chunk_idx: u64) -> io::Result<Arc<Vec<u8>>> {
        enum Action {
            Hit(Arc<Vec<u8>>),
            Wait(Arc<PendingChunk>),
            Fetch(FlightGuard),
        }
        let action = {
            let mut state = lock(&self.state);
            state.tick += 1;
            let tick = state.tick;
            if let Some(slot) = state.slots.iter_mut().find(|s| s.chunk_idx == chunk_idx) {
                slot.last_used = tick;
                match &slot.state {
                    ChunkState::Ready(data) => Action::Hit(Arc::clone(data)),
                    ChunkState::Loading(pending) => Action::Wait(Arc::clone(pending)),
                }
            } else {
                while state.slots.len() >= state.max_chunks {
                    if !Self::evict_one_ready(&mut state.slots) {
                        break;
                    }
                }
                let pending = PendingChunk::new();
                state.slots.push(ChunkSlot {
                    chunk_idx,
                    state: ChunkState::Loading(Arc::clone(&pending)),
                    last_used: tick,
                });
                Action::Fetch(FlightGuard::new(Arc::clone(self), chunk_idx, pending))
            }
        };
        self.maybe_prefetch_next(chunk_idx);
        match action {
            Action::Hit(data) => Ok(data),
            Action::Wait(pending) => pending.wait(),
            Action::Fetch(guard) => self.fetch_into_slot(guard),
        }
    }
}

/// Thin `ReadAt` adapter holding `Arc<PrefetchReader>` so background lookahead can clone the
/// `Arc<PrefetchReader>` without self-referential lifetimes.
struct SharedPrefetch(Arc<PrefetchReader>);

impl ReadAt for SharedPrefetch {
    fn read_exact_at(&self, offset: u64, buffer: &mut [u8]) -> io::Result<()> {
        let _end = checked_end(offset, buffer.len(), self.0.size)?;
        if buffer.is_empty() {
            return Ok(());
        }
        // Large contiguous reads (for example pinning the whole color-set section once) bypass
        // the small chunk cache directly.
        if buffer.len() >= self.0.chunk_bytes.saturating_mul(2) {
            return self.0.inner.read_exact_at(offset, buffer);
        }
        let chunk_len = self.0.chunk_bytes as u64;
        let mut cur = offset;
        let mut rem = buffer;
        while !rem.is_empty() {
            let chunk_idx = cur / chunk_len;
            let chunk = self.0.get_chunk(chunk_idx)?;
            let in_chunk = (cur - chunk_idx * chunk_len) as usize;
            let take = rem.len().min(chunk.len() - in_chunk);
            rem[..take].copy_from_slice(&chunk[in_chunk..in_chunk + take]);
            cur += take as u64;
            rem = &mut rem[take..];
        }
        Ok(())
    }

    fn size(&self) -> u64 {
        self.0.size
    }

    fn version(&self) -> io::Result<u64> {
        self.0.inner.version()
    }

    fn will_need_kept(&self, offset: u64, length: u64, keep: &[Range<u64>]) {
        self.0.inner.will_need_kept(offset, length, keep);
    }

    fn read_cost(&self) -> ReadCost {
        self.0.inner.read_cost()
    }
}

/// Reshards `inputs`, in order, into the new index directory or S3 prefix `output`. An input is a
/// local index file, a local index directory (with `index.json`), an `s3://bucket/prefix/NAME.jam`
/// object, or an `s3://` index directory (with `index.json`), whose index files are taken in order.
pub fn reshard(
    inputs: &[PathBuf],
    output: &Path,
    options: &ReshardOptions,
) -> Result<IndexFile, IndexError> {
    let mut _runtime = None;
    let mut s3_config = None;
    let ensure_s3 = |runtime: &mut Option<tokio::runtime::Runtime>,
                     config: &mut Option<S3Config>|
     -> Result<S3Config, IndexError> {
        if let Some(cfg) = config {
            return Ok(cfg.clone());
        }
        let limits = crate::storage::S3Limits::default();
        let rt = tokio::runtime::Builder::new_multi_thread()
            .worker_threads(limits.max_in_flight.clamp(1, 8))
            .enable_all()
            .build()
            .map_err(IndexError::Io)?;
        let cfg = S3Config::from_environment(limits, rt.handle().clone())?;
        *runtime = Some(rt);
        *config = Some(cfg.clone());
        Ok(cfg)
    };
    let mut locations = Vec::with_capacity(inputs.len());
    for input in inputs {
        let text = input.to_string_lossy();
        if text.starts_with("s3://") {
            let cfg = ensure_s3(&mut _runtime, &mut s3_config)?;
            locations.push(s3_input_location(&text, &cfg)?);
        } else {
            locations.push(Location::File(input.clone()));
        }
    }
    let out_text = output.to_string_lossy();
    if out_text.starts_with("s3://") {
        let cfg = ensure_s3(&mut _runtime, &mut s3_config)?;
        options.reshard_locations_to_s3(&locations, &out_text, &cfg, None)
    } else {
        options.reshard_locations(&locations, output, None)
    }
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
        let gate = PrefetchGate::new(PREFETCH_BG_LIMIT);
        let _gate_guard = GateGuard(Arc::clone(&gate));
        let shards = pool.install(|| open_input_locations(inputs, &gate))?;
        reshard_opened_shards(
            &shards,
            OutputTarget::Local(output),
            self,
            sequence_base,
            &pool,
            &gate,
        )
    }

    /// Reshards pre-resolved local or S3 [`Location`] inputs directly to the S3 prefix
    /// `output_s3` (for example `s3://bucket/prefix/shards/s00`) via streaming multipart uploads
    /// with zero local disk/tmpfs usage. When `sequence_base` is `None`, relative sequence paths
    /// are computed against `output_s3`.
    pub fn reshard_locations_to_s3(
        &self,
        inputs: &[Location],
        output_s3: &str,
        config: &S3Config,
        sequence_base: Option<&str>,
    ) -> Result<IndexFile, IndexError> {
        self.reshard_locations_to_s3_inner(inputs, output_s3, config, sequence_base, None)
    }

    fn reshard_locations_to_s3_inner(
        &self,
        inputs: &[Location],
        output_s3: &str,
        config: &S3Config,
        sequence_base: Option<&str>,
        part_bytes: Option<usize>,
    ) -> Result<IndexFile, IndexError> {
        let trimmed = output_s3.trim_end_matches('/');
        let (_, prefix) = split_s3_url(trimmed)?;
        let _ = normalize_s3_segments(prefix)?;
        if self.copy_sequences {
            return Err(IndexError::Input(
                "--copy-sequences with s3:// output is not supported; omit --copy-sequences or \
                 write to a local directory"
                    .into(),
            ));
        }
        let effective_base = sequence_base.unwrap_or(trimmed);
        let (_, base_prefix) = split_s3_url(effective_base)?;
        let _ = normalize_s3_segments(base_prefix)?;
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(self.threads.max(1))
            .build()?;
        let gate = PrefetchGate::new(PREFETCH_BG_LIMIT);
        let _gate_guard = GateGuard(Arc::clone(&gate));
        let shards = pool.install(|| open_input_locations(inputs, &gate))?;
        reshard_opened_shards(
            &shards,
            OutputTarget::S3 {
                prefix: trimmed,
                config,
                part_bytes,
            },
            self,
            Some(effective_base),
            &pool,
            &gate,
        )
    }
}

enum OutputTarget<'a> {
    Local(&'a Path),
    S3 {
        prefix: &'a str,
        config: &'a S3Config,
        part_bytes: Option<usize>,
    },
}

#[derive(Clone, Copy)]
enum ShardDestination<'a> {
    Local {
        directory: &'a Path,
        target: &'a Path,
    },
    S3 {
        prefix: &'a str,
        config: &'a S3Config,
        part_bytes: Option<usize>,
    },
}

/// Validates S3 sequence-base constraints and reshards already-opened input shards into `output`.
fn reshard_opened_shards(
    shards: &[InputShard],
    output: OutputTarget<'_>,
    options: &ReshardOptions,
    sequence_base: Option<&str>,
    pool: &rayon::ThreadPool,
    gate: &Arc<PrefetchGate>,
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
        if matches!(output, OutputTarget::S3 { .. }) && has_local_seq {
            return Err(IndexError::Input(
                "local inputs with sequence files cannot stream directly to s3:// without \
                 local output"
                    .into(),
            ));
        }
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
    match output {
        OutputTarget::Local(output) => {
            // Sequence files are named relative to where the output directory will be.
            let parent =
                (output.parent().filter(|p| !p.as_os_str().is_empty())).unwrap_or(Path::new("."));
            let parent = std::fs::canonicalize(parent).at(parent)?;
            let target = parent.join(output.file_name().unwrap_or_default());
            in_partial_directory(output, |directory| {
                let dest = ShardDestination::Local {
                    directory,
                    target: target.as_path(),
                };
                let records = build_records(
                    shards,
                    &sources,
                    &groups,
                    dest,
                    options,
                    sequence_base,
                    pool,
                    gate,
                )?;
                let index = IndexFile {
                    format_version: INDEX_FORMAT_VERSION,
                    shards: records,
                };
                index.write(directory)?;
                Ok(index)
            })
        }
        OutputTarget::S3 {
            prefix,
            config,
            part_bytes,
        } => {
            let dest = ShardDestination::S3 {
                prefix,
                config,
                part_bytes,
            };
            let records = build_records(
                shards,
                &sources,
                &groups,
                dest,
                options,
                sequence_base,
                pool,
                gate,
            )?;
            let index = IndexFile {
                format_version: INDEX_FORMAT_VERSION,
                shards: records,
            };
            let json = serde_json::to_vec_pretty(&index)
                .map_err(|error| IndexError::format(format!("index file: {error}")))?;
            let index_url = format!("{prefix}/{INDEX_FILE}");
            config.put_bytes(&index_url, json)?;
            Ok(index)
        }
    }
}

/// Builds every output shard, using single-pass wave fan-out when splitting one shard into many.
#[allow(clippy::too_many_arguments)]
fn build_records(
    shards: &[InputShard],
    sources: &[EntrySource],
    groups: &[Range<usize>],
    dest: ShardDestination<'_>,
    options: &ReshardOptions,
    sequence_base: Option<&str>,
    pool: &rayon::ThreadPool,
    gate: &Arc<PrefetchGate>,
) -> Result<Vec<ShardRecord>, IndexError> {
    if shards.len() == 1 && groups.len() > 1 {
        return fanout_shards(
            shards,
            sources,
            groups,
            dest,
            options,
            sequence_base,
            pool,
            gate,
        );
    }
    groups
        .iter()
        .enumerate()
        .map(|(number, group)| {
            let part = Part {
                number,
                first_entry: group.start,
                sources: &sources[group.clone()],
            };
            output_shard(shards, &part, dest, options, sequence_base, pool, gate)
        })
        .collect()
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
    prefetch: Option<Arc<PrefetchReader>>,
    /// Pre-decoded O(1) color sets (populated once on open, dropped before Pass 2B when no longer
    /// needed to reclaim ~17-20 GB on 84-batch shards).
    pinned_colors: Mutex<Option<Arc<PinnedColors>>>,
}

impl InputShard {
    fn is_s3(&self) -> bool {
        matches!(self.origin, InputOrigin::S3 { .. })
    }

    fn pinned_colors(&self) -> Option<Arc<PinnedColors>> {
        lock(&self.pinned_colors).clone()
    }

    fn drop_pinned_colors(&self) {
        *lock(&self.pinned_colors) = None;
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
    /// The input, by its place among the inputs.
    shard: usize,
    seeds: &'a SeedFile,
    prefetch: Option<&'a PrefetchReader>,
    pinned_colors: Option<Arc<PinnedColors>>,
    is_s3: bool,
    /// Maps input entry id to output entry id, or `u32::MAX` if not in this output shard.
    new_entries: Vec<u32>,
    /// True when every entry of this input maps contiguously starting at `entry_offset`.
    keep_all: bool,
    entry_offset: u32,
}

impl ActiveInput<'_> {
    /// Whether no later output shard reads this input: this one holds its last entry.
    fn is_finished(&self) -> bool {
        self.new_entries.last().is_some_and(|&new| new != u32::MAX)
    }

    fn clear_prefetch(&self) {
        if let Some(prefetch) = self.prefetch {
            prefetch.clear_ready();
        }
    }

    fn set_prefetch_chunks(&self, max_chunks: usize) {
        if let Some(prefetch) = self.prefetch {
            prefetch.set_max_chunks(max_chunks);
        }
    }
}

/// Surviving seeds of one active input shard within a key-range slice for Pass 1 / Pass 2A
/// (sketch-only, no locators).
#[derive(Default)]
struct SketchSlice {
    keys: Vec<u64>,
    /// Entry slice bounds in `entries` per surviving seed (length `keys.len() + 1`).
    entry_offsets: Vec<usize>,
    /// Mapped output entry ids for surviving seeds, strictly ascending per seed.
    entries: Vec<u32>,
    /// Non-empty `(bucket, place_start, place_end)` spans when recording a [`TwoWayPlan`].
    spans: Vec<(u32, u32, u32)>,
}

/// Per-slice locator read plan recorded in `stream_sketch` for two `keep_all` inputs.
#[derive(Default)]
struct SlicePlan {
    spans: [Vec<(u32, u32, u32)>; 2],
    buckets: Vec<(u32, u32)>,
    /// 2-bit origin masks (4 seeds/byte: `1` = left, `2` = right, `3` = both).
    masks: Vec<u8>,
}

impl SlicePlan {
    fn heap_bytes(&self) -> usize {
        (self.spans[0].capacity() + self.spans[1].capacity()) * size_of::<(u32, u32, u32)>()
            + self.buckets.capacity() * size_of::<(u32, u32)>()
            + self.masks.capacity()
    }
}

struct TwoWayPlan {
    slices: Vec<Mutex<Option<SlicePlan>>>,
}

impl TwoWayPlan {
    fn new(slices: usize) -> Self {
        Self {
            slices: (0..slices).map(|_| Mutex::new(None)).collect(),
        }
    }
}

enum ReplayChunk {
    Empty,
    Ram {
        bytes: Vec<u8>,
        raw_len: usize,
    },
    Spill {
        offset: u64,
        len: usize,
        raw_len: usize,
    },
    Stream,
}

/// Stores compact zstd-compressed locator replay chunks per slice (in RAM up to `ram_cap`,
/// spilling overflow to an unlinked temp file on local reshards) so locators decode once.
struct ReplayStore {
    chunks: Vec<Mutex<ReplayChunk>>,
    ram_used: usize,
    ram_cap: usize,
    spill_file: Option<std::fs::File>,
    spill_end: u64,
    spill_dir: Option<PathBuf>,
}

impl ReplayStore {
    fn new(slices: usize, ram_cap: usize, spill_dir: Option<PathBuf>) -> Self {
        Self {
            chunks: (0..slices)
                .map(|_| Mutex::new(ReplayChunk::Empty))
                .collect(),
            ram_used: 0,
            ram_cap,
            spill_file: None,
            spill_end: 0,
            spill_dir,
        }
    }

    fn store(&mut self, slice: usize, bytes: Vec<u8>, raw_len: usize) -> Result<(), IndexError> {
        if raw_len == 0 {
            *lock(&self.chunks[slice]) = ReplayChunk::Empty;
            return Ok(());
        }
        if self.ram_used.saturating_add(bytes.len()) <= self.ram_cap {
            self.ram_used += bytes.len();
            *lock(&self.chunks[slice]) = ReplayChunk::Ram { bytes, raw_len };
            return Ok(());
        }
        if let Some(dir) = &self.spill_dir {
            let file = match &mut self.spill_file {
                Some(file) => file,
                None => {
                    let _ = std::fs::create_dir_all(dir);
                    let created = tempfile::tempfile_in(dir).at(dir)?;
                    self.spill_file.insert(created)
                }
            };
            let offset = self.spill_end;
            file.write_all(&bytes).map_err(IndexError::Io)?;
            self.spill_end += bytes.len() as u64;
            *lock(&self.chunks[slice]) = ReplayChunk::Spill {
                offset,
                len: bytes.len(),
                raw_len,
            };
            return Ok(());
        }
        *lock(&self.chunks[slice]) = ReplayChunk::Stream;
        Ok(())
    }

    /// Loads and removes slice `slice`'s replay bytes; `Ok(None)` means fall back to streaming.
    fn take_raw(&self, slice: usize) -> Result<Option<Vec<u8>>, IndexError> {
        let chunk = std::mem::replace(&mut *lock(&self.chunks[slice]), ReplayChunk::Empty);
        match chunk {
            ReplayChunk::Empty => Ok(Some(Vec::new())),
            ReplayChunk::Stream => Ok(None),
            ReplayChunk::Ram { bytes, raw_len } => Ok(Some(decompress_replay(&bytes, raw_len)?)),
            ReplayChunk::Spill {
                offset,
                len,
                raw_len,
            } => {
                let file = self
                    .spill_file
                    .as_ref()
                    .ok_or_else(|| IndexError::format("missing locator replay spill file"))?;
                let mut stored = vec![0u8; len];
                std::os::unix::fs::FileExt::read_exact_at(file, &mut stored, offset)
                    .map_err(IndexError::Io)?;
                Ok(Some(decompress_replay(&stored, raw_len)?))
            }
        }
    }
}

fn compress_replay(raw: &[u8]) -> Result<Vec<u8>, IndexError> {
    if raw.len() < 1024 {
        return Ok(raw.to_vec());
    }
    let bound = zstd::zstd_safe::compress_bound(raw.len());
    let mut out = Vec::with_capacity(bound);
    let compressed = REPLAY_COMP.with_borrow_mut(|slot| -> Result<Option<usize>, IndexError> {
        let comp = match slot {
            Some(comp) => comp,
            None => slot.insert(zstd::bulk::Compressor::new(REPLAY_ZSTD_LEVEL)?),
        };
        Ok(comp
            .compress_to_buffer(raw, &mut out)
            .ok()
            .filter(|&n| n < raw.len()))
    })?;
    match compressed {
        Some(len) => {
            out.truncate(len);
            out.shrink_to_fit();
            Ok(out)
        }
        None => Ok(raw.to_vec()),
    }
}

fn decompress_replay(stored: &[u8], raw_len: usize) -> Result<Vec<u8>, IndexError> {
    if stored.len() == raw_len {
        return Ok(stored.to_vec());
    }
    let mut out = Vec::with_capacity(raw_len);
    let size = REPLAY_DECOMP.with_borrow_mut(|slot| {
        let decomp = match slot {
            Some(decomp) => decomp,
            None => slot.insert(zstd::bulk::Decompressor::new().ok()?),
        };
        decomp.decompress_to_buffer(stored, &mut out).ok()
    });
    if size != Some(raw_len) || out.len() != raw_len {
        return Err(IndexError::format("corrupt locator replay chunk"));
    }
    Ok(out)
}

/// Surviving seeds and locations of one active input shard within a key-range slice for Pass 2B
/// (locators-only).
#[derive(Default)]
struct LocatorSlice {
    keys: Vec<u64>,
    /// Number of kept `(seed, entry)` pairs per surviving seed (`pair_offsets` advances by this).
    seed_pairs: Vec<u32>,
    /// Location slice bounds in `loc_values` per kept `(seed, entry)` pair.
    loc_pair_offsets: Vec<usize>,
    /// Stored location values.
    loc_values: Vec<u32>,
}

struct EncodedSketchBucket {
    bucket: usize,
    seeds: u64,
    sketch: Vec<u8>,
    keys: Vec<u64>,
}

struct EncodedLocatorBucket {
    bucket: usize,
    locators: Vec<u8>,
    /// The seed locations of the bucket.
    locations: u64,
}

/// Normalizes a raw `s3://...` CLI input string into an S3 object [`Location`], turning directory
/// prefixes (without `.jam` or `/index.json`) into `.../index.json`.
fn s3_input_location(raw: &str, config: &S3Config) -> Result<Location, IndexError> {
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
fn read_s3_bytes(location: &str, config: &S3Config) -> Result<Vec<u8>, IndexError> {
    Ok(crate::storage::S3Object::read_whole(config, location)?)
}

/// Opens every input index file, expanding local and S3 index directories, and checks that they
/// fit together.
fn open_input_locations(
    inputs: &[Location],
    gate: &Arc<PrefetchGate>,
) -> Result<Vec<InputShard>, IndexError> {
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
    let free = crate::cli::memory::free_room();
    let posting_room = Arc::new(PostingRoom::new(posting_budget(free)));
    let shards = expanded
        .into_par_iter()
        .map(|(location, expected_digest)| {
            open_one_input(location, expected_digest.as_deref(), gate, &posting_room)
        })
        .collect::<Result<Vec<_>, IndexError>>()?;
    validate_input_shards(&shards)?;
    pin_colors(&shards, pin_budget(free))?;
    pin_input_postings(&shards, posting_budget(free))?;
    Ok(shards)
}

/// Pins Section 9 posting blocks in RAM for inputs whose decoded postings fit `budget`.
fn pin_input_postings(shards: &[InputShard], budget: u64) -> Result<(), IndexError> {
    let costs: Vec<(u64, bool)> = shards
        .iter()
        .map(|shard| {
            let cost = shard.seeds.posting_decoded_bytes();
            (cost, cost > 0)
        })
        .collect();
    let admitted = admit_pins(&costs, budget);
    (shards.par_iter().zip(admitted))
        .filter(|(_, admitted)| *admitted)
        .try_for_each(|(shard, _)| shard.seeds.pin_postings())
}

/// Shared posting-block budget for reshard inputs: 1/16 of free RAM clamped to `[16, 256]` MiB.
fn posting_budget(free: Option<u64>) -> u64 {
    free.map_or(INPUT_POSTING_CAP, |bytes| {
        (bytes / 16).clamp(INPUT_POSTING_MIN, INPUT_POSTING_CAP)
    })
}

/// The bytes that the color sets of all inputs may pin with `free` bytes of RAM, or a quarter of
/// the most when the free RAM is unknown.
fn pin_budget(free: Option<u64>) -> u64 {
    free.map_or(PIN_COLORS_BYTES / 4, |free| {
        (free / 4).min(PIN_COLORS_BYTES)
    })
}

/// Pins the color sets of the inputs that `admit_pins` admits within `budget` bytes, all at once.
fn pin_colors(shards: &[InputShard], budget: u64) -> Result<(), IndexError> {
    let costs: Vec<(u64, bool)> = shards.iter().map(pin_cost).collect();
    let admitted = admit_pins(&costs, budget);
    (shards.par_iter().zip(admitted))
        .filter(|(_, admitted)| *admitted)
        .try_for_each(|(shard, _)| {
            let pinned = shard.seeds.extract_pinned_colors()?;
            *lock(&shard.pinned_colors) = Some(Arc::new(pinned));
            Ok(())
        })
}

/// The bytes that pinning the color sets of `shard` holds at once, its stored offsets and sets
/// with the decoded sets and offsets, and whether it may pin: a local input pins at most
/// `LOCAL_PIN_COLORS_MAX_BYTES`, as its pages come from its file.
fn pin_cost(shard: &InputShard) -> (u64, bool) {
    let stored = [3, 4].map(|section| shard.seeds.section_range(section));
    let stored: u64 = stored.iter().map(|range| range.end - range.start).sum();
    let decoded = shard.seeds.color_bytes();
    let eligible = shard.is_s3() || decoded <= LOCAL_PIN_COLORS_MAX_BYTES;
    (stored + decoded + shard.seeds.offset_bytes(), eligible)
}

/// Whether each input of `costs` (bytes of its pin, whether it may pin) pins its color sets: the
/// eligible ones in input order while their pins fit `budget` together.
fn admit_pins(costs: &[(u64, bool)], budget: u64) -> Vec<bool> {
    let mut left = budget;
    (costs.iter())
        .map(|&(cost, eligible)| {
            let fits = eligible && cost <= left;
            if fits {
                left -= cost;
            }
            fits
        })
        .collect()
}

/// Opens one local or S3 shard input, wrapping S3 sources in a [`PrefetchReader`]; its color
/// sets are pinned later, within the budget of all inputs.
fn open_one_input(
    location: Location,
    expected_digest: Option<&str>,
    gate: &Arc<PrefetchGate>,
    posting_room: &Arc<PostingRoom>,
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
    let (origin, mut seeds, prefetch) = match location {
        Location::File(path) => {
            let file = LocalFile::open(&path)?;
            let seeds = SeedFile::open(Arc::new(file))?;
            let canonical = std::fs::canonicalize(&path).at(&path)?;
            (InputOrigin::Local(canonical), seeds, None)
        }
        Location::S3 {
            location: ref url,
            ref config,
        } => {
            let url = url.clone();
            let rt = config.runtime().clone();
            let source = location.open(&head.file, head.bytes)?;
            let prefetch = PrefetchReader::new(source, Some(rt), Arc::clone(gate));
            let reader: Arc<dyn ReadAt> = Arc::new(SharedPrefetch(Arc::clone(&prefetch)));
            let seeds = SeedFile::open(reader)?;
            // Restrict background lookahead to each streaming data section.
            let bounds: Vec<Range<u64>> = [0, 1, 6, 7]
                .into_iter()
                .map(|idx| seeds.section_range(idx))
                .filter(|r| !r.is_empty())
                .collect();
            prefetch.set_prefetch_bounds(bounds);
            (InputOrigin::S3 { location, url }, seeds, Some(prefetch))
        }
    };
    seeds.set_posting_room(Arc::clone(posting_room));
    let packed = manifest
        .entries
        .iter()
        .all(|entry| entry.stored().is_some() || entry.cluster.is_some());
    check_parameters(seeds.header(), &manifest.parameters)?;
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
        prefetch,
        pinned_colors: Mutex::new(None),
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

/// Writes the index file of output shard `part` into `dest` and returns its record.
fn output_shard(
    shards: &[InputShard],
    part: &Part<'_>,
    dest: ShardDestination<'_>,
    options: &ReshardOptions,
    sequence_base: Option<&str>,
    pool: &rayon::ThreadPool,
    gate: &Arc<PrefetchGate>,
) -> Result<ShardRecord, IndexError> {
    let name = format!("shard-{:04}", part.number);
    let manifest = write_shard(
        shards,
        part.sources,
        dest,
        &name,
        options,
        sequence_base,
        pool,
        gate,
    )?;
    shard_record(part, &name, &manifest)
}

fn shard_record(
    part: &Part<'_>,
    name: &str,
    manifest: &Manifest,
) -> Result<ShardRecord, IndexError> {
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

/// Streams packed sequence pieces from local files and/or S3 sequence objects into a single output
/// `.jamseq` chunk, matching `write_sequence_files` byte for byte.
fn write_sequence_file_from_sources(
    path: &Path,
    name: &str,
    shards: &[InputShard],
    pieces: &[Piece<PieceOrigin>],
    places: &[Place],
    gate: &Arc<PrefetchGate>,
) -> Result<Vec<FileRecord>, IndexError> {
    let file = std::fs::File::create_new(path).at(path)?;
    let mut out = std::io::BufWriter::with_capacity(1 << 20, file);
    let mut digest = Sha256::new();
    let mut buffer = vec![0u8; 1 << 20];
    let mut written = 0u64;
    let mut active_s3_shard: Option<usize> = None;
    let mut s3_sources: FastMap<(usize, usize), Arc<dyn ReadAt>> = FastMap::default();
    let mut local_sources: FastMap<PathBuf, Arc<dyn ReadAt>> = FastMap::default();
    let mut prefix = None;
    for (piece, range, offset, bases) in regions(pieces.iter().zip(places)) {
        let pad_len = (offset - written) as usize;
        if pad_len > 0 {
            let padding = vec![0u8; pad_len];
            digest.update(&padding);
            out.write_all(&padding).at(path)?;
        }
        if bases && prefix.is_none() {
            prefix = Some((offset, hex::encode(digest.clone().finalize())));
        }
        let source: Arc<dyn ReadAt> = match &piece.path {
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
                    let rt = match location {
                        Location::S3 { config, .. } => Some(config.runtime().clone()),
                        Location::File(_) => None,
                    };
                    let rec = &input.manifest.sequence_files[*file_idx];
                    let raw = location.open(&rec.path, rec.bytes)?;
                    let prefetch = PrefetchReader::new(raw, rt, Arc::clone(gate));
                    prefetch.set_prefetch_bounds(std::iter::once(0..rec.bytes));
                    let opened: Arc<dyn ReadAt> = Arc::new(SharedPrefetch(prefetch));
                    s3_sources.insert((*shard, *file_idx), Arc::clone(&opened));
                    opened
                }
            }
        };
        let mut left = range.end - range.start;
        let mut at = range.start;
        while left > 0 {
            let length = left.min(buffer.len() as u64) as usize;
            source.read_exact_at(at, &mut buffer[..length])?;
            digest.update(&buffer[..length]);
            out.write_all(&buffer[..length]).at(path)?;
            at += length as u64;
            left -= length as u64;
        }
        written = offset + (range.end - range.start);
    }
    let file = out
        .into_inner()
        .map_err(|error| error.into_error())
        .at(path)?;
    file.sync_all().at(path)?;
    let (meta_bytes, meta_sha256) = prefix.unwrap_or_default();
    Ok(vec![FileRecord {
        path: name.to_string(),
        meta_bytes,
        meta_sha256,
        bytes: written,
        sha256: hex::encode(digest.finalize()),
    }])
}

struct PreparedPart {
    entries: Vec<super::manifest::EntryRecord>,
    files: Vec<FileRecord>,
    clusters: Vec<ClusterRecord>,
}

/// Deferred `.jamseq` copy work planned by `plan_part` so `write_shard` can overlap disk I/O
/// with the CPU-bound sketch and locator merge passes.
struct SeqCopyJob {
    path: PathBuf,
    name: String,
    pieces: Vec<Piece<PieceOrigin>>,
    places: Vec<super::sequence_file::Place>,
    any_s3: bool,
}

impl SeqCopyJob {
    fn run(
        self,
        shards: &[InputShard],
        gate: &Arc<PrefetchGate>,
    ) -> Result<Vec<FileRecord>, IndexError> {
        if self.any_s3 {
            return write_sequence_file_from_sources(
                &self.path,
                &self.name,
                shards,
                &self.pieces,
                &self.places,
                gate,
            );
        }
        let local_pieces: Vec<Piece> = self
            .pieces
            .into_iter()
            .map(|piece| match piece.path {
                PieceOrigin::Local(path) => Piece {
                    path,
                    meta: piece.meta,
                    bases: piece.bases,
                },
                PieceOrigin::S3 { .. } => unreachable!(),
            })
            .collect();
        write_sequence_files(
            &[self.path],
            &[self.name],
            &local_pieces,
            &self.places,
            false,
        )
    }
}

/// Resolves output entry/cluster metadata and copies packed sequences for one part.
fn prepare_part(
    shards: &[InputShard],
    part: &[EntrySource],
    dest: ShardDestination<'_>,
    name: &str,
    options: &ReshardOptions,
    sequence_base: Option<&str>,
    gate: &Arc<PrefetchGate>,
) -> Result<PreparedPart, IndexError> {
    let (mut prepared, copy) = plan_part(shards, part, dest, name, options, sequence_base)?;
    if let Some(job) = copy {
        prepared.files = job.run(shards, gate)?;
    }
    Ok(prepared)
}

/// Resolves output entry/cluster metadata and returns any deferred `.jamseq` copy job.
fn plan_part(
    shards: &[InputShard],
    part: &[EntrySource],
    dest: ShardDestination<'_>,
    name: &str,
    options: &ReshardOptions,
    sequence_base: Option<&str>,
) -> Result<(PreparedPart, Option<SeqCopyJob>), IndexError> {
    if u32::try_from(part.len()).is_err() {
        return Err(IndexError::Input(
            "a shard holds at most 2^32 - 1 entries".into(),
        ));
    }
    let mut entries = Vec::with_capacity(part.len());
    let mut files: Vec<FileRecord> = Vec::new();
    let mut pieces = Vec::new();
    let mut any_s3_piece = false;
    // Per piece its entry, or its cluster in `clusters`; a kept cluster or slot pack is stored
    // once, and mixed samples name their packs by their new places.
    let mut owners: Vec<Result<usize, usize>> = Vec::new();
    let mut clusters: Vec<ClusterRecord> = Vec::new();
    let mut cluster_of: FastMap<(usize, u32), u32> = FastMap::default();
    // The origin of sequence file `file_idx` of input `shard` and, unless it is copied, its
    // place in the output files.
    let mut locate = |shard: usize, file_idx: usize| -> Result<_, IndexError> {
        let input = &shards[shard];
        let file = &input.manifest.sequence_files[file_idx];
        let (origin, path) = match &input.origin {
            InputOrigin::Local(input_path) => {
                let ShardDestination::Local { target, .. } = dest else {
                    return Err(IndexError::Input(
                        "local sequence files require a local output directory".into(),
                    ));
                };
                let source = normalized(&input_path.with_file_name("").join(&file.path));
                let path = relative_path(target, &source)?;
                (PieceOrigin::Local(source), Some(path))
            }
            InputOrigin::S3 { url, .. } => {
                any_s3_piece = true;
                let origin = PieceOrigin::S3 { shard, file_idx };
                if options.copy_sequences {
                    (origin, None)
                } else {
                    let base = sequence_base.ok_or_else(|| {
                        IndexError::Input(
                            "s3:// inputs without --copy-sequences require --sequence-base \
                             <s3://bucket/prefix> (or pass --copy-sequences)"
                                .into(),
                        )
                    })?;
                    let (bucket, key) = resolve_s3_sequence_url(url, &file.path)?;
                    (origin, Some(relative_s3_url(base, &bucket, &key)?))
                }
            }
        };
        let place = path.map(
            |path| match files.iter().position(|known| known.path == path) {
                Some(known) => known,
                None => {
                    files.push(FileRecord {
                        path,
                        ..file.clone()
                    });
                    files.len() - 1
                }
            },
        );
        Ok((origin, place))
    };
    for &EntrySource { shard, entry } in part {
        let input = &shards[shard];
        let mut record = input.manifest.entries[entry as usize].clone();
        let named = (record.cluster.iter().map(|at| at.cluster)).chain(
            record
                .mixed
                .iter()
                .flat_map(|mixed| mixed.packs.iter().copied()),
        );
        let mut places = Vec::new();
        for named in named.collect::<Vec<_>>() {
            let place = match cluster_of.get(&(shard, named)).copied() {
                Some(place) => place,
                None => {
                    let mut cluster = input.manifest.clusters[named as usize].clone();
                    let (origin, file) = locate(shard, cluster.file)?;
                    pieces.push(Piece {
                        path: origin,
                        meta: cluster.offset..cluster.offset,
                        bases: cluster.range(),
                    });
                    owners.push(Err(clusters.len()));
                    cluster.file = file.unwrap_or(cluster.file);
                    clusters.push(cluster);
                    cluster_of.insert((shard, named), clusters.len() as u32 - 1);
                    clusters.len() as u32 - 1
                }
            };
            places.push(place);
        }
        let mut places = places.into_iter();
        if let Some(at) = &mut record.cluster {
            at.cluster = places.next().unwrap_or(at.cluster);
        }
        if let Some(mixed) = &mut record.mixed {
            mixed.packs = places.collect();
        }
        if let Some(sequence) = record.stored_mut() {
            let (origin, file) = locate(shard, sequence.file)?;
            pieces.push(Piece {
                path: origin,
                meta: sequence.meta_range(),
                bases: sequence.range(),
            });
            owners.push(Ok(entries.len()));
            sequence.file = file.unwrap_or(sequence.file);
        }
        entries.push(record);
    }
    let copy_job = if options.copy_sequences && !pieces.is_empty() {
        let ShardDestination::Local { directory, .. } = dest else {
            return Err(IndexError::Input(
                "--copy-sequences requires a local output directory".into(),
            ));
        };
        let sizes: Vec<_> = pieces.iter().map(Piece::sizes).collect();
        let places = place_entries(&sizes, 1)?.0;
        let mut names = sequence_file_names(name, 1);
        let file_name = names.remove(0);
        let path = directory.join(&file_name);
        for (owner, place) in owners.iter().zip(&places) {
            match *owner {
                Ok(entry) => {
                    let sequence = entries[entry].stored_mut().ok_or(IndexError::SketchOnly)?;
                    sequence.meta_offset = place.meta_offset;
                    (sequence.file, sequence.offset) = (0, place.offset);
                }
                Err(cluster) => {
                    (clusters[cluster].file, clusters[cluster].offset) = (0, place.offset)
                }
            }
        }
        Some(SeqCopyJob {
            path,
            name: file_name,
            pieces,
            places,
            any_s3: any_s3_piece,
        })
    } else {
        None
    };
    Ok((
        PreparedPart {
            entries,
            files,
            clusters,
        },
        copy_job,
    ))
}

fn open_writer(
    dest: ShardDestination<'_>,
    name: &str,
    shape: SeedFileShape,
) -> Result<StreamingSeedWriter, IndexError> {
    match dest {
        ShardDestination::Local { directory, .. } => {
            let path = directory.join(format!("{name}.{INDEX_EXTENSION}"));
            StreamingSeedWriter::create_file(&path, shape)
        }
        ShardDestination::S3 {
            prefix,
            config,
            part_bytes,
        } => {
            let shard_url = format!("{prefix}/{name}.{INDEX_EXTENSION}");
            let upload = match part_bytes {
                Some(bytes) => config.start_multipart_upload_with_part_bytes(&shard_url, bytes)?,
                None => config.start_multipart_upload(&shard_url)?,
            };
            StreamingSeedWriter::create_s3(upload, shape)
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn finish_manifest(
    writer: StreamingSeedWriter,
    prepared: PreparedPart,
    shards: &[InputShard],
    part: &[EntrySource],
    parameters: Parameters,
    bucket_bits: u8,
    stored_seeds: u64,
    color_sets: u64,
) -> Result<Manifest, IndexError> {
    let PreparedPart {
        entries,
        files,
        clusters,
    } = prepared;
    let seed_locations = entries.iter().map(|entry| entry.seed_locations).sum();
    let order = composed_order(shards, part);
    let mut built_manifest: Option<Manifest> = None;
    let _etag = writer.finish_all(|meta| {
        let manifest = Manifest {
            format_version: FORMAT_VERSION,
            parameters: Parameters {
                bucket_bits,
                ..parameters
            },
            entries,
            sequence_files: files,
            seeds_sha256: meta.sha256,
            sketch_part: meta.sketch_part,
            locator_part: meta.locator_part,
            stored_seeds,
            color_sets,
            seed_locations,
            order,
            clusters,
        };
        let bytes = manifest.to_bytes()?;
        built_manifest = Some(manifest);
        Ok(bytes)
    })?;
    Ok(built_manifest.expect("manifest built by finish_all"))
}

/// Writes the index file `NAME.jam` of the entries `part` directly to `dest` (local file or S3
/// multipart upload) using a two-stage streaming merge with zero temporary files.
#[allow(clippy::too_many_arguments)]
fn write_shard(
    shards: &[InputShard],
    part: &[EntrySource],
    dest: ShardDestination<'_>,
    name: &str,
    options: &ReshardOptions,
    sequence_base: Option<&str>,
    pool: &rayon::ThreadPool,
    gate: &Arc<PrefetchGate>,
) -> Result<Manifest, IndexError> {
    let locators = shards[0].seeds.has_locators();
    let (mut prepared, copy_job) = plan_part(shards, part, dest, name, options, sequence_base)?;
    let (writer, bucket_bits, stored_seeds, color_sets_total, copied_files) =
        std::thread::scope(|scope| {
            let copy_handle = copy_job.map(|job| scope.spawn(move || job.run(shards, gate)));
            let mut active = build_active_inputs(shards, part);
            let entry_count = prepared.entries.len() as u64;
            let chunks = prefetch_chunks(active.len(), PREFETCH_MAX_CHUNKS);
            for input in &active {
                input.set_prefetch_chunks(chunks);
            }
            let parameters = shards[0].manifest.parameters;
            let widths = parameters.key_widths();
            let (mut colors, main_seeds, overflow_seeds) =
                count_and_rank(&active, widths, entry_count as u32, pool)?;
            let bucket_bits = choose_bucket_bits(main_seeds).min(widths.main as u8);
            let overflow_bucket_bits = if overflow_seeds == 0 {
                0
            } else {
                choose_bucket_bits(overflow_seeds).min(widths.overflow as u8)
            };
            let shape = SeedFileShape {
                bucket_bits: u32::from(bucket_bits),
                overflow_bucket_bits: u32::from(overflow_bucket_bits),
                widths,
                page_bits: u32::from(parameters.page_bits),
                locator_page_bits: u32::from(parameters.locator_page_bits),
                gate_ranks: parameters.scheme.gate_ranks,
                entries: entry_count,
                locators,
            };
            let mut writer = open_writer(dest, name, shape)?;
            let main = MergeTier::new(false, widths, main_seeds, shape.bucket_bits);
            let overflow = MergeTier::new(true, widths, overflow_seeds, shape.overflow_bucket_bits);
            let two_way_ok = locators
                && active.len() == 2
                && active[0].keep_all
                && active[1].keep_all
                && main_seeds.saturating_add(overflow_seeds) <= MASK_MAX_SEEDS;
            let mut main_plan = two_way_ok.then(|| TwoWayPlan::new(1usize << main.slice_bits));
            let written_main = stream_sketch(
                &active,
                main,
                &colors,
                &mut writer,
                None,
                main_plan.as_mut(),
                pool,
            )?;
            let mut overflow_filter = OverflowFilter::new(overflow_seeds);
            let mut ov_plan = (two_way_ok && overflow_bucket_bits > 0)
                .then(|| TwoWayPlan::new(1usize << overflow.slice_bits));
            let written_overflow = if overflow_bucket_bits > 0 {
                stream_sketch(
                    &active,
                    overflow,
                    &colors,
                    &mut writer,
                    Some(&mut overflow_filter),
                    ov_plan.as_mut(),
                    pool,
                )?
            } else {
                0
            };
            // Drop lookup hash slots/tags and stale Pass 2A prefetch chunks before writing Sections 3..5.
            colors.drop_lookup();
            for input in &active {
                input.clear_prefetch();
            }
            writer.finish_sketch_part(&overflow_filter, colors.sets())?;
            let color_sets_total = entry_count + colors.len() as u64;
            // Free ColorTable immediately after Section 4 is written.
            drop(colors);
            drop(overflow_filter);
            // Pass 2B looks up no color sets of an input that keeps all its entries, which no other
            // output shard reads, so its pinned sets go before the postings are counted.
            release_pins(shards, &mut active, |input| input.keep_all);
            // Pass 2B: single-pass locator decode builds both the posting counter and compact replay
            // chunks, writes Section 9, then encodes Sections 6..8 from replay without re-decoding inputs.
            if locators {
                let local_spill = matches!(dest, ShardDestination::Local { .. })
                    && !active.iter().any(|input| input.is_s3);
                let spill_dir = local_spill.then(|| options.temporary_directory.clone());
                let mut counter = SetCounter::with_seen(COUNT_BUDGET / 2).with_lone(LONE_BUDGET);
                let budget = COUNT_BUDGET / 2 + LONE_BUDGET;
                let loc_chunks = prefetch_chunks(active.len(), LOCATOR_PREFETCH_CHUNKS);
                let mut main_replay = ReplayStore::new(
                    1usize << main.slice_bits,
                    if overflow_bucket_bits > 0 {
                        REPLAY_RAM_CAP * 3 / 4
                    } else {
                        REPLAY_RAM_CAP
                    },
                    spill_dir.clone(),
                );
                for input in &active {
                    input.set_prefetch_chunks(loc_chunks);
                }
                count_and_replay(
                    &active,
                    main,
                    (&mut counter, budget),
                    main_plan.as_ref(),
                    Some(&mut main_replay),
                    pool,
                )?;
                drop(main_plan);
                for input in &active {
                    input.clear_prefetch();
                }
                let mut ov_replay = if overflow_bucket_bits > 0 {
                    let mut replay = ReplayStore::new(
                        1usize << overflow.slice_bits,
                        REPLAY_RAM_CAP / 4,
                        spill_dir,
                    );
                    for input in &active {
                        input.set_prefetch_chunks(loc_chunks);
                    }
                    count_and_replay(
                        &active,
                        overflow,
                        (&mut counter, budget),
                        ov_plan.as_ref(),
                        Some(&mut replay),
                        pool,
                    )?;
                    drop(ov_plan);
                    for input in &active {
                        input.clear_prefetch();
                    }
                    Some(replay)
                } else {
                    drop(ov_plan);
                    None
                };
                let postings = counter.finish();
                writer.write_postings(&postings)?;
                stream_replay(&active, main, &postings, &main_replay, &mut writer, pool)?;
                drop(main_replay);
                if let Some(replay) = ov_replay.take() {
                    stream_replay(&active, overflow, &postings, &replay, &mut writer, pool)?;
                }
                for input in &active {
                    input.clear_prefetch();
                }
            }
            release_pins(shards, &mut active, ActiveInput::is_finished);
            let copied_files = match copy_handle {
                Some(handle) => Some(
                    handle
                        .join()
                        .unwrap_or_else(|panic| std::panic::resume_unwind(panic))?,
                ),
                None => None,
            };
            Ok::<_, IndexError>((
                writer,
                bucket_bits,
                written_main + written_overflow,
                color_sets_total,
                copied_files,
            ))
        })?;
    if let Some(files) = copied_files {
        prepared.files = files;
    }
    let parameters = shards[0].manifest.parameters;
    finish_manifest(
        writer,
        prepared,
        shards,
        part,
        parameters,
        bucket_bits,
        stored_seeds,
        color_sets_total,
    )
}

#[derive(Clone, Copy)]
struct FanoutCtx<'a> {
    input: &'a InputShard,
    pinned: Option<&'a PinnedColors>,
    entry_owner: &'a [(u16, u32)],
    workers: usize,
    window: usize,
}

/// Splits one input shard into many outputs in memory-bounded waves (1 input read per wave).
#[allow(clippy::too_many_arguments)]
fn fanout_shards(
    shards: &[InputShard],
    sources: &[EntrySource],
    groups: &[Range<usize>],
    dest: ShardDestination<'_>,
    options: &ReshardOptions,
    sequence_base: Option<&str>,
    pool: &rayon::ThreadPool,
    gate: &Arc<PrefetchGate>,
) -> Result<Vec<ShardRecord>, IndexError> {
    let wave_cap = match dest {
        ShardDestination::Local { .. } => FANOUT_WAVE,
        ShardDestination::S3 { .. } => S3_FANOUT_WAVE,
    };
    let mut records = Vec::with_capacity(groups.len());
    let mut start = 0usize;
    while start < groups.len() {
        let end = (start + wave_cap).min(groups.len());
        let wave_parts: Vec<Part<'_>> = (start..end)
            .map(|number| Part {
                number,
                first_entry: groups[number].start,
                sources: &sources[groups[number].clone()],
            })
            .collect();
        if wave_parts.len() == 1 {
            records.push(output_shard(
                shards,
                &wave_parts[0],
                dest,
                options,
                sequence_base,
                pool,
                gate,
            )?);
        } else {
            records.extend(fanout_wave(
                shards,
                &wave_parts,
                dest,
                options,
                sequence_base,
                end == groups.len(),
                pool,
                gate,
            )?);
        }
        start = end;
    }
    Ok(records)
}

#[allow(clippy::too_many_arguments)]
fn fanout_wave(
    shards: &[InputShard],
    wave_parts: &[Part<'_>],
    dest: ShardDestination<'_>,
    options: &ReshardOptions,
    sequence_base: Option<&str>,
    is_last: bool,
    pool: &rayon::ThreadPool,
    gate: &Arc<PrefetchGate>,
) -> Result<Vec<ShardRecord>, IndexError> {
    let input = &shards[0];
    let (locators, parameters) = (input.seeds.has_locators(), input.manifest.parameters);
    let (widths, wave_len) = (parameters.key_widths(), wave_parts.len());
    let names: Vec<String> = (wave_parts.iter())
        .map(|part| format!("shard-{:04}", part.number))
        .collect();
    let prepared: Vec<PreparedPart> = (wave_parts.iter().zip(&names))
        .map(|(part, name)| {
            prepare_part(
                shards,
                part.sources,
                dest,
                name,
                options,
                sequence_base,
                gate,
            )
        })
        .collect::<Result<Vec<_>, IndexError>>()?;
    let mut entry_owner = vec![(NO_OWNER, 0u32); input.manifest.entries.len()];
    let mut entry_counts = Vec::with_capacity(wave_len);
    for (out, part) in wave_parts.iter().enumerate() {
        entry_counts.push(part.sources.len() as u32);
        for (new_id, source) in part.sources.iter().enumerate() {
            entry_owner[source.entry as usize] = (out as u16, new_id as u32);
        }
    }
    let pinned = input.pinned_colors();
    if let Some(prefetch) = &input.prefetch {
        prefetch.set_max_chunks(prefetch_chunks(1, PREFETCH_MAX_CHUNKS));
    }
    let (workers, window) = slice_plan_for(input.is_s3(), pool.current_num_threads());
    let ctx = FanoutCtx {
        input,
        pinned: pinned.as_deref(),
        entry_owner: &entry_owner,
        workers,
        window,
    };
    let counters: Vec<ColorCounter> = (0..wave_len).map(|_| ColorCounter::new()).collect();
    let main_tier = MergeTier::new(
        false,
        widths,
        input.seeds.main_seed_count(),
        input.seeds.bucket_bits(),
    );
    let main_counts = fanout_count(ctx, main_tier, &entry_counts, &counters)?;
    let ov_counts = if input.seeds.overflow_bucket_bits() > 0 {
        let ov_tier = MergeTier::new(
            true,
            widths,
            input.seeds.overflow_seed_count(),
            input.seeds.overflow_bucket_bits(),
        );
        fanout_count(ctx, ov_tier, &entry_counts, &counters)?
    } else {
        vec![0; wave_len]
    };
    if let Some(prefetch) = &input.prefetch {
        prefetch.clear_ready();
    }
    let colors: Vec<ColorTable> = pool.install(|| {
        (counters
            .into_par_iter()
            .zip(entry_counts.par_iter().copied()))
        .map(|(counter, base_id)| counter.finish(base_id))
        .collect::<Result<Vec<_>, IndexError>>()
    })?;
    let main_bits: Vec<u8> = (main_counts.iter())
        .map(|&n| choose_bucket_bits(n).min(widths.main as u8))
        .collect();
    let ov_bits: Vec<u8> = (ov_counts.iter())
        .map(|&n| {
            if n == 0 {
                0
            } else {
                choose_bucket_bits(n).min(widths.overflow as u8)
            }
        })
        .collect();
    let mut writers: Vec<StreamingSeedWriter> = (0..wave_len)
        .map(|idx| {
            let shape = SeedFileShape {
                bucket_bits: u32::from(main_bits[idx]),
                overflow_bucket_bits: u32::from(ov_bits[idx]),
                widths,
                page_bits: u32::from(parameters.page_bits),
                locator_page_bits: u32::from(parameters.locator_page_bits),
                gate_ranks: parameters.scheme.gate_ranks,
                entries: u64::from(entry_counts[idx]),
                locators,
            };
            open_writer(dest, &names[idx], shape)
        })
        .collect::<Result<Vec<_>, IndexError>>()?;
    let min_main = main_bits.iter().copied().min().unwrap_or(0);
    let main_slice_bits = choose_slice_bits(
        input.seeds.main_seed_count(),
        u32::from(min_main).min(MAIN_SLICE_BITS),
    );
    let written_main = fanout_sketch(
        ctx,
        (false, widths.main, main_slice_bits),
        &main_bits,
        &colors,
        &mut writers,
        None,
    )?;
    let mut filters: Vec<_> = ov_counts.iter().map(|&n| OverflowFilter::new(n)).collect();
    let any_ov = ov_bits.iter().any(|&b| b > 0);
    let min_ov = ov_bits
        .iter()
        .copied()
        .filter(|&b| b > 0)
        .min()
        .unwrap_or(0);
    let ov_slice_bits = if any_ov {
        choose_slice_bits(
            input.seeds.overflow_seed_count(),
            u32::from(min_ov).min(OVERFLOW_SLICE_BITS),
        )
    } else {
        0
    };
    let written_ov = if any_ov {
        fanout_sketch(
            ctx,
            (true, widths.overflow, ov_slice_bits),
            &ov_bits,
            &colors,
            &mut writers,
            Some(&mut filters),
        )?
    } else {
        vec![0; wave_len]
    };
    let mut color_totals = Vec::with_capacity(wave_len);
    for (idx, ((writer, mut color), filter)) in
        writers.iter_mut().zip(colors).zip(filters).enumerate()
    {
        color.drop_lookup();
        writer.finish_sketch_part(&filter, color.sets())?;
        color_totals.push(u64::from(entry_counts[idx]) + color.len() as u64);
    }
    if let Some(prefetch) = &input.prefetch {
        prefetch.clear_ready();
    }
    let mut records = Vec::with_capacity(wave_len);
    if locators {
        let local_spill = matches!(dest, ShardDestination::Local { .. }) && !input.is_s3();
        let spill_dir = local_spill.then(|| options.temporary_directory.clone());
        let per_budget = (COUNT_BUDGET / 2 / wave_len).max(16 << 20);
        let per_lone = LONE_BUDGET / wave_len;
        let mut set_counters: Vec<SetCounter> = (0..wave_len)
            .map(|_| SetCounter::with_seen(per_budget).with_lone(per_lone))
            .collect();
        let main_ram = if any_ov {
            REPLAY_RAM_CAP * 3 / 4
        } else {
            REPLAY_RAM_CAP
        };
        let mut main_replays: Vec<ReplayStore> = (0..wave_len)
            .map(|_| {
                ReplayStore::new(
                    1usize << main_slice_bits,
                    main_ram / wave_len,
                    spill_dir.clone(),
                )
            })
            .collect();
        if let Some(prefetch) = &input.prefetch {
            prefetch.set_max_chunks(prefetch_chunks(1, LOCATOR_PREFETCH_CHUNKS));
        }
        fanout_locators(
            ctx,
            (false, widths.main, main_slice_bits),
            &main_bits,
            (&mut set_counters, per_budget + per_lone),
            &mut main_replays,
        )?;
        if let Some(prefetch) = &input.prefetch {
            prefetch.clear_ready();
        }
        let mut ov_replays = if any_ov {
            let mut stores: Vec<ReplayStore> = (0..wave_len)
                .map(|_| {
                    ReplayStore::new(
                        1usize << ov_slice_bits,
                        (REPLAY_RAM_CAP / 4) / wave_len,
                        spill_dir.clone(),
                    )
                })
                .collect();
            fanout_locators(
                ctx,
                (true, widths.overflow, ov_slice_bits),
                &ov_bits,
                (&mut set_counters, per_budget + per_lone),
                &mut stores,
            )?;
            if let Some(prefetch) = &input.prefetch {
                prefetch.clear_ready();
            }
            Some(stores.into_iter())
        } else {
            None
        };
        for (idx, (((mut writer, prep), counter), main_replay)) in writers
            .into_iter()
            .zip(prepared)
            .zip(set_counters)
            .zip(main_replays)
            .enumerate()
        {
            let ov_replay = ov_replays.as_mut().and_then(Iterator::next);
            let postings = counter.finish();
            writer.write_postings(&postings)?;
            let active_one = build_active_inputs(shards, wave_parts[idx].sources);
            let tier = MergeTier {
                overflow: false,
                key_bits: widths.main,
                bucket_bits: u32::from(main_bits[idx]),
                slice_bits: main_slice_bits,
            };
            stream_replay(
                &active_one,
                tier,
                &postings,
                &main_replay,
                &mut writer,
                pool,
            )?;
            drop(main_replay);
            if let Some(replay) = ov_replay
                && ov_bits[idx] > 0
            {
                let ov_tier = MergeTier {
                    overflow: true,
                    key_bits: widths.overflow,
                    bucket_bits: u32::from(ov_bits[idx]),
                    slice_bits: ov_slice_bits,
                };
                stream_replay(&active_one, ov_tier, &postings, &replay, &mut writer, pool)?;
            }
            drop(postings);
            let manifest = finish_manifest(
                writer,
                prep,
                shards,
                wave_parts[idx].sources,
                parameters,
                main_bits[idx],
                written_main[idx] + written_ov[idx],
                color_totals[idx],
            )?;
            records.push(shard_record(&wave_parts[idx], &names[idx], &manifest)?);
        }
    } else {
        for (idx, (writer, prep)) in writers.into_iter().zip(prepared).enumerate() {
            let manifest = finish_manifest(
                writer,
                prep,
                shards,
                wave_parts[idx].sources,
                parameters,
                main_bits[idx],
                written_main[idx] + written_ov[idx],
                color_totals[idx],
            )?;
            records.push(shard_record(&wave_parts[idx], &names[idx], &manifest)?);
        }
    }
    drop(pinned);
    if is_last {
        input.drop_pinned_colors();
    }
    if let Some(prefetch) = &input.prefetch {
        prefetch.clear_ready();
    }
    Ok(records)
}

/// Splits sorted input `entries` into contiguous per-output runs for one fan-out wave.
fn partition_runs(
    entries: &[u32],
    entry_owner: &[(u16, u32)],
    mapped: &mut Vec<u32>,
    mut visit: impl FnMut(usize, Range<usize>, &[u32]) -> Result<(), IndexError>,
) -> Result<(), IndexError> {
    let (mut cur_owner, mut run_start) = (NO_OWNER, 0usize);
    mapped.clear();
    for (rank, &entry) in entries.iter().enumerate() {
        let (owner, new_id) = entry_owner
            .get(entry as usize)
            .copied()
            .unwrap_or((NO_OWNER, 0));
        if owner != cur_owner {
            if cur_owner != NO_OWNER {
                visit(cur_owner as usize, run_start..rank, mapped)?;
                mapped.clear();
            }
            (cur_owner, run_start) = (owner, rank);
        }
        if owner != NO_OWNER {
            mapped.push(new_id);
        }
    }
    if cur_owner != NO_OWNER {
        visit(cur_owner as usize, run_start..entries.len(), mapped)?;
    }
    Ok(())
}

/// Streams every seed `(key, raw_entries)` of `ctx.input` inside `key_range` in ascending key
/// order, optionally recording `(bucket, place_start, place_end)` spans for locator reads.
fn visit_fanout_seeds(
    ctx: FanoutCtx<'_>,
    overflow: bool,
    key_range: RangeInclusive<u64>,
    mut spans: Option<&mut Vec<(u32, u32, u32)>>,
    mut visit: impl FnMut(u64, &[u32]) -> Result<(), IndexError>,
) -> Result<(), IndexError> {
    let bucket_bits = if overflow {
        ctx.input.seeds.overflow_bucket_bits()
    } else {
        ctx.input.seeds.bucket_bits()
    };
    if bucket_bits == 0 || key_range.is_empty() {
        return Ok(());
    }
    let check_bits = ctx.input.seeds.widths().bits(overflow) - bucket_bits;
    let first = (key_range.start() >> check_bits) as u32;
    let last = (key_range.end() >> check_bits) as u32;
    let buckets: Vec<u32> = (first..=last).collect();
    let singletons = ctx.input.seeds.entry_count();
    let record_spans = spans.is_some();
    let read_all = |on_bucket: &mut dyn FnMut(
        u32,
        super::buckets::SketchBucket<'_>,
    ) -> Result<(), IndexError>| {
        if overflow {
            ctx.input
                .seeds
                .read_overflow_sketch_buckets(&buckets, on_bucket)
        } else {
            ctx.input.seeds.read_sketch_buckets(&buckets, on_bucket)
        }
    };
    if let Some(pinned) = ctx.pinned {
        let mut decoded = Vec::new();
        read_all(&mut |bucket, part| {
            let prefix = u64::from(bucket) << check_bits;
            let (mut err, mut span_start, mut span_end) = (None, None, 0u32);
            part.for_each_seed(|place, check, color_id| {
                if err.is_some() {
                    return;
                }
                let key = prefix | check;
                if !key_range.contains(&key) {
                    return;
                }
                if record_spans {
                    span_start.get_or_insert(place);
                    span_end = place + 1;
                }
                let entries: &[u32] = if u64::from(color_id) < singletons {
                    std::slice::from_ref(&color_id)
                } else {
                    decoded.clear();
                    if let Err(error) = pinned.decode_into(ColorSetId(color_id), &mut decoded) {
                        err = Some(error);
                        return;
                    }
                    &decoded
                };
                if let Err(error) = visit(key, entries) {
                    err = Some(error);
                }
            });
            if let (Some(out_spans), Some(start)) = (spans.as_deref_mut(), span_start) {
                out_spans.push((bucket, start, span_end));
            }
            err.map_or(Ok(()), Err)
        })
    } else {
        let mut raw_seeds: Vec<(u64, ColorSetId)> = Vec::new();
        read_all(&mut |bucket, part| {
            let prefix = u64::from(bucket) << check_bits;
            let (mut span_start, mut span_end) = (None, 0u32);
            part.for_each_seed(|place, check, color_id| {
                let key = prefix | check;
                if key_range.contains(&key) {
                    raw_seeds.push((key, ColorSetId(color_id)));
                    if record_spans {
                        span_start.get_or_insert(place);
                        span_end = place + 1;
                    }
                }
            });
            if let (Some(out_spans), Some(start)) = (spans.as_deref_mut(), span_start) {
                out_spans.push((bucket, start, span_end));
            }
            Ok(())
        })?;
        if raw_seeds.is_empty() {
            return Ok(());
        }
        let shared =
            (raw_seeds.iter().map(|seed| seed.1)).filter(|id| u64::from(id.0) >= singletons);
        let sets = ctx.input.seeds.read_color_sets(shared)?;
        for &(key, id) in &raw_seeds {
            let entries = if u64::from(id.0) < singletons {
                std::slice::from_ref(&id.0)
            } else {
                sets.entries(id)
                    .ok_or_else(|| IndexError::format("missing color set in input shard"))?
            };
            visit(key, entries)?;
        }
        Ok(())
    }
}

fn fanout_count(
    ctx: FanoutCtx<'_>,
    tier: MergeTier,
    entry_counts: &[u32],
    counters: &[ColorCounter],
) -> Result<Vec<u64>, IndexError> {
    let wave_len = counters.len();
    let totals: Vec<AtomicU64> = (0..wave_len).map(|_| AtomicU64::new(0)).collect();
    run_sliding_slices(
        1usize << tier.slice_bits,
        ctx.workers,
        ctx.window,
        |slice| {
            let mut locals: Vec<_> = (0..wave_len)
                .map(|_| LocalColorCounter::default())
                .collect();
            let (mut seeds, mut mapped, mut encoded) =
                (vec![0u64; wave_len], Vec::new(), Vec::new());
            visit_fanout_seeds(ctx, tier.overflow, tier.keys(slice), None, |_, entries| {
                partition_runs(entries, ctx.entry_owner, &mut mapped, |out, _, members| {
                    seeds[out] += 1;
                    locals[out].count(members, entry_counts[out], &mut encoded)
                })
            })?;
            for (out, (local, count)) in locals.into_iter().zip(seeds).enumerate() {
                if count > 0 {
                    totals[out].fetch_add(count, Ordering::Relaxed);
                    counters[out].merge_local(local);
                }
            }
            Ok(())
        },
        |_| 0,
        |_, ()| Ok(()),
    )?;
    Ok(totals.iter().map(|c| c.load(Ordering::Relaxed)).collect())
}

#[derive(Default)]
struct SketchBuf {
    cur: Option<usize>,
    seeds: Vec<(u64, u32)>,
    keys: Vec<u64>,
    done: Vec<EncodedSketchBucket>,
}

impl SketchBuf {
    fn flush(&mut self, check_bits: u32, widths: &mut Vec<u32>) {
        let Some(bucket) = self.cur.take() else {
            return;
        };
        if self.seeds.is_empty() {
            return;
        }
        let mut sketch = Vec::new();
        encode_sketch_bucket(&self.seeds, check_bits, &mut sketch, widths);
        self.done.push(EncodedSketchBucket {
            bucket,
            seeds: self.seeds.len() as u64,
            sketch,
            keys: std::mem::take(&mut self.keys),
        });
        self.seeds.clear();
    }
}

fn fanout_sketch(
    ctx: FanoutCtx<'_>,
    (overflow, key_bits, slice_bits): (bool, u32, u32),
    out_bits: &[u8],
    colors: &[ColorTable],
    writers: &mut [StreamingSeedWriter],
    mut filters: Option<&mut [OverflowFilter]>,
) -> Result<Vec<u64>, IndexError> {
    let wave_len = writers.len();
    let check_bits: Vec<u32> = (out_bits.iter())
        .map(|&b| if b == 0 { 0 } else { key_bits - u32::from(b) })
        .collect();
    let check_masks: Vec<u64> = (check_bits.iter())
        .map(|&bits| if bits == 0 { 0 } else { (1u64 << bits) - 1 })
        .collect();
    let mut written = vec![0u64; wave_len];
    run_sliding_slices(
        1usize << slice_bits,
        ctx.workers,
        ctx.window,
        |slice| {
            let mut bufs: Vec<SketchBuf> = (0..wave_len).map(|_| SketchBuf::default()).collect();
            let (mut mapped, mut set_bytes, mut widths) = (Vec::new(), Vec::new(), Vec::new());
            let keys = slice_keys(slice, slice_bits, key_bits);
            visit_fanout_seeds(ctx, overflow, keys, None, |key, entries| {
                partition_runs(entries, ctx.entry_owner, &mut mapped, |out, _, members| {
                    if out_bits[out] == 0 {
                        return Ok(());
                    }
                    let bucket = (key >> check_bits[out]) as usize;
                    if bufs[out].cur.is_some_and(|prev| prev != bucket) {
                        bufs[out].flush(check_bits[out], &mut widths);
                    }
                    bufs[out].cur = Some(bucket);
                    let id = colors[out].id_of(members, &mut set_bytes)?;
                    bufs[out].seeds.push((key & check_masks[out], id));
                    if overflow {
                        bufs[out].keys.push(key);
                    }
                    Ok(())
                })
            })?;
            Ok(bufs
                .into_iter()
                .enumerate()
                .map(|(out, mut buf)| {
                    buf.flush(check_bits[out], &mut widths);
                    buf.done
                })
                .collect::<Vec<_>>())
        },
        |per_out| {
            per_out
                .iter()
                .flat_map(|buckets| buckets.iter())
                .map(|b| b.sketch.capacity() + b.keys.capacity() * size_of::<u64>())
                .sum()
        },
        |_, per_out| {
            for (out, buckets) in per_out.into_iter().enumerate() {
                for bucket in buckets {
                    if let Some(filters) = filters.as_deref_mut() {
                        for &key in &bucket.keys {
                            filters[out].insert(key);
                        }
                        writers[out].push_overflow_sketch(bucket.bucket, &bucket.sketch)?;
                    } else {
                        writers[out].push_sketch_bucket(bucket.bucket, &bucket.sketch)?;
                    }
                    written[out] += bucket.seeds;
                }
            }
            Ok(())
        },
    )?;
    Ok(written)
}

#[derive(Default)]
struct LocBuf {
    cur: Option<usize>,
    pairs: Vec<u32>,
    locs: Vec<u32>,
    vals: Vec<u32>,
    raw: Vec<u8>,
}

impl LocBuf {
    fn flush(&mut self, scratch: &mut (Vec<u32>, Vec<u8>), counter: &mut SetCounter) {
        let Some(bucket) = self.cur.take() else {
            return;
        };
        if self.pairs.is_empty() {
            return;
        }
        append_replay(
            bucket,
            (&self.pairs, &self.locs, &self.vals),
            scratch,
            &mut self.raw,
            |posting| counter.add(posting, 1),
        );
        self.pairs.clear();
        self.locs.clear();
        self.vals.clear();
    }
}

fn fanout_locators(
    ctx: FanoutCtx<'_>,
    (overflow, key_bits, slice_bits): (bool, u32, u32),
    out_bits: &[u8],
    (counters, per_budget): (&mut [SetCounter], usize),
    replays: &mut [ReplayStore],
) -> Result<(), IndexError> {
    let wave_len = counters.len();
    let check_bits: Vec<u32> = (out_bits.iter())
        .map(|&b| if b == 0 { 0 } else { key_bits - u32::from(b) })
        .collect();
    run_sliding_slices(
        1usize << slice_bits,
        ctx.workers,
        ctx.window,
        |slice| {
            let (mut spans, mut seed_offsets) = (Vec::new(), vec![0usize]);
            let (mut seed_hits, mut mapped) = (Vec::<(u16, u32, u32, u32)>::new(), Vec::new());
            let keys = slice_keys(slice, slice_bits, key_bits);
            visit_fanout_seeds(ctx, overflow, keys, Some(&mut spans), |key, entries| {
                partition_runs(entries, ctx.entry_owner, &mut mapped, |out, ranks, _| {
                    if out_bits[out] == 0 {
                        return Ok(());
                    }
                    let bucket = (key >> check_bits[out]) as u32;
                    seed_hits.push((out as u16, bucket, ranks.start as u32, ranks.end as u32));
                    Ok(())
                })?;
                seed_offsets.push(seed_hits.len());
                Ok(())
            })?;
            // A slice counts all of its postings: they lie in its replay bytes anyway.
            let mut counted: Vec<_> = (0..wave_len).map(|_| SetCounter::new(per_budget)).collect();
            if seed_hits.is_empty() {
                return Ok((counted, vec![(Vec::new(), 0); wave_len]));
            }
            let loc = read_locator_spans(&ctx.input.seeds, overflow, &spans)?;
            let num_seeds = seed_offsets.len() - 1;
            if loc.seed_pairs.len() != num_seeds {
                return Err(IndexError::format("seeds locator seed count mismatch"));
            }
            let mut bufs: Vec<LocBuf> = (0..wave_len).map(|_| LocBuf::default()).collect();
            let mut scratch = (Vec::new(), Vec::new());
            let mut pair_base = 0usize;
            for seed in 0..num_seeds {
                let total_pairs = loc.seed_pairs[seed] as usize;
                for &(out_idx, bucket, r_start, r_end) in
                    &seed_hits[seed_offsets[seed]..seed_offsets[seed + 1]]
                {
                    if (r_end as usize) > total_pairs {
                        return Err(IndexError::format("seeds locator pair count mismatch"));
                    }
                    let (out, bucket) = (out_idx as usize, bucket as usize);
                    if bufs[out].cur.is_some_and(|prev| prev != bucket) {
                        bufs[out].flush(&mut scratch, &mut counted[out]);
                    }
                    bufs[out].cur = Some(bucket);
                    bufs[out].pairs.push(r_end - r_start);
                    for p in (pair_base + r_start as usize)..(pair_base + r_end as usize) {
                        let range = loc.loc_pair_offsets[p]..loc.loc_pair_offsets[p + 1];
                        bufs[out].locs.push((range.end - range.start) as u32);
                        bufs[out].vals.extend_from_slice(&loc.loc_values[range]);
                    }
                }
                pair_base += total_pairs;
            }
            let compressed = (bufs.into_iter().enumerate())
                .map(|(out, mut buf)| {
                    buf.flush(&mut scratch, &mut counted[out]);
                    if buf.raw.is_empty() {
                        Ok((Vec::new(), 0))
                    } else {
                        Ok((compress_replay(&buf.raw)?, buf.raw.len()))
                    }
                })
                .collect::<Result<Vec<_>, IndexError>>()?;
            Ok((counted, compressed))
        },
        |(counted, compressed)| {
            let c_bytes: usize = counted.iter().map(SetCounter::held_bytes).sum();
            let r_bytes: usize = compressed.iter().map(|(bytes, _)| bytes.capacity()).sum();
            c_bytes + r_bytes
        },
        |slice, (counted, compressed)| {
            for (out, (sub, (bytes, raw_len))) in counted.into_iter().zip(compressed).enumerate() {
                counters[out].merge(&sub);
                replays[out].store(slice, bytes, raw_len)?;
            }
            Ok(())
        },
    )
}

/// Drops the pinned color sets of the inputs of `active` that `release` picks, also in `shards`.
fn release_pins<'a>(
    shards: &[InputShard],
    active: &mut [ActiveInput<'a>],
    release: impl Fn(&ActiveInput<'a>) -> bool,
) {
    for input in active.iter_mut().filter(|input| release(input)) {
        input.pinned_colors = None;
        shards[input.shard].drop_pinned_colors();
    }
}

/// The order of an output shard: its entries keep their input order and the kept members of each
/// input cluster; none when no input has an order.
fn composed_order(shards: &[InputShard], part: &[EntrySource]) -> Option<OrderPlan> {
    let plans: Vec<Option<&OrderPlan>> = (shards.iter())
        .map(|shard| shard.manifest.order.as_ref())
        .collect();
    let sources: Vec<(usize, u32)> = (part.iter())
        .map(|source| (source.shard, source.entry))
        .collect();
    (plans.iter().any(Option::is_some)).then(|| OrderPlan::compose(&plans, &sources))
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
                shard,
                seeds: &input.seeds,
                prefetch: input.prefetch.as_deref(),
                pinned_colors: input.pinned_colors(),
                is_s3: input.is_s3(),
                new_entries,
                keep_all,
                entry_offset: first_new,
            });
        }
    }
    active
}

/// Target seeds per streaming merge slice (~256k seeds) so locator slices span >= ~512 KiB
/// and avoid 64 KiB page-boundary re-reads while multi-billion-seed shards stay bounded.
const SEEDS_PER_SLICE: u64 = 262_144;

fn choose_slice_bits(estimated_seeds: u64, max_bits: u32) -> u32 {
    if max_bits == 0 || estimated_seeds < SEEDS_PER_SLICE {
        return 0;
    }
    (estimated_seeds / SEEDS_PER_SLICE)
        .next_power_of_two()
        .trailing_zeros()
        .min(max_bits)
}

fn slice_plan(active: &[ActiveInput<'_>], threads: usize) -> (usize, usize) {
    slice_plan_for(active.iter().any(|input| input.is_s3), threads)
}

fn slice_plan_for(is_s3: bool, threads: usize) -> (usize, usize) {
    if is_s3 {
        let workers = threads.clamp(1, S3_MAX_WORKERS);
        let window = if workers == 1 {
            1
        } else {
            (workers + 4).min(S3_MAX_WINDOW)
        };
        (workers, window)
    } else {
        let workers = threads.clamp(1, LOCAL_SLICE_WINDOW);
        let window = if workers == 1 {
            1
        } else {
            LOCAL_SLICE_WINDOW.max(workers)
        };
        (workers, window)
    }
}

/// Reads one slice across `active` in original input order. Single-slice tiers read inputs in
/// parallel on `single_pool`; multi-slice tiers stagger `(slice + step) % len` without nested
/// Rayon joins so OS slice workers hit distinct S3 inputs concurrently.
fn read_active_slices<S: Send>(
    active: &[ActiveInput<'_>],
    slice: usize,
    single_pool: Option<&rayon::ThreadPool>,
    read: impl Fn(&ActiveInput<'_>) -> Result<S, IndexError> + Sync + Send,
) -> Result<Vec<S>, IndexError> {
    let count = active.len();
    if count == 0 {
        return Ok(Vec::new());
    }
    if let Some(pool) = single_pool
        && count > 1
        && pool.current_num_threads() > 1
    {
        return pool.install(|| active.par_iter().map(read).collect());
    }
    let mut out: Vec<Option<S>> = (0..count).map(|_| None).collect();
    let start = slice % count;
    for step in 0..count {
        let idx = (start + step) % count;
        out[idx] = Some(read(&active[idx])?);
    }
    Ok(out.into_iter().map(Option::unwrap).collect())
}

struct FrontierState {
    next_slice: usize,
    floor: usize,
    ready_bytes: usize,
    stopped: bool,
}

struct StopGuard<'a> {
    frontier: &'a (Mutex<FrontierState>, Condvar),
    armed: bool,
}

impl<'a> StopGuard<'a> {
    fn new(frontier: &'a (Mutex<FrontierState>, Condvar)) -> Self {
        Self {
            frontier,
            armed: true,
        }
    }

    fn disarm(&mut self) {
        self.armed = false;
    }
}

impl Drop for StopGuard<'_> {
    fn drop(&mut self) {
        if self.armed {
            let mut state = lock(&self.frontier.0);
            state.stopped = true;
            self.frontier.1.notify_all();
        }
    }
}

/// Runs `0..slices` across `workers` dedicated OS threads bounded by both `window` slices and
/// `SLICE_MEMORY_CAP` queued bytes ahead of `next_consume`, calling `consume` in ascending order.
fn run_sliding_slices<T: Send>(
    slices: usize,
    workers: usize,
    window: usize,
    produce: impl Fn(usize) -> Result<T, IndexError> + Sync,
    size_of: impl Fn(&T) -> usize + Sync,
    mut consume: impl FnMut(usize, T) -> Result<(), IndexError> + Send,
) -> Result<(), IndexError> {
    if slices == 0 {
        return Ok(());
    }
    let workers = workers.min(slices).max(1);
    let window = window.max(workers).min(slices);
    if workers <= 1 {
        for slice in 0..slices {
            let item = produce(slice)?;
            consume(slice, item)?;
        }
        return Ok(());
    }
    let frontier = (
        Mutex::new(FrontierState {
            next_slice: 0,
            floor: 0,
            ready_bytes: 0,
            stopped: false,
        }),
        Condvar::new(),
    );
    let (tx, rx) = std::sync::mpsc::channel::<(usize, usize, Result<T, IndexError>)>();
    std::thread::scope(|scope| {
        let frontier_ref = &frontier;
        let produce_ref = &produce;
        let size_ref = &size_of;
        let consumer = scope.spawn(move || {
            let mut stop_guard = StopGuard::new(frontier_ref);
            let mut next_consume = 0usize;
            let mut ready: BTreeMap<usize, (T, usize)> = BTreeMap::new();
            let mut first_err: Option<IndexError> = None;
            while next_consume < slices {
                let Ok((slice, item_bytes, res)) = rx.recv() else {
                    break;
                };
                match res {
                    Ok(item) => {
                        if first_err.is_none() {
                            ready.insert(slice, (item, item_bytes));
                            while let Some((ordered, ordered_bytes)) = ready.remove(&next_consume) {
                                if let Err(err) = consume(next_consume, ordered) {
                                    first_err = Some(err);
                                    let mut state = lock(&frontier_ref.0);
                                    state.ready_bytes =
                                        state.ready_bytes.saturating_sub(ordered_bytes);
                                    state.stopped = true;
                                    frontier_ref.1.notify_all();
                                    break;
                                }
                                next_consume += 1;
                                let mut state = lock(&frontier_ref.0);
                                state.floor = next_consume;
                                state.ready_bytes = state.ready_bytes.saturating_sub(ordered_bytes);
                                frontier_ref.1.notify_all();
                            }
                            if first_err.is_some() {
                                break;
                            }
                        }
                    }
                    Err(err) => {
                        if first_err.is_none() {
                            first_err = Some(err);
                        }
                        let mut state = lock(&frontier_ref.0);
                        state.stopped = true;
                        frontier_ref.1.notify_all();
                        break;
                    }
                }
            }
            if first_err.is_none() {
                stop_guard.disarm();
            }
            first_err
        });
        let mut drivers = Vec::with_capacity(workers);
        for _ in 0..workers {
            let tx = tx.clone();
            drivers.push(scope.spawn(move || {
                let mut stop_guard = StopGuard::new(frontier_ref);
                loop {
                    let slice = {
                        let mut state = lock(&frontier_ref.0);
                        loop {
                            if state.stopped || state.next_slice >= slices {
                                break None;
                            }
                            if state.next_slice == state.floor
                                || (state.next_slice < state.floor + window
                                    && state.ready_bytes < SLICE_MEMORY_CAP)
                            {
                                let s = state.next_slice;
                                state.next_slice += 1;
                                break Some(s);
                            }
                            state = frontier_ref
                                .1
                                .wait(state)
                                .unwrap_or_else(std::sync::PoisonError::into_inner);
                        }
                    };
                    let Some(slice) = slice else {
                        break;
                    };
                    let res = produce_ref(slice);
                    let item_bytes = match &res {
                        Ok(item) => {
                            let bytes = size_ref(item);
                            let mut state = lock(&frontier_ref.0);
                            state.ready_bytes = state.ready_bytes.saturating_add(bytes);
                            bytes
                        }
                        Err(_) => {
                            let mut state = lock(&frontier_ref.0);
                            state.stopped = true;
                            frontier_ref.1.notify_all();
                            0
                        }
                    };
                    if tx.send((slice, item_bytes, res)).is_err() {
                        break;
                    }
                }
                stop_guard.disarm();
            }));
        }
        drop(tx);
        let mut driver_panic = None;
        for driver in drivers {
            if let Err(panic) = driver.join()
                && driver_panic.is_none()
            {
                driver_panic = Some(panic);
            }
        }
        let consumer_result = consumer.join();
        if let Some(panic) = driver_panic {
            std::panic::resume_unwind(panic);
        }
        let err = consumer_result.unwrap_or_else(|panic| std::panic::resume_unwind(panic));
        match err {
            Some(e) => Err(e),
            None => Ok(()),
        }
    })
}

/// The output scheme fixes the key width even when a slice has no active inputs.
#[derive(Clone, Copy)]
struct MergeTier {
    overflow: bool,
    key_bits: u32,
    bucket_bits: u32,
    slice_bits: u32,
}

impl MergeTier {
    fn new(overflow: bool, widths: KeyWidths, seeds: u64, bucket_bits: u32) -> Self {
        let limit = if overflow {
            OVERFLOW_SLICE_BITS
        } else {
            MAIN_SLICE_BITS
        };
        Self {
            overflow,
            key_bits: widths.bits(overflow),
            bucket_bits,
            slice_bits: choose_slice_bits(seeds, bucket_bits.min(limit)),
        }
    }

    fn keys(self, slice: usize) -> RangeInclusive<u64> {
        slice_keys(slice, self.slice_bits, self.key_bits)
    }
}

/// Count distinct seeds and rank shared color sets across both tiers.
fn count_and_rank(
    active: &[ActiveInput<'_>],
    widths: KeyWidths,
    base_id: u32,
    pool: &rayon::ThreadPool,
) -> Result<(ColorTable, u64, u64), IndexError> {
    let counter = ColorCounter::new();
    let main_seeds = AtomicU64::new(0);
    let overflow_seeds = AtomicU64::new(0);
    let max_main_bits = active
        .iter()
        .map(|input| input.seeds.bucket_bits())
        .max()
        .unwrap_or(0);
    let est_main: u64 = active
        .iter()
        .map(|input| input.seeds.main_seed_count())
        .sum();
    let main = MergeTier::new(false, widths, est_main, max_main_bits);
    count_tier(active, main, &main_seeds, &counter, base_id, pool)?;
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
        let overflow = MergeTier::new(true, widths, est_ov, max_ov_bits);
        count_tier(active, overflow, &overflow_seeds, &counter, base_id, pool)?;
    }
    for input in active {
        input.clear_prefetch();
    }
    let colors = pool.install(|| counter.finish(base_id))?;
    Ok((
        colors,
        main_seeds.load(Ordering::Relaxed),
        overflow_seeds.load(Ordering::Relaxed),
    ))
}

fn count_tier(
    active: &[ActiveInput<'_>],
    tier: MergeTier,
    seed_counter: &AtomicU64,
    counter: &ColorCounter,
    entries: u32,
    pool: &rayon::ThreadPool,
) -> Result<(), IndexError> {
    let slices = 1usize << tier.slice_bits;
    let (workers, window) = slice_plan(active, pool.current_num_threads());
    let single_pool = (slices == 1).then_some(pool);
    run_sliding_slices(
        slices,
        workers,
        window,
        |slice| {
            let keys = tier.keys(slice);
            let inputs = read_active_slices(active, slice, single_pool, |input| {
                read_sketch_slice(input, tier.overflow, keys.clone(), false)
            })?;
            let mut local = LocalColorCounter::default();
            let mut encoded = Vec::new();
            let mut merged_entries = Vec::new();
            let mut seeds = 0u64;
            let slices: Vec<_> = inputs.iter().map(|input| input.keys.as_slice()).collect();
            merge_key_slices(&slices, |_, members| {
                seeds += 1;
                let members = merge_entries(&inputs, members, &mut merged_entries);
                local.count(members, entries, &mut encoded)
            })?;
            seed_counter.fetch_add(seeds, Ordering::Relaxed);
            counter.merge_local(local);
            Ok(())
        },
        |_| 0,
        |_, ()| Ok(()),
    )
}

/// Stream the sketch buckets in order, inserting overflow keys into the filter and optionally
/// recording per-slice 2-bit origin masks for two-input `keep_all` locator merging.
fn stream_sketch(
    active: &[ActiveInput<'_>],
    tier: MergeTier,
    colors: &ColorTable,
    writer: &mut StreamingSeedWriter,
    mut filter: Option<&mut OverflowFilter>,
    mut plan: Option<&mut TwoWayPlan>,
    pool: &rayon::ThreadPool,
) -> Result<u64, IndexError> {
    let slices = 1usize << tier.slice_bits;
    let (workers, window) = slice_plan(active, pool.current_num_threads());
    let single_pool = (slices == 1).then_some(pool);
    let record_plan = plan.is_some();
    let mut total_seeds = 0u64;
    run_sliding_slices(
        slices,
        workers,
        window,
        |slice| encode_sketch_slice(active, tier, slice, colors, record_plan, single_pool),
        |(buckets, slice_plan)| {
            let bucket_bytes: usize = buckets
                .iter()
                .map(|b| b.sketch.capacity() + b.keys.capacity() * size_of::<u64>())
                .sum();
            bucket_bytes + slice_plan.as_ref().map_or(0, SlicePlan::heap_bytes)
        },
        |slice, (buckets, slice_plan)| {
            if let (Some(plan), Some(slice_plan)) = (plan.as_mut(), slice_plan) {
                *lock(&plan.slices[slice]) = Some(slice_plan);
            }
            for bucket in buckets {
                if let Some(filter) = &mut filter {
                    for &key in &bucket.keys {
                        filter.insert(key);
                    }
                    writer.push_overflow_sketch(bucket.bucket, &bucket.sketch)?;
                } else {
                    writer.push_sketch_bucket(bucket.bucket, &bucket.sketch)?;
                }
                total_seeds += bucket.seeds;
            }
            Ok(())
        },
    )?;
    Ok(total_seeds)
}

/// Counts the postings of the merged seeds of a tier into `counter`, slice by slice in key
/// order, so that its budget keeps the same postings for every thread count.
#[cfg(test)]
fn count_postings(
    active: &[ActiveInput<'_>],
    tier: MergeTier,
    (counter, budget): (&mut SetCounter, usize),
    pool: &rayon::ThreadPool,
) -> Result<(), IndexError> {
    count_and_replay(active, tier, (counter, budget), None, None, pool)
}

/// Single-pass locator decode: counts postings into `counter` and optionally stores compact
/// zstd-compressed replay chunks so Pass 2B-2 skips input reads and `encode_posting`.
fn count_and_replay(
    active: &[ActiveInput<'_>],
    tier: MergeTier,
    (counter, budget): (&mut SetCounter, usize),
    plan: Option<&TwoWayPlan>,
    mut replay: Option<&mut ReplayStore>,
    pool: &rayon::ThreadPool,
) -> Result<(), IndexError> {
    let slices = 1usize << tier.slice_bits;
    let (workers, window) = slice_plan(active, pool.current_num_threads());
    let single_pool = (slices == 1).then_some(pool);
    let keep_replay = replay.is_some();
    run_sliding_slices(
        slices,
        workers,
        window,
        |slice| {
            // A slice counts all of its postings: they lie in its replay bytes anyway.
            let mut counted = SetCounter::new(budget);
            let mut scratch = (Vec::new(), Vec::new());
            let mut raw = Vec::new();
            let on_bucket = |bucket: usize, lists: (&[u32], &[u32], &[u32])| {
                if keep_replay {
                    append_replay(bucket, lists, &mut scratch, &mut raw, |posting| {
                        counted.add(posting, 1);
                    });
                } else {
                    each_posting(lists, &mut scratch, |_, posting| counted.add(posting, 1));
                }
            };
            if let Some(plan) = plan {
                merge_two_way(active, tier.overflow, plan, slice, single_pool, on_bucket)?;
            } else {
                merge_locator_slice(active, tier, slice, single_pool, on_bucket)?;
            }
            let (compressed, raw_len) = if keep_replay && !raw.is_empty() {
                (compress_replay(&raw)?, raw.len())
            } else {
                (Vec::new(), 0)
            };
            Ok((counted, compressed, raw_len))
        },
        |(counted, compressed, _)| counted.held_bytes() + compressed.capacity(),
        |slice, (counted, compressed, raw_len)| {
            counter.merge(&counted);
            if let Some(store) = replay.as_mut() {
                store.store(slice, compressed, raw_len)?;
            }
            Ok(())
        },
    )
}

/// Appends one merged locator bucket to `out`, encoding each complex posting once and calling
/// `on_posting` with its bytes.
fn append_replay(
    bucket: usize,
    (seed_pairs, pair_locations, values): (&[u32], &[u32], &[u32]),
    (deltas, bytes): &mut (Vec<u32>, Vec<u8>),
    out: &mut Vec<u8>,
    mut on_posting: impl FnMut(&[u8]),
) {
    let mut var = [0u8; 5];
    let push_u32 = |out: &mut Vec<u8>, value: u32, var: &mut [u8; 5]| {
        let used = value.encode_var(var);
        out.extend_from_slice(&var[..used]);
    };
    push_u32(out, bucket as u32, &mut var);
    push_u32(out, seed_pairs.len() as u32, &mut var);
    let (mut pair, mut at) = (0usize, 0usize);
    for &count in seed_pairs {
        let lengths = &pair_locations[pair..pair + count as usize];
        let length = lengths.iter().sum::<u32>() as usize;
        if count == 1 && length == 1 {
            out.push(0);
            push_u32(out, values[at], &mut var);
        } else {
            bytes.clear();
            encode_posting(lengths, &values[at..at + length], deltas, bytes);
            on_posting(bytes);
            push_u32(out, bytes.len() as u32, &mut var);
            out.extend_from_slice(bytes);
        }
        (pair, at) = (pair + count as usize, at + length);
    }
}

/// Calls `visit(seed, posting)` for each seed of a bucket's lists that is not simple: of more
/// than one pair or bin.
fn each_posting(
    (seed_pairs, pair_locations, values): (&[u32], &[u32], &[u32]),
    (deltas, bytes): &mut (Vec<u32>, Vec<u8>),
    mut visit: impl FnMut(usize, &[u8]),
) {
    let (mut pair, mut at) = (0usize, 0usize);
    for (seed, &count) in seed_pairs.iter().enumerate() {
        let lengths = &pair_locations[pair..pair + count as usize];
        let length = lengths.iter().sum::<u32>() as usize;
        if count > 1 || length > 1 {
            bytes.clear();
            encode_posting(lengths, &values[at..at + length], deltas, bytes);
            visit(seed, bytes);
        }
        (pair, at) = (pair + count as usize, at + length);
    }
}

/// Streams encoded locator buckets from `replay` (falling back to live merge only on overflowed
/// S3 slices past `REPLAY_RAM_CAP`).
fn stream_replay(
    active: &[ActiveInput<'_>],
    tier: MergeTier,
    postings: &SetTable,
    replay: &ReplayStore,
    writer: &mut StreamingSeedWriter,
    pool: &rayon::ThreadPool,
) -> Result<(), IndexError> {
    let slices = 1usize << tier.slice_bits;
    let (workers, window) = slice_plan(active, pool.current_num_threads());
    let single_pool = (slices == 1).then_some(pool);
    run_sliding_slices(
        slices,
        workers,
        window,
        |slice| match replay.take_raw(slice)? {
            Some(raw) => encode_replay_slice(&raw, postings),
            None => encode_locator_slice(active, tier, slice, postings, single_pool),
        },
        |buckets| buckets.iter().map(|b| b.locators.capacity()).sum(),
        |_, buckets| {
            for bucket in buckets {
                let (locators, locations) = (&bucket.locators, bucket.locations);
                if tier.overflow {
                    writer.push_overflow_locator(bucket.bucket, locators, locations)?;
                } else {
                    writer.push_locator_bucket(bucket.bucket, locators, locations)?;
                }
            }
            Ok(())
        },
    )
}

fn encode_replay_slice(
    raw: &[u8],
    postings: &SetTable,
) -> Result<Vec<EncodedLocatorBucket>, IndexError> {
    if raw.is_empty() {
        return Ok(Vec::new());
    }
    let corrupt = || IndexError::format("corrupt locator replay stream");
    let mut encoded = Vec::new();
    let (mut widths, mut ids) = (Vec::new(), Vec::new());
    let (mut seed_pairs, mut pair_locations, mut values) = (Vec::new(), Vec::new(), Vec::new());
    let mut joined = Vec::new();
    let has_postings = !postings.is_empty();
    let mut at = 0usize;
    while at < raw.len() {
        let (bucket, used) = u32::decode_var(&raw[at..]).ok_or_else(corrupt)?;
        at += used;
        let (num_seeds, used) = u32::decode_var(&raw[at..]).ok_or_else(corrupt)?;
        at += used;
        seed_pairs.clear();
        pair_locations.clear();
        values.clear();
        ids.clear();
        for _ in 0..num_seeds {
            let (tag, used) = u32::decode_var(&raw[at..]).ok_or_else(corrupt)?;
            at += used;
            if tag == 0 {
                let (bin, used) = u32::decode_var(&raw[at..]).ok_or_else(corrupt)?;
                at += used;
                seed_pairs.push(1);
                pair_locations.push(1);
                values.push(bin);
                if has_postings {
                    ids.push(NO_POSTING);
                }
            } else {
                let len = tag as usize;
                let end = at.checked_add(len).ok_or_else(corrupt)?;
                let posting = raw.get(at..end).ok_or_else(corrupt)?;
                at = end;
                if has_postings {
                    ids.push(postings.id_of(posting));
                }
                joined.clear();
                decode_joined(posting, &mut joined).ok_or_else(corrupt)?;
                let lists = joined[0] as usize;
                let bounds = &joined[1..lists + 2];
                seed_pairs.push(lists as u32);
                for pair in bounds.windows(2) {
                    pair_locations.push(pair[1] - pair[0]);
                }
                values.extend_from_slice(&joined[lists + 2..]);
            }
        }
        let mut locators = Vec::new();
        encode_locator_bucket(
            &seed_pairs,
            &pair_locations,
            &values,
            &ids,
            &mut locators,
            &mut widths,
        );
        encoded.push(EncodedLocatorBucket {
            bucket: bucket as usize,
            locators,
            locations: values.len() as u64,
        });
    }
    Ok(encoded)
}

fn encode_sketch_slice(
    active: &[ActiveInput<'_>],
    tier: MergeTier,
    slice: usize,
    colors: &ColorTable,
    record_plan: bool,
    single_pool: Option<&rayon::ThreadPool>,
) -> Result<(Vec<EncodedSketchBucket>, Option<SlicePlan>), IndexError> {
    let keys = tier.keys(slice);
    let mut inputs = read_active_slices(active, slice, single_pool, |input| {
        read_sketch_slice(input, tier.overflow, keys.clone(), record_plan)
    })?;
    let check_bits = tier.key_bits - tier.bucket_bits;
    let check_mask = (1u64 << check_bits) - 1;
    let mut encoded_buckets = Vec::new();
    let mut plan_buckets = Vec::new();
    let mut masks = Vec::new();
    let mut mask_seeds = 0usize;
    let mut current_bucket: Option<usize> = None;
    let mut seeds: Vec<(u64, u32)> = Vec::new();
    let mut keys: Vec<u64> = Vec::new();
    let mut merged_entries: Vec<u32> = Vec::new();
    let mut set_bytes: Vec<u8> = Vec::new();
    let mut widths = Vec::new();
    let mut flush = |bucket: usize,
                     seeds: &mut Vec<(u64, u32)>,
                     keys: &mut Vec<u64>,
                     out: &mut Vec<EncodedSketchBucket>,
                     plan_buckets: &mut Vec<(u32, u32)>| {
        if seeds.is_empty() {
            return;
        }
        if record_plan {
            plan_buckets.push((bucket as u32, seeds.len() as u32));
        }
        let mut sketch = Vec::new();
        encode_sketch_bucket(seeds, check_bits, &mut sketch, &mut widths);
        out.push(EncodedSketchBucket {
            bucket,
            seeds: seeds.len() as u64,
            sketch,
            keys: std::mem::take(keys),
        });
        seeds.clear();
    };
    let slices: Vec<_> = inputs.iter().map(|input| input.keys.as_slice()).collect();
    merge_key_slices(&slices, |key, members| {
        let bucket = (key >> check_bits) as usize;
        if let Some(previous) = current_bucket
            && previous != bucket
        {
            flush(
                previous,
                &mut seeds,
                &mut keys,
                &mut encoded_buckets,
                &mut plan_buckets,
            );
        }
        current_bucket = Some(bucket);
        if record_plan {
            let bits: u8 = match members {
                [(0, _)] => 1,
                [(1, _)] => 2,
                _ => 3,
            };
            let shift = (mask_seeds & 3) * 2;
            if shift == 0 {
                masks.push(bits);
            } else {
                let last = masks.len() - 1;
                masks[last] |= bits << shift;
            }
            mask_seeds += 1;
        }
        let members = merge_entries(&inputs, members, &mut merged_entries);
        let id = colors.id_of(members, &mut set_bytes)?;
        seeds.push((key & check_mask, id));
        if tier.overflow {
            keys.push(key);
        }
        Ok(())
    })?;
    if let Some(previous) = current_bucket {
        flush(
            previous,
            &mut seeds,
            &mut keys,
            &mut encoded_buckets,
            &mut plan_buckets,
        );
    }
    let slice_plan = if record_plan {
        let spans1 = std::mem::take(&mut inputs[1].spans);
        let spans0 = std::mem::take(&mut inputs[0].spans);
        Some(SlicePlan {
            spans: [spans0, spans1],
            buckets: plan_buckets,
            masks,
        })
    } else {
        None
    };
    Ok((encoded_buckets, slice_plan))
}

/// Counting and writing must encode the same ordered set of output entries.
fn merge_entries<'a>(
    inputs: &'a [SketchSlice],
    members: &[(usize, usize)],
    entries: &'a mut Vec<u32>,
) -> &'a [u32] {
    let entries_of = |&(input, seed): &(usize, usize)| {
        let slice = &inputs[input];
        let range = slice.entry_offsets[seed]..slice.entry_offsets[seed + 1];
        &slice.entries[range]
    };
    if let [member] = members {
        return entries_of(member);
    }
    entries.clear();
    for member in members {
        entries.extend_from_slice(entries_of(member));
    }
    entries
}

fn encode_locator_slice(
    active: &[ActiveInput<'_>],
    tier: MergeTier,
    slice: usize,
    postings: &SetTable,
    single_pool: Option<&rayon::ThreadPool>,
) -> Result<Vec<EncodedLocatorBucket>, IndexError> {
    let mut encoded = Vec::new();
    let (mut widths, mut ids) = (Vec::new(), Vec::new());
    let mut scratch = (Vec::new(), Vec::new());
    merge_locator_slice(active, tier, slice, single_pool, |bucket, lists| {
        ids.clear();
        if !postings.is_empty() {
            ids.resize(lists.0.len(), NO_POSTING);
            each_posting(lists, &mut scratch, |seed, posting| {
                ids[seed] = postings.id_of(posting);
            });
        }
        let mut locators = Vec::new();
        let (seed_pairs, pair_locations, values) = lists;
        encode_locator_bucket(
            seed_pairs,
            pair_locations,
            values,
            &ids,
            &mut locators,
            &mut widths,
        );
        encoded.push(EncodedLocatorBucket {
            bucket,
            locators,
            locations: values.len() as u64,
        });
    })?;
    Ok(encoded)
}

/// Merges the locator lists of the seeds of slice `slice` of a tier across the inputs, and
/// hands those of each bucket, in key order, to `visit` as seed pairs, list lengths and bins.
fn merge_locator_slice(
    active: &[ActiveInput<'_>],
    tier: MergeTier,
    slice: usize,
    single_pool: Option<&rayon::ThreadPool>,
    mut visit: impl FnMut(usize, (&[u32], &[u32], &[u32])),
) -> Result<(), IndexError> {
    let keys = tier.keys(slice);
    let inputs = read_active_slices(active, slice, single_pool, |input| {
        read_locator_slice(input, tier.overflow, keys.clone())
    })?;
    // Track per-input pair cursor (each seed is visited strictly once in ascending order).
    let mut pair_cursors = vec![0usize; inputs.len()];
    let check_bits = tier.key_bits - tier.bucket_bits;
    let mut current_bucket: Option<usize> = None;
    let mut seed_pairs: Vec<u32> = Vec::new();
    let mut pair_locations: Vec<u32> = Vec::new();
    let mut values: Vec<u32> = Vec::new();
    let mut flush = |bucket: usize,
                     seed_pairs: &mut Vec<u32>,
                     pair_locations: &mut Vec<u32>,
                     values: &mut Vec<u32>| {
        if seed_pairs.is_empty() {
            return;
        }
        visit(bucket, (seed_pairs, pair_locations, values));
        seed_pairs.clear();
        pair_locations.clear();
        values.clear();
    };
    let slices: Vec<_> = inputs.iter().map(|input| input.keys.as_slice()).collect();
    merge_key_slices(&slices, |key, members| {
        let bucket = (key >> check_bits) as usize;
        if let Some(previous) = current_bucket
            && previous != bucket
        {
            flush(previous, &mut seed_pairs, &mut pair_locations, &mut values);
        }
        current_bucket = Some(bucket);
        let mut pairs_for_seed = 0u32;
        for &(input_index, seed_index) in members {
            let input_slice = &inputs[input_index];
            let count = input_slice.seed_pairs[seed_index] as usize;
            let pair_start = pair_cursors[input_index];
            let pair_end = pair_start + count;
            pair_cursors[input_index] = pair_end;
            for pair_index in pair_start..pair_end {
                let location_range = input_slice.loc_pair_offsets[pair_index]
                    ..input_slice.loc_pair_offsets[pair_index + 1];
                pair_locations.push((location_range.end - location_range.start) as u32);
                values.extend_from_slice(&input_slice.loc_values[location_range]);
            }
            pairs_for_seed += count as u32;
        }
        seed_pairs.push(pairs_for_seed);
        Ok(())
    })?;
    if let Some(previous) = current_bucket {
        flush(previous, &mut seed_pairs, &mut pair_locations, &mut values);
    }
    Ok(())
}

/// The keys of slice `slice` of `1 << slice_bits` even slices of the keys of `key_bits` bits,
/// computed wide so that one slice of all 64-bit keys ends at `u64::MAX`.
fn slice_keys(slice: usize, slice_bits: u32, key_bits: u32) -> RangeInclusive<u64> {
    let span = 1u128 << key_bits.saturating_sub(slice_bits);
    let start = slice as u128 * span;
    start as u64..=(start + span - 1) as u64
}

/// Merges locator lists of two `keep_all` inputs using recorded 2-bit origin masks, avoiding all
/// sketch reads and key comparisons in Pass 2B.
fn merge_two_way(
    active: &[ActiveInput<'_>],
    overflow: bool,
    plan: &TwoWayPlan,
    slice: usize,
    single_pool: Option<&rayon::ThreadPool>,
    mut visit: impl FnMut(usize, (&[u32], &[u32], &[u32])),
) -> Result<(), IndexError> {
    let slice_plan = lock(&plan.slices[slice]).take().unwrap_or_default();
    if slice_plan.buckets.is_empty() {
        return Ok(());
    }
    let inputs = if let Some(pool) = single_pool
        && pool.current_num_threads() > 1
    {
        let (left, right) = pool.join(
            || read_locator_spans(active[0].seeds, overflow, &slice_plan.spans[0]),
            || read_locator_spans(active[1].seeds, overflow, &slice_plan.spans[1]),
        );
        [left?, right?]
    } else if slice & 1 == 0 {
        [
            read_locator_spans(active[0].seeds, overflow, &slice_plan.spans[0])?,
            read_locator_spans(active[1].seeds, overflow, &slice_plan.spans[1])?,
        ]
    } else {
        let right = read_locator_spans(active[1].seeds, overflow, &slice_plan.spans[1])?;
        let left = read_locator_spans(active[0].seeds, overflow, &slice_plan.spans[0])?;
        [left, right]
    };
    let mut seed_cursor = [0usize; 2];
    let mut pair_cursor = [0usize; 2];
    let mut mask_pos = 0usize;
    let (mut seed_pairs, mut pair_locations, mut values) = (Vec::new(), Vec::new(), Vec::new());
    for &(bucket, count) in &slice_plan.buckets {
        seed_pairs.clear();
        pair_locations.clear();
        values.clear();
        for _ in 0..count {
            let bits = (slice_plan.masks[mask_pos >> 2] >> ((mask_pos & 3) * 2)) & 3;
            mask_pos += 1;
            let mut pairs = 0u32;
            for idx in 0..2 {
                if (bits & (1 << idx)) == 0 {
                    continue;
                }
                let input_slice = &inputs[idx];
                let seed = seed_cursor[idx];
                seed_cursor[idx] = seed + 1;
                let n = input_slice.seed_pairs[seed] as usize;
                let p_start = pair_cursor[idx];
                let p_end = p_start + n;
                pair_cursor[idx] = p_end;
                for p in p_start..p_end {
                    let range =
                        input_slice.loc_pair_offsets[p]..input_slice.loc_pair_offsets[p + 1];
                    pair_locations.push((range.end - range.start) as u32);
                    values.extend_from_slice(&input_slice.loc_values[range]);
                }
                pairs += n as u32;
            }
            seed_pairs.push(pairs);
        }
        visit(bucket as usize, (&seed_pairs, &pair_locations, &values));
    }
    Ok(())
}

/// Reads the surviving seeds and mapped output entry ids of `input` in `key_range` (Pass 1 & 2A).
/// Uses O(N) sketch traversal and O(1) zero-allocation `PinnedColors` decoding when available.
fn read_sketch_slice(
    input: &ActiveInput<'_>,
    overflow: bool,
    key_range: RangeInclusive<u64>,
    record_spans: bool,
) -> Result<SketchSlice, IndexError> {
    let bucket_bits = if overflow {
        input.seeds.overflow_bucket_bits()
    } else {
        input.seeds.bucket_bits()
    };
    if bucket_bits == 0 || key_range.is_empty() {
        return Ok(SketchSlice::default());
    }
    let check_bits = input.seeds.widths().bits(overflow) - bucket_bits;
    let first_bucket = (key_range.start() >> check_bits) as u32;
    let last_bucket = (key_range.end() >> check_bits) as u32;
    let buckets: Vec<u32> = (first_bucket..=last_bucket).collect();
    let singletons = input.seeds.entry_count();
    if let Some(pinned) = &input.pinned_colors {
        let mut out = SketchSlice {
            entry_offsets: vec![0],
            ..SketchSlice::default()
        };
        let mut decoded = Vec::new();
        let mut visit = |bucket: u32, part: super::buckets::SketchBucket<'_>| {
            let prefix = u64::from(bucket) << check_bits;
            let mut err: Option<IndexError> = None;
            let mut span_start: Option<u32> = None;
            let mut span_end = 0u32;
            part.for_each_seed(|place, check, color_id| {
                if err.is_some() {
                    return;
                }
                let key = prefix | check;
                if !key_range.contains(&key) {
                    return;
                }
                if record_spans && input.keep_all {
                    if span_start.is_none() {
                        span_start = Some(place);
                    }
                    span_end = place + 1;
                }
                let start_entries = out.entries.len();
                if u64::from(color_id) < singletons {
                    let mapped = if input.keep_all {
                        input.entry_offset + color_id
                    } else {
                        input.new_entries[color_id as usize]
                    };
                    if mapped != u32::MAX {
                        out.entries.push(mapped);
                    }
                } else if input.keep_all {
                    if let Err(error) = pinned.decode_into(ColorSetId(color_id), &mut out.entries) {
                        err = Some(error);
                        return;
                    }
                    if input.entry_offset != 0 {
                        for entry in &mut out.entries[start_entries..] {
                            *entry += input.entry_offset;
                        }
                    }
                } else {
                    decoded.clear();
                    if let Err(error) = pinned.decode_into(ColorSetId(color_id), &mut decoded) {
                        err = Some(error);
                        return;
                    }
                    for &entry in &decoded {
                        if let Some(&new) = input
                            .new_entries
                            .get(entry as usize)
                            .filter(|&&new| new != u32::MAX)
                        {
                            out.entries.push(new);
                        }
                    }
                }
                if out.entries.len() > start_entries {
                    out.keys.push(key);
                    out.entry_offsets.push(out.entries.len());
                }
            });
            if let Some(start) = span_start {
                out.spans.push((bucket, start, span_end));
            }
            match err {
                Some(e) => Err(e),
                None => Ok(()),
            }
        };
        if overflow {
            input
                .seeds
                .read_overflow_sketch_buckets(&buckets, &mut visit)?;
        } else {
            input.seeds.read_sketch_buckets(&buckets, &mut visit)?;
        }
        return Ok(out);
    }
    // Unpinned fallback for inputs past the pin budget and large local mmap shards.
    let mut raw_seeds: Vec<(u64, ColorSetId)> = Vec::new();
    let mut raw_spans: Vec<(u32, u32, u32)> = Vec::new();
    let mut collect = |bucket: u32, part: super::buckets::SketchBucket<'_>| {
        let prefix = u64::from(bucket) << check_bits;
        let mut span_start: Option<u32> = None;
        let mut span_end = 0u32;
        part.for_each_seed(|place, check, color_id| {
            let key = prefix | check;
            if key_range.contains(&key) {
                raw_seeds.push((key, ColorSetId(color_id)));
                if record_spans && input.keep_all {
                    if span_start.is_none() {
                        span_start = Some(place);
                    }
                    span_end = place + 1;
                }
            }
        });
        if let Some(start) = span_start {
            raw_spans.push((bucket, start, span_end));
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
        return Ok(SketchSlice::default());
    }
    let shared = raw_seeds
        .iter()
        .map(|seed| seed.1)
        .filter(|id| u64::from(id.0) >= singletons);
    let sets = input.seeds.read_color_sets(shared)?;
    let mut out = SketchSlice {
        entry_offsets: vec![0],
        spans: raw_spans,
        ..SketchSlice::default()
    };
    for &(key, id) in &raw_seeds {
        let entries = if u64::from(id.0) < singletons {
            std::slice::from_ref(&id.0)
        } else {
            sets.entries(id)
                .ok_or_else(|| IndexError::format("missing color set in input shard"))?
        };
        let start_entries = out.entries.len();
        if input.keep_all {
            out.entries
                .extend(entries.iter().map(|&e| input.entry_offset + e));
        } else {
            for &entry in entries {
                if let Some(&new) = input
                    .new_entries
                    .get(entry as usize)
                    .filter(|&&new| new != u32::MAX)
                {
                    out.entries.push(new);
                }
            }
        }
        if out.entries.len() > start_entries {
            out.keys.push(key);
            out.entry_offsets.push(out.entries.len());
        }
    }
    Ok(out)
}

/// Reads the surviving keys and locator lists of `input` in `key_range` (Pass 2B).
/// When `input.keep_all` is true, skips all color-set lookups and streams contiguous locator
/// bucket ranges in a single O(N) pass.
fn read_locator_slice(
    input: &ActiveInput<'_>,
    overflow: bool,
    key_range: RangeInclusive<u64>,
) -> Result<LocatorSlice, IndexError> {
    let bucket_bits = if overflow {
        input.seeds.overflow_bucket_bits()
    } else {
        input.seeds.bucket_bits()
    };
    if bucket_bits == 0 || key_range.is_empty() {
        return Ok(LocatorSlice::default());
    }
    let check_bits = input.seeds.widths().bits(overflow) - bucket_bits;
    let first_bucket = (key_range.start() >> check_bits) as u32;
    let last_bucket = (key_range.end() >> check_bits) as u32;
    let buckets: Vec<u32> = (first_bucket..=last_bucket).collect();
    if input.keep_all {
        let mut out = LocatorSlice {
            loc_pair_offsets: vec![0],
            ..LocatorSlice::default()
        };
        // Per non-empty bucket: `(bucket, first_place, end_place_exclusive)`.
        let mut bucket_spans: Vec<(u32, u32, u32)> = Vec::new();
        let mut collect_keys = |bucket: u32, part: super::buckets::SketchBucket<'_>| {
            let prefix = u64::from(bucket) << check_bits;
            let mut range_start: Option<u32> = None;
            let mut range_end = 0u32;
            part.for_each_check(|place, check| {
                let key = prefix | check;
                if key_range.contains(&key) {
                    out.keys.push(key);
                    if range_start.is_none() {
                        range_start = Some(place);
                    }
                    range_end = place + 1;
                }
            });
            if let Some(start) = range_start {
                bucket_spans.push((bucket, start, range_end));
            }
            Ok(())
        };
        if overflow {
            input
                .seeds
                .read_overflow_sketch_buckets(&buckets, &mut collect_keys)?;
        } else {
            input
                .seeds
                .read_sketch_buckets(&buckets, &mut collect_keys)?;
        }
        if bucket_spans.is_empty() {
            return Ok(LocatorSlice::default());
        }
        let mut decoded = read_locator_spans(input.seeds, overflow, &bucket_spans)?;
        decoded.keys = out.keys;
        return Ok(decoded);
    }
    // Filtered path (`!input.keep_all`): identify kept ranks per surviving seed, then extract via
    // O(N) forward locator cursor.
    let mut out = LocatorSlice {
        loc_pair_offsets: vec![0],
        ..LocatorSlice::default()
    };
    let mut loc_meta: Vec<(u32, u32, usize, usize)> = Vec::new();
    let mut kept_ranks: Vec<u32> = Vec::new();
    if let Some(pinned) = &input.pinned_colors {
        let mut decoded = Vec::new();
        let mut visit = |bucket: u32, part: super::buckets::SketchBucket<'_>| {
            let prefix = u64::from(bucket) << check_bits;
            let mut err: Option<IndexError> = None;
            part.for_each_seed(|place, check, color_id| {
                if err.is_some() {
                    return;
                }
                let key = prefix | check;
                if !key_range.contains(&key) {
                    return;
                }
                decoded.clear();
                if let Err(e) = pinned.decode_into(ColorSetId(color_id), &mut decoded) {
                    err = Some(e);
                    return;
                }
                let start_ranks = kept_ranks.len();
                for (rank, &entry) in decoded.iter().enumerate() {
                    if input
                        .new_entries
                        .get(entry as usize)
                        .is_some_and(|&new| new != u32::MAX)
                    {
                        kept_ranks.push(rank as u32);
                    }
                }
                let kept = kept_ranks.len() - start_ranks;
                if kept > 0 {
                    out.keys.push(key);
                    out.seed_pairs.push(kept as u32);
                    loc_meta.push((bucket, place, start_ranks, kept_ranks.len()));
                }
            });
            match err {
                Some(e) => Err(e),
                None => Ok(()),
            }
        };
        if overflow {
            input
                .seeds
                .read_overflow_sketch_buckets(&buckets, &mut visit)?;
        } else {
            input.seeds.read_sketch_buckets(&buckets, &mut visit)?;
        }
    } else {
        let mut raw_seeds: Vec<(u64, u32, u32, ColorSetId)> = Vec::new();
        let mut collect = |bucket: u32, part: super::buckets::SketchBucket<'_>| {
            let prefix = u64::from(bucket) << check_bits;
            part.for_each_seed(|place, check, color_id| {
                let key = prefix | check;
                if key_range.contains(&key) {
                    raw_seeds.push((key, bucket, place, ColorSetId(color_id)));
                }
            });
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
            return Ok(LocatorSlice::default());
        }
        let sets = input.seeds.read_color_sets(raw_seeds.iter().map(|s| s.3))?;
        for &(key, bucket, place, id) in &raw_seeds {
            let Some(entries) = sets.entries(id) else {
                return Err(IndexError::format("missing color set in input shard"));
            };
            let start_ranks = kept_ranks.len();
            for (rank, &entry) in entries.iter().enumerate() {
                if input
                    .new_entries
                    .get(entry as usize)
                    .is_some_and(|&new| new != u32::MAX)
                {
                    kept_ranks.push(rank as u32);
                }
            }
            let kept = kept_ranks.len() - start_ranks;
            if kept > 0 {
                out.keys.push(key);
                out.seed_pairs.push(kept as u32);
                loc_meta.push((bucket, place, start_ranks, kept_ranks.len()));
            }
        }
    }
    if loc_meta.is_empty() {
        return Ok(LocatorSlice::default());
    }
    let mut loc_buckets: Vec<u32> = loc_meta.iter().map(|m| m.0).collect();
    loc_buckets.dedup();
    let mut next = 0usize;
    let mut bucket_items: Vec<(u32, usize, usize)> = Vec::new();
    let mut read_loc = |bucket: u32, part: super::buckets::LocatorBucket<'_>| {
        bucket_items.clear();
        while let Some(&(_, place, r_start, r_end)) = loc_meta.get(next).filter(|m| m.0 == bucket) {
            bucket_items.push((place, r_start, r_end));
            next += 1;
        }
        part.decode_selected_cursor(
            &bucket_items,
            &kept_ranks,
            &mut out.loc_pair_offsets,
            &mut out.loc_values,
        )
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
    Ok(out)
}

/// Decodes contiguous `(bucket, place_start, place_end)` spans directly from an input's locator
/// buckets without touching its sketch section.
fn read_locator_spans(
    seeds: &SeedFile,
    overflow: bool,
    bucket_spans: &[(u32, u32, u32)],
) -> Result<LocatorSlice, IndexError> {
    if bucket_spans.is_empty() {
        return Ok(LocatorSlice::default());
    }
    let mut out = LocatorSlice {
        loc_pair_offsets: vec![0],
        ..LocatorSlice::default()
    };
    let loc_buckets: Vec<u32> = bucket_spans.iter().map(|&(b, _, _)| b).collect();
    let mut span_idx = 0usize;
    let mut read_loc = |bucket: u32, part: super::buckets::LocatorBucket<'_>| {
        let &(expected_bucket, p_start, p_end) = bucket_spans
            .get(span_idx)
            .ok_or_else(|| IndexError::format("seeds locator bucket count mismatch"))?;
        if expected_bucket != bucket {
            return Err(IndexError::format("seeds locator bucket count mismatch"));
        }
        span_idx += 1;
        part.decode_all_range(
            p_start,
            p_end,
            &mut out.seed_pairs,
            &mut out.loc_pair_offsets,
            &mut out.loc_values,
        )
    };
    if overflow {
        seeds.read_overflow_locator_buckets(&loc_buckets, &mut read_loc)?;
    } else {
        seeds.read_locator_buckets(&loc_buckets, &mut read_loc)?;
    }
    if span_idx != bucket_spans.len() {
        return Err(IndexError::format("seeds locator bucket count mismatch"));
    }
    Ok(out)
}

/// Equal keys visit inputs in ascending order, so the resulting color set stays sorted.
fn merge_key_slices(
    keys: &[&[u64]],
    mut visit: impl FnMut(u64, &[(usize, usize)]) -> Result<(), IndexError>,
) -> Result<(), IndexError> {
    if let [only] = keys {
        for (seed, &key) in only.iter().enumerate() {
            visit(key, &[(0, seed)])?;
        }
        return Ok(());
    }
    if let [left, right] = keys {
        let (mut i, mut j) = (0usize, 0usize);
        while i < left.len() && j < right.len() {
            let (a, b) = (left[i], right[j]);
            if a < b {
                visit(a, &[(0, i)])?;
                i += 1;
            } else if b < a {
                visit(b, &[(1, j)])?;
                j += 1;
            } else {
                visit(a, &[(0, i), (1, j)])?;
                i += 1;
                j += 1;
            }
        }
        while i < left.len() {
            visit(left[i], &[(0, i)])?;
            i += 1;
        }
        while j < right.len() {
            visit(right[j], &[(1, j)])?;
            j += 1;
        }
        return Ok(());
    }
    // A very large slice can exceed 32 bits even though each bucket fits.
    if keys.len() > u32::MAX as usize || keys.iter().any(|slice| slice.len() > u32::MAX as usize) {
        merge_heap(keys, |index| index, |index| index, visit)
    } else {
        merge_heap(keys, |index| index as u32, |index| index as usize, visit)
    }
}

fn merge_heap<Position: Copy + Ord>(
    keys: &[&[u64]],
    pack: impl Fn(usize) -> Position,
    unpack: impl Fn(Position) -> usize,
    mut visit: impl FnMut(u64, &[(usize, usize)]) -> Result<(), IndexError>,
) -> Result<(), IndexError> {
    let mut heap = BinaryHeap::with_capacity(keys.len());
    for (input, slice) in keys.iter().enumerate() {
        if let Some(&key) = slice.first() {
            heap.push(Reverse((key, pack(input), pack(0))));
        }
    }
    let mut members = Vec::with_capacity(keys.len());
    while let Some(&Reverse((key, _, _))) = heap.peek() {
        members.clear();
        while let Some(mut head) = heap.peek_mut() {
            let Reverse((current, input, seed)) = *head;
            if current != key {
                break;
            }
            let seed = unpack(seed);
            members.push((unpack(input), seed));
            if let Some(&next) = keys[unpack(input)].get(seed + 1) {
                *head = Reverse((next, input, pack(seed + 1)));
            } else {
                PeekMut::pop(head);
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
        build_options, random_bases, random_bytes, rng, runtime, serve_seen, serve_store,
        write_entries,
    };
    use rand::RngExt;
    use std::sync::Barrier;
    use std::sync::atomic::{AtomicBool, AtomicUsize};

    fn weights_of(weights: &[u64], groups: &[Range<usize>]) -> Vec<u64> {
        groups
            .iter()
            .map(|g| weights[g.clone()].iter().sum())
            .collect()
    }

    /// Slices of keys of 41, 49 and 64 bits follow each other without a gap from 0 to the last
    /// key, one slice of 64-bit keys included.
    #[test]
    fn slices_cover_keys() {
        for key_bits in [41, 49, 64] {
            let last = u64::MAX >> (64 - key_bits);
            assert_eq!(slice_keys(0, 0, key_bits), 0..=last);
            for slice_bits in [1, 4, 10] {
                let slices: Vec<_> = (0..1 << slice_bits)
                    .map(|slice| slice_keys(slice, slice_bits, key_bits))
                    .collect();
                assert_eq!(*slices[0].start(), 0);
                assert_eq!(*slices[slices.len() - 1].end(), last);
                let joined = slices
                    .windows(2)
                    .all(|two| *two[0].end() + 1 == *two[1].start());
                assert!(joined, "{key_bits} {slice_bits}");
            }
        }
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
    fn prefetch_reader_correctness_coalescing_and_single_flight() {
        let mut random = rng(0x5ec0_1234);
        let data = random_bytes(&mut random, 10_240);
        let backing = CountingSource::new(data.clone());
        let reader = Arc::new(SharedPrefetch(PrefetchReader::with_chunks(
            Arc::clone(&backing) as Arc<dyn ReadAt>,
            512,
            4,
            None,
        )));
        assert_eq!(reader.size(), data.len() as u64);
        assert_eq!(reader.read_cost(), ReadCost::Request);

        // 1. Sequential small reads coalesce into exact aligned 512-byte fetches.
        let mut buf = [0u8; 64];
        for at in (0..4_096).step_by(64) {
            reader.read_exact_at(at as u64, &mut buf).unwrap();
            assert_eq!(buf, data[at..at + 64]);
        }
        assert_eq!(backing.reads.load(Ordering::SeqCst), 8);

        // 2. Straddling reads (both smaller and larger than 2 * chunk_bytes).
        let mut straddle_small = vec![0u8; 200];
        reader.read_exact_at(450, &mut straddle_small).unwrap();
        assert_eq!(straddle_small, data[450..650]);

        let mut straddle_large = vec![0u8; 1_400];
        reader.read_exact_at(1_000, &mut straddle_large).unwrap();
        assert_eq!(straddle_large, data[1_000..2_400]);

        // 3. Four interleaved sections advance monotonically with zero cross-section eviction.
        let il_backing = CountingSource::new(data.clone());
        let il_reader = Arc::new(SharedPrefetch(PrefetchReader::with_chunks(
            Arc::clone(&il_backing) as Arc<dyn ReadAt>,
            512,
            4,
            None,
        )));
        let sections = [0usize, 2_560, 5_120, 7_680];
        let mut small = [0u8; 64];
        for step in 0..24 {
            for &base in &sections {
                let off = base + step * 64;
                il_reader.read_exact_at(off as u64, &mut small).unwrap();
                assert_eq!(small, data[off..off + 64]);
            }
        }
        assert_eq!(il_backing.reads.load(Ordering::SeqCst), 12);

        // 4. EOF, zero-length, and out-of-bounds reads.
        let mut tail = vec![0u8; 100];
        reader.read_exact_at(10_140, &mut tail).unwrap();
        assert_eq!(tail, data[10_140..10_240]);
        reader.read_exact_at(10_240, &mut []).unwrap();
        assert_eq!(
            reader.read_exact_at(10_141, &mut tail).unwrap_err().kind(),
            io::ErrorKind::UnexpectedEof
        );
        assert_eq!(
            reader.read_exact_at(10_241, &mut []).unwrap_err().kind(),
            io::ErrorKind::UnexpectedEof
        );
        assert_eq!(
            reader
                .read_exact_at(u64::MAX, &mut [0; 1])
                .unwrap_err()
                .kind(),
            io::ErrorKind::UnexpectedEof
        );

        // 5. Failed underlying read must not poison the cache.
        backing.fail_next.store(true, Ordering::SeqCst);
        let mut retry_buf = [0u8; 50];
        assert!(reader.read_exact_at(4_500, &mut retry_buf).is_err());
        reader.read_exact_at(4_500, &mut retry_buf).unwrap();
        assert_eq!(retry_buf, data[4_500..4_550]);

        // 6. Single-flight dedup: 16 concurrent threads hitting different offsets inside the SAME
        // aligned chunk must issue EXACTLY 1 underlying fetch (1.00x read amplification).
        let sf_backing = CountingSource::new(data.clone());
        let sf_reader = Arc::new(SharedPrefetch(PrefetchReader::with_chunks(
            Arc::clone(&sf_backing) as Arc<dyn ReadAt>,
            2048,
            4,
            None,
        )));
        let gate = Arc::new(Barrier::new(16));
        std::thread::scope(|scope| {
            for tid in 0..16usize {
                let (r, g, d) = (Arc::clone(&sf_reader), Arc::clone(&gate), &data);
                scope.spawn(move || {
                    g.wait();
                    let off = 2048 + tid * 100;
                    let mut out = [0u8; 64];
                    r.read_exact_at(off as u64, &mut out).unwrap();
                    assert_eq!(out, d[off..off + 64]);
                });
            }
        });
        assert_eq!(
            sf_backing.reads.load(Ordering::SeqCst),
            1,
            "16 concurrent reads inside one aligned chunk must share 1 GET"
        );

        // 7. Parallel random + sequential reads across 8 threads.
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
        let data: Vec<u8> = (0..1 << 16).map(|i| (i % 251) as u8).collect();
        let source = Arc::new(Rendezvous {
            data: data.clone(),
            running: std::sync::Mutex::new(0),
            met: std::sync::Condvar::new(),
            both: AtomicBool::new(false),
        });
        let reader = SharedPrefetch(PrefetchReader::with_chunks(
            Arc::clone(&source) as Arc<dyn ReadAt>,
            1024,
            4,
            None,
        ));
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
    fn background_prefetch_fetches_next_chunk_inside_bound() {
        let data: Vec<u8> = (0..16_384u32).map(|i| (i % 251) as u8).collect();
        let backing = CountingSource::new(data.clone());
        let prefetch = PrefetchReader::with_chunks(
            Arc::clone(&backing) as Arc<dyn ReadAt>,
            1024,
            6,
            Some(runtime()),
        );
        // Bound prefetch strictly to 0..2048 so chunk 0 prefetches chunk 1, but chunk 1 stops.
        prefetch.set_prefetch_bounds(std::iter::once(0..2048));
        let reader = SharedPrefetch(prefetch);
        let mut buf = [0u8; 64];
        reader.read_exact_at(0, &mut buf).unwrap();
        assert_eq!(buf, data[0..64]);
        // Wait briefly for the spawned prefetch of chunk 1, then read chunk 1 (no extra fetch).
        reader.read_exact_at(1024, &mut buf).unwrap();
        assert_eq!(buf, data[1024..1088]);
        assert_eq!(
            backing.reads.load(Ordering::SeqCst),
            2,
            "chunk 0 + prefetched chunk 1 should issue exactly 2 fetches and stop at section bound"
        );
    }

    #[test]
    fn relative_s3_path_and_url_cases() {
        assert_eq!(
            relative_s3_path(
                "indexes/spire-300k/shards/s00",
                "indexes/spire-300k/batches/b0000/b0000.jamseq"
            )
            .unwrap(),
            "../../batches/b0000/b0000.jamseq"
        );
        assert_eq!(
            relative_s3_path(
                "indexes/spire-300k/shards/s00/",
                "indexes/spire-300k/batches/b0000/b0000.jamseq"
            )
            .unwrap(),
            "../../batches/b0000/b0000.jamseq"
        );
        assert_eq!(
            relative_s3_path("indexes/s00", "indexes/s00/b0000.jamseq").unwrap(),
            "b0000.jamseq"
        );
        assert_eq!(
            relative_s3_path("indexes", "indexes/batches/b0000/b0000.jamseq").unwrap(),
            "batches/b0000/b0000.jamseq"
        );
        assert_eq!(
            relative_s3_path("indexes/shard-1", "indexes/shard-10/b0000.jamseq").unwrap(),
            "../shard-10/b0000.jamseq"
        );
        assert_eq!(
            relative_s3_path("", "batches/b0000.jamseq").unwrap(),
            "batches/b0000.jamseq"
        );
        assert_eq!(
            relative_s3_path("shards/s00", "b0000.jamseq").unwrap(),
            "../../b0000.jamseq"
        );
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

    /// Inputs pin their color sets in input order while the pins fit one budget together; the
    /// others read their sets on demand, and a reshard writes the same files either way.
    #[test]
    fn pins_share_budget() {
        let costs = [(5, true), (8, true), (3, false), (4, true), (2, true)];
        assert_eq!(admit_pins(&costs, 12), [true, false, false, true, true]);
        let directory = tempfile::tempdir().unwrap();
        let inputs = write_entries(directory.path(), &sample_entries(6));
        let parts: Vec<PathBuf> = (0..3)
            .map(|at| {
                let part = directory.path().join(format!("part{at}.jam"));
                let options = build_options(directory.path(), 2);
                build_shard(&inputs[2 * at..2 * at + 2], &part, &options).unwrap();
                part
            })
            .collect();
        let gate = PrefetchGate::new(PREFETCH_BG_LIMIT);
        let _guard = GateGuard(Arc::clone(&gate));
        let open = || -> Vec<InputShard> {
            let room = Arc::new(PostingRoom::new(INPUT_POSTING_CAP));
            let opened = parts.iter().map(|part| {
                open_one_input(Location::File(part.clone()), None, &gate, &room).unwrap()
            });
            opened.collect()
        };
        let (partial, whole) = (open(), open());
        let costs: Vec<(u64, bool)> = partial.iter().map(pin_cost).collect();
        assert!(costs.iter().all(|&(cost, eligible)| cost > 0 && eligible));
        for (shard, &(cost, _)) in partial.iter().zip(&costs) {
            let offsets = shard.seeds.offset_bytes();
            assert!(offsets > 0 && cost > offsets + shard.seeds.color_bytes());
        }
        let gib = 1u64 << 30;
        assert_eq!(pin_budget(None), 4 * gib);
        assert_eq!(pin_budget(Some(16 * gib)), 4 * gib);
        assert_eq!(pin_budget(Some(256 * gib)), 16 * gib);
        let budget = costs[0].0 + costs[1].0 - 1;
        let admitted = admit_pins(&costs, budget);
        assert_eq!(admitted[..2], [true, false]);
        pin_colors(&partial, budget).unwrap();
        pin_colors(&whole, u64::MAX).unwrap();
        let pinned = |shards: &[InputShard]| -> Vec<bool> {
            (shards.iter())
                .map(|shard| shard.pinned_colors().is_some())
                .collect()
        };
        assert_eq!(
            (pinned(&partial), pinned(&whole)),
            (admitted, vec![true; 3])
        );
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(2)
            .build()
            .unwrap();
        let options = ReshardOptions {
            split: Split::Shards(2),
            copy_sequences: true,
            threads: 2,
            temporary_directory: directory.path().to_path_buf(),
        };
        let outputs = [&partial, &whole].map(|shards| {
            let output = directory.path().join(format!("out-{}", pinned(shards)[1]));
            let target = OutputTarget::Local(&output);
            let index = reshard_opened_shards(shards, target, &options, None, &pool, &gate);
            (output, index.unwrap())
        });
        assert_eq!(outputs[0].1, outputs[1].1);
        for record in &outputs[0].1.shards {
            let read = |at: usize| std::fs::read(outputs[at].0.join(&record.file)).unwrap();
            assert!(read(0) == read(1), "{}", record.file);
        }
        // Every input released its pins once its last output shard needed them no more.
        assert_eq!(
            (pinned(&partial), pinned(&whole)),
            (vec![false; 3], vec![false; 3])
        );
    }

    /// The postings that the slices of a tier count within a small budget are the same for every
    /// thread count; a budget that holds those admitted loses none to a slice that lists more.
    #[test]
    fn slice_postings_exact() {
        let directory = tempfile::tempdir().unwrap();
        let inputs = write_entries(directory.path(), &sample_entries(6));
        let gate = PrefetchGate::new(PREFETCH_BG_LIMIT);
        let _guard = GateGuard(Arc::clone(&gate));
        let room = Arc::new(PostingRoom::new(INPUT_POSTING_CAP));
        let shards: Vec<InputShard> = (0..2)
            .map(|at| {
                let part = directory.path().join(format!("part{at}.jam"));
                let options = build_options(directory.path(), 2);
                build_shard(&inputs[3 * at..3 * at + 3], &part, &options).unwrap();
                open_one_input(Location::File(part), None, &gate, &room).unwrap()
            })
            .collect();
        let part: Vec<EntrySource> = (0..6)
            .map(|at| EntrySource {
                shard: at / 3,
                entry: at as u32 % 3,
            })
            .collect();
        let active = build_active_inputs(&shards, &part);
        let tier = MergeTier {
            overflow: false,
            key_bits: shards[0].manifest.parameters.key_widths().main,
            bucket_bits: 8,
            slice_bits: 4,
        };
        let table = |threads: usize, budget: usize| -> Vec<Vec<u8>> {
            let pool = rayon::ThreadPoolBuilder::new().num_threads(threads);
            let mut counter = SetCounter::with_seen(budget);
            count_postings(
                &active,
                tier,
                (&mut counter, budget),
                &pool.build().unwrap(),
            )
            .unwrap();
            counter.finish().postings().map(<[u8]>::to_vec).collect()
        };
        let (open, small) = (table(1, usize::MAX), table(1, 2 << 10));
        assert!(!small.is_empty() && small.len() < open.len());
        for threads in [2, 5] {
            assert!(table(threads, 2 << 10) == small, "{threads} threads");
            assert!(table(threads, 16 << 10) == open, "{threads} threads");
        }
    }

    /// The header of each seeds file counts the seed locations that its manifest and a walk over
    /// all its locator buckets find: direct builds, a merge, and splits that cut inputs; a
    /// sketch-only build counts none.
    #[test]
    fn header_locations_exact() {
        let directory = tempfile::tempdir().unwrap();
        let inputs = write_entries(directory.path(), &sample_entries(6));
        let check = |path: &Path| {
            let shard = Shard::open(path).unwrap();
            let manifest = shard.manifest().seed_locations;
            let totals = shard.seed_file().location_totals().unwrap();
            assert!(manifest > 0, "{}", path.display());
            assert_eq!(totals, (manifest, Some(manifest)), "{}", path.display());
        };
        let parts: Vec<PathBuf> = (0..3)
            .map(|at| {
                let part = directory.path().join(format!("part{at}.jam"));
                let options = build_options(directory.path(), 2);
                build_shard(&inputs[2 * at..2 * at + 2], &part, &options).unwrap();
                check(&part);
                part
            })
            .collect();
        for count in [1, 2, 4] {
            let output = directory.path().join(format!("out-{count}"));
            let options = ReshardOptions {
                split: Split::Shards(count),
                copy_sequences: false,
                threads: 2,
                temporary_directory: directory.path().to_path_buf(),
            };
            let index = reshard(&parts, &output, &options).unwrap();
            assert_eq!(index.shards.len(), count);
            for record in &index.shards {
                check(&output.join(&record.file));
            }
        }
        let sketch = directory.path().join("sketch.jam");
        let options = BuildOptions {
            sketch_only: true,
            ..build_options(directory.path(), 2)
        };
        build_shard(&inputs, &sketch, &options).unwrap();
        let seeds = SeedFile::open(Arc::new(std::fs::read(&sketch).unwrap())).unwrap();
        assert_eq!(seeds.location_totals().unwrap(), (0, None));
    }

    #[test]
    fn pinned_colors_read_and_crc_checked_once() {
        let directory = tempfile::tempdir().unwrap();
        let inputs = write_entries(directory.path(), &sample_entries(6));
        let path = directory.path().join("b0000.jam");
        build_shard(&inputs, &path, &build_options(directory.path(), 2)).unwrap();
        let backing = CountingSource::new(std::fs::read(&path).unwrap());
        let prefetch =
            PrefetchReader::with_chunks(Arc::clone(&backing) as Arc<dyn ReadAt>, 64, 2, None);
        let seeds = SeedFile::open(Arc::new(SharedPrefetch(prefetch))).unwrap();
        assert!(
            seeds
                .color_set_bytes()
                .is_some_and(|range| range.end - range.start > 64)
        );
        let pinned = seeds.extract_pinned_colors().unwrap();
        let first = Location::File(path).head().unwrap().manifest.entries.len() as u32;
        let last = (first..).find(|&id| seeds.read_color_sets([ColorSetId(id)]).is_err());
        let multi: Vec<ColorSetId> = (first..last.unwrap()).map(ColorSetId).collect();
        assert!(multi.len() > 1, "the fixture needs multi-entry color sets");
        let before = backing.reads.load(Ordering::SeqCst);
        let mut decoded = Vec::new();
        for &id in multi.iter().rev() {
            decoded.clear();
            pinned.decode_into(id, &mut decoded).unwrap();
            assert!(decoded.len() > 1);
        }
        assert_eq!(backing.reads.load(Ordering::SeqCst), before);
        // Verify PinnedSource(Vec<u8>) also checks page CRCs at most once via Vec<u8>::with_mapped.
        let bytes = std::fs::read(directory.path().join("b0000.jam")).unwrap();
        let raw_seeds = SeedFile::open(Arc::new(bytes)).unwrap();
        let _ = raw_seeds.read_color_sets(multi.iter().copied()).unwrap();
        let after_first = raw_seeds.page_crc_checks();
        assert!(after_first > 0);
        let _ = raw_seeds.read_color_sets(multi.iter().copied()).unwrap();
        assert_eq!(
            raw_seeds.page_crc_checks(),
            after_first,
            "mapped Vec<u8> color sets must not re-check CRCs on subsequent slices"
        );
    }

    #[test]
    fn reshard_parity_s3_in_and_direct_s3_multipart_out() {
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
        let reshard_opts = |shards, copy_sequences| ReshardOptions {
            split: Split::Shards(shards),
            copy_sequences,
            threads: 2,
            temporary_directory: directory.path().to_path_buf(),
        };

        // 1. Direct LocalFile vs PrefetchReader-wrapped InputShards (2 KiB chunks) across both
        // 1-shard (keep_all = true) and 2-shard (filtered !keep_all) splits: 100% byte-identical.
        let local_out = directory.path().join("local-copy");
        let local_index = reshard(
            &[part0.clone(), part1.clone()],
            &local_out,
            &reshard_opts(2, true),
        )
        .unwrap();

        let seq_shards: Vec<InputShard> = [&part0, &part1]
            .into_iter()
            .map(|path| {
                let head = Location::File(path.clone()).head().unwrap();
                let raw: Arc<dyn ReadAt> = Arc::new(LocalFile::open(path).unwrap());
                let prefetch = PrefetchReader::with_chunks(raw, 2048, 4, None);
                let wrapped: Arc<dyn ReadAt> = Arc::new(SharedPrefetch(Arc::clone(&prefetch)));
                let seeds = SeedFile::open(wrapped).unwrap();
                let pinned = Some(Arc::new(seeds.extract_pinned_colors().unwrap()));
                InputShard {
                    origin: InputOrigin::Local(std::fs::canonicalize(path).unwrap()),
                    manifest: head.manifest,
                    seeds,
                    prefetch: Some(prefetch),
                    pinned_colors: Mutex::new(pinned),
                }
            })
            .collect();
        let seq_out = directory.path().join("seq-copy");
        let seq_gate = PrefetchGate::new(PREFETCH_BG_LIMIT);
        let _seq_guard = GateGuard(Arc::clone(&seq_gate));
        let seq_index = reshard_opened_shards(
            &seq_shards,
            OutputTarget::Local(&seq_out),
            &reshard_opts(2, true),
            None,
            &pool,
            &seq_gate,
        )
        .unwrap();
        assert_eq!(seq_index, local_index);
        for record in &local_index.shards {
            assert_eq!(
                std::fs::read(seq_out.join(&record.file)).unwrap(),
                std::fs::read(local_out.join(&record.file)).unwrap(),
                "{}",
                record.file
            );
            let jamseq = record.file.replace(".jam", ".jamseq");
            assert_eq!(
                std::fs::read(seq_out.join(&jamseq)).unwrap(),
                std::fs::read(local_out.join(&jamseq)).unwrap(),
                "{jamseq}"
            );
        }

        // 2. End-to-end S3 streaming reshard (both local output and direct S3 multipart output!).
        let (server, seen) = serve_store(&store);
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

        // 2a. Missing --sequence-base with --copy-sequences OFF fails cleanly.
        let err = reshard_opts(2, false)
            .reshard_locations(&s3_inputs, &directory.path().join("s3-missing-base"), None)
            .unwrap_err()
            .to_string();
        assert!(
            err.contains("--sequence-base") && err.contains("--copy-sequences"),
            "{err}"
        );

        // 2b. S3 inputs with --copy-sequences ON match local output byte for byte.
        let s3_copy_out = directory.path().join("s3-copy");
        let s3_copy_index = reshard_opts(2, true)
            .reshard_locations(&s3_inputs, &s3_copy_out, None)
            .unwrap();
        assert_eq!(s3_copy_index, local_index);
        for record in &local_index.shards {
            assert_eq!(
                std::fs::read(s3_copy_out.join(&record.file)).unwrap(),
                std::fs::read(local_out.join(&record.file)).unwrap()
            );
        }

        // 2c. S3 inputs -> local output with --sequence-base, compared against S3 inputs -> DIRECT
        // S3 multipart upload (4 KiB parts, zero local files!) for BOTH 1-shard (keep_all) and
        // 2-shard (filtered) splits.
        for shards_n in [1usize, 2usize] {
            let local_ref_dir = directory.path().join(format!("s3-ref-{shards_n}"));
            let s3_prefix = format!("s3://bucket/indexes/shards/direct-{shards_n}");
            let local_ref_idx = reshard_opts(shards_n, false)
                .reshard_locations(&s3_inputs, &local_ref_dir, Some(&s3_prefix))
                .unwrap();
            let direct_idx = reshard_opts(shards_n, false)
                .reshard_locations_to_s3_inner(&s3_inputs, &s3_prefix, &s3, None, Some(4096))
                .unwrap();
            assert_eq!(direct_idx, local_ref_idx);
            let stored_dir = store.join(format!("indexes/shards/direct-{shards_n}"));
            assert_eq!(
                std::fs::read(stored_dir.join(INDEX_FILE)).unwrap(),
                std::fs::read(local_ref_dir.join(INDEX_FILE)).unwrap()
            );
            for record in &direct_idx.shards {
                assert_eq!(
                    std::fs::read(stored_dir.join(&record.file)).unwrap(),
                    std::fs::read(local_ref_dir.join(&record.file)).unwrap(),
                    "direct S3 multipart shard {} (shards={shards_n}) must match local byte-for-byte",
                    record.file
                );
                let loc = Location::s3(&format!("{s3_prefix}/{}", record.file), &s3).unwrap();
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
        }

        // 2d. Direct S3 output rejects --copy-sequences cleanly.
        assert!(
            reshard_opts(1, true)
                .reshard_locations_to_s3(&s3_inputs, "s3://bucket/indexes/shards/bad", &s3, None)
                .is_err()
        );

        // 2e. S3 index directory input (index.json from direct-2) reshards identically.
        let s3_dir_in =
            [Location::s3("s3://bucket/indexes/shards/direct-2/index.json", &s3).unwrap()];
        let s3_dir_out = directory.path().join("s3-from-dir");
        let s3_dir_index = reshard_opts(2, true)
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
        assert!(
            requests.iter().all(|req| req.method != "HEAD"),
            "unexpected HEAD S3 requests: {requests:?}"
        );
    }

    #[test]
    fn prefetch_reader_panic_unwind_wakes_waiters_and_refetches() {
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
        let reader = SharedPrefetch(PrefetchReader::with_chunks(backing, 512, 2, None));

        let panicked = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            let mut buf = [0u8; 64];
            let _ = reader.read_exact_at(1_024, &mut buf);
        }));
        assert!(panicked.is_err());

        // After panic unwind, FlightGuard removed the Loading slot so the next read refetches.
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

        let err = opts(false)
            .reshard_locations(
                &mixed,
                &directory.path().join("mixed-rejected"),
                Some("s3://bucket/shards/s00"),
            )
            .unwrap_err()
            .to_string();
        assert!(err.contains("--copy-sequences"), "{err}");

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

        assert!(s3_input_location("s3://", &s3).is_err());
        assert!(s3_input_location("s3:///", &s3).is_err());

        let requests = seen.lock().unwrap();
        assert!(requests.iter().all(|req| req.method == "GET"));
    }

    #[test]
    fn slices_run_parallel() {
        // A 4-party barrier only completes when 4 workers overlap inside `produce`.
        let barrier = Barrier::new(4);
        let mut seen = Vec::new();
        run_sliding_slices(
            16,
            4,
            8,
            |slice| {
                if slice < 4 {
                    barrier.wait();
                }
                Ok(slice * 3)
            },
            |_| 8,
            |slice, val| {
                seen.push((slice, val));
                Ok(())
            },
        )
        .unwrap();
        assert_eq!(seen.len(), 16);
        for (slice, &(got, val)) in seen.iter().enumerate() {
            assert_eq!((got, val), (slice, slice * 3));
        }

        // Oversized head-of-line slices still make progress without deadlocking under byte cap.
        let mut big_seen = Vec::new();
        run_sliding_slices(
            6,
            3,
            6,
            Ok,
            |_| SLICE_MEMORY_CAP + 1,
            |slice, val| {
                big_seen.push((slice, val));
                Ok(())
            },
        )
        .unwrap();
        assert_eq!(big_seen, (0..6).map(|s| (s, s)).collect::<Vec<_>>());

        // Producer error, consumer error, and producer panic must wake blocked drivers cleanly.
        let prod_err = run_sliding_slices(
            32,
            4,
            8,
            |slice| {
                if slice == 3 {
                    return Err(IndexError::Input("injected producer error".into()));
                }
                Ok(slice)
            },
            |_| 8,
            |_, _| Ok(()),
        )
        .unwrap_err()
        .to_string();
        assert!(prod_err.contains("injected producer error"), "{prod_err}");

        let cons_err = run_sliding_slices(
            32,
            4,
            8,
            Ok,
            |_| 8,
            |slice, _| {
                if slice == 2 {
                    return Err(IndexError::Input("injected consumer error".into()));
                }
                Ok(())
            },
        )
        .unwrap_err()
        .to_string();
        assert!(cons_err.contains("injected consumer error"), "{cons_err}");

        let panicked = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            let _ = run_sliding_slices(
                32,
                4,
                8,
                |slice| {
                    if slice == 1 {
                        panic!("injected producer panic");
                    }
                    Ok(slice)
                },
                |_| 8,
                |_, _| Ok(()),
            );
        }));
        assert!(panicked.is_err());
    }

    #[test]
    fn replay_spills_exact() {
        let dir = tempfile::tempdir().unwrap();
        let mut store = ReplayStore::new(4, 16, Some(dir.path().to_path_buf()));
        let payloads: Vec<Vec<u8>> = (0..4)
            .map(|i| vec![(i * 37 + 11) as u8; i * 1_500])
            .collect();
        for (slice, raw) in payloads.iter().enumerate() {
            let comp = compress_replay(raw).unwrap();
            store.store(slice, comp, raw.len()).unwrap();
        }
        assert!(store.spill_file.is_some());
        for (slice, expected) in payloads.iter().enumerate() {
            assert_eq!(
                store.take_raw(slice).unwrap().as_deref(),
                Some(&expected[..])
            );
        }
        // Without a spill directory, excess slices degrade cleanly to streaming (`None`).
        let mut s3_store = ReplayStore::new(2, 16, None);
        let big = vec![7u8; 4_096];
        let comp = compress_replay(&big).unwrap();
        s3_store.store(0, comp, big.len()).unwrap();
        assert_eq!(s3_store.take_raw(0).unwrap(), None);
    }

    #[test]
    fn fanout_split_exact() {
        let directory = tempfile::tempdir().unwrap();
        let entries = sample_entries(10);
        let inputs = write_entries(directory.path(), &entries);
        let whole = directory.path().join("whole.jam");
        build_shard(&inputs, &whole, &build_options(directory.path(), 2)).unwrap();

        // 1. Multi-wave split (10 outputs > FANOUT_WAVE = 8) with copy_sequences matches direct
        // builds bit-for-bit on seeds_sha256, stored_seeds, color_sets, and seed_locations.
        let out_multi = directory.path().join("split-10");
        let idx_multi = reshard(
            std::slice::from_ref(&whole),
            &out_multi,
            &ReshardOptions {
                split: Split::Shards(10),
                copy_sequences: true,
                threads: 3,
                temporary_directory: directory.path().to_path_buf(),
            },
        )
        .unwrap();
        assert_eq!(idx_multi.shards.len(), 10);
        for (i, rec) in idx_multi.shards.iter().enumerate() {
            let direct = directory.path().join(format!("direct-{i}.jam"));
            let want =
                build_shard(&inputs[i..=i], &direct, &build_options(directory.path(), 2)).unwrap();
            let got = Shard::open(&out_multi.join(&rec.file))
                .unwrap()
                .manifest()
                .clone();
            assert_eq!(got.seeds_sha256, want.seeds_sha256, "shard {i}");
            assert_eq!(got.stored_seeds, want.stored_seeds, "shard {i}");
            assert_eq!(got.color_sets, want.color_sets, "shard {i}");
            assert_eq!(got.seed_locations, want.seed_locations, "shard {i}");
        }

        // 2. Single-wave split (1 -> 4) matches both pinned and forced-unpinned execution, and
        // matches single-thread execution byte-for-byte.
        let gate = PrefetchGate::new(PREFETCH_BG_LIMIT);
        let _guard = GateGuard(Arc::clone(&gate));
        let pool1 = rayon::ThreadPoolBuilder::new()
            .num_threads(1)
            .build()
            .unwrap();
        let pool4 = rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap();
        let opts = ReshardOptions {
            split: Split::Shards(4),
            copy_sequences: false,
            threads: 4,
            temporary_directory: directory.path().to_path_buf(),
        };
        let pinned_out = directory.path().join("split-4-pinned");
        let unpinned_out = directory.path().join("split-4-unpinned");
        let one_thread_out = directory.path().join("split-4-t1");
        let shards_pinned = pool4
            .install(|| open_input_locations(&[Location::File(whole.clone())], &gate))
            .unwrap();
        let idx_pinned = reshard_opened_shards(
            &shards_pinned,
            OutputTarget::Local(&pinned_out),
            &opts,
            None,
            &pool4,
            &gate,
        )
        .unwrap();
        let shards_unpinned = pool4
            .install(|| open_input_locations(&[Location::File(whole.clone())], &gate))
            .unwrap();
        shards_unpinned[0].drop_pinned_colors();
        let idx_unpinned = reshard_opened_shards(
            &shards_unpinned,
            OutputTarget::Local(&unpinned_out),
            &opts,
            None,
            &pool4,
            &gate,
        )
        .unwrap();
        let shards_t1 = pool1
            .install(|| open_input_locations(&[Location::File(whole)], &gate))
            .unwrap();
        let idx_t1 = reshard_opened_shards(
            &shards_t1,
            OutputTarget::Local(&one_thread_out),
            &opts,
            None,
            &pool1,
            &gate,
        )
        .unwrap();
        assert_eq!(idx_pinned, idx_unpinned);
        assert_eq!(idx_pinned, idx_t1);
        for rec in &idx_pinned.shards {
            let a = std::fs::read(pinned_out.join(&rec.file)).unwrap();
            let b = std::fs::read(unpinned_out.join(&rec.file)).unwrap();
            let c = std::fs::read(one_thread_out.join(&rec.file)).unwrap();
            assert_eq!(a, b, "pinned vs unpinned {}", rec.file);
            assert_eq!(a, c, "4 threads vs 1 thread {}", rec.file);
        }

        // 3. Sketch-only fan-out (1 -> 4) matches direct sketch-only builds bit-for-bit.
        let sketch_whole = directory.path().join("sketch-whole.jam");
        let sketch_opts = BuildOptions {
            sketch_only: true,
            ..build_options(directory.path(), 2)
        };
        build_shard(&inputs[..4], &sketch_whole, &sketch_opts).unwrap();
        let sketch_out = directory.path().join("sketch-split-4");
        let sketch_idx = reshard(&[sketch_whole], &sketch_out, &opts).unwrap();
        for (i, rec) in sketch_idx.shards.iter().enumerate() {
            let direct = directory.path().join(format!("sketch-direct-{i}.jam"));
            let want = build_shard(&inputs[i..=i], &direct, &sketch_opts).unwrap();
            let got = Shard::open(&sketch_out.join(&rec.file))
                .unwrap()
                .manifest()
                .clone();
            assert_eq!(got.seeds_sha256, want.seeds_sha256, "sketch shard {i}");
        }
    }

    #[test]
    fn reshard_many_s3_inputs_few_threads_matches_single_thread() {
        let directory = tempfile::tempdir().unwrap();
        let entries = sample_entries(24);
        let inputs = write_entries(directory.path(), &entries);
        let store = directory.path().join("store");
        let base_opts = BuildOptions {
            bucket_bits: Some(8),
            ..build_options(directory.path(), 2)
        };
        let mut s3_urls = Vec::with_capacity(inputs.len());
        for (idx, input) in inputs.iter().enumerate() {
            let batch_dir = store.join(format!("batches/b{idx:04}"));
            std::fs::create_dir_all(&batch_dir).unwrap();
            let path = batch_dir.join(format!("b{idx:04}.jam"));
            build_shard(std::slice::from_ref(input), &path, &base_opts).unwrap();
            s3_urls.push(format!("s3://bucket/batches/b{idx:04}/b{idx:04}.jam"));
        }
        let (server, _) = serve_store(&store);
        let s3 = S3Config::new(
            "local",
            Some(&server.address),
            true,
            S3Limits::default(),
            runtime(),
        )
        .unwrap()
        .unsigned();
        let s3_inputs: Vec<Location> = s3_urls
            .iter()
            .map(|url| Location::s3(url, &s3).unwrap())
            .collect();
        let make_opts = |threads| ReshardOptions {
            split: Split::Shards(1),
            copy_sequences: false,
            threads,
            temporary_directory: directory.path().to_path_buf(),
        };
        let out_1 = directory.path().join("out-t1");
        let out_4 = directory.path().join("out-t4");
        let idx_1 = make_opts(1)
            .reshard_locations(&s3_inputs, &out_1, Some("s3://bucket/shards/s00"))
            .unwrap();
        let idx_4 = make_opts(4)
            .reshard_locations(&s3_inputs, &out_4, Some("s3://bucket/shards/s00"))
            .unwrap();
        assert_eq!(idx_4, idx_1);
        assert_eq!(
            std::fs::read(out_4.join("shard-0000.jam")).unwrap(),
            std::fs::read(out_1.join("shard-0000.jam")).unwrap()
        );

        // Also force `slice_bits = 4` (16 slices > S3_SLICE_WINDOW = 8) directly through
        // `count_tier` over the 24 S3 PrefetchReader inputs with a 4-thread pool.
        let pool_1 = rayon::ThreadPoolBuilder::new()
            .num_threads(1)
            .build()
            .unwrap();
        let pool_4 = rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap();
        let gate = PrefetchGate::new(PREFETCH_BG_LIMIT);
        let _gate_guard = GateGuard(Arc::clone(&gate));
        let opened = pool_4
            .install(|| open_input_locations(&s3_inputs, &gate))
            .unwrap();
        let sources: Vec<EntrySource> = (0..opened.len())
            .map(|shard| EntrySource { shard, entry: 0 })
            .collect();
        let active = build_active_inputs(&opened, &sources);
        let seeds_1 = AtomicU64::new(0);
        let seeds_4 = AtomicU64::new(0);
        let counter_1 = ColorCounter::new();
        let counter_4 = ColorCounter::new();
        let widths = opened[0].manifest.parameters.key_widths();
        let tier = MergeTier {
            slice_bits: 4,
            ..MergeTier::new(false, widths, 0, 4)
        };
        count_tier(&active, tier, &seeds_1, &counter_1, 24, &pool_1).unwrap();
        count_tier(&active, tier, &seeds_4, &counter_4, 24, &pool_4).unwrap();
        assert_eq!(
            seeds_4.load(Ordering::Relaxed),
            seeds_1.load(Ordering::Relaxed)
        );
        assert!(seeds_4.load(Ordering::Relaxed) > 0);
        let c1 = counter_1.finish(24).unwrap();
        let c4 = counter_4.finish(24).unwrap();
        assert_eq!(c4.len(), c1.len());
    }

    #[test]
    fn prefetch_drains_shutdown() {
        // 1. PrefetchGate bounds concurrency and rejects new work after drain.
        let cap_gate = PrefetchGate::new(2);
        let p1 = cap_gate.try_enter().unwrap();
        let p2 = cap_gate.try_enter().unwrap();
        assert!(cap_gate.try_enter().is_none());
        drop(p1);
        let p3 = cap_gate.try_enter().unwrap();
        drop((p2, p3));
        cap_gate.drain();
        assert!(cap_gate.try_enter().is_none());

        // 2. GateGuard drains an in-flight background prefetch using a Tokio timer before the
        // local Runtime shuts down (prevents `time/entry.rs` shutdown panics).
        struct TimedSource {
            data: Vec<u8>,
            handle: tokio::runtime::Handle,
            entered: Arc<Barrier>,
            release: Arc<(Mutex<bool>, Condvar)>,
            done: Arc<AtomicBool>,
        }

        impl ReadAt for TimedSource {
            fn read_exact_at(&self, offset: u64, buffer: &mut [u8]) -> io::Result<()> {
                if offset >= 1024 {
                    self.entered.wait();
                    let (lock, cvar) = &*self.release;
                    let deadline = std::time::Instant::now() + std::time::Duration::from_secs(5);
                    let mut ready = lock.lock().unwrap();
                    while !*ready {
                        let wait = deadline.saturating_duration_since(std::time::Instant::now());
                        assert!(!wait.is_zero(), "timed out waiting for shutdown release");
                        let (next, _) = cvar.wait_timeout(ready, wait).unwrap();
                        ready = next;
                    }
                    drop(ready);
                    // Exercise the Tokio timer driver while GateGuard::drop waits for drain.
                    self.handle
                        .block_on(tokio::time::sleep(std::time::Duration::from_millis(5)));
                    self.done.store(true, Ordering::Release);
                }
                let end = checked_end(offset, buffer.len(), self.data.len() as u64)?;
                buffer.copy_from_slice(&self.data[offset as usize..end as usize]);
                Ok(())
            }

            fn size(&self) -> u64 {
                self.data.len() as u64
            }
        }

        let rt = tokio::runtime::Builder::new_multi_thread()
            .worker_threads(2)
            .enable_all()
            .build()
            .unwrap();
        let entered = Arc::new(Barrier::new(2));
        let release = Arc::new((Mutex::new(false), Condvar::new()));
        let done = Arc::new(AtomicBool::new(false));
        let source = Arc::new(TimedSource {
            data: vec![7u8; 4096],
            handle: rt.handle().clone(),
            entered: Arc::clone(&entered),
            release: Arc::clone(&release),
            done: Arc::clone(&done),
        });
        let gate = PrefetchGate::new(2);
        let guard = GateGuard(Arc::clone(&gate));
        let prefetch = PrefetchReader::with_gate(
            source as Arc<dyn ReadAt>,
            1024,
            4,
            Some(rt.handle().clone()),
            Arc::clone(&gate),
        );
        prefetch.set_prefetch_bounds(std::iter::once(0..4096));
        let reader = SharedPrefetch(prefetch);
        let mut buf = [0u8; 64];
        reader.read_exact_at(0, &mut buf).unwrap();
        entered.wait();
        let drop_done = Arc::clone(&done);
        let drainer = std::thread::spawn(move || {
            drop(guard);
            assert!(
                drop_done.load(Ordering::Acquire),
                "guard returned before in-flight prefetch finished"
            );
        });
        let deadline = std::time::Instant::now() + std::time::Duration::from_secs(5);
        while !gate.is_stopped() {
            assert!(
                std::time::Instant::now() < deadline,
                "timed out waiting for gate shutdown"
            );
            std::thread::sleep(std::time::Duration::from_millis(1));
        }
        assert!(!done.load(Ordering::Acquire));
        assert!(!drainer.is_finished());
        {
            let (lock, cvar) = &*release;
            *lock.lock().unwrap() = true;
            cvar.notify_all();
        }
        drainer.join().unwrap();
        assert!(done.load(Ordering::Acquire));
        drop(reader);
        drop(rt);
    }
}
