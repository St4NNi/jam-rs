//! The driver of one search against one shard: it connects the stages, streams the entry events,
//! and sums the work.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::align_stage::{
    AlignStageConfig, AlignStageError, AlignStageWorkspace, AlignWork, AlignedEntry, EntryRequest,
    ExactReuse, KeptContigs, Limit, Limited, PreparedQuery, ReuseCounts, align_entry_par,
    align_packed_entry, align_shared_entry,
};
use super::control::{SearchControl, Stopped};
use super::error::SearchError;
use super::events::{Completion, DropReason, EntryEvent, LimitNote, SearchStage};
use super::locate_stage::{
    GroupHints, HINT_BYTES, Hits, LOCATION_LIMIT, LocateOutcome, LocateRequest, LocateWork,
    LocateWorkspace, ahead_bytes, batch_size, entry_ranges, frequent_locations,
    frequent_slice_groups, hint_slice, locate_hits, merge_entry_locations, prefetch_batch,
    read_slice, share_locators,
};
use super::located::{ContigWindows, LocatedEntry};
use super::query::{
    LookupFilter, MadeLookups, QueryKmers, SharedBatch, batch_lookups, batch_metadata, held_slot,
    lookup_bound, lookup_waves, lookups_bytes,
};
use super::seed_mismatches::{LookupPlan, lookup_plan, search_bound, target_length};
use super::sketch_stage::{
    CHUNK_SEEDS, ColorCache, PossibleEntry, SketchLimits, SketchWork, held_seed, held_seeds_sorted,
    keep_found_filtered, sketch_stage_known,
};
use super::times::{PartStart, PartTime, SearchTimes};
use crate::FastMap;
use crate::align::{ChainAlignCache, Interval};
use crate::decide::DecisionRule;
use crate::index::{PackedSequence, SeedFile, Shard, StoredSeed};
use crate::loss::{MaxMiss, MissModel};
use crate::seeds::{SeedScheme, Seeder, low_complexity_mask};
use crate::storage::{ReadCost, lock};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::mpsc::SyncSender;
use std::sync::{Arc, Mutex, OnceLock};
use std::time::Instant;

/// The settings of one search.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SearchConfig {
    /// The last stage that runs.
    pub last_stage: SearchStage,
    /// The rule that reports an entry; its query coverage and identity also drive the pruning.
    pub rule: DecisionRule,
    /// The largest total chance of missing a qualifying entry: the seed miss bound, plus what the
    /// coverage bound may spend. Stages 1 and 2 share one fixed allowance and stage 2 sees a subset
    /// of the hits, so one share covers both.
    pub max_miss: MaxMiss,
    /// A seed held by more entries is not expanded in stage 1. `None` takes 1% of the shard's
    /// entries, at least `MIN_FREQUENT_LIMIT`.
    pub frequent_seed_entries: Option<u64>,
    /// The most seed hits stage 1 holds; seeds over it count as frequent.
    pub max_seed_hits: u64,
    /// Bases added on each side of a candidate bin to make an alignment window.
    pub flank: u64,
    /// Worker threads; 0 uses the current thread pool.
    pub threads: usize,
    /// An entry that is left out after stage 1 and gets no events, such as the indexed record
    /// of the query itself.
    pub skip_entry: Option<u32>,
    /// Whether raising a limit in stage 3 flushes the shared contig-table cache. Disabled when
    /// concurrent server requests share the cache so one raise does not evict active searches.
    pub pause_tables_on_raise: bool,
    /// Whether the decoded blocks of a cluster leave the shared cache with its last candidate, as
    /// for a search that no other follows. Else they stay for the next search until others need
    /// the room.
    pub release_clusters: bool,
    /// The settings of stage 3.
    pub align: AlignStageConfig,
}

/// The sketch bytes per lookup above which a shared lookup pass pays. A query's own pass reads up
/// to its whole sketch part, at about 0.3 ns per byte on CephFS, and the shared pass makes its
/// lookups a second time, at about 70 ns each (measured on worm): 230 bytes, rounded up.
const SKETCH_BYTES_PER_LOOKUP: u64 = 256;
/// Maximum number of candidates whose reads are requested ahead of the workers.
pub(super) const ENTRIES_AHEAD: usize = 512;

/// Candidate entries whose seed locations stage 2 reads and holds at once.
const LOCATE_SLICE: usize = 4096;

/// Query bases from which stage 3 aligns contigs of equal complete input once per search. A
/// shorter query aligns a window in about the time that reading, hashing and comparing it for
/// reuse takes, so reuse only slowed such queries down on draft genomes.
const REUSE_QUERY_BASES: u64 = 16 << 10;

/// The least frequent-seed limit that `SearchConfig::frequent_seed_entries` takes by default.
pub const MIN_FREQUENT_LIMIT: u64 = 32;

impl Default for SearchConfig {
    fn default() -> Self {
        Self {
            last_stage: SearchStage::Align,
            rule: DecisionRule::default(),
            max_miss: MaxMiss::default(),
            frequent_seed_entries: None,
            // 32 Mi pairs of entry and query k-mer, 256 MiB.
            max_seed_hits: 1 << 25,
            flank: 8_192,
            threads: 0,
            skip_entry: None,
            pause_tables_on_raise: true,
            release_clusters: false,
            align: AlignStageConfig::default(),
        }
    }
}

impl SearchConfig {
    /// Checks that the settings make sense.
    pub fn validate(&self) -> Result<(), SearchError> {
        self.rule.validate()?;
        if self.flank == 0 {
            return Err(SearchError::InvalidConfig("the flank must be at least 1"));
        }
        self.align.validate()?;
        Ok(())
    }
}

/// The work of one search and how it ended.
#[derive(Debug)]
pub struct SearchSummary {
    pub query_length: u64,
    /// The lookup level: 0 exact, 1 one mismatch, 2 two mismatches, 3 also one indel.
    pub seed_mismatches: u8,
    pub completion: Completion,
    pub sketch: SketchWork,
    pub locate: LocateWork,
    pub align: AlignStageWork,
    /// Wall seconds, CPU seconds and major page faults of the parts of the search.
    pub times: SearchTimes,
    /// A note for each entry that passed a limit of stage 3 and was decided once the limit
    /// was raised.
    pub raised: Vec<LimitNote>,
    /// A note for each entry that passed a limit of stage 3 that the memory budget could not
    /// raise, so the entry was decided within its limits (or, should even that fail, not
    /// decided).
    pub limited: Vec<LimitNote>,
}

/// The seed keys held by the sketch, found by `Searcher::prepare_kmers` for a batch of queries,
/// and one query's share of the time of the pass.
#[derive(Clone, Debug)]
pub struct PreparedKmers {
    seeds: Arc<BatchSeeds>,
    index: usize,
    time: PartTime,
}

/// A batch can release its seeds when a stage 3 retry needs their memory.
type BatchSeeds = Mutex<Option<Arc<HeldSeeds>>>;

/// The stored seeds of the held seed keys of a batch, ascending by key, and their bit filter.
#[derive(Debug)]
struct HeldSeeds {
    held: Vec<(u64, StoredSeed)>,
    bits: HeldBits,
    lookups: Vec<Mutex<Option<SharedBatch>>>,
    colors: Option<ColorCache>,
    bytes: u64,
}

impl PreparedKmers {
    /// Each successful part of a split batch occupies a contiguous run of queries.
    pub(crate) fn batches(items: &[Option<Self>]) -> impl Iterator<Item = &Self> {
        let mut previous = None;
        items.iter().flatten().filter(move |item| {
            let current = Arc::as_ptr(&item.seeds);
            previous.replace(current) != Some(current)
        })
    }

    /// The held seeds, once a search of the batch let them go `None`.
    fn held(&self) -> Option<Arc<HeldSeeds>> {
        lock(&self.seeds).clone()
    }

    pub(crate) fn held_bytes(&self) -> u64 {
        self.held().map_or(0, |seeds| seeds.bytes)
    }

    pub(crate) fn has_lookups(&self) -> bool {
        self.held()
            .is_some_and(|held| lock(&held.lookups[self.index]).is_some())
    }

    /// Whether the held seeds of the batch are still kept, in tests.
    #[cfg(test)]
    pub(super) fn holds_seeds(&self) -> bool {
        self.held().is_some()
    }

    /// A weak reference to the held seeds, which ends once they are dropped, in tests.
    #[cfg(test)]
    pub(super) fn seeds_weak(&self) -> Option<std::sync::Weak<impl Sized + use<>>> {
        self.held().map(|held| Arc::downgrade(&held))
    }
}

/// What a batch of queries keeps for its later searches in all shards: the held seeds of each
/// shard, the lookups made once for each seed scheme of the query, and the read hints of the
/// queries searched at the same time.
#[derive(Clone, Copy, Default)]
pub struct BatchParts<'a> {
    pub seeds: &'a [Option<PreparedKmers>],
    pub shared: &'a [Option<SharedQuery>],
    /// The hints that the queries of a group searched at the same time gave in every shard.
    pub hints: Option<&'a GroupHints>,
    /// Called with these parts once they are let go, before the first raise, in tests.
    #[cfg(test)]
    pub raising: Option<&'a (dyn Fn(&BatchParts<'_>) + Sync)>,
}

impl BatchParts<'_> {
    /// The most bytes that the `hints` of one group keep.
    pub const HINT_BYTES: u64 = HINT_BYTES;

    fn let_go(&self) {
        for prepared in self.seeds.iter().flatten() {
            drop(lock(&prepared.seeds).take());
        }
        for shared in self.shared.iter().flatten() {
            drop(lock(&shared.lookups).take());
        }
        if let Some(hints) = self.hints {
            hints.clear();
        }
    }

    /// Whether any held seeds, lookups made once or hints are still kept, in tests.
    #[cfg(test)]
    pub fn holds_any(&self) -> bool {
        let seeds = self.seeds.iter().flatten().any(PreparedKmers::holds_seeds);
        let hints = self.hints.is_some_and(GroupHints::holds_any);
        seeds || hints || self.shared.iter().flatten().any(SharedQuery::holds_lookups)
    }
}

/// One bit for each value of the top bits of a hash of a seed key, set for the held keys, about 16
/// bits per held key: a lookup whose bit is clear is not held, so most need no binary search.
#[derive(Debug)]
pub(super) struct HeldBits {
    words: Vec<u64>,
    /// Right shift of the hash of a seed key that gives its bit, as `held_slot` takes it.
    shift: u32,
}

impl HeldBits {
    fn new(held: &[(u64, StoredSeed)]) -> Self {
        let slots = (held.len() as u64).saturating_mul(16).next_power_of_two();
        let bits = slots.trailing_zeros().clamp(6, 64);
        let shift = 64 - bits;
        let mut words = vec![0u64; 1 << (bits - 6)];
        for &(key, _) in held {
            let slot = held_slot(key, shift);
            words[(slot / 64) as usize] |= 1 << (slot % 64);
        }
        Self { words, shift }
    }

    #[inline(always)]
    pub(super) fn prefetch(&self, key: u64) -> HeldProbe<'_> {
        let slot = held_slot(key, self.shift);
        let word = &self.words[(slot / 64) as usize];
        #[cfg(target_arch = "x86_64")]
        {
            use std::arch::x86_64::{_MM_HINT_T0, _mm_prefetch};
            // SAFETY: SSE is available on x86_64 and the referenced word is live.
            unsafe { _mm_prefetch::<_MM_HINT_T0>(std::ptr::from_ref(word).cast()) };
        }
        HeldProbe {
            word,
            mask: 1 << (slot % 64),
        }
    }

    /// Whether the seed key `key` may be held; false only when it is not.
    #[cfg(test)]
    fn may_hold(&self, key: u64) -> bool {
        let slot = held_slot(key, self.shift);
        (self.words[(slot / 64) as usize] >> (slot % 64)) & 1 == 1
    }
}

#[derive(Clone, Copy)]
pub(super) struct HeldProbe<'a> {
    word: &'a u64,
    mask: u64,
}

impl HeldProbe<'_> {
    #[inline(always)]
    pub(super) fn allows(self) -> bool {
        self.word & self.mask != 0
    }
}

/// Lazily built stage 3 query tables, shared across threads and across shards via `SharedQuery`.
#[derive(Default)]
struct PreparedSlot {
    built: OnceLock<PreparedQuery>,
    init: Mutex<()>,
}

impl PreparedSlot {
    fn get_or_build(
        &self,
        query: &[u8],
        circular: bool,
        config: &AlignStageConfig,
        masked: &[Interval],
    ) -> Result<&PreparedQuery, AlignStageError> {
        if let Some(prepared) = self.built.get() {
            return Ok(prepared);
        }
        let _guard = lock(&self.init);
        if let Some(prepared) = self.built.get() {
            return Ok(prepared);
        }
        // Build without Rayon while holding `self.init` so work stealing cannot re-enter this
        // lock on the same thread and deadlock the pool.
        let mut prepared = PreparedQuery::new_serial(query, circular, config)?;
        prepared.low_complexity = masked.to_vec();
        Ok(self.built.get_or_init(|| prepared))
    }

    #[cfg(test)]
    fn is_built(&self) -> bool {
        self.built.get().is_some()
    }
}

/// Stage 3 query preparation handle for one search, built on demand on the first located entry.
#[derive(Clone, Copy)]
struct LazyPrepared<'a> {
    query: &'a [u8],
    circular: bool,
    config: &'a AlignStageConfig,
    masked: &'a [Interval],
    slot: &'a PreparedSlot,
}

const PARALLEL_PREP_MIN: usize = 100_000;

impl<'a> LazyPrepared<'a> {
    /// Only the search that owns a private slot calls this, before launching entry workers.
    /// A failed build stays lazy so a dropped candidate cannot change the search outcome.
    fn prepare(&self) {
        if self.query.len() >= PARALLEL_PREP_MIN
            && rayon::current_thread_index().is_some()
            && let Ok(mut prepared) = PreparedQuery::new(self.query, self.circular, self.config)
        {
            prepared.low_complexity = self.masked.to_vec();
            let _ = self.slot.built.set(prepared);
        }
    }

    fn get(&self) -> Result<&'a PreparedQuery, AlignStageError> {
        self.slot
            .get_or_build(self.query, self.circular, self.config, self.masked)
    }
}

/// The parts of the search of one query that depend only on the query, its settings and the
/// seed scheme, made by `Searcher::share_query_for` once for all shards of that scheme.
pub struct SharedQuery {
    scheme: SeedScheme,
    length: usize,
    circular: bool,
    /// The settings it was made with, without the entry to leave out.
    config: SearchConfig,
    masked: Vec<Interval>,
    /// The query prepared lazily for stage 3, which depends on the query and the align settings
    /// only, so the parts of all seed schemes of the query share it.
    prepared: Option<Arc<PreparedSlot>>,
    /// The lookups of the plan that the shards of the scheme may hold, until a search of the
    /// query raises a limit of stage 3 and lets them go.
    lookups: Mutex<Option<Arc<SharedLookups>>>,
}

/// The lookups of a query made once for all shards of its seed scheme.
struct SharedLookups {
    /// The kept lookups with their query starts, ascending by seed key.
    kept: Vec<(u64, u32)>,
    /// The query k-mers.
    exact: u64,
    /// All lookups made, kept or not.
    made: MadeLookups,
}

impl SharedLookups {
    /// Sorting by both key and position lets each shard keep its subsequence in order.
    fn new(mut kept: Vec<(u64, u32)>, exact: u64, made: MadeLookups, max_bytes: u64) -> Self {
        // The radix buckets can together use one extra copy.
        // Unfiltered reservations can be smaller.
        let slots = max_bytes / size_of::<(u64, u32)>() as u64;
        if (kept.capacity() + kept.len()) as u64 <= slots {
            crate::radix::sort_pairs(&mut kept);
        } else {
            kept.par_sort_unstable();
        }
        Self { kept, exact, made }
    }
}

impl SharedQuery {
    /// Whether the lookups made once are still kept, in tests.
    #[cfg(test)]
    pub(super) fn holds_lookups(&self) -> bool {
        lock(&self.lookups).is_some()
    }

    /// The bytes that the kept lookups take.
    pub(super) fn kept_bytes(&self) -> Option<u64> {
        let lookups = lock(&self.lookups).clone()?;
        Some((lookups.kept.capacity() * size_of::<(u64, u32)>()) as u64)
    }

    /// Whether stage 3 query tables have been built, in tests.
    #[cfg(test)]
    pub(super) fn is_prepared(&self) -> bool {
        self.prepared.as_ref().is_some_and(|slot| slot.is_built())
    }

    /// Whether both parts hold the same prepared query slot, in tests.
    #[cfg(test)]
    pub(super) fn same_prepared(&self, other: &SharedQuery) -> bool {
        match (&self.prepared, &other.prepared) {
            (Some(one), Some(two)) => Arc::ptr_eq(one, two),
            _ => false,
        }
    }

    /// Whether the parts were made for `query` with these settings and the seed scheme `scheme`.
    pub(super) fn fits(
        &self,
        scheme: SeedScheme,
        query: &[u8],
        circular: bool,
        config: &SearchConfig,
    ) -> bool {
        let config = SearchConfig {
            skip_entry: None,
            ..*config
        };
        self.scheme == scheme
            && self.length == query.len()
            && self.circular == circular
            && self.config == config
    }
}

/// The low-complexity stretches of `query`.
fn masked_stretches(query: &[u8]) -> Vec<Interval> {
    (low_complexity_mask(query).into_iter())
        .map(|stretch| Interval {
            start: stretch.start as u64,
            end: stretch.end as u64,
        })
        .collect()
}

/// Each chunk starts at its first possible held key and keeps matching pairs in order.
fn held_lookups(lookups: &[(u64, u32)], held: &[(u64, StoredSeed)]) -> Vec<(u64, u32)> {
    lookups
        .par_chunks(CHUNK_SEEDS)
        .flat_map_iter(|chunk| {
            let start = held.partition_point(|item| item.0 < chunk[0].0);
            let mut remaining = &held[start..];
            chunk
                .iter()
                .copied()
                .filter(move |&(key, _)| held_seed(&mut remaining, key).is_some())
        })
        .collect()
}

/// The work of stage 3, summed over entries.
#[derive(Clone, Copy, Debug, Default, Deserialize, PartialEq, Serialize)]
pub struct AlignStageWork {
    /// Located entries that stage 3 aligned.
    pub entries: u64,
    /// Entries that qualify.
    pub confirmed_entries: u64,
    /// Entries that passed a limit that the memory budget could not raise: decided within their
    /// limits, with part of their fragments or contigs (or, should even that fail, not decided).
    pub limited_entries: u64,
    /// Windows, bases read, anchors, chains and alignments.
    pub counts: AlignWork,
    /// Seconds spent in the stage, summed over threads.
    pub seconds: f64,
}

impl AlignStageWork {
    /// Adds the work of another part of the search.
    pub fn add(&mut self, other: &Self) {
        self.entries += other.entries;
        self.confirmed_entries += other.confirmed_entries;
        self.limited_entries += other.limited_entries;
        self.counts.add(&other.counts);
        self.seconds += other.seconds;
    }
}

/// Either a borrowed shard or a shared owned shard so servers can keep one `Searcher` alive.
enum ShardRef<'a> {
    Borrowed(&'a Shard),
    Owned(Arc<Shard>),
}

impl std::ops::Deref for ShardRef<'_> {
    type Target = Shard;

    fn deref(&self) -> &Shard {
        match self {
            Self::Borrowed(shard) => shard,
            Self::Owned(shard) => shard,
        }
    }
}

/// Searches one shard.
pub struct Searcher<'a> {
    shard: ShardRef<'a>,
    workspace: Arc<AlignStageWorkspace>,
    /// The miss models of the shard's k and w, for seeds hit with 0, 1 and 2 mismatches.
    models: [MissModel; 3],
    seeder: Seeder,
    /// The plans made so far, so the steps of one query make its plan once.
    plans: Mutex<Plans>,
    /// Candidate entries of one slice of stage 2.
    locate_slice: usize,
    /// Maximum materialized locations across the group and current slice.
    location_limit: usize,
    /// Query bases from which stage 3 aligns contigs of equal complete input once per search.
    reuse_from: u64,
    /// Whether shorter queries reuse by copy keys found without a read past local or decoded
    /// bytes, as `ExactReuse::selective` does.
    selective: bool,
    /// The reuse claims of all searches so far.
    reuse_counts: Mutex<ReuseCounts>,
}

/// Lookup plans by query length and form, with the rule and target each is for.
type Plans = FastMap<(u64, bool), (DecisionRule, MaxMiss, LookupPlan)>;

impl<'a> Searcher<'a> {
    /// A searcher of `shard`.
    pub fn new(shard: &'a Shard) -> Result<Self, SearchError> {
        Self::with_ref(ShardRef::Borrowed(shard))
    }

    fn with_ref(shard: ShardRef<'a>) -> Result<Self, SearchError> {
        let scheme = shard.manifest().parameters.scheme;
        let seeder = Seeder::new(scheme)?;
        let model = |mismatches| {
            MissModel::new(scheme, mismatches)
                .map_err(|_| SearchError::InvalidConfig("the seed scheme of the shard is invalid"))
        };
        let locate_slice =
            if shard.is_remote() || shard.seed_file().locator_cost() == ReadCost::Network {
                32_768
            } else {
                LOCATE_SLICE
            };
        Ok(Self {
            shard,
            workspace: Arc::default(),
            models: [model(0)?, model(1)?, model(2)?],
            seeder,
            plans: Mutex::default(),
            locate_slice,
            location_limit: LOCATION_LIMIT,
            reuse_from: REUSE_QUERY_BASES,
            selective: true,
            reuse_counts: Mutex::default(),
        })
    }

    /// Takes the stage 3 buffers of `other`, so the searchers of one run keep one set of them
    /// between queries instead of one per shard.
    pub fn share_workspace(&mut self, other: &Searcher<'_>) {
        self.workspace = Arc::clone(&other.workspace);
    }

    /// The underlying shard searched by this searcher.
    pub fn shard(&self) -> &Shard {
        &self.shard
    }

    /// Number of cached lookup plans (for testing plan cache reuse).
    #[cfg(test)]
    pub(crate) fn cached_plans(&self) -> usize {
        lock(&self.plans).len()
    }

    /// The lookup plan of a query of `length` bases with the rule and target of `config`.
    fn plan(&self, length: u64, circular: bool, config: &SearchConfig) -> LookupPlan {
        let (rule, budget) = (config.rule, config.max_miss);
        let known = lock(&self.plans).get(&(length, circular)).copied();
        if let Some((_, _, plan)) = known.filter(|known| known.0 == rule && known.1 == budget) {
            return plan;
        }
        let plan = lookup_plan(&self.models, &rule, budget, length, circular);
        lock(&self.plans).insert((length, circular), (rule, budget, plan));
        plan
    }

    /// Whether `query` holds at least k bases and fewer than 2^32, as a search needs.
    fn searchable(&self, query: &[u8]) -> bool {
        query.len() >= usize::from(self.seeder.scheme().k) && query.len() < u32::MAX as usize
    }

    /// The smallest query length from which every longer query reaches `--max-miss` with the
    /// lookups the rule chooses, or `None` if none does.
    pub fn target_length(&self, config: &SearchConfig) -> Option<u64> {
        target_length(&self.models, &config.rule, config.max_miss)
    }

    /// The most lookups that the search of a query of `length` bases makes, by its plan.
    pub fn lookup_bound(&self, length: u64, circular: bool, config: &SearchConfig) -> u64 {
        let k = self.seeder.scheme().k;
        lookup_bound(&self.plan(length, circular, config), length, k)
    }

    /// The most bytes that the lookups of a query of `length` bases made once for all shards of
    /// the seed scheme take on `threads` threads, while they are made and while they are kept.
    #[cfg(test)]
    pub fn shared_bytes(
        &self,
        length: u64,
        circular: bool,
        config: &SearchConfig,
        threads: usize,
    ) -> u64 {
        self.shared_bytes_for(length, circular, config, threads, false)
    }

    /// The lookup reservation with one filter when `has_files`, or without filtering.
    pub fn shared_bytes_for(
        &self,
        length: u64,
        circular: bool,
        config: &SearchConfig,
        threads: usize,
        has_files: bool,
    ) -> u64 {
        self.shared_estimate(length, circular, config, threads, usize::from(has_files))
    }

    pub(crate) fn shared_estimate(
        &self,
        length: u64,
        circular: bool,
        config: &SearchConfig,
        threads: usize,
        shards: usize,
    ) -> u64 {
        let bound = self.lookup_bound(length, circular, config);
        self.lookup_reservation(bound, threads, shards)
    }

    fn lookup_reservation(&self, bound: u64, threads: usize, shards: usize) -> u64 {
        let filtered = self.seeder.scheme().gate_ranks != 0 && shards != 0;
        lookups_bytes(self.filtered_keys(bound, shards), threads, filtered)
    }

    fn filtered_keys(&self, bound: u64, shards: usize) -> u64 {
        let gate = self.seeder.scheme().gate_ranks;
        if gate == 0 || shards == 0 {
            return bound;
        }
        let share = (f64::from(gate) / 8192.0 + shards as f64 * 0.005).min(1.0);
        ((bound as f64 * share).ceil() as u64).min(bound)
    }

    /// Estimated keys after one shard's filter. Buffer growth enforces the actual limit.
    pub(crate) fn filtered_bound(&self, length: u64, circular: bool, config: &SearchConfig) -> u64 {
        self.filtered_keys(self.lookup_bound(length, circular, config), 1)
    }

    /// Whether a query of `length` bases gains from a shared lookup pass: when its own pass could
    /// read more sketch bytes than making its lookups again costs, at `SKETCH_BYTES_PER_LOOKUP`.
    pub fn shares_lookups(&self, length: u64, circular: bool, config: &SearchConfig) -> bool {
        self.shares_sketch(self.sketch_bytes(), length, circular, config)
    }

    /// The bytes of the sketch section of this shard.
    pub(crate) fn sketch_bytes(&self) -> u64 {
        let sketch = self.shard.seed_file().sketch_part();
        sketch.end - sketch.start
    }

    /// As `shares_lookups` for a pass that may read `bytes` of sketches.
    pub(crate) fn shares_sketch(
        &self,
        bytes: u64,
        length: u64,
        circular: bool,
        config: &SearchConfig,
    ) -> bool {
        Self::share_sketch(bytes, self.filtered_bound(length, circular, config))
    }

    fn share_sketch(bytes: u64, keys: u64) -> bool {
        bytes >= keys.saturating_mul(SKETCH_BYTES_PER_LOOKUP)
    }

    /// Make shared lookups without filtering them for a particular set of shards.
    #[cfg(test)]
    pub fn share_query(
        &self,
        query: &[u8],
        circular: bool,
        config: &SearchConfig,
        parts: (u64, Option<&SharedQuery>),
    ) -> SharedQuery {
        self.share_query_for(query, circular, config, parts, &[])
    }

    /// Share lookups across every shard listed in `files`, retaining all when the list is empty.
    /// The prepared query of `other` can be reused across schemes for the same query and settings.
    /// Only length is compared, so the caller must ensure that the bases match.
    pub fn share_query_for(
        &self,
        query: &[u8],
        circular: bool,
        config: &SearchConfig,
        (most_bytes, other): (u64, Option<&SharedQuery>),
        files: &[&SeedFile],
    ) -> SharedQuery {
        // Without a rank gate no tier split exists, so every lookup is main-tier and kept.
        let filter = match files {
            _ if self.seeder.scheme().gate_ranks == 0 => LookupFilter::None,
            [] => LookupFilter::None,
            [file] => LookupFilter::Overflow(file),
            files => LookupFilter::AnyOverflow(files),
        };
        let searchable = self.searchable(query);
        let masked = masked_stretches(query);
        let other = other.filter(|other| other.fits(other.scheme, query, circular, config));
        let make = || {
            let prepared = match (config.last_stage, other) {
                (SearchStage::Align, Some(other)) => other.prepared.clone(),
                (SearchStage::Align, None) => {
                    (!query.is_empty()).then(|| Arc::new(PreparedSlot::default()))
                }
                _ => None,
            };
            let lookups = (searchable && most_bytes > 0).then(|| {
                let length = query.len() as u64;
                let plan = self.plan(length, circular, config);
                let bound = lookup_bound(&plan, length, self.seeder.scheme().k);
                let bytes =
                    self.lookup_reservation(bound, rayon::current_num_threads(), files.len());
                if bytes > most_bytes {
                    return None;
                }
                lookup_waves(&self.seeder, query, circular, (&plan, filter), most_bytes)
            });
            let lookups = (lookups.flatten())
                .map(|batch| SharedLookups::new(batch.kept, batch.exact, batch.made, most_bytes));
            (prepared, lookups)
        };
        let made = match config.threads {
            0 => Some(make()),
            threads => (rayon::ThreadPoolBuilder::new().num_threads(threads).build())
                .ok()
                .map(|pool| pool.install(make)),
        };
        let (prepared, lookups) = made.unwrap_or((None, None));
        SharedQuery {
            scheme: self.seeder.scheme(),
            length: query.len(),
            circular,
            config: SearchConfig {
                skip_entry: None,
                ..*config
            },
            masked,
            prepared,
            lookups: Mutex::new(lookups.map(Arc::new)),
        }
    }

    /// Share the sketch pass across queries and retain each query's matching positions.
    /// An invalid query or a failed pass falls back to the individual search.
    pub fn prepare_kmers(
        &self,
        queries: &[(&[u8], bool)],
        config: &SearchConfig,
    ) -> Vec<Option<PreparedKmers>> {
        self.prepare_batch(queries, config, u64::MAX)
    }

    pub(crate) fn prepare_batch(
        &self,
        queries: &[(&[u8], bool)],
        config: &SearchConfig,
        limit: u64,
    ) -> Vec<Option<PreparedKmers>> {
        self.prepare_group(&[self.shard.seed_file()], queries, config, limit)
            .remove(0)
    }

    pub(crate) fn prepare_group(
        &self,
        files: &[&SeedFile],
        queries: &[(&[u8], bool)],
        config: &SearchConfig,
        limit: u64,
    ) -> Vec<Vec<Option<PreparedKmers>>> {
        let empty = || vec![vec![None; queries.len()]; files.len()];
        let pass = || {
            let start = PartStart::now();
            let plan = |query: &[u8], circular| {
                self.searchable(query)
                    .then(|| self.plan(query.len() as u64, circular, config))
            };
            let Some(batches) = batch_lookups(&self.seeder, files, queries, plan, limit)? else {
                if queries.len() <= 2 || limit <= batch_metadata(queries.len()) {
                    return Ok(empty());
                }
                let config = &SearchConfig {
                    threads: 0,
                    ..*config
                };
                let (left, right) = queries.split_at(queries.len() / 2);
                let mut prepared = self.prepare_group(files, left, config, limit / 2);
                let used: u64 = prepared
                    .iter()
                    .flat_map(|part| PreparedKmers::batches(part))
                    .map(PreparedKmers::held_bytes)
                    .sum();
                let remaining = limit.saturating_sub(if used == 0 { limit / 2 } else { used });
                for (part, more) in prepared
                    .iter_mut()
                    .zip(self.prepare_group(files, right, config, remaining))
                {
                    part.extend(more);
                }
                return Ok(prepared);
            };
            let time = start.finish().share(1.0 / files.len() as f64);
            Ok::<_, SearchError>(
                files
                    .iter()
                    .zip(batches)
                    .map(|(file, batch)| finish(file, batch, config, time))
                    .collect(),
            )
        };
        fn finish(
            file: &SeedFile,
            batch: super::query::BatchLookups,
            config: &SearchConfig,
            time: PartTime,
        ) -> Vec<Option<PreparedKmers>> {
            let held = batch.held;
            if config.last_stage != SearchStage::Sketch {
                file.prepare_locators(&held);
            }
            let bits = HeldBits::new(&held);
            let mut bytes =
                held.capacity() * size_of::<(u64, StoredSeed)>() + bits.words.capacity() * 8;
            bytes += batch_metadata(batch.queries.len()) as usize;
            let counts: Vec<_> = batch
                .queries
                .iter()
                .map(|query| {
                    query.as_ref().map(|query| {
                        bytes += query.kept.capacity() * size_of::<(u64, u32)>();
                        query.made.all
                    })
                })
                .collect();
            let lookups = batch.queries.into_iter().map(Mutex::new).collect();
            let multis = held
                .iter()
                .filter(|(_, seed)| u64::from(seed.color_set.0) >= file.entry_count())
                .count();
            let color_bytes = batch.color_room.min(4 << 20).min(multis as u64 * 128);
            let seeds = Arc::new(Mutex::new(Some(Arc::new(HeldSeeds {
                held,
                bits,
                lookups,
                colors: ColorCache::new(color_bytes),
                bytes: bytes as u64 + color_bytes,
            }))));
            let total: u64 = counts.iter().flatten().sum();
            counts
                .into_iter()
                .enumerate()
                .map(|(index, count)| {
                    count.map(|count| PreparedKmers {
                        seeds: Arc::clone(&seeds),
                        index,
                        time: time.share(count as f64 / total.max(1) as f64),
                    })
                })
                .collect()
        }
        let prepared = match config.threads {
            0 if rayon::current_thread_index().is_some() => pass(),
            threads => rayon::ThreadPoolBuilder::new()
                .num_threads(threads.max(1))
                .build()
                .map_err(SearchError::from)
                .and_then(|pool| pool.install(pass)),
        };
        prepared.unwrap_or_else(|_| empty())
    }

    /// Searches `query` and sends an event into `events` each time an entry changes its state;
    /// another thread must read the receiver, and dropping it stops the search as if asked.
    /// Bad input fails at once; a later stop or failure ends it early, as the summary tells.
    pub fn search(
        &self,
        query: &[u8],
        circular: bool,
        config: &SearchConfig,
        control: SearchControl<'_>,
        events: &SyncSender<EntryEvent>,
    ) -> Result<SearchSummary, SearchError> {
        let parts = (None, None, BatchParts::default());
        self.search_prepared_with_stealer(query, circular, config, control, events, parts, None)
    }

    /// As `search`, allowing an optional stage-3 work stealer to offload located entries when
    /// remaining slice backlog warrants it. Returning `None` from `stealer` falls back cleanly
    /// to local stage-3 alignment.
    pub fn search_with_stealer(
        &self,
        query: &[u8],
        circular: bool,
        config: &SearchConfig,
        control: SearchControl<'_>,
        events: &SyncSender<EntryEvent>,
        stealer: &Stage3StealerFn<'_>,
    ) -> Result<SearchSummary, SearchError> {
        let parts = (None, None, BatchParts::default());
        self.search_prepared_with_stealer(
            query,
            circular,
            config,
            control,
            events,
            parts,
            Some(stealer),
        )
    }

    /// As `search`, with the held seed keys from `prepare_kmers` when given. The query's share
    /// of the time of the pass counts toward its preparation. The parts of `shared` are used
    /// when it was made for this query, its settings and the seed scheme of this shard; it must be
    /// made for this same query, as only its length is compared, not its bases. A raise lets go
    /// of `parts`.
    pub fn search_prepared(
        &self,
        query: &[u8],
        circular: bool,
        config: &SearchConfig,
        control: SearchControl<'_>,
        events: &SyncSender<EntryEvent>,
        parts: (Option<PreparedKmers>, Option<&SharedQuery>, BatchParts<'_>),
    ) -> Result<SearchSummary, SearchError> {
        self.search_prepared_with_stealer(query, circular, config, control, events, parts, None)
    }

    #[allow(clippy::too_many_arguments)]
    fn search_prepared_with_stealer(
        &self,
        query: &[u8],
        circular: bool,
        config: &SearchConfig,
        control: SearchControl<'_>,
        events: &SyncSender<EntryEvent>,
        (prepared, shared, parts): (Option<PreparedKmers>, Option<&SharedQuery>, BatchParts<'_>),
        stealer: Option<&Stage3StealerFn<'_>>,
    ) -> Result<SearchSummary, SearchError> {
        config.validate()?;
        if config.last_stage != SearchStage::Sketch && !self.shard.seed_file().has_locators() {
            return Err(SearchError::InvalidConfig(
                "the shard was built with the sketch part only: search it with --level sketch",
            ));
        }
        if !self.searchable(query) {
            return Err(SearchError::InvalidQuery(
                "the query must hold at least k bases and fewer than 2^32",
            ));
        }
        let budget = config.max_miss;
        let plan = self.plan(query.len() as u64, circular, config);
        let shared =
            shared.filter(|shared| shared.fits(self.seeder.scheme(), query, circular, config));
        let masked = match shared {
            Some(shared) => shared.masked.clone(),
            None => masked_stretches(query),
        };
        let low_complexity = Interval::total_length(&masked);
        // A search that waited past its deadline, or was stopped meanwhile, builds no tables.
        if let Err(stopped) = control.check() {
            let mut summary = self.empty_summary(query.len() as u64, plan.level());
            summary.completion = Completion::Stopped(stopped);
            return Ok(summary);
        }
        // The query tables are built on the threads of the search too.
        let index = prepared.as_ref().map_or(0, |prepared| prepared.index);
        let (held, batch, prepared_time) = match prepared {
            Some(prepared) => (prepared.held(), Some(prepared.seeds), prepared.time),
            None => (None, None, PartTime::default()),
        };
        let search = || {
            let start = PartStart::now();
            let own_slot = PreparedSlot::default();
            let shared_slot = shared.and_then(|shared| shared.prepared.as_deref());
            let prepared = (config.last_stage == SearchStage::Align).then(|| LazyPrepared {
                query,
                circular,
                config: &config.align,
                masked: &masked,
                slot: shared_slot.unwrap_or(&own_slot),
            });
            let seeds = self.shard.seed_file();
            let query_kmers = {
                // The stored seeds of the held keys, so stage 1 reads no bucket again.
                let mut known = Vec::new();
                let shared_lookups = shared.and_then(|shared| lock(&shared.lookups).clone());
                let cached = held
                    .as_ref()
                    .and_then(|held| lock(&held.lookups[index]).take());
                let kmers = match (cached, shared_lookups.as_deref()) {
                    (Some(batch), _) => control.check().map_err(SearchError::from).map(|()| {
                        QueryKmers::from_kept_sorted(
                            &self.seeder,
                            query.len(),
                            batch.exact,
                            batch.made,
                            batch.kept,
                        )
                    }),
                    // The lookups made once for all shards, of which this one keeps its own.
                    (None, Some(all)) => (|| {
                        control.check()?;
                        let kept = match &held {
                            Some(held) => held_lookups(&all.kept, &held.held),
                            None => {
                                let found = held_seeds_sorted(seeds, &all.kept)?;
                                let kept = held_lookups(&all.kept, &found);
                                known = found;
                                kept
                            }
                        };
                        let length = query.len();
                        let seeder = &self.seeder;
                        Ok(QueryKmers::from_kept_sorted(
                            seeder, length, all.exact, all.made, kept,
                        ))
                    })(),
                    (None, None) => {
                        let filter = match &held {
                            Some(held) => LookupFilter::Held(&held.bits),
                            None => LookupFilter::Overflow(seeds),
                        };
                        QueryKmers::filtered_with(
                            &self.seeder,
                            query,
                            circular,
                            (&plan, filter),
                            |lookups| {
                                control.check()?;
                                match &held {
                                    Some(held) => lookups.retain(|&(key, _)| {
                                        held.held.binary_search_by_key(&key, |&(k, _)| k).is_ok()
                                    }),
                                    None => known.extend(keep_found_filtered(seeds, lookups)?),
                                }
                                Ok::<(), SearchError>(())
                            },
                        )
                    }
                };
                if !known.is_sorted_by(|left, right| left.0 < right.0) {
                    known.par_sort_unstable_by_key(|&(key, _)| key);
                    known.dedup_by_key(|&mut (key, _)| key);
                }
                kmers.map(|kmers| (kmers, known))
            };
            let (query_kmers, own_known) = match query_kmers {
                Ok(found) => found,
                Err(error) => {
                    let mut summary = self.empty_summary(query.len() as u64, plan.level());
                    summary.completion = error.into();
                    return Ok(summary);
                }
            };
            if held.is_none() && config.last_stage != SearchStage::Sketch {
                seeds.prepare_locators(&own_known);
            }
            let passed = Mutex::new(Vec::new());
            let names = (self.shard.is_remote() || self.shard.is_network())
                .then(|| Mutex::new(NameQueue::default()));
            let request = Request {
                names: names.as_ref().map(|queue| (queue, self.shard())),
                config,
                prepared,
                cache: None,
                control,
                events,
                low_complexity,
                batch: batch.as_deref(),
                shared,
                parts,
                passed: &passed,
                stealer,
                reuse: None,
                deferred: None,
            };
            let known = (held, own_known);
            let run = (&query_kmers, circular, &plan, budget);
            let mut summary = self.run(run, known, &request, start);
            summary.seed_mismatches = plan.level() as u8;
            summary.times.prepare_query = summary.times.prepare_query.plus(&prepared_time);
            Ok(summary)
        };
        if config.threads == 0 {
            return search();
        }
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(config.threads)
            .build()?;
        pool.install(search)
    }

    /// Stage 1 emits candidates in coverage order. Workers take each candidate
    /// through both later stages, keeping the events of an entry in order.
    fn run(
        &self,
        (query_kmers, circular, plan, budget): (&QueryKmers, bool, &LookupPlan, MaxMiss),
        known: (Option<Arc<HeldSeeds>>, Vec<(u64, StoredSeed)>),
        request: &Request<'_>,
        start: PartStart,
    ) -> SearchSummary {
        let Request {
            config,
            control,
            events,
            low_complexity,
            ..
        } = *request;
        let length = query_kmers.length();
        let rule = &config.rule;
        let bound = search_bound(&self.models, rule, budget, length, circular, plan);
        let mut summary = self.empty_summary(length, plan.full);
        summary.times.prepare_query = start.finish();
        let (miss_upper_bound, total_miss) = (bound.seed_miss_bound(), bound.total_miss());
        let miss_over_budget = total_miss > budget.chance();
        let sketch_work = |base: SketchWork| SketchWork {
            low_complexity_bases: low_complexity,
            sampled_kmers: plan.sampled,
            miss_upper_bound,
            total_miss,
            miss_over_budget,
            ..base
        };
        summary.sketch = sketch_work(SketchWork {
            query_kmers: query_kmers.kmers(),
            lookups: query_kmers.lookups(),
            main_lookups: query_kmers.main_lookups(),
            min_hit_starts: bound.min_hits(),
            ..SketchWork::default()
        });
        // Half of the required coverage must be normal bases, so a query with fewer normal bases
        // has no answer, and nothing is looked up.
        if length - low_complexity < rule.min_query_coverage.required_normal_bases(length) {
            return summary;
        }
        let start = PartStart::now();
        let (held, own_known) = known;
        let known = held
            .as_deref()
            .map_or(&own_known[..], |held| &held.held[..]);
        let sketch = sketch_stage_known(
            self.shard.seed_file(),
            query_kmers,
            known,
            held.as_ref().and_then(|held| held.colors.as_ref()),
            &bound,
            self.sketch_limits(config),
            control,
        );
        drop((held, own_known));
        let mut sketch = match sketch {
            Ok(sketch) => sketch,
            Err(error) => {
                summary.completion = error.into();
                return summary;
            }
        };
        summary.sketch = sketch_work(sketch.work);
        summary.times.sketch = start.finish();
        if let Some(skipped) = config.skip_entry {
            sketch
                .candidates
                .retain(|candidate| candidate.entry != skipped);
        }
        for candidate in &sketch.candidates {
            let possible = EntryEvent::Possible {
                entry: candidate.entry,
                coverage_bound: candidate.coverage_bound,
                containment_estimate: candidate.containment_estimate,
            };
            if events.send(possible).is_err() {
                summary.completion = Completion::Stopped(Stopped::Asked);
                return summary;
            }
        }
        if config.last_stage == SearchStage::Sketch {
            return summary;
        }
        let base = *request;
        // Exact reuse needs the window bases at hand: a remote shard reads them when it aligns.
        // A shorter query aligns a window about as fast as it is read, so it reuses only by
        // copy keys that local or decoded bytes give.
        // Mixed metagenome samples rarely share exact contig inputs across queries; skip reuse.
        let unmixed = sketch
            .candidates
            .iter()
            .filter(|c| !self.shard.is_mixed(c.entry))
            .take(2)
            .count()
            >= 2;
        let shared = config.last_stage == SearchStage::Align && !self.shard.is_remote() && unmixed;
        let memory = config.align.memory_budget;
        let has_packs = !self.shard.manifest().clusters.is_empty();
        let reuse = match length >= self.reuse_from {
            true => shared.then(|| ExactReuse::for_search(memory)),
            false => (shared && self.selective && has_packs).then(|| ExactReuse::selective(memory)),
        };
        // Short queries with active `ExactReuse` cap `ChainAlignCache` at 32 MiB (512 MiB / 16).
        let cache_memory = if reuse.is_some() && length < self.reuse_from {
            memory.min(512 << 20)
        } else {
            memory
        };
        let mut cache = if config.last_stage == SearchStage::Align {
            AlignStageWorkspace::chain_cache(sketch.candidates.len(), cache_memory)
        } else {
            None
        };
        let deferred = Mutex::new(Vec::new());
        let request = &Request {
            cache: cache.as_ref(),
            reuse: reuse.as_ref(),
            deferred: Some(&deferred),
            ..base
        };
        if !sketch.candidates.is_empty()
            && request
                .shared
                .and_then(|shared| shared.prepared.as_ref())
                .is_none()
            && let Some(lazy) = request.prepared
            && control.check().is_ok()
        {
            lazy.prepare();
        }
        if control.deadline.is_none() && request.stealer.is_none() && sketch.candidates.len() >= 2 {
            order_candidates(
                &self.shard,
                &mut sketch.candidates,
                rayon::current_num_threads(),
                reuse.is_some(),
            );
        }
        let kept = (config.release_clusters, reuse.as_ref());
        let turns = ClusterTurns::new(&self.shard, &sketch.candidates, kept);
        let remote = self.shard.is_remote();
        let with_names = remote && config.last_stage == SearchStage::Align;
        let network = self.shard.is_network() && !remote;
        // CLI search on CephFS advises the reads of the next entries; others read them ahead.
        let speculate = network && !self.shard.search_ceph();
        let entries_ahead = if speculate {
            128
        } else {
            entries_ahead(self.shard.cache_ram())
        };
        if sketch.candidates.len() > self.locate_slice
            && (remote || self.shard.seed_file().locator_cost() == ReadCost::Network)
        {
            share_locators(
                &mut sketch,
                self.locate_slice,
                self.shard.seed_file().entry_count(),
            );
        }
        let locate = LocateRequest {
            query: query_kmers,
            bound: &bound,
            frequent_seeds: &sketch.frequent_seeds,
            flank: config.flank,
        };
        let start = PartStart::now();
        let reach = config.flank.max(u64::from(self.seeder.scheme().k));
        let seed_file = self.shard.seed_file();
        let groups = frequent_slice_groups(
            &sketch.candidates,
            self.locate_slice,
            &sketch.frequent_seeds,
            &sketch.found,
            seed_file.entry_count(),
            self.location_limit,
        );
        let rare_locate = LocateRequest {
            frequent_seeds: &[],
            ..locate
        };
        // Seed locations are read per candidate slice so memory stays bounded; across multi-slice
        // groups, frequent-seed locator buckets are read once per group instead of once per slice.
        let mut stolen_resource_incomplete = false;
        for slice_range in groups {
            let cand_start = slice_range.start * self.locate_slice;
            let cand_end = (slice_range.end * self.locate_slice).min(sketch.candidates.len());
            let group_candidates = &sketch.candidates[cand_start..cand_end];
            if !matches!(summary.completion, Completion::Complete) {
                for slice in group_candidates.chunks(self.locate_slice) {
                    EntryQueue::new(slice, request).give_up(SearchStage::Locate);
                }
                continue;
            }
            let mut frequent_by_slice = if slice_range.len() > 1 {
                match frequent_locations(
                    seed_file,
                    &sketch.frequent_seeds,
                    &sketch.found,
                    group_candidates,
                    (self.locate_slice, self.location_limit / 2),
                    control,
                    &mut summary.locate,
                ) {
                    Ok(locs) => locs,
                    Err(error) => {
                        for slice in group_candidates.chunks(self.locate_slice) {
                            EntryQueue::new(slice, request).give_up(SearchStage::Locate);
                        }
                        summary.completion = error.into();
                        continue;
                    }
                }
            } else {
                None
            };
            let (slice_locate, limit) = if frequent_by_slice.is_some() {
                (&rare_locate, self.location_limit / 2)
            } else {
                (&locate, self.location_limit)
            };
            for (local_slice_idx, candidates) in
                group_candidates.chunks(self.locate_slice).enumerate()
            {
                let next = cand_start + (local_slice_idx + 1) * self.locate_slice;
                let hint_at = if with_names {
                    candidates.len().saturating_sub(entries_ahead)
                } else {
                    0
                };
                let hint_next = || {
                    if next >= sketch.candidates.len()
                        || seed_file.locator_cost() != ReadCost::Request
                        || control.check().is_err()
                    {
                        return;
                    }
                    let end = (next + self.locate_slice).min(sketch.candidates.len());
                    let ahead = if next < cand_end {
                        slice_locate
                    } else {
                        &locate
                    };
                    hint_slice(
                        seed_file,
                        ahead,
                        &sketch.found,
                        &sketch.candidates[next..end],
                        request.parts.hints,
                    );
                };
                let cost = if config.last_stage != SearchStage::Align {
                    ReadCost::Local
                } else if remote {
                    ReadCost::Request
                } else if network {
                    ReadCost::Network
                } else {
                    seed_file.locator_cost()
                };
                let mut offset = 0;
                // Retry the left half first. Only the ends of pending halves need storage.
                let mut pending = Vec::new();
                while offset < candidates.len() {
                    if !matches!(summary.completion, Completion::Complete) {
                        EntryQueue::new(&candidates[offset..], request)
                            .give_up(SearchStage::Locate);
                        break;
                    }
                    let end = pending
                        .pop()
                        .unwrap_or_else(|| offset + batch_size(&candidates[offset..], limit));
                    let slice = &candidates[offset..end];
                    let mut locations = match read_slice(
                        seed_file,
                        slice_locate,
                        &sketch.found,
                        slice,
                        control,
                        (limit, request.parts.hints),
                        &mut summary.locate,
                    ) {
                        Ok(None) if slice.len() > 1 => {
                            pending.push(end);
                            pending.push(offset + slice.len() / 2);
                            continue;
                        }
                        Ok(locations) => locations,
                        Err(error) => {
                            summary.completion = error.into();
                            continue;
                        }
                    };
                    let mut extra = frequent_by_slice
                        .as_mut()
                        .map(|slices| &mut slices[local_slice_idx][offset..end]);
                    if let Some(locations) = &mut locations
                        && let Some(freq) = extra.take()
                    {
                        merge_entry_locations(locations, freq);
                    }
                    let finish = |index: usize,
                                  backlog: usize,
                                  parallel: bool,
                                  possible: &PossibleEntry,
                                  worker: &mut Worker| {
                        let hits = match &locations {
                            Some(entries) => Hits::Ready(&entries[index]),
                            None => Hits::Stream(
                                &sketch.found,
                                control,
                                extra
                                    .as_ref()
                                    .map_or(&[], |entries| entries[index].as_slice()),
                                self.location_limit,
                            ),
                        };
                        let backlog = backlog + (candidates.len() - end);
                        let decided = self.finish_entry(
                            possible,
                            hits,
                            (backlog, parallel),
                            slice_locate,
                            request,
                            worker,
                        )?;
                        if decided {
                            turns.done(possible.entry);
                        }
                        Ok(())
                    };
                    let prefetch = |taken| {
                        if offset + taken == hint_at && (offset == 0 || taken > 0) {
                            hint_next();
                        }
                        let Some(indices) = prefetch_batch(taken, slice.len(), cost, entries_ahead)
                        else {
                            return;
                        };
                        let entries = indices.filter_map(|index| {
                            let entry = slice[index].entry;
                            let ranges = if config.last_stage == SearchStage::Align
                                && let Some(entries) = &locations
                            {
                                entry_ranges(&self.shard, entry, &entries[index], reach)
                            } else {
                                Vec::new()
                            };
                            match request.parts.hints {
                                Some(hints) => hints
                                    .unhinted(&self.shard, entry, ranges)
                                    .map(|ranges| (entry, ranges)),
                                None => Some((entry, ranges)),
                            }
                        });
                        if speculate {
                            self.shard.prefetch_network_entries(entries);
                        } else {
                            self.shard.hint_windows(entries, reach, with_names);
                        }
                    };
                    let warmup = reuse
                        .is_some()
                        .then(|| rep_split(&self.shard, slice, rayon::current_num_threads()))
                        .flatten();
                    let queue = EntryQueue::new(slice, request);
                    stolen_resource_incomplete |= queue.run(finish, prefetch, warmup, &mut summary);
                    let waiting = std::mem::take(&mut *lock(&deferred));
                    if !waiting.is_empty() {
                        self.align_deferred(waiting, request, &turns, &mut summary);
                    }
                    offset = end;
                }
                if let Some((names, shard)) = request.names {
                    NameQueue::flush(names, lock(names), shard, events);
                    if let Some(error) = lock(names).error.take()
                        && matches!(summary.completion, Completion::Complete)
                    {
                        summary.completion = error.into();
                    }
                }
            }
        }
        let passed = std::mem::take(&mut *lock(request.passed));
        // Retries run one entry at a time without reuse, so the kernel cache and the reuse
        // classes give their memory to the raises.
        if !passed.is_empty() && config.align.memory_budget > 0 {
            if let Some(cache) = &mut cache {
                cache.release();
            }
            if let Some(reuse) = &reuse {
                reuse.release();
            }
        }
        self.align_again(
            passed,
            &Request {
                names: None,
                cache: cache.as_ref(),
                ..base
            },
            &mut summary,
        );
        if stolen_resource_incomplete && matches!(summary.completion, Completion::Complete) {
            summary.completion = Completion::ResourceIncomplete;
        }
        if let Some(reuse) = &reuse {
            lock(&self.reuse_counts).add(&reuse.counts());
        }
        summary.times.entries = start.finish();
        summary
    }

    /// Aligns the entries of a batch that waited for other workers' contigs of equal input, on
    /// all threads now that those are aligned, and reports their last events.
    fn align_deferred(
        &self,
        deferred: Vec<(LocatedEntry, PackedSequence)>,
        request: &Request<'_>,
        turns: &ClusterTurns<'_>,
        summary: &mut SearchSummary,
    ) {
        let (Some(lazy), Some(reuse), Completion::Complete) =
            (request.prepared, request.reuse, &summary.completion)
        else {
            // After a stop or a failure the waiting entries are not decided.
            for (located, _) in deferred {
                let unfinished = EntryEvent::Unfinished {
                    entry: located.entry,
                    stage: SearchStage::Align,
                };
                let _ = request.emit(unfinished, SearchStage::Align, None);
            }
            return;
        };
        let parallel = deferred.len() < rayon::current_num_threads();
        let ends: Vec<WorkerEnd> = (deferred.into_par_iter())
            .map(|(located, packed)| {
                let mut worker = Worker::default();
                let entry = located.entry;
                let waited = (lazy, reuse, parallel);
                let result = self.align_waited(located, packed, request, waited, &mut worker);
                turns.done(entry);
                if let Err(Halt { stage, .. }) = &result {
                    let unfinished = EntryEvent::Unfinished {
                        entry,
                        stage: *stage,
                    };
                    let _ = request.emit(unfinished, *stage, None);
                }
                let result = result.map_err(|halt| halt.error);
                WorkerEnd { worker, result }
            })
            .collect();
        for end in ends {
            summary.align.add(&end.worker.align);
            summary.raised.extend(end.worker.raised);
            summary.limited.extend(end.worker.limited);
            if let (Completion::Complete, Err(error)) = (&summary.completion, end.result) {
                summary.completion = error.into();
            }
        }
    }

    /// Stage 3 of one entry that waited, without waiting again, and its last event.
    fn align_waited(
        &self,
        located: LocatedEntry,
        packed: PackedSequence,
        request: &Request<'_>,
        (lazy, reuse, parallel): (LazyPrepared<'_>, &ExactReuse, bool),
        worker: &mut Worker,
    ) -> Result<(), Halt> {
        let halt = |error: SearchError| Halt {
            stage: SearchStage::Align,
            error,
        };
        (request.control.check()).map_err(|stopped| halt(SearchError::Stopped(stopped)))?;
        let prepared = lazy.get().map_err(|error| halt(error.into()))?;
        let started = Instant::now();
        let last = self.align_reused(
            prepared,
            &packed,
            &located,
            request,
            worker,
            reuse,
            (false, parallel),
        );
        let last = match last.map_err(halt)? {
            Some(last) => last,
            None => {
                (self.align(prepared, &packed, &located, request, worker, None)).map_err(halt)?
            }
        };
        worker.align.entries += 1;
        worker.align.seconds += started.elapsed().as_secs_f64();
        match last {
            Ok((last, _)) => request.emit(last, SearchStage::Align, Some(packed)),
            Err(passed) => {
                lock(request.passed).push((located, passed));
                Ok(())
            }
        }
    }

    /// Aligns the entries that passed a limit of stage 3 again, one at a time on all threads of
    /// the search, and reports their last events. Each time an entry passes a limit, that limit
    /// is raised within the memory budget. An entry whose limit cannot be raised is decided
    /// within its limits, as the last resort. After a stop or a failure, the entries left are
    /// unfinished.
    fn align_again(
        &self,
        passed: Vec<(LocatedEntry, AlignStageError)>,
        request: &Request<'_>,
        summary: &mut SearchSummary,
    ) {
        let Some(lazy) = request.prepared else {
            return;
        };
        if passed.is_empty() {
            return;
        }
        let prepared = match lazy.get() {
            Ok(prepared) => prepared,
            Err(error) => {
                summary.completion = SearchError::from(error).into();
                for (located, _) in passed {
                    let _ = request.events.send(EntryEvent::Unfinished {
                        entry: located.entry,
                        stage: SearchStage::Align,
                    });
                }
                return;
            }
        };
        let threads = rayon::current_num_threads();
        let mut worker = Worker::default();
        let mut undecided = false;
        // The contig tables kept for later entries give back their memory to the raises unless
        // disabled to avoid flushing concurrent server searches.
        let _paused = (!passed.is_empty()
            && request.config.align.memory_budget > 0
            && request.config.pause_tables_on_raise)
            .then(|| self.shard.paused_tables());
        let mut released = false;
        let mut make_room = |align: &AlignStageConfig| {
            if released || align.memory_budget == 0 {
                return;
            }
            let held = request.held_bytes();
            if held > 0 && held <= align.memory_budget.saturating_sub(align.footprint(threads)) {
                return;
            }
            released = true;
            if let Some(batch) = request.batch {
                drop(lock(batch).take());
            }
            if let Some(shared) = request.shared {
                drop(lock(&shared.lookups).take());
            }
            request.parts.let_go();
            #[cfg(test)]
            if let Some(raising) = request.parts.raising {
                raising(&request.parts);
            }
        };
        // A paused pool keeps no cluster, so the entry before holds its own until the next one
        // opens: members of one cluster that passed a limit open it once.
        let mut previous = None;
        for (located, first) in passed {
            let entry = located.entry;
            if !matches!(summary.completion, Completion::Complete) {
                let unfinished = EntryEvent::Unfinished {
                    entry,
                    stage: SearchStage::Align,
                };
                // A dropped receiver means nobody listens any more.
                let _ = request.events.send(unfinished);
                continue;
            }
            // Opened once for all tries of the entry.
            let opened = self.shard.packed(entry);
            drop(previous.take());
            let packed = match opened {
                Ok(packed) => packed,
                Err(error) => {
                    summary.completion = SearchError::from(error).into();
                    let unfinished = EntryEvent::Unfinished {
                        entry,
                        stage: SearchStage::Align,
                    };
                    let _ = request.events.send(unfinished);
                    continue;
                }
            };
            let started = Instant::now();
            if !self.shard.is_remote() {
                let windows = located.alignment_windows.iter();
                packed.will_need(
                    windows.flat_map(|w| w.ranges.iter().map(|r| (w.contig as usize, r))),
                );
            }
            let error = first;
            let first = error.to_string();
            // The contigs that did not fail in the try before. They are dropped when the resident
            // cells are raised, as those decide how the kernel keeps its traceback.
            let mut kept = KeptContigs::new();
            let passed = |last: &Result<Result<_, AlignStageError>, _>| match last {
                Ok(Err(error)) => error.passed_limit(),
                _ => None,
            };
            let again = |align: &AlignStageConfig, limit| {
                make_room(align);
                if limit == Limit::Cells {
                    kept.clear();
                }
                let config = SearchConfig {
                    align: *align,
                    ..*request.config
                };
                let again = Request {
                    config: &config,
                    ..*request
                };
                self.align(
                    prepared,
                    &packed,
                    &located,
                    &again,
                    &mut worker,
                    Some(&mut kept),
                )
            };
            let (align, last) =
                (request.config.align).align_with_raises(threads, Ok(Err(error)), passed, again);
            let mut config = SearchConfig {
                align,
                ..*request.config
            };
            let last = match last {
                // The last resort: the entry is decided within the limits it has, with all its
                // contigs aligned again, so the fragments kept for a raise are let go first.
                Ok(Err(_)) if !config.align.keep_within_limits => {
                    make_room(&config.align);
                    config.align.keep_within_limits = true;
                    kept = Vec::new();
                    let within = Request {
                        config: &config,
                        ..*request
                    };
                    self.align(prepared, &packed, &located, &within, &mut worker, None)
                }
                last => last,
            };
            worker.align.seconds += started.elapsed().as_secs_f64();
            let name = self.entry_name(entry);
            let budget = config.align.memory_budget;
            let last = match last {
                Ok(Ok((last, None))) => {
                    summary
                        .raised
                        .push(LimitNote::Raised { entry: name, first });
                    last
                }
                Ok(Ok((last, Some(limited)))) => {
                    worker.align.limited_entries += 1;
                    let note = LimitNote::Within {
                        entry: name,
                        budget,
                        limited,
                    };
                    summary.limited.push(note);
                    last
                }
                Ok(Err(error)) => {
                    worker.align.limited_entries += 1;
                    undecided = true;
                    let note = LimitNote::Undecided {
                        entry: name,
                        budget,
                        error,
                    };
                    summary.limited.push(note);
                    EntryEvent::Dropped {
                        entry,
                        stage: SearchStage::Align,
                        reason: DropReason::ResourceLimit,
                    }
                }
                Err(error) => {
                    summary.completion = error.into();
                    EntryEvent::Unfinished {
                        entry,
                        stage: SearchStage::Align,
                    }
                }
            };
            if request.events.send(last).is_err()
                && matches!(summary.completion, Completion::Complete)
            {
                summary.completion = Completion::Stopped(Stopped::Asked);
            }
            previous = Some(packed);
        }
        summary.align.add(&worker.align);
        // A stop or a failure says more than an entry left undecided, so it takes precedence.
        if undecided && matches!(summary.completion, Completion::Complete) {
            summary.completion = Completion::ResourceIncomplete;
        }
    }

    /// The name of an entry of the shard, or its index when the manifest does not hold it.
    fn entry_name(&self, entry: u32) -> String {
        let entries = &self.shard.manifest().entries;
        entries
            .get(entry as usize)
            .map_or_else(|| entry.to_string(), |held| held.name.clone())
    }

    /// The summary of a complete search of a query of `length` bases that did no work yet.
    fn empty_summary(&self, length: u64, mismatches: usize) -> SearchSummary {
        SearchSummary {
            query_length: length,
            seed_mismatches: mismatches as u8,
            completion: Completion::Complete,
            sketch: SketchWork::default(),
            locate: LocateWork::default(),
            align: AlignStageWork::default(),
            times: SearchTimes {
                open_shard_seconds: self.shard.take_open_seconds(),
                ..SearchTimes::default()
            },
            raised: Vec::new(),
            limited: Vec::new(),
        }
    }

    fn sketch_limits(&self, config: &SearchConfig) -> SketchLimits {
        let entries = self.shard.manifest().entries.len() as u64;
        SketchLimits {
            frequent_seed_entries: config
                .frequent_seed_entries
                .unwrap_or((entries / 100).max(MIN_FREQUENT_LIMIT)),
            max_seed_hits: config.max_seed_hits,
        }
    }

    /// Takes one candidate entry through the stages after stage 1 and reports its events. False
    /// when the entry waits for another worker and is aligned after the batch.
    fn finish_entry(
        &self,
        possible: &PossibleEntry,
        locations: Hits<'_>,
        (backlog, parallel): (usize, bool),
        locate: &LocateRequest<'_>,
        request: &Request<'_>,
        worker: &mut Worker,
    ) -> Result<bool, Halt> {
        let entry = possible.entry;
        let outcome = locate_hits(
            &self.shard,
            locate,
            possible,
            locations,
            &mut worker.locate_workspace,
            &mut worker.locate,
        )
        .map_err(|error| Halt {
            stage: SearchStage::Locate,
            error,
        })?;
        let located = match outcome {
            LocateOutcome::Located(located) => located,
            LocateOutcome::Dropped(reason) => {
                let dropped = EntryEvent::Dropped {
                    entry,
                    stage: SearchStage::Locate,
                    reason,
                };
                return (request.emit(dropped, SearchStage::Locate, None)).map(|()| true);
            }
        };
        // Opened by stage 2 with the contig table, which is read and decoded once per entry.
        let packed = match worker.locate_workspace.packed.take() {
            Some(packed) => packed,
            None => self.shard.packed(entry).map_err(|error| Halt {
                stage: SearchStage::Locate,
                error: error.into(),
            })?,
        };
        let Some(lazy) = request.prepared else {
            let windows = located.alignment_windows.iter().map(|w| w.contig);
            let contigs = (packed.contigs(windows)).map_err(|error| Halt {
                stage: SearchStage::Locate,
                error: error.into(),
            })?;
            let event = EntryEvent::Located(located, contigs);
            return (request.emit(event, SearchStage::Locate, None)).map(|()| true);
        };
        let event = EntryEvent::Located(located.clone(), BTreeMap::new());
        request.emit(event, SearchStage::Locate, None)?;
        if let Some(stealer) = request.stealer
            && let Some((stolen_work, resource_incomplete, raised, limited)) =
                stealer(&located, backlog)
        {
            worker.align.add(&stolen_work);
            worker.resource_incomplete |= resource_incomplete;
            worker.raised.extend(raised);
            worker.limited.extend(limited);
            return Ok(true);
        }
        request.control.check().map_err(|stopped| Halt {
            stage: SearchStage::Align,
            error: SearchError::Stopped(stopped),
        })?;
        let prepared = lazy.get().map_err(|error| Halt {
            stage: SearchStage::Align,
            error: error.into(),
        })?;
        let started = Instant::now();
        if self.shard.is_network() && !located.alignment_windows.is_empty() {
            let spans: Vec<(u32, &[std::ops::Range<u64>])> = located
                .alignment_windows
                .iter()
                .map(|w| (w.contig, w.ranges.as_slice()))
                .collect();
            self.shard.warm_network_entry(&packed, &spans);
        }
        let last = match request.reuse {
            Some(reuse) if !self.shard.is_mixed(located.entry) => {
                // Short queries align a busy contig outright instead of deferring whole entries.
                let bases = self.claims_bases(located.entry, reuse);
                let defer = request.deferred.is_some() && bases && !reuse.is_selective();
                self.align_reused(
                    prepared,
                    &packed,
                    &located,
                    request,
                    worker,
                    reuse,
                    (defer, parallel),
                )
            }
            _ => self
                .align_par(prepared, &packed, &located, request, worker, None, parallel)
                .map(Some),
        };
        worker.align.seconds += started.elapsed().as_secs_f64();
        let last = last.map_err(|error| Halt {
            stage: SearchStage::Align,
            error,
        })?;
        let Some(last) = last else {
            // Aligned after the batch, once the worker aligning an equal contig is done.
            if let Some(deferred) = request.deferred {
                lock(deferred).push((located, packed));
            }
            return Ok(false);
        };
        worker.align.entries += 1;
        match last {
            Ok((last, _)) => request.emit(last, SearchStage::Align, Some(packed))?,
            // Aligned again alone, once the other entries are done.
            Err(passed) => lock(request.passed).push((located, passed)),
        }
        Ok(true)
    }

    /// Stage 3 for one located entry with its packed sequence: aligns and decides, and
    /// returns the last event of the entry, confirmed (with the contig table) or dropped, and how
    /// it was decided within its limits, or the error of a limit of stage 3 that it passed.
    fn align(
        &self,
        prepared: &PreparedQuery,
        packed: &PackedSequence,
        located: &LocatedEntry,
        request: &Request<'_>,
        worker: &mut Worker,
        kept: Option<&mut KeptContigs>,
    ) -> Result<Result<(EntryEvent, Option<Limited>), AlignStageError>, SearchError> {
        self.align_par(prepared, packed, located, request, worker, kept, true)
    }

    #[allow(clippy::too_many_arguments)]
    fn align_par(
        &self,
        prepared: &PreparedQuery,
        packed: &PackedSequence,
        located: &LocatedEntry,
        request: &Request<'_>,
        worker: &mut Worker,
        kept: Option<&mut KeptContigs>,
        parallel: bool,
    ) -> Result<Result<(EntryEvent, Option<Limited>), AlignStageError>, SearchError> {
        if self.shard.is_remote() {
            hint_alignment(packed, &located.alignment_windows, self.shard.cache_ram());
        }
        let aligned = align_entry_par(
            &EntryRequest {
                packed,
                query: prepared,
                located,
                config: &request.config.align,
                rule: &request.config.rule,
                workspace: &self.workspace,
                control: request.control,
            },
            kept,
            request.cache,
            parallel,
        );
        self.conclude(aligned, packed, located, request, worker)
    }

    /// As `align`, where contigs of equal complete input to contigs aligned before in the search
    /// take their results. `None` with `defer` when the entry waits for another worker.
    #[allow(clippy::too_many_arguments)]
    fn align_reused(
        &self,
        prepared: &PreparedQuery,
        packed: &PackedSequence,
        located: &LocatedEntry,
        request: &Request<'_>,
        worker: &mut Worker,
        reuse: &ExactReuse,
        (defer, parallel): (bool, bool),
    ) -> Result<Option<Concluded>, SearchError> {
        let entry = EntryRequest {
            packed,
            query: prepared,
            located,
            config: &request.config.align,
            rule: &request.config.rule,
            workspace: &self.workspace,
            control: request.control,
        };
        let bases = self.claims_bases(located.entry, reuse);
        match align_shared_entry(&entry, request.cache, reuse, (defer, bases, parallel)) {
            Ok(None) => Ok(None),
            Ok(Some(aligned)) => {
                (self.conclude(Ok(aligned), packed, located, request, worker)).map(Some)
            }
            Err(error) => self
                .conclude(Err(error), packed, located, request, worker)
                .map(Some),
        }
    }

    /// Whether the contigs of `entry` claim reuse by their input, read before they align: in a
    /// cluster, whose clonal members often equal each other with changes from the reference, and
    /// for a long query outside a mixed sample, whose shared contigs copy their pack reference.
    fn claims_bases(&self, entry: u32, reuse: &ExactReuse) -> bool {
        let entries = &self.shard.manifest().entries;
        let Some(record) = entries.get(entry as usize) else {
            return false;
        };
        match reuse.is_selective() {
            true => record.cluster.is_some(),
            false => record.mixed.is_none(),
        }
    }

    /// The last event of an aligned entry, or the error of a limit it passed.
    fn conclude(
        &self,
        aligned: Result<AlignedEntry, AlignStageError>,
        packed: &PackedSequence,
        located: &LocatedEntry,
        request: &Request<'_>,
        worker: &mut Worker,
    ) -> Result<Concluded, SearchError> {
        let dropped = |reason| EntryEvent::Dropped {
            entry: located.entry,
            stage: SearchStage::Align,
            reason,
        };
        let aligned = match aligned {
            Ok(aligned) => aligned,
            Err(error) if error.passed_limit().is_some() => return Ok(Err(error)),
            Err(error) => return Err(error.into()),
        };
        worker.align.counts.add(&aligned.work);
        let limited = aligned.limited.clone();
        if !aligned.decision.qualifies {
            return Ok(Ok((dropped(DropReason::Decision), limited)));
        }
        worker.align.confirmed_entries += 1;
        let mosaic = &aligned.decision.mosaic;
        let primary = mosaic.primary.iter().map(|selected| &selected.fragment);
        let indices = primary
            .chain(&mosaic.alternatives)
            .map(|fragment| fragment.contig_index);
        let contigs = if request.names.is_some() && packed.batched_names() {
            if packed.names_prefetched() {
                packed.load_contigs(indices.collect(), false, None)?
            } else {
                BTreeMap::new()
            }
        } else {
            packed.contigs(indices)?
        };
        let confirmed = EntryEvent::Confirmed {
            aligned: Box::new(aligned),
            contigs,
        };
        Ok(Ok((confirmed, limited)))
    }
}

impl Searcher<'static> {
    /// An owned searcher of `shard`, keeping its lookup plan cache alive across requests.
    pub fn from_arc(shard: Arc<Shard>) -> Result<Self, SearchError> {
        Self::with_ref(ShardRef::Owned(shard))
    }

    /// Builds a `Limit::FragmentBytes` overflow error so screen retries can raise
    /// `max_fragment_bytes` cleanly across cached per-contig results.
    pub fn fragment_bytes_too_large(needed: u64, limit: u64) -> AlignStageError {
        AlignStageError::TooLarge {
            what: "the fragments of one entry",
            needed,
            limit,
            kind: Limit::FragmentBytes,
        }
    }

    /// Prepares a query with identical low-complexity masking to `Searcher::search`, for peers
    /// executing stolen stage-3 alignment tasks.
    pub fn prepare_remote_query(
        query: &[u8],
        circular: bool,
        config: &AlignStageConfig,
    ) -> Result<PreparedQuery, SearchError> {
        let mut prepared = PreparedQuery::new(query, circular, config)?;
        prepared.low_complexity = masked_stretches(query);
        Ok(prepared)
    }
}

impl Searcher<'_> {
    /// Aligns and decides one already-located entry against an open `PackedSequence` (used by
    /// cross-shard stage-3 work stealing), including limit raises, last-resort within-limits
    /// handling, and `LimitNote` recording matching `Searcher::align_again`.
    #[allow(clippy::type_complexity)]
    pub fn align_remote_entry(
        &self,
        packed: &PackedSequence,
        prepared: &PreparedQuery,
        located: &LocatedEntry,
        entry_name: &str,
        config: &SearchConfig,
        control: SearchControl<'_>,
    ) -> Result<
        (
            EntryEvent,
            AlignStageWork,
            bool,
            Vec<LimitNote>,
            Vec<LimitNote>,
        ),
        SearchError,
    > {
        let mut align_work = AlignStageWork {
            entries: 1,
            ..AlignStageWork::default()
        };
        let started = Instant::now();
        let run_one = |align: &AlignStageConfig,
                       align_work: &mut AlignStageWork,
                       kept: Option<&mut KeptContigs>|
         -> Result<
            Result<(EntryEvent, Option<Limited>), AlignStageError>,
            SearchError,
        > {
            let windows = located.alignment_windows.iter();
            packed.will_need(windows.flat_map(|w| w.ranges.iter().map(|r| (w.contig as usize, r))));
            let aligned = align_packed_entry(
                &EntryRequest {
                    packed,
                    query: prepared,
                    located,
                    config: align,
                    rule: &config.rule,
                    workspace: &self.workspace,
                    control,
                },
                kept,
                None,
            );
            let aligned = match aligned {
                Ok(aligned) => aligned,
                Err(error) if error.passed_limit().is_some() => return Ok(Err(error)),
                Err(error) => return Err(error.into()),
            };
            align_work.counts.add(&aligned.work);
            let limited = aligned.limited.clone();
            if !aligned.decision.qualifies {
                return Ok(Ok((
                    EntryEvent::Dropped {
                        entry: located.entry,
                        stage: SearchStage::Align,
                        reason: DropReason::Decision,
                    },
                    limited,
                )));
            }
            align_work.confirmed_entries += 1;
            let mosaic = &aligned.decision.mosaic;
            let primary = mosaic.primary.iter().map(|selected| &selected.fragment);
            let fragments = primary.chain(&mosaic.alternatives);
            let contigs = packed.contigs(fragments.map(|fragment| fragment.contig_index))?;
            Ok(Ok((
                EntryEvent::Confirmed {
                    aligned: Box::new(aligned),
                    contigs,
                },
                limited,
            )))
        };

        let mut raised_notes = Vec::new();
        let mut limited_notes = Vec::new();
        let first = run_one(&config.align, &mut align_work, None)?;
        let (event, resource_incomplete) = match first {
            Ok((event, _)) => (event, false),
            Err(error) => {
                let first_error = error.to_string();
                let threads = rayon::current_num_threads();
                let mut kept = KeptContigs::new();
                let passed = |last: &Result<Result<_, AlignStageError>, _>| match last {
                    Ok(Err(err)) => err.passed_limit(),
                    _ => None,
                };
                let again = |align: &AlignStageConfig, limit| {
                    if limit == Limit::Cells {
                        kept.clear();
                    }
                    run_one(align, &mut align_work, Some(&mut kept))
                };
                let (mut raised_align, mut last) =
                    config
                        .align
                        .align_with_raises(threads, Ok(Err(error)), passed, again);
                if matches!(last, Ok(Err(_))) && !raised_align.keep_within_limits {
                    raised_align.keep_within_limits = true;
                    kept.clear();
                    last = run_one(&raised_align, &mut align_work, None);
                }
                let budget = raised_align.memory_budget;
                match last? {
                    Ok((event, None)) => {
                        raised_notes.push(LimitNote::Raised {
                            entry: entry_name.to_string(),
                            first: first_error,
                        });
                        (event, false)
                    }
                    Ok((event, Some(limited))) => {
                        align_work.limited_entries += 1;
                        limited_notes.push(LimitNote::Within {
                            entry: entry_name.to_string(),
                            budget,
                            limited,
                        });
                        (event, false)
                    }
                    Err(err) => {
                        align_work.limited_entries += 1;
                        limited_notes.push(LimitNote::Undecided {
                            entry: entry_name.to_string(),
                            budget,
                            error: err,
                        });
                        (
                            EntryEvent::Dropped {
                                entry: located.entry,
                                stage: SearchStage::Align,
                                reason: DropReason::ResourceLimit,
                            },
                            true,
                        )
                    }
                }
            }
        };
        align_work.seconds += started.elapsed().as_secs_f64();
        Ok((
            event,
            align_work,
            resource_incomplete,
            raised_notes,
            limited_notes,
        ))
    }
}

#[cfg(test)]
impl Searcher<'_> {
    /// The searcher with slices of `slice` candidates in stage 2, so few candidates fill several.
    pub(crate) fn with_locate_slice(mut self, slice: usize) -> Self {
        self.locate_slice = slice;
        self
    }

    /// The searcher with a smaller limit on materialized locations.
    pub(crate) fn with_location_limit(mut self, budget: usize) -> Self {
        self.location_limit = budget;
        self
    }

    /// The searcher with exact-input reuse of stage 3 on for every query, or off.
    pub(crate) fn with_reuse(mut self, reuse: bool) -> Self {
        self.reuse_from = if reuse { 0 } else { u64::MAX };
        self.selective = reuse;
        self
    }

    /// The searcher with the selective reuse of short queries for every query.
    #[cfg(test)]
    pub(crate) fn with_selective(mut self) -> Self {
        (self.reuse_from, self.selective) = (u64::MAX, true);
        self
    }

    /// How often contigs of the searches so far led, took or waited for an exact reuse class.
    pub(crate) fn reuse_counts(&self) -> ReuseCounts {
        *lock(&self.reuse_counts)
    }
}

/// What every entry of one search shares besides the stage 2 request.
#[derive(Clone, Copy)]
struct Request<'a> {
    names: Option<(&'a Mutex<NameQueue>, &'a Shard)>,
    config: &'a SearchConfig,
    /// The query prepared lazily for stage 3, when the search goes that far.
    prepared: Option<LazyPrepared<'a>>,
    /// Reused across entries and limit raises of a large search.
    cache: Option<&'a ChainAlignCache>,
    control: SearchControl<'a>,
    events: &'a SyncSender<EntryEvent>,
    /// Query bases in low-complexity stretches.
    low_complexity: u64,
    /// The held seeds of the batch of the query and the parts shared with other shards, which a
    /// raise of a limit lets go.
    batch: Option<&'a BatchSeeds>,
    shared: Option<&'a SharedQuery>,
    /// The held seeds of all shards and the lookups of all seed schemes, which a raise lets go.
    parts: BatchParts<'a>,
    /// The entries that passed a limit of stage 3, with the error of the limit.
    passed: &'a Mutex<Vec<(LocatedEntry, AlignStageError)>>,
    /// Optional stage-3 work stealer invoked after stage 2 locates a candidate entry.
    stealer: Option<&'a Stage3StealerFn<'a>>,
    /// The exact-input reuse of stage 3 in the first try of each entry.
    reuse: Option<&'a ExactReuse>,
    /// Entries that wait for another worker's alignment of an equal contig.
    deferred: Option<&'a Mutex<Vec<(LocatedEntry, PackedSequence)>>>,
}

/// The last event of an aligned entry and how it kept within its limits, or the limit it passed.
type Concluded = Result<(EntryEvent, Option<Limited>), AlignStageError>;

/// Callback that can offload a located entry's stage-3 alignment when backlog is high.
#[allow(clippy::type_complexity)]
pub type Stage3StealerFn<'a> = dyn Fn(&LocatedEntry, usize) -> Option<(AlignStageWork, bool, Vec<LimitNote>, Vec<LimitNote>)>
    + Sync
    + 'a;

/// What one worker thread keeps across entries: its buffers and its share of the work.
#[derive(Default)]
struct Worker {
    locate_workspace: LocateWorkspace,
    locate: LocateWork,
    align: AlignStageWork,
    resource_incomplete: bool,
    raised: Vec<LimitNote>,
    limited: Vec<LimitNote>,
}

/// Why a worker stopped taking entries: the error, and the stage the entry was in.
struct Halt {
    stage: SearchStage,
    error: SearchError,
}

/// What a worker hands back once the queue is empty: its work, and the error that halted it.
struct WorkerEnd {
    worker: Worker,
    result: Result<(), SearchError>,
}

/// The candidate entries of one search as a work queue: workers take the next entry in order
/// until the queue is empty. After a stop or a failure the rest are reported as unfinished.
struct EntryQueue<'a> {
    candidates: &'a [PossibleEntry],
    control: SearchControl<'a>,
    request: &'a Request<'a>,
    next: AtomicUsize,
    /// Set by the first worker that stops or fails, so the others take no more entries.
    halted: AtomicBool,
}

impl<'a> EntryQueue<'a> {
    fn new(candidates: &'a [PossibleEntry], request: &'a Request<'a>) -> Self {
        Self {
            candidates,
            control: request.control,
            request,
            next: AtomicUsize::new(0),
            halted: AtomicBool::new(false),
        }
    }

    /// Accumulates worker results and the first worker error. Defer a stolen entry's
    /// `ResourceIncomplete` until all slices and retries finish, so a later stop or failure
    /// takes precedence. When `warmup` is set, run leading cluster representatives first.
    fn run<F, P>(
        &self,
        finish: F,
        prefetch: P,
        warmup: Option<usize>,
        summary: &mut SearchSummary,
    ) -> bool
    where
        F: Fn(usize, usize, bool, &PossibleEntry, &mut Worker) -> Result<(), Halt> + Sync,
        P: Fn(usize) + Sync,
    {
        prefetch(0);
        if let Some(split) = warmup.filter(|&split| split > 0 && split < self.candidates.len()) {
            let mut incomplete = self.run_part(0, split, &finish, &prefetch, summary);
            if self.halted.load(Ordering::Relaxed) {
                for rest in &self.candidates[split..] {
                    self.unfinished(rest.entry, SearchStage::Locate);
                }
                return incomplete;
            }
            incomplete |= self.run_part(split, self.candidates.len(), &finish, &prefetch, summary);
            return incomplete;
        }
        self.run_part(0, self.candidates.len(), &finish, &prefetch, summary)
    }

    fn run_part<F, P>(
        &self,
        start: usize,
        end: usize,
        finish: &F,
        prefetch: &P,
        summary: &mut SearchSummary,
    ) -> bool
    where
        F: Fn(usize, usize, bool, &PossibleEntry, &mut Worker) -> Result<(), Halt> + Sync,
        P: Fn(usize) + Sync,
    {
        self.next.store(start, Ordering::Relaxed);
        let threads = rayon::current_num_threads();
        let workers = threads.min(end.saturating_sub(start));
        let ends: Vec<WorkerEnd> = (0..workers)
            .into_par_iter()
            .map(|_| self.work_on(end, threads, finish, prefetch))
            .collect();
        let mut resource_incomplete = false;
        for end in ends {
            summary.locate.add(&end.worker.locate);
            summary.align.add(&end.worker.align);
            summary.raised.extend(end.worker.raised);
            summary.limited.extend(end.worker.limited);
            resource_incomplete |= end.worker.resource_incomplete;
            if let (Completion::Complete, Err(error)) = (&summary.completion, end.result) {
                summary.completion = error.into();
            }
        }
        resource_incomplete
    }

    fn work_on<F, P>(&self, end: usize, threads: usize, finish: &F, prefetch: &P) -> WorkerEnd
    where
        F: Fn(usize, usize, bool, &PossibleEntry, &mut Worker) -> Result<(), Halt>,
        P: Fn(usize),
    {
        let mut worker = Worker::default();
        while let Some((index, possible)) = self.take_until(end) {
            if self.halted.load(Ordering::Relaxed) {
                self.unfinished(possible.entry, SearchStage::Locate);
                continue;
            }
            prefetch(index + 1);
            let backlog = self.candidates.len().saturating_sub(index + 1);
            // Skip nested per-contig Rayon splits while outer entries saturate all threads.
            let parallel = end.saturating_sub(index + 1) < threads;
            let result = match self.control.check() {
                Err(stopped) => Err(Halt {
                    stage: SearchStage::Locate,
                    error: SearchError::Stopped(stopped),
                }),
                Ok(()) => finish(index, backlog, parallel, possible, &mut worker),
            };
            if let Err(Halt { stage, error }) = result {
                self.halted.store(true, Ordering::Relaxed);
                self.unfinished(possible.entry, stage);
                while let Some((_, rest)) = self.take_until(end) {
                    self.unfinished(rest.entry, SearchStage::Locate);
                }
                return WorkerEnd {
                    worker,
                    result: Err(error),
                };
            }
        }
        WorkerEnd {
            worker,
            result: Ok(()),
        }
    }

    /// Reports every entry of the queue as unfinished in `stage`, when the search ends before
    /// any entry is taken.
    fn give_up(&self, stage: SearchStage) {
        let end = self.candidates.len();
        while let Some((_, rest)) = self.take_until(end) {
            self.unfinished(rest.entry, stage);
        }
    }

    /// The next entry before `end` and its place in the queue.
    fn take_until(&self, end: usize) -> Option<(usize, &'a PossibleEntry)> {
        let index = self.next.fetch_add(1, Ordering::Relaxed);
        (index < end)
            .then(|| self.candidates.get(index).map(|possible| (index, possible)))
            .flatten()
    }

    fn unfinished(&self, entry: u32, stage: SearchStage) {
        // A dropped receiver means nobody listens any more.
        let _ = self
            .request
            .emit(EntryEvent::Unfinished { entry, stage }, stage, None);
    }
}

impl Request<'_> {
    fn held_bytes(&self) -> u64 {
        let batches = self.parts.seeds.iter().flatten().map(|item| &*item.seeds);
        let seeds = batches
            .filter(|item| self.batch.is_none_or(|own| !std::ptr::eq(*item, own)))
            .chain(self.batch)
            .map(|batch| lock(batch).as_ref().map_or(0, |held| held.bytes))
            .sum::<u64>();
        let shared = self
            .parts
            .shared
            .iter()
            .flatten()
            .filter(|item| self.shared.is_none_or(|own| !std::ptr::eq(*item, own)))
            .chain(self.shared)
            .filter_map(SharedQuery::kept_bytes)
            .sum::<u64>();
        seeds.saturating_add(shared)
    }

    fn emit(
        &self,
        event: EntryEvent,
        stage: SearchStage,
        packed: Option<PackedSequence>,
    ) -> Result<(), Halt> {
        let send = |event| {
            self.events.send(event).map_err(|_| Halt {
                stage,
                error: SearchError::Stopped(Stopped::Asked),
            })
        };
        if let Some((pending, shard)) = self.names {
            let names = match (&event, packed) {
                (EntryEvent::Confirmed { aligned, contigs }, Some(packed))
                    if contigs.is_empty()
                        && packed.batched_names()
                        && !packed.names_prefetched() =>
                {
                    let mosaic = &aligned.decision.mosaic;
                    let primary = mosaic.primary.iter().map(|selected| &selected.fragment);
                    let contigs: Vec<_> = primary
                        .chain(&mosaic.alternatives)
                        .map(|f| f.contig_index)
                        .collect();
                    Some((packed, contigs))
                }
                _ => None,
            };
            let mut queue = lock(pending);
            if !matches!(event, EntryEvent::Unfinished { .. })
                && let Some(error) = queue.error.take()
            {
                return Err(Halt { stage, error });
            }
            if names.is_none() && queue.pending.is_empty() && queue.emitted == queue.batches {
                return send(event);
            }
            queue.push(event, names);
            if queue.full(shard.is_network()) {
                NameQueue::flush(pending, queue, shard, self.events);
            }
            return Ok(());
        }
        send(event)
    }
}

/// Keep subsequent events behind a pending confirmation, including drops and new locations.
#[derive(Default)]
struct NameQueue {
    pending: Vec<PendingEvent>,
    confirmed: usize,
    batches: usize,
    emitted: usize,
    ready: BTreeMap<usize, Vec<DecodedEvent>>,
    bytes: u64,
    error: Option<SearchError>,
}

struct PendingEvent {
    event: EntryEvent,
    names: Option<(PackedSequence, Vec<u32>)>,
}

type DecodedEvent = (EntryEvent, Option<SearchError>);

impl NameQueue {
    fn push(&mut self, event: EntryEvent, names: Option<(PackedSequence, Vec<u32>)>) {
        self.bytes += event.held_bytes();
        if let Some((packed, indices)) = &names {
            self.confirmed += 1;
            self.bytes += (packed.table_arc().memory_bytes() + indices.capacity() * 4) as u64;
        }
        self.pending.push(PendingEvent { event, names });
    }

    fn full(&self, network: bool) -> bool {
        let limit = if network { 256 } else { 128 };
        self.confirmed >= limit || self.bytes >= 32 << 20
    }

    fn flush(
        pending: &Mutex<Self>,
        mut queue: std::sync::MutexGuard<'_, Self>,
        shard: &Shard,
        events: &SyncSender<EntryEvent>,
    ) {
        if queue.pending.is_empty() {
            return;
        }
        let number = queue.batches;
        queue.batches += 1;
        let batch = std::mem::take(&mut queue.pending);
        let count = std::mem::take(&mut queue.confirmed);
        queue.bytes = 0;
        drop(queue);
        let wanted = batch.iter().filter_map(|item| {
            let (packed, indices) = item.names.as_ref()?;
            Some((item.event.entry(), packed, indices.as_slice()))
        });
        let fetched = if shard.is_network() && !shard.search_ceph() {
            shard.read_names_batch(wanted)
        } else {
            shard.hint_names(wanted);
            BTreeMap::new()
        };
        let decode = |item: PendingEvent| {
            let names = fetched.get(&item.event.entry());
            item.decode(names)
        };
        let decoded: Vec<_> = if count >= 4 {
            batch.into_par_iter().map(decode).collect()
        } else {
            batch.into_iter().map(decode).collect()
        };
        Self::send_batch(pending, number, decoded, events);
    }

    fn send_batch(
        pending: &Mutex<Self>,
        number: usize,
        decoded: Vec<DecodedEvent>,
        events: &SyncSender<EntryEvent>,
    ) {
        let mut queue = lock(pending);
        queue.ready.insert(number, decoded);
        // Only the worker that removes the next batch sends it. Advance
        // the cursor after sending so later completions cannot overtake it.
        let mut next = queue.emitted;
        while let Some(decoded) = queue.ready.remove(&next) {
            drop(queue);
            let mut failure = None;
            for (event, error) in decoded {
                failure = failure.or(error);
                if events.send(event).is_err() {
                    failure.get_or_insert(SearchError::Stopped(Stopped::Asked));
                    break;
                }
            }
            queue = lock(pending);
            if queue.error.is_none() {
                queue.error = failure;
            }
            next += 1;
            queue.emitted = next;
        }
    }
}

impl PendingEvent {
    fn decode(mut self, names: Option<&BTreeMap<u64, Vec<u8>>>) -> DecodedEvent {
        if let (EntryEvent::Confirmed { contigs, .. }, Some((packed, indices))) =
            (&mut self.event, self.names)
        {
            match packed.load_contigs(indices, false, names) {
                Ok(found) => *contigs = found,
                Err(error) => {
                    let unfinished = EntryEvent::Unfinished {
                        entry: self.event.entry(),
                        stage: SearchStage::Align,
                    };
                    return (unfinished, Some(error.into()));
                }
            }
        }
        (self.event, None)
    }
}

/// The candidates that each cluster still has, so that a search which keeps nothing for others
/// drops what it decoded of a cluster with the last of them.
struct ClusterTurns<'a> {
    shard: &'a Shard,
    left: crate::FastMap<u32, AtomicUsize>,
    /// The results that the search keeps for other members of the same cluster.
    reuse: Option<&'a ExactReuse>,
}

impl<'a> ClusterTurns<'a> {
    /// Counts the `candidates` of each cluster when `release` is set, else none.
    fn new(
        shard: &'a Shard,
        candidates: &[PossibleEntry],
        (release, reuse): (bool, Option<&'a ExactReuse>),
    ) -> Self {
        let mut left = crate::FastMap::<u32, AtomicUsize>::default();
        for candidate in candidates.iter().filter(|_| release) {
            if let Some(cluster) = shard.cluster_of(candidate.entry) {
                *left.entry(cluster).or_default().get_mut() += 1;
            }
        }
        Self { shard, left, reuse }
    }

    /// Counts `entry` as decided.
    fn done(&self, entry: u32) {
        if self.left.is_empty() {
            return;
        }
        if let Some(cluster) = self.shard.cluster_of(entry)
            && let Some(left) = self.left.get(&cluster)
            && left.fetch_sub(1, Ordering::AcqRel) == 1
        {
            let released = self.shard.release_cluster(cluster);
            if let (Some(id), Some(reuse)) = (released, self.reuse) {
                reuse.forget_cluster(id);
            }
        }
    }
}

/// Sorts candidates in storage order with cluster representatives (`local == 0`) first. When
/// multi-threaded `ExactReuse` is active, interleaves clusters in bounded locality batches so
/// sibling threads work on distinct clusters instead of colliding on `Busy`.
fn order_candidates(shard: &Shard, candidates: &mut [PossibleEntry], threads: usize, spread: bool) {
    let entries = &shard.manifest().entries;
    candidates.par_sort_unstable_by_key(|candidate| {
        let (file, offset, entry) = shard.sequence_order(candidate.entry);
        let local = entries
            .get(candidate.entry as usize)
            .and_then(|record| record.cluster)
            .map_or(0, |at| at.local);
        (file, offset, local, entry)
    });
    if !spread || threads <= 1 {
        return;
    }
    let cluster_of = |entry: u32| {
        entries
            .get(entry as usize)
            .and_then(|record| record.cluster)
            .map(|at| at.cluster)
    };
    let mut at = 0;
    while at < candidates.len() {
        if cluster_of(candidates[at].entry).is_none() {
            at += 1;
            continue;
        }
        let start = at;
        while at < candidates.len() && cluster_of(candidates[at].entry).is_some() {
            at += 1;
        }
        interleave_run(&mut candidates[start..at], cluster_of, threads);
    }
}

/// Most clusters whose entries are searched side by side.
const CLUSTERS_ASIDE: usize = 12;

/// Round-robin interleaves clustered candidates in balanced batches of up to `threads`
/// (clamped to 2..=`CLUSTERS_ASIDE`) adjacent clusters to bound simultaneously open packs and decoded blocks.
fn interleave_run(
    run: &mut [PossibleEntry],
    cluster_of: impl Fn(u32) -> Option<u32>,
    threads: usize,
) {
    let mut groups: Vec<(usize, usize)> = Vec::new();
    let mut pos = 0;
    while pos < run.len() {
        let cid = cluster_of(run[pos].entry);
        let start = pos;
        pos += 1;
        while pos < run.len() && cluster_of(run[pos].entry) == cid {
            pos += 1;
        }
        groups.push((start, pos));
    }
    if groups.len() <= 1 {
        return;
    }
    let max_width = threads.clamp(2, CLUSTERS_ASIDE);
    let chunks = groups.len().div_ceil(max_width).max(1);
    let base_size = groups.len() / chunks;
    let extra = groups.len() % chunks;
    let mut out = Vec::with_capacity(run.len());
    let mut group_idx = 0;
    for chunk in 0..chunks {
        let width = base_size + usize::from(chunk < extra);
        let mut active: Vec<(usize, usize)> = groups[group_idx..group_idx + width].to_vec();
        group_idx += width;
        while !active.is_empty() {
            active.retain_mut(|(cur, end)| {
                out.push(run[*cur].clone());
                *cur += 1;
                *cur < *end
            });
        }
    }
    run.clone_from_slice(&out);
}

/// Index of the first follower repeating a cluster within the leading `threads` entries of
/// `slice`: running `slice[..split]` first finishes cluster reps before sibling followers start.
fn rep_split(shard: &Shard, slice: &[PossibleEntry], threads: usize) -> Option<usize> {
    if threads <= 1 || slice.len() <= 1 {
        return None;
    }
    let entries = &shard.manifest().entries;
    let limit = slice.len().min(threads);
    let mut seen = Vec::with_capacity(limit);
    for (at, candidate) in slice[..limit].iter().enumerate() {
        let Some(cluster) = entries
            .get(candidate.entry as usize)
            .and_then(|record| record.cluster)
            .map(|at| at.cluster)
        else {
            continue;
        };
        if seen.contains(&cluster) {
            return Some(at);
        }
        seen.push(cluster);
    }
    None
}

fn entries_ahead(cache_ram: Option<u64>) -> usize {
    match cache_ram {
        Some(ram) if ram < 512 << 20 => 256,
        _ => ENTRIES_AHEAD,
    }
}

fn hint_alignment(packed: &PackedSequence, windows: &[ContigWindows], cache_ram: Option<u64>) {
    let windows = windows.iter().flat_map(|window| {
        let contig = window.contig as usize;
        window.ranges.iter().map(move |range| (contig, range))
    });
    packed.hint_windows(windows, ahead_bytes(cache_ram));
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::index::ColorSetId;
    use crate::test_support::{random_bases, rng, test_shard};
    use rand::RngExt;

    #[test]
    fn prefetch_depth() {
        assert_eq!(entries_ahead(Some((512 << 20) - 1)), 256);
        assert_eq!(entries_ahead(Some(512 << 20)), 512);
        assert_eq!(entries_ahead(None), 512);
    }

    #[test]
    fn windows_share_budget() {
        let source = Arc::new(crate::storage::Hinted(Mutex::default(), ReadCost::Request));
        let table = crate::index::ContigTable::new([2 << 20], Vec::new());
        let packed =
            PackedSequence::open_checked(source.clone(), Arc::new(table), Default::default());
        let mut windows = [ContigWindows {
            contig: 0,
            ranges: vec![0..1024, 1 << 20..(1 << 20) + 1024],
        }];
        hint_alignment(&packed, &windows, Some(512 << 20));
        assert!(lock(&source.0).is_empty());
        windows[0].ranges[1].end = 2 << 20;
        hint_alignment(&packed, &windows, Some(512 << 20));
        assert!(!lock(&source.0).is_empty());
    }

    #[test]
    fn remote_name_decoding() {
        let directory = tempfile::tempdir().unwrap();
        let mut random = rng(241);
        let query = random_bases(&mut random, 1500);
        let shard = test_shard(directory.path(), &[vec![query.clone()]]);
        let searcher = Searcher::new(&shard).unwrap();
        let config = crate::test_support::search_config(1);
        let prepared = PreparedQuery::new(&query, false, &config.align).unwrap();
        let located = LocatedEntry {
            entry: 0,
            coverage_bound: query.len() as u64,
            containment_estimate: 1.0,
            alignment_windows: vec![crate::search::ContigWindows {
                contig: 0,
                ranges: std::iter::once(0..query.len() as u64).collect(),
            }],
        };
        let large: Vec<_> = (0..128 << 10)
            .map(|_| random.random_range(b'!'..=b'~'))
            .collect();
        for (name, deferred) in [(b"small".as_slice(), false), (&large, true)] {
            let packed = PackedSequence::remote_entry(&query, name);
            let queue = Mutex::new(NameQueue::default());
            let (sender, receiver) = std::sync::mpsc::sync_channel(1);
            let request = Request {
                names: Some((&queue, &shard)),
                config: &config,
                prepared: None,
                cache: None,
                control: crate::test_support::no_stop(),
                events: &sender,
                low_complexity: 0,
                batch: None,
                shared: None,
                parts: BatchParts::default(),
                passed: &Mutex::new(Vec::new()),
                stealer: None,
                reuse: None,
                deferred: None,
            };
            let (event, _) = searcher
                .align(
                    &prepared,
                    &packed,
                    &located,
                    &request,
                    &mut Worker::default(),
                    None,
                )
                .unwrap()
                .unwrap();
            let EntryEvent::Confirmed { contigs, .. } = &event else {
                panic!()
            };
            assert_eq!(contigs.is_empty(), deferred);
            assert!(
                request
                    .emit(event, SearchStage::Align, Some(packed))
                    .is_ok()
            );
            assert_eq!(lock(&queue).confirmed, usize::from(deferred));
            NameQueue::flush(&queue, lock(&queue), &shard, &sender);
            let EntryEvent::Confirmed { contigs, .. } = receiver.try_recv().unwrap() else {
                panic!()
            };
            assert!(contigs[&0].name.as_bytes() == name);
        }
    }

    #[test]
    fn names_stay_ordered() {
        let queue = Mutex::new(NameQueue::default());
        let (sender, receiver) = std::sync::mpsc::sync_channel(2);
        let batch = |entry| {
            vec![(
                EntryEvent::Unfinished {
                    entry,
                    stage: SearchStage::Align,
                },
                None,
            )]
        };
        NameQueue::send_batch(&queue, 1, batch(9), &sender);
        assert!(receiver.try_recv().is_err());
        NameQueue::send_batch(&queue, 0, batch(7), &sender);
        assert_eq!(receiver.try_recv().unwrap().entry(), 7);
        assert_eq!(receiver.try_recv().unwrap().entry(), 9);
    }

    /// A kept plan is the plan of the rule and target asked for, also when they change.
    #[test]
    fn plans_kept_exact() {
        let directory = tempfile::tempdir().unwrap();
        let shard = test_shard(directory.path(), &[vec![random_bases(&mut rng(7), 2_000)]]);
        let searcher = Searcher::new(&shard).unwrap();
        let mut lower = SearchConfig::default();
        lower.rule.min_identity = 0.8;
        for config in [
            SearchConfig::default(),
            lower,
            lower,
            SearchConfig::default(),
        ] {
            for (length, circular) in [(1_299, false), (1_299, true), (50_000, false)] {
                let (rule, budget) = (&config.rule, config.max_miss);
                let plan = lookup_plan(&searcher.models, rule, budget, length, circular);
                assert_eq!(searcher.plan(length, circular, &config), plan);
            }
        }
    }

    #[test]
    fn filtered_pass_fits() {
        let directory = tempfile::tempdir().unwrap();
        let data = random_bases(&mut rng(117), 900);
        let shard = crate::test_support::shard_with_scheme(
            directory.path(),
            &[vec![data.clone()]],
            SeedScheme::default(),
        );
        let searcher = Searcher::new(&shard).unwrap();
        let mut config = SearchConfig::default();
        config.rule.min_identity = 0.8;
        let length = data.len() as u64;
        let raw = searcher.lookup_bound(length, false, &config);
        let keys = searcher.filtered_bound(length, false, &config);
        let sketch = 920_000_000;
        assert_eq!(raw, 10_432_800);
        assert!(!Searcher::share_sketch(sketch, raw));
        assert!(Searcher::share_sketch(sketch, keys), "{keys}");
        assert_eq!(keys, (raw * 13).div_ceil(100));
        let queries = [(data.as_slice(), false); 2];
        assert!(
            searcher
                .prepare_batch(&queries, &config, 1)
                .iter()
                .all(Option::is_none)
        );
    }

    #[test]
    fn network_shares_locators() {
        use crate::test_support::{search_config, search_with};

        let directory = tempfile::tempdir().unwrap();
        let query = random_bases(&mut rng(716), 800);
        let mut shard = test_shard(directory.path(), &vec![vec![query.clone()]; 6]);
        shard.network_seeds();
        let config = SearchConfig {
            last_stage: SearchStage::Locate,
            frequent_seed_entries: Some(12),
            ..search_config(2)
        };
        let searcher = Searcher::new(&shard).unwrap();
        assert_eq!(searcher.locate_slice, 32768);
        let (summary, expected) = search_with(&searcher, &query, false, &config, false);
        assert_eq!(summary.sketch.frequent_seeds, 0);
        assert_eq!(summary.locate.entries, 6);
        let reads = shard.seed_file().locator_bucket_reads();
        assert!(reads > 0);
        shard.seed_file().reset_locator_bucket_reads();
        let split = searcher.with_locate_slice(2);
        let (_, events) = search_with(&split, &query, false, &config, false);
        assert_eq!(events, expected);
        assert_eq!(shard.seed_file().locator_bucket_reads(), reads);
    }

    #[test]
    fn shared_batch_events() {
        use crate::test_support::{gated_shard, no_stop, search_config};
        let mut random = rng(301);
        let bases: Vec<_> = (0..4).map(|_| random_bases(&mut random, 180)).collect();
        let dirs: Vec<_> = (0..4).map(|_| tempfile::tempdir().unwrap()).collect();
        let shards: Vec<_> = dirs
            .iter()
            .zip(&bases)
            .map(|(dir, query)| gated_shard(dir.path(), &[vec![query.clone()]]))
            .collect();
        let files: Vec<_> = shards.iter().map(Shard::seed_file).collect();
        let queries: Vec<_> = bases.iter().map(|q| (q.as_slice(), false)).collect();
        let mut config = search_config(1);
        let first = Searcher::new(&shards[0]).unwrap();
        let limit = 32 << 20;
        for identity in [0.95, 0.8] {
            config.rule.min_identity = identity;
            let repeated = first.prepare_batch(&vec![queries[0]; 1033], &config, limit);
            assert!(repeated.iter().all(Option::is_some));
            assert_eq!(PreparedKmers::batches(&repeated).count(), 1);
            assert!(repeated[0].as_ref().unwrap().held_bytes() <= limit);
        }
        for width in [1, 2, 4] {
            let group = first.prepare_group(&files[..width], &queries, &config, limit);
            assert_eq!(group.len(), width);
            for (shard, batch) in shards.iter().zip(group) {
                let searcher = Searcher::new(shard).unwrap();
                for (&(query, circular), item) in queries.iter().zip(batch) {
                    assert!(item.is_some());
                    let run = |prepared| {
                        let (tx, rx) = std::sync::mpsc::sync_channel(16);
                        let parts = (prepared, None, BatchParts::default());
                        searcher
                            .search_prepared(query, circular, &config, no_stop(), &tx, parts)
                            .unwrap();
                        rx.try_iter().collect::<Vec<_>>()
                    };
                    assert!(run(item) == run(None));
                }
            }
        }
    }

    /// Searchers of one run keep one set of stage 3 buffers, and find what their own would.
    #[test]
    fn searchers_share_workspace() {
        use crate::test_support::{no_stop, search_config};
        let mut random = rng(0x5ea);
        let query = random_bases(&mut random, 3_000);
        let dirs = [tempfile::tempdir().unwrap(), tempfile::tempdir().unwrap()];
        let shards = dirs.each_ref().map(|dir| {
            let copy = crate::test_support::with_substitutions(&mut random, &query, 0.98);
            test_shard(dir.path(), &[vec![copy], vec![query.clone()]])
        });
        let config = search_config(1);
        let run = |searcher: &Searcher<'_>| {
            let (tx, rx) = std::sync::mpsc::sync_channel(64);
            searcher
                .search(&query, false, &config, no_stop(), &tx)
                .unwrap();
            rx.try_iter().collect::<Vec<_>>()
        };
        let own = shards.each_ref().map(|shard| Searcher::new(shard).unwrap());
        let mut shared = shards.each_ref().map(|shard| Searcher::new(shard).unwrap());
        let (first, rest) = shared.split_first_mut().unwrap();
        rest[0].share_workspace(first);
        assert!(Arc::ptr_eq(&shared[0].workspace, &shared[1].workspace));
        for (own, shared) in own.iter().zip(&shared) {
            let found = run(own);
            assert!(
                found
                    .iter()
                    .any(|e| matches!(e, EntryEvent::Confirmed { .. }))
            );
            assert!(found == run(shared));
        }
    }

    #[test]
    fn splits_large_batch() {
        let directory = tempfile::tempdir().unwrap();
        let bases = random_bases(&mut rng(823), 500);
        let large = vec![b'N'; 200_000];
        let shard = test_shard(directory.path(), &[vec![bases.clone()]]);
        let searcher = Searcher::new(&shard).unwrap();
        let mut config = crate::test_support::search_config(1);
        config.rule.min_identity = 1.0;
        let mut queries = [(&bases[..], false); 8];
        queries[0].0 = &large;
        let limit = 4 << 20;
        let prepared = searcher.prepare_batch(&queries, &config, limit);
        assert!(prepared[..2].iter().all(Option::is_none));
        assert!(prepared[2..].iter().all(Option::is_some));
        let batches: Vec<_> = PreparedKmers::batches(&prepared).collect();
        assert_eq!(batches.len(), 2);
        assert!(batches.iter().map(|batch| batch.held_bytes()).sum::<u64>() <= limit);
    }

    #[test]
    fn colors_follow_guard() {
        let directory = tempfile::tempdir().unwrap();
        let normal = random_bases(&mut rng(439), 800);
        let repeat = vec![b'A'; 800];
        let entries = vec![vec![normal.clone(), repeat.clone()]; 2];
        let shard = test_shard(directory.path(), &entries);
        let searcher = Searcher::new(&shard).unwrap();
        let mut config = crate::test_support::search_config(2);
        config.last_stage = SearchStage::Sketch;
        let queries = [
            (&repeat[..], false),
            (&normal[..], false),
            (&normal[..], false),
        ];
        let limit = 64 << 20;
        let batch = searcher.prepare_batch(&queries, &config, limit);
        let prepared = batch[0].as_ref().unwrap();
        assert!(prepared.held_bytes() <= limit);
        let held = prepared.held().unwrap();
        let cache = held.colors.as_ref().unwrap();
        assert!(!cache.populated());
        let stop = AtomicBool::new(false);
        let control = SearchControl {
            deadline: None,
            stop: &stop,
        };
        for (index, ((query, circular), prepared)) in queries.into_iter().zip(batch).enumerate() {
            let (sender, _receiver) = std::sync::mpsc::sync_channel(32);
            let parts = (prepared, None, BatchParts::default());
            let summary = searcher
                .search_prepared(query, circular, &config, control, &sender, parts)
                .unwrap();
            assert_eq!(summary.sketch.seeds_found > 0, index != 0);
            assert_eq!(cache.populated(), index != 0);
        }
    }

    #[test]
    fn shared_positions_repeat() {
        let stored = StoredSeed {
            bucket: 0,
            place: 0,
            color_set: ColorSetId(0),
            overflow: false,
        };
        let held: Vec<_> = (0..100_000).step_by(5).map(|key| (key, stored)).collect();
        let mut pairs = vec![(5, 1); CHUNK_SEEDS + 1];
        pairs.extend(
            (0..10_000)
                .rev()
                .map(|position| (u64::from(position % 11) * 991, position)),
        );
        let shared = SharedLookups::new(pairs, 0, MadeLookups::default(), u64::MAX);
        let kept = held_lookups(&shared.kept, &held);
        let expected: Vec<_> = shared
            .kept
            .iter()
            .copied()
            .filter(|&(key, _)| key % 5 == 0)
            .collect();
        assert!(kept.is_sorted());
        assert_eq!(kept, expected);
        let seeder = Seeder::new(SeedScheme::default()).unwrap();
        let query = QueryKmers::from_kept_sorted(&seeder, 10_000, 0, shared.made, kept);
        let count: usize = (0..query.distinct().len())
            .map(|index| query.positions(index as u32).len())
            .sum();
        assert_eq!(count, expected.len());
    }

    /// The bits never drop a held key and drop most keys that are not held.
    #[test]
    fn held_bits_exact() {
        let mut random = rng(0xb175);
        let mut keys = |count| -> Vec<u64> { (0..count).map(|_| random.random::<u64>()).collect() };
        let stored = StoredSeed {
            bucket: 0,
            place: 0,
            color_set: ColorSetId(0),
            overflow: false,
        };
        let held: Vec<(u64, StoredSeed)> = keys(10_000).into_iter().map(|k| (k, stored)).collect();
        let bits = HeldBits::new(&held);
        assert!(held.iter().all(|&(key, _)| bits.may_hold(key)));
        let passed = keys(100_000)
            .into_iter()
            .filter(|&k| bits.may_hold(k))
            .count();
        assert!(passed < 10_000, "{passed}");
        assert!(!HeldBits::new(&[]).may_hold(1 << 40));
    }

    #[test]
    fn held_probes_match() {
        let seeder = Seeder::new(SeedScheme::default()).unwrap();
        let query = random_bases(&mut rng(0x71a1), 129);
        let plan = LookupPlan::full(1);
        let (all, _, _) = QueryKmers::all_lookups(&seeder, &query, true, &plan);
        let stored = StoredSeed {
            bucket: 0,
            place: 0,
            color_set: ColorSetId(0),
            overflow: false,
        };
        for size in [0, 1, 15, 16, 17, all.len()] {
            let held: Vec<_> = all
                .iter()
                .take(size)
                .map(|&(key, _)| (key, stored))
                .collect();
            let bits = HeldBits::new(&held);
            let expected: Vec<_> = all
                .iter()
                .copied()
                .filter(|&(key, _)| bits.may_hold(key))
                .collect();
            let (kept, _, made, _) = QueryKmers::all_lookups_filtered(
                &seeder,
                &query,
                true,
                (&plan, LookupFilter::Held(&bits)),
            );
            assert_eq!(kept, expected);
            assert_eq!(made.all, all.len() as u64);
        }
    }

    #[test]
    fn large_query_prepared() {
        let query = random_bases(&mut rng(45), PARALLEL_PREP_MIN);
        let config = AlignStageConfig::default();
        let serial = PreparedQuery::new_serial(&query, false, &config).unwrap();
        for workers in [1, 4] {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(workers)
                .build()
                .unwrap();
            let slot = PreparedSlot::default();
            let lazy = LazyPrepared {
                query: &query,
                circular: false,
                config: &config,
                masked: &[],
                slot: &slot,
            };
            pool.install(|| lazy.prepare());
            let prepared = slot.built.get().unwrap();
            assert!(std::ptr::eq(prepared, lazy.get().unwrap()));
            assert!(prepared.bases() == serial.bases());
            assert_eq!(
                prepared.table().max_occurrences(),
                serial.table().max_occurrences()
            );
        }
    }

    /// Concurrent Rayon tasks contending on `PreparedSlot::get_or_build` for a large query must
    /// never self-deadlock through work stealing and must all observe the same built query.
    #[test]
    fn prepared_slot_contention() {
        let mut random = rng(0xdead_10c4);
        let query = random_bases(&mut random, 100_000);
        let config = AlignStageConfig::default();
        let masked = masked_stretches(&query);
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap();
        for _ in 0..8 {
            let slot = PreparedSlot::default();
            let ptrs: Vec<usize> = pool.install(|| {
                (0..32)
                    .into_par_iter()
                    .map(|_| {
                        let prepared = slot.get_or_build(&query, false, &config, &masked).unwrap();
                        std::ptr::from_ref(prepared) as usize
                    })
                    .collect()
            });
            assert!(slot.is_built());
            assert!(ptrs.iter().all(|&ptr| ptr == ptrs[0]));
        }
    }
}
