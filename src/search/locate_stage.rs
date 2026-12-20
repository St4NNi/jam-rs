//! Stage 2: the seed locations of each candidate entry, the second pruning and the alignment
//! windows.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::bound::CoverageBound;
use super::control::SearchControl;
use super::error::SearchError;
use super::events::DropReason;
use super::located::{ContigWindows, LocatedEntry};
use super::query::QueryKmers;
use super::sketch_stage::{FoundSeeds, PossibleEntry, SketchOutcome};
use crate::index::{PackedSequence, SeedFile, SeedLocation, Shard, StoredSeed};
use crate::storage::{ReadCost, lock};
use crate::{FastMap, FastSet};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::ops::Range;
use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Instant;

/// Seeds whose seed locations one parallel step reads.
const CHUNK_SEEDS: usize = 4096;

/// Bytes that the hints of one group of queries allocate at most, counted from the capacities of
/// both tables and of every range list. Hints that would need more pass on unchanged.
pub(super) const HINT_BYTES: u64 = 8 << 20;
/// A hinted locator bucket: the seed file, whether in its overflow tier, and the bucket.
type BucketKey = (usize, bool, u32);
/// The hinted base ranges of an entry, by shard and entry.
type RangeItem = ((usize, u32), Vec<Range<u64>>);
/// Bytes of one hinted range in a list.
const RANGE_BYTES: usize = size_of::<Range<u64>>();

/// Maximum distinct query k-mer index for using a dense bitset to deduplicate candidate seed hits.
const SEED_BITSET_MAX_INDEX: usize = 1 << 23;
/// Bytes of packed bases asked for ahead for one candidate entry, at most: a share of the block
/// cache, so that 512 entries ahead in each of 4 shards searched at once fill half of it, but at
/// least 256 KiB, the windows of about 64 seed bins apart. Without a cache, hints only reach
/// local files and have no bound.
const AHEAD_SHARE: u64 = 4096;
const MIN_AHEAD: u64 = 256 << 10;

/// The seed locations of one candidate entry: pairs of seed (an index into
/// `QueryKmers::distinct`) and seed location, ascending.
pub type EntryLocations = Vec<(u32, SeedLocation)>;

/// Seed locations read for several candidate entries: triples of the candidate's place among the
/// candidates, the seed and the seed location.
type CandidateLocations = Vec<(u32, u32, SeedLocation)>;

/// The work of stage 2.
#[derive(Clone, Copy, Debug, Default, Deserialize, PartialEq, Serialize)]
pub struct LocateWork {
    /// Candidate entries that stage 2 looked at.
    pub entries: u64,
    /// Pairs of seed and candidate entry looked up in the locator part.
    pub lookups: u64,
    /// Seed locations read.
    pub seed_locations: u64,
    /// Entries dropped by the second pruning or for lack of seed hits.
    pub dropped_entries: u64,
    /// Reserved `jam/3` counters. Exact keys need no verification reads.
    #[serde(default)]
    pub unverified_entries: u64,
    #[serde(default)]
    pub verified_bins: u64,
    /// Bins with seed hits, over all located entries.
    pub candidate_bins: u64,
    /// Alignment windows, over all located entries.
    pub alignment_windows: u64,
    /// Seconds spent in the stage, summed over threads.
    pub seconds: f64,
}

impl LocateWork {
    /// Adds the work of another part of the search.
    pub fn add(&mut self, other: &Self) {
        self.entries += other.entries;
        self.lookups += other.lookups;
        self.seed_locations += other.seed_locations;
        self.dropped_entries += other.dropped_entries;
        self.unverified_entries += other.unverified_entries;
        self.verified_bins += other.verified_bins;
        self.candidate_bins += other.candidate_bins;
        self.alignment_windows += other.alignment_windows;
        self.seconds += other.seconds;
    }
}

/// The read hints that the searches of one group of queries gave in each shard, so that a locator
/// bucket or a range of bases hinted by one search is not hinted again by another. Hints never
/// change what is read, so each search keeps its own reads, results and order.
pub struct GroupHints {
    ledger: Mutex<HintLedger>,
    /// Bytes that the ledger may allocate.
    budget: usize,
}

impl Default for GroupHints {
    fn default() -> Self {
        Self::within(HINT_BYTES)
    }
}

/// The hints so far: locator buckets by seed file and tier, merged base ranges by shard and
/// entry, the bytes of the capacities of all range lists, and what was offered and passed on.
#[derive(Default)]
struct HintLedger {
    buckets: FastSet<BucketKey>,
    ranges: FastMap<(usize, u32), Vec<Range<u64>>>,
    listed: usize,
    counts: HintCounts,
}

impl HintLedger {
    /// Bytes that both tables and all range lists allocate, at most.
    fn bytes(&self) -> usize {
        table_bytes::<BucketKey>(self.buckets.capacity())
            + table_bytes::<RangeItem>(self.ranges.capacity())
            + self.listed
    }

    /// The bytes after a table of `T` items, `len` of `capacity`, takes one more item.
    fn bytes_with<T>(&self, (len, capacity): (usize, usize)) -> usize {
        match len < capacity {
            true => self.bytes(),
            false => self.bytes() - table_bytes::<T>(capacity) + table_bytes::<T>(grown(capacity)),
        }
    }
}

/// Locator buckets and bases that the searches of a group offered as hints, and those passed on.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct HintCounts {
    pub offered_buckets: u64,
    pub passed_buckets: u64,
    pub offered_bases: u64,
    pub passed_bases: u64,
}

impl HintCounts {
    /// Adds the counts of another group.
    pub fn add(&mut self, other: &Self) {
        self.offered_buckets += other.offered_buckets;
        self.passed_buckets += other.passed_buckets;
        self.offered_bases += other.offered_bases;
        self.passed_bases += other.passed_bases;
    }
}

impl GroupHints {
    /// Hints of a group that allocate at most `budget` bytes.
    pub(super) fn within(budget: u64) -> Self {
        Self {
            ledger: Mutex::default(),
            budget: usize::try_from(budget).unwrap_or(usize::MAX),
        }
    }

    /// What the searches offered and passed on so far.
    pub fn counts(&self) -> HintCounts {
        lock(&self.ledger).counts
    }

    /// Forgets every hint, so that its memory goes before a limit is raised.
    pub(super) fn clear(&self) {
        let mut ledger = lock(&self.ledger);
        let counts = ledger.counts;
        *ledger = HintLedger {
            counts,
            ..HintLedger::default()
        };
    }

    /// Whether any hint is kept, in tests.
    #[cfg(test)]
    pub(super) fn holds_any(&self) -> bool {
        let ledger = lock(&self.ledger);
        !ledger.buckets.is_empty() || !ledger.ranges.is_empty()
    }

    /// Keeps of the ascending `buckets` of a tier of `file` those that no search hinted yet.
    fn keep_new(&self, file: &SeedFile, overflow: bool, buckets: &mut Vec<u32>) {
        let file = std::ptr::from_ref(file) as usize;
        let mut ledger = lock(&self.ledger);
        ledger.counts.offered_buckets += buckets.len() as u64;
        buckets.retain(|&bucket| {
            let key = (file, overflow, bucket);
            if ledger.buckets.contains(&key) {
                return false;
            }
            let table = (ledger.buckets.len(), ledger.buckets.capacity());
            if ledger.bytes_with::<BucketKey>(table) <= self.budget {
                ledger.buckets.insert(key);
            }
            true
        });
        ledger.counts.passed_buckets += buckets.len() as u64;
    }

    /// The parts of `ranges` (bases of `entry` in `shard`, ascending by start) that no search
    /// hinted yet, or `None` when the entry and all of them were hinted before. When keeping
    /// them would pass the budget, all of `ranges` pass on as they are.
    pub(super) fn unhinted(
        &self,
        shard: &Shard,
        entry: u32,
        ranges: Vec<Range<u64>>,
    ) -> Option<Vec<Range<u64>>> {
        let key = (std::ptr::from_ref(shard) as usize, entry);
        let mut ledger = lock(&self.ledger);
        let offered = union_bases(&ranges);
        ledger.counts.offered_bases += offered;
        let (fresh, wanted, capacity) = match ledger.ranges.get(&key) {
            Some(hinted) => (
                false,
                wanted_capacity(hinted, hinted.capacity(), &ranges),
                hinted.capacity(),
            ),
            None => (true, wanted_capacity(&[], 0, &ranges), 0),
        };
        let table = (ledger.ranges.len(), ledger.ranges.capacity());
        let bytes = match fresh {
            true => ledger.bytes_with::<RangeItem>(table),
            false => ledger.bytes(),
        };
        if bytes + (wanted - capacity) * RANGE_BYTES > self.budget {
            ledger.counts.passed_bases += offered;
            return Some(ranges);
        }
        let HintLedger {
            ranges: seen,
            listed,
            counts,
            ..
        } = &mut *ledger;
        let hinted = seen.entry(key).or_default();
        // Room for every merge at once, so no merge allocates.
        hinted.reserve_exact(wanted - hinted.len());
        let mut left = Vec::new();
        for range in ranges.into_iter().filter(|range| !range.is_empty()) {
            uncovered(hinted, &range, &mut left);
            merge_range(hinted, range);
        }
        // Merges that leave most of a long list empty give its memory back.
        if hinted.capacity() > 16 && 4 * hinted.len() <= hinted.capacity() {
            hinted.shrink_to(2 * hinted.len());
        }
        *listed = *listed + hinted.capacity() * RANGE_BYTES - capacity * RANGE_BYTES;
        counts.passed_bases += union_bases(&left);
        (fresh || !left.is_empty()).then_some(left)
    }
}

/// The capacity that `hinted`, with room for `capacity`, needs to take `ranges`: a range that
/// touches none of `hinted` may add one, one that touches any never adds, as merged ranges only
/// grow. A list that needs more grows to at least double.
fn wanted_capacity(hinted: &[Range<u64>], capacity: usize, ranges: &[Range<u64>]) -> usize {
    let touches = |range: &Range<u64>| {
        let first = hinted.partition_point(|done| done.end < range.start);
        hinted
            .get(first)
            .is_some_and(|done| done.start <= range.end)
    };
    let added = (ranges.iter())
        .filter(|range| !range.is_empty() && !touches(range))
        .count();
    match hinted.len() + added <= capacity {
        true => capacity,
        false => (hinted.len() + added).max(2 * capacity).max(4),
    }
}

/// Bytes that a hashbrown table of `T` items with room for `capacity` allocates at most: eight
/// buckets for seven items, or one more bucket than items in a small table, a control byte for
/// each bucket, and a group of control bytes with alignment.
fn table_bytes<T>(capacity: usize) -> usize {
    match capacity {
        0 => 0,
        _ => (capacity + capacity / 7 + 1) * (size_of::<T>() + 1) + 32,
    }
}

/// The capacity of a full hashbrown table of `capacity` items after it grows for one more,
/// at most: it doubles its buckets, or takes four of none.
fn grown(capacity: usize) -> usize {
    2 * capacity + 3
}

/// Bases of the union of `ranges`, which ascend by start, as joined hints read them.
fn union_bases(ranges: &[Range<u64>]) -> u64 {
    let mut end = 0;
    let bases = ranges.iter().map(|range| {
        let bases = range.end.saturating_sub(range.start.max(end));
        end = end.max(range.end);
        bases
    });
    bases.sum()
}

/// Appends to `left` the parts of `range` outside the ascending, disjoint `hinted`.
fn uncovered(hinted: &[Range<u64>], range: &Range<u64>, left: &mut Vec<Range<u64>>) {
    let mut at = range.start;
    let first = hinted.partition_point(|done| done.end <= range.start);
    for done in hinted[first..]
        .iter()
        .take_while(|done| done.start < range.end)
    {
        if done.start > at {
            left.push(at..done.start);
        }
        at = at.max(done.end);
    }
    if at < range.end {
        left.push(at..range.end);
    }
}

/// Merges `range` into the ascending, disjoint `hinted`.
fn merge_range(hinted: &mut Vec<Range<u64>>, range: Range<u64>) {
    let first = hinted.partition_point(|done| done.end < range.start);
    let last = hinted.partition_point(|done| done.start <= range.end);
    let mut merged = range;
    if first < last {
        merged.start = merged.start.min(hinted[first].start);
        merged.end = merged.end.max(hinted[last - 1].end);
    }
    hinted.splice(first..last, [merged]);
}

/// The result of stage 2 for one entry.
#[derive(Clone, Debug, PartialEq)]
pub enum LocateOutcome {
    Located(LocatedEntry),
    Dropped(DropReason),
}

/// Buffers of stage 2, reused across the entries of one thread.
#[derive(Default)]
pub struct LocateWorkspace {
    /// The packed sequence of the entry located last, with its contig table, opened once for the
    /// windows, for stage 3 to take.
    pub packed: Option<PackedSequence>,
    positions: Vec<u32>,
    bins: Vec<u32>,
    screen: bool,
}

impl LocateWorkspace {
    /// Screening uses the entry's aligned coverage and never the batch's seed coverage.
    pub(crate) fn screen() -> Self {
        Self {
            screen: true,
            ..Self::default()
        }
    }
}

/// The query, bound and settings that every entry of one search shares in stage 2.
#[derive(Clone, Copy)]
pub struct LocateRequest<'a> {
    pub query: &'a QueryKmers,
    pub bound: &'a CoverageBound<'a>,
    /// The frequent seeds of stage 1, looked up in every candidate entry.
    pub frequent_seeds: &'a [u32],
    /// Bases added on each side of a candidate bin.
    pub flank: u64,
}

/// Runs stage 2 for one candidate entry with its seed locations from `read_entry_locations`. The
/// coverage bound is computed again from the seed hits with seed locations; the bins of those
/// seed hits, widened by the flank, give the windows.
pub fn locate_entry(
    shard: &Shard,
    request: &LocateRequest<'_>,
    possible: &PossibleEntry,
    locations: &[(u32, SeedLocation)],
    workspace: &mut LocateWorkspace,
    work: &mut LocateWork,
) -> Result<LocateOutcome, SearchError> {
    locate_hits(
        shard,
        request,
        possible,
        Hits::Ready(locations),
        workspace,
        work,
    )
}

pub(super) enum Hits<'a> {
    Ready(&'a [(u32, SeedLocation)]),
    Stream(
        &'a FoundSeeds,
        SearchControl<'a>,
        &'a [(u32, SeedLocation)],
        usize,
    ),
}

pub(super) fn locate_hits(
    shard: &Shard,
    request: &LocateRequest<'_>,
    possible: &PossibleEntry,
    hits: Hits<'_>,
    workspace: &mut LocateWorkspace,
    work: &mut LocateWork,
) -> Result<LocateOutcome, SearchError> {
    let started = Instant::now();
    let outcome = locate(shard, request, possible, hits, workspace, work);
    work.entries += 1;
    work.seconds += started.elapsed().as_secs_f64();
    match &outcome {
        Ok(LocateOutcome::Located(located)) => {
            work.alignment_windows += located
                .alignment_windows
                .iter()
                .map(|contig| contig.ranges.len() as u64)
                .sum::<u64>();
        }
        Ok(LocateOutcome::Dropped(_)) => work.dropped_entries += 1,
        Err(_) => {}
    }
    outcome
}

fn locate(
    shard: &Shard,
    request: &LocateRequest<'_>,
    possible: &PossibleEntry,
    hits: Hits<'_>,
    workspace: &mut LocateWorkspace,
    work: &mut LocateWork,
) -> Result<LocateOutcome, SearchError> {
    workspace.packed = None;
    let LocateWorkspace {
        positions, bins, ..
    } = workspace;
    positions.clear();
    bins.clear();
    let mut later = None;
    let locations = match hits {
        Hits::Ready(locations) => locations,
        Hits::Stream(found, control, extra, limit) => {
            // Coverage needs each matching seed once and windows need only distinct bins.
            let file = shard.seed_file();
            let mut input = slice_seeds(file, request, found, std::slice::from_ref(possible));
            input
                .stored
                .sort_unstable_by_key(|(s, _)| (s.overflow, s.bucket, s.place));
            // Work in ascending bin ranges. A single pair can span more bins than fit.
            let span = (limit / rayon::current_num_threads() / 4).max(1) as u64;
            let scan = move |base: u64,
                             bins: &mut Vec<u32>,
                             positions: &mut Vec<u32>,
                             work: &mut LocateWork|
                  -> Result<Option<u64>, SearchError> {
                let mut next = None;
                let mut seen = FastSet::default();
                let mut keep = |bin: u32| {
                    let value = u64::from(bin);
                    if value >= base + span {
                        next = Some(next.unwrap_or(u64::MAX).min(value));
                    } else if value >= base {
                        seen.insert(bin);
                    }
                };
                for chunk in locate_chunks(file, &input.stored, 1) {
                    control.check()?;
                    let lookups = visit_chunk(
                        file,
                        found,
                        chunk,
                        &input.slots,
                        &input.by_entry,
                        |_, seed, part, range| {
                            if base == 0 {
                                positions.extend_from_slice(request.query.positions(seed));
                                work.seed_locations += range.end - range.start;
                            }
                            for index in range {
                                keep(part.location_at(index));
                            }
                        },
                    )?;
                    if base == 0 {
                        work.lookups += lookups;
                    }
                }
                for (_, location) in extra {
                    keep(location.bin);
                }
                bins.extend(seen);
                Ok(next)
            };
            later = Some((scan(0, bins, positions, work)?, scan));
            extra
        }
    };
    let (coverage_bound, containment_estimate) = if workspace.screen {
        (0, 0.0)
    } else {
        for same in locations.chunk_by(|a, b| a.0 == b.0) {
            positions.extend_from_slice(request.query.positions(same[0].0));
        }
        positions.sort_unstable();
        positions.dedup();
        let bound = request.bound.bound(positions);
        if !request.bound.keeps(bound) {
            return Ok(LocateOutcome::Dropped(DropReason::CoverageBound));
        }
        (
            bound,
            request.query.containment_estimate(positions.len() as u64),
        )
    };
    if later.is_none() {
        bins.extend(locations.iter().map(|(_, location)| location.bin));
    }
    if bins.is_empty() && !matches!(later, Some((Some(_), _))) {
        return Ok(LocateOutcome::Dropped(DropReason::NoSeedHits));
    }
    let bin_bits = u32::from(shard.manifest().parameters.bin_bits);
    let packed = shard.packed(possible.entry)?;
    let mut windows = Vec::new();
    let mut count = 0;
    loop {
        bins.sort_unstable();
        bins.dedup();
        count += bins.len() as u64;
        append_windows(&packed, bins, bin_bits, request.flank, &mut windows)?;
        let Some((next, scan)) = &mut later else {
            break;
        };
        let Some(base) = *next else { break };
        bins.clear();
        *next = scan(base, bins, positions, work)?;
    }
    work.candidate_bins += count;
    workspace.packed = Some(packed);
    Ok(LocateOutcome::Located(LocatedEntry {
        entry: possible.entry,
        coverage_bound,
        containment_estimate,
        alignment_windows: windows,
    }))
}

/// Shard::hint_entries orders headers and base ranges together by file and offset.
/// Refill half the window on request stores to merge across small batches while
/// keeping the other half in flight. No hint goes past the original lookahead.
pub(super) fn prefetch_batch(
    taken: usize,
    entries: usize,
    cost: ReadCost,
    ahead: usize,
) -> Option<Range<usize>> {
    if taken == 0 {
        return Some(0..entries.min(ahead));
    }
    let batch = match cost {
        ReadCost::Local => 32,
        ReadCost::Network | ReadCost::Request => ahead / 2,
    };
    let start = taken + ahead - batch;
    (taken.is_multiple_of(batch) && start < entries).then(|| start..(start + batch).min(entries))
}

/// Bases around each bin, up to the entry's share of the cache. Mixed samples keep un-widened
/// bin ranges so `hint_windows` widens each bin only inside the contigs it actually touches.
pub(super) fn entry_ranges(
    shard: &Shard,
    entry: u32,
    locations: &[(u32, SeedLocation)],
    reach: u64,
) -> Vec<Range<u64>> {
    let bin_bits = u32::from(shard.manifest().parameters.bin_bits);
    let mixed = shard.is_mixed(entry);
    let mut bins: Vec<u32> = locations.iter().map(|(_, location)| location.bin).collect();
    bins.sort_unstable();
    bins.dedup();
    let most = ahead_bytes(shard.cache_ram());
    let (mut ranges, mut bases, mut end) = (Vec::new(), 0u64, 0u64);
    for &bin in &bins {
        let start = u64::from(bin) << bin_bits;
        let stop = start + (1 << bin_bits);
        let range = start.saturating_sub(reach)..stop + reach;
        // Windows of close bins overlap; their bases count once. Four bases take a byte.
        bases += range.end.saturating_sub(range.start.max(end));
        end = end.max(range.end);
        if bases / 4 > most {
            break;
        }
        ranges.push(if mixed { start..stop } else { range });
    }
    ranges
}

/// Bytes of packed bases asked for ahead for one candidate entry at most, through a block cache
/// of `cache_ram` bytes, if any.
pub(crate) fn ahead_bytes(cache_ram: Option<u64>) -> u64 {
    cache_ram.map_or(u64::MAX, |ram| (ram / AHEAD_SHARE).max(MIN_AHEAD))
}

/// Maximum decoded locations across a group and its current slice.
pub(super) const LOCATION_LIMIT: usize = 8_000_000;

/// Prefetches all main and overflow locator buckets referenced by `stored` (which must be sorted
/// by `(overflow, bucket, place)`) in one coalesced batch before parallel chunk reads begin.
/// Buckets that another search of the group hinted are left out.
fn prefetch_locator_buckets(
    seed_file: &SeedFile,
    stored: &[(StoredSeed, u32)],
    hints: Option<&GroupHints>,
) {
    if stored.is_empty() || seed_file.locator_cost() == ReadCost::Local {
        return;
    }
    let split = stored.partition_point(|(seed, _)| !seed.overflow);
    let mut main_buckets: Vec<u32> = stored[..split].iter().map(|(s, _)| s.bucket).collect();
    main_buckets.dedup();
    let mut overflow_buckets: Vec<u32> = stored[split..].iter().map(|(s, _)| s.bucket).collect();
    overflow_buckets.dedup();
    if let Some(hints) = hints {
        hints.keep_new(seed_file, false, &mut main_buckets);
        hints.keep_new(seed_file, true, &mut overflow_buckets);
        if main_buckets.is_empty() && overflow_buckets.is_empty() {
            return;
        }
    }
    seed_file.will_need_locator_buckets(&main_buckets, &overflow_buckets);
}

fn locate_chunks<'a>(
    file: &SeedFile,
    mut stored: &'a [(StoredSeed, u32)],
    threads: usize,
) -> Vec<&'a [(StoredSeed, u32)]> {
    let target = (stored.len() / threads.max(1)).clamp(1024, CHUNK_SEEDS);
    let mut chunks = Vec::new();
    while stored.len() > target {
        let (chunk, rest) = stored.split_at(chunk_end(file, stored, target));
        chunks.push(chunk);
        stored = rest;
    }
    if !stored.is_empty() {
        chunks.push(stored);
    }
    chunks
}

/// Where a chunk of `stored` of at least `target` seeds ends: after the seeds whose buckets start
/// in one page, or at a later end within a quarter more seeds where the next chunk reads no page
/// of it. Without such an end the chunks share the page where one bucket ends and the next starts.
fn chunk_end(file: &SeedFile, stored: &[(StoredSeed, u32)], target: usize) -> usize {
    let after_page = |end: usize| {
        let first = file.locator_page(stored[end - 1].0);
        end + stored[end..].partition_point(|item| file.locator_page(item.0) == first)
    };
    let first = after_page(target);
    let most = target + target / 4;
    let mut end = first;
    while end < stored.len() && end <= most {
        if pages_apart(file, stored[end - 1].0, stored[end].0) {
            return end;
        }
        end = after_page(end + 1);
    }
    if end == stored.len() { end } else { first }
}

/// Whether the bucket of `next`, which follows that of `last`, starts after every page of it: a
/// bucket continues past its first page only when it starts last there, and at most into the
/// page where the bucket after it starts.
fn pages_apart(file: &SeedFile, last: StoredSeed, next: StoredSeed) -> bool {
    let page = file.locator_page(last);
    let bucket = last.bucket.checked_add(1);
    let after = bucket.and_then(|bucket| file.locator_page(StoredSeed { bucket, ..last }));
    next.overflow != last.overflow
        || after.is_none()
        || after == page
        || file.locator_page(next) > after
}

// Move cross-slice hits into the budgeted pass. Removing the expanded copies
// keeps each (candidate, seed) pair in exactly one of the two locator reads.
pub(super) fn share_locators(sketch: &mut SketchOutcome, size: usize, entries: u64) {
    let slots = Slots::new(&sketch.candidates, entries, size);
    let mut shared = Vec::new();
    for &(seed, stored) in sketch.found.entries() {
        if sketch.frequent_seeds.binary_search(&seed).is_ok() {
            continue;
        }
        let Some(members) = sketch.found.color_sets.entries(stored.color_set) else {
            continue;
        };
        let mut slices = members.iter().filter_map(|&entry| slots.get(entry));
        if let Some(first) = slices.next()
            && slices.any(|slice| slice != first)
        {
            shared.push(seed);
        }
    }
    if !shared.is_empty() {
        sketch.candidates.par_iter_mut().for_each(|candidate| {
            candidate
                .seed_hits
                .retain(|seed| shared.binary_search(seed).is_err());
        });
        sketch.frequent_seeds.extend(shared);
        sketch.frequent_seeds.sort_unstable();
    }
}

/// Groups consecutive `slice_size` slices of `candidates` into super-slices whose total
/// `(candidate, frequent_seed)` pairs fit within `max_pairs` (at least one slice per group), so
/// frequent-seed locator buckets are read once across all slices in a group while bounding RAM.
pub(super) fn frequent_slice_groups(
    candidates: &[PossibleEntry],
    slice_size: usize,
    frequent_seeds: &[u32],
    found: &FoundSeeds,
    entry_count: u64,
    max_pairs: usize,
) -> Vec<Range<usize>> {
    let slice_size = slice_size.max(1);
    let num_slices = candidates.len().div_ceil(slice_size);
    if num_slices <= 1 || frequent_seeds.is_empty() {
        return (0..num_slices).map(|s| s..s + 1).collect();
    }
    let entry_slice = Slots::new(candidates, entry_count, slice_size);
    let mut pairs_per_slice = vec![0usize; num_slices];
    for &seed in frequent_seeds {
        let Some(stored) = found.stored(seed) else {
            continue;
        };
        for &entry in found
            .color_sets
            .entries(stored.color_set)
            .unwrap_or_default()
        {
            if let Some(&slice_idx) = entry_slice.get(entry) {
                pairs_per_slice[slice_idx as usize] += 1;
            }
        }
    }
    let mut groups = Vec::new();
    let mut start = 0usize;
    let mut acc = 0usize;
    for (idx, &pairs) in pairs_per_slice.iter().enumerate() {
        if idx > start && acc.saturating_add(pairs) > max_pairs {
            groups.push(start..idx);
            start = idx;
            acc = 0;
        }
        acc = acc.saturating_add(pairs);
    }
    if start < num_slices {
        groups.push(start..num_slices);
    }
    groups
}

enum Slots {
    Dense(Vec<u32>),
    Sparse(FastMap<u32, u32>),
}

impl Slots {
    fn new(candidates: &[PossibleEntry], count: u64, size: usize) -> Self {
        if (candidates.len() as u64).saturating_mul(64) < count {
            let mut slots = FastMap::default();
            slots.reserve(candidates.len());
            for (index, candidate) in candidates.iter().enumerate() {
                if u64::from(candidate.entry) < count {
                    slots.insert(candidate.entry, (index / size) as u32);
                }
            }
            Self::Sparse(slots)
        } else {
            let mut slots = vec![u32::MAX; count as usize];
            for (index, candidate) in candidates.iter().enumerate() {
                if let Some(slot) = slots.get_mut(candidate.entry as usize) {
                    *slot = (index / size) as u32;
                }
            }
            Self::Dense(slots)
        }
    }

    fn get(&self, entry: u32) -> Option<&u32> {
        match self {
            Self::Dense(slots) => slots.get(entry as usize),
            Self::Sparse(slots) => slots.get(&entry),
        }
        .filter(|&&slot| slot != u32::MAX)
    }
}

/// Builds `(entry, slot)` pairs sorted ascending by `entry` for candidates whose entry id fits in
/// `slots`, matching `slots` even if synthetic inputs repeat an entry id.
fn build_candidates_by_entry(candidates: &[PossibleEntry], slots: &Slots) -> Vec<(u32, u32)> {
    let mut by_entry: Vec<(u32, u32)> = candidates
        .iter()
        .enumerate()
        .filter_map(|(slot, possible)| {
            let slot = slot as u32;
            (slots.get(possible.entry) == Some(&slot)).then_some((possible.entry, slot))
        })
        .collect();
    by_entry.sort_unstable_by_key(|&(entry, _)| entry);
    by_entry
}

/// Whether any entry in sorted `entries` is present in `slots` (using binary search when
/// `entries` is much larger than `candidates_by_entry`).
fn color_set_hits_any(entries: &[u32], slots: &Slots, candidates_by_entry: &[(u32, u32)]) -> bool {
    if entries.len() > candidates_by_entry.len().saturating_mul(16) {
        let mut lo = 0usize;
        for &(cand_entry, _) in candidates_by_entry {
            if lo >= entries.len() {
                return false;
            }
            match entries[lo..].binary_search(&cand_entry) {
                Ok(_) => return true,
                Err(rel) => lo += rel,
            }
        }
        false
    } else {
        entries.iter().any(|&e| slots.get(e).is_some())
    }
}

/// Scatters chunk `(slot, seed, location)` triples directly into per-candidate sorted vectors,
/// avoiding a giant intermediate concatenated buffer and global sort.
fn collect_by_candidate(
    chunks: Vec<(u64, CandidateLocations)>,
    candidate_count: usize,
    work: &mut LocateWork,
) -> Vec<EntryLocations> {
    let mut counts = vec![0usize; candidate_count];
    let mut total = 0u64;
    for (lookups, part) in &chunks {
        work.lookups += *lookups;
        total += part.len() as u64;
        for &(slot, _, _) in part {
            if let Some(count) = counts.get_mut(slot as usize) {
                *count += 1;
            }
        }
    }
    work.seed_locations += total;
    let mut by_candidate: Vec<EntryLocations> = counts
        .into_iter()
        .map(|count| {
            if count == 0 {
                EntryLocations::new()
            } else {
                EntryLocations::with_capacity(count)
            }
        })
        .collect();
    if total == 0 {
        return by_candidate;
    }
    for (_, part) in chunks {
        for (slot, seed, location) in part {
            if let Some(dst) = by_candidate.get_mut(slot as usize) {
                dst.push((seed, location));
            }
        }
    }
    if total >= 4096 {
        by_candidate.par_iter_mut().for_each(|locs| {
            if locs.len() > 1 {
                locs.sort_unstable();
            }
        });
    } else {
        for locs in &mut by_candidate {
            if locs.len() > 1 {
                locs.sort_unstable();
            }
        }
    }
    by_candidate
}

/// Reads the seed locations of `frequent_seeds` once for all `candidates` in a super-slice and
/// returns them partitioned into one `Vec<EntryLocations>` per `slice_size` slice.
pub(super) fn frequent_locations(
    seed_file: &SeedFile,
    frequent_seeds: &[u32],
    found: &FoundSeeds,
    candidates: &[PossibleEntry],
    (slice_size, limit): (usize, usize),
    control: SearchControl<'_>,
    work: &mut LocateWork,
) -> Result<Option<Vec<Vec<EntryLocations>>>, SearchError> {
    let slice_size = slice_size.max(1);
    let num_slices = candidates.len().div_ceil(slice_size);
    let empty_slices = || {
        (0..num_slices)
            .map(|s| {
                let len = (candidates.len() - s * slice_size).min(slice_size);
                vec![EntryLocations::new(); len]
            })
            .collect()
    };
    if frequent_seeds.is_empty() || candidates.is_empty() || found.is_empty() {
        return Ok(Some(empty_slices()));
    }
    let started = Instant::now();
    let slots = Slots::new(candidates, seed_file.entry_count(), 1);
    let candidates_by_entry = build_candidates_by_entry(candidates, &slots);
    let filter_frequent = |&seed: &u32| {
        let stored = found.stored(seed)?;
        let entries = found.color_sets.entries(stored.color_set)?;
        color_set_hits_any(entries, &slots, &candidates_by_entry).then_some((stored, seed))
    };
    let mut stored: Vec<(StoredSeed, u32)> = if frequent_seeds.len() >= 256 {
        frequent_seeds
            .par_iter()
            .filter_map(filter_frequent)
            .collect()
    } else {
        frequent_seeds.iter().filter_map(filter_frequent).collect()
    };
    if stored.is_empty() {
        work.seconds += started.elapsed().as_secs_f64();
        return Ok(Some(empty_slices()));
    }
    stored.par_sort_unstable_by_key(|(seed, _)| (seed.overflow, seed.bucket, seed.place));
    prefetch_locator_buckets(seed_file, &stored, None);
    let Some(flat) = read_limited(
        seed_file,
        found,
        &stored,
        (&slots, &candidates_by_entry, candidates.len()),
        control,
        limit,
        work,
    )?
    else {
        return Ok(None);
    };
    let mut by_slice = Vec::with_capacity(num_slices);
    let mut iter = flat.into_iter();
    for _ in 0..num_slices {
        by_slice.push(iter.by_ref().take(slice_size).collect());
    }
    work.seconds += started.elapsed().as_secs_f64();
    Ok(Some(by_slice))
}

/// Merges pre-read frequent-seed locations into each candidate's rare-seed locations, preserving
/// strict ascending `(seed, SeedLocation)` order.
pub(super) fn merge_entry_locations(target: &mut [EntryLocations], extra: &mut [EntryLocations]) {
    let merge_one = |(dst, src): (&mut EntryLocations, &mut EntryLocations)| {
        let mut src = std::mem::take(src);
        if src.is_empty() {
            return;
        }
        if dst.is_empty() {
            *dst = src;
            return;
        }
        if dst.last() <= src.first() {
            dst.append(&mut src);
            return;
        }
        if src.last() <= dst.first() {
            src.append(dst);
            *dst = src;
            return;
        }
        let mut merged = EntryLocations::with_capacity(dst.len() + src.len());
        let (mut i, mut j) = (0usize, 0usize);
        while i < dst.len() && j < src.len() {
            if dst[i] <= src[j] {
                merged.push(dst[i]);
                i += 1;
            } else {
                merged.push(src[j]);
                j += 1;
            }
        }
        merged.extend_from_slice(&dst[i..]);
        merged.extend_from_slice(&src[j..]);
        *dst = merged;
    };
    if target.len() >= 256 {
        target.par_iter_mut().zip(extra).for_each(merge_one);
    } else {
        target.iter_mut().zip(extra).for_each(merge_one);
    }
}

struct SliceSeeds {
    stored: Vec<(StoredSeed, u32)>,
    slots: Slots,
    by_entry: Vec<(u32, u32)>,
}

pub(super) fn hint_slice(
    seed_file: &SeedFile,
    request: &LocateRequest<'_>,
    found: &FoundSeeds,
    candidates: &[PossibleEntry],
    hints: Option<&GroupHints>,
) {
    let mut stored = slice_seeds(seed_file, request, found, candidates).stored;
    stored.sort_unstable_by_key(|(seed, _)| (seed.overflow, seed.bucket));
    prefetch_locator_buckets(seed_file, &stored, hints);
}

fn slice_seeds(
    seed_file: &SeedFile,
    request: &LocateRequest<'_>,
    found: &FoundSeeds,
    candidates: &[PossibleEntry],
) -> SliceSeeds {
    let slots = Slots::new(candidates, seed_file.entry_count(), 1);
    let candidates_by_entry = build_candidates_by_entry(candidates, &slots);
    let max_found_seed = found.entries().last().map_or(0, |&(seed, _)| seed as usize);
    let stored: Vec<(StoredSeed, u32)> = if max_found_seed <= SEED_BITSET_MAX_INDEX {
        let mut seen = vec![0u64; (max_found_seed + 1).div_ceil(64)];
        let mut unique_seeds = Vec::new();
        for possible in candidates {
            for &seed in &possible.seed_hits {
                let idx = seed as usize;
                if idx <= max_found_seed {
                    let word = &mut seen[idx >> 6];
                    let bit = 1u64 << (idx & 63);
                    if *word & bit == 0 {
                        *word |= bit;
                        unique_seeds.push(seed);
                    }
                }
            }
        }
        let mut stored: Vec<(StoredSeed, u32)> =
            if unique_seeds.len().saturating_mul(8) > found.len() {
                found
                    .entries()
                    .iter()
                    .filter_map(|&(seed, stored)| {
                        let idx = seed as usize;
                        ((seen[idx >> 6] >> (idx & 63)) & 1 != 0).then_some((stored, seed))
                    })
                    .collect()
            } else {
                unique_seeds
                    .into_iter()
                    .filter_map(|seed| Some((found.stored(seed)?, seed)))
                    .collect()
            };
        for &seed in request.frequent_seeds {
            let idx = seed as usize;
            if idx > max_found_seed {
                continue;
            }
            let word = &mut seen[idx >> 6];
            let bit = 1u64 << (idx & 63);
            if *word & bit != 0 {
                continue;
            }
            if let Some(s) = found.stored(seed)
                && found
                    .color_sets
                    .entries(s.color_set)
                    .is_some_and(|entries| {
                        color_set_hits_any(entries, &slots, &candidates_by_entry)
                    })
            {
                *word |= bit;
                stored.push((s, seed));
            }
        }
        stored
    } else {
        let active_frequent = request.frequent_seeds.iter().copied().filter(|&seed| {
            found
                .stored(seed)
                .and_then(|s| found.color_sets.entries(s.color_set))
                .is_some_and(|entries| color_set_hits_any(entries, &slots, &candidates_by_entry))
        });
        let mut seeds: Vec<u32> = candidates
            .iter()
            .flat_map(|possible| possible.seed_hits.iter().copied())
            .chain(active_frequent)
            .collect();
        seeds.par_sort_unstable();
        seeds.dedup();
        seeds
            .into_iter()
            .filter_map(|seed| Some((found.stored(seed)?, seed)))
            .collect()
    };
    SliceSeeds {
        stored,
        slots,
        by_entry: candidates_by_entry,
    }
}

/// Reads the seed locations of the seed hits of all candidate entries, and of the frequent seeds
/// in every candidate entry, at once: each locator bucket is read once. Returns them by candidate.
pub fn read_entry_locations(
    seed_file: &SeedFile,
    request: &LocateRequest<'_>,
    found: &FoundSeeds,
    candidates: &[PossibleEntry],
    control: SearchControl<'_>,
    work: &mut LocateWork,
) -> Result<Vec<EntryLocations>, SearchError> {
    read_slice(
        seed_file,
        request,
        found,
        candidates,
        control,
        (usize::MAX, None),
        work,
    )?
    .ok_or(SearchError::InvalidConfig("too many seed locations"))
}

/// Leave a quarter of the scatter budget for seeds that occur in multiple bins.
/// Always try the first candidate, even if its estimate exceeds the budget.
pub(super) fn batch_size(candidates: &[PossibleEntry], limit: usize) -> usize {
    let mut room = limit / 2 - limit / 8;
    for (index, candidate) in candidates.iter().enumerate() {
        let Some(left) = room.checked_sub(candidate.seed_hits.len().max(1)) else {
            return index.max(1);
        };
        room = left;
    }
    candidates.len()
}

/// As `read_entry_locations`, with at most `limit` locations, and hints that leave out the
/// buckets another search of the group hinted.
pub(super) fn read_slice(
    seed_file: &SeedFile,
    request: &LocateRequest<'_>,
    found: &FoundSeeds,
    candidates: &[PossibleEntry],
    control: SearchControl<'_>,
    (limit, hints): (usize, Option<&GroupHints>),
    work: &mut LocateWork,
) -> Result<Option<Vec<EntryLocations>>, SearchError> {
    if candidates.is_empty() || found.is_empty() {
        return Ok(Some(vec![EntryLocations::new(); candidates.len()]));
    }
    let started = Instant::now();
    let SliceSeeds {
        mut stored,
        slots,
        by_entry: candidates_by_entry,
    } = slice_seeds(seed_file, request, found, candidates);
    stored.par_sort_unstable_by_key(|(seed, _)| (seed.overflow, seed.bucket, seed.place));
    prefetch_locator_buckets(seed_file, &stored, hints);
    let result = read_limited(
        seed_file,
        found,
        &stored,
        (&slots, &candidates_by_entry, candidates.len()),
        control,
        limit,
        work,
    )?;
    work.seconds += started.elapsed().as_secs_f64();
    Ok(result)
}

fn read_limited(
    file: &SeedFile,
    found: &FoundSeeds,
    stored: &[(StoredSeed, u32)],
    (slots, entries, count): (&Slots, &[(u32, u32)], usize),
    control: SearchControl<'_>,
    limit: usize,
    work: &mut LocateWork,
) -> Result<Option<Vec<EntryLocations>>, SearchError> {
    // Scattering and merging can briefly keep both the original and its copy.
    let left = AtomicUsize::new(limit / 2);
    let chunks = locate_chunks(file, stored, rayon::current_num_threads())
        .into_par_iter()
        .map(|chunk| {
            control.check()?;
            let mut read = Vec::new();
            let mut full = false;
            let lookups = visit_chunk(
                file,
                found,
                chunk,
                slots,
                entries,
                |slot, seed, part, range| {
                    let count = (range.end - range.start) as usize;
                    if full
                        || limit != usize::MAX
                            && left
                                .try_update(Ordering::Relaxed, Ordering::Relaxed, |room| {
                                    room.checked_sub(count)
                                })
                                .is_err()
                    {
                        full = true;
                        return;
                    }
                    read.extend(range.map(|index| {
                        (
                            slot,
                            seed,
                            SeedLocation::from_value(part.location_at(index)),
                        )
                    }));
                },
            )?;
            Ok((!full).then_some((lookups, read)))
        })
        .collect::<Result<Vec<_>, SearchError>>()?;
    let Some(chunks) = chunks.into_iter().collect::<Option<Vec<_>>>() else {
        return Ok(None);
    };
    Ok(Some(collect_by_candidate(chunks, count, work)))
}

fn visit_chunk(
    seed_file: &SeedFile,
    found: &FoundSeeds,
    chunk: &[(StoredSeed, u32)],
    slots: &Slots,
    candidates_by_entry: &[(u32, u32)],
    mut collect: impl FnMut(u32, u32, &crate::index::LocatorBucket<'_>, Range<u64>),
) -> Result<u64, SearchError> {
    let split = chunk.partition_point(|(seed, _)| !seed.overflow);
    let mut ranks_buf = Vec::new();
    let mut lookups = 0u64;
    for (overflow, part_chunk) in [(false, &chunk[..split]), (true, &chunk[split..])] {
        if part_chunk.is_empty() {
            continue;
        }
        let mut buckets: Vec<u32> = part_chunk.iter().map(|(seed, _)| seed.bucket).collect();
        buckets.dedup();
        let mut places: Vec<(u32, u32)> = part_chunk
            .iter()
            .map(|(seed, _)| (seed.bucket, seed.place))
            .collect();
        places.dedup();
        let mut next = 0;
        let mut visit = |bucket: u32, part: crate::index::LocatorBucket<'_>| {
            while let Some(&(stored, seed)) =
                part_chunk.get(next).filter(|(s, _)| s.bucket == bucket)
            {
                next += 1;
                let entries = found
                    .color_sets
                    .entries(stored.color_set)
                    .unwrap_or_default();
                let slot_of = |entry: u32| slots.get(entry);
                let mut take = |rank: u32, range| {
                    let slot = *slot_of(entries[rank as usize]).unwrap_or(&u32::MAX);
                    lookups += 1;
                    collect(slot, seed, &part, range);
                };
                if entries.len() > candidates_by_entry.len().saturating_mul(16) {
                    ranks_buf.clear();
                    let mut lo = 0usize;
                    for &(cand_entry, _) in candidates_by_entry {
                        if lo >= entries.len() {
                            break;
                        }
                        match entries[lo..].binary_search(&cand_entry) {
                            Ok(rel) => {
                                let rank = lo + rel;
                                ranks_buf.push(rank as u32);
                                lo = rank + 1;
                            }
                            Err(rel) => lo += rel,
                        }
                    }
                    if ranks_buf.is_empty() {
                        continue;
                    }
                    part.location_ranges(stored.place, ranks_buf.iter().copied(), &mut take)?;
                } else {
                    let mut ranks = (entries.iter().enumerate())
                        .filter(|&(_, &entry)| slot_of(entry).is_some())
                        .map(|(rank, _)| rank as u32)
                        .peekable();
                    if ranks.peek().is_none() {
                        continue;
                    }
                    part.location_ranges(stored.place, ranks, take)?;
                }
            }
            Ok(())
        };
        if overflow {
            seed_file.read_overflow_places(&buckets, &places, &mut visit)?;
        } else {
            seed_file.read_locator_places(&buckets, &places, &mut visit)?;
        }
    }
    Ok(lookups)
}

/// The alignment windows of an entry: each candidate bin widened by `flank` on both sides, cut
/// at the ends of the contigs it touches, and merged per contig. `bins` must be ascending.
fn append_windows(
    packed: &PackedSequence,
    bins: &[u32],
    bin_bits: u32,
    flank: u64,
    windows: &mut Vec<ContigWindows>,
) -> Result<(), SearchError> {
    if bins.is_empty() {
        return Ok(());
    }
    // Merge consecutive bins into disjoint strictly ascending coordinate runs.
    let bin_width = 1u64 << bin_bits;
    let mut runs: Vec<Range<u64>> = Vec::with_capacity(bins.len().min(64));
    for &bin in bins {
        let start = u64::from(bin) << bin_bits;
        let end = start + bin_width;
        match runs.last_mut() {
            Some(last) if start <= last.end => last.end = last.end.max(end),
            _ => runs.push(start..end),
        }
    }
    // Group nearby runs within ~1 checkpoint block and sweep each group in one cursor pass.
    let gap_limit = (packed.bases() / (packed.contig_count() as u64).max(1))
        .saturating_mul(256)
        .max(65_536);
    let mut g0 = 0usize;
    while g0 < runs.len() {
        let mut g1 = g0 + 1;
        while g1 < runs.len() && runs[g1].start.saturating_sub(runs[g1 - 1].end) <= gap_limit {
            g1 += 1;
        }
        let group = &runs[g0..g1];
        let mut cursor = 0usize;
        packed.contigs_overlapping(
            group[0].start..group[group.len() - 1].end,
            |contig, range| {
                while cursor < group.len() && group[cursor].end <= range.start {
                    cursor += 1;
                }
                let mut idx = cursor;
                while idx < group.len() && group[idx].start < range.end {
                    let run = &group[idx];
                    let window = run.start.saturating_sub(flank).max(range.start)
                        ..run.end.saturating_add(flank).min(range.end);
                    if !window.is_empty() {
                        let local = window.start - range.start..window.end - range.start;
                        push_window(windows, contig, local);
                    }
                    idx += 1;
                }
            },
        )?;
        g0 = g1;
    }
    Ok(())
}

/// Appends a window, merging it with the last window of the same contig when they touch.
/// Windows arrive by ascending contig, and by ascending start within a contig.
fn push_window(windows: &mut Vec<ContigWindows>, contig: u32, window: Range<u64>) {
    match windows.last_mut() {
        Some(last) if last.contig == contig => match last.ranges.last_mut() {
            Some(previous) if window.start <= previous.end => {
                previous.end = previous.end.max(window.end);
            }
            _ => last.ranges.push(window),
        },
        _ => windows.push(ContigWindows {
            contig,
            ranges: vec![window],
        }),
    }
}

#[cfg(test)]
mod unit_tests {
    use super::*;
    use crate::test_support::rng;
    use rand::RngExt;

    #[test]
    fn sparse_slots_agree() {
        let candidates = [7, 3, 7, u32::MAX].map(|entry| PossibleEntry {
            entry,
            coverage_bound: 0,
            containment_estimate: 0.0,
            seed_hits: Vec::new(),
        });
        for size in [1, 2, 4] {
            let dense = Slots::new(&candidates, 256, size);
            let sparse = Slots::new(&candidates, 257, size);
            for entry in (0..258).chain([u32::MAX]) {
                assert_eq!(dense.get(entry), sparse.get(entry));
            }
            assert_eq!(sparse.get(7), Some(&((2 / size) as u32)));
        }
    }

    #[test]
    fn merge_entry_locations_matches_sort() {
        let mut random = rng(0x10ca_7e02);
        let make = |r: &mut rand::rngs::StdRng, count: usize| -> Vec<EntryLocations> {
            (0..count)
                .map(|_| {
                    let len = r.random_range(0..24);
                    let mut v: EntryLocations = (0..len)
                        .map(|_| {
                            (
                                r.random_range(0..100u32),
                                SeedLocation {
                                    bin: r.random_range(0..500u32),
                                },
                            )
                        })
                        .collect();
                    v.sort_unstable();
                    v
                })
                .collect()
        };
        for count in [1usize, 16, 300] {
            let mut a = make(&mut random, count);
            let mut b = make(&mut random, count);
            let mut expected = a.clone();
            for (dst, mut src) in expected.iter_mut().zip(b.clone()) {
                dst.append(&mut src);
                dst.sort_unstable();
            }
            merge_entry_locations(&mut a, &mut b);
            assert_eq!(a, expected);
        }
    }

    use std::sync::Arc;

    /// The seeds file of a shard on a store read by request: logs the bytes read and hinted.
    struct Counted {
        bytes: Vec<u8>,
        reads: Mutex<Vec<Range<u64>>>,
        hints: Mutex<Vec<Range<u64>>>,
    }

    impl crate::storage::ReadAt for Counted {
        fn read_exact_at(&self, offset: u64, buffer: &mut [u8]) -> std::io::Result<()> {
            lock(&self.reads).push(offset..offset + buffer.len() as u64);
            self.bytes.read_exact_at(offset, buffer)
        }

        fn size(&self) -> u64 {
            self.bytes.len() as u64
        }

        fn read_cost(&self) -> ReadCost {
            ReadCost::Request
        }

        fn will_need(&self, offset: u64, length: u64) {
            lock(&self.hints).push(offset..offset + length);
        }
    }

    /// Bytes of the ranges of `log` inside `part`, which it forgets.
    fn bytes_in(log: &Mutex<Vec<Range<u64>>>, part: &Range<u64>) -> u64 {
        let ranges = std::mem::take(&mut *lock(log)).into_iter();
        let inside = ranges.map(|range| {
            range
                .end
                .min(part.end)
                .saturating_sub(range.start.max(part.start))
        });
        inside.sum()
    }

    /// A shard of three entries of 120 kb with `bucket_bits` and locator pages of `page_bits`,
    /// its seeds file on a counting store read by request, and three queries that overlap in
    /// entry 0 and one of all three entries.
    fn counted_shard(
        root: &std::path::Path,
        bucket_bits: Option<u8>,
        page_bits: u8,
    ) -> (Shard, SeedFile, Arc<Counted>, Vec<Vec<u8>>) {
        use crate::index::build_shard;
        use crate::test_support::{build_options, random_bases, write_entries};
        let mut random = rng(0xc4a7);
        let entries: Vec<Vec<Vec<u8>>> = (0..3)
            .map(|_| vec![random_bases(&mut random, 120_000)])
            .collect();
        let output = root.join("pages.jam");
        let mut options = build_options(root, 2);
        options.parameters.locator_page_bits = page_bits;
        options.bucket_bits = bucket_bits;
        build_shard(&write_entries(root, &entries), &output, &options).unwrap();
        let shard = Shard::open(&output).unwrap();
        let counted = Arc::new(Counted {
            bytes: std::fs::read(&output).unwrap(),
            reads: Mutex::default(),
            hints: Mutex::default(),
        });
        let file = SeedFile::open(counted.clone()).unwrap();
        let bases = &entries[0][0];
        let parts = [0..60_000, 30_000..90_000, 60_000..120_000];
        let mut queries: Vec<Vec<u8>> = parts.map(|at| bases[at].to_vec()).to_vec();
        queries.push(entries.concat().concat());
        (shard, file, counted, queries)
    }

    /// Stages 1 and 2 of `query` in `file` on four threads: the locations of the candidates and
    /// the chunks of their read.
    fn located(
        file: &SeedFile,
        query: &[u8],
        hints: Option<&GroupHints>,
    ) -> (Vec<EntryLocations>, Vec<Vec<(StoredSeed, u32)>>) {
        use super::super::sketch_stage::{SketchLimits, sketch_stage};
        use crate::loss::MaxMiss;
        use crate::seeds::Seeder;
        use crate::test_support::{miss_model, no_stop, parameters};
        let seeder = Seeder::new(parameters().scheme).unwrap();
        let kmers = QueryKmers::new(&seeder, query, false);
        let length = query.len() as u64;
        let bound = CoverageBound::new(miss_model(), MaxMiss::default(), 0.95, length, false, 1);
        let limits = SketchLimits {
            frequent_seed_entries: u64::MAX,
            max_seed_hits: u64::MAX,
        };
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap();
        pool.install(|| {
            let sketch = sketch_stage(file, &kmers, &bound, limits, no_stop()).unwrap();
            let request = LocateRequest {
                query: &kmers,
                bound: &bound,
                frequent_seeds: &sketch.frequent_seeds,
                flank: 1_000,
            };
            let (found, candidates) = (&sketch.found, &sketch.candidates);
            let mut stored = slice_seeds(file, &request, found, candidates).stored;
            stored.sort_unstable_by_key(|(seed, _)| (seed.overflow, seed.bucket, seed.place));
            let chunks = locate_chunks(file, &stored, 4);
            let chunks = chunks.into_iter().map(<[_]>::to_vec).collect();
            let mut work = LocateWork::default();
            let read = (usize::MAX, hints);
            let locations = read_slice(
                file,
                &request,
                found,
                candidates,
                no_stop(),
                read,
                &mut work,
            );
            (locations.unwrap().unwrap(), chunks)
        })
    }

    /// The chunks at an end whose pages are apart read no byte twice, at least four such ends
    /// arise among the ends of these queries, and the reads give the locations of the local file.
    #[test]
    fn apart_chunks_disjoint() {
        let directory = tempfile::tempdir().unwrap();
        let (shard, file, counted, queries) = counted_shard(directory.path(), Some(14), 10);
        let (mut apart, mut boundaries) = (0, 0);
        for query in &queries {
            let (locations, chunks) = located(&file, query, None);
            let (local, _) = located(shard.seed_file(), query, None);
            assert_eq!(locations, local);
            lock(&counted.reads).clear();
            let mut reads = Vec::new();
            for chunk in &chunks {
                let split = chunk.partition_point(|(seed, _)| !seed.overflow);
                for (overflow, part) in [(false, &chunk[..split]), (true, &chunk[split..])] {
                    let mut buckets: Vec<u32> = part.iter().map(|(seed, _)| seed.bucket).collect();
                    buckets.dedup();
                    match overflow {
                        false => file.read_locator_buckets(&buckets, |_, _| Ok(())),
                        true => file.read_overflow_locator_buckets(&buckets, |_, _| Ok(())),
                    }
                    .unwrap();
                }
                reads.push(std::mem::take(&mut *lock(&counted.reads)));
            }
            for (at, pair) in chunks.windows(2).enumerate() {
                boundaries += 1;
                let (last, next) = (pair[0][pair[0].len() - 1].0, pair[1][0].0);
                if !pages_apart(&file, last, next) {
                    continue;
                }
                apart += 1;
                for (left, right) in reads[at]
                    .iter()
                    .flat_map(|l| reads[at + 1].iter().map(move |r| (l, r)))
                {
                    assert!(
                        left.end <= right.start || right.end <= left.start,
                        "{left:?} {right:?}"
                    );
                }
            }
        }
        assert!(apart >= 4 && boundaries >= 8, "{apart} of {boundaries}");
    }

    /// Queries of one group hint each locator bucket once and read the same locations as alone.
    /// The hinted bytes never grow, and shrink where later queries need no new bucket; with
    /// sparse buckets the joined hints still span the buckets that are left out.
    #[test]
    fn group_hints_fewer() {
        for (bucket_bits, page_bits) in [(None, 8), (Some(14), 10)] {
            let directory = tempfile::tempdir().unwrap();
            let (_, file, counted, queries) =
                counted_shard(directory.path(), bucket_bits, page_bits);
            let part = file.locator_part().unwrap();
            let mut hinted = [0u64; 2];
            let hints = GroupHints::default();
            for (round, group) in [None, Some(&hints)].into_iter().enumerate() {
                for query in &queries[..3] {
                    let alone = located(&file, query, None).0;
                    // Only the hints of the searches in the group count.
                    lock(&counted.hints).clear();
                    let together = located(&file, query, group).0;
                    assert_eq!(together, alone);
                    hinted[round] += bytes_in(&counted.hints, &part);
                }
            }
            let counts = hints.counts();
            assert!(counts.passed_buckets < counts.offered_buckets, "{counts:?}");
            assert!(hinted[1] <= hinted[0], "{hinted:?}");
            assert_eq!(hinted[1] < hinted[0], bucket_bits.is_none(), "{hinted:?}");
            hints.clear();
            assert!(!hints.holds_any());
            assert_eq!(hints.counts(), counts);
        }
    }

    #[test]
    fn hinted_ranges_trimmed() {
        let directory = tempfile::tempdir().unwrap();
        let entries = [vec![crate::test_support::random_bases(&mut rng(5), 3_000)]];
        let shard = crate::test_support::test_shard(directory.path(), &entries);
        let hints = GroupHints::default();
        let unhinted = |entry, ranges: &[(u64, u64)]| {
            let ranges = ranges.iter().map(|&(start, end)| start..end).collect();
            let left = hints.unhinted(&shard, entry, ranges)?;
            Some(
                left.iter()
                    .map(|range| (range.start, range.end))
                    .collect::<Vec<_>>(),
            )
        };
        assert_eq!(
            unhinted(3, &[(100, 200), (150, 300)]),
            Some(vec![(100, 200), (200, 300)])
        );
        assert_eq!(unhinted(3, &[(120, 180), (300, 300)]), None);
        assert_eq!(
            unhinted(3, &[(50, 120), (290, 400)]),
            Some(vec![(50, 100), (300, 400)])
        );
        // A new entry passes for the hint of its contig table, even without bases.
        assert_eq!(unhinted(4, &[]), Some(Vec::new()));
        assert_eq!(unhinted(4, &[]), None);
        let file = shard.seed_file();
        let mut buckets = vec![1, 2, 5];
        hints.keep_new(file, false, &mut buckets);
        assert_eq!(buckets, [1, 2, 5]);
        let mut buckets = vec![2, 5, 7];
        hints.keep_new(file, false, &mut buckets);
        assert_eq!(buckets, [7]);
        let mut overflow = vec![2];
        hints.keep_new(file, true, &mut overflow);
        assert_eq!(overflow, [2]);
        let expected = HintCounts {
            offered_buckets: 7,
            passed_buckets: 5,
            offered_bases: 440,
            passed_bases: 350,
        };
        assert_eq!(hints.counts(), expected);
        // Past the budget hints pass on and are not kept: room for three buckets keeps no
        // fourth bucket and no entry.
        let small = GroupHints::within(table_bytes::<BucketKey>(3) as u64);
        let mut first = vec![1, 2, 3, 4];
        small.keep_new(file, false, &mut first);
        assert_eq!(first, [1, 2, 3, 4]);
        for _ in 0..2 {
            let mut later = vec![3, 4];
            small.keep_new(file, false, &mut later);
            assert_eq!(later, [4]);
            let whole: Vec<_> = std::iter::once(0..10).collect();
            assert_eq!(small.unhinted(&shard, 9, whole.clone()), Some(whole));
        }
        hints.clear();
        assert!(!hints.holds_any());
        assert_eq!(unhinted(3, &[(100, 200)]), Some(vec![(100, 200)]));
    }

    /// Bases from the start of a part of the test below.
    const PART: u64 = 4 * 4096;

    /// Which of the `PART` bases from `at` the `ranges` cover.
    fn covered(ranges: &[Range<u64>], at: u64) -> Vec<bool> {
        let mut bases = vec![false; PART as usize];
        for range in ranges {
            for base in range.start.max(at)..range.end.min(at + PART) {
                bases[(base - at) as usize] = true;
            }
        }
        bases
    }

    /// Bytes that the tables and range lists of `ledger` allocate, from their capacities:
    /// hashbrown keeps 8 buckets for 7 items, one more bucket than items below 8, and a control
    /// byte for each bucket with 16 more.
    fn allocated(ledger: &HintLedger) -> usize {
        fn table<T>(capacity: usize) -> usize {
            let buckets = match capacity {
                0 => return 0,
                1..8 => capacity + 1,
                _ => capacity / 7 * 8,
            };
            (buckets * size_of::<T>()).next_multiple_of(16) + buckets + 16
        }
        let lists: usize = (ledger.ranges.values())
            .map(|list| list.capacity() * RANGE_BYTES)
            .sum();
        assert_eq!(ledger.listed, lists);
        table::<BucketKey>(ledger.buckets.capacity())
            + table::<RangeItem>(ledger.ranges.capacity())
            + lists
    }

    /// 160 entries hint 4,096 ranges apart, then one across them, in a new part each round: the
    /// hints stay within their budget, and each call passes on exactly the bases not kept before,
    /// or all its ranges as they are. Buckets past the budget pass on too.
    #[test]
    fn hint_bytes_bounded() {
        let directory = tempfile::tempdir().unwrap();
        let entries = [vec![crate::test_support::random_bases(&mut rng(5), 3_000)]];
        let shard = crate::test_support::test_shard(directory.path(), &entries);
        let place = std::ptr::from_ref(&shard) as usize;
        let hints = GroupHints::default();
        let budget = HINT_BYTES as usize;
        let (mut kept, mut passed) = (0, 0);
        for round in 0..3 {
            let at = 2 * round * PART;
            let apart: Vec<_> = (0..4096).map(|i| at + 4 * i..at + 4 * i + 2).collect();
            for ranges in [apart, std::iter::once(at..at + PART).collect()] {
                for entry in 0..160 {
                    let before = lock(&hints.ledger).ranges.get(&(place, entry)).cloned();
                    let left = hints.unhinted(&shard, entry, ranges.clone());
                    let ledger = lock(&hints.ledger);
                    let bytes = allocated(&ledger);
                    assert!(
                        bytes <= ledger.bytes() && ledger.bytes() <= budget,
                        "{bytes}"
                    );
                    let after = ledger.ranges.get(&(place, entry));
                    if left.as_ref() == Some(&ranges) && after == before.as_ref() {
                        passed += 1;
                        continue;
                    }
                    kept += 1;
                    let known = covered(before.as_deref().unwrap_or_default(), at);
                    let offered = covered(&ranges, at);
                    let left = left.unwrap_or_default();
                    let new = covered(&left, at);
                    let width: u64 = left.iter().map(|range| range.end - range.start).sum();
                    assert_eq!(width, new.iter().filter(|&&base| base).count() as u64);
                    let now = covered(after.unwrap(), at);
                    for base in 0..PART as usize {
                        assert_eq!(new[base], offered[base] && !known[base], "{entry} {base}");
                        assert!(now[base] || !offered[base], "{entry} {base}");
                    }
                }
            }
        }
        assert!(passed > 0 && kept > 4 * passed, "{kept} {passed}");
        assert_eq!(lock(&hints.ledger).ranges.len(), 160);
        let buckets = GroupHints::default();
        let mut many: Vec<u32> = (0..600_000).collect();
        buckets.keep_new(shard.seed_file(), false, &mut many);
        assert_eq!(many.len(), 600_000);
        let ledger = lock(&buckets.ledger);
        assert!((1..600_000).contains(&ledger.buckets.len()));
        assert!(allocated(&ledger) <= ledger.bytes() && ledger.bytes() <= budget);
    }

    #[test]
    fn sweep_runs_parity() {
        let dir = tempfile::tempdir().unwrap();
        let mut random = rng(0x5bee_10ca);
        // Entry 0: 1,100 short contigs (spans multiple checkpoint blocks); Entry 1: one huge contig.
        let short_contigs: Vec<Vec<u8>> = (0..1_100)
            .map(|i| crate::test_support::random_bases(&mut random, 120 + (i * 37) % 900))
            .collect();
        let huge = vec![crate::test_support::random_bases(&mut random, 260_000)];
        let shard = crate::test_support::test_shard(dir.path(), &[short_contigs, huge]);
        let naive = |packed: &PackedSequence, bins: &[u32], bits: u32, flank: u64| {
            let mut out = Vec::new();
            for &bin in bins {
                let start = u64::from(bin) << bits;
                let end = start + (1u64 << bits);
                packed
                    .contigs_overlapping(start..end, |contig, range| {
                        let w = start.saturating_sub(flank).max(range.start)
                            ..end.saturating_add(flank).min(range.end);
                        if !w.is_empty() {
                            push_window(
                                &mut out,
                                contig,
                                w.start - range.start..w.end - range.start,
                            );
                        }
                    })
                    .unwrap();
            }
            out
        };
        for entry in [0u32, 1] {
            let packed = shard.packed(entry).unwrap();
            let bits = 10u32;
            let max_bin = (packed.bases() >> bits) as u32;
            let patterns = [
                Vec::new(),
                vec![0, max_bin],
                (0..=max_bin).step_by(7).collect(),
                (0..=max_bin).filter(|b| b % 5 < 3).collect(),
                (0..=max_bin).collect(),
            ];
            for bins in &patterns {
                for flank in [0u64, 512, 8_192] {
                    let mut got = Vec::new();
                    append_windows(&packed, bins, bits, flank, &mut got).unwrap();
                    let exp = naive(&packed, bins, bits, flank);
                    assert_eq!(got, exp, "entry={entry} bins={} flank={flank}", bins.len());
                }
            }
        }
    }
}
