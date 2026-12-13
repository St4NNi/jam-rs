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
use crate::storage::ReadCost;
use crate::{FastMap, FastSet};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::ops::Range;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Instant;

/// Seeds whose seed locations one parallel step reads.
const CHUNK_SEEDS: usize = 4096;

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

/// Bases around each bin, up to the entry's share of the cache.
pub(super) fn entry_ranges(
    shard: &Shard,
    locations: &[(u32, SeedLocation)],
    reach: u64,
) -> Vec<Range<u64>> {
    let bin_bits = u32::from(shard.manifest().parameters.bin_bits);
    let mut bins: Vec<u32> = locations.iter().map(|(_, location)| location.bin).collect();
    bins.sort_unstable();
    bins.dedup();
    let most = ahead_bytes(shard.cache_ram());
    let (mut ranges, mut bases, mut end) = (Vec::new(), 0u64, 0u64);
    for &bin in &bins {
        let start = u64::from(bin) << bin_bits;
        let range = start.saturating_sub(reach)..start + (1 << bin_bits) + reach;
        // Windows of close bins overlap; their bases count once. Four bases take a byte.
        bases += range.end.saturating_sub(range.start.max(end));
        end = end.max(range.end);
        if bases / 4 > most {
            break;
        }
        ranges.push(range);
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
fn prefetch_locator_buckets(seed_file: &SeedFile, stored: &[(StoredSeed, u32)]) {
    if stored.is_empty() || seed_file.locator_cost() == ReadCost::Local {
        return;
    }
    let split = stored.partition_point(|(seed, _)| !seed.overflow);
    let mut main_buckets: Vec<u32> = stored[..split].iter().map(|(s, _)| s.bucket).collect();
    main_buckets.dedup();
    let mut overflow_buckets: Vec<u32> = stored[split..].iter().map(|(s, _)| s.bucket).collect();
    overflow_buckets.dedup();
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
        let page = file.locator_page(stored[target - 1].0);
        let extra = stored[target..].partition_point(|item| file.locator_page(item.0) == page);
        let (chunk, rest) = stored.split_at(target + extra);
        chunks.push(chunk);
        stored = rest;
    }
    if !stored.is_empty() {
        chunks.push(stored);
    }
    chunks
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
    prefetch_locator_buckets(seed_file, &stored);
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
) {
    let mut stored = slice_seeds(seed_file, request, found, candidates).stored;
    stored.sort_unstable_by_key(|(seed, _)| (seed.overflow, seed.bucket));
    prefetch_locator_buckets(seed_file, &stored);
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
        usize::MAX,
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

pub(super) fn read_slice(
    seed_file: &SeedFile,
    request: &LocateRequest<'_>,
    found: &FoundSeeds,
    candidates: &[PossibleEntry],
    control: SearchControl<'_>,
    limit: usize,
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
    prefetch_locator_buckets(seed_file, &stored);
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
            seed_file.read_overflow_locator_buckets_prehinted(&buckets, &mut visit)?;
        } else {
            seed_file.read_locator_buckets_prehinted(&buckets, &mut visit)?;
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
    for &bin in bins {
        let start = u64::from(bin) << bin_bits;
        let end = start + (1u64 << bin_bits);
        packed.contigs_overlapping(start..end, |contig, range| {
            let window = start.saturating_sub(flank).max(range.start)..(end + flank).min(range.end);
            if !window.is_empty() {
                let local = window.start - range.start..window.end - range.start;
                push_window(windows, contig, local);
            }
        })?;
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
}
