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
use super::sketch_stage::{FoundSeeds, PossibleEntry};
use crate::FastSet;
use crate::index::{PackedSequence, SeedFile, SeedLocation, Shard, StoredSeed};
use crate::seeds::Seeder;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::ops::Range;
use std::time::Instant;

/// Seeds whose seed locations one parallel step reads.
const CHUNK_SEEDS: usize = 4096;

/// The most query starts with a located seed hit at which an entry counts as weak, so its seed
/// hits are checked on its sequence before it is aligned: the seed hits that a plan expects of a
/// qualifying copy.
const WEAK_HIT_STARTS: usize = 8;
/// Base step per overlapping streaming chunk during weak-bin verification, allowing early exit on
/// the first matching chunk without hashing the rest of a 16 KiB bin.
const VERIFY_CHUNK_BASES: usize = 4096;
/// Maximum number of target hashes per bin checked in a stack array before falling back to a hash
/// set.
const VERIFY_INLINE_MAX: usize = 16;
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
    /// Weak entries dropped as none of their seed hits is on their sequence: chance matches of
    /// seed keys.
    #[serde(default)]
    pub unverified_entries: u64,
    /// Bins read from the sequences to check the seed hits of weak entries.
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
    /// seed check and the windows, for stage 3 to take.
    pub packed: Option<PackedSequence>,
    positions: Vec<u32>,
    bins: Vec<u32>,
    bases: Vec<u8>,
    verify_pairs: Vec<(u32, u64)>,
    /// Bins read to check seed hits, for the work of the entry.
    verified_bins: u64,
    /// Whether the entry was dropped as none of its seed hits checked out.
    unverified: bool,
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
    /// The seeder of the shard, to check the seed hits of weak entries on their sequence; `None`
    /// checks none.
    pub verify: Option<&'a Seeder>,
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
    let started = Instant::now();
    let outcome = locate(shard, request, possible, locations, workspace);
    work.entries += 1;
    work.seconds += started.elapsed().as_secs_f64();
    match &outcome {
        Ok(LocateOutcome::Located(located)) => {
            work.candidate_bins += workspace.bins.len() as u64;
            work.alignment_windows += located
                .alignment_windows
                .iter()
                .map(|contig| contig.ranges.len() as u64)
                .sum::<u64>();
        }
        Ok(LocateOutcome::Dropped(_)) => work.dropped_entries += 1,
        Err(_) => {}
    }
    work.verified_bins += workspace.verified_bins;
    work.unverified_entries += u64::from(workspace.unverified);
    outcome
}

fn locate(
    shard: &Shard,
    request: &LocateRequest<'_>,
    possible: &PossibleEntry,
    locations: &[(u32, SeedLocation)],
    workspace: &mut LocateWorkspace,
) -> Result<LocateOutcome, SearchError> {
    workspace.verified_bins = 0;
    workspace.unverified = false;
    workspace.packed = None;
    let LocateWorkspace {
        positions, bins, ..
    } = workspace;
    positions.clear();
    for same in locations.chunk_by(|a, b| a.0 == b.0) {
        positions.extend_from_slice(request.query.positions(same[0].0));
    }
    positions.sort_unstable();
    positions.dedup();
    let coverage_bound = request.bound.bound(positions);
    if !request.bound.keeps(coverage_bound) {
        return Ok(LocateOutcome::Dropped(DropReason::CoverageBound));
    }
    if locations.is_empty() {
        return Ok(LocateOutcome::Dropped(DropReason::NoSeedHits));
    }
    bins.clear();
    bins.extend(locations.iter().map(|(_, location)| location.bin));
    bins.sort_unstable();
    bins.dedup();
    let bin_bits = u32::from(shard.manifest().parameters.bin_bits);
    let hit_starts = positions.len() as u64;
    if let Some(seeder) = request
        .verify
        .filter(|_| hit_starts as usize <= WEAK_HIT_STARTS)
    {
        let checked = Check {
            shard,
            entry: possible.entry,
            bases: shard.entry_bases(possible.entry)?,
            seeder,
            query: request.query,
            bin_bits,
        };
        if !checked.any_on_sequence(locations, workspace)? {
            workspace.unverified = true;
            return Ok(LocateOutcome::Dropped(DropReason::NoSeedHits));
        }
    }
    let packed = shard.packed(possible.entry)?;
    let alignment_windows = alignment_windows(&packed, &workspace.bins, bin_bits, request.flank)?;
    workspace.packed = Some(packed);
    Ok(LocateOutcome::Located(LocatedEntry {
        entry: possible.entry,
        coverage_bound,
        containment_estimate: request.query.containment_estimate(hit_starts),
        alignment_windows,
    }))
}

/// Asks for what the later stages will read of a candidate entry with seed locations
/// `locations`: its contig table, its header page, and the bases of its seed bins with `reach`
/// bases (the flank, at least k) on each side, from the first, as far as the share of the block
/// cache lasts. These hold each bin with k bases on each side, which the seed check reads, and
/// the alignment window around it.
pub fn will_need_entry(shard: &Shard, entry: u32, locations: &[(u32, SeedLocation)], reach: u64) {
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
    shard.will_need_bases(entry, ranges);
}

/// Bytes of packed bases asked for ahead for one candidate entry at most, through a block cache
/// of `cache_ram` bytes, if any.
pub(crate) fn ahead_bytes(cache_ram: Option<u64>) -> u64 {
    cache_ram.map_or(u64::MAX, |ram| (ram / AHEAD_SHARE).max(MIN_AHEAD))
}

/// What checking the seed hits of one weak entry on its sequence needs.
struct Check<'a> {
    shard: &'a Shard,
    entry: u32,
    bases: u64,
    seeder: &'a Seeder,
    query: &'a QueryKmers,
    bin_bits: u32,
}

impl Check<'_> {
    /// Whether any seed hit is on the sequence: whether the bin of a seed location, with k bases
    /// more on each side, holds the looked-up k-mer (with its substitutions or indel) on either
    /// strand. A seed hit whose 44-bit key only matches by chance fails, as the full hash differs.
    /// Bins are read directly without decoding the contig table, one by one until a seed hit
    /// checks out.
    fn any_on_sequence(
        &self,
        locations: &[(u32, SeedLocation)],
        workspace: &mut LocateWorkspace,
    ) -> Result<bool, SearchError> {
        let k = u64::from(self.seeder.scheme().k);
        let LocateWorkspace {
            bases,
            verified_bins,
            verify_pairs,
            ..
        } = workspace;
        verify_pairs.clear();
        verify_pairs.extend(
            locations
                .iter()
                .map(|(seed, location)| (location.bin, self.query.distinct()[*seed as usize].hash)),
        );
        verify_pairs.sort_unstable();
        verify_pairs.dedup();
        for same in verify_pairs.chunk_by(|a, b| a.0 == b.0) {
            let start = u64::from(same[0].0) << self.bin_bits;
            let end = (start + (1 << self.bin_bits) + k).min(self.bases);
            let start = start.saturating_sub(k);
            if start >= end {
                continue;
            }
            self.shard.read_entry_bases(self.entry, start..end, bases)?;
            *verified_bins += 1;
            if chunk_has_any_hash(self.seeder, bases, same) {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

/// Streams `bases` in overlapping 4 KiB chunks through `Seeder::query_kmer_hashes` and returns
/// `true` as soon as any chunk yields a k-mer hash matching any `(bin, hash)` entry in `same`.
/// Performs zero heap allocations when `same.len() <= VERIFY_INLINE_MAX`.
fn chunk_has_any_hash(seeder: &Seeder, bases: &[u8], same: &[(u32, u64)]) -> bool {
    if same.is_empty() {
        return false;
    }
    let k = usize::from(seeder.scheme().k);
    let Some(last_start) = bases.len().checked_sub(k) else {
        return false;
    };
    if same.len() == 1 {
        let target = same[0].1;
        let mut pos = 0usize;
        while pos <= last_start {
            let chunk_end = (pos + VERIFY_CHUNK_BASES + k - 1).min(bases.len());
            let mut found = false;
            seeder.query_kmer_hashes(&bases[pos..chunk_end], |batch| {
                if !found && batch.contains(&target) {
                    found = true;
                }
            });
            if found {
                return true;
            }
            pos += VERIFY_CHUNK_BASES;
        }
        return false;
    }
    if same.len() <= VERIFY_INLINE_MAX {
        let mut targets = [0u64; VERIFY_INLINE_MAX];
        let mut mask = 0u64;
        for (slot, &(_, hash)) in targets.iter_mut().zip(same) {
            *slot = hash;
            mask |= 1u64 << (hash & 63);
        }
        let target_slice = &targets[..same.len()];
        let mut pos = 0usize;
        while pos <= last_start {
            let chunk_end = (pos + VERIFY_CHUNK_BASES + k - 1).min(bases.len());
            let mut found = false;
            seeder.query_kmer_hashes(&bases[pos..chunk_end], |batch| {
                if found {
                    return;
                }
                for &hash in batch {
                    if ((mask >> (hash & 63)) & 1 != 0) && target_slice.contains(&hash) {
                        found = true;
                        break;
                    }
                }
            });
            if found {
                return true;
            }
            pos += VERIFY_CHUNK_BASES;
        }
        return false;
    }
    let targets: FastSet<u64> = same.iter().map(|&(_, hash)| hash).collect();
    let mut pos = 0usize;
    while pos <= last_start {
        let chunk_end = (pos + VERIFY_CHUNK_BASES + k - 1).min(bases.len());
        let mut found = false;
        seeder.query_kmer_hashes(&bases[pos..chunk_end], |batch| {
            if !found && batch.iter().any(|hash| targets.contains(hash)) {
                found = true;
            }
        });
        if found {
            return true;
        }
        pos += VERIFY_CHUNK_BASES;
    }
    false
}

/// Default budget of `(candidate, frequent_seed)` pairs held across a multi-slice frequent-seed
/// locator pass before splitting into smaller super-slices (~96 MiB worst case at 12 B/location).
pub(super) const DEFAULT_FREQUENT_PAIR_BUDGET: usize = 8_000_000;

/// Prefetches all main and overflow locator buckets referenced by `stored` (which must be sorted
/// by `(overflow, bucket, place)`) in one coalesced batch before parallel chunk reads begin.
fn prefetch_locator_buckets(seed_file: &SeedFile, stored: &[(StoredSeed, u32)]) {
    if stored.is_empty() {
        return;
    }
    let split = stored.partition_point(|(seed, _)| !seed.overflow);
    let mut main_buckets: Vec<u32> = stored[..split].iter().map(|(s, _)| s.bucket).collect();
    main_buckets.dedup();
    let mut overflow_buckets: Vec<u32> = stored[split..].iter().map(|(s, _)| s.bucket).collect();
    overflow_buckets.dedup();
    seed_file.will_need_locator_buckets(&main_buckets, &overflow_buckets);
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
    let mut entry_slice = vec![u32::MAX; entry_count as usize];
    for (idx, possible) in candidates.iter().enumerate() {
        if let Some(slot) = entry_slice.get_mut(possible.entry as usize) {
            *slot = (idx / slice_size) as u32;
        }
    }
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
            if let Some(&slice_idx) = entry_slice
                .get(entry as usize)
                .filter(|&&slot| slot != u32::MAX)
            {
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

/// Builds `(entry, slot)` pairs sorted ascending by `entry` for candidates whose entry id fits in
/// `slots`, matching `slots` even if synthetic inputs repeat an entry id.
fn build_candidates_by_entry(candidates: &[PossibleEntry], slots: &[u32]) -> Vec<(u32, u32)> {
    let mut by_entry: Vec<(u32, u32)> = candidates
        .iter()
        .enumerate()
        .filter_map(|(slot, possible)| {
            let slot = slot as u32;
            (slots.get(possible.entry as usize) == Some(&slot)).then_some((possible.entry, slot))
        })
        .collect();
    by_entry.sort_unstable_by_key(|&(entry, _)| entry);
    by_entry
}

/// Whether any entry in sorted `entries` is present in `slots` (using binary search when
/// `entries` is much larger than `candidates_by_entry`).
fn color_set_hits_any(entries: &[u32], slots: &[u32], candidates_by_entry: &[(u32, u32)]) -> bool {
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
        entries
            .iter()
            .any(|&e| slots.get(e as usize).is_some_and(|&s| s != u32::MAX))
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
pub(super) fn read_frequent_locations_by_slice(
    seed_file: &SeedFile,
    frequent_seeds: &[u32],
    found: &FoundSeeds,
    candidates: &[PossibleEntry],
    slice_size: usize,
    control: SearchControl<'_>,
    work: &mut LocateWork,
) -> Result<Vec<Vec<EntryLocations>>, SearchError> {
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
        return Ok(empty_slices());
    }
    let started = Instant::now();
    let mut slots = vec![u32::MAX; seed_file.entry_count() as usize];
    for (slot, possible) in candidates.iter().enumerate() {
        if let Some(entry_slot) = slots.get_mut(possible.entry as usize) {
            *entry_slot = slot as u32;
        }
    }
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
        return Ok(empty_slices());
    }
    stored.par_sort_unstable_by_key(|(seed, _)| (seed.overflow, seed.bucket, seed.place));
    prefetch_locator_buckets(seed_file, &stored);
    let chunks = stored
        .par_chunks(CHUNK_SEEDS)
        .map(|chunk| {
            control.check()?;
            read_chunk(seed_file, found, chunk, &slots, &candidates_by_entry)
        })
        .collect::<Result<Vec<_>, SearchError>>()?;
    let flat = collect_by_candidate(chunks, candidates.len(), work);
    let mut by_slice = Vec::with_capacity(num_slices);
    let mut iter = flat.into_iter();
    for _ in 0..num_slices {
        by_slice.push(iter.by_ref().take(slice_size).collect());
    }
    work.seconds += started.elapsed().as_secs_f64();
    Ok(by_slice)
}

/// Merges pre-read frequent-seed locations into each candidate's rare-seed locations, preserving
/// strict ascending `(seed, SeedLocation)` order.
pub(super) fn merge_entry_locations(target: &mut [EntryLocations], extra: Vec<EntryLocations>) {
    let merge_one = |(dst, mut src): (&mut EntryLocations, EntryLocations)| {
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
    if candidates.is_empty() {
        return Ok(Vec::new());
    }
    if found.is_empty() {
        return Ok(vec![EntryLocations::new(); candidates.len()]);
    }
    let started = Instant::now();
    let mut slots = vec![u32::MAX; seed_file.entry_count() as usize];
    for (slot, possible) in candidates.iter().enumerate() {
        if let Some(entry_slot) = slots.get_mut(possible.entry as usize) {
            *entry_slot = slot as u32;
        }
    }
    let candidates_by_entry = build_candidates_by_entry(candidates, &slots);
    let max_found_seed = found.entries().last().map_or(0, |&(seed, _)| seed as usize);
    let mut stored: Vec<(StoredSeed, u32)> = if max_found_seed <= SEED_BITSET_MAX_INDEX {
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
    if stored.is_empty() {
        work.seconds += started.elapsed().as_secs_f64();
        return Ok(vec![EntryLocations::new(); candidates.len()]);
    }
    stored.par_sort_unstable_by_key(|(seed, _)| (seed.overflow, seed.bucket, seed.place));
    prefetch_locator_buckets(seed_file, &stored);
    let chunks = stored
        .par_chunks(CHUNK_SEEDS)
        .map(|chunk| {
            control.check()?;
            read_chunk(seed_file, found, chunk, &slots, &candidates_by_entry)
        })
        .collect::<Result<Vec<_>, SearchError>>()?;
    let by_candidate = collect_by_candidate(chunks, candidates.len(), work);
    work.seconds += started.elapsed().as_secs_f64();
    Ok(by_candidate)
}

/// Reads the seed locations of a chunk of stored seeds (sorted by bucket) in the candidate
/// entries, which `slots` maps to their place among the candidates. Returns the pairs of seed
/// and entry looked up, and (candidate, seed, seed location) triples.
fn read_chunk(
    seed_file: &SeedFile,
    found: &FoundSeeds,
    chunk: &[(StoredSeed, u32)],
    slots: &[u32],
    candidates_by_entry: &[(u32, u32)],
) -> Result<(u64, CandidateLocations), SearchError> {
    let split = chunk.partition_point(|(seed, _)| !seed.overflow);
    let mut read = Vec::new();
    let mut values = Vec::new();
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
                let slot_of =
                    |entry: u32| slots.get(entry as usize).filter(|&&slot| slot != u32::MAX);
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
                    part.seed_locations(
                        stored.place,
                        ranks_buf.iter().copied(),
                        &mut values,
                        |rank, values| {
                            let slot = *slot_of(entries[rank as usize]).unwrap_or(&u32::MAX);
                            lookups += 1;
                            let locations =
                                values.iter().map(|&value| SeedLocation::from_value(value));
                            read.extend(locations.map(|location| (slot, seed, location)));
                        },
                    )?;
                } else {
                    let mut ranks = (entries.iter().enumerate())
                        .filter(|&(_, &entry)| slot_of(entry).is_some())
                        .map(|(rank, _)| rank as u32)
                        .peekable();
                    if ranks.peek().is_none() {
                        continue;
                    }
                    part.seed_locations(stored.place, ranks, &mut values, |rank, values| {
                        let slot = *slot_of(entries[rank as usize]).unwrap_or(&u32::MAX);
                        lookups += 1;
                        let locations = values.iter().map(|&value| SeedLocation::from_value(value));
                        read.extend(locations.map(|location| (slot, seed, location)));
                    })?;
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
    Ok((lookups, read))
}

/// The alignment windows of an entry: each candidate bin widened by `flank` on both sides, cut
/// at the ends of the contigs it touches, and merged per contig. `bins` must be ascending.
fn alignment_windows(
    packed: &PackedSequence,
    bins: &[u32],
    bin_bits: u32,
    flank: u64,
) -> Result<Vec<ContigWindows>, SearchError> {
    let mut windows: Vec<ContigWindows> = Vec::new();
    for &bin in bins {
        let start = u64::from(bin) << bin_bits;
        let end = start + (1u64 << bin_bits);
        packed.contigs_overlapping(start..end, |contig, range| {
            let window = start.saturating_sub(flank).max(range.start)..(end + flank).min(range.end);
            if !window.is_empty() {
                let local = window.start - range.start..window.end - range.start;
                push_window(&mut windows, contig, local);
            }
        })?;
    }
    Ok(windows)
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
    use crate::seeds::SeedScheme;
    use crate::test_support::{random_bases, rng};
    use rand::RngExt;

    fn reference_has_any_hash(seeder: &Seeder, bases: &[u8], same: &[(u32, u64)]) -> bool {
        let mut hashes = Vec::new();
        seeder.query_kmers(bases, |kmer| hashes.push(kmer.hash));
        hashes.sort_unstable();
        same.iter()
            .any(|(_, hash)| hashes.binary_search(hash).is_ok())
    }

    fn revcomp(seq: &[u8]) -> Vec<u8> {
        seq.iter()
            .rev()
            .map(|&b| match b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                other => other,
            })
            .collect()
    }

    #[test]
    fn streaming_weak_bin_verify_matches_reference_edge_cases() {
        let seeder = Seeder::new(SeedScheme {
            k: 25,
            w: 100,
            min_entropy: 1.0,
        })
        .unwrap();
        let k = usize::from(seeder.scheme().k);
        let mut random = rng(0x10ca_7e01);

        // Short sequences (< k, == k, chunk boundary lengths).
        for len in [
            0usize,
            1,
            k - 1,
            k,
            k + 1,
            VERIFY_CHUNK_BASES - 1,
            VERIFY_CHUNK_BASES,
            VERIFY_CHUNK_BASES + k - 1,
            VERIFY_CHUNK_BASES + k,
            VERIFY_CHUNK_BASES + k + 1,
            20_000,
        ] {
            let mut bases = random_bases(&mut random, len);
            if len >= 9_000 {
                // Insert N runs straddling chunk boundaries and a low-complexity homopolymer.
                bases[VERIFY_CHUNK_BASES - 1] = b'N';
                bases[VERIFY_CHUNK_BASES] = b'N';
                bases[VERIFY_CHUNK_BASES * 2 - 5..VERIFY_CHUNK_BASES * 2 + 5].fill(b'N');
                bases[5_000..5_040].fill(b'A');
            }
            let mut present = Vec::new();
            seeder.query_kmers(&bases, |kmer| present.push(kmer.hash));
            let absent: Vec<u64> = (0..32)
                .map(|_| random.random::<u64>())
                .filter(|h| !present.contains(h))
                .collect();

            // Check negative sets across all 3 dispatch sizes (1, 2..=16, >16).
            for count in [0usize, 1, 2, 8, 16, 17, 25] {
                let same: Vec<(u32, u64)> = absent.iter().take(count).map(|&h| (0, h)).collect();
                assert_eq!(
                    chunk_has_any_hash(&seeder, &bases, &same),
                    reference_has_any_hash(&seeder, &bases, &same),
                    "len={len} count={count}"
                );
            }

            if !present.is_empty() {
                // Check hits at first k-mer, boundary k-mers, low-complexity salted k-mer, and last.
                let picks = [
                    0,
                    present.len() / 2,
                    present.len() - 1,
                    VERIFY_CHUNK_BASES.saturating_sub(1).min(present.len() - 1),
                    VERIFY_CHUNK_BASES.min(present.len() - 1),
                ];
                for pick in picks {
                    let hit = present[pick];
                    for count in [1usize, 4, 16, 20] {
                        let mut same: Vec<(u32, u64)> =
                            absent.iter().take(count - 1).map(|&h| (0, h)).collect();
                        same.push((0, hit));
                        same.sort_unstable();
                        same.dedup();
                        assert!(chunk_has_any_hash(&seeder, &bases, &same));
                        assert_eq!(
                            chunk_has_any_hash(&seeder, &bases, &same),
                            reference_has_any_hash(&seeder, &bases, &same)
                        );
                    }
                }
            }
        }

        // Explicitly verify reverse-complement k-mer and low-complexity salted k-mer crossing chunk 0/1.
        let mut bases = random_bases(&mut random, 12_000);
        let rc_target = &bases[VERIFY_CHUNK_BASES - 10..VERIFY_CHUNK_BASES - 10 + k];
        let rc_seq = revcomp(rc_target);
        let mut rc_hash = None;
        seeder.query_kmers(&rc_seq, |kmer| rc_hash = Some(kmer.hash));
        let rc_hash = rc_hash.unwrap();
        assert!(chunk_has_any_hash(&seeder, &bases, &[(0, rc_hash)]));
        assert!(reference_has_any_hash(&seeder, &bases, &[(0, rc_hash)]));

        bases[VERIFY_CHUNK_BASES - 5..VERIFY_CHUNK_BASES - 5 + k].fill(b'A');
        let mut salted_hash = None;
        seeder.query_kmers(&vec![b'A'; k], |kmer| salted_hash = Some(kmer.hash));
        let salted_hash = salted_hash.unwrap();
        assert!(chunk_has_any_hash(&seeder, &bases, &[(0, salted_hash)]));
        assert!(reference_has_any_hash(&seeder, &bases, &[(0, salted_hash)]));

        // The smallest k, with one k-mer at the start of chunk 1.
        let smallest = Seeder::new(SeedScheme {
            k: 9,
            w: 9,
            min_entropy: 0.0,
        })
        .unwrap();
        let mut small_bases = vec![b'N'; VERIFY_CHUNK_BASES + 20];
        small_bases[VERIFY_CHUNK_BASES..VERIFY_CHUNK_BASES + 9].copy_from_slice(b"GATTACAGC");
        let mut small_hash = None;
        smallest.query_kmers(b"GATTACAGC", |kmer| small_hash = Some(kmer.hash));
        let small_hash = small_hash.unwrap();
        assert!(chunk_has_any_hash(
            &smallest,
            &small_bases,
            &[(0, small_hash)]
        ));
        assert!(reference_has_any_hash(
            &smallest,
            &small_bases,
            &[(0, small_hash)]
        ));

        // Verify zero heap allocations for inline target counts (1 and <= 16).
        let bin_bases = random_bases(&mut random, 16_384);
        let inline_targets: Vec<(u32, u64)> = (0..8).map(|i| (0, i + 1)).collect();
        let single_target = [(0u32, 1u64)];
        let peak_single = crate::test_support::allocation_peak(|| {
            let _ = chunk_has_any_hash(&seeder, &bin_bases, &single_target);
        });
        let peak_inline = crate::test_support::allocation_peak(|| {
            let _ = chunk_has_any_hash(&seeder, &bin_bases, &inline_targets);
        });
        assert_eq!(peak_single, 0);
        assert_eq!(peak_inline, 0);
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
            let b = make(&mut random, count);
            let mut expected = a.clone();
            for (dst, mut src) in expected.iter_mut().zip(b.clone()) {
                dst.append(&mut src);
                dst.sort_unstable();
            }
            merge_entry_locations(&mut a, b);
            assert_eq!(a, expected);
        }
    }
}
