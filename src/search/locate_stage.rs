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
    bins.clear();
    for same in locations.chunk_by(|a, b| a.0 == b.0) {
        positions.extend_from_slice(request.query.positions(same[0].0));
        bins.extend(same.iter().map(|(_, location)| location.bin));
    }
    positions.sort_unstable();
    positions.dedup();
    let coverage_bound = request.bound.bound(positions);
    if !request.bound.keeps(coverage_bound) {
        return Ok(LocateOutcome::Dropped(DropReason::CoverageBound));
    }
    if bins.is_empty() {
        return Ok(LocateOutcome::Dropped(DropReason::NoSeedHits));
    }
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
        let mut by_bin: Vec<(u32, u64)> = (locations.iter())
            .map(|(seed, location)| (location.bin, self.query.distinct()[*seed as usize].hash))
            .collect();
        by_bin.sort_unstable();
        by_bin.dedup();
        let mut hashes = Vec::new();
        for same in by_bin.chunk_by(|a, b| a.0 == b.0) {
            let start = u64::from(same[0].0) << self.bin_bits;
            let end = (start + (1 << self.bin_bits) + k).min(self.bases);
            let start = start.saturating_sub(k);
            if start >= end {
                continue;
            }
            self.shard
                .read_entry_bases(self.entry, start..end, &mut workspace.bases)?;
            workspace.verified_bins += 1;
            hashes.clear();
            (self.seeder).query_kmers(&workspace.bases, |kmer| hashes.push(kmer.hash));
            hashes.sort_unstable();
            if same
                .iter()
                .any(|(_, hash)| hashes.binary_search(hash).is_ok())
            {
                return Ok(true);
            }
        }
        Ok(false)
    }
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
    let mut by_slice: Vec<Vec<EntryLocations>> = (0..num_slices)
        .map(|s| {
            let len = (candidates.len() - s * slice_size).min(slice_size);
            vec![EntryLocations::new(); len]
        })
        .collect();
    if frequent_seeds.is_empty() || candidates.is_empty() {
        return Ok(by_slice);
    }
    let started = Instant::now();
    let mut slots = vec![u32::MAX; seed_file.entry_count() as usize];
    for (slot, possible) in candidates.iter().enumerate() {
        if let Some(entry_slot) = slots.get_mut(possible.entry as usize) {
            *entry_slot = slot as u32;
        }
    }
    let mut stored: Vec<(StoredSeed, u32)> = frequent_seeds
        .iter()
        .copied()
        .filter_map(|seed| {
            let stored = found.stored(seed)?;
            let entries = found.color_sets.entries(stored.color_set)?;
            let hits_any = entries
                .iter()
                .any(|&e| slots.get(e as usize).is_some_and(|&s| s != u32::MAX));
            hits_any.then_some((stored, seed))
        })
        .collect();
    stored.par_sort_unstable_by_key(|(seed, _)| (seed.overflow, seed.bucket, seed.place));
    prefetch_locator_buckets(seed_file, &stored);
    let chunks = stored
        .par_chunks(CHUNK_SEEDS)
        .map(|chunk| {
            control.check()?;
            read_chunk(seed_file, found, chunk, &slots)
        })
        .collect::<Result<Vec<_>, SearchError>>()?;
    let mut read = CandidateLocations::new();
    for (lookups, part) in chunks {
        work.lookups += lookups;
        read.extend(part);
    }
    work.seed_locations += read.len() as u64;
    read.par_sort_unstable();
    for same in read.chunk_by(|a, b| a.0 == b.0) {
        let slot = same[0].0 as usize;
        let slice_idx = slot / slice_size;
        let local_idx = slot % slice_size;
        by_slice[slice_idx][local_idx] = same
            .iter()
            .map(|&(_, seed, location)| (seed, location))
            .collect();
    }
    work.seconds += started.elapsed().as_secs_f64();
    Ok(by_slice)
}

/// Merges pre-read frequent-seed locations into each candidate's rare-seed locations, preserving
/// strict ascending `(seed, SeedLocation)` order.
pub(super) fn merge_entry_locations(target: &mut [EntryLocations], extra: Vec<EntryLocations>) {
    for (dst, mut src) in target.iter_mut().zip(extra) {
        if src.is_empty() {
            continue;
        }
        if dst.is_empty() {
            *dst = src;
            continue;
        }
        dst.append(&mut src);
        dst.sort_unstable();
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
    let started = Instant::now();
    let mut slots = vec![u32::MAX; seed_file.entry_count() as usize];
    for (slot, possible) in candidates.iter().enumerate() {
        if let Some(entry_slot) = slots.get_mut(possible.entry as usize) {
            *entry_slot = slot as u32;
        }
    }
    let active_frequent = request.frequent_seeds.iter().copied().filter(|&seed| {
        found
            .stored(seed)
            .and_then(|s| found.color_sets.entries(s.color_set))
            .is_some_and(|entries| {
                entries
                    .iter()
                    .any(|&e| slots.get(e as usize).is_some_and(|&s| s != u32::MAX))
            })
    });
    let mut seeds: Vec<u32> = candidates
        .iter()
        .flat_map(|possible| possible.seed_hits.iter().copied())
        .chain(active_frequent)
        .collect();
    seeds.par_sort_unstable();
    seeds.dedup();
    let mut stored: Vec<(StoredSeed, u32)> = seeds
        .into_iter()
        .filter_map(|seed| Some((found.stored(seed)?, seed)))
        .collect();
    stored.par_sort_unstable_by_key(|(seed, _)| (seed.overflow, seed.bucket, seed.place));
    prefetch_locator_buckets(seed_file, &stored);
    let chunks = stored
        .par_chunks(CHUNK_SEEDS)
        .map(|chunk| {
            control.check()?;
            read_chunk(seed_file, found, chunk, &slots)
        })
        .collect::<Result<Vec<_>, SearchError>>()?;
    let mut read = CandidateLocations::new();
    for (lookups, part) in chunks {
        work.lookups += lookups;
        read.extend(part);
    }
    work.seed_locations += read.len() as u64;
    read.par_sort_unstable();
    let mut by_candidate = vec![EntryLocations::new(); candidates.len()];
    for same in read.chunk_by(|a, b| a.0 == b.0) {
        let pairs = same.iter().map(|&(_, seed, location)| (seed, location));
        by_candidate[same[0].0 as usize] = pairs.collect();
    }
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
) -> Result<(u64, CandidateLocations), SearchError> {
    let split = chunk.partition_point(|(seed, _)| !seed.overflow);
    let mut read = Vec::new();
    let mut values = Vec::new();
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
