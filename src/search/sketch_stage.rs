//! Stage 1: seed hits per entry from the sketch part, the containment estimate and the coverage
//! bound.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::bound::CoverageBound;
use super::control::SearchControl;
use super::error::SearchError;
use super::query::QueryKmers;
use crate::FastMap;
use crate::index::{ColorSetId, ColorSets, SeedFile, StoredSeed};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::sync::OnceLock;
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::Instant;

/// Distinct query k-mers that one parallel step looks up or expands.
pub(super) const CHUNK_SEEDS: usize = 4096;

/// The limits of stage 1.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct SketchLimits {
    /// A seed held by more entries than this is not expanded.
    pub frequent_seed_entries: u64,
    /// The most seed hits (pairs of entry and distinct query k-mer) held at once.
    pub max_seed_hits: u64,
}

/// A candidate entry after stage 1.
#[derive(Clone, Debug, PartialEq)]
pub struct PossibleEntry {
    pub entry: u32,
    /// The highest query coverage, in bases, that the entry can still reach.
    pub coverage_bound: u64,
    /// The containment estimate from the seed hits of the sketch part; for an entry in a frequent
    /// seed's color set, that seed counts as hit.
    pub containment_estimate: f64,
    /// The distinct query k-mers (indices into `QueryKmers::distinct`) that the sketch part places
    /// in the entry, ascending. Frequent seeds are not listed.
    pub seed_hits: Vec<u32>,
}

/// The work of stage 1.
#[derive(Clone, Copy, Debug, Default, Deserialize, PartialEq, Serialize)]
pub struct SketchWork {
    /// Query bases in low-complexity stretches, which count toward no query coverage.
    pub low_complexity_bases: u64,
    /// Query k-mers, counting repeats.
    pub query_kmers: u64,
    /// Query starts that also got the lookups of the next lookup level.
    #[serde(default)]
    pub sampled_kmers: u64,
    /// Lookups made: query k-mers and their neighbours, counting repeats. Only those the sketch
    /// part holds are kept.
    pub lookups: u64,
    /// Lookups made whose hash lies in the main tier, counting repeats.
    #[serde(default)]
    pub main_lookups: u64,
    /// Distinct query k-mers that the sketch part holds.
    pub seeds_found: u64,
    /// Seeds not expanded, as they are frequent or over the memory limit.
    pub frequent_seeds: u64,
    /// Seeds whose color sets were expanded.
    pub expanded_seeds: u64,
    /// Seed hits from the expanded seeds (pairs of entry and distinct query k-mer).
    pub seed_hits: u64,
    /// Entries with at least one expanded seed hit.
    pub seeded_entries: u64,
    /// Entries left out as they have no seed hit and are in no frequent seed's color set.
    pub unseeded_entries: u64,
    /// Candidate entries kept by the coverage bound and the hit starts.
    pub possible_entries: u64,
    /// The distinct hit starts that a candidate entry needs: query starts with a seed hit, or
    /// with a frequent seed whose color sets hold the entry.
    #[serde(default)]
    pub min_hit_starts: u64,
    /// Entries kept by the coverage bound but left out with fewer than `min_hit_starts`.
    #[serde(default)]
    pub few_hit_entries: u64,
    /// Wall seconds of the stage.
    pub seconds: f64,
    /// A proven upper bound on the chance that a present piece of the required coverage shows no
    /// seed hit, under independent substitutions, for one continuous piece without indels.
    pub miss_upper_bound: f64,
    /// The modeled total chance of missing a qualifying entry: `miss_upper_bound` plus the chance
    /// the coverage pruning spends; at most --max-miss while the pruning is on.
    pub total_miss: f64,
    /// Whether the total modeled miss chance exceeds the user's `--max-miss` budget.
    pub miss_over_budget: bool,
}

/// What stage 1 hands on: the candidate entries, highest coverage bound first, the seeds that
/// count as possibly hit in every entry, and where the found seeds lie.
#[derive(Clone, Debug)]
pub struct SketchOutcome {
    pub candidates: Vec<PossibleEntry>,
    /// The frequent seeds (indices into `QueryKmers::distinct`), ascending.
    pub frequent_seeds: Vec<u32>,
    pub found: FoundSeeds,
    pub work: SketchWork,
}

/// The distinct query k-mers that the sketch part holds, with their stored seeds and color sets.
#[derive(Clone, Debug, Default)]
pub struct FoundSeeds {
    /// Pairs of distinct query k-mer and stored seed, ascending by k-mer.
    seeds: Vec<(u32, StoredSeed)>,
    /// The color sets of the stored seeds.
    pub color_sets: ColorSets,
}

impl FoundSeeds {
    /// Found seeds from pairs of distinct query k-mer and stored seed (ascending by k-mer) and
    /// color sets that hold those of the stored seeds.
    pub fn new(seeds: Vec<(u32, StoredSeed)>, color_sets: ColorSets) -> Self {
        Self { seeds, color_sets }
    }

    /// The stored seed of a distinct query k-mer, if the sketch part holds it.
    pub fn stored(&self, seed: u32) -> Option<StoredSeed> {
        let index = self.seeds.binary_search_by_key(&seed, |(seed, _)| *seed);
        index.ok().map(|index| self.seeds[index].1)
    }

    /// Distinct query k-mers that the sketch part holds.
    pub fn len(&self) -> usize {
        self.seeds.len()
    }

    /// Whether no query k-mer is held.
    pub fn is_empty(&self) -> bool {
        self.seeds.is_empty()
    }

    /// The stored `(seed, StoredSeed)` pairs, ascending by `seed`.
    pub(crate) fn entries(&self) -> &[(u32, StoredSeed)] {
        &self.seeds
    }
}

/// A distinct query k-mer that the sketch part holds.
#[derive(Clone, Copy, Debug)]
struct FoundSeed {
    seed: u32,
    color_set: ColorSetId,
    entries: u64,
}

/// Runs stage 1 for a query against the sketch part of a shard.
pub fn sketch_stage(
    seed_file: &SeedFile,
    query: &QueryKmers,
    bound: &CoverageBound,
    limits: SketchLimits,
    control: SearchControl<'_>,
) -> Result<SketchOutcome, SearchError> {
    sketch_stage_known(seed_file, query, &[], None, bound, limits, control)
}

/// As `sketch_stage`, with the stored seeds of some seed keys found already (`known`, ascending
/// by key, as `keep_found_filtered` gives them), whose buckets are not read again.
pub(super) fn sketch_stage_known(
    seed_file: &SeedFile,
    query: &QueryKmers,
    known: &[(u64, StoredSeed)],
    cache: Option<&ColorCache>,
    bound: &CoverageBound,
    limits: SketchLimits,
    control: SearchControl<'_>,
) -> Result<SketchOutcome, SearchError> {
    let started = Instant::now();
    let found = find_known_seeds(seed_file, query, known, cache, control)?;
    let mut work = SketchWork {
        query_kmers: query.kmers(),
        lookups: query.lookups(),
        main_lookups: query.main_lookups(),
        seeds_found: found.len() as u64,
        ..SketchWork::default()
    };
    let color_sets = &found.color_sets;
    let with_sizes = (found.seeds.iter())
        .map(|&(seed, stored)| {
            let entries = color_sets.entries(stored.color_set).map_or(0, <[u32]>::len);
            FoundSeed {
                seed,
                color_set: stored.color_set,
                entries: entries as u64,
            }
        })
        .collect();
    let (expanded, frequent) = split_frequent(with_sizes, limits);
    let mut frequent_seeds: Vec<u32> = frequent.iter().map(|found| found.seed).collect();
    frequent_seeds.sort_unstable();
    work.frequent_seeds = frequent_seeds.len() as u64;
    work.expanded_seeds = expanded.len() as u64;
    let entries = seed_file.entry_count() as u32;
    let seed_hits = expand(color_sets, &expanded, entries, control)?;
    work.seed_hits = seed_hits.len() as u64;
    control.check()?;
    let (held, held_starts) = frequent_starts(color_sets, &frequent, query, entries);
    let frequent = Frequent { held, held_starts };
    let mut candidates: Vec<(PossibleEntry, u64)> = match &seed_hits {
        ExpandedHits::Csr { offsets, seeds } => {
            let active: Vec<u32> = (0..entries)
                .filter(|&e| offsets[e as usize] < offsets[e as usize + 1])
                .collect();
            active
                .par_iter()
                .map_init(Vec::new, |positions, &entry| {
                    let lo = offsets[entry as usize] as usize;
                    let hi = offsets[entry as usize + 1] as usize;
                    possible_seeded_seeds(entry, &seeds[lo..hi], query, bound, &frequent, positions)
                })
                .flatten()
                .collect()
        }
        ExpandedHits::Pairs(pairs) => pairs
            .par_chunk_by(|a, b| a.0 == b.0)
            .map_init(Vec::new, |positions, hits| {
                possible_seeded_entry(hits, query, bound, &frequent, positions)
            })
            .flatten()
            .collect(),
    };
    if frequent.is_empty() {
        let seeded = seed_hits.seeded_count();
        work.seeded_entries = seeded;
        work.unseeded_entries = u64::from(entries) - seeded;
    } else {
        let seeded_count = match &seed_hits {
            ExpandedHits::Csr { offsets, .. } => {
                let mut count = 0u64;
                for e in 0..entries as usize {
                    count += u64::from(offsets[e] < offsets[e + 1]);
                }
                count
            }
            ExpandedHits::Pairs(pairs) => pairs.chunk_by(|a, b| a.0 == b.0).count() as u64,
        };
        work.seeded_entries = seeded_count;
        // Precompute the bound and estimate once per distinct frequent-start set rather than
        // recomputing them for every entry that shares the same frequent color sets.
        let frequent_eval: Vec<Option<(u64, f64, u64)>> = frequent
            .held_starts
            .iter()
            .map(|starts| {
                let hit_starts = starts.len() as u64;
                let coverage_bound = bound.bound(starts);
                bound.keeps(coverage_bound).then(|| {
                    (
                        coverage_bound,
                        query.containment_estimate(hit_starts),
                        hit_starts,
                    )
                })
            })
            .collect();
        // An entry in a frequent color set without an expanded seed hit has only the frequent
        // seeds. Entries in neither are left out.
        let mut only_frequent = 0u64;
        match &seed_hits {
            ExpandedHits::Csr { offsets, .. } => {
                for (entry, &held_id) in frequent.held.iter().enumerate() {
                    if held_id == NOT_HELD || offsets[entry] < offsets[entry + 1] {
                        continue;
                    }
                    only_frequent += 1;
                    if let Some((coverage_bound, containment_estimate, hit_starts)) =
                        frequent_eval[held_id as usize]
                    {
                        candidates.push((
                            PossibleEntry {
                                entry: entry as u32,
                                coverage_bound,
                                containment_estimate,
                                seed_hits: Vec::new(),
                            },
                            hit_starts,
                        ));
                    }
                }
            }
            ExpandedHits::Pairs(pairs) => {
                let with_hits: Vec<u32> =
                    pairs.chunk_by(|a, b| a.0 == b.0).map(|h| h[0].0).collect();
                let mut hit_cursor = 0usize;
                for (entry, &held_id) in frequent.held.iter().enumerate() {
                    let entry = entry as u32;
                    while hit_cursor < with_hits.len() && with_hits[hit_cursor] < entry {
                        hit_cursor += 1;
                    }
                    if held_id == NOT_HELD {
                        continue;
                    }
                    if hit_cursor < with_hits.len() && with_hits[hit_cursor] == entry {
                        continue;
                    }
                    only_frequent += 1;
                    if let Some((coverage_bound, containment_estimate, hit_starts)) =
                        frequent_eval[held_id as usize]
                    {
                        candidates.push((
                            PossibleEntry {
                                entry,
                                coverage_bound,
                                containment_estimate,
                                seed_hits: Vec::new(),
                            },
                            hit_starts,
                        ));
                    }
                }
            }
        }
        work.unseeded_entries = u64::from(entries) - seeded_count - only_frequent;
    }
    // The bound proves its miss chance with this hit minimum, so every shard applies it alike.
    let min_hits = bound.min_hits();
    let kept = candidates.len();
    let mut candidates: Vec<PossibleEntry> = (candidates.into_iter())
        .filter(|(_, hit_starts)| *hit_starts >= min_hits)
        .map(|(candidate, _)| candidate)
        .collect();
    work.min_hit_starts = min_hits;
    work.few_hit_entries = (kept - candidates.len()) as u64;
    candidates.sort_by(|a, b| (b.coverage_bound, a.entry).cmp(&(a.coverage_bound, b.entry)));
    work.possible_entries = candidates.len() as u64;
    work.seconds = started.elapsed().as_secs_f64();
    Ok(SketchOutcome {
        candidates,
        frequent_seeds,
        found,
        work,
    })
}

/// Looks up every distinct query k-mer in the sketch part, in parallel chunks of neighbouring
/// seed keys, and reads the color sets of the stored seeds found.
pub fn find_query_seeds(
    seed_file: &SeedFile,
    query: &QueryKmers,
    control: SearchControl<'_>,
) -> Result<FoundSeeds, SearchError> {
    find_known_seeds(seed_file, query, &[], None, control)
}

type ColorSlot = OnceLock<(ColorSetId, Box<[u32]>)>;

/// Slots never change owners. Collisions and sets that do not fit use normal reads.
#[derive(Debug)]
pub(super) struct ColorCache {
    slots: Box<[ColorSlot]>,
    remaining: AtomicU64,
}

impl ColorCache {
    pub(super) fn new(bytes: u64) -> Option<Self> {
        let count = bytes as usize / (2 * size_of::<ColorSlot>());
        (count > 0).then(|| Self {
            slots: (0..count).map(|_| OnceLock::new()).collect(),
            remaining: AtomicU64::new(bytes - (count * size_of::<ColorSlot>()) as u64),
        })
    }

    fn slot(&self, id: ColorSetId) -> &ColorSlot {
        &self.slots[id.0 as usize % self.slots.len()]
    }

    #[cfg(test)]
    pub(super) fn populated(&self) -> bool {
        self.slots.iter().any(|slot| slot.get().is_some())
    }

    fn get(&self, id: ColorSetId) -> Option<&[u32]> {
        let (stored, entries) = self.slot(id).get()?;
        (*stored == id).then_some(entries)
    }

    fn read(&self, file: &SeedFile, ids: &[ColorSetId]) -> Result<ColorSets, SearchError> {
        let sets = file.read_shared_colors(ids, |id| self.get(id))?;
        for &id in ids {
            let slot = self.slot(id);
            if u64::from(id.0) < file.entry_count() || slot.get().is_some() {
                continue;
            }
            if let Some(entries) = sets.entries(id) {
                let bytes = size_of_val(entries) as u64;
                let reserved =
                    self.remaining
                        .try_update(Ordering::Relaxed, Ordering::Relaxed, |room| {
                            room.checked_sub(bytes)
                        });
                if reserved.is_ok() && slot.set((id, entries.into())).is_err() {
                    self.remaining.fetch_add(bytes, Ordering::Relaxed);
                }
            }
        }
        Ok(sets)
    }
}

/// Number of overflow-filter probes to prefetch ahead when filtering query seeds in batches.
const FILTER_PREFETCH_AHEAD: usize = 12;

/// As `find_query_seeds`; the keys in `known` (ascending by key) take their stored seed from
/// there, so only the other keys are looked up. The distinct query k-mers ascend by their exact
/// keys, so each key is looked up once, in order.
fn find_known_seeds(
    seed_file: &SeedFile,
    query: &QueryKmers,
    known: &[(u64, StoredSeed)],
    cache: Option<&ColorCache>,
    control: SearchControl<'_>,
) -> Result<FoundSeeds, SearchError> {
    let distinct = query.distinct();
    let mut known = known;
    let mut seeds = Vec::with_capacity(known.len().min(distinct.len()));
    let mut keys = Vec::new();
    for (seed, query_seed) in distinct.iter().enumerate() {
        let key = query_seed.hash;
        if let Some(stored) = held_seed(&mut known, key) {
            seeds.push((seed as u32, stored));
        } else {
            keys.push((key, seed as u32));
        }
    }
    if !keys.is_empty() {
        screen_keys(seed_file, &mut keys, |&(key, _)| key);
        let threads = rayon::current_num_threads();
        let chunks = sketch_chunks(seed_file, &keys, threads, |pair| pair.0)
            .into_par_iter()
            .flat_map_iter(|chunk| chunk.chunks(CHUNK_SEEDS))
            .map(|chunk| {
                control.check()?;
                let ascending: Vec<_> = chunk.iter().map(|&(key, _)| key).collect();
                read_held(seed_file, &ascending, chunk.iter().map(|&(_, seed)| seed))
            })
            .collect::<Result<Vec<_>, SearchError>>()?;
        let known_count = seeds.len();
        seeds.extend(chunks.into_iter().flatten());
        if known_count != 0 && known_count < seeds.len() {
            seeds.par_sort_unstable_by_key(|&(seed, _)| seed);
        }
    }
    let mut ids: Vec<ColorSetId> = seeds.iter().map(|(_, stored)| stored.color_set).collect();
    ids.par_sort_unstable();
    ids.dedup();
    let parts = ids
        .par_chunks(CHUNK_SEEDS)
        .map(|ids| {
            control.check()?;
            match cache {
                Some(cache) => cache.read(seed_file, ids),
                None => Ok(seed_file.read_color_sets(ids.iter().copied())?),
            }
        })
        .collect::<Result<Vec<_>, SearchError>>()?;
    Ok(FoundSeeds {
        seeds,
        color_sets: ColorSets::concat(parts),
    })
}

/// Keeps the lookups, pairs of seed key and query start, whose keys the sketch part holds.
#[cfg(test)]
pub fn keep_found(seed_file: &SeedFile, lookups: &mut Vec<(u64, u32)>) -> Result<(), SearchError> {
    screen_keys(seed_file, lookups, |&(key, _)| key);
    keep_found_filtered(seed_file, lookups).map(drop)
}

/// The shard's overflow filter must have already screened the lookups.
/// Sorts them in place by key and position and keeps every matching pair,
/// including repeated positions of the same indel.
pub(crate) fn keep_found_filtered(
    seed_file: &SeedFile,
    lookups: &mut Vec<(u64, u32)>,
) -> Result<Vec<(u64, StoredSeed)>, SearchError> {
    crate::radix::sort_pairs(lookups);
    let held = find_held::<false>(seed_file, lookups)?;
    let mut remaining = held.as_slice();
    lookups.retain(|&(key, _)| held_seed(&mut remaining, key).is_some());
    Ok(held)
}

/// Seek through increasing keys without consuming a match, since positions can repeat.
#[inline]
pub(super) fn held_seed(held: &mut &[(u64, StoredSeed)], key: u64) -> Option<StoredSeed> {
    if held.first()?.0 < key {
        let mut reach = 1;
        while held.get(reach).is_some_and(|item| item.0 < key) {
            reach *= 2;
        }
        let count = held[..reach.min(held.len())].partition_point(|item| item.0 < key);
        *held = &held[count..];
    }
    held.first().filter(|item| item.0 == key).map(|item| item.1)
}

fn screen_keys<T: Copy>(file: &SeedFile, items: &mut Vec<T>, key: impl Fn(&T) -> u64) {
    let mut kept = 0;
    for index in 0..items.len() {
        if let Some(ahead) = items.get(index + FILTER_PREFETCH_AHEAD) {
            file.prefetch_key(key(ahead));
        }
        if file.may_hold_key(key(&items[index])) {
            items[kept] = items[index];
            kept += 1;
        }
    }
    items.truncate(kept);
}

type SeedHits = Vec<(u64, StoredSeed)>;

#[cfg(test)]
pub(crate) fn held_seeds_filtered(
    seed_file: &SeedFile,
    mut keys: Vec<u64>,
) -> Result<SeedHits, SearchError> {
    crate::radix::sort_u64(&mut keys);
    keys.dedup();
    held_within(seed_file, &keys, |&key| key, u64::MAX).map(Option::unwrap)
}

/// Sorted, screened keys. Charge each hit for vector growth, concatenation and the bit filter.
pub(super) fn held_within<T: Sync>(
    file: &SeedFile,
    items: &[T],
    key: impl Fn(&T) -> u64 + Sync,
    room: u64,
) -> Result<Option<SeedHits>, SearchError> {
    let limit = room.saturating_sub(8) / (4 * size_of::<(u64, StoredSeed)>() as u64 + 4);
    let used = AtomicU64::new(0);
    let chunks = sketch_chunks(file, items, rayon::current_num_threads(), &key)
        .into_par_iter()
        .map(|chunk| {
            let mut found = Vec::new();
            let mut previous = None;
            let mut keys = Vec::with_capacity(CHUNK_SEEDS);
            for piece in chunk.chunks(CHUNK_SEEDS) {
                if used.load(Ordering::Relaxed) > limit {
                    return Ok(None);
                }
                keys.clear();
                for value in piece.iter().map(&key) {
                    if previous != Some(value) {
                        keys.push(value);
                        previous = Some(value);
                    }
                }
                let stored = file.find_seeds(&keys)?;
                let count = stored.iter().flatten().count() as u64;
                if used.fetch_add(count, Ordering::Relaxed) + count > limit {
                    return Ok(None);
                }
                if found.is_empty() {
                    found.reserve_exact(count as usize);
                }
                found.extend(
                    keys.iter()
                        .copied()
                        .zip(stored)
                        .filter_map(|(k, s)| Some((k, s?))),
                );
            }
            Ok(Some(found))
        })
        .collect::<Result<Option<Vec<_>>, SearchError>>()?;
    Ok(chunks.map(|chunks| chunks.concat()))
}

fn sketch_chunks<'a, T>(
    file: &SeedFile,
    mut keys: &'a [T],
    threads: usize,
    key: impl Fn(&T) -> u64,
) -> Vec<&'a [T]> {
    let target = (keys.len() / (threads * 4)).max(128);
    let mut chunks = Vec::new();
    while keys.len() > target {
        let page = file.sketch_page(key(&keys[target - 1]));
        let extra = keys[target..].partition_point(|item| file.sketch_page(key(item)) == page);
        let (current, rest) = keys.split_at(target + extra);
        chunks.push(current);
        keys = rest;
    }
    if !keys.is_empty() {
        chunks.push(keys);
    }
    chunks
}

/// As `held_seeds_filtered`, for the seed keys of `lookups` (ascending by seed key) not yet
/// screened. Each parallel chunk screens its distinct keys by the overflow filter of `seed_file`
/// and looks them up. Equal keys share a page and stay in the same chunk.
pub(crate) fn held_seeds_sorted(
    seed_file: &SeedFile,
    lookups: &[(u64, u32)],
) -> Result<Vec<(u64, StoredSeed)>, SearchError> {
    find_held::<true>(seed_file, lookups)
}

fn find_held<const SCREEN: bool>(
    seed_file: &SeedFile,
    lookups: &[(u64, u32)],
) -> Result<Vec<(u64, StoredSeed)>, SearchError> {
    let threads = rayon::current_num_threads();
    let held = sketch_chunks(seed_file, lookups, threads, |pair| pair.0)
        .into_par_iter()
        // A single page can own millions of lookups. Bound each worker's scratch space.
        .flat_map_iter(|chunk| {
            let mut previous = None;
            chunk.chunks(CHUNK_SEEDS).map(move |piece| {
                let before = previous;
                previous = piece.last().map(|item| item.0);
                (before, piece)
            })
        })
        .map(|(before, piece)| {
            let mut keys: Vec<u64> = Vec::with_capacity(piece.len());
            for &(key, _) in piece {
                if before != Some(key) && keys.last() != Some(&key) {
                    keys.push(key);
                }
            }
            if SCREEN
                && piece
                    .last()
                    .is_some_and(|&(key, _)| seed_file.widths().is_overflow(key))
            {
                screen_keys(seed_file, &mut keys, |&key| key);
            }
            read_held(seed_file, &keys, keys.iter().copied())
        })
        .collect::<Result<Vec<_>, SearchError>>()?;
    Ok(held.concat())
}

fn read_held<T>(
    seed_file: &SeedFile,
    keys: &[u64],
    labels: impl Iterator<Item = T>,
) -> Result<Vec<(T, StoredSeed)>, SearchError> {
    let stored = seed_file.find_seeds(keys)?;
    Ok(labels
        .zip(stored)
        .filter_map(|(label, stored)| Some((label, stored?)))
        .collect())
}

/// Splits the found seeds into those to expand, rarest first, and the frequent ones: those held
/// by more entries than the frequent-seed limit, and those over the memory limit of seed hits.
fn split_frequent(
    mut found: Vec<FoundSeed>,
    limits: SketchLimits,
) -> (Vec<FoundSeed>, Vec<FoundSeed>) {
    found.sort_unstable_by_key(|found| (found.entries, found.seed));
    let mut seed_hits = 0u64;
    let fits = found
        .iter()
        .take_while(|found| {
            seed_hits += found.entries;
            found.entries <= limits.frequent_seed_entries && seed_hits <= limits.max_seed_hits
        })
        .count();
    let frequent = found.split_off(fits);
    (found, frequent)
}

/// What stage 1 knows of the frequent seeds for every entry.
struct Frequent {
    /// For each entry, the index in `held_starts` of the query starts of the frequent seeds
    /// whose color sets hold it, or `NOT_HELD`.
    held: Vec<u32>,
    /// The distinct lists of query starts that entries hold, each ascending without repeats.
    held_starts: Vec<Vec<u32>>,
}

/// The `held` value of an entry that no frequent color set holds.
const NOT_HELD: u32 = u32::MAX;

impl Frequent {
    fn is_empty(&self) -> bool {
        self.held.is_empty()
    }

    fn holds(&self, entry: u32) -> bool {
        self.held
            .get(entry as usize)
            .is_some_and(|&held| held != NOT_HELD)
    }

    /// The query starts of the frequent seeds that hold `entry`.
    fn starts(&self, entry: u32) -> &[u32] {
        self.held
            .get(entry as usize)
            .and_then(|&held| self.held_starts.get(held as usize))
            .map_or(&[], Vec::as_slice)
    }
}

/// For each entry, the query starts of the frequent seeds whose color sets hold it. Each distinct
/// color set is read once, and a query start that several frequent seeds share is listed once.
fn frequent_starts(
    color_sets: &ColorSets,
    frequent: &[FoundSeed],
    query: &QueryKmers,
    entries: u32,
) -> (Vec<u32>, Vec<Vec<u32>>) {
    if frequent.is_empty() {
        return (Vec::new(), Vec::new());
    }
    let mut by_color_set: Vec<(ColorSetId, u32)> = frequent
        .iter()
        .map(|found| (found.color_set, found.seed))
        .collect();
    by_color_set.sort_unstable();
    if by_color_set[0].0 == by_color_set[by_color_set.len() - 1].0 {
        let seeds: Vec<u32> = by_color_set.iter().map(|&(_, seed)| seed).collect();
        let starts = query.sorted_positions(&seeds);
        let mut held = vec![NOT_HELD; entries as usize];
        for &entry in color_sets.entries(by_color_set[0].0).into_iter().flatten() {
            if let Some(slot) = held.get_mut(entry as usize) {
                *slot = 0;
            }
        }
        return (held, vec![starts]);
    }
    let mut sets: Vec<Vec<u32>> = vec![Vec::new(); entries as usize];
    let mut starts_of_set: Vec<Vec<u32>> = Vec::new();
    for (index, group) in by_color_set.chunk_by(|a, b| a.0 == b.0).enumerate() {
        let seeds: Vec<u32> = group.iter().map(|&(_, seed)| seed).collect();
        starts_of_set.push(query.sorted_positions(&seeds));
        for &entry in color_sets.entries(group[0].0).into_iter().flatten() {
            if let Some(held) = sets.get_mut(entry as usize) {
                held.push(index as u32);
            }
        }
    }
    let mut ids: FastMap<Vec<u32>, u32> = FastMap::default();
    let mut held_starts: Vec<Vec<u32>> = Vec::new();
    let held = sets
        .into_iter()
        .map(|members| {
            if members.is_empty() {
                return NOT_HELD;
            }
            *ids.entry(members).or_insert_with_key(|members| {
                let mut starts: Vec<u32> = (members.iter())
                    .flat_map(|&member| starts_of_set[member as usize].iter().copied())
                    .collect();
                starts.sort_unstable();
                starts.dedup();
                held_starts.push(starts);
                held_starts.len() as u32 - 1
            })
        })
        .collect();
    (held, held_starts)
}

/// Expanded seed hits grouped in ascending `(entry, seed)` order.
enum ExpandedHits {
    /// Per-entry CSR (`offsets[e]..offsets[e + 1]` holds strictly ascending seed indices).
    Csr { offsets: Vec<u32>, seeds: Vec<u32> },
    /// Sorted `(entry, seed)` tuple list fallback when `entries` is huge relative to hits.
    Pairs(Vec<(u32, u32)>),
}

impl ExpandedHits {
    fn len(&self) -> usize {
        match self {
            Self::Csr { seeds, .. } => seeds.len(),
            Self::Pairs(pairs) => pairs.len(),
        }
    }

    fn seeded_count(&self) -> u64 {
        match self {
            Self::Csr { offsets, .. } => {
                offsets.windows(2).filter(|pair| pair[0] < pair[1]).count() as u64
            }
            Self::Pairs(pairs) => pairs.chunk_by(|a, b| a.0 == b.0).count() as u64,
        }
    }
}

/// Expands the color sets of `seeds` into ascending per-entry seed lists, using O(H) CSR prefix
/// counting when `entries` is bounded and falling back to tuple sorting otherwise.
fn expand(
    color_sets: &ColorSets,
    seeds: &[FoundSeed],
    entries: u32,
    control: SearchControl<'_>,
) -> Result<ExpandedHits, SearchError> {
    let total_hits: u64 = seeds.iter().map(|found| found.entries).sum();
    let use_csr = entries > 0
        && entries <= 4_000_000
        && total_hits >= 4_096
        && total_hits <= u64::from(u32::MAX)
        && (entries <= 65_536 || total_hits >= u64::from(entries) / 4);
    if use_csr
        && let Some((offsets, csr_seeds)) =
            expand_csr(color_sets, seeds, entries as usize, control)?
    {
        return Ok(ExpandedHits::Csr {
            offsets,
            seeds: csr_seeds,
        });
    }
    expand_pairs(color_sets, seeds, control).map(ExpandedHits::Pairs)
}

type CsrHits = (Vec<u32>, Vec<u32>);

/// Two-pass O(H) per-entry CSR expansion preserving exact ascending seed order per entry.
fn expand_csr(
    color_sets: &ColorSets,
    seeds: &[FoundSeed],
    entries: usize,
    control: SearchControl<'_>,
) -> Result<Option<CsrHits>, SearchError> {
    let mut by_seed: Vec<(u32, ColorSetId)> = seeds
        .iter()
        .map(|found| (found.seed, found.color_set))
        .collect();
    if by_seed.len() >= 4_096 && rayon::current_thread_index().is_some() {
        by_seed.par_sort_unstable_by_key(|&(seed, _)| seed);
    } else {
        by_seed.sort_unstable_by_key(|&(seed, _)| seed);
    }
    let mut counts = vec![0u32; entries];
    let mut total = 0usize;
    for chunk in by_seed.chunks(CHUNK_SEEDS) {
        control.check()?;
        for &(_, color_set) in chunk {
            let Some(members) = color_sets.entries(color_set) else {
                continue;
            };
            for &entry in members {
                let Some(slot) = counts.get_mut(entry as usize) else {
                    return Ok(None);
                };
                *slot = slot.saturating_add(1);
                total += 1;
            }
        }
    }
    if total > u32::MAX as usize {
        return Ok(None);
    }
    let mut offsets = Vec::with_capacity(entries + 1);
    let mut acc = 0u32;
    offsets.push(0);
    for count in &counts {
        acc += *count;
        offsets.push(acc);
    }
    let mut cursor = offsets[..entries].to_vec();
    let mut out = vec![0u32; total];
    for chunk in by_seed.chunks(CHUNK_SEEDS) {
        control.check()?;
        for &(seed, color_set) in chunk {
            let Some(members) = color_sets.entries(color_set) else {
                continue;
            };
            for &entry in members {
                let slot = &mut cursor[entry as usize];
                out[*slot as usize] = seed;
                *slot += 1;
            }
        }
    }
    Ok(Some((offsets, out)))
}

/// Tuple-sort fallback for sparse shards where `entries` greatly exceeds `total_hits`.
fn expand_pairs(
    color_sets: &ColorSets,
    seeds: &[FoundSeed],
    control: SearchControl<'_>,
) -> Result<Vec<(u32, u32)>, SearchError> {
    let chunks = seeds
        .par_chunks(CHUNK_SEEDS)
        .map(|seeds| {
            control.check()?;
            let count = seeds.iter().map(|found| found.entries as usize).sum();
            let mut hits = Vec::with_capacity(count);
            for found in seeds {
                if let Some(entries) = color_sets.entries(found.color_set) {
                    hits.extend(entries.iter().map(|&entry| (entry, found.seed)));
                }
            }
            Ok(hits)
        })
        .collect::<Result<Vec<_>, SearchError>>()?;
    let mut hits = chunks.concat();
    hits.par_sort_unstable();
    Ok(hits)
}

/// The candidate entry for one seeded entry's ascending seed slice from CSR expansion.
fn possible_seeded_seeds(
    entry: u32,
    seeds: &[u32],
    query: &QueryKmers,
    bound: &CoverageBound,
    frequent: &Frequent,
    positions: &mut Vec<u32>,
) -> Option<(PossibleEntry, u64)> {
    positions.clear();
    for &seed in seeds {
        positions.extend_from_slice(query.positions(seed));
    }
    if frequent.holds(entry) {
        positions.extend_from_slice(frequent.starts(entry));
    }
    positions.sort_unstable();
    positions.dedup();
    let hit_starts = positions.len() as u64;
    let coverage_bound = bound.bound(positions);
    if !bound.keeps(coverage_bound) {
        return None;
    }
    let candidate = PossibleEntry {
        entry,
        coverage_bound,
        containment_estimate: query.containment_estimate(hit_starts),
        seed_hits: seeds.to_vec(),
    };
    Some((candidate, hit_starts))
}

/// The candidate entry for one seeded entry's `(entry, seed)` slice and its distinct hit starts,
/// or `None` when its bound is too low. Reuses `positions` across entries on the same worker
/// thread and allocates `seed_hits` only for entries kept by the bound.
fn possible_seeded_entry(
    hits: &[(u32, u32)],
    query: &QueryKmers,
    bound: &CoverageBound,
    frequent: &Frequent,
    positions: &mut Vec<u32>,
) -> Option<(PossibleEntry, u64)> {
    let entry = hits[0].0;
    positions.clear();
    for &(_, seed) in hits {
        positions.extend_from_slice(query.positions(seed));
    }
    if frequent.holds(entry) {
        positions.extend_from_slice(frequent.starts(entry));
    }
    positions.sort_unstable();
    positions.dedup();
    let hit_starts = positions.len() as u64;
    let coverage_bound = bound.bound(positions);
    if !bound.keeps(coverage_bound) {
        return None;
    }
    let candidate = PossibleEntry {
        entry,
        coverage_bound,
        containment_estimate: query.containment_estimate(hit_starts),
        seed_hits: hits.iter().map(|&(_, seed)| seed).collect(),
    };
    Some((candidate, hit_starts))
}

#[cfg(test)]
mod tests {
    use super::super::seed_mismatches::LookupPlan;
    use super::*;
    use crate::seeds::Seeder;
    use crate::test_support::{gated_shard, random_bases, rng};

    #[test]
    fn chunks_preserve_pages() {
        let directory = tempfile::tempdir().unwrap();
        let entry = random_bases(&mut rng(734), 480_000);
        let shard = gated_shard(directory.path(), &[vec![entry.clone()]]);
        let file = shard.seed_file();
        let seeder = Seeder::new(shard.manifest().parameters.scheme).unwrap();
        let mut keys = Vec::new();
        seeder.seeds(&entry, |seed| keys.push(seed.hash));
        keys.sort_unstable();
        keys.dedup();
        let small: Vec<_> = keys
            .iter()
            .step_by(keys.len() / 1800)
            .take(1800)
            .copied()
            .collect();
        assert_eq!(small.len(), 1800);
        for (input, threads) in [(&keys, 2), (&small, 8)] {
            let chunks = sketch_chunks(file, input, threads, |&key| key);
            assert!(chunks.len() > 1);
            assert_eq!(chunks.concat(), *input);
            for pair in chunks.windows(2) {
                assert_ne!(
                    file.sketch_page(*pair[0].last().unwrap()),
                    file.sketch_page(pair[1][0])
                );
            }
        }
    }

    #[test]
    fn colors_stay_bounded() {
        let directory = tempfile::tempdir().unwrap();
        let entry = random_bases(&mut rng(436), 2_000);
        let entries = vec![vec![entry]; 24];
        let shard = gated_shard(directory.path(), &entries);
        let file = shard.seed_file();
        let multi = ColorSetId(entries.len() as u32);
        let ids = [ColorSetId(0), multi];
        let small = ColorCache::new(2 * size_of::<ColorSlot>() as u64).unwrap();
        let cache = ColorCache::new(1024).unwrap();
        assert!(!cache.populated());
        let first = cache.read(file, &ids).unwrap();
        let after = cache.remaining.load(Ordering::Relaxed);
        assert_eq!(cache.get(multi).unwrap().len(), entries.len());
        let second = cache.read(file, &ids).unwrap();
        assert_eq!(cache.remaining.load(Ordering::Relaxed), after);
        let uncached = small.read(file, &ids).unwrap();
        assert!(!small.populated());
        for id in ids {
            assert_eq!(first.entries(id), second.entries(id));
            assert_eq!(first.entries(id), uncached.entries(id));
        }
    }

    #[test]
    fn known_seeds_merge() {
        let directory = tempfile::tempdir().unwrap();
        let entry = random_bases(&mut rng(0x700), 12_000);
        let shard = gated_shard(directory.path(), &[vec![entry.clone()]]);
        let file = shard.seed_file();
        let seeder = Seeder::new(shard.manifest().parameters.scheme).unwrap();
        let query = QueryKmers::new(&seeder, &entry, false);
        let stop = std::sync::atomic::AtomicBool::new(false);
        let control = SearchControl {
            deadline: None,
            stop: &stop,
        };
        let expected = find_query_seeds(file, &query, control).unwrap();
        assert!(expected.len() > 10);
        for stride in [1, 2, 9] {
            let known: Vec<_> = expected
                .entries()
                .iter()
                .step_by(stride)
                .map(|&(seed, stored)| (query.distinct()[seed as usize].hash, stored))
                .collect();
            let found = find_known_seeds(file, &query, &known, None, control).unwrap();
            assert_eq!(found.entries(), expected.entries());
        }
    }

    /// Lookups whose seed key repeats over a chunk boundary, or fills a whole chunk, give each
    /// held key once, ascending, as screening and sorting the keys anew does.
    #[test]
    fn repeats_span_chunks() {
        let directory = tempfile::tempdir().unwrap();
        let entry = random_bases(&mut rng(21), 3_000);
        let shard = gated_shard(directory.path(), &[vec![entry.clone()]]);
        let file = shard.seed_file();
        let seeder = Seeder::new(shard.manifest().parameters.scheme).unwrap();
        let (mut all, _, _) = QueryKmers::all_lookups(&seeder, &entry, false, &LookupPlan::full(1));
        all.sort_unstable_by_key(|&(key, _)| key);
        let screened = |lookups: &[(u64, u32)]| {
            let keys = lookups.iter().map(|&(key, _)| key);
            keys.filter(|&key| file.may_hold_key(key)).collect()
        };
        let held = held_seeds_filtered(file, screened(&all)).unwrap();
        let hits: Vec<_> = held.iter().map(|item| item.0).collect();
        let cost = 4 * size_of::<(u64, StoredSeed)>() as u64 + 4;
        let limit = hits.len() as u64 * cost + 8;
        assert!(hits.len() > 1);
        assert!(
            held_within(file, &hits, |&key| key, limit - 1)
                .unwrap()
                .is_none()
        );
        assert_eq!(
            held_within(file, &hits, |&key| key, limit)
                .unwrap()
                .unwrap(),
            held
        );
        let split = all.partition_point(|&(key, _)| !file.widths().is_overflow(key));
        assert!(split > CHUNK_SEEDS);
        assert_eq!(
            find_held::<true>(file, &all[..split]).unwrap(),
            held_seeds_filtered(file, screened(&all[..split])).unwrap()
        );
        let is_held = |key| held.binary_search_by_key(&key, |&(held, _)| held).is_ok();
        // A held lookup from the chunk boundary on, moved to just before it.
        let at = (CHUNK_SEEDS..all.len())
            .find(|&at| is_held(all[at].0))
            .unwrap();
        let key = all[at].0;
        for copies in [3, CHUNK_SEEDS + 2] {
            let mut lookups = all[at + 2 - CHUNK_SEEDS..].to_vec();
            let repeat = std::iter::repeat_n(lookups[CHUNK_SEEDS - 2], copies);
            lookups.splice(CHUNK_SEEDS - 1..CHUNK_SEEDS - 1, repeat);
            let found = held_seeds_sorted(file, &lookups).unwrap();
            let expected = held_seeds_filtered(file, screened(&lookups)).unwrap();
            assert_eq!(found, expected);
            assert!(found.is_sorted_by(|one, two| one.0 < two.0));
            assert_eq!(found.iter().filter(|found| found.0 == key).count(), 1);
        }
    }

    #[test]
    fn csr_expand_parity() {
        let directory = tempfile::tempdir().unwrap();
        let mut random = rng(0xc52_e1a4);
        let shared = random_bases(&mut random, 12_000);
        let entries: Vec<Vec<Vec<u8>>> = (0..12)
            .map(|i| {
                let mut seq = shared.clone();
                seq.extend_from_slice(&random_bases(&mut random, 4_000 + i * 37));
                vec![seq]
            })
            .collect();
        let shard = gated_shard(directory.path(), &entries);
        let file = shard.seed_file();
        let seeder = Seeder::new(shard.manifest().parameters.scheme).unwrap();
        let kmers = QueryKmers::new(&seeder, &shared, false);
        let found = find_query_seeds(file, &kmers, crate::test_support::no_stop()).unwrap();
        let expanded: Vec<FoundSeed> = found
            .seeds
            .iter()
            .rev()
            .map(|&(seed, stored)| FoundSeed {
                seed,
                color_set: stored.color_set,
                entries: found
                    .color_sets
                    .entries(stored.color_set)
                    .map_or(0, <[u32]>::len) as u64,
            })
            .collect();
        let (offsets, csr_seeds) = expand_csr(
            &found.color_sets,
            &expanded,
            file.entry_count() as usize,
            crate::test_support::no_stop(),
        )
        .unwrap()
        .unwrap();
        let pairs =
            expand_pairs(&found.color_sets, &expanded, crate::test_support::no_stop()).unwrap();
        let mut flat = Vec::with_capacity(csr_seeds.len());
        for (entry, pair) in offsets.windows(2).enumerate() {
            for &seed in &csr_seeds[pair[0] as usize..pair[1] as usize] {
                flat.push((entry as u32, seed));
            }
        }
        assert_eq!(flat, pairs);
    }
}
