//! Stage 1 of the screen: which entries share enough seeds with which contigs of a batch.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::ScreenError;
use super::batch::Batch;
use super::key_filter::KeyFilter;
use crate::FastMap;
use crate::index::{ColorSets, SeedFile, StoredSeed};
use crate::search::SearchControl;
use crate::search::{FoundSeeds, QueryKmers};
use crate::seeds::{BlockScan, HASH_BATCH, Seeder};
use rayon::prelude::*;

/// The part of the expected seeds that a contig or a set of contigs must share with an entry to
/// go on: seeds spread unevenly, some differences are insertions, and a contig may end inside a
/// bin.
pub(super) const SEEDS_PART: f64 = 0.6;

/// With a closest margin, a piece is kept only for the entries that share at least the seeds that
/// an entry at the margin from its best one would, less this part and three standard deviations
/// of the count.
const CLOSE_SLACK: f64 = 0.075;

/// The seeds a stretch of `bases` bases shares with an entry at `identity`: the seed density
/// times the chance that a k-mer has no difference.
pub(super) fn expected_seeds(seeder: &Seeder, bases: f64, identity: f64) -> f64 {
    bases * seeder.density() * identity.powi(i32::from(seeder.scheme().k))
}

/// A distinct k-mer of one piece of a batch that the sketch part holds.
#[derive(Clone, Copy, Debug)]
pub(super) struct PieceSeed {
    pub hash: u64,
    pub piece: u32,
    /// Dense ordinal assigned in ascending `hash` order during the first sorted survey pass.
    pub ordinal: u32,
    pub stored: StoredSeed,
}

/// An entry that a piece of a batch counts for, with the seeds they share.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(super) struct Surveyed {
    pub entry: u32,
    /// The piece of the batch.
    pub piece: u32,
    /// The contig of the assembly.
    pub contig: u32,
    pub seeds: u64,
}

/// The limits of the survey.
#[derive(Clone, Copy, Debug)]
pub(super) struct SurveyLimits {
    /// The identity at which seeds are counted: the least that is asked for.
    pub identity: f64,
    /// The share of a contig that must align to an entry for the contig to count.
    pub min_contig_coverage: f64,
    pub closest_margin: Option<f64>,
}

/// Hashes the k-mers of each piece of a batch and looks up in the sketch part those that `filter`
/// may hold. Returns the distinct k-mers that it holds, sorted by piece and then color set, and
/// their color sets.
pub(super) fn found_seeds(
    seed_file: &SeedFile,
    filter: &KeyFilter,
    seeder: &Seeder,
    batch: &Batch,
    control: SearchControl<'_>,
) -> Result<(Vec<PieceSeed>, ColorSets), ScreenError> {
    let min_len = (batch.pieces.len() / (4 * rayon::current_num_threads())).max(4);
    let chunks = batch
        .pieces
        .par_iter()
        .enumerate()
        .with_min_len(min_len)
        .try_fold(
            || (BlockScan::new(seeder.scheme()), Vec::new(), Vec::new()),
            |(mut scan, mut keys, mut pairs), (index, piece)| {
                control.check()?;
                keys.clear();
                let bases = &batch.bases[piece.start as usize..piece.end() as usize];
                screen_keys(seed_file, filter, seeder, bases, &mut scan, &mut keys);
                pairs.extend(keys.iter().map(|&hash| (hash, index as u32)));
                Ok::<_, ScreenError>((scan, keys, pairs))
            },
        )
        .map(|result| result.map(|(_, _, pairs)| pairs))
        .collect::<Result<Vec<_>, ScreenError>>()?;
    control.check()?;
    let mut pieces = if chunks.len() == 1 {
        chunks.into_iter().next().unwrap()
    } else {
        let total: usize = chunks.iter().map(Vec::len).sum();
        let mut combined = Vec::with_capacity(total);
        for chunk in chunks {
            combined.extend(chunk);
        }
        combined
    };
    if pieces.len() > 4096 && rayon::current_thread_index().is_some() {
        pieces.par_sort_unstable();
    } else {
        pieces.sort_unstable();
    }
    pieces.dedup();
    let groups = || pieces.chunk_by(|a, b| a.0 == b.0);
    let keys: Vec<_> = groups().map(|same| same[0].0).collect();
    let stored = seed_file.find_seeds(&keys)?;
    let mut found = Vec::new();
    let mut ordinal = 0u32;
    for (same, stored) in groups().zip(stored) {
        if let Some(stored) = stored {
            let ord = ordinal;
            ordinal += 1;
            found.extend(same.iter().map(|&(hash, piece)| PieceSeed {
                hash,
                piece,
                ordinal: ord,
                stored,
            }));
        }
    }
    let order = |seed: &PieceSeed| (seed.piece, seed.stored.color_set.0, seed.hash);
    if found.len() > 4096 && rayon::current_thread_index().is_some() {
        found.par_sort_unstable_by_key(order);
    } else {
        found.sort_unstable_by_key(order);
    }
    let color_sets = seed_file.read_color_sets(found.iter().map(|seed| seed.stored.color_set))?;
    Ok((found, color_sets))
}

// Keep probe scratch out of Rayon's recursive producer frames.
#[inline(never)]
pub(super) fn screen_keys(
    file: &SeedFile,
    filter: &KeyFilter,
    seeder: &Seeder,
    bases: &[u8],
    scan: &mut BlockScan,
    keys: &mut Vec<u64>,
) {
    let widths = file.widths();
    if widths.overflow == 0 {
        return filter.screen_endpoints(seeder, bases, scan, keys);
    }
    let overflow = file.overflow_filter();
    let mut main = vec![0; HASH_BATCH];
    if overflow.blocks().is_empty() {
        let mut count = 0;
        seeder.gated_main(bases, |key| {
            main[count] = key;
            count += 1;
            if count == HASH_BATCH {
                filter.probe_main(&main, keys);
                count = 0;
            }
        });
        return filter.probe_main(&main[..count], keys);
    }
    seeder.query_key_batches::<HASH_BATCH>(bases, |chunk| {
        let mut count = 0;
        let mut ring = [(0, None); 32];
        let mut slot = 0;
        for &key in chunk {
            if widths.is_overflow(key) {
                let (old, probe) = ring[slot];
                ring[slot] = (key, overflow.prefetch(widths.payload(key)));
                slot = (slot + 1) & 31;
                if overflow.allows(probe) {
                    keys.push(old);
                }
            } else {
                main[count] = key;
                count += 1;
            }
        }
        for (key, probe) in ring {
            if overflow.allows(probe) {
                keys.push(key);
            }
        }
        filter.probe_main(&main[..count], keys);
    });
}

/// The entries that each piece of the batch counts for. A piece counts for an entry only when it
/// shares enough seeds for the share that the contig rule requires, so a contig that shares a
/// gene with many entries counts for none of them.
pub(super) fn survey(
    seeder: &Seeder,
    batch: &Batch,
    (found, color_sets): &(Vec<PieceSeed>, ColorSets),
    limits: SurveyLimits,
    control: SearchControl<'_>,
) -> Result<Vec<Surveyed>, ScreenError> {
    let pieces: Vec<&[PieceSeed]> = found.chunk_by(|a, b| a.piece == b.piece).collect();
    let surveyed = pieces
        .into_par_iter()
        .map(|found| {
            control.check()?;
            let piece = found[0].piece;
            let shared = shared_seeds(color_sets, found);
            let length = batch.pieces[piece as usize].length as f64;
            let counted = counted_entries(seeder, shared, length, limits);
            let contig = batch.pieces[piece as usize].contig;
            Ok(counted
                .into_iter()
                .map(|(entry, seeds)| Surveyed {
                    entry,
                    piece,
                    contig,
                    seeds,
                })
                .collect::<Vec<_>>())
        })
        .collect::<Result<Vec<_>, ScreenError>>()?;
    Ok(surveyed.concat())
}

/// The seeds of one piece that each entry holds, by the color sets of the stored seeds. Their
/// keys are exact codes of their k-mers, so no seed hit is false.
fn shared_seeds(color_sets: &ColorSets, found: &[PieceSeed]) -> FastMap<u32, u64> {
    let mut shared: FastMap<u32, u64> = FastMap::default();
    for same in found.chunk_by(|a, b| a.stored.color_set == b.stored.color_set) {
        for &entry in color_sets
            .entries(same[0].stored.color_set)
            .unwrap_or_default()
        {
            *shared.entry(entry).or_default() += same.len() as u64;
        }
    }
    shared
}

/// The entries that a piece of `length` bases counts for, from the seeds it shares with each.
fn counted_entries(
    seeder: &Seeder,
    shared: FastMap<u32, u64>,
    length: f64,
    limits: SurveyLimits,
) -> Vec<(u32, u64)> {
    let needed =
        SEEDS_PART * limits.min_contig_coverage * expected_seeds(seeder, length, limits.identity);
    let mut counted: Vec<(u32, u64)> = shared
        .into_iter()
        .filter(|&(_, seeds)| seeds as f64 >= needed)
        .collect();
    if let Some(margin) = limits.closest_margin {
        // An entry that holds the piece several times (a multimer) shares more seeds with it, but
        // is not closer: count at most the seeds that the piece has.
        let cap = expected_seeds(seeder, length, 1.0);
        let capped = |seeds: u64| (seeds as f64).min(cap);
        let best = counted
            .iter()
            .map(|&(_, seeds)| capped(seeds))
            .fold(0.0, f64::max);
        // A difference of `margin` in identity spoils this share of the seeds.
        let ratio = expected_seeds(seeder, 1.0, 1.0 - margin) / expected_seeds(seeder, 1.0, 1.0);
        let floor = (ratio - CLOSE_SLACK).max(0.0) * best - 3.0 * best.sqrt();
        counted.retain(|&(_, seeds)| capped(seeds) >= floor);
    }
    counted.sort_unstable();
    counted
}

/// The seed hits (indices into `QueryKmers::distinct` of the batch) of each kept entry, from the
/// pieces it is kept for. `kept` maps an entry to its kept pieces, ascending.
pub(super) fn kept_seed_hits(
    mut resolved: Vec<(u32, u32, u32)>,
    found: &FoundSeeds,
    kept: &FastMap<u32, Vec<u32>>,
) -> Vec<(u32, Vec<u32>)> {
    if resolved.is_empty() || kept.is_empty() {
        return Vec::new();
    }
    let color_sets = &found.color_sets;
    if resolved.len() >= 4_096 && rayon::current_thread_index().is_some() {
        resolved.par_sort_unstable_by_key(|&(cs, piece, _)| (cs, piece));
    } else {
        resolved.sort_unstable_by_key(|&(cs, piece, _)| (cs, piece));
    }

    let groups: Vec<&[(u32, u32, u32)]> = resolved.chunk_by(|a, b| a.0 == b.0).collect();
    let accumulate_group = |map: &mut FastMap<u32, Vec<u32>>, same: &[(u32, u32, u32)]| {
        let color_set = crate::index::ColorSetId(same[0].0);
        let Some(entries) = color_sets.entries(color_set) else {
            return;
        };
        for &entry in entries {
            let Some(pieces) = kept.get(&entry) else {
                continue;
            };
            if pieces.len() == 1 {
                let target = pieces[0];
                let lo = same.partition_point(|&(_, piece, _)| piece < target);
                let hi = lo + same[lo..].partition_point(|&(_, piece, _)| piece == target);
                if lo < hi {
                    let list = map.entry(entry).or_default();
                    list.extend(same[lo..hi].iter().map(|&(_, _, idx)| idx));
                }
            } else {
                for &(_, piece, idx) in same {
                    let matched = if pieces.len() <= 8 {
                        pieces.contains(&piece)
                    } else {
                        pieces.binary_search(&piece).is_ok()
                    };
                    if matched {
                        map.entry(entry).or_default().push(idx);
                    }
                }
            }
        }
    };

    let parallel = rayon::current_thread_index().is_some();
    let seed_hits: FastMap<u32, Vec<u32>> = if groups.len() >= 64 && parallel {
        groups
            .into_par_iter()
            .fold(FastMap::default, |mut local, same| {
                accumulate_group(&mut local, same);
                local
            })
            .reduce(FastMap::default, |mut a, mut b| {
                if a.len() < b.len() {
                    std::mem::swap(&mut a, &mut b);
                }
                for (entry, seeds) in b {
                    a.entry(entry).or_default().extend(seeds);
                }
                a
            })
    } else {
        let mut map = FastMap::default();
        for same in groups {
            accumulate_group(&mut map, same);
        }
        map
    };

    let mut seed_hits: Vec<(u32, Vec<u32>)> = seed_hits
        .into_iter()
        .filter(|(_, seeds)| !seeds.is_empty())
        .collect();
    if seed_hits.len() >= 64 && parallel {
        seed_hits.par_iter_mut().for_each(|(_, seeds)| {
            seeds.sort_unstable();
            seeds.dedup();
        });
    } else {
        for (_, seeds) in &mut seed_hits {
            seeds.sort_unstable();
            seeds.dedup();
        }
    }
    seed_hits.sort_unstable_by_key(|(entry, _)| *entry);
    seed_hits
}

/// The found seeds of a batch as stage 2 takes them, built in O(N) via dense prefix-rank
/// mapping over survey ordinals instead of re-sorting and binary-searching hashes.
pub(super) fn query_seeds(
    batch_len: usize,
    found: &[PieceSeed],
    color_sets: ColorSets,
) -> (QueryKmers, Vec<(u32, u32, u32)>, FoundSeeds) {
    if found.is_empty() {
        return (
            QueryKmers::surveyed_sorted(batch_len, Vec::new()),
            Vec::new(),
            FoundSeeds::new(Vec::new(), color_sets),
        );
    }
    let max_ord = found.iter().map(|s| s.ordinal as usize).max().unwrap_or(0);
    let n_ord = max_ord + 1;
    // Use dense O(N) prefix-rank mapping whenever the surviving ordinal span is compact.
    if n_ord <= found.len().saturating_mul(8).saturating_add(4_096) {
        let mut slot = vec![u32::MAX; n_ord];
        let mut distinct = 0usize;
        for (idx, seed) in found.iter().enumerate() {
            let entry = &mut slot[seed.ordinal as usize];
            if *entry == u32::MAX {
                *entry = idx as u32;
                distinct += 1;
            }
        }
        let mut keys = Vec::with_capacity(distinct);
        let mut seeds = Vec::with_capacity(distinct);
        let mut dense = 0u32;
        for entry in &mut slot {
            if *entry != u32::MAX {
                let first = found[*entry as usize];
                keys.push(first.hash);
                seeds.push((dense, first.stored));
                *entry = dense;
                dense += 1;
            }
        }
        let resolved: Vec<_> = found
            .iter()
            .map(|seed| {
                (
                    seed.stored.color_set.0,
                    seed.piece,
                    slot[seed.ordinal as usize],
                )
            })
            .collect();
        return (
            QueryKmers::surveyed_sorted(batch_len, keys),
            resolved,
            FoundSeeds::new(seeds, color_sets),
        );
    }
    // Sparse subset fallback: sort by survey ordinal (strictly preserves ascending hash order).
    let mut order: Vec<(u32, usize)> = found
        .iter()
        .enumerate()
        .map(|(i, s)| (s.ordinal, i))
        .collect();
    order.sort_unstable_by_key(|&(ord, _)| ord);
    let mut keys = Vec::new();
    let mut seeds = Vec::new();
    let mut resolved = vec![(0u32, 0u32, 0u32); found.len()];
    let mut prev_ord = u32::MAX;
    let mut dense = 0u32;
    for (ord, idx) in order {
        let seed = found[idx];
        if ord != prev_ord {
            prev_ord = ord;
            dense = keys.len() as u32;
            keys.push(seed.hash);
            seeds.push((dense, seed.stored));
        }
        resolved[idx] = (seed.stored.color_set.0, seed.piece, dense);
    }
    (
        QueryKmers::surveyed_sorted(batch_len, keys),
        resolved,
        FoundSeeds::new(seeds, color_sets),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::index::ColorSetId;

    #[test]
    fn dense_ordinal_parity() {
        // Test both the compact dense path and the sparse fallback path against sort+bsearch.
        for &gap in &[1u32, 200] {
            let mut found = Vec::new();
            for i in 0..80u32 {
                let ord = i * gap;
                let hash = u64::from(ord) * 17 + 5;
                let stored = StoredSeed {
                    bucket: i % 3,
                    place: i,
                    color_set: ColorSetId(i % 7),
                    overflow: false,
                };
                for piece in [0u32, 2, 5] {
                    if (i + piece).is_multiple_of(2) {
                        found.push(PieceSeed {
                            hash,
                            piece,
                            ordinal: ord,
                            stored,
                        });
                    }
                }
            }
            // Re-order by (piece, color_set, hash) as `found_seeds` does.
            found.sort_unstable_by_key(|s| (s.piece, s.stored.color_set.0, s.hash));
            let (kmers, resolved, f_seeds) = query_seeds(1_000, &found, ColorSets::default());
            let exp_kmers = QueryKmers::surveyed(1_000, found.iter().map(|s| s.hash));
            assert_eq!(kmers.distinct(), exp_kmers.distinct(), "gap={gap}");
            let exp_resolved: Vec<_> = found
                .iter()
                .map(|s| {
                    let idx = exp_kmers
                        .distinct()
                        .binary_search_by_key(&s.hash, |k| k.hash)
                        .unwrap() as u32;
                    (s.stored.color_set.0, s.piece, idx)
                })
                .collect();
            assert_eq!(resolved, exp_resolved, "gap={gap}");
            assert_eq!(f_seeds.len(), exp_kmers.distinct().len(), "gap={gap}");
        }
    }
}
