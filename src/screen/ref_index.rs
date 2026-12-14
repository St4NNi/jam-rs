//! Exact stride-four reference postings shared by screen batches.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::ScreenConfig;
use super::dedup::{
    AnchorBudget, AnchorCache, BudgetGuard, LocatedCandidate, WINDOW_ANCHOR_CAP, max_budget_anchors,
};
use crate::FastMap;
use crate::align::{Anchor, BatchKmers, Strand, strided_kmers};
use crate::index::Shard;
use crate::search::{AlignStageConfig, SearchControl, Stopped};
use rayon::prelude::*;

pub(super) struct RefIndex {
    first: Vec<u32>,
    keys: Directory,
    offsets: Vec<u32>,
    postings: Vec<(u32, u32)>,
}

impl RefIndex {
    pub(super) fn build(shard: &Shard, config: &ScreenConfig, free: u64) -> Option<Self> {
        let anchors = config.align.anchors;
        if config.survey_only
            || config.low_complexity_walks
            || anchors.a != 15
            || anchors.stride != 4
        {
            return None;
        }
        let entries = &shard.manifest().entries;
        let mut contigs = 0u64;
        let mut bases = 0u64;
        for entry in entries {
            contigs = contigs.checked_add(entry.contigs)?;
            bases = bases.checked_add(entry.bases)?;
        }
        let positions = bases / 4;
        let dense = positions >= 1 << 20;
        // Per position: temporary code, offset and two posting words. The small
        // directory uses open addressing. Also allow for parallel unpacking and headers.
        let directory = if dense { 192 << 20 } else { positions * 32 };
        let peak = (positions as u128 * 16 + directory as u128).max(bases as u128 * 3)
            + (u128::from(contigs) + entries.len() as u128) * 128;
        // A retry can claim the complete alignment allowance while the index stays live.
        let allowance = config.align.memory_budget;
        let budget = (allowance / 4)
            .min(free / 4)
            .min(free.saturating_sub(allowance))
            .min(2 << 30);
        if peak > u128::from(budget) || positions == 0 {
            return None;
        }
        let mut first = Vec::with_capacity(entries.len());
        let mut next = 0u32;
        for entry in entries {
            first.push(next);
            next += entry.contigs as u32;
        }
        let mut codes: Vec<_> = (0..entries.len())
            .into_par_iter()
            .map(|entry| {
                let packed = shard.packed(entry as u32).ok()?;
                let mut bases = Vec::new();
                let mut group = Vec::with_capacity(packed.contig_count());
                for contig in 0..packed.contig_count() {
                    let range = packed.contig_range(contig).ok()?;
                    packed.read_bases(range, &mut bases).ok()?;
                    let mut words = vec![u32::MAX; bases.len().saturating_sub(11) / 4];
                    strided_kmers(&bases, 15, 4, |pos, code| words[pos / 4] = code as u32);
                    group.push(words);
                }
                Some(group)
            })
            .collect::<Option<Vec<_>>>()?;
        let valid = codes
            .iter()
            .flatten()
            .flatten()
            .copied()
            .filter(|&key| key != u32::MAX);
        let (keys, count) = Directory::new(valid, dense);
        let mut offsets = vec![0u32; count + 1];
        for key in codes
            .iter_mut()
            .flatten()
            .flatten()
            .filter(|key| **key != u32::MAX)
        {
            let index = keys.get(*key)?;
            offsets[index] += 1;
            *key = index as u32;
        }
        let mut total = 0;
        for offset in &mut offsets {
            total += *offset;
            *offset = total;
        }
        // Fill from each end offset downwards, leaving the start offsets in place.
        let mut postings = vec![(0, 0); total as usize];
        for (contig, words) in codes.into_iter().flatten().enumerate() {
            for (pos, key) in words.into_iter().enumerate() {
                if key != u32::MAX {
                    let end = &mut offsets[key as usize];
                    *end -= 1;
                    postings[*end as usize] = (contig as u32, pos as u32 * 4);
                }
            }
        }
        Some(Self {
            first,
            keys,
            offsets,
            postings,
        })
    }

    pub(super) fn find_batch_anchors<'a>(
        &self,
        query: &BatchKmers,
        located: &[LocatedCandidate],
        config: &AlignStageConfig,
        budget: &'a AnchorBudget,
        control: SearchControl<'_>,
    ) -> Result<Option<BatchAnchors<'a>>, Stopped> {
        if !query.eligible() {
            return Ok(None);
        }
        let guard = BudgetGuard::new(budget);
        let mut active: FastMap<u32, Vec<Window>> = FastMap::default();
        let mut entries = Vec::new();
        let mut visits = 0usize;
        for (candidate, item) in located.iter().enumerate() {
            control.check()?;
            let base = self.first[item.located.entry as usize];
            for (slot, windows) in item.located.alignment_windows.iter().enumerate() {
                for (range, span) in windows.ranges.iter().enumerate() {
                    if span.start % 4 != 0 || span.end > u64::from(u32::MAX) {
                        continue;
                    }
                    // Covers both maps and their transient growth during collection.
                    if !guard.try_reserve(384) {
                        return Ok(None);
                    }
                    visits = visits.saturating_add((span.end - span.start) as usize);
                    active
                        .entry(base + windows.contig)
                        .or_default()
                        .push(Window {
                            start: span.start as u32,
                            end: span.end as u32,
                            index: entries.len(),
                        });
                    entries.push(((candidate, slot, range), Some(Vec::new())));
                }
            }
        }
        if entries.is_empty() {
            return Ok(None);
        }
        let cap = max_budget_anchors(config.chains.min_anchors, config.max_examined)
            .min(WINDOW_ANCHOR_CAP);
        // Extremely common words can cost more to expand than scanning the windows.
        let mut remaining = visits.max(1 << 20);
        for (i, (key, strand, query)) in query.positions().enumerate() {
            if i % 16384 == 0 {
                control.check()?;
            }
            let Some(id) = self.keys.get(key) else {
                continue;
            };
            let hits = &self.postings[self.offsets[id] as usize..self.offsets[id + 1] as usize];
            let Some(rest) = remaining.checked_sub(hits.len()) else {
                return Ok(None);
            };
            remaining = rest;
            for &(contig, pos) in hits {
                let Some(windows) = active.get(&contig) else {
                    continue;
                };
                for window in windows {
                    if pos < window.start || pos + 15 > window.end {
                        continue;
                    }
                    let list = &mut entries[window.index].1;
                    let Some(anchors) = list else { continue };
                    if anchors.len() >= cap {
                        *list = None;
                        continue;
                    }
                    if anchors.len() == anchors.capacity() {
                        let grow = anchors.len().max(4);
                        if !guard.try_reserve(grow * 2 * size_of::<Anchor>()) {
                            return Ok(None);
                        }
                        anchors.reserve_exact(grow);
                    }
                    anchors.push(Anchor {
                        strand,
                        query,
                        contig: match strand {
                            Strand::Forward => pos - window.start,
                            Strand::Reverse => window.end - pos - 15,
                        },
                    });
                }
            }
        }
        let entries = entries
            .into_iter()
            .filter_map(|(key, anchors)| {
                let mut anchors = anchors?;
                anchors.sort_unstable();
                Some((key, anchors))
            })
            .collect();
        Ok(Some(BatchAnchors {
            cache: AnchorCache { entries },
            guard,
        }))
    }
}

pub(super) struct BatchAnchors<'a> {
    pub cache: AnchorCache,
    pub guard: BudgetGuard<'a>,
}

struct Window {
    start: u32,
    end: u32,
    index: usize,
}

enum Directory {
    Small(FastMap<u32, u32>),
    Dense { bits: Vec<u64>, ranks: Vec<u32> },
}

impl Directory {
    fn new(keys: impl Iterator<Item = u32>, dense: bool) -> (Self, usize) {
        if !dense {
            let mut slots = FastMap::default();
            for key in keys {
                let next = slots.len() as u32;
                slots.entry(key).or_insert(next);
            }
            let count = slots.len();
            return (Self::Small(slots), count);
        }
        let mut bits = vec![0u64; 1 << 24];
        for key in keys {
            bits[(key >> 6) as usize] |= 1 << (key & 63);
        }
        Self::rank(bits)
    }

    fn rank(bits: Vec<u64>) -> (Self, usize) {
        let mut count = 0;
        let ranks = bits
            .iter()
            .map(|word| {
                let rank = count;
                count += word.count_ones();
                rank
            })
            .collect();
        (Self::Dense { bits, ranks }, count as usize)
    }

    fn get(&self, key: u32) -> Option<usize> {
        match self {
            Self::Small(slots) => slots.get(&key).map(|&id| id as usize),
            Self::Dense { bits, ranks } => {
                let word = (key >> 6) as usize;
                let bit = 1u64 << (key & 63);
                let present = bits[word];
                (present & bit != 0)
                    .then(|| (ranks[word] + (present & (bit - 1)).count_ones()) as usize)
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::align::{TableScratch, find_subslice_anchors};
    use crate::search::{ContigWindows, LocatedEntry, PreparedQuery};
    use crate::seeds::reverse_complement;
    use crate::test_support::{no_stop, random_bases, rng, test_shard};

    #[test]
    fn exact_word_ranks() {
        let (keys, count) = Directory::rank(vec![1 | 1 << 63, 0, 3]);
        assert_eq!(count, 4);
        for (rank, key) in [0, 63, 128, 129].into_iter().enumerate() {
            assert_eq!(keys.get(key), Some(rank));
        }
        assert_eq!(keys.get(64), None);
        assert_eq!(keys.get(130), None);
    }

    #[test]
    fn lazy_widening() {
        use super::super::dedup::build_shared_plan;
        use crate::search::{
            AlignStageWorkspace, EntryAnchors, EntryRequest, fragments_with_anchors,
        };
        let dir = tempfile::tempdir().unwrap();
        let mut bases = random_bases(&mut rng(217), 6000);
        bases[800..843].fill(b'N');
        let shard = test_shard(dir.path(), &[vec![bases.clone()]]);
        let config = ScreenConfig::default();
        let index = RefIndex::build(&shard, &config, 8 << 30).unwrap();
        let budget = AnchorBudget::default_shared();
        let mut scratch = TableScratch::default();
        for (end, minimum) in [(6000, 3), (3000, 3), (6000, 1)] {
            let mut config = config.clone();
            config.align.chains.min_anchors = minimum;
            let standard = PreparedQuery::build_into(
                &bases,
                false,
                &config.align,
                false,
                false,
                &mut TableScratch::default(),
            )
            .unwrap();
            let candidates = [LocatedCandidate {
                packed: shard.packed(0).unwrap(),
                located: LocatedEntry {
                    entry: 0,
                    coverage_bound: 0,
                    containment_estimate: 1.0,
                    alignment_windows: vec![ContigWindows {
                        contig: 0,
                        ranges: std::iter::once(0..end).collect(),
                    }],
                },
            }];
            let mut query =
                PreparedQuery::bases_only(&bases, &config.align, false, &mut scratch).unwrap();
            assert_eq!(query.table().silent_runs, standard.table().silent_runs);
            assert_eq!(
                query.table().max_occurrences(),
                standard.table().max_occurrences()
            );
            let batch = query.batch().unwrap();
            let hits = index
                .find_batch_anchors(batch, &candidates, &config.align, &budget, no_stop())
                .unwrap();
            let plan = build_shared_plan(
                &candidates,
                &query,
                &config.align,
                false,
                true,
                &budget,
                hits,
                no_stop(),
            )
            .unwrap();
            assert!(query.batch().is_some());
            let anchors = plan.window_anchors((0, 0, 0)).unwrap();
            assert!(!anchors.is_empty());
            let run = |query, hits| {
                let request = EntryRequest {
                    packed: &candidates[0].packed,
                    located: &candidates[0].located,
                    query,
                    config: &config.align,
                    rule: &config.rule,
                    workspace: &AlignStageWorkspace::default(),
                    control: no_stop(),
                };
                fragments_with_anchors(&request, hits, None).unwrap()
            };
            let found = run(
                &query,
                Some(EntryAnchors::Single {
                    contig: 0,
                    start: 0,
                    end,
                    anchors,
                }),
            );
            assert_eq!(found, run(&standard, None));
            assert_eq!(found.1.widenings > 0, end < 6000);
            assert_eq!(query.batch().is_some(), end == 6000);
            query.recycle(&mut scratch);
            drop(plan);
            assert_eq!(budget.used(), 0);
        }
    }

    #[test]
    fn indexed_anchors_exact() {
        let dir = tempfile::tempdir().unwrap();
        let unit = random_bases(&mut rng(41), 180);
        let repeat = b"ACGT".repeat(34);
        let mut query = [
            unit.clone(),
            vec![b'N'; 19],
            repeat.clone(),
            reverse_complement(&unit),
        ]
        .concat();
        query.extend_from_within(..100);
        let entries = vec![
            vec![unit, repeat],
            vec![reverse_complement(&query), query.clone()],
        ];
        let shard = test_shard(dir.path(), &entries);
        let mut config = ScreenConfig::default();
        assert!(RefIndex::build(&shard, &config, config.align.memory_budget).is_none());
        let index = RefIndex::build(&shard, &config, 8 << 30).unwrap();
        let candidates: Vec<_> = entries
            .iter()
            .enumerate()
            .map(|(entry, contigs)| LocatedCandidate {
                packed: shard.packed(entry as u32).unwrap(),
                located: LocatedEntry {
                    entry: entry as u32,
                    coverage_bound: 0,
                    containment_estimate: 0.0,
                    alignment_windows: contigs
                        .iter()
                        .enumerate()
                        .map(|(contig, bases)| ContigWindows {
                            contig: contig as u32,
                            ranges: vec![0..14, 16..31, 33..59, 64..bases.len() as u64],
                        })
                        .collect(),
                },
            })
            .collect();
        let budget = AnchorBudget::new(1 << 20);
        for entropy in [0.0, 1.0, 1.9] {
            config.align.anchors.min_entropy = entropy;
            let batch = BatchKmers::scan(
                &query,
                config.align.anchors,
                config.align.chains,
                false,
                &mut TableScratch::default(),
            )
            .unwrap();
            let prepared =
                PreparedQuery::new_for_walks(&query, false, &config.align, false).unwrap();
            let tight = AnchorBudget::new(512);
            assert!(
                index
                    .find_batch_anchors(&batch, &candidates, &config.align, &tight, no_stop())
                    .unwrap()
                    .is_none()
            );
            assert_eq!(tight.used(), 0);
            let found = index
                .find_batch_anchors(&batch, &candidates, &config.align, &budget, no_stop())
                .unwrap()
                .unwrap();
            assert!(budget.used() > 0);
            let mut total = 0;
            for (candidate, item) in candidates.iter().enumerate() {
                for (slot, windows) in item.located.alignment_windows.iter().enumerate() {
                    for (range, span) in windows.ranges.iter().enumerate() {
                        let got = found.cache.get(&(candidate, slot, range));
                        if span.start % 4 != 0 {
                            assert!(got.is_none());
                            continue;
                        }
                        let mut bases = Vec::new();
                        item.packed.read(slot, span.clone(), &mut bases).unwrap();
                        let mut expected = Vec::new();
                        assert!(find_subslice_anchors(
                            prepared.table(),
                            &bases,
                            0,
                            bases.len(),
                            usize::MAX,
                            &mut expected
                        ));
                        total += expected.len();
                        assert_eq!(got, Some(expected.as_slice()));
                    }
                }
            }
            assert!(total > 0);
        }
        assert_eq!(budget.used(), 0);
    }
}
