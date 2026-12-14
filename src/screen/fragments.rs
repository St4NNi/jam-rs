//! Stages 2 and 3 of the screen for one batch: the kept entries are located and aligned with the
//! batch as the query, and their fragments are cut at the contig borders and turned around.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::ScreenError;
use super::batch::{Batch, Piece};
use super::dedup::{
    AnchorBudget, DedupPlan, LocatedCandidate, MemoryAdmission, MemoryPermit, WindowPlan,
    build_shared_plan, prepared_bytes_upper, verify_trimmed_projection,
};
use super::ref_index::RefIndex;
use super::turn::{slice_alignment, swap_roles};
use crate::FastMap;
use crate::align::{
    Alignment, AlignmentConfig, AlignmentError, CHAINING_BYTES, ChainAlignCache, Interval,
    TableScratch, anchor_bytes_for,
};
use crate::decide::{DecisionRule, Fragment};
use crate::index::{SeedLocation, Shard};
use crate::loss::{MaxMiss, MissModel};
use crate::search::{
    AlignStageConfig, AlignStageError, AlignStageWorkspace, AlignWork, ContigWindows,
    CoverageBound, EntryAnchors, EntryRequest, FoundSeeds, Limit, Limited, LocateOutcome,
    LocateRequest, LocateWork, LocateWorkspace, LocatedEntry, PossibleEntry, PreparedQuery,
    QueryKmers, SearchControl, Searcher, entry_fragments, fragment_bytes, fragments_with_anchors,
    install, locate_entry, read_entry_locations,
};
use rayon::prelude::*;
use std::sync::Arc;

/// An entry contig, the query of the screen: the entry and the contig within it.
pub(super) type EntryContig = (u32, u32);

/// A fragment of an entry contig (the query of the screen) on an assembly contig.
#[derive(Clone, Debug)]
pub(super) struct ScreenFragment {
    pub entry: u32,
    /// The contig of the entry.
    pub entry_contig: u32,
    /// Its `contig_index` is the assembly contig; its query is the entry contig.
    pub fragment: Fragment,
}

/// What the alignment of a batch needs besides the batch.
pub(super) struct BatchAlignment<'a> {
    pub shard: &'a Shard,
    pub reference: Option<&'a RefIndex>,
    pub model: &'a MissModel,
    pub rule: &'a DecisionRule,
    pub align: &'a AlignStageConfig,
    pub flank: u64,
    pub low_complexity_walks: bool,
    pub dedup_windows: bool,
    pub admission: &'a MemoryAdmission,
    pub anchor_budget: &'a Arc<AnchorBudget>,
    pub align_pool: &'a AlignStageWorkspace,
    pub control: SearchControl<'a>,
}

/// The work of stages 2 and 3 over the batches of an assembly.
#[derive(Clone, Copy, Debug, Default)]
pub(super) struct FragmentWork {
    pub locate: LocateWork,
    pub align: AlignWork,
    /// Entries aligned, counted once per batch.
    pub aligned_entries: u64,
    /// Entries decided within their limits, counted once per batch.
    pub limited_entries: u64,
}

impl FragmentWork {
    pub fn add(&mut self, other: &Self) {
        self.locate.add(&other.locate);
        self.align.add(&other.align);
        self.aligned_entries += other.aligned_entries;
        self.limited_entries += other.limited_entries;
    }
}

/// One unit of stage-3 alignment work scheduled across Rayon in the first pass.
enum Stage3Job {
    /// Candidate whose windows are all unique (or ineligible for dedup), aligned in one call.
    DirectCandidate(usize),
    /// Representative window of a shared deduplication group `group_id`.
    GroupRep(usize),
    /// Unique non-empty window belonging to a mixed (partially deduplicated / empty) candidate.
    UniqueWindow {
        cand_index: usize,
        contig_slot: usize,
        range_slot: usize,
    },
}

struct TurnedGroup {
    source: Interval,
    contig: u32,
    parts: Result<Vec<(u32, Alignment)>, AlignmentError>,
}

impl TurnedGroup {
    fn append(
        &self,
        output: &mut Vec<ScreenFragment>,
        entry: u32,
        target: Option<(u32, u64, u64)>,
    ) -> Result<(), ScreenError> {
        for (contig, part) in self.parts.as_ref().map_err(Clone::clone)? {
            let mut alignment = part.clone();
            let mut entry_contig = self.contig;
            if let Some((follower, from, to)) = target {
                // Both strands cut in batch coordinates. After the swap, only the query moves.
                let interval = alignment.query_interval;
                alignment.query_interval =
                    Interval::new(interval.start - from + to, interval.end - from + to)?;
                entry_contig = follower;
            }
            output.push(ScreenFragment {
                entry,
                entry_contig,
                fragment: Fragment::new(*contig, vec![alignment.query_interval], alignment),
            });
        }
        Ok(())
    }
}

/// Outcome of aligning a shared group's representative window once.
enum GroupOutcome {
    Ok {
        fragments: Vec<TurnedGroup>,
        align_work: AlignWork,
        limited: Option<Limited>,
        frag_bytes: usize,
        no_walks: bool,
        post_verified_trimmed: bool,
    },
    LimitHit(Option<ScreenError>),
}

/// Outcome of aligning a single unique window of a mixed candidate.
enum SingleWindowOutcome {
    Ok {
        fragments: Vec<Fragment>,
        align_work: AlignWork,
        limited: Option<Limited>,
        frag_bytes: usize,
        no_walks: bool,
    },
    LimitHit,
}

/// Result of one `Stage3Job`.
enum Stage3JobOut {
    Direct(usize, FirstPass),
    Group(usize, GroupOutcome),
    Unique((usize, usize, usize), SingleWindowOutcome),
}

/// Outcome of the first stage-3 pass for one located candidate.
enum FirstPass {
    /// Already turned into `ScreenFragment`s (either directly or projected from a deduplicated
    /// representative).
    Done {
        fragments: Vec<ScreenFragment>,
        align: AlignWork,
        limited: bool,
    },
    /// Hit a stage-3 limit and needs limit-raising retry (without re-running stage 2).
    NeedsRetry {
        index: usize,
        error: ScreenError,
        align: AlignWork,
    },
    /// Needs independent stage-3 alignment because its deduplication representative widened or
    /// hit a limit.
    Fallback(usize),
}

/// One candidate entry that hit a stage-3 limit during the first pass and awaits retry outside the
/// Rayon pool under `MemoryAdmission`.
pub(super) struct PendingRetry {
    candidate: LocatedCandidate,
    error: ScreenError,
    align: AlignWork,
}

/// Retries deferred out of the Rayon pool for one batch, holding its prepared batch query until
/// the outer feeder thread runs them under `MemoryAdmission`.
pub(super) struct PendingBatchRetries {
    batch: Batch,
    query: PreparedQuery,
    retries: Vec<PendingRetry>,
}

/// Reusable per-worker query table and chain cache for consecutive screen batches.
#[derive(Default)]
pub(super) struct BatchScratch {
    pub table: TableScratch,
    chain_cache: Option<ChainAlignCache>,
}

#[cfg(test)]
impl BatchScratch {
    pub(super) fn cache_usage(&self) -> Option<(usize, usize)> {
        self.chain_cache.as_ref().map(ChainAlignCache::usage)
    }
}

struct BatchCache<'a>(&'a ChainAlignCache);

impl Drop for BatchCache<'_> {
    fn drop(&mut self) {
        self.0.clear();
    }
}

/// Result of running stage 2 and the first stage-3 pass for one batch inside the Rayon pool.
pub(super) struct BatchFirstPass {
    pub fragments: Vec<ScreenFragment>,
    pub work: FragmentWork,
    pub pending: Option<PendingBatchRetries>,
}

impl BatchAlignment<'_> {
    /// Locates and runs the first stage-3 pass for each entry with seed hits in `batch`.
    /// Entries that hit a stage-3 limit are returned in `pending` so the outer feeder thread can
    /// acquire `MemoryAdmission` permits and retry them outside the Rayon pool.
    pub fn first_pass(
        &self,
        batch: Batch,
        kmers: &QueryKmers,
        seed_hits: Vec<(u32, Vec<u32>)>,
        found: &FoundSeeds,
        parallel_query: bool,
        scratch: &mut BatchScratch,
    ) -> Result<BatchFirstPass, ScreenError> {
        // The screen decides an entry by its own coverage, not by the coverage of the batch, so
        // the bound of stage 2 keeps every entry.
        let bound = CoverageBound::new(
            self.model,
            MaxMiss::default(),
            self.rule.min_identity,
            kmers.length(),
            false,
            0,
        );
        let request = LocateRequest {
            query: kmers,
            bound: &bound,
            frequent_seeds: &[],
            flank: self.flank,
        };
        if seed_hits.is_empty() {
            return Ok(BatchFirstPass {
                fragments: Vec::new(),
                work: FragmentWork::default(),
                pending: None,
            });
        }
        let candidates: Vec<PossibleEntry> = (seed_hits.into_iter())
            .map(|(entry, seed_hits)| PossibleEntry {
                entry,
                coverage_bound: 0,
                containment_estimate: 0.0,
                seed_hits,
            })
            .collect();
        let seed_file = self.shard.seed_file();
        let mut work = FragmentWork::default();
        let prepare = || {
            if self.reference.is_some() {
                return PreparedQuery::bases_only(
                    &batch.bases,
                    self.align,
                    parallel_query,
                    &mut scratch.table,
                );
            }
            PreparedQuery::build_into(
                &batch.bases,
                false,
                self.align,
                self.low_complexity_walks,
                parallel_query,
                &mut scratch.table,
            )
        };
        let locate = || {
            let locations = read_entry_locations(
                seed_file,
                &request,
                found,
                &candidates,
                self.control,
                &mut work.locate,
            )?;

            // Stage 2 runs once per candidate entry; located entries retain `(located, packed)` so
            // retries never re-locate or re-decode contig tables.
            let located_results: Vec<Result<(Option<LocatedCandidate>, LocateWork), ScreenError>> =
                (candidates.par_iter().zip(&locations))
                    .map_init(LocateWorkspace::screen, |locate, (possible, locs)| {
                        self.locate_one(&request, possible, locs, locate)
                    })
                    .collect();
            Ok::<_, ScreenError>(located_results)
        };
        let (query, locations) = if rayon::current_thread_index().is_some() {
            rayon::join(prepare, locate)
        } else {
            let (mut prepare, mut locate) = (prepare, locate);
            (prepare(), locate())
        };
        let mut query = query?;
        let located_results = locations?;
        let mut located = Vec::with_capacity(located_results.len());
        for result in located_results {
            let (candidate, locate_work) = result?;
            work.locate.add(&locate_work);
            if let Some(candidate) = candidate {
                located.push(candidate);
            }
        }
        if located.is_empty() {
            query.recycle(&mut scratch.table);
            return Ok(BatchFirstPass {
                fragments: Vec::new(),
                work,
                pending: None,
            });
        }

        let indexed = match (self.reference, query.batch()) {
            (Some(reference), Some(kmers)) => reference.find_batch_anchors(
                kmers,
                &located,
                self.align,
                self.anchor_budget,
                self.control,
            )?,
            _ => None,
        };
        // Zero-loss per-window exact and flank-isolated shared-segment deduplication across all
        // candidates (including multi-window and multi-contig candidates).
        let plan = build_shared_plan(
            &located,
            &query,
            self.align,
            self.low_complexity_walks,
            self.dedup_windows,
            self.anchor_budget,
            indexed,
            self.control,
        )?;
        let mut jobs: Vec<Stage3Job> = Vec::with_capacity(located.len());
        for (i, &is_direct) in plan.direct_candidates.iter().enumerate() {
            if is_direct {
                jobs.push(Stage3Job::DirectCandidate(i));
            } else {
                for (contig_slot, contig_plans) in plan.candidate_windows[i].iter().enumerate() {
                    for (range_slot, wp) in contig_plans.iter().enumerate() {
                        if matches!(wp, WindowPlan::Unique) {
                            jobs.push(Stage3Job::UniqueWindow {
                                cand_index: i,
                                contig_slot,
                                range_slot,
                            });
                        }
                    }
                }
            }
        }
        for group_id in 0..plan.groups.len() {
            jobs.push(Stage3Job::GroupRep(group_id));
        }

        let active = (located.len() >= 2).then(|| {
            BatchCache(
                scratch
                    .chain_cache
                    .get_or_insert_with(|| ChainAlignCache::with_budget(8 << 20)),
            )
        });
        let cache = active.as_ref().map(|guard| guard.0);
        let job_results: Vec<Result<Stage3JobOut, ScreenError>> = jobs
            .par_iter()
            .map(|job| match *job {
                Stage3Job::DirectCandidate(index) => {
                    let outcome = self.align_candidate(
                        &batch,
                        &query,
                        &located[index],
                        index,
                        Some(&plan),
                        cache,
                    )?;
                    Ok(Stage3JobOut::Direct(index, outcome))
                }
                Stage3Job::GroupRep(group_id) => {
                    let outcome =
                        self.align_group_rep(&batch, &query, &located, &plan, group_id, cache)?;
                    Ok(Stage3JobOut::Group(group_id, outcome))
                }
                Stage3Job::UniqueWindow {
                    cand_index,
                    contig_slot,
                    range_slot,
                } => {
                    let outcome = self.align_unique_window(
                        &query,
                        &located[cand_index],
                        &plan,
                        cand_index,
                        contig_slot,
                        range_slot,
                        cache,
                    )?;
                    Ok(Stage3JobOut::Unique(
                        (cand_index, contig_slot, range_slot),
                        outcome,
                    ))
                }
            })
            .collect();

        let mut outcomes: Vec<Option<FirstPass>> = (0..located.len()).map(|_| None).collect();
        let mut group_outcomes: Vec<Option<GroupOutcome>> =
            (0..plan.groups.len()).map(|_| None).collect();
        let mut unique_outcomes: FastMap<(usize, usize, usize), SingleWindowOutcome> =
            FastMap::default();
        for res in job_results {
            match res? {
                Stage3JobOut::Direct(index, outcome) => outcomes[index] = Some(outcome),
                Stage3JobOut::Group(gid, outcome) => group_outcomes[gid] = Some(outcome),
                Stage3JobOut::Unique(key, outcome) => {
                    unique_outcomes.insert(key, outcome);
                }
            }
        }

        // Handle single-window candidates that are themselves a group representative hitting a
        // limit first so `ScreenError` moves cleanly without re-alignment.
        let mut to_assemble: Vec<usize> = Vec::new();
        for (i, &is_direct) in plan.direct_candidates.iter().enumerate() {
            if is_direct {
                continue;
            }
            let is_single = located[i].located.alignment_windows.len() == 1
                && located[i].located.alignment_windows[0].ranges.len() == 1;
            if is_single
                && let WindowPlan::Group {
                    group_id,
                    member_slot: None,
                } = plan.candidate_windows[i][0][0]
                && let Some(GroupOutcome::LimitHit(err_slot)) = group_outcomes[group_id].as_mut()
                && let Some(error) = err_slot.take()
            {
                outcomes[i] = Some(FirstPass::NeedsRetry {
                    index: i,
                    error,
                    align: AlignWork::default(),
                });
                continue;
            }
            to_assemble.push(i);
        }

        let assembled: Vec<Result<(usize, FirstPass), ScreenError>> = to_assemble
            .par_iter()
            .map(|&index| {
                let outcome = self.assemble_candidate(
                    &batch,
                    &located[index],
                    index,
                    &plan,
                    &group_outcomes,
                    &unique_outcomes,
                )?;
                Ok((index, outcome))
            })
            .collect();
        for res in assembled {
            let (index, outcome) = res?;
            outcomes[index] = Some(outcome);
        }
        drop(group_outcomes);
        drop(unique_outcomes);

        // Any candidate whose representative widened, hit a limit, or failed zero-loss safety
        // checks falls back to independent alignment in parallel for 100% zero loss.
        let fallbacks: Vec<usize> = outcomes
            .iter()
            .filter_map(|outcome| match outcome {
                Some(FirstPass::Fallback(index)) => Some(*index),
                _ => None,
            })
            .collect();
        if !fallbacks.is_empty() {
            let fallback_results: Vec<Result<(usize, FirstPass), ScreenError>> = fallbacks
                .par_iter()
                .map(|&index| {
                    let outcome = self.align_candidate(
                        &batch,
                        &query,
                        &located[index],
                        index,
                        Some(&plan),
                        cache,
                    )?;
                    Ok((index, outcome))
                })
                .collect();
            for result in fallback_results {
                let (index, outcome) = result?;
                outcomes[index] = Some(outcome);
            }
        }
        drop(active);
        drop(plan);

        let mut turned = Vec::new();
        let mut slots: Vec<Option<LocatedCandidate>> = located.into_iter().map(Some).collect();
        let mut retries = Vec::new();
        for outcome in outcomes.into_iter().flatten() {
            match outcome {
                FirstPass::Done {
                    fragments,
                    align,
                    limited,
                } => {
                    turned.extend(fragments);
                    work.align.add(&align);
                    work.aligned_entries += 1;
                    work.limited_entries += u64::from(limited);
                }
                FirstPass::NeedsRetry {
                    index,
                    error,
                    align,
                } => {
                    let candidate = slots[index]
                        .take()
                        .expect("each located candidate produces one outcome");
                    retries.push(PendingRetry {
                        candidate,
                        error,
                        align,
                    });
                }
                FirstPass::Fallback(_) => unreachable!("fallbacks resolved above"),
            }
        }
        let pending = if retries.is_empty() {
            query.recycle(&mut scratch.table);
            None
        } else {
            Some(PendingBatchRetries {
                batch,
                query,
                retries,
            })
        };
        Ok(BatchFirstPass {
            fragments: turned,
            work,
            pending,
        })
    }

    /// Runs deferred limit-raising retries for one batch on the outer feeder thread (outside
    /// `pool`), acquiring exact per-raise `MemoryAdmission` permits before dispatching alignment
    /// work into `pool`.
    pub fn retry_pending(
        &self,
        pending: PendingBatchRetries,
        threads: usize,
        pool: Option<&rayon::ThreadPool>,
    ) -> Result<(Vec<ScreenFragment>, FragmentWork), ScreenError> {
        let PendingBatchRetries {
            batch,
            query,
            retries,
        } = pending;
        let mut turned = Vec::new();
        let mut work = FragmentWork::default();
        // Raised cell limits can grow buffers beyond the first-pass budget.
        let align_workspace = AlignStageWorkspace::default();
        for retry in retries {
            let (fragments, retry_align, limited) = self.retry_located(
                &batch,
                &query,
                &retry.candidate,
                retry.error,
                retry.align,
                threads,
                pool,
                &align_workspace,
            )?;
            turned.extend(fragments);
            work.align.add(&retry_align);
            work.aligned_entries += 1;
            work.limited_entries += u64::from(limited);
        }
        Ok((turned, work))
    }

    /// Runs stage 2 for one candidate entry and opens its packed sequence once.
    fn locate_one(
        &self,
        request: &LocateRequest<'_>,
        possible: &PossibleEntry,
        locations: &[(u32, SeedLocation)],
        locate: &mut LocateWorkspace,
    ) -> Result<(Option<LocatedCandidate>, LocateWork), ScreenError> {
        let mut locate_work = LocateWork::default();
        let outcome = locate_entry(
            self.shard,
            request,
            possible,
            locations,
            locate,
            &mut locate_work,
        )?;
        let LocateOutcome::Located(located) = outcome else {
            return Ok((None, locate_work));
        };
        let packed = match locate.packed.take() {
            Some(packed) => packed,
            None => self.shard.packed(possible.entry)?,
        };
        Ok((Some(LocatedCandidate { located, packed }), locate_work))
    }

    /// Runs stage 3 once on a shared deduplication group's representative window and verifies
    /// zero-loss projection invariants for any flank-trimmed followers.
    fn align_group_rep(
        &self,
        batch: &Batch,
        query: &PreparedQuery,
        located: &[LocatedCandidate],
        plan: &DedupPlan,
        group_id: usize,
        cache: Option<&ChainAlignCache>,
    ) -> Result<GroupOutcome, ScreenError> {
        let group = &plan.groups[group_id];
        let rep = &group.rep;
        let cand = &located[rep.cand_index];
        let single_located = LocatedEntry {
            entry: cand.located.entry,
            coverage_bound: cand.located.coverage_bound,
            containment_estimate: cand.located.containment_estimate,
            alignment_windows: vec![ContigWindows {
                contig: rep.contig,
                ranges: vec![rep.range()],
            }],
        };
        let precomputed = plan
            .cached_anchors
            .get(&(rep.cand_index, rep.contig_slot, rep.range_slot))
            .map(|anchors| EntryAnchors::Single {
                contig: rep.contig,
                start: rep.range_start,
                end: rep.range_end,
                anchors,
            });
        let result = fragments_with_anchors(
            &EntryRequest {
                packed: &cand.packed,
                query,
                located: &single_located,
                config: self.align,
                rule: self.rule,
                workspace: self.align_pool,
                control: self.control,
            },
            precomputed,
            cache,
        );
        let (fragments, align_work, limited) = match result {
            Ok(done) => done,
            Err(error) if error.passed_limit().is_some() => {
                return Ok(GroupOutcome::LimitHit(Some(ScreenError::AlignStage(error))));
            }
            Err(error) => return Err(ScreenError::AlignStage(error)),
        };
        let frag_bytes: usize = fragments.iter().map(fragment_bytes).sum();
        let (post_verified_trimmed, no_walks) = verify_trimmed_projection(
            plan,
            query,
            rep,
            &cand.packed,
            &fragments,
            &align_work,
            limited.as_ref(),
            group.any_trimmed || group.any_chain_isolated,
        )?;
        let fragments = fragments
            .into_iter()
            .map(|fragment| TurnedGroup {
                source: fragment.alignment.contig_interval,
                contig: fragment.contig_index,
                parts: cut_at_contigs(batch, &fragment.alignment, &self.align.band.alignment),
            })
            .collect();
        Ok(GroupOutcome::Ok {
            fragments,
            align_work,
            limited,
            frag_bytes,
            no_walks,
            post_verified_trimmed,
        })
    }

    /// Runs stage 3 on one unique non-empty window belonging to a mixed candidate.
    #[allow(clippy::too_many_arguments)]
    fn align_unique_window(
        &self,
        query: &PreparedQuery,
        candidate: &LocatedCandidate,
        plan: &DedupPlan,
        cand_index: usize,
        contig_slot: usize,
        range_slot: usize,
        cache: Option<&ChainAlignCache>,
    ) -> Result<SingleWindowOutcome, ScreenError> {
        let cw = &candidate.located.alignment_windows[contig_slot];
        let range = &cw.ranges[range_slot];
        let single_located = LocatedEntry {
            entry: candidate.located.entry,
            coverage_bound: candidate.located.coverage_bound,
            containment_estimate: candidate.located.containment_estimate,
            alignment_windows: vec![ContigWindows {
                contig: cw.contig,
                ranges: vec![range.clone()],
            }],
        };
        let precomputed = plan
            .cached_anchors
            .get(&(cand_index, contig_slot, range_slot))
            .map(|anchors| EntryAnchors::Single {
                contig: cw.contig,
                start: range.start,
                end: range.end,
                anchors,
            });
        let result = fragments_with_anchors(
            &EntryRequest {
                packed: &candidate.packed,
                query,
                located: &single_located,
                config: self.align,
                rule: self.rule,
                workspace: self.align_pool,
                control: self.control,
            },
            precomputed,
            cache,
        );
        let (fragments, align_work, limited) = match result {
            Ok(done) => done,
            Err(error) if error.passed_limit().is_some() => {
                return Ok(SingleWindowOutcome::LimitHit);
            }
            Err(error) => return Err(ScreenError::AlignStage(error)),
        };
        let frag_bytes: usize = fragments.iter().map(fragment_bytes).sum();
        let window_len = (range.end - range.start) as usize;
        let no_walks = !plan.params.low_complexity_walks
            && plan.params.allow_trimming
            && plan.bounds.as_ref().is_some_and(|bounds| {
                let bound = (window_len / plan.params.stride as usize + 1)
                    .saturating_mul(bounds.max_occurrences);
                anchor_bytes_for(bound, plan.params.min_anchors) <= CHAINING_BYTES
            });
        Ok(SingleWindowOutcome::Ok {
            fragments,
            align_work,
            limited,
            frag_bytes,
            no_walks,
        })
    }

    /// Assembles a non-direct candidate's exact `ScreenFragment`s in `(contig, window)` order
    /// from its empty windows, shared group outcomes, and unique window outcomes, falling back
    /// to independent alignment whenever any zero-loss or limit condition is not proven.
    fn assemble_candidate(
        &self,
        batch: &Batch,
        candidate: &LocatedCandidate,
        cand_index: usize,
        plan: &DedupPlan,
        group_outcomes: &[Option<GroupOutcome>],
        unique_outcomes: &FastMap<(usize, usize, usize), SingleWindowOutcome>,
    ) -> Result<FirstPass, ScreenError> {
        let entry = candidate.located.entry;
        let is_single_window = candidate.located.alignment_windows.len() == 1
            && candidate.located.alignment_windows[0].ranges.len() == 1;
        // A single-window candidate that is itself a group representative already ran the exact
        // full-entry `entry_fragments` call, so use its result directly even if it widened.
        if is_single_window
            && let WindowPlan::Group {
                group_id,
                member_slot: None,
            } = plan.candidate_windows[cand_index][0][0]
        {
            return match group_outcomes[group_id].as_ref() {
                Some(GroupOutcome::Ok {
                    fragments,
                    align_work,
                    limited,
                    ..
                }) => {
                    let mut turned = Vec::new();
                    for fragment in fragments {
                        fragment.append(&mut turned, entry, None)?;
                    }
                    Ok(FirstPass::Done {
                        fragments: turned,
                        align: *align_work,
                        limited: limited.is_some(),
                    })
                }
                _ => Ok(FirstPass::Fallback(cand_index)),
            };
        }

        if self.align.keep_within_limits {
            return Ok(FirstPass::Fallback(cand_index));
        }

        let scores = &self.align.band.alignment;
        let mut turned = Vec::new();
        let mut total_align = AlignWork::default();
        let mut total_frag_bytes = 0usize;

        for (contig_slot, cw) in candidate.located.alignment_windows.iter().enumerate() {
            let contig_window_count = cw.ranges.len();
            let mut need_prepared_check = contig_window_count > 1;
            let mut contig_prepared_upper = 0usize;

            for (range_slot, range) in cw.ranges.iter().enumerate() {
                match plan.candidate_windows[cand_index][contig_slot][range_slot] {
                    WindowPlan::Empty => {
                        let len = (range.end - range.start) as usize;
                        contig_prepared_upper =
                            contig_prepared_upper.saturating_add(prepared_bytes_upper(len, 0));
                    }
                    WindowPlan::Unique => {
                        let Some(SingleWindowOutcome::Ok {
                            fragments,
                            align_work,
                            limited,
                            frag_bytes,
                            no_walks,
                        }) = unique_outcomes.get(&(cand_index, contig_slot, range_slot))
                        else {
                            return Ok(FirstPass::Fallback(cand_index));
                        };
                        if limited.is_some()
                            || (contig_window_count > 1 && align_work.widenings > 0)
                        {
                            return Ok(FirstPass::Fallback(cand_index));
                        }
                        if need_prepared_check {
                            if !*no_walks {
                                return Ok(FirstPass::Fallback(cand_index));
                            }
                            let len = (range.end - range.start) as usize;
                            contig_prepared_upper = contig_prepared_upper
                                .saturating_add(prepared_bytes_upper(len, align_work.anchors));
                        }
                        for fragment in fragments {
                            for (contig, alignment) in
                                cut_at_contigs(batch, &fragment.alignment, scores)?
                            {
                                turned.push(ScreenFragment {
                                    entry,
                                    entry_contig: fragment.contig_index,
                                    fragment: Fragment::new(
                                        contig,
                                        vec![alignment.query_interval],
                                        alignment,
                                    ),
                                });
                            }
                        }
                        total_align.add(align_work);
                        total_frag_bytes = total_frag_bytes.saturating_add(*frag_bytes);
                    }
                    WindowPlan::Group {
                        group_id,
                        member_slot: None,
                    } => {
                        let Some(GroupOutcome::Ok {
                            fragments,
                            align_work,
                            limited,
                            frag_bytes,
                            no_walks,
                            ..
                        }) = group_outcomes[group_id].as_ref()
                        else {
                            return Ok(FirstPass::Fallback(cand_index));
                        };
                        if limited.is_some()
                            || (contig_window_count > 1 && align_work.widenings > 0)
                        {
                            return Ok(FirstPass::Fallback(cand_index));
                        }
                        if need_prepared_check {
                            if !*no_walks {
                                return Ok(FirstPass::Fallback(cand_index));
                            }
                            let len = plan.groups[group_id].rep.window_len();
                            contig_prepared_upper = contig_prepared_upper
                                .saturating_add(prepared_bytes_upper(len, align_work.anchors));
                        }
                        for fragment in fragments {
                            fragment.append(&mut turned, entry, None)?;
                        }
                        total_align.add(align_work);
                        total_frag_bytes = total_frag_bytes.saturating_add(*frag_bytes);
                    }
                    WindowPlan::Group {
                        group_id,
                        member_slot: Some(m_slot),
                    } => {
                        let group = &plan.groups[group_id];
                        let rep = &group.rep;
                        let follower = &group.followers[m_slot];
                        let Some(GroupOutcome::Ok {
                            fragments,
                            align_work,
                            limited,
                            frag_bytes,
                            no_walks,
                            post_verified_trimmed,
                        }) = group_outcomes[group_id].as_ref()
                        else {
                            return Ok(FirstPass::Fallback(cand_index));
                        };
                        if align_work.widenings > 0 || limited.is_some() {
                            return Ok(FirstPass::Fallback(cand_index));
                        }
                        let pair_trimmed = rep.is_trimmed_or_masked()
                            || follower.is_trimmed_or_masked()
                            || follower.cut_left != rep.cut_left
                            || follower.cut_right != rep.cut_right;
                        let pair_chain_isolated = rep.chain_isolated || follower.chain_isolated;
                        if (pair_trimmed || pair_chain_isolated) && !*post_verified_trimmed {
                            return Ok(FirstPass::Fallback(cand_index));
                        }
                        if pair_chain_isolated && !*no_walks {
                            return Ok(FirstPass::Fallback(cand_index));
                        }
                        // When dense/low-complexity walks may run, ungapped walk extension
                        // outside `[hit_lo..hit_hi]` can enter `edge_reach` on a cut follower
                        // without widening `rep`, unless `follower`'s outer flank past `core`
                        // itself clears `edge_reach`.
                        let fol_right_trim = follower.window_len() - follower.core_hi;
                        let rep_right_trim = rep.window_len() - rep.core_hi;
                        if !*no_walks
                            && ((follower.cut_left
                                && (!rep.cut_left || follower.core_lo < rep.core_lo)
                                && (follower.core_lo as u64) < plan.params.edge_reach)
                                || (follower.cut_right
                                    && (!rep.cut_right || fol_right_trim < rep_right_trim)
                                    && (fol_right_trim as u64) < plan.params.edge_reach))
                        {
                            return Ok(FirstPass::Fallback(cand_index));
                        }
                        if contig_window_count > 1 || follower.window_len() > rep.window_len() {
                            need_prepared_check = true;
                            if !*no_walks {
                                return Ok(FirstPass::Fallback(cand_index));
                            }
                            contig_prepared_upper = contig_prepared_upper.saturating_add(
                                prepared_bytes_upper(follower.window_len(), align_work.anchors),
                            );
                        }
                        let rep_core_abs = rep.core_abs_start();
                        let rep_core_end = rep.range_start + rep.core_hi as u64;
                        let fol_core_abs = follower.core_abs_start();
                        let fol_len = follower.window_len() as u64;
                        let more_permissive_left = follower.cut_left && !rep.cut_left;
                        let more_permissive_right = follower.cut_right && !rep.cut_right;
                        for fragment in fragments {
                            let ci = fragment.source;
                            if ci.start < rep_core_abs || ci.end > rep_core_end {
                                return Ok(FirstPass::Fallback(cand_index));
                            }
                            let shifted_lo = (ci.start - rep_core_abs) + follower.core_lo as u64;
                            let shifted_hi = (ci.end - rep_core_abs) + follower.core_lo as u64;
                            if ((pair_trimmed || more_permissive_left)
                                && follower.cut_left
                                && shifted_lo <= plan.params.a)
                                || ((pair_trimmed || more_permissive_right)
                                    && follower.cut_right
                                    && shifted_hi + plan.params.a >= fol_len)
                            {
                                return Ok(FirstPass::Fallback(cand_index));
                            }
                            fragment.append(
                                &mut turned,
                                entry,
                                Some((follower.contig, rep_core_abs, fol_core_abs)),
                            )?;
                        }
                        total_frag_bytes = total_frag_bytes.saturating_add(*frag_bytes);
                    }
                }
            }
            if need_prepared_check && contig_prepared_upper > self.align.max_prepared_bytes {
                return Ok(FirstPass::Fallback(cand_index));
            }
        }
        if total_frag_bytes > self.align.max_fragment_bytes {
            return Ok(FirstPass::Fallback(cand_index));
        }
        Ok(FirstPass::Done {
            fragments: turned,
            align: total_align,
            limited: false,
        })
    }

    fn align_candidate(
        &self,
        batch: &Batch,
        query: &PreparedQuery,
        candidate: &LocatedCandidate,
        index: usize,
        plan: Option<&DedupPlan>,
        cache: Option<&ChainAlignCache>,
    ) -> Result<FirstPass, ScreenError> {
        let req = EntryRequest {
            packed: &candidate.packed,
            query,
            located: &candidate.located,
            config: self.align,
            rule: self.rule,
            workspace: self.align_pool,
            control: self.control,
        };
        let windows = &candidate.located.alignment_windows;
        let result = if let Some(plan) = plan
            && !plan.cached_anchors.is_empty()
        {
            if windows.len() == 1 && windows[0].ranges.len() == 1 {
                let cw = &windows[0];
                let range = &cw.ranges[0];
                let precomputed =
                    plan.window_anchors((index, 0, 0))
                        .map(|anchors| EntryAnchors::Single {
                            contig: cw.contig,
                            start: range.start,
                            end: range.end,
                            anchors,
                        });
                fragments_with_anchors(&req, precomputed, cache)
            } else {
                let mut map: FastMap<(u32, u64, u64), &[crate::align::Anchor]> = FastMap::default();
                for (cs, cw) in windows.iter().enumerate() {
                    for (rs, range) in cw.ranges.iter().enumerate() {
                        if let Some(anchors) = plan.window_anchors((index, cs, rs)) {
                            map.insert((cw.contig, range.start, range.end), anchors);
                        }
                    }
                }
                let precomputed = (!map.is_empty()).then_some(EntryAnchors::Many(&map));
                fragments_with_anchors(&req, precomputed, cache)
            }
        } else {
            fragments_with_anchors(&req, None, cache)
        };
        match result {
            Ok((fragments, align, limited)) => {
                let turned = self.turn_fragments(batch, candidate.located.entry, &fragments)?;
                Ok(FirstPass::Done {
                    fragments: turned,
                    align,
                    limited: limited.is_some(),
                })
            }
            Err(error) if error.passed_limit().is_some() => Ok(FirstPass::NeedsRetry {
                index,
                error: ScreenError::AlignStage(error),
                align: AlignWork::default(),
            }),
            Err(error) => Err(ScreenError::AlignStage(error)),
        }
    }

    /// Retries one already-located candidate entry that passed a stage-3 limit, bounded by
    /// process-wide `MemoryAdmission` (acquired outside `pool` for each raised footprint) and
    /// reusing completed contigs across raises for multi-contig entries.
    #[allow(clippy::too_many_arguments)]
    fn retry_located(
        &self,
        batch: &Batch,
        query: &PreparedQuery,
        candidate: &LocatedCandidate,
        first_error: ScreenError,
        mut total_align: AlignWork,
        threads: usize,
        pool: Option<&rayon::ThreadPool>,
        workspace: &AlignStageWorkspace,
    ) -> Result<(Vec<ScreenFragment>, AlignWork, bool), ScreenError> {
        #[cfg(test)]
        assert!(
            !std::ptr::eq(workspace, self.align_pool),
            "retry buffers must stay out of the first-pass pool"
        );
        let total_budget = self.admission.budget();
        let multi_contig = candidate.located.alignment_windows.len() > 1;
        let mut kept_contigs: Vec<Option<(Vec<Fragment>, usize)>> =
            vec![None; candidate.located.alignment_windows.len()];
        let mut prev_cells = self.align.band.alignment.max_cells;

        let passed = |result: &Result<(Vec<Fragment>, Option<Limited>), ScreenError>| match result {
            Err(ScreenError::AlignStage(error)) => error.passed_limit(),
            _ => None,
        };
        let mut run_try = |config: &AlignStageConfig,
                           kept_contigs: &mut [Option<(Vec<Fragment>, usize)>]|
         -> Result<(Vec<Fragment>, Option<Limited>), ScreenError> {
            if config.band.alignment.max_cells != prev_cells {
                kept_contigs.fill(None);
                prev_cells = config.band.alignment.max_cells;
            }
            if !multi_contig {
                let (fragments, align_work, limited) = install(pool, || {
                    entry_fragments(&EntryRequest {
                        packed: &candidate.packed,
                        query,
                        located: &candidate.located,
                        config,
                        rule: self.rule,
                        workspace,
                        control: self.control,
                    })
                })?;
                total_align.add(&align_work);
                return Ok((fragments, limited));
            }
            let mut total_bytes: usize = kept_contigs
                .iter()
                .map(|slot| slot.as_ref().map_or(0, |(_, bytes)| *bytes))
                .sum();
            if total_bytes > config.max_fragment_bytes {
                return Err(ScreenError::AlignStage(Searcher::fragment_bytes_too_large(
                    total_bytes as u64,
                    config.max_fragment_bytes as u64,
                )));
            }
            // Align only contigs not yet completed in an earlier try, bounding each contig by
            // the remaining fragment-byte allowance so live fragments never exceed the limit.
            for (slot, contig_windows) in kept_contigs
                .iter_mut()
                .zip(&candidate.located.alignment_windows)
            {
                if slot.is_some() {
                    continue;
                }
                let remaining = config.max_fragment_bytes.saturating_sub(total_bytes);
                let mut contig_config = *config;
                contig_config.max_fragment_bytes = remaining.max(1);
                let single_located = LocatedEntry {
                    entry: candidate.located.entry,
                    coverage_bound: candidate.located.coverage_bound,
                    containment_estimate: candidate.located.containment_estimate,
                    alignment_windows: vec![contig_windows.clone()],
                };
                let (fragments, align_work, _) = install(pool, || {
                    entry_fragments(&EntryRequest {
                        packed: &candidate.packed,
                        query,
                        located: &single_located,
                        config: &contig_config,
                        rule: self.rule,
                        workspace,
                        control: self.control,
                    })
                })
                .map_err(|error| match error {
                    AlignStageError::TooLarge {
                        kind: Limit::FragmentBytes,
                        needed,
                        ..
                    } => ScreenError::AlignStage(Searcher::fragment_bytes_too_large(
                        (total_bytes as u64).saturating_add(needed),
                        config.max_fragment_bytes as u64,
                    )),
                    other => ScreenError::AlignStage(other),
                })?;
                total_align.add(&align_work);
                let bytes: usize = fragments.iter().map(fragment_bytes).sum();
                let next_bytes = total_bytes.saturating_add(bytes);
                if next_bytes > config.max_fragment_bytes {
                    return Err(ScreenError::AlignStage(Searcher::fragment_bytes_too_large(
                        next_bytes as u64,
                        config.max_fragment_bytes as u64,
                    )));
                }
                *slot = Some((fragments, bytes));
                total_bytes = next_bytes;
            }
            let all = kept_contigs
                .iter_mut()
                .flat_map(|slot| slot.take().map(|(list, _)| list).unwrap_or_default())
                .collect();
            Ok((all, None))
        };

        let mut config = *self.align;
        let mut result: Result<(Vec<Fragment>, Option<Limited>), ScreenError> = Err(first_error);
        let mut permit: Option<MemoryPermit<'_>> = None;

        while let Some((limit, needed)) = passed(&result) {
            config.memory_budget = total_budget;
            let Some(mut raised) = config.raised(limit, needed, threads) else {
                break;
            };
            let reserve = raised.footprint(threads).min(total_budget);
            // Upgrade the held permit in place when headroom allows so completed contigs stay
            // cached; otherwise drop cached fragments and the smaller permit before waiting so
            // waiting threads hold zero unpermitted memory and cannot hold-and-wait deadlock.
            let upgraded = permit
                .as_mut()
                .is_some_and(|held| self.admission.try_upgrade(held, reserve));
            if !upgraded {
                kept_contigs.fill(None);
                drop(permit.take());
                permit = self.admission.acquire(reserve, self.control)?;
            }
            raised.memory_budget = permit.as_ref().map_or(0, MemoryPermit::bytes);
            let _paused = (raised.memory_budget > 0).then(|| self.shard.paused_tables());
            result = run_try(&raised, &mut kept_contigs);
            config = raised;
        }

        // The last resort: align all contigs within the limits it has.
        if passed(&result).is_some() {
            kept_contigs.clear();
            let reserve = config.footprint(threads).min(total_budget);
            let upgraded = permit
                .as_mut()
                .is_some_and(|held| self.admission.try_upgrade(held, reserve));
            if !upgraded {
                drop(permit.take());
                permit = self.admission.acquire(reserve, self.control)?;
            }
            config.memory_budget = permit.as_ref().map_or(0, MemoryPermit::bytes);
            config.keep_within_limits = true;
            let _paused = (config.memory_budget > 0).then(|| self.shard.paused_tables());
            result = install(pool, || {
                entry_fragments(&EntryRequest {
                    packed: &candidate.packed,
                    query,
                    located: &candidate.located,
                    config: &config,
                    rule: self.rule,
                    workspace,
                    control: self.control,
                })
            })
            .map(|(fragments, align_work, limited)| {
                total_align.add(&align_work);
                (fragments, limited)
            })
            .map_err(ScreenError::AlignStage);
        }
        drop(permit);
        let (fragments, limited) = result?;
        let turned = self.turn_fragments(batch, candidate.located.entry, &fragments)?;
        Ok((turned, total_align, limited.is_some()))
    }

    fn turn_fragments(
        &self,
        batch: &Batch,
        entry: u32,
        fragments: &[Fragment],
    ) -> Result<Vec<ScreenFragment>, ScreenError> {
        let scores = &self.align.band.alignment;
        let mut turned = Vec::new();
        for fragment in fragments {
            for (contig, alignment) in cut_at_contigs(batch, &fragment.alignment, scores)? {
                turned.push(ScreenFragment {
                    entry,
                    entry_contig: fragment.contig_index,
                    fragment: Fragment::new(contig, vec![alignment.query_interval], alignment),
                });
            }
        }
        Ok(turned)
    }
}

/// The parts of a batch alignment on each piece of the batch, in the coordinates of the assembly
/// contig, turned around so that the entry contig is the query. Returns the assembly contig of
/// each part. Of an alignment that overlapping pieces both hold, only one copy is kept.
pub(super) fn cut_at_contigs(
    batch: &Batch,
    alignment: &Alignment,
    scores: &AlignmentConfig,
) -> Result<Vec<(u32, Alignment)>, AlignmentError> {
    let interval = alignment.query_interval;
    let first = batch
        .pieces
        .partition_point(|piece| piece.end() <= interval.start);
    let mut parts = Vec::new();
    for piece in batch.pieces[first..]
        .iter()
        .take_while(|piece| piece.start < interval.end)
    {
        let (start, end) = (
            interval.start.max(piece.start),
            interval.end.min(piece.end()),
        );
        let Some((from, to)) = owned_part(piece, start, end) else {
            continue;
        };
        let part = if (from, to) == (interval.start, interval.end) {
            Some(alignment.clone())
        } else {
            slice_alignment(alignment, from, to, scores)?
        };
        let Some(mut part) = part else {
            continue;
        };
        let shift = |position: u64| position - piece.start + piece.offset;
        part.query_interval = Interval::new(
            shift(part.query_interval.start),
            shift(part.query_interval.end),
        )?;
        parts.push((piece.contig, swap_roles(&part)));
    }
    Ok(parts)
}

/// The part of an alignment at batch positions `start..end` of `piece` that the piece keeps. A
/// part starting in the owned positions is kept whole, unless the piece cuts it before the
/// contig end; one starting before them is kept from there, unless the previous piece holds it.
fn owned_part(piece: &Piece, start: u64, end: u64) -> Option<(u64, u64)> {
    let to_contig = |position: u64| position - piece.start + piece.offset;
    let to_batch = |position: u64| position - piece.offset + piece.start;
    let (start, end) = (to_contig(start), to_contig(end));
    let (owned_start, owned_end) = piece.owned;
    let piece_end = piece.offset + piece.length;
    let kept_end = if end == piece_end && owned_end < piece_end {
        owned_end
    } else {
        end
    };
    let kept_start = match start {
        _ if start >= owned_end => return None,
        _ if start >= owned_start => start,
        _ if end < piece.previous_end => return None,
        _ => owned_start,
    };
    (kept_start < kept_end).then(|| (to_batch(kept_start), to_batch(kept_end)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::align::{Strand, parse_cigar};

    #[test]
    fn projection_commutes() {
        let scores = AlignmentConfig::default();
        let pieces = [(0, 24), (88, 25)]
            .into_iter()
            .map(|(start, length)| Piece {
                start,
                length,
                contig: start as u32,
                offset: 100,
                owned: (100, 100 + length),
                previous_end: 0,
            })
            .collect();
        let batch = Batch {
            pieces,
            ..Default::default()
        };
        for strand in [Strand::Forward, Strand::Reverse] {
            let alignment = Alignment {
                strand,
                score: 0,
                query_interval: Interval::new(0, 113).unwrap(),
                contig_interval: Interval::new(200, 314).unwrap(),
                runs: parse_cigar("10=2I10=3D80=1X10=").unwrap(),
            };
            alignment.validate().unwrap();
            let group = TurnedGroup {
                contig: 1,
                source: alignment.contig_interval,
                parts: cut_at_contigs(&batch, &alignment, &scores),
            };
            for to in [0, 500] {
                let mut shifted = alignment.clone();
                shifted.contig_interval = Interval::new(to + 10, to + 124).unwrap();
                let expected = cut_at_contigs(&batch, &shifted, &scores).unwrap();
                let mut projected = Vec::new();
                group.append(&mut projected, 9, Some((3, 190, to))).unwrap();
                assert_eq!((expected.len(), projected.len()), (2, 2));
                for (got, (contig, part)) in projected.iter().zip(expected) {
                    assert_eq!((got.entry, got.entry_contig), (9, 3));
                    assert_eq!(
                        got.fragment,
                        Fragment::new(contig, vec![part.query_interval], part)
                    );
                }
            }
        }
    }
}
