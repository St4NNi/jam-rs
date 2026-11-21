//! Stages 2 and 3 of the screen for one batch: the kept entries are located and aligned with the
//! batch as the query, and their fragments are cut at the contig borders and turned around.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::ScreenError;
use super::batch::{Batch, Piece};
use super::dedup::{
    DedupGroup, LocatedCandidate, MemoryAdmission, MemoryPermit, build_dedup_groups,
};
use super::turn::{slice_alignment, swap_roles};
use crate::align::{Alignment, AlignmentConfig, EditRun, Interval};
use crate::decide::{DecisionRule, Fragment};
use crate::index::{SeedLocation, Shard};
use crate::loss::{MaxMiss, MissModel};
use crate::search::{
    AlignStageConfig, AlignStageError, AlignStageWorkspace, AlignWork, CoverageBound, EntryRequest,
    FoundSeeds, Limit, Limited, LocateOutcome, LocateRequest, LocateWork, LocateWorkspace,
    LocatedEntry, PossibleEntry, PreparedQuery, QueryKmers, SearchControl, Searcher,
    entry_fragments, install, locate_entry, read_entry_locations,
};
use rayon::prelude::*;
use std::mem::size_of;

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
    pub model: &'a MissModel,
    pub rule: &'a DecisionRule,
    pub align: &'a AlignStageConfig,
    pub flank: u64,
    pub low_complexity_walks: bool,
    pub dedup_windows: bool,
    pub admission: &'a MemoryAdmission,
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
            verify: None,
        };
        let mut query = PreparedQuery::new(&batch.bases, false, self.align)?;
        if !self.low_complexity_walks {
            query.skip_low_complexity_walks();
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
                .map_init(LocateWorkspace::default, |locate, (possible, locs)| {
                    self.locate_one(&request, possible, locs, locate)
                })
                .collect();
        let mut located = Vec::with_capacity(located_results.len());
        for result in located_results {
            let (candidate, locate_work) = result?;
            work.locate.add(&locate_work);
            if let Some(candidate) = candidate {
                located.push(candidate);
            }
        }
        if located.is_empty() {
            return Ok(BatchFirstPass {
                fragments: Vec::new(),
                work,
                pending: None,
            });
        }

        // Exact lossless alignment deduplication across single-window candidates with identical
        // window bases and identical contig-edge flags (`cut_left`, `cut_right`).
        let groups = build_dedup_groups(&located, self.dedup_windows, self.control)?;
        let group_results: Vec<Result<Vec<(usize, FirstPass)>, ScreenError>> = groups
            .par_iter()
            .map_init(AlignStageWorkspace::default, |workspace, group| {
                self.align_group(&batch, &query, &located, group, workspace)
            })
            .collect();

        let mut outcomes: Vec<Option<FirstPass>> = (0..located.len()).map(|_| None).collect();
        for group_out in group_results {
            for (index, outcome) in group_out? {
                outcomes[index] = Some(outcome);
            }
        }

        // Any follower whose representative widened or hit a limit falls back to independent
        // alignment in parallel for 100% zero loss.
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
                .map_init(AlignStageWorkspace::default, |workspace, &index| {
                    let outcome = self.align_single_first_pass(
                        &batch,
                        &query,
                        &located[index],
                        index,
                        workspace,
                    )?;
                    Ok((index, outcome))
                })
                .collect();
            for result in fallback_results {
                let (index, outcome) = result?;
                outcomes[index] = Some(outcome);
            }
        }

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
        let pending = (!retries.is_empty()).then_some(PendingBatchRetries {
            batch,
            query,
            retries,
        });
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

    /// Runs stage 3 on one deduplication group's representative. When the representative succeeds
    /// without widening or hitting a limit, projects its exact fragments onto all group members;
    /// otherwise marks members for independent fallback alignment.
    fn align_group(
        &self,
        batch: &Batch,
        query: &PreparedQuery,
        located: &[LocatedCandidate],
        group: &DedupGroup,
        workspace: &AlignStageWorkspace,
    ) -> Result<Vec<(usize, FirstPass)>, ScreenError> {
        let rep = &located[group.rep_index];
        if group.members.is_empty() {
            let outcome =
                self.align_single_first_pass(batch, query, rep, group.rep_index, workspace)?;
            return Ok(vec![(group.rep_index, outcome)]);
        }
        let result = entry_fragments(&EntryRequest {
            packed: &rep.packed,
            query,
            located: &rep.located,
            config: self.align,
            rule: self.rule,
            workspace,
            control: self.control,
        });
        let (fragments, align_work, limited) = match result {
            Ok(done) => done,
            Err(error) if error.passed_limit().is_some() => {
                let mut out = Vec::with_capacity(1 + group.members.len());
                out.push((
                    group.rep_index,
                    FirstPass::NeedsRetry {
                        index: group.rep_index,
                        error: ScreenError::AlignStage(error),
                        align: AlignWork::default(),
                    },
                ));
                for member in &group.members {
                    out.push((member.index, FirstPass::Fallback(member.index)));
                }
                return Ok(out);
            }
            Err(error) => return Err(ScreenError::AlignStage(error)),
        };

        let rep_turned = self.turn_fragments(batch, rep.located.entry, &fragments)?;
        let mut out = Vec::with_capacity(1 + group.members.len());
        out.push((
            group.rep_index,
            FirstPass::Done {
                fragments: rep_turned,
                align: align_work,
                limited: limited.is_some(),
            },
        ));

        let can_project = align_work.widenings == 0
            && limited.is_none()
            && group.rep_window.as_ref().is_some_and(|(_, rep_range)| {
                fragments.iter().all(|f| {
                    f.alignment.contig_interval.start >= rep_range.start
                        && f.alignment.contig_interval.end <= rep_range.end
                })
            });
        if !can_project {
            for member in &group.members {
                out.push((member.index, FirstPass::Fallback(member.index)));
            }
            return Ok(out);
        }

        let (_, rep_range) = group.rep_window.as_ref().expect("checked above");
        let scores = &self.align.band.alignment;
        for member in &group.members {
            let member_entry = located[member.index].located.entry;
            let mut projected = Vec::new();
            for fragment in &fragments {
                let mut shifted = fragment.alignment.clone();
                let start = shifted.contig_interval.start - rep_range.start + member.start;
                let end = shifted.contig_interval.end - rep_range.start + member.start;
                shifted.contig_interval = Interval::new(start, end)?;
                for (contig, alignment) in cut_at_contigs(batch, &shifted, scores)? {
                    projected.push(ScreenFragment {
                        entry: member_entry,
                        entry_contig: member.contig,
                        fragment: Fragment {
                            contig_index: contig,
                            query_segments: vec![alignment.query_interval],
                            alignment,
                        },
                    });
                }
            }
            out.push((
                member.index,
                FirstPass::Done {
                    fragments: projected,
                    align: AlignWork::default(),
                    limited: false,
                },
            ));
        }
        Ok(out)
    }

    fn align_single_first_pass(
        &self,
        batch: &Batch,
        query: &PreparedQuery,
        candidate: &LocatedCandidate,
        index: usize,
        workspace: &AlignStageWorkspace,
    ) -> Result<FirstPass, ScreenError> {
        let result = entry_fragments(&EntryRequest {
            packed: &candidate.packed,
            query,
            located: &candidate.located,
            config: self.align,
            rule: self.rule,
            workspace,
            control: self.control,
        });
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
                    fragment: Fragment {
                        contig_index: contig,
                        query_segments: vec![alignment.query_interval],
                        alignment,
                    },
                });
            }
        }
        Ok(turned)
    }
}

/// Exact byte footprint of a `Fragment` matching `align_stage::place::fragment_bytes`.
fn fragment_bytes(fragment: &Fragment) -> usize {
    size_of::<Fragment>()
        + fragment.query_segments.capacity() * size_of::<Interval>()
        + fragment.alignment.runs.capacity() * size_of::<EditRun>()
}

/// The parts of a batch alignment on each piece of the batch, in the coordinates of the assembly
/// contig, turned around so that the entry contig is the query. Returns the assembly contig of
/// each part. Of an alignment that overlapping pieces both hold, only one copy is kept.
pub(super) fn cut_at_contigs(
    batch: &Batch,
    alignment: &Alignment,
    scores: &AlignmentConfig,
) -> Result<Vec<(u32, Alignment)>, ScreenError> {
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
