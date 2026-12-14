//! Stage 3: reads the alignment windows of a located entry, aligns the query there and decides
//! the entry.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

#[cfg(test)]
mod ahead_tests;
mod chains;
mod config;
mod contig;
#[cfg(test)]
mod copy_tests;
#[cfg(test)]
mod dense_tests;
mod paths;
mod place;
mod query;
#[cfg(test)]
mod reach_tests;
#[cfg(test)]
mod tests;
mod walks;
mod window;

pub(crate) use chains::PARALLEL_CHAINS_FROM;
pub use config::{AlignStageConfig, Limit};
pub(crate) use place::fragment_bytes;
pub use query::PreparedQuery;

use super::{LocatedEntry, SearchControl, Stopped};
use crate::align::{
    AlignmentError, AlignmentWorkspace, Anchor, Budgeted, ChainAlignCache, Interval, JoinScratch,
};
use crate::decide::{DecideError, Decision, DecisionRule, Fragment};
use crate::index::{IndexError, PackedSequence};
use crate::storage::lock;
use place::Collected;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::sync::{Mutex, OnceLock};
use thiserror::Error;
use window::PreparedWindow;

/// Why stage 3 could not decide an entry.
#[derive(Debug, Error)]
pub enum AlignStageError {
    #[error(transparent)]
    Stopped(#[from] Stopped),
    #[error(transparent)]
    Index(#[from] IndexError),
    #[error(transparent)]
    Alignment(#[from] AlignmentError),
    #[error(transparent)]
    Decide(#[from] DecideError),
    #[error("the query is empty")]
    EmptyQuery,
    #[error("the stage 3 settings are invalid: {0}")]
    InvalidConfig(&'static str),
    #[error("alignment window {start}..{end} lies outside contig {contig}")]
    WindowOutsideContig { contig: u32, start: u64, end: u64 },
    #[error("{what} need {needed} bytes or bases, more than the limit of {limit}")]
    TooLarge {
        what: &'static str,
        needed: u64,
        limit: u64,
        kind: Limit,
    },
}

impl AlignStageError {
    /// The limit that an entry passed, with the bytes, bases or cells it needed when known;
    /// `None` for an error that is not a limit.
    pub fn passed_limit(&self) -> Option<(Limit, Option<u64>)> {
        match self {
            Self::TooLarge { needed, kind, .. } => Some((*kind, Some(*needed))),
            Self::Alignment(AlignmentError::MatrixTooLarge { cells, .. }) => {
                Some((Limit::Cells, Some(*cells as u64)))
            }
            Self::Alignment(AlignmentError::ChainingBudget(Budgeted::ChainingWork, _)) => {
                Some((Limit::Examined, None))
            }
            Self::Alignment(AlignmentError::ChainingBudget(_, needed)) => {
                Some((Limit::DenseBytes, *needed))
            }
            _ => None,
        }
    }
}

/// Single-pass resident traceback cell budget derived from `memory_budget` and `threads`.
pub(super) fn resident_cell_budget(memory_budget: u64, threads: usize) -> usize {
    let divisor = 4u64.saturating_mul(threads.max(1) as u64);
    usize::try_from(memory_budget / divisor)
        .unwrap_or(usize::MAX)
        .min(32_000_000)
}

/// Reusable buffers of stage 3, kept across entries. The windows of a contig are aligned on
/// several threads, so the buffers are lent to one thread per window; all workers of a search
/// can share one workspace.
#[derive(Default)]
pub struct AlignStageWorkspace {
    idle: OnceLock<Vec<IdleWindows>>,
    cache: OnceLock<ChainAlignCache>,
}

impl AlignStageWorkspace {
    /// Small searches rarely reuse enough chains to pay for hashing each contig.
    pub(super) fn chain_cache(&self, candidates: usize) -> Option<&ChainAlignCache> {
        (candidates >= 512).then(|| self.cache.get_or_init(ChainAlignCache::default))
    }

    /// Drops cached chain alignments when reusing this workspace across unrelated searches.
    #[allow(dead_code)]
    pub(crate) fn clear_cache(&self) {
        if let Some(cache) = self.cache.get() {
            cache.clear();
        }
    }

    /// Runs `work` with buffers that no other thread uses meanwhile.
    fn lend<T>(&self, work: impl FnOnce(&mut WindowWorkspace) -> T) -> T {
        let worker = rayon::current_thread_index();
        let slots = self.idle.get_or_init(|| {
            let count = worker.map_or(1, |_| rayon::current_num_threads());
            (0..count).map(|_| Mutex::default()).collect()
        });
        let idle = || lock(&slots[worker.unwrap_or(0) % slots.len()]);
        let mut buffers = idle().pop().unwrap_or_else(new_window);
        let result = work(&mut buffers);
        let mut idle = idle();
        if idle.len() < 2 {
            idle.push(buffers);
        }
        result
    }
}

#[allow(clippy::vec_box, reason = "Keep join scratch off worker stacks")]
type IdleWindows = Mutex<Vec<Box<WindowWorkspace>>>;

#[inline(never)]
fn new_window() -> Box<WindowWorkspace> {
    Box::default()
}

/// The buffers that aligning one window uses.
#[derive(Default)]
struct WindowWorkspace {
    alignment: AlignmentWorkspace,
    windows: window::WindowBuffers,
    /// Query k-mers near the end of a dense walk, for `gap_continuation`.
    probe: crate::FastMap<u64, (u32, u32)>,
    joins: JoinScratch,
}

/// The work stage 3 did for one entry, for the search summary.
#[derive(Clone, Copy, Debug, Default, Deserialize, Eq, PartialEq, Serialize)]
pub struct AlignWork {
    /// Alignment windows read, counting every widening round.
    pub windows: u64,
    /// Bases read from the packed sequence (about four per byte read).
    pub bases_read: u64,
    /// Anchors found in the windows.
    pub anchors: u64,
    /// Chains and long dense walks aligned.
    pub chains: u64,
    /// Chains and walks not aligned because an earlier alignment already covers them.
    pub redundant_chains: u64,
    /// Alignments made, including those of rounds that widened a window.
    pub alignments: u64,
    /// Widening rounds: a contig aligned again because a window grew.
    pub widenings: u64,
}

impl AlignWork {
    /// Adds the work of another entry.
    pub fn add(&mut self, other: &Self) {
        self.windows += other.windows;
        self.bases_read += other.bases_read;
        self.anchors += other.anchors;
        self.chains += other.chains;
        self.redundant_chains += other.redundant_chains;
        self.alignments += other.alignments;
        self.widenings += other.widenings;
    }
}

/// A located entry after stage 3: its decision, with the mosaic of its fragments.
#[derive(Clone, Debug, PartialEq)]
pub struct AlignedEntry {
    /// The entry's index in the shard.
    pub entry: u32,
    /// Whether the entry is reported, with its mosaic, counts and identity.
    pub decision: Decision,
    /// The work stage 3 did for the entry.
    pub work: AlignWork,
    /// How the entry was decided within its limits, when it was.
    pub limited: Option<Limited>,
}

/// How an entry was decided within its limits, as the last resort when it passed a limit that
/// the memory budget could not raise.
#[derive(Clone, Debug, PartialEq)]
pub struct Limited {
    /// The limit it passed: that of the fragments when some were left out, else the first
    /// limit of a contig left out.
    pub limit: String,
    /// The share of the bytes of its fragments that was kept, 0 to 1, over the contigs aligned.
    pub kept: f64,
    /// Contigs left out, as they passed a limit other than that of the fragments.
    pub left_out_contigs: u32,
}

/// The fragments of an entry (`None` when they cannot reach the coverage), the work, and how
/// the entry was kept within its limits.
type EntryFragments = (Option<Vec<Fragment>>, AlignWork, Option<Limited>);

/// The fragments of each contig of an entry that passed a limit, with the bytes each needed, or
/// `None` for a contig that failed. They stand for the contigs that did not fail in the next try
/// of the entry, when the limit raised there does not change how alignments run.
pub type KeptContigs = Vec<Option<(Vec<Fragment>, usize)>>;

/// Aligns the query in the windows of a located entry of `shard` and decides the entry.
#[cfg(test)]
pub fn align_entry(
    shard: &crate::index::Shard,
    query: &PreparedQuery,
    located: &LocatedEntry,
    config: &AlignStageConfig,
    rule: &DecisionRule,
    workspace: &AlignStageWorkspace,
    control: SearchControl<'_>,
) -> Result<AlignedEntry, AlignStageError> {
    control.check()?;
    let packed = shard.packed(located.entry)?;
    align_packed_entry(
        &EntryRequest {
            packed: &packed,
            query,
            located,
            config,
            rule,
            workspace,
            control,
        },
        None,
        None,
    )
}

/// Aligns the query in the windows of a located entry, read from an open packed sequence (any
/// source, such as S3 or a block cache), and decides the entry from the fragments. Chains and
/// dense walks are aligned per window; a window grows while an alignment reaches its edge.
/// With `kept`, the contigs it holds from the try before are not aligned again, and when the
/// entry passes a limit it gets the fragments of the contigs that did not.
pub(super) fn align_packed_entry(
    request: &EntryRequest<'_>,
    kept: Option<&mut KeptContigs>,
    cache: Option<&ChainAlignCache>,
) -> Result<AlignedEntry, AlignStageError> {
    let EntryRequest {
        packed,
        query,
        located,
        rule,
        control,
        ..
    } = *request;
    let required = rule.min_query_coverage.required_bases(query.length());
    // An entry whose fragments cannot reach the coverage is decided without them.
    let (fragments, work, limited) = request.fragments(Some(required), kept, None, cache)?;
    let fragments = fragments.unwrap_or_default();
    control.check()?;
    let contig_length = |contig: u32| {
        packed
            .contig_range(contig as usize)
            .map_or(0, |range| range.end - range.start)
    };
    let stopped = || control.check().is_err();
    let decided = rule.decide(
        query.length(),
        fragments,
        &query.low_complexity,
        stopped,
        contig_length,
    );
    // A stop inside the decision shows here as `Stopped`.
    control.check()?;
    let decision = decided?;
    Ok(AlignedEntry {
        entry: located.entry,
        decision,
        work,
        limited,
    })
}

/// Optional precomputed Round-1 anchors for windows of one entry, keyed by `(contig, range)`.
/// Widened rounds have a different range and automatically miss this lookup, falling back to a
/// fresh anchor scan.
#[derive(Clone, Copy)]
pub(crate) enum EntryAnchors<'a> {
    Single {
        contig: u32,
        start: u64,
        end: u64,
        anchors: &'a [Anchor],
    },
    Many(&'a crate::FastMap<(u32, u64, u64), &'a [Anchor]>),
}

impl<'a> EntryAnchors<'a> {
    pub(super) fn get(&self, contig: u32, range: &std::ops::Range<u64>) -> Option<&'a [Anchor]> {
        match *self {
            Self::Single {
                contig: c,
                start,
                end,
                anchors,
            } if c == contig && start == range.start && end == range.end => Some(anchors),
            Self::Single { .. } => None,
            Self::Many(map) => map.get(&(contig, range.start, range.end)).copied(),
        }
    }
}

/// Aligns the query in the windows of a located entry and returns the fragments without a
/// decision, for callers that decide over other units, such as the screen, and how the entry was
/// kept within its limits. The fragment limits of `rule` still apply to dense walks.
pub fn entry_fragments(
    request: &EntryRequest<'_>,
) -> Result<(Vec<Fragment>, AlignWork, Option<Limited>), AlignStageError> {
    fragments_with_anchors(request, None)
}

/// As `entry_fragments`, reusing precomputed full-window Round-1 anchors when supplied.
pub(crate) fn fragments_with_anchors(
    request: &EntryRequest<'_>,
    precomputed: Option<EntryAnchors<'_>>,
) -> Result<(Vec<Fragment>, AlignWork, Option<Limited>), AlignStageError> {
    // Screens already deduplicate windows before requesting fragments.
    let (fragments, work, limited) = request.fragments(None, None, precomputed, None)?;
    Ok((fragments.unwrap_or_default(), work, limited))
}

/// Prepared windows an entry keeps at once while its reach is computed; past them, a contig's
/// windows are read again when it is aligned.
const KEPT_PREPARED_BYTES: usize = 256 << 20;

/// Batches in which the contigs of an entry are aligned between checks of its reach.
const REACH_BATCHES: usize = 64;

/// The fewest contigs of one batch, so that the threads stay busy.
const LEAST_BATCH: usize = 16;

/// One located entry with everything its contigs are aligned with: the open packed sequence of
/// the entry (any source, such as S3 or a block cache), the query prepared for stage 3, and the
/// settings, buffers and control of the search.
#[derive(Clone, Copy)]
pub struct EntryRequest<'a> {
    pub packed: &'a PackedSequence,
    pub query: &'a PreparedQuery,
    pub located: &'a LocatedEntry,
    pub config: &'a AlignStageConfig,
    pub rule: &'a DecisionRule,
    pub workspace: &'a AlignStageWorkspace,
    pub control: SearchControl<'a>,
}

/// The prepared round of a contig, with the query bases it can reach when that is asked.
type PreparedContig = (contig::ContigRound, Option<Vec<Interval>>);

/// The fragments of a contig, or why it failed.
type ContigResult = Result<Vec<Fragment>, AlignStageError>;

impl EntryRequest<'_> {
    fn job<'a>(
        &'a self,
        contig: u32,
        precomputed: Option<EntryAnchors<'a>>,
    ) -> Result<contig::ContigJob<'a>, AlignStageError> {
        let Self {
            packed,
            query,
            config,
            rule,
            control,
            ..
        } = *self;
        contig::ContigJob::new(packed, contig, query, config, rule, precomputed, control)
    }

    /// The fragments of the entry in contig order. With `required`, `None` when the fragments
    /// cannot cover that many query bases: the contigs not aligned yet are counted by their
    /// reach, and the entry stops once aligned and unaligned contigs together fall short. Within
    /// limits, the fragments of the highest scores are kept and contigs that pass another limit
    /// are left out. `kept` is as for `align_packed_entry`.
    fn fragments(
        &self,
        required: Option<u64>,
        mut kept: Option<&mut KeptContigs>,
        precomputed: Option<EntryAnchors<'_>>,
        cache: Option<&ChainAlignCache>,
    ) -> Result<EntryFragments, AlignStageError> {
        let config = self.config;
        config.validate()?;
        self.rule.validate()?;
        self.query.check(config)?;
        let required = required.filter(|_| !self.query.circular());
        let windows = &self.located.alignment_windows;
        let mut reused = kept.as_deref_mut().map_or_else(Vec::new, std::mem::take);
        if reused.len() != windows.len() {
            reused = (0..windows.len()).map(|_| None).collect();
        }
        // The bytes of the fragments of each contig, kept or not.
        let mut needed: Vec<usize> = (reused.iter())
            .map(|reused| reused.as_ref().map_or(0, |(_, bytes)| *bytes))
            .collect();
        let (mut rounds, mut results, mut work) = self.prepare(required, reused, precomputed);
        let reached = self.align_batches(
            &mut rounds,
            &mut results,
            &mut needed,
            &mut work,
            required,
            precomputed,
            cache,
        );
        if !reached {
            return Ok((None, work, None));
        }
        // The first contig that failed fails the entry, as `collect` would find. When it passed a
        // limit, the lists of the contigs that did not fail are kept for the next try.
        let failed = (results.iter()).position(|result| matches!(result, Some(Err(_))));
        if let (Some(kept), Some(failed), false) = (kept, failed, config.keep_within_limits)
            && let Some(Err(failure)) = results[failed].take()
        {
            if failure.passed_limit().is_some() {
                *kept = (results.into_iter().zip(needed))
                    .map(|(result, bytes)| match result {
                        Some(Ok(list)) => Some((list, bytes)),
                        _ => None,
                    })
                    .collect();
            }
            return Err(failure);
        }
        // Their fragments are added in contig order, so the limit acts as on one thread.
        let (list, limited) = Self::collect(config, results, needed)?;
        Ok((Some(list), work, limited))
    }

    /// The contigs of the entry prepared on all threads: the round of each contig to align, with
    /// the query bases it can reach when `required` is given, or its result when it needs no
    /// alignment, as `reused` holds its list or its preparation failed; and the work done.
    fn prepare(
        &self,
        required: Option<u64>,
        reused: KeptContigs,
        precomputed: Option<EntryAnchors<'_>>,
    ) -> (
        Vec<Option<PreparedContig>>,
        Vec<Option<ContigResult>>,
        AlignWork,
    ) {
        let (workspace, control) = (self.workspace, self.control);
        let windows = &self.located.alignment_windows;
        let prepared_bytes = std::sync::atomic::AtomicUsize::new(0);
        // Contigs are prepared and aligned on all threads, as an entry may hold thousands of
        // contigs with one window each. A kept list is moved, so its fragments keep the bytes
        // they hold and are charged as when aligned.
        let prepare =
            |(windows, reused): (&super::ContigWindows, Option<(Vec<Fragment>, usize)>)| {
                let mut work = AlignWork::default();
                if let Some((list, _)) = reused {
                    return (None, Some(Ok(list)), work);
                }
                let round = control
                    .check()
                    .map_err(AlignStageError::from)
                    .and_then(|()| {
                        let job = self.job(windows.contig, precomputed)?;
                        // Without a coverage to reach the windows are read once, when aligned.
                        if required.is_none() {
                            return Ok((job.unread(&windows.ranges)?, None));
                        }
                        let mut round = job.prepare(&windows.ranges, workspace, &mut work)?;
                        let reach =
                            required.and(round.prepared.as_deref().and_then(|p| job.reach(p)));
                        let bytes = round
                            .prepared
                            .iter()
                            .flatten()
                            .map(PreparedWindow::bytes)
                            .sum();
                        let order = std::sync::atomic::Ordering::Relaxed;
                        if prepared_bytes.fetch_add(bytes, order) + bytes > KEPT_PREPARED_BYTES {
                            round.prepared = None;
                            prepared_bytes.fetch_sub(bytes, order);
                        }
                        Ok((round, reach))
                    });
                match round {
                    Ok(round) => (Some(round), None, work),
                    Err(error) => (None, Some(Err(error)), work),
                }
            };
        let prepared: Vec<_> = if windows.len() <= 1 {
            windows.iter().zip(reused).map(prepare).collect()
        } else {
            windows
                .par_iter()
                .zip(reused.into_par_iter())
                .map(prepare)
                .collect()
        };
        let (mut rounds, mut results) = (Vec::new(), Vec::new());
        let mut work = AlignWork::default();
        for (round, result, contig_work) in prepared {
            rounds.push(round);
            results.push(result);
            work.add(&contig_work);
        }
        (rounds, results, work)
    }

    /// Aligns the prepared `rounds` in batches, contigs that may still grow first, then those
    /// that reach the most query bases, and puts the result of each and the bytes it needed in
    /// place. False when the entry stops, as the contigs fall short of `required` query bases.
    #[allow(clippy::too_many_arguments)]
    fn align_batches(
        &self,
        rounds: &mut [Option<PreparedContig>],
        results: &mut [Option<ContigResult>],
        needed: &mut [usize],
        work: &mut AlignWork,
        required: Option<u64>,
        precomputed: Option<EntryAnchors<'_>>,
        cache: Option<&ChainAlignCache>,
    ) -> bool {
        let (config, workspace, control) = (self.config, self.workspace, self.control);
        let windows = &self.located.alignment_windows;
        let mut order: Vec<usize> = (0..rounds.len()).collect();
        order.sort_by_key(|&at| match &rounds[at] {
            Some((_, reach)) => (
                reach.is_some(),
                std::cmp::Reverse(reach.as_deref().map_or(0, Interval::total_length)),
            ),
            None => (false, std::cmp::Reverse(0)),
        });
        let batch = order.len().div_ceil(REACH_BATCHES).max(LEAST_BATCH);
        for part in order.chunks(batch) {
            if required.is_some_and(|required| Self::short_of(rounds, results, required)) {
                return false;
            }
            let taken: Vec<(usize, contig::ContigRound)> = (part.iter())
                .filter_map(|&at| Some((at, rounds[at].take()?.0)))
                .collect();
            let align = |(at, contig_round): (usize, contig::ContigRound)| {
                let mut contig_work = AlignWork::default();
                let mut fragments = collected(config);
                let result = control
                    .check()
                    .map_err(AlignStageError::from)
                    .and_then(|()| self.job(windows[at].contig, precomputed))
                    .and_then(|mut job| {
                        job.cache = cache;
                        job.finish(contig_round, workspace, &mut fragments, &mut contig_work)
                    });
                let bytes = fragments.needed();
                (
                    at,
                    result.and_then(|()| fragments.into_list()),
                    bytes,
                    contig_work,
                )
            };
            let aligned: Vec<_> = if taken.len() <= 1 {
                taken.into_iter().map(align).collect()
            } else {
                taken.into_par_iter().map(align).collect()
            };
            for (at, result, bytes, contig_work) in aligned {
                work.add(&contig_work);
                needed[at] = bytes;
                results[at] = Some(result);
            }
        }
        true
    }

    /// The fragments of the aligned contigs, whose `results` needed `needed` bytes each, added in
    /// contig order, and how they were kept within the limits of `config`.
    fn collect(
        config: &AlignStageConfig,
        results: Vec<Option<ContigResult>>,
        needed: Vec<usize>,
    ) -> Result<(Vec<Fragment>, Option<Limited>), AlignStageError> {
        let within = config.keep_within_limits;
        let mut fragments = collected(config);
        let (mut entry_needed, mut left_out, mut passed) = (0, 0, None);
        let results = results.into_iter().zip(needed);
        for (result, bytes) in results.filter_map(|(result, bytes)| Some((result?, bytes))) {
            let list = match result {
                Ok(list) => list,
                // The last resort leaves out a contig that passes a limit.
                Err(error) if within && error.passed_limit().is_some() => {
                    left_out += 1;
                    passed.get_or_insert_with(|| error.to_string());
                    continue;
                }
                Err(error) => return Err(error),
            };
            entry_needed += bytes;
            for fragment in list {
                fragments.push(fragment);
            }
        }
        let list = fragments.into_list()?;
        let kept: usize = list.iter().map(place::fragment_bytes).sum();
        let limited = (within && (kept < entry_needed || left_out > 0)).then(|| {
            let limit = match passed {
                Some(passed) if kept >= entry_needed => passed,
                _ => AlignStageError::TooLarge {
                    what: "the fragments of one entry",
                    needed: entry_needed as u64,
                    limit: config.max_fragment_bytes as u64,
                    kind: Limit::FragmentBytes,
                }
                .to_string(),
            };
            Limited {
                limit,
                kept: match entry_needed {
                    0 => 1.0,
                    needed => kept as f64 / needed as f64,
                },
                left_out_contigs: left_out,
            }
        });
        Ok((list, limited))
    }

    /// Whether the aligned fragments and the reach of the contigs not aligned yet cover fewer
    /// than `required` query bases. Never after a contig failed, so failures stay as they are.
    fn short_of(
        rounds: &[Option<PreparedContig>],
        results: &[Option<ContigResult>],
        required: u64,
    ) -> bool {
        let mut covered = Vec::new();
        for (round, result) in rounds.iter().zip(results) {
            match (round, result) {
                (Some((_, Some(reach))), _) => covered.extend_from_slice(reach),
                (Some((_, None)), _) | (None, Some(Err(_))) => return false,
                (None, None) => {}
                (None, Some(Ok(fragments))) => covered.extend(
                    fragments
                        .iter()
                        .flat_map(|fragment| fragment.query_segments.iter().copied()),
                ),
            }
        }
        Interval::total_length(&Interval::union(covered)) < required
    }
}

/// The collection of the fragments of a contig or an entry under `config`.
fn collected(config: &AlignStageConfig) -> Collected {
    if config.keep_within_limits {
        Collected::keeping_best(config.max_fragment_bytes)
    } else {
        Collected::new(config.max_fragment_bytes)
    }
}
