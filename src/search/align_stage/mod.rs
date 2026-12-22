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
mod reuse;
#[cfg(test)]
mod reuse_tests;
#[cfg(test)]
mod tests;
mod walks;
mod window;

pub(crate) use chains::PARALLEL_CHAINS_FROM;
pub use config::{AlignStageConfig, Limit};
pub(crate) use place::fragment_bytes;
pub use query::PreparedQuery;
pub(crate) use reuse::{ExactReuse, ReuseCounts};

use super::{LocatedEntry, SearchControl, Stopped};
use crate::align::{
    AlignmentError, AlignmentWorkspace, Anchor, Budgeted, ChainAlignCache, DRIFT_MARGIN, Interval,
    JoinScratch, forward_extent, split_by_drift,
};
use crate::decide::{DecideError, Decision, DecisionRule, Fragment};
use crate::index::{ExactKey, IndexError, PackedSequence};
use crate::storage::lock;
use place::Collected;
use rayon::prelude::*;
use reuse::{
    ChainBand, Claim, ClaimKind, ContigInput, CopyInput, CopySpan, LiftMeta, Reused, TileProbe,
};
use serde::{Deserialize, Serialize};
use std::ops::Range;
use std::sync::{Arc, Mutex, OnceLock};
use thiserror::Error;
use window::{CopyProof, RoundWindow};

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
}

impl AlignStageWorkspace {
    // Cache keys include the query table ID. A finished search can release the whole cache.
    pub(super) fn chain_cache(candidates: usize, memory: u64) -> Option<ChainAlignCache> {
        (candidates >= 512).then(|| ChainAlignCache::for_search(memory))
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
        buffers.alignment.shrink_idle();
        buffers.windows.trim_bases();
        let mut idle = idle();
        if idle.is_empty() {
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
    decide_entry(request, kept, cache, None, Vec::new(), true)
}

/// As `align_packed_entry`, letting the outer search scheduler gate nested Rayon parallelism.
pub(super) fn align_entry_par(
    request: &EntryRequest<'_>,
    kept: Option<&mut KeptContigs>,
    cache: Option<&ChainAlignCache>,
    parallel: bool,
) -> Result<AlignedEntry, AlignStageError> {
    decide_entry(request, kept, cache, None, Vec::new(), parallel)
}

/// As `align_packed_entry`, where a contig whose complete input another contig of the search
/// already aligned takes that result. `None` with `defer` while another worker aligns an equal
/// contig: the entry aligns again later. Without `bases`, contigs claim by copy keys alone.
pub(super) fn align_shared_entry(
    request: &EntryRequest<'_>,
    cache: Option<&ChainAlignCache>,
    reuse: &ExactReuse,
    (defer, bases, parallel): (bool, bool, bool),
) -> Result<Option<AlignedEntry>, AlignStageError> {
    // A circular query reads its windows only when it aligns them, so it takes no part.
    let (reuse, claims) = match request.query.circular() {
        true => (None, Vec::new()),
        false => match request.claim_contigs(reuse, defer, bases, parallel) {
            Some(claims) => (Some(reuse), claims),
            None => return Ok(None),
        },
    };
    decide_entry(request, None, cache, reuse, claims, parallel).map(Some)
}

/// Aligns and decides one entry with the reuse claims of its contigs, if any.
fn decide_entry<'r>(
    request: &EntryRequest<'_>,
    kept: Option<&mut KeptContigs>,
    cache: Option<&ChainAlignCache>,
    reuse: Option<&'r ExactReuse>,
    claims: Vec<Claim<'r>>,
    parallel: bool,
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
    let (fragments, work, limited) =
        request.fragments(Some(required), kept, None, cache, reuse, claims, parallel)?;
    let mut fragments = fragments.unwrap_or_default();
    control.check()?;
    // Clusters may reorder contigs for compression; map them back to input order before deciding
    // so multi-copy tie-breaking and alternative order match input order on every assembler.
    let reordered = reorder_contigs(packed.contig_order(), &mut fragments);
    let stored = |contig: u32| reordered.get(contig as usize).copied().unwrap_or(contig);
    let contig_length = |contig: u32| {
        packed
            .contig_range(stored(contig) as usize)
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
    let mut decision = decided?;
    let mosaic = &mut decision.mosaic;
    let primary = mosaic
        .primary
        .iter_mut()
        .map(|selected| &mut selected.fragment);
    for fragment in primary.chain(&mut mosaic.alternatives) {
        fragment.contig_index = stored(fragment.contig_index);
    }
    Ok(AlignedEntry {
        entry: located.entry,
        decision,
        work,
        limited,
    })
}

/// Renumbers the contigs of `fragments` by `input_order` and gives the stored contig of each new
/// rank; empty when contigs are already in input order or lie on one contig.
fn reorder_contigs(input_order: &[u32], fragments: &mut [Fragment]) -> Vec<u32> {
    if input_order.is_empty() {
        return Vec::new();
    }
    let mut contigs: Vec<u32> = fragments.iter().map(|f| f.contig_index).collect();
    contigs.sort_unstable();
    contigs.dedup();
    if contigs.len() < 2 {
        return Vec::new();
    }
    let mut order = contigs.clone();
    order.sort_by_key(|&contig| (input_order[contig as usize], contig));
    let mut number = vec![0; contigs.len()];
    for (rank, contig) in order.iter().enumerate() {
        number[contigs.binary_search(contig).unwrap_or_default()] = rank as u32;
    }
    for fragment in fragments {
        let at = contigs.binary_search(&fragment.contig_index);
        fragment.contig_index = number[at.unwrap_or_default()];
    }
    order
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
    fragments_with_anchors(request, None, None)
}

/// As `entry_fragments`, reusing precomputed full-window Round-1 anchors when supplied.
pub(crate) fn fragments_with_anchors(
    request: &EntryRequest<'_>,
    precomputed: Option<EntryAnchors<'_>>,
    cache: Option<&ChainAlignCache>,
) -> Result<(Vec<Fragment>, AlignWork, Option<Limited>), AlignStageError> {
    let (fragments, work, limited) =
        request.fragments(None, None, precomputed, cache, None, Vec::new(), true)?;
    Ok((fragments.unwrap_or_default(), work, limited))
}

/// Prepared windows an entry keeps at once while its reach is computed; past them, a contig's
/// windows are read again when it is aligned.
const KEPT_PREPARED_BYTES: usize = 256 << 20;

/// Window bases of one entry read up front for reuse keys; contigs past them align on their own.
const REUSE_ENTRY_BASES: u64 = 64 << 20;

/// Contigs that looking up the bases of one contig decodes on average, half a block of a contig
/// table: an entry whose windowed contigs would decode more decodes all of its table at once.
const LOOKUP_CONTIGS: usize = 128;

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

/// Fragments of one contig, carrying original byte charges when replayed from reuse.
struct ContigList {
    fragments: Vec<Fragment>,
    charges: Vec<usize>,
}

/// The fragments of a contig, or why it failed.
type ContigResult = Result<ContigList, AlignStageError>;

/// What preparing a contig that leads its reuse class gave, kept for its result.
struct Prepared {
    work: AlignWork,
    reach: Option<Vec<Interval>>,
    bytes: usize,
    lift: Option<LiftMeta>,
}

/// The reuse claim of one contig, with its preparation once it leads.
type ContigClaim<'r> = (Claim<'r>, Option<Prepared>);

/// How a contig enters reuse: fully proven empty, lifted from a shifted leader, by bases, by
/// reference copy with optional bases, or by copy key alone.
enum ContigKey {
    Empty(Vec<(Range<u64>, usize)>),
    EmptyOne(Range<u64>, usize),
    Lifted(Arc<Reused>),
    Bases(ContigInput),
    Copy(CopyInput, Option<ContigInput>),
    Keyed(CopyInput),
}

/// Outcome of reading unproven windows of a contig while checking each for emptiness first.
enum PartialRead {
    AllEmpty,
    Input(ContigInput),
    Failed,
}

/// Pre-claim plan for one contig, preserving partial empty proofs and per-window copy spans.
struct ContigPlan {
    key: Option<ContigKey>,
    base: u64,
    length: Option<u64>,
    proofs: Vec<(Range<u64>, usize)>,
    copied: Vec<Option<CopySpan>>,
}

impl ContigPlan {
    fn own(length: Option<u64>) -> Self {
        Self {
            key: None,
            base: 0,
            length,
            proofs: Vec::new(),
            copied: Vec::new(),
        }
    }

    fn proven_one(range: Range<u64>, anchors: usize, length: u64) -> Self {
        let base = range.start;
        Self {
            key: Some(ContigKey::EmptyOne(range, anchors)),
            base,
            length: Some(length),
            proofs: Vec::new(),
            copied: Vec::new(),
        }
    }
}

impl EntryRequest<'_> {
    /// The job of a contig, whose length a prepared round may already hold.
    fn job<'a>(
        &'a self,
        contig: u32,
        precomputed: Option<EntryAnchors<'a>>,
        length: Option<u64>,
    ) -> Result<contig::ContigJob<'a>, AlignStageError> {
        let Self {
            packed,
            query,
            config,
            rule,
            control,
            ..
        } = *self;
        let Some(length) = length else {
            return contig::ContigJob::new(
                packed,
                contig,
                query,
                config,
                rule,
                precomputed,
                control,
            );
        };
        Ok(contig::ContigJob::sized(
            packed,
            contig,
            length,
            query,
            config,
            rule,
            precomputed,
            control,
        ))
    }

    /// The fragments of the entry in contig order. With `required`, `None` when the fragments
    /// cannot cover that many query bases: the contigs not aligned yet are counted by their
    /// reach, and the entry stops once aligned and unaligned contigs together fall short. Within
    /// limits, the fragments of the highest scores are kept and contigs that pass another limit
    /// are left out. `kept` is as for `align_packed_entry`.
    #[allow(clippy::too_many_arguments)]
    fn fragments<'r>(
        &self,
        required: Option<u64>,
        mut kept: Option<&mut KeptContigs>,
        precomputed: Option<EntryAnchors<'_>>,
        cache: Option<&ChainAlignCache>,
        reuse: Option<&'r ExactReuse>,
        claims: Vec<Claim<'r>>,
        parallel: bool,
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
        let mut claims = match claims.len() == windows.len() && required.is_some() {
            true => claims,
            false => (0..windows.len()).map(|_| Claim::own()).collect(),
        };
        if claims.iter().all(|claim| claim.length.is_none()) {
            for (claim, length) in claims.iter_mut().zip(self.contig_lengths()) {
                claim.length = length;
            }
        }
        let (mut rounds, mut results, mut work, mut claims) =
            self.prepare(required, reused, precomputed, reuse, claims, parallel);
        let reached = self.align_batches(
            &mut rounds,
            &mut results,
            &mut needed,
            &mut work,
            required,
            precomputed,
            cache,
            reuse,
            &mut claims,
            parallel,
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
                        Some(Ok(list)) => Some((list.fragments, bytes)),
                        _ => None,
                    })
                    .collect();
            }
            return Err(failure);
        }
        // Their fragments are added in contig order, so the limit acts as on one thread.
        let (list, limited) = self.collect(results, needed)?;
        Ok((Some(list), work, limited))
    }

    /// The contigs prepared on all threads: the round of each contig to align, with the query
    /// bases it can reach when `required` is given, or its result when `reused` holds its list or
    /// its preparation failed; the work done. A hit on a done class takes its reach and work.
    #[allow(clippy::type_complexity)]
    fn prepare<'r>(
        &self,
        required: Option<u64>,
        reused: KeptContigs,
        precomputed: Option<EntryAnchors<'_>>,
        reuse: Option<&'r ExactReuse>,
        claims: Vec<Claim<'r>>,
        parallel: bool,
    ) -> (
        Vec<Option<PreparedContig>>,
        Vec<Option<ContigResult>>,
        AlignWork,
        Vec<ContigClaim<'r>>,
    ) {
        let (workspace, control) = (self.workspace, self.control);
        let windows = &self.located.alignment_windows;
        let prepared_bytes = std::sync::atomic::AtomicUsize::new(0);
        let order = std::sync::atomic::Ordering::Relaxed;
        // Contigs are prepared and aligned on all threads, as an entry may hold thousands of
        // contigs with one window each. A kept list is moved, so its fragments keep the bytes
        // they hold and are charged as when aligned.
        let prepare = |((windows, reused), mut claim): (
            (&super::ContigWindows, Option<(Vec<Fragment>, usize)>),
            Claim<'r>,
        )| {
            let mut work = AlignWork::default();
            if let Some((list, _)) = reused {
                let list = ContigList {
                    fragments: list,
                    charges: Vec::new(),
                };
                return (None, Some(Ok(list)), work, (claim, None));
            }
            if let ClaimKind::Hit(done) = &claim.kind {
                // Its windows count as held, so the other contigs keep theirs as without reuse.
                let bytes = done.prepared_bytes;
                if prepared_bytes.fetch_add(bytes, order) + bytes > KEPT_PREPARED_BYTES {
                    prepared_bytes.fetch_sub(bytes, order);
                }
                let (round, work) = (
                    (contig::ContigRound::reused(), done.reach.clone()),
                    done.prepare_work,
                );
                return (Some(round), None, work, (claim, None));
            }
            if let ClaimKind::ProvenOne(range, anchors) = &claim.kind {
                let bytes = (range.end - range.start) as usize;
                if required.is_some() && bytes <= self.config.max_prepared_bytes {
                    if let Err(stopped) = control.check() {
                        return (None, Some(Err(stopped.into())), work, (claim, None));
                    }
                    if prepared_bytes.fetch_add(bytes, order) + bytes > KEPT_PREPARED_BYTES {
                        prepared_bytes.fetch_sub(bytes, order);
                    }
                    let _ = window::empty_window(
                        self.packed,
                        windows.contig,
                        range.clone(),
                        self.query,
                        self.config,
                        *anchors,
                        &mut work,
                    );
                    let empty = ContigList {
                        fragments: Vec::new(),
                        charges: Vec::new(),
                    };
                    return (None, Some(Ok(empty)), work, (claim, None));
                }
            }
            if let ClaimKind::Proven(proofs) = &claim.kind {
                let bytes: usize = proofs
                    .iter()
                    .map(|(range, _)| (range.end - range.start) as usize)
                    .sum();
                if required.is_some() && bytes <= self.config.max_prepared_bytes {
                    if let Err(stopped) = control.check() {
                        return (None, Some(Err(stopped.into())), work, (claim, None));
                    }
                    if prepared_bytes.fetch_add(bytes, order) + bytes > KEPT_PREPARED_BYTES {
                        prepared_bytes.fetch_sub(bytes, order);
                    }
                    for (range, anchors) in proofs {
                        let _ = window::empty_window(
                            self.packed,
                            windows.contig,
                            range.clone(),
                            self.query,
                            self.config,
                            *anchors,
                            &mut work,
                        );
                    }
                    let empty = ContigList {
                        fragments: Vec::new(),
                        charges: Vec::new(),
                    };
                    return (None, Some(Ok(empty)), work, (claim, None));
                }
            }
            let one_proof = match &claim.kind {
                ClaimKind::ProvenOne(range, anchors) => Some((range.clone(), *anchors)),
                _ => None,
            };
            let mut held = None;
            let round = control
                .check()
                .map_err(AlignStageError::from)
                .and_then(|()| {
                    let mut job = self.job(windows.contig, precomputed, claim.length)?;
                    job.preread = claim.input.as_deref().map(|input| (input, claim.base));
                    job.proven = match &claim.kind {
                        ClaimKind::Proven(proofs) => Some(proofs.as_slice()),
                        ClaimKind::ProvenOne(_, _) => one_proof.as_ref().map(std::slice::from_ref),
                        _ => claim.empty.as_deref(),
                    };
                    job.empty_cache = reuse
                        .filter(|_| !claim.copied.is_empty())
                        .map(|r| (r, &claim.copied[..]));
                    job.parallel = parallel;
                    // Without a coverage to reach the windows are read once, when aligned.
                    if required.is_none() {
                        return Ok((job.unread(&windows.ranges)?, None));
                    }
                    let mut round = job.prepare(&windows.ranges, workspace, &mut work)?;
                    let reach = required.and(round.prepared.as_deref().and_then(|p| job.reach(p)));
                    let bytes = round
                        .prepared
                        .iter()
                        .flatten()
                        .map(RoundWindow::bytes)
                        .sum();
                    let keep =
                        prepared_bytes.fetch_add(bytes, order) + bytes <= KEPT_PREPARED_BYTES;
                    if !keep {
                        prepared_bytes.fetch_sub(bytes, order);
                    }
                    // Empty short-query keyed leads cached in `empties` need no `classes` slot.
                    if let (Some(reuse), Some(prepared)) = (reuse, round.prepared.as_deref())
                        && work.widenings == 0
                        && matches!(claim.kind, ClaimKind::Lead(_))
                        && reuse.is_selective()
                        && !prepared.is_empty()
                        && prepared.iter().all(RoundWindow::is_empty)
                        && !claim.copied.is_empty()
                        && claim
                            .copied
                            .iter()
                            .all(|c| c.is_some_and(|span| reuse.empty_anchors(span).is_some()))
                    {
                        claim.kind = ClaimKind::Own;
                    }
                    let lift = if matches!(claim.kind, ClaimKind::Lead(_))
                        && work.widenings == 0
                        && windows.ranges.len() == 1
                        && let [Some(copy_span)] = claim.copied.as_slice()
                        && let Some([RoundWindow::Read(win)]) = round.prepared.as_deref()
                    {
                        self.lift_meta(windows.contig, *copy_span, win)
                    } else {
                        None
                    };
                    if !keep {
                        round.prepared = None;
                    }
                    if matches!(claim.kind, ClaimKind::Lead(_)) {
                        let reach = reach.clone();
                        held = Some(Prepared {
                            work,
                            reach,
                            bytes,
                            lift,
                        });
                    }
                    Ok((round, reach))
                });
            match round {
                Ok(round) => (Some(round), None, work, (claim, held)),
                Err(error) => (None, Some(Err(error)), work, (claim, None)),
            }
        };
        // Avoid spawning nested Rayon tasks when outer workers are busy or <= 1 contig prepares.
        let heavy = if !parallel {
            0
        } else {
            claims
                .iter()
                .zip(&reused)
                .filter(|(c, r)| {
                    r.is_none()
                        && !matches!(
                            c.kind,
                            ClaimKind::Hit(_) | ClaimKind::Proven(_) | ClaimKind::ProvenOne(_, _)
                        )
                })
                .count()
        };
        let (mut rounds, mut results, mut out_claims) = (
            Vec::with_capacity(windows.len()),
            Vec::with_capacity(windows.len()),
            Vec::with_capacity(windows.len()),
        );
        let mut work = AlignWork::default();
        if heavy <= 1 {
            for item in windows.iter().zip(reused).zip(claims) {
                let (round, result, contig_work, claim) = prepare(item);
                rounds.push(round);
                results.push(result);
                out_claims.push(claim);
                work.add(&contig_work);
            }
        } else {
            let prepared: Vec<_> = windows
                .par_iter()
                .zip(reused.into_par_iter())
                .zip(claims.into_par_iter())
                .map(prepare)
                .collect();
            for (round, result, contig_work, claim) in prepared {
                rounds.push(round);
                results.push(result);
                out_claims.push(claim);
                work.add(&contig_work);
            }
        }
        (rounds, results, work, out_claims)
    }

    /// Aligns the prepared `rounds` in batches, contigs that may still grow first, then those
    /// that reach the most query bases, and puts each result and its bytes in place. False when
    /// the contigs fall short of `required` query bases. Hits take and leads give class results.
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
        reuse: Option<&ExactReuse>,
        claims: &mut [ContigClaim<'_>],
        parallel: bool,
    ) -> bool {
        if rounds.iter().all(Option::is_none) {
            return !required.is_some_and(|required| Self::short_of(rounds, results, required));
        }
        let (config, workspace, control) = (self.config, self.workspace, self.control);
        let windows = &self.located.alignment_windows;
        let mut order: Vec<usize> = (0..rounds.len())
            .filter(|&at| rounds[at].is_some())
            .collect();
        order.sort_by_key(|&at| match &rounds[at] {
            Some((_, reach)) => (
                reach.is_some(),
                std::cmp::Reverse(reach.as_deref().map_or(0, Interval::total_length)),
            ),
            None => (false, std::cmp::Reverse(0)),
        });
        let batch = order.len().div_ceil(REACH_BATCHES).max(LEAST_BATCH);
        let mut checked = false;
        for part in order.chunks(batch) {
            if !checked {
                if required.is_some_and(|required| Self::short_of(rounds, results, required)) {
                    return false;
                }
                checked = true;
            }
            let taken: Vec<_> = (part.iter())
                .filter_map(|&at| {
                    let round = rounds[at].take()?.0;
                    let claim = std::mem::replace(&mut claims[at], (Claim::own(), None));
                    Some((at, round, claim))
                })
                .collect();
            if taken.is_empty() {
                continue;
            }
            checked = false;
            let align = |(at, contig_round, (claim, held)): (
                usize,
                contig::ContigRound,
                ContigClaim<'_>,
            )| {
                let mut contig_work = AlignWork::default();
                if let ClaimKind::Hit(done) = &claim.kind {
                    let result = control.check().map_err(AlignStageError::from);
                    let list = result.map(|()| ContigList {
                        fragments: done.fragments_on(windows[at].contig, claim.base),
                        charges: done.charges.clone(),
                    });
                    return (at, list, done.needed, done.finish_work);
                }
                let mut fragments = collected(config);
                let length = contig_round.contig_length;
                let result = control
                    .check()
                    .map_err(AlignStageError::from)
                    .and_then(|()| self.job(windows[at].contig, precomputed, length))
                    .and_then(|mut job| {
                        job.cache = cache;
                        job.parallel = parallel;
                        job.finish(contig_round, workspace, &mut fragments, &mut contig_work)
                    });
                let bytes = fragments.needed();
                let list = result.and_then(|()| fragments.into_list());
                // Only a closed contig examined nothing beyond its input.
                if let (ClaimKind::Lead(lead), Ok(list), Some(held)) = (claim.kind, &list, held)
                    && held.work.widenings == 0
                    && contig_work.widenings == 0
                    && list
                        .iter()
                        .all(|f| f.alignment.contig_interval.start >= claim.base)
                {
                    let charges: Vec<usize> = list.iter().map(place::fragment_bytes).collect();
                    if let (Some(reuse), Some(mut meta)) = (reuse, held.lift) {
                        let copy = meta.copy;
                        let qlen = self.query.length();
                        let match_s = self.config.band.alignment.match_score;
                        let mut exact_need = None;
                        let mut valid = true;
                        for f in list {
                            let iv = f.alignment.contig_interval;
                            let w_lo = iv.start - claim.base;
                            let w_hi = iv.end - claim.base;
                            if w_hi > copy.end - copy.start {
                                valid = false;
                                break;
                            }
                            let (r_lo, r_hi) = if copy.reverse {
                                (copy.end - w_hi, copy.end - w_lo)
                            } else {
                                (copy.start + w_lo, copy.start + w_hi)
                            };
                            meta.occ.start = meta.occ.start.min(r_lo);
                            meta.occ.end = meta.occ.end.max(r_hi);
                            if meta.single_diag
                                && list.len() == 1
                                && f.alignment.query_interval.start == 0
                                && f.alignment.query_interval.end == qlen
                                && i64::from(f.alignment.score)
                                    == i64::from(match_s).saturating_mul(qlen as i64)
                            {
                                exact_need = Some(r_lo..r_hi);
                            }
                        }
                        if valid {
                            if let Some(exact) = exact_need {
                                meta.need = exact;
                                meta.unclipped = true;
                            } else if meta.unclipped {
                                meta.need.start = meta.need.start.min(meta.occ.start);
                                meta.need.end = meta.need.end.max(meta.occ.end);
                            }
                            if meta.unclipped {
                                reuse.store_region(
                                    meta,
                                    list,
                                    claim.base,
                                    &charges,
                                    held.work,
                                    contig_work,
                                    held.bytes,
                                    bytes,
                                    u64::from(self.config.anchors.a),
                                    u64::from(self.config.anchors.stride),
                                );
                            }
                        }
                    }
                    lead.fill(Reused {
                        base: claim.base,
                        prepare_work: held.work,
                        reach: held.reach,
                        prepared_bytes: held.bytes,
                        fragments: list.clone(),
                        charges,
                        finish_work: contig_work,
                        needed: bytes,
                    });
                }
                let list = list.map(|fragments| ContigList {
                    fragments,
                    charges: Vec::new(),
                });
                (at, list, bytes, contig_work)
            };
            let heavy = if !parallel {
                0
            } else {
                taken
                    .iter()
                    .filter(|(_, _, (c, _))| !matches!(c.kind, ClaimKind::Hit(_)))
                    .count()
            };
            let aligned: Vec<_> = if heavy <= 1 {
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

    /// The reuse claim of each contig, by its complete input with `bases`, else by copy keys
    /// alone. `None` when `defer` is set and another worker aligns an equal contig now. Contigs
    /// past `REUSE_ENTRY_BASES` window bases align on their own.
    fn claim_contigs<'r>(
        &self,
        reuse: &'r ExactReuse,
        defer: bool,
        bases: bool,
        parallel: bool,
    ) -> Option<Vec<Claim<'r>>> {
        let windows = &self.located.alignment_windows;
        if windows.is_empty() {
            return Some(Vec::new());
        }
        let mut left = REUSE_ENTRY_BASES;
        let wanted: Vec<bool> = (windows.iter())
            .map(|windows| {
                let bases: u64 = windows.ranges.iter().map(|r| r.end - r.start).sum();
                let fits = bases <= left;
                left = left.saturating_sub(bases);
                fits
            })
            .collect();
        let selective = reuse.is_selective();
        let lengths = self.contig_lengths();
        let tile_width = self.packed.rep_tile_width(0);
        let plan_one =
            |((windows, wanted), length): ((&super::ContigWindows, &bool), &Option<u64>),
             buffers: Option<&mut window::WindowBuffers>| {
                if !wanted {
                    return ContigPlan::own(*length);
                }
                if let [range] = windows.ranges.as_slice() {
                    return self.plan_single(
                        windows.contig,
                        range,
                        *length,
                        reuse,
                        (selective, bases),
                        tile_width,
                        buffers,
                    );
                }
                let input = self.input_spans(windows, *length);
                match input {
                    Some((spans, at_end, length)) => self.plan_contig(
                        windows.contig,
                        (&spans, at_end),
                        length,
                        reuse,
                        (selective, bases),
                        tile_width,
                        buffers,
                    ),
                    None => ContigPlan::own(*length),
                }
            };
        let claim_one = |plan: ContigPlan, window: &super::ContigWindows| {
            let mut claim = match plan.key {
                None => Claim::own(),
                Some(ContigKey::Empty(proofs)) => Claim::proven(proofs),
                Some(ContigKey::EmptyOne(range, anchors)) => Claim::proven_one(range, anchors),
                Some(ContigKey::Lifted(done)) => Claim::hit(done),
                Some(ContigKey::Bases(input)) => reuse.claim(input),
                Some(ContigKey::Copy(copy, input)) => {
                    reuse.claim_copy(copy, input, || self.contig_input(window))
                }
                Some(ContigKey::Keyed(copy)) => reuse
                    .claim_known(&copy)
                    .unwrap_or_else(|| reuse.claim_key(copy)),
            };
            if let ClaimKind::Lead(lead) = &mut claim.kind {
                lead.tie(tile_width.map(|(cluster, _)| cluster));
            }
            claim.base = plan.base;
            claim.length = plan.length;
            claim.copied = plan.copied;
            if !matches!(
                claim.kind,
                ClaimKind::Proven(_) | ClaimKind::ProvenOne(_, _)
            ) && !plan.proofs.is_empty()
            {
                claim.empty = Some(plan.proofs);
            }
            claim
        };
        let mut claims = Vec::with_capacity(windows.len());
        let mut leads = 0usize;
        if !parallel || windows.len() < 16 {
            let ok = self.workspace.lend(|ws| {
                for ((window, wanted), length) in windows.iter().zip(&wanted).zip(&lengths) {
                    let plan = plan_one(((window, wanted), length), Some(&mut ws.windows));
                    let claim = claim_one(plan, window);
                    // Only defer while holding zero leads so claimed contigs are never dropped.
                    if defer && leads == 0 && matches!(claim.kind, ClaimKind::Busy) {
                        return false;
                    }
                    leads += usize::from(matches!(claim.kind, ClaimKind::Lead(_)));
                    claims.push(claim);
                }
                true
            });
            return ok.then_some(claims);
        }
        // Probe the first contig before planning the rest so an immediate `Busy` defers cheaply.
        let rest_from = if defer && windows.len() > 1 {
            let first = claim_one(
                plan_one(((&windows[0], &wanted[0]), &lengths[0]), None),
                &windows[0],
            );
            if matches!(first.kind, ClaimKind::Busy) {
                return None;
            }
            leads += usize::from(matches!(first.kind, ClaimKind::Lead(_)));
            claims.push(first);
            1
        } else {
            0
        };
        let rest_windows = &windows[rest_from..];
        let rest_wanted = &wanted[rest_from..];
        let rest_lengths = &lengths[rest_from..];
        let pairs = rest_windows.par_iter().zip(rest_wanted);
        let plans: Vec<ContigPlan> = pairs
            .zip(rest_lengths)
            .with_min_len(16)
            .map(|item| plan_one(item, None))
            .collect();
        for (plan, window) in plans.into_iter().zip(rest_windows) {
            let claim = claim_one(plan, window);
            // Only defer while holding zero leads so already-claimed contigs are never dropped.
            if defer && leads == 0 && matches!(claim.kind, ClaimKind::Busy) {
                return None;
            }
            leads += usize::from(matches!(claim.kind, ClaimKind::Lead(_)));
            claims.push(claim);
        }
        Some(claims)
    }

    /// Captures reference-coordinate bounds and exact DP flank margins for a closed single-window
    /// exact-copy leader so shifted copies can lift its fragments without re-aligning.
    fn lift_meta(
        &self,
        contig: u32,
        copy: CopySpan,
        win: &window::PreparedWindow,
    ) -> Option<LiftMeta> {
        if window::proofs_disabled()
            || self.query.table.circular()
            || self.query.table.is_periodic()
            || !win.walks.is_empty()
            || !win.reverse.is_empty()
            || win.chains.is_empty()
        {
            return None;
        }
        let wlen = win.bases.len() as u64;
        if wlen != copy.end.checked_sub(copy.start)? {
            return None;
        }
        let (width, _) = self.tile_range_of(contig as usize, copy, None)?;
        let a = u64::from(self.config.anchors.a);
        let qlen = self.query.length();
        let to_ref = |w_lo: u64, w_hi: u64| -> Range<u64> {
            if copy.reverse {
                copy.end - w_hi..copy.end - w_lo
            } else {
                copy.start + w_lo..copy.start + w_hi
            }
        };
        let (mut occ_lo, mut occ_hi) = (u64::MAX, 0u64);
        let (mut need_lo, mut need_hi) = (u64::MAX, 0u64);
        let mut unclipped = true;
        let mut bands = Vec::with_capacity(win.chains.len());
        let single_diag = win.chains.len() == 1 && {
            let chain = &win.chains[0];
            !chain.anchors.is_empty() && {
                let d0 = i64::from(chain.anchors[0].contig) - i64::from(chain.anchors[0].query);
                chain
                    .anchors
                    .iter()
                    .all(|an| i64::from(an.contig) - i64::from(an.query) == d0)
            }
        };
        for chain in &win.chains {
            let (e_lo, e_hi) = forward_extent(chain, wlen, a);
            let r = to_ref(e_lo, e_hi);
            occ_lo = occ_lo.min(r.start);
            occ_hi = occ_hi.max(r.end);
            let (mut d_lo, mut d_hi) = (i64::MAX, i64::MIN);
            for an in &chain.anchors {
                let d = i64::from(an.contig) - i64::from(an.query);
                d_lo = d_lo.min(d);
                d_hi = d_hi.max(d);
            }
            if d_lo > d_hi {
                (d_lo, d_hi) = (0, 0);
            }
            bands.push(ChainBand {
                low: d_lo - contig::CHAIN_SLACK,
                high: d_hi + contig::CHAIN_SLACK,
                reverse: chain.strand.is_reverse(),
            });
            if unclipped {
                let fewest = self.query.table.fewest_anchors();
                for part in split_by_drift(chain, self.config.band.max_drift, fewest) {
                    let first = part.anchors[0];
                    let first_c = u64::from(first.contig);
                    let last_c = u64::from(part.anchors[part.anchors.len() - 1].contig);
                    let first_q = u64::from(first.query);
                    let span = u64::from(*part.offsets.last().unwrap_or(&0)) + a;
                    let (mut low, mut high) = (0i64, 0i64);
                    for (an, &off) in part.anchors.iter().zip(&part.offsets) {
                        let d = i64::from(an.contig) - first_c as i64 - i64::from(off);
                        low = low.min(d);
                        high = high.max(d);
                    }
                    let margin =
                        low.unsigned_abs().max(high.unsigned_abs()) + u64::from(DRIFT_MARGIN);
                    let left_pad = first_q + margin + 1;
                    let right_pad = qlen.saturating_sub(first_q + span) + margin + 1;
                    let Some(o_lo) = first_c.checked_sub(left_pad) else {
                        unclipped = false;
                        break;
                    };
                    let o_hi = last_c + a + right_pad;
                    if o_hi > wlen {
                        unclipped = false;
                        break;
                    }
                    let (fw_lo, fw_hi) = if part.strand.is_reverse() {
                        (wlen - o_hi, wlen - o_lo)
                    } else {
                        (o_lo, o_hi)
                    };
                    let nr = to_ref(fw_lo, fw_hi);
                    need_lo = need_lo.min(nr.start);
                    need_hi = need_hi.max(nr.end);
                }
            }
        }
        if occ_lo >= occ_hi {
            return None;
        }
        let need = if unclipped && need_lo < need_hi {
            need_lo..need_hi
        } else {
            occ_lo..occ_hi
        };
        Some(LiftMeta {
            copy,
            tile_width: width,
            need,
            occ: occ_lo..occ_hi,
            bands,
            unclipped,
            single_diag,
        })
    }

    /// Reference tile geometry `(tile_index, rel_range)` when `span` fits within one tile and
    /// empty proofs are enabled; `None` otherwise.
    fn single_tile_of(
        &self,
        contig: usize,
        span: CopySpan,
        tile_width: Option<(u64, u64)>,
    ) -> Option<(usize, Range<usize>)> {
        let len = span.end.checked_sub(span.start)?;
        if window::proofs_disabled()
            || len < u64::from(self.config.anchors.a)
            || self.query.table.circular()
            || self.query.table.is_periodic()
        {
            return None;
        }
        let width = match tile_width {
            Some((cluster, width)) if cluster == span.cluster => Some(width),
            _ => self
                .packed
                .rep_tile_width(contig)
                .and_then(|(cluster, width)| (cluster == span.cluster).then_some(width)),
        }?;
        if width == 0 {
            return None;
        }
        let tile = span.start / width;
        if (span.end - 1) / width != tile {
            return None;
        }
        let tile_start = tile * width;
        Some((
            tile as usize,
            (span.start - tile_start) as usize..(span.end - tile_start) as usize,
        ))
    }

    /// Checks read-only empty caches (`empties` then already-cached `TileAnchors`) without
    /// incrementing miss counters or loading tiles.
    fn prove_cached_copy(
        &self,
        contig: usize,
        span: CopySpan,
        reuse: &ExactReuse,
        tile_width: Option<(u64, u64)>,
    ) -> TileProbe {
        if let Some(anchors) = reuse.empty_anchors(span) {
            return TileProbe::Empty(anchors);
        }
        let Some((tile_idx, rel)) = self.single_tile_of(contig, span, tile_width) else {
            return TileProbe::Missed;
        };
        reuse.prove_cached_tile(
            span.cluster,
            tile_idx,
            self.query,
            self.config,
            rel,
            span.reverse,
        )
    }

    /// Reference tile range `t0..t1` covered by `span` when empty proofs are enabled.
    fn tile_range_of(
        &self,
        contig: usize,
        span: CopySpan,
        tile_width: Option<(u64, u64)>,
    ) -> Option<(u64, Range<usize>)> {
        let len = span.end.checked_sub(span.start)?;
        if window::proofs_disabled()
            || len < u64::from(self.config.anchors.a)
            || self.query.table.circular()
            || self.query.table.is_periodic()
        {
            return None;
        }
        let width = match tile_width {
            Some((cluster, width)) if cluster == span.cluster => Some(width),
            _ => self
                .packed
                .rep_tile_width(contig)
                .and_then(|(cluster, width)| (cluster == span.cluster).then_some(width)),
        }?;
        if width == 0 {
            return None;
        }
        let first = (span.start / width) as usize;
        let last = ((span.end - 1) / width) as usize;
        Some((width, first..last + 1))
    }

    /// Proves an uncached exact copy `span` empty via hot-tile `TileAnchors` build (once warm),
    /// slice-free multi-tile certification, or direct oriented 2-bit `Rep(t)` scan.
    fn prove_uncached_copy(
        &self,
        contig: usize,
        span: CopySpan,
        reuse: &ExactReuse,
        tile_width: Option<(u64, u64)>,
    ) -> Option<usize> {
        if let Some((tile_idx, rel)) = self.single_tile_of(contig, span, tile_width) {
            match reuse.prove_hot_tile(
                span.cluster,
                tile_idx,
                self.query,
                self.config,
                rel,
                span.reverse,
                || self.packed.rep_tile_of(contig, tile_idx),
            ) {
                TileProbe::Empty(anchors) => return Some(anchors),
                TileProbe::NonEmpty => return None,
                TileProbe::Missed => {}
            }
        } else if let Some((_, tiles)) = self.tile_range_of(contig, span, tile_width)
            && tiles.len() > 1
            && tiles.len() <= 16
            && let Some(anchors) = reuse.prove_hot_certified(
                span.cluster,
                tiles,
                self.query,
                self.config,
                span.end - span.start,
                true,
                |t| self.packed.rep_tile_of(contig, t),
            )
        {
            reuse.cache_empty(span, anchors);
            return Some(anchors);
        }
        let anchors = self.prove_copy_packed(contig, span, tile_width)?;
        reuse.cache_empty(span, anchors);
        Some(anchors)
    }

    /// Proves an exact copy `span` empty directly from packed 2-bit `Rep(t)` bytes (forward or
    /// reverse strand, single-tile or two-tile boundary) without ASCII unpacking or second lookup.
    fn prove_copy_packed(
        &self,
        contig: usize,
        span: CopySpan,
        tile_width: Option<(u64, u64)>,
    ) -> Option<usize> {
        let len = span.end.checked_sub(span.start)?;
        if window::proofs_disabled()
            || len < u64::from(self.config.anchors.a)
            || self.query.table.circular()
            || self.query.table.is_periodic()
        {
            return None;
        }
        let low = self.query.low.as_ref();
        let (dense, examined) = (self.config.max_dense_bytes, self.config.max_examined);
        if let Some(proved) = self.packed.visit_known_span(
            contig,
            span.cluster,
            span.reverse,
            span.start..span.end,
            |v, reverse| {
                let bases = crate::align::PackedBases {
                    chunks: v.chunks,
                    first: v.first_base_offset,
                    len: v.len,
                };
                crate::align::TileAnchors::prove_packed(
                    &self.query.table,
                    low,
                    bases,
                    reverse,
                    dense,
                    examined,
                )
            },
        ) {
            return proved;
        }
        let width = match tile_width {
            Some((cluster, width)) if cluster == span.cluster => Some(width),
            _ => self
                .packed
                .rep_tile_width(contig)
                .and_then(|(cluster, width)| (cluster == span.cluster).then_some(width)),
        }?;
        if width == 0 {
            return None;
        }
        let first_tile = (span.start / width) as usize;
        let last_tile = ((span.end - 1) / width) as usize;
        let rel_start = (span.start - first_tile as u64 * width) as usize;
        let len = usize::try_from(len).ok()?;
        if first_tile == last_tile {
            let (pack_id, _, tile_bases, bytes) = self.packed.rep_tile_of(contig, first_tile)?;
            if pack_id != span.cluster
                || tile_bases.div_ceil(4) > bytes.len()
                || rel_start
                    .checked_add(len)
                    .is_none_or(|end| end > tile_bases)
            {
                return None;
            }
            let chunks = [&bytes[..]];
            let bases = crate::align::PackedBases {
                chunks: &chunks,
                first: rel_start,
                len,
            };
            return crate::align::TileAnchors::prove_packed(
                &self.query.table,
                low,
                bases,
                span.reverse,
                dense,
                examined,
            );
        }
        if last_tile == first_tile + 1 {
            let (pack0, _, bases0, bytes0) = self.packed.rep_tile_of(contig, first_tile)?;
            let (pack1, _, bases1, bytes1) = self.packed.rep_tile_of(contig, last_tile)?;
            // First tile must fill exact 4-base packed bytes with zero trailing pad bits.
            if pack0 != span.cluster
                || pack1 != span.cluster
                || bases0 as u64 != width
                || bytes0.len() * 4 != bases0
                || bases1.div_ceil(4) > bytes1.len()
                || rel_start
                    .checked_add(len)
                    .is_none_or(|end| end > bases0 + bases1)
            {
                return None;
            }
            let chunks = [&bytes0[..], &bytes1[..]];
            let bases = crate::align::PackedBases {
                chunks: &chunks,
                first: rel_start,
                len,
            };
            return crate::align::TileAnchors::prove_packed(
                &self.query.table,
                low,
                bases,
                span.reverse,
                dense,
                examined,
            );
        }
        None
    }

    /// Reads one window into reusable scratch, proves emptiness before touching `ExactReuse`, and
    /// allocates `ContigInput::Bases` only when non-empty. `proof` is what the copies of the
    /// window tell, which may spare the read or the second look.
    fn plan_single_bases(
        &self,
        contig: u32,
        range: &Range<u64>,
        length: u64,
        (mark_noncopy, proof): (bool, CopyProof),
        buffers: Option<&mut window::WindowBuffers>,
    ) -> ContigPlan {
        let base = range.start;
        let run = |buffers: &mut window::WindowBuffers| {
            let scratch = &mut buffers.bases;
            let result = if let CopyProof::Empty(anchors) = proof {
                Ok(Err(anchors))
            } else if proof == CopyProof::Anchored {
                let read = self.packed.read(contig as usize, range.clone(), scratch);
                read.map(|()| Ok(scratch.to_vec())).map_err(drop)
            } else if mark_noncopy {
                match window::probe_literal(
                    self.packed,
                    contig,
                    range,
                    self.query,
                    self.config,
                    Some(scratch),
                ) {
                    window::PackedProbe::Empty(anchors) => Ok(Err(anchors)),
                    window::PackedProbe::Unpacked => Ok(Ok(scratch.to_vec())),
                    window::PackedProbe::Missed => {
                        match self.packed.read(contig as usize, range.clone(), scratch) {
                            Ok(()) => match window::prove_bases(scratch, self.query, self.config) {
                                Some(anchors) => Ok(Err(anchors)),
                                None => Ok(Ok(scratch.to_vec())),
                            },
                            Err(_) => Err(()),
                        }
                    }
                }
            } else {
                match self.packed.read(contig as usize, range.clone(), scratch) {
                    Ok(()) => match window::prove_bases(scratch, self.query, self.config) {
                        Some(anchors) => Ok(Err(anchors)),
                        None => Ok(Ok(scratch.to_vec())),
                    },
                    Err(_) => Err(()),
                }
            };
            buffers.trim_bases();
            result
        };
        let outcome = match buffers {
            Some(buffers) => run(buffers),
            None => self.workspace.lend(|ws| run(&mut ws.windows)),
        };
        let copied = || if mark_noncopy { vec![None] } else { Vec::new() };
        match outcome {
            Ok(Err(anchors)) => ContigPlan::proven_one(range.clone(), anchors, length),
            Ok(Ok(read)) => ContigPlan {
                key: Some(ContigKey::Bases(ContigInput {
                    at_start: base == 0,
                    spans: std::iter::once(0..range.end - base).collect(),
                    at_end: vec![range.end == length],
                    copied: None,
                    proven: Vec::new(),
                    bases: vec![read],
                })),
                base,
                length: Some(length),
                proofs: Vec::new(),
                copied: copied(),
            },
            Err(()) => ContigPlan {
                key: None,
                base,
                length: Some(length),
                proofs: Vec::new(),
                copied: copied(),
            },
        }
    }

    /// Stack-only fast path for planning a single-window contig, avoiding heap allocations on
    /// cached empty proofs.
    #[allow(clippy::too_many_arguments)]
    fn plan_single(
        &self,
        contig: u32,
        range: &Range<u64>,
        length: Option<u64>,
        reuse: &ExactReuse,
        (selective, bases): (bool, bool),
        tile_width: Option<(u64, u64)>,
        buffers: Option<&mut window::WindowBuffers>,
    ) -> ContigPlan {
        if self.control.check().is_err() {
            return ContigPlan::own(length);
        }
        let Some(buffers) = buffers else {
            return self.workspace.lend(|ws| {
                let (flags, buffers) = ((selective, bases), Some(&mut ws.windows));
                self.plan_single(contig, range, length, reuse, flags, tile_width, buffers)
            });
        };
        let length = match length {
            Some(length) => length,
            None => match self.packed.contig_range(contig as usize) {
                Ok(bounds) => bounds.end - bounds.start,
                Err(_) => return ContigPlan::own(None),
            },
        };
        if range.start >= range.end
            || range.end > length
            || range.end - range.start > self.config.max_window_bases
        {
            return ContigPlan::own(Some(length));
        }
        let spans = std::slice::from_ref(range);
        let base = range.start;
        let in_pack = self.packed.in_pack(contig as usize);
        if in_pack {
            // Try the slice-free 2-bit tile certificate before decoding any SliceIndex.
            if let Some((cluster, tiles, count)) =
                self.packed.certified_tiles(contig as usize, range)
                && let Some(anchors) = reuse.prove_hot_certified(
                    cluster,
                    tiles[0]..tiles[count - 1] + 1,
                    self.query,
                    self.config,
                    range.end - range.start,
                    false,
                    |t| self.packed.rep_tile_of(contig as usize, t),
                )
            {
                return ContigPlan::proven_one(range.clone(), anchors, length);
            }
            let copies = window::find_copies(self.packed, contig, range, buffers);
            let (cluster, found) = match copies {
                Some((cluster, key)) => (Some(cluster), key),
                None if selective || !bases => {
                    (None, self.packed.resident_key(contig as usize, spans))
                }
                None => (None, self.packed.exact_key(contig as usize, spans)),
            };
            if let Some(key) = found
                && key.copies.len() == 1
            {
                let copy_span = CopySpan::from_key(&key, 0);
                let cached = match copy_span {
                    Some(span) => self.prove_cached_copy(contig as usize, span, reuse, tile_width),
                    None => TileProbe::Missed,
                };
                if let TileProbe::Empty(anchors) = cached {
                    return ContigPlan::proven_one(range.clone(), anchors, length);
                }
                let at_start = base == 0;
                let rel = 0..range.end - base;
                let ends = range.end == length;
                let known_exact =
                    reuse.has_copy(at_start, std::slice::from_ref(&rel), &[ends], &key);
                // Try reference-coordinate fragment lifting on shifted copies before falling back
                // to empty proof scans or fresh alignment classes.
                if !known_exact
                    && reuse.has_regions()
                    && let Some(span) = copy_span
                    && let Some((width, _)) = self.tile_range_of(contig as usize, span, tile_width)
                    && let Some(lifted) = reuse.lift_region(
                        span,
                        range,
                        length,
                        self.query,
                        self.config,
                        width,
                        |t| self.packed.rep_tile_of(contig as usize, t),
                    )
                {
                    return ContigPlan {
                        key: Some(ContigKey::Lifted(lifted)),
                        base,
                        length: Some(length),
                        proofs: Vec::new(),
                        copied: vec![copy_span],
                    };
                }
                // Check existing hit classes before touching hot-tile sketches or scanning Rep(t)
                // so repeated hit windows never build TileAnchors or rescan their bases.
                if cached == TileProbe::Missed
                    && let Some(span) = copy_span
                    && !known_exact
                    && let Some(anchors) =
                        self.prove_uncached_copy(contig as usize, span, reuse, tile_width)
                {
                    return ContigPlan::proven_one(range.clone(), anchors, length);
                }
                let at_end = vec![ends];
                let copy = CopyInput {
                    at_start,
                    spans: std::iter::once(rel).collect(),
                    at_end,
                    key,
                };
                let key = match (selective, bases) {
                    (true, _) | (false, false) => Some(ContigKey::Keyed(copy)),
                    (false, true) => {
                        if reuse.knows(&copy) {
                            Some(ContigKey::Copy(copy, None))
                        } else {
                            let mut proven = [None];
                            match self.read_and_prove(
                                contig as usize,
                                spans,
                                &mut proven,
                                copy.at_end.clone(),
                                &[copy_span],
                                reuse,
                                Some(buffers),
                            ) {
                                PartialRead::AllEmpty => {
                                    let anchors = proven[0].unwrap_or(0);
                                    return ContigPlan::proven_one(range.clone(), anchors, length);
                                }
                                PartialRead::Input(input) => {
                                    Some(ContigKey::Copy(copy, Some(input)))
                                }
                                PartialRead::Failed => None,
                            }
                        }
                    }
                };
                return ContigPlan {
                    key,
                    base,
                    length: Some(length),
                    proofs: Vec::new(),
                    copied: vec![copy_span],
                };
            }
            if bases {
                let proof = cluster.map_or(CopyProof::Unknown, |cluster| {
                    let (packed, query, config) = (self.packed, self.query, self.config);
                    window::prove_copied(
                        cluster, packed, contig, range, query, config, reuse, buffers,
                    )
                });
                let known = (true, proof);
                return self.plan_single_bases(contig, range, length, known, Some(buffers));
            }
            return ContigPlan {
                key: None,
                base,
                length: Some(length),
                proofs: Vec::new(),
                copied: vec![None],
            };
        }
        if !bases {
            return ContigPlan::own(Some(length));
        }
        let proven =
            window::prove_empty(self.packed, contig, range, self.query, self.config, buffers);
        if let Some(anchors) = proven {
            return ContigPlan::proven_one(range.clone(), anchors, length);
        }
        let known = (false, CopyProof::Unknown);
        self.plan_single_bases(contig, range, length, known, Some(buffers))
    }

    /// Plans how one contig enters reuse: checks each window's reference copy at most once, hits
    /// tile and span empty caches, proves edited windows empty before claiming bases, and retains
    /// partial empty proofs.
    #[allow(clippy::too_many_arguments)]
    fn plan_contig(
        &self,
        contig: u32,
        (spans, at_end): (&[Range<u64>], Vec<bool>),
        length: u64,
        reuse: &ExactReuse,
        (selective, bases): (bool, bool),
        tile_width: Option<(u64, u64)>,
        buffers: Option<&mut window::WindowBuffers>,
    ) -> ContigPlan {
        let base = spans.first().map_or(0, |s| s.start);
        let in_pack = self.packed.in_pack(contig as usize);
        if in_pack && !spans.is_empty() {
            let mut cert_proven = vec![None; spans.len()];
            let mut all_cert = true;
            for (slot, span) in cert_proven.iter_mut().zip(spans) {
                if let Some((cluster, tiles, count)) =
                    self.packed.certified_tiles(contig as usize, span)
                    && let Some(anchors) = reuse.prove_hot_certified(
                        cluster,
                        tiles[0]..tiles[count - 1] + 1,
                        self.query,
                        self.config,
                        span.end - span.start,
                        false,
                        |t| self.packed.rep_tile_of(contig as usize, t),
                    )
                {
                    *slot = Some(anchors);
                } else {
                    all_cert = false;
                    break;
                }
            }
            if all_cert {
                return ContigPlan {
                    key: Some(ContigKey::Empty(collect_proofs(spans, &cert_proven))),
                    base,
                    length: Some(length),
                    proofs: Vec::new(),
                    copied: Vec::new(),
                };
            }
        }
        let (full_key, copied) = match in_pack {
            true => self.window_copies(contig as usize, spans, selective || !bases),
            false => (None, Vec::new()),
        };
        let probes: Vec<TileProbe> = if copied.is_empty() {
            vec![TileProbe::Missed; spans.len()]
        } else {
            copied
                .iter()
                .map(|copy| match copy {
                    Some(span) => self.prove_cached_copy(contig as usize, *span, reuse, tile_width),
                    None => TileProbe::Missed,
                })
                .collect()
        };
        let mut proven: Vec<Option<usize>> = probes
            .iter()
            .map(|probe| match *probe {
                TileProbe::Empty(anchors) => Some(anchors),
                TileProbe::Missed | TileProbe::NonEmpty => None,
            })
            .collect();
        let make_empty = |proven: &[Option<usize>]| ContigPlan {
            key: Some(ContigKey::Empty(collect_proofs(spans, proven))),
            base,
            length: Some(length),
            proofs: Vec::new(),
            copied: Vec::new(),
        };
        if proven.iter().all(Option::is_some) {
            return make_empty(&proven);
        }
        // Prove remaining uncached exact copies via hot-tile or packed Rep(t) unless the full
        // contig copy key already hits an existing class in `ExactReuse`.
        if in_pack {
            let skip_packed = full_key.as_ref().is_some_and(|key| {
                let (at_start, shifted) = shift_spans(spans);
                reuse.has_copy(at_start, &shifted, &at_end, key)
            });
            if !skip_packed {
                for ((slot, copy), probe) in proven.iter_mut().zip(&copied).zip(&probes) {
                    if *probe == TileProbe::Missed
                        && let Some(span) = *copy
                        && let Some(anchors) =
                            self.prove_uncached_copy(contig as usize, span, reuse, tile_width)
                    {
                        *slot = Some(anchors);
                    }
                }
                if proven.iter().all(Option::is_some) {
                    return make_empty(&proven);
                }
            }
        }
        let mut buffers = buffers;
        // Standalone contigs prove empty windows via mapped 2-bit frames without touching clusters.
        if !in_pack && bases {
            self.prove_unproven(contig, spans, &mut proven, buffers.as_deref_mut());
            if proven.iter().all(Option::is_some) {
                return make_empty(&proven);
            }
        }
        let to_copy = |key, at_end| {
            let (at_start, shifted) = shift_spans(spans);
            CopyInput {
                at_start,
                spans: shifted,
                at_end,
                key,
            }
        };
        let key = match (selective, bases, full_key) {
            (true, _, Some(key)) | (false, false, Some(key)) => {
                Some(ContigKey::Keyed(to_copy(key, at_end)))
            }
            (_, false, None) => None,
            (false, true, Some(key)) => {
                let copy = to_copy(key, at_end);
                if reuse.knows(&copy) {
                    Some(ContigKey::Copy(copy, None))
                } else {
                    match self.read_and_prove(
                        contig as usize,
                        spans,
                        &mut proven,
                        copy.at_end.clone(),
                        &copied,
                        reuse,
                        buffers,
                    ) {
                        PartialRead::AllEmpty => return make_empty(&proven),
                        PartialRead::Input(input) => Some(ContigKey::Copy(copy, Some(input))),
                        PartialRead::Failed => None,
                    }
                }
            }
            (_, true, None) => match self.read_and_prove(
                contig as usize,
                spans,
                &mut proven,
                at_end,
                &copied,
                reuse,
                buffers,
            ) {
                PartialRead::AllEmpty => return make_empty(&proven),
                PartialRead::Input(input) => Some(ContigKey::Bases(input)),
                PartialRead::Failed => None,
            },
        };
        let proofs = collect_proofs(spans, &proven);
        ContigPlan {
            key,
            base,
            length: Some(length),
            proofs,
            copied,
        }
    }

    /// Looks up copied reference spans in one contig call first, falling back to per-window
    /// lookups only on multi-window contigs when not every window copies the reference.
    fn window_copies(
        &self,
        contig: usize,
        spans: &[Range<u64>],
        resident: bool,
    ) -> (Option<ExactKey>, Vec<Option<CopySpan>>) {
        let lookup = |slice: &[Range<u64>]| match resident {
            true => self.packed.resident_key(contig, slice),
            false => self.packed.exact_key(contig, slice),
        };
        if let Some(key) = lookup(spans)
            && key.copies.len() == spans.len()
        {
            let per_window = (0..spans.len())
                .map(|at| CopySpan::from_key(&key, at))
                .collect();
            return (Some(key), per_window);
        }
        if spans.len() <= 1 {
            return (None, vec![None; spans.len()]);
        }
        let mut per_window = Vec::with_capacity(spans.len());
        for span in spans {
            let found = lookup(std::slice::from_ref(span));
            match found {
                Some(key) if key.copies.len() == 1 => {
                    per_window.push(CopySpan::from_key(&key, 0));
                }
                _ => per_window.push(None),
            }
        }
        (None, per_window)
    }

    /// Tries to prove each unproven window empty from clean 2-bit frames, keeping every proof
    /// that succeeds even when another window on the same contig is non-empty.
    fn prove_unproven(
        &self,
        contig: u32,
        spans: &[Range<u64>],
        proven: &mut [Option<usize>],
        buffers: Option<&mut window::WindowBuffers>,
    ) {
        let (packed, query, config) = (self.packed, self.query, self.config);
        let mut run = |buffers: &mut window::WindowBuffers| {
            for (span, slot) in spans.iter().zip(proven.iter_mut()) {
                if slot.is_none() {
                    *slot = window::prove_empty(packed, contig, span, query, config, buffers);
                }
            }
        };
        match buffers {
            Some(buffers) => run(buffers),
            None => self.workspace.lend(|ws| run(&mut ws.windows)),
        }
    }

    /// The complete input of a contig: its merged windows, whether each ends at the contig
    /// end, and their bases. `None` when they cannot be read, so the contig fails as before.
    fn contig_input(&self, windows: &super::ContigWindows) -> Option<ContigInput> {
        let (spans, at_end, _) = self.input_spans(windows, None)?;
        let unproven = vec![None; spans.len()];
        self.read_partial(windows.contig as usize, &spans, &unproven, at_end)
    }

    /// The merged windows of a contig, whether each ends at the contig end, within the window
    /// limit, and the bases of the contig, looked up unless `length` gives them.
    fn input_spans(
        &self,
        windows: &super::ContigWindows,
        length: Option<u64>,
    ) -> Option<(Vec<Range<u64>>, Vec<bool>, u64)> {
        self.control.check().ok()?;
        let job = self.job(windows.contig, None, length).ok()?;
        let spans = job.checked_spans(&windows.ranges).ok()?;
        let total: u64 = spans.iter().map(|span| span.end - span.start).sum();
        if total > self.config.max_window_bases {
            return None;
        }
        let at_end = (spans.iter()).map(|s| s.end == job.contig_length).collect();
        Some((spans, at_end, job.contig_length))
    }

    /// The bases of the contig of each window list of the entry, from one pass over its contig
    /// table when looking them up one at a time would decode more of it; else none, and each
    /// contig looks up its own.
    fn contig_lengths(&self) -> Vec<Option<u64>> {
        let windows = &self.located.alignment_windows;
        let mut lengths = vec![None; windows.len()];
        let count = self.packed.contig_count();
        if windows.len().saturating_mul(LOOKUP_CONTIGS.min(count)) <= count {
            return lengths;
        }
        let mut wanted: Vec<(u32, usize)> = (windows.iter().enumerate())
            .map(|(at, windows)| (windows.contig, at))
            .collect();
        wanted.sort_unstable();
        let mut next = 0;
        let table = self.packed.table_arc();
        // A damaged table leaves the contigs after the damage to their own lookups.
        let _ = table.contigs_overlapping(0..table.bases(), |contig, range| {
            while wanted.get(next).is_some_and(|&(wanted, _)| wanted < contig) {
                next += 1;
            }
            while let Some(&(_, at)) = wanted.get(next).filter(|&&(wanted, _)| wanted == contig) {
                lengths[at] = Some(range.end - range.start);
                next += 1;
            }
        });
        lengths
    }

    /// Reads unproven windows into scratch, proves empty ones without retaining bases, and
    /// builds `ContigInput` only when at least one window remains unproven.
    #[allow(clippy::too_many_arguments)]
    fn read_and_prove(
        &self,
        contig: usize,
        spans: &[Range<u64>],
        proven: &mut [Option<usize>],
        at_end: Vec<bool>,
        copied: &[Option<CopySpan>],
        reuse: &ExactReuse,
        buffers: Option<&mut window::WindowBuffers>,
    ) -> PartialRead {
        let mut bases = Vec::with_capacity(spans.len());
        let mut kept_proven = Vec::new();
        let mut any_nonempty = false;
        let mut run = |buffers: &mut window::WindowBuffers| {
            let mut failed = false;
            for (at, (span, slot)) in spans.iter().zip(proven.iter_mut()).enumerate() {
                if let Some(anchors) = *slot {
                    kept_proven.push((at as u32, anchors));
                    bases.push(Vec::new());
                    continue;
                }
                let (packed, query, config) = (self.packed, self.query, self.config);
                let copies = window::find_copies(packed, contig as u32, span, buffers);
                let proof = copies.map_or(CopyProof::Unknown, |(cluster, _)| {
                    let contig = contig as u32;
                    window::prove_copied(
                        cluster, packed, contig, span, query, config, reuse, buffers,
                    )
                });
                let scratch = &mut buffers.bases;
                let anchors = match proof {
                    CopyProof::Empty(anchors) => Some(anchors),
                    _ if packed.read(contig, span.clone(), scratch).is_err() => {
                        failed = true;
                        break;
                    }
                    CopyProof::Anchored => None,
                    CopyProof::Unknown => window::prove_bases(scratch, query, config),
                };
                if let Some(anchors) = anchors {
                    *slot = Some(anchors);
                    if let Some(copy_span) = copied.get(at).copied().flatten() {
                        reuse.cache_empty(copy_span, anchors);
                    }
                    kept_proven.push((at as u32, anchors));
                    bases.push(Vec::new());
                } else {
                    any_nonempty = true;
                    bases.push(scratch.to_vec());
                }
            }
            buffers.trim_bases();
            failed
        };
        let failed = match buffers {
            Some(buffers) => run(buffers),
            None => self.workspace.lend(|ws| run(&mut ws.windows)),
        };
        if failed {
            return PartialRead::Failed;
        }
        if !any_nonempty {
            return PartialRead::AllEmpty;
        }
        let (at_start, shifted) = shift_spans(spans);
        PartialRead::Input(ContigInput {
            at_start,
            spans: shifted,
            at_end,
            copied: None,
            proven: kept_proven,
            bases,
        })
    }

    /// Reads only unproven windows of `contig`, keeping proven-empty anchor counts in `proven`.
    fn read_partial(
        &self,
        contig: usize,
        spans: &[Range<u64>],
        proven: &[Option<usize>],
        at_end: Vec<bool>,
    ) -> Option<ContigInput> {
        let mut bases = Vec::with_capacity(spans.len());
        let mut kept_proven = Vec::new();
        for (at, (span, anchors)) in spans.iter().zip(proven).enumerate() {
            if let Some(anchors) = anchors {
                kept_proven.push((at as u32, *anchors));
                bases.push(Vec::new());
            } else {
                let mut read = Vec::new();
                self.packed.read(contig, span.clone(), &mut read).ok()?;
                bases.push(read);
            }
        }
        let (at_start, shifted) = shift_spans(spans);
        Some(ContigInput {
            at_start,
            spans: shifted,
            at_end,
            copied: None,
            proven: kept_proven,
            bases,
        })
    }

    /// The fragments of the aligned contigs, whose `results` needed `needed` bytes each, added in
    /// contig order (input contig order when keeping best within limits on a reordered cluster),
    /// and how they were kept within the limits of `self.config`.
    fn collect(
        &self,
        results: Vec<Option<ContigResult>>,
        needed: Vec<usize>,
    ) -> Result<(Vec<Fragment>, Option<Limited>), AlignStageError> {
        collect_ordered(
            self.config,
            self.packed.contig_order(),
            &self.located.alignment_windows,
            results,
            needed,
        )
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
                (None, Some(Ok(list))) => covered.extend(
                    list.fragments
                        .iter()
                        .flat_map(|fragment| fragment.query_segments.iter().copied()),
                ),
            }
        }
        Interval::total_length(&Interval::union(covered)) < required
    }
}

/// Collects contig fragment lists under `config`, ordering by `input_order` when keeping best
/// within limits so equal-score ties on reordered clusters break in original input contig order.
fn collect_ordered(
    config: &AlignStageConfig,
    input_order: &[u32],
    windows: &[super::ContigWindows],
    mut results: Vec<Option<ContigResult>>,
    needed: Vec<usize>,
) -> Result<(Vec<Fragment>, Option<Limited>), AlignStageError> {
    let within = config.keep_within_limits;
    let mut order: Vec<usize> = (0..results.len()).collect();
    if within && !input_order.is_empty() {
        order.sort_by_key(|&at| {
            let contig = windows[at].contig;
            let rank = input_order.get(contig as usize).copied().unwrap_or(contig);
            (rank, contig, at)
        });
    }
    let mut fragments = collected(config);
    let (mut entry_needed, mut left_out, mut passed) = (0, 0, None);
    for at in order {
        let Some(result) = results[at].take() else {
            continue;
        };
        let bytes = needed[at];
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
        if list.charges.is_empty() {
            for fragment in list.fragments {
                fragments.push(fragment);
            }
        } else {
            debug_assert_eq!(list.charges.len(), list.fragments.len());
            for (fragment, charge) in list.fragments.into_iter().zip(list.charges) {
                fragments.push_charged(fragment, charge);
            }
        }
    }
    let (list, kept) = fragments.into_kept()?;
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

/// Collects the `(span, anchors)` pairs of every window proven empty.
fn collect_proofs(spans: &[Range<u64>], proven: &[Option<usize>]) -> Vec<(Range<u64>, usize)> {
    spans
        .iter()
        .zip(proven)
        .filter_map(|(span, anchors)| anchors.map(|count| (span.clone(), count)))
        .collect()
}

/// Shifts `spans` to start at zero and reports whether the first starts at contig base zero.
fn shift_spans(spans: &[Range<u64>]) -> (bool, Vec<Range<u64>>) {
    let base = spans.first().map_or(0, |s| s.start);
    let shifted = spans.iter().map(|s| s.start - base..s.end - base).collect();
    (base == 0, shifted)
}

/// The collection of the fragments of a contig or an entry under `config`.
fn collected(config: &AlignStageConfig) -> Collected {
    if config.keep_within_limits {
        Collected::keeping_best(config.max_fragment_bytes)
    } else {
        Collected::new(config.max_fragment_bytes)
    }
}
