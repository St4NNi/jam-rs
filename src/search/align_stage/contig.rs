//! The windows of one contig, aligned in rounds: when a chain or an alignment reaches a cut window
//! edge with query bases left beyond it, the window grows and the contig is aligned again.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::paths::PathIndex;
use super::place::Collected;
use super::reuse::{ContigInput, CopySpan, ExactReuse};
use super::window::{
    PreparedWindow, RoundWindow, empty_window, merge_spans, prepare_window, widen,
};
use super::{
    AlignStageConfig, AlignStageError, AlignStageWorkspace, AlignWork, EntryAnchors, Limit,
    PreparedQuery, SearchControl, WindowWorkspace, chains, walks,
};
use crate::align::{Alignment, ChainAlignCache, Interval};
use crate::decide::DecisionRule;
use crate::decide::Fragment;
use crate::index::PackedSequence;
use rayon::prelude::*;
use std::ops::Range;

/// Bases from a cut window edge within which a chain asks for a wider window: the chaining gap,
/// the extension and one anchor.
pub(super) fn edge_reach(config: &AlignStageConfig) -> u64 {
    u64::from(config.chains.max_gap) + u64::from(config.extension) + u64::from(config.anchors.a)
}

/// Diagonals beyond a chain's anchors that its alignments can reach: the widest band of a
/// drifting chain reaches 64 past its anchors, a narrow one 128, and endpoint completion adds
/// at most one anchor length.
pub(super) const CHAIN_SLACK: i64 = 192;

/// Diagonals beyond a walk that its alignments can reach: a gapped box over walks within one
/// band of diagonal (two bands of 1,088), and joins through pieces of at most 1,039 bases.
const WALK_SLACK: i64 = 4_096;

/// A contig's windows after the rounds that grew before aligning, with their chains and walks
/// unless they were let go to save memory.
pub(super) struct ContigRound {
    spans: Vec<Range<u64>>,
    step: u64,
    pub prepared: Option<Vec<RoundWindow>>,
    /// The bases of the contig, which aligning the round takes instead of looking them up again.
    pub contig_length: Option<u64>,
}

impl ContigRound {
    /// The round of a contig that takes the result of an equal contig instead of aligning.
    pub fn reused() -> Self {
        Self {
            spans: Vec::new(),
            step: 0,
            prepared: None,
            contig_length: None,
        }
    }
}

/// One contig of an entry and everything its windows are aligned with.
pub(super) struct ContigJob<'a> {
    pub packed: &'a PackedSequence,
    pub contig: u32,
    pub contig_length: u64,
    pub query: &'a PreparedQuery,
    pub config: &'a AlignStageConfig,
    pub rule: &'a DecisionRule,
    pub precomputed: Option<EntryAnchors<'a>>,
    pub cache: Option<&'a ChainAlignCache>,
    pub control: SearchControl<'a>,
    /// Window bases already read for the reuse key, with the first window start they shift from.
    pub preread: Option<(&'a ContigInput, u64)>,
    /// Windows proven empty before the reuse claim, with their anchors, not proven again.
    pub proven: Option<&'a [(Range<u64>, usize)]>,
    /// Reuse table and per-window copy spans for caching newly proven empty windows on round 1.
    pub empty_cache: Option<(&'a ExactReuse, &'a [Option<CopySpan>])>,
    /// Whether multi-window rounds split across Rayon workers.
    pub parallel: bool,
}

/// What aligning one window of a round gives: the window's span (grown when an alignment reaches
/// a cut edge), whether it grew, the paths aligned in the window, its fragments and its counters.
pub(super) struct WindowOutput {
    pub span: Range<u64>,
    pub step: u64,
    pub grown: bool,
    pub paths: PathIndex,
    pub fragments: Vec<Fragment>,
    pub work: AlignWork,
}

impl<'a> ContigJob<'a> {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        packed: &'a PackedSequence,
        contig: u32,
        query: &'a PreparedQuery,
        config: &'a AlignStageConfig,
        rule: &'a DecisionRule,
        precomputed: Option<EntryAnchors<'a>>,
        control: SearchControl<'a>,
    ) -> Result<Self, AlignStageError> {
        let range = packed.contig_range(contig as usize)?;
        let length = range.end - range.start;
        let job = Self::sized(
            packed,
            contig,
            length,
            query,
            config,
            rule,
            precomputed,
            control,
        );
        Ok(job)
    }

    /// As `new`, for a contig of `contig_length` bases.
    #[allow(clippy::too_many_arguments)]
    pub fn sized(
        packed: &'a PackedSequence,
        contig: u32,
        contig_length: u64,
        query: &'a PreparedQuery,
        config: &'a AlignStageConfig,
        rule: &'a DecisionRule,
        precomputed: Option<EntryAnchors<'a>>,
        control: SearchControl<'a>,
    ) -> Self {
        Self {
            packed,
            contig,
            contig_length,
            query,
            config,
            rule,
            precomputed,
            cache: None,
            control,
            preread: None,
            proven: None,
            empty_cache: None,
            parallel: true,
        }
    }

    /// Reads the windows `ranges` of the contig and finds their chains and walks, widening them
    /// until no chain or walk lies near a cut edge. Nothing is aligned yet.
    pub fn prepare(
        &self,
        ranges: &[Range<u64>],
        workspace: &AlignStageWorkspace,
        work: &mut AlignWork,
    ) -> Result<ContigRound, AlignStageError> {
        let spans = self.checked_spans(ranges)?;
        let step = self.config.widening.max(edge_reach(self.config));
        self.prepare_until_still(spans, step, workspace, work, Vec::new())
    }

    /// The windows `ranges` of the contig as a round that is read when it is aligned.
    pub fn unread(&self, ranges: &[Range<u64>]) -> Result<ContigRound, AlignStageError> {
        Ok(ContigRound {
            spans: self.checked_spans(ranges)?,
            step: self.config.widening.max(edge_reach(self.config)),
            prepared: None,
            contig_length: Some(self.contig_length),
        })
    }

    /// Prepare rounds from `spans` until no window grows before aligning. A window depends on
    /// its span alone, so one whose span is in `known`, or did not grow in the round before, is
    /// taken as it is instead of read again.
    fn prepare_until_still(
        &self,
        mut spans: Vec<Range<u64>>,
        mut step: u64,
        workspace: &AlignStageWorkspace,
        work: &mut AlignWork,
        mut known: Vec<RoundWindow>,
    ) -> Result<ContigRound, AlignStageError> {
        loop {
            self.control.check()?;
            let (prepared, grown) = self.prepare_round(&mut spans, step, workspace, work, known)?;
            if !grown {
                return Ok(ContigRound {
                    spans,
                    step,
                    prepared: Some(prepared),
                    contig_length: Some(self.contig_length),
                });
            }
            known = still_windows(prepared, &spans);
            work.widenings += 1;
            merge_spans(&mut spans);
            step = step.saturating_mul(2);
        }
    }

    /// Aligns a prepared round, widening and aligning again until no alignment is cut by a
    /// window edge, and adds the fragments. A round without its windows is read again.
    pub fn finish(
        &self,
        round: ContigRound,
        workspace: &AlignStageWorkspace,
        fragments: &mut Collected,
        work: &mut AlignWork,
    ) -> Result<(), AlignStageError> {
        let ContigRound {
            mut spans,
            mut step,
            prepared,
            ..
        } = round;
        let mut prepared = match prepared {
            Some(prepared) => prepared,
            None => {
                let round = self.prepare_until_still(spans, step, workspace, work, Vec::new())?;
                (spans, step) = (round.spans, round.step);
                round.prepared.unwrap_or_default()
            }
        };
        let first = fragments.mark();
        let mut preserved: Vec<PreservedWindow> = Vec::new();
        loop {
            if !self.align_round(
                &prepared,
                &mut spans,
                step,
                workspace,
                fragments,
                work,
                &mut preserved,
            )? {
                return Ok(());
            }
            fragments.reset(first);
            let known = still_windows(prepared, &spans);
            work.widenings += 1;
            merge_spans(&mut spans);
            preserved.retain(|entry| has_span(&spans, &entry.span));
            step = step.saturating_mul(2);
            let round = self.prepare_until_still(spans, step, workspace, work, known)?;
            (spans, step) = (round.spans, round.step);
            prepared = round.prepared.unwrap_or_default();
            preserved.retain(|entry| has_span(&spans, &entry.span));
        }
    }

    /// The query bases that the fragments of a prepared round can cover, if the round is
    /// aligned without growing: each chain and walk paired along its band, over the whole
    /// window. `None` when a window with a chain or walk has a cut edge, as it may still grow.
    pub fn reach(&self, prepared: &[RoundWindow]) -> Option<Vec<Interval>> {
        let mut reach = Vec::new();
        let length = self.query.length() as i64;
        // A window proven empty has no chain or walk to reach any query base.
        for window in prepared.iter().filter_map(RoundWindow::read) {
            let width = window.bases.len() as i64;
            let chained = window.chains.iter().map(|chain| {
                let diagonals = chain
                    .anchors
                    .iter()
                    .map(|anchor| i64::from(anchor.contig) - i64::from(anchor.query));
                let low = diagonals.clone().min().unwrap_or(0);
                (
                    low - CHAIN_SLACK,
                    diagonals.max().unwrap_or(0) + CHAIN_SLACK,
                )
            });
            let walked = window.walks.iter().map(|walk| {
                let diagonal = i64::from(walk.contig) - i64::from(walk.query);
                (diagonal - WALK_SLACK, diagonal + WALK_SLACK)
            });
            let mut bands = chained.chain(walked).peekable();
            let range = window.range();
            if bands.peek().is_some() && (range.start > 0 || range.end < self.contig_length) {
                return None;
            }
            // Query position = window position - diagonal, for window positions 0..width.
            for (low, high) in bands {
                let start = (-high).clamp(0, length) as u64;
                let end = (width - low).clamp(0, length) as u64;
                if start < end {
                    reach.push(Interval { start, end });
                }
            }
        }
        Some(Interval::union(reach))
    }

    /// The windows, checked against the contig and merged.
    pub fn checked_spans(&self, ranges: &[Range<u64>]) -> Result<Vec<Range<u64>>, AlignStageError> {
        let mut spans = Vec::with_capacity(ranges.len());
        for range in ranges {
            if range.start >= range.end || range.end > self.contig_length {
                return Err(AlignStageError::WindowOutsideContig {
                    contig: self.contig,
                    start: range.start,
                    end: range.end,
                });
            }
            spans.push(range.clone());
        }
        merge_spans(&mut spans);
        Ok(spans)
    }

    /// Reads every window of a round and finds its chains and walks, on several threads. Windows
    /// with a chain or a walk near a cut edge grow before anything is aligned.
    fn prepare_round(
        &self,
        spans: &mut [Range<u64>],
        step: u64,
        workspace: &AlignStageWorkspace,
        work: &mut AlignWork,
        mut known: Vec<RoundWindow>,
    ) -> Result<(Vec<RoundWindow>, bool), AlignStageError> {
        let config = self.config;
        let bases: u64 = spans.iter().map(|span| span.end - span.start).sum();
        if bases > config.max_window_bases {
            return Err(AlignStageError::TooLarge {
                what: "the alignment windows of one contig",
                needed: bases,
                limit: config.max_window_bases,
                kind: Limit::WindowBases,
            });
        }
        let held = take_matching(spans, &mut known, RoundWindow::range);
        let contig = self.contig as usize;
        let preread = |span: &Range<u64>| {
            self.preread
                .and_then(|(input, base)| input.bases_of(span, base))
        };
        let proven_counts = match_proven(spans, self.proven.unwrap_or_default());
        let unread =
            || {
                spans.iter().zip(&held).zip(&proven_counts).filter_map(
                    |((span, kept), &anchors)| {
                        let known = kept.is_some() || preread(span).is_some() || anchors.is_some();
                        (!known).then_some(span)
                    },
                )
            };
        if step > config.widening.max(edge_reach(config)) {
            self.packed.will_need(unread().map(|span| (contig, span)));
        }
        let batch = (spans.len() >= 2 && unread().next().is_some())
            .then(|| self.packed.batch(contig, unread()))
            .transpose()?;
        let packed = batch.as_ref().unwrap_or(self.packed);
        let (k, reach) = (u64::from(config.anchors.a), edge_reach(config));
        let initial_step = config.widening.max(reach);
        let cache = (known.is_empty() && step == initial_step)
            .then_some(self.empty_cache)
            .flatten()
            .filter(|(_, copies)| copies.len() == spans.len());
        let read = |(at, (span, held)): (usize, (&Range<u64>, Option<RoundWindow>))| {
            if let Some(window) = held {
                return Ok((window, AlignWork::default()));
            }
            self.control.check()?;
            let mut read_work = AlignWork::default();
            if let Some(anchors) = proven_counts[at] {
                let (contig, query) = (self.contig, self.query);
                let empty = empty_window(
                    packed,
                    contig,
                    span.clone(),
                    query,
                    config,
                    anchors,
                    &mut read_work,
                );
                return Ok((empty, read_work));
            }
            // Skip lent-copy check when `window_copies` already proved this window is not a copy.
            let skip_copied = cache.is_some_and(|(_, copies)| copies[at].is_none());
            let window = workspace.lend(|buffers| {
                let range = span.clone();
                let query = self.query;
                let precomputed = self
                    .precomputed
                    .and_then(|anchors| anchors.get(self.contig, &range));
                prepare_window(
                    packed,
                    self.contig,
                    range,
                    query,
                    config,
                    &mut buffers.windows,
                    precomputed,
                    &mut read_work,
                    self.control,
                    preread(span),
                    skip_copied,
                )
            })?;
            Ok((window, read_work))
        };
        let read: Vec<Result<_, AlignStageError>> = if !self.parallel || spans.len() <= 1 {
            spans.iter().zip(held).enumerate().map(read).collect()
        } else {
            spans
                .par_iter()
                .zip(held.into_par_iter())
                .enumerate()
                .map(read)
                .collect()
        };
        let mut prepared = Vec::with_capacity(spans.len());
        let (mut bytes, mut grown) = (0usize, false);
        // In window order, so the first failure and the byte limit act as one thread would.
        let mut read = read.into_iter();
        for (at, (span, result)) in spans.iter_mut().zip(read.by_ref()).enumerate() {
            let (window, read_work) = result?;
            work.add(&read_work);
            if let Some((reuse, copies)) = cache
                && let Some(copy_span) = copies[at]
                && proven_counts[at].is_none()
                && empty_cacheable(&window, span, k)
            {
                reuse.cache_empty(copy_span, read_work.anchors as usize);
            }
            bytes += window.bytes();
            if bytes > config.max_prepared_bytes {
                // The windows after it count too, so the error names what the round needs.
                let rest: usize = read.flatten().map(|(window, _)| window.bytes()).sum();
                return Err(AlignStageError::TooLarge {
                    what: "the prepared windows of one contig",
                    needed: (bytes + rest) as u64,
                    limit: config.max_prepared_bytes as u64,
                    kind: Limit::PreparedBytes,
                });
            }
            let edges = window.near_edges(k, reach);
            grown |= widen(span, &window.range(), edges, step, self.contig_length);
            prepared.push(window);
        }
        Ok((prepared, grown))
    }

    /// Aligns the chains and dense walks of every window on several threads, reusing preserved
    /// results of unchanged windows, then joins the short walks of the windows before the first
    /// one that grows, and adds the fragments in window order on the final round. Returns whether
    /// any window grew.
    #[allow(clippy::too_many_arguments)]
    fn align_round(
        &self,
        prepared: &[RoundWindow],
        spans: &mut [Range<u64>],
        step: u64,
        workspace: &AlignStageWorkspace,
        fragments: &mut Collected,
        work: &mut AlignWork,
        preserved: &mut Vec<PreservedWindow>,
    ) -> Result<bool, AlignStageError> {
        let held = take_matching(spans, preserved, |entry| entry.span.clone());
        preserved.clear();
        let align =
            |((window, span), kept): ((&RoundWindow, &Range<u64>), Option<PreservedWindow>)| {
                if let Some(kept) = kept {
                    return Ok(AlignedWindow::Preserved(kept));
                }
                let output = WindowOutput {
                    span: span.clone(),
                    step,
                    grown: false,
                    paths: PathIndex::default(),
                    fragments: Vec::new(),
                    work: AlignWork::default(),
                };
                // A window proven empty aligns nothing, though it answers a stop as one that does.
                let RoundWindow::Read(window) = window else {
                    let checked = self.control.check().map_err(AlignStageError::from);
                    return checked.map(|()| AlignedWindow::Fresh(output));
                };
                workspace
                    .lend(|buffers| self.align_window(window, output, buffers, workspace))
                    .map(AlignedWindow::Fresh)
            };
        let aligned: Vec<Result<AlignedWindow, AlignStageError>> =
            if !self.parallel || prepared.len() <= 1 {
                prepared
                    .iter()
                    .zip(spans.iter())
                    .zip(held)
                    .map(align)
                    .collect()
            } else {
                prepared
                    .par_iter()
                    .zip(spans.par_iter())
                    .zip(held.into_par_iter())
                    .map(align)
                    .collect()
            };
        // Joins are made only while no window has grown, as their fragments would be dropped.
        let joined = aligned
            .iter()
            .position(|output| match output {
                Err(_) => true,
                Ok(AlignedWindow::Fresh(output)) => output.grown,
                Ok(AlignedWindow::Preserved(_)) => false,
            })
            .unwrap_or(aligned.len());
        let join = |(window, output): (&RoundWindow, &Result<AlignedWindow, AlignStageError>)| {
            let held = match output {
                Ok(AlignedWindow::Preserved(kept)) if kept.joined.is_some() => return Ok(None),
                Ok(AlignedWindow::Preserved(kept)) => &kept.fragments[..],
                Ok(AlignedWindow::Fresh(output)) => &output.fragments[..],
                Err(_) => &[][..],
            };
            let window = match window {
                RoundWindow::Read(window) if !window.walks.is_empty() => window,
                _ => return Ok(Some(Vec::new())),
            };
            workspace
                .lend(|buffers| walks::join_short_walks(self, window, held, &mut buffers.joins))
                .map(Some)
        };
        let joins: Vec<Result<Option<Vec<Fragment>>, AlignStageError>> =
            if !self.parallel || joined <= 1 {
                prepared[..joined]
                    .iter()
                    .zip(&aligned[..joined])
                    .map(join)
                    .collect()
            } else {
                prepared[..joined]
                    .par_iter()
                    .zip(aligned[..joined].par_iter())
                    .map(join)
                    .collect()
            };
        let mut joins = joins.into_iter();
        let mut grown = false;
        let mut resolved = Vec::with_capacity(aligned.len());
        for (span, item) in spans.iter_mut().zip(aligned) {
            let (win_span, win_grown, win_fragments, mut win_joined) = match item? {
                AlignedWindow::Fresh(output) => {
                    *span = output.span.clone();
                    grown |= output.grown;
                    work.add(&output.work);
                    (output.span, output.grown, output.fragments, None)
                }
                AlignedWindow::Preserved(kept) => (kept.span, false, kept.fragments, kept.joined),
            };
            if let Some(join) = joins.next()
                && let Some(new_joined) = join?
            {
                work.alignments += new_joined.len() as u64;
                win_joined = Some(new_joined);
            }
            resolved.push((win_span, win_grown, win_fragments, win_joined));
        }
        if grown {
            for (win_span, win_grown, win_fragments, win_joined) in resolved {
                if !win_grown {
                    preserved.push(PreservedWindow {
                        span: win_span,
                        fragments: win_fragments,
                        joined: win_joined,
                    });
                }
            }
        } else {
            for (_, _, win_fragments, win_joined) in resolved {
                for fragment in win_fragments {
                    fragments.push(fragment);
                }
                if let Some(joined) = win_joined {
                    for fragment in joined {
                        fragments.push(fragment);
                    }
                }
            }
        }
        Ok(grown)
    }

    /// Aligns the chains and then the dense walks of one window. Results computed ahead on other
    /// threads use buffers of `pool`.
    fn align_window(
        &self,
        window: &PreparedWindow,
        mut output: WindowOutput,
        workspace: &mut WindowWorkspace,
        pool: &AlignStageWorkspace,
    ) -> Result<WindowOutput, AlignStageError> {
        self.control.check()?;
        let resident_cells =
            super::resident_cell_budget(self.config.memory_budget, rayon::current_num_threads());
        workspace.alignment.set_resident_cells(resident_cells);
        chains::align_chains(self, window, &mut output, &mut workspace.alignment, pool)?;
        walks::align_walks(self, window, &mut output, workspace, pool)?;
        Ok(output)
    }
}

/// Final results of a window that did not grow in an earlier widening round.
struct PreservedWindow {
    span: Range<u64>,
    fragments: Vec<Fragment>,
    joined: Option<Vec<Fragment>>,
}

/// Either a freshly aligned window or one reused from an earlier widening round.
enum AlignedWindow {
    Fresh(WindowOutput),
    Preserved(PreservedWindow),
}

/// Whether a prepared window matches `RoundWindow::Empty` in work, bytes and reach, so its
/// copied reference span can be cached in `ExactReuse::empties`.
fn empty_cacheable(window: &RoundWindow, span: &Range<u64>, k: u64) -> bool {
    let len = span.end - span.start;
    if len < k {
        return false;
    }
    match window {
        RoundWindow::Empty(_) => true,
        RoundWindow::Read(read) => {
            read.chains.is_empty() && read.walks.is_empty() && read.bytes() == len as usize
        }
    }
}

/// The windows of `prepared` whose span in `spans` (in the same order) did not grow.
fn still_windows(prepared: Vec<RoundWindow>, spans: &[Range<u64>]) -> Vec<RoundWindow> {
    (prepared.into_iter().zip(spans))
        .filter(|(window, span)| window.range() == **span)
        .map(|(window, _)| window)
        .collect()
}

/// Binary-search membership in sorted `spans`.
fn has_span(spans: &[Range<u64>], needle: &Range<u64>) -> bool {
    spans
        .binary_search_by_key(&(needle.start, needle.end), |s| (s.start, s.end))
        .is_ok()
}

/// Cursor-merges sorted `items` into `spans` in O(spans + items), preserving unconsumed items.
fn take_matching<T>(
    spans: &[Range<u64>],
    items: &mut Vec<T>,
    key: impl Fn(&T) -> Range<u64>,
) -> Vec<Option<T>> {
    if items.is_empty() {
        return (0..spans.len()).map(|_| None).collect();
    }
    if items.len() > 1
        && items.windows(2).any(|pair| {
            let (a, b) = (key(&pair[0]), key(&pair[1]));
            (a.start, a.end) > (b.start, b.end)
        })
    {
        items.sort_unstable_by_key(|item| {
            let r = key(item);
            (r.start, r.end)
        });
    }
    let mut held: Vec<Option<T>> = (0..spans.len()).map(|_| None).collect();
    let mut rest = Vec::new();
    let mut at = 0usize;
    for item in items.drain(..) {
        let range = key(&item);
        while at < spans.len() && (spans[at].start, spans[at].end) < (range.start, range.end) {
            at += 1;
        }
        if at < spans.len() && spans[at] == range && held[at].is_none() {
            held[at] = Some(item);
            at += 1;
        } else {
            rest.push(item);
        }
    }
    *items = rest;
    held
}

/// Matches sorted `proofs` against sorted `spans` in O(spans + proofs).
fn match_proven(spans: &[Range<u64>], proofs: &[(Range<u64>, usize)]) -> Vec<Option<usize>> {
    let mut out = vec![None; spans.len()];
    if proofs.is_empty() {
        return out;
    }
    let sorted = proofs
        .windows(2)
        .all(|pair| (pair[0].0.start, pair[0].0.end) <= (pair[1].0.start, pair[1].0.end));
    if sorted {
        let mut cursor = 0usize;
        for (slot, span) in out.iter_mut().zip(spans) {
            while cursor < proofs.len()
                && (proofs[cursor].0.start, proofs[cursor].0.end) < (span.start, span.end)
            {
                cursor += 1;
            }
            if cursor < proofs.len() && proofs[cursor].0 == *span {
                *slot = Some(proofs[cursor].1);
                cursor += 1;
            }
        }
    } else {
        for (slot, span) in out.iter_mut().zip(spans) {
            *slot = proofs
                .iter()
                .find_map(|(known, anchors)| (known == span).then_some(*anchors));
        }
    }
    out
}

impl WindowOutput {
    /// Grows the window when `alignment` reaches a cut window edge with query bases left beyond
    /// it (`room`: before and after it on the query). Returns whether it did.
    pub fn widen_at_edges(
        &mut self,
        job: &ContigJob<'_>,
        window: &PreparedWindow,
        alignment: &Alignment,
        room: (bool, bool),
    ) -> bool {
        let read = window.range();
        let k = u64::from(job.config.anchors.a);
        let contig = alignment.contig_interval;
        // On the reverse strand the query runs from the window end to its start.
        let (before, after) = if alignment.strand == crate::align::Strand::Reverse {
            (room.1, room.0)
        } else {
            room
        };
        let left = read.start > 0 && before && contig.start <= read.start + k;
        let right = read.end < job.contig_length && after && contig.end + k >= read.end;
        if left || right {
            widen(
                &mut self.span,
                &read,
                (left, right),
                self.step,
                job.contig_length,
            );
            self.grown = true;
        }
        left || right
    }

    /// Keeps the fragment of `alignment` unless it widens the window. Returns whether it was
    /// kept.
    pub fn keep_or_widen(
        &mut self,
        job: &ContigJob<'_>,
        window: &PreparedWindow,
        alignment: Alignment,
        room: (bool, bool),
    ) -> Result<bool, AlignStageError> {
        if self.widen_at_edges(job, window, &alignment, room) {
            return Ok(false);
        }
        self.fragments.push(Fragment::place(
            job.contig,
            alignment,
            job.query.length(),
            job.query.circular(),
        )?);
        Ok(true)
    }
}

#[cfg(test)]
mod tests {
    use super::super::tests::{align_located, build, fragments, rule, single_contig_entries};
    use crate::search::{ContigWindows, LocatedEntry};
    use crate::test_support::{random_bases, rng};

    /// An unchanged window is aligned only once even when another window on the same contig
    /// widens during alignment.
    #[test]
    fn unchanged_window_not_realigned() {
        let directory = tempfile::tempdir().unwrap();
        let (first, second) = (
            random_bases(&mut rng(61), 2_000),
            random_bases(&mut rng(62), 10_000),
        );
        let query = [first.clone(), second.clone()].concat();
        // Mutate every 10th base in `second[1000..10000]` so no 15-mer anchor lands past 1,000 bp
        // inside window 1 (leaving 7,500 bp to its right edge, beyond `edge_reach` = 7,015), while
        // the alignment extends across the 90%-identity stretch to hit the cut edge and widen
        // window 1 inside `align_round`.
        let mut second_copy = second.clone();
        for pos in (1_000..10_000).step_by(10) {
            second_copy[pos] = if second_copy[pos] == b'A' { b'C' } else { b'A' };
        }
        let contig = [
            random_bases(&mut rng(63), 9_000),
            first,
            random_bases(&mut rng(64), 19_000),
            second_copy,
            random_bases(&mut rng(65), 10_000),
        ]
        .concat();
        let shard = build(
            directory.path(),
            &single_contig_entries(&[("preserve", &contig)]),
        );
        // Window 0 spans 1,000..19,000 around `first` (9,000..11,000, 8,000 bp margins > 7,015).
        // Window 1 spans 22,000..38,500 around `second_copy` (30,000..40,000; anchors only in
        // 30,000..31,000, so 8,000 bp left and 7,500 bp right margins pass `prepare_round`).
        let located = LocatedEntry {
            entry: 0,
            coverage_bound: 12_000,
            containment_estimate: 1.0,
            alignment_windows: vec![ContigWindows {
                contig: 0,
                ranges: vec![1_000..19_000, 22_000..38_500],
            }],
        };
        let whole_span = 0..contig.len() as u64;
        let whole = LocatedEntry {
            alignment_windows: vec![ContigWindows {
                contig: 0,
                ranges: vec![whole_span],
            }],
            ..located.clone()
        };
        let limit = rule("0.5");
        let aligned = align_located(&shard, &query, false, &located, &limit);
        let expected = align_located(&shard, &query, false, &whole, &limit);
        assert_eq!(aligned.decision, expected.decision);
        assert_eq!(fragments(&aligned).len(), fragments(&expected).len());
        // Round 1 prepares both windows without widening; `align_round` widens only window 1
        // (1 widening, 3 total window reads). Window 0 is preserved, so only 3 chains align
        // (window 0 once + window 1 twice), not 4.
        assert_eq!(
            (
                aligned.work.windows,
                aligned.work.widenings,
                aligned.work.chains
            ),
            (3, 1, 3),
            "{:?}",
            aligned.work
        );
    }
}
