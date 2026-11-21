//! Joins short walks across the divergent pieces between them.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

// A walk is linked to its nearest walk on each side; only the pieces between are aligned, and
// the best run of links that reaches the join limits is kept.

use super::dense::Walk;
use super::ungapped::{oriented_alignment, walk_alignment};
use crate::align::BandConfig;
use crate::align::anchors::QueryTable;
use crate::align::cigar::{append_runs, counts};
use crate::align::kernel::{EndpointWorkspace, PathEnd, WfaWorkspace, affine_path, wfa_global};
use crate::align::{Alignment, AlignmentError, EditCounts, EditOperation, EditRun, bases_match};
use rustc_hash::FxHashMap;
use std::cmp::Reverse;
use std::mem::size_of;

/// The least columns and identity a join must reach to be kept.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct JoinLimits {
    /// The fewest alignment columns of a join.
    pub min_columns: u64,
    /// The lowest identity of a join.
    pub min_identity: f64,
}

/// What the joins of one alignment window read: the query table, the band and the limits.
#[derive(Clone, Copy)]
pub struct JoinContext<'a> {
    /// The query and its anchor settings.
    pub table: &'a QueryTable,
    /// The scores and the drift a link may cross.
    pub band: BandConfig,
    /// The least columns and identity of a kept join.
    pub limits: JoinLimits,
}

/// Maximum scaled WFA penalty attempted on a gap piece before falling back to scalar DP.
const WFA_MAX_PENALTY: i32 = 512;

/// Maximum wavefront pool entries budgeted per window for gap pieces.
fn wfa_pool_cells(reach: usize) -> usize {
    ((reach + 1) * (reach + 1) / 16).max(4_096)
}

/// Bounded per-window cache limits so repeated roots avoid re-searching links and re-aligning gaps
/// while keeping memory strictly capped independent of walk count.
const LINK_CACHE_MAX_CAP: usize = 7_168;
const LINK_CACHE_MAX_BUCKETS: usize = 8_192;
const GAP_CACHE_MAX_CAP: usize = 3_584;
const GAP_CACHE_MAX_BUCKETS: usize = 4_096;
const GAP_RUNS_MAX_LEN: usize = 32_768;
const NO_LINK: u32 = u32::MAX;

#[derive(Clone, Copy)]
struct CachedLink {
    walk: u32,
    query_gap: u32,
}

impl CachedLink {
    fn from_link(link: Option<Link>) -> Option<Self> {
        match link {
            None => Some(Self {
                walk: NO_LINK,
                query_gap: 0,
            }),
            Some(Link { walk, query_gap }) => {
                let walk = u32::try_from(walk).ok().filter(|&w| w != NO_LINK)?;
                let query_gap = u32::try_from(query_gap).ok()?;
                Some(Self { walk, query_gap })
            }
        }
    }

    fn into_link(self) -> Option<Link> {
        (self.walk != NO_LINK).then_some(Link {
            walk: self.walk as usize,
            query_gap: u64::from(self.query_gap),
        })
    }
}

#[derive(Clone, Copy)]
struct CachedPiece {
    part: Part,
    runs_start: u32,
    runs_len: u32,
}

fn map_budget<K, V>(max_buckets: usize) -> usize {
    max_buckets * (size_of::<(K, V)>() + 1) + 32
}

#[cfg(test)]
fn map_held_bytes<K, V>(cap: usize) -> usize {
    if cap == 0 {
        0
    } else {
        let buckets = if cap <= 3 {
            4
        } else {
            (cap * 8 / 7).next_power_of_two()
        };
        buckets * (size_of::<(K, V)>() + 1) + 32
    }
}

/// Reusable buffers of the joins of one window's walks.
#[derive(Default)]
pub struct JoinScratch {
    starts: Vec<u32>,
    ends: Vec<u32>,
    /// The walks linked through one walk, in contig order.
    linked: Vec<u32>,
    parts: Vec<[Part; 2]>,
    matrix: EndpointWorkspace,
    wfa: WfaWorkspace,
    piece: Vec<u8>,
    /// Memoized nearest links `(walk << 1) | after` within the prepared window.
    link_cache: FxHashMap<u64, CachedLink>,
    /// Memoized gap piece alignments `(before_idx, next_idx)` within the prepared window.
    gap_cache: FxHashMap<(u32, u32), CachedPiece>,
    /// Flat edit runs referenced by `gap_cache`.
    gap_runs: Vec<EditRun>,
    #[cfg(test)]
    gap_alignments: u64,
}

impl JoinScratch {
    /// The bytes `prepare` holds for `walks` walks: walk orders, one set of linked walks, and one piece
    /// alignment of at most the reach on each side with its operations.
    pub fn bytes(walks: usize, context: &JoinContext<'_>) -> usize {
        let reach = reach(context) as usize;
        walks * 2 * size_of::<u32>()
            + walks.min(most_linked(context)) * (size_of::<u32>() + size_of::<[Part; 2]>())
            + (reach + 1) * (reach + 1)
            + 2 * (reach + 1) * size_of::<[i32; 3]>()
            + WfaWorkspace::budget_bytes(reach, WFA_MAX_PENALTY, wfa_pool_cells(reach))
            + map_budget::<u64, CachedLink>(LINK_CACHE_MAX_BUCKETS)
            + map_budget::<(u32, u32), CachedPiece>(GAP_CACHE_MAX_BUCKETS)
            + GAP_RUNS_MAX_LEN * size_of::<EditRun>()
            + reach
            + 2 * reach * (size_of::<EditOperation>() + size_of::<EditRun>())
    }

    /// Orders `walks` by strand and contig start and end. The piece matrix holds exactly what
    /// `bytes` priced.
    pub fn prepare(&mut self, walks: &[Walk], context: &JoinContext<'_>) {
        let key = |index: u32, end: bool| {
            let walk = walks[index as usize];
            let contig = walk.contig + if end { walk.length } else { 0 };
            (walk.strand.is_reverse(), contig, index)
        };
        // The buffers of the last window go first, so a window never holds two sets. The piece
        // matrix, at most the reach on each side, keeps buffers that already fit and frees the
        // others before it takes new ones.
        (self.starts, self.ends, self.linked, self.parts, self.piece) = Default::default();
        (self.link_cache, self.gap_cache, self.gap_runs) = Default::default();
        self.wfa.reset();
        #[cfg(test)]
        {
            self.gap_alignments = 0;
        }
        self.matrix.fit(reach(context) as usize + 1);
        self.starts = (0..walks.len() as u32).collect();
        self.starts.sort_unstable_by_key(|&index| key(index, false));
        self.ends = (0..walks.len() as u32).collect();
        self.ends.sort_unstable_by_key(|&index| key(index, true));
        // Exactly the linked walks priced, so neither grows past them nor keeps more from an
        // earlier window.
        let linked = walks.len().min(most_linked(context));
        self.linked = Vec::with_capacity(linked);
        self.parts = Vec::with_capacity(linked);
        self.piece = Vec::with_capacity(reach(context) as usize);
    }

    /// Buffers that join the walks of a window on another thread, with the walk orders of the
    /// buffers that prepared it: the piece matrix, and the linked walks and parts as the joins
    /// need them.
    pub fn sharing(context: &JoinContext<'_>) -> Self {
        let mut scratch = Self::default();
        scratch.matrix.fit(reach(context) as usize + 1);
        scratch
    }

    /// The bytes the walk orders, linked walks and parts hold now.
    #[cfg(test)]
    pub(crate) fn walk_bytes(&self) -> usize {
        (self.starts.capacity() + self.ends.capacity() + self.linked.capacity()) * size_of::<u32>()
            + self.parts.capacity() * size_of::<[Part; 2]>()
    }

    /// The bytes all buffers hold now, the piece matrix too.
    #[cfg(test)]
    pub(crate) fn held_bytes(&self) -> usize {
        self.walk_bytes()
            + self.piece.capacity()
            + self.matrix.held_bytes()
            + self.wfa.held_bytes()
            + map_held_bytes::<u64, CachedLink>(self.link_cache.capacity())
            + map_held_bytes::<(u32, u32), CachedPiece>(self.gap_cache.capacity())
            + self.gap_runs.capacity() * size_of::<EditRun>()
    }

    /// The best qualifying join through walk `at`, of at least two walks, from the oriented
    /// window `oriented` that starts `offset` bases into the contig. Its score may be zero or
    /// negative: only the join limits decide.
    pub fn join_through(
        &mut self,
        walks: &[Walk],
        at: usize,
        oriented: &[u8],
        offset: u64,
        context: &JoinContext<'_>,
    ) -> Result<Option<Alignment>, AlignmentError> {
        self.join_ordered(None, walks, at, oriented, offset, context)
    }

    /// As `join_through`, from buffers made by `sharing`, with the walk orders of `prepared`.
    pub fn join_shared(
        &mut self,
        prepared: &JoinScratch,
        walks: &[Walk],
        at: usize,
        oriented: &[u8],
        offset: u64,
        context: &JoinContext<'_>,
    ) -> Result<Option<Alignment>, AlignmentError> {
        self.join_ordered(Some(prepared), walks, at, oriented, offset, context)
    }

    /// The join through walk `at`, with the walk orders of `prepared`, or its own without.
    fn join_ordered(
        &mut self,
        prepared: Option<&JoinScratch>,
        walks: &[Walk],
        at: usize,
        oriented: &[u8],
        offset: u64,
        context: &JoinContext<'_>,
    ) -> Result<Option<Alignment>, AlignmentError> {
        self.link_walks(prepared, walks, at, context);
        if self.linked.len() < 2 {
            return Ok(None);
        }
        let middle = self
            .linked
            .iter()
            .position(|&index| index as usize == at)
            .unwrap_or(0);
        self.score_parts(prepared, walks, oriented, context)?;
        let Some(Selection { score, first, last }) = self.best_run(middle, context.limits) else {
            return Ok(None);
        };
        let mut runs: Vec<EditRun> = Vec::new();
        for position in first..=last {
            let walk_idx = self.linked[position];
            let walk = walks[walk_idx as usize];
            let alignment = walk_alignment(&walk, oriented, offset, context.table, context.band)?;
            append_runs(&mut runs, alignment.runs)?;
            if position < last {
                let next_idx = self.linked[position + 1];
                self.append_piece_runs(
                    prepared, walks, walk_idx, next_idx, oriented, context, &mut runs,
                )?;
            }
        }
        let first = walks[self.linked[first] as usize];
        oriented_alignment(runs, score, &first, oriented.len(), offset).map(Some)
    }

    /// Links walks to walk `at` on both sides; a circular join covers the query at most once.
    fn link_walks(
        &mut self,
        prepared: Option<&JoinScratch>,
        walks: &[Walk],
        at: usize,
        context: &JoinContext<'_>,
    ) {
        let length = u64::from(context.table.query_length());
        self.linked.clear();
        self.linked.push(at as u32);
        let mut span = u64::from(walks[at].length);
        for after in [false, true] {
            let mut current = at;
            while let Some(Link {
                walk: next,
                query_gap,
            }) = self.link(prepared, walks, current, after, context)
            {
                span += query_gap + u64::from(walks[next].length);
                if span > length {
                    break;
                }
                self.linked.push(next as u32);
                current = next;
            }
            if !after {
                self.linked.reverse();
            }
        }
    }

    /// The nearest walk after (or before) walk `at` on its strand, memoized per window.
    fn link(
        &mut self,
        prepared: Option<&JoinScratch>,
        walks: &[Walk],
        at: usize,
        after: bool,
        context: &JoinContext<'_>,
    ) -> Option<Link> {
        let key = ((at as u64) << 1) | u64::from(after);
        if let Some(&cached) = prepared
            .and_then(|shared| shared.link_cache.get(&key))
            .or_else(|| self.link_cache.get(&key))
        {
            return cached.into_link();
        }
        let found = compute_link(prepared.unwrap_or(self), walks, at, after, context);
        if let Some(cached) = CachedLink::from_link(found) {
            if self.link_cache.len() == self.link_cache.capacity()
                && self.link_cache.capacity() >= LINK_CACHE_MAX_CAP
            {
                self.link_cache.clear();
            }
            self.link_cache.insert(key, cached);
        }
        found
    }

    /// The parts of every linked walk and of the piece after it.
    fn score_parts(
        &mut self,
        prepared: Option<&JoinScratch>,
        walks: &[Walk],
        oriented: &[u8],
        context: &JoinContext<'_>,
    ) -> Result<(), AlignmentError> {
        let query = context.table.query();
        self.parts.clear();
        for position in 0..self.linked.len() {
            let walk_idx = self.linked[position];
            let walk = walks[walk_idx as usize];
            let mut part = Part::default();
            for step in 0..walk.length as usize {
                let same = bases_match(
                    query[(walk.query as usize + step) % query.len()],
                    oriented[walk.contig as usize + step],
                );
                part.score += i64::from(if same {
                    context.band.alignment.match_score
                } else {
                    context.band.alignment.mismatch_score
                });
                part.counts.matches += u64::from(same);
                part.counts.substitutions += u64::from(!same);
            }
            let piece = match self.linked.get(position + 1) {
                Some(&next_idx) => {
                    self.piece_part(prepared, walks, walk_idx, next_idx, oriented, context)?
                }
                None => Part::default(),
            };
            self.parts.push([part, piece]);
        }
        Ok(())
    }

    /// The best run of walks `first..=last` around position `middle` that meets the limits, by
    /// score, then the first found.
    fn best_run(&self, middle: usize, limits: JoinLimits) -> Option<Selection> {
        best_run_parts(&self.parts[..self.linked.len()], middle, limits)
    }

    /// The score and counts of the gap piece between `before_idx` and `next_idx`, memoized per
    /// window together with its edit runs so winning joins never re-align gaps.
    fn piece_part(
        &mut self,
        prepared: Option<&JoinScratch>,
        walks: &[Walk],
        before_idx: u32,
        next_idx: u32,
        oriented: &[u8],
        context: &JoinContext<'_>,
    ) -> Result<Part, AlignmentError> {
        let key = (before_idx, next_idx);
        if let Some(&cached) = prepared
            .and_then(|shared| shared.gap_cache.get(&key))
            .or_else(|| self.gap_cache.get(&key))
        {
            return Ok(cached.part);
        }
        let (part, piece_runs) = self.align_piece(
            walks[before_idx as usize],
            walks[next_idx as usize],
            oriented,
            context,
        )?;
        self.cache_piece(key, part, &piece_runs);
        Ok(part)
    }

    /// Appends the edit runs of the gap piece between `before_idx` and `next_idx`, reading from
    /// the window cache whenever available.
    #[allow(clippy::too_many_arguments)]
    fn append_piece_runs(
        &mut self,
        prepared: Option<&JoinScratch>,
        walks: &[Walk],
        before_idx: u32,
        next_idx: u32,
        oriented: &[u8],
        context: &JoinContext<'_>,
        runs: &mut Vec<EditRun>,
    ) -> Result<(), AlignmentError> {
        let key = (before_idx, next_idx);
        if let Some((shared, cached)) =
            prepared.and_then(|shared| shared.gap_cache.get(&key).map(|&cached| (shared, cached)))
        {
            let start = cached.runs_start as usize;
            let end = start + cached.runs_len as usize;
            return append_runs(runs, shared.gap_runs[start..end].iter().copied());
        }
        if let Some(&cached) = self.gap_cache.get(&key) {
            let start = cached.runs_start as usize;
            let end = start + cached.runs_len as usize;
            return append_runs(runs, self.gap_runs[start..end].iter().copied());
        }
        let (part, piece_runs) = self.align_piece(
            walks[before_idx as usize],
            walks[next_idx as usize],
            oriented,
            context,
        )?;
        self.cache_piece(key, part, &piece_runs);
        append_runs(runs, piece_runs)
    }

    fn cache_piece(&mut self, key: (u32, u32), part: Part, piece_runs: &[EditRun]) {
        if piece_runs.len() > GAP_RUNS_MAX_LEN {
            return;
        }
        let cache_full = self.gap_cache.len() == self.gap_cache.capacity()
            && self.gap_cache.capacity() >= GAP_CACHE_MAX_CAP;
        if cache_full || self.gap_runs.len() + piece_runs.len() > GAP_RUNS_MAX_LEN {
            self.gap_cache.clear();
            self.gap_runs.clear();
        }
        let runs_start = self.gap_runs.len();
        let needed = runs_start + piece_runs.len();
        if needed > self.gap_runs.capacity() {
            let grow = self
                .gap_runs
                .capacity()
                .saturating_mul(2)
                .max(needed)
                .min(GAP_RUNS_MAX_LEN);
            self.gap_runs.reserve_exact(grow - runs_start);
        }
        self.gap_runs.extend_from_slice(piece_runs);
        self.gap_cache.insert(
            key,
            CachedPiece {
                part,
                runs_start: runs_start as u32,
                runs_len: piece_runs.len() as u32,
            },
        );
    }

    /// The global alignment of the piece between linked walks: a gap of n bases scores the gap
    /// open score plus n gap extend scores.
    fn align_piece(
        &mut self,
        before: Walk,
        next: Walk,
        oriented: &[u8],
        context: &JoinContext<'_>,
    ) -> Result<(Part, Vec<EditRun>), AlignmentError> {
        #[cfg(test)]
        {
            self.gap_alignments += 1;
        }
        let query = context.table.query();
        let end = before.query as usize + before.length as usize;
        let query_gap = (next.query as usize + query.len() - end % query.len()) % query.len();
        self.piece.clear();
        context
            .table
            .copy_bases(end as u64, query_gap as u64, &mut self.piece)?;
        let contig = &oriented[(before.contig + before.length) as usize..next.contig as usize];
        let alignment = context.band.alignment;
        let max_pool = wfa_pool_cells(reach(context) as usize);
        let path = match wfa_global(
            &mut self.wfa,
            &self.piece,
            contig,
            alignment,
            WFA_MAX_PENALTY,
            max_pool,
        )? {
            Some(path) => path,
            None => affine_path(
                &mut self.matrix,
                &self.piece,
                contig,
                alignment,
                PathEnd::Corner,
            )?,
        };
        let part = Part {
            score: i64::from(path.score),
            counts: counts(&path.runs),
        };
        Ok((part, path.runs))
    }
}

/// The nearest walk after (or before) walk `at` on its strand, ordered on query and contig,
/// with both pieces between them within the reach and drift, and the query piece length.
fn compute_link(
    orders: &JoinScratch,
    walks: &[Walk],
    at: usize,
    after: bool,
    context: &JoinContext<'_>,
) -> Option<Link> {
    let reach = reach(context);
    let length = u64::from(context.table.query_length());
    let walk = walks[at];
    let (order, low, high) = if after {
        let end = u64::from(walk.contig + walk.length);
        (&orders.starts, end, end + reach)
    } else {
        let start = u64::from(walk.contig);
        (&orders.ends, start.saturating_sub(reach), start)
    };
    let key = |other: &Walk| {
        let contig = u64::from(other.contig) + if after { 0 } else { u64::from(other.length) };
        (other.strand.is_reverse(), contig)
    };
    let first = order
        .partition_point(|&index| key(&walks[index as usize]) < (walk.strand.is_reverse(), low));
    let mut best: Option<((u64, u64, u32), u64)> = None;
    for &index in &order[first..] {
        let other = walks[index as usize];
        if key(&other) > (walk.strand.is_reverse(), high) {
            break;
        }
        let (before, next) = if after { (walk, other) } else { (other, walk) };
        let contig_gap = u64::from(next.contig) - u64::from(before.contig + before.length);
        let end = i64::from(before.query) + i64::from(before.length);
        let query_gap = i64::from(next.query) - end;
        let query_gap = if context.table.circular() {
            query_gap.rem_euclid(length as i64)
        } else {
            query_gap
        };
        let Ok(query_gap) = u64::try_from(query_gap) else {
            continue;
        };
        if query_gap > reach || query_gap.abs_diff(contig_gap) > u64::from(context.band.max_drift) {
            continue;
        }
        let rank = (query_gap + contig_gap, contig_gap, index);
        if best.is_none_or(|(saved, _)| rank < saved) {
            best = Some((rank, query_gap));
        }
    }
    best.map(|((_, _, index), query_gap)| Link {
        walk: index as usize,
        query_gap,
    })
}

/// Score and base counts of a walk or of the piece between two linked walks.
#[derive(Clone, Copy, Default)]
struct Part {
    score: i64,
    counts: EditCounts,
}

impl std::ops::Add for Part {
    type Output = Self;
    fn add(mut self, other: Self) -> Self {
        self.score += other.score;
        self.counts += other.counts;
        self
    }
}

/// The walk that a walk links to, and the query bases between them.
#[derive(Clone, Copy)]
struct Link {
    walk: usize,
    query_gap: u64,
}

/// The linked walks `first..=last` of the best join, and its score.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct Selection {
    score: i64,
    first: usize,
    last: usize,
}

/// Exact O(H log H) prefix-sum selection of the best qualifying run `first..=last` with
/// `first <= middle <= last` and `first < last`. Ties break by largest `first`, then smallest
/// `last`, matching the quadratic scan order.
fn best_run_parts(parts: &[[Part; 2]], middle: usize, limits: JoinLimits) -> Option<Selection> {
    let n = parts.len();
    if n < 2 || middle >= n {
        return None;
    }
    let limit = limits.min_identity;
    if limit.is_nan() || limit == f64::INFINITY {
        return None;
    }
    // Check `first == middle` (`last > middle`) first so its tie-break priority matches the scan.
    let mut best: Option<Selection> = None;
    let mut whole = parts[middle][0];
    for last in middle + 1..n {
        whole = whole + parts[last - 1][1] + parts[last][0];
        if whole.counts.columns() >= limits.min_columns
            && whole.counts.reaches_identity(limit)
            && best.as_ref().is_none_or(|saved| whole.score > saved.score)
        {
            best = Some(Selection {
                score: whole.score,
                first: middle,
                last,
            });
        }
    }
    if middle == 0 {
        return best;
    }

    // Build prefix sums of the right side `middle..n` (`right[r]` covers `(middle+1)..=(middle+r)`).
    let r_len = n - middle;
    let mut right = Vec::with_capacity(r_len);
    let mut acc = Part::default();
    right.push(acc);
    for last in middle + 1..n {
        acc = acc + parts[last - 1][1] + parts[last][0];
        right.push(acc);
    }

    // Fast O(H) path when identity does not constrain qualifying runs.
    if limit <= 0.0 {
        let min_cols = if limit == f64::NEG_INFINITY {
            limits.min_columns.max(1)
        } else {
            limits.min_columns
        };
        let mut r_active = r_len;
        let mut best_r: Option<(i64, Reverse<usize>)> = None;
        let mut left = parts[middle][0];
        for first in (0..middle).rev() {
            left = left + parts[first][0] + parts[first][1];
            let left_cols = left.counts.columns();
            while r_active > 0 && left_cols + right[r_active - 1].counts.columns() >= min_cols {
                r_active -= 1;
                let cand = (right[r_active].score, Reverse(r_active));
                if best_r.is_none_or(|saved| cand > saved) {
                    best_r = Some(cand);
                }
            }
            if let Some((r_score, Reverse(r))) = best_r {
                let score = left.score + r_score;
                if best.as_ref().is_none_or(|saved| score > saved.score) {
                    best = Some(Selection {
                        score,
                        first,
                        last: middle + r,
                    });
                }
            }
        }
        return best;
    }

    // For finite `limit > 1.0`, `matches <= columns` only satisfies `reaches_identity` at 0 columns.
    if limit > 1.0 {
        if limits.min_columns > 0 {
            return best;
        }
        let mut best_zero: Option<(i64, Reverse<usize>)> = None;
        for (r, part) in right.iter().enumerate() {
            if part.counts.columns() > 0 {
                break;
            }
            let cand = (part.score, Reverse(r));
            if best_zero.is_none_or(|saved| cand > saved) {
                best_zero = Some(cand);
            }
        }
        if let Some((r_score, Reverse(r))) = best_zero {
            let mut left = parts[middle][0];
            for first in (0..middle).rev() {
                left = left + parts[first][0] + parts[first][1];
                if left.counts.columns() > 0 {
                    break;
                }
                let score = left.score + r_score;
                if best.as_ref().is_none_or(|saved| score > saved.score) {
                    best = Some(Selection {
                        score,
                        first,
                        last: middle + r,
                    });
                }
            }
        }
        return best;
    }

    // General case `0.0 < limit <= 1.0`: sort right endpoints by `matches - limit * columns`.
    let keys: Vec<f64> = right
        .iter()
        .map(|part| part.counts.matches as f64 - limit * part.counts.columns() as f64)
        .collect();
    let mut order: Vec<usize> = (0..r_len).collect();
    order.sort_unstable_by(|&a, &b| keys[a].total_cmp(&keys[b]).then_with(|| a.cmp(&b)));
    let mut sorted_keys = Vec::with_capacity(r_len);
    let mut pos_of = vec![0usize; r_len];
    for (pos, &r) in order.iter().enumerate() {
        sorted_keys.push(keys[r]);
        pos_of[r] = pos;
    }

    let max_right_cols = right[r_len - 1].counts.columns() as f64;
    let mut tree = MaxRunTree::new(r_len);
    let mut r_active = r_len;
    let mut left = parts[middle][0];
    for first in (0..middle).rev() {
        left = left + parts[first][0] + parts[first][1];
        let left_cols = left.counts.columns();
        while r_active > 0 && left_cols + right[r_active - 1].counts.columns() >= limits.min_columns
        {
            r_active -= 1;
            tree.activate(pos_of[r_active], (right[r_active].score, Reverse(r_active)));
        }
        if r_active == r_len {
            continue;
        }
        let need = limit * left_cols as f64 - left.counts.matches as f64;
        let tol = 32.0 * f64::EPSILON * (left_cols as f64 + max_right_cols + 1.0);
        let hi_idx = sorted_keys.partition_point(|&key| key < need + tol);
        let lo_idx = sorted_keys[..hi_idx].partition_point(|&key| key < need - tol);
        let mut cand = tree.query_range(hi_idx, r_len);
        if lo_idx < hi_idx {
            let ctx = BoundaryCtx {
                left_score: left.score,
                left_counts: left.counts,
                right: &right,
                limit,
                best_total: best.map(|saved| saved.score),
            };
            tree.query_boundary(1, 0, tree.size, lo_idx, hi_idx, &ctx, &mut cand);
        }
        if let Some((r_score, Reverse(r))) = cand {
            let score = left.score + r_score;
            if best.as_ref().is_none_or(|saved| score > saved.score) {
                best = Some(Selection {
                    score,
                    first,
                    last: middle + r,
                });
            }
        }
    }
    best
}

struct BoundaryCtx<'a> {
    left_score: i64,
    left_counts: EditCounts,
    right: &'a [Part],
    limit: f64,
    best_total: Option<i64>,
}

/// Segment tree storing the best active `(right_score, Reverse(r))` over compressed identity keys.
struct MaxRunTree {
    size: usize,
    nodes: Vec<Option<(i64, Reverse<usize>)>>,
}

impl MaxRunTree {
    fn new(len: usize) -> Self {
        let size = len.next_power_of_two();
        Self {
            size,
            nodes: vec![None; 2 * size],
        }
    }

    fn activate(&mut self, pos: usize, value: (i64, Reverse<usize>)) {
        let mut idx = self.size + pos;
        self.nodes[idx] = Some(value);
        idx >>= 1;
        while idx > 0 {
            self.nodes[idx] = self.nodes[2 * idx].max(self.nodes[2 * idx + 1]);
            idx >>= 1;
        }
    }

    fn query_range(&self, mut l: usize, mut r: usize) -> Option<(i64, Reverse<usize>)> {
        let mut best = None;
        l += self.size;
        r += self.size;
        while l < r {
            if l & 1 == 1 {
                best = best.max(self.nodes[l]);
                l += 1;
            }
            if r & 1 == 1 {
                r -= 1;
                best = best.max(self.nodes[r]);
            }
            l >>= 1;
            r >>= 1;
        }
        best
    }

    #[allow(clippy::too_many_arguments)]
    fn query_boundary(
        &self,
        node: usize,
        nl: usize,
        nr: usize,
        ql: usize,
        qr: usize,
        ctx: &BoundaryCtx<'_>,
        cand: &mut Option<(i64, Reverse<usize>)>,
    ) {
        if qr <= nl || nr <= ql {
            return;
        }
        let Some(val) = self.nodes[node] else {
            return;
        };
        if ctx
            .best_total
            .is_some_and(|saved| ctx.left_score + val.0 <= saved)
            || cand.is_some_and(|saved| val <= saved)
        {
            return;
        }
        if ql <= nl && nr <= qr {
            let mut combined = ctx.left_counts;
            combined += ctx.right[val.1.0].counts;
            if combined.reaches_identity(ctx.limit) {
                *cand = Some(val);
                return;
            }
            if nr - nl == 1 {
                return;
            }
        }
        let mid = nl + (nr - nl) / 2;
        let (left_node, right_node) = (2 * node, 2 * node + 1);
        if self.nodes[left_node] >= self.nodes[right_node] {
            self.query_boundary(left_node, nl, mid, ql, qr, ctx, cand);
            self.query_boundary(right_node, mid, nr, ql, qr, ctx, cand);
        } else {
            self.query_boundary(right_node, mid, nr, ql, qr, ctx, cand);
            self.query_boundary(left_node, nl, mid, ql, qr, ctx, cand);
        }
    }
}

/// The most walks one join links: each walk starts with an exact anchor of a bases, and the
/// linked walks cover the query at most once.
fn most_linked(context: &JoinContext<'_>) -> usize {
    (context.table.query_length() / u32::from(context.table.anchors().a)) as usize + 1
}

/// The query and contig bases a link may cross, as for `gap_continuation`.
fn reach(context: &JoinContext<'_>) -> u64 {
    u64::from(context.band.max_drift) + u64::from(context.table.anchors().a)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_support::rng;
    use rand::RngExt;

    fn best_run_quadratic(
        parts: &[[Part; 2]],
        middle: usize,
        limits: JoinLimits,
    ) -> Option<Selection> {
        let mut best: Option<Selection> = None;
        let mut left = Part::default();
        for first in (0..=middle).rev() {
            left = left
                + parts[first][0]
                + if first < middle {
                    parts[first][1]
                } else {
                    Part::default()
                };
            let mut whole = left;
            for last in middle..parts.len() {
                if last > middle {
                    whole = whole + parts[last - 1][1] + parts[last][0];
                }
                let qualifies = whole.counts.columns() >= limits.min_columns
                    && whole.counts.reaches_identity(limits.min_identity);
                if first < last
                    && qualifies
                    && best.as_ref().is_none_or(|saved| whole.score > saved.score)
                {
                    best = Some(Selection {
                        score: whole.score,
                        first,
                        last,
                    });
                }
            }
        }
        best
    }

    #[test]
    fn best_run_matches_quadratic_randomized() {
        let mut random = rng(0xbe57_7001);
        let identities = [0.0, 0.5, 0.8, 0.9, 0.95, 0.99, 1.0, 1.05, -0.1, f64::NAN];
        for case in 0..500usize {
            let len = match case % 8 {
                0 => 2,
                1 => 3,
                2 => random.random_range(4..16),
                3 => random.random_range(16..64),
                4 => random.random_range(64..160),
                _ => random.random_range(2..40),
            };
            let middle = match case % 5 {
                0 => 0,
                1 => len - 1,
                _ => random.random_range(0..len),
            };
            let parts: Vec<[Part; 2]> = (0..len)
                .map(|idx| {
                    let make = |is_gap: bool, rng: &mut rand::rngs::StdRng| {
                        if case % 7 == 0 {
                            // Exact rational boundary stress: 19=1X blocks with tied scores.
                            let matches = if is_gap { 0 } else { 19 };
                            let subs = if is_gap { 1 } else { 0 };
                            let score = if rng.random_bool(0.3) {
                                0
                            } else {
                                rng.random_range(-5..=5)
                            };
                            Part {
                                score,
                                counts: EditCounts {
                                    matches,
                                    substitutions: subs,
                                    insertions: 0,
                                    deletions: 0,
                                },
                            }
                        } else if case % 11 == 0 {
                            // Zero-column edge cases and negative scores.
                            Part {
                                score: rng.random_range(-10..=10),
                                counts: EditCounts::default(),
                            }
                        } else {
                            let matches = rng.random_range(0..60u64);
                            let substitutions = rng.random_range(0..12u64);
                            let insertions = if is_gap { rng.random_range(0..8u64) } else { 0 };
                            let deletions = if is_gap { rng.random_range(0..8u64) } else { 0 };
                            let score = if rng.random_bool(0.2) {
                                rng.random_range(-4..=4)
                            } else {
                                2 * matches as i64
                                    - 3 * substitutions as i64
                                    - 2 * (insertions + deletions) as i64
                            };
                            Part {
                                score,
                                counts: EditCounts {
                                    matches,
                                    substitutions,
                                    insertions,
                                    deletions,
                                },
                            }
                        }
                    };
                    let walk = make(false, &mut random);
                    let gap = if idx + 1 < len {
                        make(true, &mut random)
                    } else {
                        Part::default()
                    };
                    [walk, gap]
                })
                .collect();
            let min_identity = identities[case % identities.len()];
            let total_cols: u64 = parts
                .iter()
                .map(|p| p[0].counts.columns() + p[1].counts.columns())
                .sum();
            let min_columns = match case % 4 {
                0 => 0,
                1 => total_cols / 3,
                2 => total_cols.saturating_add(1),
                _ => random.random_range(0..=total_cols.max(1)),
            };
            let limits = JoinLimits {
                min_columns,
                min_identity,
            };
            let expected = best_run_quadratic(&parts, middle, limits);
            let actual = best_run_parts(&parts, middle, limits);
            assert_eq!(
                actual, expected,
                "case {case} len {len} middle {middle} limits {limits:?}"
            );
        }
    }

    #[test]
    fn join_memoization_reuses_links_and_gaps() {
        use crate::align::{AnchorConfig, ChainConfig, Strand};
        use crate::test_support::random_bases;
        let mut random = rng(0xca5e_9001);
        let query = random_bases(&mut random, 1_200);
        let mut contig = query[..900].to_vec();
        // Create 12 walks separated by divergent/gapped pieces so all 12 link in one chain.
        let mut walks = Vec::new();
        let (mut q, mut c) = (0u32, 0u32);
        let mut rebuilt = Vec::new();
        for idx in 0..12u32 {
            rebuilt.extend_from_slice(&query[q as usize..(q + 25) as usize]);
            walks.push(Walk {
                strand: Strand::Forward,
                contig: c,
                query: q,
                length: 25,
            });
            q += 25;
            c += 25;
            if idx + 1 < 12 {
                let q_gap = 6 + (idx % 3);
                let c_gap = 5 + ((idx + 1) % 4);
                rebuilt.extend(random_bases(&mut random, c_gap as usize));
                q += q_gap;
                c += c_gap;
            }
        }
        contig.clear();
        contig.extend_from_slice(&rebuilt);
        let table = QueryTable::new(
            &query,
            false,
            AnchorConfig::default(),
            ChainConfig::default(),
        )
        .unwrap();
        let context = JoinContext {
            table: &table,
            band: BandConfig::default(),
            limits: JoinLimits {
                min_columns: 80,
                min_identity: 0.7,
            },
        };
        let mut cached = JoinScratch::default();
        cached.prepare(&walks, &context);
        let mut shared_worker = JoinScratch::sharing(&context);
        for at in 0..walks.len() {
            let mut fresh = JoinScratch::default();
            fresh.prepare(&walks, &context);
            let expected = fresh
                .join_through(&walks, at, &contig, 100, &context)
                .unwrap();
            let got = cached
                .join_through(&walks, at, &contig, 100, &context)
                .unwrap();
            let got_shared = shared_worker
                .join_shared(&cached, &walks, at, &contig, 100, &context)
                .unwrap();
            assert_eq!(got, expected, "root {at}");
            assert_eq!(got_shared, expected, "shared root {at}");
        }
        // Twelve walks have eleven gaps; memoization aligns each gap exactly once across all roots
        // and never re-aligns winning gaps to build CIGAR runs.
        assert_eq!(cached.gap_alignments, 11);
        assert_eq!(shared_worker.gap_alignments, 0);
        assert!(cached.held_bytes() <= JoinScratch::bytes(walks.len(), &context));
    }
}
