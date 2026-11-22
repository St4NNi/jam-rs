//! Aligns the stretch around a walk again with gaps when its ends ask for it.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::dense::Walk;
use crate::align::BandConfig;
use crate::align::anchors::QueryTable;
use crate::align::kernel::AlignmentInput;
use crate::align::{
    Alignment, AlignmentConfig, AlignmentError, AlignmentWorkspace, EditOperation, Interval, Strand,
};
use crate::{FastMap, fast_hasher};
use std::hash::{Hash, Hasher};
use std::ops::Range;
use std::sync::{Arc, PoisonError, RwLock, RwLockReadGuard, RwLockWriteGuard};

/// A walk alignment proven to be the best for its query range and contig range, so the next
/// walk with the same inputs and its diagonals inside its band need not be aligned again. Only
/// alignments a walk returns are saved, never those of a range it widens.
#[derive(Clone, Copy, Debug)]
struct DenseOptimum {
    strand: Strand,
    /// The query range `start..end` that was aligned.
    query: (u64, u64),
    /// The oriented window range `low..high` that was aligned.
    contig: (u64, u64),
    /// The lowest and highest diagonal of the alignment path.
    diagonals: (i64, i64),
}

/// Number of kernel boxes grouped into one bounding envelope for `StrandBoxes`.
const BOX_BLOCK: usize = 32;

/// Bounding envelope over up to `BOX_BLOCK` kernel boxes on one strand.
#[derive(Clone, Copy, Debug)]
struct BoxEnvelope {
    min_row_start: u64,
    max_row_end: u64,
    min_col_start: u64,
    max_col_end: u64,
    min_diag_lo: i64,
    max_diag_hi: i64,
}

impl BoxEnvelope {
    fn of(bx: &KernelBox) -> Self {
        Self {
            min_row_start: bx.rows.start,
            max_row_end: bx.rows.end,
            min_col_start: bx.columns.start,
            max_col_end: bx.columns.end,
            min_diag_lo: bx.diagonals.0,
            max_diag_hi: bx.diagonals.1,
        }
    }

    fn expand(&mut self, bx: &KernelBox) {
        self.min_row_start = self.min_row_start.min(bx.rows.start);
        self.max_row_end = self.max_row_end.max(bx.rows.end);
        self.min_col_start = self.min_col_start.min(bx.columns.start);
        self.max_col_end = self.max_col_end.max(bx.columns.end);
        self.min_diag_lo = self.min_diag_lo.min(bx.diagonals.0);
        self.max_diag_hi = self.max_diag_hi.max(bx.diagonals.1);
    }

    #[inline(always)]
    fn may_hold(&self, cells: &KernelBox) -> bool {
        self.min_row_start <= cells.rows.start
            && cells.rows.end <= self.max_row_end
            && self.min_col_start <= cells.columns.start
            && cells.columns.end <= self.max_col_end
            && self.min_diag_lo <= cells.diagonals.0
            && cells.diagonals.1 <= self.max_diag_hi
    }
}

enum HeldSearch {
    NotHeld,
    HeldNoneFit,
    Fits(Option<Alignment>),
}

/// Per-strand containment index over `DenseResults::kernels` with block envelopes and monotonic
/// prefix maxima so dense repeat windows skip non-overlapping earlier boxes in O(log K).
#[derive(Clone, Debug, Default)]
struct StrandBoxes {
    indices: Vec<usize>,
    blocks: Vec<BoxEnvelope>,
    prefix_max_diag_hi: Vec<i64>,
    prefix_max_col_end: Vec<u64>,
    prefix_max_row_end: Vec<u64>,
}

impl StrandBoxes {
    fn push(&mut self, idx: usize, bx: &KernelBox) {
        let pos = self.indices.len();
        self.indices.push(idx);
        if pos.is_multiple_of(BOX_BLOCK) {
            self.blocks.push(BoxEnvelope::of(bx));
            let prev_diag = self.prefix_max_diag_hi.last().copied().unwrap_or(i64::MIN);
            let prev_col = self.prefix_max_col_end.last().copied().unwrap_or(0);
            let prev_row = self.prefix_max_row_end.last().copied().unwrap_or(0);
            self.prefix_max_diag_hi.push(prev_diag.max(bx.diagonals.1));
            self.prefix_max_col_end.push(prev_col.max(bx.columns.end));
            self.prefix_max_row_end.push(prev_row.max(bx.rows.end));
        } else {
            self.blocks.last_mut().expect("non-empty blocks").expand(bx);
            let d = self.prefix_max_diag_hi.last_mut().expect("non-empty");
            *d = (*d).max(bx.diagonals.1);
            let c = self.prefix_max_col_end.last_mut().expect("non-empty");
            *c = (*c).max(bx.columns.end);
            let r = self.prefix_max_row_end.last_mut().expect("non-empty");
            *r = (*r).max(bx.rows.end);
        }
    }

    fn find_holding(
        &self,
        cells: &KernelBox,
        kernels: &[(KernelBox, Option<Alignment>)],
        fits: impl Fn(&Option<Alignment>) -> bool,
    ) -> HeldSearch {
        if self.blocks.is_empty() {
            return HeldSearch::NotHeld;
        }
        let b_diag = self
            .prefix_max_diag_hi
            .partition_point(|&hi| hi < cells.diagonals.1);
        let b_col = self
            .prefix_max_col_end
            .partition_point(|&end| end < cells.columns.end);
        let b_row = self
            .prefix_max_row_end
            .partition_point(|&end| end < cells.rows.end);
        let first_block = b_diag.max(b_col).max(b_row);
        let mut any_held = false;
        for (offset, env) in self.blocks[first_block..].iter().enumerate() {
            if !env.may_hold(cells) {
                continue;
            }
            let block = first_block + offset;
            let start = block * BOX_BLOCK;
            let end = (start + BOX_BLOCK).min(self.indices.len());
            for &idx in &self.indices[start..end] {
                let (larger, found) = &kernels[idx];
                if larger.holds(cells) {
                    any_held = true;
                    if fits(found) {
                        return HeldSearch::Fits(found.clone());
                    }
                }
            }
        }
        if any_held {
            HeldSearch::HeldNoneFit
        } else {
            HeldSearch::NotHeld
        }
    }
}

/// Lock-striped window-shared bounded concurrent cache of identical kernel boxes.
const SHARED_BOX_SHARDS: usize = 16;
const SHARED_BOX_SHARD_MAX_ENTRIES: usize = 32;
const SHARED_BOX_SHARD_MAX_RUNS: usize = 4_096;

#[derive(Clone, Debug)]
struct CachedBox {
    strand: Strand,
    scores: AlignmentConfig,
    rows_start: u64,
    query_len: usize,
    contig_low: usize,
    contig_len: usize,
    query_offset: u64,
    contig_offset: u64,
    result: Option<Alignment>,
}

impl CachedBox {
    fn matches(
        &self,
        strand: Strand,
        scores: AlignmentConfig,
        aligned: AlignmentInput<'_>,
        table: &QueryTable,
        window: &[u8],
    ) -> bool {
        if self.strand != strand
            || self.scores != scores
            || self.query_len != aligned.query.len()
            || self.contig_len != aligned.contig.len()
        {
            return false;
        }
        let Some(contig_end) = self.contig_low.checked_add(self.contig_len) else {
            return false;
        };
        let Some(other_contig) = window.get(self.contig_low..contig_end) else {
            return false;
        };
        if other_contig != aligned.contig {
            return false;
        }
        self.rows_start == aligned.query_offset
            || query_bases_eq(table, self.rows_start, aligned.query)
    }
}

#[derive(Debug, Default)]
struct SharedBoxShard {
    map: FastMap<u64, Vec<CachedBox>>,
    entries: usize,
    runs: usize,
}

#[inline(always)]
fn read_rw<T>(lock: &RwLock<T>) -> RwLockReadGuard<'_, T> {
    lock.read().unwrap_or_else(PoisonError::into_inner)
}

#[inline(always)]
fn write_rw<T>(lock: &RwLock<T>) -> RwLockWriteGuard<'_, T> {
    lock.write().unwrap_or_else(PoisonError::into_inner)
}

#[derive(Debug)]
struct SharedBoxCache {
    shards: [RwLock<SharedBoxShard>; SHARED_BOX_SHARDS],
    #[cfg(test)]
    hits: std::sync::atomic::AtomicU64,
}

impl SharedBoxCache {
    fn new() -> Self {
        Self {
            shards: std::array::from_fn(|_| RwLock::new(SharedBoxShard::default())),
            #[cfg(test)]
            hits: std::sync::atomic::AtomicU64::new(0),
        }
    }

    #[inline(always)]
    fn shard_index(key: u64) -> usize {
        ((key >> 32) as usize) & (SHARED_BOX_SHARDS - 1)
    }

    fn get(
        &self,
        key: u64,
        strand: Strand,
        scores: AlignmentConfig,
        aligned: AlignmentInput<'_>,
        table: &QueryTable,
        window: &[u8],
    ) -> Option<Option<Alignment>> {
        let shard = read_rw(&self.shards[Self::shard_index(key)]);
        let entries = shard.map.get(&key)?;
        for entry in entries {
            if entry.matches(strand, scores, aligned, table, window) {
                let shifted = moved_offsets(
                    &entry.result,
                    entry.query_offset,
                    entry.contig_offset,
                    aligned.query_offset,
                    aligned.contig_offset,
                );
                if shifted.is_some() {
                    #[cfg(test)]
                    self.hits.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    return shifted;
                }
            }
        }
        None
    }

    #[allow(clippy::too_many_arguments)]
    fn insert(
        &self,
        key: u64,
        strand: Strand,
        scores: AlignmentConfig,
        aligned: AlignmentInput<'_>,
        offset: u64,
        table: &QueryTable,
        window: &[u8],
        result: &Option<Alignment>,
    ) {
        let new_runs = result.as_ref().map_or(0, |a| a.runs.len());
        if new_runs > SHARED_BOX_SHARD_MAX_RUNS {
            return;
        }
        let Some(contig_low) = aligned
            .contig_offset
            .checked_sub(offset)
            .and_then(|v| usize::try_from(v).ok())
        else {
            return;
        };
        let mut shard = write_rw(&self.shards[Self::shard_index(key)]);
        if shard.entries >= SHARED_BOX_SHARD_MAX_ENTRIES
            || shard.runs + new_runs > SHARED_BOX_SHARD_MAX_RUNS
        {
            return;
        }
        if shard.map.get(&key).is_some_and(|entries| {
            entries
                .iter()
                .any(|entry| entry.matches(strand, scores, aligned, table, window))
        }) {
            return;
        }
        shard.entries += 1;
        shard.runs += new_runs;
        shard.map.entry(key).or_default().push(CachedBox {
            strand,
            scores,
            rows_start: aligned.query_offset,
            query_len: aligned.query.len(),
            contig_low,
            contig_len: aligned.contig.len(),
            query_offset: aligned.query_offset,
            contig_offset: aligned.contig_offset,
            result: result.clone(),
        });
    }
}

/// The kernel results of the dense walks of one window, kept so later walks can use them.
#[derive(Debug, Default)]
pub struct DenseResults {
    optimum: Option<DenseOptimum>,
    /// Aligned cell boxes and their best alignment; `None` when no cell scores positive.
    kernels: Vec<(KernelBox, Option<Alignment>)>,
    /// Per-strand containment index over `kernels`.
    by_strand: [StrandBoxes; 2],
    /// The boxes of `kernels` by a hash of their kernel input, from the `SAME_FROM`th box on.
    same: FastMap<u64, Vec<usize>>,
    /// Window-shared concurrent cache of identical boxes across parallel tasks and the main loop.
    shared: Option<Arc<SharedBoxCache>>,
    /// Kernel results computed ahead on other threads, by their input; one is taken in place of
    /// running the kernel on that input.
    ahead: FastMap<KernelInput, Option<Alignment>>,
    /// Whether the kernel results made are kept in `made`, for another loop to take.
    keep_made: bool,
    made: Vec<(KernelInput, Option<Alignment>)>,
    /// Reusable query base buffers avoiding per-box allocations in `align_query_range`,
    /// `shared_result`, and circular backfill hashing.
    query_bases: Vec<u8>,
    union_bases: Vec<u8>,
    backfill_bases: Vec<u8>,
    #[cfg(test)]
    local_same_hits: u64,
}

/// The input of one kernel call in a window: strand, scores and band, and the query and contig
/// positions and lengths, which fix the bases.
#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub struct KernelInput {
    reverse: bool,
    scores: AlignmentConfig,
    query: (u64, usize),
    contig: (u64, usize),
}

impl DenseResults {
    /// Results backed by a window-shared concurrent identical-box cache for parallel lookahead.
    pub fn with_shared_cache() -> Self {
        Self {
            shared: Some(Arc::new(SharedBoxCache::new())),
            ..Self::default()
        }
    }

    /// Results that keep every kernel result they make, to be taken with `take_made`.
    pub fn keeping_made() -> Self {
        Self {
            keep_made: true,
            ..Self::default()
        }
    }

    /// Worker results that keep every kernel result they make and share `self`'s concurrent
    /// identical-box cache.
    pub fn keeping_made_sharing(&self) -> Self {
        Self {
            keep_made: true,
            shared: self.shared.clone(),
            ..Self::default()
        }
    }

    /// The kernel results made since the last call, by their input.
    pub fn take_made(&mut self) -> Vec<(KernelInput, Option<Alignment>)> {
        std::mem::take(&mut self.made)
    }

    /// Sets the kernel results computed ahead; those of the last call not taken are dropped.
    pub fn set_ahead(&mut self, made: Vec<(KernelInput, Option<Alignment>)>) {
        self.ahead.clear();
        self.ahead.extend(made);
    }

    fn push_kernel(&mut self, cells: KernelBox, found: Option<Alignment>) {
        let idx = self.kernels.len();
        let strand = usize::from(cells.strand.is_reverse());
        self.by_strand[strand].push(idx, &cells);
        self.kernels.push((cells, found));
    }
}

/// Boxes a window aligns before boxes with the same kernel input are looked up. A dense repeat
/// aligns the same bases at many positions; other windows align few boxes.
const SAME_FROM: usize = 4;

/// Turns the lookup of boxes with the same kernel input and of the fragments that hold a short
/// walk off, so tests can compare.
#[cfg(test)]
pub(crate) static SAME_OFF: std::sync::atomic::AtomicBool =
    std::sync::atomic::AtomicBool::new(false);

#[cfg(test)]
thread_local! {
    /// Per-thread test hook disabling identical-box reuse without racing other parallel tests.
    static FORCE_SAME_OFF: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Whether test hooks disable identical-box reuse so tests can compare against uncached kernels.
#[inline(always)]
fn same_off() -> bool {
    #[cfg(test)]
    {
        SAME_OFF.load(std::sync::atomic::Ordering::Relaxed)
            || FORCE_SAME_OFF.with(std::cell::Cell::get)
    }
    #[cfg(not(test))]
    {
        false
    }
}

/// Kernel results taken from an earlier box with the same input, for tests.
#[cfg(test)]
pub(crate) static SAME_FOUND: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

/// One walk of an alignment window: the walks after it, the forward window, the contig position
/// where the window starts, and the query.
#[derive(Clone, Copy)]
pub struct DenseWalk<'a> {
    /// The walk to align.
    pub walk: &'a Walk,
    /// The walks of the window after `walk`; the near ones share its kernel call.
    pub later: &'a [Walk],
    /// The forward window bases.
    pub window: &'a [u8],
    /// The contig position of the first window base.
    pub offset: u64,
    /// The query.
    pub table: &'a QueryTable,
}

/// The gapped alignment around a walk, widened on a linear query while it runs into an edge.
/// `None` when no positive alignment exists, or when `results` already holds the best alignment
/// of the same inputs.
pub fn align_dense_walk(
    input: DenseWalk<'_>,
    config: BandConfig,
    workspace: &mut AlignmentWorkspace,
    results: &mut DenseResults,
) -> Result<Option<Alignment>, AlignmentError> {
    let table = input.table;
    let length = u64::from(table.query_length());
    let margin = config.drift_margin();
    let mut extension = 2 * margin;
    loop {
        let range = query_range(input.walk, table, extension);
        let Some((alignment, proof)) =
            align_query_range(input, extension, config, workspace, results)?
        else {
            return Ok(None);
        };
        let (start, end) = (range.start, range.end);
        let runs_into_edge = !table.circular() && {
            let aligned_start = alignment.query_interval.start - start;
            let aligned_end = alignment.query_interval.end - start;
            (start > 0 && aligned_start <= margin)
                || (end < length && end - start - aligned_end <= margin)
        };
        if !runs_into_edge {
            results.optimum = proof.or(results.optimum);
            return Ok(Some(alignment));
        }
        extension = extension.saturating_mul(4);
    }
}

/// The query positions aligned around `walk`: `extension` bases on each side on a linear query,
/// the whole query from the walk on (running on over the origin) on a circular one.
fn query_range(walk: &Walk, table: &QueryTable, extension: u64) -> Range<u64> {
    let (start, length) = (u64::from(walk.query), u64::from(table.query_length()));
    if table.circular() {
        return start..start + length;
    }
    start.saturating_sub(extension)..(start + u64::from(walk.length) + extension).min(length)
}

/// Aligns a dense walk over the query positions of `extension`, with the proof that the result is
/// the best of its inputs when there is one.
fn align_query_range(
    input: DenseWalk<'_>,
    extension: u64,
    config: BandConfig,
    workspace: &mut AlignmentWorkspace,
    results: &mut DenseResults,
) -> Result<Option<(Alignment, Option<DenseOptimum>)>, AlignmentError> {
    let DenseWalk {
        walk,
        window,
        table,
        ..
    } = input;
    let range = query_range(walk, table, extension);
    let Some(cells) = KernelBox::around(walk, range.clone(), config, table, window.len() as u64)
    else {
        return Ok(None);
    };
    let diagonal = walk_diagonal(walk) + range.start as i64;
    let (low, high) = (cells.columns.start, cells.columns.end);
    let band = i64::from(config.max_band());
    if results.optimum.as_ref().is_some_and(|saved| {
        saved.strand == walk.strand
            && saved.query == (range.start, range.end)
            && saved.contig == (low, high)
            && saved.diagonals.0 >= diagonal - band
            && saved.diagonals.1 <= diagonal + band
    }) {
        return Ok(None);
    }
    let mut bases = std::mem::take(&mut results.query_bases);
    bases.clear();
    let outcome = align_query_range_bases(
        input, range, &cells, diagonal, extension, config, workspace, results, &mut bases,
    );
    results.query_bases = bases;
    outcome
}

#[allow(clippy::too_many_arguments)]
fn align_query_range_bases(
    input: DenseWalk<'_>,
    range: Range<u64>,
    cells: &KernelBox,
    diagonal: i64,
    extension: u64,
    config: BandConfig,
    workspace: &mut AlignmentWorkspace,
    results: &mut DenseResults,
    bases: &mut Vec<u8>,
) -> Result<Option<(Alignment, Option<DenseOptimum>)>, AlignmentError> {
    let DenseWalk {
        walk,
        window,
        offset,
        table,
        ..
    } = input;
    let (query_start, span) = (range.start, range.end - range.start);
    let (low, high) = (cells.columns.start, cells.columns.end);
    let band = i64::from(config.max_band());
    table.copy_bases(cells.rows.start, cells.rows.end - cells.rows.start, bases)?;
    let (aligned, scores) = cells.kernel_input(bases, window, offset, config);
    let found = match shared_result(input, cells, extension, config, workspace, results) {
        Some(found) => found,
        None => box_kernel(input, cells, bases, config, workspace, results)?,
    };
    let Some(alignment) = found else {
        return Ok(None);
    };
    let kernel_score = alignment.score;
    // A completion reaches a rows beyond the alignment, which the window keeps.
    let a = u64::from(table.anchors().a);
    let alignment = if alignment.query_interval.start - query_start <= a
        && span - (alignment.query_interval.end - query_start) <= a
    {
        workspace.complete_endpoints(alignment, aligned, a as usize, scores)?
    } else {
        alignment
    };
    let diagonals = path_diagonals(&alignment, window.len() as u64, offset, query_start);
    let outside = outside_pairs(
        diagonal - low as i64,
        (high - low) as i64,
        span as i64,
        band,
    );
    let outside = outside * i64::from(config.alignment.match_score);
    let proven = alignment.score >= kernel_score && i64::from(alignment.score) > outside;
    let proof = proven.then_some(DenseOptimum {
        strand: walk.strand,
        query: (range.start, range.end),
        contig: (low, high),
        diagonals,
    });
    Ok(Some((alignment, proof)))
}

/// The best local alignment of a kernel input, `None` when no cell scores positive.
fn kernel(
    workspace: &mut AlignmentWorkspace,
    aligned: AlignmentInput<'_>,
    strand: Strand,
    scores: AlignmentConfig,
) -> Result<Option<Alignment>, AlignmentError> {
    match workspace.align_fast(aligned, strand, scores) {
        Ok(alignment) => Ok(Some(alignment)),
        Err(AlignmentError::NoAlignment) => Ok(None),
        Err(error) => Err(error),
    }
}

/// The kernel result of `cells` taken from a larger box, `None` when it must be aligned alone.
/// When no aligned box holds `cells`, one box over the near later walks is aligned for all.
fn shared_result(
    input: DenseWalk<'_>,
    cells: &KernelBox,
    extension: u64,
    config: BandConfig,
    workspace: &mut AlignmentWorkspace,
    results: &mut DenseResults,
) -> Option<Option<Alignment>> {
    let (window_length, offset) = (input.window.len() as u64, input.offset);
    // The kernel's scores only grow with more cells, and it breaks ties by fixed positions and
    // state order. So the best path of a larger box that lies inside `cells` is also the path
    // the kernel finds in `cells`, and a box without a positive cell has none in its parts.
    let fits = |found: &Option<Alignment>| {
        found
            .as_ref()
            .is_none_or(|alignment| cells.holds_path(alignment, window_length, offset))
    };
    let strand_idx = usize::from(cells.strand.is_reverse());
    match results.by_strand[strand_idx].find_holding(cells, &results.kernels, fits) {
        HeldSearch::Fits(found) => return Some(found),
        HeldSearch::HeldNoneFit => return None,
        HeldSearch::NotHeld => {}
    }
    let union = near_walks_box(input, cells, extension, config);
    if union == *cells {
        return None;
    }
    let mut bases = std::mem::take(&mut results.union_bases);
    bases.clear();
    let span = union.rows.end - union.rows.start;
    // A box the kernel cannot align is left out: the walk's own call reports its errors.
    let found = input
        .table
        .copy_bases(union.rows.start, span, &mut bases)
        .ok()
        .and_then(|()| box_kernel(input, &union, &bases, config, workspace, results).ok());
    results.union_bases = bases;
    found.filter(|found| fits(found))
}

#[inline(always)]
fn box_hash(strand: Strand, scores: AlignmentConfig, query: &[u8], contig: &[u8]) -> u64 {
    let mut hasher = fast_hasher();
    (strand.is_reverse(), scores).hash(&mut hasher);
    (query, contig).hash(&mut hasher);
    hasher.finish()
}

/// Checks whether the query bases of `table` starting at `start` equal `expected` with zero copies.
fn query_bases_eq(table: &QueryTable, start: u64, expected: &[u8]) -> bool {
    let query = table.query();
    let span = expected.len();
    if !table.circular() {
        let Some(start) = usize::try_from(start).ok() else {
            return false;
        };
        let Some(end) = start.checked_add(span) else {
            return false;
        };
        return query.get(start..end) == Some(expected);
    }
    if query.is_empty() {
        return false;
    }
    let mut pos = (start % query.len() as u64) as usize;
    let mut done = 0usize;
    while done < span {
        let count = (span - done).min(query.len() - pos);
        if query[pos..pos + count] != expected[done..done + count] {
            return false;
        }
        done += count;
        pos = 0;
    }
    true
}

/// Passes a contiguous slice of `table`'s query bases for `rows` to `f`, avoiding copies except
/// when a circular query wraps over its origin.
fn with_query_bases<R>(
    table: &QueryTable,
    rows: &Range<u64>,
    scratch: &mut Vec<u8>,
    f: impl FnOnce(&[u8]) -> R,
) -> Option<R> {
    let query = table.query();
    let span = usize::try_from(rows.end - rows.start).ok()?;
    if !table.circular() {
        let start = usize::try_from(rows.start).ok()?;
        let end = start.checked_add(span)?;
        return Some(f(query.get(start..end)?));
    }
    if query.is_empty() {
        return None;
    }
    let start = (rows.start % query.len() as u64) as usize;
    if start + span <= query.len() {
        return Some(f(&query[start..start + span]));
    }
    scratch.clear();
    table
        .copy_bases(rows.start, rows.end - rows.start, scratch)
        .ok()?;
    Some(f(scratch))
}

/// Indexes the initial `0..SAME_FROM` kernel boxes once a serial window reaches `SAME_FROM`.
fn backfill_initial_same(
    results: &mut DenseResults,
    table: &QueryTable,
    window: &[u8],
    offset: u64,
    config: BandConfig,
) {
    let mut scratch = std::mem::take(&mut results.backfill_bases);
    for (at, (other, _)) in results.kernels.iter().enumerate() {
        if let Some(key) = with_query_bases(table, &other.rows, &mut scratch, |other_bases| {
            let (then, then_scores) = other.kernel_input(other_bases, window, offset, config);
            box_hash(other.strand, then_scores, then.query, then.contig)
        }) {
            results.same.entry(key).or_default().push(at);
        }
    }
    results.backfill_bases = scratch;
}

/// The kernel result of `cells`, whose query rows hold `bases`, added to `results`. In a window
/// that aligned many boxes, the result of an earlier box with the same bases and scores is moved
/// to the positions of `cells`: the kernel reads only the bases and scores, and adds the
/// positions where its inputs start to every result.
fn box_kernel(
    input: DenseWalk<'_>,
    cells: &KernelBox,
    bases: &[u8],
    config: BandConfig,
    workspace: &mut AlignmentWorkspace,
    results: &mut DenseResults,
) -> Result<Option<Alignment>, AlignmentError> {
    let (window, offset) = (input.window, input.offset);
    let (aligned, scores) = cells.kernel_input(bases, window, offset, config);
    let ahead_input = (results.keep_made || !results.ahead.is_empty()).then(|| KernelInput {
        reverse: cells.strand.is_reverse(),
        scores,
        query: (aligned.query_offset, aligned.query.len()),
        contig: (aligned.contig_offset, aligned.contig.len()),
    });
    if let Some(found) = ahead_input.and_then(|ki| results.ahead.remove(&ki)) {
        results.push_kernel(cells.clone(), found.clone());
        return Ok(found);
    }
    let off = same_off();
    if !off
        && results.shared.is_none()
        && results.kernels.len() == SAME_FROM
        && results.same.is_empty()
    {
        backfill_initial_same(results, input.table, window, offset, config);
    }
    let use_dedup = !off && (results.shared.is_some() || results.kernels.len() >= SAME_FROM);
    let key = use_dedup.then(|| box_hash(cells.strand, scores, aligned.query, aligned.contig));
    let mut from_shared = false;
    let earlier = key.and_then(|key| {
        if let Some(local) = results.same.get(&key).and_then(|indices| {
            indices.iter().find_map(|&at| {
                let (other, found) = &results.kernels[at];
                if other.strand != cells.strand
                    || other.rows.end - other.rows.start != cells.rows.end - cells.rows.start
                    || other.columns.end - other.columns.start
                        != cells.columns.end - cells.columns.start
                {
                    return None;
                }
                let (then, then_scores) = other.kernel_input(&[], window, offset, config);
                if then_scores != scores || then.contig != aligned.contig {
                    return None;
                }
                if other.rows.start != cells.rows.start
                    && !query_bases_eq(input.table, other.rows.start, aligned.query)
                {
                    return None;
                }
                moved_offsets(
                    found,
                    then.query_offset,
                    then.contig_offset,
                    aligned.query_offset,
                    aligned.contig_offset,
                )
            })
        }) {
            #[cfg(test)]
            {
                results.local_same_hits += 1;
            }
            return Some(local);
        }
        let shared = results.shared.as_ref()?;
        let found = shared.get(key, cells.strand, scores, aligned, input.table, window)?;
        from_shared = true;
        Some(found)
    });
    #[cfg(test)]
    if earlier.is_some() {
        SAME_FOUND.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    }
    let found = match earlier {
        Some(found) => {
            if from_shared && let Some(key) = key {
                results
                    .same
                    .entry(key)
                    .or_default()
                    .push(results.kernels.len());
            }
            found
        }
        None => {
            let found = kernel(workspace, aligned, cells.strand, scores)?;
            if let (true, Some(ki)) = (results.keep_made, ahead_input) {
                results.made.push((ki, found.clone()));
            }
            if let Some(key) = key {
                results
                    .same
                    .entry(key)
                    .or_default()
                    .push(results.kernels.len());
                if let Some(shared) = &results.shared {
                    shared.insert(
                        key,
                        cells.strand,
                        scores,
                        aligned,
                        offset,
                        input.table,
                        window,
                        &found,
                    );
                }
            }
            found
        }
    };
    results.push_kernel(cells.clone(), found.clone());
    Ok(found)
}

/// The kernel result `found` from `(from_query, from_contig)`, moved to `(to_query, to_contig)`.
/// `None` when a position would not fit.
fn moved_offsets(
    found: &Option<Alignment>,
    from_query: u64,
    from_contig: u64,
    to_query: u64,
    to_contig: u64,
) -> Option<Option<Alignment>> {
    let Some(alignment) = found else {
        return Some(None);
    };
    if from_query == to_query && from_contig == to_contig {
        return Some(Some(alignment.clone()));
    }
    let shift = |interval: Interval, from: u64, to: u64| {
        let start = interval.start.checked_sub(from)?.checked_add(to)?;
        let end = interval.end.checked_sub(from)?.checked_add(to)?;
        Interval::new(start, end).ok()
    };
    Some(Some(Alignment {
        query_interval: shift(alignment.query_interval, from_query, to_query)?,
        contig_interval: shift(alignment.contig_interval, from_contig, to_contig)?,
        runs: alignment.runs.clone(),
        ..*alignment
    }))
}

/// The smallest box that holds `cells` and the boxes of the later walks near its walk (on the
/// same strand, the diagonal within one band, the start within one margin), up to four times
/// the cells of `cells`.
fn near_walks_box(
    input: DenseWalk<'_>,
    cells: &KernelBox,
    extension: u64,
    config: BandConfig,
) -> KernelBox {
    let DenseWalk {
        walk, later, table, ..
    } = input;
    let (band, margin) = (i64::from(config.max_band()), config.drift_margin() as i64);
    let (diagonal, query) = (walk_diagonal(walk), i64::from(walk.query));
    let limit = cells.cells().saturating_mul(4);
    let window_length = input.window.len() as u64;
    let mut union = cells.clone();
    let near = later.iter().take_while(|other| {
        other.strand == walk.strand && (table.circular() || walk_diagonal(other) <= diagonal + band)
    });
    for other in near {
        if (walk_diagonal(other) - diagonal).abs() > band
            || (i64::from(other.query) - query).abs() > margin
        {
            continue;
        }
        let range = query_range(other, table, extension);
        let Some(other) = KernelBox::around(other, range, config, table, window_length) else {
            continue;
        };
        let wider = union.union(&other);
        if wider.cells() <= limit {
            union = wider;
        }
    }
    union
}

/// Oriented window position minus query position at the start of a walk.
fn walk_diagonal(walk: &Walk) -> i64 {
    i64::from(walk.contig) - i64::from(walk.query)
}

/// The cells of one kernel call: query rows (counted on over the origin of a circular query),
/// oriented window columns, and the band, the diagonals (column minus row) from `diagonals.0`
/// to `diagonals.1`.
#[derive(Clone, Debug, Eq, PartialEq)]
struct KernelBox {
    strand: Strand,
    rows: Range<u64>,
    columns: Range<u64>,
    diagonals: (i64, i64),
}

impl KernelBox {
    /// The cells aligned around `walk` over the query positions `range`, `None` when the window
    /// holds no column for them.
    fn around(
        walk: &Walk,
        range: Range<u64>,
        config: BandConfig,
        table: &QueryTable,
        window_length: u64,
    ) -> Option<Self> {
        let (query_start, span) = (range.start, range.end - range.start);
        let margin = config.drift_margin() as i64;
        let diagonal = walk_diagonal(walk) + query_start as i64;
        let low = (diagonal - margin).max(0) as u64;
        let high = ((diagonal + span as i64 + margin).max(0) as u64).min(window_length);
        if low >= high {
            return None;
        }
        // Rows before the first and after the last that can meet the contig within the band,
        // and an endpoint completion's reach, hold no cells: the kernel reads only the rows
        // between.
        let band = i64::from(config.max_band());
        let reach = band + i64::from(table.anchors().a);
        let first_row = (low as i64 - diagonal - reach).clamp(0, span as i64) as u64;
        let last_row = (high as i64 - diagonal + reach).clamp(first_row as i64, span as i64);
        Some(Self {
            strand: walk.strand,
            rows: query_start + first_row..query_start + last_row as u64,
            columns: low..high,
            diagonals: (walk_diagonal(walk) - band, walk_diagonal(walk) + band),
        })
    }

    /// The smallest box that holds both boxes, on the strand of `self`.
    fn union(&self, other: &Self) -> Self {
        Self {
            strand: self.strand,
            rows: self.rows.start.min(other.rows.start)..self.rows.end.max(other.rows.end),
            columns: self.columns.start.min(other.columns.start)
                ..self.columns.end.max(other.columns.end),
            diagonals: (
                self.diagonals.0.min(other.diagonals.0),
                self.diagonals.1.max(other.diagonals.1),
            ),
        }
    }

    /// An upper bound of the cells: rows times band diagonals.
    fn cells(&self) -> u64 {
        let width = (self.diagonals.1 - self.diagonals.0 + 1) as u64;
        (self.rows.end - self.rows.start).saturating_mul(width)
    }

    /// Whether every cell of `other` lies in this box.
    fn holds(&self, other: &Self) -> bool {
        self.strand == other.strand
            && self.rows.start <= other.rows.start
            && other.rows.end <= self.rows.end
            && self.columns.start <= other.columns.start
            && other.columns.end <= self.columns.end
            && self.diagonals.0 <= other.diagonals.0
            && other.diagonals.1 <= self.diagonals.1
    }

    /// Whether every cell of the path of `alignment` (of the window of `window_length` bases
    /// from contig position `offset`) lies in this box.
    fn holds_path(&self, alignment: &Alignment, window_length: u64, offset: u64) -> bool {
        let (start, end) = (
            alignment.contig_interval.start - offset,
            alignment.contig_interval.end - offset,
        );
        let columns = if alignment.strand.is_reverse() {
            window_length - end..window_length - start
        } else {
            start..end
        };
        let diagonals = path_diagonals(alignment, window_length, offset, 0);
        self.strand == alignment.strand
            && self.rows.start <= alignment.query_interval.start
            && alignment.query_interval.end <= self.rows.end
            && self.columns.start <= columns.start
            && columns.end <= self.columns.end
            && self.diagonals.0 <= diagonals.0
            && diagonals.1 <= self.diagonals.1
    }

    /// The kernel input and scores of this box, with `bases` the query bases of its rows.
    fn kernel_input<'a>(
        &self,
        bases: &'a [u8],
        window: &'a [u8],
        offset: u64,
        config: BandConfig,
    ) -> (AlignmentInput<'a>, AlignmentConfig) {
        let length = window.len() as u64;
        let (low, high) = if self.strand.is_reverse() {
            (length - self.columns.end, length - self.columns.start)
        } else {
            (self.columns.start, self.columns.end)
        };
        // The narrowest band around a whole diagonal that reaches both outer diagonals.
        let width = (self.diagonals.1 - self.diagonals.0 + 1) / 2;
        let centre = self.diagonals.0 + width;
        let scores = AlignmentConfig {
            band_width: width as u32,
            diagonal_offset: centre - self.columns.start as i64 + self.rows.start as i64,
            ..config.alignment
        };
        let aligned = AlignmentInput {
            query: bases,
            query_offset: self.rows.start,
            contig: &window[low as usize..high as usize],
            contig_offset: offset + low,
        };
        (aligned, scores)
    }
}

/// The most paired bases of any diagonal outside the band of width `band` around `centre`, in a
/// matrix of `rows` query and `columns` contig bases. Every other operation scores at most zero,
/// so an alignment that scores more than these bases of matches is the best for its inputs.
fn outside_pairs(centre: i64, columns: i64, rows: i64, band: i64) -> i64 {
    let left = (rows - (band + 1 - centre).max(0)).max(0).min(columns);
    let right = (columns - (centre + band + 1).max(0)).max(0).min(rows);
    left.max(right)
}

/// The lowest and highest diagonal (oriented window position minus query position from
/// `query_start`) that the path of `alignment` visits.
fn path_diagonals(
    alignment: &Alignment,
    window_length: u64,
    offset: u64,
    query_start: u64,
) -> (i64, i64) {
    let mut contig_at = if alignment.strand.is_reverse() {
        window_length - (alignment.contig_interval.end - offset)
    } else {
        alignment.contig_interval.start - offset
    };
    let mut query_at = alignment.query_interval.start - query_start;
    let first = contig_at as i64 - query_at as i64;
    let mut diagonals = (first, first);
    for run in &alignment.runs {
        let length = u64::from(run.length());
        match run.operation() {
            EditOperation::Deletion => contig_at += length,
            EditOperation::Insertion => query_at += length,
            EditOperation::Match | EditOperation::Substitution => {
                query_at += length;
                contig_at += length;
            }
        }
        let diagonal = contig_at as i64 - query_at as i64;
        diagonals = (diagonals.0.min(diagonal), diagonals.1.max(diagonal));
    }
    diagonals
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::align::{AnchorConfig, ChainConfig, dense_walks};
    use crate::seeds::reverse_complement;
    use crate::test_support::{random_bases, rng};
    use rand::RngExt;
    use rayon::prelude::*;
    use std::sync::atomic::Ordering;

    struct ForceSameOffGuard;

    impl ForceSameOffGuard {
        fn enable() -> Self {
            FORCE_SAME_OFF.with(|flag| flag.set(true));
            Self
        }
    }

    impl Drop for ForceSameOffGuard {
        fn drop(&mut self) {
            FORCE_SAME_OFF.with(|flag| flag.set(false));
        }
    }

    #[test]
    fn strand_boxes_matches_linear_scan_randomized() {
        let mut random = rng(0x57fa_b0c5);
        let mut kernels: Vec<(KernelBox, Option<Alignment>)> = Vec::new();
        let mut by_strand: [StrandBoxes; 2] = Default::default();
        for i in 0..400usize {
            let strand = if i % 2 == 0 {
                Strand::Forward
            } else {
                Strand::Reverse
            };
            let r0 = random.random_range(0..500u64);
            let r1 = r0 + random.random_range(10..400u64);
            let c0 = random.random_range(0..1_000u64);
            let c1 = c0 + random.random_range(10..600u64);
            let d0 = random.random_range(-500..500i64);
            let d1 = d0 + random.random_range(5..300i64);
            let bx = KernelBox {
                strand,
                rows: r0..r1,
                columns: c0..c1,
                diagonals: (d0, d1),
            };
            // Alternate None (fits every sub-box) and Some with a marker score.
            let found = (i % 5 == 0).then(|| Alignment {
                score: i as i32,
                strand,
                query_interval: Interval::new(r0, r1).unwrap(),
                contig_interval: Interval::new(c0, c1).unwrap(),
                runs: Vec::new(),
            });
            let idx = kernels.len();
            by_strand[usize::from(strand.is_reverse())].push(idx, &bx);
            kernels.push((bx, found));
        }
        for _ in 0..800usize {
            let strand = if random.random_bool(0.5) {
                Strand::Forward
            } else {
                Strand::Reverse
            };
            let r0 = random.random_range(0..500u64);
            let r1 = r0 + random.random_range(5..100u64);
            let c0 = random.random_range(0..1_000u64);
            let c1 = c0 + random.random_range(5..120u64);
            let d0 = random.random_range(-500..500i64);
            let d1 = d0 + random.random_range(1..80i64);
            let cells = KernelBox {
                strand,
                rows: r0..r1,
                columns: c0..c1,
                diagonals: (d0, d1),
            };
            // Deterministic predicate matching arbitrary subset of alignments.
            let fits =
                |found: &Option<Alignment>| found.as_ref().is_some_and(|a| a.score % 15 == 0);
            let linear = {
                let mut held = kernels
                    .iter()
                    .filter(|(larger, _)| larger.holds(&cells))
                    .peekable();
                if held.peek().is_none() {
                    0u8
                } else if let Some((_, found)) = held.find(|(_, found)| fits(found)) {
                    assert!(found.is_some());
                    2u8
                } else {
                    1u8
                }
            };
            let linear_score = kernels
                .iter()
                .filter(|(larger, _)| larger.holds(&cells))
                .find(|(_, found)| fits(found))
                .and_then(|(_, found)| found.as_ref().map(|a| a.score));
            let indexed =
                by_strand[usize::from(strand.is_reverse())].find_holding(&cells, &kernels, fits);
            match indexed {
                HeldSearch::NotHeld => assert_eq!(linear, 0),
                HeldSearch::HeldNoneFit => assert_eq!(linear, 1),
                HeldSearch::Fits(found) => {
                    assert_eq!(linear, 2);
                    assert_eq!(found.as_ref().map(|a| a.score), linear_score);
                }
            }
        }
    }

    #[test]
    fn shared_box_cache_matches_uncached_on_tandem_repeats_both_strands() {
        // Tandem repeat array with an internal deletion/substitution motif repeated many times on
        // both forward and reverse strands: serial (`SAME_FROM = 4`) and multi-threaded
        // `SharedBoxCache` + `keeping_made_sharing` must match uncached (`FORCE_SAME_OFF = true`)
        // bit-for-bit while reusing identical boxes heavily.
        let mut generator = rng(0x5a4e_c4c4);
        let unit = b"ACGTACGTACGTTTACGTACGTAC";
        let mut query = random_bases(&mut generator, 180);
        query.extend(unit.repeat(12));
        query.extend(random_bases(&mut generator, 180));

        // Build a mutated copy of the repeat block repeated 14 times on forward + 14 on reverse.
        let mut repeat_mut = unit.repeat(12);
        repeat_mut[120] = b'G';
        repeat_mut.insert(180, b'C');
        let mut window = random_bases(&mut generator, 120);
        for _ in 0..8 {
            window.extend_from_slice(&repeat_mut);
            window.extend_from_slice(b"GGCCGGCC");
        }
        let rev_repeat = reverse_complement(&repeat_mut);
        for _ in 0..8 {
            window.extend_from_slice(&rev_repeat);
            window.extend_from_slice(b"TTAATTAA");
        }
        window.extend(random_bases(&mut generator, 120));

        let config = BandConfig {
            max_drift: 64,
            ..BandConfig::default()
        };
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap();

        for circular in [false, true] {
            let table = QueryTable::new(
                &query,
                circular,
                AnchorConfig::default(),
                ChainConfig::default(),
            )
            .unwrap();
            let walks = dense_walks(&table, &window, 0, config, 64 << 20)
                .unwrap()
                .walks;
            let sample: Vec<usize> = walks
                .iter()
                .enumerate()
                .filter(|(_, w)| w.length >= 40)
                .map(|(i, _)| i)
                .step_by(3)
                .take(180)
                .collect();
            let has_fwd = sample.iter().any(|&i| !walks[i].strand.is_reverse());
            let has_rev = sample.iter().any(|&i| walks[i].strand.is_reverse());
            assert!(
                has_fwd && has_rev,
                "expected both strands in tandem repeat walks (circular={circular})"
            );

            // 1. Uncached reference (`FORCE_SAME_OFF = true`).
            let uncached: Vec<Option<Alignment>> = {
                let _guard = ForceSameOffGuard::enable();
                let mut ws = AlignmentWorkspace::default();
                let mut results = DenseResults::default();
                sample
                    .iter()
                    .map(|&idx| {
                        let input = DenseWalk {
                            walk: &walks[idx],
                            later: &walks[idx + 1..],
                            window: &window,
                            offset: 37,
                            table: &table,
                        };
                        align_dense_walk(input, config, &mut ws, &mut results).unwrap()
                    })
                    .collect()
            };

            // 2. Serial cached (`SAME_FROM = 4`).
            let mut serial_results = DenseResults::default();
            let serial: Vec<Option<Alignment>> = {
                let mut ws = AlignmentWorkspace::default();
                sample
                    .iter()
                    .map(|&idx| {
                        let input = DenseWalk {
                            walk: &walks[idx],
                            later: &walks[idx + 1..],
                            window: &window,
                            offset: 37,
                            table: &table,
                        };
                        align_dense_walk(input, config, &mut ws, &mut serial_results).unwrap()
                    })
                    .collect()
            };
            assert_eq!(
                serial, uncached,
                "serial SAME_FROM=4 parity circular={circular}"
            );
            assert!(
                serial_results.local_same_hits > 0,
                "expected serial box reuse on tandem repeat (circular={circular})"
            );

            // 3. Parallel `SharedBoxCache` + `keeping_made_sharing` + main-loop `set_ahead`.
            let mut main_results = DenseResults::with_shared_cache();
            let made: Vec<(KernelInput, Option<Alignment>)> = pool.install(|| {
                sample
                    .par_chunks(16)
                    .map(|chunk| {
                        let mut ws = AlignmentWorkspace::default();
                        let mut worker = main_results.keeping_made_sharing();
                        for &idx in chunk {
                            let input = DenseWalk {
                                walk: &walks[idx],
                                later: &walks[idx + 1..],
                                window: &window,
                                offset: 37,
                                table: &table,
                            };
                            let _ = align_dense_walk(input, config, &mut ws, &mut worker).unwrap();
                        }
                        worker.take_made()
                    })
                    .flatten()
                    .collect()
            });
            main_results.set_ahead(made);
            let parallel: Vec<Option<Alignment>> = {
                let mut ws = AlignmentWorkspace::default();
                sample
                    .iter()
                    .map(|&idx| {
                        let input = DenseWalk {
                            walk: &walks[idx],
                            later: &walks[idx + 1..],
                            window: &window,
                            offset: 37,
                            table: &table,
                        };
                        align_dense_walk(input, config, &mut ws, &mut main_results).unwrap()
                    })
                    .collect()
            };
            assert_eq!(
                parallel, uncached,
                "parallel SharedBoxCache parity circular={circular}"
            );
            let shared_hits = main_results
                .shared
                .as_ref()
                .unwrap()
                .hits
                .load(Ordering::Relaxed);
            assert!(
                shared_hits > 0,
                "expected SharedBoxCache hits across parallel workers (circular={circular})"
            );
        }
    }
}
