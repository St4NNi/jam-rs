//! Endpoint completion through a few bases beyond each end, and the affine matrix it shares
//! with the pieces of joins.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::geometry::{DELETION, INSERTION, MATCH, START};
use super::{AlignmentConfig, AlignmentInput, AlignmentWorkspace};
use crate::align::cigar::{append_runs, runs_of};
use crate::align::{Alignment, AlignmentError, EditOperation, EditRun, Interval, Strand};
use crate::seeds::complement;

/// A score no path reaches; adding scoring terms to it cannot overflow.
const NEGATIVE: i32 = i32::MIN / 4;

/// Unreachable score sentinel for the 16-lane `i16` AVX2 anti-diagonal path.
#[cfg(target_arch = "x86_64")]
const NEGATIVE_I16: i16 = i16::MIN;

/// The previous states of a cell before any is known: two bits per state, the top two zero.
const INITIAL_PREVIOUS: u8 = START | (START << 2) | (START << 4);

/// Minimum matrix side (rows and columns) to dispatch the AVX2 anti-diagonal kernel.
#[cfg(target_arch = "x86_64")]
const AVX2_MIN_SIDE: usize = 16;

/// Folded sentinel bytes for unknown query and contig bases in the AVX2 endpoint kernel.
#[cfg(target_arch = "x86_64")]
const QUERY_UNKNOWN: u8 = 0;
#[cfg(target_arch = "x86_64")]
const CONTIG_UNKNOWN: u8 = 5;

#[cfg(target_arch = "x86_64")]
#[inline(always)]
fn wave_stride(side: usize) -> usize {
    side.next_multiple_of(8)
}

/// Reusable buffers of the endpoint matrices.
#[derive(Debug, Default)]
pub(in crate::align) struct EndpointWorkspace {
    /// Two rows of the three state scores (scalar path).
    rows: [Vec<[i32; 3]>; 2],
    /// Three anti-diagonal waves of the three state scores (AVX2 path), each `3 * stride` i32s.
    #[cfg(target_arch = "x86_64")]
    waves: [Vec<i32>; 3],
    /// Folded query and reversed folded contig bytes (AVX2 path).
    #[cfg(target_arch = "x86_64")]
    folded: Vec<u8>,
    /// The previous state of each state of each cell, two bits each.
    previous: Vec<u8>,
    operations: Vec<EditOperation>,
    left_query: Vec<u8>,
    left_contig: Vec<u8>,
}

impl EndpointWorkspace {
    /// Exact byte budget held after `fit(side)` for matrices up to `side x side`.
    pub(in crate::align) fn budget_bytes(side: usize) -> usize {
        let base = side * side
            + 2 * side * size_of::<[i32; 3]>()
            + 2 * side.saturating_sub(1) * size_of::<EditOperation>();
        #[cfg(target_arch = "x86_64")]
        {
            base + 3 * 3 * wave_stride(side) * size_of::<i32>() + 2 * side.saturating_sub(1)
        }
        #[cfg(not(target_arch = "x86_64"))]
        {
            base
        }
    }

    /// Holds exactly the buffers of `affine_path` matrices of at most `side` rows and columns,
    /// so they never grow past them and keep nothing more from larger matrices before. All
    /// buffers of another size are freed before any new one is taken.
    pub(in crate::align) fn fit(&mut self, side: usize) {
        let (cells, operations) = (side * side, 2 * side.saturating_sub(1));
        #[cfg(target_arch = "x86_64")]
        let (wave_len, folded_len) = (3 * wave_stride(side), 2 * side.saturating_sub(1));
        fn free<T>(buffer: &mut Vec<T>, capacity: usize) {
            if buffer.capacity() != capacity {
                *buffer = Vec::new();
            }
        }
        fn take<T>(buffer: &mut Vec<T>, capacity: usize) {
            if buffer.capacity() != capacity {
                *buffer = Vec::with_capacity(capacity);
            }
        }
        free(&mut self.previous, cells);
        self.rows.iter_mut().for_each(|row| free(row, side));
        #[cfg(target_arch = "x86_64")]
        {
            self.waves.iter_mut().for_each(|wave| free(wave, wave_len));
            free(&mut self.folded, folded_len);
        }
        free(&mut self.operations, operations);
        free(&mut self.left_query, 0);
        free(&mut self.left_contig, 0);
        take(&mut self.previous, cells);
        self.rows.iter_mut().for_each(|row| take(row, side));
        #[cfg(target_arch = "x86_64")]
        {
            self.waves.iter_mut().for_each(|wave| take(wave, wave_len));
            take(&mut self.folded, folded_len);
        }
        take(&mut self.operations, operations);
    }

    /// The bytes all buffers hold now.
    #[cfg(test)]
    pub(in crate::align) fn held_bytes(&self) -> usize {
        let base = self.previous.capacity()
            + self.rows.iter().map(Vec::capacity).sum::<usize>() * size_of::<[i32; 3]>()
            + self.operations.capacity() * size_of::<EditOperation>()
            + self.left_query.capacity()
            + self.left_contig.capacity();
        #[cfg(target_arch = "x86_64")]
        {
            base + self.waves.iter().map(Vec::capacity).sum::<usize>() * size_of::<i32>()
                + self.folded.capacity()
        }
        #[cfg(not(target_arch = "x86_64"))]
        {
            base
        }
    }
}

/// Where a path of the affine matrix may end.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(in crate::align) enum PathEnd {
    /// At the last base of the query or of the contig, wherever it scores best.
    Free,
    /// At the last base of both.
    Corner,
}

/// A path from the first bases of both sides: its runs, its score and the bases it takes.
pub(in crate::align) struct AffinePath {
    pub(in crate::align) runs: Vec<EditRun>,
    pub(in crate::align) score: i32,
    query_bases: usize,
    contig_bases: usize,
}

impl AffinePath {
    pub(super) fn new(
        runs: Vec<EditRun>,
        score: i32,
        query_bases: usize,
        contig_bases: usize,
    ) -> Self {
        Self {
            runs,
            score,
            query_bases,
            contig_bases,
        }
    }
}

impl AlignmentWorkspace {
    /// Extends `core`, an alignment from `align` over the same `input`, by an anchored
    /// semi-global alignment of at most `max_extension` bases beyond each end. The result is
    /// rescored over all its runs.
    pub(in crate::align) fn complete_endpoints(
        &mut self,
        core: Alignment,
        input: AlignmentInput<'_>,
        max_extension: usize,
        config: AlignmentConfig,
    ) -> Result<Alignment, AlignmentError> {
        config.validate()?;
        self.complete_current(core, input, max_extension, config)
    }

    /// Complements only the endpoint slices on demand, avoiding a full-contig reverse complement.
    pub(in crate::align) fn complete_current(
        &mut self,
        core: Alignment,
        input: AlignmentInput<'_>,
        max_extension: usize,
        config: AlignmentConfig,
    ) -> Result<Alignment, AlignmentError> {
        complete(&mut self.endpoint, core, input, max_extension, config)
    }
}

/// `complete_endpoints` using `input.contig` on the forward strand, complementing endpoint slices
/// on demand when `core.strand == Strand::Reverse`.
fn complete(
    workspace: &mut EndpointWorkspace,
    core: Alignment,
    input: AlignmentInput<'_>,
    max_extension: usize,
    config: AlignmentConfig,
) -> Result<Alignment, AlignmentError> {
    core.validate()?;
    let contig = input.contig;
    let span = CoreSpan::of(&core, input, contig)?;
    let query = input.query;
    let left = extend_left(
        workspace,
        query,
        contig,
        core.strand,
        &span,
        max_extension,
        config,
    )?;
    let query_limit = span
        .query_end
        .saturating_add(max_extension)
        .min(query.len());
    let contig_limit = span
        .contig_end
        .saturating_add(max_extension)
        .min(contig.len());
    let right = if core.strand.is_reverse() {
        let mut right_contig = std::mem::take(&mut workspace.left_contig);
        right_contig.clear();
        let len = contig.len();
        right_contig.extend(
            contig[len - contig_limit..len - span.contig_end]
                .iter()
                .rev()
                .map(|&base| complement(base)),
        );
        let path = affine_path(
            workspace,
            &query[span.query_end..query_limit],
            &right_contig,
            config,
            PathEnd::Free,
        );
        workspace.left_contig = right_contig;
        path?
    } else {
        affine_path(
            workspace,
            &query[span.query_end..query_limit],
            &contig[span.contig_end..contig_limit],
            config,
            PathEnd::Free,
        )?
    };
    let ends = [left, right];
    place_completion(core, &ends, &span, input, contig.len(), config)
}

/// The query and oriented contig positions of a core alignment in its windows.
struct CoreSpan {
    query_start: usize,
    query_end: usize,
    contig_start: usize,
    contig_end: usize,
}

impl CoreSpan {
    fn of(
        core: &Alignment,
        input: AlignmentInput<'_>,
        contig: &[u8],
    ) -> Result<Self, AlignmentError> {
        let local = |position: u64, offset: u64| {
            position
                .checked_sub(offset)
                .and_then(|value| usize::try_from(value).ok())
                .ok_or(AlignmentError::EndpointOutsideWindow)
        };
        let query_start = local(core.query_interval.start, input.query_offset)?;
        let query_end = local(core.query_interval.end, input.query_offset)?;
        let local_start = local(core.contig_interval.start, input.contig_offset)?;
        let local_end = local(core.contig_interval.end, input.contig_offset)?;
        if query_end > input.query.len() || local_end > contig.len() {
            return Err(AlignmentError::EndpointOutsideWindow);
        }
        let (contig_start, contig_end) = match core.strand {
            Strand::Forward => (local_start, local_end),
            Strand::Reverse => (contig.len() - local_end, contig.len() - local_start),
        };
        Ok(Self {
            query_start,
            query_end,
            contig_start,
            contig_end,
        })
    }
}

/// The completion of the left end: the bases before the core, read backwards.
fn extend_left(
    workspace: &mut EndpointWorkspace,
    query: &[u8],
    contig: &[u8],
    strand: Strand,
    span: &CoreSpan,
    max_extension: usize,
    config: AlignmentConfig,
) -> Result<AffinePath, AlignmentError> {
    let (query_start, contig_start) = (span.query_start, span.contig_start);
    let query_bases = query_start.min(max_extension);
    let contig_bases = contig_start.min(max_extension);
    let mut left_query = std::mem::take(&mut workspace.left_query);
    let mut left_contig = std::mem::take(&mut workspace.left_contig);
    left_query.clear();
    left_query.extend(query[query_start - query_bases..query_start].iter().rev());
    left_contig.clear();
    if strand.is_reverse() {
        let from = contig.len() - contig_start;
        left_contig.extend(
            contig[from..from + contig_bases]
                .iter()
                .map(|&base| complement(base)),
        );
    } else {
        left_contig.extend(
            contig[contig_start - contig_bases..contig_start]
                .iter()
                .rev(),
        );
    }
    let left = affine_path(workspace, &left_query, &left_contig, config, PathEnd::Free);
    (workspace.left_query, workspace.left_contig) = (left_query, left_contig);
    let mut left = left?;
    left.runs.reverse();
    Ok(left)
}

/// The core with both completed ends joined to it, rescored and placed in the positions of
/// `input`. `contig_length` is the length of the contig window.
fn place_completion(
    mut core: Alignment,
    [left, right]: &[AffinePath; 2],
    span: &CoreSpan,
    input: AlignmentInput<'_>,
    contig_length: usize,
    config: AlignmentConfig,
) -> Result<Alignment, AlignmentError> {
    let mut runs = Vec::with_capacity(left.runs.len() + core.runs.len() + right.runs.len());
    append_runs(&mut runs, left.runs.iter().copied())?;
    append_runs(&mut runs, std::mem::take(&mut core.runs))?;
    append_runs(&mut runs, right.runs.iter().copied())?;
    core.score = score_runs(&runs, config);
    let position = |offset: u64, at: usize| {
        u64::try_from(at)
            .ok()
            .and_then(|at| offset.checked_add(at))
            .ok_or(AlignmentError::LengthOverflow)
    };
    core.query_interval = Interval::new(
        position(input.query_offset, span.query_start - left.query_bases)?,
        position(input.query_offset, span.query_end + right.query_bases)?,
    )?;
    let oriented_start = span.contig_start - left.contig_bases;
    let oriented_end = span.contig_end + right.contig_bases;
    let (forward_start, forward_end) = match core.strand {
        Strand::Forward => (oriented_start, oriented_end),
        Strand::Reverse => (contig_length - oriented_end, contig_length - oriented_start),
    };
    core.contig_interval = Interval::new(
        position(input.contig_offset, forward_start)?,
        position(input.contig_offset, forward_end)?,
    )?;
    core.runs = runs;
    core.validate()?;
    Ok(core)
}

/// The best end cell of an endpoint matrix so far.
#[derive(Clone, Copy)]
struct EndCell {
    score: i32,
    row: usize,
    column: usize,
    state: u8,
}

impl EndCell {
    /// Keeps the better cell: higher score, then the later (row + column, row, column) and the
    /// lower state. The comparison is a total order, so the visiting order does not matter.
    fn consider(&mut self, row: usize, column: usize, scores: [i32; 3]) {
        let (score, state) = maximum(scores);
        let order = |cell: &EndCell| {
            let (row, column) = (cell.row, cell.column);
            (
                row.saturating_add(column),
                row,
                column,
                std::cmp::Reverse(cell.state),
            )
        };
        let candidate = EndCell {
            score,
            row,
            column,
            state,
        };
        if score > self.score || (score == self.score && order(&candidate) > order(self)) {
            *self = candidate;
        }
    }
}

/// The score of a gap of `bases` bases.
fn gap_score(config: AlignmentConfig, bases: usize) -> i32 {
    let bases = i32::try_from(bases).unwrap_or(i32::MAX);
    let extend = config.gap_extend_score.saturating_mul(bases);
    config.gap_open_score.saturating_add(extend)
}

/// The highest score and its state; ties go to the lower state.
fn maximum(values: [i32; 3]) -> (i32, u8) {
    values
        .into_iter()
        .enumerate()
        .skip(1)
        .fold((values[0], MATCH), |best, (state, score)| {
            if score > best.0 {
                (score, state as u8)
            } else {
                best
            }
        })
}

/// The best alignment that starts at the first base of both `query` and `contig` and ends as
/// `end` allows. A gap of n bases scores the gap open score plus n gap extend scores.
pub(in crate::align) fn affine_path(
    workspace: &mut EndpointWorkspace,
    query: &[u8],
    contig: &[u8],
    config: AlignmentConfig,
    end: PathEnd,
) -> Result<AffinePath, AlignmentError> {
    if end == PathEnd::Free && (query.is_empty() || contig.is_empty()) {
        return Ok(AffinePath {
            runs: Vec::new(),
            score: 0,
            query_bases: 0,
            contig_bases: 0,
        });
    }
    let (rows, columns) = (query.len() + 1, contig.len() + 1);
    let matrix_cells = rows
        .checked_mul(columns)
        .ok_or(AlignmentError::LengthOverflow)?;
    if matrix_cells > config.max_cells {
        return Err(AlignmentError::MatrixTooLarge {
            cells: matrix_cells,
            max_cells: config.max_cells,
        });
    }
    #[cfg(target_arch = "x86_64")]
    if rows >= AVX2_MIN_SIDE && columns >= AVX2_MIN_SIDE && is_x86_feature_detected!("avx2") {
        if can_use_i16(rows, columns, config) {
            // SAFETY: AVX2 support and strict i16 score bounds were verified above.
            return unsafe { affine_path_avx2_i16(workspace, query, contig, config, end) };
        }
        if can_avoid_overflow(rows, columns, config) {
            // SAFETY: AVX2 support was verified at runtime above.
            return unsafe { affine_path_avx2(workspace, query, contig, config, end) };
        }
    }
    affine_path_scalar(workspace, query, contig, config, end)
}

/// A fixed-end walk gap. An unsupported width, score, or ambiguous bound asks the caller
/// to run the full corner matrix, including its scalar fallback.
pub(in crate::align) fn narrow_path(
    workspace: &mut EndpointWorkspace,
    query: &[u8],
    contig: &[u8],
    config: AlignmentConfig,
) -> Option<AffinePath> {
    #[cfg(target_arch = "x86_64")]
    {
        let (rows, columns) = (query.len() + 1, contig.len() + 1);
        let cells = rows.checked_mul(columns)?;
        if rows.abs_diff(columns) > 15
            || cells > config.max_cells
            || (rows + columns - 1).checked_mul(16)? > cells
            || !is_x86_feature_detected!("avx2")
            || !can_use_i16(rows, columns, config)
            || (rows + columns) as i64 * i64::from(config.gap_open().min(config.mismatch_score))
                <= i64::from(NEGATIVE_I16)
        {
            return None;
        }
        // SAFETY: the CPU, matrix bounds and the score of every possible path were checked.
        unsafe { narrow_corner(workspace, query, contig, config) }
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        let _ = (workspace, query, contig, config);
        None
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn narrow_corner(
    workspace: &mut EndpointWorkspace,
    query: &[u8],
    contig: &[u8],
    config: AlignmentConfig,
) -> Option<AffinePath> {
    use std::arch::x86_64::*;
    let (rows, columns) = (query.len(), contig.len());
    workspace
        .previous
        .resize(16 * (rows + columns + 1), INITIAL_PREVIOUS);
    workspace.folded.clear();
    workspace
        .folded
        .extend(query.iter().map(|&base| fold_base(base, QUERY_UNKNOWN)));
    workspace.folded.extend(
        contig
            .iter()
            .rev()
            .map(|&base| fold_base(base, CONTIG_UNKNOWN)),
    );
    let (forward, reversed) = workspace.folded.split_at(rows);
    let absent = _mm256_set1_epi16(NEGATIVE_I16);
    let open = _mm256_set1_epi16(config.gap_open() as i16);
    let extend = _mm256_set1_epi16(config.gap_extend_score as i16);
    let reward = _mm256_set1_epi16(config.match_score as i16);
    let mismatch = _mm256_set1_epi16(config.mismatch_score as i16);
    let lanes = _mm256_setr_epi16(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15);
    let mut older = [[NEGATIVE_I16; 18]; 3];
    let mut previous = older;
    previous[0][8] = 0;
    // Lane i has row - column = 2i - 14 - parity. The two guard lanes supply unreachable
    // neighbors. Coordinates beyond the bottom or right edge cannot reach the corner.
    for wave in 1..=rows + columns {
        let parity = wave & 1;
        let first = (wave / 2) as isize - 7;
        let valid = _mm256_cmpgt_epi16(_mm256_set1_epi16(15 + parity as i16), lanes);
        let bytes = |bases: &[u8], start: isize| {
            if start >= 0 && start as usize + 16 <= bases.len() {
                // SAFETY: all sixteen bytes are in the slice.
                unsafe { _mm_loadu_si128(bases.as_ptr().add(start as usize).cast()) }
            } else {
                let edge: [u8; 16] = std::array::from_fn(|lane| {
                    bases
                        .get((start + lane as isize) as usize)
                        .copied()
                        .unwrap_or(0)
                });
                // SAFETY: the local array holds exactly sixteen bytes.
                unsafe { _mm_loadu_si128(edge.as_ptr().cast()) }
            }
        };
        let left = bytes(forward, first - 1);
        let right = bytes(reversed, columns as isize - wave as isize + first);
        let same = _mm256_cvtepi8_epi16(_mm_cmpeq_epi8(left, right));
        let paired = _mm256_blendv_epi8(mismatch, reward, same);
        let load = |plane: &[i16; 18], start: usize| {
            // SAFETY: every start is 0, 1 or 2 in a plane of eighteen scores.
            unsafe { _mm256_loadu_si256(plane.as_ptr().add(start).cast()) }
        };
        // SAFETY: this function enables AVX2. Each state retains the scalar tie order.
        let (diagonal, paired_state) = unsafe {
            choose_avx2_i16::<0>(load(&older[0], 1), load(&older[1], 1), load(&older[2], 1))
        };
        let matches = _mm256_blendv_epi8(
            _mm256_adds_epi16(diagonal, paired),
            absent,
            _mm256_cmpeq_epi16(diagonal, absent),
        );
        let gap =
            |state: usize, start, cost| _mm256_adds_epi16(load(&previous[state], start), cost);
        // SAFETY: this function enables AVX2.
        let (deletions, deletion_state) = unsafe {
            choose_avx2_i16::<2>(
                gap(0, 2 - parity, open),
                gap(1, 2 - parity, extend),
                gap(2, 2 - parity, open),
            )
        };
        // SAFETY: this function enables AVX2.
        let (insertions, insertion_state) = unsafe {
            choose_avx2_i16::<4>(
                gap(0, 1 - parity, open),
                gap(1, 1 - parity, open),
                gap(2, 1 - parity, extend),
            )
        };
        for (plane, values) in older.iter_mut().zip([matches, deletions, insertions]) {
            let scores = _mm256_blendv_epi8(absent, values, valid);
            // SAFETY: lanes 1 through 16 lie between the two guard scores.
            unsafe { _mm256_storeu_si256(plane.as_mut_ptr().add(1).cast(), scores) };
        }
        std::mem::swap(&mut older, &mut previous);
        let trace = _mm256_or_si256(
            paired_state,
            _mm256_or_si256(deletion_state, insertion_state),
        );
        let packed = _mm_packus_epi16(
            _mm256_castsi256_si128(trace),
            _mm256_extracti128_si256::<1>(trace),
        );
        // SAFETY: every wave owns sixteen bytes in the pre-sized trace.
        unsafe {
            _mm_storeu_si128(
                workspace.previous.as_mut_ptr().add(16 * wave).cast(),
                packed,
            )
        };
    }
    let lane = (rows + 15 - columns) / 2 + 1;
    let (score, state) = maximum(previous.map(|plane| i32::from(plane[lane])));
    // Twice the unscaled penalty. Leaving the band costs two opens and at least
    // 32 - |target diagonal| extensions. Equality could hide a preferred traceback.
    let reward = i64::from(config.match_score);
    let penalty = reward * (rows + columns) as i64 - 2 * i64::from(score);
    let outside = -4 * i64::from(config.gap_open_score)
        + (32 - rows.abs_diff(columns)) as i64 * (reward - 2 * i64::from(config.gap_extend_score));
    if penalty >= outside {
        return None;
    }
    let best = EndCell {
        row: rows,
        column: columns,
        score,
        state,
    };
    trace_endpoint_wave::<true>(workspace, query, contig, best).ok()
}

/// Scalar row-major implementation of `affine_path`, used as fallback and test oracle.
fn affine_path_scalar(
    workspace: &mut EndpointWorkspace,
    query: &[u8],
    contig: &[u8],
    config: AlignmentConfig,
    end: PathEnd,
) -> Result<AffinePath, AlignmentError> {
    if end == PathEnd::Free && (query.is_empty() || contig.is_empty()) {
        return Ok(AffinePath {
            runs: Vec::new(),
            score: 0,
            query_bases: 0,
            contig_bases: 0,
        });
    }
    let (rows, columns) = (query.len() + 1, contig.len() + 1);
    let matrix_cells = rows
        .checked_mul(columns)
        .ok_or(AlignmentError::LengthOverflow)?;
    if matrix_cells > config.max_cells {
        return Err(AlignmentError::MatrixTooLarge {
            cells: matrix_cells,
            max_cells: config.max_cells,
        });
    }
    workspace.previous.clear();
    workspace.previous.resize(matrix_cells, INITIAL_PREVIOUS);
    for row in &mut workspace.rows {
        row.resize(columns, [NEGATIVE; 3]);
    }
    workspace.rows[0][0] = [0, NEGATIVE, NEGATIVE];
    for column in 1..columns {
        workspace.rows[0][column] = [NEGATIVE; 3];
        workspace.rows[0][column][DELETION as usize] = gap_score(config, column);
        let state = if column == 1 { MATCH } else { DELETION };
        workspace.previous[column] = (INITIAL_PREVIOUS & !(3 << 2)) | (state << 2);
    }
    let mut best = EndCell {
        score: NEGATIVE,
        row: 0,
        column: 0,
        state: START,
    };
    best.consider(0, columns - 1, workspace.rows[0][columns - 1]);
    for row in 1..rows {
        fill_endpoint_row(workspace, query, contig, config, row);
        let current = &workspace.rows[1][..columns];
        if row + 1 == rows {
            for (column, &scores) in current.iter().enumerate() {
                best.consider(row, column, scores);
            }
        } else {
            best.consider(row, columns - 1, current[columns - 1]);
        }
        workspace.rows.swap(0, 1);
    }
    if end == PathEnd::Corner {
        let (score, state) = maximum(workspace.rows[0][columns - 1]);
        best = EndCell {
            score,
            row: rows - 1,
            column: columns - 1,
            state,
        };
    }
    if best.state > INSERTION {
        return Err(AlignmentError::NoAlignment);
    }
    trace_endpoint(workspace, query, contig, best)
}

/// Checks in O(1) that no `i32` addition inside the `rows x columns` matrix can saturate,
/// so plain 32-bit vector additions match scalar `saturating_add` bit-for-bit.
#[cfg(target_arch = "x86_64")]
fn can_avoid_overflow(rows: usize, columns: usize, config: AlignmentConfig) -> bool {
    if config.validate().is_err() {
        return false;
    }
    let Some(steps) = i64::try_from(rows)
        .ok()
        .zip(i64::try_from(columns).ok())
        .and_then(|(r, c)| r.checked_add(c))
    else {
        return false;
    };
    let gap_open = config.gap_open();
    if i64::from(config.gap_open_score) + i64::from(config.gap_extend_score) != i64::from(gap_open)
    {
        return false;
    }
    let max_step = i64::from(config.match_score).max(0);
    let min_term = i64::from(config.mismatch_score)
        .min(i64::from(gap_open))
        .min(i64::from(config.gap_extend_score));
    let Some(max_pos) = steps.checked_add(2).and_then(|s| s.checked_mul(max_step)) else {
        return false;
    };
    let Some(min_neg) = steps
        .checked_add(2)
        .and_then(|s| s.checked_mul(min_term))
        .and_then(|v| v.checked_add(i64::from(config.gap_open_score)))
        .and_then(|v| v.checked_add(i64::from(NEGATIVE)))
    else {
        return false;
    };
    max_pos < i64::from(i32::MAX) && min_neg > i64::from(i32::MIN)
}

/// Checks in O(1) that every reachable score and intermediate candidate inside the `rows x columns`
/// matrix stays strictly within `(i16::MIN, i16::MAX]` so 16-lane saturating `i16` arithmetic
/// matches the scalar `i32` recurrence bit-for-bit and never confuses a reachable state with
/// `NEGATIVE_I16 = i16::MIN`.
#[cfg(target_arch = "x86_64")]
fn can_use_i16(rows: usize, columns: usize, config: AlignmentConfig) -> bool {
    if config.validate().is_err() || rows == 0 || columns == 0 {
        return false;
    }
    let gap_open = config.gap_open();
    if i64::from(config.gap_open_score) + i64::from(config.gap_extend_score) != i64::from(gap_open)
    {
        return false;
    }
    if [
        config.match_score,
        config.mismatch_score,
        gap_open,
        config.gap_extend_score,
    ]
    .iter()
    .any(|&term| i16::try_from(term).is_err())
    {
        return false;
    }
    let (Ok(min_dim), Ok(r_i64), Ok(c_i64)) = (
        i64::try_from(rows.min(columns)),
        i64::try_from(rows),
        i64::try_from(columns),
    ) else {
        return false;
    };
    let Some(sum_dim) = r_i64.checked_add(c_i64) else {
        return false;
    };
    let Some(max_reach) = (min_dim - 1).checked_mul(i64::from(config.match_score)) else {
        return false;
    };
    // Every reachable state at (r, c) dominates the path of r insertions + c deletions (+ at most
    // one substitution for M), so no reachable state can fall below `min_reach`.
    let Some(min_reach) = 2i64
        .checked_mul(i64::from(config.gap_open_score))
        .and_then(|v| {
            (sum_dim - 2)
                .checked_mul(i64::from(config.gap_extend_score))
                .and_then(|e| v.checked_add(e))
        })
        .and_then(|v| v.checked_add(i64::from(config.mismatch_score)))
    else {
        return false;
    };
    let min_step = i64::from(config.mismatch_score)
        .min(i64::from(gap_open))
        .min(i64::from(config.gap_extend_score));
    let Some(min_cand) = min_reach.checked_add(min_step) else {
        return false;
    };
    max_reach <= i64::from(i16::MAX) && min_cand > i64::from(NEGATIVE_I16)
}

/// 16-lane `i16` maximum with exact scalar tie-breaking (`0 < 1 < 2`), returning `(score, state << SHIFT)`.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
unsafe fn choose_avx2_i16<const SHIFT: i32>(
    m: std::arch::x86_64::__m256i,
    d: std::arch::x86_64::__m256i,
    i: std::arch::x86_64::__m256i,
) -> (std::arch::x86_64::__m256i, std::arch::x86_64::__m256i) {
    use std::arch::x86_64::*;
    let d_better = _mm256_cmpgt_epi16(d, m);
    let md = _mm256_max_epi16(m, d);
    let i_better = _mm256_cmpgt_epi16(i, md);
    let score = _mm256_max_epi16(md, i);
    let state = _mm256_blendv_epi8(
        _mm256_and_si256(d_better, _mm256_set1_epi16(1 << SHIFT)),
        _mm256_set1_epi16(2 << SHIFT),
        i_better,
    );
    (score, state)
}

/// 8-lane `i16` maximum with exact scalar tie-breaking (`0 < 1 < 2`), for medium corner waves.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
unsafe fn choose_sse_i16<const SHIFT: i32>(
    m: std::arch::x86_64::__m128i,
    d: std::arch::x86_64::__m128i,
    i: std::arch::x86_64::__m128i,
) -> (std::arch::x86_64::__m128i, std::arch::x86_64::__m128i) {
    use std::arch::x86_64::*;
    let d_better = _mm_cmpgt_epi16(d, m);
    let md = _mm_max_epi16(m, d);
    let i_better = _mm_cmpgt_epi16(i, md);
    let score = _mm_max_epi16(md, i);
    let state = _mm_blendv_epi8(
        _mm_and_si128(d_better, _mm_set1_epi16(1 << SHIFT)),
        _mm_set1_epi16(2 << SHIFT),
        i_better,
    );
    (score, state)
}

/// Scalar `i16` maximum with exact tie-breaking (`0 < 1 < 2`).
#[cfg(target_arch = "x86_64")]
#[inline(always)]
fn maximum_i16(values: [i16; 3]) -> (i16, u8) {
    let mut best = (values[0], MATCH);
    if values[1] > best.0 {
        best = (values[1], DELETION);
    }
    if values[2] > best.0 {
        best = (values[2], INSERTION);
    }
    best
}

/// Runtime-dispatched x86_64 AVX2 16-lane `i16` anti-diagonal implementation of `affine_path`.
/// Reuses `workspace.waves` as `i16` slices (half the footprint, zero extra allocation) and
/// preserves exact scalar tie-breaking whenever `can_use_i16` holds.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn affine_path_avx2_i16(
    workspace: &mut EndpointWorkspace,
    query: &[u8],
    contig: &[u8],
    config: AlignmentConfig,
    end: PathEnd,
) -> Result<AffinePath, AlignmentError> {
    use std::arch::x86_64::*;

    let (rows, columns) = (query.len() + 1, contig.len() + 1);
    let matrix_cells = rows * columns;
    let min_dim = rows.min(columns);
    let stride = min_dim.next_multiple_of(16);
    let wave_len_i16 = 3 * stride;
    let wave_len_i32 = wave_len_i16 / 2;
    debug_assert!(wave_len_i32 <= 3 * wave_stride(min_dim));

    workspace.previous.clear();
    workspace.previous.resize(matrix_cells, INITIAL_PREVIOUS);
    let neg_pair: i32 = bytemuck::cast([NEGATIVE_I16, NEGATIVE_I16]);
    for wave in &mut workspace.waves {
        wave.resize(wave_len_i32, neg_pair);
    }

    let folded_len = query.len() + contig.len();
    workspace.folded.clear();
    if folded_len > workspace.folded.capacity() {
        workspace
            .folded
            .reserve_exact(folded_len - workspace.folded.len());
    }
    workspace
        .folded
        .extend(query.iter().map(|&b| fold_base(b, QUERY_UNKNOWN)));
    workspace
        .folded
        .extend(contig.iter().rev().map(|&b| fold_base(b, CONTIG_UNKNOWN)));
    let (fq, fc_rev) = workspace.folded.split_at(query.len());

    let match_i16 = config.match_score as i16;
    let mismatch_i16 = config.mismatch_score as i16;
    let gap_open_i16 = config.gap_open() as i16;
    let gap_extend_i16 = config.gap_extend_score as i16;
    let v_match = _mm256_set1_epi16(match_i16);
    let v_mismatch = _mm256_set1_epi16(mismatch_i16);
    let v_gap_open = _mm256_set1_epi16(gap_open_i16);
    let v_gap_extend = _mm256_set1_epi16(gap_extend_i16);
    let v128_match = _mm_set1_epi16(match_i16);
    let v128_mismatch = _mm_set1_epi16(mismatch_i16);
    let v128_gap_open = _mm_set1_epi16(gap_open_i16);
    let v128_gap_extend = _mm_set1_epi16(gap_extend_i16);

    let [w0, w1, w2] = &mut workspace.waves;
    let (mut older, mut prev, mut cur): (&mut [i16], &mut [i16], &mut [i16]) = (
        bytemuck::cast_slice_mut(&mut w0[..wave_len_i32]),
        bytemuck::cast_slice_mut(&mut w1[..wave_len_i32]),
        bytemuck::cast_slice_mut(&mut w2[..wave_len_i32]),
    );
    let (mut older_r_min, mut prev_r_min) = (0usize, 0usize);
    let mut wave_off = 0usize;

    let mut best = EndCell {
        score: NEGATIVE,
        row: 0,
        column: 0,
        state: START,
    };

    let to_i32 = |v: i16| {
        if v == NEGATIVE_I16 {
            NEGATIVE
        } else {
            i32::from(v)
        }
    };

    let last_wave = rows + columns - 2;
    for w in 0..=last_wave {
        let r_min = w.saturating_sub(columns - 1);
        let r_max = w.min(rows - 1);
        let width = r_max - r_min + 1;
        let tb_wave = &mut workspace.previous[wave_off..wave_off + width];

        // Boundary cell `(0, w)` when `w < columns`.
        if w < columns {
            if w == 0 {
                cur[0] = 0;
                cur[stride] = NEGATIVE_I16;
                cur[2 * stride] = NEGATIVE_I16;
                tb_wave[0] = INITIAL_PREVIOUS;
            } else {
                cur[0] = NEGATIVE_I16;
                cur[stride] = gap_score(config, w) as i16;
                cur[2 * stride] = NEGATIVE_I16;
                let state = if w == 1 { MATCH } else { DELETION };
                tb_wave[0] = (INITIAL_PREVIOUS & !(3 << 2)) | (state << 2);
            }
        }
        // Boundary cell `(w, 0)` when `1 <= w < rows`.
        if w >= 1 && w < rows {
            let idx = w - r_min;
            cur[idx] = NEGATIVE_I16;
            cur[stride + idx] = NEGATIVE_I16;
            cur[2 * stride + idx] = gap_score(config, w) as i16;
            let state = if w == 1 { MATCH } else { INSERTION };
            tb_wave[idx] = (INITIAL_PREVIOUS & !(3 << 4)) | (state << 4);
        }

        // Interior cells `r in max(r_min, 1) ..= min(r_max, w - 1)`.
        let int_start = r_min.max(1);
        let int_end = r_max.min(w.saturating_sub(1));
        if int_start <= int_end {
            let int_len = int_end + 1 - int_start;
            let older_ptr = older.as_ptr();
            let prev_ptr = prev.as_ptr();
            let cur_ptr = cur.as_mut_ptr();
            let tb_ptr = tb_wave.as_mut_ptr();
            let fq_ptr = fq.as_ptr();
            let fc_rev_ptr = fc_rev.as_ptr();
            let fc_base = (columns - 1).wrapping_sub(w);

            if int_len >= 16 {
                let fill_block16 = |r: usize| {
                    let cur_off = r - r_min;
                    let diag_off = (r - 1) - older_r_min;
                    let above_off = (r - 1) - prev_r_min;
                    let left_off = r - prev_r_min;
                    let fc_rev_off = fc_base.wrapping_add(r);
                    debug_assert!(cur_off + 16 <= width && cur_off + 16 <= stride);
                    debug_assert!(diag_off + 16 <= stride);
                    debug_assert!(above_off + 16 <= stride && left_off + 16 <= stride);
                    debug_assert!(r >= 1 && r + 15 <= fq.len());
                    debug_assert!(fc_rev_off + 16 <= fc_rev.len());

                    // SAFETY: all 16-lane offsets are strictly within the wave planes, traceback
                    // slice, and folded sequence slices.
                    unsafe {
                        let q_bytes = _mm_loadu_si128(fq_ptr.add(r - 1).cast());
                        let c_bytes = _mm_loadu_si128(fc_rev_ptr.add(fc_rev_off).cast());
                        let eq = _mm256_cvtepi8_epi16(_mm_cmpeq_epi8(q_bytes, c_bytes));
                        let sub = _mm256_blendv_epi8(v_mismatch, v_match, eq);

                        let diag_m = _mm256_loadu_si256(older_ptr.add(diag_off).cast());
                        let diag_d = _mm256_loadu_si256(older_ptr.add(stride + diag_off).cast());
                        let diag_i =
                            _mm256_loadu_si256(older_ptr.add(2 * stride + diag_off).cast());
                        let (diag_score, prev_m) = choose_avx2_i16::<0>(diag_m, diag_d, diag_i);
                        let cur_m = _mm256_adds_epi16(diag_score, sub);

                        let left_m = _mm256_loadu_si256(prev_ptr.add(left_off).cast());
                        let left_d = _mm256_loadu_si256(prev_ptr.add(stride + left_off).cast());
                        let left_i = _mm256_loadu_si256(prev_ptr.add(2 * stride + left_off).cast());
                        let (cur_d, prev_d) = choose_avx2_i16::<2>(
                            _mm256_adds_epi16(left_m, v_gap_open),
                            _mm256_adds_epi16(left_d, v_gap_extend),
                            _mm256_adds_epi16(left_i, v_gap_open),
                        );

                        let above_m = _mm256_loadu_si256(prev_ptr.add(above_off).cast());
                        let above_d = _mm256_loadu_si256(prev_ptr.add(stride + above_off).cast());
                        let above_i =
                            _mm256_loadu_si256(prev_ptr.add(2 * stride + above_off).cast());
                        let (cur_i, prev_i) = choose_avx2_i16::<4>(
                            _mm256_adds_epi16(above_m, v_gap_open),
                            _mm256_adds_epi16(above_d, v_gap_open),
                            _mm256_adds_epi16(above_i, v_gap_extend),
                        );

                        _mm256_storeu_si256(cur_ptr.add(cur_off).cast(), cur_m);
                        _mm256_storeu_si256(cur_ptr.add(stride + cur_off).cast(), cur_d);
                        _mm256_storeu_si256(cur_ptr.add(2 * stride + cur_off).cast(), cur_i);

                        let packed16 = _mm256_or_si256(prev_m, _mm256_or_si256(prev_d, prev_i));
                        let lo128 = _mm256_castsi256_si128(packed16);
                        let hi128 = _mm256_extracti128_si256::<1>(packed16);
                        let p8 = _mm_packus_epi16(lo128, hi128);
                        _mm_storeu_si128(tb_ptr.add(cur_off).cast(), p8);
                    }
                };

                let last_block = int_end + 1 - 16;
                let mut r = int_start;
                while r <= last_block {
                    fill_block16(r);
                    r += 16;
                }
                if r <= int_end {
                    fill_block16(last_block);
                }
            } else if int_len >= 8 {
                let fill_block8 = |r: usize| {
                    let cur_off = r - r_min;
                    let diag_off = (r - 1) - older_r_min;
                    let above_off = (r - 1) - prev_r_min;
                    let left_off = r - prev_r_min;
                    let fc_rev_off = fc_base.wrapping_add(r);
                    debug_assert!(cur_off + 8 <= width && cur_off + 8 <= stride);
                    debug_assert!(diag_off + 8 <= stride);
                    debug_assert!(above_off + 8 <= stride && left_off + 8 <= stride);
                    debug_assert!(r >= 1 && r + 7 <= fq.len());
                    debug_assert!(fc_rev_off + 8 <= fc_rev.len());

                    // SAFETY: all 8-lane offsets are strictly within the wave planes, traceback
                    // slice, and folded sequence slices.
                    unsafe {
                        let q_bytes = _mm_loadl_epi64(fq_ptr.add(r - 1).cast());
                        let c_bytes = _mm_loadl_epi64(fc_rev_ptr.add(fc_rev_off).cast());
                        let eq = _mm_cvtepi8_epi16(_mm_cmpeq_epi8(q_bytes, c_bytes));
                        let sub = _mm_blendv_epi8(v128_mismatch, v128_match, eq);

                        let diag_m = _mm_loadu_si128(older_ptr.add(diag_off).cast());
                        let diag_d = _mm_loadu_si128(older_ptr.add(stride + diag_off).cast());
                        let diag_i = _mm_loadu_si128(older_ptr.add(2 * stride + diag_off).cast());
                        let (diag_score, prev_m) = choose_sse_i16::<0>(diag_m, diag_d, diag_i);
                        let cur_m = _mm_adds_epi16(diag_score, sub);

                        let left_m = _mm_loadu_si128(prev_ptr.add(left_off).cast());
                        let left_d = _mm_loadu_si128(prev_ptr.add(stride + left_off).cast());
                        let left_i = _mm_loadu_si128(prev_ptr.add(2 * stride + left_off).cast());
                        let (cur_d, prev_d) = choose_sse_i16::<2>(
                            _mm_adds_epi16(left_m, v128_gap_open),
                            _mm_adds_epi16(left_d, v128_gap_extend),
                            _mm_adds_epi16(left_i, v128_gap_open),
                        );

                        let above_m = _mm_loadu_si128(prev_ptr.add(above_off).cast());
                        let above_d = _mm_loadu_si128(prev_ptr.add(stride + above_off).cast());
                        let above_i = _mm_loadu_si128(prev_ptr.add(2 * stride + above_off).cast());
                        let (cur_i, prev_i) = choose_sse_i16::<4>(
                            _mm_adds_epi16(above_m, v128_gap_open),
                            _mm_adds_epi16(above_d, v128_gap_open),
                            _mm_adds_epi16(above_i, v128_gap_extend),
                        );

                        _mm_storeu_si128(cur_ptr.add(cur_off).cast(), cur_m);
                        _mm_storeu_si128(cur_ptr.add(stride + cur_off).cast(), cur_d);
                        _mm_storeu_si128(cur_ptr.add(2 * stride + cur_off).cast(), cur_i);

                        let packed16 = _mm_or_si128(prev_m, _mm_or_si128(prev_d, prev_i));
                        let p8 = _mm_packus_epi16(packed16, packed16);
                        _mm_storel_epi64(tb_ptr.add(cur_off).cast(), p8);
                    }
                };

                fill_block8(int_start);
                if int_len > 8 {
                    fill_block8(int_end + 1 - 8);
                }
            } else {
                for r in int_start..=int_end {
                    let cur_off = r - r_min;
                    let diag_off = (r - 1) - older_r_min;
                    let above_off = (r - 1) - prev_r_min;
                    let left_off = r - prev_r_min;
                    let fc_rev_off = (columns - 1) + r - w;

                    let (d_score, prev_m) = maximum_i16([
                        older[diag_off],
                        older[stride + diag_off],
                        older[2 * stride + diag_off],
                    ]);
                    let sub = if fq[r - 1] == fc_rev[fc_rev_off] {
                        match_i16
                    } else {
                        mismatch_i16
                    };
                    cur[cur_off] = d_score.saturating_add(sub);

                    let (del_score, prev_d) = maximum_i16([
                        prev[left_off].saturating_add(gap_open_i16),
                        prev[stride + left_off].saturating_add(gap_extend_i16),
                        prev[2 * stride + left_off].saturating_add(gap_open_i16),
                    ]);
                    cur[stride + cur_off] = del_score;

                    let (ins_score, prev_i) = maximum_i16([
                        prev[above_off].saturating_add(gap_open_i16),
                        prev[stride + above_off].saturating_add(gap_open_i16),
                        prev[2 * stride + above_off].saturating_add(gap_extend_i16),
                    ]);
                    cur[2 * stride + cur_off] = ins_score;

                    tb_wave[cur_off] = prev_m | (prev_d << 2) | (prev_i << 4);
                }
            }
        }

        if end == PathEnd::Free {
            if w >= columns - 1 {
                best.consider(
                    r_min,
                    columns - 1,
                    [to_i32(cur[0]), to_i32(cur[stride]), to_i32(cur[2 * stride])],
                );
            }
            if w >= rows - 1 {
                let idx = width - 1;
                best.consider(
                    rows - 1,
                    w - (rows - 1),
                    [
                        to_i32(cur[idx]),
                        to_i32(cur[stride + idx]),
                        to_i32(cur[2 * stride + idx]),
                    ],
                );
            }
        } else if w == last_wave {
            let (score, state) =
                maximum([to_i32(cur[0]), to_i32(cur[stride]), to_i32(cur[2 * stride])]);
            best = EndCell {
                score,
                row: rows - 1,
                column: columns - 1,
                state,
            };
        }

        (older, prev, cur) = (prev, cur, older);
        older_r_min = prev_r_min;
        prev_r_min = r_min;
        wave_off += width;
    }

    if best.state > INSERTION {
        return Err(AlignmentError::NoAlignment);
    }
    trace_endpoint_wave::<false>(workspace, query, contig, best)
}

#[cfg(target_arch = "x86_64")]
#[inline(always)]
fn fold_base(byte: u8, unknown: u8) -> u8 {
    match byte & !0x20 {
        b'A' => 1,
        b'C' => 2,
        b'G' => 3,
        b'T' => 4,
        _ => unknown,
    }
}

/// Start offset of anti-diagonal wave `w = row + column` in the packed `rows * columns` array.
#[cfg(target_arch = "x86_64")]
#[inline(always)]
fn wave_offset(w: usize, rows: usize, columns: usize) -> usize {
    let a = rows.min(columns);
    let b = rows.max(columns);
    if w < a {
        w * (w + 1) / 2
    } else if w < b {
        a * w - a * (a - 1) / 2
    } else {
        let rem = rows + columns - 1 - w;
        rows * columns - rem * (rem + 1) / 2
    }
}

/// 8-lane `i32` maximum with exact scalar tie-breaking (`0 < 1 < 2`), returning `(score, state << SHIFT)`.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
unsafe fn choose_avx2<const SHIFT: i32>(
    m: std::arch::x86_64::__m256i,
    d: std::arch::x86_64::__m256i,
    i: std::arch::x86_64::__m256i,
) -> (std::arch::x86_64::__m256i, std::arch::x86_64::__m256i) {
    use std::arch::x86_64::*;
    let d_better = _mm256_cmpgt_epi32(d, m);
    let md = _mm256_max_epi32(m, d);
    let i_better = _mm256_cmpgt_epi32(i, md);
    let score = _mm256_max_epi32(md, i);
    let state = _mm256_blendv_epi8(
        _mm256_and_si256(d_better, _mm256_set1_epi32(1 << SHIFT)),
        _mm256_set1_epi32(2 << SHIFT),
        i_better,
    );
    (score, state)
}

/// Runtime-dispatched x86_64 AVX2 8-lane `i32` anti-diagonal implementation of `affine_path`.
/// Stores traceback bytes contiguously by anti-diagonal wave (`rows * columns` total) so each
/// 8-lane block writes a single sequential 8-byte word. Preserves exact scalar tie-breaking.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn affine_path_avx2(
    workspace: &mut EndpointWorkspace,
    query: &[u8],
    contig: &[u8],
    config: AlignmentConfig,
    end: PathEnd,
) -> Result<AffinePath, AlignmentError> {
    use std::arch::x86_64::*;

    let (rows, columns) = (query.len() + 1, contig.len() + 1);
    let matrix_cells = rows * columns;
    let min_dim = rows.min(columns);
    let stride = wave_stride(min_dim);
    let wave_len = 3 * stride;

    workspace.previous.clear();
    workspace.previous.resize(matrix_cells, INITIAL_PREVIOUS);
    for wave in &mut workspace.waves {
        wave.resize(wave_len, NEGATIVE);
    }

    let folded_len = query.len() + contig.len();
    workspace.folded.clear();
    if folded_len > workspace.folded.capacity() {
        workspace
            .folded
            .reserve_exact(folded_len - workspace.folded.len());
    }
    workspace
        .folded
        .extend(query.iter().map(|&b| fold_base(b, QUERY_UNKNOWN)));
    workspace
        .folded
        .extend(contig.iter().rev().map(|&b| fold_base(b, CONTIG_UNKNOWN)));
    let (fq, fc_rev) = workspace.folded.split_at(query.len());

    let gap_open = config.gap_open();
    let gap_extend = config.gap_extend_score;
    let v_match = _mm256_set1_epi32(config.match_score);
    let v_mismatch = _mm256_set1_epi32(config.mismatch_score);
    let v_gap_open = _mm256_set1_epi32(gap_open);
    let v_gap_extend = _mm256_set1_epi32(gap_extend);

    let [w0, w1, w2] = &mut workspace.waves;
    let (mut older, mut prev, mut cur) = (
        &mut w0[..wave_len],
        &mut w1[..wave_len],
        &mut w2[..wave_len],
    );
    let (mut older_r_min, mut prev_r_min) = (0usize, 0usize);
    let mut wave_off = 0usize;

    let mut best = EndCell {
        score: NEGATIVE,
        row: 0,
        column: 0,
        state: START,
    };

    let last_wave = rows + columns - 2;
    for w in 0..=last_wave {
        let r_min = w.saturating_sub(columns - 1);
        let r_max = w.min(rows - 1);
        let width = r_max - r_min + 1;
        let tb_wave = &mut workspace.previous[wave_off..wave_off + width];

        // Boundary cell `(0, w)` when `w < columns`.
        if w < columns {
            if w == 0 {
                cur[0] = 0;
                cur[stride] = NEGATIVE;
                cur[2 * stride] = NEGATIVE;
                tb_wave[0] = INITIAL_PREVIOUS;
            } else {
                cur[0] = NEGATIVE;
                cur[stride] = gap_score(config, w);
                cur[2 * stride] = NEGATIVE;
                let state = if w == 1 { MATCH } else { DELETION };
                tb_wave[0] = (INITIAL_PREVIOUS & !(3 << 2)) | (state << 2);
            }
        }
        // Boundary cell `(w, 0)` when `1 <= w < rows`.
        if w >= 1 && w < rows {
            let idx = w - r_min;
            cur[idx] = NEGATIVE;
            cur[stride + idx] = NEGATIVE;
            cur[2 * stride + idx] = gap_score(config, w);
            let state = if w == 1 { MATCH } else { INSERTION };
            tb_wave[idx] = (INITIAL_PREVIOUS & !(3 << 4)) | (state << 4);
        }

        // Interior cells `r in max(r_min, 1) ..= min(r_max, w - 1)`.
        let int_start = r_min.max(1);
        let int_end = r_max.min(w.saturating_sub(1));
        if int_start <= int_end {
            let int_len = int_end + 1 - int_start;
            if int_len >= 8 {
                let older_ptr = older.as_ptr();
                let prev_ptr = prev.as_ptr();
                let cur_ptr = cur.as_mut_ptr();
                let tb_ptr = tb_wave.as_mut_ptr();
                let fq_ptr = fq.as_ptr();
                let fc_rev_ptr = fc_rev.as_ptr();
                let fc_base = (columns - 1).wrapping_sub(w);

                let fill_block = |r: usize| {
                    let cur_off = r - r_min;
                    let diag_off = (r - 1) - older_r_min;
                    let above_off = (r - 1) - prev_r_min;
                    let left_off = r - prev_r_min;
                    let fc_rev_off = fc_base.wrapping_add(r);
                    debug_assert!(cur_off + 8 <= width && cur_off + 8 <= stride);
                    debug_assert!(diag_off + 8 <= stride);
                    debug_assert!(above_off + 8 <= stride && left_off + 8 <= stride);
                    debug_assert!(r >= 1 && r + 7 <= fq.len());
                    debug_assert!(fc_rev_off + 8 <= fc_rev.len());

                    // SAFETY: all 8-lane offsets are strictly within the current, previous,
                    // older wave planes, traceback wave slice, and folded sequence slices.
                    unsafe {
                        let q_bytes = _mm_loadl_epi64(fq_ptr.add(r - 1).cast());
                        let c_bytes = _mm_loadl_epi64(fc_rev_ptr.add(fc_rev_off).cast());
                        let eq = _mm256_cvtepi8_epi32(_mm_cmpeq_epi8(q_bytes, c_bytes));
                        let sub = _mm256_blendv_epi8(v_mismatch, v_match, eq);

                        let diag_m = _mm256_loadu_si256(older_ptr.add(diag_off).cast());
                        let diag_d = _mm256_loadu_si256(older_ptr.add(stride + diag_off).cast());
                        let diag_i =
                            _mm256_loadu_si256(older_ptr.add(2 * stride + diag_off).cast());
                        let (diag_score, prev_m) = choose_avx2::<0>(diag_m, diag_d, diag_i);
                        let cur_m = _mm256_add_epi32(diag_score, sub);

                        let left_m = _mm256_loadu_si256(prev_ptr.add(left_off).cast());
                        let left_d = _mm256_loadu_si256(prev_ptr.add(stride + left_off).cast());
                        let left_i = _mm256_loadu_si256(prev_ptr.add(2 * stride + left_off).cast());
                        let (cur_d, prev_d) = choose_avx2::<2>(
                            _mm256_add_epi32(left_m, v_gap_open),
                            _mm256_add_epi32(left_d, v_gap_extend),
                            _mm256_add_epi32(left_i, v_gap_open),
                        );

                        let above_m = _mm256_loadu_si256(prev_ptr.add(above_off).cast());
                        let above_d = _mm256_loadu_si256(prev_ptr.add(stride + above_off).cast());
                        let above_i =
                            _mm256_loadu_si256(prev_ptr.add(2 * stride + above_off).cast());
                        let (cur_i, prev_i) = choose_avx2::<4>(
                            _mm256_add_epi32(above_m, v_gap_open),
                            _mm256_add_epi32(above_d, v_gap_open),
                            _mm256_add_epi32(above_i, v_gap_extend),
                        );

                        _mm256_storeu_si256(cur_ptr.add(cur_off).cast(), cur_m);
                        _mm256_storeu_si256(cur_ptr.add(stride + cur_off).cast(), cur_d);
                        _mm256_storeu_si256(cur_ptr.add(2 * stride + cur_off).cast(), cur_i);

                        let packed32 = _mm256_or_si256(prev_m, _mm256_or_si256(prev_d, prev_i));
                        let lo128 = _mm256_castsi256_si128(packed32);
                        let hi128 = _mm256_extracti128_si256::<1>(packed32);
                        let p16 = _mm_packus_epi32(lo128, hi128);
                        let p8 = _mm_packus_epi16(p16, p16);
                        _mm_storel_epi64(tb_ptr.add(cur_off).cast(), p8);
                    }
                };

                let last_block = int_end + 1 - 8;
                let mut r = int_start;
                while r <= last_block {
                    fill_block(r);
                    r += 8;
                }
                if r <= int_end {
                    fill_block(last_block);
                }
            } else {
                for r in int_start..=int_end {
                    let cur_off = r - r_min;
                    let diag_off = (r - 1) - older_r_min;
                    let above_off = (r - 1) - prev_r_min;
                    let left_off = r - prev_r_min;
                    let fc_rev_off = (columns - 1) + r - w;

                    let (d_score, prev_m) = maximum([
                        older[diag_off],
                        older[stride + diag_off],
                        older[2 * stride + diag_off],
                    ]);
                    let sub = if fq[r - 1] == fc_rev[fc_rev_off] {
                        config.match_score
                    } else {
                        config.mismatch_score
                    };
                    cur[cur_off] = d_score + sub;

                    let (del_score, prev_d) = maximum([
                        prev[left_off] + gap_open,
                        prev[stride + left_off] + gap_extend,
                        prev[2 * stride + left_off] + gap_open,
                    ]);
                    cur[stride + cur_off] = del_score;

                    let (ins_score, prev_i) = maximum([
                        prev[above_off] + gap_open,
                        prev[stride + above_off] + gap_open,
                        prev[2 * stride + above_off] + gap_extend,
                    ]);
                    cur[2 * stride + cur_off] = ins_score;

                    tb_wave[cur_off] = prev_m | (prev_d << 2) | (prev_i << 4);
                }
            }
        }

        if end == PathEnd::Free {
            if w >= columns - 1 {
                best.consider(r_min, columns - 1, [cur[0], cur[stride], cur[2 * stride]]);
            }
            if w >= rows - 1 {
                let idx = width - 1;
                best.consider(
                    rows - 1,
                    w - (rows - 1),
                    [cur[idx], cur[stride + idx], cur[2 * stride + idx]],
                );
            }
        } else if w == last_wave {
            let (score, state) = maximum([cur[0], cur[stride], cur[2 * stride]]);
            best = EndCell {
                score,
                row: rows - 1,
                column: columns - 1,
                state,
            };
        }

        (older, prev, cur) = (prev, cur, older);
        older_r_min = prev_r_min;
        prev_r_min = r_min;
        wave_off += width;
    }

    if best.state > INSERTION {
        return Err(AlignmentError::NoAlignment);
    }
    trace_endpoint_wave::<false>(workspace, query, contig, best)
}

/// Traces the runs from `(0, 0)` to `best` through the wave-packed `workspace.previous`.
#[cfg(target_arch = "x86_64")]
fn trace_endpoint_wave<const NARROW: bool>(
    workspace: &mut EndpointWorkspace,
    query: &[u8],
    contig: &[u8],
    best: EndCell,
) -> Result<AffinePath, AlignmentError> {
    let (rows, columns) = (query.len() + 1, contig.len() + 1);
    let (mut row, mut column, mut state) = (best.row, best.column, best.state);
    let operations = &mut workspace.operations;
    operations.clear();
    while row > 0 || column > 0 {
        let w = row + column;
        let r_min = w.saturating_sub(columns - 1);
        let index = if NARROW {
            16 * w + (row + 15 - column) / 2
        } else {
            wave_offset(w, rows, columns) + (row - r_min)
        };
        let packed = workspace.previous[index];
        let previous = (packed >> (2 * state)) & 3;
        match state {
            MATCH if row > 0 && column > 0 => {
                operations.push(
                    if crate::align::bases_match(query[row - 1], contig[column - 1]) {
                        EditOperation::Match
                    } else {
                        EditOperation::Substitution
                    },
                );
                row -= 1;
                column -= 1;
            }
            DELETION if column > 0 => {
                operations.push(EditOperation::Deletion);
                column -= 1;
            }
            INSERTION if row > 0 => {
                operations.push(EditOperation::Insertion);
                row -= 1;
            }
            _ => return Err(AlignmentError::InvalidTraceback),
        }
        state = previous;
    }
    operations.reverse();
    Ok(AffinePath {
        runs: runs_of(operations)?,
        score: best.score,
        query_bases: best.row,
        contig_bases: best.column,
    })
}

/// Fills row `row` of the endpoint matrix into `rows[1]` from `rows[0]`.
fn fill_endpoint_row(
    workspace: &mut EndpointWorkspace,
    query: &[u8],
    contig: &[u8],
    config: AlignmentConfig,
    row: usize,
) {
    let columns = contig.len() + 1;
    let gap_open = config.gap_open();
    let first = row * columns;
    let [previous, current] = &mut workspace.rows;
    let previous = &previous[..columns];
    let current = &mut current[..columns];
    let traceback = &mut workspace.previous[first..first + columns];
    current[0] = [NEGATIVE; 3];
    current[0][INSERTION as usize] = gap_score(config, row);
    let state = if row == 1 { MATCH } else { INSERTION };
    traceback[0] = (INITIAL_PREVIOUS & !(3 << 4)) | (state << 4);
    for column in 1..columns {
        let (score, state) = maximum(previous[column - 1]);
        let left = current[column - 1];
        let cell = &mut current[column];
        cell[MATCH as usize] = score.saturating_add(
            if crate::align::bases_match(query[row - 1], contig[column - 1]) {
                config.match_score
            } else {
                config.mismatch_score
            },
        );
        let mut packed = state;

        let above = previous[column];
        let (score, state) = maximum([
            above[MATCH as usize].saturating_add(gap_open),
            above[DELETION as usize].saturating_add(gap_open),
            above[INSERTION as usize].saturating_add(config.gap_extend_score),
        ]);
        cell[INSERTION as usize] = score;
        packed |= state << 4;

        let (score, state) = maximum([
            left[MATCH as usize].saturating_add(gap_open),
            left[DELETION as usize].saturating_add(config.gap_extend_score),
            left[INSERTION as usize].saturating_add(gap_open),
        ]);
        cell[DELETION as usize] = score;
        traceback[column] = packed | (state << 2);
    }
}

/// The runs from the start to the best endpoint cell.
fn trace_endpoint(
    workspace: &mut EndpointWorkspace,
    query: &[u8],
    contig: &[u8],
    best: EndCell,
) -> Result<AffinePath, AlignmentError> {
    let columns = contig.len() + 1;
    let (mut row, mut column, mut state) = (best.row, best.column, best.state);
    let operations = &mut workspace.operations;
    operations.clear();
    while row > 0 || column > 0 {
        let packed = workspace.previous[row * columns + column];
        let previous = (packed >> (2 * state)) & 3;
        match state {
            MATCH if row > 0 && column > 0 => {
                operations.push(
                    if crate::align::bases_match(query[row - 1], contig[column - 1]) {
                        EditOperation::Match
                    } else {
                        EditOperation::Substitution
                    },
                );
                row -= 1;
                column -= 1;
            }
            DELETION if column > 0 => {
                operations.push(EditOperation::Deletion);
                column -= 1;
            }
            INSERTION if row > 0 => {
                operations.push(EditOperation::Insertion);
                row -= 1;
            }
            _ => return Err(AlignmentError::InvalidTraceback),
        }
        state = previous;
    }
    operations.reverse();
    Ok(AffinePath {
        runs: runs_of(operations)?,
        score: best.score,
        query_bases: best.row,
        contig_bases: best.column,
    })
}

/// The affine score of `runs`. Adjacent chunks of the same gap operation share one gap opening.
fn score_runs(runs: &[EditRun], config: AlignmentConfig) -> i32 {
    let mut score = 0i32;
    let mut previous: Option<EditOperation> = None;
    for run in runs {
        let operation = run.operation();
        let length = i32::try_from(run.length()).unwrap_or(i32::MAX);
        let delta = match operation {
            EditOperation::Match => config.match_score.saturating_mul(length),
            EditOperation::Substitution => config.mismatch_score.saturating_mul(length),
            EditOperation::Insertion | EditOperation::Deletion => {
                let open = if previous == Some(operation) {
                    0
                } else {
                    config.gap_open_score
                };
                open.saturating_add(config.gap_extend_score.saturating_mul(length))
            }
        };
        score = score.saturating_add(delta);
        previous = Some(operation);
    }
    score
}

#[cfg(all(test, target_arch = "x86_64"))]
mod avx2_tests {
    use super::*;
    use crate::test_support::{random_bases, rng};
    use rand::RngExt;

    #[test]
    fn narrow_corner_exact() {
        if !is_x86_feature_detected!("avx2") {
            return;
        }
        let mut random = rng(757);
        let config = AlignmentConfig::default();
        let mut workspace = EndpointWorkspace::default();
        for difference in -15isize..=15 {
            for mut query in [random_bases(&mut random, 157), vec![b'A'; 157]] {
                let mut contig = query.clone();
                if difference > 0 {
                    contig.splice(58..58, random_bases(&mut random, difference as usize));
                } else {
                    query.splice(58..58, random_bases(&mut random, difference.unsigned_abs()));
                }
                query[96] = b'N';
                contig.make_ascii_lowercase();
                let expected =
                    affine_path(&mut workspace, &query, &contig, config, PathEnd::Corner).unwrap();
                let actual = narrow_path(&mut workspace, &query, &contig, config).unwrap();
                assert_eq!((actual.score, actual.runs), (expected.score, expected.runs));
            }
        }
    }

    #[test]
    fn rejects_outside_tie() {
        let config = AlignmentConfig::default();
        let query = random_bases(&mut rng(437), 512);
        let mut contig = query.clone();
        for at in (10..370).step_by(30) {
            contig[at] = b'N';
        }
        contig.remove(390);
        contig.insert(470, b'N');
        let mut workspace = EndpointWorkspace::default();
        let expected =
            affine_path(&mut workspace, &query, &contig, config, PathEnd::Corner).unwrap();
        assert_eq!(1024 - expected.score, 74);
        assert!(narrow_path(&mut workspace, &query, &contig, config).is_none());
        let mut shifted = query.clone();
        shifted.extend_from_slice(&[b'N'; 15]);
        shifted[40] = b'N';
        shifted[260] = b'N';
        let path = affine_path(&mut workspace, &query, &shifted, config, PathEnd::Corner).unwrap();
        assert_eq!(1039 - path.score, 45);
        assert!(narrow_path(&mut workspace, &query, &shifted, config).is_none());
    }

    #[test]
    fn avx2_affine_path_matches_scalar_exhaustive() {
        if !is_x86_feature_detected!("avx2") {
            return;
        }
        let mut random = rng(0xa7c2_e1d0);
        let configs = [
            AlignmentConfig::default(),
            AlignmentConfig {
                match_score: 1,
                mismatch_score: -1,
                gap_open_score: -2,
                gap_extend_score: -1,
                ..AlignmentConfig::default()
            },
            // Heavy tie-inducing config: gap_open = 0, symmetric match/mismatch/extend.
            AlignmentConfig {
                match_score: 2,
                mismatch_score: -2,
                gap_open_score: 0,
                gap_extend_score: -2,
                ..AlignmentConfig::default()
            },
            AlignmentConfig {
                match_score: 3,
                mismatch_score: -4,
                gap_open_score: -6,
                gap_extend_score: -1,
                ..AlignmentConfig::default()
            },
            AlignmentConfig {
                match_score: 2,
                mismatch_score: -1,
                gap_open_score: -1,
                gap_extend_score: 0,
                ..AlignmentConfig::default()
            },
        ];
        let alphabet = b"ACGTacgtNnRy-";
        let mut scalar_ws = EndpointWorkspace::default();
        let mut avx2_ws = EndpointWorkspace::default();

        for case in 0..320usize {
            let config = configs[case % configs.len()];
            let (qlen, clen) = match case % 8 {
                0 => (15, 15),
                1 => (15, 16),
                2 => (16, 15),
                3 => (16, 47),
                4 => (47, 16),
                5 => (random.random_range(15..40), random.random_range(15..90)),
                6 => (random.random_range(50..180), random.random_range(50..180)),
                _ => (random.random_range(15..120), random.random_range(15..120)),
            };
            let query: Vec<u8> = match case % 5 {
                0 => random_bases(&mut random, qlen),
                1 => (0..qlen)
                    .map(|_| alphabet[random.random_range(0..alphabet.len())])
                    .collect(),
                2 => {
                    let unit = [b"A".as_slice(), b"AT", b"ACG"][case % 3];
                    unit.iter().copied().cycle().take(qlen).collect()
                }
                3 => {
                    let mut s = random_bases(&mut random, qlen);
                    for b in &mut s {
                        if random.random_bool(0.3) {
                            *b = b.to_ascii_lowercase();
                        }
                        if random.random_bool(0.1) {
                            *b = b'N';
                        }
                    }
                    s
                }
                _ => random_bases(&mut random, qlen),
            };
            let contig: Vec<u8> = if case % 3 == 0 {
                (0..clen)
                    .map(|_| {
                        if case % 5 == 1 {
                            alphabet[random.random_range(0..alphabet.len())]
                        } else {
                            b"ACGT"[random.random_range(0..4)]
                        }
                    })
                    .collect()
            } else {
                let mut mutated = Vec::with_capacity(clen + 8);
                let rate = [0u32, 30, 120, 350][case % 4];
                for &b in &query {
                    let roll = random.random_range(0..1000u32);
                    if roll < rate {
                        mutated.push(alphabet[random.random_range(0..alphabet.len())]);
                    } else if roll < rate + rate / 4 {
                        // deletion
                    } else if roll < rate + rate / 2 {
                        mutated.push(b);
                        mutated.push(b"ACGTN"[random.random_range(0..5)]);
                    } else {
                        mutated.push(if random.random_bool(0.2) {
                            b.to_ascii_lowercase()
                        } else {
                            b
                        });
                    }
                }
                while mutated.len() < 15 {
                    mutated.push(b'A');
                }
                mutated
            };
            for end in [PathEnd::Corner, PathEnd::Free] {
                let expected =
                    affine_path_scalar(&mut scalar_ws, &query, &contig, config, end).unwrap();
                let actual = affine_path(&mut avx2_ws, &query, &contig, config, end).unwrap();
                assert_eq!(
                    (
                        actual.score,
                        actual.query_bases,
                        actual.contig_bases,
                        &actual.runs
                    ),
                    (
                        expected.score,
                        expected.query_bases,
                        expected.contig_bases,
                        &expected.runs
                    ),
                    "case {case} end {end:?} qlen {} clen {} cfg {config:?}",
                    query.len(),
                    contig.len()
                );
            }
        }

        // Verify overflow-risk config safely falls back to scalar and matches bit-for-bit.
        let extreme = AlignmentConfig {
            match_score: i32::MAX / 16,
            mismatch_score: -10_000_000,
            gap_open_score: -10_000_000,
            gap_extend_score: -5_000_000,
            ..AlignmentConfig::default()
        };
        assert!(!can_avoid_overflow(25, 25, extreme));
        let q = random_bases(&mut random, 24);
        let c = random_bases(&mut random, 24);
        for end in [PathEnd::Corner, PathEnd::Free] {
            let expected = affine_path_scalar(&mut scalar_ws, &q, &c, extreme, end).unwrap();
            let actual = affine_path(&mut avx2_ws, &q, &c, extreme, end).unwrap();
            assert_eq!(
                (
                    actual.score,
                    actual.query_bases,
                    actual.contig_bases,
                    actual.runs
                ),
                (
                    expected.score,
                    expected.query_bases,
                    expected.contig_bases,
                    expected.runs
                )
            );
        }
    }

    #[test]
    fn avx2_i16_affine_path_lengths_1_to_600_and_boundaries() {
        if !is_x86_feature_detected!("avx2") {
            return;
        }
        let mut random = rng(0x1616_a7c2);
        let configs = [
            AlignmentConfig::default(),
            AlignmentConfig {
                match_score: 2,
                mismatch_score: -2,
                gap_open_score: 0,
                gap_extend_score: -2,
                ..AlignmentConfig::default()
            },
            AlignmentConfig {
                match_score: 1,
                mismatch_score: 0,
                gap_open_score: 0,
                gap_extend_score: 0,
                ..AlignmentConfig::default()
            },
            AlignmentConfig {
                match_score: 5,
                mismatch_score: -7,
                gap_open_score: -11,
                gap_extend_score: -3,
                ..AlignmentConfig::default()
            },
        ];
        let alphabet = b"ACGTacgtNnRy-";
        let mut scalar_ws = EndpointWorkspace::default();
        let mut i32_ws = EndpointWorkspace::default();
        let mut i16_ws = EndpointWorkspace::default();
        let mut dispatch_ws = EndpointWorkspace::default();

        let lengths = [
            1usize, 2, 7, 8, 14, 15, 16, 17, 18, 23, 24, 31, 32, 33, 47, 48, 49, 63, 64, 65, 96,
            127, 128, 129, 255, 256, 350, 512, 600,
        ];
        let mut i16_ran = 0usize;
        for (idx, &qlen) in lengths.iter().enumerate() {
            let clen = lengths[(idx * 7 + 3) % lengths.len()];
            let config = configs[idx % configs.len()];
            let query: Vec<u8> = match idx % 4 {
                0 => random_bases(&mut random, qlen),
                1 => (0..qlen)
                    .map(|_| alphabet[random.random_range(0..alphabet.len())])
                    .collect(),
                2 => b"AT".iter().copied().cycle().take(qlen).collect(),
                _ => {
                    let mut s = random_bases(&mut random, qlen);
                    for b in s.iter_mut().step_by(9) {
                        *b = b'N';
                    }
                    s
                }
            };
            let contig: Vec<u8> = if idx % 3 == 0 {
                let mut mutated = Vec::with_capacity(clen + 8);
                for i in 0..clen {
                    let b = query[i % query.len()];
                    let roll = random.random_range(0..100u32);
                    if roll < 15 {
                        mutated.push(alphabet[random.random_range(0..alphabet.len())]);
                    } else if roll < 25 {
                        mutated.push(b.to_ascii_lowercase());
                    } else {
                        mutated.push(b);
                    }
                }
                mutated
            } else {
                random_bases(&mut random, clen)
            };
            let (rows, cols) = (query.len() + 1, contig.len() + 1);
            for end in [PathEnd::Corner, PathEnd::Free] {
                let expected =
                    affine_path_scalar(&mut scalar_ws, &query, &contig, config, end).unwrap();
                let dispatched =
                    affine_path(&mut dispatch_ws, &query, &contig, config, end).unwrap();
                assert_eq!(
                    (
                        dispatched.score,
                        dispatched.query_bases,
                        dispatched.contig_bases,
                        &dispatched.runs
                    ),
                    (
                        expected.score,
                        expected.query_bases,
                        expected.contig_bases,
                        &expected.runs
                    ),
                    "dispatch idx={idx} qlen={qlen} clen={clen} end={end:?} cfg={config:?}"
                );
                if rows >= AVX2_MIN_SIDE && cols >= AVX2_MIN_SIDE && can_use_i16(rows, cols, config)
                {
                    i16_ran += 1;
                    // SAFETY: AVX2 checked at top of test, `can_use_i16` verified above.
                    let i16_res =
                        unsafe { affine_path_avx2_i16(&mut i16_ws, &query, &contig, config, end) }
                            .unwrap();
                    let i32_res =
                        unsafe { affine_path_avx2(&mut i32_ws, &query, &contig, config, end) }
                            .unwrap();
                    assert_eq!(
                        (
                            i16_res.score,
                            i16_res.query_bases,
                            i16_res.contig_bases,
                            &i16_res.runs
                        ),
                        (
                            expected.score,
                            expected.query_bases,
                            expected.contig_bases,
                            &expected.runs
                        ),
                        "i16 idx={idx} qlen={qlen} clen={clen} end={end:?} cfg={config:?}"
                    );
                    assert_eq!(
                        (
                            i32_res.score,
                            i32_res.query_bases,
                            i32_res.contig_bases,
                            &i32_res.runs
                        ),
                        (
                            expected.score,
                            expected.query_bases,
                            expected.contig_bases,
                            &expected.runs
                        ),
                        "i32 idx={idx} qlen={qlen} clen={clen} end={end:?} cfg={config:?}"
                    );
                }
            }
        }
        assert!(
            i16_ran >= 20,
            "expected i16 AVX2 path to run, got {i16_ran}"
        );

        // Exact positive and negative score-boundary transitions at i16::MAX and i16::MIN.
        let q32 = random_bases(&mut random, 32);
        let c32 = random_bases(&mut random, 32);
        let pos_fit = AlignmentConfig {
            match_score: 1023,
            mismatch_score: -10,
            gap_open_score: -10,
            gap_extend_score: -5,
            ..AlignmentConfig::default()
        };
        let pos_over = AlignmentConfig {
            match_score: 1024,
            ..pos_fit
        };
        assert!(can_use_i16(33, 33, pos_fit));
        assert!(!can_use_i16(33, 33, pos_over));
        assert!(can_avoid_overflow(33, 33, pos_over));

        let neg_fit = AlignmentConfig {
            match_score: 2,
            mismatch_score: -400,
            gap_open_score: -400,
            gap_extend_score: -479,
            ..AlignmentConfig::default()
        };
        let neg_over = AlignmentConfig {
            gap_extend_score: -480,
            ..neg_fit
        };
        assert!(can_use_i16(33, 33, neg_fit));
        assert!(!can_use_i16(33, 33, neg_over));
        assert!(can_avoid_overflow(33, 33, neg_over));

        for cfg in [pos_fit, pos_over, neg_fit, neg_over] {
            for (q, c) in [
                (q32.as_slice(), q32.as_slice()),
                (q32.as_slice(), c32.as_slice()),
                (&vec![b'A'; 32][..], &vec![b'T'; 32][..]),
            ] {
                for end in [PathEnd::Corner, PathEnd::Free] {
                    let exp = affine_path_scalar(&mut scalar_ws, q, c, cfg, end).unwrap();
                    let got = affine_path(&mut dispatch_ws, q, c, cfg, end).unwrap();
                    assert_eq!(
                        (got.score, got.query_bases, got.contig_bases, &got.runs),
                        (exp.score, exp.query_bases, exp.contig_bases, &exp.runs),
                        "boundary cfg={cfg:?} end={end:?}"
                    );
                }
            }
        }

        // Verify `fit(side)` memory budget stays strictly honored by the i16 path.
        let mut fitted = EndpointWorkspace::default();
        fitted.fit(128);
        let budget = EndpointWorkspace::budget_bytes(128);
        let q100 = random_bases(&mut random, 100);
        let c100 = random_bases(&mut random, 100);
        let _ = affine_path(
            &mut fitted,
            &q100,
            &c100,
            AlignmentConfig::default(),
            PathEnd::Corner,
        )
        .unwrap();
        assert!(fitted.held_bytes() <= budget);
    }
}
