//! The AVX2 recurrence of the rebased i16 planes: sixteen cells of one wave per block.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::AlignmentConfig;
use super::geometry::{BestCell, START, WaveRange};
use super::rebased::{Offset16, RebaseState, zero_offset};
use super::waves::{ScoreWave, WAVE_PAD};
use std::arch::x86_64::*;

/// Loop-invariant SIMD constants hoisted across all waves of one i16 pass.
#[derive(Clone, Copy)]
pub(super) struct ScoreVectors {
    pub(super) floor: __m256i,
    pub(super) gap_open: __m256i,
    pub(super) gap_extend: __m256i,
    pub(super) match_score: __m256i,
    pub(super) mismatch_score: __m256i,
}

/// The inputs of rows `span.0..=span.1` of one wave.
#[derive(Clone, Copy)]
pub(super) struct Span<'a> {
    pub(super) query: &'a [u8],
    pub(super) contig: &'a [u8],
    pub(super) config: AlignmentConfig,
    pub(super) gap_open_score: i32,
    pub(super) wave: usize,
    pub(super) span: (usize, usize),
    pub(super) current_range: WaveRange,
    pub(super) stride: usize,
    pub(super) older: ScoreWave<'a, Offset16>,
    pub(super) previous: ScoreWave<'a, Offset16>,
    pub(super) wave_base: usize,
    /// `(read_h, store_h)`: whether inputs and outputs store `H = max(M, D, I)` in plane 0.
    pub(super) gotoh: (bool, bool),
}

/// Synthesizes `previous[row - 1 .. row + 15]` from `previous_left` and `left`.
#[target_feature(enable = "avx2")]
#[inline]
fn shift_above(previous_left: __m256i, left: __m256i) -> __m256i {
    let joined = _mm256_permute2x128_si256::<0x21>(previous_left, left);
    _mm256_alignr_epi8::<14>(left, joined)
}

/// The largest of sixteen i16 lanes: flipping the low 15 bits makes the unsigned minimum of the
/// flipped lanes the signed maximum.
#[target_feature(enable = "avx2")]
#[inline]
fn horizontal_max(lanes: __m256i) -> i32 {
    let halves = _mm_max_epi16(
        _mm256_castsi256_si128(lanes),
        _mm256_extracti128_si256::<1>(lanes),
    );
    let flipped = _mm_xor_si128(halves, _mm_set1_epi16(0x7FFF));
    let minimum = (_mm_cvtsi128_si32(_mm_minpos_epu16(flipped)) & 0xffff) as u16;
    i32::from((minimum ^ 0x7FFF) as i16)
}

/// The smallest of sixteen i16 lanes: flipping the sign bit makes the unsigned minimum of the
/// flipped lanes the signed minimum.
#[target_feature(enable = "avx2")]
#[inline]
fn horizontal_min(lanes: __m256i) -> i32 {
    let halves = _mm_min_epi16(
        _mm256_castsi256_si128(lanes),
        _mm256_extracti128_si256::<1>(lanes),
    );
    let flipped = _mm_xor_si128(halves, _mm_set1_epi16(i16::MIN));
    let minimum = (_mm_cvtsi128_si32(_mm_minpos_epu16(flipped)) & 0xffff) as u16;
    i32::from((minimum ^ 0x8000) as i16)
}

/// Larger score and the state that won, as 0, 1 or 2 shifted left by `SHIFT`: the second candidate
/// only when strictly larger than the first, the third only when strictly larger than both.
#[target_feature(enable = "avx2")]
#[inline]
unsafe fn choose_state<const SHIFT: i32>(m: __m256i, d: __m256i, i: __m256i) -> (__m256i, __m256i) {
    let d_better = _mm256_cmpgt_epi16(d, m);
    let first = _mm256_max_epi16(m, d);
    let i_better = _mm256_cmpgt_epi16(i, first);
    let state = _mm256_blendv_epi8(
        _mm256_and_si256(d_better, _mm256_set1_epi16(1 << SHIFT)),
        _mm256_set1_epi16(2 << SHIFT),
        i_better,
    );
    (_mm256_max_epi16(first, i), state)
}

/// Fills rows `start..=end` of a wave in blocks of sixteen i16 offsets, equal to the i32 kernel
/// while `rebase.violation` is clear, and returns the first row it did not fill. Callers must
/// enable AVX2, pass folded sequences, and prove the bounds the debug assertions check.
#[inline(always)]
pub(super) unsafe fn fill_span16_rebased<const TRACEBACK: bool, const BEST: bool>(
    blocks: Span<'_>,
    current: &mut [Offset16],
    traceback: &mut [u8],
    best: &mut BestCell,
    rebase: &mut RebaseState,
) -> usize {
    let Span {
        query,
        contig,
        config,
        gap_open_score,
        wave,
        span: (start, end),
        current_range,
        stride,
        older,
        previous,
        wave_base,
        gotoh: (read_h, store_h),
    } = blocks;
    unsafe {
        if end + 1 - start < 16 {
            return start;
        }
        debug_assert!(start > 0 && end < wave && end <= query.len());
        debug_assert!(current_range.contains(start) && current_range.contains(end));
        debug_assert!(older.range.contains(start - 1) && older.range.contains(end - 1));
        // Rows just outside the previous wave read its zeroed spare cells.
        debug_assert!(previous.range.start <= start && end <= previous.range.end + 1);
        debug_assert!(current.len() >= 3 * stride);
        debug_assert!(wave - end >= 1 && wave - start <= contig.len());
        let base = rebase.base;
        let vectors = *rebase.vectors.get_or_insert_with(|| ScoreVectors {
            floor: _mm256_set1_epi16(zero_offset(base)),
            gap_open: _mm256_set1_epi16(gap_open_score as i16),
            gap_extend: _mm256_set1_epi16(config.gap_extend_score as i16),
            match_score: _mm256_set1_epi16(config.match_score as i16),
            mismatch_score: _mm256_set1_epi16(config.mismatch_score as i16),
        });
        let planes = |scores: ScoreWave<'_, Offset16>, shift: usize| {
            let first = scores.scores.as_ptr().cast::<i16>();
            [0, 1, 2].map(|state| {
                first
                    .wrapping_add(state * scores.stride + WAVE_PAD)
                    .wrapping_sub(scores.range.start + shift)
            })
        };
        let current_first = current.as_mut_ptr().cast::<i16>();
        let span = SpanPlanes {
            query: query.as_ptr().wrapping_sub(1),
            contig: contig
                .as_ptr()
                .wrapping_add(contig.len())
                .wrapping_sub(wave),
            older: planes(older, 1),
            previous: planes(previous, 0),
            current: [0, 1, 2].map(|state| {
                current_first
                    .wrapping_add(state * stride + WAVE_PAD)
                    .wrapping_sub(current_range.start)
            }),
            trace: traceback
                .as_mut_ptr()
                .wrapping_add(wave_base)
                .wrapping_sub(current_range.start),
            floor: vectors.floor,
            gap_open: vectors.gap_open,
            gap_extend: vectors.gap_extend,
            match_score: vectors.match_score,
            mismatch_score: vectors.mismatch_score,
        };
        let mut stats = SpanStats {
            wave_max: _mm256_set1_epi16(i16::MIN),
            wave_low: _mm256_set1_epi16(i16::MAX),
            wave_best: _mm256_set1_epi16(i16::MIN),
            threshold: (best.score.max(1) - 1 - base)
                .clamp(i32::from(i16::MIN), i32::from(i16::MAX)) as i16,
            match_row: None,
        };
        if !TRACEBACK && read_h && store_h {
            dispatch_blocks::<false, BEST, true, true>(&span, start, end, &mut stats, rebase);
        } else if !TRACEBACK && store_h {
            dispatch_blocks::<false, BEST, false, true>(&span, start, end, &mut stats, rebase);
        } else {
            dispatch_blocks::<TRACEBACK, BEST, false, false>(&span, start, end, &mut stats, rebase);
        }
        if BEST && !TRACEBACK && store_h {
            if let Some(row) = stats.match_row {
                best.consider_match(row, wave - row, base + i32::from(stats.threshold));
            }
        } else if BEST {
            let best_offset = horizontal_max(stats.wave_best);
            if best_offset > i32::from(i16::MIN) {
                let wave_score = best_offset + base;
                if wave_score > 0 && wave_score >= best.score {
                    scan_wave_best(span.current[0], start, end, wave, base, best_offset, best);
                }
            }
        }
        end + 1
    }
}

#[inline(always)]
unsafe fn dispatch_blocks<
    const TRACEBACK: bool,
    const BEST: bool,
    const READ_H: bool,
    const STORE_H: bool,
>(
    span: &SpanPlanes,
    start: usize,
    end: usize,
    stats: &mut SpanStats,
    rebase: &mut RebaseState,
) {
    unsafe {
        if !rebase.track_max {
            fill_span_blocks::<TRACEBACK, BEST, READ_H, STORE_H, false, false>(
                span, start, end, stats,
            );
        } else if rebase.check_low {
            fill_span_blocks::<TRACEBACK, BEST, READ_H, STORE_H, true, true>(
                span, start, end, stats,
            );
            rebase.vector_low = rebase.vector_low.min(horizontal_min(stats.wave_low));
            rebase.vector_max = rebase.vector_max.max(horizontal_max(stats.wave_max));
        } else {
            fill_span_blocks::<TRACEBACK, BEST, READ_H, STORE_H, false, true>(
                span, start, end, stats,
            );
            rebase.vector_max = rebase.vector_max.max(horizontal_max(stats.wave_max));
        }
    }
}

/// Fills all 16-lane blocks of `start..=end`, synthesizing `above` by shifting `previous_left`
/// across consecutive blocks to eliminate one third of vector loads.
#[inline(always)]
unsafe fn fill_span_blocks<
    const TRACEBACK: bool,
    const BEST: bool,
    const READ_H: bool,
    const STORE_H: bool,
    const CHECK_LOW: bool,
    const TRACK_MAX: bool,
>(
    span: &SpanPlanes,
    start: usize,
    end: usize,
    stats: &mut SpanStats,
) {
    unsafe {
        let last_block = end + 1 - 16;
        let load =
            |plane: *const i16, row: usize| _mm256_loadu_si256(plane.wrapping_add(row).cast());
        let left0 = span.previous.map(|plane| load(plane, start));
        let above0 = span
            .previous
            .map(|plane| load(plane.wrapping_sub(1), start));
        fill_block::<TRACEBACK, BEST, READ_H, STORE_H, CHECK_LOW, TRACK_MAX>(
            span, start, left0, above0, stats,
        );
        let mut previous_left = left0;
        let mut row = start + 16;
        while row <= last_block {
            let left = span.previous.map(|plane| load(plane, row));
            let above = [
                shift_above(previous_left[0], left[0]),
                if READ_H {
                    left[1]
                } else {
                    shift_above(previous_left[1], left[1])
                },
                shift_above(previous_left[2], left[2]),
            ];
            fill_block::<TRACEBACK, BEST, READ_H, STORE_H, CHECK_LOW, TRACK_MAX>(
                span, row, left, above, stats,
            );
            previous_left = left;
            row += 16;
        }
        if row <= end {
            let left = span.previous.map(|plane| load(plane, last_block));
            let above = span
                .previous
                .map(|plane| load(plane.wrapping_sub(1), last_block));
            fill_block::<TRACEBACK, BEST, READ_H, STORE_H, CHECK_LOW, TRACK_MAX>(
                span, last_block, left, above, stats,
            );
        }
    }
}

/// What every block of one span reads: the sequences and planes, where row `r` of a plane is
/// `plane.wrapping_add(r)`, and the hoisted score vectors.
struct SpanPlanes {
    query: *const u8,
    contig: *const u8,
    older: [*const i16; 3],
    previous: [*const i16; 3],
    current: [*mut i16; 3],
    trace: *mut u8,
    floor: __m256i,
    gap_open: __m256i,
    gap_extend: __m256i,
    match_score: __m256i,
    mismatch_score: __m256i,
}

/// What the blocks of a span collect for the base policy and best cell.
struct SpanStats {
    wave_max: __m256i,
    wave_low: __m256i,
    wave_best: __m256i,
    threshold: i16,
    match_row: Option<usize>,
}

/// The three states of one block: the winning candidates, the offsets kept after the floor, and
/// the traceback cells.
struct BlockStates {
    raw: [__m256i; 3],
    scores: [__m256i; 3],
    trace: __m256i,
}

/// Fills the sixteen cells from `row` on. Callers must enable AVX2 and keep the block inside
/// the span that `fill_span16_rebased` checks.
#[inline(always)]
unsafe fn fill_block<
    const TRACEBACK: bool,
    const BEST: bool,
    const READ_H: bool,
    const STORE_H: bool,
    const CHECK_LOW: bool,
    const TRACK_MAX: bool,
>(
    span: &SpanPlanes,
    row: usize,
    left: [__m256i; 3],
    above: [__m256i; 3],
    stats: &mut SpanStats,
) {
    unsafe {
        let query_bytes = _mm_loadu_si128(span.query.wrapping_add(row).cast());
        let contig_bytes = _mm_loadu_si128(span.contig.wrapping_add(row).cast());
        let equal = _mm256_cvtepi8_epi16(_mm_cmpeq_epi8(query_bytes, contig_bytes));
        let substitution = _mm256_blendv_epi8(span.mismatch_score, span.match_score, equal);
        let load = |plane: *const i16| _mm256_loadu_si256(plane.wrapping_add(row).cast());
        let (states, matched_best) = if TRACEBACK {
            let s = traced_states(span, substitution, span.older.map(load), left, above);
            let m = s.scores[0];
            (s, m)
        } else {
            let older = if READ_H {
                [load(span.older[0]), left[0], left[0]]
            } else {
                span.older.map(load)
            };
            plain_states::<READ_H, STORE_H>(span, substitution, older, left, above)
        };
        for (plane, scores) in span.current.iter().zip(states.scores) {
            _mm256_storeu_si256(plane.wrapping_add(row).cast(), scores);
        }
        if TRACEBACK {
            let trace = _mm_packus_epi16(
                _mm256_castsi256_si128(states.trace),
                _mm256_extracti128_si256::<1>(states.trace),
            );
            _mm_storeu_si128(span.trace.wrapping_add(row).cast(), trace);
        }
        if TRACK_MAX {
            let maximum = if STORE_H {
                states.scores[0]
            } else {
                let [matched, deleted, inserted] = states.scores;
                _mm256_max_epi16(matched, _mm256_max_epi16(deleted, inserted))
            };
            stats.wave_max = _mm256_max_epi16(stats.wave_max, maximum);
        }
        // Under a sentinel-range base the smallest winning candidate reveals values that the
        // offsets cannot hold.
        if CHECK_LOW {
            let [matched, deleted, inserted] = states.raw;
            let low = _mm256_min_epi16(matched, _mm256_min_epi16(deleted, inserted));
            stats.wave_low = _mm256_min_epi16(stats.wave_low, low);
        }
        if BEST && STORE_H {
            // H can tie the best match with a gap. Keep the first winning match in row order,
            // accepting ties with earlier waves but only strict improvements within this span.
            let higher = _mm256_cmpgt_epi16(matched_best, _mm256_set1_epi16(stats.threshold));
            if _mm256_movemask_epi8(higher) != 0 {
                stats.threshold = horizontal_max(matched_best) as i16;
                let winners = _mm256_cmpeq_epi16(matched_best, _mm256_set1_epi16(stats.threshold));
                let lane = _mm256_movemask_epi8(winners).trailing_zeros() / 2;
                stats.match_row = Some(row + lane as usize);
            }
        } else if BEST {
            stats.wave_best = _mm256_max_epi16(stats.wave_best, matched_best);
        }
    }
}

/// The states of a block with the state each came from, packed into traceback cells.
#[inline(always)]
unsafe fn traced_states(
    span: &SpanPlanes,
    substitution: __m256i,
    [older_m, older_d, older_i]: [__m256i; 3],
    [left_m, left_d, left_i]: [__m256i; 3],
    [above_m, above_d, above_i]: [__m256i; 3],
) -> BlockStates {
    unsafe {
        let (floor, open, extend) = (span.floor, span.gap_open, span.gap_extend);
        let (diagonal, diagonal_state) = choose_state::<0>(older_m, older_d, older_i);
        let matched = _mm256_adds_epi16(diagonal, substitution);
        // The diagonal cell scored zero: a new alignment starts here.
        let match_previous = _mm256_blendv_epi8(
            diagonal_state,
            _mm256_set1_epi16(i16::from(START)),
            _mm256_cmpeq_epi16(diagonal, floor),
        );
        let (deleted, deletion_previous) = choose_state::<2>(
            _mm256_adds_epi16(left_m, open),
            _mm256_adds_epi16(left_d, extend),
            _mm256_adds_epi16(left_i, open),
        );
        let opened = _mm256_adds_epi16(_mm256_max_epi16(above_m, above_d), open);
        let extended = _mm256_adds_epi16(above_i, extend);
        let inserted = _mm256_max_epi16(opened, extended);
        let insertion_previous = _mm256_blendv_epi8(
            _mm256_and_si256(
                _mm256_cmpgt_epi16(above_d, above_m),
                _mm256_set1_epi16(1 << 4),
            ),
            _mm256_set1_epi16(2 << 4),
            _mm256_cmpgt_epi16(extended, opened),
        );
        let trace = _mm256_or_si256(
            _mm256_or_si256(match_previous, deletion_previous),
            insertion_previous,
        );
        let raw = [matched, deleted, inserted];
        BlockStates {
            raw,
            scores: raw.map(|state| _mm256_max_epi16(state, floor)),
            trace,
        }
    }
}

/// Score-only recurrence; when `READ_H`/`STORE_H` hold, plane 0 carries `H = max(M, D, I)`.
#[inline(always)]
unsafe fn plain_states<const READ_H: bool, const STORE_H: bool>(
    span: &SpanPlanes,
    substitution: __m256i,
    [older_m, older_d, older_i]: [__m256i; 3],
    [left_m, left_d, left_i]: [__m256i; 3],
    [above_m, above_d, above_i]: [__m256i; 3],
) -> (BlockStates, __m256i) {
    unsafe {
        let (floor, open, extend) = (span.floor, span.gap_open, span.gap_extend);
        let diagonal = if READ_H {
            older_m
        } else {
            _mm256_max_epi16(_mm256_max_epi16(older_m, older_d), older_i)
        };
        let matched = _mm256_adds_epi16(diagonal, substitution);
        let (left_open, above_open) = if READ_H {
            (left_m, above_m)
        } else {
            (
                _mm256_max_epi16(left_m, left_i),
                _mm256_max_epi16(above_m, above_d),
            )
        };
        let deleted = _mm256_max_epi16(
            _mm256_adds_epi16(left_open, open),
            _mm256_adds_epi16(left_d, extend),
        );
        let inserted = _mm256_max_epi16(
            _mm256_adds_epi16(above_open, open),
            _mm256_adds_epi16(above_i, extend),
        );
        let raw = [matched, deleted, inserted];
        let mut scores = raw.map(|state| _mm256_max_epi16(state, floor));
        let matched = scores[0];
        if STORE_H {
            scores[0] = _mm256_max_epi16(scores[0], _mm256_max_epi16(scores[1], scores[2]));
        }
        (
            BlockStates {
                raw,
                scores,
                trace: _mm256_setzero_si256(),
            },
            matched,
        )
    }
}

/// Finds the earliest row in `start..=end` achieving `best_offset`, preserving exact tie-breaking.
#[target_feature(enable = "avx2")]
#[inline]
unsafe fn scan_wave_best(
    plane0: *const i16,
    start: usize,
    end: usize,
    wave: usize,
    base: i32,
    best_offset: i32,
    best: &mut BestCell,
) {
    let target = _mm256_set1_epi16(best_offset as i16);
    let score = best_offset + base;
    let mut row = start;
    while row + 16 <= end + 1 {
        // SAFETY: `row..row + 16` lies inside `start..=end`, all stored in `plane0`.
        let values = unsafe { _mm256_loadu_si256(plane0.wrapping_add(row).cast()) };
        let matches = _mm256_movemask_epi8(_mm256_cmpeq_epi16(values, target)) as u32;
        if matches != 0 {
            let winner = row + (matches.trailing_zeros() >> 1) as usize;
            best.consider_match(winner, wave - winner, score);
            return;
        }
        row += 16;
    }
    while row <= end {
        // SAFETY: `row <= end` lies inside `start..=end`.
        if unsafe { *plane0.wrapping_add(row) } == best_offset as i16 {
            best.consider_match(row, wave - row, score);
            return;
        }
        row += 1;
    }
}
