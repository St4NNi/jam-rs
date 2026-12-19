//! The AVX2 recurrence of the rebased i16 planes: sixteen cells of one wave per block.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::AlignmentConfig;
use super::geometry::{BestCell, START, WaveRange};
use super::rebased::{Offset16, RebaseState, zero_offset};
use super::waves::{ScoreWave, WAVE_PAD, WaveScore};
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

/// Shifts 16 `i16` lanes up by 1 (`lane[k] -> lane[k + 1]`), inserting `fill` at lane 0.
#[target_feature(enable = "avx2")]
#[inline]
fn shift_lane_up(v: __m256i, fill: __m256i) -> __m256i {
    let joined = _mm256_permute2x128_si256::<0x02>(v, fill);
    _mm256_alignr_epi8::<14>(v, joined)
}

/// Shifts 16 `i16` lanes down by 1 (`lane[k + 1] -> lane[k]`), inserting `fill` at lane 15.
#[target_feature(enable = "avx2")]
#[inline]
fn shift_lane_down(v: __m256i, fill: __m256i) -> __m256i {
    let joined = _mm256_permute2x128_si256::<0x21>(v, fill);
    _mm256_alignr_epi8::<2>(joined, v)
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
        let threshold =
            (best.score.max(1) - 1 - base).clamp(i32::from(i16::MIN), i32::from(i16::MAX)) as i16;
        let mut stats = SpanStats {
            wave_max: _mm256_set1_epi16(i16::MIN),
            wave_low: _mm256_set1_epi16(i16::MAX),
            wave_best: _mm256_set1_epi16(i16::MIN),
            threshold,
            v_threshold: _mm256_set1_epi16(threshold),
            match_row: None,
        };
        if read_h && store_h {
            dispatch_blocks::<TRACEBACK, BEST, true, true>(&span, start, end, &mut stats, rebase);
        } else if store_h {
            dispatch_blocks::<TRACEBACK, BEST, false, true>(&span, start, end, &mut stats, rebase);
        } else {
            dispatch_blocks::<TRACEBACK, BEST, false, false>(&span, start, end, &mut stats, rebase);
        }
        if BEST && store_h {
            if let Some(row) = stats.match_row {
                best.consider_match(row, wave - row, base + i32::from(stats.threshold));
            }
        } else if BEST {
            // A lane above the threshold reaches a positive score of at least `best.score`.
            let reached = _mm256_cmpgt_epi16(stats.wave_best, stats.v_threshold);
            if _mm256_movemask_epi8(reached) != 0 {
                let best_offset = horizontal_max(stats.wave_best);
                scan_wave_best(span.current[0], start, end, wave, base, best_offset, best);
            }
        }
        end + 1
    }
}

/// What `fill_interior` writes: the wave buffers (older, previous, current) and, in a traced
/// pass, the traceback cells, their wave offsets and the cells so far.
pub(super) struct TracedWaves<'a> {
    pub(super) buffers: [*mut i16; 3],
    pub(super) cells: *mut u8,
    pub(super) cells_len: usize,
    pub(super) offsets: &'a mut Vec<usize>,
    pub(super) traced: &'a mut usize,
}

/// Fills waves `first..=last` as `fill_span16_rebased` does, while each is interior: no matrix
/// edge clips its rows or those of the two waves before. Returns the waves filled; the caller
/// vouches that none needs rebase checks and that Gotoh-H waves read and store H.
#[allow(clippy::too_many_arguments)]
#[inline(always)]
pub(super) unsafe fn fill_interior<const TRACEBACK: bool, const BEST: bool>(
    query: &[u8],
    contig: &[u8],
    config: AlignmentConfig,
    stride: usize,
    (first, last): (usize, usize),
    ranges: (&mut Option<WaveRange>, &mut Option<WaveRange>),
    traced: TracedWaves<'_>,
    best: &mut BestCell,
    base: i32,
    gotoh: bool,
) -> usize {
    if gotoh && (1..=15).contains(&config.band_width) {
        // SAFETY: forwarded from this function's contract.
        return unsafe {
            fill_narrow::<TRACEBACK, BEST>(
                query,
                contig,
                config,
                stride,
                (first, last),
                ranges,
                traced,
                best,
                base,
            )
        };
    }
    let (diagonal, band) = (config.diagonal_offset, i64::from(config.band_width));
    // The rows of a wave when no edge clips them, as `wave_range` computes them.
    let rows = |wave: i64| {
        (
            -((diagonal + band - wave) >> 1),
            (wave - (diagonal - band)) >> 1,
        )
    };
    let unclipped = |range: Option<WaveRange>, wave: i64| {
        range.is_some_and(|range| rows(wave) == (range.start as i64, range.end as i64))
    };
    if first < 2
        || (last as u64) >= 1 << 60
        || diagonal.unsigned_abs() >= 1 << 60
        || !unclipped(*ranges.0, first as i64 - 2)
        || !unclipped(*ranges.1, first as i64 - 1)
    {
        return 0;
    }
    let (query_len, contig_len) = (query.len() as i64, contig.len() as i64);
    let TracedWaves {
        buffers: [mut older, mut previous, mut current],
        cells,
        offsets,
        traced,
        ..
    } = traced;
    let (mut older_start, mut previous_start) =
        (rows(first as i64 - 2).0, rows(first as i64 - 1).0);
    let zero = zero_offset(base);
    let gap_open_score = config.gap_open();
    let mut wave = first;
    unsafe {
        let span_vectors = ScoreVectors {
            floor: _mm256_set1_epi16(zero),
            gap_open: _mm256_set1_epi16(gap_open_score as i16),
            gap_extend: _mm256_set1_epi16(config.gap_extend_score as i16),
            match_score: _mm256_set1_epi16(config.match_score as i16),
            mismatch_score: _mm256_set1_epi16(config.mismatch_score as i16),
        };
        while wave <= last {
            let at = wave as i64;
            let (lower, upper) = rows(at);
            if lower < 1
                || lower < at - contig_len
                || upper > query_len
                || upper >= at
                || upper - lower < 15
                || WAVE_PAD as i64 + upper - lower + 1 >= stride as i64
            {
                break;
            }
            let (start, end) = (lower as usize, upper as usize);
            let width = end - start + 1;
            // The spare cells around each plane, as `RebaseState::write_pads` writes them.
            for state in 0..3 {
                let plane = current.add(state * stride + WAVE_PAD);
                *plane.sub(1) = zero;
                *plane.add(width) = zero;
            }
            let wave_base = *traced;
            if TRACEBACK {
                offsets.push(wave_base);
                *traced += width;
            }
            let planes = |first: *mut i16, row: i64| {
                [0, 1, 2].map(|state| {
                    first
                        .wrapping_add(state * stride + WAVE_PAD)
                        .wrapping_sub(row as usize)
                        .cast_const()
                })
            };
            let span = SpanPlanes {
                query: query.as_ptr().wrapping_sub(1),
                contig: contig
                    .as_ptr()
                    .wrapping_add(contig.len())
                    .wrapping_sub(wave),
                older: planes(older, older_start + 1),
                previous: planes(previous, previous_start),
                current: planes(current, lower).map(<*const i16>::cast_mut),
                trace: cells.wrapping_add(wave_base).wrapping_sub(start),
                floor: span_vectors.floor,
                gap_open: span_vectors.gap_open,
                gap_extend: span_vectors.gap_extend,
                match_score: span_vectors.match_score,
                mismatch_score: span_vectors.mismatch_score,
            };
            let threshold = (best.score.max(1) - 1 - base)
                .clamp(i32::from(i16::MIN), i32::from(i16::MAX)) as i16;
            let mut stats = SpanStats {
                wave_max: _mm256_set1_epi16(i16::MIN),
                wave_low: _mm256_set1_epi16(i16::MAX),
                wave_best: _mm256_set1_epi16(i16::MIN),
                threshold,
                v_threshold: _mm256_set1_epi16(threshold),
                match_row: None,
            };
            if gotoh {
                fill_span_blocks::<TRACEBACK, BEST, true, true, false, false>(
                    &span, start, end, &mut stats,
                );
            } else {
                fill_span_blocks::<TRACEBACK, BEST, false, false, false, false>(
                    &span, start, end, &mut stats,
                );
            }
            if BEST && gotoh {
                if let Some(row) = stats.match_row {
                    best.consider_match(row, wave - row, base + i32::from(stats.threshold));
                }
                if !TRACEBACK && upper == query_len {
                    for state in 0..3 {
                        let cell = *span.current[state].wrapping_add(end);
                        let score = Offset16(cell).read(base);
                        best.exit_scores[state] = best.exit_scores[state].max(score);
                    }
                }
            } else if BEST {
                let reached = _mm256_cmpgt_epi16(stats.wave_best, stats.v_threshold);
                if _mm256_movemask_epi8(reached) != 0 {
                    let best_offset = horizontal_max(stats.wave_best);
                    scan_wave_best(span.current[0], start, end, wave, base, best_offset, best);
                }
            }
            (older, previous, current) = (previous, current, older);
            (older_start, previous_start) = (previous_start, lower);
            wave += 1;
        }
    }
    if wave > first {
        let range = |wave: i64| {
            let (start, end) = rows(wave);
            Some(WaveRange {
                start: start as usize,
                end: end as usize,
            })
        };
        (*ranges.0, *ranges.1) = (range(wave as i64 - 2), range(wave as i64 - 1));
    }
    wave - first
}

/// Register-resident single-vector Gotoh-H interior loop for `1 <= band_width <= 15`.
/// Keeps the entire wave in AVX2 registers with zero wave-buffer memory traffic.
#[allow(clippy::too_many_arguments)]
#[inline(always)]
unsafe fn fill_narrow<const TRACEBACK: bool, const BEST: bool>(
    query: &[u8],
    contig: &[u8],
    config: AlignmentConfig,
    stride: usize,
    (first, last): (usize, usize),
    ranges: (&mut Option<WaveRange>, &mut Option<WaveRange>),
    traced: TracedWaves<'_>,
    best: &mut BestCell,
    base: i32,
) -> usize {
    let (diagonal, band) = (config.diagonal_offset, i64::from(config.band_width));
    let b = config.band_width as usize;
    let rows = |wave: i64| {
        (
            -((diagonal + band - wave) >> 1),
            (wave - (diagonal - band)) >> 1,
        )
    };
    let unclipped = |range: Option<WaveRange>, wave: i64| {
        range.is_some_and(|range| rows(wave) == (range.start as i64, range.end as i64))
    };
    if first < 2
        || (last as u64) >= 1 << 60
        || diagonal.unsigned_abs() >= 1 << 60
        || WAVE_PAD + 16 > stride
        || !unclipped(*ranges.0, first as i64 - 2)
        || !unclipped(*ranges.1, first as i64 - 1)
    {
        return 0;
    }
    let (query_len, contig_len) = (query.len() as i64, contig.len() as i64);
    let can_wave = |w: usize, used: usize| -> Option<(i64, i64)> {
        let at = w as i64;
        let (lower, upper) = rows(at);
        (lower >= 1
            && lower >= at - contig_len
            && upper <= query_len
            && upper < at
            && lower + 15 <= query_len
            && lower + 16 <= at
            && (!TRACEBACK || used + 16 <= traced.cells_len))
            .then_some((lower, upper))
    };
    if can_wave(first, *traced.traced).is_none() {
        return 0;
    }
    let TracedWaves {
        buffers,
        cells,
        offsets,
        traced: used,
        ..
    } = traced;
    let zero = zero_offset(base);
    let (o_lo, o_hi) = rows(first as i64 - 2);
    let (mut prev_lower, p_hi) = rows(first as i64 - 1);
    let (o_w, p_w) = ((o_hi - o_lo + 1) as usize, (p_hi - prev_lower + 1) as usize);
    let mut wave = first;
    unsafe {
        let floor = _mm256_set1_epi16(zero);
        let open = _mm256_set1_epi16(config.gap_open() as i16);
        let extend = _mm256_set1_epi16(config.gap_extend_score as i16);
        let match_s = _mm256_set1_epi16(config.match_score as i16);
        let mismatch_s = _mm256_set1_epi16(config.mismatch_score as i16);
        let lanes = _mm256_setr_epi16(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15);
        let mask_w = |w: usize| _mm256_cmpgt_epi16(_mm256_set1_epi16(w as i16), lanes);
        let (mask_wide, mask_thin) = (mask_w(b + 1), mask_w(b));
        let (om, pm) = (mask_w(o_w), mask_w(p_w));
        let load_p = |buf: *mut i16, plane: usize, m: __m256i| {
            _mm256_blendv_epi8(
                floor,
                _mm256_loadu_si256(buf.add(plane * stride + WAVE_PAD).cast()),
                m,
            )
        };
        let mut older_h = load_p(buffers[0], 0, om);
        let mut older_d = load_p(buffers[0], 1, om);
        let mut older_i = load_p(buffers[0], 2, om);
        let mut prev_h = load_p(buffers[1], 0, pm);
        let mut prev_d = load_p(buffers[1], 1, pm);
        let mut prev_i = load_p(buffers[1], 2, pm);
        let mut threshold =
            (best.score.max(1) - 1 - base).clamp(i32::from(i16::MIN), i32::from(i16::MAX)) as i16;
        let mut v_thresh = _mm256_set1_epi16(threshold);
        let q_base = query.as_ptr().wrapping_sub(1);
        let c_end = contig.as_ptr().wrapping_add(contig.len());
        while wave <= last {
            let Some((lower, upper)) = can_wave(wave, *used) else {
                break;
            };
            let start = lower as usize;
            let width = (upper - lower + 1) as usize;
            let valid = if width == b + 1 { mask_wide } else { mask_thin };
            let (left_h, left_d, above_h, above_i) = if lower == prev_lower {
                (
                    prev_h,
                    prev_d,
                    shift_lane_up(prev_h, floor),
                    shift_lane_up(prev_i, floor),
                )
            } else {
                (
                    shift_lane_down(prev_h, floor),
                    shift_lane_down(prev_d, floor),
                    prev_h,
                    prev_i,
                )
            };
            let qv = _mm_loadu_si128(q_base.wrapping_add(start).cast());
            let cv = _mm_loadu_si128(c_end.wrapping_sub(wave).wrapping_add(start).cast());
            let eq = _mm256_cvtepi8_epi16(_mm_cmpeq_epi8(qv, cv));
            let sub = _mm256_blendv_epi8(mismatch_s, match_s, eq);
            let m_raw = _mm256_adds_epi16(older_h, sub);
            let matched = _mm256_max_epi16(m_raw, floor);
            let d_open = _mm256_adds_epi16(left_h, open);
            let d_ext = _mm256_adds_epi16(left_d, extend);
            let deleted = _mm256_max_epi16(_mm256_max_epi16(d_open, d_ext), floor);
            let i_open = _mm256_adds_epi16(above_h, open);
            let i_ext = _mm256_adds_epi16(above_i, extend);
            let inserted = _mm256_max_epi16(_mm256_max_epi16(i_open, i_ext), floor);
            let md = _mm256_max_epi16(matched, deleted);
            let h = _mm256_max_epi16(md, inserted);
            let cur_h = _mm256_blendv_epi8(floor, h, valid);
            let cur_d = _mm256_blendv_epi8(floor, deleted, valid);
            let cur_i = _mm256_blendv_epi8(floor, inserted, valid);
            if TRACEBACK {
                let trace = pack_gotoh_flags(
                    matched, deleted, inserted, md, h, floor, d_open, d_ext, i_open, i_ext,
                );
                let packed = _mm_packus_epi16(
                    _mm256_castsi256_si128(trace),
                    _mm256_extracti128_si256::<1>(trace),
                );
                offsets.push(*used);
                _mm_storeu_si128(cells.add(*used).cast(), packed);
                *used += width;
            }
            if BEST {
                let m_valid = _mm256_blendv_epi8(floor, matched, valid);
                let higher = _mm256_cmpgt_epi16(m_valid, v_thresh);
                if _mm256_movemask_epi8(higher) != 0 {
                    let best_off = horizontal_max(m_valid);
                    let winners = _mm256_cmpeq_epi16(m_valid, _mm256_set1_epi16(best_off as i16));
                    let lane = (_mm256_movemask_epi8(winners).trailing_zeros() >> 1) as usize;
                    let row = start + lane;
                    best.consider_match(row, wave - row, base + best_off);
                    threshold = (best.score.max(1) - 1 - base)
                        .clamp(i32::from(i16::MIN), i32::from(i16::MAX))
                        as i16;
                    v_thresh = _mm256_set1_epi16(threshold);
                }
                if !TRACEBACK && upper == query_len {
                    let mut tmp = [[0i16; 16]; 3];
                    _mm256_storeu_si256(tmp[0].as_mut_ptr().cast(), cur_h);
                    _mm256_storeu_si256(tmp[1].as_mut_ptr().cast(), cur_d);
                    _mm256_storeu_si256(tmp[2].as_mut_ptr().cast(), cur_i);
                    for state in 0..3 {
                        let s = Offset16(tmp[state][width - 1]).read(base);
                        best.exit_scores[state] = best.exit_scores[state].max(s);
                    }
                }
            }
            (older_h, older_d, older_i) = (prev_h, prev_d, prev_i);
            (prev_h, prev_d, prev_i) = (cur_h, cur_d, cur_i);
            prev_lower = lower;
            wave += 1;
        }
        let filled = wave - first;
        if filled > 0 {
            let store_wave = |buf: *mut i16, vals: [__m256i; 3], w: usize| {
                for (state, val) in vals.into_iter().enumerate() {
                    let plane = buf.add(state * stride + WAVE_PAD);
                    _mm256_storeu_si256(plane.cast(), val);
                    *plane.sub(1) = zero;
                    *plane.add(w) = zero;
                }
            };
            let (r0_lo, r0_hi) = rows(wave as i64 - 2);
            let (r1_lo, r1_hi) = rows(wave as i64 - 1);
            let w0 = (r0_hi - r0_lo + 1) as usize;
            let w1 = (r1_hi - r1_lo + 1) as usize;
            store_wave(buffers[filled % 3], [older_h, older_d, older_i], w0);
            store_wave(buffers[(filled + 1) % 3], [prev_h, prev_d, prev_i], w1);
            *ranges.0 = Some(WaveRange {
                start: r0_lo as usize,
                end: r0_hi as usize,
            });
            *ranges.1 = Some(WaveRange {
                start: r1_lo as usize,
                end: r1_hi as usize,
            });
        }
        filled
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

/// Fills all 16-lane blocks of `start..=end` in one loop, the last block overlapping finished
/// cells, synthesizing `above` by shifting the `left` cells of the block before.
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
        // Lane 15 of the block before a row is the cell above it. Before `start` that block
        // lies in the padding of the plane, whose last element is the spare cell.
        let before = |row: usize| {
            let p0 = _mm256_loadu_si256(span.previous[0].wrapping_add(row).wrapping_sub(16).cast());
            let p1 = if READ_H {
                p0
            } else {
                _mm256_loadu_si256(span.previous[1].wrapping_add(row).wrapping_sub(16).cast())
            };
            let p2 = _mm256_loadu_si256(span.previous[2].wrapping_add(row).wrapping_sub(16).cast());
            [p0, p1, p2]
        };
        let mut previous_left = before(start);
        let mut row = start;
        loop {
            let left = span
                .previous
                .map(|plane| _mm256_loadu_si256(plane.wrapping_add(row).cast()));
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
            if row == last_block {
                break;
            }
            row += 16;
            if row > last_block {
                row = last_block;
                previous_left = before(row);
            } else {
                previous_left = left;
            }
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
    v_threshold: __m256i,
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
        let (states, matched_best) = if TRACEBACK && STORE_H {
            let older = if READ_H {
                [load(span.older[0]), left[0], left[0]]
            } else {
                span.older.map(load)
            };
            gotoh_states::<READ_H>(span, substitution, older, left, above)
        } else if TRACEBACK {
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
            let higher = _mm256_cmpgt_epi16(matched_best, stats.v_threshold);
            if _mm256_movemask_epi8(higher) != 0 {
                stats.threshold = horizontal_max(matched_best) as i16;
                stats.v_threshold = _mm256_set1_epi16(stats.threshold);
                let winners = _mm256_cmpeq_epi16(matched_best, stats.v_threshold);
                let lane = _mm256_movemask_epi8(winners).trailing_zeros() / 2;
                stats.match_row = Some(row + lane as usize);
            }
        } else if BEST {
            stats.wave_best = _mm256_max_epi16(stats.wave_best, matched_best);
        }
    }
}

/// Packs 6 independent Gotoh-H traceback flag bits per lane without `blendv`.
#[allow(clippy::too_many_arguments)]
#[target_feature(enable = "avx2")]
#[inline]
unsafe fn pack_gotoh_flags(
    matched: __m256i,
    deleted: __m256i,
    inserted: __m256i,
    md: __m256i,
    h: __m256i,
    floor: __m256i,
    d_open: __m256i,
    d_ext: __m256i,
    i_open: __m256i,
    i_ext: __m256i,
) -> __m256i {
    let f0 = _mm256_and_si256(_mm256_cmpgt_epi16(deleted, matched), _mm256_set1_epi16(1));
    let f1 = _mm256_and_si256(_mm256_cmpgt_epi16(inserted, md), _mm256_set1_epi16(2));
    let f2 = _mm256_and_si256(_mm256_cmpeq_epi16(h, floor), _mm256_set1_epi16(4));
    let f3 = _mm256_and_si256(_mm256_cmpgt_epi16(d_ext, d_open), _mm256_set1_epi16(8));
    let f4 = _mm256_and_si256(_mm256_cmpgt_epi16(d_open, d_ext), _mm256_set1_epi16(16));
    let f5 = _mm256_and_si256(_mm256_cmpgt_epi16(i_ext, i_open), _mm256_set1_epi16(32));
    _mm256_or_si256(
        _mm256_or_si256(_mm256_or_si256(f0, f1), _mm256_or_si256(f2, f3)),
        _mm256_or_si256(f4, f5),
    )
}

/// Gotoh-H traced recurrence: stores `[H, D, I]` and 6 bitflags for bit-identical traceback.
#[inline(always)]
unsafe fn gotoh_states<const READ_H: bool>(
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
        let m_raw = _mm256_adds_epi16(diagonal, substitution);
        let matched = _mm256_max_epi16(m_raw, floor);
        let (left_h, above_h) = if READ_H {
            (left_m, above_m)
        } else {
            (
                _mm256_max_epi16(_mm256_max_epi16(left_m, left_d), left_i),
                _mm256_max_epi16(_mm256_max_epi16(above_m, above_d), above_i),
            )
        };
        let d_open = _mm256_adds_epi16(left_h, open);
        let d_ext = _mm256_adds_epi16(left_d, extend);
        let d_raw = _mm256_max_epi16(d_open, d_ext);
        let deleted = _mm256_max_epi16(d_raw, floor);
        let i_open = _mm256_adds_epi16(above_h, open);
        let i_ext = _mm256_adds_epi16(above_i, extend);
        let i_raw = _mm256_max_epi16(i_open, i_ext);
        let inserted = _mm256_max_epi16(i_raw, floor);
        let md = _mm256_max_epi16(matched, deleted);
        let h = _mm256_max_epi16(md, inserted);
        let trace = pack_gotoh_flags(
            matched, deleted, inserted, md, h, floor, d_open, d_ext, i_open, i_ext,
        );
        (
            BlockStates {
                raw: [m_raw, d_raw, i_raw],
                scores: [h, deleted, inserted],
                trace,
            },
            matched,
        )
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
