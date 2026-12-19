//! The AVX2 recurrence of the rebased i16 planes: sixteen cells of one wave per block.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::AlignmentConfig;
use super::geometry::{BestCell, GOTOH_D_WIN, GOTOH_I_WIN, START, WaveRange, wave_range};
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
        let vectors = match rebase.vectors {
            Some(v) => v,
            None => {
                let v = ScoreVectors {
                    floor: _mm256_set1_epi16(zero_offset(base)),
                    gap_open: _mm256_set1_epi16(gap_open_score as i16),
                    gap_extend: _mm256_set1_epi16(config.gap_extend_score as i16),
                    match_score: _mm256_set1_epi16(config.match_score as i16),
                    mismatch_score: _mm256_set1_epi16(config.mismatch_score as i16),
                };
                rebase.vectors = Some(v);
                v
            }
        };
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
            match_row: None,
        };
        if read_h && store_h {
            dispatch_blocks::<TRACEBACK, BEST, true, true>(&span, start, end, &mut stats, rebase);
        } else if store_h {
            dispatch_blocks::<TRACEBACK, BEST, false, true>(&span, start, end, &mut stats, rebase);
        } else {
            dispatch_blocks::<TRACEBACK, BEST, false, false>(&span, start, end, &mut stats, rebase);
        }
        if BEST && !TRACEBACK && store_h {
            if let Some(row) = stats.match_row {
                best.consider_match(row, wave - row, base + i32::from(stats.threshold));
            }
        } else if BEST {
            let reached = _mm256_cmpgt_epi16(stats.wave_best, _mm256_set1_epi16(threshold));
            if _mm256_movemask_epi8(reached) != 0 {
                let best_offset = horizontal_max(stats.wave_best);
                if TRACEBACK && store_h {
                    scan_gotoh_best(
                        span.current[0],
                        span.trace,
                        start,
                        end,
                        wave,
                        base,
                        best_offset,
                        best,
                    );
                } else {
                    scan_wave_best(span.current[0], start, end, wave, base, best_offset, best);
                }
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
            if BEST && !TRACEBACK && gotoh {
                if let Some(row) = stats.match_row {
                    best.consider_match(row, wave - row, base + i32::from(stats.threshold));
                }
                if upper == query_len {
                    for state in 0..3 {
                        let cell = *span.current[state].wrapping_add(end);
                        let score = Offset16(cell).read(base);
                        best.exit_scores[state] = best.exit_scores[state].max(score);
                    }
                }
            } else if BEST {
                let reached = _mm256_cmpgt_epi16(stats.wave_best, _mm256_set1_epi16(threshold));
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
        let mask_wide = _mm256_cmpgt_epi16(_mm256_set1_epi16((b + 1) as i16), lanes);
        let mask_thin = _mm256_cmpgt_epi16(_mm256_set1_epi16(b as i16), lanes);
        let om = _mm256_cmpgt_epi16(_mm256_set1_epi16(o_w as i16), lanes);
        let pm = _mm256_cmpgt_epi16(_mm256_set1_epi16(p_w as i16), lanes);
        let mut older_h = load_masked_plane(buffers[0], 0, stride, floor, om);
        let mut older_d = load_masked_plane(buffers[0], 1, stride, floor, om);
        let mut older_i = load_masked_plane(buffers[0], 2, stride, floor, om);
        let mut prev_h = load_masked_plane(buffers[1], 0, stride, floor, pm);
        let mut prev_d = load_masked_plane(buffers[1], 1, stride, floor, pm);
        let mut prev_i = load_masked_plane(buffers[1], 2, stride, floor, pm);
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
                let trace =
                    pack_gotoh_flags(matched, deleted, inserted, md, d_open, d_ext, i_open, i_ext);
                let packed = _mm_abs_epi8(_mm_packs_epi16(
                    _mm256_castsi256_si128(trace),
                    _mm256_extracti128_si256::<1>(trace),
                ));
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
            let (r0_lo, r0_hi) = rows(wave as i64 - 2);
            let (r1_lo, r1_hi) = rows(wave as i64 - 1);
            let w0 = (r0_hi - r0_lo + 1) as usize;
            let w1 = (r1_hi - r1_lo + 1) as usize;
            store_narrow_wave(
                buffers[filled % 3],
                [older_h, older_d, older_i],
                stride,
                w0,
                zero,
            );
            store_narrow_wave(
                buffers[(filled + 1) % 3],
                [prev_h, prev_d, prev_i],
                stride,
                w1,
                zero,
            );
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
unsafe fn load_masked_plane(
    buf: *mut i16,
    plane: usize,
    stride: usize,
    floor: __m256i,
    mask: __m256i,
) -> __m256i {
    unsafe {
        _mm256_blendv_epi8(
            floor,
            _mm256_loadu_si256(buf.add(plane * stride + WAVE_PAD).cast()),
            mask,
        )
    }
}

#[inline(always)]
unsafe fn store_narrow_wave(
    buf: *mut i16,
    vals: [__m256i; 3],
    stride: usize,
    width: usize,
    zero: i16,
) {
    unsafe {
        for (state, val) in vals.into_iter().enumerate() {
            let plane = buf.add(state * stride + WAVE_PAD);
            _mm256_storeu_si256(plane.cast(), val);
            *plane.sub(1) = zero;
            *plane.add(width) = zero;
        }
    }
}

/// Computes the required row range of `wave` under exact dynamic alive-cell pruning.
/// Pads narrow active windows to 16 cells inside the vectorizable envelope when possible.
#[inline(always)]
pub(super) fn prune_req(
    band: WaveRange,
    older_alive: Option<WaveRange>,
    prev_alive: Option<WaveRange>,
    older_range: Option<WaveRange>,
    prev_range: Option<WaveRange>,
    wave: usize,
    (m, n, min_pairs): (usize, usize, i64),
) -> Option<WaveRange> {
    let mut lo = usize::MAX;
    let mut hi = 0usize;
    let mut any = false;
    let mut include = |a: usize, b: usize| {
        if a <= b {
            lo = lo.min(a);
            hi = hi.max(b);
            any = true;
        }
    };
    if let Some(o) = older_alive {
        include(o.start.saturating_add(1), o.end.saturating_add(1));
    }
    if let Some(p) = prev_alive {
        include(p.start, p.end.saturating_add(1));
    }
    let fresh_lo = (wave as i64 + min_pairs - 1 - n as i64).max(0);
    let fresh_hi = m as i64 + 1 - min_pairs;
    if fresh_lo <= fresh_hi {
        include(fresh_lo as usize, fresh_hi as usize);
    }
    if !any {
        return None;
    }
    let need_lo = lo.max(band.start);
    let need_hi = hi.min(band.end);
    if need_lo > need_hi {
        return None;
    }
    if need_hi - need_lo + 1 >= 16 || band.width() < 16 {
        return Some(WaveRange {
            start: need_lo,
            end: need_hi,
        });
    }
    let (mut lim_lo, mut lim_hi) = (band.start, band.end);
    if let (Some(o), Some(p)) = (older_range, prev_range) {
        let vlo = o
            .start
            .saturating_add(1)
            .max(p.start)
            .max(band.start)
            .max(1);
        let vhi = o
            .end
            .saturating_add(1)
            .min(p.end.saturating_add(1))
            .min(band.end)
            .min(wave.saturating_sub(1));
        if vlo <= need_lo && need_hi <= vhi && vhi - vlo + 1 >= 16 {
            (lim_lo, lim_hi) = (vlo, vhi);
        }
    }
    let slack = 16 - (need_hi - need_lo + 1);
    let mut rlo = need_lo.saturating_sub(slack / 2).max(lim_lo);
    let rhi = (rlo + 15).min(lim_hi);
    rlo = rhi.saturating_sub(15).max(lim_lo);
    Some(WaveRange {
        start: rlo,
        end: rhi,
    })
}

/// Trims dead outer cells (`H + a * min(m - i, n - j) < target`) from a computed Gotoh-H wave.
#[inline(always)]
pub(super) fn trim_alive(
    range: WaveRange,
    h_plane: *const i16,
    wave: usize,
    base: i32,
    (m, n, match_s, target): (usize, usize, i64, i64),
) -> Option<WaveRange> {
    let alive = |row: usize| -> bool {
        let rem = (m - row).min(n - (wave - row)) as i64;
        // SAFETY: `row` lies in `range.start..=range.end`, within the plane's wave cells.
        let val = unsafe { *h_plane.add(row - range.start) };
        i64::from(base + i32::from(val)) + rem.saturating_mul(match_s) >= target
    };
    let mut lo = range.start;
    while lo <= range.end && !alive(lo) {
        lo += 1;
    }
    if lo > range.end {
        return None;
    }
    let mut hi = range.end;
    while hi > lo && !alive(hi) {
        hi -= 1;
    }
    Some(WaveRange { start: lo, end: hi })
}

/// Hoisted AVX2 Gotoh-H traced loop with exact dynamic alive-range pruning and early exit.
/// Runs while waves stay vectorizable within `safe` rebase-free waves; returns `(filled, done)`.
#[allow(clippy::too_many_arguments)]
#[inline(always)]
pub(super) unsafe fn fill_pruned(
    query: &[u8],
    contig: &[u8],
    config: AlignmentConfig,
    stride: usize,
    (first, last): (usize, usize),
    ranges: (&mut Option<WaveRange>, &mut Option<WaveRange>),
    alives: (&mut Option<WaveRange>, &mut Option<WaveRange>),
    traced: TracedWaves<'_>,
    starts: &mut Vec<u32>,
    best: &mut BestCell,
    base: i32,
    floor_score: i32,
) -> (usize, bool) {
    let (m, n, match_s) = (query.len(), contig.len(), i64::from(config.match_score));
    let TracedWaves {
        buffers: [mut older, mut previous, mut current],
        cells,
        offsets,
        traced: used,
        ..
    } = traced;
    let (mut o_range, mut p_range) = (*ranges.0, *ranges.1);
    let (mut o_alive, mut p_alive) = (*alives.0, *alives.1);
    let zero = zero_offset(base);
    let gap_open_score = config.gap_open();
    let mut wave = first;
    let mut done = false;
    unsafe {
        let span_vectors = ScoreVectors {
            floor: _mm256_set1_epi16(zero),
            gap_open: _mm256_set1_epi16(gap_open_score as i16),
            gap_extend: _mm256_set1_epi16(config.gap_extend_score as i16),
            match_score: _mm256_set1_epi16(config.match_score as i16),
            mismatch_score: _mm256_set1_epi16(config.mismatch_score as i16),
        };
        let mut target = i64::from(floor_score.max(best.score));
        let mut min_pairs = if match_s == 2 {
            (target + 1) >> 1
        } else {
            (target + match_s - 1) / match_s
        };
        while wave <= last {
            let Some(band) = wave_range(m, n, config, wave) else {
                break;
            };
            let Some(req) = prune_req(
                band,
                o_alive,
                p_alive,
                o_range,
                p_range,
                wave,
                (m, n, min_pairs),
            ) else {
                let fresh_lo = (wave as i64 + min_pairs - 1 - n as i64).max(0);
                let fresh_hi = m as i64 + 1 - min_pairs;
                if o_alive.is_none() && p_alive.is_none() && fresh_lo > fresh_hi {
                    done = true;
                }
                break;
            };
            let (Some(or), Some(pr)) = (o_range, p_range) else {
                break;
            };
            let (start, end) = (req.start, req.end);
            let width = end - start + 1;
            if width < 16
                || start < 1
                || end >= wave
                || start <= or.start
                || end > or.end + 1
                || start < pr.start
                || end > pr.end + 1
                || WAVE_PAD + width >= stride
            {
                break;
            }
            for state in 0..3 {
                let plane = current.add(state * stride + WAVE_PAD);
                *plane.sub(1) = zero;
                *plane.add(width) = zero;
            }
            let wave_base = *used;
            offsets.push(wave_base);
            starts.push(start as u32);
            *used += width;
            let planes = |first: *mut i16, row: usize| {
                [0, 1, 2].map(|state| {
                    first
                        .wrapping_add(state * stride + WAVE_PAD)
                        .wrapping_sub(row)
                        .cast_const()
                })
            };
            let span = SpanPlanes {
                query: query.as_ptr().wrapping_sub(1),
                contig: contig.as_ptr().wrapping_add(n).wrapping_sub(wave),
                older: planes(older, or.start + 1),
                previous: planes(previous, pr.start),
                current: planes(current, start).map(<*const i16>::cast_mut),
                trace: cells.wrapping_add(wave_base).wrapping_sub(start),
                floor: span_vectors.floor,
                gap_open: span_vectors.gap_open,
                gap_extend: span_vectors.gap_extend,
                match_score: span_vectors.match_score,
                mismatch_score: span_vectors.mismatch_score,
            };
            let mut stats = SpanStats {
                wave_max: _mm256_set1_epi16(i16::MIN),
                wave_low: _mm256_set1_epi16(i16::MAX),
                wave_best: _mm256_set1_epi16(i16::MIN),
                threshold: 0,
                match_row: None,
            };
            fill_span_blocks::<true, true, true, true, false, false>(&span, start, end, &mut stats);
            let threshold = (best.score.max(1) - 1 - base)
                .clamp(i32::from(i16::MIN), i32::from(i16::MAX)) as i16;
            let reached = _mm256_cmpgt_epi16(stats.wave_best, _mm256_set1_epi16(threshold));
            if _mm256_movemask_epi8(reached) != 0 {
                let best_offset = horizontal_max(stats.wave_best);
                scan_wave_best(span.current[0], start, end, wave, base, best_offset, best);
                let new_target = i64::from(floor_score.max(best.score));
                if new_target != target {
                    target = new_target;
                    min_pairs = if match_s == 2 {
                        (target + 1) >> 1
                    } else {
                        (target + match_s - 1) / match_s
                    };
                }
            }
            let cur_alive = trim_alive(
                req,
                current.add(WAVE_PAD),
                wave,
                base,
                (m, n, match_s, target),
            );
            (older, previous, current) = (previous, current, older);
            (o_range, p_range) = (p_range, Some(req));
            (o_alive, p_alive) = (p_alive, cur_alive);
            wave += 1;
        }
    }
    (*ranges.0, *ranges.1) = (o_range, p_range);
    (*alives.0, *alives.1) = (o_alive, p_alive);
    (wave - first, done)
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

/// Evaluates one 16-lane Gotoh-H block with direct loads and zero-constant 5-bit packing.
/// Returns negative packed flags in `[-31, 0]` for branchless `packs_epi16 + abs_epi8`.
#[inline(always)]
unsafe fn gotoh_fast_block<const BEST: bool>(
    span: &SpanPlanes,
    row: usize,
    sub: __m256i,
    wave_best: &mut __m256i,
) -> __m256i {
    unsafe {
        let (floor, open, extend) = (span.floor, span.gap_open, span.gap_extend);
        let left_h = _mm256_loadu_si256(span.previous[0].wrapping_add(row).cast());
        let left_d = _mm256_loadu_si256(span.previous[1].wrapping_add(row).cast());
        let d_open = _mm256_adds_epi16(left_h, open);
        let d_ext = _mm256_adds_epi16(left_d, extend);
        let deleted = _mm256_max_epi16(d_open, d_ext);
        let mut trace = _mm256_cmpgt_epi16(d_open, d_ext);
        trace = _mm256_add_epi16(
            _mm256_add_epi16(trace, trace),
            _mm256_cmpgt_epi16(d_ext, d_open),
        );
        let above_h = _mm256_loadu_si256(span.previous[0].wrapping_add(row).wrapping_sub(1).cast());
        let above_i = _mm256_loadu_si256(span.previous[2].wrapping_add(row).wrapping_sub(1).cast());
        let i_open = _mm256_adds_epi16(above_h, open);
        let i_ext = _mm256_adds_epi16(above_i, extend);
        let inserted = _mm256_max_epi16(i_open, i_ext);
        trace = _mm256_add_epi16(
            _mm256_add_epi16(trace, trace),
            _mm256_cmpgt_epi16(i_ext, i_open),
        );
        let older_h = _mm256_loadu_si256(span.older[0].wrapping_add(row).cast());
        let matched = _mm256_max_epi16(_mm256_adds_epi16(older_h, sub), floor);
        let md = _mm256_max_epi16(matched, deleted);
        let h = _mm256_max_epi16(md, inserted);
        trace = _mm256_add_epi16(
            _mm256_add_epi16(trace, trace),
            _mm256_cmpgt_epi16(deleted, matched),
        );
        trace = _mm256_add_epi16(
            _mm256_add_epi16(trace, trace),
            _mm256_cmpgt_epi16(inserted, md),
        );
        _mm256_storeu_si256(span.current[0].wrapping_add(row).cast(), h);
        _mm256_storeu_si256(span.current[1].wrapping_add(row).cast(), deleted);
        _mm256_storeu_si256(span.current[2].wrapping_add(row).cast(), inserted);
        if BEST {
            *wave_best = _mm256_max_epi16(*wave_best, matched);
        }
        trace
    }
}

#[inline(always)]
unsafe fn gotoh_single_block<const BEST: bool>(
    span: &SpanPlanes,
    row: usize,
    wave_best: &mut __m256i,
) {
    unsafe {
        let qb = _mm_loadu_si128(span.query.wrapping_add(row).cast());
        let cb = _mm_loadu_si128(span.contig.wrapping_add(row).cast());
        let eq = _mm256_cvtepi8_epi16(_mm_cmpeq_epi8(qb, cb));
        let sub = _mm256_blendv_epi8(span.mismatch_score, span.match_score, eq);
        let tr = gotoh_fast_block::<BEST>(span, row, sub, wave_best);
        let packed = _mm_abs_epi8(_mm_packs_epi16(
            _mm256_castsi256_si128(tr),
            _mm256_extracti128_si256::<1>(tr),
        ));
        _mm_storeu_si128(span.trace.wrapping_add(row).cast(), packed);
    }
}

/// 2x-unrolled 32-cell Gotoh-H loop with 32-byte sequence compares, zero shuffles, zero spills.
#[inline(always)]
unsafe fn fill_gotoh_pairs<const BEST: bool>(
    span: &SpanPlanes,
    start: usize,
    end: usize,
    stats: &mut SpanStats,
) {
    unsafe {
        let mut wave_best = stats.wave_best;
        let mut row = start;
        while row + 32 <= end + 1 {
            let q32 = _mm256_loadu_si256(span.query.wrapping_add(row).cast());
            let c32 = _mm256_loadu_si256(span.contig.wrapping_add(row).cast());
            let eq32 = _mm256_cmpeq_epi8(q32, c32);
            let sub_a = _mm256_blendv_epi8(
                span.mismatch_score,
                span.match_score,
                _mm256_cvtepi8_epi16(_mm256_castsi256_si128(eq32)),
            );
            let trace_a = gotoh_fast_block::<BEST>(span, row, sub_a, &mut wave_best);
            let sub_b = _mm256_blendv_epi8(
                span.mismatch_score,
                span.match_score,
                _mm256_cvtepi8_epi16(_mm256_extracti128_si256::<1>(eq32)),
            );
            let trace_b = gotoh_fast_block::<BEST>(span, row + 16, sub_b, &mut wave_best);
            let packed = _mm256_permute4x64_epi64::<0xD8>(_mm256_abs_epi8(_mm256_packs_epi16(
                trace_a, trace_b,
            )));
            _mm256_storeu_si256(span.trace.wrapping_add(row).cast(), packed);
            row += 32;
        }
        if row + 16 <= end + 1 {
            gotoh_single_block::<BEST>(span, row, &mut wave_best);
            row += 16;
        }
        if row <= end {
            gotoh_single_block::<BEST>(span, end + 1 - 16, &mut wave_best);
        }
        stats.wave_best = wave_best;
    }
}

/// Fills all 16-lane blocks of `start..=end` in one loop, the last block overlapping finished
/// cells, loading `above` directly from `previous[row - 1 .. row + 15]`.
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
        if TRACEBACK && READ_H && STORE_H && !CHECK_LOW && !TRACK_MAX {
            fill_gotoh_pairs::<BEST>(span, start, end, stats);
            return;
        }
        let last_block = end + 1 - 16;
        let mut row = start;
        loop {
            let left = [
                _mm256_loadu_si256(span.previous[0].wrapping_add(row).cast()),
                _mm256_loadu_si256(span.previous[1].wrapping_add(row).cast()),
                _mm256_loadu_si256(span.previous[2].wrapping_add(row).cast()),
            ];
            let above = [
                _mm256_loadu_si256(span.previous[0].wrapping_add(row).wrapping_sub(1).cast()),
                if READ_H {
                    left[1]
                } else {
                    _mm256_loadu_si256(span.previous[1].wrapping_add(row).wrapping_sub(1).cast())
                },
                _mm256_loadu_si256(span.previous[2].wrapping_add(row).wrapping_sub(1).cast()),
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
        let load0 = _mm256_loadu_si256(span.older[0].wrapping_add(row).cast());
        let (states, matched_best) = if TRACEBACK && STORE_H {
            let older = if READ_H {
                [load0, left[0], left[0]]
            } else {
                [
                    load0,
                    _mm256_loadu_si256(span.older[1].wrapping_add(row).cast()),
                    _mm256_loadu_si256(span.older[2].wrapping_add(row).cast()),
                ]
            };
            gotoh_states::<READ_H>(span, substitution, older, left, above)
        } else if TRACEBACK {
            let older = [
                load0,
                _mm256_loadu_si256(span.older[1].wrapping_add(row).cast()),
                _mm256_loadu_si256(span.older[2].wrapping_add(row).cast()),
            ];
            let s = traced_states(span, substitution, older, left, above);
            let m = s.scores[0];
            (s, m)
        } else {
            let older = if READ_H {
                [load0, left[0], left[0]]
            } else {
                [
                    load0,
                    _mm256_loadu_si256(span.older[1].wrapping_add(row).cast()),
                    _mm256_loadu_si256(span.older[2].wrapping_add(row).cast()),
                ]
            };
            plain_states::<READ_H, STORE_H>(span, substitution, older, left, above)
        };
        for (plane, scores) in span.current.iter().zip(states.scores) {
            _mm256_storeu_si256(plane.wrapping_add(row).cast(), scores);
        }
        if TRACEBACK {
            let trace = if STORE_H {
                _mm_abs_epi8(_mm_packs_epi16(
                    _mm256_castsi256_si128(states.trace),
                    _mm256_extracti128_si256::<1>(states.trace),
                ))
            } else {
                _mm_packus_epi16(
                    _mm256_castsi256_si128(states.trace),
                    _mm256_extracti128_si256::<1>(states.trace),
                )
            };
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
        if BEST && !TRACEBACK && STORE_H {
            // Score-only Gotoh-H has no trace flags; keep first match row inline on rare updates.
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

/// Packs 5 Gotoh-H traceback flag bits per lane as negative sums `[-31, 0]` with zero constants.
#[allow(clippy::too_many_arguments)]
#[target_feature(enable = "avx2")]
#[inline]
unsafe fn pack_gotoh_flags(
    matched: __m256i,
    deleted: __m256i,
    inserted: __m256i,
    md: __m256i,
    d_open: __m256i,
    d_ext: __m256i,
    i_open: __m256i,
    i_ext: __m256i,
) -> __m256i {
    let mut t = _mm256_cmpgt_epi16(d_open, d_ext);
    t = _mm256_add_epi16(_mm256_add_epi16(t, t), _mm256_cmpgt_epi16(d_ext, d_open));
    t = _mm256_add_epi16(_mm256_add_epi16(t, t), _mm256_cmpgt_epi16(i_ext, i_open));
    t = _mm256_add_epi16(_mm256_add_epi16(t, t), _mm256_cmpgt_epi16(deleted, matched));
    _mm256_add_epi16(_mm256_add_epi16(t, t), _mm256_cmpgt_epi16(inserted, md))
}

/// Gotoh-H traced recurrence: stores `[H, D, I]` and 5 negative-packed bitflags with zero spills.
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
        let mut trace = _mm256_cmpgt_epi16(d_open, d_ext);
        trace = _mm256_add_epi16(
            _mm256_add_epi16(trace, trace),
            _mm256_cmpgt_epi16(d_ext, d_open),
        );
        let i_open = _mm256_adds_epi16(above_h, open);
        let i_ext = _mm256_adds_epi16(above_i, extend);
        let i_raw = _mm256_max_epi16(i_open, i_ext);
        let inserted = _mm256_max_epi16(i_raw, floor);
        trace = _mm256_add_epi16(
            _mm256_add_epi16(trace, trace),
            _mm256_cmpgt_epi16(i_ext, i_open),
        );
        let diagonal = if READ_H {
            older_m
        } else {
            _mm256_max_epi16(_mm256_max_epi16(older_m, older_d), older_i)
        };
        let m_raw = _mm256_adds_epi16(diagonal, substitution);
        let matched = _mm256_max_epi16(m_raw, floor);
        let md = _mm256_max_epi16(matched, deleted);
        let h = _mm256_max_epi16(md, inserted);
        trace = _mm256_add_epi16(
            _mm256_add_epi16(trace, trace),
            _mm256_cmpgt_epi16(deleted, matched),
        );
        trace = _mm256_add_epi16(
            _mm256_add_epi16(trace, trace),
            _mm256_cmpgt_epi16(inserted, md),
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
            scores: [
                _mm256_max_epi16(matched, floor),
                _mm256_max_epi16(deleted, floor),
                _mm256_max_epi16(inserted, floor),
            ],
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
        let mut scores = [
            _mm256_max_epi16(matched, floor),
            _mm256_max_epi16(deleted, floor),
            _mm256_max_epi16(inserted, floor),
        ];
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

/// Finds the earliest row in `start..=end` with `H == best_offset` and `M == H` via Gotoh flags.
#[allow(clippy::too_many_arguments)]
#[target_feature(enable = "avx2")]
#[inline]
unsafe fn scan_gotoh_best(
    plane0: *const i16,
    trace: *const u8,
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
        // SAFETY: `row..row + 16` lies inside `start..=end`, all stored in `plane0` and `trace`.
        let values = unsafe { _mm256_loadu_si256(plane0.wrapping_add(row).cast()) };
        let mut mask = _mm256_movemask_epi8(_mm256_cmpeq_epi16(values, target)) as u32;
        while mask != 0 {
            let lane = (mask.trailing_zeros() >> 1) as usize;
            let r = row + lane;
            // SAFETY: `r` lies inside `start..=end`.
            if unsafe { *trace.wrapping_add(r) } & (GOTOH_D_WIN | GOTOH_I_WIN) == 0 {
                best.consider_match(r, wave - r, score);
                return;
            }
            mask &= !(3u32 << (lane * 2));
        }
        row += 16;
    }
    while row <= end {
        // SAFETY: `row <= end` lies inside `start..=end`.
        if unsafe { *plane0.wrapping_add(row) } == best_offset as i16
            && unsafe { *trace.wrapping_add(row) } & (GOTOH_D_WIN | GOTOH_I_WIN) == 0
        {
            best.consider_match(row, wave - row, score);
            return;
        }
        row += 1;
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
