//! The pass driver: picks the score width, plans how a pass keeps its traceback, and runs it.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

// A pass keeps its traceback resident, or in chunks of at most `max_cells` cells that are
// filled again from checkpoints.

use super::fill::{Pass, RebaseViolation, ScoreWidth, gotoh_trace};
use super::geometry::{
    BestCell, WaveCarry, WaveRange, band_shape, narrow_band, wave_bounds, wave_range,
};
use super::rebased::rebased_local_scores;
#[cfg(test)]
use super::rebased::{TEST_HOOKS, update_hooks};
use super::waves::{WAVE_PAD, prepare_wave};
use super::{AlignmentConfig, AlignmentWorkspace, RawAlignment};
use crate::align::AlignmentError;

/// Increasing rows of an anti-diagonal visit decreasing contig columns.
fn fold_reversed<'a>(
    query: &'a [u8],
    contig: &[u8],
    output: &'a mut Vec<u8>,
    vector: bool,
    query_clean: bool,
) -> (&'a [u8], &'a [u8]) {
    if (query_clean || crate::align::known_bases(query)) && crate::align::known_bases(contig) {
        super::reverse_into::<false>(contig, output, vector);
        (query, output)
    } else {
        super::wfa::fold_ordered::<false, true>(query, contig, output, vector);
        output.split_at(query.len())
    }
}

/// Complements `contig` in forward order, matching the reversed reverse-complement in one pass.
fn fold_complement<'a>(
    query: &'a [u8],
    contig: &[u8],
    output: &'a mut Vec<u8>,
    vector: bool,
    query_clean: bool,
) -> (&'a [u8], &'a [u8]) {
    if (query_clean || crate::align::known_bases(query)) && crate::align::known_bases(contig) {
        super::complement_known_into(contig, output, vector);
        (query, output)
    } else {
        super::wfa::fold_complement(query, contig, output, vector);
        output.split_at(query.len())
    }
}

/// Reverses the query while leaving the contig in forward order, matching `(rev(q), rev(c))`.
fn fold_backwards<'a>(
    query: &[u8],
    contig: &'a [u8],
    output: &'a mut Vec<u8>,
    vector: bool,
) -> (&'a [u8], &'a [u8]) {
    if crate::align::known_bases(query) && crate::align::known_bases(contig) {
        super::reverse_into::<false>(query, output, vector);
        (output, contig)
    } else {
        super::wfa::fold_ordered::<true, false>(query, contig, output, vector);
        output.split_at(query.len())
    }
}

/// Vector passes above `max_cells` fill all waves once without traceback, then fill each chunk
/// of this many cells again for the traceback. That is faster than filling the chunks with
/// traceback twice; passes within `max_cells` keep their traceback resident in one pass.
const FINE_CHECKPOINT_CELLS: usize = 65_536;

/// Why a pass ended without an alignment: its i16 offsets met a value they cannot hold, or it
/// failed.
enum PassStop {
    Rebase,
    Failed(AlignmentError),
}

impl From<AlignmentError> for PassStop {
    fn from(error: AlignmentError) -> Self {
        Self::Failed(error)
    }
}

impl From<RebaseViolation> for PassStop {
    fn from(_: RebaseViolation) -> Self {
        Self::Rebase
    }
}

/// How a pass keeps its traceback: the waves of every chunk, and whether the chunks are filled
/// first without traceback.
struct PassLayout {
    stride: usize,
    /// The cells of the band, which a resident pass keeps one traceback cell each of.
    cells: usize,
    checkpointed: bool,
    score_first: bool,
    checkpoint_limit: usize,
}

impl AlignmentWorkspace {
    /// The best local alignment of `query` and `contig` (already on the right strand), in the
    /// positions of both slices.
    #[cfg(test)]
    pub(super) fn align_raw(
        &mut self,
        query: &[u8],
        contig: &[u8],
        config: AlignmentConfig,
    ) -> Result<RawAlignment, AlignmentError> {
        self.align_raw_clean(query, contig, config, false)
    }

    /// As `align_raw`, skipping `known_bases(query)` when `query_clean` is already verified.
    #[cfg(test)]
    pub(super) fn align_raw_clean(
        &mut self,
        query: &[u8],
        contig: &[u8],
        config: AlignmentConfig,
        query_clean: bool,
    ) -> Result<RawAlignment, AlignmentError> {
        self.fold_align(query, contig, config, query_clean, false, None)
    }

    /// Reverse-strand DP without double-reversing `contig`: complements in forward order directly.
    #[cfg(test)]
    pub(super) fn align_raw_reverse(
        &mut self,
        query: &[u8],
        contig: &[u8],
        config: AlignmentConfig,
        query_clean: bool,
    ) -> Result<RawAlignment, AlignmentError> {
        self.fold_align(query, contig, config, query_clean, true, None)
    }

    /// Exact narrow-band DP using a fast constructive lower bound inside `config`'s band.
    pub(super) fn align_narrow(
        &mut self,
        query: &[u8],
        contig: &[u8],
        config: AlignmentConfig,
        query_clean: bool,
        reverse: bool,
        guide: &[(usize, usize)],
    ) -> Result<RawAlignment, AlignmentError> {
        self.fold_align(query, contig, config, query_clean, reverse, Some(guide))
    }

    fn fold_align(
        &mut self,
        query: &[u8],
        contig: &[u8],
        config: AlignmentConfig,
        query_clean: bool,
        reverse: bool,
        guide: Option<&[(usize, usize)]>,
    ) -> Result<RawAlignment, AlignmentError> {
        let mut folded = std::mem::take(&mut self.folded);
        let vector = self.backend.vector();
        let (query, contig) = if reverse {
            fold_complement(query, contig, &mut folded, vector, query_clean)
        } else {
            fold_reversed(query, contig, &mut folded, vector, query_clean)
        };
        let result = match guide {
            Some(guide) => self.align_narrow_prepared(query, contig, config, guide),
            None => self.align_prepared(query, contig, config),
        };
        self.folded = folded;
        result
    }

    /// Exact narrow-band DP on folded inputs with reversed `contig`.
    pub(super) fn align_narrow_prepared(
        &mut self,
        query: &[u8],
        contig: &[u8],
        config: AlignmentConfig,
        guide: &[(usize, usize)],
    ) -> Result<RawAlignment, AlignmentError> {
        self.align_narrow_with(query, contig, config, guide, None)
    }

    /// Exact narrow-band DP on folded inputs with reversed `contig`, reusing a precomputed witness.
    pub(super) fn align_narrow_with(
        &mut self,
        query: &[u8],
        contig: &[u8],
        config: AlignmentConfig,
        guide: &[(usize, usize)],
        known_bound: Option<i32>,
    ) -> Result<RawAlignment, AlignmentError> {
        // Validate original geometry first so all error returns match un-narrowed DP.
        config.validate()?;
        if query.is_empty() {
            return Err(AlignmentError::EmptyQuery);
        }
        if contig.is_empty() {
            return Err(AlignmentError::EmptyContig);
        }
        let (cells, max_wave) =
            band_shape(query.len(), contig.len(), config).ok_or(AlignmentError::LengthOverflow)?;
        if cells == 0 {
            return Err(AlignmentError::BandExcludesInput);
        }
        if cells > config.max_cells && max_wave > config.max_cells {
            return Err(AlignmentError::MatrixTooLarge {
                cells: max_wave,
                max_cells: config.max_cells,
            });
        }
        let (narrowed, floor) = if config.band_width > 8 && cells >= 4_096 {
            let bound = known_bound.unwrap_or_else(|| {
                witness_oriented::<true>(query, contig, config, guide, self.backend.vector())
            });
            let nb = narrow_band(query.len(), contig.len(), config, bound);
            let max_s = i64::from(config.match_score) * query.len().min(contig.len()) as i64;
            let deficit = max_s.saturating_sub(i64::from(bound));
            let step = i64::from(config.match_score) - i64::from(config.gap_extend_score);
            // Dynamic pruning pays off only when deficit is small enough to trim early waves.
            let prune_floor =
                if nb.band_width >= 16 && deficit <= step * 4 * i64::from(nb.band_width) {
                    bound
                } else {
                    0
                };
            (nb, prune_floor)
        } else {
            (config, 0)
        };
        self.align_prepared_floor(query, contig, narrowed, floor)
    }

    /// The inputs compare by byte equality and the contig is reversed.
    pub(super) fn align_prepared(
        &mut self,
        query: &[u8],
        contig: &[u8],
        config: AlignmentConfig,
    ) -> Result<RawAlignment, AlignmentError> {
        self.align_prepared_floor(query, contig, config, 0)
    }

    fn align_prepared_floor(
        &mut self,
        query: &[u8],
        contig: &[u8],
        config: AlignmentConfig,
        floor_score: i32,
    ) -> Result<RawAlignment, AlignmentError> {
        #[cfg(target_arch = "x86_64")]
        if self.backend.vector() {
            // SAFETY: `vector` is true only on hosts with AVX2.
            return unsafe { self.align_raw_avx2(query, contig, config, floor_score) };
        }
        // SAFETY: the scalar instantiation never calls AVX2 code.
        unsafe { self.align_waves::<false>(query, contig, config, floor_score) }
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    unsafe fn align_raw_avx2(
        &mut self,
        query: &[u8],
        contig: &[u8],
        config: AlignmentConfig,
        floor_score: i32,
    ) -> Result<RawAlignment, AlignmentError> {
        // SAFETY: this function enables AVX2 for the inlined wave driver.
        unsafe { self.align_waves::<true>(query, contig, config, floor_score) }
    }

    /// Fast upper bound (or exact banded max score + exit row) within `config`'s band.
    /// Uses 32-lane AVX2 `u8` striped SW when strictly below `barrier`, else exact banded DP.
    pub(super) fn flank_upper_bound(
        &mut self,
        query: &[u8],
        contig: &[u8],
        config: AlignmentConfig,
        barrier: i64,
        reversed: bool,
    ) -> Result<(i32, [i32; 3]), AlignmentError> {
        #[cfg(target_arch = "x86_64")]
        if self.backend.vector()
            && !query.is_empty()
            && !contig.is_empty()
            && query.len() <= 512
            && (1..=240).contains(&barrier)
            && config.validate().is_ok()
        {
            let m = i64::from(config.match_score);
            let x = -i64::from(config.mismatch_score);
            let o = -i64::from(config.gap_open_score);
            let e = -i64::from(config.gap_extend_score);
            let gap_first = o.saturating_add(e);
            if (1..=63).contains(&m)
                && (1..=63).contains(&x)
                && (0..=63).contains(&o)
                && (1..=63).contains(&e)
                && (1..=127).contains(&gap_first)
            {
                // SAFETY: `self.backend.vector()` verified AVX2 support at runtime.
                let unbanded = unsafe {
                    striped_u8_score(
                        query,
                        contig,
                        m as u8,
                        x as u8,
                        o as u8,
                        e as u8,
                        barrier as u8,
                    )
                };
                if i64::from(unbanded) < barrier {
                    let bound = i32::from(unbanded);
                    return Ok((bound, [bound; 3]));
                }
            }
        }
        #[cfg(target_arch = "x86_64")]
        if self.backend.vector() {
            // SAFETY: `vector` is true only on hosts with AVX2.
            return unsafe { self.score_only_avx2(query, contig, config, reversed) };
        }
        // SAFETY: the scalar instantiation never calls AVX2 code.
        unsafe { self.max_score_waves::<false>(query, contig, config, reversed) }
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    unsafe fn score_only_avx2(
        &mut self,
        query: &[u8],
        contig: &[u8],
        config: AlignmentConfig,
        reversed: bool,
    ) -> Result<(i32, [i32; 3]), AlignmentError> {
        // SAFETY: this function enables AVX2 for the inlined wave driver.
        unsafe { self.max_score_waves::<true>(query, contig, config, reversed) }
    }

    #[inline(always)]
    unsafe fn max_score_waves<const VECTOR: bool>(
        &mut self,
        query: &[u8],
        contig: &[u8],
        config: AlignmentConfig,
        reversed: bool,
    ) -> Result<(i32, [i32; 3]), AlignmentError> {
        config.validate()?;
        if query.is_empty() || contig.is_empty() {
            return Ok((0, [0; 3]));
        }
        let (_, max_wave_width) =
            band_shape(query.len(), contig.len(), config).ok_or(AlignmentError::LengthOverflow)?;
        if max_wave_width == 0 {
            return Ok((0, [0; 3]));
        }
        let stride = max_wave_width
            .checked_add(2 * WAVE_PAD)
            .ok_or(AlignmentError::LengthOverflow)?
            .next_multiple_of(32);
        let wave_scores = stride
            .checked_mul(3)
            .ok_or(AlignmentError::LengthOverflow)?;
        for wave in &mut self.waves {
            prepare_wave(wave, wave_scores);
        }
        let mut folded = std::mem::take(&mut self.folded);
        let (query, contig) = if reversed {
            fold_backwards(query, contig, &mut folded, VECTOR)
        } else {
            fold_reversed(query, contig, &mut folded, VECTOR, false)
        };
        let pass = Pass {
            query,
            contig,
            config,
            stride,
            plain_end: false,
            floor_score: 0,
        };
        let last_wave = query.len() + contig.len();
        let mut best = BestCell::default();
        let mut done = false;
        let run_rebased = VECTOR && rebased_local_scores(config);
        #[cfg(test)]
        let run_rebased = run_rebased && !TEST_HOOKS.get().force_i32;
        if run_rebased {
            let mut carry = WaveCarry::default();
            // SAFETY: forwarded from this function's contract.
            let res = unsafe {
                self.fill_waves_selected::<VECTOR, false, true>(
                    pass,
                    ScoreWidth::I16,
                    (0, last_wave),
                    &mut carry,
                    &mut best,
                )
            };
            if res.is_ok() {
                done = true;
            } else {
                best = BestCell::default();
            }
        }
        if !done {
            let mut carry = WaveCarry::default();
            // SAFETY: forwarded from this function's contract.
            let _ = unsafe {
                self.fill_waves_selected::<VECTOR, false, true>(
                    pass,
                    ScoreWidth::I32,
                    (0, last_wave),
                    &mut carry,
                    &mut best,
                )
            };
        }
        self.folded = folded;
        Ok((best.score.max(0), best.exit_scores))
    }
}

#[cfg(target_arch = "x86_64")]
#[inline(always)]
fn fold_u8_base(base: u8, unknown: u8) -> u8 {
    match base | 0x20 {
        b'a' => 1,
        b'c' => 2,
        b'g' => 3,
        b't' => 4,
        _ => unknown,
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
unsafe fn shift_left_byte(v: std::arch::x86_64::__m256i) -> std::arch::x86_64::__m256i {
    use std::arch::x86_64::*;
    let carry = _mm256_permute2x128_si256::<0x08>(v, _mm256_setzero_si256());
    _mm256_alignr_epi8::<15>(v, carry)
}

/// Exact unbanded affine-gap local alignment max score (saturating at 255, early exit at
/// `barrier`) via 32-lane AVX2 `u8` striped Smith-Waterman for `query.len() <= 512`.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
pub(super) unsafe fn striped_u8_score(
    query: &[u8],
    contig: &[u8],
    match_score: u8,
    mismatch_pen: u8,
    gap_open_pen: u8,
    gap_ext_pen: u8,
    barrier: u8,
) -> u8 {
    use std::arch::x86_64::*;

    const MAX_SEGS: usize = 16;
    debug_assert!(!query.is_empty() && query.len() <= MAX_SEGS * 32);

    let seg_len = query.len().div_ceil(32);
    let mut q_buf = [[0u8; 32]; MAX_SEGS];
    for (i, &b) in query.iter().enumerate() {
        let lane = i / seg_len;
        let seg = i % seg_len;
        q_buf[seg][lane] = fold_u8_base(b, 0);
    }

    let zero = _mm256_setzero_si256();
    let mut q_vec = [zero; MAX_SEGS];
    for seg in 0..seg_len {
        // SAFETY: `q_buf[seg]` is 32 initialized bytes.
        q_vec[seg] = unsafe { _mm256_loadu_si256(q_buf[seg].as_ptr().cast()) };
    }

    let v_match = _mm256_set1_epi8(match_score as i8);
    let v_mismatch = _mm256_set1_epi8(mismatch_pen as i8);
    let v_gap_open = _mm256_set1_epi8(gap_open_pen as i8);
    let v_gap_ext = _mm256_set1_epi8(gap_ext_pen as i8);
    let v_gap_first = _mm256_set1_epi8(gap_open_pen.saturating_add(gap_ext_pen) as i8);
    let v_barrier_m1 = _mm256_set1_epi8(barrier.saturating_sub(1) as i8);

    let mut h_a = [zero; MAX_SEGS];
    let mut h_b = [zero; MAX_SEGS];
    let mut e_arr = [zero; MAX_SEGS];
    let mut vmax = zero;
    let mut use_a_as_prev = true;

    for (col, &cb_raw) in contig.iter().enumerate() {
        let (h_prev, h_curr) = if use_a_as_prev {
            (&h_a, &mut h_b)
        } else {
            (&h_b, &mut h_a)
        };
        use_a_as_prev = !use_a_as_prev;

        let vc = _mm256_set1_epi8(fold_u8_base(cb_raw, 5) as i8);
        let mut h_diag = unsafe { shift_left_byte(h_prev[seg_len - 1]) };
        let mut f = zero;

        for seg in 0..seg_len {
            let eq = _mm256_cmpeq_epi8(q_vec[seg], vc);
            let h_m = _mm256_adds_epu8(h_diag, v_match);
            let h_x = _mm256_subs_epu8(h_diag, v_mismatch);
            let mut h = _mm256_blendv_epi8(h_x, h_m, eq);
            h = _mm256_max_epu8(h, e_arr[seg]);
            h = _mm256_max_epu8(h, f);
            vmax = _mm256_max_epu8(vmax, h);
            h_curr[seg] = h;

            let h_open = _mm256_subs_epu8(h, v_gap_first);
            e_arr[seg] = _mm256_max_epu8(_mm256_subs_epu8(e_arr[seg], v_gap_ext), h_open);
            f = _mm256_max_epu8(_mm256_subs_epu8(f, v_gap_ext), h_open);
            h_diag = h_prev[seg];
        }

        // Exact lazy-F vertical propagation across striped lanes.
        f = unsafe { shift_left_byte(f) };
        'lazy: for _ in 0..32 {
            for seg in 0..seg_len {
                let h_thresh = _mm256_subs_epu8(h_curr[seg], v_gap_open);
                let rem = _mm256_subs_epu8(f, h_thresh);
                if _mm256_testz_si256(rem, rem) != 0 {
                    break 'lazy;
                }
                let h = _mm256_max_epu8(h_curr[seg], f);
                h_curr[seg] = h;
                vmax = _mm256_max_epu8(vmax, h);
                e_arr[seg] = _mm256_max_epu8(e_arr[seg], _mm256_subs_epu8(h, v_gap_first));
                f = _mm256_subs_epu8(f, v_gap_ext);
            }
            f = unsafe { shift_left_byte(f) };
        }

        if (col & 15) == 15 {
            let over = _mm256_subs_epu8(vmax, v_barrier_m1);
            if _mm256_testz_si256(over, over) == 0 {
                return barrier;
            }
        }
    }

    let mut out = [0u8; 32];
    // SAFETY: `out` has 32 writable bytes.
    unsafe { _mm256_storeu_si256(out.as_mut_ptr().cast(), vmax) };
    out.into_iter().max().unwrap_or(0)
}

/// Constructive local alignment lower bound inside `config`'s band on folded `(query, contig_rev)`.
/// Walks monotone `guide` anchor points (with single gaps on diagonal shifts), or center diagonal.
#[cfg_attr(not(test), allow(dead_code))]
pub(super) fn witness_score(
    query: &[u8],
    contig: &[u8],
    config: AlignmentConfig,
    guide: &[(usize, usize)],
    vector: bool,
) -> i32 {
    witness_oriented::<true>(query, contig, config, guide, vector)
}

/// Constructive local alignment lower bound on folded `(query, contig)` (reversed when `REVERSED`).
pub(super) fn witness_oriented<const REVERSED: bool>(
    query: &[u8],
    contig: &[u8],
    config: AlignmentConfig,
    guide: &[(usize, usize)],
    vector: bool,
) -> i32 {
    let (m, n) = (query.len(), contig.len());
    let b = i64::from(config.band_width);
    let (Some(band_lo), Some(band_hi)) = (
        config.diagonal_offset.checked_sub(b),
        config.diagonal_offset.checked_add(b),
    ) else {
        return 0;
    };
    let in_band = |row: usize, col: usize| -> bool {
        row < m && col < n && (band_lo..=band_hi).contains(&(col as i64 - row as i64))
    };
    let (match_s, mismatch_s) = (
        i64::from(config.match_score),
        i64::from(config.mismatch_score),
    );
    let (open_s, ext_s) = (
        i64::from(config.gap_open_score),
        i64::from(config.gap_extend_score),
    );
    let mut cur = 0i64;
    let mut best = 0i64;
    let mut prev: Option<(usize, usize)> = None;
    let scan = |q0: usize, c0: usize, len: usize, cur: &mut i64, best: &mut i64| {
        if len > 0 {
            scan_segment::<REVERSED>(
                query,
                contig,
                (q0, c0, len),
                (match_s, mismatch_s),
                (cur, best),
                vector,
            );
        }
    };
    let at_c = |col: usize| if REVERSED { n - 1 - col } else { col };
    for &(row, col) in guide {
        if !in_band(row, col) {
            continue;
        }
        match prev {
            None => {
                let pre = row.min(col);
                scan(row - pre, col - pre, pre, &mut cur, &mut best);
                prev = Some((row, col));
            }
            Some((pr, pc)) if row >= pr && col >= pc => {
                let (dq, dc) = (row - pr, col - pc);
                let len = dq.min(dc);
                let gap = dq.abs_diff(dc);
                if gap == 0 {
                    scan(pr, pc, len, &mut cur, &mut best);
                } else {
                    // Pick the single-gap split point maximizing matching bases on both diagonals.
                    let (mut diff, mut best_diff, mut split) = (0i64, 0i64, 0usize);
                    let (r2, c2) = (row - len, col - len);
                    for t in 0..len {
                        let m1 = query[pr + t] == contig[at_c(pc + t)];
                        let m2 = query[r2 + t] == contig[at_c(c2 + t)];
                        diff += i64::from(m1) - i64::from(m2);
                        if diff > best_diff {
                            best_diff = diff;
                            split = t + 1;
                        }
                    }
                    scan(pr, pc, split, &mut cur, &mut best);
                    if cur > 0 {
                        cur = cur
                            .saturating_add(
                                open_s.saturating_add((gap as i64).saturating_mul(ext_s)),
                            )
                            .max(0);
                    }
                    scan(r2 + split, c2 + split, len - split, &mut cur, &mut best);
                }
                prev = Some((row, col));
            }
            _ => {}
        }
    }
    if let Some((pr, pc)) = prev {
        scan(pr, pc, (m - pr).min(n - pc), &mut cur, &mut best);
    } else {
        let (d_lo, d_hi) = (band_lo.max(-(m as i64)), band_hi.min(n as i64));
        if d_lo <= d_hi {
            let d = config.diagonal_offset.clamp(d_lo, d_hi);
            let (q0, c0) = ((-d).max(0) as usize, d.max(0) as usize);
            scan(q0, c0, (m - q0).min(n - c0), &mut cur, &mut best);
        }
    }
    best.min(i64::from(i32::MAX)) as i32
}

#[inline]
fn scan_segment<const REVERSED: bool>(
    query: &[u8],
    contig: &[u8],
    (q0, c0, len): (usize, usize, usize),
    scores: (i64, i64),
    state: (&mut i64, &mut i64),
    vector: bool,
) {
    #[cfg(target_arch = "x86_64")]
    if vector && len >= 32 {
        // SAFETY: `vector` verified AVX2 support at runtime.
        unsafe { scan_avx2::<REVERSED>(query, contig, (q0, c0, len), scores, state) };
        return;
    }
    #[cfg(not(target_arch = "x86_64"))]
    let _ = vector;
    scan_scalar::<REVERSED>(query, contig, (q0, c0, len), scores, state);
}

#[inline]
fn scan_scalar<const REVERSED: bool>(
    query: &[u8],
    contig: &[u8],
    (q0, c0, len): (usize, usize, usize),
    (match_s, mismatch_s): (i64, i64),
    (cur, best): (&mut i64, &mut i64),
) {
    let n = contig.len();
    for t in 0..len {
        let cb = if REVERSED {
            contig[n - 1 - (c0 + t)]
        } else {
            contig[c0 + t]
        };
        if query[q0 + t] == cb {
            *cur = cur.saturating_add(match_s);
            *best = (*best).max(*cur);
        } else {
            *cur = cur.saturating_add(mismatch_s).max(0);
        }
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn scan_avx2<const REVERSED: bool>(
    query: &[u8],
    contig: &[u8],
    (q0, c0, len): (usize, usize, usize),
    (match_s, mismatch_s): (i64, i64),
    (cur, best): (&mut i64, &mut i64),
) {
    use std::arch::x86_64::*;
    let n = contig.len();
    let qp = query.as_ptr();
    let cp = contig.as_ptr();
    let mut t = 0usize;
    let mut c = *cur;
    let mut b = *best;
    while t + 32 <= len {
        // SAFETY: `q0 + t + 32 <= query.len()` and `c0 + t + 32 <= n == contig.len()`.
        let (qv, cv) = unsafe {
            let cv = if REVERSED {
                super::reverse_block(_mm256_loadu_si256(cp.add(n - c0 - t - 32).cast()))
            } else {
                _mm256_loadu_si256(cp.add(c0 + t).cast())
            };
            (_mm256_loadu_si256(qp.add(q0 + t).cast()), cv)
        };
        let eq = _mm256_movemask_epi8(_mm256_cmpeq_epi8(qv, cv)) as u32;
        let (mut diff, mut prev) = (!eq, 0u32);
        while diff != 0 {
            let pos = diff.trailing_zeros();
            diff &= diff - 1;
            if pos > prev {
                c = c.saturating_add(match_s.saturating_mul(i64::from(pos - prev)));
                b = b.max(c);
            }
            c = c.saturating_add(mismatch_s).max(0);
            prev = pos + 1;
        }
        if prev < 32 {
            c = c.saturating_add(match_s.saturating_mul(i64::from(32 - prev)));
            b = b.max(c);
        }
        t += 32;
    }
    *cur = c;
    *best = b;
    if t < len {
        scan_scalar::<REVERSED>(
            query,
            contig,
            (q0 + t, c0 + t, len - t),
            (match_s, mismatch_s),
            (cur, best),
        );
    }
}

impl AlignmentWorkspace {
    /// Aligns with i16 offsets when a vector pass allows them. A pass that meets a value they
    /// cannot hold reruns with i32 scores, so the result is always that of the i32 kernel.
    /// Callers must enable AVX2 when VECTOR is true.
    #[inline(always)]
    unsafe fn align_waves<const VECTOR: bool>(
        &mut self,
        query: &[u8],
        contig: &[u8],
        config: AlignmentConfig,
        floor_score: i32,
    ) -> Result<RawAlignment, AlignmentError> {
        let mut result = Err(PassStop::Rebase);
        let run_rebased = VECTOR && rebased_local_scores(config);
        #[cfg(test)]
        let run_rebased = run_rebased && !TEST_HOOKS.get().force_i32;
        if run_rebased {
            // SAFETY: forwarded from this function's contract.
            result = unsafe {
                self.run_pass::<VECTOR>(query, contig, config, ScoreWidth::I16, floor_score)
            };
            #[cfg(test)]
            if matches!(result, Err(PassStop::Rebase)) {
                update_hooks(|hooks| hooks.reruns += 1);
            }
        }
        if matches!(result, Err(PassStop::Rebase)) {
            // SAFETY: forwarded from this function's contract.
            result = unsafe { self.run_pass::<VECTOR>(query, contig, config, ScoreWidth::I32, 0) };
        }
        let keep = self.resident_budget.max(super::DEFAULT_MAX_CELLS);
        if self.compact_cells.capacity() > keep {
            self.compact_cells.truncate(keep);
            self.compact_cells.shrink_to(keep);
        }
        match result {
            Ok(raw) => Ok(raw),
            Err(PassStop::Failed(error)) => Err(error),
            // i32 scores hold every value, so this pass cannot stop for a rebase.
            Err(PassStop::Rebase) => Err(AlignmentError::InvalidTraceback),
        }
    }

    /// Decides how a pass keeps its traceback and sizes the wave buffers.
    fn plan_pass<const VECTOR: bool>(
        &mut self,
        query: &[u8],
        contig: &[u8],
        config: AlignmentConfig,
    ) -> Result<PassLayout, AlignmentError> {
        config.validate()?;
        if query.is_empty() {
            return Err(AlignmentError::EmptyQuery);
        }
        if contig.is_empty() {
            return Err(AlignmentError::EmptyContig);
        }
        let (total_cells, max_wave_width) =
            band_shape(query.len(), contig.len(), config).ok_or(AlignmentError::LengthOverflow)?;
        if total_cells == 0 {
            return Err(AlignmentError::BandExcludesInput);
        }
        // A pass above max_cells keeps at most max_cells traceback cells resident and recomputes
        // earlier waves from checkpoints; every wave must fit on its own.
        if total_cells > config.max_cells && max_wave_width > config.max_cells {
            return Err(AlignmentError::MatrixTooLarge {
                cells: max_wave_width,
                max_cells: config.max_cells,
            });
        }
        let resident_limit = if config.max_cells >= super::DEFAULT_MAX_CELLS {
            config.max_cells.max(self.resident_budget)
        } else {
            config.max_cells
        };
        let chunked = total_cells > resident_limit;
        let score_first = VECTOR
            && chunked
            && config.max_cells > FINE_CHECKPOINT_CELLS
            && max_wave_width <= FINE_CHECKPOINT_CELLS;
        let stride = max_wave_width
            .checked_add(2 * WAVE_PAD)
            .ok_or(AlignmentError::LengthOverflow)?
            .next_multiple_of(32);
        let wave_scores = stride
            .checked_mul(3)
            .ok_or(AlignmentError::LengthOverflow)?;
        for wave in &mut self.waves {
            prepare_wave(wave, wave_scores);
        }
        Ok(PassLayout {
            stride,
            cells: total_cells,
            checkpointed: chunked || score_first,
            score_first,
            checkpoint_limit: if score_first {
                FINE_CHECKPOINT_CELLS
            } else {
                config.max_cells
            },
        })
    }

    /// Runs one pass with scores of `width` and traces the best cell back. Callers must enable
    /// AVX2 when VECTOR is true.
    #[inline(always)]
    unsafe fn run_pass<const VECTOR: bool>(
        &mut self,
        query: &[u8],
        contig: &[u8],
        config: AlignmentConfig,
        width: ScoreWidth,
        floor_score: i32,
    ) -> Result<RawAlignment, PassStop> {
        let layout = self.plan_pass::<VECTOR>(query, contig, config)?;
        let last_wave = query.len() + contig.len();
        let pass = Pass {
            query,
            contig,
            config,
            stride: layout.stride,
            plain_end: false,
            floor_score: if layout.checkpointed { 0 } else { floor_score },
        };
        let mut best = BestCell::default();
        let mut carry = WaveCarry::default();
        if layout.checkpointed {
            // SAFETY: forwarded from this function's contract.
            unsafe { self.fill_checkpointed::<VECTOR>(pass, width, &layout, &mut best)? };
        } else {
            // The fill lays out the traceback offsets of the waves.
            if self.compact_cells.len() < layout.cells {
                self.compact_cells.resize(layout.cells, 0);
            }
            // SAFETY: forwarded from this function's contract.
            unsafe {
                self.fill_waves_selected::<VECTOR, true, true>(
                    pass,
                    width,
                    (0, last_wave),
                    &mut carry,
                    &mut best,
                )?;
            }
        }
        if best.score <= 0 {
            return Err(AlignmentError::NoAlignment.into());
        }
        let (query_start, contig_start) = if layout.checkpointed {
            // SAFETY: forwarded from this function's contract.
            unsafe { self.traceback_chunked::<VECTOR>(pass, width, best)? }
        } else {
            let gotoh = gotoh_trace(VECTOR, width, config);
            self.traceback_compact(query, contig, config, best, gotoh)?
        };
        Ok(RawAlignment {
            score: best.score,
            query_interval: (query_start, best.query_index),
            contig_interval: (contig_start, best.contig_index),
            runs: crate::align::cigar::runs_of(&self.operations)?,
            dead_sides: 0,
        })
    }

    /// Fills the waves in chunks of at most `checkpoint_limit` cells, saving the two score
    /// waves before each chunk.
    #[inline(always)]
    unsafe fn fill_checkpointed<const VECTOR: bool>(
        &mut self,
        pass: Pass<'_>,
        width: ScoreWidth,
        layout: &PassLayout,
        best: &mut BestCell,
    ) -> Result<(), PassStop> {
        let (query_len, contig_len) = (pass.query.len(), pass.contig.len());
        let config = pass.config;
        let last_wave = query_len + contig_len;
        let (active_first, active_last) =
            wave_bounds(query_len, contig_len, config).ok_or(AlignmentError::BandExcludesInput)?;
        self.chunk_waves.clear();
        self.chunk_carries.clear();
        self.checkpoints.clear();
        let wave_cells =
            |wave| wave_range(query_len, contig_len, config, wave).map_or(0, WaveRange::width);
        let mut carry = WaveCarry::default();
        let mut first = 0;
        while first <= last_wave {
            let mut last = first;
            let mut cells = wave_cells(first);
            if last < active_first {
                last = active_first - 1;
            }
            while last < last_wave && cells + wave_cells(last + 1) <= layout.checkpoint_limit {
                last += 1;
                cells += wave_cells(last);
                if last >= active_last {
                    last = last_wave;
                    break;
                }
            }
            self.save_checkpoint(carry, layout.stride);
            self.chunk_waves.push((first, last));
            // SAFETY: forwarded from this function's contract.
            unsafe {
                if layout.score_first {
                    let chunk_pass = Pass {
                        plain_end: last < last_wave && !gotoh_trace(VECTOR, width, config),
                        ..pass
                    };
                    self.fill_waves_selected::<VECTOR, false, true>(
                        chunk_pass,
                        width,
                        (first, last),
                        &mut carry,
                        best,
                    )?;
                } else {
                    self.layout_chunk(query_len, contig_len, config, first, last)?;
                    self.fill_waves_selected::<VECTOR, true, true>(
                        pass,
                        width,
                        (first, last),
                        &mut carry,
                        best,
                    )?;
                }
            }
            first = last + 1;
        }
        Ok(())
    }
}
