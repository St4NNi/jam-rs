//! The pass driver: picks the score width, plans how a pass keeps its traceback, and runs it.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

// A pass keeps its traceback resident, or in chunks of at most `max_cells` cells that are
// filled again from checkpoints.

use super::fill::{Pass, RebaseViolation, ScoreWidth};
use super::geometry::{BestCell, WaveCarry, WaveRange, band_shape, wave_bounds, wave_range};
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
    cells: usize,
    checkpointed: bool,
    score_first: bool,
    checkpoint_limit: usize,
}

impl AlignmentWorkspace {
    /// The best local alignment of `query` and `contig` (already on the right strand), in the
    /// positions of both slices.
    pub(super) fn align_raw(
        &mut self,
        query: &[u8],
        contig: &[u8],
        config: AlignmentConfig,
    ) -> Result<RawAlignment, AlignmentError> {
        self.align_raw_clean(query, contig, config, false)
    }

    /// As `align_raw`, skipping `known_bases(query)` when `query_clean` is already verified.
    pub(super) fn align_raw_clean(
        &mut self,
        query: &[u8],
        contig: &[u8],
        config: AlignmentConfig,
        query_clean: bool,
    ) -> Result<RawAlignment, AlignmentError> {
        let mut folded = std::mem::take(&mut self.folded);
        let (query, contig) = fold_reversed(
            query,
            contig,
            &mut folded,
            self.backend.vector(),
            query_clean,
        );
        let result = self.align_prepared(query, contig, config);
        self.folded = folded;
        result
    }

    /// Reverse-strand DP without double-reversing `contig`: complements in forward order directly.
    pub(super) fn align_raw_reverse(
        &mut self,
        query: &[u8],
        contig: &[u8],
        config: AlignmentConfig,
        query_clean: bool,
    ) -> Result<RawAlignment, AlignmentError> {
        let mut folded = std::mem::take(&mut self.folded);
        let (query, contig) = fold_complement(
            query,
            contig,
            &mut folded,
            self.backend.vector(),
            query_clean,
        );
        let result = self.align_prepared(query, contig, config);
        self.folded = folded;
        result
    }

    /// The inputs compare by byte equality and the contig is reversed.
    pub(super) fn align_prepared(
        &mut self,
        query: &[u8],
        contig: &[u8],
        config: AlignmentConfig,
    ) -> Result<RawAlignment, AlignmentError> {
        #[cfg(target_arch = "x86_64")]
        if self.backend.vector() {
            // SAFETY: `vector` is true only on hosts with AVX2.
            return unsafe { self.align_raw_avx2(query, contig, config) };
        }
        // SAFETY: the scalar instantiation never calls AVX2 code.
        unsafe { self.align_waves::<false>(query, contig, config) }
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    unsafe fn align_raw_avx2(
        &mut self,
        query: &[u8],
        contig: &[u8],
        config: AlignmentConfig,
    ) -> Result<RawAlignment, AlignmentError> {
        // SAFETY: this function enables AVX2 for the inlined wave driver.
        unsafe { self.align_waves::<true>(query, contig, config) }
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
    ) -> Result<RawAlignment, AlignmentError> {
        let mut result = Err(PassStop::Rebase);
        let run_rebased = VECTOR && rebased_local_scores(config);
        #[cfg(test)]
        let run_rebased = run_rebased && !TEST_HOOKS.get().force_i32;
        if run_rebased {
            // SAFETY: forwarded from this function's contract.
            result = unsafe { self.run_pass::<VECTOR>(query, contig, config, ScoreWidth::I16) };
            #[cfg(test)]
            if matches!(result, Err(PassStop::Rebase)) {
                update_hooks(|hooks| hooks.reruns += 1);
            }
        }
        if matches!(result, Err(PassStop::Rebase)) {
            // SAFETY: forwarded from this function's contract.
            result = unsafe { self.run_pass::<VECTOR>(query, contig, config, ScoreWidth::I32) };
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
    ) -> Result<RawAlignment, PassStop> {
        let layout = self.plan_pass::<VECTOR>(query, contig, config)?;
        let last_wave = query.len() + contig.len();
        let pass = Pass {
            query,
            contig,
            config,
            stride: layout.stride,
            plain_end: false,
        };
        let mut best = BestCell::default();
        let mut carry = WaveCarry::default();
        if layout.checkpointed {
            // SAFETY: forwarded from this function's contract.
            unsafe { self.fill_checkpointed::<VECTOR>(pass, width, &layout, &mut best)? };
        } else if VECTOR
            && width == ScoreWidth::I16
            && layout.cells >= 8192
            && config.gap_open() <= config.gap_extend_score
            && config.gap_extend_score < 0
            && query
                .len()
                .min(contig.len())
                .saturating_mul(config.match_score as usize)
                < i32::MAX as usize
        {
            // SAFETY: this is a resident AVX2 pass with representable score spread.
            return unsafe { self.score_box(pass) };
        } else {
            self.layout_chunk(query.len(), contig.len(), config, 0, last_wave)?;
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
            self.traceback_compact(query, contig, config, best)?
        };
        Ok(RawAlignment {
            score: best.score,
            query_interval: (query_start, best.query_index),
            contig_interval: (contig_start, best.contig_index),
            runs: crate::align::cigar::runs_of(&self.operations)?,
        })
    }

    /// Callers must enable AVX2 and prove that the local i16 and Gotoh bounds hold.
    unsafe fn score_box(&mut self, pass: Pass<'_>) -> Result<RawAlignment, PassStop> {
        let Pass {
            query,
            contig,
            config,
            ..
        } = pass;
        let mut best = BestCell::default();
        // SAFETY: forwarded from this function's contract.
        unsafe {
            self.fill_waves_selected::<true, false, true>(
                pass,
                ScoreWidth::I16,
                (0, query.len() + contig.len()),
                &mut WaveCarry::default(),
                &mut best,
            )?;
        }
        if best.score <= 0 {
            return Err(AlignmentError::NoAlignment.into());
        }
        let (end_q, end_c) = (best.query_index, best.contig_index);
        let paired = end_q.min(end_c);
        if paired as i64 * i64::from(config.match_score) == i64::from(best.score) {
            let mut runs = Vec::new();
            crate::align::cigar::push_run_len(
                &mut runs,
                crate::align::EditOperation::Match,
                paired as u64,
            );
            return Ok(RawAlignment {
                score: best.score,
                query_interval: (end_q - paired, end_q),
                contig_interval: (end_c - paired, end_c),
                runs,
            });
        }
        let reverse = reverse_band(config, best, end_q, end_c);
        let radius = i64::from(reverse.band_width);
        let rows = end_q.min(end_c.saturating_add((radius - reverse.diagonal_offset) as usize));
        let columns = end_c.min(end_q.saturating_add((radius + reverse.diagonal_offset) as usize));
        let mut buffer = std::mem::take(&mut self.backwards);
        super::reverse_into::<false>(&query[end_q - rows..end_q], &mut buffer, true);
        let left = contig.len() - end_c;
        buffer.extend(contig[left..left + columns].iter().rev());
        let (back_q, back_c) = buffer.split_at(rows);
        let back = Pass {
            query: back_q,
            contig: back_c,
            config: reverse,
            ..pass
        };
        // Every proper suffix scores positively or the forward optimum would end earlier.
        // A reverse restart reaching that score would also give an earlier forward end.
        // Thus local reverse DP finds all starts of this endpoint, even across tied waves.
        let mut target = BestCell {
            score: best.score,
            query_index: usize::MAX,
            starts: Some(Default::default()),
            ..BestCell::default()
        };
        // SAFETY: reversing and restricting the original band cannot widen a wave.
        let result = unsafe {
            self.fill_waves_selected::<true, false, true>(
                back,
                ScoreWidth::I16,
                (0, rows + columns),
                &mut WaveCarry::default(),
                &mut target,
            )
        };
        self.backwards = buffer;
        result?;
        let bounds = target.starts.unwrap_or_default();
        let (m, n) = (bounds.rows, bounds.columns);
        if m == 0 || n == 0 || target.score != best.score {
            return Err(PassStop::Rebase);
        }
        let (q0, c0) = (end_q - m, end_c - n);
        let local = &query[q0..end_q];
        let reverse = reverse_band(config, best, m, n);
        let tight = AlignmentConfig {
            diagonal_offset: n as i64 - m as i64 - reverse.diagonal_offset,
            ..reverse
        };
        if !bounds.tied
            && let Some(runs) = super::wfa::box_runs(
                &mut self.wfa,
                local,
                &self.backwards[rows + columns - n..],
                tight,
                best.score,
            )
        {
            return Ok(RawAlignment {
                score: best.score,
                query_interval: (q0, end_q),
                contig_interval: (c0, end_c),
                runs,
            });
        }
        // All optimal predecessors lie inside these bounds. Keep the original state
        // priorities and trace the known corner without another endpoint reduction.
        let span = &contig[left..left + n];
        let boxed = Pass {
            query: local,
            contig: span,
            config: tight,
            ..pass
        };
        self.layout_chunk(m, n, tight, 0, m + n)?;
        // SAFETY: the box is a subset of the original band.
        unsafe {
            self.fill_waves_selected::<true, true, false>(
                boxed,
                ScoreWidth::I16,
                (0, m + n),
                &mut WaveCarry::default(),
                &mut BestCell::default(),
            )?;
        }
        let corner = BestCell {
            query_index: m,
            contig_index: n,
            ..best
        };
        let (i, j) = self.traceback_compact(local, span, tight, corner)?;
        Ok(RawAlignment {
            score: best.score,
            query_interval: (q0 + i, end_q),
            contig_interval: (c0 + j, end_c),
            runs: crate::align::cigar::runs_of(&self.operations)?,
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
                        plain_end: last < last_wave,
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

/// Intersect the reflected band with the largest possible gap excursions from the end.
fn reverse_band(
    config: AlignmentConfig,
    end: BestCell,
    rows: usize,
    columns: usize,
) -> AlignmentConfig {
    let reward = i64::from(config.match_score);
    let loss = -i64::from(config.gap_extend_score);
    let deficit = |len: usize| {
        (reward.saturating_mul(len as i64) - i64::from(end.score)
            + i64::from(config.gap_open_score))
        .max(0)
    };
    // An insertion loses a query match and an extension. Against the contig
    // bound it loses at least the extension. A deletion is symmetric.
    let insert = (deficit(rows) / (reward + loss)).min(deficit(columns) / loss);
    let delete = (deficit(columns) / (reward + loss)).min(deficit(rows) / loss);
    let center = end.contig_index as i64 - end.query_index as i64 - config.diagonal_offset;
    let band = i64::from(config.band_width);
    let low = (center - band).max(-insert);
    let high = (center + band).min(delete);
    let radius = (high - low + 1) / 2;
    AlignmentConfig {
        diagonal_offset: (low + radius).min(center + band - radius),
        band_width: radius as u32,
        ..config
    }
}
