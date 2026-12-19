//! Fills the band wave by wave: the recurrences of one wave, the wave buffers and checkpoints.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::geometry::{BestCell, WaveCarry, WaveRange, wave_bounds, wave_range};
#[cfg(test)]
use super::rebased::TEST_HOOKS;
use super::rebased::{Offset16, RebaseState, SENTINEL_BASE};
use super::waves::{ScoreWave, WaveScore, fill_wave_scalar};
use super::{AlignmentConfig, AlignmentWorkspace};
use crate::align::AlignmentError;

/// The score element of a pass: i16 offsets from a moving base, which only vector passes use
/// and only when the configuration allows them, or plain i32 scores.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(super) enum ScoreWidth {
    I32,
    I16,
}

/// A pass with i16 offsets met a value they cannot hold; the pass reruns with i32 scores.
#[derive(Debug)]
pub(super) struct RebaseViolation;

/// Whether a traced pass uses Gotoh-H planes (`[H, D, I]`) and 6-bit Gotoh-H traceback flags.
#[inline(always)]
pub(super) fn gotoh_trace(vector: bool, width: ScoreWidth, config: AlignmentConfig) -> bool {
    vector
        && width == ScoreWidth::I16
        && config.gap_open() <= config.gap_extend_score
        && config.gap_extend_score < 0
}

/// The constants of one pass over the band.
#[derive(Clone, Copy)]
pub(super) struct Pass<'a> {
    pub(super) query: &'a [u8],
    pub(super) contig: &'a [u8],
    pub(super) config: AlignmentConfig,
    pub(super) stride: usize,
    /// When true, the final two waves of a score-only pass store `[M, D, I]` for checkpoints.
    pub(super) plain_end: bool,
    /// Valid constructive score inside the band for exact dynamic alive-cell pruning (0 = off).
    pub(super) floor_score: i32,
}

impl AlignmentWorkspace {
    /// Runs `fill_waves` with i32 planes and eight AVX2 lanes in one out-of-line body, so the
    /// drivers share one inlined copy of the vector kernel.
    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    #[inline(never)]
    unsafe fn fill_i32_avx2<const TRACEBACK: bool, const BEST: bool>(
        &mut self,
        pass: Pass<'_>,
        waves: (usize, usize),
        carry: &mut WaveCarry,
        best: &mut BestCell,
    ) -> Result<(), RebaseViolation> {
        // SAFETY: this function enables AVX2 for the vector instantiation.
        unsafe { self.fill_waves::<i32, true, TRACEBACK, BEST>(pass, waves, carry, best) }
    }

    /// Runs `fill_waves` with rebased i16 planes and sixteen AVX2 lanes. Callers must check the
    /// configuration with `rebased_local_scores`.
    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    #[inline(never)]
    unsafe fn fill_i16_avx2<const TRACEBACK: bool, const BEST: bool>(
        &mut self,
        pass: Pass<'_>,
        waves: (usize, usize),
        carry: &mut WaveCarry,
        best: &mut BestCell,
    ) -> Result<(), RebaseViolation> {
        // SAFETY: this function enables AVX2 and the caller checks the configuration.
        unsafe { self.fill_waves::<Offset16, true, TRACEBACK, BEST>(pass, waves, carry, best) }
    }

    /// BEST is false on traceback refills. Callers must enable AVX2 when VECTOR is true, and pass
    /// `I16` only for a vector pass whose configuration `rebased_local_scores` accepts.
    #[inline(always)]
    pub(super) unsafe fn fill_waves_selected<
        const VECTOR: bool,
        const TRACEBACK: bool,
        const BEST: bool,
    >(
        &mut self,
        pass: Pass<'_>,
        width: ScoreWidth,
        waves: (usize, usize),
        carry: &mut WaveCarry,
        best: &mut BestCell,
    ) -> Result<(), RebaseViolation> {
        #[cfg(target_arch = "x86_64")]
        if VECTOR {
            // SAFETY: forwarded from this function's contract.
            return unsafe {
                match width {
                    ScoreWidth::I16 => {
                        self.fill_i16_avx2::<TRACEBACK, BEST>(pass, waves, carry, best)
                    }
                    ScoreWidth::I32 => {
                        self.fill_i32_avx2::<TRACEBACK, BEST>(pass, waves, carry, best)
                    }
                }
            };
        }
        debug_assert_eq!(width, ScoreWidth::I32);
        // SAFETY: the scalar instantiation never calls AVX2 code.
        unsafe { self.fill_waves::<i32, false, TRACEBACK, BEST>(pass, waves, carry, best) }
    }

    /// Fills waves `first..=last`. The wave buffers and the two predecessor ranges rotate in
    /// registers: reloading them from memory that the previous wave just wrote stalls on store
    /// forwarding. Callers must enable AVX2 when VECTOR is true.
    #[inline(always)]
    pub(super) unsafe fn fill_waves<
        S: WaveScore,
        const VECTOR: bool,
        const TRACEBACK: bool,
        const BEST: bool,
    >(
        &mut self,
        pass: Pass<'_>,
        (first_wave, last_wave): (usize, usize),
        carry: &mut WaveCarry,
        best: &mut BestCell,
    ) -> Result<(), RebaseViolation> {
        // A traceback fill lays out the traceback offsets of its waves as `layout_chunk` does.
        self.prune_from = usize::MAX;
        if TRACEBACK {
            self.wave_offsets.clear();
            self.wave_starts.clear();
        }
        if first_wave > last_wave {
            if TRACEBACK {
                self.wave_offsets.push(0);
            }
            return Ok(());
        }
        let (query_len, contig_len, stride) = (pass.query.len(), pass.contig.len(), pass.stride);
        let active = wave_bounds(query_len, contig_len, pass.config).and_then(|(first, last)| {
            let first = first.max(first_wave);
            let last = last.min(last_wave);
            (first <= last).then_some((first, last))
        });
        let Some((active_first, active_last)) = active else {
            if TRACEBACK {
                self.wave_offsets.resize(last_wave - first_wave + 2, 0);
            }
            self.skip_empty_waves(last_wave - first_wave + 1, carry);
            return Ok(());
        };
        if TRACEBACK {
            self.wave_offsets.resize(active_first - first_wave, 0);
            self.wave_offsets.reserve(last_wave - active_first + 2);
        }
        let mut traced = 0usize;
        self.skip_empty_waves(active_first - first_wave, carry);
        let mut rebase = RebaseState::new(carry.base, pass.config, query_len);
        let gap_open_score = pass.config.gap_open();
        let gotoh = VECTOR
            && S::REBASED
            && gap_open_score <= pass.config.gap_extend_score
            && pass.config.gap_extend_score < 0;
        let pruning = TRACEBACK
            && BEST
            && gotoh
            && pass.floor_score > 0
            && pass.config.band_width >= 16
            && pass.config.match_score > 0
            && pass.config.mismatch_score <= 0
            && pass.config.gap_open_score <= 0
            && first_wave == 0
            && last_wave == query_len + contig_len;
        let match_s = i64::from(pass.config.match_score);
        let w_edge = if pruning {
            let min_pairs = (i64::from(pass.floor_score) + match_s - 1) / match_s;
            let d = pass.config.diagonal_offset;
            let b = i64::from(pass.config.band_width);
            let e1 = 2 * (contig_len as i64 - min_pairs) - (d + b) - 2;
            let e2 = 2 * (query_len as i64 - min_pairs) + (d - b) - 2;
            e1.min(e2).max(0) as usize
        } else {
            usize::MAX
        };
        #[cfg(test)]
        let forced_violation = TEST_HOOKS.get().violation_wave;
        let [first_buffer, second_buffer, third_buffer] = &mut self.waves;
        let (mut older_buffer, mut previous_buffer, mut current_buffer) =
            (first_buffer, second_buffer, third_buffer);
        let mut older_range = carry.older;
        let mut previous_range = carry.previous;
        let mut older_alive = older_range;
        let mut prev_alive = previous_range;
        let mut older_h = gotoh && (older_range.is_none() || carry.older_h);
        let mut prev_h = gotoh && (previous_range.is_none() || carry.prev_h);
        let mut wave = active_first;
        while wave <= active_last {
            if pruning && wave >= w_edge && self.prune_from == usize::MAX {
                self.prune_from = wave;
                self.wave_starts.reserve(active_last + 1 - wave);
            }
            // Interior waves skip the generic edge and rebase handling of each wave.
            #[cfg(target_arch = "x86_64")]
            if S::REBASED
                && VECTOR
                && rebase.base <= SENTINEL_BASE
                && ((gotoh && older_h && prev_h) || (TRACEBACK && !gotoh))
            {
                let mut safe = rebase.safe_waves().min(active_last + 1 - wave);
                if pruning && self.prune_from == usize::MAX {
                    safe = safe.min(w_edge - wave);
                }
                // Score-only interior waves store H, which the final two waves of a `plain_end`
                // pass must not.
                if !TRACEBACK && pass.plain_end {
                    safe = safe.min(last_wave.saturating_sub(wave + 1));
                }
                #[cfg(test)]
                let safe =
                    forced_violation.map_or(safe, |after| safe.min(after.saturating_sub(wave)));
                let buffers = [
                    &mut *older_buffer,
                    &mut *previous_buffer,
                    &mut *current_buffer,
                ]
                .map(|buffer| bytemuck::cast_slice_mut::<_, i16>(&mut buffer[..]))
                .map(|cells| (cells.len() >= 3 * stride).then_some(cells.as_mut_ptr()));
                if let ([Some(older), Some(previous), Some(current)], true) = (buffers, safe > 0) {
                    let traced = super::rebased_avx2::TracedWaves {
                        buffers: [older, previous, current],
                        cells: self.compact_cells.as_mut_ptr(),
                        cells_len: self.compact_cells.len(),
                        offsets: &mut self.wave_offsets,
                        traced: &mut traced,
                    };
                    if self.prune_from != usize::MAX && TRACEBACK && BEST {
                        // SAFETY: forwarded from this function's contract; `fill_pruned` validates bounds.
                        let (filled, done) = unsafe {
                            super::rebased_avx2::fill_pruned(
                                pass.query,
                                pass.contig,
                                pass.config,
                                stride,
                                (wave, wave + safe - 1),
                                (&mut older_range, &mut previous_range),
                                (&mut older_alive, &mut prev_alive),
                                traced,
                                &mut self.wave_starts,
                                best,
                                rebase.base,
                                pass.floor_score,
                            )
                        };
                        if filled > 0 {
                            rebase.take_safe(filled);
                            for _ in 0..filled % 3 {
                                (older_buffer, previous_buffer, current_buffer) =
                                    (previous_buffer, current_buffer, older_buffer);
                            }
                            wave += filled;
                        }
                        if done {
                            break;
                        }
                        if filled > 0 {
                            continue;
                        }
                    } else {
                        // SAFETY: forwarded from this function's contract; the run checks its rows.
                        let filled = unsafe {
                            super::rebased_avx2::fill_interior::<TRACEBACK, BEST>(
                                pass.query,
                                pass.contig,
                                pass.config,
                                stride,
                                (wave, wave + safe - 1),
                                (&mut older_range, &mut previous_range),
                                traced,
                                best,
                                rebase.base,
                                gotoh,
                            )
                        };
                        if filled > 0 {
                            rebase.take_safe(filled);
                            older_alive = older_range;
                            prev_alive = previous_range;
                            for _ in 0..filled % 3 {
                                (older_buffer, previous_buffer, current_buffer) =
                                    (previous_buffer, current_buffer, older_buffer);
                            }
                            wave += filled;
                            continue;
                        }
                    }
                }
            }
            let band = wave_range(query_len, contig_len, pass.config, wave);
            let current_range = if self.prune_from != usize::MAX {
                let target = i64::from(pass.floor_score.max(best.score));
                let min_pairs = if match_s == 2 {
                    (target + 1) >> 1
                } else {
                    (target + match_s - 1) / match_s
                };
                let req = band.and_then(|b| {
                    #[cfg(target_arch = "x86_64")]
                    {
                        super::rebased_avx2::prune_req(
                            b,
                            older_alive,
                            prev_alive,
                            older_range,
                            previous_range,
                            wave,
                            (query_len, contig_len, min_pairs),
                        )
                    }
                    #[cfg(not(target_arch = "x86_64"))]
                    {
                        Some(b)
                    }
                });
                if req.is_none() {
                    let fresh_lo = (wave as i64 + min_pairs - 1 - contig_len as i64).max(0);
                    let fresh_hi = query_len as i64 + 1 - min_pairs;
                    if older_alive.is_none() && prev_alive.is_none() && fresh_lo > fresh_hi {
                        break;
                    }
                }
                req
            } else {
                band
            };
            if TRACEBACK {
                self.wave_offsets.push(traced);
                if self.prune_from != usize::MAX {
                    self.wave_starts
                        .push(current_range.map_or(0, |r| r.start as u32));
                }
            }
            let mut current_h = gotoh && current_range.is_none();
            let mut current_alive = current_range;
            if let Some(current_range) = current_range {
                let store_h = gotoh && (TRACEBACK || !pass.plain_end || wave + 2 <= last_wave);
                let read_h = gotoh && older_h && prev_h;
                current_h = store_h;
                if S::REBASED {
                    rebase.start_wave();
                    // The next wave loads these cells with vector loads, so they are written a
                    // whole wave early: a load that overlaps a store still in flight stalls.
                    rebase.write_pads(
                        bytemuck::cast_slice_mut(&mut current_buffer[..]),
                        current_range,
                        stride,
                    );
                }
                let wave_base = traced;
                if TRACEBACK {
                    traced += current_range.width();
                }
                // An i16 view of an i32 wave buffer holds the same three planes of stride cells.
                let older_scores: &[S] = bytemuck::cast_slice(&older_buffer[..]);
                let previous_scores: &[S] = bytemuck::cast_slice(&previous_buffer[..]);
                let older = older_range.map(|range| ScoreWave {
                    range,
                    scores: older_scores,
                    stride,
                });
                let previous = previous_range.map(|range| ScoreWave {
                    range,
                    scores: previous_scores,
                    stride,
                });
                let cells = WaveCells {
                    wave,
                    range: current_range,
                    wave_base,
                    older,
                    previous,
                };
                // SAFETY: forwarded from this function's contract.
                unsafe {
                    fill_wave::<S, VECTOR, TRACEBACK, BEST>(
                        pass,
                        gap_open_score,
                        cells,
                        bytemuck::cast_slice_mut(&mut current_buffer[..]),
                        &mut self.compact_cells,
                        best,
                        &mut rebase,
                        (read_h, store_h),
                    );
                }
                if BEST && !TRACEBACK && current_range.end == query_len {
                    let current_scores: &[S] = bytemuck::cast_slice(&current_buffer[..]);
                    let at = super::waves::WAVE_PAD + query_len - current_range.start;
                    for state in 0..3 {
                        let score = current_scores[state * stride + at].read(rebase.base);
                        best.exit_scores[state] = best.exit_scores[state].max(score);
                    }
                }
                if S::REBASED {
                    rebase.finish_wave(
                        bytemuck::cast_slice_mut(&mut current_buffer[..]),
                        current_range,
                        bytemuck::cast_slice_mut(&mut previous_buffer[..]),
                        previous_range,
                        stride,
                    );
                    #[cfg(test)]
                    if forced_violation.is_some_and(|after| wave >= after) {
                        rebase.violation = true;
                    }
                    if rebase.violation {
                        carry.base = rebase.base;
                        return Err(RebaseViolation);
                    }
                    #[cfg(target_arch = "x86_64")]
                    if self.prune_from != usize::MAX {
                        let h_buf: &[i16] = bytemuck::cast_slice(&current_buffer[..]);
                        let target = i64::from(pass.floor_score.max(best.score));
                        // SAFETY: `h_buf` holds `>= 3 * stride` elements and `current_range` fits.
                        current_alive = super::rebased_avx2::trim_alive(
                            current_range,
                            unsafe { h_buf.as_ptr().add(super::waves::WAVE_PAD) },
                            wave,
                            rebase.base,
                            (query_len, contig_len, match_s, target),
                        );
                    }
                }
            } else if S::REBASED {
                rebase.reset_horizon();
            }
            (older_buffer, previous_buffer, current_buffer) =
                (previous_buffer, current_buffer, older_buffer);
            older_range = previous_range;
            previous_range = current_range;
            older_alive = prev_alive;
            prev_alive = current_alive;
            (older_h, prev_h) = (prev_h, current_h);
            wave += 1;
        }
        if TRACEBACK {
            self.wave_offsets.resize(last_wave - first_wave + 2, traced);
        }
        carry.older = older_range;
        carry.previous = previous_range;
        carry.older_h = older_h;
        carry.prev_h = prev_h;
        self.waves.rotate_left((wave - active_first) % 3);
        carry.base = rebase.base;
        self.skip_empty_waves(last_wave - active_last, carry);
        Ok(())
    }

    /// Empty waves still rotate score buffers and age the two predecessor ranges.
    pub(super) fn skip_empty_waves(&mut self, count: usize, carry: &mut WaveCarry) {
        if count > 0 {
            self.waves.rotate_left(count % 3);
            carry.older = if count == 1 { carry.previous } else { None };
            carry.older_h = if count == 1 { carry.prev_h } else { false };
            carry.previous = None;
            carry.prev_h = false;
        }
    }

    /// Wave layout of the traceback cells in waves first..=last: each wave's cells are
    /// contiguous, so one vector block writes its traces together. Returns the cell count.
    pub(super) fn layout_chunk(
        &mut self,
        query_len: usize,
        contig_len: usize,
        config: AlignmentConfig,
        first_wave: usize,
        last_wave: usize,
    ) -> Result<usize, AlignmentError> {
        let mut total = 0usize;
        self.wave_offsets.clear();
        let active = wave_bounds(query_len, contig_len, config).and_then(|(first, last)| {
            let first = first.max(first_wave);
            let last = last.min(last_wave);
            (first <= last).then_some((first, last))
        });
        if let Some((first, last)) = active {
            self.wave_offsets.resize(first - first_wave, 0);
            for wave in first..=last {
                self.wave_offsets.push(total);
                let width =
                    wave_range(query_len, contig_len, config, wave).map_or(0, WaveRange::width);
                total = total
                    .checked_add(width)
                    .ok_or(AlignmentError::LengthOverflow)?;
            }
        }
        let offsets = last_wave
            .checked_sub(first_wave)
            .map_or(Some(1), |length| length.checked_add(2))
            .ok_or(AlignmentError::LengthOverflow)?;
        self.wave_offsets.resize(offsets, total);
        if self.compact_cells.len() < total {
            self.compact_cells.resize(total, 0);
        }
        Ok(total)
    }

    pub(super) fn save_checkpoint(&mut self, carry: WaveCarry, stride: usize) {
        self.chunk_carries.push(carry);
        for wave in &self.waves[..2] {
            let scores: &[i32] = bytemuck::cast_slice(&wave[..]);
            self.checkpoints.extend_from_slice(&scores[..3 * stride]);
        }
    }
}

/// One wave to fill: its rows, where its traceback cells start, and the two waves before it.
struct WaveCells<'a, S> {
    wave: usize,
    range: WaveRange,
    wave_base: usize,
    older: Option<ScoreWave<'a, S>>,
    previous: Option<ScoreWave<'a, S>>,
}

/// Fills the cells of one wave: vector blocks over the rows whose neighbours all lie in the two
/// waves before, scalar cells at the edges. Callers must enable AVX2 when VECTOR is true.
#[allow(clippy::too_many_arguments)]
#[inline(always)]
unsafe fn fill_wave<S: WaveScore, const VECTOR: bool, const TRACEBACK: bool, const BEST: bool>(
    pass: Pass<'_>,
    gap_open_score: i32,
    cells: WaveCells<'_, S>,
    current: &mut [S],
    traceback: &mut [u8],
    best: &mut BestCell,
    rebase: &mut RebaseState,
    gotoh: (bool, bool),
) {
    let Pass {
        query,
        contig,
        config,
        stride,
        ..
    } = pass;
    let WaveCells {
        wave,
        range: current_range,
        wave_base,
        older,
        previous,
    } = cells;
    let scalar = |row: usize,
                  current: &mut [S],
                  traceback: &mut [u8],
                  best: &mut BestCell,
                  rebase: &mut RebaseState| {
        fill_wave_scalar::<S, TRACEBACK, BEST>(
            query,
            contig,
            config,
            gap_open_score,
            wave,
            row,
            current_range,
            stride,
            older,
            previous,
            current,
            traceback,
            wave_base,
            best,
            rebase,
            gotoh,
        );
    };
    let mut row = current_range.start;
    #[cfg(target_arch = "x86_64")]
    if let Some(VectorRows {
        start,
        end,
        older,
        previous,
    }) = vector_rows::<S, VECTOR>(wave, current_range, older, previous, rebase)
    {
        while row < start {
            scalar(row, current, traceback, best, rebase);
            row += 1;
        }
        // SAFETY: vector_rows proves LANES current, diagonal, left, and above cells of every
        // block are in their wave slices. start>=1 and end<=wave-1 prove the query and
        // reverse-loaded contig bytes are also in bounds.
        row = unsafe {
            S::fill_blocks::<TRACEBACK, BEST>(
                query,
                contig,
                config,
                gap_open_score,
                wave,
                (start, end),
                current_range,
                stride,
                older,
                previous,
                current,
                traceback,
                wave_base,
                best,
                rebase,
                gotoh,
            )
        };
    }
    while row <= current_range.end {
        scalar(row, current, traceback, best, rebase);
        row += 1;
    }
}

/// The rows `start..=end` of a wave whose three neighbours all lie in `older` and `previous`.
#[cfg(target_arch = "x86_64")]
struct VectorRows<'a, S> {
    start: usize,
    end: usize,
    older: ScoreWave<'a, S>,
    previous: ScoreWave<'a, S>,
}

/// The rows of a wave that vector blocks can fill.
#[cfg(target_arch = "x86_64")]
#[inline(always)]
fn vector_rows<'a, S: WaveScore, const VECTOR: bool>(
    wave: usize,
    current_range: WaveRange,
    older: Option<ScoreWave<'a, S>>,
    previous: Option<ScoreWave<'a, S>>,
    rebase: &RebaseState,
) -> Option<VectorRows<'a, S>> {
    older
        .zip(previous)
        .filter(|_| VECTOR)
        .and_then(|(older, previous)| {
            // Rebased planes read a zeroed spare cell one row outside the previous wave. A
            // sentinel-range base would take it for a low candidate, so those waves keep their
            // edge cells scalar.
            let (previous_low, previous_high) = if S::REBASED && rebase.base <= SENTINEL_BASE {
                (previous.range.start, previous.range.end.saturating_add(1))
            } else {
                (previous.range.start.saturating_add(1), previous.range.end)
            };
            let start = current_range
                .start
                .max(older.range.start.saturating_add(1))
                .max(previous_low)
                .max(1);
            let end = current_range
                .end
                .min(older.range.end.saturating_add(1))
                .min(previous_high)
                .min(wave.saturating_sub(1));
            (start <= end).then_some(VectorRows {
                start,
                end,
                older,
                previous,
            })
        })
}
