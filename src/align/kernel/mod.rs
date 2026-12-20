//! The banded affine-gap local alignment kernel and its reusable workspace.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

// Waves run in AVX2 blocks of sixteen i16 offsets from a moving base or eight i32 scores, or
// cell by cell without AVX2; every path gives the same alignment.

#[cfg(test)]
mod agreement_tests;
#[cfg(target_arch = "x86_64")]
mod avx2;
mod driver;
mod endpoints;
mod fill;
mod geometry;
mod rebased;
#[cfg(target_arch = "x86_64")]
mod rebased_avx2;
#[cfg(test)]
mod tests;
mod traceback;
mod waves;
mod wfa;

use super::{Alignment, AlignmentError, EditOperation, EditRun, Interval, Strand};
pub(super) use endpoints::{EndpointWorkspace, PathEnd, affine_path, narrow_path};
use geometry::WaveCarry;
use waves::WaveChunk;
pub(in crate::align) use wfa::{WfaProbe, WfaWorkspace, count_word, wfa_global};

/// The default limit of resident traceback cells of one pass.
const DEFAULT_MAX_CELLS: usize = 4_000_000;
/// Upper bound on workspace-budgeted resident traceback cells for single-pass long alignments.
pub(crate) const MAX_RESIDENT_CELLS: usize = 32_000_000;

/// Scores and band of one alignment. The band holds the cells whose diagonal (contig position
/// minus query position) lies within `band_width` of `diagonal_offset`.
#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub struct AlignmentConfig {
    /// The score of two equal bases; positive.
    pub match_score: i32,
    /// The score of two different bases; at most zero.
    pub mismatch_score: i32,
    /// Added once for each gap, on top of one `gap_extend_score` per gap base.
    pub gap_open_score: i32,
    /// The score of each gap base; at most zero.
    pub gap_extend_score: i32,
    /// The most diagonals the band reaches on each side of its centre.
    pub band_width: u32,
    /// The diagonal at the centre of the band.
    pub diagonal_offset: i64,
    /// Traceback cells a pass keeps resident; longer passes recompute chunks from checkpoints.
    pub max_cells: usize,
}

impl Default for AlignmentConfig {
    fn default() -> Self {
        Self {
            match_score: 2,
            mismatch_score: -3,
            gap_open_score: -5,
            gap_extend_score: -1,
            band_width: 128,
            diagonal_offset: 0,
            max_cells: DEFAULT_MAX_CELLS,
        }
    }
}

impl AlignmentConfig {
    /// Checks that a match scores positive, the other terms at most zero, and cells are allowed.
    pub fn validate(self) -> Result<(), AlignmentError> {
        if self.match_score <= 0
            || self.mismatch_score > 0
            || self.gap_open_score > 0
            || self.gap_extend_score > 0
            || self.max_cells == 0
        {
            return Err(AlignmentError::InvalidConfig);
        }
        Ok(())
    }

    /// The score of the first base of a gap.
    pub fn gap_open(self) -> i32 {
        self.gap_open_score.saturating_add(self.gap_extend_score)
    }
}

/// A query window and a contig window, with the positions where they start. Results are in
/// those positions: `query_offset + i` for query window byte `i`, likewise for the contig.
#[derive(Clone, Copy, Debug)]
pub(in crate::align) struct AlignmentInput<'a> {
    pub(in crate::align) query: &'a [u8],
    pub(in crate::align) query_offset: u64,
    /// The contig window on the forward strand; the reverse strand reads its reverse complement.
    pub(in crate::align) contig: &'a [u8],
    pub(in crate::align) contig_offset: u64,
}

/// The kernels a workspace runs.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
enum Backend {
    /// AVX2 when the host has it, scalar otherwise.
    #[default]
    Detected,
    /// Scalar even on hosts with AVX2, so tests can compare both.
    #[cfg(test)]
    Scalar,
}

impl Backend {
    /// Whether calls run the AVX2 kernels.
    fn vector(self) -> bool {
        match self {
            #[cfg(target_arch = "x86_64")]
            Self::Detected => is_x86_feature_detected!("avx2"),
            #[cfg(not(target_arch = "x86_64"))]
            Self::Detected => false,
            #[cfg(test)]
            Self::Scalar => false,
        }
    }
}

/// Single-slot memo of the last trimmed sub-alignment to skip duplicate widening passes.
#[derive(Debug, Default)]
struct TrimMemo {
    query: Vec<u8>,
    contig: Vec<u8>,
    config: AlignmentConfig,
    cap: i32,
    raw: Option<RawAlignment>,
}

/// Reusable buffers of the kernel. One workspace serves one thread; buffers keep their capacity
/// between alignments.
#[derive(Debug, Default)]
pub struct AlignmentWorkspace {
    backend: Backend,
    /// Optional higher resident-traceback cell budget for default-configured long alignments.
    resident_budget: usize,
    /// Traceback cells of the resident waves, one byte each.
    compact_cells: Vec<u8>,
    /// The score planes of three consecutive waves.
    waves: [Vec<WaveChunk>; 3],
    /// First and last wave of each chunk of a checkpointed pass.
    chunk_waves: Vec<(usize, usize)>,
    chunk_carries: Vec<WaveCarry>,
    /// The two score waves before each chunk.
    checkpoints: Vec<i32>,
    /// Traceback offset of each laid-out wave, relative to the layout's first wave, plus the
    /// total; one wave's cells are stored contiguously in query-row order.
    wave_offsets: Vec<usize>,
    /// Start row of each dynamically pruned wave from `prune_from` onward.
    wave_starts: Vec<u32>,
    prune_from: usize,
    trim_memo: TrimMemo,
    operations: Vec<EditOperation>,
    /// The reverse complement of the contig window for the reverse strand.
    reverse: Vec<u8>,
    /// Optional folded query followed by the reversed contig for anti-diagonal loads.
    folded: Vec<u8>,
    /// Reusable query copy buffer for chain alignments across widening iterations.
    pub(in crate::align) chain_query: Vec<u8>,
    /// Reusable anchor points for split-alignment probes across chain alignments.
    pub(in crate::align) chain_points: Vec<(usize, usize)>,
    /// Reusable diagonal-shift guide points for constructive witness scoring.
    pub(in crate::align) chain_guide: Vec<(usize, usize)>,
    /// Reusable reverse complement of a chain's window slice, keyed as the kernel reads it.
    pub(in crate::align) chain_target: Vec<u8>,
    endpoint: endpoints::EndpointWorkspace,
    wfa: WfaWorkspace,
}

/// A local alignment in the positions of the oriented query and contig slices.
#[derive(Clone, Debug)]
pub(in crate::align) struct RawAlignment {
    score: i32,
    query_interval: (usize, usize),
    contig_interval: (usize, usize),
    runs: Vec<EditRun>,
    /// Bit 0: left side certified dead across >= 64-N spacer; bit 1: right side.
    dead_sides: u8,
}

impl RawAlignment {
    pub(in crate::align) fn runs_capacity(&self) -> usize {
        self.runs.capacity()
    }

    pub(in crate::align) fn dead_sides(&self) -> u8 {
        self.dead_sides
    }

    // Fragment limits charge the original run capacity. Vec::clone drops spare capacity.
    pub(in crate::align) fn copy_reserved(&self) -> Self {
        let mut runs = Vec::with_capacity(self.runs.capacity());
        runs.extend_from_slice(&self.runs);
        Self {
            score: self.score,
            query_interval: self.query_interval,
            contig_interval: self.contig_interval,
            runs,
            dead_sides: self.dead_sides,
        }
    }

    pub(in crate::align) fn shrink_runs(&mut self) {
        self.runs.shrink_to_fit();
    }
}

impl AlignmentWorkspace {
    /// Sets the single-pass resident traceback cell budget (capped at `MAX_RESIDENT_CELLS`).
    pub(crate) fn set_resident_cells(&mut self, max_cells: usize) {
        self.resident_budget = max_cells.min(MAX_RESIDENT_CELLS);
    }

    /// Releases oversized resident traceback buffers before parking this workspace idle.
    pub(crate) fn shrink_idle(&mut self) {
        const MAX_IDLE_CELLS: usize = 4 << 20;
        if self.compact_cells.capacity() > MAX_IDLE_CELLS {
            self.compact_cells = Vec::new();
        }
    }

    /// A workspace that runs the scalar kernels even on hosts with AVX2.
    #[cfg(test)]
    pub(in crate::align) fn scalar() -> Self {
        Self {
            backend: Backend::Scalar,
            ..Self::default()
        }
    }

    /// The best local alignment of the query window to the contig window on `strand`, within the
    /// band of `config`. On the reverse strand the band's diagonals count positions in the
    /// reverse complement of the contig window.
    #[cfg(test)]
    pub(in crate::align) fn align(
        &mut self,
        input: AlignmentInput<'_>,
        strand: Strand,
        config: AlignmentConfig,
    ) -> Result<Alignment, AlignmentError> {
        let raw = match strand {
            Strand::Forward => self.align_raw(input.query, input.contig, config)?,
            Strand::Reverse => self.align_raw_reverse(input.query, input.contig, config, false)?,
        };
        finish(raw, input, strand)
    }

    /// As `align`, attempting the exact banded local WFA fast path first for high-identity inputs
    /// and falling back to the banded DP kernel whenever edits exceed the crossover threshold.
    pub(in crate::align) fn align_fast(
        &mut self,
        input: AlignmentInput<'_>,
        strand: Strand,
        config: AlignmentConfig,
    ) -> Result<Alignment, AlignmentError> {
        self.align_probed(
            input,
            strand,
            config,
            WfaProbe {
                cap: 160,
                left: 0,
                right: 0,
                anchor: None,
                guide: &[],
            },
        )
    }

    pub(in crate::align) fn align_probed(
        &mut self,
        input: AlignmentInput<'_>,
        strand: Strand,
        config: AlignmentConfig,
        probe: WfaProbe,
    ) -> Result<Alignment, AlignmentError> {
        let raw = self.align_raw_probed(input, strand, config, probe, false)?;
        finish(raw, input, strand)
    }

    /// Runs probed alignment and returns the window-local `RawAlignment` before coordinate shifts.
    pub(in crate::align) fn align_raw_probed(
        &mut self,
        input: AlignmentInput<'_>,
        strand: Strand,
        config: AlignmentConfig,
        probe: WfaProbe<'_>,
        query_clean: bool,
    ) -> Result<RawAlignment, AlignmentError> {
        match strand {
            Strand::Forward => {
                self.align_raw_fast(input.query, input.contig, config, probe, query_clean)
            }
            Strand::Reverse => {
                if reverse_direct(input, config, probe, query_clean) {
                    return self.align_narrow(
                        input.query,
                        input.contig,
                        config,
                        query_clean,
                        true,
                        probe.guide_points(),
                    );
                }
                let mut reverse = std::mem::take(&mut self.reverse);
                reverse_complement_into(input.contig, &mut reverse);
                let result = self.align_raw_fast(input.query, &reverse, config, probe, query_clean);
                self.reverse = reverse;
                result
            }
        }
    }

    /// As `align_raw_probed` for a call that `reverse_direct` leaves to the oriented path, on a
    /// window slice the caller already oriented on its strand.
    pub(in crate::align) fn align_raw_oriented(
        &mut self,
        query: &[u8],
        target: &[u8],
        config: AlignmentConfig,
        probe: WfaProbe<'_>,
        query_clean: bool,
    ) -> Result<RawAlignment, AlignmentError> {
        self.align_raw_fast(query, target, config, probe, query_clean)
    }

    fn align_raw_fast(
        &mut self,
        query: &[u8],
        contig: &[u8],
        config: AlignmentConfig,
        probe: WfaProbe<'_>,
        query_clean: bool,
    ) -> Result<RawAlignment, AlignmentError> {
        let min_step_loss =
            (-i64::from(config.mismatch_score)).min(-i64::from(config.gap_extend_score));
        let can_trim = !query_clean
            && query.len() >= 64
            && !contig.is_empty()
            && min_step_loss > 0
            && config.validate().is_ok()
            && config.max_cells > (config.band_width as usize).saturating_add(1);

        if can_trim {
            let (q0, prefix_best, left_dead) = self
                .trim_spacer_dead(query, contig, config, probe.left, false)
                .unwrap_or_else(|| {
                    let lead = query.iter().take_while(|&&b| !is_known_base(b)).count();
                    (lead, 0, false)
                });
            let (q1, suffix_best, right_dead) = self
                .trim_spacer_dead(query, contig, config, probe.right, true)
                .filter(|&(start, _, _)| start > q0)
                .unwrap_or_else(|| {
                    let tail = query[q0..]
                        .iter()
                        .rev()
                        .take_while(|&&b| !is_known_base(b))
                        .count();
                    (query.len() - tail, 0, false)
                });

            if (q0 > 0 || q1 < query.len())
                && q0 < q1
                && let Some((c_lo, c_hi, sub_d0)) = band_contig_span(q0, q1, contig.len(), config)
                && c_lo < c_hi
            {
                let sub_q = &query[q0..q1];
                let sub_c = &contig[c_lo..c_hi];
                let sub_cfg = AlignmentConfig {
                    diagonal_offset: sub_d0,
                    ..config
                };
                let trimmed_raw = if let Some(exact) =
                    exact_trimmed_match(sub_q, sub_c, sub_cfg, probe, Some((q0, c_lo)))
                {
                    Ok(exact)
                } else {
                    let mut shifted = Vec::new();
                    if let Some(points) = probe.anchor {
                        for &(row, col) in points {
                            if row >= q0 && row + 8 <= q1 && col >= c_lo && col + 8 <= c_hi {
                                shifted.push((row - q0, col - c_lo));
                            }
                        }
                    }
                    let mut shifted_guide = Vec::new();
                    for &(row, col) in probe.guide_points() {
                        if row >= q0 && row < q1 && col >= c_lo && col < c_hi {
                            shifted_guide.push((row - q0, col - c_lo));
                        }
                    }
                    let trimmed_probe = WfaProbe {
                        anchor: (!shifted.is_empty()).then_some(shifted.as_slice()),
                        guide: shifted_guide.as_slice(),
                        ..probe.trimmed(q0, query.len() - q1)
                    };
                    if let Some(raw) = self.split_alignment(sub_q, sub_c, sub_cfg, trimmed_probe) {
                        Ok(raw)
                    } else if sub_q.len().min(sub_c.len()) >= 512
                        && sub_q.len().max(sub_c.len()) <= 65_536
                        && self.trim_memo.config == sub_cfg
                        && self.trim_memo.cap == trimmed_probe.cap
                        && self.trim_memo.query.as_slice() == sub_q
                        && self.trim_memo.contig.as_slice() == sub_c
                        && let Some(raw) = &self.trim_memo.raw
                    {
                        Ok(raw.copy_reserved())
                    } else {
                        let res = self.align_core_fast(sub_q, sub_c, sub_cfg, trimmed_probe, false);
                        if sub_q.len().min(sub_c.len()) >= 512
                            && sub_q.len().max(sub_c.len()) <= 65_536
                            && let Ok(raw) = &res
                        {
                            self.trim_memo.query.clear();
                            self.trim_memo.query.extend_from_slice(sub_q);
                            self.trim_memo.contig.clear();
                            self.trim_memo.contig.extend_from_slice(sub_c);
                            self.trim_memo.config = sub_cfg;
                            self.trim_memo.cap = trimmed_probe.cap;
                            self.trim_memo.raw = Some(raw.copy_reserved());
                        }
                        res
                    }
                };
                if let Ok(mut raw) = trimmed_raw
                    && raw.score > prefix_best
                    && raw.score > suffix_best
                {
                    raw.query_interval = (raw.query_interval.0 + q0, raw.query_interval.1 + q0);
                    raw.contig_interval =
                        (raw.contig_interval.0 + c_lo, raw.contig_interval.1 + c_lo);
                    raw.dead_sides = u8::from(left_dead) | (u8::from(right_dead) << 1);
                    return Ok(raw);
                }
                return self.align_narrow(
                    query,
                    contig,
                    config,
                    query_clean,
                    false,
                    probe.guide_points(),
                );
            }
        }

        if let Some(raw) = self.split_alignment(query, contig, config, probe) {
            return Ok(raw);
        }
        self.align_core_fast(query, contig, config, probe, query_clean)
    }

    fn align_core_fast(
        &mut self,
        query: &[u8],
        contig: &[u8],
        config: AlignmentConfig,
        probe: WfaProbe,
        query_clean: bool,
    ) -> Result<RawAlignment, AlignmentError> {
        let max_penalty = probe.penalty(query.len(), config);
        // DP grows runs from an empty vector. The trimmed and local WFA paths
        // instead return an exactly sized vector, charged differently by fragment limits.
        let exact = || {
            if config.max_cells <= config.band_width as usize {
                return None;
            }
            config.validate().ok()?;
            exact_trimmed_match(query, contig, config, probe, None)
        };
        if max_penalty == 0 {
            if let Some(raw) = exact() {
                return Ok(raw);
            }
            return self.align_narrow(
                query,
                contig,
                config,
                query_clean,
                false,
                probe.guide_points(),
            );
        }
        let diagonals = (config.band_width as usize)
            .saturating_mul(2)
            .saturating_add(1);
        let max_pool = (max_penalty as usize)
            .saturating_mul(diagonals)
            .saturating_mul(3)
            .clamp(2_048, 196_608);
        let mut folded = std::mem::take(&mut self.folded);
        let clean =
            (query_clean || crate::align::known_bases(query)) && crate::align::known_bases(contig);
        let pair = if clean {
            (query, contig)
        } else {
            wfa::fold_ordered::<false, false>(query, contig, &mut folded, self.backend.vector());
            folded.split_at(query.len())
        };
        // Screen unanchored probes with O(N/32) witness_score so low-identity inputs skip WFA
        // and high-identity inputs run WFA without paying for an upfront DP pass.
        let mut bound = None;
        let try_wfa = if probe.anchor.is_none()
            && let Some(floor) = wfa::local_floor(query.len(), contig.len(), config, max_penalty)
        {
            let guide = probe.guide_points();
            let score = driver::witness_oriented::<false>(
                pair.0,
                pair.1,
                config,
                guide,
                self.backend.vector(),
            );
            bound = Some(score);
            i64::from(score) >= floor
                || (guide.is_empty()
                    && wfa::may_reach_floor(pair.0, pair.1, config, max_penalty, clean))
        } else {
            true
        };
        let wfa_out = if try_wfa {
            wfa::wfa_local_fast(
                &mut self.wfa,
                pair.0,
                pair.1,
                config,
                max_penalty,
                max_pool,
                true,
            )
        } else {
            Ok(None)
        };
        let result = match wfa_out {
            Ok(Some(raw)) => Ok(raw),
            Err(error) => Err(error),
            Ok(None) => {
                if let Some(raw) = exact() {
                    self.folded = folded;
                    return Ok(raw);
                }
                // Reuse the comparison bytes. Only the direction of the contig changes.
                let (query, contig) = if clean {
                    reverse_into::<false>(contig, &mut folded, self.backend.vector());
                    (query, folded.as_slice())
                } else {
                    folded[query.len()..].reverse();
                    folded.split_at(query.len())
                };
                self.align_narrow_with(query, contig, config, probe.guide_points(), bound)
            }
        };
        self.folded = folded;
        result
    }

    /// Upper bound (or exact banded DP maximum) on the score of any local alignment confined to
    /// `query[q_lo..q_hi]` within `config`'s band against `contig`.
    fn flank_max_score(
        &mut self,
        query: &[u8],
        contig: &[u8],
        q_lo: usize,
        q_hi: usize,
        config: AlignmentConfig,
        barrier: i64,
    ) -> Option<i32> {
        let len = q_hi - q_lo;
        if len == 0 {
            return Some(0);
        }
        let max_possible = (len as i64).saturating_mul(i64::from(config.match_score));
        if max_possible < barrier {
            return i32::try_from(max_possible).ok();
        }
        let (c_lo, c_hi, sub_d0) = band_contig_span(q_lo, q_hi, contig.len(), config)?;
        if c_lo >= c_hi {
            return Some(0);
        }
        let sub_cfg = AlignmentConfig {
            diagonal_offset: sub_d0,
            ..config
        };
        self.flank_upper_bound(
            &query[q_lo..q_hi],
            &contig[c_lo..c_hi],
            sub_cfg,
            barrier,
            false,
        )
        .ok()
        .map(|(score, _)| score)
    }

    /// Only the innermost complete spacer can discard all adjacent contigs in one pass.
    #[cfg(test)]
    fn trim_spacer(
        &mut self,
        query: &[u8],
        contig: &[u8],
        config: AlignmentConfig,
        reach: usize,
        right: bool,
    ) -> Option<(usize, i32)> {
        self.trim_spacer_dead(query, contig, config, reach, right)
            .map(|(cut, best, _)| (cut, best))
    }

    /// As `trim_spacer`, also returning whether the certified spacer spans at least 64 bases.
    fn trim_spacer_dead(
        &mut self,
        query: &[u8],
        contig: &[u8],
        config: AlignmentConfig,
        reach: usize,
        right: bool,
    ) -> Option<(usize, i32, bool)> {
        const MIN_DEAD_FLANK: usize = 512;
        const FULL_SPACER: usize = 64;
        let (start, end) = inner_spacer(query, reach.max(MIN_DEAD_FLANK), right)?;
        let (lo, hi, cut) = if right {
            (end, query.len(), start)
        } else {
            (0, start, end)
        };
        let len = hi - lo;
        if len > 8_192 || len >= query.len() {
            return None;
        }
        let full = end - start >= FULL_SPACER;
        let deltas = crossing_deltas(end - start, config);
        if len <= 512 {
            let (best, exit) = self.flank_crossing(query, contig, lo, hi, config, right, deltas)?;
            return (exit < 0).then_some((cut, best, full));
        }
        self.trim_pieces(query, contig, (lo, hi), config, right, deltas)
            .map(|best| (cut, best, full))
    }

    /// Proves a flank dead piece-by-piece across internal spacers, from outer edge inward.
    fn trim_pieces(
        &mut self,
        query: &[u8],
        contig: &[u8],
        (lo, hi): (usize, usize),
        config: AlignmentConfig,
        right: bool,
        final_deltas: (i64, i64),
    ) -> Option<i32> {
        const MAX_PIECE: usize = 2_048;
        let mut max_best = 0i32;
        if !right {
            let mut pos = lo;
            while pos < hi {
                let (p_hi, next_pos, deltas) = match edge_spacer(&query[pos..hi], false) {
                    Some((rel_lo, rel_hi)) => (
                        pos + rel_lo,
                        pos + rel_hi,
                        crossing_deltas(rel_hi - rel_lo, config),
                    ),
                    None => (hi, hi, final_deltas),
                };
                if p_hi - pos > MAX_PIECE {
                    return None;
                }
                let (best, exit) =
                    self.flank_crossing(query, contig, pos, p_hi, config, false, deltas)?;
                if exit >= 0 {
                    return None;
                }
                max_best = max_best.max(best);
                pos = next_pos;
            }
        } else {
            let mut pos = hi;
            while pos > lo {
                let (p_lo, next_pos, deltas) = match edge_spacer(&query[lo..pos], true) {
                    Some((rel_lo, rel_hi)) => (
                        lo + rel_hi,
                        lo + rel_lo,
                        crossing_deltas(rel_hi - rel_lo, config),
                    ),
                    None => (lo, lo, final_deltas),
                };
                if pos - p_lo > MAX_PIECE {
                    return None;
                }
                let (best, exit) =
                    self.flank_crossing(query, contig, p_lo, pos, config, true, deltas)?;
                if exit >= 0 {
                    return None;
                }
                max_best = max_best.max(best);
                pos = next_pos;
            }
        }
        Some(max_best)
    }

    /// Certifies whether `query[q_lo..q_hi]` is blocked by a `spacer_len` unknown run,
    /// returning `Some(flank_best)` when no path can cross with positive score.
    #[allow(clippy::too_many_arguments)]
    pub(in crate::align) fn flank_dead(
        &mut self,
        query: &[u8],
        contig: &[u8],
        q_lo: usize,
        q_hi: usize,
        config: AlignmentConfig,
        reverse_flank: bool,
        spacer_len: usize,
    ) -> Option<i32> {
        let deltas = crossing_deltas(spacer_len, config);
        let (best, exit) =
            self.flank_crossing(query, contig, q_lo, q_hi, config, reverse_flank, deltas)?;
        (exit < 0).then_some(best)
    }

    /// Computes `(flank_best, exit_score)` for `query[q_lo..q_hi]` adjacent to an unknown run.
    /// `exit_score < 0` certifies that no path can cross the unknown run with positive score.
    #[allow(clippy::too_many_arguments)]
    fn flank_crossing(
        &mut self,
        query: &[u8],
        contig: &[u8],
        q_lo: usize,
        q_hi: usize,
        config: AlignmentConfig,
        reverse_flank: bool,
        (delta_md, delta_i): (i64, i64),
    ) -> Option<(i32, i64)> {
        let len = q_hi - q_lo;
        if len == 0 {
            return Some((0, delta_i));
        }
        let barrier = delta_i.saturating_neg();
        let max_possible = (len as i64).saturating_mul(i64::from(config.match_score));
        if max_possible < barrier {
            return i32::try_from(max_possible)
                .ok()
                .map(|best| (best, max_possible.saturating_add(delta_i)));
        }
        let (c_lo, c_hi, sub_d0) = band_contig_span(q_lo, q_hi, contig.len(), config)?;
        if c_lo >= c_hi {
            return Some((0, delta_i));
        }
        let (sub_q, sub_c) = (&query[q_lo..q_hi], &contig[c_lo..c_hi]);
        let diagonal_offset = if reverse_flank {
            i64::try_from(sub_c.len())
                .ok()?
                .checked_sub(i64::try_from(sub_q.len()).ok()?)?
                .checked_sub(sub_d0)?
        } else {
            sub_d0
        };
        let sub_cfg = AlignmentConfig {
            diagonal_offset,
            ..config
        };
        let (flank_best, exit) = self
            .flank_upper_bound(sub_q, sub_c, sub_cfg, barrier, reverse_flank)
            .ok()?;
        let exit_score = i64::from(exit[0].max(exit[1]))
            .saturating_add(delta_md)
            .max(i64::from(exit[2]).saturating_add(delta_i));
        Some((flank_best, exit_score))
    }
}

/// Exact maximum score deltas `(delta_md, delta_i)` across `u_len` unknown query bases.
fn crossing_deltas(u_len: usize, config: AlignmentConfig) -> (i64, i64) {
    let (u, x, o, e) = (
        u_len as i64,
        i64::from(config.mismatch_score),
        i64::from(config.gap_open_score),
        i64::from(config.gap_extend_score),
    );
    let delta_i = u.saturating_mul(x.max(e));
    let delta_md = u
        .saturating_mul(x)
        .max(o.saturating_add(u.saturating_mul(e)));
    (delta_md, delta_i)
}

/// Certifies an exact ungapped match of the full shorter slice at the earliest band diagonal.
fn exact_trimmed_match(
    query: &[u8],
    contig: &[u8],
    config: AlignmentConfig,
    probe: WfaProbe<'_>,
    trimmed: Option<(usize, usize)>,
) -> Option<RawAlignment> {
    let (q0, c_lo) = trimmed.unwrap_or_default();
    let (m, n) = (query.len(), contig.len());
    if m == 0 || n == 0 || config.mismatch_score >= 0 || config.gap_extend_score >= 0 {
        return None;
    }
    let band = i64::from(config.band_width);
    let points = probe.guide_points();
    let pick = |d_min: i64, d_max: i64| {
        points
            .iter()
            .find_map(|&(row, col)| {
                (row >= q0 && row < q0 + m && col >= c_lo && col < c_lo + n)
                    .then(|| (col - c_lo) as i64 - (row - q0) as i64)
            })
            .filter(|&d| (d_min..=d_max).contains(&d))
            .unwrap_or_else(|| config.diagonal_offset.clamp(d_min, d_max))
    };
    let no_earlier = |haystack: &[u8], needle: &[u8]| -> bool {
        if let Some(word) = needle.first_chunk::<12>() {
            let clean = crate::align::known_bases(haystack);
            wfa::count_word(haystack, word, clean) == 0
        } else {
            !haystack
                .windows(needle.len())
                .any(|w| w.eq_ignore_ascii_case(needle))
        }
    };
    if m <= n {
        let d_min = config.diagonal_offset.saturating_sub(band).max(0);
        let d_max = config
            .diagonal_offset
            .saturating_add(band)
            .min((n - m) as i64);
        if d_min > d_max {
            return None;
        }
        let d = pick(d_min, d_max) as usize;
        if contig.get(d..d + m) != Some(query) || !crate::align::known_bases(query) {
            return None;
        }
        let min_d = d_min as usize;
        if d > min_d && !no_earlier(&contig[min_d..d + m.min(12) - 1], query) {
            return None;
        }
        let score = i32::try_from(m).ok()?.checked_mul(config.match_score)?;
        let mut runs = Vec::with_capacity(usize::from(trimmed.is_some()));
        crate::align::cigar::push_run_len(&mut runs, EditOperation::Match, m as u64);
        return Some(RawAlignment {
            score,
            query_interval: (0, m),
            contig_interval: (d, d + m),
            runs,
            dead_sides: 0,
        });
    }
    let d_min = config
        .diagonal_offset
        .saturating_sub(band)
        .max(-((m - n) as i64));
    let d_max = config.diagonal_offset.saturating_add(band).min(0);
    if d_min > d_max {
        return None;
    }
    let r = (-pick(d_min, d_max)) as usize;
    if query.get(r..r + n) != Some(contig) || !crate::align::known_bases(contig) {
        return None;
    }
    let min_r = (-d_max) as usize;
    if r > min_r && !no_earlier(&query[min_r..r + n.min(12) - 1], contig) {
        return None;
    }
    let score = i32::try_from(n).ok()?.checked_mul(config.match_score)?;
    let mut runs = Vec::with_capacity(usize::from(trimmed.is_some()));
    crate::align::cigar::push_run_len(&mut runs, EditOperation::Match, n as u64);
    Some(RawAlignment {
        score,
        query_interval: (r, r + n),
        contig_interval: (0, n),
        runs,
        dead_sides: 0,
    })
}

/// First (when `!from_right`) or last (when `from_right`) run of >= 16 unknown bases in `slice`.
fn edge_spacer(slice: &[u8], from_right: bool) -> Option<(usize, usize)> {
    const MIN_RUN: usize = 16;
    let len = slice.len();
    if len < MIN_RUN {
        return None;
    }
    let known = |at: usize| is_known_base(slice[if from_right { len - 1 - at } else { at }]);
    let mut pos = MIN_RUN - 1;
    while pos < len {
        if known(pos) {
            pos += MIN_RUN;
            continue;
        }
        let mut start = pos;
        while start > 0 && !known(start - 1) {
            start -= 1;
        }
        let mut end = pos + 1;
        while end < len && !known(end) {
            end += 1;
        }
        if end - start >= MIN_RUN {
            return Some(if from_right {
                (len - end, len - start)
            } else {
                (start, end)
            });
        }
        pos = end + MIN_RUN - 1;
    }
    None
}

#[inline(always)]
fn is_known_base(byte: u8) -> bool {
    matches!(byte | 0x20, b'a' | b'c' | b'g' | b't')
}

/// Scans from the inner limit toward the chosen end. Each complete run spans a sampled base.
fn inner_spacer(query: &[u8], limit: usize, right: bool) -> Option<(usize, usize)> {
    const MIN_DEAD_RUN: usize = 16;
    let len = query.len();
    let known = |at: usize| is_known_base(query[if right { len - 1 - at } else { at }]);
    let limit = limit.min(len);
    let mut pos = limit.checked_sub(MIN_DEAD_RUN)?;
    loop {
        if known(pos) {
            pos = pos.checked_sub(MIN_DEAD_RUN)?;
            continue;
        }
        let (mut start, mut end) = (pos, pos + 1);
        while start > 0 && !known(start - 1) {
            start -= 1;
        }
        while end < len && end <= limit && !known(end) {
            end += 1;
        }
        if end <= limit && end - start >= MIN_DEAD_RUN {
            return Some(if right {
                (len - end, len - start)
            } else {
                (start, end)
            });
        }
        pos = start.checked_sub(MIN_DEAD_RUN)?;
    }
}

/// Exact contig slice `[c_lo..c_hi]` and shifted diagonal offset covering every cell in
/// `config`'s band for query rows `q_lo..=q_hi`.
pub(in crate::align) fn band_contig_span(
    q_lo: usize,
    q_hi: usize,
    contig_len: usize,
    config: AlignmentConfig,
) -> Option<(usize, usize, i64)> {
    let d0 = config.diagonal_offset;
    let b = i64::from(config.band_width);
    let q_lo_i = i64::try_from(q_lo).ok()?;
    let q_hi_i = i64::try_from(q_hi).ok()?;
    let n_i = i64::try_from(contig_len).ok()?;
    let c_lo = q_lo_i.checked_add(d0)?.checked_sub(b)?.clamp(0, n_i) as usize;
    let c_hi = q_hi_i.checked_add(d0)?.checked_add(b)?.clamp(0, n_i) as usize;
    let sub_d0 = d0.checked_add(q_lo_i)?.checked_sub(c_lo as i64)?;
    Some((c_lo, c_hi, sub_d0))
}

/// The alignment of `raw` in the positions of `input`: contig positions on the forward strand.
pub(in crate::align) fn finish(
    raw: RawAlignment,
    input: AlignmentInput<'_>,
    strand: Strand,
) -> Result<Alignment, AlignmentError> {
    let (start, end) = raw.contig_interval;
    let (start, end) = match strand {
        Strand::Forward => (start, end),
        Strand::Reverse => (input.contig.len() - end, input.contig.len() - start),
    };
    let shift = |offset: u64, position: usize| {
        u64::try_from(position)
            .ok()
            .and_then(|position| offset.checked_add(position))
            .ok_or(AlignmentError::LengthOverflow)
    };
    let alignment = Alignment {
        score: raw.score,
        strand,
        query_interval: Interval::new(
            shift(input.query_offset, raw.query_interval.0)?,
            shift(input.query_offset, raw.query_interval.1)?,
        )?,
        contig_interval: Interval::new(
            shift(input.contig_offset, start)?,
            shift(input.contig_offset, end)?,
        )?,
        runs: raw.runs,
    };
    alignment.validate()?;
    Ok(alignment)
}

/// Complements clean upper-case `ACGT` bases in forward order into `output`.
fn complement_known_into(sequence: &[u8], output: &mut Vec<u8>, vector: bool) {
    output.clear();
    output.reserve(sequence.len());
    #[cfg(target_arch = "x86_64")]
    if vector {
        // SAFETY: AVX2 support verified by `vector` and `output` has room for `sequence.len()`.
        unsafe { complement_known_avx2(sequence, output) };
    }
    #[cfg(not(target_arch = "x86_64"))]
    let _ = vector;
    output.extend(sequence[output.len()..].iter().map(|&base| match base {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        _ => b'A',
    }));
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn complement_known_avx2(sequence: &[u8], output: &mut Vec<u8>) {
    use std::arch::x86_64::*;
    let table = _mm256_broadcastsi128_si256(_mm_setr_epi8(
        0, b'T' as i8, 0, b'G' as i8, b'A' as i8, 0, 0, b'C' as i8, 0, 0, 0, 0, 0, 0, 0, 0,
    ));
    let dst = output.as_mut_ptr();
    let mut offset = 0usize;
    while offset + 32 <= sequence.len() {
        // SAFETY: `offset + 32 <= sequence.len()` and `output` reserved `sequence.len()` bytes.
        unsafe {
            let block = _mm256_loadu_si256(sequence.as_ptr().add(offset).cast());
            _mm256_storeu_si256(dst.add(offset).cast(), _mm256_shuffle_epi8(table, block));
        }
        offset += 32;
    }
    // SAFETY: `0..offset` was initialized above.
    unsafe { output.set_len(offset) };
}

/// Whether `align_raw_probed` aligns a reverse-strand input with the direct reverse kernel on the
/// forward window. Every other call aligns the window as oriented on its strand.
pub(in crate::align) fn reverse_direct(
    input: AlignmentInput<'_>,
    config: AlignmentConfig,
    probe: WfaProbe<'_>,
    query_clean: bool,
) -> bool {
    probe.anchor.is_none()
        && probe.penalty(input.query.len(), config) == 0
        && input.query.len() > input.contig.len()
        && (query_clean || input.query.len() < 64)
}

/// Writes the reverse complement of `sequence` into `output`, so the kernel can reuse it.
pub(in crate::align) fn reverse_complement_into(sequence: &[u8], output: &mut Vec<u8>) {
    reverse_into::<true>(sequence, output, Backend::Detected.vector());
}

fn reverse_into<const COMPLEMENT: bool>(sequence: &[u8], output: &mut Vec<u8>, vector: bool) {
    output.clear();
    output.reserve(sequence.len());
    #[cfg(target_arch = "x86_64")]
    if vector {
        // SAFETY: the caller checked AVX2 support and we reserved space for the whole sequence.
        unsafe { reverse_blocks::<COMPLEMENT>(sequence, output) };
    }
    #[cfg(not(target_arch = "x86_64"))]
    let _ = vector;
    let tail = sequence[..sequence.len() - output.len()]
        .iter()
        .rev()
        .copied();
    if COMPLEMENT {
        output.extend(tail.map(crate::seeds::complement));
    } else {
        output.extend(tail);
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
fn reverse_block(block: std::arch::x86_64::__m256i) -> std::arch::x86_64::__m256i {
    use std::arch::x86_64::*;
    let order = _mm256_broadcastsi128_si256(_mm_setr_epi8(
        15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0,
    ));
    _mm256_permute4x64_epi64::<0x4e>(_mm256_shuffle_epi8(block, order))
}

/// # Safety
/// Callers must enable AVX2 and reserve at least `sequence.len()` spare bytes in `output`.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn reverse_blocks<const COMPLEMENT: bool>(sequence: &[u8], output: &mut Vec<u8>) {
    use std::arch::x86_64::*;
    let complements = _mm256_broadcastsi128_si256(_mm_setr_epi8(
        0, b'T' as i8, 0, b'G' as i8, b'A' as i8, 0, 0, b'C' as i8, 0, 0, 0, 0, 0, 0, 0, 0,
    ));
    for chunk in sequence.rchunks_exact(32) {
        // SAFETY: the chunk contains 32 bytes and the output has room for the entire sequence.
        let mut block = unsafe { _mm256_loadu_si256(chunk.as_ptr().cast()) };
        if COMPLEMENT {
            let upper = _mm256_and_si256(block, _mm256_set1_epi8(!0x20));
            let expected = _mm256_shuffle_epi8(wfa::expected_bases(), upper);
            if _mm256_movemask_epi8(_mm256_cmpeq_epi8(upper, expected)) != -1 {
                output.extend(chunk.iter().rev().copied().map(crate::seeds::complement));
                continue;
            }
            block = _mm256_shuffle_epi8(complements, upper);
        }
        let start = output.len();
        // SAFETY: each complete chunk appends 32 initialized bytes inside the reserved capacity.
        unsafe {
            _mm256_storeu_si256(output.as_mut_ptr().add(start).cast(), reverse_block(block));
            output.set_len(start + 32);
        }
    }
}
