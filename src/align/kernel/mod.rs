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
pub(super) use endpoints::{EndpointWorkspace, PathEnd, affine_path};
use geometry::WaveCarry;
use waves::WaveChunk;
pub(super) use wfa::{WfaWorkspace, wfa_global};

/// The default limit of resident traceback cells of one pass.
const DEFAULT_MAX_CELLS: usize = 4_000_000;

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

/// Reusable buffers of the kernel. One workspace serves one thread; buffers keep their capacity
/// between alignments.
#[derive(Debug, Default)]
pub struct AlignmentWorkspace {
    backend: Backend,
    /// Traceback cells of the resident waves, two bytes each.
    compact_cells: Vec<u16>,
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
    operations: Vec<EditOperation>,
    /// The reverse complement of the contig window for the reverse strand.
    reverse: Vec<u8>,
    /// The query then the contig as compared bytes: known bases in lowercase, unknown ones as a
    /// code of their side.
    folded: Vec<u8>,
    /// Reusable query copy buffer for chain alignments across widening iterations.
    pub(in crate::align) chain_query: Vec<u8>,
    endpoint: endpoints::EndpointWorkspace,
    wfa: WfaWorkspace,
}

/// A local alignment in the positions of the oriented query and contig slices.
struct RawAlignment {
    score: i32,
    query_interval: (usize, usize),
    contig_interval: (usize, usize),
    runs: Vec<EditRun>,
}

impl AlignmentWorkspace {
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
            Strand::Reverse => {
                let mut reverse = std::mem::take(&mut self.reverse);
                reverse_complement_into(input.contig, &mut reverse);
                let result = self.align_raw(input.query, &reverse, config);
                self.reverse = reverse;
                result?
            }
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
        let raw = match strand {
            Strand::Forward => self.align_raw_fast(input.query, input.contig, config)?,
            Strand::Reverse => {
                let mut reverse = std::mem::take(&mut self.reverse);
                reverse_complement_into(input.contig, &mut reverse);
                let result = self.align_raw_fast(input.query, &reverse, config);
                self.reverse = reverse;
                result?
            }
        };
        finish(raw, input, strand)
    }

    fn align_raw_fast(
        &mut self,
        query: &[u8],
        contig: &[u8],
        config: AlignmentConfig,
    ) -> Result<RawAlignment, AlignmentError> {
        if query.len() >= 128 {
            let sub = config
                .match_score
                .saturating_sub(config.mismatch_score)
                .max(1);
            let max_penalty =
                ((query.len() as u64).saturating_mul(sub as u64) / 140).clamp(15, 220) as i32;
            let band_diags = 2usize
                .saturating_mul(config.band_width as usize)
                .saturating_add(1);
            let max_pool = (max_penalty as usize)
                .saturating_mul(band_diags)
                .saturating_mul(3)
                .clamp(2_048, 196_608);
            if let Some(raw) =
                wfa::wfa_local_fast(&mut self.wfa, query, contig, config, max_penalty, max_pool)?
            {
                return Ok(raw);
            }
        }
        self.align_raw(query, contig, config)
    }
}

/// The alignment of `raw` in the positions of `input`: contig positions on the forward strand.
fn finish(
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

/// Writes the reverse complement of `sequence` into `output`, so the kernel can reuse it.
fn reverse_complement_into(sequence: &[u8], output: &mut Vec<u8>) {
    output.clear();
    output.extend(
        sequence
            .iter()
            .rev()
            .map(|&base| crate::seeds::complement(base)),
    );
}
