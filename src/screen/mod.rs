//! The reverse direction: small sequences form the index and large assemblies stream past it once.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

mod assembly;
mod batch;
mod contig_output;
mod decision;
mod dedup;
#[cfg(test)]
mod forward_tests;
mod fragments;
mod key_filter;
mod records;
mod survey;
#[cfg(test)]
mod tests;
mod turn;

pub use assembly::{EntrySink, Screener};
pub use key_filter::{FILTER_WARNING_BYTES, KeyFilter};
pub use records::{
    AcceptFilter, AssemblyFailure, AssemblySummary, CompactEntry, ScreenContig, ScreenEntry,
};

use crate::align::AlignmentError;
use crate::decide::{DecideError, DecisionRule};
use crate::index::IndexError;
use crate::loss::LossError;
use crate::search::{AlignStageConfig, AlignStageError};
use crate::search::{SearchError, Stopped};
use crate::seeds::SeedError;
use contig_output::{RetainedContig, write_contigs, write_retained_contigs};
use std::path::PathBuf;
use thiserror::Error;

/// Why an assembly could not be screened.
#[derive(Debug, Error)]
pub enum ScreenError {
    /// An assembly cannot be read.
    #[error("bad assembly: {0}")]
    Input(String),
    /// A setting of the screen is out of range.
    #[error("invalid screen setting: {0}")]
    InvalidConfig(&'static str),
    #[error(transparent)]
    Io(#[from] std::io::Error),
    #[error(transparent)]
    Index(#[from] IndexError),
    #[error(transparent)]
    Search(#[from] SearchError),
    #[error(transparent)]
    AlignStage(#[from] AlignStageError),
    #[error(transparent)]
    Decide(#[from] DecideError),
    #[error(transparent)]
    Alignment(#[from] AlignmentError),
    #[error(transparent)]
    Stopped(#[from] Stopped),
    #[error(transparent)]
    Seeds(#[from] SeedError),
    #[error(transparent)]
    Loss(#[from] LossError),
}

/// The settings of a screen.
#[derive(Clone, Debug, PartialEq)]
pub struct ScreenConfig {
    /// The decision of an entry contig over the contigs of an assembly; its contig limits apply
    /// to the assembly contigs.
    pub rule: DecisionRule,
    /// Stage 3. Batches are linear queries.
    pub align: AlignStageConfig,
    /// Bases added on each side of a candidate bin to make an alignment window.
    pub flank: u64,
    /// Bases of contigs searched together, and the longest piece of a contig.
    pub batch_bases: usize,
    /// An assembly contig counts only for the entry contigs closest to it: those whose score
    /// (aligned share of the contig times identity) is within this margin of its best one.
    /// `None` counts it for every entry contig that it qualifies for.
    pub closest_margin: Option<f64>,
    /// A folder for the contigs of the reported entries (or, with `survey_only`, of the kept
    /// entries): one gzip FASTA for each assembly.
    pub contig_dir: Option<PathBuf>,
    /// Stop after the survey: no alignments and no reported entries, only the contig output.
    pub survey_only: bool,
    /// Walk the copies of low-complexity query k-mers, as `jam search` does. Off by default:
    /// matches found only through them mean little and can take very long.
    pub low_complexity_walks: bool,
    /// Byte cap for retaining hit batch pieces (and contigs for `--contig-dir`) in RAM during
    /// pass 1 to avoid re-reading and re-decompressing assembly files in pass 2.
    pub retained_bytes: usize,
    /// Deduplicate stage-3 alignments across candidate entries in the same batch whose located
    /// alignment windows have byte-for-byte identical bases and identical contig-edge flags.
    pub dedup_windows: bool,
    /// Optional in-process exact acceptance filter applied to reported entries before emission.
    pub accept: AcceptFilter,
    /// Keep an entry for stage 3 only when one assembly contig alone shares the seeds it needs.
    /// Set by `fast`, which trades a little recall for speed.
    pub contig_seeds: bool,
}

/// The narrowest band of sparse chains in a fast screen. The drift margin keeps every chain band
/// at least this wide, so a narrower setting aligns the same.
const FAST_BAND: u32 = 64;

/// Default per-assembly RAM cap for single-pass hit piece retention (128 MiB).
pub const DEFAULT_RETAINED_BYTES: usize = 128 << 20;

impl ScreenConfig {
    /// Bases by which the pieces of a long contig overlap: a flank on each side of a cut, so
    /// that a match near the cut is seeded and aligned as without the cut.
    fn overlap(&self) -> usize {
        (2 * self.flank as usize).min(self.batch_bases / 4)
    }

    /// The settings for `rule`. Every chain is aligned, as in a search, so that a fragmented
    /// copy near the identity limit is not lost.
    pub fn new(rule: DecisionRule) -> Self {
        Self {
            rule,
            align: AlignStageConfig::default(),
            flank: 8_192,
            batch_bases: 500_000,
            closest_margin: None,
            contig_dir: None,
            survey_only: false,
            low_complexity_walks: false,
            retained_bytes: DEFAULT_RETAINED_BYTES,
            dedup_windows: true,
            accept: AcceptFilter::default(),
            contig_seeds: false,
        }
    }

    /// The settings of a fast screen: an entry goes on to stage 3 only when one contig alone
    /// shares the seeds it needs, and sparse chains align in a band of 64 instead of 128
    /// diagonals. Entries near the limits can be missed or aligned shorter.
    pub fn fast(mut self) -> Self {
        self.contig_seeds = true;
        self.align.band.sparse_band = FAST_BAND;
        self
    }

    /// Checks that the settings make sense.
    pub fn validate(&self) -> Result<(), ScreenError> {
        self.rule.validate()?;
        self.align.validate()?;
        self.accept.validate()?;
        if self.flank == 0 {
            return Err(ScreenError::InvalidConfig("the flank must be at least 1"));
        }
        if !(1_000..u32::MAX as usize).contains(&self.batch_bases) {
            return Err(ScreenError::InvalidConfig(
                "batch bases must be from 1,000 to below 2^32",
            ));
        }
        if self
            .closest_margin
            .is_some_and(|margin| !(0.0..=1.0).contains(&margin))
        {
            return Err(ScreenError::InvalidConfig(
                "the closest margin must be from 0 to 1",
            ));
        }
        Ok(())
    }
}

impl Default for ScreenConfig {
    fn default() -> Self {
        Self::new(DecisionRule::default())
    }
}
