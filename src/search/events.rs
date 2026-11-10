//! What a search reports while it runs: one event each time an entry changes its state.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::align_stage::{AlignStageError, AlignedEntry};
use super::control::Stopped;
use super::error::SearchError;
use super::{ContigWindows, LocatedEntry};
use crate::align::{EditRun, Interval};
use crate::decide::{Fragment, SelectedFragment};
use crate::index::Contig;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/// A stage of the search; as the last stage of a search it is its level.
#[derive(
    Clone,
    Copy,
    Debug,
    Deserialize,
    Eq,
    Hash,
    Ord,
    PartialEq,
    PartialOrd,
    Serialize,
    clap::ValueEnum,
)]
#[serde(rename_all = "snake_case")]
pub enum SearchStage {
    /// Stage 1: the entries that may hold the query
    Sketch,
    /// Stage 2: where in those entries the query may lie
    Locate,
    /// Stage 3: aligned and decided entries
    Align,
}

/// Why an entry left the search before it was confirmed.
#[derive(Clone, Copy, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum DropReason {
    /// The coverage bound fell below the requested query coverage.
    CoverageBound,
    /// The locator part holds none of the entry's seed hits, so there is nothing to align.
    NoSeedHits,
    /// The alignments of the entry do not reach the decision rule.
    Decision,
    /// Aligning the entry needs more memory or work than a limit of stage 3 allows, as when a
    /// periodic query meets many periodic regions. The entry is not decided, so the search ends
    /// `ResourceIncomplete`.
    ResourceLimit,
}

/// A change of one entry's state; the events of an entry arrive in order. Past stage 1, every
/// possible entry ends with one of `Located` (at the locate level), `Confirmed`, `Dropped` or
/// `Unfinished`.
#[derive(Clone, Debug, PartialEq)]
pub enum EntryEvent {
    /// Stage 1 kept the entry.
    Possible {
        entry: u32,
        coverage_bound: u64,
        containment_estimate: f64,
    },
    /// Stage 2 found where to align the entry. At the locate level the map holds the contigs of
    /// the alignment windows, by contig index; else it is empty.
    Located(LocatedEntry, BTreeMap<u32, Contig>),
    /// Stage 3 aligned the entry and it qualifies; the decision holds its mosaic, and `contigs`
    /// the contigs that its fragments refer to, by contig index.
    Confirmed {
        aligned: Box<AlignedEntry>,
        contigs: BTreeMap<u32, Contig>,
    },
    /// The entry left the search at `stage`.
    Dropped {
        entry: u32,
        stage: SearchStage,
        reason: DropReason,
    },
    /// The search ended before `stage` finished for the entry, so the entry is not decided.
    Unfinished { entry: u32, stage: SearchStage },
}

impl EntryEvent {
    /// The entry the event is about.
    pub fn entry(&self) -> u32 {
        match self {
            Self::Possible { entry, .. }
            | Self::Dropped { entry, .. }
            | Self::Unfinished { entry, .. } => *entry,
            Self::Located(located, _) => located.entry,
            Self::Confirmed { aligned, .. } => aligned.entry,
        }
    }

    /// The bytes the event holds, about: its own size and the capacities of its lists, with 64
    /// bytes for each contig of a map.
    pub fn held_bytes(&self) -> u64 {
        let contigs = |contigs: &BTreeMap<u32, Contig>| {
            (contigs.values())
                .map(|contig| 64 + contig.name.capacity())
                .sum::<usize>()
        };
        let fragment = |fragment: &Fragment| {
            fragment.query_segments.capacity() * size_of::<Interval>()
                + fragment.alignment.runs.capacity() * size_of::<EditRun>()
        };
        let held = match self {
            Self::Located(located, map) => {
                let windows = &located.alignment_windows;
                let ranges = (windows.iter())
                    .map(|windows| windows.ranges.capacity() * 16)
                    .sum::<usize>();
                windows.capacity() * size_of::<ContigWindows>() + ranges + contigs(map)
            }
            Self::Confirmed {
                aligned,
                contigs: map,
            } => {
                let mosaic = &aligned.decision.mosaic;
                let intervals = mosaic.covered_intervals.capacity() + mosaic.gaps.capacity();
                let lists = mosaic.primary.capacity() * size_of::<SelectedFragment>()
                    + mosaic.alternatives.capacity() * size_of::<Fragment>();
                let primary = mosaic.primary.iter().map(|selected| &selected.fragment);
                let fragments = primary
                    .chain(&mosaic.alternatives)
                    .map(fragment)
                    .sum::<usize>();
                let limit = aligned
                    .limited
                    .as_ref()
                    .map_or(0, |limited| limited.limit.capacity());
                size_of::<AlignedEntry>()
                    + intervals * size_of::<Interval>()
                    + lists
                    + fragments
                    + limit
                    + contigs(map)
            }
            _ => 0,
        };
        (size_of::<Self>() + held) as u64
    }
}

/// How a search ended. Only `Complete` means every possible entry was decided.
#[derive(Debug)]
pub enum Completion {
    Complete,
    /// Every other entry was decided, but at least one was dropped for a resource limit, so a
    /// qualifying entry may be missing.
    ResourceIncomplete,
    Stopped(Stopped),
    /// A stage failed for one entry, for example reading the index or aligning; the entries not
    /// yet decided are unfinished.
    Failed(SearchError),
}

impl From<SearchError> for Completion {
    fn from(error: SearchError) -> Self {
        match error {
            SearchError::Stopped(stopped)
            | SearchError::Align(AlignStageError::Stopped(stopped)) => Self::Stopped(stopped),
            error => Self::Failed(error),
        }
    }
}
