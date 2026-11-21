//! Fragments: alignments placed on the query and on a contig of an entry.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::DecideError;
use crate::align::{Alignment, EditCounts, Interval};
use serde::Serialize;

/// Compact 16-byte cached `EditCounts`; `u32::MAX` in any lane falls back to `alignment.counts()`.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct CompactCounts {
    matches: u32,
    substitutions: u32,
    insertions: u32,
    deletions: u32,
}

impl CompactCounts {
    fn from_counts(counts: EditCounts) -> Self {
        let clamp = |value: u64| u32::try_from(value).unwrap_or(u32::MAX);
        Self {
            matches: clamp(counts.matches),
            substitutions: clamp(counts.substitutions),
            insertions: clamp(counts.insertions),
            deletions: clamp(counts.deletions),
        }
    }

    fn get(self, alignment: &Alignment) -> EditCounts {
        if self.matches == u32::MAX
            || self.substitutions == u32::MAX
            || self.insertions == u32::MAX
            || self.deletions == u32::MAX
        {
            return alignment.counts();
        }
        EditCounts {
            matches: u64::from(self.matches),
            substitutions: u64::from(self.substitutions),
            insertions: u64::from(self.insertions),
            deletions: u64::from(self.deletions),
        }
    }
}

/// An alignment placed on the query and on one contig of an entry. Over the end of a circular
/// query it has two query segments, up to the query end and from the query start.
#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct Fragment {
    /// The index of the contig within its entry.
    pub contig_index: u32,
    /// The query bases the alignment spans, in alignment order.
    pub query_segments: Vec<Interval>,
    /// The alignment, with its query interval moved to start inside the query.
    pub alignment: Alignment,
    /// Cached base counts of `alignment.runs`, avoiding repeated CIGAR scans.
    #[serde(skip_serializing)]
    counts: CompactCounts,
}

impl Fragment {
    /// A fragment on `contig_index` spanning `query_segments` with `alignment`.
    pub fn new(contig_index: u32, query_segments: Vec<Interval>, alignment: Alignment) -> Self {
        let counts = CompactCounts::from_counts(alignment.counts());
        Self {
            contig_index,
            query_segments,
            alignment,
            counts,
        }
    }

    /// A fragment whose `EditCounts` were already computed from `alignment.runs`.
    pub(super) fn with_counts(
        contig_index: u32,
        query_segments: Vec<Interval>,
        alignment: Alignment,
        counts: EditCounts,
    ) -> Self {
        debug_assert_eq!(counts, alignment.counts());
        Self {
            contig_index,
            query_segments,
            alignment,
            counts: CompactCounts::from_counts(counts),
        }
    }

    /// The cached base counts of `alignment.runs`.
    pub fn counts(&self) -> EditCounts {
        self.counts.get(&self.alignment)
    }

    /// The fragment of `alignment` on contig `contig_index`. A circular alignment may start one
    /// or more query lengths on; it is moved back to start inside the query, and an alignment
    /// over the query end gets two query segments.
    pub fn place(
        contig_index: u32,
        mut alignment: Alignment,
        query_length: u64,
        circular: bool,
    ) -> Result<Self, DecideError> {
        if query_length == 0 {
            return Err(DecideError::EmptyQuery);
        }
        let interval = alignment.query_interval;
        let shift = interval.start / query_length * query_length;
        let moved = Interval::new(interval.start - shift, interval.end - shift)?;
        let fits = if circular {
            moved.len() <= query_length
        } else {
            moved.end <= query_length
        };
        if !fits {
            return Err(DecideError::QueryOutside);
        }
        alignment.query_interval = moved;
        Ok(Self::new(
            contig_index,
            moved.wrap(query_length).collect(),
            alignment,
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_support;

    /// An exact forward alignment of the query bases `query` with contig bases from 0 on.
    fn alignment(query: (u64, u64)) -> Alignment {
        let length = query.1 - query.0;
        test_support::alignment(&format!("{length}="), query, (0, length))
    }

    fn interval(start: u64, end: u64) -> Interval {
        Interval::new(start, end).unwrap()
    }

    #[test]
    fn origin_splits_circular() {
        let over = Fragment::place(3, alignment((90, 120)), 100, true).unwrap();
        assert_eq!(over.query_segments, [interval(90, 100), interval(0, 20)]);
        assert_eq!(over.contig_index, 3);
        let moved = Fragment::place(0, alignment((110, 150)), 100, true).unwrap();
        assert_eq!(moved.alignment.query_interval, interval(10, 50));
        assert_eq!(moved.query_segments, [interval(10, 50)]);
        let whole = Fragment::place(0, alignment((30, 130)), 100, true).unwrap();
        assert_eq!(whole.query_segments, [interval(30, 100), interval(0, 30)]);
    }

    #[test]
    fn outside_query_rejected() {
        let linear = Fragment::place(0, alignment((90, 120)), 100, false);
        assert_eq!(linear, Err(DecideError::QueryOutside));
        let longer = Fragment::place(0, alignment((10, 111)), 100, true);
        assert_eq!(longer, Err(DecideError::QueryOutside));
        let empty = Fragment::place(0, alignment((0, 5)), 0, true);
        assert_eq!(empty, Err(DecideError::EmptyQuery));
        let inside = Fragment::place(0, alignment((5, 100)), 100, false).unwrap();
        assert_eq!(inside.query_segments, [interval(5, 100)]);
        assert_eq!(inside.counts(), inside.alignment.counts());
        let json = serde_json::to_value(&inside).unwrap();
        assert!(json.get("counts").is_none());
    }
}
