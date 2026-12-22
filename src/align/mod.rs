//! Base-level alignment: the alignment type, CIGAR, the banded kernel, anchors, chains and walks.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

// CIGAR strings follow SAM with the entry contig as the reference: `=` match, `X` substitution,
// `I` bases only in the query, `D` bases only in the contig.

mod anchors;
mod chain_alignment;
mod chains;
mod cigar;
mod kernel;
mod walk;

pub use anchors::{Anchor, AnchorConfig, QueryTable};
pub(crate) use anchors::{PackedBases, TableScratch, find_subslice_anchors};
pub use chain_alignment::{BandConfig, align_chain};
pub(crate) use chain_alignment::{
    ChainAlignCache, DRIFT_MARGIN, FIRST_EXTENSION, align_chain_cached,
};
pub use chains::{
    CHAINING_BYTES, Chain, ChainConfig, MAX_EXAMINED, WindowChains, forward_extent, split_by_drift,
    window_chains,
};
pub(crate) use chains::{
    TileAnchors, TileRun, anchor_bytes_for, ascii_empty, chain_anchor_slice, chains_with_anchors,
    empty_fits, gap_anchors, packed_empty, seam_anchors,
};
#[cfg(test)]
pub use cigar::parse_cigar;
pub use cigar::{EditOperation, EditRun, MAX_RUN_LENGTH, format_cigar};
pub use kernel::{AlignmentConfig, AlignmentWorkspace};
pub use walk::{
    DenseResults, DenseWalk, DenseWalks, JoinContext, JoinLimits, JoinScratch, KernelInput, Walk,
    align_dense_walk, dense_walks, gap_continuation, holds_walk, long_enough, walk_alignment,
};
#[cfg(test)]
pub(crate) use walk::{SAME_FOUND, SAME_OFF};

use serde::ser::SerializeStruct;
use serde::{Deserialize, Serialize, Serializer};
use thiserror::Error;

/// High bit of every byte lane in a `u64`.
pub(crate) const HIGH_BITS: u64 = 0x8080_8080_8080_8080;
/// Low 7 bits of every byte lane in a `u64`.
const LOW_BITS: u64 = 0x7f7f_7f7f_7f7f_7f7f;
/// Clears ASCII bit 5 (`0x20`) in every byte lane to fold `a/c/g/t` to `A/C/G/T`.
const UPPER_MASK: u64 = 0xdfdf_dfdf_dfdf_dfdf;

/// Sets bit 7 of each byte lane where `x` equals 0, and clears all other bits.
/// Carry-free and borrow-free across all 8 byte lanes.
#[inline(always)]
const fn eq_zero_mask(x: u64) -> u64 {
    let nonzero = ((x & LOW_BITS) + LOW_BITS) | x;
    (!nonzero) & HIGH_BITS
}

/// Sets bit 7 of each byte lane where `word` equals `byte`, and clears all other bits.
#[inline(always)]
const fn eq_byte_mask(word: u64, byte: u8) -> u64 {
    eq_zero_mask(word ^ u64::from_ne_bytes([byte; 8]))
}

/// Sets bit 7 of each byte lane where `word` holds an upper-case `A`, `C`, `G` or `T`.
#[inline(always)]
pub(crate) const fn known_upper_mask_u64(word: u64) -> u64 {
    eq_byte_mask(word, b'A')
        | eq_byte_mask(word, b'C')
        | eq_byte_mask(word, b'G')
        | eq_byte_mask(word, b'T')
}

/// Sets bit 7 of each byte lane where `bases_match(a_i, b_i)` is true, and clears all other bits.
/// Exact for all byte values, including lower-case ASCII and ambiguous/non-ACGT bytes.
#[inline(always)]
pub(crate) const fn bases_match_mask_u64(a: u64, b: u64) -> u64 {
    let au = a & UPPER_MASK;
    let bu = b & UPPER_MASK;
    known_upper_mask_u64(au) & eq_zero_mask(au ^ bu)
}

/// Whether every byte in `q` matches the reverse complement of `c`:
/// `bases_match(q[i], complement(c[7 - i]))` for all `i in 0..8`.
#[inline(always)]
pub(crate) const fn rc_bases_match_u64(q: u64, c: u64) -> bool {
    let qu = q & UPPER_MASK;
    let cu = c & UPPER_MASK;
    // `complement` maps both `T`/`t` (0x54) and `U`/`u` (0x55) to `A`; fold `U` to `T` carry-free.
    let cu = cu ^ (eq_byte_mask(cu, b'U') >> 7);
    // For upper-case A (0x41) and T (0x54) bit 1 is 0 and complement is ^0x15;
    // for C (0x43) and G (0x47) bit 1 is 1 and complement is ^0x04.
    let is_at = (!qu & 0x0202_0202_0202_0202) >> 1;
    let comp_mask = ((is_at << 4) | is_at) ^ 0x0404_0404_0404_0404;
    let expected_cu = (qu ^ comp_mask).swap_bytes();
    cu == expected_cu && known_upper_mask_u64(qu) == HIGH_BITS
}

/// Byte index (`0..8`) of the first lane whose high bit is set in `mask` (must be non-zero).
#[inline(always)]
pub(crate) const fn first_high_bit_byte(mask: u64) -> usize {
    #[cfg(target_endian = "little")]
    {
        (mask.trailing_zeros() >> 3) as usize
    }
    #[cfg(target_endian = "big")]
    {
        (mask.leading_zeros() >> 3) as usize
    }
}

/// Number of trailing lanes (`0..8`) from byte 7 downwards whose high bit is clear in `mask`
/// (`mask` must be non-zero).
#[inline(always)]
pub(crate) const fn trailing_clear_high_bit_bytes(mask: u64) -> usize {
    #[cfg(target_endian = "little")]
    {
        (mask.leading_zeros() >> 3) as usize
    }
    #[cfg(target_endian = "big")]
    {
        (mask.trailing_zeros() >> 3) as usize
    }
}

/// Whether a query base and a contig base match: the same A, C, G or T in either case. Unknown
/// bases (N and IUPAC codes) never match, not even themselves.
#[inline(always)]
pub(crate) fn bases_match(query: u8, contig: u8) -> bool {
    query.eq_ignore_ascii_case(&contig)
        && matches!(query.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T')
}

/// Whether every byte is an upper-case A, C, G or T, so equal blocks of such bytes match base
/// by base. Other blocks are compared base by base with `bases_match`.
pub(crate) fn known_bases(bases: &[u8]) -> bool {
    #[cfg(target_arch = "x86_64")]
    if bases.len() >= 32 && is_x86_feature_detected!("avx2") {
        // SAFETY: AVX2 support verified at runtime above.
        return unsafe { known_bases_avx2(bases) };
    }
    known_bases_swar(bases)
}

#[inline]
fn known_bases_swar(bases: &[u8]) -> bool {
    let (chunks, tail) = bases.as_chunks::<8>();
    for &chunk in chunks {
        if known_upper_mask_u64(u64::from_ne_bytes(chunk)) != HIGH_BITS {
            return false;
        }
    }
    tail.iter()
        .all(|base| matches!(base, b'A' | b'C' | b'G' | b'T'))
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn known_bases_avx2(bases: &[u8]) -> bool {
    use std::arch::x86_64::*;
    // Low nibbles of uppercase A(1), C(3), T(4), G(7) are distinct; other nibbles emit 0xFF
    // and high-bit inputs emit 0x00, neither of which equals any non-ACGT byte.
    let table = _mm256_setr_epi8(
        -1, b'A' as i8, -1, b'C' as i8, b'T' as i8, -1, -1, b'G' as i8, -1, -1, -1, -1, -1, -1, -1,
        -1, -1, b'A' as i8, -1, b'C' as i8, b'T' as i8, -1, -1, b'G' as i8, -1, -1, -1, -1, -1, -1,
        -1, -1,
    );
    let (mut offset, len, ptr) = (0usize, bases.len(), bases.as_ptr());
    while offset + 64 <= len {
        // SAFETY: `offset + 64 <= len`.
        let (first, second) = unsafe {
            (
                _mm256_loadu_si256(ptr.add(offset).cast()),
                _mm256_loadu_si256(ptr.add(offset + 32).cast()),
            )
        };
        let valid0 = _mm256_cmpeq_epi8(first, _mm256_shuffle_epi8(table, first));
        let valid1 = _mm256_cmpeq_epi8(second, _mm256_shuffle_epi8(table, second));
        if _mm256_movemask_epi8(_mm256_and_si256(valid0, valid1)) != -1 {
            return false;
        }
        offset += 64;
    }
    while offset + 32 <= len {
        // SAFETY: `offset + 32 <= len`.
        let block = unsafe { _mm256_loadu_si256(ptr.add(offset).cast()) };
        if _mm256_movemask_epi8(_mm256_cmpeq_epi8(block, _mm256_shuffle_epi8(table, block))) != -1 {
            return false;
        }
        offset += 32;
    }
    known_bases_swar(&bases[offset..])
}

/// A half-open range of positions, `start..end`.
#[derive(Clone, Copy, Debug, Deserialize, Eq, Ord, PartialEq, PartialOrd, Serialize)]
pub struct Interval {
    /// The first position.
    pub start: u64,
    /// The position after the last.
    pub end: u64,
}

impl Interval {
    /// The interval `start..end`; fails when `start` lies after `end`.
    pub fn new(start: u64, end: u64) -> Result<Self, AlignmentError> {
        if start > end {
            return Err(AlignmentError::ReversedInterval { start, end });
        }
        Ok(Self { start, end })
    }

    /// The number of positions.
    pub fn len(self) -> u64 {
        self.end - self.start
    }

    /// Whether the interval holds no position.
    pub fn is_empty(self) -> bool {
        self.start == self.end
    }

    /// The union of `intervals`: sorted, with overlapping and touching intervals joined.
    pub fn union(mut intervals: Vec<Interval>) -> Vec<Interval> {
        intervals.sort_unstable();
        let mut union: Vec<Interval> = Vec::new();
        for interval in intervals {
            match union.last_mut() {
                Some(last) if interval.start <= last.end => last.end = last.end.max(interval.end),
                _ => union.push(interval),
            }
        }
        union
    }

    /// The summed length of `intervals`.
    pub fn total_length(intervals: &[Interval]) -> u64 {
        intervals.iter().map(|interval| interval.len()).sum()
    }

    /// This interval of positions on a circular sequence of `length` bases, which may run once
    /// past its end, as one or two intervals inside `0..length`.
    pub fn wrap(self, length: u64) -> impl Iterator<Item = Interval> {
        let (first, second) = if self.end <= length {
            (self, None)
        } else if self.start >= length {
            let (start, end) = (self.start - length, self.end - length);
            (Interval { start, end }, None)
        } else {
            let end = self.end - length;
            let second = Interval { start: 0, end };
            (
                Interval {
                    end: length,
                    ..self
                },
                Some(second),
            )
        };
        std::iter::once(first).chain(second)
    }
}

/// The contig strand that the query aligns to.
#[derive(Clone, Copy, Debug, Deserialize, Eq, Hash, Ord, PartialEq, PartialOrd, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Strand {
    Forward,
    Reverse,
}

impl Strand {
    /// Whether this is the reverse strand.
    pub fn is_reverse(self) -> bool {
        self == Self::Reverse
    }
}

/// A gapped alignment of a query interval to a contig interval.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Alignment {
    /// The affine score of the runs.
    pub score: i32,
    /// The contig strand the query aligns to.
    pub strand: Strand,
    /// The aligned query bases; over the origin of a circular query they run past its length.
    pub query_interval: Interval,
    /// The aligned contig bases, in forward contig positions.
    pub contig_interval: Interval,
    /// The edit runs from the start of both intervals on; on the reverse strand the contig runs
    /// backwards from `contig_interval.end`.
    pub runs: Vec<EditRun>,
}

impl Alignment {
    /// The base counts of the runs.
    pub fn counts(&self) -> EditCounts {
        cigar::counts(&self.runs)
    }

    /// Matches divided by alignment columns.
    #[cfg(test)]
    pub fn identity(&self) -> f64 {
        self.counts().identity()
    }

    /// Checks that the runs are valid and span exactly both intervals.
    pub fn validate(&self) -> Result<(), AlignmentError> {
        let counts = cigar::checked_counts(&self.runs)?;
        if counts.query_bases() != self.query_interval.len()
            || counts.contig_bases() != self.contig_interval.len()
        {
            return Err(AlignmentError::CigarSpanMismatch);
        }
        Ok(())
    }
}

impl Serialize for Alignment {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        let counts = self.counts();
        let mut record = serializer.serialize_struct("Alignment", 10)?;
        record.serialize_field("score", &self.score)?;
        record.serialize_field("strand", &self.strand)?;
        record.serialize_field("query_interval", &self.query_interval)?;
        record.serialize_field("contig_interval", &self.contig_interval)?;
        record.serialize_field("matches", &counts.matches)?;
        record.serialize_field("substitutions", &counts.substitutions)?;
        record.serialize_field("insertions", &counts.insertions)?;
        record.serialize_field("deletions", &counts.deletions)?;
        record.serialize_field("identity", &counts.identity())?;
        record.serialize_field("cigar", &format_cigar(&self.runs))?;
        record.end()
    }
}

/// Base counts of an alignment, one per CIGAR operation.
#[derive(Clone, Copy, Debug, Default, Deserialize, Eq, PartialEq, Serialize)]
pub struct EditCounts {
    /// Columns of equal bases (`=`).
    pub matches: u64,
    /// Columns of different bases (`X`).
    pub substitutions: u64,
    /// Bases only in the query (`I`).
    pub insertions: u64,
    /// Bases only in the contig (`D`).
    pub deletions: u64,
}

impl EditCounts {
    /// All alignment columns: every match, substitution, insertion and deletion.
    pub fn columns(self) -> u64 {
        self.matches + self.substitutions + self.insertions + self.deletions
    }

    /// Matches divided by columns; 0 for an empty alignment.
    pub fn identity(self) -> f64 {
        match self.columns() {
            0 => 0.0,
            columns => self.matches as f64 / columns as f64,
        }
    }

    /// Whether the identity reaches `limit`, tested as `matches >= limit * columns` so that
    /// every caller agrees at the boundary.
    pub fn reaches_identity(self, limit: f64) -> bool {
        self.matches as f64 >= limit * self.columns() as f64
    }

    /// The query bases the alignment spans: matches, substitutions and insertions.
    pub fn query_bases(self) -> u64 {
        self.matches + self.substitutions + self.insertions
    }

    /// The contig bases the alignment spans: matches, substitutions and deletions.
    pub fn contig_bases(self) -> u64 {
        self.matches + self.substitutions + self.deletions
    }
}

impl std::ops::AddAssign for EditCounts {
    fn add_assign(&mut self, other: Self) {
        self.matches += other.matches;
        self.substitutions += other.substitutions;
        self.insertions += other.insertions;
        self.deletions += other.deletions;
    }
}

/// What can go wrong while finding anchors, chains and walks and while aligning.
#[derive(Clone, Debug, Error, Eq, PartialEq)]
pub enum AlignmentError {
    #[error("interval is reversed: {start}..{end}")]
    ReversedInterval { start: u64, end: u64 },
    #[error("edit run is longer than 2^32 - 1 bases")]
    RunTooLong,
    #[error("CIGAR text is invalid")]
    InvalidCigar,
    #[error("CIGAR does not span the alignment intervals")]
    CigarSpanMismatch,
    #[error("alignment query is empty")]
    EmptyQuery,
    #[error("alignment contig window is empty")]
    EmptyContig,
    #[error("alignment scores or limits are invalid")]
    InvalidConfig,
    #[error("alignment length overflows")]
    LengthOverflow,
    #[error("alignment band holds no cell of the input")]
    BandExcludesInput,
    #[error("alignment needs {cells} resident cells, more than {max_cells}")]
    MatrixTooLarge { cells: usize, max_cells: usize },
    #[error("no positive-scoring local alignment was found")]
    NoAlignment,
    #[error("alignment traceback left the band")]
    TracebackOutsideBand,
    #[error("alignment traceback is inconsistent")]
    InvalidTraceback,
    #[error("alignment to complete lies outside the given windows")]
    EndpointOutsideWindow,
    #[error("anchor configuration is invalid")]
    InvalidAnchorConfig,
    #[error("chain configuration is invalid")]
    InvalidChainConfig,
    #[error("query is too long for the query table")]
    QueryTooLong,
    /// What passed the budget, and the bytes it needed when they are known.
    #[error("{0} exceed the chaining budget")]
    ChainingBudget(Budgeted, Option<u64>),
    #[error("alignment work was asked to stop")]
    Stopped,
}

/// What exceeded the chaining budget of an alignment window.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Budgeted {
    PeriodicChains,
    MatchStarts,
    PeriodicWalks,
    ChainingWork,
}

impl std::fmt::Display for Budgeted {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        formatter.write_str(match self {
            Self::PeriodicChains => "periodic chains",
            Self::MatchStarts => "dense match starts",
            Self::PeriodicWalks => "circular periodic walks",
            Self::ChainingWork => "predecessors examined in chaining",
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_support::alignment;

    #[test]
    fn indels_take_bases() {
        alignment("5=2I3=", (0, 10), (0, 8)).validate().unwrap();
        alignment("5=2D3=", (0, 8), (0, 10)).validate().unwrap();
        assert_eq!(
            alignment("5=2I3=", (0, 10), (0, 10)).validate(),
            Err(AlignmentError::CigarSpanMismatch)
        );
    }

    #[test]
    fn identity_counts_columns() {
        let counts = alignment("6=1X1I2D", (0, 8), (0, 9)).counts();
        assert_eq!(counts.columns(), 10);
        assert_eq!(counts.identity(), 0.6);
        assert_eq!(EditCounts::default().identity(), 0.0);
    }

    #[test]
    fn alignment_json_fields() {
        let json = serde_json::to_value(alignment("4=1X", (2, 7), (10, 15))).unwrap();
        assert_eq!(json["cigar"], "4=1X");
        assert_eq!(json["identity"], 0.8);
        assert_eq!(json["contig_interval"]["start"], 10);
    }

    #[test]
    fn records_round_trip() {
        let counts = alignment("4=1X2I", (2, 9), (10, 15)).counts();
        let json = serde_json::to_string(&(Strand::Reverse, Interval::new(2, 9).unwrap(), counts));
        let json = json.unwrap();
        assert!(
            json.starts_with(r#"["reverse",{"start":2,"end":9},{"matches":4,"#),
            "{json}"
        );
        let back: (Strand, Interval, EditCounts) = serde_json::from_str(&json).unwrap();
        assert_eq!(
            back,
            (Strand::Reverse, Interval::new(2, 9).unwrap(), counts)
        );
        let runs = parse_cigar("3=1D").unwrap();
        let json = serde_json::to_string(&runs).unwrap();
        assert_eq!(
            json,
            r#"[{"operation":"=","length":3},{"operation":"D","length":1}]"#
        );
        assert_eq!(serde_json::from_str::<Vec<EditRun>>(&json).unwrap(), runs);
    }

    #[test]
    fn swar_base_matching_exhaustive() {
        use crate::seeds::complement;

        // Verify borrow/carry independence across all 256 byte pairs in adjacent lanes.
        for b0 in 0u8..=255 {
            for b1 in [0u8, 1, 2, 0x20, 0x41, 0x61, 0x7f, 0x80, 0xfe, 0xff] {
                let a = [b0, b1, b'A', b'c', b'G', b't', b'N', b'a'];
                let b = [b0, b1 ^ 1, b'a', b'C', b'g', b'T', b'N', b'A'];
                let mask = bases_match_mask_u64(u64::from_ne_bytes(a), u64::from_ne_bytes(b));
                let mask_bytes = mask.to_ne_bytes();
                for i in 0..8 {
                    let expected = if bases_match(a[i], b[i]) { 0x80 } else { 0x00 };
                    assert_eq!(
                        mask_bytes[i], expected,
                        "lane {i} a={:?} b={:?}",
                        a[i], b[i]
                    );
                }
                let known = known_upper_mask_u64(u64::from_ne_bytes(a)).to_ne_bytes();
                for i in 0..8 {
                    let expected = if matches!(a[i], b'A' | b'C' | b'G' | b'T') {
                        0x80
                    } else {
                        0x00
                    };
                    assert_eq!(known[i], expected, "known lane {i} byte={}", a[i]);
                }
            }
        }

        // Verify reverse-complement matching across mixed cases and ambiguous bytes.
        let samples: [&[u8; 8]; 6] = [
            b"ACGTacgt",
            b"AAAAtttt",
            b"CCCCgggg",
            b"ACGTTACG",
            b"ACGNACGT",
            b"acg!acgt",
        ];
        for q in samples {
            let mut rc = [0u8; 8];
            for i in 0..8 {
                rc[7 - i] = complement(q[i]);
            }
            let expected = (0..8).all(|i| bases_match(q[i], complement(rc[7 - i])));
            assert_eq!(
                rc_bases_match_u64(u64::from_ne_bytes(*q), u64::from_ne_bytes(rc)),
                expected
            );
            // Flip case on contig; result must stay identical.
            let mut rc_flip = rc;
            for byte in &mut rc_flip {
                if byte.is_ascii_alphabetic() {
                    *byte ^= 0x20;
                }
            }
            assert_eq!(
                rc_bases_match_u64(u64::from_ne_bytes(*q), u64::from_ne_bytes(rc_flip)),
                expected
            );
            // Corrupt each single position and verify rejection.
            for pos in 0..8 {
                let mut bad = rc;
                bad[pos] = if bad[pos].eq_ignore_ascii_case(&b'A') {
                    b'C'
                } else {
                    b'A'
                };
                assert!(!rc_bases_match_u64(
                    u64::from_ne_bytes(*q),
                    u64::from_ne_bytes(bad)
                ));
                bad[pos] = b'N';
                assert!(!rc_bases_match_u64(
                    u64::from_ne_bytes(*q),
                    u64::from_ne_bytes(bad)
                ));
            }
        }

        // Exhaustive 256 x 256 single-lane sweep for `rc_bases_match_u64` (including U/u).
        for qb in 0u8..=255 {
            for cb in 0u8..=255 {
                let mut q_bytes = *b"ACGTACGT";
                let mut c_bytes = *b"ACGTACGT";
                q_bytes[1] = qb;
                c_bytes[6] = cb;
                let expected = bases_match(qb, complement(cb));
                assert_eq!(
                    rc_bases_match_u64(u64::from_ne_bytes(q_bytes), u64::from_ne_bytes(c_bytes)),
                    expected,
                    "rc_bases_match_u64 mismatch for qb={qb:#x} cb={cb:#x}"
                );
            }
        }

        // Verify first/trailing lane helpers.
        for first in 0..8usize {
            let mut bytes = [0u8; 8];
            bytes[first] = 0x80;
            let mask = u64::from_ne_bytes(bytes);
            assert_eq!(first_high_bit_byte(mask), first);
            assert_eq!(trailing_clear_high_bit_bytes(mask), 7 - first);
        }
    }

    #[test]
    fn known_bases_exhaustive() {
        for len in [0usize, 1, 7, 8, 15, 31, 32, 33, 63, 64, 65, 96, 128, 135] {
            let mut bases = vec![b'A'; len];
            for (i, byte) in bases.iter_mut().enumerate() {
                *byte = b"ACGT"[i & 3];
            }
            assert!(known_bases(&bases), "len={len}");
            if len > 0 {
                for pos in [0, len / 2, len - 1] {
                    let saved = bases[pos];
                    for byte in 0u8..=255 {
                        bases[pos] = byte;
                        let expected = matches!(byte, b'A' | b'C' | b'G' | b'T');
                        assert_eq!(
                            known_bases(&bases),
                            expected,
                            "len={len} pos={pos} b={byte}"
                        );
                    }
                    bases[pos] = saved;
                }
            }
        }
    }
}
