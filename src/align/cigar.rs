//! Edit runs, their CIGAR text and their base counts.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::{AlignmentError, EditCounts};
use serde::{Deserialize, Deserializer, Serialize, Serializer};
use std::cmp::Ordering;
use std::fmt::{self, Write};

/// One CIGAR operation: `=` match, `X` substitution, `I` a base only in the query, `D` a base
/// only in the contig.
#[derive(Clone, Copy, Debug, Deserialize, Eq, Ord, PartialEq, PartialOrd, Serialize)]
pub enum EditOperation {
    #[serde(rename = "=")]
    Match,
    #[serde(rename = "X")]
    Substitution,
    #[serde(rename = "I")]
    Insertion,
    #[serde(rename = "D")]
    Deletion,
}

impl EditOperation {
    const fn symbol(self) -> char {
        match self {
            Self::Match => '=',
            Self::Substitution => 'X',
            Self::Insertion => 'I',
            Self::Deletion => 'D',
        }
    }

    const fn to_bits(self) -> u32 {
        match self {
            Self::Match => 0,
            Self::Substitution => 1,
            Self::Insertion => 2,
            Self::Deletion => 3,
        }
    }

    const fn from_bits(bits: u32) -> Self {
        match bits & 0b11 {
            0 => Self::Match,
            1 => Self::Substitution,
            2 => Self::Insertion,
            _ => Self::Deletion,
        }
    }
}

/// Largest column count held by one packed `EditRun` (30-bit length).
pub const MAX_RUN_LENGTH: u32 = (1 << 30) - 1;

/// `length` columns of one operation, packed into 4 bytes as `(length << 2) | op_bits`.
#[derive(Clone, Copy, Eq, PartialEq)]
#[repr(transparent)]
pub struct EditRun(u32);

const _: () = assert!(std::mem::size_of::<EditRun>() == 4);

impl EditRun {
    /// Creates an edit run of `length` columns with `operation`.
    ///
    /// Panics if `length > MAX_RUN_LENGTH`; use `push_run_len` when a run may span 2^30 or more
    /// columns so it splits cleanly across adjacent packed chunks.
    #[inline]
    pub const fn new(operation: EditOperation, length: u32) -> Self {
        assert!(length <= MAX_RUN_LENGTH, "edit run length exceeds 2^30 - 1");
        Self((length << 2) | operation.to_bits())
    }

    /// The operation of every column of the run.
    #[inline]
    pub const fn operation(self) -> EditOperation {
        EditOperation::from_bits(self.0)
    }

    /// The number of columns in the run.
    #[inline]
    pub const fn length(self) -> u32 {
        self.0 >> 2
    }
}

impl Ord for EditRun {
    #[inline]
    fn cmp(&self, other: &Self) -> Ordering {
        (self.operation(), self.length()).cmp(&(other.operation(), other.length()))
    }
}

impl PartialOrd for EditRun {
    #[inline]
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl fmt::Debug for EditRun {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter
            .debug_struct("EditRun")
            .field("operation", &self.operation())
            .field("length", &self.length())
            .finish()
    }
}

#[derive(Deserialize, Serialize)]
struct EditRunRepr {
    operation: EditOperation,
    length: u32,
}

impl Serialize for EditRun {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        EditRunRepr {
            operation: self.operation(),
            length: self.length(),
        }
        .serialize(serializer)
    }
}

impl<'de> Deserialize<'de> for EditRun {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        let repr = EditRunRepr::deserialize(deserializer)?;
        if repr.length > MAX_RUN_LENGTH {
            return Err(serde::de::Error::custom("edit run length exceeds 2^30 - 1"));
        }
        Ok(Self::new(repr.operation, repr.length))
    }
}

/// Appends `length` columns of `operation` to `runs`, merging into a trailing run of the same
/// operation up to `MAX_RUN_LENGTH` and splitting any remainder across adjacent packed chunks.
#[inline]
pub(super) fn push_run_len(runs: &mut Vec<EditRun>, operation: EditOperation, mut length: u64) {
    if length == 0 {
        return;
    }
    if let Some(last) = runs.last_mut()
        && last.operation() == operation
    {
        let room = u64::from(MAX_RUN_LENGTH - last.length());
        let take = length.min(room);
        if take > 0 {
            *last = EditRun::new(operation, last.length() + take as u32);
            length -= take;
        }
    }
    while length > 0 {
        let chunk = length.min(u64::from(MAX_RUN_LENGTH)) as u32;
        runs.push(EditRun::new(operation, chunk));
        length -= u64::from(chunk);
    }
}

/// The CIGAR text of `runs`, such as `12=1X3I40=`. Adjacent chunks of one operation are merged.
pub fn format_cigar(runs: &[EditRun]) -> String {
    let mut cigar = String::with_capacity(runs.len() * 4);
    let mut index = 0;
    while index < runs.len() {
        let operation = runs[index].operation();
        let mut total = u64::from(runs[index].length());
        index += 1;
        while index < runs.len() && runs[index].operation() == operation {
            total += u64::from(runs[index].length());
            index += 1;
        }
        let _ = write!(cigar, "{total}{}", operation.symbol());
    }
    cigar
}

/// Parses CIGAR text with the operations `=`, `X`, `I` and `D`. Empty runs and two neighbouring
/// runs of one operation are invalid.
#[cfg(test)]
pub fn parse_cigar(cigar: &str) -> Result<Vec<EditRun>, AlignmentError> {
    let mut runs: Vec<EditRun> = Vec::new();
    let mut length = 0u32;
    for byte in cigar.bytes() {
        if byte.is_ascii_digit() {
            length = length
                .checked_mul(10)
                .and_then(|value| value.checked_add(u32::from(byte - b'0')))
                .ok_or(AlignmentError::RunTooLong)?;
            continue;
        }
        let operation = match byte {
            b'=' => EditOperation::Match,
            b'X' => EditOperation::Substitution,
            b'I' => EditOperation::Insertion,
            b'D' => EditOperation::Deletion,
            _ => return Err(AlignmentError::InvalidCigar),
        };
        if length == 0 || runs.last().is_some_and(|run| run.operation() == operation) {
            return Err(AlignmentError::InvalidCigar);
        }
        push_run_len(&mut runs, operation, u64::from(length));
        length = 0;
    }
    if length != 0 || runs.is_empty() {
        return Err(AlignmentError::InvalidCigar);
    }
    Ok(runs)
}

/// Appends `more` to `runs`, joining neighbouring runs of one operation and splitting across
/// `MAX_RUN_LENGTH` boundaries when needed.
pub(super) fn append_runs(
    runs: &mut Vec<EditRun>,
    more: impl IntoIterator<Item = EditRun>,
) -> Result<(), AlignmentError> {
    for run in more {
        push_run_len(runs, run.operation(), u64::from(run.length()));
    }
    Ok(())
}

/// The runs of single operations in order.
pub(super) fn runs_of(operations: &[EditOperation]) -> Result<Vec<EditRun>, AlignmentError> {
    let mut runs = Vec::new();
    let single = |&operation| EditRun::new(operation, 1);
    append_runs(&mut runs, operations.iter().map(single))?;
    Ok(runs)
}

/// The base counts of `runs`.
pub(super) fn counts(runs: &[EditRun]) -> EditCounts {
    let mut counts = EditCounts::default();
    for run in runs {
        let length = u64::from(run.length());
        match run.operation() {
            EditOperation::Match => counts.matches += length,
            EditOperation::Substitution => counts.substitutions += length,
            EditOperation::Insertion => counts.insertions += length,
            EditOperation::Deletion => counts.deletions += length,
        }
    }
    counts
}

/// The base counts of `runs`, which must be non-empty and hold no empty run.
pub(super) fn checked_counts(runs: &[EditRun]) -> Result<EditCounts, AlignmentError> {
    if runs.is_empty() || runs.iter().any(|run| run.length() == 0) {
        return Err(AlignmentError::InvalidCigar);
    }
    Ok(counts(runs))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cigar_round_trips() {
        let runs = parse_cigar("12=1X3I40=2D").unwrap();
        assert_eq!(runs.len(), 5);
        assert_eq!(format_cigar(&runs), "12=1X3I40=2D");
    }

    #[test]
    fn invalid_cigar_rejected() {
        for text in ["", "5", "=", "0=", "5M", "3=4=", "99999999999="] {
            assert!(parse_cigar(text).is_err(), "{text}");
        }
    }

    #[test]
    fn packed_size_and_ordering() {
        assert_eq!(std::mem::size_of::<EditRun>(), 4);
        let ops = [
            EditOperation::Match,
            EditOperation::Substitution,
            EditOperation::Insertion,
            EditOperation::Deletion,
        ];
        let lengths = [1, 2, 17, 1024, MAX_RUN_LENGTH];
        let mut all = Vec::new();
        for op in ops {
            for length in lengths {
                let run = EditRun::new(op, length);
                assert_eq!(run.operation(), op);
                assert_eq!(run.length(), length);
                all.push(run);
            }
        }
        for a in &all {
            for b in &all {
                assert_eq!(
                    a.cmp(b),
                    (a.operation(), a.length()).cmp(&(b.operation(), b.length()))
                );
            }
        }
    }

    #[test]
    fn long_runs_split_and_format() {
        for total in [
            u64::from(MAX_RUN_LENGTH),
            u64::from(MAX_RUN_LENGTH) + 1,
            2 * u64::from(MAX_RUN_LENGTH) + 5,
            u64::from(u32::MAX),
        ] {
            let text = format!("{total}=2X{total}D");
            let runs = parse_cigar(&text).unwrap();
            assert!(
                runs.iter()
                    .all(|run| run.length() > 0 && run.length() <= MAX_RUN_LENGTH)
            );
            let expected_chunks = total.div_ceil(u64::from(MAX_RUN_LENGTH)) as usize;
            assert_eq!(runs.len(), 2 * expected_chunks + 1);
            let counted = counts(&runs);
            assert_eq!(counted.matches, total);
            assert_eq!(counted.substitutions, 2);
            assert_eq!(counted.deletions, total);
            assert_eq!(format_cigar(&runs), text);
        }
        let mut appended = Vec::new();
        push_run_len(&mut appended, EditOperation::Insertion, 10);
        push_run_len(
            &mut appended,
            EditOperation::Insertion,
            u64::from(MAX_RUN_LENGTH),
        );
        assert_eq!(appended.len(), 2);
        assert_eq!(appended[0].length(), MAX_RUN_LENGTH);
        assert_eq!(appended[1].length(), 10);
        assert_eq!(
            format_cigar(&appended),
            format!("{}I", u64::from(MAX_RUN_LENGTH) + 10)
        );
    }

    #[test]
    fn json_validates_packed_length() {
        let max_run = EditRun::new(EditOperation::Match, MAX_RUN_LENGTH);
        let json = serde_json::to_string(&max_run).unwrap();
        assert_eq!(serde_json::from_str::<EditRun>(&json).unwrap(), max_run);
        let too_long = format!(
            r#"{{"operation":"=","length":{}}}"#,
            u64::from(MAX_RUN_LENGTH) + 1
        );
        assert!(serde_json::from_str::<EditRun>(&too_long).is_err());
    }
}
