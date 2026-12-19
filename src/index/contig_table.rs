//! Contig starts in checkpointed blocks of 256 lengths and runs of non-ACGT bases.
//! This table follows the name-block ends in each packed entry.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::IndexError;
use super::bits::{u32_at, u64_at};
use crate::seeds::base_code;
use integer_encoding::VarInt;
use std::ops::Range;

/// Contigs per checkpointed varint length block.
pub(crate) const CONTIG_BLOCK: usize = 256;
/// Bytes of the contigs header: contig count (u64) and total bases (u64).
const HEADER_BYTES: usize = 16;
/// Bytes of one block checkpoint: first base (u64) and block byte end (u64).
const CHECKPOINT_BYTES: usize = 16;
/// Bytes of the trailing CRC-32 of a non-empty sub-section.
const CRC_BYTES: usize = 4;

/// A run of one byte other than A, C, G or T, at entry coordinates `start..start + length`.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) struct Run {
    pub(crate) start: u64,
    pub(crate) length: u32,
    pub(crate) byte: u8,
}

/// Start base and byte end (within `length_blocks`) of one block of up to `CONTIG_BLOCK` contigs.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct BlockCheckpoint {
    first_base: u64,
    block_end: u64,
}

/// The block-indexed contig lengths and non-ACGT runs of one entry.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct ContigTable {
    contigs: u64,
    bases: u64,
    checkpoints: Vec<BlockCheckpoint>,
    length_blocks: Vec<u8>,
    runs: Vec<Run>,
    encoded_bytes: u64,
}

impl ContigTable {
    /// Builds a block-indexed table from contig lengths and ordered runs inside the entry.
    pub(crate) fn new(lengths: impl IntoIterator<Item = u64>, runs: Vec<Run>) -> Self {
        let mut checkpoints = Vec::new();
        let mut length_blocks = Vec::new();
        let mut contigs = 0u64;
        let mut bases = 0u64;
        let mut block_start = 0u64;
        let mut in_block = 0usize;
        let mut buffer = [0u8; 10];
        for length in lengths {
            if in_block == 0 {
                block_start = bases;
            }
            let used = length.encode_var(&mut buffer);
            length_blocks.extend_from_slice(&buffer[..used]);
            bases += length;
            contigs += 1;
            in_block += 1;
            if in_block == CONTIG_BLOCK {
                checkpoints.push(BlockCheckpoint {
                    first_base: block_start,
                    block_end: length_blocks.len() as u64,
                });
                in_block = 0;
            }
        }
        if in_block > 0 {
            checkpoints.push(BlockCheckpoint {
                first_base: block_start,
                block_end: length_blocks.len() as u64,
            });
        }
        let runs_bytes = encoded_runs_bytes(&runs);
        let contigs_bytes =
            HEADER_BYTES + checkpoints.len() * CHECKPOINT_BYTES + length_blocks.len() + CRC_BYTES;
        Self {
            contigs,
            bases,
            checkpoints,
            length_blocks,
            runs,
            encoded_bytes: (contigs_bytes + runs_bytes) as u64,
        }
    }

    /// Bases of all contigs.
    pub fn bases(&self) -> u64 {
        self.bases
    }

    /// Contigs of the entry.
    pub fn contig_count(&self) -> usize {
        self.contigs as usize
    }

    /// Encoded bytes of this table in the packed sequence file.
    pub(crate) fn encoded_bytes(&self) -> u64 {
        self.encoded_bytes
    }

    /// Bytes that the table takes in memory.
    pub(crate) fn memory_bytes(&self) -> usize {
        size_of::<Self>()
            + self.checkpoints.len() * size_of::<BlockCheckpoint>()
            + self.length_blocks.len()
            + self.runs.len() * size_of::<Run>()
    }

    /// Entry coordinates of a contig, decoding only its 256-contig block.
    pub fn contig_range(&self, contig: usize) -> Result<Range<u64>, IndexError> {
        if contig >= self.contig_count() {
            return Err(IndexError::Input(format!(
                "contig {contig} is not in this entry"
            )));
        }
        let block = contig / CONTIG_BLOCK;
        let target = contig % CONTIG_BLOCK;
        let mut cursor = self.block_cursor(block)?;
        for _ in 0..target {
            cursor.skip()?;
        }
        cursor.next()
    }

    /// The contig covering entry coordinate `pos` and its entry coordinates, or `None` past the
    /// end. Decodes at most one 256-contig block.
    pub fn contig_at(&self, pos: u64) -> Option<(usize, Range<u64>)> {
        if pos >= self.bases || self.checkpoints.is_empty() {
            return None;
        }
        let block = self
            .checkpoints
            .partition_point(|cp| cp.first_base <= pos)
            .saturating_sub(1);
        let mut cursor = self.block_cursor(block).ok()?;
        let base_contig = block * CONTIG_BLOCK;
        let count = (self.contig_count() - base_contig).min(CONTIG_BLOCK);
        for offset in 0..count {
            let range = cursor.next().ok()?;
            if range.end > pos {
                return Some((base_contig + offset, range));
            }
        }
        None
    }

    /// Calls `visit(contig_index, contig_range)` for every non-empty contig whose entry range
    /// overlaps `range`, in ascending contig order, decoding only touched 256-contig blocks.
    pub fn contigs_overlapping(
        &self,
        range: Range<u64>,
        mut visit: impl FnMut(u32, Range<u64>),
    ) -> Result<(), IndexError> {
        if range.is_empty() || self.checkpoints.is_empty() || range.start >= self.bases {
            return Ok(());
        }
        let mut block = self
            .checkpoints
            .partition_point(|cp| cp.first_base <= range.start)
            .saturating_sub(1);
        while block < self.checkpoints.len() && self.checkpoints[block].first_base < range.end {
            let mut cursor = self.block_cursor(block)?;
            let base_contig = block * CONTIG_BLOCK;
            let count = (self.contig_count() - base_contig).min(CONTIG_BLOCK);
            for offset in 0..count {
                let contig_range = cursor.next()?;
                if contig_range.start >= range.end {
                    return Ok(());
                }
                if contig_range.end > range.start && !contig_range.is_empty() {
                    visit((base_contig + offset) as u32, contig_range);
                }
            }
            block += 1;
        }
        Ok(())
    }

    /// Calls `visit(contig, range)` for every contig of 256-contig block `block` in order, empty
    /// contigs included, decoding only that block.
    pub(crate) fn block_contigs(
        &self,
        block: usize,
        mut visit: impl FnMut(usize, Range<u64>),
    ) -> Result<(), IndexError> {
        let mut cursor = self.block_cursor(block)?;
        let first = block * CONTIG_BLOCK;
        for contig in first..self.contig_count().min(first + CONTIG_BLOCK) {
            visit(contig, cursor.next()?);
        }
        Ok(())
    }

    /// All contig starts followed by total bases, for tests.
    #[cfg(test)]
    pub fn starts(&self) -> Vec<u64> {
        let mut starts = Vec::with_capacity(self.contig_count() + 1);
        starts.push(0);
        for block in 0..self.checkpoints.len() {
            let mut cursor = self.block_cursor(block).unwrap();
            let count = (self.contig_count() - block * CONTIG_BLOCK).min(CONTIG_BLOCK);
            for _ in 0..count {
                let range = cursor.next().unwrap();
                starts.push(range.end);
            }
        }
        starts
    }

    /// The runs that overlap bases `range` in entry coordinates.
    pub(crate) fn runs_in(&self, range: Range<u64>) -> impl Iterator<Item = &Run> {
        let first =
            (self.runs).partition_point(|run| run.start + u64::from(run.length) <= range.start);
        self.runs[first..]
            .iter()
            .take_while(move |run| run.start < range.end)
    }

    /// Appends the encoded table to `out` and returns `runs_offset`, the byte offset within the
    /// table where the runs sub-section starts (`== table_bytes` when there are no runs).
    pub(crate) fn encode(&self, out: &mut Vec<u8>) -> u64 {
        let start = out.len();
        out.extend_from_slice(&self.contigs.to_le_bytes());
        out.extend_from_slice(&self.bases.to_le_bytes());
        for cp in &self.checkpoints {
            out.extend_from_slice(&cp.first_base.to_le_bytes());
            out.extend_from_slice(&cp.block_end.to_le_bytes());
        }
        out.extend_from_slice(&self.length_blocks);
        let contigs_crc = crc32fast::hash(&out[start..]);
        out.extend_from_slice(&contigs_crc.to_le_bytes());
        let runs_offset = (out.len() - start) as u64;
        encode_runs(&self.runs, out);
        runs_offset
    }

    /// Decodes a table from `bytes` with runs starting at `runs_offset`, verifying both CRC-32s
    /// and validating checkpoints and runs without decoding any contig length varints.
    pub(crate) fn decode(bytes: &[u8], runs_offset: u64) -> Result<Self, IndexError> {
        let split = usize::try_from(runs_offset)
            .ok()
            .filter(|&split| split <= bytes.len())
            .ok_or_else(|| IndexError::format("contig table"))?;
        let (contigs_part, runs_part) = bytes.split_at(split);
        if contigs_part.len() < HEADER_BYTES + CRC_BYTES {
            return Err(IndexError::format("contig table"));
        }
        let (payload, crc_bytes) = contigs_part.split_at(contigs_part.len() - CRC_BYTES);
        if u32_at(crc_bytes, 0) != Some(crc32fast::hash(payload)) {
            return Err(IndexError::Checksum("contig table".into()));
        }
        let contigs = u64_at(payload, 0).ok_or_else(|| IndexError::format("contig table"))?;
        let bases = u64_at(payload, 8).ok_or_else(|| IndexError::format("contig table"))?;
        let block_count = usize::try_from(contigs.div_ceil(CONTIG_BLOCK as u64))
            .map_err(|_| IndexError::format("contig table"))?;
        let cp_bytes = block_count
            .checked_mul(CHECKPOINT_BYTES)
            .and_then(|n| n.checked_add(HEADER_BYTES))
            .filter(|&end| end <= payload.len())
            .ok_or_else(|| IndexError::format("contig table"))?;
        let mut checkpoints = Vec::with_capacity(block_count);
        for index in 0..block_count {
            let at = HEADER_BYTES + index * CHECKPOINT_BYTES;
            let first_base = u64_at(payload, at).unwrap_or_default();
            let block_end = u64_at(payload, at + 8).unwrap_or_default();
            checkpoints.push(BlockCheckpoint {
                first_base,
                block_end,
            });
        }
        let length_blocks = payload[cp_bytes..].to_vec();
        let valid_empty = contigs == 0 && bases == 0 && length_blocks.is_empty();
        let valid_non_empty = contigs > 0
            && checkpoints[0].first_base == 0
            && checkpoints.is_sorted_by_key(|cp| cp.first_base)
            && checkpoints.is_sorted_by_key(|cp| cp.block_end)
            && checkpoints.last().is_some_and(|cp| {
                cp.first_base <= bases && cp.block_end == length_blocks.len() as u64
            });
        if !valid_empty && !valid_non_empty {
            return Err(IndexError::format("contig table"));
        }
        let runs = Self::decode_runs(runs_part, bases)?;
        Ok(Self {
            contigs,
            bases,
            checkpoints,
            length_blocks,
            runs,
            encoded_bytes: bytes.len() as u64,
        })
    }

    /// Decode the runs after verifying their checksum.
    fn decode_runs(bytes: &[u8], bases: u64) -> Result<Vec<Run>, IndexError> {
        if bytes.is_empty() {
            return Ok(Vec::new());
        }
        if bytes.len() < CRC_BYTES {
            return Err(IndexError::format("contig table runs"));
        }
        let (payload, crc_bytes) = bytes.split_at(bytes.len() - CRC_BYTES);
        if u32_at(crc_bytes, 0) != Some(crc32fast::hash(payload)) {
            return Err(IndexError::Checksum("contig table runs".into()));
        }
        try_decode_runs(payload, bases).ok_or_else(|| IndexError::format("contig table runs"))
    }

    fn block_cursor(&self, block: usize) -> Result<BlockCursor<'_>, IndexError> {
        let cp = self
            .checkpoints
            .get(block)
            .ok_or_else(|| IndexError::format("contig table"))?;
        let start = block
            .checked_sub(1)
            .map_or(0, |before| self.checkpoints[before].block_end) as usize;
        let end = cp.block_end as usize;
        let bytes = self
            .length_blocks
            .get(start..end)
            .ok_or_else(|| IndexError::format("contig table"))?;
        Ok(BlockCursor {
            bytes,
            at: 0,
            pos: cp.first_base,
            bases: self.bases,
        })
    }
}

struct BlockCursor<'a> {
    bytes: &'a [u8],
    at: usize,
    pos: u64,
    bases: u64,
}

impl BlockCursor<'_> {
    #[inline(always)]
    fn next_length(&mut self) -> Result<u64, IndexError> {
        let rest = self
            .bytes
            .get(self.at..)
            .ok_or_else(|| IndexError::format("contig table"))?;
        let (length, used) = match *rest {
            [b0, ..] if b0 < 0x80 => (u64::from(b0), 1),
            [b0, b1, ..] if b1 < 0x80 => (u64::from(b0 & 0x7f) | u64::from(b1) << 7, 2),
            [b0, b1, b2, ..] if b2 < 0x80 => (
                u64::from(b0 & 0x7f) | u64::from(b1 & 0x7f) << 7 | u64::from(b2) << 14,
                3,
            ),
            _ => u64::decode_var(rest).ok_or_else(|| IndexError::format("contig table"))?,
        };
        self.at += used;
        Ok(length)
    }

    #[inline(always)]
    fn skip(&mut self) -> Result<(), IndexError> {
        let length = self.next_length()?;
        self.pos = self
            .pos
            .checked_add(length)
            .ok_or_else(|| IndexError::format("contig table"))?;
        Ok(())
    }

    #[inline(always)]
    fn next(&mut self) -> Result<Range<u64>, IndexError> {
        let length = self.next_length()?;
        let start = self.pos;
        let end = start
            .checked_add(length)
            .filter(|&end| end <= self.bases)
            .ok_or_else(|| IndexError::format("contig table"))?;
        self.pos = end;
        Ok(start..end)
    }
}

fn encoded_runs_bytes(runs: &[Run]) -> usize {
    if runs.is_empty() {
        return 0;
    }
    let mut encoded = Vec::new();
    encode_runs(runs, &mut encoded);
    encoded.len()
}

fn encode_runs(runs: &[Run], out: &mut Vec<u8>) {
    if runs.is_empty() {
        return;
    }
    let start = out.len();
    let mut buffer = [0u8; 10];
    let mut put = |value: u64, out: &mut Vec<u8>| {
        let used = value.encode_var(&mut buffer);
        out.extend_from_slice(&buffer[..used]);
    };
    put(runs.len() as u64, out);
    let mut end = 0u64;
    for run in runs {
        put(run.start - end, out);
        put(u64::from(run.length), out);
        out.push(run.byte);
        end = run.start + u64::from(run.length);
    }
    let crc = crc32fast::hash(&out[start..]);
    out.extend_from_slice(&crc.to_le_bytes());
}

fn try_decode_runs(payload: &[u8], bases: u64) -> Option<Vec<Run>> {
    let mut at = 0usize;
    let take = |at: &mut usize| {
        let (value, used) = u64::decode_var(payload.get(*at..)?)?;
        *at += used;
        Some(value)
    };
    let count = take(&mut at)?;
    let mut runs = Vec::with_capacity(usize::try_from(count).ok()?.min(payload.len()));
    let mut end = 0u64;
    for _ in 0..count {
        let start = end.checked_add(take(&mut at)?)?;
        let length = u32::try_from(take(&mut at)?).ok()?;
        let byte = *payload.get(at)?;
        at += 1;
        end = start.checked_add(u64::from(length))?;
        let valid = length > 0 && base_code(byte).is_none() && !byte.is_ascii_lowercase();
        if !valid || end > bases {
            return None;
        }
        runs.push(Run {
            start,
            length,
            byte,
        });
    }
    (at == payload.len() && count > 0).then_some(runs)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn table() -> ContigTable {
        let runs = vec![
            Run {
                start: 3,
                length: 2,
                byte: b'N',
            },
            Run {
                start: 300,
                length: 1,
                byte: b'R',
            },
        ];
        ContigTable::new([10, 0, 1_000_000], runs)
    }

    #[test]
    fn round_trip() {
        let table = table();
        let mut bytes = Vec::new();
        let runs_offset = table.encode(&mut bytes);
        assert_eq!(bytes.len() as u64, table.encoded_bytes());
        assert!(runs_offset < bytes.len() as u64);
        let decoded = ContigTable::decode(&bytes, runs_offset).unwrap();
        assert_eq!(decoded, table);
        assert_eq!(decoded.starts(), [0, 10, 10, 1_000_010]);
        assert_eq!(decoded.contig_range(2).unwrap(), 10..1_000_010);
        assert!(decoded.contig_range(3).is_err());
        assert_eq!(decoded.contig_at(0), Some((0, 0..10)));
        assert_eq!(decoded.contig_at(9), Some((0, 0..10)));
        assert_eq!(decoded.contig_at(10), Some((2, 10..1_000_010)));
        assert_eq!(decoded.contig_at(1_000_010), None);
        let runs: Vec<u64> = decoded.runs_in(4..301).map(|run| run.start).collect();
        assert_eq!(runs, [3, 300]);
        assert_eq!(decoded.runs_in(5..300).count(), 0);
        assert_eq!(
            ContigTable::decode_runs(&bytes[runs_offset as usize..], decoded.bases()).unwrap(),
            decoded.runs
        );
    }

    #[test]
    fn multi_block_queries() {
        let lengths: Vec<u64> = (0..700)
            .map(|i| if i % 17 == 0 { 0 } else { (i % 50) + 10 })
            .collect();
        let table = ContigTable::new(lengths.iter().copied(), Vec::new());
        let mut bytes = Vec::new();
        let runs_offset = table.encode(&mut bytes);
        assert_eq!(runs_offset, bytes.len() as u64);
        let decoded = ContigTable::decode(&bytes, runs_offset).unwrap();
        let starts = decoded.starts();
        assert_eq!(starts.len(), 701);
        for index in [0, 1, 255, 256, 257, 511, 512, 699] {
            assert_eq!(
                decoded.contig_range(index).unwrap(),
                starts[index]..starts[index + 1]
            );
            if starts[index] < starts[index + 1] {
                assert_eq!(
                    decoded.contig_at(starts[index]),
                    Some((index, starts[index]..starts[index + 1]))
                );
            }
        }
        // Verify contigs_overlapping matches linear scan across block boundaries.
        let query = starts[250] + 3..starts[520] + 5;
        let mut found = Vec::new();
        decoded
            .contigs_overlapping(query.clone(), |c, r| found.push((c, r)))
            .unwrap();
        let expected: Vec<(u32, Range<u64>)> = (0..700)
            .filter_map(|c| {
                let r = starts[c]..starts[c + 1];
                (r.end > query.start && r.start < query.end && !r.is_empty())
                    .then_some((c as u32, r))
            })
            .collect();
        assert_eq!(found, expected);
    }

    #[test]
    fn damaged_tables_fail() {
        let mut bytes = Vec::new();
        let runs_offset = table().encode(&mut bytes);
        assert!(ContigTable::decode(&bytes[..bytes.len() - 1], runs_offset).is_err());
        let mut longer = bytes.clone();
        longer.push(0);
        assert!(ContigTable::decode(&longer, runs_offset).is_err());
        let mut flipped_contigs = bytes.clone();
        flipped_contigs[5] ^= 1;
        assert!(matches!(
            ContigTable::decode(&flipped_contigs, runs_offset),
            Err(IndexError::Checksum(_))
        ));
        let mut flipped_runs = bytes.clone();
        flipped_runs[runs_offset as usize] ^= 1;
        assert!(matches!(
            ContigTable::decode(&flipped_runs, runs_offset),
            Err(IndexError::Checksum(_))
        ));
        // A run past the entry end fails validation.
        let mut past = Vec::new();
        let past_runs = ContigTable::new(
            [4],
            vec![Run {
                start: 3,
                length: 2,
                byte: b'N',
            }],
        )
        .encode(&mut past);
        assert!(ContigTable::decode(&past, past_runs).is_err());
    }
}
