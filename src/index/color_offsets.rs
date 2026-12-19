//! Elias-Fano offsets of multi-entry color sets into their logical stream, and the blocks of
//! 16 KiB that store that stream raw or as zstd frames.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::IndexError;
use super::bits::{BitWriter, bits_needed, read_bits, u64_at};
use rayon::prelude::*;
use std::cell::RefCell;
use std::ops::Range;

/// Logical bytes of one color set block; the last block may be shorter.
pub(crate) const COLOR_BLOCK: u64 = 16 << 10;
/// The zstd level of color set blocks.
const BLOCK_LEVEL: i32 = 3;
/// Blocks compressed in parallel per batch (64 x 16 KiB = 1 MiB staging RAM).
const PACK_BATCH: usize = 64;

thread_local! {
    static INFLATER: RefCell<Option<zstd::bulk::Decompressor<'static>>> = const {
        RefCell::new(None)
    };
}

/// Packs the logical stream of color sets into blocks of `COLOR_BLOCK` bytes. A block is stored
/// as a zstd frame when that saves at least a sixteenth of it, else raw.
pub(crate) struct BlockPacker {
    block: Vec<u8>,
    pending: Vec<Vec<u8>>,
    pool: Vec<Vec<u8>>,
    frame: Vec<u8>,
    compressor: zstd::bulk::Compressor<'static>,
    /// The stored end of each finished block.
    ends: Vec<u64>,
}

impl BlockPacker {
    pub(crate) fn new() -> Result<Self, IndexError> {
        Ok(Self {
            block: Vec::with_capacity(COLOR_BLOCK as usize),
            pending: Vec::with_capacity(PACK_BATCH),
            pool: Vec::with_capacity(PACK_BATCH),
            frame: Vec::with_capacity(COLOR_BLOCK as usize),
            compressor: zstd::bulk::Compressor::new(BLOCK_LEVEL)?,
            ends: Vec::new(),
        })
    }

    /// Appends logical bytes and hands each finished block to `emit`.
    pub(crate) fn push(
        &mut self,
        mut bytes: &[u8],
        mut emit: impl FnMut(&[u8]) -> Result<(), IndexError>,
    ) -> Result<(), IndexError> {
        while !bytes.is_empty() {
            let take = bytes.len().min(COLOR_BLOCK as usize - self.block.len());
            self.block.extend_from_slice(&bytes[..take]);
            bytes = &bytes[take..];
            if self.block.len() == COLOR_BLOCK as usize {
                let next = self
                    .pool
                    .pop()
                    .unwrap_or_else(|| Vec::with_capacity(COLOR_BLOCK as usize));
                let full = std::mem::replace(&mut self.block, next);
                self.pending.push(full);
                if self.pending.len() == PACK_BATCH {
                    self.flush_batch(&mut emit)?;
                }
            }
        }
        Ok(())
    }

    /// Hands the last block to `emit` and returns the stored end of every block.
    pub(crate) fn finish(
        mut self,
        mut emit: impl FnMut(&[u8]) -> Result<(), IndexError>,
    ) -> Result<Vec<u64>, IndexError> {
        if !self.block.is_empty() {
            let tail = std::mem::take(&mut self.block);
            self.pending.push(tail);
        }
        if !self.pending.is_empty() {
            self.flush_batch(&mut emit)?;
        }
        Ok(self.ends)
    }

    fn flush_batch(
        &mut self,
        emit: &mut impl FnMut(&[u8]) -> Result<(), IndexError>,
    ) -> Result<(), IndexError> {
        if self.pending.len() == 1 {
            let mut block = self.pending.pop().expect("one pending block");
            let room = block.len() * 15 / 16;
            self.frame.clear();
            self.frame.reserve(block.len());
            let packed = self
                .compressor
                .compress_to_buffer(&block, &mut self.frame)
                .ok()
                .filter(|&bytes| bytes <= room);
            let stored = match packed {
                Some(bytes) => &self.frame[..bytes],
                None => &block[..],
            };
            emit(stored)?;
            let start = self.ends.last().copied().unwrap_or(0);
            self.ends.push(start + stored.len() as u64);
            block.clear();
            self.pool.push(block);
            return Ok(());
        }
        // Compress queued blocks in parallel and emit in exact deterministic order.
        let packed: Vec<Result<Option<Vec<u8>>, IndexError>> = self
            .pending
            .par_iter()
            .map_init(
                || {
                    (
                        zstd::bulk::Compressor::new(BLOCK_LEVEL),
                        Vec::with_capacity(COLOR_BLOCK as usize),
                    )
                },
                |(comp, frame), block| {
                    let comp = comp.as_mut().map_err(|err| {
                        IndexError::Io(std::io::Error::new(err.kind(), err.to_string()))
                    })?;
                    let room = block.len() * 15 / 16;
                    frame.clear();
                    frame.reserve(block.len());
                    let kept = comp
                        .compress_to_buffer(block, frame)
                        .ok()
                        .filter(|&bytes| bytes <= room);
                    Ok(kept.map(|bytes| frame[..bytes].to_vec()))
                },
            )
            .collect();
        for (mut block, maybe_frame) in self.pending.drain(..).zip(packed) {
            let maybe_frame = maybe_frame?;
            let stored = match &maybe_frame {
                Some(frame) => frame.as_slice(),
                None => block.as_slice(),
            };
            emit(stored)?;
            let start = self.ends.last().copied().unwrap_or(0);
            self.ends.push(start + stored.len() as u64);
            block.clear();
            self.pool.push(block);
        }
        Ok(())
    }
}

/// Where the blocks of the color set stream lie in their section. A block stored with as many
/// bytes as it holds is raw; a shorter one is a zstd frame.
#[derive(Clone, Debug, Default)]
pub(crate) struct ColorBlocks {
    /// Logical bytes of the stream.
    bytes: u64,
    /// The stored end of each block in the section.
    ends: Vec<u64>,
}

impl ColorBlocks {
    /// Checks the stored ends of a stream of `bytes` logical bytes in a section of `stored` bytes:
    /// one per block, ascending, and no block stored larger than it holds.
    pub(crate) fn new(bytes: u64, ends: Vec<u64>, stored: u64) -> Result<Self, IndexError> {
        let blocks = Self { bytes, ends };
        let mut start = 0u64;
        if blocks.ends.len() as u64 != bytes.div_ceil(COLOR_BLOCK) {
            return Err(IndexError::format("color set blocks"));
        }
        let mut sound = true;
        for (block, &end) in blocks.ends.iter().enumerate() {
            let holds = blocks.logical(block);
            sound &= start < end && end - start <= holds.end - holds.start;
            start = end;
        }
        match sound && start == stored {
            true => Ok(blocks),
            false => Err(IndexError::format("color set blocks")),
        }
    }

    /// Bytes of block count `blocks` in the directory.
    pub(crate) fn encoded_bytes(blocks: usize) -> usize {
        8 * blocks
    }

    /// Logical bytes of the stream.
    pub(crate) fn bytes(&self) -> u64 {
        self.bytes
    }

    /// Bytes of the directory in RAM.
    pub(crate) fn resident_bytes(&self) -> u64 {
        8 * self.ends.capacity() as u64
    }

    /// The logical bytes of `block` in the stream.
    pub(crate) fn logical(&self, block: usize) -> Range<u64> {
        let start = block as u64 * COLOR_BLOCK;
        start..(start + COLOR_BLOCK).min(self.bytes)
    }

    /// The stored bytes of `block` in its section.
    pub(crate) fn stored(&self, block: usize) -> Range<u64> {
        let start = block.checked_sub(1).map_or(0, |before| self.ends[before]);
        start..self.ends[block]
    }

    /// Whether `block` is stored as it is.
    pub(crate) fn is_raw(&self, block: usize) -> bool {
        let (stored, logical) = (self.stored(block), self.logical(block));
        stored.end - stored.start == logical.end - logical.start
    }

    /// Decodes the stored bytes of `block` into `out`.
    pub(crate) fn decode(
        &self,
        block: usize,
        stored: &[u8],
        out: &mut Vec<u8>,
    ) -> Result<(), IndexError> {
        let logical = self.logical(block);
        let bytes = (logical.end - logical.start) as usize;
        out.clear();
        if stored.len() == bytes {
            out.extend_from_slice(stored);
            return Ok(());
        }
        out.reserve(bytes);
        let size = INFLATER.with_borrow_mut(|slot| {
            let inflater = match slot {
                Some(inflater) => inflater,
                None => slot.insert(zstd::bulk::Decompressor::new().ok()?),
            };
            inflater.decompress_to_buffer(stored, out).ok()
        });
        match size == Some(bytes) && out.len() == bytes {
            true => Ok(()),
            false => Err(IndexError::format(format!("color set block {block}"))),
        }
    }
}

/// Multi-entry color sets per Elias-Fano offset block.
pub(crate) const EF_BLOCK: usize = 256;
/// Bytes of one block directory entry: base byte offset (u64) and block byte start (u64).
pub(crate) const EF_ENTRY_BYTES: u64 = 16;

/// Bytes of the block directory for `multi_sets` multi-entry color sets (including its sentinel),
/// or 0 when there are none.
pub(crate) fn directory_bytes(multi_sets: u64) -> u64 {
    if multi_sets == 0 {
        0
    } else {
        (multi_sets.div_ceil(EF_BLOCK as u64) + 1) * EF_ENTRY_BYTES
    }
}

/// Encodes the byte offsets of multi-entry color sets from their encoded byte lengths without
/// materializing a full `Vec<usize>`. Returns an empty vector when `lengths` is empty.
pub(crate) fn encode_color_offsets(lengths: impl ExactSizeIterator<Item = usize>) -> Vec<u8> {
    let total = lengths.len();
    if total == 0 {
        return Vec::new();
    }
    let blocks = total.div_ceil(EF_BLOCK);
    let dir_bytes = (blocks + 1) * EF_ENTRY_BYTES as usize;
    let mut out = vec![0u8; dir_bytes];
    let mut base_offset = 0u64;
    let mut ends = Vec::with_capacity(EF_BLOCK);
    let mut iter = lengths;
    let mut block = 0usize;
    let mut seen = 0usize;
    loop {
        ends.clear();
        let mut rel = 0u64;
        for len in iter.by_ref().take(EF_BLOCK) {
            rel += len as u64;
            ends.push(rel);
        }
        if ends.is_empty() {
            break;
        }
        assert!(block < blocks, "color offset iterator yielded extra items");
        seen += ends.len();
        let block_start = out.len() as u64;
        let dir_at = block * EF_ENTRY_BYTES as usize;
        out[dir_at..dir_at + 8].copy_from_slice(&base_offset.to_le_bytes());
        out[dir_at + 8..dir_at + 16].copy_from_slice(&block_start.to_le_bytes());
        let span = rel;
        let low_bits = bits_needed(span / ends.len() as u64);
        debug_assert!(low_bits <= 56);
        out.push(low_bits as u8);
        let mut writer = BitWriter::new(&mut out);
        let mut group = 0u64;
        for &end in &ends {
            let high = end >> low_bits;
            while group < high {
                writer.push(0, 1);
                group += 1;
            }
            writer.push(1, 1);
        }
        if low_bits > 0 {
            for &end in &ends {
                writer.push(end, low_bits);
            }
        }
        writer.finish();
        base_offset += span;
        block += 1;
    }
    assert_eq!(seen, total, "color offset iterator length mismatch");
    let total_section_bytes = out.len() as u64;
    let sentinel_at = blocks * EF_ENTRY_BYTES as usize;
    out[sentinel_at..sentinel_at + 8].copy_from_slice(&base_offset.to_le_bytes());
    out[sentinel_at + 8..sentinel_at + 16].copy_from_slice(&total_section_bytes.to_le_bytes());
    out
}

/// One block of the offset directory: the stream offset where its sets start, its stored bytes
/// in the section, and the stream offset where the next block, or the end, starts.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(crate) struct OffsetBlock {
    pub base: u64,
    pub stored: Range<u64>,
    pub end: u64,
}

/// Decodes the directory pair of `block` of `blocks` (32 bytes at `block * 16`), checked alike
/// for every reader: offsets start at zero and ascend, and the sentinel after the last block
/// closes both the stream and the section.
pub(crate) fn decode_dir_pair(
    bytes: &[u8],
    (block, blocks): (usize, usize),
    section_bytes: u64,
    total_data_bytes: u64,
    dir_bytes: u64,
) -> Result<OffsetBlock, IndexError> {
    let damaged = || IndexError::format("color set offsets");
    let word = |at: usize| u64_at(bytes, at).ok_or_else(damaged);
    let (base, start, end, next_start) = (word(0)?, word(8)?, word(16)?, word(24)?);
    let first = block == 0 && (base != 0 || start != dir_bytes);
    let last = block + 1 == blocks && (end != total_data_bytes || next_start != section_bytes);
    if block >= blocks
        || first
        || last
        || base > end
        || end > total_data_bytes
        || start < dir_bytes
        || start >= next_start
        || next_start > section_bytes
    {
        return Err(damaged());
    }
    Ok(OffsetBlock {
        base,
        stored: start..next_start,
        end,
    })
}

/// Decodes one Elias-Fano block of `count` (`1..=EF_BLOCK`) multi-entry color sets into `out`,
/// producing `count + 1` ascending byte offsets from `block.base` to exactly `block.end`.
pub(crate) fn decode_ef_block(
    bytes: &[u8],
    block: &OffsetBlock,
    count: usize,
    out: &mut Vec<u64>,
) -> Result<(), IndexError> {
    let damaged = || IndexError::format("color set offsets");
    if count == 0 || count > EF_BLOCK || bytes.is_empty() {
        return Err(damaged());
    }
    let low_bits = u32::from(bytes[0]);
    if low_bits > 56 {
        return Err(damaged());
    }
    let payload = &bytes[1..];
    let total_bits = (payload.len() as u64) * 8;
    let mut highs = [0u64; EF_BLOCK];
    let mut ones = 0usize;
    let mut group = 0u64;
    let mut bit_pos = 0u64;
    for &byte in payload {
        for bit in 0..8 {
            if (byte >> bit) & 1 != 0 {
                highs[ones] = group;
                ones += 1;
                bit_pos += 1;
                if ones == count {
                    break;
                }
            } else {
                group += 1;
                bit_pos += 1;
            }
        }
        if ones == count {
            break;
        }
    }
    if ones != count {
        return Err(damaged());
    }
    let low_bits_total = (count as u64) * u64::from(low_bits);
    let expected_bytes = (bit_pos + low_bits_total).div_ceil(8);
    if bit_pos + low_bits_total > total_bits || expected_bytes != payload.len() as u64 {
        return Err(damaged());
    }
    out.clear();
    out.reserve(count + 1);
    out.push(block.base);
    let mut prev = block.base;
    for (index, &high) in highs[..count].iter().enumerate() {
        let low = read_bits(
            payload,
            bit_pos + (index as u64) * u64::from(low_bits),
            low_bits,
        );
        // High bits shifted past 64 bits are damage, not a wrapped offset.
        let rel = (high.checked_mul(1 << low_bits)).ok_or_else(damaged)? | low;
        let abs = block
            .base
            .checked_add(rel)
            .filter(|&v| v >= prev && v <= block.end)
            .ok_or_else(damaged)?;
        out.push(abs);
        prev = abs;
    }
    match prev == block.end {
        true => Ok(()),
        false => Err(damaged()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_support::rng;
    use rand::RngExt;

    #[test]
    fn offsets_round_trip() {
        assert!(encode_color_offsets(std::iter::empty()).is_empty());
        assert_eq!(directory_bytes(0), 0);
        let mut draws = rng(0xef01);
        for lengths in [
            vec![5],
            vec![1; 255],
            vec![1; 256],
            vec![1; 257],
            // Wildly skewed lengths: one 10 MiB set mixed with tiny 2-byte sets.
            {
                let mut v = vec![2; 256];
                v[13] = 10_000_000;
                v[255] = 500_000;
                v
            },
            // Multiple blocks with varied lengths.
            (0..700)
                .map(|_| match draws.random_range(0..20) {
                    0 => draws.random_range(100..50_000),
                    _ => draws.random_range(2..24),
                })
                .collect::<Vec<_>>(),
        ] {
            let encoded = encode_color_offsets(lengths.iter().copied());
            let total_data: u64 = lengths.iter().map(|&l| l as u64).sum();
            let dir = directory_bytes(lengths.len() as u64);
            let blocks = lengths.len().div_ceil(EF_BLOCK);
            let mut expected_at = 0u64;
            let mut decoded = Vec::new();
            for block in 0..blocks {
                let at = block * EF_ENTRY_BYTES as usize;
                let pair = &encoded[at..at + 32];
                let size = encoded.len() as u64;
                let entry = decode_dir_pair(pair, (block, blocks), size, total_data, dir).unwrap();
                let count = (lengths.len() - block * EF_BLOCK).min(EF_BLOCK);
                let stored = entry.stored.start as usize..entry.stored.end as usize;
                decode_ef_block(&encoded[stored], &entry, count, &mut decoded).unwrap();
                assert_eq!(decoded.len(), count + 1);
                for (slot, &len) in lengths[block * EF_BLOCK..block * EF_BLOCK + count]
                    .iter()
                    .enumerate()
                {
                    assert_eq!(
                        decoded[slot]..decoded[slot + 1],
                        expected_at..expected_at + len as u64
                    );
                    expected_at += len as u64;
                }
            }
            assert_eq!(expected_at, total_data);
        }
        // Compactness check: typical multi-entry offsets take far less than 8 bytes per set.
        let typical: Vec<usize> = (0..10_000).map(|i| 4 + (i % 16)).collect();
        let encoded = encode_color_offsets(typical.iter().copied());
        assert!(
            encoded.len() < typical.len() * 2,
            "got {} bytes",
            encoded.len()
        );
    }

    /// Packs `stream` in pieces of `piece` bytes and decodes every block back.
    fn packed_blocks(stream: &[u8], piece: usize) -> (Vec<u8>, ColorBlocks) {
        let mut packer = BlockPacker::new().unwrap();
        let mut stored = Vec::new();
        for chunk in stream.chunks(piece) {
            packer
                .push(chunk, |bytes| {
                    stored.extend_from_slice(bytes);
                    Ok(())
                })
                .unwrap();
        }
        let ends = packer
            .finish(|bytes| {
                stored.extend_from_slice(bytes);
                Ok(())
            })
            .unwrap();
        let blocks = ColorBlocks::new(stream.len() as u64, ends, stored.len() as u64).unwrap();
        let mut logical = Vec::new();
        let mut block = Vec::new();
        for index in 0..stream.len().div_ceil(COLOR_BLOCK as usize) {
            let range = blocks.stored(index);
            let bytes = &stored[range.start as usize..range.end as usize];
            blocks.decode(index, bytes, &mut block).unwrap();
            assert_eq!(block.len() as u64, {
                let holds = blocks.logical(index);
                holds.end - holds.start
            });
            logical.extend_from_slice(&block);
        }
        assert_eq!(logical, stream);
        (stored, blocks)
    }

    #[test]
    fn blocks_round_trip() {
        let mut draws = rng(0xc010);
        let noise: Vec<u8> = (0..100_000).map(|_| draws.random()).collect();
        let repeats: Vec<u8> = (0..100_000u32).map(|at| (at % 7) as u8).collect();
        let mixed: Vec<u8> = noise[..30_000]
            .iter()
            .chain(&repeats[..50_000])
            .chain(&noise[..20_001])
            .copied()
            .collect();
        let cases = [
            (&noise, 1, 7),
            (&repeats, 333, 0),
            (&mixed, 16_384, 3),
            (&mixed, 99_999, 3),
        ];
        for (stream, piece, raw) in cases {
            let (stored, blocks) = packed_blocks(stream, piece);
            let count = stream.len().div_ceil(COLOR_BLOCK as usize);
            let stays = (0..count).filter(|&block| blocks.is_raw(block)).count();
            assert_eq!(stays, raw, "{piece}");
            assert!(stored.len() <= stream.len());
        }
        let (_, blocks) = packed_blocks(&repeats[..10], 3);
        assert!(blocks.is_raw(0));
        assert!(packed_blocks(&[], 1).0.is_empty());
    }

    #[test]
    fn damaged_blocks_refused() {
        let repeats: Vec<u8> = (0..40_000u32).map(|at| (at % 5) as u8).collect();
        let (stored, blocks) = packed_blocks(&repeats, 4_096);
        let ends: Vec<u64> = (0..3).map(|block| blocks.stored(block).end).collect();
        let total = stored.len() as u64;
        let bytes = repeats.len() as u64;
        assert!(ColorBlocks::new(bytes, ends.clone(), total).is_ok());
        assert!(ColorBlocks::new(bytes, ends.clone(), total + 1).is_err());
        assert!(ColorBlocks::new(bytes, ends[..2].to_vec(), total).is_err());
        assert!(ColorBlocks::new(bytes + COLOR_BLOCK, ends.clone(), total).is_err());
        assert!(ColorBlocks::new(bytes, vec![ends[1], ends[0], ends[2]], total).is_err());
        assert!(ColorBlocks::new(bytes, vec![0, ends[1], ends[2]], total).is_err());
        // A stored block larger than it holds is neither raw nor a frame.
        assert!(ColorBlocks::new(10, vec![11], 11).is_err());
        assert!(ColorBlocks::new(0, Vec::new(), 0).is_ok());
        let mut frame = stored[..ends[0] as usize].to_vec();
        let mut out = Vec::new();
        frame[ends[0] as usize / 2] ^= 0x55;
        assert!(blocks.decode(0, &frame, &mut out).is_err() || out != repeats[..out.len()]);
        assert!(
            blocks
                .decode(0, &frame[..frame.len() - 1], &mut out)
                .is_err()
        );
    }

    #[test]
    fn damaged_offsets_refused() {
        let encoded = encode_color_offsets([10, 20, 30].into_iter());
        let (dir, size) = (directory_bytes(3), encoded.len() as u64);
        let entry = decode_dir_pair(&encoded[..32], (0, 1), size, 60, dir).unwrap();
        let stored = entry.stored.start as usize..entry.stored.end as usize;
        let mut out = Vec::new();
        assert!(decode_ef_block(&[], &entry, 3, &mut out).is_err());
        let cut = stored.start..stored.end - 1;
        assert!(decode_ef_block(&encoded[cut], &entry, 3, &mut out).is_err());
        // The sentinel closes the stream and the section exactly, and only after the last block.
        assert!(decode_dir_pair(&encoded[..32], (0, 1), size, 59, dir).is_err());
        assert!(decode_dir_pair(&encoded[..32], (0, 1), size + 1, 60, dir).is_err());
        assert!(decode_dir_pair(&encoded[..32], (0, 2), size, 60, dir).is_ok());
        assert!(decode_dir_pair(&encoded[..32], (1, 1), size, 60, dir).is_err());
        // Offsets end at the next base: one short or one past fails.
        for end in [59, 61] {
            let short = OffsetBlock {
                end,
                ..entry.clone()
            };
            assert!(decode_ef_block(&encoded[stored.clone()], &short, 3, &mut out).is_err());
        }
        // High bits that a shift by the low width pushes past 64 bits do not wrap: one set in
        // group 256 with 56 low bits of 7.
        let mut block = vec![56u8];
        let mut bits = vec![false; 256];
        bits.push(true);
        bits.extend((0..56).map(|at| (7u64 >> at) & 1 == 1));
        block.extend(bits.chunks(8).map(|byte| {
            (byte.iter().enumerate()).fold(0u8, |acc, (at, &bit)| acc | u8::from(bit) << at)
        }));
        let wrapped = OffsetBlock {
            base: 0,
            stored: 0..block.len() as u64,
            end: 7,
        };
        assert!(decode_ef_block(&block, &wrapped, 1, &mut out).is_err());
        let wide = OffsetBlock {
            end: u64::MAX,
            ..wrapped
        };
        assert!(decode_ef_block(&block, &wide, 1, &mut out).is_err());
    }

    /// Bases of later blocks that disagree with the end of the block before fail both the
    /// block before and the block itself, so no reader takes another stream offset.
    #[test]
    fn blocks_chain_exactly() {
        let lengths: Vec<usize> = (0..600).map(|at| 2 + at % 13).collect();
        let total: u64 = lengths.iter().map(|&l| l as u64).sum();
        let encoded = encode_color_offsets(lengths.iter().copied());
        let (dir, size, blocks) = (directory_bytes(600), encoded.len() as u64, 3);
        let decode = |encoded: &[u8], block: usize| {
            let at = block * EF_ENTRY_BYTES as usize;
            let entry = decode_dir_pair(&encoded[at..at + 32], (block, blocks), size, total, dir)?;
            let count = (600 - block * EF_BLOCK).min(EF_BLOCK);
            let stored = entry.stored.start as usize..entry.stored.end as usize;
            decode_ef_block(&encoded[stored], &entry, count, &mut Vec::new())
        };
        assert!((0..blocks).all(|block| decode(&encoded, block).is_ok()));
        let base = EF_ENTRY_BYTES as usize;
        for change in [-1i64, 1] {
            let mut moved = encoded.clone();
            let value = u64_at(&moved, base)
                .unwrap()
                .checked_add_signed(change)
                .unwrap();
            moved[base..base + 8].copy_from_slice(&value.to_le_bytes());
            assert!(decode(&moved, 0).is_err() && decode(&moved, 1).is_err());
            assert!(decode(&moved, 2).is_ok());
        }
    }
}
