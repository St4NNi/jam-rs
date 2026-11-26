//! Block-partitioned Elias-Fano offsets for multi-entry color sets: 256 color sets per block,
//! with a 16-byte directory entry per block so a lookup decodes only the touched blocks.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::IndexError;
use super::bits::{BitWriter, bits_needed, read_bits, u64_at};

/// Multi-entry color sets per Elias-Fano offset block.
pub(crate) const EF_BLOCK: usize = 256;
/// Bytes of one block directory entry: base byte offset (u64) and block byte start (u64).
pub(crate) const EF_DIR_ENTRY_BYTES: u64 = 16;

/// Bytes of the block directory for `multi_sets` multi-entry color sets (including its sentinel),
/// or 0 when there are none.
pub(crate) fn directory_bytes(multi_sets: u64) -> u64 {
    if multi_sets == 0 {
        0
    } else {
        (multi_sets.div_ceil(EF_BLOCK as u64) + 1) * EF_DIR_ENTRY_BYTES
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
    let dir_bytes = (blocks + 1) * EF_DIR_ENTRY_BYTES as usize;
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
        let dir_at = block * EF_DIR_ENTRY_BYTES as usize;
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
    let sentinel_at = blocks * EF_DIR_ENTRY_BYTES as usize;
    out[sentinel_at..sentinel_at + 8].copy_from_slice(&base_offset.to_le_bytes());
    out[sentinel_at + 8..sentinel_at + 16].copy_from_slice(&total_section_bytes.to_le_bytes());
    out
}

/// Decodes a directory pair (32 bytes at `block * 16`) into `(base_offset, block_start, block_end)`.
pub(crate) fn decode_dir_pair(
    bytes: &[u8],
    section_bytes: u64,
    total_data_bytes: u64,
    dir_bytes: u64,
) -> Result<(u64, u64, u64), IndexError> {
    let damaged = || IndexError::format("color set offsets");
    let base_offset = u64_at(bytes, 0).ok_or_else(damaged)?;
    let block_start = u64_at(bytes, 8).ok_or_else(damaged)?;
    let next_start = u64_at(bytes, 24).ok_or_else(damaged)?;
    if base_offset > total_data_bytes
        || block_start < dir_bytes
        || block_start >= next_start
        || next_start > section_bytes
    {
        return Err(damaged());
    }
    Ok((base_offset, block_start, next_start))
}

/// Decodes one Elias-Fano block of `count` (`1..=EF_BLOCK`) multi-entry color sets into `out`,
/// producing `count + 1` ascending byte offsets starting at `base_offset`.
pub(crate) fn decode_ef_block(
    bytes: &[u8],
    base_offset: u64,
    count: usize,
    total_data_bytes: u64,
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
    out.push(base_offset);
    let mut prev = base_offset;
    for (index, &high) in highs[..count].iter().enumerate() {
        let low = read_bits(
            payload,
            bit_pos + (index as u64) * u64::from(low_bits),
            low_bits,
        );
        let rel = (high << low_bits) | low;
        let abs = base_offset
            .checked_add(rel)
            .filter(|&v| v >= prev && v <= total_data_bytes)
            .ok_or_else(damaged)?;
        out.push(abs);
        prev = abs;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_support::rng;
    use rand::RngExt;

    #[test]
    fn elias_fano_offsets_round_trip() {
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
                let at = block * EF_DIR_ENTRY_BYTES as usize;
                let (base, start, end) =
                    decode_dir_pair(&encoded[at..at + 32], encoded.len() as u64, total_data, dir)
                        .unwrap();
                let count = (lengths.len() - block * EF_BLOCK).min(EF_BLOCK);
                decode_ef_block(
                    &encoded[start as usize..end as usize],
                    base,
                    count,
                    total_data,
                    &mut decoded,
                )
                .unwrap();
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

    #[test]
    fn damaged_elias_fano_refused() {
        let encoded = encode_color_offsets([10, 20, 30].into_iter());
        let dir = directory_bytes(3);
        let (base, start, end) =
            decode_dir_pair(&encoded[..32], encoded.len() as u64, 60, dir).unwrap();
        let mut out = Vec::new();
        assert!(decode_ef_block(&[], base, 3, 60, &mut out).is_err());
        assert!(
            decode_ef_block(
                &encoded[start as usize..end as usize - 1],
                base,
                3,
                60,
                &mut out
            )
            .is_err()
        );
        assert!(decode_dir_pair(&encoded[..32], encoded.len() as u64, 59, dir).is_ok());
        assert!(
            decode_ef_block(
                &encoded[start as usize..end as usize],
                base,
                3,
                59,
                &mut out
            )
            .is_err()
        );
    }
}
