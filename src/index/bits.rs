//! Little-endian fields, bit-packed arrays and varints shared by the index files.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

/// The u64 at `offset`, or `None` past the end.
pub(crate) fn u64_at(bytes: &[u8], offset: usize) -> Option<u64> {
    let field = bytes.get(offset..offset.checked_add(8)?)?;
    Some(u64::from_le_bytes(field.try_into().ok()?))
}

/// The u32 at `offset`, or `None` past the end.
pub(crate) fn u32_at(bytes: &[u8], offset: usize) -> Option<u32> {
    let field = bytes.get(offset..offset.checked_add(4)?)?;
    Some(u32::from_le_bytes(field.try_into().ok()?))
}

/// The u16 at `offset`, or `None` past the end.
pub(crate) fn u16_at(bytes: &[u8], offset: usize) -> Option<u16> {
    let field = bytes.get(offset..offset.checked_add(2)?)?;
    Some(u16::from_le_bytes(field.try_into().ok()?))
}

/// Bits needed to write `value` (0 for 0).
pub(crate) fn bits_needed(value: u64) -> u32 {
    64 - value.leading_zeros()
}

/// The value of `width` bits (at most 57) that starts at bit `bit` of a bit-packed array, the
/// first value in the low bits. Bits past the end read as zero.
#[inline]
pub(crate) fn read_bits(bytes: &[u8], bit: u64, width: u32) -> u64 {
    if width == 0 {
        return 0;
    }
    let start = (bit / 8) as usize;
    let word = match bytes.get(start..).and_then(|tail| tail.first_chunk::<8>()) {
        Some(word) => u64::from_le_bytes(*word),
        None => {
            let mut word = [0u8; 8];
            let tail = bytes.get(start..).unwrap_or_default();
            word[..tail.len()].copy_from_slice(tail);
            u64::from_le_bytes(word)
        }
    };
    (word >> (bit % 8)) & ((1u64 << width) - 1)
}

/// Appends values of a fixed width to a bit-packed array.
pub(crate) struct BitWriter<'a> {
    out: &'a mut Vec<u8>,
    buffer: u64,
    fill: u32,
}

impl<'a> BitWriter<'a> {
    pub(crate) fn new(out: &'a mut Vec<u8>) -> Self {
        Self {
            out,
            buffer: 0,
            fill: 0,
        }
    }

    /// Appends the low `width` bits (at most 57) of `value`.
    #[inline]
    pub(crate) fn push(&mut self, value: u64, width: u32) {
        let masked = value & ((1u64 << width) - 1);
        let next = self.fill + width;
        self.buffer |= masked << self.fill;
        if next >= 64 {
            self.out.extend_from_slice(&self.buffer.to_le_bytes());
            self.buffer = masked >> (64 - self.fill);
            self.fill = next - 64;
        } else {
            self.fill = next;
        }
    }

    #[inline]
    pub(crate) fn push_zeros(&mut self, zeros: u64) {
        let next = u64::from(self.fill) + zeros;
        if next >= 64 {
            self.out.extend_from_slice(&self.buffer.to_le_bytes());
            self.buffer = 0;
            let bytes = (next / 64 - 1) as usize * 8;
            self.out.resize(self.out.len() + bytes, 0);
        }
        self.fill = (next % 64) as u32;
    }

    pub(crate) fn finish(self) {
        let bytes = self.fill.div_ceil(8) as usize;
        self.out
            .extend_from_slice(&self.buffer.to_le_bytes()[..bytes]);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_support::rng;
    use rand::RngExt;

    #[test]
    fn bits_round_trip() {
        let mut draws = rng(3);
        for width in [0u32, 1, 5, 13, 32, 41, 57] {
            let values: Vec<u64> = (0..200)
                .map(|_| draws.random::<u64>() & ((1u64 << width) - 1))
                .collect();
            let mut out = vec![0xaa];
            let mut writer = BitWriter::new(&mut out);
            for value in &values {
                writer.push(*value, width);
            }
            writer.finish();
            assert_eq!(out.len(), 1 + (200 * width as usize).div_ceil(8));
            for (index, value) in values.iter().enumerate() {
                assert_eq!(
                    read_bits(&out[1..], index as u64 * u64::from(width), width),
                    *value
                );
            }
        }
        assert_eq!(read_bits(&[0xff], 4, 8), 0x0f);
    }

    #[test]
    fn fields_read_checked() {
        assert_eq!(u64_at(&[0; 7], 0), None);
        assert_eq!(u32_at(&[1, 0, 0, 0], 0), Some(1));
        assert_eq!(u16_at(&[1, 2], 1), None);
        assert_eq!(bits_needed(0), 0);
        assert_eq!(bits_needed(255), 8);
    }
}
