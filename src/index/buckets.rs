//! The two bucket encodings of the seeds file: a sketch bucket holds the check values and color set
//! ids of its stored seeds; a locator bucket holds, in the same order, their seed locations.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::IndexError;
use super::bits::{BitWriter, bits_needed, read_bits, u16_at, u32_at};
use integer_encoding::VarInt;
use std::cell::RefCell;
use std::mem::MaybeUninit;
use std::ops::Range;

const SKETCH_HEADER_BYTES: usize = 4;
const LOCATOR_HEADER_BYTES: usize = 8;
/// Maximum escaped values in a mode-0 value array (19 bits in the spec word).
const MAX_ESCAPES: usize = (1 << 19) - 1;
/// Maximum class-1 count in a mode-1 value array (19 bits in the spec word).
const MAX_HIGH: usize = (1 << 19) - 1;
/// Maximum class-1 count in a mode-2 value array (14 bits in the spec word).
const MAX_MID: usize = (1 << 14) - 1;
/// Maximum class-2 count in a mode-2 value array (16 bits in the extra halfword).
const MAX_RARE: usize = u16::MAX as usize;
/// Limit the stack histogram to eight kibibytes and sort larger values instead.
const HISTOGRAM_SIZE: usize = 2048;
/// Minimum Elias-Fano group size at which `SketchBucket::find` switches from linear scan to binary
/// search over the sorted low parts of the group.
const BISECT_GROUP: u64 = 8;

/// Compact value-array encoding: mode 0 (width + bit-packed delta escapes), mode 1 (2-class
/// bit-packed), or mode 2 (3-class bit-packed). Modes 0 and 1 take 4 header bytes; mode 2 takes 6.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct ValueSpec {
    mode: u8,
    widths: [u8; 3],
    counts: [u32; 2],
}

impl ValueSpec {
    #[inline]
    const fn escaped(width: u32, escapes: u32, esc_bits: u32) -> Self {
        Self {
            mode: 0,
            widths: [width as u8, esc_bits as u8, 0],
            counts: [escapes, 0],
        }
    }

    #[inline]
    const fn pair(w0: u32, w1: u32, high: u32) -> Self {
        Self {
            mode: 1,
            widths: [w0 as u8, w1 as u8, 0],
            counts: [high, 0],
        }
    }

    #[inline]
    const fn triple(w0: u32, w1: u32, w2: u32, mid: u32, rare: u32) -> Self {
        Self {
            mode: 2,
            widths: [w0 as u8, w1 as u8, w2 as u8],
            counts: [mid, rare],
        }
    }

    #[inline]
    const fn header_bytes(self) -> usize {
        if self.mode == 2 { 6 } else { 4 }
    }

    fn encode(self, out: &mut Vec<u8>) {
        match self.mode {
            0 => {
                let esc = self.counts[0];
                let eb = if esc == 0 {
                    0
                } else {
                    u32::from(self.widths[1]) - 1
                };
                let word = (u32::from(self.widths[0]) << 24) | (eb << 19) | esc;
                out.extend_from_slice(&word.to_le_bytes());
            }
            1 => {
                let word = (1u32 << 30)
                    | (u32::from(self.widths[0]) << 25)
                    | (u32::from(self.widths[1]) << 19)
                    | self.counts[0];
                out.extend_from_slice(&word.to_le_bytes());
            }
            _ => {
                let word = (2u32 << 30)
                    | (u32::from(self.widths[0]) << 25)
                    | (u32::from(self.widths[1]) << 20)
                    | (u32::from(self.widths[2]) << 14)
                    | self.counts[0];
                out.extend_from_slice(&word.to_le_bytes());
                out.extend_from_slice(&(self.counts[1] as u16).to_le_bytes());
            }
        }
    }

    #[inline(always)]
    fn decode(bytes: &[u8], at: usize) -> Option<(Self, usize)> {
        let word = u32_at(bytes, at)?;
        match word >> 30 {
            0 => {
                let width = (word >> 24) & 0x3f;
                let esc_field = (word >> 19) & 0x1f;
                let escapes = word & 0x7_ffff;
                if width > 32 {
                    return None;
                }
                if escapes == 0 {
                    if esc_field != 0 {
                        return None;
                    }
                    return Some((Self::escaped(width, 0, 0), 4));
                }
                if width > 31 || u64::from(escapes) > (1u64 << width) {
                    return None;
                }
                Some((Self::escaped(width, escapes, esc_field + 1), 4))
            }
            1 => {
                let w0 = (word >> 25) & 0x1f;
                let w1 = (word >> 19) & 0x3f;
                let high = word & 0x7_ffff;
                if w1 > 32 || high == 0 {
                    return None;
                }
                Some((Self::pair(w0, w1, high), 4))
            }
            2 => {
                let w0 = (word >> 25) & 0x1f;
                let w1 = (word >> 20) & 0x1f;
                let w2 = (word >> 14) & 0x3f;
                let mid = word & 0x3fff;
                let rare = u32::from(u16_at(bytes, at + 4)?);
                let split1 = (1u64 << w0) + (1u64 << w1);
                if w2 > 32 || mid == 0 || rare == 0 || split1 > u64::from(u32::MAX) {
                    return None;
                }
                Some((Self::triple(w0, w1, w2, mid, rare), 6))
            }
            _ => None,
        }
    }

    /// Payload bits for `count` values, or `None` when the spec counts are out of range.
    #[inline(always)]
    fn bit_len(self, count: u64) -> Option<u64> {
        match self.mode {
            0 => {
                let esc = u64::from(self.counts[0]);
                if esc > count {
                    return None;
                }
                Some(count * u64::from(self.widths[0]) + esc * u64::from(self.widths[1]))
            }
            1 => {
                let n1 = u64::from(self.counts[0]);
                if n1 >= count {
                    return None;
                }
                let n0 = count - n1;
                Some(count + n0 * u64::from(self.widths[0]) + n1 * u64::from(self.widths[1]))
            }
            _ => {
                let n1 = u64::from(self.counts[0]);
                let n2 = u64::from(self.counts[1]);
                let n_hi = n1 + n2;
                if n_hi >= count {
                    return None;
                }
                let n0 = count - n_hi;
                Some(
                    count
                        + n_hi
                        + n0 * u64::from(self.widths[0])
                        + n1 * u64::from(self.widths[1])
                        + n2 * u64::from(self.widths[2]),
                )
            }
        }
    }

    fn write_into(self, writer: &mut BitWriter<'_>, values: &[u32]) {
        match self.mode {
            0 => {
                let width = u32::from(self.widths[0]);
                let esc_bits = u32::from(self.widths[1]);
                let escapes = u64::from(self.counts[0]);
                let direct = (1u64 << width) - escapes;
                push_codes(writer, values, width, direct);
                if escapes > 0 {
                    for &value in values {
                        let v = u64::from(value);
                        if v >= direct {
                            writer.push(v - direct, esc_bits);
                        }
                    }
                }
            }
            1 => {
                let w0 = u32::from(self.widths[0]);
                let w1 = u32::from(self.widths[1]);
                let split0 = 1u64 << w0;
                for &value in values {
                    writer.push(u64::from(u64::from(value) >= split0), 1);
                }
                for &value in values {
                    let v = u64::from(value);
                    if v < split0 {
                        writer.push(v, w0);
                    }
                }
                for &value in values {
                    let v = u64::from(value);
                    if v >= split0 {
                        writer.push(v - split0, w1);
                    }
                }
            }
            _ => {
                let w0 = u32::from(self.widths[0]);
                let w1 = u32::from(self.widths[1]);
                let w2 = u32::from(self.widths[2]);
                let split0 = 1u64 << w0;
                let split1 = split0 + (1u64 << w1);
                for &value in values {
                    writer.push(u64::from(u64::from(value) >= split0), 1);
                }
                for &value in values {
                    let v = u64::from(value);
                    if v >= split0 {
                        writer.push(u64::from(v >= split1), 1);
                    }
                }
                for &value in values {
                    let v = u64::from(value);
                    if v < split0 {
                        writer.push(v, w0);
                    }
                }
                for &value in values {
                    let v = u64::from(value);
                    if v >= split0 && v < split1 {
                        writer.push(v - split0, w1);
                    }
                }
                for &value in values {
                    let v = u64::from(value);
                    if v >= split1 {
                        writer.push(v - split1, w2);
                    }
                }
            }
        }
    }

    /// Random-access decode of element `index` in a `count`-element array starting at bit `start`.
    #[inline(always)]
    fn get(self, bits: &[u8], start: u64, count: u64, index: u64) -> u32 {
        match self.mode {
            0 => {
                let width = u32::from(self.widths[0]);
                let value = read_bits(bits, start + index * u64::from(width), width);
                let direct = (1u64 << width) - u64::from(self.counts[0]);
                if value < direct {
                    return value as u32;
                }
                let esc_bits = u32::from(self.widths[1]);
                let esc_at = start + count * u64::from(width);
                let delta = read_bits(
                    bits,
                    esc_at + (value - direct) * u64::from(esc_bits),
                    esc_bits,
                );
                (direct + delta) as u32
            }
            1 => {
                let w0 = u64::from(self.widths[0]);
                let w1 = u64::from(self.widths[1]);
                let n0 = count - u64::from(self.counts[0]);
                let is_hi = read_bits(bits, start + index, 1);
                let hi = count_ones(bits, start, index);
                let lo = index - hi;
                let v0_bit = start + count + lo * w0;
                let v1_bit = start + count + n0 * w0 + hi * w1;
                // Branchless select avoids random 50/50 branch mispredictions on class lookups.
                let bit = if is_hi == 0 { v0_bit } else { v1_bit };
                let width = if is_hi == 0 { w0 } else { w1 } as u32;
                let base = if is_hi == 0 { 0 } else { 1u64 << w0 };
                (base + read_bits(bits, bit, width)) as u32
            }
            _ => {
                let w0 = u64::from(self.widths[0]);
                let w1 = u64::from(self.widths[1]);
                let w2 = u64::from(self.widths[2]);
                let n1 = u64::from(self.counts[0]);
                let n2 = u64::from(self.counts[1]);
                let n_hi = n1 + n2;
                let n0 = count - n_hi;
                let is_hi = read_bits(bits, start + index, 1);
                let hi = count_ones(bits, start, index);
                let f1_at = start + count;
                let v0_at = f1_at + n_hi;
                // Skip flag1 popcount on class-0 hits (typically 65-90% of lookups).
                if is_hi == 0 {
                    let lo = index - hi;
                    return read_bits(bits, v0_at + lo * w0, w0 as u32) as u32;
                }
                let is_rare = read_bits(bits, f1_at + hi, 1);
                let rare = count_ones(bits, f1_at, hi);
                let mid = hi - rare;
                let v1_at = v0_at + n0 * w0;
                let v2_at = v1_at + n1 * w1;
                let bit = if is_rare == 0 {
                    v1_at + mid * w1
                } else {
                    v2_at + rare * w2
                };
                let width = if is_rare == 0 { w1 } else { w2 } as u32;
                let base = if is_rare == 0 {
                    1u64 << w0
                } else {
                    (1u64 << w0) + (1u64 << w1)
                };
                (base + read_bits(bits, bit, width)) as u32
            }
        }
    }
}

/// Forward/backward O(1)-per-element sequential cursor over a `ValueSpec` array.
struct ValueCursor {
    mode: u8,
    w0: u64,
    w1: u64,
    w2: u64,
    flag0_bit: u64,
    flag1_bit: u64,
    flag0_idx: u64,
    flag0_word: u64,
    v0_bit: u64,
    v1_bit: u64,
    v2_bit: u64,
    direct: u64,
    split1: u64,
    masks: [u64; 3],
}

impl ValueCursor {
    fn new(spec: ValueSpec, bits: &[u8], start: u64, count: u64, at: u64) -> Self {
        let w0 = u64::from(spec.widths[0]);
        let w1 = u64::from(spec.widths[1]);
        let w2 = u64::from(spec.widths[2]);
        let masks = [
            mask_bits(w0 as u32),
            mask_bits(w1 as u32),
            mask_bits(w2 as u32),
        ];
        match spec.mode {
            0 => Self {
                mode: 0,
                w0,
                w1,
                w2,
                flag0_bit: 0,
                flag1_bit: 0,
                flag0_idx: u64::MAX,
                flag0_word: 0,
                v0_bit: start + at * w0,
                v1_bit: start + count * w0,
                v2_bit: 0,
                direct: (1u64 << w0) - u64::from(spec.counts[0]),
                split1: 0,
                masks,
            },
            1 => {
                let n0 = count - u64::from(spec.counts[0]);
                let hi = count_ones(bits, start, at);
                let lo = at - hi;
                let v0_base = start + count;
                let v1_base = v0_base + n0 * w0;
                Self {
                    mode: 1,
                    w0,
                    w1,
                    w2,
                    flag0_bit: start + at,
                    flag1_bit: 0,
                    flag0_idx: u64::MAX,
                    flag0_word: 0,
                    v0_bit: v0_base + lo * w0,
                    v1_bit: v1_base + hi * w1,
                    v2_bit: 0,
                    direct: 1u64 << w0,
                    split1: 0,
                    masks,
                }
            }
            _ => {
                let n1 = u64::from(spec.counts[0]);
                let n_hi = n1 + u64::from(spec.counts[1]);
                let n0 = count - n_hi;
                let hi = count_ones(bits, start, at);
                let lo = at - hi;
                let f1_base = start + count;
                let rare = count_ones(bits, f1_base, hi);
                let mid = hi - rare;
                let v0_base = f1_base + n_hi;
                let v1_base = v0_base + n0 * w0;
                let v2_base = v1_base + n1 * w1;
                let split0 = 1u64 << w0;
                Self {
                    mode: 2,
                    w0,
                    w1,
                    w2,
                    flag0_bit: start + at,
                    flag1_bit: f1_base + hi,
                    flag0_idx: u64::MAX,
                    flag0_word: 0,
                    v0_bit: v0_base + lo * w0,
                    v1_bit: v1_base + mid * w1,
                    v2_bit: v2_base + rare * w2,
                    direct: split0,
                    split1: split0 + (1u64 << w1),
                    masks,
                }
            }
        }
    }

    #[inline(always)]
    fn flag0_at(&mut self, bits: &[u8], bit: u64) -> u64 {
        let word_idx = bit >> 6;
        if self.flag0_idx != word_idx {
            self.flag0_idx = word_idx;
            self.flag0_word = read_word_padded(bits, (word_idx as usize) * 8);
        }
        (self.flag0_word >> (bit & 63)) & 1
    }

    #[inline(always)]
    fn next(&mut self, bits: &[u8]) -> u32 {
        match self.mode {
            0 => {
                let value = read_masked(bits, self.v0_bit, self.masks[0]);
                self.v0_bit += self.w0;
                if value < self.direct {
                    return value as u32;
                }
                let delta = read_masked(
                    bits,
                    self.v1_bit + (value - self.direct) * self.w1,
                    self.masks[1],
                );
                (self.direct + delta) as u32
            }
            1 => {
                let bit_pos = self.flag0_bit;
                self.flag0_bit = bit_pos + 1;
                let is_hi = self.flag0_at(bits, bit_pos);
                let bit = if is_hi == 0 { self.v0_bit } else { self.v1_bit };
                let mask = if is_hi == 0 {
                    self.masks[0]
                } else {
                    self.masks[1]
                };
                let base = if is_hi == 0 { 0 } else { self.direct };
                self.v0_bit += if is_hi == 0 { self.w0 } else { 0 };
                self.v1_bit += if is_hi == 0 { 0 } else { self.w1 };
                (base + read_masked(bits, bit, mask)) as u32
            }
            _ => {
                let bit_pos = self.flag0_bit;
                self.flag0_bit = bit_pos + 1;
                let is_hi = self.flag0_at(bits, bit_pos);
                if is_hi == 0 {
                    let v = read_masked(bits, self.v0_bit, self.masks[0]);
                    self.v0_bit += self.w0;
                    return v as u32;
                }
                let is_rare = read_bits(bits, self.flag1_bit, 1);
                self.flag1_bit += 1;
                let bit = if is_rare == 0 {
                    self.v1_bit
                } else {
                    self.v2_bit
                };
                let mask = if is_rare == 0 {
                    self.masks[1]
                } else {
                    self.masks[2]
                };
                let base = if is_rare == 0 {
                    self.direct
                } else {
                    self.split1
                };
                self.v1_bit += if is_rare == 0 { self.w1 } else { 0 };
                self.v2_bit += if is_rare == 0 { 0 } else { self.w2 };
                (base + read_masked(bits, bit, mask)) as u32
            }
        }
    }

    #[inline(always)]
    fn prev(&mut self, bits: &[u8]) -> u32 {
        match self.mode {
            0 => {
                self.v0_bit -= self.w0;
                let value = read_masked(bits, self.v0_bit, self.masks[0]);
                if value < self.direct {
                    return value as u32;
                }
                let delta = read_masked(
                    bits,
                    self.v1_bit + (value - self.direct) * self.w1,
                    self.masks[1],
                );
                (self.direct + delta) as u32
            }
            1 => {
                self.flag0_bit -= 1;
                let is_hi = self.flag0_at(bits, self.flag0_bit);
                self.v0_bit -= if is_hi == 0 { self.w0 } else { 0 };
                self.v1_bit -= if is_hi == 0 { 0 } else { self.w1 };
                let bit = if is_hi == 0 { self.v0_bit } else { self.v1_bit };
                let mask = if is_hi == 0 {
                    self.masks[0]
                } else {
                    self.masks[1]
                };
                let base = if is_hi == 0 { 0 } else { self.direct };
                (base + read_masked(bits, bit, mask)) as u32
            }
            _ => {
                self.flag0_bit -= 1;
                let is_hi = self.flag0_at(bits, self.flag0_bit);
                if is_hi == 0 {
                    self.v0_bit -= self.w0;
                    return read_masked(bits, self.v0_bit, self.masks[0]) as u32;
                }
                self.flag1_bit -= 1;
                let is_rare = read_bits(bits, self.flag1_bit, 1);
                self.v1_bit -= if is_rare == 0 { self.w1 } else { 0 };
                self.v2_bit -= if is_rare == 0 { 0 } else { self.w2 };
                let bit = if is_rare == 0 {
                    self.v1_bit
                } else {
                    self.v2_bit
                };
                let mask = if is_rare == 0 {
                    self.masks[1]
                } else {
                    self.masks[2]
                };
                let base = if is_rare == 0 {
                    self.direct
                } else {
                    self.split1
                };
                (base + read_masked(bits, bit, mask)) as u32
            }
        }
    }
}

/// Rank-checkpoint bytes before a byte-aligned flag bitset in a multi-class `SketchBucket`:
/// 0 for `<= 64` items, `u8` per 64-bit block for `<= 256` items, `u16` per block above 256.
#[inline(always)]
fn rank_table_bytes(count: u32) -> usize {
    let blocks = ((count.saturating_sub(1)) >> 6) as usize;
    if count <= 256 { blocks } else { blocks * 2 }
}

/// Total bytes of one checkpointed byte-aligned flag bitset in `SketchBucket`.
#[inline(always)]
fn flag_block_bytes(count: u32) -> usize {
    rank_table_bytes(count) + (count as usize).div_ceil(8)
}

/// Appends `[ck_bytes][flag_bytes]` for `count` flags yielded by `bits`.
fn write_flag_block(out: &mut Vec<u8>, count: usize, bits: impl Iterator<Item = bool>) {
    let ck_bytes = rank_table_bytes(count as u32);
    let ck_start = out.len();
    out.resize(ck_start + ck_bytes, 0);
    let flag_start = out.len();
    out.resize(flag_start + count.div_ceil(8), 0);
    let mut ones = 0u32;
    for (i, is_set) in bits.enumerate() {
        if i > 0 && (i & 63) == 0 {
            let b = (i >> 6) - 1;
            if count <= 256 {
                out[ck_start + b] = ones as u8;
            } else {
                let bytes = (ones as u16).to_le_bytes();
                out[ck_start + b * 2] = bytes[0];
                out[ck_start + b * 2 + 1] = bytes[1];
            }
        }
        if is_set {
            out[flag_start + (i >> 3)] |= 1 << (i & 7);
            ones += 1;
        }
    }
}

/// O(1) single-popcnt `(bit_at_index, ones_before_index)` over a checkpointed flag block.
#[inline(always)]
fn flag_rank(bytes: &[u8], off: usize, count: u32, index: u32) -> (u64, u64) {
    let ck = rank_table_bytes(count);
    let block = (index >> 6) as usize;
    let base = if block == 0 {
        0u64
    } else if count <= 256 {
        u64::from(bytes[off + block - 1])
    } else {
        u64::from(u16_at(bytes, off + (block - 1) * 2).unwrap_or(0))
    };
    let word = read_word_padded(bytes, off + ck + block * 8);
    let rem = index & 63;
    let is_set = (word >> rem) & 1;
    let before = base + u64::from((word & mask_bits(rem)).count_ones());
    (is_set, before)
}

/// Appends the sketch bucket of `seeds`, as (check value, color set id) with check values of
/// `check_bits` bits, ascending and distinct. An empty bucket has no bytes. Check values are
/// stored as Elias-Fano lists: the high part of each in unary, the low part at a fixed width.
pub(crate) fn encode_sketch_bucket(
    seeds: &[(u64, u32)],
    check_bits: u32,
    out: &mut Vec<u8>,
    scratch: &mut Vec<u32>,
) {
    if seeds.is_empty() {
        return;
    }
    let count = seeds.len() as u64;
    let spec = plan_sketch_values(seeds, scratch);
    let (high_bits, low_bits) = check_split(count, check_bits);
    let val_bits = spec.bit_len(count).expect("valid planned value spec");
    let (flag_prefix, tail_val_bits) = match spec.mode {
        0 => (0usize, val_bits),
        1 => (flag_block_bytes(seeds.len() as u32), val_bits - count),
        _ => {
            let n_hi = spec.counts[0] + spec.counts[1];
            (
                flag_block_bytes(seeds.len() as u32) + flag_block_bytes(n_hi),
                val_bits - count - u64::from(n_hi),
            )
        }
    };
    let bits = (1u64 << high_bits) + count * u64::from(1 + low_bits) + tail_val_bits;
    out.reserve_exact(
        SKETCH_HEADER_BYTES + spec.header_bytes() + flag_prefix + bits.div_ceil(8) as usize,
    );
    out.extend_from_slice(&(seeds.len() as u32).to_le_bytes());
    spec.encode(out);
    if spec.mode != 0 {
        let split0 = 1u64 << spec.widths[0];
        write_flag_block(
            out,
            seeds.len(),
            seeds.iter().map(|&(_, id)| u64::from(id) >= split0),
        );
        if spec.mode == 2 {
            let n_hi = (spec.counts[0] + spec.counts[1]) as usize;
            let split1 = split0 + (1u64 << spec.widths[1]);
            write_flag_block(
                out,
                n_hi,
                seeds
                    .iter()
                    .filter(|&&(_, id)| u64::from(id) >= split0)
                    .map(|&(_, id)| u64::from(id) >= split1),
            );
        }
    }
    let mut writer = BitWriter::new(out);
    let mut group = 0u64;
    for &(check, _) in seeds {
        let high = check >> low_bits;
        debug_assert!(high >= group);
        writer.push_zeros(high - group);
        group = high;
        writer.push(1, 1);
    }
    writer.push_zeros((1 << high_bits) - group);
    for &(check, _) in seeds {
        writer.push(check, low_bits);
    }
    match spec.mode {
        0 => {
            let width = u32::from(spec.widths[0]);
            let esc_bits = u32::from(spec.widths[1]);
            let escapes = u64::from(spec.counts[0]);
            let direct = (1u64 << width) - escapes;
            let mut escaped = 0u64;
            for &(_, id) in seeds {
                if u64::from(id) < direct {
                    writer.push(u64::from(id), width);
                } else {
                    writer.push(direct + escaped, width);
                    escaped += 1;
                }
            }
            if escapes > 0 {
                for &(_, id) in seeds {
                    let v = u64::from(id);
                    if v >= direct {
                        writer.push(v - direct, esc_bits);
                    }
                }
            }
        }
        1 => {
            let w0 = u32::from(spec.widths[0]);
            let w1 = u32::from(spec.widths[1]);
            let split0 = 1u64 << w0;
            for &(_, id) in seeds {
                let v = u64::from(id);
                if v < split0 {
                    writer.push(v, w0);
                }
            }
            for &(_, id) in seeds {
                let v = u64::from(id);
                if v >= split0 {
                    writer.push(v - split0, w1);
                }
            }
        }
        _ => {
            let w0 = u32::from(spec.widths[0]);
            let w1 = u32::from(spec.widths[1]);
            let w2 = u32::from(spec.widths[2]);
            let split0 = 1u64 << w0;
            let split1 = split0 + (1u64 << w1);
            for &(_, id) in seeds {
                let v = u64::from(id);
                if v < split0 {
                    writer.push(v, w0);
                }
            }
            for &(_, id) in seeds {
                let v = u64::from(id);
                if v >= split0 && v < split1 {
                    writer.push(v - split0, w1);
                }
            }
            for &(_, id) in seeds {
                let v = u64::from(id);
                if v >= split1 {
                    writer.push(v - split1, w2);
                }
            }
        }
    }
    writer.finish();
}

/// A decoded view of one sketch bucket.
#[derive(Clone, Copy, Debug)]
pub struct SketchBucket<'a> {
    /// Elias-Fano checks and value payloads (for mode 1/2, flags live in `flags`).
    bits: &'a [u8],
    /// Bucket slice from the flag prefix onward so 8-byte flag loads stay on the fast path.
    flags: &'a [u8],
    seeds: u32,
    spec: ValueSpec,
    /// Bits of the low part of a check value.
    low_bits: u32,
    /// Bits of the unary high parts: one per seed and one per possible high part.
    upper_bits: u64,
    /// Bit offset inside `bits` where the color-set payload begins.
    color_at: u64,
}

impl<'a> SketchBucket<'a> {
    /// Checks the header and size of a bucket; empty bytes are an empty bucket.
    #[inline(always)]
    pub(crate) fn decode(bytes: &'a [u8], check_bits: u32) -> Result<Self, IndexError> {
        if bytes.is_empty() {
            let (high_bits, low_bits) = check_split(0, check_bits);
            return Ok(Self {
                bits: bytes,
                flags: bytes,
                seeds: 0,
                spec: ValueSpec::default(),
                low_bits,
                upper_bits: 1 << high_bits,
                color_at: 1 << high_bits,
            });
        }
        let damaged = || IndexError::format("seeds sketch bucket");
        let seeds = u32_at(bytes, 0).ok_or_else(damaged)?;
        let word = u32_at(bytes, SKETCH_HEADER_BYTES).ok_or_else(damaged)?;
        if seeds == 0 {
            return Err(damaged());
        }
        let count = u64::from(seeds);
        let (spec, flags_start, flag_prefix, tail_val_bits) = match word >> 30 {
            0 => {
                let width = (word >> 24) & 0x3f;
                let esc_field = (word >> 19) & 0x1f;
                let escapes = word & 0x7_ffff;
                if width > 32 || u64::from(escapes) > count {
                    return Err(damaged());
                }
                let esc_bits = if escapes == 0 {
                    if esc_field != 0 {
                        return Err(damaged());
                    }
                    0
                } else {
                    if width > 31 || u64::from(escapes) > (1u64 << width) {
                        return Err(damaged());
                    }
                    esc_field + 1
                };
                let bits = count * u64::from(width) + u64::from(escapes) * u64::from(esc_bits);
                (
                    ValueSpec::escaped(width, escapes, esc_bits),
                    8usize,
                    0usize,
                    bits,
                )
            }
            1 => {
                let w0 = (word >> 25) & 0x1f;
                let w1 = (word >> 19) & 0x3f;
                let high = word & 0x7_ffff;
                if w1 > 32 || high == 0 || u64::from(high) >= count || seeds > 65_535 {
                    return Err(damaged());
                }
                let n0 = count - u64::from(high);
                let bits = n0 * u64::from(w0) + u64::from(high) * u64::from(w1);
                (
                    ValueSpec::pair(w0, w1, high),
                    8usize,
                    flag_block_bytes(seeds),
                    bits,
                )
            }
            2 => {
                let w0 = (word >> 25) & 0x1f;
                let w1 = (word >> 20) & 0x1f;
                let w2 = (word >> 14) & 0x3f;
                let mid = word & 0x3fff;
                let rare = u32::from(u16_at(bytes, SKETCH_HEADER_BYTES + 4).ok_or_else(damaged)?);
                let n_hi = u64::from(mid) + u64::from(rare);
                let split1 = (1u64 << w0) + (1u64 << w1);
                if w2 > 32
                    || mid == 0
                    || rare == 0
                    || n_hi >= count
                    || seeds > 65_535
                    || split1 > u64::from(u32::MAX)
                {
                    return Err(damaged());
                }
                let n0 = count - n_hi;
                let bits = n0 * u64::from(w0)
                    + u64::from(mid) * u64::from(w1)
                    + u64::from(rare) * u64::from(w2);
                let prefix = flag_block_bytes(seeds) + flag_block_bytes(n_hi as u32);
                (
                    ValueSpec::triple(w0, w1, w2, mid, rare),
                    10usize,
                    prefix,
                    bits,
                )
            }
            _ => return Err(damaged()),
        };
        let (high_bits, low_bits) = check_split(count, check_bits);
        let upper_bits = count + (1 << high_bits);
        let color_at = upper_bits + count * u64::from(low_bits);
        let bits_start = flags_start + flag_prefix;
        let expected = bits_start as u64 + (color_at + tail_val_bits).div_ceil(8);
        if expected != bytes.len() as u64 {
            return Err(damaged());
        }
        Ok(Self {
            bits: &bytes[bits_start..],
            flags: &bytes[flags_start..],
            seeds,
            spec,
            low_bits,
            upper_bits,
            color_at,
        })
    }

    /// Stored seeds in the bucket.
    pub fn len(&self) -> u32 {
        self.seeds
    }

    /// Whether the bucket holds no seed.
    pub fn is_empty(&self) -> bool {
        self.seeds == 0
    }

    /// The place of the seed with this check value among the seeds of the bucket, and its color
    /// set id.
    #[inline(always)]
    pub fn find(&self, check: u64) -> Option<(u32, u32)> {
        self.find_with(check, &mut ZeroCursor::default())
    }

    /// As `find`, reusing `cursor` across ascending check values in the same bucket.
    #[inline(always)]
    pub(crate) fn find_with(&self, check: u64, cursor: &mut ZeroCursor) -> Option<(u32, u32)> {
        if self.seeds == 0 {
            return None;
        }
        let bits = self.bits;
        let low_bits = self.low_bits;
        let group = check >> low_bits;
        if group >= self.upper_bits - u64::from(self.seeds) {
            return None;
        }
        let (start_place, group_len) = zero_run_from(bits, self.upper_bits, group, cursor)?;
        let wanted = check & ((1u64 << low_bits) - 1);
        let low_stride = u64::from(low_bits);
        let found = if group_len < BISECT_GROUP {
            let mut hit = None;
            for place in start_place..start_place + group_len {
                let low = read_bits(bits, self.upper_bits + place * low_stride, low_bits);
                if low >= wanted {
                    if low == wanted {
                        hit = Some(place as u32);
                    }
                    break;
                }
            }
            hit
        } else {
            let mut lo = 0u64;
            let mut hi = group_len;
            let mut hit = None;
            while lo < hi {
                let mid = lo + (hi - lo) / 2;
                let place = start_place + mid;
                let low = read_bits(bits, self.upper_bits + place * low_stride, low_bits);
                match low.cmp(&wanted) {
                    std::cmp::Ordering::Less => lo = mid + 1,
                    std::cmp::Ordering::Greater => hi = mid,
                    std::cmp::Ordering::Equal => {
                        hit = Some(place as u32);
                        break;
                    }
                }
            }
            hit
        };
        found.map(|place| (place, self.color_set(place)))
    }

    /// The check value of the seed at `place`.
    pub fn check(&self, place: u32) -> u64 {
        let place = u64::from(place);
        let position = select(self.bits, 0, self.upper_bits, place, true).unwrap_or(place);
        ((position - place) << self.low_bits) | self.low_part(place)
    }

    #[inline]
    fn low_part(&self, place: u64) -> u64 {
        let bit = self.upper_bits + place * u64::from(self.low_bits);
        read_bits(self.bits, bit, self.low_bits)
    }

    /// The color set id of the seed at `place`.
    #[inline(always)]
    pub fn color_set(&self, place: u32) -> u32 {
        let count = u64::from(self.seeds);
        let index = u64::from(place);
        match self.spec.mode {
            0 => self.spec.get(self.bits, self.color_at, count, index),
            1 => {
                let w0 = u64::from(self.spec.widths[0]);
                let w1 = u64::from(self.spec.widths[1]);
                let n0 = count - u64::from(self.spec.counts[0]);
                let (is_hi, hi) = flag_rank(self.flags, 0, self.seeds, place);
                let lo = index - hi;
                let v0_bit = self.color_at + lo * w0;
                let v1_bit = self.color_at + n0 * w0 + hi * w1;
                let bit = if is_hi == 0 { v0_bit } else { v1_bit };
                let width = if is_hi == 0 { w0 } else { w1 } as u32;
                let base = if is_hi == 0 { 0 } else { 1u64 << w0 };
                (base + read_bits(self.bits, bit, width)) as u32
            }
            _ => {
                let w0 = u64::from(self.spec.widths[0]);
                let w1 = u64::from(self.spec.widths[1]);
                let w2 = u64::from(self.spec.widths[2]);
                let n1 = u64::from(self.spec.counts[0]);
                let n2 = u64::from(self.spec.counts[1]);
                let n_hi = n1 + n2;
                let n0 = count - n_hi;
                let (is_hi, hi) = flag_rank(self.flags, 0, self.seeds, place);
                let v0_at = self.color_at;
                if is_hi == 0 {
                    let lo = index - hi;
                    return read_bits(self.bits, v0_at + lo * w0, w0 as u32) as u32;
                }
                let f1_off = flag_block_bytes(self.seeds);
                let (is_rare, rare) = flag_rank(self.flags, f1_off, n_hi as u32, hi as u32);
                let mid = hi - rare;
                let v1_at = v0_at + n0 * w0;
                let v2_at = v1_at + n1 * w1;
                let bit = if is_rare == 0 {
                    v1_at + mid * w1
                } else {
                    v2_at + rare * w2
                };
                let width = if is_rare == 0 { w1 } else { w2 } as u32;
                let base = if is_rare == 0 {
                    1u64 << w0
                } else {
                    (1u64 << w0) + (1u64 << w1)
                };
                (base + read_bits(self.bits, bit, width)) as u32
            }
        }
    }

    /// Walks every seed in the bucket in ascending order in `O(seeds)` time, calling
    /// `visit(place, check, color_set_id)`.
    pub fn for_each_seed(&self, mut visit: impl FnMut(u32, u64, u32)) {
        if self.seeds == 0 {
            return;
        }
        let count = u64::from(self.seeds);
        match self.spec.mode {
            0 => {
                let mut cursor = ValueCursor::new(self.spec, self.bits, self.color_at, count, 0);
                self.for_each_check(|place, check| {
                    visit(place, check, cursor.next(self.bits));
                });
            }
            1 => {
                let ck = rank_table_bytes(self.seeds);
                let flag_bytes = &self.flags[ck..];
                let w0 = u64::from(self.spec.widths[0]);
                let w1 = u64::from(self.spec.widths[1]);
                let m0 = mask_bits(w0 as u32);
                let m1 = mask_bits(w1 as u32);
                let split0 = 1u64 << w0;
                let n0 = count - u64::from(self.spec.counts[0]);
                let mut v0 = self.color_at;
                let mut v1 = self.color_at + n0 * w0;
                self.for_each_check(|place, check| {
                    let is_hi = u64::from((flag_bytes[(place >> 3) as usize] >> (place & 7)) & 1);
                    let bit = if is_hi == 0 { v0 } else { v1 };
                    let mask = if is_hi == 0 { m0 } else { m1 };
                    let base = if is_hi == 0 { 0 } else { split0 };
                    v0 += if is_hi == 0 { w0 } else { 0 };
                    v1 += if is_hi == 0 { 0 } else { w1 };
                    visit(
                        place,
                        check,
                        (base + read_masked(self.bits, bit, mask)) as u32,
                    );
                });
            }
            _ => {
                let ck0 = rank_table_bytes(self.seeds);
                let flag0 = &self.flags[ck0..];
                let n1 = u64::from(self.spec.counts[0]);
                let n_hi = n1 + u64::from(self.spec.counts[1]);
                let f1_off = flag_block_bytes(self.seeds);
                let flag1 = &self.flags[f1_off + rank_table_bytes(n_hi as u32)..];
                let w0 = u64::from(self.spec.widths[0]);
                let w1 = u64::from(self.spec.widths[1]);
                let w2 = u64::from(self.spec.widths[2]);
                let m0 = mask_bits(w0 as u32);
                let m1 = mask_bits(w1 as u32);
                let m2 = mask_bits(w2 as u32);
                let split0 = 1u64 << w0;
                let split1 = split0 + (1u64 << w1);
                let n0 = count - n_hi;
                let mut hi = 0usize;
                let mut v0 = self.color_at;
                let mut v1 = v0 + n0 * w0;
                let mut v2 = v1 + n1 * w1;
                self.for_each_check(|place, check| {
                    let is_hi = (flag0[(place >> 3) as usize] >> (place & 7)) & 1;
                    let color = if is_hi == 0 {
                        let v = read_masked(self.bits, v0, m0);
                        v0 += w0;
                        v as u32
                    } else {
                        let is_rare = (flag1[hi >> 3] >> (hi & 7)) & 1;
                        hi += 1;
                        let bit = if is_rare == 0 { v1 } else { v2 };
                        let mask = if is_rare == 0 { m1 } else { m2 };
                        let base = if is_rare == 0 { split0 } else { split1 };
                        v1 += if is_rare == 0 { w1 } else { 0 };
                        v2 += if is_rare == 0 { 0 } else { w2 };
                        (base + read_masked(self.bits, bit, mask)) as u32
                    };
                    visit(place, check, color);
                });
            }
        }
    }

    /// Walks every seed check value in the bucket in ascending order in `O(seeds)` time without
    /// decoding color-set ids.
    pub fn for_each_check(&self, mut visit: impl FnMut(u32, u64)) {
        if self.seeds == 0 {
            return;
        }
        let mut place = 0u32;
        let low_mask = mask_bits(self.low_bits);
        let mut low_bit = self.upper_bits;
        let mut offset = 0u64;
        while offset < self.upper_bits && place < self.seeds {
            let width = (self.upper_bits - offset).min(64) as u32;
            let mut word = read_word_padded(self.bits, (offset / 8) as usize) & mask_bits(width);
            while word != 0 && place < self.seeds {
                let position = offset + u64::from(word.trailing_zeros());
                let high = position - u64::from(place);
                let low = read_masked(self.bits, low_bit, low_mask);
                low_bit += u64::from(self.low_bits);
                visit(place, (high << self.low_bits) | low);
                place += 1;
                word &= word - 1;
            }
            offset += 64;
        }
        debug_assert_eq!(place, self.seeds);
    }
}

/// The high and low bits of the check values of a bucket of `seeds` seeds: about log2(seeds)
/// high bits, so the unary high parts cost at most three bits per seed.
fn check_split(seeds: u64, check_bits: u32) -> (u32, u32) {
    let high_bits = bits_needed(seeds).min(check_bits);
    (high_bits, check_bits - high_bits)
}

/// Chooses the smallest value-array encoding (mode 0 escaped, mode 1 2-class, or mode 2 3-class)
/// including its 4- or 6-byte header. May sort `values` in place.
fn plan_values(values: &mut [u32]) -> ValueSpec {
    plan_values_with(values, false)
}

/// Plans a sketch bucket's value spec directly from `seeds`, avoiding scratch copy and sort
/// whenever Mode 0 and Mode 2 cannot beat the O(32) Mode-1 split by a meaningful margin.
fn plan_sketch_values(seeds: &[(u64, u32)], scratch: &mut Vec<u32>) -> ValueSpec {
    let count = seeds.len();
    let mut maximum = 0u32;
    let mut by_bits = [0u32; 33];
    for &(_, id) in seeds {
        maximum = maximum.max(id);
        by_bits[bits_needed(u64::from(id)) as usize] += 1;
    }
    if maximum == 0 {
        return ValueSpec::escaped(0, 0, 0);
    }
    let max = u64::from(maximum);
    let full = bits_needed(max);
    let n = count as u64;
    let allow_classes = count <= 65_535;
    let extra0 = (flag_block_bytes(count as u32) * 8) as u64 - n;
    let mut best = ValueSpec::escaped(full, 0, 0);
    let mut best_bits = 32 + n * u64::from(full);
    if allow_classes {
        plan_pair(&by_bits, n, max, full, extra0, &mut best, &mut best_bits);
    }
    let try_m0 = escaped_can_win(&by_bits, n, max, full, best_bits);
    let try_m2 = allow_classes
        && count >= 8
        && full >= 3
        && triple_can_win(&by_bits, n, max, full, extra0, true, best_bits);
    if !try_m0 && !try_m2 {
        return best;
    }
    scratch.clear();
    scratch.extend(seeds.iter().map(|&(_, id)| id));
    finish_plan_values(
        scratch,
        &by_bits,
        maximum,
        full,
        extra0,
        true,
        (try_m0, try_m2),
        best,
        best_bits,
    )
}

fn plan_values_with(values: &mut [u32], is_sketch: bool) -> ValueSpec {
    let count = values.len();
    let mut maximum = 0u32;
    let mut by_bits = [0u32; 33];
    for &value in values.iter() {
        maximum = maximum.max(value);
        by_bits[bits_needed(u64::from(value)) as usize] += 1;
    }
    if maximum == 0 {
        return ValueSpec::escaped(0, 0, 0);
    }
    let max = u64::from(maximum);
    let full = bits_needed(max);
    let n = count as u64;
    // Sketch checkpoints use u16 offsets, so buckets > 65,535 seeds stay in mode 0.
    let allow_classes = !is_sketch || count <= 65_535;
    let extra0 = if is_sketch {
        (flag_block_bytes(count as u32) * 8) as u64 - n
    } else {
        0
    };
    let mut best = ValueSpec::escaped(full, 0, 0);
    let mut best_bits = 32 + n * u64::from(full);
    if allow_classes {
        plan_pair(&by_bits, n, max, full, extra0, &mut best, &mut best_bits);
    }
    let try_m0 = escaped_can_win(&by_bits, n, max, full, best_bits);
    let try_m2 = allow_classes
        && count >= 8
        && full >= 3
        && triple_can_win(&by_bits, n, max, full, extra0, is_sketch, best_bits);
    if !try_m0 && !try_m2 {
        return best;
    }
    finish_plan_values(
        values,
        &by_bits,
        maximum,
        full,
        extra0,
        is_sketch,
        (try_m0, try_m2),
        best,
        best_bits,
    )
}

#[allow(clippy::too_many_arguments)]
fn finish_plan_values(
    values: &mut [u32],
    by_bits: &[u32; 33],
    maximum: u32,
    full: u32,
    extra0: u64,
    is_sketch: bool,
    (try_m0, try_m2): (bool, bool),
    mut best: ValueSpec,
    mut best_bits: u64,
) -> ValueSpec {
    let count = values.len();
    let max = u64::from(maximum);
    let n = count as u64;
    if (maximum as usize) < HISTOGRAM_SIZE && count <= u32::MAX as usize {
        let used = maximum as usize + 1;
        let mut histogram = [MaybeUninit::uninit(); HISTOGRAM_SIZE];
        let suffix = histogram[..used].write_copy_of_slice(&[0u32; HISTOGRAM_SIZE][..used]);
        for &value in values.iter() {
            suffix[value as usize] += 1;
        }
        for value in (1..used).rev() {
            suffix[value - 1] += suffix[value];
        }
        if try_m0 {
            let m0 = best_width(count, maximum, |direct, _| suffix[direct as usize] as usize);
            let m0_bits = 32 + n * u64::from(m0.0) + m0.1 as u64 * u64::from(m0.2);
            if m0_bits < best_bits {
                best_bits = m0_bits;
                best = ValueSpec::escaped(m0.0, m0.1 as u32, m0.2);
            }
        }
        if try_m2 {
            plan_triple_hist(
                suffix,
                n,
                max,
                full,
                extra0,
                is_sketch,
                &mut best,
                &mut best_bits,
            );
        }
        return best;
    }
    values.sort_unstable();
    if try_m0 {
        let m0 = best_width(count, maximum, |direct, escapes| {
            let remaining = &values[..count - escapes];
            if remaining
                .last()
                .is_none_or(|&value| u64::from(value) < direct)
            {
                escapes
            } else {
                count - remaining.partition_point(|&value| u64::from(value) < direct)
            }
        });
        let m0_bits = 32 + n * u64::from(m0.0) + m0.1 as u64 * u64::from(m0.2);
        if m0_bits < best_bits {
            best_bits = m0_bits;
            best = ValueSpec::escaped(m0.0, m0.1 as u32, m0.2);
        }
    }
    if try_m2 {
        plan_triple_sorted(
            values,
            by_bits,
            n,
            max,
            full,
            extra0,
            is_sketch,
            &mut best,
            &mut best_bits,
        );
    }
    best
}

/// Fast O(32x32) lower bound checking whether Mode 2 can beat `best_bits` by >= 1.5% and >= 8 B.
fn triple_can_win(
    by_bits: &[u32; 33],
    n: u64,
    max: u64,
    full: u32,
    extra0: u64,
    is_sketch: bool,
    best_bits: u64,
) -> bool {
    let margin = (best_bits >> 6).max(64);
    let target = best_bits.saturating_sub(margin);
    let mut prefix = [0u64; 34];
    for b in 0..33 {
        prefix[b + 1] = prefix[b] + u64::from(by_bits[b]);
    }
    for w0 in 0..full.min(32) {
        let n0 = prefix[w0 as usize + 1];
        let n_hi = n - n0;
        if n0 == 0 || n_hi < 2 {
            continue;
        }
        let extra1 = if is_sketch {
            (flag_block_bytes(n_hi as u32) * 8) as u64 - n_hi
        } else {
            0
        };
        let base = 48 + extra0 + extra1 + n + n_hi + n0 * u64::from(w0);
        if base >= target {
            continue;
        }
        let split0 = 1u64 << w0;
        let max_w1 = bits_needed(max - split0).min(32);
        for w1 in 0..max_w1 {
            let split1 = split0 + (1u64 << w1);
            if split1 > max {
                break;
            }
            let w2 = bits_needed(max - split1);
            let w_min = w1.min(w2);
            let (n1_def, n2_def) = if w1 >= w0 {
                let n1 = prefix[w1 as usize + 1] - n0;
                let n2 = n - prefix[(w1 as usize + 2).min(33)];
                (n1, n2)
            } else {
                let n2 = n - prefix[(w0 as usize + 2).min(33)];
                (0, n2)
            };
            let n_amb = n_hi - n1_def - n2_def;
            let lb =
                base + n1_def * u64::from(w1) + n2_def * u64::from(w2) + n_amb * u64::from(w_min);
            if lb < target {
                return true;
            }
        }
    }
    false
}

/// Fast O(32) lower bound checking whether any Mode-0 escaped width can beat `best_bits`.
fn escaped_can_win(by_bits: &[u32; 33], n: u64, max: u64, full: u32, best_bits: u64) -> bool {
    let mut n0 = 0u64;
    for width in 0..full {
        let base = 32 + n * u64::from(width);
        if base >= best_bits {
            break;
        }
        n0 += u64::from(by_bits[width as usize]);
        let min_esc = n - n0;
        let slots = 1u64 << width;
        if min_esc <= slots && min_esc <= MAX_ESCAPES as u64 {
            let eb = u64::from(bits_needed(max - slots + 1).max(1));
            if base + min_esc * eb < best_bits {
                return true;
            }
        }
    }
    false
}

/// Evaluates all 2-class power-of-two splits in O(32) using the `bits_needed` histogram.
fn plan_pair(
    by_bits: &[u32; 33],
    n: u64,
    max: u64,
    full: u32,
    extra: u64,
    best: &mut ValueSpec,
    best_bits: &mut u64,
) {
    let mut n0 = 0u64;
    for w0 in 0..full.min(32) {
        n0 += u64::from(by_bits[w0 as usize]);
        let n1 = n - n0;
        if n0 == 0 || n1 == 0 || n1 > MAX_HIGH as u64 {
            continue;
        }
        let split0 = 1u64 << w0;
        let w1 = bits_needed(max - split0);
        let bits = 32 + extra + n + n0 * u64::from(w0) + n1 * u64::from(w1);
        if bits < *best_bits {
            *best_bits = bits;
            *best = ValueSpec::pair(w0, w1, n1 as u32);
        }
    }
}

/// Evaluates all 3-class splits using the dense suffix histogram (`max < HISTOGRAM_SIZE`).
#[allow(clippy::too_many_arguments)]
fn plan_triple_hist(
    suffix: &[u32],
    n: u64,
    max: u64,
    full: u32,
    extra0: u64,
    is_sketch: bool,
    best: &mut ValueSpec,
    best_bits: &mut u64,
) {
    for w0 in 0..full.min(32) {
        let split0 = 1u64 << w0;
        let n_hi = u64::from(suffix[split0 as usize]);
        let n0 = n - n_hi;
        if n0 == 0 || n_hi < 2 {
            continue;
        }
        let extra1 = if is_sketch {
            (flag_block_bytes(n_hi as u32) * 8) as u64 - n_hi
        } else {
            0
        };
        let base = 48 + extra0 + extra1 + n + n_hi + n0 * u64::from(w0);
        if base >= *best_bits {
            continue;
        }
        let max_w1 = bits_needed(max - split0).min(32);
        for w1 in 0..max_w1 {
            let split1 = split0 + (1u64 << w1);
            if split1 > max {
                break;
            }
            let n2 = u64::from(suffix[split1 as usize]);
            let n1 = n_hi - n2;
            if n1 == 0 || n2 == 0 || n1 > MAX_MID as u64 || n2 > MAX_RARE as u64 {
                continue;
            }
            let w2 = bits_needed(max - split1);
            let bits = base + n1 * u64::from(w1) + n2 * u64::from(w2);
            if bits < *best_bits {
                *best_bits = bits;
                *best = ValueSpec::triple(w0, w1, w2, n1 as u32, n2 as u32);
            }
        }
    }
}

/// Evaluates all 3-class splits on a sorted slice using fast monotonic boundary scans.
#[allow(clippy::too_many_arguments)]
fn plan_triple_sorted(
    sorted: &[u32],
    by_bits: &[u32; 33],
    n: u64,
    max: u64,
    full: u32,
    extra0: u64,
    is_sketch: bool,
    best: &mut ValueSpec,
    best_bits: &mut u64,
) {
    let mut tail_start = 0usize;
    for w0 in 0..full.min(32) {
        tail_start += by_bits[w0 as usize] as usize;
        let split0 = 1u64 << w0;
        let n0 = tail_start as u64;
        let n_hi = n - n0;
        if n0 == 0 || n_hi < 2 {
            continue;
        }
        let extra1 = if is_sketch {
            (flag_block_bytes(n_hi as u32) * 8) as u64 - n_hi
        } else {
            0
        };
        let base = 48 + extra0 + extra1 + n + n_hi + n0 * u64::from(w0);
        if base >= *best_bits {
            continue;
        }
        let tail = &sorted[tail_start..];
        let max_w1 = bits_needed(max - split0).min(32);
        let mut mid_end = 0usize;
        let mut w1 = bits_needed(u64::from(tail[0]) - split0);
        while w1 < max_w1 {
            let split1 = split0 + (1u64 << w1);
            if split1 > u64::from(u32::MAX) || split1 > max {
                break;
            }
            if mid_end < tail.len() && u64::from(tail[mid_end]) < split1 {
                mid_end += gallop_below(&tail[mid_end..], split1);
            }
            let n1 = mid_end as u64;
            let n2 = n_hi - n1;
            if n2 == 0 {
                break;
            }
            if n1 > 0 && n1 <= MAX_MID as u64 && n2 <= MAX_RARE as u64 {
                let w2 = bits_needed(max - split1);
                let bits = base + n1 * u64::from(w1) + n2 * u64::from(w2);
                if bits < *best_bits {
                    *best_bits = bits;
                    *best = ValueSpec::triple(w0, w1, w2, n1 as u32, n2 as u32);
                }
            }
            // Jump directly to the next `w1` that covers `tail[mid_end]` (strictly increasing).
            let next_w1 = bits_needed(u64::from(tail[mid_end]) - split0);
            w1 = if next_w1 > w1 + 1 {
                next_w1.min(max_w1 - 1)
            } else {
                w1 + 1
            };
        }
    }
}

/// First index in sorted `slice` with value `>= limit`, using exponential gallop from index 0.
#[inline]
fn gallop_below(slice: &[u32], limit: u64) -> usize {
    let mut step = 1usize;
    let mut lo = 0usize;
    while step < slice.len() && u64::from(slice[step]) < limit {
        lo = step;
        step <<= 1;
    }
    let hi = step.min(slice.len());
    lo + slice[lo..hi].partition_point(|&v| u64::from(v) < limit)
}

/// The id width, escape count, and escaped-delta bit width (0 when no escapes, else 1..=32) with
/// the fewest bits for these values.
#[cfg(test)]
fn choose_width_in(values: &mut [u32]) -> (u32, usize, u32) {
    let Some(&maximum) = values.iter().max() else {
        return (0, 0, 0);
    };
    if maximum as usize >= HISTOGRAM_SIZE || values.len() > u32::MAX as usize {
        return sorted_width(values, maximum);
    }
    let used = maximum as usize + 1;
    let mut histogram = [MaybeUninit::uninit(); HISTOGRAM_SIZE];
    let suffix = histogram[..used].write_copy_of_slice(&[0u32; HISTOGRAM_SIZE][..used]);
    for &value in values.iter() {
        suffix[value as usize] += 1;
    }
    for value in (1..used).rev() {
        suffix[value - 1] += suffix[value];
    }
    best_width(values.len(), maximum, |direct, _| {
        suffix[direct as usize] as usize
    })
}

#[cfg(test)]
fn sorted_width(values: &mut [u32], maximum: u32) -> (u32, usize, u32) {
    values.sort_unstable();
    let count = values.len();
    best_width(count, maximum, |direct, escapes| {
        let remaining = &values[..count - escapes];
        if remaining
            .last()
            .is_none_or(|&value| u64::from(value) < direct)
        {
            escapes
        } else {
            count - remaining.partition_point(|&value| u64::from(value) < direct)
        }
    })
}

fn best_width(
    count: usize,
    max_u32: u32,
    at_least: impl Fn(u64, usize) -> usize,
) -> (u32, usize, u32) {
    let max = u64::from(max_u32);
    let full = bits_needed(max);
    let mut best = (full, 0usize, 0u32);
    let mut best_cost = count as u64 * u64::from(full);
    for width in 0..full {
        let base_cost = count as u64 * u64::from(width);
        if base_cost >= best_cost {
            break;
        }
        let slots = 1u64 << width;
        let min_esc = u64::from(bits_needed(max - slots + 1).max(1));
        let max_escapes = ((best_cost - 1 - base_cost) / min_esc)
            .min(slots)
            .min(count.min(MAX_ESCAPES) as u64) as usize;
        // Find the least fixed point. Each escape takes one more direct code.
        let mut escapes = 0;
        while escapes <= max_escapes {
            let needed = at_least(slots - escapes as u64, escapes);
            if needed == escapes {
                if escapes == 0 {
                    (best, best_cost) = ((width, 0, 0), base_cost);
                } else {
                    let direct = slots - escapes as u64;
                    let esc_bits = bits_needed(max - direct);
                    let cost = base_cost + u64::from(esc_bits) * escapes as u64;
                    if cost < best_cost {
                        (best, best_cost) = ((width, escapes, esc_bits), cost);
                    }
                }
                break;
            }
            escapes = needed;
        }
    }
    best
}

/// Header bytes before the value spec of a shared locator bucket.
const SHARED_HEADER_BYTES: usize = 12;
/// Set alone in the first header word of a layered locator bucket, which stores the single bin
/// of each simple seed (one pair with one bin) apart from a plain bucket of its other seeds.
const LAYER_FLAG: u32 = 1 << 30;
/// Header bytes before the value specs of a layered bucket.
const LAYER_HEADER_BYTES: usize = 4;
/// Set with `LAYER_FLAG` in a layered bucket whose other seeds may name a posting of the table
/// of the seeds file instead of storing their lists.
const REFS_FLAG: u32 = 1 << 29;
/// The posting id of a seed that keeps its lists in its bucket.
pub(crate) const NO_POSTING: u32 = u32::MAX;
/// Set in the first header word of a locator bucket that shares bin lists between pairs.
const SHARED_FLAG: u32 = 1 << 31;
/// Set with `SHARED_FLAG` when a shared pair takes its seed's modal list.
const MODAL_FLAG: u32 = 1 << 30;
/// Set with `SHARED_FLAG` and `MODAL_FLAG` in a packed bucket.
const PACKED_FLAG: u32 = 1 << 29;
/// Pairs of a bucket that shares or packs lists, below the flags of its first header word.
const SHARED_PAIRS: u64 = 1 << 29;
/// Header bytes of a packed bucket: its first word, values, seeds and stream bytes.
const PACKED_HEADER_BYTES: usize = 16;
/// The zstd level of packed buckets.
const PACKED_LEVEL: i32 = 1;
/// A packed bucket replaces the smallest bit-packed one only at this percentage of its size
/// or less, since reading it decompresses the whole bucket.
const PACKED_PERCENT: usize = 88;
/// The modes of the first header word of a zstd frame around a raw, runs or modal bucket, whose
/// bytes the low bits hold. Its next word repeats the second word of that bucket.
const WRAPPED: u32 = SHARED_FLAG | PACKED_FLAG;
/// Header bytes of a wrapped bucket.
const WRAP_HEADER_BYTES: usize = 8;
/// Smaller buckets stay plain, so a lookup reads them in place.
const WRAP_BYTES: usize = 256;
/// The most bytes of packed buffers a thread keeps for its next bucket.
const SPARE_BYTES: usize = 4 << 20;

thread_local! {
    static COMPRESSOR: RefCell<Option<zstd::bulk::Compressor<'static>>> = const {
        RefCell::new(None)
    };
    static DECOMPRESSOR: RefCell<Option<zstd::bulk::Decompressor<'static>>> = const {
        RefCell::new(None)
    };
    /// The buffers of a packed bucket dropped on this thread, kept for the next one.
    static SPARE: RefCell<PackedLists> = RefCell::new(PackedLists::default());
    /// Reusable per-thread workspace for encoding locator buckets without per-bucket heap churn.
    static WORK: RefCell<EncodeWork> = RefCell::new(EncodeWork::default());
    /// Reusable per-thread scratch for decoding inline plain seeds inside named locator buckets.
    static NAMED_SCRATCH: RefCell<(Vec<u32>, Vec<usize>, Vec<u32>)> =
        const { RefCell::new((Vec::new(), Vec::new(), Vec::new())) };
}

/// Reusable scratch buffers for `encode_locator_bucket`.
#[derive(Default)]
struct EncodeWork {
    simple: Vec<u32>,
    ids: Vec<u32>,
    named: Vec<bool>,
    other_pairs: Vec<u32>,
    other_lengths: Vec<u32>,
    other_values: Vec<u32>,
    inline_pairs: Vec<u32>,
    inline_lengths: Vec<u32>,
    inline_values: Vec<u32>,
    runs: SharedLists,
    modal: SharedLists,
    lists: Vec<Range<usize>>,
    stream: Vec<u8>,
    deltas: Vec<u32>,
    frame: Vec<u8>,
}

impl EncodeWork {
    fn trim(&mut self) {
        let bytes = (self.simple.capacity()
            + self.ids.capacity()
            + self.other_pairs.capacity()
            + self.other_lengths.capacity()
            + self.other_values.capacity()
            + self.inline_pairs.capacity()
            + self.inline_lengths.capacity()
            + self.inline_values.capacity()
            + self.deltas.capacity())
            * 4
            + self.named.capacity()
            + self.stream.capacity()
            + self.frame.capacity()
            + self.runs.held_bytes()
            + self.modal.held_bytes();
        if bytes > SPARE_BYTES {
            *self = Self::default();
        }
    }
}

/// Uncompressed bit-packed plan for a plain locator bucket (raw, runs, or modal).
#[derive(Clone, Copy, Debug)]
struct PlainPlan {
    mode: Lists,
    spec: ValueSpec,
    bytes: usize,
    saved: usize,
}

/// Chosen outer locator bucket layout before optional single-pass zstd compression.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum BucketLayout {
    Plain,
    Layered,
    Named,
}

/// How a locator bucket stores the bin lists of its pairs of seed and entry.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Lists {
    /// Every pair stores its own list.
    Raw,
    /// A shared pair repeats the list of the pair before it, of the same seed.
    Runs,
    /// A shared pair takes its seed's modal list, which the seed stores before its other lists.
    Modal,
    /// The pair count of each seed, the length of each list and its bins as differences to the
    /// list of the pair before (`push_deltas`), all as varints compressed with zstd. Entries in
    /// similarity order keep similar bins, so the differences are mostly small.
    Packed,
}

/// The zigzag code of a difference, so small differences of either sign are small values.
#[inline]
fn zigzag(difference: u32) -> u32 {
    let signed = difference as i32;
    ((signed << 1) ^ (signed >> 31)) as u32
}

/// The difference of a zigzag code.
#[inline]
fn unzigzag(code: u32) -> u32 {
    (code >> 1) ^ (code & 1).wrapping_neg()
}

/// Appends the values of `list` in a packed bucket: the differences to `base`, the list of the
/// pair before, when both are as long; else the first bin, as a difference to the first bin of
/// `base` when there is one, then the gaps between the bins.
fn push_deltas(list: &[u32], base: Option<&[u32]>, values: &mut Vec<u32>) {
    match base {
        Some(base) if base.len() == list.len() => {
            let differences = list
                .iter()
                .zip(base)
                .map(|(&bin, &before)| bin.wrapping_sub(before));
            values.extend(differences.map(zigzag));
        }
        _ => {
            values.push(match base {
                Some(base) => zigzag(list[0].wrapping_sub(base[0])),
                None => list[0],
            });
            let gaps = list.windows(2).map(|bins| bins[1].wrapping_sub(bins[0]));
            values.extend(gaps.map(|gap| gap.wrapping_sub(1)));
        }
    }
}

/// The posting table of a seeds file, as the layered buckets that name its postings read it.
pub(crate) trait PostingSource: std::fmt::Debug + Sync {
    /// Lends the decoded posting `id` when the table keeps it, else hands `visit` a copy decoded
    /// once and gives `None`; fails when there is no such posting.
    fn posting(
        &self,
        id: u32,
        visit: &mut dyn FnMut(Posting<'_>),
    ) -> Result<Option<Posting<'_>>, IndexError>;
}

/// A decoded posting: the first value of each of its lists and the end, as indices of `values`.
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Posting<'a> {
    pub(crate) bounds: &'a [u32],
    pub(crate) values: &'a [u32],
}

/// Appends the table bytes of the lists of one seed, of these lengths: its pair count, the
/// length of each list, then its values as `push_deltas` codes them, all as varints.
pub(crate) fn encode_posting(
    lengths: &[u32],
    values: &[u32],
    scratch: &mut Vec<u32>,
    out: &mut Vec<u8>,
) {
    let mut buffer = [0u8; 5];
    let mut push = |out: &mut Vec<u8>, value: u32| {
        let used = value.encode_var(&mut buffer);
        out.extend_from_slice(&buffer[..used]);
    };
    push(out, lengths.len() as u32);
    for &length in lengths {
        push(out, length);
    }
    scratch.clear();
    let (mut at, mut before) = (0usize, None);
    for &length in lengths {
        let list = &values[at..at + length as usize];
        push_deltas(list, before, scratch);
        (before, at) = (Some(list), at + length as usize);
    }
    for &value in scratch.iter() {
        push(out, value);
    }
}

/// Decodes the posting `bytes` into the first value of each list and the end (`pairs`), and the
/// values; `None` unless they hold at least one list, each at least one value long, exactly.
#[cfg(test)]
pub(crate) fn decode_posting(
    bytes: &[u8],
    pairs: &mut Vec<u32>,
    values: &mut Vec<u32>,
) -> Option<()> {
    pairs.clear();
    values.clear();
    let mut lengths = Varints {
        stream: bytes,
        at: 0,
    };
    let count = lengths.next().filter(|&count| count > 0)? as usize;
    let values_at = skip_varints(bytes, lengths.at, count)?;
    let mut codes = Varints {
        stream: bytes,
        at: values_at,
    };
    pairs.push(0);
    for pair in 0..count {
        let length = lengths.next().filter(|&length| length > 0)? as usize;
        let base = pair
            .checked_sub(1)
            .map(|before| pairs[before] as usize..pairs[pair] as usize);
        push_list(values, length, base, &mut codes)?;
        pairs.push(u32::try_from(values.len()).ok()?);
    }
    (lengths.at == values_at && codes.at == bytes.len()).then_some(())
}

/// Appends the posting `bytes` to `out` as its list count `n`, the `n + 1` bounds of its lists
/// from 0, then its values, in one exact reservation; `None` as `decode_posting` refuses it.
pub(crate) fn decode_joined(bytes: &[u8], out: &mut Vec<u32>) -> Option<()> {
    let mut lengths = Varints {
        stream: bytes,
        at: 0,
    };
    let count = lengths.next().filter(|&count| count > 0)? as usize;
    let (total, values_at) = sum_lengths(bytes, lengths.at, count)?;
    let start = out.len();
    out.reserve_exact(2 + count + usize::try_from(total).ok()?);
    out.push(count as u32);
    out.push(0);
    for _ in 0..count {
        let end = out[out.len() - 1].checked_add(lengths.next()?)?;
        out.push(end);
    }
    let first = start + 2 + count;
    let mut codes = Varints {
        stream: bytes,
        at: values_at,
    };
    for pair in 0..count {
        let bound = |at: usize| out[start + 1 + at] as usize + first;
        let length = bound(pair + 1) - bound(pair);
        let base = pair.checked_sub(1).map(|before| bound(before)..bound(pair));
        push_list(out, length, base, &mut codes)?;
    }
    (codes.at == bytes.len()).then_some(())
}

/// Where the posting that starts at `at` of `bytes` ends, or `None` when it does not.
pub(crate) fn posting_end(bytes: &[u8], at: usize) -> Option<usize> {
    let mut codes = Varints { stream: bytes, at };
    let count = codes.next().filter(|&count| count > 0)? as usize;
    let (values, values_at) = sum_lengths(bytes, codes.at, count)?;
    skip_varints(bytes, values_at, usize::try_from(values).ok()?)
}

/// Returns `(pairs, values, delta_bytes)` for a valid encoded posting, or `None` if malformed.
pub(crate) fn posting_stats(bytes: &[u8]) -> Option<(u32, u64, usize)> {
    let mut codes = Varints {
        stream: bytes,
        at: 0,
    };
    let count = codes.next().filter(|&count| count > 0)?;
    let (values, values_at) = sum_lengths(bytes, codes.at, count as usize)?;
    let delta_bytes = bytes.len().checked_sub(values_at)?;
    Some((count, values, delta_bytes))
}

/// Appends the locator bucket of one sketch bucket's seeds in order: evaluates the uncompressed
/// bit-packed size of plain, layered and named without zstd, picks the smallest layout, and runs
/// zstd at most once on the winner. Returns `true` when the bucket references Section 9 postings.
pub(crate) fn encode_locator_bucket(
    seed_pairs: &[u32],
    pair_locations: &[u32],
    locations: &[u32],
    postings: &[u32],
    out: &mut Vec<u8>,
    scratch: &mut Vec<u32>,
) -> bool {
    if seed_pairs.is_empty() {
        return false;
    }
    WORK.with_borrow_mut(|work| {
        let named = encode_locator_with(
            (seed_pairs, pair_locations, locations),
            postings,
            out,
            scratch,
            work,
        );
        work.trim();
        named
    })
}

fn encode_locator_with(
    (seed_pairs, pair_locations, locations): (&[u32], &[u32], &[u32]),
    postings: &[u32],
    out: &mut Vec<u8>,
    scratch: &mut Vec<u32>,
    work: &mut EncodeWork,
) -> bool {
    let seeds = seed_pairs.len();
    let small = (seeds as u64) < SHARED_PAIRS;
    work.simple.clear();
    work.ids.clear();
    work.named.clear();
    work.other_pairs.clear();
    work.other_lengths.clear();
    work.other_values.clear();
    work.inline_pairs.clear();
    work.inline_lengths.clear();
    work.inline_values.clear();

    let has_postings = !postings.is_empty();
    let (mut pair, mut at) = (0usize, 0usize);
    for (index, &count) in seed_pairs.iter().enumerate() {
        let len_end = pair + count as usize;
        let lengths = &pair_locations[pair..len_end];
        let single = count == 1 && lengths[0] == 1;
        let vals = if single {
            1
        } else {
            lengths.iter().sum::<u32>() as usize
        };
        if single {
            work.simple.push(locations[at]);
        } else {
            work.other_pairs.push(count);
            work.other_lengths.extend_from_slice(lengths);
            work.other_values
                .extend_from_slice(&locations[at..at + vals]);
            if has_postings {
                let id = postings[index];
                if id != NO_POSTING {
                    work.ids.push(id);
                    work.named.push(true);
                } else {
                    work.named.push(false);
                    work.inline_pairs.push(count);
                    work.inline_lengths.extend_from_slice(lengths);
                    work.inline_values
                        .extend_from_slice(&locations[at..at + vals]);
                }
            }
        }
        (pair, at) = (len_end, at + vals);
    }

    let simple_count = work.simple.len();
    let named_count = work.ids.len();
    let can_layer = simple_count > 0 && small;
    let can_name = named_count > 0 && small;

    if !can_layer && !can_name {
        let plan = plan_plain(
            seed_pairs,
            pair_locations,
            locations,
            scratch,
            &mut work.runs,
            &mut work.modal,
            &mut work.lists,
        );
        emit_plain(seed_pairs, pair_locations, locations, plan, out, work, true);
        return false;
    }

    // Plan the simple-seed value array once for both Layered and Named.
    scratch.clear();
    scratch.extend_from_slice(&work.simple);
    let simple_spec = plan_values(scratch);
    let simple_bits = simple_spec
        .bit_len(simple_count as u64)
        .expect("valid simple spec");
    let layer_head = LAYER_HEADER_BYTES + simple_spec.header_bytes();
    let layer_prefix = layer_head + (seeds as u64 + simple_bits).div_ceil(8) as usize;

    let mut choice = BucketLayout::Plain;
    let mut best_bytes = usize::MAX;
    let mut plain_plan = None;
    let mut other_plan = None;
    let mut inline_plan = None;
    let mut id_spec = ValueSpec::default();

    // Evaluate Plain and Layered only when Named cannot already dominate uncompressed.
    let need_plain = (!can_layer && !can_name)
        || (simple_count * 2 <= work.other_pairs.len() + 64 && named_count < 4);
    if need_plain {
        let plan = plan_plain(
            seed_pairs,
            pair_locations,
            locations,
            scratch,
            &mut work.runs,
            &mut work.modal,
            &mut work.lists,
        );
        best_bytes = plan.bytes;
        plain_plan = Some(plan);
    }

    if can_layer && !(can_name && named_count >= 4) {
        let inner = if work.other_pairs.is_empty() {
            0
        } else {
            let plan = plan_plain(
                &work.other_pairs,
                &work.other_lengths,
                &work.other_values,
                scratch,
                &mut work.runs,
                &mut work.modal,
                &mut work.lists,
            );
            let bytes = plan.bytes;
            other_plan = Some(plan);
            bytes
        };
        let total = layer_prefix + inner;
        if total < best_bytes {
            best_bytes = total;
            choice = BucketLayout::Layered;
        }
    }

    if can_name {
        scratch.clear();
        scratch.extend_from_slice(&work.ids);
        id_spec = plan_values(scratch);
        let id_bits = id_spec.bit_len(named_count as u64).expect("valid id spec");
        let named_bits = seeds as u64 + simple_bits + work.named.len() as u64 + id_bits;
        let named_prefix = LAYER_HEADER_BYTES
            + simple_spec.header_bytes()
            + id_spec.header_bytes()
            + named_bits.div_ceil(8) as usize;
        let inner = if work.inline_pairs.is_empty() {
            0
        } else {
            let plan = plan_plain(
                &work.inline_pairs,
                &work.inline_lengths,
                &work.inline_values,
                scratch,
                &mut work.runs,
                &mut work.modal,
                &mut work.lists,
            );
            let bytes = plan.bytes;
            inline_plan = Some(plan);
            bytes
        };
        let total = named_prefix + inner;
        if total < best_bytes {
            best_bytes = total;
            choice = BucketLayout::Named;
        }
    }

    // Re-plan the winning shared lists if a later candidate overwrote work.runs/work.modal.
    match choice {
        BucketLayout::Plain => {
            let plan = plain_plan.expect("plain planned");
            if plan.mode != Lists::Raw {
                let target = match plan.mode {
                    Lists::Runs => &mut work.runs,
                    _ => &mut work.modal,
                };
                target.plan_into(
                    plan.mode,
                    seed_pairs,
                    pair_locations,
                    locations,
                    &mut work.lists,
                );
            }
            emit_plain(seed_pairs, pair_locations, locations, plan, out, work, true);
            false
        }
        BucketLayout::Layered => {
            let start = out.len();
            out.extend_from_slice(&(LAYER_FLAG | seeds as u32).to_le_bytes());
            simple_spec.encode(out);
            let mut writer = BitWriter::new(out);
            for single in simple_seeds(seed_pairs, pair_locations) {
                writer.push(u64::from(single), 1);
            }
            simple_spec.write_into(&mut writer, &work.simple);
            writer.finish();
            if work.other_pairs.is_empty() {
                wrap_bucket_with(out, start, &mut work.frame);
                return false;
            }
            let plan = other_plan.expect("other planned");
            if plan.mode != Lists::Raw && can_name {
                let target = match plan.mode {
                    Lists::Runs => &mut work.runs,
                    _ => &mut work.modal,
                };
                target.plan_into(
                    plan.mode,
                    &work.other_pairs,
                    &work.other_lengths,
                    &work.other_values,
                    &mut work.lists,
                );
            }
            finish_layered_inner(
                (&work.other_pairs, &work.other_lengths, &work.other_values),
                plan,
                best_bytes,
                start,
                out,
                &work.runs,
                &work.modal,
                (&mut work.stream, &mut work.deltas, &mut work.frame),
            );
            false
        }
        BucketLayout::Named => {
            let start = out.len();
            out.extend_from_slice(&(LAYER_FLAG | REFS_FLAG | seeds as u32).to_le_bytes());
            simple_spec.encode(out);
            id_spec.encode(out);
            let mut writer = BitWriter::new(out);
            for single in simple_seeds(seed_pairs, pair_locations) {
                writer.push(u64::from(single), 1);
            }
            simple_spec.write_into(&mut writer, &work.simple);
            for &flag in &work.named {
                writer.push(u64::from(flag), 1);
            }
            id_spec.write_into(&mut writer, &work.ids);
            writer.finish();
            if work.inline_pairs.is_empty() {
                wrap_bucket_with(out, start, &mut work.frame);
                return true;
            }
            let plan = inline_plan.expect("inline planned");
            finish_layered_inner(
                (
                    &work.inline_pairs,
                    &work.inline_lengths,
                    &work.inline_values,
                ),
                plan,
                best_bytes,
                start,
                out,
                &work.runs,
                &work.modal,
                (&mut work.stream, &mut work.deltas, &mut work.frame),
            );
            true
        }
    }
}

/// Emits the inner plain/packed section of a layered or named bucket with at most one zstd pass.
#[allow(clippy::too_many_arguments)]
fn finish_layered_inner(
    (pairs, lengths, values): (&[u32], &[u32], &[u32]),
    plan: PlainPlan,
    best_bytes: usize,
    start: usize,
    out: &mut Vec<u8>,
    runs: &SharedLists,
    modal: &SharedLists,
    (stream, deltas, frame): (&mut Vec<u8>, &mut Vec<u32>, &mut Vec<u8>),
) {
    let try_pack = plan.bytes * 2 >= best_bytes && should_try_pack(pairs, lengths, values, plan);
    if try_pack {
        if pack_lists_with(
            pairs, lengths, values, plan.bytes, out, stream, deltas, frame,
        ) {
            return;
        }
        write_plain_bits(pairs, lengths, values, plan, out, runs, modal);
        return;
    }
    write_plain_bits(pairs, lengths, values, plan, out, runs, modal);
    wrap_bucket_with(out, start, frame);
}

/// Evaluates raw, runs and modal uncompressed sizes without allocating or calling zstd.
fn plan_plain(
    seed_pairs: &[u32],
    pair_locations: &[u32],
    locations: &[u32],
    scratch: &mut Vec<u32>,
    runs: &mut SharedLists,
    modal: &mut SharedLists,
    lists: &mut Vec<Range<usize>>,
) -> PlainPlan {
    scratch.clear();
    scratch.extend_from_slice(locations);
    let raw = plan_values(scratch);
    let pairs = pair_locations.len() as u64;
    // The flags of shared and layered buckets must stay clear in a raw one.
    assert!(
        pairs < u64::from(LAYER_FLAG),
        "a locator bucket holds below 2^30 pairs"
    );
    let mut best = PlainPlan {
        mode: Lists::Raw,
        spec: raw,
        bytes: list_bytes(LOCATOR_HEADER_BYTES, pairs, locations.len(), raw),
        saved: 0,
    };
    // Shared modes require at least one seed with two or more pairs.
    if pairs >= SHARED_PAIRS || pair_locations.len() <= seed_pairs.len() {
        return best;
    }
    let min_saved = (pairs as usize + 32) / 32;
    let runs_gain = runs_saved(seed_pairs, pair_locations, locations);
    if runs_gain > min_saved {
        runs.plan_into(Lists::Runs, seed_pairs, pair_locations, locations, lists);
        let saved = locations.len().saturating_sub(runs.values.len());
        scratch.clear();
        scratch.extend_from_slice(&runs.values);
        let spec = plan_values(scratch);
        let bytes = list_bytes(SHARED_HEADER_BYTES, 2 * pairs, runs.values.len(), spec);
        if bytes < best.bytes {
            best = PlainPlan {
                mode: Lists::Runs,
                spec,
                bytes,
                saved,
            };
        }
    }
    let modal_gain = modal_saved(seed_pairs, pair_locations, locations, lists);
    if modal_gain > min_saved && (modal_gain > runs_gain || best.mode != Lists::Raw) {
        modal.plan_into(Lists::Modal, seed_pairs, pair_locations, locations, lists);
        let saved = locations.len().saturating_sub(modal.values.len());
        if saved > min_saved {
            scratch.clear();
            scratch.extend_from_slice(&modal.values);
            let spec = plan_values(scratch);
            let bytes = list_bytes(SHARED_HEADER_BYTES, 2 * pairs, modal.values.len(), spec);
            if bytes < best.bytes {
                best = PlainPlan {
                    mode: Lists::Modal,
                    spec,
                    bytes,
                    saved,
                };
            }
        }
    }
    best
}

/// Zero-copy count of values deduplicated by adjacent `Lists::Runs` sharing.
fn runs_saved(seed_pairs: &[u32], pair_locations: &[u32], locations: &[u32]) -> usize {
    let mut saved = 0usize;
    let (mut pair, mut at) = (0usize, 0usize);
    for &count in seed_pairs {
        let mut prev_start = 0usize;
        let mut prev_len = 0usize;
        for idx in 0..count as usize {
            let len = pair_locations[pair + idx] as usize;
            if idx > 0
                && len == prev_len
                && locations[prev_start..prev_start + len] == locations[at..at + len]
            {
                saved += len;
            }
            prev_start = at;
            prev_len = len;
            at += len;
        }
        pair += count as usize;
    }
    saved
}

/// Zero-copy upper bound on values deduplicated by `Lists::Modal` sharing.
fn modal_saved(
    seed_pairs: &[u32],
    pair_locations: &[u32],
    locations: &[u32],
    lists: &mut Vec<Range<usize>>,
) -> usize {
    let mut saved = 0usize;
    let (mut pair, mut at) = (0usize, 0usize);
    for &count in seed_pairs {
        let n = count as usize;
        if n <= 1 {
            if n == 1 {
                at += pair_locations[pair] as usize;
            }
            pair += n;
            continue;
        }
        if n == 2 {
            let l0 = pair_locations[pair] as usize;
            let l1 = pair_locations[pair + 1] as usize;
            if l0 == l1 && locations[at..at + l0] == locations[at + l0..at + l0 + l1] {
                saved += l0;
            }
            at += l0 + l1;
            pair += 2;
            continue;
        }
        if n > 16 {
            return usize::MAX;
        }
        lists.clear();
        for &length in &pair_locations[pair..pair + n] {
            let end = at + length as usize;
            lists.push(at..end);
            at = end;
        }
        pair += n;
        let mut best_gain = 0usize;
        for (i, r) in lists.iter().enumerate() {
            let cand = &locations[r.clone()];
            let mut dups = 0usize;
            for other in &lists[i + 1..] {
                if &locations[other.clone()] == cand {
                    dups += 1;
                }
            }
            if dups > 0 {
                best_gain = best_gain.max(dups * cand.len());
            }
        }
        saved += best_gain;
    }
    saved
}

/// Encoded varint byte length of a `u32` value.
#[inline(always)]
fn varint_size(v: u32) -> usize {
    if v < (1 << 7) {
        1
    } else if v < (1 << 14) {
        2
    } else if v < (1 << 21) {
        3
    } else if v < (1 << 28) {
        4
    } else {
        5
    }
}

/// Fast compressibility check before spending a zstd call on varint-delta `pack_lists`.
fn should_try_pack(
    seed_pairs: &[u32],
    pair_locations: &[u32],
    locations: &[u32],
    plan: PlainPlan,
) -> bool {
    let pairs = pair_locations.len();
    if pairs as u64 >= SHARED_PAIRS || plan.bytes < 32 {
        return false;
    }
    // Single-pair single-bin seeds emit zero deltas in `pack_lists`; leave them to `wrap_bucket`.
    if pairs == seed_pairs.len() && locations.len() == pairs {
        return false;
    }
    if plan.saved * 8 >= locations.len() {
        return true;
    }
    let mut small = 0usize;
    let mut stream_bytes = seed_pairs.len() + pairs;
    let (mut pair, mut at) = (0usize, 0usize);
    for &count in seed_pairs {
        let mut before: Option<&[u32]> = None;
        for &length in &pair_locations[pair..pair + count as usize] {
            let list = &locations[at..at + length as usize];
            match before {
                Some(prev) if prev.len() == list.len() => {
                    for (&bin, &prev_bin) in list.iter().zip(prev) {
                        let code = zigzag(bin.wrapping_sub(prev_bin));
                        small += usize::from(code < 128);
                        stream_bytes += varint_size(code);
                    }
                }
                _ => {
                    let first = match before {
                        Some(prev) => zigzag(list[0].wrapping_sub(prev[0])),
                        None => list[0],
                    };
                    small += usize::from(first < 128);
                    stream_bytes += varint_size(first);
                    for pair_bins in list.windows(2) {
                        let gap = pair_bins[1].wrapping_sub(pair_bins[0]).wrapping_sub(1);
                        small += usize::from(gap < 128);
                        stream_bytes += varint_size(gap);
                    }
                }
            }
            (before, at) = (Some(list), at + length as usize);
        }
        pair += count as usize;
    }
    // Uncorrelated wide bins expand to 2-3 byte varints that cannot beat raw bit-packing.
    small * 3 >= locations.len() || stream_bytes * 10 <= plan.bytes * 11
}

fn write_plain_bits(
    seed_pairs: &[u32],
    pair_locations: &[u32],
    locations: &[u32],
    plan: PlainPlan,
    out: &mut Vec<u8>,
    runs: &SharedLists,
    modal: &SharedLists,
) {
    let pairs = pair_locations.len() as u32;
    out.reserve_exact(plan.bytes);
    match plan.mode {
        Lists::Raw => {
            out.extend_from_slice(&pairs.to_le_bytes());
            out.extend_from_slice(&(locations.len() as u32).to_le_bytes());
            write_lists(out, plan.spec, locations, &[seed_pairs, pair_locations]);
        }
        Lists::Runs | Lists::Modal => {
            let shared = if plan.mode == Lists::Runs {
                runs
            } else {
                modal
            };
            let modal_bit = if plan.mode == Lists::Modal {
                MODAL_FLAG
            } else {
                0
            };
            out.extend_from_slice(&(pairs | SHARED_FLAG | modal_bit).to_le_bytes());
            out.extend_from_slice(&(shared.lengths.len() as u32).to_le_bytes());
            out.extend_from_slice(&(shared.values.len() as u32).to_le_bytes());
            let flags = [seed_pairs, &shared.shares, &shared.lengths];
            write_lists(out, plan.spec, &shared.values, &flags);
        }
        Lists::Packed => unreachable!(),
    }
}

fn emit_plain(
    seed_pairs: &[u32],
    pair_locations: &[u32],
    locations: &[u32],
    plan: PlainPlan,
    out: &mut Vec<u8>,
    work: &mut EncodeWork,
    wrap: bool,
) {
    let try_pack = should_try_pack(seed_pairs, pair_locations, locations, plan);
    if try_pack
        && pack_lists_with(
            seed_pairs,
            pair_locations,
            locations,
            plan.bytes,
            out,
            &mut work.stream,
            &mut work.deltas,
            &mut work.frame,
        )
    {
        return;
    }
    let start = out.len();
    write_plain_bits(
        seed_pairs,
        pair_locations,
        locations,
        plan,
        out,
        &work.runs,
        &work.modal,
    );
    if wrap && !try_pack {
        wrap_bucket_with(out, start, &mut work.frame);
    }
}

/// Whether each seed is simple: of one pair with one bin.
fn simple_seeds<'a>(
    seed_pairs: &'a [u32],
    pair_locations: &'a [u32],
) -> impl Iterator<Item = bool> + 'a {
    let mut pair = 0usize;
    seed_pairs.iter().map(move |&count| {
        let simple = count == 1 && pair_locations[pair] == 1;
        pair += count as usize;
        simple
    })
}

/// Appends the layered bucket of these seeds (used directly by unit tests).
#[cfg(test)]
fn encode_layered(
    seed_pairs: &[u32],
    pair_locations: &[u32],
    locations: &[u32],
    out: &mut Vec<u8>,
    scratch: &mut Vec<u32>,
) {
    let mut simple = Vec::new();
    let (mut other_pairs, mut other_lengths, mut other_values) =
        (Vec::new(), Vec::new(), Vec::new());
    let (mut pair, mut at) = (0usize, 0usize);
    for (&count, single) in seed_pairs
        .iter()
        .zip(simple_seeds(seed_pairs, pair_locations))
    {
        let lengths = &pair_locations[pair..pair + count as usize];
        let values = lengths.iter().sum::<u32>() as usize;
        if single {
            simple.push(locations[at]);
        } else {
            other_pairs.push(count);
            other_lengths.extend_from_slice(lengths);
            other_values.extend_from_slice(&locations[at..at + values]);
        }
        (pair, at) = (pair + count as usize, at + values);
    }
    scratch.clear();
    scratch.extend_from_slice(&simple);
    let spec = plan_values(scratch);
    let start = out.len();
    out.extend_from_slice(&(LAYER_FLAG | seed_pairs.len() as u32).to_le_bytes());
    spec.encode(out);
    let mut writer = BitWriter::new(out);
    for single in simple_seeds(seed_pairs, pair_locations) {
        writer.push(u64::from(single), 1);
    }
    spec.write_into(&mut writer, &simple);
    writer.finish();
    if other_pairs.is_empty() {
        return wrap_bucket(out, start);
    }
    let inner = out.len();
    encode_plain(
        &other_pairs,
        &other_lengths,
        &other_values,
        out,
        scratch,
        false,
    );
    let packed = SHARED_FLAG | MODAL_FLAG | PACKED_FLAG;
    if u32_at(out, inner).is_some_and(|first| first & packed != packed) {
        wrap_bucket(out, start);
    }
}

/// Appends the named layered bucket of these seeds (used directly by unit tests).
#[cfg(test)]
fn encode_named(
    (seed_pairs, pair_locations, locations): (&[u32], &[u32], &[u32]),
    postings: &[u32],
    out: &mut Vec<u8>,
    scratch: &mut Vec<u32>,
) {
    let (mut simple, mut ids, mut named) = (Vec::new(), Vec::new(), Vec::new());
    let (mut other_pairs, mut other_lengths, mut other_values) =
        (Vec::new(), Vec::new(), Vec::new());
    let (mut pair, mut at) = (0usize, 0usize);
    let seeds = seed_pairs
        .iter()
        .zip(simple_seeds(seed_pairs, pair_locations));
    for ((&count, single), &id) in seeds.zip(postings) {
        let lengths = &pair_locations[pair..pair + count as usize];
        let values = lengths.iter().sum::<u32>() as usize;
        if single {
            simple.push(locations[at]);
        } else if id != NO_POSTING {
            ids.push(id);
            named.push(true);
        } else {
            named.push(false);
            other_pairs.push(count);
            other_lengths.extend_from_slice(lengths);
            other_values.extend_from_slice(&locations[at..at + values]);
        }
        (pair, at) = (pair + count as usize, at + values);
    }
    let start = out.len();
    out.extend_from_slice(&(LAYER_FLAG | REFS_FLAG | seed_pairs.len() as u32).to_le_bytes());
    scratch.clear();
    scratch.extend_from_slice(&simple);
    let simple_spec = plan_values(scratch);
    simple_spec.encode(out);
    scratch.clear();
    scratch.extend_from_slice(&ids);
    let id_spec = plan_values(scratch);
    id_spec.encode(out);
    let mut writer = BitWriter::new(out);
    for single in simple_seeds(seed_pairs, pair_locations) {
        writer.push(u64::from(single), 1);
    }
    simple_spec.write_into(&mut writer, &simple);
    for &flag in &named {
        writer.push(u64::from(flag), 1);
    }
    id_spec.write_into(&mut writer, &ids);
    writer.finish();
    if other_pairs.is_empty() {
        return wrap_bucket(out, start);
    }
    let inner = out.len();
    encode_plain(
        &other_pairs,
        &other_lengths,
        &other_values,
        out,
        scratch,
        false,
    );
    let packed = SHARED_FLAG | MODAL_FLAG | PACKED_FLAG;
    if u32_at(out, inner).is_some_and(|first| first & packed != packed) {
        wrap_bucket(out, start);
    }
}

/// Pushes each value at `width` bits, or, from `direct` on, the code of its next escape.
fn push_codes(writer: &mut BitWriter<'_>, values: &[u32], width: u32, direct: u64) {
    let mut escaped = 0u64;
    for &value in values {
        if u64::from(value) < direct {
            writer.push(u64::from(value), width);
        } else {
            writer.push(direct + escaped, width);
            escaped += 1;
        }
    }
}

/// Appends the plain bucket of these seeds (used directly by unit tests).
#[cfg(test)]
fn encode_plain(
    seed_pairs: &[u32],
    pair_locations: &[u32],
    locations: &[u32],
    out: &mut Vec<u8>,
    scratch: &mut Vec<u32>,
    wrap: bool,
) {
    WORK.with_borrow_mut(|work| {
        let plan = plan_plain(
            seed_pairs,
            pair_locations,
            locations,
            scratch,
            &mut work.runs,
            &mut work.modal,
            &mut work.lists,
        );
        emit_plain(seed_pairs, pair_locations, locations, plan, out, work, wrap);
    });
}

/// Replaces the raw, runs or modal bucket at `out[start..]` by a zstd frame around it when that
/// saves at least a sixteenth of its bytes.
#[cfg(test)]
fn wrap_bucket(out: &mut Vec<u8>, start: usize) {
    let mut frame = Vec::new();
    wrap_bucket_with(out, start, &mut frame);
}

/// Fast compressibility prefilter on a bit-packed bucket before running zstd: returns true
/// when 4-byte chunks repeat or bit density is skewed enough to clear the 1/16 wrap bar.
fn looks_compressible(bytes: &[u8]) -> bool {
    let payload = bytes.get(8..).unwrap_or(bytes);
    let words = payload.len() / 4;
    if words < 16 {
        return true;
    }
    let mut seen = [0u16; 64];
    let mut matches = 0usize;
    let mut ones = 0u32;
    let (chunks, _) = payload.as_chunks::<4>();
    for &chunk in chunks {
        let w = u32::from_le_bytes(chunk);
        ones += w.count_ones();
        if w == 0 || w == u32::MAX {
            matches += 1;
            continue;
        }
        let h = w.wrapping_mul(0x9e37_79b1) >> 16;
        let slot = (h & 63) as usize;
        let tag = ((h >> 6) as u16) | 1;
        if seen[slot] == tag {
            matches += 1;
        } else {
            seen[slot] = tag;
        }
    }
    let bits = (words * 32) as u32;
    matches >= words / 10 + 10 || ones * 100 < bits * 29 || ones * 100 > bits * 71
}

fn wrap_bucket_with(out: &mut Vec<u8>, start: usize, frame: &mut Vec<u8>) {
    let inner = &out[start..];
    let bytes = inner.len();
    if bytes < WRAP_BYTES || bytes as u64 >= SHARED_PAIRS || !looks_compressible(inner) {
        return;
    }
    let room = (bytes * 15 / 16).saturating_sub(WRAP_HEADER_BYTES);
    frame.clear();
    frame.reserve(room);
    let compressed = COMPRESSOR.with_borrow_mut(|slot| {
        let compressor = match slot {
            Some(compressor) => compressor,
            None => slot.insert(zstd::bulk::Compressor::new(PACKED_LEVEL).ok()?),
        };
        compressor.compress_to_buffer(inner, frame).ok()
    });
    let Some(compressed) = compressed.filter(|&size| size > 0 && size <= room) else {
        return;
    };
    let second = u32_at(inner, 4).unwrap_or_default();
    out.truncate(start);
    out.extend_from_slice(&(WRAPPED | bytes as u32).to_le_bytes());
    out.extend_from_slice(&second.to_le_bytes());
    out.extend_from_slice(&frame[..compressed]);
}

/// Whether `bytes` are a zstd frame around a raw, runs or modal bucket.
fn is_wrapped(bytes: &[u8]) -> bool {
    u32_at(bytes, 0).is_some_and(|first| first & (WRAPPED | MODAL_FLAG) == WRAPPED)
}

/// Inflates the bucket that the wrapped bucket `bytes` holds into `out`: exactly as long as its
/// header says, with the same second word, and never itself wrapped or packed.
fn inflate(bytes: &[u8], out: &mut Vec<u8>) -> Option<()> {
    let size = (u32_at(bytes, 0)? & !WRAPPED) as usize;
    let second = u32_at(bytes, 4)?;
    let frame = bytes.get(WRAP_HEADER_BYTES..)?;
    out.clear();
    out.reserve(size);
    let inflated = DECOMPRESSOR.with_borrow_mut(|slot| {
        let decompressor = match slot {
            Some(decompressor) => decompressor,
            None => slot.insert(zstd::bulk::Decompressor::new().ok()?),
        };
        decompressor.decompress_to_buffer(frame, out).ok()
    })?;
    let plain = u32_at(out, 0)? & WRAPPED != WRAPPED;
    let sound = inflated == size && out.len() == size && size >= WRAP_BYTES;
    (sound && plain && u32_at(out, 4) == Some(second)).then_some(())
}

/// Appends the packed bucket of these lists when it takes at most `PACKED_PERCENT` of `smallest`
/// bytes, and tells whether it did.
#[cfg(test)]
fn pack_lists(
    seed_pairs: &[u32],
    pair_locations: &[u32],
    locations: &[u32],
    smallest: usize,
    out: &mut Vec<u8>,
) -> bool {
    let (mut stream, mut deltas, mut frame) = (Vec::new(), Vec::new(), Vec::new());
    pack_lists_with(
        seed_pairs,
        pair_locations,
        locations,
        smallest,
        out,
        &mut stream,
        &mut deltas,
        &mut frame,
    )
}

#[allow(clippy::too_many_arguments)]
fn pack_lists_with(
    seed_pairs: &[u32],
    pair_locations: &[u32],
    locations: &[u32],
    smallest: usize,
    out: &mut Vec<u8>,
    stream: &mut Vec<u8>,
    deltas: &mut Vec<u32>,
    frame: &mut Vec<u8>,
) -> bool {
    let room = (smallest * PACKED_PERCENT / 100).saturating_sub(PACKED_HEADER_BYTES);
    if room == 0 {
        return false;
    }
    stream.clear();
    stream.reserve(seed_pairs.len() + pair_locations.len() + locations.len());
    let mut buffer = [0u8; 5];
    let mut push = |stream: &mut Vec<u8>, value: u32| {
        let used = value.encode_var(&mut buffer);
        stream.extend_from_slice(&buffer[..used]);
    };
    for &count in seed_pairs.iter().chain(pair_locations) {
        push(stream, count);
    }
    let (mut pair, mut at) = (0usize, 0usize);
    for &count in seed_pairs {
        let mut before: Option<&[u32]> = None;
        for &length in &pair_locations[pair..pair + count as usize] {
            let list = &locations[at..at + length as usize];
            deltas.clear();
            push_deltas(list, before, deltas);
            for &value in deltas.iter() {
                push(stream, value);
            }
            (before, at) = (Some(list), at + length as usize);
        }
        pair += count as usize;
    }
    let Ok(stream_bytes) = u32::try_from(stream.len()) else {
        return false;
    };
    frame.clear();
    frame.reserve(room);
    let compressed = COMPRESSOR.with_borrow_mut(|slot| {
        let compressor = match slot {
            Some(compressor) => compressor,
            None => slot.insert(zstd::bulk::Compressor::new(PACKED_LEVEL).ok()?),
        };
        compressor.compress_to_buffer(stream, frame).ok()
    });
    let Some(compressed) = compressed.filter(|&bytes| bytes > 0 && bytes <= room) else {
        return false;
    };
    let pairs = pair_locations.len() as u32;
    out.reserve_exact(PACKED_HEADER_BYTES + compressed);
    let first = pairs | SHARED_FLAG | MODAL_FLAG | PACKED_FLAG;
    let words = [
        first,
        locations.len() as u32,
        seed_pairs.len() as u32,
        stream_bytes,
    ];
    for word in words {
        out.extend_from_slice(&word.to_le_bytes());
    }
    out.extend_from_slice(&frame[..compressed]);
    true
}

/// The lists of a packed bucket: its decompressed streams, where the lists of each seed start
/// in them, and the lists of the seed decoded last. A lookup decodes only the lists of its seed.
#[derive(Clone, Debug, Default)]
struct PackedLists {
    stream: Vec<u8>,
    /// Per seed, and once more past the last seed: where its lists start.
    starts: Vec<SeedStart>,
    seed: RefCell<SeedValues>,
}

/// Where the lists of one seed of a packed bucket start: its first pair and its first value in
/// the bucket, and the offsets of its list lengths and of its values in the streams.
#[derive(Clone, Copy, Debug, Default)]
struct SeedStart {
    pair: u32,
    value: u32,
    lengths_at: usize,
    values_at: usize,
}

/// The decoded lists of one seed of a packed bucket.
#[derive(Clone, Debug, Default)]
struct SeedValues {
    place: Option<u32>,
    /// The first value of each pair of the seed as a value index of the bucket, then the end.
    pairs: Vec<u32>,
    /// The values of the seed, from its first value on.
    values: Vec<u32>,
}

impl PackedLists {
    /// Decompresses the streams of a packed bucket, `bytes` long, into the buffers this thread
    /// kept, and finds where the lists of each seed start; `None` unless the streams hold
    /// exactly `seeds` seeds, `pairs` pairs and `values` values.
    fn unpack(compressed: &[u8], bytes: usize, counts: (usize, usize, usize)) -> Option<Self> {
        let mut lists = SPARE.with_borrow_mut(std::mem::take);
        lists.stream.clear();
        lists.stream.reserve(bytes);
        let size = DECOMPRESSOR.with_borrow_mut(|slot| {
            let decompressor = match slot {
                Some(decompressor) => decompressor,
                None => slot.insert(zstd::bulk::Decompressor::new().ok()?),
            };
            decompressor
                .decompress_to_buffer(compressed, &mut lists.stream)
                .ok()
        });
        if size != Some(bytes) || lists.stream.len() != bytes {
            return None;
        }
        lists.seed.get_mut().place = None;
        lists.index(counts)?;
        Some(lists)
    }

    /// Finds where the lists of each seed start, or `None` when the streams do not hold exactly
    /// these counts of seeds, pairs and values, each list at least one value long.
    fn index(&mut self, (seeds, pairs, values): (usize, usize, usize)) -> Option<()> {
        let (stream, starts) = (&self.stream, &mut self.starts);
        starts.clear();
        let mut codes = Varints { stream, at: 0 };
        let mut pair = 0u32;
        for _ in 0..seeds {
            starts.push(SeedStart {
                pair,
                ..SeedStart::default()
            });
            pair = pair.checked_add(codes.next()?)?;
        }
        starts.push(SeedStart {
            pair,
            ..SeedStart::default()
        });
        let mut value = 0u32;
        for seed in 0..seeds {
            let count = (starts[seed + 1].pair - starts[seed].pair) as usize;
            (starts[seed].value, starts[seed].lengths_at) = (value, codes.at);
            let (sum, at) = sum_lengths(stream, codes.at, count)?;
            value = value.checked_add(u32::try_from(sum).ok()?)?;
            codes.at = at;
        }
        if pair as usize != pairs || value as usize != values {
            return None;
        }
        (starts[seeds].value, starts[seeds].lengths_at) = (value, codes.at);
        let mut at = codes.at;
        for seed in 0..seeds {
            starts[seed].values_at = at;
            let count = (starts[seed + 1].value - starts[seed].value) as usize;
            at = skip_varints(stream, at, count)?;
        }
        starts[seeds].values_at = at;
        (at == stream.len()).then_some(())
    }

    /// The number of seeds.
    fn seeds(&self) -> usize {
        self.starts.len().saturating_sub(1)
    }

    /// Decodes the lists of the seed at `place`, unless they are the ones decoded last; `None`
    /// past the last seed or for lists that do not decode.
    fn decode(&self, place: u32) -> Option<()> {
        let mut seed = self.seed.borrow_mut();
        if seed.place == Some(place) {
            return Some(());
        }
        seed.place = None;
        let start = *self.starts.get(place as usize)?;
        let end = *self.starts.get((place as usize).checked_add(1)?)?;
        let mut lengths = Varints {
            stream: &self.stream,
            at: start.lengths_at,
        };
        let mut codes = Varints {
            stream: &self.stream,
            at: start.values_at,
        };
        let SeedValues { pairs, values, .. } = &mut *seed;
        pairs.clear();
        values.clear();
        pairs.push(start.value);
        for pair in 0..(end.pair - start.pair) as usize {
            let length = lengths.next()? as usize;
            let local = |at: usize| (pairs[at] - start.value) as usize;
            let base = pair.checked_sub(1).map(|before| local(before)..local(pair));
            push_list(values, length, base, &mut codes)?;
            pairs.push(start.value.checked_add(u32::try_from(values.len()).ok()?)?);
        }
        if lengths.at != end.lengths_at || codes.at != end.values_at {
            return None;
        }
        seed.place = Some(place);
        Some(())
    }

    /// The values of the pair of the seed at `place` and the entry at `rank`, as value indices of
    /// the bucket that `value` reads while the seed stays the one decoded last.
    fn range(&self, place: u32, rank: u32) -> Option<Range<u64>> {
        self.decode(place)?;
        let seed = self.seed.borrow();
        let first = *seed.pairs.get(rank as usize)?;
        let end = *seed.pairs.get((rank as usize).checked_add(1)?)?;
        Some(u64::from(first)..u64::from(end))
    }

    /// The value at value index `index` of the bucket, which lies in the seed decoded last.
    fn value(&self, index: u64) -> u32 {
        let seed = self.seed.borrow();
        let first = seed.pairs.first().copied().unwrap_or(0);
        seed.values[index.wrapping_sub(u64::from(first)) as usize]
    }

    /// Bytes of all buffers these lists hold: the streams, the seed starts and the lists of the
    /// seed decoded last, each with its spare room.
    fn kept_bytes(&self) -> usize {
        let seed = self.seed.borrow();
        self.stream.capacity()
            + self.starts.capacity() * size_of::<SeedStart>()
            + (seed.pairs.capacity() + seed.values.capacity()) * size_of::<u32>()
    }
}

impl Drop for PackedLists {
    /// Keeps the buffers for the next packed bucket read on this thread, unless an exceptional
    /// bucket grew them past `SPARE_BYTES` together: then they are freed.
    fn drop(&mut self) {
        if self.stream.capacity() == 0 || self.kept_bytes() > SPARE_BYTES {
            return;
        }
        let _ = SPARE.try_with(|spare| {
            if let Ok(mut slot) = spare.try_borrow_mut()
                && slot.stream.capacity() == 0
            {
                *slot = std::mem::take(self);
            }
        });
    }
}

/// Appends a list of `length` values decoded from `codes` to `values`, against the values at
/// `base` of them, as `push_deltas` coded it.
#[inline]
fn push_list(
    values: &mut Vec<u32>,
    length: usize,
    base: Option<Range<usize>>,
    codes: &mut Varints<'_>,
) -> Option<()> {
    match base {
        Some(base) if base.len() == length => {
            for offset in 0..length {
                let before = values[base.start + offset];
                values.push(before.wrapping_add(unzigzag(codes.next()?)));
            }
        }
        _ => {
            let first = codes.next()?;
            let mut bin = match base {
                Some(base) => values[base.start].wrapping_add(unzigzag(first)),
                None => first,
            };
            values.push(bin);
            for _ in 1..length {
                bin = bin.wrapping_add(codes.next()?).wrapping_add(1);
                values.push(bin);
            }
        }
    }
    Some(())
}

/// The high bit of each byte of a word: clear in the last byte of a varint.
const HIGH_BITS: u64 = 0x8080_8080_8080_8080;

/// The eight bytes at `at` as a little-endian word, when the stream holds them.
#[inline]
fn word_at(stream: &[u8], at: usize) -> Option<u64> {
    let bytes = stream.get(at..at.checked_add(8)?)?;
    Some(u64::from_le_bytes(bytes.try_into().ok()?))
}

/// Sums `count` list lengths, varints of at least 1, from `at` on and gives where the next varint
/// starts; eight one-byte lengths at a time.
fn sum_lengths(stream: &[u8], at: usize, mut count: usize) -> Option<(u64, usize)> {
    const LOW_BITS: u64 = 0x0101_0101_0101_0101;
    const LANES: u64 = 0x00ff_00ff_00ff_00ff;
    let mut codes = Varints { stream, at };
    let mut sum = 0u64;
    while count > 0 {
        if count >= 8
            && let Some(word) = word_at(stream, codes.at)
            && word & HIGH_BITS == 0
            && word.wrapping_sub(LOW_BITS) & !word & HIGH_BITS == 0
        {
            // Bytes below 128 add up in 16-bit lanes without carries.
            let lanes = (word & LANES) + ((word >> 8) & LANES);
            sum += lanes.wrapping_mul(0x0001_0001_0001_0001) >> 48;
            (codes.at, count) = (codes.at + 8, count - 8);
            continue;
        }
        let length = codes.next().filter(|&length| length > 0)?;
        (sum, count) = (sum + u64::from(length), count - 1);
    }
    Some((sum, codes.at))
}

/// Skips `count` varints from `at` on and gives where the next one starts; a word at a time
/// while fewer varints end in it, or exactly the rest with its last byte ending one.
fn skip_varints(stream: &[u8], mut at: usize, mut count: usize) -> Option<usize> {
    while count > 0 {
        if let Some(word) = word_at(stream, at) {
            let ends = (!word & HIGH_BITS).count_ones() as usize;
            if ends < count || (ends == count && word >> 63 == 0) {
                (at, count) = (at + 8, count - ends);
                continue;
            }
        }
        let byte = *stream.get(at)?;
        (at, count) = (at + 1, count - usize::from(byte < 0x80));
    }
    Some(at)
}

/// A reader of the varints of the streams of a packed bucket.
struct Varints<'a> {
    stream: &'a [u8],
    at: usize,
}

impl Varints<'_> {
    /// The next varint; most are a single byte.
    #[inline]
    fn next(&mut self) -> Option<u32> {
        let byte = *self.stream.get(self.at)?;
        if byte < 0x80 {
            self.at += 1;
            return Some(u32::from(byte));
        }
        let (value, used) = u32::decode_var(&self.stream[self.at..])?;
        self.at += used;
        Some(value)
    }
}

/// Bytes of a locator bucket with this fixed header, flag bits, values and value spec.
fn list_bytes(header: usize, flags: u64, values: usize, spec: ValueSpec) -> usize {
    let val_bits = spec.bit_len(values as u64).expect("valid value spec");
    let bits = flags + values as u64 + val_bits;
    header + spec.header_bytes() + bits.div_ceil(8) as usize
}

/// Appends the value spec header, then the flag streams and values. The last flag stream ends
/// each run of values; the others hold one count in unary or, for the shares of a shared bucket
/// (`[0, 1]` counts), one bit per pair.
fn write_lists(out: &mut Vec<u8>, spec: ValueSpec, values: &[u32], flags: &[&[u32]]) {
    spec.encode(out);
    let mut writer = BitWriter::new(out);
    for (stream, counts) in flags.iter().enumerate() {
        let bits = flags.len() == 3 && stream == 1;
        for &count in counts.iter() {
            if bits {
                writer.push(u64::from(count), 1);
            } else if count > 0 {
                writer.push_zeros(u64::from(count - 1));
                writer.push(1, 1);
            }
        }
    }
    spec.write_into(&mut writer, values);
    writer.finish();
}

/// The lists a shared bucket stores: one share bit per pair, the length of each stored list,
/// and their values.
#[derive(Default)]
struct SharedLists {
    shares: Vec<u32>,
    lengths: Vec<u32>,
    values: Vec<u32>,
}

impl SharedLists {
    fn held_bytes(&self) -> usize {
        (self.shares.capacity() + self.lengths.capacity() + self.values.capacity()) * 4
    }

    #[cfg(test)]
    fn plan(mode: Lists, seed_pairs: &[u32], pair_locations: &[u32], locations: &[u32]) -> Self {
        let mut plan = Self::default();
        let mut lists = Vec::new();
        plan.plan_into(mode, seed_pairs, pair_locations, locations, &mut lists);
        plan
    }

    fn plan_into(
        &mut self,
        mode: Lists,
        seed_pairs: &[u32],
        pair_locations: &[u32],
        locations: &[u32],
        lists: &mut Vec<Range<usize>>,
    ) {
        self.shares.clear();
        self.lengths.clear();
        self.values.clear();
        self.shares.reserve(pair_locations.len());
        let mut counts: crate::FastMap<&[u32], (u32, usize)> = crate::FastMap::default();
        let (mut pair, mut at) = (0usize, 0usize);
        for &count in seed_pairs {
            lists.clear();
            for &length in &pair_locations[pair..pair + count as usize] {
                let end = at + length as usize;
                lists.push(at..end);
                at = end;
            }
            pair += count as usize;
            match mode {
                Lists::Modal => self.add_modal(locations, lists, &mut counts),
                _ => {
                    for (index, range) in lists.iter().enumerate() {
                        let list = &locations[range.clone()];
                        let shared = index > 0 && &locations[lists[index - 1].clone()] == list;
                        self.add(list, shared);
                    }
                }
            }
        }
    }

    fn add(&mut self, list: &[u32], shared: bool) {
        self.shares.push(u32::from(shared));
        if !shared {
            self.lengths.push(list.len() as u32);
            self.values.extend_from_slice(list);
        }
    }

    /// Stores the most common list of a seed first, ties to the earliest, then the others.
    fn add_modal<'a>(
        &mut self,
        locations: &'a [u32],
        lists: &[Range<usize>],
        counts: &mut crate::FastMap<&'a [u32], (u32, usize)>,
    ) {
        let modal = match lists.len() {
            0..=2 => &locations[lists[0].clone()],
            3..=16 => {
                // Small seeds avoid hashing overhead via direct slice comparison.
                let mut best = &locations[lists[0].clone()];
                let mut best_count = 1u32;
                for (i, r) in lists.iter().enumerate() {
                    let cand = &locations[r.clone()];
                    let mut count = 1u32;
                    for other in &lists[i + 1..] {
                        if &locations[other.clone()] == cand {
                            count += 1;
                        }
                    }
                    if count > best_count {
                        best = cand;
                        best_count = count;
                    }
                }
                best
            }
            _ => {
                counts.clear();
                for (index, range) in lists.iter().enumerate() {
                    let list = &locations[range.clone()];
                    counts.entry(list).or_insert((0, index)).0 += 1;
                }
                let first = &locations[lists[0].clone()];
                let (&list, _) = (counts.iter())
                    .max_by_key(|&(_, &(count, first))| (count, std::cmp::Reverse(first)))
                    .unwrap_or((&first, &(0, 0)));
                list
            }
        };
        self.lengths.push(modal.len() as u32);
        self.values.extend_from_slice(modal);
        for range in lists {
            let list = &locations[range.clone()];
            self.shares.push(u32::from(list == modal));
            if list != modal {
                self.lengths.push(list.len() as u32);
                self.values.extend_from_slice(list);
            }
        }
    }
}

/// A decoded view of one locator bucket.
#[derive(Clone, Debug)]
pub struct LocatorBucket<'a> {
    bits: &'a [u8],
    pairs: u64,
    /// Stored values: of every pair in a raw bucket, of each stored list in a shared one.
    locations: u64,
    spec: ValueSpec,
    lists: Lists,
    /// Bit offsets of the flags that end each list, and of the values.
    ends_at: u64,
    values_at: u64,
    /// The lists of a packed bucket.
    packed: PackedLists,
    /// The simple seeds of a layered bucket; the other fields then hold its other seeds.
    layer: Option<Layer<'a>>,
    /// The posting table that the ids of a layered bucket name.
    source: Option<&'a dyn PostingSource>,
    /// The posting named last.
    named: RefCell<NamedPosting<'a>>,
    /// The value index of the first value of a named posting: past the stored values and the
    /// bins of the simple seeds.
    named_at: u64,
}

/// The simple seeds of a layered bucket: a flag per seed, set for a simple one, and the bins of
/// the simple seeds, in seed order.
#[derive(Clone, Copy, Debug)]
struct Layer<'a> {
    bits: &'a [u8],
    seeds: u32,
    simple: u64,
    spec: ValueSpec,
    /// The posting ids of the other seeds, in a layered bucket that has them.
    named: Option<Named>,
}

/// The posting that a layered bucket named last, by id: lent by its table, else a copy whose
/// bounds start at 0.
#[derive(Clone, Debug, Default)]
struct NamedPosting<'a> {
    id: Option<u32>,
    lent: Option<Posting<'a>>,
    bounds: Vec<u32>,
    values: Vec<u32>,
}

impl NamedPosting<'_> {
    #[inline]
    fn posting(&self) -> Posting<'_> {
        self.lent.unwrap_or(Posting {
            bounds: &self.bounds,
            values: &self.values,
        })
    }
}

/// The posting ids of the other seeds of a layered bucket: a flag per other seed, set when it
/// names a posting, then the ids in the bits of the layer.
#[derive(Clone, Copy, Debug)]
struct Named {
    /// The seeds that name a posting.
    count: u64,
    /// Bit offsets of the flags and of the ids.
    flags_at: u64,
    ids_at: u64,
    spec: ValueSpec,
}

/// Where a seed of a layered bucket lies: at an index among the simple seeds, at an index among
/// the seeds that name a posting, or at a place among the plain seeds.
enum Layered {
    Simple(u64),
    Named(u64),
    Other(u32),
}

impl Layer<'_> {
    fn is_simple(&self, place: u32) -> bool {
        read_bits(self.bits, u64::from(place), 1) == 1
    }

    /// Where the seed at `place` lies, or `None` past the last seed.
    fn locate(&self, place: u32) -> Option<Layered> {
        if place >= self.seeds {
            return None;
        }
        let (is_simple, simple) = bit_and_rank(self.bits, 0, u64::from(place));
        if is_simple {
            return Some(Layered::Simple(simple));
        }
        let other = u64::from(place) - simple;
        let Some(named) = &self.named else {
            return Some(Layered::Other(other as u32));
        };
        let (is_named, before) = bit_and_rank(self.bits, named.flags_at, other);
        Some(match is_named {
            true => Layered::Named(before),
            false => Layered::Other((other - before) as u32),
        })
    }

    /// The posting id of the seed at `index` among the seeds that name one.
    fn id(&self, index: u64) -> u32 {
        let Some(named) = &self.named else {
            return NO_POSTING;
        };
        named.spec.get(self.bits, named.ids_at, named.count, index)
    }

    /// Visits the simple seeds from `place` on using `values`, up to the next other seed, and
    /// gives its place; `None` after the last seed.
    fn pass(
        &self,
        place: &mut u32,
        values: &mut ValueCursor,
        visit: &mut impl FnMut(u32, u32, u32) -> Result<(), IndexError>,
    ) -> Result<Option<u32>, IndexError> {
        let mut word_idx = u32::MAX;
        let mut word = 0u64;
        while *place < self.seeds {
            let at = *place;
            *place += 1;
            let idx = at >> 6;
            if word_idx != idx {
                word_idx = idx;
                word = read_word_padded(self.bits, (idx as usize) * 8);
            }
            if (word >> (at & 63)) & 1 == 0 {
                return Ok(Some(at));
            }
            visit(at, 0, values.next(self.bits))?;
        }
        Ok(None)
    }

    fn value_cursor(&self, at: u64) -> ValueCursor {
        ValueCursor::new(self.spec, self.bits, u64::from(self.seeds), self.simple, at)
    }

    fn id_cursor(&self, at: u64) -> Option<ValueCursor> {
        let named = self.named.as_ref()?;
        Some(ValueCursor::new(
            named.spec,
            self.bits,
            named.ids_at,
            named.count,
            at,
        ))
    }

    /// Decodes only the optional `Named` layer header without decoding or unpacking inner lists.
    fn decode_named_only(bytes: &[u8]) -> Result<Option<Layer<'_>>, IndexError> {
        if bytes.is_empty() {
            return Ok(None);
        }
        let damaged = || IndexError::format("seeds locator bucket");
        let first = u32_at(bytes, 0).ok_or_else(damaged)?;
        if first & (SHARED_FLAG | LAYER_FLAG | REFS_FLAG) != (LAYER_FLAG | REFS_FLAG) {
            return Ok(None);
        }
        let seeds = first & !(LAYER_FLAG | REFS_FLAG);
        if seeds == 0 {
            return Err(damaged());
        }
        let (spec, spec_len) = ValueSpec::decode(bytes, LAYER_HEADER_BYTES).ok_or_else(damaged)?;
        let (id_spec, id_len) =
            ValueSpec::decode(bytes, LAYER_HEADER_BYTES + spec_len).ok_or_else(damaged)?;
        let start = (LAYER_HEADER_BYTES + spec_len + id_len) as u64;
        if start + u64::from(seeds).div_ceil(8) > bytes.len() as u64 {
            return Err(damaged());
        }
        let bits = &bytes[start as usize..];
        let simple = count_ones(bits, 0, u64::from(seeds));
        let simple_bits = spec.bit_len(simple).ok_or_else(damaged)?;
        let others = u64::from(seeds) - simple;
        let flags_at = u64::from(seeds) + simple_bits;
        if (flags_at + others).div_ceil(8) > bits.len() as u64 {
            return Err(damaged());
        }
        let count = count_ones(bits, flags_at, others);
        if count == 0 {
            return Err(damaged());
        }
        let id_bits = id_spec.bit_len(count).ok_or_else(damaged)?;
        let end = start + (flags_at + others + id_bits).div_ceil(8);
        if end > bytes.len() as u64 {
            return Err(damaged());
        }
        Ok(Some(Layer {
            bits,
            seeds,
            simple,
            spec,
            named: Some(Named {
                count,
                flags_at,
                ids_at: flags_at + others,
                spec: id_spec,
            }),
        }))
    }

    /// The bin of the simple seed at `index` among the simple seeds.
    #[inline(always)]
    fn value(&self, index: u64) -> u32 {
        self.spec
            .get(self.bits, u64::from(self.seeds), self.simple, index)
    }
}

/// Unwrapped locator bucket bytes ready for a single final decode without re-inflating zstd or
/// re-scanning packed varints.
pub(crate) struct PreparedBucket {
    plain: Vec<u8>,
}

impl PreparedBucket {
    /// Decodes the already-unwrapped bucket once with `source`.
    pub(crate) fn decode_with<'a>(
        &'a self,
        source: Option<&'a dyn PostingSource>,
    ) -> Result<LocatorBucket<'a>, IndexError> {
        Ok(LocatorBucket::decode(&self.plain)?.with_source(source))
    }

    /// Releases the unwrapped bucket buffer once visited.
    pub(crate) fn release(&mut self) {
        self.plain = Vec::new();
    }
}

/// Where the lists of one seed of a shared bucket start.
#[derive(Clone, Copy, Debug)]
struct SeedLists {
    place: u32,
    first_pair: u64,
    last_pair: u64,
    /// Shared pairs before the seed.
    shared_before: u64,
    /// The first stored list of the seed and its first value.
    list: u64,
    value: u64,
}

/// A forward cursor over the seeds of a layered bucket whose other seeds may name postings: the
/// next place, and the simple, other and named seeds before it.
#[derive(Clone, Copy, Debug, Default)]
struct PassCursor {
    place: u32,
    simple: u64,
    others: u64,
    named: u64,
}

/// A forward cursor over the pairs and stored lists of one seed of a shared bucket.
struct ListCursor {
    /// The next pair whose list is not yet accounted for.
    pair: u64,
    /// First value of the next stored list, and stored lists to skip before it.
    value: u64,
    pending: u64,
    /// The list of the last fresh pair (runs) or of the seed (modal).
    last: Option<Range<u64>>,
}

impl<'a> LocatorBucket<'a> {
    /// Decodes a bucket and lends it to `visit`. A wrapped bucket inflates into this thread's
    /// spare packed buffers, so its lookups allocate nothing once those have grown.
    #[cfg(test)]
    pub(crate) fn lend<R>(
        bytes: &[u8],
        visit: impl FnOnce(LocatorBucket<'_>) -> Result<R, IndexError>,
    ) -> Result<R, IndexError> {
        Self::lend_with(bytes, None, visit)
    }

    /// `lend`, with the posting table `source` that the ids of a layered bucket name.
    pub(crate) fn lend_with<R>(
        bytes: &[u8],
        source: Option<&dyn PostingSource>,
        visit: impl FnOnce(LocatorBucket<'_>) -> Result<R, IndexError>,
    ) -> Result<R, IndexError> {
        if !is_wrapped(bytes) {
            return visit(LocatorBucket::decode(bytes)?.with_source(source));
        }
        let mut spare = SPARE.with_borrow_mut(std::mem::take);
        inflate(bytes, &mut spare.stream)
            .ok_or_else(|| IndexError::format("seeds locator bucket"))?;
        visit(LocatorBucket::decode(&spare.stream)?.with_source(source))
    }

    /// Unwraps `bytes` once (if wrapped), reads only the optional `Named` layer header to collect
    /// requested posting ids into `ids` (skipping inner packed decode), and returns the unwrapped
    /// buffer for a single later decode.
    pub(crate) fn prepare_named(
        bytes: &[u8],
        places: Option<&[(u32, u32)]>,
        bucket_id: u32,
        ids: &mut Vec<u32>,
    ) -> Result<PreparedBucket, IndexError> {
        let plain = if is_wrapped(bytes) {
            let mut inflated = Vec::new();
            inflate(bytes, &mut inflated)
                .ok_or_else(|| IndexError::format("seeds locator bucket"))?;
            inflated
        } else {
            bytes.to_vec()
        };
        if let Some(layer) = Layer::decode_named_only(&plain)? {
            match places {
                None => {
                    if let Some(named) = &layer.named {
                        let mut id_cur = layer.id_cursor(0).expect("named cursor");
                        for _ in 0..named.count {
                            ids.push(id_cur.next(layer.bits));
                        }
                    }
                }
                Some(places) => {
                    let from = places.partition_point(|&(wanted, _)| wanted < bucket_id);
                    let wanted = places[from..]
                        .iter()
                        .take_while(|&&(of, _)| of == bucket_id);
                    for &(_, place) in wanted {
                        if let Some(Layered::Named(index)) = layer.locate(place) {
                            ids.push(layer.id(index));
                        }
                    }
                }
            }
        }
        Ok(PreparedBucket { plain })
    }

    /// Appends the posting ids that the seeds of this bucket name, in seed order.
    #[cfg(test)]
    pub(crate) fn named_ids(&self, ids: &mut Vec<u32>) {
        if let Some(layer) = &self.layer
            && let Some(named) = &layer.named
        {
            ids.extend((0..named.count).map(|index| layer.id(index)));
        }
    }

    /// The encoding of this bucket, for tests: named, layered, packed, modal, runs or raw.
    #[cfg(test)]
    pub(crate) fn encoding(&self) -> &'static str {
        match (&self.layer, self.lists) {
            (Some(layer), _) if layer.named.is_some() => "named",
            (Some(_), _) => "layered",
            (None, Lists::Packed) => "packed",
            (None, Lists::Modal) => "modal",
            (None, Lists::Runs) => "runs",
            (None, Lists::Raw) => "raw",
        }
    }

    /// This bucket, reading the postings that its ids name from `source`.
    pub(crate) fn with_source(mut self, source: Option<&'a dyn PostingSource>) -> Self {
        self.source = source;
        self
    }

    /// Checks the header and size of a plain bucket; empty bytes are an empty bucket.
    pub(crate) fn decode(bytes: &'a [u8]) -> Result<Self, IndexError> {
        if bytes.is_empty() {
            return Ok(Self {
                bits: bytes,
                pairs: 0,
                locations: 0,
                spec: ValueSpec::default(),
                lists: Lists::Raw,
                ends_at: 0,
                values_at: 0,
                packed: PackedLists::default(),
                layer: None,
                source: None,
                named: RefCell::default(),
                named_at: u64::MAX,
            });
        }
        let damaged = || IndexError::format("seeds locator bucket");
        let first = u32_at(bytes, 0).ok_or_else(damaged)?;
        if first & (SHARED_FLAG | LAYER_FLAG) == LAYER_FLAG {
            return Self::layered(bytes, first & !LAYER_FLAG);
        }
        Self::plain(bytes, first)
    }

    /// Checks the header and size of a layered bucket of `seeds` seeds, and the flag `REFS_FLAG`
    /// when its other seeds may name postings, and of the plain bucket of the other seeds that do
    /// not, which must hold exactly those.
    fn layered(bytes: &'a [u8], word: u32) -> Result<Self, IndexError> {
        let damaged = || IndexError::format("seeds locator bucket");
        let (seeds, refs) = (word & !REFS_FLAG, word & REFS_FLAG != 0);
        if seeds == 0 {
            return Err(damaged());
        }
        let (spec, spec_len) = ValueSpec::decode(bytes, LAYER_HEADER_BYTES).ok_or_else(damaged)?;
        let (id_spec, id_len) = if refs {
            ValueSpec::decode(bytes, LAYER_HEADER_BYTES + spec_len).ok_or_else(damaged)?
        } else {
            (ValueSpec::default(), 0)
        };
        let start = (LAYER_HEADER_BYTES + spec_len + id_len) as u64;
        let flags_end = start + u64::from(seeds).div_ceil(8);
        if flags_end > bytes.len() as u64 {
            return Err(damaged());
        }
        let bits = &bytes[start as usize..];
        let simple = count_ones(bits, 0, u64::from(seeds));
        let simple_bits = spec.bit_len(simple).ok_or_else(damaged)?;
        let others = u64::from(seeds) - simple;
        let mut end = u64::from(seeds) + simple_bits;
        let mut named = None;
        let mut plain_others = others;
        if refs {
            let flags_at = end;
            if (flags_at + others).div_ceil(8) > bits.len() as u64 {
                return Err(damaged());
            }
            let count = count_ones(bits, flags_at, others);
            if count == 0 {
                return Err(damaged());
            }
            let id_bits = id_spec.bit_len(count).ok_or_else(damaged)?;
            plain_others = others - count;
            end = flags_at + others + id_bits;
            named = Some(Named {
                count,
                flags_at,
                ids_at: flags_at + others,
                spec: id_spec,
            });
        }
        let end = start + end.div_ceil(8);
        let inner = bytes.get(end as usize..).ok_or_else(damaged)?;
        let others = plain_others;
        let mut bucket = match inner.is_empty() {
            true => Self::decode(inner)?,
            false => {
                let first = u32_at(inner, 0).ok_or_else(damaged)?;
                if first & (SHARED_FLAG | LAYER_FLAG) == LAYER_FLAG {
                    return Err(damaged());
                }
                Self::plain(inner, first)?
            }
        };
        // Only a whole walk counts the other seeds; lookups check their own places.
        if (others == 0) != inner.is_empty() {
            return Err(damaged());
        }
        bucket.layer = Some(Layer {
            bits,
            seeds,
            simple,
            spec,
            named,
        });
        if refs {
            bucket.named_at = bucket.locations + simple;
        }
        Ok(bucket)
    }

    /// Checks the header and size of a raw, runs, modal or packed bucket with this first word.
    fn plain(bytes: &'a [u8], first: u32) -> Result<Self, IndexError> {
        let damaged = || IndexError::format("seeds locator bucket");
        let modes = (first & SHARED_FLAG, first & MODAL_FLAG, first & PACKED_FLAG);
        let (lists, header) = match modes {
            (0, _, _) => (Lists::Raw, LOCATOR_HEADER_BYTES),
            (_, 0, 0) => (Lists::Runs, SHARED_HEADER_BYTES),
            (_, _, 0) => (Lists::Modal, SHARED_HEADER_BYTES),
            (_, 0, _) => return Err(damaged()),
            _ => return Self::unpack(bytes, first & !(SHARED_FLAG | MODAL_FLAG | PACKED_FLAG)),
        };
        let pairs = u64::from(match lists {
            Lists::Raw => first,
            _ => first & !(SHARED_FLAG | MODAL_FLAG),
        });
        let stored = match lists {
            Lists::Raw => pairs,
            _ => u64::from(u32_at(bytes, 4).ok_or_else(damaged)?),
        };
        let locations = u64::from(u32_at(bytes, header - 4).ok_or_else(damaged)?);
        let (spec, spec_len) = ValueSpec::decode(bytes, header).ok_or_else(damaged)?;
        let val_bits = spec.bit_len(locations).ok_or_else(damaged)?;
        let ends_at = if lists == Lists::Raw {
            pairs
        } else {
            2 * pairs
        };
        let bits = ends_at + locations + val_bits;
        let bits_start = header + spec_len;
        let expected = bits_start as u64 + bits.div_ceil(8);
        if stored > pairs
            || stored > locations
            || (pairs > locations && lists == Lists::Raw)
            || expected != bytes.len() as u64
        {
            return Err(damaged());
        }
        Ok(Self {
            bits: &bytes[bits_start..],
            pairs,
            locations,
            spec,
            lists,
            ends_at,
            values_at: ends_at + locations,
            packed: PackedLists::default(),
            layer: None,
            source: None,
            named: RefCell::default(),
            named_at: u64::MAX,
        })
    }

    /// Decompresses a packed bucket of `pairs` pairs and finds where the lists of each seed start.
    fn unpack(bytes: &'a [u8], pairs: u32) -> Result<Self, IndexError> {
        let damaged = || IndexError::format("seeds locator bucket");
        let word = |at: usize| {
            u32_at(bytes, at)
                .map(|word| word as usize)
                .ok_or_else(damaged)
        };
        let (values, seeds, stream) = (word(4)?, word(8)?, word(12)?);
        let pairs = pairs as usize;
        // Each count and value takes one to five bytes; the page checksums catch other damage.
        let least = seeds + pairs + values;
        if pairs > values || seeds > pairs || stream < least || stream > 5 * least {
            return Err(damaged());
        }
        let compressed = bytes.get(PACKED_HEADER_BYTES..).ok_or_else(damaged)?;
        let packed =
            PackedLists::unpack(compressed, stream, (seeds, pairs, values)).ok_or_else(damaged)?;
        Ok(Self {
            bits: &[],
            pairs: pairs as u64,
            locations: values as u64,
            spec: ValueSpec::default(),
            lists: Lists::Packed,
            ends_at: 0,
            values_at: 0,
            packed,
            layer: None,
            source: None,
            named: RefCell::default(),
            named_at: u64::MAX,
        })
    }

    /// The seed location value at `index` of a range that this view gave; of a packed bucket,
    /// of the seed it gave a range of last. The bins of simple seeds follow the stored values.
    #[inline]
    pub(crate) fn location_at(&self, index: u64) -> u32 {
        if index >= self.locations {
            if index >= self.named_at {
                let named = self.named.borrow();
                let values = named.posting().values;
                return values
                    .get((index - self.named_at) as usize)
                    .copied()
                    .unwrap_or(0);
            }
            let simple = index - self.locations;
            return self.layer.as_ref().map_or(0, |layer| layer.value(simple));
        }
        match self.lists {
            Lists::Packed => self.packed.value(index),
            _ => self.stored_at(index),
        }
    }

    /// The stored value at `index`.
    #[inline]
    fn stored_at(&self, index: u64) -> u32 {
        self.spec
            .get(self.bits, self.values_at, self.locations, index)
    }

    /// Appends the seed location values of the seed at `place` in the entry at `rank` of its
    /// color set, or fails when the bucket holds no such pair.
    #[cfg(test)]
    pub fn locations(&self, place: u32, rank: u32, out: &mut Vec<u32>) -> Result<(), IndexError> {
        if self.layer.is_none() {
            return self.plain_locations(place, rank, out);
        }
        self.location_ranges(place, [rank], |_, range| {
            out.extend(range.map(|index| self.location_at(index)));
        })
    }

    /// `locations` of a plain bucket.
    #[cfg(test)]
    fn plain_locations(&self, place: u32, rank: u32, out: &mut Vec<u32>) -> Result<(), IndexError> {
        let missing = || IndexError::format("seeds locator bucket misses a seed location");
        if self.lists == Lists::Packed {
            let range = self.packed.range(place, rank).ok_or_else(missing)?;
            out.extend(range.map(|index| self.location_at(index)));
            return Ok(());
        }
        if self.lists != Lists::Raw {
            // A sequential walk, apart from the cursor that `location_ranges` uses.
            let mut found = false;
            self.walk(self.seek(None, 0)?, None, |at, at_rank, values, _| {
                if (at, at_rank) == (place, rank) {
                    out.extend_from_slice(values);
                    found = true;
                }
                Ok(())
            })?;
            return found.then_some(()).ok_or_else(missing);
        }
        let first_pair = match place.checked_sub(1) {
            None => 0,
            Some(before) => {
                select(self.bits, 0, self.pairs, u64::from(before), true).ok_or_else(missing)? + 1
            }
        };
        let pair = first_pair + u64::from(rank);
        let seed_end =
            select(self.bits, 0, self.pairs, u64::from(place), true).ok_or_else(missing)?;
        if pair > seed_end {
            return Err(missing());
        }
        let flags = self.ends_at;
        let first = match pair.checked_sub(1) {
            None => 0,
            Some(before) => {
                select(self.bits, flags, self.locations, before, true).ok_or_else(missing)? + 1
            }
        };
        let last = select(self.bits, flags, self.locations, pair, true).ok_or_else(missing)?;
        for index in first..=last {
            out.push(self.location_at(index));
        }
        Ok(())
    }

    /// Calls `visit(rank, values)` with the location values, read into `values`, of the seed at
    /// `place` in the entry at each of `ranks` (ascending) of its color set. One cursor over its
    /// pairs scans the flags before them once. Fails when the bucket holds no such pair.
    pub fn seed_locations(
        &self,
        place: u32,
        ranks: impl IntoIterator<Item = u32>,
        values: &mut Vec<u32>,
        mut visit: impl FnMut(u32, &[u32]),
    ) -> Result<(), IndexError> {
        self.location_ranges(place, ranks, |rank, range| {
            values.clear();
            values.extend(range.map(|index| self.location_at(index)));
            visit(rank, values);
        })
    }

    /// Calls `visit(rank, range)` with the stored values of the pair of the seed at `place` and
    /// the entry at each of `ranks` (ascending): `location_at` reads them. Equal lists of a
    /// shared bucket give the same range.
    pub(crate) fn location_ranges(
        &self,
        place: u32,
        ranks: impl IntoIterator<Item = u32>,
        mut visit: impl FnMut(u32, std::ops::Range<u64>),
    ) -> Result<(), IndexError> {
        let Some(layer) = &self.layer else {
            return self.pair_ranges(place, ranks, visit);
        };
        let missing = || IndexError::format("seeds locator bucket misses a seed location");
        match layer.locate(place).ok_or_else(missing)? {
            Layered::Other(other) => self.pair_ranges(other, ranks, visit),
            Layered::Named(index) => {
                self.resolve(layer.id(index))?;
                let named = self.named.borrow();
                let bounds = named.posting().bounds;
                let mut next = 0;
                for rank in ranks {
                    let at = rank as usize;
                    let (Some(&first), Some(&end)) = (bounds.get(at), bounds.get(at + 1)) else {
                        return Err(missing());
                    };
                    if rank < next {
                        return Err(missing());
                    }
                    visit(
                        rank,
                        self.named_at + u64::from(first)..self.named_at + u64::from(end),
                    );
                    next = rank + 1;
                }
                Ok(())
            }
            Layered::Simple(index) => {
                let at = self.locations + index;
                for (count, rank) in ranks.into_iter().enumerate() {
                    if rank != 0 || count > 0 {
                        return Err(missing());
                    }
                    visit(0, at..at + 1);
                }
                Ok(())
            }
        }
    }

    /// Decodes the posting `id` from the table into the named buffers, unless it is the one
    /// decoded last.
    fn resolve(&self, id: u32) -> Result<(), IndexError> {
        let mut named = self.named.borrow_mut();
        if named.id == Some(id) {
            return Ok(());
        }
        named.id = None;
        let damaged = || IndexError::format("seeds locator postings");
        let source = self.source.ok_or_else(damaged)?;
        let NamedPosting {
            lent,
            bounds,
            values,
            ..
        } = &mut *named;
        bounds.clear();
        values.clear();
        *lent = source.posting(id, &mut |posting| {
            let (Some(&first), Some(&end)) = (posting.bounds.first(), posting.bounds.last()) else {
                return;
            };
            bounds.extend(posting.bounds.iter().map(|&bound| bound - first));
            values.extend_from_slice(&posting.values[first as usize..end as usize]);
        })?;
        let posting = named.posting();
        let sound = posting.bounds.len() >= 2 && posting.bounds[0] == 0;
        if !sound || posting.values.len() < posting.bounds[posting.bounds.len() - 1] as usize {
            return Err(damaged());
        }
        named.id = Some(id);
        Ok(())
    }

    /// `location_ranges` of a plain bucket.
    fn pair_ranges(
        &self,
        place: u32,
        ranks: impl IntoIterator<Item = u32>,
        mut visit: impl FnMut(u32, std::ops::Range<u64>),
    ) -> Result<(), IndexError> {
        let missing = || IndexError::format("seeds locator bucket misses a seed location");
        if self.lists == Lists::Packed {
            let mut next = 0;
            for rank in ranks {
                let range = (rank >= next).then(|| self.packed.range(place, rank));
                visit(rank, range.flatten().ok_or_else(missing)?);
                next = rank + 1;
            }
            return Ok(());
        }
        if self.lists != Lists::Raw {
            let seed = self.seek(None, place)?;
            let mut cursor = self.cursor(&seed)?;
            for rank in ranks {
                let wanted = seed.first_pair + u64::from(rank);
                if wanted > seed.last_pair || wanted < cursor.pair {
                    return Err(missing());
                }
                visit(rank, self.range_of(&mut cursor, wanted)?);
            }
            return Ok(());
        }
        let first_pair = match place.checked_sub(1) {
            None => 0,
            Some(before) => {
                select(self.bits, 0, self.pairs, u64::from(before), true).ok_or_else(missing)? + 1
            }
        };
        let rest = self.pairs.checked_sub(first_pair).ok_or_else(missing)?;
        let seed_end =
            first_pair + select(self.bits, first_pair, rest, 0, true).ok_or_else(missing)?;
        let flags = self.ends_at;
        // The next pair and where its seed locations start.
        let (mut pair, mut first) = match first_pair.checked_sub(1) {
            None => (0, 0),
            Some(before) => {
                let end = select(self.bits, flags, self.locations, before, true);
                (first_pair, end.ok_or_else(missing)? + 1)
            }
        };
        // The offset of the end of the pair `skip` pairs after the next one.
        let end_after = |first: u64, skip: u64| {
            let rest = self.locations.saturating_sub(first);
            Some(first + select(self.bits, flags + first, rest, skip, true)?)
        };
        for rank in ranks {
            let wanted = first_pair + u64::from(rank);
            if wanted > seed_end || wanted < pair {
                return Err(missing());
            }
            if wanted > pair {
                first = end_after(first, wanted - pair - 1).ok_or_else(missing)? + 1;
            }
            let last = end_after(first, 0).ok_or_else(missing)?;
            visit(rank, first..last + 1);
            (pair, first) = (wanted + 1, last + 1);
        }
        Ok(())
    }

    /// Calls `visit(place, rank, location value)` for every seed location in stored order, and
    /// stops at the first error.
    pub fn for_each(
        &self,
        mut visit: impl FnMut(u32, u32, u32) -> Result<(), IndexError>,
    ) -> Result<(), IndexError> {
        let Some(layer) = &self.layer else {
            return self.each_value(visit);
        };
        if layer.named.is_some() {
            return self.each_named(layer, visit);
        }
        let damaged = || IndexError::format("seeds locator bucket");
        let mut next_place = 0u32;
        let mut simple = layer.value_cursor(0);
        // The other seed visited last and its place.
        let mut current: Option<(u32, u32)> = None;
        self.each_value(|other, rank, value| {
            let place = match current {
                Some((at, place)) if at == other => place,
                _ => {
                    if other != current.map_or(0, |(at, _)| at + 1) {
                        return Err(damaged());
                    }
                    let place = layer
                        .pass(&mut next_place, &mut simple, &mut visit)?
                        .ok_or_else(damaged)?;
                    current = Some((other, place));
                    place
                }
            };
            visit(place, rank, value)
        })?;
        match layer.pass(&mut next_place, &mut simple, &mut visit)? {
            Some(_) => Err(damaged()),
            None => Ok(()),
        }
    }

    /// `for_each` of a layered bucket whose other seeds may name postings.
    fn each_named(
        &self,
        layer: &Layer<'_>,
        mut visit: impl FnMut(u32, u32, u32) -> Result<(), IndexError>,
    ) -> Result<(), IndexError> {
        let damaged = || IndexError::format("seeds locator bucket");
        let mut cursor = PassCursor::default();
        let mut simple = layer.value_cursor(0);
        let mut id_cur = layer.id_cursor(0).ok_or_else(damaged)?;
        // The plain seed visited last and its place.
        let mut current: Option<(u32, u32)> = None;
        self.each_value(|plain, rank, value| {
            let place = match current {
                Some((at, place)) if at == plain => place,
                _ => {
                    if plain != current.map_or(0, |(at, _)| at + 1) {
                        return Err(damaged());
                    }
                    let place = (self.pass_named(
                        layer,
                        &mut cursor,
                        (&mut simple, &mut id_cur),
                        &mut visit,
                    )?)
                    .ok_or_else(damaged)?;
                    current = Some((plain, place));
                    place
                }
            };
            visit(place, rank, value)
        })?;
        match self.pass_named(layer, &mut cursor, (&mut simple, &mut id_cur), &mut visit)? {
            Some(_) => Err(damaged()),
            None => Ok(()),
        }
    }

    /// Visits the simple and the named seeds from the cursor on, up to the next plain seed, and
    /// gives its place; `None` after the last seed.
    fn pass_named(
        &self,
        layer: &Layer<'_>,
        cursor: &mut PassCursor,
        (simple, id_cur): (&mut ValueCursor, &mut ValueCursor),
        visit: &mut impl FnMut(u32, u32, u32) -> Result<(), IndexError>,
    ) -> Result<Option<u32>, IndexError> {
        let damaged = || IndexError::format("seeds locator bucket");
        let named = layer.named.as_ref().ok_or_else(damaged)?;
        while cursor.place < layer.seeds {
            let place = cursor.place;
            cursor.place += 1;
            if layer.is_simple(place) {
                visit(place, 0, simple.next(layer.bits))?;
                cursor.simple += 1;
                continue;
            }
            let other = cursor.others;
            cursor.others += 1;
            if read_bits(layer.bits, named.flags_at + other, 1) == 0 {
                return Ok(Some(place));
            }
            self.resolve(id_cur.next(layer.bits))?;
            cursor.named += 1;
            let named = self.named.borrow();
            let posting = named.posting();
            for (rank, pair) in posting.bounds.windows(2).enumerate() {
                for &value in &posting.values[pair[0] as usize..pair[1] as usize] {
                    visit(place, rank as u32, value)?;
                }
            }
        }
        Ok(None)
    }

    /// The seeds before `place` of a layered bucket whose other seeds may name postings: simple,
    /// other, and named seeds.
    fn named_before(&self, layer: &Layer<'_>, named: &Named, place: u32) -> PassCursor {
        let simple = count_ones(layer.bits, 0, u64::from(place));
        let others = u64::from(place) - simple;
        PassCursor {
            place,
            simple,
            others,
            named: count_ones(layer.bits, named.flags_at, others),
        }
    }

    /// Appends the lists of the named posting `id` as `decode_all_range` does.
    fn push_named(
        &self,
        id: u32,
        out_pair_offsets: &mut Vec<usize>,
        out_values: &mut Vec<u32>,
    ) -> Result<u32, IndexError> {
        self.resolve(id)?;
        let named = self.named.borrow();
        let posting = named.posting();
        for pair in posting.bounds.windows(2) {
            out_values.extend_from_slice(&posting.values[pair[0] as usize..pair[1] as usize]);
            out_pair_offsets.push(out_values.len());
        }
        Ok(posting.bounds.len() as u32 - 1)
    }

    /// `decode_all_range` of a layered bucket whose other seeds may name postings: the plain
    /// seeds decode at once, then all seeds join in place order.
    fn decode_named_range(
        &self,
        layer: &Layer<'_>,
        (place_start, place_end): (u32, u32),
        out_seed_pairs: &mut Vec<u32>,
        out_pair_offsets: &mut Vec<usize>,
        out_values: &mut Vec<u32>,
    ) -> Result<(), IndexError> {
        let missing = || IndexError::format("seeds locator bucket misses a seed location");
        let named = layer.named.as_ref().ok_or_else(missing)?;
        if place_start >= place_end {
            return Ok(());
        }
        if place_end > layer.seeds {
            return Err(missing());
        }
        let mut cursor = self.named_before(layer, named, place_start);
        let end = self.named_before(layer, named, place_end);
        let plain = |cursor: &PassCursor| (cursor.others - cursor.named) as u32;
        NAMED_SCRATCH.with_borrow_mut(|(pairs, offsets, values)| {
            pairs.clear();
            offsets.clear();
            values.clear();
            self.decode_range(plain(&cursor), plain(&end), pairs, offsets, values)?;
            let mut simple_cur = layer.value_cursor(cursor.simple);
            let mut id_cur = layer.id_cursor(cursor.named).ok_or_else(missing)?;
            let (mut seed, mut pair, mut value) = (0usize, 0usize, 0usize);
            for place in place_start..place_end {
                if layer.is_simple(place) {
                    out_values.push(simple_cur.next(layer.bits));
                    out_pair_offsets.push(out_values.len());
                    out_seed_pairs.push(1);
                    continue;
                }
                let other = cursor.others;
                cursor.others += 1;
                if read_bits(layer.bits, named.flags_at + other, 1) == 1 {
                    let id = id_cur.next(layer.bits);
                    out_seed_pairs.push(self.push_named(id, out_pair_offsets, out_values)?);
                    continue;
                }
                let count = *pairs.get(seed).ok_or_else(missing)?;
                seed += 1;
                for _ in 0..count {
                    let next = *offsets.get(pair).ok_or_else(missing)?;
                    out_values.extend_from_slice(values.get(value..next).ok_or_else(missing)?);
                    out_pair_offsets.push(out_values.len());
                    (pair, value) = (pair + 1, next);
                }
                out_seed_pairs.push(count);
            }
            if pairs.capacity() > 64 << 10 {
                pairs.shrink_to(16 << 10);
            }
            if offsets.capacity() > 64 << 10 {
                offsets.shrink_to(16 << 10);
            }
            if values.capacity() > 256 << 10 {
                values.shrink_to(64 << 10);
            }
            Ok(())
        })
    }

    /// `decode_selected_cursor` of a layered bucket whose other seeds may name postings: the
    /// kept pairs of the plain seeds decode at once, then all join in item order.
    fn decode_named_selected(
        &self,
        layer: &Layer<'_>,
        items: &[(u32, usize, usize)],
        kept_ranks: &[u32],
        out_pair_offsets: &mut Vec<usize>,
        out_values: &mut Vec<u32>,
    ) -> Result<(), IndexError> {
        let missing = || IndexError::format("seeds locator bucket misses a seed location");
        let named = layer.named.as_ref().ok_or_else(missing)?;
        let mut kinds = Vec::with_capacity(items.len());
        let mut plain_items = Vec::new();
        let mut cursor = PassCursor::default();
        for (at, &(place, start, end)) in items.iter().enumerate() {
            if at > 0 && place <= items[at - 1].0 || place >= layer.seeds {
                return Err(missing());
            }
            let skipped = u64::from(place - cursor.place);
            let simple = count_ones(layer.bits, u64::from(cursor.place), skipped);
            let others = skipped - simple;
            cursor.named += count_ones(layer.bits, named.flags_at + cursor.others, others);
            (cursor.place, cursor.simple, cursor.others) =
                (place, cursor.simple + simple, cursor.others + others);
            kinds.push(if layer.is_simple(place) {
                Layered::Simple(cursor.simple)
            } else if read_bits(layer.bits, named.flags_at + cursor.others, 1) == 1 {
                Layered::Named(cursor.named)
            } else {
                let plain = (cursor.others - cursor.named) as u32;
                plain_items.push((plain, start, end));
                Layered::Other(plain)
            });
        }
        let (mut offsets, mut values) = (Vec::new(), Vec::new());
        self.decode_selected(&plain_items, kept_ranks, &mut offsets, &mut values)?;
        let (mut pair, mut value) = (0usize, 0usize);
        for (kind, &(_, start, end)) in kinds.into_iter().zip(items) {
            let ranks = kept_ranks.get(start..end).ok_or_else(missing)?;
            match kind {
                Layered::Simple(index) => match ranks {
                    [] => {}
                    [0] => {
                        out_values.push(layer.value(index));
                        out_pair_offsets.push(out_values.len());
                    }
                    _ => return Err(missing()),
                },
                Layered::Named(index) => {
                    self.resolve(layer.id(index))?;
                    let named = self.named.borrow();
                    let posting = named.posting();
                    let mut next = 0;
                    for &rank in ranks {
                        let at = rank as usize;
                        let (Some(&first), Some(&last)) =
                            (posting.bounds.get(at), posting.bounds.get(at + 1))
                        else {
                            return Err(missing());
                        };
                        if rank < next {
                            return Err(missing());
                        }
                        out_values
                            .extend_from_slice(&posting.values[first as usize..last as usize]);
                        out_pair_offsets.push(out_values.len());
                        next = rank + 1;
                    }
                }
                Layered::Other(_) => {
                    for _ in ranks {
                        let next = *offsets.get(pair).ok_or_else(missing)?;
                        out_values.extend_from_slice(values.get(value..next).ok_or_else(missing)?);
                        out_pair_offsets.push(out_values.len());
                        (pair, value) = (pair + 1, next);
                    }
                }
            }
        }
        Ok(())
    }

    /// `for_each` of a plain bucket.
    fn each_value(
        &self,
        mut visit: impl FnMut(u32, u32, u32) -> Result<(), IndexError>,
    ) -> Result<(), IndexError> {
        if self.lists == Lists::Packed {
            let damaged = || IndexError::format("seeds locator bucket");
            for place in 0..self.packed.seeds() as u32 {
                self.packed.decode(place).ok_or_else(damaged)?;
                let seed = self.packed.seed.borrow();
                for (rank, pair) in seed.pairs.windows(2).enumerate() {
                    let first = (pair[0] - seed.pairs[0]) as usize;
                    let end = (pair[1] - seed.pairs[0]) as usize;
                    for &value in &seed.values[first..end] {
                        visit(place, rank as u32, value)?;
                    }
                }
            }
            return Ok(());
        }
        if self.lists != Lists::Raw && self.pairs > 0 {
            return self.walk(self.seek(None, 0)?, None, |place, rank, values, _| {
                for &value in values {
                    visit(place, rank, value)?;
                }
                Ok(())
            });
        }
        let (mut place, mut rank) = (0u32, 0u32);
        let mut pair = 0u64;
        let mut cursor = ValueCursor::new(self.spec, self.bits, self.values_at, self.locations, 0);
        for index in 0..self.locations {
            let value = cursor.next(self.bits);
            visit(place, rank, value)?;
            if read_bits(self.bits, self.pairs + index, 1) == 1 {
                if read_bits(self.bits, pair, 1) == 1 {
                    place += 1;
                    rank = 0;
                } else {
                    rank += 1;
                }
                pair += 1;
            }
        }
        Ok(())
    }

    /// Appends pair counts, cumulative location offsets and values for the requested seed range.
    /// Each flag and location stream advances from the first selected seed.
    pub(crate) fn decode_all_range(
        &self,
        place_start: u32,
        place_end: u32,
        out_seed_pairs: &mut Vec<u32>,
        out_pair_offsets: &mut Vec<usize>,
        out_values: &mut Vec<u32>,
    ) -> Result<(), IndexError> {
        let Some(layer) = &self.layer else {
            let outputs = (out_seed_pairs, out_pair_offsets, out_values);
            return self.decode_range(place_start, place_end, outputs.0, outputs.1, outputs.2);
        };
        if layer.named.is_some() {
            let places = (place_start, place_end);
            let outputs = (out_seed_pairs, out_pair_offsets, out_values);
            return self.decode_named_range(layer, places, outputs.0, outputs.1, outputs.2);
        }
        let missing = || IndexError::format("seeds locator bucket misses a seed location");
        if place_start >= place_end {
            return Ok(());
        }
        if place_end > layer.seeds {
            return Err(missing());
        }
        let first = count_ones(layer.bits, 0, u64::from(place_start));
        let last = count_ones(layer.bits, 0, u64::from(place_end));
        let ends = (
            out_seed_pairs.len(),
            out_pair_offsets.len(),
            out_values.len(),
        );
        let others = (place_start - first as u32, place_end - last as u32);
        self.decode_range(
            others.0,
            others.1,
            out_seed_pairs,
            out_pair_offsets,
            out_values,
        )?;
        // Spread runs of other seeds backward in place to make room for the simple ones.
        let mut shift = (last - first) as usize;
        out_seed_pairs.resize(out_seed_pairs.len() + shift, 0);
        out_pair_offsets.resize(out_pair_offsets.len() + shift, 0);
        out_values.resize(out_values.len() + shift, 0);
        let mut write = (
            out_seed_pairs.len(),
            out_pair_offsets.len(),
            out_values.len(),
        );
        let mut place = place_end;
        let mut simple_cur = layer.value_cursor(last);
        let mut flags = (u64::MAX, 0u64);
        let mut is_simple = |place: u32| {
            let word = u64::from(place) / 64;
            if flags.0 != word {
                flags = (word, read_word_padded(layer.bits, word as usize * 8));
            }
            flags.1 >> (place % 64) & 1 == 1
        };
        while shift > 0 && place > place_start {
            place -= 1;
            if is_simple(place) {
                shift -= 1;
                write = (write.0 - 1, write.1 - 1, write.2 - 1);
                out_seed_pairs[write.0] = 1;
                out_values[write.2] = simple_cur.prev(layer.bits);
                out_pair_offsets[write.1] = write.2 + 1;
                continue;
            }
            let mut run = 1;
            while place > place_start && !is_simple(place - 1) {
                (place, run) = (place - 1, run + 1);
            }
            let seeds = write.0 - shift - run..write.0 - shift;
            let pairs = out_seed_pairs[seeds.clone()].iter().sum::<u32>() as usize;
            let links = write.1 - shift - pairs..write.1 - shift;
            let start = match links.start > ends.1 {
                true => out_pair_offsets[links.start - 1],
                false => ends.2,
            };
            let values = start..write.2 - shift;
            shift_right(out_seed_pairs, seeds.clone(), shift, 0);
            shift_right(out_values, values.clone(), shift, 0);
            shift_right(out_pair_offsets, links.clone(), shift, shift);
            write = (
                seeds.start + shift,
                links.start + shift,
                values.start + shift,
            );
        }
        Ok(())
    }

    /// `decode_all_range` of a plain bucket.
    fn decode_range(
        &self,
        place_start: u32,
        place_end: u32,
        out_seed_pairs: &mut Vec<u32>,
        out_pair_offsets: &mut Vec<usize>,
        out_values: &mut Vec<u32>,
    ) -> Result<(), IndexError> {
        if place_start >= place_end {
            return Ok(());
        }
        if self.lists == Lists::Packed {
            let missing = || IndexError::format("seeds locator bucket misses a seed location");
            if place_end as usize > self.packed.seeds() {
                return Err(missing());
            }
            for place in place_start..place_end {
                self.packed.decode(place).ok_or_else(missing)?;
                let seed = self.packed.seed.borrow();
                out_seed_pairs.push(seed.pairs.len() as u32 - 1);
                for pair in seed.pairs.windows(2) {
                    let first = (pair[0] - seed.pairs[0]) as usize;
                    let end = (pair[1] - seed.pairs[0]) as usize;
                    out_values.extend_from_slice(&seed.values[first..end]);
                    out_pair_offsets.push(out_values.len());
                }
            }
            return Ok(());
        }
        if self.lists != Lists::Raw {
            let seed = self.seek(None, place_start)?;
            let mut pairs_in_seed = 0u32;
            return self.walk(seed, Some(place_end), |_, _, values, seed_end| {
                out_values.extend_from_slice(values);
                out_pair_offsets.push(out_values.len());
                pairs_in_seed += 1;
                if seed_end {
                    out_seed_pairs.push(std::mem::take(&mut pairs_in_seed));
                }
                Ok(())
            });
        }
        let missing = || IndexError::format("seeds locator bucket misses a seed location");
        let first_pair = match place_start.checked_sub(1) {
            None => 0,
            Some(before) => {
                select(self.bits, 0, self.pairs, u64::from(before), true).ok_or_else(missing)? + 1
            }
        };
        let first_location = match first_pair.checked_sub(1) {
            None => 0,
            Some(before) => {
                select(self.bits, self.pairs, self.locations, before, true).ok_or_else(missing)? + 1
            }
        };
        let mut pair = first_pair;
        let mut flag_bit = self.pairs + first_location;
        let flags_end = self.pairs + self.locations;
        let mut cursor = ValueCursor::new(
            self.spec,
            self.bits,
            self.values_at,
            self.locations,
            first_location,
        );
        for _ in place_start..place_end {
            let mut pairs_in_seed = 0u32;
            loop {
                if pair >= self.pairs {
                    return Err(missing());
                }
                pairs_in_seed += 1;
                loop {
                    if flag_bit >= flags_end {
                        return Err(missing());
                    }
                    out_values.push(cursor.next(self.bits));
                    let end_pair = read_bits(self.bits, flag_bit, 1) == 1;
                    flag_bit += 1;
                    if end_pair {
                        out_pair_offsets.push(out_values.len());
                        break;
                    }
                }
                let end_seed = read_bits(self.bits, pair, 1) == 1;
                pair += 1;
                if end_seed {
                    break;
                }
            }
            out_seed_pairs.push(pairs_in_seed);
        }
        Ok(())
    }

    /// Streams selected `(place, kept_ranks)` seeds (strictly ascending `place` and ascending
    /// `ranks` per seed) in a single `O(N)` forward cursor pass, appending kept pair locations to
    /// `out_values` and `out_pair_offsets`.
    pub(crate) fn decode_selected_cursor(
        &self,
        items: &[(u32, usize, usize)],
        kept_ranks: &[u32],
        out_pair_offsets: &mut Vec<usize>,
        out_values: &mut Vec<u32>,
    ) -> Result<(), IndexError> {
        let Some(layer) = &self.layer else {
            return self.decode_selected(items, kept_ranks, out_pair_offsets, out_values);
        };
        if layer.named.is_some() {
            let outputs = (out_pair_offsets, out_values);
            return self.decode_named_selected(layer, items, kept_ranks, outputs.0, outputs.1);
        }
        let missing = || IndexError::format("seeds locator bucket misses a seed location");
        let mut others = Vec::with_capacity(items.len());
        let (mut added, mut before) = (0usize, (0u32, 0u64));
        for (at, &(place, start, end)) in items.iter().enumerate() {
            if at > 0 && place <= items[at - 1].0 || place >= layer.seeds {
                return Err(missing());
            }
            before.1 += count_ones(layer.bits, u64::from(before.0), u64::from(place - before.0));
            before.0 = place;
            if !layer.is_simple(place) {
                others.push((place - before.1 as u32, start, end));
                continue;
            }
            match kept_ranks.get(start..end).ok_or_else(missing)? {
                [] => {}
                [0] => added += 1,
                _ => return Err(missing()),
            }
        }
        let ends = (out_pair_offsets.len(), out_values.len());
        self.decode_selected(&others, kept_ranks, out_pair_offsets, out_values)?;
        // Spread the pairs of other seeds backward in place to make room for the simple ones.
        let mut shift = added;
        out_pair_offsets.resize(out_pair_offsets.len() + shift, 0);
        out_values.resize(out_values.len() + shift, 0);
        let mut write = (out_pair_offsets.len(), out_values.len());
        for &(place, start, end) in items.iter().rev() {
            if shift == 0 {
                break;
            }
            before.1 -= count_ones(layer.bits, u64::from(place), u64::from(before.0 - place));
            before.0 = place;
            if layer.is_simple(place) {
                if start < end {
                    (shift, write) = (shift - 1, (write.0 - 1, write.1 - 1));
                    out_values[write.1] = layer.value(before.1);
                    out_pair_offsets[write.0] = write.1 + 1;
                }
                continue;
            }
            let links = write.0 - shift - (end - start)..write.0 - shift;
            let first = match links.start > ends.0 {
                true => out_pair_offsets[links.start - 1],
                false => ends.1,
            };
            let values = first..write.1 - shift;
            shift_right(out_values, values.clone(), shift, 0);
            shift_right(out_pair_offsets, links.clone(), shift, shift);
            write = (links.start + shift, values.start + shift);
        }
        Ok(())
    }

    /// `decode_selected_cursor` of a plain bucket.
    fn decode_selected(
        &self,
        items: &[(u32, usize, usize)],
        kept_ranks: &[u32],
        out_pair_offsets: &mut Vec<usize>,
        out_values: &mut Vec<u32>,
    ) -> Result<(), IndexError> {
        if items.is_empty() {
            return Ok(());
        }
        let missing = || IndexError::format("seeds locator bucket misses a seed location");
        if self.lists == Lists::Packed {
            let mut next = (0u32, 0u32);
            for &(place, r_start, r_end) in items {
                if place < next.0 {
                    return Err(missing());
                }
                next = (place.saturating_add(1), 0);
                for &rank in &kept_ranks[r_start..r_end] {
                    let range = (rank >= next.1).then(|| self.packed.range(place, rank));
                    let range = range.flatten().ok_or_else(missing)?;
                    out_values.extend(range.map(|index| self.location_at(index)));
                    out_pair_offsets.push(out_values.len());
                    next.1 = rank + 1;
                }
            }
            return Ok(());
        }
        if self.lists != Lists::Raw {
            let mut previous: Option<SeedLists> = None;
            for &(place, r_start, r_end) in items {
                let seed = self.seek(previous.as_ref(), place)?;
                let mut cursor = self.cursor(&seed)?;
                for &rank in &kept_ranks[r_start..r_end] {
                    let wanted = seed.first_pair + u64::from(rank);
                    if wanted > seed.last_pair || wanted < cursor.pair {
                        return Err(missing());
                    }
                    let range = self.range_of(&mut cursor, wanted)?;
                    out_values.extend(range.map(|index| self.location_at(index)));
                    out_pair_offsets.push(out_values.len());
                }
                previous = Some(seed);
            }
            return Ok(());
        }
        let flags = self.pairs;
        let mut cur_place = 0u32;
        let mut cur_pair = 0u64;
        let mut cur_loc = 0u64;
        for &(place, r_start, r_end) in items {
            if place > cur_place {
                let skip_seeds = u64::from(place - cur_place - 1);
                let rest_pairs = self.pairs.checked_sub(cur_pair).ok_or_else(missing)?;
                let seed_end_pair = cur_pair
                    + select(self.bits, cur_pair, rest_pairs, skip_seeds, true)
                        .ok_or_else(missing)?;
                let pairs_to_skip = seed_end_pair + 1 - cur_pair;
                let rest_locs = self.locations.checked_sub(cur_loc).ok_or_else(missing)?;
                cur_loc = cur_loc
                    + select(
                        self.bits,
                        flags + cur_loc,
                        rest_locs,
                        pairs_to_skip - 1,
                        true,
                    )
                    .ok_or_else(missing)?
                    + 1;
                cur_pair = seed_end_pair + 1;
            }
            let rest_pairs = self.pairs.checked_sub(cur_pair).ok_or_else(missing)?;
            let seed_end_pair =
                cur_pair + select(self.bits, cur_pair, rest_pairs, 0, true).ok_or_else(missing)?;
            let first_pair = cur_pair;
            let mut next_pair = first_pair;
            let mut next_loc = cur_loc;
            for &rank in &kept_ranks[r_start..r_end] {
                let wanted = first_pair + u64::from(rank);
                if wanted > seed_end_pair || wanted < next_pair {
                    return Err(missing());
                }
                if wanted > next_pair {
                    let skip = wanted - next_pair - 1;
                    let rest_locs = self.locations.checked_sub(next_loc).ok_or_else(missing)?;
                    next_loc = next_loc
                        + select(self.bits, flags + next_loc, rest_locs, skip, true)
                            .ok_or_else(missing)?
                        + 1;
                }
                let rest_locs = self.locations.checked_sub(next_loc).ok_or_else(missing)?;
                let last_loc = next_loc
                    + select(self.bits, flags + next_loc, rest_locs, 0, true)
                        .ok_or_else(missing)?;
                for index in next_loc..=last_loc {
                    out_values.push(self.location_at(index));
                }
                out_pair_offsets.push(out_values.len());
                next_pair = wanted + 1;
                next_loc = last_loc + 1;
            }
            // Advance cursor to the end of `place` so the next item stays strictly O(N).
            if next_pair <= seed_end_pair {
                let skip = seed_end_pair - next_pair;
                let rest_locs = self.locations.checked_sub(next_loc).ok_or_else(missing)?;
                cur_loc = next_loc
                    + select(self.bits, flags + next_loc, rest_locs, skip, true)
                        .ok_or_else(missing)?
                    + 1;
            } else {
                cur_loc = next_loc;
            }
            cur_pair = seed_end_pair + 1;
            cur_place = place + 1;
        }
        Ok(())
    }

    /// Where the lists of the seed at `place` of a shared bucket start, found from `from`, an
    /// earlier seed, when given, else from the first seed.
    fn seek(&self, from: Option<&SeedLists>, place: u32) -> Result<SeedLists, IndexError> {
        let missing = || IndexError::format("seeds locator bucket misses a seed location");
        let base = match from {
            Some(seed) if seed.place <= place => *seed,
            _ => SeedLists {
                place: 0,
                first_pair: 0,
                last_pair: 0,
                shared_before: 0,
                list: 0,
                value: 0,
            },
        };
        let rest = self
            .pairs
            .checked_sub(base.first_pair)
            .ok_or_else(missing)?;
        let first_pair = match place - base.place {
            0 => base.first_pair,
            skip => {
                let before = select(self.bits, base.first_pair, rest, u64::from(skip - 1), true);
                base.first_pair + before.ok_or_else(missing)? + 1
            }
        };
        let rest = self.pairs.checked_sub(first_pair).ok_or_else(missing)?;
        let last_pair =
            first_pair + select(self.bits, first_pair, rest, 0, true).ok_or_else(missing)?;
        let shares = self.pairs + base.first_pair;
        let shared_before =
            base.shared_before + count_ones(self.bits, shares, first_pair - base.first_pair);
        let fresh_before = first_pair - shared_before;
        let list = match self.lists {
            Lists::Modal => u64::from(place) + fresh_before,
            _ => fresh_before,
        };
        let value = match list - base.list {
            0 => base.value,
            skip => self.skip_lists(base.value, skip)?,
        };
        Ok(SeedLists {
            place,
            first_pair,
            last_pair,
            shared_before,
            list,
            value,
        })
    }

    /// The first value of the stored list `skip` lists after the one that starts at `value`.
    fn skip_lists(&self, value: u64, skip: u64) -> Result<u64, IndexError> {
        let missing = || IndexError::format("seeds locator bucket misses a seed location");
        let rest = self.locations.checked_sub(value).ok_or_else(missing)?;
        let end = select(self.bits, self.ends_at + value, rest, skip - 1, true);
        Ok(value + end.ok_or_else(missing)? + 1)
    }

    /// The values of the stored list that starts at `value`.
    fn list_at(&self, value: u64) -> Result<Range<u64>, IndexError> {
        let missing = || IndexError::format("seeds locator bucket misses a seed location");
        let rest = self.locations.checked_sub(value).ok_or_else(missing)?;
        let end = select(self.bits, self.ends_at + value, rest, 0, true).ok_or_else(missing)?;
        Ok(value..value + end + 1)
    }

    fn is_shared(&self, pair: u64) -> bool {
        read_bits(self.bits, self.pairs + pair, 1) == 1
    }

    /// A cursor at the first pair of `seed`; a modal seed's list is read at once.
    fn cursor(&self, seed: &SeedLists) -> Result<ListCursor, IndexError> {
        let mut cursor = ListCursor {
            pair: seed.first_pair,
            value: seed.value,
            pending: 0,
            last: None,
        };
        if self.lists == Lists::Modal {
            let modal = self.list_at(seed.value)?;
            cursor.value = modal.end;
            cursor.last = Some(modal);
        }
        Ok(cursor)
    }

    /// The values of pair `wanted`, at or after the cursor, in the cursor's seed.
    fn range_of(&self, cursor: &mut ListCursor, wanted: u64) -> Result<Range<u64>, IndexError> {
        let damaged = || IndexError::format("seeds locator bucket");
        let skipped = wanted - cursor.pair;
        let fresh = skipped - count_ones(self.bits, self.pairs + cursor.pair, skipped);
        cursor.pair = wanted + 1;
        let shared = self.is_shared(wanted);
        if self.lists == Lists::Modal && shared {
            cursor.pending += fresh;
            return cursor.last.clone().ok_or_else(damaged);
        }
        if shared && fresh == 0 {
            return cursor.last.clone().ok_or_else(damaged);
        }
        let skip = cursor.pending + fresh - u64::from(shared);
        if skip > 0 {
            cursor.value = self.skip_lists(cursor.value, skip)?;
        }
        let range = self.list_at(cursor.value)?;
        (cursor.value, cursor.pending) = (range.end, 0);
        if self.lists == Lists::Runs {
            cursor.last = Some(range.clone());
        }
        Ok(range)
    }

    /// Calls `visit(place, rank, values, seed end)` for each pair of a shared bucket in order,
    /// decoding fresh lists sequentially with a `ValueCursor`.
    fn walk(
        &self,
        start: SeedLists,
        end: Option<u32>,
        mut visit: impl FnMut(u32, u32, &[u32], bool) -> Result<(), IndexError>,
    ) -> Result<(), IndexError> {
        let damaged = || IndexError::format("seeds locator bucket");
        let (mut place, mut rank, mut value) = (start.place, 0u32, start.value);
        let mut cursor =
            ValueCursor::new(self.spec, self.bits, self.values_at, self.locations, value);
        let mut last = Vec::new();
        let mut modal = Vec::new();
        let mut has_last = false;
        let mut has_modal = false;
        for pair in start.first_pair..self.pairs {
            if end.is_some_and(|end| place >= end) {
                return Ok(());
            }
            let shared = self.is_shared(pair);
            if self.lists == Lists::Modal && rank == 0 {
                let list = self.list_at(value)?;
                modal.clear();
                for _ in list.clone() {
                    modal.push(cursor.next(self.bits));
                }
                value = list.end;
                has_modal = true;
            }
            let values: &[u32] = match (self.lists, shared) {
                (Lists::Modal, true) => {
                    if !has_modal {
                        return Err(damaged());
                    }
                    &modal
                }
                (_, true) => {
                    if !has_last {
                        return Err(damaged());
                    }
                    &last
                }
                (_, false) => {
                    let list = self.list_at(value)?;
                    last.clear();
                    for _ in list.clone() {
                        last.push(cursor.next(self.bits));
                    }
                    value = list.end;
                    has_last = true;
                    &last
                }
            };
            let seed_end = read_bits(self.bits, pair, 1) == 1;
            visit(place, rank, values, seed_end)?;
            if seed_end {
                has_last = false;
                (place, rank) = (place + 1, 0);
            } else {
                rank += 1;
            }
        }
        match end {
            Some(end) if place < end => Err(damaged()),
            None if value != self.locations || rank != 0 => Err(damaged()),
            _ => Ok(()),
        }
    }
}

/// Moves `range` of `items` `by` places to the right and adds `add` to each moved item; short
/// ranges, the usual ones between simple seeds, item by item.
#[inline]
fn shift_right<T>(items: &mut [T], range: Range<usize>, by: usize, add: T)
where
    T: Copy + std::ops::AddAssign,
{
    if range.len() <= 8 {
        for at in range.rev() {
            items[at + by] = items[at];
            items[at + by] += add;
        }
        return;
    }
    let start = range.start;
    items.copy_within(range.clone(), start + by);
    for item in &mut items[start + by..range.end + by] {
        *item += add;
    }
}

/// Returns `(bit_at_index, ones_before_index)` for a bitset starting at `start`.
#[inline(always)]
fn bit_and_rank(bits: &[u8], start: u64, index: u64) -> (bool, u64) {
    let is_set = read_bits(bits, start + index, 1) != 0;
    let rank = count_ones(bits, start, index);
    (is_set, rank)
}

/// Set bits among the `count` bits from bit `start`.
#[inline(always)]
fn count_ones(bits: &[u8], start: u64, count: u64) -> u64 {
    if count == 0 {
        return 0;
    }
    let shift = (start % 8) as u32;
    let first = u64::from(64 - shift);
    if count <= first {
        let word = read_word_padded(bits, (start / 8) as usize) >> shift;
        return u64::from((word & mask_bits(count as u32)).count_ones());
    }
    count_ones_long(bits, start, count)
}

#[inline(always)]
fn count_ones_body(bits: &[u8], start: u64, count: u64) -> u64 {
    let head = count.min((8 - start % 8) % 8);
    let mut ones = u64::from(read_masked(bits, start, mask_bits(head as u32)).count_ones());
    let mut at = ((start + head) / 8) as usize;
    let mut left = count - head;
    while left >= 64 {
        ones += u64::from(read_word_padded(bits, at).count_ones());
        at += 8;
        left -= 64;
    }
    if left > 0 {
        ones += u64::from((read_word_padded(bits, at) & mask_bits(left as u32)).count_ones());
    }
    ones
}

#[cfg(all(target_arch = "x86_64", not(target_feature = "popcnt")))]
#[target_feature(enable = "popcnt")]
fn count_ones_popcnt(bits: &[u8], start: u64, count: u64) -> u64 {
    count_ones_body(bits, start, count)
}

#[inline]
fn count_ones_long(bits: &[u8], start: u64, count: u64) -> u64 {
    #[cfg(all(target_arch = "x86_64", not(target_feature = "popcnt")))]
    if std::arch::is_x86_feature_detected!("popcnt") {
        // SAFETY: guarded by runtime x86 `popcnt` detection.
        return unsafe { count_ones_popcnt(bits, start, count) };
    }
    count_ones_body(bits, start, count)
}

#[cfg(all(target_arch = "x86_64", target_feature = "bmi2"))]
#[inline(always)]
fn select_in_word(word: u64, rank: u32) -> u32 {
    // SAFETY: This implementation is compiled only for targets with BMI2.
    unsafe { std::arch::x86_64::_pdep_u64(1 << rank, word) }.trailing_zeros()
}

/// Broadword position of the zero-based `rank`-th set bit in `word`.
#[cfg(not(all(target_arch = "x86_64", target_feature = "bmi2")))]
#[inline(always)]
fn select_in_word(word: u64, mut rank: u32) -> u32 {
    let s2 = word - ((word >> 1) & 0x5555_5555_5555_5555);
    let s4 = (s2 & 0x3333_3333_3333_3333) + ((s2 >> 2) & 0x3333_3333_3333_3333);
    let s8 = (s4 + (s4 >> 4)) & 0x0f0f_0f0f_0f0f_0f0f;
    let s16 = s8 + (s8 >> 8);
    let s32 = s16 + (s16 >> 16);

    let mut bit = 0u32;
    let low32 = (s32 & 0x3f) as u32;
    if rank >= low32 {
        rank -= low32;
        bit += 32;
    }
    let low16 = ((s16 >> bit) & 0x1f) as u32;
    if rank >= low16 {
        rank -= low16;
        bit += 16;
    }
    let low8 = ((s8 >> bit) & 0x0f) as u32;
    if rank >= low8 {
        rank -= low8;
        bit += 8;
    }
    let low4 = ((s4 >> bit) & 0x07) as u32;
    if rank >= low4 {
        rank -= low4;
        bit += 4;
    }
    let low2 = ((s2 >> bit) & 0x03) as u32;
    if rank >= low2 {
        rank -= low2;
        bit += 2;
    }
    let low1 = ((word >> bit) & 1) as u32;
    if rank >= low1 {
        bit += 1;
    }
    bit
}

#[inline]
fn read_word_padded(bits: &[u8], byte_offset: usize) -> u64 {
    match bits.get(byte_offset..byte_offset.saturating_add(8)) {
        Some(slice) => u64::from_le_bytes(slice.try_into().unwrap_or_default()),
        None => {
            let mut buf = [0u8; 8];
            let tail = bits.get(byte_offset..).unwrap_or_default();
            buf[..tail.len()].copy_from_slice(tail);
            u64::from_le_bytes(buf)
        }
    }
}

#[inline]
fn read_masked(bits: &[u8], bit: u64, mask: u64) -> u64 {
    (read_word_padded(bits, (bit / 8) as usize) >> (bit % 8)) & mask
}

#[inline]
fn mask_bits(width: u32) -> u64 {
    if width >= 64 {
        u64::MAX
    } else {
        (1u64 << width) - 1
    }
}

/// Monotonic cursor across Elias-Fano upper-bit zero runs within one `SketchBucket`.
#[derive(Clone, Copy, Debug)]
pub(crate) struct ZeroCursor {
    offset: u64,
    zeros: u64,
    last_group: u64,
    last_run: Option<(u64, u64)>,
}

impl Default for ZeroCursor {
    fn default() -> Self {
        Self {
            offset: 0,
            zeros: 0,
            last_group: u64::MAX,
            last_run: None,
        }
    }
}

/// Finds the start place and length of Elias-Fano `group`, resuming from `cursor` on sorted keys.
#[inline(always)]
fn zero_run_from(
    bits: &[u8],
    upper_bits: u64,
    group: u64,
    cursor: &mut ZeroCursor,
) -> Option<(u64, u64)> {
    if group == cursor.last_group {
        return cursor.last_run;
    }
    if group == 0 {
        let length = count_ones_run(bits, 0, upper_bits);
        let run = (length > 0).then_some((0, length));
        cursor.last_group = 0;
        cursor.last_run = run;
        return run;
    }
    if group <= cursor.zeros {
        cursor.offset = 0;
        cursor.zeros = 0;
    }
    let mut left = group - cursor.zeros;
    let mut offset = cursor.offset;
    let full_end = upper_bits & !63;
    while offset < full_end {
        let at = (offset >> 3) as usize;
        let raw = u64::from_le_bytes(bits[at..at + 8].try_into().unwrap());
        let zeros = !raw;
        let count = u64::from(zeros.count_ones());
        if left > count {
            left -= count;
            cursor.zeros += count;
            offset += 64;
            cursor.offset = offset;
            continue;
        }
        let bit = if left == 1 {
            zeros.trailing_zeros()
        } else {
            select_in_word(zeros, (left - 1) as u32)
        };
        let start = offset + u64::from(bit + 1);
        let available = 63 - bit;
        let mut length = 0;
        if available > 0 {
            let tail = raw >> (bit + 1);
            if tail & 1 == 0 {
                cursor.last_group = group;
                cursor.last_run = None;
                return None;
            }
            length = u64::from(tail.trailing_ones().min(available));
        }
        if length == u64::from(available) && start + length < upper_bits {
            length += count_ones_run(bits, start + length, upper_bits);
        }
        let run = (length > 0).then_some((start - group, length));
        cursor.last_group = group;
        cursor.last_run = run;
        return run;
    }
    if offset < upper_bits {
        let raw = read_word_padded(bits, (offset >> 3) as usize);
        let width = (upper_bits - offset) as u32;
        let zeros = !raw & mask_bits(width);
        let count = u64::from(zeros.count_ones());
        if left <= count {
            let bit = if left == 1 {
                zeros.trailing_zeros()
            } else {
                select_in_word(zeros, (left - 1) as u32)
            };
            let start = offset + u64::from(bit + 1);
            let available = width - bit - 1;
            let mut length = 0;
            if available > 0 {
                let tail = raw >> (bit + 1);
                if tail & 1 == 0 {
                    cursor.last_group = group;
                    cursor.last_run = None;
                    return None;
                }
                length = u64::from(tail.trailing_ones().min(available));
            }
            let run = (length > 0).then_some((start - group, length));
            cursor.last_group = group;
            cursor.last_run = run;
            return run;
        }
    }
    cursor.last_group = group;
    cursor.last_run = None;
    None
}

#[cfg(test)]
fn select_zero_run(bits: &[u8], upper_bits: u64, group: u64) -> Option<(u64, u64)> {
    zero_run_from(bits, upper_bits, group, &mut ZeroCursor::default())
}

/// Number of consecutive 1-bits starting at bit `start` before `end`, using word-level scans.
#[inline]
fn count_ones_run(bits: &[u8], start: u64, end: u64) -> u64 {
    if start >= end {
        return 0;
    }
    let limit = end - start;
    let byte_idx = (start / 8) as usize;
    let shift = (start % 8) as u32;
    let word = read_word_padded(bits, byte_idx) >> shift;
    let avail = u64::from(64 - shift).min(limit);
    let ones = u64::from(word.trailing_ones());
    if ones < avail {
        return ones;
    }
    let mut total = avail;
    let mut pos = start + total;
    while pos < end {
        let byte_idx = (pos / 8) as usize;
        let shift = (pos % 8) as u32;
        let word = read_word_padded(bits, byte_idx) >> shift;
        let avail = u64::from(64 - shift).min(end - pos);
        let ones = u64::from(word.trailing_ones());
        if ones < avail {
            return total + ones;
        }
        total += avail;
        pos += avail;
    }
    total
}

/// The offset (from `start`) of the bit with index `index` among the bits equal to `one` in the
/// `count` bits that start at bit `start`.
fn select(bits: &[u8], start: u64, count: u64, index: u64, one: bool) -> Option<u64> {
    if count == 0 || index >= count {
        return None;
    }
    let mut left = index;
    let mut offset = 0u64;

    // 1. Unaligned prefix up to the next 64-bit word boundary.
    let word_idx = (start / 64) as usize;
    let bit_in_word = (start % 64) as u32;
    if bit_in_word != 0 {
        let width = u64::from(64 - bit_in_word).min(count) as u32;
        let mask = mask_bits(width);
        let mut word = (read_word_padded(bits, word_idx * 8) >> bit_in_word) & mask;
        if !one {
            word = !word & mask;
        }
        let ones = u64::from(word.count_ones());
        if left < ones {
            let pos = if left == 0 {
                word.trailing_zeros()
            } else {
                select_in_word(word, left as u32)
            };
            return Some(u64::from(pos));
        }
        left -= ones;
        offset += u64::from(width);
    }

    // 2. Full 64-bit aligned words directly from `bits`.
    let mut byte_pos = ((start + offset) / 8) as usize;
    let full_words = ((count - offset) / 64) as usize;
    let avail_words = bits.len().saturating_sub(byte_pos) / 8;
    let fast_words = full_words.min(avail_words);
    if fast_words > 0 {
        let end = byte_pos + fast_words * 8;
        let (chunks, _) = bits[byte_pos..end].as_chunks::<8>();
        for &chunk in chunks {
            let mut word = u64::from_le_bytes(chunk);
            if !one {
                word = !word;
            }
            let ones = u64::from(word.count_ones());
            if left < ones {
                let pos = if left == 0 {
                    word.trailing_zeros()
                } else {
                    select_in_word(word, left as u32)
                };
                return Some(offset + u64::from(pos));
            }
            left -= ones;
            offset += 64;
        }
        byte_pos = end;
    }

    // 3. Remaining full or partial tail words (including zero-extended bits past `bits`).
    while offset < count {
        let width = 64u64.min(count - offset) as u32;
        let mask = mask_bits(width);
        let mut word = read_word_padded(bits, byte_pos) & mask;
        if !one {
            word = !word & mask;
        }
        let ones = u64::from(word.count_ones());
        if left < ones {
            let pos = if left == 0 {
                word.trailing_zeros()
            } else {
                select_in_word(word, left as u32)
            };
            return Some(offset + u64::from(pos));
        }
        left -= ones;
        offset += u64::from(width);
        byte_pos += 8;
    }
    None
}

#[cfg(test)]
#[path = "buckets_tests.rs"]
mod audit;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_support::rng;
    use rand::RngExt;

    #[test]
    fn sketch_buckets_decode() {
        let mut draws = rng(5);
        for (count, check_bits) in [(1usize, 20u32), (300, 23), (2_000, 36), (50, 16)] {
            let mut checks: Vec<u64> = (0..count)
                .map(|_| draws.random::<u64>() & ((1 << check_bits) - 1))
                .collect();
            checks.sort_unstable();
            checks.dedup();
            let seeds: Vec<(u64, u32)> = checks
                .iter()
                .map(|&check| {
                    let id = match draws.random_range(0..20) {
                        0 => draws.random_range(1_000_000..u32::MAX),
                        _ => draws.random_range(0..30),
                    };
                    (check, id)
                })
                .collect();
            let mut bytes = vec![7];
            encode_sketch_bucket(&seeds, check_bits, &mut bytes, &mut Vec::new());
            let bucket = SketchBucket::decode(&bytes[1..], check_bits).unwrap();
            assert_eq!(bucket.len() as usize, seeds.len());
            for (place, &(check, id)) in seeds.iter().enumerate() {
                assert_eq!(bucket.find(check), Some((place as u32, id)));
                assert_eq!(bucket.check(place as u32), check);
                if !checks.contains(&(check + 1)) {
                    assert_eq!(bucket.find(check + 1), None);
                }
            }
            assert!(SketchBucket::decode(&bytes[2..], check_bits).is_err());
        }
        let empty = SketchBucket::decode(&[], 20).unwrap();
        assert!(empty.is_empty());
        assert_eq!(empty.find(0), None);
    }

    #[test]
    fn locator_buckets_decode() {
        let mut draws = rng(6);
        let seed_pairs: Vec<u32> = (0..200).map(|_| draws.random_range(1..80)).collect();
        let pairs: u32 = seed_pairs.iter().sum();
        let pair_locations: Vec<u32> = (0..pairs)
            .map(|_| match draws.random_range(0..10) {
                0 => draws.random_range(2..70),
                _ => 1,
            })
            .collect();
        let total: u32 = pair_locations.iter().sum();
        let locations: Vec<u32> = (0..total).map(|_| draws.random_range(0..1 << 21)).collect();
        let mut bytes = vec![9; 3];
        encode_locator_bucket(
            &seed_pairs,
            &pair_locations,
            &locations,
            &[],
            &mut bytes,
            &mut Vec::new(),
        );
        let inner = plain(&bytes[3..]);
        let bucket = LocatorBucket::decode(&inner).unwrap();
        let mut visited = Vec::new();
        bucket
            .for_each(|place, rank, value| {
                visited.push((place, rank, value));
                Ok(())
            })
            .unwrap();
        let mut expected = Vec::new();
        let (mut pair, mut at) = (0usize, 0usize);
        for (place, &count) in seed_pairs.iter().enumerate() {
            for rank in 0..count {
                let length = pair_locations[pair] as usize;
                let mut out = Vec::new();
                bucket.locations(place as u32, rank, &mut out).unwrap();
                assert_eq!(out, locations[at..at + length]);
                expected.extend(out.iter().map(|&value| (place as u32, rank, value)));
                (pair, at) = (pair + 1, at + length);
            }
            assert!(
                bucket
                    .locations(place as u32, count, &mut Vec::new())
                    .is_err()
            );
        }
        assert_eq!(visited, expected);
        // One cursor per seed gives the same values, also for every third rank only.
        let mut values = Vec::new();
        for (place, &count) in seed_pairs.iter().enumerate() {
            let place = place as u32;
            for step in [1, 3] {
                let mut walked = Vec::new();
                let ranks = (0..count).step_by(step);
                let visit = |rank, values: &[u32]| walked.push((rank, values.to_vec()));
                bucket
                    .seed_locations(place, ranks.clone(), &mut values, visit)
                    .unwrap();
                let single = ranks.map(|rank| {
                    let mut out = Vec::new();
                    bucket.locations(place, rank, &mut out).unwrap();
                    (rank, out)
                });
                assert_eq!(walked, single.collect::<Vec<_>>());
            }
            let past = bucket.seed_locations(place, [count], &mut values, |_, _| {});
            assert!(past.is_err());
            let back = bucket.seed_locations(place, [1, 0], &mut values, |_, _| {});
            assert!(back.is_err() || count == 1);
        }
        assert!(bucket.locations(200, 0, &mut Vec::new()).is_err());
        assert!(LocatorBucket::lend(&bytes[4..], |_| Ok(())).is_err());
    }

    /// The plain bucket of encoded bytes: what a wrapped bucket holds, else the bytes.
    fn plain(bytes: &[u8]) -> Vec<u8> {
        let mut out = Vec::new();
        match is_wrapped(bytes) {
            true => inflate(bytes, &mut out).map(|()| out).unwrap(),
            false => bytes.to_vec(),
        }
    }

    fn choose_width_naive(ids: &[u32]) -> (u32, usize, u32) {
        if ids.is_empty() {
            return (0, 0, 0);
        }
        let mut sorted = ids.to_vec();
        sorted.sort_unstable();
        let count = sorted.len();
        let max_u32 = sorted[count - 1];
        let max = u64::from(max_u32);
        let full = bits_needed(max);
        let mut best = (full, 0, 0u32);
        let mut best_cost = count as u64 * u64::from(full);
        for width in 0..full {
            let slots = 1u64 << width;
            for escapes in 1..=count.min(MAX_ESCAPES) {
                if escapes as u64 > slots {
                    break;
                }
                let direct = slots - escapes as u64;
                let esc_bits = bits_needed(max - direct);
                let cost = count as u64 * u64::from(width) + u64::from(esc_bits) * escapes as u64;
                if cost >= best_cost {
                    break;
                }
                if escapes == count || u64::from(sorted[count - 1 - escapes]) < direct {
                    (best, best_cost) = ((width, escapes, esc_bits), cost);
                    break;
                }
            }
        }
        best
    }

    #[test]
    fn histogram_matches_sort() {
        for maximum in [0, 1, 2, 7, 255, 256, 2047, 2048] {
            for repeats in [1, 2, 7, 32, 127] {
                let mut values = vec![0; repeats];
                values.extend([maximum / 2, maximum / 2, maximum, maximum]);
                let expected = sorted_width(&mut values.clone(), maximum);
                assert_eq!(choose_width_in(&mut values), expected);
                assert_eq!(choose_width_naive(&values), expected);
            }
        }
    }

    #[test]
    fn widths_match_naive() {
        let edge_cases: Vec<Vec<u32>> = vec![
            vec![],
            vec![0],
            vec![0, 0, 0],
            vec![1],
            vec![255],
            vec![0, 0, 0, 0, 255],
            vec![0, 0, 0, 0, 256],
            vec![0, 0, 0, 0, 65_535],
            vec![0, 0, 0, 0, 65_536],
            vec![0, 0, 0, 0, 0x00ff_ffff],
            vec![0, 0, 0, 0, 0x0100_0000],
            vec![u32::MAX],
            vec![0, 0, 100],
            vec![2, 2, 2, 5],
            vec![0, 3, 3, 100],
            vec![0, 1, 2, 3],
            vec![0, 1, 2, 3, 100],
            (0..200u32).collect(),
            (0..200u32).chain([1_000_000, u32::MAX]).collect(),
            vec![15, 15, 15, 15, 16, 16, 16, 100_000],
        ];
        for case in &edge_cases {
            assert_eq!(
                choose_width_in(&mut case.to_vec()),
                choose_width_naive(case),
                "{case:?}"
            );
        }
        let mut draws = rng(0xc005e);
        for _ in 0..400 {
            let len = draws.random_range(1..250);
            let mode = draws.random_range(0..6);
            let values: Vec<u32> = (0..len)
                .map(|_| match mode {
                    0 => match draws.random_range(0..25) {
                        0 => draws.random_range(100_000..u32::MAX),
                        _ => draws.random_range(0..64),
                    },
                    1 => draws.random_range(0..32),
                    2 => draws.random_range(0..1 << 16),
                    3 => match draws.random_range(0..15) {
                        0 => draws.random_range(128..=255),
                        _ => draws.random_range(0..8),
                    },
                    4 => match draws.random_range(0..15) {
                        0 => draws.random_range(0x0001_0000..=0x00ff_ffff),
                        _ => draws.random_range(0..32),
                    },
                    _ => match draws.random_range(0..6) {
                        0 => draws.random_range(0..16),
                        1 => draws.random_range(12..20),
                        _ => draws.random_range(0..1024),
                    },
                })
                .collect();
            assert_eq!(
                choose_width_in(&mut values.clone()),
                choose_width_naive(&values)
            );
        }
    }

    #[test]
    fn escapes_round_trip() {
        let boundaries: &[(u32, u32)] = &[
            (255, 8),
            (256, 9),
            (65_535, 16),
            (65_536, 17),
            (0x00ff_ffff, 24),
            (0x0100_0000, 25),
            (u32::MAX, 32),
        ];
        for &(outlier, expected_bits) in boundaries {
            // 64 zeros plus 2 outliers force compact bit-packed escapes or 2-class encoding.
            let mut ids = vec![0u32; 64];
            ids[11] = outlier;
            ids[53] = outlier.saturating_sub(1).max(16);
            let (width, escapes, esc_bits) = choose_width_in(&mut ids.clone());
            assert!(escapes >= 1, "outlier={outlier}");
            assert!(
                esc_bits <= expected_bits && esc_bits >= expected_bits.saturating_sub(1),
                "outlier={outlier} esc_bits={esc_bits}"
            );
            assert!(width <= 8);

            // SketchBucket round-trip & header inspection.
            let seeds: Vec<(u64, u32)> = ids
                .iter()
                .enumerate()
                .map(|(i, &id)| ((i as u64) * 37 + 5, id))
                .collect();
            let mut sbytes = Vec::new();
            encode_sketch_bucket(&seeds, 20, &mut sbytes, &mut Vec::new());
            let (spec, _) = ValueSpec::decode(&sbytes, SKETCH_HEADER_BYTES).unwrap();
            assert_eq!(spec, plan_values(&mut ids.clone()));
            let sbucket = SketchBucket::decode(&sbytes, 20).unwrap();
            for (place, &(check, id)) in seeds.iter().enumerate() {
                assert_eq!(sbucket.find(check), Some((place as u32, id)));
                assert_eq!(sbucket.color_set(place as u32), id);
            }
            let mut walked = Vec::new();
            sbucket.for_each_seed(|p, c, id| walked.push((p, c, id)));
            assert_eq!(walked.len(), seeds.len());
            for (p, &(c, id)) in seeds.iter().enumerate() {
                assert_eq!(walked[p], (p as u32, c, id));
            }

            // LocatorBucket round-trip & header inspection.
            let seed_pairs = vec![1u32; ids.len()];
            let pair_locations = vec![1u32; ids.len()];
            let mut lbytes = Vec::new();
            encode_locator_bucket(
                &seed_pairs,
                &pair_locations,
                &ids,
                &[],
                &mut lbytes,
                &mut Vec::new(),
            );
            // Every seed is simple, so the bucket is layered.
            assert_eq!(u32_at(&lbytes, 0), Some(LAYER_FLAG | ids.len() as u32));
            let (lspec, _) = ValueSpec::decode(&lbytes, LAYER_HEADER_BYTES).unwrap();
            assert_eq!(lspec, spec);
            let lbucket = LocatorBucket::decode(&lbytes).unwrap();
            let mut decoded = Vec::new();
            lbucket
                .for_each(|_, _, v| {
                    decoded.push(v);
                    Ok(())
                })
                .unwrap();
            assert_eq!(decoded, ids);
        }

        // Edge case: all zeros (no escapes) and empty buckets.
        let zero_seeds: Vec<(u64, u32)> = (0..10u64).map(|i| (i * 13, 0)).collect();
        let mut bytes = Vec::new();
        encode_sketch_bucket(&zero_seeds, 16, &mut bytes, &mut Vec::new());
        assert_eq!(
            ValueSpec::decode(&bytes, SKETCH_HEADER_BYTES),
            Some((ValueSpec::escaped(0, 0, 0), 4))
        );
        let bucket = SketchBucket::decode(&bytes, 16).unwrap();
        for (place, &(check, id)) in zero_seeds.iter().enumerate() {
            assert_eq!(bucket.find(check), Some((place as u32, id)));
        }
        // Reject non-canonical esc_field when escapes == 0, and reserved mode 3.
        let mut bad = bytes.clone();
        bad[6] |= 0x08;
        assert!(SketchBucket::decode(&bad, 16).is_err());
        let mut bad_mode = bytes.clone();
        bad_mode[7] |= 0xc0;
        assert!(SketchBucket::decode(&bad_mode, 16).is_err());

        // Single large value and empty locator bucket.
        let all_escaped_seeds = vec![(10u64, 255u32)];
        let mut buf = Vec::new();
        encode_sketch_bucket(&all_escaped_seeds, 16, &mut buf, &mut Vec::new());
        assert_eq!(
            SketchBucket::decode(&buf, 16).unwrap().find(10),
            Some((0, 255))
        );
        let mut empty_loc = Vec::new();
        encode_locator_bucket(&[], &[], &[], &[], &mut empty_loc, &mut Vec::new());
        assert!(empty_loc.is_empty());
        assert!(LocatorBucket::decode(&empty_loc).is_ok());
    }

    #[test]
    fn value_classes_exact() {
        let mut draws = rng(0x2c1a55);
        let mut seen = [false; 3];
        // Exercise mode 0 (uniform), mode 1 (bimodal SPIRE), and mode 2 (trimodal Zipfian),
        // both below and above HISTOGRAM_SIZE.
        let cases: Vec<Vec<u32>> = vec![
            (0..200).map(|_| draws.random_range(0..500)).collect(),
            (0..200)
                .map(|i| {
                    if i % 3 == 0 {
                        draws.random_range(20_000_000..25_000_000)
                    } else {
                        draws.random_range(0..1_000)
                    }
                })
                .collect(),
            (0..240)
                .map(|i| match i % 10 {
                    0..=5 => draws.random_range(0..2_000),
                    6..=7 => draws.random_range(2_048..4_000),
                    _ => draws.random_range(65_536..25_000_000),
                })
                .collect(),
            (0..200)
                .map(|i| match i % 10 {
                    0..=5 => 0,
                    6..=7 => draws.random_range(1..16),
                    _ => draws.random_range(100..2_000),
                })
                .collect(),
            // > 256 seeds exercises u16 rank checkpoints in SketchBucket.
            (0..350)
                .map(|i| match i % 10 {
                    0..=5 => draws.random_range(0..2_000),
                    6..=7 => draws.random_range(2_048..4_000),
                    _ => draws.random_range(65_536..25_000_000),
                })
                .collect(),
        ];
        for ids in cases {
            let spec = plan_values_with(&mut ids.clone(), true);
            seen[spec.mode as usize] = true;
            let seeds: Vec<(u64, u32)> = ids
                .iter()
                .enumerate()
                .map(|(i, &id)| ((i as u64) * 53 + 1, id))
                .collect();
            let mut sbytes = Vec::new();
            encode_sketch_bucket(&seeds, 22, &mut sbytes, &mut Vec::new());
            let bucket = SketchBucket::decode(&sbytes, 22).unwrap();
            assert_eq!(bucket.spec, spec);
            for (place, &(check, id)) in seeds.iter().enumerate() {
                assert_eq!(bucket.find(check), Some((place as u32, id)));
                assert_eq!(bucket.color_set(place as u32), id);
            }
            let mut walked = Vec::new();
            bucket.for_each_seed(|p, c, id| walked.push((p, c, id)));
            for (p, &(c, id)) in seeds.iter().enumerate() {
                assert_eq!(walked[p], (p as u32, c, id));
            }
            assert!(SketchBucket::decode(&sbytes[..sbytes.len() - 1], 22).is_err());
        }
        assert_eq!(seen, [true, true, true]);
    }

    #[test]
    fn unary_groups_match() {
        #[cfg(target_arch = "x86_64")]
        #[target_feature(enable = "popcnt")]
        fn zero_run_popcnt(bits: &[u8], upper: u64, group: u64) -> Option<(u64, u64)> {
            select_zero_run(bits, upper, group)
        }

        for prefix in 0..64 {
            let lengths = [prefix, 0, 1, 0, 63, 64, 65, 130, 0, 0, 3];
            let mut bits = Vec::new();
            let mut writer = BitWriter::new(&mut bits);
            let mut upper = 0;
            for length in lengths {
                for _ in 0..length {
                    writer.push(1, 1);
                }
                writer.push(0, 1);
                upper += length + 1;
            }
            writer.push(u64::MAX, 57);
            writer.finish();
            let mut cursor = ZeroCursor::default();
            for group in 0..=lengths.len() as u64 {
                let position = if group == 0 {
                    0
                } else {
                    select(&bits, 0, upper, group - 1, false).unwrap() + 1
                };
                let length = count_ones_run(&bits, position, upper);
                let expected = (length > 0).then_some((position - group, length));
                assert_eq!(select_zero_run(&bits, upper, group), expected);
                assert_eq!(zero_run_from(&bits, upper, group, &mut cursor), expected);
                assert_eq!(zero_run_from(&bits, upper, group, &mut cursor), expected);
                #[cfg(target_arch = "x86_64")]
                if std::arch::is_x86_feature_detected!("popcnt") {
                    // SAFETY: the CPU supports popcnt.
                    assert_eq!(unsafe { zero_run_popcnt(&bits, upper, group) }, expected);
                }
            }
        }
    }

    #[test]
    fn group_searches_agree() {
        // Test count_ones_run against bit-by-bit reference across word boundaries.
        let mut draws = rng(0x1111_2222);
        let mut data = vec![0u8; 32];
        for byte in &mut data {
            *byte = draws.random();
        }
        // Put a long run of 100 consecutive ones starting at bit 37.
        for bit in 37..137u64 {
            data[(bit / 8) as usize] |= 1 << (bit % 8);
        }
        for start in [0u64, 1, 7, 8, 36, 37, 38, 63, 64, 65, 100, 136, 137, 250] {
            for end in [start, start + 1, start + 7, start + 64, start + 120, 256] {
                let end = end.min(256);
                let expected = (start..end)
                    .take_while(|&bit| read_bits(&data, bit, 1) == 1)
                    .count() as u64;
                assert_eq!(
                    count_ones_run(&data, start, end),
                    expected,
                    "start={start} end={end}"
                );
            }
        }

        // Construct buckets where many seeds share the exact same high bits (group_len = 1, 7, 8,
        // 15, 70), exercising linear scan, binary search, and multi-word unary run counting.
        let check_bits = 24u32;
        for group_size in [1usize, 7, 8, 15, 70] {
            let total_seeds = group_size + 4;
            let (_, low_bits) = check_split(total_seeds as u64, check_bits);
            let target_high = 1u64;
            let mut seeds: Vec<(u64, u32)> = Vec::new();
            seeds.push((0, 5));
            for i in 0..group_size {
                let low = (i as u64) * 5 + 3;
                let check = (target_high << low_bits) | low;
                seeds.push((check, (i as u32) * 17 + 1));
            }
            let next_high = 2u64;
            seeds.push(((next_high << low_bits) | 1, 99));
            seeds.push(((next_high << low_bits) | 9, 1_000_000));
            seeds.push(((next_high << low_bits) | 15, 2));
            let mut encoded = Vec::new();
            encode_sketch_bucket(&seeds, check_bits, &mut encoded, &mut Vec::new());
            let bucket = SketchBucket::decode(&encoded, check_bits).unwrap();
            for (place, &(check, id)) in seeds.iter().enumerate() {
                assert_eq!(
                    bucket.find(check),
                    Some((place as u32, id)),
                    "group_size={group_size} place={place}"
                );
                assert_eq!(bucket.check(place as u32), check);
                // Probe immediate neighbours that are absent.
                if check > 0 && seeds.binary_search_by_key(&(check - 1), |s| s.0).is_err() {
                    assert_eq!(bucket.find(check - 1), None);
                }
                if seeds.binary_search_by_key(&(check + 1), |s| s.0).is_err() {
                    assert_eq!(bucket.find(check + 1), None);
                }
            }
            // Probe empty group and out-of-range check value.
            assert_eq!(bucket.find((3u64 << low_bits) | 7), None);
            assert_eq!(bucket.find(1u64 << check_bits), None);
        }
    }

    #[test]
    fn outliers_compress_losslessly() {
        let mut draws = rng(0x10ca7);
        let seed_pairs = vec![1u32; 500];
        let pair_locations = vec![1u32; 500];
        let mut locations: Vec<u32> = (0..500).map(|_| draws.random_range(0..60)).collect();
        // A few large assemblies with bin > 2^20 must be escaped instead of bloating every entry.
        locations[17] = 1 << 22;
        locations[211] = (1 << 24) + 7;
        locations[499] = u32::MAX;
        let mut bytes = Vec::new();
        encode_locator_bucket(
            &seed_pairs,
            &pair_locations,
            &locations,
            &[],
            &mut bytes,
            &mut Vec::new(),
        );
        // Fixed 32-bit encoding would take 12 + (500 + 500 + 500*32)/8 = 2137 bytes.
        // With escapes, width=6 and 3 escapes take only ~520 bytes.
        assert!(
            bytes.len() < 700,
            "unexpected locator size: {}",
            bytes.len()
        );
        let inner = plain(&bytes);
        let bucket = LocatorBucket::decode(&inner).unwrap();
        let mut decoded = Vec::new();
        bucket
            .for_each(|_, _, value| {
                decoded.push(value);
                Ok(())
            })
            .unwrap();
        assert_eq!(decoded, locations);
    }

    /// The bin lists of each pair of each seed of a bucket.
    type BucketLists = Vec<Vec<Vec<u32>>>;

    /// A bucket of seeds whose pairs mostly repeat the seed's common bin list or their
    /// neighbour's, as entries in similarity order do, with lists of up to three bins; or, with
    /// `clonal` unset, only random lists.
    fn bucket_lists(draws: &mut rand::rngs::StdRng, seeds: usize, clonal: bool) -> BucketLists {
        let list = |draws: &mut rand::rngs::StdRng| {
            let mut bins: Vec<u32> = (0..draws.random_range(1..4))
                .map(|_| draws.random_range(0..1 << 18))
                .collect();
            bins.sort_unstable();
            bins.dedup();
            bins
        };
        (0..seeds)
            .map(|_| {
                let common = list(draws);
                let mut pairs: Vec<Vec<u32>> = Vec::new();
                for _ in 0..draws.random_range(1..300) {
                    let next = match (clonal, draws.random_range(0..10)) {
                        (true, 0..6) => common.clone(),
                        (true, 6..8) => pairs.last().cloned().unwrap_or_else(|| list(draws)),
                        _ => list(draws),
                    };
                    pairs.push(next);
                }
                pairs
            })
            .collect()
    }

    /// The encoded bucket of these lists and its raw size.
    fn encode_lists(lists: &BucketLists) -> (Vec<u8>, usize) {
        let seed_pairs: Vec<u32> = lists.iter().map(|pairs| pairs.len() as u32).collect();
        let pair_locations: Vec<u32> = lists.iter().flatten().map(|l| l.len() as u32).collect();
        let locations: Vec<u32> = lists.iter().flatten().flatten().copied().collect();
        let mut bytes = Vec::new();
        encode_locator_bucket(
            &seed_pairs,
            &pair_locations,
            &locations,
            &[],
            &mut bytes,
            &mut Vec::new(),
        );
        let spec = plan_values(&mut locations.clone());
        let raw = list_bytes(
            LOCATOR_HEADER_BYTES,
            pair_locations.len() as u64,
            locations.len(),
            spec,
        );
        (bytes, raw)
    }

    /// Every way of reading a bucket gives exactly the stored lists: whole, by place and rank,
    /// by ranks of one cursor, by place ranges and by selected ranks of several seeds.
    fn assert_lists(bytes: &[u8], lists: &BucketLists, draws: &mut rand::rngs::StdRng) {
        assert_named(bytes, lists, draws, None);
    }

    /// `assert_lists` of a bucket whose ids name postings of `source`.
    fn assert_named(
        bytes: &[u8],
        lists: &BucketLists,
        draws: &mut rand::rngs::StdRng,
        source: Option<&dyn PostingSource>,
    ) {
        let inner = plain(bytes);
        let bucket = LocatorBucket::decode(&inner).unwrap().with_source(source);
        let mut visited = Vec::new();
        bucket
            .for_each(|place, rank, value| {
                visited.push((place, rank, value));
                Ok(())
            })
            .unwrap();
        let mut lent = Vec::new();
        LocatorBucket::lend_with(bytes, source, |bucket| {
            bucket.for_each(|place, rank, value| {
                lent.push((place, rank, value));
                Ok(())
            })
        })
        .unwrap();
        assert_eq!(lent, visited);
        let mut expected = Vec::new();
        for (place, pairs) in lists.iter().enumerate() {
            for (rank, list) in pairs.iter().enumerate() {
                expected.extend(list.iter().map(|&value| (place as u32, rank as u32, value)));
                let mut out = Vec::new();
                bucket
                    .locations(place as u32, rank as u32, &mut out)
                    .unwrap();
                assert_eq!(&out, list, "seed {place} rank {rank}");
            }
            let count = pairs.len() as u32;
            assert!(
                bucket
                    .locations(place as u32, count, &mut Vec::new())
                    .is_err()
            );
            let mut values = Vec::new();
            for _ in 0..4 {
                let keep = draws.random_range(0.0..1.0);
                let ranks: Vec<u32> = (0..count).filter(|_| draws.random_bool(keep)).collect();
                let mut walked = Vec::new();
                bucket
                    .seed_locations(place as u32, ranks.iter().copied(), &mut values, |r, v| {
                        walked.push((r, v.to_vec()))
                    })
                    .unwrap();
                let wanted: Vec<_> = (ranks.iter())
                    .map(|&rank| (rank, pairs[rank as usize].clone()))
                    .collect();
                assert_eq!(walked, wanted);
            }
            let past = bucket.seed_locations(place as u32, [count], &mut values, |_, _| {});
            assert!(past.is_err());
            let back = bucket.seed_locations(place as u32, [1, 0], &mut values, |_, _| {});
            assert!(back.is_err() || count == 1);
        }
        assert_eq!(visited, expected);
        assert!(
            bucket
                .locations(lists.len() as u32, 0, &mut Vec::new())
                .is_err()
        );
        for _ in 0..8 {
            let start = draws.random_range(0..lists.len());
            let end = draws.random_range(start..=lists.len());
            let (mut seed_pairs, mut offsets, mut values) = (Vec::new(), Vec::new(), Vec::new());
            bucket
                .decode_all_range(
                    start as u32,
                    end as u32,
                    &mut seed_pairs,
                    &mut offsets,
                    &mut values,
                )
                .unwrap();
            let pairs = &lists[start..end];
            let counts: Vec<u32> = pairs.iter().map(|seed| seed.len() as u32).collect();
            assert_eq!(seed_pairs, counts);
            let flat: Vec<u32> = pairs.iter().flatten().flatten().copied().collect();
            assert_eq!(values, flat);
            assert_eq!(offsets.len(), pairs.iter().map(Vec::len).sum::<usize>());
        }
        for _ in 0..8 {
            let (mut items, mut ranks, mut wanted) = (Vec::new(), Vec::new(), Vec::new());
            for (place, pairs) in lists.iter().enumerate() {
                if draws.random_bool(0.5) {
                    let start = ranks.len();
                    for (rank, list) in pairs.iter().enumerate() {
                        if draws.random_bool(0.3) {
                            ranks.push(rank as u32);
                            wanted.push(list.clone());
                        }
                    }
                    items.push((place as u32, start, ranks.len()));
                }
            }
            let (mut offsets, mut values) = (Vec::new(), Vec::new());
            bucket
                .decode_selected_cursor(&items, &ranks, &mut offsets, &mut values)
                .unwrap();
            let mut start = 0;
            let read: Vec<Vec<u32>> = (offsets.iter())
                .map(|&end| {
                    let list = values[start..end].to_vec();
                    start = end;
                    list
                })
                .collect();
            assert_eq!(read, wanted);
        }
    }

    /// Shared buckets read back exactly in every way, as raw ones do, and are refused when cut,
    /// longer, or with a flag stream that misses a list.
    #[test]
    fn shared_lists_exact() {
        let mut draws = rng(0x5a2ed);
        let mut shared = [0usize; 4];
        for (case, seeds) in [1, 2, 7, 60, 200].into_iter().enumerate() {
            for clonal in [true, false] {
                let lists = bucket_lists(&mut draws, seeds, clonal);
                let (bytes, raw) = encode_lists(&lists);
                let inner = plain(&bytes);
                let bucket = LocatorBucket::decode(&inner).unwrap();
                shared[bucket.lists as usize] += 1;
                assert!(bytes.len() <= raw, "case {case}");
                assert_lists(&bytes, &lists, &mut draws);
                let cut = LocatorBucket::lend(&bytes[..bytes.len() - 1], |_| Ok(()));
                assert!(cut.is_err());
                let longer = LocatorBucket::lend(&[&bytes[..], &[0]].concat(), |_| Ok(()));
                assert!(longer.is_err());
            }
        }
        assert!(shared[1] + shared[2] + shared[3] >= 4, "{shared:?}");
        assert!(shared[0] >= 4, "{shared:?}");
        // Runs, modal lists and lists of several bins, with a modal list that no first pair has.
        let lists: BucketLists = vec![
            vec![vec![5], vec![5], vec![5], vec![7, 9], vec![7, 9], vec![5]],
            vec![vec![1, 2, 3]],
            vec![
                vec![4],
                vec![8],
                vec![8],
                vec![4],
                vec![8],
                vec![8],
                vec![8],
            ],
            vec![vec![u32::MAX], vec![u32::MAX], vec![0], vec![u32::MAX]],
        ];
        let (bytes, raw) = encode_lists(&lists);
        assert!(bytes.len() < raw);
        assert_lists(&bytes, &lists, &mut draws);
        // A shared flag over bytes of the wrong size is damage.
        let mut flagged = bytes.clone();
        flagged[3] ^= 0x40;
        let read = LocatorBucket::decode(&flagged).and_then(|bucket| {
            bucket.for_each(|_, _, _| Ok(()))?;
            Ok(bucket)
        });
        assert!(read.is_err() || read.is_ok_and(|bucket| bucket.lists != Lists::Raw));
    }

    /// Clonal buckets shrink well below their raw size; buckets without repeats stay raw.
    #[test]
    fn clonal_buckets_shrink() {
        let mut draws = rng(0x5a2ee);
        let (mut clonal, mut clonal_raw) = (0usize, 0usize);
        let (mut diverse, mut diverse_raw) = (0usize, 0usize);
        let mut unwrapped = 0usize;
        for _ in 0..40 {
            let lists = bucket_lists(&mut draws, 120, true);
            let (bytes, raw) = encode_lists(&lists);
            (clonal, clonal_raw) = (clonal + bytes.len(), clonal_raw + raw);
            unwrapped += plain(&bytes).len();
            let lists = bucket_lists(&mut draws, 120, false);
            let (bytes, raw) = encode_lists(&lists);
            (diverse, diverse_raw) = (diverse + bytes.len(), diverse_raw + raw);
            assert_eq!(
                LocatorBucket::decode(&plain(&bytes)).unwrap().lists,
                Lists::Raw
            );
        }
        let ratio = clonal_raw as f64 / clonal as f64;
        eprintln!("clonal locator buckets: {clonal_raw} -> {clonal} bytes, {ratio:.2}x");
        eprintln!("clonal locator buckets without frames: {unwrapped} bytes");
        eprintln!("diverse locator buckets: {diverse_raw} -> {diverse} bytes");
        assert!(ratio >= 2.0, "{ratio:.2}x");
        assert!(diverse <= diverse_raw);
        // Identical bins in every member of large clusters shrink the most.
        let same: BucketLists = (0..100u32).map(|seed| vec![vec![seed * 3]; 256]).collect();
        let (bytes, raw) = encode_lists(&same);
        let ratio = raw as f64 / bytes.len() as f64;
        eprintln!(
            "identical-bin locator bucket: {raw} -> {} bytes, {ratio:.2}x",
            bytes.len()
        );
        assert!(ratio >= 5.0, "{ratio:.2}x");
        assert_lists(&bytes, &same, &mut draws);
    }

    /// Lists that drift by a bin from rank to rank, as those of cluster members that follow their
    /// representative's contig order do, pack to below half their bit-packed size, read back
    /// exactly in every way, and are refused when cut, longer or with another header.
    #[test]
    fn drifting_lists_pack() {
        let mut draws = rng(0x9ac4);
        let lists: BucketLists = (0..150)
            .map(|_| {
                let mut bin = draws.random_range(0..300u32);
                (0..draws.random_range(1..80))
                    .map(|_| {
                        bin = bin.saturating_add_signed(draws.random_range(-1..=1));
                        match draws.random_range(0..20) {
                            0 => vec![bin, bin + draws.random_range(1..40)],
                            _ => vec![bin],
                        }
                    })
                    .collect()
            })
            .collect();
        let (bytes, raw) = encode_lists(&lists);
        assert_eq!(LocatorBucket::decode(&bytes).unwrap().lists, Lists::Packed);
        assert!(bytes.len() * 2 < raw, "{raw} -> {} bytes", bytes.len());
        assert_lists(&bytes, &lists, &mut draws);
        assert!(LocatorBucket::decode(&bytes[..bytes.len() - 1]).is_err());
        assert!(LocatorBucket::decode(&[&bytes[..], &[0]].concat()).is_err());
        for (at, change) in [(0, 1u8), (4, 1), (8, 1), (12, 1), (3, 0x20)] {
            let mut changed = bytes.clone();
            changed[at] ^= change;
            assert!(LocatorBucket::decode(&changed).is_err(), "byte {at}");
        }
    }

    /// The raw bucket, or the shared one of `mode`, of these lists, as `encode_locator_bucket`
    /// writes it before it tries a frame around it.
    fn plain_bucket(lists: &BucketLists, mode: Lists) -> Vec<u8> {
        let seed_pairs: Vec<u32> = lists.iter().map(|pairs| pairs.len() as u32).collect();
        let pair_locations: Vec<u32> = lists.iter().flatten().map(|l| l.len() as u32).collect();
        let locations: Vec<u32> = lists.iter().flatten().flatten().copied().collect();
        let pairs = pair_locations.len() as u32;
        let mut out = Vec::new();
        if mode == Lists::Raw {
            let spec = plan_values(&mut locations.clone());
            out.extend_from_slice(&pairs.to_le_bytes());
            out.extend_from_slice(&(locations.len() as u32).to_le_bytes());
            write_lists(&mut out, spec, &locations, &[&seed_pairs, &pair_locations]);
            return out;
        }
        let shared = SharedLists::plan(mode, &seed_pairs, &pair_locations, &locations);
        let spec = plan_values(&mut shared.values.clone());
        let modal = if mode == Lists::Modal { MODAL_FLAG } else { 0 };
        out.extend_from_slice(&(pairs | SHARED_FLAG | modal).to_le_bytes());
        out.extend_from_slice(&(shared.lengths.len() as u32).to_le_bytes());
        out.extend_from_slice(&(shared.values.len() as u32).to_le_bytes());
        let flags = [&seed_pairs[..], &shared.shares, &shared.lengths];
        write_lists(&mut out, spec, &shared.values, &flags);
        out
    }

    /// Raw, runs and modal buckets of at least `WRAP_BYTES` bytes take a zstd frame around them
    /// when it saves a sixteenth, and read back exactly; small and packed buckets stay plain.
    #[test]
    fn wrapped_buckets_exact() {
        let mut draws = rng(0x3a77);
        // Bins of a short period keep the bit-packed lists repetitive.
        let periodic: BucketLists = (0..300).map(|seed| vec![vec![seed % 4 * 1_000]]).collect();
        let runs: BucketLists = (0..60u32)
            .map(|seed| (0..8).map(|rank| vec![seed % 3, 7 + rank / 4]).collect())
            .collect();
        for (lists, mode) in [
            (&periodic, Lists::Raw),
            (&runs, Lists::Runs),
            (&runs, Lists::Modal),
        ] {
            let inner = plain_bucket(lists, mode);
            assert_eq!(LocatorBucket::decode(&inner).unwrap().lists, mode);
            let mut bytes = inner.clone();
            wrap_bucket(&mut bytes, 0);
            assert!(is_wrapped(&bytes), "{mode:?}");
            assert!(bytes.len() * 16 <= inner.len() * 15, "{mode:?}");
            assert_eq!(u32_at(&bytes, 4), u32_at(&inner, 4));
            assert_eq!(plain(&bytes), inner);
            assert_lists(&bytes, lists, &mut draws);
            let kept = SPARE.with_borrow(|spare| spare.stream.capacity());
            assert!(kept >= inner.len());
        }
        // Encoded buckets: small ones stay plain, packed ones are never wrapped, and layered
        // ones of simple seeds only take a frame.
        let small: BucketLists = vec![vec![vec![1], vec![1]], vec![vec![2]]];
        let (bytes, _) = encode_lists(&small);
        assert!(!is_wrapped(&bytes) && bytes.len() < WRAP_BYTES);
        let doubled: BucketLists = (periodic.iter())
            .map(|pairs| vec![pairs[0].clone(); 2])
            .collect();
        let (bytes, _) = encode_lists(&doubled);
        assert!(!is_wrapped(&bytes));
        assert_eq!(LocatorBucket::decode(&bytes).unwrap().lists, Lists::Packed);
        let (bytes, _) = encode_lists(&periodic);
        assert!(is_wrapped(&bytes));
        assert!(LocatorBucket::lend(&bytes, |bucket| Ok(bucket.layer.is_some())).unwrap());
        assert_lists(&bytes, &periodic, &mut draws);
        // Damage: a cut or longer frame, another size or second word, or a packed bucket inside.
        let mut bytes = plain_bucket(&periodic, Lists::Raw);
        wrap_bucket(&mut bytes, 0);
        let refused = |bytes: &[u8]| LocatorBucket::lend(bytes, |_| Ok(())).is_err();
        assert!(!refused(&bytes));
        assert!(refused(&bytes[..bytes.len() - 1]));
        assert!(refused(&[&bytes[..], &[0]].concat()));
        for (at, change) in [(0, 1u8), (4, 1), (9, 0x10)] {
            let mut changed = bytes.clone();
            changed[at] ^= change;
            assert!(refused(&changed), "byte {at}");
        }
        let mut forced = (WRAPPED | bytes.len() as u32).to_le_bytes().to_vec();
        forced.extend_from_slice(&bytes[4..8]);
        forced.extend_from_slice(&zstd::bulk::compress(&bytes, PACKED_LEVEL).unwrap());
        assert!(is_wrapped(&forced) && refused(&forced));
    }

    /// The word-at-a-time scans of packed streams agree with decoding each varint: sums of list
    /// lengths of one to five bytes, skips that end inside, at and past a word, and zero lengths
    /// or cut streams are refused.
    #[test]
    fn varint_scans_exact() {
        let mut draws = rng(0x9ac6);
        for _ in 0..200 {
            let codes: Vec<u32> = (0..draws.random_range(1..80))
                .map(|_| match draws.random_range(0..10) {
                    0 => draws.random::<u32>().max(1),
                    1 => draws.random_range(128..20_000),
                    _ => draws.random_range(1..128),
                })
                .collect();
            let mut stream = Vec::new();
            let mut ends = vec![0];
            for &code in &codes {
                stream.extend_from_slice(&code.encode_var_vec());
                ends.push(stream.len());
            }
            let from = draws.random_range(0..codes.len());
            let count = draws.random_range(0..=codes.len() - from);
            let sum: u64 = codes[from..from + count]
                .iter()
                .map(|&c| u64::from(c))
                .sum();
            let at = ends[from];
            assert_eq!(
                sum_lengths(&stream, at, count),
                Some((sum, ends[from + count]))
            );
            assert_eq!(skip_varints(&stream, at, count), Some(ends[from + count]));
            assert_eq!(skip_varints(&stream, 0, codes.len() + 1), None);
            assert_eq!(sum_lengths(&stream, 0, codes.len() + 1), None);
        }
        let mut stream = vec![1u8; 16];
        stream[11] = 0;
        assert_eq!(sum_lengths(&stream, 0, 16), None);
        assert_eq!(sum_lengths(&stream, 0, 11), Some((11, 11)));
        assert_eq!(skip_varints(&stream, 0, 16), Some(16));
    }

    /// Packed lists read back exactly whatever their bins: the largest values, falling lists and
    /// lists of other lengths than the one before.
    #[test]
    fn packed_values_exact() {
        let mut draws = rng(0x9ac5);
        let mut lists: BucketLists = vec![
            vec![
                vec![u32::MAX],
                vec![0],
                vec![u32::MAX - 1, u32::MAX],
                vec![5, 3],
                vec![7],
                vec![7],
            ],
            vec![vec![1, 2, 3], vec![1, 2, 3], vec![9], vec![u32::MAX, 0, 1]],
        ];
        lists.extend((0..40).map(|_| {
            (0..draws.random_range(1..30))
                .map(|_| {
                    let length = draws.random_range(1..4);
                    (0..length).map(|_| draws.random::<u32>()).collect()
                })
                .collect()
        }));
        let seed_pairs: Vec<u32> = lists.iter().map(|pairs| pairs.len() as u32).collect();
        let pair_locations: Vec<u32> = lists.iter().flatten().map(|l| l.len() as u32).collect();
        let locations: Vec<u32> = lists.iter().flatten().flatten().copied().collect();
        let mut bytes = vec![3];
        assert!(pack_lists(
            &seed_pairs,
            &pair_locations,
            &locations,
            1 << 20,
            &mut bytes
        ));
        assert_lists(&bytes[1..], &lists, &mut draws);
    }

    /// Buckets of mostly simple seeds, as of short plasmids or metagenome contigs: a share of
    /// simple seeds, of bin zero or of wide bins, among seeds of several pairs or bins.
    fn simple_lists(draws: &mut rand::rngs::StdRng, seeds: usize, simple: f64) -> BucketLists {
        let wide = draws.random_bool(0.5);
        let bin = |draws: &mut rand::rngs::StdRng| match (wide, draws.random_range(0..4)) {
            (_, 0) => 0,
            (true, _) => draws.random_range(0..1 << 20),
            (false, _) => draws.random_range(0..20),
        };
        (0..seeds)
            .map(|_| {
                if draws.random_bool(simple) {
                    return vec![vec![bin(draws)]];
                }
                let common = bin(draws);
                (0..draws.random_range(1..12))
                    .map(|_| match draws.random_range(0..6) {
                        0..3 => vec![common],
                        3 => vec![common, common + 1 + draws.random_range(0..9)],
                        _ => vec![bin(draws)],
                    })
                    .collect()
            })
            .collect()
    }

    /// Layered buckets read back exactly in every way and never exceed the plain bucket: all
    /// simple, one simple seed, mostly simple, with raw, shared or packed other seeds.
    #[test]
    fn layered_lists_exact() {
        let mut draws = rng(0x1a7e);
        let mut layered = 0usize;
        for (case, (seeds, simple)) in [(1, 1.0), (2, 0.5), (40, 1.0), (300, 0.9), (300, 0.6)]
            .into_iter()
            .enumerate()
        {
            for _ in 0..6 {
                let lists = simple_lists(&mut draws, seeds, simple);
                let (bytes, raw) = encode_lists(&lists);
                let mut plain_bytes = Vec::new();
                let flat = flat_lists(&lists);
                let scratch = &mut Vec::new();
                encode_plain(&flat.0, &flat.1, &flat.2, &mut plain_bytes, scratch, true);
                assert!(bytes.len() <= plain_bytes.len().min(raw), "case {case}");
                layered +=
                    usize::from(LocatorBucket::lend(&bytes, |b| Ok(b.layer.is_some())).unwrap());
                assert_lists(&bytes, &lists, &mut draws);
            }
        }
        assert!(layered >= 20, "{layered}");
        // Reads append after what the outputs already hold, as a merge of several buckets does.
        let lists = simple_lists(&mut draws, 200, 0.8);
        let (bytes, _) = encode_lists(&lists);
        let inner = plain(&bytes);
        let bucket = LocatorBucket::decode(&inner).unwrap();
        let (mut seed_pairs, mut offsets, mut values) = (vec![9], vec![1], vec![7]);
        bucket
            .decode_all_range(3, 150, &mut seed_pairs, &mut offsets, &mut values)
            .unwrap();
        let counts: Vec<u32> = lists[3..150]
            .iter()
            .map(|pairs| pairs.len() as u32)
            .collect();
        assert_eq!(seed_pairs, [&[9][..], &counts].concat());
        let flat: Vec<u32> = lists[3..150].iter().flatten().flatten().copied().collect();
        assert_eq!(values, [&[7][..], &flat].concat());
        let mut end = 1;
        let ends: Vec<usize> = (lists[3..150].iter().flatten())
            .map(|list| {
                end += list.len();
                end
            })
            .collect();
        assert_eq!(offsets, [&[1][..], &ends].concat());
        let items: Vec<(u32, usize, usize)> = (0..200).step_by(3).map(|p| (p, 0, 1)).collect();
        let (mut offsets, mut values) = (vec![1], vec![7]);
        bucket
            .decode_selected_cursor(&items, &[0], &mut offsets, &mut values)
            .unwrap();
        let firsts: Vec<u32> = (0..200)
            .step_by(3)
            .flat_map(|p| lists[p][0].clone())
            .collect();
        assert_eq!(values, [&[7][..], &firsts].concat());
        assert_eq!(offsets.len(), items.len() + 1);
        // Every seed simple, the first and last simple, and simple seeds of escaped bins.
        let mut escaped: BucketLists = (0..200u32).map(|seed| vec![vec![seed % 7]]).collect();
        escaped[3] = vec![vec![u32::MAX]];
        escaped[150] = vec![vec![1 << 30]];
        escaped[100] = vec![vec![2, 9], vec![2, 9], vec![4]];
        for lists in [
            escaped.clone(),
            escaped[..100].to_vec(),
            escaped[100..].to_vec(),
        ] {
            let (bytes, _) = encode_lists(&lists);
            assert_lists(&bytes, &lists, &mut draws);
        }
    }

    /// The flat seed pairs, pair lengths and values of these lists.
    fn flat_lists(lists: &BucketLists) -> (Vec<u32>, Vec<u32>, Vec<u32>) {
        let seed_pairs = lists.iter().map(|pairs| pairs.len() as u32).collect();
        let lengths = lists
            .iter()
            .flatten()
            .map(|list| list.len() as u32)
            .collect();
        let values = lists.iter().flatten().flatten().copied().collect();
        (seed_pairs, lengths, values)
    }

    /// A posting table in memory, as a seeds file holds it.
    #[derive(Debug, Default)]
    struct Table(Vec<Vec<u8>>);

    impl PostingSource for Table {
        fn posting(
            &self,
            id: u32,
            visit: &mut dyn FnMut(Posting<'_>),
        ) -> Result<Option<Posting<'_>>, IndexError> {
            let damaged = || IndexError::format("posting");
            let bytes = self.0.get(id as usize).ok_or_else(damaged)?;
            let (mut bounds, mut values) = (Vec::new(), Vec::new());
            decode_posting(bytes, &mut bounds, &mut values).ok_or_else(damaged)?;
            visit(Posting {
                bounds: &bounds,
                values: &values,
            });
            Ok(None)
        }
    }

    /// The posting ids of the seeds of `lists` that are not simple, each named at `share`, with
    /// equal lists sharing one posting of `table`.
    fn name_lists(
        draws: &mut rand::rngs::StdRng,
        lists: &BucketLists,
        share: f64,
        table: &mut Table,
    ) -> Vec<u32> {
        let mut ids = crate::FastMap::default();
        let mut bytes = Vec::new();
        (lists.iter())
            .map(|pairs| {
                let simple = pairs.len() == 1 && pairs[0].len() == 1;
                if simple || !draws.random_bool(share) {
                    return NO_POSTING;
                }
                let lengths: Vec<u32> = pairs.iter().map(|list| list.len() as u32).collect();
                let values: Vec<u32> = pairs.iter().flatten().copied().collect();
                bytes.clear();
                encode_posting(&lengths, &values, &mut Vec::new(), &mut bytes);
                *ids.entry(bytes.clone()).or_insert_with(|| {
                    table.0.push(bytes.clone());
                    table.0.len() as u32 - 1
                })
            })
            .collect()
    }

    /// Postings decode to their lists and end where they do; cut or longer ones are refused.
    #[test]
    fn postings_round_trip() {
        let mut draws = rng(0x9057);
        let (mut pairs, mut values) = (Vec::new(), Vec::new());
        for lists in [
            bucket_lists(&mut draws, 40, true),
            simple_lists(&mut draws, 40, 0.0),
        ] {
            for seed in &lists {
                let lengths: Vec<u32> = seed.iter().map(|list| list.len() as u32).collect();
                let flat: Vec<u32> = seed.iter().flatten().copied().collect();
                let mut bytes = vec![7];
                encode_posting(&lengths, &flat, &mut Vec::new(), &mut bytes);
                bytes.push(3);
                assert_eq!(posting_end(&bytes, 1), Some(bytes.len() - 1));
                let posting = &bytes[1..bytes.len() - 1];
                decode_posting(posting, &mut pairs, &mut values).unwrap();
                assert_eq!(values, flat);
                let ends: Vec<u32> = (seed.iter())
                    .scan(0, |end, list| {
                        *end += list.len() as u32;
                        Some(*end)
                    })
                    .collect();
                assert_eq!(pairs, [&[0][..], &ends].concat());
                let mut joined = vec![9];
                decode_joined(posting, &mut joined).unwrap();
                let lists = [9, seed.len() as u32];
                assert_eq!(joined, [&lists[..], &pairs, &flat].concat());
                let cut = &posting[..posting.len() - 1];
                assert!(decode_joined(cut, &mut Vec::new()).is_none());
                assert!(decode_joined(&bytes[1..], &mut Vec::new()).is_none());
                assert!(
                    decode_posting(&posting[..posting.len() - 1], &mut pairs, &mut values)
                        .is_none()
                );
                assert!(decode_posting(&bytes[1..], &mut pairs, &mut values).is_none());
                assert!(posting_end(&posting[..posting.len() - 1], 0).is_none());
            }
        }
        assert!(decode_posting(&[0], &mut pairs, &mut values).is_none());
        assert!(decode_posting(&[1, 0], &mut pairs, &mut values).is_none());
        assert!(decode_joined(&[1, 0], &mut Vec::new()).is_none());
    }

    /// Buckets whose seeds name postings read back exactly in every way, wrapped or not, with or
    /// without plain seeds beside them; without their table, the named seeds fail to read.
    #[test]
    fn named_lists_exact() {
        let mut draws = rng(0x4a3ed);
        let mut chosen = 0usize;
        for (case, (seeds, simple, share)) in [
            (1, 0.0, 1.0),
            (2, 0.5, 1.0),
            (40, 0.6, 0.5),
            (300, 0.8, 0.9),
            (300, 0.3, 1.0),
            (120, 0.0, 0.2),
        ]
        .into_iter()
        .enumerate()
        {
            for round in 0..6 {
                let lists = match round % 2 {
                    0 => simple_lists(&mut draws, seeds, simple),
                    _ => bucket_lists(&mut draws, seeds, true),
                };
                let mut table = Table::default();
                let ids = name_lists(&mut draws, &lists, share, &mut table);
                let (seed_pairs, lengths, values) = flat_lists(&lists);
                let mut bytes = Vec::new();
                let scratch = &mut Vec::new();
                encode_locator_bucket(&seed_pairs, &lengths, &values, &ids, &mut bytes, scratch);
                let named = LocatorBucket::lend_with(&bytes, Some(&table), |bucket| {
                    Ok(bucket.layer.is_some_and(|layer| layer.named.is_some()))
                });
                chosen += usize::from(named.unwrap());
                assert_named(&bytes, &lists, &mut draws, Some(&table));
                if ids.iter().all(|&id| id == NO_POSTING) {
                    continue;
                }
                let mut direct = Vec::new();
                encode_named((&seed_pairs, &lengths, &values), &ids, &mut direct, scratch);
                assert_named(&direct, &lists, &mut draws, Some(&table));
                let unread =
                    LocatorBucket::lend(&direct, |bucket| bucket.for_each(|_, _, _| Ok(())));
                assert!(unread.is_err(), "case {case}");
            }
        }
        assert!(chosen >= 10, "{chosen}");
    }

    /// Damaged named buckets are refused: cut or longer, an id past the table, or fewer named
    /// seeds than ids.
    #[test]
    fn named_damage_refused() {
        let mut draws = rng(0x4a3ee);
        let lists = simple_lists(&mut draws, 150, 0.5);
        let mut table = Table::default();
        let ids = name_lists(&mut draws, &lists, 0.7, &mut table);
        let (seed_pairs, lengths, values) = flat_lists(&lists);
        let mut bytes = Vec::new();
        encode_named(
            (&seed_pairs, &lengths, &values),
            &ids,
            &mut bytes,
            &mut Vec::new(),
        );
        let bytes = plain(&bytes);
        let refused = |bytes: &[u8], table: &Table| {
            LocatorBucket::lend_with(bytes, Some(table), |bucket| {
                bucket.for_each(|_, _, _| Ok(()))?;
                bucket.decode_all_range(0, 150, &mut Vec::new(), &mut Vec::new(), &mut Vec::new())
            })
            .is_err()
        };
        assert!(!refused(&bytes, &table));
        assert!(refused(&bytes[..bytes.len() - 1], &table));
        assert!(refused(&[&bytes[..], &[0]].concat(), &table));
        let short = Table(table.0[..table.0.len() - 1].to_vec());
        assert!(refused(&bytes, &short));
        let mut cut = table.0.clone();
        let last = cut.len() - 1;
        cut[last].pop();
        assert!(refused(&bytes, &Table(cut)));
        let (spec, spec_len) = ValueSpec::decode(&bytes, LAYER_HEADER_BYTES).unwrap();
        let (_, id_len) = ValueSpec::decode(&bytes, LAYER_HEADER_BYTES + spec_len).unwrap();
        let start = LAYER_HEADER_BYTES + spec_len + id_len;
        let simple = count_ones(&bytes[start..], 0, 150);
        let flags = 150 + spec.bit_len(simple).unwrap();
        let others = 150 - simple;
        let first = (0..others)
            .find(|&other| read_bits(&bytes[start..], flags + other, 1) == 1)
            .unwrap();
        let mut changed = bytes.clone();
        let bit = flags + first;
        changed[start + (bit / 8) as usize] ^= 1 << (bit % 8);
        assert!(refused(&changed, &table));
    }

    /// A layered bucket of `lists` without a frame around it.
    fn layered_bucket(lists: &BucketLists) -> Vec<u8> {
        let (seed_pairs, lengths, values) = flat_lists(lists);
        let mut bytes = Vec::new();
        encode_layered(&seed_pairs, &lengths, &values, &mut bytes, &mut Vec::new());
        plain(&bytes)
    }

    /// Damaged layered buckets are refused: cut or longer, other flags, a nested layer, a frame
    /// inside, or other seeds that are more or fewer than the seeds that are not simple.
    #[test]
    fn layered_damage_refused() {
        let mut draws = rng(0x1a7f);
        let lists = simple_lists(&mut draws, 120, 0.7);
        let bytes = layered_bucket(&lists);
        let refused = |bytes: &[u8]| {
            LocatorBucket::lend(bytes, |bucket| {
                bucket.for_each(|_, _, _| Ok(()))?;
                bucket.decode_all_range(0, 120, &mut Vec::new(), &mut Vec::new(), &mut Vec::new())
            })
            .is_err()
        };
        assert!(!refused(&bytes));
        assert!(refused(&bytes[..bytes.len() - 1]));
        assert!(refused(&[&bytes[..], &[0]].concat()));
        let seeds = u32_at(&bytes, 0).unwrap() & !LAYER_FLAG;
        for first in [seeds + 1, seeds - 1, 0] {
            let mut changed = bytes.clone();
            changed[..4].copy_from_slice(&(LAYER_FLAG | first).to_le_bytes());
            assert!(refused(&changed), "{first} seeds");
        }
        // A simple seed more or fewer than the other bucket holds.
        let (_, spec_len) = ValueSpec::decode(&bytes, LAYER_HEADER_BYTES).unwrap();
        let flags = LAYER_HEADER_BYTES + spec_len;
        let mut flipped = bytes.clone();
        flipped[flags] ^= 1;
        assert!(refused(&flipped));
        // A layer around a layer, or around a wrapped bucket.
        let simple: BucketLists = (0..50u32).map(|seed| vec![vec![seed]]).collect();
        let inner = layered_bucket(&simple);
        let mut nested = bytes.clone();
        let (seed_pairs, lengths, values) = flat_lists(&lists);
        let mut outer = Vec::new();
        encode_layered(&seed_pairs, &lengths, &values, &mut outer, &mut Vec::new());
        let start = plain(&outer).len() - inner_bytes(&lists).len();
        nested.truncate(start);
        nested.extend_from_slice(&inner);
        assert!(refused(&nested));
        let mut framed = inner_bytes(&lists);
        wrap_bucket(&mut framed, 0);
        if is_wrapped(&framed) {
            let mut wrapped = bytes[..start].to_vec();
            wrapped.extend_from_slice(&framed);
            assert!(refused(&wrapped));
        }
    }

    /// The plain bucket of the seeds of `lists` that are not simple.
    fn inner_bytes(lists: &BucketLists) -> Vec<u8> {
        let others: BucketLists = (lists.iter())
            .filter(|pairs| pairs.len() > 1 || pairs[0].len() > 1)
            .cloned()
            .collect();
        let (seed_pairs, lengths, values) = flat_lists(&others);
        let mut bytes = Vec::new();
        encode_plain(
            &seed_pairs,
            &lengths,
            &values,
            &mut bytes,
            &mut Vec::new(),
            false,
        );
        bytes
    }

    /// Word-wise bit counts agree with counting each bit, from any start and past the end.
    #[test]
    fn counts_match_bits() {
        let mut draws = rng(0xc0c0);
        for _ in 0..2_000 {
            let bits: Vec<u8> = (0..draws.random_range(0..80))
                .map(|_| draws.random())
                .collect();
            let total = bits.len() as u64 * 8;
            let start = draws.random_range(0..=total + 9);
            let count = draws.random_range(0..=total + 130 - start.min(total));
            let naive = (start..start + count)
                .filter(|&bit| read_bits(&bits, bit, 1) == 1)
                .count() as u64;
            assert_eq!(count_ones(&bits, start, count), naive, "{start} {count}");
        }
    }

    /// A packed bucket whose small stream decodes to more than `SPARE_BYTES` of lists frees all
    /// its buffers after the read; an ordinary bucket leaves them for the next read.
    #[test]
    fn oversized_scratch_released() {
        let kept = || SPARE.with_borrow(PackedLists::kept_bytes);
        let read = |seed_pairs: &[u32], pair_locations: &[u32], locations: &[u32]| {
            let mut bytes = Vec::new();
            assert!(pack_lists(
                seed_pairs,
                pair_locations,
                locations,
                SPARE_BYTES,
                &mut bytes
            ));
            let bucket = LocatorBucket::decode(&bytes).unwrap();
            let mut out = Vec::new();
            bucket.locations(0, 0, &mut out).unwrap();
            assert_eq!(out, &locations[..pair_locations[0] as usize]);
        };
        // About a million bytes of stream, but four times as many of decoded values.
        let values: Vec<u32> = (0..1_100_000).collect();
        read(&[1], &[values.len() as u32], &values);
        assert_eq!(kept(), 0);
        read(&[2], &[3, 2], &[5, 9, 11, 5, 9]);
        let small = kept();
        assert!(small > 0 && small <= SPARE_BYTES, "{small}");
        read(&[1], &[values.len() as u32], &values);
        assert_eq!(kept(), 0);
    }

    fn select_reference(bits: &[u8], start: u64, count: u64, index: u64, one: bool) -> Option<u64> {
        let mut seen = 0u64;
        for offset in 0..count {
            let bit = read_bits(bits, start + offset, 1) == 1;
            if bit == one {
                if seen == index {
                    return Some(offset);
                }
                seen += 1;
            }
        }
        None
    }

    #[test]
    fn select_matches_reference() {
        // Test select_in_word on edge words and random patterns.
        let mut draws = rng(0x5e1ec7);
        for word in [
            1u64,
            1u64 << 63,
            u64::MAX,
            0x5555_5555_5555_5555,
            0xaaaa_aaaa_aaaa_aaaa,
            0x8000_0001_0000_0001,
        ]
        .into_iter()
        .chain((0..200).map(|_| draws.random::<u64>()))
        {
            let mut rank = 0u32;
            for bit in 0..64u32 {
                if (word >> bit) & 1 == 1 {
                    assert_eq!(
                        select_in_word(word, rank),
                        bit,
                        "word={word:#x} rank={rank}"
                    );
                    rank += 1;
                }
            }
        }

        // Test full `select` across arbitrary start bit offsets, lengths, both polarities,
        // and past-end zero extension.
        let mut data = vec![0u8; 40];
        for byte in &mut data {
            *byte = draws.random();
        }
        for start in [0u64, 1, 7, 8, 13, 63, 64, 65, 127, 128, 290] {
            for count in [0u64, 1, 2, 7, 8, 31, 63, 64, 65, 128, 150, 200] {
                for one in [true, false] {
                    for index in [0u64, 1, 2, 5, 31, 32, 63, 64, 99, 150] {
                        assert_eq!(
                            select(&data, start, count, index, one),
                            select_reference(&data, start, count, index, one),
                            "start={start} count={count} index={index} one={one}"
                        );
                    }
                }
            }
        }
    }
}
