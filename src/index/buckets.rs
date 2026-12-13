//! The two bucket encodings of the seeds file: a sketch bucket holds the check values and color set
//! ids of its stored seeds; a locator bucket holds, in the same order, their seed locations.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::IndexError;
use super::bits::{BitWriter, bits_needed, read_bits, u32_at};
use std::mem::MaybeUninit;

const SKETCH_HEADER_BYTES: usize = 8;
const LOCATOR_HEADER_BYTES: usize = 12;
const MAX_ESCAPES: usize = (1 << 24) - 1;
/// Limit the stack histogram to eight kibibytes and sort larger values instead.
const HISTOGRAM_SIZE: usize = 2048;
/// Minimum Elias-Fano group size at which `SketchBucket::find` switches from linear scan to binary
/// search over the sorted low parts of the group.
const GROUP_BINARY_SEARCH_MIN: u64 = 8;

/// Smallest little-endian byte width (1..=4) that represents `value`.
#[inline]
fn bytes_for_value(value: u32) -> u32 {
    if value <= u32::from(u8::MAX) {
        1
    } else if value <= u32::from(u16::MAX) {
        2
    } else if value <= 0x00ff_ffff {
        3
    } else {
        4
    }
}

/// Packs `(width, escapes, escape_bytes)` into the 32-bit bucket header word:
/// bits 0..24 hold `escapes`, bits 24..30 hold `width` (`0..=32`), and bits 30..32 hold
/// `escape_bytes - 1` (`0..=3` for 1..=4 byte escaped values).
#[inline]
fn pack_header(width: u32, escapes: usize, escape_bytes: u32) -> u32 {
    debug_assert!(width <= 32);
    debug_assert!(escapes <= MAX_ESCAPES);
    debug_assert!((1..=4).contains(&escape_bytes));
    ((escape_bytes - 1) << 30) | (width << 24) | escapes as u32
}

/// Unpacks `(width, escapes, escape_bytes)` from the 32-bit bucket header word.
#[inline]
fn unpack_header(packed: u32) -> (u32, u32, u32) {
    let escape_bytes = (packed >> 30) + 1;
    let width = (packed >> 24) & 0x3f;
    let escapes = packed & 0x00ff_ffff;
    (width, escapes, escape_bytes)
}

/// Appends the low `escape_bytes` (1..=4) little-endian bytes of `value` to `out`.
#[inline]
fn push_le_var(out: &mut Vec<u8>, value: u32, escape_bytes: u32) {
    out.extend_from_slice(&value.to_le_bytes()[..escape_bytes as usize]);
}

/// Reads an `escape_bytes`-byte (1..=4) little-endian `u32` at `offset` in `bytes`.
#[inline]
fn read_le_var(bytes: &[u8], offset: usize, escape_bytes: u32) -> u32 {
    match escape_bytes {
        1 => u32::from(bytes.get(offset).copied().unwrap_or(0)),
        2 => bytes
            .get(offset..offset + 2)
            .map_or(0, |s| u32::from(u16::from_le_bytes([s[0], s[1]]))),
        3 => bytes
            .get(offset..offset + 3)
            .map_or(0, |s| u32::from_le_bytes([s[0], s[1], s[2], 0])),
        _ => u32_at(bytes, offset).unwrap_or(0),
    }
}

/// The header and length checks keep every escape index inside the bucket.
#[inline]
fn decoded_value(bytes: &[u8], header: usize, value: u64, direct: u64, escape_bytes: u8) -> u32 {
    if value < direct {
        return value as u32;
    }
    let at = header + usize::from(escape_bytes) * (value - direct) as usize;
    read_le_var(bytes, at, u32::from(escape_bytes))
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
    scratch.clear();
    scratch.extend(seeds.iter().map(|&(_, id)| id));
    let (width, escapes, escape_bytes) = choose_width_in(scratch);
    let count = seeds.len() as u64;
    let (high_bits, low_bits) = check_split(count, check_bits);
    let bits = (1u64 << high_bits) + count * u64::from(1 + low_bits + width);
    out.reserve_exact(
        SKETCH_HEADER_BYTES + escapes * escape_bytes as usize + bits.div_ceil(8) as usize,
    );
    out.extend_from_slice(&(seeds.len() as u32).to_le_bytes());
    out.extend_from_slice(&pack_header(width, escapes, escape_bytes).to_le_bytes());
    let direct = (1u64 << width) - escapes as u64;
    if escapes > 0 {
        for &(_, id) in seeds {
            if u64::from(id) >= direct {
                push_le_var(out, id, escape_bytes);
            }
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
    let mut escaped = 0u64;
    for &(_, id) in seeds {
        if u64::from(id) < direct {
            writer.push(u64::from(id), width);
        } else {
            writer.push(direct + escaped, width);
            escaped += 1;
        }
    }
    writer.finish();
}

/// A decoded view of one sketch bucket.
#[derive(Clone, Copy, Debug)]
pub struct SketchBucket<'a> {
    bytes: &'a [u8],
    bits: &'a [u8],
    seeds: u32,
    width: u32,
    escapes: u32,
    escape_bytes: u8,
    /// Bits of the low part of a check value.
    low_bits: u32,
    /// Bits of the unary high parts: one per seed and one per possible high part.
    upper_bits: u64,
}

impl<'a> SketchBucket<'a> {
    /// Checks the header and size of a bucket; empty bytes are an empty bucket.
    pub(crate) fn decode(bytes: &'a [u8], check_bits: u32) -> Result<Self, IndexError> {
        if bytes.is_empty() {
            let (high_bits, low_bits) = check_split(0, check_bits);
            return Ok(Self {
                bytes,
                bits: bytes,
                seeds: 0,
                width: 0,
                escapes: 0,
                escape_bytes: 1,
                low_bits,
                upper_bits: 1 << high_bits,
            });
        }
        let damaged = || IndexError::format("seeds sketch bucket");
        let seeds = u32_at(bytes, 0).ok_or_else(damaged)?;
        let packed = u32_at(bytes, 4).ok_or_else(damaged)?;
        let (width, escapes, escape_bytes) = unpack_header(packed);
        let (high_bits, low_bits) = check_split(u64::from(seeds), check_bits);
        let upper_bits = u64::from(seeds) + (1 << high_bits);
        let bits_count = upper_bits + u64::from(seeds) * u64::from(low_bits + width);
        let escape_table_bytes = u64::from(escape_bytes) * u64::from(escapes);
        let expected = SKETCH_HEADER_BYTES as u64 + escape_table_bytes + bits_count.div_ceil(8);
        if seeds == 0
            || width > 32
            || u64::from(escapes) > (1u64 << width)
            || (escapes == 0 && escape_bytes != 1)
            || expected != bytes.len() as u64
        {
            return Err(damaged());
        }
        let bits_start = SKETCH_HEADER_BYTES + escape_table_bytes as usize;
        Ok(Self {
            bytes,
            bits: &bytes[bits_start..],
            seeds,
            width,
            escapes,
            escape_bytes: escape_bytes as u8,
            low_bits,
            upper_bits,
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
        if self.seeds == 0 {
            return None;
        }
        let bits = self.bits;
        let low_bits = self.low_bits;
        let group = check >> low_bits;
        if group >= self.upper_bits - u64::from(self.seeds) {
            return None;
        }
        let (start_place, group_len) = select_zero_run(bits, self.upper_bits, group)?;
        let wanted = check & ((1u64 << low_bits) - 1);
        let low_stride = u64::from(low_bits);
        if group_len < GROUP_BINARY_SEARCH_MIN {
            for place in start_place..start_place + group_len {
                let low = read_bits(bits, self.upper_bits + place * low_stride, low_bits);
                if low >= wanted {
                    let place = place as u32;
                    return (low == wanted).then(|| (place, self.color_set(place)));
                }
            }
            return None;
        }
        let mut lo = 0u64;
        let mut hi = group_len;
        while lo < hi {
            let mid = lo + (hi - lo) / 2;
            let place = start_place + mid;
            let low = read_bits(bits, self.upper_bits + place * low_stride, low_bits);
            match low.cmp(&wanted) {
                std::cmp::Ordering::Less => lo = mid + 1,
                std::cmp::Ordering::Greater => hi = mid,
                std::cmp::Ordering::Equal => {
                    let place = place as u32;
                    return Some((place, self.color_set(place)));
                }
            }
        }
        None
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
    pub fn color_set(&self, place: u32) -> u32 {
        let start = self.upper_bits + u64::from(self.seeds) * u64::from(self.low_bits);
        let value = read_bits(
            self.bits,
            start + u64::from(place) * u64::from(self.width),
            self.width,
        );
        let direct = (1u64 << self.width) - u64::from(self.escapes);
        decoded_value(
            self.bytes,
            SKETCH_HEADER_BYTES,
            value,
            direct,
            self.escape_bytes,
        )
    }

    /// Walks every seed in the bucket in ascending order in `O(seeds)` time, calling
    /// `visit(place, check, color_set_id)`.
    pub fn for_each_seed(&self, mut visit: impl FnMut(u32, u64, u32)) {
        let width = u64::from(self.width);
        let width_mask = mask_bits(self.width);
        let direct = (1u64 << self.width) - u64::from(self.escapes);
        let mut color_bit = self.upper_bits + u64::from(self.seeds) * u64::from(self.low_bits);
        self.for_each_check(|place, check| {
            let value = read_masked(self.bits, color_bit, width_mask);
            color_bit += width;
            let color = decoded_value(
                self.bytes,
                SKETCH_HEADER_BYTES,
                value,
                direct,
                self.escape_bytes,
            );
            visit(place, check, color);
        });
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

/// The id width, escape count, and escaped-value byte width (1..=4) with the fewest bits for
/// these values.
fn choose_width_in(values: &mut [u32]) -> (u32, usize, u32) {
    let Some(&maximum) = values.iter().max() else {
        return (0, 0, 1);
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
    // Every candidate width is smaller than the direct width, so slots <= maximum.
    best_width(values.len(), maximum, |direct, _| {
        suffix[direct as usize] as usize
    })
}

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
    let escape_bytes = bytes_for_value(max_u32);
    let escape_bits = u64::from(escape_bytes) * 8;
    let mut best = (bits_needed(max), 0usize, 1u32);
    let mut best_cost = count as u64 * u64::from(best.0);
    for width in 0..best.0 {
        let base_cost = count as u64 * u64::from(width);
        if base_cost >= best_cost {
            break;
        }
        let slots = 1u64 << width;
        let max_escapes = ((best_cost - 1 - base_cost) / escape_bits)
            .min(slots)
            .min(count.min(MAX_ESCAPES) as u64) as usize;
        // Find the least fixed point. Each escape takes one more direct code.
        let mut escapes = 0;
        while escapes <= max_escapes {
            let needed = at_least(slots - escapes as u64, escapes);
            if needed == escapes {
                let cost = base_cost + escape_bits * escapes as u64;
                (best, best_cost) = ((width, escapes, escape_bytes), cost);
                break;
            }
            escapes = needed;
        }
    }
    best
}

/// Appends the locator bucket of the seeds of one sketch bucket, in its order. `seed_pairs`
/// holds the entries of each seed's color set, `pair_locations` the seed locations of each such
/// pair of seed and entry (at least one), and `locations` the values of all, in order.
pub(crate) fn encode_locator_bucket(
    seed_pairs: &[u32],
    pair_locations: &[u32],
    locations: &[u32],
    out: &mut Vec<u8>,
    scratch: &mut Vec<u32>,
) {
    if seed_pairs.is_empty() {
        return;
    }
    scratch.clear();
    scratch.extend_from_slice(locations);
    let (width, escapes, escape_bytes) = choose_width_in(scratch);
    let bits = pair_locations.len() as u64 + locations.len() as u64 * u64::from(1 + width);
    out.reserve_exact(
        LOCATOR_HEADER_BYTES + escapes * escape_bytes as usize + bits.div_ceil(8) as usize,
    );
    out.extend_from_slice(&(pair_locations.len() as u32).to_le_bytes());
    out.extend_from_slice(&(locations.len() as u32).to_le_bytes());
    out.extend_from_slice(&pack_header(width, escapes, escape_bytes).to_le_bytes());
    let direct = (1u64 << width) - escapes as u64;
    if escapes > 0 {
        for &location in locations {
            if u64::from(location) >= direct {
                push_le_var(out, location, escape_bytes);
            }
        }
    }
    let mut writer = BitWriter::new(out);
    for counts in [seed_pairs, pair_locations] {
        for &count in counts {
            if count > 0 {
                writer.push_zeros(u64::from(count - 1));
                writer.push(1, 1);
            }
        }
    }
    let mut escaped = 0u64;
    for &location in locations {
        if u64::from(location) < direct {
            writer.push(u64::from(location), width);
        } else {
            writer.push(direct + escaped, width);
            escaped += 1;
        }
    }
    writer.finish();
}

/// A decoded view of one locator bucket.
#[derive(Clone, Copy, Debug)]
pub struct LocatorBucket<'a> {
    bytes: &'a [u8],
    bits: &'a [u8],
    pairs: u64,
    locations: u64,
    width: u32,
    escape_bytes: u8,
    direct: u64,
}

impl<'a> LocatorBucket<'a> {
    /// Checks the header and size of a bucket; empty bytes are an empty bucket.
    pub(crate) fn decode(bytes: &'a [u8]) -> Result<Self, IndexError> {
        if bytes.is_empty() {
            return Ok(Self {
                bytes,
                bits: bytes,
                pairs: 0,
                locations: 0,
                width: 0,
                escape_bytes: 1,
                direct: 0,
            });
        }
        let damaged = || IndexError::format("seeds locator bucket");
        let pairs = u64::from(u32_at(bytes, 0).ok_or_else(damaged)?);
        let locations = u64::from(u32_at(bytes, 4).ok_or_else(damaged)?);
        let packed = u32_at(bytes, 8).ok_or_else(damaged)?;
        let (width, escapes, escape_bytes) = unpack_header(packed);
        let bits = pairs + locations * (1 + u64::from(width));
        let escape_table_bytes = u64::from(escape_bytes) * u64::from(escapes);
        let expected = LOCATOR_HEADER_BYTES as u64 + escape_table_bytes + bits.div_ceil(8);
        if width > 32
            || u64::from(escapes) > (1u64 << width)
            || (escapes == 0 && escape_bytes != 1)
            || pairs > locations
            || expected != bytes.len() as u64
        {
            return Err(damaged());
        }
        let bits_start = LOCATOR_HEADER_BYTES + escape_table_bytes as usize;
        Ok(Self {
            bytes,
            bits: &bytes[bits_start..],
            pairs,
            locations,
            width,
            escape_bytes: escape_bytes as u8,
            direct: (1u64 << width) - u64::from(escapes),
        })
    }

    #[inline]
    pub(crate) fn location_at(&self, index: u64) -> u32 {
        let bit = self.pairs + self.locations + index * u64::from(self.width);
        let value = read_bits(self.bits, bit, self.width);
        decoded_value(
            self.bytes,
            LOCATOR_HEADER_BYTES,
            value,
            self.direct,
            self.escape_bytes,
        )
    }

    /// Appends the seed location values of the seed at `place` in the entry at `rank` of its
    /// color set, or fails when the bucket holds no such pair.
    #[cfg(test)]
    pub fn locations(&self, place: u32, rank: u32, out: &mut Vec<u32>) -> Result<(), IndexError> {
        let missing = || IndexError::format("seeds locator bucket misses a seed location");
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
        let flags = self.pairs;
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

    /// Calls `visit(rank, values)` with the seed location values of the seed at `place` in the
    /// entry at each of `ranks` (ascending) of its color set, read with one cursor over the
    /// pairs of the seed, so the flags before it are scanned once. `values` is the buffer they
    /// are read into. Fails when the bucket holds no such pair.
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

    pub(crate) fn location_ranges(
        &self,
        place: u32,
        ranks: impl IntoIterator<Item = u32>,
        mut visit: impl FnMut(u32, std::ops::Range<u64>),
    ) -> Result<(), IndexError> {
        let missing = || IndexError::format("seeds locator bucket misses a seed location");
        let first_pair = match place.checked_sub(1) {
            None => 0,
            Some(before) => {
                select(self.bits, 0, self.pairs, u64::from(before), true).ok_or_else(missing)? + 1
            }
        };
        let rest = self.pairs.checked_sub(first_pair).ok_or_else(missing)?;
        let seed_end =
            first_pair + select(self.bits, first_pair, rest, 0, true).ok_or_else(missing)?;
        let flags = self.pairs;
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
        let (mut place, mut rank) = (0u32, 0u32);
        let mut pair = 0u64;
        for index in 0..self.locations {
            let value = self.location_at(index);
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
        if place_start >= place_end {
            return Ok(());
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
        let width = u64::from(self.width);
        let width_mask = mask_bits(self.width);
        let direct = self.direct;
        let mut flag_bit = self.pairs + first_location;
        let flags_end = self.pairs + self.locations;
        let mut value_bit = flags_end + first_location * width;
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
                    let value = read_masked(self.bits, value_bit, width_mask);
                    value_bit += width;
                    out_values.push(decoded_value(
                        self.bytes,
                        LOCATOR_HEADER_BYTES,
                        value,
                        direct,
                        self.escape_bytes,
                    ));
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
        if items.is_empty() {
            return Ok(());
        }
        let missing = || IndexError::format("seeds locator bucket misses a seed location");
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

/// The first seed and length of a nonempty unary group.
#[inline(always)]
fn select_zero_run(bits: &[u8], upper_bits: u64, group: u64) -> Option<(u64, u64)> {
    if group == 0 {
        let length = count_ones_run(bits, 0, upper_bits);
        return (length > 0).then_some((0, length));
    }
    let mut left = group;
    let mut offset = 0;
    while offset < upper_bits {
        let raw = read_word_padded(bits, (offset / 8) as usize);
        let width = (upper_bits - offset).min(64) as u32;
        let zeros = !raw & mask_bits(width);
        let count = u64::from(zeros.count_ones());
        if left > count {
            left -= count;
            offset += 64;
            continue;
        }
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
                return None;
            }
            length = u64::from(tail.trailing_ones().min(available));
        }
        if length == u64::from(available) && start + length < upper_bits {
            length += count_ones_run(bits, start + length, upper_bits);
        }
        return (length > 0).then_some((start - group, length));
    }
    None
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
            &mut bytes,
            &mut Vec::new(),
        );
        let bucket = LocatorBucket::decode(&bytes[3..]).unwrap();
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
        assert!(LocatorBucket::decode(&bytes[4..]).is_err());
    }

    fn choose_width_naive(ids: &[u32]) -> (u32, usize, u32) {
        if ids.is_empty() {
            return (0, 0, 1);
        }
        let mut sorted = ids.to_vec();
        sorted.sort_unstable();
        let count = sorted.len();
        let max_u32 = sorted[count - 1];
        let max = u64::from(max_u32);
        let escape_bytes = bytes_for_value(max_u32);
        let escape_bits = u64::from(escape_bytes) * 8;
        let mut best = (bits_needed(max), 0, 1u32);
        let mut best_cost = count as u64 * u64::from(best.0);
        for width in 0..best.0 {
            let slots = 1u64 << width;
            for escapes in 0..=count.min(MAX_ESCAPES) {
                let cost = count as u64 * u64::from(width) + escape_bits * escapes as u64;
                if cost >= best_cost || escapes as u64 > slots {
                    break;
                }
                let direct = slots - escapes as u64;
                if escapes == count || u64::from(sorted[count - 1 - escapes]) < direct {
                    (best, best_cost) = ((width, escapes, escape_bytes), cost);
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
    fn choose_width_matches_naive_on_adversarial_and_random() {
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
    fn variable_width_escapes_round_trip_all_boundaries() {
        let boundaries: &[(u32, u32)] = &[
            (255, 1),
            (256, 2),
            (65_535, 2),
            (65_536, 3),
            (0x00ff_ffff, 3),
            (0x0100_0000, 4),
            (u32::MAX, 4),
        ];
        for &(outlier, expected_escape_bytes) in boundaries {
            // 64 zeros plus 2 outliers force compact escapes at `expected_escape_bytes`.
            let mut ids = vec![0u32; 64];
            ids[11] = outlier;
            ids[53] = outlier.saturating_sub(1).max(16);
            let (width, escapes, escape_bytes) = choose_width_in(&mut ids.clone());
            assert!(escapes >= 1, "outlier={outlier}");
            assert_eq!(escape_bytes, expected_escape_bytes, "outlier={outlier}");
            assert!(width <= 8);

            // SketchBucket round-trip & header inspection.
            let seeds: Vec<(u64, u32)> = ids
                .iter()
                .enumerate()
                .map(|(i, &id)| ((i as u64) * 37 + 5, id))
                .collect();
            let mut sbytes = Vec::new();
            encode_sketch_bucket(&seeds, 20, &mut sbytes, &mut Vec::new());
            let packed = u32_at(&sbytes, 4).unwrap();
            let (dec_w, dec_e, dec_eb) = unpack_header(packed);
            assert_eq!(
                (dec_w, dec_e as usize, dec_eb),
                (width, escapes, escape_bytes)
            );
            let sbucket = SketchBucket::decode(&sbytes, 20).unwrap();
            for (place, &(check, id)) in seeds.iter().enumerate() {
                assert_eq!(sbucket.find(check), Some((place as u32, id)));
                assert_eq!(sbucket.color_set(place as u32), id);
            }

            // LocatorBucket round-trip & header inspection.
            let seed_pairs = vec![1u32; ids.len()];
            let pair_locations = vec![1u32; ids.len()];
            let mut lbytes = Vec::new();
            encode_locator_bucket(
                &seed_pairs,
                &pair_locations,
                &ids,
                &mut lbytes,
                &mut Vec::new(),
            );
            let lpacked = u32_at(&lbytes, 8).unwrap();
            let (lw, le, leb) = unpack_header(lpacked);
            assert_eq!((lw, le as usize, leb), (width, escapes, escape_bytes));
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
        assert_eq!(unpack_header(u32_at(&bytes, 4).unwrap()), (0, 0, 1));
        let bucket = SketchBucket::decode(&bytes, 16).unwrap();
        for (place, &(check, id)) in zero_seeds.iter().enumerate() {
            assert_eq!(bucket.find(check), Some((place as u32, id)));
        }
        // Reject non-canonical escape_bytes when escapes == 0.
        let mut bad = bytes.clone();
        bad[7] |= 0x40;
        assert!(SketchBucket::decode(&bad, 16).is_err());

        // Edge case: every entry escaped (e.g. width=1, escapes=2 on 2 large distinct values?
        // width=1 has slots=2, escapes=2 -> direct=0; check manually constructed valid all-escaped
        // buckets of width=0..2).
        let all_escaped_seeds = vec![(10u64, 255u32)];
        let mut buf = Vec::new();
        encode_sketch_bucket(&all_escaped_seeds, 16, &mut buf, &mut Vec::new());
        assert_eq!(
            SketchBucket::decode(&buf, 16).unwrap().find(10),
            Some((0, 255))
        );
        // Empty locator bucket.
        let mut empty_loc = Vec::new();
        encode_locator_bucket(&[], &[], &[], &mut empty_loc, &mut Vec::new());
        assert!(empty_loc.is_empty());
        assert!(LocatorBucket::decode(&empty_loc).is_ok());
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
            for group in 0..=lengths.len() as u64 {
                let position = if group == 0 {
                    0
                } else {
                    select(&bits, 0, upper, group - 1, false).unwrap() + 1
                };
                let length = count_ones_run(&bits, position, upper);
                let expected = (length > 0).then_some((position - group, length));
                assert_eq!(select_zero_run(&bits, upper, group), expected);
                #[cfg(target_arch = "x86_64")]
                if std::arch::is_x86_feature_detected!("popcnt") {
                    // SAFETY: the CPU supports popcnt.
                    assert_eq!(unsafe { zero_run_popcnt(&bits, upper, group) }, expected);
                }
            }
        }
    }

    #[test]
    fn sketch_find_word_scan_and_binary_search_match_dense_groups() {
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
    fn locator_buckets_compress_outliers_losslessly() {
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
        let bucket = LocatorBucket::decode(&bytes).unwrap();
        let mut decoded = Vec::new();
        bucket
            .for_each(|_, _, value| {
                decoded.push(value);
                Ok(())
            })
            .unwrap();
        assert_eq!(decoded, locations);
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
    fn select_matches_reference_exhaustively() {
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
