//! The two bucket encodings of the seeds file: a sketch bucket holds the check values and color set
//! ids of its stored seeds; a locator bucket holds, in the same order, their seed locations.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::IndexError;
use super::bits::{BitWriter, bits_needed, read_bits, u32_at};

const SKETCH_HEADER_BYTES: usize = 8;
const LOCATOR_HEADER_BYTES: usize = 12;
const MAX_ESCAPES: usize = (1 << 24) - 1;

/// Appends the sketch bucket of `seeds`, as (check value, color set id) with check values of
/// `check_bits` bits, ascending and distinct. An empty bucket has no bytes. Check values are
/// stored as Elias-Fano lists: the high part of each in unary, the low part at a fixed width.
pub(crate) fn encode_sketch_bucket(seeds: &[(u64, u32)], check_bits: u32, out: &mut Vec<u8>) {
    if seeds.is_empty() {
        return;
    }
    let ids: Vec<u32> = seeds.iter().map(|(_, id)| *id).collect();
    let (width, escapes) = choose_width(&ids);
    out.extend_from_slice(&(seeds.len() as u32).to_le_bytes());
    out.extend_from_slice(&((width << 24) | escapes as u32).to_le_bytes());
    let direct = (1u64 << width) - escapes as u64;
    let mut escaped = 0u64;
    let mut values = Vec::with_capacity(ids.len());
    for &id in &ids {
        if u64::from(id) < direct {
            values.push(u64::from(id));
        } else {
            values.push(direct + escaped);
            escaped += 1;
            out.extend_from_slice(&id.to_le_bytes());
        }
    }
    let (high_bits, low_bits) = check_split(seeds.len() as u64, check_bits);
    let mut writer = BitWriter::new(out);
    let mut group = 0u64;
    for (check, _) in seeds {
        while group < check >> low_bits {
            writer.push(0, 1);
            group += 1;
        }
        writer.push(1, 1);
    }
    for _ in group..1 << high_bits {
        writer.push(0, 1);
    }
    for (check, _) in seeds {
        writer.push(*check, low_bits);
    }
    for value in values {
        writer.push(value, width);
    }
    writer.finish();
}

/// A decoded view of one sketch bucket.
#[derive(Clone, Copy, Debug)]
pub struct SketchBucket<'a> {
    bytes: &'a [u8],
    seeds: u32,
    width: u32,
    escapes: u32,
    /// Bits of the low part of a check value.
    low_bits: u32,
    /// Bits of the unary high parts: one per seed and one per possible high part.
    upper_bits: u64,
}

impl<'a> SketchBucket<'a> {
    /// Checks the header and size of a bucket; empty bytes are an empty bucket.
    pub(crate) fn decode(bytes: &'a [u8], check_bits: u32) -> Result<Self, IndexError> {
        let damaged = || IndexError::format("seeds sketch bucket");
        let seeds = if bytes.is_empty() {
            0
        } else {
            u32_at(bytes, 0).ok_or_else(damaged)?
        };
        let packed = u32_at(bytes, 4).unwrap_or_default();
        let (width, escapes) = (packed >> 24, packed & 0x00ff_ffff);
        let (high_bits, low_bits) = check_split(u64::from(seeds), check_bits);
        let upper_bits = u64::from(seeds) + (1 << high_bits);
        let bucket = Self {
            bytes,
            seeds,
            width,
            escapes,
            low_bits,
            upper_bits,
        };
        if bytes.is_empty() {
            return Ok(bucket);
        }
        let bits = upper_bits + u64::from(seeds) * u64::from(low_bits + width);
        let expected = (SKETCH_HEADER_BYTES as u64 + 4 * u64::from(escapes)) + bits.div_ceil(8);
        if seeds == 0
            || width > 32
            || u64::from(escapes) > 1u64 << width
            || expected != bytes.len() as u64
        {
            return Err(damaged());
        }
        Ok(bucket)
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
    pub fn find(&self, check: u64) -> Option<(u32, u32)> {
        let bits = self.bits();
        let group = check >> self.low_bits;
        // The seeds of a high part follow the zero that ends the group before it.
        let mut position = match group.checked_sub(1) {
            None => 0,
            Some(before) => select(bits, 0, self.upper_bits, before, false)? + 1,
        };
        let mut place = position.checked_sub(group)?;
        let wanted = check & ((1 << self.low_bits) - 1);
        while position < self.upper_bits && read_bits(bits, position, 1) == 1 {
            let low = self.low_part(place);
            if low >= wanted {
                let place = place as u32;
                return (low == wanted).then(|| (place, self.color_set(place)));
            }
            (place, position) = (place + 1, position + 1);
        }
        None
    }

    /// The check value of the seed at `place`.
    pub fn check(&self, place: u32) -> u64 {
        let place = u64::from(place);
        let position = select(self.bits(), 0, self.upper_bits, place, true).unwrap_or(place);
        ((position - place) << self.low_bits) | self.low_part(place)
    }

    fn low_part(&self, place: u64) -> u64 {
        let bit = self.upper_bits + place * u64::from(self.low_bits);
        read_bits(self.bits(), bit, self.low_bits)
    }

    /// The color set id of the seed at `place`.
    pub fn color_set(&self, place: u32) -> u32 {
        let start = self.upper_bits + u64::from(self.seeds) * u64::from(self.low_bits);
        let value = read_bits(
            self.bits(),
            start + u64::from(place) * u64::from(self.width),
            self.width,
        );
        let direct = (1u64 << self.width) - u64::from(self.escapes);
        if value < direct {
            return value as u32;
        }
        // The size check of `decode` keeps every escaped id inside the bucket.
        let at = SKETCH_HEADER_BYTES + 4 * (value - direct) as usize;
        u32_at(self.bytes, at).unwrap_or_default()
    }

    fn bits(&self) -> &'a [u8] {
        let start = SKETCH_HEADER_BYTES + 4 * self.escapes as usize;
        self.bytes.get(start..).unwrap_or_default()
    }
}

/// The high and low bits of the check values of a bucket of `seeds` seeds: about log2(seeds)
/// high bits, so the unary high parts cost at most three bits per seed.
fn check_split(seeds: u64, check_bits: u32) -> (u32, u32) {
    let high_bits = bits_needed(seeds).min(check_bits);
    (high_bits, check_bits - high_bits)
}

/// The id width and escape count with the fewest bits for these values.
fn choose_width(ids: &[u32]) -> (u32, usize) {
    if ids.is_empty() {
        return (0, 0);
    }
    let mut sorted = ids.to_vec();
    sorted.sort_unstable();
    let count = sorted.len();
    let max = u64::from(sorted[count - 1]);
    let mut best = (bits_needed(max), 0);
    let mut best_cost = count as u64 * u64::from(best.0);
    for width in 0..best.0 {
        let base_cost = count as u64 * u64::from(width);
        if base_cost >= best_cost {
            break;
        }
        let slots = 1u64 << width;
        let max_escapes = ((best_cost - 1 - base_cost) / 32)
            .min(slots)
            .min(count.min(MAX_ESCAPES) as u64) as usize;
        // Least fixed point of f(e) = count(v >= slots - e): any valid escape count e* >= f(e)
        // monotonically, so jumping directly via partition_point finds the unique minimum.
        let mut escapes = count - sorted.partition_point(|&id| u64::from(id) < slots);
        while escapes <= max_escapes {
            let direct = slots - escapes as u64;
            if escapes == count || u64::from(sorted[count - 1 - escapes]) < direct {
                let cost = base_cost + 32 * escapes as u64;
                (best, best_cost) = ((width, escapes), cost);
                break;
            }
            let cut = sorted[..count - escapes].partition_point(|&id| u64::from(id) < direct);
            escapes = count - cut;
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
) {
    if seed_pairs.is_empty() {
        return;
    }
    let (width, escapes) = choose_width(locations);
    out.extend_from_slice(&(pair_locations.len() as u32).to_le_bytes());
    out.extend_from_slice(&(locations.len() as u32).to_le_bytes());
    out.extend_from_slice(&((width << 24) | escapes as u32).to_le_bytes());
    let direct = (1u64 << width) - escapes as u64;
    if escapes > 0 {
        for &location in locations {
            if u64::from(location) >= direct {
                out.extend_from_slice(&location.to_le_bytes());
            }
        }
    }
    let mut writer = BitWriter::new(out);
    for counts in [seed_pairs, pair_locations] {
        for &count in counts {
            for flag in 1..=count {
                writer.push(u64::from(flag == count), 1);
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
                direct: 0,
            });
        }
        let damaged = || IndexError::format("seeds locator bucket");
        let pairs = u64::from(u32_at(bytes, 0).ok_or_else(damaged)?);
        let locations = u64::from(u32_at(bytes, 4).ok_or_else(damaged)?);
        let packed = u32_at(bytes, 8).ok_or_else(damaged)?;
        let (width, escapes) = (packed >> 24, packed & 0x00ff_ffff);
        let bits = pairs + locations * (1 + u64::from(width));
        let escape_bytes = 4 * u64::from(escapes);
        let expected = LOCATOR_HEADER_BYTES as u64 + escape_bytes + bits.div_ceil(8);
        if width > 32
            || u64::from(escapes) > (1u64 << width)
            || pairs > locations
            || expected != bytes.len() as u64
        {
            return Err(damaged());
        }
        let bits_start = LOCATOR_HEADER_BYTES + 4 * escapes as usize;
        Ok(Self {
            bytes,
            bits: &bytes[bits_start..],
            pairs,
            locations,
            width,
            direct: (1u64 << width) - u64::from(escapes),
        })
    }

    #[inline]
    fn location_at(&self, index: u64) -> u32 {
        let bit = self.pairs + self.locations + index * u64::from(self.width);
        let value = read_bits(self.bits, bit, self.width);
        if value < self.direct {
            return value as u32;
        }
        // The size check of `decode` keeps every escaped value inside the bucket.
        let at = LOCATOR_HEADER_BYTES + 4 * (value - self.direct) as usize;
        u32_at(self.bytes, at).unwrap_or_default()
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
            values.clear();
            for index in first..=last {
                values.push(self.location_at(index));
            }
            visit(rank, values);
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
}

/// Bit position (0..64) of the 0-based `rank`-th set bit in `word`.
#[inline]
#[cfg(all(target_arch = "x86_64", target_feature = "bmi2"))]
fn select_in_word(word: u64, rank: u32) -> u32 {
    // SAFETY: `bmi2` target feature is enabled at compile time.
    unsafe { std::arch::x86_64::_pdep_u64(1u64 << rank, word) }.trailing_zeros()
}

/// Branchless broadword (SWAR) bit position (0..64) of the 0-based `rank`-th set bit in `word`.
#[inline]
#[cfg(not(all(target_arch = "x86_64", target_feature = "bmi2")))]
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
fn mask_bits(width: u32) -> u64 {
    if width >= 64 {
        u64::MAX
    } else {
        (1u64 << width) - 1
    }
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
            encode_sketch_bucket(&seeds, check_bits, &mut bytes);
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
        encode_locator_bucket(&seed_pairs, &pair_locations, &locations, &mut bytes);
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

    fn choose_width_naive(ids: &[u32]) -> (u32, usize) {
        if ids.is_empty() {
            return (0, 0);
        }
        let mut sorted = ids.to_vec();
        sorted.sort_unstable();
        let count = sorted.len();
        let max = u64::from(sorted[count - 1]);
        let mut best = (bits_needed(max), 0);
        let mut best_cost = count as u64 * u64::from(best.0);
        for width in 0..best.0 {
            let slots = 1u64 << width;
            for escapes in 0..=count.min(MAX_ESCAPES) {
                let cost = count as u64 * u64::from(width) + 32 * escapes as u64;
                if cost >= best_cost || escapes as u64 > slots {
                    break;
                }
                let direct = slots - escapes as u64;
                if escapes == count || u64::from(sorted[count - 1 - escapes]) < direct {
                    (best, best_cost) = ((width, escapes), cost);
                    break;
                }
            }
        }
        best
    }

    #[test]
    fn choose_width_matches_naive_on_adversarial_and_random() {
        let edge_cases: Vec<Vec<u32>> = vec![
            vec![],
            vec![0],
            vec![0, 0, 0],
            vec![1],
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
            assert_eq!(choose_width(case), choose_width_naive(case), "{case:?}");
        }
        let mut draws = rng(0xc005e);
        for _ in 0..300 {
            let len = draws.random_range(1..250);
            let mode = draws.random_range(0..4);
            let values: Vec<u32> = (0..len)
                .map(|_| match mode {
                    0 => match draws.random_range(0..25) {
                        0 => draws.random_range(100_000..u32::MAX),
                        _ => draws.random_range(0..64),
                    },
                    1 => draws.random_range(0..32),
                    2 => draws.random_range(0..1 << 16),
                    _ => match draws.random_range(0..6) {
                        0 => draws.random_range(0..16),
                        1 => draws.random_range(12..20),
                        _ => draws.random_range(0..1024),
                    },
                })
                .collect();
            assert_eq!(choose_width(&values), choose_width_naive(&values));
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
        encode_locator_bucket(&seed_pairs, &pair_locations, &locations, &mut bytes);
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
