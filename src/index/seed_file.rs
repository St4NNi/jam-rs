//! The seeds of an index file (stages 1 and 2), before its manifest: a bucket table and overflow
//! filter in RAM, the sketch part with main and overflow tiers and color sets, and the optional
//! locator part with locations and contig tables.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::IndexError;
use super::bits::{u32_at, u64_at};
use super::buckets::{LocatorBucket, SketchBucket};
use super::contig_table::ContigTable;
use super::pages::PartTable;
use super::{MAX_BUCKET_BITS, MIN_BUCKET_BITS};
use crate::storage::{ReadAt, read_exact_ahead, will_need_ranges};
use integer_encoding::VarInt;
use std::ops::Range;
use std::sync::Arc;

/// Bits of a seed's hash stored within one tier (bucket bits, then check value).
pub const TIER_KEY_BITS: u32 = 44;

/// Bits of a tagged seed key: bit 44 selects the overflow tier, bits 0..44 hold the tier key.
pub const SEED_KEY_BITS: u32 = TIER_KEY_BITS + 1;

/// Bit set in a tagged seed key when the hash belongs to the overflow tier (`hash >> 60 != 0`).
pub(crate) const OVERFLOW_KEY_BIT: u64 = 1u64 << TIER_KEY_BITS;

/// Mask for the 44-bit key within a tier.
const TIER_KEY_MASK: u64 = OVERFLOW_KEY_BIT - 1;

/// Bits of the 44-bit hash slice that move to the low end so the top bits select even buckets.
const KEY_TAIL_BITS: u32 = TIER_KEY_BITS - MAX_BUCKET_BITS as u32;

/// Whether a 64-bit jamhash belongs to the overflow tier (top 4 bits non-zero).
#[inline]
pub fn is_overflow_hash(hash: u64) -> bool {
    (hash >> 60) != 0
}

/// Whether a tagged seed key belongs to the overflow tier.
#[inline]
pub fn is_overflow_key(key: u64) -> bool {
    (key & OVERFLOW_KEY_BIT) != 0
}

/// The 44-bit key within its tier for a tagged seed key.
#[inline]
pub fn tier_key(key: u64) -> u64 {
    key & TIER_KEY_MASK
}

/// Tags a 44-bit tier key with its tier flag.
#[inline]
pub fn tagged_key(overflow: bool, raw: u64) -> u64 {
    (u64::from(overflow) << TIER_KEY_BITS) | (raw & TIER_KEY_MASK)
}

/// The 45-bit tagged key of a seed or query k-mer hash:
/// - Main tier (`hash >> 60 == 0`): bit 44 is 0, bits 0..44 hold bits 4..48 from the MSB
///   (bits 59..16), rotated so uniform lower bits select buckets.
/// - Overflow tier (`hash >> 60 != 0`): bit 44 is 1, bits 0..44 hold bits 0..44 from the MSB
///   (bits 63..20), rotated so uniform lower bits select buckets.
#[inline]
pub fn seed_key(hash: u64) -> u64 {
    if is_overflow_hash(hash) {
        let top = hash >> (64 - TIER_KEY_BITS);
        let tail = top >> (TIER_KEY_BITS - KEY_TAIL_BITS);
        let raw = ((top << KEY_TAIL_BITS) & TIER_KEY_MASK) | tail;
        OVERFLOW_KEY_BIT | raw
    } else {
        let top = (hash >> (64 - 4 - TIER_KEY_BITS)) & TIER_KEY_MASK;
        let tail = top >> (TIER_KEY_BITS - KEY_TAIL_BITS);
        ((top << KEY_TAIL_BITS) & TIER_KEY_MASK) | tail
    }
}

pub(crate) const MAGIC: [u8; 16] = *b"jam seeds\0\0\0\0\0\0\0";
pub(crate) const VERSION: u32 = 1;
/// Bytes of the seeds file header.
pub const SEED_HEADER_BYTES: usize = 384;
pub(crate) const HEADER_BYTES: u64 = SEED_HEADER_BYTES as u64;
/// Pages from 64 bytes (for tests) to 64 KiB, so a start within a page fits 16 bits.
pub(crate) const PAGE_BITS: Range<u32> = 6..17;
/// Sections in file order:
/// 0: bucket tables
/// 1: main sketch buckets
/// 2: overflow sketch buckets
/// 3: overflow Bloom filter
/// 4: color set offsets
/// 5: color sets
/// 6: main locator buckets
/// 7: overflow locator buckets
/// 8: contig tables
pub(crate) const SECTIONS: usize = 9;
pub(crate) const VERSION_AT: usize = 16;
pub(crate) const BUCKET_BITS_AT: usize = 20;
pub(crate) const OVERFLOW_BUCKET_BITS_AT: usize = 21;
pub(crate) const KEY_BITS_AT: usize = 22;
pub(crate) const PAGE_BITS_AT: usize = 23;
pub(crate) const ENTRIES_AT: usize = 24;
const MAIN_SEEDS_AT: usize = 32;
const OVERFLOW_SEEDS_AT: usize = 40;
const COLOR_SETS_AT: usize = 48;
pub(crate) const PAGES_AT: usize = 64;
pub(crate) const SECTIONS_AT: usize = 80;
/// Where the CRC-32 of each section lies in the header.
pub(crate) const CRCS_AT: usize = SECTIONS_AT + 16 * SECTIONS;
/// Where the offset and bytes of the manifest (u64 each) and its CRC-32 lie in the header.
pub(crate) const MANIFEST_AT: usize = CRCS_AT + 4 * SECTIONS;
/// Where the CRC-32 of the header bytes before it lies.
pub(crate) const HEADER_CRC_AT: usize = SEED_HEADER_BYTES - 4;
/// The most bytes that one mapping of a source lends to the reads of buckets and color sets.
const MAP_BYTES: u64 = 64 << 20;
/// Bytes of the CRC-32 that ends every non-empty bucket, color set and contig table.
pub(crate) const UNIT_CHECK_BYTES: usize = 4;

/// Bits of the in-RAM split-block Bloom filter per overflow seed (1.75 bytes per overflow seed).
const OVERFLOW_FILTER_BITS_PER_SEED: u64 = 14;
/// Bytes per 256-bit Bloom block (8 little-endian u32 words).
const BLOOM_BLOCK_BYTES: usize = 32;
/// Odd multipliers that pick one bit in each word of a 256-bit split-block Bloom filter.
const BLOOM_SALTS: [u32; 8] = [
    0x47b6_137b,
    0x4497_4d91,
    0x8824_ad5b,
    0xa2b7_289d,
    0x7054_95c7,
    0x2df1_424b,
    0x9efc_4947,
    0x5c6b_fb31,
];

/// Compact in-RAM split-block Bloom filter over 44-bit overflow tier keys.
#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub(crate) struct OverflowFilter {
    blocks: Vec<[u32; 8]>,
}

impl OverflowFilter {
    /// An empty filter sized for `overflow_seeds` keys (0 blocks when there are none).
    pub(crate) fn new(overflow_seeds: u64) -> Self {
        let blocks = Self::block_count(overflow_seeds);
        Self {
            blocks: vec![[0u32; 8]; blocks],
        }
    }

    /// Number of 256-bit blocks for `overflow_seeds` keys.
    pub(crate) fn block_count(overflow_seeds: u64) -> usize {
        if overflow_seeds == 0 {
            0
        } else {
            overflow_seeds
                .saturating_mul(OVERFLOW_FILTER_BITS_PER_SEED)
                .div_ceil(256)
                .max(1) as usize
        }
    }

    /// Inserts a 44-bit overflow tier key.
    #[inline]
    pub(crate) fn insert(&mut self, raw_key: u64) {
        if self.blocks.is_empty() {
            return;
        }
        let (block, bits) = bloom_place(raw_key, self.blocks.len());
        let words = &mut self.blocks[block];
        for (word, bit) in words.iter_mut().zip(bits) {
            *word |= bit;
        }
    }

    /// Returns whether `raw_key` may be in the overflow tier; never returns false for a stored key.
    #[inline]
    pub(crate) fn may_hold(&self, raw_key: u64) -> bool {
        if self.blocks.is_empty() {
            return false;
        }
        let (block, bits) = bloom_place(raw_key, self.blocks.len());
        let words = &self.blocks[block];
        let mut ok = true;
        for index in 0..8 {
            ok &= (words[index] & bits[index]) != 0;
        }
        ok
    }

    /// Encodes the filter as little-endian words.
    pub(crate) fn encode(&self) -> Vec<u8> {
        let mut out = Vec::with_capacity(self.blocks.len() * BLOOM_BLOCK_BYTES);
        for block in &self.blocks {
            for word in block {
                out.extend_from_slice(&word.to_le_bytes());
            }
        }
        out
    }

    /// Decodes a filter for `overflow_seeds` keys from `bytes`.
    pub(crate) fn decode(bytes: &[u8], overflow_seeds: u64) -> Result<Self, IndexError> {
        let expected = Self::block_count(overflow_seeds);
        if bytes.len() != expected * BLOOM_BLOCK_BYTES {
            return Err(IndexError::format("seeds overflow filter"));
        }
        let mut blocks = Vec::with_capacity(expected);
        for chunk in bytes.chunks_exact(BLOOM_BLOCK_BYTES) {
            let (words, _) = chunk.as_chunks::<4>();
            let block = std::array::from_fn(|i| u32::from_le_bytes(words[i]));
            blocks.push(block);
        }
        Ok(Self { blocks })
    }
}

#[inline]
fn bloom_place(raw_key: u64, blocks: usize) -> (usize, [u32; 8]) {
    let mixed = raw_key.wrapping_mul(0x9e37_79b9_7f4a_7c15);
    let block = ((u128::from(mixed) * u128::from(blocks as u64)) >> 64) as usize;
    let low = (mixed as u32) ^ ((mixed >> 32) as u32);
    let bits = BLOOM_SALTS.map(|salt| 1u32 << (low.wrapping_mul(salt) >> 27));
    (block, bits)
}

/// The id of a distinct color set; small ids belong to frequent sets.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash, PartialOrd, Ord)]
pub struct ColorSetId(pub u32);

/// One stored bin and strand of a seed occurrence.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash, PartialOrd, Ord)]
pub struct SeedLocation {
    /// Bin within the entry: the seed starts in bases `bin << bin_bits` onward.
    pub bin: u32,
    /// The canonical k-mer is the reverse complement of the contig strand.
    pub reverse: bool,
}

impl SeedLocation {
    /// The stored value: bin shifted left by one, strand in the low bit.
    pub fn value(self) -> u32 {
        (self.bin << 1) | u32::from(self.reverse)
    }

    /// The seed location of a stored value.
    pub fn from_value(value: u32) -> Self {
        Self {
            bin: value >> 1,
            reverse: value & 1 == 1,
        }
    }
}

/// A stored seed of the sketch part: where its seed locations lie, and its color set.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct StoredSeed {
    /// Its bucket within its tier.
    pub bucket: u32,
    /// Its place among the stored seeds of the bucket.
    pub place: u32,
    /// Its color set.
    pub color_set: ColorSetId,
    /// Whether the seed lies in the overflow tier (`hash >> 60 != 0`).
    pub overflow: bool,
}

/// The color sets that one lookup needs, read together.
#[derive(Clone, Debug, Default)]
pub struct ColorSets {
    ids: Vec<ColorSetId>,
    /// Where each set starts in `entries`, and one more for the end.
    starts: Vec<usize>,
    entries: Vec<u32>,
}

impl ColorSets {
    /// Joins color sets read in parts, whose ids ascend from part to part.
    pub fn concat(parts: Vec<ColorSets>) -> Self {
        let mut joined = Self {
            starts: vec![0],
            ..Self::default()
        };
        for part in parts {
            let offset = joined.entries.len();
            joined.ids.extend(part.ids);
            joined
                .starts
                .extend(part.starts[1..].iter().map(|start| offset + start));
            joined.entries.extend(part.entries);
        }
        joined
    }

    /// The entries of a color set, ascending, or `None` when it was not read.
    pub fn entries(&self, id: ColorSetId) -> Option<&[u32]> {
        let index = self.ids.binary_search(&id).ok()?;
        self.entries.get(self.starts[index]..self.starts[index + 1])
    }
}

/// An open seeds file, read by offset from a local file or S3.
pub struct SeedFile {
    source: Arc<dyn ReadAt>,
    /// The header as read when the file was opened.
    header: [u8; SEED_HEADER_BYTES],
    bucket_bits: u32,
    overflow_bucket_bits: u32,
    entries: u64,
    main_seeds: u64,
    overflow_seeds: u64,
    color_sets: u64,
    sections: [Range<u64>; SECTIONS],
    #[cfg(test)]
    crcs: [u32; SECTIONS],
    /// The bytes of the manifest and their CRC-32.
    manifest: (Range<u64>, u32),
    sketch: PartTable,
    overflow_sketch: Option<PartTable>,
    overflow_filter: OverflowFilter,
    locators: Option<PartTable>,
    overflow_locators: Option<PartTable>,
    /// Where the contig table of each entry starts in the file, then where the last one ends;
    /// empty without the locator part.
    table_starts: Vec<u64>,
    /// The most bytes of one lent span, `MAP_BYTES`.
    map_bytes: u64,
}

impl SeedFile {
    /// Reads and checks the header, and reads the bucket tables and overflow filter into RAM.
    pub fn open(source: Arc<dyn ReadAt>) -> Result<Self, IndexError> {
        let mut header = [0u8; SEED_HEADER_BYTES];
        source.read_exact_at(0, &mut header)?;
        let (sections, crcs) = header_sections(&header)?;
        let manifest = header_manifest(&header);
        let field = |at: usize| u64_at(&header, at).unwrap_or_default();
        let page_count = |index: usize| u32_at(&header, PAGES_AT + 4 * index).unwrap_or(0) as usize;
        let bucket_bits = u32::from(header[BUCKET_BITS_AT]);
        let overflow_bucket_bits = u32::from(header[OVERFLOW_BUCKET_BITS_AT]);
        let page_bits = u32::from(header[PAGE_BITS_AT]);
        let bucket_range = u32::from(MIN_BUCKET_BITS)..=u32::from(MAX_BUCKET_BITS);
        let overflow_seeds = field(OVERFLOW_SEEDS_AT);
        let overflow_valid = if overflow_seeds == 0 {
            overflow_bucket_bits == 0
        } else {
            bucket_range.contains(&overflow_bucket_bits)
        };
        if !bucket_range.contains(&bucket_bits)
            || !overflow_valid
            || u32::from(header[KEY_BITS_AT]) != TIER_KEY_BITS
            || !PAGE_BITS.contains(&page_bits)
        {
            return Err(IndexError::format("seeds file parameters"));
        }
        check_sections(&sections, page_bits, &manifest.0, source.size())?;
        let mut table = vec![0u8; (sections[0].end - sections[0].start) as usize];
        read_exact_ahead(source.as_ref(), sections[0].start, &mut table)?;
        if crc32fast::hash(&table) != crcs[0] {
            return Err(IndexError::Checksum("seeds bucket table".into()));
        }
        let buckets = 1usize << bucket_bits;
        let overflow_buckets = if overflow_bucket_bits == 0 {
            0
        } else {
            1usize << overflow_bucket_bits
        };
        let (sketch_pages, overflow_sketch_pages, locator_pages, overflow_locator_pages) =
            (page_count(0), page_count(1), page_count(2), page_count(3));
        let mut at = 0usize;
        let sketch = PartTable::decode(
            &table[at..],
            page_bits,
            buckets,
            sketch_pages,
            sections[1].end - sections[1].start,
        )?;
        at += PartTable::encoded_bytes(buckets, sketch_pages);
        let overflow_sketch = if overflow_bucket_bits > 0 {
            let part = PartTable::decode(
                table.get(at..).unwrap_or_default(),
                page_bits,
                overflow_buckets,
                overflow_sketch_pages,
                sections[2].end - sections[2].start,
            )?;
            at += PartTable::encoded_bytes(overflow_buckets, overflow_sketch_pages);
            Some(part)
        } else {
            if overflow_sketch_pages != 0 || !sections[2].is_empty() {
                return Err(IndexError::format("seeds overflow sketch"));
            }
            None
        };
        let locators = if locator_pages > 0 {
            let part = PartTable::decode(
                table.get(at..).unwrap_or_default(),
                page_bits,
                buckets,
                locator_pages,
                sections[6].end - sections[6].start,
            )?;
            at += PartTable::encoded_bytes(buckets, locator_pages);
            Some(part)
        } else {
            None
        };
        let overflow_locators = if locators.is_some() && overflow_bucket_bits > 0 {
            let part = PartTable::decode(
                table.get(at..).unwrap_or_default(),
                page_bits,
                overflow_buckets,
                overflow_locator_pages,
                sections[7].end - sections[7].start,
            )?;
            at += PartTable::encoded_bytes(overflow_buckets, overflow_locator_pages);
            Some(part)
        } else {
            if overflow_locator_pages != 0 || !sections[7].is_empty() {
                return Err(IndexError::format("seeds overflow locators"));
            }
            None
        };
        if at != table.len() {
            return Err(IndexError::format("seeds bucket table"));
        }
        let overflow_filter = if sections[3].is_empty() {
            OverflowFilter::decode(&[], overflow_seeds)?
        } else {
            let mut filter_bytes = vec![0u8; (sections[3].end - sections[3].start) as usize];
            read_exact_ahead(source.as_ref(), sections[3].start, &mut filter_bytes)?;
            if crc32fast::hash(&filter_bytes) != crcs[3] {
                return Err(IndexError::Checksum("seeds overflow filter".into()));
            }
            OverflowFilter::decode(&filter_bytes, overflow_seeds)?
        };
        let table_starts = match locators {
            Some(_) => read_table_starts(source.as_ref(), &sections[8], field(ENTRIES_AT))?,
            None => Vec::new(),
        };
        Ok(Self {
            source,
            header,
            bucket_bits,
            overflow_bucket_bits,
            entries: field(ENTRIES_AT),
            main_seeds: field(MAIN_SEEDS_AT),
            overflow_seeds,
            color_sets: field(COLOR_SETS_AT),
            sections,
            #[cfg(test)]
            crcs,
            manifest,
            sketch,
            overflow_sketch,
            overflow_filter,
            locators,
            overflow_locators,
            table_starts,
            map_bytes: MAP_BYTES,
        })
    }

    /// The header as read when the file was opened: the size and CRC-32 of every section.
    pub fn header(&self) -> &[u8; SEED_HEADER_BYTES] {
        &self.header
    }

    /// Bits of a main-tier key that select a bucket.
    pub fn bucket_bits(&self) -> u32 {
        self.bucket_bits
    }

    /// Bits of an overflow-tier key that select a bucket, or 0 when the overflow tier is empty.
    pub fn overflow_bucket_bits(&self) -> u32 {
        self.overflow_bucket_bits
    }

    /// The bucket of a main-tier key: its top bits.
    pub fn bucket(&self, key: u64) -> u32 {
        (tier_key(key) >> (TIER_KEY_BITS - self.bucket_bits)) as u32
    }

    /// The check value of a main-tier key: its bits after the bucket bits.
    fn check(&self, key: u64) -> u64 {
        tier_key(key) & ((1u64 << (TIER_KEY_BITS - self.bucket_bits)) - 1)
    }

    fn overflow_bucket(&self, raw_key: u64) -> u32 {
        (raw_key >> (TIER_KEY_BITS - self.overflow_bucket_bits)) as u32
    }

    fn overflow_check(&self, raw_key: u64) -> u64 {
        raw_key & ((1u64 << (TIER_KEY_BITS - self.overflow_bucket_bits)) - 1)
    }

    /// Entries of the shard.
    pub fn entry_count(&self) -> u64 {
        self.entries
    }

    /// Stored seeds across both tiers: distinct seed keys.
    pub fn seed_count(&self) -> u64 {
        self.main_seeds + self.overflow_seeds
    }

    /// Stored seeds in the main tier (`hash >> 60 == 0`).
    pub fn main_seed_count(&self) -> u64 {
        self.main_seeds
    }

    /// Stored seeds in the overflow tier (`hash >> 60 != 0`).
    pub fn overflow_seed_count(&self) -> u64 {
        self.overflow_seeds
    }

    /// Whether the in-RAM overflow filter allows `key`; always true for main-tier keys.
    #[inline]
    pub fn may_hold_key(&self, key: u64) -> bool {
        if is_overflow_key(key) {
            self.overflow_filter.may_hold(tier_key(key))
        } else {
            true
        }
    }

    /// Whether the file has the locator part, which stage 2 needs.
    pub fn has_locators(&self) -> bool {
        self.locators.is_some()
    }

    /// The bytes of the sketch part in the file.
    pub fn sketch_part(&self) -> Range<u64> {
        self.sections[1].start..self.sections[5].end
    }

    /// The bytes of the locator part in the file, if it has one.
    pub fn locator_part(&self) -> Option<Range<u64>> {
        (self.locators.as_ref()).map(|_| self.sections[6].start..self.sections[8].end)
    }

    /// The contig table of an entry; an error without the locator part.
    pub fn contig_table(&self, entry: u32) -> Result<ContigTable, IndexError> {
        ContigTable::decode(&self.contig_table_bytes(entry)?)
    }

    /// The encoded contig table of an entry, as a reshard copies it.
    pub(crate) fn contig_table_bytes(&self, entry: u32) -> Result<Vec<u8>, IndexError> {
        let range = self.contig_table_range(entry)?;
        let mut bytes = vec![0u8; (range.end - range.start) as usize];
        self.source.read_exact_at(range.start, &mut bytes)?;
        let length = checked_unit(&bytes, entry, "contig table")?.len();
        bytes.truncate(length);
        Ok(bytes)
    }

    /// Tells the source that the contig table of an entry will be read soon.
    pub fn hint_contig_table(&self, entry: u32) {
        if let Ok(range) = self.contig_table_range(entry) {
            self.source.will_need(range.start, range.end - range.start);
        }
    }

    fn contig_table_range(&self, entry: u32) -> Result<Range<u64>, IndexError> {
        let starts = &self.table_starts;
        match (starts.get(entry as usize), starts.get(entry as usize + 1)) {
            (Some(&start), Some(&end)) => Ok(start..end),
            _ if starts.is_empty() => Err(IndexError::SketchOnly),
            _ => Err(IndexError::NoEntry(entry)),
        }
    }

    /// Finds the stored seed of a single 64-bit hash, checking the in-RAM overflow filter first
    /// when `hash >> 60 != 0`.
    pub fn find_hash(&self, hash: u64) -> Result<Option<StoredSeed>, IndexError> {
        let key = seed_key(hash);
        if !self.may_hold_key(key) {
            return Ok(None);
        }
        Ok(self.find_seeds(&[key])?[0])
    }

    /// Finds the stored seed of each 64-bit hash in `hashes`, in input order.
    pub fn find_hashes(&self, hashes: &[u64]) -> Result<Vec<Option<StoredSeed>>, IndexError> {
        let mut results = vec![None; hashes.len()];
        let mut active: Vec<(u64, usize)> = hashes
            .iter()
            .enumerate()
            .filter_map(|(index, &hash)| {
                let key = seed_key(hash);
                self.may_hold_key(key).then_some((key, index))
            })
            .collect();
        if active.is_empty() {
            return Ok(results);
        }
        active.sort_unstable_by_key(|&(key, _)| key);
        let mut keys: Vec<u64> = active.iter().map(|&(key, _)| key).collect();
        keys.dedup();
        let found = self.find_seeds(&keys)?;
        let mut cursor = 0usize;
        for (key, index) in active {
            while keys[cursor] < key {
                cursor += 1;
            }
            results[index] = found[cursor];
        }
        Ok(results)
    }

    /// Finds the stored seed of each tagged seed key; `keys` must ascend. Every bucket is read
    /// once, and overflow keys are tested against the in-RAM overflow filter before any overflow
    /// bucket read.
    pub fn find_seeds(&self, keys: &[u64]) -> Result<Vec<Option<StoredSeed>>, IndexError> {
        if !keys.is_sorted() {
            return Err(IndexError::Input("seed keys to look up must ascend".into()));
        }
        let split = keys.partition_point(|&key| !is_overflow_key(key));
        let main_keys = &keys[..split];
        let overflow_keys = &keys[split..];
        let mut found = vec![None; keys.len()];
        if !main_keys.is_empty() {
            let mut buckets: Vec<u32> = main_keys.iter().map(|&key| self.bucket(key)).collect();
            buckets.dedup();
            let mut next = 0usize;
            self.read_sketch_buckets(&buckets, |bucket, seeds| {
                while let Some(&key) = main_keys
                    .get(next)
                    .filter(|&&key| self.bucket(key) == bucket)
                {
                    found[next] = seeds.find(self.check(key)).map(|(place, id)| StoredSeed {
                        bucket,
                        place,
                        color_set: ColorSetId(id),
                        overflow: false,
                    });
                    next += 1;
                }
                Ok(())
            })?;
        }
        if !overflow_keys.is_empty() && self.overflow_sketch.is_some() {
            let mut candidates: Vec<(usize, u64)> = Vec::new();
            for (offset, &key) in overflow_keys.iter().enumerate() {
                let raw = tier_key(key);
                if self.overflow_filter.may_hold(raw) {
                    candidates.push((split + offset, raw));
                }
            }
            if !candidates.is_empty() {
                let mut buckets: Vec<u32> = candidates
                    .iter()
                    .map(|&(_, raw)| self.overflow_bucket(raw))
                    .collect();
                buckets.dedup();
                let mut next = 0usize;
                self.read_overflow_sketch_buckets(&buckets, |bucket, seeds| {
                    while let Some(&(out_index, raw)) = candidates
                        .get(next)
                        .filter(|&&(_, raw)| self.overflow_bucket(raw) == bucket)
                    {
                        found[out_index] =
                            seeds
                                .find(self.overflow_check(raw))
                                .map(|(place, id)| StoredSeed {
                                    bucket,
                                    place,
                                    color_set: ColorSetId(id),
                                    overflow: true,
                                });
                        next += 1;
                    }
                    Ok(())
                })?;
            }
        }
        Ok(found)
    }

    /// Reads the main sketch buckets `buckets` (ascending and distinct) and calls `visit` for each.
    pub fn read_sketch_buckets(
        &self,
        buckets: &[u32],
        mut visit: impl FnMut(u32, SketchBucket<'_>) -> Result<(), IndexError>,
    ) -> Result<(), IndexError> {
        let check_bits = TIER_KEY_BITS - self.bucket_bits;
        let ranges = Self::bucket_ranges(&self.sketch, self.sections[1].start, buckets)?;
        self.read_ranges(&ranges, |index, bytes| {
            let bytes = checked_unit(bytes, buckets[index], "sketch bucket")?;
            visit(buckets[index], SketchBucket::decode(bytes, check_bits)?)
        })
    }

    /// Reads the overflow sketch buckets `buckets` (ascending and distinct) and calls `visit`.
    pub fn read_overflow_sketch_buckets(
        &self,
        buckets: &[u32],
        mut visit: impl FnMut(u32, SketchBucket<'_>) -> Result<(), IndexError>,
    ) -> Result<(), IndexError> {
        let Some(table) = &self.overflow_sketch else {
            return if buckets.is_empty() {
                Ok(())
            } else {
                Err(IndexError::Input("no overflow sketch buckets".into()))
            };
        };
        let check_bits = TIER_KEY_BITS - self.overflow_bucket_bits;
        let ranges = Self::bucket_ranges(table, self.sections[2].start, buckets)?;
        self.read_ranges(&ranges, |index, bytes| {
            let bytes = checked_unit(bytes, buckets[index], "overflow sketch bucket")?;
            visit(buckets[index], SketchBucket::decode(bytes, check_bits)?)
        })
    }

    /// Reads the main locator buckets `buckets` (ascending and distinct) and calls `visit`.
    /// Fails when the file has no locator part.
    pub fn read_locator_buckets(
        &self,
        buckets: &[u32],
        mut visit: impl FnMut(u32, LocatorBucket<'_>) -> Result<(), IndexError>,
    ) -> Result<(), IndexError> {
        let table = self.locators.as_ref().ok_or(IndexError::SketchOnly)?;
        let ranges = Self::bucket_ranges(table, self.sections[6].start, buckets)?;
        self.read_ranges(&ranges, |index, bytes| {
            let bytes = checked_unit(bytes, buckets[index], "locator bucket")?;
            visit(buckets[index], LocatorBucket::decode(bytes)?)
        })
    }

    /// Reads the overflow locator buckets `buckets` (ascending and distinct) and calls `visit`.
    /// Fails when the file has no locator part.
    pub fn read_overflow_locator_buckets(
        &self,
        buckets: &[u32],
        mut visit: impl FnMut(u32, LocatorBucket<'_>) -> Result<(), IndexError>,
    ) -> Result<(), IndexError> {
        if self.locators.is_none() {
            return Err(IndexError::SketchOnly);
        }
        let Some(table) = &self.overflow_locators else {
            return if buckets.is_empty() {
                Ok(())
            } else {
                Err(IndexError::Input("no overflow locator buckets".into()))
            };
        };
        let ranges = Self::bucket_ranges(table, self.sections[7].start, buckets)?;
        self.read_ranges(&ranges, |index, bytes| {
            let bytes = checked_unit(bytes, buckets[index], "overflow locator bucket")?;
            visit(buckets[index], LocatorBucket::decode(bytes)?)
        })
    }

    /// Reads the color sets with these ids.
    pub fn read_color_sets(
        &self,
        ids: impl IntoIterator<Item = ColorSetId>,
    ) -> Result<ColorSets, IndexError> {
        let mut ids: Vec<ColorSetId> = ids.into_iter().collect();
        ids.sort_unstable();
        ids.dedup();
        if ids
            .last()
            .is_some_and(|id| u64::from(id.0) >= self.color_sets)
        {
            return Err(IndexError::format("color set id past the last set"));
        }
        let offsets = self.sections[4].start;
        let ranges: Vec<Range<u64>> = (ids.iter())
            .map(|id| offsets + 8 * u64::from(id.0)..offsets + 8 * u64::from(id.0) + 16)
            .collect();
        let mut set_ranges = Vec::with_capacity(ids.len());
        let sets = self.sections[5].clone();
        self.read_ranges(&ranges, |_, bytes| {
            let (start, end) = (u64_at(bytes, 0), u64_at(bytes, 8));
            let range = start
                .zip(end)
                .map(|(start, end)| sets.start + start..sets.start + end);
            let range = range.filter(|range| range.start <= range.end && range.end <= sets.end);
            set_ranges.push(range.ok_or_else(|| IndexError::format("color set offsets"))?);
            Ok(())
        })?;
        let mut read = ColorSets {
            ids,
            starts: vec![0],
            entries: Vec::new(),
        };
        self.read_ranges(&set_ranges, |index, bytes| {
            let bytes = checked_unit(bytes, read.ids[index].0, "color set")?;
            decode_color_set(bytes, self.entries, &mut read.entries)
                .ok_or_else(|| IndexError::format("color set"))?;
            read.starts.push(read.entries.len());
            Ok(())
        })?;
        Ok(read)
    }

    /// The bytes of the manifest in the file.
    pub fn manifest_range(&self) -> Range<u64> {
        self.manifest.0.clone()
    }

    /// The file ranges of `buckets` in a part that starts at `start`.
    fn bucket_ranges(
        table: &PartTable,
        start: u64,
        buckets: &[u32],
    ) -> Result<Vec<Range<u64>>, IndexError> {
        if !buckets.is_sorted_by(|a, b| a < b) {
            return Err(IndexError::Input("buckets to read must ascend".into()));
        }
        (buckets.iter())
            .map(|&bucket| {
                let range = table.range(bucket as usize).ok_or_else(|| {
                    IndexError::Input(format!("bucket {bucket} is not in this file"))
                })?;
                Ok(start + range.start..start + range.end)
            })
            .collect()
    }

    /// Reads `ranges` (ascending by start) and calls `visit(index, bytes)` for each.
    fn read_ranges(
        &self,
        ranges: &[Range<u64>],
        mut visit: impl FnMut(usize, &[u8]) -> Result<(), IndexError>,
    ) -> Result<(), IndexError> {
        let cost = self.source.read_cost();
        let (gap, limit) = (cost.join_gap(), cost.join_limit());
        let mut groups: Vec<(Range<u64>, Range<usize>)> = Vec::new();
        for (index, range) in ranges.iter().enumerate() {
            match groups.last_mut() {
                Some((joined, members))
                    if range.start <= joined.end.saturating_add(gap)
                        && range.end.max(joined.end) - joined.start <= limit =>
                {
                    joined.end = joined.end.max(range.end);
                    members.end = index + 1;
                }
                _ => groups.push((range.clone(), index..index + 1)),
            }
        }
        let mut hints: Vec<(u64, u64)> = groups.iter().map(|(r, _)| (r.start, r.end)).collect();
        will_need_ranges(self.source.as_ref(), &mut hints);
        let mut buffer = Vec::new();
        let mapped = self.lend_spans(ranges, &mut buffer, &mut visit)?;
        self.read_groups(ranges, &groups, mapped, &mut buffer, &mut visit)
    }

    fn lend_spans(
        &self,
        ranges: &[Range<u64>],
        buffer: &mut Vec<u8>,
        visit: &mut impl FnMut(usize, &[u8]) -> Result<(), IndexError>,
    ) -> Result<usize, IndexError> {
        let mut mapped = 0;
        while let Some(first) = ranges.get(mapped) {
            if first.end - first.start > self.map_bytes {
                let length = (first.end - first.start) as usize;
                if buffer.len() < length {
                    buffer.resize(length, 0);
                }
                self.source
                    .read_exact_at(first.start, &mut buffer[..length])?;
                visit(mapped, &buffer[..length])?;
                mapped += 1;
                continue;
            }
            let (mut end, mut next) = (first.end, mapped + 1);
            let fits =
                |end: u64, range: &Range<u64>| range.end.max(end) - first.start <= self.map_bytes;
            while let Some(range) = ranges.get(next).filter(|range| fits(end, range)) {
                end = end.max(range.end);
                next += 1;
            }
            let (span, length) = (mapped..next, end - first.start);
            let mut visited = Ok(());
            let mut lent = |bytes: &[u8]| {
                visited = span.clone().try_for_each(|index| {
                    let range = &ranges[index];
                    let at = (range.start - first.start) as usize;
                    visit(index, &bytes[at..at + (range.end - range.start) as usize])
                });
            };
            if !self.source.with_mapped(first.start, length, &mut lent) {
                break;
            }
            visited?;
            mapped = span.end;
        }
        Ok(mapped)
    }

    fn read_groups(
        &self,
        ranges: &[Range<u64>],
        groups: &[(Range<u64>, Range<usize>)],
        from: usize,
        buffer: &mut Vec<u8>,
        visit: &mut impl FnMut(usize, &[u8]) -> Result<(), IndexError>,
    ) -> Result<(), IndexError> {
        for (joined, members) in groups {
            if members.end <= from {
                continue;
            }
            let length = (joined.end - joined.start) as usize;
            if buffer.len() < length {
                buffer.resize(length, 0);
            }
            let read = &mut buffer[..length];
            self.source.read_exact_at(joined.start, read)?;
            let unread = members.start.max(from)..members.end;
            for index in unread {
                let range = &ranges[index];
                let at = (range.start - joined.start) as usize;
                visit(index, &read[at..at + (range.end - range.start) as usize])?;
            }
        }
        Ok(())
    }
}

#[cfg(test)]
impl SeedFile {
    /// The bytes of the contig tables section in the file.
    pub(crate) fn contig_tables(&self) -> Range<u64> {
        self.sections[8].clone()
    }

    /// The file with spans of at most `bytes` lent, so small files map many spans.
    pub(crate) fn with_map_bytes(mut self, bytes: u64) -> Self {
        self.map_bytes = bytes;
        self
    }

    /// Checks the CRC-32 of every section and of the manifest.
    pub fn verify_checksums(&self) -> Result<(), IndexError> {
        let sections = self.sections.iter().cloned().zip(self.crcs);
        for (section, crc) in sections.chain([self.manifest.clone()]) {
            if crc_of(self.source.as_ref(), section)? != crc {
                return Err(IndexError::Checksum("seeds section".into()));
            }
        }
        Ok(())
    }
}

/// The byte range and the CRC-32 of each section, from a seeds file header.
pub(crate) fn header_sections(
    header: &[u8; SEED_HEADER_BYTES],
) -> Result<([Range<u64>; SECTIONS], [u32; SECTIONS]), IndexError> {
    if header[..16] != MAGIC || u32_at(header, VERSION_AT) != Some(VERSION) {
        return Err(IndexError::format("not a seeds file of this version"));
    }
    if u32_at(header, HEADER_CRC_AT) != Some(crc32fast::hash(&header[..HEADER_CRC_AT])) {
        return Err(IndexError::Checksum("seeds header".into()));
    }
    let field = |at: usize| u64_at(header, at).unwrap_or_default();
    let sections = std::array::from_fn(|index| {
        let start = field(SECTIONS_AT + 16 * index);
        start..start.saturating_add(field(SECTIONS_AT + 8 + 16 * index))
    });
    let crcs = std::array::from_fn(|index| u32_at(header, CRCS_AT + 4 * index).unwrap_or(0));
    Ok((sections, crcs))
}

/// The bytes of the manifest and their CRC-32, from a header checked by `header_sections`.
pub(crate) fn header_manifest(header: &[u8; SEED_HEADER_BYTES]) -> (Range<u64>, u32) {
    let field = |at: usize| u64_at(header, at).unwrap_or_default();
    let start = field(MANIFEST_AT);
    let crc = u32_at(header, MANIFEST_AT + 16).unwrap_or_default();
    (start..start.saturating_add(field(MANIFEST_AT + 8)), crc)
}

/// Checks the CRC-32 of every section of a seeds file with `header` that lies within `range`.
pub(crate) fn verify_part(
    header: &[u8; SEED_HEADER_BYTES],
    part: &dyn ReadAt,
    range: Range<u64>,
) -> Result<(), IndexError> {
    let (sections, crcs) = header_sections(header)?;
    let inside = |section: &Range<u64>| range.start <= section.start && section.end <= range.end;
    for (section, crc) in sections.iter().zip(crcs).filter(|(s, _)| inside(s)) {
        let local = section.start - range.start..section.end - range.start;
        if crc_of(part, local)? != crc {
            return Err(IndexError::Checksum("seeds section".into()));
        }
    }
    Ok(())
}

fn crc_of(source: &dyn ReadAt, range: Range<u64>) -> Result<u32, IndexError> {
    let mut buffer = vec![0u8; (range.end - range.start).min(1 << 20) as usize];
    let mut hasher = crc32fast::Hasher::new();
    let mut offset = range.start;
    while offset < range.end {
        let length = (range.end - offset).min(buffer.len() as u64) as usize;
        source.read_exact_at(offset, &mut buffer[..length])?;
        hasher.update(&buffer[..length]);
        offset += length as u64;
    }
    Ok(hasher.finalize())
}

/// The CRC-32 that follows the stored unit `bytes` with index `index`.
pub(crate) fn unit_check(index: u32, bytes: &[u8]) -> [u8; UNIT_CHECK_BYTES] {
    let mut hasher = crc32fast::Hasher::new();
    hasher.update(&index.to_le_bytes());
    hasher.update(bytes);
    hasher.finalize().to_le_bytes()
}

fn checked_unit<'a>(stored: &'a [u8], index: u32, what: &str) -> Result<&'a [u8], IndexError> {
    if stored.is_empty() {
        return Ok(stored);
    }
    let damaged = || IndexError::Checksum(format!("seeds {what} {index}"));
    let split = (stored.len().checked_sub(UNIT_CHECK_BYTES)).ok_or_else(damaged)?;
    let (bytes, check) = stored.split_at(split);
    if unit_check(index, bytes) != check {
        return Err(damaged());
    }
    Ok(bytes)
}

fn read_table_starts(
    source: &dyn ReadAt,
    section: &Range<u64>,
    entries: u64,
) -> Result<Vec<u64>, IndexError> {
    let count = usize::try_from(entries + 1).map_err(|_| IndexError::format("seeds entries"))?;
    let mut bytes = vec![0u8; 8 * count];
    if 8 * count as u64 > section.end - section.start {
        return Err(IndexError::format("seeds contig tables"));
    }
    read_exact_ahead(source, section.start, &mut bytes)?;
    let starts: Vec<u64> = (bytes.as_chunks::<8>().0.iter())
        .map(|word| section.start.saturating_add(u64::from_le_bytes(*word)))
        .collect();
    let valid = starts.first() == Some(&(section.start + 8 * count as u64))
        && starts.last() == Some(&section.end)
        && starts.is_sorted();
    if !valid {
        return Err(IndexError::format("seeds contig tables"));
    }
    Ok(starts)
}

fn check_sections(
    sections: &[Range<u64>; SECTIONS],
    page_bits: u32,
    manifest: &Range<u64>,
    size: u64,
) -> Result<(), IndexError> {
    let on_page = |offset: u64| offset.is_multiple_of(1 << page_bits);
    let mut end = HEADER_BYTES;
    for section in sections {
        if section.start < end || section.end < section.start {
            return Err(IndexError::format("seeds sections"));
        }
        end = section.end;
    }
    let ordered = sections[0].start == HEADER_BYTES
        && on_page(sections[1].start)
        && (sections[2].is_empty() || on_page(sections[2].start))
        && (sections[6].is_empty() || on_page(sections[6].start))
        && (sections[7].is_empty() || on_page(sections[7].start))
        && manifest.start == end
        && manifest.end > manifest.start
        && manifest.end == size;
    if !ordered {
        return Err(IndexError::format("seeds sections"));
    }
    Ok(())
}

/// Appends a color set (entries ascending and distinct) in its file encoding: the count, then
/// the gap before each entry, all varints.
pub(crate) fn encode_color_set(entries: &[u32], out: &mut Vec<u8>) {
    let mut buffer = [0u8; 10];
    let mut put = |value: u64| {
        let used = value.encode_var(&mut buffer);
        out.extend_from_slice(&buffer[..used]);
    };
    put(entries.len() as u64);
    let mut next = 0u64;
    for &entry in entries {
        put(u64::from(entry) - next);
        next = u64::from(entry) + 1;
    }
}

fn decode_color_set(bytes: &[u8], entries: u64, out: &mut Vec<u32>) -> Option<()> {
    let (count, mut at) = u64::decode_var(bytes)?;
    let mut next = 0u64;
    for _ in 0..count {
        let (gap, used) = u64::decode_var(bytes.get(at..)?)?;
        at += used;
        let entry = next.checked_add(gap).filter(|entry| *entry < entries)?;
        out.push(entry as u32);
        next = entry + 1;
    }
    (at == bytes.len() && count > 0).then_some(())
}
