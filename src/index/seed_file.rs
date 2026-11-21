//! The seeds of an index file (stages 1 and 2), before its manifest: main and overflow tiers of
//! sketch buckets, an in-RAM overflow Bloom filter, fixed singleton color-set ids (`0..entries`)
//! plus Elias-Fano indexed multi-entry color sets, page-level CRC-32 directories at the end of
//! each part, and optional locator buckets.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::IndexError;
use super::bits::{u32_at, u64_at};
use super::buckets::{LocatorBucket, SketchBucket};
use super::color_offsets::{
    EF_BLOCK, EF_DIR_ENTRY_BYTES, decode_dir_pair, decode_ef_block, directory_bytes,
};
use super::pages::PartTable;
use super::{MAX_BUCKET_BITS, MIN_BUCKET_BITS};
use crate::storage::{ReadAt, read_exact_ahead, will_need_ranges};
use integer_encoding::VarInt;
use std::ops::Range;
use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};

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
/// 0: main sketch buckets
/// 1: overflow sketch buckets
/// 2: overflow Bloom filter
/// 3: multi-entry color-set Elias-Fano offsets
/// 4: multi-entry color sets
/// 5: sketch directory (main & overflow sketch tables + page CRCs for sections 0, 1, 3, 4)
/// 6: main locator buckets
/// 7: overflow locator buckets
/// 8: locator directory (main & overflow locator tables + page CRCs for sections 6, 7)
pub(crate) const SECTIONS: usize = 9;
pub(crate) const VERSION_AT: usize = 16;
pub(crate) const BUCKET_BITS_AT: usize = 20;
pub(crate) const OVERFLOW_BUCKET_BITS_AT: usize = 21;
pub(crate) const KEY_BITS_AT: usize = 22;
pub(crate) const PAGE_BITS_AT: usize = 23;
pub(crate) const ENTRIES_AT: usize = 24;
const MAIN_SEEDS_AT: usize = 32;
const OVERFLOW_SEEDS_AT: usize = 40;
const MULTI_COLOR_SETS_AT: usize = 48;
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

    /// Encoded size in bytes.
    pub(crate) fn byte_len(&self) -> u64 {
        (self.blocks.len() * BLOOM_BLOCK_BYTES) as u64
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

    /// Streams the encoded filter words to `write` without building an intermediate byte vector.
    pub(crate) fn write_with<E>(
        &self,
        mut write: impl FnMut(&[u8]) -> Result<(), E>,
    ) -> Result<(), E> {
        #[cfg(target_endian = "little")]
        {
            write(bytemuck::cast_slice(&self.blocks))?;
        }
        #[cfg(target_endian = "big")]
        {
            for block in &self.blocks {
                for word in block {
                    write(&word.to_le_bytes())?;
                }
            }
        }
        Ok(())
    }

    /// Reads the filter directly from `source` into its final block buffer and verifies its CRC-32.
    pub(crate) fn read_from(
        source: &dyn ReadAt,
        section: &Range<u64>,
        overflow_seeds: u64,
        expected_crc: u32,
    ) -> Result<Self, IndexError> {
        let expected = Self::block_count(overflow_seeds);
        let expected_bytes = (expected * BLOOM_BLOCK_BYTES) as u64;
        if section.end - section.start != expected_bytes {
            return Err(IndexError::format("seeds overflow filter"));
        }
        if expected == 0 {
            return Ok(Self { blocks: Vec::new() });
        }
        let mut blocks = vec![[0u32; 8]; expected];
        let raw = bytemuck::cast_slice_mut::<[u32; 8], u8>(&mut blocks);
        read_exact_ahead(source, section.start, raw)?;
        if crc32fast::hash(raw) != expected_crc {
            return Err(IndexError::Checksum("seeds overflow filter".into()));
        }
        #[cfg(target_endian = "big")]
        for block in &mut blocks {
            for word in block {
                *word = u32::from_le(*word);
            }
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

/// The id of a distinct color set: `0..entries` are fixed singletons `{id}`, and `entries..` are
/// frequency-ranked multi-entry color sets.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash, PartialOrd, Ord)]
pub struct ColorSetId(pub u32);

/// One stored bin of a seed occurrence.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash, PartialOrd, Ord)]
pub struct SeedLocation {
    /// Bin within the entry: the seed starts in bases `bin << bin_bits` onward.
    pub bin: u32,
}

impl SeedLocation {
    /// The stored value: the bin directly.
    #[inline]
    pub fn value(self) -> u32 {
        self.bin
    }

    /// The seed location of a stored value.
    #[inline]
    pub fn from_value(value: u32) -> Self {
        Self { bin: value }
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

/// Lock-free bitset tracking which pages of an immutable mapped section have already passed
/// CRC-32 verification in this `SeedFile`.
struct VerifiedPages {
    words: Vec<AtomicU64>,
}

impl VerifiedPages {
    fn new(pages: usize) -> Self {
        Self {
            words: (0..pages.div_ceil(64)).map(|_| AtomicU64::new(0)).collect(),
        }
    }

    #[inline]
    fn is_verified(&self, page: usize) -> bool {
        self.words
            .get(page / 64)
            .is_some_and(|word| (word.load(Ordering::Acquire) >> (page % 64)) & 1 != 0)
    }

    #[inline]
    fn mark_verified(&self, page: usize) {
        if let Some(word) = self.words.get(page / 64) {
            word.fetch_or(1u64 << (page % 64), Ordering::Release);
        }
    }
}

/// Page CRC-32 directory and lock-free verified-page cache for one page-checked section.
struct VerifiedSection {
    crcs: Vec<u32>,
    verified: VerifiedPages,
}

impl VerifiedSection {
    fn new(crcs: Vec<u32>) -> Self {
        let verified = VerifiedPages::new(crcs.len());
        Self { crcs, verified }
    }
}

/// An open seeds file, read by offset from a local file or S3.
pub struct SeedFile {
    source: Arc<dyn ReadAt>,
    /// The header as read when the file was opened.
    header: [u8; SEED_HEADER_BYTES],
    bucket_bits: u32,
    overflow_bucket_bits: u32,
    page_bits: u32,
    entries: u64,
    main_seeds: u64,
    overflow_seeds: u64,
    multi_color_sets: u64,
    sections: [Range<u64>; SECTIONS],
    #[cfg(test)]
    crcs: [u32; SECTIONS],
    /// The bytes of the manifest and their CRC-32.
    manifest: (Range<u64>, u32),
    sketch: PartTable,
    overflow_sketch: Option<PartTable>,
    overflow_filter: OverflowFilter,
    sketch_pages: VerifiedSection,
    overflow_sketch_pages: VerifiedSection,
    offsets_pages: VerifiedSection,
    color_sets_pages: VerifiedSection,
    locators: Option<PartTable>,
    overflow_locators: Option<PartTable>,
    locator_pages: VerifiedSection,
    overflow_locator_pages: VerifiedSection,
    /// The most bytes of one lent span, `MAP_BYTES`.
    map_bytes: u64,
    /// Number of page CRC-32 hashes computed in `read_checked_ranges` (for tests).
    #[cfg(test)]
    page_crc_checks: AtomicU64,
    /// Number of locator buckets read in `read_locator_buckets` /
    /// `read_overflow_locator_buckets` (for tests).
    #[cfg(test)]
    locator_bucket_reads: AtomicU64,
}

impl SeedFile {
    /// Reads and checks the header, and reads the bucket tables, page CRCs and overflow filter
    /// directly into their final RAM allocations without intermediate copies.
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
        let buckets = 1usize << bucket_bits;
        let overflow_buckets = if overflow_bucket_bits == 0 {
            0
        } else {
            1usize << overflow_bucket_bits
        };
        let (sketch_pages, overflow_sketch_pages, locator_pages, overflow_locator_pages) =
            (page_count(0), page_count(1), page_count(2), page_count(3));
        let page_bytes = 1u64 << page_bits;
        let section_pages =
            |idx: usize| (sections[idx].end - sections[idx].start).div_ceil(page_bytes) as usize;
        // Read Section 5 (sketch directory) directly into PartTables and page CRC vectors.
        let mut sketch_hasher = crc32fast::Hasher::new();
        let mut at = sections[5].start;
        let expected_sketch_dir = PartTable::encoded_bytes(buckets, sketch_pages)
            + if overflow_bucket_bits > 0 {
                PartTable::encoded_bytes(overflow_buckets, overflow_sketch_pages)
            } else {
                0
            }
            + 4 * (section_pages(0) + section_pages(1) + section_pages(3) + section_pages(4));
        if sections[5].end - sections[5].start != expected_sketch_dir as u64 {
            return Err(IndexError::format("seeds sketch directory"));
        }
        let sketch = PartTable::read_from(
            source.as_ref(),
            at,
            page_bits,
            buckets,
            sketch_pages,
            sections[0].end - sections[0].start,
            &mut sketch_hasher,
        )?;
        at += PartTable::encoded_bytes(buckets, sketch_pages) as u64;
        let overflow_sketch = if overflow_bucket_bits > 0 {
            let part = PartTable::read_from(
                source.as_ref(),
                at,
                page_bits,
                overflow_buckets,
                overflow_sketch_pages,
                sections[1].end - sections[1].start,
                &mut sketch_hasher,
            )?;
            at += PartTable::encoded_bytes(overflow_buckets, overflow_sketch_pages) as u64;
            Some(part)
        } else {
            if overflow_sketch_pages != 0 || !sections[1].is_empty() {
                return Err(IndexError::format("seeds overflow sketch"));
            }
            None
        };
        let sketch_page_crcs = read_u32_vec(
            source.as_ref(),
            &mut at,
            section_pages(0),
            &mut sketch_hasher,
        )?;
        let overflow_sketch_page_crcs = read_u32_vec(
            source.as_ref(),
            &mut at,
            section_pages(1),
            &mut sketch_hasher,
        )?;
        let offsets_page_crcs = read_u32_vec(
            source.as_ref(),
            &mut at,
            section_pages(3),
            &mut sketch_hasher,
        )?;
        let color_sets_page_crcs = read_u32_vec(
            source.as_ref(),
            &mut at,
            section_pages(4),
            &mut sketch_hasher,
        )?;
        if at != sections[5].end || sketch_hasher.finalize() != crcs[5] {
            return Err(IndexError::Checksum("seeds sketch directory".into()));
        }
        let overflow_filter =
            OverflowFilter::read_from(source.as_ref(), &sections[2], overflow_seeds, crcs[2])?;
        // Read Section 8 (locator directory) when locators are present.
        let (locators, overflow_locators, locator_page_crcs, overflow_locator_page_crcs) =
            if locator_pages > 0 {
                let mut loc_hasher = crc32fast::Hasher::new();
                let mut at = sections[8].start;
                let expected_loc_dir = PartTable::encoded_bytes(buckets, locator_pages)
                    + if overflow_bucket_bits > 0 {
                        PartTable::encoded_bytes(overflow_buckets, overflow_locator_pages)
                    } else {
                        0
                    }
                    + 4 * (section_pages(6) + section_pages(7));
                if sections[8].end - sections[8].start != expected_loc_dir as u64 {
                    return Err(IndexError::format("seeds locator directory"));
                }
                let loc = PartTable::read_from(
                    source.as_ref(),
                    at,
                    page_bits,
                    buckets,
                    locator_pages,
                    sections[6].end - sections[6].start,
                    &mut loc_hasher,
                )?;
                at += PartTable::encoded_bytes(buckets, locator_pages) as u64;
                let ov_loc = if overflow_bucket_bits > 0 {
                    let part = PartTable::read_from(
                        source.as_ref(),
                        at,
                        page_bits,
                        overflow_buckets,
                        overflow_locator_pages,
                        sections[7].end - sections[7].start,
                        &mut loc_hasher,
                    )?;
                    at += PartTable::encoded_bytes(overflow_buckets, overflow_locator_pages) as u64;
                    Some(part)
                } else {
                    if overflow_locator_pages != 0 || !sections[7].is_empty() {
                        return Err(IndexError::format("seeds overflow locators"));
                    }
                    None
                };
                let loc_crcs =
                    read_u32_vec(source.as_ref(), &mut at, section_pages(6), &mut loc_hasher)?;
                let ov_loc_crcs =
                    read_u32_vec(source.as_ref(), &mut at, section_pages(7), &mut loc_hasher)?;
                if at != sections[8].end || loc_hasher.finalize() != crcs[8] {
                    return Err(IndexError::Checksum("seeds locator directory".into()));
                }
                (Some(loc), ov_loc, loc_crcs, ov_loc_crcs)
            } else {
                if !sections[6].is_empty()
                    || !sections[7].is_empty()
                    || !sections[8].is_empty()
                    || overflow_locator_pages != 0
                {
                    return Err(IndexError::format("seeds locator directory"));
                }
                (None, None, Vec::new(), Vec::new())
            };
        let multi_color_sets = field(MULTI_COLOR_SETS_AT);
        if multi_color_sets == 0 && (!sections[3].is_empty() || !sections[4].is_empty()) {
            return Err(IndexError::format("seeds color sets"));
        }
        if multi_color_sets > 0
            && (sections[3].end - sections[3].start) < directory_bytes(multi_color_sets)
        {
            return Err(IndexError::format("seeds color set offsets"));
        }
        Ok(Self {
            source,
            header,
            bucket_bits,
            overflow_bucket_bits,
            page_bits,
            entries: field(ENTRIES_AT),
            main_seeds: field(MAIN_SEEDS_AT),
            overflow_seeds,
            multi_color_sets,
            sections,
            #[cfg(test)]
            crcs,
            manifest,
            sketch,
            overflow_sketch,
            overflow_filter,
            sketch_pages: VerifiedSection::new(sketch_page_crcs),
            overflow_sketch_pages: VerifiedSection::new(overflow_sketch_page_crcs),
            offsets_pages: VerifiedSection::new(offsets_page_crcs),
            color_sets_pages: VerifiedSection::new(color_sets_page_crcs),
            locators,
            overflow_locators,
            locator_pages: VerifiedSection::new(locator_page_crcs),
            overflow_locator_pages: VerifiedSection::new(overflow_locator_page_crcs),
            map_bytes: MAP_BYTES,
            #[cfg(test)]
            page_crc_checks: AtomicU64::new(0),
            #[cfg(test)]
            locator_bucket_reads: AtomicU64::new(0),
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
        self.sections[0].start..self.sections[5].end
    }

    /// The bytes of the locator part in the file, if it has one.
    pub fn locator_part(&self) -> Option<Range<u64>> {
        (self.locators.as_ref()).map(|_| self.sections[6].start..self.sections[8].end)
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

    /// Finds the stored seed of each tagged seed key; `keys` must ascend. Every touched page is
    /// verified once, and overflow keys are tested against the in-RAM overflow filter before any
    /// overflow bucket read.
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
        let ranges = Self::bucket_ranges(&self.sketch, self.sections[0].start, buckets)?;
        self.read_checked_ranges(
            &self.sections[0],
            &self.sketch_pages,
            &ranges,
            "sketch",
            true,
            |index, bytes| visit(buckets[index], SketchBucket::decode(bytes, check_bits)?),
        )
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
        let ranges = Self::bucket_ranges(table, self.sections[1].start, buckets)?;
        self.read_checked_ranges(
            &self.sections[1],
            &self.overflow_sketch_pages,
            &ranges,
            "overflow sketch",
            true,
            |index, bytes| visit(buckets[index], SketchBucket::decode(bytes, check_bits)?),
        )
    }

    /// Advises the underlying source that `main_buckets` and `overflow_buckets` will be read soon,
    /// issuing one coalesced prefetch batch across both locator tiers before parallel reads start.
    pub fn will_need_locator_buckets(&self, main_buckets: &[u32], overflow_buckets: &[u32]) {
        let mut hints = Vec::with_capacity(main_buckets.len() + overflow_buckets.len());
        if let Some(table) = &self.locators {
            self.collect_bucket_hints(
                table,
                &self.sections[6],
                &self.locator_pages,
                main_buckets,
                &mut hints,
            );
        }
        if let Some(table) = &self.overflow_locators {
            self.collect_bucket_hints(
                table,
                &self.sections[7],
                &self.overflow_locator_pages,
                overflow_buckets,
                &mut hints,
            );
        }
        if !hints.is_empty() {
            will_need_ranges(self.source.as_ref(), &mut hints);
        }
    }

    fn collect_bucket_hints(
        &self,
        table: &PartTable,
        section: &Range<u64>,
        check: &VerifiedSection,
        buckets: &[u32],
        hints: &mut Vec<(u64, u64)>,
    ) {
        for &bucket in buckets {
            let Some(range) = table.range(bucket as usize) else {
                continue;
            };
            if range.is_empty() {
                continue;
            }
            let start = section.start + range.start;
            let end = section.start + range.end;
            let first_page = (range.start >> self.page_bits) as usize;
            let last_page = ((range.end - 1) >> self.page_bits) as usize;
            let hint_start = if check.verified.is_verified(first_page) {
                start
            } else {
                section.start + ((first_page as u64) << self.page_bits)
            };
            let hint_end = if check.verified.is_verified(last_page) {
                end
            } else {
                (section.start + (((last_page as u64) + 1) << self.page_bits)).min(section.end)
            };
            hints.push((hint_start, hint_end));
        }
    }

    /// Reads the main locator buckets `buckets` (ascending and distinct) and calls `visit`.
    /// Fails when the file has no locator part.
    pub fn read_locator_buckets(
        &self,
        buckets: &[u32],
        visit: impl FnMut(u32, LocatorBucket<'_>) -> Result<(), IndexError>,
    ) -> Result<(), IndexError> {
        self.read_locator_buckets_inner(buckets, true, visit)
    }

    /// Like `read_locator_buckets`, skipping duplicate per-chunk `will_need_ranges` hints when
    /// the caller already prefetched the batch via `will_need_locator_buckets`.
    pub(crate) fn read_locator_buckets_prehinted(
        &self,
        buckets: &[u32],
        visit: impl FnMut(u32, LocatorBucket<'_>) -> Result<(), IndexError>,
    ) -> Result<(), IndexError> {
        self.read_locator_buckets_inner(buckets, false, visit)
    }

    fn read_locator_buckets_inner(
        &self,
        buckets: &[u32],
        hint: bool,
        mut visit: impl FnMut(u32, LocatorBucket<'_>) -> Result<(), IndexError>,
    ) -> Result<(), IndexError> {
        let table = self.locators.as_ref().ok_or(IndexError::SketchOnly)?;
        let ranges = Self::bucket_ranges(table, self.sections[6].start, buckets)?;
        #[cfg(test)]
        self.locator_bucket_reads
            .fetch_add(buckets.len() as u64, Ordering::Relaxed);
        self.read_checked_ranges(
            &self.sections[6],
            &self.locator_pages,
            &ranges,
            "locator",
            hint,
            |index, bytes| visit(buckets[index], LocatorBucket::decode(bytes)?),
        )
    }

    /// Reads the overflow locator buckets `buckets` (ascending and distinct) and calls `visit`.
    /// Fails when the file has no locator part.
    pub fn read_overflow_locator_buckets(
        &self,
        buckets: &[u32],
        visit: impl FnMut(u32, LocatorBucket<'_>) -> Result<(), IndexError>,
    ) -> Result<(), IndexError> {
        self.read_overflow_locator_buckets_inner(buckets, true, visit)
    }

    /// Like `read_overflow_locator_buckets`, skipping duplicate per-chunk `will_need_ranges`
    /// hints when the caller already prefetched the batch via `will_need_locator_buckets`.
    pub(crate) fn read_overflow_locator_buckets_prehinted(
        &self,
        buckets: &[u32],
        visit: impl FnMut(u32, LocatorBucket<'_>) -> Result<(), IndexError>,
    ) -> Result<(), IndexError> {
        self.read_overflow_locator_buckets_inner(buckets, false, visit)
    }

    fn read_overflow_locator_buckets_inner(
        &self,
        buckets: &[u32],
        hint: bool,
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
        #[cfg(test)]
        self.locator_bucket_reads
            .fetch_add(buckets.len() as u64, Ordering::Relaxed);
        self.read_checked_ranges(
            &self.sections[7],
            &self.overflow_locator_pages,
            &ranges,
            "overflow locator",
            hint,
            |index, bytes| visit(buckets[index], LocatorBucket::decode(bytes)?),
        )
    }

    /// Reads the color sets with these ids. Singletons (`id < entries`) are answered directly in
    /// RAM with zero I/O; multi-entry sets are located via Elias-Fano block offsets.
    pub fn read_color_sets(
        &self,
        ids: impl IntoIterator<Item = ColorSetId>,
    ) -> Result<ColorSets, IndexError> {
        let mut ids: Vec<ColorSetId> = ids.into_iter().collect();
        ids.sort_unstable();
        ids.dedup();
        if ids
            .last()
            .is_some_and(|id| u64::from(id.0) >= self.entries + self.multi_color_sets)
        {
            return Err(IndexError::format("color set id past the last set"));
        }
        let split = ids.partition_point(|id| u64::from(id.0) < self.entries);
        let mut read = ColorSets {
            ids: Vec::with_capacity(ids.len()),
            starts: Vec::with_capacity(ids.len() + 1),
            entries: Vec::with_capacity(ids.len()),
        };
        read.starts.push(0);
        for &id in &ids[..split] {
            read.ids.push(id);
            read.entries.push(id.0);
            read.starts.push(read.entries.len());
        }
        let multis = &ids[split..];
        if multis.is_empty() {
            return Ok(read);
        }
        let mut blocks: Vec<u64> = multis
            .iter()
            .map(|id| (u64::from(id.0) - self.entries) / EF_BLOCK as u64)
            .collect();
        blocks.dedup();
        let sec3 = &self.sections[3];
        let sec4 = &self.sections[4];
        let sec3_len = sec3.end - sec3.start;
        let sec4_len = sec4.end - sec4.start;
        let dir_bytes = directory_bytes(self.multi_color_sets);
        let dir_ranges: Vec<Range<u64>> = blocks
            .iter()
            .map(|&block| {
                let start = sec3.start + block * EF_DIR_ENTRY_BYTES;
                start..start + 2 * EF_DIR_ENTRY_BYTES
            })
            .collect();
        let mut dir_entries = Vec::with_capacity(blocks.len());
        self.read_checked_ranges(
            sec3,
            &self.offsets_pages,
            &dir_ranges,
            "color set offsets",
            true,
            |_, bytes| {
                dir_entries.push(decode_dir_pair(bytes, sec3_len, sec4_len, dir_bytes)?);
                Ok(())
            },
        )?;
        let block_ranges: Vec<Range<u64>> = dir_entries
            .iter()
            .map(|&(_, start, end)| sec3.start + start..sec3.start + end)
            .collect();
        if block_ranges.windows(2).any(|w| w[0].start > w[1].start) {
            return Err(IndexError::format("color set offset blocks out of order"));
        }
        let mut set_ranges = Vec::with_capacity(multis.len());
        let mut decoded_block = Vec::with_capacity(EF_BLOCK + 1);
        let mut cursor = 0usize;
        self.read_checked_ranges(
            sec3,
            &self.offsets_pages,
            &block_ranges,
            "color set offsets",
            true,
            |block_idx, bytes| {
                let block = blocks[block_idx];
                let base_offset = dir_entries[block_idx].0;
                let count =
                    (self.multi_color_sets - block * EF_BLOCK as u64).min(EF_BLOCK as u64) as usize;
                decode_ef_block(bytes, base_offset, count, sec4_len, &mut decoded_block)?;
                while let Some(&id) = multis.get(cursor) {
                    let multi_idx = u64::from(id.0) - self.entries;
                    if multi_idx / EF_BLOCK as u64 != block {
                        break;
                    }
                    let slot = (multi_idx % EF_BLOCK as u64) as usize;
                    let start = sec4.start + decoded_block[slot];
                    let end = sec4.start + decoded_block[slot + 1];
                    set_ranges.push(start..end);
                    cursor += 1;
                }
                Ok(())
            },
        )?;
        if set_ranges.windows(2).any(|w| w[0].start > w[1].start) {
            return Err(IndexError::format("color set ranges out of order"));
        }
        read.ids.extend_from_slice(multis);
        self.read_checked_ranges(
            sec4,
            &self.color_sets_pages,
            &set_ranges,
            "color set",
            true,
            |_, bytes| {
                decode_color_set(bytes, self.entries, &mut read.entries)
                    .ok_or_else(|| IndexError::format("color set"))?;
                read.starts.push(read.entries.len());
                Ok(())
            },
        )?;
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

    #[inline]
    fn check_page_crc(
        &self,
        check: &VerifiedSection,
        page: usize,
        page_slice: &[u8],
        what: &str,
    ) -> Result<(), IndexError> {
        #[cfg(test)]
        self.page_crc_checks.fetch_add(1, Ordering::Relaxed);
        if check.crcs.get(page).copied() != Some(crc32fast::hash(page_slice)) {
            return Err(IndexError::Checksum(format!("seeds {what} page {page}")));
        }
        Ok(())
    }

    /// Reads `ranges` (ascending by start, all inside `section`), verifies every touched page's
    /// CRC-32, and calls `visit(index, bytes)` in input order. For mapped immutable sources
    /// (`with_mapped`), each page is verified once and recorded in `check.verified` so subsequent
    /// reads slice only the exact bucket bytes with zero 64 KiB expansion and zero CRC re-hashing.
    /// Non-mapped/remote sources always verify full pages on every read.
    #[allow(clippy::too_many_arguments)]
    fn read_checked_ranges(
        &self,
        section: &Range<u64>,
        check: &VerifiedSection,
        ranges: &[Range<u64>],
        what: &str,
        hint: bool,
        mut visit: impl FnMut(usize, &[u8]) -> Result<(), IndexError>,
    ) -> Result<(), IndexError> {
        if ranges.is_empty() {
            return Ok(());
        }
        let page_bytes = 1u64 << self.page_bits;
        let mut spans: Vec<(Range<u64>, Range<usize>)> = Vec::new();
        let mut non_empty: Vec<usize> = Vec::new();
        for (index, range) in ranges.iter().enumerate() {
            if range.is_empty() {
                continue;
            }
            let rel_start = range.start - section.start;
            let rel_end = range.end - section.start;
            let first_page = (rel_start >> self.page_bits) as usize;
            let last_page = ((rel_end - 1) >> self.page_bits) as usize;
            let span_start = if check.verified.is_verified(first_page) {
                range.start
            } else {
                section.start + ((first_page as u64) << self.page_bits)
            };
            let span_end = if check.verified.is_verified(last_page) {
                range.end
            } else {
                (section.start + (((last_page as u64) + 1) << self.page_bits)).min(section.end)
            };
            let item = non_empty.len();
            non_empty.push(index);
            match spans.last_mut() {
                Some((prev, members)) if span_start < prev.end => {
                    prev.end = prev.end.max(span_end);
                    members.end = item + 1;
                }
                _ => spans.push((span_start..span_end, item..item + 1)),
            }
        }
        if non_empty.is_empty() {
            for index in 0..ranges.len() {
                visit(index, &[])?;
            }
            return Ok(());
        }
        if hint {
            let mut hints: Vec<(u64, u64)> = spans.iter().map(|(r, _)| (r.start, r.end)).collect();
            will_need_ranges(self.source.as_ref(), &mut hints);
        }

        let mut buffer = Vec::new();
        let mut next_index = 0usize;
        let mut span_idx = 0usize;
        while let Some((first_span, _)) = spans.get(span_idx) {
            if first_span.end - first_span.start > self.map_bytes {
                let members = spans[span_idx].1.clone();
                let first_r = &ranges[non_empty[members.start]];
                let max_end = non_empty[members.clone()]
                    .iter()
                    .map(|&idx| ranges[idx].end)
                    .max()
                    .unwrap_or(first_r.end);
                let first_page = ((first_r.start - section.start) >> self.page_bits) as usize;
                let last_page = ((max_end - 1 - section.start) >> self.page_bits) as usize;
                let full_start = section.start + ((first_page as u64) << self.page_bits);
                let full_end =
                    (section.start + (((last_page as u64) + 1) << self.page_bits)).min(section.end);
                let length = (full_end - full_start) as usize;
                if buffer.len() < length {
                    buffer.resize(length, 0);
                }
                let full_bytes = &mut buffer[..length];
                self.source.read_exact_at(full_start, full_bytes)?;
                for (offset, page_slice) in full_bytes.chunks(page_bytes as usize).enumerate() {
                    self.check_page_crc(check, first_page + offset, page_slice, what)?;
                }
                for &range_idx in &non_empty[members] {
                    while next_index < range_idx {
                        visit(next_index, &[])?;
                        next_index += 1;
                    }
                    let range = &ranges[range_idx];
                    let at = (range.start - full_start) as usize;
                    let len = (range.end - range.start) as usize;
                    visit(range_idx, &full_bytes[at..at + len])?;
                    next_index = range_idx + 1;
                }
                span_idx += 1;
                continue;
            }
            let (mut end, mut next_span) = (first_span.end, span_idx + 1);
            let fits = |end: u64, span: &Range<u64>| {
                span.end.max(end) - first_span.start <= self.map_bytes
            };
            while let Some((span, _)) = spans.get(next_span).filter(|(s, _)| fits(end, s)) {
                end = end.max(span.end);
                next_span += 1;
            }
            let group = span_idx..next_span;
            let base = first_span.start;
            let length = end - base;
            let mut visited: Result<(), IndexError> = Ok(());
            let mut lent = |bytes: &[u8]| {
                visited = group.clone().try_for_each(|s_idx| {
                    let (span, members) = &spans[s_idx];
                    let span_off = (span.start - base) as usize;
                    let span_bytes = &bytes[span_off..span_off + (span.end - span.start) as usize];
                    for &range_idx in &non_empty[members.clone()] {
                        let range = &ranges[range_idx];
                        let first_page = ((range.start - section.start) >> self.page_bits) as usize;
                        let last_page =
                            ((range.end - 1 - section.start) >> self.page_bits) as usize;
                        for page in first_page..=last_page {
                            if !check.verified.is_verified(page) {
                                let p_start = section.start + ((page as u64) << self.page_bits);
                                let p_end = (p_start + page_bytes).min(section.end);
                                let at = (p_start - span.start) as usize;
                                let len = (p_end - p_start) as usize;
                                self.check_page_crc(check, page, &span_bytes[at..at + len], what)?;
                                check.verified.mark_verified(page);
                            }
                        }
                        while next_index < range_idx {
                            visit(next_index, &[])?;
                            next_index += 1;
                        }
                        let at = (range.start - span.start) as usize;
                        let len = (range.end - range.start) as usize;
                        visit(range_idx, &span_bytes[at..at + len])?;
                        next_index = range_idx + 1;
                    }
                    Ok(())
                });
            };
            if !self.source.with_mapped(base, length, &mut lent) {
                break;
            }
            visited?;
            span_idx = next_span;
        }
        if span_idx < spans.len() {
            let mut full_spans: Vec<(Range<u64>, Range<usize>)> = Vec::new();
            let start_item = spans[span_idx].1.start;
            for item in start_item..non_empty.len() {
                let range = &ranges[non_empty[item]];
                let first_page = (range.start - section.start) >> self.page_bits;
                let last_page = (range.end - 1 - section.start) >> self.page_bits;
                let full_start = section.start + (first_page << self.page_bits);
                let full_end =
                    (section.start + ((last_page + 1) << self.page_bits)).min(section.end);
                match full_spans.last_mut() {
                    Some((prev, members)) if full_start < prev.end => {
                        prev.end = prev.end.max(full_end);
                        members.end = item + 1;
                    }
                    _ => full_spans.push((full_start..full_end, item..item + 1)),
                }
            }
            let cost = self.source.read_cost();
            let (gap, limit) = (cost.join_gap(), cost.join_limit());
            let mut groups: Vec<(Range<u64>, Range<usize>)> = Vec::new();
            for (index, (span, _)) in full_spans.iter().enumerate() {
                match groups.last_mut() {
                    Some((joined, members))
                        if span.start <= joined.end.saturating_add(gap)
                            && span.end.max(joined.end) - joined.start <= limit =>
                    {
                        joined.end = joined.end.max(span.end);
                        members.end = index + 1;
                    }
                    _ => groups.push((span.clone(), index..index + 1)),
                }
            }
            for (joined, members) in groups {
                let length = (joined.end - joined.start) as usize;
                if buffer.len() < length {
                    buffer.resize(length, 0);
                }
                let read = &mut buffer[..length];
                self.source.read_exact_at(joined.start, read)?;
                for fs_idx in members {
                    let (full_span, items) = &full_spans[fs_idx];
                    let fs_at = (full_span.start - joined.start) as usize;
                    let fs_len = (full_span.end - full_span.start) as usize;
                    let span_bytes = &read[fs_at..fs_at + fs_len];
                    let first_page = ((full_span.start - section.start) >> self.page_bits) as usize;
                    for (offset, page_slice) in span_bytes.chunks(page_bytes as usize).enumerate() {
                        self.check_page_crc(check, first_page + offset, page_slice, what)?;
                    }
                    for &range_idx in &non_empty[items.clone()] {
                        while next_index < range_idx {
                            visit(next_index, &[])?;
                            next_index += 1;
                        }
                        let range = &ranges[range_idx];
                        let at = (range.start - full_span.start) as usize;
                        let len = (range.end - range.start) as usize;
                        visit(range_idx, &span_bytes[at..at + len])?;
                        next_index = range_idx + 1;
                    }
                }
            }
        }
        while next_index < ranges.len() {
            visit(next_index, &[])?;
            next_index += 1;
        }
        Ok(())
    }
}

#[cfg(test)]
impl SeedFile {
    /// The file with spans of at most `bytes` lent, so small files map many spans.
    pub(crate) fn with_map_bytes(mut self, bytes: u64) -> Self {
        self.map_bytes = bytes;
        self
    }

    /// Number of page CRC-32 hashes computed so far in `read_checked_ranges` (for tests).
    pub(crate) fn page_crc_checks(&self) -> u64 {
        self.page_crc_checks.load(Ordering::Relaxed)
    }

    /// Resets the page CRC-32 counter (for tests).
    pub(crate) fn reset_page_crc_checks(&self) {
        self.page_crc_checks.store(0, Ordering::Relaxed);
    }

    /// Number of locator buckets read so far (for tests).
    pub(crate) fn locator_bucket_reads(&self) -> u64 {
        self.locator_bucket_reads.load(Ordering::Relaxed)
    }

    /// Resets the locator bucket read counter (for tests).
    pub(crate) fn reset_locator_bucket_reads(&self) {
        self.locator_bucket_reads.store(0, Ordering::Relaxed);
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

/// Reads `count` little-endian u32 values directly from `source` at `*offset`, advancing `*offset`
/// and updating `hasher`.
fn read_u32_vec(
    source: &dyn ReadAt,
    offset: &mut u64,
    count: usize,
    hasher: &mut crc32fast::Hasher,
) -> Result<Vec<u32>, IndexError> {
    if count == 0 {
        return Ok(Vec::new());
    }
    let mut values = vec![0u32; count];
    let bytes = bytemuck::cast_slice_mut::<u32, u8>(&mut values);
    read_exact_ahead(source, *offset, bytes)?;
    hasher.update(bytes);
    *offset += bytes.len() as u64;
    #[cfg(target_endian = "big")]
    for value in &mut values {
        *value = u32::from_le(*value);
    }
    Ok(values)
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

fn check_sections(
    sections: &[Range<u64>; SECTIONS],
    page_bits: u32,
    manifest: &Range<u64>,
    size: u64,
) -> Result<(), IndexError> {
    let page = 1u64 << page_bits;
    let on_page = |offset: u64| offset.is_multiple_of(page);
    let mut end = HEADER_BYTES;
    for section in sections {
        if section.start < end || section.end < section.start {
            return Err(IndexError::format("seeds sections"));
        }
        end = section.end;
    }
    let ordered = sections[0].start == HEADER_BYTES.next_multiple_of(page)
        && (sections[1].is_empty() || on_page(sections[1].start))
        && (sections[3].is_empty() || on_page(sections[3].start))
        && (sections[4].is_empty() || on_page(sections[4].start))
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

/// Appends a multi-entry color set (entries ascending and distinct) in its file encoding: the
/// count, then the gap before each entry, all varints.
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
