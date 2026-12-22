//! Read the seed index, including its sketch and locator tiers, overflow filter,
//! ranked color sets and page checksums.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::IndexError;
use super::bits::{u32_at, u64_at};
use super::buckets::{LocatorBucket, Posting, PostingSource, PreparedBucket, SketchBucket};
use super::color_offsets::{
    COLOR_BLOCK, ColorBlocks, EF_BLOCK, EF_ENTRY_BYTES, decode_dir_pair, decode_ef_block,
    directory_bytes,
};
use super::locator_sets::{ROW_BYTES, SetBlock, SetBlocks, SetRow};
use super::manifest::Parameters;
use super::pages::{BucketSlot, PartTable};
use super::{MAX_BUCKET_BITS, MIN_BUCKET_BITS};
use crate::seeds::{
    KeyWidths, QueryWindow, RANK_COUNT, SeedScheme, strand_word, target_pairs, unmix_key,
};
use crate::storage::{ReadAt, ReadCost, hint_sorted, read_exact_ahead, will_need_ranges};
use integer_encoding::VarInt;
use rayon::prelude::*;
use std::cell::{Cell, RefCell};
use std::ops::Range;
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex, OnceLock, PoisonError, RwLock, Weak};

/// The seed key of the key `raw` within the overflow tier when `overflow`, else the main tier.
#[inline]
pub fn tagged_key(overflow: bool, raw: u64) -> u64 {
    (u64::from(overflow) << 63) | raw
}

pub(crate) const MAGIC: [u8; 16] = *b"jam open-closed\0";
pub(crate) const VERSION: u32 = 2;
/// Bytes of the seeds file header.
pub const SEED_HEADER_BYTES: usize = 384;
pub(crate) const HEADER_BYTES: u64 = SEED_HEADER_BYTES as u64;
/// Pages from 64 bytes (for tests) to 64 KiB, so a start within a page fits 16 bits.
pub(crate) const PAGE_BITS: Range<u32> = 6..17;
/// Sections 0 to 5 hold the two sketches, overflow filter, color offsets and sets, and sketch
/// directory. Sections 6 to 8 hold both locator tiers and their directory, and Section 9 the
/// posting table, which lies before the locator tiers in the file (`FILE_ORDER`).
pub(crate) const SECTIONS: usize = 10;
pub(crate) const MAIN_LOCATORS: usize = 6;
pub(crate) const OVERFLOW_LOCATORS: usize = 7;
/// Page tables and CRC-32s of the locator tiers, CRC-32s of the posting pages, posting rows.
pub(crate) const LOCATOR_DIRECTORY: usize = 8;
/// The posting table that locator buckets name, in blocks of whole postings.
pub(crate) const POSTINGS: usize = 9;
/// The sections in the order of the file: the posting table opens the locator part, since its
/// ids are fixed before the first locator bucket is written.
const FILE_ORDER: [usize; SECTIONS] = [0, 1, 2, 3, 4, 5, 9, 6, 7, 8];
pub(crate) const VERSION_AT: usize = 16;
pub(crate) const BUCKET_BITS_AT: usize = 20;
pub(crate) const OVERFLOW_BUCKETS_AT: usize = 21;
pub(crate) const KEY_BITS_AT: usize = 22;
pub(crate) const PAGE_BITS_AT: usize = 23;
pub(crate) const ENTRIES_AT: usize = 24;
const MAIN_SEEDS_AT: usize = 32;
const OVERFLOW_SEEDS_AT: usize = 40;
const MULTI_SETS_AT: usize = 48;
pub(crate) const PAGES_AT: usize = 64;
pub(crate) const SECTIONS_AT: usize = 80;
/// Where the CRC-32 of each section lies in the header.
pub(crate) const CRCS_AT: usize = SECTIONS_AT + 16 * SECTIONS;
/// Where the offset and bytes of the manifest (u64 each) and its CRC-32 lie in the header.
pub(crate) const MANIFEST_AT: usize = CRCS_AT + 4 * SECTIONS;
/// Where the gate ranks of the seed scheme (u16) lie, after the manifest fields.
pub(crate) const GATE_RANKS_AT: usize = MANIFEST_AT + 20;
pub(crate) const KEY_KIND_AT: usize = GATE_RANKS_AT + 2;
pub(crate) const FILTER_KIND_AT: usize = GATE_RANKS_AT + 3;
pub(crate) const FILTER_BITS_AT: usize = GATE_RANKS_AT + 4;
pub(crate) const OVERFLOW_KEY_AT: usize = GATE_RANKS_AT + 5;
pub(crate) const LOCATOR_BITS_AT: usize = OVERFLOW_KEY_AT + 1;
/// Where the logical bytes (u64) of the multi-entry color sets lie, before their blocks.
pub(crate) const COLOR_BYTES_AT: usize = LOCATOR_BITS_AT + 2;
/// Where the postings of the table (u64) and its blocks (u64) lie.
pub(crate) const POSTINGS_AT: usize = COLOR_BYTES_AT + 8;
pub(crate) const POSTING_BLOCKS_AT: usize = POSTINGS_AT + 8;
const _: () = assert!(POSTING_BLOCKS_AT + 8 <= HEADER_CRC_AT);
/// The bits that the keys of a tier may have.
pub(crate) const KEY_WIDTHS: std::ops::RangeInclusive<u32> = 8..=64;
/// Seed keys are exact, reversible codes of canonical k-mers, as `Seeder` builds them.
pub(crate) const EXACT_REVERSIBLE: u8 = 2;
/// The overflow filter is a split-block Bloom filter.
pub(crate) const SPLIT_BLOOM: u8 = 1;
/// Bits of the in-RAM split-block Bloom filter per overflow seed (1.75 bytes per overflow seed).
pub(crate) const FILTER_BITS: u8 = 14;
/// Where the CRC-32 of the header bytes before it lies.
pub(crate) const HEADER_CRC_AT: usize = SEED_HEADER_BYTES - 4;
/// Lend a whole mapped section so prefetching can span a batch. Tests lower the limit
/// to exercise split reads and copies of oversized spans.
const MAP_BYTES: u64 = u64::MAX;

/// Number of mapped buckets or overflow filter blocks to prefetch ahead on x86_64 so DRAM misses
/// overlap on multi-hundred-GiB in-RAM sketches.
const PREFETCH_AHEAD: usize = 12;

/// Maximum coalesced groups submitted in one `read_ranges_at` batch (matches Linux `io_uring`
/// batch queue depth).
const IO_BATCH_GROUPS: usize = 64;

/// Maximum scratch buffer bytes read per `read_ranges_at` batch before processing and reusing the
/// buffer (always allowing at least one group).
const IO_BATCH_BYTES: usize = 16 << 20;
/// The most bytes of one read-ahead hint.
const AHEAD_PIECE: u64 = 4 << 20;
/// The most file offsets that cold main sketch reads hint ahead on CephFS.
pub(super) const NETWORK_AHEAD: u64 = 32 << 20;
const RETAINED_BYTES: usize = 2 << 20;
const STREAM_BYTES: usize = 4 << 20;
// Amortize the overflow sketch scan across level-two and indel windows.
const PAIR_WINDOWS: u64 = 4096;
const REMOTE_WINDOWS: u64 = 65_536;

thread_local! {
    static READ_BUFFER: Cell<Vec<u8>> = const { Cell::new(Vec::new()) };
    static COLOR_CACHE: RefCell<ColorCache> = const { RefCell::new(ColorCache::new()) };
}

/// Decoded zstd color blocks a thread keeps for its next color set reads.
const CACHED_BLOCKS: usize = 16;
/// Logical bytes of the posting blocks that one window of a remote locator read fetches and
/// holds besides the kept ones. Tests lower it to cross windows.
#[cfg(not(test))]
const POSTING_WINDOW: u64 = 16 << 20;
#[cfg(test)]
const POSTING_WINDOW: u64 = 40 << 10;
/// The most bytes of decoded posting blocks kept together by default (bounded LRU cache).
pub(crate) const POSTING_LIMIT: u64 = 192 << 20;
static SHARED_ROOM: OnceLock<Arc<PostingRoom>> = OnceLock::new();
static POSTING_FILES: AtomicU64 = AtomicU64::new(1);

fn shared_room() -> Arc<PostingRoom> {
    let room = SHARED_ROOM.get_or_init(|| {
        let free = crate::cli::memory::free_room();
        let limit = free.map_or(POSTING_LIMIT, |free| (free / 8).min(POSTING_LIMIT));
        Arc::new(PostingRoom::new(limit))
    });
    Arc::clone(room)
}

#[derive(Debug)]
struct CachedPosting {
    block: Arc<SetBlock>,
    weight: usize,
    file_held: Arc<AtomicU64>,
}

impl Drop for CachedPosting {
    fn drop(&mut self) {
        self.file_held
            .fetch_sub(self.weight as u64, Ordering::Relaxed);
    }
}

struct PostingStore {
    cache: foyer::Cache<(u64, usize), CachedPosting>,
    shards: usize,
}

impl std::fmt::Debug for PostingStore {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        formatter
            .debug_struct("PostingStore")
            .field("shards", &self.shards)
            .field("usage", &self.cache.usage())
            .finish()
    }
}

impl PostingStore {
    fn new(limit: usize) -> Self {
        let shards = (limit / (8 << 20)).clamp(1, 8);
        let cache = foyer::CacheBuilder::new(limit.max(1))
            .with_shards(shards)
            .with_eviction_config(foyer::SieveConfig {})
            .with_weighter(|_: &(u64, usize), item: &CachedPosting| item.weight.max(1))
            .build();
        Self { cache, shards }
    }
}

/// Bounded LRU store of decoded posting blocks shared across the seeds files that use it.
#[derive(Debug)]
pub(crate) struct PostingRoom {
    limit: AtomicU64,
    bytes: Mutex<usize>,
    store: OnceLock<PostingStore>,
}

impl PostingRoom {
    pub(crate) fn new(limit: u64) -> Self {
        let bytes = usize::try_from(limit).unwrap_or(usize::MAX);
        Self {
            limit: AtomicU64::new(limit),
            bytes: Mutex::new(bytes),
            store: OnceLock::new(),
        }
    }

    pub(crate) fn set_limit(&self, limit: u64) {
        let bytes = usize::try_from(limit).unwrap_or(usize::MAX);
        self.limit.store(limit, Ordering::Relaxed);
        *crate::storage::lock(&self.bytes) = bytes;
        if let Some(store) = self.store.get() {
            store.cache.clear();
            let _ = store.cache.resize(bytes.max(1));
        }
    }

    pub(crate) fn clear(&self) {
        if let Some(store) = self.store.get() {
            store.cache.clear();
        }
    }

    fn get(&self, file: u64, block: usize) -> Option<Arc<SetBlock>> {
        self.store
            .get()?
            .cache
            .get(&(file, block))
            .map(|entry| Arc::clone(&entry.value().block))
    }

    fn put(&self, file: u64, block: usize, decoded: Arc<SetBlock>, file_held: &Arc<AtomicU64>) {
        let limit = usize::try_from(self.limit.load(Ordering::Relaxed)).unwrap_or(usize::MAX);
        if limit == 0 {
            return;
        }
        let weight = decoded.heap_bytes().max(1);
        if weight > limit {
            return;
        }
        let store = self
            .store
            .get_or_init(|| PostingStore::new(*crate::storage::lock(&self.bytes)));
        if weight <= limit / store.shards {
            file_held.fetch_add(weight as u64, Ordering::Relaxed);
            store.cache.insert(
                (file, block),
                CachedPosting {
                    block: decoded,
                    weight,
                    file_held: Arc::clone(file_held),
                },
            );
        }
    }

    fn remove(&self, file: u64, block: usize) {
        if let Some(store) = self.store.get() {
            store.cache.remove(&(file, block));
        }
    }

    #[cfg(test)]
    pub(crate) fn limit(&self) -> u64 {
        self.limit.load(Ordering::Relaxed)
    }
}

/// Shared slot holding a seeds file's active posting cache so its tables may clear it on retry.
pub(super) type PostingSlot = Arc<RwLock<Arc<PostingCache>>>;
/// Weak handle and block count for a shard's posting cache slot.
pub(super) type WeakPostingSlot = (Weak<RwLock<Arc<PostingCache>>>, usize);

/// Handle for one seeds file into a shared bounded LRU [`PostingRoom`].
#[derive(Debug)]
pub(super) struct PostingCache {
    file: u64,
    held: Arc<AtomicU64>,
    room: Arc<PostingRoom>,
    pause: Option<Arc<AtomicUsize>>,
}

impl PostingCache {
    fn new(room: Arc<PostingRoom>, pause: Option<Arc<AtomicUsize>>) -> Self {
        Self {
            file: POSTING_FILES.fetch_add(1, Ordering::Relaxed),
            held: Arc::new(AtomicU64::new(0)),
            room,
            pause,
        }
    }

    fn is_paused(&self) -> bool {
        self.pause
            .as_ref()
            .is_some_and(|p| p.load(Ordering::SeqCst) > 0)
    }

    fn get(&self, block: usize) -> Option<Arc<SetBlock>> {
        if self.is_paused() {
            return None;
        }
        self.room.get(self.file, block)
    }

    fn contains(&self, block: usize) -> bool {
        self.get(block).is_some()
    }

    fn keep(&self, block: usize, decoded: Arc<SetBlock>) {
        if self.is_paused() {
            return;
        }
        self.room.put(self.file, block, decoded, &self.held);
        if self.is_paused() {
            self.room.remove(self.file, block);
        }
    }
}
/// Gives each open seeds file its own key in the color block caches.
static COLOR_FILES: AtomicU64 = AtomicU64::new(0);

/// The decoded zstd color blocks of one thread, least recently used first out. A read holds the
/// blocks it planned to take from here, so its own decoded blocks never evict them.
struct ColorCache {
    blocks: Vec<CachedBlock>,
    clock: u64,
}

struct CachedBlock {
    file: u64,
    block: usize,
    used: u64,
    bytes: Vec<u8>,
}

impl ColorCache {
    const fn new() -> Self {
        Self {
            blocks: Vec::new(),
            clock: 0,
        }
    }

    /// Starts a read and returns its mark.
    fn begin(&mut self) -> u64 {
        self.clock += 2;
        self.clock
    }

    /// Whether `block` of `file` is here; it then stays until the read of `mark` ends.
    fn hold(&mut self, file: u64, block: usize, mark: u64) -> bool {
        let found = self
            .blocks
            .iter_mut()
            .find(|b| (b.file, b.block) == (file, block));
        found.map(|cached| cached.used = mark).is_some()
    }

    fn get(&self, file: u64, block: usize) -> Option<&[u8]> {
        let found = self
            .blocks
            .iter()
            .find(|b| (b.file, b.block) == (file, block));
        found.map(|cached| &cached.bytes[..])
    }

    /// Keeps `bytes` of `block`, in place of the least recently used block not held by `mark`.
    fn keep(&mut self, file: u64, block: usize, mark: u64, bytes: &mut Vec<u8>) {
        let used = mark - 1;
        if self.blocks.len() < CACHED_BLOCKS {
            let bytes = std::mem::take(bytes);
            self.blocks.push(CachedBlock {
                file,
                block,
                used,
                bytes,
            });
            return;
        }
        let free = (self.blocks.iter_mut().filter(|b| b.used < mark)).min_by_key(|b| b.used);
        if let Some(cached) = free {
            (cached.file, cached.block, cached.used) = (file, block, used);
            std::mem::swap(&mut cached.bytes, bytes);
        }
    }
}

// Take ownership while visiting ranges so recursive lookups can use their own buffer.
struct ReadScratch(Vec<u8>);

impl Drop for ReadScratch {
    fn drop(&mut self) {
        if self.0.capacity() <= RETAINED_BYTES {
            READ_BUFFER.set(std::mem::take(&mut self.0));
        }
    }
}

/// Issues a non-faulting L1/L2/L3 read prefetch hint for `ptr` on x86_64.
#[inline(always)]
fn prefetch_read(ptr: *const u8) {
    #[cfg(target_arch = "x86_64")]
    {
        // SAFETY: `_mm_prefetch` is an SSE non-faulting hint available on all x86_64 CPUs.
        unsafe {
            std::arch::x86_64::_mm_prefetch(ptr.cast::<i8>(), std::arch::x86_64::_MM_HINT_T0);
        }
    }
    #[cfg(not(target_arch = "x86_64"))]
    let _ = ptr;
}

/// Bytes per 256-bit Bloom block (8 little-endian u32 words).
const BLOOM_BLOCK_BYTES: usize = 32;
/// Odd multipliers that pick one bit in each word of a 256-bit split-block Bloom filter.
pub(crate) const BLOOM_SALTS: [u32; 8] = [
    0x47b6_137b,
    0x4497_4d91,
    0x8824_ad5b,
    0xa2b7_289d,
    0x7054_95c7,
    0x2df1_424b,
    0x9efc_4947,
    0x5c6b_fb31,
];

/// Compact in-RAM split-block Bloom filter over the keys of the overflow tier.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(crate) struct OverflowFilter {
    blocks: Vec<BloomBlock>,
    #[cfg(target_arch = "x86_64")]
    use_avx2: bool,
}

/// One 256-bit block of the overflow filter, aligned so that it never spans two cache lines.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq, bytemuck::Pod, bytemuck::Zeroable)]
#[repr(C, align(32))]
pub(crate) struct BloomBlock([u32; 8]);

impl BloomBlock {
    #[inline(always)]
    pub(crate) fn prefetch(&self) -> &Self {
        prefetch_read(std::ptr::from_ref(self).cast());
        self
    }
}

struct OverflowPairs(OverflowFilter);

impl Default for OverflowFilter {
    fn default() -> Self {
        Self::new(0)
    }
}

impl OverflowFilter {
    /// An empty filter sized for `overflow_seeds` keys (0 blocks when there are none).
    pub(crate) fn new(overflow_seeds: u64) -> Self {
        let blocks = Self::block_count(overflow_seeds);
        Self::from_blocks(vec![BloomBlock::default(); blocks])
    }

    fn from_blocks(blocks: Vec<BloomBlock>) -> Self {
        Self {
            blocks,
            #[cfg(target_arch = "x86_64")]
            use_avx2: std::arch::is_x86_feature_detected!("avx2"),
        }
    }

    /// Number of 256-bit blocks for `overflow_seeds` keys.
    pub(crate) fn block_count(overflow_seeds: u64) -> usize {
        if overflow_seeds == 0 {
            0
        } else {
            overflow_seeds
                .saturating_mul(u64::from(FILTER_BITS))
                .div_ceil(256)
                .max(1) as usize
        }
    }

    /// Encoded size in bytes.
    pub(crate) fn byte_len(&self) -> u64 {
        (self.blocks.len() * BLOOM_BLOCK_BYTES) as u64
    }

    pub(crate) fn blocks(&self) -> &[BloomBlock] {
        &self.blocks
    }

    #[cfg(target_arch = "x86_64")]
    pub(crate) fn uses_avx2(&self) -> bool {
        self.use_avx2
    }

    /// Inserts a key of the overflow tier.
    #[inline]
    pub(crate) fn insert(&mut self, raw_key: u64) {
        if self.blocks.is_empty() {
            return;
        }
        let (block, bits) = bloom_place(raw_key, self.blocks.len() as u64);
        let words = &mut self.blocks[block as usize].0;
        for (word, bit) in words.iter_mut().zip(bits) {
            *word |= bit;
        }
    }

    #[inline(always)]
    fn probe(&self, raw: u64) -> Option<OverflowProbe<'_>> {
        if self.blocks.is_empty() {
            return None;
        }
        let (mixed, low) = bloom_mix(raw);
        Some(OverflowProbe {
            block: bloom_block(&self.blocks, mixed),
            low,
        })
    }

    #[inline(always)]
    pub(crate) fn prefetch(&self, raw: u64) -> Option<OverflowProbe<'_>> {
        let probe = self.probe(raw)?;
        prefetch_read(std::ptr::from_ref(probe.block).cast());
        Some(probe)
    }

    #[inline(always)]
    pub(crate) fn allows(&self, probe: Option<OverflowProbe<'_>>) -> bool {
        let Some(OverflowProbe { block, low }) = probe else {
            return false;
        };
        #[cfg(target_arch = "x86_64")]
        if self.use_avx2 {
            // SAFETY: Runtime detection selects AVX2. BloomBlock guarantees 32-byte alignment.
            return unsafe { test_raw_avx2(block, low, bloom_salts_avx2(), bloom_ones_avx2()) };
        }
        test_block(block, bloom_bits(low))
    }

    /// Returns whether `raw_key` may be in the overflow tier.
    #[inline]
    pub(crate) fn may_hold(&self, raw_key: u64) -> bool {
        self.allows(self.probe(raw_key))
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
                for word in &block.0 {
                    write(&word.to_le_bytes())?;
                }
            }
        }
        Ok(())
    }

    /// Verifies the filter CRC before converting the blocks to native byte order.
    pub(crate) fn read_from(
        source: &dyn ReadAt,
        section: &Range<u64>,
        overflow_seeds: u64,
        expected_crc: u32,
        fetched: Option<Vec<BloomBlock>>,
    ) -> Result<Self, IndexError> {
        let expected = Self::block_count(overflow_seeds);
        let expected_bytes = (expected * BLOOM_BLOCK_BYTES) as u64;
        if section.end - section.start != expected_bytes {
            return Err(IndexError::format("seeds overflow filter"));
        }
        if expected == 0 {
            return Ok(Self::default());
        }
        let mut blocks = match fetched {
            Some(blocks) => blocks,
            None => {
                let mut blocks = vec![BloomBlock::default(); expected];
                read_exact_ahead(source, section.start, bytemuck::cast_slice_mut(&mut blocks))?;
                blocks
            }
        };
        let raw = bytemuck::cast_slice_mut::<BloomBlock, u8>(&mut blocks);
        if crc32fast::hash(raw) != expected_crc {
            return Err(IndexError::Checksum("seeds overflow filter".into()));
        }
        #[cfg(target_endian = "big")]
        for block in &mut blocks {
            for word in &mut block.0 {
                *word = u32::from_le(*word);
            }
        }
        Ok(Self::from_blocks(blocks))
    }
}

#[derive(Clone, Copy)]
pub(crate) struct OverflowProbe<'a> {
    block: &'a BloomBlock,
    low: u32,
}

pub(crate) struct AnyOverflow<'a> {
    blocks: Vec<&'a [BloomBlock]>,
    #[cfg(target_arch = "x86_64")]
    use_avx2: bool,
}

impl<'a> AnyOverflow<'a> {
    fn new(filters: impl Iterator<Item = &'a OverflowFilter>) -> Self {
        let mut group = Self {
            blocks: Vec::new(),
            #[cfg(target_arch = "x86_64")]
            use_avx2: true,
        };
        for filter in filters.filter(|filter| !filter.blocks.is_empty()) {
            group.blocks.push(&filter.blocks);
            #[cfg(target_arch = "x86_64")]
            {
                group.use_avx2 &= filter.use_avx2;
            }
        }
        group
    }

    pub(crate) fn blocks(&self) -> &[&'a [BloomBlock]] {
        &self.blocks
    }

    #[cfg(target_arch = "x86_64")]
    pub(crate) fn uses_avx2(&self) -> bool {
        self.use_avx2
    }
}

#[inline(always)]
pub(crate) fn bloom_block(blocks: &[BloomBlock], mixed: u64) -> &BloomBlock {
    let index = bloom_index(mixed, blocks.len() as u64);
    &blocks[index as usize]
}

#[inline(always)]
pub(crate) fn test_block(block: &BloomBlock, bits: [u32; 8]) -> bool {
    block.0.iter().zip(bits).all(|(word, bit)| word & bit != 0)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
pub(crate) fn bloom_salts_avx2() -> std::arch::x86_64::__m256i {
    // SAFETY: The salts occupy exactly 32 bytes and the load permits unaligned data.
    unsafe { std::arch::x86_64::_mm256_loadu_si256(BLOOM_SALTS.as_ptr().cast()) }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
pub(crate) fn bloom_ones_avx2() -> std::arch::x86_64::__m256i {
    std::arch::x86_64::_mm256_set1_epi32(1)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
pub(crate) fn bloom_mask(
    low: u32,
    salts: std::arch::x86_64::__m256i,
    ones: std::arch::x86_64::__m256i,
) -> std::arch::x86_64::__m256i {
    use std::arch::x86_64::*;
    let products = _mm256_mullo_epi32(_mm256_set1_epi32(low as i32), salts);
    _mm256_sllv_epi32(ones, _mm256_srli_epi32::<27>(products))
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
fn test_raw_avx2(
    block: &BloomBlock,
    low: u32,
    salts: std::arch::x86_64::__m256i,
    ones: std::arch::x86_64::__m256i,
) -> bool {
    test_block_avx2(block, bloom_mask(low, salts, ones))
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
pub(crate) fn test_block_avx2(block: &BloomBlock, mask: std::arch::x86_64::__m256i) -> bool {
    use std::arch::x86_64::*;

    // SAFETY: BloomBlock consists of eight words aligned to 32 bytes.
    let words = unsafe { _mm256_load_si256(block.0.as_ptr().cast()) };
    _mm256_testc_si256(words, mask) != 0
}

/// Block and bit selector shared by the index and screen filters.
#[inline(always)]
pub(crate) fn bloom_hash(key: u64, blocks: u64) -> (u64, u32) {
    let (mixed, low) = bloom_mix(key);
    (bloom_index(mixed, blocks), low)
}

#[inline(always)]
pub(crate) fn bloom_mix(key: u64) -> (u64, u32) {
    let mixed = key.wrapping_mul(0x9e37_79b9_7f4a_7c15);
    (mixed, (mixed as u32) ^ ((mixed >> 32) as u32))
}

#[inline(always)]
fn bloom_index(mixed: u64, blocks: u64) -> u64 {
    ((u128::from(mixed) * u128::from(blocks)) >> 64) as u64
}

#[inline(always)]
pub(crate) fn bloom_bits(low: u32) -> [u32; 8] {
    BLOOM_SALTS.map(|salt| 1u32 << (low.wrapping_mul(salt) >> 27))
}

#[inline]
pub(crate) fn bloom_place(key: u64, blocks: u64) -> (u64, [u32; 8]) {
    let (block, low) = bloom_hash(key, blocks);
    (block, bloom_bits(low))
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
    /// Whether the seed lies in the overflow tier.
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
        let sets = parts.iter().map(|part| part.ids.len()).sum();
        let entries = parts.iter().map(|part| part.entries.len()).sum();
        let mut joined = Self {
            ids: Vec::with_capacity(sets),
            starts: Vec::with_capacity(sets + 1),
            entries: Vec::with_capacity(entries),
        };
        joined.starts.push(0);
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

enum ColorOffsetTable {
    U32(Vec<u32>),
    U64(Vec<u64>),
}

impl ColorOffsetTable {
    #[inline]
    fn range(&self, multi_idx: usize) -> Option<Range<usize>> {
        match self {
            Self::U32(offsets) => {
                let start = *offsets.get(multi_idx)? as usize;
                let end = *offsets.get(multi_idx + 1)? as usize;
                Some(start..end)
            }
            Self::U64(offsets) => {
                let start = *offsets.get(multi_idx)? as usize;
                let end = *offsets.get(multi_idx + 1)? as usize;
                Some(start..end)
            }
        }
    }
}

/// Pre-decoded multi-entry color-set offset table plus page-verified raw section 4 bytes for O(1)
/// zero-allocation color-set lookups during resharding.
pub(crate) struct PinnedColors {
    entries: u64,
    offsets: ColorOffsetTable,
    data: Vec<u8>,
}

impl PinnedColors {
    /// Decodes the entries of `id` (singleton or multi-entry) directly into `out`.
    #[inline]
    pub(crate) fn decode_into(&self, id: ColorSetId, out: &mut Vec<u32>) -> Result<(), IndexError> {
        let raw = u64::from(id.0);
        if raw < self.entries {
            out.push(id.0);
            return Ok(());
        }
        let bytes = self.shared_bytes((raw - self.entries) as usize)?;
        decode_color_set(bytes, self.entries, out).ok_or_else(|| IndexError::format("color set"))
    }

    pub(super) fn shared_bytes(&self, rank: usize) -> Result<&[u8], IndexError> {
        let range = self
            .offsets
            .range(rank)
            .ok_or_else(|| IndexError::format("color set id past the last set"))?;
        self.data
            .get(range)
            .ok_or_else(|| IndexError::format("color set offset past section end"))
    }
}

/// Hands out the color sets at ascending, disjoint logical ranges from the blocks of the color
/// set stream, given in order. A set within one block is lent from it; others are joined first.
struct SetWalk<'a, V> {
    ranges: &'a [Range<u64>],
    next: usize,
    /// The bytes so far of a set that continues into later blocks.
    window: Vec<u8>,
    visit: V,
}

impl<V: FnMut(&[u8]) -> Result<(), IndexError>> SetWalk<'_, V> {
    /// Takes the logical bytes `data` of the block at logical offset `start`.
    fn block(&mut self, start: u64, data: &[u8]) -> Result<(), IndexError> {
        let visit = &mut self.visit;
        let end = start + data.len() as u64;
        while let Some(range) = self.ranges.get(self.next).filter(|r| r.start < end) {
            // An empty set needs no block; only damaged offsets give one.
            if range.is_empty() {
                visit(&[])?;
                self.next += 1;
                continue;
            }
            let piece = &data[(range.start.max(start) - start) as usize..];
            let piece = &piece[..piece
                .len()
                .min((range.end - range.start.max(start)) as usize)];
            if range.end > end {
                self.window.extend_from_slice(piece);
                return Ok(());
            }
            if range.start < start {
                self.window.extend_from_slice(piece);
                visit(&self.window)?;
                self.window.clear();
            } else {
                visit(piece)?;
            }
            self.next += 1;
        }
        Ok(())
    }

    /// Visits the sets left after the last block, which can only be empty.
    fn finish(mut self) -> Result<(), IndexError> {
        while let Some(range) = self.ranges.get(self.next) {
            if !range.is_empty() || !self.window.is_empty() {
                return Err(IndexError::format("color set past its blocks"));
            }
            (self.visit)(&[])?;
            self.next += 1;
        }
        Ok(())
    }
}

/// The buckets of one read: the page table of their part and where each requested bucket lies.
#[derive(Clone, Copy)]
struct BucketView<'a> {
    table: &'a PartTable,
    slots: &'a [BucketSlot],
}

impl<'a> BucketView<'a> {
    fn new(table: &'a PartTable, slots: &'a [BucketSlot]) -> Self {
        Self { table, slots }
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
    fn mark_verified(&self, page: usize) -> bool {
        let bit = 1u64 << (page % 64);
        self.words
            .get(page / 64)
            .is_some_and(|word| word.fetch_or(bit, Ordering::Release) & bit == 0)
    }
}

/// Page CRC-32 directory and lock-free verified-page cache for one page-checked section.
struct VerifiedSection {
    page_bits: u32,
    crcs: Vec<u32>,
    verified: VerifiedPages,
}

impl VerifiedSection {
    fn new(page_bits: u32, crcs: Vec<u32>) -> Self {
        let verified = VerifiedPages::new(crcs.len());
        Self {
            page_bits,
            crcs,
            verified,
        }
    }
}

pub(super) type PageCache = Arc<std::sync::Mutex<foyer::Cache<u64, Arc<[u8]>>>>;

pub(super) fn page_cache(bytes: usize) -> foyer::Cache<u64, Arc<[u8]>> {
    foyer::CacheBuilder::new(bytes)
        .with_shards(16)
        .with_eviction_config(foyer::SieveConfig {})
        .with_weighter(|_: &u64, page: &Arc<[u8]>| page.len() + 128)
        .build()
}

/// An open seeds file, read by offset from a local file or S3.
pub struct SeedFile {
    source: Arc<dyn ReadAt>,
    /// The header as read when the file was opened.
    header: [u8; SEED_HEADER_BYTES],
    bucket_bits: u32,
    overflow_bucket_bits: u32,
    /// Bits of the keys of each tier.
    widths: KeyWidths,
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
    pub(crate) overflow_filter: Arc<OverflowFilter>,
    overflow_pairs: OnceLock<Option<OverflowPairs>>,
    pair_windows: AtomicU64,
    pub(super) scheme: Option<SeedScheme>,
    #[cfg(target_arch = "x86_64")]
    use_popcnt: bool,
    sketch_pages: VerifiedSection,
    overflow_sketch_pages: VerifiedSection,
    offsets_pages: VerifiedSection,
    color_sets_pages: VerifiedSection,
    mapped_offsets: Option<ColorOffsetTable>,
    color_blocks: ColorBlocks,
    /// The key of this file in the color block caches.
    color_file: u64,
    pinned_colors: OnceLock<Option<PinnedColors>>,
    color_reads: AtomicU64,
    locators: Option<PartTable>,
    overflow_locators: Option<PartTable>,
    pub(super) pages: Option<PageCache>,
    pub(super) page_pause: Option<Arc<std::sync::atomic::AtomicUsize>>,
    /// File offsets past the current window that CLI search on CephFS hints; none elsewhere.
    pub(super) hint_ahead: Option<u64>,
    locator_pages: VerifiedSection,
    overflow_locator_pages: VerifiedSection,
    posting_pages: VerifiedSection,
    posting_blocks: SetBlocks,
    /// Optional all-resident Section 9 posting blocks pinned for lock-free bulk reshard reads.
    pinned_postings: OnceLock<Arc<[SetBlock]>>,
    /// The kept posting blocks, replaced as a whole when cleared; reads hold the one they began
    /// with until they end.
    posting_cache: PostingSlot,
    cold_locators: AtomicU64,
    locator_calls: AtomicU64,
    warm_limit: OnceLock<u64>,
    warmed: [OnceLock<()>; 2],
    /// The most bytes of one lent span, `MAP_BYTES`.
    map_bytes: u64,
    /// Number of page CRC-32 hashes computed in `read_checked_ranges` (for tests).
    #[cfg(test)]
    page_crc_checks: AtomicU64,
    /// Number of locator buckets read in `read_locator_buckets` /
    /// `load_overflow_locators` (for tests).
    #[cfg(test)]
    locator_bucket_reads: AtomicU64,
    /// Number of posting blocks read (for tests).
    #[cfg(test)]
    posting_reads: AtomicU64,
}

impl SeedFile {
    /// Reads and checks the header, bucket tables, page CRCs and overflow filter.
    pub fn open(source: Arc<dyn ReadAt>) -> Result<Self, IndexError> {
        let mut header = [0u8; SEED_HEADER_BYTES];
        source.read_exact_at(0, &mut header)?;
        Self::open_header(source, header, None)
    }

    pub(crate) fn open_header(
        source: Arc<dyn ReadAt>,
        header: [u8; SEED_HEADER_BYTES],
        fetched: Option<Metadata>,
    ) -> Result<Self, IndexError> {
        let (sections, crcs) = header_sections(&header)?;
        let manifest = header_manifest(&header);
        let field = |at: usize| u64_at(&header, at).unwrap_or_default();
        let page_count = |index: usize| u32_at(&header, PAGES_AT + 4 * index).unwrap_or(0) as usize;
        let bucket_bits = u32::from(header[BUCKET_BITS_AT]);
        let overflow_bucket_bits = u32::from(header[OVERFLOW_BUCKETS_AT]);
        let widths = header_widths(&header);
        let page_bits = u32::from(header[PAGE_BITS_AT]);
        let locator_bits = u32::from(header[LOCATOR_BITS_AT]);
        let bucket_range = u32::from(MIN_BUCKET_BITS)..=u32::from(MAX_BUCKET_BITS);
        let overflow_seeds = field(OVERFLOW_SEEDS_AT);
        let overflow_valid = if overflow_seeds == 0 {
            overflow_bucket_bits == 0
        } else {
            bucket_range.contains(&overflow_bucket_bits) && overflow_bucket_bits <= widths.overflow
        };
        if !bucket_range.contains(&bucket_bits) || bucket_bits > widths.main || !overflow_valid {
            return Err(IndexError::format("seeds file parameters"));
        }
        check_sections(
            &sections,
            page_bits,
            locator_bits,
            &manifest.0,
            source.size(),
        )?;
        let buckets = 1usize << bucket_bits;
        let overflow_buckets = if overflow_bucket_bits == 0 {
            0
        } else {
            1usize << overflow_bucket_bits
        };
        let (sketch_pages, overflow_sketch_pages, locator_pages, overflow_locator_pages) =
            (page_count(0), page_count(1), page_count(2), page_count(3));
        let section_pages = |idx: usize| {
            let bits = if idx < 6 { page_bits } else { locator_bits };
            (sections[idx].end - sections[idx].start).div_ceil(1 << bits) as usize
        };
        let mut fetched = match fetched {
            None if source.read_cost() == ReadCost::Request => {
                Some(Metadata::load(source.as_ref(), &header, &mut [])?)
            }
            other => other,
        };
        let filter = fetched
            .as_mut()
            .map(|data| std::mem::take(&mut data.filter));
        let tables = fetched
            .as_ref()
            .map_or(source.as_ref(), |data| data as &dyn ReadAt);
        let mut sketch_hasher = crc32fast::Hasher::new();
        let mut at = sections[5].start;
        let color_bytes = field(COLOR_BYTES_AT);
        let color_count = usize::try_from(color_bytes.div_ceil(COLOR_BLOCK))
            .map_err(|_| IndexError::format("seeds color sets"))?;
        let expected_sketch_dir = PartTable::encoded_bytes(sketch_pages)
            + if overflow_bucket_bits > 0 {
                PartTable::encoded_bytes(overflow_sketch_pages)
            } else {
                0
            }
            + 4 * (section_pages(0) + section_pages(1) + section_pages(3) + section_pages(4))
            + ColorBlocks::encoded_bytes(color_count);
        if sections[5].end - sections[5].start != expected_sketch_dir as u64 {
            return Err(IndexError::format("seeds sketch directory"));
        }
        let sketch = PartTable::read_from(
            tables,
            at,
            page_bits,
            buckets,
            sketch_pages,
            sections[0].end - sections[0].start,
            &mut sketch_hasher,
        )?;
        at += PartTable::encoded_bytes(sketch_pages) as u64;
        let overflow_sketch = if overflow_bucket_bits > 0 {
            let part = PartTable::read_from(
                tables,
                at,
                page_bits,
                overflow_buckets,
                overflow_sketch_pages,
                sections[1].end - sections[1].start,
                &mut sketch_hasher,
            )?;
            at += PartTable::encoded_bytes(overflow_sketch_pages) as u64;
            Some(part)
        } else {
            if overflow_sketch_pages != 0 || !sections[1].is_empty() {
                return Err(IndexError::format("seeds overflow sketch"));
            }
            None
        };
        let sketch_page_crcs = read_u32_vec(tables, &mut at, section_pages(0), &mut sketch_hasher)?;
        let overflow_sketch_crcs =
            read_u32_vec(tables, &mut at, section_pages(1), &mut sketch_hasher)?;
        let offsets_page_crcs =
            read_u32_vec(tables, &mut at, section_pages(3), &mut sketch_hasher)?;
        let set_page_crcs = read_u32_vec(tables, &mut at, section_pages(4), &mut sketch_hasher)?;
        let color_ends = read_u64_vec(tables, &mut at, color_count, &mut sketch_hasher)?;
        if at != sections[5].end || sketch_hasher.finalize() != crcs[5] {
            return Err(IndexError::Checksum("seeds sketch directory".into()));
        }
        let overflow_filter = OverflowFilter::read_from(
            source.as_ref(),
            &sections[2],
            overflow_seeds,
            crcs[2],
            filter,
        )?;
        let length = |index: usize| sections[index].end - sections[index].start;
        let (mut posting_crcs, mut posting_rows) = (Vec::new(), Vec::new());
        let postings = field(POSTINGS_AT);
        let posting_blocks = usize::try_from(field(POSTING_BLOCKS_AT))
            .ok()
            .filter(|&blocks| blocks as u64 <= length(POSTINGS))
            .ok_or_else(|| IndexError::format("seeds locator postings"))?;
        // Read Section 8 (locator directory) when locators are present.
        let (locators, overflow_locators, locator_page_crcs, overflow_locator_crcs) =
            if locator_pages > 0 {
                let mut loc_hasher = crc32fast::Hasher::new();
                let mut at = sections[LOCATOR_DIRECTORY].start;
                let expected_loc_dir = PartTable::encoded_bytes(locator_pages)
                    + if overflow_bucket_bits > 0 {
                        PartTable::encoded_bytes(overflow_locator_pages)
                    } else {
                        0
                    }
                    + 4 * (section_pages(MAIN_LOCATORS) + section_pages(OVERFLOW_LOCATORS))
                    + 4 * section_pages(POSTINGS)
                    + ROW_BYTES * posting_blocks;
                if length(LOCATOR_DIRECTORY) != expected_loc_dir as u64 {
                    return Err(IndexError::format("seeds locator directory"));
                }
                let loc = PartTable::read_from(
                    tables,
                    at,
                    locator_bits,
                    buckets,
                    locator_pages,
                    length(MAIN_LOCATORS),
                    &mut loc_hasher,
                )?;
                at += PartTable::encoded_bytes(locator_pages) as u64;
                let ov_loc = if overflow_bucket_bits > 0 {
                    let part = PartTable::read_from(
                        tables,
                        at,
                        locator_bits,
                        overflow_buckets,
                        overflow_locator_pages,
                        length(OVERFLOW_LOCATORS),
                        &mut loc_hasher,
                    )?;
                    at += PartTable::encoded_bytes(overflow_locator_pages) as u64;
                    Some(part)
                } else {
                    if overflow_locator_pages != 0 || !sections[OVERFLOW_LOCATORS].is_empty() {
                        return Err(IndexError::format("seeds overflow locators"));
                    }
                    None
                };
                let hasher = &mut loc_hasher;
                let loc_crcs = read_u32_vec(tables, &mut at, section_pages(MAIN_LOCATORS), hasher)?;
                let ov_loc_crcs =
                    read_u32_vec(tables, &mut at, section_pages(OVERFLOW_LOCATORS), hasher)?;
                posting_crcs = read_u32_vec(tables, &mut at, section_pages(POSTINGS), hasher)?;
                let words = read_u64_vec(tables, &mut at, 2 * posting_blocks, hasher)?;
                posting_rows = (words.as_chunks::<2>().0.iter())
                    .map(|&[block, end]| SetRow {
                        first: block as u32,
                        logical: (block >> 32) as u32,
                        end,
                    })
                    .collect();
                if at != sections[LOCATOR_DIRECTORY].end
                    || loc_hasher.finalize() != crcs[LOCATOR_DIRECTORY]
                {
                    return Err(IndexError::Checksum("seeds locator directory".into()));
                }
                (Some(loc), ov_loc, loc_crcs, ov_loc_crcs)
            } else {
                if sections[MAIN_LOCATORS..]
                    .iter()
                    .any(|section| !section.is_empty())
                    || overflow_locator_pages != 0
                    || postings != 0
                {
                    return Err(IndexError::format("seeds locator directory"));
                }
                (None, None, Vec::new(), Vec::new())
            };
        let posting_blocks = SetBlocks::new(posting_rows, postings, length(POSTINGS))?;
        let posting_cache = PostingCache::new(shared_room(), None);
        let multi_color_sets = field(MULTI_SETS_AT);
        if (multi_color_sets == 0) != (color_bytes == 0)
            || color_bytes < multi_color_sets
            || multi_color_sets == 0 && (!sections[3].is_empty() || !sections[4].is_empty())
        {
            return Err(IndexError::format("seeds color sets"));
        }
        let color_blocks =
            ColorBlocks::new(color_bytes, color_ends, sections[4].end - sections[4].start)?;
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
            widths,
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
            overflow_filter: Arc::new(overflow_filter),
            overflow_pairs: OnceLock::new(),
            pair_windows: AtomicU64::new(0),
            scheme: None,
            #[cfg(target_arch = "x86_64")]
            use_popcnt: std::arch::is_x86_feature_detected!("popcnt"),
            sketch_pages: VerifiedSection::new(page_bits, sketch_page_crcs),
            overflow_sketch_pages: VerifiedSection::new(page_bits, overflow_sketch_crcs),
            offsets_pages: VerifiedSection::new(page_bits, offsets_page_crcs),
            color_sets_pages: VerifiedSection::new(page_bits, set_page_crcs),
            mapped_offsets: None,
            color_blocks,
            color_file: COLOR_FILES.fetch_add(1, Ordering::Relaxed),
            pinned_colors: OnceLock::new(),
            color_reads: AtomicU64::new(0),
            locators,
            overflow_locators,
            pages: None,
            page_pause: None,
            hint_ahead: None,
            locator_pages: VerifiedSection::new(locator_bits, locator_page_crcs),
            overflow_locator_pages: VerifiedSection::new(locator_bits, overflow_locator_crcs),
            posting_pages: VerifiedSection::new(locator_bits, posting_crcs),
            posting_blocks,
            pinned_postings: OnceLock::new(),
            posting_cache: Arc::new(RwLock::new(Arc::new(posting_cache))),
            cold_locators: AtomicU64::new(0),
            locator_calls: AtomicU64::new(0),
            warm_limit: OnceLock::new(),
            warmed: Default::default(),
            map_bytes: MAP_BYTES,
            #[cfg(test)]
            page_crc_checks: AtomicU64::new(0),
            #[cfg(test)]
            locator_bucket_reads: AtomicU64::new(0),
            #[cfg(test)]
            posting_reads: AtomicU64::new(0),
        })
    }

    /// The header as read when the file was opened: the size and CRC-32 of every section.
    pub fn header(&self) -> &[u8; SEED_HEADER_BYTES] {
        &self.header
    }

    pub(crate) fn header_main(header: &[u8; SEED_HEADER_BYTES]) -> u64 {
        u64_at(header, MAIN_SEEDS_AT).unwrap()
    }

    /// Bits of a main-tier key that select a bucket.
    pub fn bucket_bits(&self) -> u32 {
        self.bucket_bits
    }

    /// Bits of an overflow-tier key that select a bucket, or 0 when the overflow tier is empty.
    pub fn overflow_bucket_bits(&self) -> u32 {
        self.overflow_bucket_bits
    }

    /// Bits of the keys of each tier.
    pub fn widths(&self) -> KeyWidths {
        self.widths
    }

    /// The window width is only in the manifest. Standalone readers have no shard head.
    pub(crate) fn scheme(&self) -> Result<SeedScheme, IndexError> {
        if let Some(scheme) = self.scheme {
            return Ok(scheme);
        }
        let (manifest, _, _) = super::Manifest::read_from(self.source.as_ref())?;
        check_parameters(&self.header, &manifest.parameters)?;
        Ok(manifest.parameters.scheme)
    }

    /// The bucket of a main-tier key: its top bits.
    pub fn bucket(&self, key: u64) -> u32 {
        (key >> (self.widths.main - self.bucket_bits)) as u32
    }

    pub(crate) fn sketch_page(&self, key: u64) -> Option<u64> {
        let (table, bucket, section) = if self.widths.is_overflow(key) {
            (
                self.overflow_sketch.as_ref()?,
                self.overflow_bucket(self.widths.payload(key)),
                1,
            )
        } else {
            (&self.sketch, self.bucket(key), 0)
        };
        Some(self.sections[section].start + table.locate(bucket as usize)?.pages.start)
    }

    pub(crate) fn locator_page(&self, seed: StoredSeed) -> Option<u64> {
        let (table, section) = if seed.overflow {
            (self.overflow_locators.as_ref()?, 7)
        } else {
            (self.locators.as_ref()?, 6)
        };
        Some(self.sections[section].start + table.locate(seed.bucket as usize)?.pages.start)
    }

    /// The check value of a main-tier key: its bits after the bucket bits.
    fn check(&self, key: u64) -> u64 {
        key & ((1u64 << (self.widths.main - self.bucket_bits)) - 1)
    }

    fn overflow_bucket(&self, raw_key: u64) -> u32 {
        (raw_key >> (self.widths.overflow - self.overflow_bucket_bits)) as u32
    }

    fn overflow_check(&self, raw_key: u64) -> u64 {
        raw_key & ((1u64 << (self.widths.overflow - self.overflow_bucket_bits)) - 1)
    }

    /// Entries of the shard.
    pub fn entry_count(&self) -> u64 {
        self.entries
    }

    /// Stored seeds across both tiers: distinct seed keys.
    pub fn seed_count(&self) -> u64 {
        self.main_seeds + self.overflow_seeds
    }

    /// Stored seeds in the main tier.
    pub fn main_seed_count(&self) -> u64 {
        self.main_seeds
    }

    /// Stored seeds in the overflow tier.
    pub fn overflow_seed_count(&self) -> u64 {
        self.overflow_seeds
    }

    /// Bytes in RAM of the page tables of all parts.
    pub fn table_bytes(&self) -> u64 {
        let tables = [
            &self.locators,
            &self.overflow_sketch,
            &self.overflow_locators,
        ];
        let optional = tables.into_iter().flatten().map(PartTable::resident_bytes);
        let colors = self.color_blocks.resident_bytes();
        let postings = self.posting_blocks.resident_bytes();
        self.sketch.resident_bytes() + optional.sum::<u64>() + colors + postings
    }

    /// Bytes in RAM of the overflow filter.
    pub fn filter_bytes(&self) -> u64 {
        self.overflow_filter.byte_len()
    }

    /// Uncompressed bytes of all multi-entry color sets.
    pub(crate) fn color_bytes(&self) -> u64 {
        self.color_blocks.bytes()
    }

    /// Bytes of the flat offsets of the multi-entry color sets once decoded: 4 or 8 for each
    /// set and its end, as wide as `decode_offsets` makes them.
    pub(crate) fn offset_bytes(&self) -> u64 {
        let width = if self.color_bytes() <= u64::from(u32::MAX) {
            4
        } else {
            8
        };
        match self.multi_color_sets {
            0 => 0,
            sets => (sets + 1) * width,
        }
    }

    pub(crate) fn overflow_filter(&self) -> &OverflowFilter {
        &self.overflow_filter
    }

    pub(crate) fn prepare_pairs(&self, windows: u64) {
        if windows == 0
            || self.overflow_seeds == 0
            || self.widths.overflow != 49
            || self.overflow_pairs.get().is_some()
        {
            return;
        }
        let previous = self.pair_windows.fetch_add(windows, Ordering::Relaxed);
        let section = &self.sections[1];
        let cost = self
            .source
            .read_cost_at(section.start, section.end - section.start);
        let threshold = match cost {
            ReadCost::Local | ReadCost::Network => PAIR_WINDOWS,
            ReadCost::Request => REMOTE_WINDOWS,
        };
        if previous.saturating_add(windows) >= threshold {
            // A failed optional scan must leave ordinary checked lookups in charge.
            self.overflow_pairs
                .get_or_init(|| self.build_pairs().ok().flatten());
        }
    }

    pub(crate) fn rejects_window(&self, window: &QueryWindow, mode: usize) -> bool {
        if self.overflow_seed_count() == 0 {
            return true;
        }
        if self.widths.overflow != 49 || mode == 0 {
            return false;
        }
        self.overflow_pairs
            .get()
            .and_then(Option::as_ref)
            .is_some_and(|pairs| !window.matches_pairs(mode == 3, |key| pairs.0.may_hold(key)))
    }

    fn build_pairs(&self) -> Result<Option<OverflowPairs>, IndexError> {
        let section = &self.sections[1];
        let bytes = section.end - section.start;
        let limit = match self.source.read_cost_at(section.start, bytes) {
            ReadCost::Request => 2 << 20,
            ReadCost::Local | ReadCost::Network => 8 << 20,
        };
        if bytes > limit || bytes == 0 {
            return Ok(None);
        }
        let scheme = self.scheme()?;
        if scheme.k != 25 || scheme.gate_ranks == 0 {
            return Ok(None);
        }
        let blocks = self
            .overflow_seeds
            .saturating_mul(6 * 24)
            .div_ceil(256)
            .min((4 << 20) / BLOOM_BLOCK_BYTES as u64);
        let mut filter = OverflowFilter::from_blocks(vec![BloomBlock::default(); blocks as usize]);
        let shift = self.widths.overflow - self.overflow_bucket_bits;
        let buckets = 1u32 << self.overflow_bucket_bits;
        let mut seen = 0u64;
        for first in (0..buckets).step_by(4096) {
            let range: Vec<_> = (first..buckets.min(first + 4096)).collect();
            self.read_overflow_sketches(&range, |bucket, part| {
                let prefix = u64::from(bucket) << shift;
                part.for_each_check(|_, check| {
                    let word = strand_word(unmix_key(prefix | check, self.widths.overflow), 25);
                    target_pairs(word, |pair| {
                        filter.insert(pair);
                        false
                    });
                    seen += 1;
                });
                Ok(())
            })?;
        }
        Ok((seen == self.overflow_seeds).then_some(OverflowPairs(filter)))
    }

    pub(crate) fn overflow_group<'a>(files: &[&'a Self]) -> AnyOverflow<'a> {
        AnyOverflow::new(files.iter().map(|file| file.overflow_filter()))
    }

    /// Whether the in-RAM overflow filter allows `key`; always true for main-tier keys.
    #[inline]
    pub fn may_hold_key(&self, key: u64) -> bool {
        if self.widths.is_overflow(key) {
            self.overflow_filter.may_hold(self.widths.payload(key))
        } else {
            true
        }
    }

    /// Prefetches the in-RAM overflow filter block for `key` if it is an overflow-tier key.
    #[inline]
    pub fn prefetch_key(&self, key: u64) {
        if self.widths.is_overflow(key) {
            self.overflow_filter.prefetch(self.widths.payload(key));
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
        (self.locators.as_ref())
            .map(|_| self.sections[POSTINGS].start..self.sections[LOCATOR_DIRECTORY].end)
    }

    /// Finds the stored seed of a single seed key, checking the in-RAM overflow filter first for
    /// an overflow-tier key.
    pub fn find_key(&self, key: u64) -> Result<Option<StoredSeed>, IndexError> {
        if !self.may_hold_key(key) {
            return Ok(None);
        }
        Ok(self.find_seeds(&[key])?[0])
    }

    /// Finds the stored seed of each seed key in `keys`, in input order.
    pub fn find_keys(&self, keys: &[u64]) -> Result<Vec<Option<StoredSeed>>, IndexError> {
        let mut results = vec![None; keys.len()];
        let mut active: Vec<(u64, usize)> = Vec::with_capacity(keys.len());
        for (index, &key) in keys.iter().enumerate() {
            if let Some(&ahead) = keys.get(index + PREFETCH_AHEAD) {
                self.prefetch_key(ahead);
            }
            if self.may_hold_key(key) {
                active.push((key, index));
            }
        }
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
        #[cfg(target_arch = "x86_64")]
        if self.use_popcnt {
            // SAFETY: the CPU feature was checked when the file opened.
            return unsafe { self.find_popcnt(keys) };
        }
        self.find_sorted(keys, |scan| scan.find())
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "popcnt")]
    fn find_popcnt(&self, keys: &[u64]) -> Result<Vec<Option<StoredSeed>>, IndexError> {
        // The visitor inherits POPCNT even though the reader calls it from generic I/O code.
        self.find_sorted(keys, |scan| scan.find())
    }

    fn find_sorted(
        &self,
        keys: &[u64],
        visit: impl Fn(BucketScan<'_>),
    ) -> Result<Vec<Option<StoredSeed>>, IndexError> {
        let split = keys.partition_point(|&key| !self.widths.is_overflow(key));
        let main_keys = &keys[..split];
        let overflow_keys = &keys[split..];
        let mut found = vec![None; keys.len()];
        let mut main: Vec<_> = main_keys.iter().map(|&key| self.bucket(key)).collect();
        main.dedup();
        let mut candidates = Vec::new();
        if self.overflow_sketch.is_some() {
            for (offset, &key) in overflow_keys.iter().enumerate() {
                if let Some(&ahead) = overflow_keys.get(offset + PREFETCH_AHEAD) {
                    self.overflow_filter.prefetch(self.widths.payload(ahead));
                }
                let raw = self.widths.payload(key);
                if self.overflow_filter.may_hold(raw) {
                    candidates.push((split + offset, raw));
                }
            }
        }
        let mut overflow: Vec<_> = candidates
            .iter()
            .map(|&(_, raw)| self.overflow_bucket(raw))
            .collect();
        overflow.dedup();
        let together = !main.is_empty()
            && !overflow.is_empty()
            && self.source.read_cost() == ReadCost::Request;
        if together && let Some(table) = &self.overflow_sketch {
            let mut hints = Vec::with_capacity(main.len() + overflow.len());
            self.collect_bucket_hints(&self.sketch, &self.sections[0], &main, &mut hints);
            self.collect_bucket_hints(table, &self.sections[1], &overflow, &mut hints);
            will_need_ranges(self.source.as_ref(), &mut hints);
        }
        if !main.is_empty() {
            let mut next = 0usize;
            self.main_sketch(&main, !together, |bucket, seeds| {
                visit(BucketScan {
                    file: self,
                    bucket,
                    seeds,
                    next: &mut next,
                    found: &mut found,
                    keys: BucketKeys::Main(main_keys),
                });
                Ok(())
            })?;
        }
        if !overflow.is_empty() {
            let mut next = 0usize;
            self.overflow_sketch(&overflow, !together, |bucket, seeds| {
                visit(BucketScan {
                    file: self,
                    bucket,
                    seeds,
                    next: &mut next,
                    found: &mut found,
                    keys: BucketKeys::Overflow(&candidates),
                });
                Ok(())
            })?;
        }
        Ok(found)
    }

    /// Reads the main sketch buckets `buckets` (ascending and distinct) and calls `visit` for each.
    pub fn read_sketch_buckets(
        &self,
        buckets: &[u32],
        visit: impl FnMut(u32, SketchBucket<'_>) -> Result<(), IndexError>,
    ) -> Result<(), IndexError> {
        self.main_sketch(buckets, true, visit)
    }

    fn main_sketch(
        &self,
        buckets: &[u32],
        hint: bool,
        mut visit: impl FnMut(u32, SketchBucket<'_>) -> Result<(), IndexError>,
    ) -> Result<(), IndexError> {
        let check_bits = self.widths.main - self.bucket_bits;
        let (ranges, slots) = Self::bucket_ranges(&self.sketch, self.sections[0].start, buckets)?;
        self.read_checked_ranges(
            &self.sections[0],
            &self.sketch_pages,
            &ranges,
            Some(BucketView::new(&self.sketch, &slots)),
            "sketch",
            hint,
            |index, bytes| visit(buckets[index], SketchBucket::decode(bytes, check_bits)?),
        )
    }

    /// Reads the overflow sketch buckets `buckets` (ascending and distinct) and calls `visit`.
    pub fn read_overflow_sketches(
        &self,
        buckets: &[u32],
        visit: impl FnMut(u32, SketchBucket<'_>) -> Result<(), IndexError>,
    ) -> Result<(), IndexError> {
        self.overflow_sketch(buckets, true, visit)
    }

    fn overflow_sketch(
        &self,
        buckets: &[u32],
        hint: bool,
        mut visit: impl FnMut(u32, SketchBucket<'_>) -> Result<(), IndexError>,
    ) -> Result<(), IndexError> {
        let Some(table) = &self.overflow_sketch else {
            return if buckets.is_empty() {
                Ok(())
            } else {
                Err(IndexError::Input("no overflow sketch buckets".into()))
            };
        };
        let check_bits = self.widths.overflow - self.overflow_bucket_bits;
        let (ranges, slots) = Self::bucket_ranges(table, self.sections[1].start, buckets)?;
        self.read_checked_ranges(
            &self.sections[1],
            &self.overflow_sketch_pages,
            &ranges,
            Some(BucketView::new(table, &slots)),
            "overflow sketch",
            hint,
            |index, bytes| visit(buckets[index], SketchBucket::decode(bytes, check_bits)?),
        )
    }

    pub(super) fn cache_pages(&mut self, room: u64) {
        let bytes = room.min(64 << 20) as usize;
        self.pages = None;
        let bits = self
            .sketch_pages
            .page_bits
            .max(self.locator_pages.page_bits);
        if bytes >= 16 * ((1 << bits) + 128)
            && self.source.read_cost() == ReadCost::Network
            && !self.source.is_memory_backed()
        {
            self.pages = Some(Arc::new(std::sync::Mutex::new(page_cache(bytes))));
        }
    }

    pub(crate) fn locator_cost(&self) -> ReadCost {
        self.locator_part().map_or(ReadCost::Local, |part| {
            self.source.read_cost_at(part.start, part.end - part.start)
        })
    }

    fn can_warm(&self, index: usize) -> bool {
        let section = &self.sections[index];
        let length = section.end - section.start;
        length > 0
            && self.source.read_cost_at(section.start, length) == ReadCost::Network
            && self.source.size() <= *self.warm_limit.get_or_init(crate::storage::warm_map_cap)
    }

    pub(crate) fn prepare_locators(&self, held: &[(u64, StoredSeed)]) {
        let Some(table) = self.locators.as_ref() else {
            return;
        };
        if !self.can_warm(MAIN_LOCATORS) {
            return;
        }
        let split = held.partition_point(|(_, seed)| !seed.overflow);
        if self.warmed[0].get().is_none() {
            let mut cursor = 0;
            let mut previous = None;
            let mut end = 0;
            let mut covered = 0;
            for (_, seed) in &held[..split] {
                if previous == Some(seed.bucket) {
                    continue;
                }
                previous = Some(seed.bucket);
                let Some(slot) = table.locate_from(seed.bucket as usize, &mut cursor) else {
                    continue;
                };
                // Buckets that straddle pages share their boundary page with the next bucket.
                covered += slot.pages.end.saturating_sub(slot.pages.start.max(end));
                end = end.max(slot.pages.end);
                // Stream whole locator tiers on CephFS only when a batch hits >= 75% of pages.
                if (covered >> self.locator_pages.page_bits).saturating_mul(4)
                    >= (table.page_count() as u64).saturating_mul(3)
                {
                    self.warm_locator(MAIN_LOCATORS);
                    break;
                }
            }
        }
        if split < held.len() && self.warmed[0].get().is_some() {
            self.warm_locator(OVERFLOW_LOCATORS);
        }
    }

    fn warm_locator(&self, index: usize) {
        // Claim the stream before spawning work. Other Rayon workers must never wait on it.
        let tier = index - MAIN_LOCATORS;
        if self.warmed[tier].get().is_some()
            || !self.can_warm(index)
            || self.warmed[tier].set(()).is_err()
        {
            return;
        }
        let (table, check) = if index == MAIN_LOCATORS {
            (&self.locators, &self.locator_pages)
        } else {
            (&self.overflow_locators, &self.overflow_locator_pages)
        };
        let Some(table) = table else { return };
        let section = &self.sections[index];
        let block = STREAM_BYTES as u64;
        let objects = section.start / block..section.end.div_ceil(block);
        let page_bytes = 1usize << check.page_bits;
        objects
            .into_par_iter()
            .for_each_init(Vec::new, |buffer, object| {
                let start = (object * block).max(section.start);
                let end = ((object + 1) * block).min(section.end);
                let first = ((start - section.start) >> check.page_bits) as usize;
                buffer.resize((end - start) as usize, 0);
                if self.source.read_exact_at(start, buffer).is_err() {
                    return;
                }
                // Failed reads and invalid pages stay cold for the normal error path.
                for (offset, bytes) in buffer.chunks(page_bytes).enumerate() {
                    let page = first + offset;
                    if !check.verified.is_verified(page)
                        && self.check_page_crc(check, page, bytes, "locator").is_ok()
                        && table.check_page(page, bytes)
                    {
                        check.verified.mark_verified(page);
                    }
                }
            });
    }

    fn finish_locators(&self, overflow: bool) {
        if self.locators.is_none() || !self.can_warm(MAIN_LOCATORS) {
            return;
        }
        let pages = self.locator_pages.crcs.len() as u64;
        if pages > 0
            && self.locator_calls.fetch_add(1, Ordering::Relaxed) >= 4
            && self.cold_locators.load(Ordering::Relaxed).saturating_mul(4)
                >= pages.saturating_mul(3)
        {
            self.warm_locator(MAIN_LOCATORS);
        }
        if overflow && self.warmed[0].get().is_some() {
            self.warm_locator(OVERFLOW_LOCATORS);
        }
    }

    /// Prefetch both locator tiers before parallel reads start.
    pub fn hint_locator_buckets(&self, main_buckets: &[u32], overflow_buckets: &[u32]) {
        let mut hints = Vec::new();
        for (index, table, check, buckets) in [
            (
                MAIN_LOCATORS,
                &self.locators,
                &self.locator_pages,
                main_buckets,
            ),
            (
                OVERFLOW_LOCATORS,
                &self.overflow_locators,
                &self.overflow_locator_pages,
                overflow_buckets,
            ),
        ] {
            let Some(table) = table else { continue };
            let section = &self.sections[index];
            match self
                .source
                .read_cost_at(section.start, section.end - section.start)
            {
                ReadCost::Request => self.collect_bucket_hints(table, section, buckets, &mut hints),
                ReadCost::Local => self.hint_buckets(table, index, check, buckets),
                ReadCost::Network if self.hint_ahead.is_some() && self.unpaused() => {
                    self.hint_buckets(table, index, check, buckets)
                }
                ReadCost::Network => {}
            }
        }
        if !hints.is_empty() {
            will_need_ranges(self.source.as_ref(), &mut hints);
        }
    }

    fn hint_buckets(
        &self,
        table: &PartTable,
        index: usize,
        check: &VerifiedSection,
        buckets: &[u32],
    ) {
        let section = &self.sections[index];
        let mut cursor = 0;
        let mut previous = None;
        let ranges = buckets.iter().filter_map(move |&bucket| {
            if previous.replace(bucket) == Some(bucket) {
                return None;
            }
            let slot = table.locate_from(bucket as usize, &mut cursor)?;
            let start = section.start + slot.pages.start;
            let end = (section.start + slot.pages.end).min(section.end);
            (start < end).then_some(start..end)
        });
        self.hint_cold(section, check, ranges);
    }

    /// Whether no raise of a stage 3 limit has paused the page caches.
    fn unpaused(&self) -> bool {
        (self.page_pause.as_ref()).is_none_or(|pause| pause.load(Ordering::SeqCst) == 0)
    }

    /// Advises ascending `ranges`, joined across `gap` into pieces of at most 4 MiB.
    fn advise(&self, ranges: impl Iterator<Item = Range<u64>>, gap: u64) {
        crate::storage::hint_joined(ranges, gap, AHEAD_PIECE, |offset, length| {
            let end = offset + length;
            let mut at = offset;
            while at < end {
                let piece = (end - at).min(AHEAD_PIECE);
                self.source.will_need(at, piece);
                at += piece;
            }
        });
    }

    /// The gap that the advice of CLI search on CephFS spans in the section of `check`.
    fn advice_gap(&self, _check: &VerifiedSection) -> u64 {
        ReadCost::Network.join_gap()
    }

    fn hint_cold(
        &self,
        section: &Range<u64>,
        check: &VerifiedSection,
        ranges: impl DoubleEndedIterator<Item = Range<u64>> + Clone,
    ) {
        let pages = ranges.flat_map(|range| {
            let first = (range.start - section.start) >> check.page_bits;
            let last = (range.end - 1 - section.start) >> check.page_bits;
            first..=last
        });
        let mut previous = None;
        let cold_pages = pages.filter_map(move |page| {
            if previous.replace(page) == Some(page) || check.verified.is_verified(page as usize) {
                return None;
            }
            let start = section.start + (page << check.page_bits);
            Some(start..(start + (1 << check.page_bits)).min(section.end))
        });
        let cost = (self.source).read_cost_at(section.start, section.end - section.start);
        if cost == ReadCost::Network {
            self.advise(cold_pages, ReadCost::Network.join_gap());
        } else {
            hint_sorted(self.source.as_ref(), cold_pages);
        }
    }

    fn collect_bucket_hints(
        &self,
        table: &PartTable,
        section: &Range<u64>,
        buckets: &[u32],
        hints: &mut Vec<(u64, u64)>,
    ) {
        for &bucket in buckets {
            let Some(slot) = table.locate(bucket as usize) else {
                continue;
            };
            if !slot.pages.is_empty() {
                let start = section.start + slot.pages.start;
                hints.push((start, (section.start + slot.pages.end).min(section.end)));
            }
        }
    }

    /// Reads the main locator buckets `buckets` (ascending and distinct) and calls `visit`.
    /// Fails when the file has no locator part.
    pub fn read_locator_buckets(
        &self,
        buckets: &[u32],
        visit: impl FnMut(u32, LocatorBucket<'_>) -> Result<(), IndexError>,
    ) -> Result<(), IndexError> {
        self.read_locators(buckets, None, true, visit)
    }

    /// Like `read_locator_buckets`, skipping duplicate per-chunk `will_need_ranges` hints when
    /// the caller already prefetched the batch via `hint_locator_buckets`.
    #[cfg(test)]
    pub(crate) fn read_hinted_locators(
        &self,
        buckets: &[u32],
        visit: impl FnMut(u32, LocatorBucket<'_>) -> Result<(), IndexError>,
    ) -> Result<(), IndexError> {
        self.read_locators(buckets, None, false, visit)
    }

    /// Like `read_locator_buckets`, skipping duplicate per-chunk hints and reading only the
    /// posting blocks that the seeds at `places`, as (bucket, place) ascending by bucket, name.
    pub(crate) fn read_locator_places(
        &self,
        buckets: &[u32],
        places: &[(u32, u32)],
        visit: impl FnMut(u32, LocatorBucket<'_>) -> Result<(), IndexError>,
    ) -> Result<(), IndexError> {
        self.read_locators(buckets, Some(places), false, visit)
    }

    fn read_locators(
        &self,
        buckets: &[u32],
        places: Option<&[(u32, u32)]>,
        hint: bool,
        visit: impl FnMut(u32, LocatorBucket<'_>) -> Result<(), IndexError>,
    ) -> Result<(), IndexError> {
        let table = self.locators.as_ref().ok_or(IndexError::SketchOnly)?;
        let tier = (MAIN_LOCATORS, table, &self.locator_pages, "locator");
        self.read_tier(tier, buckets, places, hint, visit)?;
        if !buckets.is_empty() {
            self.finish_locators(false);
        }
        Ok(())
    }

    /// Reads the locator buckets `buckets` of the tier in section `index` and lends each to
    /// `visit` with the posting table. From remote files the posting blocks that the seeds at
    /// `places`, else all seeds, name come first, in batches, so no seed waits on its own read.
    fn read_tier(
        &self,
        (index, table, check, what): (usize, &PartTable, &VerifiedSection, &str),
        buckets: &[u32],
        places: Option<&[(u32, u32)]>,
        hint: bool,
        mut visit: impl FnMut(u32, LocatorBucket<'_>) -> Result<(), IndexError>,
    ) -> Result<(), IndexError> {
        let section = &self.sections[index];
        let (ranges, slots) = Self::bucket_ranges(table, section.start, buckets)?;
        #[cfg(test)]
        self.locator_bucket_reads
            .fetch_add(buckets.len() as u64, Ordering::Relaxed);
        let view = Some(BucketView::new(table, &slots));
        if let Some(pinned) = self.pinned_postings.get() {
            let postings = PinnedPostings {
                blocks: &self.posting_blocks,
                decoded: pinned,
            };
            let source = Some(&postings as &dyn PostingSource);
            return self.read_checked_ranges(
                section,
                check,
                &ranges,
                view,
                what,
                hint,
                |at, bytes| {
                    LocatorBucket::lend_with(bytes, source, |bucket| visit(buckets[at], bucket))
                },
            );
        }
        let postings = &self.sections[POSTINGS];
        let posting_len = postings.end - postings.start;
        let cost = self.source.read_cost_at(postings.start, posting_len);
        let cache = self.postings();
        let batch_postings = self.posting_blocks.len() > 0
            && (cost != ReadCost::Local
                || self
                    .source
                    .prefers_batched_reads(postings.start, posting_len));
        if !batch_postings {
            let postings = FilePostings {
                file: self,
                cache,
                held: Vec::new(),
                last: Mutex::new(None),
            };
            let source = self.posting_source(&postings);
            return self.read_checked_ranges(
                section,
                check,
                &ranges,
                view,
                what,
                hint,
                |at, bytes| {
                    LocatorBucket::lend_with(bytes, source, |bucket| visit(buckets[at], bucket))
                },
            );
        }
        // Decode each bucket once: unwrap any zstd frame and scan only the Named header so
        // inner packed streams are never inflated or varint-indexed twice.
        let (blocks, mut ids) = (&self.posting_blocks, Vec::new());
        let mut copies: Vec<(usize, PreparedBucket, Vec<usize>)> = Vec::new();
        self.read_checked_ranges(section, check, &ranges, view, what, hint, |at, bytes| {
            ids.clear();
            let prepared = LocatorBucket::prepare_named(bytes, places, buckets[at], &mut ids)?;
            let mut named: Vec<usize> = ids.iter().filter_map(|&id| blocks.block_of(id)).collect();
            named.sort_unstable();
            named.dedup();
            if copies.is_empty() && ids.is_empty() {
                return visit(buckets[at], prepared.decode_with(None)?);
            }
            copies.push((at, prepared, named));
            Ok(())
        })?;
        // Runs of buckets whose blocks that no read keeps fit one window are read together; a
        // single bucket past the window fetches up to the cap and demand-reads any remainder.
        let (mut window, mut first, mut pending) = (crate::FastSet::default(), 0, 0);
        for next in 0..=copies.len() {
            let need_flush = match copies.get(next) {
                None => true,
                Some(copy) if next > first => {
                    let fresh: u64 = copy
                        .2
                        .iter()
                        .filter(|&&block| !window.contains(&block) && !cache.contains(block))
                        .map(|&block| blocks.logical(block))
                        .sum();
                    pending + fresh > POSTING_WINDOW
                }
                Some(_) => false,
            };
            if need_flush {
                let mut wanted: Vec<usize> = window.drain().collect();
                wanted.sort_unstable();
                let postings = FilePostings {
                    file: self,
                    held: self.fetch_postings(&cache, &wanted)?,
                    cache: Arc::clone(&cache),
                    last: Mutex::new(None),
                };
                for (at, prepared, _) in &mut copies[first..next] {
                    let source = Some(&postings as &dyn PostingSource);
                    visit(buckets[*at], prepared.decode_with(source)?)?;
                    prepared.release();
                }
                (first, pending) = (next, 0);
            }
            if let Some((_, _, named)) = copies.get(next) {
                for &block in named {
                    if window.contains(&block) || cache.contains(block) {
                        continue;
                    }
                    let size = blocks.logical(block);
                    if pending + size <= POSTING_WINDOW || window.is_empty() {
                        pending += size;
                        window.insert(block);
                    }
                }
            }
        }
        Ok(())
    }

    /// Reads the overflow locator buckets `buckets` (ascending and distinct) and calls `visit`.
    /// Fails when the file has no locator part.
    pub fn load_overflow_locators(
        &self,
        buckets: &[u32],
        visit: impl FnMut(u32, LocatorBucket<'_>) -> Result<(), IndexError>,
    ) -> Result<(), IndexError> {
        self.read_overflow_locators(buckets, None, true, visit)
    }

    /// `read_locator_places` of the overflow tier.
    pub(crate) fn read_overflow_places(
        &self,
        buckets: &[u32],
        places: &[(u32, u32)],
        visit: impl FnMut(u32, LocatorBucket<'_>) -> Result<(), IndexError>,
    ) -> Result<(), IndexError> {
        self.read_overflow_locators(buckets, Some(places), false, visit)
    }

    fn read_overflow_locators(
        &self,
        buckets: &[u32],
        places: Option<&[(u32, u32)]>,
        hint: bool,
        visit: impl FnMut(u32, LocatorBucket<'_>) -> Result<(), IndexError>,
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
        let check = &self.overflow_locator_pages;
        self.read_tier(
            (OVERFLOW_LOCATORS, table, check, "overflow locator"),
            buckets,
            places,
            hint,
            visit,
        )?;
        if !buckets.is_empty() {
            self.finish_locators(true);
        }
        Ok(())
    }

    /// The posting table of this file for the locator buckets that name postings, when it has
    /// one.
    fn posting_source<'a>(&self, postings: &'a FilePostings<'_>) -> Option<&'a dyn PostingSource> {
        (self.posting_blocks.len() > 0).then_some(postings as &dyn PostingSource)
    }

    /// Reads the posting blocks `wanted` (ascending) that `cache` lacks, in one batch, and
    /// retains them in `held` for the active window so concurrent evictions never re-read them.
    fn fetch_postings(
        &self,
        cache: &PostingCache,
        wanted: &[usize],
    ) -> Result<Vec<(usize, Arc<SetBlock>)>, IndexError> {
        let blocks = &self.posting_blocks;
        let wanted: Vec<usize> = (wanted.iter().copied())
            .filter(|&block| !cache.contains(block))
            .collect();
        if wanted.is_empty() {
            return Ok(Vec::new());
        }
        let section = &self.sections[POSTINGS];
        let ranges: Vec<Range<u64>> = (wanted.iter())
            .map(|&block| {
                let stored = blocks.stored(block);
                section.start + stored.start..section.start + stored.end
            })
            .collect();
        #[cfg(test)]
        self.posting_reads
            .fetch_add(wanted.len() as u64, Ordering::Relaxed);
        let mut held = Vec::with_capacity(wanted.len());
        let what = "locator posting";
        let check = &self.posting_pages;
        self.read_checked_ranges(section, check, &ranges, None, what, true, |at, bytes| {
            let block = wanted[at];
            let decoded = Arc::new(blocks.decode(block, bytes)?);
            cache.keep(block, Arc::clone(&decoded));
            held.push((block, decoded));
            Ok(())
        })?;
        Ok(held)
    }

    /// Reads and decodes the posting block `block` through the page checks of its section.
    fn read_postings(&self, block: usize) -> Result<SetBlock, IndexError> {
        #[cfg(test)]
        self.posting_reads.fetch_add(1, Ordering::Relaxed);
        let section = &self.sections[POSTINGS];
        let stored = self.posting_blocks.stored(block);
        let range = section.start + stored.start..section.start + stored.end;
        let mut decoded = None;
        self.read_checked_ranges(
            section,
            &self.posting_pages,
            &[range],
            None,
            "locator posting",
            true,
            |_, bytes| {
                decoded = Some(self.posting_blocks.decode(block, bytes)?);
                Ok(())
            },
        )?;
        decoded.ok_or_else(|| IndexError::format("seeds locator posting block"))
    }

    /// The kept posting blocks of this file, which a read lends from until it ends.
    fn postings(&self) -> Arc<PostingCache> {
        let cache = self.posting_cache.read();
        Arc::clone(&cache.unwrap_or_else(PoisonError::into_inner))
    }

    /// Lets the posting blocks of this file share `room` and stop admitting while `pause` is
    /// nonzero, returning a weak handle so its tables can drop cached postings on retry.
    pub(super) fn use_posting_room(
        &mut self,
        room: Arc<PostingRoom>,
        pause: Arc<AtomicUsize>,
    ) -> WeakPostingSlot {
        let blocks = self.posting_blocks.len();
        let fresh = Arc::new(PostingCache::new(room, Some(pause)));
        let mut slot = self
            .posting_cache
            .write()
            .unwrap_or_else(PoisonError::into_inner);
        let old = std::mem::replace(&mut *slot, fresh);
        drop(slot);
        drop(old);
        (Arc::downgrade(&self.posting_cache), blocks)
    }

    /// Switches this seeds file to a dedicated [`PostingRoom`] (used by reshard to cap inputs).
    pub(crate) fn set_posting_room(&mut self, room: Arc<PostingRoom>) {
        let fresh = Arc::new(PostingCache::new(room, None));
        let mut slot = self
            .posting_cache
            .write()
            .unwrap_or_else(PoisonError::into_inner);
        let old = std::mem::replace(&mut *slot, fresh);
        drop(slot);
        drop(old);
    }

    /// Drops the kept posting blocks in `slot`, clearing its shared room while preserving pause.
    pub(super) fn clear_posting_slot(slot: &RwLock<Arc<PostingCache>>, _blocks: usize) {
        let current = Arc::clone(&slot.read().unwrap_or_else(PoisonError::into_inner));
        current.room.clear();
        let fresh = Arc::new(PostingCache::new(
            Arc::clone(&current.room),
            current.pause.clone(),
        ));
        let mut guard = slot.write().unwrap_or_else(PoisonError::into_inner);
        let old = std::mem::replace(&mut *guard, fresh);
        drop(guard);
        drop(old);
    }

    /// Bytes on disk of the shared posting table (section 9), a part of the locator part.
    pub(crate) fn posting_section_bytes(&self) -> u64 {
        self.sections[POSTINGS].end - self.sections[POSTINGS].start
    }

    /// Estimated heap bytes needed to keep all decoded Section 9 posting blocks pinned in RAM.
    pub(crate) fn posting_decoded_bytes(&self) -> u64 {
        (0..self.posting_blocks.len())
            .map(|b| {
                self.posting_blocks.logical(b)
                    + 4 * (self.posting_blocks.ids(b).len() as u64 + 1)
                    + 64
            })
            .sum()
    }

    /// Reads, verifies, and decodes all Section 9 posting blocks once into a lock-free pinned
    /// slice so bulk reshard passes avoid per-bucket batching and cache lock contention.
    pub(crate) fn pin_postings(&self) -> Result<(), IndexError> {
        let count = self.posting_blocks.len();
        if count == 0 || self.pinned_postings.get().is_some() {
            return Ok(());
        }
        let section = &self.sections[POSTINGS];
        let len = usize::try_from(section.end - section.start)
            .map_err(|_| IndexError::format("seeds locator posting section"))?;
        let mut stored = vec![0u8; len];
        let mut ranges: Vec<(u64, &mut [u8])> = stored
            .chunks_mut(STREAM_BYTES)
            .enumerate()
            .map(|(i, chunk)| (section.start + (i * STREAM_BYTES) as u64, chunk))
            .collect();
        for batch in ranges.chunks_mut(IO_BATCH_GROUPS) {
            self.source.read_ranges_at(batch)?;
        }
        let page_bytes = 1usize << self.posting_pages.page_bits;
        stored
            .par_chunks(page_bytes)
            .enumerate()
            .try_for_each(|(page, bytes)| {
                self.check_page_crc(&self.posting_pages, page, bytes, "locator posting")
            })?;
        let blocks: Vec<SetBlock> = (0..count)
            .into_par_iter()
            .map(|block| {
                let r = self.posting_blocks.stored(block);
                self.posting_blocks
                    .decode(block, &stored[r.start as usize..r.end as usize])
            })
            .collect::<Result<_, _>>()?;
        let _ = self.pinned_postings.set(Arc::from(blocks));
        Ok(())
    }

    /// Lets the posting blocks that this file keeps take `bytes` of their own, apart from the
    /// room that files share by default, and drops those kept so far.
    #[cfg(test)]
    pub(crate) fn set_posting_limit(&mut self, bytes: u64) {
        let room = Arc::new(PostingRoom::new(bytes));
        let cache = PostingCache::new(room, None);
        let mut slot = self
            .posting_cache
            .write()
            .unwrap_or_else(PoisonError::into_inner);
        let old = std::mem::replace(&mut *slot, Arc::new(cache));
        drop(slot);
        drop(old);
    }

    /// Drops the kept posting blocks for this file without disturbing other files sharing a room.
    #[cfg(test)]
    pub(crate) fn clear_postings(&self) {
        let current = Arc::clone(
            &self
                .posting_cache
                .read()
                .unwrap_or_else(PoisonError::into_inner),
        );
        if Arc::strong_count(&current.room) == 1 {
            current.room.clear();
        }
        let fresh = Arc::new(PostingCache::new(
            Arc::clone(&current.room),
            current.pause.clone(),
        ));
        let mut guard = self
            .posting_cache
            .write()
            .unwrap_or_else(PoisonError::into_inner);
        let old = std::mem::replace(&mut *guard, fresh);
        drop(guard);
        drop(old);
    }

    /// Bytes of the posting blocks that this file keeps now.
    #[cfg(test)]
    pub(crate) fn posting_bytes(&self) -> u64 {
        self.postings().held.load(Ordering::Relaxed)
    }

    /// The bytes of the multi-entry color sets and their offsets (sections 3 and 4), or `None`
    /// when both are empty.
    #[cfg(test)]
    pub(crate) fn color_set_bytes(&self) -> Option<Range<u64>> {
        let parts = [&self.sections[3], &self.sections[4]];
        let present = || parts.into_iter().filter(|part| !part.is_empty());
        Some(present().map(|p| p.start).min()?..present().map(|p| p.end).max()?)
    }

    /// Reads and page-CRC-verifies the multi-entry color sets (sections 3 and 4) once, decodes all
    /// Elias-Fano offsets into a compact flat array, and drops section 3 so resharding decodes
    /// every color set in O(1) without per-slice sorting, EF decoding, or repeat CRC checks.
    pub(crate) fn extract_pinned_colors(&self) -> Result<PinnedColors, IndexError> {
        if self.multi_color_sets == 0 {
            return Ok(PinnedColors {
                entries: self.entries,
                offsets: ColorOffsetTable::U32(Vec::new()),
                data: Vec::new(),
            });
        }
        let sec3 = &self.sections[3];
        let sec4 = &self.sections[4];
        let sec3_len = (sec3.end - sec3.start) as usize;
        let sec4_len = (sec4.end - sec4.start) as usize;
        let page_bytes = 1usize << self.color_sets_pages.page_bits;
        let mut sec3_bytes = vec![0; sec3_len];
        let mut stored = vec![0; sec4_len];
        let mut ranges = Vec::new();
        for (section, bytes) in [(sec3, &mut sec3_bytes), (sec4, &mut stored)] {
            for (index, chunk) in bytes.chunks_mut(STREAM_BYTES).enumerate() {
                ranges.push((section.start + (index * STREAM_BYTES) as u64, chunk));
            }
        }
        if self.color_cost() == ReadCost::Request {
            // Direct S3 sources read a range list serially. Keep the workers outside Rayon
            // because its other threads may already be waiting for this pin.
            std::thread::scope(|scope| {
                let mut readers = Vec::new();
                let batch_size = ranges.len().div_ceil(8).max(1);
                for batch in ranges.chunks_mut(batch_size) {
                    readers.push(
                        std::thread::Builder::new()
                            .spawn_scoped(scope, || self.source.read_ranges_at(batch))?,
                    );
                }
                for reader in readers {
                    reader
                        .join()
                        .unwrap_or_else(|panic| std::panic::resume_unwind(panic))?;
                }
                Ok::<_, std::io::Error>(())
            })?;
        } else if self.color_cost() == ReadCost::Network {
            drop(ranges);
            read_exact_ahead(self.source.as_ref(), sec3.start, &mut sec3_bytes)?;
            read_exact_ahead(self.source.as_ref(), sec4.start, &mut stored)?;
        } else {
            for batch in ranges.chunks_mut(IO_BATCH_GROUPS) {
                self.source.read_ranges_at(batch)?;
            }
        }
        let blocks = &self.color_blocks;
        let offsets = self.decode_offsets(&sec3_bytes, blocks.bytes() as usize)?;
        for (page, chunk) in stored.chunks(page_bytes).enumerate() {
            self.check_page_crc(&self.color_sets_pages, page, chunk, "color set")?;
            self.color_sets_pages.verified.mark_verified(page);
        }
        let mut data = Vec::with_capacity(blocks.bytes() as usize);
        let mut block = Vec::new();
        for index in 0..blocks.bytes().div_ceil(COLOR_BLOCK) as usize {
            let range = blocks.stored(index);
            blocks.decode(
                index,
                &stored[range.start as usize..range.end as usize],
                &mut block,
            )?;
            data.extend_from_slice(&block);
        }
        Ok(PinnedColors {
            entries: self.entries,
            offsets,
            data,
        })
    }

    /// Keep only the flat offsets. The mapped sets retain their usual per-page CRC checks.
    pub(super) fn index_colors(&mut self, room: u64) {
        let (offsets, data) = (&self.sections[3], &self.sections[4]);
        let length = self.color_blocks.bytes();
        if self.multi_color_sets == 0
            || length > u64::from(u32::MAX)
            || self.multi_color_sets.saturating_add(1).saturating_mul(4) > room
            || !self
                .source
                .memory_backed_at(offsets.start, data.end - offsets.start)
        {
            return;
        }
        let mut table = None;
        self.source
            .with_mapped(offsets.start, data.end - offsets.start, &mut |bytes| {
                // A damaged unrequested block must not fail the whole shard at open.
                let raw = &bytes[..(offsets.end - offsets.start) as usize];
                table = self.decode_offsets(raw, length as usize).ok();
            });
        self.mapped_offsets = table;
    }

    fn decode_offsets(
        &self,
        sec3_bytes: &[u8],
        sec4_len: usize,
    ) -> Result<ColorOffsetTable, IndexError> {
        for (page, chunk) in sec3_bytes
            .chunks(1 << self.offsets_pages.page_bits)
            .enumerate()
        {
            self.check_page_crc(&self.offsets_pages, page, chunk, "color set offsets")?;
            self.offsets_pages.verified.mark_verified(page);
        }
        let sec3_len = sec3_bytes.len();
        let multi = self.multi_color_sets as usize;
        let dir_bytes = directory_bytes(self.multi_color_sets);
        let blocks = multi.div_ceil(EF_BLOCK);
        let use_u32 = sec4_len <= u32::MAX as usize;
        let mut off32 = if use_u32 {
            let mut v = Vec::with_capacity(multi + 1);
            v.push(0u32);
            v
        } else {
            Vec::new()
        };
        let mut off64 = if !use_u32 {
            let mut v = Vec::with_capacity(multi + 1);
            v.push(0u64);
            v
        } else {
            Vec::new()
        };
        let mut decoded_block = Vec::with_capacity(EF_BLOCK + 1);
        // Each block starts where the one before ends, so dropping its base loses nothing.
        for block in 0..blocks {
            let dir_at = block * EF_ENTRY_BYTES as usize;
            let entry = decode_dir_pair(
                sec3_bytes
                    .get(dir_at..dir_at + 2 * EF_ENTRY_BYTES as usize)
                    .ok_or_else(|| IndexError::format("color set offsets"))?,
                (block, blocks),
                sec3_len as u64,
                sec4_len as u64,
                dir_bytes,
            )?;
            let count = (multi - block * EF_BLOCK).min(EF_BLOCK);
            let stored = entry.stored.start as usize..entry.stored.end as usize;
            decode_ef_block(&sec3_bytes[stored], &entry, count, &mut decoded_block)?;
            if use_u32 {
                off32.extend(decoded_block[1..].iter().map(|&v| v as u32));
            } else {
                off64.extend_from_slice(&decoded_block[1..]);
            }
        }
        Ok(if use_u32 {
            ColorOffsetTable::U32(off32)
        } else {
            ColorOffsetTable::U64(off64)
        })
    }

    /// The byte range of one section (`0..10`) in the seeds file.
    pub(crate) fn section_range(&self, index: usize) -> Range<u64> {
        self.sections[index].clone()
    }

    fn color_cost(&self) -> ReadCost {
        let start = self.sections[3].start;
        self.source
            .read_cost_at(start, self.sections[4].end - start)
    }

    fn hot_colors(&self, count: usize) -> Option<&PinnedColors> {
        if let Some(colors) = self.pinned_colors.get() {
            return colors.as_ref();
        }
        if self.color_cost() != ReadCost::Network {
            return None;
        }
        let count = count as u64;
        let blocks = self.color_blocks.bytes().div_ceil(COLOR_BLOCK);
        // Require >= 25% of Section 4 color blocks (min 64) so sparse CephFS queries stay lazy.
        let threshold = (blocks / 4).max(64);
        let seen = self
            .color_reads
            .fetch_add(count, Ordering::Relaxed)
            .saturating_add(count);
        if seen < threshold {
            return None;
        }
        self.pinned_colors
            .get_or_init(|| {
                let room = crate::cli::memory::free_room()? / 16;
                // Pinning holds the stored and the decoded sets at once; cap CLI search at 16 MiB.
                let cap = if self.hint_ahead.is_some() {
                    16 << 20
                } else {
                    128 << 20
                };
                let stored = self.sections[3..5]
                    .iter()
                    .map(|s| s.end - s.start)
                    .sum::<u64>();
                let bytes = stored + self.color_blocks.bytes();
                let offsets = self.multi_color_sets.saturating_add(1).saturating_mul(4);
                if bytes > cap || bytes.saturating_add(offsets) > room {
                    return None;
                }
                // An optional whole-section read can fail outside the requested sets.
                self.extract_pinned_colors().ok()
            })
            .as_ref()
    }

    /// Copy the requested colors into the query so retaining its hits cannot pin a batch.
    pub(crate) fn read_shared_colors<'a>(
        &self,
        ids: &[ColorSetId],
        cached: impl Fn(ColorSetId) -> Option<&'a [u32]>,
    ) -> Result<ColorSets, IndexError> {
        let missing: Vec<_> = ids
            .iter()
            .copied()
            .filter(|&id| cached(id).is_none())
            .collect();
        if missing.len() == ids.len() {
            return self.read_color_sets(missing);
        }
        self.source.version()?;
        let fresh = self.read_color_sets(missing)?;
        let mut sets = ColorSets {
            ids: ids.to_vec(),
            starts: Vec::with_capacity(ids.len() + 1),
            entries: Vec::with_capacity(ids.len()),
        };
        sets.starts.push(0);
        for &id in ids {
            let entries = cached(id)
                .or_else(|| fresh.entries(id))
                .ok_or_else(|| IndexError::format("missing color set"))?;
            sets.entries.extend_from_slice(entries);
            sets.starts.push(sets.entries.len());
        }
        Ok(sets)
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
        if let Some(pinned) = self.hot_colors(multis.len()) {
            self.source.version()?;
            for &id in multis {
                pinned.decode_into(id, &mut read.entries)?;
                read.ids.push(id);
                read.starts.push(read.entries.len());
            }
            return Ok(read);
        }
        let set_ranges = self.color_ranges(multis)?;
        if set_ranges.windows(2).any(|w| w[0].end > w[1].start) {
            return Err(IndexError::format("color set ranges out of order"));
        }
        read.ids.extend_from_slice(multis);
        self.read_logical(&set_ranges, |bytes| {
            decode_color_set(bytes, self.entries, &mut read.entries)
                .ok_or_else(|| IndexError::format("color set"))?;
            read.starts.push(read.entries.len());
            Ok(())
        })?;
        Ok(read)
    }

    /// Visits the color sets at ascending, disjoint `ranges` of the logical color set stream.
    /// Reads each stored block they touch once, except zstd blocks this thread kept decoded.
    fn read_logical(
        &self,
        ranges: &[Range<u64>],
        visit: impl FnMut(&[u8]) -> Result<(), IndexError>,
    ) -> Result<(), IndexError> {
        let blocks = &self.color_blocks;
        let mut needed: Vec<usize> = Vec::new();
        for range in ranges.iter().filter(|range| !range.is_empty()) {
            let first = (range.start / COLOR_BLOCK) as usize;
            let last = ((range.end - 1) / COLOR_BLOCK) as usize;
            let from = needed.last().map_or(first, |&before| first.max(before + 1));
            needed.extend(from..=last);
        }
        let file = self.color_file;
        let (mark, cached) = COLOR_CACHE.with_borrow_mut(|cache| {
            let mark = cache.begin();
            let held = needed.iter().map(|&block| cache.hold(file, block, mark));
            (mark, held.collect::<Vec<bool>>())
        });
        let mut places = Vec::new();
        let mut stored = Vec::new();
        for (place, &block) in needed
            .iter()
            .enumerate()
            .filter(|&(place, _)| !cached[place])
        {
            let range = blocks.stored(block);
            let start = self.sections[4].start;
            stored.push(start + range.start..start + range.end);
            places.push(place);
        }
        let mut walk = SetWalk {
            ranges,
            next: 0,
            window: Vec::new(),
            visit,
        };
        // Hands the cached blocks from `next` to `until` to the walk, in order.
        let take_cached = |walk: &mut SetWalk<'_, _>, next: &mut usize, until: usize| {
            while *next < until {
                let block = needed[*next];
                COLOR_CACHE.with_borrow(|cache| {
                    let bytes = (cache.get(file, block))
                        .ok_or_else(|| IndexError::format("color set block cache"))?;
                    walk.block(blocks.logical(block).start, bytes)
                })?;
                *next += 1;
            }
            Ok::<_, IndexError>(())
        };
        let mut next = 0usize;
        let mut decoded = Vec::new();
        self.read_checked_ranges(
            &self.sections[4],
            &self.color_sets_pages,
            &stored,
            None,
            "color set",
            true,
            |index, bytes| {
                let place = places[index];
                take_cached(&mut walk, &mut next, place)?;
                let block = needed[place];
                let start = blocks.logical(block).start;
                if blocks.is_raw(block) {
                    walk.block(start, bytes)?;
                } else {
                    blocks.decode(block, bytes, &mut decoded)?;
                    walk.block(start, &decoded)?;
                    COLOR_CACHE
                        .with_borrow_mut(|cache| cache.keep(file, block, mark, &mut decoded));
                }
                next = place + 1;
                Ok(())
            },
        )?;
        take_cached(&mut walk, &mut next, needed.len())?;
        walk.finish()
    }

    /// The ranges of the multi-entry color sets `multis` (ascending) in the logical stream.
    fn color_ranges(&self, multis: &[ColorSetId]) -> Result<Vec<Range<u64>>, IndexError> {
        if let Some(offsets) = &self.mapped_offsets {
            self.source.version()?;
            return multis
                .iter()
                .map(|id| {
                    let rank = (u64::from(id.0) - self.entries) as usize;
                    let range = offsets
                        .range(rank)
                        .ok_or_else(|| IndexError::format("color set offsets"))?;
                    Ok(range.start as u64..range.end as u64)
                })
                .collect();
        }
        let mut blocks: Vec<u64> = multis
            .iter()
            .map(|id| (u64::from(id.0) - self.entries) / EF_BLOCK as u64)
            .collect();
        blocks.dedup();
        let sec3 = &self.sections[3];
        let sec3_len = sec3.end - sec3.start;
        let sec4_len = self.color_blocks.bytes();
        let dir_bytes = directory_bytes(self.multi_color_sets);
        let all_blocks = (self.multi_color_sets as usize).div_ceil(EF_BLOCK);
        let dir_ranges: Vec<Range<u64>> = blocks
            .iter()
            .map(|&block| {
                let start = sec3.start + block * EF_ENTRY_BYTES;
                start..start + 2 * EF_ENTRY_BYTES
            })
            .collect();
        let mut dir_entries = Vec::with_capacity(blocks.len());
        self.read_checked_ranges(
            sec3,
            &self.offsets_pages,
            &dir_ranges,
            None,
            "color set offsets",
            true,
            |index, bytes| {
                let block = (blocks[index] as usize, all_blocks);
                dir_entries.push(decode_dir_pair(
                    bytes, block, sec3_len, sec4_len, dir_bytes,
                )?);
                Ok(())
            },
        )?;
        let block_ranges: Vec<Range<u64>> = dir_entries
            .iter()
            .map(|entry| sec3.start + entry.stored.start..sec3.start + entry.stored.end)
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
            None,
            "color set offsets",
            true,
            |block_idx, bytes| {
                let block = blocks[block_idx];
                let count =
                    (self.multi_color_sets - block * EF_BLOCK as u64).min(EF_BLOCK as u64) as usize;
                decode_ef_block(bytes, &dir_entries[block_idx], count, &mut decoded_block)?;
                while let Some(&id) = multis.get(cursor) {
                    let multi_idx = u64::from(id.0) - self.entries;
                    if multi_idx / EF_BLOCK as u64 != block {
                        break;
                    }
                    let slot = (multi_idx % EF_BLOCK as u64) as usize;
                    set_ranges.push(decoded_block[slot]..decoded_block[slot + 1]);
                    cursor += 1;
                }
                Ok(())
            },
        )?;
        Ok(set_ranges)
    }

    /// The bytes of the manifest in the file.
    pub fn manifest_range(&self) -> Range<u64> {
        self.manifest.0.clone()
    }

    /// The file ranges of the whole pages of `buckets` in a part that starts at `start`, and
    /// where each bucket lies within its pages.
    fn bucket_ranges(
        table: &PartTable,
        start: u64,
        buckets: &[u32],
    ) -> Result<(Vec<Range<u64>>, Vec<BucketSlot>), IndexError> {
        if !buckets.is_sorted_by(|a, b| a < b) {
            return Err(IndexError::Input("buckets to read must ascend".into()));
        }
        let mut ranges = Vec::with_capacity(buckets.len());
        let mut slots = Vec::with_capacity(buckets.len());
        let mut cursor = 0;
        for &bucket in buckets {
            let slot = table
                .locate_from(bucket as usize, &mut cursor)
                .ok_or_else(|| IndexError::Input(format!("bucket {bucket} is not in this file")))?;
            ranges.push(start + slot.pages.start..start + slot.pages.end);
            slots.push(slot);
        }
        Ok((ranges, slots))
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
    /// CRC-32, and calls `visit(index, bytes)` in input order.
    /// Local and network files remember verified pages. Request-backed reads recheck each copy.
    #[allow(clippy::too_many_arguments)]
    fn read_checked_ranges(
        &self,
        section: &Range<u64>,
        check: &VerifiedSection,
        ranges: &[Range<u64>],
        buckets: Option<BucketView<'_>>,
        what: &str,
        hint: bool,
        mut visit_bytes: impl FnMut(usize, &[u8]) -> Result<(), IndexError>,
    ) -> Result<(), IndexError> {
        if ranges.is_empty() {
            return Ok(());
        }
        let slots = buckets.map_or(&[][..], |view| view.slots);
        // Bucket ranges cover whole pages; each bucket is sliced by the start table of its page.
        let mut visit = |index: usize, bytes: &[u8]| match slots.get(index) {
            Some(slot) if !bytes.is_empty() => {
                let bucket = (slot.slice(bytes))
                    .ok_or_else(|| IndexError::format("seeds bucket start table"))?;
                visit_bytes(index, bucket)
            }
            _ => visit_bytes(index, bytes),
        };
        struct CheckedSpan {
            range: Range<u64>,
            members: Range<usize>,
            has_unverified: bool,
        }
        let page_bits = check.page_bits;
        let page_bytes = 1u64 << page_bits;
        let cost = self
            .source
            .read_cost_at(section.start, section.end - section.start);
        // Buckets that straddle pages chain their ranges. A chain splits at the join limit, and
        // the next span reads the shared boundary page again.
        let span_limit = cost.join_limit();
        let mut spans: Vec<CheckedSpan> = Vec::with_capacity(ranges.len());
        let mut non_empty: Vec<usize> = Vec::with_capacity(ranges.len());
        for (index, range) in ranges.iter().enumerate() {
            if range.is_empty() {
                continue;
            }
            let rel_start = range.start - section.start;
            let rel_end = range.end - section.start;
            let first_page = (rel_start >> page_bits) as usize;
            let last_page = ((rel_end - 1) >> page_bits) as usize;
            let first_verified = check.verified.is_verified(first_page);
            let last_verified = if last_page == first_page {
                first_verified
            } else {
                check.verified.is_verified(last_page)
            };
            let mut has_unverified = !first_verified || !last_verified;
            if !has_unverified && last_page > first_page + 1 {
                has_unverified =
                    (first_page + 1..last_page).any(|p| !check.verified.is_verified(p));
            }
            let span_start = if first_verified {
                range.start
            } else {
                section.start + ((first_page as u64) << page_bits)
            };
            let span_end = if last_verified {
                range.end
            } else {
                (section.start + (((last_page as u64) + 1) << page_bits)).min(section.end)
            };
            let item = non_empty.len();
            non_empty.push(index);
            match spans.last_mut() {
                Some(prev)
                    if span_start < prev.range.end
                        && span_end.max(prev.range.end) - prev.range.start <= span_limit =>
                {
                    prev.range.end = prev.range.end.max(span_end);
                    prev.members.end = item + 1;
                    prev.has_unverified |= has_unverified;
                }
                _ => spans.push(CheckedSpan {
                    range: span_start..span_end,
                    members: item..item + 1,
                    has_unverified,
                }),
            }
        }
        if non_empty.is_empty() {
            for index in 0..ranges.len() {
                visit(index, &[])?;
            }
            return Ok(());
        }

        let section_len = section.end - section.start;
        let memory_backed = self.source.memory_backed_at(section.start, section_len);
        let prefers_batched = self
            .source
            .prefers_batched_reads(section.start, section_len);
        let advised = self.hint_ahead.filter(|_| cost == ReadCost::Network);
        let join_gap = cost.join_gap();
        let running =
            || (self.page_pause.as_ref()).is_none_or(|pause| pause.load(Ordering::SeqCst) == 0);
        let mut scratch = ReadScratch(READ_BUFFER.take());
        let buffer = &mut scratch.0;
        let cold_spans = spans.iter().filter(|span| span.has_unverified).count();
        let min_cold = if cost == ReadCost::Network || prefers_batched {
            1
        } else {
            2
        };
        let use_batched_cold =
            cost != ReadCost::Request && cold_spans >= min_cold && prefers_batched;

        let pages = self
            .pages
            .as_ref()
            .filter(|_| {
                cost != ReadCost::Request
                    && !std::ptr::eq(check, &self.sketch_pages)
                    && !std::ptr::eq(check, &self.overflow_sketch_pages)
            })
            .map(|pages| crate::storage::lock(pages).clone());
        let store = |page: usize, data: &[u8]| {
            if let Some(cache) = &pages
                && self
                    .page_pause
                    .as_ref()
                    .is_none_or(|pause| pause.load(Ordering::SeqCst) == 0)
            {
                let at = section.start + ((page as u64) << page_bits);
                cache.insert(at, Arc::from(data));
            }
        };
        let read_batch = |ranges: &mut [(u64, &mut [u8])]| {
            let Some(cache) = &pages else {
                return self.source.read_ranges_at(ranges);
            };
            let mut missing = Vec::new();
            for (start, bytes) in ranges {
                let mut tail = &mut bytes[..];
                let mut from = *start;
                let end = from + tail.len() as u64;
                let mut at = from;
                while at < end {
                    let page = (at - section.start) >> page_bits;
                    let base = section.start + (page << page_bits);
                    let stop = (base + page_bytes).min(end);
                    if let Some(hit) = cache.get(&base) {
                        let (before, rest) = tail.split_at_mut((at - from) as usize);
                        if !before.is_empty() {
                            missing.push((from, before));
                        }
                        let (target, rest) = rest.split_at_mut((stop - at) as usize);
                        target.copy_from_slice(
                            &hit.value()[(at - base) as usize..(stop - base) as usize],
                        );
                        tail = rest;
                        from = stop;
                    }
                    at = stop;
                }
                if !tail.is_empty() {
                    missing.push((from, tail));
                }
            }
            if !missing.is_empty() {
                self.source.read_ranges_at(&mut missing)?;
                // Refill evicted pages from the immutable file. Cold pages enter after CRC.
                for (at, data) in missing {
                    if !(at - section.start).is_multiple_of(page_bytes) {
                        continue;
                    }
                    let first = ((at - section.start) >> page_bits) as usize;
                    for (i, part) in data.chunks(page_bytes as usize).enumerate() {
                        let start = at + i as u64 * page_bytes;
                        if check.verified.is_verified(first + i)
                            && part.len() as u64 == page_bytes.min(section.end - start)
                        {
                            store(first + i, part);
                        }
                    }
                }
            }
            Ok(())
        };

        let mark = |page, data: &[u8]| {
            store(page, data);
            if check.verified.mark_verified(page)
                && cost == ReadCost::Network
                && (std::ptr::eq(check, &self.locator_pages)
                    || std::ptr::eq(check, &self.overflow_locator_pages))
            {
                self.cold_locators.fetch_add(1, Ordering::Relaxed);
            }
        };
        // Every page checks its own start table: it may end one bucket and start others.
        let verify = |page: usize, bytes: &[u8]| -> Result<(), IndexError> {
            self.check_page_crc(check, page, bytes, what)?;
            match buckets.is_none_or(|view| view.table.check_page(page, bytes)) {
                true => Ok(()),
                false => Err(IndexError::format("seeds bucket start table")),
            }
        };
        let verify_copy = |page, bytes: &[u8]| -> Result<(), IndexError> {
            if cost == ReadCost::Request || !check.verified.is_verified(page) {
                verify(page, bytes)?;
                if cost != ReadCost::Request {
                    mark(page, bytes);
                }
            }
            Ok(())
        };

        if hint && cold_spans != 0 && !use_batched_cold && cost != ReadCost::Network {
            let cold = spans
                .iter()
                .filter(|span| span.has_unverified)
                .map(|span| span.range.clone());
            hint_sorted(self.source.as_ref(), cold);
        }
        if use_batched_cold {
            let gap = join_gap;
            let limit = cost.join_limit();
            let mut warm_buf = Vec::new();
            let warm_mapped = memory_backed
                && spans
                    .iter()
                    .find(|span| !span.has_unverified)
                    .is_some_and(|span| {
                        self.source.with_warm_mapped(
                            span.range.start,
                            span.range.end - span.range.start,
                            &mut |_| {},
                        )
                    });
            // The kernel reads the next spans while this window waits on its reads: cold spans
            // when asked, verified spans that no mapping lends, only pages the cache misses.
            let wanted = |span: &CheckedSpan| {
                if span.has_unverified {
                    hint
                } else {
                    !warm_mapped
                }
            };
            let missed = |span: &CheckedSpan| {
                let range = span.range.clone();
                let pages_of = |at: u64| (at - section.start).div_ceil(page_bytes);
                ((range.start - section.start) >> page_bits..pages_of(range.end))
                    .map(move |page| section.start + (page << page_bits))
                    .filter(|at| (pages.as_ref()).is_none_or(|cache| cache.get(at).is_none()))
                    .map(move |at| at.max(range.start)..(at + page_bytes).min(range.end))
            };
            let mut hinted = 0usize;
            let mut cold_groups: Vec<Range<u64>> = Vec::new();
            let mut cold_group_offsets: Vec<usize> = Vec::new();
            let mut cold_map: Vec<Option<(usize, usize)>> = Vec::new();
            let mut next_index = 0usize;
            let mut span_idx = 0usize;
            while span_idx < spans.len() {
                cold_groups.clear();
                cold_group_offsets.clear();
                cold_map.clear();
                let mut total_cold_bytes = 0usize;
                let window_start = span_idx;
                let mut window_end = span_idx;
                while window_end < spans.len() {
                    let span = &spans[window_end];
                    if !span.has_unverified && warm_mapped {
                        cold_map.push(None);
                        window_end += 1;
                        continue;
                    }
                    let span_len = (span.range.end - span.range.start) as usize;
                    let group = span.range.clone();
                    let merged = if let Some(last) = cold_groups.last_mut() {
                        let new_end = last.end.max(group.end);
                        let delta = (new_end - last.end) as usize;
                        if span.range.start <= last.end.saturating_add(gap)
                            && new_end <= last.start.saturating_add(limit)
                            && total_cold_bytes.saturating_add(delta) <= IO_BATCH_BYTES
                        {
                            last.end = new_end;
                            total_cold_bytes += delta;
                            let group_buf_start = *cold_group_offsets.last().unwrap();
                            let span_buf_off =
                                group_buf_start + (span.range.start - last.start) as usize;
                            cold_map.push(Some((span_buf_off, span_len)));
                            true
                        } else {
                            false
                        }
                    } else {
                        false
                    };
                    if merged {
                        window_end += 1;
                        continue;
                    }
                    let group_len = (group.end - group.start) as usize;
                    if !cold_groups.is_empty()
                        && (cold_groups.len() >= IO_BATCH_GROUPS
                            || total_cold_bytes.saturating_add(group_len) > IO_BATCH_BYTES)
                    {
                        break;
                    }
                    let group_buf_start = total_cold_bytes;
                    let offset = group_buf_start + (span.range.start - group.start) as usize;
                    cold_groups.push(group);
                    cold_group_offsets.push(group_buf_start);
                    total_cold_bytes += group_len;
                    cold_map.push(Some((offset, span_len)));
                    window_end += 1;
                }
                if let Some(ahead) = advised
                    && running()
                {
                    let edge = (spans[window_end - 1].range.end)
                        .saturating_add(ahead)
                        .min(section.end);
                    let first = hinted.max(window_start);
                    hinted = first;
                    while hinted < spans.len() && spans[hinted].range.end <= edge {
                        hinted += 1;
                    }
                    let spans = (spans[first..hinted].iter())
                        .filter(|span| wanted(span))
                        .flat_map(missed);
                    self.advise(spans, self.advice_gap(check));
                }
                if total_cold_bytes > 0 {
                    if buffer.len() < total_cold_bytes {
                        buffer.resize(total_cold_bytes, 0);
                    }
                    let mut rem = &mut buffer[..total_cold_bytes];
                    let mut io_ranges: Vec<(u64, &mut [u8])> =
                        Vec::with_capacity(cold_groups.len());
                    for group in &cold_groups {
                        let (head, tail) = rem.split_at_mut((group.end - group.start) as usize);
                        rem = tail;
                        io_ranges.push((group.start, head));
                    }
                    read_batch(&mut io_ranges)?;
                }
                for (offset_in_window, s_idx) in (window_start..window_end).enumerate() {
                    let span = &spans[s_idx];
                    if let Some((buf_off, span_len)) = cold_map[offset_in_window] {
                        let span_bytes = &buffer[buf_off..buf_off + span_len];
                        for &range_index in &non_empty[span.members.clone()] {
                            let range = &ranges[range_index];
                            let first_page = ((range.start - section.start) >> page_bits) as usize;
                            let last_page = ((range.end - 1 - section.start) >> page_bits) as usize;
                            for page in first_page..=last_page {
                                if !check.verified.is_verified(page) {
                                    let p_start = section.start + ((page as u64) << page_bits);
                                    let p_end = (p_start + page_bytes).min(section.end);
                                    let at = (p_start - span.range.start) as usize;
                                    let len = (p_end - p_start) as usize;
                                    let page_slice = &span_bytes[at..at + len];
                                    verify(page, page_slice)?;
                                    mark(page, page_slice);
                                }
                            }
                            while next_index < range_index {
                                visit(next_index, &[])?;
                                next_index += 1;
                            }
                            let at = (range.start - span.range.start) as usize;
                            let len = (range.end - range.start) as usize;
                            visit(range_index, &span_bytes[at..at + len])?;
                            next_index = range_index + 1;
                        }
                    } else {
                        let span_len = span.range.end - span.range.start;
                        let mut visited: Result<(), IndexError> = Ok(());
                        let mut visit_warm = |span_bytes: &[u8]| {
                            visited = non_empty[span.members.clone()].iter().try_for_each(
                                |&range_index| {
                                    while next_index < range_index {
                                        visit(next_index, &[])?;
                                        next_index += 1;
                                    }
                                    let range = &ranges[range_index];
                                    let at = (range.start - span.range.start) as usize;
                                    let len = (range.end - range.start) as usize;
                                    visit(range_index, &span_bytes[at..at + len])?;
                                    next_index = range_index + 1;
                                    Ok(())
                                },
                            );
                        };
                        if self
                            .source
                            .with_warm_mapped(span.range.start, span_len, &mut visit_warm)
                        {
                            visited?;
                        } else {
                            let len = span_len as usize;
                            if warm_buf.len() < len {
                                warm_buf.resize(len, 0);
                            }
                            self.source
                                .read_exact_at(span.range.start, &mut warm_buf[..len])?;
                            visit_warm(&warm_buf[..len]);
                            visited?;
                        }
                    }
                }
                span_idx = window_end;
            }
            while next_index < ranges.len() {
                visit(next_index, &[])?;
                next_index += 1;
            }
            return Ok(());
        }

        let mut next_index = 0usize;
        let mut span_idx = 0usize;
        while memory_backed && let Some(first_span) = spans.get(span_idx) {
            if first_span.range.end - first_span.range.start > self.map_bytes {
                let members = first_span.members.clone();
                let first_r = &ranges[non_empty[members.start]];
                let max_end = non_empty[members.clone()]
                    .iter()
                    .map(|&idx| ranges[idx].end)
                    .max()
                    .unwrap_or(first_r.end);
                let first_page = ((first_r.start - section.start) >> page_bits) as usize;
                let last_page = ((max_end - 1 - section.start) >> page_bits) as usize;
                let full_start = section.start + ((first_page as u64) << page_bits);
                let full_end =
                    (section.start + (((last_page as u64) + 1) << page_bits)).min(section.end);
                let length = (full_end - full_start) as usize;
                if buffer.len() < length {
                    buffer.resize(length, 0);
                }
                let full_bytes = &mut buffer[..length];
                self.source.read_exact_at(full_start, full_bytes)?;
                for (offset, page_slice) in full_bytes.chunks(page_bytes as usize).enumerate() {
                    verify_copy(first_page + offset, page_slice)?;
                }
                for &range_index in &non_empty[members] {
                    while next_index < range_index {
                        visit(next_index, &[])?;
                        next_index += 1;
                    }
                    let range = &ranges[range_index];
                    let at = (range.start - full_start) as usize;
                    let len = (range.end - range.start) as usize;
                    visit(range_index, &full_bytes[at..at + len])?;
                    next_index = range_index + 1;
                }
                span_idx += 1;
                continue;
            }
            let (mut end, mut next_span) = (first_span.range.end, span_idx + 1);
            let fits = |end: u64, span: &CheckedSpan| {
                (cost != ReadCost::Network || span.range.start <= end)
                    && span.range.end.max(end) - first_span.range.start <= self.map_bytes
            };
            while let Some(span) = spans.get(next_span).filter(|s| fits(end, s)) {
                end = end.max(span.range.end);
                next_span += 1;
            }
            let group = span_idx..next_span;
            let base = first_span.range.start;
            let length = end - base;
            let items_start = spans[span_idx].members.start;
            let items_end = spans[next_span - 1].members.end;
            let mut visited: Result<(), IndexError> = Ok(());
            let mut lent = |bytes: &[u8]| {
                let prefetch_trailer = |item_pos: usize| {
                    let index = non_empty[item_pos];
                    let r = &ranges[index];
                    let slot = slots.get(index);
                    let table_at = slot.map_or(0, BucketSlot::table_at);
                    let rel = (r.start - base + table_at) as usize;
                    if rel < bytes.len() {
                        // SAFETY: `rel < bytes.len()`.
                        prefetch_read(unsafe { bytes.as_ptr().add(rel) });
                        let known = slot.is_none_or(|slot| !slot.has_entry());
                        if known && r.end - r.start > 64 && rel + 64 < bytes.len() {
                            // SAFETY: `rel + 64 < bytes.len()`.
                            prefetch_read(unsafe { bytes.as_ptr().add(rel + 64) });
                        }
                    }
                };
                let prefetch_payload = |item_pos: usize| {
                    let index = non_empty[item_pos];
                    let Some(slot) = slots.get(index).filter(|s| s.has_entry()) else {
                        return;
                    };
                    let r = &ranges[index];
                    let page_off = (r.start - base) as usize;
                    let page_len = (r.end - r.start) as usize;
                    if let Some(page) = bytes.get(page_off..page_off + page_len)
                        && let Some(start) = slot.start_in(page)
                    {
                        let rel = page_off + start;
                        if rel < bytes.len() {
                            // SAFETY: `rel < bytes.len()`.
                            prefetch_read(unsafe { bytes.as_ptr().add(rel) });
                            if rel + 64 < bytes.len() {
                                // SAFETY: `rel + 64 < bytes.len()`.
                                prefetch_read(unsafe { bytes.as_ptr().add(rel + 64) });
                            }
                        }
                    }
                };
                if items_end - items_start > 1 {
                    for item_pos in items_start..(items_start + 2 * PREFETCH_AHEAD).min(items_end) {
                        prefetch_trailer(item_pos);
                    }
                    for item_pos in items_start..(items_start + PREFETCH_AHEAD).min(items_end) {
                        prefetch_payload(item_pos);
                    }
                }
                visited = group.clone().try_for_each(|s_idx| {
                    let span = &spans[s_idx];
                    let span_off = (span.range.start - base) as usize;
                    let span_bytes =
                        &bytes[span_off..span_off + (span.range.end - span.range.start) as usize];
                    for item_pos in span.members.clone() {
                        if item_pos + 2 * PREFETCH_AHEAD < items_end {
                            prefetch_trailer(item_pos + 2 * PREFETCH_AHEAD);
                        }
                        if item_pos + PREFETCH_AHEAD < items_end {
                            prefetch_payload(item_pos + PREFETCH_AHEAD);
                        }
                        let range_index = non_empty[item_pos];
                        let range = &ranges[range_index];
                        if span.has_unverified {
                            let first_page = ((range.start - section.start) >> page_bits) as usize;
                            let last_page = ((range.end - 1 - section.start) >> page_bits) as usize;
                            for page in first_page..=last_page {
                                if !check.verified.is_verified(page) {
                                    let p_start = section.start + ((page as u64) << page_bits);
                                    let p_end = (p_start + page_bytes).min(section.end);
                                    let at = (p_start - span.range.start) as usize;
                                    let len = (p_end - p_start) as usize;
                                    let page_slice = &span_bytes[at..at + len];
                                    verify(page, page_slice)?;
                                    mark(page, page_slice);
                                }
                            }
                        }
                        while next_index < range_index {
                            visit(next_index, &[])?;
                            next_index += 1;
                        }
                        let at = (range.start - span.range.start) as usize;
                        let len = (range.end - range.start) as usize;
                        visit(range_index, &span_bytes[at..at + len])?;
                        next_index = range_index + 1;
                    }
                    Ok(())
                });
            };
            let mapped = if cold_spans == 0 {
                self.source.with_warm_mapped(base, length, &mut lent)
            } else {
                self.source.with_mapped(base, length, &mut lent)
            };
            if !mapped {
                break;
            }
            visited?;
            span_idx = next_span;
        }
        if span_idx < spans.len() {
            let align_pages = cost == ReadCost::Request || pages.is_some();
            let mut full_spans: Vec<(Range<u64>, Range<usize>, bool)> = Vec::new();
            if align_pages {
                let start_item = spans[span_idx].members.start;
                for item in start_item..non_empty.len() {
                    let range = &ranges[non_empty[item]];
                    let first_page = (range.start - section.start) >> page_bits;
                    let last_page = (range.end - 1 - section.start) >> page_bits;
                    let full_start = section.start + (first_page << page_bits);
                    let full_end =
                        (section.start + ((last_page + 1) << page_bits)).min(section.end);
                    match full_spans.last_mut() {
                        Some((prev, members, _))
                            if full_start < prev.end
                                && full_end.max(prev.end) - prev.start <= span_limit =>
                        {
                            prev.end = prev.end.max(full_end);
                            members.end = item + 1;
                        }
                        _ => full_spans.push((full_start..full_end, item..item + 1, true)),
                    }
                }
            } else {
                full_spans.extend(spans[span_idx..].iter().map(|span| {
                    (
                        span.range.clone(),
                        span.members.clone(),
                        span.has_unverified,
                    )
                }));
            }
            let (gap, limit) = (join_gap, cost.join_limit());
            let mut groups: Vec<(Range<u64>, Range<usize>)> = Vec::new();
            for (index, (span, _, _)) in full_spans.iter().enumerate() {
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
            let mut group_idx = 0usize;
            let mut hinted = 0usize;
            while group_idx < groups.len() {
                let batch_start = group_idx;
                let mut batch_bytes = 0usize;
                while group_idx < groups.len() {
                    let len = (groups[group_idx].0.end - groups[group_idx].0.start) as usize;
                    if group_idx > batch_start
                        && (group_idx - batch_start >= IO_BATCH_GROUPS
                            || batch_bytes.saturating_add(len) > IO_BATCH_BYTES)
                    {
                        break;
                    }
                    batch_bytes += len;
                    group_idx += 1;
                }
                let batch = &groups[batch_start..group_idx];
                // Verified pages that no mapping lends are read here; advise those not cached.
                if let Some(ahead) = advised
                    && running()
                {
                    let edge = (batch[batch.len() - 1].0.end)
                        .saturating_add(ahead)
                        .min(section.end);
                    let first = hinted.max(batch_start);
                    hinted = first;
                    while hinted < groups.len() && groups[hinted].0.end <= edge {
                        hinted += 1;
                    }
                    let missing = (groups[first..hinted].iter())
                        .flat_map(|(joined, _)| {
                            (joined.start..joined.end).step_by(page_bytes as usize)
                        })
                        .filter(|&at| pages.as_ref().is_none_or(|cache| cache.get(&at).is_none()))
                        .map(|at| at..(at + page_bytes).min(section.end));
                    self.advise(missing, self.advice_gap(check));
                }
                if buffer.len() < batch_bytes {
                    buffer.resize(batch_bytes, 0);
                }
                if batch.len() == 1 && cost != ReadCost::Network && pages.is_none() {
                    self.source
                        .read_exact_at(batch[0].0.start, &mut buffer[..batch_bytes])?;
                } else {
                    let mut rem = &mut buffer[..batch_bytes];
                    let mut io_ranges: Vec<(u64, &mut [u8])> = Vec::with_capacity(batch.len());
                    for (joined, _) in batch {
                        let len = (joined.end - joined.start) as usize;
                        let (head, tail) = rem.split_at_mut(len);
                        rem = tail;
                        io_ranges.push((joined.start, head));
                    }
                    read_batch(&mut io_ranges)?;
                }
                let mut offset_in_buf = 0usize;
                for (joined, members) in batch {
                    let length = (joined.end - joined.start) as usize;
                    let read = &buffer[offset_in_buf..offset_in_buf + length];
                    offset_in_buf += length;
                    for fs_idx in members.clone() {
                        let (full_span, items, has_unverified) = &full_spans[fs_idx];
                        let fs_at = (full_span.start - joined.start) as usize;
                        let fs_len = (full_span.end - full_span.start) as usize;
                        let span_bytes = &read[fs_at..fs_at + fs_len];
                        if *has_unverified {
                            if align_pages {
                                let first_page =
                                    ((full_span.start - section.start) >> page_bits) as usize;
                                for (offset, page_slice) in
                                    span_bytes.chunks(page_bytes as usize).enumerate()
                                {
                                    verify_copy(first_page + offset, page_slice)?;
                                }
                            } else {
                                for &range_index in &non_empty[items.clone()] {
                                    let range = &ranges[range_index];
                                    let first_page =
                                        ((range.start - section.start) >> page_bits) as usize;
                                    let last_page =
                                        ((range.end - 1 - section.start) >> page_bits) as usize;
                                    for page in first_page..=last_page {
                                        if !check.verified.is_verified(page) {
                                            let p_start =
                                                section.start + ((page as u64) << page_bits);
                                            let p_end = (p_start + page_bytes).min(section.end);
                                            let at = (p_start - full_span.start) as usize;
                                            let len = (p_end - p_start) as usize;
                                            let page_slice = &span_bytes[at..at + len];
                                            verify(page, page_slice)?;
                                            mark(page, page_slice);
                                        }
                                    }
                                }
                            }
                        }
                        for &range_index in &non_empty[items.clone()] {
                            while next_index < range_index {
                                visit(next_index, &[])?;
                                next_index += 1;
                            }
                            let range = &ranges[range_index];
                            let at = (range.start - full_span.start) as usize;
                            let len = (range.end - range.start) as usize;
                            let slice = &span_bytes[at..at + len];
                            visit(range_index, slice)?;
                            next_index = range_index + 1;
                        }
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
    pub(crate) fn disable_pairs(&self) {
        assert!(self.overflow_pairs.set(None).is_ok());
    }

    pub(crate) fn pair_bytes(&self) -> Option<u64> {
        self.overflow_pairs
            .get()?
            .as_ref()
            .map(|pairs| pairs.0.byte_len())
    }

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
    pub(crate) fn reset_crc_checks(&self) {
        self.page_crc_checks.store(0, Ordering::Relaxed);
    }

    /// The raw color set blocks and all of them.
    pub(crate) fn color_modes(&self) -> (usize, usize) {
        let blocks = &self.color_blocks;
        let count = blocks.bytes().div_ceil(COLOR_BLOCK) as usize;
        (
            (0..count).filter(|&block| blocks.is_raw(block)).count(),
            count,
        )
    }

    /// Whether the flat color set offsets are in RAM.
    pub(crate) fn has_offsets(&self) -> bool {
        self.mapped_offsets.is_some()
    }

    /// Number of locator buckets read so far (for tests).
    pub(crate) fn locator_bucket_reads(&self) -> u64 {
        self.locator_bucket_reads.load(Ordering::Relaxed)
    }

    /// Resets the locator bucket read counter (for tests).
    pub(crate) fn reset_bucket_reads(&self) {
        self.locator_bucket_reads.store(0, Ordering::Relaxed);
    }

    /// Number of posting blocks read since the last call (for tests).
    pub(crate) fn posting_reads(&self) -> u64 {
        self.posting_reads.swap(0, Ordering::Relaxed)
    }

    /// The seed locations that the header counts, and that a walk over every locator bucket of
    /// both tiers finds, or `None` without locators.
    pub(crate) fn location_totals(&self) -> Result<(u64, Option<u64>), IndexError> {
        let header = u64_at(&self.header, MULTI_SETS_AT + 8).unwrap_or_default();
        if self.locators.is_none() {
            return Ok((header, None));
        }
        let mut walked = 0u64;
        let mut count = |_, bucket: LocatorBucket<'_>| {
            bucket.for_each(|_, _, _| {
                walked += 1;
                Ok(())
            })
        };
        let main: Vec<u32> = (0..1u32 << self.bucket_bits).collect();
        self.read_locator_buckets(&main, &mut count)?;
        if self.overflow_bucket_bits > 0 {
            let overflow: Vec<u32> = (0..1u32 << self.overflow_bucket_bits).collect();
            self.load_overflow_locators(&overflow, &mut count)?;
        }
        Ok((header, Some(walked)))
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

struct BucketScan<'a> {
    file: &'a SeedFile,
    bucket: u32,
    seeds: SketchBucket<'a>,
    keys: BucketKeys<'a>,
    next: &'a mut usize,
    found: &'a mut [Option<StoredSeed>],
}

enum BucketKeys<'a> {
    Main(&'a [u64]),
    Overflow(&'a [(usize, u64)]),
}

impl BucketScan<'_> {
    #[inline(always)]
    fn find(self) {
        let Self {
            file,
            bucket,
            seeds,
            keys,
            next,
            found,
        } = self;
        use super::buckets::ZeroCursor;
        #[inline(always)]
        fn lookup(
            seeds: &SketchBucket<'_>,
            bucket: u32,
            check: u64,
            overflow: bool,
            cursor: &mut ZeroCursor,
        ) -> Option<StoredSeed> {
            seeds
                .find_with(check, cursor)
                .map(|(place, id)| StoredSeed {
                    bucket,
                    place,
                    color_set: ColorSetId(id),
                    overflow,
                })
        }
        let mut cursor = ZeroCursor::default();
        match keys {
            BucketKeys::Main(keys) => {
                while let Some(&key) = keys.get(*next).filter(|&&key| file.bucket(key) == bucket) {
                    found[*next] = lookup(&seeds, bucket, file.check(key), false, &mut cursor);
                    *next += 1;
                }
            }
            BucketKeys::Overflow(keys) => {
                while let Some(&(index, raw)) = keys
                    .get(*next)
                    .filter(|&&(_, raw)| file.overflow_bucket(raw) == bucket)
                {
                    found[index] =
                        lookup(&seeds, bucket, file.overflow_check(raw), true, &mut cursor);
                    *next += 1;
                }
            }
        }
    }
}

/// Only held between the ranged reads and decoding the two directories.
#[derive(Clone, Debug)]
pub(crate) struct Metadata {
    filter: Vec<BloomBlock>,
    directories: [(u64, Vec<u8>); 2],
}

impl Metadata {
    pub(crate) fn load(
        source: &dyn ReadAt,
        header: &[u8; SEED_HEADER_BYTES],
        manifest: &mut [u8],
    ) -> Result<Self, IndexError> {
        let (sections, _) = header_sections(header)?;
        let (range, _) = header_manifest(header);
        let bits = u32::from(header[PAGE_BITS_AT]);
        let locator_bits = u32::from(header[LOCATOR_BITS_AT]);
        check_sections(&sections, bits, locator_bits, &range, range.end)?;
        let length = |n: usize| sections[n].end - sections[n].start;
        let blocks = OverflowFilter::block_count(u64_at(header, OVERFLOW_SEEDS_AT).unwrap_or(0));
        if length(2) != (blocks * BLOOM_BLOCK_BYTES) as u64 {
            return Err(IndexError::format("seeds overflow filter"));
        }
        let pages = |i| u32_at(header, PAGES_AT + 4 * i).unwrap_or(0) as usize;
        let color_blocks = u64_at(header, COLOR_BYTES_AT)
            .unwrap_or(0)
            .div_ceil(COLOR_BLOCK);
        let posting_rows = u64_at(header, POSTING_BLOCKS_AT).unwrap_or(0);
        let directory = |n: usize, first: usize, parts: &[usize], bits: u32| {
            let rows = pages(first) + pages(first + 1);
            let checks: u64 = parts.iter().map(|&i| length(i).div_ceil(1 << bits)).sum();
            let tail = match n {
                5 => 8 * color_blocks,
                _ => (ROW_BYTES as u64).saturating_mul(posting_rows),
            };
            let bytes = PartTable::encoded_bytes(rows) as u64 + 4 * checks + tail;
            if length(n) != bytes {
                return Err(IndexError::format("seeds directory"));
            }
            Ok((sections[n].start, vec![0; bytes as usize]))
        };
        let mut directories = [
            directory(5, 0, &[0, 1, 3, 4], bits)?,
            directory(
                LOCATOR_DIRECTORY,
                2,
                &[MAIN_LOCATORS, OVERFLOW_LOCATORS, POSTINGS],
                locator_bits,
            )?,
        ];
        let mut filter = vec![BloomBlock::default(); blocks];
        let mut reads = Vec::new();
        add_chunks(&mut reads, range.start, manifest);
        add_chunks(
            &mut reads,
            sections[2].start,
            bytemuck::cast_slice_mut(&mut filter),
        );
        for (start, bytes) in &mut directories {
            add_chunks(&mut reads, *start, bytes);
        }
        source.read_ranges_at(&mut reads)?;
        Ok(Self {
            filter,
            directories,
        })
    }
}

impl ReadAt for Metadata {
    fn read_exact_at(&self, offset: u64, buffer: &mut [u8]) -> std::io::Result<()> {
        let (start, bytes) = &self.directories[usize::from(offset >= self.directories[1].0)];
        bytes.read_exact_at(offset - start, buffer)
    }

    fn size(&self) -> u64 {
        self.directories[1].0 + self.directories[1].1.len() as u64
    }
}

/// Lock-free posting table over all pinned Section 9 blocks of one seeds file.
struct PinnedPostings<'a> {
    blocks: &'a SetBlocks,
    decoded: &'a [SetBlock],
}

impl std::fmt::Debug for PinnedPostings<'_> {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        formatter.write_str("PinnedPostings")
    }
}

impl PostingSource for PinnedPostings<'_> {
    fn posting(
        &self,
        id: u32,
        visit: &mut dyn FnMut(Posting<'_>),
    ) -> Result<Option<Posting<'_>>, IndexError> {
        let damaged = || IndexError::format("seeds locator posting");
        let block = self.blocks.block_of(id).ok_or_else(damaged)?;
        self.decoded[block].decode(id, visit)?;
        Ok(None)
    }
}

/// The posting table of a seeds file, read through the page checks of its section and kept
/// decoded by block in `cache` while its room allows; `held` pins blocks of one read window.
struct FilePostings<'a> {
    file: &'a SeedFile,
    cache: Arc<PostingCache>,
    held: Vec<(usize, Arc<SetBlock>)>,
    last: Mutex<Option<(usize, Arc<SetBlock>)>>,
}

impl std::fmt::Debug for FilePostings<'_> {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        formatter.write_str("FilePostings")
    }
}

impl PostingSource for FilePostings<'_> {
    fn posting(
        &self,
        id: u32,
        visit: &mut dyn FnMut(Posting<'_>),
    ) -> Result<Option<Posting<'_>>, IndexError> {
        let (file, cache) = (self.file, &*self.cache);
        let damaged = || IndexError::format("seeds locator posting");
        let block = file.posting_blocks.block_of(id).ok_or_else(damaged)?;
        let cached = {
            let last = crate::storage::lock(&self.last);
            last.as_ref()
                .filter(|(at, _)| *at == block)
                .map(|(_, kept)| Arc::clone(kept))
        };
        let decoded = if let Some(hit) = cached {
            hit
        } else {
            let found = cache.get(block).or_else(|| {
                self.held
                    .binary_search_by_key(&block, |(at, _)| *at)
                    .ok()
                    .map(|at| Arc::clone(&self.held[at].1))
            });
            let resolved = match found {
                Some(hit) => hit,
                None => {
                    let fresh = Arc::new(file.read_postings(block)?);
                    cache.keep(block, Arc::clone(&fresh));
                    fresh
                }
            };
            *crate::storage::lock(&self.last) = Some((block, Arc::clone(&resolved)));
            resolved
        };
        decoded.decode(id, visit)?;
        Ok(None)
    }
}

pub(crate) fn add_chunks<'a>(
    reads: &mut Vec<(u64, &'a mut [u8])>,
    start: u64,
    bytes: &'a mut [u8],
) {
    let part = ReadCost::Request.part_bytes() as usize;
    reads.extend(
        bytes
            .chunks_mut(part)
            .enumerate()
            .map(|(i, chunk)| (start + (i * part) as u64, chunk)),
    );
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

/// Reads `count` little-endian u64 values from `source` at `*offset`, like `read_u32_vec`.
fn read_u64_vec(
    source: &dyn ReadAt,
    offset: &mut u64,
    count: usize,
    hasher: &mut crc32fast::Hasher,
) -> Result<Vec<u64>, IndexError> {
    let mut values = vec![0u64; count];
    let bytes = bytemuck::cast_slice_mut::<u64, u8>(&mut values);
    if !bytes.is_empty() {
        read_exact_ahead(source, *offset, bytes)?;
        hasher.update(bytes);
        *offset += bytes.len() as u64;
    }
    #[cfg(target_endian = "big")]
    for value in &mut values {
        *value = u64::from_le(*value);
    }
    Ok(values)
}

/// The byte range and the CRC-32 of each section, from a seeds file header.
pub(crate) fn header_sections(
    header: &[u8; SEED_HEADER_BYTES],
) -> Result<([Range<u64>; SECTIONS], [u32; SECTIONS]), IndexError> {
    if header[..16] != MAGIC || u32_at(header, VERSION_AT) != Some(VERSION) {
        return Err(IndexError::format(
            "not a seeds file of this jam version; rebuild the index with it",
        ));
    }
    if u32_at(header, HEADER_CRC_AT) != Some(crc32fast::hash(&header[..HEADER_CRC_AT])) {
        return Err(IndexError::Checksum("seeds header".into()));
    }
    let field = |at: usize| u64_at(header, at).unwrap_or_default();
    let gate_ranks = header_gate(header);
    let widths = header_widths(header);
    let encoded = header[KEY_KIND_AT] == EXACT_REVERSIBLE
        && header[FILTER_KIND_AT] == SPLIT_BLOOM
        && header[FILTER_BITS_AT] == FILTER_BITS
        && gate_ranks <= RANK_COUNT
        && KEY_WIDTHS.contains(&widths.main);
    let tiers = match gate_ranks {
        0 => field(OVERFLOW_SEEDS_AT) == 0 && widths.overflow == 0,
        _ => KEY_WIDTHS.contains(&widths.overflow),
    };
    if !encoded || !tiers {
        return Err(IndexError::format(
            "seeds file encoding of another jam version; rebuild the index with it",
        ));
    }
    let sections = std::array::from_fn(|index| {
        let start = field(SECTIONS_AT + 16 * index);
        start..start.saturating_add(field(SECTIONS_AT + 8 + 16 * index))
    });
    let crcs = std::array::from_fn(|index| u32_at(header, CRCS_AT + 4 * index).unwrap_or(0));
    Ok((sections, crcs))
}

/// The gate ranks of the seed scheme, from a seeds file header.
fn header_gate(header: &[u8; SEED_HEADER_BYTES]) -> u16 {
    u16::from_le_bytes([header[GATE_RANKS_AT], header[GATE_RANKS_AT + 1]])
}

/// The key widths of both tiers, from a seeds file header.
fn header_widths(header: &[u8; SEED_HEADER_BYTES]) -> KeyWidths {
    KeyWidths {
        main: u32::from(header[KEY_BITS_AT]),
        overflow: u32::from(header[OVERFLOW_KEY_AT]),
    }
}

/// Checks that a header checked by `header_sections` matches the parameters of its manifest.
pub(crate) fn check_parameters(
    header: &[u8; SEED_HEADER_BYTES],
    parameters: &Parameters,
) -> Result<(), IndexError> {
    let same = header_gate(header) == parameters.scheme.gate_ranks
        && header[KEY_KIND_AT] == parameters.key_kind
        && header[FILTER_KIND_AT] == parameters.filter_kind
        && header[FILTER_BITS_AT] == parameters.filter_bits
        && header[PAGE_BITS_AT] == parameters.page_bits
        && header[LOCATOR_BITS_AT] == parameters.locator_page_bits
        && header[BUCKET_BITS_AT] == parameters.bucket_bits
        && header_widths(header) == parameters.key_widths();
    match same {
        true => Ok(()),
        false => Err(IndexError::format(
            "the seeds file header differs from the manifest",
        )),
    }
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
    locator_bits: u32,
    manifest: &Range<u64>,
    size: u64,
) -> Result<(), IndexError> {
    if !PAGE_BITS.contains(&page_bits) || !PAGE_BITS.contains(&locator_bits) {
        return Err(IndexError::format("seeds file parameters"));
    }
    let page = 1u64 << page_bits;
    let on_locator = |offset: u64| offset.is_multiple_of(1 << locator_bits);
    let on_page = |offset: u64| offset.is_multiple_of(page);
    let mut end = HEADER_BYTES;
    for section in FILE_ORDER.map(|index| &sections[index]) {
        if section.start < end || section.end < section.start {
            return Err(IndexError::format("seeds sections"));
        }
        end = section.end;
    }
    let ordered = sections[0].start == HEADER_BYTES.next_multiple_of(page)
        && (sections[1].is_empty() || on_page(sections[1].start))
        && (sections[3].is_empty() || on_page(sections[3].start))
        && (sections[4].is_empty() || on_page(sections[4].start))
        && (sections[POSTINGS].is_empty() || on_locator(sections[POSTINGS].start))
        && (sections[MAIN_LOCATORS].is_empty() || on_locator(sections[MAIN_LOCATORS].start))
        && (sections[OVERFLOW_LOCATORS].is_empty()
            || on_locator(sections[OVERFLOW_LOCATORS].start))
        && manifest.start == end
        && manifest.end > manifest.start
        && manifest.end == size;
    if !ordered {
        return Err(IndexError::format("seeds sections"));
    }
    Ok(())
}

/// Leading value of a dense color set: a bitmap of one bit per entry follows.
const BITMAP_TAG: u64 = 0;
/// Leading value of a color set of runs of consecutive entries.
const RUNS_TAG: u64 = 1;
/// Leading value of a color set of spans, each whole, sparse, a complement or a local bitmap.
const SPANS_TAG: u64 = 2;
/// A gap list of `n` members leads with `n + GAPS_BASE`, which is above every other tag.
const GAPS_BASE: u64 = 1;
/// Member gaps up to which the spans encoding keeps a span open, tried in turn; on similarity
/// ordered entries the larger one spans a cluster of up to 256 entries.
const SPAN_GAPS: [u64; 2] = [8, 256];
/// Span modes, in the low two bits of a span's length word.
const SPAN_ALL: u64 = 0;
const SPAN_SPARSE: u64 = 1;
const SPAN_ABSENT: u64 = 2;
const SPAN_BITMAP: u64 = 3;

/// Appends a multi-entry color set (members ascending, distinct and below `entries`) in the
/// shortest of its file encodings, ties to the first: a gap list, a bitmap of all entries, runs,
/// or spans. Each starts with a varint that tells them apart; the encoding is exact.
pub(crate) fn encode_color_set(members: &[u32], entries: u32, out: &mut Vec<u8>) {
    let (gaps, runs) = list_bytes(members);
    let bitmap = 1 + entries.div_ceil(8) as usize;
    // For <= 3 members, `gap_list` is always at least as short as `run_list` and `span_list`.
    if members.len() <= 3 {
        if gaps <= bitmap {
            gap_list(members, &mut Sink::Write(out));
        } else {
            let start = out.len();
            out.resize(start + bitmap, 0);
            for &member in members {
                out[start + 1 + member as usize / 8] |= 1 << (member % 8);
            }
        }
        return;
    }
    let (spans, limit) = if members.len() >= 6 {
        let try_limits: &[u64] = if members.len() >= 16 {
            &SPAN_GAPS
        } else {
            &[256]
        };
        try_limits
            .iter()
            .map(|&limit| (span_bytes(members, limit), limit))
            .min_by_key(|&(length, _)| length)
            .unwrap_or((usize::MAX, 0))
    } else {
        (usize::MAX, 0)
    };
    let shortest = gaps.min(bitmap).min(runs).min(spans);
    let mut sink = Sink::Write(out);
    if gaps == shortest {
        gap_list(members, &mut sink);
    } else if bitmap == shortest {
        let start = out.len();
        out.resize(start + bitmap, 0);
        for &member in members {
            out[start + 1 + member as usize / 8] |= 1 << (member % 8);
        }
    } else if runs == shortest {
        run_list(members, &mut sink);
    } else {
        span_list(members, limit, &mut sink);
    }
}

/// The bytes that `gap_list` and `run_list` take for `members`, from one pass over them.
fn list_bytes(members: &[u32]) -> (usize, usize) {
    let Some(&first) = members.first() else {
        return (varint_len(GAPS_BASE), 1 + varint_len(0));
    };
    let mut gaps = varint_len(members.len() as u64 + GAPS_BASE) + varint_len(u64::from(first));
    let (mut runs, mut bytes, mut start) = (1u64, varint_len(u64::from(first)), first);
    for pair in members.windows(2) {
        let gap = u64::from(pair[1] - pair[0]) - 1;
        gaps += varint_len(gap);
        if gap > 0 {
            bytes += varint_len(u64::from(pair[0] - start)) + varint_len(gap - 1);
            (runs, start) = (runs + 1, pair[1]);
        }
    }
    bytes += varint_len(u64::from(members[members.len() - 1] - start));
    (gaps, 1 + varint_len(runs) + bytes)
}

/// The bytes that `span_list` takes for `members`, from one pass over them.
fn span_bytes(members: &[u32], limit: u64) -> usize {
    let (mut spans, mut bytes, mut next) = (0u64, 0usize, 0u64);
    for span in members.chunk_by(|a, b| u64::from(*b) - u64::from(*a) <= limit) {
        let (first, last) = (u64::from(span[0]), u64::from(span[span.len() - 1]));
        let (length, count) = (last - first + 1, (span.len() as u64).saturating_sub(2));
        let absent = length - span.len() as u64;
        if absent > 0 {
            // Present entries take the gap before each but the last; absent ones the length of
            // the run before each, which is above a byte only for a long run.
            let (mut present, mut extra, mut run) = (varint_len(count), 0usize, 0u64);
            for (at, pair) in span.windows(2).enumerate() {
                let gap = u64::from(pair[1] - pair[0]) - 1;
                if at as u64 != count {
                    present += varint_len(gap);
                }
                if gap > 0 {
                    extra += varint_len(run) - 1;
                    run = 0;
                }
                run += 1;
            }
            let others = match absent < count {
                true => varint_len(absent - 1) + absent as usize + extra,
                false => usize::MAX,
            };
            bytes += present.min(others).min((length - 2).div_ceil(8) as usize);
        }
        bytes += varint_len(first - next - u64::from(next > 0)) + varint_len((length - 1) << 2);
        (spans, next) = (spans + 1, last + 1);
    }
    1 + varint_len(spans) + bytes
}

/// Where an encoding goes: only its length is counted, or its bytes are written.
enum Sink<'a> {
    Measure(usize),
    Write(&'a mut Vec<u8>),
}

impl Sink<'_> {
    #[inline]
    fn put(&mut self, value: u64) {
        match self {
            Self::Measure(length) => *length += varint_len(value),
            Self::Write(out) if value < 0x80 => out.push(value as u8),
            Self::Write(out) => {
                let mut buffer = [0u8; 10];
                let used = value.encode_var(&mut buffer);
                out.extend_from_slice(&buffer[..used]);
            }
        }
    }

    /// Adds `bits` as `length` little-endian bytes.
    fn bits(&mut self, length: usize, set: impl Iterator<Item = u64>) {
        match self {
            Self::Measure(total) => *total += length,
            Self::Write(out) => {
                let start = out.len();
                out.resize(start + length, 0);
                for bit in set {
                    out[start + bit as usize / 8] |= 1 << (bit % 8);
                }
            }
        }
    }

    fn length(&self) -> usize {
        match self {
            Self::Measure(length) => *length,
            Self::Write(_) => 0,
        }
    }
}

/// Bytes of the varint of `value`.
#[inline]
fn varint_len(value: u64) -> usize {
    (64 - (value | 1).leading_zeros()).div_ceil(7) as usize
}

/// The count plus `GAPS_BASE`, then the gap before each member.
fn gap_list(members: &[u32], sink: &mut Sink<'_>) -> usize {
    sink.put(members.len() as u64 + GAPS_BASE);
    let mut next = 0u64;
    for &member in members {
        sink.put(u64::from(member) - next);
        next = u64::from(member) + 1;
    }
    sink.length()
}

/// The maximal runs of consecutive members: their count, then per run the gap after the last
/// run, less one after the first, and the run length less one.
fn run_list(members: &[u32], sink: &mut Sink<'_>) -> usize {
    sink.put(RUNS_TAG);
    let runs = members.chunk_by(|a, b| a + 1 == *b);
    sink.put(runs.clone().count() as u64);
    let mut next = 0u64;
    for run in runs {
        let start = u64::from(run[0]);
        sink.put(start - next - u64::from(next > 0));
        sink.put(run.len() as u64 - 1);
        next = start + run.len() as u64;
    }
    sink.length()
}

/// Spans of members at most `limit` apart: their count, then per span the gap after the last span
/// (less one after the first), its length less one over its mode, and its interior: none when
/// whole, else the present or the absent entries, or one bit per interior entry.
fn span_list(members: &[u32], limit: u64, sink: &mut Sink<'_>) -> usize {
    sink.put(SPANS_TAG);
    let spans = members.chunk_by(|a, b| u64::from(*b) - u64::from(*a) <= limit);
    sink.put(spans.clone().count() as u64);
    let mut next = 0u64;
    for span in spans {
        let first = u64::from(span[0]);
        let length = u64::from(span[span.len() - 1]) - first + 1;
        let interior = match span {
            [_, interior @ .., _] => interior,
            _ => &[],
        };
        let offsets = interior.iter().map(|&member| u64::from(member) - first);
        let absent = length - span.len() as u64;
        let mode = if absent == 0 {
            SPAN_ALL
        } else {
            let count = interior.len() as u64;
            let sparse = offset_list(offsets.clone(), count, &mut Sink::Measure(0));
            let bitmap = (length - 2).div_ceil(8) as usize;
            let absent_bytes = if absent < count {
                let complement = absent_offsets(span, first);
                offset_list(complement, absent - 1, &mut Sink::Measure(0))
            } else {
                usize::MAX
            };
            if sparse <= absent_bytes.min(bitmap) {
                SPAN_SPARSE
            } else if absent_bytes <= bitmap {
                SPAN_ABSENT
            } else {
                SPAN_BITMAP
            }
        };
        sink.put(first - next - u64::from(next > 0));
        sink.put(((length - 1) << 2) | mode);
        match mode {
            SPAN_SPARSE => {
                offset_list(offsets, interior.len() as u64, sink);
            }
            SPAN_ABSENT => {
                offset_list(absent_offsets(span, first), absent - 1, sink);
            }
            SPAN_BITMAP => sink.bits((length - 2).div_ceil(8) as usize, offsets.map(|o| o - 1)),
            _ => {}
        }
        next = first + length;
    }
    sink.length()
}

/// A count word, then the gap before each interior offset (from 1), as varints.
fn offset_list(offsets: impl Iterator<Item = u64>, count: u64, sink: &mut Sink<'_>) -> usize {
    sink.put(count);
    let mut next = 1u64;
    for offset in offsets {
        sink.put(offset - next);
        next = offset + 1;
    }
    sink.length()
}

/// The offsets from `first` of the entries of a span that are not members, ascending.
fn absent_offsets(span: &[u32], first: u64) -> impl Iterator<Item = u64> + Clone + '_ {
    span.windows(2).flat_map(move |pair| {
        (u64::from(pair[0]) + 1..u64::from(pair[1])).map(move |entry| entry - first)
    })
}

/// Appends the members of a color set of a shard of `entries` entries to `out`, ascending; `None`
/// when `bytes` are no valid encoding of at least two members.
fn decode_color_set(bytes: &[u8], entries: u64, out: &mut Vec<u32>) -> Option<()> {
    let mut reader = VarReader {
        bytes,
        at: 0,
        entries,
    };
    let (tag, first) = (reader.next()?, out.len());
    match tag {
        BITMAP_TAG => return decode_bitmap(&bytes[reader.at..], entries, out),
        RUNS_TAG => reader.runs(out)?,
        SPANS_TAG => reader.spans(out)?,
        _ => reader.gaps(tag - GAPS_BASE, out)?,
    }
    (reader.at == bytes.len() && out.len() - first >= 2).then_some(())
}

/// Reads the varints of one color set and checks that its members ascend below `entries`.
struct VarReader<'a> {
    bytes: &'a [u8],
    at: usize,
    entries: u64,
}

impl VarReader<'_> {
    /// The next varint; most are a single byte.
    #[inline]
    fn next(&mut self) -> Option<u64> {
        let byte = *self.bytes.get(self.at)?;
        if byte < 0x80 {
            self.at += 1;
            return Some(u64::from(byte));
        }
        let (value, used) = u64::decode_var(&self.bytes[self.at..])?;
        self.at += used;
        Some(value)
    }

    /// A count of at most `most`.
    fn count(&mut self, most: u64) -> Option<u64> {
        self.next().filter(|&count| count <= most)
    }

    fn gaps(&mut self, count: u64, out: &mut Vec<u32>) -> Option<()> {
        if !(2..=self.entries).contains(&count) {
            return None;
        }
        let mut next = 0u64;
        for _ in 0..count {
            let entry = next
                .checked_add(self.next()?)
                .filter(|&e| e < self.entries)?;
            out.push(entry as u32);
            next = entry + 1;
        }
        Some(())
    }

    fn runs(&mut self, out: &mut Vec<u32>) -> Option<()> {
        let runs = self.count(self.entries)?;
        let mut next = 0u64;
        for _ in 0..runs {
            let start = next.checked_add(self.next()?)? + u64::from(next > 0);
            let end = start.checked_add(self.next()?)?.checked_add(1)?;
            if end > self.entries {
                return None;
            }
            out.extend(start as u32..end as u32);
            next = end;
        }
        Some(())
    }

    fn spans(&mut self, out: &mut Vec<u32>) -> Option<()> {
        let spans = self.count(self.entries)?;
        let mut next = 0u64;
        for _ in 0..spans {
            let first = next.checked_add(self.next()?)? + u64::from(next > 0);
            let word = self.next()?;
            let length = (word >> 2).checked_add(1)?;
            let end = first
                .checked_add(length)
                .filter(|&end| end <= self.entries)?;
            let mode = word & 3;
            if mode != SPAN_ALL && length < 3 {
                return None;
            }
            match mode {
                SPAN_ALL => out.extend(first as u32..end as u32),
                SPAN_SPARSE => {
                    out.push(first as u32);
                    self.offsets(length, |offset| out.push((first + offset) as u32))?;
                    out.push((end - 1) as u32);
                }
                SPAN_ABSENT => {
                    let mut present = first;
                    let count = self.count(length - 3)? + 1;
                    let mut absent_at = 1u64;
                    for _ in 0..count {
                        let offset = absent_at.checked_add(self.next()?)?;
                        if offset >= length - 1 {
                            return None;
                        }
                        out.extend(present as u32..(first + offset) as u32);
                        present = first + offset + 1;
                        absent_at = offset + 1;
                    }
                    out.extend(present as u32..end as u32);
                }
                _ => {
                    let bits = length - 2;
                    let size = bits.div_ceil(8) as usize;
                    let map = self.bytes.get(self.at..self.at + size)?;
                    self.at += size;
                    if bits % 8 != 0 && map[size - 1] >> (bits % 8) != 0 {
                        return None;
                    }
                    out.push(first as u32);
                    for (index, &byte) in map.iter().enumerate() {
                        let mut byte = byte;
                        while byte != 0 {
                            let offset = (index * 8) as u64 + u64::from(byte.trailing_zeros()) + 1;
                            out.push((first + offset) as u32);
                            byte &= byte - 1;
                        }
                    }
                    out.push((end - 1) as u32);
                }
            }
            next = end;
        }
        Some(())
    }

    /// Reads a count and that many interior offsets of a span of `length` entries, ascending.
    fn offsets(&mut self, length: u64, mut visit: impl FnMut(u64)) -> Option<()> {
        let count = self.count(length - 2)?;
        let mut next = 1u64;
        for _ in 0..count {
            let offset = next.checked_add(self.next()?).filter(|&o| o < length - 1)?;
            visit(offset);
            next = offset + 1;
        }
        Some(())
    }
}

/// Appends the members of a dense color set, one bit per entry of `entries`, to `out`: at least
/// two, and no bit set past the last entry.
fn decode_bitmap(bitmap: &[u8], entries: u64, out: &mut Vec<u32>) -> Option<()> {
    let tail = entries % 8;
    if bitmap.len() as u64 != entries.div_ceil(8) || (tail > 0 && *bitmap.last()? >> tail != 0) {
        return None;
    }
    let first = out.len();
    let (words, rest) = bitmap.as_chunks::<8>();
    let mut last = [0u8; 8];
    last[..rest.len()].copy_from_slice(rest);
    for (index, word) in words.iter().chain([&last]).enumerate() {
        let mut word = u64::from_le_bytes(*word);
        while word != 0 {
            let member = index as u64 * 64 + u64::from(word.trailing_zeros());
            out.push(u32::try_from(member).ok()?);
            word &= word - 1;
        }
    }
    (out.len() - first >= 2).then_some(())
}

#[cfg(test)]
mod tests {
    use super::*;

    struct NetworkFile(Arc<dyn ReadAt>, ReadCost);

    impl ReadAt for NetworkFile {
        fn size(&self) -> u64 {
            self.0.size()
        }

        fn read_exact_at(&self, offset: u64, buffer: &mut [u8]) -> std::io::Result<()> {
            self.0.read_exact_at(offset, buffer)
        }

        fn read_cost(&self) -> ReadCost {
            self.1
        }
    }

    type BucketLists = Vec<Vec<Vec<u32>>>;

    /// The lists of `seeds` seeds of one bucket: the first and last simple, the others of two to
    /// four lists of 30 to 60 bins, so that their postings fill several blocks.
    fn named_lists(draws: &mut rand::rngs::StdRng, seeds: usize) -> BucketLists {
        use rand::RngExt;
        (0..seeds)
            .map(|seed| {
                if seed == 0 || seed == seeds - 1 {
                    return vec![vec![draws.random_range(0..1 << 20)]];
                }
                (0..draws.random_range(2..5))
                    .map(|_| {
                        let bins = (0..draws.random_range(30..60))
                            .map(|_| draws.random_range(0..1 << 20))
                            .collect();
                        let mut bins: Vec<u32> = bins;
                        bins.sort_unstable();
                        bins.dedup();
                        bins
                    })
                    .collect()
            })
            .collect()
    }

    /// The seeds file of these buckets from bucket 0 on, read at `cost`, whose seeds that are not
    /// simple name the postings of its table.
    fn named_file(buckets: &[BucketLists], cost: ReadCost) -> SeedFile {
        use super::super::buckets::{encode_locator_bucket, encode_posting, encode_sketch_bucket};
        use super::super::locator_sets::SetCounter;
        use super::super::seed_writer::{SeedFileShape, SeedWriter};
        let directory = tempfile::tempdir().unwrap();
        let posting = |pairs: &[Vec<u32>]| {
            let lengths: Vec<u32> = pairs.iter().map(|list| list.len() as u32).collect();
            let values: Vec<u32> = pairs.iter().flatten().copied().collect();
            let mut bytes = Vec::new();
            encode_posting(&lengths, &values, &mut Vec::new(), &mut bytes);
            bytes
        };
        let mut counter = SetCounter::new(usize::MAX);
        for pairs in buckets.iter().flatten().filter(|pairs| pairs.len() > 1) {
            counter.add(&posting(pairs), 2);
        }
        let table = counter.finish();
        let shape = SeedFileShape {
            bucket_bits: 8,
            overflow_bucket_bits: 0,
            widths: KeyWidths {
                main: 44,
                overflow: 44,
            },
            page_bits: 12,
            locator_page_bits: 12,
            gate_ranks: crate::seeds::DEFAULT_GATE,
            entries: 8,
            locators: true,
        };
        let path = directory.path().join("seeds");
        let mut writer = SeedWriter::create(&path, directory.path(), shape).unwrap();
        let mut widths = Vec::new();
        for (bucket, seeds) in buckets.iter().enumerate() {
            let checks: Vec<(u64, u32)> = (0..seeds.len() as u64).map(|at| (at, 0)).collect();
            let (mut sketch, mut locators) = (Vec::new(), Vec::new());
            encode_sketch_bucket(&checks, 36, &mut sketch, &mut widths);
            let pairs: Vec<u32> = seeds.iter().map(|pairs| pairs.len() as u32).collect();
            let lengths: Vec<u32> = seeds.iter().flatten().map(|l| l.len() as u32).collect();
            let values: Vec<u32> = seeds.iter().flatten().flatten().copied().collect();
            let ids: Vec<u32> = seeds
                .iter()
                .map(|pairs| table.id_of(&posting(pairs)))
                .collect();
            encode_locator_bucket(&pairs, &lengths, &values, &ids, &mut locators, &mut widths);
            let locations = values.len() as u64;
            (writer.push_bucket(bucket, &sketch, &locators, locations)).unwrap();
        }
        let filter = OverflowFilter::new(0);
        let written = writer.finish(&filter, std::iter::empty(), &table).unwrap();
        written.append_manifest(b"{}").unwrap();
        let bytes: Arc<dyn ReadAt> = Arc::new(std::fs::read(&path).unwrap());
        SeedFile::open(Arc::new(NetworkFile(bytes, cost))).unwrap()
    }

    /// The bins of the seed at `place` of `bucket` in each of its entries, read from `file`.
    fn read_bins(file: &SeedFile, bucket: u32, place: u32, entries: usize) -> BucketLists {
        let mut bins = Vec::new();
        file.read_locator_buckets(&[bucket], |_, part| {
            let mut values = Vec::new();
            part.seed_locations(place, 0..entries as u32, &mut values, |_, values| {
                bins.push(values.to_vec());
            })
        })
        .unwrap();
        vec![bins]
    }

    /// Kept posting blocks stay within the limit of their file, clear to none and fill again;
    /// a posting that the room cannot keep decodes once per read.
    #[test]
    fn posting_limits_hold() {
        use super::super::locator_sets::DECODES;
        let mut draws = crate::test_support::rng(0x9057_cac4);
        let buckets = [named_lists(&mut draws, 150), named_lists(&mut draws, 40)];
        let mut file = named_file(&buckets, ReadCost::Local);
        assert!(
            file.posting_blocks.len() >= 3,
            "{}",
            file.posting_blocks.len()
        );
        let all = |file: &SeedFile| {
            for (bucket, seeds) in buckets.iter().enumerate() {
                for (place, lists) in seeds.iter().enumerate() {
                    let read = read_bins(file, bucket as u32, place as u32, lists.len());
                    assert_eq!(read[0], *lists, "seed {place} of bucket {bucket}");
                }
            }
        };
        all(&file);
        let full = file.posting_bytes();
        assert!(full > 0);
        file.clear_postings();
        assert_eq!(file.posting_bytes(), 0);
        all(&file);
        assert_eq!(file.posting_bytes(), full);
        file.set_posting_limit(full / 2);
        assert_eq!(file.posting_bytes(), 0);
        all(&file);
        assert!((1..=full / 2).contains(&file.posting_bytes()));
        let mut ids = Vec::new();
        file.read_locator_buckets(&[0], |_, part| {
            part.named_ids(&mut ids);
            Ok(())
        })
        .unwrap();
        let block = file.posting_blocks.block_of(ids[0]).unwrap();
        let bytes = file.read_postings(block).unwrap().heap_bytes() as u64;
        file.set_posting_limit(bytes);
        file.posting_reads();
        for _ in 0..3 {
            DECODES.with(|decodes| decodes.set(0));
            assert_eq!(
                read_bins(&file, 0, 1, buckets[0][1].len())[0],
                buckets[0][1]
            );
            assert_eq!(DECODES.with(std::cell::Cell::get), 1);
            assert_eq!(file.posting_bytes(), bytes);
        }
        assert_eq!(file.posting_reads(), 1);
    }

    /// A remote read of one seed reads only the posting block that it names, none for a simple
    /// seed, and the bins of a full read; full reads of buckets in small windows read the same.
    #[test]
    fn sparse_reads_named() {
        let mut draws = crate::test_support::rng(0x5ba5e);
        let buckets = [
            named_lists(&mut draws, 150),
            named_lists(&mut draws, 60),
            named_lists(&mut draws, 90),
        ];
        let entries = |bucket: usize, place: usize| buckets[bucket][place].len();
        for cost in [ReadCost::Request, ReadCost::Network] {
            let mut file = named_file(&buckets, cost);
            assert!(
                file.posting_blocks.len() >= 6,
                "{}",
                file.posting_blocks.len()
            );
            for place in [0, 1, 75, 148, 149] {
                file.clear_postings();
                file.posting_reads();
                let mut read = Vec::new();
                let wanted = [(0, place as u32)];
                file.read_locator_places(&[0], &wanted, |_, part| {
                    let ranks = 0..entries(0, place) as u32;
                    part.seed_locations(place as u32, ranks, &mut Vec::new(), |_, values| {
                        read.push(values.to_vec());
                    })
                })
                .unwrap();
                assert_eq!(read, buckets[0][place], "{cost:?} seed {place}");
                let named = place != 0 && place != 149;
                assert_eq!(
                    file.posting_reads(),
                    u64::from(named),
                    "{cost:?} seed {place}"
                );
            }
            file.clear_postings();
            file.read_locator_buckets(&[0], |_, _| Ok(())).unwrap();
            // Eager prefetch of a single bucket stays capped by `POSTING_WINDOW` (40 KiB in tests).
            let prefetched = file.posting_reads();
            assert!((1..=3).contains(&prefetched), "prefetched={prefetched}");
            file.clear_postings();
            file.read_locator_buckets(&[0], |_, part| {
                for place in 0..buckets[0].len() {
                    let ranks = 0..entries(0, place) as u32;
                    part.seed_locations(place as u32, ranks, &mut Vec::new(), |_, _| {})?;
                }
                Ok(())
            })
            .unwrap();
            assert!(file.posting_reads() >= 4);
            file.set_posting_limit(0);
            let mut read = Vec::new();
            file.read_locator_buckets(&[0, 1, 2], |bucket, part| {
                for place in 0..buckets[bucket as usize].len() {
                    let ranks = 0..entries(bucket as usize, place) as u32;
                    part.seed_locations(place as u32, ranks, &mut Vec::new(), |_, values| {
                        read.push(values.to_vec());
                    })?;
                }
                Ok(())
            })
            .unwrap();
            assert!(
                read.iter().eq(buckets.iter().flatten().flatten()),
                "{cost:?}"
            );
            assert_eq!(file.posting_bytes(), 0);
        }
    }

    #[test]
    fn pairs_require_checksums() {
        use crate::seeds::Seeder;
        use crate::test_support::{random_bases, rng, shard_with_scheme};

        let directory = tempfile::tempdir().unwrap();
        let scheme = SeedScheme::default();
        let data = random_bases(&mut rng(142), 4096);
        let shard = shard_with_scheme(
            directory.path(),
            &[vec![data.clone(), vec![b'A'; 300]]],
            scheme,
        );
        let seeder = Seeder::new(scheme).unwrap();
        let mut file = SeedFile::open(shard.seed_file().source.clone()).unwrap();
        let probe = |file: &SeedFile, mode, start: usize| {
            let mut rejected = false;
            seeder.emit_lookups(
                &data[start..],
                mode,
                false,
                |window| {
                    rejected = file.rejects_window(window, mode);
                    rejected
                },
                |_, _| {},
            );
            rejected
        };
        assert!(!probe(&file, 1, 0));
        file.prepare_pairs(PAIR_WINDOWS - 1);
        assert!(!probe(&file, 2, 0));
        assert!(file.overflow_pairs.get().is_none());
        assert_eq!(file.page_crc_checks(), 0);
        file.overflow_sketch_pages.crcs[0] ^= 1;
        file.prepare_pairs(1);
        assert!(!probe(&file, 2, 0));
        assert!(matches!(file.overflow_pairs.get(), Some(None)));
        assert!(file.page_crc_checks() > 0);

        let file = shard.seed_file();
        for (cost, limit) in [
            (ReadCost::Local, 8),
            (ReadCost::Network, 8),
            (ReadCost::Request, 2),
        ] {
            let mut large =
                SeedFile::open(Arc::new(NetworkFile(file.source.clone(), cost))).unwrap();
            large.sections[1].end = large.sections[1].start + (limit << 20) + 1;
            if cost == ReadCost::Request {
                large.prepare_pairs(REMOTE_WINDOWS - 1);
                assert!(large.overflow_pairs.get().is_none());
                large.prepare_pairs(1);
            } else {
                large.prepare_pairs(PAIR_WINDOWS);
            }
            assert!(!probe(&large, 2, 0));
            assert!(matches!(large.overflow_pairs.get(), Some(None)));
            assert_eq!(large.page_crc_checks(), 0);
        }
        file.prepare_pairs(PAIR_WINDOWS);
        assert!((0..32).any(|start| probe(file, 2, start)));
        assert!(file.pair_bytes().is_some_and(|bytes| bytes <= 4 << 20));
        assert!(file.page_crc_checks() > 0);
    }

    #[test]
    fn scratch_releases_excess() {
        drop(ReadScratch(Vec::with_capacity(RETAINED_BYTES)));
        assert_eq!(READ_BUFFER.take().capacity(), RETAINED_BYTES);
        drop(ReadScratch(Vec::with_capacity(RETAINED_BYTES + 1)));
        assert_eq!(READ_BUFFER.take().capacity(), 0);
    }

    #[test]
    fn set_walk_joins() {
        // Blocks of 10 bytes; sets within one block, across three, empty, and at the end.
        let stream: Vec<u8> = (0..100u8).collect();
        let ranges = [0..3, 3..3, 3..25, 25..26, 40..40, 60..100u64];
        let mut seen = Vec::new();
        let mut walk = SetWalk {
            ranges: &ranges,
            next: 0,
            window: Vec::new(),
            visit: |bytes: &[u8]| {
                seen.push(bytes.to_vec());
                Ok(())
            },
        };
        for block in [0, 1, 2, 6, 7, 8, 9u64] {
            let at = block as usize * 10;
            walk.block(block * 10, &stream[at..at + 10]).unwrap();
        }
        walk.finish().unwrap();
        let wanted: Vec<Vec<u8>> = (ranges.iter())
            .map(|range| stream[range.start as usize..range.end as usize].to_vec())
            .collect();
        assert_eq!(seen, wanted);
        let mut cut = SetWalk {
            ranges: &ranges[5..],
            next: 0,
            window: Vec::new(),
            visit: |_: &[u8]| Ok(()),
        };
        cut.block(60, &stream[60..70]).unwrap();
        assert!(cut.finish().is_err());
    }

    /// Serves one part and records the bytes of the ranges of every read.
    struct ChainSource {
        bytes: Vec<u8>,
        cost: ReadCost,
        reads: std::sync::Mutex<Vec<Vec<u64>>>,
    }

    impl ReadAt for ChainSource {
        fn size(&self) -> u64 {
            self.bytes.len() as u64
        }
        fn read_cost(&self) -> ReadCost {
            self.cost
        }
        fn prefers_batched_reads(&self, _: u64, _: u64) -> bool {
            true
        }
        fn read_exact_at(&self, offset: u64, buffer: &mut [u8]) -> std::io::Result<()> {
            self.reads.lock().unwrap().push(vec![buffer.len() as u64]);
            self.bytes.read_exact_at(offset, buffer)
        }
        fn read_ranges_at(&self, ranges: &mut [(u64, &mut [u8])]) -> std::io::Result<()> {
            let lengths = ranges.iter().map(|(_, bytes)| bytes.len() as u64);
            self.reads.lock().unwrap().push(lengths.collect());
            for (offset, buffer) in ranges {
                self.bytes.read_exact_at(*offset, buffer)?;
            }
            Ok(())
        }
    }

    /// A part of buckets with these lengths at 64 KiB pages, its table and the bucket bytes.
    fn chain_part(lengths: &[usize]) -> (Vec<u8>, PartTable, Vec<Vec<u8>>) {
        let mut layout = super::super::pages::PartLayout::new(16);
        let mut part = Vec::new();
        let buckets: Vec<Vec<u8>> = (lengths.iter().enumerate())
            .map(|(bucket, &length)| (0..length).map(|at| (bucket * 31 + at) as u8).collect())
            .collect();
        for bucket in &buckets {
            let emit = |bytes: &[u8]| -> Result<(), ()> {
                part.extend_from_slice(bytes);
                Ok(())
            };
            layout.push(bucket, emit).unwrap();
        }
        let emit = |bytes: &[u8]| -> Result<(), ()> {
            part.extend_from_slice(bytes);
            Ok(())
        };
        let table = layout.finish(emit).unwrap();
        (part, table, buckets)
    }

    /// Reads `wanted` buckets of `part` from a source of `cost` that serves `served`, and returns
    /// the lengths of its reads.
    fn read_chain(
        part: &[u8],
        served: &[u8],
        table: &PartTable,
        wanted: &[u32],
        cost: ReadCost,
        mut visit: impl FnMut(usize, &[u8]),
    ) -> Result<Vec<Vec<u64>>, IndexError> {
        let (mut file, _) = network_reads();
        let source = Arc::new(ChainSource {
            bytes: served.to_vec(),
            cost,
            reads: Default::default(),
        });
        file.source = source.clone();
        let crcs = part.chunks(1 << 16).map(crc32fast::hash).collect();
        let check = VerifiedSection::new(16, crcs);
        let (ranges, slots) = SeedFile::bucket_ranges(table, 0, wanted)?;
        let view = Some(BucketView::new(table, &slots));
        let section = 0..part.len() as u64;
        file.read_checked_ranges(&section, &check, &ranges, view, "test", false, |i, b| {
            visit(i, b);
            Ok(())
        })?;
        Ok(std::mem::take(&mut *source.reads.lock().unwrap()))
    }

    #[test]
    fn overlap_chains_split() {
        // Every bucket straddles into the next page, so all requested ranges form one chain of
        // about 10 MiB that must split at the join limit and the batch limit.
        let lengths: Vec<usize> = (0..160).map(|at| (1 << 16) + 1 + at % 3).collect();
        let (part, table, buckets) = chain_part(&lengths);
        let wanted: Vec<u32> = (0..buckets.len() as u32).collect();
        for cost in [ReadCost::Request, ReadCost::Network, ReadCost::Local] {
            let mut seen = 0;
            let reads = read_chain(&part, &part, &table, &wanted, cost, |index, bytes| {
                assert_eq!(bytes, &buckets[index][..]);
                seen += 1;
            })
            .unwrap();
            assert_eq!(seen, buckets.len());
            assert!(reads.iter().map(Vec::len).sum::<usize>() > 2, "{cost:?}");
            for batch in &reads {
                let most = batch.iter().max().copied().unwrap_or(0);
                assert!(most <= cost.join_limit(), "{cost:?} {batch:?}");
                assert!(
                    batch.iter().sum::<u64>() <= IO_BATCH_BYTES as u64,
                    "{cost:?}"
                );
            }
        }
    }

    #[test]
    fn continuation_pages_checked() {
        // Bucket 0 continues into page 1, which starts buckets 1 to 3; bucket 3 spans 3 pages.
        let page = 1usize << 16;
        let (part, table, buckets) = chain_part(&[page + 1, 10, 10, 2 * page]);
        assert_eq!(table.locate(0).unwrap().pages, 0..2 * page as u64);
        for cost in [ReadCost::Request, ReadCost::Local] {
            let read = |part: &[u8], served: &[u8], bucket: u32| {
                let expected = &buckets[bucket as usize];
                read_chain(part, served, &table, &[bucket], cost, |_, bytes| {
                    assert_eq!(bytes, &expected[..]);
                })
            };
            read(&part, &part, 0).unwrap();
            read(&part, &part, 3).unwrap();
            // A start entry of page 1 past its payload fails a read of bucket 0 alone, even when
            // the page checksum agrees, since bucket 0 ends in that page.
            let mut table_damage = part.clone();
            let entry = page + 1;
            table_damage[entry..entry + 2].copy_from_slice(&u16::MAX.to_le_bytes());
            let error = read(&table_damage, &table_damage, 0).unwrap_err();
            assert!(matches!(error, IndexError::Format(_)), "{error:?}");
            // A damaged middle page of bucket 3 fails its checksum.
            let mut byte_damage = part.clone();
            byte_damage[2 * page + 7] ^= 1;
            let error = read(&part, &byte_damage, 3).unwrap_err();
            assert!(matches!(error, IndexError::Checksum(_)), "{error:?}");
        }
    }

    #[derive(Default)]
    struct Reads {
        batches: std::sync::Mutex<Vec<Range<u64>>>,
        hints: std::sync::Mutex<Vec<Range<u64>>>,
        hinted: std::sync::Mutex<Vec<usize>>,
    }

    impl ReadAt for Reads {
        fn size(&self) -> u64 {
            160 << 20
        }
        fn read_cost(&self) -> ReadCost {
            ReadCost::Network
        }
        fn prefers_batched_reads(&self, _: u64, _: u64) -> bool {
            true
        }
        fn will_need(&self, start: u64, length: u64) {
            self.hints.lock().unwrap().push(start..start + length);
        }
        fn read_exact_at(&self, _: u64, _: &mut [u8]) -> std::io::Result<()> {
            panic!("expected batched reads")
        }
        fn read_ranges_at(&self, ranges: &mut [(u64, &mut [u8])]) -> std::io::Result<()> {
            self.hinted
                .lock()
                .unwrap()
                .push(self.hints.lock().unwrap().len());
            for (offset, bytes) in ranges {
                self.batches
                    .lock()
                    .unwrap()
                    .push(*offset..*offset + bytes.len() as u64);
                for (i, page) in bytes.chunks_mut(1 << 16).enumerate() {
                    page.fill((*offset >> 16) as u8 + i as u8);
                }
            }
            Ok(())
        }
    }

    fn network_reads() -> (SeedFile, Arc<Reads>) {
        use crate::test_support::{random_bases, rng, test_shard};

        let directory = tempfile::tempdir().unwrap();
        let data = random_bases(&mut rng(79), 2000);
        let shard = test_shard(directory.path(), &[vec![data]]);
        let mut file = SeedFile::open(shard.seed_file().source.clone()).unwrap();
        let reads = Arc::new(Reads::default());
        file.source = reads.clone();
        (file, reads)
    }

    #[test]
    fn cold_hints_coalesce() {
        let (file, reads) = network_reads();
        let page = 1 << 16;
        let section = page..6 * page;
        let check = VerifiedSection::new(16, vec![0; 5]);
        for index in [0, 2, 4] {
            check.verified.mark_verified(index);
        }
        file.hint_cold(&section, &check, std::iter::once(section.clone()));
        let joined = 2 * page..5 * page;
        assert_eq!(*reads.hints.lock().unwrap(), std::slice::from_ref(&joined));
        reads.hints.lock().unwrap().clear();
        check.verified.mark_verified(1);
        check.verified.mark_verified(3);
        file.hint_cold(&section, &check, std::iter::once(section.clone()));
        assert!(reads.hints.lock().unwrap().is_empty());
    }

    #[test]
    fn verified_pages_reused() {
        let (mut file, reads) = network_reads();
        let page = 1u64 << 16;
        file.cache_pages(16 << 20);
        file.locator_pages = VerifiedSection::new(
            16,
            (0..3)
                .map(|id| crc32fast::hash(&vec![id; page as usize]))
                .collect(),
        );
        let run = |ranges: &[Range<u64>]| {
            file.read_checked_ranges(
                &(0..3 * page),
                &file.locator_pages,
                ranges,
                None,
                "locator",
                false,
                |i, bytes| {
                    assert_eq!(bytes[0], (ranges[i].start / page) as u8);
                    Ok(())
                },
            )
            .unwrap();
            std::mem::take(&mut *reads.batches.lock().unwrap())
        };
        let ranges = [0..page, page..2 * page, 2 * page..3 * page];
        assert!(!run(&ranges[..2]).is_empty());
        assert_eq!(run(&ranges), ranges[2..]);
        assert!(run(&ranges).is_empty());
        let pages = crate::storage::lock(file.pages.as_ref().unwrap()).clone();
        pages.remove(&page);
        assert_eq!(run(&ranges), ranges[1..2]);
        assert!(run(&ranges).is_empty());
        assert!(pages.usage() <= pages.capacity());
    }

    /// Mixed batches advise cold and evicted pages, never a page the cache serves, and read in
    /// order. Locators already prehinted advise only the evicted page.
    #[test]
    fn cached_pages_unadvised() {
        let (mut file, reads) = network_reads();
        let page = 1u64 << 16;
        file.cache_pages(16 << 20);
        file.hint_ahead = Some(NETWORK_AHEAD);
        file.locator_pages = VerifiedSection::new(
            16,
            (0..16)
                .map(|id| crc32fast::hash(&vec![id; page as usize]))
                .collect(),
        );
        let at = |ids: &[u64]| ids.iter().map(|&id| id * page..(id + 1) * page).collect();
        let run = |ids: &[u64], hint: bool| {
            let (ranges, mut seen): (Vec<_>, _) = (at(ids), Vec::new());
            file.read_checked_ranges(
                &(0..16 * page),
                &file.locator_pages,
                &ranges,
                None,
                "locator",
                hint,
                |i, bytes| {
                    seen.push((i, u64::from(bytes[0])));
                    Ok(())
                },
            )
            .unwrap();
            let hints = std::mem::take(&mut *reads.hints.lock().unwrap());
            let batches = std::mem::take(&mut *reads.batches.lock().unwrap());
            (hints, batches, seen)
        };
        run(&[0, 4], true);
        let pages = crate::storage::lock(file.pages.as_ref().unwrap()).clone();
        for (cold, hint, advised) in [(8, true, &[4, 8][..]), (12, false, &[4])] {
            pages.remove(&(4 * page));
            let (hints, batches, seen) = run(&[0, 4, cold], hint);
            assert_eq!((hints, batches), (at(advised), at(&[4, cold])));
            assert_eq!(seen, [(0, 0), (1, 4), (2, cold)]);
        }
    }

    #[test]
    fn network_skips_hints() {
        let (file, reads) = network_reads();
        let page = 1 << 16;
        let section = 0..reads.size();
        let mut crcs = vec![0; (reads.size() / page) as usize];
        let ranges: Vec<_> = (0..160u64)
            .map(|i| {
                let start = i << 20;
                let index = (start / page) as usize;
                crcs[index] = crc32fast::hash(&vec![index as u8; page as usize]);
                start..start + page
            })
            .collect();
        let check = VerifiedSection::new(16, crcs);
        for _ in 0..2 {
            file.read_checked_ranges(&section, &check, &ranges, None, "test", true, |_, _| Ok(()))
                .unwrap();
            assert!(reads.hints.lock().unwrap().is_empty());
            assert_eq!(
                std::mem::take(&mut *reads.hinted.lock().unwrap()),
                [0, 0, 0]
            );
        }
    }

    /// CLI search on CephFS advises each later span once, in order, at most the allowance of file
    /// offsets past its window, at most 4 MiB at a time, cold reads and unmapped repeats alike.
    #[test]
    fn sketch_hints_ahead() {
        let page = 1u64 << 16;
        let spaced: Vec<_> = (0..160u64).map(|i| (i << 20)..(i << 20) + page).collect();
        // Two reads of `ranges`: advice, advice counts before each batch, and the demand.
        let run = |ranges: &[Range<u64>], ahead: Option<u64>, paused: bool, main: bool| {
            let (mut file, reads) = network_reads();
            let mut crcs = vec![0; (reads.size() / page) as usize];
            for range in ranges {
                for at in (range.start..range.end).step_by(page as usize) {
                    let index = (at / page) as usize;
                    let first = (range.start / page) as usize;
                    let value = (first as u8).wrapping_add((index - first) as u8);
                    crcs[index] = crc32fast::hash(&vec![value; page as usize]);
                }
            }
            file.sketch_pages = VerifiedSection::new(16, crcs.clone());
            file.locator_pages = VerifiedSection::new(16, crcs);
            file.hint_ahead = ahead;
            if paused {
                file.page_pause = Some(Arc::new(std::sync::atomic::AtomicUsize::new(1)));
            }
            let check = if main {
                &file.sketch_pages
            } else {
                &file.locator_pages
            };
            let section = 0..reads.size();
            let mut out = Vec::new();
            for _ in 0..2 {
                let mut seen = Vec::new();
                file.read_checked_ranges(
                    &section,
                    check,
                    ranges,
                    None,
                    "test",
                    true,
                    |i, bytes| {
                        seen.push((i, bytes[0]));
                        Ok(())
                    },
                )
                .unwrap();
                let hints = std::mem::take(&mut *reads.hints.lock().unwrap());
                let counts = std::mem::take(&mut *reads.hinted.lock().unwrap());
                let batches = std::mem::take(&mut *reads.batches.lock().unwrap());
                out.push((hints, counts, (batches, seen)));
            }
            out
        };
        let ahead = Some(NETWORK_AHEAD);
        let plain = run(&spaced, None, false, true);
        for main in [true, false] {
            let advised = run(&spaced, ahead, false, main);
            for ((hints, counts, demand), (_, _, plain)) in advised.into_iter().zip(&plain) {
                assert_eq!(counts, [96, 160, 160]);
                assert_eq!(hints, spaced);
                assert_eq!(&demand, plain);
            }
        }
        assert!(
            plain
                .iter()
                .all(|(hints, counts, _)| hints.is_empty() && counts == &[0, 0, 0])
        );
        assert_eq!(run(&spaced, Some(0), false, true)[0].1, [64, 128, 160]);
        assert!(
            run(&spaced, ahead, true, true)
                .iter()
                .all(|run| run.0.is_empty())
        );
        let long = 0..10 << 20;
        let pieces = [0..4 << 20, 4 << 20..8 << 20, 8 << 20..10 << 20];
        let long = std::slice::from_ref(&long);
        assert_eq!(run(long, ahead, false, true)[0].0, pieces);
        // Spans 64 KiB apart join across the network gap; 128 KiB gaps stay separate.
        let close: Vec<_> = (0..16u64)
            .map(|i| i * 2 * page..(i * 2 + 1) * page)
            .collect();
        let joined = 0..31 * page;
        let plain = run(&close, None, false, true);
        for main in [true, false] {
            let (hints, _, (batches, seen)) = &run(&close, ahead, false, main)[0];
            assert_eq!(
                (hints, batches),
                (&vec![joined.clone()], &vec![joined.clone()])
            );
            assert_eq!(
                (&plain[0].2.0, seen),
                (&vec![joined.clone()], &plain[0].2.1)
            );
        }
        let wide: Vec<_> = (0..16u64)
            .map(|i| i * 3 * page..(i * 3 + 1) * page)
            .collect();
        let (hints, _, (batches, _)) = &run(&wide, ahead, false, true)[0];
        assert_eq!((hints, batches), (&wide, &wide));
    }

    #[test]
    fn network_batches_align() {
        let (file, reads) = network_reads();
        let part = (1 << 16)..(9 << 20);
        let crcs = (1..144)
            .map(|id| crc32fast::hash(&vec![id; 1 << 16]))
            .collect();
        let mut check = VerifiedSection::new(16, crcs);
        let ranges: Vec<_> = (1..144u64)
            .filter(|id| *id != 2 && !(64..89).contains(id))
            .map(|i| (i << 16)..((i + 1) << 16))
            .collect();
        let run = |check: &VerifiedSection, ranges: &[Range<u64>]| {
            file.read_checked_ranges(&part, check, ranges, None, "test", true, |i, bytes| {
                assert_eq!(bytes[0], (ranges[i].start >> 16) as u8);
                Ok(())
            })
        };
        // CephFS joins across the 64 KiB network gap without bridging the 1.56 MiB hole.
        run(&check, &ranges).unwrap();
        assert_eq!(
            *reads.batches.lock().unwrap(),
            [part.start..64 << 16, 89 << 16..part.end]
        );
        assert!(reads.hints.lock().unwrap().is_empty());
        file.reset_crc_checks();
        run(&check, &ranges).unwrap();
        assert_eq!(file.page_crc_checks(), 0);
        assert!(reads.hints.lock().unwrap().is_empty());
        let mixed = VerifiedSection::new(16, check.crcs.clone());
        mixed.verified.mark_verified(1);
        let span = part.start..4 << 16;
        run(&mixed, std::slice::from_ref(&span)).unwrap();
        assert!(reads.hints.lock().unwrap().is_empty());
        check.crcs[1] ^= 1;
        let cold = (2 << 16)..(3 << 16);
        let cold = std::slice::from_ref(&cold);
        assert!(run(&check, cold).is_err());
        assert!(!check.verified.is_verified(1));
        check.crcs[1] ^= 1;
        run(&check, cold).unwrap();
        assert!(check.verified.is_verified(1));
        let (file, reads) = network_reads();
        let sparse: Vec<_> = ranges
            .iter()
            .filter(|r| r.start >> 16 & 1 == 1)
            .cloned()
            .collect();
        file.warm_limit.set(part.end).unwrap();
        for ranges in [&sparse[..], &ranges[..]] {
            let check = VerifiedSection::new(16, check.crcs.clone());
            file.read_checked_ranges(&part, &check, ranges, None, "test", false, |_, _| Ok(()))
                .unwrap();
            let batches = std::mem::take(&mut *reads.batches.lock().unwrap());
            assert_eq!(batches, [part.start..64 << 16, 89 << 16..part.end]);
        }
    }

    #[test]
    fn sketch_skips_warming() {
        use crate::search::{SearchStage, Searcher};
        use crate::test_support::{random_bases, rng, search_config, test_shard};

        let directory = tempfile::tempdir().unwrap();
        let data = random_bases(&mut rng(41), 20_000);
        let mut shard = test_shard(directory.path(), &[vec![data.clone()]]);
        shard.network_seeds();
        let file = shard.seed_file();
        file.warm_limit.set(file.source.size()).unwrap();
        let searcher = Searcher::new(&shard).unwrap();
        let queries = [(data.as_slice(), false); 2];
        let mut config = search_config(1);
        for stage in [SearchStage::Sketch, SearchStage::Locate] {
            config.last_stage = stage;
            let batch = searcher.prepare_batch(&queries, &config, 64 << 20);
            assert!(batch.iter().all(Option::is_some));
            assert_eq!(file.warmed[0].get().is_some(), stage == SearchStage::Locate);
        }
    }

    #[test]
    fn locator_warming_limits() {
        use crate::test_support::{random_bases, rng, test_shard};

        let directory = tempfile::tempdir().unwrap();
        let data = random_bases(&mut rng(79), 200_000);
        let shard = test_shard(directory.path(), &[vec![data]]);
        let local = shard.seed_file();
        let bytes = local.source.size();
        let open = |limit| {
            let file = SeedFile::open(Arc::new(NetworkFile(
                local.source.clone(),
                ReadCost::Network,
            )))
            .unwrap();
            file.warm_limit.set(limit).unwrap();
            file
        };
        let held: Vec<_> = (0..1 << local.bucket_bits)
            .map(|bucket| {
                (
                    0,
                    StoredSeed {
                        bucket,
                        place: 0,
                        color_set: ColorSetId(0),
                        overflow: false,
                    },
                )
            })
            .collect();
        let small = open(bytes - 1);
        small.prepare_locators(&held);
        small.prepare_locators(&held);
        assert!(small.warmed[0].get().is_none());
        let file = open(bytes);
        let table = file.locators.as_ref().unwrap();
        let threshold = held
            .iter()
            .position(|(_, seed)| {
                table.locate(seed.bucket as usize).is_some_and(|slot| {
                    (slot.pages.end >> file.locator_pages.page_bits) * 4
                        >= table.page_count() as u64 * 3
                })
            })
            .unwrap();
        let below = open(bytes);
        below.prepare_locators(&held[..threshold]);
        assert!(below.warmed[0].get().is_none());
        file.prepare_locators(&held[..=threshold]);
        assert!(file.warmed[0].get().is_some());
        let pages = file.locator_pages.crcs.len();
        assert!(pages > 0);
        assert_eq!(file.page_crc_checks(), pages as u64);
        file.prepare_locators(&held);
        file.read_locator_buckets(&[0], |_, _| Ok(())).unwrap();
        assert_eq!(file.page_crc_checks(), pages as u64);
        let file = open(bytes);
        let threshold = (pages as u64 * 3).div_ceil(4);
        file.cold_locators.store(threshold, Ordering::Relaxed);
        for overflow in [false, true, false, true] {
            file.finish_locators(overflow);
            assert!(file.warmed.iter().all(|tier| tier.get().is_none()));
        }
        file.finish_locators(false);
        assert!(file.warmed[0].get().is_some());
        let file = open(bytes);
        file.locator_calls.store(4, Ordering::Relaxed);
        file.cold_locators
            .store(threshold.saturating_sub(1), Ordering::Relaxed);
        file.finish_locators(false);
        assert!(file.warmed[0].get().is_none());
        file.read_locator_buckets(&[0], |_, _| Ok(())).unwrap();
        assert!(file.warmed[0].get().is_some());
        assert_eq!(file.page_crc_checks(), pages as u64);
    }

    #[test]
    fn lazy_colors_match() {
        use crate::test_support::{random_bases, rng, test_shard};

        let directory = tempfile::tempdir().unwrap();
        let mut random = rng(33);
        let mut entries = vec![Vec::new(); 18];
        for index in 1..entries.len() {
            let shared = random_bases(&mut random, 600);
            entries[0].push(shared.clone());
            entries[index].push(shared);
        }
        let shard = test_shard(directory.path(), &entries);
        let local = shard.seed_file();
        let open = || {
            SeedFile::open(Arc::new(NetworkFile(
                local.source.clone(),
                ReadCost::Network,
            )))
            .unwrap()
        };
        let ids = (18..34)
            .map(ColorSetId)
            .chain([ColorSetId(0), ColorSetId(18)]);
        let expected = local.read_color_sets(ids.clone()).unwrap();
        let ram = Arc::new(crate::storage::MappedFile::read_from(local.source.as_ref()).unwrap());
        let mut mapped = SeedFile::open(ram).unwrap();
        mapped.index_colors(0);
        assert!(mapped.mapped_offsets.is_none());
        mapped.index_colors(u64::MAX);
        assert!(matches!(
            mapped.mapped_offsets,
            Some(ColorOffsetTable::U32(_))
        ));
        for _ in 0..2 {
            let read = mapped.read_color_sets(ids.clone()).unwrap();
            assert_eq!(read.ids, expected.ids);
            assert_eq!(read.starts, expected.starts);
            assert_eq!(read.entries, expected.entries);
        }
        assert!(mapped.pinned_colors.get().is_none());
        let file = open();
        for _ in 0..63 {
            assert!(file.hot_colors(1).is_none());
        }
        assert!(file.pinned_colors.get().is_none());
        file.read_color_sets([ColorSetId(18)]).unwrap();
        assert!(matches!(file.pinned_colors.get(), Some(Some(_))));
        let remote = SeedFile::open(Arc::new(NetworkFile(
            local.source.clone(),
            ReadCost::Request,
        )))
        .unwrap();
        let cold = open();
        // A sparse 16-set batch must not pin the whole section; 64 reads meets the minimum floor.
        assert!(cold.hot_colors(16).is_none());
        assert!(cold.hot_colors(48).is_some());
        assert!(remote.hot_colors(2048).is_none());
        for source in [&file, &cold, &remote] {
            let read = source.read_color_sets(ids.clone()).unwrap();
            if source.color_cost() == ReadCost::Network {
                assert!(matches!(source.pinned_colors.get(), Some(Some(_))));
            } else {
                assert!(source.pinned_colors.get().is_none());
            }
            assert_eq!(read.ids, expected.ids);
            assert_eq!(read.starts, expected.starts);
            assert_eq!(read.entries, expected.entries);
        }
        assert!(local.pinned_colors.get().is_none());
    }

    /// A color offset directory whose page checksums hold but whose bases disagree with the
    /// stream fails alike when all offsets are decoded at once and when one block is read.
    #[test]
    fn offsets_fail_alike() {
        use crate::test_support::{random_bases, rng, test_shard};

        let directory = tempfile::tempdir().unwrap();
        let mut random = rng(36);
        let mut entries = vec![Vec::new(); 18];
        for index in 1..entries.len() {
            let shared = random_bases(&mut random, 600);
            entries[0].push(shared.clone());
            entries[index].push(shared);
        }
        let shard = test_shard(directory.path(), &entries);
        let local = shard.seed_file();
        let mut bytes = vec![0; local.source.size() as usize];
        local.source.read_exact_at(0, &mut bytes).unwrap();
        let section = local.sections[3].start as usize..local.sections[3].end as usize;
        let total = local.color_blocks.bytes();
        let ids: Vec<ColorSetId> = (18..34).map(ColorSetId).collect();
        // Opens `bytes` with page checksums of their offsets section, so only structure fails.
        let views = |bytes: Vec<u8>| {
            let mut file = SeedFile::open(Arc::new(bytes.clone())).unwrap();
            let bits = file.offsets_pages.page_bits;
            let offsets = &bytes[section.clone()];
            let crcs = offsets.chunks(1 << bits).map(crc32fast::hash).collect();
            file.offsets_pages = VerifiedSection::new(bits, crcs);
            let eager = file.decode_offsets(offsets, total as usize).map(|_| ());
            let lazy = file.read_color_sets(ids.iter().copied()).map(|_| ());
            (
                eager.map_err(|e| e.to_string()),
                lazy.map_err(|e| e.to_string()),
            )
        };
        assert_eq!(views(bytes.clone()), (Ok(()), Ok(())));
        // The sentinel base short of or past the stream, and a first base past zero.
        for (at, value) in [(16, total - 1), (16, total + 1), (0, 1)] {
            let mut changed = bytes.clone();
            let place = section.start + at;
            changed[place..place + 8].copy_from_slice(&value.to_le_bytes());
            let (eager, lazy) = views(changed);
            assert!(
                eager.is_err() && eager == lazy,
                "{at} {value}: {eager:?} {lazy:?}"
            );
        }
    }

    #[test]
    fn overflow_probes_agree() {
        let mut filters = [0, 1, 17, 127, 4097, 8192, 0].map(OverflowFilter::new);
        for (index, filter) in filters.iter_mut().enumerate() {
            for key in (0..4096u64).step_by(7).skip(index).take(index * 16) {
                filter.insert(key.wrapping_mul(0x517c_c1b7_2722_0a95));
            }
        }
        for count in 0..=filters.len() {
            let filters = &filters[..count];
            let group = AnyOverflow::new(filters.iter());
            for raw in [0, 1, u64::MAX, 1 << 63]
                .into_iter()
                .chain((0..4096u64).map(|key| key.wrapping_mul(0x517c_c1b7_2722_0a95)))
            {
                let mut expected = false;
                for filter in filters {
                    let scalar = filter
                        .probe(raw)
                        .is_some_and(|probe| test_block(probe.block, bloom_bits(probe.low)));
                    assert_eq!(filter.may_hold(raw), scalar);
                    assert_eq!(filter.allows(filter.prefetch(raw)), scalar);
                    expected |= scalar;
                }
                let (mixed, low) = bloom_mix(raw);
                let held = group
                    .blocks()
                    .iter()
                    .any(|blocks| test_block(bloom_block(blocks, mixed), bloom_bits(low)));
                assert_eq!(held, expected);
            }
        }
    }

    /// The encoding of `members` in a shard of `entries` entries, checked to decode back. Both
    /// sides start after other bytes, which stay.
    fn encoded(members: &[u32], entries: u32) -> Vec<u8> {
        let mut bytes = vec![7];
        encode_color_set(members, entries, &mut bytes);
        let mut decoded = vec![9];
        decode_color_set(&bytes[1..], u64::from(entries), &mut decoded).unwrap();
        assert_eq!((bytes[0], decoded[0]), (7, 9));
        assert_eq!(decoded[1..], *members);
        bytes.split_off(1)
    }

    /// The lengths counted in one pass are those of the encodings, for sets of every density,
    /// with long runs, gaps of several bytes and spans on both sides of each limit.
    #[test]
    fn counted_lengths_match() {
        let mut state = 0x9e37_79b9_7f4a_7c15u64;
        let mut next = |bound: u64| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state % bound
        };
        for round in 0..4_000u64 {
            let (runs, gaps) = ([1, 3, 40, 400][round as usize % 4], [1, 9, 300, 20_000]);
            let mut members = Vec::new();
            let mut at = next(3) as u32 * 200;
            for _ in 0..next(60) {
                let run = 1 + next(runs) as u32;
                members.extend(at..at + run);
                let gap = gaps[next(1 + round / 4 % 4) as usize];
                at += run + 1 + next(gap) as u32;
            }
            let measured =
                |list: fn(&[u32], &mut Sink<'_>) -> usize| list(&members, &mut Sink::Measure(0));
            assert_eq!(
                list_bytes(&members),
                (measured(gap_list), measured(run_list))
            );
            for limit in SPAN_GAPS {
                let spans = span_list(&members, limit, &mut Sink::Measure(0));
                assert_eq!(span_bytes(&members, limit), spans, "{limit} {members:?}");
            }
        }
    }

    /// The 0.11 encoding length: the count and gaps, or a bitmap when strictly shorter.
    fn plain_length(members: &[u32], entries: u32) -> usize {
        let mut gaps = varint_len(members.len() as u64);
        let mut next = 0;
        for &member in members {
            gaps += varint_len(u64::from(member - next));
            next = member + 1;
        }
        gaps.min(1 + entries.div_ceil(8) as usize)
    }

    /// A later encoding replaces an earlier one only when it is strictly shorter, so a tie
    /// between gaps and bitmap keeps the gaps.
    #[test]
    fn ties_keep_first() {
        let gaps = encoded(&[0, 2], 16);
        assert_eq!((gaps[0], gaps.len()), (3, 3));
        let bitmap = encoded(&[0, 2, 4], 16);
        assert_eq!((bitmap[0], bitmap.len()), (0, 3));
        let run = encoded(&(10..300).collect::<Vec<_>>(), 1_000);
        assert_eq!(run, [1, 1, 10, 0xa1, 0x02]);
        // One cluster without six of its members takes a span and its absent offsets.
        let mut cluster: Vec<u32> = (512..768).collect();
        cluster.retain(|member| ![530, 531, 600, 650, 700, 720].contains(member));
        let span = encoded(&cluster, 100_000);
        assert_eq!((span[0], span.len()), (2, 13), "{span:?}");
    }

    /// Dense sets read back ascending across byte and word ends, up to the last entry in a
    /// partial last byte and word (130 entries) or a full last byte in a partial word (1,000).
    #[test]
    fn dense_sets_ascending() {
        for entries in [64, 130, 1_000] {
            let members: Vec<u32> = (0..entries).filter(|member| member % 3 != 1).collect();
            assert_eq!(members.last(), Some(&(entries - 1)));
            assert_eq!(encoded(&members, entries)[0], 0);
        }
    }

    /// Dense sets of a wrong length, with a bit past the last entry, or of fewer than two members
    /// are rejected.
    #[test]
    fn dense_damage_rejected() {
        assert!(decode_color_set(&[0], 0, &mut Vec::new()).is_none());
        assert!(decode_color_set(&[1, 0], 100, &mut Vec::new()).is_none());
        let members: Vec<u32> = (0..100).filter(|member| member % 3 != 1).collect();
        let bitmap = encoded(&members, 100);
        assert_eq!((bitmap[0], bitmap.len()), (0, 14));
        let rejected = |bytes: &[u8]| decode_color_set(bytes, 100, &mut Vec::new()).is_none();
        assert!(rejected(&bitmap[..13]));
        assert!(rejected(&[&bitmap[..], &[0]].concat()));
        // Entry 100 would be bit 4 of the last byte, which holds entries 96 to 99.
        let mut past = bitmap.clone();
        past[13] |= 1 << 4;
        assert!(rejected(&past));
        let mut few = vec![0u8; 14];
        assert!(rejected(&few));
        few[3] = 1;
        assert!(rejected(&few));
        few[5] = 4;
        let mut two = Vec::new();
        decode_color_set(&few, 100, &mut two).unwrap();
        assert_eq!(two, [16, 34]);
    }

    /// Runs and spans past the last entry, spans too short for their mode, offsets outside their
    /// span, stray bits, cut or longer bytes, and sets of one member are rejected.
    #[test]
    fn runs_spans_damage() {
        let rejected = |bytes: &[u8]| decode_color_set(bytes, 100, &mut Vec::new()).is_none();
        let accepted = |bytes: &[u8]| {
            let mut out = Vec::new();
            decode_color_set(bytes, 100, &mut out).map(|()| out)
        };
        assert_eq!(accepted(&[1, 1, 98, 1]), Some(vec![98, 99]));
        assert!(rejected(&[1, 1, 99, 1]));
        assert!(rejected(&[1, 1, 5, 0]));
        assert!(rejected(&[1, 2, 5, 0, 0]));
        assert!(rejected(&[1, 1, 5]));
        // Spans: whole, sparse, complement and bitmap, each from entry 10 over 6 entries.
        let span = |mode: u8, payload: &[u8]| [&[2, 1, 10, (5 << 2) | mode][..], payload].concat();
        assert_eq!(accepted(&span(0, &[])), Some((10..16).collect()));
        assert_eq!(accepted(&span(1, &[1, 2])), Some(vec![10, 13, 15]));
        assert_eq!(accepted(&span(2, &[1, 0, 2])), Some(vec![10, 12, 13, 15]));
        assert_eq!(accepted(&span(3, &[0b1001])), Some(vec![10, 11, 14, 15]));
        assert!(rejected(&span(1, &[1, 4])));
        assert!(rejected(&span(1, &[5, 0, 0, 0, 0, 0])));
        assert!(rejected(&span(2, &[4, 0, 0, 0, 0, 0])));
        assert!(rejected(&span(2, &[0, 4])));
        assert!(rejected(&span(3, &[0b1_0000])));
        assert!(rejected(&span(3, &[])));
        assert!(rejected(&[&span(0, &[])[..], &[0]].concat()));
        assert!(rejected(&[2, 1, 10, 1 << 2 | 1, 0]));
        assert!(rejected(&[2, 1, 95, 5 << 2]));
        assert!(rejected(&[2, 1, 10, 0]));
        assert!(rejected(&[3, 5]));
    }

    /// Every encoding decodes back exactly, for sparse, dense, clustered and random sets, also
    /// at the first and last entries.
    #[test]
    fn color_sets_exact() {
        use rand::RngExt;
        let mut random = crate::test_support::rng(0xc0105);
        for entries in [2u32, 3, 9, 100, 1_000, 70_000] {
            let mut sets: Vec<Vec<u32>> = vec![
                vec![0, entries - 1],
                (0..entries).collect(),
                (0..entries).step_by(2).chain([entries - 1]).collect(),
            ];
            for _ in 0..300 {
                let density = [0.001, 0.01, 0.2, 0.6, 0.97][random.random_range(0..5)];
                let start = random.random_range(0..entries);
                let end = random.random_range(start..=entries);
                let mut set: Vec<u32> = (start..end)
                    .filter(|_| random.random_bool(density))
                    .collect();
                if random.random_bool(0.3) {
                    set.extend((0..entries).filter(|_| random.random_bool(0.001)));
                }
                set.sort_unstable();
                set.dedup();
                sets.push(set);
            }
            for set in sets.iter_mut() {
                set.sort_unstable();
                set.dedup();
                if set.len() >= 2 {
                    encoded(set, entries);
                }
            }
        }
    }

    /// On similarity ordered clusters the encodings take a small part of the 0.11 bytes, and on
    /// diverse sets they never take more.
    #[test]
    fn clonal_sets_shrink() {
        use rand::RngExt;
        let mut random = crate::test_support::rng(0xc0106);
        let (clusters, size) = (16u32, 256u32);
        let entries = clusters * size;
        let (mut plain, mut adaptive) = (0usize, 0usize);
        for _ in 0..4_000 {
            let first = random.random_range(0..clusters);
            let (span, present) = match random.random_range(0..10) {
                0..6 => (1, 0.97),
                6..8 => (random.random_range(2..4).min(clusters - first), 0.95),
                _ => (1, 0.5),
            };
            let set: Vec<u32> = (first * size..(first + span) * size)
                .filter(|_| random.random_bool(present))
                .collect();
            if set.len() >= 2 {
                plain += plain_length(&set, entries);
                adaptive += encoded(&set, entries).len();
            }
        }
        let ratio = plain as f64 / adaptive as f64;
        eprintln!("clonal color sets: {plain} -> {adaptive} bytes, {ratio:.2}x");
        assert!(ratio >= 4.0, "{ratio:.2}x");
        let (mut plain, mut adaptive) = (0usize, 0usize);
        for _ in 0..4_000 {
            let mut set: Vec<u32> = (0..random.random_range(2..40))
                .map(|_| random.random_range(0..100_000))
                .collect();
            set.sort_unstable();
            set.dedup();
            if set.len() >= 2 {
                plain += plain_length(&set, 100_000);
                adaptive += encoded(&set, 100_000).len();
            }
        }
        eprintln!("diverse color sets: {plain} -> {adaptive} bytes");
        assert!(adaptive <= plain, "{plain} -> {adaptive}");
    }
}
