//! The posting table of a seeds file: counting the lists of seeds while a shard is written,
//! ranking them by content, and storing them in zstd blocks of whole postings.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::IndexError;
use super::buckets::{NO_POSTING, Posting, decode_joined, posting_end};
use hashbrown::HashTable;
use rayon::prelude::*;
use std::cell::RefCell;
use std::hash::BuildHasher;
use std::ops::Range;

/// Logical bytes of a block of postings; a longer posting fills a block of its own.
pub(crate) const SET_BLOCK: usize = 16 << 10;
/// Minimum bytes of a posting that enters the table even when it occurs once: next to similar
/// ones in content order it compresses far better than among the seeds of its bucket.
pub(crate) const LARGE_POSTING: usize = 64;
/// Maximum queued blocks and total bytes per parallel zstd compression batch.
const PACK_BATCH: usize = 64;
const PACK_BYTES: usize = 4 << 20;
/// Bytes that the posting counters of a shard take at most. Postings first seen past it stay in
/// their buckets, so the bytes of a shard depend on it: it never follows the RAM of the host.
pub(crate) const COUNT_BUDGET: usize = 384 << 20;
/// Bytes that single-use postings take on top of it, so that they never displace repeated ones.
pub(crate) const LONE_BUDGET: usize = 512 << 20;
/// Minimum and maximum bytes of the split-block Bloom gate in [`SetTable`].
const BLOOM_MIN_BYTES: usize = 4 << 10;
const BLOOM_MAX_BYTES: usize = 4 << 20;
/// Bytes of one directory row: the first posting id and the logical bytes of a block (u32
/// each), then its stored end (u64).
pub(crate) const ROW_BYTES: usize = 16;
/// The zstd level of posting blocks: denser levels save little more and take far longer.
const BLOCK_LEVEL: i32 = 6;
/// Ids per entry of the index from ids to blocks: the block found there is the one of the id
/// or lies a few blocks before it.
const INDEX_SHIFT: u32 = 6;

thread_local! {
    static INFLATER: RefCell<Option<zstd::bulk::Decompressor<'static>>> = const {
        RefCell::new(None)
    };
    static POSTING_SCRATCH: RefCell<Vec<u32>> = const { RefCell::new(Vec::new()) };
}

#[cfg(test)]
thread_local! {
    /// Postings that this thread decoded, for tests.
    pub(crate) static DECODES: std::cell::Cell<u64> = const { std::cell::Cell::new(0) };
}

/// 64-bit content hash of an encoded posting slice.
#[inline]
pub(crate) fn hash_posting(bytes: &[u8]) -> u64 {
    foldhash::fast::FixedState::default().hash_one(bytes)
}

/// The upper half of `hash_posting`, which a counter keeps for each of its postings.
#[inline]
pub(crate) fn half_hash(posting: &[u8]) -> u32 {
    (hash_posting(posting) >> 32) as u32
}

/// A table hash of 64 bits from a kept half: tables take their slots and their tags of it from
/// opposite ends.
#[inline]
fn whole_hash(half: u32) -> u64 {
    u64::from(half) << 32 | u64::from(half)
}

/// Whether a posting occurring `count` times belongs in Section 9: one that repeats often enough
/// to pay for its id, or a large one.
pub(crate) fn admits(count: u32, posting: &[u8]) -> bool {
    count >= 3 || (count == 2 && posting.len() >= 6) || posting.len() >= LARGE_POSTING
}

/// The capacity of a vector of `length` items in `capacity` once `more` are pushed: double, or
/// a quarter more past `STEADY` items.
fn grown(length: usize, capacity: usize, more: usize) -> usize {
    const STEADY: usize = 32 << 20;
    match length + more <= capacity {
        true => capacity,
        false if capacity >= STEADY => (capacity + capacity / 4).max(length + more),
        false => (2 * capacity).max(length + more).max(8),
    }
}

/// One distinct posting of a counter: where its bytes lie in the arena and how often it occurs.
#[derive(Clone, Copy, Debug)]
struct Slot {
    start: u64,
    length: u32,
    count: u32,
}

/// Distinct postings, in the order first seen, and how often each occurs.
#[derive(Debug)]
pub(crate) struct SetCounter {
    arena: Vec<u8>,
    slots: Vec<Slot>,
    /// Half of the hash of each posting, so that neither growth nor a merge hashes it again.
    hashes: Vec<u32>,
    index: HashTable<u32>,
    /// Optional 64-bit hash pre-filter for count-1 postings not admitted on first sight.
    seen: Option<HashTable<u64>>,
    /// Bytes past which new postings are not counted, beside those of single-use ones.
    budget: usize,
    /// Bytes that single-use postings take and may take. A counter without room for them counts
    /// them like others, for one that it merges into to decide.
    lone: usize,
    lone_budget: usize,
}

impl SetCounter {
    pub(crate) fn new(budget: usize) -> Self {
        Self {
            arena: Vec::new(),
            slots: Vec::new(),
            hashes: Vec::new(),
            index: HashTable::new(),
            seen: None,
            budget,
            lone: 0,
            lone_budget: 0,
        }
    }

    /// This counter with `budget` bytes of its own for single-use postings.
    pub(crate) fn with_lone(self, budget: usize) -> Self {
        Self {
            lone_budget: budget,
            ..self
        }
    }

    /// Counter with a compact 64-bit `seen_once` pre-filter so single-use postings occupy 8-byte
    /// hashes instead of arena bytes and slots until a second occurrence promotes them.
    pub(crate) fn with_seen(budget: usize) -> Self {
        Self {
            seen: Some(HashTable::new()),
            ..Self::new(budget)
        }
    }

    /// Bytes that the counter allocated within its budget: its arena, slots, hashes, index and
    /// optional pre-filter.
    pub(crate) fn held_bytes(&self) -> usize {
        let slots = self.slots.capacity() * size_of::<Slot>();
        let hashes = self.hashes.capacity() * size_of::<u32>();
        let seen = self.seen.as_ref().map_or(0, HashTable::allocation_size);
        self.arena.capacity() + slots + hashes + self.index.allocation_size() + seen
    }

    /// Whether a new posting of `bytes` keeps the counter within its budget, with each of its
    /// allocations grown as the push grows it.
    fn fits(&self, bytes: usize) -> bool {
        let arena = grown(self.arena.len(), self.arena.capacity(), bytes);
        let slots = grown(self.slots.len(), self.slots.capacity(), 1) * size_of::<Slot>();
        let hashes = grown(self.hashes.len(), self.hashes.capacity(), 1) * size_of::<u32>();
        let index = match self.index.len() < self.index.capacity() {
            true => self.index.allocation_size(),
            false => (2 * self.index.allocation_size()).max(64),
        };
        let seen = self.seen.as_ref().map_or(0, HashTable::allocation_size);
        arena + slots + hashes + index + seen <= self.budget.saturating_add(self.lone)
    }

    fn bytes(&self, slot: &Slot) -> &[u8] {
        &self.arena[slot.start as usize..][..slot.length as usize]
    }

    /// Counts `posting` `count` more times; a new posting only while the counter holds fewer
    /// bytes than its budgets and fewer postings than ids exist.
    pub(crate) fn add(&mut self, posting: &[u8], count: u32) {
        self.add_known(posting, count, false);
    }

    /// [`SetCounter::add`], where `known` says that the posting was added before, so that one
    /// refused as single-use enters as a repeated one.
    pub(crate) fn add_known(&mut self, posting: &[u8], count: u32, known: bool) {
        self.add_hashed(posting, half_hash(posting), (count, known));
    }

    /// The place of a posting whose `half_hash` is `half`, which it keeps while the counter grows.
    pub(crate) fn place(&self, posting: &[u8], half: u32) -> Option<u32> {
        let same = |&slot: &u32| {
            self.hashes[slot as usize] == half && self.bytes(&self.slots[slot as usize]) == posting
        };
        self.index.find(whole_hash(half), same).copied()
    }

    /// Counts the posting at `place` `count` more times.
    pub(crate) fn raise(&mut self, place: u32, count: u32) {
        let slot = &mut self.slots[place as usize];
        if slot.count == 1 && self.lone_budget > 0 {
            self.lone -= slot.length as usize + size_of::<Slot>() + size_of::<u32>();
        }
        slot.count = slot.count.saturating_add(count);
    }

    /// [`SetCounter::add_known`] for a posting whose `half_hash` is `half`.
    pub(crate) fn add_hashed(&mut self, posting: &[u8], half: u32, (count, known): (u32, bool)) {
        match self.place(posting, half) {
            Some(place) => self.raise(place, count),
            None => self.add_new(posting, half, (count, known)),
        }
    }

    /// [`SetCounter::add_hashed`] for a posting that the counter does not hold.
    fn add_new(&mut self, posting: &[u8], half: u32, (count, known): (u32, bool)) {
        let taken = posting.len() + size_of::<Slot>() + size_of::<u32>();
        let mut effective = count + u32::from(known);
        let roomy = self.lone.saturating_add(taken) <= self.lone_budget;
        if let Some(seen) = self.seen.as_mut()
            && effective == 1
            && !(admits(1, posting) && (roomy || self.lone_budget == 0))
        {
            let hash = hash_posting(posting);
            if let Ok(entry) = seen.find_entry(hash, |&h| h == hash) {
                entry.remove();
                effective = 2;
            } else {
                // Cap `seen` at half the budget so single-use hashes cannot starve repeated sets.
                let next_seen = match seen.len() < seen.capacity() {
                    true => seen.allocation_size(),
                    false => (2 * seen.allocation_size()).max(64),
                };
                let base = self.arena.capacity()
                    + self.slots.capacity() * size_of::<Slot>()
                    + self.hashes.capacity() * size_of::<u32>()
                    + self.index.allocation_size();
                let budget = self.budget.saturating_add(self.lone);
                if next_seen <= self.budget / 2 && base + next_seen <= budget {
                    seen.insert_unique(hash, hash, |&h| h);
                }
                return;
            }
        }
        let lone = match effective == 1 && self.lone_budget > 0 {
            true if !roomy => return,
            true => taken,
            false => 0,
        };
        self.lone += lone;
        if !self.fits(posting.len()) || self.slots.len() >= NO_POSTING as usize - 1 {
            self.lone -= lone;
            return;
        }
        let room = grown(self.arena.len(), self.arena.capacity(), posting.len());
        self.arena.reserve_exact(room - self.arena.len());
        let room = grown(self.slots.len(), self.slots.capacity(), 1);
        self.slots.reserve_exact(room - self.slots.len());
        let room = grown(self.hashes.len(), self.hashes.capacity(), 1);
        self.hashes.reserve_exact(room - self.hashes.len());
        let slot = self.slots.len() as u32;
        self.slots.push(Slot {
            start: self.arena.len() as u64,
            length: posting.len() as u32,
            count: effective,
        });
        self.arena.extend_from_slice(posting);
        self.hashes.push(half);
        let hashes = &self.hashes;
        let rehash = |&slot: &u32| whole_hash(hashes[slot as usize]);
        self.index.insert_unique(whole_hash(half), slot, rehash);
    }

    /// Adds the counts of `other`, its postings in the order it first saw them, so that merging
    /// the counters of parts in one order gives the same table every time.
    pub(crate) fn merge(&mut self, other: &SetCounter) {
        // Finding a posting misses the cache a few times, so all threads do that. `other` holds
        // each only once, so what is not found now is not added before its turn either.
        let slots = other.slots.par_iter().zip(&other.hashes);
        let places: Vec<Option<u32>> = (slots.with_min_len(512))
            .map(|(slot, &half)| self.place(other.bytes(slot), half))
            .collect();
        for ((slot, &half), place) in other.slots.iter().zip(&other.hashes).zip(places) {
            match place {
                Some(place) => self.raise(place, slot.count),
                None => self.add_new(other.bytes(slot), half, (slot.count, false)),
            }
        }
    }

    /// The table of postings admitted by `admits`, in ascending byte order. Drops the counting
    /// index and rejected postings first and compacts in place without holding two arenas.
    pub(crate) fn finish(self) -> SetTable {
        let Self {
            mut arena,
            mut slots,
            hashes,
            index,
            seen,
            ..
        } = self;
        drop((hashes, index));
        drop(seen);
        slots.retain(|slot| {
            let bytes = &arena[slot.start as usize..][..slot.length as usize];
            admits(slot.count, bytes)
        });
        // Slots ascend by start, so each kept posting moves down to its new start.
        let mut end = 0usize;
        for slot in &mut slots {
            let (start, length) = (slot.start as usize, slot.length as usize);
            arena.copy_within(start..start + length, end);
            slot.start = end as u64;
            end += length;
        }
        arena.truncate(end);
        arena.shrink_to_fit();
        slots.shrink_to_fit();
        let bytes = |slot: &Slot| &arena[slot.start as usize..][..slot.length as usize];
        // All kept postings are distinct, so parallel unstable sort is strictly deterministic.
        slots.par_sort_unstable_by(|a, b| bytes(a).cmp(bytes(b)));
        let hashes: Vec<u64> = slots
            .par_iter()
            .map(|slot| hash_posting(bytes(slot)))
            .collect();
        let mut bloom = SetBloom::with_capacity(slots.len());
        let mut index = HashTable::with_capacity(slots.len());
        for (id, &hash) in hashes.iter().enumerate() {
            bloom.insert(hash);
            index.insert_unique(hash, id as u32, |&id| hashes[id as usize]);
        }
        SetTable {
            arena,
            slots,
            index,
            bloom,
        }
    }
}

/// Cache-line split-block Bloom filter (up to 4 MiB) gating Pass-2 posting lookups in L3.
#[derive(Clone, Debug, Default)]
struct SetBloom {
    blocks: Vec<[u64; 8]>,
    mask: usize,
}

impl SetBloom {
    fn with_capacity(count: usize) -> Self {
        if count == 0 {
            return Self::default();
        }
        let blocks = count
            .div_ceil(32)
            .next_power_of_two()
            .clamp(BLOOM_MIN_BYTES / 64, BLOOM_MAX_BYTES / 64);
        Self {
            blocks: vec![[0u64; 8]; blocks],
            mask: blocks - 1,
        }
    }

    #[inline]
    fn bits(hash: u64) -> [u64; 4] {
        let mix = hash.wrapping_mul(0x9e37_79b9_7f4a_7c15);
        [
            1u64 << (hash & 63),
            1u64 << ((hash >> 16) & 63),
            1u64 << ((hash >> 32) & 63),
            1u64 << ((mix >> 48) & 63),
        ]
    }

    #[inline]
    fn insert(&mut self, hash: u64) {
        let block = &mut self.blocks[(hash as usize) & self.mask];
        let lane = ((hash >> 48) as usize) & 4;
        let [b0, b1, b2, b3] = Self::bits(hash);
        block[lane] |= b0;
        block[lane + 1] |= b1;
        block[lane + 2] |= b2;
        block[lane + 3] |= b3;
    }

    #[inline]
    fn may_contain(&self, hash: u64) -> bool {
        if self.blocks.is_empty() {
            return false;
        }
        let block = &self.blocks[(hash as usize) & self.mask];
        let lane = ((hash >> 48) as usize) & 4;
        let [b0, b1, b2, b3] = Self::bits(hash);
        (block[lane] & b0) != 0
            && (block[lane + 1] & b1) != 0
            && (block[lane + 2] & b2) != 0
            && (block[lane + 3] & b3) != 0
    }
}

/// The postings of a table in id order, and their ids by content.
#[derive(Debug, Default)]
pub(crate) struct SetTable {
    arena: Vec<u8>,
    /// Where each posting lies in the arena, by id.
    slots: Vec<Slot>,
    index: HashTable<u32>,
    bloom: SetBloom,
}

impl SetTable {
    /// Number of postings.
    pub(crate) fn len(&self) -> usize {
        self.slots.len()
    }

    pub(crate) fn is_empty(&self) -> bool {
        self.slots.is_empty()
    }

    pub(crate) fn get(&self, id: usize) -> &[u8] {
        let slot = self.slots[id];
        &self.arena[slot.start as usize..][..slot.length as usize]
    }

    /// Fast L3-resident Bloom check before probing the posting hash table.
    #[inline]
    pub(crate) fn may_contain_hash(&self, hash: u64) -> bool {
        self.bloom.may_contain(hash)
    }

    /// The id of `posting` with precomputed `hash`, or `NO_POSTING` when absent.
    #[inline]
    pub(crate) fn id_of_hashed(&self, posting: &[u8], hash: u64) -> u32 {
        if !self.may_contain_hash(hash) {
            return NO_POSTING;
        }
        let same = |&id: &u32| self.get(id as usize) == posting;
        self.index.find(hash, same).copied().unwrap_or(NO_POSTING)
    }

    /// The id of `posting`, or `NO_POSTING` when the table lacks it.
    pub(crate) fn id_of(&self, posting: &[u8]) -> u32 {
        if self.slots.is_empty() {
            return NO_POSTING;
        }
        self.id_of_hashed(posting, hash_posting(posting))
    }

    /// The postings in id order.
    pub(crate) fn postings(&self) -> impl ExactSizeIterator<Item = &[u8]> + Clone {
        (0..self.slots.len()).map(|id| self.get(id))
    }
}

/// One block of postings in the directory: its first posting id, its logical bytes, and the end
/// of its stored bytes in the posting section.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct SetRow {
    pub(crate) first: u32,
    pub(crate) logical: u32,
    pub(crate) end: u64,
}

/// Packs whole postings into blocks of up to `SET_BLOCK` logical bytes, a longer one alone. A
/// block is stored as a zstd frame when that saves at least a sixteenth of it, else raw.
pub(crate) struct SetPacker {
    block: Vec<u8>,
    pending: Vec<(u32, Vec<u8>)>,
    pending_bytes: usize,
    pool: Vec<Vec<u8>>,
    frame: Vec<u8>,
    compressor: zstd::bulk::Compressor<'static>,
    rows: Vec<SetRow>,
    /// The id of the first posting of the current block, and of the next posting.
    first: u32,
    next: u32,
}

impl SetPacker {
    pub(crate) fn new() -> Result<Self, IndexError> {
        Ok(Self {
            block: Vec::with_capacity(SET_BLOCK),
            pending: Vec::with_capacity(PACK_BATCH),
            pending_bytes: 0,
            pool: Vec::with_capacity(PACK_BATCH),
            frame: Vec::with_capacity(SET_BLOCK),
            compressor: zstd::bulk::Compressor::new(BLOCK_LEVEL)?,
            rows: Vec::new(),
            first: 0,
            next: 0,
        })
    }

    /// Appends the next posting and hands each finished block to `emit`.
    pub(crate) fn push(
        &mut self,
        posting: &[u8],
        mut emit: impl FnMut(&[u8]) -> Result<(), IndexError>,
    ) -> Result<(), IndexError> {
        if !self.block.is_empty() && self.block.len() + posting.len() > SET_BLOCK {
            self.queue_block(&mut emit)?;
        }
        if self.next == NO_POSTING || u32::try_from(self.block.len() + posting.len()).is_err() {
            return Err(IndexError::Input("too many or too long postings".into()));
        }
        self.block.extend_from_slice(posting);
        self.next += 1;
        Ok(())
    }

    /// Hands the last block to `emit` and returns the directory rows of all blocks.
    pub(crate) fn finish(
        mut self,
        mut emit: impl FnMut(&[u8]) -> Result<(), IndexError>,
    ) -> Result<Vec<SetRow>, IndexError> {
        if !self.block.is_empty() {
            let block = std::mem::take(&mut self.block);
            self.pending_bytes += block.len();
            self.pending.push((self.first, block));
            self.first = self.next;
        }
        if !self.pending.is_empty() {
            self.flush_batch(&mut emit)?;
        }
        Ok(self.rows)
    }

    fn queue_block(
        &mut self,
        emit: &mut impl FnMut(&[u8]) -> Result<(), IndexError>,
    ) -> Result<(), IndexError> {
        let next = self
            .pool
            .pop()
            .unwrap_or_else(|| Vec::with_capacity(SET_BLOCK));
        let block = std::mem::replace(&mut self.block, next);
        self.pending_bytes += block.len();
        self.pending.push((self.first, block));
        self.first = self.next;
        if self.pending.len() >= PACK_BATCH || self.pending_bytes >= PACK_BYTES {
            self.flush_batch(emit)?;
        }
        Ok(())
    }

    fn flush_batch(
        &mut self,
        emit: &mut impl FnMut(&[u8]) -> Result<(), IndexError>,
    ) -> Result<(), IndexError> {
        self.pending_bytes = 0;
        if self.pending.len() == 1 {
            let (first, mut block) = self.pending.pop().expect("one pending posting block");
            let logical = block.len();
            let room = (logical - logical / 16).min(logical - 1);
            self.frame.clear();
            self.frame.reserve(logical);
            let packed = (self.compressor)
                .compress_to_buffer(&block, &mut self.frame)
                .ok()
                .filter(|&bytes| bytes <= room);
            let stored = match packed {
                Some(bytes) => &self.frame[..bytes],
                None => &block[..],
            };
            emit(stored)?;
            let start = self.rows.last().map_or(0, |row| row.end);
            self.rows.push(SetRow {
                first,
                logical: logical as u32,
                end: start + stored.len() as u64,
            });
            if block.capacity() <= SET_BLOCK * 2 {
                block.clear();
                self.pool.push(block);
            }
            return Ok(());
        }
        // Compress queued blocks in parallel and emit rows in exact deterministic order.
        let packed: Vec<Result<Option<Vec<u8>>, IndexError>> = self
            .pending
            .par_iter()
            .map_init(
                || {
                    (
                        zstd::bulk::Compressor::new(BLOCK_LEVEL),
                        Vec::with_capacity(SET_BLOCK),
                    )
                },
                |(comp, frame), (_, block)| {
                    let comp = comp.as_mut().map_err(|err| {
                        IndexError::Io(std::io::Error::new(err.kind(), err.to_string()))
                    })?;
                    let logical = block.len();
                    let room = (logical - logical / 16).min(logical - 1);
                    frame.clear();
                    frame.reserve(logical);
                    let kept = comp
                        .compress_to_buffer(block, frame)
                        .ok()
                        .filter(|&bytes| bytes <= room);
                    Ok(kept.map(|bytes| frame[..bytes].to_vec()))
                },
            )
            .collect();
        for ((first, mut block), maybe_frame) in self.pending.drain(..).zip(packed) {
            let maybe_frame = maybe_frame?;
            let logical = block.len();
            let stored = match &maybe_frame {
                Some(frame) => frame.as_slice(),
                None => block.as_slice(),
            };
            emit(stored)?;
            let start = self.rows.last().map_or(0, |row| row.end);
            self.rows.push(SetRow {
                first,
                logical: logical as u32,
                end: start + stored.len() as u64,
            });
            if block.capacity() <= SET_BLOCK * 2 {
                block.clear();
                self.pool.push(block);
            }
        }
        Ok(())
    }
}

/// Where the posting blocks lie in their section, and which ids each holds. A block stored with
/// as many bytes as it holds is raw; a shorter one is a zstd frame.
#[derive(Clone, Debug, Default)]
pub(crate) struct SetBlocks {
    rows: Vec<SetRow>,
    postings: u64,
    /// The block of every `1 << INDEX_SHIFT`-th id.
    index: Vec<u32>,
}

impl SetBlocks {
    /// Checks the rows of `postings` postings in a section of `stored` bytes: the first block
    /// starts at id 0, ids and ends ascend, and no block is stored larger than it holds.
    pub(crate) fn new(rows: Vec<SetRow>, postings: u64, stored: u64) -> Result<Self, IndexError> {
        let damaged = || IndexError::format("seeds locator posting blocks");
        if (postings == 0) != rows.is_empty() || postings >= u64::from(NO_POSTING) {
            return Err(damaged());
        }
        let (mut start, mut first) = (0u64, None);
        for row in &rows {
            let holds = u64::from(row.logical);
            let after = first.is_none_or(|first| row.first > first);
            let sound = after && start < row.end && row.end - start <= holds && holds > 0;
            if !sound || (first.is_none() && row.first != 0) {
                return Err(damaged());
            }
            (start, first) = (row.end, Some(row.first));
        }
        if start != stored || first.is_some_and(|first| u64::from(first) >= postings) {
            return Err(damaged());
        }
        let mut index = Vec::with_capacity((postings >> INDEX_SHIFT) as usize + 1);
        let mut block = 0usize;
        for id in (0..postings).step_by(1 << INDEX_SHIFT) {
            while rows
                .get(block + 1)
                .is_some_and(|row| u64::from(row.first) <= id)
            {
                block += 1;
            }
            index.push(block as u32);
        }
        Ok(Self {
            rows,
            postings,
            index,
        })
    }

    /// Reads the directory rows of `blocks` blocks from `bytes`.
    #[cfg(test)]
    pub(crate) fn read_rows(bytes: &[u8], blocks: usize) -> Option<Vec<SetRow>> {
        use super::bits::{u32_at, u64_at};
        (0..blocks)
            .map(|block| {
                let at = block * ROW_BYTES;
                Some(SetRow {
                    first: u32_at(bytes, at)?,
                    logical: u32_at(bytes, at + 4)?,
                    end: u64_at(bytes, at + 8)?,
                })
            })
            .collect()
    }

    /// The directory bytes of `rows`.
    pub(crate) fn encode_rows(rows: &[SetRow]) -> Vec<u8> {
        let mut out = Vec::with_capacity(rows.len() * ROW_BYTES);
        for row in rows {
            out.extend_from_slice(&row.first.to_le_bytes());
            out.extend_from_slice(&row.logical.to_le_bytes());
            out.extend_from_slice(&row.end.to_le_bytes());
        }
        out
    }

    /// Number of blocks.
    pub(crate) fn len(&self) -> usize {
        self.rows.len()
    }

    /// Bytes of the directory and its index in RAM.
    pub(crate) fn resident_bytes(&self) -> u64 {
        (self.rows.capacity() * size_of::<SetRow>() + 4 * self.index.capacity()) as u64
    }

    /// The block that holds posting `id`, or `None` past the last posting.
    #[inline]
    pub(crate) fn block_of(&self, id: u32) -> Option<usize> {
        if u64::from(id) >= self.postings {
            return None;
        }
        let mut block = self.index[(id >> INDEX_SHIFT) as usize] as usize;
        while self.rows.get(block + 1).is_some_and(|row| row.first <= id) {
            block += 1;
        }
        Some(block)
    }

    /// The logical bytes of `block`.
    pub(crate) fn logical(&self, block: usize) -> u64 {
        u64::from(self.rows[block].logical)
    }

    /// The stored bytes of `block` in its section.
    pub(crate) fn stored(&self, block: usize) -> Range<u64> {
        let start = block
            .checked_sub(1)
            .map_or(0, |before| self.rows[before].end);
        start..self.rows[block].end
    }

    /// The ids of the postings of `block`.
    pub(crate) fn ids(&self, block: usize) -> Range<u32> {
        let end = self
            .rows
            .get(block + 1)
            .map_or(self.postings as u32, |row| row.first);
        self.rows[block].first..end
    }

    /// Decodes the stored bytes of `block` and finds where each of its postings starts; fails
    /// unless they hold exactly its postings. The postings decode when first read.
    pub(crate) fn decode(&self, block: usize, stored: &[u8]) -> Result<SetBlock, IndexError> {
        let damaged = || IndexError::format(format!("seeds locator posting block {block}"));
        let logical = self.rows[block].logical as usize;
        let mut bytes = Vec::with_capacity(logical);
        if stored.len() == logical {
            bytes.extend_from_slice(stored);
        } else {
            let size = INFLATER.with_borrow_mut(|slot| {
                let inflater = match slot {
                    Some(inflater) => inflater,
                    None => slot.insert(zstd::bulk::Decompressor::new().ok()?),
                };
                inflater.decompress_to_buffer(stored, &mut bytes).ok()
            });
            if size != Some(logical) || bytes.len() != logical {
                return Err(damaged());
            }
        }
        let ids = self.ids(block);
        let mut starts = Vec::with_capacity(ids.len() + 1);
        let mut at = 0usize;
        for _ in ids {
            starts.push(at as u32);
            at = posting_end(&bytes, at).ok_or_else(damaged)?;
        }
        starts.push(at as u32);
        if at != bytes.len() {
            return Err(damaged());
        }
        Ok(SetBlock {
            first: self.rows[block].first,
            bytes,
            starts,
        })
    }
}

/// The postings of one block: their encoded bytes and where each starts, then the end.
#[derive(Debug)]
pub(crate) struct SetBlock {
    first: u32,
    bytes: Vec<u8>,
    starts: Vec<u32>,
}

impl SetBlock {
    /// The bytes of posting `id`, when this block holds it.
    fn bytes(&self, id: u32) -> Option<&[u8]> {
        let index = id.checked_sub(self.first)? as usize;
        let start = *self.starts.get(index)? as usize;
        let end = *self.starts.get(index + 1)? as usize;
        self.bytes.get(start..end)
    }

    /// Decodes posting `id` into a thread-local scratch buffer and hands it to `visit`.
    pub(crate) fn decode(
        &self,
        id: u32,
        visit: &mut dyn FnMut(Posting<'_>),
    ) -> Result<(), IndexError> {
        let damaged = || IndexError::format(format!("seeds locator posting {id}"));
        let raw = self.bytes(id).ok_or_else(damaged)?;
        #[cfg(test)]
        DECODES.with(|decodes| decodes.set(decodes.get() + 1));
        POSTING_SCRATCH.with_borrow_mut(|joined| {
            joined.clear();
            decode_joined(raw, joined).ok_or_else(damaged)?;
            let lists = joined[0] as usize;
            visit(Posting {
                bounds: &joined[1..lists + 2],
                values: &joined[lists + 2..],
            });
            if joined.capacity() > 16 << 10 {
                joined.clear();
                joined.shrink_to(16 << 10);
            }
            Ok(())
        })
    }

    /// Bytes this block holds in RAM.
    pub(crate) fn heap_bytes(&self) -> usize {
        self.bytes.capacity() + 4 * self.starts.capacity()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::index::buckets::{decode_posting, encode_posting};
    use crate::test_support::rng;
    use rand::RngExt;

    /// Random postings of one to `pairs` pairs with lists of one to three bins.
    fn postings(draws: &mut rand::rngs::StdRng, count: usize, pairs: u32) -> Vec<Vec<u8>> {
        (0..count)
            .map(|_| {
                let lengths: Vec<u32> = (0..draws.random_range(1..=pairs))
                    .map(|_| draws.random_range(1..4))
                    .collect();
                let mut values = Vec::new();
                for &length in &lengths {
                    let mut bin = draws.random_range(0..1 << 16);
                    for _ in 0..length {
                        values.push(bin);
                        bin += draws.random_range(1..9);
                    }
                }
                let mut bytes = Vec::new();
                encode_posting(&lengths, &values, &mut Vec::new(), &mut bytes);
                bytes
            })
            .collect()
    }

    /// Counters keep repeated and large postings, sorted by content, and the same table comes
    /// from parts merged in the same order; past its budget a counter takes no new posting.
    #[test]
    fn counted_tables_exact() {
        let mut draws = rng(0x5e75);
        let pool = postings(&mut draws, 400, 40);
        let parts: Vec<Vec<&Vec<u8>>> = (0..6)
            .map(|_| {
                (0..300)
                    .map(|_| &pool[draws.random_range(0..pool.len())])
                    .collect()
            })
            .collect();
        let mut counts = crate::FastMap::default();
        for posting in parts.iter().flatten() {
            *counts.entry(posting.to_vec()).or_insert(0u32) += 1;
        }
        let mut wanted: Vec<Vec<u8>> = (counts.iter())
            .filter(|(bytes, count)| admits(**count, bytes))
            .map(|(bytes, _)| bytes.clone())
            .collect();
        wanted.sort();
        let table = |budget: usize| {
            let mut total = SetCounter::new(budget);
            for part in &parts {
                let mut local = SetCounter::new(usize::MAX);
                for posting in part {
                    local.add(posting, 1);
                }
                total.merge(&local);
            }
            total.finish()
        };
        let full = table(usize::MAX);
        let read: Vec<Vec<u8>> = full.postings().map(<[u8]>::to_vec).collect();
        assert_eq!(read, wanted);
        assert_eq!(full.arena.len(), wanted.iter().map(Vec::len).sum::<usize>());
        for (id, posting) in wanted.iter().enumerate() {
            assert_eq!(full.id_of(posting), id as u32);
        }
        assert_eq!(full.id_of(&[1, 1, 7]), NO_POSTING);
        let budget = 2_000;
        let small = table(budget);
        assert!(small.len() < full.len() && !small.is_empty());
        let again = table(budget);
        assert!(small.postings().eq(again.postings()));
        // A merge keeps what adding the postings one by one keeps.
        for budget in [budget, usize::MAX] {
            let [mut merged, mut added] = [(); 2].map(|()| {
                let counter = SetCounter::with_seen(budget);
                counter.with_lone(budget.min(500))
            });
            for part in &parts {
                let mut local = SetCounter::new(usize::MAX);
                part.iter().for_each(|posting| local.add(posting, 1));
                merged.merge(&local);
                for slot in &local.slots {
                    added.add(local.bytes(slot), slot.count);
                }
            }
            let counts = |counter: &SetCounter| {
                let slots = counter.slots.iter();
                let counts: Vec<(Vec<u8>, u32)> = slots
                    .map(|slot| (counter.bytes(slot).to_vec(), slot.count))
                    .collect();
                (counts, counter.lone)
            };
            assert_eq!(counts(&merged), counts(&added));
        }
        let mut counter = SetCounter::new(budget);
        for posting in parts.iter().flatten() {
            counter.add(posting, 1);
            assert!(counter.held_bytes() <= budget);
        }
    }

    /// Single-use postings enter from 64 bytes on, repeated ones once they pay for their id.
    #[test]
    fn admits_by_size() {
        let encoded = |bins: &[u32]| {
            let mut bytes = Vec::new();
            encode_posting(&vec![1; bins.len()], bins, &mut Vec::new(), &mut bytes);
            bytes
        };
        let mut draws = rng(0x5e78);
        let noisy: Vec<u32> = (0..24).map(|_| draws.random_range(0..200_000)).collect();
        let clonal: Vec<u32> = (0..36).map(|i| 500 + (i % 4)).collect();
        for large in [encoded(&noisy), encoded(&clonal)] {
            assert!(large.len() >= LARGE_POSTING && admits(1, &large));
        }
        let short = encoded(&clonal[..16]);
        assert!(short.len() < LARGE_POSTING && !admits(1, &short) && admits(2, &short));
        let tiny = encoded(&[10, 11]);
        assert!(tiny.len() < 6 && !admits(2, &tiny) && admits(3, &tiny));
    }

    /// Single-use postings fill only their own budget: repeated ones that come later still enter,
    /// also those first refused as single-use, whether the counter or its caller remembers them.
    #[test]
    fn lone_postings_bounded() {
        let mut draws = rng(0x5e79);
        let mut pool = postings(&mut draws, 4_000, 90);
        pool.retain(|posting| posting.len() >= LARGE_POSTING);
        pool.sort();
        pool.dedup();
        let (late, lone) = pool.split_at(200);
        let (budget, room) = (256 << 10, 32 << 10);
        let bytes = |items: &[Vec<u8>]| items.iter().map(Vec::len).sum::<usize>();
        assert!(bytes(lone) > 4 * room && bytes(late) < budget / 4);
        for remembers in [true, false] {
            let mut counter = match remembers {
                true => SetCounter::with_seen(budget),
                false => SetCounter::new(budget),
            }
            .with_lone(room);
            for posting in lone.iter().chain(late) {
                counter.add(posting, 1);
                assert!(counter.lone <= room && counter.held_bytes() <= budget + room);
            }
            for posting in late {
                counter.add_known(posting, 1, !remembers);
            }
            let table = counter.finish();
            let kept = lone.iter().filter(|p| table.id_of(p) != NO_POSTING);
            let kept: usize = kept.map(Vec::len).sum();
            assert!(kept > room / 2 && kept <= room, "{kept}");
            assert!(late.iter().all(|p| table.id_of(p) != NO_POSTING));
            assert!(table.slots.iter().filter(|s| s.count == 2).count() == late.len());
        }
    }

    /// The 64-bit `seen_once` pre-filter shrinks arena usage on single-use postings while keeping
    /// the exact same admitted table and 4 MiB Bloom filter lookups.
    #[test]
    fn seen_filter_exact() {
        let mut draws = rng(0x5ee1);
        let repeated = postings(&mut draws, 200, 12);
        let singles = postings(&mut draws, 1_500, 3);
        let mut plain = SetCounter::new(usize::MAX);
        let mut filtered = SetCounter::with_seen(usize::MAX);
        for posting in &singles {
            plain.add(posting, 1);
            filtered.add(posting, 1);
        }
        for _ in 0..3 {
            for posting in &repeated {
                plain.add(posting, 1);
                filtered.add(posting, 1);
            }
        }
        assert!(filtered.arena.len() < plain.arena.len());
        let plain_table = plain.finish();
        let filtered_table = filtered.finish();
        assert!(plain_table.postings().eq(filtered_table.postings()));
        for (id, posting) in filtered_table.postings().enumerate() {
            let hash = hash_posting(posting);
            assert!(filtered_table.may_contain_hash(hash));
            assert_eq!(filtered_table.id_of_hashed(posting, hash), id as u32);
        }
        let misses = singles
            .iter()
            .filter(|p| filtered_table.id_of(p) == NO_POSTING)
            .filter(|p| !filtered_table.may_contain_hash(hash_posting(p)))
            .count();
        assert!(misses > singles.len() / 2);
        // Tight budget stays strictly respected with `seen_once`.
        let mut tight = SetCounter::with_seen(4 << 10);
        for posting in singles.iter().chain(repeated.iter()) {
            tight.add(posting, 1);
            assert!(tight.held_bytes() <= 4 << 10);
        }
    }

    /// Postings packed into blocks decode back by id, a long one alone in its block; damaged
    /// blocks and directories are refused.
    #[test]
    fn blocks_round_trip() {
        let mut draws = rng(0x5e76);
        let mut items = postings(&mut draws, 3_000, 30);
        items.extend(postings(&mut draws, 2, 9_000));
        items.extend(postings(&mut draws, 500, 3));
        let mut stored = Vec::new();
        let mut packer = SetPacker::new().unwrap();
        for posting in &items {
            packer
                .push(posting, |bytes| {
                    stored.extend_from_slice(bytes);
                    Ok(())
                })
                .unwrap();
        }
        let rows = packer
            .finish(|bytes| {
                stored.extend_from_slice(bytes);
                Ok(())
            })
            .unwrap();
        let encoded = SetBlocks::encode_rows(&rows);
        let rows = SetBlocks::read_rows(&encoded, rows.len()).unwrap();
        let count = items.len() as u64;
        let blocks = SetBlocks::new(rows.clone(), count, stored.len() as u64).unwrap();
        assert!(blocks.len() > 8);
        let mut raw = 0;
        for (block, row) in rows.iter().enumerate() {
            let range = blocks.stored(block);
            let bytes = &stored[range.start as usize..range.end as usize];
            raw += usize::from(bytes.len() == row.logical as usize);
            let decoded = blocks.decode(block, bytes).unwrap();
            let (mut bounds, mut values) = (Vec::new(), Vec::new());
            for id in blocks.ids(block) {
                assert_eq!(blocks.block_of(id), Some(block));
                decode_posting(&items[id as usize], &mut bounds, &mut values).unwrap();
                for _ in 0..2 {
                    let mut read = None;
                    let mut visit = |posting: Posting<'_>| {
                        read = Some((posting.bounds.to_vec(), posting.values.to_vec()));
                    };
                    decoded.decode(id, &mut visit).unwrap();
                    assert_eq!(read, Some((bounds.clone(), values.clone())));
                }
            }
            let past = blocks.ids(block).end;
            assert!(decoded.decode(past, &mut |_| {}).is_err());
            let mut cut = bytes.to_vec();
            cut.pop();
            assert!(blocks.decode(block, &cut).is_err());
        }
        assert!(raw < blocks.len());
        assert_eq!(blocks.block_of(count as u32), None);
        assert!(SetBlocks::new(rows.clone(), count, stored.len() as u64 + 1).is_err());
        assert!(
            SetBlocks::new(
                rows.clone(),
                rows.last().unwrap().first.into(),
                stored.len() as u64
            )
            .is_err()
        );
        let mut swapped = rows.clone();
        swapped.swap(1, 2);
        assert!(SetBlocks::new(swapped, count, stored.len() as u64).is_err());
        assert!(SetBlocks::new(Vec::new(), 0, 0).is_ok());
        assert!(SetBlocks::new(Vec::new(), 1, 0).is_err());
    }

    /// Concurrent on-demand decodes from one compact `SetBlock` match reference decodes without
    /// growing `heap_bytes`.
    #[test]
    fn concurrent_decodes_match() {
        use std::sync::Barrier;
        let mut draws = rng(0x5e77);
        let items = postings(&mut draws, 60, 20);
        let mut stored = Vec::new();
        let mut packer = SetPacker::new().unwrap();
        let mut emit = |bytes: &[u8]| {
            stored.extend_from_slice(bytes);
            Ok(())
        };
        for posting in &items {
            packer.push(posting, &mut emit).unwrap();
        }
        let rows = packer.finish(&mut emit).unwrap();
        let blocks = SetBlocks::new(rows, items.len() as u64, stored.len() as u64).unwrap();
        let range = blocks.stored(0);
        let block = (blocks.decode(0, &stored[range.start as usize..range.end as usize])).unwrap();
        let before = block.heap_bytes();
        let expected: Vec<(Vec<u32>, Vec<u32>)> = blocks
            .ids(0)
            .map(|id| {
                let (mut bounds, mut values) = (Vec::new(), Vec::new());
                decode_posting(&items[id as usize], &mut bounds, &mut values).unwrap();
                (bounds, values)
            })
            .collect();
        let barrier = Barrier::new(8);
        std::thread::scope(|scope| {
            for _ in 0..8 {
                scope.spawn(|| {
                    barrier.wait();
                    for (idx, id) in blocks.ids(0).enumerate() {
                        let mut got = None;
                        block
                            .decode(id, &mut |posting| {
                                got = Some((posting.bounds.to_vec(), posting.values.to_vec()));
                            })
                            .unwrap();
                        assert_eq!(got.as_ref(), Some(&expected[idx]));
                    }
                });
            }
        });
        assert_eq!(block.heap_bytes(), before);
    }

    /// `held_bytes` accounts for every allocated buffer of the counter, including `hashes`, and
    /// stays within the configured admission budget.
    #[test]
    fn held_includes_hashes() {
        let mut draws = rng(0x4a54);
        let budget = 16 << 10;
        let mut counter = SetCounter::with_seen(budget);
        for posting in postings(&mut draws, 400, 12) {
            counter.add(&posting, 2);
            let actual = counter.arena.capacity()
                + counter.slots.capacity() * size_of::<Slot>()
                + counter.hashes.capacity() * size_of::<u32>()
                + counter.index.allocation_size()
                + counter.seen.as_ref().map_or(0, HashTable::allocation_size);
            assert_eq!(counter.held_bytes(), actual);
            assert!(counter.held_bytes() <= budget);
        }
        assert!(counter.hashes.capacity() > 0);

        let room = 64 + size_of::<Slot>() + size_of::<u32>();
        let mut lone = SetCounter::new(1 << 20).with_lone(room);
        let first = vec![1u8; 64];
        let second = vec![2u8; 64];
        lone.add(&first, 1);
        assert_eq!(lone.lone, room);
        lone.add(&first, 1);
        assert_eq!(lone.lone, 0);
        lone.add(&second, 1);
        assert_eq!(lone.lone, room);
        assert!(lone.place(&second, half_hash(&second)).is_some());
    }
}
