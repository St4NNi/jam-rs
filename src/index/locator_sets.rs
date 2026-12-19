//! The posting table of a seeds file: counting the lists of seeds while a shard is written,
//! ranking them by content, and storing them in zstd blocks of whole postings.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::IndexError;
use super::buckets::{NO_POSTING, Posting, decode_joined, posting_end, posting_stats};
use hashbrown::HashTable;
use rayon::prelude::*;
use std::cell::RefCell;
use std::hash::BuildHasher;
use std::ops::Range;
use std::sync::OnceLock;

/// Logical bytes of a block of postings; a longer posting fills a block of its own.
pub(crate) const SET_BLOCK: usize = 16 << 10;
/// Minimum byte length for a single-use small-delta posting to enter the table.
pub(crate) const LARGE_POSTING: usize = 64;
/// Maximum queued blocks and total bytes per parallel zstd compression batch.
const PACK_BATCH: usize = 64;
const PACK_BYTES: usize = 4 << 20;
/// The least and most bytes that the posting counters of a shard take, a quarter of the free
/// RAM between them. Postings first seen past it keep their lists in their buckets.
const COUNT_FLOOR: u64 = 64 << 20;
const COUNT_CEILING: u64 = 2 << 30;
/// Bytes of one directory row: the first posting id and the logical bytes of a block (u32
/// each), then its stored end (u64).
pub(crate) const ROW_BYTES: usize = 16;
/// The zstd level of posting blocks.
const BLOCK_LEVEL: i32 = 3;
/// Ids per entry of the index from ids to blocks: the block found there is the one of the id
/// or lies a few blocks before it.
const INDEX_SHIFT: u32 = 6;

thread_local! {
    static INFLATER: RefCell<Option<zstd::bulk::Decompressor<'static>>> = const {
        RefCell::new(None)
    };
}

#[cfg(test)]
thread_local! {
    /// Postings that this thread decoded, for tests.
    pub(crate) static DECODES: std::cell::Cell<u64> = const { std::cell::Cell::new(0) };
}

fn hash_of(bytes: &[u8]) -> u64 {
    foldhash::fast::FixedState::default().hash_one(bytes)
}

/// Whether a posting occurring `count` times belongs in Section 9: repeated postings that beat
/// their table-id overhead, or large single-use postings with small deltas that cluster well.
pub(crate) fn admits(count: u32, posting: &[u8]) -> bool {
    if count >= 3 || (count == 2 && posting.len() >= 6) {
        return true;
    }
    if posting.len() < LARGE_POSTING {
        return false;
    }
    let Some((pairs, values, delta_bytes)) = posting_stats(posting) else {
        return false;
    };
    pairs >= 8 && values >= 24 && (delta_bytes as u64) * 4 <= values * 5
}

/// The bytes that the posting counters of a shard may take, from the free RAM.
pub(crate) fn count_budget() -> usize {
    budget_of(crate::cli::memory::free_room())
}

/// A quarter of `free` bytes, from `COUNT_FLOOR` to `COUNT_CEILING`; the ceiling when unknown.
fn budget_of(free: Option<u64>) -> usize {
    let budget = free.map_or(COUNT_CEILING, |free| free / 4);
    budget.clamp(COUNT_FLOOR, COUNT_CEILING) as usize
}

/// The capacity of a vector of `length` items in `capacity` once `more` are pushed.
fn grown(length: usize, capacity: usize, more: usize) -> usize {
    match length + more <= capacity {
        true => capacity,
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
    index: HashTable<u32>,
    /// Bytes past which new postings are not counted.
    budget: usize,
}

impl SetCounter {
    pub(crate) fn new(budget: usize) -> Self {
        Self {
            arena: Vec::new(),
            slots: Vec::new(),
            index: HashTable::new(),
            budget,
        }
    }

    /// Bytes that the counter allocated: its arena, slots and index with their spare room.
    pub(crate) fn held_bytes(&self) -> usize {
        let slots = self.slots.capacity() * size_of::<Slot>();
        self.arena.capacity() + slots + self.index.allocation_size()
    }

    /// Whether a new posting of `bytes` keeps the counter within its budget, with each of its
    /// allocations grown as the push grows it.
    fn fits(&self, bytes: usize) -> bool {
        let arena = grown(self.arena.len(), self.arena.capacity(), bytes);
        let slots = grown(self.slots.len(), self.slots.capacity(), 1) * size_of::<Slot>();
        let index = match self.index.len() < self.index.capacity() {
            true => self.index.allocation_size(),
            false => (2 * self.index.allocation_size()).max(64),
        };
        arena + slots + index <= self.budget
    }

    fn bytes(&self, slot: &Slot) -> &[u8] {
        &self.arena[slot.start as usize..][..slot.length as usize]
    }

    /// Counts `posting` `count` more times; a new posting only while the counter holds fewer
    /// bytes than its budget and fewer postings than ids exist.
    pub(crate) fn add(&mut self, posting: &[u8], count: u32) {
        let hash = hash_of(posting);
        let (arena, slots) = (&self.arena, &self.slots);
        let same = |&slot: &u32| {
            let slot = slots[slot as usize];
            &arena[slot.start as usize..][..slot.length as usize] == posting
        };
        if let Some(&slot) = self.index.find(hash, same) {
            let slot = &mut self.slots[slot as usize];
            slot.count = slot.count.saturating_add(count);
            return;
        }
        if !self.fits(posting.len()) || self.slots.len() >= NO_POSTING as usize - 1 {
            return;
        }
        let slot = self.slots.len() as u32;
        self.slots.push(Slot {
            start: self.arena.len() as u64,
            length: posting.len() as u32,
            count,
        });
        self.arena.extend_from_slice(posting);
        let (arena, slots) = (&self.arena, &self.slots);
        let rehash = |&slot: &u32| {
            let slot = slots[slot as usize];
            hash_of(&arena[slot.start as usize..][..slot.length as usize])
        };
        self.index.insert_unique(hash, slot, rehash);
    }

    /// Adds the counts of `other`, its postings in the order it first saw them, so that merging
    /// the counters of parts in one order gives the same table every time.
    pub(crate) fn merge(&mut self, other: &SetCounter) {
        for slot in &other.slots {
            self.add(other.bytes(slot), slot.count);
        }
    }

    /// The table of postings admitted by `admits`, in ascending byte order. Drops the counting
    /// index and rejected postings first and compacts in place without holding two arenas.
    pub(crate) fn finish(self) -> SetTable {
        let Self {
            mut arena,
            mut slots,
            index,
            ..
        } = self;
        drop(index);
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
        slots.sort_unstable_by(|a, b| bytes(a).cmp(bytes(b)));
        let mut index = HashTable::with_capacity(slots.len());
        for (id, slot) in slots.iter().enumerate() {
            let rehash = |&id: &u32| hash_of(bytes(&slots[id as usize]));
            index.insert_unique(hash_of(bytes(slot)), id as u32, rehash);
        }
        SetTable {
            arena,
            slots,
            index,
        }
    }
}

/// The postings of a table in id order, and their ids by content.
#[derive(Debug, Default)]
pub(crate) struct SetTable {
    arena: Vec<u8>,
    /// Where each posting lies in the arena, by id.
    slots: Vec<Slot>,
    index: HashTable<u32>,
}

impl SetTable {
    /// Number of postings.
    pub(crate) fn len(&self) -> usize {
        self.slots.len()
    }

    pub(crate) fn is_empty(&self) -> bool {
        self.slots.is_empty()
    }

    fn get(&self, id: usize) -> &[u8] {
        let slot = self.slots[id];
        &self.arena[slot.start as usize..][..slot.length as usize]
    }

    /// The id of `posting`, or `NO_POSTING` when the table lacks it.
    pub(crate) fn id_of(&self, posting: &[u8]) -> u32 {
        let same = |&id: &u32| self.get(id as usize) == posting;
        let found = self.index.find(hash_of(posting), same);
        found.copied().unwrap_or(NO_POSTING)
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
        let mut bytes = Vec::new();
        if stored.len() == logical {
            bytes.extend_from_slice(stored);
        } else {
            bytes.reserve_exact(logical);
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
        for _ in ids.clone() {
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
            decoded: ids.map(|_| OnceLock::new()).collect(),
        })
    }
}

/// The postings of one block: their bytes, where each starts, then the end, and each posting
/// once decoded: its list count `n`, the `n + 1` bounds of its lists from 0, then its values.
#[derive(Debug)]
pub(crate) struct SetBlock {
    first: u32,
    bytes: Vec<u8>,
    starts: Vec<u32>,
    decoded: Box<[OnceLock<Box<[u32]>>]>,
}

impl SetBlock {
    /// The bytes of posting `id`, when this block holds it.
    fn bytes(&self, id: u32) -> Option<&[u8]> {
        let index = id.checked_sub(self.first)? as usize;
        let start = *self.starts.get(index)? as usize;
        let end = *self.starts.get(index + 1)? as usize;
        self.bytes.get(start..end)
    }

    /// Posting `id` as decoded before, when this block holds it.
    #[inline]
    pub(crate) fn decoded(&self, id: u32) -> Option<Posting<'_>> {
        let index = id.checked_sub(self.first)? as usize;
        let joined = self.decoded.get(index)?.get()?;
        let lists = joined[0] as usize;
        Some(Posting {
            bounds: &joined[1..lists + 2],
            values: &joined[lists + 2..],
        })
    }

    /// Lends posting `id` decoded, once decoded before or kept now that `keep` grants its bytes;
    /// else hands `visit` a copy and gives `None`. A thread that loses the race to keep it gives
    /// its bytes back to `release`. Fails when this block lacks the posting or it is damaged.
    pub(crate) fn decode(
        &self,
        id: u32,
        keep: impl FnOnce(usize) -> bool,
        release: impl FnOnce(usize),
        visit: &mut dyn FnMut(Posting<'_>),
    ) -> Result<Option<Posting<'_>>, IndexError> {
        if let Some(posting) = self.decoded(id) {
            return Ok(Some(posting));
        }
        let damaged = || IndexError::format(format!("seeds locator posting {id}"));
        #[cfg(test)]
        DECODES.with(|decodes| decodes.set(decodes.get() + 1));
        let mut joined = Vec::new();
        decode_joined(self.bytes(id).ok_or_else(damaged)?, &mut joined).ok_or_else(damaged)?;
        let bytes = 4 * joined.len();
        if keep(bytes) {
            let index = (id - self.first) as usize;
            if self.decoded[index].set(joined.into_boxed_slice()).is_err() {
                release(bytes);
            }
            return Ok(self.decoded(id));
        }
        let lists = joined[0] as usize;
        visit(Posting {
            bounds: &joined[1..lists + 2],
            values: &joined[lists + 2..],
        });
        Ok(None)
    }

    /// Bytes this block holds in RAM besides its decoded postings.
    pub(crate) fn heap_bytes(&self) -> usize {
        let slots = self.decoded.len() * size_of::<OnceLock<Box<[u32]>>>();
        self.bytes.capacity() + 4 * self.starts.capacity() + slots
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
        let mut counter = SetCounter::new(budget);
        for posting in parts.iter().flatten() {
            counter.add(posting, 1);
            assert!(counter.held_bytes() <= budget);
        }
    }

    /// Single-use admission rejects high-entropy metagenome postings and admits clonal ones.
    #[test]
    fn admits_filters_entropy() {
        let mut draws = rng(0x5e78);
        // High-entropy uncorrelated bins across 24 samples (>= 64 B, ~3 B/val delta).
        let lengths = vec![1u32; 24];
        let random_bins: Vec<u32> = (0..24).map(|_| draws.random_range(0..200_000)).collect();
        let mut noisy = Vec::new();
        encode_posting(&lengths, &random_bins, &mut Vec::new(), &mut noisy);
        assert!(noisy.len() >= LARGE_POSTING);
        assert!(!admits(1, &noisy));
        assert!(admits(2, &noisy));
        // Clonal posting across 36 strains with small deltas (~1 B/val delta, >= 64 B).
        let clonal_lens = vec![1u32; 36];
        let clonal_bins: Vec<u32> = (0..36).map(|i| 500 + (i % 4)).collect();
        let mut clonal = Vec::new();
        encode_posting(&clonal_lens, &clonal_bins, &mut Vec::new(), &mut clonal);
        assert!(clonal.len() >= LARGE_POSTING);
        assert!(admits(1, &clonal));
        // Short single-use posting (< 64 B) stays inline.
        let short_lens = vec![1u32; 16];
        let short_bins: Vec<u32> = (0..16).map(|i| 500 + (i % 4)).collect();
        let mut short = Vec::new();
        encode_posting(&short_lens, &short_bins, &mut Vec::new(), &mut short);
        assert!(short.len() < LARGE_POSTING);
        assert!(!admits(1, &short));
        // Tiny 2-use posting (< 6 B) does not beat its table-id overhead, 3-use does.
        let mut tiny = Vec::new();
        encode_posting(&[1, 1], &[10, 11], &mut Vec::new(), &mut tiny);
        assert!(tiny.len() < 6);
        assert!(!admits(2, &tiny));
        assert!(admits(3, &tiny));
    }

    /// Counters take a quarter of the free RAM within their floor and ceiling.
    #[test]
    fn budgets_follow_ram() {
        let gib = 1u64 << 30;
        assert_eq!(budget_of(None), 2 << 30);
        assert_eq!(budget_of(Some(16 * gib)), 2 << 30);
        assert_eq!(budget_of(Some(gib)), 256 << 20);
        assert_eq!(budget_of(Some(100 << 20)), 64 << 20);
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
            for (id, keep) in blocks.ids(block).zip([true, false].into_iter().cycle()) {
                assert_eq!(blocks.block_of(id), Some(block));
                decode_posting(&items[id as usize], &mut bounds, &mut values).unwrap();
                for _ in 0..2 {
                    let mut read = None;
                    let mut visit = |posting: Posting<'_>| {
                        read = Some((posting.bounds.to_vec(), posting.values.to_vec()));
                    };
                    let lent = decoded.decode(id, |_| keep, |_| {}, &mut visit).unwrap();
                    let lent =
                        lent.map(|posting| (posting.bounds.to_vec(), posting.values.to_vec()));
                    assert_eq!(lent.is_some(), keep);
                    assert_eq!(lent.or(read), Some((bounds.clone(), values.clone())));
                }
                assert_eq!(decoded.decoded(id).is_some(), keep);
            }
            let past = blocks.ids(block).end;
            assert!(decoded.decode(past, |_| true, |_| {}, &mut |_| {}).is_err());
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

    /// Threads that decode the postings of one block at once keep each once and give back the
    /// bytes of the copies that lost.
    #[test]
    fn racing_keeps_release() {
        use std::sync::Barrier;
        use std::sync::atomic::{AtomicUsize, Ordering};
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
        let (held, barrier) = (AtomicUsize::new(0), Barrier::new(8));
        std::thread::scope(|scope| {
            for _ in 0..8 {
                scope.spawn(|| {
                    barrier.wait();
                    for id in blocks.ids(0) {
                        let keep = |bytes| held.fetch_add(bytes, Ordering::Relaxed) < usize::MAX;
                        let release = |bytes| _ = held.fetch_sub(bytes, Ordering::Relaxed);
                        let lent = block.decode(id, keep, release, &mut |_| {}).unwrap();
                        assert!(lent.is_some());
                    }
                });
            }
        });
        let kept: usize = (blocks.ids(0))
            .map(|id| block.decoded(id).unwrap())
            .map(|posting| 4 * (1 + posting.bounds.len() + posting.values.len()))
            .sum();
        assert_eq!(held.into_inner(), kept);
    }
}
