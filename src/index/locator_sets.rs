//! The posting table of a seeds file: counting the lists of seeds while a shard is written,
//! ranking them by content, and storing them in zstd blocks of whole postings.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::IndexError;
use super::buckets::{NO_POSTING, Posting, decode_joined, posting_end};
use hashbrown::HashTable;
use std::cell::RefCell;
use std::hash::BuildHasher;
use std::ops::Range;
use std::sync::OnceLock;

/// Logical bytes of a block of postings; a longer posting fills a block of its own.
pub(crate) const SET_BLOCK: usize = 16 << 10;
/// A posting of at least this many bytes enters the table even when it occurs once: next to
/// similar postings in content order it compresses well. Shorter ones enter when they repeat.
pub(crate) const LARGE_POSTING: usize = 32;
/// Bytes of distinct postings, with their slots, that a shard counts. Postings first seen past
/// it keep their lists in their buckets, so the table never outgrows this in RAM.
pub(crate) const COUNT_BYTES: usize = 8 << 30;
/// Bytes of one directory row: the first posting id and the logical bytes of a block (u32
/// each), then its stored end (u64).
pub(crate) const ROW_BYTES: usize = 16;
/// The zstd level of posting blocks.
const BLOCK_LEVEL: i32 = 3;
/// Bytes that a counted posting holds besides its own: its slot and its index entry.
const SLOT_BYTES: usize = size_of::<Slot>() + size_of::<u32>() + 1;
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

    /// Bytes that the postings and their slots take.
    pub(crate) fn held_bytes(&self) -> usize {
        self.arena.len() + self.slots.len() * SLOT_BYTES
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
        let room = self.held_bytes() + posting.len() + SLOT_BYTES <= self.budget;
        if !room || self.slots.len() >= NO_POSTING as usize - 1 {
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

    /// The table of the postings that repeat or are large, in ascending byte order.
    pub(crate) fn finish(self) -> SetTable {
        let mut kept: Vec<Slot> = (self.slots.iter())
            .filter(|slot| slot.count >= 2 || slot.length as usize >= LARGE_POSTING)
            .copied()
            .collect();
        let arena = self.arena;
        let bytes = |slot: &Slot| &arena[slot.start as usize..][..slot.length as usize];
        kept.sort_unstable_by(|a, b| bytes(a).cmp(bytes(b)));
        let mut index = HashTable::with_capacity(kept.len());
        for (id, slot) in kept.iter().enumerate() {
            let rehash = |&id: &u32| hash_of(bytes(&kept[id as usize]));
            index.insert_unique(hash_of(bytes(slot)), id as u32, rehash);
        }
        SetTable {
            arena,
            postings: kept.iter().map(|slot| (slot.start, slot.length)).collect(),
            index,
        }
    }
}

/// The postings of a table in id order, and their ids by content.
#[derive(Debug, Default)]
pub(crate) struct SetTable {
    arena: Vec<u8>,
    /// Start and length of each posting in the arena, by id.
    postings: Vec<(u64, u32)>,
    index: HashTable<u32>,
}

impl SetTable {
    /// Number of postings.
    pub(crate) fn len(&self) -> usize {
        self.postings.len()
    }

    pub(crate) fn is_empty(&self) -> bool {
        self.postings.is_empty()
    }

    fn get(&self, id: usize) -> &[u8] {
        let (start, length) = self.postings[id];
        &self.arena[start as usize..][..length as usize]
    }

    /// The id of `posting`, or `NO_POSTING` when the table lacks it.
    pub(crate) fn id_of(&self, posting: &[u8]) -> u32 {
        let same = |&id: &u32| self.get(id as usize) == posting;
        let found = self.index.find(hash_of(posting), same);
        found.copied().unwrap_or(NO_POSTING)
    }

    /// The postings in id order.
    pub(crate) fn postings(&self) -> impl ExactSizeIterator<Item = &[u8]> + Clone {
        (0..self.postings.len()).map(|id| self.get(id))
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
            self.flush(&mut emit)?;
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
            self.flush(&mut emit)?;
        }
        Ok(self.rows)
    }

    fn flush(
        &mut self,
        mut emit: impl FnMut(&[u8]) -> Result<(), IndexError>,
    ) -> Result<(), IndexError> {
        let logical = self.block.len();
        let room = (logical - logical / 16).min(logical - 1);
        self.frame.clear();
        self.frame.reserve(logical);
        let packed = (self.compressor)
            .compress_to_buffer(&self.block, &mut self.frame)
            .ok()
            .filter(|&bytes| bytes <= room);
        let stored = match packed {
            Some(bytes) => &self.frame[..bytes],
            None => &self.block[..],
        };
        emit(stored)?;
        let start = self.rows.last().map_or(0, |row| row.end);
        self.rows.push(SetRow {
            first: self.first,
            logical: logical as u32,
            end: start + stored.len() as u64,
        });
        self.first = self.next;
        self.block.clear();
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
            .filter(|(bytes, count)| **count >= 2 || bytes.len() >= LARGE_POSTING)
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
