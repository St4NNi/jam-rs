//! Chunked byte arenas and compact hash tables for counting, frequency-ranking, and looking up
//! multi-entry color sets without copying payloads in `finish`.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::IndexError;
use super::seed_file::encode_color_set;
use crate::FastMap;
use crate::storage::lock;
use integer_encoding::VarInt;
use rayon::prelude::*;
use std::hash::BuildHasher;
use std::sync::atomic::{AtomicU32, AtomicUsize, Ordering};
use std::sync::{Mutex, PoisonError};

/// Lock stripes for parallel multi-entry color-set counting (fits in `u8`).
const STRIPE_COUNT: usize = 256;
/// Fixed arena chunk shift (`4 MiB` blocks eliminate gigabyte-scale `Vec` realloc copies).
const CHUNK_SHIFT: u32 = 22;
const CHUNK_BYTES: usize = 1 << CHUNK_SHIFT;
const CHUNK_MASK: u64 = (CHUNK_BYTES as u64) - 1;
/// Sentinel slot value for an empty open-addressing bucket.
const EMPTY: u32 = u32::MAX;
/// Bits reserved for the encoded `(chunk_idx, in_chunk)` offset in each stripe (`1 TiB`/stripe).
const OFFSET_BITS: u32 = 40;
const OFFSET_MASK: u64 = (1u64 << OFFSET_BITS) - 1;
const MAX_CHUNKS: usize = 1 << (OFFSET_BITS - CHUNK_SHIFT);
/// Inline count saturation sentinel (24 bits); counts >= this live in `overflow_counts`.
const COUNT_OVERFLOW: u64 = (1u64 << (64 - OFFSET_BITS)) - 1;
/// Slot threshold above which stripes grow by 1.25x instead of doubling to avoid RAM cliffs.
const GROW_LINEAR_MIN: usize = 2 << 20;
/// Slots of a memo of color sets, the members from which a set is worth one, and the members of
/// all its sets past which it starts anew.
const MEMO_SLOTS: usize = 1_024;
const MEMO_LEAST: usize = 4;
const MEMO_MEMBERS: usize = 256 << 10;

/// Computes the 64-bit jamhash of `bytes`.
#[inline]
fn hash64(bytes: &[u8]) -> u64 {
    jamhash::jamhash_bytes(bytes)
}

/// 1-byte low-bits fingerprint independent of `table_slot` (which consumes high hash bits).
#[inline]
fn hash_tag(hash: u64) -> u8 {
    hash as u8
}

/// Maps a 32-bit stripe hash uniformly into `0..cap` without power-of-two capacity cliffs.
#[inline]
fn stripe_slot(hash: u32, cap: usize) -> usize {
    ((u128::from(hash) * u128::from(cap as u64)) >> 32) as usize
}

/// Maps a 64-bit hash uniformly into `0..cap` without power-of-two capacity cliffs.
#[inline]
fn table_slot(hash: u64, cap: usize) -> usize {
    ((u128::from(hash) * u128::from(cap as u64)) >> 64) as usize
}

/// Next non-power-of-two slot capacity keeping load factor strictly below 72%.
fn next_capacity(current: usize, needed: usize) -> usize {
    let min_cap = (needed.saturating_mul(100) / 72).saturating_add(1).max(64);
    let grown = if current < GROW_LINEAR_MIN {
        current.saturating_mul(2)
    } else {
        current.saturating_add(current / 4)
    };
    grown.max(min_cap).max(current.saturating_add(1))
}

#[inline]
fn pack_off_count(offset: u64, count: u64) -> (u64, Option<u64>) {
    debug_assert!(
        offset <= OFFSET_MASK,
        "color-set arena offset exceeds 40 bits"
    );
    if count < COUNT_OVERFLOW {
        (offset | (count << OFFSET_BITS), None)
    } else {
        (offset | (COUNT_OVERFLOW << OFFSET_BITS), Some(count))
    }
}

/// Chunked append-only byte arena storing varint-length-prefixed color sets in fixed `4 MiB`
/// blocks so stripe arenas never perform multi-hundred-MiB `Vec` reallocations.
#[derive(Default)]
struct ChunkArena {
    chunks: Vec<Vec<u8>>,
}

impl ChunkArena {
    fn push(&mut self, bytes: &[u8]) -> u64 {
        let mut len_buf = [0u8; 10];
        let used = (bytes.len() as u64).encode_var(&mut len_buf);
        let need = used
            .checked_add(bytes.len())
            .expect("color set length overflow");
        let chunk_count = self.chunks.len();
        if let Some(last) = self.chunks.last_mut()
            && last
                .len()
                .checked_add(need)
                .is_some_and(|end| end <= CHUNK_BYTES)
        {
            let chunk_idx = chunk_count - 1;
            let in_chunk = last.len();
            last.extend_from_slice(&len_buf[..used]);
            last.extend_from_slice(bytes);
            return ((chunk_idx as u64) << CHUNK_SHIFT) | (in_chunk as u64);
        }
        let chunk_idx = self.chunks.len();
        assert!(
            chunk_idx < MAX_CHUNKS,
            "color-set stripe arena exceeds 1 TiB"
        );
        let cap = if chunk_idx == 0 {
            need.max(4096)
        } else {
            need.max(CHUNK_BYTES)
        };
        let mut chunk = Vec::with_capacity(cap);
        chunk.extend_from_slice(&len_buf[..used]);
        chunk.extend_from_slice(bytes);
        self.chunks.push(chunk);
        (chunk_idx as u64) << CHUNK_SHIFT
    }

    #[inline]
    fn get(&self, offset: u64) -> &[u8] {
        let chunk_idx = (offset >> CHUNK_SHIFT) as usize;
        let start = (offset & CHUNK_MASK) as usize;
        first_set(&self.chunks[chunk_idx][start..])
    }
}

/// The color set that starts an arena part, after its length; most lengths are a single byte.
#[inline]
fn first_set(rest: &[u8]) -> &[u8] {
    let (len, used) = match rest[0] {
        byte @ ..0x80 => (u64::from(byte), 1),
        _ => u64::decode_var(rest).expect("valid varint length in color arena"),
    };
    &rest[used..used + len as usize]
}

/// One distinct multi-entry color set stored inside a thread-local flat arena during counting.
#[derive(Clone, Copy)]
struct LocalEntry {
    hash: u64,
    off_count: u64,
}

impl LocalEntry {
    #[inline]
    fn offset(self) -> usize {
        (self.off_count & OFFSET_MASK) as usize
    }

    #[inline]
    fn inline_count(self) -> u64 {
        self.off_count >> OFFSET_BITS
    }

    #[inline]
    fn set_inline_count(&mut self, count: u64) {
        self.off_count = (self.off_count & OFFSET_MASK) | (count << OFFSET_BITS);
    }
}

/// Compact 12-byte sort key carrying `(count, stripe, 40-bit offset)` so per-stripe entry arrays
/// can be dropped before sorting.
#[derive(Clone, Copy)]
struct OrderItem {
    count: u32,
    off_lo: u32,
    off_hi: u8,
    stripe: u8,
}

impl OrderItem {
    #[inline]
    fn new(count: u32, stripe: u8, offset: u64) -> Self {
        Self {
            count,
            off_lo: offset as u32,
            off_hi: (offset >> 32) as u8,
            stripe,
        }
    }

    #[inline]
    fn offset(self) -> u64 {
        u64::from(self.off_lo) | (u64::from(self.off_hi) << 32)
    }

    #[inline]
    fn stripe_idx(self) -> usize {
        usize::from(self.stripe)
    }
}

/// Compact 6-byte locator pointing directly into a retained stripe [`ChunkArena`] without copying.
#[derive(Clone, Copy)]
struct RankedLoc([u8; 6]);

impl RankedLoc {
    #[inline]
    fn new(stripe: u8, offset: u64) -> Self {
        let lo = (offset as u32).to_le_bytes();
        Self([lo[0], lo[1], lo[2], lo[3], (offset >> 32) as u8, stripe])
    }

    #[inline]
    fn offset(self) -> u64 {
        let lo = u32::from_le_bytes([self.0[0], self.0[1], self.0[2], self.0[3]]);
        u64::from(lo) | (u64::from(self.0[4]) << 32)
    }

    #[inline]
    fn stripe_idx(self) -> usize {
        usize::from(self.0[5])
    }
}

/// Global stripe hash table storing 12-byte SoA entries (`hashes` + `off_counts`), a chunked
/// arena, and non-power-of-two slots to minimize Pass 1 peak RSS.
#[derive(Default)]
struct StripeTable {
    arena: ChunkArena,
    hashes: Vec<u32>,
    off_counts: Vec<u64>,
    slots: Vec<u32>,
    overflow_counts: FastMap<u32, u64>,
}

impl StripeTable {
    fn add_hashed(&mut self, bytes: &[u8], hash_hi: u32, delta: u64) {
        let needed = self.off_counts.len() + 1;
        if needed.saturating_mul(100) >= self.slots.len().saturating_mul(72) {
            let cap = next_capacity(self.slots.len(), needed);
            self.rehash(cap);
        }
        let cap = self.slots.len();
        let mut slot = stripe_slot(hash_hi, cap);
        loop {
            let idx = self.slots[slot];
            if idx == EMPTY {
                let entry_idx = self.off_counts.len();
                assert!(
                    entry_idx < EMPTY as usize,
                    "color-set stripe entry count exceeds u32"
                );
                let offset = self.arena.push(bytes);
                let (off_count, overflow) = pack_off_count(offset, delta);
                self.hashes.push(hash_hi);
                self.off_counts.push(off_count);
                if let Some(exact) = overflow {
                    self.overflow_counts.insert(entry_idx as u32, exact);
                }
                self.slots[slot] = entry_idx as u32;
                return;
            }
            let idx_usize = idx as usize;
            if self.hashes[idx_usize] == hash_hi {
                let off_count = self.off_counts[idx_usize];
                let offset = off_count & OFFSET_MASK;
                if self.arena.get(offset) == bytes {
                    let inline = off_count >> OFFSET_BITS;
                    if inline < COUNT_OVERFLOW {
                        let next = inline.saturating_add(delta);
                        if next < COUNT_OVERFLOW {
                            self.off_counts[idx_usize] = offset | (next << OFFSET_BITS);
                        } else {
                            self.off_counts[idx_usize] = offset | (COUNT_OVERFLOW << OFFSET_BITS);
                            self.overflow_counts.insert(idx, next);
                        }
                    } else {
                        let total = self.overflow_counts.entry(idx).or_insert(COUNT_OVERFLOW);
                        *total = total.saturating_add(delta);
                    }
                    return;
                }
            }
            slot += 1;
            if slot == cap {
                slot = 0;
            }
        }
    }

    fn rehash(&mut self, capacity: usize) {
        // Free old slots before allocating the larger table to avoid transient double-buffering.
        self.slots = Vec::new();
        let mut slots = vec![EMPTY; capacity];
        for (index, &hash_hi) in self.hashes.iter().enumerate() {
            let mut slot = stripe_slot(hash_hi, capacity);
            while slots[slot] != EMPTY {
                slot += 1;
                if slot == capacity {
                    slot = 0;
                }
            }
            slots[slot] = index as u32;
        }
        self.slots = slots;
    }
}

/// The color sets that one thread saw last, each with a number that stands for it. Most seeds of
/// related entries share few sets, and comparing the members of one costs far less than trying
/// all of its encodings.
#[derive(Default)]
struct SetMemo {
    slots: Vec<(Vec<u32>, u32)>,
    held: usize,
}

impl SetMemo {
    /// The slot of `members`, and whether it holds them.
    #[inline]
    fn slot(&mut self, members: &[u32]) -> (usize, bool) {
        if self.slots.is_empty() {
            self.slots.resize_with(MEMO_SLOTS, Default::default);
        }
        let hash = foldhash::fast::FixedState::default().hash_one(members);
        let slot = hash as usize % MEMO_SLOTS;
        (slot, self.slots[slot].0 == members)
    }

    /// Keeps `members` with their `number` in `slot`, bounding total retained capacity by
    /// `MEMO_MEMBERS` and bypassing oversized sets.
    fn keep(&mut self, slot: usize, members: &[u32], number: u32) {
        if members.len() > MEMO_MEMBERS {
            return;
        }
        let prev = self.slots[slot].0.capacity();
        if self.held - prev + members.len() > MEMO_MEMBERS {
            self.slots.fill_with(Default::default);
            self.held = 0;
        } else {
            self.held -= prev;
        }
        let (kept, of) = &mut self.slots[slot];
        kept.clear();
        if kept.capacity() > members.len().saturating_mul(2).max(64)
            || self.held + kept.capacity().max(members.len()) > MEMO_MEMBERS
        {
            *kept = Vec::with_capacity(members.len());
        } else if kept.capacity() < members.len() {
            kept.reserve_exact(members.len());
        }
        kept.extend_from_slice(members);
        self.held += kept.capacity();
        *of = number;
    }
}

/// What one thread keeps between lookups of color sets in one table.
#[derive(Default)]
pub(crate) struct SetScratch {
    bytes: Vec<u8>,
    memo: SetMemo,
}

/// Thread-local multi-entry color-set counter backed by a flat byte arena and a compact
/// open-addressing hash table (exact byte equality is always checked on hash match).
#[derive(Default)]
pub(crate) struct LocalColorCounter {
    arena: Vec<u8>,
    entries: Vec<LocalEntry>,
    slots: Vec<u32>,
    overflow_counts: FastMap<u32, u64>,
    memo: SetMemo,
}

impl LocalColorCounter {
    pub(crate) fn arena_bytes(&self) -> usize {
        self.arena.len()
    }

    pub(crate) fn count(
        &mut self,
        members: &[u32],
        entries: u32,
        scratch: &mut Vec<u8>,
    ) -> Result<(), IndexError> {
        let slot = match members.len() >= MEMO_LEAST {
            true => match self.memo.slot(members) {
                (slot, true) => {
                    self.raise(self.memo.slots[slot].1, 1);
                    return Ok(());
                }
                (slot, false) => Some(slot),
            },
            false => None,
        };
        if encode_members(members, entries, scratch)?.is_none() {
            let entry = self.add(scratch, 1);
            if let Some(slot) = slot {
                self.memo.keep(slot, members, entry);
            }
        }
        Ok(())
    }

    /// Adds `delta` occurrences of the encoded multi-entry color set `bytes` and gives its entry.
    fn add(&mut self, bytes: &[u8], delta: u64) -> u32 {
        let hash = hash64(bytes);
        self.add_hashed(bytes, hash, delta)
    }

    /// Adds `delta` occurrences of the set of entry `idx`.
    #[inline]
    fn raise(&mut self, idx: u32, delta: u64) {
        let entry = &mut self.entries[idx as usize];
        let inline = entry.inline_count();
        if inline < COUNT_OVERFLOW {
            let next = inline.saturating_add(delta);
            entry.set_inline_count(next.min(COUNT_OVERFLOW));
            if next >= COUNT_OVERFLOW {
                self.overflow_counts.insert(idx, next);
            }
        } else {
            let total = self.overflow_counts.entry(idx).or_insert(COUNT_OVERFLOW);
            *total = total.saturating_add(delta);
        }
    }

    #[inline]
    fn count_of(&self, entry_idx: u32) -> u64 {
        let inline = self.entries[entry_idx as usize].inline_count();
        if inline < COUNT_OVERFLOW {
            inline
        } else {
            self.overflow_counts
                .get(&entry_idx)
                .copied()
                .unwrap_or(COUNT_OVERFLOW)
        }
    }

    fn add_hashed(&mut self, bytes: &[u8], hash: u64, delta: u64) -> u32 {
        if (self.entries.len() + 1) * 10 >= self.slots.len() * 7 {
            let next = (self.slots.len() * 2).max(64);
            self.rehash(next);
        }
        let mask = self.slots.len() - 1;
        let mut slot = (hash as usize) & mask;
        loop {
            let idx = self.slots[slot];
            if idx == EMPTY {
                let entry_idx = self.entries.len() as u32;
                let offset = self.arena.len() as u64;
                assert!(offset <= OFFSET_MASK, "local color arena exceeds 1 TiB");
                let mut len_buf = [0u8; 10];
                let used = (bytes.len() as u64).encode_var(&mut len_buf);
                self.arena.extend_from_slice(&len_buf[..used]);
                self.arena.extend_from_slice(bytes);
                let (off_count, overflow) = pack_off_count(offset, delta);
                self.entries.push(LocalEntry { hash, off_count });
                if let Some(exact) = overflow {
                    self.overflow_counts.insert(entry_idx, exact);
                }
                self.slots[slot] = entry_idx;
                return entry_idx;
            }
            let entry = &self.entries[idx as usize];
            if entry.hash == hash && self.bytes_of(entry) == bytes {
                self.raise(idx, delta);
                return idx;
            }
            slot = (slot + 1) & mask;
        }
    }

    fn rehash(&mut self, capacity: usize) {
        let mut slots = vec![EMPTY; capacity];
        let mask = capacity - 1;
        for (index, entry) in self.entries.iter().enumerate() {
            let mut slot = (entry.hash as usize) & mask;
            while slots[slot] != EMPTY {
                slot = (slot + 1) & mask;
            }
            slots[slot] = index as u32;
        }
        self.slots = slots;
    }

    #[inline]
    fn bytes_of(&self, entry: &LocalEntry) -> &[u8] {
        let start = entry.offset();
        first_set(&self.arena[start..])
    }
}

/// Striped concurrent multi-entry color-set counter across 256 independent chunked arenas.
pub(crate) struct ColorCounter {
    stripes: Vec<Mutex<StripeTable>>,
    turn: AtomicUsize,
}

impl ColorCounter {
    /// Creates an empty striped counter.
    pub(crate) fn new() -> Self {
        Self {
            stripes: (0..STRIPE_COUNT)
                .map(|_| Mutex::new(StripeTable::default()))
                .collect(),
            turn: AtomicUsize::new(0),
        }
    }

    /// Merges a thread-local counter into the striped global counter, locking each touched stripe
    /// at most once in a rotated order to prevent lock convoys across concurrent slices.
    pub(crate) fn merge_local(&self, local: LocalColorCounter) {
        let total = local.entries.len();
        if total == 0 {
            return;
        }
        let mut counts = [0usize; STRIPE_COUNT];
        for entry in &local.entries {
            counts[(entry.hash as usize) & (STRIPE_COUNT - 1)] += 1;
        }
        let mut starts = [0usize; STRIPE_COUNT + 1];
        for idx in 0..STRIPE_COUNT {
            starts[idx + 1] = starts[idx] + counts[idx];
        }
        let mut cursors = [0usize; STRIPE_COUNT];
        cursors.copy_from_slice(&starts[..STRIPE_COUNT]);
        let mut grouped = vec![0u32; total];
        for (index, entry) in local.entries.iter().enumerate() {
            let stripe_idx = (entry.hash as usize) & (STRIPE_COUNT - 1);
            let pos = cursors[stripe_idx];
            grouped[pos] = index as u32;
            cursors[stripe_idx] = pos + 1;
        }
        let start = self.turn.fetch_add(1, Ordering::Relaxed) & (STRIPE_COUNT - 1);
        for step in 0..STRIPE_COUNT {
            let stripe_idx = (start + step) & (STRIPE_COUNT - 1);
            let range = starts[stripe_idx]..starts[stripe_idx + 1];
            if range.is_empty() {
                continue;
            }
            let mut stripe = lock(&self.stripes[stripe_idx]);
            for &index in &grouped[range] {
                let entry = &local.entries[index as usize];
                let bytes = local.bytes_of(entry);
                let count = local.count_of(index);
                stripe.add_hashed(bytes, (entry.hash >> 32) as u32, count);
            }
        }
    }

    /// Frequency-ranks all counted multi-entry color sets (descending count, then ascending bytes)
    /// while retaining stripe chunk arenas in place to avoid duplicating the payload bytes.
    pub(crate) fn finish(self, base_id: u32) -> Result<ColorTable, super::IndexError> {
        let mut stripes: Vec<StripeTable> = self
            .stripes
            .into_iter()
            .map(|stripe| stripe.into_inner().unwrap_or_else(PoisonError::into_inner))
            .collect();
        // Phase 1: Drop counting slots and hashes before allocating the compact sort index.
        for stripe in &mut stripes {
            stripe.slots = Vec::new();
            stripe.hashes = Vec::new();
        }
        let total: usize = stripes.iter().map(|s| s.off_counts.len()).sum();
        if total as u64 >= u64::from(EMPTY)
            || u64::from(base_id).saturating_add(total as u64) > u64::from(u32::MAX)
        {
            return Err(super::IndexError::Input(format!(
                "color set ids exceed 32 bits ({base_id} singletons plus {total} shared sets)"
            )));
        }
        let mut arenas: Vec<ChunkArena> = Vec::with_capacity(stripes.len());
        let mut order: Vec<OrderItem> = Vec::with_capacity(total);
        let mut huge_counts: FastMap<(u8, u64), u64> = FastMap::default();
        for (stripe_idx, mut stripe) in stripes.into_iter().enumerate() {
            let stripe_u8 = stripe_idx as u8;
            for (entry_idx, &off_count) in stripe.off_counts.iter().enumerate() {
                let offset = off_count & OFFSET_MASK;
                let inline = off_count >> OFFSET_BITS;
                let count = if inline < COUNT_OVERFLOW {
                    inline
                } else {
                    stripe
                        .overflow_counts
                        .get(&(entry_idx as u32))
                        .copied()
                        .unwrap_or(COUNT_OVERFLOW)
                };
                if count >= u64::from(u32::MAX) {
                    huge_counts.insert((stripe_u8, offset), count);
                }
                order.push(OrderItem::new(
                    count.min(u64::from(u32::MAX)) as u32,
                    stripe_u8,
                    offset,
                ));
            }
            stripe.off_counts = Vec::new();
            stripe.overflow_counts.clear();
            arenas.push(stripe.arena);
        }
        order.par_sort_unstable_by(|a, b| {
            let cmp = if a.count == u32::MAX && b.count == u32::MAX {
                let ca = huge_counts
                    .get(&(a.stripe, a.offset()))
                    .copied()
                    .unwrap_or(u64::from(u32::MAX));
                let cb = huge_counts
                    .get(&(b.stripe, b.offset()))
                    .copied()
                    .unwrap_or(u64::from(u32::MAX));
                cb.cmp(&ca)
            } else {
                b.count.cmp(&a.count)
            };
            cmp.then_with(|| {
                arenas[a.stripe_idx()]
                    .get(a.offset())
                    .cmp(arenas[b.stripe_idx()].get(b.offset()))
            })
        });
        // Phase 2: Pack 6-byte ranked locators in parallel and drop sort buffers before Phase 3.
        let locs: Vec<RankedLoc> = order
            .par_iter()
            .map(|item| RankedLoc::new(item.stripe, item.offset()))
            .collect();
        drop(order);
        drop(huge_counts);
        // Phase 3: Build compact non-power-of-two lookup table in parallel via lock-free CAS.
        let (slots, tags) = if total == 0 {
            (Vec::new(), Vec::new())
        } else {
            let cap = (total.saturating_mul(10) / 7).saturating_add(1).max(64);
            let mut slots = vec![EMPTY; cap];
            let mut tags = vec![0u8; total];
            let atomic_slots = AtomicU32::from_mut_slice(&mut slots);
            tags.par_iter_mut().enumerate().for_each(|(rank, tag_out)| {
                let loc = locs[rank];
                let bytes = arenas[loc.stripe_idx()].get(loc.offset());
                let lo = hash64(bytes);
                *tag_out = hash_tag(lo);
                let mut slot = table_slot(lo, cap);
                loop {
                    if atomic_slots[slot]
                        .compare_exchange(EMPTY, rank as u32, Ordering::Relaxed, Ordering::Relaxed)
                        .is_ok()
                    {
                        break;
                    }
                    slot += 1;
                    if slot == cap {
                        slot = 0;
                    }
                }
            });
            (slots, tags)
        };
        Ok(ColorTable {
            base_id,
            arenas,
            locs,
            tags,
            slots,
        })
    }
}

/// Frequency-ranked multi-entry color sets backed directly by the retained stripe chunk arenas
/// with 6-byte ranked locators and a compact non-power-of-two lookup index.
pub(crate) struct ColorTable {
    base_id: u32,
    arenas: Vec<ChunkArena>,
    locs: Vec<RankedLoc>,
    tags: Vec<u8>,
    slots: Vec<u32>,
}

impl ColorTable {
    /// Number of distinct multi-entry color sets.
    pub(crate) fn len(&self) -> usize {
        self.locs.len()
    }

    /// The id of the color set `members`; `scratch` serves this table alone.
    pub(crate) fn id_of(
        &self,
        members: &[u32],
        scratch: &mut SetScratch,
    ) -> Result<u32, IndexError> {
        let SetScratch { bytes, memo } = scratch;
        let slot = match members.len() >= MEMO_LEAST {
            true => match memo.slot(members) {
                (slot, true) => return Ok(memo.slots[slot].1),
                (slot, false) => Some(slot),
            },
            false => None,
        };
        if let Some(singleton) = encode_members(members, self.base_id, bytes)? {
            return Ok(singleton);
        }
        let id = (self.lookup(bytes))
            .ok_or_else(|| IndexError::format("a color set changed between two reads"))?;
        if let Some(slot) = slot {
            memo.keep(slot, members, id);
        }
        Ok(id)
    }

    /// Encoded bytes of the multi-entry color set at `rank`.
    #[inline]
    pub(crate) fn get(&self, rank: usize) -> &[u8] {
        let loc = self.locs[rank];
        self.arenas[loc.stripe_idx()].get(loc.offset())
    }

    /// Iterates all ranked multi-entry color sets in rank order.
    pub(crate) fn sets(&self) -> ColorTableIter<'_> {
        ColorTableIter {
            table: self,
            next: 0,
        }
    }

    /// Frees the hash lookup index once Pass 2A lookups finish, keeping `len()` and `sets()` intact
    /// for writing Sections 3 and 4.
    pub(crate) fn drop_lookup(&mut self) {
        self.slots = Vec::new();
        self.tags = Vec::new();
    }

    /// Looks up the assigned color-set id (`base_id + rank`) of `bytes`, verifying exact byte
    /// equality against the arena.
    fn lookup(&self, bytes: &[u8]) -> Option<u32> {
        let cap = self.slots.len();
        if cap == 0 {
            return None;
        }
        let lo = hash64(bytes);
        let tag = hash_tag(lo);
        let mut slot = table_slot(lo, cap);
        loop {
            let rank = self.slots[slot];
            if rank == EMPTY {
                return None;
            }
            let rank_usize = rank as usize;
            if self.tags[rank_usize] == tag && self.get(rank_usize) == bytes {
                return Some(self.base_id + rank);
            }
            slot += 1;
            if slot == cap {
                slot = 0;
            }
        }
    }
}

/// Singletons use their entry id directly. Shared sets use the same bytes in both passes.
fn encode_members(
    members: &[u32],
    entries: u32,
    scratch: &mut Vec<u8>,
) -> Result<Option<u32>, IndexError> {
    if members.is_empty() || members.iter().any(|&entry| entry >= entries) {
        return Err(IndexError::format("color set"));
    }
    if let [entry] = members {
        return Ok(Some(*entry));
    }
    scratch.clear();
    encode_color_set(members, entries, scratch);
    Ok(None)
}

#[derive(Clone)]
pub(crate) struct ColorTableIter<'a> {
    table: &'a ColorTable,
    next: usize,
}

impl<'a> Iterator for ColorTableIter<'a> {
    type Item = &'a [u8];

    fn next(&mut self) -> Option<Self::Item> {
        if self.next >= self.table.len() {
            return None;
        }
        let bytes = self.table.get(self.next);
        self.next += 1;
        Some(bytes)
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        let left = self.table.len() - self.next;
        (left, Some(left))
    }
}

impl ExactSizeIterator for ColorTableIter<'_> {}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_support::rng;
    use rand::RngExt;

    /// Sets seen again, sets that share a slot of the memo and a memo that starts anew leave the
    /// ranks by count and the ids as they are.
    #[test]
    fn memo_counts_exact() {
        const ENTRIES: u32 = 5_000;
        let mut random = rng(0xc010);
        let sets: Vec<Vec<u32>> = (0..3 * MEMO_SLOTS)
            .map(|_| {
                let length = random.random_range(2..300);
                let mut members: Vec<u32> = (0..length)
                    .map(|_| random.random_range(0..ENTRIES))
                    .collect();
                members.sort_unstable();
                members.dedup();
                members
            })
            .collect();
        assert!(sets.iter().map(Vec::len).sum::<usize>() > MEMO_MEMBERS);
        let mut counts = std::collections::BTreeMap::<&[u32], u64>::new();
        let (mut local, mut bytes) = (LocalColorCounter::default(), Vec::new());
        for _ in 0..20_000 {
            // A few sets make most of the draws, as conserved seeds do.
            let most = [16, sets.len()][random.random_range(0..2)];
            let members = &sets[random.random_range(0..most)];
            *counts.entry(members).or_default() += 1;
            local.count(members, ENTRIES, &mut bytes).unwrap();
        }
        let counter = ColorCounter::new();
        counter.merge_local(local);
        let table = counter.finish(ENTRIES).unwrap();
        assert_eq!(table.len(), counts.len());
        let mut by_id = vec![0; table.len()];
        let mut scratch = SetScratch::default();
        for _ in 0..2 {
            for (members, &count) in &counts {
                let id = table.id_of(members, &mut scratch).unwrap();
                encode_members(members, ENTRIES, &mut bytes).unwrap();
                assert_eq!(table.lookup(&bytes), Some(id));
                by_id[(id - ENTRIES) as usize] = count;
            }
        }
        assert!(by_id.is_sorted_by(|one, next| one >= next && *next > 0));
    }

    /// Oversized sets bypass the memo, and replacing long sets with short ones across slots keeps
    /// total allocated capacity within `MEMO_MEMBERS`.
    #[test]
    fn memo_bounds_capacity() {
        let cap = |memo: &SetMemo| memo.slots.iter().map(|(v, _)| v.capacity()).sum::<usize>();
        let mut memo = SetMemo::default();
        let huge: Vec<u32> = (0..=MEMO_MEMBERS as u32).collect();
        let (slot, hit) = memo.slot(&huge);
        assert!(!hit);
        memo.keep(slot, &huge, 1);
        assert_eq!(cap(&memo), 0);
        assert_eq!(memo.held, 0);
        assert!(!memo.slot(&huge).1);

        let long: Vec<u32> = (0..10_000).collect();
        let short = [1u32, 2, 3];
        for slot in 0..MEMO_SLOTS {
            memo.keep(slot, &long, slot as u32);
            assert_eq!(cap(&memo), memo.held);
            assert!(memo.held <= MEMO_MEMBERS);
            memo.keep(slot, &short, slot as u32);
            assert_eq!(cap(&memo), memo.held);
            assert!(memo.held <= MEMO_MEMBERS);
        }

        let mut grow = SetMemo::default();
        let base: Vec<u32> = (0..140_000).collect();
        let next: Vec<u32> = (0..140_001).collect();
        let (slot, _) = grow.slot(&base);
        grow.keep(slot, &base, 1);
        grow.keep(slot, &next, 2);
        assert_eq!(cap(&grow), grow.held);
        assert!(grow.held <= MEMO_MEMBERS);
    }

    #[test]
    fn arena_counts_ranks_and_looks_up() {
        assert_eq!(std::mem::size_of::<OrderItem>(), 12);
        assert_eq!(std::mem::size_of::<RankedLoc>(), 6);
        let counter = ColorCounter::new();
        (0..8usize).into_par_iter().for_each(|worker| {
            let mut local = LocalColorCounter::default();
            for i in 0..200u32 {
                let bytes = format!("set-{i:03}");
                local.add(bytes.as_bytes(), u64::from((i % 5) + 1));
            }
            if worker % 2 == 0 {
                local.add(b"hot", 50);
            }
            counter.merge_local(local);
        });
        let table = counter.finish(100).unwrap();
        assert_eq!(table.len(), 201);
        // "hot" has count 4 * 50 = 200, highest of all -> rank 0 -> id 100.
        assert_eq!(table.get(0), b"hot");
        assert_eq!(table.lookup(b"hot"), Some(100));
        assert_eq!(table.lookup(b"missing"), None);
        // Every ranked set looks up to its exact base_id + rank and sets() yields them in order.
        let collected: Vec<&[u8]> = table.sets().collect();
        assert_eq!(collected.len(), table.len());
        for (rank, bytes) in collected.iter().enumerate() {
            assert_eq!(table.lookup(bytes), Some(100 + rank as u32));
        }
        // Empty counter produces an empty table cleanly.
        let empty = ColorCounter::new().finish(5).unwrap();
        assert_eq!(empty.len(), 0);
        assert_eq!(empty.lookup(b"x"), None);
        assert_eq!(empty.sets().len(), 0);
        // Overflowing 32-bit color-set id space returns an error instead of wrapping.
        let overflow = ColorCounter::new();
        let mut local = LocalColorCounter::default();
        local.add(b"s1", 1);
        overflow.merge_local(local);
        assert!(overflow.finish(u32::MAX).is_err());
    }

    #[test]
    fn overflow_counts_above_24_and_32_bits_rank_exactly() {
        let counter = ColorCounter::new();
        let mut local = LocalColorCounter::default();
        // Exceeds 24-bit inline count and 32-bit clamped sort key.
        local.add(b"huge-a", u64::from(u32::MAX) + 10);
        local.add(b"huge-b", u64::from(u32::MAX) + 20);
        local.add(b"huge-exact", u64::from(u32::MAX));
        local.add(b"huge-tie-2", COUNT_OVERFLOW + 500);
        local.add(b"huge-tie-1", COUNT_OVERFLOW + 500);
        local.add(b"small", 7);
        // Incremental bump crossing COUNT_OVERFLOW boundary.
        local.add(b"cross", COUNT_OVERFLOW - 2);
        local.add(b"cross", 5);
        counter.merge_local(local);
        let table = counter.finish(10).unwrap();
        let ordered: Vec<&[u8]> = table.sets().collect();
        assert_eq!(
            ordered,
            vec![
                &b"huge-b"[..],
                &b"huge-a"[..],
                &b"huge-exact"[..],
                &b"huge-tie-1"[..],
                &b"huge-tie-2"[..],
                &b"cross"[..],
                &b"small"[..],
            ]
        );
        for (rank, bytes) in ordered.iter().enumerate() {
            assert_eq!(table.lookup(bytes), Some(10 + rank as u32));
        }
    }

    #[test]
    fn chunk_arena_spans() {
        let mut arena = ChunkArena::default();
        let big = vec![0xABu8; CHUNK_BYTES + 128];
        let mut offsets = Vec::new();
        // Fill past one full 4 MiB chunk, append an oversized entry, then another normal entry.
        let sample = vec![0x5Au8; 64 * 1024];
        for _ in 0..70 {
            offsets.push((arena.push(&sample), sample.len(), 0x5Au8));
        }
        offsets.push((arena.push(&big), big.len(), 0xABu8));
        let tail = b"after-big";
        let tail_off = arena.push(tail);
        assert!(arena.chunks.len() >= 4);
        for (off, len, byte) in offsets {
            let got = arena.get(off);
            assert_eq!(got.len(), len);
            assert_eq!(got[0], byte);
            assert_eq!(got[len - 1], byte);
        }
        assert_eq!(arena.get(tail_off), tail);
    }

    #[test]
    fn sets_after_drop() {
        let counter = ColorCounter::new();
        let mut local = LocalColorCounter::default();
        local.add(b"alpha", 3);
        local.add(b"beta", 9);
        local.add(b"gamma", 3);
        counter.merge_local(local);
        let mut table = counter.finish(20).unwrap();
        assert_eq!(table.lookup(b"beta"), Some(20));
        let before: Vec<Vec<u8>> = table.sets().map(<[u8]>::to_vec).collect();
        table.drop_lookup();
        assert_eq!(table.len(), 3);
        assert_eq!(table.lookup(b"beta"), None);
        let after: Vec<Vec<u8>> = table.sets().map(<[u8]>::to_vec).collect();
        assert_eq!(after, before);
        assert_eq!(
            after,
            vec![b"beta".to_vec(), b"alpha".to_vec(), b"gamma".to_vec()]
        );
    }
}
