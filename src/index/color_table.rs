//! Flat byte arena and compact hash table for counting, frequency-ranking, and looking up shared
//! multi-entry color sets without per-set heap allocations.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use crate::FastMap;
use crate::storage::lock;
use integer_encoding::VarInt;
use rayon::prelude::*;
use std::sync::{Mutex, PoisonError};

/// Lock stripes for parallel multi-entry color-set counting.
const COUNT_STRIPES: usize = 64;
/// Sentinel slot value for an empty open-addressing bucket.
const EMPTY: u32 = u32::MAX;
/// Bits reserved for the byte offset inside each stripe's arena (up to 1 TiB per stripe).
const OFFSET_BITS: u32 = 40;
const OFFSET_MASK: u64 = (1u64 << OFFSET_BITS) - 1;
/// Inline count saturation sentinel (24 bits); counts >= this live in `overflow_counts`.
const COUNT_OVERFLOW: u64 = (1u64 << (64 - OFFSET_BITS)) - 1;

/// Computes the 64-bit jamhash of `bytes`.
#[inline]
fn hash64(bytes: &[u8]) -> u64 {
    jamhash::jamhash_bytes(bytes)
}

/// 1-byte high-bits fingerprint stored alongside open-addressing slots to filter arena comparisons.
#[inline]
fn hash_tag(hash: u64) -> u8 {
    (hash >> 56) as u8
}

/// One distinct multi-entry color set stored inside a stripe's flat byte arena during counting.
/// Packed to 16 bytes (down from 40 bytes) so billion-scale shards fit comfortably in RAM.
#[derive(Clone, Copy)]
struct CountEntry {
    hash_lo: u64,
    /// Bits `0..40`: byte offset in `arena` (varint byte length followed by payload bytes).
    /// Bits `40..64`: occurrence count, or `COUNT_OVERFLOW` when stored in `overflow_counts`.
    off_count: u64,
}

impl CountEntry {
    #[inline]
    fn new(hash_lo: u64, offset: u64, count: u64) -> (Self, Option<u64>) {
        debug_assert!(
            offset <= OFFSET_MASK,
            "color-set stripe arena exceeds 1 TiB"
        );
        if count < COUNT_OVERFLOW {
            (
                Self {
                    hash_lo,
                    off_count: offset | (count << OFFSET_BITS),
                },
                None,
            )
        } else {
            (
                Self {
                    hash_lo,
                    off_count: offset | (COUNT_OVERFLOW << OFFSET_BITS),
                },
                Some(count),
            )
        }
    }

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

/// Compact 12-byte sort key used during `ColorCounter::finish` (avoids 16-byte tuple overhead).
#[derive(Clone, Copy)]
struct OrderItem {
    /// Clamped count (`u32::MAX` signals reading the exact `u64` count from the stripe).
    count_u32: u32,
    entry_idx: u32,
    stripe_idx: u16,
}

/// Thread-local multi-entry color-set counter backed by a flat byte arena and a compact
/// open-addressing hash table (exact byte equality is always checked on hash match).
#[derive(Default)]
pub(crate) struct LocalColorCounter {
    arena: Vec<u8>,
    entries: Vec<CountEntry>,
    slots: Vec<u32>,
    overflow_counts: FastMap<u32, u64>,
    payload_bytes: usize,
}

impl LocalColorCounter {
    /// Adds `delta` occurrences of the encoded multi-entry color set `bytes`.
    pub(crate) fn add(&mut self, bytes: &[u8], delta: u64) {
        let lo = hash64(bytes);
        self.add_hashed(bytes, lo, delta);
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

    fn add_hashed(&mut self, bytes: &[u8], lo: u64, delta: u64) {
        if (self.entries.len() + 1) * 10 >= self.slots.len() * 7 {
            let next = (self.slots.len() * 2).max(64);
            self.rehash(next);
        }
        let mask = self.slots.len() - 1;
        let mut slot = (lo as usize) & mask;
        loop {
            let idx = self.slots[slot];
            if idx == EMPTY {
                let entry_idx = self.entries.len() as u32;
                let offset = self.arena.len() as u64;
                let mut len_buf = [0u8; 10];
                let used = (bytes.len() as u64).encode_var(&mut len_buf);
                self.arena.extend_from_slice(&len_buf[..used]);
                self.arena.extend_from_slice(bytes);
                self.payload_bytes += bytes.len();
                let (entry, overflow) = CountEntry::new(lo, offset, delta);
                self.entries.push(entry);
                if let Some(exact) = overflow {
                    self.overflow_counts.insert(entry_idx, exact);
                }
                self.slots[slot] = entry_idx;
                return;
            }
            let entry = &self.entries[idx as usize];
            if entry.hash_lo == lo && self.bytes_of(entry) == bytes {
                let inline = entry.inline_count();
                if inline < COUNT_OVERFLOW {
                    let next = inline.saturating_add(delta);
                    if next < COUNT_OVERFLOW {
                        self.entries[idx as usize].set_inline_count(next);
                    } else {
                        self.entries[idx as usize].set_inline_count(COUNT_OVERFLOW);
                        self.overflow_counts.insert(idx, next);
                    }
                } else {
                    let total = self.overflow_counts.entry(idx).or_insert(COUNT_OVERFLOW);
                    *total = total.saturating_add(delta);
                }
                return;
            }
            slot = (slot + 1) & mask;
        }
    }

    fn rehash(&mut self, capacity: usize) {
        let mut slots = vec![EMPTY; capacity];
        let mask = capacity - 1;
        for (index, entry) in self.entries.iter().enumerate() {
            let mut slot = (entry.hash_lo as usize) & mask;
            while slots[slot] != EMPTY {
                slot = (slot + 1) & mask;
            }
            slots[slot] = index as u32;
        }
        self.slots = slots;
    }

    #[inline]
    fn bytes_of(&self, entry: &CountEntry) -> &[u8] {
        let start = entry.offset();
        let rest = &self.arena[start..];
        let (len, used) = u64::decode_var(rest).expect("valid varint length in color arena");
        &rest[used..used + len as usize]
    }
}

/// Striped concurrent multi-entry color-set counter across 64 independent arenas.
pub(crate) struct ColorCounter {
    stripes: Vec<Mutex<LocalColorCounter>>,
}

impl ColorCounter {
    /// Creates an empty striped counter.
    pub(crate) fn new() -> Self {
        Self {
            stripes: (0..COUNT_STRIPES)
                .map(|_| Mutex::new(LocalColorCounter::default()))
                .collect(),
        }
    }

    /// Merges a thread-local counter into the striped global counter, locking each touched stripe
    /// at most once.
    pub(crate) fn merge_local(&self, local: LocalColorCounter) {
        if local.entries.is_empty() {
            return;
        }
        let mut by_stripe: [Vec<u32>; COUNT_STRIPES] = std::array::from_fn(|_| Vec::new());
        for (index, entry) in local.entries.iter().enumerate() {
            by_stripe[(entry.hash_lo as usize) % COUNT_STRIPES].push(index as u32);
        }
        for (stripe_idx, indices) in by_stripe.into_iter().enumerate() {
            if indices.is_empty() {
                continue;
            }
            let mut stripe = lock(&self.stripes[stripe_idx]);
            for index in indices {
                let entry = &local.entries[index as usize];
                let bytes = local.bytes_of(entry);
                let count = local.count_of(index);
                stripe.add_hashed(bytes, entry.hash_lo, count);
            }
        }
    }

    /// Frequency-ranks all counted multi-entry color sets (descending count, then ascending bytes)
    /// into one compact arena-backed lookup table whose ids start at `base_id`.
    /// Frees intermediate hash tables and stripe arenas in phases to minimize peak RSS.
    pub(crate) fn finish(self, base_id: u32) -> Result<ColorTable, super::IndexError> {
        let mut stripes: Vec<LocalColorCounter> = self
            .stripes
            .into_iter()
            .map(|stripe| stripe.into_inner().unwrap_or_else(PoisonError::into_inner))
            .collect();
        // Phase 1: Drop all counting hash tables immediately before allocating the sort index.
        for stripe in &mut stripes {
            stripe.slots = Vec::new();
        }
        let total: usize = stripes.iter().map(|s| s.entries.len()).sum();
        if total as u64 >= u64::from(EMPTY)
            || u64::from(base_id).saturating_add(total as u64) > u64::from(u32::MAX)
        {
            return Err(super::IndexError::Input(format!(
                "color set ids exceed 32 bits ({base_id} singletons plus {total} shared sets)"
            )));
        }
        let total_bytes: usize = stripes.iter().map(|s| s.payload_bytes).sum();
        let mut order: Vec<OrderItem> = Vec::with_capacity(total);
        for (stripe_idx, stripe) in stripes.iter().enumerate() {
            for entry_idx in 0..stripe.entries.len() {
                let count = stripe.count_of(entry_idx as u32);
                order.push(OrderItem {
                    count_u32: count.min(u64::from(u32::MAX)) as u32,
                    entry_idx: entry_idx as u32,
                    stripe_idx: stripe_idx as u16,
                });
            }
        }
        order.par_sort_unstable_by(|a, b| {
            let cmp = if a.count_u32 == u32::MAX && b.count_u32 == u32::MAX {
                let ca = stripes[a.stripe_idx as usize].count_of(a.entry_idx);
                let cb = stripes[b.stripe_idx as usize].count_of(b.entry_idx);
                cb.cmp(&ca)
            } else {
                b.count_u32.cmp(&a.count_u32)
            };
            cmp.then_with(|| {
                let sa = &stripes[a.stripe_idx as usize];
                let sb = &stripes[b.stripe_idx as usize];
                sa.bytes_of(&sa.entries[a.entry_idx as usize])
                    .cmp(sb.bytes_of(&sb.entries[b.entry_idx as usize]))
            })
        });
        // Phase 2: Materialize compact ranked arena + offsets, then drop stripes and sort index
        // BEFORE allocating the final open-addressing lookup table.
        let mut arena = Vec::with_capacity(total_bytes);
        let mut offsets = Vec::with_capacity(total + 1);
        offsets.push(0u64);
        for item in &order {
            let stripe = &stripes[item.stripe_idx as usize];
            let entry = &stripe.entries[item.entry_idx as usize];
            arena.extend_from_slice(stripe.bytes_of(entry));
            offsets.push(arena.len() as u64);
        }
        drop(order);
        drop(stripes);
        // Phase 3: Build the compact lookup index (slots + 1-byte fingerprints, zero 128-bit hash
        // array) from the finalized arena.
        let (slots, tags) = if total == 0 {
            (Vec::new(), Vec::new())
        } else {
            let cap = (total.saturating_mul(10).div_ceil(7))
                .next_power_of_two()
                .max(64);
            let mut slots = vec![EMPTY; cap];
            let mut tags = vec![0u8; total];
            let mask = cap - 1;
            for rank in 0..total {
                let start = offsets[rank] as usize;
                let end = offsets[rank + 1] as usize;
                let lo = hash64(&arena[start..end]);
                tags[rank] = hash_tag(lo);
                let mut slot = (lo as usize) & mask;
                while slots[slot] != EMPTY {
                    slot = (slot + 1) & mask;
                }
                slots[slot] = rank as u32;
            }
            (slots, tags)
        };
        Ok(ColorTable {
            base_id,
            arena,
            offsets,
            tags,
            slots,
        })
    }
}

/// Frequency-ranked multi-entry color sets stored in one flat byte arena with a compact
/// open-addressing lookup table and 1-byte hash fingerprints.
pub(crate) struct ColorTable {
    base_id: u32,
    arena: Vec<u8>,
    offsets: Vec<u64>,
    tags: Vec<u8>,
    slots: Vec<u32>,
}

impl ColorTable {
    /// Number of distinct multi-entry color sets.
    pub(crate) fn len(&self) -> usize {
        self.tags.len()
    }

    /// Encoded bytes of the multi-entry color set at `rank`.
    #[inline]
    pub(crate) fn get(&self, rank: usize) -> &[u8] {
        let start = self.offsets[rank] as usize;
        let end = self.offsets[rank + 1] as usize;
        &self.arena[start..end]
    }

    /// Iterates all ranked multi-entry color sets in rank order.
    pub(crate) fn sets(&self) -> ColorTableIter<'_> {
        ColorTableIter {
            table: self,
            next: 0,
        }
    }

    /// Looks up the assigned color-set id (`base_id + rank`) of `bytes`, verifying exact byte
    /// equality against the arena.
    pub(crate) fn lookup(&self, bytes: &[u8]) -> Option<u32> {
        if self.slots.is_empty() {
            return None;
        }
        let lo = hash64(bytes);
        let tag = hash_tag(lo);
        let mask = self.slots.len() - 1;
        let mut slot = (lo as usize) & mask;
        loop {
            let rank = self.slots[slot];
            if rank == EMPTY {
                return None;
            }
            let rank_usize = rank as usize;
            if self.tags[rank_usize] == tag && self.get(rank_usize) == bytes {
                return Some(self.base_id + rank);
            }
            slot = (slot + 1) & mask;
        }
    }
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

    #[test]
    fn arena_counts_ranks_and_looks_up() {
        assert_eq!(std::mem::size_of::<CountEntry>(), 16);
        assert_eq!(std::mem::size_of::<OrderItem>(), 12);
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
}
