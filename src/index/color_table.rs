//! Flat byte arena and 128-bit hash table for counting, frequency-ranking, and looking up shared
//! multi-entry color sets without per-set heap allocations.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use crate::storage::lock;
use rayon::prelude::*;
use std::hash::Hasher;
use std::sync::{Mutex, PoisonError};

/// Lock stripes for parallel multi-entry color-set counting.
const COUNT_STRIPES: usize = 64;
/// Seed for the high 64 bits of the 128-bit jamhash key.
const HIGH_HASH_SEED: u64 = 0x9e37_79b9_7f4a_7c15;
/// Sentinel slot value for an empty open-addressing bucket.
const EMPTY: u32 = u32::MAX;

/// Computes a 128-bit jamhash `(lo, hi)` of `bytes`.
#[inline]
fn hash128(bytes: &[u8]) -> (u64, u64) {
    let lo = jamhash::jamhash_bytes(bytes);
    let mut hasher = jamhash::JamHasher::new_with_seed(HIGH_HASH_SEED);
    hasher.write(bytes);
    (lo, hasher.finish())
}

/// One distinct multi-entry color set stored inside a flat byte arena during counting.
#[derive(Clone, Copy)]
struct CountEntry {
    hash_lo: u64,
    hash_hi: u64,
    offset: u64,
    len: u32,
    count: u64,
}

/// Thread-local multi-entry color-set counter backed by a flat byte arena and an open-addressing
/// 128-bit hash table (exact byte equality is always checked on hash match).
#[derive(Default)]
pub(crate) struct LocalColorCounter {
    arena: Vec<u8>,
    entries: Vec<CountEntry>,
    slots: Vec<u32>,
}

impl LocalColorCounter {
    /// Adds `delta` occurrences of the encoded multi-entry color set `bytes`.
    pub(crate) fn add(&mut self, bytes: &[u8], delta: u64) {
        let (lo, hi) = hash128(bytes);
        self.add_hashed(bytes, lo, hi, delta);
    }

    fn add_hashed(&mut self, bytes: &[u8], lo: u64, hi: u64, delta: u64) {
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
                self.arena.extend_from_slice(bytes);
                self.entries.push(CountEntry {
                    hash_lo: lo,
                    hash_hi: hi,
                    offset,
                    len: bytes.len() as u32,
                    count: delta,
                });
                self.slots[slot] = entry_idx;
                return;
            }
            let entry = &mut self.entries[idx as usize];
            if entry.hash_lo == lo && entry.hash_hi == hi && entry.len as usize == bytes.len() {
                let start = entry.offset as usize;
                if &self.arena[start..start + bytes.len()] == bytes {
                    entry.count += delta;
                    return;
                }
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
        let start = entry.offset as usize;
        &self.arena[start..start + entry.len as usize]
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
        let mut by_stripe: [Vec<usize>; COUNT_STRIPES] = std::array::from_fn(|_| Vec::new());
        for (index, entry) in local.entries.iter().enumerate() {
            by_stripe[(entry.hash_lo as usize) % COUNT_STRIPES].push(index);
        }
        for (stripe_idx, indices) in by_stripe.into_iter().enumerate() {
            if indices.is_empty() {
                continue;
            }
            let mut stripe = lock(&self.stripes[stripe_idx]);
            for index in indices {
                let entry = &local.entries[index];
                let bytes = local.bytes_of(entry);
                stripe.add_hashed(bytes, entry.hash_lo, entry.hash_hi, entry.count);
            }
        }
    }

    /// Frequency-ranks all counted multi-entry color sets (descending count, then ascending bytes)
    /// into one compact arena-backed lookup table whose ids start at `base_id`.
    pub(crate) fn finish(self, base_id: u32) -> Result<ColorTable, super::IndexError> {
        let stripes: Vec<LocalColorCounter> = self
            .stripes
            .into_iter()
            .map(|stripe| stripe.into_inner().unwrap_or_else(PoisonError::into_inner))
            .collect();
        let total: usize = stripes.iter().map(|s| s.entries.len()).sum();
        if total as u64 >= u64::from(EMPTY)
            || u64::from(base_id).saturating_add(total as u64) > u64::from(u32::MAX)
        {
            return Err(super::IndexError::Input(format!(
                "color set ids exceed 32 bits ({base_id} singletons plus {total} shared sets)"
            )));
        }
        let total_bytes: usize = stripes.iter().map(|s| s.arena.len()).sum();
        let mut order: Vec<(u64, u16, u32)> = Vec::with_capacity(total);
        for (stripe_idx, stripe) in stripes.iter().enumerate() {
            for (entry_idx, entry) in stripe.entries.iter().enumerate() {
                order.push((entry.count, stripe_idx as u16, entry_idx as u32));
            }
        }
        order.par_sort_unstable_by(|a, b| {
            b.0.cmp(&a.0).then_with(|| {
                let sa = &stripes[a.1 as usize];
                let sb = &stripes[b.1 as usize];
                sa.bytes_of(&sa.entries[a.2 as usize])
                    .cmp(sb.bytes_of(&sb.entries[b.2 as usize]))
            })
        });
        let mut arena = Vec::with_capacity(total_bytes);
        let mut offsets = Vec::with_capacity(total + 1);
        let mut hashes = Vec::with_capacity(total);
        offsets.push(0u64);
        for (_, stripe_idx, entry_idx) in order {
            let stripe = &stripes[stripe_idx as usize];
            let entry = &stripe.entries[entry_idx as usize];
            arena.extend_from_slice(stripe.bytes_of(entry));
            offsets.push(arena.len() as u64);
            hashes.push((entry.hash_lo, entry.hash_hi));
        }
        let slots = if total == 0 {
            Vec::new()
        } else {
            let cap = (total.saturating_mul(10).div_ceil(7))
                .next_power_of_two()
                .max(64);
            let mut slots = vec![EMPTY; cap];
            let mask = cap - 1;
            for (rank, &(lo, _)) in hashes.iter().enumerate() {
                let mut slot = (lo as usize) & mask;
                while slots[slot] != EMPTY {
                    slot = (slot + 1) & mask;
                }
                slots[slot] = rank as u32;
            }
            slots
        };
        Ok(ColorTable {
            base_id,
            arena,
            offsets,
            hashes,
            slots,
        })
    }
}

/// Frequency-ranked multi-entry color sets stored in one flat byte arena with a 128-bit
/// open-addressing lookup table.
pub(crate) struct ColorTable {
    base_id: u32,
    arena: Vec<u8>,
    offsets: Vec<u64>,
    hashes: Vec<(u64, u64)>,
    slots: Vec<u32>,
}

impl ColorTable {
    /// Number of distinct multi-entry color sets.
    pub(crate) fn len(&self) -> usize {
        self.hashes.len()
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
        let (lo, hi) = hash128(bytes);
        let mask = self.slots.len() - 1;
        let mut slot = (lo as usize) & mask;
        loop {
            let rank = self.slots[slot];
            if rank == EMPTY {
                return None;
            }
            let rank_usize = rank as usize;
            if self.hashes[rank_usize] == (lo, hi) && self.get(rank_usize) == bytes {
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
}
