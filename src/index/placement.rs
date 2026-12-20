//! The placement map of a mixed sample: the contigs that slot packs hold, by pack and slot, and
//! where each other contig starts in the sample's own frames.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::IndexError;
use super::bits::{u32_at, u64_at};
use super::contig_table::{CONTIG_BLOCK, ContigTable};
use std::cell::RefCell;
use std::sync::atomic::{AtomicU64, Ordering};

/// Bytes of the header: contig count, clustered count, then the CRC-32 of both and the body.
const HEAD_BYTES: usize = 20;
/// Bytes of the record of one block of 256 contigs: the local bases and clustered contigs
/// before it, then the mask of its clustered contigs.
const RECORD_BYTES: usize = 44;
const MASK_BYTES: usize = CONTIG_BLOCK / 8;
/// Bits of the slot in one placement; the pack takes the 17 bits above them.
const SLOT_BITS: u32 = 15;
/// Packs of one sample and slots of one pack that a placement can name.
pub(crate) const MAX_PACKS: usize = 1 << (32 - SLOT_BITS);
pub(crate) const MAX_SLOTS: usize = 1 << SLOT_BITS;
/// Direct-mapped per-thread slots caching 256-contig local frame start prefixes.
const LOCAL_SLOTS: usize = 8;

fn next_map_id() -> u64 {
    static NEXT: AtomicU64 = AtomicU64::new(1);
    NEXT.fetch_add(1, Ordering::Relaxed)
}

struct CachedLocal {
    map: u64,
    table: u64,
    block: usize,
    starts: [u64; CONTIG_BLOCK],
}

impl Default for CachedLocal {
    fn default() -> Self {
        Self {
            map: 0,
            table: 0,
            block: 0,
            starts: [0; CONTIG_BLOCK],
        }
    }
}

thread_local! {
    static LOCAL_CACHE: RefCell<Option<Box<[CachedLocal; LOCAL_SLOTS]>>> =
        const { RefCell::new(None) };
}

/// Where a clustered contig lies: its pack, by its place in the sample's list of packs, and its
/// slot there.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) struct Slot {
    pub pack: u32,
    pub slot: u32,
}

/// A checked placement map, kept as its bytes: a lookup reads one block record and one slot.
#[derive(Clone, Debug)]
pub(crate) struct Placement {
    id: u64,
    bytes: Vec<u8>,
    contigs: usize,
}

impl PartialEq for Placement {
    fn eq(&self, other: &Self) -> bool {
        self.contigs == other.contigs && self.bytes == other.bytes
    }
}

impl Eq for Placement {}

impl Placement {
    /// Exact bytes of the map of `contigs` contigs with `placements` of them in slot packs: the
    /// header, a record per block of 256 contigs and a word per placement.
    pub(crate) fn encoded_size(contigs: usize, placements: usize) -> usize {
        HEAD_BYTES + contigs.div_ceil(CONTIG_BLOCK) * RECORD_BYTES + 4 * placements
    }

    /// `encoded_size` in the units of the manifest.
    pub(crate) fn size(contigs: u64, clustered: u64) -> u64 {
        Self::encoded_size(contigs as usize, clustered as usize) as u64
    }

    /// The map of the contigs of `lengths`, each in its slot when it has one; an error when a
    /// pack or slot does not fit a placement.
    pub(crate) fn encode(lengths: &[u64], slots: &[Option<Slot>]) -> Result<Vec<u8>, IndexError> {
        let clustered = slots.iter().flatten().count() as u64;
        let mut bytes = Vec::with_capacity(Self::size(lengths.len() as u64, clustered) as usize);
        bytes.extend_from_slice(&(lengths.len() as u64).to_le_bytes());
        bytes.extend_from_slice(&clustered.to_le_bytes());
        bytes.extend_from_slice(&[0; 4]);
        let mut placed = Vec::with_capacity(4 * clustered as usize);
        let (mut local, mut rank) = (0u64, 0u32);
        for (lengths, slots) in lengths.chunks(CONTIG_BLOCK).zip(slots.chunks(CONTIG_BLOCK)) {
            bytes.extend_from_slice(&local.to_le_bytes());
            bytes.extend_from_slice(&rank.to_le_bytes());
            let mut mask = [0u8; MASK_BYTES];
            for (at, (&length, slot)) in lengths.iter().zip(slots).enumerate() {
                let Some(slot) = slot else {
                    local += length;
                    continue;
                };
                let fits = (slot.pack as usize) < MAX_PACKS && (slot.slot as usize) < MAX_SLOTS;
                rank = (rank.checked_add(1).filter(|_| fits)).ok_or_else(|| {
                    IndexError::Input("a placement names too many packs or slots".into())
                })?;
                mask[at / 8] |= 1 << (at % 8);
                placed.extend_from_slice(&(slot.pack << SLOT_BITS | slot.slot).to_le_bytes());
            }
            bytes.extend_from_slice(&mask);
        }
        bytes.extend_from_slice(&placed);
        let crc = map_crc(&bytes);
        bytes[16..HEAD_BYTES].copy_from_slice(&crc.to_le_bytes());
        Ok(bytes)
    }

    /// Checks the map `bytes` against the contigs of `table`: its size and CRC-32, the local
    /// bases and rank before every block, unused mask bits, the `local_bases` of the frames,
    /// and that every slot names one of `packs` packs.
    pub(crate) fn decode(
        bytes: Vec<u8>,
        table: &ContigTable,
        local_bases: u64,
        packs: usize,
    ) -> Result<Self, IndexError> {
        let wrong = || IndexError::format("placement map");
        let contigs = table.contig_count();
        let head = bytes.get(..HEAD_BYTES).ok_or_else(wrong)?;
        let clustered = (u64_at(head, 8))
            .filter(|&clustered| u64_at(head, 0) == Some(contigs as u64) && clustered <= 1 << 32)
            .ok_or_else(wrong)?;
        if bytes.len() as u64 != Self::size(contigs as u64, clustered) {
            return Err(wrong());
        }
        if u32_at(head, 16) != Some(map_crc(&bytes)) {
            return Err(IndexError::Checksum("placement map".into()));
        }
        let map = Self {
            id: next_map_id(),
            bytes,
            contigs,
        };
        let (mut local, mut rank) = (0u64, 0u64);
        for block in 0..contigs.div_ceil(CONTIG_BLOCK) {
            let (prefix, prior, mask) = map.record(block);
            let used = (contigs - block * CONTIG_BLOCK).min(CONTIG_BLOCK);
            if prefix != local
                || u64::from(prior) != rank
                || (used..CONTIG_BLOCK).any(|at| bit(mask, at))
            {
                return Err(wrong());
            }
            table.block_contigs(block, |contig, range| {
                match bit(mask, contig % CONTIG_BLOCK) {
                    true => rank += 1,
                    false => local += range.end - range.start,
                }
            })?;
        }
        let named = (0..rank as usize).all(|at| (map.slot_at(at).pack as usize) < packs);
        if local != local_bases || rank != clustered || !named {
            return Err(wrong());
        }
        Ok(map)
    }

    /// Contigs in slot packs.
    pub(crate) fn clustered(&self) -> u64 {
        u64_at(&self.bytes, 8).unwrap_or(0)
    }

    /// Bytes that the map takes in memory.
    pub(crate) fn memory_bytes(&self) -> usize {
        size_of::<Self>() + self.bytes.len()
    }

    /// The slot of a contig, or `None` when the sample's own frames hold it.
    pub(crate) fn slot(&self, contig: usize) -> Option<Slot> {
        if contig >= self.contigs {
            return None;
        }
        let (_, prior, mask) = self.record(contig / CONTIG_BLOCK);
        let at = contig % CONTIG_BLOCK;
        if !bit(mask, at) {
            return None;
        }
        let whole: u32 = mask[..at / 8].iter().map(|byte| byte.count_ones()).sum();
        let part = (mask[at / 8] & ((1u8 << (at % 8)) - 1)).count_ones();
        Some(self.slot_at((prior + whole + part) as usize))
    }

    /// Where a contig that the frames hold starts there: the local bases before its block and
    /// those of the local contigs before it in its block.
    pub(crate) fn local_start(
        &self,
        table: &ContigTable,
        contig: usize,
    ) -> Result<u64, IndexError> {
        if contig >= self.contigs {
            return Err(IndexError::Input(format!(
                "contig {contig} is not in this entry"
            )));
        }
        let block = contig / CONTIG_BLOCK;
        let offset = contig % CONTIG_BLOCK;
        let table_id = table.cache_id();
        let slot = (self.id.wrapping_mul(0x9e37_79b9) as usize ^ block) & (LOCAL_SLOTS - 1);
        LOCAL_CACHE.with_borrow_mut(|cache| {
            let slots = cache
                .get_or_insert_with(|| Box::new(std::array::from_fn(|_| CachedLocal::default())));
            let entry = &mut slots[slot];
            if entry.map != self.id || entry.table != table_id || entry.block != block {
                let (mut acc, _, mask) = self.record(block);
                table.with_block(block, |starts| {
                    let used = starts.len() - 1;
                    for (word_idx, chunk) in mask.chunks_exact(8).enumerate() {
                        let base = word_idx * 64;
                        if base >= used {
                            break;
                        }
                        let bits = u64::from_le_bytes(chunk.try_into().unwrap());
                        let end = (base + 64).min(used);
                        for i in base..end {
                            entry.starts[i] = acc;
                            let local = u64::from(((bits >> (i - base)) & 1) == 0);
                            acc += (starts[i + 1] - starts[i]) * local;
                        }
                    }
                })?;
                entry.map = self.id;
                entry.table = table_id;
                entry.block = block;
            }
            Ok(entry.starts[offset])
        })
    }

    /// The local bases and rank before a block, and its mask.
    fn record(&self, block: usize) -> (u64, u32, &[u8]) {
        let at = HEAD_BYTES + block * RECORD_BYTES;
        let prefix = u64_at(&self.bytes, at).unwrap_or(0);
        let prior = u32_at(&self.bytes, at + 8).unwrap_or(0);
        (prefix, prior, &self.bytes[at + 12..at + 12 + MASK_BYTES])
    }

    /// The slot of the clustered contig of rank `rank`.
    fn slot_at(&self, rank: usize) -> Slot {
        let records = self.contigs.div_ceil(CONTIG_BLOCK) * RECORD_BYTES;
        let value = u32_at(&self.bytes, HEAD_BYTES + records + 4 * rank).unwrap_or(0);
        let slot = value & (MAX_SLOTS as u32 - 1);
        Slot {
            pack: value >> SLOT_BITS,
            slot,
        }
    }
}

/// Whether bit `at` of a block mask is set.
fn bit(mask: &[u8], at: usize) -> bool {
    (mask[at / 8] >> (at % 8)) & 1 == 1
}

/// The CRC-32 of the counts and the body of a map, past its own field.
fn map_crc(bytes: &[u8]) -> u32 {
    let mut hasher = crc32fast::Hasher::new();
    hasher.update(&bytes[..16]);
    hasher.update(&bytes[HEAD_BYTES..]);
    hasher.finalize()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::index::contig_table::Run;

    /// A table of these lengths with one run, and slots for every third contig.
    fn mapped(lengths: &[u64]) -> (ContigTable, Vec<Option<Slot>>) {
        let run = Run {
            start: 3,
            length: 2,
            byte: b'N',
        };
        let table = ContigTable::new(lengths.iter().copied(), vec![run]);
        let slots = (0..lengths.len())
            .map(|at| {
                let slot = at as u32 % MAX_SLOTS as u32;
                (at % 3 == 1).then_some(Slot {
                    pack: at as u32 % 5,
                    slot,
                })
            })
            .collect();
        (table, slots)
    }

    /// Maps of every block shape round-trip: each contig finds its slot or its local start, and
    /// the size is exactly 20 + 44 per block + 4 per clustered contig.
    #[test]
    fn placement_round_trip() {
        for count in [1usize, 255, 256, 257, 700] {
            let lengths: Vec<u64> = (0..count as u64).map(|at| (at * 37) % 900).collect();
            let (table, slots) = mapped(&lengths);
            let bytes = Placement::encode(&lengths, &slots).unwrap();
            let clustered = slots.iter().flatten().count() as u64;
            assert_eq!(
                bytes.len() as u64,
                20 + 44 * count.div_ceil(256) as u64 + 4 * clustered
            );
            let size = Placement::encoded_size(count, clustered as usize);
            assert_eq!(size, bytes.len());
            let local: u64 = (lengths.iter().zip(&slots))
                .filter(|(_, slot)| slot.is_none())
                .map(|(length, _)| length)
                .sum();
            let map = Placement::decode(bytes, &table, local, 5).unwrap();
            assert_eq!(map.clustered(), clustered);
            let mut start = 0;
            for (contig, (&length, slot)) in lengths.iter().zip(&slots).enumerate() {
                assert_eq!(map.slot(contig), *slot);
                if slot.is_none() {
                    assert_eq!(map.local_start(&table, contig).unwrap(), start);
                    start += length;
                }
            }
            assert_eq!(map.slot(count), None);
        }
    }

    /// Damaged counts, prefixes, ranks, unused mask bits, totals, packs and checksums are refused.
    #[test]
    fn placement_rejects_damage() {
        let lengths: Vec<u64> = (0..300).map(|at| 100 + at).collect();
        let (table, slots) = mapped(&lengths);
        let bytes = Placement::encode(&lengths, &slots).unwrap();
        let local: u64 = (lengths.iter().zip(&slots))
            .filter(|(_, slot)| slot.is_none())
            .map(|(length, _)| length)
            .sum();
        assert!(Placement::decode(bytes.clone(), &table, local, 5).is_ok());
        assert!(Placement::decode(bytes.clone(), &table, local + 1, 5).is_err());
        assert!(Placement::decode(bytes.clone(), &table, local, 4).is_err());
        let mut short = bytes.clone();
        short.pop();
        assert!(Placement::decode(short, &table, local, 5).is_err());
        let resealed = |mut bytes: Vec<u8>, at: usize, flip: u8| {
            bytes[at] ^= flip;
            let crc = map_crc(&bytes);
            bytes[16..20].copy_from_slice(&crc.to_le_bytes());
            bytes
        };
        let second = HEAD_BYTES + RECORD_BYTES;
        let last_mask = second + 12 + MASK_BYTES - 1;
        for (at, flip) in [
            (0, 1),
            (8, 1),
            (second, 1),
            (second + 8, 1),
            (last_mask, 0x80),
        ] {
            let damaged = resealed(bytes.clone(), at, flip);
            assert!(matches!(
                Placement::decode(damaged, &table, local, 5),
                Err(IndexError::Format(_))
            ));
        }
        let mut damaged = bytes.clone();
        *damaged.last_mut().unwrap() ^= 1;
        assert!(matches!(
            Placement::decode(damaged, &table, local, 5),
            Err(IndexError::Checksum(_))
        ));
        let max_slot = [Some(Slot {
            pack: MAX_PACKS as u32 - 1,
            slot: MAX_SLOTS as u32 - 1,
        })];
        let edge_table = ContigTable::new([5], Vec::new());
        let edge = Placement::encode(&[5], &max_slot).unwrap();
        let edge_map = Placement::decode(edge, &edge_table, 0, MAX_PACKS).unwrap();
        assert_eq!(edge_map.slot(0), max_slot[0]);
        let too_far = [Some(Slot {
            pack: MAX_PACKS as u32,
            slot: 0,
        })];
        assert!(Placement::encode(&[5], &too_far).is_err());
        let too_many = [Some(Slot {
            pack: 0,
            slot: MAX_SLOTS as u32,
        })];
        assert!(Placement::encode(&[5], &too_many).is_err());
    }
}
