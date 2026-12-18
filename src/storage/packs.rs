//! Packs of the block cache's disk level: evicted blocks written in groups that fill whole disk
//! pages by one writer task, and loads of the packs back into RAM.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::cache::BlockKey;
use super::pack_index::PackIndex;
use super::{StorageError, lock};
use crate::FastMap;
use foyer::{
    Event, EventListener, HybridCache, HybridCacheEntry, HybridCacheProperties, Load, Location,
};
use hashbrown::hash_map::Entry;
use std::collections::VecDeque;
use std::ops::Range;
use std::path::Path;
use std::sync::atomic::{AtomicU32, AtomicU64, Ordering};
use std::sync::{Arc, Mutex};
use tokio::sync::{Notify, Semaphore};

/// Blocks join a pack until it holds this many bytes. Foyer rounds each entry with its header
/// and key up to 4 KiB pages: 31 blocks of 4 KiB and their directory fill 32 pages, 1.032 times
/// their bytes, where a block of its own takes two pages.
const PACK_BYTES: usize = 124 << 10;
/// Most blocks of one pack, so that blocks smaller than 4 KiB keep a short directory.
const PACK_SLOTS: usize = 255;
/// Bytes of one directory record: the key of a block and its length.
const RECORD_BYTES: usize = BlockKey::BYTES + 4;

type Blocks = HybridCache<BlockKey, Vec<u8>>;
type Block = HybridCacheEntry<BlockKey, Vec<u8>>;

/// What the disk level wrote, so that lost writes show instead of passing silently.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct DiskCounts {
    /// Blocks written to the disk level in packs.
    pub packed: u64,
    /// Packs written.
    pub packs: u64,
    /// Evicted blocks not written because the write queue was full.
    pub dropped: u64,
    /// Packs written by this process that the disk level no longer held when it closed, as it
    /// made room for newer ones.
    pub missing: u64,
}

/// Blocks evicted from RAM on their way to the disk level in packs, and the index of the packs
/// written. One writer task enqueues the packs and waits for foyer's writers between batches,
/// so its queue never overflows and drops them.
pub(super) struct Packs {
    index: PackIndex,
    queue: Mutex<Queue>,
    /// Wakes the writer task.
    wake: Notify,
    /// Wakes waiters when no pack waits to be written.
    idle: Notify,
    /// Packs being loaded, so a second lookup waits instead of reading the pack again.
    loading: Mutex<FastMap<u32, Arc<Semaphore>>>,
    /// Bytes of evicted blocks that may wait; more are dropped, except while closing.
    limit: usize,
    /// Bytes the writer enqueues before it waits for foyer's writers: half their buffers.
    budget: usize,
    /// Packs that fit the disk level. A block of a pack in the older half is written again when
    /// it leaves RAM, so blocks still in use outlive the pack.
    capacity: u32,
    next: AtomicU32,
    first: u32,
    packed: AtomicU64,
    packs: AtomicU64,
    dropped: AtomicU64,
}

#[derive(Default)]
struct Queue {
    /// Evicted blocks not yet in a written pack, so lookups still find them.
    waiting: FastMap<BlockKey, Vec<u8>>,
    open: Vec<BlockKey>,
    open_bytes: usize,
    ready: VecDeque<Vec<BlockKey>>,
    /// Bytes of ready packs and of the pack being written.
    pending: usize,
    closing: bool,
    stopped: bool,
}

impl Packs {
    /// Packs for a disk level of `disk_bytes` in `directory`, with the index that the last
    /// process saved there, and write buffers of `buffers` bytes.
    pub(super) fn open(directory: &Path, disk_bytes: u64, buffers: u64) -> Arc<Self> {
        let (index, next) = PackIndex::open(directory);
        let buffers = usize::try_from(buffers).unwrap_or(usize::MAX);
        Arc::new(Self {
            index,
            queue: Mutex::default(),
            wake: Notify::new(),
            idle: Notify::new(),
            loading: Mutex::default(),
            limit: buffers,
            budget: buffers / 2,
            capacity: u32::try_from(disk_bytes / (PACK_BYTES as u64 + 4096)).unwrap_or(u32::MAX),
            next: AtomicU32::new(next),
            first: next,
            packed: AtomicU64::new(0),
            packs: AtomicU64::new(0),
            dropped: AtomicU64::new(0),
        })
    }

    /// The listener that takes the blocks that leave RAM.
    pub(super) fn listener(self: &Arc<Self>) -> Arc<Evictions> {
        Arc::new(Evictions(Arc::clone(self)))
    }

    /// Bytes to evict at once while closing, half of what may wait.
    pub(super) fn step(&self) -> usize {
        (self.limit / 2).max(1)
    }

    /// Writes the ready packs until stopped. Runs as one task per cache.
    pub(super) async fn run(self: Arc<Self>, blocks: Blocks) {
        let mut since_wait = 0;
        loop {
            let next = {
                let mut queue = lock(&self.queue);
                match queue.ready.pop_front() {
                    Some(keys) => {
                        let keys: Vec<_> = (keys.into_iter())
                            .filter_map(|key| Some((key, queue.waiting.get(&key)?)))
                            .collect();
                        let bytes = encode(&keys);
                        Some((
                            bytes,
                            keys.into_iter().map(|(key, _)| key).collect::<Vec<_>>(),
                        ))
                    }
                    None if queue.stopped => return,
                    None => None,
                }
            };
            let Some((bytes, keys)) = next else {
                self.wake.notified().await;
                continue;
            };
            if since_wait > 0 && since_wait + bytes.len() > self.budget {
                blocks.storage().wait().await;
                since_wait = 0;
            }
            since_wait += bytes.len();
            let pack = self.next.fetch_add(1, Ordering::Relaxed);
            let disk_only = HybridCacheProperties::default().with_location(Location::OnDisk);
            drop(blocks.insert_with_properties(pack_key(pack), bytes, disk_only));
            for key in &keys {
                self.index.insert(key, pack);
            }
            self.packed.fetch_add(keys.len() as u64, Ordering::Relaxed);
            self.packs.fetch_add(1, Ordering::Relaxed);
            let mut queue = lock(&self.queue);
            for key in &keys {
                if let Some(block) = queue.waiting.remove(key) {
                    queue.pending -= block.len();
                }
            }
            let idle = queue.pending == 0;
            drop(queue);
            if idle {
                self.idle.notify_waiters();
            }
        }
    }

    /// Takes a block that left RAM, unless it lies in a recent pack or waits already.
    fn push(&self, key: &BlockKey, block: &[u8]) {
        if key.is_pack() || self.index.get(key).is_some_and(|pack| !self.is_old(pack)) {
            return;
        }
        let mut queue = lock(&self.queue);
        if queue.stopped || queue.waiting.contains_key(key) {
            return;
        }
        if !queue.closing && queue.pending + queue.open_bytes + block.len() > self.limit {
            self.dropped.fetch_add(1, Ordering::Relaxed);
            return;
        }
        queue.waiting.insert(*key, block.to_vec());
        queue.open.push(*key);
        queue.open_bytes += block.len();
        if queue.open_bytes >= PACK_BYTES || queue.open.len() >= PACK_SLOTS {
            Self::close_open(&mut queue);
            drop(queue);
            self.wake.notify_one();
        }
    }

    /// Moves the open pack to the ready ones.
    fn close_open(queue: &mut Queue) {
        let keys = std::mem::take(&mut queue.open);
        queue.pending += std::mem::take(&mut queue.open_bytes);
        queue.ready.push_back(keys);
    }

    /// Waits until no pack waits to be written. The open pack is not waited for.
    pub(super) async fn drained(&self) {
        loop {
            let idle = self.idle.notified();
            tokio::pin!(idle);
            idle.as_mut().enable();
            if lock(&self.queue).pending == 0 {
                return;
            }
            idle.await;
        }
    }

    /// Keeps every evicted block from now on, however many wait.
    pub(super) fn begin_close(&self) {
        lock(&self.queue).closing = true;
    }

    /// Makes the open pack ready, so that it is written however few blocks it has.
    pub(super) fn seal(&self) {
        let mut queue = lock(&self.queue);
        if !queue.open.is_empty() {
            Self::close_open(&mut queue);
            drop(queue);
            self.wake.notify_one();
        }
    }

    /// Ends the writer task once the ready packs are written; later evictions are not kept.
    pub(super) fn stop(&self) {
        lock(&self.queue).stopped = true;
        self.wake.notify_one();
    }

    /// The counts so far, and how many of the packs written by this process the disk level no
    /// longer holds. Prunes index entries of such packs and saves the index for the next run.
    pub(super) fn finish(&self, blocks: &Blocks) -> Result<DiskCounts, StorageError> {
        let mut alive = FastMap::<u32, bool>::default();
        let mut holds = |pack: u32| {
            *(alive.entry(pack)).or_insert_with(|| blocks.storage().may_contains(&pack_key(pack)))
        };
        let (mut pack, next, mut missing) = (self.first, self.next.load(Ordering::Relaxed), 0);
        while pack != next {
            missing += u64::from(!holds(pack));
            pack = pack.wrapping_add(1);
        }
        self.index.retain(holds);
        self.index.save(next)?;
        Ok(DiskCounts {
            missing,
            ..self.counts()
        })
    }

    /// What was written and dropped so far.
    pub(super) fn counts(&self) -> DiskCounts {
        DiskCounts {
            packed: self.packed.load(Ordering::Relaxed),
            packs: self.packs.load(Ordering::Relaxed),
            dropped: self.dropped.load(Ordering::Relaxed),
            missing: 0,
        }
    }

    /// Finds `key` among the evicted blocks still waiting, or loads its pack from the disk level
    /// and puts every block of the pack into RAM. A lookup of a pack being loaded waits for that
    /// load instead of reading the pack again.
    pub(super) async fn load(&self, blocks: &Blocks, key: BlockKey) -> Option<Block> {
        // A lookup that waited for another's load of its pack tries once more, as RAM may have
        // dropped the block again before it looked.
        for _ in 0..2 {
            let Some(pack) = self.index.get(&key) else {
                let block = lock(&self.queue).waiting.get(&key).cloned()?;
                return Some(blocks.insert_with_properties(key, block, in_memory()));
            };
            let claim = match lock(&self.loading).entry(pack) {
                Entry::Occupied(other) => Err(Arc::clone(other.get())),
                Entry::Vacant(place) => Ok(Arc::clone(place.insert(Arc::new(Semaphore::new(0))))),
            };
            match claim {
                Ok(done) => return self.unpack(blocks, key, pack, done).await,
                Err(other) => {
                    let _ = other.acquire().await;
                    if let Some(block) = blocks.memory().get(&key) {
                        return Some(block);
                    }
                }
            }
        }
        None
    }

    /// Reads `pack` from the disk level and puts its blocks into RAM; gives the block `key`.
    async fn unpack(
        &self,
        blocks: &Blocks,
        key: BlockKey,
        pack: u32,
        done: Arc<Semaphore>,
    ) -> Option<Block> {
        let _loading = Loading {
            packs: self,
            pack,
            done,
        };
        let bytes = match blocks.storage().load(&pack_key(pack)).await {
            Ok(Load::Entry { value, .. }) => value,
            Ok(Load::Piece { piece, .. }) => piece.value().clone(),
            Ok(Load::Throttled) => return None,
            Ok(Load::Miss) | Err(_) => {
                self.forget(&key);
                return None;
            }
        };
        let old = self.is_old(pack);
        let mut found = None;
        for (block, range) in entries(&bytes) {
            if old {
                self.forget(&block);
            }
            let entry = blocks.insert_with_properties(block, bytes[range].to_vec(), in_memory());
            if block == key {
                found = Some(entry);
            }
        }
        if found.is_none() {
            self.forget(&key);
        }
        found
    }

    /// Forgets where `key` was written, for example after its file was replaced.
    pub(super) fn forget(&self, key: &BlockKey) {
        self.index.remove(key);
    }

    /// Whether `pack` lies in the older half of what fits the disk level, so it leaves soon.
    fn is_old(&self, pack: u32) -> bool {
        self.next.load(Ordering::Relaxed).wrapping_sub(pack) > self.capacity / 2
    }
}

/// Passes the blocks that leave RAM to the packs.
pub(super) struct Evictions(Arc<Packs>);

impl EventListener for Evictions {
    type Key = BlockKey;
    type Value = Vec<u8>;

    fn on_leave(&self, reason: Event, key: &BlockKey, block: &Vec<u8>) {
        if reason == Event::Evict {
            self.0.push(key, block);
        }
    }
}

/// A load of a pack. Dropping it, also after an error, wakes the lookups that wait for it.
struct Loading<'a> {
    packs: &'a Packs,
    pack: u32,
    done: Arc<Semaphore>,
}

impl Drop for Loading<'_> {
    fn drop(&mut self) {
        lock(&self.packs.loading).remove(&self.pack);
        self.done.close();
    }
}

/// Blocks in RAM are written by the packs only, never one by one by foyer.
pub(super) fn in_memory() -> HybridCacheProperties {
    HybridCacheProperties::default().with_location(Location::InMem)
}

fn pack_key(pack: u32) -> BlockKey {
    BlockKey {
        file: [0; 32],
        version: 0,
        block_bytes: 0,
        block: u64::from(pack),
    }
}

/// A pack: the number of blocks, a record of the key and length of each, then their bytes.
fn encode(blocks: &[(BlockKey, &Vec<u8>)]) -> Vec<u8> {
    let payload: usize = blocks.iter().map(|(_, block)| block.len()).sum();
    let mut bytes = Vec::with_capacity(2 + blocks.len() * RECORD_BYTES + payload);
    bytes.extend_from_slice(&(blocks.len() as u16).to_le_bytes());
    for (key, block) in blocks {
        bytes.extend_from_slice(&key.to_bytes());
        bytes.extend_from_slice(&(block.len() as u32).to_le_bytes());
    }
    for (_, block) in blocks {
        bytes.extend_from_slice(block);
    }
    bytes
}

/// The blocks of a pack and where their bytes lie in it; none for a pack that does not parse
/// whole, so that its blocks miss.
fn entries(pack: &[u8]) -> Vec<(BlockKey, Range<usize>)> {
    let Some((count, rest)) = pack.split_first_chunk::<2>() else {
        return Vec::new();
    };
    let directory = usize::from(u16::from_le_bytes(*count)) * RECORD_BYTES;
    let Some(records) = rest.get(..directory) else {
        return Vec::new();
    };
    let mut at = 2 + directory;
    let mut found = Vec::with_capacity(directory / RECORD_BYTES);
    for record in records.as_chunks::<RECORD_BYTES>().0 {
        let Some((key, length)) = record.split_first_chunk::<{ BlockKey::BYTES }>() else {
            return Vec::new();
        };
        let Ok(length) = <[u8; 4]>::try_from(length) else {
            return Vec::new();
        };
        let end = at.checked_add(u32::from_le_bytes(length) as usize);
        let Some(end) = end.filter(|&end| end <= pack.len()) else {
            return Vec::new();
        };
        found.push((BlockKey::from_bytes(key), at..end));
        at = end;
    }
    // The blocks fill the rest of the pack exactly, else it was damaged.
    if at != pack.len() {
        return Vec::new();
    }
    found
}

#[cfg(test)]
mod tests {
    use super::*;
    use foyer::{
        BlockEngineConfig, DeviceBuilder, FsDeviceBuilder, HybridCacheBuilder, PsyncIoEngineConfig,
        Spawner,
    };

    fn key(block: u64) -> BlockKey {
        BlockKey {
            file: [7; 32],
            version: 3,
            block_bytes: 4096,
            block,
        }
    }

    /// 31 blocks of 4 KiB with their directory, foyer's 36-byte header, the key and the length
    /// of the value fill 32 pages of 4 KiB: within 1.05 times the bytes of the blocks.
    #[test]
    fn packs_fill_pages() {
        let keys: Vec<_> = (0..31).map(key).collect();
        let blocks: Vec<Vec<u8>> = (0..31u8).map(|at| vec![at; 4096]).collect();
        assert_eq!(31 * 4096, PACK_BYTES);
        let pairs: Vec<_> = keys.iter().copied().zip(&blocks).collect();
        let pack = encode(&pairs);
        let stored = 36 + BlockKey::BYTES + 8 + pack.len();
        assert_eq!(stored.div_ceil(4096), 32);
        let pages = stored.div_ceil(4096) * 4096;
        assert!(pages as f64 / PACK_BYTES as f64 <= 1.05);
        let found = entries(&pack);
        assert_eq!(found.len(), 31);
        for ((block, range), (key, bytes)) in found.iter().zip(keys.iter().zip(&blocks)) {
            assert_eq!(block, key);
            assert_eq!(&pack[range.clone()], &bytes[..]);
        }
        assert!(entries(&pack[..pack.len() - 1]).is_empty());
        assert!(entries(&[]).is_empty());
    }

    /// A pack with bytes past its last block, a cut directory or a block past its end gives no
    /// block. Loaded from the disk level, such a pack misses and its block is forgotten, while a
    /// whole pack gives its block.
    #[test]
    fn damaged_packs_miss() {
        let block = vec![5u8; 100];
        let pack = encode(&[(key(1), &block), (key(2), &block)]);
        assert_eq!(entries(&pack).len(), 2);
        let mut trailing = pack.clone();
        trailing.push(0);
        assert!(entries(&trailing).is_empty());
        assert!(entries(&pack[..2 + RECORD_BYTES]).is_empty());
        let mut long = pack.clone();
        long[2 + BlockKey::BYTES..2 + RECORD_BYTES].copy_from_slice(&u32::MAX.to_le_bytes());
        assert!(entries(&long).is_empty());
        let directory = tempfile::tempdir().unwrap();
        let runtime = crate::test_support::runtime();
        let packs = Packs::open(directory.path(), 64 << 20, 1 << 20);
        let device = FsDeviceBuilder::new(directory.path())
            .with_capacity(64 << 20)
            .build()
            .unwrap();
        let storage = HybridCacheBuilder::new()
            .memory(1 << 20)
            .storage()
            .with_spawner(Spawner::from(runtime.clone()))
            .with_io_engine_config(PsyncIoEngineConfig::new())
            .with_engine_config(BlockEngineConfig::new(device));
        let blocks: Blocks = runtime.block_on(storage.build()).unwrap();
        let disk_only = || HybridCacheProperties::default().with_location(Location::OnDisk);
        let whole = encode(&[(key(1), &block)]);
        drop(blocks.insert_with_properties(pack_key(8), whole, disk_only()));
        drop(blocks.insert_with_properties(pack_key(9), trailing, disk_only()));
        runtime.block_on(blocks.storage().wait());
        let stored = runtime.block_on(blocks.storage().load(&pack_key(9)));
        let length = pack.len() + 1;
        assert!(matches!(stored, Ok(Load::Entry { value, .. }) if value.len() == length));
        packs.index.insert(&key(1), 8);
        packs.index.insert(&key(2), 9);
        let whole = runtime.block_on(packs.load(&blocks, key(1)));
        assert_eq!(whole.as_deref().map(Vec::as_slice), Some(&block[..]));
        assert!(runtime.block_on(packs.load(&blocks, key(2))).is_none());
        assert_eq!(packs.index.get(&key(2)), None);
        assert!(blocks.memory().get(&key(2)).is_none());
    }
}
