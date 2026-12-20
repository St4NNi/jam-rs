//! The block cache: fixed-size blocks of slow sources in RAM and on local disk, through foyer.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::counts::count_blocks;
use super::packs::{DiskCounts, Packs, in_memory};
use super::{ReadAt, ReadCost, StorageError, checked_end, lock};
use crate::{FastMap, FastSet};
use foyer::{
    BlockEngineConfig, Code, DeviceBuilder, FsDeviceBuilder, HybridCache, HybridCacheBuilder,
    HybridCacheEntry, HybridCachePolicy, PsyncIoEngineConfig, RecoverMode, Spawner,
};
use futures_util::{
    StreamExt, TryStreamExt,
    future::{join_all, try_join_all},
    stream,
};
use hashbrown::hash_map::Entry;
use std::collections::VecDeque;
use std::fs::File;
use std::io::{self, Read, Write};
use std::ops::{Range, RangeInclusive};
use std::path::PathBuf;
use std::sync::{Arc, Mutex};
use tokio::runtime::Handle;
use tokio::sync::Semaphore;
use tokio_util::sync::CancellationToken;

/// The largest block size, so that a fetched run of blocks stays small.
const MAX_BLOCK_BYTES: u64 = 1 << 20;
/// Bytes of fetches in flight at once: an eighth of the RAM budget, within these bounds. Each
/// fetch takes room for its bytes before it reads, so many large parts at once stay bounded.
const FETCH_ROOM: RangeInclusive<u64> = (32 << 20)..=(1 << 30);
/// Parts of a long read asked for ahead of the first, so its blocks stay in the cache until
/// read.
const PARTS_AHEAD: u64 = 16;
/// Every block counts at least this many bytes against the RAM budget, so that many tiny final
/// blocks cannot make the cache index grow without bound.
const MIN_CHARGE: usize = 256;

/// Threads that write blocks to the disk level, one per GiB of it. Each holds a region of the
/// disk level, so a small one gets one writer.
const DISK_WRITERS: u64 = 4;
/// RAM of the write buffers of the disk level, at most a sixteenth of the disk level.
const DISK_BUFFER: u64 = 128 << 20;
/// The smallest write buffers, the default of foyer.
const DISK_MIN_BUFFER: u64 = 16 << 20;
/// One run per 4 KiB of cache, up to 2048 per worker. With 256 workers and 2 GiB
/// this fits eight 50,000-range bursts. Allocate only as hints arrive.
const HINT_RUNS: RangeInclusive<usize> = 4096..=524_288;
/// The file in the disk level directory that one process locks while it uses the directory.
const LOCK_FILE: &str = "lock";

/// The local disk level: a directory and the most bytes to keep there. Its blocks stay there
/// when the process ends and are found again by the next one.
#[derive(Clone, Debug)]
pub struct DiskConfig {
    /// The directory of the cache files.
    pub directory: PathBuf,
    /// The most bytes of blocks to keep on disk.
    pub bytes: u64,
}

/// The settings of a block cache.
#[derive(Clone, Debug)]
pub struct CacheConfig {
    /// The RAM budget for blocks in bytes.
    pub ram_bytes: u64,
    /// The size of one block in bytes, at most 1 MiB.
    pub block_bytes: u64,
    /// The optional disk level.
    pub disk: Option<DiskConfig>,
    /// Hinted ranges fetched ahead at once. A full queue skips further hints.
    /// With zero places hints only go to the source.
    pub read_ahead: usize,
}

impl CacheConfig {
    /// A RAM-only cache of `ram_bytes` with blocks of `block_bytes`, without read-ahead.
    pub fn new(ram_bytes: u64, block_bytes: u64) -> Self {
        Self {
            ram_bytes,
            block_bytes,
            disk: None,
            read_ahead: 0,
        }
    }
}

/// A cache of fixed-size blocks shared by every wrapped source of one process. Wrap each source
/// with [`BlockCache::wrap`]. A block is known by the SHA-256 digest of its file and its number,
/// so the same file finds its blocks again in every shard and every run.
pub struct BlockCache {
    blocks: HybridCache<BlockKey, Vec<u8>>,
    block_bytes: u64,
    ram_bytes: u64,
    /// The lock of the disk level directory, held while the cache is open; `None` without a
    /// disk level.
    disk_lock: Option<File>,
    /// The packs that blocks leave RAM in for the disk level; `None` without one.
    packs: Option<Arc<Packs>>,
    hints: Mutex<HintQueue>,
    workers: Arc<Semaphore>,
    stopping: CancellationToken,
    /// Places for hinted ranges fetched ahead.
    places: usize,
    /// Room for the bytes of fetches in flight, and all of it.
    fetch_room: (Arc<Semaphore>, u32),
    /// Leave one eighth of the fetch budget available to foreground reads.
    hint_room: (Semaphore, u64),
    /// Blocks being fetched now, so another read waits for them instead of asking again.
    in_flight: Mutex<FastMap<BlockKey, Arc<Semaphore>>>,
    runtime: Handle,
}

impl BlockCache {
    /// Builds the cache; disk reads and read-ahead run on `runtime`. Fails if the block size is
    /// not between 1 byte and 1 MiB or the disk level cannot be created.
    pub fn open(config: &CacheConfig, runtime: Handle) -> Result<Arc<Self>, StorageError> {
        Self::open_reserved(config, runtime, Self::fetch_room(config.ram_bytes))
    }

    pub(crate) fn open_reserved(
        config: &CacheConfig,
        runtime: Handle,
        reserved: u64,
    ) -> Result<Arc<Self>, StorageError> {
        let block_bytes = checked_block_bytes(config.block_bytes)?;
        let lock = config.disk.as_ref().map(lock_directory).transpose()?;
        let packs = (config.disk.as_ref())
            .map(|disk| Packs::open(&disk.directory, disk.bytes, Self::write_buffers(disk.bytes)));
        // Blocks reach the disk level only in packs, written by the packs' own task.
        let mut builder = HybridCacheBuilder::new()
            .with_policy(HybridCachePolicy::WriteOnEviction)
            .with_flush_on_close(false);
        if let Some(packs) = &packs {
            builder = builder.with_event_listener(packs.listener());
        }
        let mut storage = builder
            .memory(config.ram_bytes as usize)
            .with_weighter(|_: &BlockKey, block: &Vec<u8>| block.len().max(MIN_CHARGE))
            .storage()
            .with_spawner(Spawner::from(runtime.clone()));
        if let Some(disk) = &config.disk {
            let device = FsDeviceBuilder::new(&disk.directory)
                .with_capacity(disk.bytes as usize)
                .build()?;
            let writers = (disk.bytes >> 30).clamp(1, DISK_WRITERS);
            let buffers = Self::write_buffers(disk.bytes);
            storage = storage
                .with_io_engine_config(PsyncIoEngineConfig::new())
                .with_engine_config(
                    BlockEngineConfig::new(device)
                        .with_flushers(writers as usize)
                        .with_buffer_pool_size(buffers as usize)
                        .with_submit_queue_size_threshold(buffers as usize),
                )
                .with_recover_mode(RecoverMode::Quiet);
        }
        let blocks = runtime.block_on(storage.build())?;
        if let Some(packs) = &packs {
            runtime.spawn(Arc::clone(packs).run(blocks.clone()));
        }
        Ok(Arc::new(Self {
            blocks,
            block_bytes,
            ram_bytes: config.ram_bytes,
            disk_lock: lock,
            packs,
            hints: Mutex::default(),
            workers: Arc::new(Semaphore::new(config.read_ahead)),
            stopping: CancellationToken::new(),
            places: config.read_ahead,
            fetch_room: {
                let room = reserved as u32;
                (Arc::new(Semaphore::new(room as usize)), room)
            },
            hint_room: {
                let room = reserved * 7 / 8;
                (Semaphore::new(room as usize), room)
            },
            in_flight: Mutex::default(),
            runtime,
        }))
    }

    /// Wraps a source whose bytes have the SHA-256 digest `digest` (lower case hex), read in
    /// blocks of `block_bytes` (at most 1 MiB), or of the cache's block size.
    pub fn wrap(
        self: &Arc<Self>,
        inner: Arc<dyn ReadAt>,
        digest: &str,
        block_bytes: Option<u64>,
    ) -> Result<CachedSource, StorageError> {
        let file = decode_digest(digest)
            .ok_or_else(|| StorageError::Config(format!("{digest:?} is not a SHA-256 digest")))?;
        let block_bytes = checked_block_bytes(block_bytes.unwrap_or(self.block_bytes))?;
        let part_bytes = inner.read_cost().part_bytes();
        Ok(CachedSource {
            inner,
            version_lock: Arc::default(),
            file: FileKey {
                digest: file,
                version: 0,
                block_bytes,
                part_bytes,
            },
            cache: Arc::clone(self),
        })
    }

    /// Fetch one source part at a time within the reserved RAM for reads.
    fn batch(&self, file: FileKey) -> u64 {
        file.batch()
            .min(u64::from(self.fetch_room.1) / file.block_bytes)
            .max(1)
    }

    /// The RAM budget for blocks.
    pub fn ram_bytes(&self) -> u64 {
        self.ram_bytes
    }

    /// Bytes of fetches in flight at once for a RAM budget of `ram_bytes`, besides the blocks.
    pub fn fetch_room(ram_bytes: u64) -> u64 {
        (ram_bytes / 8).clamp(*FETCH_ROOM.start(), *FETCH_ROOM.end())
    }

    /// The whole write pool, shared by the flushers of the disk level.
    pub(crate) fn write_buffers(disk: u64) -> u64 {
        match disk {
            0 => 0,
            _ => (disk / 16).clamp(DISK_MIN_BUFFER, DISK_BUFFER),
        }
    }

    /// The least room for blocks, their fetches and the disk level's write buffers.
    pub(crate) fn minimum_ram(disk: u64) -> u64 {
        let blocks = 64 << 20;
        blocks + Self::fetch_room(blocks) + Self::write_buffers(disk)
    }

    /// Writes the blocks in RAM and those on their way to the disk level, and the index of their
    /// packs, so the next run finds them; returns what was written. Hinted ranges not yet
    /// fetched are dropped, and the running fetches end first, so none runs while the runtime
    /// stops. The cache serves no reads afterwards.
    pub fn close(&self) -> Result<DiskCounts, StorageError> {
        self.drain_hints();
        let Some(packs) = &self.packs else {
            self.runtime.block_on(self.blocks.close())?;
            return Ok(DiskCounts::default());
        };
        packs.begin_close();
        // RAM shrinks in steps, so the evicted blocks waiting for their packs stay bounded.
        let memory = self.blocks.memory();
        let mut capacity = memory.usage();
        while capacity > packs.step() {
            capacity -= packs.step();
            memory.resize(capacity)?;
            self.runtime.block_on(packs.drained());
        }
        memory.evict_all();
        packs.seal();
        self.runtime.block_on(packs.drained());
        packs.stop();
        self.runtime.block_on(self.blocks.storage().wait());
        let counts = packs.finish(&self.blocks)?;
        self.runtime.block_on(self.blocks.close())?;
        Ok(counts)
    }

    fn drain_hints(&self) {
        let discarded = {
            let mut queue = lock(&self.hints);
            self.hint_room.0.close();
            std::mem::take(&mut *queue)
        };
        self.stopping.cancel();
        drop(discarded);
        self.wait_workers();
    }

    fn wait_workers(&self) {
        let _all = self
            .runtime
            .block_on(self.workers.acquire_many(self.places as u32));
    }

    fn hint_limit(&self) -> usize {
        self.places
            .saturating_mul(2048)
            .min(self.ram_bytes as usize / 4096)
            .clamp(*HINT_RUNS.start(), *HINT_RUNS.end())
    }

    fn enqueue(self: &Arc<Self>, source: &CachedSource, hint: Hint) -> bool {
        let mut queue = lock(&self.hints);
        if self.hint_room.0.is_closed() || queue.runs + hint.ranges.len() > self.hint_limit() {
            return false;
        }
        let hint = Arc::new(hint);
        if !queue.scheduled.insert(Arc::clone(&hint)) {
            return true;
        }
        queue.runs += hint.ranges.len();
        queue.pending.push_back(QueuedHint {
            inner: Arc::clone(&source.inner),
            version_lock: Arc::clone(&source.version_lock),
            hint,
        });
        if let Ok(worker) = Arc::clone(&self.workers).try_acquire_owned() {
            let cache = Arc::clone(self);
            self.runtime.spawn(async move {
                loop {
                    let next = {
                        let mut queue = lock(&cache.hints);
                        let Some(next) = queue.pending.pop_front() else {
                            // Return the slot before an enqueue can observe an empty queue.
                            drop(worker);
                            return;
                        };
                        next
                    };
                    let _ = cache.prefetch(&next).await;
                    let mut queue = lock(&cache.hints);
                    if queue.scheduled.remove(&next.hint) {
                        queue.runs -= next.hint.ranges.len();
                    }
                }
            });
        }
        true
    }

    async fn prefetch(&self, next: &QueuedHint) -> io::Result<()> {
        let QueuedHint {
            inner,
            version_lock,
            hint,
        } = next;
        let version = match inner.ready_version()? {
            Some(version) => version,
            None if inner.read_cost() != ReadCost::Request => inner.version()?,
            None => {
                // Only one blocking thread per cold object learns the ETag.
                let Some(_guard) = self.stopping.run_until_cancelled(version_lock.lock()).await
                else {
                    return Ok(());
                };
                if let Some(version) = inner.ready_version()? {
                    version
                } else {
                    let source = Arc::clone(inner);
                    let stopping = self.stopping.clone();
                    self.runtime
                        .spawn_blocking(move || {
                            if stopping.is_cancelled() {
                                return Err(io::ErrorKind::Interrupted.into());
                            }
                            source.version()
                        })
                        .await??
                }
            }
        };
        let file = FileKey {
            version,
            ..hint.file
        };
        let keys: Vec<_> = self.missing(hint, file).collect();
        if !keys.is_empty() && !self.hint_room.0.is_closed() {
            self.fill_async(inner.as_ref(), file, keys, false).await?;
        }
        Ok(())
    }

    fn missing(&self, hint: &Hint, file: FileKey) -> impl Iterator<Item = BlockKey> {
        let fetching = lock(&self.in_flight);
        hint.ranges
            .iter()
            .cloned()
            .flatten()
            .map(move |block| file.block(block))
            .filter(move |key| !fetching.contains_key(key) && !self.blocks.memory().contains(key))
    }

    /// Calls `consume(first, batch)` for the `blocks` of a source, at most one part at a time,
    /// each batch after the fetch of its missing blocks.
    async fn fill_batches(
        &self,
        inner: &dyn ReadAt,
        file: FileKey,
        blocks: RangeInclusive<u64>,
        batch: u64,
        mut consume: impl FnMut(u64, &[Block]),
    ) -> io::Result<()> {
        let last = *blocks.end();
        // A foreground stream larger than RAM can overrun the eviction writer.
        // Let it drain between parts. Background hints never wait on disk writes.
        let oversized =
            self.disk_lock.is_some() && last - *blocks.start() >= self.ram_bytes / file.block_bytes;
        for start in blocks.step_by(batch as usize) {
            let end = last.min(start + batch - 1);
            let keys = (start..=end).map(|block| file.block(block)).collect();
            consume(start, &self.fill_async(inner, file, keys, true).await?);
            if let Some(packs) = self.packs.as_ref().filter(|_| oversized && end < last) {
                packs.drained().await;
            }
        }
        Ok(())
    }

    /// Only requested blocks are claimed. A hint can bridge gaps in its bounded part.
    async fn fill_async(
        &self,
        inner: &dyn ReadAt,
        file: FileKey,
        keys: Vec<BlockKey>,
        wait: bool,
    ) -> io::Result<Vec<Block>> {
        let lookup = join_all(keys.iter().map(|key| self.find(*key)));
        let mut found = if wait {
            lookup.await
        } else if let Some(found) = self.stopping.run_until_cancelled(lookup).await {
            found
        } else {
            return Ok(Vec::new());
        };
        if wait {
            let hits = found.iter().flatten().count() as u64;
            count_blocks(hits, keys.len() as u64 - hits);
        }
        let mut claim = Claim {
            cache: self,
            keys: Vec::new(),
            fetch: Arc::new(Semaphore::new(0)),
        };
        let mut others: Vec<Option<Arc<Semaphore>>> = vec![None; keys.len()];
        {
            let mut in_flight = lock(&self.in_flight);
            for (at, key) in keys.iter().enumerate() {
                if found[at].is_some() {
                    continue;
                }
                match in_flight.entry(*key) {
                    Entry::Occupied(other) => others[at] = Some(Arc::clone(other.get())),
                    Entry::Vacant(place) => {
                        if let Some(block) = self.blocks.memory().get(key) {
                            found[at] = Some(block);
                            continue;
                        }
                        place.insert(Arc::clone(&claim.fetch));
                        claim.keys.push(*key);
                    }
                }
            }
        }
        if !wait {
            if !claim.keys.is_empty() {
                self.fetch_run(inner, file, &claim.keys, None).await?;
            }
            return Ok(Vec::new());
        }
        let mut runs = Vec::new();
        let mut rest = found.as_mut_slice();
        let mut index = 0;
        while !rest.is_empty() {
            if rest[0].is_some() || others[index].is_some() {
                index += 1;
                rest = &mut rest[1..];
                continue;
            }
            let count = rest
                .iter()
                .zip(&others[index..])
                .take_while(|(block, owner)| block.is_none() && owner.is_none())
                .count();
            let (run, next) = rest.split_at_mut(count);
            runs.push(self.fetch_run(inner, file, &keys[index..index + count], Some(run)));
            index += count;
            rest = next;
        }
        try_join_all(runs).await?;
        drop(claim);
        for (at, other) in others.iter().enumerate() {
            let Some(other) = other else {
                continue;
            };
            let _ = other.acquire().await;
            found[at] = self.find(keys[at]).await;
            if found[at].is_none() {
                // The other fetch failed, or its block already left the cache.
                self.fetch_run(inner, file, &keys[at..=at], Some(&mut found[at..=at]))
                    .await?;
            }
        }
        Ok(found.into_iter().flatten().collect())
    }

    /// A block held in RAM, or else waiting for or in a pack of the disk level. A failed disk
    /// read counts as a miss: the disk level is best effort.
    async fn find(&self, key: BlockKey) -> Option<Block> {
        if let Some(block) = self.blocks.memory().get(&key) {
            return Some(block);
        }
        self.packs.as_ref()?.load(&self.blocks, key).await
    }

    /// Fetch between the first and last missing blocks, discarding the gaps.
    async fn fetch_run(
        &self,
        inner: &dyn ReadAt,
        file: FileKey,
        keys: &[BlockKey],
        mut run: Option<&mut [Option<Block>]>,
    ) -> io::Result<()> {
        let start = keys[0].block * file.block_bytes;
        let last = keys[keys.len() - 1].block;
        let stop = (last * file.block_bytes)
            .saturating_add(file.block_bytes)
            .min(inner.size());
        let (room, most) = &self.fetch_room;
        let wanted = u32::try_from(stop - start).unwrap_or(u32::MAX).min(*most);
        let _hint = if run.is_none() {
            let (hints, limit) = &self.hint_room;
            if stop - start > *limit {
                return Ok(());
            }
            let Ok(room) = hints.acquire_many(wanted).await else {
                return Ok(());
            };
            Some(room)
        } else {
            None
        };
        let reserve = room.acquire_many(wanted);
        let _room = if run.is_some() {
            reserve.await
        } else {
            let Some(room) = self.stopping.run_until_cancelled(reserve).await else {
                return Ok(());
            };
            if self.hint_room.0.is_closed() {
                return Ok(());
            }
            room
        };
        let bytes = inner.read_bytes(start..stop).await?;
        if bytes.len() as u64 != stop - start {
            return Err(super::past_the_end());
        }
        // A slice would keep the entire part alive after all its other blocks left RAM.
        if keys.len() == 1 {
            let block = (self.blocks).insert_with_properties(keys[0], bytes.into(), in_memory());
            if let Some(run) = run {
                run[0] = Some(block);
            }
        } else {
            for (at, &key) in keys.iter().enumerate() {
                let offset = (key.block * file.block_bytes - start) as usize;
                let end = bytes.len().min(offset + file.block_bytes as usize);
                let block = (self.blocks).insert_with_properties(
                    key,
                    bytes[offset..end].to_vec(),
                    in_memory(),
                );
                if let Some(run) = &mut run {
                    run[at] = Some(block);
                }
            }
        }
        Ok(())
    }

    /// Drops the blocks of the file with SHA-256 digest `digest` and ETag version `version`,
    /// for a file of `size` bytes in blocks of `block_bytes` (the cache's size if `None`).
    pub fn forget(&self, digest: &str, block_bytes: Option<u64>, size: u64, version: u64) {
        let Some(file) = decode_digest(digest) else {
            return;
        };
        let block_bytes = block_bytes.unwrap_or(self.block_bytes).max(1);
        let file = FileKey {
            digest: file,
            version,
            block_bytes,
            part_bytes: ReadCost::Local.part_bytes(),
        };
        for block in 0..size.div_ceil(block_bytes) {
            let key = file.block(block);
            self.blocks.remove(&key);
            if let Some(packs) = &self.packs {
                packs.forget(&key);
            }
        }
    }
}

impl Drop for BlockCache {
    /// Ends the packs' writer task once it wrote what is ready, also without a close.
    fn drop(&mut self) {
        if let Some(packs) = &self.packs {
            packs.stop();
        }
    }
}

/// `block_bytes` if it is between 1 byte and [`MAX_BLOCK_BYTES`].
fn checked_block_bytes(block_bytes: u64) -> Result<u64, StorageError> {
    if block_bytes == 0 || block_bytes > MAX_BLOCK_BYTES {
        return Err(StorageError::Config(format!(
            "cache block size {block_bytes} is not between 1 and {MAX_BLOCK_BYTES} bytes"
        )));
    }
    Ok(block_bytes)
}

/// The 32 bytes of a SHA-256 digest in hex, or `None` if `digest` is not one.
fn decode_digest(digest: &str) -> Option<[u8; 32]> {
    let mut file = [0u8; 32];
    hex::decode_to_slice(digest, &mut file).ok()?;
    Some(file)
}

/// A source read through a [`BlockCache`].
pub struct CachedSource {
    inner: Arc<dyn ReadAt>,
    version_lock: Arc<tokio::sync::Mutex<()>>,
    file: FileKey,
    cache: Arc<BlockCache>,
}

impl ReadAt for CachedSource {
    fn read_exact_at(&self, offset: u64, buffer: &mut [u8]) -> io::Result<()> {
        let end = checked_end(offset, buffer.len(), self.inner.size())?;
        if buffer.is_empty() {
            return Ok(());
        }
        let file = self.versioned()?;
        let part = self.cache.batch(file) * file.block_bytes;
        let second = (offset / file.block_bytes * file.block_bytes).saturating_add(part);
        if self.cache.places > 0 && second < end {
            self.will_need(second, (end - second).min(PARTS_AHEAD * part));
        }
        self.cache.runtime.block_on(self.read(file, offset, buffer))
    }

    fn read_ranges_at(&self, ranges: &mut [(u64, &mut [u8])]) -> io::Result<()> {
        match ranges {
            [] => return Ok(()),
            [(offset, buffer)] => return self.read_exact_at(*offset, buffer),
            _ => {}
        }
        let file = self.versioned()?;
        let mut parts = Vec::new();
        for (offset, buffer) in ranges {
            checked_end(*offset, buffer.len(), self.size())?;
            let mut rest = &mut **buffer;
            let mut at = *offset;
            while !rest.is_empty() {
                let start = (at % file.block_bytes) as usize;
                let length = rest.len().min(file.block_bytes as usize - start);
                let (out, tail) = rest.split_at_mut(length);
                parts.push(BlockPart {
                    number: at / file.block_bytes,
                    start,
                    out,
                });
                rest = tail;
                at += length as u64;
            }
        }
        parts.sort_unstable_by_key(|part| part.number);
        let limit = match self.cache.places {
            0 => PARTS_AHEAD as usize,
            places => places,
        };
        self.cache.runtime.block_on(async {
            let mut missing = Vec::new();
            let total = parts.len();
            let mut reads = stream::iter(parts)
                .map(|part| async move { (self.cache.find(file.block(part.number)).await, part) })
                .buffered(limit);
            while let Some((block, mut part)) = reads.next().await {
                match block {
                    Some(block) => part.copy(&block),
                    None => missing.push(part),
                }
            }
            count_blocks((total - missing.len()) as u64, 0);
            let gap = self.inner.read_cost().join_gap() / file.block_bytes;
            let batch = self.cache.batch(file);
            let mut runs = Vec::new();
            let mut rest = missing.as_mut_slice();
            while let Some(first) = rest.first() {
                let start = first.number;
                let mut end = start;
                let mut count = 1;
                for part in &rest[1..] {
                    if part.number - start >= batch || part.number - end > gap + 1 {
                        break;
                    }
                    end = part.number;
                    count += 1;
                }
                let (run, tail) = rest.split_at_mut(count);
                runs.push(async move {
                    let mut keys: Vec<_> = run.iter().map(|part| file.block(part.number)).collect();
                    keys.dedup();
                    let blocks = self
                        .cache
                        .fill_async(self.inner.as_ref(), file, keys, true)
                        .await?;
                    for (same, block) in run.chunk_by_mut(|a, b| a.number == b.number).zip(blocks) {
                        for part in same {
                            part.copy(&block);
                        }
                    }
                    Ok::<_, io::Error>(())
                });
                rest = tail;
            }
            stream::iter(runs)
                .buffer_unordered(limit)
                .try_for_each(|()| async { Ok(()) })
                .await
        })
    }

    fn size(&self) -> u64 {
        self.inner.size()
    }

    fn version(&self) -> io::Result<u64> {
        self.inner.version()
    }

    /// A cached read that misses still reads the source, so it costs as much as the source's.
    fn read_cost(&self) -> ReadCost {
        self.inner.read_cost()
    }

    fn is_memory_backed(&self) -> bool {
        self.inner.is_memory_backed()
    }

    fn memory_backed_at(&self, offset: u64, length: u64) -> bool {
        self.inner.memory_backed_at(offset, length)
    }

    fn will_need(&self, offset: u64, length: u64) {
        let all = offset..offset.saturating_add(length);
        self.will_need_kept(offset, length, std::slice::from_ref(&all));
    }

    fn will_need_kept(&self, offset: u64, length: u64, keep: &[Range<u64>]) {
        self.inner.will_need_kept(offset, length, keep);
        let cache = &self.cache;
        let end = offset.saturating_add(length).min(self.inner.size());
        if cache.places == 0 || offset >= end || cache.hint_room.0.is_closed() {
            return;
        }
        let Ok(version) = self.inner.ready_version() else {
            return;
        };
        let file = FileKey {
            version: version.unwrap_or_default(),
            ..self.file
        };
        let block_bytes = file.block_bytes;
        let batch = cache.batch(file).min(cache.hint_room.1 / block_bytes);
        if batch == 0 {
            return;
        }
        let last = (end - 1) / block_bytes;
        // Each batch of blocks is fetched on its own, so long ranges use many requests at once.
        for start in (offset / block_bytes..=last).step_by(batch as usize) {
            let stop = last.min(start + batch - 1);
            let mut ranges = Vec::new();
            for range in keep {
                let begin = range.start.max(offset);
                let end = range.end.min(end);
                if begin < end {
                    let blocks =
                        start.max(begin / block_bytes)..(stop + 1).min(end.div_ceil(block_bytes));
                    if !blocks.is_empty() {
                        ranges.push(blocks);
                    }
                }
            }
            if ranges.is_empty() {
                continue;
            }
            ranges.sort_unstable_by_key(|range| range.start);
            ranges.dedup_by(|next, previous| {
                if next.start > previous.end {
                    return false;
                }
                previous.end = previous.end.max(next.end);
                true
            });
            let hint = Hint {
                file,
                ranges: ranges.into_boxed_slice(),
            };
            if version.is_some() && cache.missing(&hint, file).next().is_none() {
                continue;
            }
            if !cache.enqueue(self, hint) {
                return;
            }
        }
    }
}

impl CachedSource {
    async fn read(&self, file: FileKey, offset: u64, buffer: &mut [u8]) -> io::Result<()> {
        let end = checked_end(offset, buffer.len(), self.inner.size())?;
        if buffer.is_empty() {
            return Ok(());
        }
        let block_bytes = file.block_bytes;
        let blocks = offset / block_bytes..=(end - 1) / block_bytes;
        let mut written = 0;
        let batch = self.cache.batch(file);
        self.cache
            .fill_batches(self.inner.as_ref(), file, blocks, batch, |first, batch| {
                for (at, block) in batch.iter().enumerate() {
                    let block_start = (first + at as u64) * block_bytes;
                    let from = (offset.max(block_start) - block_start) as usize;
                    let to = (end.min(block_start + block.len() as u64) - block_start) as usize;
                    buffer[written..written + to - from].copy_from_slice(&block[from..to]);
                    written += to - from;
                }
            })
            .await
    }

    /// The key of the file with the version that the source has now.
    fn versioned(&self) -> io::Result<FileKey> {
        let version = self.inner.version()?;
        Ok(FileKey {
            version,
            ..self.file
        })
    }
}

#[derive(Default)]
struct HintQueue {
    pending: VecDeque<QueuedHint>,
    scheduled: FastSet<Arc<Hint>>,
    runs: usize,
}

struct QueuedHint {
    inner: Arc<dyn ReadAt>,
    version_lock: Arc<tokio::sync::Mutex<()>>,
    hint: Arc<Hint>,
}

#[derive(Hash, PartialEq, Eq)]
struct Hint {
    file: FileKey,
    ranges: Box<[Range<u64>]>,
}

struct BlockPart<'a> {
    number: u64,
    start: usize,
    out: &'a mut [u8],
}

impl BlockPart<'_> {
    fn copy(&mut self, block: &Block) {
        self.out
            .copy_from_slice(&block[self.start..self.start + self.out.len()]);
    }
}

/// Blocks that one read claimed to fetch. Dropping it, also after an error, releases them and
/// wakes the reads that wait for them.
struct Claim<'a> {
    cache: &'a BlockCache,
    keys: Vec<BlockKey>,
    fetch: Arc<Semaphore>,
}

impl Drop for Claim<'_> {
    fn drop(&mut self) {
        let mut in_flight = lock(&self.cache.in_flight);
        for key in &self.keys {
            in_flight.remove(key);
        }
        drop(in_flight);
        self.fetch.close();
    }
}

/// Locks the disk level directory for this process, creating it if needed.
fn lock_directory(disk: &DiskConfig) -> Result<File, StorageError> {
    let failed = |source| StorageError::File {
        path: disk.directory.clone(),
        source,
    };
    std::fs::create_dir_all(&disk.directory).map_err(failed)?;
    let lock = File::create(disk.directory.join(LOCK_FILE)).map_err(failed)?;
    lock.try_lock()
        .map_err(|_| StorageError::Busy(disk.directory.clone()))?;
    Ok(lock)
}

/// A file read through the cache: its SHA-256 digest, the version of its bytes (a number for
/// their ETag), the size of its blocks, and the most bytes fetched with one request.
#[derive(Clone, Copy, Hash, PartialEq, Eq)]
struct FileKey {
    digest: [u8; 32],
    version: u64,
    block_bytes: u64,
    part_bytes: u64,
}

impl FileKey {
    /// The key of block `block` of the file.
    fn block(self, block: u64) -> BlockKey {
        BlockKey {
            file: self.digest,
            version: self.version,
            block_bytes: self.block_bytes,
            block,
        }
    }

    /// Most blocks fetched with one request.
    fn batch(self) -> u64 {
        (self.part_bytes / self.block_bytes).max(1)
    }
}

/// A block of a file, known by the file's SHA-256 digest, its version, the block size and its
/// number. Blocks of an older version are never found for a newer one. A key of block size 0
/// names a pack of the disk level instead.
#[derive(Clone, Copy, Debug, Hash, PartialEq, Eq)]
pub(super) struct BlockKey {
    pub(super) file: [u8; 32],
    pub(super) version: u64,
    pub(super) block_bytes: u64,
    pub(super) block: u64,
}

impl BlockKey {
    /// Bytes of a stored key.
    pub(super) const BYTES: usize = 56;

    pub(super) fn is_pack(&self) -> bool {
        self.block_bytes == 0
    }

    pub(super) fn to_bytes(self) -> [u8; Self::BYTES] {
        let mut bytes = [0u8; Self::BYTES];
        bytes[..32].copy_from_slice(&self.file);
        for (at, number) in [self.version, self.block_bytes, self.block]
            .iter()
            .enumerate()
        {
            bytes[32 + 8 * at..40 + 8 * at].copy_from_slice(&number.to_le_bytes());
        }
        bytes
    }

    pub(super) fn from_bytes(bytes: &[u8; Self::BYTES]) -> Self {
        let number = |at: usize| {
            let mut word = [0u8; 8];
            word.copy_from_slice(&bytes[32 + 8 * at..40 + 8 * at]);
            u64::from_le_bytes(word)
        };
        let mut file = [0u8; 32];
        file.copy_from_slice(&bytes[..32]);
        Self {
            file,
            version: number(0),
            block_bytes: number(1),
            block: number(2),
        }
    }
}

impl Code for BlockKey {
    fn encode(&self, writer: &mut impl Write) -> foyer::Result<()> {
        writer
            .write_all(&self.to_bytes())
            .map_err(foyer::Error::io_error)
    }

    fn decode(reader: &mut impl Read) -> foyer::Result<Self> {
        let mut bytes = [0u8; Self::BYTES];
        reader
            .read_exact(&mut bytes)
            .map_err(foyer::Error::io_error)?;
        Ok(Self::from_bytes(&bytes))
    }

    fn estimated_size(&self) -> usize {
        Self::BYTES
    }
}

type Block = HybridCacheEntry<BlockKey, Vec<u8>>;

#[cfg(test)]
#[path = "cache_tests.rs"]
mod tests;
