//! An open shard: its manifest, the seeds file, and the packed sequences on request, read from
//! a local directory or an S3 prefix.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::IndexError;
use super::contig_table::ContigTable;
use super::delta::{ClusterSequence, DecodedCache, LitTiles};
use super::manifest::{
    ClusterRecord, ClusterRef, EntryRecord, Manifest, MixedRecord, SequenceRecord, sha256_hex,
};
#[cfg(test)]
use super::manifest::{sha256_range, verify_source};
use super::packed::{self, MixedSample, PackOpener, PackedSequence};
use super::placement::Placement;
use super::plan::Plan;
#[cfg(test)]
use super::seed_file::HEADER_BYTES;
use super::seed_file::{POSTING_LIMIT, PostingRoom, SeedFile, WeakPostingSlot, check_parameters};
use super::sequence_file::{cluster_meta_in, open_cluster_in};
use super::sources::{IndexHead, Location, SeedLoad, ShardFiles, ShardOptions};
use crate::storage::{
    Checked, ReadAt, ReadCost, S3Object, SliceSource, hint_kept_ranges, lock, will_need_ranges,
};
use rayon::prelude::*;
use serde::Serialize;
use std::collections::BTreeMap;
use std::ops::Range;
#[cfg(test)]
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicU16, AtomicU64, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex, OnceLock, RwLock, Weak};
use std::time::Instant;

/// Decoded contig tables kept for the next uses of their entries, shared by all shards opened
/// with it, within one budget in bytes. A table larger than the budget is never kept. While a
/// limit of stage 3 is raised the tables are empty and none is kept, so they take nothing from
/// the memory budget of the raise.
pub struct ContigTables {
    /// Replaced by an empty cache at a pause, which drops the tables at once.
    tables: RwLock<TableCache>,
    bytes: AtomicUsize,
    /// Raises in progress.
    raising: Arc<AtomicUsize>,
    pages: std::sync::Mutex<Vec<super::seed_file::PageCache>>,
    /// Weak handles to each shard's posting cache so pauses and resizes drop them at once.
    postings: std::sync::Mutex<Vec<WeakPostingSlot>>,
    /// Shared byte room for decoded posting blocks of all shards opened with these tables.
    postings_room: Arc<PostingRoom>,
    /// Shards opened with the tables so far, which number them.
    shards: AtomicU64,
    /// The open cluster and slot pack directories of all these shards, within `pool_bytes`.
    packs: Arc<PackPool>,
    /// Decoded cluster blocks shared by all shards opened with these tables.
    decoded: Arc<DecodedCache>,
}

impl ContigTables {
    /// Tables that hold at most `bytes` bytes together, beside a pool of open directories that
    /// grows with them.
    pub fn new(bytes: usize) -> Self {
        Self::with_caches(
            bytes,
            pool_bytes(bytes),
            super::delta::CACHE_BYTES,
            POSTING_LIMIT,
        )
    }

    /// Tables, open directories, decoded cluster blocks and posting blocks within one budget of
    /// `total` bytes, as `Shares::of` splits it.
    pub fn joint(total: usize) -> Self {
        let shares = Shares::of(total);
        Self::with_caches(
            shares.tables,
            shares.packs,
            shares.decoded,
            shares.postings as u64,
        )
    }

    fn with_caches(bytes: usize, pool: usize, decoded: usize, postings: u64) -> Self {
        Self {
            tables: RwLock::new(table_cache(bytes)),
            bytes: AtomicUsize::new(bytes),
            raising: Arc::default(),
            pages: std::sync::Mutex::default(),
            postings: std::sync::Mutex::default(),
            postings_room: Arc::new(PostingRoom::new(postings)),
            shards: AtomicU64::new(0),
            packs: Arc::new(PackPool::new(pool)),
            decoded: DecodedCache::new(decoded),
        }
    }

    fn clear_postings(&self) {
        self.postings_room.clear();
        let mut slots = crate::storage::lock(&self.postings);
        slots.retain(|(weak, blocks)| match weak.upgrade() {
            Some(slot) => {
                SeedFile::clear_posting_slot(&slot, *blocks);
                true
            }
            None => false,
        });
    }

    /// The number of the next shard opened with the tables, which keys its tables.
    fn shard_number(&self) -> u64 {
        self.shards.fetch_add(1, Ordering::Relaxed)
    }

    /// Empties the tables, posting caches and open packs, so their memory is free, and keeps
    /// none until `resume`.
    fn pause(&self) {
        self.raising.fetch_add(1, Ordering::SeqCst);
        for cache in crate::storage::lock(&self.pages).iter() {
            // Foyer clear leaves the old byte usage in its shards.
            let mut active = crate::storage::lock(cache);
            *active = super::seed_file::page_cache(active.capacity());
        }
        self.clear_postings();
        let empty = table_cache(self.bytes());
        drop(std::mem::replace(&mut *write(&self.tables), empty));
        self.packs.pause();
    }

    /// Ends a `pause`.
    fn resume(&self) {
        self.packs.resume();
        self.raising.fetch_sub(1, Ordering::SeqCst);
    }

    /// The budget in bytes.
    pub fn bytes(&self) -> usize {
        self.bytes.load(Ordering::SeqCst)
    }

    /// Sets the budget to `bytes`, which empties the tables.
    pub fn resize(&self, bytes: usize) {
        self.bytes.store(bytes, Ordering::SeqCst);
        drop(std::mem::replace(
            &mut *write(&self.tables),
            table_cache(bytes),
        ));
    }

    /// The bytes of a joint budget of `total` that a raise of a stage 3 limit does not give back:
    /// the decoded blocks, which stay, and the open packs that active readers still hold.
    pub fn held_share(total: usize) -> usize {
        let shares = Shares::of(total);
        shares.decoded + shares.packs
    }

    /// Splits a new joint budget of `total` bytes as `joint` does: every share follows it, so a
    /// smaller budget leaves no larger allowance in another cache.
    pub fn share(&self, total: usize) {
        let shares = Shares::of(total);
        self.resize(shares.tables);
        self.packs.resize(shares.packs);
        self.decoded.set_bytes(shares.decoded);
        self.postings_room.set_limit(shares.postings as u64);
        self.clear_postings();
    }

    /// The bytes that the kept tables take.
    #[cfg(test)]
    pub(crate) fn usage(&self) -> usize {
        let tables = read(&self.tables);
        tables.entries.usage() + tables.blocks.as_ref().map_or(0, |blocks| blocks.usage())
    }

    fn get(&self, shard: u64, entry: u32) -> Option<KeptTable> {
        read(&self.tables)
            .entries
            .get(&(shard, entry))
            .map(|kept| kept.value().clone())
    }

    fn blocks(&self) -> Option<std::sync::Weak<packed::Blocks>> {
        let tables = read(&self.tables);
        if let Some(blocks) = &tables.blocks {
            return Some(Arc::downgrade(blocks));
        }
        drop(tables);
        let mut tables = write(&self.tables);
        let total = self.bytes();
        // Keep the network window inside the shared, reclaimable table allowance.
        let budget = (total / 4).min(160 << 20);
        if budget < 5 * packed::BLOCK_BYTES as usize || self.raising.load(Ordering::SeqCst) != 0 {
            return None;
        }
        if tables.blocks.is_none() {
            tables.entries.resize(total - budget).ok()?;
            tables.budget = total - budget;
            tables.blocks = Some(Arc::new(packed::Blocks::new(budget)));
        }
        tables.blocks.as_ref().map(Arc::downgrade)
    }

    /// Keeps `table` if it fits one cache shard and no raise is in progress; older tables make
    /// room for it. A table kept while a pause began is taken out again.
    fn keep(&self, shard: u64, entry: u32, table: &KeptTable) {
        let paused = || self.raising.load(Ordering::SeqCst) > 0;
        if self.bytes() == 0 || paused() {
            return;
        }
        let tables = read(&self.tables);
        let shard_cap = tables.budget / tables.entries.shards();
        if table_weight(table) > shard_cap {
            return;
        }
        tables.entries.insert((shard, entry), table.clone());
        if paused() {
            tables.entries.remove(&(shard, entry));
        }
    }
}

/// Contig tables by shard number and entry, weighted by their bytes.
const META_HEADER: usize = packed::HEADER_BYTES as usize;

#[derive(Clone)]
struct KeptTable {
    table: Arc<ContigTable>,
    names: packed::NameBlocks,
    header: Option<[u8; META_HEADER]>,
    super_index: Option<Arc<OnceLock<Arc<packed::SuperIndex>>>>,
}

fn super_slot(names: &packed::NameBlocks) -> Option<Arc<OnceLock<Arc<packed::SuperIndex>>>> {
    names
        .base_bytes
        .is_some()
        .then(|| Arc::new(OnceLock::new()))
}

struct TableCache {
    entries: foyer::Cache<(u64, u32), KeptTable>,
    // Foyer reports the original capacity even after resizing its shards.
    budget: usize,
    blocks: Option<Arc<packed::Blocks>>,
}

fn table_weight(kept: &KeptTable) -> usize {
    kept.table.memory_bytes()
        + std::mem::size_of_val(&*kept.names.ends)
        + kept
            .names
            .inline_names
            .as_ref()
            .map_or(0, |names| names.len())
        + kept
            .names
            .placement
            .as_ref()
            .map_or(0, |map| map.memory_bytes())
        + kept
            .super_index
            .as_ref()
            .map_or(0, |slot| slot.get().map_or(4_096, |s| s.memory_bytes()))
}

/// Bytes of open cluster and slot pack directories that all shards opened without tables keep
/// together; past them the least used close and open again on use. A directory larger than this
/// is shared only while a reader holds it.
pub(crate) const PACK_BYTES: usize = 192 << 20;

/// The bytes of open directories beside tables of `bytes`.
fn pool_bytes(bytes: usize) -> usize {
    (bytes / 3).max(bytes.min(PACK_BYTES))
}

/// The least bytes of open directories, and of decoded blocks, in a joint budget: with fewer,
/// each sample opens its packs again. A budget below twice this halves between the two.
pub(crate) const READER_FLOOR: usize = 32 << 20;
/// Upper caps for joint budget shares: keep decoded/packs/postings tight while preserving a
/// 512 MiB lazy cap for dense 95M-contig `ContigTable`+`Placement` shards.
const DECODED_CAP: usize = 192 << 20;
const PACKS_CAP: usize = 192 << 20;
const TABLES_CAP: usize = 512 << 20;
const POSTINGS_CAP: usize = POSTING_LIMIT as usize;

/// One budget split among contig tables, open directories, decoded blocks and posting blocks.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) struct Shares {
    pub tables: usize,
    pub packs: usize,
    pub decoded: usize,
    pub postings: usize,
}

impl Shares {
    /// The shares of `total` bytes: decoded blocks a quarter up to `DECODED_CAP`, open
    /// directories a third (or half of `PACK_BYTES`) up to `PACKS_CAP`, each at least `floor`,
    /// postings a quarter of the rest up to `POSTINGS_CAP`, and tables the rest up to `TABLES_CAP`.
    pub(crate) fn of(total: usize) -> Self {
        let floor = READER_FLOOR.min(total / 2);
        let decoded = (total / 4).max(floor).min(DECODED_CAP);
        let packs = (total / 3)
            .max(total.min(PACK_BYTES) / 2)
            .max(floor)
            .min(PACKS_CAP);
        let rest = total.saturating_sub(decoded + packs);
        let postings = (rest / 4).min(POSTINGS_CAP);
        let tables = (rest - postings).min(TABLES_CAP);
        Self {
            tables,
            packs,
            decoded,
            postings,
        }
    }
}

/// Open directories of clusters and slot packs, keyed by the process-unique id of each pack and
/// weighted by `ClusterSequence::resident_bytes`, within one budget in bytes.
pub(crate) struct PackPool {
    open: RwLock<OpenPacks>,
    /// Pauses of the tables in progress, during which the pool admits nothing, so the retries
    /// of a raise do not fill again what the pause gave back.
    paused: AtomicUsize,
}

/// The cache of a pool and the budget it was built for: foyer reports its first capacity even
/// after a resize, so a new budget builds a new cache. One shard holds a pack up to the whole
/// budget; a pool keeps at most a few thousand packs, which readers look up once per sample.
struct OpenPacks {
    cache: foyer::Cache<u64, (Arc<ClusterSequence>, usize)>,
    bytes: usize,
}

impl OpenPacks {
    fn new(bytes: usize) -> Self {
        let cache = foyer::CacheBuilder::new(bytes.max(1))
            .with_shards(1)
            .with_eviction_config(foyer::SieveConfig {})
            .with_weighter(|_: &u64, open: &(Arc<ClusterSequence>, usize)| open.1)
            .build();
        Self { cache, bytes }
    }
}

impl PackPool {
    fn new(bytes: usize) -> Self {
        Self {
            open: RwLock::new(OpenPacks::new(bytes)),
            paused: AtomicUsize::new(0),
        }
    }

    /// The pool of all shards opened without contig tables.
    fn shared() -> Arc<Self> {
        static SHARED: OnceLock<Arc<PackPool>> = OnceLock::new();
        SHARED
            .get_or_init(|| Arc::new(Self::new(PACK_BYTES)))
            .clone()
    }

    fn get(&self, id: u64) -> Option<Arc<ClusterSequence>> {
        (read(&self.open).cache.get(&id)).map(|open| open.value().0.clone())
    }

    /// Keeps `pack` if its `weight` fits the budget, unless paused; the cache would hold a larger
    /// one anyway. A pause clears under the write lock, so it also drops this insert.
    fn keep(&self, id: u64, pack: &Arc<ClusterSequence>, weight: usize) {
        let open = read(&self.open);
        if weight <= open.bytes && !self.is_paused() {
            open.cache.insert(id, (pack.clone(), weight));
        }
    }

    /// Drops kept directories, resets foyer shard usage and admits none until `resume`.
    fn pause(&self) {
        self.paused.fetch_add(1, Ordering::SeqCst);
        let mut open = write(&self.open);
        *open = OpenPacks::new(open.bytes);
    }

    /// Ends a `pause`.
    fn resume(&self) {
        self.paused.fetch_sub(1, Ordering::SeqCst);
    }

    fn is_paused(&self) -> bool {
        self.paused.load(Ordering::SeqCst) > 0
    }

    /// Sets the budget to `bytes`; a changed one drops the kept directories, which readers that
    /// hold them still share.
    fn resize(&self, bytes: usize) {
        let mut open = write(&self.open);
        if open.bytes != bytes {
            *open = OpenPacks::new(bytes);
        }
    }

    /// The budget in bytes.
    fn bytes(&self) -> usize {
        read(&self.open).bytes
    }

    /// The bytes of the kept directories.
    fn usage(&self) -> usize {
        read(&self.open).cache.usage()
    }
}

/// The exact decoded bytes that an open cluster or slot pack holds, charged to its pool.
fn pack_weight(pack: &ClusterSequence) -> usize {
    pack.resident_bytes()
}

/// Metadata, decoded-cache key and singleflight handle for one cluster or slot pack. The key is
/// the process-unique id of its first open, which every reopen keeps, so cached tiles stay valid.
struct PackSlot {
    record: ClusterRecord,
    id: OnceLock<u64>,
    opening: Mutex<()>,
    live: Mutex<Weak<ClusterSequence>>,
}

impl PackSlot {
    fn new(record: &ClusterRecord) -> Self {
        Self {
            record: record.clone(),
            id: OnceLock::new(),
            opening: Mutex::new(()),
            live: Mutex::new(Weak::new()),
        }
    }

    /// The pack if `pool` keeps it.
    fn kept(&self, pool: &PackPool) -> Option<Arc<ClusterSequence>> {
        pool.get(*self.id.get()?)
    }

    /// Whether the pack is open: kept in `pool` or held by a reader.
    fn is_open(&self, pool: &PackPool) -> bool {
        self.kept(pool).is_some() || lock(&self.live).strong_count() > 0
    }

    /// The open pack: kept in `pool`, still held by a reader, or else opened by `open` with the
    /// id of the slot, none at first, by the first thread that asks while the others wait for
    /// it. A failed open keeps nothing, so the next ask tries again.
    fn get_or_open(
        &self,
        pool: &PackPool,
        open: impl FnOnce(&ClusterRecord, Option<u64>) -> Result<ClusterSequence, IndexError>,
    ) -> Result<Arc<ClusterSequence>, IndexError> {
        if let Some(pack) = self.kept(pool) {
            return Ok(pack);
        }
        let _opening = lock(&self.opening);
        if let Some(pack) = self.kept(pool) {
            return Ok(pack);
        }
        let pack = match lock(&self.live).upgrade() {
            Some(pack) => pack,
            None => Arc::new(open(&self.record, self.id.get().copied())?),
        };
        let id = *self.id.get_or_init(|| pack.id());
        *lock(&self.live) = Arc::downgrade(&pack);
        pool.keep(id, &pack, pack_weight(&pack));
        Ok(pack)
    }
}

/// Opens the cluster of `record` in its sequence file `file` under `id`, or under a fresh id at
/// its first open, storing decoded blocks in `decoded`.
fn open_slot(
    file: Arc<dyn ReadAt>,
    record: &ClusterRecord,
    id: Option<u64>,
    decoded: Arc<DecodedCache>,
) -> Result<ClusterSequence, IndexError> {
    let id = id.unwrap_or_else(ClusterSequence::next_id);
    open_cluster_in(file, record, id, decoded)
}

/// The slot packs that the mixed samples of a shard name, opened on use and kept in the pool of
/// the shard, with the source of each sequence file once a sample needed it.
pub(crate) struct SlotPacks {
    clusters: Arc<[PackSlot]>,
    sources: Vec<OnceLock<Arc<dyn ReadAt>>>,
    pool: Arc<PackPool>,
    decoded: Arc<DecodedCache>,
}

impl SlotPacks {
    /// The packs of the mixed samples of `manifest` among its `clusters`, kept in `pool`; none
    /// without mixed samples.
    fn new(
        manifest: &Manifest,
        clusters: &Arc<[PackSlot]>,
        pool: &Arc<PackPool>,
        decoded: &Arc<DecodedCache>,
    ) -> Option<Self> {
        let named = (manifest.entries.iter()).filter_map(|entry| entry.mixed.as_deref());
        let mut packs = named.flat_map(|mixed| &mixed.packs).peekable();
        packs.peek()?;
        let sources = (0..manifest.sequence_files.len()).map(|_| OnceLock::new());
        Some(Self {
            clusters: clusters.clone(),
            sources: sources.collect(),
            pool: pool.clone(),
            decoded: decoded.clone(),
        })
    }

    /// The slot of `cluster`, which a mixed sample names.
    fn slot(&self, cluster: u32) -> Result<&PackSlot, IndexError> {
        (self.clusters.get(cluster as usize))
            .ok_or_else(|| IndexError::format("the manifest names no such slot pack"))
    }

    /// Opens those of `clusters` that are not open, reading the header and directory of each,
    /// `OPEN_BATCH` at a time per file and checking them on all threads. A failed read or open
    /// leaves the pack to its first use, which fails as before.
    fn open_batch(&self, clusters: &[u32]) {
        // A paused pool keeps nothing, so the packs opened here would close at once.
        if self.pool.is_paused() {
            return;
        }
        // A batch fills at most the room that the pool has left, so it evicts none of the packs
        // that it opens; a pool that holds them all opens all at once.
        let mut room = self.pool.bytes().saturating_sub(self.pool.usage());
        let mut files = BTreeMap::<usize, Vec<&PackSlot>>::new();
        for &cluster in clusters {
            let Ok(slot) = self.slot(cluster) else {
                continue;
            };
            if slot.is_open(&self.pool) {
                continue;
            }
            let weight =
                (slot.record.meta_bytes.saturating_mul(OPEN_WEIGHT)).saturating_add(OPEN_FIXED);
            let weight = usize::try_from(weight);
            let Some(left) = weight.ok().and_then(|weight| room.checked_sub(weight)) else {
                continue;
            };
            room = left;
            files.entry(slot.record.file).or_default().push(slot);
        }
        let wrong = || IndexError::format("the manifest names no such slot pack");
        for (file, slots) in files {
            let Some(source) = self.sources.get(file).and_then(OnceLock::get) else {
                continue;
            };
            // On CLI CephFS (`kernel_advice`) and tmpfs/RAM, advise headers (when disk/Ceph) and
            // open directly across threads so demand opens coalesce via `get_or_open`.
            if source.kernel_advice() || source.is_memory_backed() {
                for batch in slots.chunks(OPEN_BATCH) {
                    if !source.is_memory_backed() {
                        let mut ranges: Vec<(u64, u64)> = (batch.iter())
                            .map(|slot| {
                                let start = slot.record.offset;
                                (start, start.saturating_add(slot.record.meta_bytes))
                            })
                            .collect();
                        will_need_ranges(source.as_ref(), &mut ranges);
                    }
                    batch.par_iter().for_each(|slot| {
                        let _ = slot.get_or_open(&self.pool, |record, id| {
                            open_slot_pack(source.clone(), record, id, self.decoded.clone())
                        });
                    });
                }
                continue;
            }
            for batch in slots.chunks(OPEN_BATCH) {
                // A pack that a demand open read meanwhile is not read again.
                let batch: Vec<&PackSlot> = (batch.iter().copied())
                    .filter(|slot| !slot.is_open(&self.pool))
                    .collect();
                if batch.is_empty() {
                    continue;
                }
                let mut metas: Vec<Vec<u8>> = (batch.iter())
                    .map(|slot| vec![0; slot.record.meta_bytes as usize])
                    .collect();
                let mut reads: Vec<(u64, &mut [u8])> = (batch.iter().zip(&mut metas))
                    .map(|(slot, meta)| (slot.record.offset, meta.as_mut_slice()))
                    .collect();
                if source.read_ranges_at(&mut reads).is_err() {
                    continue;
                }
                batch.par_iter().zip(metas).for_each(|(slot, meta)| {
                    let _ = slot.get_or_open(&self.pool, |record, id| {
                        let id = id.unwrap_or_else(ClusterSequence::next_id);
                        let pack = cluster_meta_in(
                            source.clone(),
                            record,
                            &meta,
                            id,
                            self.decoded.clone(),
                        )?;
                        pack.slot_pack().then_some(pack).ok_or_else(wrong)
                    });
                });
            }
        }
    }

    /// Batch-reads and decodes missing `SlotPage`s across open packs so `plan_slot_reads` emits
    /// full data hints instead of stalling on per-page round trips.
    fn warm_pages(&self, slots: &BTreeMap<u32, Vec<(usize, Range<u64>)>>, advised_hint: bool) {
        if self.pool.is_paused() {
            return;
        }
        let budget = self.decoded.limit_bytes() / 2;
        if budget == 0 {
            return;
        }
        type PageJob = (u64, usize, (Arc<ClusterSequence>, usize));
        let mut by_file = BTreeMap::<usize, Vec<PageJob>>::new();
        let mut claims = Vec::new();
        let mut waits = Vec::new();
        let mut total_bytes = 0usize;
        for (&cluster, requests) in slots {
            let Ok(slot) = self.slot(cluster) else {
                continue;
            };
            let Some(source) = self.sources.get(slot.record.file).and_then(OnceLock::get) else {
                continue;
            };
            if source.read_cost() == ReadCost::Request || source.is_memory_backed() {
                continue;
            }
            let Some(pack) = self.open_already(cluster) else {
                continue;
            };
            let base = slot.record.offset;
            let (pages, claim, pending) = pack.claim_pages(requests, &mut total_bytes, budget);
            claims.push(claim);
            waits.extend(pending);
            for (page, range) in pages {
                let len = (range.end - range.start) as usize;
                by_file.entry(slot.record.file).or_default().push((
                    base + range.start,
                    len,
                    (Arc::clone(&pack), page),
                ));
            }
        }
        for (file, mut jobs) in by_file {
            let Some(source) = self.sources.get(file).and_then(OnceLock::get) else {
                continue;
            };
            jobs.sort_unstable_by_key(|&(off, _, _)| off);
            if advised_hint && source.kernel_advice() {
                let mut ranges: Vec<(u64, u64)> = jobs
                    .iter()
                    .map(|&(off, len, _)| (off, off.saturating_add(len as u64)))
                    .collect();
                will_need_ranges(source.as_ref(), &mut ranges);
                for (_, _, (pack, page)) in jobs {
                    pack.warm_page(page);
                }
                continue;
            }
            let cost = source.read_cost();
            read_coalesced(
                source.as_ref(),
                &jobs,
                cost.join_gap(),
                cost.join_limit(),
                8 << 20,
                |(pack, page), bytes| pack.install_page(*page, bytes),
            );
        }
        drop(claims);
        for wait in waits {
            wait.wait();
        }
    }

    /// Coalesced 3-wave CephFS prefetch of missing pages, slices, and exact referenced `Rep`/
    /// `Literal` tiles across `slots`, returning temporary decoded `Literal` tiles up to `lit_cap`.
    fn warm_pack_blocks(
        &self,
        slots: &BTreeMap<u32, Vec<(usize, Range<u64>)>>,
        lit_cap: usize,
    ) -> LitTiles {
        if self.pool.is_paused() || slots.is_empty() {
            return LitTiles::default();
        }
        let budget = self.decoded.limit_bytes();
        if budget == 0 {
            return LitTiles::default();
        }
        let to_open: Vec<u32> = slots
            .keys()
            .copied()
            .filter(|&c| self.open_already(c).is_none())
            .collect();
        if !to_open.is_empty() {
            self.open_batch(&to_open);
        }
        self.warm_pages(slots, false);
        type SliceJob = (
            u64,
            usize,
            (Arc<ClusterSequence>, usize, usize, Option<usize>),
        );
        let mut by_file = BTreeMap::<usize, Vec<SliceJob>>::new();
        let mut slice_claims = Vec::new();
        let mut slice_waits = Vec::new();
        let mut slice_est = 0usize;
        let slice_cap = budget / 4;
        for (&cluster, requests) in slots {
            let Ok(slot) = self.slot(cluster) else {
                continue;
            };
            let Some(pack) = self.open_already(cluster) else {
                continue;
            };
            let base = slot.record.offset;
            let (slices, claim, pending) = pack.claim_slices(requests, &mut slice_est, slice_cap);
            slice_claims.push(claim);
            slice_waits.extend(pending);
            for (tile, group, page_idx, range) in slices {
                let len = (range.end - range.start) as usize;
                by_file.entry(slot.record.file).or_default().push((
                    base + range.start,
                    len,
                    (Arc::clone(&pack), tile, group, page_idx),
                ));
            }
        }
        for (file, mut jobs) in by_file {
            let Some(source) = self.sources.get(file).and_then(OnceLock::get) else {
                continue;
            };
            jobs.sort_unstable_by_key(|&(off, _, _)| off);
            let cost = source.read_cost();
            read_coalesced(
                source.as_ref(),
                &jobs,
                cost.join_gap(),
                cost.join_limit(),
                8 << 20,
                |(pack, tile, group, page_idx), bytes| {
                    pack.install_slice(*tile, *group, *page_idx, bytes);
                },
            );
        }
        drop(slice_claims);
        for wait in slice_waits {
            wait.wait();
        }
        type TileJob = (u64, usize, (Arc<ClusterSequence>, bool, usize));
        let mut tile_files = BTreeMap::<usize, Vec<TileJob>>::new();
        let mut tile_claims = Vec::new();
        let mut tile_waits = Vec::new();
        let mut lit_est = 0usize;
        for (&cluster, requests) in slots {
            let Ok(slot) = self.slot(cluster) else {
                continue;
            };
            let Some(pack) = self.open_already(cluster) else {
                continue;
            };
            let base = slot.record.offset;
            let (tiles, claim, pending) = pack.claim_tiles(requests, &mut lit_est, lit_cap);
            tile_claims.push(claim);
            for (is_lit, tile, wait) in pending {
                tile_waits.push((pack.id(), is_lit, tile, wait));
            }
            for (is_lit, tile, range) in tiles {
                let len = (range.end - range.start) as usize;
                tile_files.entry(slot.record.file).or_default().push((
                    base + range.start,
                    len,
                    (Arc::clone(&pack), is_lit, tile),
                ));
            }
        }
        let mut lits = LitTiles::default();
        for (file, mut jobs) in tile_files {
            let Some(source) = self.sources.get(file).and_then(OnceLock::get) else {
                continue;
            };
            jobs.sort_unstable_by_key(|&(off, _, _)| off);
            let cost = source.read_cost();
            read_coalesced(
                source.as_ref(),
                &jobs,
                cost.join_gap(),
                cost.join_limit(),
                16 << 20,
                |(pack, is_lit, tile), bytes| {
                    if let Some(decoded) = pack.decode_tile_block(*is_lit, *tile, bytes) {
                        lits.insert((pack.id(), *tile), decoded);
                    }
                },
            );
        }
        drop(tile_claims);
        for (pack_id, is_lit, tile, wait) in tile_waits {
            if is_lit {
                if let Some(decoded) = wait.wait_tile() {
                    lits.insert((pack_id, tile), decoded);
                }
            } else {
                wait.wait();
            }
        }
        lits
    }
}

/// Reads offset-sorted `items` in coalesced `read_ranges_at` waves (merging spans within `gap`
/// up to `join_limit` per read and `wave_limit` bytes per wave).
fn read_coalesced<T>(
    source: &dyn ReadAt,
    items: &[(u64, usize, T)],
    gap: u64,
    join_limit: u64,
    wave_limit: usize,
    mut visit: impl FnMut(&T, &[u8]),
) {
    let mut at = 0usize;
    while at < items.len() {
        let start = at;
        let mut joined: Vec<(u64, u64, usize, usize)> = Vec::new();
        let mut wave_bytes = 0usize;
        while at < items.len() {
            let (off, len, _) = &items[at];
            let end = off.saturating_add(*len as u64);
            let extended = if let Some(last) = joined.last() {
                let next_end = last.1.max(end);
                let gap_len = off.saturating_sub(last.1);
                let max_gap = if gap >= (64 << 10) {
                    gap
                } else {
                    gap.min((*len as u64).saturating_mul(2).max(4096))
                };
                gap_len <= max_gap && next_end.saturating_sub(last.0) <= join_limit
            } else {
                false
            };
            let add_bytes = if extended {
                let last = joined.last().unwrap();
                last.1.max(end).saturating_sub(last.1) as usize
            } else {
                *len
            };
            if at > start
                && ((!extended && joined.len() >= OPEN_BATCH)
                    || wave_bytes.saturating_add(add_bytes) > wave_limit)
            {
                break;
            }
            if extended {
                let last = joined.last_mut().unwrap();
                last.1 = last.1.max(end);
                last.3 = at + 1;
            } else {
                joined.push((*off, end, at, at + 1));
            }
            wave_bytes += add_bytes;
            at += 1;
        }
        let mut raw = vec![0u8; wave_bytes];
        let mut reads: Vec<(u64, &mut [u8])> = Vec::with_capacity(joined.len());
        let mut span_starts = Vec::with_capacity(joined.len());
        let mut rest = raw.as_mut_slice();
        let mut cursor = 0usize;
        for &(j_start, j_end, _, _) in &joined {
            let j_len = (j_end - j_start) as usize;
            let (part, tail) = rest.split_at_mut(j_len);
            rest = tail;
            reads.push((j_start, part));
            span_starts.push(cursor);
            cursor += j_len;
        }
        if source.read_ranges_at(&mut reads).is_err() {
            continue;
        }
        for (&(j_start, _, lo, hi), &buf_at) in joined.iter().zip(span_starts.iter()) {
            for (off, len, item) in &items[lo..hi] {
                let rel = (*off - j_start) as usize;
                visit(item, &raw[buf_at + rel..buf_at + rel + *len]);
            }
        }
    }
}

/// Slot packs whose headers and directories one batch of reads asks for at once.
const OPEN_BATCH: usize = 256;

/// Bytes that an open slot pack takes, with margin: 4 KiB and 6 per stored byte of its
/// directory. Compact 8,192-slot metagenome packs take ~4.0-4.4 per stored byte.
const OPEN_WEIGHT: u64 = 6;
const OPEN_FIXED: u64 = 4 << 10;

/// Opens the slot pack of `record` in its sequence file `file` as `open_slot` does; an error
/// when the manifest names a cluster that is no slot pack.
fn open_slot_pack(
    file: Arc<dyn ReadAt>,
    record: &ClusterRecord,
    id: Option<u64>,
    decoded: Arc<DecodedCache>,
) -> Result<ClusterSequence, IndexError> {
    let pack = open_slot(file, record, id, decoded)?;
    (pack.slot_pack().then_some(pack))
        .ok_or_else(|| IndexError::format("the manifest names no such slot pack"))
}

impl PackOpener for SlotPacks {
    fn open_pack(&self, cluster: u32) -> Result<Arc<ClusterSequence>, IndexError> {
        let wrong = || IndexError::format("the manifest names no such slot pack");
        self.slot(cluster)?.get_or_open(&self.pool, |record, id| {
            let source = (self.sources.get(record.file)).and_then(OnceLock::get);
            open_slot_pack(
                source.ok_or_else(wrong)?.clone(),
                record,
                id,
                self.decoded.clone(),
            )
        })
    }

    fn open_already(&self, cluster: u32) -> Option<Arc<ClusterSequence>> {
        self.slot(cluster).ok()?.kept(&self.pool)
    }
}

fn table_shards(bytes: usize) -> usize {
    if bytes >= (64 << 20) { 16 } else { 1 }
}

/// An empty cache of tables of at most `bytes` bytes together. Large budgets shard across 16
/// buckets to reduce lock contention; entries above the per-shard capacity are rejected in `keep`.
fn table_cache(bytes: usize) -> TableCache {
    let entries = foyer::CacheBuilder::new(bytes.max(1))
        .with_shards(table_shards(bytes))
        .with_eviction_config(foyer::SieveConfig {})
        .with_weighter(|_: &(u64, u32), table: &KeptTable| table_weight(table))
        .build();
    TableCache {
        entries,
        budget: bytes,
        blocks: None,
    }
}

/// The cache behind `lock`; a thread that panicked holding it leaves a whole cache.
fn read<T>(lock: &RwLock<T>) -> std::sync::RwLockReadGuard<'_, T> {
    lock.read()
        .unwrap_or_else(std::sync::PoisonError::into_inner)
}

fn write<T>(lock: &RwLock<T>) -> std::sync::RwLockWriteGuard<'_, T> {
    lock.write()
        .unwrap_or_else(std::sync::PoisonError::into_inner)
}

/// Sizes and counts of a shard, for `jam stats`.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq, Serialize)]
pub struct ShardStats {
    /// Entries of the shard.
    pub entries: u64,
    /// Contigs of all entries.
    pub contigs: u64,
    /// Bases of all entries.
    pub bases: u64,
    /// Stored seeds of the sketch.
    pub seeds: u64,
    /// Stored seeds of the main tier.
    pub main_seeds: u64,
    /// Stored seeds of the overflow tier.
    pub overflow_seeds: u64,
    /// Distinct color sets of the sketch.
    pub color_sets: u64,
    /// Seed locations of all entries.
    pub seed_locations: u64,
    /// Bytes of the sketch part of the seeds file.
    pub sketch_bytes: u64,
    /// Bytes of the locator part of the seeds file, 0 without it (includes `posting_bytes`).
    pub locator_bytes: u64,
    /// Bytes of the shared posting table (section 9), a part of `locator_bytes`.
    pub posting_bytes: u64,
    /// Bytes of the sequences of all entries: packed sequences and clusters.
    pub packed_bytes: u64,
    /// Clusters that store entries, slot packs included, and the entries that whole clusters
    /// store.
    pub clusters: u64,
    pub clustered_entries: u64,
    /// Slot packs among the clusters, which store contigs that mixed samples share.
    pub slot_packs: u64,
    /// Mixed samples: entries that store some of their contigs in slot packs.
    pub mixed_entries: u64,
    /// Bytes of the clusters, a part of `packed_bytes`.
    pub delta_bytes: u64,
    /// Bytes in RAM of the page tables of the seeds file.
    pub table_bytes: u64,
    /// Bytes in RAM of the overflow filter of the seeds file.
    pub filter_bytes: u64,
}

/// The pause of the contig tables of a shard, ended when it is dropped.
pub struct TablesPause<'a>(&'a Shard);

impl Drop for TablesPause<'_> {
    fn drop(&mut self) {
        self.0.resume_tables();
    }
}

/// A shard opened from a local directory or an S3 prefix.
pub struct Shard {
    files: ShardFiles,
    verified: Vec<Option<Arc<[AtomicU16]>>>,
    head: IndexHead,
    seeds: SeedFile,
    /// Wall seconds that opening took.
    open_seconds: f64,
    /// Whether a search has reported `open_seconds` already.
    open_reported: AtomicBool,
    /// The checked contig tables that the shards opened with them keep, so the queries of a run
    /// decode the table of an entry they all reach once; `None` keeps none.
    tables: Option<Arc<ContigTables>>,
    /// The number of the shard in `tables`.
    number: u64,
    /// Process-unique key for decoded superblock cache entries of this open shard.
    uid: u64,
    /// Each cluster and slot pack, opened on use and shared by all its entries.
    clusters: Arc<[PackSlot]>,
    /// The open directories that this shard keeps with others.
    pool: Arc<PackPool>,
    /// The decoded cluster blocks that this shard keeps with others.
    decoded: Arc<DecodedCache>,
    /// The slot packs of the mixed samples, if there are any.
    packs: Option<Arc<SlotPacks>>,
}

impl Shard {
    /// Whether an S3 object was found replaced since the shard was opened. Its reads then fail
    /// until the shard is opened again, with a new manifest.
    pub fn is_stale(&self) -> bool {
        self.files.is_stale()
    }

    /// Opens the shard at `location` as `options` say. Only headers and sizes are checked;
    /// `verify` reads everything.
    pub fn open_with(location: &Location, options: &ShardOptions) -> Result<Self, IndexError> {
        Self::open_with_head(
            location,
            options,
            location.shard_head(options.pins.is_none())?,
        )
    }

    /// Opens the shard at `location` as `options` say, with the head of its seeds file already
    /// read.
    pub fn open_with_head(
        location: &Location,
        options: &ShardOptions,
        head: IndexHead,
    ) -> Result<Self, IndexError> {
        let plan = match &options.pins {
            Some(cache) => Plan::read(cache, &head.digest)?,
            None => None,
        };
        Self::open_with_plan(location, options, head, plan.as_ref(), false)
    }

    /// As `open_with_head`, with the pins of `plan`, which the caller read and admitted.
    pub(crate) fn open_with_plan(
        location: &Location,
        options: &ShardOptions,
        mut head: IndexHead,
        plan: Option<&Plan>,
        search: bool,
    ) -> Result<Self, IndexError> {
        let started = Instant::now();
        let files = ShardFiles::new(location, options, &head, plan, search)?;
        let manifest = &head.manifest;
        let parameters = manifest.parameters;
        let entries = manifest.entries.len() as u64;
        let load = files.load_plan();
        let (source, sequences) =
            if !matches!(load.seeds, SeedLoad::Stream) && !load.sequences.is_empty() {
                let (source, sequences) =
                    rayon::join(|| files.open_seeds(), || files.preload_sequences());
                (source?, Some(sequences))
            } else {
                (files.open_seeds()?, None)
            };
        let mut seeds = if matches!(location, Location::S3 { .. }) {
            if location.changes() != head.changes {
                return Err(std::io::Error::other(crate::storage::ChangedError).into());
            }
            SeedFile::open_header(source, head.header, head.metadata.take())?
        } else {
            SeedFile::open(source)?
        };
        check_parameters(seeds.header(), &parameters)?;
        seeds.scheme = Some(parameters.scheme);
        if seeds.entry_count() != entries
            || seeds.bucket_bits() != u32::from(parameters.bucket_bits)
            || seeds.seed_count() != manifest.stored_seeds
            || seeds.sketch_part() != manifest.sketch_part
            || seeds.locator_part() != manifest.locator_part
            || seeds.manifest_range().end != head.bytes
        {
            return Err(IndexError::format(
                "the seeds file differs from the manifest",
            ));
        }
        sequences.unwrap_or_else(|| files.preload_sequences())?;
        if match &load.seeds {
            SeedLoad::Whole => true,
            SeedLoad::Ranges(ranges) => ranges.contains(&manifest.sketch_part),
            SeedLoad::Stream => false,
        } {
            seeds.index_colors(options.ram_budget.saturating_sub(load.ram_bytes));
        } else if !files.is_remote() && (!options.network_only || files.on_ceph) {
            seeds.cache_pages(options.ram_budget.saturating_sub(load.ram_bytes));
        }
        let clusters: Arc<[PackSlot]> = manifest.clusters.iter().map(PackSlot::new).collect();
        // Only whole-file anonymous copies are immutable. Neither tmpfs nor a file mmap qualifies.
        let mut verified = vec![None; manifest.sequence_files.len()];
        for &index in &files.load_plan().sequences {
            let count = manifest.sequence_files[index]
                .bytes
                .div_ceil(packed::BLOCK_BYTES);
            verified[index] = Some((0..count).map(|_| AtomicU16::new(0)).collect());
        }
        let pool = (options.tables.as_ref()).map_or_else(PackPool::shared, |t| t.packs.clone());
        let decoded =
            (options.tables.as_ref()).map_or_else(DecodedCache::shared, |t| t.decoded.clone());
        if let Some(tables) = &options.tables {
            let slot = seeds.use_posting_room(tables.postings_room.clone(), tables.raising.clone());
            crate::storage::lock(&tables.postings).push(slot);
        }
        let packs = SlotPacks::new(manifest, &clusters, &pool, &decoded).map(Arc::new);
        Ok(Self {
            verified,
            files,
            head,
            seeds,
            open_seconds: started.elapsed().as_secs_f64(),
            open_reported: AtomicBool::new(false),
            tables: options.tables.clone(),
            number: (options.tables.as_ref()).map_or(0, |tables| tables.shard_number()),
            uid: ClusterSequence::next_id(),
            clusters,
            pool,
            decoded,
            packs,
        })
    }

    /// Wall seconds that opening the shard took, the first time they are asked for, then 0: a
    /// shard kept open, as by a server, counts its open once.
    pub fn take_open_seconds(&self) -> f64 {
        if self.open_reported.swap(true, Ordering::Relaxed) {
            0.0
        } else {
            self.open_seconds
        }
    }

    /// The manifest of the shard.
    pub fn manifest(&self) -> &Manifest {
        &self.head.manifest
    }

    /// The RAM of the block cache that the shard is read through, if any.
    pub fn cache_ram(&self) -> Option<u64> {
        self.files.cache_ram()
    }

    /// Anonymous RAM bytes preloaded for this shard according to its load plan.
    pub fn ram_bytes(&self) -> u64 {
        self.files.ram_bytes()
    }

    /// The storage load strategy chosen when this shard was opened.
    pub fn load_plan(&self) -> &super::LoadPlan {
        self.files.load_plan()
    }

    /// The seeds file (stages 1 and 2).
    pub fn seed_file(&self) -> &SeedFile {
        &self.seeds
    }

    /// Charge the CLI page caches to the table allowance and release both on a retry.
    pub(crate) fn reserve_pages(&mut self, room: u64) -> u64 {
        let Some(tables) = self.tables.as_ref().filter(|_| self.is_network()) else {
            return 0;
        };
        // Cold seed reads hint ahead, with half of the room for the pages in flight, or at least
        // the window they read.
        let ahead = super::seed_file::NETWORK_AHEAD.min(room / 2);
        let ahead = if ahead < 4 << 20 { 0 } else { ahead };
        self.seeds.hint_ahead = self.files.search.then_some(ahead);
        if self.seeds.page_pause.is_none() {
            self.seeds
                .cache_pages(room.saturating_sub(self.ram_bytes()));
            if let Some(cache) = &self.seeds.pages {
                crate::storage::lock(&tables.pages).push(cache.clone());
            }
            self.seeds.page_pause = Some(tables.raising.clone());
        }
        self.seeds
            .pages
            .as_ref()
            .map_or(0, |cache| crate::storage::lock(cache).capacity() as u64)
    }

    /// The block-indexed contig table of an entry from its packed sequence file, checked against
    /// the manifest.
    pub fn contig_table(&self, entry: u32) -> Result<ContigTable, IndexError> {
        if let Some((cluster, local)) = self.cluster_member(entry)? {
            return Ok(ContigTable::clone(cluster.table(local)?));
        }
        let (record, sequence) = self.stored_record(entry)?;
        let file = self.files.sequence(sequence.file)?;
        checked_table(file, record, sequence).map(|(table, _)| table)
    }

    /// Empties the contig tables and open packs that this shard keeps with others and keeps
    /// none until `resume_tables`, while a limit of stage 3 is raised.
    fn pause_tables(&self) {
        if let Some(tables) = &self.tables {
            tables.pause();
        }
    }

    /// Ends a `pause_tables`.
    fn resume_tables(&self) {
        if let Some(tables) = &self.tables {
            tables.resume();
        }
    }

    /// A `pause_tables` that ends when the result is dropped, also when a panic unwinds.
    pub fn paused_tables(&self) -> TablesPause<'_> {
        self.pause_tables();
        TablesPause(self)
    }

    /// Opens the packed sequence of an entry (stage 3) with its contig table.
    pub fn packed(&self, entry: u32) -> Result<PackedSequence, IndexError> {
        if let Some((cluster, local)) = self.cluster_member(entry)? {
            return PackedSequence::from_cluster(cluster, local);
        }
        let (record, sequence) = self.stored_record(entry)?;
        let file = self.files.sequence(sequence.file)?;
        let source = SliceSource::new(file.clone(), sequence.range())?;
        let tables = self.tables.as_deref();
        let network =
            !self.is_remote() && source.read_cost_at(0, sequence.bytes) == ReadCost::Network;
        let checked = self.verified[sequence.file]
            .as_ref()
            .filter(|_| sequence.offset.is_multiple_of(packed::BLOCK_BYTES))
            .map(|bits| (bits.clone(), sequence.offset));
        let kept = tables.and_then(|tables| tables.get(self.number, entry));
        let blocks = tables.filter(|_| network).and_then(ContigTables::blocks);
        let (table, names, super_index) = match kept {
            Some(kept) => {
                if !network && !self.is_remote() && checked.is_none() {
                    verify_header(file.clone(), sequence, kept.header.as_ref())?;
                }
                (kept.table, kept.names, kept.super_index)
            }
            None => {
                let (table, names) = checked_table(file.clone(), record, sequence)?;
                let header = (!network && !self.is_remote() && checked.is_none())
                    .then(|| meta_header(file.as_ref(), sequence.meta_offset))
                    .transpose()?;
                let super_index = super_slot(&names);
                let kept = KeptTable {
                    table: Arc::new(table),
                    names,
                    header,
                    super_index,
                };
                if let Some(tables) = tables {
                    tables.keep(self.number, entry, &kept);
                }
                (kept.table, kept.names, kept.super_index)
            }
        };
        let mixed = match record.mixed.as_deref() {
            Some(mixed) => Some(Arc::new(self.mixed_sample(mixed, names.placement.clone())?)),
            None => None,
        };
        let mut packed = PackedSequence::open_checked(Arc::new(source), table, names);
        packed.super_index = super_index;
        packed.mixed = mixed;
        packed.verified = checked;
        packed.advised = self.search_ceph();
        if !self.is_remote() {
            packed.decoded = Some((self.decoded.clone(), self.uid, entry));
        }
        if let Some(blocks) = blocks {
            packed.cache = Some((blocks, self.number, entry));
            packed.network = Some((file, sequence.offset));
        }
        Ok(packed)
    }

    pub(crate) fn peer_sequence(
        &self,
        object: S3Object,
        location: &str,
        meta: Range<u64>,
        range: Range<u64>,
        table_bytes: u64,
    ) -> Result<PackedSequence, IndexError> {
        let object = Arc::new(object);
        let source: Arc<dyn ReadAt> = if let Some(cache) = &self.files.cache {
            let digest = sha256_hex(&[location.as_bytes(), &object.size().to_le_bytes()]);
            let cached = cache.wrap(object.clone(), &digest, Some(packed::BLOCK_BYTES))?;
            Arc::new(Checked::new(Arc::new(cached), object))
        } else {
            object
        };
        let meta = SliceSource::new(source.clone(), meta)?;
        let slice = SliceSource::new(source, range)?;
        let (table, names) = packed::read_table_sized(&meta, slice.size(), table_bytes, None)?;
        Ok(PackedSequence::open_checked(
            Arc::new(slice),
            Arc::new(table),
            names,
        ))
    }

    pub(crate) fn is_remote(&self) -> bool {
        self.files.is_remote()
    }

    pub(crate) fn is_network(&self) -> bool {
        self.files.on_ceph
    }

    /// Whether CLI search opened this CephFS shard: reads ahead by advice, never by speculation.
    pub(crate) fn search_ceph(&self) -> bool {
        self.files.search
    }

    pub(crate) fn sequence_order(&self, entry: u32) -> (usize, u64, u32) {
        let manifest = self.manifest();
        let cluster = (manifest.entries.get(entry as usize)).and_then(|record| record.cluster);
        if let Some(record) = cluster.and_then(|at| manifest.clusters.get(at.cluster as usize)) {
            return (record.file, record.offset, entry);
        }
        self.stored_record(entry)
            .map_or((usize::MAX, u64::MAX, entry), |(_, sequence)| {
                (sequence.file, sequence.offset, entry)
            })
    }

    /// Asks for the metadata and the stored blocks of bases `ranges` (entry coordinates) of
    /// the packed sequence of an entry, so later reads find them. It never changes what is read.
    pub fn will_need_bases(&self, entry: u32, ranges: impl IntoIterator<Item = Range<u64>>) {
        self.hint_entries(std::iter::once((entry, ranges)), false);
    }

    /// Whether entry `entry` stores part of its contigs in shared slot packs.
    pub(crate) fn is_mixed(&self, entry: u32) -> bool {
        (self.manifest().entries.get(entry as usize)).is_some_and(|record| record.mixed.is_some())
    }

    /// Batch-fetches missing CephFS blocks for `windows` of `packed` (slot packs, whole-entry
    /// clusters, and own frames) in coalesced parallel waves before alignment starts.
    pub(crate) fn warm_network_entry(
        &self,
        packed: &PackedSequence,
        windows: &[(u32, &[Range<u64>])],
    ) {
        if !self.is_network() || windows.is_empty() || self.decoded.limit_bytes() == 0 {
            return;
        }
        const ENTRY_LIT_CAP: usize = 16 << 20;
        const ENTRY_OWN_CAP: u64 = 8 << 20;
        if let Some((cluster, local)) = packed.cluster_member() {
            let mut reqs = Vec::new();
            for &(contig, ranges) in windows {
                let Ok(bounds) = packed.contig_range(contig as usize) else {
                    continue;
                };
                for r in ranges {
                    let end = r.end.min(bounds.end - bounds.start);
                    if r.start < end {
                        reqs.push((local, bounds.start + r.start..bounds.start + end));
                    }
                }
            }
            if reqs.is_empty() {
                return;
            }
            let source = cluster.source();
            let cost = source.read_cost();
            type SliceItem = (u64, usize, (usize, usize, Option<usize>));
            let mut slice_est = 0usize;
            let slice_cap = self.decoded.limit_bytes() / 4;
            let (slices, slice_claim, slice_waits) =
                cluster.claim_slices(&reqs, &mut slice_est, slice_cap);
            let mut slice_jobs: Vec<SliceItem> = slices
                .into_iter()
                .map(|(t, g, p, r)| (r.start, (r.end - r.start) as usize, (t, g, p)))
                .collect();
            slice_jobs.sort_unstable_by_key(|&(off, _, _)| off);
            read_coalesced(
                source.as_ref(),
                &slice_jobs,
                cost.join_gap(),
                cost.join_limit(),
                8 << 20,
                |&(t, g, p), bytes| cluster.install_slice(t, g, p, bytes),
            );
            drop(slice_claim);
            for wait in slice_waits {
                wait.wait();
            }
            let mut lit_est = 0usize;
            let (tiles, tile_claim, tile_waits) =
                cluster.claim_tiles(&reqs, &mut lit_est, ENTRY_LIT_CAP);
            let mut tile_jobs: Vec<(u64, usize, (bool, usize))> = tiles
                .into_iter()
                .map(|(is_lit, tile, r)| (r.start, (r.end - r.start) as usize, (is_lit, tile)))
                .collect();
            tile_jobs.sort_unstable_by_key(|&(off, _, _)| off);
            let mut lits = LitTiles::default();
            read_coalesced(
                source.as_ref(),
                &tile_jobs,
                cost.join_gap(),
                cost.join_limit(),
                16 << 20,
                |&(is_lit, tile), bytes| {
                    if let Some(decoded) = cluster.decode_tile_block(is_lit, tile, bytes) {
                        lits.insert((cluster.id(), tile), decoded);
                    }
                },
            );
            drop(tile_claim);
            for (is_lit, tile, wait) in tile_waits {
                if is_lit {
                    if let Some(decoded) = wait.wait_tile() {
                        lits.insert((cluster.id(), tile), decoded);
                    }
                } else {
                    wait.wait();
                }
            }
            packed.set_lits(lits);
            return;
        }
        packed.warm_own_network(windows, ENTRY_OWN_CAP);
        let (Some(mixed), Some(packs)) = (packed.mixed.as_ref(), self.packs.as_ref()) else {
            return;
        };
        let mut slots = BTreeMap::<u32, Vec<(usize, Range<u64>)>>::new();
        for &(contig, ranges) in windows {
            let Some(slot) = mixed.placement.slot(contig as usize) else {
                continue;
            };
            let Some(&cluster) = mixed.packs.get(slot.pack as usize) else {
                continue;
            };
            let Ok(bounds) = packed.contig_range(contig as usize) else {
                continue;
            };
            let len = bounds.end - bounds.start;
            let entry_slots = slots.entry(cluster).or_default();
            for r in ranges {
                let end = r.end.min(len);
                if r.start < end {
                    entry_slots.push((slot.slot as usize, r.start..end));
                }
            }
        }
        if !slots.is_empty() {
            let lits = packs.warm_pack_blocks(&slots, ENTRY_LIT_CAP);
            packed.set_lits(lits);
        }
    }

    pub(crate) fn hint_entries<I: IntoIterator<Item = Range<u64>>>(
        &self,
        entries: impl Iterator<Item = (u32, I)>,
        with_names: bool,
    ) {
        self.hint_windows(entries, 0, with_names);
    }

    /// As `hint_entries`, widening mixed-sample core bin ranges by `flank` only within the
    /// contigs each core range touches, matching Stage 2 alignment windows.
    pub(crate) fn hint_windows<I: IntoIterator<Item = Range<u64>>>(
        &self,
        entries: impl Iterator<Item = (u32, I)>,
        flank: u64,
        with_names: bool,
    ) {
        let mut files = BTreeMap::new();
        let mut clustered = BTreeMap::<u32, Vec<(usize, Range<u64>)>>::new();
        let mut mixed_entries = Vec::new();
        for (entry, ranges) in entries {
            let cluster = (self.manifest().entries.get(entry as usize)).and_then(|e| e.cluster);
            if let Some(ClusterRef { cluster, local }) = cluster {
                let requests = ranges.into_iter().map(|range| (local as usize, range));
                clustered.entry(cluster).or_default().extend(requests);
                continue;
            }
            let Ok((record, sequence)) = self.stored_record(entry) else {
                continue;
            };
            let cached = (self.tables.as_ref()).and_then(|tables| tables.get(self.number, entry));
            let mixed = record.mixed.as_deref();
            let offset = sequence.offset;
            let (file, hints) = match files.entry(sequence.file) {
                std::collections::btree_map::Entry::Occupied(slot) => slot.into_mut(),
                std::collections::btree_map::Entry::Vacant(slot) => {
                    let Ok(file) = self.files.sequence(sequence.file) else {
                        continue;
                    };
                    slot.insert((file, Vec::new()))
                }
            };
            let slow = file.read_cost_at(offset, sequence.bytes) != ReadCost::Local;
            let meta_slow =
                file.read_cost_at(sequence.meta_offset, sequence.meta_bytes) != ReadCost::Local;
            let can_mix = mixed.is_some() && self.tables.is_some() && self.packs.is_some();
            if cached.is_none() && (meta_slow || can_mix) {
                hints.push((sequence.meta_offset, sequence.meta_range().end));
                if let Some(mixed) = mixed {
                    let map = mixed.placement_bytes(record.contigs);
                    hints.push((sequence.range().end - map, sequence.range().end));
                }
            }
            // Mixed samples hint their own frames and targeted slot packs once their table is open.
            match mixed {
                None => {
                    let stored = packed::base_hints(record.bases, ranges);
                    hints.extend(stored.map(|r| (offset + r.start, offset + r.end)));
                }
                Some(_) if can_mix => {
                    let ranges: Vec<_> = ranges.into_iter().collect();
                    if slow || !ranges.is_empty() {
                        mixed_entries.push((entry, ranges));
                    }
                }
                Some(_) => {}
            }
        }
        // The planned reads of all members of a cluster join, so their shared tiles come once. A
        // search hints before its workers start, so one thread would open all clusters in turn.
        let plan = |(index, requests): (u32, Vec<(usize, Range<u64>)>)| {
            Some((index, self.cluster(index).ok()?.plan_reads(&requests)))
        };
        let planned: Vec<_> = match clustered.len() {
            0 | 1 => clustered.into_iter().filter_map(plan).collect(),
            _ => clustered.into_par_iter().filter_map(plan).collect(),
        };
        for (index, planned) in planned {
            let record = &self.manifest().clusters[index as usize];
            let hints = match files.entry(record.file) {
                std::collections::btree_map::Entry::Occupied(slot) => &mut slot.into_mut().1,
                std::collections::btree_map::Entry::Vacant(slot) => {
                    let Ok(file) = self.files.sequence(record.file) else {
                        continue;
                    };
                    &mut slot.insert((file, Vec::new())).1
                }
            };
            let planned = planned.into_iter();
            hints.extend(planned.map(|r| (record.offset + r.start, record.offset + r.end)));
        }
        if !mixed_entries.is_empty() {
            for (file, ranges) in files.values_mut() {
                if (file.kernel_advice() || file.read_cost() == ReadCost::Local)
                    && !ranges.is_empty()
                {
                    hint_sequences(file.as_ref(), std::mem::take(ranges), with_names);
                }
            }
        }
        for (index, ranges) in self.mixed_hints(mixed_entries, flank) {
            let hints = match files.entry(index) {
                std::collections::btree_map::Entry::Occupied(slot) => &mut slot.into_mut().1,
                std::collections::btree_map::Entry::Vacant(slot) => {
                    let Ok(file) = self.files.sequence(index) else {
                        continue;
                    };
                    &mut slot.insert((file, Vec::new())).1
                }
            };
            hints.extend(ranges);
        }
        for (file, ranges) in files.into_values() {
            if !ranges.is_empty() {
                hint_sequences(file.as_ref(), ranges, with_names);
            }
        }
    }

    /// Opens the slot packs that bases `entries` (entry coordinates) of mixed samples read, in
    /// bounded batches, and gives by sequence file the stored ranges of their own frames and of
    /// the slots of all of them that the decoded cache lacks, joined across slots.
    fn mixed_hints(
        &self,
        entries: Vec<(u32, Vec<Range<u64>>)>,
        flank: u64,
    ) -> Vec<(usize, Vec<(u64, u64)>)> {
        let Some(packs) = self.packs.as_ref().filter(|_| !entries.is_empty()) else {
            return Vec::new();
        };
        // The tables and maps read here are kept for the search, as `packed` keeps them.
        let view = |(entry, ranges): (u32, Vec<Range<u64>>)| {
            let (_, sequence) = self.stored_record(entry).ok()?;
            let packed = self.mixed_view(entry).ok()??;
            let reads = if flank == 0 {
                packed.mixed_reads(&ranges)?
            } else {
                let mut windows: Vec<Range<u64>> = Vec::new();
                for core in &ranges {
                    let found = packed.contigs_overlapping(core.clone(), |_, bounds| {
                        let start = core.start.saturating_sub(flank).max(bounds.start);
                        let end = core.end.saturating_add(flank).min(bounds.end);
                        if start < end {
                            match windows.last_mut() {
                                Some(last) if start < last.end => last.end = last.end.max(end),
                                _ => windows.push(start..end),
                            }
                        }
                    });
                    found.ok()?;
                }
                packed.mixed_reads(&windows)?
            };
            Some((sequence.file, sequence.offset, reads))
        };
        let views: Vec<_> = match entries.len() {
            1 => entries.into_iter().filter_map(view).collect(),
            _ => entries.into_par_iter().filter_map(view).collect(),
        };
        type SlotHint = Vec<(usize, Range<u64>)>;
        let mut slots = BTreeMap::<u32, SlotHint>::new();
        let mut hints = Vec::new();
        for (file, offset, reads) in views {
            let frames = reads.frames.into_iter();
            hints.push((
                file,
                frames.map(|r| (offset + r.start, offset + r.end)).collect(),
            ));
            for (cluster, requests) in reads.slots {
                slots.entry(cluster).or_default().extend(requests);
            }
        }
        // Open all touched slot pack headers within the pack pool; two-level headers are tiny
        // (~1.2 KiB each), and warming their needed SlotPages enables full data read-ahead.
        let to_open: Vec<u32> = slots
            .keys()
            .copied()
            .filter(|&cluster| packs.open_already(cluster).is_none())
            .collect();
        packs.open_batch(&to_open);
        packs.warm_pages(&slots, true);
        let plan = |(cluster, requests): (u32, SlotHint)| {
            let record = &packs.slot(cluster).ok()?.record;
            let at = record.offset;
            if let Some(pack) = packs.open_already(cluster) {
                let planned = pack.plan_slot_reads(&requests).into_iter();
                Some((
                    record.file,
                    planned.map(|r| (at + r.start, at + r.end)).collect(),
                ))
            } else {
                Some((
                    record.file,
                    vec![(at, at.saturating_add(record.meta_bytes))],
                ))
            }
        };
        let slot_hints: Vec<_> = slots.into_par_iter().filter_map(plan).collect();
        if !self.is_network() && !self.is_remote() {
            let mut local_by_file = BTreeMap::<usize, Vec<(u64, u64)>>::new();
            for (file, ranges) in slot_hints {
                local_by_file.entry(file).or_default().extend(ranges);
            }
            for (index, mut ranges) in local_by_file {
                let Ok(file) = self.files.sequence(index) else {
                    continue;
                };
                if file.read_cost() != ReadCost::Local {
                    hints.push((index, ranges));
                    continue;
                }
                ranges.sort_unstable();
                crate::storage::hint_joined(
                    ranges.into_iter().map(|(s, e)| s..e),
                    ReadCost::Local.join_gap(),
                    ReadCost::Local.join_limit(),
                    |off, len| file.will_need(off, len),
                );
            }
        } else {
            hints.extend(slot_hints);
        }
        hints
    }

    /// The packed sequence of a mixed sample for hints, from its kept or newly read and kept
    /// table and map, without checking its header again; `None` for another entry.
    fn mixed_view(&self, entry: u32) -> Result<Option<PackedSequence>, IndexError> {
        let (record, sequence) = self.stored_record(entry)?;
        let (Some(mixed), Some(tables)) = (record.mixed.as_deref(), self.tables.as_deref()) else {
            return Ok(None);
        };
        let file = self.files.sequence(sequence.file)?;
        let (table, names, super_index) = match tables.get(self.number, entry) {
            Some(kept) => (kept.table, kept.names, kept.super_index),
            None => {
                let (table, names) = checked_table(file.clone(), record, sequence)?;
                let local = !self.is_remote()
                    && file.read_cost_at(sequence.meta_offset, packed::HEADER_BYTES)
                        == ReadCost::Local;
                let header = local
                    .then(|| meta_header(file.as_ref(), sequence.meta_offset))
                    .transpose()?;
                let super_index = super_slot(&names);
                let kept = KeptTable {
                    table: Arc::new(table),
                    names,
                    header,
                    super_index,
                };
                tables.keep(self.number, entry, &kept);
                (kept.table, kept.names, kept.super_index)
            }
        };
        let sample = self.mixed_sample(mixed, names.placement.clone())?;
        let source = SliceSource::new(file, sequence.range())?;
        let mut packed = PackedSequence::open_checked(Arc::new(source), table, names);
        packed.super_index = super_index;
        packed.mixed = Some(Arc::new(sample));
        if !self.is_remote() {
            packed.decoded = Some((self.decoded.clone(), self.uid, entry));
        }
        Ok(Some(packed))
    }

    pub(crate) fn prefetch_network_entries<I: IntoIterator<Item = Range<u64>>>(
        &self,
        entries: impl Iterator<Item = (u32, I)>,
    ) {
        let Some(tables) = self.tables.as_ref() else {
            return;
        };
        let Some(blocks) = tables.blocks().and_then(|b| b.upgrade()) else {
            return;
        };
        let mut left = (tables.bytes() as u64 / 16).min(8 << 20);
        let mut parts = Vec::new();
        for (entry, ranges) in entries {
            let Ok((record, sequence)) = self.packed_record(entry) else {
                continue;
            };
            if sequence.meta_bytes <= left.min(2 << 20) && tables.get(self.number, entry).is_none()
            {
                parts.push((entry, None));
                left -= sequence.meta_bytes;
            }
            for Range { start, end } in packed::base_hints(record.bases, ranges) {
                for at in (start..end).step_by(packed::BLOCK_BYTES as usize) {
                    if left < packed::BLOCK_BYTES || parts.len() >= 2048 {
                        break;
                    }
                    if !blocks.contains((self.number, entry, at)) {
                        parts.push((entry, Some(at..end.min(at + packed::BLOCK_BYTES))));
                        left -= packed::BLOCK_BYTES;
                    }
                }
            }
            if left < packed::BLOCK_BYTES {
                break;
            }
        }
        let cache = Arc::downgrade(&blocks);
        drop(blocks);
        self.read_parts(parts, 2 << 20, |entry, at, data| {
            if let Some(at) = at {
                if let Some(blocks) = cache.upgrade() {
                    blocks.keep((self.number, entry, at), data);
                }
            } else if let Ok((record, sequence)) = self.packed_record(entry)
                && let Ok((table, ends)) =
                    packed::table_from_bytes(data, sequence.bytes, sequence.table_bytes, None)
                && table.contig_count() as u64 == record.contigs
                && table.bases() == record.bases
                && table.encoded_bytes() == sequence.table_bytes
            {
                let super_index = super_slot(&ends);
                tables.keep(
                    self.number,
                    entry,
                    &KeptTable {
                        table: Arc::new(table),
                        names: ends,
                        header: data.get(..META_HEADER).and_then(|b| b.try_into().ok()),
                        super_index,
                    },
                );
            }
        });
    }

    pub(crate) fn read_names_batch<'a>(
        &self,
        entries: impl Iterator<Item = (u32, &'a PackedSequence, &'a [u32])>,
    ) -> BTreeMap<u32, BTreeMap<u64, Vec<u8>>> {
        let mut parts = Vec::new();
        let mut left = 8 << 20;
        for (entry, packed, contigs) in entries {
            let mut hints = packed.name_hints(contigs);
            hints.sort_unstable();
            hints.dedup();
            for (start, end) in hints {
                if end - start <= left && end - start <= 4 << 20 && parts.len() < 4096 {
                    parts.push((entry, Some(start..end)));
                    left -= end - start;
                }
            }
        }
        let mut names = BTreeMap::<u32, BTreeMap<_, _>>::new();
        self.read_parts(parts, 4 << 20, |entry, at, data| {
            if let Some(at) = at {
                names.entry(entry).or_default().insert(at, data.to_vec());
            }
        });
        names
    }

    // Failed speculative reads leave the original, entry-specific error path in charge.
    fn read_parts(
        &self,
        parts: Vec<(u32, Option<Range<u64>>)>,
        limit: u64,
        mut visit: impl FnMut(u32, Option<u64>, &[u8]),
    ) {
        let mut files = BTreeMap::<usize, Vec<_>>::new();
        for (entry, range) in parts {
            let Ok((_, sequence)) = self.stored_record(entry) else {
                continue;
            };
            let (range, at) = match range {
                Some(r) if r.end <= sequence.bytes => (
                    sequence.offset + r.start..sequence.offset + r.end,
                    Some(r.start),
                ),
                Some(_) => continue,
                None => (sequence.meta_range(), None),
            };
            if !range.is_empty() && range.end - range.start <= limit {
                files
                    .entry(sequence.file)
                    .or_default()
                    .push((range.start, range.end, entry, at));
            }
        }
        for (index, mut parts) in files {
            let Ok(file) = self.files.sequence(index) else {
                continue;
            };
            if file.read_cost() != ReadCost::Network {
                continue;
            }
            parts.sort_unstable();
            parts.dedup();
            let mut pending = parts.as_slice();
            while !pending.is_empty() {
                let mut groups: Vec<(Range<u64>, usize)> = Vec::new();
                let mut left = 8 << 20;
                for (i, &(start, end, _, _)) in pending.iter().enumerate() {
                    if let Some((span, count)) = groups.last_mut()
                        && start <= span.end.saturating_add(ReadCost::Network.join_gap())
                        && end - span.start <= limit
                        && end.saturating_sub(span.end) <= left
                    {
                        left -= end.saturating_sub(span.end);
                        span.end = span.end.max(end);
                        *count = i + 1;
                    } else if end - start <= left {
                        left -= end - start;
                        groups.push((start..end, i + 1));
                    } else {
                        break;
                    }
                }
                let mut buffers: Vec<_> = groups
                    .iter()
                    .map(|(r, _)| vec![0; (r.end - r.start) as usize])
                    .collect();
                let mut reads: Vec<_> = groups
                    .iter()
                    .zip(&mut buffers)
                    .map(|((r, _), buf)| (r.start, buf.as_mut_slice()))
                    .collect();
                let ok = file.read_ranges_at(&mut reads).is_ok();
                let mut first = 0;
                for ((span, end), bytes) in groups.into_iter().zip(buffers) {
                    if ok {
                        for &(start, stop, entry, at) in &pending[first..end] {
                            visit(
                                entry,
                                at,
                                &bytes[(start - span.start) as usize..(stop - span.start) as usize],
                            );
                        }
                    }
                    first = end;
                }
                pending = &pending[first..];
            }
        }
    }

    pub(crate) fn hint_names<'a>(
        &self,
        entries: impl Iterator<Item = (u32, &'a PackedSequence, &'a [u32])>,
    ) {
        let mut files = BTreeMap::<usize, Vec<_>>::new();
        for (entry, packed, contigs) in entries {
            let Ok((_, sequence)) = self.stored_record(entry) else {
                continue;
            };
            let offset = sequence.offset;
            files.entry(sequence.file).or_default().extend(
                packed
                    .name_hints(contigs)
                    .into_iter()
                    .map(|(a, b)| (offset + a, offset + b)),
            );
        }
        for (index, ranges) in files {
            if let Ok(file) = self.files.sequence(index) {
                hint_sequences(file.as_ref(), ranges, true);
            }
        }
    }

    /// Sizes and counts of the shard.
    pub fn stats(&self) -> ShardStats {
        let entries = &self.manifest().entries;
        let delta_bytes = self.manifest().clusters.iter().map(|c| c.bytes).sum();
        let mixed: Vec<&MixedRecord> = entries.iter().filter_map(|e| e.mixed.as_deref()).collect();
        let packs = mixed.iter().flat_map(|mixed| &mixed.packs);
        let slot_packs = packs.collect::<std::collections::BTreeSet<_>>().len() as u64;
        ShardStats {
            entries: entries.len() as u64,
            contigs: entries.iter().map(|entry| entry.contigs).sum(),
            bases: entries.iter().map(|entry| entry.bases).sum(),
            seeds: self.manifest().stored_seeds,
            main_seeds: self.seed_file().main_seed_count(),
            overflow_seeds: self.seed_file().overflow_seed_count(),
            color_sets: self.manifest().color_sets,
            seed_locations: self.manifest().seed_locations,
            sketch_bytes: part_bytes(Some(&self.manifest().sketch_part)),
            locator_bytes: part_bytes(self.manifest().locator_part.as_ref()),
            posting_bytes: self.seed_file().posting_section_bytes(),
            packed_bytes: (entries.iter().filter_map(EntryRecord::stored))
                .map(|sequence| sequence.meta_bytes + sequence.bytes)
                .sum::<u64>()
                + delta_bytes,
            clusters: self.manifest().clusters.len() as u64,
            clustered_entries: entries
                .iter()
                .filter(|entry| entry.cluster.is_some())
                .count() as u64,
            slot_packs,
            mixed_entries: mixed.len() as u64,
            delta_bytes,
            table_bytes: self.seed_file().table_bytes(),
            filter_bytes: self.seed_file().filter_bytes(),
        }
    }

    /// The open cluster that stores an entry and the entry there, if a cluster stores it. The
    /// cluster is opened on use and checked against the manifest record of the entry.
    fn cluster_member(
        &self,
        entry: u32,
    ) -> Result<Option<(Arc<ClusterSequence>, usize)>, IndexError> {
        let record =
            (self.manifest().entries.get(entry as usize)).ok_or(IndexError::NoEntry(entry))?;
        let Some(at) = record.cluster else {
            return Ok(None);
        };
        let cluster = self.cluster(at.cluster)?;
        let table = cluster.table(at.local as usize)?;
        if table.contig_count() as u64 != record.contigs || table.bases() != record.bases {
            return Err(IndexError::format(format!(
                "the contig table of {} differs from the manifest",
                record.name
            )));
        }
        Ok(Some((cluster, at.local as usize)))
    }

    /// Cluster `index`, from the pool of the shard or opened by the first thread that asks.
    fn cluster(&self, index: u32) -> Result<Arc<ClusterSequence>, IndexError> {
        let slot = (self.clusters.get(index as usize))
            .ok_or_else(|| IndexError::format("the manifest names no such cluster"))?;
        slot.get_or_open(&self.pool, |record, id| {
            open_slot(
                self.files.sequence(record.file)?,
                record,
                id,
                self.decoded.clone(),
            )
        })
    }

    /// The manifest record of an entry and where its packed sequence lies; an error for a shard
    /// built with the sketch part only.
    fn packed_record(&self, entry: u32) -> Result<(&EntryRecord, &SequenceRecord), IndexError> {
        let record =
            (self.manifest().entries.get(entry as usize)).ok_or(IndexError::NoEntry(entry))?;
        let sequence = record.sequence.as_ref().ok_or(IndexError::SketchOnly)?;
        Ok((record, sequence))
    }

    /// As `packed_record`, also for the own region of a mixed sample.
    fn stored_record(&self, entry: u32) -> Result<(&EntryRecord, &SequenceRecord), IndexError> {
        let record =
            (self.manifest().entries.get(entry as usize)).ok_or(IndexError::NoEntry(entry))?;
        Ok((record, record.stored().ok_or(IndexError::SketchOnly)?))
    }

    /// What a mixed sample reads besides its frames, with the sources of the sequence files
    /// of its packs opened.
    fn mixed_sample(
        &self,
        mixed: &MixedRecord,
        placement: Option<Arc<Placement>>,
    ) -> Result<MixedSample, IndexError> {
        let wrong = || IndexError::format("mixed sample placement");
        let packs = self.packs.as_ref().ok_or_else(wrong)?;
        for &cluster in &mixed.packs {
            let file = packs.slot(cluster).map_err(|_| wrong())?.record.file;
            let slot = packs.sources.get(file).ok_or_else(wrong)?;
            if slot.get().is_none() {
                let _ = slot.set(self.files.sequence(file)?);
            }
        }
        Ok(MixedSample {
            local_bases: mixed.local_bases,
            placement: placement.ok_or_else(wrong)?,
            packs: mixed.packs.clone(),
            opener: packs.clone(),
            held: Default::default(),
        })
    }
}

fn hint_sequences(file: &dyn ReadAt, mut ranges: Vec<(u64, u64)>, with_names: bool) {
    if with_names {
        hint_kept_ranges(file, &mut ranges);
    } else {
        will_need_ranges(file, &mut ranges);
    }
}

/// Reads the fixed packed header so local cache hits verify 72 bytes instead of re-hashing all metadata.
fn meta_header(file: &dyn ReadAt, offset: u64) -> Result<[u8; META_HEADER], IndexError> {
    let mut header = [0u8; META_HEADER];
    let mapped = file.with_mapped(offset, META_HEADER as u64, &mut |bytes| {
        header.copy_from_slice(bytes);
    });
    if !mapped {
        file.read_exact_at(offset, &mut header)?;
    }
    Ok(header)
}

/// Checks a local cached header in 72 bytes and falls back to full CRC verification on mismatch.
fn verify_header(
    file: Arc<dyn ReadAt>,
    sequence: &SequenceRecord,
    expected: Option<&[u8; META_HEADER]>,
) -> Result<(), IndexError> {
    if let Some(expected) = expected {
        let mut same = false;
        let mapped = file.with_mapped(sequence.meta_offset, META_HEADER as u64, &mut |bytes| {
            same = bytes == expected.as_slice();
        });
        if !mapped {
            let mut header = [0u8; META_HEADER];
            file.read_exact_at(sequence.meta_offset, &mut header)?;
            same = &header == expected;
        }
        if same {
            return Ok(());
        }
    }
    let meta = SliceSource::new(file, sequence.meta_range())?;
    packed::verify_meta(&meta)?;
    match expected {
        Some(_) => Err(IndexError::Checksum("packed sequence metadata".into())),
        None => Ok(()),
    }
}

/// The checked contig table and names of an entry, and the checked placement map of a mixed
/// sample, which follows its frames and names.
pub(super) fn checked_table(
    file: Arc<dyn ReadAt>,
    record: &EntryRecord,
    sequence: &SequenceRecord,
) -> Result<packed::TableHeader, IndexError> {
    let source = SliceSource::new(file.clone(), sequence.meta_range())?;
    let table_bytes = sequence.table_bytes;
    let mixed = record.mixed.as_deref();
    let map_bytes = mixed.map_or(0, |mixed| mixed.placement_bytes(record.contigs));
    let size = (sequence.bytes.checked_sub(map_bytes))
        .ok_or_else(|| IndexError::format("mixed sample layout"))?;
    let frames = mixed.map(|mixed| mixed.local_bases);
    let (table, mut names) = packed::read_table_sized(&source, size, table_bytes, frames)?;
    if table.contig_count() as u64 != record.contigs
        || table.bases() != record.bases
        || table.encoded_bytes() != table_bytes
    {
        return Err(IndexError::format(format!(
            "the contig table of {} differs from the manifest",
            record.name
        )));
    }
    if let Some(mixed) = mixed {
        let mut bytes = vec![0; map_bytes as usize];
        file.read_exact_at(sequence.offset + size, &mut bytes)?;
        let placement = Placement::decode(bytes, &table, mixed.local_bases, mixed.packs.len())?;
        if placement.clustered() != mixed.clustered {
            return Err(IndexError::format("mixed sample placement"));
        }
        names.placement = Some(Arc::new(placement));
    }
    Ok((table, names))
}

#[cfg(test)]
impl Shard {
    pub(crate) fn network_seeds(&mut self) {
        struct Network(Arc<dyn ReadAt>);
        impl ReadAt for Network {
            fn read_exact_at(&self, offset: u64, buffer: &mut [u8]) -> std::io::Result<()> {
                self.0.read_exact_at(offset, buffer)
            }
            fn size(&self) -> u64 {
                self.0.size()
            }
            fn read_cost(&self) -> ReadCost {
                ReadCost::Network
            }
        }
        let source = Network(self.files.open_seeds_uncached().unwrap());
        self.seeds = SeedFile::open(Arc::new(source)).unwrap();
        self.seeds.scheme = Some(self.manifest().parameters.scheme);
    }

    /// Opens the local index file at `path`, with its sequence file next to it.
    pub fn open(path: &Path) -> Result<Self, IndexError> {
        let location = Location::File(path.to_path_buf());
        Self::open_with(&location, &ShardOptions::default())
    }

    /// The SHA-256 digest of the manifest, which names this version of the shard.
    pub fn digest(&self) -> &str {
        &self.head.digest
    }

    /// The head of the seeds file: manifest, digest, size and name.
    pub fn head(&self) -> &IndexHead {
        &self.head
    }

    /// The local path of the sequence file of an entry; an error when it lies on S3.
    pub fn sequence_path(&self, entry: u32) -> Result<PathBuf, IndexError> {
        let manifest = self.manifest();
        let record = (manifest.entries.get(entry as usize)).ok_or(IndexError::NoEntry(entry))?;
        let file = match record.cluster {
            Some(at) => manifest.clusters[at.cluster as usize].file,
            None => self.stored_record(entry)?.1.file,
        };
        self.files.sequence_path(file).ok_or_else(|| {
            IndexError::Input(format!("the packed sequence of {} is on S3", record.name))
        })
    }

    /// Checks the SHA-256 digest of the seeds and of every sequence file, and the checksums of
    /// every section and of the manifest.
    pub fn verify(&self) -> Result<(), IndexError> {
        let file = self.files.open_seeds_uncached()?;
        let seeds = HEADER_BYTES..self.seeds.manifest_range().start;
        if sha256_range(file.as_ref(), seeds)? != self.manifest().seeds_sha256 {
            return Err(IndexError::Checksum(
                "the seeds differ from the manifest".into(),
            ));
        }
        self.seeds.verify_checksums()?;
        for file in 0..self.manifest().sequence_files.len() {
            let (source, record) = self.files.open_uncached(file)?;
            verify_source(source.as_ref(), record)?;
        }
        Ok(())
    }
}

/// Bytes of a part of the seeds file, 0 without it.
fn part_bytes(part: Option<&std::ops::Range<u64>>) -> u64 {
    part.map_or(0, |part| part.end - part.start)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_support::{random_bases, rng, test_shard};

    /// A slot pack file of three variants of 3,000 bases, its record, and its slot bases.
    fn slot_file() -> (Arc<dyn ReadAt>, ClusterRecord, Vec<Vec<u8>>) {
        use crate::index::delta::{DeltaOptions, encode_slots};
        let mut random = rng(0x9a11);
        let rep = random_bases(&mut random, 3_000);
        let slots: Vec<Vec<u8>> = (0..3)
            .map(|_| crate::test_support::with_substitutions(&mut random, &rep, 0.99))
            .collect();
        let seeder = crate::seeds::Seeder::new(crate::seeds::SeedScheme::default()).unwrap();
        let others: Vec<&[u8]> = slots[1..].iter().map(Vec::as_slice).collect();
        let options = DeltaOptions::default();
        let encoded = encode_slots(&slots[0], &others[..], &seeder, &options).unwrap();
        let record = ClusterRecord {
            file: 0,
            offset: 0,
            bytes: encoded.bytes.len() as u64,
            meta_bytes: encoded.stats.directory_bytes,
            entries: 3,
            sha256: String::new(),
        };
        (Arc::new(encoded.bytes), record, slots)
    }

    /// A source whose reads fail while `failing` is set.
    struct Flaky(Arc<dyn ReadAt>, AtomicBool);

    impl ReadAt for Flaky {
        fn read_exact_at(&self, offset: u64, buffer: &mut [u8]) -> std::io::Result<()> {
            match self.1.load(Ordering::SeqCst) {
                true => Err(std::io::Error::other("transient")),
                false => self.0.read_exact_at(offset, buffer),
            }
        }

        fn size(&self) -> u64 {
            self.0.size()
        }
    }

    /// Threads that ask for a pack at once open it once and share it; an open that failed
    /// keeps nothing, and the next ask opens it. The opener waits until all threads asked.
    #[test]
    fn pack_opens_once() {
        const THREADS: usize = 8;
        let (file, record, slots) = slot_file();
        let flaky = Arc::new(Flaky(file, AtomicBool::new(true)));
        let (pool, slot) = (PackPool::new(PACK_BYTES), PackSlot::new(&record));
        let (asked, opened) = (AtomicUsize::new(0), AtomicUsize::new(0));
        let open = |record: &ClusterRecord, id| {
            opened.fetch_add(1, Ordering::SeqCst);
            while asked.load(Ordering::SeqCst) < THREADS {
                std::thread::yield_now();
            }
            open_slot(flaky.clone(), record, id, DecodedCache::shared())
        };
        asked.store(THREADS, Ordering::SeqCst);
        assert!(slot.get_or_open(&pool, open).is_err());
        assert!(slot.id.get().is_none() && pool.usage() == 0);
        asked.store(0, Ordering::SeqCst);
        flaky.1.store(false, Ordering::SeqCst);
        let packs: Vec<Arc<ClusterSequence>> = std::thread::scope(|scope| {
            let threads: Vec<_> = (0..THREADS)
                .map(|_| {
                    scope.spawn(|| {
                        asked.fetch_add(1, Ordering::SeqCst);
                        slot.get_or_open(&pool, open)
                    })
                })
                .collect();
            (threads.into_iter())
                .map(|thread| thread.join().unwrap().unwrap())
                .collect()
        });
        assert_eq!(opened.load(Ordering::SeqCst), 2);
        assert!(packs.iter().all(|pack| Arc::ptr_eq(pack, &packs[0])));
        assert_eq!(slot.id.get(), Some(&packs[0].id()));
        assert!(pool.usage() > 0);
        let mut out = Vec::new();
        packs[0].read_slot(2, 0..3_000, &mut out).unwrap();
        assert!(out == slots[2]);
    }

    /// A pack that its pool cannot keep stays shared while a reader holds it, and once none
    /// does it opens again under the id of its first open, which a pool with room then keeps.
    #[test]
    fn evicted_pack_reopens() {
        let (file, record, slots) = slot_file();
        let (none, slot) = (PackPool::new(1), PackSlot::new(&record));
        let opened = AtomicUsize::new(0);
        let open = |record: &ClusterRecord, id| {
            opened.fetch_add(1, Ordering::SeqCst);
            open_slot(file.clone(), record, id, DecodedCache::shared())
        };
        let held = slot.get_or_open(&none, open).unwrap();
        assert_eq!(none.usage(), 0);
        let again = slot.get_or_open(&none, open).unwrap();
        assert!(Arc::ptr_eq(&held, &again));
        assert_eq!(opened.load(Ordering::SeqCst), 1);
        let id = held.id();
        drop((held, again));
        let reopened = slot.get_or_open(&none, open).unwrap();
        assert_eq!((opened.load(Ordering::SeqCst), reopened.id()), (2, id));
        let mut out = Vec::new();
        reopened.read_slot(1, 0..3_000, &mut out).unwrap();
        assert!(out == slots[1]);
        drop(reopened);
        let roomy = PackPool::new(PACK_BYTES);
        drop(slot.get_or_open(&roomy, open).unwrap());
        assert!(slot.kept(&roomy).is_some_and(|pack| pack.id() == id));
        assert!(slot.kept(&none).is_none());
        assert_eq!(opened.load(Ordering::SeqCst), 3);
    }

    /// A pool keeps a pack that weighs more than a quarter of its budget, up to all of it, so
    /// a large cluster is not opened again for every entry.
    #[test]
    fn pool_keeps_large() {
        let (file, record, _) = slot_file();
        let pack = Arc::new(open_slot(file, &record, None, DecodedCache::shared()).unwrap());
        let pool = PackPool::new(8 << 20);
        pool.keep(1, &pack, 6 << 20);
        assert!(pool.get(1).is_some_and(|kept| Arc::ptr_eq(&kept, &pack)));
        pool.keep(2, &pack, (8 << 20) + 1);
        assert!(pool.get(2).is_none() && pool.get(1).is_some());
    }

    #[test]
    fn sparse_sequence_hints() {
        let file = crate::storage::Hinted(Default::default(), ReadCost::Request);
        let gap = 128 << 10;
        let end = 1 << 20;
        let last = end + gap + 2;
        let ranges = vec![(2 * gap, end), (0, gap), (end, end + 1), (last, last + 8)];
        hint_sequences(&file, ranges.clone(), true);
        assert_eq!(*file.0.lock().unwrap(), [(0, end), (end, 1), (last, 8)]);
        file.0.lock().unwrap().clear();
        hint_sequences(&file, ranges, false);
        assert_eq!(*file.0.lock().unwrap(), [(0, last + 8)]);
    }

    /// A local pin of the head of an S3 file makes its whole-file cost local, yet its remote
    /// ranges keep the kept-only policy: 4 KiB ranges 96 KiB apart join and keep only their
    /// 8 KiB, 192 KiB apart they split, and no hint joins local and remote ranges.
    #[test]
    fn pinned_hints_kept() {
        use crate::storage::{Hinted, PinnedSource, S3Config, S3Limits};
        use std::sync::Mutex;
        /// Each hinted span and the ranges to keep of it.
        type Spans = Vec<(Range<u64>, Vec<Range<u64>>)>;
        #[derive(Default)]
        struct Remote(Mutex<Spans>);
        impl ReadAt for Remote {
            fn read_exact_at(&self, _: u64, _: &mut [u8]) -> std::io::Result<()> {
                panic!("unexpected read")
            }
            fn size(&self) -> u64 {
                4 << 20
            }
            fn will_need(&self, offset: u64, length: u64) {
                let span = offset..offset + length;
                self.0.lock().unwrap().push((span.clone(), vec![span]));
            }
            fn will_need_kept(&self, offset: u64, length: u64, keep: &[Range<u64>]) {
                let span = offset..offset + length;
                self.0.lock().unwrap().push((span, keep.to_vec()));
            }
            fn read_cost(&self) -> ReadCost {
                ReadCost::Request
            }
        }
        let config = S3Config::new(
            "test",
            None,
            true,
            S3Limits::default(),
            crate::test_support::runtime(),
        )
        .unwrap()
        .unsigned();
        let object = Arc::new(S3Object::open(&config, "s3://bucket/key", 4 << 20).unwrap());
        let (head, remote) = (Arc::new(Hinted::default()), Arc::new(Remote::default()));
        let kib = 1 << 10;
        let pinned = PinnedSource::new(head.clone(), 0..64 * kib, remote.clone());
        let file = Checked::new(Arc::new(pinned), object);
        assert_eq!(file.read_cost(), ReadCost::Local);
        let at = 1 << 20;
        let ranges = vec![
            (0, 4 * kib),
            (at + 296 * kib, at + 300 * kib),
            (at + 100 * kib, at + 104 * kib),
            (8 * kib, 12 * kib),
            (at, at + 4 * kib),
        ];
        hint_sequences(&file, ranges.clone(), true);
        let joined = (
            at..at + 104 * kib,
            vec![at..at + 4 * kib, at + 100 * kib..at + 104 * kib],
        );
        let single = at + 296 * kib..at + 300 * kib;
        assert_eq!(
            *remote.0.lock().unwrap(),
            [joined, (single.clone(), vec![single])]
        );
        let kept = |hints: &Spans| -> u64 {
            (hints.iter().flat_map(|(_, keep)| keep))
                .map(|range| range.end - range.start)
                .sum()
        };
        assert_eq!(kept(&remote.0.lock().unwrap()), 12 * kib);
        assert_eq!(*head.0.lock().unwrap(), [(0, 12 * kib)]);
        // Plain hints still split local from remote ranges.
        remote.0.lock().unwrap().clear();
        head.0.lock().unwrap().clear();
        hint_sequences(&file, ranges, false);
        assert_eq!(*head.0.lock().unwrap(), [(0, 12 * kib)]);
        let span = at..at + 300 * kib;
        assert_eq!(*remote.0.lock().unwrap(), [(span.clone(), vec![span])]);
    }

    /// Shards opened with one set of tables find their own table of an entry again, never the
    /// table of the same entry in another shard, and keep none while paused.
    #[test]
    fn tables_by_shard() {
        let tables = Arc::new(ContigTables::new(64 << 20));
        let options = ShardOptions {
            tables: Some(Arc::clone(&tables)),
            ..ShardOptions::default()
        };
        let directories = [tempfile::tempdir().unwrap(), tempfile::tempdir().unwrap()];
        let mut random = rng(0x7ab1);
        let shards: Vec<Shard> = (directories.iter().enumerate())
            .map(|(at, directory)| {
                // Entry 0 has one contig in the first shard and two in the second.
                let contigs = (0..=at).map(|_| random_bases(&mut random, 3_000)).collect();
                test_shard(directory.path(), &[contigs]);
                let path = directory.path().join("shard.jam");
                Shard::open_with(&Location::File(path), &options).unwrap()
            })
            .collect();
        for shard in &shards {
            shard.packed(0).unwrap();
            let kept = tables.get(shard.number, 0).unwrap();
            assert_eq!(kept.table.starts(), shard.contig_table(0).unwrap().starts());
            // A second open takes the kept table itself.
            let again = shard.packed(0).unwrap();
            assert!(Arc::ptr_eq(again.table_arc(), &kept.table));
            assert_eq!(kept.names.ends.len(), 1);
            assert!(again.names_prefetched());
        }
        let [one, two] =
            [&shards[0], &shards[1]].map(|shard| tables.get(shard.number, 0).unwrap().table);
        assert_eq!((one.contig_count(), two.contig_count()), (1, 2));
        let blocks = tables.blocks().unwrap();
        shards[0].pause_tables();
        assert!(blocks.upgrade().is_none());
        assert!(tables.blocks().is_none());
        assert_eq!(tables.usage(), 0);
        shards[1].packed(0).unwrap();
        assert_eq!(tables.usage(), 0);
        shards[0].resume_tables();
        shards[1].packed(0).unwrap();
        assert!(tables.usage() > 0);
        // A new budget empties the tables; one of no bytes keeps none.
        tables.resize(0);
        shards[1].packed(0).unwrap();
        assert_eq!((tables.usage(), tables.bytes()), (0, 0));
    }

    /// A pause that a panic unwinds through still ends, so tables are kept again afterwards.
    #[test]
    fn pause_ends_unwinding() {
        let tables = Arc::new(ContigTables::new(64 << 20));
        let options = ShardOptions {
            tables: Some(Arc::clone(&tables)),
            ..ShardOptions::default()
        };
        let directory = tempfile::tempdir().unwrap();
        test_shard(
            directory.path(),
            &[vec![random_bases(&mut rng(0x51d), 3_000)]],
        );
        let path = directory.path().join("shard.jam");
        let shard = Shard::open_with(&Location::File(path), &options).unwrap();
        {
            let _paused = shard.paused_tables();
            shard.packed(0).unwrap();
            assert_eq!(tables.usage(), 0);
        }
        shard.packed(0).unwrap();
        assert!(tables.usage() > 0);
        shard.pause_tables();
        shard.resume_tables();
        let caught = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            let _paused = shard.paused_tables();
            // Unwinds without calling the panic hook.
            std::panic::resume_unwind(Box::new(()));
        }));
        assert!(caught.is_err());
        // One pause was left on if the guard did not end its own: nothing would be kept.
        shard.packed(0).unwrap();
        assert!(tables.usage() > 0);
    }

    #[test]
    fn packed_reuses_headers() {
        struct Source(Vec<u8>, ReadCost);

        impl ReadAt for Source {
            fn read_exact_at(&self, offset: u64, buffer: &mut [u8]) -> std::io::Result<()> {
                self.0.read_exact_at(offset, buffer)
            }

            fn size(&self) -> u64 {
                self.0.size()
            }

            fn read_cost(&self) -> ReadCost {
                self.1
            }
        }

        let directory = tempfile::tempdir().unwrap();
        let built = test_shard(directory.path(), &[vec![random_bases(&mut rng(151), 3000)]]);
        let bytes = std::fs::read(built.sequence_path(0).unwrap()).unwrap();
        for cost in [ReadCost::Network, ReadCost::Local] {
            let tables = Arc::new(ContigTables::new(64 << 20));
            let options = ShardOptions {
                tables: Some(tables.clone()),
                ..Default::default()
            };
            let location = Location::File(directory.path().join("shard.jam"));
            let mut shard = Shard::open_with(&location, &options).unwrap();
            shard
                .files
                .set_sequence(0, Arc::new(Source(bytes.clone(), cost)));
            if cost == ReadCost::Local {
                let count = bytes.len().div_ceil(packed::BLOCK_BYTES as usize);
                shard.verified[0] = Some((0..count).map(|_| AtomicU16::new(0)).collect());
            }
            let first = shard.packed(0).unwrap();
            assert_eq!(first.cache.is_some(), cost == ReadCost::Network);
            assert_eq!(first.network.is_some(), cost == ReadCost::Network);
            assert_eq!(
                read(&tables.tables).blocks.is_some(),
                cost == ReadCost::Network
            );
            let next = shard.packed(0).unwrap();
            assert_eq!(next.cache.is_some(), cost == ReadCost::Network);
            assert_eq!(next.verified.is_some(), cost == ReadCost::Local);
            assert!(Arc::ptr_eq(
                &first.names.get().unwrap().ends,
                &next.names.get().unwrap().ends
            ));
        }
    }

    #[test]
    fn network_batches_match() {
        use crate::search::{EntryEvent, Searcher};
        use crate::storage::LocalFile;
        use crate::test_support::{no_stop, search_config};

        struct Source(LocalFile, AtomicUsize, AtomicUsize);
        impl ReadAt for Source {
            fn read_cost(&self) -> ReadCost {
                self.0.read_cost()
            }
            fn size(&self) -> u64 {
                self.0.size()
            }
            fn read_exact_at(&self, at: u64, buf: &mut [u8]) -> std::io::Result<()> {
                self.1.fetch_add(1, Ordering::Relaxed);
                self.0.read_exact_at(at, buf)
            }
            fn read_ranges_at(&self, ranges: &mut [(u64, &mut [u8])]) -> std::io::Result<()> {
                self.2.fetch_add(1, Ordering::Relaxed);
                self.0.read_ranges_at(ranges)
            }
        }

        let directory = tempfile::tempdir().unwrap();
        let query = random_bases(&mut rng(532), 3000);
        let local = test_shard(directory.path(), &vec![vec![query.clone()]; 4]);
        let tables = Arc::new(ContigTables::new(16 << 20));
        let mut shard = Shard::open_with(
            &Location::File(directory.path().join("shard.jam")),
            &ShardOptions {
                tables: Some(tables.clone()),
                ..Default::default()
            },
        )
        .unwrap();
        let mut file = LocalFile::open(local.sequence_path(0).unwrap()).unwrap();
        file.simulate_ceph();
        let source = Arc::new(Source(file, AtomicUsize::new(0), AtomicUsize::new(0)));
        assert_eq!(shard.reserve_pages(4 << 20), 0);
        shard.files.on_ceph = true;
        shard.network_seeds();
        assert_eq!(shard.reserve_pages(4 << 20), 4 << 20);
        shard.files.set_sequence(0, source.clone());
        shard.prefetch_network_entries((0..4).map(|id| (id, std::iter::once(0..3000))));
        let entries: Vec<_> = (0..4).map(|id| shard.packed(id).unwrap()).collect();
        let names = shard.read_names_batch(
            (0..4)
                .rev()
                .map(|id| (id, &entries[id as usize], [0, 0].as_slice())),
        );
        assert!(names.is_empty());
        let mut out = Vec::new();
        for (index, packed) in entries.iter().enumerate() {
            let id = index as u32;
            packed.read_bases(0..3000, &mut out).unwrap();
            assert!(out == query);
            let actual = packed.load_contigs(vec![0], false, names.get(&id)).unwrap();
            assert_eq!(actual, local.packed(id).unwrap().contigs([0]).unwrap());
        }
        assert_eq!(source.1.load(Ordering::Relaxed), 0);
        assert_eq!(source.2.load(Ordering::Relaxed), 1);
        tables.resize(0);
        entries[0].read_bases(0..3000, &mut out).unwrap();
        assert!(out == query);
        assert_eq!(source.2.load(Ordering::Relaxed), 2);
        tables.resize(16 << 20);
        let events = |shard| {
            let (sender, receiver) = std::sync::mpsc::sync_channel(64);
            Searcher::new(shard)
                .unwrap()
                .search(&query, false, &search_config(1), no_stop(), &sender)
                .unwrap();
            receiver.try_iter().collect::<Vec<_>>()
        };
        let expected = events(&local);
        assert!(
            expected
                .iter()
                .any(|e| matches!(e, EntryEvent::Confirmed { .. }))
        );
        assert!(events(&shard) == expected);
        assert_eq!(source.1.load(Ordering::Relaxed), 0);
        assert_eq!(source.2.load(Ordering::Relaxed), 3);
        let pages = shard.seeds.pages.as_ref().unwrap();
        assert!(crate::storage::lock(pages).usage() > 0);
        let _pause = shard.paused_tables();
        assert_eq!(crate::storage::lock(pages).usage(), 0);
    }

    /// Builds `directory/shard.jam` of three samples that share 30 contigs of 2,000 bases, which
    /// slot packs store, beside a long contig of their own, and gives the samples.
    fn mixed_shard(directory: &Path) -> (PathBuf, Vec<Vec<Vec<u8>>>) {
        let mut random = rng(0x5107);
        let shared: Vec<Vec<u8>> = (0..30).map(|_| random_bases(&mut random, 2_000)).collect();
        let entries: Vec<Vec<Vec<u8>>> = (0..3)
            .map(|_| {
                let mut contigs: Vec<Vec<u8>> = (shared.iter())
                    .map(|contig| {
                        crate::test_support::with_substitutions(&mut random, contig, 0.995)
                    })
                    .collect();
                contigs.push(random_bases(&mut random, 270_000));
                contigs
            })
            .collect();
        let inputs = crate::test_support::write_entries(directory, &entries);
        let mut options = crate::test_support::build_options(directory, 2);
        options.parameters.order = super::super::order::EntryOrder::Similarity;
        let path = directory.join("shard.jam");
        super::super::build_shard(&inputs, &path, &options).unwrap();
        (path, entries)
    }

    /// Slot packs past the budget close and open again on use, while every read stays exact;
    /// within the budget a read leaves its pack open.
    #[test]
    fn slot_packs_bounded() {
        let directory = tempfile::tempdir().unwrap();
        let (path, entries) = mixed_shard(directory.path());
        let mut shard = Shard::open(&path).unwrap();
        let mixed = shard
            .manifest()
            .entries
            .iter()
            .find_map(|e| e.mixed.clone());
        let cluster = mixed.expect("a mixed sample").packs[0];
        let mut out = Vec::new();
        for budget in [1, PACK_BYTES] {
            shard.pool = Arc::new(PackPool::new(budget));
            let packs = SlotPacks::new(
                shard.manifest(),
                &shard.clusters,
                &shard.pool,
                &shard.decoded,
            );
            shard.packs = packs.map(Arc::new);
            for (id, record) in shard.manifest().entries.iter().enumerate() {
                let input: usize = record.name.strip_prefix("entry").unwrap().parse().unwrap();
                let packed = shard.packed(id as u32).unwrap();
                packed.read_bases(0..record.bases, &mut out).unwrap();
                assert!(out == entries[input].concat());
            }
            let open = shard.packs.as_ref().unwrap().open_already(cluster);
            assert_eq!(open.is_some(), budget == PACK_BYTES);
        }
    }

    /// The stats of a metagenome shard count its mixed samples and the slot packs they name
    /// among the clusters, apart from the entries that whole clusters store.
    #[test]
    fn stats_count_mixed() {
        let directory = tempfile::tempdir().unwrap();
        let (path, _) = mixed_shard(directory.path());
        let stats = Shard::open(&path).unwrap().stats();
        assert_eq!((stats.entries, stats.mixed_entries), (3, 3));
        assert!(
            stats.slot_packs > 0 && stats.slot_packs <= stats.clusters,
            "{stats:?}"
        );
        assert_eq!(stats.clustered_entries, 0);
        let other = tempfile::tempdir().unwrap();
        clustered_shard(other.path(), 0x5a4);
        let whole = Shard::open(&other.path().join("shard.jam"))
            .unwrap()
            .stats();
        assert_eq!((whole.slot_packs, whole.mixed_entries), (0, 0));
        assert_eq!((whole.clusters, whole.clustered_entries), (1, 3));
    }

    /// A hint of the windows of mixed samples on CephFS opens the slot packs they read in
    /// batches, and copy keys then come without opening anything; every read stays exact.
    /// Without kept tables a hint opens no pack, as before.
    #[test]
    fn hints_open_packs() {
        let directory = tempfile::tempdir().unwrap();
        let (path, entries) = mixed_shard(directory.path());
        let location = Location::File(path.clone());
        let options = ShardOptions {
            tables: Some(Arc::new(ContigTables::new(64 << 20))),
            ..ShardOptions::default()
        };
        let plain = Shard::open(&path).unwrap();
        let shard = Shard::open_with(&location, &options).unwrap();
        // The sequence file as CephFS, which counts the batches that read pack directories.
        struct Batches(crate::storage::LocalFile, Vec<u64>, AtomicUsize);
        impl ReadAt for Batches {
            fn read_cost(&self) -> ReadCost {
                self.0.read_cost()
            }
            fn size(&self) -> u64 {
                self.0.size()
            }
            fn read_exact_at(&self, at: u64, buffer: &mut [u8]) -> std::io::Result<()> {
                self.0.read_exact_at(at, buffer)
            }
            fn read_ranges_at(&self, ranges: &mut [(u64, &mut [u8])]) -> std::io::Result<()> {
                let opens = ranges.first().is_some_and(|(at, _)| self.1.contains(at));
                self.2.fetch_add(usize::from(opens), Ordering::Relaxed);
                self.0.read_ranges_at(ranges)
            }
        }
        let mut file = crate::storage::LocalFile::open(shard.sequence_path(0).unwrap()).unwrap();
        file.simulate_ceph();
        let offsets = shard.manifest().clusters.iter().map(|c| c.offset).collect();
        let batches = Arc::new(Batches(file, offsets, AtomicUsize::new(0)));
        shard.files.set_sequence(0, batches.clone());
        let mixed: Vec<(u32, u64)> = (shard.manifest().entries.iter().enumerate())
            .filter(|(_, record)| record.mixed.is_some())
            .map(|(entry, record)| (entry as u32, record.bases))
            .collect();
        assert!(!mixed.is_empty());
        let clusters: BTreeMap<u32, ()> = (mixed.iter())
            .flat_map(|&(entry, _)| shard.manifest().entries[entry as usize].mixed.clone())
            .flat_map(|record| record.packs)
            .map(|cluster| (cluster, ()))
            .collect();
        let open = |shard: &Shard| {
            let packs = shard.packs.as_ref().unwrap();
            (clusters.keys())
                .filter(|&&c| packs.open_already(c).is_some())
                .count()
        };
        let whole = || (mixed.iter()).map(|&(entry, bases)| (entry, std::iter::once(0..bases)));
        // Each slot contig of each sample; copy keys of their windows open no pack.
        let mut slotted: Vec<(PackedSequence, usize)> = Vec::new();
        for &(entry, _) in &mixed {
            let packed = shard.packed(entry).unwrap();
            let sample = packed.mixed.clone().unwrap();
            for contig in 0..packed.contig_count() {
                if sample.placement.slot(contig).is_some() {
                    slotted.push((shard.packed(entry).unwrap(), contig));
                }
            }
        }
        assert!(!slotted.is_empty());
        let span = 0..1_000;
        let window = std::slice::from_ref(&span);
        assert!(
            slotted
                .iter()
                .all(|(p, c)| p.resident_key(*c, window).is_none())
        );
        assert_eq!(open(&shard), 0);
        plain.hint_entries(whole(), false);
        assert_eq!(open(&plain), 0, "a hint without tables opens nothing");
        shard.hint_entries(whole(), false);
        assert_eq!(open(&shard), clusters.len());
        let rounds = batches.2.load(Ordering::Relaxed);
        assert_eq!(rounds, clusters.len().div_ceil(OPEN_BATCH));
        let mut out = Vec::new();
        for (id, record) in shard.manifest().entries.iter().enumerate() {
            let input: usize = record.name.strip_prefix("entry").unwrap().parse().unwrap();
            shard
                .packed(id as u32)
                .unwrap()
                .read_bases(0..record.bases, &mut out)
                .unwrap();
            assert!(out == entries[input].concat());
        }
        let keys =
            (slotted.iter()).map(|(p, c)| (p.resident_key(*c, window), p.exact_key(*c, window)));
        let keys: Vec<_> = keys.collect();
        assert!(keys.iter().all(|(resident, exact)| resident == exact));
        assert!(keys.iter().any(|(resident, _)| resident.is_some()));
    }

    /// On CLI CephFS (`kernel_advice`), hinting mixed samples advises tables and pack headers
    /// before reading them directly across threads instead of calling serial `read_ranges_at`.
    #[test]
    fn hints_advise_packs() {
        let directory = tempfile::tempdir().unwrap();
        let (path, entries) = mixed_shard(directory.path());
        let location = Location::File(path);
        let options = ShardOptions {
            tables: Some(Arc::new(ContigTables::new(64 << 20))),
            ..ShardOptions::default()
        };
        let shard = Shard::open_with(&location, &options).unwrap();
        struct Advised(crate::storage::LocalFile, AtomicUsize, AtomicUsize);
        impl ReadAt for Advised {
            fn read_cost(&self) -> ReadCost {
                self.0.read_cost()
            }
            fn kernel_advice(&self) -> bool {
                self.0.kernel_advice()
            }
            fn size(&self) -> u64 {
                self.0.size()
            }
            fn will_need(&self, offset: u64, length: u64) {
                self.1.fetch_add(1, Ordering::Relaxed);
                self.0.will_need(offset, length);
            }
            fn read_exact_at(&self, at: u64, buffer: &mut [u8]) -> std::io::Result<()> {
                self.0.read_exact_at(at, buffer)
            }
            fn read_ranges_at(&self, ranges: &mut [(u64, &mut [u8])]) -> std::io::Result<()> {
                self.2.fetch_add(1, Ordering::Relaxed);
                self.0.read_ranges_at(ranges)
            }
        }
        let mut file = crate::storage::LocalFile::open(shard.sequence_path(0).unwrap()).unwrap();
        file.simulate_ceph();
        let file = file.for_search();
        assert!(file.kernel_advice());
        let advised = Arc::new(Advised(file, AtomicUsize::new(0), AtomicUsize::new(0)));
        shard.files.set_sequence(0, advised.clone());
        let mixed: Vec<(u32, u64)> = (shard.manifest().entries.iter().enumerate())
            .filter(|(_, record)| record.mixed.is_some())
            .map(|(entry, record)| (entry as u32, record.bases))
            .collect();
        let clusters: BTreeMap<u32, ()> = (mixed.iter())
            .flat_map(|&(entry, _)| shard.manifest().entries[entry as usize].mixed.clone())
            .flat_map(|record| record.packs)
            .map(|cluster| (cluster, ()))
            .collect();
        shard.hint_entries(
            mixed
                .iter()
                .map(|&(entry, bases)| (entry, std::iter::once(0..bases))),
            false,
        );
        let packs = shard.packs.as_ref().unwrap();
        let open = (clusters.keys())
            .filter(|&&c| packs.open_already(c).is_some())
            .count();
        assert_eq!(open, clusters.len());
        assert!(advised.1.load(Ordering::Relaxed) >= 2);
        assert_eq!(advised.2.load(Ordering::Relaxed), 0);
        let mut out = Vec::new();
        for (id, record) in shard.manifest().entries.iter().enumerate() {
            let input: usize = record.name.strip_prefix("entry").unwrap().parse().unwrap();
            shard
                .packed(id as u32)
                .unwrap()
                .read_bases(0..record.bases, &mut out)
                .unwrap();
            assert!(out == entries[input].concat());
        }
    }

    /// Advised batch opens and demand opens of one slot pack at once read its header once: each
    /// read happens within the open of its slot, for which the others wait.
    #[test]
    fn advised_opens_coalesce() {
        const THREADS: usize = 8;
        // The sequence file as advised CephFS, whose header reads wait until all threads asked.
        struct Advised {
            file: Arc<dyn ReadAt>,
            header: u64,
            asked: AtomicUsize,
            reads: AtomicUsize,
        }
        impl ReadAt for Advised {
            fn read_exact_at(&self, at: u64, buffer: &mut [u8]) -> std::io::Result<()> {
                if at == self.header {
                    self.reads.fetch_add(1, Ordering::SeqCst);
                    while self.asked.load(Ordering::SeqCst) < THREADS {
                        std::thread::yield_now();
                    }
                }
                self.file.read_exact_at(at, buffer)
            }
            fn size(&self) -> u64 {
                self.file.size()
            }
            fn kernel_advice(&self) -> bool {
                true
            }
        }
        let directory = tempfile::tempdir().unwrap();
        let (path, _) = mixed_shard(directory.path());
        let shard = Shard::open(&path).unwrap();
        let mixed = (shard.manifest().entries.iter()).find_map(|e| e.mixed.clone());
        let cluster = mixed.expect("a mixed sample").packs[0];
        let record = shard.manifest().clusters[cluster as usize].clone();
        let advised = Arc::new(Advised {
            file: shard.files.sequence(record.file).unwrap(),
            header: record.offset,
            asked: AtomicUsize::new(0),
            reads: AtomicUsize::new(0),
        });
        let pool = Arc::new(PackPool::new(PACK_BYTES));
        let packs =
            SlotPacks::new(shard.manifest(), &shard.clusters, &pool, &shard.decoded).unwrap();
        let source: Arc<dyn ReadAt> = advised.clone();
        assert!(packs.sources[record.file].set(source).is_ok());
        std::thread::scope(|scope| {
            for at in 0..THREADS {
                let (packs, advised) = (&packs, &advised);
                scope.spawn(move || {
                    advised.asked.fetch_add(1, Ordering::SeqCst);
                    match at % 2 {
                        0 => packs.open_batch(&[cluster]),
                        _ => drop(packs.open_pack(cluster).unwrap()),
                    }
                });
            }
        });
        assert_eq!(advised.reads.load(Ordering::SeqCst), 1);
        assert!(packs.open_already(cluster).is_some());
    }

    /// A batch opens the packs that the room left in its pool holds, even past half of the pool,
    /// and none that the room cannot hold.
    #[test]
    fn batch_fills_room() {
        let directory = tempfile::tempdir().unwrap();
        let (path, _) = mixed_shard(directory.path());
        let shard = Shard::open(&path).unwrap();
        let named = (shard.manifest().entries.iter()).filter_map(|e| e.mixed.as_deref());
        let mut clusters: Vec<u32> = named.flat_map(|mixed| mixed.packs.clone()).collect();
        clusters.sort_unstable();
        clusters.dedup();
        let weights: Vec<u64> = (clusters.iter())
            .map(|&c| shard.manifest().clusters[c as usize].meta_bytes * OPEN_WEIGHT + OPEN_FIXED)
            .collect();
        let total = weights.iter().sum::<u64>() as usize;
        let least = *weights.iter().min().unwrap() as usize;
        for (bytes, opened) in [(total + total / 4, clusters.len()), (least - 1, 0)] {
            let pool = Arc::new(PackPool::new(bytes));
            let packs = SlotPacks::new(shard.manifest(), &shard.clusters, &pool, &shard.decoded);
            let packs = packs.unwrap();
            for (file, source) in packs.sources.iter().enumerate() {
                assert!(source.set(shard.files.sequence(file).unwrap()).is_ok());
            }
            packs.open_batch(&clusters);
            let open = (clusters.iter()).filter(|&&c| packs.open_already(c).is_some());
            assert_eq!(open.count(), opened, "{bytes} of {total}");
            let resident = (clusters.iter()).filter_map(|&c| packs.open_already(c));
            assert!(resident.map(|pack| pack_weight(&pack)).sum::<usize>() <= bytes);
        }
    }

    /// Hinting a mixed sample with a flank opens only packs whose contigs touch the core range,
    /// not neighboring contigs that lie only inside the flank.
    #[test]
    fn hints_clip_flank() {
        let directory = tempfile::tempdir().unwrap();
        let (path, _) = mixed_shard(directory.path());
        let location = Location::File(path);
        let options = ShardOptions {
            tables: Some(Arc::new(ContigTables::new(64 << 20))),
            ..ShardOptions::default()
        };
        let shard = Shard::open_with(&location, &options).unwrap();
        let mut file = crate::storage::LocalFile::open(shard.sequence_path(0).unwrap()).unwrap();
        file.simulate_ceph();
        shard.files.set_sequence(0, Arc::new(file.for_search()));
        let entry = shard
            .manifest()
            .entries
            .iter()
            .position(|record| record.mixed.is_some())
            .expect("a mixed sample") as u32;
        assert!(shard.is_mixed(entry));
        let packed = shard.packed(entry).unwrap();
        // The last contig is the unclustered 270 kb own contig; a core inside it must open no pack
        // even when `flank` reaches back into the preceding clustered contigs.
        let last = packed.contig_count() - 1;
        let bounds = packed.contig_range(last).unwrap();
        assert!(
            packed
                .mixed
                .as_ref()
                .unwrap()
                .placement
                .slot(last)
                .is_none()
        );
        let core = (bounds.start + 1_000)..(bounds.start + 2_000);
        shard.hint_windows(
            std::iter::once((entry, std::iter::once(core))),
            16_384,
            false,
        );
        let packs = shard.packs.as_ref().unwrap();
        let open = (shard.manifest().entries[entry as usize]
            .mixed
            .as_ref()
            .unwrap()
            .packs
            .iter())
        .filter(|&&c| packs.open_already(c).is_some())
        .count();
        assert_eq!(open, 0);
    }

    /// Builds `directory/shard.jam` of three variants of a genome of 20,000 bases, which one
    /// cluster stores in similarity order, and gives the entries.
    fn clustered_shard(directory: &Path, seed: u64) -> Vec<Vec<Vec<u8>>> {
        let mut random = rng(seed);
        let genome = random_bases(&mut random, 20_000);
        let entries: Vec<Vec<Vec<u8>>> = (0..3)
            .map(|_| {
                let variant = crate::test_support::with_substitutions(&mut random, &genome, 0.995);
                vec![variant]
            })
            .collect();
        let inputs = crate::test_support::write_entries(directory, &entries);
        let mut options = crate::test_support::build_options(directory, 2);
        options.parameters.order = super::super::order::EntryOrder::Similarity;
        super::super::build_shard(&inputs, &directory.join("shard.jam"), &options).unwrap();
        entries
    }

    /// Shards opened with one set of tables keep their open clusters in one pool within one
    /// budget, as do shards opened without; every read stays exact when a cluster closes.
    #[test]
    fn shards_share_packs() {
        let directories = [tempfile::tempdir().unwrap(), tempfile::tempdir().unwrap()];
        let entries: Vec<_> = (directories.iter().zip([0x5a1, 0x5a2]))
            .map(|(directory, seed)| clustered_shard(directory.path(), seed))
            .collect();
        let path = |at: usize| Location::File(directories[at].path().join("shard.jam"));
        let mut out = Vec::new();
        let read_all = |shard: &Shard, at: usize, out: &mut Vec<u8>| {
            assert_eq!(shard.manifest().clusters.len(), 1);
            for (id, record) in shard.manifest().entries.iter().enumerate() {
                let input: usize = record.name.strip_prefix("entry").unwrap().parse().unwrap();
                let packed = shard.packed(id as u32).unwrap();
                packed.read_bases(0..record.bases, out).unwrap();
                assert!(*out == entries[at][input][0]);
            }
        };
        let plain: Vec<Shard> = (0..2)
            .map(|at| Shard::open_with(&path(at), &ShardOptions::default()).unwrap())
            .collect();
        assert!(Arc::ptr_eq(&plain[0].pool, &plain[1].pool));
        let mut weights = Vec::new();
        for (at, shard) in plain.iter().enumerate() {
            let pool = PackPool::new(PACK_BYTES);
            let cluster = shard.clusters[0].get_or_open(&pool, |record, id| {
                open_slot(
                    shard.files.sequence(record.file)?,
                    record,
                    id,
                    shard.decoded.clone(),
                )
            });
            read_all(shard, at, &mut out);
            weights.push(pool.usage());
            drop(cluster);
        }
        // Room for the larger cluster, not for both.
        let budget = weights[0].max(weights[1]) + weights[0].min(weights[1]) / 2;
        let mut tables = ContigTables::new(64 << 20);
        tables.packs = Arc::new(PackPool::new(budget));
        let options = ShardOptions {
            tables: Some(Arc::new(tables)),
            ..ShardOptions::default()
        };
        let shards: Vec<Shard> = (0..2)
            .map(|at| Shard::open_with(&path(at), &options).unwrap())
            .collect();
        assert!(Arc::ptr_eq(&shards[0].pool, &shards[1].pool));
        for round in 0..2 {
            for (at, shard) in shards.iter().enumerate() {
                read_all(shard, at, &mut out);
                assert!(shard.pool.usage() <= budget, "round {round}");
            }
        }
        let kept = (shards.iter()).filter(|shard| shard.clusters[0].kept(&shard.pool).is_some());
        assert_eq!(kept.count(), 1);
    }

    /// While the tables are paused the pool admits no pack: a reader still gets it and shares
    /// it while held, and once the pause ends the pool keeps packs again.
    #[test]
    fn pause_admits_none() {
        let directory = tempfile::tempdir().unwrap();
        let entries = clustered_shard(directory.path(), 0x5a3);
        let options = ShardOptions {
            tables: Some(Arc::new(ContigTables::new(64 << 20))),
            ..ShardOptions::default()
        };
        let location = Location::File(directory.path().join("shard.jam"));
        let shard = Shard::open_with(&location, &options).unwrap();
        let entry = (shard.manifest().entries.iter())
            .position(|record| record.cluster.is_some())
            .expect("a clustered entry") as u32;
        let record = &shard.manifest().entries[entry as usize];
        let input: usize = record.name.strip_prefix("entry").unwrap().parse().unwrap();
        let cluster = record.cluster.unwrap().cluster as usize;
        let mut out = Vec::new();
        shard.packed(entry).unwrap();
        assert!(shard.clusters[cluster].kept(&shard.pool).is_some());
        {
            let _paused = shard.paused_tables();
            assert_eq!(shard.pool.usage(), 0);
            let packed = shard.packed(entry).unwrap();
            packed.read_bases(0..record.bases, &mut out).unwrap();
            assert!(out == entries[input][0]);
            assert!(shard.clusters[cluster].kept(&shard.pool).is_none());
            assert_eq!(shard.pool.usage(), 0);
            let (held, again) = (shard.cluster(cluster as u32), shard.cluster(cluster as u32));
            assert!(Arc::ptr_eq(&held.unwrap(), &again.unwrap()));
            assert_eq!(shard.pool.usage(), 0);
        }
        shard.packed(entry).unwrap();
        assert!(shard.clusters[cluster].kept(&shard.pool).is_some());
        assert!(shard.pool.usage() > 0);
    }

    #[test]
    fn blocks_share_budget() {
        let tables = ContigTables::new(256 << 20);
        let table = Arc::new(ContigTable::new([1_000u64], Vec::new()));
        let blocks = tables.blocks().unwrap();
        let entry = KeptTable {
            table,
            names: packed::NameBlocks::default(),
            header: None,
            super_index: None,
        };
        tables.keep(0, 0, &entry);
        assert!(blocks.ptr_eq(&tables.blocks().unwrap()));
        assert!(tables.get(0, 0).is_some());
        assert_eq!(tables.bytes() - read(&tables.tables).budget, 64 << 20);
    }

    /// The pool never shrinks below what it held before it followed the tables, and with the
    /// tables of a 16 GiB machine it holds two metagenome shards of 1,200 packs.
    #[test]
    fn pool_follows_tables() {
        assert_eq!(
            [0, 64 << 20, 500 << 20].map(pool_bytes),
            [0, 64 << 20, PACK_BYTES]
        );
        assert!(pool_bytes(1_500 << 20) >= 2 * 1_200 * (200 << 10));
        let tables = ContigTables::new(1_500 << 20);
        assert_eq!(tables.packs.bytes(), 500 << 20);
    }

    /// One joint budget holds the tables, open directories, decoded blocks and postings together,
    /// each reader at least its floor, capped tightly for decoded/packs/postings while keeping
    /// the 512 MiB lazy table cap.
    #[test]
    fn joint_budget_holds() {
        let (mib, gib) = (1usize << 20, 1usize << 30);
        for total in [64 * mib, 100 * mib, 256 * mib, gib, 1_600 * mib, 16 * gib] {
            let shares = Shares::of(total);
            assert!(
                shares.tables + shares.packs + shares.decoded + shares.postings <= total,
                "{total}"
            );
            assert!(shares.packs >= READER_FLOOR && shares.decoded >= READER_FLOOR);
        }
        let sixteen = Shares::of(1_600 * mib);
        assert_eq!(sixteen.packs, 192 * mib);
        assert_eq!(sixteen.decoded, 192 * mib);
        assert_eq!(sixteen.tables, 512 * mib);
        assert_eq!(sixteen.postings, 192 * mib);
        let capped = Shares::of(16 * gib);
        assert_eq!(
            (capped.decoded, capped.packs, capped.tables, capped.postings),
            (192 * mib, 192 * mib, 512 * mib, POSTING_LIMIT as usize)
        );
        let held = ContigTables::held_share(1_600 * mib);
        assert_eq!(held, sixteen.decoded + sixteen.packs);
        let tables = ContigTables::joint(16 * gib);
        let large = (
            tables.bytes(),
            tables.packs.bytes(),
            tables.postings_room.limit(),
        );
        tables.share(256 * mib);
        let small = Shares::of(256 * mib);
        assert_eq!(
            (
                tables.bytes(),
                tables.packs.bytes(),
                tables.postings_room.limit()
            ),
            (small.tables, small.packs, small.postings as u64)
        );
        assert!(
            small.tables < large.0 && small.packs < large.1 && (small.postings as u64) < large.2
        );
        assert_eq!(read(&tables.tables).budget, small.tables);
    }

    /// Two independent joint readers keep their own decoded and posting budgets: resizing one
    /// never overrides the other.
    #[test]
    fn independent_readers_isolate() {
        let (mib, gib) = (1usize << 20, 1usize << 30);
        let first = ContigTables::joint(4 * gib);
        let second = ContigTables::joint(128 * mib);
        assert_eq!(first.decoded.bytes(), Shares::of(4 * gib).decoded);
        assert_eq!(second.decoded.bytes(), Shares::of(128 * mib).decoded);
        assert_eq!(
            first.postings_room.limit(),
            Shares::of(4 * gib).postings as u64
        );
        assert_eq!(
            second.postings_room.limit(),
            Shares::of(128 * mib).postings as u64
        );
        second.share(32 * mib);
        assert_eq!(first.decoded.bytes(), Shares::of(4 * gib).decoded);
        assert_eq!(second.decoded.bytes(), Shares::of(32 * mib).decoded);
        assert_eq!(
            first.postings_room.limit(),
            Shares::of(4 * gib).postings as u64
        );
        assert_eq!(second.postings_room.limit(), 0);
    }

    /// Pausing tables drops cached posting blocks immediately, refuses new admissions during
    /// the pause, and resumes caching once the guard drops.
    #[test]
    fn pause_clears_postings() {
        let dir = tempfile::tempdir().unwrap();
        let mut draws = crate::test_support::rng(0x9057_0016);
        let base = crate::test_support::random_bases(&mut draws, 12_000);
        let entries: Vec<Vec<Vec<u8>>> = (0..12)
            .map(|i| {
                let mut seq = base.clone();
                seq[i * 100] = match seq[i * 100] {
                    b'A' => b'C',
                    _ => b'A',
                };
                vec![seq]
            })
            .collect();
        let inputs = crate::test_support::write_entries(dir.path(), &entries);
        let path = dir.path().join("shard.jam");
        let options = crate::test_support::build_options(dir.path(), 2);
        super::super::build_shard(&inputs, &path, &options).unwrap();
        let tables = Arc::new(ContigTables::joint(1 << 30));
        let shard = Shard::open_with(
            &Location::File(path),
            &ShardOptions {
                tables: Some(tables),
                ..ShardOptions::default()
            },
        )
        .unwrap();
        assert!(shard.stats().posting_bytes > 0);
        let cfg = crate::search::SearchConfig::default();
        let searcher = crate::search::Searcher::new(&shard).unwrap();
        let run = || {
            let stop = AtomicBool::new(false);
            let control = crate::search::SearchControl {
                deadline: None,
                stop: &stop,
            };
            let (tx, rx) = std::sync::mpsc::sync_channel(1024);
            let done = std::thread::scope(|scope| {
                scope.spawn(move || while rx.recv().is_ok() {});
                let res = searcher.search(&base, false, &cfg, control, &tx);
                drop(tx);
                res
            });
            done.unwrap();
        };
        run();
        assert!(shard.seed_file().posting_bytes() > 0);
        {
            let _pause = shard.paused_tables();
            assert_eq!(shard.seed_file().posting_bytes(), 0);
            run();
            assert_eq!(shard.seed_file().posting_bytes(), 0);
        }
        run();
        assert!(shard.seed_file().posting_bytes() > 0);
    }

    /// A budget below both floors grants no floor beyond itself: none at zero, and below
    /// 64 MiB the two readers halve it and the tables and postings get nothing.
    #[test]
    fn small_budget_fits() {
        let zero = Shares {
            tables: 0,
            packs: 0,
            decoded: 0,
            postings: 0,
        };
        assert_eq!(Shares::of(0), zero);
        for total in [1, 2, 3, 4_097, 1 << 20, 40 << 20, 2 * READER_FLOOR - 1] {
            let shares = Shares::of(total);
            let sum = shares.tables + shares.packs + shares.decoded + shares.postings;
            assert!(sum <= total, "{total} {shares:?}");
            assert_eq!((shares.packs, shares.decoded), (total / 2, total / 2));
            assert_eq!((shares.tables, shares.postings), (total % 2, 0));
        }
        let even = Shares::of(2 * READER_FLOOR);
        assert_eq!((even.packs, even.decoded), (READER_FLOOR, READER_FLOOR));
    }

    #[test]
    fn sharded_budget_holds() {
        let budget = 64 << 20;
        assert_eq!(table_shards(budget), 16);
        let shard_cap = budget / 16;
        let tables = ContigTables::new(budget);
        // Table larger than one shard (4 MiB) but smaller than 64 MiB must be rejected.
        let huge = Arc::new(ContigTable::new(
            std::iter::repeat_n(1_000u64, 2_200_000),
            Vec::new(),
        ));
        assert!(huge.memory_bytes() > shard_cap && huge.memory_bytes() < budget);
        let huge = KeptTable {
            table: huge,
            names: packed::NameBlocks::default(),
            header: None,
            super_index: None,
        };
        tables.keep(1, 0, &huge);
        tables.keep(2, 0, &huge);
        assert_eq!(tables.usage(), 0);

        let small = Arc::new(ContigTable::new([1_000u64; 16], Vec::new()));
        assert!(small.memory_bytes() <= shard_cap);
        let small = KeptTable {
            table: small,
            names: packed::NameBlocks::default(),
            header: None,
            super_index: None,
        };
        tables.keep(1, 1, &small);
        assert!(tables.usage() > 0 && tables.usage() <= budget);
    }

    /// Local mixed entries issue `will_need` hints for both their own frames and targeted slot
    /// pack tiles, while clipping flanks so unrelated packs are not opened.
    #[test]
    fn local_mixed_hints() {
        let directory = tempfile::tempdir().unwrap();
        let (path, entries) = mixed_shard(directory.path());
        let location = Location::File(path);
        let options = ShardOptions {
            tables: Some(Arc::new(ContigTables::new(64 << 20))),
            ..ShardOptions::default()
        };
        let shard = Shard::open_with(&location, &options).unwrap();
        struct LocalSpy {
            file: crate::storage::LocalFile,
            hints: Mutex<Vec<(u64, u64)>>,
        }
        impl ReadAt for LocalSpy {
            fn read_cost(&self) -> ReadCost {
                ReadCost::Local
            }
            fn size(&self) -> u64 {
                self.file.size()
            }
            fn will_need(&self, offset: u64, length: u64) {
                self.hints.lock().unwrap().push((offset, length));
                self.file.will_need(offset, length);
            }
            fn read_exact_at(&self, at: u64, buffer: &mut [u8]) -> std::io::Result<()> {
                self.file.read_exact_at(at, buffer)
            }
            fn with_mapped(&self, offset: u64, length: u64, visit: &mut dyn FnMut(&[u8])) -> bool {
                self.file.with_mapped(offset, length, visit)
            }
        }
        let file = crate::storage::LocalFile::open(shard.sequence_path(0).unwrap()).unwrap();
        let spy = Arc::new(LocalSpy {
            file,
            hints: Mutex::default(),
        });
        shard.files.set_sequence(0, spy.clone());
        let entry = shard
            .manifest()
            .entries
            .iter()
            .position(|record| record.mixed.is_some())
            .expect("a mixed sample") as u32;
        let record = &shard.manifest().entries[entry as usize];
        let sequence = record.stored().unwrap();
        let packed = shard.packed(entry).unwrap();
        let last = packed.contig_count() - 1;
        let own_bounds = packed.contig_range(last).unwrap();
        let own_core = (own_bounds.start + 1_000)..(own_bounds.start + 2_000);
        shard.hint_windows(
            std::iter::once((entry, std::iter::once(own_core))),
            16_384,
            false,
        );
        let packs = shard.packs.as_ref().unwrap();
        let open_count = || {
            record
                .mixed
                .as_ref()
                .unwrap()
                .packs
                .iter()
                .filter(|&&c| packs.open_already(c).is_some())
                .count()
        };
        assert_eq!(open_count(), 0, "clipped flank must not open slot packs");
        let own_hints = std::mem::take(&mut *spy.hints.lock().unwrap());
        let own_end = sequence.offset + sequence.bytes;
        assert!(
            own_hints
                .iter()
                .any(|&(at, len)| at >= sequence.offset && at + len <= own_end && len > 0),
            "expected local own-frame hints, got {own_hints:?}"
        );
        let slot_contig = (0..packed.contig_count())
            .find(|&c| packed.mixed.as_ref().unwrap().placement.slot(c).is_some())
            .expect("slotted contig");
        let slot_bounds = packed.contig_range(slot_contig).unwrap();
        let slot_core = slot_bounds.start..(slot_bounds.start + 500).min(slot_bounds.end);
        shard.hint_windows(
            std::iter::once((entry, std::iter::once(slot_core))),
            0,
            false,
        );
        assert!(open_count() >= 1, "targeted local slot pack should open");
        let slot_hints = std::mem::take(&mut *spy.hints.lock().unwrap());
        assert!(
            !slot_hints.is_empty(),
            "expected local slot-pack tile hints"
        );
        let mut out = Vec::new();
        let input: usize = record.name.strip_prefix("entry").unwrap().parse().unwrap();
        packed.read_bases(0..record.bases, &mut out).unwrap();
        assert!(out == entries[input].concat());
    }

    /// A local `ContigTables` cache hit checks only the 72-byte header instead of re-reading
    /// and re-CRCing the full metadata block, while still rejecting corrupted headers.
    #[test]
    fn hit_avoids_rehash() {
        let directory = tempfile::tempdir().unwrap();
        let mut random = rng(0x7c11);
        let contigs: Vec<Vec<u8>> = (0..4_000).map(|_| random_bases(&mut random, 100)).collect();
        let built = test_shard(directory.path(), &[contigs]);
        let seq_path = built.sequence_path(0).unwrap();
        let bytes = std::fs::read(&seq_path).unwrap();
        struct Counted {
            bytes: Mutex<Vec<u8>>,
            read_bytes: AtomicUsize,
        }
        impl ReadAt for Counted {
            fn read_cost(&self) -> ReadCost {
                ReadCost::Local
            }
            fn size(&self) -> u64 {
                self.bytes.lock().unwrap().len() as u64
            }
            fn read_exact_at(&self, at: u64, buffer: &mut [u8]) -> std::io::Result<()> {
                self.read_bytes.fetch_add(buffer.len(), Ordering::Relaxed);
                self.bytes.lock().unwrap().read_exact_at(at, buffer)
            }
        }
        let spy = Arc::new(Counted {
            bytes: Mutex::new(bytes),
            read_bytes: AtomicUsize::new(0),
        });
        let tables = Arc::new(ContigTables::new(64 << 20));
        let options = ShardOptions {
            tables: Some(tables),
            ..ShardOptions::default()
        };
        let location = Location::File(directory.path().join("shard.jam"));
        let shard = Shard::open_with(&location, &options).unwrap();
        let meta_bytes = shard.stored_record(0).unwrap().1.meta_bytes as usize;
        assert!(
            meta_bytes > 4_096,
            "need multi-block metadata: {meta_bytes}"
        );
        shard.files.set_sequence(0, spy.clone());
        shard.packed(0).unwrap();
        spy.read_bytes.store(0, Ordering::Relaxed);
        shard.packed(0).unwrap();
        assert_eq!(spy.read_bytes.load(Ordering::Relaxed), META_HEADER);
        spy.bytes.lock().unwrap()[24] ^= 0xff;
        let err = shard.packed(0).err().expect("checksum error");
        assert!(matches!(err, IndexError::Checksum(_)), "got {err:?}");
    }

    /// `SlotPacks::open_batch` skips an oversized pack estimate instead of breaking early so
    /// smaller eligible packs later in the batch still open within remaining room.
    #[test]
    fn batch_skips_oversize() {
        let directory = tempfile::tempdir().unwrap();
        let (path, _) = mixed_shard(directory.path());
        let shard = Shard::open(&path).unwrap();
        let named = (shard.manifest().entries.iter()).filter_map(|e| e.mixed.as_deref());
        let mut clusters: Vec<u32> = named.flat_map(|mixed| mixed.packs.clone()).collect();
        clusters.sort_unstable();
        clusters.dedup();
        let small = clusters[0];
        let small_record = shard.manifest().clusters[small as usize].clone();
        let small_weight = (small_record.meta_bytes * OPEN_WEIGHT + OPEN_FIXED) as usize;
        let mut big_record = small_record.clone();
        big_record.meta_bytes = small_record.meta_bytes + 4_096;
        let custom: Arc<[PackSlot]> =
            vec![PackSlot::new(&big_record), PackSlot::new(&small_record)].into();
        let pool = Arc::new(PackPool::new(small_weight));
        let packs = SlotPacks {
            clusters: custom,
            sources: (0..shard.manifest().sequence_files.len())
                .map(|_| OnceLock::new())
                .collect(),
            pool,
            decoded: shard.decoded.clone(),
        };
        for (file, source) in packs.sources.iter().enumerate() {
            assert!(source.set(shard.files.sequence(file).unwrap()).is_ok());
        }
        packs.open_batch(&[0, 1]);
        assert!(packs.open_already(0).is_none());
        assert!(packs.open_already(1).is_some());
    }

    /// Local compressed `PackedSequence` entries cache `SuperIndex` in `KeptTable` across queries
    /// and decode+cache+lend superblocks directly through `visit_clean_packed`.
    #[test]
    fn local_compressed_superblocks() {
        let directory = tempfile::tempdir().unwrap();
        let seq = b"AAAATTTT".repeat(8_000);
        let built = test_shard(directory.path(), &[vec![seq.clone()]]);
        let seq_path = built.sequence_path(0).unwrap();
        let bytes = std::fs::read(&seq_path).unwrap();
        struct Counted {
            bytes: Vec<u8>,
            reads: AtomicUsize,
        }
        impl ReadAt for Counted {
            fn read_cost(&self) -> ReadCost {
                ReadCost::Local
            }
            fn size(&self) -> u64 {
                self.bytes.len() as u64
            }
            fn read_exact_at(&self, at: u64, buffer: &mut [u8]) -> std::io::Result<()> {
                self.reads.fetch_add(1, Ordering::Relaxed);
                self.bytes.read_exact_at(at, buffer)
            }
        }
        let spy = Arc::new(Counted {
            bytes,
            reads: AtomicUsize::new(0),
        });
        let tables = Arc::new(ContigTables::joint(128 << 20));
        let options = ShardOptions {
            tables: Some(tables),
            ..ShardOptions::default()
        };
        let shard = Shard::open_with(
            &Location::File(directory.path().join("shard.jam")),
            &options,
        )
        .unwrap();
        shard.files.set_sequence(0, spy.clone());
        let first = shard.packed(0).unwrap();
        assert!(first.is_compressed());
        let unpack = |view: packed::CleanPackedView<'_>| {
            let mut out = Vec::with_capacity(view.len);
            let mut left = view.len;
            let mut off = view.first_base_offset;
            for &chunk in view.chunks {
                let take = left.min((chunk.len() * 4).saturating_sub(off));
                for pos in off..off + take {
                    out.push(b"ACGT"[usize::from((chunk[pos / 4] >> (2 * (pos % 4))) & 3)]);
                }
                left -= take;
                off = 0;
            }
            out
        };
        let got = first
            .visit_clean_packed(0, 1_000..3_000, unpack)
            .unwrap()
            .expect("local compressed superblock lends directly");
        assert_eq!(got, &seq[1_000..3_000]);
        assert!(shard.decoded.usage() > 0);
        // Second query reuses both the cached SuperIndex and the decoded superblock with no reads.
        let second = shard.packed(0).unwrap();
        assert!(Arc::ptr_eq(
            first.super_index.as_ref().unwrap(),
            second.super_index.as_ref().unwrap(),
        ));
        spy.reads.store(0, Ordering::Relaxed);
        let again = second
            .visit_clean_packed(0, 2_000..4_000, unpack)
            .unwrap()
            .expect("cached superblock lends with zero reads");
        assert_eq!(again, &seq[2_000..4_000]);
        assert_eq!(spy.reads.load(Ordering::Relaxed), 0);
    }
}
