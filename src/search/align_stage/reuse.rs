//! Exact-input reuse of stage 3 across the entries of one search: contigs whose complete window
//! input is equal byte for byte are aligned once, and the others take that result.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::{AlignStageConfig, AlignWork, PreparedQuery};
use crate::align::{Interval, TileAnchors};
use crate::decide::Fragment;
use crate::index::{ExactKey, TileBytes};
use hashbrown::HashTable;
use std::hash::{BuildHasher, Hash, Hasher};
use std::ops::Range;
use std::sync::atomic::{AtomicBool, AtomicU8, AtomicU64, AtomicUsize, Ordering};
use std::sync::{Arc, OnceLock, PoisonError, RwLock, RwLockReadGuard, RwLockWriteGuard, Weak};

/// Shard count for `ExactReuse` tables: enough for 8+ cores without per-query bloat.
const SHARDS: usize = 16;

/// Maps a 64-bit hash to a shard using upper bits disjoint from hashbrown bucket and H2 bits.
fn shard_of(hash: u64) -> usize {
    ((hash >> 48) as usize) & (SHARDS - 1)
}

fn read_lock<T>(lock: &RwLock<T>) -> RwLockReadGuard<'_, T> {
    lock.read().unwrap_or_else(PoisonError::into_inner)
}

fn write_lock<T>(lock: &RwLock<T>) -> RwLockWriteGuard<'_, T> {
    lock.write().unwrap_or_else(PoisonError::into_inner)
}

/// One exact copy of a cluster or pack reference span, identifying identical bases across members.
#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub(super) struct CopySpan {
    pub cluster: u64,
    pub reverse: bool,
    pub start: u64,
    pub end: u64,
}

impl CopySpan {
    /// Extracts the `at`-th copied window span from `key`.
    pub fn from_key(key: &ExactKey, at: usize) -> Option<Self> {
        let span = key.copies.get(at)?;
        Some(Self {
            cluster: key.cluster,
            reverse: span.reverse,
            start: span.start,
            end: span.end,
        })
    }
}

/// The complete input that aligning one contig depends on within a search: merged window spans
/// shifted to start at zero, whether the first starts at zero, whether each ends at the contig
/// end, and the bases as read; a keyed input holds no bases but the reference copies instead.
#[derive(Debug, Eq, Hash, PartialEq)]
pub(super) struct ContigInput {
    pub at_start: bool,
    pub spans: Vec<Range<u64>>,
    pub at_end: Vec<bool>,
    pub copied: Option<ExactKey>,
    /// Window indices proven empty with their anchor counts; their `bases` slots stay empty.
    pub proven: Vec<(u32, usize)>,
    pub bases: Vec<Vec<u8>>,
}

impl ContigInput {
    /// The input that a copy key fixes, without its bases: it equals only inputs of equal keys.
    pub fn keyed(copy: CopyInput) -> Self {
        Self {
            at_start: copy.at_start,
            spans: copy.spans,
            at_end: copy.at_end,
            copied: Some(copy.key),
            proven: Vec::new(),
            bases: Vec::new(),
        }
    }

    /// The bases read for `span` (contig coordinates) when shifted by `base` it matches a kept
    /// window and its bases are held. `spans` is strictly sorted, so lookup is O(log w).
    pub fn bases_of(&self, span: &Range<u64>, base: u64) -> Option<&[u8]> {
        let rel = span.start.checked_sub(base)?..span.end.checked_sub(base)?;
        let at = self
            .spans
            .binary_search_by_key(&(rel.start, rel.end), |known| (known.start, known.end))
            .ok()?;
        self.bases
            .get(at)
            .filter(|bases| !bases.is_empty())
            .map(Vec::as_slice)
    }

    /// Bytes charged for keeping the input: the capacity of its vectors, of the bases of each
    /// window and of its copy key.
    fn bytes(&self) -> usize {
        let copied = (self.copied.as_ref()).map_or(0, |key| capacity_bytes(&key.copies));
        let proven = capacity_bytes(&self.proven);
        let bases = self.bases.iter().map(Vec::capacity).sum::<usize>();
        let vectors = capacity_bytes(&self.spans) + capacity_bytes(&self.at_end);
        vectors + capacity_bytes(&self.bases) + bases + copied + proven
    }
}

/// Borrowed view of `CopyInput` / keyed `ContigInput` matching their exact hashes without allocs.
struct CopyView<'a> {
    at_start: bool,
    spans: &'a [Range<u64>],
    at_end: &'a [bool],
    key: &'a ExactKey,
}

impl CopyView<'_> {
    fn hash_copy(&self) -> u64 {
        let mut h = foldhash::fast::FixedState::default().build_hasher();
        self.at_start.hash(&mut h);
        self.spans.hash(&mut h);
        self.at_end.hash(&mut h);
        self.key.hash(&mut h);
        h.finish()
    }

    fn hash_keyed(&self) -> u64 {
        let mut h = foldhash::fast::FixedState::default().build_hasher();
        self.at_start.hash(&mut h);
        self.spans.hash(&mut h);
        self.at_end.hash(&mut h);
        Some(self.key).hash(&mut h);
        (&[][..] as &[(u32, usize)]).hash(&mut h);
        (&[][..] as &[Vec<u8>]).hash(&mut h);
        h.finish()
    }

    fn matches_copy(&self, copy: &CopyInput) -> bool {
        copy.at_start == self.at_start
            && copy.spans.as_slice() == self.spans
            && copy.at_end.as_slice() == self.at_end
            && copy.key == *self.key
    }

    fn matches_keyed(&self, input: &ContigInput) -> bool {
        input.at_start == self.at_start
            && input.spans.as_slice() == self.spans
            && input.at_end.as_slice() == self.at_end
            && input.copied.as_ref() == Some(self.key)
            && input.proven.is_empty()
            && input.bases.is_empty()
    }
}

/// Bytes charged for a class besides its input bytes: the shared allocation of the input, its
/// place in a list of classes, which holds four at first, and five slots of the class map.
const CLASS_BYTES: usize = ARC_BYTES
    + size_of::<ContigInput>()
    + 4 * size_of::<Class>()
    + 5 * (size_of::<(u64, Vec<Class>)>() + 1);

/// Bytes of the counts beside the value of an `Arc`.
const ARC_BYTES: usize = 2 * size_of::<usize>();

/// Bytes charged for a class of `input`.
fn class_bytes(input: &ContigInput) -> usize {
    CLASS_BYTES + input.bytes()
}

/// What fixes the input of a contig without its bases: its merged window spans shifted to start
/// at zero, whether the first starts at zero, whether each ends at the contig end, and the
/// cluster reference bases each window copies.
#[derive(Debug, Eq, Hash, PartialEq)]
pub(super) struct CopyInput {
    pub at_start: bool,
    pub spans: Vec<Range<u64>>,
    pub at_end: Vec<bool>,
    pub key: ExactKey,
}

impl CopyInput {
    /// Bytes charged for keeping the key: its vectors, its hash in its class, and five table
    /// slots with their control bytes, as a hash table keeps at most four buckets per item and a
    /// group of control bytes more. Lists of hashes keep at most four slots per hash.
    fn bytes(&self) -> usize {
        let vectors = capacity_bytes(&self.spans)
            + capacity_bytes(&self.at_end)
            + capacity_bytes(&self.key.copies);
        vectors + 4 * size_of::<u64>() + 5 * (size_of::<Learned>() + 1)
    }
}

/// What aligning one contig gave, with everything the entry takes from it: the work and reach
/// of its preparation, its fragments (on the contig of the one that aligned it), the work of
/// aligning and the bytes its fragments needed.
#[derive(Debug)]
pub(super) struct Reused {
    pub base: u64,
    pub prepare_work: AlignWork,
    pub reach: Option<Vec<Interval>>,
    pub prepared_bytes: usize,
    pub fragments: Vec<Fragment>,
    /// Original `fragment_bytes` of each fragment before cloning shrank its vectors.
    pub charges: Vec<usize>,
    pub finish_work: AlignWork,
    pub needed: usize,
}

impl Reused {
    /// Bytes charged for keeping the result: its shared allocation, the capacity of its reach,
    /// charges and fragment list, and what each fragment holds.
    fn bytes(&self) -> usize {
        let reach = self.reach.as_ref().map_or(0, capacity_bytes);
        let charges = capacity_bytes(&self.charges);
        let fragments: usize = (self.fragments.iter())
            .map(super::place::fragment_bytes)
            .sum();
        let spare = self.fragments.capacity() - self.fragments.len();
        ARC_BYTES + size_of::<Self>() + reach + charges + fragments + spare * size_of::<Fragment>()
    }

    /// The fragments on contig `contig` shifted from the leader's window start to `base`.
    pub fn fragments_on(&self, contig: u32, base: u64) -> Vec<Fragment> {
        let mut fragments = self.fragments.clone();
        for fragment in &mut fragments {
            fragment.contig_index = contig;
            if base != self.base {
                let interval = fragment.alignment.contig_interval;
                let start = interval.start - self.base + base;
                let end = interval.end - self.base + base;
                fragment.alignment.contig_interval = Interval { start, end };
            }
        }
        fragments
    }
}

/// One shard of the reuse class table, keyed by the 64-bit hash of `ContigInput`.
type ClassMap = crate::FastMap<u64, Vec<Class>>;
/// One shard of the lifted reference-region table.
type RegionMap = crate::FastMap<RegionKey, Vec<Arc<RegionEntry>>>;

/// Key of a bounded per-cluster reference-region bucket for shifted exact-copy fragment lifting.
#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
struct RegionKey {
    cluster: u64,
    tile: usize,
    reverse: bool,
    phase: u8,
}

/// Leader chain diagonal interval in window coordinates, shifted per follower to rebuild `reach`.
#[derive(Clone, Copy, Debug)]
pub(super) struct ChainBand {
    pub(super) low: i64,
    pub(super) high: i64,
    pub(super) reverse: bool,
}

/// Reference-coordinate geometry captured from a closed single-window exact-copy leader.
#[derive(Clone, Debug)]
pub(super) struct LiftMeta {
    pub(super) copy: CopySpan,
    pub(super) tile_width: u64,
    /// Reference interval that must lie strictly inside a follower's copy for bit-exact DP.
    pub(super) need: Range<u64>,
    /// Reference interval covering all chains and fragments (for cut-edge widening checks).
    pub(super) occ: Range<u64>,
    /// Per-chain diagonal bands to reconstruct exact `ContigJob::reach` on followers.
    pub(super) bands: Vec<ChainBand>,
    /// Whether `need` was unclipped in the leader window (always false if a chain hit a margin).
    pub(super) unclipped: bool,
    /// Whether the window held one single-diagonal chain (eligible for `M = 0` exact lifting).
    pub(super) single_diag: bool,
}

/// Stored leader alignment in reference coordinates for lifting shifted exact-copy followers.
struct RegionEntry {
    meta: LiftMeta,
    leader_len: u64,
    fragments: Vec<Fragment>,
    charges: Vec<usize>,
    prepare_work: AlignWork,
    finish_work: AlignWork,
    prepared_bytes: usize,
    needed: usize,
}

impl RegionEntry {
    fn bytes(&self) -> usize {
        let frags: usize = self
            .fragments
            .iter()
            .map(super::place::fragment_bytes)
            .sum();
        let spare = self.fragments.capacity() - self.fragments.len();
        ARC_BYTES
            + size_of::<Self>()
            + capacity_bytes(&self.meta.bands)
            + capacity_bytes(&self.charges)
            + frags
            + spare * size_of::<Fragment>()
            + 4 * size_of::<Arc<Self>>()
    }
}

/// Largest byte share of `ExactReuse` spent on lifted reference regions.
const MAX_REGION_BYTES: usize = 8 << 20;
/// Maximum distinct leader regions stored per `(cluster, tile, reverse, phase)` bucket.
const MAX_REGION_BUCKET: usize = 8;

/// Stride phase (`0..stride`) of the anchor grid sampled by `span`.
pub(super) fn stride_phase(span: CopySpan, a: u64, stride: u64) -> Option<u8> {
    let len = span.end.checked_sub(span.start)?;
    if len < a || stride == 0 {
        return None;
    }
    let mask = stride - 1;
    let pos = if span.reverse {
        span.end - a
    } else {
        span.start
    };
    Some((pos & mask) as u8)
}

/// The results of contigs aligned in one search by their complete input. A hash only nominates
/// a class: every claim compares the input itself. Only closed contigs, which neither grew a
/// window nor failed, are kept, as their alignment examined nothing beyond the input.
pub(crate) struct ExactReuse {
    /// Lazily initialized sharded class tables; lock order is strictly `classes` before `copies`.
    classes: OnceLock<Box<[RwLock<ClassMap>]>>,
    /// Lazily initialized copy-key tables: equal keys hold equal bases without reading.
    copies: OnceLock<Box<[RwLock<HashTable<Learned>>]>>,
    /// Whether any copy key has been learned into `copies`, skipping lock probes when empty.
    has_copies: AtomicBool,
    /// Lazily initialized negative cache: copied reference spans proven empty with anchor counts.
    empties: OnceLock<Box<[RwLock<HashTable<EmptyEntry>>]>>,
    /// Whether any span has been cached in `empties`, skipping lock probes when empty.
    has_empties: AtomicBool,
    /// Lazily initialized reference-tile anchor indices for O(log H) single-tile empty proofs.
    tiles: OnceLock<Box<[RwLock<HashTable<TileEntry>>]>>,
    /// Whether any tile index has been cached in `tiles`, skipping lock probes when empty.
    has_tiles: AtomicBool,
    /// Lazily allocated 8 KiB lock-free miss counter sketch gating full-tile scans to hot tiles.
    tile_touches: OnceLock<Box<[AtomicU8; TILE_SKETCH]>>,
    /// Byte cap for `tiles`, which `held` may pass `budget` by.
    tile_budget: usize,
    /// Bytes currently held by `tiles`.
    tile_held: AtomicUsize,
    /// Lazily initialized reference-coordinate leader table for lifting shifted exact copies.
    regions: OnceLock<Box<[RwLock<RegionMap>]>>,
    /// Whether any leader region has been stored in `regions`.
    has_regions: AtomicBool,
    /// Byte cap for `regions`, accounted inside `held <= budget`.
    region_budget: usize,
    /// Bytes currently held by `regions`.
    region_held: AtomicUsize,
    /// Bytes of inputs, fragments, copy keys, empty proofs and tile indices that may be held.
    budget: usize,
    /// Bytes held across all shards, updated atomically via CAS to enforce `budget`.
    held: AtomicUsize,
    counts: [AtomicU64; 4],
    /// Whether contigs claim only by copy keys found without a read past local or decoded
    /// bytes, as for a short query, whose windows align about as fast as they are read.
    selective: bool,
}

/// One class of equal inputs: aligned by its leader now, or done, with the hashes of the copy
/// keys that led to it, so that forgetting the class removes those still known.
struct Class {
    input: Arc<ContigInput>,
    done: Option<Arc<Reused>>,
    copies: Vec<u64>,
    /// The cluster whose contigs alone may share the class, if any.
    cluster: Option<u64>,
}

/// A copy key of a class, with the hash of the key, the input hash and the input of the class.
struct Learned {
    copy: CopyInput,
    hash: u64,
    key: u64,
    input: Weak<ContigInput>,
}

/// A copied cluster reference span proven empty (zero chains and walks) with its anchor count.
struct EmptyEntry {
    span: CopySpan,
    hash: u64,
    anchors: usize,
}

/// Bytes charged per cached empty span (table slots with control bytes, matching `CopyInput`).
const EMPTY_BYTES: usize = 5 * (size_of::<EmptyEntry>() + 1);

/// Pre-scanned anchor index of one cluster reference tile `Rep(t)`.
struct TileEntry {
    cluster: u64,
    tile: usize,
    hash: u64,
    anchors: TileAnchors,
    /// Cached seam state to `tile + 1`: `0` = unchecked, `1` = empty, `2` = non-empty.
    right_seam: AtomicU8,
}

const SEAM_UNKNOWN: u8 = 0;
const SEAM_EMPTY: u8 = 1;
const SEAM_HIT: u8 = 2;

/// Fixed table-slot overhead charged per cached tile index beside its anchor arrays.
const TILE_OVERHEAD: usize = 5 * (size_of::<TileEntry>() + 1);
/// Largest byte share of `ExactReuse` spent on cached reference-tile anchor indices.
const MAX_TILE_BYTES: usize = 16 << 20;
/// Slots in the fixed 8 KiB lock-free hot-tile miss counter sketch (power of two).
const TILE_SKETCH: usize = 8_192;
/// Miss count required before scanning and caching all 32 KiB of `Rep(t)` into `TileAnchors`.
const TILE_HOT_THRESHOLD: u8 = 4;
/// Tight reuse caps for concurrent query groups (`memory == 0`) to bound aggregate RSS.
const GROUP_BUDGET: usize = 4 << 20;
const GROUP_SELECTIVE: usize = 2 << 20;

/// Outcome of probing an already-cached reference-tile anchor index.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(super) enum TileProbe {
    /// Tile is not cached yet.
    Missed,
    /// Tile is cached and proved the window empty with this anchor count.
    Empty(usize),
    /// Tile is cached and did not prove the window empty.
    NonEmpty,
}

/// How often claims led, hit a done class, found a class being aligned, or went their own way
/// as the budget was spent.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub(crate) struct ReuseCounts {
    pub leads: u64,
    pub hits: u64,
    pub busy: u64,
    pub own: u64,
}

impl ReuseCounts {
    /// Adds the counts of another search.
    pub(crate) fn add(&mut self, other: &Self) {
        self.leads += other.leads;
        self.hits += other.hits;
        self.busy += other.busy;
        self.own += other.own;
    }
}

impl ExactReuse {
    /// Reuse within `budget` bytes of kept inputs and fragments. Tables allocate on first use.
    pub(crate) fn new(budget: usize) -> Self {
        Self {
            classes: OnceLock::new(),
            copies: OnceLock::new(),
            has_copies: AtomicBool::new(false),
            empties: OnceLock::new(),
            has_empties: AtomicBool::new(false),
            tiles: OnceLock::new(),
            has_tiles: AtomicBool::new(false),
            tile_touches: OnceLock::new(),
            tile_budget: (budget / 4).min(MAX_TILE_BYTES),
            tile_held: AtomicUsize::new(0),
            regions: OnceLock::new(),
            has_regions: AtomicBool::new(false),
            region_budget: (budget / 8).min(MAX_REGION_BYTES),
            region_held: AtomicUsize::new(0),
            budget,
            held: AtomicUsize::new(0),
            counts: Default::default(),
            selective: false,
        }
    }

    fn classes_shards(&self) -> &[RwLock<ClassMap>] {
        self.classes
            .get_or_init(|| (0..SHARDS).map(|_| RwLock::default()).collect())
    }

    fn copies_shards(&self) -> &[RwLock<HashTable<Learned>>] {
        self.copies
            .get_or_init(|| (0..SHARDS).map(|_| RwLock::new(HashTable::new())).collect())
    }

    fn empties_shards(&self) -> &[RwLock<HashTable<EmptyEntry>>] {
        self.empties
            .get_or_init(|| (0..SHARDS).map(|_| RwLock::new(HashTable::new())).collect())
    }

    fn tiles_shards(&self) -> &[RwLock<HashTable<TileEntry>>] {
        self.tiles
            .get_or_init(|| (0..SHARDS).map(|_| RwLock::new(HashTable::new())).collect())
    }

    fn regions_shards(&self) -> &[RwLock<RegionMap>] {
        self.regions
            .get_or_init(|| (0..SHARDS).map(|_| RwLock::default()).collect())
    }

    /// Whether any reference-coordinate leader region is available for lifting.
    pub(super) fn has_regions(&self) -> bool {
        self.has_regions.load(Ordering::Acquire)
    }

    fn touch_sketch(&self) -> &[AtomicU8; TILE_SKETCH] {
        self.tile_touches.get_or_init(|| {
            let touches: Box<[AtomicU8]> = (0..TILE_SKETCH).map(|_| AtomicU8::new(0)).collect();
            touches
                .try_into()
                .unwrap_or_else(|_| unreachable!("fixed tile sketch size"))
        })
    }

    /// The reuse of a search with a stage 3 memory budget of `memory` bytes.
    pub(crate) fn for_search(memory: u64) -> Self {
        let budget = if memory == 0 {
            GROUP_BUDGET as u64
        } else {
            (memory / 16).clamp(16 << 20, 256 << 20)
        };
        Self::new(usize::try_from(budget).unwrap_or(256 << 20))
    }

    /// As `for_search`, where short queries stay within a tighter reuse cap (<= 64 MiB).
    pub(crate) fn selective(memory: u64) -> Self {
        let budget = if memory == 0 {
            GROUP_SELECTIVE as u64
        } else {
            (memory / 32).clamp(16 << 20, 64 << 20)
        };
        Self {
            selective: true,
            ..Self::new(usize::try_from(budget).unwrap_or(64 << 20))
        }
    }

    /// Whether contigs claim only by copy keys found without a read past local or decoded bytes.
    pub(crate) fn is_selective(&self) -> bool {
        self.selective
    }

    /// The bytes that the classes, copy keys and cached empty proofs hold.
    #[cfg(test)]
    pub(super) fn held_bytes(&self) -> usize {
        self.held.load(Ordering::Relaxed)
    }

    #[cfg(test)]
    fn classes_len(&self) -> usize {
        self.classes
            .get()
            .map_or(0, |s| s.iter().map(|l| read_lock(l).len()).sum())
    }

    #[cfg(test)]
    fn copies_len(&self) -> usize {
        self.copies
            .get()
            .map_or(0, |s| s.iter().map(|l| read_lock(l).len()).sum())
    }

    #[cfg(test)]
    fn empties_len(&self) -> usize {
        self.empties
            .get()
            .map_or(0, |s| s.iter().map(|l| read_lock(l).len()).sum())
    }

    #[cfg(test)]
    fn tiles_len(&self) -> usize {
        self.tiles
            .get()
            .map_or(0, |s| s.iter().map(|l| read_lock(l).len()).sum())
    }

    pub(crate) fn counts(&self) -> ReuseCounts {
        let [leads, hits, busy, own] = self.counts.each_ref().map(|c| c.load(Ordering::Relaxed));
        ReuseCounts {
            leads,
            hits,
            busy,
            own,
        }
    }

    /// Atomically reserves `bytes` within `cap`, returning whether they fit.
    fn reserve_within(&self, bytes: usize, cap: usize) -> bool {
        self.held
            .try_update(Ordering::Relaxed, Ordering::Relaxed, |held| {
                let next = held.checked_add(bytes)?;
                (next <= cap).then_some(next)
            })
            .is_ok()
    }

    /// Atomically reserves `bytes` within `self.budget`, returning whether they fit.
    fn reserve(&self, bytes: usize) -> bool {
        self.reserve_within(bytes, self.budget)
    }

    /// Atomically reserves `bytes` for a tile index within `tile_budget`, beside `budget`.
    fn reserve_tile(&self, bytes: usize) -> bool {
        let ok = self
            .tile_held
            .try_update(Ordering::Relaxed, Ordering::Relaxed, |held| {
                let next = held.checked_add(bytes)?;
                (next <= self.tile_budget).then_some(next)
            })
            .is_ok();
        if !ok {
            return false;
        }
        // Classes may fill the budget, but without its index a hot tile is scanned ever again.
        if !self.reserve_within(bytes, self.budget + self.tile_budget) {
            self.tile_held.fetch_sub(bytes, Ordering::Relaxed);
            return false;
        }
        true
    }

    /// Atomically reserves `bytes` for a lifted region within `region_budget` and `budget`.
    fn reserve_region(&self, bytes: usize) -> bool {
        let ok = self
            .region_held
            .try_update(Ordering::Relaxed, Ordering::Relaxed, |held| {
                let next = held.checked_add(bytes)?;
                (next <= self.region_budget).then_some(next)
            })
            .is_ok();
        if !ok {
            return false;
        }
        if !self.reserve(bytes) {
            self.region_held.fetch_sub(bytes, Ordering::Relaxed);
            return false;
        }
        true
    }

    fn free(&self, bytes: usize) {
        if bytes > 0 {
            self.held.fetch_sub(bytes, Ordering::Relaxed);
        }
    }

    /// Lets go of every class, copy key and empty proof so their memory goes before a retry
    /// raises its limits; counts stay. Leads and claims still held find no class later.
    pub(crate) fn release(&self) {
        if let Some(shards) = self.classes.get() {
            for shard in shards {
                let released = std::mem::take(&mut *write_lock(shard));
                let freed: usize = released
                    .into_values()
                    .flatten()
                    .map(|class| {
                        class_bytes(&class.input)
                            + class.done.as_ref().map_or(0, |done| done.bytes())
                    })
                    .sum();
                self.free(freed);
            }
        }
        if let Some(shards) = self.copies.get() {
            for shard in shards {
                let copies = std::mem::take(&mut *write_lock(shard));
                let freed: usize = copies.into_iter().map(|item| item.copy.bytes()).sum();
                self.free(freed);
            }
        }
        self.has_copies.store(false, Ordering::Relaxed);
        if let Some(shards) = self.empties.get() {
            for shard in shards {
                let empties = std::mem::take(&mut *write_lock(shard));
                self.free(empties.len() * EMPTY_BYTES);
            }
        }
        self.has_empties.store(false, Ordering::Relaxed);
        if let Some(shards) = self.tiles.get() {
            for shard in shards {
                let tiles = std::mem::take(&mut *write_lock(shard));
                let freed: usize = tiles
                    .into_iter()
                    .map(|entry| TILE_OVERHEAD + entry.anchors.bytes())
                    .sum();
                if freed > 0 {
                    self.tile_held.fetch_sub(freed, Ordering::Relaxed);
                    self.free(freed);
                }
            }
        }
        self.has_tiles.store(false, Ordering::Relaxed);
        if let Some(touches) = self.tile_touches.get() {
            for slot in touches.iter() {
                slot.store(0, Ordering::Relaxed);
            }
        }
        if let Some(shards) = self.regions.get() {
            for shard in shards {
                let map = std::mem::take(&mut *write_lock(shard));
                let freed: usize = map.into_values().flatten().map(|e| e.bytes()).sum();
                if freed > 0 {
                    self.region_held.fetch_sub(freed, Ordering::Relaxed);
                    self.free(freed);
                }
            }
        }
        self.has_regions.store(false, Ordering::Relaxed);
    }

    /// Lets go of what only members of cluster `cluster` can use once a search has decided the last
    /// of them, and of all contigs that aligned nothing. Classes of whole contigs that did align
    /// stay, as contigs of other clusters hold the same bases, such as those of rRNA operons.
    pub(crate) fn forget_cluster(&self, cluster: u64) {
        let mut freed = 0;
        let mut spent_keys = Vec::new();
        for shard in self.classes.get().into_iter().flatten() {
            write_lock(shard).retain(|&key, list| {
                list.retain_mut(|class| {
                    let empty = |done: &Arc<Reused>| done.fragments.is_empty();
                    let spent = match &class.input.copied {
                        Some(key) => key.cluster == cluster,
                        None => {
                            class.done.as_ref().is_some_and(empty) || class.cluster == Some(cluster)
                        }
                    };
                    if spent {
                        freed += class_bytes(&class.input);
                        freed += class.done.as_ref().map_or(0, |done| done.bytes());
                        if !class.copies.is_empty() {
                            let copies = std::mem::take(&mut class.copies);
                            spent_keys.push((key, class.input.clone(), copies));
                        }
                    }
                    !spent
                });
                !list.is_empty()
            });
        }
        // Other clusters may have learned keys to these classes too.
        for (key, input, copies) in spent_keys {
            freed += self.forget_copies(key, &input, copies);
        }
        for shard in self.copies.get().into_iter().flatten() {
            let mut copies = write_lock(shard);
            let owned = copies.extract_if(|learned| learned.copy.key.cluster == cluster);
            freed += owned.map(|learned| learned.copy.bytes()).sum::<usize>();
        }
        for shard in self.empties.get().into_iter().flatten() {
            let mut empties = write_lock(shard);
            freed += EMPTY_BYTES * empties.extract_if(|e| e.span.cluster == cluster).count();
        }
        let mut tiles = 0;
        for shard in self.tiles.get().into_iter().flatten() {
            let mut kept = write_lock(shard);
            let owned = kept.extract_if(|entry| entry.cluster == cluster);
            tiles += (owned.map(|entry| TILE_OVERHEAD + entry.anchors.bytes())).sum::<usize>();
        }
        self.tile_held.fetch_sub(tiles, Ordering::Relaxed);
        let mut regions = 0;
        for shard in self.regions.get().into_iter().flatten() {
            write_lock(shard).retain(|key, list| {
                let owned = key.cluster == cluster;
                if owned {
                    regions += list.iter().map(|entry| entry.bytes()).sum::<usize>();
                }
                !owned
            });
        }
        self.region_held.fetch_sub(regions, Ordering::Relaxed);
        self.free(freed + tiles + regions);
    }

    /// Checks an already-cached `TileAnchors` index for `(cluster, tile)` without incrementing
    /// miss counters or decoding tile bytes.
    pub(super) fn prove_cached_tile(
        &self,
        cluster: u64,
        tile: usize,
        query: &PreparedQuery,
        config: &AlignStageConfig,
        range: Range<usize>,
        reverse: bool,
    ) -> TileProbe {
        if !self.has_tiles.load(Ordering::Acquire) {
            return TileProbe::Missed;
        }
        let Some(shards) = self.tiles.get() else {
            return TileProbe::Missed;
        };
        let hash = hash_of(&(cluster, tile));
        let table = read_lock(&shards[shard_of(hash)]);
        let Some(entry) = table.find(hash, |e| e.cluster == cluster && e.tile == tile) else {
            return TileProbe::Missed;
        };
        match entry.anchors.prove_empty(
            &query.table,
            query.low.is_some(),
            range,
            reverse,
            config.max_dense_bytes,
            config.max_examined,
        ) {
            Some(anchors) => TileProbe::Empty(anchors),
            None => TileProbe::NonEmpty,
        }
    }

    /// Gives the anchor index of reference tile `tile` to `visit`, built from what `load` gives
    /// once enough windows asked for it; `None` before that and without room for it.
    pub(super) fn with_tile<T>(
        &self,
        (cluster, tile): (u64, usize),
        query: &PreparedQuery,
        load: impl FnOnce() -> Option<(u64, u64, usize, TileBytes)>,
        visit: impl FnOnce(&TileAnchors) -> T,
    ) -> Option<T> {
        let hash = hash_of(&(cluster, tile));
        let shard = &self.tiles_shards()[shard_of(hash)];
        let held = |e: &TileEntry| e.cluster == cluster && e.tile == tile;
        if let Some(entry) = read_lock(shard).find(hash, held) {
            return Some(visit(&entry.anchors));
        }
        // One of the threads that miss the tile builds it while the others read their windows. The
        // count goes on, so a tile that shares it or was let go has its turn later.
        let slot = &self.touch_sketch()[(hash as usize) & (TILE_SKETCH - 1)];
        if slot.fetch_add(1, Ordering::Relaxed) % 16 != TILE_HOT_THRESHOLD {
            return None;
        }
        if self.tile_held.load(Ordering::Relaxed) >= self.tile_budget {
            return None;
        }
        let (_, _, bases, packed) = load()?;
        let anchors = TileAnchors::build(&query.table, query.low.as_ref(), &packed, bases)?;
        self.cache_tile(cluster, tile, anchors);
        read_lock(shard)
            .find(hash, held)
            .map(|entry| visit(&entry.anchors))
    }

    /// Increments the hot-tile miss sketch for `(cluster, tile)` and builds `TileAnchors` once
    /// misses reach `TILE_HOT_THRESHOLD`, returning `Missed`, `Empty`, or `NonEmpty`.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn prove_hot_tile(
        &self,
        cluster: u64,
        tile: usize,
        query: &PreparedQuery,
        config: &AlignStageConfig,
        range: Range<usize>,
        reverse: bool,
        load: impl FnOnce() -> Option<(u64, u64, usize, TileBytes)>,
    ) -> TileProbe {
        if self.tile_held.load(Ordering::Relaxed) >= self.tile_budget {
            return TileProbe::Missed;
        }
        let hash = hash_of(&(cluster, tile));
        // Only decode and scan all 32 KiB of Rep(t) once repeated misses prove the tile hot.
        let slot = &self.touch_sketch()[(hash as usize) & (TILE_SKETCH - 1)];
        let seen = slot.load(Ordering::Relaxed);
        let touches = if seen >= TILE_HOT_THRESHOLD {
            seen
        } else {
            slot.try_update(Ordering::Relaxed, Ordering::Relaxed, |n| {
                Some(n.saturating_add(1))
            })
            .unwrap_or(TILE_HOT_THRESHOLD)
            .saturating_add(1)
        };
        if touches < TILE_HOT_THRESHOLD {
            return TileProbe::Missed;
        }
        let Some((loaded_cluster, _, tile_bases, packed)) = load() else {
            return TileProbe::Missed;
        };
        debug_assert_eq!(loaded_cluster, cluster);
        let has_low = query.low.is_some();
        let (dense, examined) = (config.max_dense_bytes, config.max_examined);
        let Some(anchors) =
            TileAnchors::build(&query.table, query.low.as_ref(), &packed, tile_bases)
        else {
            return TileProbe::Missed;
        };
        let proved = anchors.prove_empty(&query.table, has_low, range, reverse, dense, examined);
        self.cache_tile(cluster, tile, anchors);
        match proved {
            Some(anchors) => TileProbe::Empty(anchors),
            None => TileProbe::NonEmpty,
        }
    }

    /// Certifies `tiles` empty only once every uncached tile reaches `TILE_HOT_THRESHOLD` touches,
    /// avoiding cold full-tile reads on single-use slot packs while serving cached tiles fast.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn prove_hot_certified(
        &self,
        cluster: u64,
        tiles: Range<usize>,
        query: &PreparedQuery,
        config: &AlignStageConfig,
        len: u64,
        bump_single: bool,
        load_tile: impl FnMut(usize) -> Option<(u64, u64, usize, TileBytes)>,
    ) -> Option<usize> {
        if tiles.is_empty() {
            return None;
        }
        let budget_full = self.tile_held.load(Ordering::Relaxed) >= self.tile_budget;
        let bump = bump_single || tiles.len() > 1;
        let mut all_ready = true;
        for tile in tiles.clone() {
            let hash = hash_of(&(cluster, tile));
            let cached = self.has_tiles.load(Ordering::Acquire)
                && self.tiles.get().is_some_and(|shards| {
                    let table = read_lock(&shards[shard_of(hash)]);
                    table
                        .find(hash, |e| e.cluster == cluster && e.tile == tile)
                        .is_some()
                });
            if cached {
                continue;
            }
            if budget_full {
                return None;
            }
            let slot = &self.touch_sketch()[(hash as usize) & (TILE_SKETCH - 1)];
            let seen = slot.load(Ordering::Relaxed);
            if seen >= TILE_HOT_THRESHOLD {
                continue;
            }
            let touches = if bump {
                slot.try_update(Ordering::Relaxed, Ordering::Relaxed, |n| {
                    Some(n.saturating_add(1))
                })
                .unwrap_or(TILE_HOT_THRESHOLD)
                .saturating_add(1)
            } else {
                seen
            };
            if touches < TILE_HOT_THRESHOLD {
                all_ready = false;
            }
        }
        if !all_ready {
            return None;
        }
        self.prove_certified_tiles(cluster, tiles, query, config, len, load_tile)
    }

    /// Certifies a contiguous range of cluster reference tiles empty (`Some(0)`) without reading
    /// window slices, iff every tile in `tiles` has zero anchors/low hits and every adjacent pair
    /// `(t, t + 1)` has an empty canonical seam.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn prove_certified_tiles(
        &self,
        cluster: u64,
        tiles: Range<usize>,
        query: &PreparedQuery,
        config: &AlignStageConfig,
        len: u64,
        mut load_tile: impl FnMut(usize) -> Option<(u64, u64, usize, TileBytes)>,
    ) -> Option<usize> {
        if super::window::proofs_disabled()
            || tiles.is_empty()
            || len < u64::from(config.anchors.a)
            || query.table.circular()
            || query.table.is_periodic()
        {
            return None;
        }
        let len_usize = usize::try_from(len).ok()?;
        u32::try_from(len).ok()?;
        let low = query.low.as_ref();
        if low.is_some() && len_usize > config.max_dense_bytes {
            return None;
        }
        if !TileAnchors::empty_zero_fits(&query.table, config.max_examined) {
            return None;
        }
        // Reject immediately if any already-cached tile or seam in `tiles` is known non-empty.
        if self.has_tiles.load(Ordering::Acquire)
            && let Some(shards) = self.tiles.get()
        {
            for tile in tiles.clone() {
                let hash = hash_of(&(cluster, tile));
                let table = read_lock(&shards[shard_of(hash)]);
                if let Some(entry) = table.find(hash, |e| e.cluster == cluster && e.tile == tile) {
                    if !entry.anchors.is_empty() || !entry.anchors.matches_query(&query.table, low)
                    {
                        return None;
                    }
                    if tile + 1 < tiles.end && entry.right_seam.load(Ordering::Acquire) == SEAM_HIT
                    {
                        return None;
                    }
                }
            }
        }
        let mut prev = None;
        for tile in tiles.clone() {
            let hash = hash_of(&(cluster, tile));
            let cached = self.tiles.get().and_then(|shards| {
                let table = read_lock(&shards[shard_of(hash)]);
                let entry = table.find(hash, |e| e.cluster == cluster && e.tile == tile)?;
                let ok = entry.anchors.is_empty() && entry.anchors.matches_query(&query.table, low);
                Some((
                    ok,
                    entry.anchors.edges(),
                    entry.right_seam.load(Ordering::Acquire),
                ))
            });
            let (edges, seam_state) = match cached {
                Some((false, _, _)) => return None,
                Some((true, edges, seam)) => (edges, seam),
                None => {
                    let (loaded_cluster, _, tile_bases, packed) = load_tile(tile)?;
                    debug_assert_eq!(loaded_cluster, cluster);
                    let anchors = TileAnchors::build(&query.table, low, &packed, tile_bases)?;
                    let ok = anchors.is_empty() && anchors.matches_query(&query.table, low);
                    let edges = anchors.edges();
                    let seam = self.cache_tile(cluster, tile, anchors);
                    if !ok {
                        return None;
                    }
                    (edges, seam)
                }
            };
            if let Some((prev_tile, prev_edges, prev_seam)) = prev {
                match prev_seam {
                    SEAM_EMPTY => {}
                    SEAM_HIT => return None,
                    _ => {
                        let require_right = tile + 1 < tiles.end;
                        let ok = TileAnchors::seam_empty(
                            &query.table,
                            low,
                            prev_edges,
                            edges,
                            require_right,
                        );
                        let state = if ok { SEAM_EMPTY } else { SEAM_HIT };
                        if require_right || edges.full_edge() || !ok {
                            self.store_seam(cluster, prev_tile, state);
                        }
                        if !ok {
                            return None;
                        }
                    }
                }
            }
            prev = Some((tile, edges, seam_state));
        }
        Some(0)
    }

    /// Stores a closed exact-copy leader's fragments in reference coordinates for lifting shifted
    /// followers sharing `(cluster, reverse, stride_phase)`.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn store_region(
        &self,
        meta: LiftMeta,
        leader_frags: &[Fragment],
        leader_base: u64,
        charges: &[usize],
        prepare_work: AlignWork,
        finish_work: AlignWork,
        prepared_bytes: usize,
        needed: usize,
        a: u64,
        stride: u64,
    ) {
        if self.region_budget == 0 || meta.tile_width == 0 {
            return;
        }
        let Some(phase) = stride_phase(meta.copy, a, stride) else {
            return;
        };
        let Some(leader_len) = meta.copy.end.checked_sub(meta.copy.start) else {
            return;
        };
        if meta.need.start < meta.copy.start
            || meta.need.end > meta.copy.end
            || meta.occ.start < meta.copy.start
            || meta.occ.end > meta.copy.end
        {
            return;
        }
        let mut fragments = Vec::with_capacity(leader_frags.len());
        for frag in leader_frags {
            let mut copy = frag.clone();
            let iv = copy.alignment.contig_interval;
            let Some(w_lo) = iv.start.checked_sub(leader_base) else {
                return;
            };
            let Some(w_hi) = iv.end.checked_sub(leader_base) else {
                return;
            };
            if w_hi > leader_len {
                return;
            }
            let (f_lo, f_hi) = if meta.copy.reverse {
                (meta.copy.end - w_hi, meta.copy.end - w_lo)
            } else {
                (meta.copy.start + w_lo, meta.copy.start + w_hi)
            };
            copy.alignment.contig_interval = Interval {
                start: f_lo,
                end: f_hi,
            };
            fragments.push(copy);
        }
        let key = RegionKey {
            cluster: meta.copy.cluster,
            tile: (meta.occ.start / meta.tile_width) as usize,
            reverse: meta.copy.reverse,
            phase,
        };
        let entry = Arc::new(RegionEntry {
            meta,
            leader_len,
            fragments,
            charges: charges.to_vec(),
            prepare_work,
            finish_work,
            prepared_bytes,
            needed,
        });
        let bytes = entry.bytes();
        let hash = hash_of(&key);
        let mut shard = write_lock(&self.regions_shards()[shard_of(hash)]);
        let bucket = shard.entry(key).or_default();
        if bucket.len() >= MAX_REGION_BUCKET
            || bucket
                .iter()
                .any(|e| e.meta.occ == entry.meta.occ && e.meta.need == entry.meta.need)
        {
            return;
        }
        if !self.reserve_region(bytes) {
            return;
        }
        bucket.push(entry);
        self.has_regions.store(true, Ordering::Release);
    }

    /// Attempts to lift a stored reference-coordinate leader onto follower window `range` copying
    /// `span` on the same `(cluster, reverse, stride_phase)` iff `R_L Δ R_F` has 0 query & 0 low
    /// anchors, `need ⊆ R_F`, and neither cut edge lies within `edge_reach` of any anchor/fragment.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn lift_region(
        &self,
        span: CopySpan,
        range: &Range<u64>,
        contig_len: u64,
        query: &PreparedQuery,
        config: &AlignStageConfig,
        width: u64,
        mut load_tile: impl FnMut(usize) -> Option<(u64, u64, usize, TileBytes)>,
    ) -> Option<Arc<Reused>> {
        if super::window::proofs_disabled()
            || !self.has_regions.load(Ordering::Acquire)
            || width == 0
            || query.table.circular()
            || query.table.is_periodic()
        {
            return None;
        }
        let shards = self.regions.get()?;
        let a = u64::from(config.anchors.a);
        let stride = u64::from(config.anchors.stride);
        let len_f = span.end.checked_sub(span.start)?;
        if len_f != range.end.checked_sub(range.start)? || len_f < a {
            return None;
        }
        let low = query.low.as_ref();
        if low.is_some() && len_f as usize > config.max_dense_bytes {
            return None;
        }
        let phase = stride_phase(span, a, stride)?;
        let t_lo = (span.start / width) as usize;
        let t_hi = ((span.end - 1) / width) as usize;
        if t_hi - t_lo >= 16 {
            return None;
        }
        let mut cands: Vec<Arc<RegionEntry>> = Vec::new();
        for tile in t_lo..=t_hi {
            let key = RegionKey {
                cluster: span.cluster,
                tile,
                reverse: span.reverse,
                phase,
            };
            let hash = hash_of(&key);
            let shard = read_lock(&shards[shard_of(hash)]);
            if let Some(list) = shard.get(&key) {
                for entry in list {
                    if entry.meta.tile_width == width
                        && entry.meta.need.start >= span.start
                        && entry.meta.need.end <= span.end
                        && entry.meta.occ.start >= span.start
                        && entry.meta.occ.end <= span.end
                    {
                        cands.push(Arc::clone(entry));
                    }
                }
            }
        }
        if cands.is_empty() {
            return None;
        }
        let reach_guard = super::contig::edge_reach(config).max(a + 1);
        let cut_left = range.start > 0;
        let cut_right = range.end < contig_len;
        let qlen = query.length() as i64;
        for cand in cands {
            let (occ_f_lo, occ_f_hi) = if span.reverse {
                (span.end - cand.meta.occ.end, span.end - cand.meta.occ.start)
            } else {
                (
                    cand.meta.occ.start - span.start,
                    cand.meta.occ.end - span.start,
                )
            };
            if (cut_left && occ_f_lo < reach_guard) || (cut_right && occ_f_hi + reach_guard > len_f)
            {
                continue;
            }
            let Some(f_prepared) = cand
                .prepared_bytes
                .checked_sub(cand.leader_len as usize)
                .and_then(|b| b.checked_add(len_f as usize))
            else {
                continue;
            };
            if f_prepared > config.max_prepared_bytes {
                continue;
            }
            if !self.ref_diff_empty(
                cand.meta.copy,
                span,
                phase,
                width,
                query,
                config,
                &mut load_tile,
            ) {
                continue;
            }
            let mut fragments = Vec::with_capacity(cand.fragments.len());
            for frag in &cand.fragments {
                let mut copy = frag.clone();
                let iv = copy.alignment.contig_interval;
                let (j_lo, j_hi) = if span.reverse {
                    (span.end - iv.end, span.end - iv.start)
                } else {
                    (iv.start - span.start, iv.end - span.start)
                };
                copy.alignment.contig_interval = Interval {
                    start: j_lo,
                    end: j_hi,
                };
                fragments.push(copy);
            }
            let reach = if cut_left || cut_right {
                None
            } else {
                let (l0, l1) = (cand.meta.copy.start as i64, cand.meta.copy.end as i64);
                let (f0, f1) = (span.start as i64, span.end as i64);
                let shift_fwd = if span.reverse { f1 - l1 } else { l0 - f0 };
                let shift_rev = if span.reverse { l0 - f0 } else { f1 - l1 };
                let w_f = len_f as i64;
                let mut intervals = Vec::with_capacity(cand.meta.bands.len());
                for band in &cand.meta.bands {
                    let shift = if band.reverse { shift_rev } else { shift_fwd };
                    let lo = band.low + shift;
                    let hi = band.high + shift;
                    let start = (-hi).clamp(0, qlen) as u64;
                    let end = (w_f - lo).clamp(0, qlen) as u64;
                    if start < end {
                        intervals.push(Interval { start, end });
                    }
                }
                Some(Interval::union(intervals))
            };
            let mut prepare_work = cand.prepare_work;
            prepare_work.bases_read = len_f;
            self.counts[1].fetch_add(1, Ordering::Relaxed);
            return Some(Arc::new(Reused {
                base: 0,
                prepare_work,
                reach,
                prepared_bytes: f_prepared,
                fragments,
                charges: cand.charges.clone(),
                finish_work: cand.finish_work,
                needed: cand.needed,
            }));
        }
        None
    }

    /// Verifies via cached `TileAnchors` and tile seams that `R_L Δ R_F` contains zero query
    /// anchors at `phase` and zero `low` hits.
    #[allow(clippy::too_many_arguments)]
    fn ref_diff_empty(
        &self,
        leader: CopySpan,
        follower: CopySpan,
        phase: u8,
        width: u64,
        query: &PreparedQuery,
        config: &AlignStageConfig,
        load_tile: &mut impl FnMut(usize) -> Option<(u64, u64, usize, TileBytes)>,
    ) -> bool {
        let a = u64::from(config.anchors.a);
        let stride = u64::from(config.anchors.stride);
        let low = query.low.as_ref();
        let low_k = low.map_or(0, |l| u64::from(l.anchors().a));
        let max_k = a.max(low_k);
        let (l0, l1) = (leader.start, leader.end);
        let (f0, f1) = (follower.start, follower.end);
        if l0.max(f0).saturating_add(max_k) > l1.min(f1) {
            return false;
        }
        let max_ref = l1.max(f1);
        let left_diff = l0.min(f0)..l0.max(f0);
        if !left_diff.is_empty()
            && !self.check_span_empty(
                leader.cluster,
                left_diff,
                Some(phase),
                low.is_some(),
                max_k as usize,
                (width, stride, max_ref),
                query,
                load_tile,
            )
        {
            return false;
        }
        let right_main = (l1.min(f1) + 1 - a)..(l1.max(f1) + 1 - a);
        if low.is_some() && low_k == a {
            if !right_main.is_empty()
                && !self.check_span_empty(
                    leader.cluster,
                    right_main,
                    Some(phase),
                    true,
                    a as usize,
                    (width, stride, max_ref),
                    query,
                    load_tile,
                )
            {
                return false;
            }
        } else {
            if !right_main.is_empty()
                && !self.check_span_empty(
                    leader.cluster,
                    right_main,
                    Some(phase),
                    false,
                    a as usize,
                    (width, stride, max_ref),
                    query,
                    load_tile,
                )
            {
                return false;
            }
            if low.is_some() {
                let right_low = (l1.min(f1) + 1 - low_k)..(l1.max(f1) + 1 - low_k);
                if !right_low.is_empty()
                    && !self.check_span_empty(
                        leader.cluster,
                        right_low,
                        None,
                        true,
                        low_k as usize,
                        (width, stride, max_ref),
                        query,
                        load_tile,
                    )
                {
                    return false;
                }
            }
        }
        true
    }

    /// Inserts a newly built `TileAnchors` into `self.tiles` within budget, returning its seam.
    fn cache_tile(&self, cluster: u64, tile: usize, anchors: TileAnchors) -> u8 {
        let hash = hash_of(&(cluster, tile));
        let bytes = TILE_OVERHEAD + anchors.bytes();
        let mut table = write_lock(&self.tiles_shards()[shard_of(hash)]);
        if let Some(entry) = table.find(hash, |e| e.cluster == cluster && e.tile == tile) {
            return entry.right_seam.load(Ordering::Acquire);
        }
        if self.reserve_tile(bytes) {
            let entry = TileEntry {
                cluster,
                tile,
                hash,
                anchors,
                right_seam: AtomicU8::new(SEAM_UNKNOWN),
            };
            table.insert_unique(hash, entry, |e| e.hash);
            self.has_tiles.store(true, Ordering::Release);
        }
        SEAM_UNKNOWN
    }

    /// Stores a certified seam verdict on cached `(cluster, tile)` if present.
    fn store_seam(&self, cluster: u64, tile: usize, state: u8) {
        if let Some(shards) = self.tiles.get() {
            let hash = hash_of(&(cluster, tile));
            let table = read_lock(&shards[shard_of(hash)]);
            if let Some(entry) = table.find(hash, |e| e.cluster == cluster && e.tile == tile) {
                entry.right_seam.store(state, Ordering::Release);
            }
        }
    }

    /// Checks that no anchor at `phase` and no `low` hit starts in reference range `starts`,
    /// including any k-mers straddling tile boundaries.
    #[allow(clippy::too_many_arguments)]
    fn check_span_empty(
        &self,
        cluster: u64,
        starts: Range<u64>,
        phase: Option<u8>,
        check_low: bool,
        seam_k: usize,
        (width, stride, max_ref): (u64, u64, u64),
        query: &PreparedQuery,
        load_tile: &mut impl FnMut(usize) -> Option<(u64, u64, usize, TileBytes)>,
    ) -> bool {
        let low = query.low.as_ref();
        let mask = stride - 1;
        let t_first = (starts.start / width) as usize;
        let t_last = ((starts.end - 1) / width) as usize;
        for tile in t_first..=t_last {
            let tile_start = tile as u64 * width;
            let loc_lo = (starts.start.max(tile_start) - tile_start) as usize;
            let loc_hi = (starts.end.min(tile_start + width) - tile_start) as usize;
            let local_phase =
                phase.map(|p| ((u64::from(p) + stride - (tile_start & mask)) & mask) as u8);
            let hash = hash_of(&(cluster, tile));
            let probed = self.tiles.get().and_then(|shards| {
                let table = read_lock(&shards[shard_of(hash)]);
                let entry = table.find(hash, |e| e.cluster == cluster && e.tile == tile)?;
                let ok = entry.anchors.matches_query(&query.table, low)
                    && loc_hi <= entry.anchors.len()
                    && entry
                        .anchors
                        .range_empty(loc_lo..loc_hi, local_phase, check_low);
                Some((
                    ok,
                    entry.anchors.len(),
                    entry.anchors.edges(),
                    entry.right_seam.load(Ordering::Acquire),
                ))
            });
            let (tile_len, edges, seam_state) = match probed {
                Some((false, _, _, _)) => return false,
                Some((true, len, edges, seam)) => (len, edges, seam),
                None => {
                    let Some((loaded_cluster, _, tile_bases, packed)) = load_tile(tile) else {
                        return false;
                    };
                    debug_assert_eq!(loaded_cluster, cluster);
                    let Some(anchors) = TileAnchors::build(&query.table, low, &packed, tile_bases)
                    else {
                        return false;
                    };
                    let ok = anchors.matches_query(&query.table, low)
                        && loc_hi <= anchors.len()
                        && anchors.range_empty(loc_lo..loc_hi, local_phase, check_low);
                    let (tile_len, edges) = (anchors.len(), anchors.edges());
                    let seam = self.cache_tile(cluster, tile, anchors);
                    if !ok {
                        return false;
                    }
                    (tile_len, edges, seam)
                }
            };
            if loc_hi > tile_len.saturating_sub(seam_k.saturating_sub(1)) {
                match seam_state {
                    SEAM_EMPTY => {}
                    SEAM_HIT => return false,
                    _ => {
                        let next_tile = tile + 1;
                        let next_hash = hash_of(&(cluster, next_tile));
                        let cached_next = self.tiles.get().and_then(|shards| {
                            let table = read_lock(&shards[shard_of(next_hash)]);
                            let e = table
                                .find(next_hash, |e| e.cluster == cluster && e.tile == next_tile)?;
                            Some(e.anchors.edges())
                        });
                        let next_edges = match cached_next {
                            Some(edges) => edges,
                            None => {
                                let Some((loaded_cluster, _, next_bases, packed)) =
                                    load_tile(next_tile)
                                else {
                                    return false;
                                };
                                debug_assert_eq!(loaded_cluster, cluster);
                                let Some(anchors) =
                                    TileAnchors::build(&query.table, low, &packed, next_bases)
                                else {
                                    return false;
                                };
                                let edges = anchors.edges();
                                self.cache_tile(cluster, next_tile, anchors);
                                edges
                            }
                        };
                        let require_right = (next_tile as u64 + 1) * width < max_ref;
                        let ok = TileAnchors::seam_empty(
                            &query.table,
                            low,
                            edges,
                            next_edges,
                            require_right,
                        );
                        let state = if ok { SEAM_EMPTY } else { SEAM_HIT };
                        if require_right || next_edges.full_edge() || !ok {
                            self.store_seam(cluster, tile, state);
                        }
                        if !ok {
                            return false;
                        }
                    }
                }
            }
        }
        true
    }

    /// Proves single-tile exact copy `range` (`reverse` strand when true) of `(cluster, tile)`
    /// empty via the cached `TileAnchors` index, gating `load` until `TILE_HOT_THRESHOLD` misses.
    #[cfg(test)]
    #[allow(clippy::too_many_arguments)]
    pub(super) fn prove_tile_empty(
        &self,
        cluster: u64,
        tile: usize,
        query: &PreparedQuery,
        config: &AlignStageConfig,
        range: Range<usize>,
        reverse: bool,
        load: impl FnOnce() -> Option<(u64, u64, usize, TileBytes)>,
    ) -> Option<usize> {
        let probe =
            match self.prove_cached_tile(cluster, tile, query, config, range.clone(), reverse) {
                TileProbe::Missed => {
                    self.prove_hot_tile(cluster, tile, query, config, range, reverse, load)
                }
                other => other,
            };
        match probe {
            TileProbe::Empty(anchors) => Some(anchors),
            TileProbe::Missed | TileProbe::NonEmpty => None,
        }
    }

    /// Cached anchor count for a copied cluster span previously proven empty.
    pub(super) fn empty_anchors(&self, span: CopySpan) -> Option<usize> {
        if !self.has_empties.load(Ordering::Acquire) {
            return None;
        }
        let shards = self.empties.get()?;
        let hash = hash_of(&span);
        let table = read_lock(&shards[shard_of(hash)]);
        table
            .find(hash, |entry| entry.span == span)
            .map(|entry| entry.anchors)
    }

    /// Records that a copied cluster span is empty with `anchors` anchors, within budget.
    pub(super) fn cache_empty(&self, span: CopySpan, anchors: usize) -> bool {
        let hash = hash_of(&span);
        let shard = &self.empties_shards()[shard_of(hash)];
        if self.has_empties.load(Ordering::Acquire)
            && read_lock(shard)
                .find(hash, |entry| entry.span == span)
                .is_some()
        {
            return true;
        }
        let mut table = write_lock(shard);
        if table.find(hash, |entry| entry.span == span).is_some() {
            return true;
        }
        if !self.reserve(EMPTY_BYTES) {
            return false;
        }
        let entry = EmptyEntry {
            span,
            hash,
            anchors,
        };
        table.insert_unique(hash, entry, |entry| entry.hash);
        self.has_empties.store(true, Ordering::Release);
        true
    }

    /// Claims the class of `input`: its result when done, the lead when new, else nothing.
    pub(super) fn claim(&self, input: ContigInput) -> Claim<'_> {
        let key = hash_of(&input);
        self.claim_owned(key, input).0
    }

    /// The input hash and the input of the class that `copy` leads to, when known.
    fn known(&self, copy: &CopyInput) -> Option<(u64, Arc<ContigInput>)> {
        if !self.has_copies.load(Ordering::Relaxed) {
            return None;
        }
        let shards = self.copies.get()?;
        let hash = hash_of(copy);
        let copies = read_lock(&shards[shard_of(hash)]);
        let learned = copies.find(hash, |learned| learned.copy == *copy)?;
        Some((learned.key, learned.input.upgrade()?))
    }

    /// Whether a claim of `copy` finds its class by the key alone.
    pub(super) fn knows(&self, copy: &CopyInput) -> bool {
        self.known(copy).is_some()
    }

    /// Allocation-free read-only probe: whether a keyed class or learned copy key already exists
    /// for `(at_start, spans, at_end, key)`. Avoids proving repeated hit windows empty again.
    pub(super) fn has_copy(
        &self,
        at_start: bool,
        spans: &[Range<u64>],
        at_end: &[bool],
        key: &ExactKey,
    ) -> bool {
        let view = CopyView {
            at_start,
            spans,
            at_end,
            key,
        };
        if let Some(shards) = self.classes.get() {
            let hash = view.hash_keyed();
            let classes = read_lock(&shards[shard_of(hash)]);
            if let Some(list) = classes.get(&hash)
                && list.iter().any(|class| view.matches_keyed(&class.input))
            {
                return true;
            }
        }
        if self.has_copies.load(Ordering::Relaxed)
            && let Some(shards) = self.copies.get()
        {
            let hash = view.hash_copy();
            let copies = read_lock(&shards[shard_of(hash)]);
            if let Some(learned) = copies.find(hash, |learned| view.matches_copy(&learned.copy))
                && learned.input.strong_count() > 0
            {
                return true;
            }
        }
        false
    }

    /// Claims by `copy` if its class is already known, returning `None` without touching `classes`
    /// when `copy` has not been learned yet.
    pub(super) fn claim_known(&self, copy: &CopyInput) -> Option<Claim<'_>> {
        let (key, input) = self.known(copy)?;
        Some(self.claim_arc(key, input).0)
    }

    /// Claims as `claim` does for a contig whose windows copy a cluster reference: by its key
    /// when a class of the key is known, else by `input` or the input `read` gives, which then
    /// teaches the key. The outcome is the one its bases would give.
    pub(super) fn claim_copy(
        &self,
        copy: CopyInput,
        input: Option<ContigInput>,
        read: impl FnOnce() -> Option<ContigInput>,
    ) -> Claim<'_> {
        if let Some((key, input)) = self.known(&copy) {
            return self.claim_arc(key, input).0;
        }
        let Some(input) = input.or_else(read) else {
            return Claim::own();
        };
        let key = hash_of(&input);
        let (claim, class) = self.claim_owned(key, input);
        if let Some(class) = class {
            self.learn(copy, key, &class);
        }
        claim
    }

    /// Claims by `copy` alone, reading nothing: its class holds the contigs of an equal key,
    /// whose bases are equal, and never one claimed by its bases.
    pub(super) fn claim_key(&self, copy: CopyInput) -> Claim<'_> {
        self.claim(ContigInput::keyed(copy))
    }

    /// Keeps that `copy` leads to the class of `input` with hash `key`, while that class lasts
    /// and the key fits the budget. Lock order is always `classes` shard then `copies` shard.
    fn learn(&self, copy: CopyInput, key: u64, input: &Arc<ContigInput>) {
        let hash = hash_of(&copy);
        let copy_shard = &self.copies_shards()[shard_of(hash)];
        if self.has_copies.load(Ordering::Relaxed)
            && read_lock(copy_shard)
                .find(hash, |learned| learned.copy == copy)
                .is_some()
        {
            return;
        }
        let bytes = copy.bytes();
        let mut classes = write_lock(&self.classes_shards()[shard_of(key)]);
        let list = classes.get_mut(&key);
        let Some(class) =
            list.and_then(|list| (list.iter_mut()).find(|class| Arc::ptr_eq(&class.input, input)))
        else {
            return;
        };
        let mut copies = write_lock(copy_shard);
        if copies.find(hash, |learned| learned.copy == copy).is_some() {
            return;
        }
        if !self.reserve(bytes) {
            return;
        }
        let learned = Learned {
            copy,
            hash,
            key,
            input: Arc::downgrade(input),
        };
        copies.insert_unique(hash, learned, |learned| learned.hash);
        self.has_copies.store(true, Ordering::Relaxed);
        class.copies.push(hash);
    }

    /// Records a claim outcome in `counts` and wraps it as a `Claim`.
    fn finish_claim<'r>(
        &'r self,
        input: Option<Arc<ContigInput>>,
        kind: ClaimKind<'r>,
        class: Option<Arc<ContigInput>>,
    ) -> (Claim<'r>, Option<Arc<ContigInput>>) {
        let slot = match kind {
            ClaimKind::Lead(_) => Some(0),
            ClaimKind::Hit(_) => Some(1),
            ClaimKind::Busy => Some(2),
            ClaimKind::Own => Some(3),
            ClaimKind::Proven(_) | ClaimKind::ProvenOne(_, _) => None,
        };
        if let Some(slot) = slot {
            self.counts[slot].fetch_add(1, Ordering::Relaxed);
        }
        let claim = Claim {
            input,
            kind,
            base: 0,
            empty: None,
            length: None,
            copied: Vec::new(),
        };
        (claim, class)
    }

    /// Claims the class of an already-shared `input` with hash `key`, matching by pointer first.
    fn claim_arc(
        &self,
        key: u64,
        input: Arc<ContigInput>,
    ) -> (Claim<'_>, Option<Arc<ContigInput>>) {
        let shard = &self.classes_shards()[shard_of(key)];
        {
            let classes = read_lock(shard);
            if let Some(list) = classes.get(&key) {
                for class in list {
                    if Arc::ptr_eq(&class.input, &input) {
                        let kind = match &class.done {
                            Some(done) => ClaimKind::Hit(done.clone()),
                            None => ClaimKind::Busy,
                        };
                        let found = class.input.clone();
                        let kept = matches!(kind, ClaimKind::Busy).then(|| input.clone());
                        drop(classes);
                        return self.finish_claim(kept, kind, Some(found));
                    }
                }
            }
        }
        self.claim_miss(key, input)
    }

    /// Claims the class of `input` with hash `key`, avoiding `Arc` allocation on hits and running
    /// multi-KB base comparisons outside the shard lock.
    fn claim_owned(&self, key: u64, input: ContigInput) -> (Claim<'_>, Option<Arc<ContigInput>>) {
        let shard = &self.classes_shards()[shard_of(key)];
        let tiny = input.copied.is_some();
        let mut single: Option<(Arc<ContigInput>, Option<Arc<Reused>>)> = None;
        let mut extra: Vec<(Arc<ContigInput>, Option<Arc<Reused>>)> = Vec::new();
        {
            let classes = read_lock(shard);
            if let Some(list) = classes.get(&key) {
                if tiny {
                    for class in list {
                        if *class.input == input {
                            let kind = match &class.done {
                                Some(done) => ClaimKind::Hit(done.clone()),
                                None => ClaimKind::Busy,
                            };
                            let found = class.input.clone();
                            let kept = matches!(kind, ClaimKind::Busy).then(|| found.clone());
                            drop(classes);
                            return self.finish_claim(kept, kind, Some(found));
                        }
                    }
                } else if list.len() == 1 {
                    single = Some((list[0].input.clone(), list[0].done.clone()));
                } else {
                    extra.extend(list.iter().map(|c| (c.input.clone(), c.done.clone())));
                }
            }
        }
        let mut checked: Vec<Arc<ContigInput>> = Vec::new();
        for (cand, done) in single.into_iter().chain(extra.drain(..)) {
            if *cand == input {
                let kind = match done {
                    Some(done) => ClaimKind::Hit(done),
                    None => ClaimKind::Busy,
                };
                let kept = matches!(kind, ClaimKind::Busy).then(|| cand.clone());
                return self.finish_claim(kept, kind, Some(cand));
            }
            checked.push(cand);
        }
        self.claim_insert(key, Arc::new(input), checked, extra)
    }

    /// Fallback when `claim_arc` misses the fast pointer check.
    fn claim_miss(
        &self,
        key: u64,
        input: Arc<ContigInput>,
    ) -> (Claim<'_>, Option<Arc<ContigInput>>) {
        let shard = &self.classes_shards()[shard_of(key)];
        let mut single: Option<(Arc<ContigInput>, Option<Arc<Reused>>)> = None;
        let mut extra: Vec<(Arc<ContigInput>, Option<Arc<Reused>>)> = Vec::new();
        {
            let classes = read_lock(shard);
            if let Some(list) = classes.get(&key) {
                if list.len() == 1 {
                    single = Some((list[0].input.clone(), list[0].done.clone()));
                } else {
                    extra.extend(list.iter().map(|c| (c.input.clone(), c.done.clone())));
                }
            }
        }
        let mut checked: Vec<Arc<ContigInput>> = Vec::new();
        for (cand, done) in single.into_iter().chain(extra.drain(..)) {
            if *cand == *input {
                let kind = match done {
                    Some(done) => ClaimKind::Hit(done),
                    None => ClaimKind::Busy,
                };
                let kept = matches!(kind, ClaimKind::Busy).then(|| cand.clone());
                return self.finish_claim(kept, kind, Some(cand));
            }
            checked.push(cand);
        }
        self.claim_insert(key, input, checked, extra)
    }

    /// Miss path: acquires shard write lock, re-checks concurrent inserts outside the lock, then
    /// inserts a new `Lead` within budget.
    fn claim_insert(
        &self,
        key: u64,
        input: Arc<ContigInput>,
        mut checked: Vec<Arc<ContigInput>>,
        mut extra: Vec<(Arc<ContigInput>, Option<Arc<Reused>>)>,
    ) -> (Claim<'_>, Option<Arc<ContigInput>>) {
        let shard = &self.classes_shards()[shard_of(key)];
        loop {
            {
                let mut classes = write_lock(shard);
                if let Some(list) = classes.get(&key) {
                    for class in list {
                        if Arc::ptr_eq(&class.input, &input) {
                            let kind = match &class.done {
                                Some(done) => ClaimKind::Hit(done.clone()),
                                None => ClaimKind::Busy,
                            };
                            let found = class.input.clone();
                            let kept = matches!(kind, ClaimKind::Busy).then(|| found.clone());
                            drop(classes);
                            return self.finish_claim(kept, kind, Some(found));
                        }
                        if !checked.iter().any(|seen| Arc::ptr_eq(seen, &class.input)) {
                            extra.push((class.input.clone(), class.done.clone()));
                        }
                    }
                }
                if extra.is_empty() {
                    let (kind, class) = if self.reserve(class_bytes(&input)) {
                        let class = Class {
                            input: input.clone(),
                            done: None,
                            copies: Vec::new(),
                            cluster: None,
                        };
                        classes.entry(key).or_default().push(class);
                        let lead = ClaimKind::Lead(Lead {
                            reuse: self,
                            key,
                            input: input.clone(),
                            filled: false,
                            cluster: None,
                        });
                        (lead, Some(input.clone()))
                    } else {
                        (ClaimKind::Own, None)
                    };
                    drop(classes);
                    let kept = (!input.bases.is_empty()).then_some(input);
                    return self.finish_claim(kept, kind, class);
                }
            }
            for (cand, done) in extra.drain(..) {
                if *cand == *input {
                    let kind = match done {
                        Some(done) => ClaimKind::Hit(done),
                        None => ClaimKind::Busy,
                    };
                    let kept = matches!(kind, ClaimKind::Busy).then(|| cand.clone());
                    return self.finish_claim(kept, kind, Some(cand));
                }
                checked.push(cand);
            }
        }
    }

    /// Removes the class of a lead that gave no result with its copy keys, so a later contig can
    /// lead it. Drops the class shard lock before pruning copy shards to keep lock depth 1.
    fn forget(&self, key: u64, input: &Arc<ContigInput>) {
        let Some(class_shards) = self.classes.get() else {
            return;
        };
        let removed_copies = {
            let mut classes = write_lock(&class_shards[shard_of(key)]);
            let Some(list) = classes.get_mut(&key) else {
                return;
            };
            let Some(at) = list
                .iter()
                .position(|class| Arc::ptr_eq(&class.input, input))
            else {
                return;
            };
            let class = list.remove(at);
            if list.is_empty() {
                classes.remove(&key);
            }
            class.copies
        };
        self.free(class_bytes(input) + self.forget_copies(key, input, removed_copies));
    }

    /// Removes the copy keys of these `hashes` that lead to the removed class of `input` with
    /// hash `key`, and gives the bytes they held.
    fn forget_copies(&self, key: u64, input: &Arc<ContigInput>, hashes: Vec<u64>) -> usize {
        let Some(copy_shards) = self.copies.get() else {
            return 0;
        };
        let mut freed = 0;
        for hash in hashes {
            let mut copies = write_lock(&copy_shards[shard_of(hash)]);
            let found = copies.find_entry(hash, |learned| {
                learned.key == key && std::ptr::eq(learned.input.as_ptr(), Arc::as_ptr(input))
            });
            if let Ok(found) = found {
                freed += found.remove().0.copy.bytes();
            }
        }
        freed
    }
}

/// The hash that nominates a class of inputs or finds a copy key.
fn hash_of(value: &impl std::hash::Hash) -> u64 {
    foldhash::fast::FixedState::default().hash_one(value)
}

/// Bytes of the capacity of `items`.
fn capacity_bytes<T>(items: &Vec<T>) -> usize {
    items.capacity() * size_of::<T>()
}

/// A contig's place in the reuse of its search, with the bases read for its key so they are
/// not read again, or the anchors of its windows once all of them were proven empty, and the
/// bases of the contig once its claim looked them up.
pub(super) struct Claim<'r> {
    pub input: Option<Arc<ContigInput>>,
    pub kind: ClaimKind<'r>,
    pub base: u64,
    pub empty: Option<Vec<(Range<u64>, usize)>>,
    pub length: Option<u64>,
    /// Per-window copied reference spans for populating `ExactReuse::empties` on round 1.
    pub copied: Vec<Option<CopySpan>>,
}

impl Claim<'_> {
    /// A contig that does not take part in reuse.
    pub fn own() -> Self {
        Self {
            input: None,
            kind: ClaimKind::Own,
            base: 0,
            empty: None,
            length: None,
            copied: Vec::new(),
        }
    }

    /// A contig whose windows `empty` were all proven empty, with their anchors, before any
    /// read: `prepare` short-circuits it without building a `ContigJob` or entering alignment.
    pub fn proven(empty: Vec<(Range<u64>, usize)>) -> Self {
        Self {
            kind: ClaimKind::Proven(empty),
            ..Self::own()
        }
    }

    /// A single-window contig already proven empty, kept inline without heap allocation.
    pub fn proven_one(range: Range<u64>, anchors: usize) -> Self {
        Self {
            kind: ClaimKind::ProvenOne(range, anchors),
            ..Self::own()
        }
    }

    /// A contig directly answered by a lifted reference-coordinate leader.
    pub fn hit(done: Arc<Reused>) -> Self {
        Self {
            kind: ClaimKind::Hit(done),
            ..Self::own()
        }
    }
}

pub(super) enum ClaimKind<'r> {
    /// Another contig with this input was aligned: its result.
    Hit(Arc<Reused>),
    /// All windows of this contig were already proven empty with their anchor counts.
    Proven(Vec<(Range<u64>, usize)>),
    /// A single window already proven empty with its anchor count (stack-only fast path).
    ProvenOne(Range<u64>, usize),
    /// This contig aligns the class and gives its result to the others.
    Lead(Lead<'r>),
    /// Another contig aligns this input now; this one may wait for it.
    Busy,
    /// This contig is aligned on its own.
    Own,
}

/// The duty to align a class. A lead dropped without a result frees the class.
pub(super) struct Lead<'r> {
    reuse: &'r ExactReuse,
    key: u64,
    input: Arc<ContigInput>,
    filled: bool,
    cluster: Option<u64>,
}

impl Lead<'_> {
    /// Ties the class to the cluster `cluster` of its contig when its windows hold only a part of
    /// the contig: contigs of other clusters are cut elsewhere, so only whole ones are shared.
    pub fn tie(&mut self, cluster: Option<u64>) {
        let whole = self.input.at_start && self.input.at_end == [true];
        self.cluster = cluster.filter(|_| !whole);
    }

    /// Keeps the result of a closed contig for its class, within the budget. Bases-claimed empty
    /// contigs cap at half the budget so unique-SNP empty windows cannot starve non-empty hits.
    pub fn fill(mut self, reused: Reused) {
        let bytes = reused.bytes();
        let reuse = self.reuse;
        let cap =
            if reuse.is_selective() && self.input.copied.is_none() && reused.fragments.is_empty() {
                reuse.budget / 8
            } else {
                reuse.budget
            };
        let mut classes = write_lock(&reuse.classes_shards()[shard_of(self.key)]);
        let list = classes.get_mut(&self.key);
        let class = list.and_then(|list| {
            (list.iter_mut()).find(|class| Arc::ptr_eq(&class.input, &self.input))
        });
        if let Some(class) = class
            && reuse.reserve_within(bytes, cap)
        {
            class.done = Some(Arc::new(reused));
            class.cluster = self.cluster;
            self.filled = true;
        }
    }
}

impl Drop for Lead<'_> {
    fn drop(&mut self) {
        if !self.filled {
            self.reuse.forget(self.key, &self.input);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn input(bases: &[u8]) -> ContigInput {
        let span = 0..bases.len() as u64;
        ContigInput {
            at_start: false,
            spans: vec![span],
            at_end: vec![false],
            copied: None,
            proven: Vec::new(),
            bases: vec![bases.to_vec()],
        }
    }

    fn reused() -> Reused {
        Reused {
            base: 10,
            prepare_work: AlignWork::default(),
            reach: None,
            prepared_bytes: 0,
            fragments: Vec::new(),
            charges: Vec::new(),
            finish_work: AlignWork::default(),
            needed: 0,
        }
    }

    /// The first claim leads, an equal input waits while it runs and hits once it is done; a
    /// dropped lead frees its class, and a different input never shares one.
    #[test]
    fn claims_exact_classes() {
        let reuse = ExactReuse::new(1 << 20);
        let ClaimKind::Lead(lead) = reuse.claim(input(b"ACGT")).kind else {
            panic!("the first claim leads");
        };
        assert!(matches!(reuse.claim(input(b"ACGT")).kind, ClaimKind::Busy));
        assert!(matches!(
            reuse.claim(input(b"ACGA")).kind,
            ClaimKind::Lead(_)
        ));
        let ending = ContigInput {
            at_end: vec![true],
            ..input(b"ACGT")
        };
        assert!(matches!(reuse.claim(ending).kind, ClaimKind::Lead(_)));
        lead.fill(reused());
        assert!(matches!(
            reuse.claim(input(b"ACGT")).kind,
            ClaimKind::Hit(_)
        ));
        let ClaimKind::Lead(dropped) = reuse.claim(input(b"TTTT")).kind else {
            panic!("a new input leads");
        };
        drop(dropped);
        assert!(matches!(
            reuse.claim(input(b"TTTT")).kind,
            ClaimKind::Lead(_)
        ));
        let full = ExactReuse::new(8);
        assert!(matches!(full.claim(input(b"ACGT")).kind, ClaimKind::Own));
        let counts = reuse.counts();
        assert_eq!((counts.leads, counts.hits, counts.busy), (5, 1, 1));
    }

    /// A copy key of its own for each `cluster`.
    fn copy(cluster: u64) -> CopyInput {
        CopyInput {
            at_start: false,
            spans: std::iter::once(0..4).collect(),
            at_end: vec![false],
            key: ExactKey {
                cluster,
                copies: Vec::new(),
            },
        }
    }

    /// A new copy key claims by its bases and learns its class; a later claim of the key takes
    /// that class without reading, also once the lead dropped it, and the counts match bases.
    #[test]
    fn keys_skip_reads() {
        let reuse = ExactReuse::new(1 << 20);
        let unread = || -> Option<ContigInput> { panic!("a known key reads no bases") };
        let first = reuse.claim_copy(copy(7), Some(input(b"ACGT")), unread);
        let ClaimKind::Lead(lead) = first.kind else {
            panic!("the first claim leads");
        };
        assert!(reuse.knows(&copy(7)) && !reuse.knows(&copy(8)));
        let busy = reuse.claim_copy(copy(7), None, unread);
        assert!(matches!(busy.kind, ClaimKind::Busy));
        assert_eq!(busy.input.as_deref(), Some(&input(b"ACGT")));
        lead.fill(reused());
        assert!(matches!(
            reuse.claim_copy(copy(7), None, unread).kind,
            ClaimKind::Hit(_)
        ));
        assert!(matches!(
            reuse.claim(input(b"ACGT")).kind,
            ClaimKind::Hit(_)
        ));
        // Another key with equal bases finds the class by its bases.
        let read = || Some(input(b"ACGT"));
        assert!(matches!(
            reuse.claim_copy(copy(8), None, read).kind,
            ClaimKind::Hit(_)
        ));
        let ClaimKind::Lead(dropped) = reuse.claim_copy(copy(9), Some(input(b"TTTT")), unread).kind
        else {
            panic!("a new input leads");
        };
        drop(dropped);
        let held = reuse.claim_copy(copy(9), None, || Some(input(b"TTTT")));
        assert!(
            matches!(held.kind, ClaimKind::Lead(_)),
            "a freed class is led again"
        );
        let counts = reuse.counts();
        assert_eq!((counts.leads, counts.hits, counts.busy), (3, 3, 1));
    }

    /// A dropped lead takes the copy keys of its class along and gives back every byte.
    #[test]
    fn forgotten_keys_pruned() {
        let reuse = ExactReuse::new(1 << 20);
        let ClaimKind::Lead(lead) = reuse
            .claim_copy(copy(7), Some(input(b"ACGT")), || None)
            .kind
        else {
            panic!("the first claim leads");
        };
        let busy = reuse.claim_copy(copy(8), None, || Some(input(b"ACGT")));
        assert!(matches!(busy.kind, ClaimKind::Busy));
        assert!(reuse.knows(&copy(7)) && reuse.knows(&copy(8)));
        let bytes = class_bytes(&input(b"ACGT")) + 2 * copy(7).bytes();
        assert_eq!(reuse.held.load(Ordering::Relaxed), bytes);
        drop((busy, lead));
        assert_eq!((reuse.copies_len(), reuse.classes_len()), (0, 0));
        assert_eq!(reuse.held.load(Ordering::Relaxed), 0);
        assert!(!reuse.knows(&copy(7)));
    }

    /// A decided cluster takes along its copy keys, the classes that these alone claim and every
    /// contig that aligned nothing, while aligned classes claimed by bases stay for contigs of
    /// other clusters that hold the same bases, as does a class that is still being aligned.
    #[test]
    fn bases_outlive_clusters() {
        let reuse = ExactReuse::new(1 << 20);
        let aligned = || Reused {
            fragments: vec![crate::test_support::fragment(0, &[(0, 4)], "4=")],
            ..reused()
        };
        let lead = |claim: Claim<'_>, done: Reused| match claim.kind {
            ClaimKind::Lead(lead) => lead.fill(done),
            _ => panic!("the first claim leads"),
        };
        let first = reuse.claim_copy(copy(7), Some(input(b"ACGT")), || None);
        lead(first, aligned());
        lead(reuse.claim(input(b"TTTT")), reused());
        lead(reuse.claim_key(copy(7)), aligned());
        lead(reuse.claim_key(copy(8)), aligned());
        // A part of a contig goes with its cluster; a whole contig and that of another one stay.
        let whole = |bases| ContigInput {
            at_start: true,
            at_end: vec![true],
            ..input(bases)
        };
        let tied = [
            (input(b"CCCC"), 7),
            (input(b"CCCA"), 8),
            (whole(b"CCCC"), 7),
        ];
        for (input, cluster) in tied {
            let ClaimKind::Lead(mut lead) = reuse.claim(input).kind else {
                panic!("the first claim leads");
            };
            lead.tie(Some(cluster));
            lead.fill(aligned());
        }
        let open = reuse.claim(input(b"GGGG"));
        reuse.forget_cluster(7);
        assert!(!reuse.knows(&copy(7)));
        let hits = |claim: Claim<'_>| matches!(claim.kind, ClaimKind::Hit(_));
        assert!(hits(reuse.claim(input(b"ACGT"))) && hits(reuse.claim_key(copy(8))));
        assert!(matches!(reuse.claim(input(b"GGGG")).kind, ClaimKind::Busy));
        drop(open);
        assert!(hits(reuse.claim(input(b"CCCA"))) && hits(reuse.claim(whole(b"CCCC"))));
        assert!(!hits(reuse.claim(input(b"CCCC"))));
        let kept = 3 * class_bytes(&input(b"ACGT")) + class_bytes(&ContigInput::keyed(copy(8)));
        let held = kept + 4 * aligned().bytes();
        assert_eq!(reuse.held.load(Ordering::Relaxed), held);
        assert!(!hits(reuse.claim(input(b"TTTT"))) && !hits(reuse.claim_key(copy(7))));
    }

    /// Copy keys are kept only while they fit the budget, which the reuse never passes, and
    /// a key not kept still claims its class by the bases.
    #[test]
    fn keys_within_budget() {
        let budget = class_bytes(&input(b"ACGT")) + reused().bytes() + 3 * copy(0).bytes();
        let reuse = ExactReuse::new(budget);
        let read = || Some(input(b"ACGT"));
        let ClaimKind::Lead(lead) = reuse.claim_copy(copy(0), None, read).kind else {
            panic!("the first claim leads");
        };
        lead.fill(reused());
        for cluster in 1..100 {
            let claim = reuse.claim_copy(copy(cluster), None, read);
            assert!(matches!(claim.kind, ClaimKind::Hit(_)));
            assert!(reuse.held.load(Ordering::Relaxed) <= budget);
        }
        assert_eq!(reuse.copies_len(), 3);
        assert_eq!(reuse.held.load(Ordering::Relaxed), budget);
        assert!(reuse.knows(&copy(2)) && !reuse.knows(&copy(3)));
        let late = reuse.claim_copy(copy(50), None, read);
        assert!(matches!(late.kind, ClaimKind::Hit(_)));
    }

    /// A release lets go of every class and copy key and keeps the counts; a lead from before
    /// it ends without effect, and the next claim leads again.
    #[test]
    fn release_keeps_counts() {
        let reuse = ExactReuse::new(1 << 20);
        let ClaimKind::Lead(lead) = reuse
            .claim_copy(copy(7), Some(input(b"ACGT")), || None)
            .kind
        else {
            panic!("the first claim leads");
        };
        lead.fill(reused());
        assert!(matches!(
            reuse.claim(input(b"ACGT")).kind,
            ClaimKind::Hit(_)
        ));
        let ClaimKind::Lead(open) = reuse.claim(input(b"TTTT")).kind else {
            panic!("a new input leads");
        };
        let counts = reuse.counts();
        reuse.release();
        assert_eq!(reuse.counts(), counts);
        assert_eq!((reuse.classes_len(), reuse.copies_len()), (0, 0));
        assert_eq!(reuse.held.load(Ordering::Relaxed), 0);
        assert!(!reuse.knows(&copy(7)));
        open.fill(reused());
        assert_eq!(reuse.held.load(Ordering::Relaxed), 0);
        assert!(matches!(
            reuse.claim(input(b"ACGT")).kind,
            ClaimKind::Lead(_)
        ));
    }

    /// Binary search in `ContigInput::bases_of` finds kept windows and skips empty proven slots.
    #[test]
    fn bases_binary_search() {
        let ci = ContigInput {
            at_start: false,
            spans: vec![0..4, 10..14, 30..34],
            at_end: vec![false, false, true],
            copied: None,
            proven: vec![(1, 5)],
            bases: vec![b"ACGT".to_vec(), Vec::new(), b"TTTT".to_vec()],
        };
        assert_eq!(ci.bases_of(&(100..104), 100), Some(b"ACGT".as_slice()));
        assert_eq!(ci.bases_of(&(110..114), 100), None);
        assert_eq!(ci.bases_of(&(130..134), 100), Some(b"TTTT".as_slice()));
        assert_eq!(ci.bases_of(&(100..105), 100), None);
        assert_eq!(ci.bases_of(&(50..54), 100), None);
    }

    /// Cached empty spans respect the budget, deduplicate and free every byte on release.
    #[test]
    fn empty_cache_bounded() {
        let budget = 4 * EMPTY_BYTES;
        let reuse = ExactReuse::new(budget);
        let span = |start: u64| CopySpan {
            cluster: 3,
            reverse: false,
            start,
            end: start + 1_000,
        };
        for i in 0..10u64 {
            let kept = reuse.cache_empty(span(i * 1_000), i as usize);
            assert_eq!(kept, i < 4);
            assert!(reuse.held_bytes() <= budget);
        }
        assert_eq!(reuse.empties_len(), 4);
        assert!(reuse.cache_empty(span(0), 0));
        assert_eq!(reuse.held_bytes(), budget);
        for i in 0..10u64 {
            assert_eq!(
                reuse.empty_anchors(span(i * 1_000)),
                (i < 4).then_some(i as usize)
            );
        }
        reuse.release();
        assert_eq!((reuse.empties_len(), reuse.held_bytes()), (0, 0));
        assert_eq!(reuse.empty_anchors(span(0)), None);
    }

    /// Reference-tile anchor cache gates builds behind `TILE_HOT_THRESHOLD` touches, skips
    /// `load` on sparse tiles, stays within `tile_budget`, and clears cache + sketch on release.
    #[test]
    fn tile_cache_bounded() {
        use crate::test_support::{random_bases, rng};
        let mut random = rng(0x711e_ca5e);
        let query_bases = random_bases(&mut random, 1_542);
        let config = AlignStageConfig::default();
        let query = PreparedQuery::new(&query_bases, false, &config).unwrap();
        let tile = vec![0u8; 256]; // 1,024 packed A bases
        let packed = TileBytes::from(tile);
        let one_bytes = TILE_OVERHEAD
            + TileAnchors::build(&query.table, query.low.as_ref(), &packed, 1_024)
                .unwrap()
                .bytes();
        // `tile_budget = budget / 4`, so `budget = 4 * (3 * one_bytes)` fits exactly 3 tiles.
        let budget = 4 * 3 * one_bytes;
        let reuse = ExactReuse::new(budget);
        let loads = AtomicUsize::new(0);
        // Sparse 1..3-touch tiles never call `load` and never allocate `TileAnchors`.
        for tile_idx in 100..120usize {
            for touch in 1..TILE_HOT_THRESHOLD {
                let got =
                    reuse.prove_tile_empty(1, tile_idx, &query, &config, 10..200, false, || {
                        loads.fetch_add(1, Ordering::Relaxed);
                        Some((1, 1_024, 1_024, packed.clone()))
                    });
                assert_eq!(got, None, "tile {tile_idx} touch {touch}");
            }
        }
        assert_eq!((reuse.tiles_len(), loads.load(Ordering::Relaxed)), (0, 0));
        // Hot tiles build on the `TILE_HOT_THRESHOLD`-th miss up to `tile_budget` (3 tiles).
        for tile_idx in 0..8usize {
            for touch in 1..=TILE_HOT_THRESHOLD {
                let got =
                    reuse.prove_tile_empty(1, tile_idx, &query, &config, 10..200, false, || {
                        loads.fetch_add(1, Ordering::Relaxed);
                        Some((1, 1_024, 1_024, packed.clone()))
                    });
                let expect = (touch == TILE_HOT_THRESHOLD && tile_idx < 3).then_some(0);
                assert_eq!(got, expect, "tile {tile_idx} touch {touch}");
                assert!(reuse.held_bytes() <= budget);
            }
        }
        assert_eq!(reuse.tiles_len(), 3);
        assert_eq!(loads.load(Ordering::Relaxed), 3);
        // Repeated lookup of an indexed tile (both strands) hits without calling `load`.
        for reverse in [false, true] {
            let got = reuse.prove_tile_empty(1, 0, &query, &config, 17..311, reverse, || {
                panic!("cached tile must not reload")
            });
            assert_eq!(got, Some(0));
        }
        reuse.release();
        assert_eq!((reuse.tiles_len(), reuse.held_bytes()), (0, 0));
        assert_eq!(reuse.tile_held.load(Ordering::Relaxed), 0);
        // Release also clears the touch sketch so a 1-touch tile after release does not load.
        let after = reuse.prove_tile_empty(1, 0, &query, &config, 10..200, false, || {
            panic!("released tile must require hot touches again")
        });
        assert_eq!(after, None);
    }

    /// Hot tiles populate `TileAnchors` after `TILE_HOT_THRESHOLD` touches, prove empty windows
    /// with exact anchor counts on both strands, and decline windows that contain a query hit.
    #[test]
    fn hot_tile_strands() {
        use crate::seeds::{base_code, reverse_complement};
        use crate::test_support::{random_bases, rng};
        let mut random = rng(0x407_711e);
        let query_bases = random_bases(&mut random, 1_542);
        let config = AlignStageConfig::default();
        let query = PreparedQuery::new(&query_bases, false, &config).unwrap();
        let mut tile = random_bases(&mut random, 4_096);
        // Isolated 17-mer anchor on forward strand (empty window, non-zero anchor count).
        tile[600..617].copy_from_slice(&query_bases[200..217]);
        // Isolated 17-mer anchor on reverse strand.
        let rc_anchor = reverse_complement(&query_bases[500..517]);
        tile[1_800..1_817].copy_from_slice(&rc_anchor);
        // Full query hit in upper half of the same tile must NOT be proven empty.
        tile[2_200..2_200 + query_bases.len()].copy_from_slice(&query_bases);
        let mut packed = vec![0u8; tile.len().div_ceil(4)];
        for (i, &b) in tile.iter().enumerate() {
            packed[i / 4] |= base_code(b).unwrap_or(0) << (2 * (i % 4));
        }
        let packed = TileBytes::from(packed);
        let reuse = ExactReuse::new(1 << 20);
        let loads = AtomicUsize::new(0);
        for touch in 1..TILE_HOT_THRESHOLD {
            let got = reuse.prove_tile_empty(9, 2, &query, &config, 400..1_200, false, || {
                loads.fetch_add(1, Ordering::Relaxed);
                Some((9, 4_096, tile.len(), packed.clone()))
            });
            assert_eq!(got, None, "cold touch {touch}");
        }
        assert_eq!((loads.load(Ordering::Relaxed), reuse.tiles_len()), (0, 0));
        // 4th touch builds `TileAnchors` once and proves the forward window empty.
        let fwd_expected = super::super::window::prove_bases(&tile[400..1_200], &query, &config);
        let fwd = reuse.prove_tile_empty(9, 2, &query, &config, 400..1_200, false, || {
            loads.fetch_add(1, Ordering::Relaxed);
            Some((9, 4_096, tile.len(), packed.clone()))
        });
        assert!(
            fwd.is_some() && fwd == fwd_expected,
            "{fwd:?} vs {fwd_expected:?}"
        );
        assert_eq!((loads.load(Ordering::Relaxed), reuse.tiles_len()), (1, 1));
        // Reverse-strand empty window hits cached `TileAnchors` with exact parity and 0 loads.
        let rev_bases = reverse_complement(&tile[1_500..2_100]);
        let rev_expected = super::super::window::prove_bases(&rev_bases, &query, &config);
        let rev = reuse.prove_tile_empty(9, 2, &query, &config, 1_500..2_100, true, || {
            panic!("cached tile must not reload")
        });
        assert!(
            rev.is_some() && rev == rev_expected,
            "{rev:?} vs {rev_expected:?}"
        );
        // Window spanning the real query hit must return `None` on both strands.
        let hit = reuse.prove_tile_empty(9, 2, &query, &config, 2_100..3_900, false, || {
            panic!("cached tile must not reload")
        });
        assert_eq!(hit, None);
    }

    /// Concurrent sharded claims, fills and forgets stay strictly within budget and release clean.
    #[test]
    fn sharded_concurrent_claims() {
        use rayon::prelude::*;
        let budget = 64 << 10;
        let reuse = ExactReuse::new(budget);
        (0..256u64).into_par_iter().for_each(|id| {
            let seq = format!("{:032}", id % 32).into_bytes();
            let claim = reuse.claim(input(&seq));
            assert!(reuse.held_bytes() <= budget);
            if let ClaimKind::Lead(lead) = claim.kind {
                if id % 3 == 0 {
                    drop(lead);
                } else {
                    lead.fill(reused());
                }
            }
        });
        reuse.release();
        assert_eq!(
            (reuse.classes_len(), reuse.copies_len(), reuse.held_bytes()),
            (0, 0, 0)
        );
    }

    /// Group-mode reuse (`memory == 0`) uses tight caps and lazy shard tables allocate nothing
    /// until first use.
    #[test]
    fn group_budget_lazy() {
        let group = ExactReuse::for_search(0);
        let group_sel = ExactReuse::selective(0);
        assert_eq!(group.budget, GROUP_BUDGET);
        assert_eq!(group_sel.budget, GROUP_SELECTIVE);
        assert!(group.tile_budget <= GROUP_BUDGET / 4);
        assert!(group_sel.tile_budget <= GROUP_SELECTIVE / 4);
        assert_eq!(ExactReuse::for_search(16 << 30).budget, 256 << 20);
        assert_eq!(ExactReuse::selective(16 << 30).budget, 64 << 20);
        // Empty probes and release never allocate shard tables or the 8 KiB touch sketch.
        assert_eq!(
            group.empty_anchors(CopySpan {
                cluster: 0,
                reverse: false,
                start: 0,
                end: 100
            }),
            None
        );
        assert!(!group.knows(&copy(1)));
        group.release();
        assert!(group.classes.get().is_none());
        assert!(group.copies.get().is_none());
        assert!(group.empties.get().is_none());
        assert!(group.tiles.get().is_none());
        assert!(group.tile_touches.get().is_none());
    }

    /// Borrowed `CopyView` matches owned `ContigInput::keyed` and `CopyInput` hashes and equality
    /// without allocating.
    #[test]
    fn view_hashes_match() {
        let reuse = ExactReuse::new(1 << 20);
        let key = ExactKey {
            cluster: 42,
            copies: Vec::new(),
        };
        let spans = vec![0..800, 900..1_200];
        let at_end = vec![false, true];
        let copy = CopyInput {
            at_start: true,
            spans: spans.clone(),
            at_end: at_end.clone(),
            key: key.clone(),
        };
        let view = CopyView {
            at_start: true,
            spans: &spans,
            at_end: &at_end,
            key: &key,
        };
        assert_eq!(view.hash_copy(), hash_of(&copy));
        assert!(view.matches_copy(&copy));
        let owned = ContigInput::keyed(copy);
        assert_eq!(view.hash_keyed(), hash_of(&owned));
        assert!(view.matches_keyed(&owned));
        assert!(!reuse.has_copy(true, &spans, &at_end, &key));
        let ClaimKind::Lead(lead) = reuse.claim(owned).kind else {
            panic!("first claim leads");
        };
        assert!(reuse.has_copy(true, &spans, &at_end, &key));
        drop(lead);
        assert!(!reuse.has_copy(true, &spans, &at_end, &key));
    }

    #[test]
    fn certified_tiles_exact() {
        use crate::test_support::{random_bases, rng};
        let pack = |bases: &[u8]| -> TileBytes {
            let mut out = vec![0u8; bases.len().div_ceil(4)];
            for (idx, &b) in bases.iter().enumerate() {
                let code = match b {
                    b'A' => 0u8,
                    b'C' => 1,
                    b'G' => 2,
                    _ => 3,
                };
                out[idx / 4] |= code << (2 * (idx % 4));
            }
            TileBytes::from(out)
        };
        let mut random = rng(0xce27_711e);
        let query_bases = random_bases(&mut random, 400);
        let config = AlignStageConfig::default();
        let query = PreparedQuery::new(&query_bases, false, &config).unwrap();
        let t0 = random_bases(&mut random, 256);
        let t1 = random_bases(&mut random, 256);
        let t2 = random_bases(&mut random, 256);
        let tiles = [pack(&t0), pack(&t1), pack(&t2)];
        let reuse = ExactReuse::new(4 << 20);
        let mut loads = 0usize;
        let proved = reuse.prove_certified_tiles(7, 0..3, &query, &config, 600, |t| {
            loads += 1;
            Some((7, (t * 256) as u64, 256, tiles[t].clone()))
        });
        assert_eq!(proved, Some(0));
        assert_eq!(loads, 3);
        // Second call hits cached tiles and cached seams with zero tile loads.
        let again = reuse.prove_certified_tiles(7, 0..3, &query, &config, 600, |_| {
            loads += 1;
            None
        });
        assert_eq!(again, Some(0));
        assert_eq!(loads, 3);
        // A seam-straddling query k-mer between tiles 0 and 1 must reject certification.
        let mut s0 = t0.clone();
        let mut s1 = t1.clone();
        s0[256 - 7..].copy_from_slice(&query_bases[40..47]);
        s1[..8].copy_from_slice(&query_bases[47..55]);
        let seam_tiles = [pack(&s0), pack(&s1)];
        let rej = reuse.prove_certified_tiles(8, 0..2, &query, &config, 400, |t| {
            Some((8, (t * 256) as u64, 256, seam_tiles[t].clone()))
        });
        assert_eq!(rej, None);
    }
}
