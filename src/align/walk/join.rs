//! Joins short walks across the divergent pieces between them.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

// A walk is linked to its nearest walk on each side; only the pieces between are aligned, and
// the best run of links that reaches the join limits is kept.

use super::dense::Walk;
use super::ungapped::{oriented_alignment, walk_alignment};
use crate::align::BandConfig;
use crate::align::anchors::QueryTable;
use crate::align::cigar::{append_runs, counts};
use crate::align::kernel::{
    EndpointWorkspace, PathEnd, WfaWorkspace, affine_path, narrow_path, wfa_global,
};
use crate::align::{
    Alignment, AlignmentConfig, AlignmentError, EditCounts, EditRun, bases_match,
    bases_match_mask_u64,
};
use crate::{FastMap, fast_hasher};
use rayon::prelude::*;
use std::cmp::Reverse;
use std::hash::{Hash, Hasher};
use std::mem::size_of;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{PoisonError, RwLock, RwLockReadGuard, RwLockWriteGuard};

/// The least columns and identity a join must reach to be kept.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct JoinLimits {
    /// The fewest alignment columns of a join.
    pub min_columns: u64,
    /// The lowest identity of a join.
    pub min_identity: f64,
}

/// What the joins of one alignment window read: the query table, the band and the limits.
#[derive(Clone, Copy)]
pub struct JoinContext<'a> {
    /// The query and its anchor settings.
    pub table: &'a QueryTable,
    /// The scores and the drift a link may cross.
    pub band: BandConfig,
    /// The least columns and identity of a kept join.
    pub limits: JoinLimits,
}

/// Maximum scaled WFA penalty attempted on a gap piece before falling back to scalar DP.
const WFA_MAX_PENALTY: i32 = 512;

/// Maximum wavefront pool entries budgeted per window for gap pieces.
fn wfa_pool_cells(reach: usize) -> usize {
    ((reach + 1) * (reach + 1) / 16).max(4_096)
}

/// Bounded per-window lock-striped cache limits so parallel `joins_ahead` workers and the main
/// thread share aligned gaps while keeping memory strictly capped independent of walk count.
const GAP_CACHE_SHARDS: usize = 32;
const GAP_PAIR_SHARD_MAX_CAP: usize = 112;
const GAP_PAIR_SHARD_MAX_BUCKETS: usize = 128;
const GAP_PAIR_SHARD_RUNS_MAX: usize = 2_048;
const GAP_CONTENT_SHARD_MAX_CAP: usize = 56;
const GAP_CONTENT_SHARD_MAX_BUCKETS: usize = 64;
const GAP_CONTENT_SHARD_RUNS_MAX: usize = 1_024;
const NO_LINK: u32 = u32::MAX;
/// Walk count threshold from which `JoinScratch::prepare` sorts and precomputes links in parallel.
const PARALLEL_PREPARE_FROM: usize = 1_024;
/// Stack buffer capacity for small linked chains in `score_and_select` and `shrink_range`.
const STACK_CHAIN: usize = 64;

#[inline(always)]
fn limits_match(a: JoinLimits, b: JoinLimits) -> bool {
    a.min_columns == b.min_columns && a.min_identity.to_bits() == b.min_identity.to_bits()
}

#[derive(Clone, Copy)]
struct CachedPiece {
    part: Part,
    runs_start: u32,
    runs_len: u32,
}

#[derive(Clone, Copy)]
struct CachedContent {
    part: Part,
    before_idx: u32,
    next_idx: u32,
    runs_start: u32,
    /// Low 31 bits store `runs_len`; bit 31 stores the strand (`reverse`).
    runs_len_and_strand: u32,
}

impl CachedContent {
    #[inline(always)]
    fn new(
        part: Part,
        reverse: bool,
        before_idx: u32,
        next_idx: u32,
        runs_start: u32,
        runs_len: u32,
    ) -> Self {
        debug_assert!(runs_len < (1u32 << 31));
        Self {
            part,
            before_idx,
            next_idx,
            runs_start,
            runs_len_and_strand: runs_len | (u32::from(reverse) << 31),
        }
    }

    #[inline(always)]
    fn is_reverse(self) -> bool {
        (self.runs_len_and_strand >> 31) != 0
    }

    #[inline(always)]
    fn runs_len(self) -> usize {
        (self.runs_len_and_strand & 0x7fff_ffff) as usize
    }
}

#[derive(Default)]
struct PairShard {
    map: FastMap<(u32, u32), CachedPiece>,
    runs: Vec<EditRun>,
}

#[derive(Default)]
struct ContentShard {
    map: FastMap<u64, CachedContent>,
    runs: Vec<EditRun>,
}

#[inline(always)]
fn read_rw<T>(lock: &RwLock<T>) -> RwLockReadGuard<'_, T> {
    lock.read().unwrap_or_else(PoisonError::into_inner)
}

#[inline(always)]
fn write_rw<T>(lock: &RwLock<T>) -> RwLockWriteGuard<'_, T> {
    lock.write().unwrap_or_else(PoisonError::into_inner)
}

#[inline(always)]
fn pair_shard_index((before_idx, next_idx): (u32, u32)) -> usize {
    let packed = (u64::from(before_idx) << 32) | u64::from(next_idx);
    ((packed.wrapping_mul(0x9e37_79b9_7f4a_7c15)) >> 59) as usize
}

#[inline(always)]
fn content_shard_index(hash: u64) -> usize {
    ((hash >> 32) as usize) & (GAP_CACHE_SHARDS - 1)
}

#[inline(always)]
fn hash_gap_content(reverse: bool, query_piece: &[u8], contig_piece: &[u8]) -> u64 {
    let mut hasher = fast_hasher();
    reverse.hash(&mut hasher);
    query_piece.hash(&mut hasher);
    contig_piece.hash(&mut hasher);
    hasher.finish()
}

/// Checks whether the query bases of `table` starting at `start` equal `expected` with zero copies.
fn query_bases_eq(table: &QueryTable, start: u64, expected: &[u8]) -> bool {
    let query = table.query();
    let span = expected.len();
    if !table.circular() {
        let Some(start) = usize::try_from(start).ok() else {
            return false;
        };
        let Some(end) = start.checked_add(span) else {
            return false;
        };
        return query.get(start..end) == Some(expected);
    }
    if query.is_empty() {
        return false;
    }
    let mut pos = (start % query.len() as u64) as usize;
    let mut done = 0usize;
    while done < span {
        let count = (span - done).min(query.len() - pos);
        if query[pos..pos + count] != expected[done..done + count] {
            return false;
        }
        done += count;
        pos = 0;
    }
    true
}

/// Lock-striped window-shared bounded concurrent gap cache shared across `joins_ahead` workers
/// and the main thread. Stores both `(before_idx, next_idx)` pair entries and content-hashed
/// entries (verified byte-for-byte against `table` and `oriented`) within a fixed byte budget.
struct SharedGapCache {
    pairs: [RwLock<PairShard>; GAP_CACHE_SHARDS],
    content: [RwLock<ContentShard>; GAP_CACHE_SHARDS],
}

impl Default for SharedGapCache {
    fn default() -> Self {
        Self {
            pairs: std::array::from_fn(|_| RwLock::new(PairShard::default())),
            content: std::array::from_fn(|_| RwLock::new(ContentShard::default())),
        }
    }
}

impl SharedGapCache {
    fn budget_bytes() -> usize {
        GAP_CACHE_SHARDS
            * (map_budget::<(u32, u32), CachedPiece>(GAP_PAIR_SHARD_MAX_BUCKETS)
                + GAP_PAIR_SHARD_RUNS_MAX * size_of::<EditRun>()
                + map_budget::<u64, CachedContent>(GAP_CONTENT_SHARD_MAX_BUCKETS)
                + GAP_CONTENT_SHARD_RUNS_MAX * size_of::<EditRun>())
    }

    fn clear(&mut self) {
        for shard in &mut self.pairs {
            *shard.get_mut().unwrap_or_else(PoisonError::into_inner) = PairShard::default();
        }
        for shard in &mut self.content {
            *shard.get_mut().unwrap_or_else(PoisonError::into_inner) = ContentShard::default();
        }
    }

    #[cfg(test)]
    fn held_bytes(&self) -> usize {
        let pair_bytes: usize = self
            .pairs
            .iter()
            .map(|shard| {
                let s = read_rw(shard);
                map_held_bytes::<(u32, u32), CachedPiece>(s.map.capacity())
                    + s.runs.capacity() * size_of::<EditRun>()
            })
            .sum();
        let content_bytes: usize = self
            .content
            .iter()
            .map(|shard| {
                let s = read_rw(shard);
                map_held_bytes::<u64, CachedContent>(s.map.capacity())
                    + s.runs.capacity() * size_of::<EditRun>()
            })
            .sum();
        pair_bytes + content_bytes
    }

    #[inline]
    fn get_pair_part(&self, key: (u32, u32)) -> Option<Part> {
        let shard = read_rw(&self.pairs[pair_shard_index(key)]);
        shard.map.get(&key).map(|cached| cached.part)
    }

    fn append_pair_runs(
        &self,
        key: (u32, u32),
        runs: &mut Vec<EditRun>,
    ) -> Result<bool, AlignmentError> {
        let shard = read_rw(&self.pairs[pair_shard_index(key)]);
        let Some(&cached) = shard.map.get(&key) else {
            return Ok(false);
        };
        let start = cached.runs_start as usize;
        let end = start + cached.runs_len as usize;
        append_runs(runs, shard.runs[start..end].iter().copied())?;
        Ok(true)
    }

    fn insert_pair(&self, key: (u32, u32), part: Part, piece_runs: &[EditRun]) {
        if piece_runs.len() > GAP_PAIR_SHARD_RUNS_MAX {
            return;
        }
        let mut shard = write_rw(&self.pairs[pair_shard_index(key)]);
        if shard.map.contains_key(&key) {
            return;
        }
        let map_full = shard.map.len() == shard.map.capacity()
            && shard.map.capacity() >= GAP_PAIR_SHARD_MAX_CAP;
        if map_full || shard.runs.len() + piece_runs.len() > GAP_PAIR_SHARD_RUNS_MAX {
            shard.map.clear();
            shard.runs.clear();
        }
        let runs_start = shard.runs.len();
        let needed = runs_start + piece_runs.len();
        if needed > shard.runs.capacity() {
            let grow = shard
                .runs
                .capacity()
                .saturating_mul(2)
                .max(needed)
                .min(GAP_PAIR_SHARD_RUNS_MAX);
            shard.runs.reserve_exact(grow - runs_start);
        }
        shard.runs.extend_from_slice(piece_runs);
        shard.map.insert(
            key,
            CachedPiece {
                part,
                runs_start: runs_start as u32,
                runs_len: piece_runs.len() as u32,
            },
        );
    }

    #[allow(clippy::too_many_arguments)]
    fn get_content(
        &self,
        hash: u64,
        reverse: bool,
        walks: &[Walk],
        oriented: &[u8],
        table: &QueryTable,
        query_piece: &[u8],
        contig_piece: &[u8],
    ) -> Option<(Part, Vec<EditRun>)> {
        let shard = read_rw(&self.content[content_shard_index(hash)]);
        let &entry = shard.map.get(&hash)?;
        if entry.is_reverse() != reverse {
            return None;
        }
        let orig_before = *walks.get(entry.before_idx as usize)?;
        let orig_next = *walks.get(entry.next_idx as usize)?;
        if orig_before.strand.is_reverse() != reverse || orig_next.strand.is_reverse() != reverse {
            return None;
        }
        let orig_c_start =
            (orig_before.contig as usize).checked_add(orig_before.length as usize)?;
        let orig_c_end = orig_next.contig as usize;
        let orig_contig = oriented.get(orig_c_start..orig_c_end)?;
        if orig_contig != contig_piece {
            return None;
        }
        let qlen = table.query().len();
        if qlen == 0 {
            return None;
        }
        let orig_q_end = orig_before.query as usize + orig_before.length as usize;
        let orig_q_gap = (orig_next.query as usize + qlen - orig_q_end % qlen) % qlen;
        if orig_q_gap != query_piece.len() || !query_bases_eq(table, orig_q_end as u64, query_piece)
        {
            return None;
        }
        let start = entry.runs_start as usize;
        let end = start + entry.runs_len();
        Some((entry.part, shard.runs[start..end].to_vec()))
    }

    fn insert_content(
        &self,
        hash: u64,
        reverse: bool,
        before_idx: u32,
        next_idx: u32,
        part: Part,
        piece_runs: &[EditRun],
    ) {
        if piece_runs.len() > GAP_CONTENT_SHARD_RUNS_MAX {
            return;
        }
        let mut shard = write_rw(&self.content[content_shard_index(hash)]);
        if shard.map.contains_key(&hash) {
            return;
        }
        let map_full = shard.map.len() == shard.map.capacity()
            && shard.map.capacity() >= GAP_CONTENT_SHARD_MAX_CAP;
        if map_full || shard.runs.len() + piece_runs.len() > GAP_CONTENT_SHARD_RUNS_MAX {
            shard.map.clear();
            shard.runs.clear();
        }
        let runs_start = shard.runs.len();
        let needed = runs_start + piece_runs.len();
        if needed > shard.runs.capacity() {
            let grow = shard
                .runs
                .capacity()
                .saturating_mul(2)
                .max(needed)
                .min(GAP_CONTENT_SHARD_RUNS_MAX);
            shard.runs.reserve_exact(grow - runs_start);
        }
        shard.runs.extend_from_slice(piece_runs);
        shard.map.insert(
            hash,
            CachedContent::new(
                part,
                reverse,
                before_idx,
                next_idx,
                runs_start as u32,
                piece_runs.len() as u32,
            ),
        );
    }
}

fn map_budget<K, V>(max_buckets: usize) -> usize {
    max_buckets * (size_of::<(K, V)>() + 1) + 32
}

#[cfg(test)]
fn map_held_bytes<K, V>(cap: usize) -> usize {
    if cap == 0 {
        0
    } else {
        let buckets = if cap <= 3 {
            4
        } else {
            (cap * 8 / 7).next_power_of_two()
        };
        buckets * (size_of::<(K, V)>() + 1) + 32
    }
}

/// Reusable buffers of the joins of one window's walks.
#[derive(Default)]
pub struct JoinScratch {
    /// Precomputed `[backward, forward]` nearest walk index per walk (`NO_LINK` when none).
    links: Vec<[u32; 2]>,
    /// Monotonic atomic bitset marking walks in closed mutually linked components proven to have
    /// no qualifying run under `prepared_limits`.
    dead_walks: Vec<AtomicU64>,
    prepared_limits: JoinLimits,
    prepared_alignment: AlignmentConfig,
    /// The walks linked through one walk, in contig order.
    linked: Vec<u32>,
    parts: Vec<[Part; 2]>,
    matrix: EndpointWorkspace,
    wfa: WfaWorkspace,
    piece: Vec<u8>,
    /// Window-shared concurrent bounded cache of aligned gap pieces and edit runs.
    shared_gaps: SharedGapCache,
    #[cfg(test)]
    gap_alignments: u64,
    #[cfg(test)]
    gap_skipped: u64,
    #[cfg(test)]
    dead_skips: u64,
}

impl JoinScratch {
    /// The peak bytes `prepare` holds for `walks` walks: precomputed backward/forward link table
    /// plus temporary sort order during `prepare`, dead-component bitset, one set of linked walks,
    /// and one piece alignment of at most the reach on each side with its operations.
    pub fn bytes(walks: usize, context: &JoinContext<'_>) -> usize {
        let reach = reach(context) as usize;
        walks * 3 * size_of::<u32>()
            + walks.div_ceil(64) * size_of::<AtomicU64>()
            + walks.min(most_linked(context)) * (size_of::<u32>() + size_of::<[Part; 2]>())
            + EndpointWorkspace::budget_bytes(reach + 1)
            + WfaWorkspace::budget_bytes(reach, WFA_MAX_PENALTY, wfa_pool_cells(reach))
            + SharedGapCache::budget_bytes()
            + reach
            + 2 * reach * size_of::<EditRun>()
    }

    /// Precomputes every walk's nearest backward and forward links once for the window, in
    /// parallel for large windows. The piece matrix holds exactly what `bytes` priced.
    pub fn prepare(&mut self, walks: &[Walk], context: &JoinContext<'_>) {
        let key_start = |index: u32| {
            let walk = walks[index as usize];
            (walk.strand.is_reverse(), walk.contig, index)
        };
        let key_end = |index: u32| {
            let walk = walks[index as usize];
            (walk.strand.is_reverse(), walk.contig + walk.length, index)
        };
        // The buffers of the last window go first, so a window never holds two sets. The piece
        // matrix, at most the reach on each side, keeps buffers that already fit and frees the
        // others before it takes new ones.
        (
            self.links,
            self.dead_walks,
            self.linked,
            self.parts,
            self.piece,
        ) = Default::default();
        self.shared_gaps.clear();
        self.wfa.reset();
        self.prepared_limits = context.limits;
        self.prepared_alignment = context.band.alignment;
        #[cfg(test)]
        {
            self.gap_alignments = 0;
            self.gap_skipped = 0;
            self.dead_skips = 0;
        }
        self.matrix.fit(reach(context) as usize + 1);
        let len = walks.len();
        self.links = vec![[NO_LINK; 2]; len];
        let words = len.div_ceil(64);
        self.dead_walks = Vec::with_capacity(words);
        self.dead_walks.resize_with(words, || AtomicU64::new(0));
        if len > 1 {
            let parallel = len >= PARALLEL_PREPARE_FROM && rayon::current_num_threads() > 1;
            let mut order: Vec<u32> = (0..len as u32).collect();
            if parallel {
                order.par_sort_unstable_by_key(|&index| key_start(index));
                self.links
                    .par_chunks_mut(256)
                    .enumerate()
                    .for_each(|(chunk_idx, chunk)| {
                        let base = chunk_idx * 256;
                        for (off, slot) in chunk.iter_mut().enumerate() {
                            slot[1] = compute_link_forward(&order, walks, base + off, context);
                        }
                    });
                for (i, slot) in order.iter_mut().enumerate() {
                    *slot = i as u32;
                }
                order.par_sort_unstable_by_key(|&index| key_end(index));
                self.links
                    .par_chunks_mut(256)
                    .enumerate()
                    .for_each(|(chunk_idx, chunk)| {
                        let base = chunk_idx * 256;
                        for (off, slot) in chunk.iter_mut().enumerate() {
                            slot[0] = compute_link_backward(&order, walks, base + off, context);
                        }
                    });
            } else {
                order.sort_unstable_by_key(|&index| key_start(index));
                for (at, slot) in self.links.iter_mut().enumerate() {
                    slot[1] = compute_link_forward(&order, walks, at, context);
                }
                for (i, slot) in order.iter_mut().enumerate() {
                    *slot = i as u32;
                }
                order.sort_unstable_by_key(|&index| key_end(index));
                for (at, slot) in self.links.iter_mut().enumerate() {
                    slot[0] = compute_link_backward(&order, walks, at, context);
                }
            }
            drop(order);
        }
        // Exactly the linked walks priced, so neither grows past them nor keeps more from an
        // earlier window.
        let linked = len.min(most_linked(context));
        self.linked = Vec::with_capacity(linked);
        self.parts = Vec::with_capacity(linked);
        self.piece = Vec::with_capacity(reach(context) as usize);
    }

    /// Buffers that join the walks of a window on another thread, sharing the precomputed links
    /// and dead-component bitset of the prepared scratch.
    pub fn sharing(context: &JoinContext<'_>) -> Self {
        let mut scratch = Self::default();
        scratch.matrix.fit(reach(context) as usize + 1);
        scratch
    }

    /// Whether walk `at` links to at least one neighbour on either side.
    #[inline(always)]
    pub fn has_any_link(&self, at: usize) -> bool {
        let pair = self.links[at];
        pair[0] != NO_LINK || pair[1] != NO_LINK
    }

    /// Whether walk `at` belongs to a closed mutually linked component already proven to contain
    /// no qualifying join under `context.limits`.
    #[inline(always)]
    pub fn is_dead(&self, at: usize, context: &JoinContext<'_>) -> bool {
        if !limits_match(self.prepared_limits, context.limits) {
            return false;
        }
        let word = at >> 6;
        word < self.dead_walks.len()
            && (self.dead_walks[word].load(Ordering::Relaxed) >> (at & 63)) & 1 != 0
    }

    #[inline]
    fn mark_dead_slice(&self, walks: &[u32], context: &JoinContext<'_>) {
        if !limits_match(self.prepared_limits, context.limits) {
            return;
        }
        for &walk in walks {
            let at = walk as usize;
            let word = at >> 6;
            if word < self.dead_walks.len() {
                self.dead_walks[word].fetch_or(1u64 << (at & 63), Ordering::Relaxed);
            }
        }
    }

    /// The bytes the precomputed links, dead-component bitset, linked walks and parts hold now.
    #[cfg(test)]
    pub(crate) fn walk_bytes(&self) -> usize {
        self.links.capacity() * size_of::<[u32; 2]>()
            + self.dead_walks.capacity() * size_of::<AtomicU64>()
            + self.linked.capacity() * size_of::<u32>()
            + self.parts.capacity() * size_of::<[Part; 2]>()
    }

    /// The bytes all buffers hold now, the piece matrix too.
    #[cfg(test)]
    pub(crate) fn held_bytes(&self) -> usize {
        self.walk_bytes()
            + self.piece.capacity()
            + self.matrix.held_bytes()
            + self.wfa.held_bytes()
            + self.shared_gaps.held_bytes()
    }

    /// The best qualifying join through walk `at`, of at least two walks, from the oriented
    /// window `oriented` that starts `offset` bases into the contig. Its score may be zero or
    /// negative: only the join limits decide.
    pub fn join_through(
        &mut self,
        walks: &[Walk],
        at: usize,
        oriented: &[u8],
        offset: u64,
        context: &JoinContext<'_>,
    ) -> Result<Option<Alignment>, AlignmentError> {
        self.join_ordered(None, walks, at, oriented, offset, context)
    }

    /// As `join_through`, from buffers made by `sharing`, with the walk orders of `prepared`.
    pub fn join_shared(
        &mut self,
        prepared: &JoinScratch,
        walks: &[Walk],
        at: usize,
        oriented: &[u8],
        offset: u64,
        context: &JoinContext<'_>,
    ) -> Result<Option<Alignment>, AlignmentError> {
        self.join_ordered(Some(prepared), walks, at, oriented, offset, context)
    }

    /// Unpruned reference path for parity testing against lower-bound gap skipping.
    #[cfg(test)]
    fn join_through_unpruned(
        &mut self,
        walks: &[Walk],
        at: usize,
        oriented: &[u8],
        offset: u64,
        context: &JoinContext<'_>,
    ) -> Result<Option<Alignment>, AlignmentError> {
        self.link_walks(None, walks, at, context);
        if self.linked.len() < 2 {
            return Ok(None);
        }
        let middle = self
            .linked
            .iter()
            .position(|&index| index as usize == at)
            .unwrap_or(0);
        self.score_parts_unpruned(None, walks, oriented, context)?;
        let Some(selection) = self.best_run(middle, context.limits) else {
            return Ok(None);
        };
        self.assemble_selection(None, walks, oriented, offset, context, selection)
    }

    /// The join through walk `at`, with the precomputed links of `prepared`, or its own without.
    fn join_ordered(
        &mut self,
        prepared: Option<&JoinScratch>,
        walks: &[Walk],
        at: usize,
        oriented: &[u8],
        offset: u64,
        context: &JoinContext<'_>,
    ) -> Result<Option<Alignment>, AlignmentError> {
        let owner = prepared.unwrap_or(self);
        if owner.is_dead(at, context) {
            #[cfg(test)]
            {
                self.dead_skips += 1;
            }
            return Ok(None);
        }
        if !owner.has_any_link(at) {
            return Ok(None);
        }
        let mutual_closed = self.link_walks(prepared, walks, at, context);
        if self.linked.len() < 2 {
            return Ok(None);
        }
        let middle = self
            .linked
            .iter()
            .position(|&index| index as usize == at)
            .unwrap_or(0);
        let (selection, component_dead) =
            self.score_and_select(prepared, walks, middle, mutual_closed, oriented, context)?;
        let Some(selection) = selection else {
            if mutual_closed && component_dead {
                prepared
                    .unwrap_or(self)
                    .mark_dead_slice(&self.linked, context);
            }
            return Ok(None);
        };
        self.assemble_selection(prepared, walks, oriented, offset, context, selection)
    }

    /// Builds the final alignment from the winning `selection` of `self.linked`.
    fn assemble_selection(
        &mut self,
        prepared: Option<&JoinScratch>,
        walks: &[Walk],
        oriented: &[u8],
        offset: u64,
        context: &JoinContext<'_>,
        Selection { score, first, last }: Selection,
    ) -> Result<Option<Alignment>, AlignmentError> {
        let mut runs: Vec<EditRun> = Vec::new();
        for position in first..=last {
            let walk_idx = self.linked[position];
            let walk = walks[walk_idx as usize];
            let alignment = walk_alignment(&walk, oriented, offset, context.table, context.band)?;
            append_runs(&mut runs, alignment.runs)?;
            if position < last {
                let next_idx = self.linked[position + 1];
                self.append_piece_runs(
                    prepared, walks, walk_idx, next_idx, oriented, context, &mut runs,
                )?;
            }
        }
        let first = walks[self.linked[first] as usize];
        oriented_alignment(runs, score, &first, oriented.len(), offset).map(Some)
    }

    /// Links walks to walk `at` on both sides via O(1) precomputed array lookups; a circular join
    /// covers the query at most once. Returns `true` iff the resulting chain is a closed, mutually
    /// linked component whose total span stays within `query_length`, meaning every member walk
    /// produces the exact same `self.linked` sequence.
    fn link_walks(
        &mut self,
        prepared: Option<&JoinScratch>,
        walks: &[Walk],
        at: usize,
        context: &JoinContext<'_>,
    ) -> bool {
        let length = u64::from(context.table.query_length());
        let circular = context.table.circular();
        let links: &[[u32; 2]] = match prepared {
            Some(shared) => &shared.links,
            None => &self.links,
        };
        self.linked.clear();
        self.linked.push(at as u32);
        let mut span = u64::from(walks[at].length);
        let mut capped = false;
        for after in [false, true] {
            let dir = usize::from(after);
            let mut current = at;
            loop {
                let next = links[current][dir];
                if next == NO_LINK {
                    break;
                }
                let next_idx = next as usize;
                let (before, after_walk) = if after {
                    (walks[current], walks[next_idx])
                } else {
                    (walks[next_idx], walks[current])
                };
                let query_gap = query_gap_between(before, after_walk, length, circular);
                span += query_gap + u64::from(walks[next_idx].length);
                if span > length {
                    capped = true;
                    break;
                }
                self.linked.push(next);
                current = next_idx;
            }
            if !after {
                self.linked.reverse();
            }
        }
        if capped || self.linked.len() < 2 {
            return false;
        }
        let first = self.linked[0] as usize;
        let last = self.linked[self.linked.len() - 1] as usize;
        if links[first][0] != NO_LINK || links[last][1] != NO_LINK {
            return false;
        }
        self.linked.windows(2).all(|pair| {
            links[pair[0] as usize][1] == pair[1] && links[pair[1] as usize][0] == pair[0]
        })
    }

    /// The parts of every linked walk and of the piece after it (unpruned path).
    #[cfg(test)]
    fn score_parts_unpruned(
        &mut self,
        prepared: Option<&JoinScratch>,
        walks: &[Walk],
        oriented: &[u8],
        context: &JoinContext<'_>,
    ) -> Result<(), AlignmentError> {
        let query = context.table.query();
        self.parts.clear();
        for position in 0..self.linked.len() {
            let walk_idx = self.linked[position];
            let walk = walks[walk_idx as usize];
            let part = score_walk(walk, query, oriented, context.band);
            let piece = match self.linked.get(position + 1) {
                Some(&next_idx) => {
                    self.piece_part(prepared, walks, walk_idx, next_idx, oriented, context)?
                }
                None => Part::default(),
            };
            self.parts.push([part, piece]);
        }
        Ok(())
    }

    /// Scores walk parts first, derives sound per-gap edit/column upper bounds for uncached gaps,
    /// skips any gap proven unreachable by every qualifying run through `middle`, and aligns only
    /// surviving gaps outward from `middle`. Returns `(selection, component_dead)` where
    /// `component_dead` is true only when `mutual_closed` holds and no sub-run anywhere in
    /// `self.linked` can qualify.
    fn score_and_select(
        &mut self,
        prepared: Option<&JoinScratch>,
        walks: &[Walk],
        middle: usize,
        mutual_closed: bool,
        oriented: &[u8],
        context: &JoinContext<'_>,
    ) -> Result<(Option<Selection>, bool), AlignmentError> {
        let n = self.linked.len();
        let limits = context.limits;
        let limit = limits.min_identity;
        if limit.is_nan() || limit == f64::INFINITY {
            #[cfg(test)]
            {
                let uncached = (0..n - 1)
                    .filter(|&i| {
                        self.cached_part(prepared, self.linked[i], self.linked[i + 1], context)
                            .is_none()
                    })
                    .count();
                self.gap_skipped += uncached as u64;
            }
            return Ok((None, true));
        }

        let query = context.table.query();
        self.parts.clear();
        for position in 0..n {
            let walk = walks[self.linked[position] as usize];
            self.parts.push([
                score_walk(walk, query, oriented, context.band),
                Part::default(),
            ]);
        }

        if limit > 1.0 {
            if limits.min_columns > 0 || self.parts[middle][0].counts.columns() > 0 {
                #[cfg(test)]
                {
                    let uncached = (0..n - 1)
                        .filter(|&i| {
                            self.cached_part(prepared, self.linked[i], self.linked[i + 1], context)
                                .is_none()
                        })
                        .count();
                    self.gap_skipped += uncached as u64;
                }
                let dead = limits.min_columns > 0
                    || (mutual_closed && self.parts[..n].iter().all(|p| p[0].counts.columns() > 0));
                return Ok((None, dead));
            }
            for i in 0..n - 1 {
                self.parts[i][1] = self.piece_part(
                    prepared,
                    walks,
                    self.linked[i],
                    self.linked[i + 1],
                    oriented,
                    context,
                )?;
            }
            return Ok((self.best_run(middle, limits), false));
        }

        if limit <= 0.0 {
            let min_cols = if limit == f64::NEG_INFINITY {
                limits.min_columns.max(1)
            } else {
                limits.min_columns
            };
            let mut max_total_cols: u64 =
                self.parts[..n].iter().map(|p| p[0].counts.columns()).sum();
            let mut cached = vec![false; n - 1];
            #[cfg(test)]
            let mut uncached = 0usize;
            for (i, is_cached) in cached.iter_mut().enumerate() {
                let before_idx = self.linked[i];
                let next_idx = self.linked[i + 1];
                if let Some(part) = self.cached_part(prepared, before_idx, next_idx, context) {
                    self.parts[i][1] = part;
                    *is_cached = true;
                    max_total_cols = max_total_cols.saturating_add(part.counts.columns());
                } else {
                    #[cfg(test)]
                    {
                        uncached += 1;
                    }
                    let (q_gap, c_gap) = gap_lengths(
                        walks[before_idx as usize],
                        walks[next_idx as usize],
                        query.len(),
                    );
                    max_total_cols = max_total_cols.saturating_add(q_gap + c_gap);
                }
            }
            if max_total_cols < min_cols {
                #[cfg(test)]
                {
                    self.gap_skipped += uncached as u64;
                }
                return Ok((None, true));
            }
            for (i, &is_cached) in cached.iter().enumerate() {
                if !is_cached {
                    let before_idx = self.linked[i];
                    let next_idx = self.linked[i + 1];
                    self.parts[i][1] =
                        self.piece_part(prepared, walks, before_idx, next_idx, oriented, context)?;
                }
            }
            let sel = self.best_run(middle, limits);
            return Ok((sel, sel.is_none() && mutual_closed && n == 2));
        }

        // General case: `0.0 < limit <= 1.0`. Use stack buffers for common short chains (<= 64).
        let mut ws_stack = [0.0f64; STACK_CHAIN];
        let mut wc_stack = [0u64; STACK_CHAIN];
        let mut gap_stack = [GapState::default(); STACK_CHAIN];
        let mut ws_heap = Vec::new();
        let mut wc_heap = Vec::new();
        let mut gap_heap = Vec::new();
        let (walk_surplus, walk_cols, gaps): (&mut [f64], &mut [u64], &mut [GapState]) =
            if n <= STACK_CHAIN {
                (
                    &mut ws_stack[..n],
                    &mut wc_stack[..n],
                    &mut gap_stack[..n - 1],
                )
            } else {
                ws_heap.resize(n, 0.0);
                wc_heap.resize(n, 0);
                gap_heap.resize(n - 1, GapState::default());
                (&mut ws_heap, &mut wc_heap, &mut gap_heap)
            };
        for (idx, p) in self.parts[..n].iter().enumerate() {
            let cols = p[0].counts.columns();
            walk_cols[idx] = cols;
            walk_surplus[idx] = p[0].counts.matches as f64 - limit * cols as f64;
        }

        #[cfg(test)]
        let mut unaligned_total = 0usize;
        #[cfg(test)]
        let mut aligned_now = 0usize;
        for (i, gap_slot) in gaps.iter_mut().enumerate() {
            let before_idx = self.linked[i];
            let next_idx = self.linked[i + 1];
            if let Some(part) = self.cached_part(prepared, before_idx, next_idx, context) {
                self.parts[i][1] = part;
                let cols = part.counts.columns();
                *gap_slot = GapState {
                    surplus: part.counts.matches as f64 - limit * cols as f64,
                    cols,
                    aligned: true,
                };
            } else {
                #[cfg(test)]
                {
                    unaligned_total += 1;
                }
                let before = walks[before_idx as usize];
                let next = walks[next_idx as usize];
                let end = before.query as usize + before.length as usize;
                let query_gap =
                    (next.query as usize + query.len() - end % query.len()) % query.len();
                self.piece.clear();
                context
                    .table
                    .copy_bases(end as u64, query_gap as u64, &mut self.piece)?;
                let contig =
                    &oriented[(before.contig + before.length) as usize..next.contig as usize];
                let bounds = gap_edit_bounds(&self.piece, contig);
                *gap_slot = GapState {
                    surplus: bounds.max_surplus(limit),
                    cols: bounds.max_columns,
                    aligned: false,
                };
            }
        }

        let Some((mut min_first, mut max_last)) = shrink_range(
            0,
            n - 1,
            middle,
            walk_surplus,
            walk_cols,
            gaps,
            limits.min_columns,
        ) else {
            #[cfg(test)]
            {
                self.gap_skipped += unaligned_total as u64;
            }
            let dead = mutual_closed
                && component_has_no_qualifying_run(
                    walk_surplus,
                    walk_cols,
                    gaps,
                    limits.min_columns,
                );
            return Ok((None, dead));
        };

        // Align surviving uncached gaps outward from `middle`, re-shrinking whenever an aligned
        // gap turns out tighter than its optimistic bound.
        let mut left_next = middle.checked_sub(1);
        let mut right_next = (middle < max_last).then_some(middle);
        loop {
            let next_gap = loop {
                let take_left = left_next.filter(|&i| i >= min_first);
                let take_right = right_next.filter(|&i| i < max_last);
                match (take_left, take_right) {
                    (None, None) => break None,
                    (Some(l), Some(r)) => {
                        if middle - 1 - l <= r - middle {
                            left_next = l.checked_sub(1);
                            if !gaps[l].aligned {
                                break Some(l);
                            }
                        } else {
                            right_next = Some(r + 1);
                            if !gaps[r].aligned {
                                break Some(r);
                            }
                        }
                    }
                    (Some(l), None) => {
                        left_next = l.checked_sub(1);
                        if !gaps[l].aligned {
                            break Some(l);
                        }
                    }
                    (None, Some(r)) => {
                        right_next = Some(r + 1);
                        if !gaps[r].aligned {
                            break Some(r);
                        }
                    }
                }
            };
            let Some(i) = next_gap else {
                break;
            };
            let part = self.piece_part(
                prepared,
                walks,
                self.linked[i],
                self.linked[i + 1],
                oriented,
                context,
            )?;
            self.parts[i][1] = part;
            #[cfg(test)]
            {
                aligned_now += 1;
            }
            let exact_cols = part.counts.columns();
            let exact_surplus = part.counts.matches as f64 - limit * exact_cols as f64;
            let tightened = exact_surplus < gaps[i].surplus - 1e-12 || exact_cols < gaps[i].cols;
            gaps[i] = GapState {
                surplus: exact_surplus,
                cols: exact_cols,
                aligned: true,
            };
            if tightened {
                let Some((nf, nl)) = shrink_range(
                    min_first,
                    max_last,
                    middle,
                    walk_surplus,
                    walk_cols,
                    gaps,
                    limits.min_columns,
                ) else {
                    #[cfg(test)]
                    {
                        self.gap_skipped += (unaligned_total - aligned_now) as u64;
                    }
                    let dead = mutual_closed
                        && component_has_no_qualifying_run(
                            walk_surplus,
                            walk_cols,
                            gaps,
                            limits.min_columns,
                        );
                    return Ok((None, dead));
                };
                (min_first, max_last) = (nf, nl);
            }
        }

        #[cfg(test)]
        {
            self.gap_skipped += (unaligned_total - aligned_now) as u64;
        }
        let sel = best_run_parts(
            &self.parts[min_first..=max_last],
            middle - min_first,
            limits,
        )
        .map(|sel| Selection {
            score: sel.score,
            first: sel.first + min_first,
            last: sel.last + min_first,
        });
        let dead = sel.is_none()
            && mutual_closed
            && (n == 2
                || component_has_no_qualifying_run(
                    walk_surplus,
                    walk_cols,
                    gaps,
                    limits.min_columns,
                ));
        Ok((sel, dead))
    }

    fn cached_part(
        &self,
        prepared: Option<&JoinScratch>,
        before_idx: u32,
        next_idx: u32,
        context: &JoinContext<'_>,
    ) -> Option<Part> {
        let owner = prepared.unwrap_or(self);
        if owner.prepared_alignment != context.band.alignment {
            return None;
        }
        owner.shared_gaps.get_pair_part((before_idx, next_idx))
    }

    /// The best run of walks `first..=last` around position `middle` that meets the limits, by
    /// score, then the first found.
    fn best_run(&self, middle: usize, limits: JoinLimits) -> Option<Selection> {
        best_run_parts(&self.parts[..self.linked.len()], middle, limits)
    }

    /// Copies the query gap bases into `self.piece` and returns the contig gap slice.
    fn prepare_gap_bases<'a>(
        &mut self,
        before: Walk,
        next: Walk,
        oriented: &'a [u8],
        context: &JoinContext<'_>,
    ) -> Result<&'a [u8], AlignmentError> {
        let query = context.table.query();
        let end = before.query as usize + before.length as usize;
        let query_gap = (next.query as usize + query.len() - end % query.len()) % query.len();
        self.piece.clear();
        context
            .table
            .copy_bases(end as u64, query_gap as u64, &mut self.piece)?;
        Ok(&oriented[(before.contig + before.length) as usize..next.contig as usize])
    }

    /// The score and counts of the gap piece between `before_idx` and `next_idx`, memoized in the
    /// window-shared concurrent cache (both by walk pair and by exact gap base content) together
    /// with its edit runs so parallel workers and winning joins never re-align identical gaps.
    fn piece_part(
        &mut self,
        prepared: Option<&JoinScratch>,
        walks: &[Walk],
        before_idx: u32,
        next_idx: u32,
        oriented: &[u8],
        context: &JoinContext<'_>,
    ) -> Result<Part, AlignmentError> {
        let key = (before_idx, next_idx);
        let can_cache = prepared.unwrap_or(self).prepared_alignment == context.band.alignment;
        if can_cache && let Some(part) = prepared.unwrap_or(self).shared_gaps.get_pair_part(key) {
            return Ok(part);
        }
        let before = walks[before_idx as usize];
        let next = walks[next_idx as usize];
        let contig = self.prepare_gap_bases(before, next, oriented, context)?;
        let reverse = before.strand.is_reverse();
        let content_key = (can_cache && !(self.piece.is_empty() && contig.is_empty()))
            .then(|| hash_gap_content(reverse, &self.piece, contig));
        if let Some(ckey) = content_key {
            let owner = prepared.unwrap_or(self);
            if let Some((part, copied_runs)) = owner.shared_gaps.get_content(
                ckey,
                reverse,
                walks,
                oriented,
                context.table,
                &self.piece,
                contig,
            ) {
                owner.shared_gaps.insert_pair(key, part, &copied_runs);
                return Ok(part);
            }
        }
        let (part, piece_runs) = self.align_prepared_piece(contig, context)?;
        if can_cache {
            let owner = prepared.unwrap_or(self);
            owner.shared_gaps.insert_pair(key, part, &piece_runs);
            if let Some(ckey) = content_key {
                owner.shared_gaps.insert_content(
                    ckey,
                    reverse,
                    before_idx,
                    next_idx,
                    part,
                    &piece_runs,
                );
            }
        }
        Ok(part)
    }

    /// Appends the edit runs of the gap piece between `before_idx` and `next_idx`, reading from
    /// the window-shared concurrent cache whenever available.
    #[allow(clippy::too_many_arguments)]
    fn append_piece_runs(
        &mut self,
        prepared: Option<&JoinScratch>,
        walks: &[Walk],
        before_idx: u32,
        next_idx: u32,
        oriented: &[u8],
        context: &JoinContext<'_>,
        runs: &mut Vec<EditRun>,
    ) -> Result<(), AlignmentError> {
        let key = (before_idx, next_idx);
        let can_cache = prepared.unwrap_or(self).prepared_alignment == context.band.alignment;
        if can_cache
            && prepared
                .unwrap_or(self)
                .shared_gaps
                .append_pair_runs(key, runs)?
        {
            return Ok(());
        }
        let before = walks[before_idx as usize];
        let next = walks[next_idx as usize];
        let contig = self.prepare_gap_bases(before, next, oriented, context)?;
        let reverse = before.strand.is_reverse();
        let content_key = (can_cache && !(self.piece.is_empty() && contig.is_empty()))
            .then(|| hash_gap_content(reverse, &self.piece, contig));
        if let Some(ckey) = content_key {
            let owner = prepared.unwrap_or(self);
            if let Some((part, copied_runs)) = owner.shared_gaps.get_content(
                ckey,
                reverse,
                walks,
                oriented,
                context.table,
                &self.piece,
                contig,
            ) {
                owner.shared_gaps.insert_pair(key, part, &copied_runs);
                return append_runs(runs, copied_runs);
            }
        }
        let (part, piece_runs) = self.align_prepared_piece(contig, context)?;
        if can_cache {
            let owner = prepared.unwrap_or(self);
            owner.shared_gaps.insert_pair(key, part, &piece_runs);
            if let Some(ckey) = content_key {
                owner.shared_gaps.insert_content(
                    ckey,
                    reverse,
                    before_idx,
                    next_idx,
                    part,
                    &piece_runs,
                );
            }
        }
        append_runs(runs, piece_runs)
    }

    /// The global alignment of the piece already loaded in `self.piece` against `contig`: a gap
    /// of n bases scores the gap open score plus n gap extend scores.
    fn align_prepared_piece(
        &mut self,
        contig: &[u8],
        context: &JoinContext<'_>,
    ) -> Result<(Part, Vec<EditRun>), AlignmentError> {
        #[cfg(test)]
        {
            self.gap_alignments += 1;
        }
        let alignment = context.band.alignment;
        let max_pool = wfa_pool_cells(reach(context) as usize);
        let path = match wfa_global(
            &mut self.wfa,
            &self.piece,
            contig,
            alignment,
            WFA_MAX_PENALTY,
            max_pool,
        )?
        .or_else(|| narrow_path(&mut self.matrix, &self.piece, contig, alignment))
        {
            Some(path) => path,
            None => affine_path(
                &mut self.matrix,
                &self.piece,
                contig,
                alignment,
                PathEnd::Corner,
            )?,
        };
        let part = Part {
            score: i64::from(path.score),
            counts: counts(&path.runs),
        };
        Ok((part, path.runs))
    }
}

/// Scores one ungapped walk using 64-bit word base matching.
fn score_walk(walk: Walk, query: &[u8], oriented: &[u8], band: BandConfig) -> Part {
    let mut matches = 0u64;
    let len = walk.length as usize;
    let contig = walk.contig as usize;
    let qlen = query.len();
    let mut at = 0usize;
    while at < len {
        let from = (walk.query as usize + at) % qlen;
        let piece = (len - at).min(qlen - from);
        let qs = &query[from..from + piece];
        let cs = &oriented[contig + at..contig + at + piece];
        let (q_chunks, q_tail) = qs.as_chunks::<8>();
        let (c_chunks, c_tail) = cs.as_chunks::<8>();
        for (&qc, &cc) in q_chunks.iter().zip(c_chunks) {
            matches += u64::from(
                bases_match_mask_u64(u64::from_ne_bytes(qc), u64::from_ne_bytes(cc)).count_ones(),
            );
        }
        for (&qb, &cb) in q_tail.iter().zip(c_tail) {
            matches += u64::from(bases_match(qb, cb));
        }
        at += piece;
    }
    let substitutions = u64::from(walk.length) - matches;
    let score = i64::from(band.alignment.match_score) * matches as i64
        + i64::from(band.alignment.mismatch_score) * substitutions as i64;
    Part {
        score,
        counts: EditCounts {
            matches,
            substitutions,
            insertions: 0,
            deletions: 0,
        },
    }
}

/// Returns `(query_gap_len, contig_gap_len)` for the piece between `before` and `next`.
fn gap_lengths(before: Walk, next: Walk, query_len: usize) -> (u64, u64) {
    let end = before.query as usize + before.length as usize;
    let query_gap = (next.query as usize + query_len - end % query_len) % query_len;
    let contig_gap = usize::try_from(next.contig - (before.contig + before.length)).unwrap_or(0);
    (query_gap as u64, contig_gap as u64)
}

/// Maps `A/a -> 0`, `C/c -> 1`, `G/g -> 2`, `T/t -> 3`, and any other byte to `4`.
#[inline(always)]
fn base_code_4(b: u8) -> u8 {
    match b & !0x20 {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        _ => 4,
    }
}

/// Sound optimistic bounds for any fixed-end global alignment of `(q, c)`.
#[derive(Clone, Copy, Debug)]
struct GapBounds {
    max_matches: u64,
    min_edits: u64,
    max_columns: u64,
    max_side: u64,
    sum_sides: u64,
}

impl GapBounds {
    /// Upper bound on `M - limit * C` over all valid alignments of `(q, c)` for `0.0 < limit <= 1.0`.
    ///
    /// Proof: Every alignment satisfies `2*M + E + X = sum_sides` (with `X >= 0`),
    /// `M <= max_matches`, `E >= min_edits`, and `C = M + E >= max_side`.
    /// Therefore `M <= m_opt = min(max_matches, (sum_sides - min_edits) / 2)`.
    /// Setting `c_opt = max(m_opt + min_edits, max_side)`:
    /// - If `c_opt == max_side`, `M <= m_opt` and `C >= c_opt` give `M - limit*C <= m_opt - limit*c_opt`.
    /// - If `c_opt == m_opt + min_edits`, `1 - limit >= 0` and `limit > 0` give
    ///   `M - limit*C = (1 - limit)*M - limit*E <= (1 - limit)*m_opt - limit*min_edits = m_opt - limit*c_opt`.
    fn max_surplus(self, limit: f64) -> f64 {
        let m_opt = self
            .max_matches
            .min(self.sum_sides.saturating_sub(self.min_edits) / 2);
        let c_opt = (m_opt + self.min_edits).max(self.max_side);
        m_opt as f64 - limit * c_opt as f64
    }
}

/// Computes mathematically sound match upper bound and edit lower bound for `(q, c)`.
///
/// Combines length difference, 1-mer known-base composition overlap (non-ACGT bases never match),
/// and valid 3-mer L1 distance (`ceil((L1_3 + |len_q - len_c|) / 6)`). Because non-ACGT bytes
/// reset the 3-mer run and only reduce valid 3-mers created or destroyed by any single-base edit,
/// every substitution changes valid 3-mer L1 by at most 6 and every indel by at most 5.
fn gap_edit_bounds(q: &[u8], c: &[u8]) -> GapBounds {
    let lq = q.len() as u64;
    let lc = c.len() as u64;
    let len_diff = lq.abs_diff(lc);
    let max_side = lq.max(lc);
    let sum_sides = lq + lc;
    if lq == 0 || lc == 0 {
        return GapBounds {
            max_matches: 0,
            min_edits: max_side,
            max_columns: max_side,
            max_side,
            sum_sides,
        };
    }

    let mut q1 = [0u64; 4];
    let mut c1 = [0u64; 4];
    let use_3mer = (lq >= 3 || lc >= 3) && max_side <= i32::MAX as u64;
    let mut diff3 = [0i32; 64];

    let mut run = 0u32;
    let mut code3 = 0usize;
    for &b in q {
        let code = base_code_4(b);
        if code < 4 {
            q1[code as usize] += 1;
            if use_3mer {
                code3 = ((code3 << 2) | code as usize) & 63;
                run += 1;
                if run >= 3 {
                    diff3[code3] += 1;
                }
            }
        } else {
            run = 0;
        }
    }

    run = 0;
    code3 = 0;
    for &b in c {
        let code = base_code_4(b);
        if code < 4 {
            c1[code as usize] += 1;
            if use_3mer {
                code3 = ((code3 << 2) | code as usize) & 63;
                run += 1;
                if run >= 3 {
                    diff3[code3] -= 1;
                }
            }
        } else {
            run = 0;
        }
    }

    let max_matches = q1[0].min(c1[0]) + q1[1].min(c1[1]) + q1[2].min(c1[2]) + q1[3].min(c1[3]);
    let lb_1mer = max_side - max_matches;
    let lb_3mer = if use_3mer {
        let l1_3: u64 = diff3.iter().map(|&d| u64::from(d.unsigned_abs())).sum();
        (l1_3 + len_diff).div_ceil(6)
    } else {
        0
    };
    let min_edits = len_diff.max(lb_1mer).max(lb_3mer);
    GapBounds {
        max_matches,
        min_edits,
        max_columns: sum_sides,
        max_side,
        sum_sides,
    }
}

/// Per-gap optimistic or exact identity surplus and column upper bound.
#[derive(Clone, Copy, Default)]
struct GapState {
    surplus: f64,
    cols: u64,
    aligned: bool,
}

/// Returns `true` iff no sub-run of at least two walks anywhere inside `0..walk_surplus.len()`
/// can reach both `min_columns` and `min_identity` under the sound gap upper bounds in `gaps`.
fn component_has_no_qualifying_run(
    walk_surplus: &[f64],
    walk_cols: &[u64],
    gaps: &[GapState],
    min_columns: u64,
) -> bool {
    let n = walk_surplus.len();
    if n < 2 {
        return true;
    }
    let mut max_total_cols = 0u64;
    for &c in walk_cols {
        max_total_cols = max_total_cols.saturating_add(c);
    }
    for g in gaps {
        max_total_cols = max_total_cols.saturating_add(g.cols);
    }
    if max_total_cols < min_columns {
        return true;
    }
    let tol = ((8 * n + 32) as f64) * f64::EPSILON * (max_total_cols as f64 + 1.0);
    if !tol.is_finite() || tol >= 0.5 {
        return false;
    }
    let mut best_ending = walk_surplus[0];
    for i in 1..n {
        let crossing = best_ending + gaps[i - 1].surplus + walk_surplus[i];
        if (crossing + tol).partial_cmp(&0.0) != Some(std::cmp::Ordering::Less) {
            return false;
        }
        best_ending = crossing.max(walk_surplus[i]);
    }
    true
}

/// Shrinks `[min_first..=max_last]` (containing `middle`) to a fixed point by eliminating barrier
/// gaps that no qualifying run through `middle` can cross. Returns `None` when no qualifying run
/// of at least two walks exists.
fn shrink_range(
    mut min_first: usize,
    mut max_last: usize,
    middle: usize,
    walk_surplus: &[f64],
    walk_cols: &[u64],
    gaps: &[GapState],
    min_columns: u64,
) -> Option<(usize, usize)> {
    let n = walk_surplus.len();
    let mut left_stack = [0.0f64; STACK_CHAIN];
    let mut right_stack = [0.0f64; STACK_CHAIN];
    let mut left_heap = Vec::new();
    let mut right_heap = Vec::new();
    let (best_left_to, best_right_from): (&mut [f64], &mut [f64]) = if n <= STACK_CHAIN {
        (&mut left_stack[..n], &mut right_stack[..n])
    } else {
        left_heap.resize(n, 0.0);
        right_heap.resize(n, 0.0);
        (&mut left_heap, &mut right_heap)
    };
    loop {
        if min_first >= max_last {
            return None;
        }
        let mut max_total_cols = 0u64;
        for &c in &walk_cols[min_first..=max_last] {
            max_total_cols = max_total_cols.saturating_add(c);
        }
        for g in &gaps[min_first..max_last] {
            max_total_cols = max_total_cols.saturating_add(g.cols);
        }
        if max_total_cols < min_columns {
            return None;
        }
        let span_len = max_last - min_first + 1;
        let tol = ((8 * span_len + 32) as f64) * f64::EPSILON * (max_total_cols as f64 + 1.0);
        if !tol.is_finite() || tol >= 0.5 {
            return Some((min_first, max_last));
        }

        if min_first < middle {
            best_left_to[min_first] = walk_surplus[min_first];
            for k in min_first + 1..middle {
                best_left_to[k] =
                    walk_surplus[k] + (best_left_to[k - 1] + gaps[k - 1].surplus).max(0.0);
            }
        }
        if middle < max_last {
            best_right_from[max_last] = walk_surplus[max_last];
            for k in (middle + 1..max_last).rev() {
                best_right_from[k] =
                    walk_surplus[k] + (gaps[k].surplus + best_right_from[k + 1]).max(0.0);
            }
        }

        let mut max_right_ext = 0.0f64;
        let mut acc = 0.0f64;
        for last in middle + 1..=max_last {
            acc += gaps[last - 1].surplus + walk_surplus[last];
            max_right_ext = max_right_ext.max(acc);
        }

        let mut max_left_ext = 0.0f64;
        let mut acc = 0.0f64;
        for first in (min_first..middle).rev() {
            acc += walk_surplus[first] + gaps[first].surplus;
            max_left_ext = max_left_ext.max(acc);
        }

        let mut new_min_first = min_first;
        let mut acc = walk_surplus[middle];
        for i in (min_first..middle).rev() {
            let bridge = acc + gaps[i].surplus;
            let max_crossing = best_left_to[i] + bridge + max_right_ext;
            if max_crossing + tol < 0.0 {
                new_min_first = i + 1;
                break;
            }
            acc = bridge + walk_surplus[i];
        }

        let mut new_max_last = max_last;
        let mut acc = walk_surplus[middle];
        for i in middle..max_last {
            let bridge = acc + gaps[i].surplus;
            let max_crossing = max_left_ext + bridge + best_right_from[i + 1];
            if max_crossing + tol < 0.0 {
                new_max_last = i;
                break;
            }
            acc = bridge + walk_surplus[i + 1];
        }

        if new_min_first == min_first && new_max_last == max_last {
            return Some((min_first, max_last));
        }
        min_first = new_min_first;
        max_last = new_max_last;
    }
}

/// Query distance between two validly linked walks `before` and `next`.
#[inline(always)]
fn query_gap_between(before: Walk, next: Walk, length: u64, circular: bool) -> u64 {
    let end = i64::from(before.query) + i64::from(before.length);
    let query_gap = i64::from(next.query) - end;
    let query_gap = if circular {
        query_gap.rem_euclid(length as i64)
    } else {
        query_gap
    };
    debug_assert!(query_gap >= 0);
    query_gap as u64
}

/// Nearest walk after `at` on its strand using `starts` sorted by `(strand, contig, index)`.
/// Stops scanning as soon as `contig_gap >= best_sum` because `contig_gap` is non-decreasing and
/// equal-`contig` entries appear in increasing `index` order.
fn compute_link_forward(
    starts: &[u32],
    walks: &[Walk],
    at: usize,
    context: &JoinContext<'_>,
) -> u32 {
    let reach = reach(context);
    let max_drift = u64::from(context.band.max_drift);
    let length = u64::from(context.table.query_length());
    let circular = context.table.circular();
    let walk = walks[at];
    let reverse = walk.strand.is_reverse();
    let end = u64::from(walk.contig + walk.length);
    let high = end + reach;
    let first = starts.partition_point(|&index| {
        let other = walks[index as usize];
        (other.strand.is_reverse(), u64::from(other.contig)) < (reverse, end)
    });
    let walk_q_end = i64::from(walk.query) + i64::from(walk.length);
    let mut best: Option<(u64, u64, u32)> = None;
    for &index in &starts[first..] {
        let other = walks[index as usize];
        let other_contig = u64::from(other.contig);
        if other.strand.is_reverse() != reverse || other_contig > high {
            break;
        }
        let contig_gap = other_contig - end;
        if let Some((best_sum, _, _)) = best
            && contig_gap >= best_sum
        {
            break;
        }
        let raw_q = i64::from(other.query) - walk_q_end;
        let query_gap = if circular {
            raw_q.rem_euclid(length as i64)
        } else {
            raw_q
        };
        let Ok(query_gap) = u64::try_from(query_gap) else {
            continue;
        };
        if query_gap > reach || query_gap.abs_diff(contig_gap) > max_drift {
            continue;
        }
        let rank = (query_gap + contig_gap, contig_gap, index);
        if best.is_none_or(|saved| rank < saved) {
            best = Some(rank);
        }
    }
    best.map_or(NO_LINK, |(_, _, index)| index)
}

/// Nearest walk before `at` on its strand using `ends` sorted by `(strand, contig + length, index)`.
/// Scans backwards from `walk.contig` so `contig_gap` is non-decreasing and stops as soon as
/// `contig_gap > best_sum`.
fn compute_link_backward(
    ends: &[u32],
    walks: &[Walk],
    at: usize,
    context: &JoinContext<'_>,
) -> u32 {
    let reach = reach(context);
    let max_drift = u64::from(context.band.max_drift);
    let length = u64::from(context.table.query_length());
    let circular = context.table.circular();
    let walk = walks[at];
    let reverse = walk.strand.is_reverse();
    let high = u64::from(walk.contig);
    let low = high.saturating_sub(reach);
    let end_pos = ends.partition_point(|&index| {
        let other = walks[index as usize];
        (
            other.strand.is_reverse(),
            u64::from(other.contig) + u64::from(other.length),
        ) <= (reverse, high)
    });
    let walk_q = i64::from(walk.query);
    let mut best: Option<(u64, u64, u32)> = None;
    for &index in ends[..end_pos].iter().rev() {
        let other = walks[index as usize];
        let other_end = u64::from(other.contig) + u64::from(other.length);
        if other.strand.is_reverse() != reverse || other_end < low {
            break;
        }
        let contig_gap = high - other_end;
        if let Some((best_sum, _, _)) = best
            && contig_gap > best_sum
        {
            break;
        }
        let raw_q = walk_q - (i64::from(other.query) + i64::from(other.length));
        let query_gap = if circular {
            raw_q.rem_euclid(length as i64)
        } else {
            raw_q
        };
        let Ok(query_gap) = u64::try_from(query_gap) else {
            continue;
        };
        if query_gap > reach || query_gap.abs_diff(contig_gap) > max_drift {
            continue;
        }
        let rank = (query_gap + contig_gap, contig_gap, index);
        if best.is_none_or(|saved| rank < saved) {
            best = Some(rank);
        }
    }
    best.map_or(NO_LINK, |(_, _, index)| index)
}

/// Score and base counts of a walk or of the piece between two linked walks.
#[derive(Clone, Copy, Default)]
struct Part {
    score: i64,
    counts: EditCounts,
}

impl std::ops::Add for Part {
    type Output = Self;
    fn add(mut self, other: Self) -> Self {
        self.score += other.score;
        self.counts += other.counts;
        self
    }
}

/// The linked walks `first..=last` of the best join, and its score.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct Selection {
    score: i64,
    first: usize,
    last: usize,
}

/// Exact O(H log H) prefix-sum selection of the best qualifying run `first..=last` with
/// `first <= middle <= last` and `first < last`. Ties break by largest `first`, then smallest
/// `last`, matching the quadratic scan order.
fn best_run_parts(parts: &[[Part; 2]], middle: usize, limits: JoinLimits) -> Option<Selection> {
    let n = parts.len();
    if n < 2 || middle >= n {
        return None;
    }
    let limit = limits.min_identity;
    if limit.is_nan() || limit == f64::INFINITY {
        return None;
    }
    // Check `first == middle` (`last > middle`) first so its tie-break priority matches the scan.
    let mut best: Option<Selection> = None;
    let mut whole = parts[middle][0];
    for last in middle + 1..n {
        whole = whole + parts[last - 1][1] + parts[last][0];
        if whole.counts.columns() >= limits.min_columns
            && whole.counts.reaches_identity(limit)
            && best.as_ref().is_none_or(|saved| whole.score > saved.score)
        {
            best = Some(Selection {
                score: whole.score,
                first: middle,
                last,
            });
        }
    }
    if middle == 0 {
        return best;
    }

    // Build prefix sums of the right side `middle..n` (`right[r]` covers `(middle+1)..=(middle+r)`).
    let r_len = n - middle;
    let mut right = Vec::with_capacity(r_len);
    let mut acc = Part::default();
    right.push(acc);
    for last in middle + 1..n {
        acc = acc + parts[last - 1][1] + parts[last][0];
        right.push(acc);
    }

    // Fast O(H) path when identity does not constrain qualifying runs.
    if limit <= 0.0 {
        let min_cols = if limit == f64::NEG_INFINITY {
            limits.min_columns.max(1)
        } else {
            limits.min_columns
        };
        let mut r_active = r_len;
        let mut best_r: Option<(i64, Reverse<usize>)> = None;
        let mut left = parts[middle][0];
        for first in (0..middle).rev() {
            left = left + parts[first][0] + parts[first][1];
            let left_cols = left.counts.columns();
            while r_active > 0 && left_cols + right[r_active - 1].counts.columns() >= min_cols {
                r_active -= 1;
                let cand = (right[r_active].score, Reverse(r_active));
                if best_r.is_none_or(|saved| cand > saved) {
                    best_r = Some(cand);
                }
            }
            if let Some((r_score, Reverse(r))) = best_r {
                let score = left.score + r_score;
                if best.as_ref().is_none_or(|saved| score > saved.score) {
                    best = Some(Selection {
                        score,
                        first,
                        last: middle + r,
                    });
                }
            }
        }
        return best;
    }

    // For finite `limit > 1.0`, `matches <= columns` only satisfies `reaches_identity` at 0 columns.
    if limit > 1.0 {
        if limits.min_columns > 0 {
            return best;
        }
        let mut best_zero: Option<(i64, Reverse<usize>)> = None;
        for (r, part) in right.iter().enumerate() {
            if part.counts.columns() > 0 {
                break;
            }
            let cand = (part.score, Reverse(r));
            if best_zero.is_none_or(|saved| cand > saved) {
                best_zero = Some(cand);
            }
        }
        if let Some((r_score, Reverse(r))) = best_zero {
            let mut left = parts[middle][0];
            for first in (0..middle).rev() {
                left = left + parts[first][0] + parts[first][1];
                if left.counts.columns() > 0 {
                    break;
                }
                let score = left.score + r_score;
                if best.as_ref().is_none_or(|saved| score > saved.score) {
                    best = Some(Selection {
                        score,
                        first,
                        last: middle + r,
                    });
                }
            }
        }
        return best;
    }

    // General case `0.0 < limit <= 1.0`: sort right endpoints by `matches - limit * columns`.
    let keys: Vec<f64> = right
        .iter()
        .map(|part| part.counts.matches as f64 - limit * part.counts.columns() as f64)
        .collect();
    let mut order: Vec<usize> = (0..r_len).collect();
    order.sort_unstable_by(|&a, &b| keys[a].total_cmp(&keys[b]).then_with(|| a.cmp(&b)));
    let mut sorted_keys = Vec::with_capacity(r_len);
    let mut pos_of = vec![0usize; r_len];
    for (pos, &r) in order.iter().enumerate() {
        sorted_keys.push(keys[r]);
        pos_of[r] = pos;
    }

    let max_right_cols = right[r_len - 1].counts.columns() as f64;
    let mut tree = MaxRunTree::new(r_len);
    let mut r_active = r_len;
    let mut left = parts[middle][0];
    for first in (0..middle).rev() {
        left = left + parts[first][0] + parts[first][1];
        let left_cols = left.counts.columns();
        while r_active > 0 && left_cols + right[r_active - 1].counts.columns() >= limits.min_columns
        {
            r_active -= 1;
            tree.activate(pos_of[r_active], (right[r_active].score, Reverse(r_active)));
        }
        if r_active == r_len {
            continue;
        }
        let need = limit * left_cols as f64 - left.counts.matches as f64;
        let tol = 32.0 * f64::EPSILON * (left_cols as f64 + max_right_cols + 1.0);
        let hi_idx = sorted_keys.partition_point(|&key| key < need + tol);
        let lo_idx = sorted_keys[..hi_idx].partition_point(|&key| key < need - tol);
        let mut cand = tree.query_range(hi_idx, r_len);
        if lo_idx < hi_idx {
            let ctx = BoundaryCtx {
                left_score: left.score,
                left_counts: left.counts,
                right: &right,
                limit,
                best_total: best.map(|saved| saved.score),
            };
            tree.query_boundary(1, 0, tree.size, lo_idx, hi_idx, &ctx, &mut cand);
        }
        if let Some((r_score, Reverse(r))) = cand {
            let score = left.score + r_score;
            if best.as_ref().is_none_or(|saved| score > saved.score) {
                best = Some(Selection {
                    score,
                    first,
                    last: middle + r,
                });
            }
        }
    }
    best
}

struct BoundaryCtx<'a> {
    left_score: i64,
    left_counts: EditCounts,
    right: &'a [Part],
    limit: f64,
    best_total: Option<i64>,
}

/// Segment tree storing the best active `(right_score, Reverse(r))` over compressed identity keys.
struct MaxRunTree {
    size: usize,
    nodes: Vec<Option<(i64, Reverse<usize>)>>,
}

impl MaxRunTree {
    fn new(len: usize) -> Self {
        let size = len.next_power_of_two();
        Self {
            size,
            nodes: vec![None; 2 * size],
        }
    }

    fn activate(&mut self, pos: usize, value: (i64, Reverse<usize>)) {
        let mut idx = self.size + pos;
        self.nodes[idx] = Some(value);
        idx >>= 1;
        while idx > 0 {
            self.nodes[idx] = self.nodes[2 * idx].max(self.nodes[2 * idx + 1]);
            idx >>= 1;
        }
    }

    fn query_range(&self, mut l: usize, mut r: usize) -> Option<(i64, Reverse<usize>)> {
        let mut best = None;
        l += self.size;
        r += self.size;
        while l < r {
            if l & 1 == 1 {
                best = best.max(self.nodes[l]);
                l += 1;
            }
            if r & 1 == 1 {
                r -= 1;
                best = best.max(self.nodes[r]);
            }
            l >>= 1;
            r >>= 1;
        }
        best
    }

    #[allow(clippy::too_many_arguments)]
    fn query_boundary(
        &self,
        node: usize,
        nl: usize,
        nr: usize,
        ql: usize,
        qr: usize,
        ctx: &BoundaryCtx<'_>,
        cand: &mut Option<(i64, Reverse<usize>)>,
    ) {
        if qr <= nl || nr <= ql {
            return;
        }
        let Some(val) = self.nodes[node] else {
            return;
        };
        if ctx
            .best_total
            .is_some_and(|saved| ctx.left_score + val.0 <= saved)
            || cand.is_some_and(|saved| val <= saved)
        {
            return;
        }
        if ql <= nl && nr <= qr {
            let mut combined = ctx.left_counts;
            combined += ctx.right[val.1.0].counts;
            if combined.reaches_identity(ctx.limit) {
                *cand = Some(val);
                return;
            }
            if nr - nl == 1 {
                return;
            }
        }
        let mid = nl + (nr - nl) / 2;
        let (left_node, right_node) = (2 * node, 2 * node + 1);
        if self.nodes[left_node] >= self.nodes[right_node] {
            self.query_boundary(left_node, nl, mid, ql, qr, ctx, cand);
            self.query_boundary(right_node, mid, nr, ql, qr, ctx, cand);
        } else {
            self.query_boundary(right_node, mid, nr, ql, qr, ctx, cand);
            self.query_boundary(left_node, nl, mid, ql, qr, ctx, cand);
        }
    }
}

/// The most walks one join links: each walk starts with an exact anchor of a bases, and the
/// linked walks cover the query at most once.
fn most_linked(context: &JoinContext<'_>) -> usize {
    (context.table.query_length() / u32::from(context.table.anchors().a)) as usize + 1
}

/// The query and contig bases a link may cross, as for `gap_continuation`.
fn reach(context: &JoinContext<'_>) -> u64 {
    u64::from(context.band.max_drift) + u64::from(context.table.anchors().a)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_support::rng;
    use rand::RngExt;

    fn best_run_quadratic(
        parts: &[[Part; 2]],
        middle: usize,
        limits: JoinLimits,
    ) -> Option<Selection> {
        let mut best: Option<Selection> = None;
        let mut left = Part::default();
        for first in (0..=middle).rev() {
            left = left
                + parts[first][0]
                + if first < middle {
                    parts[first][1]
                } else {
                    Part::default()
                };
            let mut whole = left;
            for last in middle..parts.len() {
                if last > middle {
                    whole = whole + parts[last - 1][1] + parts[last][0];
                }
                let qualifies = whole.counts.columns() >= limits.min_columns
                    && whole.counts.reaches_identity(limits.min_identity);
                if first < last
                    && qualifies
                    && best.as_ref().is_none_or(|saved| whole.score > saved.score)
                {
                    best = Some(Selection {
                        score: whole.score,
                        first,
                        last,
                    });
                }
            }
        }
        best
    }

    #[test]
    fn best_run_matches_quadratic_randomized() {
        let mut random = rng(0xbe57_7001);
        let identities = [0.0, 0.5, 0.8, 0.9, 0.95, 0.99, 1.0, 1.05, -0.1, f64::NAN];
        for case in 0..500usize {
            let len = match case % 8 {
                0 => 2,
                1 => 3,
                2 => random.random_range(4..16),
                3 => random.random_range(16..64),
                4 => random.random_range(64..160),
                _ => random.random_range(2..40),
            };
            let middle = match case % 5 {
                0 => 0,
                1 => len - 1,
                _ => random.random_range(0..len),
            };
            let parts: Vec<[Part; 2]> = (0..len)
                .map(|idx| {
                    let make = |is_gap: bool, rng: &mut rand::rngs::StdRng| {
                        if case % 7 == 0 {
                            // Exact rational boundary stress: 19=1X blocks with tied scores.
                            let matches = if is_gap { 0 } else { 19 };
                            let subs = if is_gap { 1 } else { 0 };
                            let score = if rng.random_bool(0.3) {
                                0
                            } else {
                                rng.random_range(-5..=5)
                            };
                            Part {
                                score,
                                counts: EditCounts {
                                    matches,
                                    substitutions: subs,
                                    insertions: 0,
                                    deletions: 0,
                                },
                            }
                        } else if case % 11 == 0 {
                            // Zero-column edge cases and negative scores.
                            Part {
                                score: rng.random_range(-10..=10),
                                counts: EditCounts::default(),
                            }
                        } else {
                            let matches = rng.random_range(0..60u64);
                            let substitutions = rng.random_range(0..12u64);
                            let insertions = if is_gap { rng.random_range(0..8u64) } else { 0 };
                            let deletions = if is_gap { rng.random_range(0..8u64) } else { 0 };
                            let score = if rng.random_bool(0.2) {
                                rng.random_range(-4..=4)
                            } else {
                                2 * matches as i64
                                    - 3 * substitutions as i64
                                    - 2 * (insertions + deletions) as i64
                            };
                            Part {
                                score,
                                counts: EditCounts {
                                    matches,
                                    substitutions,
                                    insertions,
                                    deletions,
                                },
                            }
                        }
                    };
                    let walk = make(false, &mut random);
                    let gap = if idx + 1 < len {
                        make(true, &mut random)
                    } else {
                        Part::default()
                    };
                    [walk, gap]
                })
                .collect();
            let min_identity = identities[case % identities.len()];
            let total_cols: u64 = parts
                .iter()
                .map(|p| p[0].counts.columns() + p[1].counts.columns())
                .sum();
            let min_columns = match case % 4 {
                0 => 0,
                1 => total_cols / 3,
                2 => total_cols.saturating_add(1),
                _ => random.random_range(0..=total_cols.max(1)),
            };
            let limits = JoinLimits {
                min_columns,
                min_identity,
            };
            let expected = best_run_quadratic(&parts, middle, limits);
            let actual = best_run_parts(&parts, middle, limits);
            assert_eq!(
                actual, expected,
                "case {case} len {len} middle {middle} limits {limits:?}"
            );
        }
    }

    #[test]
    fn join_memoization_reuses_links_and_gaps() {
        use crate::align::{AnchorConfig, ChainConfig, Strand};
        use crate::test_support::random_bases;
        let mut random = rng(0xca5e_9001);
        let query = random_bases(&mut random, 1_200);
        let mut contig = query[..900].to_vec();
        // Create 12 walks separated by divergent/gapped pieces so all 12 link in one chain.
        let mut walks = Vec::new();
        let (mut q, mut c) = (0u32, 0u32);
        let mut rebuilt = Vec::new();
        for idx in 0..12u32 {
            rebuilt.extend_from_slice(&query[q as usize..(q + 25) as usize]);
            walks.push(Walk {
                strand: Strand::Forward,
                contig: c,
                query: q,
                length: 25,
            });
            q += 25;
            c += 25;
            if idx + 1 < 12 {
                let q_gap = 6 + (idx % 3);
                let c_gap = 5 + ((idx + 1) % 4);
                rebuilt.extend(random_bases(&mut random, c_gap as usize));
                q += q_gap;
                c += c_gap;
            }
        }
        contig.clear();
        contig.extend_from_slice(&rebuilt);
        let table = QueryTable::new(
            &query,
            false,
            AnchorConfig::default(),
            ChainConfig::default(),
        )
        .unwrap();
        let context = JoinContext {
            table: &table,
            band: BandConfig::default(),
            limits: JoinLimits {
                min_columns: 80,
                min_identity: 0.7,
            },
        };
        let mut cached = JoinScratch::default();
        cached.prepare(&walks, &context);
        let mut shared_worker = JoinScratch::sharing(&context);
        for at in 0..walks.len() {
            let mut fresh = JoinScratch::default();
            fresh.prepare(&walks, &context);
            let expected = fresh
                .join_through(&walks, at, &contig, 100, &context)
                .unwrap();
            let got = cached
                .join_through(&walks, at, &contig, 100, &context)
                .unwrap();
            let got_shared = shared_worker
                .join_shared(&cached, &walks, at, &contig, 100, &context)
                .unwrap();
            assert_eq!(got, expected, "root {at}");
            assert_eq!(got_shared, expected, "shared root {at}");
        }
        // Twelve walks have eleven gaps; memoization aligns each gap exactly once across all roots
        // and never re-aligns winning gaps to build CIGAR runs.
        assert_eq!(cached.gap_alignments, 11);
        assert_eq!(shared_worker.gap_alignments, 0);
        assert!(cached.held_bytes() <= JoinScratch::bytes(walks.len(), &context));
    }

    #[test]
    fn gap_edit_bounds_sound_against_dp() {
        use crate::align::AlignmentConfig;
        use crate::test_support::random_bases;

        let mut random = rng(0x6a9b_0001);
        let mut matrix = EndpointWorkspace::default();
        let config = AlignmentConfig::default();
        let alphabet = b"ACGTacgtNnRy-";
        let limits = [0.25, 0.5, 0.75, 0.9, 0.95, 1.0];

        for case in 0..600usize {
            let lq = match case % 6 {
                0 => 0,
                1 => random.random_range(1..4),
                2 => random.random_range(3..16),
                _ => random.random_range(10..80),
            };
            let lc = match case % 7 {
                0 => 0,
                1 => random.random_range(1..4),
                _ => random.random_range(1..80),
            };
            let make_seq = |len: usize, mode: usize, r: &mut rand::rngs::StdRng| -> Vec<u8> {
                match mode {
                    0 => random_bases(r, len),
                    1 => (0..len)
                        .map(|_| alphabet[r.random_range(0..alphabet.len())])
                        .collect(),
                    2 => {
                        let mut s = random_bases(r, len);
                        for b in &mut s {
                            if r.random_bool(0.35) {
                                *b = b.to_ascii_lowercase();
                            }
                            if r.random_bool(0.15) {
                                *b = b'N';
                            }
                        }
                        s
                    }
                    _ => {
                        let unit = [b"ACGT".as_slice(), b"AAA", b"AT"][r.random_range(0..3)];
                        unit.iter().copied().cycle().take(len).collect()
                    }
                }
            };
            let q = make_seq(lq, case % 4, &mut random);
            let mut c = if case % 3 == 0 {
                make_seq(lc, (case / 4) % 4, &mut random)
            } else {
                // Mutate q with substitutions, indels, case flips and Ns.
                let mut mutated = Vec::with_capacity(lq + 10);
                let rate = [5u32, 30, 120, 300][case % 4];
                for &b in &q {
                    let roll = random.random_range(0..1000u32);
                    if roll < rate {
                        mutated.push(alphabet[random.random_range(0..alphabet.len())]);
                    } else if roll < rate + rate / 4 {
                        // deletion
                    } else if roll < rate + rate / 2 {
                        mutated.push(b);
                        mutated.push(alphabet[random.random_range(0..alphabet.len())]);
                    } else {
                        mutated.push(if random.random_bool(0.2) {
                            b.to_ascii_lowercase()
                        } else {
                            b
                        });
                    }
                }
                mutated
            };
            if case == 10 {
                c = vec![b'N'; lq.max(5)];
            }
            let path = affine_path(&mut matrix, &q, &c, config, PathEnd::Corner).unwrap();
            let c_counts = counts(&path.runs);
            let actual_edits = c_counts.substitutions + c_counts.insertions + c_counts.deletions;
            let actual_cols = c_counts.columns();
            let bounds = gap_edit_bounds(&q, &c);

            assert!(
                c_counts.matches <= bounds.max_matches,
                "case {case}: matches {} > max_matches {}",
                c_counts.matches,
                bounds.max_matches
            );
            assert!(
                bounds.min_edits <= actual_edits,
                "case {case}: min_edits {} > actual_edits {actual_edits}",
                bounds.min_edits
            );
            assert!(
                actual_cols <= bounds.max_columns,
                "case {case}: cols {actual_cols} > max_columns {}",
                bounds.max_columns
            );
            for &limit in &limits {
                let actual_surplus = c_counts.matches as f64 - limit * actual_cols as f64;
                let ub = bounds.max_surplus(limit);
                assert!(
                    actual_surplus <= ub + 1e-9,
                    "case {case} limit {limit}: actual {actual_surplus} > ub {ub}"
                );
            }
        }
    }

    #[test]
    fn join_pruning_parity_and_skips_impossible_gaps() {
        use crate::align::{AnchorConfig, ChainConfig, Strand};
        use crate::test_support::random_bases;

        let mut random = rng(0x9a95_0042);

        // Adversarial case 1: High-identity flanking walks around an impossible divergent gap
        // must skip DP on the impossible gap while still finding valid joins on the other side.
        let query = random_bases(&mut random, 1_500);
        // Walks: w0 (20bp) --[180bp divergent gap]--> w1 (25bp) --[4bp near-identical]--> w2 (60bp)
        let mut contig = Vec::new();
        contig.extend_from_slice(&query[0..20]);
        let w0 = Walk {
            strand: Strand::Forward,
            contig: 0,
            query: 0,
            length: 20,
        };
        // Completely unrelated 180bp gap (all T vs query random -> huge 1-mer + 3-mer distance).
        contig.extend(std::iter::repeat_n(b'T', 180));
        let c1 = contig.len() as u32;
        contig.extend_from_slice(&query[200..225]);
        let w1 = Walk {
            strand: Strand::Forward,
            contig: c1,
            query: 200,
            length: 25,
        };
        // Tiny 4bp gap with 1 mismatch.
        let mut g1 = query[225..229].to_vec();
        g1[0] = if g1[0] == b'A' { b'C' } else { b'A' };
        contig.extend_from_slice(&g1);
        let c2 = contig.len() as u32;
        contig.extend_from_slice(&query[229..289]);
        let w2 = Walk {
            strand: Strand::Forward,
            contig: c2,
            query: 229,
            length: 60,
        };
        let walks = [w0, w1, w2];
        let table = QueryTable::new(
            &query,
            false,
            AnchorConfig::default(),
            ChainConfig::default(),
        )
        .unwrap();
        let context = JoinContext {
            table: &table,
            band: BandConfig::default(),
            limits: JoinLimits {
                min_columns: 80,
                min_identity: 0.90,
            },
        };
        let mut pruned = JoinScratch::default();
        pruned.prepare(&walks, &context);
        let mut unpruned = JoinScratch::default();
        unpruned.prepare(&walks, &context);
        // Joining through w1 (middle = 1): gap 0 (w0..w1) is impossible at 0.90 identity and
        // must be skipped; gap 1 (w1..w2) succeeds and gives an identical alignment.
        let got = pruned
            .join_through(&walks, 1, &contig, 0, &context)
            .unwrap();
        let expected = unpruned
            .join_through_unpruned(&walks, 1, &contig, 0, &context)
            .unwrap();
        assert_eq!(got, expected);
        assert!(got.is_some());
        assert_eq!(
            pruned.gap_alignments, 1,
            "only the reachable gap is aligned"
        );
        assert_eq!(pruned.gap_skipped, 1, "divergent barrier gap must skip DP");

        // Joining through w0 (middle = 0) cannot cross gap 0 at all -> 0 DP calls!
        let mut pruned0 = JoinScratch::default();
        pruned0.prepare(&walks, &context);
        let got0 = pruned0
            .join_through(&walks, 0, &contig, 0, &context)
            .unwrap();
        let expected0 = unpruned
            .join_through_unpruned(&walks, 0, &contig, 0, &context)
            .unwrap();
        assert_eq!(got0, expected0);
        assert!(got0.is_none());
        assert_eq!(pruned0.gap_alignments, 0);
        assert!(pruned0.gap_skipped >= 1);

        // Randomized & adversarial parity sweep: linear & circular, ambiguous bases, indels,
        // mixed case, high-identity flanking walks around divergent gaps, edge limits.
        let mut total_skipped = 0u64;
        let mut total_found = 0u64;
        for case in 0..120usize {
            let circular = case % 3 == 0;
            let qlen = random.random_range(300..900usize);
            let mut q = random_bases(&mut random, qlen);
            if case % 5 == 0 {
                for pos in (case % 7..q.len()).step_by(19) {
                    q[pos] = b"NnR"[pos % 3];
                }
            }
            if case % 7 == 0 {
                for b in q.iter_mut().step_by(4) {
                    *b = b.to_ascii_lowercase();
                }
            }
            let num_walks = random.random_range(2..=8usize);
            let mut c_seq = Vec::new();
            let mut ws = Vec::new();
            let start_q = if circular {
                random.random_range(0..qlen)
            } else {
                random.random_range(0..qlen / 4)
            };
            let mut cur_q = start_q;
            let mut covered = 0usize;
            for w_idx in 0..num_walks {
                let wlen = random.random_range(15..60usize);
                if covered + wlen >= qlen {
                    break;
                }
                let c_start = c_seq.len() as u32;
                for step in 0..wlen {
                    let mut base = q[(cur_q + step) % qlen];
                    if random.random_bool(0.05) {
                        base = b"ACGTN"[random.random_range(0..5)];
                    }
                    c_seq.push(base);
                }
                ws.push(Walk {
                    strand: Strand::Forward,
                    contig: c_start,
                    query: (cur_q % qlen) as u32,
                    length: wlen as u32,
                });
                cur_q += wlen;
                covered += wlen;
                if w_idx + 1 < num_walks {
                    let qg = random.random_range(0..60usize);
                    let cg = if random.random_bool(0.5) {
                        qg
                    } else {
                        qg.saturating_add(random.random_range(0..15))
                            .saturating_sub(random.random_range(0..10))
                    };
                    if covered + qg >= qlen {
                        break;
                    }
                    // Mix low-divergence, high-divergence, homopolymer, and N-filled gaps.
                    match (case + w_idx) % 4 {
                        0 => {
                            for step in 0..cg {
                                let b = q[(cur_q + step.min(qg.saturating_sub(1))) % qlen];
                                c_seq.push(if random.random_bool(0.15) { b'C' } else { b });
                            }
                        }
                        1 => c_seq.extend(random_bases(&mut random, cg)),
                        2 => c_seq.extend(std::iter::repeat_n(b'A', cg)),
                        _ => {
                            for step in 0..cg {
                                c_seq.push(if step % 3 == 0 { b'N' } else { b'G' });
                            }
                        }
                    }
                    cur_q += qg;
                    covered += qg;
                }
            }
            if ws.len() < 2 {
                continue;
            }
            let tbl = QueryTable::new(
                &q,
                circular,
                AnchorConfig::default(),
                ChainConfig::default(),
            )
            .unwrap();
            let min_id = [0.0, 0.5, 0.75, 0.85, 0.92, 0.98, 1.0, 1.1, f64::NAN][case % 9];
            let min_cols = [0u64, 40, 80, 150, 400][case % 5];
            let ctx = JoinContext {
                table: &tbl,
                band: BandConfig::default(),
                limits: JoinLimits {
                    min_columns: min_cols,
                    min_identity: min_id,
                },
            };
            let mut p_scratch = JoinScratch::default();
            p_scratch.prepare(&ws, &ctx);
            let mut u_scratch = JoinScratch::default();
            u_scratch.prepare(&ws, &ctx);
            let mut shared = JoinScratch::sharing(&ctx);
            for at in 0..ws.len() {
                let mut fresh_p = JoinScratch::default();
                fresh_p.prepare(&ws, &ctx);
                let got = fresh_p.join_through(&ws, at, &c_seq, 50, &ctx).unwrap();
                let got_cached = p_scratch.join_through(&ws, at, &c_seq, 50, &ctx).unwrap();
                let got_shared = shared
                    .join_shared(&p_scratch, &ws, at, &c_seq, 50, &ctx)
                    .unwrap();
                let exp = u_scratch
                    .join_through_unpruned(&ws, at, &c_seq, 50, &ctx)
                    .unwrap();
                assert_eq!(
                    got, exp,
                    "case {case} circular {circular} root {at} limits {:?}",
                    ctx.limits
                );
                assert_eq!(got_cached, exp, "cached case {case} root {at}");
                assert_eq!(got_shared, exp, "shared case {case} root {at}");
                total_skipped += fresh_p.gap_skipped;
                if got.is_some() {
                    total_found += 1;
                }
            }
        }
        assert!(
            total_skipped > 100,
            "expected many skipped gaps, got {total_skipped}"
        );
        assert!(
            total_found > 50,
            "expected many valid joins, got {total_found}"
        );
    }

    #[test]
    fn precomputed_links_match_bruteforce_and_dead_components_skip() {
        use crate::align::{AnchorConfig, ChainConfig, Strand};
        use crate::test_support::random_bases;

        let mut random = rng(0x114c_5a1e);
        // Brute-force O(W^2) link oracle matching original `compute_link` semantics.
        let oracle_link = |walks: &[Walk], at: usize, after: bool, ctx: &JoinContext<'_>| -> u32 {
            let reach = reach(ctx);
            let max_drift = u64::from(ctx.band.max_drift);
            let length = u64::from(ctx.table.query_length());
            let walk = walks[at];
            let mut best: Option<(u64, u64, u32)> = None;
            for (idx, &other) in walks.iter().enumerate() {
                if other.strand != walk.strand {
                    continue;
                }
                let (before, next) = if after { (walk, other) } else { (other, walk) };
                let b_end = u64::from(before.contig) + u64::from(before.length);
                let n_start = u64::from(next.contig);
                if n_start < b_end || n_start - b_end > reach {
                    continue;
                }
                let contig_gap = n_start - b_end;
                let end = i64::from(before.query) + i64::from(before.length);
                let raw_q = i64::from(next.query) - end;
                let qg = if ctx.table.circular() {
                    raw_q.rem_euclid(length as i64)
                } else {
                    raw_q
                };
                let Ok(query_gap) = u64::try_from(qg) else {
                    continue;
                };
                if query_gap > reach || query_gap.abs_diff(contig_gap) > max_drift {
                    continue;
                }
                let rank = (query_gap + contig_gap, contig_gap, idx as u32);
                if best.is_none_or(|saved| rank < saved) {
                    best = Some(rank);
                }
            }
            best.map_or(NO_LINK, |(_, _, idx)| idx)
        };

        // Test both sequential (< 1_024) and parallel (>= 1_024) prepare, linear & circular,
        // heavy ties (same contig_start and contig_end), and both strands.
        let query = random_bases(&mut random, 1_500);
        for circular in [false, true] {
            let table = QueryTable::new(
                &query,
                circular,
                AnchorConfig::default(),
                ChainConfig::default(),
            )
            .unwrap();
            let ctx = JoinContext {
                table: &table,
                band: BandConfig {
                    max_drift: 32,
                    ..BandConfig::default()
                },
                limits: JoinLimits {
                    min_columns: 80,
                    min_identity: 0.9,
                },
            };
            // Dense small set with intentional ties at identical contig starts/ends.
            let mut small_walks = Vec::new();
            for i in 0..180u32 {
                let strand = if i % 2 == 0 {
                    Strand::Forward
                } else {
                    Strand::Reverse
                };
                let contig = (i / 4) * 15 + (i % 3) * 2;
                let length = 15 + (i % 4) * 3;
                let query_pos = (contig + (i % 7) * 5) % 1_400;
                small_walks.push(Walk {
                    strand,
                    contig,
                    query: query_pos,
                    length,
                });
            }
            let mut scratch = JoinScratch::default();
            scratch.prepare(&small_walks, &ctx);
            for (at, links) in scratch.links.iter().enumerate().take(small_walks.len()) {
                assert_eq!(
                    links[1],
                    oracle_link(&small_walks, at, true, &ctx),
                    "forward circular={circular} at={at}"
                );
                assert_eq!(
                    links[0],
                    oracle_link(&small_walks, at, false, &ctx),
                    "backward circular={circular} at={at}"
                );
            }

            // Parallel prepare (>= 1_024 walks) matches oracle on sampled positions.
            let large_walks: Vec<Walk> = (0..1_300u32)
                .map(|i| Walk {
                    strand: if i % 3 == 0 {
                        Strand::Reverse
                    } else {
                        Strand::Forward
                    },
                    contig: (i / 3) * 18 + (i % 5),
                    query: ((i / 3) * 18 + (i % 7) * 3) % 1_450,
                    length: 15 + (i % 5),
                })
                .collect();
            scratch.prepare(&large_walks, &ctx);
            for at in (0..large_walks.len()).step_by(17) {
                assert_eq!(
                    scratch.links[at][1],
                    oracle_link(&large_walks, at, true, &ctx),
                    "parallel forward circular={circular} at={at}"
                );
                assert_eq!(
                    scratch.links[at][0],
                    oracle_link(&large_walks, at, false, &ctx),
                    "parallel backward circular={circular} at={at}"
                );
            }
        }

        // Dead closed component skips all remaining walks after the first visit and matches
        // unpruned reference on every walk.
        let table = QueryTable::new(
            &query,
            false,
            AnchorConfig::default(),
            ChainConfig::default(),
        )
        .unwrap();
        let mut contig = Vec::new();
        let mut dead_walks = Vec::new();
        let mut qpos = 0u32;
        for idx in 0..6u32 {
            let cstart = contig.len() as u32;
            contig.extend_from_slice(&query[qpos as usize..(qpos + 16) as usize]);
            dead_walks.push(Walk {
                strand: Strand::Forward,
                contig: cstart,
                query: qpos,
                length: 16,
            });
            qpos += 16;
            if idx + 1 < 6 {
                // 40bp all-N gap: impossible at 0.95 identity.
                contig.extend(std::iter::repeat_n(b'N', 40));
                qpos += 40;
            }
        }
        let ctx = JoinContext {
            table: &table,
            band: BandConfig::default(),
            limits: JoinLimits {
                min_columns: 80,
                min_identity: 0.95,
            },
        };
        let mut scratch = JoinScratch::default();
        scratch.prepare(&dead_walks, &ctx);
        let mut unpruned = JoinScratch::default();
        unpruned.prepare(&dead_walks, &ctx);
        for at in 0..dead_walks.len() {
            let got = scratch
                .join_through(&dead_walks, at, &contig, 0, &ctx)
                .unwrap();
            let exp = unpruned
                .join_through_unpruned(&dead_walks, at, &contig, 0, &ctx)
                .unwrap();
            assert_eq!(got, exp, "dead component walk {at}");
            assert!(got.is_none());
        }
        assert_eq!(
            scratch.dead_skips, 5,
            "expected 5 subsequent walks in dead component to skip immediately"
        );
    }

    #[test]
    fn shared_concurrent_gap_cache_parallel_parity_content_dedup_and_budget() {
        use crate::align::{AnchorConfig, ChainConfig, Strand};
        use crate::test_support::random_bases;

        let mut random = rng(0x6a95_c0de);
        let query = random_bases(&mut random, 1_600);
        let table = QueryTable::new(
            &query,
            false,
            AnchorConfig::default(),
            ChainConfig::default(),
        )
        .unwrap();
        let context = JoinContext {
            table: &table,
            band: BandConfig::default(),
            limits: JoinLimits {
                min_columns: 80,
                min_identity: 0.75,
            },
        };

        // 1. Tandem-repeat identical gaps across 24 separate components (different walk indices
        //    with identical `(query_gap_bytes, contig_gap_bytes)`) on both Forward and Reverse
        //    strands: content dedup must align each unique gap content only once and match
        //    unpruned serial reference bit-for-bit.
        let mut gap_c = query[40..58].to_vec();
        gap_c[3] = if gap_c[3] == b'A' { b'C' } else { b'A' };
        gap_c[10] = if gap_c[10] == b'G' { b'T' } else { b'G' };
        gap_c.insert(14, b'A');

        for strand in [Strand::Forward, Strand::Reverse] {
            let mut oriented = Vec::new();
            let mut walks = Vec::new();
            let copies = 24usize;
            for _ in 0..copies {
                let c0 = oriented.len() as u32;
                oriented.extend_from_slice(&query[15..40]);
                walks.push(Walk {
                    strand,
                    contig: c0,
                    query: 15,
                    length: 25,
                });
                oriented.extend_from_slice(&gap_c);
                let c1 = oriented.len() as u32;
                oriented.extend_from_slice(&query[58..118]);
                walks.push(Walk {
                    strand,
                    contig: c1,
                    query: 58,
                    length: 60,
                });
                // Spacer far beyond `reach` so copies remain distinct components.
                oriented.extend(std::iter::repeat_n(b'N', 1_200));
            }
            let mut prepared = JoinScratch::default();
            prepared.prepare(&walks, &context);
            let mut unpruned = JoinScratch::default();
            unpruned.prepare(&walks, &context);
            let expected: Vec<Option<Alignment>> = (0..walks.len())
                .map(|at| {
                    unpruned
                        .join_through_unpruned(&walks, at, &oriented, 123, &context)
                        .unwrap()
                })
                .collect();
            assert!(expected.iter().all(Option::is_some));

            // Serial pass over all 48 walks across 24 identical repeat copies must align the gap
            // content exactly once!
            let mut serial = JoinScratch::default();
            serial.prepare(&walks, &context);
            let got_serial: Vec<Option<Alignment>> = (0..walks.len())
                .map(|at| {
                    serial
                        .join_through(&walks, at, &oriented, 123, &context)
                        .unwrap()
                })
                .collect();
            assert_eq!(got_serial, expected, "serial content dedup {strand:?}");
            assert_eq!(
                serial.gap_alignments, 1,
                "expected 24 identical tandem gaps to align once, got {}",
                serial.gap_alignments
            );
            assert!(
                serial.held_bytes() <= JoinScratch::bytes(walks.len(), &context),
                "serial held {} > budget {}",
                serial.held_bytes(),
                JoinScratch::bytes(walks.len(), &context)
            );

            // Parallel Rayon pass sharing `&prepared`: all workers populate and reuse
            // `prepared.shared_gaps` concurrently, matching `expected` bit-for-bit, with worker
            // caches staying empty and `prepared.held_bytes()` strictly within budget.
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(4)
                .build()
                .unwrap();
            let indices: Vec<usize> = (0..walks.len()).collect();
            let (got_par, total_worker_aligns, max_worker_cache_bytes) = pool.install(|| {
                let results: Vec<(Option<Alignment>, u64, usize)> = indices
                    .par_chunks(4)
                    .map(|chunk| {
                        let mut worker = JoinScratch::sharing(&context);
                        let mut out = Vec::with_capacity(chunk.len());
                        for &at in chunk {
                            let aligned = worker
                                .join_shared(&prepared, &walks, at, &oriented, 123, &context)
                                .unwrap();
                            out.push((
                                aligned,
                                worker.gap_alignments,
                                worker.shared_gaps.held_bytes(),
                            ));
                        }
                        out
                    })
                    .flatten()
                    .collect();
                let aligns = results.iter().map(|(_, a, _)| *a).max().unwrap_or(0);
                let worker_cache = results.iter().map(|(_, _, b)| *b).max().unwrap_or(0);
                let alignments: Vec<Option<Alignment>> =
                    results.into_iter().map(|(a, _, _)| a).collect();
                (alignments, aligns, worker_cache)
            });
            assert_eq!(got_par, expected, "parallel shared gap cache {strand:?}");
            assert_eq!(
                max_worker_cache_bytes, 0,
                "workers must store gaps in prepared.shared_gaps, not private caches"
            );
            // At most 4 threads can race on the single cold content entry; far below 24 copies.
            assert!(
                total_worker_aligns <= 4,
                "expected heavy cross-worker sharing, got {total_worker_aligns}"
            );
            assert!(
                prepared.held_bytes() <= JoinScratch::bytes(walks.len(), &context),
                "prepared held {} > budget {}",
                prepared.held_bytes(),
                JoinScratch::bytes(walks.len(), &context)
            );

            // A follow-up sequential call on `prepared` sees 0 new gap alignments (100% warm).
            let got_after: Vec<Option<Alignment>> = (0..walks.len())
                .map(|at| {
                    prepared
                        .join_through(&walks, at, &oriented, 123, &context)
                        .unwrap()
                })
                .collect();
            assert_eq!(got_after, expected);
            assert_eq!(prepared.gap_alignments, 0);
        }

        // 2. Eviction / shard-cap stress: inserting thousands of distinct gap pairs and contents
        //    must keep `held_bytes()` strictly within `JoinScratch::bytes(...)`.
        let mut stress = JoinScratch::default();
        let dummy_walks = vec![
            Walk {
                strand: Strand::Forward,
                contig: 0,
                query: 0,
                length: 20,
            };
            4
        ];
        stress.prepare(&dummy_walks, &context);
        let budget = JoinScratch::bytes(dummy_walks.len(), &context);
        let dummy_runs = vec![
            EditRun::new(crate::align::EditOperation::Match, 5),
            EditRun::new(crate::align::EditOperation::Substitution, 2),
        ];
        for i in 0..8_000u32 {
            let part = Part {
                score: i as i64,
                counts: EditCounts {
                    matches: 5,
                    substitutions: 2,
                    insertions: 0,
                    deletions: 0,
                },
            };
            stress
                .shared_gaps
                .insert_pair((i, i + 1), part, &dummy_runs);
            let h = u64::from(i).wrapping_mul(0x9e37_79b9_7f4a_7c15);
            stress
                .shared_gaps
                .insert_content(h, false, 0, 1, part, &dummy_runs);
        }
        assert!(
            stress.held_bytes() <= budget,
            "stress held {} > budget {budget}",
            stress.held_bytes()
        );
    }
}
