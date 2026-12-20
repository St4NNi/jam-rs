//! Aligns one chain in a band around its diagonals, widening while the alignment runs into an edge.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

// Starting narrow means a short element shared with a long sequence does not cost an alignment
// of all of it.
// Query positions over the origin of a circular query run past the query length.

use super::anchors::{Anchor, QueryTable};
use super::chains::Chain;
use super::cigar::{MAX_RUN_LENGTH, push_run_len};
use super::kernel::{
    AlignmentInput, RawAlignment, WfaProbe, band_contig_span, count_word, finish,
    reverse_complement_into,
};
use super::{
    Alignment, AlignmentConfig, AlignmentError, AlignmentWorkspace, EditOperation, EditRun,
    HIGH_BITS, Interval, bases_match, bases_match_mask_u64, rc_bases_match_u64,
};
use crate::seeds::complement;
use std::hash::Hasher;
use std::mem::size_of;
use std::sync::RwLock;
#[cfg(test)]
use std::sync::atomic::{AtomicUsize, Ordering};

/// Shards of `ChainAlignCache` to minimize contention across parallel alignment threads.
const CACHE_SHARDS: usize = 32;
/// Longer slices retain the original run capacity used for fragment accounting.
const COMPACT_CONTIG: usize = 8_192;
/// Longest kernel target a cache entry holds.
const MAX_TARGET: usize = 65_536;
/// Targets beyond `COMPACT_CONTIG` are kept only up to this share of a shard, as a full shard is
/// cleared at once and a few long entries would drop its many short ones.
const LONG_SHARE: usize = 16;
/// Allocator bytes charged for the three boxes of one entry.
const ENTRY_OVERHEAD: usize = 64;

/// One kernel call apart from its target bytes. The target is the window slice as the kernel
/// reads it, so a forward and a reverse-complemented copy of one slice share an entry. A target
/// known by an exact span of a pack could later replace the hashed bytes here.
#[derive(Clone, Copy, Eq, Hash, PartialEq)]
struct CacheKey {
    table_id: u64,
    /// The direct reverse kernel, which reads the forward slice and never shares with others.
    direct: bool,
    scores: AlignmentConfig,
    /// Content hash for linear queries (so identical slices at different batch offsets share),
    /// or `query_start` for circular queries.
    query_key: u64,
    query_span: u64,
    target_hash: u64,
    target_len: usize,
}

struct CacheEntry {
    query_start: u64,
    target: Box<[u8]>,
    probe: (i32, usize, usize),
    points: Box<[(usize, usize)]>,
    result: Option<RawAlignment>,
}

#[derive(Default)]
struct CacheShard {
    entries: crate::FastMap<CacheKey, CacheEntry>,
    bytes: usize,
}

/// Bounded lock-striped cache deduplicating identical chain alignments across entries and windows.
pub(crate) struct ChainAlignCache {
    shards: Box<[RwLock<CacheShard>]>,
    shard_budget: usize,
    // Search already charges compacted runs. Screen must match its uncached fragment sizes.
    compact_runs: bool,
    #[cfg(test)]
    hits: AtomicUsize,
}

impl Default for ChainAlignCache {
    fn default() -> Self {
        Self::for_search(0)
    }
}

impl ChainAlignCache {
    pub(crate) fn for_search(memory: u64) -> Self {
        Self {
            compact_runs: true,
            ..Self::with_budget((memory / 16).clamp(24 << 20, 192 << 20) as usize)
        }
    }

    /// The longest target keyed. Every target up to `COMPACT_CONTIG` is, as its runs compact.
    fn max_target(&self) -> usize {
        // Long search targets did not repeat in measurements, so search keeps its earlier limit.
        if !self.compact_runs {
            (self.shard_budget / LONG_SHARE).clamp(COMPACT_CONTIG, MAX_TARGET)
        } else if self.shard_budget >= (64 << 20) / CACHE_SHARDS {
            16_384
        } else {
            COMPACT_CONTIG
        }
    }

    // Keep the run compaction policy during retries without retaining any entries.
    pub(crate) fn release(&mut self) {
        self.shard_budget = 0;
        self.shards.fill_with(RwLock::default);
    }

    pub(crate) fn with_budget(total_bytes: usize) -> Self {
        Self {
            shards: (0..CACHE_SHARDS).map(|_| RwLock::default()).collect(),
            shard_budget: total_bytes / CACHE_SHARDS,
            compact_runs: false,
            #[cfg(test)]
            hits: AtomicUsize::new(0),
        }
    }

    fn hash_target(target: &[u8]) -> u64 {
        let mut hasher = crate::fast_hasher();
        hasher.write(target);
        hasher.finish()
    }

    fn shard_index(key: CacheKey) -> usize {
        let mixed = key.target_hash ^ key.query_key.wrapping_mul(0x9e37_79b9_7f4a_7c15);
        (mixed as usize) & (CACHE_SHARDS - 1)
    }

    fn get(
        &self,
        key: CacheKey,
        query_start: u64,
        query: Option<(&[u8], &[u8])>,
        target: &[u8],
        probe: WfaProbe<'_>,
    ) -> Option<Option<RawAlignment>> {
        let shard = self.shards[Self::shard_index(key)]
            .read()
            .unwrap_or_else(|poisoned| poisoned.into_inner());
        let entry = shard.entries.get(&key)?;
        let same_query = entry.query_start == query_start
            || query.is_some_and(|(full, slice)| {
                let start = entry.query_start as usize;
                full.get(start..start + slice.len()) == Some(slice)
            });
        // Different probes may select different exact kernels with different run capacities.
        (same_query
            && entry.target.as_ref() == target
            && entry.probe == (probe.cap, probe.left, probe.right)
            && entry.points.as_ref() == probe.anchor.unwrap_or_default())
        .then(|| {
            #[cfg(test)]
            self.hits.fetch_add(1, Ordering::Relaxed);
            entry.result.as_ref().map(RawAlignment::copy_reserved)
        })
    }

    fn insert(
        &self,
        key: CacheKey,
        query_start: u64,
        target: &[u8],
        probe: WfaProbe<'_>,
        result: Option<&RawAlignment>,
    ) {
        let points = probe.anchor.unwrap_or_default();
        let runs_bytes = result.map_or(0, |raw| raw.runs_capacity() * size_of::<EditRun>());
        let entry_bytes = target.len() + size_of_val(points) + runs_bytes + ENTRY_OVERHEAD;
        let admitted = if target.len() > COMPACT_CONTIG {
            self.shard_budget / LONG_SHARE
        } else {
            self.shard_budget
        };
        if entry_bytes > admitted {
            return;
        }
        let mut shard = self.shards[Self::shard_index(key)]
            .write()
            .unwrap_or_else(|poisoned| poisoned.into_inner());
        if shard.entries.contains_key(&key) {
            return;
        }
        // Avoid growing a full map when the next doubling would evict its entries.
        if shard.entries.len() == shard.entries.capacity()
            && 2 * shard.entries.allocation_size() + shard.bytes + entry_bytes > self.shard_budget
        {
            shard.entries.clear();
            shard.bytes = 0;
        }
        shard.entries.reserve(1);
        if shard.entries.allocation_size() + shard.bytes + entry_bytes > self.shard_budget {
            shard.entries.clear();
            shard.bytes = 0;
        }
        if shard.entries.allocation_size() + entry_bytes > self.shard_budget {
            shard.entries.shrink_to_fit();
            shard.entries.reserve(1);
            if shard.entries.allocation_size() + entry_bytes > self.shard_budget {
                *shard = CacheShard::default();
                return;
            }
        }
        shard.entries.insert(
            key,
            CacheEntry {
                query_start,
                target: Box::from(target),
                probe: (probe.cap, probe.left, probe.right),
                points: Box::from(points),
                result: result.map(RawAlignment::copy_reserved),
            },
        );
        shard.bytes += entry_bytes;
    }

    /// Drops all cached chain alignments.
    pub(crate) fn clear(&self) {
        for shard in &self.shards {
            let mut guard = shard
                .write()
                .unwrap_or_else(|poisoned| poisoned.into_inner());
            guard.entries.clear();
            guard.bytes = 0;
        }
    }

    #[cfg(test)]
    pub(crate) fn usage(&self) -> (usize, usize) {
        let bytes = self.shards.iter().map(|s| s.read().unwrap().bytes).sum();
        (self.hits.load(Ordering::Relaxed), bytes)
    }
}

/// The band that aligns chains and walks: scores, width and the drift of anchors it follows.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct BandConfig {
    /// Scores, the narrowest band and the resident cell limit; the diagonal is set per chain.
    pub alignment: AlignmentConfig,
    /// Largest drift of a chain's anchors off its first diagonal; drifting chains are split.
    pub max_drift: u32,
}

impl Default for BandConfig {
    fn default() -> Self {
        Self {
            alignment: AlignmentConfig::default(),
            max_drift: 1_024,
        }
    }
}

/// Diagonals and bases kept beyond a drift, so that an alignment that follows the drift still
/// has room for the indels around it.
pub(crate) const DRIFT_MARGIN: u32 = 64;

impl BandConfig {
    /// The widest band a chain or walk alignment uses: the configured band or the drift margin.
    pub fn max_band(self) -> u32 {
        self.alignment.band_width.max(self.max_drift + DRIFT_MARGIN)
    }

    /// The largest drift and its margin: how far an alignment may leave the diagonal of the
    /// anchors or walk it follows.
    pub(super) fn drift_margin(self) -> u64 {
        u64::from(self.max_drift + DRIFT_MARGIN)
    }
}

/// The query bases beyond a chain that its first alignment may use on each side.
pub(crate) const FIRST_EXTENSION: u64 = 128;

/// Aligns one chain of `window` (the contig bases `offset..offset + window.len()`), allowing the
/// alignment to reach `reach` query bases beyond the chain on each side. `None` when no positive
/// alignment exists.
pub fn align_chain(
    chain: &Chain,
    window: &[u8],
    offset: u64,
    table: &QueryTable,
    config: BandConfig,
    workspace: &mut AlignmentWorkspace,
    reach: u64,
) -> Result<Option<Alignment>, AlignmentError> {
    align_chain_cached(chain, window, offset, table, config, workspace, None, reach)
}

/// As [`align_chain`], deduplicating repeated kernel alignments through `cache` when provided.
#[allow(clippy::too_many_arguments)]
pub(crate) fn align_chain_cached(
    chain: &Chain,
    window: &[u8],
    offset: u64,
    table: &QueryTable,
    config: BandConfig,
    workspace: &mut AlignmentWorkspace,
    cache: Option<&ChainAlignCache>,
    reach: u64,
) -> Result<Option<Alignment>, AlignmentError> {
    if let Some(exact) = exact_alignment(chain, window, offset, table, config, reach)? {
        return Ok(Some(exact));
    }
    if let Some(exact) = piece_exact(chain, window, offset, table, config, workspace, reach)? {
        return Ok(Some(exact));
    }
    align_kernel_cached(
        chain, window, offset, table, config, workspace, cache, reach,
    )
}

/// Aligns one chain through the banded DP kernel, widening while the alignment runs into an edge.
#[cfg(test)]
fn align_chain_kernel(
    chain: &Chain,
    window: &[u8],
    offset: u64,
    table: &QueryTable,
    config: BandConfig,
    workspace: &mut AlignmentWorkspace,
    reach: u64,
) -> Result<Option<Alignment>, AlignmentError> {
    align_kernel_cached(chain, window, offset, table, config, workspace, None, reach)
}

#[allow(clippy::too_many_arguments)]
fn align_kernel_cached(
    chain: &Chain,
    window: &[u8],
    offset: u64,
    table: &QueryTable,
    config: BandConfig,
    workspace: &mut AlignmentWorkspace,
    cache: Option<&ChainAlignCache>,
    reach: u64,
) -> Result<Option<Alignment>, AlignmentError> {
    let mut buffers = ChainBuffers {
        query: std::mem::take(&mut workspace.chain_query),
        points: std::mem::take(&mut workspace.chain_points),
        guide: std::mem::take(&mut workspace.chain_guide),
        target: std::mem::take(&mut workspace.chain_target),
    };
    let result = align_chain_kernel_with_buf(
        chain,
        window,
        offset,
        table,
        config,
        workspace,
        cache,
        &mut buffers,
        reach,
    );
    workspace.chain_query = buffers.query;
    workspace.chain_points = buffers.points;
    workspace.chain_guide = buffers.guide;
    workspace.chain_target = buffers.target;
    result
}

/// The buffers of one chain alignment, lent by its workspace for the call.
struct ChainBuffers {
    query: Vec<u8>,
    points: Vec<(usize, usize)>,
    guide: Vec<(usize, usize)>,
    target: Vec<u8>,
}

#[allow(clippy::too_many_arguments)]
fn align_chain_kernel_with_buf(
    chain: &Chain,
    window: &[u8],
    offset: u64,
    table: &QueryTable,
    config: BandConfig,
    workspace: &mut AlignmentWorkspace,
    cache: Option<&ChainAlignCache>,
    buffers: &mut ChainBuffers,
    reach: u64,
) -> Result<Option<Alignment>, AlignmentError> {
    let ChainBuffers {
        query: bases,
        points,
        guide,
        target: oriented,
    } = buffers;
    let geometry = ChainGeometry::new(chain, window.len() as u64, table, config, reach);
    let a = u64::from(table.anchors().a);
    let length = u64::from(table.query_length());
    let coverage = (chain.anchors.len() as u64).saturating_mul(u64::from(table.anchors().stride));
    let spacer_bounded = !table.circular()
        && table
            .piece_bounds(geometry.first_query, geometry.first_query + geometry.span)
            .is_some();
    let max_flank = if spacer_bounded { 2_048 } else { 512 };
    let widest = geometry.stretch(geometry.extension);
    let widest_right = widest.query_span - widest.left - geometry.span.min(widest.query_span);
    // A window that reaches at most the margin beyond the chain always counts as run into: the
    // chain itself starts within the margin. So the first window reaches past the margin.
    let mut narrow = FIRST_EXTENSION;
    let mut intermediate = false;
    while narrow <= geometry.margin {
        narrow = narrow.saturating_mul(2);
        intermediate = !intermediate;
    }
    let mut narrow = narrow.min(geometry.extension);
    loop {
        let next = narrow.saturating_mul(2).min(geometry.extension);
        let stretch = geometry.stretch(narrow);
        // An interior optimum alone cannot exclude a better match in the additional flanks
        // of the original fourfold step. Only omit rows wholly outside the band.
        if intermediate && narrow < next && !geometry.covers_band(&stretch, &geometry.stretch(next))
        {
            narrow = next;
            intermediate = false;
            continue;
        }
        let Stretch {
            query_start,
            left,
            query_span,
            contig_low,
            contig_high,
        } = stretch;
        let (forward_low, forward_high) = if chain.strand.is_reverse() {
            (
                window.len() as u64 - contig_high,
                window.len() as u64 - contig_low,
            )
        } else {
            (contig_low, contig_high)
        };
        let scores = AlignmentConfig {
            band_width: geometry.band,
            diagonal_offset: (geometry.first_contig - contig_low) as i64 - left as i64
                + geometry.centre,
            ..config.alignment
        };
        let query = if table.circular() {
            bases.clear();
            table.copy_bases(query_start, query_span, bases)?;
            bases.as_slice()
        } else {
            table
                .query()
                .get(query_start as usize..(query_start + query_span) as usize)
                .ok_or(AlignmentError::EndpointOutsideWindow)?
        };
        let input = AlignmentInput {
            query,
            query_offset: query_start,
            contig: &window[forward_low as usize..forward_high as usize],
            contig_offset: offset + forward_low,
        };
        let right = query_span - left - geometry.span.min(query_span);
        let drift = geometry.margin.saturating_sub(u64::from(DRIFT_MARGIN));
        points.clear();
        if drift <= 160
            && chain.anchors.len() > 1
            && geometry.band <= 256
            && geometry.span >= 256
            && coverage.saturating_mul(4) >= geometry.span
            && left.max(right) <= max_flank
        {
            let mut next = 0;
            for (anchor, &offset) in chain.anchors.iter().zip(&chain.offsets) {
                if offset >= next || u64::from(anchor.contig) == geometry.last_contig {
                    points.push((
                        left as usize + offset as usize,
                        (u64::from(anchor.contig) - contig_low) as usize,
                    ));
                    next = offset.saturating_add(256);
                }
            }
        }
        let cap = if (chain.anchors.len() == 1 && query_span >= 128)
            || drift > 160
            || (points.is_empty()
                && query_span >= 256
                && coverage.saturating_mul(2) < geometry.span)
        {
            0
        } else if geometry.band <= 256 && coverage.saturating_mul(2) >= geometry.span {
            512
        } else {
            160
        };
        guide.clear();
        let mut last_diag = i64::MIN;
        for (idx, (anchor, &off)) in chain.anchors.iter().zip(&chain.offsets).enumerate() {
            let row = left as usize + off as usize;
            let col = (u64::from(anchor.contig) - contig_low) as usize;
            let diag = col as i64 - row as i64;
            let is_last = idx + 1 == chain.anchors.len();
            if guide.is_empty() || diag != last_diag || is_last {
                guide.push((row, col));
                last_diag = diag;
            }
        }
        let probe = WfaProbe {
            cap,
            left: left as usize,
            right: right as usize,
            anchor: (!points.is_empty()).then_some(points.as_slice()),
            guide: guide.as_slice(),
        };
        let query_clean = table.query_clean();
        let keyed = cache
            .filter(|cache| input.contig.len() <= cache.max_target())
            .map(|cache| {
                // Orient reverse slices so both strands share unified cache entries.
                let target = if chain.strand.is_reverse() {
                    reverse_complement_into(input.contig, oriented);
                    oriented.as_slice()
                } else {
                    input.contig
                };
                let query_key = if table.circular() {
                    query_start
                } else {
                    ChainAlignCache::hash_target(input.query)
                };
                let key = CacheKey {
                    table_id: table.table_id(),
                    direct: false,
                    scores,
                    query_key,
                    query_span,
                    target_hash: ChainAlignCache::hash_target(target),
                    target_len: target.len(),
                };
                (cache, key, target)
            });
        let query_check = (!table.circular()).then_some((table.query(), input.query));
        let raw = if let Some((cache, key, target)) = keyed
            && let Some(cached) = cache.get(key, query_start, query_check, target, probe)
        {
            match cached {
                Some(raw) => raw,
                None => return Ok(None),
            }
        } else {
            let computed = match keyed {
                // The target is the slice as oriented for the key, so it is not oriented again.
                Some((_, _, target)) => {
                    workspace.align_raw_oriented(input.query, target, scores, probe, query_clean)
                }
                None => workspace.align_raw_probed(input, chain.strand, scores, probe, query_clean),
            };
            match computed {
                Ok(mut raw) => {
                    if let Some((cache, key, target)) = keyed {
                        if cache.compact_runs && input.contig.len() <= COMPACT_CONTIG {
                            raw.shrink_runs();
                        }
                        cache.insert(key, query_start, target, probe, Some(&raw));
                    }
                    raw
                }
                Err(AlignmentError::NoAlignment) => {
                    if let Some((cache, key, target)) = keyed {
                        cache.insert(key, query_start, target, probe, None);
                    }
                    return Ok(None);
                }
                Err(error) => return Err(error),
            }
        };
        let dead_sides = raw.dead_sides();
        let alignment = finish(raw, input, chain.strand)?;
        let (aligned_start, aligned_end) = (
            alignment.query_interval.start - query_start,
            alignment.query_interval.end - query_start,
        );
        let (mut left_done, mut right_done) = geometry.exhausted_sides(&stretch, &widest);
        // A side certified dead across a 64-N spacer cannot extend further unless the band clipped.
        if (dead_sides & 1) != 0
            && (contig_low == 0
                || aligned_start as i64 + scores.diagonal_offset - i64::from(scores.band_width)
                    >= 0)
        {
            left_done = true;
        }
        if (dead_sides & 2) != 0
            && (contig_high == window.len() as u64
                || aligned_end as i64 + scores.diagonal_offset + i64::from(scores.band_width)
                    <= input.contig.len() as i64)
        {
            right_done = true;
        }
        // Keep widening when the full query would trigger endpoint completion.
        let needs_complete = !table.circular()
            && query_span < length
            && widest.query_span == length
            && alignment.query_interval.start <= a
            && length.saturating_sub(alignment.query_interval.end) <= a;
        let runs_into_edge = (!left_done && left < widest.left && aligned_start <= geometry.margin)
            || (!right_done && right < widest_right && query_span - aligned_end <= geometry.margin)
            || needs_complete;
        if runs_into_edge && narrow < geometry.extension {
            narrow = next;
            intermediate = !intermediate;
            continue;
        }
        // An alignment of the whole query that stops within an anchor length of both ends is
        // completed through them.
        if query_span == length && aligned_start <= a && query_span - aligned_end <= a {
            return workspace
                .complete_current(alignment, input, a as usize, scores)
                .map(Some);
        }
        return Ok(Some(alignment));
    }
}

/// The alignment of a chain whose anchors all lie on one diagonal along which the query and the
/// window are equal, without the kernel. Circular queries wrap over the origin along the widest
/// stretch of the chain. When both are copies of one short linear repeat, the diagonal of the
/// chain is taken as it is.
fn exact_alignment(
    chain: &Chain,
    window: &[u8],
    offset: u64,
    table: &QueryTable,
    config: BandConfig,
    reach: u64,
) -> Result<Option<Alignment>, AlignmentError> {
    if config.alignment.validate().is_err()
        || chain.anchors.is_empty()
        || chain.anchors.len() != chain.offsets.len()
    {
        return Ok(None);
    }
    let query = table.query();
    let length = query.len() as u64;
    if length == 0 {
        return Ok(None);
    }
    let (query_start, contig_start, paired) = if table.circular() {
        let first = chain.anchors[0];
        let first_contig = i64::from(first.contig);
        let first_offset = chain.offsets[0];
        if first_offset != 0 {
            return Ok(None);
        }
        let same_diagonal = chain
            .anchors
            .iter()
            .zip(&chain.offsets)
            .all(|(anchor, &off)| {
                let Some(delta) = off.checked_sub(first_offset) else {
                    return false;
                };
                i64::from(anchor.contig) - first_contig == i64::from(delta)
                    && (u64::from(first.query) + u64::from(delta)) % length
                        == u64::from(anchor.query)
            });
        if !same_diagonal {
            return Ok(None);
        }
        let geometry = ChainGeometry::new(chain, window.len() as u64, table, config, reach);
        if geometry.span > length {
            return Ok(None);
        }
        let widest = geometry.stretch(geometry.extension);
        let contig_start = geometry.first_contig - widest.left;
        let paired = widest
            .query_span
            .min((window.len() as u64).saturating_sub(contig_start));
        (widest.query_start, contig_start, paired)
    } else {
        let diagonal_of = |anchor: &Anchor| i64::from(anchor.contig) - i64::from(anchor.query);
        let diagonal = diagonal_of(&chain.anchors[0]);
        if !chain
            .anchors
            .iter()
            .all(|anchor| diagonal_of(anchor) == diagonal)
        {
            return Ok(None);
        }
        let (query_start, contig_start) = ((-diagonal).max(0) as u64, diagonal.max(0) as u64);
        let paired = (length - query_start).min((window.len() as u64).saturating_sub(contig_start));
        (query_start, contig_start, paired)
    };
    if paired == 0 {
        return Ok(None);
    }
    let equal = exact_bases_match(
        query,
        window,
        query_start as usize,
        contig_start as usize,
        paired as usize,
        chain.strand.is_reverse(),
    ) || (!table.circular() && table.periodic_pair(window).is_some());
    if !equal {
        return Ok(None);
    }
    let (low, high) = if chain.strand.is_reverse() {
        (
            window.len() as u64 - contig_start - paired,
            window.len() as u64 - contig_start,
        )
    } else {
        (contig_start, contig_start + paired)
    };
    let chunks = paired.div_ceil(u64::from(MAX_RUN_LENGTH)) as usize;
    let mut runs = Vec::with_capacity(chunks);
    push_run_len(&mut runs, EditOperation::Match, paired);
    let alignment = Alignment {
        score: config
            .alignment
            .match_score
            .checked_mul(i32::try_from(paired).map_err(|_| AlignmentError::LengthOverflow)?)
            .ok_or(AlignmentError::LengthOverflow)?,
        strand: chain.strand,
        query_interval: Interval::new(query_start, query_start + paired)?,
        contig_interval: Interval::new(offset + low, offset + high)?,
        runs,
    };
    Ok(Some(alignment))
}

/// Exact match bounded by query spacers (e.g. `jam screen` 64-N batch spacers). Verifies spacer
/// isolation and earliest-diagonal ties on tiny flank slices without orienting the whole window.
fn piece_exact(
    chain: &Chain,
    window: &[u8],
    offset: u64,
    table: &QueryTable,
    config: BandConfig,
    workspace: &mut AlignmentWorkspace,
    reach: u64,
) -> Result<Option<Alignment>, AlignmentError> {
    let base_cfg = config.alignment;
    if table.circular()
        || base_cfg.validate().is_err()
        || base_cfg.mismatch_score >= 0
        || base_cfg.gap_extend_score >= 0
        || chain.anchors.is_empty()
        || chain.anchors.len() != chain.offsets.len()
    {
        return Ok(None);
    }
    let diag_of = |a: &Anchor| i64::from(a.contig) - i64::from(a.query);
    let diag = diag_of(&chain.anchors[0]);
    if !chain.anchors.iter().all(|a| diag_of(a) == diag) {
        return Ok(None);
    }
    let a = u64::from(table.anchors().a);
    let first_q = u64::from(chain.anchors[0].query);
    let last_q = u64::from(chain.anchors[chain.anchors.len() - 1].query) + a;
    let Some((piece_lo, piece_hi)) = table.piece_bounds(first_q, last_q) else {
        return Ok(None);
    };
    let wlen = window.len() as u64;
    let q_lo = piece_lo.max((-diag).max(0) as u64);
    let q_hi = piece_hi.min((wlen as i64 - diag).max(0) as u64);
    let paired = q_hi.saturating_sub(q_lo);
    let full_piece = q_lo == piece_lo && q_hi == piece_hi;
    if paired == 0 || (!full_piece && paired != wlen) {
        return Ok(None);
    }
    let c_lo = (q_lo as i64 + diag) as u64;
    let query = table.query();
    let reverse = chain.strand.is_reverse();
    if !exact_bases_match(
        query,
        window,
        q_lo as usize,
        c_lo as usize,
        paired as usize,
        reverse,
    ) {
        return Ok(None);
    }
    let geometry = ChainGeometry::new(chain, wlen, table, config, reach);
    let widest = geometry.stretch(geometry.extension);
    let widest_right = widest.query_span - widest.left - geometry.span.min(widest.query_span);
    let (mut narrow, mut intermediate) = (FIRST_EXTENSION, false);
    while narrow <= geometry.margin {
        narrow = narrow.saturating_mul(2);
        intermediate = !intermediate;
    }
    narrow = narrow.min(geometry.extension);
    let next = narrow.saturating_mul(2).min(geometry.extension);
    let mut stretch = geometry.stretch(narrow);
    if intermediate && narrow < next && !geometry.covers_band(&stretch, &geometry.stretch(next)) {
        narrow = next;
        stretch = geometry.stretch(narrow);
    }
    let s_end = stretch.query_start + stretch.query_span;
    if q_lo < stretch.query_start || q_hi > s_end {
        return Ok(None);
    }
    let (a_start, a_end) = (q_lo - stretch.query_start, q_hi - stretch.query_start);
    let right = stretch.query_span - stretch.left - geometry.span.min(stretch.query_span);
    let (left_done, right_done) = geometry.exhausted_sides(&stretch, &widest);
    let length = u64::from(table.query_length());
    let needs_complete = stretch.query_span < length
        && widest.query_span == length
        && q_lo <= a
        && length.saturating_sub(q_hi) <= a;
    let runs_edge = (!left_done && stretch.left < widest.left && a_start <= geometry.margin)
        || (!right_done && right < widest_right && stretch.query_span - a_end <= geometry.margin)
        || needs_complete;
    if (runs_edge && narrow < geometry.extension)
        || (stretch.query_span == length && a_start <= a && stretch.query_span - a_end <= a)
    {
        return Ok(None);
    }
    let scores = AlignmentConfig {
        band_width: geometry.band,
        diagonal_offset: (geometry.first_contig - stretch.contig_low) as i64 - stretch.left as i64
            + geometry.centre,
        ..base_cfg
    };
    if scores.max_cells <= (scores.band_width as usize).saturating_add(1) {
        return Ok(None);
    }
    let score = scores
        .match_score
        .checked_mul(i32::try_from(paired).map_err(|_| AlignmentError::LengthOverflow)?)
        .ok_or(AlignmentError::LengthOverflow)?;
    let q_slice = &query[stretch.query_start as usize..s_end as usize];
    let c_len = (stretch.contig_high - stretch.contig_low) as usize;
    let known = |b: u8| matches!(b | 0x20, b'a' | b'c' | b'g' | b't');
    let orient_sub = |lo: usize, hi: usize, buf: &mut Vec<u8>| {
        let (o_lo, o_hi) = (
            stretch.contig_low as usize + lo,
            stretch.contig_low as usize + hi,
        );
        if reverse {
            let (f_lo, f_hi) = (window.len() - o_hi, window.len() - o_lo);
            reverse_complement_into(&window[f_lo..f_hi], buf);
        } else {
            buf.clear();
            buf.extend_from_slice(&window[o_lo..o_hi]);
        }
    };
    let mut sub_buf = std::mem::take(&mut workspace.chain_target);
    let check_flank = |ws: &mut AlignmentWorkspace,
                       buf: &mut Vec<u8>,
                       q_lo_r: usize,
                       q_hi_r: usize,
                       sp_len: usize,
                       rev_flank: bool|
     -> bool {
        let flen = q_hi_r - q_lo_r;
        if flen == 0 {
            return true;
        }
        if flen > 512 || sp_len < 16 {
            return false;
        }
        let Some((fc_lo, fc_hi, fd0)) = band_contig_span(q_lo_r, q_hi_r, c_len, scores) else {
            return false;
        };
        if fc_lo >= fc_hi {
            return true;
        }
        orient_sub(fc_lo, fc_hi, buf);
        let sub_cfg = AlignmentConfig {
            diagonal_offset: fd0,
            ..scores
        };
        ws.flank_dead(
            &q_slice[q_lo_r..q_hi_r],
            buf,
            0,
            flen,
            sub_cfg,
            rev_flank,
            sp_len,
        )
        .is_some_and(|best| best < score)
    };
    let (q0, q1) = (a_start as usize, a_end as usize);
    let mut ok = true;
    if !full_piece {
        // Whole window matched inside `q_slice`: global max score; only reject if an earlier row ties.
        let band = i64::from(scores.band_width);
        let max_d = scores.diagonal_offset.saturating_add(band).min(0);
        let min_r = (-max_d) as usize;
        if q0 > min_r {
            let w_usize = wlen as usize;
            let earlier = &q_slice[min_r..q0 + w_usize.min(12) - 1];
            orient_sub(0, w_usize.min(12), &mut sub_buf);
            ok = if let Some(word) = sub_buf.first_chunk::<12>() {
                super::known_bases(word)
                    && count_word(earlier, word, super::known_bases(earlier)) == 0
            } else {
                orient_sub(0, w_usize, &mut sub_buf);
                !earlier
                    .windows(w_usize)
                    .any(|w| w.eq_ignore_ascii_case(&sub_buf))
            };
        }
    } else {
        if q0 > 0 {
            let mut sp_lo = q0;
            while sp_lo > 0 && !known(q_slice[sp_lo - 1]) {
                sp_lo -= 1;
            }
            ok = check_flank(workspace, &mut sub_buf, 0, sp_lo, q0 - sp_lo, false);
        }
        if ok && q1 < q_slice.len() {
            let mut sp_hi = q1;
            while sp_hi < q_slice.len() && !known(q_slice[sp_hi]) {
                sp_hi += 1;
            }
            ok = check_flank(
                workspace,
                &mut sub_buf,
                sp_hi,
                q_slice.len(),
                sp_hi - q1,
                true,
            );
        }
        if ok && let Some((sc_lo, sc_hi, sd0)) = band_contig_span(q0, q1, c_len, scores) {
            let (m_sub, n_sub) = (q1 - q0, sc_hi - sc_lo);
            let band = i64::from(scores.band_width);
            let d_local = (c_lo - stretch.contig_low) as i64 - sc_lo as i64;
            let min_d = sd0.saturating_sub(band).max(0);
            if d_local < min_d || (d_local as usize) + m_sub > n_sub {
                ok = false;
            } else if d_local > min_d {
                let (min_d, d) = (min_d as usize, d_local as usize);
                let end = (d + m_sub.min(12) - 1).min(n_sub);
                orient_sub(sc_lo + min_d, sc_lo + end, &mut sub_buf);
                let needle = &q_slice[q0..q1];
                ok = if let Some(word) = needle.first_chunk::<12>() {
                    super::known_bases(word)
                        && count_word(&sub_buf, word, super::known_bases(&sub_buf)) == 0
                } else {
                    !sub_buf
                        .windows(m_sub)
                        .any(|w| w.eq_ignore_ascii_case(needle))
                };
            }
        } else {
            ok = false;
        }
    }
    workspace.chain_target = sub_buf;
    if !ok {
        return Ok(None);
    }
    let (low, high) = if reverse {
        (wlen - c_lo - paired, wlen - c_lo)
    } else {
        (c_lo, c_lo + paired)
    };
    let chunks = paired.div_ceil(u64::from(MAX_RUN_LENGTH)) as usize;
    let mut runs = Vec::with_capacity(chunks);
    push_run_len(&mut runs, EditOperation::Match, paired);
    Ok(Some(Alignment {
        score,
        strand: chain.strand,
        query_interval: Interval::new(q_lo, q_hi)?,
        contig_interval: Interval::new(offset + low, offset + high)?,
        runs,
    }))
}

/// Checks whether `paired` bases starting at `query_start` (wrapping around `query.len()`) match
/// the oriented `window` bases starting at `contig_start`, using 64-bit word matching on both
/// forward and reverse-complement strands while preserving exact `bases_match` semantics.
fn exact_bases_match(
    query: &[u8],
    window: &[u8],
    query_start: usize,
    contig_start: usize,
    paired: usize,
    reverse: bool,
) -> bool {
    let query_len = query.len();
    let mut at = 0usize;
    while at < paired {
        let from = (query_start + at) % query_len;
        let piece = (paired - at).min(query_len - from);
        let query_slice = &query[from..from + piece];
        if reverse {
            let rev_end = window.len() - contig_start - at;
            let contig_slice = &window[rev_end - piece..rev_end];
            let mut i = 0usize;
            while i + 8 <= piece {
                let qw = u64::from_ne_bytes(query_slice[i..i + 8].try_into().unwrap());
                let c_start = piece - i - 8;
                let cw = u64::from_ne_bytes(contig_slice[c_start..c_start + 8].try_into().unwrap());
                if !rc_bases_match_u64(qw, cw) {
                    return false;
                }
                i += 8;
            }
            while i < piece {
                if !bases_match(query_slice[i], complement(contig_slice[piece - 1 - i])) {
                    return false;
                }
                i += 1;
            }
        } else {
            let contig_slice = &window[contig_start + at..contig_start + at + piece];
            let (q_chunks, q_tail) = query_slice.as_chunks::<8>();
            let (c_chunks, c_tail) = contig_slice.as_chunks::<8>();
            for (&qc, &cc) in q_chunks.iter().zip(c_chunks) {
                if bases_match_mask_u64(u64::from_ne_bytes(qc), u64::from_ne_bytes(cc)) != HIGH_BITS
                {
                    return false;
                }
            }
            for (&q, &c) in q_tail.iter().zip(c_tail) {
                if !bases_match(q, c) {
                    return false;
                }
            }
        }
        at += piece;
    }
    true
}

/// The band and the window choices of one chain.
struct ChainGeometry {
    circular: bool,
    /// The query length.
    length: u64,
    a: u64,
    window_length: u64,
    /// The oriented window and query positions of the first anchor.
    first_contig: u64,
    first_query: u64,
    /// The oriented window position of the last anchor.
    last_contig: u64,
    /// Query bases from the first anchor's start to the last anchor's end.
    span: u64,
    /// The bases a side may reach beyond its window bases: the largest drift and its margin.
    slack: u64,
    /// The drift of this chain's anchors plus the drift margin.
    margin: u64,
    /// The band centre, counted from the first anchor's diagonal.
    centre: i64,
    band: u32,
    /// The most query bases an alignment may reach beyond the chain on each side.
    extension: u64,
}

impl ChainGeometry {
    fn new(
        chain: &Chain,
        window_length: u64,
        table: &QueryTable,
        config: BandConfig,
        reach: u64,
    ) -> Self {
        let length = u64::from(table.query_length());
        let a = u64::from(table.anchors().a);
        let first = chain.anchors[0];
        let first_contig = u64::from(first.contig);
        // The lowest and highest diagonal of the anchors, counted from the first anchor's.
        let (low, high) = chain.anchors.iter().zip(&chain.offsets).fold(
            (0i64, 0i64),
            |(low, high), (anchor, &offset)| {
                let diagonal = i64::from(anchor.contig) - first_contig as i64 - i64::from(offset);
                (low.min(diagonal), high.max(diagonal))
            },
        );
        let drift = low.unsigned_abs().max(high.unsigned_abs());
        let margin = drift + u64::from(DRIFT_MARGIN);
        let band_width = config.alignment.band_width;
        // A band wider than the configured one follows the middle of the anchor diagonals: a
        // chain that drifts to one side needs half its drift range on each side, not all of it.
        let (centre, band) = if margin > u64::from(band_width) {
            let centre = low + (high - low) / 2;
            let half = (high - centre).max(centre - low).unsigned_abs() + u64::from(DRIFT_MARGIN);
            (centre, band_width.max(half as u32))
        } else {
            (0, band_width.max(margin as u32))
        };
        Self {
            circular: table.circular(),
            length,
            a,
            window_length,
            first_contig,
            first_query: u64::from(first.query),
            last_contig: u64::from(chain.anchors[chain.anchors.len() - 1].contig),
            span: u64::from(*chain.offsets.last().unwrap_or(&0)) + a,
            slack: config.drift_margin(),
            margin,
            centre,
            band,
            extension: reach.min(length),
        }
    }

    fn exhausted_sides(&self, inner: &Stretch, outer: &Stretch) -> (bool, bool) {
        if self.circular {
            return (false, false);
        }
        // In inner coordinates the band is row + diagonal +/- width. At row zero only
        // column zero may remain on a clipped left edge. Beyond the right edge no cell fits.
        let diagonal =
            (self.first_contig - inner.contig_low) as i64 - inner.left as i64 + self.centre;
        let width = i64::from(self.band);
        let columns = (inner.contig_high - inner.contig_low) as i64;
        let left = inner.contig_low == outer.contig_low
            && (inner.left == outer.left || diagonal + width <= 0);
        let right = inner.contig_high == outer.contig_high
            && (inner.query_span - inner.left == outer.query_span - outer.left
                || inner.query_span as i64 + diagonal - width >= columns);
        (left, right)
    }

    fn covers_band(&self, inner: &Stretch, outer: &Stretch) -> bool {
        let (left, right) = self.exhausted_sides(inner, outer);
        left && right
    }

    /// The stretch of an alignment that may extend by `extension` query bases beyond the chain.
    fn stretch(&self, extension: u64) -> Stretch {
        let (length, a, span) = (self.length, self.a, self.span);
        let after = self.window_length.saturating_sub(self.last_contig + a);
        let (query_start, left, query_span) = if self.circular {
            // The query bases beyond the chain are split between its sides, but a side without
            // window bases gives its share to the other, so a whole linear copy is not cut short.
            let room = length.saturating_sub(span).min(2 * extension);
            let right = (room - room / 2).min(after);
            let left = (room - right).min(self.first_contig);
            let right = room - left;
            // Query bases beyond the contig bases that the window has on a side can only be a
            // long gap, so the stretch does not reach further than those and the drift allowance.
            let (left, right) = (
                left.min(self.first_contig + self.slack),
                right.min(after + self.slack),
            );
            (
                (self.first_query + length - left) % length,
                left,
                span.min(length) + left + right,
            )
        } else {
            let left = extension
                .min(self.first_query)
                .min(self.first_contig + self.slack);
            let end = (self.first_query + span + extension.min(after + self.slack)).min(length);
            (
                self.first_query - left,
                left,
                end - (self.first_query - left),
            )
        };
        let contig_low = self.first_contig.saturating_sub(left + self.margin);
        let contig_high =
            (self.last_contig + a + (query_span - left - span.min(query_span)) + self.margin)
                .min(self.window_length);
        Stretch {
            query_start,
            left,
            query_span,
            contig_low,
            contig_high,
        }
    }
}

/// The query bases and the oriented contig range that one alignment of a chain reads.
struct Stretch {
    /// The first query position; the stretch may run on over the origin of a circular query.
    query_start: u64,
    /// The query bases before the chain.
    left: u64,
    query_span: u64,
    /// The oriented window positions `contig_low..contig_high`.
    contig_low: u64,
    contig_high: u64,
}

#[cfg(test)]
#[path = "chain_alignment_tests.rs"]
mod tests;

#[cfg(test)]
mod cache_tests {
    use super::*;
    use crate::align::{AnchorConfig, CHAINING_BYTES, ChainConfig, MAX_EXAMINED, window_chains};
    use crate::seeds::reverse_complement;
    use crate::test_support::{random_bases, rng, with_substitutions};

    /// Reverse hits on targets shorter than the query share forward `ChainAlignCache` entries.
    #[test]
    fn strand_cache_shared() {
        let mut random = rng(0x57a4_dcac);
        let query = random_bases(&mut random, 2_000);
        // Sparse 91% copy with `(len - 15) % 4 == 0` so both strands share exact anchor positions.
        let copy = with_substitutions(&mut random, &query[500..1_003], 0.91);
        let rev_copy = reverse_complement(&copy);
        let table = QueryTable::new(
            &query,
            false,
            AnchorConfig::default(),
            ChainConfig::default(),
        )
        .unwrap();
        let config = BandConfig::default();
        let cache = ChainAlignCache::with_budget(8 << 20);
        let mut ws = AlignmentWorkspace::default();
        let fwd_chains = window_chains(
            &table,
            &copy,
            &mut Vec::new(),
            CHAINING_BYTES,
            MAX_EXAMINED,
            &|| false,
        )
        .unwrap()
        .chains;
        let rev_chains = window_chains(
            &table,
            &rev_copy,
            &mut Vec::new(),
            CHAINING_BYTES,
            MAX_EXAMINED,
            &|| false,
        )
        .unwrap()
        .chains;
        assert!(!fwd_chains.is_empty() && !rev_chains.is_empty());
        let fwd_res = align_chain_cached(
            &fwd_chains[0],
            &copy,
            0,
            &table,
            config,
            &mut ws,
            Some(&cache),
            2_000,
        )
        .unwrap();
        let hits_before = cache.usage().0;
        let rev_res = align_chain_cached(
            &rev_chains[0],
            &rev_copy,
            0,
            &table,
            config,
            &mut ws,
            Some(&cache),
            2_000,
        )
        .unwrap();
        let expected_rev =
            align_chain(&rev_chains[0], &rev_copy, 0, &table, config, &mut ws, 2_000).unwrap();
        assert_eq!(rev_res, expected_rev);
        assert!(fwd_res.is_some());
        assert!(
            cache.usage().0 > hits_before,
            "reverse hit should reuse forward cache entry"
        );
    }

    /// Spacer-bounded chains preserve exact alignment parity with and without `ChainAlignCache`.
    #[test]
    fn spacer_bounds_exact() {
        let mut random = rng(0x59ac_e264);
        let left_piece = random_bases(&mut random, 1_500);
        let mid_piece = random_bases(&mut random, 1_200);
        let right_piece = random_bases(&mut random, 1_500);
        let query = [
            left_piece.as_slice(),
            &[b'N'; 64],
            mid_piece.as_slice(),
            &[b'N'; 64],
            right_piece.as_slice(),
        ]
        .concat();
        // Mutate the first 64 bp of `mid_piece` so the first anchor starts ~64 bp after the spacer.
        let mut window = random_bases(&mut random, 4_000);
        let mut hit = with_substitutions(&mut random, &mid_piece, 0.94);
        for pos in (0..64).step_by(8) {
            hit[pos] = if hit[pos] == b'A' { b'C' } else { b'A' };
        }
        window[1_200..1_200 + hit.len()].copy_from_slice(&hit);
        let table = QueryTable::new(
            &query,
            false,
            AnchorConfig::default(),
            ChainConfig::default(),
        )
        .unwrap();
        let chains = window_chains(
            &table,
            &window,
            &mut Vec::new(),
            CHAINING_BYTES,
            MAX_EXAMINED,
            &|| false,
        )
        .unwrap()
        .chains;
        assert!(!chains.is_empty());
        let cache = ChainAlignCache::with_budget(8 << 20);
        let mut ws = AlignmentWorkspace::default();
        for chain in &chains {
            let uncached = align_chain(
                chain,
                &window,
                0,
                &table,
                BandConfig::default(),
                &mut ws,
                5_000,
            )
            .unwrap();
            let cached_1 = align_chain_cached(
                chain,
                &window,
                0,
                &table,
                BandConfig::default(),
                &mut ws,
                Some(&cache),
                5_000,
            )
            .unwrap();
            let cached_2 = align_chain_cached(
                chain,
                &window,
                0,
                &table,
                BandConfig::default(),
                &mut ws,
                Some(&cache),
                5_000,
            )
            .unwrap();
            assert_eq!(cached_1, uncached);
            assert_eq!(cached_2, uncached);
        }
    }
}
