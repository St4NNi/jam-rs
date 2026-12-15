//! Aligns one chain in a band around its diagonals, widening while the alignment runs into an edge.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

// Starting narrow means a short element shared with a long sequence does not cost an alignment
// of all of it.
// Query positions over the origin of a circular query run past the query length.

use super::anchors::{Anchor, QueryTable};
use super::chains::Chain;
use super::cigar::{MAX_RUN_LENGTH, push_run_len};
use super::kernel::{AlignmentInput, RawAlignment, WfaProbe, finish};
use super::{
    Alignment, AlignmentConfig, AlignmentError, AlignmentWorkspace, EditOperation, EditRun,
    HIGH_BITS, Interval, Strand, bases_match, bases_match_mask_u64, rc_bases_match_u64,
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

#[derive(Clone, Copy, Eq, Hash, PartialEq)]
struct CacheKey {
    table_id: u64,
    strand: Strand,
    scores: AlignmentConfig,
    query_start: u64,
    query_span: u64,
    contig_hash: u64,
    contig_len: usize,
}

struct CacheEntry {
    contig: Box<[u8]>,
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

    fn max_contig(&self) -> usize {
        if self.compact_runs && self.shard_budget >= (64 << 20) / CACHE_SHARDS {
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

    fn hash_contig(contig: &[u8]) -> u64 {
        let mut hasher = crate::fast_hasher();
        hasher.write(contig);
        hasher.finish()
    }

    fn shard_index(key: CacheKey) -> usize {
        let mixed = key.contig_hash ^ key.query_start.wrapping_mul(0x9e37_79b9_7f4a_7c15);
        (mixed as usize) & (CACHE_SHARDS - 1)
    }

    fn get(
        &self,
        key: CacheKey,
        contig: &[u8],
        probe: WfaProbe<'_>,
    ) -> Option<Option<RawAlignment>> {
        let shard = self.shards[Self::shard_index(key)]
            .read()
            .unwrap_or_else(|poisoned| poisoned.into_inner());
        let entry = shard.entries.get(&key)?;
        // Different probes may select different exact kernels with different run capacities.
        (entry.contig.as_ref() == contig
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
        contig: &[u8],
        probe: WfaProbe<'_>,
        result: Option<&RawAlignment>,
    ) {
        let points = probe.anchor.unwrap_or_default();
        let runs_bytes = result.map_or(0, |raw| raw.runs_capacity() * size_of::<EditRun>());
        let entry_bytes = contig.len() + size_of_val(points) + runs_bytes + 64;
        if entry_bytes > self.shard_budget {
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
                contig: Box::from(contig),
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
    let mut bases = std::mem::take(&mut workspace.chain_query);
    let mut points = std::mem::take(&mut workspace.chain_points);
    let result = align_chain_kernel_with_buf(
        chain,
        window,
        offset,
        table,
        config,
        workspace,
        cache,
        (&mut bases, &mut points),
        reach,
    );
    workspace.chain_query = bases;
    workspace.chain_points = points;
    result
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
    (bases, points): (&mut Vec<u8>, &mut Vec<(usize, usize)>),
    reach: u64,
) -> Result<Option<Alignment>, AlignmentError> {
    let geometry = ChainGeometry::new(chain, window.len() as u64, table, config, reach);
    let a = u64::from(table.anchors().a);
    let length = u64::from(table.query_length());
    let coverage = (chain.anchors.len() as u64).saturating_mul(u64::from(table.anchors().stride));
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
        // A path that outscores every alignment clear of the live edges proves that this stretch
        // would widen. The proof only skips a pass; it never accepts an alignment.
        if narrow < geometry.extension
            && !table.circular()
            && must_widen(chain, &geometry, (&stretch, &widest), input, scores)
        {
            narrow = next;
            intermediate = !intermediate;
            continue;
        }
        let cap = if (chain.anchors.len() == 1 && query_span >= 128)
            || geometry.margin.saturating_sub(u64::from(DRIFT_MARGIN)) > 160
            || (query_span >= 256 && coverage.saturating_mul(2) < geometry.span)
        {
            0
        } else if geometry.band <= 256 && coverage.saturating_mul(2) >= geometry.span {
            512
        } else {
            160
        };
        points.clear();
        if cap > 0
            && chain.anchors.len() > 1
            && geometry.band <= 256
            && geometry.span >= 256
            && coverage.saturating_mul(3) >= geometry.span.saturating_mul(2)
            && left.max(right) <= 512
        {
            let mut next = 0;
            for (anchor, &offset) in chain.anchors.iter().zip(&chain.offsets) {
                if offset >= next || u64::from(anchor.contig) == geometry.last_contig {
                    points.push((
                        left as usize + offset as usize,
                        (u64::from(anchor.contig) - contig_low) as usize,
                    ));
                    next = offset.saturating_add(512);
                }
            }
        }
        let probe = WfaProbe {
            cap,
            left: left as usize,
            right: right as usize,
            anchor: (!points.is_empty()).then_some(points.as_slice()),
        };
        let cache_key = cache
            .filter(|cache| input.contig.len() <= cache.max_contig())
            .map(|_| CacheKey {
                table_id: table.table_id(),
                strand: chain.strand,
                scores,
                query_start,
                query_span,
                contig_hash: ChainAlignCache::hash_contig(input.contig),
                contig_len: input.contig.len(),
            });
        let raw = if let (Some(cache), Some(key)) = (cache, cache_key)
            && let Some(cached) = cache.get(key, input.contig, probe)
        {
            match cached {
                Some(raw) => raw,
                None => return Ok(None),
            }
        } else {
            match workspace.align_raw_probed(
                input,
                chain.strand,
                scores,
                probe,
                table.query_clean(),
            ) {
                Ok(mut raw) => {
                    if let (Some(cache), Some(key)) = (cache, cache_key) {
                        if cache.compact_runs && input.contig.len() <= COMPACT_CONTIG {
                            raw.shrink_runs();
                        }
                        cache.insert(key, input.contig, probe, Some(&raw));
                    }
                    raw
                }
                Err(AlignmentError::NoAlignment) => {
                    if let (Some(cache), Some(key)) = (cache, cache_key) {
                        cache.insert(key, input.contig, probe, None);
                    }
                    return Ok(None);
                }
                Err(error) => return Err(error),
            }
        };
        let alignment = finish(raw, input, chain.strand)?;
        let (aligned_start, aligned_end) = (
            alignment.query_interval.start - query_start,
            alignment.query_interval.end - query_start,
        );
        let (left_done, right_done) = geometry.exhausted_sides(&stretch, &widest);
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

/// Whether the first or last anchor diagonal holds a local path that scores above any alignment
/// keeping clear of the live edges of `stretch`, so that every optimum runs into one of them.
fn must_widen(
    chain: &Chain,
    geometry: &ChainGeometry,
    (stretch, widest): (&Stretch, &Stretch),
    input: AlignmentInput<'_>,
    scores: AlignmentConfig,
) -> bool {
    #[cfg(test)]
    if !WIDEN_PROOF.get().0 {
        return false;
    }
    let (left_done, right_done) = geometry.exhausted_sides(stretch, widest);
    let right = stretch.query_span - stretch.left - geometry.span.min(stretch.query_span);
    let widest_right = widest.query_span - widest.left - geometry.span.min(widest.query_span);
    let live = [
        !left_done && stretch.left < widest.left,
        !right_done && right < widest_right,
    ];
    let edges = live.iter().filter(|&&side| side).count() as u64;
    if edges == 0 || scores.validate().is_err() {
        return false;
    }
    let room = (stretch.query_span)
        .saturating_sub(edges * (geometry.margin + 1))
        .min(input.contig.len() as u64);
    let ceiling = i64::from(scores.match_score).saturating_mul(room as i64);
    let last = chain.anchors.len() - 1;
    let widen = [chain.anchors[0], chain.anchors[last]]
        .iter()
        .any(|anchor| {
            let diagonal = (i64::from(anchor.contig) - stretch.contig_low as i64)
                - (i64::from(anchor.query) - stretch.query_start as i64);
            diagonal.abs_diff(scores.diagonal_offset) <= u64::from(scores.band_width)
                && diagonal_score(input, chain.strand, diagonal, scores, ceiling) > ceiling
        });
    #[cfg(test)]
    WIDEN_PROOF.set((true, WIDEN_PROOF.get().1 + usize::from(widen)));
    widen
}

/// A local score above `ceiling` of matches and mismatches along one diagonal of the oriented
/// stretch, or zero once the remaining bases cannot reach above it.
fn diagonal_score(
    input: AlignmentInput<'_>,
    strand: Strand,
    diagonal: i64,
    scores: AlignmentConfig,
    ceiling: i64,
) -> i64 {
    let (query, contig) = (input.query, input.contig);
    let rows = (-diagonal).max(0)..(query.len() as i64).min(contig.len() as i64 - diagonal);
    let (reward, end) = (i64::from(scores.match_score), rows.end);
    let mut score = 0i64;
    for row in rows {
        let column = (row + diagonal) as usize;
        let base = if strand.is_reverse() {
            complement(contig[contig.len() - 1 - column])
        } else {
            contig[column]
        };
        let step = if bases_match(query[row as usize], base) {
            scores.match_score
        } else {
            scores.mismatch_score
        };
        score = (score + i64::from(step)).max(0);
        if score > ceiling {
            return score;
        }
        if score.saturating_add(reward.saturating_mul(end - row - 1)) <= ceiling {
            break;
        }
    }
    0
}

#[cfg(test)]
thread_local! {
    /// Whether the widening proof runs and how often it skipped a pass, for tests.
    pub(super) static WIDEN_PROOF: std::cell::Cell<(bool, usize)> =
        const { std::cell::Cell::new((true, 0)) };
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
