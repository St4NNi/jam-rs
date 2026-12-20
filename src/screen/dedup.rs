//! Process-wide retry memory admission and zero-loss all-window / flank-isolated shared-segment
//! deduplication helpers for `jam screen`.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::ScreenError;
use super::assembly::try_reserve_bytes;
use crate::align::{
    Anchor, CHAINING_BYTES, Chain, DRIFT_MARGIN, EditOperation, FIRST_EXTENSION, QueryTable,
    Strand, anchor_bytes_for, chain_anchor_slice, find_subslice_anchors, split_by_drift,
};
use crate::decide::Fragment;
use crate::index::PackedSequence;
use crate::search::{
    AlignStageConfig, AlignWork, Limited, LocatedEntry, PARALLEL_CHAINS_FROM, PreparedQuery,
    SearchControl, Stopped,
};
use crate::seeds::{base_code, find_non_acgt, kmers};
use crate::storage::lock;
use crate::{FastMap, fast_hasher};
use rayon::prelude::*;
use std::collections::{BTreeMap, VecDeque};
use std::hash::{Hash, Hasher};
use std::mem::size_of;
use std::ops::Range;
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};
use std::sync::{Arc, Condvar, Mutex};
use std::time::{Duration, Instant};

/// Poll interval while waiting on `MemoryAdmission` so cancellation flags wake waiters promptly.
const ADMISSION_POLL: Duration = Duration::from_millis(20);

/// Representative core bases one batch plan retains at the least, the fixed cap of 0.11. Past
/// its cap, further non-matching windows run unshared, which costs time but never changes output.
const MIN_REP_BYTES: usize = 32 << 20;
const MAX_REP_BYTES: usize = 256 << 20;

/// Pass-1 window anchors cached across concurrent batches at the least, the fixed cap of 0.11.
/// A window without cached anchors is scanned again in stage 3.
const MIN_ANCHOR_BYTES: usize = 64 << 20;
const MAX_ANCHOR_BYTES: usize = 192 << 20;

/// Chain alignments cached by one batch at the least, the fixed cap of 0.11.
const MIN_CHAIN_BYTES: usize = 8 << 20;
const MAX_CHAIN_BYTES: usize = 64 << 20;

/// Byte caps of the exact reuse within batches, taken from the stage-3 memory budget.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(super) struct ReuseCaps {
    /// Representative core bases retained by one batch plan.
    pub rep_cores: usize,
    /// Pass-1 window anchors cached across all concurrent batches.
    pub anchors: usize,
    /// The chain alignment cache of one batch.
    pub chains: usize,
}

impl Default for ReuseCaps {
    fn default() -> Self {
        Self {
            rep_cores: MIN_REP_BYTES,
            anchors: MIN_ANCHOR_BYTES,
            chains: MIN_CHAIN_BYTES,
        }
    }
}

impl ReuseCaps {
    /// The caps for `batches` concurrent batches of `batch_bytes` each within `budget`. They take
    /// at most an eighth of the share each batch has left beyond its tables, and never go below
    /// the caps of 0.11. Every cap only decides what is shared, so output does not depend on it.
    pub fn new(budget: u64, batches: u64, batch_bytes: u64) -> Self {
        let batches = batches.max(1);
        let spare = (budget / batches).saturating_sub(batch_bytes);
        let grow = |floor: usize, extra: u64, ceiling: usize| {
            let extra = usize::try_from(extra).unwrap_or(usize::MAX);
            floor.saturating_add(extra).min(ceiling)
        };
        Self {
            rep_cores: grow(MIN_REP_BYTES, spare / 32, MAX_REP_BYTES),
            anchors: grow(
                MIN_ANCHOR_BYTES,
                (spare / 16).saturating_mul(batches),
                MAX_ANCHOR_BYTES,
            ),
            chains: grow(MIN_CHAIN_BYTES, spare / 32, MAX_CHAIN_BYTES),
        }
    }
}

/// Maximum anchors of a single window cached for Stage-3 reuse.
const WINDOW_ANCHOR_CAP: usize = 32_768;

/// Per-entry container charge covering the sorted `AnchorCache` slot and transient shrink room.
const ANCHOR_ENTRY_BYTES: usize = 2 * size_of::<((usize, usize, usize), Vec<Anchor>)>();

/// Maximum pair comparisons per side in `linkable_contig_bounds` before the diagonal sweep.
const LINKABLE_SCAN_LIMIT: usize = 2_048;

/// Maximum diagonal probes in `mark_linkable_bounded` before abandoning chain-isolated trimming.
const LINK_SWEEP_LIMIT: usize = 65_536;

/// Shared nonblocking byte budget for Pass-1 cached anchors across concurrent batches.
pub(super) struct AnchorBudget {
    used: AtomicUsize,
    cap: usize,
}

impl AnchorBudget {
    pub fn new(cap: usize) -> Self {
        Self {
            used: AtomicUsize::new(0),
            cap,
        }
    }

    pub fn shared(caps: ReuseCaps) -> Arc<Self> {
        Arc::new(Self::new(caps.anchors))
    }

    #[cfg(test)]
    pub fn cap(&self) -> usize {
        self.cap
    }

    #[cfg(test)]
    pub fn used(&self) -> usize {
        self.used.load(Ordering::Relaxed)
    }

    fn try_reserve(&self, bytes: usize) -> bool {
        self.used
            .try_update(Ordering::Relaxed, Ordering::Relaxed, |cur| {
                let next = cur.checked_add(bytes)?;
                (next <= self.cap).then_some(next)
            })
            .is_ok()
    }

    fn release(&self, bytes: usize) {
        if bytes > 0 {
            self.used.fetch_sub(bytes, Ordering::Relaxed);
        }
    }
}

/// Stack guard releasing reserved `AnchorBudget` bytes on early return, error, or unwind.
struct BudgetGuard<'a> {
    budget: &'a AnchorBudget,
    held: AtomicUsize,
}

impl<'a> BudgetGuard<'a> {
    fn new(budget: &'a AnchorBudget) -> Self {
        Self {
            budget,
            held: AtomicUsize::new(0),
        }
    }

    fn try_reserve(&self, bytes: usize) -> bool {
        if self.budget.try_reserve(bytes) {
            self.held.fetch_add(bytes, Ordering::Relaxed);
            true
        } else {
            false
        }
    }

    fn release(&self, bytes: usize) {
        if bytes > 0 {
            self.held.fetch_sub(bytes, Ordering::Relaxed);
            self.budget.release(bytes);
        }
    }

    fn take_held(&mut self) -> usize {
        let held = *self.held.get_mut();
        *self.held.get_mut() = 0;
        held
    }
}

impl Drop for BudgetGuard<'_> {
    fn drop(&mut self) {
        let held = *self.held.get_mut();
        self.budget.release(held);
    }
}

fn anchor_entry_bytes(len: usize) -> usize {
    len.saturating_mul(size_of::<Anchor>())
        .saturating_add(ANCHOR_ENTRY_BYTES)
}

/// Largest anchor count `n` with `anchor_bytes_for(n, min_anchors) <= CHAINING_BYTES` and
/// `n * n < max_examined`.
fn max_budget_anchors(min_anchors: u32, max_examined: u64) -> usize {
    if max_examined <= 1 {
        return 0;
    }
    let max_sq = (max_examined - 1).isqrt();
    let mut hi = usize::try_from(max_sq)
        .unwrap_or(usize::MAX)
        .min(CHAINING_BYTES / 64);
    if anchor_bytes_for(hi, min_anchors) <= CHAINING_BYTES {
        return hi;
    }
    let mut lo = 0usize;
    while lo < hi {
        let mid = lo + (hi - lo).div_ceil(2);
        if anchor_bytes_for(mid, min_anchors) <= CHAINING_BYTES {
            lo = mid;
        } else {
            hi = mid - 1;
        }
    }
    lo
}

/// Larger batches use exact whole-window deduplication without flank trimming.
const MAX_TRIM_BASES: u64 = 2 << 20;

/// Process-wide admission controller bounding concurrent stage-3 limit-raising retries across all
/// assemblies and batches in a `Screener`.
pub(super) struct MemoryAdmission {
    budget: u64,
    used: Mutex<u64>,
    changed: Condvar,
}

impl MemoryAdmission {
    pub fn new(budget: u64) -> Self {
        Self {
            budget,
            used: Mutex::new(0),
            changed: Condvar::new(),
        }
    }

    /// Total process-wide retry memory budget governed by this controller.
    pub fn budget(&self) -> u64 {
        self.budget
    }

    /// Tries to admit one additional batch without blocking a Rayon worker.
    pub fn try_one(&self) -> Option<MemoryPermit<'_>> {
        let mut used = lock(&self.used);
        if *used >= self.budget {
            return None;
        }
        *used += 1;
        Some(MemoryPermit {
            admission: self,
            bytes: 1,
        })
    }

    /// Reserves up to `bytes` (clamped to the total budget) for one limit-raising retry. Waits
    /// until enough budget is free while observing `control` cancellation and deadlines. Must only
    /// be called outside the Rayon worker pool so workers never deadlock waiting on sibling tasks.
    /// Returns `Ok(None)` when the budget is 0.
    pub fn acquire(
        &self,
        bytes: u64,
        control: SearchControl<'_>,
    ) -> Result<Option<MemoryPermit<'_>>, Stopped> {
        control.check()?;
        if self.budget == 0 {
            return Ok(None);
        }
        let need = bytes.max(1).min(self.budget);
        let mut used = lock(&self.used);
        while *used > 0 && used.saturating_add(need) > self.budget {
            control.check()?;
            let wait_for = match control.deadline {
                Some(deadline) => deadline
                    .saturating_duration_since(Instant::now())
                    .min(ADMISSION_POLL),
                None => ADMISSION_POLL,
            };
            let (guard, _) = self
                .changed
                .wait_timeout(used, wait_for)
                .unwrap_or_else(|poisoned| poisoned.into_inner());
            used = guard;
        }
        control.check()?;
        *used = used.saturating_add(need);
        Ok(Some(MemoryPermit {
            admission: self,
            bytes: need,
        }))
    }

    /// Attempts an in-place non-blocking upgrade of `permit` to `bytes` (clamped to the total
    /// budget). Returns `true` when upgraded without releasing `permit`, or `false` when waiting
    /// is required so the caller can drop any unpermitted working buffers first.
    pub fn try_upgrade(&self, permit: &mut MemoryPermit<'_>, bytes: u64) -> bool {
        if self.budget == 0 {
            return true;
        }
        let need = bytes.max(1).min(self.budget);
        if need <= permit.bytes {
            return true;
        }
        let delta = need - permit.bytes;
        let mut used = lock(&self.used);
        if used.saturating_add(delta) <= self.budget {
            *used = used.saturating_add(delta);
            permit.bytes = need;
            return true;
        }
        false
    }

    /// Bytes currently reserved by active limit-raising retries (for tests).
    #[cfg(test)]
    pub fn in_use(&self) -> u64 {
        *lock(&self.used)
    }
}

/// RAII reservation held while one limit-raising retry runs.
pub(super) struct MemoryPermit<'a> {
    admission: &'a MemoryAdmission,
    bytes: u64,
}

impl MemoryPermit<'_> {
    /// Bytes reserved by this permit.
    pub fn bytes(&self) -> u64 {
        self.bytes
    }
}

impl Drop for MemoryPermit<'_> {
    fn drop(&mut self) {
        let mut used = lock(&self.admission.used);
        *used = used.saturating_sub(self.bytes);
        self.admission.changed.notify_all();
    }
}

/// One candidate entry after stage 2: its located windows and open packed sequence, retained
/// across limit-raising retries so stage 2 and contig-table decoding never repeat.
pub(super) struct LocatedCandidate {
    pub located: LocatedEntry,
    pub packed: PackedSequence,
}

/// Summary of matching `a`-mers inside a window's `[hit_lo..hit_hi]` slice.
struct HitSliceStats {
    anchor_count: usize,
    q_hit_lo: u64,
    q_hit_hi: u64,
}

/// Batch-wide limits for trimming and empty-window proofs. The query owns the k-mer tables.
pub(super) struct BatchBounds {
    max_silent_run: u64,
    max_stride_run: u64,
    pub max_occurrences: usize,
    include_low: bool,
}

impl BatchBounds {
    pub fn build(query: &PreparedQuery, include_low: bool) -> Option<Self> {
        let table = query.table();
        if query.circular() || query.length() > MAX_TRIM_BASES || table.is_periodic() {
            return None;
        }
        let bases = query.bases();
        let a = table.anchors().a;
        let a_usize = usize::from(a);
        let stride = usize::from(table.anchors().stride);
        let max_occurrences = query.low_table().filter(|_| include_low).map_or_else(
            || table.max_occurrences(),
            |low| table.combined_maximum(low),
        );
        if !include_low && let Some((max_silent_run, max_stride_run)) = table.silent_runs {
            return Some(Self {
                max_silent_run,
                max_stride_run,
                max_occurrences,
                include_low,
            });
        }
        let mut max_silent_run = 0u64;
        let mut max_stride_run = 0u64;
        // A power-of-two u8 stride has at most 128 phases.
        let silent_phase = &mut [0usize; 128][..stride];
        let mut start = 0;
        while start < bases.len() {
            let rel_end = find_non_acgt(&bases[start..]);
            if rel_end == 0 {
                start += 1;
                continue;
            }
            let end = start + rel_end;
            let run = &bases[start..end];
            if include_low {
                max_silent_run = max_silent_run.max(run.len().min(a_usize - 1) as u64);
                max_stride_run = max_stride_run.max(run.len().min(a_usize + stride - 2) as u64);
            } else if run.len() < a_usize {
                let run_len = run.len() as u64;
                max_silent_run = max_silent_run.max(run_len);
                max_stride_run = max_stride_run.max(run_len);
            } else {
                let mut silent_start = 0usize;
                silent_phase.fill(0);
                kmers(run, a, |kmer| {
                    if !table.has_forward(kmer.forward) {
                        return;
                    }
                    let silent_end = kmer.position + a_usize - 1;
                    max_silent_run = max_silent_run.max((silent_end - silent_start) as u64);
                    silent_start = kmer.position + 1;

                    let phase = kmer.position & (stride - 1);
                    max_stride_run = max_stride_run.max((silent_end - silent_phase[phase]) as u64);
                    silent_phase[phase] = kmer.position + 1;
                });
                max_silent_run = max_silent_run.max((run.len() - silent_start) as u64);
                for &phase_start in silent_phase.iter() {
                    max_stride_run = max_stride_run.max((run.len() - phase_start) as u64);
                }
            }
            start = end + 1;
        }

        Some(Self {
            max_silent_run,
            max_stride_run,
            max_occurrences,
            include_low,
        })
    }

    fn low<'a>(&self, query: &'a PreparedQuery) -> Option<&'a QueryTable> {
        query.low_table().filter(|_| self.include_low)
    }

    /// Finds the leftmost start `hit_lo` and rightmost exclusive end `hit_hi` of any `a`-mer in
    /// `window` present in this batch query set, scanning inward from both ends so interior bases
    /// are never probed. Returns `None` when `window` contains zero matching `a`-mers.
    pub(super) fn find_hit_bounds(
        &self,
        query: &PreparedQuery,
        window: &[u8],
    ) -> Option<(usize, usize)> {
        let table = query.table();
        let low = self.low(query);
        let contains = |key| table.has_kmer(key) || low.is_some_and(|table| table.has_kmer(key));
        let a = usize::from(table.anchors().a);
        if window.len() < a {
            return None;
        }
        let mask = (1u64 << (2 * a)) - 1;
        let shift = 2 * (a - 1);

        // Forward scan: stop at the very first matching a-mer.
        let mut hit_lo: Option<usize> = None;
        let (mut forward, mut bases) = (0u64, 0usize);
        for (i, &byte) in window.iter().enumerate() {
            let Some(code) = base_code(byte) else {
                bases = 0;
                continue;
            };
            let code = u64::from(code);
            forward = ((forward << 2) | code) & mask;
            bases += 1;
            if bases >= a && contains(forward) {
                hit_lo = Some(i + 1 - a);
                break;
            }
        }
        let hit_lo = hit_lo?;

        // Backward scan from `window.len() - 1` down to `hit_lo`: stop at the first matching
        // a-mer from the right (guaranteed to succeed at latest at `hit_lo`).
        let (mut forward, mut bases) = (0u64, 0usize);
        for i in (hit_lo..window.len()).rev() {
            let Some(code) = base_code(window[i]) else {
                forward = 0;
                bases = 0;
                continue;
            };
            let code = u64::from(code);
            forward = (forward >> 2) | (code << shift);
            bases += 1;
            if bases >= a && contains(forward) {
                return Some((hit_lo, i + a));
            }
        }
        // Unreachable because `window[hit_lo..hit_lo + a]` matched above.
        Some((hit_lo, hit_lo + a))
    }

    /// Scans `hit_slice` (window slice `hit_lo..hit_hi`) to compute the exact strided anchor count
    /// and `[q_hit_lo..q_hit_hi]` query span covered by matching `a`-mers.
    fn hit_slice_stats(
        &self,
        query: &PreparedQuery,
        hit_slice: &[u8],
        hit_lo: usize,
    ) -> HitSliceStats {
        let table = query.table();
        let low = self.low(query);
        let stride = usize::from(table.anchors().stride);
        let a = u64::from(table.anchors().a);
        let mut anchor_count = 0usize;
        let mut q_hit_lo = u64::MAX;
        let mut q_hit_hi = 0u64;

        kmers(hit_slice, table.anchors().a, |kmer| {
            for (first, last, count) in table
                .kmer_span(kmer.forward)
                .into_iter()
                .chain(low.and_then(|table| table.kmer_span(kmer.forward)))
            {
                q_hit_lo = q_hit_lo.min(u64::from(first));
                q_hit_hi = q_hit_hi.max(u64::from(last) + a);
                if (hit_lo + kmer.position).is_multiple_of(stride) {
                    anchor_count = anchor_count.saturating_add(count);
                }
            }
        });
        HitSliceStats {
            anchor_count,
            q_hit_lo,
            q_hit_hi,
        }
    }
}

/// Exact minimum chain score used by `align::chains::chain_anchors`.
fn chain_lowest_score(table: &QueryTable) -> i64 {
    let config = table.chains();
    let mut lowest = config.min_score - 2 * (i64::from(table.anchors().stride) - 1);
    if table.fewest_anchors() < config.min_anchors {
        lowest = lowest.min(i64::from(table.anchors().a));
    }
    lowest
}

/// Exact diagonal-drift constants matching `align::chains::{DRIFT_BASES, DRIFT_SHARE}`.
const CHAIN_DRIFT_BASES: i64 = 50;
const CHAIN_DRIFT_SHARE: i64 = 5;

/// Exact linear chaining link predicate matching `align::chains::chain_links` for `a.contig < b.contig`.
#[inline(always)]
fn anchors_link(a: Anchor, b: Anchor, max_gap: i64) -> bool {
    let dc = i64::from(b.contig) - i64::from(a.contig);
    if dc <= 0 || dc > max_gap {
        return false;
    }
    let dq = i64::from(b.query) - i64::from(a.query);
    dq > 0 && dq <= max_gap && (dc - dq).abs() <= CHAIN_DRIFT_BASES + dc.min(dq) / CHAIN_DRIFT_SHARE
}

/// Outcome of finding linkable contig bounds for one strand of anchors.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum LinkBounds {
    None,
    Span(u32, u32),
    Exceeded,
}

/// Exact `(min_contig, max_contig)` of linkable anchors in single-strand slice `strand`
/// (sorted by `(contig, query)`), or `LinkBounds::Exceeded` if the bounded sweep exhausts its
/// work cap. Scans inward from both ends so typical hits finish in O(1) checks.
fn linkable_contig_bounds(
    strand: &[Anchor],
    max_gap: u32,
    scratch_linkable: &mut Vec<bool>,
    active: &mut BTreeMap<i64, VecDeque<u32>>,
    pool: &mut Vec<VecDeque<u32>>,
) -> LinkBounds {
    if strand.len() < 2 || max_gap == 0 {
        return LinkBounds::None;
    }
    let max_gap_i64 = i64::from(max_gap);
    let mut steps = 0usize;

    // A linkable anchor with minimum `contig` must have a valid successor with strictly larger `contig`.
    let mut min_c: Option<u32> = None;
    'left: for (i, &a) in strand.iter().enumerate() {
        let limit_c = a.contig.saturating_add(max_gap);
        for &b in &strand[i + 1..] {
            if b.contig > limit_c {
                break;
            }
            steps += 1;
            if steps > LINKABLE_SCAN_LIMIT {
                return linkable_bounds_fallback(strand, max_gap, scratch_linkable, active, pool);
            }
            if b.contig == a.contig {
                continue;
            }
            if anchors_link(a, b, max_gap_i64) {
                min_c = Some(a.contig);
                break 'left;
            }
        }
    }
    let Some(min_c) = min_c else {
        return LinkBounds::None;
    };

    // A linkable anchor with maximum `contig` must have a valid predecessor with strictly smaller `contig`.
    let mut max_c: Option<u32> = None;
    let right_limit = steps + LINKABLE_SCAN_LIMIT;
    'right: for (rev_idx, &b) in strand.iter().enumerate().rev() {
        let min_pred_c = b.contig.saturating_sub(max_gap);
        for &a in strand[..rev_idx].iter().rev() {
            if a.contig < min_pred_c {
                break;
            }
            steps += 1;
            if steps > right_limit {
                return linkable_bounds_fallback(strand, max_gap, scratch_linkable, active, pool);
            }
            if a.contig == b.contig {
                continue;
            }
            if anchors_link(a, b, max_gap_i64) {
                max_c = Some(b.contig);
                break 'right;
            }
        }
    }
    LinkBounds::Span(min_c, max_c.unwrap_or(min_c))
}

fn linkable_bounds_fallback(
    strand: &[Anchor],
    max_gap: u32,
    scratch_linkable: &mut Vec<bool>,
    active: &mut BTreeMap<i64, VecDeque<u32>>,
    pool: &mut Vec<VecDeque<u32>>,
) -> LinkBounds {
    scratch_linkable.clear();
    scratch_linkable.resize(strand.len(), false);
    if !mark_linkable_bounded(
        strand,
        max_gap,
        scratch_linkable,
        active,
        pool,
        LINK_SWEEP_LIMIT,
    ) {
        return LinkBounds::Exceeded;
    }
    let Some(first) = scratch_linkable.iter().position(|&flag| flag) else {
        return LinkBounds::None;
    };
    let Some(last) = scratch_linkable.iter().rposition(|&flag| flag) else {
        return LinkBounds::None;
    };
    LinkBounds::Span(strand[first].contig, strand[last].contig)
}

#[cfg(test)]
fn mark_linkable_strand(
    strand: &[Anchor],
    max_gap: u32,
    linkable: &mut [bool],
    active: &mut BTreeMap<i64, VecDeque<u32>>,
    pool: &mut Vec<VecDeque<u32>>,
) {
    let completed = mark_linkable_bounded(strand, max_gap, linkable, active, pool, usize::MAX);
    debug_assert!(completed);
}

/// Marks every linkable anchor in sorted single-strand `strand` using diagonal-indexed sliding
/// windows, returning `false` if diagonal probes exceed `max_steps`.
fn mark_linkable_bounded(
    strand: &[Anchor],
    max_gap: u32,
    linkable: &mut [bool],
    active: &mut BTreeMap<i64, VecDeque<u32>>,
    pool: &mut Vec<VecDeque<u32>>,
    max_steps: usize,
) -> bool {
    debug_assert_eq!(strand.len(), linkable.len());
    if strand.len() < 2 || max_gap == 0 {
        return true;
    }

    let max_gap_i64 = i64::from(max_gap);
    let max_band = CHAIN_DRIFT_BASES + max_gap_i64 / CHAIN_DRIFT_SHARE;
    let mut steps = 0usize;

    let clear_active = |active: &mut BTreeMap<i64, VecDeque<u32>>,
                        pool: &mut Vec<VecDeque<u32>>| {
        for (_, mut dq) in std::mem::take(active) {
            dq.clear();
            pool.push(dq);
        }
    };

    // Forward sweep: mark anchors that have any valid predecessor `j`.
    clear_active(active, pool);
    let mut lo = 0usize;
    let mut i = 0usize;
    while i < strand.len() {
        let c = strand[i].contig;
        let c_i = i64::from(c);
        let mut group_end = i + 1;
        while group_end < strand.len() && strand[group_end].contig == c {
            group_end += 1;
        }
        let min_c = c.saturating_sub(max_gap);
        while lo < i && strand[lo].contig < min_c {
            let old = strand[lo];
            let diag = i64::from(old.contig) - i64::from(old.query);
            if let std::collections::btree_map::Entry::Occupied(mut occ) = active.entry(diag) {
                let dq = occ.get_mut();
                let popped = dq.pop_front();
                debug_assert_eq!(popped, Some(old.contig));
                if dq.is_empty() {
                    pool.push(occ.remove());
                }
            }
            lo += 1;
        }
        if !active.is_empty() {
            for idx in i..group_end {
                let d_i = c_i - i64::from(strand[idx].query);
                let mut found = false;
                for (&d_j, dq) in active.range((d_i - max_band)..=(d_i + max_band)) {
                    steps += 1;
                    if steps > max_steps {
                        clear_active(active, pool);
                        return false;
                    }
                    let diff = d_i - d_j;
                    let drift = diff.abs();
                    let lo_c = (c_i - max_gap_i64).max(c_i - max_gap_i64 - diff);
                    let mut hi_c = (c_i - 1).min(c_i - diff - 1);
                    if drift > CHAIN_DRIFT_BASES {
                        hi_c = hi_c.min(
                            c_i - diff.max(0) - (drift - CHAIN_DRIFT_BASES) * CHAIN_DRIFT_SHARE,
                        );
                    }
                    if lo_c > hi_c {
                        continue;
                    }
                    let first = i64::from(*dq.front().unwrap());
                    let last = i64::from(*dq.back().unwrap());
                    if last < lo_c || first > hi_c {
                        continue;
                    }
                    if first >= lo_c || last <= hi_c {
                        found = true;
                        break;
                    }
                    let pos = dq.partition_point(|&val| i64::from(val) < lo_c);
                    if pos < dq.len() && i64::from(dq[pos]) <= hi_c {
                        found = true;
                        break;
                    }
                }
                if found {
                    linkable[idx] = true;
                }
            }
        }
        for anchor in &strand[i..group_end] {
            let diag = i64::from(anchor.contig) - i64::from(anchor.query);
            active
                .entry(diag)
                .or_insert_with(|| pool.pop().unwrap_or_default())
                .push_back(anchor.contig);
        }
        i = group_end;
    }

    // Reverse sweep: mark anchors not yet linkable that have any valid successor `j`.
    clear_active(active, pool);
    let mut hi = strand.len();
    let mut end = strand.len();
    while end > 0 {
        let c = strand[end - 1].contig;
        let c_i = i64::from(c);
        let mut group_start = end - 1;
        while group_start > 0 && strand[group_start - 1].contig == c {
            group_start -= 1;
        }
        let max_c = c.saturating_add(max_gap);
        while hi > end && strand[hi - 1].contig > max_c {
            hi -= 1;
            let old = strand[hi];
            let diag = i64::from(old.contig) - i64::from(old.query);
            if let std::collections::btree_map::Entry::Occupied(mut occ) = active.entry(diag) {
                let dq = occ.get_mut();
                let popped = dq.pop_front();
                debug_assert_eq!(popped, Some(old.contig));
                if dq.is_empty() {
                    pool.push(occ.remove());
                }
            }
        }
        if !active.is_empty() {
            for idx in group_start..end {
                if linkable[idx] {
                    continue;
                }
                let d_i = c_i - i64::from(strand[idx].query);
                let mut found = false;
                for (&d_j, dq) in active.range((d_i - max_band)..=(d_i + max_band)) {
                    steps += 1;
                    if steps > max_steps {
                        clear_active(active, pool);
                        return false;
                    }
                    let diff = d_j - d_i;
                    let drift = diff.abs();
                    let mut lo_c = (c_i + 1).max(c_i + diff + 1);
                    if drift > CHAIN_DRIFT_BASES {
                        lo_c = lo_c.max(
                            c_i + diff.max(0) + (drift - CHAIN_DRIFT_BASES) * CHAIN_DRIFT_SHARE,
                        );
                    }
                    let hi_c = (c_i + max_gap_i64).min(c_i + max_gap_i64 + diff);
                    if lo_c > hi_c {
                        continue;
                    }
                    let max_el = i64::from(*dq.front().unwrap());
                    let min_el = i64::from(*dq.back().unwrap());
                    if max_el < lo_c || min_el > hi_c {
                        continue;
                    }
                    if max_el <= hi_c || min_el >= lo_c {
                        found = true;
                        break;
                    }
                    let pos = dq.partition_point(|&val| i64::from(val) > hi_c);
                    if pos < dq.len() && i64::from(dq[pos]) >= lo_c {
                        found = true;
                        break;
                    }
                }
                if found {
                    linkable[idx] = true;
                }
            }
        }
        for anchor in &strand[group_start..end] {
            let diag = i64::from(anchor.contig) - i64::from(anchor.query);
            active
                .entry(diag)
                .or_insert_with(|| pool.pop().unwrap_or_default())
                .push_back(anchor.contig);
        }
        end = group_start;
    }
    true
}

/// Batch-level geometric parameters governing zero-loss flank isolation and post-alignment safety
/// verification.
#[derive(Clone, Copy, Debug)]
pub(super) struct DedupParams {
    pub a: u64,
    pub stride: u64,
    pub query_len: u64,
    pub max_gap: u64,
    pub min_anchors: u32,
    pub max_drift: u64,
    pub drift_margin: u64,
    pub band_width: u64,
    pub max_band: u64,
    pub edge_reach: u64,
    pub narrow_0: u64,
    pub m_static: u64,
    pub core_margin: u64,
    pub max_silent_run: u64,
    pub max_examined: u64,
    pub max_budget_anchors: usize,
    pub min_chain_identity: f64,
    pub low_complexity_walks: bool,
    pub allow_trimming: bool,
    pub allow_chain_trim: bool,
    pub allow_isolated_flanks: bool,
}

impl DedupParams {
    pub fn new(
        query: &PreparedQuery,
        config: &AlignStageConfig,
        low_complexity_walks: bool,
        bounds: Option<&BatchBounds>,
    ) -> Self {
        let a = u64::from(config.anchors.a);
        let stride = u64::from(config.anchors.stride);
        let query_len = query.length();
        let max_gap = config.chains.max_gap;
        let min_anchors = config.chains.min_anchors;
        let max_drift = u64::from(config.band.max_drift);
        let drift_margin = max_drift.saturating_add(u64::from(DRIFT_MARGIN));
        let band_width = u64::from(config.band.alignment.band_width);
        let max_band = u64::from(config.band.max_band());
        let edge_reach = u64::from(max_gap)
            .saturating_add(u64::from(config.extension))
            .saturating_add(a);
        let mut n = FIRST_EXTENSION;
        while n <= drift_margin {
            n = n.saturating_mul(4);
        }
        let narrow_0 = n.min(query_len);
        let m_static = query_len
            .saturating_add(max_band)
            .saturating_add(a)
            .saturating_add(1);
        let allow_trimming = bounds.is_some();
        let max_silent_run = bounds.map_or(u64::MAX, |bounds| bounds.max_silent_run);
        let max_stride_run = bounds.map_or(u64::MAX, |bounds| bounds.max_stride_run);
        let core_margin = if !allow_trimming {
            u64::MAX
        } else if low_complexity_walks {
            m_static
        } else {
            // `narrow_0 + drift_margin + a + 1` (3_152 for defaults) sits comfortably below both
            // Stage-2 `flank = 8_192` and `edge_reach = 7_015`, while still covering every
            // verified single-chain alignment up to full `max_drift`.
            let post_margin = narrow_0
                .saturating_add(drift_margin)
                .saturating_add(a)
                .saturating_add(1)
                .max(max_silent_run.saturating_add(1));
            m_static.min(post_margin)
        };
        let allow_chain_trim = allow_trimming
            && !low_complexity_walks
            && query.table().fewest_anchors() >= 2
            && chain_lowest_score(query.table()) > i64::from(config.anchors.a);
        let allow_isolated_flanks = allow_chain_trim
            && (core_margin >= m_static
                || (max_stride_run < core_margin && max_stride_run < u64::from(max_gap)));
        Self {
            a,
            stride,
            query_len,
            max_gap: u64::from(max_gap),
            min_anchors,
            max_drift,
            drift_margin,
            band_width,
            max_band,
            edge_reach,
            narrow_0,
            m_static,
            core_margin,
            max_silent_run,
            max_examined: config.max_examined,
            max_budget_anchors: max_budget_anchors(min_anchors, config.max_examined),
            min_chain_identity: config.min_chain_identity,
            low_complexity_walks,
            allow_trimming,
            allow_chain_trim,
            allow_isolated_flanks,
        }
    }
}

/// Identifies one candidate window and its canonical core slice.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(super) struct WindowRef {
    pub cand_index: usize,
    pub contig_slot: usize,
    pub range_slot: usize,
    pub contig: u32,
    pub range_start: u64,
    pub range_end: u64,
    pub cut_left: bool,
    pub cut_right: bool,
    /// Effective cut-edge flags after any flank-isolation masking.
    pub eff_cut_left: bool,
    pub eff_cut_right: bool,
    /// Core slice start relative to `range_start`.
    pub core_lo: usize,
    /// Core slice end relative to `range_start`.
    pub core_hi: usize,
    /// Leftmost matching `a`-mer start relative to `range_start`.
    pub hit_lo: usize,
    /// Rightmost matching `a`-mer exclusive end relative to `range_start`.
    pub hit_hi: usize,
    /// True when `core_lo..core_hi` was isolated via linkable anchor bounds rather than raw
    /// `find_hit_bounds` (outer flanks may hold non-strided `a`-mers or isolated non-linkable
    /// strided anchors).
    pub chain_isolated: bool,
    /// Number of isolated non-linkable strided anchors outside `core_lo..core_hi` (`0` when
    /// `!chain_isolated`).
    pub outer_noise_anchors: u64,
}

impl WindowRef {
    #[inline]
    pub fn window_len(&self) -> usize {
        (self.range_end - self.range_start) as usize
    }

    #[inline]
    pub fn is_trimmed_or_masked(&self) -> bool {
        self.core_lo > 0
            || self.core_hi < self.window_len()
            || self.cut_left != self.eff_cut_left
            || self.cut_right != self.eff_cut_right
    }

    #[inline]
    pub fn core_abs_start(&self) -> u64 {
        self.range_start + self.core_lo as u64
    }

    #[inline]
    pub fn range(&self) -> Range<u64> {
        self.range_start..self.range_end
    }
}

/// Execution plan for one window of a non-direct candidate.
#[derive(Clone, Copy, Debug)]
pub(super) enum WindowPlan {
    /// Zero matching k-mers in this window: guaranteed zero chains, zero walks, zero fragments.
    Empty,
    /// Window participates in shared group `group_id`: `member_slot == None` for the
    /// representative, `Some(idx)` for follower `idx` in `group.followers`.
    Group {
        group_id: usize,
        member_slot: Option<usize>,
    },
    /// Unique non-empty window aligned independently as a single-window job.
    Unique,
}

/// One deduplication group of >= 2 windows sharing byte-identical canonical core bases,
/// identical effective edge flags, and identical anchor stride phase.
pub(super) struct WindowDedupGroup {
    pub rep: WindowRef,
    pub followers: Vec<WindowRef>,
    /// Whether the representative or any follower trimmed outer silent flanks.
    pub any_trimmed: bool,
    /// Whether the representative or any follower used chain-isolated flank trimming.
    pub any_chain_isolated: bool,
}

/// Sorted exact-capacity store of Pass-1 full-window anchors keyed by `(cand, contig, range)`.
#[derive(Default)]
pub(super) struct AnchorCache {
    entries: Vec<((usize, usize, usize), Vec<Anchor>)>,
}

impl AnchorCache {
    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    pub fn get(&self, key: &(usize, usize, usize)) -> Option<&[Anchor]> {
        self.entries
            .binary_search_by_key(key, |&(k, _)| k)
            .ok()
            .map(|idx| self.entries[idx].1.as_slice())
    }
}

/// Batch-wide per-window deduplication plan covering single-window, multi-window, and
/// multi-contig candidates.
pub(super) struct DedupPlan {
    pub groups: Vec<WindowDedupGroup>,
    /// True when candidate `i` runs directly via one `entry_fragments` call without window
    /// splitting (all windows unique, dedup disabled, or candidate ineligible).
    pub direct_candidates: Vec<bool>,
    /// Per non-direct candidate -> per contig_slot -> per range_slot -> `WindowPlan`.
    pub candidate_windows: Vec<Vec<Vec<WindowPlan>>>,
    /// Cached Pass-1 full-window anchors retained for windows that run Stage 3 Round 1.
    pub cached_anchors: AnchorCache,
    cached_bytes: usize,
    anchor_budget: Option<Arc<AnchorBudget>>,
    pub params: DedupParams,
    pub bounds: Option<BatchBounds>,
}

impl DedupPlan {
    /// Cached full-window anchors, reusing a group rep's anchors for untrimmed followers.
    pub(super) fn window_anchors(&self, key: (usize, usize, usize)) -> Option<&[Anchor]> {
        if let Some(anchors) = self.cached_anchors.get(&key) {
            return Some(anchors);
        }
        let plan = self.candidate_windows.get(key.0)?.get(key.1)?.get(key.2)?;
        let &WindowPlan::Group {
            group_id,
            member_slot: Some(slot),
        } = plan
        else {
            return None;
        };
        let (rep, follower) = (
            &self.groups[group_id].rep,
            &self.groups[group_id].followers[slot],
        );
        let same = !rep.is_trimmed_or_masked()
            && !follower.is_trimmed_or_masked()
            && follower.window_len() == rep.window_len();
        same.then(|| {
            self.cached_anchors
                .get(&(rep.cand_index, rep.contig_slot, rep.range_slot))
        })?
    }
}

impl Drop for DedupPlan {
    fn drop(&mut self) {
        // Free retained anchor buffers and container storage before returning budget.
        self.cached_anchors = AnchorCache::default();
        if let Some(budget) = self.anchor_budget.take() {
            budget.release(self.cached_bytes);
        }
    }
}

/// Conservative upper bound on `PreparedWindow::bytes()` for a window that produced `anchors`
/// anchors and no dense walks.
pub(super) fn prepared_bytes_upper(window_len: usize, anchors: u64) -> usize {
    // Non-empty `Vec<u8>` allocations have `RawVec::MIN_NON_ZERO_CAP = 8` for 1-byte elements.
    let bases_upper = if window_len == 0 {
        0
    } else {
        window_len.saturating_mul(2).max(8)
    };
    let anchors = anchors as usize;
    let chain_upper = if anchors == 0 {
        0
    } else {
        // Account for `RawVec::MIN_NON_ZERO_CAP = 4` on per-chain `anchors` and `offsets` Vecs.
        anchors.saturating_mul(size_of::<Chain>() + 4 * (size_of::<Anchor>() + size_of::<u32>()))
    };
    bases_upper.saturating_add(chain_upper)
}

/// Exact per-chain-part margin bound replicating `ChainGeometry::new` and `align_chain_kernel`'s
/// `narrow` widening schedule for a drift-split chain part and its corresponding aligned fragment.
fn chain_part_needed_margin(params: &DedupParams, part: &Chain, frag: &Fragment) -> Option<u64> {
    if part.anchors.is_empty()
        || part.anchors.len() != part.offsets.len()
        || part.strand != frag.alignment.strand
    {
        return None;
    }
    let first_contig = u64::from(part.anchors[0].contig);
    let (low, high) = part.anchors.iter().zip(&part.offsets).fold(
        (0i64, 0i64),
        |(low, high), (anchor, &offset)| {
            let diagonal = i64::from(anchor.contig) - first_contig as i64 - i64::from(offset);
            (low.min(diagonal), high.max(diagonal))
        },
    );
    let drift = low.unsigned_abs().max(high.unsigned_abs());
    let c_margin = drift.saturating_add(u64::from(DRIFT_MARGIN));
    let c_band = if c_margin > params.band_width {
        let centre = low + (high - low) / 2;
        let half = (high - centre)
            .max(centre - low)
            .unsigned_abs()
            .saturating_add(u64::from(DRIFT_MARGIN));
        params.band_width.max(half)
    } else {
        params.band_width.max(c_margin)
    };

    let mut narrow = FIRST_EXTENSION;
    while narrow <= c_margin {
        narrow = narrow.saturating_mul(4);
    }
    narrow = narrow.min(params.query_len);

    let first_q = u64::from(part.anchors[0].query);
    let last_q_end = u64::from(part.anchors[part.anchors.len() - 1].query).saturating_add(params.a);
    let qi = frag.alignment.query_interval;
    let max_ext = first_q
        .saturating_sub(qi.start)
        .max(qi.end.saturating_sub(last_q_end));
    // `runs_into_edge` checks `aligned_start <= c_margin` / `query_span - aligned_end <= c_margin`,
    // while diagonal-band contig clipping inside `B_N` is strictly bounded by `max_ext + c_band`.
    // Using `c_margin.max(c_band)` is sound both when `c_band > c_margin` (wide custom band) and
    // when `c_margin > c_band` (drifting chain centered on `(low + high) / 2`).
    let threshold = max_ext.saturating_add(c_margin.max(c_band));
    while narrow <= threshold && narrow < params.query_len {
        narrow = narrow.saturating_mul(4).min(params.query_len);
    }
    let needed = if narrow >= params.query_len {
        params.m_static
    } else {
        narrow
            .saturating_add(c_margin)
            .saturating_add(params.a)
            .saturating_add(1)
    };
    Some(needed)
}

/// Cached anchors are sorted by oriented contig start within each strand.
fn slice_anchors(
    anchors: &[Anchor],
    slice: Range<usize>,
    window: usize,
    length: usize,
) -> (&[Anchor], &[Anchor]) {
    fn inside(anchors: &[Anchor], range: Range<usize>, length: usize) -> &[Anchor] {
        let start = anchors.partition_point(|anchor| (anchor.contig as usize) < range.start);
        let tail = &anchors[start..];
        &tail[..tail.partition_point(|anchor| anchor.contig as usize + length <= range.end)]
    }
    let split = anchors.partition_point(|anchor| anchor.strand == Strand::Forward);
    let reverse = window - slice.end..window - slice.start;
    (
        inside(&anchors[..split], slice, length),
        inside(&anchors[split..], reverse, length),
    )
}

/// Exact per-chain-part margin bound, replaying `PathIndex::redundant` when `redundant_chains > 0`.
fn exact_margin(
    query: &PreparedQuery,
    params: &DedupParams,
    rep: &WindowRef,
    (forward, reverse): (&[Anchor], &[Anchor]),
    expected_anchors: u64,
    fragments: &[Fragment],
    redundant_chains: u64,
) -> Option<u64> {
    let table = query.table();
    if (forward.len() + reverse.len()) as u64 != expected_anchors {
        return None;
    }
    let mut raw_chains = Vec::new();
    if !forward.is_empty() {
        raw_chains.extend(chain_anchor_slice(table, forward, params.max_examined).ok()?);
    }
    if !reverse.is_empty() {
        raw_chains.extend(chain_anchor_slice(table, reverse, params.max_examined).ok()?);
    }
    let fewest = table.fewest_anchors();
    let max_drift = u32::try_from(params.max_drift).ok()?;
    let parts: Vec<Chain> = raw_chains
        .iter()
        .flat_map(|chain| split_by_drift(chain, max_drift, fewest))
        .collect();
    if parts.is_empty()
        || parts.len() as u64 != (fragments.len() as u64).saturating_add(redundant_chains)
    {
        return None;
    }
    if parts.len() > 1 && params.min_chain_identity > 0.0 {
        return None;
    }
    if redundant_chains == 0 {
        return parts
            .iter()
            .zip(fragments)
            .try_fold(0u64, |best, (part, frag)| {
                Some(best.max(chain_part_needed_margin(params, part, frag)?))
            });
    }
    if parts.len() >= PARALLEL_CHAINS_FROM {
        return None;
    }
    let mut diagonals: BTreeMap<(bool, i64), Vec<(u64, u64)>> = BTreeMap::new();
    let (window_len, offset) = (rep.window_len() as u64, rep.range_start);
    let (mut aligned, mut skipped, mut needed) = (0usize, 0u64, 0u64);
    for part in &parts {
        let reverse = part.strand == Strand::Reverse;
        let covered = part
            .anchors
            .iter()
            .filter(|anchor| {
                let (window, start) = (u64::from(anchor.contig), u64::from(anchor.query));
                [start, start + params.query_len].iter().any(|&pos| {
                    diagonals
                        .get(&(reverse, window as i64 - pos as i64))
                        .is_some_and(|list| list.iter().any(|&(a, b)| pos >= a && pos < a + b))
                })
            })
            .count();
        if covered * 10 >= part.anchors.len() * 9 {
            skipped += 1;
            continue;
        }
        let frag = fragments.get(aligned)?;
        needed = needed.max(chain_part_needed_margin(params, part, frag)?);
        let interval = frag.alignment.contig_interval;
        let mut window = if reverse {
            window_len - (interval.end - offset)
        } else {
            interval.start - offset
        };
        let mut start = frag.alignment.query_interval.start;
        for run in &frag.alignment.runs {
            let length = u64::from(run.length());
            match run.operation() {
                EditOperation::Deletion => window += length,
                EditOperation::Insertion => start += length,
                EditOperation::Match | EditOperation::Substitution => {
                    diagonals
                        .entry((reverse, window as i64 - start as i64))
                        .or_default()
                        .push((start, length));
                    start += length;
                    window += length;
                }
            }
        }
        aligned += 1;
    }
    (aligned == fragments.len() && skipped == redundant_chains).then_some(needed)
}

/// Verifies after aligning a group representative `rep` whether:
/// 1. `post_verified_trimmed`: every flank-trimmed projection from `rep` is 100% mathematically
///    guaranteed to match independent alignment bit-for-bit, and
/// 2. `no_walks`: `rep` (and every follower with identical core) provably executes zero dense walks.
#[allow(clippy::too_many_arguments)]
pub(super) fn verify_trimmed_projection(
    plan: &DedupPlan,
    query: &PreparedQuery,
    rep: &WindowRef,
    rep_packed: &PackedSequence,
    fragments: &[Fragment],
    align_work: &AlignWork,
    limited: Option<&Limited>,
    need_trimmed_check: bool,
) -> Result<(bool, bool), ScreenError> {
    let params = &plan.params;
    let bounds = plan.bounds.as_ref();
    let (slice_lo, slice_hi) = if rep.chain_isolated {
        (rep.core_lo, rep.core_hi)
    } else {
        (rep.hit_lo, rep.hit_hi)
    };
    let cached = plan
        .cached_anchors
        .get(&(rep.cand_index, rep.contig_slot, rep.range_slot))
        .map(|anchors| {
            slice_anchors(
                anchors,
                slice_lo..slice_hi,
                rep.window_len(),
                params.a as usize,
            )
        });
    let mut cached_slice_buf: Option<Vec<u8>> = None;
    let mut cached_stats: Option<HitSliceStats> = None;
    let load_slice_buf = |slot: &mut Option<Vec<u8>>| -> Result<(), ScreenError> {
        if slot.is_none() {
            let mut buf = Vec::new();
            let abs_lo = rep.range_start + slice_lo as u64;
            let abs_hi = rep.range_start + slice_hi as u64;
            rep_packed.read(rep.contig as usize, abs_lo..abs_hi, &mut buf)?;
            *slot = Some(buf);
        }
        Ok(())
    };

    // Determine whether dense walks are guaranteed absent (`query.low == None` and
    // `dense_above == None`).
    let no_walks = if !params.allow_trimming || params.low_complexity_walks {
        false
    } else if rep.chain_isolated {
        // `scan_window` scanned all strided anchors of `rep`'s full window and verified
        // `anchor_bytes_for(total_anchors, min_anchors) <= CHAINING_BYTES` with
        // `!low_complexity_walks`, so `dense_above == None` and `query.low == None`.
        true
    } else if let Some(bounds) = bounds {
        let hit_span = rep.hit_hi.saturating_sub(rep.hit_lo);
        let bound = (hit_span / params.stride as usize + 1).saturating_mul(bounds.max_occurrences);
        if anchor_bytes_for(bound, params.min_anchors) <= CHAINING_BYTES {
            true
        } else if let Some((forward, reverse)) = cached {
            anchor_bytes_for(forward.len() + reverse.len(), params.min_anchors) <= CHAINING_BYTES
        } else {
            load_slice_buf(&mut cached_slice_buf)?;
            let slice_buf = cached_slice_buf.as_deref().unwrap_or(&[]);
            let stats = cached_stats
                .get_or_insert_with(|| bounds.hit_slice_stats(query, slice_buf, slice_lo));
            anchor_bytes_for(stats.anchor_count, params.min_anchors) <= CHAINING_BYTES
        }
    } else {
        false
    };

    if !need_trimmed_check {
        return Ok((false, no_walks));
    }
    if !params.allow_trimming || align_work.widenings > 0 || limited.is_some() {
        return Ok((false, no_walks));
    }

    // Every fragment of `rep` must lie strictly inside `rep`'s core slice.
    let rep_core_start = rep.range_start + rep.core_lo as u64;
    let rep_core_end = rep.range_start + rep.core_hi as u64;
    if !fragments.iter().all(|f| {
        let ci = f.alignment.contig_interval;
        ci.start >= rep_core_start && ci.end <= rep_core_end
    }) {
        return Ok((false, no_walks));
    }

    // Case 4A: Unconditional static proof (`core_margin >= query_len + max_band + a + 1`).
    if params.core_margin >= params.m_static {
        return Ok((
            !rep.chain_isolated || (no_walks && params.allow_chain_trim),
            no_walks,
        ));
    }

    // Case 4B: Post-alignment tight proof when `core_margin < m_static`.
    if !no_walks
        || params.core_margin <= params.max_silent_run
        || (rep.chain_isolated && !params.allow_isolated_flanks)
    {
        return Ok((false, no_walks));
    }
    if align_work.chains == 0 {
        return Ok((fragments.is_empty(), no_walks));
    }
    if align_work.chains != align_work.alignments || fragments.len() as u64 != align_work.alignments
    {
        return Ok((false, no_walks));
    }
    if align_work.redundant_chains > 0
        && align_work
            .chains
            .saturating_add(align_work.redundant_chains)
            >= PARALLEL_CHAINS_FROM as u64
    {
        return Ok((false, no_walks));
    }
    let Some(bounds) = bounds else {
        return Ok((false, no_walks));
    };
    let expected = align_work.anchors.checked_sub(rep.outer_noise_anchors);
    let cached_exact =
        cached.filter(|&(fwd, rev)| expected == Some((fwd.len() + rev.len()) as u64));
    // Fast O(anchors) query-span proof on cached strided anchors before re-chaining.
    if let Some((forward, reverse)) = cached_exact {
        let (mut q_lo, mut q_hi) = (u64::MAX, 0u64);
        for anchor in forward.iter().chain(reverse.iter()) {
            let start = u64::from(anchor.query);
            q_lo = q_lo.min(start);
            q_hi = q_hi.max(start + params.a);
        }
        if q_lo < q_hi {
            let max_dist = fragments.iter().fold(0u64, |best, frag| {
                let interval = frag.alignment.query_interval;
                best.max(q_hi.saturating_sub(interval.start))
                    .max(interval.end.saturating_sub(q_lo))
            });
            let worst = params
                .max_band
                .max(params.max_drift.div_ceil(2) + params.band_width);
            let mut narrow = params.narrow_0;
            while narrow <= max_dist.saturating_add(worst) && narrow < params.query_len {
                narrow = narrow.saturating_mul(4).min(params.query_len);
            }
            let needed = if narrow >= params.query_len {
                params.m_static
            } else {
                narrow + params.drift_margin + params.a + 1
            };
            if params.core_margin >= needed {
                return Ok((true, no_walks));
            }
        }
    }
    if let Some(expected) = expected {
        let mut scanned = Vec::new();
        let strands = if cached.is_some() {
            cached
        } else {
            load_slice_buf(&mut cached_slice_buf)?;
            find_subslice_anchors(
                query.table(),
                cached_slice_buf.as_deref().unwrap_or(&[]),
                slice_lo,
                rep.window_len(),
                usize::try_from(expected).unwrap_or(usize::MAX),
                &mut scanned,
            )
            .then(|| {
                scanned.split_at(scanned.partition_point(|anchor| anchor.strand == Strand::Forward))
            })
        };
        if let Some(strands) = strands
            && let Some(needed) = exact_margin(
                query,
                params,
                rep,
                strands,
                expected,
                fragments,
                align_work.redundant_chains,
            )
            && params.core_margin >= needed
        {
            return Ok((true, no_walks));
        }
    }
    if cached_exact.is_some() {
        return Ok((false, no_walks));
    }

    load_slice_buf(&mut cached_slice_buf)?;
    let slice_buf = cached_slice_buf.as_deref().unwrap_or(&[]);
    let stats =
        cached_stats.get_or_insert_with(|| bounds.hit_slice_stats(query, slice_buf, slice_lo));
    let HitSliceStats {
        q_hit_lo, q_hit_hi, ..
    } = *stats;
    if q_hit_lo >= q_hit_hi {
        return Ok((false, no_walks));
    }

    // General multi-chain / multi-occurrence query-span proof.
    let mut max_q_dist = 0u64;
    for frag in fragments {
        let qi = frag.alignment.query_interval;
        max_q_dist = max_q_dist
            .max(q_hit_hi.saturating_sub(qi.start))
            .max(qi.end.saturating_sub(q_hit_lo));
    }

    let mut narrow = params.narrow_0;
    let worst_diag = params.max_band.max(
        params
            .max_drift
            .div_ceil(2)
            .saturating_add(params.band_width),
    );
    let threshold = max_q_dist.saturating_add(worst_diag);
    while narrow <= threshold && narrow < params.query_len {
        narrow = narrow.saturating_mul(4).min(params.query_len);
    }
    let needed = if narrow >= params.query_len {
        params.m_static
    } else {
        narrow
            .saturating_add(params.drift_margin)
            .saturating_add(params.a)
            .saturating_add(1)
    };
    Ok((params.core_margin >= needed, no_walks))
}

/// Metadata extracted during Pass 1 for one eligible window.
enum WindowScan {
    Empty {
        win_ref: WindowRef,
    },
    HasHits {
        win_ref: WindowRef,
        eff_cut_left: bool,
        eff_cut_right: bool,
        stride_phase: u8,
        core_hash: u64,
        cached_anchors: Option<Vec<Anchor>>,
        core_bases: Option<Vec<u8>>,
    },
}

type CoreBucketKey = (usize, bool, bool, u8, u64);
type ExactSpanKey = (u64, bool, u64, u64, bool, bool, bool);

/// Lock-free 32 KiB 2-probe atomic bitset skipping `core_bases` clones on singleton cores.
struct SeenCores {
    bits: Box<[AtomicU64]>,
}

const SEEN_WORDS: usize = 4_096;
const SEEN_BIT_MASK: usize = SEEN_WORDS * 64 - 1;

impl SeenCores {
    fn new() -> Self {
        let bits: Vec<AtomicU64> = (0..SEEN_WORDS).map(|_| AtomicU64::new(0)).collect();
        Self {
            bits: bits.into_boxed_slice(),
        }
    }

    /// Marks `hash` as seen and returns whether both probes were already set (2nd+ occurrence).
    fn mark_seen(&self, hash: u64) -> bool {
        let b0 = (hash as usize) & SEEN_BIT_MASK;
        let b1 = ((hash >> 24) as usize) & SEEN_BIT_MASK;
        let m0 = 1u64 << (b0 & 63);
        let m1 = 1u64 << (b1 & 63);
        let had0 = (self.bits[b0 >> 6].fetch_or(m0, Ordering::Relaxed) & m0) != 0;
        let had1 = (self.bits[b1 >> 6].fetch_or(m1, Ordering::Relaxed) & m1) != 0;
        had0 && had1
    }
}

/// Pre-deduplicates windows before Pass 1: clustered pack windows sharing an `ExactSpan` group in
/// O(1) without touching bases; non-exact pack windows skip pre-dedup; plain windows hash packed
/// bases and verify equality.
fn packed_matches(
    located: &[LocatedCandidate],
    tasks: &[(WindowRef, bool)],
    control: SearchControl<'_>,
) -> Result<Vec<Option<usize>>, ScreenError> {
    let packed = |window: WindowRef| &located[window.cand_index].packed;
    let mut matches = vec![None; tasks.len()];
    let mut exact_first: FastMap<ExactSpanKey, usize> = FastMap::default();
    let mut plain_indices: Vec<usize> = Vec::new();
    for (index, &(window, skip)) in tasks.iter().enumerate() {
        control.check()?;
        let seq = packed(window);
        if seq.in_pack(window.contig as usize) {
            let range = window.range();
            if let Some(key) =
                seq.resident_key(window.contig as usize, std::slice::from_ref(&range))
                && let [span] = key.copies.as_slice()
            {
                let exact_key = (
                    key.cluster,
                    span.reverse,
                    span.start,
                    span.end,
                    window.cut_left,
                    window.cut_right,
                    skip,
                );
                let earlier = *exact_first.entry(exact_key).or_insert(index);
                matches[index] = (earlier != index).then_some(earlier);
            }
        } else {
            plain_indices.push(index);
        }
    }
    if plain_indices.is_empty() {
        return Ok(matches);
    }
    PackedSequence::warm_windows(plain_indices.iter().map(|&idx| {
        let window = tasks[idx].0;
        (packed(window), window.contig as usize, window.range())
    }))?;
    let hash = |&idx: &usize| {
        let (window, skip) = tasks[idx];
        let digest = packed(window).packed_window_hash(window.contig as usize, window.range())?;
        Some((
            idx,
            (
                window.window_len(),
                window.cut_left,
                window.cut_right,
                skip,
                digest,
            ),
        ))
    };
    let hashes: Vec<_> = if rayon::current_thread_index().is_some() {
        plain_indices.par_iter().map(hash).collect()
    } else {
        plain_indices.iter().map(hash).collect()
    };
    let mut first = FastMap::default();
    let mut to_verify = Vec::new();
    for item in hashes {
        control.check()?;
        let Some((index, key)) = item else { continue };
        let earlier = *first.entry(key).or_insert(index);
        if earlier != index {
            to_verify.push((index, earlier));
        }
    }
    let verify = |(index, earlier): (usize, usize)| -> Result<(usize, Option<usize>), ScreenError> {
        control.check()?;
        let (window, other) = (tasks[index].0, tasks[earlier].0);
        let equal = packed(window).packed_windows_equal(
            (window.contig as usize, window.range()),
            packed(other),
            (other.contig as usize, other.range()),
        );
        Ok((index, (equal == Some(true)).then_some(earlier)))
    };
    let verified: Vec<_> = if rayon::current_thread_index().is_some() {
        to_verify
            .into_par_iter()
            .map(verify)
            .collect::<Result<_, _>>()?
    } else {
        to_verify
            .into_iter()
            .map(verify)
            .collect::<Result<_, _>>()?
    };
    for (index, root) in verified {
        matches[index] = root;
    }
    Ok(matches)
}

impl WindowScan {
    fn shared(&self, window: WindowRef) -> Self {
        match self {
            Self::Empty { .. } => Self::Empty { win_ref: window },
            Self::HasHits {
                win_ref,
                eff_cut_left,
                eff_cut_right,
                stride_phase,
                core_hash,
                ..
            } => Self::HasHits {
                win_ref: WindowRef {
                    cand_index: window.cand_index,
                    contig_slot: window.contig_slot,
                    range_slot: window.range_slot,
                    contig: window.contig,
                    range_start: window.range_start,
                    range_end: window.range_end,
                    ..*win_ref
                },
                eff_cut_left: *eff_cut_left,
                eff_cut_right: *eff_cut_right,
                stride_phase: *stride_phase,
                core_hash: *core_hash,
                cached_anchors: None,
                core_bases: None,
            },
        }
    }
}

/// Builds a batch-wide zero-loss per-window deduplication plan across all candidates (including
/// multi-window and multi-contig candidates), with empty-window skipping and flank-isolated core
/// projection.
#[cfg(test)]
pub(super) fn build_dedup_plan(
    located: &[LocatedCandidate],
    query: &PreparedQuery,
    config: &AlignStageConfig,
    low_complexity_walks: bool,
    enabled: bool,
    control: SearchControl<'_>,
) -> Result<DedupPlan, ScreenError> {
    let budget = AnchorBudget::shared(ReuseCaps::default());
    build_plan_inner(
        located,
        query,
        config,
        low_complexity_walks,
        enabled,
        MIN_REP_BYTES,
        &budget,
        control,
    )
}

/// As `build_dedup_plan`, sharing one nonblocking `anchor_budget` and retaining at most
/// `rep_cores` representative core bases.
#[allow(clippy::too_many_arguments)]
pub(super) fn build_shared_plan(
    located: &[LocatedCandidate],
    query: &PreparedQuery,
    config: &AlignStageConfig,
    low_complexity_walks: bool,
    enabled: bool,
    rep_cores: usize,
    anchor_budget: &Arc<AnchorBudget>,
    control: SearchControl<'_>,
) -> Result<DedupPlan, ScreenError> {
    build_plan_inner(
        located,
        query,
        config,
        low_complexity_walks,
        enabled,
        rep_cores,
        anchor_budget,
        control,
    )
}

/// As `build_dedup_plan`, capping retained representative core bases at `max_rep_bytes`.
#[cfg(test)]
pub(super) fn build_dedup_plan_with_cap(
    located: &[LocatedCandidate],
    query: &PreparedQuery,
    config: &AlignStageConfig,
    low_complexity_walks: bool,
    enabled: bool,
    max_rep_bytes: usize,
    control: SearchControl<'_>,
) -> Result<DedupPlan, ScreenError> {
    let budget = AnchorBudget::shared(ReuseCaps::default());
    build_plan_inner(
        located,
        query,
        config,
        low_complexity_walks,
        enabled,
        max_rep_bytes,
        &budget,
        control,
    )
}

#[allow(clippy::too_many_arguments)]
fn build_plan_inner(
    located: &[LocatedCandidate],
    query: &PreparedQuery,
    config: &AlignStageConfig,
    low_complexity_walks: bool,
    enabled: bool,
    max_rep_bytes: usize,
    anchor_budget: &Arc<AnchorBudget>,
    control: SearchControl<'_>,
) -> Result<DedupPlan, ScreenError> {
    let direct_all = |params: DedupParams| DedupPlan {
        groups: Vec::new(),
        direct_candidates: vec![true; located.len()],
        candidate_windows: Vec::new(),
        cached_anchors: AnchorCache::default(),
        cached_bytes: 0,
        anchor_budget: None,
        params,
        bounds: None,
    };

    if !enabled || located.is_empty() || max_rep_bytes == 0 || config.keep_within_limits {
        let params = DedupParams::new(query, config, low_complexity_walks, None);
        return Ok(direct_all(params));
    }

    // Pre-check candidate contigs and count total eligible windows.
    let mut eligible_tasks: Vec<(WindowRef, bool)> = Vec::new();
    let mut candidate_eligible = vec![true; located.len()];
    let mut total_window_bases = 0u64;

    for (cand_index, candidate) in located.iter().enumerate() {
        control.check()?;
        let mut cand_ok = !candidate.located.alignment_windows.is_empty();
        let mut cand_tasks: Vec<(WindowRef, bool)> = Vec::new();
        for (contig_slot, contig_windows) in candidate.located.alignment_windows.iter().enumerate()
        {
            if contig_windows.ranges.is_empty() {
                cand_ok = false;
                break;
            }
            let contig_range = candidate
                .packed
                .contig_range(contig_windows.contig as usize)?;
            let contig_len = contig_range.end - contig_range.start;
            let mut contig_bases = 0u64;
            let mut contig_empty_bytes = 0u64;
            let mut prev_end: Option<u64> = None;
            for range in &contig_windows.ranges {
                if range.start >= range.end || range.end > contig_len {
                    cand_ok = false;
                    break;
                }
                if prev_end.is_some_and(|pe| range.start <= pe) {
                    cand_ok = false;
                    break;
                }
                prev_end = Some(range.end);
                let w_len = range.end - range.start;
                contig_bases = contig_bases.saturating_add(w_len);
                contig_empty_bytes =
                    contig_empty_bytes.saturating_add(w_len.saturating_mul(2).max(8));
            }
            if !cand_ok || contig_bases > config.max_window_bases {
                cand_ok = false;
                break;
            }
            // Empty-window skipping requires the contig's per-window `Vec<u8>` capacity upper
            // bound (including Rust's 8-byte `MIN_NON_ZERO_CAP`) to stay within
            // `max_prepared_bytes` so limit-raising / `limited_entries` accounting never diverges.
            let can_skip_empty = contig_empty_bytes <= config.max_prepared_bytes as u64;
            for (range_slot, range) in contig_windows.ranges.iter().enumerate() {
                let len = (range.end - range.start) as usize;
                let cut_left = range.start > 0;
                let cut_right = range.end < contig_len;
                cand_tasks.push((
                    WindowRef {
                        cand_index,
                        contig_slot,
                        range_slot,
                        contig: contig_windows.contig,
                        range_start: range.start,
                        range_end: range.end,
                        cut_left,
                        cut_right,
                        eff_cut_left: cut_left,
                        eff_cut_right: cut_right,
                        core_lo: 0,
                        core_hi: len,
                        hit_lo: 0,
                        hit_hi: len,
                        chain_isolated: false,
                        outer_noise_anchors: 0,
                    },
                    can_skip_empty,
                ));
            }
            total_window_bases = total_window_bases.saturating_add(contig_bases);
        }
        if cand_ok {
            eligible_tasks.extend(cand_tasks);
        } else {
            candidate_eligible[cand_index] = false;
        }
    }

    if eligible_tasks.is_empty()
        || (eligible_tasks.len() == 1 && total_window_bases <= query.length() / 4)
    {
        let params = DedupParams::new(query, config, low_complexity_walks, None);
        return Ok(direct_all(params));
    }

    let bounds = BatchBounds::build(query, low_complexity_walks);
    let params = DedupParams::new(query, config, low_complexity_walks, bounds.as_ref());

    // Pass 1: read each eligible window once using reusable per-worker scratch buffers, detect
    // zero-hit or zero-linkable empty windows, trim isolated silent or noise-only flanks, and
    // hash canonical cores.
    let mut anchor_guard = BudgetGuard::new(anchor_budget);
    let core_budget = AtomicUsize::new(0);
    let seen_cores = SeenCores::new();
    let matches = packed_matches(located, &eligible_tasks, control)?;
    let scanned: Vec<_> = eligible_tasks
        .par_iter()
        .zip(&matches)
        .map_init(
            ScanScratch::default,
            |scratch, (&(win_ref, can_skip_empty), earlier)| {
                earlier.is_none().then(|| {
                    scan_window(
                        &located[win_ref.cand_index],
                        win_ref,
                        can_skip_empty,
                        query,
                        bounds.as_ref(),
                        &params,
                        scratch,
                        &anchor_guard,
                        (&core_budget, max_rep_bytes, &seen_cores),
                        control,
                    )
                })
            },
        )
        .collect();

    let mut parsed: Vec<WindowScan> = Vec::with_capacity(scanned.len());
    let mut freq: FastMap<CoreBucketKey, usize> = FastMap::default();
    let mut cached_count = 0usize;
    for (index, item) in scanned.into_iter().enumerate() {
        let item = match item {
            Some(item) => item?,
            None => parsed[matches[index].unwrap()].shared(eligible_tasks[index].0),
        };
        if let WindowScan::HasHits {
            win_ref,
            eff_cut_left,
            eff_cut_right,
            stride_phase,
            core_hash,
            cached_anchors,
            ..
        } = &item
        {
            if cached_anchors.is_some() {
                cached_count += 1;
            }
            let core_len = win_ref.core_hi - win_ref.core_lo;
            *freq
                .entry((
                    core_len,
                    *eff_cut_left,
                    *eff_cut_right,
                    *stride_phase,
                    *core_hash,
                ))
                .or_default() += 1;
        }
        parsed.push(item);
    }

    // Pass 2: only buckets with >= 2 windows re-read their core slice to verify byte-for-byte
    // equality, retaining at most `max_rep_bytes` of unique representative core bases.
    let mut candidate_windows: Vec<Vec<Vec<WindowPlan>>> = located
        .iter()
        .map(|cand| {
            cand.located
                .alignment_windows
                .iter()
                .map(|cw| vec![WindowPlan::Unique; cw.ranges.len()])
                .collect()
        })
        .collect();
    let mut has_non_unique = vec![false; located.len()];

    struct PendingGroup {
        members: Vec<WindowRef>,
        roots: Vec<usize>,
    }
    let mut buckets: FastMap<CoreBucketKey, usize> = FastMap::default();
    let mut pending_groups: Vec<PendingGroup> = Vec::new();
    let mut retained_rep_bytes = 0usize;
    let mut raw_cached: Vec<((usize, usize, usize), Vec<Anchor>)> =
        Vec::with_capacity(cached_count);
    let mut root_cores: FastMap<usize, Vec<u8>> = FastMap::default();

    for (index, item) in parsed.into_iter().enumerate() {
        let root = matches[index].unwrap_or(index);
        match item {
            WindowScan::Empty { win_ref } => {
                candidate_windows[win_ref.cand_index][win_ref.contig_slot][win_ref.range_slot] =
                    WindowPlan::Empty;
                has_non_unique[win_ref.cand_index] = true;
            }
            WindowScan::HasHits {
                win_ref,
                eff_cut_left,
                eff_cut_right,
                stride_phase,
                core_hash,
                cached_anchors,
                core_bases,
            } => {
                if let Some(anchors) = cached_anchors {
                    raw_cached.push((
                        (win_ref.cand_index, win_ref.contig_slot, win_ref.range_slot),
                        anchors,
                    ));
                }
                let core_len = win_ref.core_hi - win_ref.core_lo;
                let bucket_key = (
                    core_len,
                    eff_cut_left,
                    eff_cut_right,
                    stride_phase,
                    core_hash,
                );
                if freq.get(&bucket_key).copied().unwrap_or(0) <= 1 || core_len > max_rep_bytes {
                    continue;
                }
                if let Some(bases) = core_bases {
                    root_cores.entry(root).or_insert(bases);
                }
                if let Some(&gid) = buckets.get(&bucket_key) {
                    pending_groups[gid].members.push(win_ref);
                    pending_groups[gid].roots.push(root);
                } else if retained_rep_bytes.saturating_add(core_len) <= max_rep_bytes {
                    let gid = pending_groups.len();
                    retained_rep_bytes += core_len;
                    buckets.insert(bucket_key, gid);
                    pending_groups.push(PendingGroup {
                        members: vec![win_ref],
                        roots: vec![root],
                    });
                }
            }
        }
    }
    // Admission and member order are fixed before parallel verification. Hash collisions
    // retain their independent plan. No representative outlives its bucket.
    let verify = |group: &mut PendingGroup| -> Result<(), ScreenError> {
        let read = |window: WindowRef, out: &mut Vec<u8>| {
            control.check()?;
            let start = window.core_abs_start();
            let end = window.range_start + window.core_hi as u64;
            located[window.cand_index]
                .packed
                .read(window.contig as usize, start..end, out)?;
            Ok::<_, ScreenError>(())
        };
        let first = group.members[0];
        let first_cached = root_cores.get(&group.roots[0]).map(Vec::as_slice);
        let mut bases = Vec::new();
        let mut buffer = Vec::new();
        let mut kept = 1;
        // The root scan already checked every byte and cut flag. Only distinct roots
        // need a core comparison, including when a core hash collides.
        let mut verified = FastMap::default();
        for index in 1..group.members.len() {
            let window = group.members[index];
            let root = group.roots[index];
            let equal = if root == group.roots[0] {
                true
            } else if let Some(&equal) = verified.get(&root) {
                equal
            } else {
                if first_cached.is_none() && bases.is_empty() {
                    read(first, &mut bases)?;
                }
                let first_slice = first_cached.unwrap_or(&bases);
                let equal = match root_cores.get(&root) {
                    Some(other) => first_slice == other.as_slice(),
                    None => {
                        read(window, &mut buffer)?;
                        first_slice == buffer.as_slice()
                    }
                };
                verified.insert(root, equal);
                equal
            };
            if equal {
                group.members[kept] = window;
                group.roots[kept] = root;
                kept += 1;
            }
        }
        group.members.truncate(kept);
        Ok(())
    };
    if rayon::current_thread_index().is_some() {
        pending_groups.par_iter_mut().try_for_each(verify)?;
    } else {
        pending_groups.iter_mut().try_for_each(verify)?;
    }

    // Finalize groups with >= 2 members and pick the optimal representative per group:
    // - without low-complexity walks: shortest full window (fastest Stage-3 scan/chaining)
    // - with low-complexity walks: longest full window (guarantees `L_F <= L_R` for walk limits)
    // breaking ties in favor of single-window candidates.
    let is_single_window = |cand_index: usize| {
        let windows = &located[cand_index].located.alignment_windows;
        windows.len() == 1 && windows[0].ranges.len() == 1
    };

    let mut transfers = FastMap::default();
    let mut groups: Vec<WindowDedupGroup> = Vec::new();
    for mut pending in pending_groups {
        if pending.members.len() < 2 {
            continue;
        }
        let best_pos = pending
            .members
            .iter()
            .enumerate()
            .min_by_key(|&(pos, w)| {
                let len_key = if low_complexity_walks {
                    usize::MAX - w.window_len()
                } else {
                    w.window_len()
                };
                (len_key, !is_single_window(w.cand_index), pos)
            })
            .map_or(0, |(pos, _)| pos);
        let root = eligible_tasks[pending.roots[best_pos]].0;
        let rep = pending.members.swap_remove(best_pos);
        let key = |w: WindowRef| (w.cand_index, w.contig_slot, w.range_slot);
        if key(root) != key(rep) {
            transfers.insert(key(root), key(rep));
        }
        // Preserve original member order after removing `rep`.
        pending
            .members
            .sort_unstable_by_key(|w| (w.cand_index, w.contig_slot, w.range_slot));
        let followers = pending.members;
        let any_trimmed =
            rep.is_trimmed_or_masked() || followers.iter().any(WindowRef::is_trimmed_or_masked);
        let any_chain_isolated = rep.chain_isolated || followers.iter().any(|w| w.chain_isolated);
        let group_id = groups.len();
        candidate_windows[rep.cand_index][rep.contig_slot][rep.range_slot] = WindowPlan::Group {
            group_id,
            member_slot: None,
        };
        has_non_unique[rep.cand_index] = true;
        for (member_slot, follower) in followers.iter().enumerate() {
            candidate_windows[follower.cand_index][follower.contig_slot][follower.range_slot] =
                WindowPlan::Group {
                    group_id,
                    member_slot: Some(member_slot),
                };
            has_non_unique[follower.cand_index] = true;
        }
        groups.push(WindowDedupGroup {
            rep,
            followers,
            any_trimmed,
            any_chain_isolated,
        });
    }

    let direct_candidates: Vec<bool> = (0..located.len())
        .map(|i| !candidate_eligible[i] || !has_non_unique[i])
        .collect();
    // Filter `raw_cached` in place so only Stage 3 Round-1 windows stay, shrinking the container
    // before returning dropped follower bytes to the shared budget.
    if !raw_cached.is_empty() {
        if !transfers.is_empty() {
            // Anchors are relative to the full window, identical for exact packed matches.
            for (key, _) in &mut raw_cached {
                if let Some(&rep) = transfers.get(key) {
                    *key = rep;
                }
            }
            raw_cached.sort_unstable_by_key(|&(key, _)| key);
        }
        let mut dropped_bytes = 0usize;
        raw_cached.retain(|((ci, cs, rs), anchors)| {
            let needed = direct_candidates[*ci]
                || matches!(
                    candidate_windows[*ci][*cs][*rs],
                    WindowPlan::Unique
                        | WindowPlan::Group {
                            member_slot: None,
                            ..
                        }
                );
            if !needed {
                dropped_bytes += anchor_entry_bytes(anchors.len());
            }
            needed
        });
        raw_cached.shrink_to_fit();
        anchor_guard.release(dropped_bytes);
    }
    debug_assert!(raw_cached.is_sorted_by_key(|&(k, _)| k));
    let cached_anchors = AnchorCache {
        entries: raw_cached,
    };
    let cached_bytes = anchor_guard.take_held();
    debug_assert_eq!(
        cached_bytes,
        cached_anchors
            .entries
            .iter()
            .map(|(_, a)| anchor_entry_bytes(a.len()))
            .sum::<usize>()
    );
    for (i, &is_direct) in direct_candidates.iter().enumerate() {
        if is_direct {
            candidate_windows[i].clear();
        }
    }

    Ok(DedupPlan {
        groups,
        direct_candidates,
        candidate_windows,
        cached_anchors,
        cached_bytes,
        anchor_budget: (cached_bytes > 0).then(|| Arc::clone(anchor_budget)),
        params,
        bounds,
    })
}

/// Reusable per-worker scratch buffers for Pass-1 window scanning.
#[derive(Default)]
struct ScanScratch {
    bases: Vec<u8>,
    anchors: Vec<Anchor>,
    linkable: Vec<bool>,
    active: BTreeMap<i64, VecDeque<u32>>,
    deque_pool: Vec<VecDeque<u32>>,
}

/// Copies `anchors` into an exact-capacity `Vec<Anchor>` if it fits the per-window cap and the
/// shared `anchor_budget` (charging both payload and map entry overhead, including empty lists).
fn cache_window_anchors(anchors: &[Anchor], anchor_guard: &BudgetGuard<'_>) -> Option<Vec<Anchor>> {
    if anchors.len() > WINDOW_ANCHOR_CAP {
        return None;
    }
    let bytes = anchor_entry_bytes(anchors.len());
    if !anchor_guard.try_reserve(bytes) {
        return None;
    }
    let mut copy = Vec::with_capacity(anchors.len());
    copy.extend_from_slice(anchors);
    Some(copy)
}

/// Counts strided anchors on `fwd` and `rev` lying outside `[core_lo..core_hi]` in O(log A).
fn count_outer_anchors(
    fwd: &[Anchor],
    rev: &[Anchor],
    len: usize,
    a_usize: usize,
    core_lo: usize,
    core_hi: usize,
) -> u64 {
    let fwd_left = fwd.partition_point(|anchor| (anchor.contig as usize) < core_lo);
    let fwd_right =
        fwd.len() - fwd.partition_point(|anchor| (anchor.contig as usize) + a_usize <= core_hi);
    let rev_right = rev.partition_point(|anchor| len - (anchor.contig as usize) > core_hi);
    let rev_left = rev.len()
        - rev.partition_point(|anchor| len - a_usize - (anchor.contig as usize) >= core_lo);
    let count = (fwd_left + fwd_right + rev_right + rev_left) as u64;
    #[cfg(debug_assertions)]
    {
        let naive = fwd
            .iter()
            .filter(|anchor| {
                let s = anchor.contig as usize;
                s < core_lo || s + a_usize > core_hi
            })
            .count()
            + rev
                .iter()
                .filter(|anchor| {
                    let s = len - a_usize - anchor.contig as usize;
                    s < core_lo || s + a_usize > core_hi
                })
                .count();
        debug_assert_eq!(count, naive as u64);
    }
    count
}

/// Scans one window in Pass 1: reads its bases, detects empty windows, computes flank-isolated
/// or chain-isolated core coordinates, caches full-window anchors within budget, and hashes the core.
#[allow(clippy::too_many_arguments)]
fn scan_window(
    candidate: &LocatedCandidate,
    mut win_ref: WindowRef,
    can_skip_empty: bool,
    query: &PreparedQuery,
    bounds: Option<&BatchBounds>,
    params: &DedupParams,
    scratch: &mut ScanScratch,
    anchor_guard: &BudgetGuard<'_>,
    (core_budget, core_limit, seen_cores): (&AtomicUsize, usize, &SeenCores),
    control: SearchControl<'_>,
) -> Result<WindowScan, ScreenError> {
    control.check()?;
    scratch.bases.clear();
    candidate
        .packed
        .read(win_ref.contig as usize, win_ref.range(), &mut scratch.bases)?;
    let len = scratch.bases.len();
    let mut have_full_anchors = false;

    let (eff_cut_left, eff_cut_right, stride_phase) = if let Some(bounds) = bounds {
        let core_margin = usize::try_from(params.core_margin).unwrap_or(usize::MAX);
        let edge_reach = usize::try_from(params.edge_reach).unwrap_or(usize::MAX);
        let cut_margin = if params.low_complexity_walks {
            core_margin.saturating_add(edge_reach)
        } else {
            core_margin.max(edge_reach)
        };

        // Fast single-scan path: scan strided anchors once within budget and reuse them in Stage 3.
        let mut fast_handled = false;
        let mut skip_chain_isolated = false;
        let mut fast_result = (win_ref.cut_left, win_ref.cut_right, 0u8);
        if params.allow_chain_trim && params.allow_isolated_flanks {
            scratch.anchors.clear();
            if find_subslice_anchors(
                query.table(),
                &scratch.bases,
                0,
                len,
                params.max_budget_anchors,
                &mut scratch.anchors,
            ) {
                have_full_anchors = true;
                if !can_skip_empty && len < core_margin {
                    win_ref.hit_lo = 0;
                    win_ref.hit_hi = len;
                    win_ref.core_lo = 0;
                    win_ref.core_hi = len;
                    win_ref.eff_cut_left = win_ref.cut_left;
                    win_ref.eff_cut_right = win_ref.cut_right;
                    win_ref.chain_isolated = false;
                    win_ref.outer_noise_anchors = 0;
                    fast_result = (win_ref.cut_left, win_ref.cut_right, 0u8);
                    fast_handled = true;
                } else {
                    let a_usize = params.a as usize;
                    let max_gap = params.max_gap as u32;
                    let split = scratch
                        .anchors
                        .partition_point(|anchor| anchor.strand == Strand::Forward);
                    let (fwd, rev) = scratch.anchors.split_at(split);
                    let fwd_bounds = linkable_contig_bounds(
                        fwd,
                        max_gap,
                        &mut scratch.linkable,
                        &mut scratch.active,
                        &mut scratch.deque_pool,
                    );
                    let rev_bounds = if fwd_bounds == LinkBounds::Exceeded {
                        LinkBounds::Exceeded
                    } else {
                        linkable_contig_bounds(
                            rev,
                            max_gap,
                            &mut scratch.linkable,
                            &mut scratch.active,
                            &mut scratch.deque_pool,
                        )
                    };
                    if fwd_bounds == LinkBounds::Exceeded || rev_bounds == LinkBounds::Exceeded {
                        skip_chain_isolated = true;
                    } else {
                        let mut link_lo = usize::MAX;
                        let mut link_hi = 0usize;
                        if let LinkBounds::Span(min_c, max_c) = fwd_bounds {
                            link_lo = link_lo.min(min_c as usize);
                            link_hi = link_hi.max(max_c as usize + a_usize);
                        }
                        if let LinkBounds::Span(min_c, max_c) = rev_bounds {
                            link_lo = link_lo.min(len - a_usize - max_c as usize);
                            link_hi = link_hi.max(len - min_c as usize);
                        }

                        if link_lo >= link_hi {
                            if can_skip_empty {
                                return Ok(WindowScan::Empty { win_ref });
                            }
                            win_ref.hit_lo = 0;
                            win_ref.hit_hi = len;
                            win_ref.core_lo = 0;
                            win_ref.core_hi = len;
                            win_ref.eff_cut_left = win_ref.cut_left;
                            win_ref.eff_cut_right = win_ref.cut_right;
                            win_ref.chain_isolated = false;
                            win_ref.outer_noise_anchors = 0;
                            fast_result = (win_ref.cut_left, win_ref.cut_right, 0u8);
                        } else {
                            let link_right_flank = len - link_hi;
                            let chain_trim_left = link_lo >= core_margin
                                && (!win_ref.cut_left || link_lo >= cut_margin);
                            let chain_trim_right = link_right_flank >= core_margin
                                && (!win_ref.cut_right || link_right_flank >= cut_margin);
                            let cand_core_lo = if chain_trim_left {
                                link_lo - core_margin
                            } else {
                                0
                            };
                            let cand_core_hi = if chain_trim_right {
                                link_hi + core_margin
                            } else {
                                len
                            };
                            let eff_cut_left = if chain_trim_left {
                                false
                            } else {
                                win_ref.cut_left
                            };
                            let eff_cut_right = if chain_trim_right {
                                false
                            } else {
                                win_ref.cut_right
                            };
                            let trimmed_or_masked = cand_core_lo > 0
                                || cand_core_hi < len
                                || eff_cut_left != win_ref.cut_left
                                || eff_cut_right != win_ref.cut_right;
                            if trimmed_or_masked {
                                win_ref.hit_lo = link_lo;
                                win_ref.hit_hi = link_hi;
                                win_ref.core_lo = cand_core_lo;
                                win_ref.core_hi = cand_core_hi;
                                win_ref.eff_cut_left = eff_cut_left;
                                win_ref.eff_cut_right = eff_cut_right;
                                win_ref.chain_isolated = true;
                                win_ref.outer_noise_anchors = count_outer_anchors(
                                    fwd,
                                    rev,
                                    len,
                                    a_usize,
                                    cand_core_lo,
                                    cand_core_hi,
                                );
                            } else {
                                win_ref.hit_lo = 0;
                                win_ref.hit_hi = len;
                                win_ref.core_lo = 0;
                                win_ref.core_hi = len;
                                win_ref.eff_cut_left = win_ref.cut_left;
                                win_ref.eff_cut_right = win_ref.cut_right;
                                win_ref.chain_isolated = false;
                                win_ref.outer_noise_anchors = 0;
                            }
                            let stride_phase = (win_ref.core_lo % params.stride as usize) as u8;
                            fast_result = (eff_cut_left, eff_cut_right, stride_phase);
                        }
                        fast_handled = true;
                    }
                }
            } else {
                // Full-window scan exceeded budget or `u32::MAX`; do not re-expand in fallback.
                skip_chain_isolated = true;
            }
        }

        if fast_handled {
            fast_result
        } else {
            match bounds.find_hit_bounds(query, &scratch.bases) {
                None if can_skip_empty => {
                    return Ok(WindowScan::Empty { win_ref });
                }
                None => {
                    // Contig exceeds `max_prepared_bytes`, so keep it in the normal path to
                    // preserve exact limit-raising / `limited_entries` semantics.
                    win_ref.hit_lo = 0;
                    win_ref.hit_hi = len;
                    win_ref.core_lo = 0;
                    win_ref.core_hi = len;
                    win_ref.eff_cut_left = win_ref.cut_left;
                    win_ref.eff_cut_right = win_ref.cut_right;
                    (win_ref.cut_left, win_ref.cut_right, 0u8)
                }
                Some((hit_lo, hit_hi)) => {
                    win_ref.hit_lo = hit_lo;
                    win_ref.hit_hi = hit_hi;
                    let right_flank = len - hit_hi;
                    let trim_left =
                        hit_lo >= core_margin && (!win_ref.cut_left || hit_lo >= cut_margin);
                    let trim_right = right_flank >= core_margin
                        && (!win_ref.cut_right || right_flank >= cut_margin);
                    let clean_core_lo = if trim_left { hit_lo - core_margin } else { 0 };
                    let clean_core_hi = if trim_right {
                        hit_hi + core_margin
                    } else {
                        len
                    };
                    let mut core_lo = clean_core_lo;
                    let mut core_hi = clean_core_hi;
                    let mut eff_cut_left = if trim_left { false } else { win_ref.cut_left };
                    let mut eff_cut_right = if trim_right { false } else { win_ref.cut_right };

                    let can_try_chain_isolated = !skip_chain_isolated
                        && params.allow_chain_trim
                        && (can_skip_empty || (params.allow_isolated_flanks && len >= core_margin));
                    if can_try_chain_isolated {
                        scratch.anchors.clear();
                        if find_subslice_anchors(
                            query.table(),
                            &scratch.bases[hit_lo..hit_hi],
                            hit_lo,
                            len,
                            params.max_budget_anchors,
                            &mut scratch.anchors,
                        ) {
                            let a_usize = params.a as usize;
                            let max_gap = params.max_gap as u32;
                            let split = scratch
                                .anchors
                                .partition_point(|anchor| anchor.strand == Strand::Forward);
                            let (fwd, rev) = scratch.anchors.split_at(split);
                            let fwd_bounds = linkable_contig_bounds(
                                fwd,
                                max_gap,
                                &mut scratch.linkable,
                                &mut scratch.active,
                                &mut scratch.deque_pool,
                            );
                            let rev_bounds = if fwd_bounds == LinkBounds::Exceeded {
                                LinkBounds::Exceeded
                            } else {
                                linkable_contig_bounds(
                                    rev,
                                    max_gap,
                                    &mut scratch.linkable,
                                    &mut scratch.active,
                                    &mut scratch.deque_pool,
                                )
                            };
                            if fwd_bounds != LinkBounds::Exceeded
                                && rev_bounds != LinkBounds::Exceeded
                            {
                                let mut link_lo = usize::MAX;
                                let mut link_hi = 0usize;
                                if let LinkBounds::Span(min_c, max_c) = fwd_bounds {
                                    link_lo = link_lo.min(min_c as usize);
                                    link_hi = link_hi.max(max_c as usize + a_usize);
                                }
                                if let LinkBounds::Span(min_c, max_c) = rev_bounds {
                                    link_lo = link_lo.min(len - a_usize - max_c as usize);
                                    link_hi = link_hi.max(len - min_c as usize);
                                }

                                if link_lo >= link_hi {
                                    if can_skip_empty {
                                        return Ok(WindowScan::Empty { win_ref });
                                    }
                                } else if params.allow_isolated_flanks {
                                    let link_right_flank = len - link_hi;
                                    let chain_trim_left = link_lo >= core_margin
                                        && (!win_ref.cut_left || link_lo >= cut_margin);
                                    let chain_trim_right = link_right_flank >= core_margin
                                        && (!win_ref.cut_right || link_right_flank >= cut_margin);
                                    let cand_core_lo = if chain_trim_left {
                                        link_lo - core_margin
                                    } else {
                                        0
                                    };
                                    let cand_core_hi = if chain_trim_right {
                                        link_hi + core_margin
                                    } else {
                                        len
                                    };
                                    if cand_core_lo > clean_core_lo || cand_core_hi < clean_core_hi
                                    {
                                        core_lo = cand_core_lo;
                                        core_hi = cand_core_hi;
                                        eff_cut_left = if chain_trim_left {
                                            false
                                        } else {
                                            win_ref.cut_left
                                        };
                                        eff_cut_right = if chain_trim_right {
                                            false
                                        } else {
                                            win_ref.cut_right
                                        };
                                        win_ref.chain_isolated = true;
                                        win_ref.outer_noise_anchors = count_outer_anchors(
                                            fwd,
                                            rev,
                                            len,
                                            a_usize,
                                            cand_core_lo,
                                            cand_core_hi,
                                        );
                                    }
                                }
                            }
                        }
                    }

                    win_ref.core_lo = core_lo;
                    win_ref.core_hi = core_hi;
                    win_ref.eff_cut_left = eff_cut_left;
                    win_ref.eff_cut_right = eff_cut_right;
                    let stride_phase = (win_ref.core_lo % params.stride as usize) as u8;
                    (eff_cut_left, eff_cut_right, stride_phase)
                }
            }
        }
    } else {
        win_ref.hit_lo = 0;
        win_ref.hit_hi = len;
        win_ref.core_lo = 0;
        win_ref.core_hi = len;
        win_ref.eff_cut_left = win_ref.cut_left;
        win_ref.eff_cut_right = win_ref.cut_right;
        (win_ref.cut_left, win_ref.cut_right, 0u8)
    };

    let cached_anchors = have_full_anchors
        .then(|| cache_window_anchors(&scratch.anchors, anchor_guard))
        .flatten();
    let core = &scratch.bases[win_ref.core_lo..win_ref.core_hi];
    let mut hasher = fast_hasher();
    core.hash(&mut hasher);
    eff_cut_left.hash(&mut hasher);
    eff_cut_right.hash(&mut hasher);
    stride_phase.hash(&mut hasher);

    let core_hash = hasher.finish();
    let core_bases = (seen_cores.mark_seen(core_hash)
        && try_reserve_bytes(core_budget, core.len(), core_limit))
    .then(|| core.to_vec());

    Ok(WindowScan::HasHits {
        win_ref,
        eff_cut_left,
        eff_cut_right,
        stride_phase,
        core_hash,
        cached_anchors,
        core_bases,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::seeds::reverse_complement;
    use crate::test_support::{random_bases, rng};

    #[test]
    fn identical_windows_share() {
        use crate::search::ContigWindows;
        use crate::storage::ReadAt;
        use crate::test_support::{no_stop, test_shard};

        struct Reads(Vec<u8>, AtomicUsize);
        impl ReadAt for Reads {
            fn size(&self) -> u64 {
                self.0.size()
            }
            fn read_exact_at(&self, at: u64, out: &mut [u8]) -> std::io::Result<()> {
                self.0.read_exact_at(at, out)
            }
            fn is_memory_backed(&self) -> bool {
                self.0.is_memory_backed()
            }
            fn with_mapped(&self, at: u64, len: u64, visit: &mut dyn FnMut(&[u8])) -> bool {
                self.1.fetch_add(1, Ordering::Relaxed);
                self.0.with_mapped(at, len, visit)
            }
        }

        let directory = tempfile::tempdir().unwrap();
        let bases = random_bases(&mut rng(513), 2000);
        let shard = test_shard(directory.path(), &[vec![bases.clone()]]);
        let manifest = shard.manifest();
        let record = manifest.entries[0].sequence.as_ref().unwrap();
        let path = directory
            .path()
            .join(&manifest.sequence_files[record.file].path);
        let file = std::fs::read(path).unwrap();
        let data = &file[record.offset as usize..record.range().end as usize];
        let reads = Arc::new(Reads(data.to_vec(), AtomicUsize::new(0)));
        let candidates: Vec<_> = (0..2)
            .map(|entry| LocatedCandidate {
                located: LocatedEntry {
                    entry,
                    coverage_bound: 2000,
                    containment_estimate: 1.0,
                    alignment_windows: vec![ContigWindows {
                        contig: 0,
                        ranges: std::iter::once(0..2000).collect(),
                    }],
                },
                packed: shard.packed(0).unwrap().with_source(reads.clone()),
            })
            .collect();
        let config = AlignStageConfig::default();
        let query = PreparedQuery::new_for_walks(&bases, false, &config, false).unwrap();
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(2)
            .build()
            .unwrap();
        let plan = pool
            .install(|| build_dedup_plan(&candidates, &query, &config, false, true, no_stop()))
            .unwrap();
        assert_eq!(plan.groups.len(), 1);
        assert_eq!(plan.groups[0].followers.len(), 1);
        // Two hashes, two comparisons and one unpack. No second-pass reads.
        assert_eq!(reads.1.load(Ordering::Relaxed), 5);
    }

    #[test]
    fn hit_bounds_exact() {
        let mut r = rng(0xba1c);
        let query_bases = [
            random_bases(&mut r, 800),
            vec![b'A'; 80],
            vec![b'N'; 64],
            random_bases(&mut r, 600),
        ]
        .concat();
        for a in [8u8, 15, 25, 31] {
            for low_complexity_walks in [false, true] {
                let mut config = AlignStageConfig::default();
                config.anchors.a = a;
                let query = PreparedQuery::new_for_walks(
                    &query_bases,
                    false,
                    &config,
                    low_complexity_walks,
                )
                .unwrap();
                let bounds = BatchBounds::build(&query, low_complexity_walks).unwrap();

                // Build windows with zero hits, forward hits, reverse hits, low-complexity hits,
                // hits at edges, and interior N runs.
                let rev_piece = reverse_complement(&query_bases[200..260]);
                let windows: Vec<Vec<u8>> = vec![
                    vec![],
                    random_bases(&mut r, usize::from(a) - 1),
                    random_bases(&mut r, 500),
                    [
                        random_bases(&mut r, 300),
                        query_bases[100..140].to_vec(),
                        random_bases(&mut r, 400),
                    ]
                    .concat(),
                    [
                        random_bases(&mut r, 150),
                        rev_piece.clone(),
                        vec![b'N'; 10],
                        query_bases[950..990].to_ascii_lowercase(),
                        random_bases(&mut r, 200),
                    ]
                    .concat(),
                    [
                        random_bases(&mut r, 100),
                        vec![b'A'; 60],
                        random_bases(&mut r, 100),
                    ]
                    .concat(),
                    query_bases[..usize::from(a)].to_vec(),
                    [
                        random_bases(&mut r, 50),
                        query_bases[..usize::from(a)].to_vec(),
                    ]
                    .concat(),
                ];

                for window in &windows {
                    let got = bounds.find_hit_bounds(&query, window);
                    let mut exp_lo = usize::MAX;
                    let mut exp_hi = 0usize;
                    kmers(window, a, |kmer| {
                        if query.table().kmer_span(kmer.forward).is_some()
                            || query
                                .low_table()
                                .is_some_and(|low| low.kmer_span(kmer.forward).is_some())
                        {
                            exp_lo = exp_lo.min(kmer.position);
                            exp_hi = exp_hi.max(kmer.position + usize::from(a));
                        }
                    });
                    let expected = (exp_lo < exp_hi).then_some((exp_lo, exp_hi));
                    assert_eq!(got, expected, "a={a} low={low_complexity_walks}");
                }
            }
        }
    }

    #[test]
    fn cached_slice_exact() {
        let config = AlignStageConfig::default();
        let bases = random_bases(&mut rng(592), 300);
        let query = PreparedQuery::new(&bases, false, &config).unwrap();
        let window = [bases.clone(), reverse_complement(&bases)].concat();
        let mut all = Vec::new();
        assert!(find_subslice_anchors(
            query.table(),
            &window,
            0,
            window.len(),
            usize::MAX,
            &mut all
        ));
        for range in [0..600, 13..584, 76..319, 301..311, 221..499] {
            let mut scanned = Vec::new();
            assert!(find_subslice_anchors(
                query.table(),
                &window[range.clone()],
                range.start,
                window.len(),
                usize::MAX,
                &mut scanned
            ));
            let (forward, reverse) =
                slice_anchors(&all, range, window.len(), config.anchors.a as usize);
            assert!(forward.iter().chain(reverse).eq(scanned.iter()));
        }
    }

    #[test]
    fn palindrome_weight() {
        let mut config = AlignStageConfig::default();
        config.anchors.a = 8;
        let bases = b"ACGTACGTNACGTACGT";
        let query = PreparedQuery::new(bases, false, &config).unwrap();
        let bounds = BatchBounds::build(&query, true).unwrap();
        let stats = bounds.hit_slice_stats(&query, &bases[..8], 0);
        assert_eq!(bounds.max_occurrences, 4);
        assert_eq!(stats.anchor_count, 4);
        assert_eq!((stats.q_hit_lo, stats.q_hit_hi), (0, 17));
    }

    #[test]
    fn skips_periodic_circular() {
        let config = AlignStageConfig::default();
        let periodic = b"ACGT".repeat(40);
        let pq_periodic = PreparedQuery::new_for_walks(&periodic, false, &config, false).unwrap();
        assert!(BatchBounds::build(&pq_periodic, false).is_none());

        let normal = random_bases(&mut rng(0xc1cc), 500);
        let pq_circular = PreparedQuery::new_for_walks(&normal, true, &config, false).unwrap();
        assert!(BatchBounds::build(&pq_circular, false).is_none());
    }

    #[test]
    fn prepared_bytes_min() {
        assert_eq!(prepared_bytes_upper(0, 0), 0);
        assert_eq!(prepared_bytes_upper(1, 0), 8);
        assert_eq!(prepared_bytes_upper(2, 0), 8);
        assert_eq!(prepared_bytes_upper(3, 0), 8);
        assert_eq!(prepared_bytes_upper(4, 0), 8);
        assert_eq!(prepared_bytes_upper(5, 0), 10);
        assert!(
            prepared_bytes_upper(1, 1)
                >= 8 + size_of::<Chain>() + 4 * (size_of::<Anchor>() + size_of::<u32>())
        );
    }

    #[test]
    fn linkable_matches_oracle() {
        use rand::RngExt;

        let oracle = |strand: &[Anchor], max_gap: u32| -> Vec<bool> {
            let max_gap_i64 = i64::from(max_gap);
            let mut out = vec![false; strand.len()];
            for i in 0..strand.len() {
                for j in (i + 1)..strand.len() {
                    let dc = i64::from(strand[j].contig) - i64::from(strand[i].contig);
                    if dc == 0 {
                        continue;
                    }
                    if dc > max_gap_i64 {
                        break;
                    }
                    let dq = i64::from(strand[j].query) - i64::from(strand[i].query);
                    if dq > 0
                        && dq <= max_gap_i64
                        && (dc - dq).abs() <= CHAIN_DRIFT_BASES + dc.min(dq) / CHAIN_DRIFT_SHARE
                    {
                        out[i] = true;
                        out[j] = true;
                    }
                }
            }
            out
        };

        let mk = |pairs: &[(u32, u32)]| -> Vec<Anchor> {
            let mut anchors: Vec<Anchor> = pairs
                .iter()
                .map(|&(contig, query)| Anchor {
                    strand: Strand::Forward,
                    contig,
                    query,
                })
                .collect();
            anchors.sort_unstable();
            anchors
        };

        let mut active = BTreeMap::new();
        let mut pool = Vec::new();
        let edge_cases: Vec<(Vec<Anchor>, u32)> = vec![
            (vec![], 100),
            (mk(&[(10, 20)]), 100),
            (mk(&[(10, 20), (10, 25)]), 100),
            (mk(&[(10, 20), (15, 20)]), 100),
            (mk(&[(10, 20), (110, 120)]), 100),
            (mk(&[(10, 20), (111, 120)]), 100),
            (mk(&[(10, 20), (110, 121)]), 100),
            // Exact drift boundary: dc=100, dq=170 -> drift=70 == 50 + 100/5 (linkable);
            // dc=100, dq=171 -> drift=71 > 70 (not linkable).
            (mk(&[(10, 20), (110, 190)]), 200),
            (mk(&[(10, 20), (110, 191)]), 200),
            (mk(&[(10, 20), (180, 120)]), 200),
            (mk(&[(10, 20), (181, 120)]), 200),
            (mk(&[(0, 0), (1, 1), (10, 0), (11, u32::MAX)]), 10),
            (
                mk(&[(0, 50), (10, 50), (20, 60), (25, 40), (30, 55), (120, 56)]),
                15,
            ),
            // Same diagonal multiple anchors with drift boundary filtering earlier vs later `c`.
            (
                mk(&[
                    (0, 0),
                    (50, 50),
                    (100, 100),
                    (150, 150),
                    (200, 120),
                    (200, 280),
                ]),
                500,
            ),
            // Intervening lower-query anchor at `c=3996` must not hide link `(100,100) -> (4000,4000)`.
            (
                mk(&[(100, 100), (3996, 50), (4000, 4000), (4004, 4004)]),
                5_000,
            ),
        ];

        let mut scratch_linkable = Vec::new();
        for (anchors, max_gap) in edge_cases {
            let expected = oracle(&anchors, max_gap);
            let mut got = vec![false; anchors.len()];
            mark_linkable_strand(&anchors, max_gap, &mut got, &mut active, &mut pool);
            assert_eq!(got, expected, "max_gap={max_gap} anchors={anchors:?}");

            let exp_bounds = match expected
                .iter()
                .position(|&f| f)
                .zip(expected.iter().rposition(|&f| f))
            {
                Some((lo, hi)) => LinkBounds::Span(anchors[lo].contig, anchors[hi].contig),
                None => LinkBounds::None,
            };
            let got_bounds = linkable_contig_bounds(
                &anchors,
                max_gap,
                &mut scratch_linkable,
                &mut active,
                &mut pool,
            );
            assert_eq!(got_bounds, exp_bounds, "bounds max_gap={max_gap}");
        }

        let mut r = rng(0x114c_ab1e);
        for round in 0..48u32 {
            let count = r.random_range(0..200usize);
            let max_gap = [1u32, 5, 25, 200, 1_000, 5_000][round as usize % 6];
            let max_coord = max_gap.saturating_mul(4).max(20);
            let mut anchors: Vec<Anchor> = (0..count)
                .map(|_| Anchor {
                    strand: if round.is_multiple_of(2) {
                        Strand::Forward
                    } else {
                        Strand::Reverse
                    },
                    contig: r.random_range(0..max_coord),
                    query: r.random_range(0..max_coord),
                })
                .collect();
            anchors.sort_unstable();
            let expected = oracle(&anchors, max_gap);
            let mut got = vec![false; anchors.len()];
            mark_linkable_strand(&anchors, max_gap, &mut got, &mut active, &mut pool);
            assert_eq!(got, expected, "round={round} max_gap={max_gap}");

            let exp_bounds = match expected
                .iter()
                .position(|&f| f)
                .zip(expected.iter().rposition(|&f| f))
            {
                Some((lo, hi)) => LinkBounds::Span(anchors[lo].contig, anchors[hi].contig),
                None => LinkBounds::None,
            };
            let got_bounds = linkable_contig_bounds(
                &anchors,
                max_gap,
                &mut scratch_linkable,
                &mut active,
                &mut pool,
            );
            assert_eq!(
                got_bounds, exp_bounds,
                "bounds round={round} max_gap={max_gap}"
            );
        }
    }

    #[test]
    fn silent_run_bounds() {
        let mut r = rng(0x511e_4700);
        // Leading Ns, short ACGT run < a, normal run, 90-bp homopolymer island, interior Ns,
        // lowercase bases, trailing Ns.
        let query_bases = [
            vec![b'N'; 10],
            b"ACGTACGT".to_vec(),
            vec![b'N'; 5],
            random_bases(&mut r, 300),
            vec![b'A'; 90],
            random_bases(&mut r, 300).to_ascii_lowercase(),
            vec![b'N'; 12],
        ]
        .concat();
        let config = AlignStageConfig::default();
        let pq = PreparedQuery::new_for_walks(&query_bases, false, &config, false).unwrap();
        let bounds = BatchBounds::build(&pq, false).unwrap();
        assert!(bounds.max_silent_run >= 90);
        assert!(bounds.max_stride_run >= bounds.max_silent_run);
        assert!(bounds.max_stride_run < 160);
        let built = PreparedQuery::build_into(
            &query_bases,
            false,
            &config,
            false,
            false,
            &mut Default::default(),
        )
        .unwrap();
        let fused = BatchBounds::build(&built, false).unwrap();
        assert_eq!(fused.max_silent_run, bounds.max_silent_run);
        assert_eq!(fused.max_stride_run, bounds.max_stride_run);
    }

    #[test]
    fn bounded_anchors_stop() {
        let mut r = rng(0xb00d_cafe);
        // Repeat a 4-base motif with a nonperiodic tail so the query is linear and nonperiodic.
        let mut query = b"ACGT".repeat(4_000);
        query.extend(random_bases(&mut r, 64));
        let config = AlignStageConfig::default();
        let pq = PreparedQuery::new_for_walks(&query, false, &config, false).unwrap();
        let window = b"ACGT".repeat(500);
        let cap = 256;
        let mut anchors = Vec::new();
        assert!(!find_subslice_anchors(
            pq.table(),
            &window,
            0,
            window.len(),
            cap,
            &mut anchors
        ));
        assert!(anchors.is_empty());
        assert!(anchors.capacity() <= cap * 2);
    }

    #[test]
    fn link_sweep_caps() {
        // Increasing contig and decreasing query keep diagonals inside `max_band` with no link.
        let n = 600u32;
        let anchors: Vec<Anchor> = (0..n)
            .map(|i| Anchor {
                strand: Strand::Forward,
                contig: i * 2,
                query: 10_000 - i * 2,
            })
            .collect();
        let mut linkable = Vec::new();
        let mut active = BTreeMap::new();
        let mut pool = Vec::new();
        let bounds =
            linkable_contig_bounds(&anchors, 20_000, &mut linkable, &mut active, &mut pool);
        assert_eq!(bounds, LinkBounds::Exceeded);
    }

    #[test]
    fn shared_anchor_budget() {
        let cap = ANCHOR_ENTRY_BYTES * 2 + size_of::<Anchor>() * 4;
        let budget = Arc::new(AnchorBudget::new(cap));
        {
            let guard = BudgetGuard::new(&budget);
            // Empty list still charges map-entry overhead.
            assert!(cache_window_anchors(&[], &guard).is_some());
            assert_eq!(budget.used(), ANCHOR_ENTRY_BYTES);
            let four = vec![
                Anchor {
                    strand: Strand::Forward,
                    contig: 0,
                    query: 0,
                };
                4
            ];
            assert!(cache_window_anchors(&four, &guard).is_some());
            assert_eq!(budget.used(), cap);
            // Allowance exhausted: further caching returns None without panicking or blocking.
            assert!(cache_window_anchors(&[], &guard).is_none());
            assert_eq!(budget.used(), cap);
        }
        // Dropping the guard returns every byte.
        assert_eq!(budget.used(), 0);
    }

    #[test]
    fn redundant_trimmed_projection() {
        use crate::decide::DecisionRule;
        use crate::search::{
            AlignStageWorkspace, ContigWindows, EntryRequest, fragments_with_anchors,
        };
        use crate::test_support::{no_stop, test_shard};

        let (dir, mut random) = (tempfile::tempdir().unwrap(), rng(0x7edd));
        let query_part = random_bases(&mut random, 2_250);
        let mut contig_part = query_part.clone();
        for pos in (1_000..1_250).step_by(10) {
            contig_part[pos] = if contig_part[pos] == b'A' { b'C' } else { b'A' };
        }
        let query_bases = [
            random_bases(&mut random, 8_000),
            query_part,
            random_bases(&mut random, 8_000),
        ]
        .concat();
        let shared = [
            random_bases(&mut random, 3_500),
            contig_part,
            random_bases(&mut random, 3_500),
        ]
        .concat();
        let seqs = [
            [
                random_bases(&mut random, 512),
                shared.clone(),
                random_bases(&mut random, 512),
            ]
            .concat(),
            [
                random_bases(&mut random, 1_536),
                shared,
                random_bases(&mut random, 1_536),
            ]
            .concat(),
        ];
        let shard = test_shard(dir.path(), &[vec![seqs[0].clone()], vec![seqs[1].clone()]]);
        let mut config = AlignStageConfig::default();
        config.chains.max_gap = 200;
        let query = PreparedQuery::new_for_walks(&query_bases, false, &config, false).unwrap();
        let make = |entry: u32| {
            let len = seqs[entry as usize].len() as u64;
            let alignment_windows = vec![ContigWindows {
                contig: 0,
                ranges: std::iter::once(0..len).collect(),
            }];
            LocatedCandidate {
                located: LocatedEntry {
                    entry,
                    coverage_bound: len,
                    containment_estimate: 1.0,
                    alignment_windows,
                },
                packed: shard.packed(entry).unwrap(),
            }
        };
        let candidates = [make(0), make(1)];
        let plan = build_dedup_plan(&candidates, &query, &config, false, true, no_stop()).unwrap();
        let rep = &plan.groups[0].rep;
        let (workspace, rule) = (AlignStageWorkspace::default(), DecisionRule::default());
        let candidate = &candidates[rep.cand_index];
        let request = EntryRequest {
            packed: &candidate.packed,
            query: &query,
            located: &candidate.located,
            config: &config,
            rule: &rule,
            workspace: &workspace,
            control: no_stop(),
        };
        let (fragments, work, limited) = fragments_with_anchors(&request, None, None).unwrap();
        assert!(work.redundant_chains > 0);
        let checked = verify_trimmed_projection(
            &plan,
            &query,
            rep,
            request.packed,
            &fragments,
            &work,
            limited.as_ref(),
            true,
        );
        assert_eq!(checked.unwrap(), (true, true));
        let anchors = plan.window_anchors((rep.cand_index, 0, 0)).unwrap();
        let strands = slice_anchors(
            anchors,
            rep.core_lo..rep.core_hi,
            rep.window_len(),
            plan.params.a as usize,
        );
        let needed = exact_margin(
            &query,
            &plan.params,
            rep,
            strands,
            work.anchors - rep.outer_noise_anchors,
            &fragments,
            work.redundant_chains,
        );
        assert!(needed.is_some_and(|margin| plan.params.core_margin >= margin));
    }

    #[test]
    fn seen_cores_skips_singletons() {
        let seen = SeenCores::new();
        let mut false_hits = 0usize;
        for h in 1..=2_000u64 {
            let mixed = h.wrapping_mul(0x9e37_79b9_7f4a_7c15);
            if seen.mark_seen(mixed) {
                false_hits += 1;
            }
        }
        assert!(
            false_hits < 16,
            "unexpectedly high singleton FP: {false_hits}"
        );
        // Every repeated hash must report seen on its 2nd occurrence.
        for h in 1..=2_000u64 {
            let mixed = h.wrapping_mul(0x9e37_79b9_7f4a_7c15);
            assert!(seen.mark_seen(mixed));
        }
    }

    #[test]
    fn exact_span_dedup_groups() {
        use crate::index::order::EntryOrder;
        use crate::index::{Shard, build_shard};
        use crate::search::ContigWindows;
        use crate::test_support::{build_options, no_stop, write_entries};

        let dir = tempfile::tempdir().unwrap();
        let mut random = rng(0xde00_e5a1);
        let genome = random_bases(&mut random, 40_000);
        let mut edited = genome.clone();
        edited[12_000] = if edited[12_000] == b'A' { b'C' } else { b'A' };
        let entries: Vec<Vec<Vec<u8>>> = (0..6)
            .map(|i| {
                vec![if i == 5 {
                    edited.clone()
                } else {
                    genome.clone()
                }]
            })
            .collect();
        let inputs = write_entries(dir.path(), &entries);
        let mut opts = build_options(dir.path(), 2);
        opts.parameters.order = EntryOrder::Similarity;
        let path = dir.path().join("pack.jam");
        build_shard(&inputs, &path, &opts).unwrap();
        let shard = Shard::open(&path).unwrap();
        assert!(!shard.manifest().clusters.is_empty());
        let located: Vec<LocatedCandidate> = (0..entries.len() as u32)
            .map(|entry| LocatedCandidate {
                located: LocatedEntry {
                    entry,
                    coverage_bound: 4_000,
                    containment_estimate: 1.0,
                    alignment_windows: vec![ContigWindows {
                        contig: 0,
                        ranges: std::iter::once(10_000..16_000).collect(),
                    }],
                },
                packed: shard.packed(entry).unwrap(),
            })
            .collect();
        let tasks: Vec<(WindowRef, bool)> = (0..located.len())
            .map(|cand_index| {
                (
                    WindowRef {
                        cand_index,
                        contig_slot: 0,
                        range_slot: 0,
                        contig: 0,
                        range_start: 10_000,
                        range_end: 16_000,
                        cut_left: true,
                        cut_right: true,
                        hit_lo: 0,
                        hit_hi: 6_000,
                        core_lo: 0,
                        core_hi: 6_000,
                        eff_cut_left: true,
                        eff_cut_right: true,
                        chain_isolated: false,
                        outer_noise_anchors: 0,
                    },
                    true,
                )
            })
            .collect();
        let matches = packed_matches(&located, &tasks, no_stop()).unwrap();
        let grouped = matches.iter().filter(|m| m.is_some()).count();
        assert!(
            grouped >= 3,
            "expected ExactSpan pre-dedup matches: {matches:?}"
        );
    }
}
