//! Process-wide retry memory admission and zero-loss all-window / flank-isolated shared-segment
//! deduplication helpers for `jam screen`.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::ScreenError;
use crate::align::{Anchor, AnchorConfig, CHAINING_BYTES, Chain};
use crate::decide::Fragment;
use crate::index::PackedSequence;
use crate::search::{
    AlignStageConfig, AlignWork, Limited, LocatedEntry, PreparedQuery, SearchControl, Stopped,
};
use crate::seeds::{base_code, kmers};
use crate::storage::lock;
use rayon::prelude::*;
use std::collections::HashMap;
use std::hash::{Hash, Hasher};
use std::mem::size_of;
use std::ops::Range;
use std::sync::{Condvar, Mutex};
use std::time::{Duration, Instant};

/// Poll interval while waiting on `MemoryAdmission` so cancellation flags wake waiters promptly.
const ADMISSION_POLL: Duration = Duration::from_millis(20);

/// Maximum bytes of unique representative core bases retained while grouping duplicates.
/// Once reached, additional non-matching windows fall back to unique (unshared) execution.
const MAX_DEDUP_REP_BYTES: usize = 32 << 20;

/// Maximum batch query length for which `BatchKmerSet` is built (2 Mbp, keeping table memory
/// bounded even when callers pass very large `batch_bases`). Larger batches still use exact
/// all-window deduplication without flank trimming.
const MAX_KMER_SET_QUERY_BASES: u64 = 2 << 20;

/// Drift margin constant matching `align::chain_alignment::DRIFT_MARGIN`.
const DRIFT_MARGIN: u64 = 64;

/// Initial chain extension matching `align::chain_alignment::FIRST_EXTENSION`.
const FIRST_EXTENSION: u64 = 128;

/// Parallel chain speculative threshold matching `search::align_stage::chains::PARALLEL_CHAINS_FROM`.
const PARALLEL_CHAINS_FROM: u64 = 16;

/// Chaining drift constants matching `align::chains::{DRIFT_BASES, DRIFT_SHARE, DRIFT_COST}`.
const CHAIN_DRIFT_BASES: i64 = 50;
const CHAIN_DRIFT_SHARE: i64 = 5;
const CHAIN_DRIFT_COST: i64 = 10;

/// Query length threshold for single-anchor chains matching `align::anchors::SINGLE_ANCHOR_BASES`.
const SINGLE_ANCHOR_BASES: u64 = 1_000;

/// Empty sentinel key in `BatchKmerSet` (valid because `a <= 31`, so 2-bit k-mers use <= 62 bits).
const EMPTY_KEY: u64 = u64::MAX;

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

/// Per-k-mer query span, occurrence count, and canonical strand orientation (exact when
/// `count == 1`) stored parallel to `BatchKmerSet::keys`.
#[derive(Clone, Copy, Default)]
struct KmerMeta {
    min_q: u32,
    max_q: u32,
    count: u32,
    /// For the first (and unique when `count == 1`) occurrence in `query.bases()`: whether its
    /// reverse complement was the canonical 2-bit value (`q_rev < q_fwd`).
    first_rev_canon: bool,
}

/// Exact base-composition entropy filter matching `align::anchors::EntropyLimit`.
struct AnchorEntropyLimit {
    a: usize,
    passes: Vec<bool>,
}

impl AnchorEntropyLimit {
    fn new(anchors: AnchorConfig) -> Self {
        let a = usize::from(anchors.a);
        let side = a + 1;
        let mut passes = vec![false; side * side * side];
        for count_a in 0..=a {
            for count_c in 0..=a - count_a {
                for count_g in 0..=a - count_a - count_c {
                    let counts = [count_a, count_c, count_g, a - count_a - count_c - count_g];
                    passes[(count_a * side + count_c) * side + count_g] =
                        base_entropy(counts, a) >= anchors.min_entropy;
                }
            }
        }
        Self { a, passes }
    }

    #[inline(always)]
    fn holds(&self, kmer: u64) -> bool {
        let mask = (u64::MAX >> (64 - 2 * self.a)) & 0x5555_5555_5555_5555;
        let (high, low) = ((kmer >> 1) & mask, kmer & mask);
        let t = (high & low).count_ones() as usize;
        let g = (high & !low).count_ones() as usize;
        let c = (!high & low & mask).count_ones() as usize;
        let side = self.a + 1;
        self.passes[((self.a - t - g - c) * side + c) * side + g]
    }
}

fn base_entropy(counts: [usize; 4], k: usize) -> f64 {
    counts
        .iter()
        .filter(|&&count| count > 0)
        .map(|&count| {
            let share = count as f64 / k as f64;
            -share * share.log2()
        })
        .sum()
}

/// Exact replica of `align::anchors::period`: whether `query` is a pure repeat of period <= `a`.
fn query_is_periodic(query: &[u8], circular: bool, a: usize) -> bool {
    if query.is_empty() || query.iter().any(|&base| base_code(base).is_none()) {
        return false;
    }
    (1..=a.min(query.len())).any(|candidate| {
        (!circular || query.len().is_multiple_of(candidate))
            && query
                .iter()
                .enumerate()
                .all(|(at, base)| base.eq_ignore_ascii_case(&query[at % candidate]))
    })
}

/// Fast L2-filtered open-addressing set of all canonical anchor `a`-mers of a batch query
/// (including low-complexity `a`-mers when `low_complexity_walks` is enabled), storing per-k-mer
/// occurrence multiplicity and query position span for zero-loss flank isolation.
pub(super) struct BatchKmerSet {
    a: u8,
    stride: u8,
    max_silent_acgt_run: u64,
    max_occurrences: usize,
    filter: Vec<u64>,
    filter_shift: u32,
    keys: Vec<u64>,
    slot_shift: u32,
    slot_mask: usize,
    meta: Vec<KmerMeta>,
}

impl BatchKmerSet {
    /// Builds the exact `a`-mer set for `query`, or returns `None` when flank trimming and empty
    /// window skipping must be disabled (circular query, periodic query, or oversized batch).
    pub fn build(
        query: &PreparedQuery,
        config: &AlignStageConfig,
        low_complexity_walks: bool,
    ) -> Option<Self> {
        let query_len = query.length();
        if query.circular() || query_len > MAX_KMER_SET_QUERY_BASES {
            return None;
        }
        let bases = query.bases();
        let a = config.anchors.a;
        let a_usize = usize::from(a);
        if query_is_periodic(bases, false, a_usize) {
            return None;
        }

        let max_keys = bases.len().saturating_sub(a_usize.saturating_sub(1));
        let slots = max_keys.saturating_mul(2).next_power_of_two().max(16);
        let slot_mask = slots - 1;
        let slot_shift = 64 - slots.trailing_zeros();
        let filter_bits = slots.saturating_mul(4).max(1024);
        let filter_words = filter_bits / 64;
        let filter_shift = 64 - filter_bits.trailing_zeros();

        let mut keys = vec![EMPTY_KEY; slots];
        let mut meta = vec![KmerMeta::default(); slots];
        let mut filter = vec![0u64; filter_words];
        let entropy = (!low_complexity_walks).then(|| AnchorEntropyLimit::new(config.anchors));
        let mut max_occurrences = 0usize;
        let mut max_silent_acgt_run = 0u64;

        // Scan each clean ACGT run of `bases` to populate both the exact k-mer table and
        // `max_silent_acgt_run` (longest clean ACGT stretch containing no indexed a-mer).
        let mut start = 0;
        while start < bases.len() {
            while start < bases.len() && base_code(bases[start]).is_none() {
                start += 1;
            }
            if start >= bases.len() {
                break;
            }
            let mut end = start;
            while end < bases.len() && base_code(bases[end]).is_some() {
                end += 1;
            }
            let run = &bases[start..end];
            if run.len() < a_usize {
                max_silent_acgt_run = max_silent_acgt_run.max(run.len() as u64);
            } else {
                let mut silent_start = 0usize;
                kmers(run, a, |kmer| {
                    if let Some(ref limit) = entropy
                        && !limit.holds(kmer.forward)
                    {
                        return;
                    }
                    let silent_end = kmer.position + a_usize - 1;
                    max_silent_acgt_run =
                        max_silent_acgt_run.max((silent_end - silent_start) as u64);
                    silent_start = kmer.position + 1;

                    let abs_q = (start + kmer.position) as u32;
                    let canon = kmer.canonical();
                    // A palindrome has forward == reverse and receives both a forward and a
                    // reverse occurrence in `QueryTable`, matching `QueryTable::multiplicity`.
                    let weight = if kmer.forward == kmer.reverse {
                        2u32
                    } else {
                        1u32
                    };
                    let hash = jamhash::jamhash_u64(canon);
                    let bit = (hash >> filter_shift) as usize;
                    filter[bit >> 6] |= 1u64 << (bit & 63);
                    let mut slot = (hash >> slot_shift) as usize;
                    loop {
                        let current = keys[slot];
                        if current == EMPTY_KEY {
                            keys[slot] = canon;
                            meta[slot] = KmerMeta {
                                min_q: abs_q,
                                max_q: abs_q,
                                count: weight,
                                first_rev_canon: kmer.reverse < kmer.forward,
                            };
                            max_occurrences = max_occurrences.max(weight as usize);
                            break;
                        }
                        if current == canon {
                            let entry = &mut meta[slot];
                            entry.min_q = entry.min_q.min(abs_q);
                            entry.max_q = entry.max_q.max(abs_q);
                            entry.count = entry.count.saturating_add(weight);
                            max_occurrences = max_occurrences.max(entry.count as usize);
                            break;
                        }
                        slot = (slot + 1) & slot_mask;
                    }
                });
                max_silent_acgt_run = max_silent_acgt_run.max((run.len() - silent_start) as u64);
            }
            start = end;
        }

        Some(Self {
            a,
            stride: config.anchors.stride,
            max_silent_acgt_run,
            max_occurrences,
            filter,
            filter_shift,
            keys,
            slot_shift,
            slot_mask,
            meta,
        })
    }

    #[inline(always)]
    pub(super) fn max_occurrences(&self) -> usize {
        self.max_occurrences
    }

    #[inline(always)]
    fn contains(&self, canon: u64) -> bool {
        let hash = jamhash::jamhash_u64(canon);
        let bit = (hash >> self.filter_shift) as usize;
        if (self.filter[bit >> 6] >> (bit & 63)) & 1 == 0 {
            return false;
        }
        let mut slot = (hash >> self.slot_shift) as usize;
        loop {
            let key = self.keys[slot];
            if key == canon {
                return true;
            }
            if key == EMPTY_KEY {
                return false;
            }
            slot = (slot + 1) & self.slot_mask;
        }
    }

    #[inline(always)]
    fn lookup(&self, canon: u64) -> Option<KmerMeta> {
        let hash = jamhash::jamhash_u64(canon);
        let bit = (hash >> self.filter_shift) as usize;
        if (self.filter[bit >> 6] >> (bit & 63)) & 1 == 0 {
            return None;
        }
        let mut slot = (hash >> self.slot_shift) as usize;
        loop {
            let key = self.keys[slot];
            if key == canon {
                return Some(self.meta[slot]);
            }
            if key == EMPTY_KEY {
                return None;
            }
            slot = (slot + 1) & self.slot_mask;
        }
    }

    /// Finds the leftmost start `hit_lo` and rightmost exclusive end `hit_hi` of any `a`-mer in
    /// `window` present in this batch query set, scanning inward from both ends so interior bases
    /// are never probed. Returns `None` when `window` contains zero matching `a`-mers.
    pub(super) fn find_hit_bounds(&self, window: &[u8]) -> Option<(usize, usize)> {
        let a = usize::from(self.a);
        if window.len() < a {
            return None;
        }
        let mask = (1u64 << (2 * a)) - 1;
        let rev_shift = 2 * (a - 1);

        // Forward scan: stop at the very first matching a-mer.
        let mut hit_lo: Option<usize> = None;
        let (mut fwd, mut rev, mut bases) = (0u64, 0u64, 0usize);
        for (i, &byte) in window.iter().enumerate() {
            let Some(code) = base_code(byte) else {
                bases = 0;
                continue;
            };
            let code = u64::from(code);
            fwd = ((fwd << 2) | code) & mask;
            rev = (rev >> 2) | ((3 - code) << rev_shift);
            bases += 1;
            if bases >= a && self.contains(fwd.min(rev)) {
                hit_lo = Some(i + 1 - a);
                break;
            }
        }
        let hit_lo = hit_lo?;

        // Backward scan from `window.len() - 1` down to `hit_lo`: stop at the first matching
        // a-mer from the right (guaranteed to succeed at latest at `hit_lo`).
        let (mut fwd, mut rev, mut bases) = (0u64, 0u64, 0usize);
        for i in (hit_lo..window.len()).rev() {
            let Some(code) = base_code(window[i]) else {
                fwd = 0;
                rev = 0;
                bases = 0;
                continue;
            };
            let code = u64::from(code);
            fwd = (fwd >> 2) | (code << rev_shift);
            rev = ((rev << 2) | (3 - code)) & mask;
            bases += 1;
            if bases >= a && self.contains(fwd.min(rev)) {
                return Some((hit_lo, i + a));
            }
        }
        // Unreachable because `window[hit_lo..hit_lo + a]` matched above.
        Some((hit_lo, hit_lo + a))
    }

    /// Scans `hit_slice` (window slice `hit_lo..hit_hi`) to compute:
    /// - exact strided anchor count,
    /// - exact `[q_hit_lo..q_hit_hi]` query span covered by matching `a`-mers, and
    /// - exact reconstructed `Vec<Anchor>` when every matching strided `a`-mer has `count == 1`
    ///   (unique non-palindromic query occurrence) and lies on one strand (`None` otherwise).
    fn hit_slice_stats(
        &self,
        hit_slice: &[u8],
        hit_lo: usize,
        window_len: usize,
    ) -> (usize, u64, u64, Option<Vec<Anchor>>) {
        let stride = usize::from(self.stride);
        let a = u64::from(self.a);
        let a_u32 = u32::from(self.a);
        let len_u32 = window_len as u32;
        let mut anchor_count = 0usize;
        let mut q_hit_lo = u64::MAX;
        let mut q_hit_hi = 0u64;
        let mut unique_anchors: Option<Vec<Anchor>> = Some(Vec::new());
        let mut seen_strand: Option<crate::align::Strand> = None;

        kmers(hit_slice, self.a, |kmer| {
            if let Some(m) = self.lookup(kmer.canonical()) {
                q_hit_lo = q_hit_lo.min(u64::from(m.min_q));
                q_hit_hi = q_hit_hi.max(u64::from(m.max_q) + a);
                let start = hit_lo + kmer.position;
                if start.is_multiple_of(stride) {
                    anchor_count = anchor_count.saturating_add(m.count as usize);
                    if let Some(list) = unique_anchors.as_mut() {
                        if m.count != 1 {
                            unique_anchors = None;
                        } else {
                            let w_rev_canon = kmer.reverse < kmer.forward;
                            let is_rev = w_rev_canon != m.first_rev_canon;
                            let strand = if is_rev {
                                crate::align::Strand::Reverse
                            } else {
                                crate::align::Strand::Forward
                            };
                            if seen_strand.is_some_and(|s| s != strand) {
                                unique_anchors = None;
                            } else {
                                seen_strand = Some(strand);
                                let contig = if is_rev {
                                    len_u32 - a_u32 - start as u32
                                } else {
                                    start as u32
                                };
                                list.push(Anchor {
                                    strand,
                                    contig,
                                    query: m.min_q,
                                });
                            }
                        }
                    }
                }
            }
        });
        if let Some(list) = unique_anchors.as_mut()
            && seen_strand.is_some_and(crate::align::Strand::is_reverse)
        {
            list.reverse();
        }
        (anchor_count, q_hit_lo, q_hit_hi, unique_anchors)
    }
}

/// Batch-level geometric parameters governing zero-loss flank isolation and post-alignment safety
/// verification.
#[derive(Clone, Copy, Debug)]
pub(super) struct DedupParams {
    pub a: u64,
    pub stride: u64,
    pub query_len: u64,
    pub max_gap: u32,
    pub min_anchors: u32,
    pub max_drift: u64,
    pub drift_margin: u64,
    pub band_width: u64,
    pub max_band: u64,
    pub edge_reach: u64,
    pub narrow_0: u64,
    pub m_static: u64,
    pub core_margin: u64,
    pub max_silent_acgt_run: u64,
    pub min_chain_identity: f64,
    pub low_complexity_walks: bool,
    pub allow_trim_and_empty: bool,
}

impl DedupParams {
    pub fn new(
        query: &PreparedQuery,
        config: &AlignStageConfig,
        low_complexity_walks: bool,
        kmer_set: Option<&BatchKmerSet>,
    ) -> Self {
        let a = u64::from(config.anchors.a);
        let stride = u64::from(config.anchors.stride);
        let query_len = query.length();
        let max_gap = config.chains.max_gap;
        let min_anchors = config.chains.min_anchors;
        let max_drift = u64::from(config.band.max_drift);
        let drift_margin = max_drift.saturating_add(DRIFT_MARGIN);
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
        let allow_trim_and_empty = kmer_set.is_some();
        let max_silent_acgt_run = kmer_set.map_or(u64::MAX, |ks| ks.max_silent_acgt_run);
        let core_margin = if !allow_trim_and_empty {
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
                .max(max_silent_acgt_run.saturating_add(1));
            m_static.min(post_margin)
        };
        Self {
            a,
            stride,
            query_len,
            max_gap,
            min_anchors,
            max_drift,
            drift_margin,
            band_width,
            max_band,
            edge_reach,
            narrow_0,
            m_static,
            core_margin,
            max_silent_acgt_run,
            min_chain_identity: config.min_chain_identity,
            low_complexity_walks,
            allow_trim_and_empty,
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
    pub params: DedupParams,
    pub kmer_set: Option<BatchKmerSet>,
}

/// Exact anchor/chaining byte pricing matching `align::chains::anchor_bytes`.
pub(super) fn anchor_bytes(count: usize, min_anchors: u32) -> usize {
    count
        .saturating_mul(
            2 * size_of::<Anchor>()
                + 2 * size_of::<i64>()
                + 4 * size_of::<usize>()
                + size_of::<bool>()
                + size_of::<u32>(),
        )
        .saturating_add(
            (2 * count / (min_anchors.max(1) as usize) + 4).saturating_mul(size_of::<Chain>()),
        )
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

/// Exact single-chain reach check: when `anchors` is the complete single-strand unique-occurrence
/// anchor list of `rep` and every consecutive step has a valid strictly positive chaining link
/// within `max_drift`, the first chain `C_0` provably spans `anchors[0]..=anchors[last]` with
/// drift bounded by `total_drift`, giving an exact tight upper bound on `align_chain_kernel`'s
/// final `narrow` and required margin.
fn single_chain_needed_margin(
    params: &DedupParams,
    anchors: &[Anchor],
    frag: &Fragment,
) -> Option<u64> {
    let fewest = if params.query_len <= SINGLE_ANCHOR_BASES {
        1
    } else {
        params.min_anchors
    };
    if anchors.len() < fewest as usize {
        return None;
    }
    let a = params.a as i64;
    let max_gap = i64::from(params.max_gap);
    let d0 = i64::from(anchors[0].contig) - i64::from(anchors[0].query);
    let (mut low_d, mut high_d) = (0i64, 0i64);
    for pair in anchors.windows(2) {
        let (prev, curr) = (pair[0], pair[1]);
        let contig_step = i64::from(curr.contig) - i64::from(prev.contig);
        let query_step = i64::from(curr.query) - i64::from(prev.query);
        if contig_step <= 0 || contig_step > max_gap || query_step <= 0 || query_step > max_gap {
            return None;
        }
        let drift = (contig_step - query_step).abs();
        if drift > CHAIN_DRIFT_BASES + contig_step.min(query_step) / CHAIN_DRIFT_SHARE {
            return None;
        }
        let gap_cost = if drift == 0 {
            0
        } else {
            drift / CHAIN_DRIFT_COST + 1 + i64::from(64 - (drift as u64).leading_zeros()) / 2
        };
        if contig_step.min(query_step).min(a) <= gap_cost {
            return None;
        }
        let rel_d = (i64::from(curr.contig) - i64::from(curr.query)) - d0;
        low_d = low_d.min(rel_d);
        high_d = high_d.max(rel_d);
    }
    let total_drift = low_d.unsigned_abs().max(high_d.unsigned_abs());
    if total_drift > params.max_drift {
        return None;
    }
    let c_margin = total_drift.saturating_add(DRIFT_MARGIN);
    // Match `ChainGeometry::new`: compute the exact band centre and width so custom
    // `band_width > 2 * DRIFT_MARGIN` cannot underestimate diagonal reach across narrow rounds.
    let (centre, band) = if c_margin > params.band_width {
        let centre = low_d + (high_d - low_d) / 2;
        let half = (high_d - centre)
            .max(centre - low_d)
            .unsigned_abs()
            .saturating_add(DRIFT_MARGIN);
        (centre, params.band_width.max(half))
    } else {
        (0i64, params.band_width.max(c_margin))
    };
    let c_band = centre
        .unsigned_abs()
        .saturating_add(band)
        .max(params.band_width)
        .max(c_margin);
    let mut narrow = FIRST_EXTENSION;
    while narrow <= c_margin {
        narrow = narrow.saturating_mul(4);
    }
    narrow = narrow.min(params.query_len);

    let first_q = u64::from(anchors[0].query);
    let last_q_end = u64::from(anchors[anchors.len() - 1].query).saturating_add(params.a);
    let qi = frag.alignment.query_interval;
    let max_ext = first_q
        .saturating_sub(qi.start)
        .max(qi.end.saturating_sub(last_q_end));
    let threshold = max_ext.saturating_add(c_band);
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

/// Verifies after aligning a group representative `rep` whether:
/// 1. `post_verified_trimmed`: every flank-trimmed projection from `rep` is 100% mathematically
///    guaranteed to match independent alignment bit-for-bit, and
/// 2. `no_walks`: `rep` (and every follower with identical core) provably executes zero dense walks.
pub(super) fn verify_trimmed_projection(
    plan: &DedupPlan,
    rep: &WindowRef,
    rep_packed: &PackedSequence,
    fragments: &[Fragment],
    align_work: &AlignWork,
    limited: Option<&Limited>,
    need_trimmed_check: bool,
) -> Result<(bool, bool), ScreenError> {
    let params = &plan.params;
    let kmer_set = plan.kmer_set.as_ref();
    type HitStats = (usize, u64, u64, Option<Vec<Anchor>>);
    let mut cached_stats: Option<HitStats> = None;
    let load_hit_stats = |ks: &BatchKmerSet| -> Result<HitStats, ScreenError> {
        let mut hit_buf = Vec::new();
        let abs_lo = rep.range_start + rep.hit_lo as u64;
        let abs_hi = rep.range_start + rep.hit_hi as u64;
        rep_packed.read(rep.contig as usize, abs_lo..abs_hi, &mut hit_buf)?;
        Ok(ks.hit_slice_stats(&hit_buf, rep.hit_lo, rep.window_len()))
    };

    // Determine whether dense walks are guaranteed absent (`query.low == None` and
    // `dense_above == None`).
    let no_walks = if !params.allow_trim_and_empty || params.low_complexity_walks {
        false
    } else if let Some(ks) = kmer_set {
        let hit_span = rep.hit_hi.saturating_sub(rep.hit_lo);
        let bound = (hit_span / params.stride as usize + 1).saturating_mul(ks.max_occurrences);
        if anchor_bytes(bound, params.min_anchors) <= CHAINING_BYTES {
            true
        } else {
            let stats = match &cached_stats {
                Some(stats) => stats,
                None => cached_stats.insert(load_hit_stats(ks)?),
            };
            anchor_bytes(stats.0, params.min_anchors) <= CHAINING_BYTES
        }
    } else {
        false
    };

    if !need_trimmed_check {
        return Ok((false, no_walks));
    }
    if !params.allow_trim_and_empty || align_work.widenings > 0 || limited.is_some() {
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
        return Ok((true, no_walks));
    }

    // Case 4B: Post-alignment tight proof when `core_margin < m_static`.
    if !no_walks || params.core_margin <= params.max_silent_acgt_run {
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
            >= PARALLEL_CHAINS_FROM
    {
        return Ok((false, no_walks));
    }
    let Some(ks) = kmer_set else {
        return Ok((false, no_walks));
    };
    let stats = match &cached_stats {
        Some(stats) => stats,
        None => cached_stats.insert(load_hit_stats(ks)?),
    };
    let &(_, q_hit_lo, q_hit_hi, ref unique_anchors) = stats;
    if q_hit_lo >= q_hit_hi {
        return Ok((false, no_walks));
    }

    // Tight single-chain proof: exact chain boundaries and drift when all strided anchors have
    // unique query occurrences on one strand and form a single positive-gain unsplit chain.
    if align_work.chains == 1
        && align_work.redundant_chains == 0
        && params.min_chain_identity <= 0.0
        && let Some(anchors) = unique_anchors.as_deref()
        && anchors.len() as u64 == align_work.anchors
        && let Some(needed) = single_chain_needed_margin(params, anchors, &fragments[0])
        && params.core_margin >= needed
    {
        return Ok((true, no_walks));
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
    },
}

type CoreBucketKey = (usize, bool, bool, u8, u64);

/// Builds a batch-wide zero-loss per-window deduplication plan across all candidates (including
/// multi-window and multi-contig candidates), with empty-window skipping and flank-isolated core
/// projection.
pub(super) fn build_dedup_plan(
    located: &[LocatedCandidate],
    query: &PreparedQuery,
    config: &AlignStageConfig,
    low_complexity_walks: bool,
    enabled: bool,
    control: SearchControl<'_>,
) -> Result<DedupPlan, ScreenError> {
    build_dedup_plan_with_cap(
        located,
        query,
        config,
        low_complexity_walks,
        enabled,
        MAX_DEDUP_REP_BYTES,
        control,
    )
}

/// As `build_dedup_plan`, capping retained representative core bases at `max_rep_bytes`.
pub(super) fn build_dedup_plan_with_cap(
    located: &[LocatedCandidate],
    query: &PreparedQuery,
    config: &AlignStageConfig,
    low_complexity_walks: bool,
    enabled: bool,
    max_rep_bytes: usize,
    control: SearchControl<'_>,
) -> Result<DedupPlan, ScreenError> {
    let direct_all = |params: DedupParams| DedupPlan {
        groups: Vec::new(),
        direct_candidates: vec![true; located.len()],
        candidate_windows: Vec::new(),
        params,
        kmer_set: None,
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

    let kmer_set = BatchKmerSet::build(query, config, low_complexity_walks);
    let params = DedupParams::new(query, config, low_complexity_walks, kmer_set.as_ref());

    // Pass 1: read each eligible window once using one reused scratch buffer per worker thread,
    // detect zero-hit empty windows, trim isolated silent flanks, and hash canonical cores.
    let scanned: Vec<Result<WindowScan, ScreenError>> = eligible_tasks
        .par_iter()
        .map_init(Vec::<u8>::new, |scratch, &(win_ref, can_skip_empty)| {
            scan_window(
                &located[win_ref.cand_index],
                win_ref,
                can_skip_empty,
                kmer_set.as_ref(),
                &params,
                scratch,
                control,
            )
        })
        .collect();

    let mut parsed: Vec<WindowScan> = Vec::with_capacity(scanned.len());
    let mut freq: HashMap<CoreBucketKey, usize> = HashMap::new();
    for item in scanned {
        let item = item?;
        if let WindowScan::HasHits {
            win_ref,
            eff_cut_left,
            eff_cut_right,
            stride_phase,
            core_hash,
        } = &item
        {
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
    }
    let mut buckets: HashMap<CoreBucketKey, Vec<usize>> = HashMap::new();
    let mut rep_bases: HashMap<usize, Vec<u8>> = HashMap::new();
    let mut pending_groups: Vec<PendingGroup> = Vec::new();
    let mut retained_rep_bytes = 0usize;
    let mut cand_buf: Vec<u8> = Vec::new();

    for item in parsed {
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
            } => {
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
                control.check()?;
                cand_buf.clear();
                let abs_lo = win_ref.range_start + win_ref.core_lo as u64;
                let abs_hi = win_ref.range_start + win_ref.core_hi as u64;
                located[win_ref.cand_index].packed.read(
                    win_ref.contig as usize,
                    abs_lo..abs_hi,
                    &mut cand_buf,
                )?;
                let matched = buckets.get(&bucket_key).and_then(|gids| {
                    gids.iter().copied().find(|&gid| {
                        rep_bases
                            .get(&gid)
                            .is_some_and(|bases| bases.as_slice() == cand_buf.as_slice())
                    })
                });
                if let Some(gid) = matched {
                    pending_groups[gid].members.push(win_ref);
                } else if retained_rep_bytes.saturating_add(cand_buf.len()) <= max_rep_bytes {
                    let gid = pending_groups.len();
                    retained_rep_bytes = retained_rep_bytes.saturating_add(cand_buf.len());
                    buckets.entry(bucket_key).or_default().push(gid);
                    rep_bases.insert(gid, cand_buf.clone());
                    pending_groups.push(PendingGroup {
                        members: vec![win_ref],
                    });
                }
            }
        }
    }
    drop(rep_bases);

    // Finalize groups with >= 2 members and pick the optimal representative per group:
    // - without low-complexity walks: shortest full window (fastest Stage-3 scan/chaining)
    // - with low-complexity walks: longest full window (guarantees `L_F <= L_R` for walk limits)
    // breaking ties in favor of single-window candidates.
    let is_single_window = |cand_index: usize| {
        let windows = &located[cand_index].located.alignment_windows;
        windows.len() == 1 && windows[0].ranges.len() == 1
    };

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
        let rep = pending.members.swap_remove(best_pos);
        // Preserve original member order after removing `rep`.
        pending
            .members
            .sort_unstable_by_key(|w| (w.cand_index, w.contig_slot, w.range_slot));
        let followers = pending.members;
        let any_trimmed =
            rep.is_trimmed_or_masked() || followers.iter().any(WindowRef::is_trimmed_or_masked);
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
        });
    }

    let direct_candidates: Vec<bool> = (0..located.len())
        .map(|i| !candidate_eligible[i] || !has_non_unique[i])
        .collect();
    for (i, &is_direct) in direct_candidates.iter().enumerate() {
        if is_direct {
            candidate_windows[i].clear();
        }
    }

    Ok(DedupPlan {
        groups,
        direct_candidates,
        candidate_windows,
        params,
        kmer_set,
    })
}

/// Scans one window in Pass 1: reads its bases into `scratch`, detects empty zero-hit windows,
/// computes flank-isolated canonical core coordinates, and hashes the core slice.
fn scan_window(
    candidate: &LocatedCandidate,
    mut win_ref: WindowRef,
    can_skip_empty: bool,
    kmer_set: Option<&BatchKmerSet>,
    params: &DedupParams,
    scratch: &mut Vec<u8>,
    control: SearchControl<'_>,
) -> Result<WindowScan, ScreenError> {
    control.check()?;
    scratch.clear();
    candidate
        .packed
        .read(win_ref.contig as usize, win_ref.range(), scratch)?;
    let len = scratch.len();

    let (eff_cut_left, eff_cut_right, stride_phase) = if let Some(ks) = kmer_set {
        match ks.find_hit_bounds(scratch) {
            None if can_skip_empty => {
                return Ok(WindowScan::Empty { win_ref });
            }
            None => {
                // Contig exceeds `max_prepared_bytes`, so keep it in the normal path to preserve
                // exact limit-raising / `limited_entries` semantics.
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
                let core_margin = usize::try_from(params.core_margin).unwrap_or(usize::MAX);
                let edge_reach = usize::try_from(params.edge_reach).unwrap_or(usize::MAX);
                // When low-complexity walks are active, an ungapped walk can extend up to
                // `query_len - a < core_margin` bases outside `[hit_lo..hit_hi]`, so masking a
                // cut edge requires `core_lo >= edge_reach` (`hit_lo >= core_margin + edge_reach`)
                // and symmetrically `len - core_hi >= edge_reach` on the right.
                let cut_margin = if params.low_complexity_walks {
                    core_margin.saturating_add(edge_reach)
                } else {
                    core_margin.max(edge_reach)
                };
                let right_flank = len - hit_hi;
                let trim_left =
                    hit_lo >= core_margin && (!win_ref.cut_left || hit_lo >= cut_margin);
                let trim_right =
                    right_flank >= core_margin && (!win_ref.cut_right || right_flank >= cut_margin);
                win_ref.core_lo = if trim_left { hit_lo - core_margin } else { 0 };
                win_ref.core_hi = if trim_right {
                    hit_hi + core_margin
                } else {
                    len
                };
                let eff_cut_left = if trim_left { false } else { win_ref.cut_left };
                let eff_cut_right = if trim_right { false } else { win_ref.cut_right };
                win_ref.eff_cut_left = eff_cut_left;
                win_ref.eff_cut_right = eff_cut_right;
                let stride_phase = (win_ref.core_lo % params.stride as usize) as u8;
                (eff_cut_left, eff_cut_right, stride_phase)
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

    let core = &scratch[win_ref.core_lo..win_ref.core_hi];
    let mut hasher = rustc_hash::FxHasher::default();
    core.hash(&mut hasher);
    eff_cut_left.hash(&mut hasher);
    eff_cut_right.hash(&mut hasher);
    stride_phase.hash(&mut hasher);

    Ok(WindowScan::HasHits {
        win_ref,
        eff_cut_left,
        eff_cut_right,
        stride_phase,
        core_hash: hasher.finish(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::seeds::reverse_complement;
    use crate::test_support::{random_bases, rng};

    #[test]
    fn batch_kmer_set_hit_bounds_match_full_scan() {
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
                let ks = BatchKmerSet::build(&query, &config, low_complexity_walks).unwrap();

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
                    let got = ks.find_hit_bounds(window);
                    let mut exp_lo = usize::MAX;
                    let mut exp_hi = 0usize;
                    kmers(window, a, |kmer| {
                        if ks.contains(kmer.canonical()) {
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
    fn batch_kmer_set_disables_trim_on_periodic_or_circular_query() {
        let config = AlignStageConfig::default();
        let periodic = b"ACGT".repeat(40);
        let pq_periodic = PreparedQuery::new_for_walks(&periodic, false, &config, false).unwrap();
        assert!(BatchKmerSet::build(&pq_periodic, &config, false).is_none());

        let normal = random_bases(&mut rng(0xc1cc), 500);
        let pq_circular = PreparedQuery::new_for_walks(&normal, true, &config, false).unwrap();
        assert!(BatchKmerSet::build(&pq_circular, &config, false).is_none());
    }

    #[test]
    fn prepared_bytes_upper_respects_vec_min_capacity() {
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
}
