//! Process-wide retry memory admission and exact lossless single-window deduplication helpers
//! for `jam screen`.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::ScreenError;
use crate::index::PackedSequence;
use crate::search::{LocatedEntry, SearchControl, Stopped};
use crate::storage::lock;
use rayon::prelude::*;
use std::collections::HashMap;
use std::hash::{Hash, Hasher};
use std::ops::Range;
use std::sync::{Condvar, Mutex};
use std::time::{Duration, Instant};

/// Poll interval while waiting on `MemoryAdmission` so cancellation flags wake waiters promptly.
const ADMISSION_POLL: Duration = Duration::from_millis(20);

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

/// One follower in a deduplication group whose single window matches the representative byte for
/// byte (including contig-edge cut flags).
pub(super) struct DedupMember {
    pub index: usize,
    pub contig: u32,
    pub start: u64,
}

/// One representative candidate plus any exact-match followers in the same batch.
pub(super) struct DedupGroup {
    pub rep_index: usize,
    pub rep_window: Option<(u32, Range<u64>)>,
    pub members: Vec<DedupMember>,
}

/// Maximum bytes of unique representative window bases retained while grouping exact duplicates.
/// Once reached, additional non-matching windows fall back to singleton groups.
const MAX_DEDUP_REP_BYTES: usize = 32 << 20;

/// Metadata of an eligible single-contig, single-window candidate for exact lossless dedup
/// (without holding window bases across all candidates simultaneously).
struct SingleWindowMeta {
    contig: u32,
    range: Range<u64>,
    cut_left: bool,
    cut_right: bool,
    len: usize,
    hash: u64,
}

type BucketKey = (usize, bool, bool, u64);

/// Groups single-contig, single-window candidates whose window bases and contig-edge cut flags
/// match byte-for-byte. When `enabled` is false or there is at most one candidate, each candidate
/// becomes a singleton group.
pub(super) fn build_dedup_groups(
    located: &[LocatedCandidate],
    enabled: bool,
    control: SearchControl<'_>,
) -> Result<Vec<DedupGroup>, ScreenError> {
    build_dedup_groups_with_cap(located, enabled, MAX_DEDUP_REP_BYTES, control)
}

/// As `build_dedup_groups`, capping cached representative window bases at `max_rep_bytes`.
pub(super) fn build_dedup_groups_with_cap(
    located: &[LocatedCandidate],
    enabled: bool,
    max_rep_bytes: usize,
    control: SearchControl<'_>,
) -> Result<Vec<DedupGroup>, ScreenError> {
    if !enabled || located.len() <= 1 || max_rep_bytes == 0 {
        return Ok((0..located.len())
            .map(|index| DedupGroup {
                rep_index: index,
                rep_window: None,
                members: Vec::new(),
            })
            .collect());
    }
    // Pass 1: hash each single-window candidate using one reused scratch buffer per worker thread,
    // without retaining candidate bases in memory.
    let metas: Vec<Result<Option<SingleWindowMeta>, ScreenError>> = located
        .par_iter()
        .map_init(Vec::<u8>::new, |scratch, candidate| {
            single_window_meta(candidate, scratch, control)
        })
        .collect();
    let mut parsed: Vec<Option<SingleWindowMeta>> = Vec::with_capacity(metas.len());
    let mut freq: HashMap<BucketKey, usize> = HashMap::new();
    for meta in metas {
        let meta = meta?;
        if let Some(m) = &meta {
            *freq
                .entry((m.len, m.cut_left, m.cut_right, m.hash))
                .or_default() += 1;
        }
        parsed.push(meta);
    }

    // Pass 2: only buckets with >= 2 candidates re-read bases to verify byte-for-byte equality;
    // bases are retained at most once per unique representative up to `max_rep_bytes`.
    let mut buckets: HashMap<BucketKey, Vec<usize>> = HashMap::new();
    let mut rep_bases: HashMap<usize, Vec<u8>> = HashMap::new();
    let mut retained_rep_bytes: usize = 0;
    let mut cand_buf: Vec<u8> = Vec::new();
    let mut groups: Vec<DedupGroup> = Vec::with_capacity(located.len());

    for (index, meta) in parsed.into_iter().enumerate() {
        let Some(meta) = meta else {
            groups.push(DedupGroup {
                rep_index: index,
                rep_window: None,
                members: Vec::new(),
            });
            continue;
        };
        let bucket_key = (meta.len, meta.cut_left, meta.cut_right, meta.hash);
        if freq.get(&bucket_key).copied().unwrap_or(0) <= 1 || meta.len > max_rep_bytes {
            groups.push(DedupGroup {
                rep_index: index,
                rep_window: None,
                members: Vec::new(),
            });
            continue;
        }
        control.check()?;
        cand_buf.clear();
        located[index]
            .packed
            .read(meta.contig as usize, meta.range.clone(), &mut cand_buf)?;
        let matched_group = buckets.get(&bucket_key).and_then(|group_ids| {
            group_ids.iter().copied().find(|&gid| {
                rep_bases
                    .get(&gid)
                    .is_some_and(|bases| bases.as_slice() == cand_buf.as_slice())
            })
        });
        if let Some(gid) = matched_group {
            groups[gid].members.push(DedupMember {
                index,
                contig: meta.contig,
                start: meta.range.start,
            });
        } else if retained_rep_bytes.saturating_add(cand_buf.len()) <= max_rep_bytes {
            let gid = groups.len();
            retained_rep_bytes = retained_rep_bytes.saturating_add(cand_buf.len());
            buckets.entry(bucket_key).or_default().push(gid);
            rep_bases.insert(gid, cand_buf.clone());
            groups.push(DedupGroup {
                rep_index: index,
                rep_window: Some((meta.contig, meta.range)),
                members: Vec::new(),
            });
        } else {
            // Over representative cache cap: fall back to a singleton group with zero loss.
            groups.push(DedupGroup {
                rep_index: index,
                rep_window: None,
                members: Vec::new(),
            });
        }
    }
    Ok(groups)
}

/// Extracts and hashes the exact single-window dedup metadata for a located candidate using
/// `scratch`, or `None` if it has multiple contigs or multiple windows.
fn single_window_meta(
    candidate: &LocatedCandidate,
    scratch: &mut Vec<u8>,
    control: SearchControl<'_>,
) -> Result<Option<SingleWindowMeta>, ScreenError> {
    control.check()?;
    let [contig_windows] = candidate.located.alignment_windows.as_slice() else {
        return Ok(None);
    };
    let [range] = contig_windows.ranges.as_slice() else {
        return Ok(None);
    };
    let contig_range = candidate
        .packed
        .contig_range(contig_windows.contig as usize)?;
    let contig_len = contig_range.end - contig_range.start;
    let cut_left = range.start > 0;
    let cut_right = range.end < contig_len;
    scratch.clear();
    candidate
        .packed
        .read(contig_windows.contig as usize, range.clone(), scratch)?;
    let mut hasher = rustc_hash::FxHasher::default();
    scratch.as_slice().hash(&mut hasher);
    cut_left.hash(&mut hasher);
    cut_right.hash(&mut hasher);
    Ok(Some(SingleWindowMeta {
        contig: contig_windows.contig,
        range: range.clone(),
        cut_left,
        cut_right,
        len: scratch.len(),
        hash: hasher.finish(),
    }))
}
