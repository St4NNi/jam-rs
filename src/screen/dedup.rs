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

/// Metadata of an eligible single-contig, single-window candidate for exact lossless dedup.
struct SingleWindowKey {
    contig: u32,
    range: Range<u64>,
    cut_left: bool,
    cut_right: bool,
    hash: u64,
    bases: Vec<u8>,
}

/// Groups single-contig, single-window candidates whose window bases and contig-edge cut flags
/// match byte-for-byte. When `enabled` is false or there is at most one candidate, each candidate
/// becomes a singleton group.
pub(super) fn build_dedup_groups(
    located: &[LocatedCandidate],
    enabled: bool,
    control: SearchControl<'_>,
) -> Result<Vec<DedupGroup>, ScreenError> {
    if !enabled || located.len() <= 1 {
        return Ok((0..located.len())
            .map(|index| DedupGroup {
                rep_index: index,
                rep_window: None,
                members: Vec::new(),
            })
            .collect());
    }
    let keys: Vec<Result<Option<SingleWindowKey>, ScreenError>> = located
        .par_iter()
        .map(|candidate| single_window_key(candidate, control))
        .collect();
    let mut buckets: HashMap<(usize, bool, bool, u64), Vec<usize>> = HashMap::new();
    let mut groups: Vec<DedupGroup> = Vec::new();
    let mut rep_bases: Vec<Option<Vec<u8>>> = Vec::new();
    for (index, key) in keys.into_iter().enumerate() {
        let Some(key) = key? else {
            groups.push(DedupGroup {
                rep_index: index,
                rep_window: None,
                members: Vec::new(),
            });
            rep_bases.push(None);
            continue;
        };
        let bucket_key = (key.bases.len(), key.cut_left, key.cut_right, key.hash);
        let matched_group = buckets.get(&bucket_key).and_then(|group_ids| {
            group_ids.iter().copied().find(|&gid| {
                rep_bases[gid]
                    .as_deref()
                    .is_some_and(|bases| bases == key.bases.as_slice())
            })
        });
        if let Some(gid) = matched_group {
            groups[gid].members.push(DedupMember {
                index,
                contig: key.contig,
                start: key.range.start,
            });
        } else {
            let gid = groups.len();
            buckets.entry(bucket_key).or_default().push(gid);
            groups.push(DedupGroup {
                rep_index: index,
                rep_window: Some((key.contig, key.range)),
                members: Vec::new(),
            });
            rep_bases.push(Some(key.bases));
        }
    }
    Ok(groups)
}

/// Extracts the exact single-window dedup key for a located candidate, or `None` if it has
/// multiple contigs or multiple windows.
fn single_window_key(
    candidate: &LocatedCandidate,
    control: SearchControl<'_>,
) -> Result<Option<SingleWindowKey>, ScreenError> {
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
    let mut bases = Vec::with_capacity((range.end - range.start) as usize);
    candidate
        .packed
        .read(contig_windows.contig as usize, range.clone(), &mut bases)?;
    let mut hasher = rustc_hash::FxHasher::default();
    bases.hash(&mut hasher);
    cut_left.hash(&mut hasher);
    cut_right.hash(&mut hasher);
    Ok(Some(SingleWindowKey {
        contig: contig_windows.contig,
        range: range.clone(),
        cut_left,
        cut_right,
        hash: hasher.finish(),
        bases,
    }))
}
