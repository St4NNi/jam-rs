//! Routes contigs of multi-contig samples into slot packs of shared contigs: FracMinHash samples
//! of canonical k-mers per contig, external sorts of postings and weighted votes, leader groups.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

// Routing only proposes groups. A pack keeps its contigs only once its encode stores fewer
// bytes than they do, and every slot is rebuilt and compared while it is encoded.

use super::{AtPath, IndexError};
use crate::seeds::base_code;
use crate::storage::lock;
use rayon::prelude::*;
use std::cmp::Reverse;
use std::collections::BinaryHeap;
use std::io::{BufWriter, Read, Write};
use std::ops::Range;
use std::path::{Path, PathBuf};
use std::sync::Mutex;

/// Contigs shorter than this stay in their sample: the delta coder keeps shorter novel stretches
/// as literals, so they would share no reference.
pub(crate) const MIN_CONTIG: u64 = 256;
/// Contigs longer than this stay in their sample, so a pack holds many of them.
pub(crate) const MAX_CONTIG: u64 = 4_000_000;
/// Bases of one key, a canonical 21-mer: keeps chance collisions negligible while raising 95%
/// ANI containment recall on 300-600 bp metagenome contigs.
const KEY_BASES: u32 = 21;
/// Mixed values below this, one in 128, are the FracMinHash keys of a contig.
const KEY_LIMIT: u64 = 1 << 57;
/// Window of consecutive k-mers whose minimum bridges dry gaps with no key below `KEY_LIMIT`,
/// ensuring any clean contig >= 256 bp shares a key with every longer contig containing it.
const DRY_WINDOW: usize = 224;
/// Contigs shorter than this keep three keys at least, longer ones eight, topped up with their
/// smallest values past `KEY_LIMIT` when a contig is shorter than `DRY_WINDOW` due to N runs.
const SHORT_CONTIG: u64 = 1_024;
const SHORT_FLOOR: usize = 3;
const LONG_FLOOR: usize = 8;
/// Bytes of postings or votes sorted in memory across all buckets before spilling to disk.
const RUN_BYTES: usize = 256 << 20;
/// Fixed hash buckets for parallel posting merge, voting, and election; deterministic across
/// thread counts.
const BUCKETS: usize = 64;
/// Postings a thread gathers per bucket before handing them to the shared bucket run.
const LOCAL_RECORDS: usize = 2_048;
/// Minimum run length for LSD radix sort of `[u64; 2]` records.
const RADIX_MIN: usize = 512;
/// 2-way sets in each worker's vote pre-aggregator (`8_192 * 2 * 16 B = 256 KiB` L2-resident).
const VOTE_SETS: usize = 8_192;
const VOTE_SHIFT: u32 = 64 - 13;
/// Telemetry threshold for hot keys; keys past this are partitioned into strata instead of
/// dropped so abundant gut species and mobile elements still co-pack.
const HOT_OWNERS: usize = 4_096;
/// Owners kept per key at most to bound single-key memory while covering ubiquitous species.
const MAX_KEY_OWNERS: usize = 262_144;
/// Strata at most that a hot key partitions its followers across.
const MAX_STRATA: usize = 32;
/// Weight of each vote of a key of two owners; keys of more owners or copies weigh less.
const FULL_WEIGHT: u64 = 1 << 16;
/// Weight that a leader needs: one conserved single-copy key of `PACK_SLOTS` owners still leads.
const MIN_SUPPORT: u64 = weight(PACK_SLOTS, 1);
/// Bit layout of a vote record's second word: 24-bit shared-key count above 40-bit IDF weight.
const COUNT_SHIFT: u32 = 40;
const WEIGHT_MASK: u64 = (1u64 << COUNT_SHIFT) - 1;
const KEY_MAX: u64 = (1u64 << (64 - COUNT_SHIFT)) - 1;
/// Runs that one merge reads at once at most, each through a 64 KiB buffer and a descriptor:
/// more runs merge in groups into longer runs first.
const MERGE_RUNS: usize = 64;
/// Steps at most from a follower up its chain of leaders.
const MAX_HOPS: usize = 16;
/// Slots and bases of one slot pack at most; bounded packs keep directories small and builds parallel.
pub(crate) const PACK_SLOTS: usize = 8_192;
pub(crate) const PACK_BASES: u64 = 16_000_000;
/// The caps of every slot pack of a build.
pub(crate) const PACK_CAPS: PackCaps = PackCaps {
    slots: PACK_SLOTS,
    bases: PACK_BASES,
};

/// A contig of a routed sample: the sample, by its place among them, in the upper 32 bits and the
/// contig in the lower ones. Its order breaks every tie.
pub(crate) type Owner = u64;

/// The owner of `contig` of `sample`.
pub(crate) fn owner(sample: usize, contig: usize) -> Owner {
    (sample as u64) << 32 | contig as u64
}

/// The sample and contig of an owner.
pub(crate) fn parts(owner: Owner) -> (usize, usize) {
    (
        (owner >> 32) as usize,
        (owner & u64::from(u32::MAX)) as usize,
    )
}

/// A visitor of the contigs of a sample: their place and ASCII bases.
pub(crate) type ContigVisit<'a> = dyn FnMut(usize, &[u8]) -> Result<(), IndexError> + 'a;
/// Feeds clean 2-bit packed slices of one contig into a `ContigHasher`.
pub(crate) type PackedFeed<'a> = dyn FnMut(&mut ContigHasher<'_>) -> Result<(), IndexError> + 'a;
/// A visitor of one contig's place, length, and optional 2-bit feeder.
pub(crate) type PackedVisit<'a> =
    dyn FnMut(usize, u64, &mut PackedFeed<'_>) -> Result<(), IndexError> + 'a;

/// The contigs and bases of a sample.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub(crate) struct Extent {
    pub contigs: u64,
    pub bases: u64,
}

/// The samples to route, read one contig at a time.
pub(crate) trait Samples: Sync {
    fn count(&self) -> usize;
    /// The contigs and bases of `sample`, without reading its bases.
    fn extent(&self, sample: usize) -> Result<Extent, IndexError>;
    /// Calls `visit(contig, bases)` for every contig of `sample` in order, bases as ASCII.
    fn with_contigs(&self, sample: usize, visit: &mut ContigVisit<'_>) -> Result<(), IndexError>;
    /// Streams raw 2-bit frames of `sample` into `visit` when available; returns `Ok(false)` to
    /// fall back to `with_contigs`.
    fn with_packed(&self, sample: usize, visit: &mut PackedVisit<'_>) -> Result<bool, IndexError> {
        let _ = (sample, visit);
        Ok(false)
    }
}

/// Slots and bases of one slot pack at most.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) struct PackCaps {
    pub slots: usize,
    pub bases: u64,
}

/// Exact counts of one routing, to log and to test.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub(crate) struct RouteCounts {
    /// Units routed apart, each of whole samples with contig numbers of 32 bits.
    pub units: u64,
    pub contigs: u64,
    /// Keys of the routed contigs, and keys of more than `HOT_OWNERS` owners.
    pub postings: u64,
    pub hot_keys: u64,
    /// Votes cast, and contigs whose best leader lacked `MIN_SUPPORT`.
    pub votes: u64,
    pub weak: u64,
    /// Contigs that follow a leader, and those left alone as their chain was too long.
    pub followers: u64,
    pub deep: u64,
    /// Groups formed, and links between them from second-best leaders.
    pub groups: u64,
    pub links: u64,
}

/// Groups of related contigs in packing order, each led by its longest member, with the bases
/// of every contig and sample.
pub(crate) struct Routes {
    /// Members of all groups in order, each group's leader first.
    members: Vec<Owner>,
    /// Where each group starts in `members`, then where the last ends.
    bounds: Vec<usize>,
    /// The place of the first contig of each sample among all contigs, then their count.
    starts: Vec<u64>,
    /// Bases of every contig by its place among all contigs, at most `u32::MAX`.
    lengths: Vec<u32>,
    /// Bases of every sample.
    pub bases: Vec<u64>,
    pub counts: RouteCounts,
}

impl Routes {
    /// The groups in packing order, each led by its leader.
    pub(crate) fn groups(&self) -> impl Iterator<Item = &[Owner]> {
        (self.bounds.windows(2)).map(|bound| &self.members[bound[0]..bound[1]])
    }

    /// Bases of the contig of `owner`.
    pub(crate) fn length(&self, owner: Owner) -> u64 {
        let (sample, contig) = parts(owner);
        u64::from(self.lengths[(self.starts[sample] + contig as u64) as usize])
    }

    /// Contigs of `sample`.
    pub(crate) fn contigs(&self, sample: usize) -> u64 {
        self.starts[sample + 1] - self.starts[sample]
    }

    /// Takes the contigs of the samples that `dropped` marks out of their groups, and drops the
    /// groups left with one contig; the next member leads a group whose leader left.
    pub(crate) fn drop_samples(&mut self, dropped: &[bool]) {
        let mut bounds = vec![0];
        let mut kept = 0;
        for group in 0..self.bounds.len() - 1 {
            let start = kept;
            for at in self.bounds[group]..self.bounds[group + 1] {
                let owner = self.members[at];
                if !dropped[parts(owner).0] {
                    self.members[kept] = owner;
                    kept += 1;
                }
            }
            match kept - start {
                0 | 1 => kept = start,
                _ => bounds.push(kept),
            }
        }
        self.members.truncate(kept);
        self.bounds = bounds;
    }
}

/// Routes the contigs of `samples`, with sorted runs in temporary directories below `scratch`
/// that are gone when this returns. Contigs that share keys with a longer contig vote for it as
/// their leader, weighted by how specific each key is; each follows its best leader, flattened.
pub(crate) fn route(samples: &impl Samples, scratch: &Path) -> Result<Routes, IndexError> {
    route_units(samples, scratch, u64::from(u32::MAX))
}

/// As `route`, in units of consecutive whole samples of at most `unit` contigs, or one sample:
/// each unit numbers its contigs in 32 bits and routes on its own.
fn route_units(samples: &impl Samples, scratch: &Path, unit: u64) -> Result<Routes, IndexError> {
    let extents = (0..samples.count())
        .into_par_iter()
        .map(|sample| samples.extent(sample))
        .collect::<Result<Vec<_>, IndexError>>()?;
    let mut starts = Vec::with_capacity(extents.len() + 1);
    starts.push(0);
    for extent in &extents {
        starts.push(starts[starts.len() - 1] + extent.contigs);
    }
    let bases: Vec<u64> = extents.iter().map(|extent| extent.bases).collect();
    let k = KEY_BASES;
    let mut routes = Routes {
        members: Vec::new(),
        bounds: vec![0],
        lengths: Vec::with_capacity(starts[extents.len()] as usize),
        starts,
        bases,
        counts: RouteCounts::default(),
    };
    let mut first = 0;
    while first < extents.len() {
        let mut end = first + 1;
        while end < extents.len() && routes.starts[end + 1] - routes.starts[first] <= unit {
            end += 1;
        }
        if routes.starts[end] - routes.starts[first] > u64::from(u32::MAX) {
            return Err(IndexError::Input(
                "a sample has too many contigs to route".into(),
            ));
        }
        route_unit(samples, (first..end, &extents), k, scratch, &mut routes)?;
        first = end;
    }
    Ok(routes)
}

/// Routes the samples of `unit` with keys of `k` bases, and adds their groups and contig
/// lengths to `routes`.
fn route_unit(
    samples: &impl Samples,
    (unit, extents): (Range<usize>, &[Extent]),
    k: u32,
    scratch: &Path,
    routes: &mut Routes,
) -> Result<(), IndexError> {
    let directory = tempfile::Builder::new()
        .prefix("jam-route")
        .tempdir_in(scratch)
        .at(scratch)?;
    let base = routes.starts[unit.start];
    let starts: Vec<u64> = (routes.starts[unit.start..=unit.end].iter())
        .map(|&start| start - base)
        .collect();
    let limit = (RUN_BYTES / 16 / BUCKETS).max(1_024);
    let key_buckets: Vec<Mutex<Runs>> = (0..BUCKETS)
        .map(|b| {
            Mutex::new(Runs::new(
                directory.path().join(format!("keys_{b}")),
                limit,
                false,
            ))
        })
        .collect();
    let sketched = (unit.clone(), &starts[..], &extents[unit.clone()]);
    let (postings, lengths) =
        sketch_samples(samples, sketched, k, key_buckets, &mut routes.counts)?;
    let length = |ordinal: u32| lengths[ordinal as usize];
    let vote_buckets: Vec<Mutex<Runs>> = (0..BUCKETS)
        .map(|b| {
            Mutex::new(Runs::new(
                directory.path().join(format!("votes_{b}")),
                limit,
                true,
            ))
        })
        .collect();
    let vote_counts = postings
        .into_par_iter()
        .map_init(
            || {
                (
                    VoteCache::new(),
                    std::array::from_fn::<Vec<[u64; 2]>, BUCKETS, _>(|_| Vec::new()),
                    Vec::new(),
                )
            },
            |(cache, local, sort_scratch), bucket| {
                vote_bucket(
                    bucket,
                    &starts,
                    &length,
                    &vote_buckets,
                    cache,
                    local,
                    sort_scratch,
                )
            },
        )
        .collect::<Result<Vec<_>, IndexError>>()?;
    for count in vote_counts {
        routes.counts.hot_keys += count.hot_keys;
        routes.counts.votes += count.votes;
    }
    let vote_runs: Vec<Runs> = vote_buckets
        .into_iter()
        .map(|m| m.into_inner().unwrap_or_else(|e| e.into_inner()))
        .collect();
    let elected = vote_runs
        .into_par_iter()
        .map(|bucket| {
            let mut local = RouteCounts::default();
            let pair = elect(bucket, &length, &mut local)?;
            Ok((pair, local))
        })
        .collect::<Result<Vec<_>, IndexError>>()?;
    let (mut leaders, mut links) = (Vec::new(), Vec::new());
    for ((part_leaders, part_links), local) in elected {
        leaders.extend(part_leaders);
        links.extend(part_links);
        routes.counts.followers += local.followers;
        routes.counts.weak += local.weak;
    }
    crate::radix::sort_u64(&mut leaders);
    crate::radix::sort_u64(&mut links);
    drop(directory);
    let (members, bounds) = flattened_groups(leaders, links, &length, &mut routes.counts);
    let offset = routes.members.len();
    routes.members.extend(members.into_iter().map(|ordinal| {
        let at = starts.partition_point(|&start| start <= u64::from(ordinal)) - 1;
        owner(unit.start + at, (u64::from(ordinal) - starts[at]) as usize)
    }));
    routes
        .bounds
        .extend(bounds[1..].iter().map(|&end| offset + end));
    routes.lengths.extend(lengths);
    routes.counts.units += 1;
    Ok(())
}

/// Packs the groups of `routes` into slot packs within `caps`, keeping dense groups
/// (`len >= 3`) separate from 2-contig pairs (`len == 2`). Inside each pack, all group leaders
/// come first (longest first) followed by all followers in group order.
#[cfg(test)]
pub(crate) fn pack_groups(routes: &Routes, caps: PackCaps) -> Vec<Vec<Owner>> {
    pack_group_lists(routes, caps)
        .into_iter()
        .map(|groups| order_pack(&groups, routes))
        .collect()
}

/// Groups the routes into tier-separated packs (dense `len >= 3`, then pairs `len == 2`)
/// within `caps`, preserving each pack's constituent groups for leader-first GC ordering.
pub(crate) fn pack_group_lists(routes: &Routes, caps: PackCaps) -> Vec<Vec<Vec<Owner>>> {
    let mut packs = Vec::new();
    for dense in [true, false] {
        let mut pending: Vec<Vec<Owner>> = Vec::new();
        let (mut slots, mut bases) = (0usize, 0u64);
        let mut close = |pending: &mut Vec<Vec<Owner>>, slots: &mut usize, bases: &mut u64| {
            if *slots > 1 {
                packs.push(std::mem::take(pending));
            }
            pending.clear();
            *slots = 0;
            *bases = 0;
        };
        for group in routes.groups() {
            if group.len() < 2 || (group.len() >= 3) != dense {
                continue;
            }
            let mut part = Vec::new();
            let mut part_bases = 0u64;
            let mut parts = Vec::new();
            for &member in group {
                let length = routes.length(member);
                if !part.is_empty()
                    && (part.len() == caps.slots || part_bases + length > caps.bases)
                {
                    parts.push((std::mem::take(&mut part), part_bases));
                    part_bases = 0;
                }
                part.push(member);
                part_bases += length;
            }
            parts.push((part, part_bases));
            for (part, part_bases) in parts {
                if part.len() < 2 {
                    continue;
                }
                if slots + part.len() > caps.slots || bases + part_bases > caps.bases {
                    close(&mut pending, &mut slots, &mut bases);
                }
                slots += part.len();
                bases += part_bases;
                pending.push(part);
            }
        }
        close(&mut pending, &mut slots, &mut bases);
    }
    packs
}

/// Emits all group leaders first (longest first, lowest owner on ties), followed by all
/// followers in group order so same-group followers stay adjacent for delta slices.
#[cfg(test)]
fn order_pack(groups: &[Vec<Owner>], routes: &Routes) -> Vec<Owner> {
    let total: usize = groups.iter().map(Vec::len).sum();
    let mut leaders: Vec<Owner> = groups.iter().map(|group| group[0]).collect();
    leaders.sort_unstable_by_key(|&owner| (Reverse(routes.length(owner)), owner));
    let mut pack = Vec::with_capacity(total);
    pack.extend(leaders);
    for group in groups {
        pack.extend_from_slice(&group[1..]);
    }
    pack
}

/// Bounded 2-way set-associative table summing repeated `(follower, leader)` votes via
/// `add_votes` before pushing to `vote_buckets`, with a bitset for sparse `drain`.
struct VoteCache {
    slots: Vec<[[u64; 2]; 2]>,
    dirty: [u64; VOTE_SETS / 64],
}

impl VoteCache {
    fn new() -> Self {
        Self {
            slots: vec![[[0, 0]; 2]; VOTE_SETS],
            dirty: [0; VOTE_SETS / 64],
        }
    }

    #[inline]
    fn push(
        &mut self,
        pair: u64,
        word: u64,
        local: &mut [Vec<[u64; 2]>; BUCKETS],
        buckets: &[Mutex<Runs>],
        scratch: &mut Vec<[u64; 2]>,
    ) -> Result<(), IndexError> {
        let set = (pair.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> VOTE_SHIFT) as usize;
        let ways = &mut self.slots[set];
        if ways[0][1] != 0 && ways[0][0] == pair {
            ways[0][1] = add_votes(ways[0][1], word);
            return Ok(());
        }
        if ways[1][1] != 0 && ways[1][0] == pair {
            ways[1][1] = add_votes(ways[1][1], word);
            ways.swap(0, 1);
            return Ok(());
        }
        if ways[0][1] == 0 {
            ways[0] = [pair, word];
            self.dirty[set >> 6] |= 1u64 << (set & 63);
            return Ok(());
        }
        if ways[1][1] == 0 {
            ways[1] = ways[0];
            ways[0] = [pair, word];
            return Ok(());
        }
        let evicted = ways[1];
        ways[1] = ways[0];
        ways[0] = [pair, word];
        push_vote(evicted, local, buckets, scratch)
    }

    fn drain(
        &mut self,
        local: &mut [Vec<[u64; 2]>; BUCKETS],
        buckets: &[Mutex<Runs>],
        scratch: &mut Vec<[u64; 2]>,
    ) -> Result<(), IndexError> {
        for (word_idx, bits) in self.dirty.iter_mut().enumerate() {
            let mut mask = std::mem::take(bits);
            while mask != 0 {
                let tz = mask.trailing_zeros() as usize;
                mask &= mask - 1;
                let ways = &mut self.slots[(word_idx << 6) | tz];
                for slot in ways.iter_mut() {
                    if slot[1] != 0 {
                        let record = *slot;
                        *slot = [0, 0];
                        push_vote(record, local, buckets, scratch)?;
                    }
                }
            }
        }
        Ok(())
    }
}

#[inline]
fn push_vote(
    record: [u64; 2],
    local: &mut [Vec<[u64; 2]>; BUCKETS],
    buckets: &[Mutex<Runs>],
    scratch: &mut Vec<[u64; 2]>,
) -> Result<(), IndexError> {
    let b = ((record[0] >> 32) as usize) & (BUCKETS - 1);
    local[b].push(record);
    if local[b].len() >= LOCAL_RECORDS {
        extend_unlocked(&buckets[b], &mut local[b], scratch)?;
    }
    Ok(())
}

/// Merges one posting bucket and pushes pre-aggregated votes into follower-partitioned buckets.
fn vote_bucket(
    postings: Runs,
    starts: &[u64],
    length: &(impl Fn(u32) -> u32 + Sync),
    vote_buckets: &[Mutex<Runs>],
    cache: &mut VoteCache,
    local: &mut [Vec<[u64; 2]>; BUCKETS],
    scratch: &mut Vec<[u64; 2]>,
) -> Result<RouteCounts, IndexError> {
    let mut counts = RouteCounts::default();
    let mut owners: Vec<u32> = Vec::with_capacity(HOT_OWNERS);
    let (mut current, mut count) = (None, 0usize);
    let mut emit = |owners: &[u32], count: usize| -> Result<(), IndexError> {
        let mut err = None;
        vote_each(
            (owners, count, starts),
            length,
            &mut counts,
            |pair, word| {
                if err.is_none()
                    && let Err(e) = cache.push(pair, word, local, vote_buckets, scratch)
                {
                    err = Some(e);
                }
            },
        );
        err.map_or(Ok(()), Err)
    };
    for posting in postings.merge()? {
        let [key, ordinal] = posting?;
        if current != Some(key) {
            emit(&owners, count)?;
            (current, count) = (Some(key), 0);
            owners.clear();
        }
        count += 1;
        if owners.len() < MAX_KEY_OWNERS {
            owners.push(ordinal as u32);
        }
    }
    emit(&owners, count)?;
    cache.drain(local, vote_buckets, scratch)?;
    for (b, buf) in local.iter_mut().enumerate() {
        if !buf.is_empty() {
            extend_unlocked(&vote_buckets[b], buf, scratch)?;
        }
    }
    Ok(counts)
}

/// Appends `records` into `shared`, sorting and writing any full run outside the mutex.
fn extend_unlocked(
    shared: &Mutex<Runs>,
    records: &mut Vec<[u64; 2]>,
    scratch: &mut Vec<[u64; 2]>,
) -> Result<(), IndexError> {
    let spilled = {
        let mut runs = lock(shared);
        runs.buffer.append(records);
        runs.take_full()
    };
    if let Some((path, buf, coalesce)) = spilled {
        let kept = write_run(&path, buf, coalesce, scratch)?;
        let mut runs = lock(shared);
        if let Some(remaining) = kept {
            runs.buffer.extend(remaining);
        } else {
            runs.files.push(path);
        }
    }
    Ok(())
}

/// Sketches every contig of the samples of `unit` in parallel into `BUCKETS` posting runs, each
/// numbered from its sample's place in `starts`, and gives these with the bases of every contig.
fn sketch_samples(
    samples: &impl Samples,
    (unit, starts, extents): (Range<usize>, &[u64], &[Extent]),
    k: u32,
    buckets: Vec<Mutex<Runs>>,
    counts: &mut RouteCounts,
) -> Result<(Vec<Runs>, Vec<u32>), IndexError> {
    let first = unit.start;
    let sketched = unit
        .into_par_iter()
        .map_init(
            || {
                (
                    std::array::from_fn::<Vec<[u64; 2]>, BUCKETS, _>(|_| Vec::new()),
                    Vec::new(),
                    KeyScratch::new(),
                    Vec::new(),
                )
            },
            |(local, keys, scratch, sort_scratch), sample| {
                let start = starts[sample - first];
                let (mut lengths, mut bases, mut count) = (Vec::new(), 0u64, 0u64);
                let used_packed = samples.with_packed(sample, &mut |contig, length, feed| {
                    lengths.push(u32::try_from(length).unwrap_or(u32::MAX));
                    bases += length;
                    if (MIN_CONTIG..=MAX_CONTIG).contains(&length) {
                        let floor = if length < SHORT_CONTIG {
                            SHORT_FLOOR
                        } else {
                            LONG_FLOOR
                        };
                        let mut hasher = ContigHasher::new(k, floor, keys, scratch);
                        feed(&mut hasher)?;
                        hasher.finish();
                        let ordinal = start + contig as u64;
                        for &key in keys.iter() {
                            let b = (key as usize) & (BUCKETS - 1);
                            local[b].push([key, ordinal]);
                            if local[b].len() >= LOCAL_RECORDS {
                                extend_unlocked(&buckets[b], &mut local[b], sort_scratch)?;
                            }
                        }
                        count += keys.len() as u64;
                    }
                    Ok(())
                })?;
                if !used_packed {
                    samples.with_contigs(sample, &mut |contig, sequence| {
                        lengths.push(u32::try_from(sequence.len()).unwrap_or(u32::MAX));
                        let length = sequence.len() as u64;
                        bases += length;
                        if (MIN_CONTIG..=MAX_CONTIG).contains(&length) {
                            let floor = if length < SHORT_CONTIG {
                                SHORT_FLOOR
                            } else {
                                LONG_FLOOR
                            };
                            fill_keys(sequence, k, floor, keys, scratch);
                            let ordinal = start + contig as u64;
                            for &key in keys.iter() {
                                let b = (key as usize) & (BUCKETS - 1);
                                local[b].push([key, ordinal]);
                                if local[b].len() >= LOCAL_RECORDS {
                                    extend_unlocked(&buckets[b], &mut local[b], sort_scratch)?;
                                }
                            }
                            count += keys.len() as u64;
                        }
                        Ok(())
                    })?;
                }
                for (b, buf) in local.iter_mut().enumerate() {
                    if !buf.is_empty() {
                        extend_unlocked(&buckets[b], buf, sort_scratch)?;
                    }
                }
                let extent = Extent {
                    contigs: lengths.len() as u64,
                    bases,
                };
                match extent == extents[sample - first] {
                    true => Ok((lengths, count)),
                    false => Err(IndexError::format("routed sample extent")),
                }
            },
        )
        .collect::<Result<Vec<_>, IndexError>>()?;
    let mut lengths = Vec::with_capacity(starts[starts.len() - 1] as usize);
    for (sample, count) in sketched {
        lengths.extend(sample);
        counts.postings += count;
    }
    counts.contigs += lengths.len() as u64;
    let postings = buckets
        .into_iter()
        .map(|m| m.into_inner().unwrap_or_else(|e| e.into_inner()))
        .collect();
    Ok((postings, lengths))
}

/// Ring capacity for dry-window minimizers; power of two strictly above `DRY_WINDOW`.
const RING_CAP: usize = 256;
const RING_MASK: usize = RING_CAP - 1;

/// Fixed-size stack scratch for `fill_keys` dry-window minimizers, avoiding `VecDeque` work.
struct KeyScratch {
    dry: [u64; DRY_WINDOW],
    ring_pos: [usize; RING_CAP],
    ring_key: [u64; RING_CAP],
}

impl KeyScratch {
    fn new() -> Self {
        Self {
            dry: [0; DRY_WINDOW],
            ring_pos: [0; RING_CAP],
            ring_key: [0; RING_CAP],
        }
    }

    /// Initializes the monotonic ring from the first `DRY_WINDOW` consecutive dry keys.
    #[cold]
    fn seed_ring(&mut self, key: u64, head: &mut usize, tail: &mut usize) -> u64 {
        let (h, mut t) = (0usize, 0usize);
        for pos in 0..DRY_WINDOW - 1 {
            let val = self.dry[pos];
            while t != h && self.ring_key[(t - 1) & RING_MASK] >= val {
                t -= 1;
            }
            self.ring_pos[t & RING_MASK] = pos;
            self.ring_key[t & RING_MASK] = val;
            t += 1;
        }
        while t != h && self.ring_key[(t - 1) & RING_MASK] >= key {
            t -= 1;
        }
        self.ring_pos[t & RING_MASK] = DRY_WINDOW - 1;
        self.ring_key[t & RING_MASK] = key;
        t += 1;
        (*head, *tail) = (h, t);
        self.ring_key[h & RING_MASK]
    }

    /// Advances the monotonic ring by one dry k-mer at `pos >= DRY_WINDOW` and returns its min.
    #[inline]
    fn step_ring(&mut self, pos: usize, key: u64, head: &mut usize, tail: &mut usize) -> u64 {
        let (mut h, mut t) = (*head, *tail);
        while t != h && self.ring_key[(t - 1) & RING_MASK] >= key {
            t -= 1;
        }
        self.ring_pos[t & RING_MASK] = pos;
        self.ring_key[t & RING_MASK] = key;
        t += 1;
        if self.ring_pos[h & RING_MASK] + DRY_WINDOW <= pos {
            h += 1;
        }
        (*head, *tail) = (h, t);
        self.ring_key[h & RING_MASK]
    }
}

/// Inserts `key` into the sorted smallest-`floor` fallback buffer and returns the new threshold.
#[cold]
fn insert_spare(spare: &mut [u64; LONG_FLOOR], floor: usize, key: u64) -> u64 {
    if !spare[..floor].contains(&key) {
        let at = spare[..floor].partition_point(|&k| k < key);
        spare.copy_within(at..floor - 1, at + 1);
        spare[at] = key;
    }
    spare[floor - 1]
}

/// Streaming canonical k-mer key extractor accepting clean 2-bit packed slices with explicit
/// gap resets, producing bit-identical keys to `fill_keys` on ASCII bases.
pub(crate) struct ContigHasher<'a> {
    k: u32,
    mask: u64,
    rev_shift: u32,
    floor: usize,
    spare: [u64; LONG_FLOOR],
    spare_max: u64,
    forward: u64,
    reverse: u64,
    valid: u32,
    dry_len: usize,
    last_dry: u64,
    head: usize,
    tail: usize,
    keys: &'a mut Vec<u64>,
    scratch: &'a mut KeyScratch,
}

impl<'a> ContigHasher<'a> {
    fn new(k: u32, floor: usize, keys: &'a mut Vec<u64>, scratch: &'a mut KeyScratch) -> Self {
        keys.clear();
        Self {
            k,
            mask: (1u64 << (2 * k)) - 1,
            rev_shift: 2 * (k - 1),
            floor: floor.clamp(1, LONG_FLOOR),
            spare: [u64::MAX; LONG_FLOOR],
            spare_max: u64::MAX,
            forward: 0,
            reverse: 0,
            valid: 0,
            dry_len: 0,
            last_dry: u64::MAX,
            head: 0,
            tail: 0,
            keys,
            scratch,
        }
    }

    /// Resets k-mer and dry-window state across an ambiguity run, matching `base_code == None`.
    #[inline]
    pub(crate) fn reset(&mut self) {
        self.valid = 0;
        self.dry_len = 0;
        self.last_dry = u64::MAX;
    }

    #[inline(always)]
    fn push_ready(&mut self, code: u64) {
        self.forward = ((self.forward << 2) | code) & self.mask;
        self.reverse = (self.reverse >> 2) | ((3 - code) << self.rev_shift);
        let key = mix(self.forward.min(self.reverse));
        if key < KEY_LIMIT {
            self.keys.push(key);
            self.dry_len = 0;
            return;
        }
        if key < self.spare_max {
            self.spare_max = insert_spare(&mut self.spare, self.floor, key);
        }
        if self.dry_len < DRY_WINDOW - 1 {
            self.scratch.dry[self.dry_len] = key;
            self.dry_len += 1;
        } else {
            let min_h = if self.dry_len == DRY_WINDOW - 1 {
                self.scratch.seed_ring(key, &mut self.head, &mut self.tail)
            } else {
                self.scratch
                    .step_ring(self.dry_len, key, &mut self.head, &mut self.tail)
            };
            self.dry_len += 1;
            if min_h != self.last_dry {
                self.keys.push(min_h);
                self.last_dry = min_h;
            }
        }
    }

    #[inline(always)]
    fn push_code(&mut self, code: u64) {
        if self.valid + 1 < self.k {
            self.forward = ((self.forward << 2) | code) & self.mask;
            self.reverse = (self.reverse >> 2) | ((3 - code) << self.rev_shift);
            self.valid += 1;
            return;
        }
        self.valid = self.k;
        self.push_ready(code);
    }

    /// Feeds `len` clean LSB-first 2-bit bases starting at base index `offset` in `packed`.
    pub(crate) fn push_packed(&mut self, packed: &[u8], offset: usize, len: usize) {
        if len == 0 {
            return;
        }
        let mut pos = offset;
        let end = offset + len;
        while pos < end && (pos & 3) != 0 {
            let code = u64::from((packed[pos >> 2] >> (2 * (pos & 3))) & 3);
            self.push_code(code);
            pos += 1;
        }
        while pos + 4 <= end && self.valid + 1 < self.k {
            let byte = packed[pos >> 2];
            self.push_code(u64::from(byte & 3));
            self.push_code(u64::from((byte >> 2) & 3));
            self.push_code(u64::from((byte >> 4) & 3));
            self.push_code(u64::from(byte >> 6));
            pos += 4;
        }
        let full_end = end & !3;
        if pos < full_end {
            self.valid = self.k;
            for &byte in &packed[pos >> 2..full_end >> 2] {
                self.push_ready(u64::from(byte & 3));
                self.push_ready(u64::from((byte >> 2) & 3));
                self.push_ready(u64::from((byte >> 4) & 3));
                self.push_ready(u64::from(byte >> 6));
            }
            pos = full_end;
        }
        while pos < end {
            let code = u64::from((packed[pos >> 2] >> (2 * (pos & 3))) & 3);
            self.push_code(code);
            pos += 1;
        }
    }

    fn finish(self) {
        self.keys.sort_unstable();
        self.keys.dedup();
        let existing = self.keys.len();
        for key in self.spare.into_iter().filter(|&key| key != u64::MAX) {
            if self.keys.len() >= self.floor {
                break;
            }
            if self.keys[..existing].binary_search(&key).is_err() {
                self.keys.push(key);
            }
        }
        self.keys.sort_unstable();
    }
}

/// Fills `keys` with the distinct canonical `k`-mer FracMinHash keys below `KEY_LIMIT` plus dry
/// `DRY_WINDOW`-minimizers, sorted, topping up to `floor` only for shorter N-fragmented contigs.
#[cfg(test)]
fn sampled_keys(bases: &[u8], k: u32, floor: usize, keys: &mut Vec<u64>) {
    let mut scratch = KeyScratch::new();
    fill_keys(bases, k, floor, keys, &mut scratch);
}

fn fill_keys(bases: &[u8], k: u32, floor: usize, keys: &mut Vec<u64>, scratch: &mut KeyScratch) {
    keys.clear();
    let mask = (1u64 << (2 * k)) - 1;
    let rev_shift = 2 * (k - 1);
    let mut spare = [u64::MAX; LONG_FLOOR];
    let floor = floor.clamp(1, LONG_FLOOR);
    let mut spare_max = u64::MAX;
    let (mut forward, mut reverse, mut valid) = (0u64, 0u64, 0u32);
    let (mut dry_len, mut last_dry) = (0usize, u64::MAX);
    let (mut head, mut tail) = (0usize, 0usize);
    for &byte in bases {
        let Some(code) = base_code(byte) else {
            valid = 0;
            dry_len = 0;
            last_dry = u64::MAX;
            continue;
        };
        let code = u64::from(code);
        forward = ((forward << 2) | code) & mask;
        reverse = (reverse >> 2) | ((3 - code) << rev_shift);
        if valid < k {
            valid += 1;
            if valid < k {
                continue;
            }
        }
        let key = mix(forward.min(reverse));
        if key < KEY_LIMIT {
            keys.push(key);
            dry_len = 0;
            continue;
        }
        if key < spare_max {
            spare_max = insert_spare(&mut spare, floor, key);
        }
        if dry_len < DRY_WINDOW - 1 {
            scratch.dry[dry_len] = key;
            dry_len += 1;
        } else {
            let min_h = if dry_len == DRY_WINDOW - 1 {
                scratch.seed_ring(key, &mut head, &mut tail)
            } else {
                scratch.step_ring(dry_len, key, &mut head, &mut tail)
            };
            dry_len += 1;
            if min_h != last_dry {
                keys.push(min_h);
                last_dry = min_h;
            }
        }
    }
    keys.sort_unstable();
    keys.dedup();
    let existing = keys.len();
    for key in spare.into_iter().filter(|&key| key != u64::MAX) {
        if keys.len() >= floor {
            break;
        }
        if keys[..existing].binary_search(&key).is_err() {
            keys.push(key);
        }
    }
    keys.sort_unstable();
}

/// A strong 64-bit mix of a k-mer, so the keys are a fair sample.
fn mix(mut value: u64) -> u64 {
    value ^= value >> 30;
    value = value.wrapping_mul(0xbf58_476d_1ce4_e5b9);
    value ^= value >> 27;
    value = value.wrapping_mul(0x94d0_49bb_1331_11eb);
    value ^ (value >> 31)
}

/// The weight of each vote of a key of `owners` owners, `copies` of them at most in one sample:
/// the full weight over one plus the log of the other owners, in sixteenths, split among the
/// copies, so specific keys outweigh common ones and repeats weigh least.
const fn weight(owners: usize, copies: usize) -> u64 {
    let others = if owners > 2 { owners as u64 - 1 } else { 1 };
    let octave = others.ilog2();
    let depth = 16 * octave as u64 + ((others << 4) >> octave);
    let copies = if copies > 1 { copies as u64 } else { 1 };
    FULL_WEIGHT * 16 / (depth * copies)
}

/// Packs `keys` shared keys and summed `weight` into one vote word.
const fn vote_word(keys: u64, weight: u64) -> u64 {
    let keys = if keys > KEY_MAX { KEY_MAX } else { keys };
    let weight = if weight > WEIGHT_MASK {
        WEIGHT_MASK
    } else {
        weight
    };
    (keys << COUNT_SHIFT) | weight
}

/// Shared-key count stored in a vote word.
const fn vote_keys(word: u64) -> u64 {
    word >> COUNT_SHIFT
}

/// Summed IDF weight stored in a vote word.
const fn vote_weight(word: u64) -> u64 {
    word & WEIGHT_MASK
}

/// Sums the shared-key counts and weights of two vote words, saturating each field.
const fn add_votes(one: u64, other: u64) -> u64 {
    vote_word(
        vote_keys(one).saturating_add(vote_keys(other)),
        vote_weight(one).saturating_add(vote_weight(other)),
    )
}

#[cfg(test)]
fn vote(
    (owners, count, starts): (&[u32], usize, &[u64]),
    length: &impl Fn(u32) -> u32,
    votes: &mut Runs,
    counts: &mut RouteCounts,
) -> Result<(), IndexError> {
    let mut err = None;
    vote_each((owners, count, starts), length, counts, |pair, word| {
        if err.is_none()
            && let Err(e) = votes.push([pair, word])
        {
            err = Some(e);
        }
    });
    err.map_or(Ok(()), Err)
}

fn vote_each(
    (owners, count, starts): (&[u32], usize, &[u64]),
    length: &impl Fn(u32) -> u32,
    counts: &mut RouteCounts,
    mut emit: impl FnMut(u64, u64),
) {
    if count > HOT_OWNERS {
        counts.hot_keys += 1;
    }
    if count < 2 || owners.len() < 2 {
        return;
    }
    let (mut samples, mut copies, mut run, mut end) = (0usize, 0usize, 0usize, 0u64);
    for &ordinal in owners {
        let ordinal = u64::from(ordinal);
        if samples == 0 || ordinal >= end {
            end = starts[starts.partition_point(|&start| start <= ordinal)];
            (samples, run) = (samples + 1, 0);
        }
        run += 1;
        copies = copies.max(run);
    }
    let weight = weight(count, copies);
    if weight == 0 {
        return;
    }
    let encoded = vote_word(1, weight);
    if owners.len() <= PACK_SLOTS {
        let leader = (owners.iter().copied())
            .max_by_key(|&ordinal| (length(ordinal), Reverse(ordinal)))
            .unwrap_or_default();
        for &ordinal in owners.iter().filter(|&&ordinal| ordinal != leader) {
            emit(u64::from(ordinal) << 32 | u64::from(leader), encoded);
            counts.votes += 1;
        }
        return;
    }
    // Hot key past PACK_SLOTS: pick top `strata` longest leaders and route each sample's
    // followers to a consistent stratum, preserving strict DAG ordering by (length, Reverse(id)).
    let strata = owners.len().div_ceil(PACK_SLOTS).min(MAX_STRATA);
    let mut ranked = owners.to_vec();
    ranked.select_nth_unstable_by_key(strata - 1, |&o| (Reverse(length(o)), o));
    let mut top = ranked[..strata].to_vec();
    top.sort_unstable_by_key(|&o| (Reverse(length(o)), o));
    let mut sample_idx = 0usize;
    for &ordinal in owners {
        let ord_u64 = u64::from(ordinal);
        while sample_idx + 1 < starts.len() && starts[sample_idx + 1] <= ord_u64 {
            sample_idx += 1;
        }
        if top.contains(&ordinal) {
            continue;
        }
        let leader = top[sample_idx % strata];
        emit(ord_u64 << 32 | u64::from(leader), encoded);
        counts.votes += 1;
    }
}

/// The leader of each follower with the support of `MIN_SUPPORT` at least, and its second-best
/// leader with as much, as a follower in the upper half of a word and a leader in the lower,
/// sorted. Leaders rank by summed weight, then by length, then lowest first.
fn elect(
    votes: Runs,
    length: &impl Fn(u32) -> u32,
    counts: &mut RouteCounts,
) -> Result<(Vec<u64>, Vec<u64>), IndexError> {
    let (mut leaders, mut links) = (Vec::new(), Vec::new());
    let mut tally: Option<Tally> = None;
    for record in votes.merge()? {
        let [pair, weight] = record?;
        let (follower, leader) = ((pair >> 32) as u32, pair as u32);
        if tally
            .as_ref()
            .is_none_or(|tally| tally.follower != follower)
        {
            if let Some(done) = tally.take() {
                done.close(length, (&mut leaders, &mut links), counts);
            }
            tally = Some(Tally::new(follower));
        }
        if let Some(tally) = &mut tally {
            tally.add(leader, weight, length);
        }
    }
    if let Some(done) = tally {
        done.close(length, (&mut leaders, &mut links), counts);
    }
    Ok((leaders, links))
}

/// The summed votes of one follower: the leader it sums now, and the best two before it.
struct Tally {
    follower: u32,
    run: (u32, u64),
    best: Option<(u32, u64)>,
    second: Option<(u32, u64)>,
}

impl Tally {
    fn new(follower: u32) -> Self {
        Self {
            follower,
            run: (0, 0),
            best: None,
            second: None,
        }
    }

    /// Adds a vote word for `leader`; the votes of one leader come together.
    fn add(&mut self, leader: u32, weight: u64, length: &impl Fn(u32) -> u32) {
        if self.run.0 == leader && self.run.1 > 0 {
            self.run.1 = add_votes(self.run.1, weight);
            return;
        }
        self.offer(length);
        self.run = (leader, weight);
    }

    /// Ranks the leader summed last against the best two.
    fn offer(&mut self, length: &impl Fn(u32) -> u32) {
        let rank = |(leader, sum): (u32, u64)| (vote_weight(sum), length(leader), Reverse(leader));
        let run = self.run;
        if vote_weight(run.1) == 0 {
            return;
        }
        if self.best.is_none_or(|best| rank(run) > rank(best)) {
            self.second = self.best.replace(run);
        } else if self.second.is_none_or(|second| rank(run) > rank(second)) {
            self.second = Some(run);
        }
    }

    fn close(
        mut self,
        length: &impl Fn(u32) -> u32,
        (leaders, links): (&mut Vec<u64>, &mut Vec<u64>),
        counts: &mut RouteCounts,
    ) {
        self.offer(length);
        let follower = u64::from(self.follower) << 32;
        let min_keys = if u64::from(length(self.follower)) >= SHORT_CONTIG {
            2
        } else {
            1
        };
        let ok = |word: u64| vote_weight(word) >= MIN_SUPPORT && vote_keys(word) >= min_keys;
        match self.best {
            Some((leader, sum)) if ok(sum) => {
                leaders.push(follower | u64::from(leader));
                counts.followers += 1;
            }
            _ => counts.weak += 1,
        }
        if let Some((second, _)) = self.second.filter(|&(_, sum)| ok(sum)) {
            links.push(follower | u64::from(second));
        }
    }
}

/// The groups of `leaders` (follower above, leader below), each led by the leader at the end of
/// its chain, its followers longest first, as members and the bounds of each group. A leader is
/// always longer, or as long and lower, so chains end; one longer than `MAX_HOPS` stays alone.
fn flattened_groups(
    mut leaders: Vec<u64>,
    mut links: Vec<u64>,
    length: &impl Fn(u32) -> u32,
    counts: &mut RouteCounts,
) -> (Vec<u32>, Vec<usize>) {
    let find = |leaders: &[u64], ordinal: u32| {
        let at = leaders.partition_point(|&pair| (pair >> 32) < u64::from(ordinal));
        (at < leaders.len() && (leaders[at] >> 32) as u32 == ordinal).then_some(at)
    };
    for at in 0..leaders.len() {
        let mut root = leaders[at] as u32;
        for _ in 0..MAX_HOPS {
            match find(&leaders, root) {
                Some(next) => root = leaders[next] as u32,
                None => break,
            }
        }
        leaders[at] = (leaders[at] & !u64::from(u32::MAX)) | u64::from(root);
    }
    let root = |leaders: &[u64], ordinal: u32| {
        find(leaders, ordinal).map_or(ordinal, |at| leaders[at] as u32)
    };
    for link in &mut links {
        let (from, to) = (
            root(&leaders, (*link >> 32) as u32),
            root(&leaders, *link as u32),
        );
        *link = u64::from(from) << 32 | u64::from(to);
    }
    let deep: Vec<bool> = (leaders.iter())
        .map(|&pair| find(&leaders, pair as u32).is_some())
        .collect();
    counts.deep += deep.iter().filter(|&&deep| deep).count() as u64;
    let mut pairs = leaders;
    let mut at = 0;
    pairs.retain(|_| {
        at += 1;
        !deep[at - 1]
    });
    drop(deep);
    for pair in &mut pairs {
        *pair = pair.rotate_left(32);
    }
    crate::radix::sort_u64(&mut pairs);
    let mut roots = Vec::new();
    let mut spans = Vec::new();
    for chunk in pairs.chunk_by_mut(|a, b| a >> 32 == b >> 32) {
        roots.push((chunk[0] >> 32) as u32);
        spans.push(chunk.len());
        chunk.sort_unstable_by_key(|&pair| (Reverse(length(pair as u32)), pair as u32));
    }
    counts.groups += roots.len() as u64;
    let order = linked_order(&roots, &spans, links, length, counts);
    let mut firsts = Vec::with_capacity(spans.len());
    let mut first = 0;
    for &span in &spans {
        firsts.push(first);
        first += span;
    }
    let mut members = Vec::with_capacity(pairs.len() + roots.len());
    let mut bounds = Vec::with_capacity(roots.len() + 1);
    bounds.push(0);
    for group in order {
        let group = group as usize;
        members.push(roots[group]);
        let followers = &pairs[firsts[group]..firsts[group] + spans[group]];
        members.extend(followers.iter().map(|&pair| pair as u32));
        bounds.push(members.len());
    }
    (members, bounds)
}

/// Orders `roots` by compression tier: multi-follower groups first (largest then longest), then
/// 2-contig pairs (longest first). Breadth-first walks follow `links` only within a tier so weak
/// pairs never mix into high-copy packs and trigger whole-pack declines.
fn linked_order(
    roots: &[u32],
    spans: &[usize],
    links: Vec<u64>,
    length: &impl Fn(u32) -> u32,
    counts: &mut RouteCounts,
) -> Vec<u32> {
    let group = |root: u32| roots.binary_search(&root).ok().map(|at| at as u64);
    let is_dense = |at: usize| spans[at] >= 2;
    let mut edges: Vec<u64> = Vec::with_capacity(2 * links.len());
    for link in links {
        if let (Some(from), Some(to)) = (group((link >> 32) as u32), group(link as u32))
            && from != to
            && is_dense(from as usize) == is_dense(to as usize)
        {
            edges.extend([from << 32 | to, to << 32 | from]);
        }
    }
    crate::radix::sort_u64(&mut edges);
    edges.dedup();
    counts.links += edges.len() as u64 / 2;
    let mut seeds: Vec<usize> = (0..roots.len()).collect();
    seeds.sort_unstable_by_key(|&at| {
        (
            !is_dense(at),
            Reverse(spans[at]),
            Reverse(length(roots[at])),
            at,
        )
    });
    let mut seen = vec![false; roots.len()];
    let mut order = Vec::with_capacity(roots.len());
    for start in seeds {
        if seen[start] {
            continue;
        }
        seen[start] = true;
        let mut next = order.len();
        order.push(start as u32);
        while next < order.len() {
            let from = u64::from(order[next]);
            next += 1;
            let first = edges.partition_point(|&edge| edge >> 32 < from);
            for &edge in edges[first..]
                .iter()
                .take_while(|&&edge| edge >> 32 == from)
            {
                let to = (edge & u64::from(u32::MAX)) as usize;
                if !seen[to] {
                    seen[to] = true;
                    order.push(to as u32);
                }
            }
        }
    }
    order
}

/// Records of two words sorted on disk in runs of at most `limit` records, then merged in
/// order. Runs that `coalesce` sum the second words of records of one first word.
struct Runs {
    stem: PathBuf,
    limit: usize,
    coalesce: bool,
    next_id: usize,
    files: Vec<PathBuf>,
    buffer: Vec<[u64; 2]>,
}

impl Runs {
    fn new(stem: PathBuf, limit: usize, coalesce: bool) -> Self {
        Self {
            stem,
            limit,
            coalesce,
            next_id: 0,
            files: Vec::new(),
            buffer: Vec::new(),
        }
    }

    #[cfg(test)]
    fn push(&mut self, record: [u64; 2]) -> Result<(), IndexError> {
        self.buffer.push(record);
        self.flush_full()
    }

    fn next_path(&mut self) -> PathBuf {
        let id = self.next_id;
        self.next_id += 1;
        PathBuf::from(format!("{}.{id}", self.stem.display()))
    }

    /// Takes the full buffer and a fresh path so sorting and disk I/O run outside any mutex.
    fn take_full(&mut self) -> Option<(PathBuf, Vec<[u64; 2]>, bool)> {
        if self.buffer.len() < self.limit {
            return None;
        }
        let path = self.next_path();
        let buf = std::mem::take(&mut self.buffer);
        Some((path, buf, self.coalesce))
    }

    /// Sorts the buffer, summing vote words of one first word when the runs coalesce.
    fn settle(&mut self, scratch: &mut Vec<[u64; 2]>) {
        settle_records(&mut self.buffer, self.coalesce, scratch);
    }

    /// Writes a full buffer as one run; a coalesced buffer that shrank to half stays in memory.
    #[cfg(test)]
    fn flush_full(&mut self) -> Result<(), IndexError> {
        let Some((path, buf, coalesce)) = self.take_full() else {
            return Ok(());
        };
        let mut scratch = Vec::new();
        if let Some(remaining) = write_run(&path, buf, coalesce, &mut scratch)? {
            self.buffer = remaining;
        } else {
            self.files.push(path);
        }
        Ok(())
    }

    /// All records in sorted order: the last run from memory, the others from disk.
    fn merge(self) -> Result<Merged, IndexError> {
        self.merged(MERGE_RUNS)
    }

    /// As `merge`, reading at most `width` runs from disk at once: while there are more, each
    /// group of `width` runs merges into one new run, and the runs it read are removed.
    fn merged(mut self, width: usize) -> Result<Merged, IndexError> {
        let (width, mut pass) = (width.max(2), 0);
        while self.files.len() > width {
            let mut longer = Vec::with_capacity(self.files.len().div_ceil(width));
            let mut chunk = Vec::with_capacity(64 << 10);
            for (at, group) in self.files.chunks(width).enumerate() {
                if let [single] = group {
                    longer.push(single.clone());
                    continue;
                }
                let path = PathBuf::from(format!("{}.{pass}-{at}", self.stem.display()));
                let file = std::fs::File::create_new(&path).at(&path)?;
                let mut out = BufWriter::with_capacity(1 << 20, file);
                chunk.clear();
                for record in Merged::open(group, Vec::new())? {
                    let record = record?;
                    chunk.extend_from_slice(&record[0].to_le_bytes());
                    chunk.extend_from_slice(&record[1].to_le_bytes());
                    if chunk.len() >= 64 << 10 {
                        out.write_all(&chunk).at(&path)?;
                        chunk.clear();
                    }
                }
                if !chunk.is_empty() {
                    out.write_all(&chunk).at(&path)?;
                }
                out.flush().at(&path)?;
                for read in group {
                    std::fs::remove_file(read).at(read)?;
                }
                longer.push(path);
            }
            (self.files, pass) = (longer, pass + 1);
        }
        let mut scratch = Vec::new();
        self.settle(&mut scratch);
        Merged::open(&self.files, std::mem::take(&mut self.buffer))
    }
}

fn settle_records(records: &mut Vec<[u64; 2]>, coalesce: bool, scratch: &mut Vec<[u64; 2]>) {
    if records.len() < RADIX_MIN || records.len() >= u32::MAX as usize {
        records.sort_unstable();
    } else {
        crate::radix::sort_keys(records, scratch, |record| record[0]);
        if !coalesce {
            for run in records.chunk_by_mut(|a, b| a[0] == b[0]) {
                match run {
                    [a, b] if a[1] > b[1] => std::mem::swap(a, b),
                    [_, _, _, ..] => run.sort_unstable_by_key(|r| r[1]),
                    _ => {}
                }
            }
        }
    }
    if coalesce {
        records.dedup_by(|next, kept| {
            let same = next[0] == kept[0];
            if same {
                kept[1] = add_votes(kept[1], next[1]);
            }
            same
        });
    }
}

/// Sorts `records` and writes them to `path` in 64 KiB chunks; returns `Some(records)` without
/// creating a file when a coalesced run shrank by at least half.
fn write_run(
    path: &Path,
    mut records: Vec<[u64; 2]>,
    coalesce: bool,
    scratch: &mut Vec<[u64; 2]>,
) -> Result<Option<Vec<[u64; 2]>>, IndexError> {
    let before = records.len();
    settle_records(&mut records, coalesce, scratch);
    if coalesce && records.len() <= before / 2 {
        return Ok(Some(records));
    }
    let mut out = BufWriter::with_capacity(1 << 20, std::fs::File::create_new(path).at(path)?);
    let mut chunk = Vec::with_capacity(64 << 10);
    for record in records {
        chunk.extend_from_slice(&record[0].to_le_bytes());
        chunk.extend_from_slice(&record[1].to_le_bytes());
        if chunk.len() >= 64 << 10 {
            out.write_all(&chunk).at(path)?;
            chunk.clear();
        }
    }
    if !chunk.is_empty() {
        out.write_all(&chunk).at(path)?;
    }
    out.flush().at(path)?;
    Ok(None)
}

/// Buffered 64 KiB record reader for one sorted run file.
struct RunReader {
    file: std::fs::File,
    path: PathBuf,
    buf: Vec<u8>,
    pos: usize,
    len: usize,
}

impl RunReader {
    fn open(path: &Path) -> Result<Self, IndexError> {
        Ok(Self {
            file: std::fs::File::open(path).at(path)?,
            path: path.to_path_buf(),
            buf: vec![0u8; 64 << 10],
            pos: 0,
            len: 0,
        })
    }

    fn next_record(&mut self) -> Result<Option<[u64; 2]>, IndexError> {
        if self.pos + 16 > self.len {
            let rem = self.len - self.pos;
            if rem > 0 {
                self.buf.copy_within(self.pos..self.len, 0);
            }
            self.pos = 0;
            self.len = rem;
            while self.len < 16 {
                let n = self.file.read(&mut self.buf[self.len..]).at(&self.path)?;
                if n == 0 {
                    return match self.len {
                        0 => Ok(None),
                        _ => Err(IndexError::format(format!(
                            "{}: a run ends inside a record",
                            self.path.display()
                        ))),
                    };
                }
                self.len += n;
            }
        }
        let s = &self.buf[self.pos..self.pos + 16];
        self.pos += 16;
        let a = u64::from_le_bytes(s[0..8].try_into().unwrap_or_default());
        let b = u64::from_le_bytes(s[8..16].try_into().unwrap_or_default());
        Ok(Some([a, b]))
    }
}

/// A k-way merge of sorted runs; the source past the files is the run in memory.
struct Merged {
    readers: Vec<RunReader>,
    memory: std::vec::IntoIter<[u64; 2]>,
    heap: BinaryHeap<Reverse<([u64; 2], usize)>>,
}

impl Merged {
    /// The merge of the sorted runs at `files` and the sorted run `memory`.
    fn open(files: &[PathBuf], memory: Vec<[u64; 2]>) -> Result<Self, IndexError> {
        let mut readers = Vec::with_capacity(files.len());
        for path in files {
            readers.push(RunReader::open(path)?);
        }
        let mut merged = Self {
            readers,
            memory: memory.into_iter(),
            heap: BinaryHeap::new(),
        };
        for source in 0..=merged.readers.len() {
            if let Some(record) = merged.next_of(source)? {
                merged.heap.push(Reverse((record, source)));
            }
        }
        Ok(merged)
    }

    fn next_of(&mut self, source: usize) -> Result<Option<[u64; 2]>, IndexError> {
        match self.readers.get_mut(source) {
            Some(reader) => reader.next_record(),
            None => Ok(self.memory.next()),
        }
    }
}

impl Iterator for Merged {
    type Item = Result<[u64; 2], IndexError>;

    fn next(&mut self) -> Option<Self::Item> {
        let Reverse((record, source)) = self.heap.pop()?;
        match self.next_of(source) {
            Ok(Some(next)) => self.heap.push(Reverse((next, source))),
            Ok(None) => {}
            Err(error) => return Some(Err(error)),
        }
        Some(Ok(record))
    }
}

#[cfg(test)]
#[path = "router_tests.rs"]
mod tests;

#[cfg(test)]
mod merge_tests {
    use super::*;
    use rand::RngExt;

    /// More runs than one merge reads at once merge in passes into the records of one merge
    /// of all of them, and each pass removes the runs it read.
    #[test]
    fn passes_merge_alike() {
        let directory = tempfile::tempdir().unwrap();
        let mut random = crate::test_support::rng(0x3e26);
        let records: Vec<[u64; 2]> = (0..301)
            .map(|_| [random.random_range(0..64), random.random()])
            .collect();
        let runs = |name: &str| {
            let mut runs = Runs::new(directory.path().join(name), 2, false);
            for &record in &records {
                runs.push(record).unwrap();
            }
            runs
        };
        let single = runs("single");
        assert_eq!(single.files.len(), 150);
        let merged = single.merged(usize::MAX).unwrap();
        let expected: Vec<[u64; 2]> = merged.map(Result::unwrap).collect();
        let mut sorted = records.clone();
        sorted.sort_unstable();
        assert_eq!(expected, sorted);
        let merged = runs("passes").merge().unwrap();
        let left = std::fs::read_dir(directory.path())
            .unwrap()
            .filter(|entry| {
                let name = entry.as_ref().unwrap().file_name();
                name.to_string_lossy().starts_with("passes")
            });
        assert_eq!(left.count(), 150usize.div_ceil(MERGE_RUNS));
        assert_eq!(merged.map(Result::unwrap).collect::<Vec<_>>(), expected);
    }

    /// Reference `VecDeque` implementation of `fill_keys` to verify bit-identical key extraction.
    fn ref_fill_keys(
        bases: &[u8],
        k: u32,
        floor: usize,
        keys: &mut Vec<u64>,
        deque: &mut std::collections::VecDeque<(usize, u64)>,
    ) {
        keys.clear();
        deque.clear();
        let mask = (1u64 << (2 * k)) - 1;
        let mut spare = [u64::MAX; LONG_FLOOR];
        let floor = floor.clamp(1, LONG_FLOOR);
        let (mut forward, mut reverse, mut valid) = (0u64, 0u64, 0u32);
        let (mut run_pos, mut last_dry) = (0usize, u64::MAX);
        for &byte in bases {
            let Some(code) = base_code(byte) else {
                valid = 0;
                run_pos = 0;
                last_dry = u64::MAX;
                deque.clear();
                continue;
            };
            let code = u64::from(code);
            forward = ((forward << 2) | code) & mask;
            reverse = (reverse >> 2) | ((3 - code) << (2 * (k - 1)));
            valid = valid.saturating_add(1);
            if valid < k {
                continue;
            }
            let key = mix(forward.min(reverse));
            while deque.back().is_some_and(|&(_, h)| h >= key) {
                deque.pop_back();
            }
            deque.push_back((run_pos, key));
            while deque
                .front()
                .is_some_and(|&(p, _)| p + DRY_WINDOW <= run_pos)
            {
                deque.pop_front();
            }
            if key < KEY_LIMIT {
                keys.push(key);
            } else {
                if key < spare[floor - 1] && !spare[..floor].contains(&key) {
                    let at = spare[..floor].partition_point(|&k| k < key);
                    spare.copy_within(at..floor - 1, at + 1);
                    spare[at] = key;
                }
                if run_pos + 1 >= DRY_WINDOW
                    && let Some(&(_, min_h)) = deque.front()
                    && min_h >= KEY_LIMIT
                    && min_h != last_dry
                {
                    keys.push(min_h);
                    last_dry = min_h;
                }
            }
            run_pos += 1;
        }
        keys.sort_unstable();
        keys.dedup();
        let existing = keys.len();
        for key in spare.into_iter().filter(|&key| key != u64::MAX) {
            if keys.len() >= floor {
                break;
            }
            if keys[..existing].binary_search(&key).is_err() {
                keys.push(key);
            }
        }
        keys.sort_unstable();
    }

    /// Lazy dry-stretch ring buffer produces bit-identical keys to the `VecDeque` reference on
    /// random, N-gapped, homopolymer, tandem-repeat, and exact dry-boundary contigs.
    #[test]
    fn stack_matches_deque() {
        let mut random = crate::test_support::rng(0x57ac_d270);
        let mut scratch = KeyScratch::new();
        let mut deque = std::collections::VecDeque::with_capacity(DRY_WINDOW + 1);
        let (mut got, mut want) = (Vec::new(), Vec::new());
        let mut check = |seq: &[u8], floor: usize| {
            fill_keys(seq, KEY_BASES, floor, &mut got, &mut scratch);
            ref_fill_keys(seq, KEY_BASES, floor, &mut want, &mut deque);
            assert_eq!(got, want, "len={} floor={floor}", seq.len());
        };
        for len in [
            0, 1, 20, 21, 22, 223, 224, 225, 243, 244, 245, 512, 1_024, 8_192,
        ] {
            let seq = crate::test_support::random_bases(&mut random, len);
            check(&seq, SHORT_FLOOR);
            check(&seq, LONG_FLOOR);
        }
        for _ in 0..200 {
            let len = random.random_range(240..4_000);
            let mut seq = crate::test_support::random_bases(&mut random, len);
            if random.random_range(0..3) == 0 {
                for _ in 0..random.random_range(1..6) {
                    let pos = random.random_range(0..seq.len());
                    seq[pos] = b'N';
                }
            }
            check(&seq, LONG_FLOOR);
        }
        check(&vec![b'A'; 2_000], LONG_FLOOR);
        check(&b"ACGTACGT".repeat(400), LONG_FLOOR);
        let mut repeat = crate::test_support::random_bases(&mut random, 300).repeat(8);
        repeat[600] = b'N';
        check(&repeat, LONG_FLOOR);
    }

    /// Micro-benchmark comparing stack dry-stretch `fill_keys` against the `VecDeque` reference.
    #[test]
    fn fill_keys_bench() {
        let mut random = crate::test_support::rng(0x7e57_f111);
        let contigs: Vec<Vec<u8>> = (0..64)
            .map(|_| crate::test_support::random_bases(&mut random, 16_384))
            .collect();
        let total_bases: usize = contigs.iter().map(Vec::len).sum();
        let mut scratch = KeyScratch::new();
        let mut deque = std::collections::VecDeque::with_capacity(DRY_WINDOW + 1);
        let (mut got, mut want) = (Vec::new(), Vec::new());
        let rounds = 4;
        let t0 = std::time::Instant::now();
        let mut ref_sum = 0usize;
        for _ in 0..rounds {
            for seq in &contigs {
                ref_fill_keys(seq, KEY_BASES, LONG_FLOOR, &mut want, &mut deque);
                ref_sum += want.len();
            }
        }
        let ref_sec = t0.elapsed().as_secs_f64();
        let t1 = std::time::Instant::now();
        let mut fast_sum = 0usize;
        for _ in 0..rounds {
            for seq in &contigs {
                fill_keys(seq, KEY_BASES, LONG_FLOOR, &mut got, &mut scratch);
                fast_sum += got.len();
            }
        }
        let fast_sec = t1.elapsed().as_secs_f64();
        assert_eq!(fast_sum, ref_sum);
        let mbp = (total_bases * rounds) as f64 / 1e6;
        eprintln!(
            "router fill_keys: ref {:.1} Mbp/s ({:.2} ms) -> fast {:.1} Mbp/s ({:.2} ms), {:.2}x",
            mbp / ref_sec,
            ref_sec * 1e3,
            mbp / fast_sec,
            fast_sec * 1e3,
            ref_sec / fast_sec,
        );
    }

    /// 2-bit `ContigHasher` produces bit-identical keys to ASCII `fill_keys` across all bit
    /// offsets, arbitrary chunk splits, ambiguity resets, homopolymers, and dry boundaries.
    #[test]
    fn packed_matches_ascii() {
        let mut random = crate::test_support::rng(0x2b17_c0de);
        let mut scratch = KeyScratch::new();
        let (mut got, mut want) = (Vec::new(), Vec::new());
        let check = |seq: &[u8],
                     floor: usize,
                     lead: usize,
                     chunk: usize,
                     got: &mut Vec<u64>,
                     want: &mut Vec<u64>,
                     scratch: &mut KeyScratch| {
            fill_keys(seq, KEY_BASES, floor, want, scratch);
            let mut packed = vec![0u8; (lead + seq.len()).div_ceil(4)];
            for (i, &b) in seq.iter().enumerate() {
                if let Some(code) = base_code(b) {
                    let at = lead + i;
                    packed[at >> 2] |= code << (2 * (at & 3));
                }
            }
            let mut hasher = ContigHasher::new(KEY_BASES, floor, got, scratch);
            let mut pos = 0usize;
            while pos < seq.len() {
                if base_code(seq[pos]).is_none() {
                    while pos < seq.len() && base_code(seq[pos]).is_none() {
                        pos += 1;
                    }
                    hasher.reset();
                    continue;
                }
                let start = pos;
                while pos < seq.len() && base_code(seq[pos]).is_some() {
                    pos += 1;
                }
                let mut cur = start;
                while cur < pos {
                    let take = chunk.min(pos - cur);
                    hasher.push_packed(&packed, lead + cur, take);
                    cur += take;
                }
            }
            hasher.finish();
            assert_eq!(got, want, "len={} lead={lead} chunk={chunk}", seq.len());
        };
        for lead in 0..4 {
            for len in [0, 1, 20, 21, 22, 224, 244, 512, 1_024, 4_096] {
                let seq = crate::test_support::random_bases(&mut random, len);
                check(
                    &seq,
                    SHORT_FLOOR,
                    lead,
                    17,
                    &mut got,
                    &mut want,
                    &mut scratch,
                );
                check(
                    &seq,
                    LONG_FLOOR,
                    lead,
                    4_092 * 4,
                    &mut got,
                    &mut want,
                    &mut scratch,
                );
            }
        }
        for _ in 0..120 {
            let len = random.random_range(240..3_000);
            let mut seq = crate::test_support::random_bases(&mut random, len);
            for _ in 0..random.random_range(0..6) {
                let at = random.random_range(0..seq.len());
                let run = random.random_range(1..12).min(seq.len() - at);
                seq[at..at + run].fill(b'N');
            }
            let lead = random.random_range(0..4);
            let chunk = [1, 3, 19, 64, 513][random.random_range(0..5)];
            check(
                &seq,
                LONG_FLOOR,
                lead,
                chunk,
                &mut got,
                &mut want,
                &mut scratch,
            );
        }
        check(
            &vec![b'A'; 1_500],
            LONG_FLOOR,
            3,
            257,
            &mut got,
            &mut want,
            &mut scratch,
        );
        check(
            &b"ACGTACGT".repeat(300),
            LONG_FLOOR,
            2,
            13,
            &mut got,
            &mut want,
            &mut scratch,
        );
    }

    /// `VoteCache` pre-aggregation and radix `settle_records` preserve exact vote sums.
    #[test]
    fn vote_cache_exact() {
        let dir = tempfile::tempdir().unwrap();
        let mut random = crate::test_support::rng(0x707e_cac4);
        let buckets: Vec<Mutex<Runs>> = (0..BUCKETS)
            .map(|b| Mutex::new(Runs::new(dir.path().join(format!("v_{b}")), 2_048, true)))
            .collect();
        let mut cache = VoteCache::new();
        let mut local: [Vec<[u64; 2]>; BUCKETS] = std::array::from_fn(|_| Vec::new());
        let mut scratch = Vec::new();
        let mut expected = std::collections::BTreeMap::<u64, u64>::new();
        for _ in 0..20_000 {
            let follower = random.random_range(0..500u64);
            let leader = follower + 1 + random.random_range(0..20u64);
            let pair = (follower << 32) | leader;
            let word = vote_word(1, random.random_range(1..1_000));
            expected
                .entry(pair)
                .and_modify(|sum| *sum = add_votes(*sum, word))
                .or_insert(word);
            cache
                .push(pair, word, &mut local, &buckets, &mut scratch)
                .unwrap();
        }
        cache.drain(&mut local, &buckets, &mut scratch).unwrap();
        for (b, buf) in local.iter_mut().enumerate() {
            if !buf.is_empty() {
                extend_unlocked(&buckets[b], buf, &mut scratch).unwrap();
            }
        }
        let mut got = std::collections::BTreeMap::new();
        for bucket in buckets {
            let runs = bucket.into_inner().unwrap();
            for rec in runs.merge().unwrap() {
                let [pair, word] = rec.unwrap();
                got.entry(pair)
                    .and_modify(|sum| *sum = add_votes(*sum, word))
                    .or_insert(word);
            }
        }
        assert_eq!(got, expected);
    }
}
