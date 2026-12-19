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
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::ops::Range;
use std::path::{Path, PathBuf};
use std::sync::Mutex;

/// Contigs shorter than this stay in their sample: the delta coder keeps shorter novel stretches
/// as literals, so they would share no reference.
pub(crate) const MIN_CONTIG: u64 = 256;
/// Contigs longer than this stay in their sample, so a pack holds many of them.
pub(crate) const MAX_CONTIG: u64 = 4_000_000;
/// Bases of one key, a canonical 25-mer: large enough to avoid chance collisions across tens
/// of gigabases of metagenome contigs while keeping short-contig containment recall high.
const KEY_BASES: u32 = 25;
/// Mixed values below this, one in 256, are the keys of a contig (FracMinHash): a short contig
/// and a long one that holds it keep the same keys of their shared stretch.
const KEY_LIMIT: u64 = 1 << 56;
/// Contigs shorter than this keep three keys at least, longer ones eight, topped up with their
/// smallest values past `KEY_LIMIT`: each contig keeps its former bottom sketch, so two copies
/// of one span share a key as often as before.
const SHORT_CONTIG: u64 = 1_024;
const SHORT_FLOOR: usize = 3;
const LONG_FLOOR: usize = 8;
/// Bytes of postings or votes sorted in memory before they go to disk as one run: two buffers
/// with the sort scratch keep routing within 512 MiB.
const RUN_BYTES: usize = 128 << 20;
/// Postings a thread gathers before it adds them to the shared run.
const LOCAL_RECORDS: usize = 1 << 16;
/// Owners of one key at most: keys of more vote for nothing, so no key costs more than linear
/// work, and the routing counts them as hot keys.
const HOT_OWNERS: usize = 4_096;
/// Weight of each vote of a key of two owners; keys of more owners or copies weigh less.
const FULL_WEIGHT: u64 = 1 << 16;
/// Weight that a leader needs: one key of `HOT_OWNERS` owners in one copy each, so a conserved
/// single-copy key still leads, while keys repeated in samples need several.
const MIN_SUPPORT: u64 = weight(HOT_OWNERS, 1);
/// Bit layout of a vote record's second word: 24-bit shared-key count above 40-bit IDF weight.
const COUNT_SHIFT: u32 = 40;
const WEIGHT_MASK: u64 = (1u64 << COUNT_SHIFT) - 1;
const KEY_MAX: u64 = (1u64 << (64 - COUNT_SHIFT)) - 1;
/// Runs that one merge reads at once at most, each through a 64 KiB buffer and a descriptor:
/// more runs merge in groups into longer runs first.
const MERGE_RUNS: usize = 64;
/// Steps at most from a follower up its chain of leaders.
const MAX_HOPS: usize = 16;
/// Slots and bases of one slot pack at most; a placement names slots below 8,192. More slots
/// would make each pack directory, which a cold read takes whole, larger.
pub(crate) const PACK_SLOTS: usize = 4_096;
pub(crate) const PACK_BASES: u64 = 32_000_000;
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
    let limit = RUN_BYTES / 16;
    let keys = Runs::new(directory.path().join("keys"), limit, false);
    let sketched = (unit.clone(), &starts[..], &extents[unit.clone()]);
    let (postings, lengths) = sketch_samples(samples, sketched, k, keys, &mut routes.counts)?;
    let length = |ordinal: u32| lengths[ordinal as usize];
    let mut votes = Runs::new(directory.path().join("votes"), limit, true);
    let mut owners: Vec<u32> = Vec::with_capacity(HOT_OWNERS);
    let (mut current, mut count) = (None, 0);
    for posting in postings.merge()? {
        let [key, ordinal] = posting?;
        if current != Some(key) {
            let ballot = (&owners[..], count, &starts[..]);
            vote(ballot, &length, &mut votes, &mut routes.counts)?;
            (current, count) = (Some(key), 0);
            owners.clear();
        }
        count += 1;
        if owners.len() < HOT_OWNERS {
            owners.push(ordinal as u32);
        }
    }
    vote(
        (&owners[..], count, &starts[..]),
        &length,
        &mut votes,
        &mut routes.counts,
    )?;
    let (leaders, links) = elect(votes, &length, &mut routes.counts)?;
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

/// Packs the groups of `routes` in order into slot packs within `caps`, each led by the leader
/// of its first group; a group past either cap is cut into parts, each led by its first member.
pub(crate) fn pack_groups(routes: &Routes, caps: PackCaps) -> Vec<Vec<Owner>> {
    let mut packs = Vec::new();
    let (mut pack, mut bases) = (Vec::new(), 0u64);
    let mut close = |pack: &mut Vec<Owner>, bases: &mut u64| {
        if pack.len() > 1 {
            packs.push(std::mem::take(pack));
        }
        pack.clear();
        *bases = 0;
    };
    for group in routes.groups() {
        let mut part = Vec::new();
        let mut part_bases = 0;
        let mut parts = Vec::new();
        for &member in group {
            let length = routes.length(member);
            if !part.is_empty() && (part.len() == caps.slots || part_bases + length > caps.bases) {
                parts.push((std::mem::take(&mut part), part_bases));
                part_bases = 0;
            }
            part.push(member);
            part_bases += length;
        }
        parts.push((part, part_bases));
        for (part, part_bases) in parts {
            if pack.len() + part.len() > caps.slots || bases + part_bases > caps.bases {
                close(&mut pack, &mut bases);
            }
            pack.extend(part);
            bases += part_bases;
        }
    }
    close(&mut pack, &mut bases);
    packs
}

/// Sketches every contig of the samples of `unit` in parallel into the runs `postings`, each
/// numbered from its sample's place in `starts`, and gives these with the bases of every contig.
fn sketch_samples(
    samples: &impl Samples,
    (unit, starts, extents): (Range<usize>, &[u64], &[Extent]),
    k: u32,
    postings: Runs,
    counts: &mut RouteCounts,
) -> Result<(Runs, Vec<u32>), IndexError> {
    let shared = Mutex::new(postings);
    let first = unit.start;
    let sketched = unit
        .into_par_iter()
        .map(|sample| {
            let start = starts[sample - first];
            let (mut lengths, mut bases, mut count) = (Vec::new(), 0u64, 0u64);
            let mut local = Vec::with_capacity(LOCAL_RECORDS);
            let mut keys = Vec::new();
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
                    sampled_keys(sequence, k, floor, &mut keys);
                    let ordinal = start + contig as u64;
                    local.extend(keys.iter().map(|&key| [key, ordinal]));
                    count += keys.len() as u64;
                }
                if local.len() >= LOCAL_RECORDS {
                    lock(&shared).extend(&mut local)?;
                }
                Ok(())
            })?;
            lock(&shared).extend(&mut local)?;
            let extent = Extent {
                contigs: lengths.len() as u64,
                bases,
            };
            match extent == extents[sample - first] {
                true => Ok((lengths, count)),
                false => Err(IndexError::format("routed sample extent")),
            }
        })
        .collect::<Result<Vec<_>, IndexError>>()?;
    let mut lengths = Vec::with_capacity(starts[starts.len() - 1] as usize);
    for (sample, count) in sketched {
        lengths.extend(sample);
        counts.postings += count;
    }
    counts.contigs += lengths.len() as u64;
    let postings = shared.into_inner().unwrap_or_else(|e| e.into_inner());
    Ok((postings, lengths))
}

/// Fills `keys` with the distinct mixed values below `KEY_LIMIT` of the canonical `k`-mers of
/// `bases`, sorted, then with their smallest other values until it holds `floor`. K-mers with a
/// byte other than A, C, G or T have no value; a sequence without a clean k-mer has no key.
fn sampled_keys(bases: &[u8], k: u32, floor: usize, keys: &mut Vec<u64>) {
    keys.clear();
    let mask = (1u64 << (2 * k)) - 1;
    let mut spare = [u64::MAX; LONG_FLOOR];
    let floor = floor.clamp(1, LONG_FLOOR);
    let (mut forward, mut reverse, mut valid) = (0u64, 0u64, 0u32);
    for &byte in bases {
        let Some(code) = base_code(byte) else {
            valid = 0;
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
        if key < KEY_LIMIT {
            keys.push(key);
        } else if key < spare[floor - 1] && !spare[..floor].contains(&key) {
            let at = spare[..floor].partition_point(|&k| k < key);
            spare.copy_within(at..floor - 1, at + 1);
            spare[at] = key;
        }
    }
    keys.sort_unstable();
    keys.dedup();
    let wanted = floor.saturating_sub(keys.len());
    keys.extend(
        spare
            .into_iter()
            .take(wanted)
            .filter(|&key| key != u64::MAX),
    );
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

/// Adds the votes of the `owners` of one key, sorted, of `count` owners in all: each votes for
/// the longest of them, the lowest on ties, when they come from two samples at least of
/// `starts`, are at most `HOT_OWNERS` and their weight is not zero.
fn vote(
    (owners, count, starts): (&[u32], usize, &[u64]),
    length: &impl Fn(u32) -> u32,
    votes: &mut Runs,
    counts: &mut RouteCounts,
) -> Result<(), IndexError> {
    if count > HOT_OWNERS {
        counts.hot_keys += 1;
        return Ok(());
    }
    let (mut samples, mut copies, mut run, mut end) = (0, 0, 0, 0);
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
    if count < 2 || samples < 2 || weight == 0 {
        return Ok(());
    }
    let leader = (owners.iter().copied())
        .max_by_key(|&ordinal| (length(ordinal), Reverse(ordinal)))
        .unwrap_or_default();
    let encoded = vote_word(1, weight);
    for &ordinal in owners.iter().filter(|&&ordinal| ordinal != leader) {
        votes.push([u64::from(ordinal) << 32 | u64::from(leader), encoded])?;
        counts.votes += 1;
    }
    Ok(())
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
    pairs.sort_unstable();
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
    edges.sort_unstable();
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
    files: Vec<PathBuf>,
    buffer: Vec<[u64; 2]>,
}

impl Runs {
    fn new(stem: PathBuf, limit: usize, coalesce: bool) -> Self {
        Self {
            stem,
            limit,
            coalesce,
            files: Vec::new(),
            buffer: Vec::new(),
        }
    }

    fn push(&mut self, record: [u64; 2]) -> Result<(), IndexError> {
        self.buffer.push(record);
        self.flush_full()
    }

    /// Takes the records of `records`, which is left empty.
    fn extend(&mut self, records: &mut Vec<[u64; 2]>) -> Result<(), IndexError> {
        self.buffer.append(records);
        self.flush_full()
    }

    /// Sorts the buffer, summing vote words of one first word when the runs coalesce.
    fn settle(&mut self) {
        self.buffer.sort_unstable();
        if self.coalesce {
            self.buffer.dedup_by(|next, kept| {
                let same = next[0] == kept[0];
                if same {
                    kept[1] = add_votes(kept[1], next[1]);
                }
                same
            });
        }
    }

    /// Writes a full buffer as one run; a coalesced buffer that shrank to half stays in memory.
    fn flush_full(&mut self) -> Result<(), IndexError> {
        if self.buffer.len() < self.limit {
            return Ok(());
        }
        self.settle();
        if self.coalesce && self.buffer.len() <= self.limit / 2 {
            return Ok(());
        }
        let path = PathBuf::from(format!("{}.{}", self.stem.display(), self.files.len()));
        let mut out =
            BufWriter::with_capacity(1 << 20, std::fs::File::create_new(&path).at(&path)?);
        for record in self.buffer.drain(..) {
            out.write_all(&record[0].to_le_bytes()).at(&path)?;
            out.write_all(&record[1].to_le_bytes()).at(&path)?;
        }
        out.flush().at(&path)?;
        self.files.push(path);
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
            for (at, group) in self.files.chunks(width).enumerate() {
                if let [single] = group {
                    longer.push(single.clone());
                    continue;
                }
                let path = PathBuf::from(format!("{}.{pass}-{at}", self.stem.display()));
                let file = std::fs::File::create_new(&path).at(&path)?;
                let mut out = BufWriter::with_capacity(1 << 20, file);
                for record in Merged::open(group, Vec::new())? {
                    let record = record?;
                    out.write_all(&record[0].to_le_bytes()).at(&path)?;
                    out.write_all(&record[1].to_le_bytes()).at(&path)?;
                }
                out.flush().at(&path)?;
                for read in group {
                    std::fs::remove_file(read).at(read)?;
                }
                longer.push(path);
            }
            (self.files, pass) = (longer, pass + 1);
        }
        self.settle();
        Merged::open(&self.files, std::mem::take(&mut self.buffer))
    }
}

/// A k-way merge of sorted runs; the source past the files is the run in memory.
struct Merged {
    readers: Vec<(BufReader<std::fs::File>, PathBuf)>,
    memory: std::vec::IntoIter<[u64; 2]>,
    heap: BinaryHeap<Reverse<([u64; 2], usize)>>,
}

impl Merged {
    /// The merge of the sorted runs at `files` and the sorted run `memory`.
    fn open(files: &[PathBuf], memory: Vec<[u64; 2]>) -> Result<Self, IndexError> {
        let mut readers = Vec::with_capacity(files.len());
        for path in files {
            let file = std::fs::File::open(path).at(path)?;
            readers.push((BufReader::with_capacity(64 << 10, file), path.clone()));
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
        let Some((reader, path)) = self.readers.get_mut(source) else {
            return Ok(self.memory.next());
        };
        // Only a run that ends between records ends cleanly.
        if reader.fill_buf().at(path)?.is_empty() {
            return Ok(None);
        }
        let mut bytes = [0u8; 16];
        match reader.read_exact(&mut bytes) {
            Ok(()) => {
                let word = |at: usize| {
                    u64::from_le_bytes(bytes[at..at + 8].try_into().unwrap_or_default())
                };
                Ok(Some([word(0), word(8)]))
            }
            Err(error) if error.kind() == std::io::ErrorKind::UnexpectedEof => Err(
                IndexError::format(format!("{}: a run ends inside a record", path.display())),
            ),
            Err(error) => Err(error).at(path),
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
}
