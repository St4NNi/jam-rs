//! Sequence-only shard plans: content profiles, neighbours from bounded inverted lists, groups
//! grown by shared bases, and minimax contiguous cuts on predicted bytes and seed locations.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

// No name, path, label or input place informs a plan: ties fall to a digest of the sequence, and
// only identical sequences fall back to their input place.

use super::order::mix_key;
use crate::radix::sort_u64;
use rayon::prelude::*;
use std::cmp::Reverse;
use std::collections::BinaryHeap;
use std::ops::Range;

/// Bits of a posting that name its owner; the 40 bits above them hold the key.
const OWNER_BITS: u32 = 24;
/// Owners that one inverted index holds at most.
const MAX_OWNERS: usize = 1 << OWNER_BITS;
/// Keys that one owner probes at most: its rarest shared ones.
const MAX_PROBES: usize = 64;
/// Owners that one probe visits at most, an even sample of a longer list, so a key common to
/// many owners costs bounded work.
const MAX_VISITS: usize = 64;
/// Candidates per owner, by weighted shared probes, that are scored in full.
const MAX_CANDIDATES: usize = 8;
/// Keys of more owners are universal, such as repeats and conserved genes: they find nothing.
const HOT_OWNERS: usize = 1 << 15;
/// Postings `(key, owner)` packed into words and sorted, with a directory of the top key bits,
/// so a lookup reads one directory word and a short run. Keys are mixed again first, so keys
/// from any part of the hash space spread evenly.
struct Inverted {
    postings: Vec<u64>,
    directory: Vec<u32>,
    shift: u32,
}

impl Inverted {
    /// The index of the keys of `owners` owners; an owner's repeated key counts once. None when
    /// the owners or postings do not fit the packed words.
    fn new<'a>(owners: usize, keys_of: impl Fn(usize) -> &'a [u64] + Sync) -> Option<Self> {
        if owners > MAX_OWNERS {
            return None;
        }
        let mut postings: Vec<u64> = (0..owners)
            .into_par_iter()
            .flat_map_iter(|owner| {
                let keys = keys_of(owner).iter();
                keys.map(move |&hash| packed_key(hash) << OWNER_BITS | owner as u64)
            })
            .collect();
        if postings.len() >= u32::MAX as usize {
            return None;
        }
        sort_u64(&mut postings);
        postings.dedup();
        // About four postings per directory slot.
        let bits = (usize::BITS - postings.len().leading_zeros()).saturating_sub(2);
        let bits = bits.clamp(1, 30);
        let shift = u64::BITS - bits;
        let mut directory = vec![0u32; (1 << bits) + 1];
        let mut at = 0usize;
        for (slot, start) in directory.iter_mut().enumerate() {
            while at < postings.len() && ((postings[at] >> shift) as usize) < slot {
                at += 1;
            }
            *start = at as u32;
        }
        Some(Self {
            postings,
            directory,
            shift,
        })
    }

    /// The postings of `hash`, by owner.
    fn run(&self, hash: u64) -> Range<usize> {
        let key = packed_key(hash);
        let first = key << OWNER_BITS;
        let slot = (first >> self.shift) as usize;
        let (start, end) = (
            self.directory[slot] as usize,
            self.directory[slot + 1] as usize,
        );
        let span = &self.postings[start..end];
        let low = span.partition_point(|&posting| posting < first);
        let high = low + span[low..].partition_point(|&posting| posting >> OWNER_BITS == key);
        start + low..start + high
    }
}

/// The 40-bit key of a hash in the postings.
#[inline]
fn packed_key(hash: u64) -> u64 {
    mix_key(hash) >> OWNER_BITS
}

/// The owner of a posting.
#[inline]
fn owner_of(posting: u64) -> u32 {
    (posting & ((1 << OWNER_BITS) - 1)) as u32
}

/// A key that one owner probes: how many owners hold it, its window, its hash and its postings.
struct Probe {
    owners: usize,
    window: u32,
    hash: u64,
    run: Range<usize>,
}

/// Per-thread buffers of neighbour lookups.
struct Lookup {
    counts: Vec<u32>,
    touched: Vec<u32>,
    probes: Vec<Probe>,
    taken: Vec<bool>,
    windows: Vec<u32>,
}

impl Lookup {
    fn new(owners: usize) -> Self {
        Self {
            counts: vec![0; owners],
            touched: Vec::new(),
            probes: Vec::new(),
            taken: Vec::new(),
            windows: Vec::new(),
        }
    }

    /// The owners that share the most informative keys `keys` (with their `windows`) of
    /// `owner`, at most `MAX_CANDIDATES`, ties to the lowest owner.
    fn nearest(
        &mut self,
        index: &Inverted,
        owner: u32,
        keys: &[u64],
        windows: Option<&[u32]>,
        out: &mut Vec<u32>,
    ) {
        self.choose_probes(index, keys, windows);
        for (probe, _) in (self.probes.iter())
            .zip(&self.taken)
            .filter(|(_, taken)| **taken)
        {
            let run = &index.postings[probe.run.clone()];
            // Rarer keys weigh more: 15 for a key of two owners, 1 from 32,768.
            let weight = 16 - probe.owners.ilog2().min(15);
            let step = run.len().div_ceil(MAX_VISITS);
            let offset = (mix_key(probe.hash ^ u64::from(owner)) % step as u64) as usize;
            for other in run[offset..].iter().step_by(step).map(|&p| owner_of(p)) {
                if other != owner {
                    let count = &mut self.counts[other as usize];
                    if *count == 0 {
                        self.touched.push(other);
                    }
                    *count += weight;
                }
            }
        }
        out.clear();
        out.extend_from_slice(&self.touched);
        let counts = &self.counts;
        let key = |&other: &u32| (Reverse(counts[other as usize]), other);
        if out.len() > MAX_CANDIDATES {
            out.select_nth_unstable_by_key(MAX_CANDIDATES, key);
            out.truncate(MAX_CANDIDATES);
        }
        out.sort_unstable_by_key(key);
        for &other in &self.touched {
            self.counts[other as usize] = 0;
        }
        self.touched.clear();
    }

    /// Marks up to `MAX_PROBES` keys that other owners share, rarest first: first one per
    /// window, so the witnesses of every part of a mosaic look up its relatives, then the rest.
    fn choose_probes(&mut self, index: &Inverted, keys: &[u64], windows: Option<&[u32]>) {
        self.probes.clear();
        for (at, &hash) in keys.iter().enumerate() {
            let run = index.run(hash);
            if (2..=HOT_OWNERS).contains(&run.len()) {
                self.probes.push(Probe {
                    owners: run.len(),
                    window: windows.map_or(0, |windows| windows[at]),
                    hash,
                    run,
                });
            }
        }
        self.probes
            .sort_unstable_by_key(|probe| (probe.owners, packed_key(probe.hash)));
        self.taken.clear();
        self.taken.resize(self.probes.len(), false);
        let mut chosen = 0;
        if windows.is_some() {
            self.windows.clear();
            for (probe, taken) in self.probes.iter().zip(self.taken.iter_mut()) {
                if chosen == MAX_PROBES {
                    break;
                }
                if !self.windows.contains(&probe.window) {
                    self.windows.push(probe.window);
                    (*taken, chosen) = (true, chosen + 1);
                }
            }
        }
        for taken in self.taken.iter_mut().filter(|taken| !**taken) {
            if chosen == MAX_PROBES {
                break;
            }
            (*taken, chosen) = (true, chosen + 1);
        }
    }
}

/// Scored edges between owners: per owner its neighbours and the score of each pair, best
/// first, the lowest neighbour on ties.
pub(crate) struct Links {
    starts: Vec<usize>,
    edges: Vec<(u32, u64)>,
}

impl Links {
    /// The neighbours of `owner` with their scores.
    pub(crate) fn of(&self, owner: u32) -> &[(u32, u64)] {
        &self.edges[self.starts[owner as usize]..self.starts[owner as usize + 1]]
    }
}

/// The edges of `owners` owners: each looks up candidates by its keys (and their windows) in
/// one inverted index, and `score` scores each pair, the lower owner first; zero is no edge.
pub(crate) fn link_owners<'a>(
    owners: usize,
    keys_of: impl Fn(usize) -> &'a [u64] + Sync,
    windows_of: impl Fn(usize) -> Option<&'a [u32]> + Sync,
    score: impl Fn(u32, u32) -> u64 + Sync,
) -> Links {
    let mut pairs: Vec<(u32, u32, u64)> = match Inverted::new(owners, &keys_of) {
        Some(index) => (0..owners as u32)
            .into_par_iter()
            .map_init(
                || (Lookup::new(owners), Vec::new()),
                |(lookup, found), owner| {
                    let (keys, windows) = (keys_of(owner as usize), windows_of(owner as usize));
                    lookup.nearest(&index, owner, keys, windows, found);
                    (found.iter())
                        .map(|&other| (owner.min(other), owner.max(other)))
                        .map(|(low, high)| (low, high, score(low, high)))
                        .filter(|&(.., score)| score > 0)
                        .collect::<Vec<_>>()
                },
            )
            .flatten_iter()
            .collect(),
        None => Vec::new(),
    };
    pairs.par_sort_unstable();
    pairs.dedup();
    let mut starts = vec![0usize; owners + 1];
    for &(low, high, _) in &pairs {
        starts[low as usize + 1] += 1;
        starts[high as usize + 1] += 1;
    }
    for owner in 0..owners {
        starts[owner + 1] += starts[owner];
    }
    let mut fill = starts.clone();
    let mut edges = vec![(0u32, 0u64); pairs.len() * 2];
    for &(low, high, score) in &pairs {
        for (from, to) in [(low, high), (high, low)] {
            edges[fill[from as usize]] = (to, score);
            fill[from as usize] += 1;
        }
    }
    for owner in 0..owners {
        let list = &mut edges[starts[owner]..starts[owner + 1]];
        list.sort_unstable_by_key(|&(other, score)| (Reverse(score), other));
    }
    Links { starts, edges }
}

/// Bases and entries of one grown group at most.
#[derive(Clone, Copy, Debug)]
pub(crate) struct GroupCaps {
    pub(crate) bases: u64,
    pub(crate) entries: u64,
}

/// Orders owners as grown groups: a group starts at the best neighbour of the group before, else
/// at the first unplaced owner of `seeds`, and takes the unplaced owner with the best score to any
/// member while `caps` hold. Returns each owner with that score, zero for a fresh start.
pub(crate) fn grow_groups(
    links: &Links,
    sizes: &[(u64, u64)],
    seeds: impl IntoIterator<Item = u32>,
    caps: GroupCaps,
) -> Vec<(u32, u64)> {
    let owners = sizes.len();
    let mut seeds = seeds.into_iter();
    let (mut placed, mut gain) = (vec![false; owners], vec![0u64; owners]);
    let (mut touched, mut frontier) = (Vec::new(), BinaryHeap::new());
    let mut order = Vec::with_capacity(owners);
    let mut carry: Option<(u32, u64)> = None;
    while order.len() < owners {
        let start = match carry.take() {
            Some(start) => start,
            None => match seeds.by_ref().find(|&seed| !placed[seed as usize]) {
                Some(seed) => (seed, 0),
                None => break,
            },
        };
        for &owner in &touched {
            gain[owner as usize] = 0;
        }
        touched.clear();
        frontier.clear();
        let (mut bases, mut entries) = (0u64, 0u64);
        let mut next = Some(start);
        while let Some((owner, link)) = next.take() {
            placed[owner as usize] = true;
            order.push((owner, link));
            bases += sizes[owner as usize].0;
            entries += sizes[owner as usize].1;
            for &(other, score) in links.of(owner) {
                let at = other as usize;
                if !placed[at] && score > gain[at] {
                    if gain[at] == 0 {
                        touched.push(other);
                    }
                    gain[at] = score;
                    frontier.push((score, Reverse(other)));
                }
            }
            while let Some((score, Reverse(other))) = frontier.pop() {
                let at = other as usize;
                if placed[at] || gain[at] != score {
                    continue;
                }
                let fits =
                    bases + sizes[at].0 <= caps.bases && entries + sizes[at].1 <= caps.entries;
                match fits {
                    true => next = Some((other, score)),
                    false => carry = Some((other, score)),
                }
                break;
            }
        }
    }
    order
}

/// The loads that a shard sums for each of its entries: predicted bytes and seed locations.
pub(crate) type Load = [u64; 2];

/// Fixed-point unit of a share of the even load of a shard.
const SHARE_ONE: u128 = 1 << 20;
/// Share of the even load by which a cut may stray from the most even cut there to cut a weak
/// link instead.
const CUT_SLACK: u128 = SHARE_ONE / 20;

/// Cuts entries with `loads`, in order, into `shards` contiguous non-empty groups whose largest
/// load relative to its total is smallest, each load also within `caps`. Among cuts that keep it,
/// each cut is near the even share and then at the weakest link, `links[p]` joining `p - 1` to `p`.
pub(crate) fn balanced_cut(
    loads: &[Load],
    links: &[u64],
    shards: usize,
    caps: Load,
) -> Vec<Range<usize>> {
    let entries = loads.len();
    let mut prefix = vec![[0u128; 2]; entries + 1];
    for (at, load) in loads.iter().enumerate() {
        for side in 0..2 {
            prefix[at + 1][side] = prefix[at][side] + u128::from(load[side]);
        }
    }
    let totals = prefix[entries];
    // The level is the limit of the larger load; the other load takes the same share of its total,
    // so the search runs on whole units of one load and is exact when only one load counts.
    let (big, small) = if totals[0] >= totals[1] {
        (0, 1)
    } else {
        (1, 0)
    };
    let limits_at = |level: u128| -> [u128; 2] {
        let mut limits = [0u128; 2];
        limits[big] = level.min(u128::from(caps[big]));
        limits[small] = match totals[big] {
            0 => u128::from(caps[small]),
            total => (level.saturating_mul(totals[small]) / total).min(u128::from(caps[small])),
        };
        limits
    };
    let reach = |limits: [u128; 2]| far_ends(&prefix, limits);
    let groups = |far: &[usize]| {
        let (mut start, mut count) = (0, 0);
        while start < entries {
            (start, count) = (far[start], count + 1);
        }
        count
    };
    let mut low = 0u128;
    for load in loads {
        low = low.max(u128::from(load[big]));
        if totals[small] > 0 {
            let share = u128::from(load[small]).saturating_mul(totals[big]);
            low = low.max(share.div_ceil(totals[small]));
        }
    }
    let mut high = totals[big].max(low);
    let mut shards = shards.clamp(1, entries.max(1));
    let widest = groups(&reach(limits_at(high)));
    if widest > shards {
        shards = widest;
    }
    while low < high {
        let middle = low + (high - low) / 2;
        match groups(&reach(limits_at(middle))) <= shards {
            true => high = middle,
            false => low = middle + 1,
        }
    }
    let far = reach(limits_at(low));
    let mut need = vec![0usize; entries + 1];
    for start in (0..entries).rev() {
        need[start] = 1 + need[far[start]];
    }
    let mut ranges = Vec::with_capacity(shards);
    let mut start = 0;
    for done in 0..shards - 1 {
        let (remaining, rest) = (shards - done, shards - done - 1);
        let last = far[start].min(entries - rest);
        let first = start + 1 + need[start + 1..=last].partition_point(|&count| count > rest);
        let fair = [0, 1].map(|side| (totals[side] - prefix[start][side]) / remaining as u128);
        let error = |end: usize| {
            (0..2)
                .filter(|&side| fair[side] > 0)
                .map(|side| {
                    let load = prefix[end][side] - prefix[start][side];
                    load.abs_diff(fair[side]) * SHARE_ONE / fair[side]
                })
                .max()
                .unwrap_or(0)
        };
        let best = (first..=last).map(error).min().unwrap_or(0);
        let end = (first..=last)
            .filter(|&end| error(end) <= best + CUT_SLACK)
            .min_by_key(|&end| (links[end], error(end), end))
            .unwrap_or(last);
        ranges.push(start..end);
        start = end;
    }
    ranges.push(start..entries);
    ranges
}

/// For each start, the end of the longest group from it within `limits`. One entry always fits,
/// so an entry larger than a cap takes a shard of its own.
fn far_ends(prefix: &[[u128; 2]], limits: [u128; 2]) -> Vec<usize> {
    let entries = prefix.len() - 1;
    let mut far = vec![0usize; entries];
    let mut end = 0;
    for start in 0..entries {
        end = end.max(start + 1);
        let fits =
            |end: usize| (0..2).all(|side| prefix[end][side] - prefix[start][side] <= limits[side]);
        while end < entries && fits(end + 1) {
            end += 1;
        }
        far[start] = end;
    }
    far
}

/// Bases and entries of one group of records at most: the caps of one pack of a build.
pub(crate) const GROUP_BASES: u64 = 32_000_000;
pub(crate) const GROUP_ENTRIES: u64 = 1_024;
/// Hashes two ascending lists share.
pub(crate) fn shared_count(a: &[u64], b: &[u64]) -> u64 {
    let (mut left, mut right, mut shared) = (0, 0, 0);
    while left < a.len() && right < b.len() {
        match a[left].cmp(&b[right]) {
            std::cmp::Ordering::Less => left += 1,
            std::cmp::Ordering::Greater => right += 1,
            std::cmp::Ordering::Equal => (left, right, shared) = (left + 1, right + 1, shared + 1),
        }
    }
    shared
}

#[cfg(test)]
#[path = "partition_tests.rs"]
mod tests;
