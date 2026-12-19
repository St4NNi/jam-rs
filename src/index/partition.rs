//! Sequence-only shard plans: content profiles, neighbours from bounded inverted lists, groups
//! grown by shared bases, and minimax contiguous cuts on predicted bytes and seed locations.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

// No name, path, label or input place informs a plan: ties fall to a digest of the sequence, and
// only identical sequences fall back to their input place.

use super::order::mix_key;
use super::{AtPath, IndexError};
use crate::radix::sort_u64;
use crate::seeds::base_code;
use rayon::prelude::*;
use serde::de::DeserializeOwned;
use serde::{Deserialize, Serialize};
use std::cmp::Reverse;
use std::collections::BinaryHeap;
use std::io::{BufReader, BufWriter, Read, Write};
use std::ops::Range;
use std::path::{Path, PathBuf};
use std::time::Instant;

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
/// Fixed-point unit of containments.
const SCORE_ONE: u64 = 1 << 16;
/// Shared sampled keys that make two entries related: one alone may be chance.
const MIN_SHARED: u64 = 2;

/// Postings `(key, owner)` packed into words and sorted, with a directory of the top key bits,
/// so a lookup reads one directory word and a short run. Keys are mixed again first, so keys
/// from any part of the hash space spread evenly.
struct Inverted {
    postings: Vec<u64>,
    directory: Vec<u32>,
    shift: u32,
}

impl Inverted {
    /// The index of the keys of `owners` owners; an owner's repeated key counts once. Fails
    /// before it holds a posting when the owners or postings do not fit the packed words.
    fn new<'a>(
        owners: usize,
        keys_of: impl Fn(usize) -> &'a [u64] + Sync,
    ) -> Result<Self, IndexError> {
        if owners > MAX_OWNERS {
            return Err(IndexError::Input(format!(
                "{owners} entries pass the {MAX_OWNERS} of one inverted index"
            )));
        }
        let total: usize = (0..owners)
            .into_par_iter()
            .map(|owner| keys_of(owner).len())
            .sum();
        if total >= u32::MAX as usize {
            return Err(IndexError::Input(format!(
                "{total} keys pass the {} postings of one inverted index",
                u32::MAX
            )));
        }
        let mut postings: Vec<u64> = Vec::with_capacity(total);
        postings.par_extend((0..owners).into_par_iter().flat_map_iter(|owner| {
            let keys = keys_of(owner).iter();
            keys.map(move |&hash| packed_key(hash) << OWNER_BITS | owner as u64)
        }));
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
        Ok(Self {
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

/// As [`try_link_owners`], with no edges when the keys do not fit one inverted index: build
/// orders then lose only their hints.
pub(crate) fn link_owners<'a>(
    owners: usize,
    keys_of: impl Fn(usize) -> &'a [u64] + Sync,
    windows_of: impl Fn(usize) -> Option<&'a [u32]> + Sync,
    score: impl Fn(u32, u32) -> u64 + Sync,
) -> Links {
    try_link_owners(owners, keys_of, windows_of, score).unwrap_or_else(|_| Links {
        starts: vec![0; owners + 1],
        edges: Vec::new(),
    })
}

/// The edges of `owners` owners: each looks up candidates by its keys (and their windows) in
/// one inverted index, and `score` scores each pair, the lower owner first; zero is no edge.
/// Fails when the keys do not fit one inverted index.
pub(crate) fn try_link_owners<'a>(
    owners: usize,
    keys_of: impl Fn(usize) -> &'a [u64] + Sync,
    windows_of: impl Fn(usize) -> Option<&'a [u32]> + Sync,
    score: impl Fn(u32, u32) -> u64 + Sync,
) -> Result<Links, IndexError> {
    let index = Inverted::new(owners, &keys_of)?;
    let mut pairs: Vec<(u32, u32, u64)> = (0..owners as u32)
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
        .collect();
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
    Ok(Links { starts, edges })
}

/// Bases and entries of one grown group at most.
#[derive(Clone, Copy, Debug)]
pub(crate) struct GroupCaps {
    pub(crate) bases: u64,
    pub(crate) entries: u64,
}

/// The order of [`grow_counted`] alone.
pub(crate) fn grow_groups(
    links: &Links,
    sizes: &[(u64, u64)],
    seeds: impl IntoIterator<Item = u32>,
    caps: GroupCaps,
) -> Vec<(u32, u64)> {
    grow_counted(links, sizes, seeds, caps).order
}

/// Owners in grown order with the score that placed each, and the number of groups: a group
/// that starts past a full one keeps its positive score, so zero scores undercount them.
pub(crate) struct Grown {
    pub(crate) order: Vec<(u32, u64)>,
    pub(crate) groups: usize,
}

/// Orders owners as grown groups: a group starts at the best neighbour of the group before, else
/// at the first unplaced owner of `seeds`, and takes the unplaced owner with the best score to any
/// member while `caps` hold. Returns each owner with that score, zero for a fresh start.
pub(crate) fn grow_counted(
    links: &Links,
    sizes: &[(u64, u64)],
    seeds: impl IntoIterator<Item = u32>,
    caps: GroupCaps,
) -> Grown {
    let owners = sizes.len();
    let mut seeds = seeds.into_iter();
    let (mut placed, mut gain) = (vec![false; owners], vec![0u64; owners]);
    let (mut touched, mut frontier) = (Vec::new(), BinaryHeap::new());
    let (mut order, mut groups) = (Vec::with_capacity(owners), 0);
    let mut carry: Option<(u32, u64)> = None;
    while order.len() < owners {
        let start = match carry.take() {
            Some(start) => start,
            None => match seeds.by_ref().find(|&seed| !placed[seed as usize]) {
                Some(seed) => (seed, 0),
                None => break,
            },
        };
        groups += 1;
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
    Grown { order, groups }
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

/// Bases of one profile key, a canonical k-mer.
const KEY_BASES: u32 = 21;
/// Hashes of the bottom sketch of a whole sample, which scores its pairs.
const SAMPLE_HASHES: usize = 1_024;
/// Smallest hashes of a sample that find its neighbours.
const SAMPLE_PROBES: usize = 128;
/// Hashes of the bottom sketch of a single record.
const RECORD_HASHES: usize = 256;
/// A record keeps as witnesses its k-mer hashes below this, one in 256 wherever they lie, so a
/// cassette of 2 kb inside a long plasmid still shares several with its other carriers.
const WITNESS_LIMIT: u64 = u64::MAX / 256;
/// Bases one witness stands for, and bases of one witness window as a power of two.
const WITNESS_BASES: u64 = 256;
const WINDOW_BITS: u32 = 10;
/// Seed windows of the default sample and singleton builds, with about 2 / (w + 1) seed
/// locations per k-mer.
const SAMPLE_WINDOW: u64 = 90;
const RECORD_WINDOW: u64 = 8;
/// Predicted index bytes per seed location and per contig, beside two bits per base.
const LOCATION_BYTES: u64 = 4;
const CONTIG_BYTES: u64 = 16;
/// Bases and entries of one group of records at most: the caps of one pack of a build.
pub(crate) const GROUP_BASES: u64 = 32_000_000;
pub(crate) const GROUP_ENTRIES: u64 = 1_024;
/// Bytes of records that are profiled at once.
const ROUND_BYTES: usize = 64 << 20;
/// Odd multiplier of the polynomial content hash of a record.
const CONTENT_MULTIPLIER: u64 = 0x9e37_79b9_7f4a_7c15;

/// What a plan knows of one entry, from its sequence alone.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub(crate) struct Profile {
    pub(crate) bases: u64,
    pub(crate) contigs: u64,
    /// Canonical k-mers of A, C, G and T only.
    pub(crate) kmers: u64,
    /// Digest of the content, the same under any names, strands and record order.
    pub(crate) digest: u64,
    /// Bottom sketch of the k-mer hashes, ascending.
    pub(crate) sketch: Vec<u64>,
    /// Witnesses of a record, ascending, and the window of the first place of each.
    pub(crate) witnesses: Vec<u64>,
    pub(crate) windows: Vec<u32>,
}

impl Profile {
    /// Predicted index bytes and seed locations of the entry in a build with seed windows of
    /// `window` k-mers.
    pub(crate) fn load(&self, window: u64) -> Load {
        let locations = self.kmers * 2 / (window + 1);
        let sequence = self.bases.div_ceil(4) + self.contigs * CONTIG_BYTES;
        [sequence + locations * LOCATION_BYTES, locations]
    }
}

/// Builds the profile of one entry from its records, one after another.
pub(crate) struct Profiler {
    profile: Profile,
    capacity: usize,
    found: Option<Vec<(u64, u32)>>,
}

impl Profiler {
    /// A profiler of a whole sample, or of a record with witnesses.
    pub(crate) fn new(records: bool) -> Self {
        Self {
            profile: Profile::default(),
            capacity: if records {
                RECORD_HASHES
            } else {
                SAMPLE_HASHES
            },
            found: records.then(Vec::new),
        }
    }

    /// Adds the k-mers of one record; a byte other than A, C, G or T breaks k-mers.
    pub(crate) fn add(&mut self, sequence: &[u8]) {
        let mask = (1u64 << (2 * KEY_BASES)) - 1;
        let (mut forward, mut reverse, mut valid) = (0u64, 0u64, 0u32);
        let (mut sum, mut other) = (0u64, 0u64);
        // Hashes of all bases on each strand, any other byte as N, so records without k-mers
        // still differ by content.
        let (mut ahead, mut behind, mut power) = (0u64, 0u64, 1u64);
        let offset = self.profile.bases;
        let mut limit = self.threshold();
        for (at, &byte) in sequence.iter().enumerate() {
            let code = base_code(byte);
            let (symbol, flipped) = code.map_or((5, 5), |code| (1 + code, 4 - code));
            ahead = ahead
                .wrapping_mul(CONTENT_MULTIPLIER)
                .wrapping_add(u64::from(symbol));
            behind = behind.wrapping_add(u64::from(flipped).wrapping_mul(power));
            power = power.wrapping_mul(CONTENT_MULTIPLIER);
            let Some(code) = code else {
                (valid, other) = (0, other + 1);
                continue;
            };
            let code = u64::from(code);
            forward = ((forward << 2) | code) & mask;
            reverse = (reverse >> 2) | ((3 - code) << (2 * (KEY_BASES - 1)));
            valid = valid.saturating_add(1);
            if valid < KEY_BASES {
                continue;
            }
            let hash = mix_key(forward.min(reverse));
            self.profile.kmers += 1;
            sum = sum.wrapping_add(hash);
            if hash < limit {
                let sketch = &mut self.profile.sketch;
                if let Err(place) = sketch.binary_search(&hash) {
                    sketch.insert(place, hash);
                    sketch.truncate(self.capacity);
                    limit = self.threshold();
                }
            }
            if let Some(found) = &mut self.found
                && hash < WITNESS_LIMIT
            {
                let start = offset + at as u64 + 1 - u64::from(KEY_BASES);
                found.push((hash, (start >> WINDOW_BITS) as u32));
            }
        }
        let length = sequence.len() as u64;
        let content = mix_key(ahead).min(mix_key(behind));
        let record = mix_key(sum ^ mix_key(length) ^ mix_key(other).rotate_left(17))
            ^ content.rotate_left(31);
        self.profile.digest = self.profile.digest.wrapping_add(mix_key(record));
        self.profile.bases += length;
        self.profile.contigs += 1;
    }

    /// Hashes below this may enter the sketch.
    fn threshold(&self) -> u64 {
        match self.profile.sketch.len() < self.capacity {
            true => u64::MAX,
            false => self.profile.sketch[self.capacity - 1],
        }
    }

    /// The profile. A record without witnesses keeps its smallest hash as one, which finds
    /// equal copies but no containment.
    pub(crate) fn finish(mut self) -> Profile {
        if let Some(mut found) = self.found.take() {
            found.sort_unstable();
            found.dedup_by_key(|&mut (hash, _)| hash);
            if let (true, Some(&least)) = (found.is_empty(), self.profile.sketch.first()) {
                found.push((least, 0));
            }
            (self.profile.witnesses, self.profile.windows) = found.into_iter().unzip();
        }
        self.profile.digest = mix_key(self.profile.digest ^ self.profile.bases);
        self.profile
    }
}

/// Where a planned entry comes from: its input file, and for records its place and name there.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct Source {
    pub file: usize,
    pub record: usize,
    pub name: String,
}

/// Profiles the inputs, each file an entry, or with `records` each record, read in rounds.
pub(crate) fn profile_inputs(
    paths: &[PathBuf],
    records: bool,
) -> Result<Vec<(Source, Profile)>, IndexError> {
    if !records {
        return (paths.par_iter().enumerate())
            .map(|(file, path)| {
                let mut profiler = Profiler::new(false);
                read_records(path, |_, sequence| {
                    profiler.add(sequence);
                    Ok(())
                })?;
                let name = String::new();
                Ok((
                    Source {
                        file,
                        record: 0,
                        name,
                    },
                    profiler.finish(),
                ))
            })
            .collect();
    }
    let mut profiled = Vec::new();
    let (mut round, mut bytes) = (Vec::new(), 0usize);
    let run = |round: &mut Vec<(Source, Vec<u8>)>, profiled: &mut Vec<(Source, Profile)>| {
        let done: Vec<_> = (round.par_drain(..))
            .map(|(source, sequence)| {
                let mut profiler = Profiler::new(true);
                profiler.add(&sequence);
                (source, profiler.finish())
            })
            .collect();
        profiled.extend(done);
    };
    for (file, path) in paths.iter().enumerate() {
        let mut record = 0;
        read_records(path, |name, sequence| {
            let name = String::from_utf8_lossy(name).into_owned();
            round.push((Source { file, record, name }, sequence.to_vec()));
            (record, bytes) = (record + 1, bytes + sequence.len());
            if bytes >= ROUND_BYTES {
                bytes = 0;
                run(&mut round, &mut profiled);
            }
            Ok(())
        })?;
    }
    run(&mut round, &mut profiled);
    Ok(profiled)
}

/// Calls `visit(name, sequence)` for every record of a FASTA or FASTQ file.
fn read_records(
    path: &Path,
    mut visit: impl FnMut(&[u8], &[u8]) -> Result<(), IndexError>,
) -> Result<(), IndexError> {
    let failed =
        |error: &dyn std::fmt::Display| IndexError::Input(format!("{}: {error}", path.display()));
    let mut reader = match needletail::parse_fastx_file(path) {
        Ok(reader) => reader,
        Err(error) if error.kind == needletail::errors::ParseErrorKind::EmptyFile => {
            return Ok(());
        }
        Err(error) => return Err(failed(&error)),
    };
    while let Some(record) = reader.next() {
        let record = record.map_err(|error| failed(&error))?;
        let name = record.id().split(u8::is_ascii_whitespace).next();
        visit(name.unwrap_or_default(), &record.seq())?;
    }
    Ok(())
}

/// How a plan splits its entries: into this many shards, or into shards of at most this many
/// predicted bytes each, as few as the order allows.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PartitionSplit {
    Shards(usize),
    Bytes(u64),
}

/// The plan of profiled entries: their order, the link of each to the entries before it, their
/// loads, and the shards as ranges of the order.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct ShardPlan {
    /// Entries, by their place in the input, in planned order.
    pub(crate) order: Vec<u32>,
    /// Score that placed each entry after the ones before it; zero starts a fresh group.
    pub(crate) links: Vec<u64>,
    pub(crate) loads: Vec<Load>,
    pub(crate) shards: Vec<Range<usize>>,
    /// Pairs of related entries that the plan found, and the groups grown from them.
    pub(crate) edges: usize,
    pub(crate) groups: usize,
}

/// Plans `profiles`, of records or whole samples: entries rank by content digest, related ones
/// grow groups together, and a minimax cut on bytes and seed locations makes the shards.
pub(crate) fn plan_profiles(
    profiles: &[Profile],
    records: bool,
    split: PartitionSplit,
) -> Result<ShardPlan, IndexError> {
    let entries = profiles.len();
    if entries == 0 {
        return Err(IndexError::Input("the inputs hold no entries".into()));
    }
    if entries > MAX_OWNERS {
        return Err(IndexError::Input(format!(
            "a plan holds at most {MAX_OWNERS} entries"
        )));
    }
    let mut by_rank: Vec<u32> = (0..entries as u32).collect();
    by_rank.sort_unstable_by_key(|&entry| (profiles[entry as usize].digest, entry));
    let ranked = |rank: usize| &profiles[by_rank[rank] as usize];
    let keys_of = |rank: usize| {
        let profile = ranked(rank);
        match records {
            true => &profile.witnesses[..],
            false => &profile.sketch[..SAMPLE_PROBES.min(profile.sketch.len())],
        }
    };
    let windows_of = |rank: usize| records.then(|| &ranked(rank).windows[..]);
    let capacity = if records {
        RECORD_HASHES
    } else {
        SAMPLE_HASHES
    };
    let score = |low: u32, high: u32| {
        pair_score(
            ranked(low as usize),
            ranked(high as usize),
            records,
            capacity,
        )
    };
    let links = try_link_owners(entries, keys_of, windows_of, score)?;
    let window = if records {
        RECORD_WINDOW
    } else {
        SAMPLE_WINDOW
    };
    let ranked_loads: Vec<Load> = (0..entries).map(|rank| ranked(rank).load(window)).collect();
    let (count, caps) = match split {
        PartitionSplit::Shards(count) if count == 0 || count > entries => {
            return Err(IndexError::Input(format!(
                "the shard count must be 1 to {entries}, the entries of the inputs"
            )));
        }
        PartitionSplit::Bytes(0) => {
            return Err(IndexError::Input(
                "the shard bytes must be at least 1".into(),
            ));
        }
        PartitionSplit::Shards(count) => (count, [u64::MAX; 2]),
        PartitionSplit::Bytes(bytes) => {
            let total: u64 = ranked_loads.iter().map(|load| load[0]).sum();
            (total.div_ceil(bytes).max(1) as usize, [bytes, u64::MAX])
        }
    };
    // Groups stay well below a shard, so cuts can fall between them.
    let total_bases: u64 = profiles.iter().map(|profile| profile.bases).sum();
    let mut group_bases = (total_bases / (4 * count as u64)).max(1);
    if records {
        group_bases = group_bases.min(GROUP_BASES);
    }
    let caps_of = GroupCaps {
        bases: group_bases,
        entries: GROUP_ENTRIES,
    };
    let sizes: Vec<(u64, u64)> = (0..entries).map(|rank| (ranked(rank).bases, 1)).collect();
    let Grown {
        order: grown,
        groups,
    } = grow_counted(&links, &sizes, 0..entries as u32, caps_of);
    let order: Vec<u32> = grown
        .iter()
        .map(|&(rank, _)| by_rank[rank as usize])
        .collect();
    let chain: Vec<u64> = grown.iter().map(|&(_, link)| link).collect();
    let loads: Vec<Load> = (grown.iter())
        .map(|&(rank, _)| ranked_loads[rank as usize])
        .collect();
    let count = match split {
        PartitionSplit::Shards(_) => count,
        PartitionSplit::Bytes(bytes) => greedy_shards(&loads, bytes),
    };
    let shards = balanced_cut(&loads, &chain, count.min(entries), caps);
    Ok(ShardPlan {
        order,
        links: chain,
        loads,
        shards,
        edges: links.edges.len() / 2,
        groups,
    })
}

/// Shards that entries with `loads`, in order, need at `bytes` predicted bytes each; a larger
/// entry takes one alone.
fn greedy_shards(loads: &[Load], bytes: u64) -> usize {
    let (mut count, mut held) = (0, None::<u64>);
    for load in loads {
        held = match held {
            Some(sum) if sum + load[0] <= bytes => Some(sum + load[0]),
            _ => {
                count += 1;
                Some(load[0])
            }
        };
    }
    count
}

/// How much storing two entries together saves, as estimated shared bases weighted by how they
/// overlap: by Jaccard for samples, so reciprocal neighbours come first, and by the containment
/// `C = I / min(a, b)` for records, with the bases their shared witnesses span.
fn pair_score(a: &Profile, b: &Profile, records: bool, capacity: usize) -> u64 {
    let overlap = sketch_overlap(a, b, capacity);
    let weigh = |bases: u64, share: u64| (u128::from(bases) * u128::from(share)) >> 16;
    if !records {
        return overlap.map_or(0, |found| weigh(found.shared, found.jaccard) as u64);
    }
    let (shared, high) = overlap.map_or((0, 0), |found| (found.shared, found.high));
    let saved = shared.max(local_overlap(a, b));
    weigh(saved, SCORE_ONE + high) as u64
}

/// What two bottom sketches share below their common threshold: the estimated shared bases, and
/// their Jaccard index and larger containment in `SCORE_ONE` units.
struct Overlap {
    shared: u64,
    jaccard: u64,
    high: u64,
}

fn sketch_overlap(a: &Profile, b: &Profile, capacity: usize) -> Option<Overlap> {
    let threshold = |sketch: &[u64]| match sketch.len() < capacity {
        true => u64::MAX,
        false => sketch[capacity - 1],
    };
    let below = threshold(&a.sketch).min(threshold(&b.sketch));
    let within = |sketch: &[u64]| sketch.partition_point(|&hash| hash <= below) as u64;
    let (left, right) = (within(&a.sketch), within(&b.sketch));
    let shared = shared_count(&a.sketch[..left as usize], &b.sketch[..right as usize]);
    if shared < MIN_SHARED {
        return None;
    }
    let bases = |profile: &Profile, held: u64| {
        (u128::from(profile.bases) * u128::from(shared) / u128::from(held)) as u64
    };
    Some(Overlap {
        shared: bases(a, left).min(bases(b, right)),
        jaccard: shared * SCORE_ONE / (left + right - shared),
        high: shared * SCORE_ONE / left.min(right),
    })
}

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

/// Bases that the shared witnesses of two records span: their count times the bases of one,
/// at most the distinct windows they lie in on either side, at most either record. One shared
/// cassette counts once however often it repeats.
fn local_overlap(a: &Profile, b: &Profile) -> u64 {
    let (mut left, mut right) = (0, 0);
    let (mut in_a, mut in_b) = (Vec::new(), Vec::new());
    while left < a.witnesses.len() && right < b.witnesses.len() {
        match a.witnesses[left].cmp(&b.witnesses[right]) {
            std::cmp::Ordering::Less => left += 1,
            std::cmp::Ordering::Greater => right += 1,
            std::cmp::Ordering::Equal => {
                in_a.push(a.windows[left]);
                in_b.push(b.windows[right]);
                (left, right) = (left + 1, right + 1);
            }
        }
    }
    let shared = in_a.len() as u64;
    if shared < MIN_SHARED {
        return 0;
    }
    let distinct = |windows: &mut Vec<u32>| {
        windows.sort_unstable();
        windows.dedup();
        windows.len() as u64
    };
    let covered = distinct(&mut in_a).min(distinct(&mut in_b));
    let spanned = (shared * WITNESS_BASES).min(covered << WINDOW_BITS);
    spanned.min(a.bases).min(b.bases)
}

/// The options of a partition plan.
#[derive(Clone, Debug)]
pub struct PartitionOptions {
    /// Plan each FASTA record as an entry instead of each file.
    pub records: bool,
    pub split: PartitionSplit,
    pub threads: usize,
}

/// One planned entry, in planned order: its source, size, loads and shard.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Planned {
    pub source: Source,
    pub shard: usize,
    pub bases: u64,
    /// Predicted index bytes and seed locations.
    pub bytes: u64,
    pub locations: u64,
}

/// How evenly a load spreads over the shards. The lower bound is the largest entry over the
/// mean: no cut of whole entries can beat it.
#[derive(Clone, Debug, Serialize)]
pub struct Balance {
    pub max: u64,
    pub mean: f64,
    pub ratio: f64,
    pub lower_bound: f64,
}

/// What one shard of a plan holds.
#[derive(Clone, Debug, Serialize)]
pub struct ShardLoad {
    pub entries: usize,
    pub bases: u64,
    pub bytes: u64,
    pub seed_locations: u64,
}

/// Seconds that each phase of a plan took.
#[derive(Clone, Debug, Serialize)]
pub struct Timing {
    pub profile: f64,
    pub plan: f64,
    pub total: f64,
}

/// The summary of a plan, written as `partition.json`.
#[derive(Clone, Debug, Serialize)]
pub struct Summary {
    pub mode: &'static str,
    pub entries: usize,
    pub shards: usize,
    /// Groups of related entries, and pairs of related entries found.
    pub groups: usize,
    pub edges: usize,
    pub bytes: Balance,
    pub seed_locations: Balance,
    /// The larger ratio of the largest shard to the mean, by bytes or by seed locations.
    pub balance_ratio: f64,
    /// Sum of the links that the cuts break.
    pub cut_links: u64,
    pub seconds: Timing,
    pub per_shard: Vec<ShardLoad>,
}

/// A plan of input files or records into shards: entries in planned order with their shards.
#[derive(Clone, Debug)]
pub struct Partition {
    pub paths: Vec<PathBuf>,
    pub records: bool,
    pub entries: Vec<Planned>,
    pub summary: Summary,
}

/// Prefix of a saved profile batch, followed by a zstd stream of frames, each a little-endian
/// `u32` length and a postcard value: one `ProfileHead`, then one `(Source, Profile)` per entry.
const PROFILE_MAGIC: &[u8; 4] = b"JAMP";
/// Decoded bytes of one profile file at most, about 1.6 million sample profiles: a longer
/// stream is damaged, and larger runs save more, smaller batches.
const MAX_PROFILE_BYTES: u64 = 16 << 30;

/// What a saved batch of profiles for distributed `jam index partition` holds before its entries.
#[derive(Serialize, Deserialize)]
struct ProfileHead {
    records: bool,
    paths: Vec<PathBuf>,
    entries: u64,
}

/// Profiles the inputs `paths` and saves them as one compressed file at `output`. Relative
/// paths are saved against the working directory, so batches of other directories stay apart.
pub fn write_profiles(
    paths: &[PathBuf],
    records: bool,
    threads: usize,
    output: &Path,
) -> Result<usize, IndexError> {
    let base = std::env::current_dir().at(Path::new("."))?;
    save_profiles(&base, paths, records, threads, output)
}

/// As [`write_profiles`], with relative paths joined to `base`. Only the spelling is joined, so
/// links and file names stay as given, and paths never inform the profiles.
fn save_profiles(
    base: &Path,
    paths: &[PathBuf],
    records: bool,
    threads: usize,
    output: &Path,
) -> Result<usize, IndexError> {
    let paths: Vec<PathBuf> = paths.iter().map(|path| base.join(path)).collect();
    for path in &paths {
        listed_text(path)?;
    }
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()?;
    let entries = pool.install(|| profile_inputs(&paths, records))?;
    if entries.len() > MAX_OWNERS {
        return Err(IndexError::Input(format!(
            "the profiles pass {MAX_OWNERS} entries, the most one plan holds"
        )));
    }
    let head = ProfileHead {
        records,
        paths,
        entries: entries.len() as u64,
    };
    // Frames compress as they are encoded into a file beside `output`, which takes its name
    // only once complete and only if no file has it.
    let parent = output
        .parent()
        .filter(|parent| !parent.as_os_str().is_empty());
    let parent = parent.unwrap_or(Path::new("."));
    let staged = tempfile::Builder::new()
        .prefix(".jam-profiles-")
        .tempfile_in(parent)
        .at(parent)?;
    let mut out = BufWriter::with_capacity(1 << 20, staged);
    out.write_all(PROFILE_MAGIC).at(output)?;
    let mut stream = zstd::stream::Encoder::new(out, 3).at(output)?;
    let mut left = MAX_PROFILE_BYTES;
    write_frame(&mut stream, &head, output, &mut left)?;
    for entry in &entries {
        write_frame(&mut stream, entry, output, &mut left)?;
    }
    let out = stream.finish().at(output)?;
    let staged = out
        .into_inner()
        .map_err(|error| error.into_error())
        .at(output)?;
    staged.as_file().sync_all().at(output)?;
    staged
        .persist_noclobber(output)
        .map_err(|error| error.error)
        .at(output)?;
    Ok(entries.len())
}

/// Writes `value` as one frame: the length of its postcard bytes, then the bytes, charging
/// `left` so saved batches never exceed what the reader accepts.
fn write_frame(
    out: &mut impl Write,
    value: &impl Serialize,
    output: &Path,
    left: &mut u64,
) -> Result<(), IndexError> {
    let bytes = postcard::to_allocvec(value)
        .map_err(|error| IndexError::format(format!("profile encode: {error}")))?;
    let length = u32::try_from(bytes.len())
        .map_err(|_| IndexError::format("a profile frame passes 4 GiB"))?;
    let total = 4u64 + u64::from(length);
    if total > *left {
        return Err(IndexError::Input(format!(
            "{}: the profiles pass {MAX_PROFILE_BYTES} decoded bytes: save smaller batches",
            output.display()
        )));
    }
    *left -= total;
    out.write_all(&length.to_le_bytes()).at(output)?;
    out.write_all(&bytes).at(output)
}

/// The entries of saved profile files, with the paths of all files in one table.
#[derive(Default)]
struct Loaded {
    paths: Vec<PathBuf>,
    sources: Vec<Source>,
    profiles: Vec<Profile>,
}

impl Loaded {
    /// Adds the entries of the profile file `file` of mode `records`, charging decoded bytes to
    /// the cumulative `left` budget. Entries past `MAX_OWNERS` fail before they are read.
    fn read(&mut self, file: &Path, records: bool, left: &mut u64) -> Result<(), IndexError> {
        let damaged = |what: &str| IndexError::format(format!("{}: {what}", file.display()));
        let mut reader = BufReader::with_capacity(1 << 20, std::fs::File::open(file).at(file)?);
        let mut magic = [0u8; 4];
        match reader.read_exact(&mut magic) {
            Ok(()) if magic == *PROFILE_MAGIC => {}
            Err(error) if error.kind() != std::io::ErrorKind::UnexpectedEof => {
                return Err(error).at(file);
            }
            _ => return Err(damaged("not a jam profile file")),
        }
        let stream = zstd::stream::Decoder::with_buffer(reader).at(file)?;
        let mut frames = Frames {
            stream,
            left: *left,
            buffer: Vec::new(),
        };
        let head: ProfileHead = frames.next(file)?;
        if head.records != records {
            return Err(IndexError::Input(format!(
                "{} has a different --singleton mode",
                file.display()
            )));
        }
        let room = MAX_OWNERS - self.sources.len();
        let Some(entries) = usize::try_from(head.entries).ok().filter(|&n| n <= room) else {
            return Err(IndexError::Input(format!(
                "{}: the profiles pass {MAX_OWNERS} entries, the most one plan holds",
                file.display()
            )));
        };
        for path in &head.paths {
            listed_text(path)?;
            if !path.is_absolute() {
                return Err(IndexError::Input(format!(
                    "{}: saved profile paths must be absolute: {:?}",
                    file.display(),
                    path
                )));
            }
        }
        let (base, files) = (self.paths.len(), head.paths.len());
        self.paths.extend(head.paths);
        for _ in 0..entries {
            let (mut source, profile): (Source, Profile) = frames.next(file)?;
            if source.file >= files {
                return Err(damaged("file index out of range"));
            }
            if profile.witnesses.len() != profile.windows.len() {
                return Err(damaged("witnesses without their windows"));
            }
            source.file += base;
            self.sources.push(source);
            self.profiles.push(profile);
        }
        let mut byte = [0u8; 1];
        match frames.stream.read(&mut byte).at(file)? {
            0 => {
                *left = frames.left;
                Ok(())
            }
            _ => Err(damaged("bytes after the last profile")),
        }
    }
}

/// The frames of a decoded profile stream, which may decode `left` bytes more.
struct Frames<R> {
    stream: R,
    left: u64,
    buffer: Vec<u8>,
}

impl<R: Read> Frames<R> {
    /// Decodes the next frame.
    fn next<T: DeserializeOwned>(&mut self, file: &Path) -> Result<T, IndexError> {
        self.fill(4, file)?;
        let length = u32::from_le_bytes(self.buffer[..4].try_into().expect("four bytes"));
        self.fill(u64::from(length), file)?;
        match postcard::take_from_bytes(&self.buffer) {
            Ok((value, [])) => Ok(value),
            Ok(_) => Err(IndexError::format(format!(
                "{}: a profile frame has bytes past its value",
                file.display()
            ))),
            Err(error) => Err(IndexError::format(format!("{}: {error}", file.display()))),
        }
    }

    /// Reads the next `count` bytes into the buffer; the buffer grows only as bytes arrive.
    fn fill(&mut self, count: u64, file: &Path) -> Result<(), IndexError> {
        if count > self.left {
            return Err(IndexError::format(format!(
                "{}: the profiles pass {MAX_PROFILE_BYTES} decoded bytes: the file is damaged, \
                 or save smaller batches",
                file.display()
            )));
        }
        self.left -= count;
        self.buffer.clear();
        let read = (&mut self.stream)
            .take(count)
            .read_to_end(&mut self.buffer)
            .at(file)?;
        if (read as u64) < count {
            return Err(IndexError::format(format!(
                "{}: the profile stream ends early",
                file.display()
            )));
        }
        Ok(())
    }
}

/// Plans shards from saved profile files produced by [`write_profiles`].
pub fn partition_profiles(
    files: &[PathBuf],
    options: &PartitionOptions,
) -> Result<Partition, IndexError> {
    let started = Instant::now();
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(options.threads)
        .build()?;
    pool.install(|| {
        let mut loaded = Loaded::default();
        let mut left = MAX_PROFILE_BYTES;
        for file in files {
            loaded.read(file, options.records, &mut left)?;
        }
        let Loaded {
            paths,
            sources,
            profiles,
        } = loaded;
        let loaded_at = started.elapsed().as_secs_f64();
        let plan = plan_profiles(&profiles, options.records, options.split)?;
        let total = started.elapsed().as_secs_f64();
        let seconds = Timing {
            profile: loaded_at,
            plan: total - loaded_at,
            total,
        };
        Ok(Partition::new(
            &paths,
            options.records,
            sources,
            &profiles,
            &plan,
            seconds,
        ))
    })
}

/// Plans shards of the inputs `paths` from their sequences alone, on the threads of `options`.
pub fn partition(paths: &[PathBuf], options: &PartitionOptions) -> Result<Partition, IndexError> {
    for path in paths {
        listed_text(path)?;
    }
    let started = Instant::now();
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(options.threads)
        .build()?;
    pool.install(|| {
        let profiled = profile_inputs(paths, options.records)?;
        let profiled_at = started.elapsed().as_secs_f64();
        let (sources, profiles): (Vec<Source>, Vec<Profile>) = profiled.into_iter().unzip();
        let plan = plan_profiles(&profiles, options.records, options.split)?;
        let total = started.elapsed().as_secs_f64();
        let seconds = Timing {
            profile: profiled_at,
            plan: total - profiled_at,
            total,
        };
        Ok(Partition::new(
            paths,
            options.records,
            sources,
            &profiles,
            &plan,
            seconds,
        ))
    })
}

impl Partition {
    /// The partition of a plan of the entries of `sources` and `profiles`.
    fn new(
        paths: &[PathBuf],
        records: bool,
        sources: Vec<Source>,
        profiles: &[Profile],
        plan: &ShardPlan,
        seconds: Timing,
    ) -> Self {
        let mut sources: Vec<Option<Source>> = sources.into_iter().map(Some).collect();
        let mut entries = Vec::with_capacity(plan.order.len());
        let mut per_shard = Vec::with_capacity(plan.shards.len());
        for (shard, range) in plan.shards.iter().enumerate() {
            let mut held = ShardLoad {
                entries: range.len(),
                bases: 0,
                bytes: 0,
                seed_locations: 0,
            };
            for at in range.clone() {
                let entry = plan.order[at] as usize;
                let (bases, [bytes, locations]) = (profiles[entry].bases, plan.loads[at]);
                held.bases += bases;
                held.bytes += bytes;
                held.seed_locations += locations;
                entries.push(Planned {
                    source: sources[entry]
                        .take()
                        .expect("a plan places each entry once"),
                    shard,
                    bases,
                    bytes,
                    locations,
                });
            }
            per_shard.push(held);
        }
        let largest = |side: usize| plan.loads.iter().map(|load| load[side]).max();
        let bytes: Vec<u64> = per_shard.iter().map(|shard| shard.bytes).collect();
        let locations: Vec<u64> = per_shard.iter().map(|shard| shard.seed_locations).collect();
        let (bytes, seed_locations) = (
            balance(&bytes, largest(0).unwrap_or(0)),
            balance(&locations, largest(1).unwrap_or(0)),
        );
        let summary = Summary {
            mode: if records { "records" } else { "samples" },
            entries: entries.len(),
            shards: per_shard.len(),
            groups: plan.groups,
            edges: plan.edges,
            balance_ratio: bytes.ratio.max(seed_locations.ratio),
            bytes,
            seed_locations,
            cut_links: plan.shards[1..]
                .iter()
                .map(|range| plan.links[range.start])
                .sum(),
            seconds,
            per_shard,
        };
        Self {
            paths: paths.to_vec(),
            records,
            entries,
            summary,
        }
    }

    /// Writes the plan into the new directory `directory`: `shard-NNN.list` of the files of each
    /// shard, or `assignments.tsv` with the shard of every record, and `partition.json`. Files
    /// are written one at a time beside it, and the directory takes its name once all are done.
    pub fn write(&self, directory: &Path) -> Result<(), IndexError> {
        if directory.exists() {
            return Err(IndexError::Input(format!(
                "{} already exists: remove it or choose another output",
                directory.display()
            )));
        }
        let parent = directory
            .parent()
            .filter(|parent| !parent.as_os_str().is_empty());
        let parent = parent.unwrap_or(Path::new("."));
        let stage = tempfile::Builder::new()
            .prefix(".jam-partition-")
            .tempdir_in(parent)
            .at(parent)?;
        let staged = stage.path().join("plan");
        std::fs::create_dir(&staged).at(&staged)?;
        if self.records {
            let path = staged.join("assignments.tsv");
            write_file(&path, |out| {
                writeln!(out, "shard\torder\tfile\trecord\tname").at(&path)?;
                for (order, entry) in self.entries.iter().enumerate() {
                    let source = &entry.source;
                    let file = listed_text(&self.paths[source.file])?;
                    let (shard, record, name) = (entry.shard, source.record, &source.name);
                    writeln!(out, "{shard}\t{order}\t{file}\t{record}\t{name}").at(&path)?;
                }
                Ok(())
            })?;
        } else {
            let width = self
                .summary
                .shards
                .saturating_sub(1)
                .to_string()
                .len()
                .max(3);
            let mut rest = &self.entries[..];
            for shard in 0..self.summary.shards {
                let held = rest.iter().take_while(|entry| entry.shard == shard).count();
                let (listed, later) = rest.split_at(held);
                rest = later;
                let path = staged.join(format!("shard-{shard:0width$}.list"));
                write_file(&path, |out| {
                    for entry in listed {
                        let file = listed_text(&self.paths[entry.source.file])?;
                        writeln!(out, "{file}").at(&path)?;
                    }
                    Ok(())
                })?;
            }
            if !rest.is_empty() {
                return Err(IndexError::Input(
                    "the entries of a plan must follow the order of their shards".into(),
                ));
            }
        }
        let path = staged.join("partition.json");
        write_file(&path, |out| {
            serde_json::to_writer_pretty(&mut *out, &self.summary)
                .map_err(std::io::Error::from)
                .at(&path)?;
            writeln!(out).at(&path)
        })?;
        std::fs::rename(&staged, directory).at(directory)
    }
}

/// Creates the new file `path`, writes it with `fill`, and flushes and closes it.
fn write_file(
    path: &Path,
    fill: impl FnOnce(&mut BufWriter<std::fs::File>) -> Result<(), IndexError>,
) -> Result<(), IndexError> {
    let mut out = BufWriter::new(std::fs::File::create_new(path).at(path)?);
    fill(&mut out)?;
    out.flush().at(path)
}

/// The text of `path` as one line of a list or one field of `assignments.tsv`: UTF-8 without
/// control characters or surrounding blanks, which `--list` would read back otherwise.
fn listed_text(path: &Path) -> Result<&str, IndexError> {
    let fits = |text: &&str| {
        !text.is_empty() && text.trim() == *text && !text.chars().any(char::is_control)
    };
    path.to_str().filter(fits).ok_or_else(|| {
        IndexError::Input(format!(
            "{path:?} cannot be one line of a shard list: rename it without tabs, line breaks, \
             other control characters, surrounding blanks or bytes that are not UTF-8"
        ))
    })
}

/// The balance of shards with these loads, whose largest entry has `largest`.
fn balance(loads: &[u64], largest: u64) -> Balance {
    let max = loads.iter().copied().max().unwrap_or(0);
    let mean = loads.iter().sum::<u64>() as f64 / loads.len().max(1) as f64;
    let share = |value: u64| if mean > 0.0 { value as f64 / mean } else { 1.0 };
    Balance {
        max,
        mean,
        ratio: share(max),
        lower_bound: share(largest),
    }
}

#[cfg(test)]
#[path = "partition_tests.rs"]
mod tests;
