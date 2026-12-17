//! Similarity order of the entries of a shard: scaled sketches of re-hashed seed keys, greedy
//! leader clusters and a bounded neighbour order of the clusters, kept as a reversible plan.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::IndexError;
use crate::FastMap;
use crate::storage::lock;
use serde::{Deserialize, Serialize};
use std::ops::Range;
use std::sync::Mutex;

/// Sketches keep every mixed key below this, one in eight: the same share of each entry, so
/// entries of very unequal size, such as plasmids, compare on the same keys.
const SCALED_LIMIT: u64 = u64::MAX / 8;
/// Mixed keys a sketch keeps at least, the smallest, so short entries compare on enough keys.
const MIN_HASHES: usize = 32;
/// Mixed keys a sketch keeps at most, the smallest: 2 KiB per entry.
const SKETCH_SIZE: usize = 256;
/// Smallest hashes of a sketch that look up candidate leaders and neighbours.
const PROBES: usize = 32;
/// Members of one cluster at most, its leader included; a full leader takes no more.
const MAX_MEMBERS: u32 = 256;
/// Fixed-point unit of similarity scores.
const SCORE_ONE: u64 = 1 << 16;
/// Smaller of both containments, in `SCORE_ONE` units, at which an entry joins a leader.
const MIN_MUTUAL: u64 = SCORE_ONE * 35 / 100;
/// Larger of both containments at which an entry joins a leader: a plasmid inside a larger one
/// or a mosaic of it.
const MIN_CONTAINED: u64 = SCORE_ONE * 40 / 100;
/// Entries with fewer distinct seeds stay alone, and pairs with fewer shared sampled keys on
/// either side are not judged: so few hashes compare too noisily.
const MIN_SEEDS: usize = 16;
/// Postings a lookup reads per probe hash, so a hash common to many entries costs bounded work.
const MAX_POSTINGS: usize = 64;
/// Candidates per entry, by shared probes, that are scored with the whole sketch.
const MAX_SCORED: usize = 8;
/// Shared probe hashes that make a cluster the next neighbour of another.
const MIN_LINK: u32 = 2;
/// Marks a missing slot or link.
const NONE: u32 = u32::MAX;
/// Sketch stripes, so spilling threads rarely wait for one another.
const STRIPES: usize = 64;

/// How a build orders the entries of a shard. Searches report physical entry ids, so the input
/// order stays the default until their callers map ids through the manifest's plan.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum EntryOrder {
    /// Entries keep the input order.
    #[default]
    Input,
    /// Similar entries lie together, so their seeds share runs of color sets and bin lists.
    Similarity,
}

/// The physical order of the entries of a shard and their clusters. Physical entry ids are the
/// ids of the seeds and sequence files; logical ids are the places of the entries in the input.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct OrderPlan {
    /// Physical entry index -> original logical input index.
    pub to_logical: Vec<u32>,
    /// Original logical input index -> physical entry index.
    #[serde(skip)]
    pub to_physical: Vec<u32>,
    /// Physical entry index -> cluster id (singletons form size-1 clusters).
    #[serde(skip)]
    pub cluster_of: Vec<u32>,
    /// Cluster id -> physical entry index of cluster representative.
    pub rep_of: Vec<u32>,
    /// Cluster id -> half-open physical member range `start..end`.
    pub cluster_spans: Vec<Range<u32>>,
}

impl OrderPlan {
    /// The plan that keeps the input order, with every entry its own cluster.
    pub fn identity(entries: u32) -> Self {
        let ids: Vec<u32> = (0..entries).collect();
        Self {
            to_logical: ids.clone(),
            to_physical: ids.clone(),
            cluster_of: ids.clone(),
            rep_of: ids,
            cluster_spans: (0..entries).map(|entry| entry..entry + 1).collect(),
        }
    }

    /// Entries of the shard.
    pub fn entries(&self) -> usize {
        self.to_logical.len()
    }

    /// Whether physical and logical ids agree.
    pub fn is_identity(&self) -> bool {
        (self.to_logical.iter().enumerate())
            .all(|(physical, &logical)| physical == logical as usize)
    }

    /// The plan of an order and its clusters, each a physical range with its representative.
    fn from_clusters(to_logical: Vec<u32>, clusters: Vec<(Range<u32>, u32)>) -> Self {
        let (cluster_spans, rep_of) = clusters.into_iter().unzip();
        let mut plan = Self {
            to_logical,
            to_physical: Vec::new(),
            cluster_of: Vec::new(),
            rep_of,
            cluster_spans,
        };
        plan.restore(plan.to_logical.len())
            .expect("a planned order is a permutation with covering clusters");
        plan
    }

    /// Checks that the stored maps describe `entries` entries and rebuilds the maps that the
    /// manifest leaves out.
    pub(crate) fn restore(&mut self, entries: usize) -> Result<(), IndexError> {
        let damaged = || IndexError::format("manifest entry order");
        if self.to_logical.len() != entries || self.rep_of.len() != self.cluster_spans.len() {
            return Err(damaged());
        }
        let mut to_physical = vec![NONE; entries];
        for (physical, &logical) in self.to_logical.iter().enumerate() {
            let slot = to_physical.get_mut(logical as usize).ok_or_else(damaged)?;
            if *slot != NONE {
                return Err(damaged());
            }
            *slot = physical as u32;
        }
        let mut cluster_of = Vec::with_capacity(entries);
        for (cluster, (span, &rep)) in self.cluster_spans.iter().zip(&self.rep_of).enumerate() {
            if span.start as usize != cluster_of.len() || span.is_empty() || !span.contains(&rep) {
                return Err(damaged());
            }
            cluster_of.resize(span.end as usize, cluster as u32);
        }
        if cluster_of.len() != entries {
            return Err(damaged());
        }
        (self.to_physical, self.cluster_of) = (to_physical, cluster_of);
        Ok(())
    }

    /// The plan of entries taken in order from planned sources: `sources` gives, per output entry,
    /// its source plan and physical entry there. Kept members of a source cluster stay a cluster.
    pub(crate) fn compose(plans: &[Option<&OrderPlan>], sources: &[(usize, u32)]) -> Self {
        let logical_of = |&(source, entry): &(usize, u32)| match plans[source] {
            Some(plan) => (source, plan.to_logical[entry as usize]),
            None => (source, entry),
        };
        let mut by_logical: Vec<u32> = (0..sources.len() as u32).collect();
        by_logical.sort_by_key(|&output| logical_of(&sources[output as usize]));
        let mut to_logical = vec![0u32; sources.len()];
        for (logical, &output) in by_logical.iter().enumerate() {
            to_logical[output as usize] = logical as u32;
        }
        let cluster_key = |&(source, entry): &(usize, u32)| match plans[source] {
            Some(plan) => (source, plan.cluster_of[entry as usize]),
            None => (source, entry),
        };
        let mut clusters = Vec::new();
        let mut start = 0usize;
        for (index, source) in sources.iter().enumerate() {
            let next = sources.get(index + 1);
            if next.is_none_or(|next| cluster_key(next) != cluster_key(source)) {
                // The representative when kept, else the first kept member.
                let rep = (start..=index)
                    .find(|&member| match plans[sources[member].0] {
                        Some(plan) => {
                            let cluster = plan.cluster_of[sources[member].1 as usize];
                            plan.rep_of[cluster as usize] == sources[member].1
                        }
                        None => true,
                    })
                    .unwrap_or(start);
                clusters.push((start as u32..index as u32 + 1, rep as u32));
                start = index + 1;
            }
        }
        Self::from_clusters(to_logical, clusters)
    }
}

/// The value a seed key adds to sketches: the splitmix64 finalizer, a bijection that spreads
/// the rank-gated key codes uniformly, so their encoding cannot bias which keys are kept.
#[inline]
pub(crate) fn mix_key(key: u64) -> u64 {
    let mut mixed = key.wrapping_add(0x9e37_79b9_7f4a_7c15);
    mixed = (mixed ^ (mixed >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    mixed = (mixed ^ (mixed >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    mixed ^ (mixed >> 31)
}

/// Adds a hash to a sketch: its distinct hashes below `SCALED_LIMIT` and at least its
/// `MIN_HASHES` smallest, ascending, at most `SKETCH_SIZE`.
#[inline]
pub(crate) fn add_hash(sketch: &mut Vec<u64>, hash: u64) {
    let full = sketch.len() >= MIN_HASHES;
    if hash >= SCALED_LIMIT && full && sketch[MIN_HASHES - 1] < hash
        || sketch.len() == SKETCH_SIZE && sketch.last().is_some_and(|&last| hash >= last)
    {
        return;
    }
    if let Err(at) = sketch.binary_search(&hash) {
        sketch.insert(at, hash);
        trim_sketch(sketch);
    }
}

/// Drops the hashes that a sketch of these distinct ascending hashes does not keep.
fn trim_sketch(sketch: &mut Vec<u64>) {
    let below = sketch.partition_point(|&hash| hash < SCALED_LIMIT);
    sketch.truncate(below.clamp(MIN_HASHES, SKETCH_SIZE));
}

/// Merges the sketch `other` of more keys of the same entry into `sketch`.
pub(crate) fn merge_sketch(sketch: &mut Vec<u64>, other: &[u64]) {
    let mut merged = Vec::with_capacity(SKETCH_SIZE.min(sketch.len() + other.len()));
    let (mut left, mut right) = (0, 0);
    while merged.len() < SKETCH_SIZE {
        let next = match (sketch.get(left), other.get(right)) {
            (Some(&a), Some(&b)) => {
                left += usize::from(a <= b);
                right += usize::from(b <= a);
                a.min(b)
            }
            (Some(&a), None) => {
                left += 1;
                a
            }
            (None, Some(&b)) => {
                right += 1;
                b
            }
            (None, None) => break,
        };
        merged.push(next);
    }
    trim_sketch(&mut merged);
    *sketch = merged;
}

/// Sketches of the entries of a build, filled by the threads that spill seed records.
pub(crate) struct SketchStore {
    stripes: Vec<Mutex<FastMap<u32, Vec<u64>>>>,
}

impl SketchStore {
    pub(crate) fn new() -> Self {
        Self {
            stripes: (0..STRIPES).map(|_| Mutex::default()).collect(),
        }
    }

    /// Adds the distinct keys `keys` of a batch of seeds of `entry`.
    pub(crate) fn add_keys(
        &self,
        entry: u32,
        keys: impl Iterator<Item = u64>,
        batch: &mut Vec<u64>,
    ) {
        batch.clear();
        for key in keys {
            add_hash(batch, mix_key(key));
        }
        if batch.is_empty() {
            return;
        }
        let mut stripe = lock(&self.stripes[entry as usize % STRIPES]);
        merge_sketch(stripe.entry(entry).or_default(), batch);
    }

    /// The sketches of entries `0..entries`; an entry without seeds has an empty sketch.
    pub(crate) fn take(self, entries: usize) -> Vec<Vec<u64>> {
        let mut sketches = vec![Vec::new(); entries];
        for stripe in self.stripes {
            let stripe = stripe
                .into_inner()
                .unwrap_or_else(|poison| poison.into_inner());
            for (entry, sketch) in stripe {
                if let Some(slot) = sketches.get_mut(entry as usize) {
                    *slot = sketch;
                }
            }
        }
        sketches
    }
}

/// What the order needs of one entry.
#[derive(Clone, Debug, Default)]
pub(crate) struct Profile {
    /// Sketch of the entry's distinct seed keys.
    pub(crate) sketch: Vec<u64>,
    /// N50 of the entry's contigs.
    pub(crate) n50: u64,
    /// Bases of all contigs.
    pub(crate) bases: u64,
}

/// The N50 of contigs of these lengths: the length at which the longest contigs reach half the
/// bases.
pub(crate) fn contig_n50(lengths: &mut [u64]) -> u64 {
    lengths.sort_unstable_by(|a, b| b.cmp(a));
    let total: u64 = lengths.iter().sum();
    let mut covered = 0;
    for &length in lengths.iter() {
        covered += length;
        if covered * 2 >= total {
            return length;
        }
    }
    0
}

/// Orders entries by similarity: leaders, by N50 and bases descending, then digest and input
/// order, collect similar later entries, up to `MAX_MEMBERS` each, and clusters follow their
/// nearest unvisited neighbour, else the first input entry. Threads never change the result.
pub(crate) fn plan_order(profiles: &[Profile]) -> OrderPlan {
    let entries = profiles.len();
    if entries < 2 {
        return OrderPlan::identity(entries as u32);
    }
    let digests: Vec<u64> = profiles.iter().map(content_digest).collect();
    let mut by_rank: Vec<u32> = (0..entries as u32).collect();
    by_rank.sort_unstable_by_key(|&entry| {
        let profile = &profiles[entry as usize];
        let digest = digests[entry as usize];
        (
            std::cmp::Reverse(profile.n50),
            std::cmp::Reverse(profile.bases),
            digest,
            entry,
        )
    });
    let clusters = gather_clusters(profiles, &by_rank);
    let ordered = chain_clusters(profiles, clusters);
    let mut to_logical = Vec::with_capacity(entries);
    let mut spans = Vec::with_capacity(ordered.len());
    for cluster in ordered {
        let start = to_logical.len() as u32;
        to_logical.extend(cluster.members);
        spans.push((start..to_logical.len() as u32, start));
    }
    OrderPlan::from_clusters(to_logical, spans)
}

/// A cluster: its representative first, then its other members by similarity to it.
struct Cluster {
    members: Vec<u32>,
    /// The first input entry among the members.
    first: u32,
}

/// A stable digest of an entry's content as its sketch and size show it, so identical content
/// under other names ties until the input order decides.
fn content_digest(profile: &Profile) -> u64 {
    let mut digest = mix_key(profile.bases);
    for &hash in &profile.sketch {
        digest = mix_key(digest ^ hash);
    }
    digest
}

/// Greedy leader clusters: each entry, in rank order, joins the most similar active leader that
/// it may join (`similarity`), or leads a cluster itself. A full leader leaves the postings.
fn gather_clusters(profiles: &[Profile], by_rank: &[u32]) -> Vec<Cluster> {
    let entries = profiles.len();
    let mut postings = Postings::new(entries);
    let mut counter = Counter::new(entries);
    let mut leader_of = vec![NONE; entries];
    let mut members = vec![0u32; entries];
    let mut score = vec![0u64; entries];
    let mut rank = vec![0u32; entries];
    for (place, &entry) in by_rank.iter().enumerate() {
        rank[entry as usize] = place as u32;
    }
    let mut scored = Vec::with_capacity(MAX_SCORED);
    for &entry in by_rank {
        let sketch = &profiles[entry as usize].sketch;
        if sketch.len() < MIN_SEEDS {
            leader_of[entry as usize] = entry;
            continue;
        }
        let probes = &sketch[..PROBES.min(sketch.len())];
        counter.clear();
        for &hash in probes {
            postings.each(hash, |leader| counter.bump(leader));
        }
        counter.top(MAX_SCORED, |leader| rank[leader as usize], &mut scored);
        let best = (scored.iter())
            .filter_map(|&leader| {
                let similar = similarity(sketch, &profiles[leader as usize].sketch)?;
                Some((similar, leader))
            })
            .max_by_key(|&(similar, leader)| (similar, std::cmp::Reverse(rank[leader as usize])));
        match best {
            Some((similar, leader)) => {
                leader_of[entry as usize] = leader;
                score[entry as usize] = similar;
                members[leader as usize] += 1;
                if members[leader as usize] >= MAX_MEMBERS {
                    postings.remove(leader);
                }
            }
            None => {
                leader_of[entry as usize] = entry;
                members[entry as usize] = 1;
                postings.add_all(probes, entry);
            }
        }
    }
    let mut lists: FastMap<u32, Vec<u32>> = FastMap::default();
    for &entry in by_rank {
        let leader = leader_of[entry as usize];
        if leader != entry {
            lists.entry(leader).or_default().push(entry);
        }
    }
    let mut clusters = Vec::new();
    for &entry in by_rank {
        if leader_of[entry as usize] != entry {
            continue;
        }
        let mut followers = lists.remove(&entry).unwrap_or_default();
        followers.sort_by_key(|&member| (std::cmp::Reverse(score[member as usize]), member));
        let first = followers.iter().copied().fold(entry, u32::min);
        let mut cluster = Vec::with_capacity(followers.len() + 1);
        cluster.push(entry);
        cluster.extend(followers);
        clusters.push(Cluster {
            members: cluster,
            first,
        });
    }
    clusters
}

/// Orders clusters as chains: from the unvisited cluster with the first input entry, each step
/// goes to the unvisited cluster that shares the most probe hashes, at least `MIN_LINK`. Visited
/// clusters leave the postings, and lookups read bounded lists, so a step costs bounded work.
fn chain_clusters(profiles: &[Profile], mut clusters: Vec<Cluster>) -> Vec<Cluster> {
    clusters.sort_unstable_by_key(|cluster| cluster.first);
    let count = clusters.len();
    let probes = |cluster: &Cluster| {
        let sketch = &profiles[cluster.members[0] as usize].sketch;
        match sketch.len() >= MIN_SEEDS {
            true => &sketch[..PROBES.min(sketch.len())],
            false => &[][..],
        }
    };
    let mut postings = Postings::new(count);
    // Lists show their latest postings first, so the earliest clusters are posted last.
    for (index, cluster) in clusters.iter().enumerate().rev() {
        postings.add_all(probes(cluster), index as u32);
    }
    let mut counter = Counter::new(count);
    let mut visited = vec![false; count];
    let mut order = Vec::with_capacity(count);
    let mut best = Vec::with_capacity(1);
    let mut fallback = 0usize;
    while order.len() < count {
        while visited[fallback] {
            fallback += 1;
        }
        let mut current = fallback;
        loop {
            visited[current] = true;
            postings.remove(current as u32);
            order.push(current);
            counter.clear();
            for &hash in probes(&clusters[current]) {
                postings.each(hash, |other| counter.bump(other));
            }
            counter.top(1, |other| other, &mut best);
            match best.first() {
                Some(&next) if counter.count(next) >= MIN_LINK => current = next as usize,
                _ => break,
            }
        }
    }
    let mut slots: Vec<Option<Cluster>> = clusters.into_iter().map(Some).collect();
    (order.into_iter())
        .filter_map(|index| slots[index].take())
        .collect()
}

/// How well an entry of sketch `a` fits a leader of sketch `b` when it may join: the sum of both
/// containments in `SCORE_ONE` units, when the smaller clears `MIN_MUTUAL` or the larger clears
/// `MIN_CONTAINED`. Both compare below the smaller threshold, so unequal sizes sample alike.
fn similarity(a: &[u64], b: &[u64]) -> Option<u64> {
    let below = threshold(a).min(threshold(b));
    let within = |sketch: &[u64]| sketch.partition_point(|&hash| hash <= below) as u64;
    let (a_size, b_size) = (within(a), within(b));
    if a_size.min(b_size) < MIN_SEEDS as u64 {
        return None;
    }
    let (mut left, mut right, mut shared) = (0, 0, 0u64);
    while left < a.len() && right < b.len() {
        match a[left].cmp(&b[right]) {
            std::cmp::Ordering::Less => left += 1,
            std::cmp::Ordering::Greater => right += 1,
            std::cmp::Ordering::Equal => {
                shared += 1;
                (left, right) = (left + 1, right + 1);
            }
        }
    }
    let (in_b, in_a) = (shared * SCORE_ONE / a_size, shared * SCORE_ONE / b_size);
    let (low, high) = (in_b.min(in_a), in_b.max(in_a));
    (low >= MIN_MUTUAL || high >= MIN_CONTAINED).then_some(low + high)
}

/// The largest hash below which a sketch holds every hash of its entry: all of them when it
/// holds fewer than `MIN_HASHES`, else those below `SCALED_LIMIT` or up to its largest, which a
/// short entry's floor or a long entry's cap sets.
fn threshold(sketch: &[u64]) -> u64 {
    let last = sketch.last().copied().unwrap_or(u64::MAX);
    match sketch.len() {
        held if held < MIN_HASHES => u64::MAX,
        SKETCH_SIZE => last,
        _ => last.max(SCALED_LIMIT - 1),
    }
}

/// Lists of ids per hash in one flat table: open addressing over the hashes, which are already
/// uniform, and doubly linked nodes in one arena, so an id leaves all its lists in constant time.
/// A lookup shows at most `MAX_POSTINGS` ids per hash.
struct Postings {
    slots: Vec<u32>,
    hashes: Vec<u64>,
    heads: Vec<u32>,
    /// Per node: its id, its list, and the previous and next node.
    nodes: Vec<Node>,
    /// The nodes of each id, `PROBES` per id.
    nodes_of: Vec<u32>,
}

#[derive(Clone, Copy)]
struct Node {
    id: u32,
    list: u32,
    previous: u32,
    next: u32,
}

impl Postings {
    fn new(ids: usize) -> Self {
        Self {
            slots: Vec::new(),
            hashes: Vec::new(),
            heads: Vec::new(),
            nodes: Vec::new(),
            nodes_of: vec![NONE; ids * PROBES],
        }
    }

    fn slot(&self, hash: u64) -> usize {
        let mask = self.slots.len() - 1;
        let mut slot = hash as usize & mask;
        while self.slots[slot] != NONE && self.hashes[self.slots[slot] as usize] != hash {
            slot = (slot + 1) & mask;
        }
        slot
    }

    /// Posts `id` under each of `hashes`, at most `PROBES` of them.
    fn add_all(&mut self, hashes: &[u64], id: u32) {
        for (probe, &hash) in hashes.iter().take(PROBES).enumerate() {
            if (self.hashes.len() + 1) * 10 >= self.slots.len() * 7 {
                self.grow();
            }
            let slot = self.slot(hash);
            let list = match self.slots[slot] {
                NONE => {
                    self.slots[slot] = self.hashes.len() as u32;
                    self.hashes.push(hash);
                    self.heads.push(NONE);
                    self.hashes.len() - 1
                }
                list => list as usize,
            };
            let node = self.nodes.len() as u32;
            let next = self.heads[list];
            if next != NONE {
                self.nodes[next as usize].previous = node;
            }
            self.nodes.push(Node {
                id,
                list: list as u32,
                previous: NONE,
                next,
            });
            self.heads[list] = node;
            self.nodes_of[id as usize * PROBES + probe] = node;
        }
    }

    /// Takes `id` out of all lists.
    fn remove(&mut self, id: u32) {
        for probe in 0..PROBES {
            let node = std::mem::replace(&mut self.nodes_of[id as usize * PROBES + probe], NONE);
            if node == NONE {
                continue;
            }
            let Node {
                list,
                previous,
                next,
                ..
            } = self.nodes[node as usize];
            match previous {
                NONE => self.heads[list as usize] = next,
                previous => self.nodes[previous as usize].next = next,
            }
            if next != NONE {
                self.nodes[next as usize].previous = previous;
            }
        }
    }

    fn grow(&mut self) {
        let capacity = (self.slots.len() * 2).max(1024);
        self.slots = vec![NONE; capacity];
        for (index, &hash) in self.hashes.iter().enumerate() {
            let mut slot = hash as usize & (capacity - 1);
            while self.slots[slot] != NONE {
                slot = (slot + 1) & (capacity - 1);
            }
            self.slots[slot] = index as u32;
        }
    }

    /// Calls `visit` with the first `MAX_POSTINGS` ids posted under `hash`, the latest first.
    fn each(&self, hash: u64, mut visit: impl FnMut(u32)) {
        if self.slots.is_empty() {
            return;
        }
        let list = self.slots[self.slot(hash)];
        if list == NONE {
            return;
        }
        let mut node = self.heads[list as usize];
        for _ in 0..MAX_POSTINGS {
            if node == NONE {
                return;
            }
            let Node { id, next, .. } = self.nodes[node as usize];
            visit(id);
            node = next;
        }
    }
}

/// Counts of ids seen in one lookup, cleared by the ids it touched.
struct Counter {
    counts: Vec<u32>,
    touched: Vec<u32>,
}

impl Counter {
    fn new(ids: usize) -> Self {
        Self {
            counts: vec![0; ids],
            touched: Vec::new(),
        }
    }

    fn clear(&mut self) {
        for &id in &self.touched {
            self.counts[id as usize] = 0;
        }
        self.touched.clear();
    }

    fn bump(&mut self, id: u32) {
        let count = &mut self.counts[id as usize];
        if *count == 0 {
            self.touched.push(id);
        }
        *count += 1;
    }

    fn count(&self, id: u32) -> u32 {
        self.counts[id as usize]
    }

    /// The `most` ids with the highest counts, ties to the smallest `order`.
    fn top(&self, most: usize, order: impl Fn(u32) -> u32, out: &mut Vec<u32>) {
        out.clear();
        out.extend_from_slice(&self.touched);
        let key = |&id: &u32| (std::cmp::Reverse(self.counts[id as usize]), order(id));
        if out.len() > most {
            out.select_nth_unstable_by_key(most, key);
            out.truncate(most);
        }
        out.sort_unstable_by_key(key);
    }
}

#[cfg(test)]
#[path = "order_tests.rs"]
mod tests;
