//! Similarity order of a shard: scaled sketches, greedy leader clusters and a neighbour order
//! of the clusters as a reversible plan, and the contig order that cluster members follow.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::IndexError;
use super::partition::{
    GROUP_BASES, GROUP_ENTRIES, GroupCaps, grow_groups, link_owners, shared_count,
};
use crate::FastMap;
use crate::storage::lock;
use rayon::prelude::*;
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
/// Sketches also keep every mixed key below this as a witness, one in 64 seeds wherever it lies,
/// so a cassette of 2 kb inside a long plasmid shares several with its other carriers.
const WITNESS_LIMIT: u64 = u64::MAX / 64;
/// Witnesses a sketch keeps at most, the smallest: 8 KiB per entry, all of them for a plasmid of
/// about 300 kb in a singleton build.
const MAX_WITNESSES: usize = 1_024;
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
/// Shared link keys that make two clusters neighbours: one alone may be chance.
const MIN_LINK: u64 = 2;
/// Marks a missing slot or link.
const NONE: u32 = u32::MAX;
/// Sketch stripes, so spilling threads rarely wait for one another.
const STRIPES: usize = 64;
/// Seed keys whose mixed value lies below this are anchors: about one in 64 seed locations,
/// enough to place contigs of a few kilobases.
const ANCHOR_LIMIT: u64 = u64::MAX / 64;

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

/// Adds a hash to a sketch, which keeps its distinct hashes ascending: the scoring part, those
/// below `SCALED_LIMIT` and at least the `MIN_HASHES` smallest, at most `SKETCH_SIZE`, and the
/// witnesses below `WITNESS_LIMIT`, at most `MAX_WITNESSES`.
#[inline]
pub(crate) fn add_hash(sketch: &mut Vec<u64>, hash: u64) {
    if !kept(sketch, hash) {
        return;
    }
    if let Err(at) = sketch.binary_search(&hash) {
        sketch.insert(at, hash);
        trim_sketch(sketch);
    }
}

/// Whether a sketch of these ascending hashes would keep `hash`: as one of its `MIN_HASHES`
/// smallest, below `SCALED_LIMIT` within `SKETCH_SIZE`, or as a witness within `MAX_WITNESSES`.
#[inline]
fn kept(sketch: &[u64], hash: u64) -> bool {
    let within = |count: usize| sketch.len() < count || hash < sketch[count - 1];
    within(MIN_HASHES)
        || hash < SCALED_LIMIT && within(SKETCH_SIZE)
        || hash < WITNESS_LIMIT && within(MAX_WITNESSES)
}

/// Drops the hashes that a sketch of these distinct ascending hashes does not keep.
fn trim_sketch(sketch: &mut Vec<u64>) {
    let below = sketch.partition_point(|&hash| hash < SCALED_LIMIT);
    let witnesses = sketch.partition_point(|&hash| hash < WITNESS_LIMIT);
    let kept = below.clamp(MIN_HASHES, SKETCH_SIZE);
    sketch.truncate(kept.max(witnesses.min(MAX_WITNESSES)));
}

/// The scoring part of a sketch: the sketch of the whole entry that clusters compare.
fn score_sketch(sketch: &[u64]) -> &[u64] {
    let below = sketch.partition_point(|&hash| hash < SCALED_LIMIT);
    &sketch[..below.clamp(MIN_HASHES, SKETCH_SIZE).min(sketch.len())]
}

/// The keys of a sketch that link clusters, its witnesses or at least its `PROBES` smallest,
/// and the largest hash up to which they hold every hash of their entry.
fn link_keys(sketch: &[u64]) -> (&[u64], u64) {
    let witnesses = sketch.partition_point(|&hash| hash < WITNESS_LIMIT);
    let held = witnesses.max(PROBES).min(sketch.len());
    let threshold = match held {
        _ if sketch.len() < MIN_HASHES => u64::MAX,
        _ if witnesses >= MAX_WITNESSES => sketch[held - 1],
        _ if held == witnesses => WITNESS_LIMIT - 1,
        _ => sketch[held - 1],
    };
    (&sketch[..held], threshold)
}

/// Merges the sketch `other` of more keys of the same entry into `sketch`.
pub(crate) fn merge_sketch(sketch: &mut Vec<u64>, other: &[u64]) {
    let most = SKETCH_SIZE.max(MAX_WITNESSES);
    let mut merged = Vec::with_capacity(most.min(sketch.len() + other.len()));
    let (mut left, mut right) = (0, 0);
    while merged.len() < most {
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
    /// Sketch of the entry's distinct seed keys, with its witnesses.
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
    for &hash in score_sketch(&profile.sketch) {
        digest = mix_key(digest ^ hash);
    }
    digest
}

/// Entries larger than this, such as metagenome assemblies, stay singletons: delta-encoding
/// multi-hundred-megabase mixtures spends time and RAM for negligible savings.
const MAX_CLUSTER_BASES: u64 = 32_000_000;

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
        let profile = &profiles[entry as usize];
        let sketch = score_sketch(&profile.sketch);
        if sketch.len() < MIN_SEEDS || profile.bases > MAX_CLUSTER_BASES {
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
                let similar = similarity(sketch, score_sketch(&profiles[leader as usize].sketch))?;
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

/// Orders clusters as grown groups: from the unplaced cluster with the first input entry, a group
/// takes next the cluster that saves the most bases beside any of its clusters, up to the caps of a
/// pack, and the best link out of a full group starts the next. Threads never change the result.
fn chain_clusters(profiles: &[Profile], mut clusters: Vec<Cluster>) -> Vec<Cluster> {
    clusters.sort_unstable_by_key(|cluster| cluster.first);
    let rep = |index: usize| &profiles[clusters[index].members[0] as usize];
    let keys_of = |index: usize| {
        let sketch = &rep(index).sketch;
        match score_sketch(sketch).len() >= MIN_SEEDS {
            true => link_keys(sketch).0,
            false => &[][..],
        }
    };
    let score = |low: u32, high: u32| link_score(rep(low as usize), rep(high as usize));
    let links = link_owners(clusters.len(), keys_of, |_| None, score);
    let sizes: Vec<(u64, u64)> = (clusters.iter())
        .map(|cluster| {
            let members = cluster.members.iter();
            let bases = members.map(|&member| profiles[member as usize].bases).sum();
            (bases, cluster.members.len() as u64)
        })
        .collect();
    let caps = GroupCaps {
        bases: GROUP_BASES,
        entries: GROUP_ENTRIES,
    };
    let order = grow_groups(&links, &sizes, 0..clusters.len() as u32, caps);
    let mut slots: Vec<Option<Cluster>> = clusters.into_iter().map(Some).collect();
    (order.into_iter())
        .filter_map(|(index, _)| slots[index as usize].take())
        .collect()
}

/// What storing clusters of representatives `a` and `b` side by side saves: the bases that their
/// shared link keys below a common threshold stand for, weighted up by the larger containment, or
/// nothing below `MIN_LINK` shared keys. A shared cassette counts though the containment is low.
fn link_score(a: &Profile, b: &Profile) -> u64 {
    let ((left, left_top), (right, right_top)) = (link_keys(&a.sketch), link_keys(&b.sketch));
    let below = left_top.min(right_top);
    let within = |keys: &[u64]| keys.partition_point(|&hash| hash <= below);
    let (left, right) = (&left[..within(left)], &right[..within(right)]);
    let shared = shared_count(left, right);
    if shared < MIN_LINK {
        return 0;
    }
    let bases = |profile: &Profile, held: usize| {
        u128::from(profile.bases) * u128::from(shared) / held as u128
    };
    let saved = bases(a, left.len()).min(bases(b, right.len()));
    let high = u128::from(shared * SCORE_ONE / left.len().min(right.len()) as u64);
    ((saved * (u128::from(SCORE_ONE) + high)) >> 16) as u64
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

/// The anchor of a seed location: the mixed key's bits 26 to 58 (below `ANCHOR_LIMIT` its top
/// bits are zero) and the position in the entry, as one sortable word.
#[inline]
pub(crate) fn anchor_of(key: u64, position: u32) -> Option<u64> {
    let mixed = mix_key(key);
    (mixed < ANCHOR_LIMIT).then(|| ((mixed >> 26) << 32) | u64::from(position))
}

/// Anchors of the entries of a build, filled by the threads that spill seed records.
pub(crate) struct AnchorStore {
    stripes: Vec<Mutex<FastMap<u32, Vec<u64>>>>,
}

impl AnchorStore {
    pub(crate) fn new() -> Self {
        Self {
            stripes: (0..STRIPES).map(|_| Mutex::default()).collect(),
        }
    }

    /// Adds anchors of `entry`.
    pub(crate) fn add(&self, entry: u32, anchors: &[u64]) {
        if anchors.is_empty() {
            return;
        }
        let mut stripe = lock(&self.stripes[entry as usize % STRIPES]);
        stripe.entry(entry).or_default().extend_from_slice(anchors);
    }

    /// The anchors of each entry that has any, sorted.
    pub(crate) fn take(self) -> FastMap<u32, Vec<u64>> {
        let mut anchors = FastMap::default();
        for stripe in self.stripes {
            let stripe = stripe
                .into_inner()
                .unwrap_or_else(|poison| poison.into_inner());
            for (entry, mut list) in stripe {
                list.sort_unstable();
                list.dedup();
                anchors.insert(entry, list);
            }
        }
        anchors
    }
}

/// The contig maps of the entries whose contigs move, by input entry.
pub(crate) type ContigMaps = FastMap<u32, ContigMap>;

/// Where the contigs of a cluster member lie in its stored order. Draft assemblies list their
/// contigs in any order, which scatters the bins of the seeds they share.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct ContigMap {
    /// Start of each contig in the input order, ascending.
    starts: Vec<u64>,
    /// Start of each contig in the stored order, by input contig.
    moved: Vec<u64>,
    /// The input contig at each stored place.
    order: Vec<u32>,
}

impl ContigMap {
    /// The map that stores the contigs of `ranges`, in input order, at the places of `order`.
    pub(crate) fn new(ranges: &[Range<u64>], order: Vec<u32>) -> Self {
        let mut moved = vec![0; ranges.len()];
        let mut start = 0;
        for &contig in &order {
            moved[contig as usize] = start;
            start += ranges[contig as usize].end - ranges[contig as usize].start;
        }
        Self {
            starts: ranges.iter().map(|range| range.start).collect(),
            moved,
            order,
        }
    }

    /// Whether the map keeps the input order.
    fn is_identity(&self) -> bool {
        self.order
            .iter()
            .enumerate()
            .all(|(at, &contig)| at == contig as usize)
    }

    /// The input contig at each stored place.
    pub(crate) fn order(&self) -> &[u32] {
        &self.order
    }

    /// The stored position of an input position.
    #[inline]
    fn moved_to(&self, position: u64) -> u64 {
        let contig = self.starts.partition_point(|&start| start <= position) - 1;
        self.moved[contig] + position - self.starts[contig]
    }

    /// The bin of an input position in the stored order.
    #[inline]
    pub(crate) fn bin_of(&self, position: u64, bin_bits: u32) -> u32 {
        (self.moved_to(position) >> bin_bits) as u32
    }
}

/// The contig maps of the clusters of `plan`, by input entry, for the entries whose contigs
/// move: the representative stores its contigs in the order that the contigs of the other
/// members bridge, and they follow it. `ranges` gives the contigs of an input entry.
pub(crate) fn plan_layouts(
    plan: &OrderPlan,
    anchors: &FastMap<u32, Vec<u64>>,
    ranges: &(dyn Fn(u32) -> Result<Vec<Range<u64>>, IndexError> + Sync),
) -> Result<ContigMaps, IndexError> {
    let clusters: Vec<usize> = (0..plan.cluster_spans.len())
        .filter(|&cluster| plan.cluster_spans[cluster].len() > 1)
        .collect();
    let maps = clusters
        .par_iter()
        .map(|&cluster| {
            let logical = |physical: u32| plan.to_logical[physical as usize];
            let rep = logical(plan.rep_of[cluster]);
            let members = plan.cluster_spans[cluster].clone().map(logical);
            cluster_layouts(
                rep,
                members.filter(|&member| member != rep),
                anchors,
                ranges,
            )
        })
        .collect::<Result<Vec<_>, _>>()?;
    Ok(maps.into_iter().flatten().collect())
}

/// A member of a cluster as its layout sees it: its contigs, and its anchors shared with the
/// representative as (member position, representative position), by member position.
struct Matched {
    entry: u32,
    ranges: Vec<Range<u64>>,
    pairs: Vec<(u64, u64)>,
}

/// The contig maps of the representative `rep` and of the `members` of one cluster.
fn cluster_layouts(
    rep: u32,
    members: impl Iterator<Item = u32>,
    anchors: &FastMap<u32, Vec<u64>>,
    ranges: &(dyn Fn(u32) -> Result<Vec<Range<u64>>, IndexError> + Sync),
) -> Result<Vec<(u32, ContigMap)>, IndexError> {
    let Some(places) = anchors.get(&rep).map(|list| unique_anchors(list)) else {
        return Ok(Vec::new());
    };
    let mut matched = Vec::new();
    for entry in members {
        let Some(list) = anchors.get(&entry) else {
            continue;
        };
        let mut pairs = Vec::new();
        let mut at = 0;
        for (key, position) in unique_anchors(list) {
            at += places[at..].partition_point(|&(other, _)| other < key);
            if let Some(&(_, place)) = places.get(at).filter(|&&(other, _)| other == key) {
                pairs.push((u64::from(position), u64::from(place)));
            }
        }
        pairs.sort_unstable();
        matched.push(Matched {
            entry,
            ranges: ranges(entry)?,
            pairs,
        });
    }
    let rep_ranges = ranges(rep)?;
    let rep_map = ContigMap::new(&rep_ranges, bridged_order(&rep_ranges, &matched));
    let mut maps = Vec::with_capacity(matched.len() + 1);
    for member in matched.into_iter().filter(|member| member.ranges.len() > 1) {
        let pairs: Vec<(u64, u64)> = (member.pairs.iter())
            .map(|&(position, place)| (position, rep_map.moved_to(place)))
            .collect();
        let map = ContigMap::new(&member.ranges, placed_order(&member.ranges, &pairs));
        if !map.is_identity() {
            maps.push((member.entry, map));
        }
    }
    if !rep_map.is_identity() {
        maps.push((rep, rep_map));
    }
    Ok(maps)
}

/// The anchors of a sorted list whose key occurs once, as (key, position), by key.
fn unique_anchors(list: &[u64]) -> Vec<(u32, u32)> {
    (list.chunk_by(|a, b| a >> 32 == b >> 32))
        .filter(|run| run.len() == 1)
        .map(|run| ((run[0] >> 32) as u32, run[0] as u32))
        .collect()
}

/// The pairs of `pairs` (by member position) in each of the contigs `ranges`.
fn pairs_by_contig<'a>(
    ranges: &'a [Range<u64>],
    pairs: &'a [(u64, u64)],
) -> impl Iterator<Item = (usize, &'a [(u64, u64)])> + 'a {
    let mut next = 0;
    ranges.iter().enumerate().map(move |(contig, range)| {
        let first = next + pairs[next..].partition_point(|&(position, _)| position < range.start);
        next = first + pairs[first..].partition_point(|&(position, _)| position < range.end);
        (contig, &pairs[first..next])
    })
}

/// Whether places rise along the member positions of `pairs`: a reverse complemented contig
/// meets the representative with falling places.
fn rises(pairs: &[(u64, u64)]) -> bool {
    let rising = pairs.windows(2).filter(|two| two[1].1 > two[0].1).count();
    2 * rising + 1 >= pairs.len()
}

/// The order of the representative's contigs `ranges` that the contigs of `members` bridge:
/// where a member contig runs from one representative contig into another, they are neighbours.
/// Greedy chains take the best supported neighbours; chains start by input order.
fn bridged_order(ranges: &[Range<u64>], members: &[Matched]) -> Vec<u32> {
    let contig_of = |place: u64| (ranges.partition_point(|range| range.start <= place) - 1) as u32;
    let mut votes: FastMap<(u32, u32), u32> = FastMap::default();
    let mut runs: Vec<(u32, Option<bool>)> = Vec::new();
    for member in members {
        for (_, inside) in pairs_by_contig(&member.ranges, &member.pairs) {
            runs.clear();
            for run in inside.chunk_by(|a, b| contig_of(a.1) == contig_of(b.1)) {
                let forward = (run.len() > 1).then(|| rises(run));
                runs.push((contig_of(run[0].1), forward));
            }
            for two in runs.windows(2) {
                let ((before, first), (after, second)) = (two[0], two[1]);
                // A run read backwards puts the contig after it before it.
                let link = match first.or(second) {
                    Some(true) => (before, after),
                    Some(false) => (after, before),
                    None => continue,
                };
                *votes.entry(link).or_default() += 1;
            }
        }
    }
    let mut links: Vec<((u32, u32), u32)> = votes.into_iter().collect();
    links.sort_unstable_by_key(|&(link, count)| (std::cmp::Reverse(count), link));
    let contigs = ranges.len();
    let (mut next, mut previous) = (vec![NONE; contigs], vec![NONE; contigs]);
    let mut chain: Vec<u32> = (0..contigs as u32).collect();
    let root = |chain: &mut Vec<u32>, mut contig: u32| {
        while chain[contig as usize] != contig {
            chain[contig as usize] = chain[chain[contig as usize] as usize];
            contig = chain[contig as usize];
        }
        contig
    };
    for ((before, after), _) in links {
        if before == after || next[before as usize] != NONE || previous[after as usize] != NONE {
            continue;
        }
        let (left, right) = (root(&mut chain, before), root(&mut chain, after));
        if left != right {
            chain[right as usize] = left;
            (next[before as usize], previous[after as usize]) = (after, before);
        }
    }
    let mut order = Vec::with_capacity(contigs);
    for head in (0..contigs as u32).filter(|&contig| previous[contig as usize] == NONE) {
        let mut contig = head;
        while contig != NONE {
            order.push(contig);
            contig = next[contig as usize];
        }
    }
    order
}

/// The stored order of a member's contigs `ranges` with `pairs` (by member position): contigs
/// by the estimated start of their span in the representative, ties by input order, then the
/// contigs without a shared anchor in input order.
fn placed_order(ranges: &[Range<u64>], pairs: &[(u64, u64)]) -> Vec<u32> {
    let mut placed: Vec<(i64, u32)> = Vec::new();
    let mut alone = Vec::new();
    let mut starts = Vec::new();
    for (contig, inside) in pairs_by_contig(ranges, pairs) {
        if inside.is_empty() {
            alone.push(contig as u32);
            continue;
        }
        let range = &ranges[contig];
        let forward = rises(inside);
        let length = (range.end - range.start) as i64;
        starts.clear();
        starts.extend(inside.iter().map(|&(position, place)| {
            let offset = (position - range.start) as i64;
            match forward {
                true => place as i64 - offset,
                false => place as i64 + offset - length,
            }
        }));
        let middle = starts.len() / 2;
        let (_, &mut start, _) = starts.select_nth_unstable(middle);
        placed.push((start, contig as u32));
    }
    placed.sort_unstable();
    placed
        .into_iter()
        .map(|(_, contig)| contig)
        .chain(alone)
        .collect()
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
