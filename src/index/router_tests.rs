//! Tests of contig routing: sampled keys, sorted runs, weighted votes, leader groups, units and
//! slot pack formation.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::*;
use crate::seeds::reverse_complement;
use crate::test_support::{random_bases, rng, with_substitutions};
use rand::RngExt;

/// Samples held in memory, each a list of contigs.
struct Held(Vec<Vec<Vec<u8>>>);

impl Samples for Held {
    fn count(&self) -> usize {
        self.0.len()
    }

    fn extent(&self, sample: usize) -> Result<Extent, IndexError> {
        let contigs = &self.0[sample];
        Ok(Extent {
            contigs: contigs.len() as u64,
            bases: contigs.iter().map(|contig| contig.len() as u64).sum(),
        })
    }

    fn with_contigs(&self, sample: usize, visit: &mut ContigVisit<'_>) -> Result<(), IndexError> {
        (self.0[sample].iter().enumerate()).try_for_each(|(contig, bases)| visit(contig, bases))
    }
}

/// The keys of `bases` with `floor` keys at least, in a new list.
fn keys_of(bases: &[u8], k: u32, floor: usize) -> Vec<u64> {
    let mut keys = Vec::new();
    sampled_keys(bases, k, floor, &mut keys);
    keys
}

/// Keys are the same on both strands, distinct and sorted, below the limit unless a short
/// contig tops them up, skip k-mers with other bytes, and a sequence without a clean k-mer has
/// none.
#[test]
fn sampled_keys_canonical() {
    let bases = random_bases(&mut rng(0x5e1), 20_000);
    let k = KEY_BASES;
    let forward = keys_of(&bases, k, 1);
    assert_eq!(forward, keys_of(&reverse_complement(&bases), k, 1));
    assert!(forward.windows(2).all(|pair| pair[0] < pair[1]));
    let under_limit = forward.iter().filter(|&&key| key < KEY_LIMIT).count();
    let expected = (20_000 - k as usize + 1) / 128;
    assert!(
        under_limit.abs_diff(expected) < 40,
        "{k}: {under_limit} vs {expected}"
    );
    let short = &bases[..300];
    let topped = keys_of(short, KEY_BASES, SHORT_FLOOR);
    let plain = keys_of(short, KEY_BASES, 1);
    assert!(topped.len() >= SHORT_FLOOR && plain.iter().all(|k| topped.contains(k)));
    assert_eq!(
        topped,
        keys_of(&reverse_complement(short), KEY_BASES, SHORT_FLOOR)
    );
    // Exact containment: any clean 256-bp slice shares a key with the long contig containing it.
    for start in (0..18_000).step_by(317) {
        let slice = &bases[start..start + 256];
        let sk = keys_of(slice, k, SHORT_FLOOR);
        assert!(
            sk.iter().any(|key| forward.binary_search(key).is_ok()),
            "missing containment at {start}"
        );
    }
    let mut gapped = bases.clone();
    for at in (10..gapped.len()).step_by(20) {
        gapped[at] = b'N';
    }
    assert!(keys_of(&gapped, KEY_BASES, SHORT_FLOOR).is_empty());
    assert_eq!(keys_of(&vec![b'A'; 300], KEY_BASES, SHORT_FLOOR).len(), 1);
}

/// The former bottom sketch: the `count` smallest distinct mixed values of canonical k-mers.
fn bottom_keys(bases: &[u8], count: usize) -> Vec<u64> {
    let mask = (1u64 << (2 * KEY_BASES)) - 1;
    let (mut forward, mut reverse, mut valid) = (0u64, 0u64, 0u32);
    let mut all = Vec::new();
    for &byte in bases {
        let Some(code) = base_code(byte) else {
            valid = 0;
            continue;
        };
        let code = u64::from(code);
        forward = ((forward << 2) | code) & mask;
        reverse = (reverse >> 2) | ((3 - code) << (2 * (KEY_BASES - 1)));
        valid += 1;
        if valid >= KEY_BASES {
            all.push(mix(forward.min(reverse)));
        }
    }
    all.sort_unstable();
    all.dedup();
    all.truncate(count);
    all
}

/// Whether two contigs share a key with the floors of routing, or with the former bottom
/// sketches of 3 keys below 1,024 bases and 8 above.
fn shared_keys(one: &[u8], other: &[u8], former: bool) -> bool {
    let sketch = |bases: &[u8]| {
        let short = bases.len() < SHORT_CONTIG as usize;
        let floor = if short { SHORT_FLOOR } else { LONG_FLOOR };
        match former {
            true => bottom_keys(bases, floor),
            false => keys_of(bases, KEY_BASES, floor),
        }
    };
    let (one, other) = (sketch(one), sketch(other));
    one.iter().any(|key| other.binary_search(key).is_ok())
}

/// Each sketch holds its former bottom sketch.
#[test]
fn sketches_hold_former() {
    let mut random = rng(0x5e11);
    for length in [300, 900, 1_100, 2_500, 20_000] {
        let bases = random_bases(&mut random, length);
        let floor = if length < 1_024 {
            SHORT_FLOOR
        } else {
            LONG_FLOOR
        };
        let keys = keys_of(&bases, KEY_BASES, floor);
        assert!(
            bottom_keys(&bases, floor)
                .iter()
                .all(|key| keys.contains(key))
        );
    }
}

/// Posting-only replay of containment and equal spans: a stretch of 300 to 1,000 bases inside
/// 50,000 at 95 to 100% identity shares a key far more often than with the former bottom
/// sketches, and two copies of one span share one at least as often.
#[test]
fn containment_recall() {
    let mut random = rng(0x5e10);
    let trials = 300;
    for span in [300, 600, 1_000, 2_000] {
        for identity in [1.0, 0.99, 0.95] {
            let (mut former, mut now) = (0, 0);
            for _ in 0..trials {
                let long = random_bases(&mut random, 50_000);
                let start = random.random_range(0..50_000 - span);
                let piece = with_substitutions(&mut random, &long[start..start + span], identity);
                former += usize::from(shared_keys(&piece, &long, true));
                now += usize::from(shared_keys(&reverse_complement(&piece), &long, false));
            }
            eprintln!("{span} bp in 50 kb at {identity}: former {former}, now {now} of {trials}");
            assert!(now * 10 >= former * 12 && now > former + trials / 5);
        }
        for identity in [1.0, 0.99, 0.95] {
            let (mut former, mut now) = (0, 0);
            for _ in 0..trials {
                let one = random_bases(&mut random, span);
                let other = with_substitutions(&mut random, &one, identity);
                former += usize::from(shared_keys(&one, &other, true));
                now += usize::from(shared_keys(&one, &other, false));
            }
            eprintln!("{span} bp copies at {identity}: former {former}, now {now} of {trials}");
            assert!(now >= former, "{span} {identity}");
        }
    }
}

/// Runs spilled to disk merge back into one sorted sequence with the records still in memory,
/// and coalescing runs sum the second words of each first word.
#[test]
fn runs_merge_sorted() {
    let directory = tempfile::tempdir().unwrap();
    let mut runs = Runs::new(directory.path().join("runs"), 1_000, false);
    let mut summed = Runs::new(directory.path().join("summed"), 1_000, true);
    let mut expected = Vec::new();
    let mut sums = [0u64; 50];
    let mut random = rng(0x5e2);
    for _ in 0..4_500 {
        let record = [random.random_range(0..50u64), expected.len() as u64];
        expected.push(record);
        runs.push(record).unwrap();
        summed.push(record).unwrap();
        sums[record[0] as usize] += record[1];
    }
    assert_eq!(runs.files.len(), 4);
    assert!(summed.files.is_empty());
    expected.sort_unstable();
    let merged: Vec<_> = runs.merge().unwrap().map(Result::unwrap).collect();
    assert_eq!(merged, expected);
    let merged: Vec<_> = summed.merge().unwrap().map(Result::unwrap).collect();
    let expected: Vec<[u64; 2]> = (0..50).map(|key| [key, sums[key as usize]]).collect();
    assert_eq!(merged, expected);
}

/// A run that ends inside a record fails the merge instead of ending it early.
#[test]
fn cut_runs_fail() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("run");
    let mut bytes: Vec<u8> = ([1u64, 2, 3, 4].iter())
        .flat_map(|word| word.to_le_bytes())
        .collect();
    std::fs::write(&path, &bytes).unwrap();
    let merged = Merged::open(std::slice::from_ref(&path), vec![[2, 0]]).unwrap();
    let whole: Vec<[u64; 2]> = merged.map(Result::unwrap).collect();
    assert_eq!(whole, [[1, 2], [2, 0], [3, 4]]);
    bytes.extend_from_slice(&[9; 5]);
    std::fs::write(&path, &bytes).unwrap();
    let cut: Vec<_> = Merged::open(&[path], Vec::new()).unwrap().collect();
    assert!(matches!(cut[0], Ok([1, 2])));
    assert!(matches!(cut[1..], [Err(IndexError::Format(_))]), "{cut:?}");
}

/// Shared contigs of three samples group under their longest copy; unique and short contigs,
/// and copies within one sample alone, stay out.
#[test]
fn shared_contigs_grouped() {
    let mut random = rng(0x5e3);
    let shared: Vec<Vec<u8>> = (0..3)
        .map(|at| random_bases(&mut random, 2_000 + 500 * at))
        .collect();
    let short = random_bases(&mut random, 200);
    let repeat = random_bases(&mut random, 1_500);
    let unique = |random: &mut _| random_bases(random, 3_000);
    let variant = |random: &mut _, bases: &[u8]| with_substitutions(random, bases, 0.995);
    let samples = Held(vec![
        vec![
            shared[0].clone(),
            unique(&mut random),
            short.clone(),
            repeat.clone(),
        ],
        vec![
            unique(&mut random),
            variant(&mut random, &shared[0]),
            shared[1].clone(),
        ],
        vec![
            reverse_complement(&shared[1][..1_800]),
            short.clone(),
            shared[2].clone(),
            repeat.clone(),
        ],
        vec![variant(&mut random, &shared[2]), unique(&mut random)],
    ]);
    let directory = tempfile::tempdir().unwrap();
    let routes = route(&samples, directory.path()).unwrap();
    assert_eq!(std::fs::read_dir(directory.path()).unwrap().count(), 0);
    let mut groups: Vec<Vec<Owner>> = routes.groups().map(<[Owner]>::to_vec).collect();
    groups.sort();
    let expected = vec![
        vec![owner(0, 0), owner(1, 1)],
        vec![owner(0, 3), owner(2, 3)],
        vec![owner(1, 2), owner(2, 0)],
        vec![owner(2, 2), owner(3, 0)],
    ];
    assert_eq!(groups, expected);
    assert_eq!(routes.length(owner(2, 1)), 200);
    assert_eq!((routes.contigs(0), routes.bases[3]), (4, 6_000));
    let counts = routes.counts;
    assert_eq!((counts.units, counts.contigs, counts.groups), (1, 13, 4));
    assert_eq!((counts.followers, counts.hot_keys, counts.deep), (4, 0, 0));
}

/// Short copies of 300 to 1,000 bases at 99% identity inside one long contig of another sample
/// follow it, and their group lists the longer followers first.
#[test]
fn contained_contigs_follow() {
    let mut random = rng(0x5e4);
    let long = random_bases(&mut random, 50_000);
    let mut samples = vec![vec![random_bases(&mut random, 4_000), long.clone()]];
    let mut spans = Vec::new();
    for at in 0..24 {
        let span = [300, 600, 1_000][at % 3];
        let start = random.random_range(0..long.len() - span);
        let piece = with_substitutions(&mut random, &long[start..start + span], 0.99);
        samples.push(vec![random_bases(&mut random, 3_000), piece]);
        spans.push(span);
    }
    let directory = tempfile::tempdir().unwrap();
    let routes = route(&Held(samples), directory.path()).unwrap();
    let group: Vec<&[Owner]> = routes.groups().collect();
    assert_eq!(group.len(), 1);
    assert_eq!(group[0][0], owner(0, 1));
    let followers: Vec<u64> = group[0][1..].iter().map(|&o| routes.length(o)).collect();
    assert!(followers.is_sorted_by(|a, b| a >= b));
    assert!(followers.len() >= 16, "{} of 24 followed", followers.len());
}

/// Keys of fewer owners and copies weigh more; hot keys past `HOT_OWNERS` are counted and
/// still route instead of dropping, and intra-sample copies vote with copy downweighting.
#[test]
fn votes_weighted() {
    assert_eq!(weight(2, 1), FULL_WEIGHT);
    assert!((3..=PACK_SLOTS).all(|owners| weight(owners, 1) <= weight(owners - 1, 1)));
    assert!(weight(3, 1) < weight(2, 1) && weight(PACK_SLOTS, 2) < MIN_SUPPORT);
    assert_eq!(weight(PACK_SLOTS, 1), MIN_SUPPORT);
    let directory = tempfile::tempdir().unwrap();
    let starts: Vec<u64> = (0..=HOT_OWNERS as u64 + 2).collect();
    let length = |ordinal: u32| 1_000 + ordinal % 7;
    let owners: Vec<u32> = (0..HOT_OWNERS as u32 + 1).collect();
    let mut counts = RouteCounts::default();
    let mut votes = Runs::new(directory.path().join("votes"), 1 << 20, true);
    let ballot = (&owners[..HOT_OWNERS], HOT_OWNERS, &starts[..]);
    vote(ballot, &length, &mut votes, &mut counts).unwrap();
    assert_eq!((counts.votes, counts.hot_keys), (HOT_OWNERS as u64 - 1, 0));
    let mut hot_votes = Runs::new(directory.path().join("hot"), 1 << 20, true);
    vote(
        (&owners[..], HOT_OWNERS + 1, &starts[..]),
        &length,
        &mut hot_votes,
        &mut counts,
    )
    .unwrap();
    assert_eq!(counts.hot_keys, 1);
    assert_eq!(counts.votes, 2 * HOT_OWNERS as u64 - 1);
    let (leaders, _) = elect(hot_votes, &length, &mut counts).unwrap();
    assert_eq!(leaders.len(), HOT_OWNERS);
    assert!(leaders.iter().all(|&pair| pair as u32 == 6));
    // Intra-sample duplicates also vote (downweighted by copies = 3).
    let one = [0u32, 1, 2];
    let before_votes = counts.votes;
    let mut alone = Runs::new(directory.path().join("alone"), 1 << 20, true);
    vote((&one[..], 3, &[0, 5][..]), &length, &mut alone, &mut counts).unwrap();
    assert_eq!(counts.votes, before_votes + 2);
}

/// Hot keys exceeding `PACK_SLOTS` partition followers deterministically across top longest
/// leaders with strict DAG ordering, and intra-sample strain copies co-pack.
#[test]
fn hot_strata_route() {
    let directory = tempfile::tempdir().unwrap();
    let total = PACK_SLOTS + 64;
    let starts: Vec<u64> = (0..=total as u64).collect();
    let owners: Vec<u32> = (0..total as u32).collect();
    let length = |ordinal: u32| 1_000 + (ordinal % 17);
    let mut counts = RouteCounts::default();
    let mut votes = Runs::new(directory.path().join("strata"), 1 << 20, true);
    vote((&owners, total, &starts), &length, &mut votes, &mut counts).unwrap();
    assert_eq!(counts.hot_keys, 1);
    // Two strata -> two top leaders, all other owners vote for one of them.
    assert_eq!(counts.votes, (total - 2) as u64);
    for record in votes.merge().unwrap() {
        let [pair, _] = record.unwrap();
        let (f, l) = ((pair >> 32) as u32, pair as u32);
        assert!((length(l), Reverse(l)) > (length(f), Reverse(f)));
    }
    // Intra-sample strain copy inside a single sample groups together.
    let mut random = rng(0x5e9);
    let strain = random_bases(&mut random, 4_000);
    let copy = with_substitutions(&mut random, &strain, 0.99);
    let samples = Held(vec![vec![strain, copy, random_bases(&mut random, 3_000)]]);
    let routes = route(&samples, directory.path()).unwrap();
    let groups: Vec<&[Owner]> = routes.groups().collect();
    assert_eq!(groups, [&[owner(0, 0), owner(0, 1)][..]]);
}

/// A follower takes the leader of the most weight, and links its group to the second-best one;
/// a leader below support leads nothing, and a long contig needs at least two shared keys.
#[test]
fn leaders_elected() {
    let directory = tempfile::tempdir().unwrap();
    let length = |ordinal: u32| if ordinal == 4 { 2_000 } else { 1_000 + ordinal };
    let mut votes = Runs::new(directory.path().join("votes"), 1 << 20, true);
    let pair = |from: u64, to: u64| from << 32 | to;
    for record in [
        [pair(1, 5), vote_word(1, MIN_SUPPORT)],
        [pair(1, 6), vote_word(1, MIN_SUPPORT)],
        [pair(1, 5), vote_word(1, 1)],
        [pair(2, 7), vote_word(1, MIN_SUPPORT - 1)],
        [pair(3, 8), vote_word(1, FULL_WEIGHT)],
        [pair(3, 9), vote_word(1, FULL_WEIGHT)],
        [pair(4, 9), vote_word(1, FULL_WEIGHT)],
    ] {
        votes.push(record).unwrap();
    }
    let mut counts = RouteCounts::default();
    let (leaders, links) = elect(votes, &length, &mut counts).unwrap();
    assert_eq!(leaders, [pair(1, 5), pair(3, 9)]);
    assert_eq!(links, [pair(1, 6), pair(3, 8)]);
    assert_eq!((counts.followers, counts.weak), (2, 2));
}

/// Chains of leaders end at their first leader, groups list longer followers first, linked
/// groups come together, and a contig never leads and follows at once.
#[test]
fn leader_chains_flatten() {
    let pair = |from: u64, to: u64| from << 32 | to;
    let length = |ordinal: u32| 100 + ordinal;
    let leaders = vec![pair(1, 5), pair(2, 1), pair(3, 2), pair(4, 9), pair(6, 5)];
    let mut counts = RouteCounts::default();
    let (members, bounds) = flattened_groups(leaders.clone(), Vec::new(), &length, &mut counts);
    assert_eq!(
        (members, bounds),
        (vec![5, 6, 3, 2, 1, 9, 4], vec![0, 5, 7])
    );
    let leaders = [leaders, vec![pair(10, 12), pair(11, 14)]].concat();
    let links = vec![pair(10, 4), pair(2, 3)];
    let (members, bounds) = flattened_groups(leaders, links, &length, &mut counts);
    assert_eq!(members, [5, 6, 3, 2, 1, 14, 11, 12, 10, 9, 4]);
    assert_eq!(bounds, [0, 5, 7, 9, 11]);
    assert_eq!(counts.links, 1);
    let looped: Vec<u64> = (0..40).map(|at| pair(at, at + 1)).collect();
    let (members, _) = flattened_groups(looped, Vec::new(), &length, &mut counts);
    let mut distinct = members.clone();
    distinct.sort_unstable();
    distinct.dedup();
    assert_eq!(distinct.len(), members.len());
    assert!(counts.deep > 0);
}

/// Multi-follower groups precede pair groups, and links connect only groups in the same tier.
#[test]
fn linked_groups_adjacent() {
    let roots = [10, 20, 30, 40, 50];
    let spans = [1, 3, 2, 1, 1];
    let length = |ordinal: u32| 100 + ordinal;
    let link = |from: u64, to: u64| from << 32 | to;
    let links = vec![link(10, 40), link(40, 20), link(50, 30), link(30, 20)];
    let mut counts = RouteCounts::default();
    assert_eq!(
        linked_order(&roots, &spans, links, &length, &mut counts),
        [1, 2, 4, 3, 0]
    );
    assert_eq!(counts.links, 2);
}

/// Far more followers than the former cap of 16 Mi all keep their leader: no follower of a
/// large routing is cut.
#[test]
fn followers_uncapped() {
    let followers = (16u64 << 20) + 100_000;
    let leaders: Vec<u64> = (0..followers)
        .map(|follower| follower << 32 | (followers + follower % 1_000))
        .collect();
    let length = |ordinal: u32| ordinal;
    let mut counts = RouteCounts::default();
    let (members, bounds) = flattened_groups(leaders, Vec::new(), &length, &mut counts);
    assert_eq!(members.len() as u64, followers + 1_000);
    assert_eq!(
        (bounds.len(), counts.groups, counts.deep),
        (1_001, 1_000, 0)
    );
    let mut seen = vec![false; members.len()];
    for &member in &members {
        assert!(!std::mem::replace(&mut seen[member as usize], true));
    }
}

/// Units of fewer contigs route the same samples apart: each group stays in one unit, the
/// counts add up and every contig keeps its length.
#[test]
fn units_route_apart() {
    let mut random = rng(0x5e5);
    let shared: Vec<Vec<u8>> = (0..6).map(|_| random_bases(&mut random, 3_000)).collect();
    let samples: Vec<Vec<Vec<u8>>> = (0..6)
        .map(|sample| {
            let mut contigs = vec![random_bases(&mut random, 2_000)];
            contigs.extend(
                (0..3).map(|at| with_substitutions(&mut random, &shared[(sample + at) % 6], 0.995)),
            );
            contigs
        })
        .collect();
    let samples = Held(samples);
    let directory = tempfile::tempdir().unwrap();
    let whole = route(&samples, directory.path()).unwrap();
    let units = route_units(&samples, directory.path(), 8).unwrap();
    assert_eq!((whole.counts.units, units.counts.units), (1, 3));
    assert_eq!(units.counts.contigs, whole.counts.contigs);
    assert_eq!(units.counts.postings, whole.counts.postings);
    for group in units.groups() {
        let unit = parts(group[0]).0 / 2;
        assert!(group.iter().all(|&owner| parts(owner).0 / 2 == unit));
    }
    assert!(whole.groups().all(|group| group.len() == 3));
    assert!(units.groups().all(|group| group.len() == 2));
    for sample in 0..6 {
        for contig in 0..4 {
            let at = owner(sample, contig);
            assert_eq!(units.length(at), whole.length(at));
        }
    }
}

/// Groups fill packs in order up to their caps; a larger group is cut into parts that join the
/// open pack when they fit, a lone slot forms no pack, and dropped samples leave their groups.
#[test]
fn packs_capped() {
    let mut members: Vec<Owner> = (0..35_000).map(|contig| owner(0, contig)).collect();
    let mut bounds = vec![0, members.len()];
    members.extend((35_000..35_100).map(|contig| owner(0, contig)));
    bounds.push(members.len());
    members.extend((0..50).map(|contig| owner(1, contig)));
    bounds.push(members.len());
    members.push(owner(0, 38_000));
    bounds.push(members.len());
    let lengths = [vec![1_000; 39_000], vec![3_000_000; 50]].concat();
    let mut routes = Routes {
        members,
        bounds,
        starts: vec![0, 39_000, 39_050],
        lengths,
        bases: vec![39_000_000, 150_000_000],
        counts: RouteCounts::default(),
    };
    let packs = pack_groups(&routes, PACK_CAPS);
    let shapes: Vec<(usize, u64)> = (packs.iter())
        .map(|pack| (pack.len(), pack.iter().map(|&o| routes.length(o)).sum()))
        .collect();
    let mut expected = vec![(8_192, 8_192_000); 4];
    expected.push((2_332, 2_332_000));
    expected.extend(vec![(5, 15_000_000); 10]);
    assert_eq!(shapes, expected);
    assert_eq!(packs[4][..2], [owner(0, 32_768), owner(0, 35_000)]);
    assert_eq!(packs[5][..2], [owner(1, 0), owner(1, 1)]);
    assert_eq!(packs[6][..2], [owner(1, 5), owner(1, 6)]);
    let caps = PackCaps {
        slots: 8,
        bases: u64::MAX,
    };
    let first: Vec<Owner> = (35_000..35_008).map(|contig| owner(0, contig)).collect();
    assert_eq!(pack_groups(&routes, caps)[4_375], first);
    routes.drop_samples(&[true, false]);
    let groups: Vec<&[Owner]> = routes.groups().collect();
    assert_eq!(groups.len(), 1);
    assert_eq!(groups[0].len(), 50);
}

/// Dense groups (`len >= 3`) never mix with 2-contig pairs (`len == 2`) in the same pack, even
/// when interleaved after sample drops, and each pack emits leaders longest-first then followers
/// grouped by their original group order.
#[test]
fn packs_tiers_ordered() {
    // Interleaved groups: pair (0,1), dense (2,3,4), pair (5,6), dense (7,8,9,10).
    let members = vec![
        owner(0, 0),
        owner(0, 1),
        owner(0, 2),
        owner(0, 3),
        owner(0, 4),
        owner(0, 5),
        owner(0, 6),
        owner(0, 7),
        owner(0, 8),
        owner(0, 9),
        owner(0, 10),
    ];
    let bounds = vec![0, 2, 5, 7, 11];
    // Dense leaders: contig 2 (len 2000), contig 7 (len 5000); pair leaders: 0 (3000), 5 (6000).
    let lengths = vec![
        3_000, 1_000, 2_000, 1_500, 1_200, 6_000, 4_000, 5_000, 3_500, 2_500, 1_800,
    ];
    let routes = Routes {
        members,
        bounds,
        starts: vec![0, 11],
        lengths,
        bases: vec![31_500],
        counts: RouteCounts::default(),
    };
    let packs = pack_groups(&routes, PACK_CAPS);
    assert_eq!(packs.len(), 2);
    // Pack 0: dense tier only, leaders longest-first [7, 2], then followers [3, 4, 8, 9, 10].
    assert_eq!(
        packs[0],
        vec![
            owner(0, 7),
            owner(0, 2),
            owner(0, 3),
            owner(0, 4),
            owner(0, 8),
            owner(0, 9),
            owner(0, 10),
        ]
    );
    // Pack 1: pair tier only, leaders longest-first [5, 0], then followers [1, 6].
    assert_eq!(
        packs[1],
        vec![owner(0, 5), owner(0, 0), owner(0, 1), owner(0, 6)]
    );
}
