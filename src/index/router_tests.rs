//! Tests of contig routing: sketches, sorted runs, leader votes and slot pack formation.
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
    for k in [KEY_BASES, WIDE_KEY] {
        let forward = keys_of(&bases, k, 1);
        assert_eq!(forward, keys_of(&reverse_complement(&bases), k, 1));
        assert!(forward.windows(2).all(|pair| pair[0] < pair[1]));
        assert!(forward.iter().all(|&key| key < KEY_LIMIT));
        let expected = (20_000 - k as usize + 1) / 256;
        assert!(
            forward.len().abs_diff(expected) < 30,
            "{k}: {}",
            forward.len()
        );
    }
    let short = &bases[..300];
    let topped = keys_of(short, KEY_BASES, SHORT_FLOOR);
    let plain = keys_of(short, KEY_BASES, 1);
    assert!(topped.len() >= SHORT_FLOOR && topped.starts_with(&plain));
    assert!(topped[plain.len()..].iter().all(|&key| key >= KEY_LIMIT));
    assert_eq!(
        topped,
        keys_of(&reverse_complement(short), KEY_BASES, SHORT_FLOOR)
    );
    let mut gapped = bases.clone();
    for at in (10..gapped.len()).step_by(20) {
        gapped[at] = b'N';
    }
    assert!(keys_of(&gapped, KEY_BASES, SHORT_FLOOR).is_empty());
    assert_eq!(keys_of(&vec![b'A'; 300], KEY_BASES, SHORT_FLOOR).len(), 1);
}

/// The former bottom sketch: the `count` smallest distinct mixed values of canonical 21-mers.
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

/// Runs spilled to disk merge back into one sorted sequence with the records still in memory.
#[test]
fn runs_merge_sorted() {
    let directory = tempfile::tempdir().unwrap();
    let mut runs = Runs::new(directory.path().join("runs"), 1_000);
    let mut expected = Vec::new();
    let mut random = rng(0x5e2);
    for _ in 0..4_500 {
        let record = [random.random_range(0..50u64), expected.len() as u64];
        expected.push(record);
        runs.push(record).unwrap();
    }
    assert_eq!(runs.files.len(), 4);
    expected.sort_unstable();
    let merged: Vec<_> = runs.merge().unwrap().map(Result::unwrap).collect();
    assert_eq!(merged, expected);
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
    assert_eq!(routes.starts[1], 4);
}

/// Chains of leaders end at their first leader, and a contig never leads and follows at once.
#[test]
fn leader_chains_flatten() {
    let pair = |from: u64, to: u64| from << 32 | to;
    let leaders = vec![pair(1, 5), pair(2, 1), pair(3, 2), pair(4, 9), pair(6, 5)];
    let mut counts = RouteCounts::default();
    let (members, bounds) = flattened_groups(leaders, &mut counts);
    assert_eq!(
        (members, bounds),
        (vec![5, 1, 2, 3, 6, 9, 4], vec![0, 5, 7])
    );
    let looped: Vec<u64> = (0..40).map(|at| pair(at, at + 1)).collect();
    let (members, _) = flattened_groups(looped, &mut counts);
    let mut distinct = members.clone();
    distinct.sort_unstable();
    distinct.dedup();
    assert_eq!(distinct.len(), members.len());
    assert!(counts.deep > 0);
}

/// Groups fill packs in order up to 4,096 slots and 32,000,000 bases; a larger group is cut
/// into parts that join the open pack when they fit, a lone slot forms no pack, and dropped
/// samples leave their groups.
#[test]
fn packs_capped() {
    let mut members: Vec<Owner> = (0..5_000).map(|contig| owner(0, contig)).collect();
    let mut bounds = vec![0, members.len()];
    members.extend((5_000..5_100).map(|contig| owner(0, contig)));
    bounds.push(members.len());
    members.extend((0..20).map(|contig| owner(1, contig)));
    bounds.push(members.len());
    members.push(owner(0, 8_000));
    bounds.push(members.len());
    let lengths = [vec![1_000; 9_000], vec![3_000_000; 20]].concat();
    let mut routes = Routes {
        members,
        bounds,
        starts: vec![0, 9_000, 9_020],
        lengths,
        counts: RouteCounts::default(),
    };
    let packs = pack_groups(&routes);
    let shapes: Vec<(usize, u64)> = (packs.iter())
        .map(|pack| (pack.len(), pack.iter().map(|&o| routes.length(o)).sum()))
        .collect();
    assert_eq!(
        shapes,
        [(4_096, 4_096_000), (1_014, 31_004_000), (11, 30_001_000)]
    );
    assert_eq!(packs[1][0], owner(0, 4_096));
    assert_eq!(packs[2][..2], [owner(1, 10), owner(1, 11)]);
    routes.drop_samples(&[true, false]);
    let groups: Vec<&[Owner]> = routes.groups().collect();
    assert_eq!(groups.len(), 1);
    assert_eq!(groups[0].len(), 20);
}
