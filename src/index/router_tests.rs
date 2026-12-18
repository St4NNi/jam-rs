//! Tests of contig routing: sketches, sorted runs, leader votes and slot pack formation.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::*;
use crate::seeds::reverse_complement;
use crate::test_support::{random_bases, rng, with_substitutions};

/// Samples held in memory, each a list of contigs.
struct Held(Vec<Vec<Vec<u8>>>);

impl Samples for Held {
    fn count(&self) -> usize {
        self.0.len()
    }

    fn with_contigs(&self, sample: usize, visit: &mut ContigVisit<'_>) -> Result<(), IndexError> {
        (self.0[sample].iter().enumerate()).try_for_each(|(contig, bases)| visit(contig, bases))
    }
}

/// Keys are the same on both strands, skip k-mers with other bytes, are distinct and sorted, and
/// a sequence without a clean k-mer has none.
#[test]
fn bottom_keys_canonical() {
    let bases = random_bases(&mut rng(0x5e1), 2_000);
    let forward: Vec<u64> = bottom_keys(&bases, 4).collect();
    let reverse: Vec<u64> = bottom_keys(&reverse_complement(&bases), 4).collect();
    assert_eq!(forward.len(), 4);
    assert_eq!(forward, reverse);
    assert!(forward.is_sorted() && forward.windows(2).all(|pair| pair[0] < pair[1]));
    assert_eq!(bottom_keys(&bases, 2).collect::<Vec<_>>(), forward[..2]);
    let mut gapped = bases.clone();
    for at in (10..2_000).step_by(20) {
        gapped[at] = b'N';
    }
    assert_eq!(bottom_keys(&gapped, 4).count(), 0);
    assert_eq!(bottom_keys(&vec![b'A'; 300], 4).count(), 1);
}

/// Runs spilled to disk merge back into one sorted sequence with the records still in memory.
#[test]
fn runs_merge_sorted() {
    let directory = tempfile::tempdir().unwrap();
    let mut runs = Runs::new(directory.path().join("runs"), 1_000);
    let mut expected = Vec::new();
    let mut random = rng(0x5e2);
    for _ in 0..4_500 {
        let record = [
            rand::RngExt::random_range(&mut random, 0..50u64),
            expected.len() as u64,
        ];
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
    let mut groups = routes.groups.clone();
    groups.sort();
    let expected = vec![
        vec![owner(0, 0), owner(1, 1)],
        vec![owner(0, 3), owner(2, 3)],
        vec![owner(1, 2), owner(2, 0)],
        vec![owner(2, 2), owner(3, 0)],
    ];
    assert_eq!(groups, expected);
    assert_eq!(routes.length(owner(2, 1)), 200);
    assert_eq!(routes.lengths[0].len(), 4);
}

/// Chains of leaders end at their first leader, and a contig never leads and follows at once.
#[test]
fn leader_chains_flatten() {
    let leaders = vec![(1, 5), (2, 1), (3, 2), (4, 9), (6, 5)];
    let groups = flattened_groups(leaders);
    assert_eq!(groups, vec![vec![5, 1, 2, 3, 6], vec![9, 4]]);
    let looped: Vec<(Owner, Owner)> = (0..40).map(|at| (at, at + 1)).collect();
    let groups = flattened_groups(looped);
    let members: Vec<Owner> = groups.iter().flatten().copied().collect();
    let mut distinct = members.clone();
    distinct.sort_unstable();
    distinct.dedup();
    assert_eq!(distinct.len(), members.len());
}

/// Groups fill packs in order up to 4,096 slots and 32,000,000 bases; a larger group is cut
/// into parts that join the open pack when they fit, and a lone slot forms no pack.
#[test]
fn packs_capped() {
    let lengths = vec![vec![1_000; 9_000], vec![3_000_000; 20]];
    let mut groups = vec![
        (0..5_000)
            .map(|contig| owner(0, contig))
            .collect::<Vec<_>>(),
    ];
    groups.push((5_000..5_100).map(|contig| owner(0, contig)).collect());
    groups.push((0..20).map(|contig| owner(1, contig)).collect());
    groups.push(vec![owner(0, 8_000)]);
    let routes = Routes { groups, lengths };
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
    let alone = Routes {
        groups: vec![vec![owner(0, 1)]],
        lengths: vec![vec![1_000; 2]],
    };
    assert!(pack_groups(&alone).is_empty());
}
