//! Tests of sequence-only shard plans: profiles, inverted lists, invariance under names and
//! input order, mosaic neighbours, and minimax cuts on two loads.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::*;
use crate::test_support::rng;
use rand::RngExt;
use std::collections::BTreeSet;

/// Inverted lists hold each key's owners once, ascending, whatever repeats an owner has.
#[test]
fn inverted_runs_exact() {
    let mut random = rng(0x9a02);
    let pool: Vec<u64> = (0..300).map(|_| random.random()).collect();
    let keys: Vec<Vec<u64>> = (0..500)
        .map(|_| {
            let count = random.random_range(0..40);
            (0..count)
                .map(|_| pool[random.random_range(0..pool.len())])
                .collect()
        })
        .collect();
    let index = Inverted::new(keys.len(), |owner| &keys[owner][..]).unwrap();
    for &hash in &pool {
        let owners: Vec<u32> = index.postings[index.run(hash)]
            .iter()
            .map(|&posting| owner_of(posting))
            .collect();
        let expected: Vec<u32> = (0..keys.len() as u32)
            .filter(|&owner| keys[owner as usize].contains(&hash))
            .collect();
        assert_eq!(owners, expected);
    }
    assert!(index.run(random.random()).is_empty());
}

/// Gut-like small samples and soil-like large samples with denser seeds, in two blocks: the cut
/// keeps every shard within 10% of the mean in both bytes and seed locations.
#[test]
fn dual_cut_balanced() {
    let mut random = rng(0x9a05);
    let mut loads: Vec<Load> = Vec::new();
    for _ in 0..240 {
        let bytes = random.random_range(40_000_000..120_000_000u64);
        let density = random.random_range(95..105u64);
        loads.push([bytes, bytes / 10 * density / 100]);
    }
    for _ in 0..60 {
        let bytes = random.random_range(200_000_000..700_000_000u64);
        let density = random.random_range(103..113u64);
        loads.push([bytes, bytes / 10 * density / 100]);
    }
    let links = vec![0u64; loads.len()];
    for shards in [4, 8] {
        let ranges = balanced_cut(&loads, &links, shards, [u64::MAX; 2]);
        assert_eq!(ranges.len(), shards);
        assert_eq!((ranges[0].start, ranges[shards - 1].end), (0, loads.len()));
        for side in 0..2 {
            let sums: Vec<u64> = (ranges.iter())
                .map(|range| loads[range.clone()].iter().map(|load| load[side]).sum())
                .collect();
            let mean = sums.iter().sum::<u64>() as f64 / shards as f64;
            let worst = (sums.iter())
                .map(|&sum| (sum as f64 / mean - 1.0).abs())
                .fold(0.0, f64::max);
            eprintln!("{shards} shards, load {side}: largest deviation {worst:.4} of the mean");
            assert!(worst <= 0.10, "{shards} shards, load {side}: {sums:?}");
        }
    }
}

/// With one load, the cut reaches the same smallest maximum as the minimax cut of a reshard.
#[test]
fn single_load_minimax() {
    let mut random = rng(0x9a06);
    for round in 0..40 {
        let count = random.random_range(1..60);
        let weights: Vec<u64> = (0..count)
            .map(|_| match random.random_range(0..4) {
                0 => random.random_range(1..100_000),
                _ => random.random_range(1..1_000),
            })
            .collect();
        let loads: Vec<Load> = weights.iter().map(|&weight| [0, weight]).collect();
        let links = vec![0u64; count];
        for shards in [1, 2, 3, 7, 16]
            .into_iter()
            .filter(|&shards| shards <= count)
        {
            let split =
                super::super::reshard::split_groups(&weights, crate::index::Split::Shards(shards));
            let largest = |ranges: &[Range<usize>]| {
                (ranges.iter())
                    .map(|range| weights[range.clone()].iter().sum::<u64>())
                    .max()
                    .unwrap()
            };
            let ranges = balanced_cut(&loads, &links, shards, [u64::MAX; 2]);
            assert_eq!(ranges.len(), shards, "round {round}");
            assert!(ranges.iter().all(|range| !range.is_empty()));
            assert_eq!(largest(&ranges), largest(&split.unwrap()), "round {round}");
        }
    }
}

/// Where several cuts are about as even, the cut falls at the weakest link; a weak link far from
/// the even share does not pull it.
#[test]
fn cut_prefers_weak() {
    // A heavy first entry leaves two cuts with the smallest maximum, 17 and 18.
    let mut loads = vec![[10u64, 10u64]; 40];
    loads[0] = [60, 60];
    for (weak, expected) in [(17, 17), (18, 18), (10, 17)] {
        let mut links = vec![100u64; 40];
        links[weak] = 1;
        let ranges = balanced_cut(&loads, &links, 2, [u64::MAX; 2]);
        assert_eq!(ranges, [0..expected, expected..40], "weak link at {weak}");
    }
}

/// Grown groups keep within their caps, start fresh where no link leads on, and place every
/// owner once; the seeds order fresh starts.
#[test]
fn groups_grow_capped() {
    // Owners 0-3 form a chain of links, owner 4 links to 3 only, 5 and 6 stand alone.
    let pairs = [(0u32, 1u32, 50u64), (1, 2, 40), (2, 3, 30), (3, 4, 20)];
    let keys: Vec<Vec<u64>> = (0..7u64)
        .map(|owner| {
            let linked = pairs
                .iter()
                .filter(|&&(low, high, _)| u64::from(low) == owner || u64::from(high) == owner);
            linked
                .flat_map(|&(low, high, _)| {
                    [
                        u64::from(low) << 32 | u64::from(high),
                        u64::from(low) << 40 | u64::from(high),
                    ]
                })
                .collect()
        })
        .collect();
    let score = |low: u32, high: u32| {
        (pairs.iter())
            .find(|&&(a, b, _)| (a, b) == (low, high))
            .map_or(0, |&(.., score)| score)
    };
    let links = link_owners(7, |owner| &keys[owner][..], |_| None, score);
    assert_eq!(links.edges.len(), 2 * pairs.len());
    let sizes = vec![(10u64, 1u64); 7];
    let wide = GroupCaps {
        bases: 1_000,
        entries: 100,
    };
    let order = grow_groups(&links, &sizes, [6, 5, 4, 3, 2, 1, 0], wide);
    assert_eq!(
        order,
        [(6, 0), (5, 0), (4, 0), (3, 20), (2, 30), (1, 40), (0, 50)]
    );
    let narrow = GroupCaps {
        bases: 20,
        entries: 100,
    };
    let order = grow_groups(&links, &sizes, 0..7, narrow);
    assert_eq!(
        order,
        [(0, 0), (1, 50), (2, 40), (3, 30), (4, 20), (5, 0), (6, 0)]
    );
    let placed: BTreeSet<u32> = order.iter().map(|&(owner, _)| owner).collect();
    assert_eq!(placed.len(), 7);
}
