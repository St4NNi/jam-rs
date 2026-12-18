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
