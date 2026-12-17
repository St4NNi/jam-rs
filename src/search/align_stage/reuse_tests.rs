//! Parity of whole searches with and without exact-input reuse of stage 3 across entries.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::ReuseCounts;
use crate::index::Shard;
use crate::search::{DropReason, EntryEvent, SearchConfig, SearchStage, Searcher};
use crate::seeds::reverse_complement;
use crate::test_support::{
    diverged, random_bases, rng, search_config, search_with, test_shard, without_times,
};
use std::collections::BTreeMap;

/// Stage 3 on four threads with `flank` bases around each candidate bin.
fn config(flank: u64) -> SearchConfig {
    SearchConfig {
        last_stage: SearchStage::Align,
        flank,
        ..search_config(4)
    }
}

/// Searches with and without reuse, checks that every event of every entry (decisions,
/// fragments, CIGARs, coordinates, scores, alternatives, work) and the summary are equal, and
/// returns the reuse counts.
fn parity(shard: &Shard, query: &[u8], config: &SearchConfig) -> (ReuseCounts, Events) {
    let reused = Searcher::new(shard).unwrap();
    let (summary, events) = search_with(&reused, query, false, config, false);
    let plain = Searcher::new(shard).unwrap().with_reuse(false);
    let (plain_summary, plain_events) = search_with(&plain, query, false, config, false);
    assert_eq!(events, plain_events);
    assert_eq!(without_times(summary), without_times(plain_summary));
    assert_eq!(plain.reuse_counts(), ReuseCounts::default());
    let counts = reused.reuse_counts();
    eprintln!("reuse claims: {counts:?}");
    (counts, events)
}

type Events = BTreeMap<u32, Vec<EntryEvent>>;

fn confirmed(events: &Events) -> usize {
    (events.values())
        .filter(|list| matches!(list.last(), Some(EntryEvent::Confirmed { .. })))
        .count()
}

/// One genome copied into many entries: exact clones, a change outside the windows, a change
/// inside them, an extra contig before it, reverse complements and a shifted copy. Clones share
/// classes, and every result equals the search without reuse, also without the first clone.
#[test]
fn clonal_entries_parity() {
    let directory = tempfile::tempdir().unwrap();
    let mut random = rng(71);
    let genome = random_bases(&mut random, 40_000);
    let mut entries: Vec<Vec<Vec<u8>>> = (0..10).map(|_| vec![genome.clone()]).collect();
    let mut outside = genome.clone();
    outside[1_000] = if outside[1_000] == b'A' { b'C' } else { b'A' };
    let mut inside = genome.clone();
    inside[19_500] = if inside[19_500] == b'A' { b'C' } else { b'A' };
    entries.push(vec![outside]);
    entries.push(vec![inside]);
    entries.push(vec![random_bases(&mut random, 700), genome.clone()]);
    entries.push(vec![reverse_complement(&genome)]);
    entries.push(vec![reverse_complement(&genome)]);
    let shifted = [
        &genome[..5_000],
        &random_bases(&mut random, 50)[..],
        &genome[5_000..],
    ]
    .concat();
    entries.push(vec![shifted]);
    for _ in 0..4 {
        entries.push(vec![random_bases(&mut random, 30_000)]);
    }
    let shard = test_shard(directory.path(), &entries);
    let query = diverged(&mut random, &genome[18_000..21_000], 0.99);
    let (counts, events) = parity(&shard, &query, &config(8_192));
    assert_eq!(confirmed(&events), 16, "{counts:?}");
    // Ten clones and the copy changed outside its windows share one forward class, the two
    // reverse complements another: at most seven distinct inputs lead.
    assert!(counts.hits + counts.busy >= 10, "{counts:?}");
    assert!(counts.leads <= 7, "{counts:?}");
    let skipped = SearchConfig {
        skip_entry: Some(0),
        ..config(8_192)
    };
    let (counts, events) = parity(&shard, &query, &skipped);
    assert_eq!(confirmed(&events), 15);
    assert!(counts.hits + counts.busy >= 9, "{counts:?}");
}

/// Short contigs read whole, so their windows end at both contig ends, with ambiguity bytes:
/// clones of a contig the query aligns to but that fails the identity rule share their exact
/// negative, and clones it qualifies on share their hit.
#[test]
fn negatives_edges_parity() {
    let directory = tempfile::tempdir().unwrap();
    let mut random = rng(72);
    let mut near = random_bases(&mut random, 6_000);
    near[100..140].fill(b'N');
    near[5_900] = b'R';
    let query = near[1_000..4_000].to_vec();
    let far = [
        &near[..1_000],
        &diverged(&mut random, &near[1_000..4_000], 0.96)[..],
        &near[4_000..],
    ]
    .concat();
    let mut entries: Vec<Vec<Vec<u8>>> = Vec::new();
    for _ in 0..6 {
        entries.push(vec![near.clone()]);
        entries.push(vec![far.clone()]);
    }
    let shard = test_shard(directory.path(), &entries);
    let mut config = config(8_192);
    config.rule.min_identity = 0.97;
    let (counts, events) = parity(&shard, &query, &config);
    assert_eq!(confirmed(&events), 6, "{events:?}");
    let negatives = (events.values())
        .filter(|list| {
            matches!(
                list.last(),
                Some(EntryEvent::Dropped {
                    stage: SearchStage::Align,
                    reason: DropReason::Decision,
                    ..
                })
            )
        })
        .count();
    assert_eq!(negatives, 6, "{events:?}");
    assert!(counts.hits + counts.busy >= 8, "{counts:?}");
}

/// Narrow flanks make windows grow while they align: a grown contig examined bases beyond its
/// input, so it gives nothing to reuse, and the results still equal the search without reuse.
#[test]
fn growing_windows_parity() {
    let directory = tempfile::tempdir().unwrap();
    let mut random = rng(73);
    let genome = random_bases(&mut random, 60_000);
    let entries: Vec<Vec<Vec<u8>>> = (0..6).map(|_| vec![genome.clone()]).collect();
    let shard = test_shard(directory.path(), &entries);
    let query = diverged(&mut random, &genome[25_000..29_000], 0.99);
    let (counts, events) = parity(&shard, &query, &config(500));
    assert_eq!(confirmed(&events), 6);
    assert_eq!(counts.hits, 0, "{counts:?}");
}
