//! End-to-end tests of the search on small generated shards.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::align_stage::AlignStageConfig;
use super::control::{SearchControl, Stopped};
use super::driver::{BatchParts, SearchConfig, Searcher};
use super::events::{Completion, DropReason, EntryEvent, SearchStage};
use super::locate_stage::{GroupHints, prefetch_batch};
use super::query::lookups_bytes;
use crate::align::{Strand, format_cigar};
use crate::decide::{Fragment, QueryCoverage};
use crate::index::{
    BuildOptions, ContigTables, EntryInput, Location, Parameters, Shard, ShardOptions, build_shard,
};
use crate::seeds::{SeedScheme, reverse_complement};
use crate::storage::ReadCost;
use crate::test_support::{
    build_options, diverged, gated_shard, no_stop, parameters, random_bases, rng, search_config,
    search_events, search_with, shard_with_scheme, test_shard, without_times, write_entries,
};
use rand::RngExt;
use std::collections::BTreeMap;
use std::sync::Arc;
use std::sync::atomic::AtomicBool;
use std::sync::mpsc::sync_channel;

const QUERY_LENGTH: usize = 5_000;

/// 90% query coverage at 95% identity, on three threads.
fn config(last_stage: SearchStage) -> SearchConfig {
    SearchConfig {
        last_stage,
        flank: 1_000,
        ..search_config(3)
    }
}

/// A query whose every 21-mer differs from the entry in exactly two bases is found by the
/// lookups the rule takes (the test seeds have k = 21).
#[test]
fn two_seeds_found() {
    let directory = tempfile::tempdir().unwrap();
    let mut random = rng(0x2a);
    let piece = random_bases(&mut random, 1_500);
    let mut entries = vec![vec![
        [
            random_bases(&mut random, 2_000),
            piece.clone(),
            random_bases(&mut random, 2_000),
        ]
        .concat(),
    ]];
    entries.push(vec![random_bases(&mut random, 5_500)]);
    let shard = test_shard(directory.path(), &entries);
    // Changes 10 and 11 bases apart: every window of 21 bases holds exactly two.
    let mut query = piece;
    for at in (0..query.len()).step_by(21) {
        for place in [at, at + 10] {
            if place < query.len() {
                query[place] = if query[place] == b'A' { b'C' } else { b'A' };
            }
        }
    }
    let mut base = config(SearchStage::Sketch);
    base.rule.min_identity = 0.7;
    base.rule.min_query_coverage = QueryCoverage::Share {
        numerator: 5,
        decimal_places: 1,
    };
    // 1,476 k-mers at 70%: the rule takes level 2, which finds the entry.
    let (summary, events) = search_events(&shard, &query, false, &base, false);
    assert_eq!(summary.seed_mismatches, 2);
    // A plan by hits is not proven, so one hit start is enough.
    assert_eq!(summary.sketch.min_hit_starts, 1);
    assert!(events.contains_key(&0));
}

/// Entries 0 to 3 hold the query at 97% identity, entries 4 to 7 are unrelated.
fn small_shard(directory: &std::path::Path) -> (Shard, Vec<u8>) {
    let mut random = rng(0xd1e);
    let query = random_bases(&mut random, QUERY_LENGTH);
    let mut entries = Vec::new();
    for _ in 0..4 {
        let copy = diverged(&mut random, &query, 0.97);
        entries.push(vec![
            [
                random_bases(&mut random, 2_000),
                copy,
                random_bases(&mut random, 2_000),
            ]
            .concat(),
        ]);
    }
    for _ in 0..4 {
        entries.push(vec![random_bases(&mut random, 9_000)]);
    }
    (test_shard(directory, &entries), query)
}

#[test]
fn tight_miss_budget() {
    let directory = tempfile::tempdir().unwrap();
    let query = random_bases(&mut rng(31), 1_299);
    let shard = shard_with_scheme(
        directory.path(),
        &[vec![query.clone()]],
        SeedScheme::default(),
    );
    let config = SearchConfig {
        max_miss: crate::loss::MaxMiss::new(0.0001).unwrap(),
        threads: 2,
        ..SearchConfig::default()
    };
    let (summary, _) = search_events(&shard, &query, false, &config, false);
    assert_eq!(summary.seed_mismatches, 2);
    assert_eq!(summary.sketch.sampled_kmers, 0);
    assert_eq!(summary.sketch.min_hit_starts, 1);
    assert_eq!(summary.align.confirmed_entries, 1);
    assert!((0.00004..0.00006).contains(&summary.sketch.total_miss));
    assert!(!summary.sketch.miss_over_budget);
    let crate::report::Record::Summary(record) = crate::report::Record::summary("q", &summary)
    else {
        unreachable!()
    };
    let mut totals = crate::report::QueryTotals::new("q");
    totals.add(&record);
    assert!(!totals.over_target());
}

#[test]
fn level_ends_search() {
    let directory = tempfile::tempdir().unwrap();
    let (shard, query) = small_shard(directory.path());
    let (summary, events) =
        search_events(&shard, &query, false, &config(SearchStage::Sketch), false);
    assert!(matches!(summary.completion, Completion::Complete));
    assert_eq!(summary.locate.entries, 0);
    assert_eq!(events.keys().copied().collect::<Vec<_>>(), [0, 1, 2, 3]);
    // 4,500 required bases prove level 0 with two hit starts, far within the target.
    assert_eq!(
        (summary.seed_mismatches, summary.sketch.min_hit_starts),
        (0, 2)
    );
    assert!(summary.sketch.total_miss <= SearchConfig::default().max_miss.chance());
    assert!(
        events
            .values()
            .all(|list| list.len() == 1 && matches!(list[0], EntryEvent::Possible { .. }))
    );
    let open = summary.times.open_shard_seconds;
    let (summary, events) =
        search_events(&shard, &query, false, &config(SearchStage::Locate), false);
    assert!(matches!(summary.completion, Completion::Complete));
    // The shard stays open: only the first search counts its open.
    assert!(open > 0.0 && summary.times.open_shard_seconds == 0.0);
    assert_eq!(summary.locate.entries, summary.sketch.possible_entries);
    for (entry, list) in &events {
        assert_eq!(list.len(), 2, "{list:?}");
        assert!(matches!(list[0], EntryEvent::Possible { .. }));
        let EntryEvent::Located(located, _) = &list[1] else {
            panic!("entry {entry}: {list:?}");
        };
        assert_eq!(located.alignment_windows.len(), 1);
        assert!(located.coverage_bound >= 4_500);
    }
}

#[test]
fn sketch_only_answers() {
    let directory = tempfile::tempdir().unwrap();
    let (_, query) = small_shard(directory.path());
    let output = directory.path().join("sketch.jam");
    let options = BuildOptions {
        sketch_only: true,
        ..build_options(directory.path(), 2)
    };
    let inputs: Vec<EntryInput> = (0..8)
        .map(|entry| EntryInput::from_path(directory.path().join(format!("entry{entry}.fa"))))
        .collect();
    build_shard(&inputs, &output, &options).unwrap();
    let shard = Shard::open(&output).unwrap();
    let (summary, events) =
        search_events(&shard, &query, false, &config(SearchStage::Sketch), false);
    assert!(matches!(summary.completion, Completion::Complete));
    assert_eq!(events.keys().copied().collect::<Vec<_>>(), [0, 1, 2, 3]);
    let searcher = Searcher::new(&shard).unwrap();
    let (sender, _receiver) = sync_channel(1);
    let config = config(SearchStage::Locate);
    assert!(
        searcher
            .search(&query, false, &config, no_stop(), &sender)
            .is_err()
    );
}

#[test]
fn stop_marks_unfinished() {
    let directory = tempfile::tempdir().unwrap();
    let (shard, query) = small_shard(directory.path());
    let (summary, events) =
        search_events(&shard, &query, false, &config(SearchStage::Locate), true);
    assert!(matches!(
        summary.completion,
        Completion::Stopped(Stopped::Asked)
    ));
    assert_eq!(events.len(), 4);
    for list in events.values() {
        assert_eq!(list.len(), 2, "{list:?}");
        assert!(matches!(list[0], EntryEvent::Possible { .. }));
        assert!(matches!(
            list[1],
            EntryEvent::Unfinished {
                stage: SearchStage::Locate,
                ..
            }
        ));
    }
}

#[test]
fn bad_input_fails() {
    let directory = tempfile::tempdir().unwrap();
    let (shard, _) = small_shard(directory.path());
    let searcher = Searcher::new(&shard).unwrap();
    let control = no_stop();
    let config = config(SearchStage::Locate);
    let (sender, _receiver) = sync_channel(1);
    assert!(
        searcher
            .search(b"ACGT", false, &config, control, &sender)
            .is_err()
    );
    let no_flank = SearchConfig { flank: 0, ..config };
    let query = vec![b'A'; 100];
    assert!(
        searcher
            .search(&query, false, &no_flank, control, &sender)
            .is_err()
    );
}

/// A caller that drops the receiver ends the search as if it asked to stop.
#[test]
fn dropped_receiver_stops() {
    let directory = tempfile::tempdir().unwrap();
    let (shard, query) = small_shard(directory.path());
    let searcher = Searcher::new(&shard).unwrap();
    let control = no_stop();
    let (sender, receiver) = sync_channel(1);
    drop(receiver);
    let summary = searcher
        .search(&query, false, &config(SearchStage::Align), control, &sender)
        .unwrap();
    assert!(matches!(
        summary.completion,
        Completion::Stopped(Stopped::Asked)
    ));
}

/// A search whose deadline passed before it began builds no query tables and sends no event.
#[test]
fn late_search_skipped() {
    let directory = tempfile::tempdir().unwrap();
    let (shard, query) = small_shard(directory.path());
    let searcher = Searcher::new(&shard).unwrap();
    let stop = AtomicBool::new(false);
    let control = SearchControl {
        deadline: Some(std::time::Instant::now()),
        stop: &stop,
    };
    let (sender, receiver) = sync_channel(16);
    let config = config(SearchStage::Align);
    let summary = searcher
        .search(&query, false, &config, control, &sender)
        .unwrap();
    drop(sender);
    assert!(matches!(
        summary.completion,
        Completion::Stopped(Stopped::Deadline)
    ));
    assert_eq!(summary.times.prepare_query.wall_seconds, 0.0);
    assert_eq!(receiver.iter().count(), 0);
}

/// Every entry holds the query at exactly the accepted identity, linear or rotated; none may be
/// dropped by stages 1 and 2, while unrelated entries are.
#[test]
fn accepted_identity_kept() {
    let mut random = rng(0x1055);
    for (trial, circular) in [(0, false), (1, true)] {
        let directory = tempfile::tempdir().unwrap();
        let query = random_bases(&mut random, QUERY_LENGTH);
        let mut entries = Vec::new();
        for _ in 0..150 {
            let copy = diverged(&mut random, &query, 0.95);
            let copy = if circular {
                let cut = random.random_range(0..QUERY_LENGTH);
                [&copy[cut..], &copy[..cut]].concat()
            } else {
                copy
            };
            entries.push(vec![
                [
                    random_bases(&mut random, 500),
                    copy,
                    random_bases(&mut random, 500),
                ]
                .concat(),
            ]);
        }
        for _ in 0..20 {
            entries.push(vec![random_bases(&mut random, 6_000)]);
        }
        let shard = test_shard(directory.path(), &entries);
        for frequent_seed_entries in [None, Some(u64::MAX)] {
            let config = SearchConfig {
                frequent_seed_entries,
                ..config(SearchStage::Locate)
            };
            let (summary, events) = search_events(&shard, &query, circular, &config, false);
            assert!(matches!(summary.completion, Completion::Complete));
            for entry in 0..170u32 {
                let last = events.get(&entry).and_then(|list| list.last());
                if entry < 150 {
                    assert!(
                        matches!(last, Some(EntryEvent::Located(..))),
                        "trial {trial}, entry {entry}: {last:?}"
                    );
                } else {
                    assert!(
                        last.is_none()
                            || matches!(
                                last,
                                Some(EntryEvent::Dropped {
                                    reason: DropReason::CoverageBound,
                                    ..
                                })
                            ),
                        "trial {trial}, entry {entry}: {last:?}"
                    );
                }
            }
        }
    }
}

/// Each entry holds one piece of a long query at exactly the accepted identity, with long
/// stretches without seed hits around it; none may be dropped by stages 1 and 2. Entries with a
/// few short scattered pieces of the query must be dropped.
#[test]
fn long_stretch_kept() {
    const PIECE: usize = 8_000;
    let mut random = rng(0x9ece);
    let directory = tempfile::tempdir().unwrap();
    let query = random_bases(&mut random, 20_000);
    let mut entries = Vec::new();
    for _ in 0..150 {
        let start = random.random_range(0..query.len() - PIECE);
        let piece = diverged(&mut random, &query[start..start + PIECE], 0.95);
        entries.push(vec![
            [
                random_bases(&mut random, 500),
                piece,
                random_bases(&mut random, 500),
            ]
            .concat(),
        ]);
    }
    for _ in 0..20 {
        let mut sequence = random_bases(&mut random, 500);
        for _ in 0..3 {
            let start = random.random_range(0..query.len() - 50);
            sequence.extend_from_slice(&query[start..start + 50]);
            sequence.extend(random_bases(&mut random, 500));
        }
        entries.push(vec![sequence]);
    }
    let shard = test_shard(directory.path(), &entries);
    for frequent_seed_entries in [None, Some(u64::MAX)] {
        let mut config = SearchConfig {
            frequent_seed_entries,
            ..config(SearchStage::Locate)
        };
        config.rule.min_query_coverage = QueryCoverage::Bases(PIECE as u64);
        let (summary, events) = search_events(&shard, &query, false, &config, false);
        assert!(matches!(summary.completion, Completion::Complete));
        for entry in 0..170u32 {
            let last = events.get(&entry).and_then(|list| list.last());
            if entry < 150 {
                assert!(
                    matches!(last, Some(EntryEvent::Located(..))),
                    "entry {entry}: {last:?}"
                );
            } else {
                assert!(
                    last.is_none() || matches!(last, Some(EntryEvent::Dropped { .. })),
                    "entry {entry}: {last:?}"
                );
            }
        }
        // The scattered pieces have seed hits, so the bound, not their absence, drops them.
        assert!(summary.sketch.seeded_entries >= 160);
    }
}

/// Checks that the events of an entry run possible, located, then the last one, and returns it.
fn last_event(events: &BTreeMap<u32, Vec<EntryEvent>>, entry: u32) -> &EntryEvent {
    let list = &events[&entry];
    assert_eq!(list.len(), 3, "entry {entry}: {list:?}");
    assert!(matches!(list[0], EntryEvent::Possible { .. }));
    assert!(matches!(list[1], EntryEvent::Located(..)));
    &list[2]
}

/// The fragments of a confirmed entry's mosaic.
fn fragments(event: &EntryEvent) -> Vec<&Fragment> {
    let EntryEvent::Confirmed { aligned, .. } = event else {
        panic!("not confirmed: {event:?}");
    };
    assert!(aligned.decision.qualifies);
    aligned
        .decision
        .mosaic
        .primary
        .iter()
        .map(|selected| &selected.fragment)
        .collect()
}

/// Entry 0: the query with three substitutions in its second contig, at 10,000. Entry 1: the
/// reverse complement of the query at 8,000. Entry 2: unrelated.
fn planted_shard(directory: &std::path::Path) -> (Shard, Vec<u8>) {
    let (entries, query) = planted_entries();
    (test_shard(directory, &entries), query)
}

/// The entries of `planted_shard` and the query.
fn planted_entries() -> (Vec<Vec<Vec<u8>>>, Vec<u8>) {
    let mut random = rng(0xa119);
    let query = random_bases(&mut random, QUERY_LENGTH);
    let mut changed = query.clone();
    for at in [1_000, 2_000, 3_000] {
        changed[at] = if changed[at] == b'A' { b'C' } else { b'A' };
    }
    let entries = vec![
        vec![
            random_bases(&mut random, 3_000),
            [
                random_bases(&mut random, 10_000),
                changed,
                random_bases(&mut random, 10_000),
            ]
            .concat(),
        ],
        vec![
            [
                random_bases(&mut random, 8_000),
                reverse_complement(&query),
                random_bases(&mut random, 4_000),
            ]
            .concat(),
        ],
        vec![random_bases(&mut random, 20_000)],
    ];
    (entries, query)
}

/// The alignments of the query in planted entries 0 and 1 of a shard built with `parameters`:
/// entry, contig and query intervals and the CIGAR of each fragment.
fn planted_hits(parameters: Parameters) -> Vec<(u32, u64, u64, u64, u64, String)> {
    let (entries, query) = planted_entries();
    let directory = tempfile::tempdir().unwrap();
    let inputs = write_entries(directory.path(), &entries);
    let options = BuildOptions {
        parameters,
        ..build_options(directory.path(), 2)
    };
    let output = directory.path().join("shard.jam");
    build_shard(&inputs, &output, &options).unwrap();
    let shard = Shard::open(&output).unwrap();
    let (_, events) = search_events(&shard, &query, false, &config(SearchStage::Align), false);
    let mut hits = Vec::new();
    for entry in [0, 1] {
        for fragment in fragments(last_event(&events, entry)) {
            let alignment = &fragment.alignment;
            let (contig, query) = (alignment.contig_interval, alignment.query_interval);
            let cigar = format_cigar(&alignment.runs);
            hits.push((
                entry,
                contig.start,
                contig.end,
                query.start,
                query.end,
                cigar,
            ));
        }
    }
    hits
}

/// Shards of open-closed seeds with k > w (mod-minimizers) and k <= w (gated main tier) confirm
/// the planted entries with the same alignments.
#[test]
fn windows_same_hits() {
    let expected = planted_hits(parameters());
    assert_eq!(expected.len(), 2);
    for w in [25, 10, 100] {
        let scheme = SeedScheme::for_window(parameters().scheme.k, w);
        let hits = planted_hits(Parameters {
            scheme,
            ..parameters()
        });
        assert_eq!(hits, expected, "w {w}");
    }
}

/// Bins of 2,048, 4,096 and 16,384 bases give the alignments of bins of 256 bases: the query
/// crosses the bin start 16,384 of entry 0, whose first bin of 16,384 bases spans both contigs.
#[test]
fn bin_sizes_match() {
    let expected = planted_hits(parameters());
    for bin_bits in [11, 12, 14] {
        let hits = planted_hits(Parameters {
            bin_bits,
            ..parameters()
        });
        assert_eq!(hits, expected, "bin bits {bin_bits}");
    }
}

#[test]
fn planted_query_confirmed() {
    let directory = tempfile::tempdir().unwrap();
    let (shard, query) = planted_shard(directory.path());
    let (summary, events) =
        search_events(&shard, &query, false, &config(SearchStage::Align), false);
    // The unrelated entry never reaches stage 3.
    assert_eq!(summary.align.entries, 2);
    assert_eq!(summary.align.confirmed_entries, 2);
    assert!(summary.align.counts.alignments >= 2);

    let forward = fragments(last_event(&events, 0));
    assert_eq!(forward.len(), 1);
    let fragment = forward[0];
    assert_eq!(fragment.contig_index, 1);
    assert_eq!(fragment.alignment.strand, Strand::Forward);
    let contig = fragment.alignment.contig_interval;
    assert_eq!((contig.start, contig.end), (10_000, 15_000));
    let query_interval = fragment.alignment.query_interval;
    assert_eq!((query_interval.start, query_interval.end), (0, 5_000));
    assert_eq!(
        format_cigar(&fragment.alignment.runs),
        "1000=1X999=1X999=1X1999="
    );
    let EntryEvent::Confirmed { aligned, .. } = last_event(&events, 0) else {
        unreachable!()
    };
    assert!((aligned.decision.identity() - 4_997.0 / 5_000.0).abs() < 1e-12);

    let reverse = fragments(last_event(&events, 1));
    assert_eq!(reverse.len(), 1);
    assert_eq!(reverse[0].contig_index, 0);
    assert_eq!(reverse[0].alignment.strand, Strand::Reverse);
    let contig = reverse[0].alignment.contig_interval;
    assert_eq!((contig.start, contig.end), (8_000, 13_000));
    assert_eq!(format_cigar(&reverse[0].alignment.runs), "5000=");
}

#[test]
fn skipped_entry_left_out() {
    // With entry 1 left out it has no events, and entry 0 has the same events as without.
    let directory = tempfile::tempdir().unwrap();
    let (shard, query) = planted_shard(directory.path());
    let all = config(SearchStage::Align);
    let skipped = SearchConfig {
        skip_entry: Some(1),
        ..all
    };
    let (_, with) = search_events(&shard, &query, false, &all, false);
    let (summary, without) = search_events(&shard, &query, false, &skipped, false);
    assert!(with.contains_key(&1) && !without.contains_key(&1));
    assert_eq!(with.get(&0), without.get(&0));
    assert_eq!(with.len(), without.len() + 1);
    assert_eq!(summary.align.entries, 1);
}

#[test]
fn decision_drops_entry() {
    let directory = tempfile::tempdir().unwrap();
    let (shard, query) = planted_shard(directory.path());
    // The query covers a fifth of the contig of entry 0 and a third of that of entry 1.
    let mut config = config(SearchStage::Align);
    config.rule.min_contig_coverage = 0.5;
    let (summary, events) = search_events(&shard, &query, false, &config, false);
    for entry in [0, 1] {
        assert_eq!(
            *last_event(&events, entry),
            EntryEvent::Dropped {
                entry,
                stage: SearchStage::Align,
                reason: DropReason::Decision,
            }
        );
    }
    assert_eq!(summary.align.entries, 2);
    assert_eq!(summary.align.confirmed_entries, 0);
}

/// An entry whose fragments pass the memory limit is aligned again alone once the other entries
/// are done, with the limit raised, and decided as with the default limits.
#[test]
fn oversized_entry_aligned_again() {
    let directory = tempfile::tempdir().unwrap();
    let (shard, query) = planted_shard(directory.path());
    let config = config(SearchStage::Align);
    let (expected, expected_events) = search_events(&shard, &query, false, &config, false);
    let mut limited = config;
    limited.align.max_fragment_bytes = 1;
    let (summary, events) = search_events(&shard, &query, false, &limited, false);
    assert!(matches!(summary.completion, Completion::Complete));
    assert_eq!(summary.align.limited_entries, 0);
    assert_eq!(summary.align.confirmed_entries, 2);
    assert_eq!(summary.align.counts, expected.align.counts);
    assert_eq!(summary.raised.len(), 2);
    assert!(
        summary.raised[0]
            .to_string()
            .contains("the fragments of one entry need")
    );
    assert!(summary.limited.is_empty());
    let mut raised: Vec<String> = summary.raised.iter().map(ToString::to_string).collect();
    raised.sort();
    let passed = |entry, bytes| {
        format!(
            "entry entry{entry} passed a limit (the fragments of one entry need {bytes} bytes or \
             bases, more than the limit of 1) and was aligned again alone with it raised"
        )
    };
    assert_eq!(raised, [passed(0, 156), passed(1, 132)]);
    assert_eq!(events, expected_events);
}

#[test]
fn retry_preserves_seeds() {
    let directory = tempfile::tempdir().unwrap();
    let (shard, query) = planted_shard(directory.path());
    let mut config = config(SearchStage::Align);
    config.align.max_fragment_bytes = 1;
    let searcher = Searcher::new(&shard).unwrap();
    let mut batch = searcher.prepare_kmers(&[(&query[..], false); 2], &config);
    let (sender, _receiver) = sync_channel(64);
    let parts = (batch[0].take(), None, BatchParts::default());
    let summary = searcher
        .search_prepared(&query, false, &config, no_stop(), &sender, parts)
        .unwrap();
    assert_eq!(summary.raised.len(), 2);
    assert!(batch[1].as_ref().unwrap().has_lookups());
}

/// A search that needs the space lets go of the held seeds of its batch and of the lookups made
/// once for its shards before the raise, also those of the other shards and seed schemes in
/// its batch parts, and a later query of the batch then looks up its own keys and gets the
/// events it gets alone.
#[test]
fn raise_lets_go() {
    let directory = tempfile::tempdir().unwrap();
    let mut random = rng(0x1e75);
    let query = random_bases(&mut random, 75_000);
    let mut flanked = |piece: &[u8]| {
        let flank = |random: &mut _| random_bases(random, 2_000);
        [flank(&mut random), piece.to_vec(), flank(&mut random)].concat()
    };
    let contigs = vec![flanked(&query[..3_000]), flanked(&query[3_000..])];
    let shard = test_shard(directory.path(), &[contigs]);
    let mut limited = config(SearchStage::Align);
    limited.align.max_window_bases = 1;
    limited.align.memory_budget = limited.align.footprint(3) + (512 << 10);
    let searcher = Searcher::new(&shard).unwrap();
    let later_query = query[10_000..20_000].to_vec();
    let pairs = [(&query[..], false), (&later_query[..], false)];
    let mut prepared = searcher.prepare_kmers(&pairs, &limited);
    let seeds = prepared[0].as_ref().unwrap().seeds_weak().unwrap();
    let later = prepared[1].take().unwrap();
    let shared = searcher.share_query(&query, false, &limited, (u64::MAX, None));
    assert!(later.holds_seeds() && shared.holds_lookups());
    // The held seeds of another shard and the lookups of another seed scheme, made the same way.
    let others = [searcher.prepare_kmers(&pairs, &limited).swap_remove(1)];
    let other_shared = [Some(searcher.share_query(
        &later_query,
        false,
        &limited,
        (u64::MAX, None),
    ))];
    // Read hints of a group, which the raise forgets too.
    let hints = GroupHints::default();
    let hinted = std::iter::once(0..1_000).collect();
    assert!(hints.unhinted(&shard, 0, hinted).is_some());
    let parts = BatchParts {
        seeds: &others,
        shared: &other_shared,
        hints: Some(&hints),
        raising: None,
    };
    assert!(parts.holds_any());
    let searched = |query: &[u8], kmers, shared, parts| {
        let stop = AtomicBool::new(false);
        let control = SearchControl {
            deadline: None,
            stop: &stop,
        };
        let (sender, receiver) = sync_channel(1 << 16);
        let parts = (kmers, shared, parts);
        let summary = searcher.search_prepared(query, false, &limited, control, &sender, parts);
        drop(sender);
        let mut events = BTreeMap::<u32, Vec<EntryEvent>>::new();
        for event in receiver {
            events.entry(event.entry()).or_default().push(event);
        }
        (summary.unwrap(), events)
    };
    let (summary, _) = searched(&query, prepared[0].take(), Some(&shared), parts);
    assert_eq!(summary.raised.len(), 1);
    assert!(seeds.upgrade().is_none(), "the held seeds are dropped");
    assert!(!later.holds_seeds() && !shared.holds_lookups() && !parts.holds_any());
    assert!(!hints.holds_any());
    let (_, alone) = search_events(&shard, &later_query, false, &limited, false);
    let (_, after) = searched(&later_query, Some(later), None, BatchParts::default());
    assert_eq!(after, alone);
}

/// An entry raised twice aligns again only the contig that failed: its events are those of the
/// default limits, and the last try reads the windows of that contig alone.
#[test]
fn raised_contig_only() {
    let directory = tempfile::tempdir().unwrap();
    let mut random = rng(0x2a15);
    let query = random_bases(&mut random, 75_000);
    let mut flanked = |piece: &[u8]| {
        [
            random_bases(&mut random, 2_000),
            piece.to_vec(),
            random_bases(&mut random, 2_000),
        ]
        .concat()
    };
    let contigs = vec![flanked(&query[..3_000]), flanked(&query[3_000..])];
    test_shard(directory.path(), &[contigs]);
    // Kept contig tables are given up while limits are raised, and kept again after.
    let tables = Arc::new(ContigTables::new(64 << 20));
    let options = ShardOptions {
        tables: Some(Arc::clone(&tables)),
        ..ShardOptions::default()
    };
    let location = Location::File(directory.path().join("shard.jam"));
    let shard = Shard::open_with(&location, &options).unwrap();
    let config = config(SearchStage::Align);
    let (expected, expected_events) = search_events(&shard, &query, false, &config, false);
    assert!(tables.usage() > 0);
    let mut limited = config;
    // Each contig passes the first limit, and the second contig the first raise of 64 KiB.
    limited.align.max_window_bases = 1;
    let (summary, events) = search_events(&shard, &query, false, &limited, false);
    assert_eq!(tables.usage(), 0);
    shard.packed(0).unwrap();
    assert!(tables.usage() > 0);
    assert!(matches!(summary.completion, Completion::Complete));
    assert_eq!(summary.raised.len(), 1);
    assert_eq!(summary.align.confirmed_entries, 1);
    assert!(summary.align.counts.windows < expected.align.counts.windows);
    // The same events, apart from the work counted for the last try.
    let without_work = |mut events: BTreeMap<u32, Vec<EntryEvent>>| {
        for event in events.values_mut().flatten() {
            if let EntryEvent::Confirmed { aligned, .. } = event {
                aligned.work = Default::default();
            }
        }
        events
    };
    assert_eq!(without_work(events), without_work(expected_events));
}

/// An entry whose next raise is refused after a try that kept one contig is decided within its
/// limits as when it is aligned within those limits at once.
#[test]
fn last_resort_keeps_nothing() {
    let directory = tempfile::tempdir().unwrap();
    let mut random = rng(0x1a57);
    let query = random_bases(&mut random, 110_000);
    let mut flanked = |piece: &[u8]| {
        let flank = |random: &mut _| random_bases(random, 2_000);
        [flank(&mut random), piece.to_vec(), flank(&mut random)].concat()
    };
    // The windows of the first contig fit 64 KiB, those of the second do not.
    let contigs = vec![flanked(&query[..40_000]), flanked(&query[40_000..])];
    let shard = test_shard(directory.path(), &[contigs]);
    let mut config = config(SearchStage::Align);
    config.rule.min_query_coverage = QueryCoverage::Share {
        numerator: 3,
        decimal_places: 1,
    };
    let mut limited = config;
    limited.align.max_window_bases = 1;
    // Room for 1,000 window bases more than 64 KiB on the three threads: the first raise goes to
    // 64 KiB, the next to 66,536 bases, and the one after is refused.
    let first_raise = AlignStageConfig {
        max_window_bases: 64 << 10,
        ..limited.align
    };
    limited.align.memory_budget = first_raise.footprint(3) + 6 * 1_000;
    let (summary, events) = search_events(&shard, &query, false, &limited, false);
    assert!(matches!(summary.completion, Completion::Complete));
    assert_eq!(
        (summary.limited.len(), summary.align.limited_entries),
        (1, 1)
    );
    let mut within = limited;
    within.align.max_window_bases = (64 << 10) + 1_000;
    within.align.keep_within_limits = true;
    let (_, expected) = search_events(&shard, &query, false, &within, false);
    let last = |events: &BTreeMap<u32, Vec<EntryEvent>>| {
        let mut last = events[&0].last().unwrap().clone();
        if let EntryEvent::Confirmed { aligned, .. } = &mut last {
            aligned.work = Default::default();
        }
        last
    };
    let decided = last(&events);
    assert!(matches!(&decided, EntryEvent::Confirmed { aligned, .. } if aligned.limited.is_some()));
    assert_eq!(decided, last(&expected));
}

/// An entry whose limit the memory budget cannot raise is decided within its limits: the
/// search completes, and the summary names the entry, the limit and the share kept. Its
/// fragments stay within the limit that the tiny budget allows, so none is kept here.
#[test]
fn oversized_entry_within_limits() {
    let directory = tempfile::tempdir().unwrap();
    let (shard, query) = planted_shard(directory.path());
    let mut config = config(SearchStage::Align);
    config.align.max_fragment_bytes = 1;
    // Room for 64 more bytes of fragments on the three threads of the search, too few for one.
    config.align.memory_budget = config.align.footprint(3) + 64;
    let (summary, events) = search_events(&shard, &query, false, &config, false);
    assert!(matches!(summary.completion, Completion::Complete));
    assert_eq!(summary.align.limited_entries, 2);
    assert!(summary.raised.is_empty());
    assert_eq!(summary.limited.len(), 2);
    for line in summary.limited.iter().map(ToString::to_string) {
        assert!(line.contains("decided within its limits"), "{line}");
        assert!(line.contains("more than the limit of 65;"), "{line}");
        assert!(line.contains("0.0% of its fragment bytes kept"), "{line}");
    }
    let mut limited: Vec<String> = summary.limited.iter().map(ToString::to_string).collect();
    limited.sort();
    let budget = config.align.memory_budget;
    let within = |entry, bytes| {
        format!(
            "entry entry{entry} was decided within its limits, as the memory budget of {budget} \
             bytes cannot raise them: the fragments of one entry need {bytes} bytes or bases, \
             more than the limit of 65; 0.0% of its fragment bytes kept"
        )
    };
    assert_eq!(limited, [within(0, 156), within(1, 132)]);
    for entry in [0, 1] {
        assert_eq!(
            *last_event(&events, entry),
            EntryEvent::Dropped {
                entry,
                stage: SearchStage::Align,
                reason: DropReason::Decision,
            }
        );
    }
}

/// A query made of a repeat cannot reach the coverage with its other bases, so it has no
/// answer; with a unique part long enough it is searched as usual.
#[test]
fn repeat_query_unanswered() {
    let directory = tempfile::tempdir().unwrap();
    let mut random = rng(0x1c);
    let mut repeat: Vec<u8> = b"ACG".iter().copied().cycle().take(6_000).collect();
    for at in (40..6_000).step_by(70) {
        repeat[at] = b'T';
    }
    let unique = random_bases(&mut random, 5_000);
    let entries = vec![vec![[unique.clone(), repeat.clone()].concat()]];
    let shard = test_shard(directory.path(), &entries);
    let config = config(SearchStage::Align);
    let (summary, events) = search_events(&shard, &repeat[1_000..5_000], false, &config, false);
    assert!(matches!(summary.completion, Completion::Complete));
    assert_eq!(summary.sketch.low_complexity_bases, 4_000);
    assert!(events.is_empty(), "{events:?}");
    let mixed = [&unique[1_000..], &repeat[..300]].concat();
    let (summary, events) = search_events(&shard, &mixed, false, &config, false);
    // A DUST window that reaches over the border is masked whole.
    assert!((300..364).contains(&summary.sketch.low_complexity_bases));
    assert!(matches!(
        last_event(&events, 0),
        EntryEvent::Confirmed { .. }
    ));
}

/// Low-complexity query bases count toward the coverage and the identity of a confirmed entry.
#[test]
fn repeat_bases_covered() {
    let directory = tempfile::tempdir().unwrap();
    let mut random = rng(0x1d);
    let mut query = b"ACGT".repeat(250);
    query.extend(random_bases(&mut random, 9_000));
    let entries = vec![vec![
        [random_bases(&mut random, 1_000), query.clone()].concat(),
    ]];
    let shard = test_shard(directory.path(), &entries);
    let mut config = config(SearchStage::Align);
    config.rule.min_query_coverage = "0.5".parse().unwrap();
    let (summary, events) = search_events(&shard, &query, false, &config, false);
    let masked = summary.sketch.low_complexity_bases;
    assert!((1_000..1_064).contains(&masked), "{masked}");
    let EntryEvent::Confirmed { aligned, .. } = last_event(&events, 0) else {
        panic!("not confirmed: {events:?}");
    };
    let decision = &aligned.decision;
    assert_eq!(decision.mosaic.covered_bases, 10_000);
    assert_eq!(decision.counts.columns(), 10_000);
}

#[test]
fn circular_query_confirmed() {
    let directory = tempfile::tempdir().unwrap();
    let mut random = rng(0xc1c);
    let query = random_bases(&mut random, QUERY_LENGTH);
    let rotated = [&query[1_700..], &query[..1_700]].concat();
    let entries = vec![
        vec![
            [
                random_bases(&mut random, 6_000),
                rotated,
                random_bases(&mut random, 6_000),
            ]
            .concat(),
        ],
        vec![random_bases(&mut random, 15_000)],
    ];
    let shard = test_shard(directory.path(), &entries);
    let (summary, events) = search_events(&shard, &query, true, &config(SearchStage::Align), false);
    assert_eq!(summary.align.confirmed_entries, 1);
    let EntryEvent::Confirmed { aligned, .. } = last_event(&events, 0) else {
        panic!("{:?}", events[&0]);
    };
    assert_eq!(aligned.decision.mosaic.covered_bases, QUERY_LENGTH as u64);
    assert!((aligned.decision.identity() - 1.0).abs() < 1e-12);
    let over_end = aligned
        .decision
        .mosaic
        .primary
        .iter()
        .any(|selected| selected.fragment.query_segments.len() == 2);
    assert!(over_end, "{:?}", aligned.decision.mosaic.primary);
    // The unrelated entry never reaches stage 3.
    assert_eq!(summary.align.entries, 1);
}

/// A sequence file that disappears after the shard is open fails stage 3 for its entries.
#[test]
fn failure_marks_unfinished() {
    let directory = tempfile::tempdir().unwrap();
    let (shard, query) = planted_shard(directory.path());
    std::fs::remove_file(shard.sequence_path(0).unwrap()).unwrap();
    let (summary, events) =
        search_events(&shard, &query, false, &config(SearchStage::Align), false);
    assert!(
        matches!(summary.completion, Completion::Failed(_)),
        "{:?}",
        summary.completion
    );
    for entry in [0, 1] {
        let last = events[&entry].last();
        assert!(
            matches!(last, Some(EntryEvent::Unfinished { .. })),
            "entry {entry}: {last:?}"
        );
    }
}

/// Thirteen exact 40-base pieces of a 1 kb query, every second one reverse complemented,
/// together 520 bases: entry 0 holds them on 13 contigs, entry 1 on one contig, apart. No count of
/// seed hits drops them before stage 3.
#[test]
fn mosaic_pieces_kept() {
    let directory = tempfile::tempdir().unwrap();
    let mut random = rng(0x13);
    let query = random_bases(&mut random, 1_000);
    let pieces: Vec<Vec<u8>> = (0..13)
        .map(|j| {
            let piece = query[j * 76..j * 76 + 40].to_vec();
            if j % 2 == 1 {
                reverse_complement(&piece)
            } else {
                piece
            }
        })
        .collect();
    let mut spread = Vec::new();
    let mut joined = Vec::new();
    for piece in &pieces {
        spread.push(
            [
                random_bases(&mut random, 300),
                piece.clone(),
                random_bases(&mut random, 300),
            ]
            .concat(),
        );
        joined.extend([random_bases(&mut random, 300), piece.clone()].concat());
    }
    joined.extend(random_bases(&mut random, 300));
    let shard = test_shard(directory.path(), &[spread, vec![joined]]);
    let mut config = config(SearchStage::Align);
    config.rule.min_identity = 1.0;
    config.rule.min_query_coverage = QueryCoverage::Share {
        numerator: 5,
        decimal_places: 1,
    };
    let (_, events) = search_events(&shard, &query, false, &config, false);
    for entry in [0, 1] {
        let list = &events[&entry];
        assert!(
            matches!(list[1], EntryEvent::Located(..)),
            "{entry}: {list:?}"
        );
        // Stage 3 then decides; the 40-base pieces fail the decision rule there, a limit of
        // alignment and decision, not of the seeds.
        let last = list.last().unwrap();
        let decided =
            matches!(last, EntryEvent::Dropped { reason, .. } if *reason == DropReason::Decision);
        assert!(decided, "{entry}: {last:?}");
    }
}

#[test]
fn page_sizes_match() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    let query = random_bases(&mut rng(48), QUERY_LENGTH);
    let inputs = write_entries(root, &[vec![query.clone()], vec![query.clone()]]);
    let search = |page_bits, locator_page_bits| {
        let output = root.join(format!("index-{page_bits}.jam"));
        let mut options = build_options(root, 2);
        options.parameters.scheme = SeedScheme::default();
        options.parameters.page_bits = page_bits;
        options.parameters.locator_page_bits = locator_page_bits;
        build_shard(&inputs, &output, &options).unwrap();
        let shard = Shard::open(&output).unwrap();
        let params = shard.manifest().parameters;
        assert_eq!(
            (params.page_bits, params.locator_page_bits),
            (page_bits, locator_page_bits)
        );
        let (summary, events) =
            search_events(&shard, &query, false, &config(SearchStage::Align), false);
        assert_eq!(summary.align.confirmed_entries, 2);
        (without_times(summary), events)
    };
    let expected = search(16, 16);
    assert_eq!(search(12, 14), expected);
    assert_eq!(search(10, 8), expected);
}

#[test]
fn overflow_pairs_match() {
    let directory = tempfile::tempdir().unwrap();
    let scheme = SeedScheme::default();
    let mut random = rng(0x429);
    let data = random_bases(&mut random, 10_000);
    let high = data
        .windows(25)
        .find(|word| (scheme.gate_ranks..8192).contains(&crate::seeds::kmer_order(word)))
        .unwrap();
    let mut query = data[..320].to_vec();
    query.push(b'N');
    query.extend_from_slice(high);
    query.push(b'N');
    query.extend([b'A'; 150]);
    query.push(b'N');
    query.extend_from_slice(&data[320..640]);
    let entries = [vec![query.clone(), data]];
    let shard = shard_with_scheme(directory.path(), &entries, scheme);
    let file = shard.seed_file();
    assert!(file.main_seed_count() > 0 && file.overflow_seed_count() > 0);
    assert_eq!(file.pair_bytes(), None);
    let reference = Shard::open(&directory.path().join("shard.jam")).unwrap();
    reference.seed_file().disable_pairs();
    let mut first = true;
    for identity in [0.80, 0.95] {
        let mut config = config(SearchStage::Align);
        config.rule.min_identity = identity;
        for bases in [&query, &reverse_complement(&query)] {
            let (expected, events) = search_events(&reference, bases, false, &config, false);
            let (found, actual) = search_events(&shard, bases, false, &config, false);
            if first {
                assert_eq!(file.pair_bytes(), None);
                file.prepare_pairs(4096);
                first = false;
            }
            assert!(file.pair_bytes().is_some());
            assert!(found.align.confirmed_entries > 0);
            assert_eq!(without_times(found), without_times(expected));
            assert_eq!(actual, events);
        }
    }
}

/// Queries searched after one shared lookup pass give the same events and summaries, apart
/// from the times, as searched alone. A query too short to search gets no prepared k-mers.
#[test]
fn shared_pass_same() {
    let directory = tempfile::tempdir().unwrap();
    let (shard, query) = planted_shard(directory.path());
    let mut random = rng(0x5a);
    let queries: Vec<Vec<u8>> = vec![
        query.clone(),
        query[1_000..2_200].to_vec(),
        reverse_complement(&query[2_500..4_000]),
        random_bases(&mut random, 3_000),
        query[..10].to_vec(),
    ];
    let config = config(SearchStage::Align);
    let searcher = Searcher::new(&shard).unwrap();
    let pairs: Vec<(&[u8], bool)> = queries.iter().map(|q| (q.as_slice(), false)).collect();
    let prepared = searcher.prepare_kmers(&pairs, &config);
    assert!(prepared[4].is_none() && prepared[..4].iter().all(Option::is_some));
    for (query, prepared) in queries.iter().zip(prepared).take(4) {
        let (alone, alone_events) = search_events(&shard, query, false, &config, false);
        let stop = AtomicBool::new(false);
        let control = SearchControl {
            deadline: None,
            stop: &stop,
        };
        let (sender, receiver) = sync_channel(1 << 16);
        let parts = (prepared, None, BatchParts::default());
        let shared = searcher.search_prepared(query, false, &config, control, &sender, parts);
        drop(sender);
        let mut shared_events = BTreeMap::<u32, Vec<EntryEvent>>::new();
        for event in receiver {
            shared_events.entry(event.entry()).or_default().push(event);
        }
        assert_eq!(without_times(shared.unwrap()), without_times(alone));
        assert_eq!(shared_events, alone_events);
    }
}

/// A query searched with the parts made once for all shards of its seed scheme gives the same
/// events and summaries, apart from the times, as searched alone; with a shared pass too. Parts
/// made for other settings are not used.
#[test]
fn shared_query_same() {
    let directory = tempfile::tempdir().unwrap();
    let (shard, query) = planted_shard(directory.path());
    let queries: Vec<Vec<u8>> = vec![query.clone(), reverse_complement(&query[2_500..4_000])];
    let config = config(SearchStage::Align);
    let searcher = Searcher::new(&shard).unwrap();
    let pairs: Vec<(&[u8], bool)> = queries.iter().map(|q| (q.as_slice(), false)).collect();
    let other = SearchConfig {
        flank: 2_000,
        ..config
    };
    for pass in [false, true] {
        for (index, query) in queries.iter().enumerate() {
            let (alone, alone_events) = search_events(&shard, query, false, &config, false);
            let alone = without_times(alone);
            for (made, lookups) in [(&config, true), (&config, false), (&other, true)] {
                // The lookups are made once when their bytes fit, and else looked up in batches.
                let length = query.len() as u64;
                let bytes = searcher.shared_bytes(length, false, made, made.threads);
                let most = if lookups { bytes } else { bytes - 1 };
                let shared = searcher.share_query(query, false, made, (most, None));
                // Parts of another seed scheme take the prepared query made for the same settings.
                let again = searcher.share_query(query, false, &config, (most, Some(&shared)));
                assert_eq!(again.same_prepared(&shared), made == &config);
                // A seed scheme of one shard takes the prepared query and makes no lookups.
                let single = searcher.share_query(query, false, &config, (0, Some(&shared)));
                assert!(!single.holds_lookups());
                assert_eq!(single.same_prepared(&shared), made == &config);
                assert_eq!(shared.holds_lookups(), lookups);
                let scheme = shard.manifest().parameters.scheme;
                assert_eq!(shared.fits(scheme, query, false, &config), made == &config);
                let stop = AtomicBool::new(false);
                let control = SearchControl {
                    deadline: None,
                    stop: &stop,
                };
                let kmers = pass
                    .then(|| searcher.prepare_kmers(&pairs, &config).swap_remove(index))
                    .flatten();
                assert_eq!(kmers.is_some(), pass);
                let (sender, receiver) = sync_channel(1 << 16);
                let parts = (kmers, Some(&shared), BatchParts::default());
                let summary =
                    searcher.search_prepared(query, false, &config, control, &sender, parts);
                drop(sender);
                let mut events = BTreeMap::<u32, Vec<EntryEvent>>::new();
                for event in receiver {
                    events.entry(event.entry()).or_default().push(event);
                }
                assert_eq!(without_times(summary.unwrap()), alone);
                assert_eq!(events, alone_events);
            }
        }
    }
}

/// Lookups made once for two shards of one seed scheme, kept only when one of them may hold
/// them, give each shard the events and summary it gets alone and with all lookups kept, with
/// and without a shared pass.
#[test]
fn shared_shards_same() {
    let directories = [tempfile::tempdir().unwrap(), tempfile::tempdir().unwrap()];
    let (entries, query) = planted_entries();
    let (first, second) = entries.split_at(1);
    let shards = [
        gated_shard(directories[0].path(), first),
        gated_shard(directories[1].path(), second),
    ];
    let config = config(SearchStage::Align);
    let searchers = shards.each_ref().map(|shard| Searcher::new(shard).unwrap());
    let files = shards.each_ref().map(Shard::seed_file);
    let parts = (u64::MAX, None);
    let filtered = searchers[0].share_query_for(&query, false, &config, parts, &files);
    let all = searchers[0].share_query(&query, false, &config, parts);
    for (shard, searcher) in shards.iter().zip(&searchers) {
        let (alone, alone_events) = search_events(shard, &query, false, &config, false);
        let sketch = &alone.sketch;
        assert!(0 < sketch.main_lookups && sketch.main_lookups < sketch.lookups);
        assert!(alone.align.confirmed_entries > 0);
        let alone = without_times(alone);
        for (pass, shared) in [
            (false, &filtered),
            (true, &filtered),
            (false, &all),
            (true, &all),
        ] {
            let pairs = [(&query[..], false)];
            let kmers = pass.then(|| searcher.prepare_kmers(&pairs, &config).swap_remove(0));
            assert_eq!(kmers.as_ref().is_some_and(Option::is_some), pass);
            let stop = AtomicBool::new(false);
            let control = SearchControl {
                deadline: None,
                stop: &stop,
            };
            let (sender, receiver) = sync_channel(1 << 16);
            let parts = (kmers.flatten(), Some(shared), BatchParts::default());
            let summary = searcher.search_prepared(&query, false, &config, control, &sender, parts);
            drop(sender);
            let mut events = BTreeMap::<u32, Vec<EntryEvent>>::new();
            for event in receiver {
                events.entry(event.entry()).or_default().push(event);
            }
            assert_eq!(without_times(summary.unwrap()), alone);
            assert_eq!(events, alone_events);
        }
    }
    assert!(filtered.holds_lookups() && all.holds_lookups());
}

/// A gated reservation accounts for every participating filter. The unfiltered case still
/// reserves every lookup. Requests below either reservation skip sharing.
#[test]
fn shared_lookups_bounded() {
    let directories = [tempfile::tempdir().unwrap(), tempfile::tempdir().unwrap()];
    let (entries, query) = planted_entries();
    let wide = SeedScheme::for_window(parameters().scheme.k, 10);
    let shards = [
        gated_shard(directories[0].path(), &entries),
        shard_with_scheme(directories[1].path(), &entries, wide),
    ];
    let config = config(SearchStage::Align);
    let length = query.len() as u64;
    for shard in &shards {
        let searcher = Searcher::new(shard).unwrap();
        let bound = searcher.lookup_bound(length, false, &config);
        let gate = shard.manifest().parameters.scheme.gate_ranks;
        let unfiltered = searcher.shared_bytes(length, false, &config, config.threads);
        assert_eq!(unfiltered, lookups_bytes(bound, config.threads, false));
        let files = [shard.seed_file(); 4];
        for files in [&files[..0], &files[..1], &files[..]] {
            let bytes =
                searcher.shared_estimate(length, false, &config, config.threads, files.len());
            if gate != 0 && !files.is_empty() {
                let share = f64::from(gate) / 8192.0 + files.len() as f64 * 0.005;
                let kept = (bound as f64 * share).ceil() as u64;
                assert_eq!(bytes, lookups_bytes(kept, config.threads, true));
                assert!(bytes < unfiltered);
            } else {
                assert_eq!(bytes, unfiltered);
            }
            let share =
                |most| searcher.share_query_for(&query, false, &config, (most, None), files);
            let kept = share(bytes).kept_bytes().unwrap();
            assert!(kept <= bound * size_of::<(u64, u32)>() as u64 && kept <= bytes);
            assert_eq!(share(bytes - 1).kept_bytes(), None);
        }
    }
}

#[test]
fn prefetch_stays_bounded() {
    let costs = [ReadCost::Request, ReadCost::Network, ReadCost::Local];
    for (cost, ahead) in costs
        .into_iter()
        .flat_map(|cost| [256, super::driver::ENTRIES_AHEAD].map(|ahead| (cost, ahead)))
    {
        for entries in [1, 31, 32, ahead - 1, ahead, ahead + 1, 1073, 4096] {
            let mut next = 0;
            for taken in 0..entries {
                if let Some(batch) = prefetch_batch(taken, entries, cost, ahead) {
                    assert_eq!(batch.start, next);
                    assert!(batch.end <= entries.min(taken + ahead));
                    if taken != 0 {
                        let width = if cost == ReadCost::Local {
                            32
                        } else {
                            ahead / 2
                        };
                        assert_eq!(batch.len(), width.min(entries - next));
                    }
                    next = batch.end;
                }
                assert!(next > taken);
            }
            assert_eq!(next, entries);
        }
    }
}

/// Candidates in more than one slice of stage 2 are all located and aligned; a stop at the first
/// event leaves every one of them unfinished, also in the slices after the first.
#[test]
fn slices_take_all() {
    let directory = tempfile::tempdir().unwrap();
    let mut random = rng(0x511c);
    let query = random_bases(&mut random, 2_000);
    let entries: Vec<Vec<Vec<u8>>> = (0..40)
        .map(|_| {
            let copy = diverged(&mut random, &query, 0.99);
            vec![
                [
                    random_bases(&mut random, 500),
                    copy,
                    random_bases(&mut random, 500),
                ]
                .concat(),
            ]
        })
        .collect();
    let shard = test_shard(directory.path(), &entries);
    let config = config(SearchStage::Align);
    let searcher = Searcher::new(&shard).unwrap().with_locate_slice(16);
    let (summary, events) = search_with(&searcher, &query, false, &config, false);
    assert_eq!(summary.sketch.possible_entries, 40);
    assert_eq!(summary.align.confirmed_entries, 40);
    assert!(
        events
            .values()
            .all(|list| matches!(list.last(), Some(EntryEvent::Confirmed { .. })))
    );
    let (summary, events) = search_with(&searcher, &query, false, &config, true);
    assert!(matches!(
        summary.completion,
        Completion::Stopped(Stopped::Asked)
    ));
    assert_eq!(events.len(), 40);
    let unfinished =
        |list: &Vec<EntryEvent>| matches!(list.last(), Some(EntryEvent::Unfinished { .. }));
    assert!(events.values().all(unfinished), "{events:?}");
}

/// Stage 3 query tables are built lazily only once at least one candidate entry is located.
#[test]
fn prepared_query_built_lazily() {
    let directory = tempfile::tempdir().unwrap();
    let (shard, planted) = planted_shard(directory.path());
    let unrelated = random_bases(&mut rng(0x1a27), QUERY_LENGTH);
    let config = config(SearchStage::Align);
    let searcher = Searcher::new(&shard).unwrap();

    let missing = searcher.share_query(&unrelated, false, &config, (u64::MAX, None));
    assert!(!missing.is_prepared());
    let stop = AtomicBool::new(false);
    let control = SearchControl {
        deadline: None,
        stop: &stop,
    };
    let (sender, receiver) = sync_channel(64);
    let summary = searcher
        .search_prepared(
            &unrelated,
            false,
            &config,
            control,
            &sender,
            (None, Some(&missing), BatchParts::default()),
        )
        .unwrap();
    drop(sender);
    assert_eq!(receiver.iter().count(), 0);
    assert_eq!(summary.align.entries, 0);
    assert!(!missing.is_prepared());

    let present = searcher.share_query(&planted, false, &config, (u64::MAX, None));
    assert!(!present.is_prepared());
    let (sender, receiver) = sync_channel(64);
    let summary = searcher
        .search_prepared(
            &planted,
            false,
            &config,
            control,
            &sender,
            (None, Some(&present), BatchParts::default()),
        )
        .unwrap();
    drop(sender);
    let _ = receiver.iter().count();
    assert_eq!(summary.align.confirmed_entries, 2);
    assert!(present.is_prepared());
}

/// Every entry uses the same buckets. A repeated copy adds bins without adding seed hits.
fn locator_passes(count: usize, repeated: Option<usize>, frequent: bool) -> u64 {
    let directory = tempfile::tempdir().unwrap();
    let query = random_bases(&mut rng(716), 800);
    let mut entries = vec![vec![query.clone()]; count];
    if let Some(index) = repeated {
        entries[index] = vec![query.repeat(16)];
    }
    let mut shard = test_shard(directory.path(), &entries);
    shard.network_seeds();
    let config = SearchConfig {
        threads: 1,
        frequent_seed_entries: Some(if frequent { 1 } else { u64::MAX }),
        ..config(SearchStage::Align)
    };
    let run = |limit| {
        let searcher = Searcher::new(&shard).unwrap().with_location_limit(limit);
        shard.seed_file().reset_locator_bucket_reads();
        let (summary, events) = search_with(&searcher, &query, false, &config, false);
        assert!(matches!(summary.completion, Completion::Complete));
        assert_eq!(summary.align.confirmed_entries, count as u64);
        let mut bytes = Vec::new();
        for event in events.values().flatten() {
            let name = event.entry().to_string();
            let record = crate::report::Record::from_event("query", &name, event).unwrap();
            serde_json::to_writer(&mut bytes, &record).unwrap();
            bytes.push(b'\n');
        }
        (summary, bytes, shard.seed_file().locator_bucket_reads())
    };
    let (expected, output, buckets) = run(usize::MAX);
    assert!(buckets > 0);
    assert_eq!(expected.sketch.frequent_seeds > 0, frequent);
    let hits = expected.locate.lookups as usize / count;
    let limit = 12 * hits;
    assert!(expected.locate.seed_locations > limit as u64);
    let (actual, bytes, reads) = run(limit);
    assert_eq!(without_times(actual), without_times(expected));
    assert!(bytes == output);
    assert_eq!(reads % buckets, 0);
    reads / buckets
}

#[test]
fn batches_rare_hits() {
    // Four groups of four fit on their first read.
    assert_eq!(locator_passes(16, None, false), 4);
}

#[test]
fn halves_frequent_hits() {
    // Without rare hits to estimate, split twice to reach four successful reads.
    assert_eq!(locator_passes(16, None, true), 7);
}

#[test]
fn streams_oversized_entry() {
    assert_eq!(locator_passes(1, Some(0), false), 2);
}

#[test]
fn isolates_oversized_entry() {
    // Only the affected group needs two splits and a streaming read.
    assert_eq!(locator_passes(16, Some(6), false), 4 + 4 + 1);
}

/// Frequent-seed locator buckets are read once across multi-slice Stage 2 searches (and bounded
/// cleanly by super-slice pair budgets), giving exact bit-for-bit results matching single-slice.
#[test]
fn frequent_seeds_deduplicated_across_slices() {
    let directory = tempfile::tempdir().unwrap();
    let mut random = rng(0xf2e9);
    let query = random_bases(&mut random, 2_000);
    // 36 entries sharing the planted query: with `frequent_seed_entries = Some(8)`, almost every
    // query seed becomes frequent.
    let entries: Vec<Vec<Vec<u8>>> = (0..36)
        .map(|_| {
            let copy = diverged(&mut random, &query, 0.99);
            vec![
                [
                    random_bases(&mut random, 400),
                    copy,
                    random_bases(&mut random, 400),
                ]
                .concat(),
            ]
        })
        .collect();
    let shard = test_shard(directory.path(), &entries);
    let cfg = SearchConfig {
        frequent_seed_entries: Some(8),
        ..config(SearchStage::Align)
    };
    let single = Searcher::new(&shard).unwrap().with_locate_slice(1_000);
    shard.seed_file().reset_locator_bucket_reads();
    let (expected_summary, expected_events) = search_with(&single, &query, false, &cfg, false);
    let single_locator_reads = shard.seed_file().locator_bucket_reads();
    assert!(expected_summary.sketch.frequent_seeds > 0);
    assert!(single_locator_reads > 0);
    assert_eq!(expected_summary.align.confirmed_entries, 36);
    let expected_text = without_times(expected_summary);

    // Multi-slice with single super-slice reads frequent-seed locator buckets ONCE across all 6
    // slices (not 6x), matching the single-slice bucket read count (plus any rare-seed overlap).
    let multi = Searcher::new(&shard).unwrap().with_locate_slice(6);
    shard.seed_file().reset_locator_bucket_reads();
    let (multi_summary, multi_events) = search_with(&multi, &query, false, &cfg, false);
    let multi_locator_reads = shard.seed_file().locator_bucket_reads();
    assert_eq!(without_times(multi_summary), expected_text);
    assert_eq!(multi_events, expected_events);
    // Without deduplication, 6 slices would re-read all frequent-seed buckets 6x (~6x reads).
    assert!(
        multi_locator_reads <= single_locator_reads * 2,
        "frequent-seed buckets should not be re-read per slice: single={single_locator_reads}, multi={multi_locator_reads}"
    );

    // Multi-slice with tiny frequent pair budget forces multiple super-slices and still matches.
    let bounded = Searcher::new(&shard)
        .unwrap()
        .with_locate_slice(6)
        .with_location_limit(64);
    shard.seed_file().reset_locator_bucket_reads();
    let (bounded_summary, bounded_events) = search_with(&bounded, &query, false, &cfg, false);
    let bounded_locator_reads = shard.seed_file().locator_bucket_reads();
    assert_eq!(without_times(bounded_summary), expected_text);
    assert_eq!(bounded_events, expected_events);
    assert!(
        bounded_locator_reads >= multi_locator_reads,
        "tight pair budget splits into more super-slices: multi={multi_locator_reads}, bounded={bounded_locator_reads}"
    );
}

/// Both Locate and Align modes preserve `config.flank` exactly (no silent flank capping), so a
/// split fragment placed beyond `query_len + 1_024` across a 16 KiB bin boundary is still found
/// losslessly.
#[test]
fn align_preserves_configured_flank_zero_loss() {
    let directory = tempfile::tempdir().unwrap();
    let mut random = rng(0xf1a4);
    let query = random_bases(&mut random, 1_300);
    // Split the query across a 16 KiB bin boundary with a 5,000 bp insertion so the second piece
    // lies outside `query_len + 1_024` (= 2,324 bp) of bin 0 yet inside `config.flank = 8_192`.
    let left_piece = diverged(&mut random, &query[..900], 0.99);
    let right_piece = diverged(&mut random, &query[900..], 0.99);
    let contig = [
        random_bases(&mut random, 15_000),
        left_piece,
        random_bases(&mut random, 5_000),
        right_piece,
        random_bases(&mut random, 10_000),
    ]
    .concat();
    let shard = test_shard(directory.path(), &[vec![contig]]);

    let mut cfg = SearchConfig {
        last_stage: SearchStage::Locate,
        flank: 8_192,
        ..search_config(2)
    };
    let (_, locate_events) = search_events(&shard, &query, false, &cfg, false);
    let EntryEvent::Located(locate_only, _) = &locate_events[&0][1] else {
        panic!("expected Located event");
    };
    let locate_windows = &locate_only.alignment_windows[0].ranges;

    cfg.last_stage = SearchStage::Align;
    let (align_summary, align_events) = search_events(&shard, &query, false, &cfg, false);
    assert_eq!(align_summary.align.confirmed_entries, 1);
    let EntryEvent::Located(align_located, _) = &align_events[&0][1] else {
        panic!("expected Located event in Align search");
    };
    // Stage 2 windows in Align mode match Locate mode identically (no silent flank reduction).
    assert_eq!(&align_located.alignment_windows[0].ranges, locate_windows);
    // Both split pieces are recovered with full coverage.
    let frags = fragments(last_event(&align_events, 0));
    let total_query_covered: u64 = frags
        .iter()
        .map(|f| f.alignment.query_interval.end - f.alignment.query_interval.start)
        .sum();
    assert!(
        total_query_covered >= 1_250,
        "split fragment across bin boundary should be recovered losslessly: {frags:?}"
    );
}

/// A stolen stage-3 entry returning `resource_incomplete: true` in an early candidate slice must
/// NOT abort later candidate slices or locally `passed` entries in `align_again`, must still set
/// `Completion::ResourceIncomplete` when no fatal error/stop occurred, and must still yield
/// precedence to any later stop or error.
#[test]
fn stolen_resource_incomplete_does_not_abort_later_slices_or_mask_stop() {
    use super::AlignStageError;
    use super::LocatedEntry;
    use super::align_stage::Limit;
    use super::driver::AlignStageWork;
    use super::events::LimitNote;

    let directory = tempfile::tempdir().unwrap();
    let mut random = rng(0x5701_e10c);
    let query = random_bases(&mut random, 1_500);
    // 6 entries across 3 slices of 2 entries each.
    let entries: Vec<Vec<Vec<u8>>> = (0..6)
        .map(|_| {
            let copy = diverged(&mut random, &query, 0.99);
            vec![
                [
                    random_bases(&mut random, 1_000),
                    copy,
                    random_bases(&mut random, 1_000),
                ]
                .concat(),
            ]
        })
        .collect();
    let shard = test_shard(directory.path(), &entries);
    // Force every locally aligned entry through `align_again` via `max_fragment_bytes = 1`.
    let mut cfg = search_config(1);
    cfg.align.max_fragment_bytes = 1;

    // 1. Steal entry 0 in slice 0 with `resource_incomplete = true`; entries 1..6 across slices
    // 0, 1, and 2 run locally and are raised in `align_again` without any `Unfinished` events.
    let searcher = Searcher::new(&shard).unwrap().with_locate_slice(2);
    let stop = AtomicBool::new(false);
    let control = SearchControl {
        deadline: None,
        stop: &stop,
    };
    let (tx, rx) = sync_channel(256);
    let stolen_count = std::sync::atomic::AtomicUsize::new(0);
    let stealer = |located: &LocatedEntry, _backlog: usize| {
        if located.entry == 0 {
            stolen_count.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            let work = AlignStageWork {
                entries: 1,
                limited_entries: 1,
                ..AlignStageWork::default()
            };
            let note = LimitNote::Undecided {
                entry: "entry0".into(),
                budget: 0,
                error: AlignStageError::TooLarge {
                    what: "the alignment windows of one contig",
                    needed: 9_000,
                    limit: 1,
                    kind: Limit::WindowBases,
                },
            };
            return Some((work, true, Vec::new(), vec![note]));
        }
        None
    };
    let summary = searcher
        .search_with_stealer(&query, false, &cfg, control, &tx, &stealer)
        .unwrap();
    drop(tx);
    let collected: Vec<EntryEvent> = rx.into_iter().collect();

    assert_eq!(stolen_count.load(std::sync::atomic::Ordering::Relaxed), 1);
    assert!(
        !collected
            .iter()
            .any(|event| matches!(event, EntryEvent::Unfinished { .. })),
        "no later slice or passed entry may be abandoned as Unfinished: {collected:?}"
    );
    let confirmed: usize = collected
        .iter()
        .filter(|event| matches!(event, EntryEvent::Confirmed { .. }))
        .count();
    assert_eq!(confirmed, 5, "all 5 non-stolen entries must be confirmed");
    assert_eq!(
        summary.raised.len(),
        5,
        "all 5 local entries raised in align_again"
    );
    assert_eq!(summary.limited.len(), 1, "stolen LimitNote preserved");
    assert!(
        matches!(summary.completion, Completion::ResourceIncomplete),
        "expected ResourceIncomplete, got {:?}",
        summary.completion
    );

    // 2. A later stop takes precedence over an earlier stolen `resource_incomplete = true`.
    let stop2 = AtomicBool::new(false);
    let control2 = SearchControl {
        deadline: None,
        stop: &stop2,
    };
    let (tx2, rx2) = sync_channel(256);
    let stealer_then_stop = |located: &LocatedEntry, _backlog: usize| {
        if located.entry == 0 {
            let work = AlignStageWork {
                entries: 1,
                limited_entries: 1,
                ..AlignStageWork::default()
            };
            return Some((work, true, Vec::new(), Vec::new()));
        }
        // Trigger stop on a later slice so `Stopped::Asked` must supersede `ResourceIncomplete`.
        if located.entry >= 2 {
            stop2.store(true, std::sync::atomic::Ordering::Relaxed);
        }
        None
    };
    let summary2 = searcher
        .search_with_stealer(&query, false, &cfg, control2, &tx2, &stealer_then_stop)
        .unwrap();
    drop(tx2);
    let _ = rx2.into_iter().count();
    assert_eq!(
        summary2.align.limited_entries, 1,
        "entry 0 must have been stolen with resource_incomplete before the later stop"
    );
    assert!(
        matches!(summary2.completion, Completion::Stopped(Stopped::Asked)),
        "later stop must take precedence over stolen ResourceIncomplete, got {:?}",
        summary2.completion
    );
}

/// Searches `query` in `searcher` with `parts`, and returns the summary without times and the
/// events of each entry, in order.
fn searched_with(
    searcher: &Searcher<'_>,
    (query, circular): (&[u8], bool),
    config: &SearchConfig,
    parts: BatchParts<'_>,
) -> (String, BTreeMap<u32, Vec<EntryEvent>>) {
    let (sender, receiver) = sync_channel(64);
    let mut events = BTreeMap::<u32, Vec<EntryEvent>>::new();
    let summary = std::thread::scope(|scope| {
        let search = scope.spawn(|| {
            let parts = (None, None, parts);
            let summary =
                searcher.search_prepared(query, circular, config, no_stop(), &sender, parts);
            drop(sender);
            summary
        });
        for event in receiver {
            events.entry(event.entry()).or_default().push(event);
        }
        search.join().unwrap().unwrap()
    });
    (without_times(summary), events)
}

/// Overlapping queries searched at the same time in two shards with the read hints of their
/// group give the events and summaries they give with hints of their own, linear, circular and
/// with an entry left out, while the shared hints pass on fewer bases than the searches offer.
#[test]
fn grouped_hints_same() {
    let (first, second) = (tempfile::tempdir().unwrap(), tempfile::tempdir().unwrap());
    let mut random = rng(0x6a7);
    let entries: Vec<Vec<Vec<u8>>> = (0..4)
        .map(|_| {
            vec![
                random_bases(&mut random, 30_000),
                random_bases(&mut random, 6_000),
            ]
        })
        .collect();
    let shards = [
        test_shard(first.path(), &entries),
        test_shard(second.path(), &entries[1..]),
    ];
    let searchers: Vec<_> = shards.iter().map(|s| Searcher::new(s).unwrap()).collect();
    let bases = &entries[1][0];
    let mut queries: Vec<Vec<u8>> = [2_000..9_000, 4_000..11_000, 6_000..13_000]
        .map(|at| bases[at].to_vec())
        .to_vec();
    queries.push(entries[2][1].clone());
    for (circular, skip_entry) in [(false, None), (true, None), (false, Some(1))] {
        let config = SearchConfig {
            skip_entry,
            ..config(SearchStage::Align)
        };
        let each = |parts: BatchParts<'_>| {
            let search = |query: &Vec<u8>| {
                let shards = searchers.iter();
                let query = (&query[..], circular);
                shards
                    .map(|s| searched_with(s, query, &config, parts))
                    .collect::<Vec<_>>()
            };
            std::thread::scope(|scope| {
                let runs: Vec<_> = (queries.iter())
                    .map(|query| scope.spawn(move || search(query)))
                    .collect();
                runs.into_iter()
                    .map(|run| run.join().unwrap())
                    .collect::<Vec<_>>()
            })
        };
        let separate = each(BatchParts::default());
        let hints = GroupHints::default();
        let together = each(BatchParts {
            hints: Some(&hints),
            ..BatchParts::default()
        });
        assert_eq!(together, separate, "{circular} {skip_entry:?}");
        let confirmed = (separate.iter().flatten())
            .filter(|(summary, _)| !summary.contains("confirmed_entries: 0"));
        assert!(confirmed.count() >= 4, "{circular} {skip_entry:?}");
        let counts = hints.counts();
        assert!(counts.passed_bases < counts.offered_bases, "{counts:?}");
    }
}

/// A gene that 14 clusters of drafts hold in several copies: a search that releases each cluster
/// with its last candidate gives the events of one that keeps them all, and leaves no decoded
/// block behind, for a query that reuses results and one too short to.
#[test]
fn clusters_released_exact() {
    let directory = tempfile::tempdir().unwrap();
    let mut random = rng(0xfa70);
    let query = random_bases(&mut random, 2_600);
    let mut entries = Vec::new();
    for _ in 0..14 {
        // Past the size of entries that share one pack, each family gets a cluster of its own.
        let mut contigs: Vec<Vec<u8>> = (0..3).map(|_| random_bases(&mut random, 87_000)).collect();
        for (at, contig) in contigs.iter_mut().enumerate() {
            let mut copy = diverged(&mut random, &query, 0.985);
            if at == 1 {
                copy = reverse_complement(&copy);
            }
            contig.splice(40_000..40_000, copy);
        }
        for member in 0..4 {
            let mut own: Vec<Vec<u8>> = (contigs.iter())
                .map(|contig| match member {
                    0 => contig.clone(),
                    _ => diverged(&mut random, contig, 0.9995),
                })
                .collect();
            own.rotate_left(member % 3);
            entries.push(own);
        }
    }
    let inputs = write_entries(directory.path(), &entries);
    let mut options = build_options(directory.path(), 4);
    options.parameters.order = crate::index::order::EntryOrder::Similarity;
    let output = directory.path().join("shard.jam");
    build_shard(&inputs, &output, &options).unwrap();
    // Tables of its own keep the blocks of other tests out of the shared cache.
    let own = ShardOptions {
        tables: Some(Arc::new(ContigTables::new(64 << 20))),
        ..ShardOptions::default()
    };
    let shard = Shard::open_with(&Location::File(output), &own).unwrap();
    assert!(shard.manifest().clusters.len() >= 14);
    for length in [2_600, 900] {
        let run = |release: bool, threads: usize| {
            let config = SearchConfig {
                release_clusters: release,
                threads,
                ..config(SearchStage::Align)
            };
            let searcher = Searcher::new(&shard).unwrap().with_reuse(true);
            let (summary, events) = search_with(&searcher, &query[..length], false, &config, false);
            assert!(matches!(summary.completion, Completion::Complete));
            assert_eq!(summary.align.confirmed_entries, 56);
            let events: Vec<String> = events.values().map(|event| format!("{event:?}")).collect();
            (events, shard.decoded_usage())
        };
        let (released, left) = run(true, 4);
        assert_eq!(left, 0, "query of {length}");
        let (kept, held) = run(false, 4);
        assert!(held > 0);
        assert!(released == kept, "query of {length}");
        assert!(run(true, 1).0 == kept);
    }
}
