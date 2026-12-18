//! Tests of the reach of prepared contigs and of entries dropped once their fragments cannot
//! reach the coverage.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::tests::{EntryContigs, build, located};
use super::*;
use crate::align::Interval;
use crate::test_support::{no_stop, random_bases, rng, with_substitutions};

/// Contigs that hold pieces of `query`: copies, substituted copies on both strands, a run of
/// one base and a piece inside unrelated bases, each between random flanks. A piece starts
/// every `step` query bases; flanks are `flank` bases or up to 1,800 more.
fn piece_contigs(query: &[u8], seed: u64, step: usize, flank: usize) -> Vec<(String, Vec<u8>)> {
    let mut random = rng(seed);
    let mut contigs = Vec::new();
    for (index, start) in (0..query.len() - 1_500).step_by(step).enumerate() {
        let length = 400 + 300 * (index % 4);
        let piece = &query[start..start + length];
        let piece = match index % 4 {
            0 => piece.to_vec(),
            1 => with_substitutions(&mut random, piece, 0.9),
            2 => crate::seeds::reverse_complement(&with_substitutions(&mut random, piece, 0.85)),
            _ => [piece, &[b'A'; 120][..], piece].concat(),
        };
        let flank = flank + 900 * (index % 3);
        let bases = [
            random_bases(&mut random, flank),
            piece,
            random_bases(&mut random, flank),
        ]
        .concat();
        contigs.push((format!("c{index}"), bases));
    }
    contigs
}

/// The query bases covered by `intervals`.
fn covered(intervals: Vec<Interval>) -> u64 {
    Interval::total_length(&Interval::union(intervals))
}

#[test]
fn reach_holds_fragments() {
    let directory = tempfile::tempdir().unwrap();
    let mut random = rng(5);
    let query = [
        random_bases(&mut random, 9_000),
        vec![b'A'; 150],
        random_bases(&mut random, 3_000),
    ]
    .concat();
    let entries: Vec<EntryContigs> = (0..3)
        .map(|seed| {
            (
                format!("e{seed}"),
                piece_contigs(&query, 40 + seed, 1_700, 200),
            )
        })
        .collect();
    let shard = build(directory.path(), &entries);
    let config = AlignStageConfig::default();
    let rule = DecisionRule::default();
    let prepared = PreparedQuery::new(&query, false, &config).unwrap();
    let workspace = AlignStageWorkspace::default();
    let mut checked = 0;
    for entry in 0..entries.len() as u32 {
        // Small flanks leave cut window edges in the longer contigs.
        for flank in [100, 3_000] {
            let located = located(&shard, entry, &query, flank);
            let packed = shard.packed(entry).unwrap();
            for windows in &located.alignment_windows {
                let job = contig::ContigJob::new(
                    &packed,
                    windows.contig,
                    &prepared,
                    &config,
                    &rule,
                    None,
                    no_stop(),
                )
                .unwrap();
                let mut work = AlignWork::default();
                let round = job.prepare(&windows.ranges, &workspace, &mut work).unwrap();
                let Some(reach) = job.reach(round.prepared.as_deref().unwrap()) else {
                    continue;
                };
                let mut fragments = place::Collected::new(config.max_fragment_bytes);
                job.finish(round, &workspace, &mut fragments, &mut work)
                    .unwrap();
                let segments: Vec<Interval> = (fragments.into_list().unwrap().iter())
                    .flat_map(|fragment| fragment.query_segments.clone())
                    .collect();
                let reached = covered(reach.clone());
                assert_eq!(covered([reach, segments.clone()].concat()), reached);
                checked += usize::from(!segments.is_empty());
            }
        }
    }
    assert!(checked >= 10, "{checked}");
}

#[test]
fn short_entries_stop() {
    let directory = tempfile::tempdir().unwrap();
    let mut random = rng(9);
    let query = random_bases(&mut random, 80_000);
    let whole = with_substitutions(&mut random, &query, 0.97);
    // Short flanks keep the reach of each piece small: past the first batch it falls short.
    let mut pieces = piece_contigs(&query, 3, 2_500, 100);
    for (_, bases) in &mut pieces {
        bases.truncate(bases.len().min(1_900));
    }
    let entries: Vec<EntryContigs> = vec![
        ("pieces".to_string(), pieces),
        ("whole".to_string(), vec![("c".to_string(), whole)]),
    ];
    let shard = build(directory.path(), &entries);
    let config = AlignStageConfig::default();
    let prepared = PreparedQuery::new(&query, false, &config).unwrap();
    let workspace = AlignStageWorkspace::default();
    for rule in [
        DecisionRule::default(),
        DecisionRule {
            min_identity: 0.8,
            min_fragment_identity: 0.8,
            ..DecisionRule::default()
        },
    ] {
        for entry in 0..2 {
            let located = located(&shard, entry, &query, 3_000);
            let packed = shard.packed(entry).unwrap();
            let aligned = align_packed_entry(
                &EntryRequest {
                    packed: &packed,
                    query: &prepared,
                    located: &located,
                    config: &config,
                    rule: &rule,
                    workspace: &workspace,
                    control: no_stop(),
                },
                None,
                None,
            )
            .unwrap();
            let (fragments, all_work, _) = entry_fragments(&EntryRequest {
                packed: &packed,
                query: &prepared,
                located: &located,
                config: &config,
                rule: &rule,
                workspace: &workspace,
                control: no_stop(),
            })
            .unwrap();
            let low = &prepared.low_complexity;
            let full = rule
                .decide(prepared.length(), fragments, low, || false, |_| 0)
                .unwrap();
            // The pieces cover less than half the query: aligning stops before the last ones.
            assert_eq!(aligned.decision.qualifies, entry == 1);
            assert_eq!(aligned.decision.qualifies, full.qualifies);
            if entry == 1 {
                assert_eq!(aligned.decision, full);
                assert_eq!(aligned.work, all_work);
            } else {
                assert!(aligned.work.alignments < all_work.alignments, "{aligned:?}");
            }
        }
    }
}

#[test]
fn proven_reach_same() {
    // Query pieces among unrelated contigs, every contig one window: the windows proven empty
    // reach nothing, and each contig reaches and aligns the same with and without proofs.
    let directory = tempfile::tempdir().unwrap();
    let mut random = rng(13);
    let query = [
        random_bases(&mut random, 9_000),
        vec![b'A'; 150],
        random_bases(&mut random, 3_000),
    ]
    .concat();
    let mut contigs = piece_contigs(&query, 14, 1_700, 200);
    for index in 0..40 {
        contigs.push((
            format!("u{index}"),
            random_bases(&mut random, 700 + 13 * index),
        ));
    }
    let entries: Vec<EntryContigs> = vec![("mixed".to_string(), contigs)];
    let shard = build(directory.path(), &entries);
    let located = super::dense_tests::whole_contigs(&shard, 0, query.len() as u64);
    let config = AlignStageConfig::default();
    let rule = DecisionRule::default();
    let prepared = PreparedQuery::new(&query, false, &config).unwrap();
    let workspace = AlignStageWorkspace::default();
    let packed = shard.packed(0).unwrap();
    let (with, without) = super::window::with_and_without(|| {
        let mut results = Vec::new();
        let mut proven = 0;
        for windows in &located.alignment_windows {
            let contig = windows.contig;
            let job =
                contig::ContigJob::new(&packed, contig, &prepared, &config, &rule, None, no_stop());
            let job = job.unwrap();
            let mut work = AlignWork::default();
            let round = job.prepare(&windows.ranges, &workspace, &mut work).unwrap();
            let read = round.prepared.as_deref().unwrap();
            proven += read.iter().filter(|window| window.read().is_none()).count();
            let reach = job.reach(read);
            let mut fragments = place::Collected::new(config.max_fragment_bytes);
            job.finish(round, &workspace, &mut fragments, &mut work)
                .unwrap();
            results.push((reach, fragments.into_list().unwrap(), work));
        }
        (results, proven)
    });
    assert_eq!(with.0, without.0);
    assert!(with.1 >= 40 && without.1 == 0, "{} {}", with.1, without.1);
    let reached =
        |(reach, _, _): &(Option<Vec<Interval>>, _, _)| reach.as_ref().map(|r| covered(r.clone()));
    assert!(
        with.0
            .iter()
            .filter_map(reached)
            .filter(|&bases| bases > 0)
            .count()
            >= 5
    );
}
