//! End-to-end tests of stage 3 on small generated shards. Alignment windows come from exact
//! k-mer matches between the query and each contig, as stage 2 would find them from seeds.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::*;
use crate::align::{Interval, Strand, format_cigar};
use crate::decide::{Fragment, QueryCoverage};
use crate::index::{BuildOptions, EntryInput, Parameters, Shard, build_shard};
use crate::search::ContigWindows;
use crate::seeds::reverse_complement;
use crate::storage::{MappedFile, SliceSource};
use crate::test_support::{no_stop, random_bases, rng, with_substitutions};
use std::collections::HashSet;
use std::ops::Range;
use std::path::Path;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};

/// Conserved stretches of `kept` bases between diverged stretches of `diverged` bases.
fn clustered(sequence: &[u8], kept: usize, diverged: usize, per_thousand: u64) -> Vec<u8> {
    let mut copy = Vec::with_capacity(sequence.len());
    for (index, block) in sequence.chunks(kept + diverged).enumerate() {
        copy.extend_from_slice(&block[..kept.min(block.len())]);
        if block.len() > kept {
            let identity = 1.0 - per_thousand as f64 / 1000.0;
            copy.extend(with_substitutions(
                &mut rng(77 + index as u64),
                &block[kept..],
                identity,
            ));
        }
    }
    copy
}

/// An entry: its name and its contigs.
pub(super) type EntryContigs = (String, Vec<(String, Vec<u8>)>);

/// Builds a shard with one FASTA file per entry in `directory`.
pub(super) fn build(directory: &Path, entries: &[EntryContigs]) -> Shard {
    let mut inputs = Vec::new();
    for (name, contigs) in entries {
        let mut text = Vec::new();
        for (contig, sequence) in contigs {
            text.extend_from_slice(format!(">{contig}\n").as_bytes());
            text.extend_from_slice(sequence);
            text.push(b'\n');
        }
        let path = directory.join(format!("{name}.fa"));
        std::fs::write(&path, text).unwrap();
        inputs.push(EntryInput {
            name: name.clone(),
            path,
        });
    }
    let options = BuildOptions {
        parameters: Parameters::default(),
        bucket_bits: Some(8),
        threads: 2,
        temporary_directory: directory.to_path_buf(),
        singleton: false,
        sketch_only: false,
        chunks: 1,
    };
    let root = directory.join("shard.jam");
    build_shard(&inputs, &root, &options).unwrap();
    Shard::open(&root).unwrap()
}

/// Entries of one contig each.
pub(super) fn single_contig_entries(entries: &[(&str, &[u8])]) -> Vec<EntryContigs> {
    entries
        .iter()
        .map(|(name, sequence)| (name.to_string(), vec![("c".to_string(), sequence.to_vec())]))
        .collect()
}

/// The windows stage 2 would give: the 1,024-base bins that hold a 21-mer of the query on
/// either strand, widened by `flank` bases and merged per contig.
pub(super) fn located(shard: &Shard, entry: u32, query: &[u8], flank: u64) -> LocatedEntry {
    const K: usize = 21;
    let query = query.to_ascii_uppercase();
    let mut kmers = HashSet::new();
    for strand in [query.clone(), reverse_complement(&query)] {
        let scanned = [&strand[..], &strand[..(K - 1).min(strand.len())]].concat();
        kmers.extend(scanned.windows(K).map(<[u8]>::to_vec));
    }
    let packed = shard.packed(entry).unwrap();
    let mut windows = Vec::new();
    for contig in 0..packed.contig_count() {
        let range = packed.contig_range(contig).unwrap();
        let length = range.end - range.start;
        let mut bases = Vec::new();
        packed.read(contig, 0..length, &mut bases).unwrap();
        let mut ranges: Vec<Range<u64>> = bases
            .windows(K)
            .enumerate()
            .filter(|(_, kmer)| kmers.contains(*kmer))
            .map(|(at, _)| {
                let bin = at as u64 >> 10 << 10;
                bin.saturating_sub(flank)..(bin + 1024 + flank).min(length)
            })
            .collect();
        window::merge_spans(&mut ranges);
        if !ranges.is_empty() {
            windows.push(ContigWindows {
                contig: contig as u32,
                ranges,
            });
        }
    }
    LocatedEntry {
        entry,
        coverage_bound: query.len() as u64,
        containment_estimate: 1.0,
        alignment_windows: windows,
    }
}

pub(super) fn rule(coverage: &str) -> DecisionRule {
    DecisionRule {
        min_query_coverage: coverage.parse::<QueryCoverage>().unwrap(),
        min_identity: 0.8,
        min_fragment_identity: 0.0,
        min_fragment_columns: 100,
        ..DecisionRule::default()
    }
}

/// Runs stage 3 for one located entry.
pub(super) fn align_located(
    shard: &Shard,
    query: &[u8],
    circular: bool,
    located: &LocatedEntry,
    rule: &DecisionRule,
) -> AlignedEntry {
    let config = AlignStageConfig::default();
    let prepared = PreparedQuery::new(query, circular, &config).unwrap();
    let control = no_stop();
    let workspace = AlignStageWorkspace::default();
    align_entry(
        shard, &prepared, located, &config, rule, &workspace, control,
    )
    .unwrap()
}

/// Locates and aligns entry `entry`, with windows of 300 flanking bases.
pub(super) fn align(
    shard: &Shard,
    entry: u32,
    query: &[u8],
    circular: bool,
    rule: &DecisionRule,
) -> AlignedEntry {
    let located = located(shard, entry, query, 300);
    align_located(shard, query, circular, &located, rule)
}

/// Every fragment of the mosaic, primary and alternative.
pub(super) fn fragments(aligned: &AlignedEntry) -> Vec<&Fragment> {
    let mosaic = &aligned.decision.mosaic;
    let primary = mosaic.primary.iter().map(|selected| &selected.fragment);
    primary.chain(mosaic.alternatives.iter()).collect()
}

/// The nine entries of the stage 3 tests, named s1 to s9.
fn fixture_entries(query: &[u8]) -> Vec<EntryContigs> {
    let flank = |length: usize, seed: u64| random_bases(&mut rng(seed), length);
    let named = |name: &str, contigs: Vec<(&str, Vec<u8>)>| {
        let contigs = contigs
            .into_iter()
            .map(|(contig, bases)| (contig.to_string(), bases))
            .collect();
        (name.to_string(), contigs)
    };
    vec![
        named(
            "s1",
            vec![(
                "k141_1",
                [flank(400, 1), query.to_vec(), flank(300, 2)].concat(),
            )],
        ),
        named(
            "s2",
            vec![(
                "k141_2",
                reverse_complement(&clustered(query, 500, 500, 250)),
            )],
        ),
        named(
            "s3",
            vec![
                ("a", [query[..1400].to_vec(), flank(200, 3)].concat()),
                ("b", reverse_complement(&query[1500..])),
            ],
        ),
        named(
            "s4",
            vec![(
                "x",
                [flank(2000, 4), query[1000..1400].to_vec(), flank(1000, 5)].concat(),
            )],
        ),
        named(
            "s6",
            vec![
                (
                    "high",
                    with_substitutions(&mut rng(6), &query[..1600], 0.95),
                ),
                ("low", clustered(&query[1600..], 100, 300, 370)),
            ],
        ),
        named(
            "s7",
            vec![
                ("p", query[..2000].to_vec()),
                ("q", with_substitutions(&mut rng(7), &query[..2000], 0.99)),
                ("r", query[2000..].to_vec()),
            ],
        ),
        named(
            "s8",
            vec![("ring", [&query[2200..], &query[..2200]].concat())],
        ),
        (
            "s9".to_string(),
            query
                .chunks(100)
                .enumerate()
                .map(|(index, piece)| (format!("short{index}"), piece.to_vec()))
                .collect(),
        ),
    ]
}

struct Fixture {
    _directory: tempfile::TempDir,
    shard: Shard,
    query: Vec<u8>,
}

fn fixture() -> Fixture {
    let directory = tempfile::tempdir().unwrap();
    let query = random_bases(&mut rng(11), 3000);
    let shard = build(directory.path(), &fixture_entries(&query));
    Fixture {
        _directory: directory,
        shard,
        query,
    }
}

/// The entry index of a fixture entry by name.
fn entry(name: &str) -> u32 {
    ["s1", "s2", "s3", "s4", "s6", "s7", "s8", "s9"]
        .iter()
        .position(|entry| *entry == name)
        .unwrap() as u32
}

#[test]
fn planted_query_placed() {
    let fixture = fixture();
    let s1 = align(
        &fixture.shard,
        entry("s1"),
        &fixture.query,
        false,
        &rule("0.5"),
    );
    assert!(s1.decision.qualifies);
    assert_eq!(s1.entry, entry("s1"));
    let only = fragments(&s1);
    assert_eq!(only.len(), 1);
    assert_eq!(only[0].contig_index, 0);
    assert_eq!(only[0].alignment.strand, Strand::Forward);
    assert_eq!(
        only[0].alignment.contig_interval,
        Interval::new(400, 3400).unwrap()
    );
    assert_eq!(only[0].query_segments, [Interval::new(0, 3000).unwrap()]);
    assert_eq!(format_cigar(&only[0].alignment.runs), "3000=");
    assert_eq!(s1.decision.identity(), 1.0);
    assert_eq!(s1.decision.mosaic.covered_bases, 3000);
    assert!(s1.work.windows >= 1 && s1.work.bases_read >= 3000 && s1.work.alignments >= 1);
}

#[test]
fn reverse_copy_confirmed() {
    let fixture = fixture();
    let s2 = align(
        &fixture.shard,
        entry("s2"),
        &fixture.query,
        false,
        &rule("0.5"),
    );
    assert!(s2.decision.qualifies);
    assert!(
        fragments(&s2)
            .iter()
            .all(|fragment| fragment.alignment.strand == Strand::Reverse)
    );
    let identity = s2.decision.identity();
    assert!((0.84..0.91).contains(&identity), "{identity}");
    // The copy ends in a diverged block, so an alignment end may stop a few dozen bases early.
    let covered = s2.decision.mosaic.covered_bases;
    assert!(covered >= 2900, "{covered}");
}

#[test]
fn split_parts_count() {
    let fixture = fixture();
    let s3 = align(
        &fixture.shard,
        entry("s3"),
        &fixture.query,
        false,
        &rule("0.5"),
    );
    let contigs: HashSet<u32> = fragments(&s3).iter().map(|f| f.contig_index).collect();
    assert_eq!(contigs.len(), 2);
    assert!((2890..=2910).contains(&s3.decision.mosaic.covered_bases));
    let s7 = align(
        &fixture.shard,
        entry("s7"),
        &fixture.query,
        false,
        &rule("0.5"),
    );
    assert_eq!(s7.decision.mosaic.covered_bases, 3000);
    assert_eq!(s7.decision.mosaic.primary.len(), 2);
    assert_eq!(s7.decision.mosaic.alternatives.len(), 1);
    let s9 = align(
        &fixture.shard,
        entry("s9"),
        &fixture.query,
        false,
        &rule("1"),
    );
    assert!(s9.decision.qualifies);
    assert_eq!(s9.decision.mosaic.covered_bases, 3000);
    let contigs: HashSet<u32> = fragments(&s9).iter().map(|f| f.contig_index).collect();
    assert_eq!(contigs.len(), 30);
    // At full coverage the gap between the two contigs of s3 leaves it out.
    let s3 = align(
        &fixture.shard,
        entry("s3"),
        &fixture.query,
        false,
        &rule("1"),
    );
    assert!(!s3.decision.qualifies);
}

#[test]
fn low_entry_unreported() {
    let fixture = fixture();
    // s4 holds 400 query bases.
    let s4 = align(
        &fixture.shard,
        entry("s4"),
        &fixture.query,
        false,
        &rule("0.5"),
    );
    assert!(!s4.decision.qualifies);
    // A few flank bases may match the query by chance and extend the alignment.
    let covered = s4.decision.mosaic.covered_bases;
    assert!((400..410).contains(&covered), "{covered}");
}

#[test]
fn mixed_identities_combine() {
    let fixture = fixture();
    let s6 = align(
        &fixture.shard,
        entry("s6"),
        &fixture.query,
        false,
        &rule("0.75"),
    );
    let identities: Vec<f64> = fragments(&s6)
        .iter()
        .map(|fragment| fragment.alignment.identity())
        .collect();
    assert!(
        identities
            .iter()
            .any(|identity| (0.7..0.8).contains(identity)),
        "{identities:?}"
    );
    assert!(s6.decision.qualifies && s6.decision.identity() >= 0.8);
    let per_fragment = DecisionRule {
        min_fragment_identity: 0.8,
        ..rule("0.75")
    };
    let s6 = align(
        &fixture.shard,
        entry("s6"),
        &fixture.query,
        false,
        &per_fragment,
    );
    assert!(!s6.decision.qualifies);
}

#[test]
fn circular_origin_fragment() {
    let fixture = fixture();
    let ring = align(
        &fixture.shard,
        entry("s8"),
        &fixture.query,
        true,
        &rule("0.5"),
    );
    let only = fragments(&ring);
    assert_eq!(only.len(), 1);
    assert_eq!(
        only[0].query_segments,
        [
            Interval::new(2200, 3000).unwrap(),
            Interval::new(0, 2200).unwrap()
        ]
    );
    assert_eq!(format_cigar(&only[0].alignment.runs), "3000=");
    assert_eq!(ring.decision.mosaic.covered_bases, 3000);
    let linear = align(
        &fixture.shard,
        entry("s8"),
        &fixture.query,
        false,
        &rule("0.5"),
    );
    assert_eq!(fragments(&linear).len(), 2);
    assert_eq!(linear.decision.mosaic.covered_bases, 3000);
}

#[test]
fn foreign_contigs_ignored() {
    let fixture = fixture();
    let with_contig_rule = |coverage: f64| DecisionRule {
        min_contig_coverage: coverage,
        ..rule("0.5")
    };
    // The contig of s1 is 3,700 bases long and pairs 3,000 of them (81 percent).
    let s1 = |coverage| {
        align(
            &fixture.shard,
            entry("s1"),
            &fixture.query,
            false,
            &with_contig_rule(coverage),
        )
    };
    assert!(s1(0.5).decision.qualifies);
    assert!(!s1(0.9).decision.qualifies);
}

#[test]
fn repeat_contig_excluded() {
    let directory = tempfile::tempdir().unwrap();
    let query = random_bases(&mut rng(21), 3000);
    // Contig 0 holds the query with a few differences; contig 1 holds 600 query bases in
    // 10,000 unrelated ones, at a lower identity.
    let host = [
        random_bases(&mut rng(22), 4000),
        with_substitutions(&mut rng(23), &query[1000..1600], 0.9),
        random_bases(&mut rng(24), 5400),
    ]
    .concat();
    let entries = vec![(
        "assembly".to_string(),
        vec![
            (
                "plasmid".to_string(),
                with_substitutions(&mut rng(25), &query, 0.995),
            ),
            ("chromosome".to_string(), host),
        ],
    )];
    let shard = build(directory.path(), &entries);
    let all = align(&shard, 0, &query, false, &rule("0.5"));
    let contigs: HashSet<u32> = fragments(&all).iter().map(|f| f.contig_index).collect();
    assert_eq!(contigs, HashSet::from([0, 1]));
    let strict = DecisionRule {
        min_contig_coverage: 0.5,
        ..rule("0.5")
    };
    let counted = align(&shard, 0, &query, false, &strict);
    assert!(counted.decision.qualifies);
    assert!(fragments(&counted).iter().all(|f| f.contig_index == 0));
    // The repeat copy is only an alternative, so it does not change the identity.
    let alternatives = &all.decision.mosaic.alternatives;
    assert!(alternatives.iter().any(|f| f.contig_index == 1));
    assert_eq!(counted.decision.identity(), all.decision.identity());
}

#[test]
fn exact_pieces_chained() {
    // Thirteen contigs of 40 query bases each: the anchors of each start at window positions
    // 0, 4, ..., 24 and score 39, below the chain minimum of 40 bases.
    let directory = tempfile::tempdir().unwrap();
    let query = random_bases(&mut rng(20261023), 1000);
    let contigs = (0..13)
        .map(|i| (format!("c{i}"), query[80 * i..80 * i + 40].to_vec()))
        .collect();
    let shard = build(directory.path(), &[("pieces".to_string(), contigs)]);
    let rule = DecisionRule {
        min_query_coverage: "0.5".parse::<QueryCoverage>().unwrap(),
        min_identity: 0.95,
        ..DecisionRule::default()
    };
    let aligned = align(&shard, 0, &query, false, &rule);
    assert!(aligned.decision.qualifies);
    assert_eq!(aligned.decision.mosaic.covered_bases, 520);
    assert_eq!(fragments(&aligned).len(), 13);
}

/// Short contigs of a metagenome assembly large enough for a file of its own, each its own
/// window: one in ten holds a diverged query piece on either strand, the others are unrelated.
fn short_contigs(query: &[u8], seed: u64) -> Vec<(String, Vec<u8>)> {
    use rand::RngExt;
    let mut random = rng(seed);
    (0..350)
        .map(|index| {
            let length = random.random_range(600..1_100);
            let mut bases = random_bases(&mut random, length);
            if index % 10 == 3 {
                let start = random.random_range(0..query.len() - 400);
                let piece = with_substitutions(&mut random, &query[start..start + 400], 0.97);
                let piece = if index % 20 == 3 {
                    reverse_complement(&piece)
                } else {
                    piece
                };
                bases[100..500].copy_from_slice(&piece);
            }
            (format!("k141_{index}"), bases)
        })
        .collect()
}

/// The windows of the last round of each contig of `located` that are proven empty.
pub(super) fn proven_windows(shard: &Shard, located: &LocatedEntry, query: &[u8]) -> usize {
    let config = AlignStageConfig::default();
    let prepared = PreparedQuery::new(query, false, &config).unwrap();
    let (rule, workspace) = (DecisionRule::default(), AlignStageWorkspace::default());
    let packed = shard.packed(located.entry).unwrap();
    let mut proven = 0;
    for windows in &located.alignment_windows {
        let contig = windows.contig;
        let job =
            contig::ContigJob::new(&packed, contig, &prepared, &config, &rule, None, no_stop());
        let round = (job.unwrap())
            .prepare(&windows.ranges, &workspace, &mut AlignWork::default())
            .unwrap();
        let read = round.prepared.unwrap_or_default();
        proven += read.iter().filter(|window| window.read().is_none()).count();
    }
    proven
}

/// Entries decide alike with and without packed proofs, work counters included: short contigs
/// of one window each, and a bin of a long copy that widens over empty windows beside it. Each
/// entry has a shard of its own, as entries that share a cluster lend no packed bases.
#[test]
fn packed_proofs_same() {
    let directory = tempfile::tempdir().unwrap();
    let mut random = rng(0x5e5);
    let long = random_bases(&mut random, 6_000);
    let copy = [
        random_bases(&mut random, 5_000),
        long.clone(),
        random_bases(&mut random, 5_000),
    ]
    .concat();
    let shard = |name: &str, contigs: Vec<(String, Vec<u8>)>| {
        let path = directory.path().join(name);
        std::fs::create_dir(&path).unwrap();
        build(&path, &[(name.to_string(), contigs)])
    };
    let short = shard("short", short_contigs(&long, 1));
    let copy = shard("copy", vec![("c".to_string(), copy)]);
    let windows = super::dense_tests::whole_contigs(&short, 0, long.len() as u64);
    let on_copy = |ranges: Vec<Range<u64>>| LocatedEntry {
        entry: 0,
        coverage_bound: long.len() as u64,
        containment_estimate: 1.0,
        alignment_windows: vec![ContigWindows { contig: 0, ranges }],
    };
    // The bin of the copy grows over both empty windows, which are proven when read alone.
    let (empty, widened) = (
        on_copy(vec![1_000..1_800, 14_000..14_900]),
        on_copy(vec![1_000..1_800, 7_168..8_192, 14_000..14_900]),
    );
    let cases = [
        (&short, &windows, "0.05"),
        (&short, &windows, "1"),
        (&copy, &widened, "0.5"),
    ];
    for query in [&long[..], &long[2_000..2_600]] {
        let (proven, _) = window::with_and_without(|| proven_windows(&copy, &empty, query));
        assert_eq!(proven, 2);
        for (shard, located, coverage) in cases {
            let rule = rule(coverage);
            let (with, without) = window::with_and_without(|| {
                let aligned = align_located(shard, query, false, located, &rule);
                (aligned, proven_windows(shard, located, query))
            });
            assert_eq!(with.0, without.0, "{coverage}");
            assert_eq!(without.1, 0);
            if located.entry == 0 && located.alignment_windows.len() == 1 {
                assert!(with.0.work.widenings > 0 && with.0.decision.qualifies);
            } else {
                assert!(with.1 > 250, "{}", with.1);
            }
        }
    }
}

/// A window that does not grow is not read again while another window of its contig grows, and
/// the entry gets the fragments of both, as when every window is read again.
#[test]
fn still_window_kept() {
    let directory = tempfile::tempdir().unwrap();
    let (first, second) = (
        random_bases(&mut rng(45), 3_000),
        random_bases(&mut rng(46), 20_000),
    );
    let query = [first.clone(), second.clone()].concat();
    let random = |seed, length| random_bases(&mut rng(seed), length);
    let contig = [
        random(47, 5_000),
        first,
        random(48, 30_000),
        second,
        random(49, 5_000),
    ]
    .concat();
    let shard = build(
        directory.path(),
        &single_contig_entries(&[("two", &contig)]),
    );
    // The whole first copy, and only the first bin of the second.
    let located = LocatedEntry {
        entry: 0,
        coverage_bound: 23_000,
        containment_estimate: 1.0,
        alignment_windows: vec![ContigWindows {
            contig: 0,
            ranges: vec![2_000..11_000, 38_912..39_936],
        }],
    };
    let aligned = align_located(&shard, &query, false, &located, &rule("0.9"));
    assert!(aligned.decision.qualifies);
    assert!(aligned.work.widenings > 0);
    // Three rounds read both windows, then the second alone twice; without the kept window
    // they read six.
    assert_eq!((aligned.work.windows, aligned.work.widenings), (5, 2));
    let mut found: Vec<(Interval, String)> = (fragments(&aligned).into_iter())
        .map(|fragment| {
            (
                fragment.alignment.contig_interval,
                format_cigar(&fragment.alignment.runs),
            )
        })
        .collect();
    found.sort_by_key(|(interval, _)| interval.start);
    let expected = [
        (Interval::new(5_000, 8_000).unwrap(), "3000=".to_string()),
        (Interval::new(38_000, 58_000).unwrap(), "20000=".to_string()),
    ];
    assert_eq!(found, expected);
}

#[test]
fn window_widens_edge() {
    let directory = tempfile::tempdir().unwrap();
    let query = random_bases(&mut rng(42), 20_000);
    let contig = [
        random_bases(&mut rng(43), 5000),
        query.clone(),
        random_bases(&mut rng(44), 5000),
    ]
    .concat();
    let shard = build(
        directory.path(),
        &single_contig_entries(&[("long", &contig)]),
    );
    // Stage 2 found only the first bin of the copy.
    let first_bin = 5120..6144;
    let located = LocatedEntry {
        entry: 0,
        coverage_bound: 20_000,
        containment_estimate: 1.0,
        alignment_windows: vec![ContigWindows {
            contig: 0,
            ranges: vec![first_bin],
        }],
    };
    let aligned = align_located(&shard, &query, false, &located, &rule("1"));
    assert!(aligned.decision.qualifies);
    assert!(aligned.work.widenings > 0);
    let only = fragments(&aligned);
    assert_eq!(only.len(), 1);
    assert_eq!(
        only[0].alignment.contig_interval,
        Interval::new(5000, 25_000).unwrap()
    );
    assert_eq!(format_cigar(&only[0].alignment.runs), "20000=");
}

#[test]
fn insertion_deletion_sides() {
    let directory = tempfile::tempdir().unwrap();
    let query = random_bases(&mut rng(31), 2000);
    let extra = b"GGGGGGGGGG";
    // The contig lacks ten query bases, and then has ten bases the query lacks.
    let contig = [&query[..800], &query[810..1400], extra, &query[1400..]].concat();
    let reverse = reverse_complement(&contig);
    let entries = single_contig_entries(&[("forward", &contig), ("reverse", &reverse)]);
    let shard = build(directory.path(), &entries);
    for entry in [0, 1] {
        // Query-only bases are not covered: 1,990 of 2,000.
        let aligned = align(&shard, entry, &query, false, &rule("0.99"));
        assert!(aligned.decision.qualifies, "entry {entry}");
        let only = fragments(&aligned);
        assert_eq!(only.len(), 1, "entry {entry}");
        let counts = only[0].alignment.counts();
        assert_eq!((counts.insertions, counts.deletions), (10, 10));
        assert_eq!(aligned.decision.mosaic.covered_bases, 1990);
        assert_eq!(only[0].alignment.contig_interval.len(), 2000);
        let strand = [Strand::Forward, Strand::Reverse][entry as usize];
        assert_eq!(only[0].alignment.strand, strand);
        let cigar = format_cigar(&only[0].alignment.runs);
        assert!(cigar.contains("10I") && cigar.contains("10D"), "{cigar}");
    }
}

#[test]
fn cache_candidate_limit() {
    for budget in [0, 4 << 30] {
        assert!(AlignStageWorkspace::chain_cache(511, budget).is_none());
        assert!(AlignStageWorkspace::chain_cache(512, budget).is_some());
    }
}

/// A packed sequence source that sets the stop flag when it is first read after `armed`.
struct StopOnRead {
    file: SliceSource,
    armed: AtomicBool,
    stop: Arc<AtomicBool>,
    reads: AtomicUsize,
}

impl crate::storage::ReadAt for StopOnRead {
    fn read_exact_at(&self, offset: u64, buffer: &mut [u8]) -> std::io::Result<()> {
        if self.armed.load(Ordering::Relaxed) {
            self.reads.fetch_add(1, Ordering::Relaxed);
            self.stop.store(true, Ordering::Relaxed);
        }
        self.file.read_exact_at(offset, buffer)
    }

    fn size(&self) -> u64 {
        self.file.size()
    }
}

#[test]
fn stop_between_windows() {
    use crate::storage::ReadAt;
    let fixture = fixture();
    let s3 = entry("s3");
    let located = located(&fixture.shard, s3, &fixture.query, 300);
    assert_eq!(located.alignment_windows.len(), 2);
    let stop = Arc::new(AtomicBool::new(false));
    let file = MappedFile::open(&fixture.shard.sequence_path(s3).unwrap(), false).unwrap();
    let entries = &fixture.shard.manifest().entries;
    let range = entries[s3 as usize].sequence.as_ref().unwrap().range();
    let source = Arc::new(StopOnRead {
        file: SliceSource::new(Arc::new(file), range).unwrap(),
        armed: AtomicBool::new(false),
        stop: stop.clone(),
        reads: AtomicUsize::new(0),
    });
    let packed = fixture
        .shard
        .packed(s3)
        .unwrap()
        .with_source(source.clone());
    source.armed.store(true, Ordering::Relaxed);
    let config = AlignStageConfig::default();
    let query = PreparedQuery::new(&fixture.query, false, &config).unwrap();
    let control = SearchControl {
        deadline: None,
        stop: &stop,
    };
    // The two windows lie on two contigs, aligned on several threads; one thread keeps their order.
    let one_thread = rayon::ThreadPoolBuilder::new()
        .num_threads(1)
        .build()
        .unwrap();
    let result = one_thread.install(|| {
        align_packed_entry(
            &EntryRequest {
                packed: &packed,
                query: &query,
                located: &located,
                config: &config,
                rule: &rule("0.5"),
                workspace: &AlignStageWorkspace::default(),
                control,
            },
            None,
            None,
        )
    });
    assert!(matches!(
        result,
        Err(AlignStageError::Stopped(Stopped::Asked))
    ));
    // The first window was read; the second was not.
    assert_eq!(source.reads.load(Ordering::Relaxed), 1);
    assert!(source.size() > 0);
}

#[test]
fn bad_windows_rejected() {
    let fixture = fixture();
    let mut located = located(&fixture.shard, entry("s1"), &fixture.query, 300);
    let beyond = 0..1_000_000;
    located.alignment_windows[0].ranges = vec![beyond];
    let config = AlignStageConfig::default();
    let query = PreparedQuery::new(&fixture.query, false, &config).unwrap();
    let stop = AtomicBool::new(false);
    let control = SearchControl {
        deadline: None,
        stop: &stop,
    };
    let workspace = AlignStageWorkspace::default();
    let run = |config: &AlignStageConfig, workspace: &AlignStageWorkspace| {
        align_entry(
            &fixture.shard,
            &query,
            &located,
            config,
            &rule("0.5"),
            workspace,
            control,
        )
    };
    assert!(matches!(
        run(&config, &workspace),
        Err(AlignStageError::WindowOutsideContig { .. })
    ));
    let mut other = config;
    other.anchors.a = 17;
    assert!(matches!(
        run(&other, &workspace),
        Err(AlignStageError::InvalidConfig(_))
    ));
}

/// As the last resort, an entry is decided within its limits: of two copies of the query only
/// the fragment of the higher score fits, the entry is still confirmed, and it says what it kept.
#[test]
fn decided_within_limits() {
    let directory = tempfile::tempdir().unwrap();
    let query = random_bases(&mut rng(31), 2_000);
    let changed = with_substitutions(&mut rng(32), &query, 0.97);
    let flank = |seed| random_bases(&mut rng(seed), 1_500);
    let sequence = [flank(33), query.clone(), flank(34), changed, flank(35)].concat();
    let shard = build(
        directory.path(),
        &single_contig_entries(&[("e", &sequence)]),
    );
    let located = located(&shard, 0, &query, 300);
    let rule = rule("0.9");
    let run = |config: &AlignStageConfig| {
        let prepared = PreparedQuery::new(&query, false, config).unwrap();
        let workspace = AlignStageWorkspace::default();
        align_entry(
            &shard,
            &prepared,
            &located,
            config,
            &rule,
            &workspace,
            no_stop(),
        )
    };
    let default = run(&AlignStageConfig::default()).unwrap();
    assert!(default.decision.qualifies && default.limited.is_none());
    let all = fragments(&default);
    assert_eq!(all.len(), 2);
    let best = all
        .iter()
        .max_by_key(|fragment| fragment.alignment.score)
        .unwrap();
    // Room for the best fragment and half of another.
    let bytes = place::fragment_bytes(best);
    let config = AlignStageConfig {
        max_fragment_bytes: bytes + bytes / 2,
        ..AlignStageConfig::default()
    };
    assert!(matches!(
        run(&config),
        Err(AlignStageError::TooLarge { .. })
    ));
    let within = AlignStageConfig {
        keep_within_limits: true,
        ..config
    };
    let limited = run(&within).unwrap();
    assert!(limited.decision.qualifies);
    let kept = fragments(&limited);
    assert_eq!(kept.len(), 1);
    assert_eq!(kept[0].alignment, best.alignment);
    // The fragments kept stay within the limit.
    assert!(place::fragment_bytes(kept[0]) <= within.max_fragment_bytes);
    // Of all fragments found, also those the mosaic does not use, some were left out.
    let note = limited.limited.unwrap();
    assert!(note.kept > 0.0 && note.kept < 1.0, "{}", note.kept);
    assert_eq!(note.left_out_contigs, 0);
    assert!(note.limit.contains("the fragments of one entry need"));
    // A contig that passes another limit is left out, and the entry is still decided.
    let tight = AlignStageConfig {
        max_window_bases: 10,
        ..within
    };
    let left_out = run(&tight).unwrap();
    assert!(!left_out.decision.qualifies);
    let note = left_out.limited.unwrap();
    assert_eq!((note.left_out_contigs, note.kept), (1, 1.0));
    assert!(note.limit.contains("the alignment windows of one contig"));
}

/// The lists of contigs kept from a try that passed a limit are moved into the next try, so each
/// fragment is charged the bytes it holds when aligned fresh, and near the fragment limit of the
/// entry the next try decides as a fresh one.
#[test]
fn kept_lists_charged_same() {
    let directory = tempfile::tempdir().unwrap();
    let query = random_bases(&mut rng(0x6e7), 75_000);
    let flanked = |seed: u64, piece: &[u8]| {
        let flank = |at: u64| random_bases(&mut rng(seed + at), 2_000);
        [flank(0), piece.to_vec(), flank(1)].concat()
    };
    let contigs = vec![
        ("c0".to_string(), flanked(10, &query[..3_000])),
        ("c1".to_string(), flanked(20, &query[3_000..])),
    ];
    let shard = build(directory.path(), &[("two".to_string(), contigs)]);
    let located = located(&shard, 0, &query, 300);
    let packed = shard.packed(0).unwrap();
    let defaults = AlignStageConfig::default();
    let prepared = PreparedQuery::new(&query, false, &defaults).unwrap();
    let (rule, workspace) = (rule("0.9"), AlignStageWorkspace::default());
    let charge = |list: &[Fragment]| list.iter().map(place::fragment_bytes).sum::<usize>();
    let fresh = |located: &LocatedEntry, config: &AlignStageConfig| {
        entry_fragments(&EntryRequest {
            packed: &packed,
            query: &prepared,
            located,
            config,
            rule: &rule,
            workspace: &workspace,
            control: no_stop(),
        })
    };
    // The windows of the second contig pass a window limit of 64 KiB, those of the first not.
    let narrow = |fragments| AlignStageConfig {
        max_window_bases: 64 << 10,
        max_fragment_bytes: fragments,
        ..defaults
    };
    let first_try = |config: &AlignStageConfig, kept: &mut KeptContigs| {
        let tried = align_packed_entry(
            &EntryRequest {
                packed: &packed,
                query: &prepared,
                located: &located,
                config,
                rule: &rule,
                workspace: &workspace,
                control: no_stop(),
            },
            Some(kept),
            None,
        );
        let passed = tried.err().and_then(|error| error.passed_limit());
        assert!(matches!(passed, Some((Limit::WindowBases, _))));
    };
    let mut kept = KeptContigs::new();
    first_try(&narrow(defaults.max_fragment_bytes), &mut kept);
    let first_contig = LocatedEntry {
        alignment_windows: located.alignment_windows[..1].to_vec(),
        ..located.clone()
    };
    let (alone, _, _) = fresh(&first_contig, &defaults).unwrap();
    let list = &kept[0].as_ref().unwrap().0;
    assert!(kept[1].is_none() && !alone.is_empty());
    assert_eq!((list, charge(list)), (&alone, charge(&alone)));
    let (all, _, _) = fresh(&located, &defaults).unwrap();
    let total = charge(&all);
    for limit in [total - 1, total] {
        let config = AlignStageConfig {
            max_fragment_bytes: limit,
            ..defaults
        };
        let mut kept = KeptContigs::new();
        first_try(&narrow(limit), &mut kept);
        let again = align_packed_entry(
            &EntryRequest {
                packed: &packed,
                query: &prepared,
                located: &located,
                config: &config,
                rule: &rule,
                workspace: &workspace,
                control: no_stop(),
            },
            Some(&mut kept),
            None,
        );
        let fresh = fresh(&located, &config);
        assert_eq!(again.is_ok(), fresh.is_ok(), "{limit} of {total}");
        assert_eq!(again.is_ok(), limit == total);
    }
}
