//! End-to-end tests of the screen on small generated entries and assemblies.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::*;
use crate::align::{Strand, format_cigar};
use crate::decide::{Fragment, QueryCoverage};
use crate::index::{EntryInput, Shard, build_shard};
use crate::seeds::{SeedScheme, reverse_complement};
use crate::test_support::{build_options, no_stop, random_bases, rng, with_substitutions};
use std::path::Path;

#[test]
fn low_complexity_walks_off_by_default() {
    assert!(!ScreenConfig::default().low_complexity_walks);
}

/// An index with one entry per item, each a list of contigs.
pub(super) fn index_of(directory: &Path, entries: &[(&str, &[&[u8]])]) -> Shard {
    index_with(
        directory,
        entries,
        build_options(directory, 2).parameters.scheme,
    )
}

/// As `index_of`, with the seeds of `scheme`.
fn index_with(directory: &Path, entries: &[(&str, &[&[u8]])], scheme: SeedScheme) -> Shard {
    let inputs: Vec<EntryInput> = entries
        .iter()
        .map(|(name, contigs)| {
            let path = directory.join(format!("{name}.fa"));
            let mut text = Vec::new();
            for (index, contig) in contigs.iter().enumerate() {
                text.extend(format!(">c{index}\n").bytes());
                text.extend_from_slice(contig);
                text.push(b'\n');
            }
            std::fs::write(&path, text).unwrap();
            EntryInput {
                name: (*name).into(),
                path,
            }
        })
        .collect();
    let mut options = build_options(directory, 2);
    options.parameters.scheme = scheme;
    let output = directory.join("index.jam");
    build_shard(&inputs, &output, &options).unwrap();
    Shard::open(&output).unwrap()
}

pub(super) fn plasmids(directory: &Path, plasmids: &[(&str, &[u8])]) -> Shard {
    let entries: Vec<(&str, Vec<&[u8]>)> = plasmids
        .iter()
        .map(|&(name, sequence)| (name, vec![sequence]))
        .collect();
    let entries: Vec<(&str, &[&[u8]])> = entries
        .iter()
        .map(|(name, contigs)| (*name, contigs.as_slice()))
        .collect();
    index_of(directory, &entries)
}

/// Whether the seeder of the test shards selects the k-mer at `at` of `sequence`.
fn planted_seed(sequence: &[u8], at: usize) -> bool {
    let seeder = crate::seeds::Seeder::new(crate::test_support::parameters().scheme).unwrap();
    let mut found = false;
    seeder.seeds(sequence, |seed| found |= seed.position == at as u64);
    found
}

pub(super) fn write_assembly(directory: &Path, contigs: &[(&str, Vec<u8>)]) -> std::path::PathBuf {
    let mut fasta = Vec::new();
    for (name, sequence) in contigs {
        fasta.extend(format!(">{name} extra words\n").bytes());
        fasta.extend(sequence);
        fasta.push(b'\n');
    }
    let path = directory.join("assembly.fa");
    std::fs::write(&path, fasta).unwrap();
    path
}

pub(super) fn screen_path(
    shard: &Shard,
    path: &Path,
    config: &ScreenConfig,
) -> (Vec<ScreenEntry>, AssemblySummary) {
    let control = no_stop();
    let screener = Screener::new(shard, config.clone()).unwrap();
    let mut reported = Vec::new();
    let summary = screener
        .screen_assembly(path, "assembly", control, &mut |report| {
            reported.push(report);
            Ok(())
        })
        .unwrap();
    (reported, summary)
}

pub(super) fn screen(
    shard: &Shard,
    directory: &Path,
    contigs: &[(&str, Vec<u8>)],
    config: &ScreenConfig,
) -> (Vec<ScreenEntry>, AssemblySummary) {
    let path = write_assembly(directory, contigs);
    screen_path(shard, &path, config)
}

fn close_lineage() -> ScreenConfig {
    ScreenConfig::new(DecisionRule {
        min_identity: 0.99,
        min_fragment_identity: 0.0,
        min_query_coverage: "0.8".parse().unwrap(),
        min_contig_coverage: 0.9,
        min_contig_identity: 0.99,
        ..DecisionRule::default()
    })
}

fn names(reported: &[ScreenEntry]) -> Vec<String> {
    reported.iter().map(|report| report.entry.clone()).collect()
}

/// The primary fragments of a reported entry: entry interval, assembly contig name, contig
/// interval, strand and CIGAR, sorted.
fn placed(report: &ScreenEntry) -> Vec<(u64, u64, String, u64, u64, Strand, String)> {
    let mut placed: Vec<_> = report
        .primary
        .iter()
        .map(|selected| &selected.fragment)
        .map(|fragment: &Fragment| {
            let alignment = &fragment.alignment;
            alignment.validate().unwrap();
            let contig = report
                .contigs
                .iter()
                .find(|contig| contig.id == fragment.contig_index)
                .unwrap();
            (
                alignment.query_interval.start,
                alignment.query_interval.end,
                contig.name.clone(),
                alignment.contig_interval.start,
                alignment.contig_interval.end,
                alignment.strand,
                format_cigar(&alignment.runs),
            )
        })
        .collect();
    placed.sort();
    placed
}

#[test]
fn planted_plasmid_found() {
    let directory = tempfile::tempdir().unwrap();
    let plasmid = random_bases(&mut rng(1), 6_000);
    let other = random_bases(&mut rng(2), 6_000);
    let shard = plasmids(
        directory.path(),
        &[("plasmid", &plasmid), ("other", &other)],
    );
    // The copy in the assembly lacks plasmid bases 3,000 to 3,002 (bases only in the entry, `I`)
    // and holds two extra bases after plasmid base 4,500 (bases only in the contig, `D`), and
    // sits between 2,000 bases of something else on each side.
    let copy = [
        &plasmid[..3_000],
        &plasmid[3_003..4_500],
        b"GT",
        &plasmid[4_500..],
    ]
    .concat();
    let contig = [
        &random_bases(&mut rng(3), 2_000)[..],
        &copy,
        &random_bases(&mut rng(4), 2_000),
    ]
    .concat();
    let contigs = [
        ("chromosome", contig),
        ("unrelated", random_bases(&mut rng(5), 5_000)),
    ];
    let (reported, summary) = screen(&shard, directory.path(), &contigs, &ScreenConfig::default());
    assert_eq!(names(&reported), ["plasmid"]);
    let report = &reported[0];
    assert_eq!((report.entry_length, report.covered_bases), (6_000, 5_997));
    assert_eq!(
        (report.insertions, report.deletions, report.substitutions),
        (3, 2, 0)
    );
    assert_eq!(report.identity, 5_997.0 / 6_002.0);
    assert_eq!(placed(report).len(), 1);
    let (start, end, name, contig_start, contig_end, strand, cigar) = &placed(report)[0];
    assert_eq!((*start, *end, name.as_str()), (0, 6_000, "chromosome"));
    assert_eq!((*contig_start, *contig_end), (2_000, 2_000 + 5_999));
    assert_eq!(*strand, Strand::Forward);
    // The gap that a base of the run of `T` and `G` may fall into shifts the CIGAR a little.
    assert!(
        cigar.starts_with("3000=3I") && cigar.contains("2D"),
        "{cigar}"
    );
    assert_eq!(report.contigs.len(), 1);
    let found = &report.contigs[0];
    assert_eq!((found.id, found.length, found.aligned), (0, 9_999, 5_999));
    assert_eq!(
        (found.score, found.best_score, found.entries),
        (found.score, found.score, 1)
    );
    assert_eq!(
        (
            summary.contigs,
            summary.reported_entries,
            summary.reported_contigs
        ),
        (2, 1, 1)
    );
}

/// Indexes of k 21 with w 8, 10 and 20 (k > w, no gate) and with w 30 (gated main tier) report the
/// planted plasmid with the same placement.
#[test]
fn windows_same_report() {
    let plasmid = random_bases(&mut rng(1), 6_000);
    let other = random_bases(&mut rng(2), 6_000);
    let copy = with_substitutions(&mut rng(6), &plasmid, 0.995);
    let contig = [&random_bases(&mut rng(3), 2_000)[..], &copy].concat();
    let contigs = [("chromosome", contig)];
    let report = |w| {
        let directory = tempfile::tempdir().unwrap();
        let scheme = SeedScheme::for_window(21, w);
        let entries: [(&str, &[&[u8]]); 2] = [("plasmid", &[&plasmid]), ("other", &[&other])];
        let shard = index_with(directory.path(), &entries, scheme);
        let config = ScreenConfig::default();
        let (reported, _) = screen(&shard, directory.path(), &contigs, &config);
        assert_eq!(names(&reported), ["plasmid"], "w {w}");
        placed(&reported[0])
    };
    let expected = report(8);
    assert_eq!(report(10), expected);
    assert_eq!(report(20), expected);
    assert_eq!(report(30), expected);
}

/// An index of the smallest k keeps an exact match under full identity and coverage.
#[test]
fn smallest_seeds_exact() {
    let plasmid = random_bases(&mut rng(19), 10_000);
    let directory = tempfile::tempdir().unwrap();
    let scheme = SeedScheme {
        min_entropy: 0.0,
        ..SeedScheme::for_window(9, 10)
    };
    let shard = index_with(directory.path(), &[("plasmid", &[&plasmid])], scheme);
    let config = ScreenConfig::new(DecisionRule {
        min_identity: 1.0,
        min_fragment_identity: 0.0,
        min_query_coverage: "1.0".parse().unwrap(),
        min_contig_coverage: 1.0,
        min_contig_identity: 1.0,
        ..DecisionRule::default()
    });
    let (reported, _) = screen(
        &shard,
        directory.path(),
        &[("c1", plasmid.clone())],
        &config,
    );
    assert_eq!(names(&reported), ["plasmid"]);
}

/// An entry that passes a limit of stage 3 is aligned again with the limit raised, and reported
/// as with the default limits; without room in the memory budget, it is aligned within its
/// limits, and the summary of the assembly counts it.
#[test]
fn limited_entry_aligned_again() {
    let directory = tempfile::tempdir().unwrap();
    let plasmid = random_bases(&mut rng(1), 6_000);
    let shard = plasmids(directory.path(), &[("plasmid", &plasmid)]);
    let flanks = (
        random_bases(&mut rng(3), 2_000),
        random_bases(&mut rng(4), 2_000),
    );
    let contigs = [("chromosome", [&flanks.0[..], &plasmid, &flanks.1].concat())];
    let json = |reported: &[ScreenEntry]| serde_json::to_string(reported).unwrap();
    let (expected, _) = screen(&shard, directory.path(), &contigs, &ScreenConfig::default());
    let mut limited = ScreenConfig::default();
    limited.align.max_fragment_bytes = 1;
    // Room to raise it on the threads of any machine.
    limited.align.memory_budget = 1 << 40;
    let (reported, _) = screen(&shard, directory.path(), &contigs, &limited);
    assert_eq!(names(&reported), ["plasmid"]);
    assert_eq!(json(&reported), json(&expected));
    let (_, summary) = screen(&shard, directory.path(), &contigs, &limited);
    assert_eq!(summary.limited_entries, 0);
    limited.align.memory_budget = 0;
    let (reported, summary) = screen(&shard, directory.path(), &contigs, &limited);
    assert!(reported.is_empty());
    assert_eq!(summary.limited_entries, 1);
    let line = serde_json::to_string(&summary).unwrap();
    assert!(line.contains("\"limited_entries\":1"), "{line}");
}

#[test]
fn both_strands_placed() {
    let directory = tempfile::tempdir().unwrap();
    let first = random_bases(&mut rng(5), 3_000);
    let second = random_bases(&mut rng(6), 3_000);
    let shard = plasmids(directory.path(), &[("first", &first), ("second", &second)]);
    let contigs = [
        ("forward", first[200..1_800].to_vec()),
        ("unrelated", random_bases(&mut rng(7), 2_000)),
        ("reverse", reverse_complement(&first[1_900..2_900])),
        // A third of the second entry: below the query coverage asked for.
        ("partial", second[..1_000].to_vec()),
    ];
    for batch_bases in [500_000, 2_500] {
        let config = ScreenConfig {
            batch_bases,
            ..ScreenConfig::default()
        };
        let (reported, _) = screen(&shard, directory.path(), &contigs, &config);
        assert_eq!(names(&reported), ["first"], "batch {batch_bases}");
        let report = &reported[0];
        assert_eq!(report.entry_length, 3_000);
        let placed = placed(report);
        assert_eq!(
            placed,
            [
                (
                    200,
                    1_800,
                    "forward".into(),
                    0,
                    1_600,
                    Strand::Forward,
                    "1600=".into()
                ),
                (
                    1_900,
                    2_900,
                    "reverse".into(),
                    0,
                    1_000,
                    Strand::Reverse,
                    "1000=".into()
                ),
            ],
            "batch {batch_bases}"
        );
        assert_eq!(report.covered_bases, 2_600);
    }
}

/// A fast screen keeps an entry only when one contig alone shares the seeds it needs: a plasmid
/// split over three contigs is reported by the exact screen alone, a whole copy by both alike.
#[test]
fn fast_one_contig() {
    let directory = tempfile::tempdir().unwrap();
    let plasmid = random_bases(&mut rng(31), 6_000);
    let shard = plasmids(directory.path(), &[("plasmid", &plasmid)]);
    let split = [
        ("one", plasmid[..2_100].to_vec()),
        ("two", plasmid[2_200..4_200].to_vec()),
        ("three", plasmid[4_300..].to_vec()),
    ];
    let (exact, fast) = (close_lineage(), close_lineage().fast());
    assert_eq!(
        names(&screen(&shard, directory.path(), &split, &exact).0),
        ["plasmid"]
    );
    let (reported, summary) = screen(&shard, directory.path(), &split, &fast);
    assert!(reported.is_empty());
    assert_eq!(summary.surveyed_entries, 0);
    let whole = [("whole", plasmid.clone())];
    let expected = screen(&shard, directory.path(), &whole, &exact).0;
    let found = screen(&shard, directory.path(), &whole, &fast).0;
    assert_eq!(names(&expected), ["plasmid"]);
    assert_eq!(names(&found), ["plasmid"]);
    assert_eq!(placed(&found[0]), placed(&expected[0]));
}

#[test]
fn split_plasmid_counts() {
    let directory = tempfile::tempdir().unwrap();
    let plasmid = random_bases(&mut rng(31), 6_000);
    let shard = plasmids(directory.path(), &[("plasmid", &plasmid)]);
    let contigs = [
        ("one", plasmid[..2_100].to_vec()),
        ("two", plasmid[2_200..4_200].to_vec()),
        ("three", plasmid[4_300..].to_vec()),
    ];
    let (reported, _) = screen(&shard, directory.path(), &contigs, &close_lineage());
    assert_eq!(reported.len(), 1);
    assert_eq!(reported[0].contigs.len(), 3);
    assert_eq!(reported[0].covered_bases, 5_800);
    // One of the three and a contig from another place cover less than asked for.
    let few = [
        contigs[0].clone(),
        ("odd", random_bases(&mut rng(32), 2_000)),
    ];
    assert!(
        screen(&shard, directory.path(), &few, &close_lineage())
            .0
            .is_empty()
    );
}

#[test]
fn spacer_blocks_joins() {
    let directory = tempfile::tempdir().unwrap();
    let plasmid = random_bases(&mut rng(15), 3_000);
    let shard = plasmids(directory.path(), &[("plasmid", &plasmid)]);
    // The two contigs continue each other on the plasmid, so an alignment of the batch could run
    // through the spacer.
    let contigs = [
        ("left", plasmid[..1_500].to_vec()),
        ("right", plasmid[1_500..].to_vec()),
    ];
    let (reported, _) = screen(&shard, directory.path(), &contigs, &ScreenConfig::default());
    assert_eq!(reported.len(), 1);
    assert_eq!(
        placed(&reported[0]),
        [
            (
                0,
                1_500,
                "left".into(),
                0,
                1_500,
                Strand::Forward,
                "1500=".into()
            ),
            (
                1_500,
                3_000,
                "right".into(),
                0,
                1_500,
                Strand::Forward,
                "1500=".into()
            ),
        ]
    );
    assert_eq!(reported[0].identity, 1.0);
}

#[test]
fn batch_border_whole() {
    let directory = tempfile::tempdir().unwrap();
    let plasmid = random_bases(&mut rng(81), 4_000);
    let shard = plasmids(directory.path(), &[("plasmid", &plasmid)]);
    // A contig longer than a batch goes in pieces; the plasmid sits over the cut at 5,000.
    let long = [
        &random_bases(&mut rng(82), 3_000)[..],
        &plasmid,
        &random_bases(&mut rng(83), 5_000),
    ]
    .concat();
    // A contig of its own right after it starts the next batch.
    let contigs = [("long", long), ("next", plasmid[..2_000].to_vec())];
    let config = ScreenConfig {
        batch_bases: 5_000,
        ..ScreenConfig::default()
    };
    let (reported, summary) = screen(&shard, directory.path(), &contigs, &config);
    assert!(summary.batches >= 3, "{summary:?}");
    assert_eq!(reported.len(), 1);
    // The pieces overlap by 1,250 bases; each keeps its part up to the middle of the overlap.
    let report = &reported[0];
    let long = report.contigs.iter().find(|c| c.name == "long").unwrap().id;
    let fragments =
        (report.primary.iter().map(|selected| &selected.fragment)).chain(&report.alternatives);
    let mut on_long: Vec<(u64, u64, u64)> = fragments
        .filter(|fragment| fragment.contig_index == long)
        .map(|fragment| {
            let alignment = &fragment.alignment;
            let entry = alignment.query_interval;
            (entry.start, entry.end, alignment.contig_interval.start)
        })
        .collect();
    on_long.sort_unstable();
    assert_eq!(on_long, [(0, 1_375, 3_000), (1_375, 4_000, 4_375)]);
    assert_eq!(report.covered_bases, 4_000);
}

#[test]
fn entry_contigs_separate() {
    let directory = tempfile::tempdir().unwrap();
    let (first, second) = (
        random_bases(&mut rng(91), 3_000),
        random_bases(&mut rng(92), 2_000),
    );
    let shard = index_of(directory.path(), &[("pair", &[&first, &second])]);
    let contigs = [("copy", second.clone())];
    let (reported, _) = screen(&shard, directory.path(), &contigs, &ScreenConfig::default());
    assert_eq!(names(&reported), ["pair/c1"]);
    assert_eq!(
        (reported[0].entry_length, reported[0].covered_bases),
        (2_000, 2_000)
    );
}

#[test]
fn sliver_not_aligned() {
    let directory = tempfile::tempdir().unwrap();
    let first = random_bases(&mut rng(5), 3_000);
    let second = random_bases(&mut rng(6), 3_000);
    let shard = plasmids(directory.path(), &[("first", &first), ("second", &second)]);
    let contigs = [
        ("most", first[..2_500].to_vec()),
        ("sliver", second[..300].to_vec()),
    ];
    let (reported, summary) = screen(&shard, directory.path(), &contigs, &close_lineage());
    assert_eq!(names(&reported), ["first"]);
    assert_eq!(summary.surveyed_entries, 1);
}

#[test]
fn distant_relative_skipped() {
    let directory = tempfile::tempdir().unwrap();
    let plasmid = random_bases(&mut rng(11), 6_000);
    let relative = with_substitutions(&mut rng(12), &plasmid, 0.96);
    let shard = plasmids(
        directory.path(),
        &[("plasmid", &plasmid), ("relative", &relative)],
    );
    let contigs = [("contig", plasmid.clone())];
    let (reported, summary) = screen(&shard, directory.path(), &contigs, &ScreenConfig::default());
    assert_eq!(reported.len(), 2);
    assert_eq!(summary.surveyed_entries, 2);
    // At 0.99 the seeds that it shares are too few for it to be aligned at all.
    let (reported, summary) = screen(&shard, directory.path(), &contigs, &close_lineage());
    assert_eq!(names(&reported), ["plasmid"]);
    assert_eq!(summary.surveyed_entries, 1);
}

#[test]
fn margin_picks_closest() {
    let directory = tempfile::tempdir().unwrap();
    let plasmid = random_bases(&mut rng(21), 6_000);
    let cousin = with_substitutions(&mut rng(22), &plasmid, 0.996);
    let shard = plasmids(
        directory.path(),
        &[("plasmid", &plasmid), ("cousin", &cousin)],
    );
    let contigs = [("contig", plasmid.clone())];
    let both = close_lineage();
    let reported = screen(&shard, directory.path(), &contigs, &both).0;
    assert_eq!(names(&reported), ["plasmid", "cousin"]);
    let (plasmid, cousin) = (&reported[0].contigs[0], &reported[1].contigs[0]);
    assert_eq!(plasmid.score, plasmid.best_score);
    assert_eq!(cousin.best_score, plasmid.score);
    assert!(
        cousin.score < plasmid.score - 0.001,
        "{cousin:?} {plasmid:?}"
    );
    assert!(plasmid.identity > cousin.identity);
    assert_eq!((plasmid.entries, cousin.entries), (2, 2));
    let margin = ScreenConfig {
        closest_margin: Some(0.001),
        ..close_lineage()
    };
    let reported = screen(&shard, directory.path(), &contigs, &margin).0;
    assert_eq!(names(&reported), ["plasmid"]);
    assert_eq!(reported[0].contigs[0].entries, 1);
    let wide = ScreenConfig {
        closest_margin: Some(0.05),
        ..close_lineage()
    };
    let reported = screen(&shard, directory.path(), &contigs, &wide).0;
    assert_eq!(names(&reported), ["plasmid", "cousin"]);
}

#[test]
fn multimer_keeps_plasmid() {
    let directory = tempfile::tempdir().unwrap();
    let plasmid = random_bases(&mut rng(51), 3_000);
    let double = [&plasmid[..], &plasmid[..]].concat();
    let shard = plasmids(
        directory.path(),
        &[("single", &plasmid), ("double", &double)],
    );
    let contigs = [("contig", plasmid.clone())];
    let config = ScreenConfig {
        closest_margin: Some(0.001),
        ..close_lineage()
    };
    let reported = screen(&shard, directory.path(), &contigs, &config).0;
    assert!(names(&reported).contains(&"single".to_string()));
}

#[test]
fn shared_genes_ignored() {
    let directory = tempfile::tempdir().unwrap();
    let plasmid = random_bases(&mut rng(41), 6_000);
    let shard = plasmids(directory.path(), &[("plasmid", &plasmid)]);
    // Four chromosome contigs of 20 kb, each with a different quarter of the plasmid in it.
    let contigs: Vec<(String, Vec<u8>)> = (0..4)
        .map(|quarter| {
            let gene = &plasmid[quarter * 1_500..(quarter + 1) * 1_500];
            let chromosome = random_bases(&mut rng(42 + quarter as u64), 20_000);
            (
                format!("chromosome{quarter}"),
                [&chromosome[..8_000], gene, &chromosome[8_000..]].concat(),
            )
        })
        .collect();
    let contigs: Vec<(&str, Vec<u8>)> = contigs
        .iter()
        .map(|(name, sequence)| (name.as_str(), sequence.clone()))
        .collect();
    let (reported, summary) = screen(&shard, directory.path(), &contigs, &close_lineage());
    assert!(reported.is_empty());
    assert_eq!(summary.surveyed_entries, 0);
    // The plasmid does come out when the contigs only have to cover it.
    let reported = screen(&shard, directory.path(), &contigs, &ScreenConfig::default()).0;
    assert_eq!(reported.len(), 1);
    assert_eq!(reported[0].contigs.len(), 4);
}

#[test]
fn contig_rule_limits() {
    let directory = tempfile::tempdir().unwrap();
    let plasmid = random_bases(&mut rng(5), 3_000);
    let shard = plasmids(directory.path(), &[("plasmid", &plasmid)]);
    let carrier = [&plasmid[2_000..], &random_bases(&mut rng(8), 9_000)[..]].concat();
    let contigs = [("pure", plasmid[..2_000].to_vec()), ("carrier", carrier)];
    let spans = |report: &ScreenEntry| -> Vec<(String, u64, u64)> {
        report
            .contigs
            .iter()
            .map(|c| (c.name.clone(), c.length, c.aligned))
            .collect()
    };
    let reported = screen(&shard, directory.path(), &contigs, &ScreenConfig::default()).0;
    assert_eq!(reported.len(), 1);
    assert_eq!(
        spans(&reported[0]),
        [
            ("pure".into(), 2_000, 2_000),
            ("carrier".into(), 10_000, 1_000)
        ]
    );
    let strict = ScreenConfig::new(DecisionRule {
        min_fragment_identity: 0.0,
        min_contig_coverage: 0.5,
        ..DecisionRule::default()
    });
    let reported = screen(&shard, directory.path(), &contigs, &strict).0;
    assert_eq!(reported.len(), 1);
    assert_eq!(spans(&reported[0]), [("pure".into(), 2_000, 2_000)]);
    let mut more = strict.clone();
    more.rule.min_query_coverage = QueryCoverage::Bases(2_700);
    assert!(
        screen(&shard, directory.path(), &contigs, &more)
            .0
            .is_empty()
    );
}

#[test]
fn matched_contigs_written() {
    use std::io::Read;
    let directory = tempfile::tempdir().unwrap();
    let plasmid = random_bases(&mut rng(61), 3_000);
    let shard = plasmids(directory.path(), &[("plasmid", &plasmid)]);
    let read = |path: &Path| {
        let mut text = String::new();
        flate2::read::MultiGzDecoder::new(std::fs::File::open(path).unwrap())
            .read_to_string(&mut text)
            .unwrap();
        text
    };
    let atlas = directory.path().join("atlas");
    let config = ScreenConfig {
        contig_dir: Some(atlas.clone()),
        survey_only: true,
        ..close_lineage()
    };
    let contigs = [
        ("copy", plasmid[200..2_800].to_vec()),
        ("other", random_bases(&mut rng(62), 2_000)),
    ];
    let (reported, summary) = screen(&shard, directory.path(), &contigs, &config);
    assert!(reported.is_empty());
    assert_eq!(summary.alignments, 0);
    assert_eq!((summary.matched_contigs, summary.matched_bases), (1, 2_600));
    let text = read(&atlas.join("assembly.gz"));
    assert!(text.starts_with(">copy extra words\n"), "{text}");
    assert!(!text.contains("other"));
    assert_eq!(
        text.lines().nth(1).unwrap().as_bytes(),
        &plasmid[200..2_800]
    );
    // Without survey only, the file holds the contigs of the reported.
    let hits_only = directory.path().join("reported");
    let config = ScreenConfig {
        contig_dir: Some(hits_only.clone()),
        survey_only: false,
        ..config
    };
    let (reported, summary) = screen(&shard, directory.path(), &contigs, &config);
    assert_eq!(reported.len(), 1);
    assert_eq!(
        (summary.reported_contigs, summary.reported_bases),
        (1, 2_600)
    );
    let text = read(&hits_only.join("assembly.gz"));
    assert!(text.starts_with(">copy extra words\n") && !text.contains("other"));
    // An assembly without a matching contig leaves no file.
    let empty = directory.path().join("empty");
    let config = ScreenConfig {
        contig_dir: Some(empty.clone()),
        ..config
    };
    let unrelated = [("other", random_bases(&mut rng(63), 2_000))];
    let (_, summary) = screen(&shard, directory.path(), &unrelated, &config);
    assert_eq!(summary.matched_contigs, 0);
    assert!(!empty.exists());
}

#[test]
fn assembly_files_read() {
    use std::io::Write;
    let directory = tempfile::tempdir().unwrap();
    let first = random_bases(&mut rng(5), 3_000);
    let shard = plasmids(directory.path(), &[("first", &first)]);
    let fasta = [
        b">gap\n".as_slice(),
        &[b'N'; 5_000],
        b"\n>c1 words\n",
        &first[200..1_800],
        b"\n>short\nACGT\n",
    ]
    .concat();
    let compressed = directory.path().join("assembly.fa.gz");
    let mut encoder = flate2::write::GzEncoder::new(
        std::fs::File::create(&compressed).unwrap(),
        flate2::Compression::fast(),
    );
    encoder.write_all(&fasta).unwrap();
    encoder.finish().unwrap();
    let (reported, summary) = screen_path(&shard, &compressed, &ScreenConfig::default());
    assert_eq!((summary.contigs, summary.skipped_contigs), (1, 2));
    assert_eq!(reported.len(), 1);
    assert_eq!(reported[0].contigs[0].name, "c1");
    let empty = directory.path().join("empty.fa");
    std::fs::write(&empty, b"").unwrap();
    let (reported, summary) = screen_path(&shard, &empty, &ScreenConfig::default());
    assert!(reported.is_empty());
    assert_eq!(summary.contigs, 0);
}

#[test]
fn records_plain_json() {
    let directory = tempfile::tempdir().unwrap();
    let plasmid = random_bases(&mut rng(71), 3_000);
    let shard = plasmids(directory.path(), &[("plasmid", &plasmid)]);
    let contigs = [("copy", reverse_complement(&plasmid))];
    let (reported, summary) = screen(&shard, directory.path(), &contigs, &ScreenConfig::default());
    let report = serde_json::to_value(&reported[0]).unwrap();
    assert_eq!(report["type"], "entry");
    assert_eq!(report["entry"], "plasmid");
    assert_eq!(report["contigs"][0]["name"], "copy");
    let fragment = &report["primary"][0]["fragment"];
    assert_eq!(fragment["contig_index"], 0);
    assert_eq!(fragment["alignment"]["cigar"], "3000=");
    assert_eq!(fragment["alignment"]["strand"], "reverse");
    let summary = serde_json::to_value(&summary).unwrap();
    assert_eq!(
        (summary["type"].clone(), summary["reported_entries"].clone()),
        ("assembly".into(), 1.into())
    );
}

/// Half of an entry lies across the cut of the first two pieces of a long contig (20 bases
/// before it, 480 after), and another entry lies whole in the overlap of the pieces. The
/// overlap keeps the first match whole, and the second is kept once.
#[test]
fn cut_matches_kept() {
    let directory = tempfile::tempdir().unwrap();
    let half = random_bases(&mut rng(0x19), 1_000);
    let whole = random_bases(&mut rng(0x20), 3_000);
    let shard = plasmids(directory.path(), &[("half", &half), ("whole", &whole)]);
    let mut contig = vec![b'N'; 1_000_000];
    contig[499_980..500_480].copy_from_slice(&half[..500]);
    contig[490_000..493_000].copy_from_slice(&whole);
    let config = ScreenConfig::default();
    let (reported, _) = screen(&shard, directory.path(), &[("long", contig)], &config);
    assert_eq!(names(&reported), ["half", "whole"]);
    let (half, whole) = (&reported[0], &reported[1]);
    assert_eq!(half.covered_bases, 500);
    assert_eq!(placed(half)[0].3..placed(half)[0].4, 499_980..500_480);
    assert_eq!((whole.covered_bases, whole.matches), (3_000, 3_000));
    assert_eq!(whole.primary.len() + whole.alternatives.len(), 1);
    assert_eq!(whole.contigs[0].aligned, 3_000);
}

#[test]
fn single_pass_retention_matches_streaming_fallback() {
    use std::io::Write;
    let directory = tempfile::tempdir().unwrap();
    let plasmid_a = random_bases(&mut rng(0x101), 4_000);
    let plasmid_b = random_bases(&mut rng(0x102), 3_500);
    let shard = plasmids(
        directory.path(),
        &[("plasmid_a", &plasmid_a), ("plasmid_b", &plasmid_b)],
    );
    let fasta = [
        b">c1\n".as_slice(),
        &random_bases(&mut rng(0x103), 1_000),
        &plasmid_a,
        b"\n>noise\n",
        &random_bases(&mut rng(0x104), 12_000),
        b"\n>c2\n",
        &reverse_complement(&plasmid_b),
        b"\n",
    ]
    .concat();
    let gz_path = directory.path().join("sample.fa.gz");
    let mut encoder = flate2::write::GzEncoder::new(
        std::fs::File::create(&gz_path).unwrap(),
        flate2::Compression::fast(),
    );
    encoder.write_all(&fasta).unwrap();
    encoder.finish().unwrap();

    let dir_retained = directory.path().join("contigs_retained");
    let dir_fallback = directory.path().join("contigs_fallback");
    let retained_cfg = ScreenConfig {
        batch_bases: 5_000,
        contig_dir: Some(dir_retained.clone()),
        retained_bytes: DEFAULT_RETAINED_BYTES,
        ..ScreenConfig::default()
    };
    let fallback_cfg = ScreenConfig {
        batch_bases: 5_000,
        contig_dir: Some(dir_fallback.clone()),
        retained_bytes: 0,
        ..ScreenConfig::default()
    };
    let (rep_retained, sum_retained) = screen_path(&shard, &gz_path, &retained_cfg);
    let (rep_fallback, sum_fallback) = screen_path(&shard, &gz_path, &fallback_cfg);
    assert_eq!(
        serde_json::to_string(&rep_retained).unwrap(),
        serde_json::to_string(&rep_fallback).unwrap()
    );
    assert_eq!(sum_retained.reported_entries, sum_fallback.reported_entries);
    assert_eq!(sum_retained.reported_contigs, sum_fallback.reported_contigs);
    assert_eq!(sum_retained.alignments, sum_fallback.alignments);
    assert_eq!(sum_retained.fragments, sum_fallback.fragments);
    // One pool thread takes the batches read again one group of one batch at a time.
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(1)
        .build()
        .unwrap();
    let single_cfg = ScreenConfig {
        contig_dir: None,
        ..fallback_cfg.clone()
    };
    let single = Screener::new(&shard, single_cfg).unwrap().with_pool(&pool);
    let mut rep_single = Vec::new();
    let sum_single = single
        .screen_assembly(&gz_path, "assembly", no_stop(), &mut |report| {
            rep_single.push(report);
            Ok(())
        })
        .unwrap();
    assert_eq!(
        serde_json::to_string(&rep_single).unwrap(),
        serde_json::to_string(&rep_fallback).unwrap()
    );
    assert_eq!(sum_single.fragments, sum_fallback.fragments);

    let read_gz = |path: &Path| {
        use std::io::Read;
        let mut s = String::new();
        flate2::read::MultiGzDecoder::new(std::fs::File::open(path).unwrap())
            .read_to_string(&mut s)
            .unwrap();
        s
    };
    let expected = read_gz(&dir_fallback.join("assembly.gz"));
    assert_eq!(read_gz(&dir_retained.join("assembly.gz")), expected);
    // Tight retention budget smaller than the full assembly still matches streaming fallback.
    let dir_tight = directory.path().join("contigs_tight");
    let tight_cfg = ScreenConfig {
        contig_dir: Some(dir_tight.clone()),
        retained_bytes: 16_000,
        ..retained_cfg
    };
    let (rep_tight, sum_tight) = screen_path(&shard, &gz_path, &tight_cfg);
    assert_eq!(
        serde_json::to_string(&rep_tight).unwrap(),
        serde_json::to_string(&rep_fallback).unwrap()
    );
    assert_eq!(sum_tight.reported_contigs, sum_fallback.reported_contigs);
    assert_eq!(read_gz(&dir_tight.join("assembly.gz")), expected);
}

#[test]
fn cancellation_stops_screen_early() {
    use std::sync::atomic::AtomicBool;
    let directory = tempfile::tempdir().unwrap();
    let plasmid = random_bases(&mut rng(0x201), 3_000);
    let shard = plasmids(directory.path(), &[("plasmid", &plasmid)]);
    let path = write_assembly(directory.path(), &[("c1", plasmid)]);
    let screener = Screener::new(&shard, ScreenConfig::default()).unwrap();
    let stop = AtomicBool::new(true);
    let control = crate::search::SearchControl {
        deadline: None,
        stop: &stop,
    };
    let result = screener.screen_assembly(&path, "assembly", control, &mut |_| Ok(()));
    assert!(matches!(result, Err(ScreenError::Stopped(_))), "{result:?}");
}

/// Exact lossless window deduplication across duplicate plasmids, shared cassettes at different
/// offsets (forward and reverse), and widened windows matches undeduplicated output bit-for-bit
/// while executing fewer stage-3 alignments.
#[test]
fn dedup_windows_matches_undeduplicated_bit_for_bit() {
    let directory = tempfile::tempdir().unwrap();
    let mut r = rng(0xded0);
    let exact_plasmid = random_bases(&mut r, 4_000);
    let cassette = random_bases(&mut r, 3_000);
    // Two longer plasmids carrying the exact same cassette at different offsets with distinct
    // flanks far enough away that initial flank-sized windows around the cassette match, plus a
    // third plasmid whose match triggers window widening (flank = 500 < cassette).
    let carrier_a = [
        &random_bases(&mut r, 5_000)[..],
        &cassette,
        &random_bases(&mut r, 5_000),
    ]
    .concat();
    let carrier_b = [
        &random_bases(&mut r, 8_000)[..],
        &cassette,
        &random_bases(&mut r, 4_000),
    ]
    .concat();
    let shard = plasmids(
        directory.path(),
        &[
            ("dup_1", &exact_plasmid),
            ("dup_2", &exact_plasmid),
            ("dup_3", &exact_plasmid),
            ("carrier_a", &carrier_a),
            ("carrier_b", &carrier_b),
        ],
    );
    let contigs = [
        ("fwd_plasmid", exact_plasmid.clone()),
        ("rev_cassette", reverse_complement(&cassette)),
    ];
    let dedup_cfg = ScreenConfig {
        flank: 600,
        dedup_windows: true,
        rule: DecisionRule {
            min_query_coverage: "0.2".parse().unwrap(),
            ..DecisionRule::default()
        },
        ..ScreenConfig::default()
    };
    let raw_cfg = ScreenConfig {
        dedup_windows: false,
        ..dedup_cfg.clone()
    };
    let (rep_dedup, sum_dedup) = screen(&shard, directory.path(), &contigs, &dedup_cfg);
    let (rep_raw, sum_raw) = screen(&shard, directory.path(), &contigs, &raw_cfg);
    assert_eq!(names(&rep_dedup), names(&rep_raw));
    assert_eq!(
        serde_json::to_string(&rep_dedup).unwrap(),
        serde_json::to_string(&rep_raw).unwrap()
    );
    assert!(
        sum_dedup.alignments < sum_raw.alignments,
        "expected dedup ({}) to run fewer alignments than raw ({})",
        sum_dedup.alignments,
        sum_raw.alignments
    );
}

#[test]
fn dedup_groups_cap_falls_back_to_singletons() {
    use super::dedup::{LocatedCandidate, build_dedup_plan_with_cap};
    use crate::search::{
        AlignStageConfig, ContigWindows, LocatedEntry, PreparedQuery, SearchControl,
    };
    use std::sync::atomic::AtomicBool;

    let directory = tempfile::tempdir().unwrap();
    let mut r = rng(0xded1);
    let seq_a = random_bases(&mut r, 2_000);
    let seq_b = random_bases(&mut r, 2_000);
    let shard = plasmids(
        directory.path(),
        &[
            ("a1", &seq_a),
            ("a2", &seq_a),
            ("b1", &seq_b),
            ("b2", &seq_b),
        ],
    );
    let candidates: Vec<LocatedCandidate> = (0..4)
        .map(|entry| LocatedCandidate {
            located: LocatedEntry {
                entry,
                coverage_bound: 2_000,
                containment_estimate: 1.0,
                alignment_windows: vec![ContigWindows {
                    contig: 0,
                    ranges: std::iter::once(0..2_000).collect(),
                }],
            },
            packed: shard.packed(entry).unwrap(),
        })
        .collect();
    let stop = AtomicBool::new(false);
    let control = SearchControl {
        deadline: None,
        stop: &stop,
    };
    let align_cfg = AlignStageConfig::default();
    // Batch query hits both `seq_a` and `seq_b` so neither is empty.
    let batch_bases = [seq_a.as_slice(), &[b'N'; 64], seq_b.as_slice()].concat();
    let query = PreparedQuery::new_for_walks(&batch_bases, false, &align_cfg, false).unwrap();

    // Uncapped groups both duplicate pairs (2 groups, each with 1 representative + 1 follower).
    let grouped = build_dedup_plan_with_cap(
        &candidates,
        &query,
        &align_cfg,
        false,
        true,
        16_384,
        control,
    )
    .unwrap();
    assert_eq!(grouped.groups.len(), 2);
    assert_eq!(grouped.groups[0].followers.len(), 1);
    assert_eq!(grouped.groups[1].followers.len(), 1);
    assert!(grouped.direct_candidates.iter().all(|&d| !d));

    // Cap allowing only one 2 kb representative keeps the first pair deduplicated and falls back
    // to direct singleton execution for the second pair without losing any candidate.
    let capped =
        build_dedup_plan_with_cap(&candidates, &query, &align_cfg, false, true, 2_000, control)
            .unwrap();
    assert_eq!(capped.groups.len(), 1);
    assert_eq!(capped.groups[0].followers.len(), 1);
    assert_eq!(capped.direct_candidates, vec![false, false, true, true]);
}

/// Shared cassettes embedded in plasmids of very different lengths (10 kb vs 50 kb) with
/// completely distinct silent outer flanks deduplicate via flank-isolated core projection in both
/// small batches (unconditional static margin) and large batches (post-alignment tight margin),
/// matching undeduplicated output bit-for-bit with strictly fewer alignments.
#[test]
fn dedup_shared_cassette_different_plasmid_lengths() {
    let directory = tempfile::tempdir().unwrap();
    let mut r = rng(0xca55_0001);
    // 10 kb shared cassette with a 1.5 kb hit in the center (4.25 kb identical flank on each side
    // inside the cassette for small batches), plus a 24 kb shared cassette for large batches where
    // `core_margin = 9_296` trims inside the shared backbone even with a 25 kb batch query.
    let small_cassette = random_bases(&mut r, 10_000);
    let small_hit = small_cassette[4_250..5_750].to_vec();

    // Plasmid A (10 kb = just the cassette) vs Plasmid B (50 kb with 20 kb distinct flanks on
    // each side; placed at an offset congruent mod stride = 4).
    let small_10k = small_cassette.clone();
    let small_50k = [
        random_bases(&mut r, 20_000),
        small_cassette.clone(),
        random_bases(&mut r, 20_000),
    ]
    .concat();
    let small_35k = [
        random_bases(&mut r, 12_000),
        small_cassette,
        random_bases(&mut r, 13_000),
    ]
    .concat();

    let shard_small = plasmids(
        directory.path(),
        &[
            ("p10k", &small_10k),
            ("p50k", &small_50k),
            ("p35k", &small_35k),
        ],
    );
    let base_cfg = ScreenConfig {
        flank: 8_192,
        dedup_windows: true,
        rule: DecisionRule {
            min_query_coverage: QueryCoverage::Bases(1_000),
            ..DecisionRule::default()
        },
        ..ScreenConfig::default()
    };
    let raw_cfg = ScreenConfig {
        dedup_windows: false,
        ..base_cfg.clone()
    };

    // Forward hit AND reverse-complement hit on the 10 kb vs 50 kb vs 35 kb plasmids.
    for (label, contig) in [
        ("fwd_hit", small_hit.clone()),
        ("rev_hit", reverse_complement(&small_hit)),
    ] {
        let contigs = [(label, contig)];
        let (rep_dedup, sum_dedup) = screen(&shard_small, directory.path(), &contigs, &base_cfg);
        let (rep_raw, sum_raw) = screen(&shard_small, directory.path(), &contigs, &raw_cfg);
        assert_eq!(rep_dedup.len(), 3, "{label}");
        assert_eq!(
            serde_json::to_string(&rep_dedup).unwrap(),
            serde_json::to_string(&rep_raw).unwrap(),
            "small-batch shared cassette mismatch for {label}"
        );
        // All 3 differently-sized plasmids (10 kb, 35 kb, 50 kb) must collapse to 1 alignment.
        assert_eq!(
            (sum_dedup.alignments, sum_raw.alignments),
            (1, 3),
            "{label}: expected 10k/35k/50k plasmids to share one core alignment"
        );
    }

    // Large-batch case (`query_len > 22_000 > core_margin = 3_152`): tests a 10 kb plasmid AND
    // three 48-60 kb plasmids sharing the same 8 kb cassette with distinct outer flanks, verifying
    // Check 4B (post-alignment single-chain tight margin) collapses all 4 to 1 alignment!
    let big_dir = tempfile::tempdir().unwrap();
    let big_cassette = random_bases(&mut r, 8_400);
    let big_hit = big_cassette[3_400..5_000].to_vec();
    let filler_plasmid = random_bases(&mut r, 20_000);
    let big_10k = [
        random_bases(&mut r, 800),
        big_cassette.clone(),
        random_bases(&mut r, 800),
    ]
    .concat();
    let big_p1 = [
        random_bases(&mut r, 12_000),
        big_cassette.clone(),
        random_bases(&mut r, 12_000),
    ]
    .concat();
    let big_p2 = [
        random_bases(&mut r, 20_000),
        big_cassette.clone(),
        random_bases(&mut r, 21_600),
    ]
    .concat();
    let big_p3 = [
        random_bases(&mut r, 16_000),
        big_cassette,
        random_bases(&mut r, 20_000),
    ]
    .concat();
    let shard_big = plasmids(
        big_dir.path(),
        &[
            ("big_10k", &big_10k),
            ("big_p1", &big_p1),
            ("big_p2", &big_p2),
            ("big_p3", &big_p3),
            ("filler", &filler_plasmid),
        ],
    );
    // Include `filler_plasmid` (20 kb) in the batch so `kept_subset` batch length is > 21 kb
    // (> core_margin = 3_152), ensuring Check 4B (post-alignment tight margin) is exercised.
    let big_contigs = [("filler_c", filler_plasmid), ("shared_hit", big_hit)];
    let (rep_dedup, sum_dedup) = screen(&shard_big, big_dir.path(), &big_contigs, &base_cfg);
    let (rep_raw, sum_raw) = screen(&shard_big, big_dir.path(), &big_contigs, &raw_cfg);
    assert_eq!(rep_dedup.len(), 5);
    assert_eq!(
        serde_json::to_string(&rep_dedup).unwrap(),
        serde_json::to_string(&rep_raw).unwrap(),
        "large-batch post-alignment shared cassette mismatch"
    );
    // 1 alignment for `filler` + 1 shared alignment for `big_10k`/`big_p1`/`big_p2`/`big_p3` = 2 vs 5.
    assert_eq!(
        (sum_dedup.alignments, sum_raw.alignments),
        (2, 5),
        "large batch: expected 10 kb + 50 kb shared-cassette plasmids to collapse to 1 core alignment"
    );
}

/// Two plasmids sharing an identical cassette MUST NOT merge when one of them ALSO has a second
/// matching hit in its flank.
#[test]
fn dedup_flank_second_hit_never_merges() {
    let directory = tempfile::tempdir().unwrap();
    let mut r = rng(0xca55_0002);
    let cassette = random_bases(&mut r, 10_000);
    let hit_main = cassette[4_200..5_800].to_vec();
    let hit_extra = random_bases(&mut r, 1_200);

    let p_clean = [
        random_bases(&mut r, 12_000),
        cassette.clone(),
        random_bases(&mut r, 12_000),
    ]
    .concat();
    let p_with_extra_in_flank = [
        random_bases(&mut r, 9_000),
        hit_extra.clone(),
        random_bases(&mut r, 1_800),
        cassette,
        random_bases(&mut r, 12_000),
    ]
    .concat();
    let shard = plasmids(
        directory.path(),
        &[("clean", &p_clean), ("with_extra", &p_with_extra_in_flank)],
    );
    let contigs = [("main_c", hit_main), ("extra_c", hit_extra)];
    let dedup_cfg = ScreenConfig {
        flank: 8_192,
        dedup_windows: true,
        rule: DecisionRule {
            min_query_coverage: QueryCoverage::Bases(1_000),
            ..DecisionRule::default()
        },
        ..ScreenConfig::default()
    };
    let raw_cfg = ScreenConfig {
        dedup_windows: false,
        ..dedup_cfg.clone()
    };
    let (rep_dedup, _) = screen(&shard, directory.path(), &contigs, &dedup_cfg);
    let (rep_raw, _) = screen(&shard, directory.path(), &contigs, &raw_cfg);
    assert_eq!(rep_dedup.len(), 2);
    assert_eq!(
        serde_json::to_string(&rep_dedup).unwrap(),
        serde_json::to_string(&rep_raw).unwrap()
    );
    // `with_extra` must report strictly more covered bases than `clean` (both main and extra hits).
    let cov_clean = rep_dedup
        .iter()
        .find(|e| e.entry == "clean")
        .unwrap()
        .covered_bases;
    let cov_extra = rep_dedup
        .iter()
        .find(|e| e.entry == "with_extra")
        .unwrap()
        .covered_bases;
    assert!(cov_extra > cov_clean + 1_000, "{cov_extra} vs {cov_clean}");
}

/// Multi-window and multi-contig candidates deduplicate at the per-window level across entries
/// and within the same contig (e.g. tandem repeats or circular origin wrap-around), matching
/// undeduplicated output bit-for-bit while executing strictly fewer alignments.
#[test]
fn dedup_multi_window_and_multi_contig_candidates() {
    let directory = tempfile::tempdir().unwrap();
    let mut r = rng(0xca55_0003);
    let shared_a = random_bases(&mut r, 3_000);
    let shared_b = random_bases(&mut r, 3_000);
    let unique_c = random_bases(&mut r, 3_000);
    let spacer1 = random_bases(&mut r, 22_000);
    let spacer2 = random_bases(&mut r, 22_000);

    // Multi-window contig: two disjoint windows (separated by 22 kb > 2 * flank=4096) on one
    // contig. `mw1` and `mw2` share Window 0 (`shared_a`) and have different Window 1s; `tandem`
    // has two identical windows (`shared_a` twice) on one contig.
    let mw1 = [
        random_bases(&mut r, 5_000),
        shared_a.clone(),
        spacer1.clone(),
        shared_b.clone(),
        random_bases(&mut r, 5_000),
    ]
    .concat();
    let mw2 = [
        random_bases(&mut r, 5_000),
        shared_a.clone(),
        spacer2.clone(),
        unique_c.clone(),
        random_bases(&mut r, 5_000),
    ]
    .concat();
    let tandem = [
        random_bases(&mut r, 5_000),
        shared_a.clone(),
        spacer1,
        shared_a.clone(),
        random_bases(&mut r, 5_000),
    ]
    .concat();
    // Circular wrap-around: origin-spanning assembly contig matches both ends of two plasmids
    // (2 windows on 1 contig for each).
    let wrap_left = random_bases(&mut r, 2_000);
    let wrap_right = random_bases(&mut r, 2_000);
    let circ_mid = random_bases(&mut r, 22_000);
    let circ_p1 = [wrap_right.clone(), circ_mid.clone(), wrap_left.clone()].concat();
    let circ_p2 = [wrap_right.clone(), circ_mid, wrap_left.clone()].concat();
    let wrap_contig = [wrap_left, wrap_right].concat();

    // Multi-contig entries sharing contig 0 (`shared_a`) with distinct contig 1.
    let shard = index_of(
        directory.path(),
        &[
            ("single_a", &[&shared_a]),
            ("mw1", &[&mw1]),
            ("mw2", &[&mw2]),
            ("tandem", &[&tandem]),
            ("mc1", &[&shared_a, &shared_b]),
            ("mc2", &[&shared_a, &unique_c]),
            ("circ_p1", &[&circ_p1]),
            ("circ_p2", &[&circ_p2]),
        ],
    );
    let contigs = [
        ("q_a", shared_a),
        ("q_b", reverse_complement(&shared_b)),
        ("q_c", unique_c),
        ("q_wrap", wrap_contig),
    ];
    let dedup_cfg = ScreenConfig {
        flank: 4_096,
        dedup_windows: true,
        rule: DecisionRule {
            min_query_coverage: "0.05".parse().unwrap(),
            ..DecisionRule::default()
        },
        ..ScreenConfig::default()
    };
    let raw_cfg = ScreenConfig {
        dedup_windows: false,
        ..dedup_cfg.clone()
    };
    let (rep_dedup, sum_dedup) = screen(&shard, directory.path(), &contigs, &dedup_cfg);
    let (rep_raw, sum_raw) = screen(&shard, directory.path(), &contigs, &raw_cfg);
    assert!(rep_dedup.len() >= 8, "{}", rep_dedup.len());
    assert_eq!(
        serde_json::to_string(&rep_dedup).unwrap(),
        serde_json::to_string(&rep_raw).unwrap()
    );
    assert!(
        sum_dedup.alignments < sum_raw.alignments,
        "multi-window/multi-contig: expected dedup ({}) < raw ({})",
        sum_dedup.alignments,
        sum_raw.alignments
    );
}

/// Stride-phase parity, low-complexity mode (`--low-complexity`), circular `PreparedQuery`, empty
/// window skipping, and tight memory limits (both with retries and with `memory_budget = 0`) all
/// maintain 100% bit-identical parity between `dedup = true` and `dedup = false`.
#[test]
fn dedup_stride_phase_low_complexity_circular_and_limits_parity() {
    use super::dedup::{LocatedCandidate, WindowPlan, build_dedup_plan};
    use crate::search::{AlignStageConfig, ContigWindows, LocatedEntry, PreparedQuery};

    let directory = tempfile::tempdir().unwrap();
    let mut r = rng(0xca55_0004);

    // 1. Stride-phase test: 8 plasmids carrying an imperfect (96% identity) shared cassette at
    // all 4 phases mod `stride = 4` (2 copies per phase, with different silent flanks).
    let cassette_ref = random_bases(&mut r, 9_000);
    let hit_query = cassette_ref[3_750..5_250].to_vec();
    let cassette_mut = with_substitutions(&mut r, &cassette_ref, 0.96);
    let mut phase_entries: Vec<(String, Vec<u8>)> = Vec::new();
    for phase in 0..4usize {
        for copy in 0..2usize {
            let left_len = 12_000 + copy * 4_000 + phase;
            let seq = [
                random_bases(&mut r, left_len),
                cassette_mut.clone(),
                random_bases(&mut r, 12_000 + copy * 2_000),
            ]
            .concat();
            phase_entries.push((format!("ph{phase}_c{copy}"), seq));
        }
    }
    let phase_refs: Vec<(&str, &[u8])> = phase_entries
        .iter()
        .map(|(n, s)| (n.as_str(), s.as_slice()))
        .collect();
    let phase_shard = plasmids(directory.path(), &phase_refs);
    let phase_cfg = ScreenConfig {
        flank: 8_192,
        dedup_windows: true,
        rule: DecisionRule {
            min_identity: 0.90,
            min_fragment_identity: 0.90,
            min_query_coverage: QueryCoverage::Bases(1_000),
            ..DecisionRule::default()
        },
        ..ScreenConfig::default()
    };
    let phase_raw_cfg = ScreenConfig {
        dedup_windows: false,
        ..phase_cfg.clone()
    };
    let (rep_dedup, sum_dedup) = screen(
        &phase_shard,
        directory.path(),
        &[("mut_hit", hit_query)],
        &phase_cfg,
    );
    let (rep_raw, sum_raw) = screen(
        &phase_shard,
        directory.path(),
        &[("mut_hit", cassette_ref[3_750..5_250].to_vec())],
        &phase_raw_cfg,
    );
    assert_eq!(rep_dedup.len(), 8);
    assert_eq!(
        serde_json::to_string(&rep_dedup).unwrap(),
        serde_json::to_string(&rep_raw).unwrap(),
        "stride-phase dedup parity mismatch"
    );
    assert!(
        sum_dedup.alignments < sum_raw.alignments,
        "stride-phase: expected dedup ({}) < raw ({})",
        sum_dedup.alignments,
        sum_raw.alignments
    );

    // 2. Low-complexity mode (`low_complexity_walks = true`) with homopolymers + repeats.
    let lc_dir = tempfile::tempdir().unwrap();
    let lc_seq = [
        random_bases(&mut r, 2_000),
        vec![b'A'; 400],
        b"AT".repeat(200),
        random_bases(&mut r, 2_000),
    ]
    .concat();
    let lc_long = [
        random_bases(&mut r, 10_000),
        lc_seq.clone(),
        random_bases(&mut r, 10_000),
    ]
    .concat();
    let lc_shard = plasmids(
        lc_dir.path(),
        &[
            ("lc_a", &lc_seq),
            ("lc_b", &lc_seq),
            ("lc_long1", &lc_long),
            ("lc_long2", &lc_long),
        ],
    );
    let lc_contigs = [("lc_q", lc_seq[1_500..3_200].to_vec())];
    let lc_cfg = ScreenConfig {
        low_complexity_walks: true,
        dedup_windows: true,
        rule: DecisionRule {
            min_query_coverage: "0.05".parse().unwrap(),
            ..DecisionRule::default()
        },
        ..ScreenConfig::default()
    };
    let lc_raw_cfg = ScreenConfig {
        dedup_windows: false,
        ..lc_cfg.clone()
    };
    let (rep_lc_d, sum_lc_d) = screen(&lc_shard, lc_dir.path(), &lc_contigs, &lc_cfg);
    let (rep_lc_r, sum_lc_r) = screen(&lc_shard, lc_dir.path(), &lc_contigs, &lc_raw_cfg);
    assert_eq!(rep_lc_d.len(), 4);
    assert_eq!(
        serde_json::to_string(&rep_lc_d).unwrap(),
        serde_json::to_string(&rep_lc_r).unwrap(),
        "low-complexity dedup parity mismatch"
    );
    assert!(sum_lc_d.alignments < sum_lc_r.alignments);

    // 3. Direct plan checks: Case 1 (empty zero-hit window skip) AND circular `PreparedQuery`
    // (exact full-window dedup stays enabled while flank trimming is safely disabled).
    let plan_dir = tempfile::tempdir().unwrap();
    let target = random_bases(&mut r, 2_000);
    let noise_win = random_bases(&mut r, 2_000);
    let plan_shard = plasmids(
        plan_dir.path(),
        &[("t1", &target), ("t2", &target), ("empty_cand", &noise_win)],
    );
    let make_cands = || {
        (0..3u32)
            .map(|entry| LocatedCandidate {
                located: LocatedEntry {
                    entry,
                    coverage_bound: 2_000,
                    containment_estimate: 1.0,
                    alignment_windows: vec![ContigWindows {
                        contig: 0,
                        ranges: std::iter::once(0..2_000).collect(),
                    }],
                },
                packed: plan_shard.packed(entry).unwrap(),
            })
            .collect::<Vec<_>>()
    };
    let align_cfg = AlignStageConfig::default();
    let lin_q = PreparedQuery::new_for_walks(&target, false, &align_cfg, false).unwrap();
    let lin_plan =
        build_dedup_plan(&make_cands(), &lin_q, &align_cfg, false, true, no_stop()).unwrap();
    assert_eq!(lin_plan.groups.len(), 1);
    assert!(matches!(
        lin_plan.candidate_windows[2][0][0],
        WindowPlan::Empty
    ));

    let circ_q = PreparedQuery::new(&target, true, &align_cfg).unwrap();
    let circ_plan =
        build_dedup_plan(&make_cands(), &circ_q, &align_cfg, false, true, no_stop()).unwrap();
    // Exact full-window match (t1, t2) still deduplicates on circular queries, while empty skip
    // and flank trimming are disabled (`bounds == None`).
    assert!(circ_plan.bounds.is_none());
    assert_eq!(circ_plan.groups.len(), 1);
    assert!(circ_plan.direct_candidates[2]);

    // 4. Tight limit parity (both retry with headroom and `memory_budget = 0` limited entries).
    let lim_dir = tempfile::tempdir().unwrap();
    let p_lim = random_bases(&mut r, 4_000);
    let lim_shard = plasmids(
        lim_dir.path(),
        &[("lim1", &p_lim), ("lim2", &p_lim), ("lim3", &p_lim)],
    );
    let lim_contigs = [("q", p_lim)];
    for budget in [1u64 << 40, 0] {
        let mut d_cfg = ScreenConfig::default();
        d_cfg.align.max_fragment_bytes = 1;
        d_cfg.align.memory_budget = budget;
        d_cfg.dedup_windows = true;
        let mut r_cfg = d_cfg.clone();
        r_cfg.dedup_windows = false;
        let (rep_d, sum_d) = screen(&lim_shard, lim_dir.path(), &lim_contigs, &d_cfg);
        let (rep_r, sum_r) = screen(&lim_shard, lim_dir.path(), &lim_contigs, &r_cfg);
        assert_eq!(
            serde_json::to_string(&rep_d).unwrap(),
            serde_json::to_string(&rep_r).unwrap(),
            "tight-limit parity mismatch budget={budget}"
        );
        assert_eq!(sum_d.limited_entries, sum_r.limited_entries);
    }
}

/// Regression test 1 (masked cut-edge at `hit_lo == core_margin`): when a `cut_left = true`
/// follower has `hit_lo == core_margin`, its `core_lo` is `0` while `eff_cut_left` is masked to
/// `false`. It must be tracked as trimmed/masked so `verify_trimmed_projection` and the
/// `widen_at_edges` guard still run and match `dedup = false` bit-for-bit.
#[test]
fn dedup_masked_cut_edge_exact_core_margin_parity() {
    use super::dedup::{LocatedCandidate, build_dedup_plan};
    use crate::search::{AlignStageConfig, ContigWindows, LocatedEntry, PreparedQuery};

    let directory = tempfile::tempdir().unwrap();
    let mut r = rng(0xca55_0011);

    let mut align_cfg = AlignStageConfig::default();
    align_cfg.chains.max_gap = 100;
    align_cfg.extension = 100;

    // Query: 1_992 bp upstream + 3_152 bp prefix + 600 bp anchor (total 5_744 bp -> Case 4B with
    // `core_margin = 3_152`, `edge_reach = 215 <= core_margin`).
    let upstream = random_bases(&mut r, 1_992);
    let q_prefix = random_bases(&mut r, 3_152);
    let q_anchor = random_bases(&mut r, 600);
    let query_bases = [upstream.clone(), q_prefix.clone(), q_anchor.clone()].concat();

    let pq = PreparedQuery::new_for_walks(&query_bases, false, &align_cfg, false).unwrap();

    // Mutate every 10th base of `q_prefix` (plus its final base) so NO exact 15-mer matches in
    // `[0..3_152)`, while banded DP still aligns across the entire prefix down to `contig_pos <= a`.
    let mutate_every = |src: &[u8], step: usize| -> Vec<u8> {
        src.iter()
            .enumerate()
            .map(|(i, &b)| {
                if i % step == step / 2 {
                    match b {
                        b'A' => b'C',
                        b'C' => b'G',
                        b'G' => b'T',
                        _ => b'A',
                    }
                } else {
                    b
                }
            })
            .collect()
    };
    let mut mut_prefix = mutate_every(&q_prefix, 10);
    let last = mut_prefix.len() - 1;
    mut_prefix[last] = match mut_prefix[last] {
        b'A' => b'C',
        b'C' => b'G',
        b'G' => b'T',
        _ => b'A',
    };
    // Upstream block with mutations every 20 bp: no 25-mer Stage-2 seed, but plenty of 15-mer
    // Stage-3 anchors discovered only when `follower` widens left!
    let mut_upstream = mutate_every(&upstream, 20);
    let tail = random_bases(&mut r, 1_000);
    let gap = random_bases(&mut r, 1_000);

    // Place `q_anchor` in `fol_seq` at exact bin-aligned offset `6_144` (`24 * 256`, matching
    // `bin_bits = 8` in `build_options`) so `flank = 3_152` lands Stage 2's window at
    // `fol_start = 2_992` with exact `hit_lo = 3_152 == core_margin` and `cut_left = true`.
    let rep_seq = [mut_prefix.clone(), q_anchor.clone(), tail.clone()].concat();
    let fol_seq = [mut_upstream, gap, mut_prefix, q_anchor, tail].concat();
    let shard = plasmids(directory.path(), &[("rep", &rep_seq), ("fol", &fol_seq)]);
    assert_eq!(shard.manifest().parameters.bin_bits, 8);

    // 1. Direct plan assertion: exact `hit_lo == core_margin`, `core_lo == 0`, `cut_left` masked.
    let rep_len = rep_seq.len() as u64;
    let fol_start = 2_992u64;
    let cands = vec![
        LocatedCandidate {
            located: LocatedEntry {
                entry: 0,
                coverage_bound: 600,
                containment_estimate: 0.5,
                alignment_windows: vec![ContigWindows {
                    contig: 0,
                    ranges: std::iter::once(0..rep_len).collect(),
                }],
            },
            packed: shard.packed(0).unwrap(),
        },
        LocatedCandidate {
            located: LocatedEntry {
                entry: 1,
                coverage_bound: 600,
                containment_estimate: 0.5,
                alignment_windows: vec![ContigWindows {
                    contig: 0,
                    ranges: std::iter::once(fol_start..fol_start + rep_len).collect(),
                }],
            },
            packed: shard.packed(1).unwrap(),
        },
    ];
    let plan = build_dedup_plan(&cands, &pq, &align_cfg, false, true, no_stop()).unwrap();
    assert_eq!(plan.params.core_margin, 3_152);
    assert_eq!(plan.groups.len(), 1);
    let group = &plan.groups[0];
    assert!(group.any_trimmed, "masked cut edge must set any_trimmed");
    let fol_ref = if group.rep.cut_left {
        &group.rep
    } else {
        &group.followers[0]
    };
    assert_eq!(fol_ref.hit_lo, plan.params.core_margin as usize);
    assert_eq!(fol_ref.core_lo, 0);
    assert!(fol_ref.cut_left && !fol_ref.eff_cut_left);
    assert!(fol_ref.is_trimmed_or_masked());

    // 2. Full end-to-end `screen()` parity with `flank = 3_152` so Stage 2 lands `fol`'s window
    // start at exact `6_144 - 3_152 = 2_992` (`hit_lo == core_margin`).
    let dedup_cfg = ScreenConfig {
        flank: 3_152,
        dedup_windows: true,
        align: align_cfg,
        rule: DecisionRule {
            min_identity: 0.85,
            min_fragment_identity: 0.85,
            min_query_coverage: QueryCoverage::Bases(500),
            ..DecisionRule::default()
        },
        ..ScreenConfig::default()
    };
    let raw_cfg = ScreenConfig {
        dedup_windows: false,
        ..dedup_cfg.clone()
    };
    let contigs = [("q", query_bases)];
    let (rep_d, _) = screen(&shard, directory.path(), &contigs, &dedup_cfg);
    let (rep_r, _) = screen(&shard, directory.path(), &contigs, &raw_cfg);
    assert_eq!(rep_d.len(), 2);
    assert_eq!(
        serde_json::to_string(&rep_d).unwrap(),
        serde_json::to_string(&rep_r).unwrap(),
        "masked cut-edge parity mismatch"
    );
    let cov_rep = rep_d
        .iter()
        .find(|e| e.entry == "rep")
        .unwrap()
        .covered_bases;
    let cov_fol = rep_d
        .iter()
        .find(|e| e.entry == "fol")
        .unwrap()
        .covered_bases;
    assert!(
        cov_fol > cov_rep + 500,
        "follower must widen left to recover upstream hit ({cov_fol} vs {cov_rep})"
    );
}

/// Regression test 2 (low-complexity walk extending `< edge_reach` on a cut follower): ungapped
/// walk extension outside `[hit_lo..hit_hi]` must not mask a cut edge unless `core` itself clears
/// `edge_reach`, preserving exact `near_edges` widening parity.
#[test]
fn dedup_low_complexity_walk_cut_follower_parity() {
    use super::dedup::{LocatedCandidate, build_dedup_plan};
    use crate::search::{AlignStageConfig, ContigWindows, LocatedEntry, PreparedQuery};

    let directory = tempfile::tempdir().unwrap();
    let mut r = rng(0xca55_0012);

    let extra_up = random_bases(&mut r, 1_600);
    let prefix = random_bases(&mut r, 1_600);
    let poly_a = vec![b'A'; 120];
    let suffix = random_bases(&mut r, 400);
    let query_bases = [
        extra_up.clone(),
        prefix.clone(),
        poly_a.clone(),
        suffix.clone(),
    ]
    .concat();

    let mutate_every = |src: &[u8], step: usize| -> Vec<u8> {
        src.iter()
            .enumerate()
            .map(|(i, &b)| {
                if i % step == step / 2 {
                    match b {
                        b'A' => b'C',
                        b'C' => b'G',
                        b'G' => b'T',
                        _ => b'A',
                    }
                } else {
                    b
                }
            })
            .collect()
    };
    // 90% ungapped identity with zero exact 15-mers: walk starts at `poly_a` and extends left
    // across `mut_prefix` into `< edge_reach (7_015)`.
    let mut mut_prefix = mutate_every(&prefix, 10);
    mut_prefix[prefix.len() - 1] = b'C';
    // Upstream block with no 25-mer seed (mutated every 20 bp) but 15-mer anchors discovered only
    // when `near_edges` widens `fol` left!
    let mut_upstream = mutate_every(&extra_up, 20);
    let lead = random_bases(&mut r, 5_900);
    let tail = random_bases(&mut r, 1_000);
    let gap = random_bases(&mut r, 2_164);

    // In `rep_seq`, `poly_a` starts at `5_900 + 1_600 = 7_500 >= edge_reach (7_015)`, while the
    // ungapped walk across `mut_prefix` reaches `5_900 < 7_015`. In `fol_seq`, `poly_a` starts at
    // bin-aligned `11_264` (`44 * 256`), so `flank = 7_500` gives `fol_start = 3_764`
    // (`cut_left = true`, `hit_lo = 7_500`, `core_lo < edge_reach`).
    let rep_seq = [
        lead.clone(),
        mut_prefix.clone(),
        poly_a.clone(),
        suffix.clone(),
        tail.clone(),
    ]
    .concat();
    let fol_seq = [mut_upstream, gap, lead, mut_prefix, poly_a, suffix, tail].concat();
    let shard = plasmids(
        directory.path(),
        &[("lc_rep", &rep_seq), ("lc_fol", &fol_seq)],
    );
    assert_eq!(shard.manifest().parameters.bin_bits, 8);

    // 1. Direct plan check: `low_complexity_walks = true` must NOT mask `cut_left` when
    // `core_lo = hit_lo - core_margin < edge_reach`.
    let align_cfg = AlignStageConfig::default();
    let pq = PreparedQuery::new_for_walks(&query_bases, false, &align_cfg, true).unwrap();
    let rep_len = rep_seq.len() as u64;
    let fol_start = 3_764u64;
    let cands = vec![
        LocatedCandidate {
            located: LocatedEntry {
                entry: 0,
                coverage_bound: 520,
                containment_estimate: 0.5,
                alignment_windows: vec![ContigWindows {
                    contig: 0,
                    ranges: std::iter::once(0..rep_len).collect(),
                }],
            },
            packed: shard.packed(0).unwrap(),
        },
        LocatedCandidate {
            located: LocatedEntry {
                entry: 1,
                coverage_bound: 520,
                containment_estimate: 0.5,
                alignment_windows: vec![ContigWindows {
                    contig: 0,
                    ranges: std::iter::once(fol_start..fol_start + rep_len).collect(),
                }],
            },
            packed: shard.packed(1).unwrap(),
        },
    ];
    let plan = build_dedup_plan(&cands, &pq, &align_cfg, true, true, no_stop()).unwrap();
    assert!(
        plan.groups.is_empty(),
        "cut follower with core_lo < edge_reach must not merge with uncut rep under low_complexity_walks"
    );

    // 2. End-to-end `screen()` parity with `low_complexity_walks = true` and `flank = 7_500`.
    let dedup_cfg = ScreenConfig {
        flank: 7_500,
        low_complexity_walks: true,
        dedup_windows: true,
        rule: DecisionRule {
            min_identity: 0.85,
            min_fragment_identity: 0.85,
            min_query_coverage: QueryCoverage::Bases(400),
            ..DecisionRule::default()
        },
        ..ScreenConfig::default()
    };
    let raw_cfg = ScreenConfig {
        dedup_windows: false,
        ..dedup_cfg.clone()
    };
    let contigs = [("lc_q", query_bases)];
    let (rep_d, _) = screen(&shard, directory.path(), &contigs, &dedup_cfg);
    let (rep_r, _) = screen(&shard, directory.path(), &contigs, &raw_cfg);
    assert_eq!(rep_d.len(), 2);
    assert_eq!(
        serde_json::to_string(&rep_d).unwrap(),
        serde_json::to_string(&rep_r).unwrap(),
        "low-complexity walk cut-follower parity mismatch"
    );
    let cov_rep = rep_d
        .iter()
        .find(|e| e.entry == "lc_rep")
        .unwrap()
        .covered_bases;
    let cov_fol = rep_d
        .iter()
        .find(|e| e.entry == "lc_fol")
        .unwrap()
        .covered_bases;
    assert!(
        cov_fol > cov_rep + 500,
        "cut follower must widen left via walk near_edges to recover upstream hit ({cov_fol} vs {cov_rep})"
    );
}

/// Regression test 3 (custom `band_width > 2 * DRIFT_MARGIN` under Case 4B): large batch
/// (`core_margin < m_static`) with custom `band_width = 512` (and `2_048`) must maintain 100%
/// bit-identical parity between `dedup = true` and `dedup = false`.
#[test]
fn dedup_custom_band_width_case4b_parity() {
    let directory = tempfile::tempdir().unwrap();
    let mut r = rng(0xca55_0013);

    // 8.5 kb shared cassette with a 2 kb query hit in the middle, inside a > 24 kb batch so
    // `core_margin < m_static` (Case 4B).
    let cassette = random_bases(&mut r, 8_500);
    let hit = cassette[3_250..5_250].to_vec();
    // Divergent variant with a 200 bp deletion inside the cassette to stress wide-band DP.
    let cassette_indel = [&cassette[..4_000], &cassette[4_200..]].concat();

    let p_small = [
        random_bases(&mut r, 800),
        cassette.clone(),
        random_bases(&mut r, 800),
    ]
    .concat();
    let p_big1 = [
        random_bases(&mut r, 20_000),
        cassette.clone(),
        random_bases(&mut r, 20_000),
    ]
    .concat();
    let p_big2 = [
        random_bases(&mut r, 15_000),
        cassette,
        random_bases(&mut r, 25_000),
    ]
    .concat();
    let p_indel1 = [
        random_bases(&mut r, 18_000),
        cassette_indel.clone(),
        random_bases(&mut r, 18_000),
    ]
    .concat();
    let p_indel2 = [
        random_bases(&mut r, 24_000),
        cassette_indel,
        random_bases(&mut r, 12_000),
    ]
    .concat();
    let shard = plasmids(
        directory.path(),
        &[
            ("small", &p_small),
            ("big1", &p_big1),
            ("big2", &p_big2),
            ("indel1", &p_indel1),
            ("indel2", &p_indel2),
        ],
    );
    let contigs = [
        ("bg1", random_bases(&mut r, 12_000)),
        ("hit", hit),
        ("bg2", random_bases(&mut r, 12_000)),
    ];

    for band_width in [512u32, 2_048u32] {
        let mut dedup_cfg = ScreenConfig {
            flank: 8_192,
            dedup_windows: true,
            rule: DecisionRule {
                min_identity: 0.85,
                min_fragment_identity: 0.85,
                min_query_coverage: QueryCoverage::Bases(1_000),
                ..DecisionRule::default()
            },
            ..ScreenConfig::default()
        };
        dedup_cfg.align.band.alignment.band_width = band_width;
        let raw_cfg = ScreenConfig {
            dedup_windows: false,
            ..dedup_cfg.clone()
        };
        let (rep_d, sum_d) = screen(&shard, directory.path(), &contigs, &dedup_cfg);
        let (rep_r, sum_r) = screen(&shard, directory.path(), &contigs, &raw_cfg);
        assert_eq!(rep_d.len(), 5);
        assert_eq!(
            serde_json::to_string(&rep_d).unwrap(),
            serde_json::to_string(&rep_r).unwrap(),
            "custom band_width={band_width} Case 4B parity mismatch"
        );
        if band_width == 512 {
            assert!(
                sum_d.alignments < sum_r.alignments,
                "band_width=512 should still dedup shared cassettes: {} vs {}",
                sum_d.alignments,
                sum_r.alignments
            );
        }
    }

    // Strengthened adversarial decoy for `band_width = 512` under Case 4B: `rep` and `fol` share
    // an identical core (`total_drift = 0`, 300 bp anchor) with a 480 bp tandem-shifted prefix
    // (diagonal `-480 <= 512`). At `narrow = 2_048`, diagonal `0` beats the clipped `-480` path
    // (`+2_844 > +2_796`) and hits the left edge (`aligned_start == 0 <= 64`), widening `narrow` to
    // `8_192`. At `narrow = 8_192`, the unclipped `-480` path wins on `rep` (`+3_072 > +2_844`)
    // with `max_ext = 1_800` (`1_800 + 64 < 2_048`, whereas `1_800 + 512 > 2_048`), while `fol`
    // recovers a higher-scoring 4_000 bp outer-flank decoy strictly outside `core` (`3_152`).
    let decoy_dir = tempfile::tempdir().unwrap();
    let mut rd = rng(0xca55_0113);
    let mut query_d = random_bases(&mut rd, 26_000);
    let q0 = 12_000usize;
    let flip = |b: u8| match b {
        b'A' => b'C',
        b'C' => b'G',
        b'G' => b'T',
        _ => b'A',
    };
    let base_480 = random_bases(&mut rd, 480);
    // Populate `query_d[q0 - 2_048 .. q0]` with 480-bp periodic copies, each copy flipped at
    // copy-unique offsets `i % 28 == 2 * copy` and `14 + 2 * copy` (26/28 match to `base_480`,
    // 24/28 match between adjacent copies, zero shared 15-mers between copies).
    for dist in 1..=2_048usize {
        let q_idx = q0 - dist;
        let copy = (dist - 1) / 480;
        let pos = (480 - (dist % 480)) % 480;
        let mut b = base_480[pos];
        let m = pos % 28;
        if m == 2 * copy || m == 14 + 2 * copy {
            b = flip(b);
        }
        query_d[q_idx] = b;
    }
    let mut q15_d = crate::FastSet::default();
    crate::seeds::kmers(&query_d, 15, |km| {
        q15_d.insert(km.canonical());
    });
    let scrub_15 = |buf: &mut [u8], q15: &crate::FastSet<u64>| {
        for _ in 0..4 {
            let mut hits = Vec::new();
            crate::seeds::kmers(buf, 15, |km| {
                if q15.contains(&km.canonical()) {
                    hits.push(km.position + 7);
                }
            });
            if hits.is_empty() {
                break;
            }
            for pos in hits {
                buf[pos] = flip(buf[pos]);
            }
        }
    };
    let mutate_every = |src: &[u8], step: usize, off: usize| -> Vec<u8> {
        src.iter()
            .enumerate()
            .map(|(i, &b)| if i % step == off { flip(b) } else { b })
            .collect()
    };

    let mut diag0_lead = mutate_every(&query_d[q0 - 480..q0], 14, 11);
    diag0_lead[479] = flip(query_d[q0 - 1]);
    scrub_15(&mut diag0_lead, &q15_d);

    let mut neg480_block = mutate_every(&query_d[q0 - 1_800..q0], 14, 11);
    scrub_15(&mut neg480_block, &q15_d);

    let anchor = query_d[q0..q0 + 300].to_vec();
    let mut left_pad_in_core = random_bases(&mut rd, 3_152 - 2_280);
    scrub_15(&mut left_pad_in_core, &q15_d);
    let mut right_pad_in_core = random_bases(&mut rd, 3_152);
    scrub_15(&mut right_pad_in_core, &q15_d);

    // Core spans `[c_0 - 3_152 .. c_0 + 300 + 3_152]`, identical between `bw_rep` and `bw_fol`.
    let mut shared_core = [
        left_pad_in_core,
        neg480_block,
        diag0_lead,
        anchor,
        right_pad_in_core,
    ]
    .concat();
    // Break any accidental boundary 15-mers outside `[3_152 .. 3_152 + 300]`.
    scrub_15(&mut shared_core[..3_152], &q15_d);
    scrub_15(&mut shared_core[3_152 + 300..], &q15_d);
    shared_core[3_151] = flip(query_d[q0 - 1]);
    shared_core[3_152 + 300] = flip(query_d[q0 + 300]);

    let mut rep_l = random_bases(&mut rd, 48);
    let mut rep_r = random_bases(&mut rd, 48);
    scrub_15(&mut rep_l, &q15_d);
    scrub_15(&mut rep_r, &q15_d);
    let rep_decoy = [rep_l, shared_core.clone(), rep_r].concat();

    // Place a 4_000 bp mutated outer-flank decoy on `bw_fol` strictly outside `core` at
    // `[c_0 - 7_500 .. c_0 - 3_500]` (matching `query_d[q0 - 7_500 .. q0 - 3_500]` along diagonal
    // `0`, scoring ~+6_000 >> +3_072, reachable inside `narrow = 8_192`).
    let mut outer_decoy = mutate_every(&query_d[q0 - 7_500..q0 - 3_500], 10, 5);
    scrub_15(&mut outer_decoy, &q15_d);
    let mut fol_l = random_bases(&mut rd, 8_000);
    let mut fol_mid = random_bases(&mut rd, 348);
    let mut fol_r = random_bases(&mut rd, 8_000);
    scrub_15(&mut fol_l, &q15_d);
    scrub_15(&mut fol_mid, &q15_d);
    scrub_15(&mut fol_r, &q15_d);
    let fol_decoy = [fol_l, outer_decoy, fol_mid, shared_core, fol_r].concat();

    let decoy_shard = plasmids(
        decoy_dir.path(),
        &[("bw_rep", &rep_decoy), ("bw_fol", &fol_decoy)],
    );
    let mut bw_dedup = ScreenConfig {
        flank: 8_192,
        dedup_windows: true,
        rule: DecisionRule {
            min_identity: 0.70,
            min_fragment_identity: 0.70,
            min_query_coverage: QueryCoverage::Bases(1_000),
            ..DecisionRule::default()
        },
        ..ScreenConfig::default()
    };
    bw_dedup.align.band.alignment.band_width = 512;
    let bw_raw = ScreenConfig {
        dedup_windows: false,
        ..bw_dedup.clone()
    };
    let decoy_contigs = [("qd", query_d)];
    let (rep_bd, _) = screen(&decoy_shard, decoy_dir.path(), &decoy_contigs, &bw_dedup);
    let (rep_br, _) = screen(&decoy_shard, decoy_dir.path(), &decoy_contigs, &bw_raw);
    assert_eq!(rep_bd.len(), 2);
    assert_eq!(
        serde_json::to_string(&rep_bd).unwrap(),
        serde_json::to_string(&rep_br).unwrap(),
        "band_width=512 outer-flank decoy parity mismatch"
    );
    let cov_rep = rep_bd
        .iter()
        .find(|e| e.entry == "bw_rep")
        .unwrap()
        .covered_bases;
    let cov_fol = rep_bd
        .iter()
        .find(|e| e.entry == "bw_fol")
        .unwrap()
        .covered_bases;
    assert!(
        cov_fol > cov_rep + 1_000,
        "bw_fol must recover outer-flank decoy ({cov_fol} vs {cov_rep})"
    );
}

/// Regression test 3b (dropped `C_0` counterexample in Case 4B `single_chain_needed_margin`):
/// constructs the exact 9-anchor `min_anchors = 5` counterexample on two interleaved diagonals
/// (`rel_d = 0` for `[0, 4, 6, 8]` and `rel_d = -100` for `[1, 2, 3, 5, 7]`) where every
/// consecutive step has strictly positive gain, yet `chain_anchors` drops `C_0 = [0, 4, 6, 8]`
/// (length 4 < 5) and emits `C_1 = [1, 2, 3, 5, 7]` whose alignment widens `narrow` to `8_192`.
/// A higher-scoring outer-flank block on `follower` must be recovered with bit-identical parity.
#[test]
fn dedup_dropped_c0_interleaved_diagonals_case4b_parity() {
    use super::dedup::{LocatedCandidate, build_dedup_plan};
    use crate::search::{AlignStageConfig, ContigWindows, LocatedEntry, PreparedQuery};

    let directory = tempfile::tempdir().unwrap();
    let mut r = rng(0xca55_0015);
    let mut query_bases = random_bases(&mut r, 26_000);
    let q0 = 12_000usize;

    let flip = |b: u8| match b {
        b'A' => b'C',
        b'C' => b'G',
        b'G' => b'T',
        _ => b'A',
    };
    let mutate_every = |src: &[u8], step: usize| -> Vec<u8> {
        src.iter()
            .enumerate()
            .map(|(i, &b)| if i % step == step / 2 { flip(b) } else { b })
            .collect()
    };

    // Anchors 1..3: 23 exact bases at `(c_off = 400, q_off = 500)` give 3 strided 15-mers and one
    // seed (`k = 21, w = 20`): a 21-mer of the least window order, which the seeder must select
    // in both plasmids (asserted below), so Stage 1 and Stage 2 locate `c0_rep` and `c0_fol`.
    let mut best_23 = random_bases(&mut r, 23);
    let mut best_order = u16::MAX;
    for _ in 0..200_000 {
        let cand = random_bases(&mut r, 23);
        let order = crate::seeds::kmer_order(&cand[..21]);
        if order < best_order {
            best_order = order;
            best_23 = cand;
            if order == 0 {
                break;
            }
        }
    }
    query_bases[q0 + 500..q0 + 523].copy_from_slice(&best_23);

    let mut q15 = crate::FastSet::default();
    crate::seeds::kmers(&query_bases, 15, |km| {
        q15.insert(km.canonical());
    });
    let scrub_15 = |buf: &mut [u8]| {
        for _ in 0..4 {
            let mut hits = Vec::new();
            crate::seeds::kmers(buf, 15, |km| {
                if q15.contains(&km.canonical()) {
                    hits.push(km.position + 7);
                }
            });
            if hits.is_empty() {
                break;
            }
            for pos in hits {
                buf[pos] = flip(buf[pos]);
            }
        }
    };

    // Core layout: `core` spans `c_0 - 3_152 .. c_0 + 2_423 + 3_152` (length 8_727).
    // `c_0` sits at offset `3_152` inside `core` (exact multiple of `stride = 4`).
    let core_len = 3_152 + 2_423 + 3_152;
    let c0_in_core = 3_152usize;
    let mut core = random_bases(&mut r, core_len);

    // Along `C_1`'s diagonal (`rel_d = -100`, where `c_1 = c_0 + 400` pairs with `q_1 = q0 + 500`),
    // write 2_050 bp of 90%-identity homology (`c = c_0 - 1_650 .. c_0 + 400`, matching
    // `q = q0 - 1_550 .. q0 + 500`, mutated every 10 bp so zero 15-mer matches). This causes
    // `C_1`'s alignment to extend 2_050 bp left of `q_1`, hitting `narrow = 2_048` and widening to
    // `narrow = 8_192`, while `q0 - (q0 - 1_550) = 1_550` stays far below `2_048 - 164`.
    let mut left_ext = mutate_every(&query_bases[q0 - 1_550..q0 + 500], 10);
    let le_last = left_ext.len() - 1;
    left_ext[le_last] = flip(left_ext[le_last]);
    core[c0_in_core - 1_650..c0_in_core + 400].copy_from_slice(&left_ext);
    // Scrub all accidental 15-mer collisions across `core` BEFORE planting the exact 9 anchors.
    scrub_15(&mut core);

    // Place the exact 9 strided anchors (`a = 15`, `stride = 4`):
    // - `rel_d = 0`:    0 `(0, 0)`, 4 `(808, 808)`, 6 `(1_608, 1_608)`, 8 `(2_408, 2_408)`
    // - `rel_d = -100`: 1 `(400, 500)`, 2 `(404, 504)`, 3 `(408, 508)` [via 23 bp `best_23`],
    //                   5 `(1_208, 1_308)`, 7 `(2_008, 2_108)`.
    core[c0_in_core + 400..c0_in_core + 423].copy_from_slice(&best_23);
    core[c0_in_core + 399] = flip(query_bases[q0 + 499]);
    core[c0_in_core + 423] = flip(query_bases[q0 + 523]);

    for (c_off, q_off) in [
        (0usize, 0usize),
        (808, 808),
        (1_208, 1_308),
        (1_608, 1_608),
        (2_008, 2_108),
        (2_408, 2_408),
    ] {
        core[c0_in_core + c_off..c0_in_core + c_off + 15]
            .copy_from_slice(&query_bases[q0 + q_off..q0 + q_off + 15]);
        core[c0_in_core + c_off - 1] = flip(query_bases[q0 + q_off - 1]);
        core[c0_in_core + c_off + 15] = flip(query_bases[q0 + q_off + 15]);
    }

    // `rep_seq`: short flanks (`48` bp, multiple of 4 so `core_lo % 4 == 0`), scrubbed of 15-mers.
    let mut rep_l = random_bases(&mut r, 48);
    let mut rep_r = random_bases(&mut r, 48);
    scrub_15(&mut rep_l);
    scrub_15(&mut rep_r);
    let rep_seq = [rep_l, core.clone(), rep_r].concat();

    // `fol_seq`: 4_000 bp higher-scoring outer-flank block on `C_1`'s diagonal (`rel_d = -100`,
    // `c = c_0 - 7_500 .. c_0 - 3_500`, matching `q = q0 - 7_400 .. q0 - 3_400`, mutated every 10 bp
    // and scrubbed so zero 15-mers match!), strictly outside `core` (`c_0 - 3_152`), inside `8_192`.
    let mut outer_block = mutate_every(&query_bases[q0 - 7_400..q0 - 3_400], 10);
    scrub_15(&mut outer_block);
    let mut fol_l = random_bases(&mut r, 8_000);
    let mut fol_mid = random_bases(&mut r, 348);
    let mut fol_r = random_bases(&mut r, 8_000);
    scrub_15(&mut fol_l);
    scrub_15(&mut fol_mid);
    scrub_15(&mut fol_r);
    let mut fol_seq = [fol_l, outer_block, fol_mid, core, fol_r].concat();
    // Break any 15-mer spanning the splice boundaries of the flanks.
    scrub_15(&mut fol_seq[..15_500 - 3_152]);
    scrub_15(&mut fol_seq[15_500 + 2_423 + 3_152..]);

    assert!(planted_seed(&rep_seq, 48 + c0_in_core + 400));
    assert!(planted_seed(&fol_seq, 15_500 + 400));
    let shard = plasmids(
        directory.path(),
        &[("c0_rep", &rep_seq), ("c0_fol", &fol_seq)],
    );

    let mut align_cfg = AlignStageConfig::default();
    align_cfg.chains.min_anchors = 5;

    // 1. Direct plan check: confirm `rep` and `fol` actually land in the same trimmed dedup group!
    let pq = PreparedQuery::new_for_walks(&query_bases, false, &align_cfg, false).unwrap();
    let fol_win_start = 15_500u64 - 8_192;
    let fol_win_end = (15_500u64 + 2_423 + 8_192).min(fol_seq.len() as u64);
    let cands = vec![
        LocatedCandidate {
            located: LocatedEntry {
                entry: 0,
                coverage_bound: 500,
                containment_estimate: 0.1,
                alignment_windows: vec![ContigWindows {
                    contig: 0,
                    ranges: std::iter::once(0..rep_seq.len() as u64).collect(),
                }],
            },
            packed: shard.packed(0).unwrap(),
        },
        LocatedCandidate {
            located: LocatedEntry {
                entry: 1,
                coverage_bound: 500,
                containment_estimate: 0.1,
                alignment_windows: vec![ContigWindows {
                    contig: 0,
                    ranges: std::iter::once(fol_win_start..fol_win_end).collect(),
                }],
            },
            packed: shard.packed(1).unwrap(),
        },
    ];
    let plan = build_dedup_plan(&cands, &pq, &align_cfg, false, true, no_stop()).unwrap();
    assert_eq!(
        plan.groups.len(),
        1,
        "rep and fol must share a trimmed core dedup group"
    );
    assert!(plan.groups[0].any_trimmed);

    // 2. End-to-end `screen()` parity with `min_anchors = 5` and `flank = 8_192`.
    let dedup_cfg = ScreenConfig {
        flank: 8_192,
        dedup_windows: true,
        align: align_cfg,
        rule: DecisionRule {
            min_identity: 0.70,
            min_fragment_identity: 0.70,
            min_query_coverage: QueryCoverage::Bases(1_000),
            ..DecisionRule::default()
        },
        ..ScreenConfig::default()
    };
    let raw_cfg = ScreenConfig {
        dedup_windows: false,
        ..dedup_cfg.clone()
    };
    let contigs = [("q_c0", query_bases)];
    let (rep_d, _) = screen(&shard, directory.path(), &contigs, &dedup_cfg);
    let (rep_r, _) = screen(&shard, directory.path(), &contigs, &raw_cfg);
    assert_eq!(rep_d.len(), 2);
    assert_eq!(
        serde_json::to_string(&rep_d).unwrap(),
        serde_json::to_string(&rep_r).unwrap(),
        "dropped C_0 interleaved-diagonals Case 4B parity mismatch"
    );
    let cov_rep = rep_d
        .iter()
        .find(|e| e.entry == "c0_rep")
        .unwrap()
        .covered_bases;
    let cov_fol = rep_d
        .iter()
        .find(|e| e.entry == "c0_fol")
        .unwrap()
        .covered_bases;
    assert!(
        cov_fol > cov_rep + 1_000,
        "c0_fol must recover outer-flank block via narrow=8192 widening ({cov_fol} vs {cov_rep})"
    );
}

/// Exact indel-tolerant Case 4B dedup via `chain_anchor_slice`: shared cassettes carrying both
/// SNPs (~1.5%) and indels (~0.3%, non-zero anchor drift) inside unique flanks in a >24 kb batch
/// (where `core_margin < m_static`) must deduplicate cleanly on BOTH forward and reverse strands
/// (`alignments` strictly reduced and `post_verified_trimmed == true`), while staying 100%
/// bit-identical to `dedup_windows = false` (including an indel-bearing `min_anchors = 5`
/// interleaved-diagonals counterexample).
#[test]
fn dedup_indel_mosaic_case4b_reused_and_parity() {
    use super::dedup::{LocatedCandidate, build_dedup_plan, verify_trimmed_projection};
    use crate::search::{
        AlignStageConfig, AlignStageWorkspace, ContigWindows, EntryRequest, LocatedEntry,
        PreparedQuery, entry_fragments,
    };
    use crate::seeds::reverse_complement;
    use rand::RngExt;

    let directory = tempfile::tempdir().unwrap();
    let mut r = rng(0xca55_003c);
    let flip = |b: u8| match b {
        b'A' => b'C',
        b'C' => b'G',
        b'G' => b'T',
        _ => b'A',
    };
    // Mutate `src` with ~1.5% SNPs and ~0.3% indels (mix of 1-3 bp insertions and deletions)
    // so the resulting shared cassette produces genuine non-zero anchor drift (`total_drift > 0`).
    let mutate_snp_indel = |rng: &mut rand::rngs::StdRng, src: &[u8]| -> Vec<u8> {
        let mut out = Vec::with_capacity(src.len() + 64);
        let mut i = 0usize;
        while i < src.len() {
            let draw = rng.random_range(0..1000u32);
            if i > 100 && i + 100 < src.len() && draw < 3 {
                if rng.random_bool(0.5) {
                    // Insertion of 1..=3 bases.
                    let ins = rng.random_range(1..=3usize);
                    for _ in 0..ins {
                        out.push(b"ACGT"[rng.random_range(0..4)]);
                    }
                    out.push(src[i]);
                    i += 1;
                } else {
                    // Deletion of 1..=3 bases.
                    let del = rng.random_range(1..=3usize).min(src.len() - i - 1);
                    i += del;
                }
            } else if draw < 18 {
                out.push(flip(src[i]));
                i += 1;
            } else {
                out.push(src[i]);
                i += 1;
            }
        }
        out
    };

    // Build a single 28 kb contig (`core_margin = 3_152 < m_static ~ 29_104`, guaranteeing Case 4B
    // even after Stage-1 `kept_subset`) containing two distinct 4 kb cassette targets (forward and
    // reverse) plus a two-part target pair separated by 6 kb (exceeding `max_gap = 5_000` so one
    // window produces 2 chains and exercises multi-chain `exact_chains_needed_margin`).
    let bg_left = random_bases(&mut r, 4_000);
    let fwd_target = random_bases(&mut r, 4_000);
    let bg_mid1 = random_bases(&mut r, 2_000);
    let rev_target = random_bases(&mut r, 4_000);
    let bg_mid2 = random_bases(&mut r, 2_000);
    let multi_a = random_bases(&mut r, 2_000);
    let bg_gap = random_bases(&mut r, 6_000);
    let multi_b = random_bases(&mut r, 2_000);
    let bg_right = random_bases(&mut r, 2_000);
    let query_28kb = [
        bg_left,
        fwd_target.clone(),
        bg_mid1,
        rev_target.clone(),
        bg_mid2,
        multi_a.clone(),
        bg_gap,
        multi_b.clone(),
        bg_right,
    ]
    .concat();
    assert!(query_28kb.len() > 24_000);

    let mut q15_main = crate::FastSet::default();
    crate::seeds::kmers(&query_28kb, 15, |km| {
        q15_main.insert(km.canonical());
    });
    let scrub_main = |buf: &mut [u8]| {
        for _ in 0..4 {
            let mut hits = Vec::new();
            crate::seeds::kmers(buf, 15, |km| {
                if q15_main.contains(&km.canonical()) {
                    hits.push(km.position + 7);
                }
            });
            if hits.is_empty() {
                break;
            }
            for pos in hits {
                buf[pos] = flip(buf[pos]);
            }
        }
    };

    let fwd_cassette = mutate_snp_indel(&mut r, &fwd_target);
    let rev_cassette = reverse_complement(&mutate_snp_indel(&mut r, &rev_target));
    let mut multi_sep = random_bases(&mut r, 800);
    scrub_main(&mut multi_sep);
    let multi_cassette = [
        mutate_snp_indel(&mut r, &multi_a),
        multi_sep,
        mutate_snp_indel(&mut r, &multi_b),
    ]
    .concat();
    assert_ne!(fwd_cassette.len(), fwd_target.len());
    assert_ne!(rev_cassette.len(), rev_target.len());

    // Shared 3.6 kb scrubbed flanking context (> `core_margin = 3_152`) around each indel-bearing
    // cassette plus scrubbed unique outer backbones so every plasmid pair shares an identical
    // trimmed Case 4B core without accidental background 15-mer collisions.
    let mut shared_flank_l = random_bases(&mut r, 3_600);
    let mut shared_flank_r = random_bases(&mut r, 3_600);
    scrub_main(&mut shared_flank_l);
    scrub_main(&mut shared_flank_r);
    let fwd_core = [shared_flank_l.clone(), fwd_cassette, shared_flank_r.clone()].concat();
    let rev_core = [shared_flank_l.clone(), rev_cassette, shared_flank_r.clone()].concat();
    let multi_core = [shared_flank_l, multi_cassette, shared_flank_r].concat();

    let mk_plasmid = |rng: &mut rand::rngs::StdRng, core: &[u8], l: usize, r_len: usize| {
        let mut left = random_bases(rng, l);
        let mut right = random_bases(rng, r_len);
        scrub_main(&mut left);
        scrub_main(&mut right);
        let mut seq = [left, core.to_vec(), right].concat();
        scrub_main(&mut seq[..l + 32]);
        let right_splice = l + core.len();
        scrub_main(&mut seq[right_splice - 32..]);
        seq
    };
    let entries_data = [
        ("fwd_rep", mk_plasmid(&mut r, &fwd_core, 200, 200)),
        ("fwd_f1", mk_plasmid(&mut r, &fwd_core, 12_000, 14_000)),
        ("fwd_f2", mk_plasmid(&mut r, &fwd_core, 16_000, 10_000)),
        ("fwd_f3", mk_plasmid(&mut r, &fwd_core, 18_400, 12_400)),
        ("rev_rep", mk_plasmid(&mut r, &rev_core, 200, 200)),
        ("rev_f1", mk_plasmid(&mut r, &rev_core, 12_000, 14_000)),
        ("rev_f2", mk_plasmid(&mut r, &rev_core, 16_000, 10_000)),
        ("rev_f3", mk_plasmid(&mut r, &rev_core, 18_400, 12_400)),
        ("mul_rep", mk_plasmid(&mut r, &multi_core, 200, 200)),
        ("mul_f1", mk_plasmid(&mut r, &multi_core, 12_000, 14_000)),
    ];
    let refs: Vec<(&str, &[u8])> = entries_data
        .iter()
        .map(|(n, s)| (*n, s.as_slice()))
        .collect();
    let shard = plasmids(directory.path(), &refs);

    let contigs = [("q_28kb", query_28kb.clone())];
    let dedup_cfg = ScreenConfig {
        flank: 8_192,
        dedup_windows: true,
        rule: DecisionRule {
            min_identity: 0.85,
            min_fragment_identity: 0.85,
            min_query_coverage: QueryCoverage::Bases(1_000),
            ..DecisionRule::default()
        },
        ..ScreenConfig::default()
    };
    let raw_cfg = ScreenConfig {
        dedup_windows: false,
        ..dedup_cfg.clone()
    };

    let (rep_d, sum_d) = screen(&shard, directory.path(), &contigs, &dedup_cfg);
    let (rep_r, sum_r) = screen(&shard, directory.path(), &contigs, &raw_cfg);
    assert_eq!(rep_d.len(), 10);
    assert_eq!(
        serde_json::to_string(&rep_d).unwrap(),
        serde_json::to_string(&rep_r).unwrap(),
        "indel-bearing forward/reverse/multi-chain mosaic Case 4B parity mismatch"
    );
    // Confirm indels actually occurred in the reported alignments across all groups.
    for entry in &rep_d {
        assert!(
            entry.insertions + entry.deletions > 0,
            "{} should have non-zero indels",
            entry.entry
        );
    }
    // 10 entries -> 3 group reps (1 forward single-chain, 1 reverse single-chain, 1 multi-chain
    // with 2 chains), so dedup must save at least 8 alignments (3+3+2)!
    assert!(
        sum_d.alignments + 8 <= sum_r.alignments,
        "expected indel-bearing Case 4B followers to be reused (dedup={} raw={})",
        sum_d.alignments,
        sum_r.alignments
    );

    // Directly verify `verify_trimmed_projection` returns `post_verified_trimmed == true` for all
    // three indel-bearing Case 4B groups (forward, reverse, and multi-chain)!
    let align_cfg = AlignStageConfig::default();
    let pq = PreparedQuery::new_for_walks(&query_28kb, false, &align_cfg, false).unwrap();
    let ws = AlignStageWorkspace::default();
    for (rep_idx, fol_idx, core_len, exp_chains) in [
        (0u32, 1u32, fwd_core.len() as u64, 1u64),
        (4u32, 5u32, rev_core.len() as u64, 1u64),
        (8u32, 9u32, multi_core.len() as u64, 2u64),
    ] {
        let rep_len = entries_data[rep_idx as usize].1.len() as u64;
        let fol_start = 12_000u64 - 4_000;
        let fol_end = 12_000u64 + core_len + 4_000;
        let cands = vec![
            LocatedCandidate {
                located: LocatedEntry {
                    entry: rep_idx,
                    coverage_bound: 3_000,
                    containment_estimate: 0.5,
                    alignment_windows: vec![ContigWindows {
                        contig: 0,
                        ranges: std::iter::once(0..rep_len).collect(),
                    }],
                },
                packed: shard.packed(rep_idx).unwrap(),
            },
            LocatedCandidate {
                located: LocatedEntry {
                    entry: fol_idx,
                    coverage_bound: 3_000,
                    containment_estimate: 0.5,
                    alignment_windows: vec![ContigWindows {
                        contig: 0,
                        ranges: std::iter::once(fol_start..fol_end).collect(),
                    }],
                },
                packed: shard.packed(fol_idx).unwrap(),
            },
        ];
        let plan = build_dedup_plan(&cands, &pq, &align_cfg, false, true, no_stop()).unwrap();
        assert_eq!(
            plan.groups.len(),
            1,
            "rep_idx={rep_idx} should form 1 group"
        );
        assert!(plan.params.core_margin < plan.params.m_static);
        assert!(plan.groups[0].any_trimmed);
        let rep = &plan.groups[0].rep;
        let (frags, work, limited) = entry_fragments(&EntryRequest {
            packed: &cands[rep.cand_index].packed,
            query: &pq,
            located: &cands[rep.cand_index].located,
            config: &align_cfg,
            rule: &dedup_cfg.rule,
            workspace: &ws,
            control: no_stop(),
        })
        .unwrap();
        assert_eq!(work.chains, exp_chains, "rep_idx={rep_idx}");
        let (verified, no_walks) = verify_trimmed_projection(
            &plan,
            &pq,
            rep,
            &cands[rep.cand_index].packed,
            &frags,
            &work,
            limited.as_ref(),
            true,
        )
        .unwrap();
        assert!(
            verified && no_walks,
            "rep_idx={rep_idx}: expected post_verified_trimmed=true and no_walks=true"
        );
    }

    // Also test an indel-bearing `min_anchors = 5` interleaved-diagonals counterexample where `C_1`
    // itself has internal anchor drift (not just zero drift), confirming `chain_anchor_slice`
    // rejects unsafe trimmed projection and preserves 100% parity with `dedup_windows = false`.
    let drift_dir = tempfile::tempdir().unwrap();
    let mut rd = rng(0xca55_013c);
    let mut q_drift = random_bases(&mut rd, 26_000);
    let q0 = 12_000usize;
    let mutate_every = |src: &[u8], step: usize| -> Vec<u8> {
        src.iter()
            .enumerate()
            .map(|(i, &b)| if i % step == step / 2 { flip(b) } else { b })
            .collect()
    };
    // A 21-mer of the least window order, as above, selected in both plasmids (asserted below).
    let mut best_23 = random_bases(&mut rd, 23);
    let mut best_order = u16::MAX;
    for _ in 0..200_000 {
        let cand = random_bases(&mut rd, 23);
        let order = crate::seeds::kmer_order(&cand[..21]);
        if order < best_order {
            best_order = order;
            best_23 = cand;
            if order == 0 {
                break;
            }
        }
    }
    q_drift[q0 + 500..q0 + 523].copy_from_slice(&best_23);

    let mut q15 = crate::FastSet::default();
    crate::seeds::kmers(&q_drift, 15, |km| {
        q15.insert(km.canonical());
    });
    let scrub_15 = |buf: &mut [u8]| {
        for _ in 0..4 {
            let mut hits = Vec::new();
            crate::seeds::kmers(buf, 15, |km| {
                if q15.contains(&km.canonical()) {
                    hits.push(km.position + 7);
                }
            });
            if hits.is_empty() {
                break;
            }
            for pos in hits {
                buf[pos] = flip(buf[pos]);
            }
        }
    };

    let c0_in_core = 3_152usize;
    let mut core = random_bases(&mut rd, c0_in_core + 2_440 + c0_in_core);
    let mut left_ext = mutate_every(&q_drift[q0 - 1_550..q0 + 500], 10);
    let last = left_ext.len() - 1;
    left_ext[last] = flip(left_ext[last]);
    core[c0_in_core - 1_650..c0_in_core + 400].copy_from_slice(&left_ext);
    scrub_15(&mut core);

    // Plant 9 strided anchors where `C_0` has 4 anchors (`rel_d = 0`) dropped by `min_anchors = 5`
    // and `C_1` has 5 anchors with a +12 bp insertion drift between anchor 5 and anchor 7.
    core[c0_in_core + 400..c0_in_core + 423].copy_from_slice(&best_23);
    core[c0_in_core + 399] = flip(q_drift[q0 + 499]);
    core[c0_in_core + 423] = flip(q_drift[q0 + 523]);
    for (c_off, q_off) in [
        (0usize, 0usize),
        (808, 808),
        (1_208, 1_308),
        (1_608, 1_608),
        (2_020, 2_108),
        (2_420, 2_420),
    ] {
        core[c0_in_core + c_off..c0_in_core + c_off + 15]
            .copy_from_slice(&q_drift[q0 + q_off..q0 + q_off + 15]);
        core[c0_in_core + c_off - 1] = flip(q_drift[q0 + q_off - 1]);
        core[c0_in_core + c_off + 15] = flip(q_drift[q0 + q_off + 15]);
    }
    let mut rep_l = random_bases(&mut rd, 48);
    let mut rep_r = random_bases(&mut rd, 48);
    scrub_15(&mut rep_l);
    scrub_15(&mut rep_r);
    let rep_seq = [rep_l, core.clone(), rep_r].concat();

    let mut outer_block = mutate_every(&q_drift[q0 - 7_400..q0 - 3_400], 10);
    scrub_15(&mut outer_block);
    let mut fol_l = random_bases(&mut rd, 8_000);
    let mut fol_mid = random_bases(&mut rd, 348);
    let mut fol_r = random_bases(&mut rd, 8_000);
    scrub_15(&mut fol_l);
    scrub_15(&mut fol_mid);
    scrub_15(&mut fol_r);
    let mut fol_seq = [fol_l, outer_block, fol_mid, core, fol_r].concat();
    scrub_15(&mut fol_seq[..15_500 - c0_in_core]);
    scrub_15(&mut fol_seq[15_500 + 2_440 + c0_in_core..]);

    assert!(planted_seed(&rep_seq, 48 + c0_in_core + 400));
    assert!(planted_seed(&fol_seq, 15_500 + 400));
    let drift_shard = plasmids(
        drift_dir.path(),
        &[("dc_rep", &rep_seq), ("dc_fol", &fol_seq)],
    );
    let mut d_align = AlignStageConfig::default();
    d_align.chains.min_anchors = 5;
    let d_cfg = ScreenConfig {
        flank: 8_192,
        dedup_windows: true,
        align: d_align,
        rule: DecisionRule {
            min_identity: 0.70,
            min_fragment_identity: 0.70,
            min_query_coverage: QueryCoverage::Bases(1_000),
            ..DecisionRule::default()
        },
        ..ScreenConfig::default()
    };
    let r_cfg = ScreenConfig {
        dedup_windows: false,
        ..d_cfg.clone()
    };
    let d_contigs = [("q_dc", q_drift)];
    let (dr_d, _) = screen(&drift_shard, drift_dir.path(), &d_contigs, &d_cfg);
    let (dr_r, _) = screen(&drift_shard, drift_dir.path(), &d_contigs, &r_cfg);
    assert_eq!(dr_d.len(), 2);
    assert_eq!(
        serde_json::to_string(&dr_d).unwrap(),
        serde_json::to_string(&dr_r).unwrap(),
        "drifting interleaved-diagonals Case 4B parity mismatch"
    );
    let cov_rep = dr_d
        .iter()
        .find(|e| e.entry == "dc_rep")
        .unwrap()
        .covered_bases;
    let cov_fol = dr_d
        .iter()
        .find(|e| e.entry == "dc_fol")
        .unwrap()
        .covered_bases;
    assert!(
        cov_fol > cov_rep + 1_000,
        "dc_fol must recover outer-flank block ({cov_fol} vs {cov_rep})"
    );
}

/// Verifies that exact indel-tolerant Case 4B (`find_anchors_in_subslice` + `chain_anchor_slice`)
/// succeeds and reuses followers even when random or repeated `a`-mers from the cassette occur
/// multiple times (`m.count >= 2`) elsewhere in the same assembly batch.
#[test]
fn dedup_indel_case4b_multi_occurrence_query_reused_and_parity() {
    use super::dedup::{LocatedCandidate, build_dedup_plan, verify_trimmed_projection};
    use crate::search::{
        AlignStageConfig, AlignStageWorkspace, ContigWindows, EntryRequest, LocatedEntry,
        PreparedQuery, entry_fragments,
    };

    let dir = tempfile::tempdir().unwrap();
    let mut r = rng(0xca55_024b);
    let cassette = random_bases(&mut r, 6_000);
    let shared_left = random_bases(&mut r, 3_600);
    let shared_right = random_bases(&mut r, 3_600);

    // Mutate cassette with both SNPs and indels so Pass 2's substitution-only fallback rejects it.
    let mut query_cassette = Vec::with_capacity(cassette.len() + 32);
    for (i, &b) in cassette.iter().enumerate() {
        if i == 1_200 || i == 3_600 {
            query_cassette.extend_from_slice(b"ACGTA");
        }
        if (2_400..2_404).contains(&i) {
            continue;
        }
        if i % 113 == 0 {
            query_cassette.push(match b {
                b'A' => b'C',
                b'C' => b'G',
                b'G' => b'T',
                _ => b'A',
            });
        } else {
            query_cassette.push(b);
        }
    }
    // Deliberately plant 20-bp copies of cassette k-mers inside a separate background contig in the
    // same batch so `m.count >= 2` on multiple strided anchor positions!
    let mut bg = random_bases(&mut r, 12_000);
    for slot in 0..8usize {
        let src_off = 500 + slot * 600;
        let dst_off = 1_000 + slot * 1_200;
        bg[dst_off..dst_off + 20].copy_from_slice(&cassette[src_off..src_off + 20]);
    }
    let hit_contig = [
        random_bases(&mut r, 2_000),
        query_cassette,
        random_bases(&mut r, 2_000),
    ]
    .concat();

    // 6 mosaic plasmids sharing `shared_left + cassette + shared_right` with distinct outer flanks.
    let entries: Vec<(String, Vec<u8>)> = (0..6usize)
        .map(|i| {
            let seq = [
                random_bases(&mut r, 5_000 + i * 300),
                shared_left.clone(),
                cassette.clone(),
                shared_right.clone(),
                random_bases(&mut r, 5_000 + i * 300),
            ]
            .concat();
            (format!("mos_multi_{i}"), seq)
        })
        .collect();
    let entry_refs: Vec<(&str, &[u8])> = entries
        .iter()
        .map(|(n, s)| (n.as_str(), s.as_slice()))
        .collect();
    let shard = plasmids(dir.path(), &entry_refs);

    let dedup_cfg = ScreenConfig {
        flank: 8_192,
        dedup_windows: true,
        rule: DecisionRule {
            min_identity: 0.85,
            min_fragment_identity: 0.85,
            min_query_coverage: QueryCoverage::Bases(1_000),
            ..DecisionRule::default()
        },
        ..ScreenConfig::default()
    };
    let raw_cfg = ScreenConfig {
        dedup_windows: false,
        ..dedup_cfg.clone()
    };
    let contigs = [("bg", bg.clone()), ("hit", hit_contig.clone())];
    let (res_d, sum_d) = screen(&shard, dir.path(), &contigs, &dedup_cfg);
    let (res_r, sum_r) = screen(&shard, dir.path(), &contigs, &raw_cfg);
    assert_eq!(res_d.len(), 6);
    assert_eq!(
        serde_json::to_string(&res_d).unwrap(),
        serde_json::to_string(&res_r).unwrap(),
        "multi-occurrence indel Case 4B parity mismatch"
    );
    assert!(
        sum_d.alignments + 4 <= sum_r.alignments,
        "expected >=4 followers reused despite multi-occurrence batch k-mers (dedup={} raw={})",
        sum_d.alignments,
        sum_r.alignments
    );

    // Directly assert `verify_trimmed_projection` returns `(true, true)` on the multi-occurrence batch.
    let batch_query = [bg, vec![b'N'; 64], hit_contig].concat();
    let align_cfg = AlignStageConfig::default();
    let pq = PreparedQuery::new_for_walks(&batch_query, false, &align_cfg, false).unwrap();
    let cands: Vec<LocatedCandidate> = (0..6u32)
        .map(|i| LocatedCandidate {
            located: LocatedEntry {
                entry: i,
                coverage_bound: 6_000,
                containment_estimate: 0.5,
                alignment_windows: vec![ContigWindows {
                    contig: 0,
                    ranges: std::iter::once(0..entries[i as usize].1.len() as u64).collect(),
                }],
            },
            packed: shard.packed(i).unwrap(),
        })
        .collect();
    let plan = build_dedup_plan(&cands, &pq, &align_cfg, false, true, no_stop()).unwrap();
    assert_eq!(plan.groups.len(), 1);
    assert!(plan.params.core_margin < plan.params.m_static);
    let rep = &plan.groups[0].rep;
    let ws = AlignStageWorkspace::default();
    let (frags, work, limited) = entry_fragments(&EntryRequest {
        packed: &cands[rep.cand_index].packed,
        query: &pq,
        located: &cands[rep.cand_index].located,
        config: &align_cfg,
        rule: &dedup_cfg.rule,
        workspace: &ws,
        control: no_stop(),
    })
    .unwrap();
    let (verified, no_walks) = verify_trimmed_projection(
        &plan,
        &pq,
        rep,
        &cands[rep.cand_index].packed,
        &frags,
        &work,
        limited.as_ref(),
        true,
    )
    .unwrap();
    assert!(verified && no_walks);
}

/// Regression test 4 (`keep_within_limits = true` on a multi-window candidate): `Collected::keeping_best`
/// uses `limit - limit / 8` and charges `HELD_BYTES` per fragment; dedup must match direct
/// `entry_fragments` bit-for-bit across tight fragment limits.
#[test]
fn dedup_keep_within_limits_multi_window_parity() {
    use super::dedup::{LocatedCandidate, build_dedup_plan};
    use crate::search::{AlignStageConfig, ContigWindows, LocatedEntry, PreparedQuery};

    let directory = tempfile::tempdir().unwrap();
    let mut r = rng(0xca55_0014);

    let seg_a = random_bases(&mut r, 3_000);
    let seg_b = random_bases(&mut r, 2_000);
    let seg_b_mut = with_substitutions(&mut r, &seg_b, 0.94);
    let seg_c = random_bases(&mut r, 2_500);
    let spacer1 = random_bases(&mut r, 22_000);
    let spacer2 = random_bases(&mut r, 22_000);

    let mw1 = [
        random_bases(&mut r, 5_000),
        seg_a.clone(),
        spacer1,
        seg_b_mut,
        random_bases(&mut r, 5_000),
    ]
    .concat();
    let mw2 = [
        random_bases(&mut r, 5_000),
        seg_a.clone(),
        spacer2,
        seg_c.clone(),
        random_bases(&mut r, 5_000),
    ]
    .concat();
    let shard = plasmids(
        directory.path(),
        &[("single_a", &seg_a), ("mw1", &mw1), ("mw2", &mw2)],
    );

    // Direct plan check: `keep_within_limits = true` forces direct execution for all candidates.
    let kwl_align = AlignStageConfig {
        keep_within_limits: true,
        ..AlignStageConfig::default()
    };
    let pq = PreparedQuery::new_for_walks(&seg_a, false, &kwl_align, false).unwrap();
    let cands = vec![
        LocatedCandidate {
            located: LocatedEntry {
                entry: 0,
                coverage_bound: 3_000,
                containment_estimate: 1.0,
                alignment_windows: vec![ContigWindows {
                    contig: 0,
                    ranges: std::iter::once(0..3_000).collect(),
                }],
            },
            packed: shard.packed(0).unwrap(),
        },
        LocatedCandidate {
            located: LocatedEntry {
                entry: 1,
                coverage_bound: 3_000,
                containment_estimate: 0.5,
                alignment_windows: vec![ContigWindows {
                    contig: 0,
                    ranges: vec![5_000..8_000, 30_000..32_000],
                }],
            },
            packed: shard.packed(1).unwrap(),
        },
    ];
    let plan = build_dedup_plan(&cands, &pq, &kwl_align, false, true, no_stop()).unwrap();
    assert!(plan.groups.is_empty());
    assert!(plan.direct_candidates.iter().all(|&d| d));

    // End-to-end parity across tight `max_fragment_bytes` thresholds in `Best::push`'s eviction zone.
    let contigs = [("qa", seg_a), ("qb", seg_b), ("qc", seg_c)];
    for max_frag_bytes in [200usize, 320, 480, 768, 2_048] {
        let mut dedup_cfg = ScreenConfig {
            flank: 4_096,
            dedup_windows: true,
            rule: DecisionRule {
                min_identity: 0.85,
                min_fragment_identity: 0.85,
                min_query_coverage: QueryCoverage::Bases(500),
                ..DecisionRule::default()
            },
            ..ScreenConfig::default()
        };
        dedup_cfg.align.keep_within_limits = true;
        dedup_cfg.align.max_fragment_bytes = max_frag_bytes;
        dedup_cfg.align.memory_budget = 0;
        let raw_cfg = ScreenConfig {
            dedup_windows: false,
            ..dedup_cfg.clone()
        };
        let (rep_d, sum_d) = screen(&shard, directory.path(), &contigs, &dedup_cfg);
        let (rep_r, sum_r) = screen(&shard, directory.path(), &contigs, &raw_cfg);
        assert_eq!(
            serde_json::to_string(&rep_d).unwrap(),
            serde_json::to_string(&rep_r).unwrap(),
            "keep_within_limits multi-window parity mismatch max_frag_bytes={max_frag_bytes}"
        );
        assert_eq!(sum_d.limited_entries, sum_r.limited_entries);
    }
}

/// Multi-contig entries hitting a fragment-byte limit reuse completed contigs across raises and
/// match the unconstrained output bit-for-bit.
#[test]
fn multi_contig_retry_reuses_completed_contigs() {
    let directory = tempfile::tempdir().unwrap();
    let mut r = rng(0x301);
    let c0 = random_bases(&mut r, 3_000);
    let c1 = random_bases(&mut r, 3_000);
    let shard = index_of(directory.path(), &[("multi", &[&c0, &c1])]);
    let contigs = [("a0", c0), ("a1", c1)];
    let (expected, _) = screen(&shard, directory.path(), &contigs, &ScreenConfig::default());
    assert_eq!(expected.len(), 2);

    let mut limited = ScreenConfig::default();
    limited.align.max_fragment_bytes = 1;
    limited.align.memory_budget = 1 << 40;
    let (actual, summary) = screen(&shard, directory.path(), &contigs, &limited);
    assert_eq!(summary.limited_entries, 0);
    assert_eq!(
        serde_json::to_string(&actual).unwrap(),
        serde_json::to_string(&expected).unwrap()
    );
}

#[test]
fn memory_admission_bounds_concurrent_raises() {
    use super::dedup::MemoryAdmission;
    use crate::search::SearchControl;
    use std::sync::Arc;
    use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};

    let admission = Arc::new(MemoryAdmission::new(100));
    let peak = Arc::new(AtomicU64::new(0));
    let active = Arc::new(AtomicU64::new(0));
    let stop = AtomicBool::new(false);
    std::thread::scope(|scope| {
        for _ in 0..4 {
            let admission = Arc::clone(&admission);
            let peak = Arc::clone(&peak);
            let active = Arc::clone(&active);
            let stop = &stop;
            scope.spawn(move || {
                let control = SearchControl {
                    deadline: None,
                    stop,
                };
                let permit = admission.acquire(60, control).unwrap().unwrap();
                assert_eq!(permit.bytes(), 60);
                let now = active.fetch_add(60, Ordering::SeqCst) + 60;
                peak.fetch_max(now, Ordering::SeqCst);
                std::thread::sleep(std::time::Duration::from_millis(15));
                active.fetch_sub(60, Ordering::SeqCst);
            });
        }
    });
    assert!(peak.load(Ordering::SeqCst) <= 100);
    assert_eq!(admission.in_use(), 0);

    // Waiting acquirer wakes promptly when `control.stop` is raised.
    let held = admission
        .acquire(
            80,
            SearchControl {
                deadline: None,
                stop: &stop,
            },
        )
        .unwrap()
        .unwrap();
    let cancel = Arc::new(AtomicBool::new(false));
    let waiter = std::thread::spawn({
        let admission = Arc::clone(&admission);
        let cancel = Arc::clone(&cancel);
        move || {
            let control = SearchControl {
                deadline: None,
                stop: &cancel,
            };
            admission.acquire(60, control).map(|_| ())
        }
    });
    std::thread::sleep(std::time::Duration::from_millis(10));
    cancel.store(true, Ordering::Relaxed);
    assert!(matches!(
        waiter.join().unwrap(),
        Err(crate::search::Stopped::Asked)
    ));
    drop(held);
    assert_eq!(admission.in_use(), 0);
}

/// Concurrent multi-assembly retries with tight `MemoryAdmission` inside `Screener::with_pool`
/// must run retries outside the Rayon pool without deadlocking and match unconstrained results.
#[test]
fn concurrent_retries_in_pool_do_not_deadlock() {
    use crate::search::SearchControl;
    use std::sync::atomic::AtomicBool;

    let directory = tempfile::tempdir().unwrap();
    let mut r = rng(0x317);
    let c0 = random_bases(&mut r, 3_000);
    let c1 = random_bases(&mut r, 3_000);
    let shard = index_of(directory.path(), &[("multi", &[&c0, &c1])]);
    let asm_paths: Vec<_> = (0..4)
        .map(|i| {
            let path = directory.path().join(format!("asm_{i}.fa"));
            let fasta = [b">a0\n".as_slice(), &c0, b"\n>a1\n", &c1, b"\n"].concat();
            std::fs::write(&path, fasta).unwrap();
            path
        })
        .collect();
    let (expected, _) = screen_path(&shard, &asm_paths[0], &ScreenConfig::default());
    assert_eq!(expected.len(), 2);

    // Small 2-thread pool with 4 concurrent feeder threads and a tight memory budget big enough
    // for only one raised retry at a time.
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(2)
        .build()
        .unwrap();
    let mut tight = ScreenConfig::default();
    tight.align.max_fragment_bytes = 1;
    let one_retry_footprint = tight.align.footprint(2);
    tight.align.memory_budget = one_retry_footprint + (1 << 20);
    let screener = Screener::new(&shard, tight).unwrap().with_pool(&pool);
    let stop = AtomicBool::new(false);

    let results: Vec<(Vec<ScreenEntry>, AssemblySummary)> = std::thread::scope(|scope| {
        let handles: Vec<_> = asm_paths
            .iter()
            .enumerate()
            .map(|(i, path)| {
                let screener = &screener;
                let stop = &stop;
                scope.spawn(move || {
                    let mut reported = Vec::new();
                    let control = SearchControl {
                        deadline: None,
                        stop,
                    };
                    let summary = screener
                        .screen_assembly(path, &format!("asm_{i}"), control, &mut |entry| {
                            reported.push(entry);
                            Ok(())
                        })
                        .unwrap();
                    (reported, summary)
                })
            })
            .collect();
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });
    for (reported, summary) in results {
        assert_eq!(summary.limited_entries, 0);
        assert_eq!(reported.len(), expected.len());
        for (a, b) in reported.iter().zip(&expected) {
            assert_eq!(a.entry, b.entry);
            assert_eq!(a.covered_bases, b.covered_bases);
            assert_eq!(a.matches, b.matches);
        }
    }
}

#[test]
fn acceptance_filter_preserves_raw_and_accepted_counts() {
    let directory = tempfile::tempdir().unwrap();
    let mut r = rng(0xacc1);
    let exact = random_bases(&mut r, 4_000);
    let mutated = with_substitutions(&mut r, &exact, 0.94);
    let shard = plasmids(
        directory.path(),
        &[("exact", &exact), ("divergent", &mutated)],
    );
    // Carrier contig holds `exact` embedded in a much longer background so contig share is ~0.25.
    let long_carrier = [
        &random_bases(&mut r, 6_000)[..],
        &exact,
        &random_bases(&mut r, 6_000),
    ]
    .concat();
    let contigs = [("carrier", long_carrier)];

    // Base screen accepts both `exact` and `divergent` at 0.90 identity.
    let base_cfg = ScreenConfig::new(DecisionRule {
        min_identity: 0.90,
        min_fragment_identity: 0.90,
        ..DecisionRule::default()
    });
    let (raw, raw_sum) = screen(&shard, directory.path(), &contigs, &base_cfg);
    assert_eq!(names(&raw), ["exact", "divergent"]);
    assert_eq!(raw_sum.raw_reported_entries, None);
    assert_eq!(raw_sum.filtered_entries, 0);

    // Pooled + per-fragment identity filter drops `divergent` while keeping `exact`.
    let id_cfg = ScreenConfig {
        accept: AcceptFilter {
            min_fragment_identity: Some(0.98),
            min_pooled_identity: Some(0.98),
            min_contig_share: None,
        },
        ..base_cfg.clone()
    };
    let (kept, sum) = screen(&shard, directory.path(), &contigs, &id_cfg);
    assert_eq!(names(&kept), ["exact"]);
    assert_eq!(sum.raw_reported_entries, Some(2));
    assert_eq!(sum.reported_entries, 1);
    assert_eq!(sum.filtered_entries, 1);

    // Contig share filter rejects both because carrier contig is 16 kb (aligned share ~0.25 < 0.5).
    let share_cfg = ScreenConfig {
        accept: AcceptFilter {
            min_contig_share: Some(0.5),
            ..AcceptFilter::default()
        },
        ..base_cfg
    };
    let (kept_share, sum_share) = screen(&shard, directory.path(), &contigs, &share_cfg);
    assert!(kept_share.is_empty());
    assert_eq!(sum_share.raw_reported_entries, Some(2));
    assert_eq!(sum_share.reported_entries, 0);
    assert_eq!(sum_share.filtered_entries, 2);
}

#[test]
fn acceptance_filter_exact_ratios_and_mosaic_rebuilding() {
    use super::records::ScreenContig;
    use crate::align::{Alignment, Interval, Strand, parse_cigar};
    use crate::decide::{Fragment, SelectedFragment};

    let make_frag = |contig: u32, q: (u64, u64), c: (u64, u64), cigar: &str, score: i32| {
        Fragment::new(
            contig,
            vec![Interval::new(q.0, q.1).unwrap()],
            Alignment {
                score,
                strand: Strand::Forward,
                query_interval: Interval::new(q.0, q.1).unwrap(),
                contig_interval: Interval::new(c.0, c.1).unwrap(),
                runs: parse_cigar(cigar).unwrap(),
            },
        )
    };

    // 1. Exact scaled integer boundary checks (55/100 at 0.55 and 243/300 at 0.81).
    for (matches, mismatches, len, limit) in [
        (55u64, 45u64, 100u64, 0.55f64),
        (56, 44, 100, 0.56),
        (67, 33, 100, 0.67),
        (68, 32, 100, 0.68),
        (243, 57, 300, 0.81),
    ] {
        let cigar = format!("{matches}={mismatches}X");
        let frag = make_frag(0, (0, len), (0, len), &cigar, matches as i32);
        let entry = ScreenEntry {
            kind: "entry",
            entry: "p".into(),
            entry_length: len,
            assembly: "a".into(),
            covered_bases: len,
            query_coverage: 1.0,
            identity: matches as f64 / len as f64,
            matches,
            substitutions: mismatches,
            insertions: 0,
            deletions: 0,
            contigs: vec![ScreenContig {
                id: 0,
                name: "c0".into(),
                length: len,
                aligned: len,
                identity: matches as f64 / len as f64,
                score: matches as f64 / len as f64,
                best_score: 1.0,
                entries: 1,
            }],
            primary: vec![SelectedFragment {
                new_bases: len,
                fragment: frag,
            }],
            alternatives: Vec::new(),
            gaps: Vec::new(),
        };
        let rule = DecisionRule {
            min_identity: limit,
            min_fragment_identity: limit,
            min_query_coverage: "0.5".parse().unwrap(),
            ..DecisionRule::default()
        };
        let filter = AcceptFilter {
            min_fragment_identity: Some(limit),
            min_pooled_identity: Some(limit),
            min_contig_share: Some(1.0),
        };
        assert!(
            filter.apply(entry, &rule).is_some(),
            "exact ratio {matches}/{len} must pass {limit}"
        );
    }

    // Exact contig-share boundary (55/100 at 0.55 and 243/300 at 0.81).
    for (aligned, contig_len, share) in [(55u64, 100u64, 0.55f64), (243, 300, 0.81)] {
        let frag = make_frag(0, (0, aligned), (0, aligned), &format!("{aligned}="), 100);
        let entry = ScreenEntry {
            kind: "entry",
            entry: "p".into(),
            entry_length: aligned,
            assembly: "a".into(),
            covered_bases: aligned,
            query_coverage: 1.0,
            identity: 1.0,
            matches: aligned,
            substitutions: 0,
            insertions: 0,
            deletions: 0,
            contigs: vec![ScreenContig {
                id: 0,
                name: "c0".into(),
                length: contig_len,
                aligned,
                identity: 1.0,
                score: aligned as f64 / contig_len as f64,
                best_score: 1.0,
                entries: 1,
            }],
            primary: vec![SelectedFragment {
                new_bases: aligned,
                fragment: frag,
            }],
            alternatives: Vec::new(),
            gaps: Vec::new(),
        };
        let filter = AcceptFilter {
            min_contig_share: Some(share),
            ..AcceptFilter::default()
        };
        assert!(filter.apply(entry, &DecisionRule::default()).is_some());
    }

    // 2. Dropped primary + surviving covering alternative promotes alternative into `primary`,
    // refreshes `contigs`, and keeps mosaic counts exact.
    let dropped_primary = make_frag(0, (0, 1_000), (0, 1_000), "1000=", 2_000);
    let surviving_alt = make_frag(1, (0, 1_000), (0, 1_000), "980=20X", 1_900);
    let promoted_entry = ScreenEntry {
        kind: "entry",
        entry: "p".into(),
        entry_length: 1_000,
        assembly: "a".into(),
        covered_bases: 1_000,
        query_coverage: 1.0,
        identity: 1.0,
        matches: 1_000,
        substitutions: 0,
        insertions: 0,
        deletions: 0,
        contigs: vec![
            ScreenContig {
                id: 0,
                name: "low_share".into(),
                length: 10_000,
                aligned: 1_000,
                identity: 1.0,
                score: 0.1,
                best_score: 0.1,
                entries: 1,
            },
            ScreenContig {
                id: 1,
                name: "pure".into(),
                length: 1_000,
                aligned: 1_000,
                identity: 0.98,
                score: 0.98,
                best_score: 0.98,
                entries: 1,
            },
        ],
        primary: vec![SelectedFragment {
            new_bases: 1_000,
            fragment: dropped_primary,
        }],
        alternatives: vec![surviving_alt],
        gaps: Vec::new(),
    };
    let share_filter = AcceptFilter {
        min_contig_share: Some(0.5),
        ..AcceptFilter::default()
    };
    let rebuilt = share_filter
        .apply(promoted_entry, &DecisionRule::default())
        .expect("surviving alternative should be promoted to primary");
    assert_eq!(rebuilt.primary.len(), 1);
    assert!(rebuilt.alternatives.is_empty());
    assert_eq!(rebuilt.primary[0].fragment.contig_index, 1);
    assert_eq!(rebuilt.primary[0].new_bases, 1_000);
    assert_eq!(
        (
            rebuilt.covered_bases,
            rebuilt.matches,
            rebuilt.substitutions
        ),
        (1_000, 980, 20)
    );
    assert_eq!(rebuilt.contigs.len(), 1);
    assert_eq!(rebuilt.contigs[0].id, 1);
    assert!((rebuilt.contigs[0].identity - 0.98).abs() < 1e-12);
    assert!((rebuilt.contigs[0].score - 0.98).abs() < 1e-12);

    // 3. Per-contig `min_pooled_identity` drops weak contig even when overall pooled identity
    // passes, AND surviving multi-copy alternatives do not double-count mosaic matches.
    let copy_a = make_frag(0, (0, 1_000), (0, 1_000), "1000=", 2_000);
    let copy_b = make_frag(0, (0, 1_000), (1_000, 2_000), "990=10X", 1_950);
    let weak_contig_frag = make_frag(1, (0, 200), (0, 200), "160=40X", 200);
    let multi_entry = ScreenEntry {
        kind: "entry",
        entry: "p".into(),
        entry_length: 1_000,
        assembly: "a".into(),
        covered_bases: 1_000,
        query_coverage: 1.0,
        identity: 1.0,
        matches: 1_000,
        substitutions: 0,
        insertions: 0,
        deletions: 0,
        contigs: vec![
            ScreenContig {
                id: 0,
                name: "tandem".into(),
                length: 2_000,
                aligned: 2_000,
                identity: 0.995,
                score: 0.995,
                best_score: 0.995,
                entries: 1,
            },
            ScreenContig {
                id: 1,
                name: "weak".into(),
                length: 200,
                aligned: 200,
                identity: 0.8,
                score: 0.8,
                best_score: 0.8,
                entries: 1,
            },
        ],
        primary: vec![SelectedFragment {
            new_bases: 1_000,
            fragment: copy_a,
        }],
        alternatives: vec![copy_b, weak_contig_frag],
        gaps: Vec::new(),
    };
    let pooled_filter = AcceptFilter {
        min_pooled_identity: Some(0.95),
        ..AcceptFilter::default()
    };
    let rebuilt_multi = pooled_filter
        .apply(multi_entry, &DecisionRule::default())
        .expect("tandem contig should survive while weak contig is dropped");
    assert_eq!(rebuilt_multi.contigs.len(), 1);
    assert_eq!(rebuilt_multi.contigs[0].id, 0);
    assert_eq!(rebuilt_multi.primary.len(), 1);
    assert_eq!(rebuilt_multi.alternatives.len(), 1);
    // Mosaic counts only the primary non-overlapping coverage (1000 matches, NOT 1990).
    assert_eq!(
        (
            rebuilt_multi.covered_bases,
            rebuilt_multi.matches,
            rebuilt_multi.substitutions
        ),
        (1_000, 1_000, 0)
    );
}

/// Realistic multi-Mbp bacterial assembly test (1.6 Mbp single batch) where random stray 15-mer
/// matches hit every unique outer flank of a mosaic plasmid family (both forward and reverse
/// strands), causing raw `BatchBounds::find_hit_bounds` to fail to trim flanks while
/// chain-isolated flank dedup trims both flanks, verifies `(true, true)`, reuses followers, and
/// produces 100% byte-identical output to `dedup_windows = false`.
#[test]
fn dedup_chain_isolated_flanks_multi_mbp_bacterial_batch_reused_and_parity() {
    use super::dedup::{LocatedCandidate, build_dedup_plan, verify_trimmed_projection};
    use crate::search::{
        AlignStageConfig, AlignStageWorkspace, ContigWindows, EntryRequest, LocatedEntry,
        PreparedQuery, entry_fragments,
    };

    let dir = tempfile::tempdir().unwrap();
    let mut r = rng(0x1600_4a01);

    let cassette_fwd = random_bases(&mut r, 6_000);
    let shared_left_fwd = random_bases(&mut r, 3_600);
    let shared_right_fwd = random_bases(&mut r, 3_600);

    let cassette_rev = random_bases(&mut r, 6_000);
    let shared_left_rev = random_bases(&mut r, 3_600);
    let shared_right_rev = random_bases(&mut r, 3_600);

    let mutate_indel = |src: &[u8]| -> Vec<u8> {
        let mut out = Vec::with_capacity(src.len() + 32);
        for (i, &b) in src.iter().enumerate() {
            if i == 1_200 || i == 3_800 {
                out.extend_from_slice(b"ACGTA");
            }
            if (2_500..2_504).contains(&i) {
                continue;
            }
            if i % 109 == 0 {
                out.push(match b {
                    b'A' => b'C',
                    b'C' => b'G',
                    b'G' => b'T',
                    _ => b'A',
                });
            } else {
                out.push(b);
            }
        }
        out
    };

    // 1.56 Mbp of bacterial background contigs plus forward and reverse indel-bearing cassette
    // contigs inside one 1.6 Mbp batch (< MAX_KMER_SET_QUERY_BASES = 2 MiB).
    let bg0 = random_bases(&mut r, 520_000);
    let bg1 = random_bases(&mut r, 520_000);
    let bg2 = random_bases(&mut r, 520_000);
    let hit_fwd = [
        random_bases(&mut r, 2_000),
        mutate_indel(&cassette_fwd),
        random_bases(&mut r, 2_000),
    ]
    .concat();
    let hit_rev = [
        random_bases(&mut r, 2_000),
        reverse_complement(&mutate_indel(&cassette_rev)),
        random_bases(&mut r, 2_000),
    ]
    .concat();

    // 6 forward mosaic plasmids and 6 reverse mosaic plasmids with unique 9-10.5 kb outer flanks.
    let mut entries: Vec<(String, Vec<u8>)> = Vec::with_capacity(12);
    for i in 0..6usize {
        let seq = [
            random_bases(&mut r, 9_000 + i * 300),
            shared_left_fwd.clone(),
            cassette_fwd.clone(),
            shared_right_fwd.clone(),
            random_bases(&mut r, 9_000 + i * 300),
        ]
        .concat();
        entries.push((format!("mos_fwd_{i}"), seq));
    }
    for i in 0..6usize {
        let seq = [
            random_bases(&mut r, 9_000 + i * 300),
            shared_left_rev.clone(),
            cassette_rev.clone(),
            shared_right_rev.clone(),
            random_bases(&mut r, 9_000 + i * 300),
        ]
        .concat();
        entries.push((format!("mos_rev_{i}"), seq));
    }
    let entry_refs: Vec<(&str, &[u8])> = entries
        .iter()
        .map(|(name, seq)| (name.as_str(), seq.as_slice()))
        .collect();
    let shard = plasmids(dir.path(), &entry_refs);

    let dedup_cfg = ScreenConfig {
        batch_bases: 2_000_000,
        flank: 8_192,
        dedup_windows: true,
        rule: DecisionRule {
            min_identity: 0.85,
            min_fragment_identity: 0.85,
            min_query_coverage: QueryCoverage::Bases(1_000),
            ..DecisionRule::default()
        },
        ..ScreenConfig::default()
    };
    let raw_cfg = ScreenConfig {
        dedup_windows: false,
        ..dedup_cfg.clone()
    };

    // White-box check on the exact 1.6 Mbp batch query: raw `find_hit_bounds` hits random stray
    // 15-mers in the outer flanks, yet chain-isolated `build_dedup_plan` groups both families and
    // `verify_trimmed_projection` returns `(true, true)`.
    let spacer = vec![b'N'; 64];
    let batch_query = [
        bg0.as_slice(),
        &spacer,
        &bg1,
        &spacer,
        &bg2,
        &spacer,
        &hit_fwd,
        &spacer,
        &hit_rev,
    ]
    .concat();
    assert!(batch_query.len() > 1_550_000 && batch_query.len() < (2 << 20));
    let align_cfg = AlignStageConfig::default();
    let pq = PreparedQuery::new_for_walks(&batch_query, false, &align_cfg, false).unwrap();
    let cands: Vec<LocatedCandidate> = (0..12u32)
        .map(|i| LocatedCandidate {
            located: LocatedEntry {
                entry: i,
                coverage_bound: 6_000,
                containment_estimate: 0.3,
                alignment_windows: vec![ContigWindows {
                    contig: 0,
                    ranges: std::iter::once(0..entries[i as usize].1.len() as u64).collect(),
                }],
            },
            packed: shard.packed(i).unwrap(),
        })
        .collect();
    let plan = build_dedup_plan(&cands, &pq, &align_cfg, false, true, no_stop()).unwrap();
    let bounds = plan.bounds.as_ref().expect("batch fits BatchBounds");
    let core_margin = plan.params.core_margin as usize;
    assert!(plan.params.core_margin < plan.params.m_static);

    // Confirm raw `find_hit_bounds` fails to trim flanks due to random background 15-mer noise.
    let mut raw_untrimmed_flanks = 0usize;
    for (_, seq) in &entries {
        let (hit_lo, hit_hi) = bounds.find_hit_bounds(&pq, seq).expect("window has hits");
        if hit_lo < core_margin || seq.len() - hit_hi < core_margin {
            raw_untrimmed_flanks += 1;
        }
    }
    assert_eq!(
        raw_untrimmed_flanks, 12,
        "expected random 15-mer noise in outer flanks on 1.6 Mbp batch"
    );

    assert_eq!(
        plan.groups.len(),
        2,
        "chain-isolated dedup must group both 6-member families"
    );
    let ws = AlignStageWorkspace::default();
    let mut total_followers = 0usize;
    for group in &plan.groups {
        assert!(
            group.followers.len() >= 4,
            "expected >=4 followers per 6-member family on 1.6 Mbp batch, got {}",
            group.followers.len()
        );
        total_followers += group.followers.len();
        assert!(group.any_chain_isolated);
        assert!(group.rep.chain_isolated);
        assert!(
            group.rep.outer_noise_anchors > 0
                || group.followers.iter().any(|f| f.outer_noise_anchors > 0),
            "expected isolated outer noise strided anchors"
        );
        let rep = &group.rep;
        let (frags, work, limited) = entry_fragments(&EntryRequest {
            packed: &cands[rep.cand_index].packed,
            query: &pq,
            located: &cands[rep.cand_index].located,
            config: &align_cfg,
            rule: &dedup_cfg.rule,
            workspace: &ws,
            control: no_stop(),
        })
        .unwrap();
        let (verified, no_walks) = verify_trimmed_projection(
            &plan,
            &pq,
            rep,
            &cands[rep.cand_index].packed,
            &frags,
            &work,
            limited.as_ref(),
            true,
        )
        .unwrap();
        assert!(verified && no_walks, "expected verified=(true, true)");
    }
    assert!(
        total_followers >= 9,
        "expected >=9/10 followers grouped on 1.6 Mbp batch, got {total_followers}"
    );

    // End-to-end screening parity and follower reuse check.
    let contigs = [
        ("bg0", bg0),
        ("bg1", bg1),
        ("bg2", bg2),
        ("hit_fwd", hit_fwd),
        ("hit_rev", hit_rev),
    ];
    let (res_d, sum_d) = screen(&shard, dir.path(), &contigs, &dedup_cfg);
    let (res_r, sum_r) = screen(&shard, dir.path(), &contigs, &raw_cfg);
    assert_eq!(res_d.len(), 12);
    assert_eq!(
        serde_json::to_string(&res_d).unwrap(),
        serde_json::to_string(&res_r).unwrap(),
        "chain-isolated multi-Mbp dedup parity mismatch"
    );
    assert!(
        sum_d.alignments + 8 <= sum_r.alignments,
        "expected >=8 followers reused on 1.6 Mbp batch (dedup={} raw={})",
        sum_d.alignments,
        sum_r.alignments
    );
}

/// Adversarial counterexample: when a follower's outer flank contains TWO linkable anchors
/// within `max_gap` in both contig and query (able to form a chain when `min_anchors = 2` and
/// `min_score = 25`), chain-isolated flank dedup must NOT trim past them and must preserve 100%
/// bit-identical output against `dedup_windows = false`.
#[test]
fn dedup_chain_isolated_adversarial_linkable_outer_anchors_preserved() {
    use super::dedup::{LocatedCandidate, build_dedup_plan};
    use crate::search::{AlignStageConfig, ContigWindows, LocatedEntry, PreparedQuery};

    let dir = tempfile::tempdir().unwrap();
    let mut r = rng(0xad7e_25a1);

    let cassette = random_bases(&mut r, 5_000);
    let shared_left = random_bases(&mut r, 3_600);
    let shared_right = random_bases(&mut r, 3_600);

    // Build a 300 kb background contig and a hit contig carrying both `outer_target` (so Stage 1
    // retains `outer_target` in the batch query via `cassette`'s seeds) and `cassette`.
    let bg = random_bases(&mut r, 300_000);
    let outer_target = random_bases(&mut r, 1_200);
    let hit = [
        outer_target.clone(),
        random_bases(&mut r, 2_000),
        cassette.clone(),
        random_bases(&mut r, 2_000),
    ]
    .concat();

    // `rep` carries isolated non-linkable 15-mers from distant positions of `bg` in its outer
    // flanks so raw `find_hit_bounds` cannot trim it while chain-isolated dedup trims both flanks.
    let mut rep_left = random_bases(&mut r, 9_000);
    let mut rep_right = random_bases(&mut r, 9_000);
    rep_left[200..215].copy_from_slice(&bg[10_000..10_015]);
    rep_right[8_600..8_615].copy_from_slice(&bg[250_000..250_015]);
    let rep_seq = [
        rep_left,
        shared_left.clone(),
        cassette.clone(),
        shared_right.clone(),
        rep_right,
    ]
    .concat();

    // `fol_pair` shares the exact same `shared_left + cassette + shared_right` core, AND plants
    // two strided 15-mers from `outer_target` separated by 200 bp in BOTH contig and query
    // (strided positions 4_000 and 4_200, inside Stage-2 `flank = 12_000` around `cassette` at
    // 12_600..17_600 while well outside `rep`'s trimmed core `9_448..20_752`, matching
    // `outer_target[100..115]` and `outer_target[300..315]`, with intermediate high-identity bases
    // so the 2-anchor chain yields a real alignment when `min_anchors = 2, min_score = 25` ->
    // `lowest = 25 - 6 = 19 > 15 = a`).
    let mut fol_left = random_bases(&mut r, 9_000);
    let mut fol_right = random_bases(&mut r, 9_000);
    fol_right[8_600..8_615].copy_from_slice(&bg[260_000..260_015]);
    let mut island = outer_target[100..315].to_vec();
    // Mutate every 10th interior base outside the two 15-mer anchor ends so ONLY the two exact
    // 15-mer anchors at offsets 4_000 and 4_200 survive as strided anchors (a minimal 2-anchor pair!).
    for pos in (16..198).step_by(10) {
        island[pos] = match island[pos] {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        };
    }
    fol_left[4_000..4_215].copy_from_slice(&island);
    let fol_pair_seq = [
        fol_left,
        shared_left.clone(),
        cassette.clone(),
        shared_right.clone(),
        fol_right,
    ]
    .concat();

    // Also include a third plasmid `fol_clean` with only isolated noise in its outer flanks to
    // confirm `rep` and `fol_clean` DO group while `fol_pair` stays unmerged!
    let mut clean_left = random_bases(&mut r, 9_300);
    let mut clean_right = random_bases(&mut r, 9_300);
    clean_left[160..175].copy_from_slice(&bg[40_000..40_015]);
    clean_right[8_900..8_915].copy_from_slice(&bg[210_000..210_015]);
    let fol_clean_seq = [clean_left, shared_left, cassette, shared_right, clean_right].concat();

    let shard = plasmids(
        dir.path(),
        &[
            ("rep", &rep_seq),
            ("fol_pair", &fol_pair_seq),
            ("fol_clean", &fol_clean_seq),
        ],
    );

    let mut align_cfg = AlignStageConfig::default();
    align_cfg.chains.min_anchors = 2;
    align_cfg.chains.min_score = 25;

    let spacer = vec![b'N'; 64];
    let batch_query = [bg.as_slice(), &spacer, &hit].concat();
    let pq = PreparedQuery::new_for_walks(&batch_query, false, &align_cfg, false).unwrap();
    let seqs = [&rep_seq, &fol_pair_seq, &fol_clean_seq];
    let cands: Vec<LocatedCandidate> = (0..3u32)
        .map(|i| LocatedCandidate {
            located: LocatedEntry {
                entry: i,
                coverage_bound: 5_000,
                containment_estimate: 0.3,
                alignment_windows: vec![ContigWindows {
                    contig: 0,
                    ranges: std::iter::once(0..seqs[i as usize].len() as u64).collect(),
                }],
            },
            packed: shard.packed(i).unwrap(),
        })
        .collect();
    let plan = build_dedup_plan(&cands, &pq, &align_cfg, false, true, no_stop()).unwrap();
    assert!(plan.params.allow_isolated_flanks);
    // `rep` (0) and `fol_clean` (2) share the trimmed core; `fol_pair` (1) MUST NOT trim past
    // its linkable pair at `[400..615]` and MUST remain outside their group.
    assert_eq!(plan.groups.len(), 1);
    let grp = &plan.groups[0];
    let mut members = vec![grp.rep.cand_index];
    members.extend(grp.followers.iter().map(|f| f.cand_index));
    members.sort_unstable();
    assert_eq!(
        members,
        vec![0, 2],
        "fol_pair with two linkable outer anchors must not merge into rep's trimmed group"
    );
    assert!(
        plan.direct_candidates[1],
        "fol_pair must execute independently without trimming past its linkable outer anchors"
    );

    // End-to-end bit-identical parity and confirmation that `fol_pair` recovers the outer island.
    let dedup_cfg = ScreenConfig {
        batch_bases: 500_000,
        flank: 12_000,
        dedup_windows: true,
        align: align_cfg,
        rule: DecisionRule {
            min_identity: 0.80,
            min_fragment_identity: 0.80,
            min_query_coverage: QueryCoverage::Bases(1_000),
            ..DecisionRule::default()
        },
        ..ScreenConfig::default()
    };
    let raw_cfg = ScreenConfig {
        dedup_windows: false,
        ..dedup_cfg.clone()
    };
    let contigs = [("bg", bg), ("hit", hit)];
    let (res_d, _) = screen(&shard, dir.path(), &contigs, &dedup_cfg);
    let (res_r, _) = screen(&shard, dir.path(), &contigs, &raw_cfg);
    assert_eq!(res_d.len(), 3);
    assert_eq!(
        serde_json::to_string(&res_d).unwrap(),
        serde_json::to_string(&res_r).unwrap(),
        "adversarial linkable outer anchors parity mismatch"
    );
    let cov_rep = res_d
        .iter()
        .find(|e| e.entry == "rep")
        .unwrap()
        .covered_bases;
    let cov_pair = res_d
        .iter()
        .find(|e| e.entry == "fol_pair")
        .unwrap()
        .covered_bases;
    assert!(
        cov_pair >= cov_rep + 150,
        "fol_pair must preserve the two-anchor outer-flank alignment ({cov_pair} vs {cov_rep})"
    );
}

/// Verifies that windows with only isolated non-linkable stray `a`-mers (so raw
/// `BatchBounds::find_hit_bounds` returns `Some`) are classified as `WindowPlan::Empty` by
/// chain-isolated scanning and match `dedup_windows = false` bit-for-bit.
#[test]
fn dedup_chain_isolated_zero_linkable_window_skipped_with_exact_parity() {
    use super::dedup::{LocatedCandidate, WindowPlan, build_dedup_plan};
    use crate::search::{AlignStageConfig, ContigWindows, LocatedEntry, PreparedQuery};

    let dir = tempfile::tempdir().unwrap();
    let mut r = rng(0x0011_4c00);

    let bg = random_bases(&mut r, 250_000);
    let cassette = random_bases(&mut r, 4_000);

    // Multi-window entry: window 0 holds `cassette`; window 1 holds only isolated stray 15-mers
    // drawn from distant positions of `bg` (> 50 kb apart in query so zero pairs are linkable).
    let mut noise_win = random_bases(&mut r, 6_000);
    for slot in 0..4usize {
        let dst = 400 + slot * 1_200;
        let src = 10_000 + slot * 60_000;
        noise_win[dst..dst + 15].copy_from_slice(&bg[src..src + 15]);
    }
    let entry_seq = [
        random_bases(&mut r, 2_000),
        cassette.clone(),
        random_bases(&mut r, 25_000),
        noise_win.clone(),
        random_bases(&mut r, 2_000),
    ]
    .concat();
    let shard = plasmids(dir.path(), &[("multi", &entry_seq)]);

    let spacer = vec![b'N'; 64];
    let batch_query = [bg.as_slice(), &spacer, &cassette].concat();
    let align_cfg = AlignStageConfig::default();
    let pq = PreparedQuery::new_for_walks(&batch_query, false, &align_cfg, false).unwrap();
    let noise_start = 2_000 + 4_000 + 25_000;
    let cands = vec![LocatedCandidate {
        located: LocatedEntry {
            entry: 0,
            coverage_bound: 4_000,
            containment_estimate: 0.5,
            alignment_windows: vec![ContigWindows {
                contig: 0,
                ranges: vec![
                    0..(2_000 + 4_000 + 2_000),
                    noise_start..(noise_start + noise_win.len() as u64),
                ],
            }],
        },
        packed: shard.packed(0).unwrap(),
    }];
    let plan = build_dedup_plan(&cands, &pq, &align_cfg, false, true, no_stop()).unwrap();
    let bounds = plan.bounds.as_ref().unwrap();
    assert!(
        bounds.find_hit_bounds(&pq, &noise_win).is_some(),
        "raw find_hit_bounds must see the planted stray 15-mers"
    );
    assert!(!plan.direct_candidates[0]);
    assert!(
        matches!(plan.candidate_windows[0][0][1], WindowPlan::Empty),
        "zero-linkable-anchor window must be classified as WindowPlan::Empty"
    );

    let dedup_cfg = ScreenConfig {
        batch_bases: 500_000,
        flank: 4_096,
        dedup_windows: true,
        rule: DecisionRule {
            min_identity: 0.85,
            min_fragment_identity: 0.85,
            min_query_coverage: QueryCoverage::Bases(1_000),
            ..DecisionRule::default()
        },
        ..ScreenConfig::default()
    };
    let raw_cfg = ScreenConfig {
        dedup_windows: false,
        ..dedup_cfg.clone()
    };
    let contigs = [("bg", bg), ("cassette", cassette)];
    let (res_d, _) = screen(&shard, dir.path(), &contigs, &dedup_cfg);
    let (res_r, _) = screen(&shard, dir.path(), &contigs, &raw_cfg);
    assert_eq!(res_d.len(), 1);
    assert_eq!(
        serde_json::to_string(&res_d).unwrap(),
        serde_json::to_string(&res_r).unwrap()
    );
}

/// Reuse caps decide only what is shared: none, halfway, those of 0.11, from the budget and huge
/// caps report the same over both strands, a multi-contig entry, twins, a cassette whose windows
/// grow, a plasmid over a batch cut, a closest margin and retries.
#[test]
fn caps_same_report() {
    use super::dedup::ReuseCaps;

    let directory = tempfile::tempdir().unwrap();
    let mut r = rng(0x0c12);
    let first = random_bases(&mut r, 3_000);
    let twin = random_bases(&mut r, 4_000);
    let cassette = random_bases(&mut r, 3_000);
    let carrier_a = [
        &random_bases(&mut r, 5_000)[..],
        &cassette,
        &random_bases(&mut r, 5_000),
    ]
    .concat();
    let carrier_b = [
        &random_bases(&mut r, 8_000)[..],
        &cassette,
        &random_bases(&mut r, 4_000),
    ]
    .concat();
    let (pair_first, pair_second) = (random_bases(&mut r, 3_000), random_bases(&mut r, 2_000));
    let plasmid = random_bases(&mut r, 6_000);
    let cousin = with_substitutions(&mut r, &plasmid, 0.996);
    let border = random_bases(&mut r, 4_000);
    let shard = index_of(
        directory.path(),
        &[
            ("first", &[&first]),
            ("twin_a", &[&twin]),
            ("twin_b", &[&twin]),
            ("carrier_a", &[&carrier_a]),
            ("carrier_b", &[&carrier_b]),
            ("pair", &[&pair_first, &pair_second]),
            ("plasmid", &[&plasmid]),
            ("cousin", &[&cousin]),
            ("border", &[&border]),
        ],
    );
    let long = [
        &random_bases(&mut r, 3_000)[..],
        &border,
        &random_bases(&mut r, 5_000),
    ]
    .concat();
    let contigs = [
        ("forward", first[200..1_800].to_vec()),
        ("reverse", reverse_complement(&first[1_900..2_900])),
        ("twin", twin.clone()),
        ("rev_cassette", reverse_complement(&cassette)),
        ("pair_copy", pair_second.clone()),
        ("plasmid", plasmid.clone()),
        ("long", long),
    ];
    let path = write_assembly(directory.path(), &contigs);
    let base = ScreenConfig {
        flank: 600,
        batch_bases: 5_000,
        rule: DecisionRule {
            min_query_coverage: "0.2".parse().unwrap(),
            ..DecisionRule::default()
        },
        ..ScreenConfig::default()
    };
    let closest = ScreenConfig {
        closest_margin: Some(0.001),
        ..base.clone()
    };
    let mut retry = base.clone();
    retry.align.max_fragment_bytes = 1;
    retry.align.memory_budget = 1 << 40;
    let caps = [
        Some(ReuseCaps {
            rep_cores: 0,
            anchors: 0,
            chains: 0,
        }),
        Some(ReuseCaps {
            rep_cores: 2_000,
            anchors: 4_096,
            chains: 4_096,
        }),
        Some(ReuseCaps::default()),
        None,
        Some(ReuseCaps {
            rep_cores: 1 << 30,
            anchors: 1 << 32,
            chains: 1 << 28,
        }),
    ];
    let run = |config: &ScreenConfig, caps: Option<ReuseCaps>| {
        let mut screener = Screener::new(&shard, config.clone()).unwrap();
        if let Some(caps) = caps {
            screener = screener.with_reuse(caps);
        }
        let mut reported = Vec::new();
        let summary = screener
            .screen_assembly(&path, "assembly", no_stop(), &mut |report| {
                reported.push(report);
                Ok(())
            })
            .unwrap();
        (reported, summary)
    };
    for (label, config) in [("base", &base), ("closest", &closest), ("retry", &retry)] {
        let (expected, summary) = run(config, caps[0]);
        assert!(summary.batches >= 3, "{label}: {summary:?}");
        assert_eq!(summary.limited_entries, 0, "{label}");
        let reported = names(&expected);
        for name in ["first", "twin_a", "twin_b", "pair/c1", "plasmid", "border"] {
            assert!(
                reported.iter().any(|found| found == name),
                "{label}: {reported:?}"
            );
        }
        assert!(
            reported.iter().any(|found| found.starts_with("carrier")),
            "{label}"
        );
        let first = &expected[reported.iter().position(|found| found == "first").unwrap()];
        assert!(placed(first).iter().any(|place| place.5 == Strand::Reverse));
        let json = serde_json::to_string(&expected).unwrap();
        let mut alignments = Vec::new();
        for caps in &caps[1..] {
            let (found, other) = run(config, *caps);
            assert_eq!(
                serde_json::to_string(&found).unwrap(),
                json,
                "{label} {caps:?}"
            );
            assert_eq!(other.fragments, summary.fragments, "{label} {caps:?}");
            assert_eq!(other.aligned_entries, summary.aligned_entries, "{label}");
            alignments.push(other.alignments);
        }
        // Shared windows are aligned once, so the reuse did take place. Retries align every
        // entry that passed a limit on its own.
        assert!(
            label == "retry" || alignments[1] < summary.alignments,
            "{label}: {} {alignments:?}",
            summary.alignments
        );
    }
    let cousin = names(&run(&base, None).0);
    assert!(cousin.iter().any(|found| found == "cousin"), "{cousin:?}");
    let closest = names(&run(&closest, None).0);
    assert!(
        !closest.iter().any(|found| found == "cousin"),
        "{closest:?}"
    );
}
