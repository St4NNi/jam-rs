//! End-to-end tests of the screen on small generated entries and assemblies.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::*;
use crate::align::{Strand, format_cigar};
use crate::decide::{Fragment, QueryCoverage};
use crate::index::{EntryInput, Shard, build_shard};
use crate::seeds::reverse_complement;
use crate::test_support::{build_options, no_stop, random_bases, rng, with_substitutions};
use std::path::Path;

#[test]
fn low_complexity_walks_off_by_default() {
    assert!(!ScreenConfig::default().low_complexity_walks);
}

/// An index with one entry per item, each a list of contigs.
pub(super) fn index_of(directory: &Path, entries: &[(&str, &[&[u8]])]) -> Shard {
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
    let options = build_options(directory, 2);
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
        &random_bases(&mut rng(0x104), 4_000),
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

    let read_gz = |path: &Path| {
        use std::io::Read;
        let mut s = String::new();
        flate2::read::MultiGzDecoder::new(std::fs::File::open(path).unwrap())
            .read_to_string(&mut s)
            .unwrap();
        s
    };
    assert_eq!(
        read_gz(&dir_retained.join("assembly.gz")),
        read_gz(&dir_fallback.join("assembly.gz"))
    );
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
    use super::dedup::{LocatedCandidate, build_dedup_groups_with_cap};
    use crate::search::{ContigWindows, LocatedEntry, SearchControl};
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

    // Uncapped groups both duplicate pairs (2 representatives, 2 followers).
    let grouped = build_dedup_groups_with_cap(&candidates, true, 16_384, control).unwrap();
    assert_eq!(grouped.len(), 2);
    assert_eq!(grouped[0].members.len(), 1);
    assert_eq!(grouped[1].members.len(), 1);

    // Cap allowing only one 2 kb representative keeps the first pair deduplicated and falls back
    // to singleton groups for the second pair without losing any candidate.
    let capped = build_dedup_groups_with_cap(&candidates, true, 2_000, control).unwrap();
    assert_eq!(capped.len(), 3);
    assert_eq!(capped[0].members.len(), 1);
    assert!(capped[1].members.is_empty());
    assert!(capped[2].members.is_empty());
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
