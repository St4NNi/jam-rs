//! Agreement tests for affine-gap WFA against the exact DP reference.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::*;
use crate::align::cigar::counts;
use crate::align::kernel::endpoints::{EndpointWorkspace, PathEnd, affine_path};
use crate::align::{bases_match, format_cigar};
use crate::test_support::{random_bases, rng};
use rand::RngExt;

#[test]
fn split_matches_band() {
    let config = AlignmentConfig::default();
    let points: Vec<_> = (128..10_128).step_by(1000).map(|row| (row, row)).collect();
    let probe = WfaProbe {
        left: 128,
        right: 128,
        cap: 512,
        anchor: Some(&points),
        guide: &[],
    };
    let mut query = vec![b'N'; 10_256];
    query[128..10_128].copy_from_slice(&random_bases(&mut rng(564), 10_000));
    let mut workspace = AlignmentWorkspace::default();
    for changes in [0, 50, 200] {
        let mut contig = query.clone();
        for offset in 0..changes {
            let at = 128 + 80 % (10_000 / changes) + offset * (10_000 / changes);
            contig[at] = if query[at] == b'A' { b'C' } else { b'A' };
        }
        let actual = workspace
            .split_alignment(&query, &contig, config, probe)
            .unwrap_or_else(|| panic!("unexpected fallback for {changes} substitutions"));
        let expected = workspace.align_raw(&query, &contig, config).unwrap();
        assert_eq!(actual.query_interval, expected.query_interval);
        assert_eq!(actual.contig_interval, expected.contig_interval);
        assert_eq!((actual.score, actual.runs), (expected.score, expected.runs));
    }
    let repeat = vec![b'A'; query.len()];
    assert!(
        workspace
            .split_alignment(&repeat, &repeat, config, probe)
            .is_none()
    );
}

#[test]
fn pinned_edits_agree() {
    let mut random = rng(8631);
    let config = AlignmentConfig::default();
    let mut workspace = AlignmentWorkspace::default();
    for flank in [128, 512] {
        for change in [-4isize, -1, 1, 4] {
            let mut query = random_bases(&mut random, 2048 + 2 * flank);
            let middle = &mut query[flank..flank + 2048];
            middle[240..280].fill(b'A');
            middle[736..780].copy_from_slice(&b"AT".repeat(22));
            let mut contig = query.clone();
            let target = &mut contig[flank..flank + 2048];
            for at in [1120, 1121, 1122, 1320, 1321, 1660, 1671] {
                target[at] = if target[at] == b'A' { b'C' } else { b'A' };
            }
            let at = flank + 760;
            contig.splice(at..at, *b"AT");
            let at = flank + 260;
            if change > 0 {
                contig.splice(at..at, std::iter::repeat_n(b'A', change as usize));
            } else {
                contig.drain(at..at + change.unsigned_abs());
            }
            let points = [0, 512, 1024, 1536, 2032].map(|offset| {
                let row = flank + offset;
                let shift = match offset {
                    0 => 0,
                    512 => change,
                    _ => change + 2,
                };
                (row, row.checked_add_signed(shift).unwrap())
            });
            let probe = WfaProbe {
                left: flank,
                right: flank,
                cap: 0,
                anchor: Some(&points),
                guide: &[],
            };
            let actual = workspace
                .split_alignment(&query, &contig, config, probe)
                .unwrap_or_else(|| panic!("fallback at {flank} with shift {change}"));
            let expected = AlignmentWorkspace::scalar()
                .align_raw(&query, &contig, config)
                .unwrap();
            assert_eq!(actual.query_interval, expected.query_interval);
            assert_eq!(actual.contig_interval, expected.contig_interval);
            assert_eq!((actual.score, actual.runs), (expected.score, expected.runs));
        }
    }
}

#[test]
fn all_pair_edits() {
    let query = random_bases(&mut rng(716), 512);
    let mut workspace = AlignmentWorkspace::default();
    let config = AlignmentConfig::default();
    for &first in b"ACGT" {
        for &second in b"ACGT" {
            let mut contig = query.clone();
            contig.splice(247..247, [first, second]);
            for (query, target) in [(&query, &contig), (&contig, &query)] {
                let points = [(0, 0), (query.len() - 15, target.len() - 15)];
                let probe = WfaProbe {
                    left: 0,
                    right: 0,
                    cap: 0,
                    anchor: Some(&points),
                    guide: &[],
                };
                let actual = workspace
                    .split_alignment(query, target, config, probe)
                    .unwrap();
                let expected = workspace.align_raw(query, target, config).unwrap();
                assert_eq!(actual.query_interval, expected.query_interval);
                assert_eq!(actual.contig_interval, expected.contig_interval);
                assert_eq!((actual.score, actual.runs), (expected.score, expected.runs));
            }
        }
    }
}

#[test]
fn split_rejects_uncertainty() {
    let query = random_bases(&mut rng(182), 1024);
    let mut contig = query.clone();
    contig.splice(420..420, [b'A'; 6]);
    contig.drain(680..686);
    let mut workspace = AlignmentWorkspace::default();
    let probe = WfaProbe {
        left: 0,
        right: 0,
        cap: 0,
        anchor: Some(&[(128, 128), (1000, 1000)]),
        guide: &[],
    };
    let config = AlignmentConfig::default();
    assert!(
        workspace
            .split_alignment(&query, &contig, config, probe)
            .is_some()
    );
    for config in [
        AlignmentConfig {
            band_width: 5,
            ..config
        },
        AlignmentConfig {
            max_cells: 128,
            ..config
        },
        AlignmentConfig {
            gap_extend_score: 0,
            ..config
        },
    ] {
        assert!(
            workspace
                .split_alignment(&query, &contig, config, probe)
                .is_none()
        );
    }
    contig[..12].copy_from_slice(&query[24..36].to_ascii_lowercase());
    assert!(
        workspace
            .split_alignment(&query, &contig, config, probe)
            .is_none()
    );
}

#[test]
fn dense_probe_finishes() {
    let config = AlignmentConfig::default();
    let query = random_bases(&mut rng(176), 1000);
    let probe = WfaProbe {
        cap: 512,
        left: 0,
        right: 0,
        anchor: None,
        guide: &[],
    };
    let mut workspace = AlignmentWorkspace::default();
    for changes in [4, 8, 12] {
        let mut contig = query.clone();
        for index in 0..changes {
            let at = 10 + index * 1000 / changes;
            contig[at] = if query[at] == b'A' { b'C' } else { b'A' };
        }
        let actual = wfa_local_fast(
            &mut workspace.wfa,
            &query,
            &contig,
            config,
            probe.penalty(query.len(), config),
            196_608,
            true,
        )
        .unwrap()
        .unwrap();
        let expected = workspace.align_raw(&query, &contig, config).unwrap();
        assert_eq!(actual.query_interval, expected.query_interval);
        assert_eq!(actual.contig_interval, expected.contig_interval);
        assert_eq!((actual.score, actual.runs), (expected.score, expected.runs));
    }
}

fn verify_runs(query: &[u8], contig: &[u8], runs: &[EditRun], config: AlignmentConfig) -> i32 {
    let (mut qi, mut ci, mut score) = (0usize, 0usize, 0i32);
    let mut previous: Option<EditOperation> = None;
    for run in runs {
        let operation = run.operation();
        let length = run.length();
        assert!(length > 0);
        match operation {
            EditOperation::Match => {
                for _ in 0..length {
                    assert!(bases_match(query[qi], contig[ci]));
                    (qi, ci) = (qi + 1, ci + 1);
                }
                score += config.match_score * length as i32;
            }
            EditOperation::Substitution => {
                for _ in 0..length {
                    assert!(!bases_match(query[qi], contig[ci]));
                    (qi, ci) = (qi + 1, ci + 1);
                }
                score += config.mismatch_score * length as i32;
            }
            EditOperation::Insertion => {
                qi += length as usize;
                let open = if previous == Some(operation) {
                    0
                } else {
                    config.gap_open_score
                };
                score += open + config.gap_extend_score * length as i32;
            }
            EditOperation::Deletion => {
                ci += length as usize;
                let open = if previous == Some(operation) {
                    0
                } else {
                    config.gap_open_score
                };
                score += open + config.gap_extend_score * length as i32;
            }
        }
        previous = Some(operation);
    }
    assert_eq!((qi, ci), (query.len(), contig.len()));
    score
}

fn assert_agrees(
    wfa_ws: &mut WfaWorkspace,
    dp_ws: &mut EndpointWorkspace,
    query: &[u8],
    contig: &[u8],
    config: AlignmentConfig,
    max_penalty: i32,
    expect_hit: bool,
) -> bool {
    let dp = affine_path(dp_ws, query, contig, config, PathEnd::Corner).unwrap();
    let wfa = wfa_global(wfa_ws, query, contig, config, max_penalty, 1 << 20).unwrap();
    if expect_hit {
        let path = wfa.unwrap_or_else(|| {
            panic!(
                "expected WFA hit for q={} c={} cfg={config:?} dp={}",
                String::from_utf8_lossy(query),
                String::from_utf8_lossy(contig),
                format_cigar(&dp.runs),
            )
        });
        assert_eq!(
            (path.score, &path.runs),
            (dp.score, &dp.runs),
            "wfa={} dp={}",
            format_cigar(&path.runs),
            format_cigar(&dp.runs)
        );
        assert_eq!(verify_runs(query, contig, &path.runs, config), path.score);
        assert_eq!(counts(&path.runs).query_bases(), query.len() as u64);
        assert_eq!(counts(&path.runs).contig_bases(), contig.len() as u64);
        true
    } else if let Some(path) = wfa {
        assert_eq!(
            (path.score, &path.runs),
            (dp.score, &dp.runs),
            "wfa={} dp={}",
            format_cigar(&path.runs),
            format_cigar(&dp.runs)
        );
        assert_eq!(verify_runs(query, contig, &path.runs, config), path.score);
        assert_eq!(counts(&path.runs).query_bases(), query.len() as u64);
        assert_eq!(counts(&path.runs).contig_bases(), contig.len() as u64);
        true
    } else {
        false
    }
}

#[test]
fn wfa_global_matches_affine_path_randomized() {
    let mut generator = rng(0x57fa_2026);
    let (mut wfa_ws, mut dp_ws) = (WfaWorkspace::default(), EndpointWorkspace::default());
    let configs = [
        AlignmentConfig::default(),
        AlignmentConfig {
            match_score: 1,
            mismatch_score: -1,
            gap_open_score: -2,
            gap_extend_score: -1,
            ..AlignmentConfig::default()
        },
        AlignmentConfig {
            match_score: 3,
            mismatch_score: -4,
            gap_open_score: 0,
            gap_extend_score: -2,
            ..AlignmentConfig::default()
        },
        AlignmentConfig {
            match_score: 2,
            mismatch_score: -8,
            gap_open_score: -1,
            gap_extend_score: -1,
            ..AlignmentConfig::default()
        },
    ];

    for config in configs {
        let sub_beats_indels = config.mismatch_score > 2 * config.gap_open();
        for (q, c, expect_hit) in [
            (&b""[..], &b""[..], true),
            (b"ACGT", b"", true),
            (b"", b"TGCA", true),
            (b"acgtACGT", b"ACGTacgt", true),
            (b"AANNA", b"AANNA", sub_beats_indels),
            (b"TTTTGGGG", b"TTTTACGGGG", config.gap_open_score < 0),
            (b"ACGTTGC", b"ACGATAGC", false),
            (b"AAAAAA", b"AAAAAAAAA", false),
            (b"GGGAAAAGGG", b"GGGAAAAAGGG", false),
        ] {
            assert_agrees(&mut wfa_ws, &mut dp_ws, q, c, config, 200, expect_hit);
        }
    }

    let mut wfa_hits = 0usize;
    for case in 0..400u64 {
        let config = configs[case as usize % configs.len()];
        let len = generator.random_range(1..140usize);
        let mut query: Vec<u8> = if case % 5 == 0 {
            let unit = [b"A".as_slice(), b"AT", b"GGA"][case as usize % 3];
            unit.iter().copied().cycle().take(len).collect()
        } else {
            random_bases(&mut generator, len)
        };
        if case % 11 == 0 {
            let at = generator.random_range(0..query.len());
            query[at] = b'N';
        }
        let mut contig = if case % 7 == 0 {
            let clen = generator.random_range(1..120usize);
            random_bases(&mut generator, clen)
        } else {
            let mut mutated = Vec::with_capacity(len + 16);
            let rate = [10u32, 40, 120, 250][case as usize % 4];
            for &base in &query {
                let roll = generator.random_range(0..1000u32);
                if roll < rate {
                    mutated.push(b"ACGT"[generator.random_range(0..4)]);
                } else if roll < rate + rate / 4 {
                    // Delete query base.
                } else if roll < rate + rate / 2 {
                    let extra = generator.random_range(1..=6usize);
                    mutated.push(base);
                    mutated.extend(random_bases(&mut generator, extra));
                } else {
                    mutated.push(base);
                }
            }
            mutated
        };
        if case % 13 == 0 {
            contig.make_ascii_lowercase();
        }
        if assert_agrees(
            &mut wfa_ws,
            &mut dp_ws,
            &query,
            &contig,
            config,
            1200,
            false,
        ) {
            wfa_hits += 1;
        }
    }
    assert!(
        wfa_hits > 80,
        "expected unambiguous WFA hits, got {wfa_hits}"
    );

    wfa_ws.reset();
    let a = random_bases(&mut generator, 200);
    let b = random_bases(&mut generator, 200);
    assert!(
        wfa_global(&mut wfa_ws, &a, &b, AlignmentConfig::default(), 20, 1 << 16)
            .unwrap()
            .is_none()
    );
    assert!(wfa_ws.held_bytes() <= WfaWorkspace::budget_bytes(200, 20, 1 << 16));
}

#[test]
fn wfa_global_regression_tie_parity() {
    let mut generator = rng(0x610b_a101);
    let (mut wfa_ws, mut dp_ws) = (WfaWorkspace::default(), EndpointWorkspace::default());
    let config = AlignmentConfig::default();

    // Concrete tie counterexample: equal optimal score -19 has divergent run identities.
    let q = b"TGGTCTGTCACA";
    let c = b"ACCCTGAGTCG";
    let dp = affine_path(&mut dp_ws, q, c, config, PathEnd::Corner).unwrap();
    assert_eq!(dp.score, -19);
    assert_eq!(format_cigar(&dp.runs), "1I3X3=3X1=1X");
    assert_agrees(&mut wfa_ws, &mut dp_ws, q, c, config, 200, false);

    // 2,000 random default-config pairs covering short ties, repeats, and high-identity pieces.
    let mut hits = 0usize;
    for case in 0..2_000usize {
        let len = match case % 5 {
            0 => generator.random_range(1..20),
            1 => generator.random_range(10..40),
            _ => generator.random_range(20..120),
        };
        let query: Vec<u8> = if case % 9 == 0 {
            let mlen = generator.random_range(1..=4usize);
            let motif = random_bases(&mut generator, mlen);
            motif.iter().copied().cycle().take(len).collect()
        } else {
            random_bases(&mut generator, len)
        };
        let contig: Vec<u8> = match case % 4 {
            0 => {
                let clen = generator.random_range(1..len + 8);
                random_bases(&mut generator, clen)
            }
            _ => {
                let mut mutated = Vec::with_capacity(len + 8);
                let rate = [0u32, 15, 60, 180][case % 4];
                for &base in &query {
                    let roll = generator.random_range(0..1000u32);
                    if roll < rate {
                        mutated.push(b"ACGT"[generator.random_range(0..4)]);
                    } else if roll < rate + rate / 4 {
                        // Delete query base.
                    } else if roll < rate + rate / 2 {
                        let extra = generator.random_range(1..=4usize);
                        mutated.push(base);
                        mutated.extend(random_bases(&mut generator, extra));
                    } else {
                        mutated.push(base);
                    }
                }
                mutated
            }
        };
        if assert_agrees(&mut wfa_ws, &mut dp_ws, &query, &contig, config, 400, false) {
            hits += 1;
        }
    }
    assert!(
        hits > 500,
        "expected substantial WFA global hits, got {hits}"
    );
}

#[test]
fn wfa_local_matches_scalar_and_avx2() {
    use super::super::{AlignmentInput, AlignmentWorkspace, Strand};
    use crate::align::format_cigar;

    let mut generator = rng(0x10ca_1dfa);
    let configs = [
        AlignmentConfig::default(),
        AlignmentConfig {
            match_score: 1,
            mismatch_score: -1,
            gap_open_score: -1,
            gap_extend_score: -1,
            band_width: 32,
            ..AlignmentConfig::default()
        },
        AlignmentConfig {
            match_score: 4,
            mismatch_score: -6,
            gap_open_score: -10,
            gap_extend_score: -2,
            band_width: 64,
            ..AlignmentConfig::default()
        },
        AlignmentConfig {
            match_score: 3,
            mismatch_score: -2,
            gap_open_score: 0,
            gap_extend_score: -1,
            band_width: 24,
            ..AlignmentConfig::default()
        },
    ];
    let mut wfa_ws = WfaWorkspace::default();
    let mut scalar_ws = AlignmentWorkspace::scalar();
    let mut avx2_ws = AlignmentWorkspace::default();
    let mut fast_ws = AlignmentWorkspace::default();
    let mut wfa_hits = 0usize;

    for case in 0..1_200usize {
        let base_cfg = configs[case % configs.len()];
        let band_width = [1, 4, 16, 48, 128][case % 5];
        let mut query = match case % 7 {
            0 => {
                // Homopolymer stress with flanking anchors.
                let mut seq = random_bases(&mut generator, 25);
                seq.extend(std::iter::repeat_n(b'A', 20));
                seq.extend(random_bases(&mut generator, 25));
                seq.extend(std::iter::repeat_n(b'C', 15));
                seq.extend(random_bases(&mut generator, 25));
                seq
            }
            1 => {
                // Tandem repeat stress.
                let mut seq = random_bases(&mut generator, 20);
                seq.extend(b"AGT".repeat(25));
                seq.extend(random_bases(&mut generator, 20));
                seq
            }
            2 => {
                let mut seq = random_bases(&mut generator, 90);
                for pos in (case % 9..seq.len()).step_by(17) {
                    seq[pos] = b'N';
                }
                seq
            }
            _ => {
                let len = match case % 5 {
                    0 => generator.random_range(12..64),
                    1 => generator.random_range(64..180),
                    2 => generator.random_range(180..400),
                    _ => generator.random_range(40..160),
                };
                random_bases(&mut generator, len)
            }
        };
        let mut contig = Vec::new();
        let left_flank = if case % 3 == 0 {
            generator.random_range(0..=32)
        } else {
            0
        };
        contig.extend(random_bases(&mut generator, left_flank));
        let rate = match case % 6 {
            0 => 0u32,
            1 => 5,
            2 => 15,
            3 => 30,
            4 => 60,
            _ => 120,
        };
        for &base in &query {
            let roll = generator.random_range(0..1000u32);
            if roll < rate {
                let others: Vec<u8> = b"ACGT".iter().copied().filter(|&b| b != base).collect();
                contig.push(others[generator.random_range(0..others.len())]);
            } else if roll < rate + rate / 3 {
                // Query insertion (omit from contig).
            } else if roll < rate + 2 * (rate / 3) {
                contig.push(base);
                let extra = generator.random_range(1..=4usize);
                contig.extend(random_bases(&mut generator, extra));
            } else {
                contig.push(base);
            }
        }
        if case % 4 == 0 {
            let right_flank = generator.random_range(0..=32);
            contig.extend(random_bases(&mut generator, right_flank));
        }
        if case % 11 == 0 {
            query.make_ascii_lowercase();
        }
        if contig.is_empty() {
            contig.push(b'A');
        }
        let diagonal_offset = left_flank as i64 + (case as i64 % 5 - 2);
        let config = AlignmentConfig {
            band_width,
            diagonal_offset,
            ..base_cfg
        };

        let expected = scalar_ws.align_raw(&query, &contig, config);
        if let Some(got) = wfa_local(&mut wfa_ws, &query, &contig, config, 256, 1 << 18).unwrap() {
            wfa_hits += 1;
            let expected = expected.expect("wfa_local returned alignment when scalar returned err");
            assert_eq!(
                (
                    got.score,
                    got.query_interval,
                    got.contig_interval,
                    &got.runs
                ),
                (
                    expected.score,
                    expected.query_interval,
                    expected.contig_interval,
                    &expected.runs
                ),
                "case {case} cfg {config:?} got={} exp={}",
                format_cigar(&got.runs),
                format_cigar(&expected.runs),
            );
        }

        if case < 200 {
            for strand in [Strand::Forward, Strand::Reverse] {
                let input = AlignmentInput {
                    query: &query,
                    query_offset: 13,
                    contig: &contig,
                    contig_offset: 29,
                };
                let fast = fast_ws.align_fast(input, strand, config);
                let scalar = scalar_ws.align(input, strand, config);
                let avx2 = avx2_ws.align(input, strand, config);
                assert_eq!(fast, scalar, "fast vs scalar case {case} {strand:?}");
                assert_eq!(fast, avx2, "fast vs avx2 case {case} {strand:?}");
            }
        }
    }
    assert!(wfa_hits > 450, "expected many WFA hits, got {wfa_hits}");

    // High-identity 2,000 bp flanked alignments matching chain_alignment geometry.
    let mut long_hits = 0usize;
    for case in 0..20usize {
        let query = random_bases(&mut generator, 2_000);
        let flank = random_bases(&mut generator, 64);
        let mut copy = query.clone();
        for _ in 0..(case % 15) {
            let at = generator.random_range(10..copy.len() - 10);
            copy[at] = if copy[at] == b'A' { b'C' } else { b'A' };
        }
        let contig = [flank.as_slice(), copy.as_slice(), flank.as_slice()].concat();
        let config = AlignmentConfig {
            diagonal_offset: 64,
            ..AlignmentConfig::default()
        };
        let got = wfa_local(&mut wfa_ws, &query, &contig, config, 256, 1 << 18)
            .unwrap()
            .expect("high-identity long chain should hit WFA");
        long_hits += 1;
        let expected = scalar_ws.align_raw(&query, &contig, config).unwrap();
        assert_eq!(
            (
                got.score,
                got.query_interval,
                got.contig_interval,
                &got.runs
            ),
            (
                expected.score,
                expected.query_interval,
                expected.contig_interval,
                &expected.runs
            )
        );
    }
    assert_eq!(long_hits, 20);
}

#[test]
fn wfa_local_regression_pruning_and_tandem_indels() {
    use super::super::{AlignmentInput, AlignmentWorkspace, Strand};

    let mut wfa_ws = WfaWorkspace::default();
    let mut scalar_ws = AlignmentWorkspace::scalar();
    let mut avx2_ws = AlignmentWorkspace::default();
    let mut fast_ws = AlignmentWorkspace::default();

    // Counterexample 1: floor/ceil band-bound crossing with match_score >= 3 must not break early.
    let cfg_pruning = AlignmentConfig {
        match_score: 3,
        mismatch_score: -2,
        gap_open_score: 0,
        gap_extend_score: -1,
        band_width: 10,
        diagonal_offset: 0,
        ..AlignmentConfig::default()
    };
    let mut q1 = b"AC".to_vec();
    q1.extend(std::iter::repeat_n(b'A', 60));
    q1.extend_from_slice(b"TT");
    let c1 = vec![b'A'; 60];
    let dp1 = scalar_ws.align_raw(&q1, &c1, cfg_pruning).unwrap();
    assert_eq!(
        (dp1.score, dp1.query_interval, dp1.contig_interval),
        (180, (2, 62), (0, 60))
    );
    assert_eq!(format_cigar(&dp1.runs), "60=");
    let got1 = wfa_local(&mut wfa_ws, &q1, &c1, cfg_pruning, 256, 1 << 18)
        .unwrap()
        .expect("exact match at diagonal -2 should hit WFA");
    assert_eq!(
        (
            got1.score,
            got1.query_interval,
            got1.contig_interval,
            &got1.runs
        ),
        (
            dp1.score,
            dp1.query_interval,
            dp1.contig_interval,
            &dp1.runs
        )
    );
    let inp1 = AlignmentInput {
        query: &q1,
        query_offset: 0,
        contig: &c1,
        contig_offset: 0,
    };
    assert_eq!(
        fast_ws
            .align_fast(inp1, Strand::Forward, cfg_pruning)
            .unwrap(),
        avx2_ws.align(inp1, Strand::Forward, cfg_pruning).unwrap()
    );

    // Negative-only band (`k_hi < 0`) must advance past `s = 0` when `best.score == 0`.
    let cfg_neg = AlignmentConfig {
        band_width: 3,
        diagonal_offset: -5,
        ..AlignmentConfig::default()
    };
    let q_neg = [b"TTTTT".as_slice(), &b"ACGT".repeat(16)].concat();
    let c_neg = b"ACGT".repeat(16);
    let dp_neg = scalar_ws.align_raw(&q_neg, &c_neg, cfg_neg).unwrap();
    let got_neg = wfa_local(&mut wfa_ws, &q_neg, &c_neg, cfg_neg, 256, 1 << 18)
        .unwrap()
        .expect("negative-only band exact match should hit WFA");
    assert_eq!(
        (
            got_neg.score,
            got_neg.query_interval,
            got_neg.contig_interval,
            &got_neg.runs
        ),
        (
            dp_neg.score,
            dp_neg.query_interval,
            dp_neg.contig_interval,
            &dp_neg.runs
        )
    );

    // Counterexample 2: shiftable tandem-repeat insertion must fall back to DP rather than
    // left-shifting past an equal-score shorter-indel start.
    let cfg_def = AlignmentConfig::default();
    let q2 = [b"TAGAG".as_slice(), &b"AGC".repeat(5), &b"TTCG".repeat(15)].concat();
    let c2 = [b"TAGAG".as_slice(), &b"AGC".repeat(4), &b"TTCG".repeat(15)].concat();
    let dp2 = scalar_ws.align_raw(&q2, &c2, cfg_def).unwrap();
    assert_eq!(
        (dp2.score, dp2.query_interval, dp2.contig_interval),
        (146, (3, 80), (1, 77))
    );
    assert_eq!(format_cigar(&dp2.runs), "4=1I72=");
    if let Some(got2) = wfa_local(&mut wfa_ws, &q2, &c2, cfg_def, 256, 1 << 18).unwrap() {
        assert_eq!(
            (
                got2.score,
                got2.query_interval,
                got2.contig_interval,
                &got2.runs
            ),
            (
                dp2.score,
                dp2.query_interval,
                dp2.contig_interval,
                &dp2.runs
            )
        );
    }
    let inp2 = AlignmentInput {
        query: &q2,
        query_offset: 0,
        contig: &c2,
        contig_offset: 0,
    };
    assert_eq!(
        fast_ws.align_fast(inp2, Strand::Forward, cfg_def).unwrap(),
        scalar_ws.align(inp2, Strand::Forward, cfg_def).unwrap()
    );
    assert_eq!(
        fast_ws.align_fast(inp2, Strand::Forward, cfg_def).unwrap(),
        avx2_ws.align(inp2, Strand::Forward, cfg_def).unwrap()
    );

    // Randomized tandem/repeat indel stress under AlignmentConfig::default().
    let mut generator = rng(0x7a4d_e311);
    for case in 0..400usize {
        let prefix_len = generator.random_range(2..12usize);
        let prefix = random_bases(&mut generator, prefix_len);
        let motif_len = generator.random_range(1..=5usize);
        let motif = random_bases(&mut generator, motif_len);
        let reps_q: usize = generator.random_range(3..10usize);
        let delta: usize = generator.random_range(1..=2usize);
        let reps_c = if case % 2 == 0 {
            reps_q.saturating_sub(delta)
        } else {
            reps_q + delta
        };
        let suffix_len = generator.random_range(40..90usize);
        let suffix = random_bases(&mut generator, suffix_len);
        let q = [prefix.as_slice(), &motif.repeat(reps_q), suffix.as_slice()].concat();
        let c = [prefix.as_slice(), &motif.repeat(reps_c), suffix.as_slice()].concat();
        let expected = scalar_ws.align_raw(&q, &c, cfg_def).unwrap();
        if let Some(got) = wfa_local(&mut wfa_ws, &q, &c, cfg_def, 256, 1 << 18).unwrap() {
            assert_eq!(
                (
                    got.score,
                    got.query_interval,
                    got.contig_interval,
                    &got.runs
                ),
                (
                    expected.score,
                    expected.query_interval,
                    expected.contig_interval,
                    &expected.runs
                ),
                "tandem case {case}: got={} exp={}",
                format_cigar(&got.runs),
                format_cigar(&expected.runs)
            );
        }
        let inp = AlignmentInput {
            query: &q,
            query_offset: 5,
            contig: &c,
            contig_offset: 11,
        };
        assert_eq!(
            fast_ws.align_fast(inp, Strand::Forward, cfg_def).unwrap(),
            scalar_ws.align(inp, Strand::Forward, cfg_def).unwrap(),
            "tandem fast vs scalar case {case}"
        );
    }
}

#[test]
fn align_fast_high_identity_chain_parity() {
    use super::super::{AlignmentInput, AlignmentWorkspace, Strand};
    use crate::test_support::with_substitutions;

    let mut generator = rng(0x9995_c4a1);
    let mut fast_ws = AlignmentWorkspace::default();
    let mut dp_ws = AlignmentWorkspace::default();
    let config = AlignmentConfig {
        diagonal_offset: 64,
        ..AlignmentConfig::default()
    };

    for &len in &[256usize, 2_000, 8_000] {
        let query = random_bases(&mut generator, len);
        let flank_l = random_bases(&mut generator, 64);
        let flank_r = random_bases(&mut generator, 64);
        for &identity in &[0.95f64, 0.97, 0.985, 0.995, 0.999] {
            let mut copy = with_substitutions(&mut generator, &query, identity);
            if identity >= 0.98 && len >= 2_000 {
                // Inject one small indel in the middle to test gapped high-identity chains too.
                copy.insert(len / 2, b'G');
            }
            let contig = [flank_l.as_slice(), copy.as_slice(), flank_r.as_slice()].concat();
            let input = AlignmentInput {
                query: &query,
                query_offset: 0,
                contig: &contig,
                contig_offset: 0,
            };
            let fast = fast_ws.align_fast(input, Strand::Forward, config).unwrap();
            let dp = dp_ws.align(input, Strand::Forward, config).unwrap();
            assert_eq!(fast, dp, "len {len} identity {identity}");
        }
    }
}

#[test]
fn wfa_avx2_transitions_match_scalar_and_dp_wide_wavefronts() {
    use super::super::AlignmentWorkspace;

    let mut generator = rng(0x57fa_a7c2);
    let (mut wfa_avx2, mut wfa_scalar) = (WfaWorkspace::default(), WfaWorkspace::default());
    let mut dp_ws = EndpointWorkspace::default();
    let mut banded_ws = AlignmentWorkspace::scalar();
    let configs = [
        AlignmentConfig::default(),
        AlignmentConfig {
            match_score: 1,
            mismatch_score: -1,
            gap_open_score: -2,
            gap_extend_score: -1,
            band_width: 64,
            ..AlignmentConfig::default()
        },
        AlignmentConfig {
            match_score: 3,
            mismatch_score: -4,
            gap_open_score: 0,
            gap_extend_score: -2,
            band_width: 96,
            ..AlignmentConfig::default()
        },
    ];

    // Global WFA with large edit distances so wavefront spans exceed 16, 32, and 64 diagonals.
    let mut global_wide = 0usize;
    for case in 0..160usize {
        let config = configs[case % configs.len()];
        let len = generator.random_range(120..360usize);
        let mut query = random_bases(&mut generator, len);
        if case % 5 == 0 {
            for pos in (case % 9..len).step_by(23) {
                query[pos] = b'N';
            }
        }
        let mut contig = Vec::with_capacity(len + 40);
        let rate = [40u32, 80, 140, 220][case % 4];
        for &b in &query {
            let roll = generator.random_range(0..1000u32);
            if roll < rate {
                contig.push(b"ACGTN"[generator.random_range(0..5)]);
            } else if roll < rate + 30 {
                // deletion
            } else if roll < rate + 60 {
                contig.push(b);
                let extra = generator.random_range(1..=6);
                contig.extend(random_bases(&mut generator, extra));
            } else {
                contig.push(b);
            }
        }
        set_force_scalar_wfa(false);
        let got_avx2 = wfa_global(&mut wfa_avx2, &query, &contig, config, 800, 1 << 20).unwrap();
        set_force_scalar_wfa(true);
        let got_scalar =
            wfa_global(&mut wfa_scalar, &query, &contig, config, 800, 1 << 20).unwrap();
        set_force_scalar_wfa(false);
        assert_eq!(
            got_avx2.as_ref().map(|p| (p.score, &p.runs)),
            got_scalar.as_ref().map(|p| (p.score, &p.runs)),
            "global AVX2 vs scalar case {case}"
        );
        // Also compare exact wavefront pool contents to verify bit-identical transitions even
        // when traceback falls back on a tie.
        assert_eq!(
            wfa_avx2.tables.pool, wfa_scalar.tables.pool,
            "global pool mismatch case {case}"
        );
        if wfa_avx2
            .tables
            .m_wf
            .iter()
            .any(|wf| wf.0 <= wf.1 && (wf.1 - wf.0 + 1) >= 16)
        {
            global_wide += 1;
        }
        if let Some(path) = got_avx2 {
            let dp = affine_path(&mut dp_ws, &query, &contig, config, PathEnd::Corner).unwrap();
            assert_eq!((path.score, path.runs), (dp.score, dp.runs));
        }
    }
    assert!(
        global_wide > 100,
        "expected wide global wavefronts (>= 16 diagonals), got {global_wide}"
    );

    // Local WFA with wide bands (band_width 32..=128) hitting both `fill_local_gap_avx2` and
    // `fill_local_match_avx2` (including `start_row = Some(...)` fresh-start diagonals).
    let mut local_wide = 0usize;
    for case in 0..120usize {
        let base_cfg = configs[case % configs.len()];
        let len = generator.random_range(120..320usize);
        let query = random_bases(&mut generator, len);
        let flank = random_bases(&mut generator, 24);
        let mut copy = Vec::with_capacity(len + 16);
        let rate = [10u32, 30, 60, 100][case % 4];
        for &b in &query {
            let roll = generator.random_range(0..1000u32);
            if roll < rate {
                copy.push(b"ACGT"[generator.random_range(0..4)]);
            } else if roll < rate + 15 {
                // deletion
            } else if roll < rate + 30 {
                copy.push(b);
                let extra = generator.random_range(1..=4);
                copy.extend(random_bases(&mut generator, extra));
            } else {
                copy.push(b);
            }
        }
        let contig = [flank.as_slice(), copy.as_slice(), flank.as_slice()].concat();
        let config = AlignmentConfig {
            band_width: [32u32, 64, 96, 128][case % 4],
            diagonal_offset: 24 + (case as i64 % 7 - 3),
            ..base_cfg
        };
        set_force_scalar_wfa(false);
        let got_avx2 = wfa_local(&mut wfa_avx2, &query, &contig, config, 220, 1 << 19).unwrap();
        set_force_scalar_wfa(true);
        let got_scalar = wfa_local(&mut wfa_scalar, &query, &contig, config, 220, 1 << 19).unwrap();
        set_force_scalar_wfa(false);
        assert_eq!(
            got_avx2
                .as_ref()
                .map(|r| (r.score, r.query_interval, r.contig_interval, &r.runs)),
            got_scalar
                .as_ref()
                .map(|r| (r.score, r.query_interval, r.contig_interval, &r.runs)),
            "local AVX2 vs scalar case {case}"
        );
        assert_eq!(
            wfa_avx2.tables.pool, wfa_scalar.tables.pool,
            "local pool mismatch case {case}"
        );
        if wfa_avx2
            .tables
            .m_wf
            .iter()
            .any(|wf| wf.0 <= wf.1 && (wf.1 - wf.0 + 1) >= 16)
        {
            local_wide += 1;
        }
        if let Some(raw) = got_avx2 {
            let expected = banded_ws.align_raw(&query, &contig, config).unwrap();
            assert_eq!(
                (raw.score, raw.query_interval, raw.contig_interval, raw.runs),
                (
                    expected.score,
                    expected.query_interval,
                    expected.contig_interval,
                    expected.runs
                )
            );
        }
    }
    assert!(
        local_wide > 100,
        "expected wide local wavefronts (>= 16 diagonals), got {local_wide}"
    );
}

#[test]
fn fold_pair_avx2_matches_scalar_exhaustive() {
    let mut all_bytes: Vec<u8> = (0u8..=255u8).collect();
    let mut rev_bytes: Vec<u8> = (0u8..=255u8).rev().collect();
    let (mut out_avx2, mut out_scalar) = (Vec::new(), Vec::new());
    let avx2_ready = use_avx2_wfa();

    // Exhaustive all-256 byte values in both query and contig, plus all lengths 0..=100.
    for len in 0..=100usize {
        let q = &all_bytes[..len];
        let c = &rev_bytes[..len];
        fold_pair(q, c, &mut out_avx2, avx2_ready);
        fold_pair(q, c, &mut out_scalar, false);
        assert_eq!(out_avx2, out_scalar, "fold_pair mismatch at len {len}");
        assert_eq!(out_avx2.len(), 2 * len);
    }

    // Full 256-byte sweep shifted across every byte alignment modulo 32.
    all_bytes.extend_from_slice(&[b'A', b'c', b'G', b't', b'N', b'U', 0x00, 0x20, 0x80, 0xFF]);
    rev_bytes.extend_from_slice(&[b'a', b'C', b'g', b'T', b'n', b'u', 0x41, 0x61, 0xC1, 0xE1]);
    for shift in 0..32usize {
        let q = &all_bytes[shift..];
        let c = &rev_bytes[shift..];
        fold_pair(q, c, &mut out_avx2, avx2_ready);
        fold_pair(q, c, &mut out_scalar, false);
        assert_eq!(out_avx2, out_scalar, "fold_pair mismatch at shift {shift}");
    }
}

#[test]
fn wfa_avx2_inlined_narrow_and_mixed_case_match_scalar() {
    use super::super::AlignmentWorkspace;

    let mut generator = rng(0x57fa_1411);
    let (mut wfa_avx2, mut wfa_scalar) = (WfaWorkspace::default(), WfaWorkspace::default());
    let mut dp_ws = EndpointWorkspace::default();
    let mut banded_ws = AlignmentWorkspace::scalar();
    let config = AlignmentConfig::default();

    // High-identity long pairs (200..600 bp, 1..4 edits) exercise narrow wavefronts
    // (`span_len < 16`) with long LCP extensions (>= 40 bp) plus lowercase and N/IUPAC bytes.
    let mut narrow_global_hits = 0usize;
    let mut narrow_local_hits = 0usize;
    let mut narrow_global_waves = 0usize;
    let mut narrow_local_waves = 0usize;
    for case in 0..120usize {
        let len = generator.random_range(160..520usize);
        let mut query = random_bases(&mut generator, len);
        let mut contig = query.clone();
        // Inject 1..3 isolated edits separated by > 45 bp match runs. Pick non-shiftable indels
        // on most cases so unambiguous WFA hits dominate, while keeping some raw indels too.
        let edits = 1 + (case % 3);
        for e in 0..edits {
            let pos = (e + 1) * (len / (edits + 1));
            match (case + e) % 3 {
                0 => contig[pos] = if contig[pos] == b'A' { b'C' } else { b'A' },
                1 if pos > 0 && pos + 1 < contig.len() => {
                    if case % 5 == 0
                        || (contig[pos - 1] != contig[pos] && contig[pos] != contig[pos + 1])
                    {
                        contig.remove(pos);
                    } else {
                        contig[pos] = if contig[pos] == b'G' { b'T' } else { b'G' };
                    }
                }
                _ => {
                    let left = contig[pos.saturating_sub(1)];
                    let right = contig[pos];
                    let ins = if case % 5 == 0 {
                        b'G'
                    } else {
                        *b"ACGT"
                            .iter()
                            .find(|&&b| b != left && b != right)
                            .unwrap_or(&b'G')
                    };
                    contig.insert(pos, ins);
                }
            }
        }
        if case % 3 == 0 {
            query.make_ascii_lowercase();
            let npos = (case * 17) % query.len();
            query[npos] = b'N';
            let rpos = (case * 23) % contig.len();
            contig[rpos] = b'R';
        }

        set_force_scalar_wfa(false);
        let g_avx2 = wfa_global(&mut wfa_avx2, &query, &contig, config, 400, 1 << 18).unwrap();
        set_force_scalar_wfa(true);
        let g_scalar = wfa_global(&mut wfa_scalar, &query, &contig, config, 400, 1 << 18).unwrap();
        set_force_scalar_wfa(false);
        assert_eq!(
            g_avx2.as_ref().map(|p| (p.score, &p.runs)),
            g_scalar.as_ref().map(|p| (p.score, &p.runs)),
            "narrow global AVX2 vs scalar case {case}"
        );
        assert_eq!(
            wfa_avx2.tables.pool, wfa_scalar.tables.pool,
            "narrow global pool mismatch case {case}"
        );
        if wfa_avx2
            .tables
            .m_wf
            .iter()
            .any(|wf| wf.0 <= wf.1 && (wf.1 - wf.0 + 1) < 16)
        {
            narrow_global_waves += 1;
        }
        if let Some(path) = g_avx2 {
            narrow_global_hits += 1;
            let dp = affine_path(&mut dp_ws, &query, &contig, config, PathEnd::Corner).unwrap();
            assert_eq!((path.score, path.runs), (dp.score, dp.runs));
        }

        let local_cfg = AlignmentConfig {
            band_width: if case % 2 == 0 { 6 } else { 32 },
            diagonal_offset: 0,
            ..config
        };
        set_force_scalar_wfa(false);
        let l_avx2 = wfa_local(&mut wfa_avx2, &query, &contig, local_cfg, 180, 1 << 18).unwrap();
        set_force_scalar_wfa(true);
        let l_scalar =
            wfa_local(&mut wfa_scalar, &query, &contig, local_cfg, 180, 1 << 18).unwrap();
        set_force_scalar_wfa(false);
        assert_eq!(
            l_avx2
                .as_ref()
                .map(|r| (r.score, r.query_interval, r.contig_interval, &r.runs)),
            l_scalar
                .as_ref()
                .map(|r| (r.score, r.query_interval, r.contig_interval, &r.runs)),
            "narrow local AVX2 vs scalar case {case}"
        );
        assert_eq!(
            wfa_avx2.tables.pool, wfa_scalar.tables.pool,
            "narrow local pool mismatch case {case}"
        );
        if wfa_avx2
            .tables
            .m_wf
            .iter()
            .any(|wf| wf.0 <= wf.1 && (wf.1 - wf.0 + 1) < 16)
        {
            narrow_local_waves += 1;
        }
        if let Some(raw) = l_avx2 {
            narrow_local_hits += 1;
            let expected = banded_ws.align_raw(&query, &contig, local_cfg).unwrap();
            assert_eq!(
                (raw.score, raw.query_interval, raw.contig_interval, raw.runs),
                (
                    expected.score,
                    expected.query_interval,
                    expected.contig_interval,
                    expected.runs
                )
            );
        }
    }
    assert!(narrow_global_waves > 100, "got {narrow_global_waves}");
    assert!(narrow_local_waves > 100, "got {narrow_local_waves}");
    assert!(narrow_global_hits > 80, "got {narrow_global_hits}");
    assert!(narrow_local_hits > 80, "got {narrow_local_hits}");
}

#[test]
#[ignore = "timing: run with --ignored --nocapture"]
fn align_fast_crossover_timed() {
    use super::super::{AlignmentInput, AlignmentWorkspace, Strand};
    use crate::test_support::with_substitutions;
    use std::time::Instant;

    let mut generator = rng(0x9995_c4a2);
    let mut fast_ws = AlignmentWorkspace::default();
    let mut dp_ws = AlignmentWorkspace::default();
    let config = AlignmentConfig {
        diagonal_offset: 64,
        ..AlignmentConfig::default()
    };

    for &len in &[500usize, 2_000, 8_000] {
        let query = random_bases(&mut generator, len);
        let flank_l = random_bases(&mut generator, 64);
        let flank_r = random_bases(&mut generator, 64);
        let iters = match len {
            500 => 400,
            2_000 => 100,
            _ => 25,
        };
        for &identity in &[0.95f64, 0.97, 0.985, 0.99, 0.995, 0.999] {
            let copy = with_substitutions(&mut generator, &query, identity);
            let contig = [flank_l.as_slice(), copy.as_slice(), flank_r.as_slice()].concat();
            let input = AlignmentInput {
                query: &query,
                query_offset: 0,
                contig: &contig,
                contig_offset: 0,
            };
            // Warmup & parity check.
            let f = fast_ws.align_fast(input, Strand::Forward, config).unwrap();
            let d = dp_ws.align(input, Strand::Forward, config).unwrap();
            assert_eq!(f, d);

            let t0 = Instant::now();
            for _ in 0..iters {
                let _ = fast_ws.align_fast(input, Strand::Forward, config).unwrap();
            }
            let fast_us = t0.elapsed().as_secs_f64() * 1e6 / iters as f64;

            let t1 = Instant::now();
            for _ in 0..iters {
                let _ = dp_ws.align(input, Strand::Forward, config).unwrap();
            }
            let dp_us = t1.elapsed().as_secs_f64() * 1e6 / iters as f64;

            println!(
                "len={len:5} id={identity:.3}  align_fast={fast_us:8.1}us  dp={dp_us:8.1}us  ratio={:.2}x",
                dp_us / fast_us
            );
        }
    }
}

#[test]
fn surplus_pin_exact() {
    use super::super::AlignmentWorkspace;
    use rand::Rng;

    let mut generator = rng(0x5029_1a77);
    let mut fast = AlignmentWorkspace::default();
    let mut scalar = AlignmentWorkspace::scalar();
    let mut hits = 0usize;
    let config = AlignmentConfig::default();

    for case in 0..160usize {
        let len = 1_100 + (case * 43) % 1_600;
        let query = random_bases(&mut generator, len);
        let mut contig = query.clone();
        let mut points = vec![(64usize, 64usize)];
        let mut shift = 0isize;
        let mut pos = 180usize;
        // Plant dense SNPs near 1..6 bp indels that fail single-run pinning but pass surplus pins.
        let mut step = 0usize;
        while pos + 200 < len {
            let mut_pos = (pos as isize + shift) as usize;
            if step.is_multiple_of(2) {
                // Mutate a nearby SNP 24 bp BEFORE the indel (using pre-indel shift).
                let pre = mut_pos - 24;
                contig[pre] = match contig[pre] {
                    b'A' => b'C',
                    b'C' => b'G',
                    b'G' => b'T',
                    _ => b'A',
                };
                let k = 1 + ((case + step) % 6);
                if (case + step).is_multiple_of(2) && mut_pos + k < contig.len() {
                    contig.drain(mut_pos..mut_pos + k);
                    shift -= k as isize;
                } else {
                    let ins = random_bases(&mut generator, k);
                    contig.splice(mut_pos..mut_pos, ins);
                    shift += k as isize;
                }
                // Mutate a nearby SNP 26 bp AFTER the indel (using post-indel shift).
                let post = (pos as isize + 26 + shift) as usize;
                if post < contig.len() {
                    contig[post] = match contig[post] {
                        b'A' => b'C',
                        b'C' => b'G',
                        b'G' => b'T',
                        _ => b'A',
                    };
                }
            } else if mut_pos < contig.len() {
                contig[mut_pos] = match contig[mut_pos] {
                    b'A' => b'T',
                    _ => b'A',
                };
            }
            let mid_q = pos + 70;
            let mid_c = (mid_q as isize + shift) as usize;
            pos += 160 + (case + step * 17) % 100;
            if mid_q + 20 < len && mid_c + 20 < contig.len() && mid_q + 40 < pos {
                points.push((mid_q, mid_c));
            }
            step += 1;
        }
        let end_q = len - 64;
        let end_c = (end_q as isize + shift) as usize;
        if end_c + 20 < contig.len() {
            points.push((end_q, end_c));
        }
        let probe = WfaProbe {
            cap: 512,
            left: 32,
            right: 32,
            anchor: Some(&points),
            guide: &[],
        };
        if let Some(split) = fast.split_alignment(&query, &contig, config, probe) {
            let expected = scalar.align_raw(&query, &contig, config).unwrap();
            assert_eq!(split.score, expected.score, "case {case} score");
            assert_eq!(
                split.query_interval, expected.query_interval,
                "case {case} qi"
            );
            assert_eq!(
                split.contig_interval, expected.contig_interval,
                "case {case} ci"
            );
            assert_eq!(split.runs, expected.runs, "case {case} runs");
            hits += 1;
        }
    }
    assert!(
        hits > 100,
        "expected >100 surplus-pin split hits, got {hits}"
    );

    // Stress random 98-99.3% ID dense SNP + indel sequences including homopolymers and tie cases.
    let mut rand_hits = 0usize;
    for case in 0..160usize {
        let len = 1_400 + (case * 67) % 2_000;
        let mut query = random_bases(&mut generator, len);
        if case % 5 == 0 {
            // Inject short tandem / homopolymer motifs to exercise tie-breaking.
            for off in (240..len - 240).step_by(240) {
                for b in 0..8 {
                    query[off + b] = b"ACGT"[(case + b / 2) & 3];
                }
            }
        }
        let mut contig = Vec::with_capacity(len + 64);
        let mut points = Vec::new();
        let snp_mod = 60 + (case % 80); // ~98.3-99.3% SNP identity
        let mut i = 0usize;
        let mut next_pt = 64usize;
        while i < len {
            let r = generator.next_u64() as usize;
            if i >= 180 && i + 180 < len && r.is_multiple_of(400) {
                let k = 1 + (r / 400) % 6;
                if (r / 2400).is_multiple_of(2) {
                    contig.extend_from_slice(&random_bases(&mut generator, k));
                } else {
                    i = (i + k).min(len);
                    continue;
                }
            }
            if i >= 160 && i + 160 < len && r.is_multiple_of(snp_mod) {
                let alt = match query[i] {
                    b'A' => b'C',
                    b'C' => b'G',
                    b'G' => b'T',
                    _ => b'A',
                };
                contig.push(alt);
            } else {
                contig.push(query[i]);
            }
            i += 1;
            if i >= next_pt && i + 12 < len {
                let c = contig.len();
                if i >= 8 && c >= 8 && query[i - 8..i] == contig[c - 8..c] && next_pt + 16 < len {
                    points.push((i - 8, c - 8));
                    next_pt = i + 320;
                }
            }
        }
        let end_q = len - 64;
        if contig.len() >= 64
            && query[end_q..end_q + 8] == contig[contig.len() - 64..contig.len() - 56]
        {
            let end_c = contig.len() - 64;
            if points.last().is_none_or(|&(q, _)| q < end_q) {
                points.push((end_q, end_c));
            }
        }
        if points.len() < 2 {
            continue;
        }
        let probe = WfaProbe {
            cap: 512,
            left: 32,
            right: 32,
            anchor: Some(&points),
            guide: &[],
        };
        if let Some(split) = fast.split_alignment(&query, &contig, config, probe) {
            let expected = scalar.align_raw(&query, &contig, config).unwrap();
            assert_eq!(split.score, expected.score, "rand {case} score");
            assert_eq!(
                split.query_interval, expected.query_interval,
                "rand {case} qi"
            );
            assert_eq!(
                split.contig_interval, expected.contig_interval,
                "rand {case} ci"
            );
            assert_eq!(split.runs, expected.runs, "rand {case} runs");
            rand_hits += 1;
        }
    }
    assert!(
        rand_hits >= 30,
        "expected >=30 random 98-99% ID split hits, got {rand_hits}"
    );
}
