//! Agreement tests for affine-gap WFA against the exact DP reference.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::*;
use crate::align::cigar::counts;
use crate::align::kernel::endpoints::{EndpointWorkspace, PathEnd, affine_path};
use crate::align::{bases_match, format_cigar};
use crate::test_support::{random_bases, rng};
use rand::RngExt;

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
) {
    let dp = affine_path(dp_ws, query, contig, config, PathEnd::Corner).unwrap();
    let wfa = wfa_global(wfa_ws, query, contig, config, max_penalty, 1 << 20).unwrap();
    if expect_hit {
        let path = wfa.expect("expected WFA to succeed within penalty cap");
        assert_eq!(
            path.score,
            dp.score,
            "wfa={} dp={}",
            format_cigar(&path.runs),
            format_cigar(&dp.runs)
        );
        assert_eq!(verify_runs(query, contig, &path.runs, config), path.score);
        assert_eq!(counts(&path.runs).query_bases(), query.len() as u64);
        assert_eq!(counts(&path.runs).contig_bases(), contig.len() as u64);
    } else if let Some(path) = wfa {
        assert_eq!(path.score, dp.score);
        assert_eq!(verify_runs(query, contig, &path.runs, config), path.score);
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
        for (q, c) in [
            (&b""[..], &b""[..]),
            (b"ACGT", b""),
            (b"", b"TGCA"),
            (b"acgtACGT", b"ACGTacgt"),
            (b"AANNA", b"AANNA"),
            (b"AAAAAA", b"AAAAAAAAA"),
            (b"GGGAAAAGGG", b"GGGAAAAAGGG"),
        ] {
            assert_agrees(&mut wfa_ws, &mut dp_ws, q, c, config, 200, true);
        }
    }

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
        let expect_hit = case % 7 != 0 && case % 4 < 2;
        assert_agrees(
            &mut wfa_ws,
            &mut dp_ws,
            &query,
            &contig,
            config,
            1200,
            expect_hit,
        );
    }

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
