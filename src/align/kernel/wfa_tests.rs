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
    for run in runs {
        assert!(run.length > 0);
        match run.operation {
            EditOperation::Match => {
                for _ in 0..run.length {
                    assert!(bases_match(query[qi], contig[ci]));
                    (qi, ci) = (qi + 1, ci + 1);
                }
                score += config.match_score * run.length as i32;
            }
            EditOperation::Substitution => {
                for _ in 0..run.length {
                    assert!(!bases_match(query[qi], contig[ci]));
                    (qi, ci) = (qi + 1, ci + 1);
                }
                score += config.mismatch_score * run.length as i32;
            }
            EditOperation::Insertion => {
                qi += run.length as usize;
                score += config.gap_open_score + config.gap_extend_score * run.length as i32;
            }
            EditOperation::Deletion => {
                ci += run.length as usize;
                score += config.gap_open_score + config.gap_extend_score * run.length as i32;
            }
        }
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
