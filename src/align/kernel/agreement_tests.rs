//! Tests that the kernel paths agree: AVX2 and scalar, resident and checkpointed traceback,
//! i16 and i32 scores.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::rebased::{
    RebaseLimits, SENTINEL_BASE, TEST_HOOKS, TestHooks, rebased_local_scores, update_hooks,
};
use super::tests::mutate;
use super::*;
use crate::test_support::{diverged, random_bases, rng};

#[test]
fn embedded_identities_agree() {
    let mut random = rng(9123);
    let mut workspace = AlignmentWorkspace::default();
    for flank in [128, 512] {
        for identity in [0.91, 0.95, 0.97, 0.99, 0.998] {
            for _ in 0..4 {
                let query = random_bases(&mut random, 2000 + 2 * flank);
                let mut contig = random_bases(&mut random, query.len());
                let middle = flank..flank + 2000;
                contig[middle.clone()].copy_from_slice(&diverged(
                    &mut random,
                    &query[middle],
                    identity,
                ));
                let points: Vec<_> = (flank..flank + 1985)
                    .step_by(512)
                    .filter_map(|start| {
                        let row = (start..start + 200)
                            .find(|&at| query[at..at + 15] == contig[at..at + 15])?;
                        Some((row, row))
                    })
                    .collect();
                let probe = WfaProbe {
                    left: flank,
                    right: flank,
                    cap: 0,
                    anchor: Some(&points),
                    guide: &[],
                };
                let input = AlignmentInput {
                    query: &query,
                    contig: &contig,
                    query_offset: 7,
                    contig_offset: 19,
                };
                let config = AlignmentConfig::default();
                let actual = workspace.align_probed(input, Strand::Forward, config, probe);
                let expected = workspace.align(input, Strand::Forward, config);
                assert_eq!(actual, expected, "identity {identity}, flank {flank}");
            }
        }
    }
}

#[test]
fn anchored_trace_agreement() {
    let config = AlignmentConfig::default();
    let mut random = rng(178);
    let mut workspace = AlignmentWorkspace::default();
    for case in 0..20 {
        let query = if case < 2 {
            b"AC".repeat(628)
        } else {
            random_bases(&mut random, 1256)
        };
        let mut contig = query.clone();
        contig[..128].copy_from_slice(&random_bases(&mut random, 128));
        contig[1128..].copy_from_slice(&random_bases(&mut random, 128));
        match case % 4 {
            0 => {
                contig.insert(800, contig[799]);
            }
            1 => {
                contig.remove(803);
            }
            2 => {
                contig[177..182].fill(b'N');
            }
            _ => {}
        }
        let pair = AlignmentInput {
            query: &query,
            contig: &contig,
            query_offset: 7,
            contig_offset: 29,
        };
        let probe = WfaProbe {
            left: 128,
            right: 128,
            cap: 512,
            anchor: Some(&[(628, 628)]),
            guide: &[],
        };
        for strand in [Strand::Forward, Strand::Reverse] {
            let actual = workspace.align_probed(pair, strand, config, probe);
            let expected = AlignmentWorkspace::scalar().align(pair, strand, config);
            assert_eq!(actual, expected, "case {case}, {strand:?}");
        }
    }
}

/// Whether the host runs the AVX2 kernels; tests that compare them say so when it does not.
fn avx2() -> bool {
    let vector = Backend::Detected.vector();
    if !vector {
        eprintln!("skipped: this host has no AVX2");
    }
    vector
}

#[test]
fn match_beats_gap() {
    use super::fill::{Pass, ScoreWidth};
    use super::geometry::BestCell;
    use super::waves::{WAVE_PAD, prepare_wave};

    if !avx2() {
        return;
    }

    fn score<const VECTOR: bool>() -> (usize, usize, i32) {
        let mut workspace = AlignmentWorkspace::default();
        let mut pass = Pass {
            query: b"AAAGTTTTTTTTTTTT",
            contig: b"CCCCGAAACCCCCTCC",
            config: AlignmentConfig::default(),
            stride: 96,
            plain_end: true,
            floor_score: 0,
        };
        let width = if VECTOR {
            ScoreWidth::I16
        } else {
            ScoreWidth::I32
        };
        for wave in &mut workspace.waves {
            prepare_wave(wave, 3 * pass.stride);
        }
        let mut carry = WaveCarry::default();
        let mut best = BestCell::default();
        // Isolate wave 17 since the deletion's predecessor wins over both cells globally.
        // SAFETY: the caller checked AVX2 and the default scores fit the rebased kernel.
        unsafe {
            workspace
                .fill_waves_selected::<VECTOR, false, false>(
                    pass,
                    width,
                    (0, 16),
                    &mut carry,
                    &mut best,
                )
                .unwrap();
            pass.plain_end = false;
            workspace
                .fill_waves_selected::<VECTOR, false, true>(
                    pass,
                    width,
                    (17, 17),
                    &mut carry,
                    &mut best,
                )
                .unwrap();
        }
        if !VECTOR {
            let scores: &[i32] = bytemuck::cast_slice(&workspace.waves[1]);
            let at = WAVE_PAD + 4 - carry.previous.unwrap().start;
            assert_eq!((scores[at], scores[pass.stride + at]), (0, best.score));
        }
        (best.query_index, best.contig_index, best.score)
    }

    let scalar = score::<false>();
    assert_eq!(scalar, (14, 3, 2));
    assert_eq!(score::<true>(), scalar);
}

fn align(
    mut workspace: AlignmentWorkspace,
    query: &[u8],
    contig: &[u8],
    strand: Strand,
    config: AlignmentConfig,
) -> Result<Alignment, AlignmentError> {
    let input = AlignmentInput {
        query,
        query_offset: 3,
        contig,
        contig_offset: 17,
    };
    workspace.align(input, strand, config)
}

/// The scalar result, checked against the AVX2 path with rebased and with i32 scores.
fn assert_paths_agree(
    query: &[u8],
    contig: &[u8],
    strand: Strand,
    config: AlignmentConfig,
) -> Result<Alignment, AlignmentError> {
    let scalar = align(AlignmentWorkspace::scalar(), query, contig, strand, config);
    let case = format!("{config:?} {strand:?} {} {}", query.len(), contig.len());
    let vector = align(AlignmentWorkspace::default(), query, contig, strand, config);
    assert_eq!(vector, scalar, "{case}");
    update_hooks(|hooks| hooks.force_i32 = true);
    let wide = align(AlignmentWorkspace::default(), query, contig, strand, config);
    update_hooks(|hooks| hooks.force_i32 = false);
    assert_eq!(wide, scalar, "{case}");
    scalar
}

#[test]
fn resident_trace_agreement() {
    if !avx2() {
        return;
    }
    let mut random = rng(0x74ac_ee01);
    let mut vector = AlignmentWorkspace::default();
    let mut scalar = AlignmentWorkspace::scalar();
    for case in 0..3072usize {
        let length = 114 + case % 73;
        let mut query = match case % 11 {
            0 => vec![b'A'; length],
            1 => b"AC".repeat(length / 2),
            2 => b"CGTTC".repeat(length / 5),
            _ => random_bases(&mut random, length),
        };
        let mut contig = mutate(
            &mut random,
            &query,
            10 + (case % 25) as u64 * 10,
            case % 3 != 0,
        );
        match case % 7 {
            0 => contig
                .splice(40..40, random_bases(&mut random, 7))
                .for_each(drop),
            1 => query[60..87].fill(b'N'),
            2 => contig.extend_from_within(..22),
            3 => contig = random_bases(&mut random, length + 8),
            4 => contig.make_ascii_lowercase(),
            _ => {}
        }
        let strand = if case.is_multiple_of(2) {
            Strand::Forward
        } else {
            contig = crate::seeds::reverse_complement(&contig);
            Strand::Reverse
        };
        let input = AlignmentInput {
            query: &query,
            contig: &contig,
            query_offset: 7,
            contig_offset: 17,
        };
        let (reward, mismatch, open, extend) = match case % 8 {
            0 => (1, 0, 0, -1),
            1 => (3, -1, -2, -2),
            2 => (4, -4, 0, -1),
            3 => (1, -3, -1, -1),
            _ => (2, -3, -5, -1),
        };
        let config = AlignmentConfig {
            match_score: reward,
            mismatch_score: mismatch,
            gap_open_score: open,
            gap_extend_score: extend,
            band_width: [7, 36, 64, 128, 256, 91][case % 6],
            diagonal_offset: (case % 41) as i64 - 20,
            ..AlignmentConfig::default()
        };
        let expected = scalar.align(input, strand, config);
        let actual = vector.align(input, strand, config);
        assert_eq!(actual, expected, "case {case}, {config:?}");
        if let (Ok(actual), Ok(expected)) = (actual, expected) {
            assert_eq!(
                actual.runs.capacity(),
                expected.runs.capacity(),
                "case {case}"
            );
        }
    }
}

#[test]
fn exact_path_capacity() {
    if !avx2() {
        return;
    }
    let mut vector = AlignmentWorkspace::default();
    let mut scalar = AlignmentWorkspace::scalar();
    let query = random_bases(&mut rng(829), 192);
    let mut contig = query.clone();
    let config = AlignmentConfig::default();
    let probe = WfaProbe {
        cap: 0,
        left: 0,
        right: 0,
        anchor: None,
        guide: &[],
    };
    for edits in 0..=1 {
        if edits == 1 {
            contig[80] = if query[80] == b'A' { b'T' } else { b'A' };
        }
        let input = AlignmentInput {
            query: &query,
            contig: &contig,
            query_offset: 0,
            contig_offset: 0,
        };
        let expected = scalar.align(input, Strand::Forward, config).unwrap();
        let actual = vector
            .align_probed(input, Strand::Forward, config, probe)
            .unwrap();
        assert_eq!(actual, expected);
        assert_eq!(actual.runs.capacity(), expected.runs.capacity());
    }
}

#[test]
fn avx2_matches_scalar() {
    if !avx2() {
        return;
    }
    let mut rng = rng(0x9e37_79b9_7f4a_7c15);
    let mut aligned = 0;
    for case in 0..160u64 {
        let query = random_bases(&mut rng, 24 + (case as usize * 7) % 300);
        let mut contig = mutate(&mut rng, &query, 20 + case % 9 * 40, case % 2 == 0);
        if case % 5 == 0 {
            contig.splice(
                contig.len() / 2..contig.len() / 2,
                random_bases(&mut rng, 30),
            );
        }
        if case % 7 == 0 {
            contig = contig.to_ascii_lowercase();
        }
        let config = AlignmentConfig {
            band_width: [1, 5, 16, 40, 128][case as usize % 5],
            diagonal_offset: case as i64 % 11 - 5,
            ..AlignmentConfig::default()
        };
        for strand in [Strand::Forward, Strand::Reverse] {
            aligned += u32::from(assert_paths_agree(&query, &contig, strand, config).is_ok());
        }
    }
    assert!(aligned > 150, "{aligned}");
}

#[test]
fn unknown_bases_unmatched() {
    // N and IUPAC codes on both sides, in either case, are substitution columns on every path.
    let mut rng = rng(0x5eed_0f00_0000_0015);
    for case in 0..40u64 {
        let mut query = random_bases(&mut rng, 80 + case as usize * 9);
        let codes = b"NnRy-";
        for at in (case as usize % 7..query.len()).step_by(11) {
            query[at] = codes[at % codes.len()];
        }
        let contig = mutate(&mut rng, &query, 20 + case % 4 * 30, case % 2 == 0);
        let config = AlignmentConfig {
            band_width: [3, 16, 128][case as usize % 3],
            ..AlignmentConfig::default()
        };
        for strand in [Strand::Forward, Strand::Reverse] {
            let contig = match strand {
                Strand::Forward => contig.clone(),
                Strand::Reverse => crate::seeds::reverse_complement(&contig),
            };
            if let Ok(alignment) = assert_paths_agree(&query, &contig, strand, config) {
                let query_bases = &query[alignment.query_interval.start as usize - 3..]
                    [..alignment.query_interval.len() as usize];
                let known = query_bases
                    .iter()
                    .filter(|base| b"ACGTacgt".contains(base))
                    .count() as u64;
                assert!(alignment.counts().matches <= known, "case {case}");
            }
        }
    }
    let unknown = vec![b'N'; 200];
    let result = assert_paths_agree(
        &unknown,
        &unknown,
        Strand::Forward,
        AlignmentConfig::default(),
    );
    assert_eq!(result, Err(AlignmentError::NoAlignment));
}

#[test]
fn reverse_blocks_exact() {
    let mut sequence = b"AcgTGtCa".repeat(12);
    sequence.extend(0..=u8::MAX);
    let mut output = Vec::new();
    for length in 0..=sequence.len() {
        let input = &sequence[..length];
        reverse_complement_into(input, &mut output);
        assert!(
            output == crate::seeds::reverse_complement(input),
            "length {length}"
        );
    }
}

#[test]
fn zero_cost_ties() {
    let query = b"ACGT".repeat(32);
    let mut contig = query.clone();
    contig.splice(40..40, [b'N'; 19]);
    contig.extend_from_slice(&[b'N'; 20]);
    for max_cells in [100, usize::MAX] {
        let config = AlignmentConfig {
            gap_open_score: 0,
            gap_extend_score: 0,
            mismatch_score: 0,
            band_width: 48,
            max_cells,
            ..AlignmentConfig::default()
        };
        let result = assert_paths_agree(&query, &contig, Strand::Forward, config).unwrap();
        assert_eq!(result.score, 256);
        assert_eq!(result.query_interval.end, 3 + 128);
        assert_eq!(result.contig_interval.end, 17 + 147);
        assert_eq!(result.counts().matches, 128);
    }
}

#[test]
fn checkpoints_match_resident() {
    let mut rng = rng(0x1234_5678_9abc_def1);
    for case in 0..48u64 {
        let query = random_bases(&mut rng, 60 + (case as usize * 13) % 400);
        let contig = mutate(&mut rng, &query, 80, true);
        let base = AlignmentConfig {
            band_width: 2 + case as u32 % 15,
            diagonal_offset: case as i64 % 7 - 3,
            max_cells: usize::MAX,
            ..AlignmentConfig::default()
        };
        let expected = align(
            AlignmentWorkspace::scalar(),
            &query,
            &contig,
            Strand::Forward,
            base,
        );
        let smallest = base.band_width as usize + 1;
        for max_cells in [smallest, smallest + 7, 500, 2_000] {
            let config = AlignmentConfig { max_cells, ..base };
            let chunked = assert_paths_agree(&query, &contig, Strand::Forward, config);
            assert_eq!(chunked, expected, "case {case} max_cells {max_cells}");
        }
    }
}

#[test]
fn scores_filled_first() {
    // Above `max_cells` the vector path fills all waves without traceback first.
    let mut rng = rng(0x0bad_5eed_1234_5678);
    let query = random_bases(&mut rng, 6_000);
    let contig = mutate(&mut rng, &query, 30, true);
    let config = AlignmentConfig {
        band_width: 64,
        max_cells: 100_000,
        ..AlignmentConfig::default()
    };
    let alignment = assert_paths_agree(&query, &contig, Strand::Forward, config).unwrap();
    assert!(alignment.query_interval.len() > 5_500);
}

#[test]
fn score_bound_agrees() {
    let mut random = rng(761);
    for match_score in [2, 7, 127] {
        let limit = (i16::MAX as i32 / match_score) as usize;
        let bases = random_bases(&mut random, limit + 1);
        for length in [limit, limit + 1] {
            let query = &bases[..length];
            for max_cells in [4096, usize::MAX] {
                let config = AlignmentConfig {
                    match_score,
                    max_cells,
                    band_width: 32,
                    ..Default::default()
                };
                let aligned = assert_paths_agree(query, query, Strand::Forward, config).unwrap();
                assert_eq!(aligned.score, length as i32 * match_score);
                let mut changed = query.to_vec();
                changed[length / 2] = b'N';
                let reverse = crate::seeds::reverse_complement(&changed);
                assert_paths_agree(query, &reverse, Strand::Reverse, config).unwrap();
            }
        }
    }
}

#[test]
fn base_shifts_exact() {
    if !avx2() {
        return;
    }
    let mut rng = rng(0x7777_1111_9999_3333);
    // Thresholds this low move the base every few waves, so short inputs cover shifts up,
    // shifts down, zero states stored below the base, and chunk restarts from a saved base.
    TEST_HOOKS.set(TestHooks {
        limits: Some(RebaseLimits {
            high: 150,
            settle: 60,
            low: 30,
        }),
        ..TestHooks::NONE
    });
    for round in 0..14u64 {
        let length = 200 + 37 * round as usize;
        let query = random_bases(&mut rng, length);
        let mut contig = mutate(&mut rng, &query, 10 + round % 5 * 20, round % 2 == 0);
        if round % 3 == 0 {
            contig.splice(length / 2..length / 2, random_bases(&mut rng, 40));
        }
        for band_width in [5, 16, 40] {
            for max_cells in [usize::MAX, 900] {
                let config = AlignmentConfig {
                    band_width,
                    max_cells,
                    diagonal_offset: [0, 7, -9][round as usize % 3],
                    ..AlignmentConfig::default()
                };
                let _ = assert_paths_agree(&query, &contig, Strand::Forward, config);
            }
        }
    }
    let hooks = TEST_HOOKS.replace(TestHooks::NONE);
    let (up, down) = (hooks.shifts_up, hooks.shifts_down);
    assert!(up > 100 && down > 20, "shifts up {up} and down {down}");
}

#[test]
fn reaches_sentinel_bases() {
    if !avx2() {
        return;
    }
    // Scores above 40,000 need a base beyond the i16 range of a zero state.
    let mut rng = rng(0x5555_aaaa_1234_4321);
    let query = random_bases(&mut rng, 30_000);
    let contig = mutate(&mut rng, &query, 12, false);
    let config = AlignmentConfig {
        band_width: 16,
        ..AlignmentConfig::default()
    };
    TEST_HOOKS.set(TestHooks::NONE);
    let alignment = assert_paths_agree(&query, &contig, Strand::Forward, config).unwrap();
    let hooks = TEST_HOOKS.get();
    let (highest, up) = (hooks.highest_base, hooks.shifts_up);
    assert!(highest > SENTINEL_BASE && up > 0, "{highest} {up}");
    assert_eq!(hooks.reruns, 0);
    assert!(alignment.score > 40_000);
}

#[test]
fn violation_reruns_i32() {
    if !avx2() {
        return;
    }
    let mut rng = rng(0x3141_5926_5358_9793);
    let config = AlignmentConfig {
        band_width: 16,
        ..AlignmentConfig::default()
    };
    let query = random_bases(&mut rng, 4_000);
    let contig = mutate(&mut rng, &query, 15, true);
    let expected = align(
        AlignmentWorkspace::scalar(),
        &query,
        &contig,
        Strand::Forward,
        config,
    );
    TEST_HOOKS.set(TestHooks {
        violation_wave: Some(500),
        ..TestHooks::NONE
    });
    let rebased = align(
        AlignmentWorkspace::default(),
        &query,
        &contig,
        Strand::Forward,
        config,
    );
    let hooks = TEST_HOOKS.replace(TestHooks::NONE);
    assert_eq!(rebased, expected);
    assert_eq!(hooks.reruns, 1);
}

#[test]
fn rebased_spread_bound() {
    let default = AlignmentConfig::default();
    assert!(rebased_local_scores(default));
    assert!(rebased_local_scores(AlignmentConfig {
        band_width: 1_088,
        ..default
    }));
    // A very wide band or steep gap costs can spread the scores of one wave too far.
    assert!(!rebased_local_scores(AlignmentConfig {
        band_width: 4_000,
        ..default
    }));
    assert!(!rebased_local_scores(AlignmentConfig {
        gap_extend_score: -20_000,
        ..default
    }));
    assert!(!rebased_local_scores(AlignmentConfig {
        match_score: 40_000,
        ..default
    }));
}

#[test]
fn score_only_agreement() {
    if !avx2() {
        return;
    }
    // Vector score-only passes may keep `H = max(M, D, I)` in plane 0, so their first exit
    // score is the scalar one or the largest of the three.
    let mut random = rng(0x5c0e_0a17);
    let (mut vector, mut scalar) = (AlignmentWorkspace::default(), AlignmentWorkspace::scalar());
    for case in 0..2_000usize {
        let query = random_bases(&mut random, 17 + case % 211);
        let contig = mutate(
            &mut random,
            &query,
            20 + case as u64 % 9 * 50,
            case % 2 == 0,
        );
        let config = AlignmentConfig {
            match_score: [2, 1, 4][case % 3],
            gap_open_score: [-5, 0][case / 3 % 2],
            gap_extend_score: [-1, -2, 0][case / 6 % 3],
            band_width: [3, 15, 16, 17, 31, 47, 64, 128][case % 8],
            diagonal_offset: (case % 29) as i64 - 14,
            ..AlignmentConfig::default()
        };
        for reversed in [false, true] {
            let expected = scalar.flank_upper_bound(&query, &contig, config, i64::MAX, reversed);
            let actual = vector.flank_upper_bound(&query, &contig, config, i64::MAX, reversed);
            let (Ok((score, exits)), Ok((expected_score, expected_exits))) = (actual, expected)
            else {
                panic!("case {case} {reversed} {config:?}");
            };
            let first = [expected_exits[0], expected_exits.into_iter().max().unwrap()];
            assert_eq!(score, expected_score, "case {case} {reversed} {config:?}");
            assert_eq!(exits[1..], expected_exits[1..], "case {case} {reversed}");
            assert!(
                first.contains(&exits[0]),
                "case {case} {reversed} {config:?}"
            );
        }
    }
}

#[test]
fn interior_scores_agree() {
    if !avx2() {
        return;
    }
    // Low rebase limits split long score-only passes into interior runs between rebases. An
    // inserted stretch moves some paths to the band edge, where the exit row is interior.
    let mut random = rng(0x1d7e_5c0e_0bad_cafe);
    TEST_HOOKS.set(TestHooks {
        limits: Some(RebaseLimits {
            high: 150,
            settle: 60,
            low: 30,
        }),
        ..TestHooks::NONE
    });
    let (mut vector, mut scalar) = (AlignmentWorkspace::default(), AlignmentWorkspace::scalar());
    let mut chunked = 0;
    for case in 0..60usize {
        let query = random_bases(&mut random, 300 + case * 37);
        let changes = 10 + case as u64 % 5 * 30;
        let mut contig = mutate(&mut random, &query, changes, case % 2 == 0);
        if case % 3 == 0 {
            let at = contig.len() / 2;
            contig.splice(at..at, random_bases(&mut random, 40));
        }
        for band_width in [16, 31, 64] {
            let config = AlignmentConfig {
                band_width,
                diagonal_offset: [0, 5, -7][case % 3],
                ..AlignmentConfig::default()
            };
            for reversed in [false, true] {
                let bound = |workspace: &mut AlignmentWorkspace| {
                    workspace.flank_upper_bound(&query, &contig, config, i64::MAX, reversed)
                };
                let (score, exits) = bound(&mut vector).unwrap();
                let (expected, [matched, deleted, inserted]) = bound(&mut scalar).unwrap();
                // Plane 0 of these passes holds H, so the first exit score is the largest one.
                let largest = matched.max(deleted).max(inserted);
                let case = format!("case {case} band {band_width} {reversed}");
                assert_eq!(score, expected, "{case}");
                assert_eq!(exits, [largest, deleted, inserted], "{case}");
            }
            // Past 65,536 max cells, vector passes above max cells fill score-first chunks.
            let config = AlignmentConfig {
                max_cells: 70_000,
                ..config
            };
            let (cells, _) = geometry::band_shape(query.len(), contig.len(), config).unwrap();
            if cells > config.max_cells {
                chunked += 1;
                let _ = assert_paths_agree(&query, &contig, Strand::Forward, config);
            }
        }
    }
    let hooks = TEST_HOOKS.replace(TestHooks::NONE);
    assert!(chunked > 50 && hooks.shifts_up > 100, "{chunked} {hooks:?}");
}

#[test]
fn narrow_band_exact() {
    use super::driver::witness_score;
    use super::geometry::narrow_band;

    let mut random = rng(0x4a22_0b4d);
    let (mut fast, mut scalar) = (AlignmentWorkspace::default(), AlignmentWorkspace::scalar());
    let (mut narrowed_hits, mut guide_hits) = (0usize, 0usize);
    let scores = [
        (2, -3, -5, -1),
        (1, 0, 0, -1),
        (3, -2, 0, 0),
        (4, -6, -8, -2),
        (1, -4, -2, -1),
    ];

    for case in 0..480usize {
        let len = 80 + (case * 19) % 720;
        let mut query = match case % 9 {
            0 => vec![b'A'; len],
            1 => b"AC".repeat(len / 2),
            2 => b"CGT".repeat(len / 3),
            _ => random_bases(&mut random, len),
        };
        let rate = [0u64, 5, 12, 25, 45, 90, 180][case % 7];
        let mut contig = mutate(&mut random, &query, rate, case % 3 == 0);
        let mut guide = Vec::new();
        if case % 5 == 0 && len > 120 {
            let (cut, shift) = (len / 2, 1 + (case % 9));
            if case % 10 == 0 {
                contig.splice(cut..cut, random_bases(&mut random, shift));
                guide.extend([(10, 10), (cut + 10, cut + shift + 10)]);
            } else if cut + shift < contig.len() {
                contig.drain(cut..cut + shift);
                guide.extend([(10, 10), (cut + shift + 10, cut + 10)]);
            }
        } else if case % 4 == 0 {
            // Adversarial non-monotone and out-of-band guide entries must stay exact.
            guide.extend([(len + 5, 0), (len / 2, len / 2), (2, 5)]);
        }
        if case % 11 == 0 && query.len() > 30 {
            query[10..26].fill(b'N');
        }
        if case % 13 == 0 {
            contig.make_ascii_lowercase();
        }
        let (match_score, mismatch_score, gap_open_score, gap_extend_score) =
            scores[case % scores.len()];
        let config = AlignmentConfig {
            match_score,
            mismatch_score,
            gap_open_score,
            gap_extend_score,
            band_width: [16, 48, 96, 128, 256][case % 5],
            diagonal_offset: (case % 25) as i64 - 12,
            max_cells: if case % 29 == 0 {
                20
            } else {
                AlignmentConfig::default().max_cells
            },
        };
        let strand = if case.is_multiple_of(2) {
            Strand::Forward
        } else {
            contig = crate::seeds::reverse_complement(&contig);
            Strand::Reverse
        };
        let input = AlignmentInput {
            query: &query,
            query_offset: 7,
            contig: &contig,
            contig_offset: 13,
        };
        let expected = scalar.align(input, strand, config);
        let actual = fast
            .align_narrow(&query, &contig, config, false, strand.is_reverse(), &guide)
            .and_then(|raw| finish(raw, input, strand));
        assert_eq!(actual, expected, "case {case} {strand:?} {config:?}");
        if let (Ok(a), Ok(e)) = (&actual, &expected) {
            assert_eq!(a.runs.capacity(), e.runs.capacity(), "cap case {case}");
        }
        if strand == Strand::Forward && config.band_width >= 96 && rate <= 25 && len >= 300 {
            let mut rev = contig.clone();
            rev.reverse();
            let w = witness_score(&query, &rev, config, &guide, true);
            let nb = narrow_band(query.len(), contig.len(), config, w);
            if nb.band_width < config.band_width / 2 {
                narrowed_hits += 1;
                guide_hits += usize::from(!guide.is_empty());
            }
        }
    }
    assert!(
        narrowed_hits > 20 && guide_hits > 3,
        "{narrowed_hits} {guide_hits}"
    );
}

#[test]
fn gotoh_narrow_exact() {
    if !avx2() {
        return;
    }
    let mut random = rng(0x6070_4a22);
    let (mut fast, mut scalar) = (AlignmentWorkspace::default(), AlignmentWorkspace::scalar());
    // Cover every narrow band width 1..=15 across affine/linear gaps, ties, repeats, and chunks.
    for case in 0..240usize {
        let band_width = 1 + (case % 15) as u32;
        let len = 48 + (case * 31) % 320;
        let query = match case % 7 {
            0 => vec![b'A'; len],
            1 => b"AC".repeat(len / 2),
            2 => b"ACG".repeat(len / 3),
            _ => random_bases(&mut random, len),
        };
        let contig = mutate(
            &mut random,
            &query,
            [0, 8, 25, 60, 140][case % 5],
            case % 2 == 0,
        );
        let config = AlignmentConfig {
            match_score: [2, 1, 3][case % 3],
            mismatch_score: [-3, -1, -4][case % 3],
            gap_open_score: [-5, 0, -2][case / 3 % 3],
            gap_extend_score: [-1, -2][case / 9 % 2],
            band_width,
            diagonal_offset: (case % 11) as i64 - 5,
            max_cells: if case % 4 == 0 {
                1_500
            } else {
                AlignmentConfig::default().max_cells
            },
        };
        let strand = if case % 2 == 0 {
            Strand::Forward
        } else {
            Strand::Reverse
        };
        let _ = assert_paths_agree(&query, &contig, strand, config);
        for reversed in [false, true] {
            let (s, e) = fast
                .flank_upper_bound(&query, &contig, config, i64::MAX, reversed)
                .unwrap();
            let (es, ee) = scalar
                .flank_upper_bound(&query, &contig, config, i64::MAX, reversed)
                .unwrap();
            assert_eq!(s, es, "score case {case} {reversed} {config:?}");
            assert_eq!(e[1..], ee[1..], "exits case {case} {reversed}");
            assert!(
                [ee[0], ee.into_iter().max().unwrap()].contains(&e[0]),
                "h-exit case {case} {reversed}"
            );
        }
    }
    // Exercise score-first checkpointed Gotoh-H and forced base shifts on long narrow bands.
    TEST_HOOKS.set(TestHooks {
        limits: Some(RebaseLimits {
            high: 150,
            settle: 60,
            low: 30,
        }),
        ..TestHooks::NONE
    });
    for band_width in [1u32, 7, 15] {
        let query = random_bases(&mut random, 5_200);
        let contig = mutate(&mut random, &query, 15, true);
        let config = AlignmentConfig {
            band_width,
            max_cells: 70_000,
            ..AlignmentConfig::default()
        };
        let _ = assert_paths_agree(&query, &contig, Strand::Forward, config);
    }
    let hooks = TEST_HOOKS.replace(TestHooks::NONE);
    assert!(hooks.shifts_up > 20, "{hooks:?}");
}

#[test]
fn pruned_dp_exact() {
    if !avx2() {
        return;
    }
    let mut random = rng(0x9a20_e4ac);
    let (mut fast, mut scalar) = (AlignmentWorkspace::default(), AlignmentWorkspace::scalar());
    let mut pruned_cases = 0usize;
    // Stress dynamic alive-range pruning across 85-99% ID, multi-indels, flanks, ties, and strands.
    for case in 0..320usize {
        let core_len = 250 + (case * 67) % 1_400;
        let core = match case % 9 {
            0 => vec![b'A'; core_len],
            1 => b"AC".repeat(core_len / 2),
            2 => b"ACG".repeat(core_len / 3),
            _ => random_bases(&mut random, core_len),
        };
        let flank = [0usize, 40, 128, 300][case % 4];
        let mut query = [
            &random_bases(&mut random, flank)[..],
            &core,
            &random_bases(&mut random, flank),
        ]
        .concat();
        let rate = [5u64, 20, 45, 80, 120, 160][case % 6];
        let mut contig_core = mutate(&mut random, &core, rate, case % 2 == 0);
        let mut guide = Vec::new();
        if case % 3 == 0 && core_len > 200 {
            // Plant 2 indels and provide anchor guide points across them.
            let p1 = core_len / 3;
            let p2 = (core_len * 2) / 3;
            let s1 = 1 + (case % 7);
            let s2 = 1 + ((case / 3) % 7);
            contig_core.splice(p1..p1, random_bases(&mut random, s1));
            if p2 + s1 + s2 < contig_core.len() {
                contig_core.drain(p2 + s1..p2 + s1 + s2);
            }
            guide.extend([
                (flank + 10, flank + 10),
                (flank + p1 + 30, flank + p1 + s1 + 30),
                (flank + p2 + 30, flank + p2 + s1 - s2 + 30),
            ]);
        } else {
            guide.push((flank + 10, flank + 10));
        }
        if case % 13 == 0 && query.len() > 80 {
            query[20..40].fill(b'N');
        }
        let mut contig = [
            &random_bases(&mut random, flank)[..],
            &contig_core,
            &random_bases(&mut random, flank),
        ]
        .concat();
        let config = AlignmentConfig {
            match_score: [2, 1, 3][case % 3],
            mismatch_score: [-3, -2, -4][case % 3],
            gap_open_score: [-5, 0, -2][case / 3 % 3],
            gap_extend_score: [-1, -2][case / 9 % 2],
            band_width: [16, 32, 64, 128, 200][case % 5],
            diagonal_offset: (case % 21) as i64 - 10,
            ..AlignmentConfig::default()
        };
        let strand = if case % 2 == 0 {
            Strand::Forward
        } else {
            contig = crate::seeds::reverse_complement(&contig);
            Strand::Reverse
        };
        let input = AlignmentInput {
            query: &query,
            query_offset: 5,
            contig: &contig,
            contig_offset: 11,
        };
        let expected = scalar.align(input, strand, config);
        let actual = fast
            .align_narrow(&query, &contig, config, false, strand.is_reverse(), &guide)
            .and_then(|raw| finish(raw, input, strand));
        assert_eq!(actual, expected, "pruned case {case} {strand:?} {config:?}");
        if let (Ok(a), Ok(e)) = (&actual, &expected) {
            assert_eq!(a.runs.capacity(), e.runs.capacity(), "cap case {case}");
        }
        if !fast.wave_starts.is_empty() {
            pruned_cases += 1;
        }
    }
    assert!(pruned_cases > 100, "pruned_cases={pruned_cases}");
    // Verify exact parity with forced frequent rebases during dynamic pruning.
    TEST_HOOKS.set(TestHooks {
        limits: Some(RebaseLimits {
            high: 150,
            settle: 60,
            low: 30,
        }),
        ..TestHooks::NONE
    });
    for band_width in [32u32, 96, 128] {
        let query = random_bases(&mut random, 1_800);
        let contig = mutate(&mut random, &query, 45, true);
        let config = AlignmentConfig {
            band_width,
            ..AlignmentConfig::default()
        };
        let input = AlignmentInput {
            query: &query,
            query_offset: 0,
            contig: &contig,
            contig_offset: 0,
        };
        let expected = scalar.align(input, Strand::Forward, config);
        let actual = fast
            .align_narrow(&query, &contig, config, false, false, &[(10, 10)])
            .and_then(|raw| finish(raw, input, Strand::Forward));
        assert_eq!(actual, expected, "rebase pruned band={band_width}");
    }
    let hooks = TEST_HOOKS.replace(TestHooks::NONE);
    assert!(hooks.shifts_up > 15, "{hooks:?}");
}
