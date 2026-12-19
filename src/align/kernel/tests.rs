//! Tests of the kernel: CIGAR, coordinates, endpoint completion, band geometry and scores.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::geometry::{WaveRange, wave_bounds, wave_range};
use super::*;
use crate::align::{format_cigar, parse_cigar};
use crate::test_support::{random_bases, rng};
use rand::RngExt;
use rand::rngs::StdRng;

fn config() -> AlignmentConfig {
    AlignmentConfig {
        band_width: 8,
        ..AlignmentConfig::default()
    }
}

fn input<'a>(query: &'a [u8], contig: &'a [u8], contig_offset: u64) -> AlignmentInput<'a> {
    AlignmentInput {
        query,
        query_offset: 0,
        contig,
        contig_offset,
    }
}

fn forward(
    workspace: &mut AlignmentWorkspace,
    query: &[u8],
    contig: &[u8],
    config: AlignmentConfig,
) -> Result<Alignment, AlignmentError> {
    workspace.align(input(query, contig, 0), Strand::Forward, config)
}

/// A copy of `source` with substitutions at `per_thousand`, and an eighth as many deletions
/// and as many insertions again when `indels` is set.
pub(super) fn mutate(rng: &mut StdRng, source: &[u8], per_thousand: u64, indels: bool) -> Vec<u8> {
    let mut output = Vec::with_capacity(source.len() + 16);
    for &base in source {
        let roll = rng.random_range(0..1000);
        let other = b"ACGT"[rng.random_range(0..4)];
        if roll < per_thousand {
            output.push(other);
        } else if indels && roll < per_thousand + per_thousand / 8 {
            // The base is left out.
        } else if indels && roll < per_thousand + per_thousand / 4 {
            output.extend([base, other]);
        } else {
            output.push(base);
        }
    }
    output
}

#[test]
fn traceback_storage_reused() {
    let mut workspace = AlignmentWorkspace::default();
    workspace.set_resident_cells(2 * DEFAULT_MAX_CELLS);
    workspace.compact_cells.resize(DEFAULT_MAX_CELLS + 1, 0);
    forward(&mut workspace, b"ACGT", b"ACGT", config()).unwrap();
    assert_eq!(workspace.compact_cells.len(), DEFAULT_MAX_CELLS + 1);
    workspace.set_resident_cells(0);
    forward(&mut workspace, b"ACGT", b"ACGT", config()).unwrap();
    assert_eq!(workspace.compact_cells.capacity(), DEFAULT_MAX_CELLS);
}

#[test]
fn band_shape_exact() {
    let mut random = rng(0xc0de_1451);
    for trial in 0..10_000 {
        let m = random.random_range(0..=180);
        let n = random.random_range(0..=180);
        let config = AlignmentConfig {
            band_width: if trial % 4 == 0 {
                0
            } else {
                random.random_range(0..=220)
            },
            diagonal_offset: random.random_range(-300..=300),
            ..config()
        };
        let widths = (0..=m + n)
            .filter_map(|wave| wave_range(m, n, config, wave))
            .map(WaveRange::width);
        let expected = (widths.clone().sum(), widths.max().unwrap_or(0));
        assert_eq!(
            geometry::band_shape(m, n, config),
            Some(expected),
            "{m} {n} {config:?}"
        );
    }
}

#[test]
fn contig_base_deleted() {
    let mut workspace = AlignmentWorkspace::default();
    let alignment = forward(&mut workspace, b"ACGTACGT", b"ACGTGACGT", config()).unwrap();
    assert_eq!(format_cigar(&alignment.runs), "4=1D4=");
    assert_eq!(alignment.counts().deletions, 1);
    assert_eq!(alignment.identity(), 8.0 / 9.0);
    let alignment = forward(&mut workspace, b"ACGTGACGT", b"ACGTACGT", config()).unwrap();
    assert_eq!(format_cigar(&alignment.runs), "4=1I4=");
}

#[test]
fn reverse_interval_coordinates() {
    let mut workspace = AlignmentWorkspace::default();
    let alignment = workspace
        .align(
            input(b"AGGACTT", b"AAGTCCT", 100),
            Strand::Reverse,
            config(),
        )
        .unwrap();
    assert_eq!(alignment.contig_interval, Interval::new(100, 107).unwrap());
    assert_eq!(alignment.strand, Strand::Reverse);
}

#[test]
fn query_offset_shifts() {
    let mut workspace = AlignmentWorkspace::default();
    let shifted = AlignmentInput {
        query_offset: 50,
        ..input(b"TTACGTACGT", b"ACGTACGT", 7)
    };
    let alignment = workspace.align(shifted, Strand::Forward, config()).unwrap();
    assert_eq!(alignment.query_interval, Interval::new(52, 60).unwrap());
    assert_eq!(alignment.contig_interval, Interval::new(7, 15).unwrap());
}

fn core(strand: Strand, contig_interval: Interval) -> Alignment {
    Alignment {
        score: 8,
        strand,
        query_interval: Interval::new(2, 6).unwrap(),
        contig_interval,
        runs: parse_cigar("4=").unwrap(),
    }
}

#[test]
fn long_probe_agreement() {
    let query = random_bases(&mut rng(827), 5000);
    let mut contig = query.clone();
    for at in (100..4900).step_by(120) {
        contig[at] = if query[at] == b'A' { b'C' } else { b'A' };
    }
    let config = AlignmentConfig::default();
    let probe = WfaProbe {
        cap: 512,
        left: 200,
        right: 200,
        anchor: None,
        guide: &[],
    };
    assert_eq!(probe.penalty(query.len(), config), 313);
    assert_eq!(probe.penalty(10_000, config), 512);
    let trimmed = probe.trimmed(200, 200);
    let penalty = trimmed.penalty(query.len(), config);
    assert_eq!(penalty, 313);
    let mut workspace = AlignmentWorkspace::default();
    let raw = wfa::wfa_local_fast(
        &mut workspace.wfa,
        &query,
        &contig,
        config,
        penalty,
        196_608,
        true,
    )
    .unwrap()
    .expect("long probe should finish");
    let pair = input(&query, &contig, 0);
    let expected = AlignmentWorkspace::scalar()
        .align(pair, Strand::Forward, config)
        .unwrap();
    assert_eq!(finish(raw, pair, Strand::Forward).unwrap(), expected);
    for choice in [probe, trimmed] {
        assert_eq!(
            workspace
                .align_probed(pair, Strand::Forward, config, choice)
                .unwrap(),
            expected
        );
    }
}

/// Probes without chain points take the exact pass first; results equal the probe-first order,
/// run capacity included.
#[test]
fn probe_floor_exact() {
    let config = AlignmentConfig::default();
    let mut random = rng(4211);
    let (mut gated, mut reference) = (AlignmentWorkspace::default(), AlignmentWorkspace::default());
    let mut found = [0usize; 2];
    for per_thousand in [0, 2, 10, 40, 120, 220] {
        for (length, flank) in [(200, 0), (700, 90), (1500, 0), (1500, 90)] {
            let middle = random_bases(&mut random, length);
            let query = [
                random_bases(&mut random, flank),
                middle.clone(),
                random_bases(&mut random, flank),
            ]
            .concat();
            let copy = mutate(&mut random, &middle, per_thousand, per_thousand > 0);
            let contig = [
                random_bases(&mut random, 100),
                copy,
                random_bases(&mut random, 120),
            ]
            .concat();
            for cap in [160, 512] {
                let probe = WfaProbe {
                    cap,
                    left: flank,
                    right: flank,
                    anchor: None,
                    guide: &[],
                };
                let actual = gated.align_core_fast(&query, &contig, config, probe, false);
                let penalty = probe.penalty(query.len(), config);
                let pool = (penalty as usize * 257 * 3).clamp(2_048, 196_608);
                let first = wfa::wfa_local_fast(
                    &mut reference.wfa,
                    &query,
                    &contig,
                    config,
                    penalty,
                    pool,
                    true,
                );
                found[usize::from(matches!(first, Ok(Some(_))))] += 1;
                let expected = match first {
                    Ok(Some(raw)) => Ok(raw),
                    _ => reference.align_raw_clean(&query, &contig, config, false),
                };
                let key = |raw: &RawAlignment| {
                    (
                        raw.score,
                        raw.query_interval,
                        raw.contig_interval,
                        raw.runs.clone(),
                        raw.runs.capacity(),
                    )
                };
                assert_eq!(
                    actual.map(|raw| key(&raw)),
                    expected.map(|raw| key(&raw)),
                    "{per_thousand} {length}"
                );
            }
        }
    }
    assert!(found[0] > 0 && found[1] > 0, "{found:?}");
}

#[test]
fn completes_both_endpoints() {
    let mut workspace = AlignmentWorkspace::default();
    let completed = workspace
        .complete_endpoints(
            core(Strand::Forward, Interval::new(102, 106).unwrap()),
            input(b"TTACGTAA", b"TTACGTAA", 100),
            2,
            config(),
        )
        .unwrap();
    assert_eq!(completed.query_interval, Interval::new(0, 8).unwrap());
    assert_eq!(completed.contig_interval, Interval::new(100, 108).unwrap());
    assert_eq!(format_cigar(&completed.runs), "8=");
    assert_eq!(completed.score, 16);
}

#[test]
fn reverse_completion_coordinates() {
    let mut workspace = AlignmentWorkspace::default();
    let completed = workspace
        .complete_endpoints(
            core(Strand::Reverse, Interval::new(102, 106).unwrap()),
            input(b"TTACGCAA", b"TTGCGTAA", 100),
            2,
            config(),
        )
        .unwrap();
    assert_eq!(completed.contig_interval, Interval::new(100, 108).unwrap());
    assert_eq!(format_cigar(&completed.runs), "8=");
}

#[test]
fn overhang_stays_free() {
    let mut workspace = AlignmentWorkspace::default();
    let core = Alignment {
        score: 2,
        strand: Strand::Forward,
        query_interval: Interval::new(0, 1).unwrap(),
        contig_interval: Interval::new(0, 1).unwrap(),
        runs: parse_cigar("1=").unwrap(),
    };
    let completed = workspace
        .complete_endpoints(core, input(b"AACGTACGT", b"AACGTACGTCCCC", 0), 64, config())
        .unwrap();
    assert_eq!(format_cigar(&completed.runs), "9=");
    assert_eq!(completed.contig_interval, Interval::new(0, 9).unwrap());
}

#[test]
fn wave_geometry_exhaustive() {
    let mut workspace = AlignmentWorkspace::default();
    for m in 0..=8 {
        for n in 0..=8 {
            for diagonal_offset in -12..=12 {
                for band_width in 0..=3 {
                    let config = AlignmentConfig {
                        diagonal_offset,
                        band_width,
                        ..AlignmentConfig::default()
                    };
                    let mut counts = vec![0usize; m + n + 1];
                    for i in 0..=m {
                        for j in 0..=n {
                            if (j as i64 - i as i64 - diagonal_offset).abs()
                                <= i64::from(band_width)
                            {
                                counts[i + j] += 1;
                            }
                        }
                    }
                    let expected = counts
                        .iter()
                        .position(|&count| count > 0)
                        .zip(counts.iter().rposition(|&count| count > 0));
                    assert_eq!(wave_bounds(m, n, config), expected, "{m} {n} {config:?}");
                    for (wave, &count) in counts.iter().enumerate() {
                        let width = wave_range(m, n, config, wave).map_or(0, WaveRange::width);
                        assert_eq!(width, count, "{m} {n} {wave} {config:?}");
                    }
                    for (first, last) in [(0, m + n), (0, (m + n) / 2), ((m + n) / 2, m + n)] {
                        let mut total = 0;
                        let mut offsets = Vec::new();
                        for &count in &counts[first..=last] {
                            offsets.push(total);
                            total += count;
                        }
                        offsets.push(total);
                        assert_eq!(
                            workspace.layout_chunk(m, n, config, first, last).unwrap(),
                            total
                        );
                        assert_eq!(workspace.wave_offsets, offsets);
                    }
                }
            }
        }
    }
    for diagonal_offset in [i64::MIN, i64::MAX] {
        let config = AlignmentConfig {
            diagonal_offset,
            band_width: u32::MAX,
            ..config()
        };
        assert_eq!(wave_bounds(8, 8, config), None);
    }
    let config = AlignmentConfig {
        diagonal_offset: 2,
        band_width: 0,
        ..config()
    };
    assert_eq!(wave_bounds(5, 9, config), Some((2, 12)));
    for wave in 2..=12 {
        assert_eq!(wave_range(5, 9, config, wave).is_some(), wave % 2 == 0);
    }
}

#[test]
fn fill_lays_out_offsets() {
    let mut random = rng(0x0ff5_e7a1);
    let mut checked = 0;
    for case in 0..600usize {
        let query = random_bases(&mut random, 1 + case % 131);
        let contig = mutate(
            &mut random,
            &query,
            40 + case as u64 % 7 * 60,
            case % 2 == 0,
        );
        let config = AlignmentConfig {
            band_width: [0, 1, 3, 16, 40, 128][case % 6],
            diagonal_offset: (case % 23) as i64 - 11,
            ..AlignmentConfig::default()
        };
        for mut workspace in [AlignmentWorkspace::default(), AlignmentWorkspace::scalar()] {
            let result = workspace.align_raw(&query, &contig, config);
            if !matches!(result, Ok(_) | Err(AlignmentError::NoAlignment)) {
                continue;
            }
            let laid = workspace.wave_offsets.clone();
            let last = query.len() + contig.len();
            workspace
                .layout_chunk(query.len(), contig.len(), config, 0, last)
                .unwrap();
            assert_eq!(laid, workspace.wave_offsets, "case {case} {config:?}");
            checked += 1;
        }
    }
    assert!(checked > 900, "{checked}");
}

#[test]
fn skip_preserves_carries() {
    let range = Some(WaveRange { start: 2, end: 7 });
    let ranges = |carry: WaveCarry| {
        (
            carry.older.map(|range| (range.start, range.end)),
            carry.previous.map(|range| (range.start, range.end)),
        )
    };
    for older in [None, range] {
        for previous in [None, range] {
            for count in 0..=12 {
                let mut workspace = AlignmentWorkspace {
                    waves: [11, 22, 33].map(|value| vec![WaveChunk([value; 16])]),
                    ..AlignmentWorkspace::default()
                };
                let mut expected_waves = workspace.waves.clone();
                let mut carry = WaveCarry {
                    older,
                    previous,
                    ..WaveCarry::default()
                };
                let mut expected_carry = carry;
                for _ in 0..count {
                    expected_waves.rotate_left(1);
                    expected_carry.older = expected_carry.previous;
                    expected_carry.previous = None;
                }
                workspace.skip_empty_waves(count, &mut carry);
                assert_eq!(workspace.waves, expected_waves);
                assert_eq!(ranges(carry), ranges(expected_carry));
            }
        }
    }
}

/// The best local score by a plain full-matrix recurrence, without band.
fn reference_score(query: &[u8], contig: &[u8], config: AlignmentConfig) -> i32 {
    let (open, extend) = (config.gap_open(), config.gap_extend_score);
    let columns = contig.len() + 1;
    let mut previous = vec![[0i32; 3]; columns];
    let mut best = 0;
    for row in 1..=query.len() {
        let mut current = vec![[0i32; 3]; columns];
        for column in 1..columns {
            let diagonal = previous[column - 1].into_iter().max().unwrap_or(0);
            let same = crate::align::bases_match(query[row - 1], contig[column - 1]);
            let pair = if same {
                config.match_score
            } else {
                config.mismatch_score
            };
            let left = current[column - 1];
            let above = previous[column];
            current[column] = [
                (diagonal + pair).max(0),
                (left[0] + open)
                    .max(left[1] + extend)
                    .max(left[2] + open)
                    .max(0),
                (above[0] + open)
                    .max(above[1] + open)
                    .max(above[2] + extend)
                    .max(0),
            ];
            best = best.max(current[column].into_iter().max().unwrap_or(0));
        }
        previous = current;
    }
    best
}

#[test]
fn finds_reference_score() {
    let mut rng = rng(0x2545_f491_4f6c_dd1d);
    for round in 0..40 {
        let query = random_bases(&mut rng, 20 + round * 3);
        let contig = mutate(&mut rng, &query, 150, true);
        let config = AlignmentConfig {
            band_width: 400,
            ..AlignmentConfig::default()
        };
        let expected = reference_score(&query, &contig, config);
        for mut workspace in [AlignmentWorkspace::default(), AlignmentWorkspace::scalar()] {
            let found = forward(&mut workspace, &query, &contig, config);
            assert_eq!(found.map_or(0, |alignment| alignment.score), expected);
        }
    }
}

#[test]
fn dead_zone_exact() {
    let mut r = rng(0xdead_50ac_e123);
    let mut fast_ws = AlignmentWorkspace::default();
    let mut scalar_ws = AlignmentWorkspace::scalar();

    let assert_exact = |fast_ws: &mut AlignmentWorkspace,
                        scalar_ws: &mut AlignmentWorkspace,
                        q: &[u8],
                        c: &[u8],
                        strand: Strand,
                        cfg: AlignmentConfig,
                        label: &str| {
        let inp = AlignmentInput {
            query: q,
            query_offset: 17,
            contig: c,
            contig_offset: 103,
        };
        let got = fast_ws.align_fast(inp, strand, cfg);
        let exp = scalar_ws.align(inp, strand, cfg);
        assert_eq!(got, exp, "mismatch in {label}");
    };

    let configs = [
        AlignmentConfig::default(),
        AlignmentConfig {
            band_width: 32,
            diagonal_offset: 15,
            ..AlignmentConfig::default()
        },
        AlignmentConfig {
            band_width: 32,
            diagonal_offset: -20,
            ..AlignmentConfig::default()
        },
        AlignmentConfig {
            match_score: 3,
            mismatch_score: -2,
            gap_open_score: -4,
            gap_extend_score: -2,
            band_width: 48,
            diagonal_offset: 0,
            max_cells: AlignmentConfig::default().max_cells,
        },
        AlignmentConfig {
            gap_extend_score: 0,
            band_width: 32,
            ..AlignmentConfig::default()
        },
    ];

    // 1. Standard 64-N batch spacers on left, right, both, and double nested spacers.
    for round in 0..40usize {
        let core_len = 80 + (round % 10) * 60;
        let core_q = random_bases(&mut r, core_len);
        let core_c = mutate(&mut r, &core_q, (round % 5) as u64 * 12, round % 3 == 0);
        let left_flank_len = [0usize, 10, 31, 32, 33, 64, 128, 160][round % 8];
        let right_flank_len = [0usize, 15, 31, 32, 64, 120, 159][round % 7];
        let left_q = random_bases(&mut r, left_flank_len);
        let right_q = random_bases(&mut r, right_flank_len);
        let left_c = random_bases(&mut r, left_flank_len + 64);
        let right_c = random_bases(&mut r, right_flank_len + 64);

        let mut q = Vec::new();
        let mut c = Vec::new();
        if round % 4 != 1 {
            q.extend_from_slice(&left_q);
            q.extend(std::iter::repeat_n(b'N', 64));
            c.extend_from_slice(&left_c);
        }
        if round % 7 == 0 {
            q.extend_from_slice(&random_bases(&mut r, 25));
            q.extend(std::iter::repeat_n(b'n', 64));
            c.extend_from_slice(&random_bases(&mut r, 89));
        }
        q.extend_from_slice(&core_q);
        c.extend_from_slice(&core_c);
        if round % 4 != 2 {
            q.extend(std::iter::repeat_n(b'N', 64));
            q.extend_from_slice(&right_q);
            c.extend_from_slice(&right_c);
        }

        let cfg = configs[round % configs.len()];
        let strand = if round % 2 == 0 {
            Strand::Forward
        } else {
            Strand::Reverse
        };
        assert_exact(
            &mut fast_ws,
            &mut scalar_ws,
            &q,
            &c,
            strand,
            cfg,
            &format!("spacer round {round}"),
        );
    }

    // 2. Boundary-crossing cases: flanking prefix or suffix matches strongly enough to cross a
    //    64-N barrier (score >= 64 -> must NOT trim and must match scalar bit-for-bit).
    for flank_match_len in [30usize, 31, 32, 33, 34, 40, 64, 80] {
        let flank = random_bases(&mut r, flank_match_len);
        let core = random_bases(&mut r, 200);
        // Left crossing
        let q_left = [flank.clone(), vec![b'N'; 64], core.clone()].concat();
        let c_left = [flank.clone(), vec![b'A'; 10], core.clone()].concat();
        assert_exact(
            &mut fast_ws,
            &mut scalar_ws,
            &q_left,
            &c_left,
            Strand::Forward,
            AlignmentConfig::default(),
            &format!("left cross {flank_match_len}"),
        );
        // Right crossing
        let q_right = [core.clone(), vec![b'N'; 64], flank.clone()].concat();
        let c_right = [core.clone(), vec![b'C'; 10], flank.clone()].concat();
        assert_exact(
            &mut fast_ws,
            &mut scalar_ws,
            &q_right,
            &c_right,
            Strand::Forward,
            AlignmentConfig::default(),
            &format!("right cross {flank_match_len}"),
        );
    }

    // 3. Prefix/suffix ties or beats the core alignment (tie-breaking must match scalar).
    let shared = random_bases(&mut r, 28);
    let q_tie = [
        shared.clone(),
        vec![b'N'; 64],
        random_bases(&mut r, 50),
        shared.clone(),
        vec![b'N'; 64],
        shared.clone(),
    ]
    .concat();
    let c_tie = q_tie.clone();
    assert_exact(
        &mut fast_ws,
        &mut scalar_ws,
        &q_tie,
        &c_tie,
        Strand::Forward,
        AlignmentConfig::default(),
        "tie between prefix and core",
    );

    // 4. All-N query (NoAlignment) and tiny max_cells.
    let all_n = vec![b'N'; 200];
    let contig = random_bases(&mut r, 200);
    assert_exact(
        &mut fast_ws,
        &mut scalar_ws,
        &all_n,
        &contig,
        Strand::Forward,
        AlignmentConfig::default(),
        "all-N query",
    );
}

#[cfg(target_arch = "x86_64")]
#[test]
fn striped_u8_exact() {
    if !is_x86_feature_detected!("avx2") {
        return;
    }
    let mut r = rng(0x57a1_bed8);
    let configs = [
        AlignmentConfig::default(),
        AlignmentConfig {
            match_score: 3,
            mismatch_score: -2,
            gap_open_score: -4,
            gap_extend_score: -2,
            ..AlignmentConfig::default()
        },
        AlignmentConfig {
            match_score: 2,
            mismatch_score: -4,
            gap_open_score: 0,
            gap_extend_score: -2,
            ..AlignmentConfig::default()
        },
    ];
    for round in 0..80usize {
        let qlen = match round {
            0..=34 => round + 1,
            35 => 63,
            36 => 64,
            37 => 65,
            38 => 95,
            39 => 96,
            40 => 127,
            41 => 128,
            42 => 160,
            43 => 512,
            _ => r.random_range(1..=160),
        };
        let mut q = random_bases(&mut r, qlen);
        let mut c = if round % 3 == 0 {
            let mut m = mutate(&mut r, &q, 180, true);
            m.extend_from_slice(&random_bases(&mut r, 40));
            m
        } else {
            random_bases(&mut r, qlen + 80)
        };
        // Inject lowercase and unknown bases (must never match even N vs N).
        if round % 4 == 0 && q.len() >= 5 {
            q[2] = b'N';
            c[2] = b'N';
            q[4] = q[4].to_ascii_lowercase();
        }
        let cfg = configs[round % configs.len()];
        let expected = reference_score(&q, &c, cfg).min(255) as u8;
        // With barrier = 255, striped SW must return the exact clamped reference score.
        // SAFETY: AVX2 support verified above.
        let got_full = unsafe {
            super::driver::striped_u8_score(
                &q,
                &c,
                cfg.match_score as u8,
                (-cfg.mismatch_score) as u8,
                (-cfg.gap_open_score) as u8,
                (-cfg.gap_extend_score) as u8,
                255,
            )
        };
        assert_eq!(got_full, expected, "round={round} qlen={qlen} cfg={cfg:?}");

        // With barrier = 64, must agree exactly when expected < 64 and return >= 64 otherwise.
        // SAFETY: AVX2 support verified above.
        let got_bar = unsafe {
            super::driver::striped_u8_score(
                &q,
                &c,
                cfg.match_score as u8,
                (-cfg.mismatch_score) as u8,
                (-cfg.gap_open_score) as u8,
                (-cfg.gap_extend_score) as u8,
                64,
            )
        };
        if expected < 64 {
            assert_eq!(got_bar, expected, "barrier round={round} qlen={qlen}");
        } else {
            assert!(
                got_bar >= 64,
                "barrier under-reported: {got_bar} < 64 (exp {expected})"
            );
        }
    }
}

#[test]
fn extreme_penalties_match() {
    let mut fast_ws = AlignmentWorkspace::default();
    let mut scalar_ws = AlignmentWorkspace::scalar();
    let mut r = rng(0x1320_a11a);
    let flank = random_bases(&mut r, 64);
    let core = random_bases(&mut r, 120);
    let dead_q = [flank.clone(), vec![b'N'; 64], core.clone()].concat();
    let dead_c = [random_bases(&mut r, 128), core].concat();

    let cases = [
        (
            b"A".as_slice(),
            b"A".as_slice(),
            AlignmentConfig {
                mismatch_score: i32::MIN,
                ..AlignmentConfig::default()
            },
        ),
        (
            dead_q.as_slice(),
            dead_c.as_slice(),
            AlignmentConfig {
                mismatch_score: i32::MIN,
                ..AlignmentConfig::default()
            },
        ),
        (
            dead_q.as_slice(),
            dead_c.as_slice(),
            AlignmentConfig {
                gap_open_score: i32::MIN,
                ..AlignmentConfig::default()
            },
        ),
        (
            dead_q.as_slice(),
            dead_c.as_slice(),
            AlignmentConfig {
                gap_extend_score: i32::MIN,
                ..AlignmentConfig::default()
            },
        ),
    ];

    for (idx, (q, c, cfg)) in cases.into_iter().enumerate() {
        let inp = AlignmentInput {
            query: q,
            query_offset: 0,
            contig: c,
            contig_offset: 0,
        };
        assert_eq!(
            fast_ws.align_fast(inp, Strand::Forward, cfg),
            scalar_ws.align(inp, Strand::Forward, cfg),
            "extreme penalty case {idx}"
        );
    }
}

#[test]
fn innermost_spacer_trim() {
    let unit = [&[b'C'; 16][..], &[b'N'; 64]].concat();
    let flank = unit.repeat(9);
    let mut tail = flank.clone();
    tail.reverse();
    let query = [&flank[..], &[b'A'; 600], &tail].concat();
    let contig = vec![b'A'; query.len()];
    let mut workspace = AlignmentWorkspace::default();
    let mut cut = |reach, right| {
        workspace
            .trim_spacer(&query, &contig, config(), reach, right)
            .map(|(cut, _)| cut)
    };
    let reach = flank.len();
    assert_eq!(cut(reach, false), Some(reach));
    assert_eq!(cut(reach, true), Some(query.len() - reach));
    // A spacer extending past the limit cannot be used as a shorter barrier.
    let earlier = reach - unit.len();
    assert_eq!(cut(reach - 1, false), Some(earlier));
    assert_eq!(cut(reach - 1, true), Some(query.len() - earlier));
}

#[test]
fn spacer_crossing_exact() {
    let mut r = rng(0x64a0_c055);
    let (mut fast, mut scalar) = (AlignmentWorkspace::default(), AlignmentWorkspace::scalar());
    let cfg = AlignmentConfig::default();
    let mut check = |q: &[u8], c: &[u8], probe: WfaProbe<'_>, tag: &str| {
        for strand in [Strand::Forward, Strand::Reverse] {
            let rev = strand.is_reverse();
            let owned;
            let contig = if rev {
                owned = crate::seeds::reverse_complement(c);
                owned.as_slice()
            } else {
                c
            };
            let inp = AlignmentInput {
                query: q,
                query_offset: 11,
                contig,
                contig_offset: 23,
            };
            assert_eq!(
                fast.align_probed(inp, strand, cfg, probe),
                scalar.align(inp, strand, cfg),
                "{tag} {strand:?}"
            );
        }
    };

    fn mk<'a>(cap: i32, side: usize, anchor: Option<&'a [(usize, usize)]>) -> WfaProbe<'a> {
        WfaProbe {
            cap,
            left: side,
            right: side,
            anchor,
            guide: &[],
        }
    }

    // High-scoring adjacent contigs beyond 512 bp (flank_best >> barrier, exit_score < 0).
    let (adj, core) = (random_bases(&mut r, 320), random_bases(&mut r, 1024));
    let (pad_q, pad_c) = (random_bases(&mut r, 700), random_bases(&mut r, 764));
    let sp = &[b'N'; 64][..];
    for mutated in [false, true] {
        let body = if mutated {
            mutate(&mut r, &core, 15, true)
        } else {
            core.clone()
        };
        let q = [&adj[..], &pad_q, sp, &core, sp, &pad_q, &adj].concat();
        let c = [&adj[..], &pad_c, &body, &pad_c, &adj].concat();
        let at = 320 + 700 + 64;
        let pts = [(at + 16, at + 16), (at + 960, at + 960)];
        check(&q, &c, mk(512, at, Some(&pts)), "adjacent contig");
    }

    // Crossing thresholds around 64-N (exit_score < 0, == 0, > 0) with indels near spacer.
    let probe = mk(160, 100, None);
    for len in [33usize, 34, 35, 36, 40] {
        let (flank, body, gap) = (
            random_bases(&mut r, len),
            random_bases(&mut r, 300),
            random_bases(&mut r, 4),
        );
        check(
            &[&flank[..], &gap, sp, &body].concat(),
            &[&flank[..], &body].concat(),
            probe,
            "left",
        );
        check(
            &[&body[..], sp, &gap, &flank].concat(),
            &[&body[..], &flank].concat(),
            probe,
            "right",
        );
    }

    // Earlier-diagonal exact tie (including lowercase) must match scalar tie-breaking.
    let unit = random_bases(&mut r, 120);
    let q_tie = [sp, &unit, sp].concat();
    let c_tie = [&unit.to_ascii_lowercase()[..], b"AAAA", &unit, &[b'T'; 60]].concat();
    check(&q_tie, &c_tie, mk(512, 64, None), "tie");

    // Multi-spacer flanks > 1024 bp and > query.len()/2, plus symmetric m > n exact match.
    let small_core = random_bases(&mut r, 400);
    let long_flank = [
        &random_bases(&mut r, 400)[..],
        sp,
        &random_bases(&mut r, 400),
        sp,
        &random_bases(&mut r, 400),
        sp,
    ]
    .concat();
    let q_multi = [&long_flank[..], &small_core, &long_flank].concat();
    let c_multi = [
        &random_bases(&mut r, long_flank.len())[..],
        &mutate(&mut r, &small_core, 20, true),
        &random_bases(&mut r, long_flank.len()),
    ]
    .concat();
    check(&q_multi, &c_multi, mk(160, long_flank.len(), None), "multi");
    let q_wider = [
        sp,
        &random_bases(&mut r, 30),
        &small_core,
        &random_bases(&mut r, 30),
        sp,
    ]
    .concat();
    check(&q_wider, &small_core, mk(0, 64, None), "sym_exact");
    assert!(
        fast.trim_spacer(&q_multi, &c_multi, cfg, long_flank.len(), false)
            .is_some()
    );
    assert!(
        fast.trim_spacer(&q_multi, &c_multi, cfg, long_flank.len(), true)
            .is_some()
    );
}
