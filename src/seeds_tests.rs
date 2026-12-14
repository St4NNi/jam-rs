//! Tests of seed selection, query k-mers and the entropy filter against direct computations.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::*;
use crate::test_support::{random_bases, rng};
use std::collections::BTreeSet;

impl Seeder {
    /// No window gives ten bases a valid odd anchor. Only the ungated lookup code applies.
    pub(crate) fn ten_base_lookup() -> Self {
        let scheme = SeedScheme::for_window(10, 3);
        assert!(Self::new(scheme).is_err());
        let widths = scheme.tier_widths();
        Self {
            scheme,
            passes: Vec::new(),
            safe_max: 0,
            gate: None,
            widths,
            keys: KeyPacking::new(10),
            main_mix: KeyMixer::new(widths.main),
            strand_mix: KeyMixer::new(widths.main),
            density: 0.0,
        }
    }
}

fn scheme(k: u8, w: u16, min_entropy: f64) -> SeedScheme {
    SeedScheme {
        min_entropy,
        ..SeedScheme::for_window(k, w)
    }
}

fn collect(sequence: &[u8], scheme: SeedScheme) -> Vec<Kmer> {
    let mut seeds = Vec::new();
    Seeder::new(scheme)
        .unwrap()
        .seeds(sequence, |seed| seeds.push(seed));
    seeds
}

fn encode(kmer: &[u8]) -> (u64, u64) {
    let forward = kmer.iter().fold(0u64, |value, byte| {
        (value << 2) | u64::from(base_code(*byte).unwrap())
    });
    let reverse = kmer.iter().rev().fold(0u64, |value, byte| {
        (value << 2) | (3 - u64::from(base_code(*byte).unwrap()))
    });
    (forward, reverse)
}

fn entropy_of(kmer: &[u8]) -> f64 {
    let mut counts = [0usize; 4];
    for byte in kmer {
        counts[usize::from(base_code(*byte).unwrap())] += 1;
    }
    shannon_entropy(counts, kmer.len())
}

/// The leftmost minimum of every full minimizer window of `hashes` (one clean run starting at `offset`),
/// or of the whole run when it is shorter than one.
fn sliding_minima(hashes: &[u64], offset: usize, w: usize, selected: &mut Vec<u64>) {
    if hashes.is_empty() {
        return;
    }
    let first = selected.len();
    for end in w..=hashes.len() {
        let slice = &hashes[end - w..end];
        let best = (0..w).min_by_key(|i| (slice[*i], *i)).unwrap();
        let position = (offset + end - w + best) as u64;
        if selected[first..].last() != Some(&position) {
            selected.push(position);
        }
    }
    if hashes.len() < w {
        let best = (0..hashes.len()).min_by_key(|i| (hashes[*i], *i)).unwrap();
        selected.push((offset + best) as u64);
    }
}

/// Clean runs of `sequence` with the offset of their first base.
fn clean_runs(sequence: &[u8]) -> impl Iterator<Item = (usize, &[u8])> {
    sequence
        .split(|byte| base_code(*byte).is_none())
        .map(move |run| (run.as_ptr() as usize - sequence.as_ptr() as usize, run))
}

#[test]
fn strands_agree() {
    let sequence = random_bases(&mut rng(99), 20_000);
    let reverse = reverse_complement(&sequence);
    let scheme = scheme(25, 100, 0.0);
    let forward = collect(&sequence, scheme);
    let mut mirrored: Vec<Kmer> = collect(&reverse, scheme)
        .into_iter()
        .map(|seed| Kmer {
            position: sequence.len() as u64 - 25 - seed.position,
            reverse: !seed.reverse,
            ..seed
        })
        .collect();
    mirrored.reverse();
    assert_eq!(forward, mirrored);
    let density = forward.len() as f64 / sequence.len() as f64;
    assert!((0.015..0.025).contains(&density), "density {density}");
    let gaps = forward
        .windows(2)
        .map(|pair| pair[1].position - pair[0].position);
    assert!(gaps.max().unwrap() <= 100);
}

#[test]
fn shared_windows_agree() {
    let left = random_bases(&mut rng(5), 3000);
    let mut right = random_bases(&mut rng(6), 2000);
    right.extend_from_slice(&left[1000..2000]);
    let scheme = scheme(21, 50, 1.0);
    let hashes = |seeds: Vec<Kmer>, from: u64, to: u64| -> Vec<u64> {
        seeds
            .into_iter()
            .filter(|seed| (from..to).contains(&seed.position))
            .map(|seed| seed.hash)
            .collect()
    };
    // Seeds whose whole minimizer window lies in the shared stretch are selected in both sequences.
    let inner = hashes(collect(&left, scheme), 1070, 1930);
    let other = hashes(collect(&right, scheme), 2000, 3000);
    assert!(!inner.is_empty());
    assert!(inner.iter().all(|hash| other.contains(hash)));
}

#[test]
fn low_entropy_skipped() {
    let low = scheme(21, 10, 1.0);
    let ordinary = |sequence: &[u8], scheme| {
        let seeder = Seeder::new(scheme).unwrap();
        collect(sequence, scheme)
            .into_iter()
            .filter(|seed| {
                let kmer = &sequence[seed.position as usize..seed.position as usize + 21];
                seeder.passes_entropy(encode(kmer).0)
            })
            .count()
    };
    assert_eq!(ordinary(&[b'A'; 500], low), 0);
    // An odd k-mer of a dinucleotide repeat holds 11 and 10 of two bases, below 1 bit.
    let repeat = b"AT".repeat(100);
    assert_eq!(ordinary(&repeat, low), 0);
    assert!(ordinary(&repeat, scheme(21, 10, 0.9)) > 0);
    assert!(ordinary(&[b'A'; 500], scheme(21, 10, 0.0)) > 0);
}

#[test]
fn scheme_ranges_checked() {
    assert!(scheme(0, 10, 1.0).validate().is_err());
    assert!(scheme(33, 10, 1.0).validate().is_err());
    assert!(scheme(21, 0, 1.0).validate().is_err());
    assert!(scheme(21, 10, 2.5).validate().is_err());
    assert!(scheme(21, 10, f64::NAN).validate().is_err());
    assert!(scheme(21, 10, 1.0).validate().is_ok());
    // Anchors of 7 + (k - 7) mod w bases when k > w, else k bases, must be odd and at least 9.
    for (k, w) in [
        (8, 100),
        (24, 100),
        (20, 10),
        (13, 5),
        (22, 10),
        (25, 1),
        (25, 2),
    ] {
        assert!(scheme(k, w, 1.0).validate().is_err(), "{k} {w}");
    }
    assert!(Seeder::new(scheme(22, 10, 1.0)).is_err());
    assert!(scheme(25, u16::MAX, 1.0).validate().is_ok());
    for scheme in schemes() {
        assert!(scheme.validate().is_ok(), "{scheme:?}");
    }
    // A gate of 1 to 8192 ranks is required with k <= w, and none with k > w.
    for gate_ranks in [0, 1, 511, 512, 513, 640, 768, 1024, 8192, 8193] {
        let gated = SeedScheme {
            gate_ranks,
            ..scheme(25, 100, 1.0)
        };
        let ungated = SeedScheme {
            gate_ranks,
            ..scheme(21, 10, 1.0)
        };
        let valid = (1..=8192).contains(&gate_ranks);
        assert_eq!(gated.validate().is_ok(), valid, "{gate_ranks}");
        assert_eq!(Seeder::new(gated).is_ok(), valid, "{gate_ranks}");
        assert_eq!(ungated.validate().is_ok(), gate_ranks == 0, "{gate_ranks}");
    }
    assert_eq!(scheme(25, 100, 1.0).gate_ranks, 1024);
    assert_eq!(SeedScheme::default().tier_widths().main, 46);
    assert_eq!(scheme(21, 10, 1.0).gate_ranks, 0);
    assert_eq!(SeedScheme::default(), SeedScheme::for_window(25, 90));
}

#[test]
fn low_run_seeds() {
    let scheme = scheme(21, 100, 1.0);
    let flank = random_bases(&mut rng(3), 500);
    let with_run = |length: usize| {
        let mut sequence = flank.clone();
        sequence.extend(std::iter::repeat_n(b'A', length));
        sequence.extend(random_bases(&mut rng(4), 500));
        sequence
    };
    let seeder = Seeder::new(scheme).unwrap();
    let mut poly = 0;
    seeder.query_kmers(&[b'A'; 21], |kmer| poly = kmer.hash);
    assert!(seeder.widths().is_overflow(poly));
    let low = |sequence: &[u8]| -> Vec<Kmer> {
        collect(sequence, scheme)
            .into_iter()
            .filter(|seed| seed.hash == poly)
            .collect()
    };
    // A dip shorter than a window yields to the ordinary seeds around it, with no gap.
    let dip = with_run(50);
    assert!(low(&dip).is_empty());
    let mut positions: Vec<u64> = collect(&dip, scheme)
        .iter()
        .map(|seed| seed.position)
        .collect();
    positions.sort_unstable();
    assert!(positions.windows(2).all(|pair| pair[1] - pair[0] <= 100));
    // A clean run of only such k-mers, shorter than a window, gets one seed of its own.
    assert_eq!(low(&[b'A'; 50]).len(), 1);
    let sequence = with_run(1200);
    let seeds = low(&sequence);
    assert!(seeds.len() >= 12);
    assert!(
        seeds
            .iter()
            .all(|seed| (480..500 + 1200).contains(&(seed.position as usize)))
    );
    // The query side gives every k-mer its exact key, so it finds the run's seed.
    let mut query = Vec::new();
    seeder.query_kmers(&[b'A'; 1200], |kmer| query.push(kmer.hash));
    assert_eq!(query.len(), 1200 - 20);
    assert!(query.iter().all(|hash| *hash == seeds[0].hash));
}

#[test]
fn low_complexity_minima() {
    // Random sequence, homopolymers, skewed two-base repeats, a short all-low run, a stretch of
    // more than one block of windows, and breaks, against every k-mer's entropy computed alone.
    let mut sequence = random_bases(&mut rng(7), 3000);
    sequence.extend(std::iter::repeat_n(b'T', 400));
    sequence.extend(b"AAAT".repeat(150));
    sequence.extend(random_bases(&mut rng(8), 50));
    sequence.push(b'N');
    sequence.extend(b"CCCG".repeat(60));
    sequence.extend(random_bases(&mut rng(9), 2000));
    sequence.push(b'N');
    sequence.extend(std::iter::repeat_n(b'G', 60));
    sequence.push(b'N');
    sequence.extend(random_bases(&mut rng(10), 500));
    sequence.extend(std::iter::repeat_n(b'A', BLOCK_WINDOWS + 900));
    sequence.extend(random_bases(&mut rng(11), 300));
    for (k, min_entropy) in [(21u8, 1.0), (25, 1.0), (15, 1.2)] {
        let k_bases = usize::from(k);
        let mut expected = Vec::new();
        for (offset, run) in clean_runs(&sequence).filter(|(_, run)| run.len() >= k_bases) {
            let kmers: Vec<(bool, u64)> = run
                .windows(k_bases)
                .map(|kmer| {
                    let (forward, reverse) = encode(kmer);
                    (
                        entropy_of(kmer) < min_entropy,
                        jamhash::jamhash_u64(forward.min(reverse)),
                    )
                })
                .collect();
            // Stretches shorter than a window yield, unless the run holds no other k-mer.
            let all_low = kmers.iter().all(|(low, _)| *low);
            let groups = kmers.chunk_by(|a, b| a.0 == b.0).filter(|group| group[0].0);
            for group in groups.filter(|group| all_low || group.len() >= 100) {
                let start = (group.as_ptr() as usize - kmers.as_ptr() as usize)
                    / std::mem::size_of::<(bool, u64)>();
                let hashes: Vec<u64> = group.iter().map(|(_, hash)| *hash).collect();
                sliding_minima(&hashes, offset + start, 100, &mut expected);
            }
        }
        let seeder = Seeder::new(scheme(k, 100, min_entropy)).unwrap();
        let mut found = Vec::new();
        seeder.seeds(&sequence, |seed| {
            let kmer = &sequence[seed.position as usize..seed.position as usize + k_bases];
            if !seeder.passes_entropy(encode(kmer).0) {
                found.push(seed.position);
            }
        });
        assert_eq!(found, expected, "k {k}");
        assert!(!found.is_empty());
    }
}

#[test]
fn query_kmers_complete() {
    let mut query = random_bases(&mut rng(11), 400);
    query[200] = b'N';
    let seeder = Seeder::new(scheme(15, 10, 1.0)).unwrap();
    let mut kmers = Vec::new();
    seeder.query_kmers(&query, |kmer| kmers.push(kmer));
    let expected: Vec<u64> = (0..=400 - 15)
        .filter(|start| !(*start..start + 15).contains(&200))
        .map(|start| start as u64)
        .collect();
    assert_eq!(
        kmers.iter().map(|kmer| kmer.position).collect::<Vec<_>>(),
        expected
    );
    for kmer in &kmers {
        let start = kmer.position as usize;
        let (forward, reverse) = encode(&query[start..start + 15]);
        assert_eq!(kmer.reverse, reverse < forward);
        let key = unmix_key(kmer.hash, seeder.widths().main);
        assert_eq!(strand_word(key, 15), forward.min(reverse));
    }
}

#[test]
fn neighbours_cover_substitutions() {
    let query = random_bases(&mut rng(12), 60);
    let seeder = Seeder::new(scheme(15, 10, 1.0)).unwrap();
    let mut neighbours = std::collections::HashSet::new();
    let mut count = 0;
    seeder.query_neighbours(&query, |kmer| {
        neighbours.insert((kmer.position, kmer.hash, kmer.reverse));
        count += 1;
    });
    assert_eq!(count, (60 - 15 + 1) * 15 * 3);
    for at in 0..60 {
        for base in *b"ACGT" {
            if base == query[at] {
                continue;
            }
            let mut changed = query.clone();
            changed[at] = base;
            seeder.query_kmers(&changed, |kmer| {
                let start = kmer.position as usize;
                if (start..start + 15).contains(&at) {
                    assert!(neighbours.contains(&(kmer.position, kmer.hash, kmer.reverse)));
                }
            });
        }
    }
}

#[test]
fn two_neighbours_cover() {
    let query = random_bases(&mut rng(14), 40);
    let seeder = Seeder::new(scheme(15, 10, 1.0)).unwrap();
    let mut neighbours = std::collections::HashSet::new();
    let mut count = 0;
    seeder.query_neighbours_two(&query, |kmer| {
        neighbours.insert((kmer.position, kmer.hash, kmer.reverse));
        count += 1;
    });
    // 9 * C(15, 2) per k-mer, all different.
    assert_eq!(count, (40 - 15 + 1) * 945);
    assert_eq!(neighbours.len(), count);
    for (first, second) in [(0, 1), (3, 17), (20, 39), (5, 6), (10, 24)] {
        let mut changed = query.clone();
        for at in [first, second] {
            changed[at] = if changed[at] == b'A' { b'C' } else { b'A' };
        }
        seeder.query_kmers(&changed, |kmer| {
            let start = kmer.position as usize;
            let range = start..start + 15;
            if range.contains(&first) && range.contains(&second) {
                assert!(neighbours.contains(&(kmer.position, kmer.hash, kmer.reverse)));
            }
        });
    }
}

fn compare_emission(seeder: &Seeder, query: &[u8], indels: bool) {
    let mut expected = Vec::new();
    let mut add = |kmer: Kmer| {
        if kmer.position == 0 {
            expected.push(kmer.hash);
        }
    };
    seeder.query_kmers(query, &mut add);
    seeder.query_neighbours(query, &mut add);
    seeder.query_neighbours_two(query, &mut add);
    if indels {
        seeder.query_neighbours_indel_at(query, true, add);
    }
    expected.sort_unstable();
    let total = expected.len() as u64;
    for main_only in [false, true] {
        let mut keys = Vec::new();
        let made = seeder.emit_lookups(
            query,
            2,
            indels,
            |_| main_only,
            |raw, overflow| {
                keys.push(raw | if overflow { OVERFLOW_TAG } else { 0 });
            },
        );
        if main_only {
            expected.retain(|&key| !seeder.widths().is_overflow(key));
        }
        keys.sort_unstable();
        assert_eq!(made, total);
        assert!(keys == expected);
    }
}

#[test]
fn gated_flanks_match() {
    for w in [90, 85, 100] {
        let seeder = Seeder::build(SeedScheme::for_window(25, w)).unwrap();
        let gate = seeder.gate.as_ref().unwrap();
        for (flank, passes) in [(0, false), (encode(b"CGTACGTAC").0, true)] {
            for (middle, hit) in [(0, true), (1, false)] {
                let word = (flank << 32) | (middle << 18) | flank;
                assert_eq!(gate.below_hit(middle as usize), hit);
                assert_eq!(seeder.passes_entropy(word), passes);
                compare_emission(&seeder, &test_window(word), false);
            }
        }
    }
}

#[test]
fn filtered_changes_match() {
    let mut draws = rng(829);
    for scheme in [
        scheme(25, 100, 1.0),
        scheme(25, 100, 1.5),
        scheme(21, 100, 1.0),
        scheme(25, 10, 1.0),
    ] {
        let seeder = Seeder::new(scheme).unwrap();
        let repeats = [vec![b'A'; 26], b"ACAC".repeat(7)];
        for query in repeats
            .into_iter()
            .chain((0..32).map(|_| random_bases(&mut draws, 26)))
        {
            for length in [24, 25, 26] {
                compare_emission(&seeder, &query[..length], true);
                compare_emission(&seeder, &reverse_complement(&query[..length]), true);
            }
        }
    }
}

fn test_window(word: u64) -> Vec<u8> {
    (0..25)
        .rev()
        .map(|at| b"ACGT"[((word >> (2 * at)) & 3) as usize])
        .collect()
}

#[test]
fn deletion_needs_entropy() {
    let seeder = Seeder::new(scheme(25, 100, 1.0)).unwrap();
    let word = 0x1054100704655;
    let mut query = test_window(word);
    query.push(b'A');
    let mut mutant = query.clone();
    mutant.remove(20);
    mutant[14] = b'A';
    let (forward, reverse) = encode(&mutant);
    assert_eq!(seeder.base_counts(word), [11, 12, 1, 1]);
    assert_eq!(seeder.base_counts(forward), [13, 12, 0, 0]);
    assert!(seeder.gate.as_ref().unwrap().open_rank(forward).is_some());
    assert!(
        seeder
            .widths()
            .is_overflow(seeder.query_hash(forward, reverse))
    );
    compare_emission(&seeder, &query, true);
}

#[test]
fn covered_blockers_rechecked() {
    let seeder = Seeder::new(scheme(25, 100, 1.0)).unwrap();
    let word = 0x7335abb1e40fu64;
    let rank = |start: usize| ranks()[((word >> (2 * (18 - start))) & 0x3fff) as usize];
    assert_eq!(rank(9), 829);
    let blockers: Vec<_> = (0..19).filter(|&j| j != 9 && rank(j) <= rank(9)).collect();
    assert_eq!(blockers, [5, 16, 17]);
    assert!(
        blockers
            .iter()
            .all(|&j| (COVER[6] | COVER[17]) & (1 << j) != 0)
    );
    for left in 1..4 {
        for right in 1..4 {
            let mutant = word ^ (left << 36) ^ (right << 14);
            assert!(seeder.gate.as_ref().unwrap().open_rank(mutant).is_none());
        }
    }
    compare_emission(&seeder, &test_window(word), true);
}

#[test]
fn intact_pairs_survive() {
    let bases = random_bases(&mut rng(842), 26);
    for source in [bases.clone(), reverse_complement(&bases)] {
        let window = |length| QueryWindow::new(&source[..length], 25).unwrap();
        let (short, exact, long) = (window(24), window(25), window(26));
        for (window, indels, expected) in [
            (&short, true, 18),
            (&exact, false, 12),
            (&exact, true, 30),
            (&long, true, 42),
        ] {
            let mut probes = 0;
            assert!(!window.matches_pairs(indels, |_| {
                probes += 1;
                false
            }));
            assert_eq!(probes, expected);
        }
        let check = |window: &QueryWindow, word, indels| {
            for target in [word, reverse_code(word, 25)] {
                let mut keys = [0; 6];
                let mut next = 0;
                target_pairs(target, |key| {
                    keys[next] = key;
                    next += 1;
                    false
                });
                assert!(window.matches_pairs(indels, |key| keys.contains(&key)));
            }
        };
        let substitutions = |window: &QueryWindow, target: &[u8]| {
            let word = encode(target).0;
            check(window, word, true);
            for output in 0..25 {
                for change in 1..4 {
                    check(window, word ^ (change << (2 * (24 - output))), true);
                }
            }
        };
        for insertion in 1..24 {
            for &added in b"ACGT" {
                let mut target = source[..24].to_vec();
                target.insert(insertion, added);
                substitutions(&short, &target);
            }
        }
        for deletion in 1..25 {
            let mut target = source.clone();
            target.remove(deletion);
            substitutions(&long, &target);
        }
        let word = encode(&source[..25]).0;
        for first in 0..25 {
            for second in first + 1..25 {
                for a in 1..4 {
                    for b in 1..4 {
                        check(
                            &exact,
                            word ^ (a << (2 * first)) ^ (b << (2 * second)),
                            false,
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn entropy_counts_match() {
    let sequence = random_bases(&mut rng(13), 2000);
    for (k, w) in [(9u8, 10), (15, 10), (25, 10), (32, 23)] {
        let seeder = Seeder::new(scheme(k, w, 1.3)).unwrap();
        for kmer in sequence.windows(usize::from(k)).step_by(7) {
            assert_eq!(
                seeder.passes_entropy(encode(kmer).0),
                entropy_of(kmer) >= 1.3,
                "k {k}"
            );
        }
    }
}

#[test]
fn base_helpers_agree() {
    assert_eq!(base_code(b'g'), Some(2));
    assert_eq!(base_code(b'N'), None);
    assert_eq!(complement(b'a'), b'T');
    assert_eq!(reverse_complement(b"AACGTNr"), b"YNACGTT");
    let mut found = Vec::new();
    kmers(b"ACGTNacgta", 3, |code| found.push(code));
    let starts: Vec<usize> = found.iter().map(|code| code.position).collect();
    assert_eq!(starts, [0, 1, 5, 6, 7]);
    assert_eq!(
        (found[0].forward, found[0].reverse),
        (0b00_01_10, 0b01_10_11)
    );
    assert_eq!(found[0].canonical(), 0b00_01_10);
}

#[test]
fn repeats_masked() {
    let mut random = rng(0xd05);
    for period in [&b"A"[..], b"AT", b"ACG", b"AAGT", b"ACGTTG"] {
        let mut repeat: Vec<u8> = period.iter().copied().cycle().take(2_000).collect();
        // Scattered substitutions, about one in 60 bases, leave the repeat masked.
        for at in (30..2_000).step_by(60) {
            repeat[at] = if repeat[at] == b'C' { b'G' } else { b'C' };
        }
        assert_eq!(
            low_complexity_mask(&repeat),
            vec![0..2_000],
            "period {period:?}"
        );
        let flanked = [
            random_bases(&mut random, 500),
            repeat[..300].to_vec(),
            random_bases(&mut random, 500),
        ]
        .concat();
        let masked = low_complexity_mask(&flanked);
        assert_eq!(masked.len(), 1, "period {period:?}");
        assert!(masked[0].start <= 520 && masked[0].end >= 780, "{masked:?}");
        assert!(masked[0].start >= 440 && masked[0].end <= 860, "{masked:?}");
    }
}

#[test]
fn ordinary_unmasked() {
    let mut random = rng(0xd06);
    let bases = random_bases(&mut random, 100_000);
    assert!(low_complexity_mask(&bases).is_empty());
    // A short run inside random bases and unknown bases do not make a window simple.
    let run = [
        &bases[..500],
        &[b'A'; 12][..],
        &[b'N'; 40][..],
        &bases[500..1_000],
    ]
    .concat();
    assert!(low_complexity_mask(&run).is_empty());
    assert!(low_complexity_mask(b"AA").is_empty());
    assert_eq!(low_complexity_mask(&[b'T'; 30]), vec![0..30]);
}

#[test]
fn indel_neighbours_cover() {
    let query = random_bases(&mut rng(15), 50);
    let seeder = Seeder::new(scheme(15, 10, 1.0)).unwrap();
    let collect = |substituted: bool| {
        let mut found = std::collections::HashSet::new();
        let mut count = 0;
        seeder.query_neighbours_indel(&query, substituted, |kmer| {
            found.insert((kmer.position, kmer.hash, kmer.reverse));
            count += 1;
        });
        (found, count)
    };
    let (plain, count) = collect(false);
    // 13 places times 4 bases for an added base, 14 places for a removed one.
    assert_eq!(count, (50 - 14 + 1) * 52 + (50 - 16 + 1) * 14);
    let (changed, more) = collect(true);
    assert_eq!(more, count * 46);
    // A seed holding an added or a removed query base inside it, and one substitution.
    for at in [1, 9, 20, 33, 48] {
        let added = [&query[..at], b"G", &query[at..]].concat();
        let removed = [&query[..at], &query[at + 1..]].concat();
        for (copy, end) in [(added, 14), (removed, 15)] {
            let mut substituted = copy.clone();
            let other = (at + 5) % copy.len();
            substituted[other] = if copy[other] == b'A' { b'C' } else { b'A' };
            seeder.query_kmers(&copy, |kmer| {
                let start = kmer.position as usize;
                if start < at && at < start + end {
                    let key = (kmer.position, kmer.hash, kmer.reverse);
                    assert!(plain.contains(&key), "at {at}");
                }
            });
            seeder.query_kmers(&substituted, |kmer| {
                let start = kmer.position as usize;
                if start < at && at < start + end && (start..start + 15).contains(&other) {
                    assert!(changed.contains(&(kmer.position, kmer.hash, kmer.reverse)));
                }
            });
        }
    }
}

/// Random contigs with breaks, lower case, IUPAC codes, homopolymers, short tandem repeats and
/// two-base stretches, for comparing seed selections.
fn mixed_contig(draws: &mut rand::rngs::StdRng, length: usize) -> Vec<u8> {
    let mut contig = Vec::with_capacity(length + 600);
    while contig.len() < length {
        match rand::RngExt::random_range(draws, 0..12) {
            0 => contig.extend(std::iter::repeat_n(
                b"ACGT"[contig.len() % 4],
                1 + contig.len() % 300,
            )),
            1 => {
                let unit_length = rand::RngExt::random_range(draws, 1..7);
                let unit = random_bases(draws, unit_length);
                let times = rand::RngExt::random_range(draws, 1..80);
                contig.extend(unit.repeat(times));
            }
            2 => {
                let length = rand::RngExt::random_range(draws, 1..400);
                for _ in 0..length {
                    contig.push(b"AT"[rand::RngExt::random_range(draws, 0..2)]);
                }
            }
            3 => contig.push(b"NRYnx-"[rand::RngExt::random_range(draws, 0..6)]),
            4 => contig.extend(random_bases(draws, 40).to_ascii_lowercase()),
            _ => {
                let length = rand::RngExt::random_range(draws, 1..600);
                contig.extend(random_bases(draws, length));
            }
        }
    }
    contig
}

#[test]
fn base_codes_match() {
    for byte in 0..=u8::MAX {
        let valid = CODE[usize::from(byte)] != OTHER;
        assert_eq!(is_acgt(byte), valid, "byte {byte}");
        if valid {
            assert_eq!(
                clean_base_code(byte),
                u64::from(CODE[usize::from(byte)]),
                "byte {byte}"
            );
        }
    }
    for len in 0..80 {
        let mut bases = vec![b'A'; len];
        assert_eq!(find_non_acgt(&bases), len);
        if len > 0 {
            for pos in [0, len / 2, len - 1] {
                bases[pos] = b'N';
                assert_eq!(find_non_acgt(&bases), pos);
                bases[pos] = b'a';
            }
        }
    }
}

/// Open-closed schemes with k <= w (gated main tier) and k > w (mod-minimizers): the defaults of
/// indexes and singletons, the smallest k, and anchors shorter than k.
fn schemes() -> Vec<SeedScheme> {
    [
        (25, 90),
        (21, 8),
        (25, 100),
        (21, 10),
        (21, 20),
        (15, 10),
        (9, 9),
        (9, 3),
        (31, 100),
        (11, 30),
        (17, 4),
    ]
    .into_iter()
    .map(|(k, w)| scheme(k, w, 1.0))
    .collect()
}

/// The seeds of the reverse complement of a contig carry the hashes of those of the contig, at
/// mirrored positions where one k-mer has the hash. Exact ties, such as the two k-mers of a reverse
/// palindrome of k + 1 bases, go to the leftmost k-mer on each strand.
#[test]
fn strands_symmetric() {
    let mut draws = rng(0x5eed);
    let (mut seeds, mut shared) = (0, 0);
    for scheme in schemes() {
        let seeder = Seeder::new(scheme).unwrap();
        let k = u64::from(scheme.k);
        for length in [30usize, 120, 5_000] {
            let mut contig = random_bases(&mut draws, length);
            if length > 2_500 {
                contig[2_500] = b'N';
            }
            let mut kmers = HashMap::new();
            seeder.query_kmers(&contig, |kmer| *kmers.entry(kmer.hash).or_insert(0) += 1);
            let mut forward = Vec::new();
            seeder.seeds(&contig, |seed| {
                forward.push((seed.hash, seed.position, seed.reverse))
            });
            let mut backward = Vec::new();
            seeder.seeds(&reverse_complement(&contig), |seed| {
                let mirrored = length as u64 - k - seed.position;
                backward.push((seed.hash, mirrored, !seed.reverse))
            });
            forward.sort_unstable();
            backward.sort_unstable();
            assert!(length < 1_000 || forward.len() > 1, "{scheme:?}");
            // A tie at one hash may select it in a different count of windows per strand.
            let hashes = |seeds: &[(u64, u64, bool)]| seeds.iter().map(|seed| seed.0).collect();
            let (ours, theirs): (BTreeSet<u64>, BTreeSet<u64>) =
                (hashes(&forward), hashes(&backward));
            assert_eq!(ours, theirs, "{scheme:?} length {length}");
            let unique = |seeds: &[(u64, u64, bool)]| -> Vec<(u64, u64, bool)> {
                seeds
                    .iter()
                    .filter(|seed| kmers[&seed.0] == 1)
                    .copied()
                    .collect()
            };
            assert_eq!(
                unique(&forward),
                unique(&backward),
                "{scheme:?} length {length}"
            );
            seeds += forward.len();
            shared += forward.len() - unique(&forward).len();
        }
    }
    assert!(
        seeds > 1_000 && shared > 0,
        "{seeds} seeds, {shared} shared"
    );
}

/// A reverse palindrome of k + 1 bases holds two k-mers of one canonical code. Both strands
/// select the leftmost, so they share one hash at positions one apart once mirrored.
#[test]
fn palindrome_tie_leftmost() {
    let palindrome = b"ACGTTAACGT";
    assert_eq!(reverse_complement(palindrome), palindrome);
    let (first, second) = (encode(&palindrome[..9]), encode(&palindrome[1..]));
    assert_eq!(first.0.min(first.1), second.0.min(second.1));
    for w in [3, 9, 30] {
        let seeder = Seeder::new(scheme(9, w, 1.0)).unwrap();
        let mut forward = Vec::new();
        seeder.seeds(palindrome, |seed| forward.push(seed));
        let mut backward = Vec::new();
        seeder.seeds(&reverse_complement(palindrome), |seed| backward.push(seed));
        assert_eq!(forward.len(), 1, "w {w}");
        assert_eq!(forward, backward, "w {w}");
        assert_eq!(forward[0].position, 0, "w {w}");
    }
}

/// The k-mers of 25 T and 25 ACGT are below the entropy limit at the start only. Every window of
/// w + k - 1 bases, also the suffix that drops the first T, shares a key with the stored seeds.
#[test]
fn low_prefix_shared() {
    let seeder = Seeder::new(SeedScheme::default()).unwrap();
    let sequence = [vec![b'T'; 25], b"ACGT".repeat(25)].concat();
    let mut stored = std::collections::HashSet::new();
    seeder.seeds(&sequence, |seed| {
        stored.insert(seed.hash);
    });
    assert!(!seeder.passes_entropy(encode(&sequence[1..26]).0));
    for (start, window) in sequence.windows(114).enumerate() {
        let mut shared = false;
        seeder.query_kmers(window, |kmer| shared |= stored.contains(&kmer.hash));
        assert!(shared, "window at {start}");
    }
}

/// With the entropy limit, every window of w k-mers of a clean run holds a seed, ordinary or of a
/// low-complexity stretch, and so does a clean run shorter than one window.
#[test]
fn low_windows_covered() {
    let mut draws = rng(0x10c0);
    for scheme in schemes() {
        let seeder = Seeder::new(scheme).unwrap();
        let (k, w) = (usize::from(scheme.k), u64::from(scheme.w));
        for length in [k + 2, 3_000, 30_000] {
            let contig = mixed_contig(&mut draws, length);
            let mut positions = Vec::new();
            seeder.seeds(&contig, |seed| positions.push(seed.position));
            positions.sort_unstable();
            for (offset, run) in clean_runs(&contig).filter(|(_, run)| run.len() >= k) {
                let (start, kmers) = (offset as u64, (run.len() + 1 - k) as u64);
                let held = positions
                    .iter()
                    .filter(|&&at| (start..start + kmers).contains(&at));
                let mut seen = false;
                let mut next = 0u64;
                for at in held.map(|at| at - start) {
                    seen = true;
                    assert!(at < next + w, "{scheme:?} gap before {}", start + at);
                    next = at + 1;
                }
                assert!(seen, "{scheme:?} empty run at {offset}");
                assert!(next + w > kmers, "{scheme:?} gap at the end of {offset}");
            }
        }
    }
}

/// Every window of w k-mers of a clean run holds a seed.
#[test]
fn windows_hold_seeds() {
    let mut draws = rng(0x9a9);
    for scheme in schemes() {
        let scheme = SeedScheme {
            min_entropy: 0.0,
            ..scheme
        };
        let seeder = Seeder::new(scheme).unwrap();
        for length in [usize::from(scheme.k) + 2, 6_000] {
            let contig = random_bases(&mut draws, length);
            let mut positions = Vec::new();
            seeder.seeds(&contig, |seed| positions.push(seed.position));
            let w = u64::from(scheme.w);
            let kmers = (length + 1 - usize::from(scheme.k)) as u64;
            assert!(!positions.is_empty(), "{scheme:?} empty on len {length}");
            assert!(positions.is_sorted_by(|a, b| a < b), "{scheme:?}");
            let mut next = 0u64;
            for &position in &positions {
                assert!(position < next + w, "{scheme:?} gap before {position}");
                next = position + 1;
            }
            assert!(next + w > kmers, "{scheme:?} gap at the end");
        }
    }
}

/// Every seed carries the hash that the query side gives its k-mer. Seeds with k <= w lie
/// mostly in the main tier at the default gate and at 512 ranks, their query k-mers at most the
/// gate's share of ranks; with k > w all lie in it.
#[test]
fn seeds_meet_queries() {
    let contig = random_bases(&mut rng(31), 20_000);
    let narrow = (schemes().into_iter())
        .filter(|scheme| scheme.gate_ranks != 0)
        .map(|scheme| SeedScheme {
            gate_ranks: 512,
            ..scheme
        });
    for scheme in schemes().into_iter().chain(narrow) {
        let seeder = Seeder::new(scheme).unwrap();
        let mut queried = vec![0u64; contig.len()];
        seeder.query_kmers(&contig, |kmer| queried[kmer.position as usize] = kmer.hash);
        let mut batched = Vec::new();
        seeder.query_key_batches::<64>(&contig, |chunk| batched.extend_from_slice(chunk));
        assert_eq!(batched, queried[..batched.len()], "{scheme:?}");
        let mut seeds = Vec::new();
        seeder.seeds(&contig, |seed| seeds.push(seed));
        let at = |seed: &Kmer| queried[seed.position as usize];
        assert!(seeds.iter().all(|seed| at(seed) == seed.hash), "{scheme:?}");
        let main = |hashes: &[u64]| {
            let main = hashes
                .iter()
                .filter(|hash| !seeder.widths().is_overflow(**hash));
            main.count() as f64 / hashes.len() as f64
        };
        let seed_hashes: Vec<u64> = seeds.iter().map(|seed| seed.hash).collect();
        if u16::from(scheme.k) <= scheme.w {
            let (stored, looked) = (main(&seed_hashes), main(&batched));
            let least = match scheme.w {
                90.. => 0.9,
                20.. => 0.6,
                _ => 0.25,
            };
            let share = f64::from(scheme.gate_ranks) / f64::from(RANK_COUNT);
            assert!(
                stored > least && looked < share,
                "{scheme:?} {stored} {looked}"
            );
        } else {
            assert_eq!(main(&seed_hashes), 1.0, "{scheme:?}");
        }
    }
}

/// A 25-mer below the entropy limit whose middle 7-mer opens the gate is a seed of the overflow
/// tier on both the index and the query side, and the shard of a contig of it finds it there.
#[test]
fn low_entropy_overflow() {
    let scheme = SeedScheme::default();
    let seeder = Seeder::new(scheme).unwrap();
    let gate = seeder.gate.as_deref().unwrap();
    // Nine bases of one kind on each side of a 7-mer of a rank below the gate.
    let planted = |rank: usize, base: u64| {
        let flank = (0..9).fold(0, |word, _| (word << 2) | base);
        (flank << 32) | (u64::from(rank_codes()[rank]) << 18) | flank
    };
    let ranks = 0..usize::from(scheme.gate_ranks);
    let mut words = ranks.flat_map(|rank| (0..4).map(move |base| planted(rank, base)));
    let low_open = |word| !seeder.passes_entropy(word) && gate.open_rank(word).is_some();
    let word = words.find(|&word| low_open(word)).unwrap();
    let bases: Vec<u8> = (0..25)
        .rev()
        .map(|at| b"ACGT"[(word >> (2 * at)) as usize & 3])
        .collect();
    let mut key = None;
    seeder.query_kmers(&bases, |kmer| key = Some(kmer.hash));
    let key = key.unwrap();
    assert!(seeder.widths().is_overflow(key));
    let contig = [random_bases(&mut rng(41), 300), b"N".to_vec(), bases].concat();
    let mut seeds = Vec::new();
    seeder.seeds(&contig, |seed| seeds.push(seed));
    assert!(
        seeds
            .iter()
            .any(|seed| seed.position == 301 && seed.hash == key)
    );
    let directory = tempfile::tempdir().unwrap();
    let shard = crate::test_support::shard_with_scheme(directory.path(), &[vec![contig]], scheme);
    let stored = shard.seed_file().find_seeds(&[key]).unwrap()[0];
    assert!(stored.is_some_and(|stored| stored.overflow));
}

/// The gate splits the tiers without moving seeds: every threshold selects the same positions
/// and strands at the same density, and the query side gives each seed its hash.
#[test]
fn gate_preserves_positions() {
    let contig = random_bases(&mut rng(37), 20_000);
    for (k, w) in [(25, 100), (11, 30), (9, 9)] {
        let mut first: Option<Vec<(u64, bool)>> = None;
        let mut last_main = 0;
        for gate_ranks in [512, 640, 768, 1024] {
            let gated = SeedScheme {
                gate_ranks,
                ..scheme(k, w, 1.0)
            };
            let seeder = Seeder::new(gated).unwrap();
            assert_eq!(seeder.density(), scheme(k, w, 1.0).expected_density());
            let mut queried = vec![0u64; contig.len()];
            seeder.query_kmers(&contig, |kmer| queried[kmer.position as usize] = kmer.hash);
            let mut seeds = Vec::new();
            seeder.seeds(&contig, |seed| seeds.push(seed));
            let at = |seed: &Kmer| queried[seed.position as usize];
            assert!(seeds.iter().all(|seed| at(seed) == seed.hash), "{gated:?}");
            let places: Vec<(u64, bool)> = seeds.iter().map(|s| (s.position, s.reverse)).collect();
            assert_eq!(
                first.get_or_insert_with(|| places.clone()),
                &places,
                "{gated:?}"
            );
            let widths = seeder.widths();
            let main = seeds
                .iter()
                .filter(|seed| !widths.is_overflow(seed.hash))
                .count();
            assert!(main >= last_main, "{gated:?} {main}");
            last_main = main;
        }
    }
}

/// The density of open-closed seeds lies between the bound 1 / w and that of minimizers, and
/// matches the seeds of another random contig.
#[test]
fn densities_expected() {
    let contig = random_bases(&mut rng(41), 100_000);
    for scheme in schemes() {
        let density = Seeder::new(scheme).unwrap().density();
        assert_eq!(density, scheme.expected_density());
        let every = SeedScheme {
            min_entropy: 0.0,
            ..scheme
        };
        let mut seeds = 0;
        Seeder::new(every).unwrap().seeds(&contig, |_| seeds += 1);
        let measured = seeds as f64 / (contig.len() + 1 - usize::from(scheme.k)) as f64;
        assert!(
            (measured / density - 1.0).abs() < 0.08,
            "{scheme:?} {measured} {density}"
        );
        let w = f64::from(scheme.w);
        assert!(
            density > 1.0 / w && density < 2.0 / (w + 1.0),
            "{scheme:?} {density}"
        );
    }
}

/// A 7-mer and its reverse complement share a rank, and every rank holds one such pair; the
/// gate agrees with the class of each k-mer.
#[test]
fn ranks_pair_strands() {
    let ranks = ranks();
    let mut seen = vec![0u8; usize::from(RANK_COUNT)];
    for code in 0..1u64 << 14 {
        assert_eq!(ranks[code as usize], ranks[reverse_code(code, 7) as usize]);
        seen[usize::from(ranks[code as usize])] += 1;
    }
    assert!(seen.iter().all(|&count| count == 2));
    let mut draws = rng(43);
    let mut kmers = Vec::new();
    for _ in 0..20_000 {
        let kmer = rand::RngExt::random::<u64>(&mut draws) & kmer_mask(25);
        // The middle 7-mer, or its reverse complement, again at the start: a tied minimum.
        let middle = (kmer >> (2 * 9)) & 0x3fff;
        let copy = [middle, reverse_code(middle, 7)][kmers.len() % 2];
        kmers.extend([kmer, (kmer & kmer_mask(18)) | (copy << (2 * 18))]);
    }
    for gate_ranks in [1, 511, 512, 513, 640, 768, 1024, 8192] {
        let gate = RankGate::new(25, gate_ranks);
        for word in 0..1 << 14 {
            let mask = gate.changes(word);
            for base in 0..RANK_BASES {
                for change in 1..4 {
                    let bit = 1 << (base * 3 + change - 1);
                    let altered = word ^ (change << (2 * (RANK_BASES - 1 - base)));
                    assert_eq!(mask & bit != 0, ranks[altered] < gate_ranks);
                }
            }
        }
        for &kmer in &kmers {
            let reverse = reverse_code(kmer, 25);
            let opens = anchor_class(kmer, 25) < gate_ranks;
            assert_eq!(anchor_class(reverse, 25), anchor_class(kmer, 25));
            assert_eq!(
                gate.open_rank(kmer).is_some(),
                opens,
                "{gate_ranks} {kmer:x}"
            );
            assert_eq!(
                gate.open_rank(reverse).is_some(),
                opens,
                "{gate_ranks} {kmer:x}"
            );
        }
    }
}

/// Homopolymers give strictly rising seeds through the tied windows.
#[test]
fn homopolymer_seeds() {
    let oc = scheme(25, 100, 0.0);
    let seeder = Seeder::new(oc).unwrap();
    let homo = vec![b'A'; 10_000];
    let mut positions = Vec::new();
    seeder.seeds(&homo, |seed| positions.push(seed.position));
    assert!(!positions.is_empty());
    assert!(positions.windows(2).all(|w| w[0] < w[1]));
}

/// A k-mer of a run, kept while windows that hold it are open, for `reference_run`.
#[derive(Clone, Copy, Debug, Default)]
struct RunKmer {
    forward: u64,
    reverse: u64,
    raw: u64,
    passes: bool,
    selected: bool,
}

/// The order of an anchor: class and least 7-mer rank, then jamhash and canonical code.
#[derive(Clone, Copy, Debug, Default, Eq, Ord, PartialEq, PartialOrd)]
struct AnchorOrder {
    order: u16,
    raw: u64,
    canonical: u64,
}

/// The order of a k-mer in the windows that hold it: its least anchor, then its jamhash,
/// canonical code and start.
#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
struct KmerOrder {
    anchor: AnchorOrder,
    raw: u64,
    canonical: u64,
    start: usize,
}

/// The seeds of a contig chosen k-mer by k-mer with a rank queue and a k-mer queue: the
/// reference that `Seeder::seeds` must match exactly, in order.
fn reference_seeds(seeder: &Seeder, contig: &[u8]) -> Vec<Kmer> {
    let k = usize::from(seeder.scheme.k);
    let mut low = LowRuns {
        minimizer: StreamingMinimizer::new(usize::from(seeder.scheme.w)),
        seeds: Vec::new(),
        passing: false,
    };
    let mut seeds = Vec::new();
    for (offset, run) in clean_runs(contig).filter(|(_, run)| run.len() >= k) {
        reference_run(seeder, run, offset, &mut seeds, &mut low);
    }
    seeds.extend(
        low.seeds
            .into_iter()
            .map(|entry| seeder.low_seed(entry, contig)),
    );
    seeds
}

/// The seeds of one clean run for `reference_seeds`, with a ring of w k-mers and the anchor
/// orders of the run. Each window selects its k-mer above the entropy limit of least `KmerOrder`;
/// the other seeds come from full windows of k-mers below it, or from a run of only such k-mers.
fn reference_run(
    seeder: &Seeder,
    run: &[u8],
    offset: usize,
    seeds: &mut Vec<Kmer>,
    low: &mut LowRuns,
) {
    let (k, w) = (usize::from(seeder.scheme.k), usize::from(seeder.scheme.w));
    let anchor = seeder.scheme.anchor_bases();
    let kmers = run.len() + 1 - k;
    let sevenmers = anchor - RANK_BASES + 1;
    let middle = (anchor - RANK_BASES) / 2;
    let ranks = ranks();
    let (kmer_bits, anchor_bits) = (kmer_mask(k as u32), kmer_mask(anchor as u32));
    let (mut forward, mut reverse) = (0u64, 0u64);
    let (mut anchor_forward, mut anchor_reverse, mut sevenmer) = (0u64, 0u64, 0u64);
    let mut anchor_ranks = vec![0u16; sevenmers];
    let mut rank_queue: VecDeque<(u16, usize)> = VecDeque::new();
    let mut ring = vec![RunKmer::default(); w];
    let mut orders = vec![AnchorOrder::default(); kmers + k - anchor];
    let mut queue: VecDeque<KmerOrder> = VecDeque::new();
    let mut emit_slot = |slot: RunKmer, at: usize| {
        if slot.selected {
            seeds.push(Kmer {
                hash: seeder.seed_key(slot.forward, slot.reverse, true),
                position: (offset + at) as u64,
                reverse: slot.reverse < slot.forward,
            });
        }
    };
    low.passing = false;
    for (index, &byte) in run.iter().enumerate() {
        let code = u64::from(base_code(byte).unwrap());
        forward = ((forward << 2) | code) & kmer_bits;
        reverse = (reverse >> 2) | ((3 - code) << (2 * (k - 1)));
        anchor_forward = ((anchor_forward << 2) | code) & anchor_bits;
        anchor_reverse = (anchor_reverse >> 2) | ((3 - code) << (2 * (anchor - 1)));
        sevenmer = ((sevenmer << 2) | code) & 0x3fff;
        if index + 1 >= RANK_BASES {
            let start = index + 1 - RANK_BASES;
            let rank = ranks[sevenmer as usize];
            anchor_ranks[start % sevenmers] = rank;
            while rank_queue.back().is_some_and(|&(back, _)| back > rank) {
                rank_queue.pop_back();
            }
            rank_queue.push_back((rank, start));
        }
        if index + 1 >= anchor {
            let start = index + 1 - anchor;
            while rank_queue.front().is_some_and(|&(_, at)| at < start) {
                rank_queue.pop_front();
            }
            let (least, least_at) = rank_queue[0];
            let alone = rank_queue.get(1).is_none_or(|&(next, _)| next != least);
            let class = if least_at == start + middle && alone {
                0u16
            } else if anchor_ranks[start % sevenmers] == least
                || anchor_ranks[(start + sevenmers - 1) % sevenmers] == least
            {
                1u16
            } else {
                2u16
            };
            let canonical = anchor_forward.min(anchor_reverse);
            orders[start] = AnchorOrder {
                order: (class << 13) | least,
                raw: jamhash::jamhash_u64(canonical),
                canonical,
            };
        }
        if index + 1 < k {
            continue;
        }
        let at = index + 1 - k;
        if at >= w {
            emit_slot(ring[at % w], at - w);
        }
        let canonical = forward.min(reverse);
        let kmer = RunKmer {
            forward,
            reverse,
            raw: jamhash::jamhash_u64(canonical),
            passes: seeder.passes_entropy(canonical),
            selected: false,
        };
        ring[at % w] = kmer;
        if kmer.passes {
            low.passing = true;
            low.minimizer.reset();
            // The anchors inside the k-mer at multiples of w from its start.
            let best = (at..=at + k - anchor).step_by(w).map(|start| orders[start]);
            let order = KmerOrder {
                anchor: best.min().unwrap(),
                raw: kmer.raw,
                canonical,
                start: at,
            };
            while queue.back().is_some_and(|back| *back > order) {
                queue.pop_back();
            }
            queue.push_back(order);
        } else {
            let entry = MinEntry {
                hash: kmer.raw,
                pos_flags: (offset + at) as u64
                    | (u64::from(kmer.reverse < kmer.forward) << REVERSE_SHIFT),
            };
            low.seeds.extend(low.minimizer.push(entry));
        }
        if at + 1 < w {
            continue;
        }
        while queue.front().is_some_and(|order| order.start + w <= at) {
            queue.pop_front();
        }
        if let Some(best) = queue.front() {
            ring[best.start % w].selected = true;
        }
    }
    // A run shorter than one window selects once among all its k-mers.
    if kmers < w
        && let Some(best) = queue.front()
    {
        ring[best.start % w].selected = true;
    }
    for at in kmers.saturating_sub(w)..kmers {
        emit_slot(ring[at % w], at);
    }
    let short = low.minimizer.finish();
    if !low.passing {
        low.seeds.extend(short);
    }
}

/// The seeds of the block scanner, with and without AVX2, are exactly those of the reference in
/// the same order, for every scheme on mixed contigs, also shorter than one k-mer or one window.
#[test]
fn seeds_match_reference() {
    let mut draws = rng(0xc0ffee);
    let (mut seeds, mut low_count) = (0, 0);
    for scheme in schemes() {
        let seeder = Seeder::new(scheme).unwrap();
        let k = usize::from(scheme.k);
        for length in [0, 1, 5, 24, 25, 26, 130, 3000, 40_000] {
            let contig = mixed_contig(&mut draws, length);
            let mut found = Vec::new();
            seeder.seeds(&contig, |seed| found.push(seed));
            assert_eq!(
                found,
                reference_seeds(&seeder, &contig),
                "{scheme:?} {length}"
            );
            let mut portable = Vec::new();
            seeder.seeds_with(
                &contig,
                &mut SeedScratch::new(scheme),
                simd::portable(),
                |seed| portable.push(seed),
            );
            assert_eq!(portable, found, "{scheme:?} {length}");
            seeds += found.len();
            let low = |seed: &&Kmer| {
                let at = seed.position as usize;
                !seeder.passes_entropy(encode(&contig[at..at + k]).0)
            };
            low_count += found.iter().filter(low).count();
        }
    }
    assert!(
        seeds > 20_000 && low_count > 1_000,
        "{seeds} seeds, {low_count} low-complexity"
    );
}

/// Runs that end at, before or after the edges of scanner blocks, short runs, homopolymers,
/// periodic repeats and broken runs give exactly the seeds of the reference on both paths.
#[test]
fn blocks_match_reference() {
    let mut draws = rng(0xb10c);
    let wide = [scheme(32, 23, 1.0), scheme(25, 5_000, 1.0)];
    for scheme in schemes().into_iter().chain(wide) {
        let seeder = Seeder::new(scheme).unwrap();
        let (k, w) = (usize::from(scheme.k), usize::from(scheme.w));
        let windows = [
            1,
            BLOCK_WINDOWS - 1,
            BLOCK_WINDOWS,
            BLOCK_WINDOWS + 1,
            2 * BLOCK_WINDOWS + 17,
        ];
        let mut lengths: Vec<usize> = windows.iter().map(|count| count + w + k - 2).collect();
        lengths.extend([k, k + w / 2, w + k - 2, w + k - 1, w + k]);
        let mut contigs: Vec<Vec<u8>> = lengths
            .iter()
            .map(|&n| random_bases(&mut draws, n))
            .collect();
        contigs.push(vec![b'A'; 10_000]);
        contigs.push(b"ACGT".repeat(2_000));
        contigs.push(b"ACGTACG".repeat(2_000));
        contigs.push(mixed_contig(&mut draws, 20_000));
        let mut broken = random_bases(&mut draws, 9_000);
        for at in [100, 101, 4_200, 4_200 + k, 8_990] {
            broken[at] = b'N';
        }
        contigs.push(broken);
        contigs.push(Vec::new());
        contigs.push(random_bases(&mut draws, BLOCK_WINDOWS * 2));
        let mut scratch = SeedScratch::new(scheme);
        for contig in &contigs {
            let mut found = Vec::new();
            seeder.seeds(contig, |seed| found.push(seed));
            let expected = reference_seeds(&seeder, contig);
            assert_eq!(found, expected, "{scheme:?} length {}", contig.len());
            let mut portable = Vec::new();
            seeder.seeds_with(contig, &mut scratch, simd::portable(), |seed| {
                portable.push(seed)
            });
            assert_eq!(portable, expected, "{scheme:?} length {}", contig.len());
            let mut reused = Vec::new();
            seeder.seeds_into(contig, &mut scratch, |seed| reused.push(seed));
            assert_eq!(reused, expected, "{scheme:?} length {}", contig.len());
        }
    }
}

#[test]
fn entropy_safe_maximum() {
    for (k, w) in [(9, 10), (21, 10), (25, 100), (32, 23)] {
        for minimum in [0.0, 0.5, 1.0, 1.5, 1.9, 2.0] {
            let seeder = Seeder::build(scheme(k, w, minimum)).unwrap();
            let k = usize::from(k);
            let bound = usize::from(seeder.safe_max);
            let mut exact = bound == k;
            for a in 0..=k {
                for c in 0..=k - a {
                    for g in 0..=k - a - c {
                        let largest = a.max(c).max(g).max(k - a - c - g);
                        let pass = seeder.passes_counts(a, c, g);
                        assert!(largest > bound || pass);
                        exact |= largest == bound + 1 && !pass;
                    }
                }
            }
            assert!(exact);
            if minimum == 0.0 {
                assert_eq!(bound, k);
            } else if k == 25 && minimum == 1.0 {
                assert_eq!(bound, 12);
            }
        }
    }
}

/// The entropy limit treats a k-mer and its reverse complement alike for every k, so rolling
/// counts on either strand decide the same.
#[test]
fn entropy_strand_symmetric() {
    for k in 9..=32u8 {
        // k 10 has no w with a valid anchor; every other k has one below 64.
        let Some(w) = (1..64).find(|&w| scheme(k, w, 1.0).validate().is_ok()) else {
            assert_eq!(k, 10);
            continue;
        };
        for min_entropy in [0.5, 1.0, 1.2, 1.5, 1.9] {
            let seeder = Seeder::build(scheme(k, w, min_entropy)).unwrap();
            let k = usize::from(k);
            for a in 0..=k {
                for c in 0..=k - a {
                    for g in 0..=k - a - c {
                        let t = k - a - c - g;
                        let both = (seeder.passes_counts(a, c, g), seeder.passes_counts(t, g, c));
                        assert_eq!(both.0, both.1, "k {k} {a} {c} {g} {min_entropy}");
                    }
                }
            }
        }
    }
}

/// Each canonical k-mer of `words` keeps one key of at most `width` bits on both strands, no other
/// k-mer shares it, and it decodes to the k-mer again.
fn assert_reversible(
    words: &[u64],
    k: usize,
    width: u32,
    key: impl Fn(u64, u64) -> u64,
    word: impl Fn(u64) -> u64,
) {
    let mut keys = Vec::with_capacity(words.len());
    for &canonical in words {
        let reverse = reverse_code(canonical, k);
        let packed = key(canonical, reverse);
        assert_eq!(packed, key(reverse, canonical), "k {k} {canonical:#x}");
        assert!(
            width == 64 || packed >> width == 0,
            "{packed:#x} past {width} bits"
        );
        assert_eq!(word(packed), canonical.min(reverse), "k {k} {canonical:#x}");
        keys.push(packed);
    }
    keys.sort_unstable();
    keys.dedup();
    assert_eq!(keys.len(), words.len(), "k {k}: keys shared");
}

/// The ranks and their inverse keep their contents, which every stored key depends on.
#[test]
fn rank_tables_fixed() {
    use sha2::{Digest, Sha256};
    let digest = |values: &[u16]| {
        let bytes: Vec<u8> = values
            .iter()
            .flat_map(|value| value.to_le_bytes())
            .collect();
        hex::encode(Sha256::digest(&bytes))
    };
    let ranks_digest = "c7982bae9ea295d7efbe557f40aca46d19e20ddf8ebfe2c002b24af6e6b727f2";
    let codes_digest = "8b450cd1b9b7c102f10ef3c8d44bfe833ae8795a8658f4bdb5acf923f337caa4";
    assert_eq!(digest(&ranks()[..]), ranks_digest);
    assert_eq!(digest(&rank_codes()[..]), codes_digest);
    for (rank, &code) in rank_codes().iter().enumerate() {
        assert_eq!(usize::from(ranks()[usize::from(code)]), rank);
        assert!(u64::from(code) < reverse_code(u64::from(code), RANK_BASES));
    }
}

#[test]
fn packing_matches_reference() {
    let ranks = ranks();
    let check = |k, forward: u64| {
        let keys = KeyPacking::new(k);
        let reverse = reverse_code(forward, k);
        let rank = ranks[((forward >> (k - RANK_BASES)) & 0x3fff) as usize];
        assert_eq!(
            keys.strand_odd(forward, reverse),
            strand_key(forward, reverse, k)
        );
        assert_eq!(
            keys.rank_code(forward, reverse, rank),
            rank_key(forward, reverse, rank, k)
        );
    };
    for forward in 0..1 << 18 {
        check(9, forward);
    }
    let mut draws = rng(0x5eed_0025);
    for _ in 0..20_000 {
        check(25, rand::RngExt::random::<u64>(&mut draws) & kmer_mask(25));
    }
}

/// Every canonical 9-mer has a reversible key outside the main tier, and one in it under each gate
/// that its middle 7-mer opens. Each rank holds 16 of them, so 8192 ranks fill all 17 bits.
#[test]
fn nine_mers_reversible() {
    let k = 9;
    let words: Vec<u64> = (0..1u64 << 18)
        .filter(|&word| word < reverse_code(word, k))
        .collect();
    assert_eq!(words.len(), 131_072);
    let gated = |gate_ranks| {
        let scheme = SeedScheme {
            gate_ranks,
            ..SeedScheme::for_window(9, 9)
        };
        scheme.tier_widths()
    };
    let strand = |forward, reverse| strand_key(forward, reverse, k);
    assert_reversible(&words, k, gated(1).overflow, strand, |key| {
        strand_word(key, k)
    });
    let rank = |word: u64| ranks()[((word >> 2) & 0x3fff) as usize];
    for gate in [1, 512, 768, DEFAULT_GATE, 8192] {
        let main: Vec<u64> = words.iter().copied().filter(|&w| rank(w) < gate).collect();
        let width = gated(gate).main;
        let key = |forward, reverse| rank_key(forward, reverse, rank(forward), k);
        assert_reversible(&main, k, width, key, |key| rank_word(key, k));
        assert_eq!(main.len(), 16 * usize::from(gate));
    }
    assert_eq!(gated(8192).main, 17);
}

/// Keys of longer k-mers, of palindromes of even k and of 32-mers with the top bit set keep the
/// same contract within the exact widths of their tiers.
#[test]
fn long_keys_reversible() {
    let widths = |k: u8, w: u16, gate_ranks: u16| {
        let scheme = SeedScheme {
            gate_ranks,
            ..SeedScheme::for_window(k, w)
        };
        let widths = scheme.tier_widths();
        (widths.main, widths.overflow)
    };
    assert_eq!(widths(21, 10, 0), (41, 0));
    assert_eq!(widths(25, 100, 512), (45, 49));
    assert_eq!(widths(25, 100, 768), (46, 49));
    assert_eq!(widths(25, 100, 1024), (46, 49));
    assert_eq!(widths(31, 100, 8192), (61, 61));
    assert_eq!(widths(32, 7, 0), (64, 0));
    assert_eq!(widths(9, 9, 1), (8, 17));
    let canonical = |words: Vec<u64>, k: usize| {
        let mut words: Vec<u64> = (words.into_iter())
            .map(|word| word.min(reverse_code(word, k)))
            .collect();
        words.sort_unstable();
        words.dedup();
        words
    };
    let mut draws = rng(0x6b65_7973);
    let palindromes = (0..1u64 << 10).map(|half| (half << 10) | reverse_code(half, 5));
    let palindromes: Vec<u64> = palindromes.collect();
    assert!(
        palindromes
            .iter()
            .all(|&word| reverse_code(word, 10) == word)
    );
    for k in [21, 25, 31, 10, 32] {
        let mask = kmer_mask(k as u32);
        let random = (0..20_000).map(|_| rand::RngExt::random::<u64>(&mut draws) & mask);
        let extra = if k == 10 { &palindromes[..] } else { &[] };
        let words = canonical(random.chain(extra.iter().copied()).collect(), k);
        let width = 2 * k as u32 - k as u32 % 2;
        let key = |forward, reverse| strand_key(forward, reverse, k);
        assert_reversible(&words, k, width, key, |key| strand_word(key, k));
        if k == 32 {
            assert!(words.iter().any(|&word| word >> 63 == 1));
        }
    }
    for (k, gate) in [(25usize, 512u16), (25, 768), (31, 8192)] {
        let flank = k - RANK_BASES;
        let outer = kmer_mask(k as u32) & !(0x3fff << flank);
        let planted: Vec<u64> = (0..20_000)
            .map(|_| {
                let rank = rand::RngExt::random_range(&mut draws, 0..usize::from(gate));
                let middle = u64::from(rank_codes()[rank]) << flank;
                (rand::RngExt::random::<u64>(&mut draws) & outer) | middle
            })
            .collect();
        let main = canonical(planted, k);
        let rank = |word: u64| ranks()[((word >> flank) & 0x3fff) as usize];
        assert!(main.len() > 19_000 && main.iter().all(|&word| rank(word) < gate));
        let key = |forward, reverse| rank_key(forward, reverse, rank(forward), k);
        let width = widths(k as u8, 100, gate).0;
        assert_reversible(&main, k, width, key, |key| rank_word(key, k));
    }
}

/// The key mix permutes the values of every width from 8 to 64 bits.
#[test]
fn mixed_keys_reversible() {
    assert_eq!(MIX_FIRST.wrapping_mul(UNMIX_FIRST), 1);
    assert_eq!(MIX_SECOND.wrapping_mul(UNMIX_SECOND), 1);
    let mut mixed: Vec<u64> = (0..1u64 << 12).map(|key| mix_key(key, 12)).collect();
    mixed.sort_unstable();
    assert!(mixed.iter().copied().eq(0..1u64 << 12));
    let mut draws = rng(0x6d69_7865);
    for width in 8..=64u32 {
        let mask = u64::MAX >> (64 - width);
        let random = (0..2_000).map(|_| rand::RngExt::random::<u64>(&mut draws) & mask);
        for key in random.chain([0, 1, mask]) {
            let mixed = mix_key(key, width);
            assert_eq!(mixed & !mask, 0, "{width}");
            assert_eq!(unmix_key(mixed, width), key, "{width}");
        }
    }
}
