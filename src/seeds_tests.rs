//! Tests of seed selection, query k-mers and the entropy filter against direct computations.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::*;
use crate::test_support::{random_bases, rng};

fn scheme(k: u8, w: u16, min_entropy: f64) -> SeedScheme {
    SeedScheme { k, w, min_entropy }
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
                let (forward, reverse) = encode(kmer);
                let canonical = forward.min(reverse);
                seed.hash == seeder.index_hash(canonical, jamhash::jamhash_u64(canonical), 0)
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
    for scheme in schemes() {
        assert!(scheme.validate().is_ok(), "{scheme:?}");
    }
}

#[test]
fn salted_run_seeds() {
    let scheme = scheme(21, 100, 1.0);
    let flank = random_bases(&mut rng(3), 500);
    let with_run = |length: usize| {
        let mut sequence = flank.clone();
        sequence.extend(std::iter::repeat_n(b'A', length));
        sequence.extend(random_bases(&mut rng(4), 500));
        sequence
    };
    let seeder = Seeder::new(scheme).unwrap();
    let raw = jamhash::jamhash_u64(0);
    let salted = |sequence: &[u8]| -> Vec<Kmer> {
        collect(sequence, scheme)
            .into_iter()
            .filter(|seed| seed.hash == seeder.index_hash(0, raw, LOW_COMPLEXITY_SALT))
            .collect()
    };
    // A run shorter than a minimizer window still gets one salted seed.
    assert!(!salted(&with_run(50)).is_empty());
    let sequence = with_run(1200);
    let seeds = salted(&sequence);
    assert!(seeds.len() >= 12);
    assert!(
        seeds
            .iter()
            .all(|seed| (480..500 + 1200).contains(&(seed.position as usize)))
    );
    // The ordinary seeds of the same sequence never include that k-mer.
    assert!(
        collect(&sequence, scheme)
            .iter()
            .all(|seed| seed.hash != seeder.index_hash(0, raw, 0))
    );
    // The query side salts every k-mer below the limit, so it finds the run's seed.
    let mut query = Vec::new();
    seeder.query_kmers(&[b'A'; 1200], |kmer| query.push(kmer.hash));
    assert_eq!(query.len(), 1200 - 20);
    assert!(query.iter().all(|hash| *hash == seeds[0].hash));
}

#[test]
fn salted_seed_minima() {
    // Random sequence, homopolymers, skewed two-base repeats and breaks, against every k-mer's
    // entropy computed alone.
    let mut sequence = random_bases(&mut rng(7), 3000);
    sequence.extend(std::iter::repeat_n(b'T', 400));
    sequence.extend(b"AAAT".repeat(150));
    sequence.extend(random_bases(&mut rng(8), 50));
    sequence.push(b'N');
    sequence.extend(b"CCCG".repeat(60));
    sequence.extend(random_bases(&mut rng(9), 2000));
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
            for group in kmers.chunk_by(|a, b| a.0 == b.0).filter(|group| group[0].0) {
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
        let canonical = forward.min(reverse);
        let hash = jamhash::jamhash_u64(canonical);
        assert_eq!(kmer.hash, seeder.index_hash(canonical, hash, 0));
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
fn branchless_base_helpers_match_table() {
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

/// The seeds of the reverse complement of a contig are those of the contig, mirrored.
#[test]
fn strands_symmetric() {
    let mut draws = rng(0x5eed);
    // At k 9 a reverse palindrome of 10 bases (1 in 1024 starts) makes two neighbouring k-mers
    // of one canonical code; the leftmost wins that exact tie, which mirroring moves.
    for scheme in schemes().into_iter().filter(|scheme| scheme.k >= 11) {
        let seeder = Seeder::new(scheme).unwrap();
        let k = u64::from(scheme.k);
        for length in [30usize, 120, 5_000] {
            let mut contig = random_bases(&mut draws, length);
            if length > 2_500 {
                contig[2_500] = b'N';
            }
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
            assert_eq!(forward, backward, "{scheme:?} length {length}");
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
/// mostly in the main tier, their query k-mers mostly not; with k > w all lie in it.
#[test]
fn seeds_meet_queries() {
    let contig = random_bases(&mut rng(31), 20_000);
    for scheme in schemes() {
        let seeder = Seeder::new(scheme).unwrap();
        let mut queried = vec![0u64; contig.len()];
        seeder.query_kmers(&contig, |kmer| queried[kmer.position as usize] = kmer.hash);
        let mut batched = Vec::new();
        seeder.query_kmer_hashes(&contig, |chunk| batched.extend_from_slice(chunk));
        assert_eq!(batched, queried[..batched.len()], "{scheme:?}");
        let mut seeds = Vec::new();
        seeder.seeds(&contig, |seed| seeds.push(seed));
        let at = |seed: &Kmer| queried[seed.position as usize];
        assert!(seeds.iter().all(|seed| at(seed) == seed.hash), "{scheme:?}");
        let main = |hashes: &[u64]| {
            hashes.iter().filter(|hash| **hash >> 60 == 0).count() as f64 / hashes.len() as f64
        };
        let seed_hashes: Vec<u64> = seeds.iter().map(|seed| seed.hash).collect();
        if u16::from(scheme.k) <= scheme.w {
            let (stored, looked) = (main(&seed_hashes), main(&batched));
            let least = match scheme.w {
                100.. => 0.9,
                20.. => 0.6,
                _ => 0.25,
            };
            assert!(
                stored > least && looked < 0.1,
                "{scheme:?} {stored} {looked}"
            );
        } else {
            assert_eq!(main(&seed_hashes), 1.0, "{scheme:?}");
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
    let gate = RankGate::new(25);
    let mut draws = rng(43);
    for _ in 0..20_000 {
        let kmer = rand::RngExt::random::<u64>(&mut draws) & kmer_mask(25);
        let class = anchor_class(kmer, 25);
        let expected = class >> 13 == 0 && class & 0x1fff < RANK_COUNT >> 4;
        assert_eq!(gate.opens(kmer), expected);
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

/// The order of an anchor in its window: class and least 7-mer rank, jamhash, canonical code.
type AnchorOrder = (u16, u64, u64);

/// The seeds of a contig as the first open-closed selection chose them, anchor by anchor with a
/// rank queue and a window queue: the reference that `Seeder::seeds` must match exactly.
fn reference_seeds(seeder: &Seeder, contig: &[u8]) -> Vec<Kmer> {
    let k = usize::from(seeder.scheme.k);
    let mut low = (
        StreamingMinimizer::new(usize::from(seeder.scheme.w)),
        Vec::new(),
    );
    let mut seeds = Vec::new();
    for (offset, run) in clean_runs(contig).filter(|(_, run)| run.len() >= k) {
        reference_run(seeder, run, offset, &mut seeds, &mut low);
    }
    seeds.extend(low.1);
    seeds
}

/// The seeds of one clean run for `reference_seeds`, with O(w) working memory.
fn reference_run(
    seeder: &Seeder,
    run: &[u8],
    offset: usize,
    seeds: &mut Vec<Kmer>,
    (low_min, low_seeds): &mut LowRuns,
) {
    let (k, w) = (usize::from(seeder.scheme.k), usize::from(seeder.scheme.w));
    let anchor = seeder.scheme.anchor_bases();
    let kmers = run.len() + 1 - k;
    let r_len = anchor - RANK_BASES + 1;
    let r_mid = (anchor - RANK_BASES) / 2;
    let ranks = ranks();
    let (kmer_bits, anchor_bits) = (kmer_mask(k as u32), kmer_mask(anchor as u32));
    let (mut forward, mut reverse, mut anchor_fwd, mut anchor_rev) = (0u64, 0u64, 0u64, 0u64);
    let mut rmer_fwd = 0u64;
    let mut rmer_ranks = vec![0u16; r_len];
    let mut rank_q: VecDeque<(u16, usize)> = VecDeque::new();
    let mut ring = vec![RunKmer::default(); w];
    let mut orders = vec![AnchorOrder::default(); kmers + k - anchor];
    let mut queue: VecDeque<(AnchorOrder, usize)> = VecDeque::new();
    let kmer_order = |ring: &[RunKmer], at: usize| {
        let kmer = ring[at % w];
        (kmer.raw, kmer.forward.min(kmer.reverse), at)
    };
    let mut emit_slot = |slot: RunKmer, at: usize| {
        if slot.selected {
            let canonical = slot.forward.min(slot.reverse);
            seeds.push(Kmer {
                hash: seeder.index_hash(canonical, slot.raw, 0),
                position: (offset + at) as u64,
                reverse: slot.reverse < slot.forward,
            });
        }
    };
    for (index, &byte) in run.iter().enumerate() {
        let code = u64::from(base_code(byte).unwrap());
        forward = ((forward << 2) | code) & kmer_bits;
        reverse = (reverse >> 2) | ((3 - code) << (2 * (k - 1)));
        anchor_fwd = ((anchor_fwd << 2) | code) & anchor_bits;
        anchor_rev = (anchor_rev >> 2) | ((3 - code) << (2 * (anchor - 1)));
        rmer_fwd = ((rmer_fwd << 2) | code) & 0x3fff;
        if index + 1 >= RANK_BASES {
            let r_at = index + 1 - RANK_BASES;
            let rank = ranks[rmer_fwd as usize];
            rmer_ranks[r_at % r_len] = rank;
            while rank_q.back().is_some_and(|&(back, _)| back > rank) {
                rank_q.pop_back();
            }
            rank_q.push_back((rank, r_at));
        }
        let kmer = (index + 1 >= k).then(|| {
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
            kmer
        });
        if index + 1 >= anchor {
            let a_at = index + 1 - anchor;
            while rank_q.front().is_some_and(|&(_, pos)| pos < a_at) {
                rank_q.pop_front();
            }
            let (least_r, r_pos) = rank_q[0];
            let open =
                r_pos == a_at + r_mid && rank_q.get(1).is_none_or(|&(next, _)| next != least_r);
            let class = if open {
                0u16
            } else if rmer_ranks[a_at % r_len] == least_r
                || rmer_ranks[(a_at + r_len - 1) % r_len] == least_r
            {
                1u16
            } else {
                2u16
            };
            let canonical = anchor_fwd.min(anchor_rev);
            let order = (
                (class << 13) | least_r,
                jamhash::jamhash_u64(canonical),
                canonical,
            );
            orders[a_at] = order;
            while queue.back().is_some_and(|(back, _)| *back > order) {
                queue.pop_back();
            }
            queue.push_back((order, a_at));
        }
        let Some(kmer) = kmer else {
            continue;
        };
        let at = index + 1 - k;
        let entry = MinEntry {
            hash: kmer.raw,
            pos_flags: (offset + at) as u64
                | (u64::from(kmer.reverse < kmer.forward) << REVERSE_SHIFT),
        };
        let low = match kmer.passes {
            true => low_min.finish(),
            false => low_min.push(entry),
        };
        low_seeds.extend(low.map(|best| seeder.low_seed(best)));
        if at + 1 < w {
            continue;
        }
        let first = at + 1 - w;
        while queue.front().is_some_and(|&(_, q_at)| q_at < first) {
            queue.pop_front();
        }
        let least = queue[0].0;
        let ties = queue.iter().take_while(|(order, _)| *order == least);
        let selected = ties.map(|&(_, anchor_at)| first + (anchor_at - first) % w);
        let best = match anchor == k {
            true => queue[0].1,
            false => selected.min_by_key(|&pos| kmer_order(&ring, pos)).unwrap(),
        };
        if ring[best % w].passes {
            ring[best % w].selected = true;
        }
    }
    // A run shorter than one window selects once among the anchors whose k-mer it holds.
    if kmers < w {
        let anchors = (0..kmers + k - anchor).filter(|at| at % w < kmers);
        if let Some(best) = anchors.min_by_key(|&at| (orders[at], kmer_order(&ring, at % w)))
            && ring[best % w].passes
        {
            ring[best % w].selected = true;
        }
    }
    for pos in kmers.saturating_sub(w)..kmers {
        emit_slot(ring[pos % w], pos);
    }
    low_seeds.extend(low_min.finish().map(|best| seeder.low_seed(best)));
}

/// The seeds of the block scanner, with and without AVX2, are exactly those of the reference in
/// the same order, for every scheme on mixed contigs, also shorter than one k-mer or one window.
#[test]
fn seeds_match_reference() {
    let mut draws = rng(0xc0ffee);
    let (mut seeds, mut salted) = (0, 0);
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
            seeder.seeds_with(&contig, simd::portable(), |seed| portable.push(seed));
            assert_eq!(portable, found, "{scheme:?} {length}");
            seeds += found.len();
            let low = |seed: &&Kmer| {
                let at = seed.position as usize;
                !seeder.passes_entropy(encode(&contig[at..at + k]).0)
            };
            salted += found.iter().filter(low).count();
        }
    }
    assert!(
        seeds > 20_000 && salted > 1_000,
        "{seeds} seeds, {salted} salted"
    );
}

/// Runs that end at, before or after the edges of scanner blocks, short runs, homopolymers,
/// periodic repeats and broken runs give exactly the seeds of the reference on both paths.
#[test]
fn blocks_match_reference() {
    let mut draws = rng(0xb10c);
    for scheme in schemes() {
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
        for contig in &contigs {
            let mut found = Vec::new();
            seeder.seeds(contig, |seed| found.push(seed));
            let expected = reference_seeds(&seeder, contig);
            assert_eq!(found, expected, "{scheme:?} length {}", contig.len());
            let mut portable = Vec::new();
            seeder.seeds_with(contig, simd::portable(), |seed| portable.push(seed));
            assert_eq!(portable, expected, "{scheme:?} length {}", contig.len());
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
