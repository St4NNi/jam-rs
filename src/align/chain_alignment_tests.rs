//! Tests of chain alignment: copies, divergent stretches, drift, indels and circular queries.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::*;
use crate::align::{
    Anchor, AnchorConfig, CHAINING_BYTES, Chain, ChainConfig, EditOperation, MAX_EXAMINED, Strand,
    format_cigar, split_by_drift, window_chains,
};
use crate::seeds::reverse_complement;
use crate::test_support::{random_bases, rng, with_substitutions};
use rand::RngExt;

#[test]
fn sparse_drift_agrees() {
    let mut random = rng(718);
    let query = random_bases(&mut random, 4608);
    let mut window = Vec::new();
    let mut anchors = Vec::new();
    for (index, chunk) in query.as_chunks::<256>().0.iter().enumerate() {
        let start = index * 256;
        for offset in (0..=228).step_by(12) {
            anchors.push(Anchor {
                query: (start + offset) as u32,
                contig: (window.len() + offset) as u32,
                strand: Strand::Forward,
            });
        }
        window.extend_from_slice(chunk);
        if start + 256 < query.len() {
            window.extend(random_bases(&mut random, 10));
        }
    }
    anchors.push(Anchor {
        query: 4593,
        contig: 4763,
        strand: Strand::Forward,
    });
    let chain = Chain {
        strand: Strand::Forward,
        offsets: anchors.iter().map(|anchor| anchor.query).collect(),
        anchors,
        score: 100,
    };
    let table = QueryTable::new(
        &query,
        false,
        AnchorConfig::default(),
        ChainConfig::default(),
    )
    .unwrap();
    let config = BandConfig::default();
    let mut workspace = AlignmentWorkspace::default();
    let actual = align_chain(&chain, &window, 7, &table, config, &mut workspace, 0).unwrap();
    let input = AlignmentInput {
        query: &query,
        contig: &window,
        query_offset: 0,
        contig_offset: 7,
    };
    let scores = AlignmentConfig {
        diagonal_offset: 85,
        band_width: 149,
        ..config.alignment
    };
    let expected = AlignmentWorkspace::scalar()
        .align(input, Strand::Forward, scores)
        .unwrap();
    assert_eq!(actual, Some(expected));
}

#[test]
fn embedded_chain_agreement() {
    let mut random = rng(553);
    let query = random_bases(&mut random, 2256);
    let config = BandConfig::default();
    let table = QueryTable::new(
        &query,
        false,
        AnchorConfig::default(),
        ChainConfig::default(),
    )
    .unwrap();
    let mut workspace = AlignmentWorkspace::default();
    for step in [0, 200, 50] {
        let mut window = random_bases(&mut random, query.len());
        window[128..2128].copy_from_slice(&query[128..2128]);
        if step != 0 {
            for at in (158..2128).step_by(step) {
                window[at] = if query[at] == b'A' { b'C' } else { b'A' };
            }
        }
        for strand in [Strand::Forward, Strand::Reverse] {
            let anchors: Vec<_> = (128..=2113)
                .step_by(4)
                .chain([2113])
                .filter(|&at| query[at..at + 15] == window[at..at + 15])
                .map(|at| Anchor {
                    query: at as u32,
                    contig: at as u32,
                    strand,
                })
                .collect();
            let chain = Chain {
                strand,
                offsets: anchors.iter().map(|anchor| anchor.query - 128).collect(),
                anchors,
                score: 100,
            };
            let target = if strand.is_reverse() {
                reverse_complement(&window)
            } else {
                window.clone()
            };
            let actual =
                align_chain(&chain, &target, 41, &table, config, &mut workspace, 128).unwrap();
            let pair = AlignmentInput {
                query: &query,
                query_offset: 0,
                contig: &target,
                contig_offset: 41,
            };
            let expected = AlignmentWorkspace::scalar()
                .align(pair, strand, config.alignment)
                .unwrap();
            assert_eq!(actual, Some(expected));
        }
    }
}

/// The alignments of every chain part of `window`, best chains first. Windows start at contig
/// position 0.
fn alignments(query: &[u8], window: &[u8], circular: bool) -> Vec<Alignment> {
    let config = BandConfig::default();
    let table = QueryTable::new(
        query,
        circular,
        AnchorConfig::default(),
        ChainConfig::default(),
    )
    .unwrap();
    let mut workspace = AlignmentWorkspace::default();
    let chains = window_chains(
        &table,
        window,
        &mut Vec::new(),
        CHAINING_BYTES,
        MAX_EXAMINED,
        &|| false,
    )
    .unwrap()
    .chains;
    let mut found = Vec::new();
    for chain in chains {
        for part in split_by_drift(&chain, config.max_drift, 3) {
            let reach = query.len() as u64;
            let aligned = align_chain(&part, window, 0, &table, config, &mut workspace, reach);
            if let Some(alignment) = aligned.unwrap() {
                alignment.validate().unwrap();
                found.push(alignment);
            }
        }
    }
    found
}

#[test]
fn widens_without_anchors() {
    // The copy differs from the query at every 12th base outside the middle 600 bases, so only
    // the middle holds anchors. The alignment still reaches both ends: the first window around
    // the chain is much narrower than the 3,000 bases that pair.
    let query = random_bases(&mut rng(91), 3000);
    let mut window = query.clone();
    for at in (0..3000).filter(|at| !(1200..1800).contains(at) && at % 12 == 6) {
        window[at] = match window[at] {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        };
    }
    let found = alignments(&query, &window, false);
    assert_eq!(found.len(), 1);
    assert!(found[0].query_interval.len() >= 2900, "{:?}", found[0]);
}

#[test]
fn divergent_tail_kept() {
    let query = random_bases(&mut rng(42), 10_000);
    let mut contig = query.clone();
    for at in (6004..10_000).step_by(5) {
        contig[at] = match contig[at] {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        };
    }
    let found = alignments(&query, &contig, false);
    assert!(
        found
            .iter()
            .any(|alignment| alignment.query_interval == Interval::new(0, 10_000).unwrap())
    );
}

#[test]
fn copies_both_strands() {
    let query = random_bases(&mut rng(1), 3000);
    let window = [
        random_bases(&mut rng(2), 700),
        query[500..2500].to_vec(),
        random_bases(&mut rng(3), 300),
    ]
    .concat();
    let found = alignments(&query, &window, false);
    assert_eq!(found.len(), 1);
    // A random flank base can match by chance and extend a local alignment by a few bases.
    let aligned = found[0].query_interval;
    let (start, end) = (aligned.start, aligned.end);
    assert!(
        (488..=500).contains(&start) && (2500..=2512).contains(&end),
        "{aligned:?}"
    );
    assert_eq!(found[0].contig_interval.start, aligned.start + 200);
    assert_eq!(found[0].strand, Strand::Forward);
    assert!(found[0].counts().matches >= 2000);

    let reverse = reverse_complement(&query[100..1900]);
    let found = alignments(&query, &reverse, false);
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].strand, Strand::Reverse);
    let aligned = found[0].query_interval;
    assert!((95..=100).contains(&aligned.start) && aligned.end == 1900);
    assert_eq!(found[0].contig_interval.start, 0);
}

#[test]
fn diverged_block_kept() {
    let query = random_bases(&mut rng(4), 3000);
    let mut copy = query.clone();
    let diverged = with_substitutions(&mut rng(5), &copy[1000..2000], 0.75);
    copy[1000..2000].copy_from_slice(&diverged);
    let found = alignments(&query, &copy, false);
    assert_eq!(found[0].query_interval, Interval::new(0, 3000).unwrap());
    let identity = found[0].identity();
    assert!((0.88..0.95).contains(&identity), "{identity}");
}

#[test]
fn spans_circular_origin() {
    let query = random_bases(&mut rng(6), 2000);
    let window = [query[1500..].to_vec(), query[..1500].to_vec()].concat();
    let found = alignments(&query, &window, true);
    assert_eq!(found.len(), 1);
    // Query positions run on over the origin.
    assert_eq!(found[0].query_interval, Interval::new(1500, 3500).unwrap());
    assert_eq!(format_cigar(&found[0].runs), "2000=");
}

#[test]
fn whole_linear_copy() {
    // The first anchor of the reverse copy is at query 1: the one base before it must still
    // align, as the window has no base after the copy.
    let query = random_bases(&mut rng(9), 3000);
    let found = alignments(&query, &reverse_complement(&query), true);
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].query_interval, Interval::new(0, 3000).unwrap());
    assert_eq!(format_cigar(&found[0].runs), "3000=");
}

#[test]
fn doubled_flank_agrees() {
    let mut random = rng(625);
    let config = BandConfig::default();
    let mut query = random_bases(&mut random, 1300);
    let mut contig = [
        query[512..650].to_vec(),
        random_bases(&mut random, 65),
        query[650..788].to_vec(),
    ]
    .concat();
    for clipped in [true, false] {
        let start = if clipped { 0 } else { 512 };
        if !clipped {
            // The local winner at 256 is away from either edge, but the wider band contains
            // an independent, stronger hit. Taking the first winner would change the CIGAR.
            contig = vec![b'N'; 1365];
            query[256..512].fill(b'N');
            contig[..230].copy_from_slice(&query[..230]);
            contig[512..555].copy_from_slice(&query[512..555]);
            contig[838..853].copy_from_slice(&query[773..788]);
        }
        let table = QueryTable::new(
            &query,
            false,
            AnchorConfig::default(),
            ChainConfig::default(),
        )
        .unwrap();
        for strand in [Strand::Forward, Strand::Reverse] {
            let chain = Chain {
                strand,
                score: 100,
                offsets: vec![0, 261],
                anchors: vec![
                    Anchor {
                        query: 512,
                        contig: start,
                        strand,
                    },
                    Anchor {
                        query: 773,
                        contig: start + 326,
                        strand,
                    },
                ],
            };
            let window = if strand.is_reverse() {
                reverse_complement(&contig)
            } else {
                contig.clone()
            };
            let geometry = ChainGeometry::new(&chain, window.len() as u64, &table, config, 512);
            assert_eq!(geometry.margin, 129);
            let small = geometry.stretch(256);
            let large = geometry.stretch(512);
            assert_eq!(geometry.covers_band(&small, &large), clipped);
            let reference = |s: &Stretch| {
                let (lo, hi) = if strand.is_reverse() {
                    (
                        window.len() - s.contig_high as usize,
                        window.len() - s.contig_low as usize,
                    )
                } else {
                    (s.contig_low as usize, s.contig_high as usize)
                };
                let input = AlignmentInput {
                    query: &query[s.query_start as usize..(s.query_start + s.query_span) as usize],
                    contig: &window[lo..hi],
                    query_offset: s.query_start,
                    contig_offset: lo as u64 + 11,
                };
                let scores = AlignmentConfig {
                    band_width: geometry.band,
                    diagonal_offset: start as i64 - s.contig_low as i64 - s.left as i64
                        + geometry.centre,
                    ..config.alignment
                };
                AlignmentWorkspace::scalar()
                    .align(input, strand, scores)
                    .unwrap()
            };
            let expected = reference(&large);
            let earlier = reference(&small);
            assert_eq!(earlier == expected, clipped);
            if !clipped {
                assert!(earlier.query_interval.start - small.query_start > geometry.margin);
                assert!(
                    small.query_start + small.query_span - earlier.query_interval.end
                        > geometry.margin
                );
            }
            let actual = align_chain(
                &chain,
                &window,
                11,
                &table,
                config,
                &mut AlignmentWorkspace::default(),
                512,
            )
            .unwrap();
            assert_eq!(actual, Some(expected));
        }
    }
}

#[test]
fn drift_long_deletion() {
    // A band wider than the drift margin and a chain drifting 1,000 bases: the alignment pairs
    // the whole query with 1,000 contig bases between.
    let query = random_bases(&mut rng(21), 3000);
    let window = [
        random_bases(&mut rng(22), 2000),
        query[..1500].to_vec(),
        random_bases(&mut rng(23), 1000),
        query[1500..].to_vec(),
        random_bases(&mut rng(24), 2000),
    ]
    .concat();
    let config = BandConfig {
        alignment: AlignmentConfig {
            band_width: 1_100,
            ..AlignmentConfig::default()
        },
        ..BandConfig::default()
    };
    let anchors = [0u32, 500, 1000, 1500, 2000, 2500].map(|query| Anchor {
        strand: Strand::Forward,
        contig: if query < 1500 {
            2000 + query
        } else {
            3000 + query
        },
        query,
    });
    let chain = Chain {
        strand: Strand::Forward,
        anchors: anchors.to_vec(),
        offsets: anchors.iter().map(|anchor| anchor.query).collect(),
        score: 100,
    };
    let table = QueryTable::new(
        &query,
        false,
        AnchorConfig::default(),
        ChainConfig::default(),
    )
    .unwrap();
    let mut workspace = AlignmentWorkspace::default();
    let alignment = align_chain(&chain, &window, 0, &table, config, &mut workspace, 3000)
        .unwrap()
        .unwrap();
    assert_eq!(alignment.query_interval, Interval::new(0, 3000).unwrap());
    assert_eq!(alignment.counts().deletions, 1000);
}

#[test]
fn long_insert_splits() {
    let query = random_bases(&mut rng(7), 4000);
    let copy = [
        &query[..1500],
        &query[1530..2500],
        b"ACGTTGCAAGCTAGGCTTAA",
        &query[2500..],
    ]
    .concat();
    let found = alignments(&query, &copy, false);
    assert_eq!(found.len(), 1);
    let runs = &found[0].runs;
    assert!(
        runs.iter()
            .any(|run| run.operation() == EditOperation::Insertion)
    );
    assert!(
        runs.iter()
            .any(|run| run.operation() == EditOperation::Deletion)
    );
    assert_eq!(found[0].query_interval, Interval::new(0, 4000).unwrap());
    let inserted = [
        &query[..2000],
        &random_bases(&mut rng(8), 2000)[..],
        &query[2000..],
    ]
    .concat();
    let found = alignments(&query, &inserted, false);
    let mut intervals: Vec<_> = found
        .iter()
        .map(|alignment| alignment.query_interval)
        .collect();
    intervals.sort_unstable();
    assert_eq!(intervals.len(), 2);
    assert!(intervals[0].end >= 1990 && intervals[1].start <= 2010);
}

#[test]
fn periodic_exact_diagonals() {
    let query = b"ACGT".repeat(300);
    let found = alignments(&query, &query, false);
    let mappings: std::collections::BTreeSet<_> = found
        .iter()
        .filter(|alignment| alignment.counts().matches >= 100)
        .map(|alignment| {
            let contig = if alignment.strand == Strand::Reverse {
                1200 - alignment.contig_interval.end
            } else {
                alignment.contig_interval.start
            };
            (
                alignment.strand,
                contig as i64 - alignment.query_interval.start as i64,
            )
        })
        .collect();
    let expected = [Strand::Forward, Strand::Reverse]
        .into_iter()
        .flat_map(|strand| (-1100..=1100).step_by(4).map(move |d| (strand, d)))
        .collect();
    assert_eq!(mappings, expected);
}

#[test]
fn circular_exact_matches_kernel() {
    let query = random_bases(&mut rng(101), 2400);
    let table = QueryTable::new(
        &query,
        true,
        AnchorConfig::default(),
        ChainConfig::default(),
    )
    .unwrap();
    let config = BandConfig::default();
    let mut workspace = AlignmentWorkspace::default();
    let check = |window: &[u8],
                 offset: u64,
                 reach: u64,
                 expect_bypass: bool,
                 ws: &mut AlignmentWorkspace| {
        let chains = window_chains(
            &table,
            window,
            &mut Vec::new(),
            CHAINING_BYTES,
            MAX_EXAMINED,
            &|| false,
        )
        .unwrap()
        .chains;
        assert!(!chains.is_empty());
        for chain in chains {
            for part in split_by_drift(&chain, config.max_drift, 3) {
                let bypassed =
                    exact_alignment(&part, window, offset, &table, config, reach).unwrap();
                assert_eq!(bypassed.is_some(), expect_bypass);
                let actual = align_chain(&part, window, offset, &table, config, ws, reach).unwrap();
                let kernel =
                    align_chain_kernel(&part, window, offset, &table, config, ws, reach).unwrap();
                assert_eq!(actual, kernel);
            }
        }
    };
    // Full rotated plasmid copies on forward and reverse strands with non-zero offsets.
    for rotation in [0, 1, 17, 1200, 2399] {
        let rotated = [&query[rotation..], &query[..rotation]].concat();
        check(&rotated, 0, query.len() as u64, true, &mut workspace);
        check(&rotated, 777, query.len() as u64, true, &mut workspace);
        check(
            &reverse_complement(&rotated),
            42,
            query.len() as u64,
            true,
            &mut workspace,
        );
    }
    // Lowercase window matches the same as uppercase through the bypass.
    let lower_rot = [&query[900..], &query[..900]].concat().to_ascii_lowercase();
    check(&lower_rot, 15, query.len() as u64, true, &mut workspace);
    // Partial circular copies spanning and not spanning the origin, on both strands.
    let partial_wrap = [&query[1900..], &query[..600]].concat();
    check(&partial_wrap, 100, query.len() as u64, true, &mut workspace);
    check(
        &reverse_complement(&partial_wrap),
        200,
        query.len() as u64,
        true,
        &mut workspace,
    );
    let partial_mid = query[400..1500].to_vec();
    check(&partial_mid, 50, query.len() as u64, true, &mut workspace);
    // Short reach on an exact copy must match the kernel stretch.
    let rot_half = [&query[1100..], &query[..1100]].concat();
    check(&rot_half, 10, 64, true, &mut workspace);
    // Flanked exact copy (both stride-aligned and stride-shifted) must match the kernel.
    for flank_left in [400usize, 401, 402, 403] {
        let flanked = [
            random_bases(&mut rng(102 + flank_left as u64), flank_left),
            rot_half.clone(),
            random_bases(&mut rng(202 + flank_left as u64), 300),
        ]
        .concat();
        let chains = window_chains(
            &table,
            &flanked,
            &mut Vec::new(),
            CHAINING_BYTES,
            MAX_EXAMINED,
            &|| false,
        )
        .unwrap()
        .chains;
        assert!(!chains.is_empty());
        for chain in chains {
            for part in split_by_drift(&chain, config.max_drift, 3) {
                let actual = align_chain(
                    &part,
                    &flanked,
                    33,
                    &table,
                    config,
                    &mut workspace,
                    query.len() as u64,
                )
                .unwrap();
                let kernel = align_chain_kernel(
                    &part,
                    &flanked,
                    33,
                    &table,
                    config,
                    &mut workspace,
                    query.len() as u64,
                )
                .unwrap();
                assert_eq!(actual, kernel);
            }
        }
    }
    // Single substitution must not take the exact bypass and must match the kernel.
    let mut mutated = rot_half.clone();
    mutated[500] = if mutated[500] == b'A' { b'C' } else { b'A' };
    check(&mutated, 0, query.len() as u64, false, &mut workspace);
    // Single indel introduces drift, must not take the exact bypass and must match the kernel.
    let mut gapped = rot_half.clone();
    gapped.insert(700, b'G');
    check(&gapped, 0, query.len() as u64, false, &mut workspace);
    // Unknown base N on both sides must not match, so it must not bypass.
    let mut with_n = query.clone();
    with_n[800] = b'N';
    let table_n = QueryTable::new(
        &with_n,
        true,
        AnchorConfig::default(),
        ChainConfig::default(),
    )
    .unwrap();
    let window_n = [&with_n[1500..], &with_n[..1500]].concat();
    let chains_n = window_chains(
        &table_n,
        &window_n,
        &mut Vec::new(),
        CHAINING_BYTES,
        MAX_EXAMINED,
        &|| false,
    )
    .unwrap()
    .chains;
    for chain in chains_n {
        for part in split_by_drift(&chain, config.max_drift, 3) {
            assert!(
                exact_alignment(&part, &window_n, 0, &table_n, config, with_n.len() as u64)
                    .unwrap()
                    .is_none()
            );
            let actual = align_chain(
                &part,
                &window_n,
                0,
                &table_n,
                config,
                &mut workspace,
                with_n.len() as u64,
            )
            .unwrap();
            let kernel = align_chain_kernel(
                &part,
                &window_n,
                0,
                &table_n,
                config,
                &mut workspace,
                with_n.len() as u64,
            )
            .unwrap();
            assert_eq!(actual, kernel);
        }
    }
}

#[test]
fn chain_query_storage() {
    let mut random = rng(0x5c7a_7c41);
    let query = random_bases(&mut random, 3_000);
    // Widening chain: mutations every 12bp outside the middle 600bp forces multiple iterations.
    let mut window = query.clone();
    for at in (0..3_000).filter(|at| !(1_200..1_800).contains(at) && at % 12 == 6) {
        window[at] = if window[at] == b'A' { b'C' } else { b'A' };
    }
    let table = QueryTable::new(
        &query,
        false,
        AnchorConfig::default(),
        ChainConfig::default(),
    )
    .unwrap();
    let config = BandConfig::default();
    let chains = window_chains(
        &table,
        &window,
        &mut Vec::new(),
        CHAINING_BYTES,
        MAX_EXAMINED,
        &|| false,
    )
    .unwrap()
    .chains;
    let mut workspace = AlignmentWorkspace::default();
    let mut run = |table: &QueryTable| {
        let alignment = align_chain(&chains[0], &window, 0, table, config, &mut workspace, 3_000)
            .unwrap()
            .unwrap();
        (alignment, workspace.chain_query.capacity())
    };
    let linear = run(&table);
    assert_eq!(linear.1, 0);
    assert_eq!(linear, run(&table));

    let circular = QueryTable::new(
        &query,
        true,
        AnchorConfig::default(),
        ChainConfig::default(),
    )
    .unwrap();
    let wrapped = run(&circular);
    assert!(wrapped.1 >= 3_000);
    assert_eq!(wrapped, run(&circular));

    // Exhaustive exact_bases_match parity vs byte-by-byte reference on forward & reverse strands,
    // all lengths 0..64, circular wrap, mixed case, and N bases.
    for len in 0..=40usize {
        let mut q = random_bases(&mut random, len.max(1));
        for b in q.iter_mut().step_by(3) {
            *b = b.to_ascii_lowercase();
        }
        let c_fwd: Vec<u8> = q
            .iter()
            .map(|&b| {
                if random.random_bool(0.5) {
                    b.to_ascii_uppercase()
                } else {
                    b
                }
            })
            .collect();
        let c_rev = reverse_complement(&c_fwd);
        assert!(exact_bases_match(&q, &c_fwd, 0, 0, len, false));
        assert!(exact_bases_match(&q, &c_rev, 0, 0, len, true));
        if len > 0 {
            let bad_pos = len / 2;
            let mut bad_fwd = c_fwd.clone();
            bad_fwd[bad_pos] = b'N';
            assert!(!exact_bases_match(&q, &bad_fwd, 0, 0, len, false));
            let mut bad_rev = c_rev.clone();
            bad_rev[bad_pos] = b'N';
            assert!(!exact_bases_match(&q, &bad_rev, 0, 0, len, true));
            let mut sub_rev = c_rev.clone();
            sub_rev[bad_pos] = if sub_rev[bad_pos].eq_ignore_ascii_case(&b'A') {
                b'C'
            } else {
                b'A'
            };
            assert!(!exact_bases_match(&q, &sub_rev, 0, 0, len, true));
        }
    }
}

#[test]
fn screen_cache_exact() {
    let query = random_bases(&mut rng(0xcace), 1_800);
    let table = QueryTable::new(
        &query,
        false,
        AnchorConfig::default(),
        ChainConfig::default(),
    )
    .unwrap();
    let mut copy = query[400..1_400].to_vec();
    copy[500] = if copy[500] == b'C' { b'A' } else { b'C' };
    let cache = ChainAlignCache::with_budget(8 << 20);
    assert_eq!(cache.shard_budget, 256 << 10);
    assert_eq!(ChainAlignCache::default().shard_budget, 768 << 10);
    for window in [&copy, &reverse_complement(&copy)] {
        let chains = window_chains(
            &table,
            window,
            &mut Vec::new(),
            CHAINING_BYTES,
            MAX_EXAMINED,
            &|| false,
        )
        .unwrap();
        let run = |offset, cache| {
            align_chain_cached(
                &chains.chains[0],
                window,
                offset,
                &table,
                BandConfig::default(),
                &mut AlignmentWorkspace::default(),
                cache,
                64,
            )
            .unwrap()
            .unwrap()
        };
        for offset in [0, 459] {
            let expected = run(offset, None);
            let actual = run(offset, Some(&cache));
            assert_eq!(actual, expected);
            assert_eq!(actual.runs.capacity(), expected.runs.capacity());
        }
        assert!(cache.usage().0 > 0 && cache.usage().1 > 0);
        cache.clear();
        assert_eq!(cache.usage().1, 0);
    }
}

#[test]
fn search_cache_scales() {
    for (memory, budget, longest) in [
        (0, 24, 8192),
        (512, 32, 8192),
        (1024, 64, 16384),
        (4096, 192, 16384),
    ] {
        let cache = ChainAlignCache::for_search(memory << 20);
        assert!(cache.compact_runs);
        assert_eq!(cache.shard_budget * CACHE_SHARDS, budget << 20);
        assert_eq!(cache.max_target(), longest);
    }
    // Screen batches key long targets by their share of a shard, short ones always.
    for (budget, longest) in [(8, 16_384), (32, 65_536), (0, COMPACT_CONTIG)] {
        assert_eq!(
            ChainAlignCache::with_budget(budget << 20).max_target(),
            longest
        );
    }
}

#[test]
fn long_targets_admitted() {
    let cache = ChainAlignCache::with_budget(8 << 20);
    let probe = WfaProbe {
        cap: 0,
        left: 0,
        right: 0,
        anchor: None,
        guide: &[],
    };
    let key = |length: usize, target: &[u8]| CacheKey {
        table_id: length as u64,
        direct: false,
        scores: AlignmentConfig::default(),
        query_key: 0,
        query_span: 64,
        target_hash: ChainAlignCache::hash_target(target),
        target_len: target.len(),
    };
    // A shard of 256 KiB takes long targets up to 16 KiB with their overhead.
    for (length, kept) in [
        (8_192, true),
        (16_000, true),
        (16_384, false),
        (65_536, false),
    ] {
        let target = vec![b'A'; length];
        cache.insert(key(length, &target), 0, &target, probe, None);
        let found = cache.get(key(length, &target), 0, None, &target, probe);
        assert_eq!(found.is_some(), kept, "{length}");
    }
    let large = ChainAlignCache::with_budget(64 << 20);
    let target = vec![b'C'; 65_536];
    large.insert(key(1, &target), 0, &target, probe, None);
    assert!(matches!(
        large.get(key(1, &target), 0, None, &target, probe),
        Some(None)
    ));
}

#[test]
fn cache_checks_inputs() {
    let mut cache = ChainAlignCache::with_budget(4096 * CACHE_SHARDS);
    let mut key = CacheKey {
        table_id: 0,
        direct: false,
        scores: AlignmentConfig::default(),
        query_key: 4,
        query_span: 4,
        target_hash: ChainAlignCache::hash_target(b"ACGT"),
        target_len: 4,
    };
    let probe = WfaProbe {
        cap: 160,
        left: 0,
        right: 0,
        anchor: Some(&[(0, 0)]),
        guide: &[],
    };
    for id in 1..128 {
        key.table_id = id;
        assert!(cache.get(key, 4, None, b"ACGT", probe).is_none());
        cache.insert(key, 4, b"ACGT", probe, None);
        assert!(matches!(
            cache.get(key, 4, None, b"ACGT", probe),
            Some(None)
        ));
        assert!(cache.get(key, 4, None, b"ACGA", probe).is_none());
        let shifted = WfaProbe {
            anchor: Some(&[(1, 1)]),
            ..probe
        };
        assert!(cache.get(key, 4, None, b"ACGT", shifted).is_none());
        let shard = cache.shards[ChainAlignCache::shard_index(key)]
            .read()
            .unwrap();
        assert!(shard.entries.allocation_size() + shard.bytes <= cache.shard_budget);
    }
    cache.clear();
    assert!(cache.get(key, 4, None, b"ACGT", probe).is_none());
    cache.insert(key, 4, b"ACGT", probe, None);
    cache.release();
    cache.insert(key, 4, b"ACGT", probe, None);
    assert!(cache.get(key, 4, None, b"ACGT", probe).is_none());
    assert!(
        cache
            .shards
            .iter()
            .all(|s| s.read().unwrap().entries.allocation_size() == 0)
    );
    let tiny = ChainAlignCache::with_budget(1);
    tiny.insert(key, 4, b"ACGT", probe, None);
    assert!(tiny.get(key, 4, None, b"ACGT", probe).is_none());
}

#[test]
fn chain_cache_exact() {
    let mut random = rng(0xcac4_e001);
    let query = random_bases(&mut random, 400);
    let mut copy = query.clone();
    // Mutate near ends so endpoint completion triggers on both strands without exact-match bypass.
    copy[4] = if copy[4] == b'A' { b'C' } else { b'A' };
    copy[200] = if copy[200] == b'G' { b'T' } else { b'G' };
    copy[395] = if copy[395] == b'T' { b'A' } else { b'T' };
    let rev_copy = reverse_complement(&copy);
    let table = QueryTable::new(
        &query,
        false,
        AnchorConfig::default(),
        ChainConfig::default(),
    )
    .unwrap();
    let config = BandConfig::default();
    let cache = ChainAlignCache::default();
    let mut workspace = AlignmentWorkspace::default();
    workspace.set_resident_cells(32_000_000);
    for window in [copy, rev_copy] {
        let chains = window_chains(
            &table,
            &window,
            &mut Vec::new(),
            CHAINING_BYTES,
            MAX_EXAMINED,
            &|| false,
        )
        .unwrap()
        .chains;
        assert!(!chains.is_empty());
        for offset in [0u64, 17, 1_000] {
            let expected = align_chain(
                &chains[0],
                &window,
                offset,
                &table,
                config,
                &mut workspace,
                400,
            )
            .unwrap();
            let first = align_chain_cached(
                &chains[0],
                &window,
                offset,
                &table,
                config,
                &mut workspace,
                Some(&cache),
                400,
            )
            .unwrap();
            let second = align_chain_cached(
                &chains[0],
                &window,
                offset,
                &table,
                config,
                &mut workspace,
                Some(&cache),
                400,
            )
            .unwrap();
            assert_eq!(first, expected);
            assert_eq!(second, expected);
        }
    }
    cache.clear();
}

/// The chain alignments of `window` against `table`, without and then through `cache`, with the
/// cache hits the cached calls made.
fn cached_chains(
    table: &QueryTable,
    window: &[u8],
    offset: u64,
    cache: &ChainAlignCache,
) -> (Vec<Option<Alignment>>, Vec<Option<Alignment>>, usize) {
    let chains = window_chains(
        table,
        window,
        &mut Vec::new(),
        CHAINING_BYTES,
        MAX_EXAMINED,
        &|| false,
    )
    .unwrap()
    .chains;
    assert!(!chains.is_empty());
    let config = BandConfig::default();
    let before = cache.usage().0;
    let mut plain = Vec::new();
    let mut cached = Vec::new();
    for chain in &chains {
        let mut workspace = AlignmentWorkspace::default();
        let run = |workspace: &mut AlignmentWorkspace, cache| {
            align_kernel_cached(chain, window, offset, table, config, workspace, cache, 400)
                .unwrap()
        };
        plain.push(run(&mut workspace, None));
        cached.push(run(&mut workspace, Some(cache)));
    }
    (plain, cached, cache.usage().0 - before)
}

/// A window and its reverse complement give the kernel one oriented target, so either strand
/// reuses the other's raw alignment and still reports its own contig positions.
#[test]
fn oriented_cache_shared() {
    let mut random = rng(0x0e1e_47ed);
    let query = random_bases(&mut random, 1_500);
    let mut copy = random_bases(&mut random, 300);
    copy.extend(with_substitutions(&mut random, &query[200..1_300], 0.97));
    // Looked-up window positions are multiples of the stride. The reverse window keeps the
    // anchors of the forward one when its length minus the anchor length is one too.
    copy.extend(random_bases(&mut random, 303));
    let table = QueryTable::new(
        &query,
        false,
        AnchorConfig::default(),
        ChainConfig::default(),
    )
    .unwrap();
    assert_eq!((copy.len() - 15) % 4, 0);
    for first_reverse in [false, true] {
        let cache = ChainAlignCache::with_budget(8 << 20);
        let windows = [copy.clone(), reverse_complement(&copy)];
        let order = if first_reverse { [1, 0] } else { [0, 1] };
        let mut reported = Vec::new();
        for (step, &at) in order.iter().enumerate() {
            let (plain, cached, hits) = cached_chains(&table, &windows[at], 1_000, &cache);
            assert_eq!(cached, plain);
            for (cached, plain) in cached.iter().zip(&plain) {
                let capacity =
                    |found: &Option<Alignment>| found.as_ref().map(|a| a.runs.capacity());
                assert_eq!(capacity(cached), capacity(plain));
            }
            // The second strand finds the entries of the first.
            assert_eq!(hits > 0, step == 1, "step {step}, hits {hits}");
            reported.push((at, plain));
        }
        reported.sort_by_key(|(at, _)| *at);
        let (forward, reverse) = (&reported[0].1, &reported[1].1);
        let length = copy.len() as u64;
        let forward = forward.iter().flatten().next().unwrap();
        let reverse = reverse.iter().flatten().next().unwrap();
        assert_eq!(reverse.strand, Strand::Reverse);
        assert_eq!(reverse.runs, forward.runs);
        assert_eq!(reverse.query_interval, forward.query_interval);
        let mirrored = |at: u64| 2 * 1_000 + length - at;
        assert_eq!(
            (reverse.contig_interval.start, reverse.contig_interval.end),
            (
                mirrored(forward.contig_interval.end),
                mirrored(forward.contig_interval.start)
            )
        );
    }
}

/// Two equal copies in one band: the kernel keeps the earlier one in its oriented target, and a
/// cache hit from the other strand keeps that same choice.
#[test]
fn equal_optimum_ties() {
    let mut random = rng(0x0e1e_7135);
    let query = random_bases(&mut random, 600);
    let mut part = query[100..400].to_vec();
    part[150] = if part[150] == b'A' { b'C' } else { b'A' };
    let mut copy = random_bases(&mut random, 200);
    copy.extend_from_slice(&part);
    copy.extend(random_bases(&mut random, 24));
    copy.extend_from_slice(&part);
    // Both strands look up the same positions, as in `oriented_cache_shared`.
    copy.extend(random_bases(&mut random, 203));
    let table = QueryTable::new(
        &query,
        false,
        AnchorConfig::default(),
        ChainConfig::default(),
    )
    .unwrap();
    let cache = ChainAlignCache::with_budget(8 << 20);
    let (forward, cached, _) = cached_chains(&table, &copy, 0, &cache);
    assert_eq!(cached, forward);
    let reverse_window = reverse_complement(&copy);
    let (reverse, cached, hits) = cached_chains(&table, &reverse_window, 0, &cache);
    assert_eq!(cached, reverse);
    assert!(hits > 0);
    let length = copy.len() as u64;
    let forward: Vec<_> = forward.into_iter().flatten().collect();
    let reverse: Vec<_> = reverse.into_iter().flatten().collect();
    assert!(!forward.is_empty() && forward.len() == reverse.len());
    for (forward, reverse) in forward.iter().zip(&reverse) {
        assert_eq!(reverse.score, forward.score);
        assert_eq!(reverse.runs, forward.runs);
        assert_eq!(
            reverse.contig_interval.start,
            length - forward.contig_interval.end
        );
    }
    // Both copies score alike; the first in the oriented target is the one kept.
    assert!(forward[0].contig_interval.start < 200 + part.len() as u64);
}

#[test]
fn piece_exact_parity() {
    let mut r = rng(0x50ac_e2a1);
    let sp = vec![b'N'; 64];
    let p1 = random_bases(&mut r, 900);
    let p2 = random_bases(&mut r, 1_400);
    let mut mut_copy = p1.clone();
    mut_copy[400] = if mut_copy[400] == b'A' { b'C' } else { b'A' };
    // Batch with spacers, repeated identical cassette copies at different offsets, and flanks.
    let pad = random_bases(&mut r, 160);
    let cassette = [pad.as_slice(), &mut_copy, &pad].concat();
    let batch = [
        random_bases(&mut r, 300),
        sp.clone(),
        p1.clone(),
        sp.clone(),
        p2.clone(),
        sp.clone(),
        cassette.clone(),
        sp.clone(),
        cassette,
        sp.clone(),
        random_bases(&mut r, 300),
    ]
    .concat();
    let table = QueryTable::new(
        &batch,
        false,
        AnchorConfig::default(),
        ChainConfig::default(),
    )
    .unwrap();
    let config = BandConfig::default();
    let mut ws = AlignmentWorkspace::default();
    let w1 = [
        random_bases(&mut r, 250),
        p1.clone(),
        random_bases(&mut r, 250),
    ]
    .concat();
    let w2 = p2[200..1_100].to_vec();
    let w_cross = [p1.clone(), p2.clone()].concat();
    let mut piece_hits = 0usize;
    for base in [&w1, &w2, &w_cross] {
        for window in [base.clone(), reverse_complement(base)] {
            let chains = window_chains(
                &table,
                &window,
                &mut Vec::new(),
                CHAINING_BYTES,
                MAX_EXAMINED,
                &|| false,
            )
            .unwrap()
            .chains;
            for chain in &chains {
                for part in split_by_drift(chain, config.max_drift, 3) {
                    if piece_exact(
                        &part,
                        &window,
                        13,
                        &table,
                        config,
                        &mut ws,
                        batch.len() as u64,
                    )
                    .unwrap()
                    .is_some()
                    {
                        piece_hits += 1;
                    }
                    let actual = align_chain(
                        &part,
                        &window,
                        13,
                        &table,
                        config,
                        &mut ws,
                        batch.len() as u64,
                    )
                    .unwrap();
                    let kernel = align_chain_kernel(
                        &part,
                        &window,
                        13,
                        &table,
                        config,
                        &mut ws,
                        batch.len() as u64,
                    )
                    .unwrap();
                    assert_eq!(actual, kernel);
                }
            }
        }
    }
    assert!(piece_hits >= 4, "piece_hits={piece_hits}");

    // Identical query slices at different batch offsets share a linear cache entry.
    let cache = ChainAlignCache::with_budget(8 << 20);
    let (plain, cached, hits) = cached_chains(&table, &p1, 0, &cache);
    assert_eq!(cached, plain);
    assert!(hits > 0, "expected offset-independent content cache hit");
}
