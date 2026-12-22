//! Tests of chaining: copies, circular origins, repeats, periodic queries and drift.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::*;
use crate::align::anchors::{AnchorConfig, find_anchors};
use crate::seeds::reverse_complement;
use crate::test_support::{random_bases, rng};
use rand::RngExt;

fn chains(query: &[u8], circular: bool, window: &[u8]) -> Vec<Chain> {
    let table = QueryTable::new(
        query,
        circular,
        AnchorConfig::default(),
        ChainConfig::default(),
    )
    .unwrap();
    window_chains(
        &table,
        window,
        &mut Vec::new(),
        CHAINING_BYTES,
        MAX_EXAMINED,
        &|| false,
    )
    .unwrap()
    .chains
}

fn position(anchor: Anchor) -> (u32, u32) {
    (anchor.contig, anchor.query)
}

fn diagonals(chain: &Chain) -> Vec<i64> {
    let mut diagonals: Vec<i64> = chain
        .anchors
        .iter()
        .zip(&chain.offsets)
        .map(|(anchor, &offset)| i64::from(anchor.contig) - i64::from(offset))
        .collect();
    diagonals.dedup();
    diagonals
}

#[test]
fn cyclic_whole_periods() {
    let mut query = b"ACGT".repeat(300);
    let window = query.clone();
    let whole = QueryTable::new(
        &query,
        true,
        AnchorConfig::default(),
        ChainConfig::default(),
    )
    .unwrap();
    assert!(whole.periodic_pair(&window).is_some());
    query.push(b'A');
    let linear = QueryTable::new(
        &query,
        false,
        AnchorConfig::default(),
        ChainConfig::default(),
    )
    .unwrap();
    assert_eq!(
        linear
            .periodic_pair(&window)
            .map(|periodic| periodic.period),
        Some(4)
    );
    let circular = QueryTable::new(
        &query,
        true,
        AnchorConfig::default(),
        ChainConfig::default(),
    )
    .unwrap();
    assert!(circular.periodic_pair(&window).is_none());
    let random = QueryTable::new(
        &random_bases(&mut rng(91), 20_000),
        true,
        AnchorConfig::default(),
        ChainConfig::default(),
    );
    assert!(random.unwrap().periodic_pair(&window).is_none());
}

#[test]
fn periodic_copy_chains() {
    let query = b"ACGT".repeat(300);
    let found = chains(&query, false, &query);
    assert!(found.iter().any(|chain| {
        !chain.strand.is_reverse()
            && position(chain.anchors[0]) == (0, 0)
            && chain.anchors.last().unwrap().query >= 1180
    }));
}

#[test]
fn dense_product_walked() {
    let mut query = b"ACGT".repeat(25_000);
    query[50_000] = b'N';
    let table = QueryTable::new(
        &query,
        false,
        AnchorConfig::default(),
        ChainConfig::default(),
    )
    .unwrap();
    let mut scratch = Vec::new();
    // Every k-mer occurs about 25,000 times per strand: none gives anchors, all are left to
    // dense walks, and nothing of the 1.25 billion anchor product is held.
    let found = window_chains(
        &table,
        &query,
        &mut scratch,
        CHAINING_BYTES,
        MAX_EXAMINED,
        &|| false,
    )
    .unwrap();
    let (chains, above) = (found.chains, found.dense_above);
    assert!(chains.is_empty());
    assert_eq!(above, Some(0));
    assert_eq!(scratch.capacity(), 0);
}

#[test]
fn periodic_chains_enumerated() {
    let query = b"ACGT".repeat(25_000);
    let table = QueryTable::new(
        &query,
        false,
        AnchorConfig::default(),
        ChainConfig::default(),
    )
    .unwrap();
    let mut scratch = Vec::new();
    let found = window_chains(
        &table,
        &query,
        &mut scratch,
        CHAINING_BYTES,
        MAX_EXAMINED,
        &|| false,
    )
    .unwrap();
    assert!(found.chains.len() > 99_000);
    assert_eq!(found.dense_above, None);
    assert_eq!(scratch.capacity(), 0);
    assert!(found.chains.iter().all(|chain| chain.anchors.len() == 3));
}

/// A periodic query or window shorter than a chain gives no copy of the repeat: every anchor
/// lies within both, whichever of the two is the short one.
#[test]
fn short_periodic_bounded() {
    let config = AnchorConfig::default();
    let minimum = ChainConfig::default().min_length(config.a) as usize;
    let a = u32::from(config.a);
    assert_eq!((a, minimum), (15, 40));
    let long = b"ACGT".repeat(300);
    for length in [12, 14, 15, 16, 39, 40, 41, 80] {
        let short = &long[..length];
        for (query, window) in [(&long[..], short), (short, &long[..]), (short, short)] {
            let table = QueryTable::new(query, false, config, ChainConfig::default()).unwrap();
            let copies = periodic_chains(&table, window, CHAINING_BYTES).unwrap();
            assert_eq!(copies.is_some(), length >= minimum, "{length}");
            let found = chains(query, false, window);
            assert!(!found.is_empty() || length < minimum, "{length}");
            for anchor in found.iter().flat_map(|chain| &chain.anchors) {
                assert!(anchor.contig + a <= window.len() as u32, "{anchor:?}");
                assert!(anchor.query + a <= query.len() as u32, "{anchor:?}");
            }
        }
    }
}

#[test]
fn chains_both_strands() {
    let query = random_bases(&mut rng(1), 3000);
    let window = [
        random_bases(&mut rng(2), 500),
        query[1000..2500].to_vec(),
        random_bases(&mut rng(3), 500),
    ]
    .concat();
    let found = chains(&query, false, &window);
    assert_eq!(found.len(), 1);
    let chain = &found[0];
    assert!(!chain.strand.is_reverse());
    assert_eq!(position(chain.anchors[0]), (500, 1000));
    assert!(chain.anchors.last().unwrap().query >= 2480);
    assert_eq!(diagonals(chain), [500]);

    let window = [
        random_bases(&mut rng(4), 300),
        reverse_complement(&query[200..1800]),
    ]
    .concat();
    let found = chains(&query, false, &window);
    assert_eq!(found.len(), 1);
    assert!(found[0].strand.is_reverse());
    // In the reverse complement of the window the copy starts at 0 and holds query 200..1800.
    let first = found[0].anchors[0];
    assert_eq!(i64::from(first.contig) - i64::from(first.query), -200);
    assert!(found[0].anchors.last().unwrap().query >= 1780);
}

#[test]
fn origin_chain_splits() {
    let query = random_bases(&mut rng(5), 2000);
    let window = [query[1500..].to_vec(), query[..600].to_vec()].concat();
    let found = chains(&query, true, &window);
    assert_eq!(found.len(), 1);
    assert_eq!(position(found[0].anchors[0]), (0, 1500));
    assert!(*found[0].offsets.last().unwrap() >= 1080);
    // One diagonal across the origin, counted from the first anchor at window position 0.
    assert_eq!(diagonals(&found[0]), [0]);
    let linear = chains(&query, false, &window);
    assert_eq!(linear.len(), 2);
    let mut parts: Vec<(u32, u32)> = linear
        .iter()
        .map(|chain| (chain.anchors[0].query, *chain.offsets.last().unwrap()))
        .collect();
    parts.sort_unstable();
    assert_eq!((parts[0].0, parts[1].0), (0, 1500));
    assert!(parts[0].1 <= 600 - 15 && parts[1].1 <= 500 - 15);
}

#[test]
fn repeats_chain_apart() {
    let repeat = random_bases(&mut rng(6), 800);
    let query = [
        repeat.clone(),
        random_bases(&mut rng(7), 1000),
        repeat.clone(),
    ]
    .concat();
    let found = chains(&query, false, &repeat);
    let mut starts: Vec<u32> = found.iter().map(|chain| chain.anchors[0].query).collect();
    starts.sort_unstable();
    assert_eq!(starts, [0, 1800]);
    // Two copies of a circular query in a row: no chain covers more than one query length.
    let plasmid = random_bases(&mut rng(8), 1500);
    let window = [plasmid.clone(), plasmid.clone()].concat();
    let found = chains(&plasmid, true, &window);
    assert!(found.len() >= 2);
    assert!(
        found
            .iter()
            .all(|chain| chain.offsets.last().unwrap() + 15 <= 1500)
    );
}

#[test]
fn mutated_copy_chains() {
    let query = random_bases(&mut rng(9), 4000);
    let mut copy = query.clone();
    for position in (25..copy.len()).step_by(60) {
        copy[position] = if copy[position] == b'A' { b'C' } else { b'A' };
    }
    let found = chains(&query, false, &copy);
    assert_eq!(found.len(), 1);
    assert!(found[0].anchors.len() > 100);
    let poly = [vec![b'A'; 300], random_bases(&mut rng(10), 100)].concat();
    let (table, low) = QueryTable::split(
        &poly,
        false,
        AnchorConfig::default(),
        ChainConfig::default(),
    )
    .unwrap();
    let mut anchors = Vec::new();
    find_anchors(&table, &[b'A'; 500], &mut anchors, None, 0);
    assert!(anchors.is_empty());
    find_anchors(&low, &[b'A'; 500], &mut anchors, None, 0);
    assert!(!anchors.is_empty());
    assert!(
        AnchorConfig {
            stride: 3,
            ..AnchorConfig::default()
        }
        .validate()
        .is_err()
    );
}

#[test]
fn drift_splits_chain() {
    let chain = Chain {
        strand: Strand::Forward,
        anchors: [
            (0, 0),
            (100, 100),
            (200, 200),
            (900, 300),
            (1000, 400),
            (1100, 500),
        ]
        .map(|(contig, query)| Anchor {
            strand: Strand::Forward,
            contig,
            query,
        })
        .to_vec(),
        offsets: vec![0, 100, 200, 300, 400, 500],
        score: 90,
    };
    let parts = split_by_drift(&chain, 64, 3);
    assert_eq!(parts.len(), 2);
    assert_eq!(position(parts[1].anchors[0]), (900, 300));
    assert_eq!(parts[1].offsets, [0, 100, 200]);
    assert_eq!(split_by_drift(&chain, 1_000, 3).len(), 1);
}

#[test]
fn split_by_entropy() {
    let mut generator = rng(12);
    let query = [
        random_bases(&mut generator, 2000),
        b"AT".repeat(50),
        vec![b'A'; 40],
        b"AACAAG".repeat(10),
        random_bases(&mut generator, 2000),
    ]
    .concat();
    let config = AnchorConfig::default();
    let (table, low) = QueryTable::split(&query, false, config, ChainConfig::default()).unwrap();
    let mut low_kmers = 0;
    crate::seeds::kmers(&query, config.a, |kmer| {
        let mut counts = [0u32; 4];
        for at in 0..config.a {
            counts[((kmer.forward >> (2 * at)) & 3) as usize] += 1;
        }
        let entropy: f64 = counts
            .iter()
            .filter(|&&count| count > 0)
            .map(|&count| {
                let share = f64::from(count) / f64::from(config.a);
                -share * share.log2()
            })
            .sum();
        let passes = entropy >= config.min_entropy;
        low_kmers += usize::from(!passes);
        assert_eq!(table.multiplicity(kmer.forward) > 0, passes);
        assert_eq!(low.multiplicity(kmer.forward) > 0, !passes);
    });
    assert!(low_kmers > 100);
}

#[test]
fn copy_across_pieces() {
    // The query is scanned in pieces of 65,536 bases; a copy across the first border chains
    // as one, with anchors on both sides and in the last a - 1 bases before it.
    let query = random_bases(&mut rng(11), 150_000);
    let found = chains(&query, false, &query[60_000..72_000]);
    assert_eq!(found.len(), 1);
    let queries: Vec<u32> = found[0].anchors.iter().map(|anchor| anchor.query).collect();
    assert!(queries.iter().any(|&at| at < 65_000));
    assert!(queries.iter().any(|&at| (65_522..65_536).contains(&at)));
    assert!(queries.iter().any(|&at| at > 66_000));
    assert!(queries.len() > 2_000);
}

#[test]
fn retained_capacity_ignored() {
    // A buffer kept from an earlier, larger window must not change which anchors this window
    // takes: a capacity that alone fills the budget used to send every k-mer to dense walks.
    let query = random_bases(&mut rng(17), 2000);
    let window = [&random_bases(&mut rng(18), 500)[..], &query[200..1800]].concat();
    let table = QueryTable::new(
        &query,
        false,
        AnchorConfig::default(),
        ChainConfig::default(),
    )
    .unwrap();
    let fresh = window_chains(
        &table,
        &window,
        &mut Vec::new(),
        CHAINING_BYTES,
        MAX_EXAMINED,
        &|| false,
    )
    .unwrap();
    let mut retained = Vec::with_capacity(CHAINING_BYTES / std::mem::size_of::<Anchor>());
    let reused = window_chains(
        &table,
        &window,
        &mut retained,
        CHAINING_BYTES,
        MAX_EXAMINED,
        &|| false,
    )
    .unwrap();
    assert_eq!(fresh.dense_above, None);
    assert_eq!(reused.dense_above, fresh.dense_above);
    assert_eq!(reused.chains, fresh.chains);
    assert!(retained.capacity() < CHAINING_BYTES / std::mem::size_of::<Anchor>());
}

#[test]
fn diagonal_matches_dp() {
    let mut random = rng(0x515e);
    for (length, step, gap) in [(900, 2, 2), (25_000, 6, 5_000), (25_000, 64, 64)] {
        let query = random_bases(&mut random, length);
        for circular in [false, true] {
            let table = QueryTable::new(
                &query,
                circular,
                AnchorConfig::default(),
                ChainConfig {
                    max_gap: gap,
                    min_anchors: 4,
                    min_score: 80,
                },
            )
            .unwrap();
            for strand in [Strand::Forward, Strand::Reverse] {
                let mut offset = 0;
                let line: Vec<_> = (0..340)
                    .map(|_| {
                        offset += random.random_range(1..=step);
                        Anchor {
                            strand,
                            contig: 203 + offset,
                            query: 18 + offset,
                        }
                    })
                    .collect();
                for n in [0, 1, 2, 4, 17, 64, 65, 340] {
                    assert_eq!(diagonal_score(&table, &line[..n]).is_some(), n > 0);
                    compare_chains(&table, &line[..n]);
                }
                for mode in 0..4 {
                    let mut changed = line.clone();
                    let at = random.random_range(1..changed.len() - 1);
                    match mode {
                        0 => changed[at] = changed[at - 1],
                        1 => changed[at].query += 1,
                        2 => {
                            for anchor in &mut changed[at..] {
                                anchor.contig += gap;
                                anchor.query += gap;
                            }
                        }
                        _ => {
                            let origin = changed[at].query;
                            for anchor in &mut changed {
                                anchor.query =
                                    (anchor.query + length as u32 - origin) % length as u32;
                            }
                        }
                    }
                    assert!(diagonal_score(&table, &changed).is_none());
                    compare_chains(&table, &changed);
                }
            }
        }
    }
}

fn compare_chains(table: &QueryTable, anchors: &[Anchor]) {
    let run = |fast, limit, initial, stop| {
        let stopped = || stop;
        let mut examined = Examined::new(limit, &stopped);
        examined.count = initial;
        examined.window_anchors = anchors.len() + 40;
        let mut chains = Vec::new();
        let result = if fast {
            chain_anchors(table, anchors, &mut chains, &mut examined)
        } else {
            chain_general(table, anchors, &mut chains, &mut examined)
        };
        let sizes: Vec<_> = chains
            .iter()
            .map(|c| (c.anchors.capacity(), c.offsets.capacity()))
            .collect();
        (result, chains, sizes, examined.count)
    };
    let work = run(false, MAX_EXAMINED, 0, false).3;
    for (limit, initial, stop) in [
        (work, 0, false),
        (work.saturating_sub(1), 0, false),
        (MAX_EXAMINED, STOP_CHECK - 10, true),
        (STOP_CHECK - 1, STOP_CHECK - 10, true),
    ] {
        assert_eq!(
            run(true, limit, initial, stop),
            run(false, limit, initial, stop)
        );
    }
}

#[test]
fn chaining_work_bounded() {
    // One 15-mer at 40 query positions 6,000 apart and 50 window positions 20 apart: no
    // predecessor is valid, as the query steps are 0 or above the largest gap, yet each anchor
    // examines copies before it. The work ends in an error, never in fewer chains.
    let query = random_bases(&mut rng(10), 240_000);
    let table = QueryTable::new(
        &query,
        false,
        AnchorConfig::default(),
        ChainConfig::default(),
    )
    .unwrap();
    let copies: Vec<Anchor> = (0..50u32)
        .flat_map(|j| {
            (0..40u32).map(move |i| Anchor {
                strand: Strand::Forward,
                contig: 20 * j,
                query: 6000 * i,
            })
        })
        .collect();
    let run = |anchors: &[Anchor], limit: u64, stop: bool| {
        let stopped = move || stop;
        let mut examined = Examined::new(limit, &stopped);
        let mut chains = Vec::new();
        let result = chain_anchors(&table, anchors, &mut chains, &mut examined).map(|()| chains);
        (result, examined.count)
    };
    let (result, work) = run(&copies, u64::MAX, false);
    assert_eq!(result, Ok(Vec::new()));
    // Fewer than the 40^2 x 50 x 49 / 2 = 1,960,000 predecessors before them, as once the work
    // passes the lookback of every anchor only those near the diagonal are examined.
    assert!(work < 1_960_000);
    assert_eq!(run(&copies, work, false).0, Ok(Vec::new()));
    assert_eq!(
        run(&copies, work - 1, false).0,
        Err(AlignmentError::ChainingBudget(Budgeted::ChainingWork, None))
    );
    // Copies at one query position are near the diagonal of each other: millions are examined.
    let line: Vec<Anchor> = (0..3_000u32)
        .map(|contig| Anchor {
            strand: Strand::Forward,
            contig,
            query: 0,
        })
        .collect();
    assert_eq!(run(&line, u64::MAX, true).0, Err(AlignmentError::Stopped));
}

#[test]
fn single_anchor_chains() {
    let query = random_bases(&mut rng(31), 1_600);
    let mut random = rng(32);
    // Eighteen query bases at a looked-up window position give exactly one anchor.
    let window = [
        random_bases(&mut random, 300),
        query[100..118].to_vec(),
        random_bases(&mut random, 300),
    ]
    .concat();
    let short = chains(&query[..1_000], false, &window);
    assert_eq!(short.len(), 1);
    assert_eq!(position(short[0].anchors[0]), (300, 100));
    assert!(chains(&query, false, &window).is_empty());
}

/// The best link of every anchor as found by examining every predecessor one by one.
fn links_one_by_one(table: &QueryTable, anchors: &[Anchor]) -> Vec<(i64, usize, i64)> {
    let a = i64::from(table.anchors().a);
    let max_gap = i64::from(table.chains().max_gap);
    let length = i64::from(table.query_length());
    let mut links: Vec<(i64, usize, i64)> = Vec::new();
    for (current, anchor) in anchors.iter().enumerate() {
        let (mut best, mut from, mut best_span) = (a, usize::MAX, 0);
        let end = anchors[..current].partition_point(|earlier| earlier.contig < anchor.contig);
        let mut eligible = 0;
        for earlier in (0..end).rev() {
            let contig_step = i64::from(anchor.contig) - i64::from(anchors[earlier].contig);
            if contig_step > max_gap {
                break;
            }
            let mut query_step = i64::from(anchor.query) - i64::from(anchors[earlier].query);
            if table.circular() && query_step <= 0 {
                query_step += length;
            }
            if query_step <= 0 || query_step > max_gap || links[earlier].2 + query_step + a > length
            {
                continue;
            }
            let drift = (contig_step - query_step).abs();
            if drift > DRIFT_BASES + contig_step.min(query_step) / DRIFT_SHARE {
                continue;
            }
            eligible += 1;
            let gap_cost = if drift == 0 {
                0
            } else {
                drift / DRIFT_COST + 1 + i64::from(64 - (drift as u64).leading_zeros()) / 2
            };
            let gained = links[earlier].0 + contig_step.min(query_step).min(a) - gap_cost;
            if gained > best {
                (best, from, best_span) = (gained, earlier, links[earlier].2 + query_step);
            }
            if eligible == LOOKBACK {
                break;
            }
        }
        links.push((best, from, best_span));
    }
    links
}

#[test]
fn runs_link_as_one_by_one() {
    // Runs of up to 80 anchors at one window position, some near a few diagonals and the rest
    // anywhere on the query, so runs are searched and many steps wrap around a circular origin.
    let query = random_bases(&mut rng(40), 9_000);
    let mut random = rng(41);
    for circular in [false, true] {
        let table = QueryTable::new(
            &query,
            circular,
            AnchorConfig::default(),
            ChainConfig::default(),
        )
        .unwrap();
        let mut anchors = Vec::new();
        for contig in (0..12_000u32).step_by(7) {
            for _ in 0..random.random_range(0..80u32) {
                let query = if random.random_range(0..3) == 0 {
                    let diagonal = [0, 3_000, 8_500][random.random_range(0..3)];
                    (contig + diagonal + random.random_range(0..120)) % 9_000
                } else {
                    random.random_range(0..9_000)
                };
                anchors.push(Anchor {
                    strand: Strand::Forward,
                    contig,
                    query,
                });
            }
        }
        anchors.sort_unstable();
        anchors.dedup();
        let mut examined = Examined::new(u64::MAX, &|| false);
        let links = chain_links(&table, &anchors, &mut examined).unwrap();
        let found: Vec<(i64, usize, i64)> = links
            .iter()
            .map(|link| (i64::from(link.score), link.previous, i64::from(link.span)))
            .collect();
        assert_eq!(found, links_one_by_one(&table, &anchors));
        assert!(found.iter().filter(|link| link.1 != usize::MAX).count() > anchors.len() / 4);
    }
}

#[test]
#[ignore = "timing: run in release with --nocapture"]
fn dense_runs_timed() {
    // As the slowest window of SAMEA6809557: 22,293 bases with anchors at every third position,
    // about 44 per position, against a query of 83,586 bases.
    let query = random_bases(&mut rng(50), 83_586);
    let mut random = rng(51);
    for circular in [false, true] {
        let table = QueryTable::new(
            &query,
            circular,
            AnchorConfig::default(),
            ChainConfig::default(),
        )
        .unwrap();
        let mut anchors = Vec::new();
        for contig in (0..22_293u32).step_by(3) {
            for _ in 0..random.random_range(0..88u32) {
                anchors.push(Anchor {
                    strand: Strand::Forward,
                    contig,
                    query: random.random_range(0..83_586),
                });
            }
        }
        anchors.sort_unstable();
        anchors.dedup();
        let clock = std::time::Instant::now();
        let expected = links_one_by_one(&table, &anchors);
        let one_by_one = clock.elapsed();
        let clock = std::time::Instant::now();
        let mut examined = Examined::new(u64::MAX, &|| false);
        let links = chain_links(&table, &anchors, &mut examined).unwrap();
        let searched = clock.elapsed();
        let found: Vec<(i64, usize, i64)> = links
            .iter()
            .map(|link| (i64::from(link.score), link.previous, i64::from(link.span)))
            .collect();
        assert_eq!(found, expected);
        println!(
            "circular {circular} anchors {} one by one {one_by_one:?} searched {searched:?} examined {}",
            anchors.len(),
            examined.count
        );
    }
}

#[test]
fn index_after_lookback() {
    assert!(!index_from(8 * 1_000, 1_000));
    assert!(index_from(8 * 1_000 + 1, 1_000));
    assert!(!index_from(8 * 255 + 1, 255));
    assert!(index_from(8 * 256 + 1, 256));
}

#[test]
fn tight_band_and_stale_groups_link_as_one_by_one() {
    // Small max_gap exercises tight adaptive buckets (64/128) and stale-group skipping across
    // distant contig clusters on both linear and circular queries.
    let query = random_bases(&mut rng(63), 12_000);
    let mut random = rng(64);
    let chains = ChainConfig {
        max_gap: 400,
        ..ChainConfig::default()
    };
    for circular in [false, true] {
        let table = QueryTable::new(&query, circular, AnchorConfig::default(), chains).unwrap();
        let mut anchors = Vec::new();
        for cluster in 0..8u32 {
            let base = cluster * 3_000;
            for step in (0..600u32).step_by(9) {
                let contig = base + step;
                for _ in 0..random.random_range(4..18u32) {
                    let q = if random.random_bool(0.35) {
                        (contig
                            + [0, 4_000, 11_800][random.random_range(0..3)]
                            + random.random_range(0..40))
                            % 12_000
                    } else {
                        random.random_range(0..12_000)
                    };
                    anchors.push(Anchor {
                        strand: Strand::Forward,
                        contig,
                        query: q,
                    });
                }
            }
        }
        anchors.sort_unstable();
        anchors.dedup();
        let drift = DRIFT_BASES + 400 / DRIFT_SHARE;
        let idx = DiagonalIndex::new(&table, &anchors, 0, drift).unwrap();
        assert!(
            (1i64 << idx.bucket_shift) < MAX_DIAGONALS,
            "expected tighter adaptive bucket width, got {}",
            1i64 << idx.bucket_shift
        );
        let mut examined = Examined::new(u64::MAX, &|| false);
        let links = chain_links(&table, &anchors, &mut examined).unwrap();
        let found: Vec<(i64, usize, i64)> = links
            .iter()
            .map(|link| (i64::from(link.score), link.previous, i64::from(link.span)))
            .collect();
        assert_eq!(found, links_one_by_one(&table, &anchors));
        assert!(found.iter().filter(|link| link.1 != usize::MAX).count() > anchors.len() / 5);
    }
}

#[test]
fn wide_gaps_link_as_one_by_one() {
    // A largest gap of 10,000 drifts up to 2,050 diagonals: on a circular query a lookup could
    // need more groups than it holds, so the predecessors are examined one by one.
    let query = random_bases(&mut rng(60), 9_000);
    let mut random = rng(61);
    let chains = ChainConfig {
        max_gap: 10_000,
        ..ChainConfig::default()
    };
    for circular in [false, true] {
        let table = QueryTable::new(&query, circular, AnchorConfig::default(), chains).unwrap();
        let mut anchors = Vec::new();
        for contig in (0..20_000u32).step_by(11) {
            for _ in 0..random.random_range(0..40u32) {
                anchors.push(Anchor {
                    strand: Strand::Forward,
                    contig,
                    query: random.random_range(0..9_000),
                });
            }
        }
        anchors.sort_unstable();
        anchors.dedup();
        let drift = DRIFT_BASES + 10_000 / DRIFT_SHARE;
        assert_eq!(
            DiagonalIndex::new(&table, &anchors, 0, drift).is_some(),
            !circular
        );
        let mut examined = Examined::new(u64::MAX, &|| false);
        let links = chain_links(&table, &anchors, &mut examined).unwrap();
        let found: Vec<(i64, usize, i64)> = links
            .iter()
            .map(|link| (i64::from(link.score), link.previous, i64::from(link.span)))
            .collect();
        assert_eq!(found, links_one_by_one(&table, &anchors));
    }
}

#[test]
fn index_priced() {
    // The index is built only when it fits beside what the window's anchors are priced at.
    let query = random_bases(&mut rng(62), 9_000);
    let table = QueryTable::new(
        &query,
        false,
        AnchorConfig::default(),
        ChainConfig::default(),
    )
    .unwrap();
    let anchors: Vec<Anchor> = (0..1_000u32)
        .map(|at| Anchor {
            strand: Strand::Forward,
            contig: 30 * at,
            query: (7 * at) % 9_000,
        })
        .collect();
    let drift = DRIFT_BASES + 5_000 / DRIFT_SHARE;
    assert!(DiagonalIndex::new(&table, &anchors, 0, drift).is_some());
    let mut most = 0;
    while anchor_bytes(most + 1, &table) <= CHAINING_BYTES {
        most += 1;
    }
    assert!(DiagonalIndex::new(&table, &anchors, most, drift).is_none());
}

/// Bases of one stored frame of a packed sequence.
const FRAME: usize = 16_368;

/// The bases of `contig` packed four per byte, lowest bits first, one buffer per frame.
fn pack_frames(contig: &[u8]) -> Vec<Vec<u8>> {
    let code = crate::align::anchors::clean_base_code;
    (contig.chunks(FRAME))
        .map(|frame| {
            let mut packed = vec![0u8; frame.len().div_ceil(4)];
            for (at, &base) in frame.iter().enumerate() {
                packed[at / 4] |= (code(base) as u8) << (2 * (at % 4));
            }
            packed
        })
        .collect()
}

/// Whether bases `range` of a packed contig are proven empty, and their anchors if so.
fn proof(
    table: &QueryTable,
    low: Option<&QueryTable>,
    frames: &[Vec<u8>],
    range: std::ops::Range<usize>,
    (dense, examined): (usize, u64),
) -> Option<usize> {
    let last = (range.end.max(range.start + 1) - 1) / FRAME;
    let chunks: Vec<&[u8]> = frames[range.start / FRAME..=last]
        .iter()
        .map(Vec::as_slice)
        .collect();
    let bases = PackedBases {
        chunks: &chunks,
        first: range.start % FRAME,
        len: range.len(),
    };
    packed_empty(table, low, bases, dense, examined)
}

/// The anchors of `window` when stage 3 finds no chain and no dense walk in it, and no error;
/// `None` otherwise.
fn read_empty(
    table: &QueryTable,
    low: Option<&QueryTable>,
    window: &[u8],
    (dense, examined): (usize, u64),
) -> Option<usize> {
    let band = crate::align::BandConfig::default();
    let mut scratch = Vec::new();
    let (found, count) =
        chains_with_anchors(table, window, &mut scratch, None, dense, examined, &|| {
            false
        })
        .ok()?;
    let main = found.dense_above.map(|above| (table, above));
    for (table, above) in main.into_iter().chain(low.map(|low| (low, 0))) {
        let walks = crate::align::dense_walks(table, window, above, band, dense).ok()?;
        if !walks.walks.is_empty() {
            return None;
        }
    }
    found.chains.is_empty().then_some(count)
}

/// The table of `query` and its low-complexity table, if any.
fn split_tables(query: &[u8], anchors: AnchorConfig) -> (QueryTable, Option<QueryTable>) {
    let (table, low) = QueryTable::split(query, false, anchors, ChainConfig::default()).unwrap();
    (table, (low.max_occurrences() > 0).then_some(low))
}

#[test]
fn packed_proofs_replay() {
    // Short and long queries, one just past the single-anchor length, one with low-complexity
    // runs; a contig of three frames holds exact, reverse, sparse and mutated copies and runs.
    let mut random = rng(0x9e57);
    let long = random_bases(&mut random, 3_000);
    let short = random_bases(&mut random, 300);
    let edge = random_bases(&mut random, 1_001);
    let runs = [
        random_bases(&mut random, 500),
        vec![b'A'; 60],
        b"AT".repeat(30),
        random_bases(&mut random, 500),
    ]
    .concat();
    let mut contig = random_bases(&mut random, 3 * FRAME + 500);
    let mut mutated = short[..200].to_vec();
    for at in (5..200).step_by(12) {
        mutated[at] = if mutated[at] == b'A' { b'C' } else { b'A' };
    }
    let planted: [(usize, Vec<u8>); 12] = [
        (FRAME - 200, long[..400].to_vec()),
        (5_000, reverse_complement(&long[1_000..1_400])),
        (8_000, long[2_000..2_018].to_vec()),
        (9_000, long[2_100..2_118].to_vec()),
        (9_200, long[2_500..2_518].to_vec()),
        (12_000, mutated),
        (14_000, vec![b'T'; 80]),
        (15_000, vec![b'A'; 80]),
        (2 * FRAME - 50, b"TA".repeat(40)),
        (20_000, edge[300..700].to_vec()),
        (25_000, reverse_complement(&short[50..250])),
        (3 * FRAME - 10, runs[480..640].to_vec()),
    ];
    for (at, bases) in &planted {
        contig[*at..*at + bases.len()].copy_from_slice(bases);
    }
    let frames = pack_frames(&contig);
    // Every start lane at each planted copy and across frame ends, and random windows.
    let mut ranges = Vec::new();
    for &(point, _) in &planted {
        for lane in 0..4 {
            for length in [15, 40, 200, 801, 2_000, 16_400] {
                let start = point.saturating_sub(lane + 37);
                ranges.push(start..(start + length).min(contig.len()));
            }
            ranges.push(point + lane..point + lane + 64);
        }
    }
    for _ in 0..300 {
        let start = random.random_range(0..contig.len() - 16);
        let length = random.random_range(16..3_000).min(contig.len() - start);
        ranges.push(start..start + length);
    }
    let limits = (CHAINING_BYTES, MAX_EXAMINED);
    let (mut proven, mut missed, mut windows) = (0, 0, 0);
    for (a, stride) in [8u8, 15, 31]
        .into_iter()
        .flat_map(|a| [1u8, 2, 4, 8, 16, 32].map(|stride| (a, stride)))
    {
        let anchors = AnchorConfig {
            a,
            stride,
            ..AnchorConfig::default()
        };
        for query in [&long, &short, &edge, &runs] {
            let (table, low) = split_tables(query, anchors);
            for low in [low.as_ref(), None] {
                for range in &ranges {
                    windows += 1;
                    let read = read_empty(&table, low, &contig[range.clone()], limits);
                    match proof(&table, low, &frames, range.clone(), limits) {
                        Some(count) => {
                            assert_eq!(read, Some(count), "a={a} stride={stride} {range:?}");
                            proven += 1;
                        }
                        None => missed += usize::from(read.is_some()),
                    }
                }
            }
        }
    }
    eprintln!("{windows} windows: {proven} proven empty, {missed} empty but unproven");
    assert!(
        proven > windows / 4 && missed > 0,
        "{proven} {missed} {windows}"
    );
}

#[test]
fn single_anchor_unproven() {
    // A 40-base query and a copy with substitutions at 15 and 29: at stride four only the word
    // at zero survives, and its one anchor can align 38 of 40 bases. A long query needs three.
    let mut random = rng(0x40);
    let query = random_bases(&mut random, 40);
    let mut copy = query.clone();
    for at in [15, 29] {
        copy[at] = if copy[at] == b'G' { b'T' } else { b'G' };
    }
    let window = [
        random_bases(&mut random, 100),
        copy,
        random_bases(&mut random, 100),
    ]
    .concat();
    let frames = pack_frames(&window);
    let limits = (CHAINING_BYTES, MAX_EXAMINED);
    let (table, low) = split_tables(&query, AnchorConfig::default());
    assert!(low.is_none());
    assert_eq!(count_anchors(&table, &window), 1);
    assert_eq!(proof(&table, None, &frames, 0..window.len(), limits), None);
    let mut scratch = Vec::new();
    let found = window_chains(
        &table,
        &window,
        &mut scratch,
        CHAINING_BYTES,
        MAX_EXAMINED,
        &|| false,
    );
    assert_eq!(found.unwrap().chains.len(), 1);
    let longer = [query.clone(), random_bases(&mut random, 1_200)].concat();
    let (table, low) = split_tables(&longer, AnchorConfig::default());
    let proven = proof(&table, low.as_ref(), &frames, 0..window.len(), limits);
    assert_eq!(proven, Some(1));
    assert_eq!(read_empty(&table, low.as_ref(), &window, limits), Some(1));
}

#[test]
fn proof_limits_exact() {
    // A copy of 200 query bases gives 47 anchors on one diagonal, below the 50 that chain: their
    // 1,081 predecessors prove the window only within the work limit, as chaining fails past it.
    let mut random = rng(0x47);
    let query = random_bases(&mut random, 3_000);
    let chains = ChainConfig {
        min_anchors: 50,
        ..ChainConfig::default()
    };
    let table = QueryTable::new(&query, false, AnchorConfig::default(), chains).unwrap();
    let window = [random_bases(&mut random, 400), query[..200].to_vec()].concat();
    let frames = pack_frames(&window);
    for (examined, proven) in [(1_080, None), (1_081, Some(47))] {
        let limits = (CHAINING_BYTES, examined);
        assert_eq!(
            proof(&table, None, &frames, 0..window.len(), limits),
            proven
        );
        assert_eq!(read_empty(&table, None, &window, limits), proven);
    }
    // Copies of a 16-base unit occur thousands of times: past the anchor bytes their k-mers go
    // to dense walks, so no proof holds even below the fewest anchors.
    let unit = random_bases(&mut random, 16);
    let chains = ChainConfig {
        min_anchors: 1 << 30,
        ..ChainConfig::default()
    };
    let table = QueryTable::new(&unit.repeat(4_096), false, AnchorConfig::default(), chains);
    let (table, window) = (table.unwrap(), unit.repeat(150));
    assert!(!table.is_periodic());
    let frames = pack_frames(&window);
    let limits = (CHAINING_BYTES, MAX_EXAMINED);
    assert_eq!(proof(&table, None, &frames, 0..window.len(), limits), None);
    let found = window_chains(
        &table,
        &window,
        &mut Vec::new(),
        CHAINING_BYTES,
        MAX_EXAMINED,
        &|| false,
    );
    assert!(found.unwrap().dense_above.is_some());
    // Low walks price the window: one longer than the dense budget fails without a start.
    let runs = [random_bases(&mut random, 700), vec![b'A'; 100]].concat();
    let (table, low) = split_tables(&runs, AnchorConfig::default());
    let window = random_bases(&mut random, 500);
    let frames = pack_frames(&window);
    for (dense, proven) in [(499, None), (500, Some(0))] {
        let limits = (dense, MAX_EXAMINED);
        assert_eq!(proof(&table, low.as_ref(), &frames, 0..500, limits), proven);
        assert_eq!(read_empty(&table, low.as_ref(), &window, limits), proven);
    }
}

#[test]
fn walked_windows_unproven() {
    // A run of T pairs the run of A of the query on the reverse strand, as low walks: no proof
    // with the low table, a proof without it. Periodic and circular queries are never proven.
    let mut random = rng(0x41);
    let query = [random_bases(&mut random, 1_000), vec![b'A'; 100]].concat();
    let window = [random_bases(&mut random, 64), vec![b'T'; 200]].concat();
    let frames = pack_frames(&window);
    let limits = (CHAINING_BYTES, MAX_EXAMINED);
    let (table, low) = split_tables(&query, AnchorConfig::default());
    let low = low.unwrap();
    for range in [0..window.len(), 60..120, 64..200] {
        assert_eq!(
            proof(&table, Some(&low), &frames, range.clone(), limits),
            None
        );
        assert_eq!(
            read_empty(&table, Some(&low), &window[range.clone()], limits),
            None
        );
        assert_eq!(proof(&table, None, &frames, range.clone(), limits), Some(0));
    }
    assert_eq!(proof(&table, Some(&low), &frames, 0..63, limits), Some(0));
    let random_window = random_bases(&mut random, 800);
    let frames = pack_frames(&random_window);
    let periodic = split_tables(&b"ACGT".repeat(300), AnchorConfig::default()).0;
    assert!(periodic.is_periodic());
    let circular = QueryTable::new(
        &query,
        true,
        AnchorConfig::default(),
        ChainConfig::default(),
    );
    for table in [periodic, circular.unwrap()] {
        assert_eq!(proof(&table, None, &frames, 0..800, limits), None);
    }
}
