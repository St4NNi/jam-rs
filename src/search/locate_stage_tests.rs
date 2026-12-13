//! Tests of stage 2 reporting, the second pruning and alignment windows.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::bound::CoverageBound;
use super::driver::ENTRIES_AHEAD;
use super::events::DropReason;
use super::locate_stage::{
    LocateOutcome, LocateRequest, LocateWork, LocateWorkspace, ahead_bytes, locate_entry,
    read_entry_locations,
};
use super::query::QueryKmers;
use super::sketch_stage::{PossibleEntry, SketchLimits, find_query_seeds, sketch_stage};
use crate::index::{Shard, build_shard};
use crate::loss::MaxMiss;
use crate::seeds::Seeder;
use crate::test_support::{
    build_options, miss_model, no_stop, parameters, random_bases, rng, test_shard, write_entries,
};
use std::ops::Range;

const FLANK: u64 = 1_000;

#[test]
fn locate_wire_layout() {
    let work = LocateWork {
        entries: 1,
        lookups: 2,
        seed_locations: 3,
        dropped_entries: 4,
        candidate_bins: 7,
        alignment_windows: 8,
        seconds: 9.0,
        ..LocateWork::default()
    };
    let layout = ([1u64, 2, 3, 4, 0, 0, 7, 8], 9.0f64);
    let bytes = postcard::to_allocvec(&layout).unwrap();
    assert_eq!(postcard::to_allocvec(&work).unwrap(), bytes);
    assert_eq!(postcard::from_bytes::<LocateWork>(&bytes).unwrap(), work);
    let json = serde_json::to_value(work).unwrap();
    assert_eq!(json["unverified_entries"], 0);
    assert_eq!(json["verified_bins"], 0);
}

fn kmers(query: &[u8]) -> QueryKmers {
    QueryKmers::new(&Seeder::new(parameters().scheme).unwrap(), query, false)
}

fn bound(length: u64, required_bases: u64) -> CoverageBound<'static> {
    CoverageBound::new(
        miss_model(),
        MaxMiss::default(),
        0.95,
        length,
        false,
        required_bases,
    )
}

/// Runs stage 2 for `possible` and returns the outcome and the work.
fn locate(
    shard: &Shard,
    query: &QueryKmers,
    bound: &CoverageBound,
    possible: &PossibleEntry,
) -> (LocateOutcome, LocateWork) {
    let control = no_stop();
    let request = LocateRequest {
        query,
        bound,
        frequent_seeds: &[],
        flank: FLANK,
    };
    let mut work = LocateWork::default();
    let found = find_query_seeds(shard.seed_file(), query, control).unwrap();
    let candidates = std::slice::from_ref(possible);
    let file = shard.seed_file();
    let locations = read_entry_locations(file, &request, &found, candidates, control, &mut work);
    let mut workspace = LocateWorkspace::default();
    let outcome = locate_entry(
        shard,
        &request,
        possible,
        &locations.unwrap()[0],
        &mut workspace,
        &mut work,
    )
    .unwrap();
    // A located entry hands its opened sequence with its contig table on to stage 3.
    let handed = (workspace.packed.as_ref()).map(crate::index::PackedSequence::contig_starts);
    let table = shard.contig_table(possible.entry).unwrap();
    let located = matches!(outcome, LocateOutcome::Located(_));
    assert_eq!(handed, located.then(|| table.starts()));
    (outcome, work)
}

/// Stages 1 and 2 for every candidate entry.
fn search(
    shard: &Shard,
    query: &[u8],
    required: u64,
) -> Vec<(PossibleEntry, LocateOutcome, LocateWork)> {
    let query_kmers = kmers(query);
    let bound = bound(query.len() as u64, required);
    let control = no_stop();
    let limits = SketchLimits {
        frequent_seed_entries: u64::MAX,
        max_seed_hits: u64::MAX,
    };
    let outcome = sketch_stage(shard.seed_file(), &query_kmers, &bound, limits, control).unwrap();
    outcome
        .candidates
        .into_iter()
        .map(|possible| {
            let (located, work) = locate(shard, &query_kmers, &bound, &possible);
            (possible, located, work)
        })
        .collect()
}

fn windows(outcome: &LocateOutcome) -> Vec<(u32, Vec<Range<u64>>)> {
    match outcome {
        LocateOutcome::Located(located) => located
            .alignment_windows
            .iter()
            .map(|contig| (contig.contig, contig.ranges.clone()))
            .collect(),
        LocateOutcome::Dropped(reason) => panic!("dropped: {reason:?}"),
    }
}

#[test]
fn repeated_bins_overflow() {
    let directory = tempfile::tempdir().unwrap();
    use crate::search::{SearchStage, Searcher};
    use crate::test_support::{search_config, search_with, without_times};
    let bases = random_bases(&mut rng(33), 2000);
    let entry = vec![bases.repeat(48)];
    let shard = test_shard(directory.path(), &[entry.clone(), entry]);
    let query = kmers(&bases);
    let file = shard.seed_file();
    let sketch = sketch_stage(
        file,
        &query,
        &bound(2000, 0),
        SketchLimits {
            frequent_seed_entries: 1,
            max_seed_hits: 0,
        },
        no_stop(),
    )
    .unwrap();
    let pairs = sketch.frequent_seeds.len() * 2;
    assert!(pairs > 0);
    let read = |limit, work: &mut LocateWork| {
        super::locate_stage::frequent_locations(
            file,
            &sketch.frequent_seeds,
            &sketch.found,
            &sketch.candidates,
            (1, limit),
            no_stop(),
            work,
        )
        .unwrap()
    };
    let mut work = LocateWork::default();
    assert!(read(2 * pairs, &mut work).is_none());
    assert_eq!((work.lookups, work.seed_locations), (0, 0));
    assert!(read(usize::MAX, &mut work).is_some());
    assert_eq!(work.lookups, pairs as u64);
    assert!(work.seed_locations > work.lookups);
    let mut config = search_config(3);
    config.last_stage = SearchStage::Locate;
    config.frequent_seed_entries = Some(1);
    let search = |limit| {
        let searcher = Searcher::new(&shard)
            .unwrap()
            .with_locate_slice(1)
            .with_location_limit(limit);
        let (summary, events) = search_with(&searcher, &bases, false, &config, false);
        assert_eq!(summary.locate.entries, 2);
        (without_times(summary), events)
    };
    assert_eq!(search(1), search(usize::MAX));
}

#[test]
fn false_hits_dropped() {
    let directory = tempfile::tempdir().unwrap();
    let mut random = rng(0xfa15e5);
    let query = random_bases(&mut random, 20_000);
    // The fewest buckets put many seeds of the large unrelated entry into each bucket, so a short
    // fingerprint would match some query k-mers; the full check value matches none.
    let entries = vec![
        vec![random_bases(&mut random, 400_000)],
        vec![query.clone()],
    ];
    let mut options = build_options(directory.path(), 2);
    options.bucket_bits = Some(8);
    let output = directory.path().join("shard.jam");
    build_shard(
        &write_entries(directory.path(), &entries),
        &output,
        &options,
    )
    .unwrap();
    let shard = Shard::open(&output).unwrap();
    let results = search(&shard, &query, 0);
    assert!(results.iter().all(|(possible, ..)| possible.entry != 0));
    let (_, outcome, _) = results.iter().find(|(p, ..)| p.entry == 1).unwrap();
    assert_eq!(
        windows(outcome),
        [(0, std::iter::once(0..20_000).collect())]
    );
}

#[test]
fn second_pruning_drops() {
    let directory = tempfile::tempdir().unwrap();
    let mut random = rng(0xb0b);
    let query = random_bases(&mut random, 5_000);
    let entries = vec![vec![random_bases(&mut random, 10_000)]];
    let shard = test_shard(directory.path(), &entries);
    let query_kmers = kmers(&query);
    // As if the sketch had placed every query k-mer in the unrelated entry.
    let possible = PossibleEntry {
        entry: 0,
        coverage_bound: 5_000,
        containment_estimate: 1.0,
        seed_hits: (0..query_kmers.distinct().len() as u32).collect(),
    };
    let (outcome, work) = locate(&shard, &query_kmers, &bound(5_000, 2_500), &possible);
    assert_eq!(outcome, LocateOutcome::Dropped(DropReason::CoverageBound));
    assert_eq!(work.seed_locations, 0);
    assert_eq!(work.dropped_entries, 1);
}

#[test]
fn flank_widens_bins() {
    let directory = tempfile::tempdir().unwrap();
    let mut random = rng(0x3d);
    let query = random_bases(&mut random, 4_000);
    let entries = vec![
        // The query in the middle of the second contig.
        vec![
            random_bases(&mut random, 3_000),
            [
                random_bases(&mut random, 20_000),
                query.clone(),
                random_bases(&mut random, 20_000),
            ]
            .concat(),
        ],
        // The query split over the end of one contig and the start of the next.
        vec![
            [random_bases(&mut random, 10_000), query[..2_000].to_vec()].concat(),
            [query[2_000..].to_vec(), random_bases(&mut random, 10_000)].concat(),
        ],
    ];
    let shard = test_shard(directory.path(), &entries);
    let results = search(&shard, &query, 2_000);
    assert_eq!(results.len(), 2);
    for (possible, outcome, _) in &results {
        let windows = windows(outcome);
        if possible.entry == 0 {
            // Bins hold 256 bases and start at multiples of 256 in entry coordinates.
            assert_eq!(windows.len(), 1, "{windows:?}");
            let (contig, ranges) = &windows[0];
            assert_eq!((*contig, ranges.len()), (1, 1));
            let range = &ranges[0];
            assert!(range.start <= 20_000 - FLANK && range.start + 256 + FLANK >= 20_000);
            assert!(range.end >= 24_000 + FLANK - 21 && range.end <= 24_000 + FLANK + 256);
        } else {
            assert_eq!(windows.len(), 2, "{windows:?}");
            assert_eq!(windows[0].0, 0);
            assert_eq!(windows[0].1.len(), 1);
            assert!(windows[0].1[0].start <= 10_000 - FLANK);
            assert_eq!(windows[0].1[0].end, 12_000);
            assert_eq!(windows[1].0, 1);
            assert_eq!(windows[1].1[0].start, 0);
            assert!(windows[1].1[0].end >= 2_000 + FLANK - 21);
        }
    }
}

/// The entries ahead of the workers ask for as many bytes in all as 128 entries of 1/1024 of the
/// block cache, at least 1 MiB each, did: an eighth of the cache, at least 128 MiB.
#[test]
fn entries_ahead_bytes() {
    for ram in [64 << 20, 1 << 30, 4 << 30, 16 << 30, 100 << 30] {
        let before = 128 * (ram / 1024).max(1 << 20);
        assert_eq!(
            ENTRIES_AHEAD as u64 * ahead_bytes(Some(ram)),
            before,
            "{ram}"
        );
    }
    assert_eq!(ahead_bytes(None), u64::MAX);
}
