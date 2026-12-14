//! Searches of shards on a slow test store: the results equal a local search, cold and warm, and
//! the store counts each request by the part of the shard it reads and how many run at once.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::driver::SearchConfig;
use super::events::EntryEvent;
use super::locate_stage::prefetch_batch;
use crate::index::{Location, Part, Place, Plan, Shard, ShardOptions, build_shard, warm};
use crate::storage::{BlockCache, CacheConfig, ReadCost, S3Config, S3Limits};
use crate::test_support::{
    Reply, build_options, diverged, etag_of, random_bases, rng, runtime, search_events, serve,
    without_times, write_entries,
};
use rand::RngExt;
use rayon::prelude::*;
use std::collections::{BTreeMap, HashMap};
use std::path::Path;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};

const SHARDS: usize = 2;
const ENTRIES: usize = 40;
const QUERY_LENGTH: usize = 1_300;
/// The wait of the store per request, so requests overlap as on S3.
const DELAY: Duration = Duration::from_millis(3);

/// The bytes and ETag of a file of the test store.
type StoredFile = Arc<(Vec<u8>, String)>;

/// How fast the test store answers: a wait per request, then the bytes at the rate of one
/// stream, and all answers share one link of `link_rate` bytes per second (0: no rate).
#[derive(Clone, Copy)]
struct Speed {
    latency: Duration,
    stream_rate: u64,
    link_rate: u64,
}

/// A store that serves the files below a directory at a `Speed`, and logs each request as
/// (key, first byte, end), with the most requests it answered at once.
struct Store {
    speed: Speed,
    log: Mutex<Vec<(String, u64, u64)>>,
    active: AtomicUsize,
    peak: AtomicUsize,
    /// When the shared link is free again.
    link_free: Mutex<Instant>,
    /// The bytes and ETag of each file read so far.
    files: Mutex<HashMap<String, StoredFile>>,
}

impl Store {
    /// Forgets the requests so far.
    fn reset(&self) {
        self.log.lock().unwrap().clear();
        self.peak.store(0, Ordering::SeqCst);
    }

    /// The bytes and ETag of the file `key` below `root`, read once.
    fn file(&self, root: &Path, key: &str) -> Option<StoredFile> {
        let mut files = self.files.lock().unwrap();
        if let Some(file) = files.get(key) {
            return Some(Arc::clone(file));
        }
        let data = std::fs::read(root.join(key)).ok()?;
        let etag = etag_of(&data);
        let file = Arc::new((data, etag));
        files.insert(key.to_string(), Arc::clone(&file));
        Some(file)
    }

    /// Waits as long as an answer of `bytes` bytes takes at the store's speed.
    fn wait(&self, bytes: u64) {
        let Speed {
            latency,
            stream_rate,
            link_rate,
        } = self.speed;
        let time = |rate: u64| match rate {
            0 => Duration::ZERO,
            rate => Duration::from_secs_f64(bytes as f64 / rate as f64),
        };
        let now = Instant::now();
        let link_done = {
            let mut free = self.link_free.lock().unwrap();
            *free = (*free).max(now) + time(link_rate);
            *free
        };
        let done = link_done.max(now + latency + time(stream_rate));
        std::thread::sleep(done.saturating_duration_since(Instant::now()));
    }
}

fn serve_slow(root: &Path) -> (crate::test_support::Server, Arc<Store>) {
    let speed = Speed {
        latency: DELAY,
        stream_rate: 0,
        link_rate: 0,
    };
    serve_at(root, speed)
}

fn serve_at(root: &Path, speed: Speed) -> (crate::test_support::Server, Arc<Store>) {
    let store = Arc::new(Store {
        speed,
        log: Mutex::default(),
        active: AtomicUsize::new(0),
        peak: AtomicUsize::new(0),
        link_free: Mutex::new(Instant::now()),
        files: Mutex::default(),
    });
    let (root, seen) = (root.to_path_buf(), Arc::clone(&store));
    let server = serve(move |_, request| {
        let now = seen.active.fetch_add(1, Ordering::SeqCst) + 1;
        seen.peak.fetch_max(now, Ordering::SeqCst);
        let key = request.path.strip_prefix("/bucket/").unwrap_or_default();
        let reply = match seen.file(&root, key) {
            Some(file) => {
                let (data, etag) = (&file.0, &file.1);
                let (start, last) = request.range().unwrap_or((0, data.len().saturating_sub(1)));
                seen.wait((last + 1 - start) as u64);
                let range = (key.to_string(), start as u64, last as u64 + 1);
                seen.log.lock().unwrap().push(range);
                Reply::object_tagged(data, request, etag.clone())
            }
            None => {
                seen.wait(0);
                Reply::status(404)
            }
        };
        seen.active.fetch_sub(1, Ordering::SeqCst);
        reply
    });
    (server, store)
}

/// `shards` shards of 40 entries of three contigs of 20 to 100 kb, for a query of `length` bases. The
/// query lies with 1% changes in entries 0 and 1 of each shard, a long one cut into a piece per
/// contig, as a plasmid in a metagenome; stretches of 60 to 400 of its bases lie in most other
/// entries, so they become candidates with few seed hits, as most candidates of a large index
/// are.
fn build_shards(directory: &Path, length: usize, shards: usize) -> Vec<u8> {
    build_entries(directory, length, shards, ENTRIES, 20_000..100_000)
}

/// The same with `per_shard` entries per shard and contigs of `contig` bases.
fn build_entries(
    directory: &Path,
    length: usize,
    shards: usize,
    per_shard: usize,
    contig: std::ops::Range<usize>,
) -> Vec<u8> {
    let mut random = rng(0x53_ead);
    let query = random_bases(&mut random, length);
    for shard in 0..shards {
        let mut entries = Vec::new();
        // A query of 100 kb or more lies in pieces of 10 kb on as many contigs.
        let pieces = if length > 10_000 {
            (length / 10_000).max(3)
        } else {
            1
        };
        for entry in 0..per_shard {
            let count = if entry < 2 { pieces.max(3) } else { 3 };
            let mut contigs: Vec<Vec<u8>> = (0..count)
                .map(|_| {
                    let length = random.random_range(contig.clone());
                    random_bases(&mut random, length)
                })
                .collect();
            let planted = match entry {
                0 | 1 => {
                    let copy = diverged(&mut random, &query, 0.99);
                    copy.chunks(length.div_ceil(pieces))
                        .map(<[u8]>::to_vec)
                        .collect()
                }
                _ if entry % 8 == 7 => Vec::new(),
                _ => {
                    let piece = random.random_range(60..400);
                    let start = random.random_range(0..length - piece);
                    vec![query[start..start + piece].to_vec()]
                }
            };
            for (at, piece) in planted.into_iter().enumerate() {
                let count = contigs.len();
                let contig = &mut contigs[(entry + at) % count];
                let at = random.random_range(0..contig.len());
                contig.splice(at..at, piece);
            }
            entries.push(contigs);
        }
        let inputs = directory.join(format!("input{shard}"));
        std::fs::create_dir_all(&inputs).unwrap();
        let inputs = write_entries(&inputs, &entries);
        let output = directory.join(format!("shard{shard}.jam"));
        build_shard(&inputs, &output, &build_options(directory, 2)).unwrap();
    }
    query
}

fn config(threads: usize) -> SearchConfig {
    let mut config = SearchConfig {
        threads,
        ..SearchConfig::default()
    };
    config.rule.min_identity = 0.95;
    config
}

/// The summary of a search without its times, and the events of each entry in order.
fn search_shard(
    shard: &Shard,
    query: &[u8],
    threads: usize,
) -> (String, BTreeMap<u32, Vec<EntryEvent>>) {
    let (summary, events) = search_events(shard, query, false, &config(threads), false);
    (without_times(summary), events)
}

/// The results of searching every shard in turn, as one text to compare.
fn search_all(shards: &[Shard], query: &[u8], threads: usize) -> String {
    search_at_once(shards, query, threads, 1)
}

/// The same, with `at_once` shards searched at the same time, as `jam search` does on S3.
fn search_at_once(shards: &[Shard], query: &[u8], threads: usize, at_once: usize) -> String {
    let mut results = Vec::new();
    let run = |shard: usize| search_shard(&shards[shard], query, threads);
    let write = |_, result: std::thread::Result<_>| {
        results.push(result.unwrap());
        Ok::<_, ()>(())
    };
    super::in_order(shards.len(), at_once, run, write).unwrap();
    format!("{results:?}")
}

/// The part of a shard that a request reads; `local` are the shards opened locally.
fn part_of(local: &[Shard], key: &str, start: u64, end: u64) -> &'static str {
    if end - start == 1 {
        return "check";
    }
    let number: usize = key
        .trim_start_matches("shard")
        .split('.')
        .next()
        .unwrap()
        .parse()
        .unwrap();
    let manifest = local[number].manifest();
    if key.ends_with(".jam") {
        let locators = manifest.locator_part.clone().unwrap_or_default();
        return match start {
            0 if end <= crate::index::SEED_HEADER_BYTES as u64 => "seeds header",
            _ if start < manifest.sketch_part.end => "sketch",
            _ if start < locators.end => "locators",
            _ => "manifest",
        };
    }
    let prefix = manifest
        .sequence_files
        .iter()
        .find(|f| f.path == key)
        .unwrap()
        .meta_bytes;
    if start < prefix {
        return if end <= prefix {
            "packed header"
        } else {
            "packed header and bases"
        };
    }
    let sequence = (manifest.entries.iter()).find(|entry| {
        entry
            .sequence
            .as_ref()
            .is_some_and(|s| s.range().contains(&start))
    });
    let Some(entry) = sequence else {
        return "packed gap";
    };
    let sequence = entry.sequence.as_ref().unwrap();
    let offset = sequence.offset;
    let names_at = offset + crate::index::PackedSequence::frame_bytes(entry.bases);
    match (start < names_at, end > names_at) {
        (true, false) => "packed bases",
        (false, _) => "packed names",
        (true, true) => "packed bases and names",
    }
}

/// Requests by part, and the most at once.
fn counts(local: &[Shard], store: &Store) -> (BTreeMap<&'static str, usize>, usize) {
    let mut counts = BTreeMap::new();
    for (key, start, end) in store.log.lock().unwrap().iter() {
        *counts.entry(part_of(local, key, *start, *end)).or_default() += 1;
    }
    (counts, store.peak.load(Ordering::SeqCst))
}

/// Opens the shards on the store, through a new empty block cache, with the pins in `pins`.
fn open_s3(config: &S3Config, pins: Option<&Path>, shards: usize) -> Vec<Shard> {
    let cache = CacheConfig {
        read_ahead: S3Limits::default().max_in_flight,
        ..CacheConfig::new(64 << 20, 64 << 10)
    };
    let options = ShardOptions {
        cache: Some(BlockCache::open(&cache, runtime()).unwrap()),
        pins: pins.map(Path::to_path_buf),
        ..ShardOptions::default()
    };
    // Shards open at the same time, as `jam search` opens them.
    (0..shards)
        .into_par_iter()
        .map(|shard| {
            let location = Location::s3(&format!("s3://bucket/shard{shard}.jam"), config).unwrap();
            Shard::open_with(&location, &options).unwrap()
        })
        .collect()
}

/// Warms `cache` with `parts` of every shard, in RAM up to `memory` bytes, else on disk.
fn warm_all(config: &S3Config, cache: &Path, parts: &[Part], memory: u64, shards: usize) {
    for shard in 0..shards {
        let location = Location::s3(&format!("s3://bucket/shard{shard}.jam"), config).unwrap();
        let head = location.head().unwrap();
        let plan = Plan::choose(&head, memory, 1 << 30, parts).unwrap();
        // A budget of RAM is room for all parts, so the searches read the pins from RAM.
        assert!(memory == 0 || plan.pins.iter().all(|pin| pin.place == Place::Ram));
        warm(&location, &head, &plan, cache).unwrap();
    }
}

#[test]
fn refill_requests_merge() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    let query = random_bases(&mut rng(672), 256);
    let entries = vec![vec![query.clone()]; 2048];
    let inputs = write_entries(root, &entries);
    build_shard(&inputs, &root.join("shard0.jam"), &build_options(root, 2)).unwrap();
    let (server, store) = serve_slow(root);
    let remote = S3Config::new(
        "local",
        Some(&server.address),
        true,
        S3Limits::default(),
        runtime(),
    )
    .unwrap()
    .unsigned();
    let location = Location::s3("s3://bucket/shard0.jam", &remote).unwrap();
    // After the initial window, coverage order interleaves 32 groups of eight adjacent
    // entries. Consecutive groups lie farther apart than the request join gap.
    let order: Vec<u32> = (0..512)
        .chain((0..8).flat_map(|lane| (0..32).map(move |group| 512 + group * 48 + lane)))
        .collect();
    let requests = |cost| {
        let config = CacheConfig {
            read_ahead: 8,
            ..CacheConfig::new(64 << 20, 64 << 10)
        };
        let cache = BlockCache::open(&config, runtime()).unwrap();
        let options = ShardOptions {
            cache: Some(cache.clone()),
            ..ShardOptions::default()
        };
        let shard = Shard::open_with(&location, &options).unwrap();
        let file = &shard.manifest().sequence_files[0].path;
        store.reset();
        let mut bases = Vec::new();
        for (taken, &entry) in order.iter().enumerate() {
            if let Some(indices) =
                prefetch_batch(taken, order.len(), cost, super::driver::ENTRIES_AHEAD)
            {
                shard.hint_entries(
                    indices.map(|at| (order[at], std::iter::once(0..256))),
                    false,
                );
            }
            shard
                .packed(entry)
                .unwrap()
                .read_bases(0..256, &mut bases)
                .unwrap();
            assert!(bases == query);
        }
        cache.close().unwrap();
        let log = store.log.lock().unwrap();
        log.iter().filter(|(key, _, _)| key == file).count()
    };
    // The local refill size retains the original schedule on the same cold S3 store.
    let original = requests(ReadCost::Local);
    let merged = requests(ReadCost::Request);
    eprintln!("cold sequence requests before {original}, after {merged}");
    assert!(merged * 2 < original, "{merged} vs {original}");
}

#[test]
fn refill_preserves_limits() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    let mut random = rng(991);
    let query = random_bases(&mut random, 512);
    let entries: Vec<_> = (0..544)
        .map(|_| vec![diverged(&mut random, &query, 0.99)])
        .collect();
    let inputs = write_entries(root, &entries);
    let file = root.join("shard0.jam");
    build_shard(&inputs, &file, &build_options(root, 2)).unwrap();
    let local = Shard::open(&file).unwrap();
    let (server, _) = serve_slow(root);
    let remote = S3Config::new(
        "local",
        Some(&server.address),
        true,
        S3Limits::default(),
        runtime(),
    )
    .unwrap()
    .unsigned();
    let shards = open_s3(&remote, None, 1);
    let mut settings = config(1);
    settings.frequent_seed_entries = Some(entries.len() as u64);
    for limited in [false, true] {
        if limited {
            settings.align.max_fragment_bytes = 1;
            settings.align.memory_budget = settings.align.footprint(1) + 64;
        }
        let run = |shard: &Shard| {
            let mut searcher = super::Searcher::new(shard).unwrap();
            if shard.is_remote() {
                searcher = searcher.with_locate_slice(513);
            }
            let (sender, receiver) = std::sync::mpsc::sync_channel(4 * entries.len());
            let summary = searcher
                .search(
                    &query,
                    false,
                    &settings,
                    crate::test_support::no_stop(),
                    &sender,
                )
                .unwrap();
            drop(sender);
            assert!(summary.sketch.possible_entries > 512);
            if limited {
                assert!(summary.align.limited_entries > 0);
            } else {
                assert!(summary.align.confirmed_entries > 512);
            }
            (
                without_times(summary),
                receiver.into_iter().collect::<Vec<_>>(),
            )
        };
        assert!(run(&local) == run(&shards[0]), "limited {limited}");
    }
}

/// Locate reads the metadata prefix, including the names, without fetching base frames.
#[test]
fn locate_skips_bases() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path();
    let entry = random_bases(&mut rng(201), 4 * 16_368);
    let query = entry[..QUERY_LENGTH].to_vec();
    let inputs = write_entries(root, &[vec![entry]]);
    build_shard(&inputs, &root.join("shard0.jam"), &build_options(root, 2)).unwrap();
    let (server, store) = serve_slow(directory.path());
    let s3 = S3Config::new(
        "local",
        Some(&server.address),
        true,
        S3Limits::default(),
        runtime(),
    )
    .unwrap()
    .unsigned();
    let location = Location::s3("s3://bucket/shard0.jam", &s3).unwrap();
    let cache = CacheConfig {
        read_ahead: 8,
        ..CacheConfig::new(64 << 20, 64 << 10)
    };
    let cache = BlockCache::open(&cache, runtime()).unwrap();
    let options = ShardOptions {
        cache: Some(cache.clone()),
        ..ShardOptions::default()
    };
    let shard = Shard::open_with(&location, &options).unwrap();
    let config = SearchConfig {
        last_stage: super::SearchStage::Locate,
        ..config(2)
    };
    let (summary, _) = search_events(&shard, &query, false, &config, false);
    cache.close().unwrap();
    assert!(summary.locate.alignment_windows > 0);
    assert_eq!(
        (
            summary.locate.unverified_entries,
            summary.locate.verified_bins
        ),
        (0, 0)
    );
    let (requests, _) = counts(std::slice::from_ref(&shard), &store);
    assert!(requests.contains_key("packed header"));
    assert!(!requests.contains_key("packed names"));
    assert!(
        requests
            .keys()
            .all(|part| !part.contains("bases") && !part.contains("more")),
        "{requests:?}"
    );
    let pins = root.join("pins");
    for memory in [0, 1 << 30] {
        warm_all(&s3, &pins, &[Part::Headers], memory, 1);
        let pinned = open_s3(&s3, Some(&pins), 1);
        store.reset();
        let packed = pinned[0].packed(0).unwrap();
        assert_eq!(packed.contig_name(0).unwrap(), b"entry0_contig0");
        assert!(store.log.lock().unwrap().iter().all(|(_, a, b)| b - a == 1));
    }
}

#[test]
fn queued_names_match() {
    let directory = tempfile::tempdir().unwrap();
    let query = build_shards(directory.path(), QUERY_LENGTH, 1);
    let local = Shard::open(&directory.path().join("shard0.jam")).unwrap();
    let (server, _) = serve_slow(directory.path());
    let config = S3Config::new(
        "local",
        Some(&server.address),
        true,
        S3Limits::default(),
        runtime(),
    )
    .unwrap()
    .unsigned();
    let remote = open_s3(&config, None, 1);
    let events =
        |shard: &Shard| {
            let searcher = super::Searcher::new(shard).unwrap().with_locate_slice(5);
            let (sender, receiver) = std::sync::mpsc::sync_channel(4 * ENTRIES);
            let summary = searcher
                .search(
                    &query,
                    false,
                    &self::config(1),
                    crate::test_support::no_stop(),
                    &sender,
                )
                .unwrap();
            drop(sender);
            let events: Vec<_> = receiver.into_iter().collect();
            assert!(events.iter().any(
                |e| matches!(e, EntryEvent::Confirmed { contigs, .. } if !contigs.is_empty())
            ));
            (without_times(summary), events)
        };
    assert!(events(&local) == events(&remote[0]));
}

/// A search of two shards on the store gives the results of a local search, from an empty block
/// cache and with pinned parts. Prints the requests by part for each way.
#[test]
fn store_search_same() {
    store_search(QUERY_LENGTH);
}

/// The same for a query as long as a plasmid.
#[test]
fn store_plasmid_same() {
    store_search(30_000);
}

fn store_search(length: usize) {
    let directory = tempfile::tempdir().unwrap();
    let query = build_shards(directory.path(), length, SHARDS);
    let local: Vec<Shard> = (0..SHARDS)
        .map(|shard| Shard::open(&directory.path().join(format!("shard{shard}.jam"))).unwrap())
        .collect();
    let expected = search_all(&local, &query, 2);
    for shard in &local {
        let (summary, _) = search_shard(shard, &query, 2);
        let align = summary.split("align: ").nth(1).unwrap_or_default();
        eprintln!("{length} bases: align {}", &align[..align.len().min(400)]);
    }
    let (server, store) = serve_slow(directory.path());
    let s3 = S3Config::new(
        "local",
        Some(&server.address),
        true,
        S3Limits::default(),
        runtime(),
    );
    let s3 = s3.unwrap().unsigned();
    let cold = |pins: Option<&Path>, name: &str| {
        store.reset();
        let shards = open_s3(&s3, pins, SHARDS);
        let (opened, _) = counts(&local, &store);
        store.reset();
        assert_eq!(search_all(&shards, &query, 2), expected, "{name}");
        let (searched, peak) = counts(&local, &store);
        eprintln!("{name}: open {opened:?}; search {searched:?}, at most {peak} at once");
        // A second search of the open shards, warm, gives the same results.
        assert_eq!(search_all(&shards, &query, 2), expected, "{name}, warm");
        // A coalesced shard can need fewer requests in total than the concurrency target.
        let packed = searched
            .iter()
            .filter(|(part, _)| part.starts_with("packed"));
        let few = packed.map(|(_, count)| count).sum::<usize>() <= 8 * SHARDS;
        assert!(few || peak > 8 || length > 10_000, "{name}: {peak}");
        searched
    };
    let searched = cold(None, "cold");
    assert!(searched.keys().any(|part| part.contains("bases")));
    let cache = directory.path().join("cache");
    let in_ram = directory.path().join("cache-ram");
    warm_all(
        &s3,
        &in_ram,
        &[Part::Sketch, Part::Locators],
        1 << 30,
        SHARDS,
    );
    cold(Some(&in_ram), "sketch and locators pinned in RAM");
    warm_all(&s3, &cache, &[Part::Sketch, Part::Locators], 0, SHARDS);
    let searched = cold(Some(&cache), "sketch and locators pinned");
    // The seeds file is read from the pins alone.
    for part in ["seeds header", "sketch", "locators", "manifest"] {
        assert!(!searched.contains_key(part), "{part}: {searched:?}");
    }
    let parts = [Part::Sketch, Part::Locators, Part::Headers];
    warm_all(&s3, &cache, &parts, 0, SHARDS);
    let searched = cold(Some(&cache), "sketch, locators and headers pinned");
    assert!(
        !searched.keys().any(|part| part.contains("header")),
        "{searched:?}"
    );
}

/// Two shards on the store with the latency of S3, for a query of 400 kb that lies in 40 pieces
/// on 40 contigs of two entries per shard, so these entries have about 400 seed bins each: the
/// results equal a local search, and the requests and the most at once are printed.
#[test]
#[ignore]
fn many_bins_timed() {
    timed_search(400_000, SHARDS);
}

/// Ten shards on a store with the latency of S3 (50 ms per request) and a bandwidth, searched
/// with 8 threads, cold and with sketch, locators and headers pinned: the results equal a local
/// search, and the requests, bytes, the most at once and the wall time are printed. Run it with
/// `--ignored` for the numbers.
#[test]
#[ignore]
fn ten_shards_timed() {
    for length in [QUERY_LENGTH, 30_000] {
        timed_search(length, 10);
    }
}

fn timed_search(length: usize, shards: usize) {
    let directory = tempfile::tempdir().unwrap();
    let query = build_shards(directory.path(), length, shards);
    let local: Vec<Shard> = (0..shards)
        .map(|shard| Shard::open(&directory.path().join(format!("shard{shard}.jam"))).unwrap())
        .collect();
    let expected = search_all(&local, &query, 8);
    let speed = Speed {
        latency: Duration::from_millis(50),
        stream_rate: 100 << 20,
        link_rate: 1 << 30,
    };
    let (server, store) = serve_at(directory.path(), speed);
    let s3 = S3Config::new(
        "local",
        Some(&server.address),
        true,
        S3Limits::default(),
        runtime(),
    );
    let s3 = s3.unwrap().unsigned();
    let run = |pins: Option<&Path>, name: &str, at_once: usize| {
        store.reset();
        let opened = Instant::now();
        let shards = open_s3(&s3, pins, shards);
        let (open_requests, open_seconds) = (store.log.lock().unwrap().len(), opened.elapsed());
        store.reset();
        let start = Instant::now();
        let found = search_at_once(&shards, &query, 8, at_once);
        assert_eq!(found, expected, "{name}");
        let seconds = start.elapsed().as_secs_f64();
        let (parts, peak) = counts(&local, &store);
        let log = store.log.lock().unwrap();
        let bytes: u64 = log.iter().map(|(_, start, end)| end - start).sum();
        eprintln!(
            "{length} bases, {name}, {at_once} at once: open {open_requests} requests in {:.2} s; search {} \
             requests, {bytes} bytes, at most {peak} at once, {seconds:.2} s; {parts:?}",
            open_seconds.as_secs_f64(),
            log.len()
        );
    };
    let cache = directory.path().join("cache");
    let parts = [Part::Sketch, Part::Locators, Part::Headers];
    warm_all(&s3, &cache, &parts, 1 << 30, shards);
    let mut counts = vec![1, 4.min(shards), shards];
    counts.dedup();
    for at_once in counts {
        run(None, "cold", at_once);
        run(Some(&cache), "warm", at_once);
    }
}

/// Ten shards of 1,000 entries on a store with 50 ms per request, searched with 8 and 48 threads,
/// one shard and four at a time, cold and with sketch, locators and headers pinned: the results
/// equal a local search, and the wall time and the share of busy threads (CPU seconds of the
/// process per second and thread) are printed. Run it with `--ignored` for the numbers.
#[test]
#[ignore]
fn many_candidates_timed() {
    let (shards, length) = (10, QUERY_LENGTH);
    let directory = tempfile::tempdir().unwrap();
    let query = build_entries(directory.path(), length, shards, 1_000, 2_000..8_000);
    let local: Vec<Shard> = (0..shards)
        .map(|shard| Shard::open(&directory.path().join(format!("shard{shard}.jam"))).unwrap())
        .collect();
    let expected = search_all(&local, &query, 8);
    let speed = Speed {
        latency: Duration::from_millis(50),
        stream_rate: 100 << 20,
        link_rate: 1 << 30,
    };
    let (server, store) = serve_at(directory.path(), speed);
    let s3 = S3Config::new(
        "local",
        Some(&server.address),
        true,
        S3Limits::default(),
        runtime(),
    );
    let s3 = s3.unwrap().unsigned();
    let cache = directory.path().join("cache");
    let parts = [Part::Sketch, Part::Locators, Part::Headers];
    warm_all(&s3, &cache, &parts, 1 << 30, shards);
    for (pins, name) in [(None, "cold"), (Some(cache.as_path()), "warm")] {
        for threads in [8, 48] {
            for at_once in [1, 4] {
                let opened = open_s3(&s3, pins, shards);
                store.reset();
                let start = super::times::PartStart::now();
                let found = search_at_once(&opened, &query, threads, at_once);
                let time = start.finish();
                assert_eq!(found, expected, "{name}");
                let busy = time.cpu_seconds / (time.wall_seconds * (threads * at_once) as f64);
                eprintln!(
                    "{name}, {threads} threads, {at_once} at once: {:.2} s, {:.1} CPU s, busy \
                     {:.0}%, {} requests, at most {} at once",
                    time.wall_seconds,
                    time.cpu_seconds,
                    100.0 * busy,
                    store.log.lock().unwrap().len(),
                    store.peak.load(Ordering::SeqCst)
                );
            }
        }
    }
}
