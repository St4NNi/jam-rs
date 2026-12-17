//! Tests of the block cache: exact bytes, merged runs, bounded batches, read-ahead, disk level.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::*;
use crate::storage::{PinnedPages, PinnedSource, SliceSource};
use crate::test_support::{random_bytes, rng, runtime};
use rand::RngExt;
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};
use std::time::Duration;

/// The digests the test sources are cached under.
const DIGEST: &str = "1111111111111111111111111111111111111111111111111111111111111111";
const OTHER: &str = "2222222222222222222222222222222222222222222222222222222222222222";

fn cache(ram_bytes: u64, block_bytes: u64) -> Arc<BlockCache> {
    BlockCache::open(&CacheConfig::new(ram_bytes, block_bytes), runtime()).unwrap()
}

/// Bytes in memory that count their reads, remember the largest one and the most at once, and
/// take `delay` per read.
struct Watched {
    data: Vec<u8>,
    reads: Arc<AtomicUsize>,
    largest: Arc<AtomicUsize>,
    delay: Duration,
    active: AtomicUsize,
    peak: Arc<AtomicUsize>,
    cost: ReadCost,
}

impl Watched {
    fn new(data: Vec<u8>) -> Self {
        Self {
            data,
            reads: Arc::default(),
            largest: Arc::default(),
            delay: Duration::ZERO,
            active: AtomicUsize::new(0),
            peak: Arc::default(),
            cost: ReadCost::Local,
        }
    }
}

impl ReadAt for Watched {
    fn size(&self) -> u64 {
        self.data.len() as u64
    }

    fn read_exact_at(&self, at: u64, out: &mut [u8]) -> io::Result<()> {
        self.reads.fetch_add(1, Ordering::SeqCst);
        self.largest.fetch_max(out.len(), Ordering::SeqCst);
        let now = self.active.fetch_add(1, Ordering::SeqCst) + 1;
        self.peak.fetch_max(now, Ordering::SeqCst);
        std::thread::sleep(self.delay);
        self.active.fetch_sub(1, Ordering::SeqCst);
        self.data.read_exact_at(at, out)
    }

    fn read_cost(&self) -> ReadCost {
        self.cost
    }
}

/// A source whose bytes and version a test replaces.
struct Replaced {
    data: Mutex<Vec<u8>>,
    version: AtomicU64,
}

impl ReadAt for Replaced {
    fn size(&self) -> u64 {
        lock(&self.data).len() as u64
    }

    fn read_exact_at(&self, at: u64, out: &mut [u8]) -> io::Result<()> {
        lock(&self.data).read_exact_at(at, out)
    }

    fn version(&self) -> io::Result<u64> {
        Ok(self.version.load(Ordering::SeqCst))
    }
}

/// Blocks of an old version are not served for a new one, and `forget` drops them.
#[test]
fn versions_stay_apart() {
    let old = random_bytes(&mut rng(3), 20_000);
    let new = random_bytes(&mut rng(4), 20_000);
    let source = Arc::new(Replaced {
        data: Mutex::new(old.clone()),
        version: AtomicU64::new(1),
    });
    let cache = cache(1 << 20, 4096);
    let cached = cache.wrap(source.clone(), DIGEST, None).unwrap();
    let mut out = vec![0; 20_000];
    cached.read_exact_at(0, &mut out).unwrap();
    assert_eq!(out, old);
    *lock(&source.data) = new.clone();
    source.version.store(2, Ordering::SeqCst);
    cached.read_exact_at(0, &mut out).unwrap();
    assert_eq!(out, new);
    // Back at version 1 the old blocks are still there, until they are forgotten.
    source.version.store(1, Ordering::SeqCst);
    cached.read_exact_at(0, &mut out).unwrap();
    assert_eq!(out, old);
    cache.forget(DIGEST, None, 20_000, 1);
    cached.read_exact_at(0, &mut out).unwrap();
    assert_eq!(out, new);
}

#[test]
fn batches_stay_bounded() {
    let data = random_bytes(&mut rng(7), 2 << 20);
    let source = Watched::new(data.clone());
    let largest = Arc::clone(&source.largest);
    let cached = cache(4096, 4096)
        .wrap(Arc::new(source), DIGEST, None)
        .unwrap();
    let mut out = vec![0; data.len()];
    cached.read_exact_at(0, &mut out).unwrap();
    assert_eq!(out, data);
    assert!(largest.load(Ordering::SeqCst) as u64 <= ReadCost::Local.part_bytes());
}

/// Bytes that cost much per read, as on S3.
struct Costly(Vec<u8>);

impl ReadAt for Costly {
    fn size(&self) -> u64 {
        self.0.size()
    }

    fn read_exact_at(&self, at: u64, out: &mut [u8]) -> io::Result<()> {
        self.0.read_exact_at(at, out)
    }

    fn read_cost(&self) -> ReadCost {
        ReadCost::Request
    }
}

/// The cache, a slice and pinned pages tell the read cost of their source, so close ranges are
/// joined as wide as it asks; a pinned range costs what its local copy costs.
#[test]
fn read_cost_forwarded() {
    let source = Arc::new(Costly(vec![0; 10_000]));
    let cached: Arc<dyn ReadAt> =
        Arc::new(cache(1 << 20, 4096).wrap(source, DIGEST, None).unwrap());
    assert_eq!(cached.read_cost(), ReadCost::Request);
    let slice = SliceSource::new(Arc::clone(&cached), 0..100).unwrap();
    assert_eq!(slice.read_cost(), ReadCost::Request);
    let local: Arc<dyn ReadAt> = Arc::new(vec![0u8; 100]);
    let range = PinnedSource::new(Arc::clone(&local), 0..100, Arc::clone(&cached));
    assert_eq!(range.read_cost(), ReadCost::Local);
    let pages = PinnedPages::new(local, vec![0], 100, cached);
    assert_eq!(pages.read_cost(), ReadCost::Request);
}

#[test]
fn reads_match_source() {
    let data = random_bytes(&mut rng(1), 100_000);
    let cache = cache(1 << 20, 4096);
    let source = Watched::new(data.clone());
    let reads = Arc::clone(&source.reads);
    let cached = cache.wrap(Arc::new(source), DIGEST, None).unwrap();
    let mut buffer = vec![0; 9000];
    cached.read_exact_at(5000, &mut buffer).unwrap();
    assert_eq!(buffer, data[5000..14_000]);
    // Blocks 1, 2 and 3 were missing: one request.
    assert_eq!(reads.load(Ordering::SeqCst), 1);
    cached.read_exact_at(4096, &mut buffer[..100]).unwrap();
    assert_eq!(buffer[..100], data[4096..4196]);
    assert_eq!(reads.load(Ordering::SeqCst), 1);
    let mut draws = rng(7);
    for _ in 0..300 {
        let start = draws.random_range(0..100_000);
        let length = draws.random_range(0..10_000usize).min(100_000 - start);
        let mut out = vec![0; length];
        cached.read_exact_at(start as u64, &mut out).unwrap();
        assert_eq!(out, data[start..start + length]);
    }
    assert!(cached.read_exact_at(99_999, &mut [0; 2]).is_err());
    assert_eq!(cached.size(), 100_000);
    let other_data = random_bytes(&mut rng(2), 100_000);
    let other = cache
        .wrap(Arc::new(other_data.clone()), OTHER, None)
        .unwrap();
    let mut out = vec![0; 10];
    other.read_exact_at(0, &mut out).unwrap();
    assert_eq!(out, other_data[..10]);
}

#[test]
fn joined_request_ranges() {
    let data = random_bytes(&mut rng(234), 1 << 20);
    let mut source = Watched::new(data.clone());
    source.cost = ReadCost::Request;
    let reads = source.reads.clone();
    let config = CacheConfig {
        read_ahead: 8,
        ..CacheConfig::new(32 << 20, 64 << 10)
    };
    let cache = BlockCache::open(&config, runtime()).unwrap();
    let cached = cache.wrap(Arc::new(source), DIGEST, None).unwrap();
    let mut large = vec![0; 512 << 10];
    let mut overlap = [0; 10];
    let mut last = [0; 17];
    let at = large.len() as u64 + (256 << 10);
    for _ in 0..2 {
        cached
            .read_ranges_at(&mut [(at, &mut last), (8, &mut overlap), (0, &mut large)])
            .unwrap();
        assert_eq!(reads.load(Ordering::SeqCst), 1);
        assert!(large == data[..large.len()]);
        assert_eq!(overlap, data[8..18]);
        assert_eq!(last, data[at as usize..at as usize + 17]);
    }
    cached.read_exact_at(0, &mut large).unwrap();
    assert_eq!(reads.load(Ordering::SeqCst), 1);
}

#[test]
fn repeated_read_hits() {
    let source = Watched::new(random_bytes(&mut rng(3), 50_000));
    let reads = Arc::clone(&source.reads);
    let cached = cache(1 << 20, 4096)
        .wrap(Arc::new(source), DIGEST, None)
        .unwrap();
    let mut out = vec![0; 3000];
    for _ in 0..2 {
        cached.read_exact_at(20_000, &mut out).unwrap();
        cached.read_exact_at(40_000, &mut out[..100]).unwrap();
    }
    assert_eq!(reads.load(Ordering::SeqCst), 2);
}

/// Waits until `count` reaches `wanted`, for at most ten seconds.
fn wait_until(count: &AtomicUsize, wanted: usize) {
    let started = std::time::Instant::now();
    while count.load(Ordering::SeqCst) < wanted && started.elapsed() < Duration::from_secs(10) {
        std::thread::sleep(Duration::from_millis(1));
    }
}

#[test]
fn sparse_hints_coalesce() {
    let config = CacheConfig {
        read_ahead: 2,
        ..CacheConfig::new(8 << 20, 4096)
    };
    let cache = BlockCache::open_reserved(&config, runtime(), 24 * 4096).unwrap();
    assert_eq!(cache.hint_room.0.available_permits(), 21 * 4096);
    let source = Arc::new(Watched {
        cost: ReadCost::Request,
        ..Watched::new(random_bytes(&mut rng(49), 24 * 4096))
    });
    let cached = cache.wrap(source.clone(), DIGEST, None).unwrap();
    cached.read_exact_at(10 * 4096, &mut [0]).unwrap();
    let keep = [
        5 * 4096..5 * 4096 + 8,
        10 * 4096..11 * 4096,
        20 * 4096..21 * 4096,
    ];
    for _ in 0..2 {
        cached.will_need_kept(0, cached.size(), &keep);
        cache.wait_workers();
        assert_eq!(source.reads.load(Ordering::SeqCst), 2);
        assert_eq!(source.largest.load(Ordering::SeqCst), 16 * 4096);
        for number in 0..24 {
            let key = cached.file.block(number);
            assert_eq!(
                cache.blocks.memory().contains(&key),
                [5, 10, 20].contains(&number)
            );
        }
    }
    let (mut first, mut last) = ([0; 8], [0; 8]);
    cached
        .read_ranges_at(&mut [(4096, &mut first), (3 * 4096, &mut last)])
        .unwrap();
    assert_eq!(source.reads.load(Ordering::SeqCst), 3);
    assert_eq!(&first, &source.data[4096..4104]);
    assert_eq!(&last, &source.data[12288..12296]);
    assert!(!cache.blocks.memory().contains(&cached.file.block(2)));

    crate::storage::will_need_ranges(&cached, &mut [(0, 8), (23 * 4096, cached.size())]);
    cache.wait_workers();
    assert_eq!(source.reads.load(Ordering::SeqCst), 5);
    assert_eq!(source.largest.load(Ordering::SeqCst), 20 * 4096);
    for number in 0..24 {
        assert!(cache.blocks.memory().contains(&cached.file.block(number)));
    }
}

/// Behind a local head pin and an object check, kept hints of S3 ranges fetch 4 KiB ranges
/// 96 KiB apart with one request but cache only their two blocks, and split at 192 KiB.
#[test]
fn pinned_kept_hints() {
    let config = CacheConfig {
        read_ahead: 2,
        ..CacheConfig::new(8 << 20, 4096)
    };
    let cache = BlockCache::open(&config, runtime()).unwrap();
    let source = Arc::new(Watched {
        cost: ReadCost::Request,
        ..Watched::new(random_bytes(&mut rng(50), 2 << 20))
    });
    let cached = Arc::new(cache.wrap(source.clone(), DIGEST, None).unwrap());
    let kib = 1 << 10;
    let head = Arc::new(source.data[..64 * kib].to_vec());
    let pinned = PinnedSource::new(head, 0..64 * kib as u64, cached.clone());
    let s3 = crate::storage::S3Config::new(
        "test",
        None,
        true,
        crate::storage::S3Limits::default(),
        runtime(),
    )
    .unwrap()
    .unsigned();
    let object = crate::storage::S3Object::open(&s3, "s3://bucket/key", 2 << 20).unwrap();
    let file = crate::storage::Checked::new(Arc::new(pinned), Arc::new(object));
    let at = 1 << 20;
    let kib = kib as u64;
    let mut ranges = [
        (0, 4 * kib),
        (at, at + 4 * kib),
        (at + 100 * kib, at + 104 * kib),
        (at + 296 * kib, at + 300 * kib),
    ];
    crate::storage::hint_kept_ranges(&file, &mut ranges);
    cache.wait_workers();
    assert_eq!(source.reads.load(Ordering::SeqCst), 2);
    assert_eq!(source.largest.load(Ordering::SeqCst), 104 << 10);
    let kept = [at, at + 100 * kib, at + 296 * kib].map(|offset| offset / 4096);
    for number in 0..(2 << 20) / 4096 {
        let key = cached.file.block(number);
        assert_eq!(cache.blocks.memory().contains(&key), kept.contains(&number));
    }
}

#[test]
fn read_ahead_fills() {
    let data = random_bytes(&mut rng(9), 1 << 20);
    let config = CacheConfig {
        read_ahead: 2,
        ..CacheConfig::new(1 << 20, 4096)
    };
    let source = Watched::new(data.clone());
    let reads = Arc::clone(&source.reads);
    let cache = BlockCache::open(&config, runtime()).unwrap();
    let cached = cache.wrap(Arc::new(source), DIGEST, None).unwrap();
    cached.will_need(100_000, 50_000);
    wait_until(&reads, 1);
    let mut out = vec![0; 50_000];
    cached.read_exact_at(100_000, &mut out).unwrap();
    assert_eq!(out, data[100_000..150_000]);
    assert_eq!(reads.load(Ordering::SeqCst), 1);
}

/// A long read, in pieces with the next pieces asked for or plain, has many fetches in flight
/// and returns the same bytes.
#[test]
fn long_read_ahead() {
    let data = random_bytes(&mut rng(11), 40 << 20);
    let config = CacheConfig {
        read_ahead: 64,
        ..CacheConfig::new(256 << 20, 64 << 10)
    };
    for ahead in [false, true] {
        let mut source = Watched::new(data.clone());
        source.delay = Duration::from_millis(2);
        let peak = Arc::clone(&source.peak);
        let cache = BlockCache::open(&config, runtime()).unwrap();
        let cached = cache.wrap(Arc::new(source), DIGEST, None).unwrap();
        let mut out = vec![0; data.len()];
        if ahead {
            crate::storage::read_exact_ahead(&cached, 0, &mut out).unwrap()
        } else {
            cached.read_exact_at(0, &mut out).unwrap()
        }
        assert!(out == data);
        // A plain read asks for its next parts too.
        let peak = peak.load(Ordering::SeqCst);
        assert!(peak > 4, "{ahead} {peak}");
    }
}

/// Read-ahead keeps full 1 MiB parts for long spans.
#[test]
fn parts_by_cost() {
    let data = random_bytes(&mut rng(12), 8 << 20);
    for (cost, read_ahead, reads) in [
        (ReadCost::Request, 0, 8),
        (ReadCost::Local, 0, 8),
        (ReadCost::Request, 64, 8),
    ] {
        let mut source = Watched::new(data.clone());
        (source.cost, source.delay) = (cost, Duration::from_millis(5));
        let (count, peak) = (Arc::clone(&source.reads), Arc::clone(&source.peak));
        let config = CacheConfig {
            read_ahead,
            ..CacheConfig::new(64 << 20, 64 << 10)
        };
        let cache = BlockCache::open(&config, runtime()).unwrap();
        let cached = cache.wrap(Arc::new(source), DIGEST, None).unwrap();
        let mut out = vec![0; data.len()];
        cached.read_exact_at(0, &mut out).unwrap();
        assert!(out == data);
        assert_eq!(count.load(Ordering::SeqCst), reads, "{cost:?} {read_ahead}");
        let peak = peak.load(Ordering::SeqCst);
        assert!(
            (read_ahead == 0) == (peak == 1),
            "{cost:?} {read_ahead} {peak}"
        );
    }
}

struct Stalled {
    started: Semaphore,
    release: Semaphore,
    reads: AtomicUsize,
}

impl ReadAt for Stalled {
    fn size(&self) -> u64 {
        1 << 30
    }

    fn read_exact_at(&self, _: u64, _: &mut [u8]) -> io::Result<()> {
        unreachable!()
    }

    fn read_bytes(
        &self,
        range: Range<u64>,
    ) -> futures_util::future::BoxFuture<'_, io::Result<tokio_util::bytes::Bytes>> {
        Box::pin(async move {
            self.reads.fetch_add(1, Ordering::SeqCst);
            self.started.add_permits(1);
            let _ = self.release.acquire().await;
            Ok(vec![0; (range.end - range.start) as usize].into())
        })
    }
}

fn stalled_cache(places: usize) -> (CachedSource, Arc<Stalled>) {
    let config = CacheConfig {
        read_ahead: places,
        ..CacheConfig::new(16 << 20, 256)
    };
    let cache = BlockCache::open(&config, runtime()).unwrap();
    let source = Arc::new(Stalled {
        started: Semaphore::new(0),
        release: Semaphore::new(0),
        reads: AtomicUsize::new(0),
    });
    let cached = cache.wrap(source.clone(), DIGEST, None).unwrap();
    for block in 0..places {
        cached.will_need(block as u64 * 256, 1);
    }
    runtime()
        .block_on(source.started.acquire_many(places as u32))
        .unwrap()
        .forget();
    (cached, source)
}

#[test]
fn cold_hint_returns() {
    use crate::storage::{S3Config, S3Limits, S3Object};
    use crate::test_support::{Reply, serve};
    let gate = Arc::new(std::sync::Barrier::new(2));
    let server = serve({
        let gate = Arc::clone(&gate);
        move |index, request| {
            if index == 0 {
                gate.wait();
            }
            Reply::object(&[7; 512], request)
        }
    });
    let config = S3Config::new(
        "test",
        Some(&server.address),
        true,
        S3Limits::default(),
        runtime(),
    )
    .unwrap()
    .unsigned();
    let object = S3Object::open(&config, "s3://bucket/key", 512).unwrap();
    let cache = BlockCache::open(
        &CacheConfig {
            read_ahead: 2,
            ..CacheConfig::new(1 << 20, 256)
        },
        runtime(),
    )
    .unwrap();
    let cached = cache.wrap(Arc::new(object), DIGEST, None).unwrap();
    cached.will_need(256, 1);
    gate.wait();
    cache.wait_workers();
    assert_eq!(server.requests.load(Ordering::SeqCst), 2);
    let mut out = [0];
    cached.read_exact_at(256, &mut out).unwrap();
    assert_eq!(out, [7]);
    assert_eq!(server.requests.load(Ordering::SeqCst), 2);
}

#[test]
fn foreground_overtakes_hint() {
    let (cached, stalled) = stalled_cache(1);
    let cache = &cached.cache;
    let source = Arc::new(Watched::new(vec![9; 256]));
    let other = cache.wrap(source.clone(), OTHER, None).unwrap();
    other.will_need(0, 1);
    other.read_exact_at(0, &mut [0]).unwrap();
    stalled.release.close();
    cache.wait_workers();
    assert_eq!(source.reads.load(Ordering::SeqCst), 1);
}

#[test]
fn burst_completes() {
    let (cached, source) = stalled_cache(8);
    let cache = &cached.cache;
    for block in 0..4096 {
        cached.will_need(block * 256, 1);
        cached.will_need(block * 256, 1);
    }
    assert_eq!(source.reads.load(Ordering::SeqCst), 8);
    assert_eq!(lock(&cache.hints).pending.len(), 4096 - 8);
    source.release.close();
    cache.wait_workers();
    assert_eq!(source.reads.load(Ordering::SeqCst), 4096);
    for block in 0..4096 {
        assert!(cache.blocks.memory().contains(&cached.file.block(block)));
    }
    assert!(lock(&cache.hints).scheduled.is_empty());
}

#[test]
fn saturated_hints_skip() {
    let (cached, source) = stalled_cache(1);
    let cache = &cached.cache;
    let limit = cache.hint_limit();
    for block in 1..=limit + 1 {
        cached.will_need(block as u64 * 256, 1);
    }
    assert_eq!(lock(&cache.hints).scheduled.len(), limit);
    assert_eq!(lock(&cache.hints).pending.len(), limit - 1);
    source.release.close();
    cache.wait_workers();
    assert_eq!(source.reads.load(Ordering::SeqCst), limit);
    assert!(
        !cache
            .blocks
            .memory()
            .contains(&cached.file.block(limit as u64))
    );
}

#[test]
fn drain_cancels_reservation() {
    use futures_util::FutureExt;
    let cache = cache(1 << 20, 256);
    let source = Arc::new(Watched::new(vec![0; 256]));
    let cached = cache.wrap(source.clone(), DIGEST, None).unwrap();
    let (room, all) = &cache.fetch_room;
    let _held = room.try_acquire_many(*all).unwrap();
    let keys = [cached.file.block(0)];
    let mut fetch = std::pin::pin!(cache.fetch_run(&*source, cached.file, &keys, None));
    assert!(fetch.as_mut().now_or_never().is_none());
    cache.drain_hints();
    fetch.now_or_never().unwrap().unwrap();
    assert_eq!(source.reads.load(Ordering::SeqCst), 0);
}

#[test]
fn drain_discards_pending() {
    let (cached, source) = stalled_cache(2);
    let cache = &cached.cache;
    cached.will_need(512, 1);
    assert_eq!(lock(&cache.hints).pending.len(), 1);
    std::thread::scope(|scope| {
        let drain = scope.spawn(|| cache.drain_hints());
        let (room, all) = &cache.hint_room;
        assert!(runtime().block_on(room.acquire_many(*all as u32)).is_err());
        assert!(lock(&cache.hints).scheduled.is_empty());
        assert!(lock(&cache.hints).pending.is_empty());
        assert!(!drain.is_finished());
        cached.will_need(768, 1);
        source.release.close();
        drain.join().unwrap();
    });
    assert_eq!(source.reads.load(Ordering::SeqCst), 2);
    assert_eq!(cache.workers.available_permits(), 2);
    assert!(lock(&cache.in_flight).is_empty());
}

#[test]
fn reads_join_fetches() {
    let data = random_bytes(&mut rng(10), 16 << 20);
    let config = CacheConfig {
        read_ahead: 64,
        // RAM is split over shards of the cache, so it holds far more than the data.
        ..CacheConfig::new(256 << 20, 4096)
    };
    let source = Watched {
        delay: Duration::from_millis(50),
        ..Watched::new(data.clone())
    };
    let (reads, peak) = (Arc::clone(&source.reads), Arc::clone(&source.peak));
    let cache = BlockCache::open(&config, runtime()).unwrap();
    let cached = cache.wrap(Arc::new(source), DIGEST, None).unwrap();
    // A long hint is fetched in batches at once; reads of hinted blocks wait for them.
    cached.will_need(0, 16 << 20);
    wait_until(&reads, 16);
    let mut out = vec![0; 16 << 20];
    cached.read_exact_at(0, &mut out).unwrap();
    assert_eq!(out, data);
    assert_eq!(reads.load(Ordering::SeqCst), 16);
    assert!(peak.load(Ordering::SeqCst) > 1);
}

fn disk_config(directory: &std::path::Path) -> CacheConfig {
    let disk = DiskConfig {
        directory: directory.into(),
        bytes: 64 << 20,
    };
    CacheConfig {
        disk: Some(disk),
        ..CacheConfig::new(2 * 4096, 4096)
    }
}

#[test]
fn disk_serves_evicted() {
    let data = random_bytes(&mut rng(4), 40_960);
    let directory = tempfile::tempdir().unwrap();
    let cache = BlockCache::open(&disk_config(directory.path()), runtime()).unwrap();
    let source = Watched::new(data.clone());
    let reads = Arc::clone(&source.reads);
    let cached = cache.wrap(Arc::new(source), DIGEST, None).unwrap();
    let mut out = vec![0; 4096];
    for block in 0..6u64 {
        cached.read_exact_at(block * 4096, &mut out).unwrap();
    }
    runtime().block_on(cache.blocks.storage().wait());
    // Block 0 left RAM long ago but is on disk: no request to the source.
    cached.read_exact_at(100, &mut out).unwrap();
    assert_eq!(out, data[100..4196]);
    assert_eq!(reads.load(Ordering::SeqCst), 6);
}

#[test]
fn disk_outlives_process() {
    let data = random_bytes(&mut rng(6), 40_960);
    let directory = tempfile::tempdir().unwrap();
    // RAM holds every block, so closing must flush entries that were never evicted.
    let config = CacheConfig {
        ram_bytes: 1 << 20,
        ..disk_config(directory.path())
    };
    let cache = BlockCache::open(&config, runtime()).unwrap();
    assert!(matches!(
        BlockCache::open(&config, runtime()),
        Err(StorageError::Busy(_))
    ));
    let mut out = vec![0; data.len()];
    let cached = cache.wrap(Arc::new(data.clone()), DIGEST, None).unwrap();
    cached.read_exact_at(0, &mut out).unwrap();
    cache.close().unwrap();
    drop((cached, cache));
    // The next open finds every block on disk, under the same digest only.
    let cache = BlockCache::open(&config, runtime()).unwrap();
    let source = Watched::new(data.clone());
    let reads = Arc::clone(&source.reads);
    let cached = cache.wrap(Arc::new(source), DIGEST, None).unwrap();
    cached.read_exact_at(0, &mut out).unwrap();
    assert_eq!(out, data);
    assert_eq!(reads.load(Ordering::SeqCst), 0);
    let other = Watched::new(data.clone());
    let reads = Arc::clone(&other.reads);
    let other = cache.wrap(Arc::new(other), OTHER, None).unwrap();
    other.read_exact_at(0, &mut out[..10]).unwrap();
    assert_eq!(reads.load(Ordering::SeqCst), 1);
    assert!(cache.wrap(Arc::new(data.clone()), "1234", None).is_err());
    assert!(cache.wrap(Arc::new(data.clone()), DIGEST, Some(0)).is_err());
    // Another block size keeps its own blocks.
    let small_blocks = cache
        .wrap(Arc::new(data.clone()), DIGEST, Some(512))
        .unwrap();
    let mut part = vec![0; 1000];
    small_blocks.read_exact_at(700, &mut part).unwrap();
    assert_eq!(part, data[700..1700]);
    cache.close().unwrap();
    drop((cached, other, small_blocks, cache));
    // A smaller disk budget in a later run still reads the right bytes.
    let mut smaller = config.clone();
    smaller.disk.as_mut().unwrap().bytes = 16 << 20;
    let cache = BlockCache::open(&smaller, runtime()).unwrap();
    let cached = cache.wrap(Arc::new(data.clone()), DIGEST, None).unwrap();
    cached.read_exact_at(0, &mut out).unwrap();
    assert_eq!(out, data);
}

#[test]
fn burst_reaches_disk() {
    let data = random_bytes(&mut rng(7), 64 << 20);
    let directory = tempfile::tempdir().unwrap();
    // Far more blocks than the write buffer holds arrive at once from many threads.
    let config = CacheConfig {
        disk: Some(DiskConfig {
            directory: directory.path().into(),
            bytes: 256 << 20,
        }),
        ..CacheConfig::new(1 << 20, 64 << 10)
    };
    let cache = BlockCache::open(&config, runtime()).unwrap();
    let cached = cache.wrap(Arc::new(data.clone()), DIGEST, None).unwrap();
    let part = data.len() / 8;
    std::thread::scope(|scope| {
        for thread in 0..8 {
            let cached = &cached;
            scope.spawn(move || {
                let mut out = vec![0; part];
                cached
                    .read_exact_at((thread * part) as u64, &mut out)
                    .unwrap();
            });
        }
    });
    cache.close().unwrap();
    drop((cached, cache));
    // The next open finds every block on disk.
    let cache = BlockCache::open(&config, runtime()).unwrap();
    let source = Watched::new(data.clone());
    let reads = Arc::clone(&source.reads);
    let cached = cache.wrap(Arc::new(source), DIGEST, None).unwrap();
    let mut out = vec![0; data.len()];
    cached.read_exact_at(0, &mut out).unwrap();
    assert!(out == data);
    assert_eq!(reads.load(Ordering::SeqCst), 0);
}

/// An 85 MiB tail of 4 KiB blocks held in RAM, far more than the write buffers of 16 MiB,
/// reaches the disk level whole at close, in packs within 1.05 times its bytes, and the next
/// open reads every block from there.
#[test]
fn tail_survives_close() {
    let data = random_bytes(&mut rng(8), 85 << 20);
    let directory = tempfile::tempdir().unwrap();
    let config = CacheConfig {
        disk: Some(DiskConfig {
            directory: directory.path().into(),
            bytes: 256 << 20,
        }),
        ..CacheConfig::new(128 << 20, 4096)
    };
    assert_eq!(BlockCache::write_buffers(256 << 20), 16 << 20);
    let cache = BlockCache::open(&config, runtime()).unwrap();
    let cached = cache.wrap(Arc::new(data.clone()), DIGEST, None).unwrap();
    let mut out = vec![0; data.len()];
    cached.read_exact_at(0, &mut out).unwrap();
    let counts = cache.close().unwrap();
    let blocks = (data.len() / 4096) as u64;
    assert_eq!(
        (counts.packed, counts.dropped, counts.missing),
        (blocks, 0, 0)
    );
    let written = cache.blocks.storage().statistics().disk_write_bytes() as f64;
    assert!(
        written / data.len() as f64 <= 1.05,
        "{written} bytes written"
    );
    drop((cached, cache));
    let cache = BlockCache::open(&config, runtime()).unwrap();
    let source = Watched::new(data.clone());
    let reads = Arc::clone(&source.reads);
    let cached = cache.wrap(Arc::new(source), DIGEST, None).unwrap();
    out.fill(0);
    cached.read_exact_at(0, &mut out).unwrap();
    assert!(out == data);
    assert_eq!(reads.load(Ordering::SeqCst), 0);
}

#[test]
fn parallel_readers_agree() {
    let data = random_bytes(&mut rng(5), 1 << 20);
    let cached = cache(256 << 10, 4096)
        .wrap(Arc::new(data.clone()), DIGEST, None)
        .unwrap();
    std::thread::scope(|scope| {
        for thread in 0..8u64 {
            let (cached, data) = (&cached, &data);
            scope.spawn(move || {
                for index in (thread..2000).step_by(8) {
                    let start = (index * 7919) % (data.len() as u64 - 5000);
                    let mut out = vec![0; 5000];
                    cached.read_exact_at(start, &mut out).unwrap();
                    assert_eq!(out, data[start as usize..start as usize + 5000]);
                }
            });
        }
    });
}

#[test]
fn bad_block_size() {
    let open = |block_bytes| BlockCache::open(&CacheConfig::new(1 << 20, block_bytes), runtime());
    assert!(open(0).is_err());
    assert!(open(2 << 20).is_err());
}
