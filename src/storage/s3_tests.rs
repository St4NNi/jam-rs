//! Tests of the S3 reader against a small HTTP server on a local port, which plays the store.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::*;
use crate::storage::is_changed;
use crate::storage::{BlockCache, CacheConfig, StorageCounts};
use crate::test_support::{Reply, Server, etag_of, runtime, serve};
use std::sync::Barrier;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};

/// The digest the test object is cached under.
const DIGEST: &str = "1111111111111111111111111111111111111111111111111111111111111111";

/// Limits that wait only milliseconds between tries.
fn quick() -> S3Limits {
    S3Limits {
        backoff: Duration::from_millis(5),
        ..S3Limits::default()
    }
}

fn config(server: &Server, limits: S3Limits) -> S3Config {
    let address = Some(server.address.as_str());
    let config = S3Config::new("test", address, true, limits, runtime()).unwrap();
    config.unsigned()
}

/// A store with one object `bucket/entry.packed`, which refuses HEAD.
fn store(data: Vec<u8>) -> Server {
    serve(move |_, request| {
        assert_eq!(request.method, "GET", "the size must not come from a HEAD");
        assert_eq!(request.path, "/bucket/entry.packed");
        Reply::object(&data, request)
    })
}

fn pattern(length: u32) -> Vec<u8> {
    (0..length).map(|value| (value % 251) as u8).collect()
}

#[test]
fn exact_ranges_read() {
    let data = pattern(50_000);
    let server = store(data.clone());
    let location = "s3://bucket/entry.packed";
    let object = S3Object::open(&config(&server, quick()), location, 50_000).unwrap();
    assert_eq!(object.size(), 50_000);
    for (offset, length) in [(0usize, 10usize), (49_990, 10), (12_345, 1000)] {
        let mut buffer = vec![0; length];
        object.read_exact_at(offset as u64, &mut buffer).unwrap();
        assert_eq!(buffer, data[offset..offset + length]);
    }
    assert!(object.read_exact_at(49_999, &mut [0; 2]).is_err());
    object.read_exact_at(0, &mut []).unwrap();
    // Opening sends nothing; each read is one request.
    assert_eq!(server.requests.load(Ordering::SeqCst), 3);
    let mut config = config(&server, quick());
    config.gets = Arc::default();
    let whole = S3Object::read_whole(&config, location).unwrap();
    assert_eq!(whole, data);
    let counted = StorageCounts::snapshot(&config.gets);
    assert_eq!(counted.s3_requests, 1);
    assert_eq!(counted.s3_bytes, 50_000);
    assert_eq!(counted.s3_most_in_flight, 1);
}

#[test]
fn cold_versions_share() {
    let data = pattern(512);
    let version = version_of(&etag_of(&data));
    let server = store(data);
    let config = config(&server, quick());
    let location = "s3://bucket/entry.packed";
    let object = Arc::new(S3Object::open(&config, location, 512).unwrap());
    let start = Barrier::new(8);
    std::thread::scope(|scope| {
        for _ in 0..8 {
            scope.spawn(|| {
                start.wait();
                assert_eq!(object.version().unwrap(), version);
            });
        }
    });
    let checked = crate::storage::Checked::new(object.clone(), object);
    checked.read_exact_at(1, &mut [0]).unwrap();
    assert_eq!(server.requests.load(Ordering::SeqCst), 2);
}

#[test]
fn forgotten_tag_expires() {
    let server = store(pattern(512));
    let config = config(&server, quick());
    let location = "s3://bucket/entry.packed";
    let object = S3Object::open(&config, location, 512).unwrap();
    let bound = S3Object::open(&config, location, 512)
        .unwrap()
        .bind_changes(0);
    assert!(object.adopt("old"));
    assert_eq!(object.version().unwrap(), version_of("old"));
    assert_eq!(bound.version().unwrap(), version_of("old"));
    config.forget_etag(location);
    assert!(object.adopt("new"));
    assert_eq!(object.version().unwrap(), version_of("new"));
    assert_eq!(bound.version().unwrap(), version_of("new"));
    assert!(is_changed(&object.read_exact_at(0, &mut [0]).unwrap_err()));
    assert!(is_changed(&bound.version().unwrap_err()));
    assert_eq!(
        object.version().unwrap(),
        version_of(&etag_of(&pattern(512)))
    );
}

#[test]
fn ranges_overlap() {
    // Two distinct requests must reach the barrier even after block coalescing.
    let offset = ReadCost::Request.join_gap() as usize + 8192;
    let data = pattern((offset + 4096) as u32);
    let together = Barrier::new(2);
    let server = serve({
        let data = data.clone();
        move |_, request| {
            assert_eq!(request.method, "GET");
            together.wait();
            Reply::object(&data, request)
        }
    });
    let config = config(&server, quick());
    let object = Arc::new(S3Object::open(&config, "s3://bucket/key", data.len() as u64).unwrap());
    assert!(object.adopt(&etag_of(&data)));
    let cache = BlockCache::open(
        &CacheConfig {
            read_ahead: 2,
            ..CacheConfig::new(1 << 20, 4096)
        },
        runtime(),
    )
    .unwrap();
    let cached = cache.wrap(object.clone(), DIGEST, None).unwrap();
    for source in [object.as_ref() as &dyn ReadAt, &cached] {
        let (mut late, mut early) = ([0; 31], [0; 17]);
        source
            .read_ranges_at(&mut [(offset as u64, &mut late), (0, &mut early)])
            .unwrap();
        assert_eq!(late, data[offset..offset + late.len()]);
        assert_eq!(early, data[..17]);
    }
    cached.will_need(16384, 4096);
    cached.will_need(24576, 4096);
    cached.read_exact_at(16384, &mut [0; 16]).unwrap();
    cached.read_exact_at(24576, &mut [0; 16]).unwrap();
    cache.close().unwrap();
    assert_eq!(server.requests.load(Ordering::SeqCst), 6);
}

#[test]
fn cache_merges_runs() {
    let data = pattern(50_000);
    let server = store(data.clone());
    let location = "s3://bucket/entry.packed";
    let object = S3Object::open(&config(&server, quick()), location, 50_000).unwrap();
    let cache = BlockCache::open(&CacheConfig::new(1 << 20, 4096), runtime()).unwrap();
    let cached = cache.wrap(Arc::new(object), DIGEST, None).unwrap();
    let mut buffer = vec![0; 3000];
    for _ in 0..2 {
        cached.read_exact_at(20_000, &mut buffer).unwrap();
        assert_eq!(buffer, data[20_000..23_000]);
        cached.read_exact_at(40_000, &mut buffer[..100]).unwrap();
    }
    // One byte to learn the ETag, then one fetch per missing run.
    assert_eq!(server.requests.load(Ordering::SeqCst), 3);
}

/// The first read learns the ETag and sends no If-Match; later reads send it. No HEAD is sent.
#[test]
fn first_read_learns() {
    let data = pattern(50_000);
    let matches = Arc::new(Mutex::new(Vec::new()));
    let server = serve({
        let (data, matches) = (data.clone(), Arc::clone(&matches));
        move |_, request| {
            assert_eq!(request.method, "GET");
            lock(&matches).push(request.headers.get("if-match").cloned());
            Reply::object(&data, request)
        }
    });
    let config = config(&server, quick());
    let object = S3Object::open(&config, "s3://bucket/entry.packed", 50_000).unwrap();
    object.read_exact_at(0, &mut [0; 10]).unwrap();
    object.read_exact_at(100, &mut [0; 10]).unwrap();
    let other = S3Object::open(&config, "s3://bucket/entry.packed", 50_000).unwrap();
    other.read_exact_at(200, &mut [0; 10]).unwrap();
    let etag = Some(etag_of(&data));
    assert_eq!(*lock(&matches), vec![None, etag.clone(), etag]);
}

/// A replaced object fails one read with the retryable error; the next read learns the new
/// ETag and gives the new bytes. The hook gets the version of the old ETag.
#[test]
fn replaced_object_refused() {
    let old = pattern(50_000);
    let new: Vec<u8> = old.iter().map(|byte| byte ^ 1).collect();
    let replaced = Arc::new(AtomicBool::new(false));
    let server = serve({
        let (old, new, replaced) = (old.clone(), new.clone(), Arc::clone(&replaced));
        move |_, request| {
            if replaced.load(Ordering::SeqCst) {
                Reply::object(&new, request)
            } else {
                Reply::object(&old, request)
            }
        }
    });
    let config = config(&server, quick());
    let seen = Arc::new(Mutex::new(Vec::new()));
    let hook: ChangeHook = {
        let seen = Arc::clone(&seen);
        Arc::new(move |version| lock(&seen).push(version))
    };
    let location = "s3://bucket/entry.packed";
    let object = S3Object::open(&config, location, 50_000)
        .unwrap()
        .on_change(hook);
    let mut buffer = vec![0; 100];
    object.read_exact_at(0, &mut buffer).unwrap();
    assert_eq!(buffer, old[..100]);
    replaced.store(true, Ordering::SeqCst);
    let error = object.read_exact_at(20_000, &mut buffer).unwrap_err();
    assert!(error.to_string().contains("changed in S3"), "{error}");
    assert!(error.to_string().contains("retry"), "{error}");
    assert_eq!(config.changes(), 1);
    assert_eq!(*lock(&seen), vec![version_of(&etag_of(&old))]);
    object.read_exact_at(20_000, &mut buffer).unwrap();
    assert_eq!(buffer, new[20_000..20_100]);
    assert_eq!(config.changes(), 1);
}

/// The reads that learn an ETag and check one count as requests, a refused check too.
#[test]
fn check_reads_counted() {
    let data = pattern(1000);
    let replaced = Arc::new(AtomicBool::new(false));
    let server = serve({
        let (old, replaced) = (data.clone(), Arc::clone(&replaced));
        move |_, request| {
            if replaced.load(Ordering::SeqCst) {
                Reply::object(&old[1..], request)
            } else {
                Reply::object(&old, request)
            }
        }
    });
    let config = config(&server, quick());
    let object = S3Object::open(&config, "s3://bucket/key", 1000).unwrap();
    let before = StorageCounts::now();
    let etag = object.refresh().unwrap().unwrap();
    object.verify(&etag).unwrap();
    replaced.store(true, Ordering::SeqCst);
    assert!(is_changed(&object.verify(&etag).unwrap_err()));
    assert_eq!(server.requests.load(Ordering::SeqCst), 3);
    let counted = StorageCounts::now().since(&before);
    assert!(
        counted.s3_requests >= 3 && counted.s3_bytes >= 2,
        "{counted:?}"
    );
}

#[test]
fn bad_locations_refused() {
    let server = store(Vec::new());
    let config = config(&server, quick());
    for location in [
        "s3:/bucket",
        "s3://bucket",
        "s3://bucket/",
        "s3:///key",
        "b/key",
    ] {
        let opened = S3Object::open(&config, location, 1);
        assert!(
            matches!(opened, Err(StorageError::Location(_))),
            "{location}"
        );
        let read = S3Object::read_whole(&config, location);
        assert!(matches!(read, Err(StorageError::Location(_))), "{location}");
    }
}

#[test]
fn forbidden_not_repeated() {
    let forbidden = serve(|_, _| Reply::status(403));
    let config = config(&forbidden, quick());
    let object = S3Object::open(&config, "s3://bucket/key", 10).unwrap();
    assert!(object.read_exact_at(0, &mut [0; 4]).is_err());
    assert!(S3Object::read_whole(&config, "s3://bucket/key").is_err());
    // A final answer is not repeated.
    assert_eq!(forbidden.requests.load(Ordering::SeqCst), 2);
}

/// Every attempt counts as a request, retried, failed or not.
#[test]
fn retries_counted() {
    let data = pattern(1000);
    // Two server errors, then the object; then errors only.
    let server = serve(move |index, request| match index {
        2 => Reply::object(&data, request),
        _ => Reply::status(503),
    });
    let limits = S3Limits {
        tries: 3,
        ..quick()
    };
    let mut config = config(&server, limits);
    config.gets = Arc::default();
    let object = S3Object::open(&config, "s3://bucket/key", 1000).unwrap();
    object.read_exact_at(0, &mut [0; 10]).unwrap();
    assert!(object.read_exact_at(0, &mut [0; 10]).is_err());
    assert_eq!(server.requests.load(Ordering::SeqCst), 6);
    let counted = StorageCounts::snapshot(&config.gets);
    assert_eq!(counted.s3_requests, 6);
    assert_eq!(config.gets.retries(), 4);
    assert_eq!(counted.s3_requests_below_64_kib, 1);
    assert_eq!(counted.s3_bytes, 10);
    assert_eq!(counted.s3_most_in_flight, 1);
}

#[test]
fn short_body_fails() {
    let data = pattern(1000);
    let server = serve(move |index, request| {
        let mut reply = Reply::object(&data, request);
        if index > 0 {
            reply.body.truncate(5);
            reply.declared = 5;
        }
        reply
    });
    let limits = S3Limits {
        tries: 1,
        ..quick()
    };
    let mut config = config(&server, limits);
    config.gets = Arc::default();
    let object = S3Object::open(&config, "s3://bucket/key", 1000).unwrap();
    object.read_exact_at(0, &mut [0; 10]).unwrap();
    assert!(object.read_exact_at(0, &mut [0; 10]).is_err());
    let counted = StorageCounts::snapshot(&config.gets);
    assert_eq!(counted.s3_requests, 2);
    assert_eq!(counted.s3_requests_below_64_kib, 1);
    assert_eq!(counted.s3_bytes, 10);
}

#[test]
fn in_flight_limited() {
    let data = pattern(100_000);
    let (active, peak) = (Arc::new(AtomicUsize::new(0)), Arc::new(AtomicUsize::new(0)));
    // The twelve reads pass in groups of three, so they only finish when three run at once.
    let together = Arc::new(Barrier::new(3));
    let server = serve({
        let (data, active, peak) = (data.clone(), Arc::clone(&active), Arc::clone(&peak));
        move |_, request| {
            let now = active.fetch_add(1, Ordering::SeqCst) + 1;
            peak.fetch_max(now, Ordering::SeqCst);
            together.wait();
            active.fetch_sub(1, Ordering::SeqCst);
            Reply::object(&data, request)
        }
    });
    let limits = S3Limits {
        max_in_flight: 3,
        ..quick()
    };
    let location = "s3://bucket/entry.packed";
    let mut config = config(&server, limits);
    config.gets = Arc::default();
    let object = S3Object::open(&config, location, 100_000).unwrap();
    std::thread::scope(|scope| {
        for thread in 0..12usize {
            let (object, data) = (&object, &data);
            scope.spawn(move || {
                let mut buffer = vec![0; 100];
                let offset = thread as u64 * 1000;
                object.read_exact_at(offset, &mut buffer).unwrap();
                assert_eq!(buffer, data[thread * 1000..thread * 1000 + 100]);
            });
        }
    });
    assert_eq!(peak.load(Ordering::SeqCst), 3);
    let counted = StorageCounts::snapshot(&config.gets);
    assert_eq!(counted.s3_most_in_flight, 3);
    assert_eq!(counted.s3_requests, 12);
    assert_eq!(counted.s3_bytes, 1200);
    assert_eq!(config.gets.retries(), 0);
}

#[test]
fn bad_settings_rejected() {
    let limits = S3Limits::default();
    for endpoint in ["", "ftp://host", "host:9000", "http://"] {
        let config = S3Config::new("r", Some(endpoint), true, limits, runtime());
        assert!(config.is_err(), "{endpoint}");
    }
    assert!(S3Config::new("", None, true, limits, runtime()).is_err());
    let no_tries = S3Limits { tries: 0, ..limits };
    assert!(S3Config::new("r", None, true, no_tries, runtime()).is_err());
}

#[test]
fn streaming_multipart_patches_part1_and_matches_bytes() {
    let dir = tempfile::tempdir().unwrap();
    let (server, seen) = crate::test_support::serve_store(dir.path());
    let cfg = config(&server, quick());

    // 1. Small object (<= part_bytes): patches header in memory and writes via single PutObject.
    let small_loc = "s3://bucket/out/small.jam";
    let mut small = cfg
        .start_multipart_upload_with_part_bytes(small_loc, 4096)
        .unwrap();
    let expected_small = pattern(1500);
    let mut body_small = expected_small.clone();
    body_small[..64].fill(0);
    small.write_all(&body_small).unwrap();
    let etag = small.finish(&expected_small[..64]).unwrap();
    assert_eq!(etag, etag_of(&expected_small));
    assert_eq!(
        std::fs::read(dir.path().join("out/small.jam")).unwrap(),
        expected_small
    );

    // 2. Large object (> part_bytes): streams Parts 2..N, patches & uploads Part 1 last, assembles
    // byte-identical object with zero temp files.
    let big_loc = "s3://bucket/out/big.jam";
    let mut big = cfg
        .start_multipart_upload_with_part_bytes(big_loc, 4096)
        .unwrap();
    let expected_big = pattern(18_500);
    let mut body_big = expected_big.clone();
    body_big[..384].fill(0);
    for chunk in body_big.chunks(777) {
        big.write_all(chunk).unwrap();
    }
    let big_etag = big.finish(&expected_big[..384]).unwrap();
    assert_eq!(big_etag, etag_of(&expected_big));
    assert_eq!(
        std::fs::read(dir.path().join("out/big.jam")).unwrap(),
        expected_big
    );
    let methods: Vec<String> = lock(&seen)
        .iter()
        .filter(|s| s.key == "out/big.jam")
        .map(|s| s.method.clone())
        .collect();
    // Initiate (POST) + 5 parts (PUT) + Complete (POST).
    assert_eq!(methods.iter().filter(|m| *m == "POST").count(), 2);
    assert_eq!(methods.iter().filter(|m| *m == "PUT").count(), 5);

    // 3. put_bytes writes small objects like index.json directly.
    let idx_loc = "s3://bucket/out/index.json";
    let idx_bytes = b"{\"ok\":true}".to_vec();
    let idx_etag = cfg.put_bytes(idx_loc, idx_bytes.clone()).unwrap();
    assert_eq!(idx_etag, etag_of(&idx_bytes));
    assert_eq!(
        std::fs::read(dir.path().join("out/index.json")).unwrap(),
        idx_bytes
    );
}

#[test]
fn streaming_multipart_retries_503_and_aborts_on_403() {
    // Transient 503 on first UploadPart attempt recovers on retry.
    let failed_once = Arc::new(AtomicBool::new(false));
    let parts_store: Arc<Mutex<std::collections::HashMap<u32, Vec<u8>>>> = Arc::default();
    let server = serve({
        let (failed_once, parts_store) = (Arc::clone(&failed_once), Arc::clone(&parts_store));
        move |_, request| {
            let (_, query) = request.path.split_once('?').unwrap_or((&request.path, ""));
            let part_num = query
                .split('&')
                .find_map(|p| p.strip_prefix("partNumber="))
                .and_then(|v| v.parse::<u32>().ok());
            match (request.method.as_str(), part_num) {
                ("POST", None) if query.starts_with("uploads") => Reply::text(
                    "<InitiateMultipartUploadResult><UploadId>u1</UploadId></InitiateMultipartUploadResult>"
                        .into(),
                ),
                ("PUT", Some(n)) => {
                    if n == 2 && !failed_once.swap(true, Ordering::SeqCst) {
                        return Reply::status(503);
                    }
                    assert!(
                        request.headers.contains_key("content-md5"),
                        "UploadPart must send Content-MD5"
                    );
                    lock(&parts_store).insert(n, request.body.clone());
                    let mut reply = Reply::status(200);
                    reply.headers.push(("ETag".into(), format!("\"e{n}\"")));
                    reply
                }
                ("POST", None) => {
                    let mut reply = Reply::text(
                        "<CompleteMultipartUploadResult><ETag>&quot;done&quot;</ETag></CompleteMultipartUploadResult>"
                            .into(),
                    );
                    reply.headers.push(("ETag".into(), "\"done\"".into()));
                    reply
                }
                _ => Reply::status(403),
            }
        }
    });
    let cfg = config(&server, quick());
    let mut up = cfg
        .start_multipart_upload_with_part_bytes("s3://bucket/retry.jam", 1024)
        .unwrap();
    let expected = pattern(3500);
    let mut body = expected.clone();
    body[..64].fill(0);
    up.write_all(&body).unwrap();
    assert_eq!(up.finish(&expected[..64]).unwrap(), "\"done\"");
    let map = lock(&parts_store);
    let mut assembled = Vec::new();
    for n in 1..=4u32 {
        assembled.extend_from_slice(&map[&n]);
    }
    assert_eq!(assembled, expected);

    // Permanent 403 on UploadPart aborts the multipart upload via DELETE.
    let aborted = Arc::new(AtomicBool::new(false));
    let fail_server = serve({
        let aborted = Arc::clone(&aborted);
        move |_, request| {
            let (_, query) = request.path.split_once('?').unwrap_or((&request.path, ""));
            match request.method.as_str() {
                "POST" if query.starts_with("uploads") => Reply::text(
                    "<InitiateMultipartUploadResult><UploadId>u2</UploadId></InitiateMultipartUploadResult>"
                        .into(),
                ),
                "DELETE" if query.contains("uploadId=u2") => {
                    aborted.store(true, Ordering::SeqCst);
                    Reply::status(204)
                }
                _ => Reply::status(403),
            }
        }
    });
    let fail_cfg = config(&fail_server, quick());
    let mut fail_up = fail_cfg
        .start_multipart_upload_with_part_bytes("s3://bucket/fail.jam", 1024)
        .unwrap();
    let res = fail_up
        .write_all(&pattern(3000))
        .and_then(|()| fail_up.finish(&[1; 16]));
    assert!(res.is_err());
    assert!(
        aborted.load(Ordering::SeqCst),
        "failed multipart must send DELETE abort"
    );
}

#[test]
fn upload_timeout_and_tries_scale_only_for_production_limits() {
    let default = S3Limits::default();
    assert_eq!(
        upload_timeout_for(default.request_timeout, true),
        STREAMING_UPLOAD_MIN_TIMEOUT
    );
    assert_eq!(
        upload_timeout_for(default.request_timeout, false),
        default.request_timeout
    );
    assert_eq!(
        upload_timeout_for(Duration::from_secs(600), true),
        Duration::from_secs(600)
    );
    // Short timeouts used by tests must not be silently stretched to 5 minutes.
    assert_eq!(
        upload_timeout_for(Duration::from_millis(200), true),
        Duration::from_millis(200)
    );
    assert_eq!(
        upload_tries_for(default.tries, true),
        default.tries.max(STREAMING_UPLOAD_MIN_TRIES)
    );
    assert_eq!(upload_tries_for(4, true), STREAMING_UPLOAD_MIN_TRIES);
    assert_eq!(upload_tries_for(default.tries, false), default.tries);
    assert_eq!(upload_tries_for(1, true), 1);
}

#[test]
fn streaming_multipart_reports_error_source_chain_and_timeouts() {
    // 1. Stalled UploadPart surfaces timeout duration, byte count, and attempt count, and aborts.
    let aborted = Arc::new(AtomicBool::new(false));
    let stall_server = serve({
        let aborted = Arc::clone(&aborted);
        move |_, request| {
            let (_, query) = request.path.split_once('?').unwrap_or((&request.path, ""));
            match request.method.as_str() {
                "POST" if query.starts_with("uploads") => Reply::text(
                    "<InitiateMultipartUploadResult><UploadId>u-timeout</UploadId></InitiateMultipartUploadResult>"
                        .into(),
                ),
                "PUT" => {
                    std::thread::sleep(Duration::from_millis(350));
                    Reply::status(200)
                }
                "DELETE" if query.contains("uploadId=u-timeout") => {
                    aborted.store(true, Ordering::SeqCst);
                    Reply::status(204)
                }
                _ => Reply::status(500),
            }
        }
    });
    let timeout_limits = S3Limits {
        request_timeout: Duration::from_millis(120),
        tries: 1,
        ..quick()
    };
    let timeout_cfg = config(&stall_server, timeout_limits);
    let mut timeout_up = timeout_cfg
        .start_multipart_upload_with_part_bytes("s3://bucket/slow.jam", 1024)
        .unwrap();
    let err = timeout_up
        .write_all(&pattern(3 * 1024))
        .and_then(|()| timeout_up.finish(&[1; 16]))
        .unwrap_err()
        .to_string();
    assert!(err.contains("timed out"), "{err}");
    assert!(err.contains("1024 bytes"), "{err}");
    assert!(err.contains("attempt 1/1"), "{err}");
    assert!(
        aborted.load(Ordering::SeqCst),
        "timed out multipart upload must send DELETE abort"
    );

    // 2. Unreachable endpoint surfaces the reqwest flags and full source() cause chain.
    let closed_port = std::net::TcpListener::bind("127.0.0.1:0")
        .unwrap()
        .local_addr()
        .unwrap()
        .port();
    let closed_endpoint = format!("http://127.0.0.1:{closed_port}");
    let closed_cfg = S3Config::new(
        "test",
        Some(&closed_endpoint),
        true,
        S3Limits {
            tries: 1,
            ..quick()
        },
        runtime(),
    )
    .unwrap()
    .unsigned();
    let mut closed_up = closed_cfg
        .start_multipart_upload_with_part_bytes("s3://bucket/closed.jam", 1024)
        .unwrap();
    let err = closed_up.write_all(&pattern(2500)).unwrap_err().to_string();
    assert!(err.contains("[connect, request]"), "{err}");
    assert!(
        err.contains("Connection refused") || err.contains("tcp connect error"),
        "expected underlying source cause in error: {err}"
    );
    assert!(err.contains("attempt 1/1"), "{err}");
}

#[test]
fn streaming_multipart_caps_concurrent_parts() {
    let active = Arc::new(AtomicUsize::new(0));
    let peak = Arc::new(AtomicUsize::new(0));
    let parts_store: Arc<Mutex<std::collections::HashMap<u32, Vec<u8>>>> = Arc::default();
    let server = serve({
        let (active, peak, parts_store) = (
            Arc::clone(&active),
            Arc::clone(&peak),
            Arc::clone(&parts_store),
        );
        move |_, request| {
            let (_, query) = request.path.split_once('?').unwrap_or((&request.path, ""));
            let part_num = query
                .split('&')
                .find_map(|p| p.strip_prefix("partNumber="))
                .and_then(|v| v.parse::<u32>().ok());
            match (request.method.as_str(), part_num) {
                ("POST", None) if query.starts_with("uploads") => Reply::text(
                    "<InitiateMultipartUploadResult><UploadId>u-conc</UploadId></InitiateMultipartUploadResult>"
                        .into(),
                ),
                ("PUT", Some(n)) => {
                    let now = active.fetch_add(1, Ordering::SeqCst) + 1;
                    peak.fetch_max(now, Ordering::SeqCst);
                    std::thread::sleep(Duration::from_millis(30));
                    active.fetch_sub(1, Ordering::SeqCst);
                    lock(&parts_store).insert(n, request.body.clone());
                    let mut reply = Reply::status(200);
                    reply.headers.push(("ETag".into(), format!("\"e{n}\"")));
                    reply
                }
                ("POST", None) => {
                    let mut reply = Reply::text(
                        "<CompleteMultipartUploadResult><ETag>&quot;conc&quot;</ETag></CompleteMultipartUploadResult>"
                            .into(),
                    );
                    reply.headers.push(("ETag".into(), "\"conc\"".into()));
                    reply
                }
                _ => Reply::status(400),
            }
        }
    });
    let cfg = config(&server, quick());
    let mut up = cfg
        .start_multipart_upload_with_part_bytes("s3://bucket/conc.jam", 1024)
        .unwrap();
    let expected = pattern(12 * 1024);
    let mut body = expected.clone();
    body[..64].fill(0);
    up.write_all(&body).unwrap();
    assert_eq!(up.finish(&expected[..64]).unwrap(), "\"conc\"");
    let peak_seen = peak.load(Ordering::SeqCst);
    assert!(
        peak_seen <= STREAMING_UPLOAD_CONCURRENCY,
        "peak concurrent UploadPart requests ({peak_seen}) exceeded cap ({STREAMING_UPLOAD_CONCURRENCY})"
    );
    assert!(
        peak_seen >= 2,
        "expected concurrent uploads, saw peak {peak_seen}"
    );
    let map = lock(&parts_store);
    let mut assembled = Vec::new();
    for n in 1..=12u32 {
        assembled.extend_from_slice(&map[&n]);
    }
    assert_eq!(assembled, expected);
}

#[test]
fn parses_upload_slots() {
    assert_eq!(
        parse_upload_slots(None).unwrap(),
        STREAMING_UPLOAD_CONCURRENCY
    );
    assert_eq!(
        parse_upload_slots(Some("  ")).unwrap(),
        STREAMING_UPLOAD_CONCURRENCY
    );
    assert_eq!(parse_upload_slots(Some("16")).unwrap(), 16);
    assert_eq!(parse_upload_slots(Some(" 32 ")).unwrap(), 32);
    assert_eq!(
        parse_upload_slots(Some("999")).unwrap(),
        MAX_UPLOAD_CONCURRENCY
    );
    assert!(parse_upload_slots(Some("0")).is_err());
    assert!(parse_upload_slots(Some("-4")).is_err());
    assert!(parse_upload_slots(Some("16x")).is_err());
}

#[test]
fn custom_upload_slots() {
    use std::sync::Condvar;
    use std::time::Instant;

    let active = Arc::new(AtomicUsize::new(0));
    let peak = Arc::new(AtomicUsize::new(0));
    let gate = Arc::new((Mutex::new(false), Condvar::new()));
    let parts_store: Arc<Mutex<std::collections::HashMap<u32, Vec<u8>>>> = Arc::default();
    let target_overlap = STREAMING_UPLOAD_CONCURRENCY + 2;
    let server = serve({
        let (active, peak, gate, parts_store) = (
            Arc::clone(&active),
            Arc::clone(&peak),
            Arc::clone(&gate),
            Arc::clone(&parts_store),
        );
        move |_, request| {
            let (_, query) = request.path.split_once('?').unwrap_or((&request.path, ""));
            let part_num = query
                .split('&')
                .find_map(|p| p.strip_prefix("partNumber="))
                .and_then(|v| v.parse::<u32>().ok());
            match (request.method.as_str(), part_num) {
                ("POST", None) if query.starts_with("uploads") => Reply::text(
                    "<InitiateMultipartUploadResult><UploadId>u-slots</UploadId></InitiateMultipartUploadResult>"
                        .into(),
                ),
                ("PUT", Some(n)) => {
                    let now = active.fetch_add(1, Ordering::SeqCst) + 1;
                    peak.fetch_max(now, Ordering::SeqCst);
                    let (mu, cv) = &*gate;
                    let mut released = lock(mu);
                    if now >= target_overlap {
                        *released = true;
                        cv.notify_all();
                    } else {
                        let deadline = Instant::now() + Duration::from_secs(5);
                        while !*released {
                            let Some(rem) = deadline.checked_duration_since(Instant::now()) else {
                                break;
                            };
                            let (guard, timeout) = cv
                                .wait_timeout(released, rem)
                                .unwrap_or_else(|e| e.into_inner());
                            released = guard;
                            if timeout.timed_out() {
                                break;
                            }
                        }
                    }
                    drop(released);
                    active.fetch_sub(1, Ordering::SeqCst);
                    lock(&parts_store).insert(n, request.body.clone());
                    let mut reply = Reply::status(200);
                    reply.headers.push(("ETag".into(), format!("\"e{n}\"")));
                    reply
                }
                ("POST", None) => {
                    let mut reply = Reply::text(
                        "<CompleteMultipartUploadResult><ETag>&quot;slots&quot;</ETag></CompleteMultipartUploadResult>"
                            .into(),
                    );
                    reply.headers.push(("ETag".into(), "\"slots\"".into()));
                    reply
                }
                _ => Reply::status(400),
            }
        }
    });
    let cfg = config(&server, quick()).with_upload_slots(8).unwrap();
    let mut up = cfg
        .start_multipart_upload_with_part_bytes("s3://bucket/slots.jam", 1024)
        .unwrap();
    let expected = pattern(20 * 1024);
    let mut body = expected.clone();
    body[..64].fill(0);
    up.write_all(&body).unwrap();
    assert_eq!(up.finish(&expected[..64]).unwrap(), "\"slots\"");
    let peak_seen = peak.load(Ordering::SeqCst);
    assert!(
        peak_seen >= target_overlap && peak_seen <= 8,
        "expected peak in [{target_overlap}..=8], got {peak_seen}"
    );
    let map = lock(&parts_store);
    let mut assembled = Vec::new();
    for n in 1..=20u32 {
        assembled.extend_from_slice(&map[&n]);
    }
    assert_eq!(assembled, expected);
}

#[test]
fn read_error_chain() {
    let listener = std::net::TcpListener::bind("127.0.0.1:0").unwrap();
    let addr = listener.local_addr().unwrap();
    drop(listener);
    let endpoint = format!("http://{addr}");
    let limits = S3Limits {
        tries: 1,
        request_timeout: Duration::from_secs(2),
        ..quick()
    };
    let cfg = S3Config::new("test", Some(&endpoint), true, limits, runtime())
        .unwrap()
        .unsigned();
    let object = S3Object::open(&cfg, "s3://bucket/shard-0000.jam", 1024).unwrap();
    let err = object.read_exact_at(0, &mut [0; 16]).unwrap_err();
    let text = err.to_string().to_lowercase();
    assert!(text.contains("error sending request"), "{err}");
    assert!(
        text.contains("connect") || text.contains("refused"),
        "expected nested transport cause in error: {err}"
    );
}

/// A bound handle behind `BlockCache` never re-learns an ETag or fetches bytes after a change.
#[test]
fn bound_object_stale() {
    let old = pattern(50_000);
    let new: Vec<u8> = old.iter().map(|byte| byte ^ 1).collect();
    let replaced = Arc::new(AtomicBool::new(false));
    let server = serve({
        let (old, new, replaced) = (old.clone(), new.clone(), Arc::clone(&replaced));
        move |_, request| {
            if replaced.load(Ordering::SeqCst) {
                Reply::object(&new, request)
            } else {
                Reply::object(&old, request)
            }
        }
    });
    let cfg = config(&server, quick());
    let location = "s3://bucket/entry.packed";
    let cache = BlockCache::open(&CacheConfig::new(1 << 20, 4096), runtime()).unwrap();
    let object = Arc::new(
        S3Object::open(&cfg, location, 50_000)
            .unwrap()
            .bind_changes(cfg.changes()),
    );
    let cached = cache.wrap(object.clone(), DIGEST, None).unwrap();
    let mut buf = vec![0; 100];
    cached.read_exact_at(0, &mut buf).unwrap();
    assert_eq!(buf, old[..100]);
    // Replace the object and let a check read observe 412 before the cached layer reads again.
    replaced.store(true, Ordering::SeqCst);
    assert!(is_changed(
        &object.read_exact_at(0, &mut [0; 1]).unwrap_err()
    ));
    assert_eq!(cfg.changes(), 1);
    let before = server.requests.load(Ordering::SeqCst);
    assert!(is_changed(
        &cached.read_exact_at(20_000, &mut buf).unwrap_err()
    ));
    assert_eq!(server.requests.load(Ordering::SeqCst), before);
    assert!(!object.is_known());
}

/// The head of an index file keeps the ranges after its first read in the cache directory. A
/// later run reads them there after one GET that matches the kept ETag; once the object is
/// replaced, that GET fails and a new read fetches and keeps the new bytes.
#[test]
fn heads_kept_locally() {
    let root = tempfile::tempdir().unwrap();
    let cache = tempfile::tempdir().unwrap();
    let path = root.path().join("shard.jam");
    let (server, seen) = crate::test_support::serve_seen(root.path());
    let run = |data: &[u8]| {
        let config = config(&server, quick());
        config.keep_etags(cache.path()).unwrap();
        let object = S3Object::open(&config, "s3://bucket/shard.jam", u64::MAX).unwrap();
        let mut header = [0u8; 100];
        object.read_exact_at(0, &mut header)?;
        let mut tail = vec![0u8; 200_000];
        let (first, second) = tail.split_at_mut(100_000);
        object.read_ranges_at(&mut [(100_000, first), (200_000, second)])?;
        let mut last = [0u8; 10];
        object.read_exact_at(290_000, &mut last)?;
        assert_eq!(&header[..], &data[..100]);
        assert!(tail == data[100_000..] && last[..] == data[290_000..290_010]);
        Ok::<_, io::Error>(std::mem::take(&mut *seen.lock().unwrap()))
    };
    let data = pattern(300_000);
    std::fs::write(&path, &data).unwrap();
    assert_eq!(run(&data).unwrap().len(), 4);
    let again = run(&data).unwrap();
    assert_eq!(again.len(), 1);
    assert_eq!(again[0].if_match.as_deref(), Some(etag_of(&data).as_str()));
    let mut replaced = data.clone();
    replaced[150_000] ^= 1;
    std::fs::write(&path, &replaced).unwrap();
    assert!(is_changed(&run(&replaced).unwrap_err()));
    seen.lock().unwrap().clear();
    assert_eq!(run(&replaced).unwrap().len(), 4);
    assert_eq!(run(&replaced).unwrap().len(), 1);
}
