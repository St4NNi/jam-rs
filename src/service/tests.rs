//! Tests over local iroh endpoints: a server, a coordinator with peers, and clients.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::*;
use crate::index::{EntryInput, Shard, build_shard};
use crate::report::{Dropped, Record, ShardRecord, Unfinished};
use crate::search::{DropReason, SearchControl, SearchStage};
use crate::test_support::{build_options, random_bases, rng, search_config, with_substitutions};
use iroh::protocol::Router;
use iroh::{Endpoint, EndpointAddr, SecretKey};
use std::path::Path;
use std::sync::atomic::{AtomicBool, Ordering};
use std::time::Duration;
use tokio::sync::mpsc;

const QUERY_LENGTH: usize = 5_000;
const WAIT: Duration = Duration::from_secs(10);

fn query() -> Vec<u8> {
    random_bases(&mut rng(0x5eed), QUERY_LENGTH)
}

/// Shard `name` with three entries: the query planted at 99% identity, and two unrelated ones.
fn build(directory: &Path, name: &str, seed: u64) -> ServedShard {
    let mut random = rng(seed);
    let mut planted = random_bases(&mut random, 20_000);
    let copy = with_substitutions(&mut random, &query(), 0.99);
    planted.splice(6_000..6_000 + QUERY_LENGTH, copy);
    let sequences = [
        planted,
        random_bases(&mut random, 15_000),
        random_bases(&mut random, 12_000),
    ];
    let inputs: Vec<EntryInput> = (sequences.iter().enumerate())
        .map(|(index, sequence)| {
            let path = directory.join(format!("{name}_entry{index}.fa"));
            let mut text = format!(">{name}_contig{index}\n").into_bytes();
            text.extend_from_slice(sequence);
            std::fs::write(&path, text).unwrap();
            let name = format!("{name}_entry{index}");
            EntryInput { name, path }
        })
        .collect();
    let options = build_options(directory, 2);
    let output = directory.join(format!("{name}.jam"));
    build_shard(&inputs, &output, &options).unwrap();
    ServedShard::new(name.into(), Shard::open(&output).unwrap()).unwrap()
}

fn request(deadline_ms: Option<u64>) -> SearchRequest {
    SearchRequest {
        query_name: "query".into(),
        bases: query(),
        circular: false,
        settings: SearchSettings::of(&search_config(2)),
        deadline_ms,
        local_only: false,
        include_debug: false,
    }
}

/// The JSON line of a record message, with the times of a summary cleared.
fn line(reply: Reply) -> String {
    let mut record = reply.into_record().unwrap();
    if let Record::Summary(summary) = &mut record.record {
        summary.sketch.seconds = 0.0;
        summary.locate.seconds = 0.0;
        summary.align.seconds = 0.0;
        summary.times = Default::default();
    }
    serde_json::to_string(&record).unwrap()
}

/// The sorted lines of a search of `shard` in this process, as the order between entries may
/// change.
fn local_lines(shard: &ServedShard) -> Vec<String> {
    let (replies, mut received) = mpsc::channel(1_024);
    let stop = AtomicBool::new(false);
    let control = SearchControl {
        deadline: None,
        stop: &stop,
    };
    shard.search(&request(None), &search_config(2), control, &replies);
    drop(replies);
    let mut lines = Vec::new();
    while let Some(reply) = received.blocking_recv() {
        lines.push(line(reply));
    }
    lines.sort();
    lines
}

async fn endpoint() -> Endpoint {
    let local = "127.0.0.1:0".parse().unwrap();
    bind(SecretKey::generate(), &[local]).await.unwrap()
}

/// The address to dial `endpoint` at.
fn address(endpoint: &Endpoint) -> EndpointAddr {
    let socket = endpoint.bound_sockets().into_iter().find(|s| s.is_ipv4());
    EndpointAddr::new(endpoint.id()).with_ip_addr(socket.unwrap())
}

async fn serve(shard: ServedShard, peers: Vec<EndpointAddr>, limits: ServerLimits) -> Router {
    let server = Server::new(endpoint().await, shard, peers, search_config(2), limits);
    server.spawn()
}

async fn remote_lines(client: &Endpoint, router: &Router, request: &SearchRequest) -> Vec<String> {
    let mut answer = search(client, address(router.endpoint()), request)
        .await
        .unwrap();
    let mut lines = Vec::new();
    while let Some(reply) = answer.next().await.unwrap() {
        lines.push(line(reply));
    }
    lines.sort();
    lines
}

fn confirms(lines: &[String], shard: &str) -> bool {
    let needle = format!("\"shard\":\"{shard}\",\"kind\":\"confirmed\"");
    lines
        .iter()
        .any(|line| line.starts_with(&format!("{{{needle}")))
}

#[tokio::test(flavor = "multi_thread", worker_threads = 2)]
async fn remote_matches_local() {
    let directory = tempfile::tempdir().unwrap();
    let shard = build(directory.path(), "alpha", 11);
    let expected = tokio::task::block_in_place(|| local_lines(&shard));
    assert!(confirms(&expected, "alpha"), "{expected:?}");
    let router = serve(shard, Vec::new(), ServerLimits::default()).await;
    let client = endpoint().await;
    assert_eq!(
        remote_lines(&client, &router, &request(None)).await,
        expected
    );
}

/// A server answers a 30 kb query three times with the same lines, from the shard it keeps
/// open: only the first summary counts the open. Prints the wall time of each answer.
#[tokio::test(flavor = "multi_thread", worker_threads = 2)]
async fn warm_server_plasmid() {
    let directory = tempfile::tempdir().unwrap();
    let mut random = rng(0x9a5);
    let plasmid = random_bases(&mut random, 30_000);
    let mut planted = random_bases(&mut random, 50_000);
    planted.splice(
        10_000..10_000,
        with_substitutions(&mut random, &plasmid, 0.99),
    );
    let mut sequences = vec![planted];
    sequences.extend((0..20).map(|_| random_bases(&mut random, 60_000)));
    let inputs: Vec<EntryInput> = (sequences.iter().enumerate())
        .map(|(index, sequence)| {
            let path = directory.path().join(format!("entry{index}.fa"));
            let mut text = format!(">contig{index}\n").into_bytes();
            text.extend_from_slice(sequence);
            std::fs::write(&path, text).unwrap();
            let name = format!("entry{index}");
            EntryInput { name, path }
        })
        .collect();
    let output = directory.path().join("plasmid.jam");
    build_shard(&inputs, &output, &build_options(directory.path(), 2)).unwrap();
    let shard = ServedShard::new("plasmid".into(), Shard::open(&output).unwrap()).unwrap();
    let router = serve(shard, Vec::new(), ServerLimits::default()).await;
    let client = endpoint().await;
    let request = SearchRequest {
        query_name: "plasmid".into(),
        bases: plasmid,
        ..request(None)
    };
    let (mut answers, mut opens) = (Vec::new(), Vec::new());
    for round in 0..3 {
        let started = std::time::Instant::now();
        let mut answer = search(&client, address(router.endpoint()), &request)
            .await
            .unwrap();
        let mut lines = Vec::new();
        while let Some(reply) = answer.next().await.unwrap() {
            if let Reply::Summary { record, .. } = &reply {
                opens.push(record.times.open_shard_seconds);
            }
            lines.push(line(reply));
        }
        lines.sort();
        eprintln!("round {round}: {:.4} s", started.elapsed().as_secs_f64());
        answers.push(lines);
    }
    assert!(confirms(&answers[0], "plasmid"), "{:?}", answers[0]);
    assert!(answers.iter().all(|lines| *lines == answers[0]));
    assert!(opens[0] > 0.0 && opens[1..] == [0.0, 0.0], "{opens:?}");
}

#[tokio::test(flavor = "multi_thread", worker_threads = 2)]
async fn summary_names_level() {
    let directory = tempfile::tempdir().unwrap();
    let shard = build(directory.path(), "alpha", 11);
    let router = serve(shard, Vec::new(), ServerLimits::default()).await;
    let client = endpoint().await;
    {
        let request = request(None);
        let lines = remote_lines(&client, &router, &request).await;
        assert!(confirms(&lines, "alpha"), "{lines:?}");
        let summary = lines
            .iter()
            .find(|line| line.contains("\"kind\":\"summary\""));
        let summary: serde_json::Value = serde_json::from_str(summary.unwrap()).unwrap();
        assert!(summary["seed_mismatches"].is_u64());
    }
}

#[tokio::test(flavor = "multi_thread", worker_threads = 2)]
async fn coordinator_merges_shards() {
    let directory = tempfile::tempdir().unwrap();
    let names = [("alpha", 11), ("beta", 22), ("gamma", 33)];
    let shards: Vec<_> = (names.iter())
        .map(|(name, seed)| build(directory.path(), name, *seed))
        .collect();
    let mut expected: Vec<String> =
        tokio::task::block_in_place(|| shards.iter().flat_map(local_lines).collect());
    expected.sort();
    let mut shards = shards.into_iter();
    let own = shards.next().unwrap();
    let mut peers = Vec::new();
    for shard in shards {
        peers.push(serve(shard, Vec::new(), ServerLimits::default()).await);
    }
    let addresses = peers.iter().map(|peer| address(peer.endpoint())).collect();
    let coordinator = serve(own, addresses, ServerLimits::default()).await;
    let lines = remote_lines(&endpoint().await, &coordinator, &request(None)).await;
    assert_eq!(lines, expected);
    for (name, _) in names {
        assert!(confirms(&lines, name), "{name}");
    }
}

#[tokio::test(flavor = "multi_thread", worker_threads = 2)]
async fn failing_peer_fails() {
    let directory = tempfile::tempdir().unwrap();
    // An endpoint that does not speak the protocol, so the handshake fails.
    let silent = endpoint().await;
    let peers = vec![address(&silent)];
    let coordinator = serve(
        build(directory.path(), "alpha", 11),
        peers,
        Default::default(),
    )
    .await;
    let lines = remote_lines(&endpoint().await, &coordinator, &request(None)).await;
    assert!(confirms(&lines, "alpha"));
    let failed = format!("{{\"shard\":\"{}\",\"kind\":\"summary\"", silent.id());
    let failed: Vec<_> = lines.iter().filter(|l| l.starts_with(&failed)).collect();
    assert_eq!(failed.len(), 1, "{lines:?}");
    assert!(failed[0].contains("\"status\":\"failed\""), "{}", failed[0]);
}

/// A server that runs no search and lets one wait, so the second search is busy.
async fn full_server(directory: &Path) -> Router {
    let limits = ServerLimits {
        searches: 0,
        queue: 1,
    };
    serve(build(directory, "alpha", 11), Vec::new(), limits).await
}

/// Whether a new search is refused as busy within a short wait.
async fn refused(client: &Endpoint, router: &Router) -> bool {
    let mut answer = (search(client, address(router.endpoint()), &request(None)).await).unwrap();
    let next = tokio::time::timeout(Duration::from_millis(500), answer.next()).await;
    matches!(next, Ok(Err(ServiceError::Refused(reason))) if reason == server::BUSY)
}

#[tokio::test(flavor = "multi_thread", worker_threads = 2)]
async fn busy_server_refuses() {
    let directory = tempfile::tempdir().unwrap();
    let router = full_server(directory.path()).await;
    let client = endpoint().await;
    let server_address = address(router.endpoint());
    let mut first = search(&client, server_address.clone(), &request(None))
        .await
        .unwrap();
    let mut second = search(&client, server_address, &request(None))
        .await
        .unwrap();
    // Whichever search arrives first takes the only place and waits; the other is refused.
    let answer = tokio::select! {
        answer = first.next() => answer,
        answer = second.next() => answer,
    };
    assert!(matches!(answer, Err(ServiceError::Refused(reason)) if reason == server::BUSY));
}

#[tokio::test(flavor = "multi_thread", worker_threads = 2)]
async fn disconnect_frees_place() {
    let directory = tempfile::tempdir().unwrap();
    let router = full_server(directory.path()).await;
    let client = endpoint().await;
    let waiting = search(&client, address(router.endpoint()), &request(None)).await;
    let started = tokio::time::Instant::now();
    while !refused(&client, &router).await {
        assert!(started.elapsed() < WAIT, "no search was refused");
    }
    drop(waiting);
    // The place of the dropped search frees up, so a new search waits instead of being refused.
    while refused(&client, &router).await {
        assert!(started.elapsed() < 2 * WAIT, "the place never came free");
    }
}

/// A search that waits for a place is refused at its deadline instead of waiting on.
#[tokio::test(flavor = "multi_thread", worker_threads = 2)]
async fn queued_search_expires() {
    let directory = tempfile::tempdir().unwrap();
    let router = full_server(directory.path()).await;
    let client = endpoint().await;
    let mut answer =
        (search(&client, address(router.endpoint()), &request(Some(200))).await).unwrap();
    let next = tokio::time::timeout(WAIT, answer.next()).await;
    assert!(
        matches!(next, Ok(Err(ServiceError::Refused(ref reason))) if reason == server::EXPIRED),
        "{next:?}"
    );
}

#[tokio::test(flavor = "multi_thread", worker_threads = 2)]
async fn deadline_ends_search() {
    let directory = tempfile::tempdir().unwrap();
    let router = serve(
        build(directory.path(), "alpha", 11),
        Vec::new(),
        Default::default(),
    )
    .await;
    let lines = remote_lines(&endpoint().await, &router, &request(Some(0))).await;
    let summary = lines
        .iter()
        .find(|line| line.contains("\"kind\":\"summary\""));
    assert!(
        summary.unwrap().contains("\"reason\":\"deadline\""),
        "{lines:?}"
    );
}

#[test]
fn closed_channel_stops() {
    let directory = tempfile::tempdir().unwrap();
    let shard = build(directory.path(), "alpha", 11);
    let (replies, received) = mpsc::channel(1);
    drop(received);
    let stop = AtomicBool::new(false);
    let control = SearchControl {
        deadline: None,
        stop: &stop,
    };
    shard.search(&request(None), &search_config(2), control, &replies);
    assert!(stop.load(Ordering::Relaxed));
}

#[test]
fn records_cross_postcard() {
    let directory = tempfile::tempdir().unwrap();
    let shard = build(directory.path(), "alpha", 11);
    let (replies, mut received) = mpsc::channel(1_024);
    let stop = AtomicBool::new(false);
    let control = SearchControl {
        deadline: None,
        stop: &stop,
    };
    let mut debug_request = request(None);
    debug_request.include_debug = true;
    shard.search(&debug_request, &search_config(2), control, &replies);
    drop(replies);
    let mut records = Vec::new();
    while let Some(reply) = received.blocking_recv() {
        records.push(reply.into_record().unwrap());
    }
    let (query, entry) = (String::from("query"), String::from("alpha_entry1"));
    let stage = SearchStage::Align;
    let reason = DropReason::Decision;
    for record in [
        Record::Dropped(Dropped {
            query: query.clone(),
            entry: entry.clone(),
            stage,
            reason,
        }),
        Record::Unfinished(Unfinished {
            query,
            entry,
            stage,
        }),
    ] {
        let shard = "alpha".into();
        records.push(ShardRecord { shard, record });
    }
    let mut kinds = Vec::new();
    for record in records {
        let json = serde_json::to_string(&record).unwrap();
        let bytes = postcard::to_allocvec(&Reply::record(record.shard, record.record)).unwrap();
        let back: Reply = postcard::from_bytes(&bytes).unwrap();
        let back = back.into_record().unwrap();
        assert_eq!(serde_json::to_string(&back).unwrap(), json);
        let value: serde_json::Value = serde_json::from_str(&json).unwrap();
        kinds.push(value["kind"].as_str().unwrap().to_string());
    }
    kinds.sort();
    kinds.dedup();
    let all = [
        "confirmed",
        "dropped",
        "located",
        "possible",
        "summary",
        "unfinished",
    ];
    assert_eq!(kinds, all);
    for message in [
        Reply::End,
        Reply::Refused {
            reason: "busy".into(),
        },
    ] {
        let bytes = postcard::to_allocvec(&message).unwrap();
        assert_eq!(postcard::from_bytes::<Reply>(&bytes).unwrap(), message);
    }
}

/// A shard on S3 whose objects are uploaded again: the search that meets the change fails with
/// the retryable error, the server opens the shard again, and the next search gives the results
/// of the new shard.
#[test]
fn replaced_shard_reopened() {
    use crate::index::{Location, ShardOptions};
    use crate::storage::{S3Config, S3Limits};
    use crate::test_support::{runtime, serve_seen};
    let (served, new) = (tempfile::tempdir().unwrap(), tempfile::tempdir().unwrap());
    build(served.path(), "shard", 1);
    let expected = local_lines(&build(new.path(), "shard", 2));
    let (server, _) = serve_seen(served.path());
    let endpoint = Some(server.address.as_str());
    let config = S3Config::new("local", endpoint, true, S3Limits::default(), runtime());
    let location = Location::s3("s3://bucket/shard.jam", &config.unwrap().unsigned()).unwrap();
    let open = move || Shard::open_with(&location, &ShardOptions::default());
    let shard = ServedShard::new("shard".into(), open().unwrap()).unwrap();
    let shard = shard.with_reopen(Box::new(move || open().ok()));
    let before = local_lines(&shard);
    assert_ne!(before, expected);
    assert_eq!(local_lines(&shard), before);
    for name in ["shard.jam", "shard.jamseq"] {
        std::fs::copy(new.path().join(name), served.path().join(name)).unwrap();
    }
    let failed = local_lines(&shard).concat();
    assert!(failed.contains("retry"), "{failed}");
    assert_eq!(local_lines(&shard), expected);
}

#[test]
fn searcher_plan_cache_reused() {
    let directory = tempfile::tempdir().unwrap();
    let shard = build(directory.path(), "alpha", 11);
    assert_eq!(shard.cached_plans(), 0);
    let first = local_lines(&shard);
    assert_eq!(shard.cached_plans(), 1);
    let second = local_lines(&shard);
    assert_eq!(shard.cached_plans(), 1);
    assert_eq!(first, second);
}

#[test]
fn align_omits_debug_records_by_default() {
    let directory = tempfile::tempdir().unwrap();
    let shard = build(directory.path(), "alpha", 11);
    let default_lines = local_lines(&shard);
    assert!(confirms(&default_lines, "alpha"), "{default_lines:?}");
    assert!(
        !default_lines.iter().any(|l| {
            l.contains("\"kind\":\"possible\"")
                || l.contains("\"kind\":\"located\"")
                || l.contains("\"kind\":\"dropped\"")
        }),
        "debug events should be omitted by default: {default_lines:?}"
    );
    let (replies, mut received) = mpsc::channel(1_024);
    let stop = AtomicBool::new(false);
    let control = SearchControl {
        deadline: None,
        stop: &stop,
    };
    let mut debug_request = request(None);
    debug_request.include_debug = true;
    shard.search(&debug_request, &search_config(2), control, &replies);
    drop(replies);
    let mut debug_lines = Vec::new();
    while let Some(reply) = received.blocking_recv() {
        debug_lines.push(line(reply));
    }
    assert!(
        debug_lines
            .iter()
            .any(|l| l.contains("\"kind\":\"possible\""))
            && debug_lines
                .iter()
                .any(|l| l.contains("\"kind\":\"located\"")),
        "include_debug=true should emit possible and located events: {debug_lines:?}"
    );
}

#[test]
fn raw_reply_classification_matches_postcard() {
    use super::protocol::{RawReplyKind, classify_reply_frame};
    let directory = tempfile::tempdir().unwrap();
    let shard = build(directory.path(), "alpha", 11);
    let (replies, mut received) = mpsc::channel(1_024);
    let stop = AtomicBool::new(false);
    let control = SearchControl {
        deadline: None,
        stop: &stop,
    };
    let mut debug_request = request(None);
    debug_request.include_debug = true;
    shard.search(&debug_request, &search_config(2), control, &replies);
    drop(replies);
    let mut seen_record = 0usize;
    let mut seen_summary = 0usize;
    while let Some(reply) = received.blocking_recv() {
        let bytes = postcard::to_allocvec(&reply).unwrap();
        let kind = classify_reply_frame(&bytes);
        match reply {
            Reply::Summary { .. } => {
                assert_eq!(kind, RawReplyKind::Summary);
                seen_summary += 1;
            }
            Reply::Possible { .. }
            | Reply::Located { .. }
            | Reply::Confirmed { .. }
            | Reply::Dropped { .. }
            | Reply::Unfinished { .. } => {
                assert_eq!(kind, RawReplyKind::Record);
                seen_record += 1;
            }
            _ => unreachable!(),
        }
    }
    assert!(seen_record >= 3 && seen_summary == 1);
    assert_eq!(
        classify_reply_frame(
            &postcard::to_allocvec(&Reply::Refused { reason: "x".into() }).unwrap()
        ),
        RawReplyKind::Refused
    );
    assert_eq!(
        classify_reply_frame(&postcard::to_allocvec(&Reply::End).unwrap()),
        RawReplyKind::End
    );
    let offer = Reply::StealOffer(Box::new(StealOffer {
        offer_id: 1,
        shard: "alpha".into(),
        entry: 0,
        entry_name: "e0".into(),
        coverage_bound: 100,
        containment_estimate: 0.9,
        sequence_location: "s3://bucket/alpha.jamseq".into(),
        etag: "test".into(),
        sequence_file_bytes: 1_000,
        sequence_meta: 0..72,
        sequence_offset: 0,
        sequence_bytes: 100,
        sequence_table_bytes: 16,
        alignment_windows: Vec::new(),
    }));
    assert_eq!(
        classify_reply_frame(&postcard::to_allocvec(&offer).unwrap()),
        RawReplyKind::StealOffer
    );
}

#[tokio::test(flavor = "multi_thread", worker_threads = 2)]
async fn peer_pool_reuses_and_reconnects() {
    let directory = tempfile::tempdir().unwrap();
    let secret = SecretKey::generate();
    let ep1 = bind(secret.clone(), &["127.0.0.1:0".parse().unwrap()])
        .await
        .unwrap();
    let bound = ep1
        .bound_sockets()
        .into_iter()
        .find(|s| s.is_ipv4())
        .unwrap();
    let peer_addr = EndpointAddr::new(ep1.id()).with_ip_addr(bound);
    let router1 = Server::new(
        ep1,
        build(directory.path(), "alpha", 11),
        Vec::new(),
        search_config(2),
        ServerLimits::default(),
    )
    .spawn();
    let client = endpoint().await;
    let pool = PeerPool::new();
    let req = request(None);

    let first_conn = pool.connect(&client, &peer_addr).await.unwrap();
    let second_conn = pool.connect(&client, &peer_addr).await.unwrap();
    assert_eq!(first_conn.stable_id(), second_conn.stable_id());
    assert_eq!(pool.cached_count(), 1);

    let mut ans1 = pool.search(&client, peer_addr.clone(), &req).await.unwrap();
    let mut lines1 = Vec::new();
    while let Some(reply) = ans1.next().await.unwrap() {
        lines1.push(line(reply));
    }
    lines1.sort();
    assert!(confirms(&lines1, "alpha"));

    // Closing the cached connection forces transparent reconnect on the next search.
    first_conn.close(0u32.into(), b"reset");
    let mut ans2 = pool.search(&client, peer_addr.clone(), &req).await.unwrap();
    let mut lines2 = Vec::new();
    while let Some(reply) = ans2.next().await.unwrap() {
        lines2.push(line(reply));
    }
    lines2.sort();
    assert_eq!(lines2, lines1);
    let reconnected = pool.connect(&client, &peer_addr).await.unwrap();
    assert_ne!(reconnected.stable_id(), first_conn.stable_id());

    // Shutting down the peer and rebinding the same node identity on a fresh port also reconnects.
    router1.shutdown().await.unwrap();
    drop(router1);
    let ep2 = bind(secret, &["127.0.0.1:0".parse().unwrap()])
        .await
        .unwrap();
    let peer_addr2 = address(&ep2);
    let shard2 = ServedShard::new(
        "alpha".into(),
        Shard::open(&directory.path().join("alpha.jam")).unwrap(),
    )
    .unwrap();
    let router2 = Server::new(
        ep2,
        shard2,
        Vec::new(),
        search_config(2),
        ServerLimits::default(),
    )
    .spawn();

    let mut ans3 = pool.search(&client, peer_addr2, &req).await.unwrap();
    let mut lines3 = Vec::new();
    while let Some(reply) = ans3.next().await.unwrap() {
        lines3.push(line(reply));
    }
    lines3.sort();
    assert_eq!(lines3, lines1);
    router2.shutdown().await.unwrap();
}

#[tokio::test(flavor = "multi_thread", worker_threads = 2)]
async fn retry_slot_reservations() {
    let directory = tempfile::tempdir().unwrap();
    let mut config = search_config(4);
    config.align.memory_budget = 100;
    let server = Server::new(
        endpoint().await,
        build(directory.path(), "alpha", 11),
        Vec::new(),
        config,
        ServerLimits {
            searches: 2,
            queue: 0,
        },
    )
    .with_memory_budget(std::sync::Arc::new(|active| 200 / active as u64));
    let (_general, _) = server.acquire_lane(false).await.unwrap();
    let first = server.retry_budget(1);
    let (_fast, fast) = server.acquire_lane(true).await.unwrap();
    assert!(fast);
    let second = server.retry_budget(2);
    assert_eq!((first, second, first + second), (100, 100, 200));
}

#[tokio::test(flavor = "multi_thread", worker_threads = 2)]
async fn fast_lane_and_dynamic_memory_budget() {
    use std::sync::Arc;
    use std::sync::atomic::AtomicUsize;

    let directory = tempfile::tempdir().unwrap();
    let shard = build(directory.path(), "alpha", 11);
    let calls = Arc::new(AtomicUsize::new(0));
    let calls_seen = Arc::clone(&calls);
    let mut config = search_config(4);
    config.threads = 4;
    let server = Server::new(
        endpoint().await,
        shard,
        Vec::new(),
        config,
        ServerLimits {
            searches: 2,
            queue: 4,
        },
    )
    .with_memory_budget(Arc::new(move |active| {
        assert!(active >= 1);
        calls_seen.fetch_add(1, Ordering::Relaxed);
        64 << 20
    }));
    let router = server.spawn();
    let client = endpoint().await;
    let lines = remote_lines(&client, &router, &request(None)).await;
    assert!(confirms(&lines, "alpha"), "{lines:?}");
    assert_eq!(calls.load(Ordering::Relaxed), 1);
    router.shutdown().await.unwrap();
}

#[test]
fn remote_alignment_cached() {
    use super::protocol::{AlignReply, AlignTask};
    use crate::index::{Location, ShardOptions};
    use crate::storage::{BlockCache, CacheConfig, S3Config, S3Limits};
    use crate::test_support::{no_stop, runtime, serve_directory};

    let directory = tempfile::tempdir().unwrap();
    build(directory.path(), "alpha", 11);
    let (store, asked) = serve_directory(directory.path());
    let s3 = S3Config::new(
        "local",
        Some(&store.address),
        true,
        S3Limits::default(),
        runtime(),
    )
    .unwrap()
    .unsigned();
    let location = Location::s3("s3://bucket/alpha.jam", &s3).unwrap();
    let cache = BlockCache::open(
        &CacheConfig {
            read_ahead: 4,
            ..CacheConfig::new(8 << 20, 4096)
        },
        runtime(),
    )
    .unwrap();
    let shard = Shard::open_with(
        &location,
        &ShardOptions {
            cache: Some(cache.clone()),
            ..Default::default()
        },
    )
    .unwrap();
    let served = ServedShard::new("alpha".into(), shard)
        .unwrap()
        .with_location(location);
    let target = served.sequence_target(served.current().shard(), 0).unwrap();
    let config = search_config(1);
    let task = AlignTask {
        shard: "alpha".into(),
        query_name: "q".into(),
        bases: query(),
        circular: false,
        settings: SearchSettings::of(&config),
        deadline_ms: None,
        entry: 0,
        entry_name: target.entry_name,
        coverage_bound: QUERY_LENGTH as u64,
        containment_estimate: 1.0,
        sequence_location: target.location,
        etag: target.etag,
        sequence_file_bytes: target.file_bytes,
        sequence_meta: target.meta,
        sequence_offset: target.offset,
        sequence_bytes: target.bytes,
        sequence_table_bytes: target.table_bytes,
        alignment_windows: vec![(0, vec![(0, 20_000)])],
    };
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(1)
        .build()
        .unwrap();
    pool.install(|| {
        let query =
            crate::search::Searcher::prepare_remote_query(&task.bases, false, &config.align)
                .unwrap();
        let align = || {
            let reply = served
                .align_remote(&task, &query, &config, no_stop(), &runtime())
                .unwrap();
            let AlignReply::Completed(reply) = reply else {
                panic!("alignment refused")
            };
            reply.confirmed.unwrap()
        };
        let first = align();
        let before = asked.lock().unwrap().len();
        assert!(first == align());
        assert_eq!(asked.lock().unwrap().len(), before);

        let replacement = tempfile::tempdir().unwrap();
        build(replacement.path(), "alpha", 12);
        for file in ["alpha.jam", "alpha.jamseq"] {
            std::fs::copy(replacement.path().join(file), directory.path().join(file)).unwrap();
        }
        let fresh = S3Config::new(
            "local",
            Some(&store.address),
            true,
            S3Limits::default(),
            runtime(),
        )
        .unwrap()
        .unsigned();
        let location = Location::s3("s3://bucket/alpha.jam", &fresh).unwrap();
        let separate = BlockCache::open(&CacheConfig::new(8 << 20, 4096), runtime()).unwrap();
        let owner = Shard::open_with(
            &location,
            &ShardOptions {
                cache: Some(separate.clone()),
                ..Default::default()
            },
        )
        .unwrap();
        let owner = ServedShard::new("alpha".into(), owner)
            .unwrap()
            .with_location(location);
        let target = owner.sequence_target(owner.current().shard(), 0).unwrap();
        assert_eq!(target.file_bytes, task.sequence_file_bytes);
        assert_eq!(target.table_bytes, task.sequence_table_bytes);
        assert_ne!(target.etag, task.etag);
        let changed = AlignTask {
            etag: target.etag,
            ..task.clone()
        };
        let reply = served
            .align_remote(&changed, &query, &config, no_stop(), &runtime())
            .unwrap();
        assert!(matches!(reply, AlignReply::Refused { .. }));
        separate.close().unwrap();
    });
    cache.close().unwrap();
}

/// Over S3-backed shards, a peer that finishes its own shard early steals stage-3 alignment
/// entries from an overloaded coordinator shard and produces identical output to local search.
#[tokio::test(flavor = "multi_thread", worker_threads = 4)]
async fn s3_work_stealing_matches_local() {
    use crate::index::{Location, ShardOptions};
    use crate::storage::{S3Config, S3Limits};
    use crate::test_support::{runtime, serve_directory};

    let served = tempfile::tempdir().unwrap();
    let mut random = rng(0x57ea1);
    let q = query();
    // Heavy shard: 12 entries all containing the planted query so stage-3 backlog triggers stealing.
    let heavy_inputs: Vec<EntryInput> = (0..12)
        .map(|index| {
            let mut planted = random_bases(&mut random, 20_000);
            let copy = with_substitutions(&mut random, &q, 0.99);
            planted.splice(6_000..6_000 + QUERY_LENGTH, copy);
            let path = served.path().join(format!("heavy_entry{index}.fa"));
            let mut text = format!(">heavy_contig{index}\n").into_bytes();
            text.extend_from_slice(&planted);
            std::fs::write(&path, text).unwrap();
            EntryInput {
                name: format!("heavy_entry{index}"),
                path,
            }
        })
        .collect();
    build_shard(
        &heavy_inputs,
        &served.path().join("heavy.jam"),
        &build_options(served.path(), 2),
    )
    .unwrap();

    // Light shard: 2 unrelated entries, finishes stage 1 immediately and becomes an idle peer.
    let light_inputs: Vec<EntryInput> = (0..2)
        .map(|index| {
            let path = served.path().join(format!("light_entry{index}.fa"));
            let mut text = format!(">light_contig{index}\n").into_bytes();
            text.extend_from_slice(&random_bases(&mut random, 12_000));
            std::fs::write(&path, text).unwrap();
            EntryInput {
                name: format!("light_entry{index}"),
                path,
            }
        })
        .collect();
    build_shard(
        &light_inputs,
        &served.path().join("light.jam"),
        &build_options(served.path(), 2),
    )
    .unwrap();

    let (mock_s3, asked) = serve_directory(served.path());
    let s3 = S3Config::new(
        "local",
        Some(mock_s3.address.as_str()),
        true,
        S3Limits::default(),
        runtime(),
    )
    .unwrap()
    .unsigned();
    let heavy_loc = Location::s3("s3://bucket/heavy.jam", &s3).unwrap();
    let light_loc = Location::s3("s3://bucket/light.jam", &s3).unwrap();

    let (expected, heavy_served, light_served) = tokio::task::block_in_place(|| {
        let heavy_local = ServedShard::new(
            "heavy".into(),
            Shard::open_with(&heavy_loc, &ShardOptions::default()).unwrap(),
        )
        .unwrap();
        let light_local = ServedShard::new(
            "light".into(),
            Shard::open_with(&light_loc, &ShardOptions::default()).unwrap(),
        )
        .unwrap();
        let mut expected = local_lines(&heavy_local);
        expected.extend(local_lines(&light_local));
        expected.sort();

        let heavy_served = ServedShard::new(
            "heavy".into(),
            Shard::open_with(&heavy_loc, &ShardOptions::default()).unwrap(),
        )
        .unwrap()
        .with_location(heavy_loc)
        .with_steal_threshold(1);
        let light_served = ServedShard::new(
            "light".into(),
            Shard::open_with(&light_loc, &ShardOptions::default()).unwrap(),
        )
        .unwrap()
        .with_location(light_loc);
        (expected, heavy_served, light_served)
    });

    let budget_tick = std::sync::Arc::new(std::sync::atomic::AtomicU64::new(0));
    let tick_clone = std::sync::Arc::clone(&budget_tick);
    let light_server = Server::new(
        endpoint().await,
        light_served,
        Vec::new(),
        search_config(2),
        ServerLimits::default(),
    )
    .with_memory_budget(std::sync::Arc::new(move |_| {
        let step = tick_clone.fetch_add(1, Ordering::Relaxed);
        (64 << 20) + step * (1 << 20)
    }));
    let light_handle = light_server.clone();
    let light_router = light_server.spawn();

    let mut heavy_config = search_config(1);
    heavy_config.threads = 1;
    let coordinator = Server::new(
        endpoint().await,
        heavy_served,
        vec![address(light_router.endpoint())],
        heavy_config,
        ServerLimits::default(),
    )
    .spawn();

    let client = endpoint().await;
    let actual = remote_lines(&client, &coordinator, &request(None)).await;
    assert_eq!(actual, expected);
    assert!(
        light_handle.stolen_completed() >= 2,
        "idle peer should have stolen multiple stage-3 entries (got {})",
        light_handle.stolen_completed()
    );
    assert!(
        light_handle.prepared_cache_hits() > 0,
        "CachedPrepared should hit even when dynamic memory_budget varies per task"
    );
    let seq_reads = asked
        .lock()
        .unwrap()
        .iter()
        .filter(|key| *key == "heavy.jamseq")
        .count();
    assert!(seq_reads > 0, "expected S3 reads against heavy.jamseq");

    coordinator.shutdown().await.unwrap();
    light_router.shutdown().await.unwrap();
}

#[tokio::test(flavor = "multi_thread", worker_threads = 2)]
async fn align_remote_security_and_fast_lane_isolation() {
    use super::protocol::{ALPN, AlignReply, AlignTask};
    use super::server::BUSY;
    use crate::index::Location;

    assert_eq!(ALPN, b"jam/4");

    let directory = tempfile::tempdir().unwrap();
    let local_shard = build(directory.path(), "alpha", 11)
        .with_location(Location::File(directory.path().join("alpha.jam")));
    assert!(
        !local_shard.can_steal(),
        "local file shards must not enable cross-shard stealing"
    );

    let server = Server::new(
        endpoint().await,
        local_shard,
        Vec::new(),
        search_config(2),
        ServerLimits {
            searches: 2,
            queue: 4,
        },
    );
    let handle = server.clone();
    let router = server.spawn();
    let addr = address(router.endpoint());
    let client = endpoint().await;
    let pool = PeerPool::new();

    let base_task = |loc: &str, offset: u64, bytes: u64| AlignTask {
        shard: "alpha".into(),
        query_name: "q".into(),
        bases: query(),
        circular: false,
        settings: super::SearchSettings::of(&search_config(2)),
        deadline_ms: Some(5_000),
        entry: 0,
        entry_name: "e0".into(),
        coverage_bound: 1_000,
        containment_estimate: 1.0,
        sequence_location: loc.into(),
        etag: "test".into(),
        sequence_file_bytes: 1_000,
        sequence_meta: 0..72,
        sequence_offset: offset,
        sequence_bytes: bytes,
        sequence_table_bytes: 0,
        alignment_windows: Vec::new(),
    };

    // 1. Non-s3:// sequence_location must be refused (never open arbitrary local files).
    let local_reply = pool
        .align_task(
            &client,
            addr.clone(),
            &base_task(
                &directory.path().join("alpha.jamseq").to_string_lossy(),
                0,
                100,
            ),
        )
        .await
        .unwrap();
    assert!(
        matches!(local_reply, AlignReply::Refused { .. }),
        "{local_reply:?}"
    );

    // 2. Overflowing sequence_offset + sequence_bytes must be refused cleanly.
    let overflow_reply = pool
        .align_task(
            &client,
            addr.clone(),
            &base_task("s3://bucket/alpha.jamseq", u64::MAX, 16),
        )
        .await
        .unwrap();
    assert!(
        matches!(overflow_reply, AlignReply::Refused { .. }),
        "{overflow_reply:?}"
    );

    // 3. When general lane is full, answer_align must return BUSY without taking the reserved
    // fast lane, and a small interactive search must still succeed on the fast lane.
    let held_general = handle.hold_general_permit().await;
    let busy_reply = pool
        .align_task(
            &client,
            addr.clone(),
            &base_task("s3://bucket/alpha.jamseq", 0, 100),
        )
        .await
        .unwrap();
    assert!(
        matches!(busy_reply, AlignReply::Refused { ref reason } if reason == BUSY),
        "{busy_reply:?}"
    );
    let fast_lines = remote_lines(&client, &router, &request(None)).await;
    assert!(confirms(&fast_lines, "alpha"), "{fast_lines:?}");
    drop(held_general);

    router.shutdown().await.unwrap();
}

/// Builds an S3-backed cluster of three shards (light coordinator, heavy skewed peer, light
/// sibling peer) and verifies that the skewed peer shard offloads stage-3 work to idle siblings
/// (and/or the idle coordinator) with 100% exact lossless output matching local search.
#[tokio::test(flavor = "multi_thread", worker_threads = 6)]
async fn skewed_peer_offloads_stage3_to_idle_sibling_and_coordinator() {
    use crate::index::{Location, ShardOptions};
    use crate::storage::{S3Config, S3Limits};
    use crate::test_support::{runtime, serve_directory};

    let served = tempfile::tempdir().unwrap();
    let mut random = rng(0x9ee2_57ea);
    let q = query();

    let build_named = |name: &str, count: usize, planted: bool, random: &mut rand::rngs::StdRng| {
        let inputs: Vec<EntryInput> = (0..count)
            .map(|index| {
                let mut seq = random_bases(random, 20_000);
                if planted {
                    let copy = with_substitutions(random, &q, 0.99);
                    seq.splice(6_000..6_000 + QUERY_LENGTH, copy);
                }
                let path = served.path().join(format!("{name}_entry{index}.fa"));
                let mut text = format!(">{name}_contig{index}\n").into_bytes();
                text.extend_from_slice(&seq);
                std::fs::write(&path, text).unwrap();
                EntryInput {
                    name: format!("{name}_entry{index}"),
                    path,
                }
            })
            .collect();
        build_shard(
            &inputs,
            &served.path().join(format!("{name}.jam")),
            &build_options(served.path(), 2),
        )
        .unwrap();
    };

    build_named("coord_light", 2, false, &mut random);
    build_named("peer_heavy", 14, true, &mut random);
    build_named("peer_sibling", 2, false, &mut random);

    let (mock_s3, asked) = serve_directory(served.path());
    let s3 = S3Config::new(
        "local",
        Some(mock_s3.address.as_str()),
        true,
        S3Limits::default(),
        runtime(),
    )
    .unwrap()
    .unsigned();
    let coord_loc = Location::s3("s3://bucket/coord_light.jam", &s3).unwrap();
    let heavy_loc = Location::s3("s3://bucket/peer_heavy.jam", &s3).unwrap();
    let sibling_loc = Location::s3("s3://bucket/peer_sibling.jam", &s3).unwrap();

    let open_served = |name: &str, loc: &Location, threshold: Option<usize>| {
        let mut served = ServedShard::new(
            name.into(),
            Shard::open_with(loc, &ShardOptions::default()).unwrap(),
        )
        .unwrap()
        .with_location(loc.clone());
        if let Some(t) = threshold {
            served = served.with_steal_threshold(t);
        }
        served
    };

    let (expected, coord_served, heavy_served, sibling_served) =
        tokio::task::block_in_place(|| {
            let mut expected = Vec::new();
            for (name, loc) in [
                ("coord_light", &coord_loc),
                ("peer_heavy", &heavy_loc),
                ("peer_sibling", &sibling_loc),
            ] {
                let local = open_served(name, loc, None);
                expected.extend(local_lines(&local));
            }
            expected.sort();
            (
                expected,
                open_served("coord_light", &coord_loc, Some(1)),
                open_served("peer_heavy", &heavy_loc, Some(1)),
                open_served("peer_sibling", &sibling_loc, Some(1)),
            )
        });

    // Skewed peer runs on 2 threads so multiple entries are located concurrently while idle
    // sibling and idle coordinator steal from it.
    let mut heavy_cfg = search_config(2);
    heavy_cfg.threads = 2;
    let heavy_server = Server::new(
        endpoint().await,
        heavy_served,
        Vec::new(),
        heavy_cfg,
        ServerLimits::default(),
    );
    let heavy_router = heavy_server.spawn();

    let sibling_server = Server::new(
        endpoint().await,
        sibling_served,
        Vec::new(),
        search_config(2),
        ServerLimits::default(),
    );
    let sibling_handle = sibling_server.clone();
    let sibling_router = sibling_server.spawn();

    let coordinator_server = Server::new(
        endpoint().await,
        coord_served,
        vec![
            address(heavy_router.endpoint()),
            address(sibling_router.endpoint()),
        ],
        search_config(2),
        ServerLimits::default(),
    );
    let coord_handle = coordinator_server.clone();
    let coordinator_router = coordinator_server.spawn();

    let client = endpoint().await;
    let actual = remote_lines(&client, &coordinator_router, &request(None)).await;
    assert_eq!(actual, expected);
    let total_stolen = sibling_handle.stolen_completed() + coord_handle.stolen_completed();
    assert!(
        total_stolen >= 2,
        "skewed peer shard should offload work to idle sibling ({}) or coordinator ({})",
        sibling_handle.stolen_completed(),
        coord_handle.stolen_completed()
    );

    // Also prove sibling steals directly even when coordinator's general lane is saturated.
    let before_sibling = sibling_handle.stolen_completed();
    let held_coord_general_1 = coord_handle.hold_general_permit().await;
    let held_coord_general_2 = coord_handle.hold_general_permit().await;
    let held_coord_general_3 = coord_handle.hold_general_permit().await;
    // Note: default limits have searches=4 -> 3 general permits + 1 fast permit. Holding all 3
    // general permits forces the small query onto the coordinator's fast lane and causes
    // coordinator local stealing to return BUSY, so the idle sibling must pick up the offers.
    let actual_sibling_only = remote_lines(&client, &coordinator_router, &request(None)).await;
    assert_eq!(actual_sibling_only, expected);
    let sibling_delta = sibling_handle.stolen_completed() - before_sibling;
    assert!(
        sibling_delta >= 2,
        "idle sibling shard should steal directly from skewed peer when coordinator is busy (delta={sibling_delta})"
    );
    drop((
        held_coord_general_1,
        held_coord_general_2,
        held_coord_general_3,
    ));

    // Finally prove zero-loss fallback when BOTH coordinator and sibling refuse steals as BUSY.
    let held_c = [
        coord_handle.hold_general_permit().await,
        coord_handle.hold_general_permit().await,
        coord_handle.hold_general_permit().await,
    ];
    let held_s = [
        sibling_handle.hold_general_permit().await,
        sibling_handle.hold_general_permit().await,
        sibling_handle.hold_general_permit().await,
    ];
    let before_total = sibling_handle.stolen_completed() + coord_handle.stolen_completed();
    let actual_fallback = remote_lines(&client, &coordinator_router, &request(None)).await;
    assert_eq!(actual_fallback, expected);
    assert_eq!(
        sibling_handle.stolen_completed() + coord_handle.stolen_completed(),
        before_total,
        "no steals should run when all idle peers' general lanes are full"
    );
    drop((held_c, held_s));

    let heavy_reads = asked
        .lock()
        .unwrap()
        .iter()
        .filter(|key| *key == "peer_heavy.jamseq")
        .count();
    assert!(
        heavy_reads > 0,
        "expected S3 reads against peer_heavy.jamseq"
    );

    coordinator_router.shutdown().await.unwrap();
    heavy_router.shutdown().await.unwrap();
    sibling_router.shutdown().await.unwrap();
}

/// Every `LimitNote` variant (including all `AlignStageError` limit variants inside `Undecided`)
/// round-trips through `WireLimitNote` and postcard with byte-identical `Display` output.
#[test]
fn wire_limit_note_round_trips_all_variants() {
    use super::protocol::WireLimitNote;
    use crate::align::{AlignmentError, Budgeted};
    use crate::search::{AlignStageError, Limit, LimitNote, Limited};

    let notes = vec![
        LimitNote::Raised {
            entry: "e0".into(),
            first: "the fragments of one entry need 120 bytes or bases, more than the limit of 1"
                .into(),
        },
        LimitNote::Within {
            entry: "e1".into(),
            budget: 4_096,
            limited: Limited {
                limit:
                    "the fragments of one entry need 120 bytes or bases, more than the limit of 65"
                        .into(),
                kept: 0.25,
                left_out_contigs: 2,
            },
        },
        LimitNote::Undecided {
            entry: "e2".into(),
            budget: 0,
            error: AlignStageError::TooLarge {
                what: "the alignment windows of one contig",
                needed: 9_000,
                limit: 1_000,
                kind: Limit::WindowBases,
            },
        },
        LimitNote::Undecided {
            entry: "e3".into(),
            budget: 1024,
            error: AlignStageError::TooLarge {
                what: "the prepared windows of one contig",
                needed: 8_192,
                limit: 512,
                kind: Limit::PreparedBytes,
            },
        },
        LimitNote::Undecided {
            entry: "e4".into(),
            budget: 1024,
            error: AlignStageError::TooLarge {
                what: "the joins of one window",
                needed: 4_096,
                limit: 256,
                kind: Limit::PreparedBytes,
            },
        },
        LimitNote::Undecided {
            entry: "e5".into(),
            budget: 0,
            error: AlignStageError::TooLarge {
                what: "the fragments of one entry",
                needed: 500,
                limit: 64,
                kind: Limit::FragmentBytes,
            },
        },
        LimitNote::Undecided {
            entry: "e6".into(),
            budget: 0,
            error: AlignStageError::Alignment(AlignmentError::MatrixTooLarge {
                cells: 9_000,
                max_cells: 1_000,
            }),
        },
        LimitNote::Undecided {
            entry: "e7".into(),
            budget: 0,
            error: AlignStageError::Alignment(AlignmentError::ChainingBudget(
                Budgeted::PeriodicChains,
                Some(12_345),
            )),
        },
        LimitNote::Undecided {
            entry: "e8".into(),
            budget: 0,
            error: AlignStageError::Alignment(AlignmentError::ChainingBudget(
                Budgeted::MatchStarts,
                Some(6_789),
            )),
        },
        LimitNote::Undecided {
            entry: "e9".into(),
            budget: 0,
            error: AlignStageError::Alignment(AlignmentError::ChainingBudget(
                Budgeted::PeriodicWalks,
                None,
            )),
        },
        LimitNote::Undecided {
            entry: "e10".into(),
            budget: 0,
            error: AlignStageError::Alignment(AlignmentError::ChainingBudget(
                Budgeted::ChainingWork,
                None,
            )),
        },
    ];

    for note in &notes {
        let wire = WireLimitNote::from(note);
        let bytes = postcard::to_allocvec(&wire).unwrap();
        let decoded: WireLimitNote = postcard::from_bytes(&bytes).unwrap();
        let round_tripped = LimitNote::from(decoded);
        assert_eq!(round_tripped.to_string(), note.to_string());
    }
}

/// Verifies that stolen stage-3 entries hitting stage-3 limits preserve `LimitNote`s (`raised`
/// and `limited`), `limited_entries`, and `Summary` output matching local execution.
#[tokio::test(flavor = "multi_thread", worker_threads = 6)]
async fn stolen_entry_preserves_limit_notes_and_summary_error() {
    use crate::index::{Location, ShardOptions};
    use crate::search::{Completion, LimitNote, SearchSummary, Searcher};
    use crate::storage::{S3Config, S3Limits};
    use crate::test_support::{runtime, serve_directory};

    let served = tempfile::tempdir().unwrap();
    let mut random = rng(0x1117_0001);
    let q = query();

    let mut write_shard = |name: &str, copies: usize| {
        let inputs: Vec<EntryInput> = (0..copies)
            .map(|i| {
                let contig = [
                    random_bases(&mut random, 4_000),
                    q.clone(),
                    random_bases(&mut random, 4_000),
                ]
                .concat();
                let path = served.path().join(format!("{name}_e{i}.fa"));
                std::fs::write(&path, [b">c\n".as_slice(), &contig, b"\n"].concat()).unwrap();
                EntryInput {
                    name: format!("{name}_e{i}"),
                    path,
                }
            })
            .collect();
        build_shard(
            &inputs,
            &served.path().join(format!("{name}.jam")),
            &build_options(served.path(), 2),
        )
        .unwrap();
    };
    write_shard("heavy", 8);
    write_shard("light", 1);

    let (mock_s3, _) = serve_directory(served.path());
    let s3 = S3Config::new(
        "local",
        Some(mock_s3.address.as_str()),
        true,
        S3Limits::default(),
        runtime(),
    )
    .unwrap()
    .unsigned();
    let heavy_loc = Location::s3("s3://bucket/heavy.jam", &s3).unwrap();
    let light_loc = Location::s3("s3://bucket/light.jam", &s3).unwrap();

    // 1. Direct `Searcher::align_remote_entry` preserves `Raised` and `Within` notes cleanly.
    let (raised_notes, within_notes) = tokio::task::block_in_place(|| {
        let shard = Shard::open_with(&heavy_loc, &ShardOptions::default()).unwrap();
        let mut locate_cfg = search_config(1);
        locate_cfg.last_stage = SearchStage::Locate;
        let searcher = Searcher::new(&shard).unwrap();
        let (tx, rx) = std::sync::mpsc::sync_channel(64);
        let stop = AtomicBool::new(false);
        let control = SearchControl {
            deadline: None,
            stop: &stop,
        };
        let _ = searcher
            .search(&q, false, &locate_cfg, control, &tx)
            .unwrap();
        drop(tx);
        let located = rx
            .into_iter()
            .find_map(|event| match event {
                crate::search::EntryEvent::Located(loc, _) => Some(loc),
                _ => None,
            })
            .expect("located entry");
        let packed = shard.packed(located.entry).unwrap();

        let mut raise_cfg = search_config(1);
        raise_cfg.align.memory_budget = raise_cfg.align.footprint(rayon::current_num_threads());
        raise_cfg.align.max_fragment_bytes = 1;
        let prepared = Searcher::prepare_remote_query(&q, false, &raise_cfg.align).unwrap();
        let (_, _, incomplete_raise, raised, limited_raise) = searcher
            .align_remote_entry(
                &packed, &prepared, &located, "heavy_e0", &raise_cfg, control,
            )
            .unwrap();
        assert!(!incomplete_raise);
        assert!(limited_raise.is_empty());

        let mut within_cfg = search_config(1);
        within_cfg.align.max_fragment_bytes = 1;
        within_cfg.align.memory_budget = 0;
        let (_, work_within, incomplete_within, raised_within, limited_within) = searcher
            .align_remote_entry(
                &packed,
                &prepared,
                &located,
                "heavy_e0",
                &within_cfg,
                control,
            )
            .unwrap();
        assert!(!incomplete_within);
        assert_eq!(work_within.limited_entries, 1);
        assert!(raised_within.is_empty());
        (raised, limited_within)
    });
    assert_eq!(raised_notes.len(), 1);
    assert!(
        matches!(&raised_notes[0], LimitNote::Raised { entry, .. } if entry == "heavy_e0"),
        "{raised_notes:?}"
    );
    assert_eq!(within_notes.len(), 1);
    assert!(
        matches!(&within_notes[0], LimitNote::Within { entry, budget: 0, .. } if entry == "heavy_e0"),
        "{within_notes:?}"
    );

    // 2. End-to-end cluster stealing with tight `max_fragment_bytes = 1, memory_budget = 0`:
    // both coordinator-stolen and peer-stolen entries preserve `limited_entries` and match local.
    let mut limited_cfg = search_config(1);
    limited_cfg.align.max_fragment_bytes = 1;
    limited_cfg.align.memory_budget = 0;

    let (expected_lines, heavy_served, light_served) = tokio::task::block_in_place(|| {
        let open = |name: &str, loc: &Location, threshold: Option<usize>| {
            let mut served = ServedShard::new(
                name.into(),
                Shard::open_with(loc, &ShardOptions::default()).unwrap(),
            )
            .unwrap()
            .with_location(loc.clone());
            if let Some(t) = threshold {
                served = served.with_steal_threshold(t);
            }
            served
        };
        let mut expected = Vec::new();
        for (name, loc) in [("heavy", &heavy_loc), ("light", &light_loc)] {
            let shard = open(name, loc, None);
            let (tx, mut rx) = tokio::sync::mpsc::channel(64);
            let stop = AtomicBool::new(false);
            let control = SearchControl {
                deadline: None,
                stop: &stop,
            };
            shard.search(&request(None), &limited_cfg, control, &tx);
            drop(tx);
            while let Some(reply) = rx.blocking_recv() {
                expected.push(line(reply));
            }
        }
        expected.sort();
        (
            expected,
            open("heavy", &heavy_loc, Some(1)),
            open("light", &light_loc, Some(1)),
        )
    });

    let heavy_server = Server::new(
        endpoint().await,
        heavy_served,
        Vec::new(),
        limited_cfg,
        ServerLimits::default(),
    );
    let heavy_router = heavy_server.spawn();

    let coordinator_server = Server::new(
        endpoint().await,
        light_served,
        vec![address(heavy_router.endpoint())],
        limited_cfg,
        ServerLimits::default(),
    );
    let coord_handle = coordinator_server.clone();
    let coordinator_router = coordinator_server.spawn();

    let client = endpoint().await;
    let actual_lines = remote_lines(&client, &coordinator_router, &request(None)).await;
    assert_eq!(actual_lines, expected_lines);
    assert!(
        coord_handle.stolen_completed() >= 2,
        "coordinator should have stolen limited entries from heavy peer (got {})",
        coord_handle.stolen_completed()
    );

    // 3. Verify `Summary.error` reflects propagated `LimitNote::Undecided` on `ResourceIncomplete`.
    let fake_summary = SearchSummary {
        query_length: q.len() as u64,
        seed_mismatches: 0,
        completion: Completion::ResourceIncomplete,
        sketch: Default::default(),
        locate: Default::default(),
        align: Default::default(),
        times: Default::default(),
        raised: Vec::new(),
        limited: vec![LimitNote::Undecided {
            entry: "heavy_e0".into(),
            budget: 0,
            error: crate::search::AlignStageError::TooLarge {
                what: "the alignment windows of one contig",
                needed: 9_000,
                limit: 1,
                kind: crate::search::Limit::WindowBases,
            },
        }],
    };
    let summary_record = Record::summary("q", &fake_summary);
    let Record::Summary(summary) = summary_record else {
        panic!("expected summary record");
    };
    assert_eq!(summary.status, crate::report::Status::Incomplete);
    assert_eq!(summary.reason, Some(crate::report::Reason::ResourceLimit));
    assert!(
        summary
            .error
            .as_deref()
            .is_some_and(|msg| msg.contains("heavy_e0") && msg.contains("was not decided")),
        "{summary:?}"
    );

    coordinator_router.shutdown().await.unwrap();
    heavy_router.shutdown().await.unwrap();
}

/// Verifies that dropping the client search stream mid-search or expiring a short deadline
/// promptly cancels cluster-wide work stealing and frees server places/lanes without hanging.
#[tokio::test(flavor = "multi_thread", worker_threads = 6)]
async fn disconnect_and_deadline_cancel_cluster_stealing_promptly() {
    use crate::index::{Location, ShardOptions};
    use crate::storage::{S3Config, S3Limits};
    use crate::test_support::{runtime, serve_directory};

    let served = tempfile::tempdir().unwrap();
    let mut random = rng(0xca0c_e101);
    let q = query();

    let mut write_shard = |name: &str, copies: usize| {
        let inputs: Vec<EntryInput> = (0..copies)
            .map(|i| {
                let contig = [
                    random_bases(&mut random, 4_000),
                    q.clone(),
                    random_bases(&mut random, 4_000),
                ]
                .concat();
                let path = served.path().join(format!("{name}_e{i}.fa"));
                std::fs::write(&path, [b">c\n".as_slice(), &contig, b"\n"].concat()).unwrap();
                EntryInput {
                    name: format!("{name}_e{i}"),
                    path,
                }
            })
            .collect();
        build_shard(
            &inputs,
            &served.path().join(format!("{name}.jam")),
            &build_options(served.path(), 2),
        )
        .unwrap();
    };
    write_shard("coord", 1);
    write_shard("peer_heavy", 12);
    write_shard("peer_idle", 1);

    let (mock_s3, _) = serve_directory(served.path());
    let s3 = S3Config::new(
        "local",
        Some(mock_s3.address.as_str()),
        true,
        S3Limits::default(),
        runtime(),
    )
    .unwrap()
    .unsigned();
    let coord_loc = Location::s3("s3://bucket/coord.jam", &s3).unwrap();
    let heavy_loc = Location::s3("s3://bucket/peer_heavy.jam", &s3).unwrap();
    let idle_loc = Location::s3("s3://bucket/peer_idle.jam", &s3).unwrap();

    let (coord_served, heavy_served, idle_served) = tokio::task::block_in_place(|| {
        let open = |name: &str, loc: &Location| {
            ServedShard::new(
                name.into(),
                Shard::open_with(loc, &ShardOptions::default()).unwrap(),
            )
            .unwrap()
            .with_location(loc.clone())
            .with_steal_threshold(1)
        };
        (
            open("coord", &coord_loc),
            open("peer_heavy", &heavy_loc),
            open("peer_idle", &idle_loc),
        )
    });

    let heavy_router = Server::new(
        endpoint().await,
        heavy_served,
        Vec::new(),
        search_config(2),
        ServerLimits::default(),
    )
    .spawn();
    let idle_router = Server::new(
        endpoint().await,
        idle_served,
        Vec::new(),
        search_config(2),
        ServerLimits::default(),
    )
    .spawn();
    let coord_router = Server::new(
        endpoint().await,
        coord_served,
        vec![
            address(heavy_router.endpoint()),
            address(idle_router.endpoint()),
        ],
        search_config(2),
        ServerLimits {
            searches: 1,
            queue: 0,
        },
    )
    .spawn();

    let client = endpoint().await;
    // 1. Drop client stream after receiving the first message; coordinator must cancel peer
    // relays and in-flight steals and free its single search slot promptly.
    let mut answer = search(&client, address(coord_router.endpoint()), &request(None))
        .await
        .unwrap();
    let _ = answer.next().await;
    drop(answer);

    // Retry briefly for QUIC close + blocking unwind; must free well under 2 seconds.
    let started = std::time::Instant::now();
    let mut recovered = false;
    while started.elapsed() < Duration::from_secs(2) {
        match search(&client, address(coord_router.endpoint()), &request(None)).await {
            Ok(mut follow_up) => {
                let mut records = Vec::new();
                let mut busy = false;
                while let Some(item) = follow_up.next().await.transpose() {
                    match item {
                        Ok(record) => records.push(record),
                        Err(ServiceError::Refused(_)) => {
                            busy = true;
                            break;
                        }
                        Err(err) => panic!("unexpected follow-up error: {err}"),
                    }
                }
                if !busy && !records.is_empty() {
                    recovered = true;
                    break;
                }
            }
            Err(ServiceError::Refused(_)) => {}
            Err(err) => panic!("unexpected follow-up connect error: {err}"),
        }
        tokio::time::sleep(Duration::from_millis(25)).await;
    }
    assert!(
        recovered,
        "coordinator failed to cancel and free capacity promptly after client disconnect"
    );

    // 2. Tiny deadline completes promptly (never hangs past deadline + PEER_GRACE).
    let deadline_start = std::time::Instant::now();
    let _ = remote_lines(&client, &coord_router, &request(Some(10))).await;
    assert!(
        deadline_start.elapsed() < Duration::from_secs(3),
        "short-deadline cluster stealing search took {:?}",
        deadline_start.elapsed()
    );

    coord_router.shutdown().await.unwrap();
    heavy_router.shutdown().await.unwrap();
    idle_router.shutdown().await.unwrap();
}

/// Verifies receiver-side enforcement on `AlignTask` (oversize query bases and amplified empty
/// contig window counts refused cleanly) and coordinator handling of corrupt/oversize
/// `Reply::StealOffer` frames from a rogue peer without hanging or detaching tasks.
#[tokio::test(flavor = "multi_thread", worker_threads = 4)]
async fn oversize_align_task_and_corrupt_steal_offer_rejected_cleanly() {
    use super::protocol::{
        ALPN, AlignReply, AlignTask, MAX_MESSAGE_BYTES, MAX_STEAL_OFFER_BYTES,
        MAX_STEAL_OFFER_RANGES, framed, receive, send_raw,
    };
    use iroh::endpoint::Connection;
    use iroh::protocol::{AcceptError, ProtocolHandler, Router};
    use tokio_util::bytes::Bytes;

    let directory = tempfile::tempdir().unwrap();
    let local_shard = build(directory.path(), "alpha", 17);
    let server = Server::new(
        endpoint().await,
        local_shard,
        Vec::new(),
        search_config(2),
        ServerLimits::default(),
    );
    let server_handle = server.clone();
    let router = server.spawn();
    let addr = address(router.endpoint());
    let client = endpoint().await;
    let pool = PeerPool::new();

    // 1. Oversize AlignTask with too many empty contig entries (> MAX_STEAL_OFFER_RANGES):
    // rejected DURING serde deserialization over QUIC (never materializes > MAX_STEAL_OFFER_RANGES
    // elements) and also refused cleanly by in-process `execute_local_steal` as defense in depth.
    let amplified_task = AlignTask {
        shard: "alpha".into(),
        query_name: "q".into(),
        bases: query(),
        circular: false,
        settings: super::SearchSettings::of(&search_config(2)),
        deadline_ms: Some(5_000),
        entry: 0,
        entry_name: "e0".into(),
        coverage_bound: 1_000,
        containment_estimate: 1.0,
        sequence_location: "s3://bucket/alpha.jamseq".into(),
        etag: "test".into(),
        sequence_file_bytes: 1_000,
        sequence_meta: 0..72,
        sequence_offset: 0,
        sequence_bytes: 100,
        sequence_table_bytes: 0,
        alignment_windows: (0..=MAX_STEAL_OFFER_RANGES)
            .map(|_| (0u32, Vec::new()))
            .collect(),
    };
    let wire_bytes = postcard::to_allocvec(&WireRequest::Align(amplified_task.clone())).unwrap();
    assert!(
        postcard::from_bytes::<WireRequest>(&wire_bytes).is_err(),
        "amplified AlignTask must fail during serde deserialization"
    );
    let quic_result = pool
        .align_task(&client, addr.clone(), &amplified_task)
        .await;
    assert!(
        quic_result.is_err(),
        "server should reject amplified AlignTask during wire decode: {quic_result:?}"
    );
    let local_reply = server_handle
        .execute_local_steal(amplified_task.clone())
        .await;
    assert!(
        matches!(local_reply, AlignReply::Refused { ref reason } if reason.contains("alignment windows")),
        "{local_reply:?}"
    );

    // 2. Oversize AlignTask with bases > MAX_MESSAGE_BYTES / 2 is refused cleanly.
    let huge_bases_task = AlignTask {
        bases: vec![b'A'; MAX_MESSAGE_BYTES / 2 + 1],
        alignment_windows: Vec::new(),
        ..amplified_task
    };
    let reply = pool
        .align_task(&client, addr, &huge_bases_task)
        .await
        .unwrap();
    assert!(
        matches!(reply, AlignReply::Refused { ref reason } if reason.contains("query bases")),
        "{reply:?}"
    );

    router.shutdown().await.unwrap();

    // 3. Rogue peer sending corrupt, oversize, and non-canonical varint (`[0x88, 0x00, ...]`)
    // `StealOffer` frames on a `PeerSearch` stream: coordinator rejects them immediately (without
    // decoding unknown/non-canonical discriminants or >MAX_STEAL_OFFER_BYTES frames) and returns a
    // failed summary for the peer cleanly without hanging or detaching `writer_task`.
    #[derive(Clone, Debug)]
    struct RoguePeer {
        payload: Bytes,
    }

    impl ProtocolHandler for RoguePeer {
        async fn accept(&self, connection: Connection) -> Result<(), AcceptError> {
            while let Ok((send_half, recv_half)) = connection.accept_bi().await {
                let payload = self.payload.clone();
                tokio::spawn(async move {
                    let (mut writer, mut reader) = framed(send_half, recv_half);
                    let _ = receive::<WireRequest>(&mut reader).await;
                    let _ = send_raw(&mut writer, payload).await;
                    let _ = writer.get_mut().finish();
                });
            }
            Ok(())
        }
    }

    let valid_offer = StealOffer {
        offer_id: 1,
        shard: "rogue".into(),
        entry: 0,
        entry_name: "e0".into(),
        coverage_bound: 100,
        containment_estimate: 1.0,
        sequence_location: "s3://bucket/rogue.jamseq".into(),
        etag: "test".into(),
        sequence_file_bytes: 1_000,
        sequence_meta: 0..72,
        sequence_offset: 0,
        sequence_bytes: 100,
        sequence_table_bytes: 0,
        alignment_windows: Vec::new(),
    };
    let canonical_offer_bytes =
        postcard::to_allocvec(&Reply::StealOffer(Box::new(valid_offer))).unwrap();
    assert_eq!(canonical_offer_bytes[0], 8);
    // Replace single-byte varint `8` with non-canonical 2-byte varint `[0x88, 0x00]`: postcard
    // would decode this as Reply::StealOffer, so `Answer::next_raw` must reject it as Unknown
    // before decoding.
    let mut non_canonical_offer = Vec::with_capacity(canonical_offer_bytes.len() + 1);
    non_canonical_offer.extend_from_slice(&[0x88, 0x00]);
    non_canonical_offer.extend_from_slice(&canonical_offer_bytes[1..]);
    assert!(matches!(
        postcard::from_bytes::<Reply>(&non_canonical_offer),
        Ok(Reply::StealOffer(_))
    ));

    for (label, payload) in [
        ("corrupt", Bytes::from_static(&[8u8, 0xff, 0xff, 0xff])),
        ("oversize", {
            let mut raw = vec![0u8; MAX_STEAL_OFFER_BYTES + 16];
            raw[0] = 8; // Reply::StealOffer discriminant
            Bytes::from(raw)
        }),
        ("non_canonical", Bytes::from(non_canonical_offer)),
    ] {
        let rogue_ep = endpoint().await;
        let rogue_router = Router::builder(rogue_ep)
            .accept(ALPN, RoguePeer { payload })
            .spawn();
        let coord_shard = build(directory.path(), &format!("coord_{label}"), 23);
        let coord_router = Server::new(
            endpoint().await,
            coord_shard,
            vec![address(rogue_router.endpoint())],
            search_config(2),
            ServerLimits::default(),
        )
        .spawn();

        let started = std::time::Instant::now();
        let lines = remote_lines(&client, &coord_router, &request(Some(5_000))).await;
        assert!(
            started.elapsed() < Duration::from_secs(3),
            "rogue peer ({label}) should fail promptly, took {:?}",
            started.elapsed()
        );
        // Coordinator's own shard still succeeds, while the rogue peer produces a failed summary.
        assert!(confirms(&lines, &format!("coord_{label}")), "{lines:?}");
        assert!(
            lines
                .iter()
                .any(|l| l.contains("\"status\":\"failed\"")
                    && !l.contains(&format!("coord_{label}"))),
            "expected failed summary for rogue peer ({label}): {lines:?}"
        );

        coord_router.shutdown().await.unwrap();
        rogue_router.shutdown().await.unwrap();
    }
}
