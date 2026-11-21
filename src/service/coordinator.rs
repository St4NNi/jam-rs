//! The coordinator: one search on the own shard and on every peer at once, messages forwarded
//! as they arrive; a failed or slow peer becomes a failed summary of its shard alone.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::ServiceError;
use super::client::PeerPool;
use super::protocol::{
    AlignReply, AlignTask, MAX_MESSAGE_BYTES, OutboundFrame, RawReplyKind, Reply, SearchRequest,
};
use super::server::{ActiveGuard, BUSY};
use super::shard::ServedShard;
use crate::index::Shard;
use crate::report::Dropped;
use crate::search::{AlignStageWork, LocatedEntry, SearchConfig, SearchControl, SearchStage};
use crate::storage::lock;
use iroh::{Endpoint, EndpointAddr};
use std::collections::VecDeque;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};
use tokio::sync::OwnedSemaphorePermit;
use tokio::sync::mpsc;

/// How long a peer may answer past the deadline before its shard counts as failed.
pub const PEER_GRACE: Duration = Duration::from_secs(5);

/// How long connecting to a peer may take; inside one cluster it takes milliseconds.
pub const PEER_CONNECT: Duration = Duration::from_secs(5);

/// Upper bound on waiting for a single stolen stage-3 alignment task; on timeout the coordinator
/// falls back to local alignment.
const STEAL_TIMEOUT: Duration = Duration::from_secs(30);

/// Brief backoff before re-trying a peer that returned a transient `BUSY` refusal to a stolen
/// alignment task, avoiding spin-hammering while never permanently dropping the peer.
const BUSY_BACKOFF: Duration = Duration::from_millis(50);

/// Owned server capacity guards held inside the blocking local search until compute stops even if
/// the client disconnects early.
pub(super) struct RunningGuards {
    pub _place: OwnedSemaphorePermit,
    pub _lane: OwnedSemaphorePermit,
    pub _active: ActiveGuard,
}

/// Peers that finished their own shard search cleanly and are available to steal stage-3 entries
/// from the coordinator's shard when its backlog is deep.
#[derive(Default)]
struct IdlePeers {
    queue: Mutex<VecDeque<(EndpointAddr, Option<Instant>)>>,
}

impl IdlePeers {
    fn push(&self, peer: EndpointAddr) {
        lock(&self.queue).push_back((peer, None));
    }

    fn push_backoff(&self, peer: EndpointAddr, delay: Duration) {
        lock(&self.queue).push_back((peer, Some(Instant::now() + delay)));
    }

    fn pop(&self) -> Option<EndpointAddr> {
        let mut queue = lock(&self.queue);
        let now = Instant::now();
        let pos = queue
            .iter()
            .position(|(_, ready_at)| ready_at.is_none_or(|t| now >= t))?;
        queue.remove(pos).map(|(addr, _)| addr)
    }
}

/// One search as a server runs it.
pub struct ShardSearch {
    /// The request as the client sent it.
    pub request: SearchRequest,
    /// The server's settings with the client's choices in place.
    pub config: SearchConfig,
    /// Optional dedicated Rayon pool (e.g. fast lane) for the local search.
    pub pool: Option<Arc<rayon::ThreadPool>>,
    /// When the search stops, from the request's deadline.
    pub deadline: Option<Instant>,
    /// Set when the client left; the own shard's search then ends.
    pub stop: Arc<AtomicBool>,
}

/// The shards one search runs on: the own shard and, unless the request is local only, every
/// peer, dialled through `endpoint` and `peer_pool`.
pub struct Shards<'a> {
    /// The endpoint that dials the peers.
    pub endpoint: &'a Endpoint,
    /// Persistent QUIC connections to peers.
    pub peer_pool: &'a Arc<PeerPool>,
    /// The shard of this server.
    pub own: &'a Arc<ServedShard>,
    /// The servers of the other shards.
    pub peers: &'a [EndpointAddr],
}

/// Starts the search on every shard. Each task holds a clone of `replies`, so the channel closes
/// once every shard has sent its summary. `guards` are held until the own shard's search stops.
pub(super) fn start(
    shards: &Shards<'_>,
    search: &Arc<ShardSearch>,
    replies: &mpsc::Sender<OutboundFrame>,
    guards: RunningGuards,
) {
    let peers = if search.request.local_only {
        &[]
    } else {
        shards.peers
    };
    let idle_peers = Arc::new(IdlePeers::default());
    for peer in peers {
        let (endpoint, pool, peer) = (
            shards.endpoint.clone(),
            Arc::clone(shards.peer_pool),
            peer.clone(),
        );
        let (search, replies, idle) = (search.clone(), replies.clone(), Arc::clone(&idle_peers));
        tokio::spawn(async move {
            forward_peer(&endpoint, &pool, peer, &search, &replies, &idle).await
        });
    }
    let handle = tokio::runtime::Handle::current();
    let (shard, search, replies) = (shards.own.clone(), search.clone(), replies.clone());
    let (endpoint, peer_pool) = (shards.endpoint.clone(), Arc::clone(shards.peer_pool));
    let can_steal =
        !peers.is_empty() && shard.can_steal() && search.config.last_stage == SearchStage::Align;
    tokio::task::spawn_blocking(move || {
        let _guards = guards;
        let control = SearchControl {
            deadline: search.deadline,
            stop: &search.stop,
        };
        let stealer = |active_shard: &Shard,
                       located: &LocatedEntry,
                       backlog: usize|
         -> Option<(AlignStageWork, bool)> {
            steal_entry(
                &handle,
                &endpoint,
                &peer_pool,
                &shard,
                active_shard,
                &search,
                &replies,
                &idle_peers,
                located,
                backlog,
            )
        };
        let stealer_ref: Option<&super::shard::Stage3Stealer<'_>> =
            can_steal.then_some(&stealer as &super::shard::Stage3Stealer<'_>);
        shard.search_frames_with_stealer(
            &search.request,
            &search.config,
            search.pool.as_deref(),
            stealer_ref,
            control,
            &replies,
        );
    });
}

/// Attempts to steal stage-3 alignment for `located` onto an idle peer. Returns `None` on any
/// refusal, error, or lack of idle peer so the owning shard falls back locally with zero loss.
#[allow(clippy::too_many_arguments)]
fn steal_entry(
    handle: &tokio::runtime::Handle,
    endpoint: &Endpoint,
    peer_pool: &PeerPool,
    shard: &ServedShard,
    active_shard: &Shard,
    search: &ShardSearch,
    replies: &mpsc::Sender<OutboundFrame>,
    idle_peers: &IdlePeers,
    located: &LocatedEntry,
    backlog: usize,
) -> Option<(AlignStageWork, bool)> {
    if backlog < shard.steal_threshold() || search.stop.load(Ordering::Relaxed) {
        return None;
    }
    let peer = idle_peers.pop()?;
    let target = match shard.sequence_target(active_shard, located.entry) {
        Some(target) => target,
        None => {
            idle_peers.push(peer);
            return None;
        }
    };
    if search.request.bases.len() + target.contig_table_bytes.len() > MAX_MESSAGE_BYTES / 2 {
        idle_peers.push(peer);
        return None;
    }
    let cap = Instant::now() + STEAL_TIMEOUT;
    let wait_until = search.deadline.map_or(cap, |deadline| deadline.min(cap));
    let left = wait_until.saturating_duration_since(Instant::now());
    let deadline_ms = Some(u64::try_from(left.as_millis()).unwrap_or(u64::MAX));
    let task = AlignTask {
        shard: shard.name().to_string(),
        query_name: search.request.query_name.clone(),
        bases: search.request.bases.clone(),
        circular: search.request.circular,
        settings: search.request.settings.clone(),
        deadline_ms,
        entry: located.entry,
        entry_name: target.entry_name.clone(),
        coverage_bound: located.coverage_bound,
        containment_estimate: located.containment_estimate,
        sequence_location: target.location,
        sequence_file_bytes: target.file_bytes,
        sequence_offset: target.offset,
        sequence_bytes: target.bytes,
        contig_table_bytes: target.contig_table_bytes,
        alignment_windows: located
            .alignment_windows
            .iter()
            .map(|window| {
                (
                    window.contig,
                    window.ranges.iter().map(|r| (r.start, r.end)).collect(),
                )
            })
            .collect(),
    };
    let reply = handle.block_on(within(
        Some(wait_until),
        peer_pool.align_task(endpoint, peer.clone(), &task),
    ));
    match reply {
        Ok(AlignReply::Completed(done)) => {
            idle_peers.push(peer);
            if let Some(record) = done.confirmed {
                let frame = OutboundFrame::Message(Reply::Confirmed {
                    shard: shard.name().to_string(),
                    record,
                });
                if replies.blocking_send(frame).is_err() {
                    search.stop.store(true, Ordering::Relaxed);
                }
            } else if let Some(reason) = done.dropped
                && search.request.include_debug
            {
                let frame = OutboundFrame::Message(Reply::Dropped {
                    shard: shard.name().to_string(),
                    record: Dropped {
                        query: search.request.query_name.clone(),
                        entry: target.entry_name,
                        stage: SearchStage::Align,
                        reason,
                    },
                });
                if replies.blocking_send(frame).is_err() {
                    search.stop.store(true, Ordering::Relaxed);
                }
            }
            Some((done.work, done.resource_incomplete))
        }
        Ok(AlignReply::Refused { reason }) => {
            if reason == BUSY {
                idle_peers.push_backoff(peer, BUSY_BACKOFF);
            }
            None
        }
        Err(_) => None,
    }
}

/// Forwards the raw postcard frames of one peer. A peer that fails before its summary gets a
/// failed summary, named by its node id. A peer that finishes cleanly joins `idle_peers`.
async fn forward_peer(
    endpoint: &Endpoint,
    peer_pool: &PeerPool,
    peer: EndpointAddr,
    search: &ShardSearch,
    replies: &mpsc::Sender<OutboundFrame>,
    idle_peers: &IdlePeers,
) {
    let id = peer.id;
    match relay(endpoint, peer_pool, peer.clone(), search, replies).await {
        Ok(()) => {
            if !search.stop.load(Ordering::Relaxed) {
                idle_peers.push(peer);
            }
        }
        Err(source) => {
            let error = ServiceError::Peer {
                peer: id,
                source: Box::new(source),
            };
            let failed = Reply::failed(id.to_string(), &search.request, &error);
            // A closed channel means the client left.
            let _ = replies.send(OutboundFrame::Message(failed)).await;
        }
    }
}

/// Sends the search to `peer` over `peer_pool` and forwards its raw postcard frames verbatim
/// without decode and re-encode. Retries once on a half-open dead pooled connection if the first
/// frame fails with a transport error before any reply is forwarded.
async fn relay(
    endpoint: &Endpoint,
    peer_pool: &PeerPool,
    peer: EndpointAddr,
    search: &ShardSearch,
    replies: &mpsc::Sender<OutboundFrame>,
) -> Result<(), ServiceError> {
    let limit = search.deadline.map(|deadline| deadline + PEER_GRACE);
    let mut request = search.request.clone();
    request.local_only = true;
    let mut retried = false;
    loop {
        request.deadline_ms = search.deadline.map(|deadline| {
            let left = deadline.saturating_duration_since(Instant::now());
            u64::try_from(left.as_millis()).unwrap_or(u64::MAX)
        });
        let connected = Instant::now() + PEER_CONNECT;
        let connect_limit = limit.map_or(connected, |limit| limit.min(connected));
        let connect = peer_pool.search(endpoint, peer.clone(), &request);
        let mut answer = within(Some(connect_limit), connect).await?;
        let mut summarized = false;
        let mut received_any = false;
        let retry_dead = loop {
            match within(limit, answer.next_raw()).await {
                Ok(Some((kind, frame))) => {
                    received_any = true;
                    summarized |= kind == RawReplyKind::Summary;
                    if replies.send(OutboundFrame::Raw(frame)).await.is_err() {
                        return Ok(());
                    }
                }
                Ok(None) => return Ok(()),
                Err(_) if summarized => return Ok(()),
                Err(error)
                    if !received_any
                        && !retried
                        && !matches!(
                            error,
                            ServiceError::Refused(_) | ServiceError::Timeout(_)
                        ) =>
                {
                    peer_pool.drop_if_same(peer.id, answer.connection()).await;
                    break true;
                }
                Err(error) => return Err(error),
            }
        };
        if retry_dead {
            retried = true;
            continue;
        }
        return Ok(());
    }
}

/// Runs `work`, failing with `Timeout` when it is not done by `limit`.
async fn within<T>(
    limit: Option<Instant>,
    work: impl Future<Output = Result<T, ServiceError>>,
) -> Result<T, ServiceError> {
    match limit {
        Some(limit) => tokio::time::timeout_at(limit.into(), work).await?,
        None => work.await,
    }
}
