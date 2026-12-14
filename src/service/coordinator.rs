//! The coordinator: one search on the own shard and on every peer at once, messages forwarded
//! as they arrive, with cluster-wide stage-3 work stealing across both coordinator and peer
//! shards; a failed or slow peer becomes a failed summary of its shard alone.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::ServiceError;
use super::client::PeerPool;
use super::protocol::{
    AlignReply, AlignTask, MAX_MESSAGE_BYTES, MAX_STEAL_OFFER_BYTES, MAX_STEAL_OFFER_RANGES,
    OutboundFrame, PeerCommand, RawReplyKind, Reply, SearchRequest, StealOffer, StealOutcome,
    alignment_windows_within_limits, send,
};
use super::server::{ActiveGuard, BUSY, Server};
use super::shard::ServedShard;
use crate::FastMap;
use crate::index::Shard;
use crate::report::Dropped;
use crate::search::{
    AlignStageWork, ContigWindows, LimitNote, LocatedEntry, SearchConfig, SearchControl,
    SearchStage,
};
use crate::storage::lock;
use iroh::{Endpoint, EndpointAddr};
use std::collections::VecDeque;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};
use tokio::sync::{OwnedSemaphorePermit, mpsc, watch};
use tokio::task::JoinSet;

/// How long a peer may answer past the deadline before its shard counts as failed.
pub const PEER_GRACE: Duration = Duration::from_secs(5);

/// How long connecting to a peer may take; inside one cluster it takes milliseconds.
pub const PEER_CONNECT: Duration = Duration::from_secs(5);

/// Upper bound on waiting for a single stolen stage-3 alignment task; on timeout the coordinator
/// cancels the remote task and declines the offer so the owning shard aligns locally.
const STEAL_TIMEOUT: Duration = Duration::from_secs(30);

/// Brief backoff before re-trying a worker that returned a transient `BUSY` refusal to a stolen
/// alignment task, avoiding spin-hammering while never permanently dropping the worker.
const BUSY_BACKOFF: Duration = Duration::from_millis(50);

/// Backoff before re-trying a worker after a timeout or transport error so healthy workers are
/// never leaked while slow or dead peers are not hammered continuously.
const ERROR_BACKOFF: Duration = Duration::from_millis(200);

/// Bounded grace window for flushing the peer command stream FIN on normal completion before
/// aborting the writer task, preventing stalled/blackholed peers from hanging past `PEER_GRACE`.
const WRITER_FLUSH_GRACE: Duration = Duration::from_millis(500);

/// Checks that `windows` stays within `MAX_STEAL_OFFER_RANGES` both in contig entry count and
/// in overflow-safe total range count.
fn located_windows_within_limits(windows: &[ContigWindows]) -> bool {
    if windows.len() > MAX_STEAL_OFFER_RANGES {
        return false;
    }
    windows
        .iter()
        .try_fold(0usize, |acc, window| {
            let next = acc.checked_add(window.ranges.len())?;
            (next <= MAX_STEAL_OFFER_RANGES).then_some(next)
        })
        .is_some()
}

/// Conservative upper bound on the postcard-encoded size of `offer` in bytes (each contig header
/// varint pair is <= 10 B, each `(u64, u64)` range is <= 20 B, fixed fields <= 128 B). Avoids
/// serializing normal small offers in `steal_own_entry` just to measure their size.
fn max_encoded_offer_bytes(offer: &StealOffer) -> Option<usize> {
    let fixed = 128usize
        .checked_add(offer.shard.len())?
        .checked_add(offer.entry_name.len())?
        .checked_add(offer.sequence_location.len())?
        .checked_add(offer.etag.len())?;
    offer
        .alignment_windows
        .iter()
        .try_fold(fixed, |acc, (_, ranges)| {
            let range_bytes = ranges.len().checked_mul(20)?;
            acc.checked_add(10)?.checked_add(range_bytes)
        })
}

/// Aborts a spawned Tokio task on drop unless explicitly disarmed after graceful completion,
/// guaranteeing `writer_task` can never be detached on any return path (`?`, error, cancel).
struct AbortOnDrop(Option<tokio::task::JoinHandle<()>>);

impl AbortOnDrop {
    fn new(handle: tokio::task::JoinHandle<()>) -> Self {
        Self(Some(handle))
    }

    async fn finish_within(mut self, grace: Duration) {
        if let Some(handle) = self.0.as_mut()
            && tokio::time::timeout(grace, handle).await.is_ok()
        {
            self.0 = None;
        }
        // On timeout or mid-await cancellation, `self.0` stays `Some` so `Drop` aborts it.
    }
}

impl Drop for AbortOnDrop {
    fn drop(&mut self) {
        if let Some(handle) = self.0.take() {
            handle.abort();
        }
    }
}

/// Enforces `MAX_STEAL_OFFER_BYTES` before decoding `frame`, decodes via postcard (whose custom
/// `deserialize_bounded_windows` enforces `MAX_STEAL_OFFER_RANGES` during decode without
/// allocating oversized vectors), and re-checks limits as defense in depth.
fn decode_checked_steal_offer(frame: &[u8]) -> Result<Option<Box<StealOffer>>, ServiceError> {
    if frame.len() > MAX_STEAL_OFFER_BYTES {
        return Err(ServiceError::Io(std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            format!(
                "steal offer frame exceeds limit ({} > {MAX_STEAL_OFFER_BYTES} bytes)",
                frame.len()
            ),
        )));
    }
    let Reply::StealOffer(offer) = postcard::from_bytes::<Reply>(frame)? else {
        return Ok(None);
    };
    if !alignment_windows_within_limits(&offer.alignment_windows) {
        return Err(ServiceError::Io(std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            "steal offer exceeds maximum alignment windows",
        )));
    }
    Ok(Some(offer))
}

/// Owned server capacity guards held inside the blocking local search until compute stops even if
/// the client disconnects early.
pub(super) struct RunningGuards {
    pub _place: OwnedSemaphorePermit,
    pub _lane: OwnedSemaphorePermit,
    pub _active: ActiveGuard,
}

/// Bridge held by a peer answering a `PeerSearch` stream so its Rayon workers can emit
/// `Reply::StealOffer`s once the coordinator signals idle cluster capacity, and await
/// `PeerCommand::StealResult` without deadlocking or hanging on disconnect.
#[derive(Default)]
pub(super) struct PeerStealBridge {
    available: AtomicBool,
    closed: AtomicBool,
    next_id: AtomicU64,
    pending: Mutex<FastMap<u64, std::sync::mpsc::SyncSender<StealOutcome>>>,
}

impl PeerStealBridge {
    pub(super) fn handle_command(&self, cmd: PeerCommand) {
        match cmd {
            PeerCommand::StealAvailable(avail) => {
                if !self.closed.load(Ordering::Acquire) {
                    self.available.store(avail, Ordering::Release);
                }
            }
            PeerCommand::StealResult { offer_id, outcome } => {
                if let Some(tx) = lock(&self.pending).remove(&offer_id) {
                    let _ = tx.send(outcome);
                }
            }
        }
    }

    /// Marks the bridge closed and wakes every Rayon worker currently awaiting a steal result.
    pub(super) fn close(&self) {
        self.available.store(false, Ordering::Release);
        let mut pending = lock(&self.pending);
        self.closed.store(true, Ordering::Release);
        pending.clear();
    }

    fn register(&self) -> Option<(u64, std::sync::mpsc::Receiver<StealOutcome>)> {
        let mut pending = lock(&self.pending);
        if self.closed.load(Ordering::Acquire) {
            return None;
        }
        let id = self.next_id.fetch_add(1, Ordering::Relaxed);
        let (tx, rx) = std::sync::mpsc::sync_channel(1);
        pending.insert(id, tx);
        Some((id, rx))
    }

    fn cancel(&self, offer_id: u64) {
        lock(&self.pending).remove(&offer_id);
    }
}

/// A cluster worker that finished its own shard search and can execute stolen stage-3 tasks.
#[derive(Clone, Debug)]
enum IdleWorker {
    /// The coordinator server itself, executing stolen tasks locally on its `steal_pool`.
    Local,
    /// A peer server reachable over `peer_pool`.
    Peer(EndpointAddr),
}

/// Pool of idle workers (peers and the coordinator itself once its own shard finishes) available
/// to steal stage-3 entries from any busy shard in the cluster.
struct IdleWorkers {
    queue: Mutex<VecDeque<(IdleWorker, Option<Instant>)>>,
    available_tx: watch::Sender<bool>,
}

/// RAII lease for one popped `IdleWorker`. Returns the worker to `IdleWorkers` on drop (either
/// immediately or after a configured backoff delay) so refusals, timeouts, errors, and cancelled
/// `JoinSet` tasks can never permanently leak healthy workers.
struct WorkerLease {
    pool: Arc<IdleWorkers>,
    worker: Option<IdleWorker>,
    backoff: Option<Duration>,
}

impl WorkerLease {
    fn worker(&self) -> &IdleWorker {
        self.worker.as_ref().expect("worker lease active")
    }

    fn set_backoff(&mut self, delay: Duration) {
        self.backoff = Some(delay);
    }
}

impl Drop for WorkerLease {
    fn drop(&mut self) {
        if let Some(worker) = self.worker.take() {
            match self.backoff {
                Some(delay) => self.pool.push_backoff(worker, delay),
                None => self.pool.push(worker),
            }
        }
    }
}

impl IdleWorkers {
    fn new() -> (Arc<Self>, watch::Receiver<bool>) {
        let (available_tx, available_rx) = watch::channel(false);
        let pool = Arc::new(Self {
            queue: Mutex::default(),
            available_tx,
        });
        (pool, available_rx)
    }

    fn push(&self, worker: IdleWorker) {
        lock(&self.queue).push_back((worker, None));
        let _ = self.available_tx.send(true);
    }

    fn push_backoff(&self, worker: IdleWorker, delay: Duration) {
        lock(&self.queue).push_back((worker, Some(Instant::now() + delay)));
    }

    fn pop(self: &Arc<Self>) -> Option<WorkerLease> {
        let mut queue = lock(&self.queue);
        let now = Instant::now();
        let pos = queue
            .iter()
            .position(|(_, ready_at)| ready_at.is_none_or(|t| now >= t))?;
        let (worker, _) = queue.remove(pos)?;
        Some(WorkerLease {
            pool: Arc::clone(self),
            worker: Some(worker),
            backoff: None,
        })
    }
}

/// Shared coordinator context for executing stolen stage-3 tasks on idle workers.
#[derive(Clone)]
struct StealContext {
    endpoint: Endpoint,
    peer_pool: Arc<PeerPool>,
    local: Server,
    search: Arc<ShardSearch>,
    idle_workers: Arc<IdleWorkers>,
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
    /// Handle to this server so an idle coordinator can execute stolen peer tasks locally.
    pub local: &'a Server,
    /// Present on a peer handling a `PeerSearch` stream so it can offer overflow stage-3 work
    /// back to the coordinator.
    pub peer_bridge: Option<Arc<PeerStealBridge>>,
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
    let cluster_steal = !peers.is_empty()
        && search.config.last_stage == SearchStage::Align
        && search.request.bases.len() <= MAX_MESSAGE_BYTES / 2;
    let (idle_workers, idle_rx) = IdleWorkers::new();
    let steal_ctx = StealContext {
        endpoint: shards.endpoint.clone(),
        peer_pool: Arc::clone(shards.peer_pool),
        local: shards.local.clone(),
        search: Arc::clone(search),
        idle_workers: Arc::clone(&idle_workers),
    };
    for peer in peers {
        let peer = peer.clone();
        let (ctx, replies, idle_rx) = (steal_ctx.clone(), replies.clone(), idle_rx.clone());
        tokio::spawn(async move {
            forward_peer(peer, ctx, &replies, idle_rx, cluster_steal).await;
        });
    }
    let handle = tokio::runtime::Handle::current();
    let (shard, search, replies) = (shards.own.clone(), search.clone(), replies.clone());
    let peer_bridge = shards.peer_bridge.clone();
    let can_steal_own = cluster_steal && shard.can_steal();
    tokio::task::spawn_blocking(move || {
        let control = SearchControl {
            deadline: search.deadline,
            stop: &search.stop,
        };
        if let Some(bridge) = peer_bridge {
            let stealer =
                |active_shard: &Shard,
                 located: &LocatedEntry,
                 backlog: usize|
                 -> Option<(AlignStageWork, bool, Vec<LimitNote>, Vec<LimitNote>)> {
                    offer_to_coordinator(
                        &shard,
                        active_shard,
                        &search,
                        &replies,
                        &bridge,
                        located,
                        backlog,
                    )
                };
            shard.search_frames_with_stealer(
                &search.request,
                &search.config,
                search.pool.as_deref(),
                Some(&stealer),
                control,
                &replies,
            );
            drop(guards);
            return;
        }
        let stealer = |active_shard: &Shard,
                       located: &LocatedEntry,
                       backlog: usize|
         -> Option<(AlignStageWork, bool, Vec<LimitNote>, Vec<LimitNote>)> {
            steal_own_entry(
                &handle,
                &steal_ctx,
                &shard,
                active_shard,
                &replies,
                located,
                backlog,
            )
        };
        let stealer_ref: Option<&super::shard::Stage3Stealer<'_>> =
            can_steal_own.then_some(&stealer as &super::shard::Stage3Stealer<'_>);
        shard.search_frames_with_stealer(
            &search.request,
            &search.config,
            search.pool.as_deref(),
            stealer_ref,
            control,
            &replies,
        );
        // Release the coordinator's own lane permit before advertising it as an idle worker so
        // `execute_local_steal` can immediately acquire the general lane for skewed peers.
        drop(guards);
        if cluster_steal && !search.stop.load(Ordering::Relaxed) {
            idle_workers.push(IdleWorker::Local);
        }
    });
}

/// Runs on a peer Rayon worker handling a `PeerSearch`: offers an overflow stage-3 entry to the
/// coordinator when idle cluster workers exist, and falls back locally on decline, oversize, or
/// disconnect.
#[allow(clippy::type_complexity)]
fn offer_to_coordinator(
    shard: &ServedShard,
    active_shard: &Shard,
    search: &ShardSearch,
    replies: &mpsc::Sender<OutboundFrame>,
    bridge: &PeerStealBridge,
    located: &LocatedEntry,
    backlog: usize,
) -> Option<(AlignStageWork, bool, Vec<LimitNote>, Vec<LimitNote>)> {
    if backlog < shard.steal_threshold()
        || search.stop.load(Ordering::Relaxed)
        || !bridge.available.load(Ordering::Acquire)
        || bridge.closed.load(Ordering::Acquire)
        || !located_windows_within_limits(&located.alignment_windows)
    {
        return None;
    }
    let target = shard.sequence_target(active_shard, located.entry)?;
    let (offer_id, rx) = bridge.register()?;
    let offer = StealOffer {
        offer_id,
        shard: shard.name().to_string(),
        entry: located.entry,
        entry_name: target.entry_name,
        coverage_bound: located.coverage_bound,
        containment_estimate: located.containment_estimate,
        sequence_location: target.location,
        etag: target.etag,
        sequence_file_bytes: target.file_bytes,
        sequence_meta: target.meta,
        sequence_offset: target.offset,
        sequence_bytes: target.bytes,
        sequence_table_bytes: target.table_bytes,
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
    let Ok(bytes) = postcard::to_allocvec(&Reply::StealOffer(Box::new(offer))) else {
        bridge.cancel(offer_id);
        return None;
    };
    if bytes.len() > MAX_STEAL_OFFER_BYTES {
        bridge.cancel(offer_id);
        return None;
    }
    if replies
        .blocking_send(OutboundFrame::Raw(bytes.into()))
        .is_err()
    {
        bridge.cancel(offer_id);
        search.stop.store(true, Ordering::Relaxed);
        return None;
    }
    match rx.recv() {
        Ok(StealOutcome::Completed {
            work,
            resource_incomplete,
            raised,
            limited,
        }) => Some((
            work,
            resource_incomplete,
            raised.into_iter().map(LimitNote::from).collect(),
            limited.into_iter().map(LimitNote::from).collect(),
        )),
        Ok(StealOutcome::Declined) | Err(_) => None,
    }
}

/// Attempts to steal stage-3 alignment for `located` from the coordinator's own shard onto an
/// idle peer. Returns `None` on any refusal, error, oversize offer, or lack of idle peer so the
/// coordinator falls back locally with zero loss.
#[allow(clippy::type_complexity)]
fn steal_own_entry(
    handle: &tokio::runtime::Handle,
    ctx: &StealContext,
    shard: &ServedShard,
    active_shard: &Shard,
    replies: &mpsc::Sender<OutboundFrame>,
    located: &LocatedEntry,
    backlog: usize,
) -> Option<(AlignStageWork, bool, Vec<LimitNote>, Vec<LimitNote>)> {
    if backlog < shard.steal_threshold()
        || ctx.search.stop.load(Ordering::Relaxed)
        || !located_windows_within_limits(&located.alignment_windows)
    {
        return None;
    }
    let worker = ctx.idle_workers.pop()?;
    let target = shard.sequence_target(active_shard, located.entry)?;
    let offer = StealOffer {
        offer_id: 0,
        shard: shard.name().to_string(),
        entry: located.entry,
        entry_name: target.entry_name,
        coverage_bound: located.coverage_bound,
        containment_estimate: located.containment_estimate,
        sequence_location: target.location,
        etag: target.etag,
        sequence_file_bytes: target.file_bytes,
        sequence_meta: target.meta,
        sequence_offset: target.offset,
        sequence_bytes: target.bytes,
        sequence_table_bytes: target.table_bytes,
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
    let fits = max_encoded_offer_bytes(&offer).is_some_and(|bound| bound <= MAX_STEAL_OFFER_BYTES)
        || postcard::to_allocvec(&offer).is_ok_and(|bytes| bytes.len() <= MAX_STEAL_OFFER_BYTES);
    if !fits {
        return None;
    }
    match handle.block_on(execute_steal_offer(worker, offer, ctx, replies)) {
        StealOutcome::Completed {
            work,
            resource_incomplete,
            raised,
            limited,
        } => Some((
            work,
            resource_incomplete,
            raised.into_iter().map(LimitNote::from).collect(),
            limited.into_iter().map(LimitNote::from).collect(),
        )),
        StealOutcome::Declined => None,
    }
}

/// Dispatches `offer` to `first_worker` (retrying immediately on another ready idle worker if a
/// worker returns `BUSY`), forwards any `Confirmed`/`Dropped` record to `replies`, and returns
/// `Completed` or `Declined`. Every popped worker is held in a `WorkerLease` RAII guard so
/// refusals, timeouts, transport errors, and cancelled futures never leak idle workers.
async fn execute_steal_offer(
    first_worker: WorkerLease,
    offer: StealOffer,
    ctx: &StealContext,
    replies: &mpsc::Sender<OutboundFrame>,
) -> StealOutcome {
    let cap = Instant::now() + STEAL_TIMEOUT;
    let wait_until = ctx
        .search
        .deadline
        .map_or(cap, |deadline| deadline.min(cap));
    let mut worker = Some(first_worker);
    while let Some(mut current) = worker.take() {
        if ctx.search.stop.load(Ordering::Relaxed) || replies.is_closed() {
            ctx.search.stop.store(true, Ordering::Relaxed);
            return StealOutcome::Declined;
        }
        let now = Instant::now();
        if now >= wait_until {
            return StealOutcome::Declined;
        }
        let left = wait_until.saturating_duration_since(now);
        let deadline_ms = Some(u64::try_from(left.as_millis()).unwrap_or(u64::MAX));
        let task = AlignTask {
            shard: offer.shard.clone(),
            query_name: ctx.search.request.query_name.clone(),
            bases: ctx.search.request.bases.clone(),
            circular: ctx.search.request.circular,
            settings: ctx.search.request.settings.clone(),
            deadline_ms,
            entry: offer.entry,
            entry_name: offer.entry_name.clone(),
            coverage_bound: offer.coverage_bound,
            containment_estimate: offer.containment_estimate,
            sequence_location: offer.sequence_location.clone(),
            etag: offer.etag.clone(),
            sequence_file_bytes: offer.sequence_file_bytes,
            sequence_meta: offer.sequence_meta.clone(),
            sequence_offset: offer.sequence_offset,
            sequence_bytes: offer.sequence_bytes,
            sequence_table_bytes: offer.sequence_table_bytes,
            alignment_windows: offer.alignment_windows.clone(),
        };
        let reply = match current.worker() {
            IdleWorker::Peer(peer) => {
                let peer = peer.clone();
                let work = within(
                    Some(wait_until),
                    ctx.peer_pool.align_task(&ctx.endpoint, peer, &task),
                );
                tokio::select! {
                    biased;
                    _ = replies.closed() => {
                        ctx.search.stop.store(true, Ordering::Relaxed);
                        return StealOutcome::Declined;
                    }
                    res = work => res,
                }
            }
            IdleWorker::Local => {
                let work = within(Some(wait_until), async {
                    Ok(ctx.local.execute_local_steal(task).await)
                });
                tokio::select! {
                    biased;
                    _ = replies.closed() => {
                        ctx.search.stop.store(true, Ordering::Relaxed);
                        return StealOutcome::Declined;
                    }
                    res = work => res,
                }
            }
        };
        match reply {
            Ok(AlignReply::Completed(done)) => {
                // Return the idle worker immediately before awaiting backpressure on `replies`.
                drop(current);
                if let Some(record) = done.confirmed {
                    let frame = OutboundFrame::Message(Reply::Confirmed {
                        shard: offer.shard,
                        record,
                    });
                    if replies.send(frame).await.is_err() {
                        ctx.search.stop.store(true, Ordering::Relaxed);
                    }
                } else if let Some(reason) = done.dropped
                    && ctx.search.request.include_debug
                {
                    let frame = OutboundFrame::Message(Reply::Dropped {
                        shard: offer.shard,
                        record: Dropped {
                            query: ctx.search.request.query_name.clone(),
                            entry: offer.entry_name,
                            stage: SearchStage::Align,
                            reason,
                        },
                    });
                    if replies.send(frame).await.is_err() {
                        ctx.search.stop.store(true, Ordering::Relaxed);
                    }
                }
                return StealOutcome::Completed {
                    work: done.work,
                    resource_incomplete: done.resource_incomplete,
                    raised: done.raised,
                    limited: done.limited,
                };
            }
            Ok(AlignReply::Refused { reason }) => {
                if reason == BUSY {
                    current.set_backoff(BUSY_BACKOFF);
                    drop(current);
                    worker = ctx.idle_workers.pop();
                    continue;
                }
                // Non-BUSY refusal pertains to this task; drop returns the worker immediately.
                return StealOutcome::Declined;
            }
            Err(_) => {
                // Timeout or transport error: return worker with brief backoff so healthy peers
                // are never permanently leaked while unhealthy ones are not hammered.
                current.set_backoff(ERROR_BACKOFF);
                return StealOutcome::Declined;
            }
        }
    }
    StealOutcome::Declined
}

/// Forwards the raw postcard frames of one peer and handles any `StealOffer` frames it emits. A
/// peer that fails before its summary gets a failed summary, named by its node id. A peer that
/// finishes cleanly joins `idle_workers`.
async fn forward_peer(
    peer: EndpointAddr,
    ctx: StealContext,
    replies: &mpsc::Sender<OutboundFrame>,
    idle_rx: watch::Receiver<bool>,
    cluster_steal: bool,
) {
    let id = peer.id;
    let outcome = if cluster_steal {
        relay_steal_capable(peer.clone(), &ctx, replies, idle_rx).await
    } else {
        relay_plain(peer.clone(), &ctx, replies).await
    };
    match outcome {
        Ok(()) => {
            if !ctx.search.stop.load(Ordering::Relaxed) {
                ctx.idle_workers.push(IdleWorker::Peer(peer));
            }
        }
        Err(source) => {
            let error = ServiceError::Peer {
                peer: id,
                source: Box::new(source),
            };
            let failed = Reply::failed(id.to_string(), &ctx.search.request, &error);
            // A closed channel means the client left.
            let _ = replies.send(OutboundFrame::Message(failed)).await;
        }
    }
}

/// Sends a steal-capable `PeerSearch` to `peer`, forwards normal record/summary frames verbatim,
/// notifies `peer` once idle cluster workers exist, and concurrently dispatches `StealOffer`s.
async fn relay_steal_capable(
    peer: EndpointAddr,
    ctx: &StealContext,
    replies: &mpsc::Sender<OutboundFrame>,
    mut idle_rx: watch::Receiver<bool>,
) -> Result<(), ServiceError> {
    let limit = ctx.search.deadline.map(|deadline| deadline + PEER_GRACE);
    let mut request = ctx.search.request.clone();
    request.local_only = true;
    let mut retried = false;
    loop {
        if ctx.search.stop.load(Ordering::Relaxed) || replies.is_closed() {
            ctx.search.stop.store(true, Ordering::Relaxed);
            return Ok(());
        }
        request.deadline_ms = ctx.search.deadline.map(|deadline| {
            let left = deadline.saturating_duration_since(Instant::now());
            u64::try_from(left.as_millis()).unwrap_or(u64::MAX)
        });
        let connected = Instant::now() + PEER_CONNECT;
        let connect_limit = limit.map_or(connected, |limit| limit.min(connected));
        let connect = ctx
            .peer_pool
            .search_peer(&ctx.endpoint, peer.clone(), &request);
        let stream = tokio::select! {
            biased;
            _ = replies.closed() => {
                ctx.search.stop.store(true, Ordering::Relaxed);
                return Ok(());
            }
            res = within(Some(connect_limit), connect) => res?,
        };
        let mut answer = stream.answer;
        let (cmd_tx, mut cmd_rx) = mpsc::unbounded_channel::<PeerCommand>();
        let writer_guard = AbortOnDrop::new(tokio::spawn(async move {
            let mut writer = stream.writer;
            while let Some(cmd) = cmd_rx.recv().await {
                if send(&mut writer, &cmd).await.is_err() {
                    break;
                }
            }
            let _ = writer.get_mut().finish();
        }));
        let mut in_flight: JoinSet<()> = JoinSet::new();
        let mut notified_idle = *idle_rx.borrow();
        if notified_idle {
            let _ = cmd_tx.send(PeerCommand::StealAvailable(true));
        }
        let mut summarized = false;
        let mut received_any = false;
        let mut retry_dead = false;
        let result = loop {
            if ctx.search.stop.load(Ordering::Relaxed) || replies.is_closed() {
                ctx.search.stop.store(true, Ordering::Relaxed);
                break Ok(());
            }
            let next = if !notified_idle {
                tokio::select! {
                    biased;
                    _ = replies.closed() => {
                        ctx.search.stop.store(true, Ordering::Relaxed);
                        break Ok(());
                    }
                    res = within(limit, answer.next_raw()) => res,
                    changed = idle_rx.changed() => {
                        if changed.is_ok() && *idle_rx.borrow() {
                            notified_idle = true;
                            let _ = cmd_tx.send(PeerCommand::StealAvailable(true));
                        }
                        continue;
                    }
                }
            } else {
                tokio::select! {
                    biased;
                    _ = replies.closed() => {
                        ctx.search.stop.store(true, Ordering::Relaxed);
                        break Ok(());
                    }
                    res = within(limit, answer.next_raw()) => res,
                }
            };
            match next {
                Ok(Some((RawReplyKind::StealOffer, frame))) => {
                    received_any = true;
                    let offer = match decode_checked_steal_offer(&frame) {
                        Ok(Some(offer)) => offer,
                        Ok(None) => continue,
                        Err(error) => break Err(error),
                    };
                    let offer_id = offer.offer_id;
                    while in_flight.try_join_next().is_some() {}
                    let Some(first_worker) = ctx.idle_workers.pop() else {
                        let _ = cmd_tx.send(PeerCommand::StealResult {
                            offer_id,
                            outcome: StealOutcome::Declined,
                        });
                        continue;
                    };
                    let task_ctx = ctx.clone();
                    let task_cmd_tx = cmd_tx.clone();
                    let task_replies = replies.clone();
                    in_flight.spawn(async move {
                        let outcome =
                            execute_steal_offer(first_worker, *offer, &task_ctx, &task_replies)
                                .await;
                        let _ = task_cmd_tx.send(PeerCommand::StealResult { offer_id, outcome });
                    });
                }
                Ok(Some((kind, frame))) => {
                    received_any = true;
                    summarized |= kind == RawReplyKind::Summary;
                    if replies.send(OutboundFrame::Raw(frame)).await.is_err() {
                        ctx.search.stop.store(true, Ordering::Relaxed);
                        break Ok(());
                    }
                }
                Ok(None) => break Ok(()),
                Err(_) if summarized => break Ok(()),
                Err(error)
                    if !received_any
                        && !retried
                        && !matches!(
                            error,
                            ServiceError::Refused(_) | ServiceError::Timeout(_)
                        ) =>
                {
                    ctx.peer_pool
                        .drop_if_same(peer.id, answer.connection())
                        .await;
                    retry_dead = true;
                    break Ok(());
                }
                Err(error) => break Err(error),
            }
        };
        // Cancel any in-flight steal tasks immediately (dropping their `WorkerLease`s and firing
        // `StopOnDrop` for local steals) and avoid detaching or hanging on `writer_task`.
        drop(in_flight);
        drop(cmd_tx);
        if result.is_ok() && !retry_dead && !ctx.search.stop.load(Ordering::Relaxed) {
            writer_guard.finish_within(WRITER_FLUSH_GRACE).await;
        } else {
            drop(writer_guard);
        }
        if retry_dead {
            retried = true;
            continue;
        }
        return result;
    }
}

/// Sends a standard `Search` to `peer` over `peer_pool` and forwards its raw postcard frames
/// verbatim without decode and re-encode.
async fn relay_plain(
    peer: EndpointAddr,
    ctx: &StealContext,
    replies: &mpsc::Sender<OutboundFrame>,
) -> Result<(), ServiceError> {
    let limit = ctx.search.deadline.map(|deadline| deadline + PEER_GRACE);
    let mut request = ctx.search.request.clone();
    request.local_only = true;
    let mut retried = false;
    loop {
        if ctx.search.stop.load(Ordering::Relaxed) || replies.is_closed() {
            ctx.search.stop.store(true, Ordering::Relaxed);
            return Ok(());
        }
        request.deadline_ms = ctx.search.deadline.map(|deadline| {
            let left = deadline.saturating_duration_since(Instant::now());
            u64::try_from(left.as_millis()).unwrap_or(u64::MAX)
        });
        let connected = Instant::now() + PEER_CONNECT;
        let connect_limit = limit.map_or(connected, |limit| limit.min(connected));
        let connect = ctx.peer_pool.search(&ctx.endpoint, peer.clone(), &request);
        let mut answer = tokio::select! {
            biased;
            _ = replies.closed() => {
                ctx.search.stop.store(true, Ordering::Relaxed);
                return Ok(());
            }
            res = within(Some(connect_limit), connect) => res?,
        };
        let mut summarized = false;
        let mut received_any = false;
        let retry_dead = loop {
            if ctx.search.stop.load(Ordering::Relaxed) || replies.is_closed() {
                ctx.search.stop.store(true, Ordering::Relaxed);
                return Ok(());
            }
            let next = tokio::select! {
                biased;
                _ = replies.closed() => {
                    ctx.search.stop.store(true, Ordering::Relaxed);
                    return Ok(());
                }
                res = within(limit, answer.next_raw()) => res,
            };
            match next {
                Ok(Some((kind, frame))) => {
                    received_any = true;
                    summarized |= kind == RawReplyKind::Summary;
                    if replies.send(OutboundFrame::Raw(frame)).await.is_err() {
                        ctx.search.stop.store(true, Ordering::Relaxed);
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
                    ctx.peer_pool
                        .drop_if_same(peer.id, answer.connection())
                        .await;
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

#[cfg(test)]
mod tests {
    use super::*;

    /// Verifies that `WorkerLease` returns idle workers on normal drop, busy/error backoff,
    /// and aborted `JoinSet` futures so healthy workers are never leaked.
    #[tokio::test(flavor = "multi_thread", worker_threads = 2)]
    async fn worker_lease_returns_on_drop_backoff_and_abort() {
        let (pool, rx) = IdleWorkers::new();
        assert!(!*rx.borrow());
        pool.push(IdleWorker::Local);
        assert!(*rx.borrow());

        // 1. Immediate return on normal drop (e.g. non-BUSY refusal or completion).
        {
            let lease = pool.pop().expect("worker available");
            assert!(pool.pop().is_none());
            drop(lease);
        }
        assert!(pool.pop().is_some());

        // 2. Backoff return on BUSY / error / timeout (unavailable until delay elapses, then back).
        {
            let mut lease = pool.pop().expect("worker available");
            lease.set_backoff(Duration::from_millis(30));
            drop(lease);
            assert!(
                pool.pop().is_none(),
                "worker should respect backoff window before becoming ready"
            );
            tokio::time::sleep(Duration::from_millis(45)).await;
            assert!(
                pool.pop().is_some(),
                "worker should return to pool once backoff elapses"
            );
        }

        // 3. Aborted JoinSet task owning a lease returns the worker cleanly on drop.
        let mut set: JoinSet<()> = JoinSet::new();
        let lease = pool.pop().expect("worker available");
        assert!(pool.pop().is_none());
        let started = Arc::new(tokio::sync::Notify::new());
        let started_clone = Arc::clone(&started);
        set.spawn(async move {
            let _held = lease;
            started_clone.notify_one();
            std::future::pending::<()>().await;
        });
        started.notified().await;
        drop(set);
        // Yield briefly so the aborted task's future drops on the runtime.
        let mut recovered = false;
        for _ in 0..20 {
            if pool.pop().is_some() {
                recovered = true;
                break;
            }
            tokio::time::sleep(Duration::from_millis(5)).await;
        }
        assert!(
            recovered,
            "aborted JoinSet steal task must return its WorkerLease to IdleWorkers"
        );
    }

    /// Verifies that `AbortOnDrop` immediately aborts a spawned writer task on early drop so
    /// corrupt frames or errors never detach background tasks.
    #[tokio::test(flavor = "multi_thread", worker_threads = 2)]
    async fn abort_on_drop_cancels_writer_task_on_early_exit() {
        let dropped = Arc::new(AtomicBool::new(false));
        let dropped_clone = Arc::clone(&dropped);
        let started = Arc::new(tokio::sync::Notify::new());
        let started_clone = Arc::clone(&started);
        struct MarkDrop(Arc<AtomicBool>);
        impl Drop for MarkDrop {
            fn drop(&mut self) {
                self.0.store(true, Ordering::Release);
            }
        }
        let guard = AbortOnDrop::new(tokio::spawn(async move {
            let _mark = MarkDrop(dropped_clone);
            started_clone.notify_one();
            std::future::pending::<()>().await;
        }));
        started.notified().await;
        drop(guard);
        for _ in 0..40 {
            if dropped.load(Ordering::Acquire) {
                break;
            }
            tokio::time::sleep(Duration::from_millis(5)).await;
        }
        assert!(
            dropped.load(Ordering::Acquire),
            "AbortOnDrop must cancel spawned writer task when dropped"
        );
    }

    /// Verifies that cancelling `AbortOnDrop::finish_within` mid-await still aborts the
    /// underlying writer task (the handle is only disarmed after graceful completion).
    #[tokio::test(flavor = "multi_thread", worker_threads = 2)]
    async fn abort_on_drop_cancels_writer_task_when_finish_within_cancelled() {
        let dropped = Arc::new(AtomicBool::new(false));
        let dropped_clone = Arc::clone(&dropped);
        let started = Arc::new(tokio::sync::Notify::new());
        let started_clone = Arc::clone(&started);
        struct MarkDrop(Arc<AtomicBool>);
        impl Drop for MarkDrop {
            fn drop(&mut self) {
                self.0.store(true, Ordering::Release);
            }
        }
        let guard = AbortOnDrop::new(tokio::spawn(async move {
            let _mark = MarkDrop(dropped_clone);
            started_clone.notify_one();
            std::future::pending::<()>().await;
        }));
        started.notified().await;
        // Start awaiting `finish_within` with a long grace window, then cancel it promptly.
        let timed_out = tokio::time::timeout(
            Duration::from_millis(20),
            guard.finish_within(Duration::from_secs(30)),
        )
        .await;
        assert!(
            timed_out.is_err(),
            "outer timeout should cancel finish_within"
        );
        for _ in 0..40 {
            if dropped.load(Ordering::Acquire) {
                break;
            }
            tokio::time::sleep(Duration::from_millis(5)).await;
        }
        assert!(
            dropped.load(Ordering::Acquire),
            "cancelling finish_within mid-await must abort the underlying writer task"
        );
    }

    /// Verifies `decode_checked_steal_offer` enforces `MAX_STEAL_OFFER_BYTES` before decoding,
    /// rejects corrupt postcard frames, and rejects amplified contig/range payloads DURING serde
    /// deserialization without materializing `> MAX_STEAL_OFFER_RANGES` elements.
    #[test]
    fn decode_checked_steal_offer_rejects_oversize_corrupt_and_amplified_frames() {
        // 1. Oversize raw frame (> MAX_STEAL_OFFER_BYTES) rejected before postcard decode.
        let mut huge = vec![0u8; MAX_STEAL_OFFER_BYTES + 1];
        huge[0] = 8; // Reply::StealOffer discriminant
        assert!(matches!(
            decode_checked_steal_offer(&huge),
            Err(ServiceError::Io(_))
        ));

        // 2. Truncated/corrupt StealOffer frame returns Message error without panicking.
        let corrupt = [8u8, 0xff, 0xff, 0xff];
        assert!(matches!(
            decode_checked_steal_offer(&corrupt),
            Err(ServiceError::Message(_))
        ));

        // 3. Amplified offer within byte limit (many empty contig entries with small varint id 0,
        // 2 bytes each = ~8.4 MiB <= 16 MiB MAX_STEAL_OFFER_BYTES) fails DURING serde decode.
        let amplified = StealOffer {
            offer_id: 42,
            shard: "s".into(),
            entry: 0,
            entry_name: "e".into(),
            coverage_bound: 100,
            containment_estimate: 1.0,
            sequence_location: "s3://b/k".into(),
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
        let encoded = postcard::to_allocvec(&Reply::StealOffer(Box::new(amplified))).unwrap();
        assert!(
            encoded.len() <= MAX_STEAL_OFFER_BYTES,
            "amplified empty-contig offer should fit inside byte limit ({})",
            encoded.len()
        );
        assert!(matches!(
            decode_checked_steal_offer(&encoded),
            Err(ServiceError::Message(_))
        ));

        // 4. Amplified total ranges across two contigs (each <= limit, sum > limit) also fails
        // DURING serde decode.
        let half = MAX_STEAL_OFFER_RANGES / 2 + 1;
        let split_ranges = StealOffer {
            offer_id: 43,
            shard: "s".into(),
            entry: 0,
            entry_name: "e".into(),
            coverage_bound: 100,
            containment_estimate: 1.0,
            sequence_location: "s3://b/k".into(),
            etag: "test".into(),
            sequence_file_bytes: 1_000,
            sequence_meta: 0..72,
            sequence_offset: 0,
            sequence_bytes: 100,
            sequence_table_bytes: 0,
            alignment_windows: vec![(0, vec![(0, 1); half]), (1, vec![(0, 1); half])],
        };
        let encoded_ranges =
            postcard::to_allocvec(&Reply::StealOffer(Box::new(split_ranges))).unwrap();
        assert!(
            encoded_ranges.len() <= MAX_STEAL_OFFER_BYTES,
            "split-ranges offer should fit inside byte limit ({})",
            encoded_ranges.len()
        );
        assert!(matches!(
            decode_checked_steal_offer(&encoded_ranges),
            Err(ServiceError::Message(_))
        ));
    }
}
