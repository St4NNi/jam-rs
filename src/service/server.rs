//! The server: it takes one search per QUIC stream, limits how many run, and streams the
//! messages of its own shard and its peers back.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::ServiceError;
use super::client::PeerPool;
use super::coordinator::{PeerStealBridge, RunningGuards, ShardSearch, Shards, start};
use super::protocol::{
    ALPN, AlignReply, AlignTask, MAX_MESSAGE_BYTES, MessageReader, MessageWriter, OutboundFrame,
    PeerCommand, Reply, SearchRequest, WireRequest, alignment_windows_within_limits, framed,
    receive, send, send_raw,
};
use super::shard::ServedShard;
use crate::align::{AnchorConfig, ChainConfig};
use crate::search::{
    AlignStageConfig, PreparedQuery, SearchConfig, SearchControl, SearchStage, Searcher, install,
};
use crate::storage::lock;
use iroh::endpoint::Connection;
use iroh::protocol::{AcceptError, ProtocolHandler, Router};
use iroh::{Endpoint, EndpointAddr};
use std::collections::VecDeque;
use std::hash::{Hash, Hasher};
use std::sync::atomic::{AtomicBool, AtomicU64, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};
use tokio::sync::{OwnedSemaphorePermit, Semaphore, mpsc};

/// Messages held between the shards and the stream. A full queue makes the shards wait, so a
/// slow client slows the search instead of filling RAM.
const QUEUED_REPLIES: usize = 256;

/// Queries at or below this base count are eligible for the reserved fast lane so huge hit-rich
/// queries cannot starve interactive plasmid/gene searches.
pub const FAST_QUERY_MAX_BASES: usize = 250_000;

/// The refusal of a search over the limits.
pub const BUSY: &str = "the server is busy";

/// The refusal of a search whose deadline passed while it waited for a running place.
pub const EXPIRED: &str = "the deadline passed while the search waited for a place";

/// Computes a stage-3 memory budget given the number of currently active searches.
pub type MemoryBudgetFn = Arc<dyn Fn(usize) -> u64 + Send + Sync>;

/// How much work a server takes at once.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct ServerLimits {
    /// Searches that run at once.
    pub searches: usize,
    /// Searches that wait for a place; a search over both limits is refused as busy.
    pub queue: usize,
}

impl Default for ServerLimits {
    fn default() -> Self {
        Self {
            searches: 4,
            queue: 32,
        }
    }
}

/// Cached `PreparedQuery` for stolen stage-3 tasks so multiple entries stolen for the same query
/// prepare its tables once across varying dynamic `memory_budget` values.
struct CachedPrepared {
    hash: u64,
    circular: bool,
    anchors: AnchorConfig,
    chains: ChainConfig,
    bases: Arc<Vec<u8>>,
    prepared: Arc<PreparedQuery>,
}

const PREPARED_CACHE_CAPACITY: usize = 4;

/// Shared interior state of a `Server` so accepted QUIC streams can run concurrently.
struct ServerState {
    endpoint: Endpoint,
    shard: Arc<ServedShard>,
    peers: Vec<EndpointAddr>,
    peer_pool: Arc<PeerPool>,
    /// The settings a client cannot choose, such as threads, and the defaults of the others.
    config: SearchConfig,
    /// Live cgroup/host room can reduce the retry allowance of each running slot.
    budget: Option<MemoryBudgetFn>,
    /// Permits usable by any search (size `searches - fast_permits`).
    general: Arc<Semaphore>,
    /// Reserved fast-lane permits usable only by small interactive queries (1 when searches >= 2).
    fast: Arc<Semaphore>,
    /// Currently running searches across both lanes.
    active: Arc<AtomicUsize>,
    /// Dedicated fast-lane Rayon pool so interactive queries do not sit behind huge queries'
    /// queued stage-3 work in the general pool.
    fast_pool: Option<Arc<rayon::ThreadPool>>,
    /// General-lane Rayon pool when lane isolation is active.
    general_pool: Option<Arc<rayon::ThreadPool>>,
    /// Dedicated Rayon pool exclusively for incoming stolen stage-3 tasks so they never wait on
    /// `general_pool` threads blocked on outbound steal RPCs and always honor `config.threads`.
    steal_pool: Arc<rayon::ThreadPool>,
    /// Running and waiting searches together.
    places: Arc<Semaphore>,
    /// Recent prepared queries cached for stolen stage-3 alignment tasks.
    prepared_cache: Mutex<VecDeque<CachedPrepared>>,
    /// Cache hits on `prepared_cache` (for tests).
    #[cfg(test)]
    prepared_cache_hits: AtomicU64,
    /// Count of stolen stage-3 alignment tasks completed by this server.
    stolen_completed: AtomicU64,
}

/// A server of one shard, and the coordinator of its peers' shards when it has peers.
#[derive(Clone)]
pub struct Server {
    state: Arc<ServerState>,
}

impl std::fmt::Debug for Server {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let shard = self.state.shard.name();
        formatter
            .debug_struct("Server")
            .field("shard", &shard)
            .finish()
    }
}

impl Server {
    /// A server of `shard` on `endpoint` that also sends each search to `peers`.
    pub fn new(
        endpoint: Endpoint,
        shard: ServedShard,
        peers: Vec<EndpointAddr>,
        config: SearchConfig,
        limits: ServerLimits,
    ) -> Self {
        Self::with_pool(endpoint, shard, peers, config, limits, None)
    }

    pub(crate) fn with_pool(
        endpoint: Endpoint,
        shard: ServedShard,
        peers: Vec<EndpointAddr>,
        config: SearchConfig,
        limits: ServerLimits,
        pool: Option<Arc<rayon::ThreadPool>>,
    ) -> Self {
        let fast_permits = usize::from(limits.searches >= 2);
        let general_permits = limits.searches.saturating_sub(fast_permits);
        let total_threads = match config.threads {
            0 => std::thread::available_parallelism().map_or(1, usize::from),
            threads => threads,
        }
        .max(1);
        let (fast_pool, general_pool) = if limits.searches >= 2 && total_threads >= 4 {
            let fast_threads = (total_threads / 2).clamp(2, 8);
            let fast = rayon::ThreadPoolBuilder::new()
                .num_threads(fast_threads)
                .build()
                .ok()
                .map(Arc::new);
            let general = pool.or_else(|| {
                rayon::ThreadPoolBuilder::new()
                    .num_threads(total_threads)
                    .build()
                    .ok()
                    .map(Arc::new)
            });
            (fast, general)
        } else {
            (None, pool)
        };
        let steal_pool = Arc::new(
            rayon::ThreadPoolBuilder::new()
                .num_threads(total_threads)
                .build()
                .unwrap_or_else(|_| {
                    rayon::ThreadPoolBuilder::new()
                        .num_threads(1)
                        .build()
                        .expect("single-thread rayon pool must build")
                }),
        );
        Self {
            state: Arc::new(ServerState {
                endpoint,
                shard: Arc::new(shard),
                peers,
                peer_pool: Arc::new(PeerPool::new()),
                config,
                budget: None,
                general: Arc::new(Semaphore::new(general_permits)),
                fast: Arc::new(Semaphore::new(fast_permits)),
                active: Arc::new(AtomicUsize::new(0)),
                fast_pool,
                general_pool,
                steal_pool,
                places: Arc::new(Semaphore::new(limits.searches + limits.queue)),
                prepared_cache: Mutex::new(VecDeque::new()),
                #[cfg(test)]
                prepared_cache_hits: AtomicU64::new(0),
                stolen_completed: AtomicU64::new(0),
            }),
        }
    }

    /// Number of stolen stage-3 tasks completed by this server.
    pub fn stolen_completed(&self) -> u64 {
        self.state.stolen_completed.load(Ordering::Relaxed)
    }

    /// Number of prepared-query cache hits for stolen tasks (for tests).
    #[cfg(test)]
    pub(crate) fn prepared_cache_hits(&self) -> u64 {
        self.state.prepared_cache_hits.load(Ordering::Relaxed)
    }

    /// Acquires one general-lane permit directly (for testing fast-lane isolation).
    #[cfg(test)]
    pub(crate) async fn hold_general_permit(&self) -> OwnedSemaphorePermit {
        self.state.general.clone().acquire_owned().await.unwrap()
    }

    /// Uses `budget` to compute each request's stage-3 memory budget dynamically from live room
    /// and the count of active searches.
    pub fn with_memory_budget(mut self, budget: MemoryBudgetFn) -> Self {
        if let Some(state) = Arc::get_mut(&mut self.state) {
            state.budget = Some(budget);
        }
        self
    }

    // Each running lane permit reserves one fixed share until compute stops.
    // Live pressure can shrink a share, but idle lanes cannot lend theirs.
    pub(super) fn retry_budget(&self, active: usize) -> u64 {
        let share = self.state.config.align.memory_budget;
        self.state
            .budget
            .as_ref()
            .map_or(share, |budget| share.min(budget(active)))
    }

    /// Starts answering on the endpoint. `Router::shutdown` stops it.
    pub fn spawn(self) -> Router {
        let endpoint = self.state.endpoint.clone();
        Router::builder(endpoint)
            .accept(ALPN, Arc::new(self))
            .spawn()
    }

    /// Acquires a running permit, allowing small queries to use either the general lane or the
    /// reserved fast lane while large queries use only the general lane.
    pub(super) async fn acquire_lane(
        &self,
        is_fast: bool,
    ) -> Result<(OwnedSemaphorePermit, bool), ServiceError> {
        if !is_fast {
            let permit = self.state.general.clone().acquire_owned().await?;
            return Ok((permit, false));
        }
        if let Ok(permit) = self.state.general.clone().try_acquire_owned() {
            return Ok((permit, false));
        }
        if let Ok(permit) = self.state.fast.clone().try_acquire_owned() {
            return Ok((permit, true));
        }
        let general = self.state.general.clone().acquire_owned();
        let fast = self.state.fast.clone().acquire_owned();
        tokio::select! {
            permit = fast => Ok((permit?, true)),
            permit = general => Ok((permit?, false)),
        }
    }

    /// Answers one stream: a client search, a steal-capable peer search, or a stolen stage-3 task.
    async fn answer(
        &self,
        writer: MessageWriter,
        mut reader: MessageReader,
    ) -> Result<(), ServiceError> {
        let request: WireRequest = receive(&mut reader)
            .await?
            .ok_or(ServiceError::EndedEarly)?;
        match request {
            WireRequest::Search(request) => self.answer_search(request, writer, None).await,
            WireRequest::PeerSearch(request) => {
                self.answer_search(request, writer, Some(reader)).await
            }
            WireRequest::Align(task) => self.answer_align(task, writer).await,
        }
    }

    async fn answer_search(
        &self,
        request: SearchRequest,
        mut writer: MessageWriter,
        peer_reader: Option<MessageReader>,
    ) -> Result<(), ServiceError> {
        let gone = writer.get_ref().stopped();
        let deadline = (request.deadline_ms).map(|ms| Instant::now() + Duration::from_millis(ms));
        let config = match request.settings.apply(&self.state.config) {
            Ok(config) => config,
            Err(error) => return refuse(writer, error.to_string()).await,
        };
        if let Some(note) = config.rule.identity_note()
            && !LOW_IDENTITY_LOGGED.swap(true, Ordering::Relaxed)
        {
            eprintln!("jam serve: {note}");
        }
        let Ok(place) = self.state.places.clone().try_acquire_owned() else {
            return refuse(writer, BUSY.to_string()).await;
        };
        let stop = Arc::new(AtomicBool::new(false));
        let peer_bridge = peer_reader.as_ref().and_then(|_| {
            (request.local_only
                && self.state.shard.can_steal()
                && config.last_stage == SearchStage::Align
                && request.bases.len() <= MAX_MESSAGE_BYTES / 2)
                .then(|| Arc::new(PeerStealBridge::default()))
        });
        let reader_task = peer_reader.map(|mut reader| {
            let bridge = peer_bridge.clone();
            tokio::spawn(async move {
                struct CloseOnDrop(Option<Arc<PeerStealBridge>>);
                impl Drop for CloseOnDrop {
                    fn drop(&mut self) {
                        if let Some(bridge) = &self.0 {
                            bridge.close();
                        }
                    }
                }
                let _guard = CloseOnDrop(bridge.clone());
                while let Ok(Some(cmd)) = receive::<PeerCommand>(&mut reader).await {
                    if let Some(bridge) = &bridge {
                        bridge.handle_command(cmd);
                    }
                }
            })
        });
        let outcome = tokio::select! {
            outcome = self.run(
                request,
                config,
                deadline,
                Arc::clone(&stop),
                place,
                peer_bridge.clone(),
                &mut writer,
            ) => outcome,
            _ = gone => Ok(()),
        };
        // Ends the own shard's search if the client left; closes any pending steal waits so
        // Rayon workers unwind immediately.
        stop.store(true, Ordering::Relaxed);
        if let Some(bridge) = &peer_bridge {
            bridge.close();
        }
        if let Some(task) = reader_task {
            task.abort();
        }
        outcome
    }

    /// Executes one stolen stage-3 alignment task locally on `steal_pool` only when idle
    /// general-lane capacity is available (never taking the reserved fast lane). Used both for
    /// inbound `WireRequest::Align` RPCs and when an idle coordinator steals from a skewed peer.
    /// Dropping the returned future immediately cancels the blocking compute via `StopOnDrop`
    /// without mutating any shared search stop flag.
    pub(super) async fn execute_local_steal(&self, task: AlignTask) -> AlignReply {
        if task.bases.len() > MAX_MESSAGE_BYTES / 2 {
            return AlignReply::Refused {
                reason: "query bases exceed remote alignment limit".into(),
            };
        }
        if !alignment_windows_within_limits(&task.alignment_windows) {
            return AlignReply::Refused {
                reason: "alignment windows exceed remote alignment limit".into(),
            };
        }
        let Ok(place) = self.state.places.clone().try_acquire_owned() else {
            return AlignReply::Refused {
                reason: BUSY.to_string(),
            };
        };
        let Ok(lane) = self.state.general.clone().try_acquire_owned() else {
            return AlignReply::Refused {
                reason: BUSY.to_string(),
            };
        };
        let mut config = match task.settings.apply(&self.state.config) {
            Ok(config) => config,
            Err(error) => {
                return AlignReply::Refused {
                    reason: error.to_string(),
                };
            }
        };
        let deadline = task
            .deadline_ms
            .map(|ms| Instant::now() + Duration::from_millis(ms));
        let (active, active_guard) = ActiveGuard::enter(&self.state.active);
        config.align.memory_budget = self.retry_budget(active);
        config.pause_tables_on_raise = active <= 1;
        // Run inside the dedicated `steal_pool` (which already honors `config.threads`).
        config.threads = 0;
        let state = Arc::clone(&self.state);
        let steal_pool = Arc::clone(&self.state.steal_pool);
        let runtime = tokio::runtime::Handle::current();
        let stop = Arc::new(AtomicBool::new(false));
        let _stop_on_drop = StopOnDrop(Arc::clone(&stop));
        let stop_flag = Arc::clone(&stop);
        let work = tokio::task::spawn_blocking(move || {
            // Keep owned place, lane, and active guards alive until compute actually stops even
            // if the caller disconnects or times out early.
            let _guards = (place, lane, active_guard);
            let control = SearchControl {
                deadline,
                stop: &stop_flag,
            };
            install(Some(&steal_pool), || {
                if control.check().is_err() {
                    return Ok(AlignReply::Refused {
                        reason: "search stopped".into(),
                    });
                }
                let prepared =
                    get_or_prepare_query(&state, &task.bases, task.circular, &config.align)?;
                state
                    .shard
                    .align_remote(&task, &prepared, &config, control, &runtime)
            })
        });
        match work.await {
            Ok(Ok(reply)) => {
                if matches!(reply, AlignReply::Completed(_)) {
                    self.state.stolen_completed.fetch_add(1, Ordering::Relaxed);
                }
                reply
            }
            Ok(Err(error)) => AlignReply::Refused {
                reason: error.to_string(),
            },
            Err(_) => AlignReply::Refused {
                reason: "align worker panicked".into(),
            },
        }
    }

    /// Executes an inbound `WireRequest::Align` RPC using `execute_local_steal`.
    async fn answer_align(
        &self,
        task: AlignTask,
        mut writer: MessageWriter,
    ) -> Result<(), ServiceError> {
        let gone = writer.get_ref().stopped();
        let reply = tokio::select! {
            reply = self.execute_local_steal(task) => reply,
            _ = gone => return Ok(()),
        };
        send(&mut writer, &reply).await?;
        writer.get_mut().finish()?;
        Ok(())
    }

    /// Waits for a running place until the deadline, starts the search on every shard and
    /// writes its messages. A search still waiting at its deadline is refused as expired.
    #[allow(clippy::too_many_arguments)]
    async fn run(
        &self,
        request: SearchRequest,
        mut config: SearchConfig,
        deadline: Option<Instant>,
        stop: Arc<AtomicBool>,
        place: OwnedSemaphorePermit,
        peer_bridge: Option<Arc<PeerStealBridge>>,
        writer: &mut MessageWriter,
    ) -> Result<(), ServiceError> {
        let is_fast = request.bases.len() <= FAST_QUERY_MAX_BASES;
        let waiting = self.acquire_lane(is_fast);
        let (running, used_fast_lane) = match deadline {
            Some(deadline) => match tokio::time::timeout_at(deadline.into(), waiting).await {
                Ok(acquired) => acquired?,
                Err(_) => {
                    let reason = EXPIRED.to_string();
                    send(writer, &Reply::Refused { reason }).await?;
                    writer.get_mut().finish()?;
                    return Ok(());
                }
            },
            None => waiting.await?,
        };
        let (active, active_guard) = ActiveGuard::enter(&self.state.active);
        config.align.memory_budget = self.retry_budget(active);
        // Avoid flushing the shared contig-table cache while other searches run concurrently.
        config.pause_tables_on_raise = active <= 1;
        let pool = if self.state.fast_pool.is_some() && (used_fast_lane || (is_fast && active > 1))
        {
            self.state.fast_pool.clone()
        } else {
            self.state.general_pool.clone()
        };
        if pool.is_some() {
            // The search runs inside the lane's pool and does not build a private pool.
            config.threads = 0;
        }
        let search = Arc::new(ShardSearch {
            request,
            config,
            pool,
            deadline,
            stop,
        });
        let (replies, mut received) = mpsc::channel(QUEUED_REPLIES);
        let shards = Shards {
            endpoint: &self.state.endpoint,
            peer_pool: &self.state.peer_pool,
            own: &self.state.shard,
            peers: &self.state.peers,
            local: self,
            peer_bridge,
        };
        let guards = RunningGuards {
            _place: place,
            _lane: running,
            _active: active_guard,
        };
        start(&shards, &search, &replies, guards);
        drop(replies);
        while let Some(frame) = received.recv().await {
            match frame {
                OutboundFrame::Raw(bytes) => send_raw(writer, bytes).await?,
                OutboundFrame::Message(reply) => send(writer, &reply).await?,
            }
        }
        send(writer, &Reply::End).await?;
        writer.get_mut().finish()?;
        Ok(())
    }
}

/// Sets a cancellation flag when a stolen task future is dropped (timeout or client disconnect).
struct StopOnDrop(Arc<AtomicBool>);

impl Drop for StopOnDrop {
    fn drop(&mut self) {
        self.0.store(true, Ordering::Relaxed);
    }
}

/// Decrements the active-search counter when a search finishes or unwinds after cancellation.
pub(super) struct ActiveGuard(Arc<AtomicUsize>);

impl ActiveGuard {
    fn enter(counter: &Arc<AtomicUsize>) -> (usize, Self) {
        let active = counter.fetch_add(1, Ordering::AcqRel) + 1;
        (active, Self(Arc::clone(counter)))
    }
}

impl Drop for ActiveGuard {
    fn drop(&mut self) {
        self.0.fetch_sub(1, Ordering::AcqRel);
    }
}

impl ProtocolHandler for Server {
    async fn accept(&self, connection: Connection) -> Result<(), AcceptError> {
        // Spawn each bidirectional stream concurrently so pooled peer connections do not suffer
        // head-of-line blocking across concurrent searches.
        while let Ok((send_half, receive_half)) = connection.accept_bi().await {
            let server = self.clone();
            tokio::spawn(async move {
                let (writer, reader) = framed(send_half, receive_half);
                if let Err(error) = server.answer(writer, reader).await {
                    eprintln!("jam serve: {error}");
                }
            });
        }
        Ok(())
    }
}

/// Whether the server has logged the note on identity limits below 0.8; it logs it once.
static LOW_IDENTITY_LOGGED: AtomicBool = AtomicBool::new(false);

async fn refuse(mut writer: MessageWriter, reason: String) -> Result<(), ServiceError> {
    send(&mut writer, &Reply::Refused { reason }).await?;
    writer.get_mut().finish()?;
    Ok(())
}

/// Returns a cached `PreparedQuery` matching `(bases, circular, anchors, chains)` or builds and
/// caches it.
fn get_or_prepare_query(
    state: &ServerState,
    bases: &[u8],
    circular: bool,
    config: &AlignStageConfig,
) -> Result<Arc<PreparedQuery>, ServiceError> {
    let mut hasher = crate::fast_hasher();
    bases.hash(&mut hasher);
    let hash = hasher.finish();
    {
        let cache = lock(&state.prepared_cache);
        if let Some(entry) = cache.iter().find(|entry| {
            entry.hash == hash
                && entry.circular == circular
                && entry.anchors == config.anchors
                && entry.chains == config.chains
                && entry.bases.as_slice() == bases
        }) {
            #[cfg(test)]
            state.prepared_cache_hits.fetch_add(1, Ordering::Relaxed);
            return Ok(Arc::clone(&entry.prepared));
        }
    }
    let prepared = Arc::new(Searcher::prepare_remote_query(bases, circular, config)?);
    let mut cache = lock(&state.prepared_cache);
    if cache.len() >= PREPARED_CACHE_CAPACITY {
        cache.pop_front();
    }
    cache.push_back(CachedPrepared {
        hash,
        circular,
        anchors: config.anchors,
        chains: config.chains,
        bases: Arc::new(bases.to_vec()),
        prepared: Arc::clone(&prepared),
    });
    Ok(prepared)
}
