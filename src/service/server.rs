//! The server: it takes one search per QUIC stream, limits how many run, and streams the
//! messages of its own shard and its peers back.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::ServiceError;
use super::client::PeerPool;
use super::coordinator::{ShardSearch, Shards, start};
use super::protocol::{
    ALPN, MessageReader, MessageWriter, OutboundFrame, Reply, SearchRequest, framed, receive, send,
    send_raw,
};
use super::shard::ServedShard;
use crate::search::SearchConfig;
use iroh::endpoint::Connection;
use iroh::protocol::{AcceptError, ProtocolHandler, Router};
use iroh::{Endpoint, EndpointAddr};
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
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

/// Shared interior state of a `Server` so accepted QUIC streams can run concurrently.
struct ServerState {
    endpoint: Endpoint,
    shard: Arc<ServedShard>,
    peers: Vec<EndpointAddr>,
    peer_pool: Arc<PeerPool>,
    /// The settings a client cannot choose, such as threads, and the defaults of the others.
    config: SearchConfig,
    /// Dynamic stage-3 memory budget provider; when set, overrides `config.align.memory_budget`
    /// per request using live cgroup/host room.
    budget: Option<MemoryBudgetFn>,
    /// Permits usable by any search (size `searches - fast_permits`).
    general: Arc<Semaphore>,
    /// Reserved fast-lane permits usable only by small interactive queries (1 when searches >= 2).
    fast: Arc<Semaphore>,
    /// Currently running searches across both lanes.
    active: AtomicUsize,
    /// Dedicated fast-lane Rayon pool so interactive queries do not sit behind huge queries'
    /// queued stage-3 work in the general pool.
    fast_pool: Option<Arc<rayon::ThreadPool>>,
    /// General-lane Rayon pool when lane isolation is active.
    general_pool: Option<Arc<rayon::ThreadPool>>,
    /// Running and waiting searches together.
    places: Semaphore,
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
        let fast_permits = usize::from(limits.searches >= 2);
        let general_permits = limits.searches.saturating_sub(fast_permits);
        let total_threads = match config.threads {
            0 => std::thread::available_parallelism().map_or(1, usize::from),
            threads => threads,
        };
        let (fast_pool, general_pool) = if limits.searches >= 2 && total_threads >= 4 {
            let fast_threads = (total_threads / 2).clamp(2, 8);
            let fast = rayon::ThreadPoolBuilder::new()
                .num_threads(fast_threads)
                .build()
                .ok()
                .map(Arc::new);
            let general = rayon::ThreadPoolBuilder::new()
                .num_threads(total_threads)
                .build()
                .ok()
                .map(Arc::new);
            (fast, general)
        } else {
            (None, None)
        };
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
                active: AtomicUsize::new(0),
                fast_pool,
                general_pool,
                places: Semaphore::new(limits.searches + limits.queue),
            }),
        }
    }

    /// Uses `budget` to compute each request's stage-3 memory budget dynamically from live room
    /// and the count of active searches.
    pub fn with_memory_budget(mut self, budget: MemoryBudgetFn) -> Self {
        if let Some(state) = Arc::get_mut(&mut self.state) {
            state.budget = Some(budget);
        }
        self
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
    async fn acquire_lane(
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

    /// Answers the search on one stream. When the client stops the stream or leaves, the
    /// search stops.
    async fn answer(
        &self,
        mut writer: MessageWriter,
        mut reader: MessageReader,
    ) -> Result<(), ServiceError> {
        let gone = writer.get_ref().stopped();
        let request: SearchRequest = receive(&mut reader)
            .await?
            .ok_or(ServiceError::EndedEarly)?;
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
        let Ok(_place) = self.state.places.try_acquire() else {
            return refuse(writer, BUSY.to_string()).await;
        };
        let stop = Arc::new(AtomicBool::new(false));
        let outcome = tokio::select! {
            outcome = self.run(request, config, deadline, Arc::clone(&stop), &mut writer) => outcome,
            _ = gone => Ok(()),
        };
        // Ends the own shard's search if the client left; peers end as their messages find no
        // receiver.
        stop.store(true, Ordering::Relaxed);
        outcome
    }

    /// Waits for a running place until the deadline, starts the search on every shard and
    /// writes its messages. A search still waiting at its deadline is refused as expired.
    async fn run(
        &self,
        request: SearchRequest,
        mut config: SearchConfig,
        deadline: Option<Instant>,
        stop: Arc<AtomicBool>,
        writer: &mut MessageWriter,
    ) -> Result<(), ServiceError> {
        let is_fast = request.bases.len() <= FAST_QUERY_MAX_BASES;
        let place = self.acquire_lane(is_fast);
        let (running, used_fast_lane) = match deadline {
            Some(deadline) => match tokio::time::timeout_at(deadline.into(), place).await {
                Ok(acquired) => acquired?,
                Err(_) => {
                    let reason = EXPIRED.to_string();
                    send(writer, &Reply::Refused { reason }).await?;
                    writer.get_mut().finish()?;
                    return Ok(());
                }
            },
            None => place.await?,
        };
        let active = self.state.active.fetch_add(1, Ordering::AcqRel) + 1;
        let _active_guard = ActiveGuard(&self.state.active);
        if let Some(budget) = &self.state.budget {
            config.align.memory_budget = budget(active);
        }
        // Avoid flushing the shared contig-table cache while other searches run concurrently.
        config.pause_tables_on_raise = active <= 1;
        let pool = if used_fast_lane || (is_fast && active > 1) {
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
        };
        start(&shards, &search, &replies, running);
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

/// Decrements the active-search counter when a search finishes or is cancelled.
struct ActiveGuard<'a>(&'a AtomicUsize);

impl Drop for ActiveGuard<'_> {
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
