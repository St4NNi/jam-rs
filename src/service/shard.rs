//! The shard a server answers for: opened once, then searched by many requests at once.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::ServiceError;
use super::protocol::{OutboundFrame, Reply, SearchRequest};
use crate::index::Shard;
use crate::report::{Record, ReportError};
use crate::search::{EntryEvent, SearchConfig, SearchControl, SearchStage, Searcher, install};
use crate::storage::lock;
use std::sync::atomic::Ordering;
use std::sync::mpsc::sync_channel;
use std::sync::{Arc, Mutex};
use tokio::sync::mpsc;

/// Entry events held between the search and their messages.
const EVENT_QUEUE: usize = 64;

/// Opens the shard again; `None` when it cannot be opened.
pub type Reopen = Box<dyn Fn() -> Option<Shard> + Send + Sync>;

/// An open shard with its name and a persistent `Searcher` whose lookup plan cache is reused
/// across requests.
pub struct ServedShard {
    name: String,
    searcher: Mutex<Arc<Searcher<'static>>>,
    /// How to open the shard again once an S3 object of it was replaced.
    reopen: Option<Reopen>,
}

impl ServedShard {
    /// Serves `shard` under `name`, the name its records carry. Fails when the shard's seed
    /// scheme is invalid.
    pub fn new(name: String, shard: Shard) -> Result<Self, ServiceError> {
        let searcher = Searcher::from_arc(Arc::new(shard))?;
        Ok(Self {
            name,
            searcher: Mutex::new(Arc::new(searcher)),
            reopen: None,
        })
    }

    /// The same shard, opened again with `reopen` after an S3 object of it was replaced, so a
    /// shard uploaded again is served without a restart.
    pub fn with_reopen(mut self, reopen: Reopen) -> Self {
        self.reopen = Some(reopen);
        self
    }

    /// The searcher that requests use now.
    pub(super) fn current(&self) -> Arc<Searcher<'static>> {
        let searcher = lock(&self.searcher);
        Arc::clone(&searcher)
    }

    /// Opens the shard again if `searched` is stale and no search did it yet. Searches that
    /// fail for the replaced object end with a retryable error; the next one finds the new shard.
    fn refresh(&self, searched: &Arc<Searcher<'static>>) {
        let Some(reopen) = &self.reopen else {
            return;
        };
        if !searched.shard().is_stale() {
            return;
        }
        let mut current = lock(&self.searcher);
        if Arc::ptr_eq(&current, searched)
            && let Some(opened) = reopen()
            && let Ok(fresh) = Searcher::from_arc(Arc::new(opened))
        {
            *current = Arc::new(fresh);
        }
    }

    /// The name the records of this shard carry.
    pub fn name(&self) -> &str {
        &self.name
    }

    /// Number of cached lookup plans in the current searcher (for tests).
    #[cfg(test)]
    pub(crate) fn cached_plans(&self) -> usize {
        self.current().cached_plans()
    }

    /// Searches the shard and sends one message per kept entry event, then the summary; a search
    /// that cannot run sends a failed summary. It blocks, so it runs off the async threads. When
    /// `replies` is closed (the client left), it sets the stop flag and the search ends.
    pub fn search(
        &self,
        request: &SearchRequest,
        config: &SearchConfig,
        control: SearchControl<'_>,
        replies: &mpsc::Sender<Reply>,
    ) {
        self.search_with_pool(request, config, None, control, |reply| {
            replies.blocking_send(reply).is_ok()
        });
    }

    /// As `search`, running inside `pool` when given and sending `OutboundFrame::Message`s.
    pub(super) fn search_frames(
        &self,
        request: &SearchRequest,
        config: &SearchConfig,
        pool: Option<&rayon::ThreadPool>,
        control: SearchControl<'_>,
        replies: &mpsc::Sender<OutboundFrame>,
    ) {
        self.search_with_pool(request, config, pool, control, |reply| {
            replies.blocking_send(OutboundFrame::Message(reply)).is_ok()
        });
    }

    fn search_with_pool(
        &self,
        request: &SearchRequest,
        config: &SearchConfig,
        pool: Option<&rayon::ThreadPool>,
        control: SearchControl<'_>,
        mut emit: impl FnMut(Reply) -> bool,
    ) {
        let searcher = self.current();
        let summary = match self.search_events(&searcher, request, config, pool, control, &mut emit)
        {
            Ok(summary) => Reply::record(self.name.clone(), summary),
            Err(error) => Reply::failed(self.name.clone(), request, &error),
        };
        self.refresh(&searcher);
        if !emit(summary) {
            control.stop.store(true, Ordering::Relaxed);
        }
    }

    /// Runs the search on a scoped thread and turns its kept events into messages. Leaving the
    /// loop drops the event receiver, which also stops the search.
    fn search_events(
        &self,
        searcher: &Searcher<'_>,
        request: &SearchRequest,
        config: &SearchConfig,
        pool: Option<&rayon::ThreadPool>,
        control: SearchControl<'_>,
        emit: &mut impl FnMut(Reply) -> bool,
    ) -> Result<Record, ServiceError> {
        let shard = searcher.shard();
        let (events, received) = sync_channel(EVENT_QUEUE);
        let query = &request.query_name;
        let skip_debug = !request.include_debug && config.last_stage == SearchStage::Align;
        std::thread::scope(|scope| {
            let search = scope.spawn(move || {
                install(pool, || {
                    searcher.search(&request.bases, request.circular, config, control, &events)
                })
            });
            for event in received {
                if skip_debug && is_debug_event(&event) {
                    continue;
                }
                let reply = Reply::record(self.name.clone(), Self::record(shard, query, &event)?);
                if !emit(reply) {
                    control.stop.store(true, Ordering::Relaxed);
                    break;
                }
            }
            let summary = search.join().map_err(|_| ServiceError::Panic)??;
            Ok(Record::summary(query, &summary))
        })
    }

    fn record(shard: &Shard, query: &str, event: &EntryEvent) -> Result<Record, ServiceError> {
        let index = event.entry();
        let entry = (shard.manifest().entries.get(index as usize))
            .ok_or(ReportError::UnknownEntry(index))?;
        Ok(Record::from_event(query, &entry.name, event)?)
    }
}

/// Whether `event` is omitted on normal align-level searches when `include_debug` is false.
fn is_debug_event(event: &EntryEvent) -> bool {
    matches!(
        event,
        EntryEvent::Possible { .. } | EntryEvent::Located(..) | EntryEvent::Dropped { .. }
    )
}
