//! The shard a server answers for: opened once, then searched by many requests at once.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::ServiceError;
use super::protocol::{
    AlignCompleted, AlignReply, AlignTask, MAX_MESSAGE_BYTES, OutboundFrame, Reply, SearchRequest,
    WireLimitNote, alignment_windows_within_limits,
};
use crate::index::{IndexError, Location, Shard};
use crate::report::{Record, ReportError};
use crate::search::{
    AlignStageWork, ContigWindows, EntryEvent, LimitNote, LocatedEntry, PreparedQuery,
    SearchConfig, SearchControl, SearchStage, Searcher, install,
};
use crate::storage::{S3Config, S3Limits, S3Object, lock};
use std::sync::atomic::Ordering;
use std::sync::mpsc::sync_channel;
use std::sync::{Arc, Mutex, OnceLock};
use tokio::sync::mpsc;

/// Entry events held between the search and their messages.
const EVENT_QUEUE: usize = 64;

/// Minimum remaining candidate entries in a slice before an overloaded shard spills stage-3 work
/// to idle peers.
pub const DEFAULT_STEAL_THRESHOLD: usize = 8;

/// Opens the shard again; `None` when it cannot be opened.
pub type Reopen = Box<dyn Fn() -> Option<Shard> + Send + Sync>;

/// Stage-3 work stealer callback passed from the coordinator into `Searcher`, receiving the exact
/// active `&Shard` snapshot being searched.
#[allow(clippy::type_complexity)]
pub(super) type Stage3Stealer<'a> = dyn Fn(
        &Shard,
        &LocatedEntry,
        usize,
    ) -> Option<(AlignStageWork, bool, Vec<LimitNote>, Vec<LimitNote>)>
    + Sync
    + 'a;

/// Everything a peer needs to read an entry's packed sequence directly from shared/S3 storage.
pub(super) struct SequenceTarget {
    pub entry_name: String,
    pub location: String,
    pub etag: String,
    pub file_bytes: u64,
    pub meta: std::ops::Range<u64>,
    pub offset: u64,
    pub bytes: u64,
    pub table_bytes: u64,
}

/// An open shard with its name and a persistent `Searcher` whose lookup plan cache is reused
/// across requests.
pub struct ServedShard {
    name: String,
    searcher: Mutex<Arc<Searcher<'static>>>,
    /// How to open the shard again once an S3 object of it was replaced.
    reopen: Option<Reopen>,
    /// Where the shard's files live, enabling idle peers to read sequence windows for stolen
    /// stage-3 work.
    location: Option<Location>,
    /// S3 client configuration for reading remote shards' sequence objects when stealing work.
    s3: OnceLock<S3Config>,
    /// Minimum remaining slice backlog before attempting stage-3 work stealing.
    steal_threshold: usize,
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
            location: None,
            s3: OnceLock::new(),
            steal_threshold: DEFAULT_STEAL_THRESHOLD,
        })
    }

    /// The same shard, opened again with `reopen` after an S3 object of it was replaced, so a
    /// shard uploaded again is served without a restart.
    pub fn with_reopen(mut self, reopen: Reopen) -> Self {
        self.reopen = Some(reopen);
        self
    }

    /// Records where this shard's files live so idle cluster peers can read packed sequence
    /// slices directly during cross-shard stage-3 work stealing.
    pub fn with_location(mut self, location: Location) -> Self {
        if let Location::S3 { config, .. } = &location {
            let _ = self.s3.set((**config).clone());
        }
        self.location = Some(location);
        self
    }

    /// Supplies an explicit S3 configuration for reading stolen stage-3 sequence objects from
    /// remote peers (useful in tests or mixed local/S3 clusters).
    pub fn with_s3_config(self, config: S3Config) -> Self {
        let _ = self.s3.set(config);
        self
    }

    /// Sets the minimum remaining slice backlog before spilling stage-3 work to idle peers.
    pub fn with_steal_threshold(mut self, threshold: usize) -> Self {
        self.steal_threshold = threshold;
        self
    }

    /// Whether this shard lives on S3 so idle cluster peers can read its sequence slices directly.
    pub(super) fn can_steal(&self) -> bool {
        matches!(self.location, Some(Location::S3 { .. }))
    }

    /// Minimum remaining slice backlog before attempting stage-3 work stealing.
    pub(super) fn steal_threshold(&self) -> usize {
        self.steal_threshold
    }

    /// Resolves the S3 sequence object location, byte range, and encoded contig table of `entry`
    /// from the active `shard` snapshot for dispatching an `AlignTask` to an idle peer.
    pub(super) fn sequence_target(&self, shard: &Shard, entry: u32) -> Option<SequenceTarget> {
        let Some(Location::S3 { location, config }) = self.location.as_ref() else {
            return None;
        };
        let manifest = shard.manifest();
        let record = manifest.entries.get(entry as usize)?;
        let seq = record.sequence.as_ref()?;
        let file = manifest.sequence_files.get(seq.file)?;
        let seq_location = resolve_s3_relative(location, &file.path);
        let object = S3Object::open(config, &seq_location, file.bytes)
            .ok()?
            .bind_changes(config.changes());
        let etag = object.checked_etag().ok()?;
        if shard.is_stale() {
            return None;
        }
        Some(SequenceTarget {
            etag,
            entry_name: record.name.clone(),
            location: seq_location,
            file_bytes: file.bytes,
            meta: seq.meta_range(),
            offset: seq.offset,
            bytes: seq.bytes,
            table_bytes: seq.table_bytes,
        })
    }

    /// Executes one stolen stage-3 `AlignTask` against the S3 sequence object named in `task`.
    /// Rejects non-`s3://` paths and overflowing byte ranges with `AlignReply::Refused`.
    pub(super) fn align_remote(
        &self,
        task: &AlignTask,
        prepared: &PreparedQuery,
        config: &SearchConfig,
        control: SearchControl<'_>,
        runtime: &tokio::runtime::Handle,
    ) -> Result<AlignReply, ServiceError> {
        if task.bases.len() > MAX_MESSAGE_BYTES / 2 {
            return Ok(AlignReply::Refused {
                reason: "query bases exceed remote alignment limit".into(),
            });
        }
        if !alignment_windows_within_limits(&task.alignment_windows) {
            return Ok(AlignReply::Refused {
                reason: "alignment windows exceed remote alignment limit".into(),
            });
        }
        if !task.sequence_location.starts_with("s3://") {
            return Ok(AlignReply::Refused {
                reason: "remote alignment requires an s3:// sequence location".into(),
            });
        }
        let Some(end) = task.sequence_offset.checked_add(task.sequence_bytes) else {
            return Ok(AlignReply::Refused {
                reason: "sequence range overflow".into(),
            });
        };
        if end > task.sequence_file_bytes {
            return Ok(AlignReply::Refused {
                reason: "sequence range exceeds file length".into(),
            });
        }
        if task.sequence_meta.is_empty() || task.sequence_meta.end > task.sequence_offset {
            return Ok(AlignReply::Refused {
                reason: "invalid sequence metadata range".into(),
            });
        }
        if control.check().is_err() {
            return Ok(AlignReply::Refused {
                reason: "search stopped".into(),
            });
        }
        let s3 = self.s3_for_remote(runtime)?;
        let object = S3Object::open(s3, &task.sequence_location, task.sequence_file_bytes)
            .map_err(IndexError::from)?
            .bind_changes(s3.changes());
        if control.check().is_err() {
            return Ok(AlignReply::Refused {
                reason: "search stopped".into(),
            });
        }
        if !object.checked_etag().is_ok_and(|etag| etag == task.etag) {
            return Ok(AlignReply::Refused {
                reason: "sequence version differs from task".into(),
            });
        }
        let searcher = self.current();
        let packed = searcher.shard().peer_sequence(
            object,
            &task.sequence_location,
            task.sequence_meta.clone(),
            task.sequence_offset..end,
            task.sequence_table_bytes,
        )?;
        if packed.table_arc().encoded_bytes() != task.sequence_table_bytes {
            return Ok(AlignReply::Refused {
                reason: "sequence contig table length differs from task".into(),
            });
        }
        let located = LocatedEntry {
            entry: task.entry,
            coverage_bound: task.coverage_bound,
            containment_estimate: task.containment_estimate,
            alignment_windows: task
                .alignment_windows
                .iter()
                .map(|(contig, ranges)| ContigWindows {
                    contig: *contig,
                    ranges: ranges.iter().map(|&(start, end)| start..end).collect(),
                })
                .collect(),
        };
        let (event, work, resource_incomplete, raised, limited) = searcher.align_remote_entry(
            &packed,
            prepared,
            &located,
            &task.entry_name,
            config,
            control,
        )?;
        let (confirmed, dropped) = match &event {
            EntryEvent::Confirmed { .. } => {
                match Record::from_event(&task.query_name, &task.entry_name, &event)? {
                    Record::Confirmed(record) => (Some(record), None),
                    _ => (None, None),
                }
            }
            EntryEvent::Dropped { reason, .. } => (None, Some(*reason)),
            _ => (None, None),
        };
        Ok(AlignReply::Completed(Box::new(AlignCompleted {
            confirmed,
            dropped,
            work,
            resource_incomplete,
            raised: raised.iter().map(WireLimitNote::from).collect(),
            limited: limited.iter().map(WireLimitNote::from).collect(),
        })))
    }

    fn s3_for_remote(&self, runtime: &tokio::runtime::Handle) -> Result<&S3Config, ServiceError> {
        if let Some(config) = self.s3.get() {
            return Ok(config);
        }
        let config = S3Config::from_environment(S3Limits::default(), runtime.clone())
            .map_err(IndexError::from)?;
        Ok(self.s3.get_or_init(|| config))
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
        self.search_with_pool(request, config, None, None, control, |reply| {
            replies.blocking_send(reply).is_ok()
        });
    }

    /// As `search`, running inside `pool` when given and sending `OutboundFrame::Message`s.
    #[allow(dead_code)]
    pub(super) fn search_frames(
        &self,
        request: &SearchRequest,
        config: &SearchConfig,
        pool: Option<&rayon::ThreadPool>,
        control: SearchControl<'_>,
        replies: &mpsc::Sender<OutboundFrame>,
    ) {
        self.search_with_pool(request, config, pool, None, control, |reply| {
            replies.blocking_send(OutboundFrame::Message(reply)).is_ok()
        });
    }

    /// As `search_frames`, optionally spilling stage-3 work via `stealer`.
    pub(super) fn search_frames_with_stealer(
        &self,
        request: &SearchRequest,
        config: &SearchConfig,
        pool: Option<&rayon::ThreadPool>,
        stealer: Option<&Stage3Stealer<'_>>,
        control: SearchControl<'_>,
        replies: &mpsc::Sender<OutboundFrame>,
    ) {
        self.search_with_pool(request, config, pool, stealer, control, |reply| {
            replies.blocking_send(OutboundFrame::Message(reply)).is_ok()
        });
    }

    fn search_with_pool(
        &self,
        request: &SearchRequest,
        config: &SearchConfig,
        pool: Option<&rayon::ThreadPool>,
        stealer: Option<&Stage3Stealer<'_>>,
        control: SearchControl<'_>,
        mut emit: impl FnMut(Reply) -> bool,
    ) {
        let searcher = self.current();
        let summary = match self.search_events(
            &searcher, request, config, pool, stealer, control, &mut emit,
        ) {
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
    #[allow(clippy::too_many_arguments)]
    fn search_events(
        &self,
        searcher: &Searcher<'_>,
        request: &SearchRequest,
        config: &SearchConfig,
        pool: Option<&rayon::ThreadPool>,
        stealer: Option<&Stage3Stealer<'_>>,
        control: SearchControl<'_>,
        emit: &mut impl FnMut(Reply) -> bool,
    ) -> Result<Record, ServiceError> {
        let shard = searcher.shard();
        let (events, received) = sync_channel(EVENT_QUEUE);
        let query = &request.query_name;
        let skip_debug = !request.include_debug && config.last_stage == SearchStage::Align;
        std::thread::scope(|scope| {
            let search = scope.spawn(move || {
                install(pool, || match stealer {
                    Some(stealer) => {
                        let bound = |located: &LocatedEntry, backlog: usize| {
                            stealer(shard, located, backlog)
                        };
                        searcher.search_with_stealer(
                            &request.bases,
                            request.circular,
                            config,
                            control,
                            &events,
                            &bound,
                        )
                    }
                    None => {
                        searcher.search(&request.bases, request.circular, config, control, &events)
                    }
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

/// Resolves a relative sequence file path next to an S3 index location `s3://bucket/prefix/NAME.jam`.
fn resolve_s3_relative(index_location: &str, relative: &str) -> String {
    let rest = index_location
        .strip_prefix("s3://")
        .unwrap_or(index_location);
    let (bucket, key) = rest.split_once('/').unwrap_or((rest, ""));
    let mut parts: Vec<&str> = key.split('/').collect();
    parts.pop();
    for part in relative.split('/') {
        match part {
            "" | "." => {}
            ".." => drop(parts.pop()),
            part => parts.push(part),
        }
    }
    format!("s3://{bucket}/{}", parts.join("/"))
}

/// Whether `event` is omitted on normal align-level searches when `include_debug` is false.
fn is_debug_event(event: &EntryEvent) -> bool {
    matches!(
        event,
        EntryEvent::Possible { .. } | EntryEvent::Located(..) | EntryEvent::Dropped { .. }
    )
}
