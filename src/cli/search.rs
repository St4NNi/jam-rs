//! `jam search`: search every record of a query file in one or more shards, or on a server, and
//! write the matches.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::memory::{MemoryPlan, align_budget_from, free_room};
use super::rule::RuleArgs;
use super::storage::{CacheArgs, ShardStorage, is_s3, shard_names};
use super::{CliError, output_writer};
use crate::RandomMap;
use crate::index::Shard;
use crate::loss::MaxMiss;
use crate::report::{
    QueryTotals, Record, ReportError, ShardRecord, Status, TSV_HEADER, paf_lines, result_line,
    tsv_line,
};
use crate::search::{
    AlignStageConfig, BatchParts, EntryEvent, PreparedKmers, SearchConfig, SearchControl,
    SearchStage, SearchSummary, Searcher, SharedQuery, in_order, install,
};
use crate::service::{SearchRequest, SearchSettings, ServiceError, bind, parse_address, search};
use crate::storage::lock;
use clap::{Args, ValueEnum};
use iroh::{Endpoint, EndpointAddr, SecretKey};
use rayon::prelude::*;
use std::collections::VecDeque;
use std::io::{BufReader, Read, Seek, Write};
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::sync::atomic::{AtomicBool, AtomicU64, AtomicUsize, Ordering};
use std::sync::mpsc::sync_channel;
use std::time::{Duration, Instant};

/// Events held between the search and the writer.
const EVENT_QUEUE: usize = 64;
/// Shards searched at the same time when one is on S3, so many requests are in flight.
const S3_SHARDS_AT_ONCE: usize = 4;
const PINNED_SHARDS: usize = 8;

/// The most bases that a batch of queries keeps queued, one query longer than this alone. The
/// queued bases are read after the free RAM of the run, so they come out of the 1.5 GiB that
/// the stage 3 budget leaves for each search (`SEARCH_BYTES`), of which the measured searches
/// used at most 979 MiB (see `query_bytes`). Untuned.
const QUEUED_BASES: u64 = 64 << 20;

/// The output format.
#[derive(Clone, Copy, Debug, Eq, PartialEq, ValueEnum)]
enum Format {
    /// One JSON line per reported entry
    Json,
    /// A header line, then one line per confirmed entry: query, assembly, coverage, identity,
    /// covered bases and fragments
    Tsv,
    /// One PAF line per fragment of a confirmed entry
    Paf,
}

/// The options of `jam search`.
#[derive(Debug, Args)]
pub struct SearchArgs {
    /// One or more index files (NAME.jam or s3://bucket/prefix/NAME.jam), then a FASTA file
    /// with the query records; each record is searched on its own, in every shard. With --server
    /// only the query file
    #[arg(required = true, num_args = 1.., value_name = "SHARD... QUERY")]
    paths: Vec<PathBuf>,
    /// Search on the server at NODE_ID@ADDRESS, as `jam serve` prints it, instead of local shards
    #[arg(long, value_parser = parse_address)]
    server: Option<EndpointAddr>,
    /// Treat the queries as circular instead of linear
    #[arg(long)]
    circular: bool,
    /// Leave out the entry named as the query record, so that a record indexed too is not
    /// aligned with itself and gets no line of its own
    #[arg(long)]
    skip_self: bool,
    #[command(flatten)]
    rule: RuleArgs,
    #[command(flatten)]
    cache: CacheArgs,
    /// The miss target: the total chance, per query and matching copy, that jam may lose a copy
    /// through its seed lookups and the pruning of candidates. jam can prove it only for some
    /// query lengths and identities; a query that cannot reach it is searched without pruning
    #[arg(long, default_value_t = MaxMiss::default().chance())]
    max_miss: f64,
    /// The last stage that runs
    #[arg(long, value_enum, default_value = "align")]
    level: SearchStage,
    /// Threads to use [default: all cores]
    #[arg(short, long)]
    threads: Option<usize>,
    /// Shards searched at the same time, each with its threads, which mostly wait for S3 then;
    /// records are still written in shard order [default: 8 with S3 pins, 4 on cold S3, else 1]
    #[arg(long, value_parser = clap::value_parser!(u16).range(1..))]
    shards_at_once: Option<u16>,
    /// Seconds after which the search of each query stops
    #[arg(long)]
    deadline: Option<f64>,
    /// The output format
    #[arg(long, value_enum, default_value = "json")]
    format: Format,
    /// Write to this file instead of the standard output
    #[arg(short, long)]
    output: Option<PathBuf>,
    /// Write a progress line per query to the standard error, with its status, counts and miss
    /// chance; twice (-vv) also the events and full summaries as JSON lines
    #[arg(short, long, action = clap::ArgAction::Count)]
    verbose: u8,
}

/// The shards and the query file of the command line.
struct Inputs<'a> {
    shards: Vec<PathBuf>,
    query: &'a Path,
}

impl SearchArgs {
    fn inputs(&self) -> Result<Inputs<'_>, CliError> {
        let (query, places) = self
            .paths
            .split_last()
            .filter(|(_, places)| !places.is_empty())
            .ok_or_else(|| CliError::Usage("give a shard and a query file".into()))?;
        let mut shards = Vec::new();
        for place in places {
            shards.extend(shard_directories(place)?);
        }
        Ok(Inputs { shards, query })
    }
}

/// The shard directories that one path of the command line stands for. Today a path is one
/// shard. An index directory that lists several shards belongs here: it will return them all.
fn shard_directories(path: &Path) -> Result<Vec<PathBuf>, CliError> {
    Ok(vec![path.to_path_buf()])
}

/// A shard opened for searching, with the name its records carry.
struct NamedShard {
    name: String,
    shard: Shard,
}

fn open_shards(
    directories: &[PathBuf],
    storage: &mut ShardStorage,
    cache: &CacheArgs,
) -> Result<Vec<NamedShard>, CliError> {
    let names = shard_names(directories)?;
    let shards = storage.open_all(directories, cache, false)?;
    let named = names.into_iter().zip(shards);
    Ok(named
        .map(|(name, shard)| NamedShard { name, shard })
        .collect())
}

/// Searches every query record in every shard and writes the records. Fails when a search did
/// not complete, after all records are written.
pub fn run(args: &SearchArgs) -> Result<(), CliError> {
    run_with(args, &RunHooks::default())
}

/// What a test changes of a run.
#[derive(Default)]
struct RunHooks<'a> {
    /// Changes the settings.
    adjust: Option<&'a dyn Fn(&mut SearchConfig)>,
    /// The RAM that the run reads as free at its start.
    free: Option<&'a dyn Fn() -> Option<u64>>,
    /// The stage 3 budget of each query searched alone, from the budget of the run and the
    /// queries searched beside it.
    room: Option<&'a dyn Fn(u64, usize, usize) -> u64>,
    /// The share of the kept events, with the count of their bytes.
    events: Option<(u64, &'a AtomicU64)>,
    /// Counts the groups that end as their kept events pass that share.
    overflows: Option<&'a AtomicUsize>,
    /// Whether every query gets a shared lookup pass.
    shared_pass: bool,
    /// Looks at the batch parts when a search starts to raise a limit.
    #[cfg(test)]
    raising: Option<&'a (dyn Fn(&BatchParts<'_>) + Sync)>,
    /// Takes the bases that the read hints of each group were offered and passed on.
    #[cfg(test)]
    hinted: Option<&'a dyn Fn(u64, u64)>,
}

/// The events of one query in one shard kept while it is searched beside other queries, with
/// their bytes counted in `held` for as long as they are kept.
struct KeptEvents<'a> {
    events: Vec<EntryEvent>,
    bytes: u64,
    held: &'a AtomicU64,
}

impl<'a> KeptEvents<'a> {
    fn new(held: &'a AtomicU64) -> Self {
        Self {
            events: Vec::new(),
            bytes: 0,
            held,
        }
    }

    /// Keeps `event` while the events of all queries fit `room`; once they do not, `full` is
    /// set and this and every later event of the group fail, which stops their searches.
    fn keep(&mut self, event: EntryEvent, room: u64, full: &AtomicBool) -> Result<(), CliError> {
        if full.load(Ordering::Relaxed) {
            return Err(CliError::EventShareFull);
        }
        let bytes = event.held_bytes();
        let held = self.held.fetch_add(bytes, Ordering::Relaxed) + bytes;
        self.bytes += bytes;
        self.events.push(event);
        if held > room {
            full.store(true, Ordering::Relaxed);
            return Err(CliError::EventShareFull);
        }
        Ok(())
    }
}

impl Drop for KeptEvents<'_> {
    fn drop(&mut self) {
        self.held.fetch_sub(self.bytes, Ordering::Relaxed);
    }
}

/// As `run`, with the changes of `hooks`.
fn run_with(args: &SearchArgs, hooks: &RunHooks<'_>) -> Result<(), CliError> {
    if let Some(note) = args.rule.rule().identity_note() {
        eprintln!("jam: {note}");
    }
    if let Some(server) = &args.server {
        if args.skip_self {
            return Err(CliError::Usage(
                "--skip-self works only with local shards".into(),
            ));
        }
        return run_remote(args, server);
    }
    let mut config = settings_of(args)?.apply(&SearchConfig::default())?;
    if let Some(adjust) = hooks.adjust {
        adjust(&mut config);
    }
    // One thread pool for the whole run; the searches run on it and build none of their own.
    let pool = Some(
        rayon::ThreadPoolBuilder::new()
            .num_threads(args.threads.unwrap_or(0))
            .build()
            .map_err(crate::search::SearchError::from)?,
    );
    let inputs = args.inputs()?;
    let on_s3 = inputs.shards.iter().any(|path| is_s3(path));
    let at_once = match (args.shards_at_once, on_s3) {
        (Some(count), _) => usize::from(count),
        (None, true) => S3_SHARDS_AT_ONCE,
        (None, false) => 1,
    };
    let mut storage = ShardStorage::new()?;
    storage.search = true;
    storage.set_searches(at_once);
    if on_s3 && args.shards_at_once.is_none() {
        storage.pinned_searches = Some(PINNED_SHARDS);
    }
    let initial_free = hooks.free.map_or_else(free_room, |free| free());
    let preload = super::memory::search_budget(initial_free);
    if preload > 0
        && inputs.shards.iter().any(|path| {
            !is_s3(path) && crate::storage::LocalFile::open(path).is_ok_and(|file| file.is_ceph())
        })
        && multiple_queries(inputs.query)
    {
        storage.set_ram_load(preload, true);
    }
    let mut shards = {
        let extra = args
            .cache
            .open_pool(if on_s3 { inputs.shards.len() } else { 0 }, pool.as_ref())?;
        install(extra.as_ref().or(pool.as_ref()), || {
            open_shards(&inputs.shards, &mut storage, &args.cache)
        })?
    };
    let at_once = storage.searches();
    if let Some(line) = storage.budget_line().filter(|_| args.verbose > 0) {
        eprintln!("{line}");
    }
    // The RAM free once the shards are open gives the plan of the run and the stage 3 budget
    // of every query searched alone, as before batches and tables take any.
    let free = hooks.free.map_or_else(free_room, |free| free());
    let plan = MemoryPlan::of(free, storage.ram_budget(), at_once);
    if args.verbose > 1 {
        eprintln!("{}", plan.line());
    }
    // A single query also reuses locator and color pages, without preloading whole files.
    let room = preload.min(plan.tables) / shards.len().max(1) as u64;
    let pages: u64 = shards.iter_mut().map(|s| s.shard.reserve_pages(room)).sum();
    let taken = storage.ram_budget().saturating_add(plan.held(pages));
    config.align.memory_budget = align_budget_from(free, taken, at_once);
    // A lone query reads each cluster in one go, and nothing after it reads them again.
    config.release_clusters = inputs.query.is_file() && !multiple_queries(inputs.query);
    let mut searchers = shards
        .iter()
        .map(|open| Searcher::new(&open.shard))
        .collect::<Result<Vec<_>, _>>()?;
    if let Some((first, rest)) = searchers.split_first_mut() {
        for searcher in rest {
            searcher.share_workspace(first);
        }
    }
    let mut sink = Sink::new(args)?;
    storage.set_tables_bytes(plan.joint(pages));
    let local = LocalRun::new(
        args,
        hooks.shared_pass,
        config,
        pool.as_ref(),
        &shards,
        &searchers,
        plan,
        at_once,
    );
    let budget = match args.deadline {
        Some(_) => 0,
        None => batch_keys(plan.batch),
    };
    let budget = (budget, QUEUED_BASES);
    let together = SearchConfig {
        align: AlignStageConfig {
            memory_budget: 0,
            ..config.align
        },
        ..config
    };
    let own_held = AtomicU64::new(0);
    let (event_room, kept_bytes) = hooks.events.unwrap_or((plan.events, &own_held));
    let full = AtomicBool::new(false);
    let mut limited = 0;
    let incomplete = each_batch(
        inputs.query,
        budget,
        |seq| local.batch_cost(seq),
        |batch, shares| {
            local.search_batch(
                batch,
                shares,
                &together,
                hooks,
                (event_room, kept_bytes, &full),
                &mut sink,
                &mut limited,
            )
        },
    )?;
    // Closing the cache drains in-flight hints before taking the process totals.
    drop(storage);
    finish_local_run(&local, &sink, limited, incomplete)
}

/// Shared state for a local `jam search` run across all query batches.
struct LocalRun<'a> {
    args: &'a SearchArgs,
    shared_pass: bool,
    config: SearchConfig,
    pool: Option<&'a rayon::ThreadPool>,
    shards: &'a [NamedShard],
    searchers: &'a [Searcher<'a>],
    names: Vec<RandomMap<&'a str, u32>>,
    first_of: Vec<usize>,
    parts_of: Vec<(bool, bool)>,
    plan: MemoryPlan,
    at_once: usize,
    workers: usize,
    active: AtomicUsize,
}

impl<'a> LocalRun<'a> {
    #[allow(clippy::too_many_arguments)]
    fn new(
        args: &'a SearchArgs,
        shared_pass: bool,
        config: SearchConfig,
        pool: Option<&'a rayon::ThreadPool>,
        shards: &'a [NamedShard],
        searchers: &'a [Searcher<'a>],
        plan: MemoryPlan,
        at_once: usize,
    ) -> Self {
        let names = if args.skip_self {
            shards
                .iter()
                .map(|open| {
                    open.shard
                        .manifest()
                        .entries
                        .iter()
                        .enumerate()
                        .map(|(at, entry)| (entry.name.as_str(), at as u32))
                        .collect()
                })
                .collect()
        } else {
            Vec::new()
        };
        let scheme = |shard: usize| shards[shard].shard.manifest().parameters.scheme;
        let first_of: Vec<usize> = (0..shards.len())
            .map(|shard| {
                (0..shard)
                    .find(|&other| scheme(other) == scheme(shard))
                    .unwrap_or(shard)
            })
            .collect();
        let parts_of = match args.deadline {
            None => shared_parts(&first_of),
            Some(_) => vec![(false, false); shards.len()],
        };
        let workers = pool.map_or_else(rayon::current_num_threads, |pool| {
            pool.current_num_threads()
        });
        Self {
            args,
            shared_pass,
            config,
            pool,
            shards,
            searchers,
            names,
            first_of,
            parts_of,
            plan,
            at_once,
            workers,
            active: AtomicUsize::new(0),
        }
    }

    fn skipped(&self, shard: usize, name: &str) -> Option<u32> {
        self.names.get(shard)?.get(name).copied()
    }

    fn batch_cost(&self, sequence: &[u8]) -> Option<u64> {
        let length = sequence.len() as u64;
        // One pass serves every shard of a seed scheme, so its first shard counts all sketches.
        let benefits = |(shard, searcher): (usize, &Searcher<'_>)| {
            let sketch = (self.first_of.iter().zip(self.searchers))
                .filter(|&(&first, _)| first == shard)
                .map(|(_, other)| other.sketch_bytes())
                .fold(0, u64::saturating_add);
            let bytes = sketch.max(searcher.sketch_bytes());
            searcher.shares_sketch(bytes, length, self.args.circular, &self.config)
        };
        // Queue the window index and per-shard metadata in 32-byte units. The pass
        // charges actual filtered keys and splits only when they exceed the remaining room.
        (self.shared_pass || self.searchers.iter().enumerate().any(benefits))
            .then_some(2 * length + 8 * self.searchers.len() as u64)
    }

    fn max_lookups(&self, sequence: &[u8]) -> u64 {
        let length = sequence.len() as u64;
        let bound = |searcher: &Searcher<'_>| {
            searcher.lookup_bound(length, self.args.circular, &self.config)
        };
        self.searchers.iter().map(bound).max().unwrap_or(0)
    }

    fn shared_bytes_for(&self, sequence: &[u8], config: &SearchConfig) -> Vec<u64> {
        let length = sequence.len() as u64;
        let bytes = (0..self.shards.len()).map(|shard| {
            self.parts_of[shard].1.then(|| {
                let searcher = &self.searchers[shard];
                let shards = self
                    .first_of
                    .iter()
                    .filter(|&&first| first == shard)
                    .count();
                searcher.shared_estimate(length, self.args.circular, config, self.workers, shards)
            })
        });
        shared_bytes(bytes, self.plan.together)
    }

    fn share(
        &self,
        sequence: &[u8],
        config: &SearchConfig,
        kmers: &[Option<PreparedKmers>],
    ) -> Vec<Option<SharedQuery>> {
        let most = self.shared_bytes_for(sequence, config);
        // The seed schemes after the first take its prepared query, so one table is made.
        let mut made: Vec<Option<SharedQuery>> = Vec::with_capacity(self.shards.len());
        for (shard, ((limit, searcher), &(share_part, _))) in (most.into_iter())
            .zip(self.searchers.iter())
            .zip(self.parts_of.iter())
            .enumerate()
        {
            let cached = kmers.iter().enumerate().any(|(index, prepared)| {
                self.first_of[index] == shard
                    && prepared.as_ref().is_some_and(PreparedKmers::has_lookups)
            });
            let limit = if cached { 0 } else { limit };
            let parts = (limit, made.iter().flatten().next());
            let shared = share_part.then(|| {
                // The seed files of every shard of this scheme, so only lookups one may hold are
                // kept; with no room for lookups none are made, so none are needed.
                let files: Vec<_> = (0..self.shards.len())
                    .filter(|&other| limit > 0 && self.first_of[other] == shard)
                    .map(|other| self.searchers[other].shard().seed_file())
                    .collect();
                install(self.pool, || {
                    let circular = self.args.circular;
                    searcher.share_query_for(sequence, circular, config, parts, &files)
                })
            });
            made.push(shared);
        }
        made
    }

    /// Searches query `index` of `batch` in every shard on all threads and writes its records.
    fn search_alone(
        &self,
        batch: &[(String, Vec<u8>)],
        index: usize,
        (kmers, seeds): (Vec<Option<PreparedKmers>>, &[Option<PreparedKmers>]),
        hooks: &RunHooks<'_>,
        sink: &mut Sink,
        limited: &mut usize,
    ) -> Result<usize, CliError> {
        let (name, sequence) = &batch[index];
        sink.totals = QueryTotals::new(name);
        let query = Query::new(name, sequence, self.args.deadline);
        let (start, beside) = (
            self.config.align.memory_budget,
            self.active.load(Ordering::Relaxed),
        );
        let budget = hooks.room.map_or(start, |room| {
            room(start, beside, kmers.iter().flatten().count())
        });
        let config = SearchConfig {
            align: AlignStageConfig {
                memory_budget: budget,
                ..self.config.align
            },
            ..self.config
        };
        let shared = self.share(sequence, &config, &kmers);
        let shared_of = |shard: usize| shared[self.first_of[shard]].as_ref();
        let batch_parts = BatchParts {
            seeds,
            shared: &shared,
            hints: None,
            #[cfg(test)]
            raising: hooks.raising,
        };
        if self.at_once == 1 {
            let searched = self
                .shards
                .iter()
                .zip(self.searchers)
                .zip(kmers)
                .enumerate();
            for (shard, ((open, searcher), kmers)) in searched {
                let write = |event: EntryEvent| sink.event(open, name, &event);
                let config = SearchConfig {
                    skip_entry: self.skipped(shard, name),
                    ..config
                };
                let parts = (kmers, shared_of(shard), batch_parts);
                let summary = search_one(
                    self.args, self.pool, searcher, &config, &query, parts, write,
                )?;
                *limited += note_limits(name, &open.name, &summary);
                sink.record(&open.name, Record::summary(name, &summary))?;
            }
        } else {
            let kmers: Vec<Mutex<Option<PreparedKmers>>> =
                kmers.into_iter().map(Mutex::new).collect();
            let run = |shard: usize, write: &mut EventWriter<'_>| {
                let kmers = lock(&kmers[shard]).take();
                let config = SearchConfig {
                    skip_entry: self.skipped(shard, name),
                    ..config
                };
                let parts = (kmers, shared_of(shard), batch_parts);
                let searcher = &self.searchers[shard];
                search_one(
                    self.args, self.pool, searcher, &config, &query, parts, write,
                )
            };
            sink.stream_shards(
                self.shards,
                self.at_once,
                self.plan.events,
                name,
                limited,
                run,
            )?;
        }
        sink.finish_query()
    }

    /// Runs one batch of queries, searching small groups concurrently when the memory plan allows
    /// and falling back to solo execution when an entry passes a limit or kept events overflow.
    #[allow(clippy::too_many_arguments)]
    fn search_batch(
        &self,
        batch: &[(String, Vec<u8>)],
        shares: bool,
        together: &SearchConfig,
        hooks: &RunHooks<'_>,
        (event_room, kept_bytes, full): (u64, &AtomicU64, &AtomicBool),
        sink: &mut Sink,
        limited: &mut usize,
    ) -> Result<usize, CliError> {
        let pairs: Vec<(&[u8], bool)> = (batch.iter())
            .map(|(_, sequence)| (sequence.as_slice(), self.args.circular))
            .collect();
        let mut remaining = self.plan.batch;
        let mut prepared = vec![Vec::new(); self.searchers.len()];
        let mut seeds = Vec::new();
        let mut groups = vec![Vec::new(); self.searchers.len()];
        for (index, &first) in self.first_of.iter().enumerate() {
            groups[first].push(index);
        }
        groups.retain(|group| !group.is_empty());
        let parallel = self.pool.is_some() && self.shards.iter().any(|open| open.shard.is_remote());
        let width = if parallel { self.at_once.max(1) } else { 1 };
        for wave in groups.chunks(width) {
            let limit = remaining / wave.len() as u64;
            let make = |group: &Vec<usize>| {
                if shares && batch.len() > 1 && limit > 0 {
                    let files: Vec<_> = group
                        .iter()
                        .map(|&i| self.searchers[i].shard().seed_file())
                        .collect();
                    self.searchers[group[0]].prepare_group(&files, &pairs, &self.config, limit)
                } else {
                    vec![vec![None; batch.len()]; group.len()]
                }
            };
            let results: Vec<_> = install(self.pool, || {
                if wave.len() > 1 {
                    wave.par_iter().map(make).collect()
                } else {
                    wave.iter().map(make).collect()
                }
            });
            for (&index, keys) in wave.iter().flatten().zip(results.into_iter().flatten()) {
                for shared in PreparedKmers::batches(&keys) {
                    remaining = remaining.saturating_sub(shared.held_bytes());
                    seeds.push(Some(shared.clone()));
                }
                prepared[index] = keys;
            }
        }
        // A group can abandon any suffix. Its solo retries still need the same seed handles.
        let kmers_of = |index: usize| prepared.iter().map(|kmers| kmers[index].clone()).collect();
        let together_ok = batch.len() > 1 && self.at_once == 1 && self.workers > 1;
        let mut incomplete = 0;
        let mut first = 0;
        while first < batch.len() {
            let count = if together_ok && !full.load(Ordering::Relaxed) {
                let next = &batch[first..batch.len().min(first + self.workers)];
                let bytes = |(_, sequence): &(String, Vec<u8>)| {
                    let (length, lookups) = (sequence.len() as u64, self.max_lookups(sequence));
                    let shared = self.shared_bytes_for(sequence, together).iter().sum();
                    query_bytes(length, lookups, self.workers, shared)
                };
                // The read hints of a group allocate at most this, out of the same room.
                let room = self.plan.together.saturating_sub(BatchParts::HINT_BYTES);
                group_size(next.iter().map(bytes), room)
            } else {
                1
            };
            if count < 2 {
                incomplete += self.search_alone(
                    batch,
                    first,
                    (kmers_of(first), &seeds),
                    hooks,
                    sink,
                    limited,
                )?;
                first += 1;
                continue;
            }
            match self.search_group(
                batch,
                first,
                count,
                together,
                &kmers_of,
                hooks,
                (event_room, kept_bytes, full),
                sink,
                &mut incomplete,
            ) {
                Ok(()) => first += count,
                Err(GroupEnd::Failed(error)) => return Err(error),
                Err(GroupEnd::Alone(index)) => {
                    incomplete += self.search_alone(
                        batch,
                        index,
                        (kmers_of(index), &seeds),
                        hooks,
                        sink,
                        limited,
                    )?;
                    first = index + 1;
                }
            }
        }
        Ok(incomplete)
    }

    /// Searches `count` queries starting at `first` concurrently and streams their buffered
    /// results in order, stopping the group early if kept events overflow or a limit is passed.
    /// The queries share their read hints in each shard until the group ends, before any retry.
    #[allow(clippy::too_many_arguments)]
    fn search_group(
        &self,
        batch: &[(String, Vec<u8>)],
        first: usize,
        count: usize,
        together: &SearchConfig,
        kmers_of: &(impl Fn(usize) -> Vec<Option<PreparedKmers>> + Sync),
        hooks: &RunHooks<'_>,
        (event_room, kept_bytes, full): (u64, &AtomicU64, &AtomicBool),
        sink: &mut Sink,
        incomplete: &mut usize,
    ) -> Result<(), GroupEnd> {
        // A `GroupHints`, so a range that one query hinted is not hinted again by another.
        let hints = Default::default();
        let parts = BatchParts {
            hints: Some(&hints),
            ..BatchParts::default()
        };
        let run = |offset: usize| {
            self.active.fetch_add(1, Ordering::Relaxed);
            let index = first + offset;
            let (name, sequence) = &batch[index];
            let query = Query::new(name, sequence, self.args.deadline);
            let prepared = kmers_of(index);
            let shared = self.share(sequence, together, &prepared);
            let mut results = Vec::new();
            for (shard, kmers) in prepared.into_iter().enumerate() {
                let mut events = KeptEvents::new(kept_bytes);
                let keep = |event| events.keep(event, event_room, full);
                let config = SearchConfig {
                    skip_entry: self.skipped(shard, name),
                    ..*together
                };
                let parts = (kmers, shared[self.first_of[shard]].as_ref(), parts);
                let searcher = &self.searchers[shard];
                let summary =
                    search_one(self.args, self.pool, searcher, &config, &query, parts, keep);
                let failed = summary.is_err();
                results.push((events, summary));
                if failed {
                    break;
                }
            }
            self.active.fetch_sub(1, Ordering::Relaxed);
            results
        };
        let ended = in_order(count, count, run, |offset, results| {
            let index = first + offset;
            let results = results.unwrap_or_else(|panic| std::panic::resume_unwind(panic));
            if full.load(Ordering::Relaxed) {
                if let Some(overflows) = hooks.overflows {
                    overflows.fetch_add(1, Ordering::Relaxed);
                }
                return Err(GroupEnd::Alone(index));
            }
            let passed = (results.iter()).any(|(_, summary)| {
                (summary.as_ref()).is_ok_and(|s| !s.raised.is_empty() || !s.limited.is_empty())
            });
            if passed {
                return Err(GroupEnd::Alone(index));
            }
            self.write_group_query(&batch[index].0, results, sink, incomplete)
                .map_err(GroupEnd::Failed)
        });
        let counts = hints.counts();
        #[cfg(test)]
        if let Some(hinted) = hooks.hinted {
            hinted(counts.offered_bases, counts.passed_bases);
        }
        if self.args.verbose > 1 {
            eprintln!(
                "jam: {count} queries at once hinted {} of {} locator buckets and {} of {} bases",
                counts.passed_buckets,
                counts.offered_buckets,
                counts.passed_bases,
                counts.offered_bases
            );
        }
        ended
    }

    fn write_group_query(
        &self,
        name: &str,
        results: QueryResults<'_>,
        sink: &mut Sink,
        incomplete: &mut usize,
    ) -> Result<(), CliError> {
        sink.totals = QueryTotals::new(name);
        for (open, (events, summary)) in self.shards.iter().zip(results) {
            for event in &events.events {
                sink.event(open, name, event)?;
            }
            let summary = summary?;
            sink.record(&open.name, Record::summary(name, &summary))?;
        }
        *incomplete += sink.finish_query()?;
        Ok(())
    }
}

fn finish_local_run(
    local: &LocalRun<'_>,
    sink: &Sink,
    limited: usize,
    incomplete: usize,
) -> Result<(), CliError> {
    let from = || {
        local
            .searchers
            .first()
            .and_then(|searcher| searcher.target_length(&local.config))
    };
    sink.hint(&local.config, from)?;
    if limited > 0 {
        eprintln!(
            "jam: {limited} entries were decided within their limits, as the memory budget \
             could not raise a limit they passed; the lines above name them, and the JSON lines \
             of those confirmed have a \"limited\" field"
        );
    }
    if local.args.verbose >= 1 {
        eprintln!("{}", crate::storage::StorageCounts::process_line());
    }
    match incomplete {
        0 => Ok(()),
        count => Err(CliError::Incomplete(count)),
    }
}

/// Why a group of queries searched at the same time ended before all were written.
enum GroupEnd {
    /// Writing the records failed.
    Failed(CliError),
    /// The query at this index of the batch is searched again alone.
    Alone(usize),
}

/// Searches every query record on the server and writes its records as a local search does.
/// Fails when a shard did not complete, after all records are written.
fn run_remote(args: &SearchArgs, server: &EndpointAddr) -> Result<(), CliError> {
    let [query] = args.paths.as_slice() else {
        return Err(CliError::Usage(
            "with --server give only the query file".into(),
        ));
    };
    let settings = settings_of(args)?;
    let deadline_ms = args
        .deadline
        .map(|seconds| (seconds * 1_000.0).ceil() as u64);
    let mut sink = Sink::new(args)?;
    let runtime = client_runtime().map_err(ServiceError::from)?;
    let endpoint = runtime.block_on(bind(SecretKey::generate(), &[]))?;
    let incomplete = each_query(query, |name, sequence| {
        let request = SearchRequest {
            query_name: name.to_string(),
            bases: sequence.to_vec(),
            circular: args.circular,
            settings: settings.clone(),
            deadline_ms,
            local_only: false,
            include_debug: args.verbose >= 2 || args.level != SearchStage::Align,
        };
        runtime.block_on(search_remote(&endpoint, server, &request, &mut sink))
    })?;
    match incomplete {
        0 => Ok(()),
        count => Err(CliError::Incomplete(count)),
    }
}

fn client_runtime() -> std::io::Result<tokio::runtime::Runtime> {
    tokio::runtime::Builder::new_current_thread()
        .enable_all()
        .build()
}

/// Writes the records of one remote search as they arrive; returns 1 when a shard did not
/// complete.
async fn search_remote(
    endpoint: &Endpoint,
    server: &EndpointAddr,
    request: &SearchRequest,
    sink: &mut Sink,
) -> Result<usize, CliError> {
    let mut answer = search(endpoint, server.clone(), request).await?;
    sink.totals = QueryTotals::new(&request.query_name);
    while let Some(record) = answer.next().await?.and_then(|reply| reply.into_record()) {
        sink.record(&record.shard, record.record)?;
    }
    sink.finish_query()
}

/// Calls `search` with the name (first word of the id) and the bases of every record
/// of the query file, and sums the incomplete queries it returns. Fails on a file without
/// records.
fn each_query(
    path: &Path,
    mut search: impl FnMut(&str, &[u8]) -> Result<usize, CliError>,
) -> Result<usize, CliError> {
    let query_error = |source| CliError::Query {
        path: path.to_path_buf(),
        source,
    };
    let mut reader = needletail::parse_fastx_file(path).map_err(query_error)?;
    let (mut records, mut incomplete) = (0, 0);
    while let Some(record) = reader.next() {
        let record = record.map_err(query_error)?;
        records += 1;
        incomplete += search(&first_word(record.id()), &record.seq())?;
    }
    match records {
        0 => Err(CliError::NoQueries(path.to_path_buf())),
        _ => Ok(incomplete),
    }
}

/// Queue admission uses 32-byte units for the window index and query metadata.
fn batch_keys(bytes: u64) -> u64 {
    bytes / 32
}

// Only peek through a separate reader for regular files. Pipes must be consumed once.
fn multiple_queries(path: &Path) -> bool {
    if !path.is_file() {
        return false;
    }
    let Ok(mut reader) = needletail::parse_fastx_file(path) else {
        return false;
    };
    (0..2).all(|_| matches!(reader.next(), Some(Ok(_))))
}

/// Calls `search` with batches of query records (name, the first word of the id, and bases), in
/// file order, and whether they share a lookup pass, and sums the incomplete queries it returns.
/// Bound queued bases and metadata separately from the filtered keys in the shared pass.
fn each_batch(
    path: &Path,
    (budget, bases): (u64, u64),
    lookups: impl Fn(&[u8]) -> Option<u64>,
    mut search: impl FnMut(&[(String, Vec<u8>)], bool) -> Result<usize, CliError>,
) -> Result<usize, CliError> {
    let query_error = |source| CliError::Query {
        path: path.to_path_buf(),
        source,
    };
    let mut reader = needletail::parse_fastx_file(path).map_err(query_error)?;
    let (mut records, mut incomplete) = (0, 0);
    let (mut batch, mut used): (Vec<(String, Vec<u8>)>, u64) = (Vec::new(), 0);
    let (mut shares, mut queued) = (false, 0u64);
    while let Some(record) = reader.next() {
        let record = record.map_err(query_error)?;
        records += 1;
        // Decided on the bases of the record, which are copied into a batch only after the
        // search of the batch before; until then only the reader's buffer holds this one query.
        let sequence = record.seq();
        let length = sequence.len() as u64;
        let (cost, limit, pass) = match lookups(&sequence) {
            Some(cost) => (cost, budget, true),
            None => (length, bases, false),
        };
        drop(sequence);
        let joins = budget > 0
            && shares == pass
            && used.saturating_add(cost) <= limit
            && queued.saturating_add(length) <= bases;
        if !batch.is_empty() && !joins {
            incomplete += search(&batch, shares)?;
            (batch, used, queued) = (Vec::new(), 0, 0);
        }
        shares = pass;
        batch.push((first_word(record.id()), record.seq().into_owned()));
        used = used.saturating_add(cost);
        queued = queued.saturating_add(length);
    }
    if !batch.is_empty() {
        incomplete += search(&batch, shares)?;
    }
    match records {
        0 => Err(CliError::NoQueries(path.to_path_buf())),
        _ => Ok(incomplete),
    }
}

/// Writes a line on the standard error for each entry of `shard` that passed a limit of stage 3:
/// decided once the limit was raised, or within its limits. Returns how many were decided within
/// their limits.
fn note_limits(query: &str, shard: &str, summary: &SearchSummary) -> usize {
    for line in summary.raised.iter().chain(&summary.limited) {
        eprintln!("jam: query {query}, shard {shard}: {line}");
    }
    summary.limited.len()
}

/// One query record.
struct Query<'a> {
    name: &'a str,
    sequence: &'a [u8],
    deadline: Option<Instant>,
}

impl<'a> Query<'a> {
    fn new(name: &'a str, sequence: &'a [u8], seconds: Option<f64>) -> Self {
        Self {
            name,
            sequence,
            deadline: seconds.map(|seconds| Instant::now() + Duration::from_secs_f64(seconds)),
        }
    }
}

/// Searches `query` in one shard, with the held seed keys of a shared pass and the parts that the
/// shards of its seed scheme share, when given, and gives each event to `write` as it comes.
fn search_one(
    args: &SearchArgs,
    pool: Option<&rayon::ThreadPool>,
    searcher: &Searcher<'_>,
    config: &SearchConfig,
    query: &Query<'_>,
    parts: (Option<PreparedKmers>, Option<&SharedQuery>, BatchParts<'_>),
    mut write: impl FnMut(EntryEvent) -> Result<(), CliError>,
) -> Result<SearchSummary, CliError> {
    let stop = AtomicBool::new(false);
    let control = SearchControl {
        deadline: query.deadline,
        stop: &stop,
    };
    let (sender, receiver) = sync_channel(EVENT_QUEUE);
    // A write error returns at once; the dropped receiver then stops the search.
    std::thread::scope(|scope| {
        let search = scope.spawn(|| {
            let (sequence, circular) = (query.sequence, args.circular);
            let summary = install(pool, || {
                searcher.search_prepared(sequence, circular, config, control, &sender, parts)
            });
            drop(sender);
            summary
        });
        for event in receiver {
            if args.verbose >= 2
                || match &event {
                    EntryEvent::Confirmed { .. } => true,
                    EntryEvent::Possible { .. } => args.level == SearchStage::Sketch,
                    EntryEvent::Located(..) => args.level == SearchStage::Locate,
                    EntryEvent::Dropped { .. } | EntryEvent::Unfinished { .. } => false,
                }
            {
                write(event)?;
            }
        }
        search
            .join()
            .map_err(|_| CliError::Panic)?
            .map_err(|source| CliError::Search {
                query: query.name.to_string(),
                source,
            })
    })
}

/// The events and the summary of one query in each shard, up to the first that failed.
type QueryResults<'a> = Vec<(KeptEvents<'a>, Result<SearchSummary, CliError>)>;

/// The most bytes that the search of one query of `length` bases with `lookups` lookups takes on
/// `threads` threads beside the open shards, also when its lookups are made once for several
/// shards (`shared`). Measured on worm as peak RSS above `jam stats` (1,364 MiB) on the index of
/// 1,000 assemblies, at 0.95 and 0.8 on 1 and 8 threads, for 32 searches of 1 kb to 2 Mb: 8 to
/// 516 MiB on one thread and 250 to 979 MiB on eight, the most for 2 Mb at 0.8. The bound takes
/// 256 MiB, 48 MiB per thread, 16 bytes for each lookup of one batch of lookups (2^24 at most)
/// and 256 bytes per base: 18 percent above the measurement of 2 Mb at 0.8 on eight threads and
/// more above all others. Lookups made once for several shards take `shared` bytes on top.
fn query_bytes(length: u64, lookups: u64, threads: usize, shared: u64) -> u64 {
    let batch = lookups.min(1 << 24);
    let per_thread = (48u64 << 20).saturating_mul(threads.max(1) as u64);
    (256u64 << 20)
        .saturating_add(per_thread)
        .saturating_add(batch.saturating_mul(16))
        .saturating_add(length.saturating_mul(256))
        .saturating_add(shared)
}

/// The bytes of the lookups that each shard makes once for all shards of its seed scheme, from
/// `bytes`, the bytes of those that may make them: in shard order, as long as all together fit
/// `room`, and 0 for the others, which look up in batches.
fn shared_bytes(bytes: impl Iterator<Item = Option<u64>>, room: u64) -> Vec<u64> {
    let mut total = 0u64;
    let made = bytes.map(|bytes| {
        let sum = total.saturating_add(bytes.unwrap_or(0));
        match bytes {
            Some(bytes) if sum <= room => {
                total = sum;
                bytes
            }
            _ => 0,
        }
    });
    made.collect()
}

/// How many of the queries with estimated `bytes` (in file order) are searched at the same time:
/// the most from the first whose bytes together fit `room`, at least one, so a query of any
/// size that does not fit is searched alone.
fn group_size(bytes: impl Iterator<Item = u64>, room: u64) -> usize {
    let mut total = 0u64;
    let fits = bytes.take_while(|&bytes| {
        total = total.saturating_add(bytes);
        total <= room
    });
    fits.count().max(1)
}

/// Which shards make the parts of a query once for their seed scheme, from the first shard of
/// the scheme of each shard, and whether those parts hold its lookups: a scheme of two shards or
/// more makes both; a scheme of one shard makes parts without lookups when another scheme makes
/// parts, so that every search of the query takes the one prepared query.
fn shared_parts(first_of: &[usize]) -> Vec<(bool, bool)> {
    let users = |shard: usize| first_of.iter().filter(|&&first| first == shard).count();
    let any = (0..first_of.len()).any(|shard| users(shard) > 1);
    (0..first_of.len())
        .map(|shard| {
            let lookups = users(shard) > 1;
            (lookups || any && first_of[shard] == shard, lookups)
        })
        .collect()
}

/// The search settings of the command line, checked; the threads and the deadline stay local.
fn settings_of(args: &SearchArgs) -> Result<SearchSettings, CliError> {
    if args.threads == Some(0) {
        return Err(CliError::Usage("--threads must be at least 1".into()));
    }
    if args
        .deadline
        .is_some_and(|seconds| !(seconds > 0.0 && seconds.is_finite()))
    {
        return Err(CliError::Usage(
            "--deadline must be a number of seconds above 0".into(),
        ));
    }
    if args.format != Format::Json && args.level != SearchStage::Align {
        return Err(CliError::Usage(
            "--format tsv and paf need --level align".into(),
        ));
    }
    let mut settings = SearchSettings::of(&SearchConfig::default());
    settings.last_stage = args.level;
    settings.rule = args.rule.rule();
    settings.max_miss = args.max_miss;
    settings.apply(&SearchConfig::default())?;
    Ok(settings)
}

fn first_word(id: &[u8]) -> String {
    let id = String::from_utf8_lossy(id);
    id.split_whitespace().next().unwrap_or_default().to_string()
}

type EventWriter<'a> = dyn FnMut(EntryEvent) -> Result<(), CliError> + 'a;

enum ShardMessage {
    Event(EntryEvent),
    Done(Box<Result<SearchSummary, CliError>>),
}

// Blocking later shards on a full queue can strand every shared Rayon worker.
// Spill only their rendered lines and keep the first shard streaming.
struct PendingShard {
    lines: tempfile::SpooledTempFile,
    summary: Option<Box<Result<SearchSummary, CliError>>>,
}

impl PendingShard {
    fn new(room: u64, width: usize) -> Self {
        // Leave room for geometric growth of the in-memory byte vector.
        let share = room / width as u64 / 2;
        let limit = if share < 8 { 0 } else { share as usize };
        Self {
            lines: tempfile::spooled_tempfile(limit),
            summary: None,
        }
    }

    fn keep(&mut self, debug: bool, line: &str) -> std::io::Result<()> {
        let header = (line.len() as u64) << 1 | u64::from(debug);
        self.lines.write_all(&header.to_le_bytes())?;
        self.lines.write_all(line.as_bytes())
    }

    fn drain(&mut self, sink: &mut Sink) -> std::io::Result<()> {
        let mut left = self.lines.stream_position()?;
        self.lines.rewind()?;
        let mut reader = BufReader::new(&mut self.lines);
        while left > 0 {
            let mut header = [0; 8];
            reader.read_exact(&mut header)?;
            let header = u64::from_le_bytes(header);
            let length = header >> 1;
            sink.line(header & 1 != 0, reader.by_ref().take(length))?;
            left -= 8 + length;
        }
        Ok(())
    }
}

/// The output of a search: results on the writer, progress and debug lines on the standard
/// error.
struct Sink {
    writer: Box<dyn Write>,
    format: Format,
    level: SearchStage,
    verbose: u8,
    /// The summary of the query being searched.
    totals: QueryTotals,
    /// The queries searched, those over the target, and the largest miss chance among them.
    seen: MissCount,
}

/// How many queries missed `--max-miss`.
#[derive(Default)]
struct MissCount {
    queries: u64,
    over: u64,
    worst: f64,
}

impl MissCount {
    /// The hint line for stderr, if any query was over the target. `from` is the length from
    /// which queries reach it, when known.
    fn hint(&self, max_miss: f64, identity: f64, from: Option<u64>) -> Option<String> {
        if self.over == 0 {
            return None;
        }
        let (over, queries) = (self.over, self.queries);
        let worst = if self.worst >= 0.01 {
            format!("{:.2}", self.worst)
        } else {
            format!("{:.1e}", self.worst)
        };
        let mut line = format!(
            "jam: {over} of {queries} queries are above the miss target --max-miss {max_miss} at -i {identity} \
             (worst-case bound up to {worst})"
        );
        if let Some(length) = from {
            line += &format!(
                "; at this identity the bound reaches it from about {}",
                rounded(length)
            );
        }
        Some(line + ". -v shows each query.")
    }
}

/// A length in bases rounded up to three digits, as bases or kb.
fn rounded(length: u64) -> String {
    let digits = length.to_string().len() as u32;
    let step = 10u64.pow(digits.saturating_sub(if length < 10_000 { 3 } else { 2 }));
    let up = length.div_ceil(step) * step;
    if up < 10_000 {
        let text = up.to_string();
        let (head, tail) = text.split_at(text.len() - 3);
        format!(
            "{head}{}{tail} bases",
            if head.is_empty() { "" } else { "," }
        )
    } else {
        format!("{} kb", up / 1_000)
    }
}

impl Sink {
    fn new(args: &SearchArgs) -> Result<Self, CliError> {
        let mut writer = output_writer(args.output.as_deref())?;
        if args.format == Format::Tsv {
            writeln!(writer, "{TSV_HEADER}")?;
        }
        Ok(Self {
            writer,
            format: args.format,
            level: args.level,
            verbose: args.verbose,
            totals: QueryTotals::new(""),
            seen: MissCount::default(),
        })
    }

    /// Writes the hint on the standard error when some queries missed `--max-miss`, with the
    /// length from which queries reach it, which `from` computes only then.
    fn hint(
        &self,
        config: &SearchConfig,
        from: impl FnOnce() -> Option<u64>,
    ) -> Result<(), CliError> {
        if self.seen.over == 0 {
            return Ok(());
        }
        let (miss, identity) = (config.max_miss.chance(), config.rule.min_identity);
        if let Some(line) = self.seen.hint(miss, identity, from()) {
            writeln!(std::io::stderr(), "{line}")?;
        }
        Ok(())
    }

    fn stream_shards(
        &mut self,
        shards: &[NamedShard],
        width: usize,
        room: u64,
        name: &str,
        limited: &mut usize,
        run: impl Fn(usize, &mut EventWriter<'_>) -> Result<SearchSummary, CliError> + Sync,
    ) -> Result<(), CliError> {
        std::thread::scope(|scope| {
            let (sender, receiver) = sync_channel(0);
            let start = |index| {
                let (sender, run) = (sender.clone(), &run);
                scope.spawn(move || {
                    let mut write = |event| {
                        sender
                            .send((index, ShardMessage::Event(event)))
                            .map_err(|_| CliError::EventShareFull)
                    };
                    let result = catch_unwind(AssertUnwindSafe(|| run(index, &mut write)))
                        .unwrap_or(Err(CliError::Panic));
                    let _ = sender.send((index, ShardMessage::Done(Box::new(result))));
                });
                PendingShard::new(room, width)
            };
            let mut pending: VecDeque<_> = (0..shards.len().min(width)).map(start).collect();
            let mut next = 0;
            while !pending.is_empty() {
                let (index, message) = receiver.recv().map_err(|_| CliError::Panic)?;
                let slot = &mut pending[index - next];
                let open = &shards[index];
                match message {
                    ShardMessage::Event(event) => {
                        let record = Self::entry_record(open, name, &event)?;
                        self.emit(&open.name, record, (index != next).then_some(slot))?;
                    }
                    ShardMessage::Done(result) => slot.summary = Some(result),
                }
                while let Some(result) = pending.front_mut().and_then(|slot| slot.summary.take()) {
                    pending.pop_front();
                    let summary = (*result)?;
                    let shard = &shards[next].name;
                    *limited += note_limits(name, shard, &summary);
                    self.record(shard, Record::summary(name, &summary))?;
                    next += 1;
                    if next + pending.len() < shards.len() {
                        pending.push_back(start(next + pending.len()));
                    }
                    if let Some(slot) = pending.front_mut() {
                        slot.drain(self)?;
                    }
                }
            }
            Ok(())
        })
    }

    fn event(
        &mut self,
        open: &NamedShard,
        query: &str,
        event: &EntryEvent,
    ) -> Result<(), CliError> {
        self.record(&open.name, Self::entry_record(open, query, event)?)
    }

    fn entry_record(
        open: &NamedShard,
        query: &str,
        event: &EntryEvent,
    ) -> Result<Record, ReportError> {
        let index = event.entry();
        let entry = (open.shard.manifest().entries.get(index as usize))
            .ok_or(ReportError::UnknownEntry(index))?;
        Record::from_event(query, &entry.name, event)
    }

    /// Writes the result lines of a record of `shard` and its debug line with -vv, and adds a
    /// summary to the totals of the query.
    fn record(&mut self, shard: &str, record: Record) -> Result<(), CliError> {
        if let Record::Summary(summary) = &record {
            self.totals.add(summary);
        }
        self.emit(shard, record, None)
    }

    fn emit(
        &mut self,
        shard: &str,
        record: Record,
        mut pending: Option<&mut PendingShard>,
    ) -> Result<(), CliError> {
        let lines = self.result_lines(&record)?;
        let verbose = self.verbose;
        let mut write = |debug, line: &str| match &mut pending {
            Some(slot) => slot.keep(debug, line),
            None => self.line(debug, line.as_bytes()),
        };
        if verbose >= 2 && !matches!(record, Record::Confirmed(_)) {
            let shard = shard.to_string();
            let debug = serde_json::to_string(&ShardRecord { shard, record })?;
            write(true, &debug)?;
        }
        for line in lines {
            write(false, &line)?;
        }
        Ok(())
    }

    fn line(&mut self, debug: bool, mut line: impl Read) -> std::io::Result<()> {
        let mut stderr;
        let output: &mut dyn Write = if debug {
            stderr = std::io::stderr().lock();
            &mut stderr
        } else {
            &mut self.writer
        };
        std::io::copy(&mut line, output)?;
        output.write_all(b"\n")
    }

    /// The output lines of one record: its compact JSON line, or the PAF lines of a confirmed
    /// entry.
    fn result_lines(&self, record: &Record) -> Result<Vec<String>, CliError> {
        Ok(match (self.format, record) {
            (Format::Json, _) => result_line(record, self.level)?.into_iter().collect(),
            (Format::Paf, Record::Confirmed(confirmed)) => {
                paf_lines(&confirmed.query, &confirmed.decision)
            }
            (Format::Tsv, Record::Confirmed(confirmed)) => vec![tsv_line(confirmed)],
            (Format::Tsv | Format::Paf, _) => Vec::new(),
        })
    }

    /// Flushes, then writes the progress line with -v, else the problem line of a query that did
    /// not complete, on the standard error. Returns 1 when the query did not complete, else 0.
    fn finish_query(&mut self) -> Result<usize, CliError> {
        self.writer.flush()?;
        self.seen.queries += 1;
        if self.totals.over_target() {
            self.seen.over += 1;
            self.seen.worst = self.seen.worst.max(self.totals.miss());
        }
        if self.verbose >= 1 {
            writeln!(std::io::stderr(), "{}", self.totals.progress())?;
        } else if let Some(problem) = self.totals.problem() {
            writeln!(std::io::stderr(), "{problem}")?;
        }
        Ok(usize::from(self.totals.status() != Status::Complete))
    }
}

#[cfg(test)]
mod tests {
    use super::{
        AtomicU64, AtomicUsize, BatchParts, CliError, MemoryPlan, MissCount, Ordering, RunHooks,
        SearchArgs, SearchConfig, batch_keys, each_batch, group_size, query_bytes, run_with,
        shared_bytes, shared_parts,
    };
    use crate::cli::Cli;
    use crate::test_support::{gated_shard, random_bases, rng, test_shard};
    use clap::Parser;
    use std::ffi::OsStr;
    use std::path::{Path, PathBuf};

    #[test]
    fn client_drives_tasks() {
        let runtime = super::client_runtime().unwrap();
        assert_eq!(
            runtime.handle().runtime_flavor(),
            tokio::runtime::RuntimeFlavor::CurrentThread
        );
        let task = runtime.spawn(async { tokio::task::yield_now().await });
        runtime.block_on(task).unwrap();
    }

    #[test]
    fn hint_when_over() {
        let mut seen = MissCount {
            queries: 10,
            ..MissCount::default()
        };
        assert_eq!(seen.hint(0.001, 0.8, Some(600_000)), None);
        seen.over = 3;
        seen.worst = 0.39;
        let line = seen.hint(0.001, 0.8, Some(598_123)).unwrap();
        assert!(line.starts_with(
            "jam: 3 of 10 queries are above the miss target --max-miss 0.001 at -i 0.8"
        ));
        assert!(line.contains("up to 0.39"));
        assert!(line.contains("from about 600 kb."), "{line}");
        assert!(
            seen.hint(0.001, 0.95, Some(1_248))
                .unwrap()
                .contains("about 1,250 bases.")
        );
    }

    #[test]
    fn preload_needs_reuse() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("queries.fa");
        std::fs::write(&path, b">first\nAA\n").unwrap();
        assert!(!super::multiple_queries(&path));
        std::fs::write(&path, b">first\nAA\n>second\nCC\n").unwrap();
        assert!(super::multiple_queries(&path));
    }

    /// Queries with a shared pass fill a batch up to the budget of keys, queries without one
    /// form batches of their own, both up to the queued bases, and with a budget of 0 every
    /// query is alone.
    #[test]
    fn batches_by_kind() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("queries.fa");
        let lengths = [30, 30, 30, 40, 40, 30];
        let records: String = (lengths.iter().enumerate())
            .map(|(at, &length)| format!(">q{at}\n{}\n", "ACGT".repeat(length / 4 + 1)))
            .collect();
        std::fs::write(&path, records).unwrap();
        // Queries of 40 bases or more have no shared pass; the others cost 5 keys each.
        let lookups = |sequence: &[u8]| (sequence.len() < 40).then_some(5);
        let bounded = |budget, bases| {
            let mut seen = Vec::new();
            let search = |batch: &[(String, Vec<u8>)], shares| {
                seen.push((batch.iter().map(|(name, _)| name.clone()).collect(), shares));
                Ok(0)
            };
            each_batch(&path, (budget, bases), lookups, search).unwrap();
            seen
        };
        let batches = |budget| bounded(budget, 1 << 26);
        let names =
            |names: &[&str]| -> Vec<String> { names.iter().map(|n| n.to_string()).collect() };
        assert_eq!(
            batches(10),
            vec![
                (names(&["q0", "q1"]), true),
                (names(&["q2"]), true),
                (names(&["q3", "q4"]), false),
                (names(&["q5"]), true),
            ]
        );
        assert_eq!(batches(0).len(), 6);
        // The queued bases (32 or 44 per query) bound batches of both kinds, and a query longer
        // than the bound is a batch alone.
        assert_eq!(
            bounded(100, 64),
            vec![
                (names(&["q0", "q1"]), true),
                (names(&["q2"]), true),
                (names(&["q3"]), false),
                (names(&["q4"]), false),
                (names(&["q5"]), true),
            ]
        );
        assert_eq!(bounded(100, 20).len(), 6);
    }

    /// Queries join the queries searched at the same time while their estimated bytes on all
    /// threads fit the room; a query of any size that does not fit is searched alone, and a group
    /// never takes more bytes than the room.
    #[test]
    fn group_by_room() {
        let gib = 1u64 << 30;
        let gene = query_bytes(1_299, 1_299 * 76, 8, 0);
        // 256 MiB, 8 threads of 48 MiB, 16 bytes for each of 98,724 lookups and 256 per base.
        assert_eq!(
            gene,
            (256 << 20) + 8 * (48 << 20) + 16 * 98_724 + 256 * 1_299
        );
        assert_eq!(group_size(std::iter::repeat_n(gene, 8), 6 * gib), 8);
        assert_eq!(group_size(std::iter::repeat_n(gene, 8), 2 * gib), 3);
        let long = query_bytes(2_000_000, 2_000_000 * 2_776, 8, 16 * 2_000_000 * 2_776);
        assert!(long > 64 * gib);
        assert_eq!(group_size([long, gene].into_iter(), 16 * gib), 1);
        assert_eq!(group_size([gene, long, gene].into_iter(), 16 * gib), 1);
        assert_eq!(group_size([gene; 3].into_iter(), 0), 1);
        for room in [0, gib, 4 * gib, 16 * gib, 256 * gib] {
            for bytes in [vec![gene; 64], vec![3 * gib, gib, gene, 2 * gib, gene]] {
                let count = group_size(bytes.iter().copied(), room);
                let total: u64 = bytes[..count].iter().sum();
                assert!(count == 1 || total <= room, "{room} {count}");
                assert!(count == bytes.len() || total + bytes[count] > room);
            }
        }
    }

    /// Every seed scheme makes the parts of a query once as soon as one scheme has two shards or
    /// more, so all searches take one prepared query; only those schemes make the lookups once.
    /// Shards A/A/B have first shards 0, 0 and 2.
    #[test]
    fn parts_by_scheme() {
        let (no, parts, both) = ((false, false), (true, false), (true, true));
        assert_eq!(shared_parts(&[0]), [no]);
        assert_eq!(shared_parts(&[0, 0]), [both, no]);
        assert_eq!(shared_parts(&[0, 1]), [no, no]);
        assert_eq!(shared_parts(&[0, 0, 2]), [both, no, parts]);
        assert_eq!(shared_parts(&[0, 1, 1]), [parts, both, no]);
        assert_eq!(shared_parts(&[0, 0, 2, 2]), [both, no, both, no]);
        assert_eq!(shared_parts(&[0, 1, 0, 3]), [both, parts, no, parts]);
    }

    /// Shards make the lookups of a query once for their seed scheme while the bytes of all of
    /// them fit the room; the others, and shards that may not, look up in batches.
    #[test]
    fn shared_by_room() {
        let bytes = [Some(3), None, Some(4), Some(2), Some(5)];
        let shared = |room| shared_bytes(bytes.into_iter(), room);
        assert_eq!(shared(14), [3, 0, 4, 2, 5]);
        assert_eq!(shared(13), [3, 0, 4, 2, 0]);
        assert_eq!(shared(8), [3, 0, 4, 0, 0]);
        assert_eq!(shared(5), [3, 0, 0, 2, 0]);
        assert_eq!(shared(0), [0; 5]);
        for room in 0..16 {
            assert!(shared(room).iter().sum::<u64>() <= room);
        }
    }

    /// Admission units grow with the batch share of the memory plan.
    #[test]
    fn batch_keys_by_ram() {
        let gib = 1u64 << 30;
        let keys = |bytes| batch_keys(MemoryPlan::of(Some(bytes), 0, 1).batch);
        assert_eq!(keys(16 * gib), 25 << 22);
        assert_eq!(keys(256 * gib), 445 << 22);
        assert_eq!(keys(2 * gib), 1 << 21);
        for (bytes, wanted) in [(0, 0), (31, 0), (32, 1)] {
            assert_eq!(batch_keys(bytes), wanted, "{bytes}");
        }
    }

    #[test]
    fn charge_every_shard() {
        let small = tempfile::tempdir().unwrap();
        let large = tempfile::tempdir().unwrap();
        let mut random = rng(94);
        let shards =
            [(small.path(), 500), (large.path(), 1_000_000)].map(|(dir, size)| super::NamedShard {
                name: dir.display().to_string(),
                shard: test_shard(dir, &[vec![random_bases(&mut random, size)]]),
            });
        let searchers = shards
            .each_ref()
            .map(|open| super::Searcher::new(&open.shard).unwrap());
        let paths = [
            small.path().join("shard.jam"),
            large.path().join("shard.jam"),
        ];
        let args = search_args(&paths, Path::new("queries.fa"), "1", Path::new("out"));
        let mut config = SearchConfig::default();
        config.rule.min_identity = 1.0;
        let plan = MemoryPlan::of(None, 0, 1);
        let run = super::LocalRun::new(&args, false, config, None, &shards, &searchers, plan, 1);
        let query = [b'A'; 1_024];
        let length = query.len() as u64;
        assert!(!searchers[0].shares_lookups(length, false, &config));
        assert!(searchers[1].shares_lookups(length, false, &config));
        assert_eq!(run.batch_cost(&query), Some(2 * length + 16));
    }

    /// The sketches of one seed scheme count together; those of two schemes never do.
    #[test]
    fn sum_scheme_sketches() {
        let dirs = [(); 3].map(|_| tempfile::tempdir().unwrap());
        let mut random = rng(95);
        let shards: [crate::index::Shard; 3] = std::array::from_fn(|at| {
            let entries = [vec![random_bases(&mut random, 400_000)]];
            if at < 2 {
                test_shard(dirs[at].path(), &entries)
            } else {
                gated_shard(dirs[at].path(), &entries)
            }
        });
        let searchers = shards
            .each_ref()
            .map(|shard| super::Searcher::new(shard).unwrap());
        let mut config = SearchConfig::default();
        config.rule.min_identity = 1.0;
        let alone = |at: usize, length| !searchers[at].shares_lookups(length, false, &config);
        // A length that neither shard shares alone, but its scheme shares for both.
        let length_of = |first: usize, other: usize| {
            let bytes = searchers[first].sketch_bytes() + searchers[other].sketch_bytes();
            (64..65_536).step_by(64).find(|&length| {
                alone(first, length)
                    && alone(other, length)
                    && searchers[first].shares_sketch(bytes, length, false, &config)
            })
        };
        let cost = |ids: [usize; 2], length: u64| {
            let named = ids.map(|at| super::NamedShard {
                name: at.to_string(),
                shard: crate::index::Shard::open(&dirs[at].path().join("shard.jam")).unwrap(),
            });
            let searchers =
                (named.each_ref()).map(|open| super::Searcher::new(&open.shard).unwrap());
            let paths = ids.map(|at| dirs[at].path().join("shard.jam"));
            let args = search_args(&paths, Path::new("queries.fa"), "1", Path::new("out"));
            let plan = MemoryPlan::of(None, 0, 1);
            let run = super::LocalRun::new(&args, false, config, None, &named, &searchers, plan, 1);
            run.batch_cost(&vec![b'A'; length as usize])
        };
        let same = length_of(0, 1).unwrap();
        assert_eq!(cost([0, 1], same), Some(2 * same + 16));
        // Summed under the keys of the gated scheme, both would share.
        let mixed = length_of(2, 0).unwrap();
        assert_eq!(cost([0, 2], mixed), None);
    }

    /// The arguments of `jam search` on `shard` and `queries` with `threads`, written to `out`.
    fn search_args(shards: &[PathBuf], queries: &Path, threads: &str, out: &Path) -> SearchArgs {
        #[derive(Parser)]
        struct Line {
            #[command(flatten)]
            search: SearchArgs,
        }
        let words = (shards.iter().map(|shard| shard.as_os_str())).chain([queries.as_os_str()]);
        let more = ["-t", threads, "-o"].map(OsStr::new);
        let line = ["jam".as_ref()].into_iter().chain(words).chain(more);
        Line::parse_from(line.chain([out.as_os_str()])).search
    }

    /// A shard of three entries in `directory` and in each of `others`, and a file of queries
    /// that copy parts of them, one of them in all entries, with a query of a few bases third
    /// when `short`.
    fn queries_and_shards(
        directory: &Path,
        others: &[&Path],
        short: bool,
    ) -> (Vec<PathBuf>, PathBuf) {
        let mut random = rng(0x5010);
        let shared = random_bases(&mut random, 2_000);
        let entries: Vec<Vec<Vec<u8>>> = (0..3)
            .map(|_| vec![[random_bases(&mut random, 20_000), shared.clone()].concat()])
            .collect();
        let directories = [directory].into_iter().chain(others.iter().copied());
        // Each shard has its own name, as records name their shard.
        let shards = (directories.enumerate().map(|(at, directory)| {
            test_shard(directory, &entries);
            let named = directory.join(format!("shard{at}.jam"));
            std::fs::rename(directory.join("shard.jam"), &named).unwrap();
            named
        }))
        .collect();
        let mut pieces = vec![
            entries[0][0][1_000..3_000].to_vec(),
            entries[1][0][5_000..6_500].to_vec(),
            entries[2][0][9_000..11_000].to_vec(),
            shared.clone(),
            entries[0][0][15_000..16_500].to_vec(),
        ];
        if short {
            pieces.insert(2, b"ACGTACGT".to_vec());
        }
        let text: String = (pieces.iter().enumerate())
            .map(|(at, piece)| format!(">q{at}\n{}\n", String::from_utf8_lossy(piece)))
            .collect();
        let queries = directory.join("queries.fa");
        std::fs::write(&queries, text).unwrap();
        (shards, queries)
    }

    fn sorted(path: &Path) -> Vec<String> {
        let mut lines: Vec<String> = std::fs::read_to_string(path)
            .unwrap()
            .lines()
            .map(String::from)
            .collect();
        lines.sort_unstable();
        lines
    }

    #[test]
    fn shared_query_deadline() {
        use super::{Query, Searcher, Shard, search_one};
        use crate::search::{Completion, Stopped};
        let directory = tempfile::tempdir().unwrap();
        let second = tempfile::tempdir().unwrap();
        let (paths, queries) = queries_and_shards(directory.path(), &[second.path()], false);
        let mut args = search_args(&paths, &queries, "1", &directory.path().join("out"));
        args.deadline = Some(3600.0);
        let sequence = random_bases(&mut rng(19), 2000);
        let mut query = Query::new("one", &sequence, args.deadline);
        query.deadline = Some(std::time::Instant::now());
        for path in paths {
            let shard = Shard::open(&path).unwrap();
            let searcher = Searcher::new(&shard).unwrap();
            let parts = (None, None, BatchParts::default());
            let config = SearchConfig::default();
            let fail = |_| panic!("expired query ran");
            let summary = search_one(&args, None, &searcher, &config, &query, parts, fail).unwrap();
            assert!(matches!(
                summary.completion,
                Completion::Stopped(Stopped::Deadline)
            ));
        }
    }

    #[test]
    fn delayed_shard_output() {
        use super::{EntryEvent, NamedShard, PendingShard, SearchStage, SearchSummary, Sink};
        let directory = tempfile::tempdir().unwrap();
        let second = tempfile::tempdir().unwrap();
        let (paths, queries) = queries_and_shards(directory.path(), &[second.path()], false);
        let out = directory.path().join("ordered");
        let mut args = search_args(&paths, &queries, "1", &out);
        args.level = SearchStage::Sketch;
        let mut sink = Sink::new(&args).unwrap();
        let shards: Vec<_> = paths
            .iter()
            .enumerate()
            .map(|(index, path)| NamedShard {
                name: index.to_string(),
                shard: super::Shard::open(path).unwrap(),
            })
            .collect();
        let ready = std::sync::Barrier::new(2);
        let room = 256;
        let mut slot = PendingShard::new(room, 2);
        slot.keep(false, &"x".repeat(128)).unwrap();
        assert!(slot.lines.is_rolled());
        for budget in [room, 0] {
            sink.stream_shards(&shards, 2, budget, "query", &mut 0, |index, write| {
                let mut send = || {
                    write(EntryEvent::Possible {
                        entry: index as u32,
                        coverage_bound: 100,
                        containment_estimate: index as f64,
                    })
                };
                if index == 1 {
                    for _ in 0..4096 {
                        send()?;
                    }
                }
                ready.wait();
                send()?;
                Ok(SearchSummary {
                    query_length: 100,
                    seed_mismatches: 0,
                    completion: crate::search::Completion::Complete,
                    sketch: Default::default(),
                    locate: Default::default(),
                    align: Default::default(),
                    times: Default::default(),
                    raised: Vec::new(),
                    limited: Vec::new(),
                })
            })
            .unwrap();
        }
        sink.writer.flush().unwrap();
        let text = std::fs::read_to_string(out).unwrap();
        let lines: Vec<_> = text.lines().collect();
        assert_eq!(lines.len(), 2 * 4098);
        for group in lines.as_chunks::<4098>().0 {
            assert_ne!(group[0], group[1]);
            assert!(group[1..].iter().all(|line| *line == group[1]));
        }
    }

    /// Queries searched at the same time in two shards whose entries pass a limit are searched
    /// again alone, once the other queries of their group have ended, and the group starts again
    /// after each; they give the records of one thread and of the default limits.
    #[test]
    fn solo_rerun_same() {
        let (directory, second) = (tempfile::tempdir().unwrap(), tempfile::tempdir().unwrap());
        let (shard, queries) = queries_and_shards(directory.path(), &[second.path()], false);
        let out = |name: &str| directory.path().join(name);
        let tiny = |config: &mut SearchConfig| config.align.max_fragment_bytes = 1;
        let (beside, reads) = (AtomicUsize::new(0), AtomicUsize::new(0));
        let (free, budget) = start_free();
        let (one_free, four_free) = (start_free().0, start_free().0);
        let room = |start: u64, running: usize, _: usize| {
            assert_eq!(start, budget);
            beside.fetch_max(running, Ordering::Relaxed);
            reads.fetch_add(1, Ordering::Relaxed);
            retry_budget(4)
        };
        let default = RunHooks {
            free: Some(&free),
            ..RunHooks::default()
        };
        let one = RunHooks {
            adjust: Some(&tiny),
            free: Some(&one_free),
            room: None,
            events: None,
            overflows: None,
            raising: None,
            hinted: None,
            shared_pass: false,
        };
        let (raises, parts) = (AtomicUsize::new(0), AtomicUsize::new(0));
        let raising = released(&raises, &parts);
        let four = RunHooks {
            adjust: Some(&tiny),
            free: Some(&four_free),
            room: Some(&room),
            events: None,
            overflows: None,
            raising: Some(&raising),
            hinted: None,
            shared_pass: true,
        };
        run_with(
            &search_args(&shard, &queries, "1", &out("default")),
            &default,
        )
        .unwrap();
        run_with(&search_args(&shard, &queries, "1", &out("one")), &one).unwrap();
        run_with(&search_args(&shard, &queries, "4", &out("four")), &four).unwrap();
        // Each query raised in each shard after its group ended, with the held seeds of both
        // shards and the lookups made once to let go.
        assert_eq!(raises.load(Ordering::Relaxed), 10);
        assert_eq!(parts.load(Ordering::Relaxed), 30);
        let default = sorted(&out("default"));
        assert_eq!(default.len(), 14, "{default:?}");
        assert_eq!(sorted(&out("one")), default);
        assert_eq!(sorted(&out("four")), default);
        assert_eq!(beside.load(Ordering::Relaxed), 0);
        assert_eq!(reads.load(Ordering::Relaxed), 5);
        let names = |name| -> Vec<String> {
            let text = std::fs::read_to_string(out(name)).unwrap();
            let mut names: Vec<String> = (text.lines())
                .map(|line| line.split('"').nth(3).unwrap_or_default().to_string())
                .collect();
            names.dedup();
            names
        };
        assert_eq!(names("four"), names("default"));
    }

    fn retry_budget(threads: usize) -> u64 {
        let align = super::AlignStageConfig {
            max_fragment_bytes: 1,
            ..Default::default()
        };
        align.footprint(threads) + 4096
    }

    /// A look at the batch parts when a search starts to raise a limit: no held seeds of any
    /// shard and no lookups made once are left. Counts the raises and the handles let go.
    fn released<'a>(
        raises: &'a AtomicUsize,
        parts: &'a AtomicUsize,
    ) -> impl Fn(&BatchParts<'_>) + Sync + 'a {
        move |batch| {
            let handles = batch.seeds.iter().flatten().count();
            parts.fetch_add(
                handles + batch.shared.iter().flatten().count(),
                Ordering::Relaxed,
            );
            raises.fetch_add(1, Ordering::Relaxed);
            assert!(
                !batch.holds_any(),
                "a raise starts with held seeds or lookups"
            );
        }
    }

    /// Free RAM for one run: 4,608 MiB across the two start reads (pre-open and post-open), then
    /// 256 MiB less at any later read; stage 3 budget for one search at start is 3,072 MiB less
    /// the decoded blocks and open packs of the plan, which a raise keeps.
    fn start_free() -> (impl Fn() -> Option<u64>, u64) {
        let reads = AtomicUsize::new(0);
        let free = move || {
            let later = reads.fetch_add(1, Ordering::Relaxed) > 1;
            Some((4_608u64 - if later { 256 } else { 0 }) << 20)
        };
        let held = MemoryPlan::of(Some(4_608 << 20), 0, 1).held(0);
        assert!(held > 0);
        (free, (3_072 << 20) - held)
    }

    /// An early query of a batch whose entry passes a limit is searched again alone with the
    /// budget of the start of the run, and the batch gives the records of one thread and of the
    /// default limits.
    #[test]
    fn early_rerun_same() {
        let directory = tempfile::tempdir().unwrap();
        let (shard, queries) = queries_and_shards(directory.path(), &[], false);
        let out = |name: &str| directory.path().join(name);
        // The windows of the third query, about 19 kb, pass this limit; those of the others not.
        let narrow = |config: &mut SearchConfig| config.align.max_window_bases = 17_000;
        let (free, budget) = start_free();
        let (one_free, four_free) = (start_free().0, start_free().0);
        let reads = AtomicUsize::new(0);
        let room = |start: u64, _: usize, _: usize| {
            assert_eq!(start, budget);
            reads.fetch_add(1, Ordering::Relaxed);
            start
        };
        let default = RunHooks {
            free: Some(&free),
            ..RunHooks::default()
        };
        let one = RunHooks {
            adjust: Some(&narrow),
            free: Some(&one_free),
            room: None,
            events: None,
            overflows: None,
            raising: None,
            hinted: None,
            shared_pass: false,
        };
        let four = RunHooks {
            adjust: Some(&narrow),
            free: Some(&four_free),
            room: Some(&room),
            events: None,
            overflows: None,
            raising: None,
            hinted: None,
            shared_pass: false,
        };
        run_with(
            &search_args(&shard, &queries, "1", &out("default")),
            &default,
        )
        .unwrap();
        run_with(&search_args(&shard, &queries, "1", &out("one")), &one).unwrap();
        run_with(&search_args(&shard, &queries, "4", &out("four")), &four).unwrap();
        let default = sorted(&out("default"));
        assert_eq!(sorted(&out("one")), default);
        assert_eq!(sorted(&out("four")), default);
        // Only the third query was searched alone; the others were searched at the same time.
        assert_eq!(reads.load(Ordering::Relaxed), 1);
    }

    /// Queries searched at the same time whose kept events pass their share stop; they and the
    /// rest of the run are searched one at a time and give the records of one thread, in its
    /// query order, on one, two and four threads, and no kept bytes are left counted. With a
    /// shared pass and limits that every query passes, each of these searches lets go of the
    /// held seeds of both shards and the lookups made once before it raises.
    #[test]
    fn events_overflow_same() {
        let (directory, second) = (tempfile::tempdir().unwrap(), tempfile::tempdir().unwrap());
        let (shard, queries) = queries_and_shards(directory.path(), &[second.path()], false);
        let out = |name: &str| directory.path().join(name);
        let names = |name: &str| -> Vec<String> {
            let text = std::fs::read_to_string(out(name)).unwrap();
            let mut names: Vec<String> = (text.lines())
                .map(|line| line.split('"').nth(3).unwrap_or_default().to_string())
                .collect();
            names.dedup();
            names
        };
        let default = RunHooks::default();
        run_with(&search_args(&shard, &queries, "1", &out("one")), &default).unwrap();
        assert_eq!(sorted(&out("one")).len(), 14);
        let tiny = |config: &mut SearchConfig| config.align.max_fragment_bytes = 1;
        for threads in ["1", "2", "4"] {
            let (free, budget) = start_free();
            let (kept, reads) = (AtomicU64::new(0), AtomicUsize::new(0));
            let (raises, parts) = (AtomicUsize::new(0), AtomicUsize::new(0));
            let overflows = AtomicUsize::new(0);
            let raising = released(&raises, &parts);
            let room = |start: u64, _: usize, handles: usize| {
                assert_eq!(start, budget);
                if reads.fetch_add(1, Ordering::Relaxed) == 0 {
                    assert_eq!(handles, shard.len(), "solo rerun lost its prepared seeds");
                }
                retry_budget(threads.parse().unwrap())
            };
            let small = RunHooks {
                adjust: Some(&tiny),
                free: Some(&free),
                room: Some(&room),
                events: Some((1, &kept)),
                overflows: Some(&overflows),
                raising: Some(&raising),
                hinted: None,
                shared_pass: true,
            };
            let name = format!("small{threads}");
            let mut args = search_args(&shard, &queries, threads, &out(&name));
            // Debug output keeps the first Possible event even when alignment passes a limit.
            args.verbose = 2;
            run_with(&args, &small).unwrap();
            assert_eq!(sorted(&out(&name)), sorted(&out("one")), "{threads}");
            assert_eq!(names(&name), names("one"), "{threads}");
            assert_eq!(kept.load(Ordering::Relaxed), 0, "{threads}");
            // A group formed on two and four threads and stopped at its first event; then every
            // query is searched alone.
            let grouped = usize::from(threads != "1");
            assert_eq!(overflows.load(Ordering::Relaxed), grouped, "{threads}");
            assert_eq!(reads.load(Ordering::Relaxed), 5, "{threads}");
            assert_eq!(raises.load(Ordering::Relaxed), 10, "{threads}");
            assert_eq!(parts.load(Ordering::Relaxed), 30, "{threads}");
        }
    }

    /// A query that fails among queries searched at the same time fails the run after the
    /// records of the queries before it, as on one thread.
    #[test]
    fn failed_query_same() {
        let directory = tempfile::tempdir().unwrap();
        let (shard, queries) = queries_and_shards(directory.path(), &[], true);
        let out = |name: &str| directory.path().join(name);
        let hooks = RunHooks::default();
        let one = run_with(&search_args(&shard, &queries, "1", &out("one")), &hooks);
        let four = run_with(&search_args(&shard, &queries, "4", &out("four")), &hooks);
        assert!(matches!(one, Err(CliError::Search { .. })), "{one:?}");
        assert!(matches!(four, Err(CliError::Search { .. })), "{four:?}");
        let written = sorted(&out("one"));
        assert!(!written.is_empty());
        assert_eq!(sorted(&out("four")), written);
    }

    #[test]
    fn seed_mismatches_rejected() {
        let line = [
            "jam",
            "search",
            "shard",
            "query.fa",
            "--seed-mismatches",
            "1",
        ];
        assert!(Cli::try_parse_from(line).is_err());
    }

    #[test]
    fn shared_stem_search() {
        let root = tempfile::tempdir().unwrap();
        let (s00, s01) = (root.path().join("s00"), root.path().join("s01"));
        std::fs::create_dir_all(&s00).unwrap();
        std::fs::create_dir_all(&s01).unwrap();
        let mut random = rng(0x5011);
        let entries = vec![vec![random_bases(&mut random, 20_000)]];
        test_shard(&s00, &entries);
        test_shard(&s01, &entries);
        let p0 = s00.join("shard-0000.jam");
        let p1 = s01.join("shard-0000.jam");
        std::fs::rename(s00.join("shard.jam"), &p0).unwrap();
        std::fs::rename(s01.join("shard.jam"), &p1).unwrap();
        let mut storage = super::ShardStorage::new().unwrap();
        let opened = super::open_shards(
            &[p0.clone(), p1.clone()],
            &mut storage,
            &super::CacheArgs::default(),
        )
        .unwrap();
        let names: Vec<&str> = opened.iter().map(|s| s.name.as_str()).collect();
        assert_eq!(names, ["s00/shard-0000", "s01/shard-0000"]);
        let queries = root.path().join("q.fa");
        let query = String::from_utf8_lossy(&entries[0][0][1_000..3_000]);
        std::fs::write(&queries, format!(">q0\n{query}\n")).unwrap();
        let out = root.path().join("out.jsonl");
        run_with(
            &search_args(&[p0, p1], &queries, "2", &out),
            &RunHooks::default(),
        )
        .unwrap();
        let lines: Vec<String> = std::fs::read_to_string(&out)
            .unwrap()
            .lines()
            .map(String::from)
            .collect();
        assert_eq!(lines.len(), 2, "{lines:?}");
    }

    /// Queries searched at the same time with the read hints of their group give the records of
    /// one thread, in its query order, circular and linear and with a query that leaves out the
    /// entry of its name. No group hints more bases than its searches offered, and all fewer.
    #[test]
    fn grouped_hints_same() {
        let (directory, second) = (tempfile::tempdir().unwrap(), tempfile::tempdir().unwrap());
        let (shard, queries) = queries_and_shards(directory.path(), &[second.path()], false);
        // The second query copies entry 1, whose name it takes.
        let text = std::fs::read_to_string(&queries).unwrap();
        std::fs::write(&queries, text.replace(">q1\n", ">entry1\n")).unwrap();
        let out = |name: &str| directory.path().join(name);
        let names = |name: &str| -> Vec<String> {
            let text = std::fs::read_to_string(out(name)).unwrap();
            let mut names: Vec<String> = (text.lines())
                .map(|line| line.split('"').nth(3).unwrap_or_default().to_string())
                .collect();
            names.dedup();
            names
        };
        for (circular, skip_self) in [(false, false), (true, false), (false, true)] {
            let hinted = std::sync::Mutex::new(Vec::new());
            let note = |offered, passed| hinted.lock().unwrap().push((offered, passed));
            let four = RunHooks {
                hinted: Some(&note),
                ..RunHooks::default()
            };
            let runs = [("1", &RunHooks::default()), ("4", &four)];
            let written = runs.map(|(threads, hooks)| {
                let name = format!("{threads}-{circular}-{skip_self}");
                let mut args = search_args(&shard, &queries, threads, &out(&name));
                (args.circular, args.skip_self) = (circular, skip_self);
                run_with(&args, hooks).unwrap();
                name
            });
            let case = format!("{circular} {skip_self}");
            assert!(!sorted(&out(&written[0])).is_empty(), "{case}");
            assert_eq!(
                sorted(&out(&written[1])),
                sorted(&out(&written[0])),
                "{case}"
            );
            assert_eq!(names(&written[1]), names(&written[0]), "{case}");
            let skipped = sorted(&out(&written[0]))
                .iter()
                .any(|line| line.contains(r#""q":"entry1","a":"entry1""#));
            assert_eq!(skipped, !skip_self, "{case}");
            let groups = hinted.into_inner().unwrap();
            assert!(!groups.is_empty(), "{case}");
            let total = groups
                .iter()
                .fold((0, 0), |sum, group| (sum.0 + group.0, sum.1 + group.1));
            assert!(groups.iter().all(|&(offered, passed)| passed <= offered));
            assert!(total.1 < total.0, "{groups:?}");
        }
    }
}
