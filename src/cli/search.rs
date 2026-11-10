//! `jam search`: search every record of a query file in one or more shards, or on a server, and
//! write the matches.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::memory::{align_budget, align_budget_now, available};
use super::rule::RuleArgs;
use super::storage::{CacheArgs, ShardStorage, shard_name};
use super::{CliError, output_writer};
use crate::index::Shard;
use crate::loss::MaxMiss;
use crate::report::{
    QueryTotals, Record, ReportError, ShardRecord, Status, TSV_HEADER, paf_lines, result_line,
    tsv_line,
};
use crate::search::{
    AlignStageConfig, EntryEvent, PreparedKmers, SearchConfig, SearchControl, SearchStage,
    SearchSummary, Searcher, SharedQuery, in_order,
};
use crate::service::{SearchRequest, SearchSettings, ServiceError, bind, parse_address, search};
use crate::storage::lock;
use clap::{Args, ValueEnum};
use iroh::{Endpoint, EndpointAddr, SecretKey};
use std::collections::HashMap;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::sync::atomic::AtomicBool;
use std::sync::mpsc::sync_channel;
use std::time::{Duration, Instant};

/// Events held between the search and the writer.
const EVENT_QUEUE: usize = 64;
/// Shards searched at the same time when one is on S3, so many requests are in flight.
const S3_SHARDS_AT_ONCE: usize = 4;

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
    /// records are still written in shard order [default: 4 when a shard is on S3, else 1]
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
    let mut names: Vec<String> = Vec::new();
    for directory in directories {
        let name = shard_name(directory);
        if names.contains(&name) {
            return Err(CliError::Usage(format!(
                "two shards are named {name}; records could not tell them apart"
            )));
        }
        names.push(name);
    }
    let shards = storage.open_all(directories, cache, false)?;
    let named = names.into_iter().zip(shards);
    Ok(named
        .map(|(name, shard)| NamedShard { name, shard })
        .collect())
}

/// Searches every query record in every shard and writes the records. Fails when a search did
/// not complete, after all records are written.
pub fn run(args: &SearchArgs) -> Result<(), CliError> {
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
    // One thread pool for the whole run; the searches run on it and build none of their own.
    let pool = match args.threads {
        Some(threads) => Some(
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .map_err(crate::search::SearchError::from)?,
        ),
        None => None,
    };
    let pool = pool.as_ref();
    let inputs = args.inputs()?;
    let on_s3 = (inputs.shards.iter()).any(|path| path.to_string_lossy().starts_with("s3://"));
    let at_once = match (args.shards_at_once, on_s3) {
        (Some(count), _) => usize::from(count),
        (None, true) => S3_SHARDS_AT_ONCE,
        (None, false) => 1,
    };
    let mut storage = ShardStorage::new()?;
    storage.set_searches(at_once);
    let shards = open_shards(&inputs.shards, &mut storage, &args.cache)?;
    if let Some(line) = storage.budget_line().filter(|_| args.verbose > 0) {
        eprintln!("{line}");
    }
    config.align.memory_budget = align_budget(storage.ram_budget(), at_once);
    let searchers = shards
        .iter()
        .map(|open| Searcher::new(&open.shard))
        .collect::<Result<Vec<_>, _>>()?;
    // With --skip-self, the entries of each shard by name.
    let names: Vec<HashMap<&str, u32>> = match args.skip_self {
        true => (shards.iter())
            .map(|open| {
                let entries = open.shard.manifest().entries.iter().enumerate();
                entries
                    .map(|(at, entry)| (entry.name.as_str(), at as u32))
                    .collect()
            })
            .collect(),
        false => Vec::new(),
    };
    let skipped = |shard: usize, name: &str| names.get(shard)?.get(name).copied();
    let mut sink = Sink::new(args)?;
    // The deadline of a query starts with its own search, so with one nothing is looked up ahead.
    let budget = match args.deadline {
        Some(_) => 0,
        None => batch_keys(available()),
    };
    let lookups = |sequence: &[u8]| {
        let length = sequence.len() as u64;
        // A query that does not gain from a shared pass has no bound and is in no shared pass.
        let bound = |searcher: &Searcher<'_>| {
            (searcher.shares_lookups(length, args.circular, &config))
                .then(|| searcher.lookup_bound(length, args.circular, &config))
        };
        searchers.iter().map(bound).max().unwrap_or(Some(0))
    };
    // Shards of one seed scheme share the parts of a query that do not depend on the shard, made
    // by the first of them. With a deadline, each search makes its own within its time.
    let scheme = |shard: usize| shards[shard].shard.manifest().parameters.scheme;
    let first_of: Vec<usize> = (0..shards.len())
        .map(|shard| {
            (0..shard)
                .find(|&other| scheme(other) == scheme(shard))
                .unwrap_or(shard)
        })
        .collect();
    let share = |sequence: &[u8],
                 pool: Option<&rayon::ThreadPool>,
                 config: &SearchConfig|
     -> Vec<Option<SharedQuery>> {
        (0..shards.len())
            .map(|shard| {
                let users = first_of.iter().filter(|&&first| first == shard).count();
                let makes = users > 1 && args.deadline.is_none();
                let searcher = &searchers[shard];
                makes.then(|| {
                    install(pool, || {
                        searcher.share_query(sequence, args.circular, config, true)
                    })
                })
            })
            .collect()
    };
    // Searches query `index` of `batch` in every shard on all threads and writes its records,
    // with the held seed keys `kmers` of each shard; returns 1 when it did not complete.
    let alone = |batch: &[(String, Vec<u8>)],
                 index: usize,
                 kmers: Vec<Option<PreparedKmers>>,
                 sink: &mut Sink,
                 limited: &mut usize|
     -> Result<usize, CliError> {
        let (name, sequence) = &batch[index];
        sink.totals = QueryTotals::new(name);
        let query = Query { name, sequence };
        // The room to raise a limit is read again for each query, as the use of memory changes.
        let budget = align_budget_now(storage.ram_budget(), at_once);
        let config = SearchConfig {
            align: AlignStageConfig {
                memory_budget: budget,
                ..config.align
            },
            ..config
        };
        let shared = share(sequence, pool, &config);
        let shared_of = |shard: usize| shared[first_of[shard]].as_ref();
        if at_once == 1 {
            let searched = shards.iter().zip(&searchers).zip(kmers).enumerate();
            for (shard, ((open, searcher), kmers)) in searched {
                let write = |event: EntryEvent| sink.event(open, name, &event);
                let config = SearchConfig {
                    skip_entry: skipped(shard, name),
                    ..config
                };
                let parts = (kmers, shared_of(shard));
                let summary = search_one(args, pool, searcher, &config, &query, parts, write)?;
                *limited += note_limits(name, &open.name, &summary);
                sink.record(&open.name, Record::summary(name, &summary))?;
            }
        } else {
            // Each shard keeps its events until the shards before it are written.
            let kmers: Vec<Mutex<Option<PreparedKmers>>> =
                kmers.into_iter().map(Mutex::new).collect();
            let run = |shard: usize| {
                let (mut events, kmers) = (Vec::new(), lock(&kmers[shard]).take());
                let keep = |event| {
                    events.push(event);
                    Ok(())
                };
                let config = SearchConfig {
                    skip_entry: skipped(shard, name),
                    ..config
                };
                let parts = (kmers, shared_of(shard));
                let searcher = &searchers[shard];
                let summary = search_one(args, pool, searcher, &config, &query, parts, keep);
                (events, summary)
            };
            in_order(shards.len(), at_once, run, |shard, result| {
                let (events, summary) = result.map_err(|_| CliError::Panic)?;
                let open = &shards[shard];
                for event in &events {
                    sink.event(open, name, event)?;
                }
                let summary = summary?;
                *limited += note_limits(name, &open.name, &summary);
                sink.record(&open.name, Record::summary(name, &summary))
            })?;
        }
        sink.finish_query()
    };
    // Small queries of a batch are searched at the same time, one thread each, on pools of one
    // thread made at the first such batch. Their records are kept until the queries before them
    // are written.
    let workers = pool.map_or_else(rayon::current_num_threads, |pool| {
        pool.current_num_threads()
    });
    let mut singles: Vec<rayon::ThreadPool> = Vec::new();
    let together = SearchConfig {
        // An entry that passes a limit is not raised beside other searches: its query is searched
        // again alone, with the budget, once the queries before it are written.
        align: AlignStageConfig {
            memory_budget: 0,
            ..config.align
        },
        ..config
    };
    // Entries decided within their limits, for the last line.
    let mut limited = 0;
    let incomplete = each_batch(inputs.query, budget, lookups, |batch, shares| {
        let pairs: Vec<(&[u8], bool)> = (batch.iter())
            .map(|(_, sequence)| (sequence.as_slice(), args.circular))
            .collect();
        let mut prepared: Vec<Vec<Option<PreparedKmers>>> = (searchers.iter())
            .map(|searcher| match (shares, batch.len()) {
                (true, 2..) => install(pool, || searcher.prepare_kmers(&pairs, &config)),
                _ => batch.iter().map(|_| None).collect(),
            })
            .collect();
        let mut kmers_of = |index: usize| -> Vec<Option<PreparedKmers>> {
            prepared
                .iter_mut()
                .map(|kmers| kmers[index].take())
                .collect()
        };
        let small = |index: usize| {
            let small = batch[index].1.len() as u64 <= SMALL_QUERY;
            small && batch.len() > 1 && at_once == 1 && workers > 1
        };
        let mut incomplete = 0;
        let mut first = 0;
        while first < batch.len() {
            let count = (first..batch.len())
                .take_while(|&index| small(index))
                .count();
            if count < 2 {
                incomplete += alone(batch, first, kmers_of(first), &mut sink, &mut limited)?;
                first += 1;
                continue;
            }
            if singles.is_empty() {
                let single = || rayon::ThreadPoolBuilder::new().num_threads(1).build();
                singles = (0..workers)
                    .map(|_| single())
                    .collect::<Result<_, _>>()
                    .map_err(crate::search::SearchError::from)?;
            }
            let kmers: Vec<Mutex<Vec<Option<PreparedKmers>>>> = (first..first + count)
                .map(|index| Mutex::new(kmers_of(index)))
                .collect();
            // The queries that run at once are `workers` in a row, so each has its own pool.
            let run = |offset: usize| {
                let index = first + offset;
                let (name, sequence) = &batch[index];
                let query = Query { name, sequence };
                let single = Some(&singles[index % workers]);
                let shared = share(sequence, single, &together);
                let kmers = std::mem::take(&mut *lock(&kmers[offset]));
                let mut results = Vec::new();
                for (shard, kmers) in kmers.into_iter().enumerate() {
                    let mut events = Vec::new();
                    let keep = |event| {
                        events.push(event);
                        Ok(())
                    };
                    let config = SearchConfig {
                        skip_entry: skipped(shard, name),
                        ..together
                    };
                    let parts = (kmers, shared[first_of[shard]].as_ref());
                    let searcher = &searchers[shard];
                    let summary = search_one(args, single, searcher, &config, &query, parts, keep);
                    let failed = summary.is_err();
                    results.push((events, summary));
                    if failed {
                        break;
                    }
                }
                results
            };
            in_order(count, workers, run, |offset, results| {
                let (index, results) = (first + offset, results.map_err(|_| CliError::Panic)?);
                let passed = (results.iter()).any(|(_, summary)| {
                    (summary.as_ref()).is_ok_and(|s| !s.raised.is_empty() || !s.limited.is_empty())
                });
                if passed {
                    let none = (0..shards.len()).map(|_| None).collect();
                    incomplete += alone(batch, index, none, &mut sink, &mut limited)?;
                    return Ok::<(), CliError>(());
                }
                let name = &batch[index].0;
                sink.totals = QueryTotals::new(name);
                for (open, (events, summary)) in shards.iter().zip(results) {
                    for event in &events {
                        sink.event(open, name, event)?;
                    }
                    let summary = summary?;
                    sink.record(&open.name, Record::summary(name, &summary))?;
                }
                incomplete += sink.finish_query()?;
                Ok(())
            })?;
            first += count;
        }
        Ok(incomplete)
    })?;
    let from = || (searchers.first()).and_then(|searcher| searcher.target_length(&config));
    sink.hint(&config, from)?;
    if limited > 0 {
        eprintln!(
            "jam: {limited} entries were decided within their limits, as the memory budget \
             could not raise a limit they passed; the lines above name them, and the JSON lines \
             of those confirmed have a \"limited\" field"
        );
    }
    match incomplete {
        0 => Ok(()),
        count => Err(CliError::Incomplete(count)),
    }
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
    let runtime = tokio::runtime::Runtime::new().map_err(ServiceError::from)?;
    let endpoint = runtime.block_on(bind(SecretKey::generate(), &[]))?;
    let incomplete = each_query(query, |name, sequence| {
        let request = SearchRequest {
            query_name: name.to_string(),
            bases: sequence.to_vec(),
            circular: args.circular,
            settings: settings.clone(),
            deadline_ms,
            local_only: false,
        };
        runtime.block_on(search_remote(&endpoint, server, &request, &mut sink))
    })?;
    match incomplete {
        0 => Ok(()),
        count => Err(CliError::Incomplete(count)),
    }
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

/// The most distinct seed keys that the shared pass of one batch holds, by the RAM `available`:
/// 8 bytes each in a sixteenth of it, from 2^24 to 2^27 keys (1 GiB from 16 GiB on). A query
/// makes at most one distinct key per lookup, so the lookup bounds of the plans count its keys.
/// The pass holds them beside the keys of the query being made; a query searched alone holds 16
/// bytes per lookup, twice, while its lookups are made. A query with more keys is searched alone.
fn batch_keys(available: Option<u64>) -> u64 {
    let keys = available.unwrap_or(0) / 16 / size_of::<u64>() as u64;
    keys.clamp(1 << 24, 1 << 27)
}

/// The most bases that a batch of queries without a shared pass holds, 64 Mb.
const BATCH_BASES: u64 = 1 << 26;

/// Calls `search` with batches of query records (name, the first word of the id, and bases), in
/// file order, and whether they share a lookup pass, and sums the incomplete queries it returns.
/// A batch holds queries whose `lookups` (their most distinct seed keys) sum to at most
/// `budget`, or queries without a pass (`lookups` gives `None`) of at most `BATCH_BASES` bases
/// together, or one query; with a `budget` of 0 every query is alone. Fails on a file without
/// records.
fn each_batch(
    path: &Path,
    budget: u64,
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
    let mut shares = false;
    while let Some(record) = reader.next() {
        let record = record.map_err(query_error)?;
        records += 1;
        let sequence = record.seq().into_owned();
        let (cost, limit, pass) = match lookups(&sequence) {
            Some(cost) => (cost, budget, true),
            None => (sequence.len() as u64, BATCH_BASES, false),
        };
        let joins = budget > 0 && shares == pass && used.saturating_add(cost) <= limit;
        if !batch.is_empty() && !joins {
            incomplete += search(&batch, shares)?;
            (batch, used) = (Vec::new(), 0);
        }
        shares = pass;
        batch.push((first_word(record.id()), sequence));
        used = used.saturating_add(cost);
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
}

/// Searches `query` in one shard, with the held seed keys of a shared pass and the parts that the
/// shards of its seed scheme share, when given, and gives each event to `write` as it comes.
fn search_one(
    args: &SearchArgs,
    pool: Option<&rayon::ThreadPool>,
    searcher: &Searcher<'_>,
    config: &SearchConfig,
    query: &Query<'_>,
    (prepared, shared): (Option<PreparedKmers>, Option<&SharedQuery>),
    mut write: impl FnMut(EntryEvent) -> Result<(), CliError>,
) -> Result<SearchSummary, CliError> {
    let stop = AtomicBool::new(false);
    let control = SearchControl {
        deadline: args
            .deadline
            .map(|seconds| Instant::now() + Duration::from_secs_f64(seconds)),
        stop: &stop,
    };
    let (sender, receiver) = sync_channel(EVENT_QUEUE);
    // A write error returns at once; the dropped receiver then stops the search.
    std::thread::scope(|scope| {
        let search = scope.spawn(|| {
            let (sequence, circular) = (query.sequence, args.circular);
            let summary = install(pool, || {
                searcher.search_prepared(
                    sequence, circular, config, control, &sender, prepared, shared,
                )
            });
            drop(sender);
            summary
        });
        for event in receiver {
            write(event)?;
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

/// Queries of at most this many bases in a batch are searched at the same time, one thread each,
/// as one such search cannot keep many threads busy.
const SMALL_QUERY: u64 = 100_000;

/// Runs `work` on `pool` when given, else on the current thread pool.
fn install<T: Send>(pool: Option<&rayon::ThreadPool>, work: impl FnOnce() -> T + Send) -> T {
    match pool {
        Some(pool) => pool.install(work),
        None => work(),
    }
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

    fn event(
        &mut self,
        open: &NamedShard,
        query: &str,
        event: &EntryEvent,
    ) -> Result<(), CliError> {
        let index = event.entry();
        let entry = (open.shard.manifest().entries.get(index as usize))
            .ok_or(ReportError::UnknownEntry(index))?;
        self.record(&open.name, Record::from_event(query, &entry.name, event)?)
    }

    /// Writes the result lines of a record of `shard` and its debug line with -vv, and adds a
    /// summary to the totals of the query.
    fn record(&mut self, shard: &str, record: Record) -> Result<(), CliError> {
        if let Record::Summary(summary) = &record {
            self.totals.add(summary);
        }
        let lines = self.result_lines(&record)?;
        if self.verbose >= 2 && !matches!(record, Record::Confirmed(_)) {
            let shard = shard.to_string();
            let debug = serde_json::to_string(&ShardRecord { shard, record })?;
            writeln!(std::io::stderr(), "{debug}")?;
        }
        for line in lines {
            writeln!(self.writer, "{line}")?;
        }
        Ok(())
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
    use super::{MissCount, batch_keys, each_batch};
    use crate::cli::Cli;
    use clap::Parser;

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

    /// Queries with a shared pass fill a batch up to the budget of keys, queries without one
    /// form batches of their own, and with a budget of 0 every query is alone.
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
        let batches = |budget| {
            let mut seen = Vec::new();
            let search = |batch: &[(String, Vec<u8>)], shares| {
                seen.push((batch.iter().map(|(name, _)| name.clone()).collect(), shares));
                Ok(0)
            };
            each_batch(&path, budget, lookups, search).unwrap();
            seen
        };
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
    }

    /// A batch holds the distinct keys of a sixteenth of the RAM, at least as many as before.
    #[test]
    fn batch_keys_by_ram() {
        let gib = 1u64 << 30;
        assert_eq!(batch_keys(Some(16 * gib)), 1 << 27);
        assert_eq!(batch_keys(Some(256 * gib)), 1 << 27);
        assert_eq!(batch_keys(Some(4 * gib)), 1 << 25);
        assert_eq!(batch_keys(None), 1 << 24);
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
}
