//! `jam screen`: stream assemblies past a shard of small sequences and write what each holds.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::memory::{align_budget, free_room, screen_budget};
use super::rule::RuleArgs;
use super::storage::{CacheArgs, ShardStorage, is_s3};
use super::{CliError, output_writer, read_list};
use crate::RandomMap;
use crate::report::BinaryScreenWriter;
use crate::screen::{
    AcceptFilter, AssemblyFailure, AssemblySummary, CompactEntry, KeyFilter, ScreenConfig,
    ScreenEntry, Screener,
};
use crate::search::{SearchControl, Stopped};
use crate::storage::lock;
use clap::{Args, ValueEnum};
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::{Receiver, SyncSender, sync_channel};

/// Maximum threads per Rayon pool; larger thread counts split across independent pools when
/// screening multiple assemblies to avoid cross-core work-stealing contention.
const POOL_THREADS: usize = 16;

/// Records held between the screening threads and the writer.
const RECORD_QUEUE: usize = 64;

/// Output format of `jam screen`.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq, ValueEnum)]
pub enum ScreenFormat {
    /// Full JSON lines (`entry`, `assembly`, `failed`)
    #[default]
    Json,
    /// Compact JSON lines (`pair` without CIGAR strings or gaps)
    Compact,
    /// Lossless native zstd-framed binary format with seekable blocks and binary CIGARs
    Bin,
}

/// The options of `jam screen`.
#[derive(Debug, Args)]
pub struct ScreenArgs {
    /// The shard of the small sequences to look for: NAME.jam or s3://bucket/prefix/NAME.jam
    index: PathBuf,
    /// A file with one assembly path per line (plain or gzip FASTA); the file name names the
    /// assembly
    #[arg(long)]
    assemblies: PathBuf,
    #[command(flatten)]
    rule: RuleArgs,
    /// A contig counts only for the entries within this margin of its best one (score: aligned
    /// share of the contig times identity), 0 to 1; without it, for every entry it qualifies for
    #[arg(long)]
    closest_margin: Option<f64>,
    /// Post-decision acceptance filter: minimum per-fragment identity (0 to 1)
    #[arg(long)]
    min_fragment_identity: Option<f64>,
    /// Post-decision acceptance filter: minimum pooled identity per counted contig and overall (0 to 1)
    #[arg(long)]
    min_pooled_identity: Option<f64>,
    /// Post-decision acceptance filter: minimum counted-contig union aligned share (0 to 1)
    #[arg(long)]
    min_contig_share: Option<f64>,
    /// Bases of contigs searched together
    #[arg(long, default_value_t = ScreenConfig::default().batch_bases)]
    batch_bases: usize,
    /// Write the contigs that share enough with an entry to this folder, one gzip FASTA for each
    /// assembly
    #[arg(long)]
    contig_dir: Option<PathBuf>,
    /// Stop after the survey: align nothing and report no entries, only write --contig-dir
    #[arg(long, requires = "contig_dir")]
    survey_only: bool,
    /// Also build walks from low-complexity seeds, as `jam search` does and earlier builds did.
    /// Off by default: alignments, coverage, contig entries and best scores, and which entries
    /// qualify can then differ from earlier builds
    #[arg(long)]
    low_complexity: bool,
    /// Screen faster at a small loss of recall: an entry is aligned only when one contig alone
    /// shares the seeds it needs, and sparse chains align in a narrower band. Entries near the
    /// identity or coverage limits can be missed or report less; without it output is exact
    #[arg(long)]
    fast: bool,
    /// Threads to use [default: all cores]
    #[arg(short, long)]
    threads: Option<usize>,
    /// Write to this file instead of the standard output
    #[arg(short, long)]
    output: Option<PathBuf>,
    /// Output format: `json` (default), `compact`, or `bin` (lossless seekable binary)
    #[arg(long, value_enum, default_value_t = ScreenFormat::Json)]
    format: ScreenFormat,
    /// Write one compact `pair` record per entry contig and assembly instead of the entry record:
    /// contigs and fragments as arrays, without CIGAR strings and gaps (alias for --format compact)
    #[arg(long)]
    compact: bool,
}

/// One output line of a screen.
enum Line {
    Entry(ScreenEntry),
    Summary(AssemblySummary),
    Failure(AssemblyFailure),
    Json(Vec<u8>, bool),
}

impl Line {
    fn encode(self, format: ScreenFormat, mut bytes: Vec<u8>) -> Result<Self, serde_json::Error> {
        bytes.clear();
        let failed = matches!(self, Self::Failure(_));
        match self {
            Self::Entry(entry) if format == ScreenFormat::Compact => {
                serde_json::to_writer(&mut bytes, &CompactEntry::from(entry))?
            }
            Self::Entry(entry) => serde_json::to_writer(&mut bytes, &entry)?,
            Self::Summary(summary) => serde_json::to_writer(&mut bytes, &summary)?,
            Self::Failure(failure) => serde_json::to_writer(&mut bytes, &failure)?,
            Self::Json(..) => unreachable!(),
        }
        bytes.push(b'\n');
        Ok(Self::Json(bytes, failed))
    }
}

/// Screens the assemblies on feeder threads. Runs that previously had one feeder keep input order.
/// Fails after all records are written when an assembly could not be screened.
pub fn run(args: &ScreenArgs) -> Result<(), CliError> {
    if let Some(note) = args.rule.rule().identity_note() {
        eprintln!("jam: {note}");
    }
    let format = if args.compact {
        ScreenFormat::Compact
    } else {
        args.format
    };
    let mut config = ScreenConfig {
        closest_margin: args.closest_margin,
        batch_bases: args.batch_bases,
        contig_dir: args.contig_dir.clone(),
        survey_only: args.survey_only,
        low_complexity_walks: args.low_complexity,
        accept: AcceptFilter {
            min_fragment_identity: args.min_fragment_identity,
            min_pooled_identity: args.min_pooled_identity,
            min_contig_share: args.min_contig_share,
        },
        ..ScreenConfig::new(args.rule.rule())
    };
    if args.fast {
        config = config.fast();
    }
    let assemblies = read_list(&args.assemblies)?;
    check_names(&assemblies, args.contig_dir.is_some())?;
    let threads = super::thread_count(args.threads)?;
    let pool_of = |size: usize, first: usize| {
        rayon::ThreadPoolBuilder::new()
            .num_threads(size)
            .stack_size(32 << 20)
            .thread_name(move |i| format!("jam-screen-p{}", first + i))
            .build()
            .map_err(crate::search::SearchError::from)
    };
    let pool_count = threads.div_ceil(POOL_THREADS).min(assemblies.len().max(1));
    let base = threads / pool_count;
    let extra = threads % pool_count;
    let pools: Vec<rayon::ThreadPool> = (0..pool_count)
        .map(|i| pool_of(base + usize::from(i < extra), i * base + i.min(extra)))
        .collect::<Result<Vec<_>, _>>()?;
    // Choose the best RAM-backed loading strategy that fits within live cgroup/host headroom.
    let ram_budget = screen_budget(free_room(), pool_count);
    let mut storage = ShardStorage::new()?;
    storage.set_ram_load(ram_budget, false);
    let index = &args.index;
    let (shard, filter) = if is_s3(index) {
        let paths = std::slice::from_ref(index);
        let mut shards =
            pools[0].install(|| storage.open_all(paths, &CacheArgs::default(), false))?;
        let shard = shards
            .pop()
            .ok_or_else(|| CliError::Usage("no shard".into()))?;
        (shard, None)
    } else {
        let mut options = storage.local_options(ram_budget);
        options.sketch_only = args.survey_only;
        let (shard, opened) = pools[0]
            .install(|| KeyFilter::open_shard(index, &options))
            .map_err(|source| CliError::Shard {
                path: index.clone(),
                source,
            })?;
        let filter = opened.unwrap_or_else(|why| {
            eprintln!("jam: not using the filter file: {why}; building the filter instead");
            None
        });
        (shard, filter)
    };
    // Process-wide stage-3 memory budget; `Screener`'s memory admission coordinates concurrent
    // limit-raising retries across open assemblies so one raise can use full room without OOM.
    config.align.memory_budget = align_budget(storage.ram_budget(), 1);
    // The key filter of the shard is built on all threads and shared by all pools.
    let screener = match &pools[..] {
        [pool] => pool.install(|| Screener::new_with(&shard, config, filter))?,
        _ if filter.is_some() => Screener::new_with(&shard, config, filter)?,
        _ => pool_of(threads, threads)?.install(|| Screener::new_with(&shard, config, filter))?,
    };
    let screener = screener.with_feeders(threads);
    if let Some(directory) = &args.contig_dir {
        std::fs::create_dir_all(directory).map_err(|source| CliError::File {
            path: directory.clone(),
            source,
        })?;
    }
    let buffers = Mutex::new(Vec::new());
    let queue = Mutex::new(assembly_queue(&assemblies, threads));
    let stop = AtomicBool::new(false);
    let mut writer = output_writer(args.output.as_deref())?;
    let (sender, receiver) = sync_channel(RECORD_QUEUE);
    let failed = std::thread::scope(|scope| {
        let (screener, queue, stop) = (&screener, &queue, &stop);
        // Feeder threads stay outside their Rayon pool so `MemoryAdmission` retries never block
        // pool workers.
        for pool in &pools {
            let feeders = pool
                .current_num_threads()
                .min(assemblies.len().div_ceil(pool_count));
            let buffers = &buffers;
            for _ in 0..feeders {
                let sender = sender.clone();
                scope.spawn(move || {
                    while !stop.load(Ordering::Relaxed) {
                        let Some((path, mut turn)) = lock(queue).next() else {
                            break;
                        };
                        screen_one(screener, path, pool, stop, |line| {
                            let record = if format == ScreenFormat::Bin {
                                Ok(line)
                            } else {
                                let bytes = lock(buffers).pop().unwrap_or_default();
                                line.encode(format, bytes)
                            };
                            turn.send(&sender, record)
                        });
                    }
                });
            }
        }
        drop(sender);
        // Any write error raises the run-wide stop flag immediately and drops the receiver so
        // every running assembly cancels promptly instead of waiting for its next emit.
        let write_result: Result<usize, CliError> = (|| {
            let mut failed = 0;
            match format {
                ScreenFormat::Bin => {
                    let mut bin = BinaryScreenWriter::new(&mut writer)
                        .map_err(|e| CliError::Output(std::io::Error::other(e)))?;
                    for line in &receiver {
                        let line = line?;
                        let is_failure = matches!(line, Line::Failure(_));
                        let result = match line {
                            Line::Entry(entry) => bin.write_entry(&entry).map(|_| ()),
                            Line::Summary(summary) => bin.write_summary(&summary),
                            Line::Failure(failure) => bin.write_failure(&failure),
                            Line::Json(..) => unreachable!(),
                        };
                        result.map_err(|e| CliError::Output(std::io::Error::other(e)))?;
                        failed += usize::from(is_failure);
                    }
                    bin.finish()
                        .map_err(|e| CliError::Output(std::io::Error::other(e)))?;
                }
                ScreenFormat::Json | ScreenFormat::Compact => {
                    for line in &receiver {
                        let Line::Json(bytes, is_failure) = line? else {
                            unreachable!()
                        };
                        writer.write_all(&bytes)?;
                        if bytes.capacity() <= 256 << 10 {
                            lock(&buffers).push(bytes);
                        }
                        failed += usize::from(is_failure);
                    }
                }
            }
            Ok(failed)
        })();
        if write_result.is_err() {
            stop.store(true, Ordering::Relaxed);
        }
        drop(receiver);
        write_result
    })?;
    writer.flush()?;
    match failed {
        0 => Ok(()),
        count => Err(CliError::FailedAssemblies(count)),
    }
}

/// The name of an assembly in the records: its file name.
fn assembly_name(path: &Path) -> String {
    path.file_name().map_or_else(
        || path.display().to_string(),
        |name| name.to_string_lossy().into_owned(),
    )
}

/// Fails when two assemblies have the same name, or, with a contig folder, the same contig
/// file there (`x.fa` and `x.fa.gz` both write `x.fa.gz`), as one would replace the other.
fn check_names(assemblies: &[PathBuf], contig_dir: bool) -> Result<(), CliError> {
    let mut seen: RandomMap<String, &Path> = RandomMap::new();
    for path in assemblies {
        let name = assembly_name(path);
        let key = match name.strip_suffix(".gz") {
            Some(stem) if contig_dir => stem.to_string(),
            _ => name,
        };
        if let Some(other) = seen.insert(key, path) {
            return Err(CliError::Usage(format!(
                "assemblies {} and {} have the same name or contig file",
                other.display(),
                path.display()
            )));
        }
    }
    Ok(())
}

// The old single feeder wrote assemblies in list order through four threads. Link only
// outstanding assemblies, so even a large first assembly can stream through the bounded queue.
fn assembly_queue(paths: &[PathBuf], threads: usize) -> impl Iterator<Item = (&Path, OutputTurn)> {
    let mut previous = None;
    paths.iter().map(move |path| {
        let next = (2..=4).contains(&threads).then(|| sync_channel(0));
        let (done, receiver) = next.unzip();
        let turn = OutputTurn {
            previous: std::mem::replace(&mut previous, receiver),
            _done: done,
        };
        (path.as_path(), turn)
    })
}

struct OutputTurn {
    previous: Option<Receiver<()>>,
    // Disconnect on completion, failure or unwind to release the next feeder.
    _done: Option<SyncSender<()>>,
}

impl OutputTurn {
    fn send<T>(&mut self, writer: &SyncSender<T>, record: T) -> bool {
        // Only the first send waits, after the feeder has returned its alignment permit.
        if let Some(previous) = self.previous.take() {
            let _ = previous.recv();
        }
        writer.send(record).is_ok()
    }
}

/// Screens one assembly and sends its entry records and its summary, or its failure record.
fn screen_one(
    screener: &Screener<'_>,
    path: &Path,
    pool: &rayon::ThreadPool,
    stop: &AtomicBool,
    mut send: impl FnMut(Line) -> bool,
) {
    let name = assembly_name(path);
    let control = SearchControl {
        deadline: None,
        stop,
    };
    let mut emit = |entry| {
        if send(Line::Entry(entry)) {
            Ok(())
        } else {
            stop.store(true, Ordering::Relaxed);
            Err(Stopped::Asked.into())
        }
    };
    let line = match screener.screen_assembly_in(path, &name, Some(pool), control, &mut emit) {
        Ok(summary) => Line::Summary(summary),
        Err(error) => Line::Failure(AssemblyFailure::new(&name, &error)),
    };
    // A dropped receiver means the writer failed and returns its own error.
    send(line);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn feeders_preserve_order() {
        let paths = ["second", "first", "last", "other"].map(PathBuf::from);
        for threads in 2..=4 {
            let jobs: Vec<_> = assembly_queue(&paths, threads).collect();
            let (writer, output) = sync_channel(paths.len() * 2);
            std::thread::scope(|scope| {
                for (path, mut turn) in jobs.into_iter().rev() {
                    let writer = &writer;
                    scope.spawn(move || {
                        assert!(turn.send(writer, (path, 1)));
                        assert!(turn.send(writer, (path, 2)));
                    });
                }
            });
            drop(writer);
            let expected = paths
                .iter()
                .flat_map(|p| [(p.as_path(), 1), (p.as_path(), 2)]);
            assert!(output.into_iter().eq(expected));
        }
    }

    #[test]
    fn disconnected_writer_releases() {
        let paths = ["one", "two"].map(PathBuf::from);
        let mut jobs = assembly_queue(&paths, 2);
        let (_, mut first) = jobs.next().unwrap();
        let (_, mut next) = jobs.next().unwrap();
        let (writer, output) = sync_channel(0);
        drop(output);
        assert!(!first.send(&writer, ()));
        drop(first);
        assert!(!next.send(&writer, ()));
    }

    #[test]
    fn buffered_lines_agree() {
        let mut bytes = vec![1; 1000];
        let mut actual = Vec::new();
        let mut expected = String::new();
        for name in ["second", "first", "quoted\""] {
            let summary = AssemblySummary {
                kind: "assembly",
                assembly: name.to_owned(),
                ..Default::default()
            };
            expected.push_str(&serde_json::to_string(&summary).unwrap());
            expected.push('\n');
            let Line::Json(line, false) = Line::Summary(summary)
                .encode(ScreenFormat::Json, bytes)
                .unwrap()
            else {
                panic!()
            };
            actual.extend_from_slice(&line);
            bytes = line;
        }
        assert_eq!(actual, expected.as_bytes());
    }

    #[test]
    fn colliding_names_refused() {
        let paths = |names: &[&str]| names.iter().map(PathBuf::from).collect::<Vec<_>>();
        let same = paths(&["/sample-a/assembly.fa", "/sample-b/assembly.fa"]);
        assert!(check_names(&same, false).is_err());
        let gzip = paths(&["/a/x.fa", "/b/x.fa.gz"]);
        assert!(check_names(&gzip, false).is_ok());
        assert!(check_names(&gzip, true).is_err());
        assert!(check_names(&paths(&["/a/x.fa", "/a/y.fa"]), true).is_ok());
    }

    #[test]
    fn low_complexity_switch_off_by_default() {
        #[derive(clap::Parser)]
        struct Command {
            #[command(flatten)]
            args: ScreenArgs,
        }
        let parse = |more: &[&str]| {
            let line = ["jam", "INDEX", "--assemblies", "LIST"].iter().chain(more);
            let command = <Command as clap::Parser>::parse_from(line);
            command.args.low_complexity
        };
        assert!(!parse(&[]));
        assert!(parse(&["--low-complexity"]));
    }

    /// `--fast` is off unless given, and sets both the contig seed check and the sparse band.
    #[test]
    fn fast_switch_parsed() {
        #[derive(clap::Parser)]
        struct Command {
            #[command(flatten)]
            args: ScreenArgs,
        }
        let parse = |more: &[&str]| {
            let line = ["jam", "INDEX", "--assemblies", "LIST"].iter().chain(more);
            <Command as clap::Parser>::parse_from(line).args.fast
        };
        assert!(!parse(&[]));
        assert!(parse(&["--fast"]));
        let fast = ScreenConfig::default().fast();
        assert!(fast.contig_seeds && !ScreenConfig::default().contig_seeds);
        assert!(fast.align.band.sparse_band < fast.align.band.alignment.band_width);
        assert_eq!(ScreenConfig::default().align.band.sparse_band, 0);
    }

    #[test]
    fn screen_format_and_accept_flags_parse() {
        #[derive(clap::Parser)]
        struct Command {
            #[command(flatten)]
            args: ScreenArgs,
        }
        let cmd = <Command as clap::Parser>::parse_from([
            "jam",
            "INDEX",
            "--assemblies",
            "LIST",
            "--format",
            "bin",
            "--min-fragment-identity",
            "0.95",
            "--min-pooled-identity",
            "0.98",
            "--min-contig-share",
            "0.5",
        ]);
        assert_eq!(cmd.args.format, ScreenFormat::Bin);
        assert_eq!(cmd.args.min_fragment_identity, Some(0.95));
        assert_eq!(cmd.args.min_pooled_identity, Some(0.98));
        assert_eq!(cmd.args.min_contig_share, Some(0.5));
    }
}
