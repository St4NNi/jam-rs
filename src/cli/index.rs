//! `jam index`: build an index file and its sequence files from FASTA files, plan or reshard
//! shards, copy index files, or warm a cache directory with pinned parts of an index.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::memory::default_budget;
use super::storage::ShardStorage;
use super::{CliError, read_list};
use crate::index::order::EntryOrder;
use crate::index::{
    BuildOptions, EntryInput, Manifest, Parameters, Part, PartitionOptions, PartitionSplit, Place,
    Plan, ReshardOptions, Split, build_shard, copy_index, index_file_path, partition,
    partition_profiles, reshard, warm, write_profiles,
};
use crate::index::{Location, Shard, ShardOptions};
use crate::screen::{FILTER_WARNING_BYTES, KeyFilter};
use crate::seeds::SeedScheme;
use bytesize::ByteSize;
use clap::builder::{PossibleValuesParser, TypedValueParser};
use clap::{Args, Subcommand};
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::time::Instant;

/// The options of `jam index`.
#[derive(Debug, Args)]
pub struct IndexArgs {
    #[command(subcommand)]
    command: IndexCommand,
}

#[derive(Debug, Subcommand)]
enum IndexCommand {
    /// Build an index file NAME.jam and its sequence file from FASTA files
    Build(BuildArgs),
    /// Merge and split index files into an index directory of new index files
    Reshard(ReshardArgs),
    /// Plan shards of FASTA files or records from their sequences alone: related ones sit
    /// together, and shards hold about equal predicted bytes and seed locations
    Partition(PartitionArgs),
    /// Pin parts of an index in a local cache directory, within RAM and disk budgets
    Warm(WarmArgs),
    /// Copy an index file and its sequence files between local directories and S3
    Copy(CopyArgs),
    /// Write the filter file NAME.jamfilter of a local singleton index file, which jam screen maps
    /// instead of building its seed key filter
    Filter(FilterArgs),
}

/// The options of `jam index filter`.
#[derive(Debug, Args)]
struct FilterArgs {
    /// The local index file NAME.jam
    index: PathBuf,
    /// Threads to use [default: all cores]
    #[arg(short, long)]
    threads: Option<usize>,
}

/// The options of `jam index copy`.
#[derive(Debug, Args)]
struct CopyArgs {
    /// The index file: NAME.jam or s3://bucket/prefix/NAME.jam
    source: PathBuf,
    /// The target directory or s3://bucket/prefix, or the new index file NAME.jam there
    target: PathBuf,
    /// A cache directory that keeps the ETag of every uploaded object, so searches with it are
    /// bound to the uploaded version from their first read
    #[arg(long)]
    cache: Option<PathBuf>,
}

/// The options of `jam index build`.
#[derive(Debug, Args)]
struct BuildArgs {
    /// The index to create: NAME writes NAME.jam and its sequence file, which must not exist
    #[arg(short, long)]
    output: PathBuf,
    /// FASTA files (plain or compressed), one entry per file
    inputs: Vec<PathBuf>,
    /// A file with one FASTA path per line, added to the paths
    #[arg(short, long)]
    list: Option<PathBuf>,
    /// Make each FASTA record an entry instead of each file
    #[arg(long)]
    singleton: bool,
    /// Also write the filter file NAME.jamfilter, which jam screen maps instead of building its
    /// seed key filter. For indexes of small sequences; warns above 8 GiB
    #[arg(long, requires = "singleton")]
    filter: bool,
    /// Write only the sketch part and no sequence file: the index answers stage 1 only
    #[arg(long)]
    sketch_only: bool,
    /// Split the sequence file into N chunks of about equal size
    #[arg(long, value_name = "N", default_value_t = 1)]
    chunks: usize,
    /// How entries are ordered and stored: similarity puts similar entries together and stores
    /// each cluster of them as deltas to one of them; input keeps the input order
    #[arg(long, default_value = "similarity", value_parser = order_parser())]
    order: EntryOrder,
    #[command(flatten)]
    common: CommonArgs,
    /// Bases per k-mer, 9 to 32, with an odd anchor of at least 9 bases: k when k <= w, else
    /// 7 + (k - 7) mod w [default: 25; 21 for --singleton builds]
    #[arg(short, long)]
    k: Option<u8>,
    /// K-mers per window, at least 3 and with a valid anchor (see -k) [default: 90; 8 for
    /// --singleton builds]
    #[arg(short, long)]
    window: Option<u16>,
    /// Open k-mers whose least 7-mer rank lies below N form the main tier; only with k <= w
    /// [default: 1024 when k <= w]
    #[arg(long, value_name = "N", value_parser = clap::value_parser!(u16).range(1..=8192))]
    gate_ranks: Option<u16>,
    /// Bases per seed bin as a power of two, 4 to 20; smaller bins such as 12 narrow the windows
    /// of fragmented assemblies [default: 14]
    #[arg(long, value_name = "B", value_parser = clap::value_parser!(u8).range(Parameters::BIN_BITS_RANGE))]
    bin_bits: Option<u8>,
    /// Bytes per sketch and color page as a power of two, 6 to 16
    #[arg(long, default_value_t = Parameters::default().page_bits, value_parser = clap::value_parser!(u8).range(6..=16))]
    page_bits: u8,
    /// Bytes per locator page as a power of two, 6 to 16
    #[arg(long, default_value_t = Parameters::default().locator_page_bits, value_parser = clap::value_parser!(u8).range(6..=16))]
    locator_page_bits: u8,
}

/// The options of `jam index reshard`.
#[derive(Debug, Args)]
#[command(group = clap::ArgGroup::new("split").required(true))]
struct ReshardArgs {
    /// The index directory to create (must not exist yet), or an s3://bucket/prefix destination
    /// for zero-temp streaming multipart upload
    #[arg(short, long)]
    output: PathBuf,
    /// Index files NAME.jam, index directories of earlier reshards, or s3://bucket/prefix/NAME.jam
    /// (or s3:// index directories with index.json); entries keep this order
    #[arg(required = true)]
    inputs: Vec<PathBuf>,
    /// Number of output shards, balanced by seed locations
    #[arg(long, group = "split")]
    shards: Option<usize>,
    /// Most seed locations per output shard, which bounds the size of each index file
    #[arg(long, group = "split")]
    max_seed_locations: Option<u64>,
    /// Write a sequence file for each output shard instead of pointing into those of the inputs
    #[arg(long)]
    copy_sequences: bool,
    /// S3 directory prefix where output shards will be uploaded (for example
    /// s3://bucket/prefix/shards/s00), used to compute relative sequence paths for s3:// inputs
    /// when --copy-sequences is not set
    #[arg(long, value_name = "S3_PREFIX")]
    sequence_base: Option<String>,
    #[command(flatten)]
    common: CommonArgs,
}

/// The options of `jam index partition`.
#[derive(Debug, Args)]
#[command(group = clap::ArgGroup::new("split").required(true))]
struct PartitionArgs {
    /// The plan directory to create (shard-NNN.list per shard, or assignments.tsv with
    /// --singleton, and partition.json); with --save-profiles, the profile file to create
    #[arg(short, long)]
    output: PathBuf,
    /// FASTA files (plain or compressed), one entry per file; with --from-profiles, profile files
    inputs: Vec<PathBuf>,
    /// A file with one FASTA path per line, added to the paths
    #[arg(short, long)]
    list: Option<PathBuf>,
    /// Plan each FASTA record as an entry instead of each file
    #[arg(long)]
    singleton: bool,
    /// Number of shards, even in predicted bytes and seed locations
    #[arg(long, group = "split")]
    shards: Option<usize>,
    /// Most predicted bytes per shard, for example 64GB
    #[arg(long, group = "split")]
    shard_bytes: Option<ByteSize>,
    /// Save sequence profiles to the file -o instead of writing a plan; relative input paths
    /// are saved as absolute paths of the working directory
    #[arg(long, group = "split", conflicts_with = "from_profiles")]
    save_profiles: bool,
    /// Plan from profile files of --save-profiles; their paths must name the same files where
    /// the shard lists are built
    #[arg(long)]
    from_profiles: bool,
    /// Threads to use [default: all cores]
    #[arg(short, long)]
    threads: Option<usize>,
}

/// The options of `jam index warm`.
#[derive(Debug, Args)]
struct WarmArgs {
    /// The index file: NAME.jam or s3://bucket/prefix/NAME.jam
    shard: PathBuf,
    /// Maximum concurrent S3 downloads
    #[arg(long, value_parser = clap::value_parser!(u16).range(1..=512))]
    s3_requests: Option<u16>,
    /// The cache directory to fill; search and serve read the pins from there
    #[arg(long)]
    cache: PathBuf,
    /// RAM for pins and the block cache, for example 16GiB [default: half the RAM available,
    /// less what one search takes, at least 1GiB]
    #[arg(long)]
    memory: Option<ByteSize>,
    /// Disk for pins and the block cache, for example 200GiB
    #[arg(long)]
    disk: ByteSize,
    /// Parts to pin instead of the default plan, as a comma list of sketch, locators, headers
    /// (metadata and inline names), packed, or packed=NAME,NAME for some entries:
    /// every item after packed= is an entry name, so it comes last. The flag may repeat
    #[arg(long, value_parser = parse_parts)]
    pin: Vec<Parts>,
}

/// The parts of one `--pin` value.
#[derive(Clone, Debug, PartialEq)]
struct Parts(Vec<Part>);

/// Options of the build and reshard subcommands.
#[derive(Debug, Args)]
struct CommonArgs {
    /// Threads to use [default: all cores]
    #[arg(short, long)]
    threads: Option<usize>,
    /// Directory for temporary files [default: the directory of the output]
    #[arg(long)]
    temp_dir: Option<PathBuf>,
}

impl CommonArgs {
    /// The thread count and the directory for temporary files.
    fn resolve(&self, output: &Path) -> Result<(usize, PathBuf), CliError> {
        let threads = super::thread_count(self.threads)?;
        let temp_dir = self.temp_dir.clone().unwrap_or_else(|| parent_of(output));
        Ok((threads, temp_dir))
    }
}

/// Runs `jam index build` or `jam index reshard`.
pub fn run(args: &IndexArgs) -> Result<(), CliError> {
    match &args.command {
        IndexCommand::Build(args) => run_build(args),
        IndexCommand::Reshard(args) => run_reshard(args),
        IndexCommand::Partition(args) => run_partition(args),
        IndexCommand::Warm(args) => run_warm(args),
        IndexCommand::Copy(args) => run_copy(args),
        IndexCommand::Filter(args) => write_filter_file(&args.index, args.threads.unwrap_or(0)),
    }
}

fn run_copy(args: &CopyArgs) -> Result<(), CliError> {
    let started = Instant::now();
    let storage = ShardStorage::new()?;
    let source = storage.location(&args.source)?;
    let mut target = args.target.to_string_lossy().into_owned();
    if !target.ends_with(".jam") {
        let name = source.file_name();
        target = format!("{}/{name}", target.trim_end_matches('/'));
    }
    let target = storage.location(Path::new(&target))?;
    let failed = |source| CliError::Shard {
        path: args.source.clone(),
        source,
    };
    if let Some(cache) = &args.cache {
        source.keep_etags(cache).map_err(failed)?;
        target.keep_etags(cache).map_err(failed)?;
    }
    let copied = copy_index(&source, &target).map_err(failed)?;
    let (files, bytes) = (copied.head.manifest.sequence_files.len(), copied.bytes);
    let bytes = ByteSize(bytes).display().iec();
    let seconds = started.elapsed().as_secs_f64();
    println!("copied {target} and {files} sequence files ({bytes}) in {seconds:.1} s");
    Ok(())
}

fn run_warm(args: &WarmArgs) -> Result<(), CliError> {
    let started = Instant::now();
    let mut storage = ShardStorage::new()?;
    if let Some(requests) = args.s3_requests {
        storage.limit_requests(usize::from(requests));
    }
    let location = storage.location(&args.shard)?;
    let failed = |source| CliError::Shard {
        path: args.shard.clone(),
        source,
    };
    // The first read learns the ETag of the seeds file, so it is kept from the start.
    location.keep_etags(&args.cache).map_err(failed)?;
    let head = location.head().map_err(failed)?;
    let memory = (args.memory.map(|size| size.as_u64())).unwrap_or_else(|| default_budget(1));
    let disk = args.disk.as_u64();
    let parts: Vec<Part> = args.pin.iter().flat_map(|parts| parts.0.clone()).collect();
    let plan = Plan::choose(&head, memory, disk, &parts)?;
    for line in plan_lines(&plan) {
        println!("{line}");
    }
    warm(&location, &head, &plan, &args.cache).map_err(failed)?;
    let seconds = started.elapsed().as_secs_f64();
    println!("warmed {} in {seconds:.1} s", args.cache.display());
    Ok(())
}

/// What the plan pins where, one line per file kind, and what is left for the block cache.
fn plan_lines(plan: &Plan) -> Vec<String> {
    let mut lines = vec![format!("shard {}", plan.shard)];
    for place in [Place::Ram, Place::Ssd] {
        let mut sizes: BTreeMap<&str, (usize, u64)> = BTreeMap::new();
        for pin in plan.pins.iter().filter(|pin| pin.place == place) {
            let size = sizes.entry(&pin.part).or_default();
            *size = (size.0 + 1, size.1 + pin.bytes());
        }
        for (part, (files, bytes)) in sizes {
            let place = if place == Place::Ram {
                "in RAM"
            } else {
                "on disk"
            };
            let bytes = ByteSize(bytes).display().iec();
            lines.push(format!("pinned {part} {place}: {bytes} in {files} files"));
        }
    }
    let (ram, disk) = plan.cache_budget();
    let (ram, disk) = (
        ByteSize(ram).display().iec(),
        ByteSize(disk).display().iec(),
    );
    lines.push(format!("block cache: {ram} RAM, {disk} disk"));
    lines
}

/// The parts of a `--pin` value: a comma list of `sketch`, `locators`, `headers` and `packed`,
/// which may end with `packed=NAME,NAME`; every item after `packed=` is an entry name.
fn parse_parts(text: &str) -> Result<Parts, String> {
    let mut parts = Vec::new();
    let mut items = text.split(',');
    while let Some(item) = items.next() {
        parts.push(match item.split_once('=') {
            None if item == "sketch" => Part::Sketch,
            None if item == "locators" => Part::Locators,
            None if item == "headers" => Part::Headers,
            None if item == "packed" => Part::Packed(None),
            Some(("packed", first)) => {
                let names: Vec<String> = (std::iter::once(first).chain(items.by_ref()))
                    .map(str::to_string)
                    .collect();
                if names.iter().any(String::is_empty) {
                    return Err(format!("{text:?} has an empty entry name"));
                }
                Part::Packed(Some(names))
            }
            _ => {
                return Err(format!(
                    "{item:?} is not sketch, locators, headers, packed or packed=NAME,NAME"
                ));
            }
        });
    }
    Ok(Parts(parts))
}

fn run_build(args: &BuildArgs) -> Result<(), CliError> {
    raise_open_files()?;
    let mut inputs = args.inputs.clone();
    if let Some(list) = &args.list {
        inputs.extend(read_list(list)?);
    }
    if inputs.is_empty() {
        return Err(CliError::Usage(
            "give at least one input path or a --list file".into(),
        ));
    }
    let (threads, temp_dir) = args.common.resolve(&args.output)?;
    let options = build_options(args, threads, temp_dir);
    let manifest = build_shard(&inputs_of(&inputs), &args.output, &options)?;
    if args.filter {
        write_filter_file(&index_file_path(&args.output), threads)?;
    }
    println!(
        "{}",
        summary_line(&index_file_path(&args.output), &manifest)
    );
    Ok(())
}

fn run_partition(args: &PartitionArgs) -> Result<(), CliError> {
    let mut inputs = args.inputs.clone();
    if let Some(list) = &args.list {
        inputs.extend(read_partition_list(list)?);
    }
    if inputs.is_empty() {
        return Err(CliError::Usage(
            "give at least one input path or a --list file".into(),
        ));
    }
    if args.output.exists() {
        return Err(CliError::Usage(format!(
            "{} already exists: remove it or choose another output",
            args.output.display()
        )));
    }
    let threads = super::thread_count(args.threads)?;
    if args.save_profiles {
        let started = Instant::now();
        let count = write_profiles(&inputs, args.singleton, threads, &args.output)?;
        println!(
            "wrote {}: {} profiles in {:.1} s",
            args.output.display(),
            count,
            started.elapsed().as_secs_f64()
        );
        return Ok(());
    }
    let split = match (args.shards, args.shard_bytes) {
        (Some(shards), _) => PartitionSplit::Shards(shards),
        (None, Some(bytes)) => PartitionSplit::Bytes(bytes.as_u64()),
        (None, None) => return Err(CliError::Usage("give --shards or --shard-bytes".into())),
    };
    let options = PartitionOptions {
        records: args.singleton,
        split,
        threads,
    };
    let plan = if args.from_profiles {
        partition_profiles(&inputs, &options)?
    } else {
        partition(&inputs, &options)?
    };
    plan.write(&args.output)?;
    let summary = &plan.summary;
    println!(
        "wrote {}: {} entries in {} shards and {} groups, largest shard {:.3} of the mean in bytes \
         and {:.3} in seed locations, in {:.1} s",
        args.output.display(),
        summary.entries,
        summary.shards,
        summary.groups,
        summary.bytes.ratio,
        summary.seed_locations.ratio,
        summary.seconds.total
    );
    Ok(())
}

/// Reads raw input paths for `jam index partition`, stripping only a trailing CR on CRLF lines
/// so edge spaces or tabs fail path validation instead of silently selecting a neighboring file.
fn read_partition_list(path: &Path) -> Result<Vec<PathBuf>, CliError> {
    let text = std::fs::read_to_string(path).map_err(|source| CliError::File {
        path: path.to_path_buf(),
        source,
    })?;
    Ok(text
        .split('\n')
        .map(|line| line.strip_suffix('\r').unwrap_or(line))
        .filter(|line| !line.is_empty())
        .map(PathBuf::from)
        .collect())
}

/// Writes the filter file of the index `index`, which `jam screen` maps instead of building its
/// seed key filter at every start. Warns on standard error when the file is very large.
fn write_filter_file(index: &Path, threads: usize) -> Result<(), CliError> {
    let location = Location::File(index.to_path_buf());
    let shard = Shard::open_with(&location, &ShardOptions::default())?;
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .map_err(crate::search::SearchError::from)?;
    let warn = |warning| eprintln!("jam: warning: {warning}");
    pool.install(|| KeyFilter::write(index, shard.seed_file(), FILTER_WARNING_BYTES, warn))?;
    Ok(())
}

fn run_reshard(args: &ReshardArgs) -> Result<(), CliError> {
    raise_open_files()?;
    let output_is_s3 = super::storage::is_s3(&args.output);
    let (threads, temp_dir) = if output_is_s3 {
        let threads = super::thread_count(args.common.threads)?;
        let temp_dir = args
            .common
            .temp_dir
            .clone()
            .unwrap_or_else(std::env::temp_dir);
        (threads, temp_dir)
    } else {
        args.common.resolve(&args.output)?
    };
    let split = match (args.shards, args.max_seed_locations) {
        (Some(shards), _) => Split::Shards(shards),
        (None, Some(limit)) => Split::MaxSeedLocations(limit),
        (None, None) => {
            return Err(CliError::Usage(
                "give --shards or --max-seed-locations".into(),
            ));
        }
    };
    let options = ReshardOptions {
        split,
        copy_sequences: args.copy_sequences,
        threads,
        temporary_directory: temp_dir,
    };
    let any_s3_input = args.inputs.iter().any(|path| super::storage::is_s3(path));
    let index = if output_is_s3 || any_s3_input || args.sequence_base.is_some() {
        let storage = ShardStorage::new()?;
        let mut locations = Vec::with_capacity(args.inputs.len());
        for input in &args.inputs {
            if super::storage::is_s3(input) {
                let text = input.to_string_lossy();
                let rest = text
                    .strip_prefix("s3://")
                    .unwrap_or(&text)
                    .trim_end_matches('/');
                let resolved = if rest.is_empty() {
                    "s3://".to_string()
                } else if rest.ends_with(".jam") || rest.ends_with("/index.json") {
                    format!("s3://{rest}")
                } else {
                    format!("s3://{rest}/index.json")
                };
                locations.push(storage.location(Path::new(&resolved))?);
            } else {
                locations.push(Location::File(input.clone()));
            }
        }
        if output_is_s3 {
            let out_s3 = args.output.to_string_lossy();
            let s3_cfg = storage.s3()?;
            options.reshard_locations_to_s3(
                &locations,
                &out_s3,
                s3_cfg,
                args.sequence_base.as_deref(),
            )?
        } else {
            options.reshard_locations(&locations, &args.output, args.sequence_base.as_deref())?
        }
    } else {
        reshard(&args.inputs, &args.output, &options)?
    };
    println!(
        "wrote {}: {} entries in {} shards",
        args.output.display(),
        index.entries(),
        index.shards.len()
    );
    Ok(())
}

/// Open files a build or reshard needs: its 4,096 spill files, plus the files that its threads
/// read and write at the same time.
const MIN_OPEN_FILES: u64 = 8192;

/// Raises the soft limit of open files to the hard limit, and fails when it stays below
/// `MIN_OPEN_FILES`.
fn raise_open_files() -> Result<(), CliError> {
    let limit = rlimit::increase_nofile_limit(u64::MAX).map_err(CliError::FileLimit)?;
    if limit < MIN_OPEN_FILES {
        return Err(CliError::OpenFiles {
            limit,
            needed: MIN_OPEN_FILES,
        });
    }
    Ok(())
}

/// The k-mer length and window of `--singleton` builds without `-k` and `-w`.
const SINGLETON_K: u8 = 21;
const SINGLETON_W: u16 = 8;

fn build_options(args: &BuildArgs, threads: usize, temp_dir: PathBuf) -> BuildOptions {
    let mut parameters = Parameters::default();
    let (mut k, mut w) = (parameters.scheme.k, parameters.scheme.w);
    // Screening short singleton entries uses denser seeds.
    if args.singleton {
        (k, w) = (SINGLETON_K, SINGLETON_W);
    }
    parameters.scheme = SeedScheme::for_window(args.k.unwrap_or(k), args.window.unwrap_or(w));
    if let Some(gate_ranks) = args.gate_ranks {
        parameters.scheme.gate_ranks = gate_ranks;
    }
    parameters.bin_bits = args.bin_bits.unwrap_or(parameters.bin_bits);
    parameters.page_bits = args.page_bits;
    parameters.locator_page_bits = args.locator_page_bits;
    parameters.order = args.order;
    BuildOptions {
        parameters,
        bucket_bits: None,
        threads,
        temporary_directory: temp_dir,
        singleton: args.singleton,
        sketch_only: args.sketch_only,
        chunks: args.chunks,
    }
}

/// The values of `--order`.
fn order_parser() -> impl TypedValueParser<Value = EntryOrder> {
    PossibleValuesParser::new(["similarity", "input"]).map(|order| match &*order {
        "input" => EntryOrder::Input,
        _ => EntryOrder::Similarity,
    })
}

fn inputs_of(paths: &[PathBuf]) -> Vec<EntryInput> {
    paths.iter().cloned().map(EntryInput::from_path).collect()
}

fn parent_of(output: &Path) -> PathBuf {
    match output.parent() {
        Some(parent) if !parent.as_os_str().is_empty() => parent.to_path_buf(),
        _ => PathBuf::from("."),
    }
}

fn summary_line(output: &Path, manifest: &Manifest) -> String {
    let bases: u64 = manifest.entries.iter().map(|entry| entry.bases).sum();
    format!(
        "wrote {}: {} entries, {bases} bases",
        output.display(),
        manifest.entries.len()
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cli::{Cli, Command};
    use crate::seeds::DEFAULT_GATE;
    use clap::Parser;

    /// A singleton build is dense unless `-k` or `-w` says otherwise; other builds keep the
    /// default scheme.
    #[test]
    fn singleton_scheme_defaults() {
        let scheme = |extra: &[&str]| {
            let mut words = vec!["jam", "index", "build", "-o", "x.jam", "a.fa"];
            words.extend_from_slice(extra);
            let Ok(Cli {
                command: Command::Index(args),
            }) = Cli::try_parse_from(words)
            else {
                panic!("build did not parse");
            };
            let IndexCommand::Build(build) = args.command else {
                panic!("not a build");
            };
            let scheme = build_options(&build, 1, PathBuf::new()).parameters.scheme;
            (scheme.k, scheme.w, scheme.gate_ranks)
        };
        assert_eq!(scheme(&[]), (25, 90, DEFAULT_GATE));
        assert_eq!(scheme(&["--singleton"]), (21, 8, 0));
        assert_eq!(scheme(&["--singleton", "-k", "25"]), (25, 8, 0));
        assert_eq!(
            scheme(&["--singleton", "-w", "100"]),
            (21, 100, DEFAULT_GATE)
        );
        assert_eq!(scheme(&["-k", "21"]), (21, 90, DEFAULT_GATE));
        assert_eq!(scheme(&["--gate-ranks", "512"]), (25, 90, 512));
        // A gate with k > w parses, and the build rejects the scheme.
        assert_eq!(
            scheme(&["--singleton", "--gate-ranks", "512"]),
            (21, 8, 512)
        );
        for bad in ["0", "8193"] {
            let words = [
                "jam",
                "index",
                "build",
                "-o",
                "x.jam",
                "a.fa",
                "--gate-ranks",
                bad,
            ];
            assert!(Cli::try_parse_from(words).is_err(), "{bad}");
        }
        // The filter file is only for singleton indexes.
        let words = ["jam", "index", "build", "-o", "x.jam", "a.fa", "--filter"];
        assert!(Cli::try_parse_from(words).is_err());
        assert!(Cli::try_parse_from(words.iter().chain(&["--singleton"])).is_ok());
    }

    /// `--bin-bits` sets the bin size of a build from 4 to 20 bits; without it the default stays.
    #[test]
    fn bin_bits_parsed() {
        let parse = |bits: Option<&str>| {
            let mut words = vec!["jam", "index", "build", "-o", "x.jam", "a.fa"];
            words.extend(bits.map(|bits| ["--bin-bits", bits]).into_iter().flatten());
            let Command::Index(args) = Cli::try_parse_from(words)?.command else {
                panic!("not an index command");
            };
            let IndexCommand::Build(build) = args.command else {
                panic!("not a build");
            };
            Ok::<_, clap::Error>(build_options(&build, 1, PathBuf::new()).parameters.bin_bits)
        };
        assert_eq!(parse(None).unwrap(), Parameters::default().bin_bits);
        assert_eq!(parse(Some("12")).unwrap(), 12);
        for bad in ["3", "21"] {
            assert!(parse(Some(bad)).is_err(), "{bad}");
        }
    }

    #[test]
    fn page_bits_parsed() {
        let parse = |extra: &[&str]| {
            let words = ["jam", "index", "build", "-o", "x.jam", "a.fa"];
            let Command::Index(args) = Cli::try_parse_from(words.iter().chain(extra))?.command
            else {
                panic!();
            };
            let IndexCommand::Build(build) = args.command else {
                panic!();
            };
            let params = build_options(&build, 1, PathBuf::new()).parameters;
            Ok::<_, clap::Error>((params.page_bits, params.locator_page_bits))
        };
        assert_eq!(parse(&[]).unwrap(), (12, 14));
        assert_eq!(
            parse(&["--page-bits", "16", "--locator-page-bits", "6"]).unwrap(),
            (16, 6)
        );
        for flag in ["--page-bits", "--locator-page-bits"] {
            for bad in ["5", "17"] {
                assert!(parse(&[flag, bad]).is_err());
            }
        }
    }

    #[test]
    fn pin_parts_parsed() {
        let parts = |text| parse_parts(text).map(|parts| parts.0);
        assert_eq!(parts("sketch"), Ok(vec![Part::Sketch]));
        assert_eq!(parts("locators"), Ok(vec![Part::Locators]));
        assert_eq!(parts("headers"), Ok(vec![Part::Headers]));
        assert_eq!(parts("packed"), Ok(vec![Part::Packed(None)]));
        let all = vec![Part::Sketch, Part::Locators, Part::Packed(None)];
        assert_eq!(parts("sketch,locators,packed"), Ok(all));
        let named = Part::Packed(Some(vec!["a".into(), "b".into()]));
        assert_eq!(parts("packed=a,b"), Ok(vec![named.clone()]));
        assert_eq!(parts("sketch,packed=a,b"), Ok(vec![Part::Sketch, named]));
        // Items after packed= are entry names, even one named like a part.
        let named = Part::Packed(Some(vec!["a".into(), "sketch".into()]));
        assert_eq!(parts("packed=a,sketch"), Ok(vec![named]));
        for bad in ["packed=", "packed=a,,b", "seeds", "sketch=a", "sketch,", ""] {
            assert!(parse_parts(bad).is_err(), "{bad}");
        }
        // The flag repeats, and each value may list several parts.
        let parsed = Cli::try_parse_from([
            "jam",
            "index",
            "warm",
            "s3://b/s",
            "--cache",
            "c",
            "--memory",
            "1GiB",
            "--disk",
            "1GiB",
            "--pin",
            "sketch,locators",
            "--pin",
            "packed=a",
        ]);
        let Ok(Cli {
            command: Command::Index(args),
        }) = parsed
        else {
            panic!("--pin did not parse");
        };
        let IndexCommand::Warm(warm) = args.command else {
            panic!("not warm");
        };
        assert_eq!(warm.pin.len(), 2);
        assert_eq!(warm.pin[0].0, [Part::Sketch, Part::Locators]);
    }

    #[test]
    fn reshard_sequence_base_parsed() {
        let parsed = Cli::try_parse_from([
            "jam",
            "index",
            "reshard",
            "-o",
            "/tmp/out",
            "--shards",
            "4",
            "--sequence-base",
            "s3://pt-indexes/indexes/spire-300k/shards/s00",
            "s3://pt-indexes/indexes/spire-300k/batches/b0000/b0000.jam",
        ]);
        let Ok(Cli {
            command: Command::Index(args),
        }) = parsed
        else {
            panic!("reshard --sequence-base did not parse");
        };
        let IndexCommand::Reshard(reshard) = args.command else {
            panic!("not reshard");
        };
        assert_eq!(
            reshard.sequence_base.as_deref(),
            Some("s3://pt-indexes/indexes/spire-300k/shards/s00")
        );
        assert_eq!(reshard.shards, Some(4));
        assert!(!reshard.copy_sequences);
        assert_eq!(
            reshard.inputs,
            [PathBuf::from(
                "s3://pt-indexes/indexes/spire-300k/batches/b0000/b0000.jam"
            )]
        );

        let direct = Cli::try_parse_from([
            "jam",
            "index",
            "reshard",
            "-o",
            "s3://pt-spire-v3-indexes/shards/s00",
            "--shards",
            "1",
            "s3://pt-spire-v3-indexes/batches/b0000/b0000.jam",
        ]);
        let Ok(Cli {
            command: Command::Index(args),
        }) = direct
        else {
            panic!("reshard -o s3:// did not parse");
        };
        let IndexCommand::Reshard(reshard) = args.command else {
            panic!("not reshard");
        };
        assert_eq!(
            reshard.output.to_string_lossy(),
            "s3://pt-spire-v3-indexes/shards/s00"
        );
        assert!(reshard.sequence_base.is_none());
    }

    /// A partition takes exactly one of --shards and --shard-bytes, and plans records with
    /// --singleton.
    #[test]
    fn partition_split_parsed() {
        let parse = |extra: &[&str]| {
            let words = ["jam", "index", "partition", "-o", "plan", "a.fa", "b.fa"];
            let Command::Index(args) = Cli::try_parse_from(words.iter().chain(extra))?.command
            else {
                panic!("not index");
            };
            let IndexCommand::Partition(partition) = args.command else {
                panic!("not partition");
            };
            Ok::<_, clap::Error>(partition)
        };
        let by_count = parse(&["--shards", "8", "--singleton"]).unwrap();
        assert_eq!((by_count.shards, by_count.shard_bytes), (Some(8), None));
        assert!(by_count.singleton);
        assert_eq!(by_count.inputs.len(), 2);
        let by_bytes = parse(&["--shard-bytes", "64GB"]).unwrap();
        assert_eq!(by_bytes.shard_bytes, Some(ByteSize::gb(64)));
        assert!(!by_bytes.singleton);
        assert!(parse(&[]).is_err());
        assert!(parse(&["--shards", "2", "--shard-bytes", "1GB"]).is_err());
        let saved = parse(&["--save-profiles"]).unwrap();
        assert!(saved.save_profiles && !saved.from_profiles);
        let merged = parse(&["--from-profiles", "--shards", "4"]).unwrap();
        assert!(merged.from_profiles && merged.shards == Some(4));
        assert!(parse(&["--save-profiles", "--shards", "2"]).is_err());
        assert!(parse(&["--save-profiles", "--from-profiles"]).is_err());
    }

    /// Raw partition list reading keeps trailing spaces and tabs so they are rejected rather
    /// than silently selecting a neighboring file whose name omits them.
    #[test]
    fn partition_list_raw() {
        let dir = tempfile::tempdir().unwrap();
        let clean = dir.path().join("sample.fa");
        let spaced = dir.path().join("sample.fa ");
        std::fs::write(&clean, b">a\nACGTACGTACGTACGTACGTACGTACGT\n").unwrap();
        std::fs::write(&spaced, b">b\nTTTTTTTTTTTTTTTTTTTTTTTTTTTT\n").unwrap();
        let list = dir.path().join("inputs.list");
        std::fs::write(
            &list,
            format!(
                "{}\r\n{} \n{}\t\n",
                clean.display(),
                clean.display(),
                clean.display()
            ),
        )
        .unwrap();
        let read = read_partition_list(&list).unwrap();
        assert_eq!(read.len(), 3);
        assert_eq!(read[0], clean);
        assert_eq!(read[1], spaced);
        assert!(read[2].to_string_lossy().ends_with('\t'));
        let out = dir.path().join("prof.jamp");
        assert!(write_profiles(&read[1..2], false, 1, &out).is_err());
        assert!(write_profiles(&read[2..3], false, 1, &out).is_err());
    }
}
