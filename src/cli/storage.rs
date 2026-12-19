//! How the commands open shards: local directories, or S3 prefixes read through pinned parts of
//! a warmed cache directory and a block cache.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::CliError;
use super::memory::{MemoryPlan, available, default_budget};
use crate::RandomMap;
use crate::index::{ContigTables, Location, Pin, Place, Plan, Shard, ShardOptions, warm};
use crate::storage::{BlockCache, CacheConfig, DiskConfig, S3Config, S3Limits};
use bytesize::ByteSize;
use clap::Args;
use rayon::prelude::*;
use std::path::{Component, Path, PathBuf};
use std::sync::{Arc, OnceLock};
use tokio::runtime::Runtime;

/// Bytes per block of the block cache, the size of most S3 reads.
const BLOCK_BYTES: u64 = 64 << 10;
/// S3 requests in flight at once when the command line does not say, and the most it may say.
/// The block cache fetches as many hinted ranges at once, each on a thread of the runtime.
const REQUESTS: usize = 256;
const MAX_REQUESTS: usize = 4096;
/// Threads of the runtime for other blocking work, such as the disk level of the block cache.
const OTHER_BLOCKING: usize = 256;
/// Open files kept for shards, pins and the disk level; each request in flight needs one more,
/// as each has its own connection.
const OTHER_FILES: u64 = 1024;
/// The directory of the block cache's disk level in the cache directory.
const BLOCKS_DIRECTORY: &str = "blocks";

/// Where shards on S3 keep parts locally.
#[derive(Clone, Debug, Default, Args)]
pub(super) struct CacheArgs {
    /// A cache directory, warmed by `jam index warm`: shards on S3 read their pinned parts from
    /// there, and the block cache keeps blocks there for later runs
    #[arg(long)]
    cache: Option<PathBuf>,
    /// RAM for pins, the block cache and the buffers of S3 reads, for example 16GiB [default:
    /// the plan's, else half the RAM available, less what the searches take, at least 1GiB]
    #[arg(long)]
    memory: Option<ByteSize>,
    /// Disk in the cache directory for pins and the block cache [default: the plan's, else 0]
    #[arg(long, requires = "cache")]
    disk: Option<ByteSize>,
    /// S3 requests in flight at once, up to 4096 [default: 256]
    #[arg(long, value_parser = clap::value_parser!(u16).range(1..=MAX_REQUESTS as i64))]
    s3_requests: Option<u16>,
}

impl CacheArgs {
    /// S3 requests in flight at once.
    fn requests(&self) -> usize {
        self.s3_requests.map_or(REQUESTS, usize::from)
    }

    /// Local preloads also use Rayon, so an open without an idle pool needs its own workers.
    pub(super) fn open_pool(
        &self,
        remote: usize,
        idle: Option<&rayon::ThreadPool>,
    ) -> Result<Option<rayon::ThreadPool>, CliError> {
        let threads = if remote == 0 {
            self.requests().clamp(1, 8)
        } else {
            remote.clamp(1, 32).min(self.requests().max(1))
        };
        if idle.is_some_and(|pool| remote == 0 || pool.current_num_threads() >= threads) {
            return Ok(None);
        }
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .map_err(crate::search::SearchError::from)?;
        Ok(Some(pool))
    }

    /// Explicit `--memory` cap in bytes, if given on the command line.
    pub(super) fn memory_bytes(&self) -> Option<u64> {
        self.memory.map(|size| size.as_u64())
    }
}

/// The storage of the shards that one command opens. Reads of S3 shards wait on its runtime,
/// so it must outlive them.
pub(super) struct ShardStorage {
    s3: OnceLock<S3Config>,
    cache: Option<Arc<BlockCache>>,
    /// S3 requests in flight at once, set by the first `open_all`.
    requests: usize,
    /// The most S3 requests in flight that the open files limit leaves room for.
    fit: usize,
    /// Searches that run at the same time, which the default RAM budget leaves room for.
    searches: usize,
    pub(super) pinned_searches: Option<usize>,
    /// Maximum anonymous RAM bytes to preload across shards opened in one `open_all` call.
    ram_load: u64,
    /// When true, auto-preload into RAM only for files on network filesystems such as CephFS.
    network_only: bool,
    /// Local CephFS shards open for CLI search, with read-ahead advice and direct reads.
    pub(super) search: bool,
    /// The cache keeps its original allocation across shard replacements.
    budget: Option<CacheBudget>,
    /// Old pin files survive a manifest change and may still be open in active searches.
    reserved: RandomMap<PathBuf, u64>,
    /// The decoded contig tables that all shards opened here keep together.
    tables: Arc<ContigTables>,
    /// Last joint cache total configured on `tables`.
    tables_total: usize,
    /// Dropped last so S3 clients and block cache close before the Tokio runtime shuts down.
    runtime: OnceLock<Runtime>,
}

impl ShardStorage {
    /// Storage with a lazy runtime started on the first S3 shard, so purely local commands never
    /// spawn idle tokio worker threads.
    pub(super) fn new() -> Result<Self, CliError> {
        // Each request in flight holds a connection, so the open files limit bounds them.
        let files = rlimit::increase_nofile_limit(u64::MAX).unwrap_or(OTHER_FILES * 2);
        let fit = files.saturating_sub(OTHER_FILES).max(16) as usize;
        Ok(Self {
            runtime: OnceLock::new(),
            s3: OnceLock::new(),
            cache: None,
            requests: REQUESTS.min(fit),
            fit,
            searches: 1,
            pinned_searches: None,
            ram_load: 0,
            network_only: false,
            search: false,
            budget: None,
            reserved: RandomMap::new(),
            // The share of the RAM free now for tables, open pack directories and decoded blocks
            // together; a search sets it again by its plan once its shards are open. The stage 3
            // budget does not count them again: they are in use when it reads the free RAM.
            tables_total: MemoryPlan::now(0, 1).tables as usize,
            tables: Arc::new(ContigTables::joint(MemoryPlan::now(0, 1).tables as usize)),
        })
    }

    /// Starts the S3 / block-cache tokio runtime on first use.
    fn runtime(&self) -> Result<&Runtime, CliError> {
        if let Some(runtime) = self.runtime.get() {
            return Ok(runtime);
        }
        let runtime = tokio::runtime::Builder::new_multi_thread()
            .worker_threads(self.requests.clamp(1, 8))
            .enable_all()
            .max_blocking_threads(MAX_REQUESTS + OTHER_BLOCKING)
            .build()
            .map_err(CliError::Runtime)?;
        Ok(self.runtime.get_or_init(|| runtime))
    }

    /// Leaves room in the default RAM budget for `searches` searches at the same time.
    pub(super) fn set_searches(&mut self, searches: usize) {
        self.searches = searches;
    }

    pub(super) fn searches(&self) -> usize {
        self.searches
    }

    /// Sets the automatic RAM preload budget across shards opened by `open_all`.
    pub(super) fn set_ram_load(&mut self, bytes: u64, network_only: bool) {
        self.ram_load = bytes;
        self.network_only = network_only;
    }

    /// The RAM budget of the pins and the block cache once it is open, else 0.
    pub(super) fn ram_budget(&self) -> u64 {
        self.budget.map_or(0, |budget| budget.memory)
    }

    /// Non-reclaimable share of the joint reader caches that stays resident across retries.
    pub(super) fn held_bytes(&self) -> u64 {
        ContigTables::held_share(self.tables_total) as u64
    }

    /// Sets the bytes that the contig tables, open pack directories, decoded cluster blocks and
    /// posting blocks of all shards may hold together; below 64 MiB the two readers halve it.
    pub(super) fn set_tables_bytes(&mut self, bytes: u64) {
        let total = usize::try_from(bytes).unwrap_or(usize::MAX);
        self.tables_total = total;
        self.tables.share(total);
    }

    /// The bytes that the contig tables of the shards hold, which a raise of a limit empties.
    #[cfg(test)]
    pub(super) fn tables_usage(&self) -> usize {
        self.tables.usage()
    }

    /// A line on the RAM budget and how it is shared, once the block cache is open.
    pub(super) fn budget_line(&self) -> Option<String> {
        let budget = self.budget?;
        let size = |bytes| ByteSize(bytes).display().iec().to_string();
        Some(format!(
            "jam: memory budget {}: {} pinned in RAM, {} block cache, {} for reads in flight, {} for writes",
            size(budget.memory),
            size(budget.ram_pins),
            size(budget.cache_ram),
            size(budget.fetch_room),
            size(BlockCache::write_buffers(budget.cache_disk))
        ))
    }

    /// The location of the index file at `path`: `NAME.jam` or `s3://bucket/prefix/NAME.jam`.
    pub(super) fn location(&self, path: &Path) -> Result<Location, CliError> {
        if !is_s3(path) {
            return Ok(Location::File(path.to_path_buf()));
        }
        Location::s3(&path.to_string_lossy(), self.s3()?).map_err(|source| CliError::Shard {
            path: path.to_path_buf(),
            source,
        })
    }

    pub(super) fn local_options(&self, ram_budget: u64) -> ShardOptions {
        ShardOptions {
            tables: Some(Arc::clone(&self.tables)),
            ram_budget,
            network_only: self.network_only,
            ..ShardOptions::default()
        }
    }

    /// Open all shards with one cache. Servers warm missing plans when given a disk budget.
    /// Reopens keep the cache and use disk pins only when they still fit.
    pub(super) fn open_all(
        &mut self,
        paths: &[PathBuf],
        args: &CacheArgs,
        warm_unplanned: bool,
    ) -> Result<Vec<Shard>, CliError> {
        // Server slots serve independent requests against one shard.
        if !warm_unplanned {
            self.searches = self.searches.min(paths.len().max(1));
        }
        let mut plans = Vec::new();
        let mut opened = Vec::new();
        if self.s3.get().is_none() {
            self.requests = args.requests().min(self.fit);
            if args.requests() > self.fit {
                eprintln!(
                    "jam: {} S3 requests at once, as open files are limited",
                    self.fit
                );
            }
        }
        let mut located = Vec::new();
        for path in paths {
            let location = self.location(path)?;
            if let Some(cache) = &args.cache {
                (location.keep_etags(cache)).map_err(|source| CliError::Shard {
                    path: path.clone(),
                    source,
                })?;
            }
            located.push((path, location));
        }
        // The heads of shards on S3 are read at the same time, each with a few requests.
        let remote = located
            .iter()
            .any(|(_, location)| matches!(location, Location::S3 { .. }));
        let parallel = remote && located.len() > 1 && rayon::current_thread_index().is_some();
        let read = |(_, location): &(_, Location)| match location {
            Location::S3 { .. } => location.shard_head(args.cache.is_none()).map(Some),
            Location::File(_) => Ok(None),
        };
        let heads: Vec<_> = if parallel {
            located.par_iter().map(read).collect()
        } else {
            located.iter().map(read).collect()
        };
        for ((path, location), head) in located.into_iter().zip(heads) {
            let failed = |source| CliError::Shard {
                path: path.clone(),
                source,
            };
            let head = head.map_err(failed)?;
            let mut plan = None;
            let mut download = false;
            if let (Some(head), Some(cache)) = (&head, &args.cache) {
                plan = Plan::read(cache, &head.digest).map_err(failed)?;
                if let (None, true, Some(disk)) = (&plan, warm_unplanned, args.disk) {
                    let memory = (args.memory.map(|size| size.as_u64()))
                        .unwrap_or_else(|| default_budget(self.searches));
                    plan = Some(Plan::choose(head, memory, disk.as_u64(), &[])?);
                    download = true;
                }
                plans.extend(plan.clone());
            }
            opened.push((path, location, head.map(|head| (head, plan, download))));
        }
        // The pins of all plans are admitted together before any is loaded. A shard opened
        // again keeps the block cache; its RAM pins stay on disk while the earlier one runs.
        let again = self.cache.is_some();
        if remote && !again {
            if let (Some(count), Some(cache)) = (self.pinned_searches, &args.cache)
                && plans.iter().any(|plan| {
                    plan.pins.iter().any(|pin| {
                        matches!(pin.part.as_str(), "headers" | "sketch" | "locators")
                            && plan
                                .pin_path(cache, pin)
                                .metadata()
                                .is_ok_and(|file| file.len() == pin.bytes())
                    })
                })
            {
                self.searches = count.min(paths.len().max(1));
            }
            let budget = self.cache_budget(&mut plans, args)?;
            // Pins the budget had no RAM for are read from their files on disk instead.
            let mut admitted = plans.iter();
            for (_, _, remote) in &mut opened {
                if let Some((_, Some(plan), _)) = remote
                    && let Some(kept) = admitted.next()
                {
                    for (pin, place) in plan.pins.iter_mut().zip(&kept.pins) {
                        pin.place = place.place;
                    }
                }
            }
            self.cache = Some(self.block_cache(budget, args)?);
            self.budget = Some(budget);
        }
        if let (Some(budget), Some(cache)) = (self.budget, &args.cache) {
            let disk = args.disk.map_or(budget.disk, |size| size.as_u64());
            let mut room = disk.saturating_sub(budget.cache_disk);
            for bytes in self.reserved.values() {
                room = room.saturating_sub(*bytes);
            }
            for (path, location, remote) in &mut opened {
                let Some((head, slot, download)) = remote else {
                    continue;
                };
                let Some(plan) = slot else { continue };
                if !self.reserve_pins(cache, plan, &mut room) {
                    *slot = None;
                    continue;
                }
                if *download {
                    warm(location, head, plan, cache).map_err(|source| CliError::Shard {
                        path: path.to_path_buf(),
                        source,
                    })?;
                }
                if again {
                    plan.pins.iter_mut().for_each(|pin| pin.place = Place::Ssd);
                }
            }
        }
        let per_shard = self.ram_load / (opened.len().max(1) as u64);
        let options = ShardOptions {
            cache: self.cache.clone(),
            pins: args.cache.clone(),
            tables: Some(Arc::clone(&self.tables)),
            ram_budget: per_shard,
            network_only: self.network_only,
            ..ShardOptions::default()
        };
        let local = self.local_options(per_shard);
        let open = |(path, location, head): (&PathBuf, Location, Option<(_, Option<Plan>, _)>)| {
            let shard = match head {
                None if self.search => (location.shard_head(local.pins.is_none()))
                    .and_then(|head| Shard::open_with_plan(&location, &local, head, None, true)),
                None => Shard::open_with(&location, &local),
                Some((head, plan, _)) => {
                    Shard::open_with_plan(&location, &options, head, plan.as_ref(), false)
                }
            };
            shard.map_err(|source| CliError::Shard {
                path: path.clone(),
                source,
            })
        };
        // Shards open at the same time, as opening one on S3 waits for several reads in turn.
        if !parallel {
            return opened.into_iter().map(open).collect();
        }
        let shards: Vec<_> = opened.into_par_iter().map(open).collect();
        shards.into_iter().collect()
    }

    /// Reuse a reservation only for the same file. A new manifest has its own directory.
    fn reserve_pins(&mut self, cache: &Path, plan: &Plan, room: &mut u64) -> bool {
        let mut left = *room;
        for pin in &plan.pins {
            let held = self
                .reserved
                .get(&plan.pin_path(cache, pin))
                .copied()
                .unwrap_or(0);
            let Some(rest) = left.checked_sub(pin.bytes().saturating_sub(held)) else {
                return false;
            };
            left = rest;
        }
        for pin in &plan.pins {
            let held = self.reserved.entry(plan.pin_path(cache, pin)).or_default();
            *held = (*held).max(pin.bytes());
        }
        *room = left;
        true
    }

    /// The budgets of the command line, else of the plans, shared by the pins of all `plans`
    /// and the block cache, or an error when the pins leave too little. RAM pins that do not fit
    /// together are moved to disk in `plans`.
    fn cache_budget(&self, plans: &mut [Plan], args: &CacheArgs) -> Result<CacheBudget, CliError> {
        let largest = |budget: fn(&Plan) -> u64| plans.iter().map(budget).max();
        let given = (args.memory.map(|size| size.as_u64())).or(largest(|plan| plan.memory));
        let memory = given.unwrap_or_else(|| default_budget(self.searches));
        if let (Some(given), Some(available)) = (given, available())
            && given > available
        {
            let size = |bytes| ByteSize(bytes).display().iec().to_string();
            eprintln!(
                "jam: the memory budget {} is more than the {} available",
                size(given),
                size(available)
            );
        }
        let disk = (args.disk.map(|size| size.as_u64()))
            .or(largest(|plan| plan.disk))
            .unwrap_or(0);
        let ram = plans.iter().flat_map(|plan| &plan.pins);
        let wanted = Pin::total(ram.filter(|pin| pin.place == Place::Ram))?;
        let budget = CacheBudget::admit(memory, disk, plans)?;
        if budget.ram_pins < wanted {
            let size = |bytes| ByteSize(bytes).display().iec().to_string();
            eprintln!(
                "jam: {} of the {} RAM pins are read from disk, as the memory budget {} leaves no \
                 more room",
                size(wanted - budget.ram_pins),
                size(wanted),
                size(memory)
            );
        }
        Ok(budget)
    }

    /// The block cache of an admitted budget. The RAM pins, the block cache and the room of
    /// the reads in flight stay within the RAM budget.
    fn block_cache(
        &mut self,
        budget: CacheBudget,
        args: &CacheArgs,
    ) -> Result<Arc<BlockCache>, CliError> {
        let mut config = CacheConfig {
            read_ahead: self.requests,
            ..CacheConfig::new(budget.cache_ram, BLOCK_BYTES)
        };
        if let Some(directory) = &args.cache
            && budget.cache_disk > 0
        {
            let directory = directory.join(BLOCKS_DIRECTORY);
            config.disk = Some(DiskConfig {
                directory,
                bytes: budget.cache_disk,
            });
        }
        Ok(BlockCache::open_reserved(
            &config,
            self.runtime()?.handle().clone(),
            budget.fetch_room,
        )?)
    }

    pub(super) fn limit_requests(&mut self, requests: usize) {
        self.requests = self.requests.min(requests);
    }

    pub(super) fn s3(&self) -> Result<&S3Config, CliError> {
        if let Some(config) = self.s3.get() {
            return Ok(config);
        }
        let handle = self.runtime()?.handle().clone();
        let limits = S3Limits {
            max_in_flight: self.requests,
            ..S3Limits::default()
        };
        let config = S3Config::from_environment(limits, handle)?;
        Ok(self.s3.get_or_init(|| config))
    }
}

/// How the RAM and disk budgets are shared by the pins of the plans and the block cache.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct CacheBudget {
    memory: u64,
    disk: u64,
    ram_pins: u64,
    cache_ram: u64,
    fetch_room: u64,
    cache_disk: u64,
}

impl CacheBudget {
    /// Reserve the pins, the disk write pool and fetches before sizing the RAM cache. The RAM
    /// pins of all plans share the room the block cache leaves; those that do not fit are moved
    /// to disk in `plans`.
    fn admit(memory: u64, disk: u64, plans: &mut [Plan]) -> Result<Self, CliError> {
        let disk_pins = Pin::total(plans.iter().flat_map(|plan| &plan.pins))?;
        let size = |bytes| ByteSize(bytes).display().iec().to_string();
        let Some(cache_disk) = disk.checked_sub(disk_pins) else {
            return Err(CliError::Usage(format!(
                "the disk budget {} is less than the {} of the pins",
                size(disk),
                size(disk_pins)
            )));
        };
        let minimum = BlockCache::minimum_ram(cache_disk);
        let Some(room) = memory.checked_sub(minimum) else {
            return Err(CliError::Usage(format!(
                "the memory budget {} is less than the {} that the block cache needs",
                size(memory),
                size(minimum)
            )));
        };
        let ram_pins = Plan::admit_ram(plans, room);
        let left = memory - ram_pins - BlockCache::write_buffers(cache_disk);
        let fetch_room = BlockCache::fetch_room(left);
        let cache_ram = left - fetch_room;
        Ok(Self {
            memory,
            disk,
            ram_pins,
            cache_ram,
            fetch_room,
            cache_disk,
        })
    }
}

/// Whether `path` names an S3 object, `s3://bucket/key`.
pub(super) fn is_s3(path: &Path) -> bool {
    path.to_string_lossy().starts_with("s3://")
}

/// The name of the index file at `path` in records: its file name without `.jam`.
pub(super) fn shard_name(path: &Path) -> String {
    let name = path
        .file_name()
        .map(|name| name.to_string_lossy().into_owned());
    let name = name.unwrap_or_else(|| path.display().to_string());
    name.strip_suffix(".jam")
        .map_or(name.clone(), str::to_string)
}

/// Path components of `path` used to disambiguate colliding shard names, without `.jam` on the
/// final file component.
fn shard_parts(path: &Path) -> Vec<String> {
    let mut parts: Vec<String> = if is_s3(path) {
        let text = path.to_string_lossy();
        let rest = text.strip_prefix("s3://").unwrap_or(&text);
        rest.split('/')
            .filter(|part| !part.is_empty())
            .map(str::to_string)
            .collect()
    } else {
        path.components()
            .filter_map(|part| match part {
                Component::Normal(text) => Some(text.to_string_lossy().into_owned()),
                Component::ParentDir => Some("..".to_string()),
                _ => None,
            })
            .collect()
    };
    if let Some(last) = parts.last_mut()
        && let Some(stem) = last.strip_suffix(".jam")
    {
        *last = stem.to_string();
    }
    if parts.is_empty() {
        parts.push(shard_name(path));
    }
    parts
}

/// Distinct record names for `paths`: uses [`shard_name`] when unique, and adds the fewest
/// parent path segments needed to separate colliding stems (such as `s00/shard-0000`).
pub(super) fn shard_names(paths: &[PathBuf]) -> Result<Vec<String>, CliError> {
    let parts: Vec<Vec<String>> = paths.iter().map(|path| shard_parts(path)).collect();
    let mut depths = vec![1usize; paths.len()];
    loop {
        let names: Vec<String> = parts
            .iter()
            .zip(&depths)
            .map(|(segs, &depth)| {
                let start = segs.len().saturating_sub(depth);
                segs[start..].join("/")
            })
            .collect();
        let mut counts = crate::RandomMap::new();
        for name in &names {
            *counts.entry(name.as_str()).or_insert(0usize) += 1;
        }
        let mut grew = false;
        let mut clash = None;
        for (index, name) in names.iter().enumerate() {
            if counts[name.as_str()] > 1 {
                if depths[index] < parts[index].len() {
                    depths[index] += 1;
                    grew = true;
                } else if clash.is_none() {
                    clash = Some(name.clone());
                }
            }
        }
        drop(counts);
        if !grew {
            if let Some(name) = clash {
                return Err(CliError::Usage(format!(
                    "two shards are named {name}; records could not tell them apart"
                )));
            }
            return Ok(names);
        }
    }
}

impl Drop for ShardStorage {
    fn drop(&mut self) {
        // The disk level is best effort: blocks that fail to reach it are fetched again later,
        // so a failed close or dropped blocks are reported, not raised.
        match self.cache.as_ref().map(|cache| cache.close()) {
            Some(Ok(counts)) if counts.dropped > 0 => eprintln!(
                "jam: warning: the disk cache dropped {} of {} evicted blocks, as its write \
                 queue was full",
                counts.dropped,
                counts.dropped + counts.packed
            ),
            Some(Err(error)) => eprintln!("jam: warning: the disk cache did not close: {error}"),
            _ => {}
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_support::{random_bases, rng, runtime, serve_directory, test_shard};

    #[test]
    fn bounded_shard_opens() {
        let mut args = CacheArgs::default();
        let search = rayon::ThreadPoolBuilder::new()
            .num_threads(1)
            .build()
            .unwrap();
        assert!(args.open_pool(0, Some(&search)).unwrap().is_none());
        let local = args.open_pool(0, None).unwrap().unwrap();
        assert_eq!(local.install(rayon::current_num_threads), 8);
        let pool = args.open_pool(10, Some(&search)).unwrap().unwrap();
        assert_eq!(pool.current_num_threads(), 10);
        assert_eq!(
            args.open_pool(50, None)
                .unwrap()
                .unwrap()
                .current_num_threads(),
            32
        );
        assert!(args.open_pool(10, Some(&pool)).unwrap().is_none());
        args.s3_requests = Some(1);
        assert!(args.open_pool(10, Some(&search)).unwrap().is_none());
        let reopen = args.open_pool(10, None).unwrap().unwrap();
        assert_eq!(reopen.current_num_threads(), 1);
        assert!(reopen.install(|| search.current_thread_index().is_none()));
    }

    #[test]
    fn local_storage_lazy() {
        let directory = tempfile::tempdir().unwrap();
        let local = test_shard(directory.path(), &[vec![random_bases(&mut rng(19), 2_000)]]);
        let mut storage = ShardStorage::new().unwrap();
        let paths = [directory.path().join("shard.jam")];
        let opened = storage
            .open_all(&paths, &CacheArgs::default(), false)
            .unwrap();
        assert_eq!(opened.len(), 1);
        assert_eq!(opened[0].digest(), local.digest());
        assert!(storage.runtime.get().is_none());
        assert!(storage.s3.get().is_none());
    }

    #[test]
    fn serve_warms_unplanned() {
        let directory = tempfile::tempdir().unwrap();
        let mut rng = rng(9);
        let entries: Vec<Vec<Vec<u8>>> = (0..2)
            .map(|_| vec![random_bases(&mut rng, 20_000)])
            .collect();
        let local = test_shard(directory.path(), &entries);
        let (server, asked) = serve_directory(directory.path());
        let endpoint = Some(server.address.as_str());
        let config = S3Config::new("local", endpoint, true, S3Limits::default(), runtime());
        let config = config.unwrap().unsigned();
        let cache = directory.path().join("cache");
        let args = CacheArgs {
            cache: Some(cache.clone()),
            memory: Some(ByteSize::gib(1)),
            disk: Some(ByteSize::gib(1)),
            s3_requests: None,
        };
        let paths = [PathBuf::from("s3://bucket/shard.jam")];
        let open = |warm_unplanned: bool| {
            let mut storage = ShardStorage::new().unwrap();
            if !warm_unplanned {
                storage.set_searches(4);
                storage.pinned_searches = Some(8);
            }
            assert!(storage.s3.set(config.clone()).is_ok());
            storage.open_all(&paths, &args, warm_unplanned).unwrap();
            storage.searches()
        };
        // A search reads through the block cache alone; a server warms the default plan.
        let cold = open(false);
        assert_eq!(cold, 1);
        assert_eq!(Plan::read(&cache, local.digest()).unwrap(), None);
        assert_eq!(open(true), 1);
        let plan = Plan::read(&cache, local.digest()).unwrap().unwrap();
        let parts: Vec<(&str, Place)> = (plan.pins.iter())
            .map(|pin| (pin.part.as_str(), pin.place))
            .collect();
        let all = [
            ("headers", Place::Ram),
            ("sketch", Place::Ram),
            ("locators", Place::Ram),
        ];
        assert_eq!(parts, all);
        let pinned = open(false);
        assert_eq!(pinned, 1);
        let budget = |count| {
            let free = Some(8 << 30);
            let cache = 1 << 30;
            (
                crate::cli::memory::align_budget_from(free, cache, count),
                MemoryPlan::of(free, cache, count),
            )
        };
        assert_eq!(budget(pinned), budget(cold));
        assert!(budget(pinned).0 > 0);
        // The next start finds the plan and reads the seeds from the pins alone: the seeds file
        // only gets the read of its header, which checks it, as its manifest is kept locally.
        let before = asked.lock().unwrap().len();
        assert_eq!(open(true), 1);
        let asked = asked.lock().unwrap();
        let seeds = asked[before..].iter().filter(|k| *k == "shard.jam").count();
        assert_eq!(seeds, 1);
    }

    /// RAM pins of plans that fit alone but not together share the room: the second plan's pin
    /// is read from disk. One byte less than the least room after a pin moves it to disk, while
    /// overflowing pins, pins past the disk and a budget below the cache's least are refused.
    #[test]
    fn aggregate_pins_fit() {
        let mib = 1u64 << 20;
        assert_eq!(BlockCache::minimum_ram(0), 96 * mib);
        let pin = |bytes: u64, place| Pin {
            part: "sketch".into(),
            file: "shard.jam".into(),
            start: 0,
            end: bytes,
            sha256: String::new(),
            place,
            meta: None,
        };
        let plan = |pins| Plan {
            shard: String::new(),
            memory: 1 << 30,
            disk: 1 << 30,
            pins,
        };
        let big = plan(vec![pin(600 * mib, Place::Ram), pin(100 * mib, Place::Ssd)]);
        let alone = CacheBudget::admit(1 << 30, 1 << 30, &mut [big.clone()]).unwrap();
        assert_eq!((alone.ram_pins, alone.cache_disk), (600 * mib, 324 * mib));
        assert!(
            alone.ram_pins
                + alone.cache_ram
                + alone.fetch_room
                + BlockCache::write_buffers(alone.cache_disk)
                == 1 << 30
        );
        let mut both = [big.clone(), big];
        let shared = CacheBudget::admit(1 << 30, 4 << 30, &mut both).unwrap();
        assert_eq!(shared.ram_pins, 600 * mib);
        let places = both.map(|plan| plan.pins[0].place);
        assert_eq!(places, [Place::Ram, Place::Ssd]);
        // Exactly the least room after the pins, and one byte short of it.
        let pins = [plan(vec![pin(500 * mib, Place::Ram)])];
        for (disk, buffers) in [(0, 0), (64, 16), (512, 32), (4096, 128)] {
            let memory = (500 + 96 + buffers) * mib;
            let disk = (500 + disk) * mib;
            let exact = CacheBudget::admit(memory, disk, &mut pins.clone()).unwrap();
            assert_eq!(exact.cache_ram, 64 * mib);
            let mut short = pins.clone();
            let moved = CacheBudget::admit(memory - 1, disk, &mut short).unwrap();
            assert_eq!((moved.ram_pins, short[0].pins[0].place), (0, Place::Ssd));
            assert!(CacheBudget::admit((96 + buffers) * mib - 1, disk, &mut short).is_err());
        }
        for (start, end, meta) in [
            (2, 1, None),
            (2, 1, Some(0..1)),
            (0, u64::MAX, Some(0..u64::MAX)),
        ] {
            let malformed = Pin {
                start,
                meta,
                ..pin(end, Place::Ssd)
            };
            let mut plans = [plan(vec![malformed])];
            assert!(CacheBudget::admit(u64::MAX, u64::MAX, &mut plans).is_err());
        }
        let mut huge = [plan(vec![pin(u64::MAX, Place::Ram), pin(1, Place::Ram)])];
        assert!(CacheBudget::admit(u64::MAX, u64::MAX, &mut huge).is_err());
        assert!(CacheBudget::admit(1 << 30, 500 * mib - 1, &mut pins.clone()).is_err());
        assert_eq!(
            CacheBudget::admit(1 << 30, 500 * mib, &mut pins.clone())
                .unwrap()
                .cache_disk,
            0
        );
    }

    /// Two warmed shards whose RAM pins fit the memory budget alone but not together both open,
    /// the pins without room read from their files on disk.
    #[test]
    fn ram_pins_shared() {
        let directory = tempfile::tempdir().unwrap();
        let mut rng = rng(11);
        let shards: Vec<Shard> = ["one", "two"]
            .iter()
            .map(|name| {
                let path = directory.path().join(name);
                std::fs::create_dir(&path).unwrap();
                test_shard(&path, &[vec![random_bases(&mut rng, 20_000)]])
            })
            .collect();
        let (server, _) = serve_directory(directory.path());
        let endpoint = Some(server.address.as_str());
        let config = S3Config::new("local", endpoint, true, S3Limits::default(), runtime());
        let config = config.unwrap().unsigned();
        let cache = directory.path().join("cache");
        let paths =
            ["one", "two"].map(|name| PathBuf::from(format!("s3://bucket/{name}/shard.jam")));
        let open = |memory: u64| {
            let args = CacheArgs {
                cache: Some(cache.clone()),
                memory: Some(ByteSize::b(memory)),
                disk: Some(ByteSize::gib(1)),
                s3_requests: None,
            };
            let mut storage = ShardStorage::new().unwrap();
            assert!(storage.s3.set(config.clone()).is_ok());
            let opened = storage.open_all(&paths, &args, true).unwrap();
            assert!(opened.iter().all(|shard| shard.packed(0).is_ok()));
            (opened.len(), storage.budget.unwrap().ram_pins)
        };
        assert_eq!(open(1 << 30).0, 2);
        let plans: Vec<Plan> = (shards.iter())
            .map(|shard| Plan::read(&cache, shard.digest()).unwrap().unwrap())
            .collect();
        let ram = |plan: &Plan| {
            Pin::total(plan.pins.iter().filter(|pin| pin.place == Place::Ram)).unwrap()
        };
        let pins = Pin::total(plans.iter().flat_map(|plan| &plan.pins)).unwrap();
        let least = BlockCache::minimum_ram((1 << 30) - pins);
        let (one, two) = (ram(&plans[0]), ram(&plans[1]));
        assert!(one > 0 && two > 0);
        let (opened, ram_pins) = open(least + one.max(two));
        assert_eq!(opened, 2);
        assert!(ram_pins > 0 && ram_pins <= one.max(two));
    }

    /// A server opens its shard again with the same storage, so with the same block cache, while
    /// the first shard still runs; the saved plan keeps its RAM pins.
    #[test]
    fn shard_opened_twice() {
        let directory = tempfile::tempdir().unwrap();
        let mut rng = rng(10);
        let entries = vec![vec![random_bases(&mut rng, 20_000)]];
        test_shard(directory.path(), &entries);
        let (server, _) = serve_directory(directory.path());
        let endpoint = Some(server.address.as_str());
        let config = S3Config::new("local", endpoint, true, S3Limits::default(), runtime());
        let args = CacheArgs {
            cache: Some(directory.path().join("cache")),
            memory: Some(ByteSize::gib(1)),
            disk: Some(ByteSize::gib(1)),
            s3_requests: None,
        };
        let mut storage = ShardStorage::new().unwrap();
        assert!(storage.s3.set(config.unwrap().unsigned()).is_ok());
        let paths = [PathBuf::from("s3://bucket/shard.jam")];
        let first = storage.open_all(&paths, &args, true).unwrap();
        let (cache, budget) = (storage.cache.clone().unwrap(), storage.budget);
        let second = storage.open_all(&paths, &args, true).unwrap();
        assert_eq!((first.len(), second.len()), (1, 1));
        assert!(Arc::ptr_eq(&cache, storage.cache.as_ref().unwrap()));
        assert_eq!(storage.budget, budget);
        let plan = Plan::read(&directory.path().join("cache"), first[0].digest()).unwrap();
        assert!(plan.unwrap().pins.iter().any(|pin| pin.place == Place::Ram));
        let entry = first[0].manifest().entries[0].name.clone();
        assert_eq!(second[0].manifest().entries[0].name, entry);

        // A different manifest needs new files while both previous shards still hold theirs.
        let next = directory.path().join("next");
        std::fs::create_dir(&next).unwrap();
        let replacement = test_shard(&next, &[vec![random_bases(&mut rng, 40_000)]]);
        let paths = [PathBuf::from("s3://bucket/next/shard.jam")];
        let reopened = storage.open_all(&paths, &args, true).unwrap();
        assert_eq!(reopened[0].digest(), replacement.digest());
        assert!(reopened[0].packed(0).is_ok());
        let directory = args.cache.as_ref().unwrap().join(replacement.digest());
        assert!(!directory.exists());
        assert!(Arc::ptr_eq(&cache, storage.cache.as_ref().unwrap()));
        assert_eq!(storage.budget, budget);
    }

    #[test]
    fn shard_names_unique() {
        let single = [PathBuf::from("s3://bucket/shards/s00/shard-0000.jam")];
        assert_eq!(shard_names(&single).unwrap(), ["shard-0000"]);

        let s3_shards: Vec<PathBuf> = (0..16)
            .map(|i| PathBuf::from(format!("s3://pt-spire/shards/s{i:02}/shard-0000.jam")))
            .collect();
        let expected: Vec<String> = (0..16).map(|i| format!("s{i:02}/shard-0000")).collect();
        assert_eq!(shard_names(&s3_shards).unwrap(), expected);

        let mixed = [
            PathBuf::from("/data/alpha.jam"),
            PathBuf::from("/data/run1/s00/shard-0000.jam"),
            PathBuf::from("/data/run2/s00/shard-0000.jam"),
        ];
        assert_eq!(
            shard_names(&mixed).unwrap(),
            ["alpha", "run1/s00/shard-0000", "run2/s00/shard-0000"]
        );

        let nested = [
            PathBuf::from("shard-0000.jam"),
            PathBuf::from("s00/shard-0000.jam"),
        ];
        assert_eq!(
            shard_names(&nested).unwrap(),
            ["shard-0000", "s00/shard-0000"]
        );

        let duplicate = [
            PathBuf::from("s00/shard-0000.jam"),
            PathBuf::from("./s00/shard-0000.jam"),
        ];
        let err = shard_names(&duplicate).unwrap_err();
        assert!(
            err.to_string()
                .contains("two shards are named s00/shard-0000"),
            "{err}"
        );
    }
}
