//! The RAM budget of a command when `--memory` does not give it: a share of the RAM that its
//! cgroup and the machine leave to the process.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use crate::index::ContigTables;
use crate::search::AlignStageConfig;
use bytesize::ByteSize;
use std::path::{Path, PathBuf};

/// RAM that one search takes besides the pins and the block cache, at most: 0.3 to 1.5 GB were
/// measured with 8 threads.
const SEARCH_BYTES: u64 = 3 << 29;
/// Conservative RAM reserve for open index metadata (page tables, overflow filters, manifests,
/// and page CRCs) and process overhead besides active searches, pins, and the block cache.
const PROCESS_BYTES: u64 = 8 << 30;
/// The least default budget.
const LEAST: u64 = 1 << 30;
/// Base working RAM kept free for `jam screen` (alignment, batches, decompression, page cache).
const SCREEN_BASE: u64 = 3 << 30;
/// Extra working RAM kept free per Rayon pool in `jam screen`.
const SCREEN_POOL: u64 = 1 << 30;
/// Base working RAM kept free for `jam serve` beyond concurrent search slots.
const SERVE_BASE: u64 = 4 << 30;
/// Maximum shard size auto-loaded in one-shot `jam search` on network filesystems.
const SEARCH_CEPH_CAP: u64 = 64 << 20;

/// Safe RAM budget for preloading shard data given live `free` room and `reserve` working bytes:
/// at most half of free RAM, and always leaving at least `reserve` bytes untouched.
pub(super) fn load_budget(free: Option<u64>, reserve: u64) -> u64 {
    let Some(free) = free else {
        return 0;
    };
    (free / 2).min(free.saturating_sub(reserve))
}

/// RAM budget for preloading a `jam screen` catalog shard across `pools` Rayon pools.
pub(super) fn screen_budget(free: Option<u64>, pools: usize) -> u64 {
    let reserve = SCREEN_BASE.saturating_add(SCREEN_POOL.saturating_mul(pools.max(1) as u64));
    load_budget(free, reserve)
}

/// RAM budget for preloading a `jam serve` shard with `searches` concurrent search slots.
pub(super) fn serve_budget(free: Option<u64>, searches: usize) -> u64 {
    let reserve = SERVE_BASE.saturating_add(SEARCH_BYTES.saturating_mul(searches.max(1) as u64));
    load_budget(free, reserve)
}

/// Conservative RAM preload budget for one-shot `jam search` on tiny network-FS shards.
pub(super) fn search_budget(free: Option<u64>) -> u64 {
    load_budget(free, SERVE_BASE).min(SEARCH_CEPH_CAP)
}

/// The default budget for pins, the block cache and the buffers of reads: half the RAM available
/// to the process, less what the process and `searches` searches at the same time take, but at
/// least 1 GiB.
pub(super) fn default_budget(searches: usize) -> u64 {
    budget_of(available(), searches)
}

fn budget_of(available: Option<u64>, searches: usize) -> u64 {
    let Some(available) = available else {
        return LEAST;
    };
    let taken = SEARCH_BYTES
        .saturating_mul(searches.max(1) as u64)
        .saturating_add(PROCESS_BYTES);
    (available / 2)
        .min(available.saturating_sub(taken))
        .max(LEAST)
}

/// The RAM available to the process: the lowest limit of its cgroup and the cgroups above it,
/// or the RAM the machine has available, whichever is less.
pub(crate) fn available() -> Option<u64> {
    lowest_of(|text| cgroup_limit(text, Path::new(ROOT)))
}

/// How a search run shares the RAM free for it once its shards are open: the pins and the block
/// cache, the working memory of each search at once, a margin for estimates that are too low,
/// and, of the rest, a share for the contig tables, one for the lookup keys and records of one
/// batch of queries, one for the events that queries searched at the same time keep until the
/// queries before them are written, and one for those queries. The first three are fixed
/// demands, which can exceed the free RAM; then the shares are zero. Otherwise all parts sum to at
/// most the free RAM, so more RAM gives larger shares. The stage 3 budget is no share: it is that
/// of the RAM free at the start of the run, for every query searched alone, and before a limit is
/// raised the contig tables, the held seeds of a batch and the lookups made once are let go.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(super) struct MemoryPlan {
    /// The free RAM read, or the fixed stage 3 budget and one search when it is not known.
    pub free: u64,
    pub storage: u64,
    pub searches: u64,
    pub margin: u64,
    pub tables: u64,
    pub batch: u64,
    pub events: u64,
    pub together: u64,
}

impl MemoryPlan {
    /// The plan of a run with `storage` bytes of pins and block cache and `searches` searches at
    /// the same time, from the RAM free now.
    pub(super) fn now(storage: u64, searches: usize) -> Self {
        Self::of(free_room(), storage, searches)
    }

    /// The plan with `free` bytes free. The margin is an eighth of them; of the rest, the contig
    /// tables take an eighth, a batch a quarter, the kept events an eighth, and the queries at the
    /// same time the remainder.
    pub(super) fn of(free: Option<u64>, storage: u64, searches: usize) -> Self {
        let searches = SEARCH_BYTES.saturating_mul(searches.max(1) as u64);
        let free = free.unwrap_or_else(|| {
            AlignStageConfig::default()
                .memory_budget
                .saturating_add(searches)
        });
        let mut plan = Self {
            free,
            storage,
            searches,
            margin: free / 8,
            tables: 0,
            batch: 0,
            events: 0,
            together: 0,
        };
        let rest = free.saturating_sub(plan.fixed());
        (plan.tables, plan.batch, plan.events) = (rest / 8, rest / 4, rest / 8);
        plan.together = rest - plan.tables - plan.batch - plan.events;
        plan
    }

    /// The fixed demands: pins and block cache, the searches and the margin.
    pub(super) fn fixed(&self) -> u64 {
        (self.storage.saturating_add(self.searches)).saturating_add(self.margin)
    }

    /// The joint budget of contig tables, open packs and decoded blocks: the table share less
    /// the `pages` that the seeds files cache within it.
    pub(super) fn joint(&self, pages: u64) -> u64 {
        self.tables.saturating_sub(pages)
    }

    /// The bytes of `joint(pages)` that a raise does not give back, floors included; the stage
    /// 3 budget leaves them out, so the RAM read free once is not spent twice.
    pub(super) fn held(&self, pages: u64) -> u64 {
        let joint = usize::try_from(self.joint(pages)).unwrap_or(usize::MAX);
        ContigTables::held_share(joint) as u64
    }

    /// The plan as a line for the standard error.
    pub(super) fn line(&self) -> String {
        let size = |bytes| ByteSize(bytes).display().iec().to_string();
        format!(
            "jam: memory plan of {} free: {} pins and block cache, {} for the searches, {} margin, \
             {} contig tables, {} for one batch, {} for kept events, {} for queries at the same \
             time",
            size(self.free),
            size(self.storage),
            size(self.searches),
            size(self.margin),
            size(self.tables),
            size(self.batch),
            size(self.events),
            size(self.together)
        )
    }
}

/// The memory budget of stage 3 for an entry that passed a limit and is aligned again alone, when
/// `searches` searches run at the same time beside `taken` bytes of pins and block cache: the RAM
/// free now, less `taken` and what the searches take, shared by the searches. Without a known
/// free RAM, the fixed budget of the stage 3 settings, which it says on the standard error.
pub(super) fn align_budget(taken: u64, searches: usize) -> u64 {
    align_budget_from(free_room(), taken, searches)
}

/// As `align_budget`, with `free` bytes free.
pub(super) fn align_budget_from(free: Option<u64>, taken: u64, searches: usize) -> u64 {
    if free.is_none() {
        let fixed = ByteSize(AlignStageConfig::default().memory_budget);
        eprintln!(
            "jam: the free memory is not known; entries that pass a limit are aligned again \
             within a fixed memory budget of {}",
            fixed.display().iec()
        );
    }
    align_budget_of(free, taken, 0, searches)
}

/// Computes the current stage 3 memory budget from live cgroup/host free room (with reclaimable
/// file pages subtracted), without logging on every request.
pub(super) fn dynamic_align_budget(taken: u64, searches: usize) -> u64 {
    align_budget_of(free_room(), taken, 0, searches)
}

/// The RAM free now for the process: the room of its cgroup, or the RAM the machine has
/// available, whichever is less.
pub(crate) fn free_room() -> Option<u64> {
    lowest_of(|text| cgroup_room(text, Path::new(ROOT)))
}

fn align_budget_of(free: Option<u64>, taken: u64, held: u64, searches: usize) -> u64 {
    let Some(free) = free else {
        return AlignStageConfig::default().memory_budget;
    };
    let searches = searches.max(1) as u64;
    let left = free.saturating_add(held).saturating_sub(taken);
    left.saturating_sub(SEARCH_BYTES.saturating_mul(searches)) / searches
}

/// The RAM the machine has available, or what `cgroup` gives for the text of
/// `/proc/self/cgroup`, whichever is less.
fn lowest_of(cgroup: impl Fn(&str) -> Option<u64>) -> Option<u64> {
    let machine = std::fs::read_to_string("/proc/meminfo").ok();
    let machine = machine.as_deref().and_then(mem_available);
    let own = std::fs::read_to_string("/proc/self/cgroup").ok();
    match (machine, own.as_deref().and_then(cgroup)) {
        (Some(machine), Some(cgroup)) => Some(machine.min(cgroup)),
        (machine, cgroup) => machine.or(cgroup),
    }
}

/// Where the cgroup file system is mounted.
const ROOT: &str = "/sys/fs/cgroup";

/// The `MemAvailable` line of `/proc/meminfo`, in bytes.
fn mem_available(meminfo: &str) -> Option<u64> {
    let line = meminfo
        .lines()
        .find(|line| line.starts_with("MemAvailable:"))?;
    let kib: u64 = line.split_whitespace().nth(1)?.parse().ok()?;
    kib.checked_mul(1024)
}

/// The lowest memory limit of the cgroup in `/proc/self/cgroup` (`own`) and those above it,
/// below `root`: `memory.max` of cgroup v2, else `memory.limit_in_bytes` of v1.
fn cgroup_limit(own: &str, root: &Path) -> Option<u64> {
    cgroup_least(own, root, false, |limit, _| limit)
}

/// The least room, memory limit less use, of the cgroup in `own` and those above it, below
/// `root`. With cgroup v2 the limit is the lower of `memory.max` and `memory.high`, above which
/// the kernel slows the process down, and `memory.current` is the use; with v1 they are
/// `memory.limit_in_bytes` and `memory.usage_in_bytes`. The use leaves out the file pages of
/// `memory.stat`, which the kernel reclaims, as `MemAvailable` does. In a container with its own
/// cgroup namespace, as in a Kubernetes pod, the cgroup of the container is the root.
fn cgroup_room(own: &str, root: &Path) -> Option<u64> {
    cgroup_least(own, root, true, |limit, used| {
        limit.saturating_sub(used.unwrap_or(0))
    })
}

/// The least of `value` (of the limit and the use) over the cgroups with a memory limit, from
/// the cgroup in `own` up to `root`. With `high`, `memory.high` of v2 limits too.
fn cgroup_least(
    own: &str,
    root: &Path,
    high: bool,
    value: impl Fn(u64, Option<u64>) -> u64,
) -> Option<u64> {
    let v2 = own.lines().find_map(|line| line.strip_prefix("0::"));
    // The file pages in `memory.stat`, active and inactive, of the cgroup and those below it.
    let file_keys = match v2 {
        Some(_) => ["inactive_file", "active_file"],
        None => ["total_inactive_file", "total_active_file"],
    };
    let (base, (file, use_file), path) = match v2 {
        Some(path) => (root.to_path_buf(), ("memory.max", "memory.current"), path),
        None => {
            let line = own
                .lines()
                .find(|line| line.split(':').nth(1) == Some("memory"))?;
            let path = line.splitn(3, ':').nth(2)?;
            let files = ("memory.limit_in_bytes", "memory.usage_in_bytes");
            (root.join("memory"), files, path)
        }
    };
    let read = |path: PathBuf| {
        let text = std::fs::read_to_string(path).ok();
        text.and_then(|text| text.trim().parse::<u64>().ok())
    };
    let mut directory: PathBuf = base.join(path.trim_start_matches('/'));
    let mut least: Option<u64> = None;
    loop {
        // "max" means no limit; v1 writes a huge number instead.
        let high = high.then(|| read(directory.join("memory.high"))).flatten();
        let limit = match (read(directory.join(file)), high) {
            (Some(limit), Some(high)) => Some(limit.min(high)),
            (limit, high) => limit.or(high),
        };
        if let Some(limit) = limit {
            let stat = std::fs::read_to_string(directory.join("memory.stat")).unwrap_or_default();
            let reclaimable: u64 = file_keys
                .iter()
                .filter_map(|key| stat_value(&stat, key))
                .sum();
            let used = read(directory.join(use_file)).map(|used| used.saturating_sub(reclaimable));
            let value = value(limit, used);
            least = Some(least.map_or(value, |least| least.min(value)));
        }
        if directory == base || !directory.pop() || !directory.starts_with(&base) {
            return least;
        }
    }
}

/// The value of `key` in the text of a `memory.stat` file.
fn stat_value(stat: &str, key: &str) -> Option<u64> {
    let line = stat
        .lines()
        .find(|line| line.split_whitespace().next() == Some(key))?;
    line.split_whitespace().nth(1)?.parse().ok()
}

#[cfg(test)]
mod tests {
    use super::super::storage::{CacheArgs, ShardStorage};
    use super::*;
    use crate::test_support::{random_bases, rng, test_shard};

    #[test]
    fn budget_by_ram() {
        let gib = 1u64 << 30;
        // 16 GiB: the process takes 8 GiB, so one search leaves 6.5 GiB, four leave 2 GiB and
        // eight leave the least.
        assert_eq!(budget_of(Some(16 * gib), 1), 13 * gib / 2);
        assert_eq!(budget_of(Some(16 * gib), 4), 2 * gib);
        assert_eq!(budget_of(Some(16 * gib), 8), gib);
        // 96 GiB: half, as the process and four searches take only 14 GiB.
        assert_eq!(budget_of(Some(96 * gib), 4), 48 * gib);
        // Little RAM, or none known: 1 GiB.
        assert_eq!(budget_of(Some(2 * gib), 4), gib);
        assert_eq!(budget_of(None, 1), gib);
    }

    #[test]
    fn load_budgets_tiered() {
        let gib = 1u64 << 30;
        let mib = 1u64 << 20;
        // Commodity 16 GiB: 1-pool screen reserves 4 GiB and allows up to half (8 GiB).
        assert_eq!(screen_budget(Some(16 * gib), 1), 8 * gib);
        assert_eq!(screen_budget(Some(8 * gib), 1), 4 * gib);
        assert_eq!(screen_budget(Some(6 * gib), 1), 2 * gib);
        assert_eq!(screen_budget(Some(4 * gib), 1), 0);
        assert_eq!(screen_budget(None, 1), 0);
        // Multi-pool screen reserves 1 GiB per extra pool.
        assert_eq!(screen_budget(Some(8 * gib), 2), 3 * gib);
        // Server: 4 concurrent searches reserve 10 GiB (4 GiB base + 6 GiB searches).
        assert_eq!(serve_budget(Some(16 * gib), 4), 6 * gib);
        assert_eq!(serve_budget(Some(256 * gib), 4), 128 * gib);
        assert_eq!(serve_budget(Some(8 * gib), 4), 0);
        // One-shot search caps tiny network-FS preload at 64 MiB.
        assert_eq!(search_budget(Some(16 * gib)), 64 * mib);
        assert_eq!(search_budget(Some(4 * gib)), 0);
    }

    #[test]
    fn limits_read() {
        let meminfo = "MemTotal:       32000000 kB\nMemAvailable:   20000000 kB\n";
        assert_eq!(mem_available(meminfo), Some(20_000_000 * 1024));
        assert_eq!(mem_available("MemTotal: 1 kB\n"), None);
        let root = tempfile::tempdir().unwrap();
        let job = root.path().join("slice/job");
        std::fs::create_dir_all(&job).unwrap();
        std::fs::write(job.join("memory.max"), "max\n").unwrap();
        std::fs::write(root.path().join("slice/memory.max"), "17179869184\n").unwrap();
        assert_eq!(cgroup_limit("0::/slice/job\n", root.path()), Some(16 << 30));
        assert_eq!(cgroup_limit("0::/other\n", root.path()), None);
        let v1 = root.path().join("memory/job");
        std::fs::create_dir_all(&v1).unwrap();
        std::fs::write(v1.join("memory.limit_in_bytes"), "4294967296\n").unwrap();
        assert_eq!(
            cgroup_limit("4:memory:/job\n1:cpu:/\n", root.path()),
            Some(4 << 30)
        );
    }

    #[test]
    fn room_read() {
        let root = tempfile::tempdir().unwrap();
        let job = root.path().join("slice/job");
        std::fs::create_dir_all(&job).unwrap();
        std::fs::write(job.join("memory.max"), "max\n").unwrap();
        std::fs::write(job.join("memory.current"), "1073741824\n").unwrap();
        let slice = root.path().join("slice");
        std::fs::write(slice.join("memory.max"), "17179869184\n").unwrap();
        std::fs::write(slice.join("memory.current"), "4294967296\n").unwrap();
        // The slice holds 16 GiB and uses 4 GiB; the job has no limit of its own.
        assert_eq!(cgroup_room("0::/slice/job\n", root.path()), Some(12 << 30));
        assert_eq!(cgroup_limit("0::/slice/job\n", root.path()), Some(16 << 30));
        // memory.high of the job, 8 GiB, leaves 7 GiB; the RAM limit stays that of the slice.
        std::fs::write(job.join("memory.high"), "8589934592\n").unwrap();
        assert_eq!(cgroup_room("0::/slice/job\n", root.path()), Some(7 << 30));
        assert_eq!(cgroup_limit("0::/slice/job\n", root.path()), Some(16 << 30));
        // In a container with its own cgroup namespace the process sits in the root.
        std::fs::write(root.path().join("memory.max"), "2147483648\n").unwrap();
        std::fs::write(root.path().join("memory.current"), "1073741824\n").unwrap();
        assert_eq!(cgroup_room("0::/\n", root.path()), Some(1 << 30));
    }

    /// The file pages that a cgroup holds, as the reads of a search leave them, count as room.
    /// This changes only the budget for raising a limit that an entry passed, so such an entry
    /// is raised instead of decided within its limits.
    #[test]
    fn file_pages_free() {
        let (gib, root) = (1u64 << 30, tempfile::tempdir().unwrap());
        let job = root.path().join("job");
        std::fs::create_dir_all(&job).unwrap();
        std::fs::write(job.join("memory.max"), "17179869184\n").unwrap();
        std::fs::write(job.join("memory.current"), "16106127360\n").unwrap();
        // 15 GiB used, 1 GiB of it anonymous; 10 GiB inactive and 4 GiB active file pages.
        let stat = "anon 1073741824\nfile 15032385536\nactive_anon 0\n\
                    inactive_file 10737418240\nactive_file 4294967296\n";
        std::fs::write(job.join("memory.stat"), stat).unwrap();
        assert_eq!(cgroup_room("0::/job\n", root.path()), Some(15 * gib));
        std::fs::remove_file(job.join("memory.stat")).unwrap();
        assert_eq!(cgroup_room("0::/job\n", root.path()), Some(gib));
        // cgroup v1 counts the pages of the cgroups below it under `total_`.
        let v1 = root.path().join("memory/job");
        std::fs::create_dir_all(&v1).unwrap();
        std::fs::write(v1.join("memory.limit_in_bytes"), "4294967296\n").unwrap();
        std::fs::write(v1.join("memory.usage_in_bytes"), "4294967296\n").unwrap();
        let stat = "inactive_file 1\ntotal_inactive_file 1073741824\ntotal_active_file 0\n";
        std::fs::write(v1.join("memory.stat"), stat).unwrap();
        assert_eq!(cgroup_room("4:memory:/job\n", root.path()), Some(gib));
        // Without the file pages one search has no budget to raise a limit; with them, 13.5 GiB.
        assert_eq!(align_budget_of(Some(gib), 0, 0, 1), 0);
        assert_eq!(align_budget_of(Some(15 * gib), 0, 0, 1), 27 * gib / 2);
    }

    /// The contig tables of the shards take nothing from the stage 3 budget: the bytes they hold
    /// are in the memory used now, and a raise empties them, so they count as free room again.
    /// Before any is kept the budget is that of no tables, and with tables kept it is the same.
    #[test]
    fn tables_free_room() {
        let (mib, gib) = (1u64 << 20, 1u64 << 30);
        let directory = tempfile::tempdir().unwrap();
        let entries = vec![vec![random_bases(&mut rng(11), 20_000)]];
        test_shard(directory.path(), &entries);
        let mut storage = ShardStorage::new().unwrap();
        // A joint budget of its own, as the share from the RAM free now can be zero: 64 MiB
        // of it for the tables beside the open packs and decoded blocks.
        storage.set_tables_bytes(256 << 20);
        let path = directory.path().join("shard.jam");
        let shards = storage.open_all(&[path.clone(), path], &CacheArgs::default(), false);
        let shards = shards.unwrap();
        // 4,608 MiB free and one search leave 3,072 MiB, as without the tables: more than the
        // footprint on eight threads, so a limit can still be raised there.
        let empty = align_budget_of(Some(4_608 * mib), storage.ram_budget(), 0, 1);
        assert_eq!(empty, 3_072 * mib);
        assert!(empty > AlignStageConfig::default().footprint(8));
        for shard in &shards {
            shard.packed(0).unwrap();
        }
        let held = storage.tables_usage() as u64;
        assert!(held > 0);
        // The cgroup counts the bytes held as used, and the budget gives them back.
        let root = tempfile::tempdir().unwrap();
        let job = root.path().join("job");
        std::fs::create_dir_all(&job).unwrap();
        std::fs::write(job.join("memory.max"), format!("{}\n", 16 * gib)).unwrap();
        std::fs::write(job.join("memory.current"), format!("{}\n", gib + held)).unwrap();
        let room = cgroup_room("0::/job\n", root.path());
        assert_eq!(room, Some(15 * gib - held));
        let full = align_budget_of(room, storage.ram_budget(), held, 1);
        assert_eq!(full, 15 * gib - SEARCH_BYTES);
        // A whole cache of 256 MiB kept: the room read is 4,352 MiB, but the budget is again
        // 3,072 MiB, above the footprint on eight threads, so a limit can be raised. Without
        // giving the tables back it is 2,816 MiB, below the footprint.
        let cache = 256 * mib;
        let read = Some(4_608 * mib - cache);
        let back = align_budget_of(read, storage.ram_budget(), cache, 1);
        assert_eq!(back, 3_072 * mib);
        assert!(back > AlignStageConfig::default().footprint(8));
        let kept = align_budget_of(read, storage.ram_budget(), 0, 1);
        assert_eq!(kept, 2_816 * mib);
        assert!(kept < AlignStageConfig::default().footprint(8));
    }

    /// The parts of the plan never sum to more than the free RAM, for small and large machines,
    /// stores and searches at once, and the plan leaves the stage 3 budget as it is.
    #[test]
    fn plan_within_free() {
        let gib = 1u64 << 30;
        for free in [gib / 2, 2 * gib, 16 * gib, 64 * gib, 1024 * gib] {
            for storage in [0, gib, 6 * gib] {
                for searches in [1, 4, 16] {
                    let plan = MemoryPlan::of(Some(free), storage, searches);
                    let shares = plan.tables + plan.batch + plan.events + plan.together;
                    let fixed = plan.storage + plan.searches + plan.margin;
                    assert_eq!(plan.fixed(), fixed);
                    // Fixed demands above the free RAM leave no shares; else all parts fit.
                    if fixed <= free {
                        assert!(fixed + shares <= free, "{plan:?}")
                    } else {
                        assert_eq!(shares, 0, "{plan:?}")
                    }
                    assert!(plan.together >= plan.batch && plan.batch >= plan.tables);
                    let budget = align_budget_of(Some(free), storage, 0, searches);
                    let left = free.saturating_sub(storage);
                    let baseline = left.saturating_sub(SEARCH_BYTES * searches as u64);
                    assert_eq!(budget, baseline / searches as u64);
                }
            }
        }
        // 512 MiB free and one search: 1,600 MiB of fixed demands, so no shares.
        let small = MemoryPlan::of(Some(gib / 2), 0, 1);
        assert_eq!(small.fixed(), (1_600u64) << 20);
        assert_eq!(
            (small.tables, small.batch, small.events, small.together),
            (0, 0, 0, 0)
        );
        // An extreme search count without a known free RAM saturates instead of overflowing.
        assert_eq!(MemoryPlan::of(None, 0, usize::MAX).free, u64::MAX);
        // 16 GiB free, a local shard and one search: 2 GiB margin and 12.5 GiB to share.
        let plan = MemoryPlan::of(Some(16 * gib), 0, 1);
        assert_eq!(
            (plan.margin, plan.tables, plan.batch, plan.events),
            (2 * gib, 25 * gib / 16, 25 * gib / 8, 25 * gib / 16)
        );
        assert_eq!(plan.together, 25 * gib / 4);
        assert!(
            plan.line().contains("1.6 GiB contig tables"),
            "{}",
            plan.line()
        );
        // Without a known free RAM the fixed stage 3 budget stands for it.
        let unknown = MemoryPlan::of(None, 0, 1);
        assert_eq!(
            unknown.free,
            AlignStageConfig::default().memory_budget + SEARCH_BYTES
        );
    }

    /// The plan holds back for a raise the decoded blocks and open packs of its joint budget,
    /// which a pause leaves resident, and a plan without a table share holds no floor.
    #[test]
    fn held_within_tables() {
        let (mib, gib) = (1u64 << 20, 1u64 << 30);
        // 16 GiB free: 1,600 MiB of tables, capped at 256 MiB for decoded blocks and a third for packs.
        let plan = MemoryPlan::of(Some(16 * gib), 0, 1);
        assert_eq!(plan.tables, 1_600 * mib);
        assert_eq!(plan.held(0), 256 * mib + 1_600 * mib / 3);
        for pages in [0, 64 * mib, plan.tables - 1, plan.tables, 2 * plan.tables] {
            assert!(plan.held(pages) <= plan.joint(pages), "{pages}");
        }
        assert_eq!((plan.joint(plan.tables), plan.held(plan.tables)), (0, 0));
        let small = MemoryPlan::of(Some(gib / 2), 0, 1);
        assert_eq!((small.tables, small.held(0)), (0, 0));
        // The stage 3 budget of a run leaves the held bytes out once.
        let whole = align_budget_of(Some(16 * gib), 0, 0, 1);
        let held = plan.held(0);
        assert_eq!(align_budget_of(Some(16 * gib), held, 0, 1), whole - held);
    }

    #[test]
    fn align_budget_by_room() {
        let gib = 1u64 << 30;
        // 32 GiB free, 8 GiB for the cache: one search leaves 22.5 GiB, two 10.5 GiB each.
        assert_eq!(align_budget_of(Some(32 * gib), 8 * gib, 0, 1), 45 * gib / 2);
        assert_eq!(align_budget_of(Some(32 * gib), 8 * gib, 0, 2), 21 * gib / 2);
        assert_eq!(align_budget_of(Some(gib), 8 * gib, 0, 1), 0);
        let default = AlignStageConfig::default().memory_budget;
        assert_eq!(align_budget_of(None, 0, 0, 1), default);
    }
}
