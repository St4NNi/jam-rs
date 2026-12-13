//! Counts of the storage work of the whole process, so a search can report what each of its
//! parts asked of S3, the block cache and the pins.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use serde::{Deserialize, Serialize};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, LazyLock};

pub(super) static GETS: LazyLock<Arc<GetCounts>> = LazyLock::new(Arc::default);
static CACHE_HITS: AtomicU64 = AtomicU64::new(0);
static CACHE_MISSES: AtomicU64 = AtomicU64::new(0);
static PINNED_READS: AtomicU64 = AtomicU64::new(0);

#[derive(Default)]
pub(super) struct GetCounts {
    attempts: AtomicU64,
    retries: AtomicU64,
    bytes: AtomicU64,
    sizes: [AtomicU64; 3],
    active: AtomicU64,
    peak: AtomicU64,
}

/// Storage work of the process: all threads, hinted fetches included.
#[derive(Clone, Copy, Debug, Default, Deserialize, PartialEq, Eq, Serialize)]
pub struct StorageCounts {
    /// GET attempts sent to S3: retries and failed attempts included.
    pub s3_requests: u64,
    /// Bytes of the successful GET answers; what failed attempts received is not known.
    pub s3_bytes: u64,
    /// Blocks that reads found in the block cache.
    pub cache_hits: u64,
    /// Blocks that reads did not find in the block cache and fetched or waited for.
    pub cache_misses: u64,
    /// Reads served from pinned ranges.
    pub pinned_reads: u64,
    /// Successful GETs of fewer than 64 KiB.
    pub s3_requests_below_64_kib: u64,
    /// Successful GETs of 64 KiB to less than 1 MiB.
    pub s3_requests_below_1_mib: u64,
    /// Successful GETs of 1 MiB or more.
    pub s3_requests_from_1_mib: u64,
    /// The most GETs in flight at once in the process so far, not only in this part.
    pub s3_most_in_flight: u64,
}

impl StorageCounts {
    /// The counts so far.
    pub fn now() -> Self {
        Self::snapshot(&GETS)
    }

    pub(crate) fn process_line() -> String {
        Self::now().line(GETS.retries())
    }

    fn line(&self, retries: u64) -> String {
        let succeeded = self.s3_requests_below_64_kib
            + self.s3_requests_below_1_mib
            + self.s3_requests_from_1_mib;
        format!(
            "jam: storage s3_requests={} s3_succeeded={succeeded} s3_retried={retries} \
             s3_bytes={} max_in_flight={} cache_hits={} cache_misses={} pinned_reads={}",
            self.s3_requests,
            self.s3_bytes,
            self.s3_most_in_flight,
            self.cache_hits,
            self.cache_misses,
            self.pinned_reads,
        )
    }

    pub(super) fn snapshot(gets: &GetCounts) -> Self {
        let load = |count: &AtomicU64| count.load(Ordering::Relaxed);
        Self {
            s3_requests: load(&gets.attempts),
            s3_bytes: load(&gets.bytes),
            cache_hits: load(&CACHE_HITS),
            cache_misses: load(&CACHE_MISSES),
            pinned_reads: load(&PINNED_READS),
            s3_requests_below_64_kib: load(&gets.sizes[0]),
            s3_requests_below_1_mib: load(&gets.sizes[1]),
            s3_requests_from_1_mib: load(&gets.sizes[2]),
            s3_most_in_flight: load(&gets.peak),
        }
    }

    /// The counts since `earlier`.
    pub fn since(&self, earlier: &Self) -> Self {
        Self {
            s3_requests: self.s3_requests.saturating_sub(earlier.s3_requests),
            s3_bytes: self.s3_bytes.saturating_sub(earlier.s3_bytes),
            cache_hits: self.cache_hits.saturating_sub(earlier.cache_hits),
            cache_misses: self.cache_misses.saturating_sub(earlier.cache_misses),
            pinned_reads: self.pinned_reads.saturating_sub(earlier.pinned_reads),
            s3_requests_below_64_kib: (self.s3_requests_below_64_kib)
                .saturating_sub(earlier.s3_requests_below_64_kib),
            s3_requests_below_1_mib: (self.s3_requests_below_1_mib)
                .saturating_sub(earlier.s3_requests_below_1_mib),
            s3_requests_from_1_mib: (self.s3_requests_from_1_mib)
                .saturating_sub(earlier.s3_requests_from_1_mib),
            s3_most_in_flight: self.s3_most_in_flight,
        }
    }

    /// The share `part` (0 to 1) of these counts, rounded; the most in flight stays.
    pub fn share(&self, part: f64) -> Self {
        let count = |value: u64| (value as f64 * part).round() as u64;
        Self {
            s3_requests: count(self.s3_requests),
            s3_bytes: count(self.s3_bytes),
            cache_hits: count(self.cache_hits),
            cache_misses: count(self.cache_misses),
            pinned_reads: count(self.pinned_reads),
            s3_requests_below_64_kib: count(self.s3_requests_below_64_kib),
            s3_requests_below_1_mib: count(self.s3_requests_below_1_mib),
            s3_requests_from_1_mib: count(self.s3_requests_from_1_mib),
            s3_most_in_flight: self.s3_most_in_flight,
        }
    }

    /// These counts and `other` together; the most in flight is the larger.
    pub fn plus(&self, other: &Self) -> Self {
        Self {
            s3_requests: self.s3_requests + other.s3_requests,
            s3_bytes: self.s3_bytes + other.s3_bytes,
            cache_hits: self.cache_hits + other.cache_hits,
            cache_misses: self.cache_misses + other.cache_misses,
            pinned_reads: self.pinned_reads + other.pinned_reads,
            s3_requests_below_64_kib: self.s3_requests_below_64_kib
                + other.s3_requests_below_64_kib,
            s3_requests_below_1_mib: self.s3_requests_below_1_mib + other.s3_requests_below_1_mib,
            s3_requests_from_1_mib: self.s3_requests_from_1_mib + other.s3_requests_from_1_mib,
            s3_most_in_flight: self.s3_most_in_flight.max(other.s3_most_in_flight),
        }
    }
}

impl GetCounts {
    pub(super) fn start(self: &Arc<Self>, retry: bool) -> InFlight {
        self.attempts.fetch_add(1, Ordering::Relaxed);
        if retry {
            self.retries.fetch_add(1, Ordering::Relaxed);
        }
        let now = self.active.fetch_add(1, Ordering::Relaxed) + 1;
        self.peak.fetch_max(now, Ordering::Relaxed);
        InFlight(Arc::clone(self))
    }

    pub(super) fn retries(&self) -> u64 {
        self.retries.load(Ordering::Relaxed)
    }
}

pub(super) struct InFlight(Arc<GetCounts>);

impl InFlight {
    pub(super) fn complete(self, bytes: u64) {
        self.0.bytes.fetch_add(bytes, Ordering::Relaxed);
        let size = match bytes {
            0..65_536 => 0,
            65_536..1_048_576 => 1,
            _ => 2,
        };
        self.0.sizes[size].fetch_add(1, Ordering::Relaxed);
    }
}

impl Drop for InFlight {
    fn drop(&mut self) {
        self.0.active.fetch_sub(1, Ordering::Relaxed);
    }
}

/// Counts the blocks of one read: found in the cache, and not found.
pub(crate) fn count_blocks(hits: u64, misses: u64) {
    CACHE_HITS.fetch_add(hits, Ordering::Relaxed);
    CACHE_MISSES.fetch_add(misses, Ordering::Relaxed);
}

/// Counts one read served from a pinned range.
pub(crate) fn count_pinned() {
    PINNED_READS.fetch_add(1, Ordering::Relaxed);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn process_totals() {
        let counts = StorageCounts {
            s3_requests: 7,
            s3_requests_below_64_kib: 1,
            s3_requests_below_1_mib: 2,
            s3_requests_from_1_mib: 1,
            s3_bytes: 1234567,
            s3_most_in_flight: 2,
            cache_hits: 8,
            cache_misses: 3,
            pinned_reads: 6,
        };
        assert_eq!(
            counts.line(2),
            "jam: storage s3_requests=7 s3_succeeded=4 s3_retried=2 s3_bytes=1234567 \
             max_in_flight=2 cache_hits=8 cache_misses=3 pinned_reads=6"
        );
    }

    #[test]
    fn counts_grow_since() {
        let before = StorageCounts::now();
        GETS.start(false).complete(100);
        let flight = GETS.start(false);
        count_blocks(2, 1);
        count_pinned();
        let after = StorageCounts::now().since(&before);
        // Other tests of this process may count at the same time.
        assert!(after.s3_requests >= 1 && after.s3_bytes >= 100);
        assert!(after.cache_hits >= 2 && after.cache_misses >= 1 && after.pinned_reads >= 1);
        assert!(after.s3_requests_below_64_kib >= 1 && after.s3_most_in_flight >= 1);
        drop(flight);
        let both = after.plus(&after);
        assert_eq!(
            both.s3_requests_below_64_kib,
            2 * after.s3_requests_below_64_kib
        );
        assert_eq!(after.share(1.0), after);
        // The most in flight is of the whole process.
        let none = StorageCounts {
            s3_most_in_flight: before.s3_most_in_flight,
            ..StorageCounts::default()
        };
        assert_eq!(before.since(&StorageCounts::now()), none);
    }
}
