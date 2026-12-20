//! The query k-mers of one search, grouped by seed key, so each distinct k-mer is looked up once.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::driver::HeldBits;
use super::error::SearchError;
use super::seed_mismatches::LookupPlan;
use super::sketch_stage::{CHUNK_SEEDS, held_seed, held_within};
use crate::index::{
    BloomBlock, SeedFile, StoredSeed, bloom_bits, bloom_block, bloom_mix, tagged_key, test_block,
};
#[cfg(test)]
use crate::seeds::KeyWidths;
use crate::seeds::{QueryWindow, Seeder, find_non_acgt, kmers};
use rayon::prelude::*;
use std::borrow::Cow;
use std::convert::Infallible;
use std::ops::Range;

/// One distinct query k-mer and where it occurs on the query.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct DistinctKmer {
    /// The seed key of the canonical k-mer, as the index stores it.
    pub hash: u64,
    /// Its starts on the query, as a range into `QueryKmers::positions`.
    positions: Range<u32>,
}

/// Lookups made, counting repeats, and those of them whose key lies in the main tier.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub struct MadeLookups {
    /// Total lookups made, counting repeats.
    pub all: u64,
    /// Lookups whose seed key lies in the main tier.
    pub main: u64,
}

impl MadeLookups {
    /// The lookups of these seed keys of the key widths `widths`.
    #[cfg(test)]
    pub fn of(keys: impl Iterator<Item = u64>, widths: KeyWidths) -> Self {
        let mut made = Self::default();
        keys.for_each(|key| made.count(widths.is_overflow(key)));
        made
    }

    #[cfg(test)]
    fn count(&mut self, overflow: bool) {
        self.all += 1;
        self.main += u64::from(!overflow);
    }

    fn add(&mut self, other: Self) {
        self.all += other.all;
        self.main += other.main;
    }
}

/// Inline filter applied as lookups are generated inside each chunk.
#[derive(Clone, Copy)]
pub(super) enum LookupFilter<'a> {
    /// Keep every generated lookup.
    None,
    /// Drop overflow lookups rejected by the shard's overflow Bloom filter.
    Overflow(&'a SeedFile),
    /// Drop overflow lookups rejected by the overflow filters of all these shards.
    AnyOverflow(&'a [&'a SeedFile]),
    /// Keep only lookups whose seed key sets a bit in the batch `HeldBits` table.
    Held(&'a HeldBits),
}

impl LookupFilter<'_> {
    pub(super) fn keeps_all(self) -> bool {
        matches!(self, Self::None)
    }

    fn prepare_pairs(self, plan: &LookupPlan, exact: u64) {
        let windows = match plan.full {
            0 => return,
            1 => plan.sampled.min(exact),
            _ => exact,
        };
        match self {
            Self::None | Self::Held(_) => {}
            Self::Overflow(file) => file.prepare_pairs(windows),
            Self::AnyOverflow(files) => {
                for file in files {
                    file.prepare_pairs(windows);
                }
            }
        }
    }

    fn rejects_window(self, window: &QueryWindow, mode: usize) -> bool {
        match self {
            Self::None | Self::Held(_) => false,
            Self::Overflow(file) => file.rejects_window(window, mode),
            Self::AnyOverflow(files) => files.iter().all(|file| file.rejects_window(window, mode)),
        }
    }
}

/// The query k-mers of one query. On a circular query the k-mers over the end are included, so
/// every start from 0 to the query length minus 1 can hold a k-mer.
#[derive(Clone, Debug)]
pub struct QueryKmers {
    length: u64,
    /// The expected share of k-mers that are seeds.
    density: f64,
    kmers: u64,
    lookups: MadeLookups,
    distinct: Vec<DistinctKmer>,
    positions: Vec<u32>,
}

impl QueryKmers {
    /// Hashes every k-mer of `query` with the seed scheme of the shard. The query must have at
    /// least k bases and fewer than 2^32.
    pub fn new(seeder: &Seeder, query: &[u8], circular: bool) -> Self {
        Self::planned(seeder, query, circular, &LookupPlan::full(0))
    }

    /// Screening only needs sorted distinct indices. Coverage is decided on the entry.
    #[cfg(test)]
    pub(crate) fn surveyed(length: usize, hashes: impl Iterator<Item = u64>) -> Self {
        let mut keys: Vec<_> = hashes.collect();
        keys.sort_unstable();
        keys.dedup();
        Self::surveyed_sorted(length, keys)
    }

    /// As [`Self::surveyed`], when `keys` are already strictly ascending and deduplicated.
    pub(crate) fn surveyed_sorted(length: usize, keys: Vec<u64>) -> Self {
        Self {
            length: length as u64,
            density: 0.0,
            kmers: 0,
            lookups: MadeLookups::default(),
            distinct: keys
                .into_iter()
                .map(|hash| DistinctKmer {
                    hash,
                    positions: 0..0,
                })
                .collect(),
            positions: Vec::new(),
        }
    }

    /// Keep all positions of survey hits, counting every valid start for containment.
    #[cfg(test)]
    pub(crate) fn matched_kmers(
        seeder: &Seeder,
        query: &[u8],
        hashes: &crate::FastSet<u64>,
    ) -> Self {
        let (bases, exact) = scanned(seeder, query, false);
        let widths = seeder.widths();
        let mut made = MadeLookups::default();
        let mut kept = Vec::new();
        seeder.query_kmers(&bases, |kmer| {
            made.count(widths.is_overflow(kmer.hash));
            if hashes.contains(&kmer.hash) {
                kept.push((kmer.hash, kmer.position as u32));
            }
        });
        Self::from_kept(seeder, query.len(), exact, made, kept)
    }

    /// As `new`, adding every k-mer one substitution away from a query k-mer at its start, so
    /// seeds with one mismatch are found too.
    pub fn with_neighbours(seeder: &Seeder, query: &[u8], circular: bool) -> Self {
        Self::planned(seeder, query, circular, &LookupPlan::full(1))
    }

    /// As `with_neighbours`, adding every k-mer two substitutions away too.
    #[cfg(test)]
    pub fn with_two_neighbours(seeder: &Seeder, query: &[u8], circular: bool) -> Self {
        Self::planned(seeder, query, circular, &LookupPlan::full(2))
    }

    /// As `with_two_neighbours`, adding every k-mer one indel and at most one substitution away.
    #[cfg(test)]
    pub fn with_indel_neighbours(seeder: &Seeder, query: &[u8], circular: bool) -> Self {
        Self::planned(seeder, query, circular, &LookupPlan::full(3))
    }

    /// Hashes every k-mer of `query` with the lookups of `plan`: those of its full level at every
    /// query position, and those of the next level at its sampled positions.
    pub fn planned(seeder: &Seeder, query: &[u8], circular: bool, plan: &LookupPlan) -> Self {
        let keep = |_: &mut Vec<(u64, u32)>| Ok::<(), Infallible>(());
        let kept = Self::filtered_with(seeder, query, circular, (plan, LookupFilter::None), keep);
        match kept {
            Ok(kmers) => kmers,
            Err(never) => match never {},
        }
    }

    /// As `planned`, making lookups in parallel position batches passed to `keep`, so only kept
    /// lookups stay in memory. With an `index`, lookups rejected by its overflow filter are
    /// dropped as they are made before `keep` runs.
    #[cfg(test)]
    pub fn filtered<E>(
        seeder: &Seeder,
        query: &[u8],
        circular: bool,
        (plan, index): (&LookupPlan, Option<&SeedFile>),
        keep: impl FnMut(&mut Vec<(u64, u32)>) -> Result<(), E>,
    ) -> Result<Self, E> {
        let filter = index.map_or(LookupFilter::None, LookupFilter::Overflow);
        Self::filtered_with(seeder, query, circular, (plan, filter), keep)
    }

    /// As `filtered`, applying `filter` inline as lookups are generated.
    pub(super) fn filtered_with<E>(
        seeder: &Seeder,
        query: &[u8],
        circular: bool,
        (plan, filter): (&LookupPlan, LookupFilter<'_>),
        mut keep: impl FnMut(&mut Vec<(u64, u32)>) -> Result<(), E>,
    ) -> Result<Self, E> {
        let (scanned, exact) = scanned(seeder, query, circular);
        filter.prepare_pairs(plan, exact);
        let per_position = lookups_per_position(seeder.scheme().k)[plan.level()];
        let batch = (BATCH_LOOKUPS / per_position).max(1) as usize;
        let (mut kmers, mut lookups) = (Vec::new(), MadeLookups::default());
        for first in (0..query.len()).step_by(batch) {
            let end = (first + batch).min(query.len());
            let (count, mut made) = make(seeder, &scanned, (plan, filter), first..end);
            lookups.add(count);
            keep(&mut made)?;
            if first == 0 && end == query.len() {
                if made.is_sorted() {
                    return Ok(Self::from_kept_sorted(seeder, end, exact, lookups, made));
                }
                return Ok(Self::from_kept(seeder, end, exact, lookups, made));
            }
            kmers.append(&mut made);
        }
        Ok(Self::from_kept(seeder, query.len(), exact, lookups, kmers))
    }

    /// All lookups that `plan` makes on `query` with their query starts, as `filtered` makes
    /// them, the number of query k-mers, and the most bytes held while they were made, which
    /// `lookups_bytes` bounds. They go into one buffer of the bound of the plan; the chunks are
    /// made in waves of one per thread, and each wave is moved into the buffer before the next.
    #[cfg(test)]
    pub fn all_lookups(
        seeder: &Seeder,
        query: &[u8],
        circular: bool,
        plan: &LookupPlan,
    ) -> (Vec<(u64, u32)>, u64, u64) {
        let (all, exact, _, peak) =
            Self::all_lookups_filtered(seeder, query, circular, (plan, LookupFilter::None));
        (all, exact, peak)
    }

    /// As `all_lookups`, keeping the lookups that `filter` allows, with the counts of all lookups
    /// made, kept or not, before the most bytes held. A filtered buffer starts empty and grows by
    /// the kept lookups only, to the bound of the plan at most.
    #[cfg(test)]
    pub(super) fn all_lookups_filtered(
        seeder: &Seeder,
        query: &[u8],
        circular: bool,
        (plan, filter): (&LookupPlan, LookupFilter<'_>),
    ) -> (Vec<(u64, u32)>, u64, MadeLookups, u64) {
        let wave = lookup_waves(seeder, query, circular, (plan, filter), u64::MAX).unwrap();
        (wave.kept, wave.exact, wave.made, wave.peak)
    }

    /// Count all lookups and return the distinct allowed keys in ascending order.
    pub fn made_keys(
        seeder: &Seeder,
        query: &[u8],
        circular: bool,
        plan: (&LookupPlan, Option<&SeedFile>),
    ) -> (u64, Vec<u64>) {
        let mut keys = Vec::new();
        let count = Self::append_keys(seeder, query, circular, plan, &mut keys, u64::MAX)
            .expect("unlimited key count");
        crate::radix::sort_u64(&mut keys);
        keys.dedup();
        (count, keys)
    }

    /// The batch sorts and deduplicates all queries together.
    pub(super) fn append_keys(
        seeder: &Seeder,
        query: &[u8],
        circular: bool,
        (plan, index): (&LookupPlan, Option<&SeedFile>),
        keys: &mut Vec<u64>,
        limit: u64,
    ) -> Option<u64> {
        let (scanned, exact) = scanned(seeder, query, circular);
        let chunk = chunk_positions(seeder, plan);
        let filter = index.map_or(LookupFilter::None, LookupFilter::Overflow);
        filter.prepare_pairs(plan, exact);
        let workers = rayon::current_num_threads();
        let mut count = 0;
        let limit = usize::try_from(limit).unwrap_or(usize::MAX);
        for first in (0..query.len()).step_by(chunk * workers) {
            let pieces: Vec<LookupSink<u64>> =
                (0..(query.len() - first).div_ceil(chunk).min(workers))
                    .into_par_iter()
                    .map(|index| {
                        let start = first + index * chunk;
                        let positions = start..(start + chunk).min(query.len());
                        chunk_lookups(seeder, &scanned, (plan, filter), positions)
                    })
                    .collect();
            let needed = pieces
                .iter()
                .try_fold(keys.len(), |n, piece| n.checked_add(piece.kept.len()))?;
            if needed > limit {
                return None;
            }
            if needed > keys.capacity() {
                let target = keys.capacity().saturating_mul(2).max(needed).min(limit);
                keys.reserve_exact(target - keys.len());
            }
            for piece in pieces {
                count += piece.made.all;
                keys.extend(piece.kept);
            }
        }
        Some(count)
    }

    /// The table of a query of `length` bases with `exact` query k-mers, from the `lookups`
    /// made and those of them that were `kept`.
    pub fn from_kept(
        seeder: &Seeder,
        length: usize,
        exact: u64,
        lookups: MadeLookups,
        mut kmers: Vec<(u64, u32)>,
    ) -> Self {
        crate::radix::sort_pairs(&mut kmers);
        Self::from_kept_sorted(seeder, length, exact, lookups, kmers)
    }

    /// A shard's subsequence of shared lookups is already sorted by key and position.
    pub(super) fn from_kept_sorted(
        seeder: &Seeder,
        length: usize,
        exact: u64,
        lookups: MadeLookups,
        kmers: Vec<(u64, u32)>,
    ) -> Self {
        debug_assert!(kmers.is_sorted());
        let mut distinct: Vec<DistinctKmer> = Vec::new();
        for (index, &(hash, _)) in kmers.iter().enumerate() {
            match distinct.last_mut() {
                Some(last) if last.hash == hash => last.positions.end += 1,
                _ => distinct.push(DistinctKmer {
                    hash,
                    positions: index as u32..index as u32 + 1,
                }),
            }
        }
        Self {
            length: length as u64,
            density: seeder.density(),
            kmers: exact,
            lookups,
            distinct,
            positions: kmers.into_iter().map(|(_, position)| position).collect(),
        }
    }

    /// The lookups made, counting repeats: query k-mers, their neighbours and indel variants.
    pub fn lookups(&self) -> u64 {
        self.lookups.all
    }

    /// The lookups made whose hash lies in the main tier, counting repeats.
    pub fn main_lookups(&self) -> u64 {
        self.lookups.main
    }

    /// Bases of the query.
    pub fn length(&self) -> u64 {
        self.length
    }

    /// The number of query k-mers, counting repeats.
    pub fn kmers(&self) -> u64 {
        self.kmers
    }

    /// The distinct query k-mers, by ascending hash.
    pub fn distinct(&self) -> &[DistinctKmer] {
        &self.distinct
    }

    /// The query starts of the distinct k-mer `seed`, ascending.
    pub fn positions(&self, seed: u32) -> &[u32] {
        let range = &self.distinct[seed as usize].positions;
        &self.positions[range.start as usize..range.end as usize]
    }

    /// The containment estimate: the share of the query held by the entry, as the query starts
    /// with a seed hit over the seed hits of a full exact match (query k-mers times the seed
    /// density), at most 1. Mutations remove seed hits, so they lower it.
    pub fn containment_estimate(&self, hit_positions: u64) -> f64 {
        let expected = self.kmers as f64 * self.density;
        if expected <= 0.0 {
            return 0.0;
        }
        (hit_positions as f64 / expected).min(1.0)
    }

    /// The query starts of all the given distinct k-mers, ascending. A start that several
    /// k-mers share (a k-mer and its one-substitution neighbours) is listed once.
    pub fn sorted_positions(&self, seeds: &[u32]) -> Vec<u32> {
        let mut positions: Vec<u32> = seeds
            .iter()
            .flat_map(|&seed| self.positions(seed))
            .copied()
            .collect();
        positions.sort_unstable();
        positions.dedup();
        positions
    }
}

/// The most lookups that one batch of `QueryKmers::filtered` makes, 256 MiB. A batch reads the
/// sketch buckets of its keys once, and a query with many lookups touches most buckets, so a
/// batch should be large.
const BATCH_LOOKUPS: u64 = 1 << 24;

/// The most lookups that one chunk of a batch makes, 4 MiB.
const CHUNK_LOOKUPS: u64 = 1 << 18;

/// The most query positions in one chunk, so exact lookups still spread over the threads.
const CHUNK_POSITIONS: u64 = 4_096;

/// The lookups per query position with k-mers of `k` bases, by the highest level of a plan: 1,
/// then 3 k with one substitution, 9 k (k - 1) / 2 with two, and 5 k - 9 indel variants with
/// their 3 k substitutions each. At k 25: 1, 76, 2,776, and 2,776 plus 116 times 76.
fn lookups_per_position(k: u8) -> [u64; 4] {
    let k = u64::from(k);
    let one = 1 + 3 * k;
    let two = one + 9 * k * k.saturating_sub(1) / 2;
    [1, one, two, two + (5 * k).saturating_sub(9) * one]
}

/// The most lookups that `plan` makes on a query of `length` bases with k-mers of `k` bases:
/// those of the full level at every position, and those of the higher level at the sampled
/// positions, at most one more per stratum than planned.
pub fn lookup_bound(plan: &LookupPlan, length: u64, k: u8) -> u64 {
    let per_position = lookups_per_position(k);
    let full = per_position[if plan.full == 2 && plan.indels {
        3
    } else {
        plan.full
    }];
    let sampled = match plan.sampled {
        0 => 0,
        // Each stratum of 32 positions takes its share of `sampled` over `starts`, plus one.
        sampled => {
            let strata = length.div_ceil(32);
            let share = (sampled.saturating_mul(strata * 32)).div_ceil(plan.starts.max(1));
            (share + strata).min(length)
        }
    };
    let extra = per_position[plan.level()] - full;
    length
        .saturating_mul(full)
        .saturating_add(sampled.saturating_mul(extra))
}

/// The query with the first k bases appended when it is circular, so the last start has the k + 1
/// bases of its deletion lookups, and its query k-mers.
fn scanned<'a>(seeder: &Seeder, query: &'a [u8], circular: bool) -> (Cow<'a, [u8]>, u64) {
    let k = usize::from(seeder.scheme().k);
    let scanned = if circular {
        Cow::Owned([query, &query[..k.min(query.len())]].concat())
    } else {
        Cow::Borrowed(query)
    };
    let (mut exact, mut start) = (0, 0);
    while start < query.len() {
        let run = find_non_acgt(&scanned[start..]);
        exact += run.saturating_sub(k - 1).min(query.len() - start) as u64;
        start += run + 1;
    }
    (scanned, exact)
}

#[derive(Clone, Debug, Default)]
pub(super) struct SharedBatch {
    pub kept: Vec<(u64, u32)>,
    pub exact: u64,
    pub made: MadeLookups,
    #[cfg(test)]
    peak: u64,
}

pub(super) struct BatchLookups {
    pub color_room: u64,
    pub held: Vec<(u64, StoredSeed)>,
    pub queries: Vec<Option<SharedBatch>>,
    #[cfg(test)]
    retained: bool,
    #[cfg(test)]
    unique: u64,
}

type Occurrence = (u32, u32);
type WindowEntry = ((u8, u64, u8), Occurrence);

/// Fixed headers plus each query's result vectors, counts, mutex and prepared handles.
pub(super) fn batch_metadata(queries: usize) -> u64 {
    (queries as u64).saturating_mul(256).saturating_add(4096)
}

struct Windows<'a> {
    queries: &'a [(&'a [u8], bool)],
    seeder: &'a Seeder,
    files: &'a [&'a SeedFile],
    blocks: &'a [&'a [BloomBlock]],
    #[cfg(target_arch = "x86_64")]
    use_avx2: bool,
    offsets: Vec<(u32, u8)>,
    occurrences: Vec<Occurrence>,
    wave: usize,
}

/// Bases per parallel scan slice so both many-query and single-huge-query batches scale.
const SCAN_CHUNK: usize = 65_536;

/// Entries per parallel chunk when finding deduplicated window boundaries.
const GROUP_CHUNK: usize = 65_536;

/// Compact 16-bit-per-key pre-filter over held batch keys for sparse Pass 2 prefetching.
struct KeyBits {
    words: Vec<u64>,
    shift: u32,
}

impl KeyBits {
    fn new(batches: &[BatchLookups]) -> Self {
        let count: u64 = batches.iter().map(|b| b.held.len() as u64).sum();
        let slots = count.saturating_mul(16).next_power_of_two();
        let bits = slots.trailing_zeros().clamp(6, 64);
        let shift = 64 - bits;
        let mut words = vec![0u64; 1 << (bits - 6)];
        for batch in batches {
            for &(key, _) in &batch.held {
                let slot = held_slot(key, shift);
                words[(slot / 64) as usize] |= 1 << (slot % 64);
            }
        }
        Self { words, shift }
    }

    #[inline(always)]
    fn prefetch(&self, key: u64) -> (&u64, u64) {
        let slot = held_slot(key, self.shift);
        let word = &self.words[(slot / 64) as usize];
        #[cfg(target_arch = "x86_64")]
        {
            use std::arch::x86_64::{_MM_HINT_T0, _mm_prefetch};
            // SAFETY: SSE is available on x86_64 and `word` stays live during ring probing.
            unsafe { _mm_prefetch::<_MM_HINT_T0>(std::ptr::from_ref(word).cast()) };
        }
        (word, 1u64 << (slot % 64))
    }
}

/// Extracts `(WindowEntry)` items and exact k-mer count for one slice of a query.
fn extract_slice(
    seeder: &Seeder,
    id: u32,
    query: &[u8],
    circular: bool,
    plan: &LookupPlan,
    range: Range<usize>,
) -> (u64, Vec<WindowEntry>) {
    let k = usize::from(seeder.scheme().k);
    if plan.indels {
        debug_assert_eq!(range, 0..query.len());
        let (bases, exact) = scanned(seeder, query, circular);
        let mut out = Vec::with_capacity(query.len());
        for (position, sampled) in plan.are_sampled(0..query.len() as u64).enumerate() {
            let level = plan.full + usize::from(sampled);
            let mode = if level >= 2 { 3 } else { level.min(2) as u8 };
            if let Some((word, ends)) = seeder.window_key(&bases[position..], mode) {
                out.push(((mode, word, ends), (id, position as u32)));
            }
        }
        return (exact, out);
    }
    let start = range.start;
    let len = range.len();
    let wrapped;
    let slice: &[u8] = if circular && range.end + k - 1 > query.len() {
        let suffix = &query[..k.min(query.len())];
        let mut buf = Vec::with_capacity(query.len() - start + suffix.len());
        buf.extend_from_slice(&query[start..]);
        buf.extend_from_slice(suffix);
        let need = (len + k - 1).min(buf.len());
        buf.truncate(need);
        wrapped = buf;
        &wrapped
    } else {
        &query[start..(range.end + k - 1).min(query.len())]
    };
    let mut out = Vec::with_capacity(len);
    let mut exact = 0u64;
    if plan.sampled == 0 {
        let mode = plan.full.min(2) as u8;
        kmers(slice, k as u8, |code| {
            if code.position < len {
                exact += 1;
                out.push((
                    (mode, code.canonical(), 0),
                    (id, (start + code.position) as u32),
                ));
            }
        });
    } else {
        let mut known = (u64::MAX, 0u32);
        kmers(slice, k as u8, |code| {
            if code.position < len {
                exact += 1;
                let pos = (start + code.position) as u64;
                let stratum = pos / 32;
                if known.0 != stratum {
                    known = (stratum, plan.sampled_in(stratum));
                }
                let sampled = (known.1 >> (pos % 32)) & 1 == 1;
                let mode = (plan.full + usize::from(sampled)).min(2) as u8;
                out.push(((mode, code.canonical(), 0), (id, pos as u32)));
            }
        });
    }
    (exact, out)
}

/// Sort occurrences once, after sampling. A window's first occurrence supplies the bases
/// for both passes, including any circular suffix.
pub(super) fn batch_lookups(
    seeder: &Seeder,
    files: &[&SeedFile],
    queries: &[(&[u8], bool)],
    plan: impl Fn(&[u8], bool) -> Option<LookupPlan>,
    bytes: u64,
) -> Result<Option<Vec<BatchLookups>>, SearchError> {
    let positions = queries
        .iter()
        .map(|(query, _)| query.len() as u64)
        .sum::<u64>();
    let metadata = batch_metadata(queries.len()).saturating_mul(files.len() as u64);
    let index = size_of::<WindowEntry>() + size_of::<Occurrence>() + size_of::<(u32, u8)>();
    let fixed = metadata.saturating_add(positions.saturating_mul(index as u64));
    if queries.len() > u32::MAX as usize || positions > u64::from(u32::MAX) || fixed >= bytes {
        return Ok(None);
    }
    let plans: Vec<Option<LookupPlan>> = queries
        .iter()
        .map(|&(query, circular)| plan(query, circular))
        .collect();
    let mut results: Vec<Option<SharedBatch>> = plans
        .iter()
        .map(|plan| plan.map(|_| SharedBatch::default()))
        .collect();
    let mut tasks = Vec::with_capacity(queries.len());
    for (id, (&(query, circular), plan)) in queries.iter().zip(&plans).enumerate() {
        let Some(plan) = *plan else {
            continue;
        };
        if plan.indels || query.len() <= SCAN_CHUNK {
            tasks.push((id as u32, query, circular, plan, 0..query.len()));
        } else {
            for start in (0..query.len()).step_by(SCAN_CHUNK) {
                let end = (start + SCAN_CHUNK).min(query.len());
                tasks.push((id as u32, query, circular, plan, start..end));
            }
        }
    }
    let extracted: Vec<(u32, u64, Vec<WindowEntry>)> = tasks
        .into_par_iter()
        .map(|(id, query, circular, plan, range)| {
            let (exact, entries) = extract_slice(seeder, id, query, circular, &plan, range);
            (id, exact, entries)
        })
        .collect();
    let total_entries: usize = extracted.iter().map(|(_, _, entries)| entries.len()).sum();
    let mut sorted = Vec::<WindowEntry>::with_capacity(total_entries);
    for (id, exact, entries) in extracted {
        if let Some(batch) = &mut results[id as usize] {
            batch.exact += exact;
        }
        sorted.extend(entries);
    }
    sorted.par_sort_unstable();
    let pair_windows = sorted.len() - sorted.partition_point(|&((mode, ..), _)| mode < 2);
    let mut offsets: Vec<(u32, u8)> = if sorted.len() <= GROUP_CHUNK {
        let mut out = Vec::with_capacity(sorted.len() + 1);
        for i in 0..sorted.len() {
            if i == 0 || sorted[i - 1].0 != sorted[i].0 {
                out.push((i as u32, sorted[i].0.0));
            }
        }
        out
    } else {
        let chunks: Vec<Vec<(u32, u8)>> = (0..sorted.len())
            .into_par_iter()
            .step_by(GROUP_CHUNK)
            .map(|start| {
                let end = (start + GROUP_CHUNK).min(sorted.len());
                let mut out = Vec::new();
                for i in start..end {
                    if i == 0 || sorted[i - 1].0 != sorted[i].0 {
                        out.push((i as u32, sorted[i].0.0));
                    }
                }
                out
            })
            .collect();
        let total: usize = chunks.iter().map(Vec::len).sum();
        let mut out = Vec::with_capacity(total + 1);
        for chunk in chunks {
            out.extend(chunk);
        }
        out
    };
    offsets.push((sorted.len() as u32, 0));
    let occurrences: Vec<Occurrence> = sorted.par_iter().map(|&(_, at)| at).collect();
    drop(sorted);
    let bounds = lookups_per_position(seeder.scheme().k);
    let (unique, fanout, largest) = offsets
        .par_windows(2)
        .map(|pair| {
            let count = bounds[pair[0].1 as usize];
            let len = u64::from(pair[1].0 - pair[0].0);
            (count, count * len, count)
        })
        .reduce(
            || (0u64, 0u64, 1u64),
            |(u1, f1, l1), (u2, f2, l2)| (u1 + u2, f1 + f2, l1.max(l2)),
        );
    let filters = SeedFile::overflow_group(files);
    let count = offsets.len() - 1;
    let workers = rayon::current_num_threads().max(1);
    let per_worker = (32_768 / largest as usize).clamp(1, 16_384);
    let item_bytes = size_of::<(u64, u32)>() as u64;
    let per_window = largest * item_bytes + size_of::<MadeLookups>() as u64;
    let budget_wave = (bytes.saturating_sub(fixed) / 4 / per_window.max(1)) as usize;
    let wave_size = (workers * per_worker)
        .min(budget_wave.max(1))
        .min(count.max(1));
    let windows = Windows {
        queries,
        seeder,
        files,
        blocks: filters.blocks(),
        #[cfg(target_arch = "x86_64")]
        use_avx2: filters.uses_avx2(),
        offsets,
        occurrences,
        wave: wave_size,
    };
    let wave = windows.wave.min(count) as u64;
    let scratch = wave * per_window;
    let room = bytes.saturating_sub(fixed).saturating_sub(scratch);
    if room <= 8 {
        return Ok(None);
    }
    for file in files {
        file.prepare_pairs(pair_windows as u64);
    }
    windows.collect(results, unique, fanout, room)
}

impl Windows<'_> {
    fn starts(&self, index: usize) -> &[Occurrence] {
        let start = self.offsets[index].0 as usize;
        &self.occurrences[start..self.offsets[index + 1].0 as usize]
    }

    /// Streams all lookups for `range` into `on_lookup`, recording exact per-window `MadeLookups`.
    #[inline(always)]
    fn stream_windows(
        &self,
        range: Range<usize>,
        main_only: bool,
        mut made: Option<&mut Vec<MadeLookups>>,
        mut on_lookup: impl FnMut(u64, bool, u32),
    ) {
        let filter = LookupFilter::AnyOverflow(self.files);
        let k = self.seeder.scheme().k as usize;
        let mut wrapped = [0u8; 33];
        for index in range {
            let (id, position) = self.starts(index)[0];
            let (bases, circular) = self.queries[id as usize];
            let tail = &bases[position as usize..];
            let source = if circular && tail.len() <= k {
                let end = k + 1;
                wrapped[..tail.len()].copy_from_slice(tail);
                wrapped[tail.len()..end].copy_from_slice(&bases[..end - tail.len()]);
                &wrapped[..end]
            } else {
                tail
            };
            let mode = self.offsets[index].1 as usize;
            let level = mode.min(2);
            let indels = mode == 3;
            let mut main = 0u64;
            let all = self.seeder.emit_lookups(
                source,
                level,
                indels,
                |window| main_only || filter.rejects_window(window, mode),
                #[inline(always)]
                |raw, overflow| {
                    main += u64::from(!overflow);
                    on_lookup(raw, overflow, index as u32);
                },
            );
            if let Some(counts) = made.as_deref_mut() {
                counts.push(MadeLookups { all, main });
            }
        }
    }

    /// Runs a continuous `FILTER_AHEAD` prefetch ring across all windows in `range`.
    #[inline(always)]
    fn ring_windows<const OVERFLOW: bool, T: Copy, I: LookupItem>(
        &self,
        range: Range<usize>,
        kept: &mut Vec<I>,
        made: Option<&mut Vec<MadeLookups>>,
        initial: T,
        prefetch: impl Fn(u64) -> (T, u32),
        allows: impl Fn(T, u32, u64) -> bool,
    ) {
        let mut keys = [0u64; FILTER_AHEAD];
        let mut indices = [0u32; FILTER_AHEAD];
        let mut probes = [initial; FILTER_AHEAD];
        let mut lows = [0u32; FILTER_AHEAD];
        let mut count = 0usize;
        self.stream_windows(
            range,
            false,
            made,
            #[inline(always)]
            |raw, overflow, index| {
                let key = tagged_key(overflow, raw);
                let (probe, low) = if OVERFLOW && !overflow {
                    (initial, 0)
                } else {
                    prefetch(if OVERFLOW { raw } else { key })
                };
                let slot = count % FILTER_AHEAD;
                if count >= FILTER_AHEAD
                    && (OVERFLOW && keys[slot] >> 63 == 0
                        || allows(probes[slot], lows[slot], keys[slot]))
                {
                    kept.push(I::from_lookup((keys[slot], indices[slot])));
                }
                keys[slot] = key;
                indices[slot] = index;
                probes[slot] = probe;
                lows[slot] = low;
                count += 1;
            },
        );
        for at in count.saturating_sub(FILTER_AHEAD)..count {
            let slot = at % FILTER_AHEAD;
            if OVERFLOW && keys[slot] >> 63 == 0 || allows(probes[slot], lows[slot], keys[slot]) {
                kept.push(I::from_lookup((keys[slot], indices[slot])));
            }
        }
    }

    #[inline(always)]
    fn probe_windows<M: Copy, I: LookupItem>(
        &self,
        range: Range<usize>,
        kept: &mut Vec<I>,
        made: &mut Vec<MadeLookups>,
        mask: impl Fn(u32) -> M,
        test: impl Fn(&BloomBlock, M) -> bool,
    ) {
        const STORED: usize = 8;
        let blocks = self.blocks;
        let first = &blocks[0][0];
        if let [single] = blocks {
            self.ring_windows::<true, _, _>(
                range,
                kept,
                Some(made),
                first,
                #[inline(always)]
                |key| {
                    let (mixed, low) = bloom_mix(key);
                    (bloom_block(single, mixed).prefetch(), low)
                },
                #[inline(always)]
                |block, low, _| test(block, mask(low)),
            );
        } else if blocks.len() <= STORED {
            self.ring_windows::<true, _, _>(
                range,
                kept,
                Some(made),
                [first; STORED],
                #[inline(always)]
                |key| {
                    let (mixed, low) = bloom_mix(key);
                    let mut pending = [first; STORED];
                    for (place, shard) in pending.iter_mut().zip(blocks) {
                        *place = bloom_block(shard, mixed).prefetch();
                    }
                    (pending, low)
                },
                #[inline(always)]
                |pending, low, _| {
                    let bits = mask(low);
                    for block in &pending[..blocks.len()] {
                        if test(block, bits) {
                            return true;
                        }
                    }
                    false
                },
            );
        } else {
            self.ring_windows::<true, _, _>(
                range,
                kept,
                Some(made),
                0u64,
                #[inline(always)]
                |key| {
                    let (mixed, low) = bloom_mix(key);
                    for shard in blocks {
                        bloom_block(shard, mixed).prefetch();
                    }
                    (mixed, low)
                },
                #[inline(always)]
                |mixed, low, _| {
                    let bits = mask(low);
                    for shard in blocks {
                        if test(bloom_block(shard, mixed), bits) {
                            return true;
                        }
                    }
                    false
                },
            );
        }
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    fn overflow_avx2<I: LookupItem>(
        &self,
        range: Range<usize>,
        kept: &mut Vec<I>,
        made: &mut Vec<MadeLookups>,
    ) {
        use crate::index::{bloom_mask, bloom_ones_avx2, bloom_salts_avx2, test_block_avx2};
        let salts = bloom_salts_avx2();
        let ones = bloom_ones_avx2();
        self.probe_windows(
            range,
            kept,
            made,
            |low| bloom_mask(low, salts, ones),
            |block, mask| test_block_avx2(block, mask),
        );
    }

    fn emit_range<I: LookupItem>(&self, range: Range<usize>) -> (Vec<I>, Vec<MadeLookups>) {
        let len = range.len();
        let mut kept = Vec::with_capacity(len);
        let mut made = Vec::with_capacity(len);
        if self.blocks.is_empty() {
            self.stream_windows(
                range,
                true,
                Some(&mut made),
                #[inline(always)]
                |raw, overflow, index| {
                    if !overflow {
                        kept.push(I::from_lookup((tagged_key(false, raw), index)));
                    }
                },
            );
        } else {
            #[cfg(target_arch = "x86_64")]
            if self.use_avx2 {
                // SAFETY: All participating overflow filters detected AVX2 at construction.
                unsafe { self.overflow_avx2(range, &mut kept, &mut made) };
                return (kept, made);
            }
            self.probe_windows(range, &mut kept, &mut made, bloom_bits, test_block);
        }
        (kept, made)
    }

    /// Pass 2 for sparse batches: prefetches `KeyBits` 32 lookups ahead before binary search.
    fn emit_held(
        &self,
        range: Range<usize>,
        batches: &[BatchLookups],
        bits: &KeyBits,
    ) -> Vec<(u64, u32)> {
        let mut kept = Vec::new();
        let initial = bits.prefetch(0);
        self.ring_windows::<false, _, _>(
            range,
            &mut kept,
            None,
            initial,
            #[inline(always)]
            |key| (bits.prefetch(key), 0),
            #[inline(always)]
            |(word, mask), _, key| {
                (word & mask != 0) && batches.iter().any(|batch| batch.contains(key))
            },
        );
        kept
    }

    fn visit_ranges<I: LookupItem + Send>(
        &self,
        mut visit: impl FnMut(usize, Vec<I>, Vec<MadeLookups>) -> bool,
    ) -> bool {
        let count = self.offsets.len() - 1;
        let parts = (rayon::current_num_threads().max(1) * 2).max(1);
        for start in (0..count).step_by(self.wave) {
            let end = count.min(start + self.wave);
            let step = (end - start).div_ceil(parts).max(1);
            let ranges: Vec<Range<usize>> = (start..end)
                .step_by(step)
                .map(|lo| lo..end.min(lo + step))
                .collect();
            let pieces: Vec<(usize, Vec<I>, Vec<MadeLookups>)> = ranges
                .into_par_iter()
                .map(|range| {
                    let lo = range.start;
                    let (kept, made) = self.emit_range(range);
                    (lo, kept, made)
                })
                .collect();
            for (lo, kept, made) in pieces {
                if !visit(lo, kept, made) {
                    return false;
                }
            }
        }
        true
    }

    fn visit_held(
        &self,
        batches: &[BatchLookups],
        bits: &KeyBits,
        mut visit: impl FnMut(Vec<(u64, u32)>) -> bool,
    ) -> bool {
        let count = self.offsets.len() - 1;
        let parts = (rayon::current_num_threads().max(1) * 2).max(1);
        for start in (0..count).step_by(self.wave) {
            let end = count.min(start + self.wave);
            let step = (end - start).div_ceil(parts).max(1);
            let ranges: Vec<Range<usize>> = (start..end)
                .step_by(step)
                .map(|lo| lo..end.min(lo + step))
                .collect();
            let pieces: Vec<Vec<(u64, u32)>> = ranges
                .into_par_iter()
                .map(|range| self.emit_held(range, batches, bits))
                .collect();
            for kept in pieces {
                if !visit(kept) {
                    return false;
                }
            }
        }
        true
    }

    fn collect(
        &self,
        mut queries: Vec<Option<SharedBatch>>,
        unique: u64,
        fanout: u64,
        room: u64,
    ) -> Result<Option<Vec<BatchLookups>>, SearchError> {
        // Growth and radix sorting can together require three slots per input.
        let pair = size_of::<(u64, u32)>() as u64;
        let record = size_of::<(u64, StoredSeed)>() as u64;
        let scratch = (rayon::current_num_threads() * CHUNK_SEEDS) as u64
            * (16 + size_of::<Option<StoredSeed>>() as u64 + record);
        let available = room.saturating_sub(scratch);
        if available <= 8 {
            return Ok(None);
        }
        let retained = (unique + fanout) * 3 * pair < available;
        let mut pairs = Vec::<(u64, u32)>::new();
        // Sparse passes only need keys. Reserve once and sort in place when radix scratch
        // would exceed the limit. Leave at least a ninth of the space for matching records.
        let capacity = if retained {
            0
        } else {
            unique.min(available / 9)
        };
        let mut keys = Vec::<u64>::new();
        if keys.try_reserve_exact(capacity as usize).is_err() {
            return Ok(None);
        }
        let compact = |keys: &mut Vec<u64>| {
            if (keys.capacity() + keys.len()) as u64 * 8 > available {
                keys.par_sort_unstable();
            } else {
                crate::radix::sort_u64(keys);
            }
            keys.dedup();
        };
        let add_made = |queries: &mut [Option<SharedBatch>], lo: usize, made: Vec<MadeLookups>| {
            for (offset, counts) in made.into_iter().enumerate() {
                for &(id, _) in self.starts(lo + offset) {
                    if let Some(query) = &mut queries[id as usize] {
                        query.made.add(counts);
                    }
                }
            }
        };
        if retained {
            self.visit_ranges::<(u64, u32)>(|lo, piece, made| {
                add_made(&mut queries, lo, made);
                pairs.extend(piece);
                true
            });
            crate::radix::sort_pairs(&mut pairs);
        } else {
            if !self.visit_ranges::<u64>(|lo, piece, made| {
                add_made(&mut queries, lo, made);
                let fits = |count: usize| count + piece.len() <= capacity as usize;
                if !fits(keys.len()) {
                    compact(&mut keys);
                    if !fits(keys.len()) {
                        return false;
                    }
                }
                keys.extend(piece);
                true
            }) {
                return Ok(None);
            }
            compact(&mut keys);
            if keys.len() <= keys.capacity() / 8 {
                keys.shrink_to_fit();
            }
        }
        let mut budget = available - pairs.capacity() as u64 * pair - keys.capacity() as u64 * 8;
        let mut batches = Vec::with_capacity(self.files.len());
        let mut remaining = room.saturating_sub(pairs.capacity() as u64 * pair);
        for &file in self.files {
            let found = if retained {
                held_within(file, &pairs, |item| item.0, budget)?
            } else {
                held_within(file, &keys, |&key| key, budget)?
            };
            let Some(held) = found else { return Ok(None) };
            let used = held.capacity() as u64 * record;
            budget = budget.saturating_sub(used);
            remaining = remaining.saturating_sub(used + held.len() as u64 * 4 + 8);
            batches.push(BatchLookups {
                color_room: 0,
                held,
                queries: queries.clone(),
                #[cfg(test)]
                retained,
                #[cfg(test)]
                unique,
            });
        }
        drop((queries, keys));
        if retained {
            for batch in &mut batches {
                if batch.held.is_empty() {
                    continue;
                }
                if !self.scatter_retained(&pairs, batch, &mut remaining) {
                    return Ok(None);
                }
            }
        } else if batches.iter().any(|b| !b.held.is_empty()) {
            let bits = KeyBits::new(&batches);
            let mut outputs: Vec<_> = batches
                .iter_mut()
                .map(|b| std::mem::take(&mut b.queries))
                .collect();
            let mut scatter = |queries: &mut [Option<SharedBatch>], index: usize, key| {
                for &(id, position) in self.starts(index) {
                    let Some(query) = &mut queries[id as usize] else {
                        continue;
                    };
                    let kept = &mut query.kept;
                    if kept.len() == kept.capacity() {
                        let extra = kept.len().max(1);
                        if (kept.len() + extra) as u64 * pair >= remaining
                            || kept.try_reserve_exact(extra).is_err()
                        {
                            return false;
                        }
                        remaining -= extra as u64 * pair;
                    }
                    kept.push((key, position));
                }
                true
            };
            if !self.visit_held(&batches, &bits, |piece| {
                piece.into_iter().all(|(key, index)| {
                    batches.iter().zip(&mut outputs).all(|(batch, output)| {
                        batches.len() > 1 && !batch.contains(key)
                            || scatter(output, index as usize, key)
                    })
                })
            }) {
                return Ok(None);
            }
            for (batch, output) in batches.iter_mut().zip(outputs) {
                batch.queries = output;
            }
        }
        for batch in &mut batches {
            batch.queries.par_iter_mut().for_each(|slot| {
                if let Some(query) = slot {
                    query.kept.sort_unstable();
                }
            });
        }
        for batch in &mut batches {
            batch.color_room = remaining / self.files.len() as u64;
        }
        Ok(Some(batches))
    }

    /// Parallel merge of sorted `pairs` against `batch.held`, reserving exact per-query capacity.
    fn scatter_retained(
        &self,
        pairs: &[(u64, u32)],
        batch: &mut BatchLookups,
        remaining: &mut u64,
    ) -> bool {
        let pair_bytes = size_of::<(u64, u32)>() as u64;
        let query_count = batch.queries.len();
        let matched: Vec<Vec<(u64, u32)>> = pairs
            .par_chunks(GROUP_CHUNK)
            .map(|chunk| {
                let Some(&(first, _)) = chunk.first() else {
                    return Vec::new();
                };
                let at = batch.held.partition_point(|&(key, _)| key < first);
                let mut held = &batch.held[at..];
                let mut hits = Vec::new();
                for &(key, index) in chunk {
                    if held_seed(&mut held, key).is_some() {
                        hits.push((key, index));
                    }
                }
                hits
            })
            .collect();
        let mut counts = vec![0usize; query_count];
        for hits in &matched {
            for &(_, index) in hits {
                for &(id, _) in self.starts(index as usize) {
                    if batch.queries[id as usize].is_some() {
                        counts[id as usize] += 1;
                    }
                }
            }
        }
        let needed: u64 = counts
            .iter()
            .map(|&n| n as u64)
            .sum::<u64>()
            .saturating_mul(pair_bytes);
        if needed >= *remaining {
            return false;
        }
        for (slot, &count) in batch.queries.iter_mut().zip(&counts) {
            if let Some(query) = slot
                && count > 0
                && query.kept.try_reserve_exact(count).is_err()
            {
                return false;
            }
        }
        *remaining -= needed;
        for hits in matched {
            for (key, index) in hits {
                for &(id, position) in self.starts(index as usize) {
                    if let Some(query) = &mut batch.queries[id as usize] {
                        query.kept.push((key, position));
                    }
                }
            }
        }
        true
    }
}

impl BatchLookups {
    fn contains(&self, key: u64) -> bool {
        self.held.binary_search_by_key(&key, |item| item.0).is_ok()
    }
}

/// Keep one wave of chunks beside the result. If the estimate is too low, drop the entire
/// batch before growing past the reservation and let each shard make its own lookups.
pub(super) fn lookup_waves(
    seeder: &Seeder,
    query: &[u8],
    circular: bool,
    (plan, filter): (&LookupPlan, LookupFilter<'_>),
    max_bytes: u64,
) -> Option<SharedBatch> {
    let workers = rayon::current_num_threads().max(1);
    let room = max_bytes.checked_sub(lookups_bytes(0, workers, false))?;
    let slots = room / size_of::<(u64, u32)>() as u64;
    let bound = lookup_bound(plan, query.len() as u64, seeder.scheme().k);
    let filtered = !filter.keeps_all();
    let limit = if filtered {
        bound.min(slots / 2)
    } else if bound <= slots {
        bound
    } else {
        return None;
    };
    let limit = usize::try_from(limit).ok()?;
    let mut all = Vec::new();
    if !filtered {
        all.try_reserve_exact(limit).ok()?;
    }
    let (scanned, exact) = scanned(seeder, query, circular);
    filter.prepare_pairs(plan, exact);
    // A filtered chunk can hold its old and new storage during growth or shrinking.
    let chunk = if filtered {
        (chunk_positions(seeder, plan) / 2).max(1)
    } else {
        chunk_positions(seeder, plan)
    };
    let mut made = MadeLookups::default();
    #[cfg(test)]
    let mut peak = all.capacity();
    for first in (0..query.len()).step_by(chunk * workers) {
        let count = (query.len() - first).div_ceil(chunk).min(workers);
        let pieces: Vec<LookupSink> = (0..count)
            .into_par_iter()
            .map(|index| {
                let start = first + index * chunk;
                let positions = start..query.len().min(start + chunk);
                let mut sink = chunk_lookups(seeder, &scanned, (plan, filter), positions);
                if filtered {
                    #[cfg(test)]
                    let before = sink.kept.capacity();
                    sink.kept.shrink_to_fit();
                    #[cfg(test)]
                    sink.record_peak(before);
                }
                sink
            })
            .collect();
        #[cfg(test)]
        {
            peak = peak.max(all.capacity() + pieces.iter().map(|sink| sink.peak).sum::<usize>());
        }
        let needed = pieces.iter().try_fold(all.len(), |count, piece| {
            count.checked_add(piece.kept.len())
        })?;
        if needed > limit {
            return None;
        }
        let before = all.capacity();
        if needed > before {
            let target = before.saturating_mul(2).max(needed).min(limit);
            all.try_reserve_exact(target - all.len()).ok()?;
        }
        #[cfg(test)]
        {
            let held: usize = pieces.iter().map(|sink| sink.kept.capacity()).sum();
            let moving = if all.capacity() > before { before } else { 0 };
            peak = peak.max(all.capacity() + moving + held);
        }
        for sink in pieces {
            made.add(sink.made);
            all.extend(sink.kept);
        }
    }
    Some(SharedBatch {
        kept: all,
        exact,
        made,
        #[cfg(test)]
        peak: (peak * size_of::<(u64, u32)>()) as u64,
    })
}

/// The number of lookups of `plan` at the query positions `positions`, made in parallel chunks,
/// and those of them that `filter` allows.
fn make(
    seeder: &Seeder,
    scanned: &[u8],
    (plan, filter): (&LookupPlan, LookupFilter<'_>),
    positions: Range<usize>,
) -> (MadeLookups, Vec<(u64, u32)>) {
    let chunk = chunk_positions(seeder, plan);
    let end = positions.end;
    let firsts: Vec<usize> = positions.step_by(chunk).collect();
    let pieces: Vec<LookupSink> = (firsts.into_par_iter())
        .map(|start| {
            let positions = start..(start + chunk).min(end);
            chunk_lookups(seeder, scanned, (plan, filter), positions)
        })
        .collect();
    let mut made = MadeLookups::default();
    pieces.iter().for_each(|sink| made.add(sink.made));
    let mut kept = Vec::with_capacity(pieces.iter().map(|sink| sink.kept.len()).sum());
    for sink in pieces {
        kept.extend(sink.kept);
    }
    (made, kept)
}

/// The query positions of one chunk of lookups of `plan`.
fn chunk_positions(seeder: &Seeder, plan: &LookupPlan) -> usize {
    let per_position = lookups_per_position(seeder.scheme().k)[plan.level()];
    (CHUNK_LOOKUPS / per_position).clamp(1, CHUNK_POSITIONS) as usize
}

/// The lookups of `plan` at the query positions `positions` that `filter` allows. With
/// `LookupFilter::None` they go into a buffer sized for the most they make.
fn chunk_lookups<T: LookupItem>(
    seeder: &Seeder,
    scanned: &[u8],
    (plan, filter): (&LookupPlan, LookupFilter<'_>),
    positions: Range<usize>,
) -> LookupSink<T> {
    let chunk = LookupChunk {
        seeder,
        filter,
        scanned,
        plan,
        positions,
    };
    let bound =
        chunk.positions.len() * lookups_per_position(seeder.scheme().k)[plan.level()] as usize;
    let capacity = if filter.keeps_all() {
        bound
    } else {
        4096.min(bound / 16)
    };
    let mut sink = LookupSink {
        kept: Vec::with_capacity(capacity),
        #[cfg(test)]
        peak: capacity,
        ..LookupSink::default()
    };
    match filter {
        LookupFilter::None => {
            chunk.direct(&mut sink, true);
        }
        LookupFilter::Overflow(file) => {
            let filter = file.overflow_filter();
            let blocks = filter.blocks();
            if blocks.is_empty() {
                chunk.direct(&mut sink, false);
            } else {
                chunk.overflow(
                    &mut sink,
                    &[blocks],
                    #[cfg(target_arch = "x86_64")]
                    filter.uses_avx2(),
                );
            }
        }
        LookupFilter::AnyOverflow(files) => {
            debug_assert!(files.iter().all(|file| file.widths() == seeder.widths()));
            let group = SeedFile::overflow_group(files);
            if group.blocks().is_empty() {
                chunk.direct(&mut sink, false);
            } else {
                chunk.overflow(
                    &mut sink,
                    group.blocks(),
                    #[cfg(target_arch = "x86_64")]
                    group.uses_avx2(),
                );
            }
        }
        LookupFilter::Held(bits) => {
            chunk.generate::<false, _>(
                &mut sink,
                bits.prefetch(0),
                |key| (bits.prefetch(key), 0),
                |probe, _| probe.allows(),
            );
        }
    }
    sink
}

/// Lookups whose filter block is prefetched before they are tested.
const FILTER_AHEAD: usize = 32;

struct LookupChunk<'a> {
    seeder: &'a Seeder,
    filter: LookupFilter<'a>,
    scanned: &'a [u8],
    plan: &'a LookupPlan,
    positions: Range<usize>,
}

impl LookupChunk<'_> {
    fn direct(&self, sink: &mut LookupSink<impl LookupItem>, keep_overflow: bool) {
        sink.made.all += self.emit(
            !keep_overflow,
            #[inline(always)]
            |raw, overflow, position| {
                sink.made.main += u64::from(!overflow);
                if keep_overflow || !overflow {
                    sink.keep((tagged_key(overflow, raw), position));
                }
            },
        );
    }

    fn overflow(
        &self,
        sink: &mut LookupSink<impl LookupItem>,
        blocks: &[&[BloomBlock]],
        #[cfg(target_arch = "x86_64")] use_avx2: bool,
    ) {
        #[cfg(target_arch = "x86_64")]
        if use_avx2 {
            // SAFETY: All participating filters detected AVX2 at construction.
            return unsafe { self.overflow_avx2(sink, blocks) };
        }
        self.probe(sink, blocks, bloom_bits, test_block);
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    fn overflow_avx2(&self, sink: &mut LookupSink<impl LookupItem>, blocks: &[&[BloomBlock]]) {
        use crate::index::{bloom_mask, bloom_ones_avx2, bloom_salts_avx2, test_block_avx2};
        let salts = bloom_salts_avx2();
        let ones = bloom_ones_avx2();
        self.probe(
            sink,
            blocks,
            |low| bloom_mask(low, salts, ones),
            |block, mask| test_block_avx2(block, mask),
        );
    }

    #[inline(always)]
    fn probe<M: Copy>(
        &self,
        sink: &mut LookupSink<impl LookupItem>,
        blocks: &[&[BloomBlock]],
        mask: impl Fn(u32) -> M,
        test: impl Fn(&BloomBlock, M) -> bool,
    ) {
        const STORED: usize = 8;
        let first = &blocks[0][0];
        if let [single] = blocks {
            self.generate::<true, _>(
                sink,
                first,
                #[inline(always)]
                |key| {
                    let (mixed, low) = bloom_mix(key);
                    (bloom_block(single, mixed).prefetch(), low)
                },
                #[inline(always)]
                |block, low| test(block, mask(low)),
            );
        } else if blocks.len() <= STORED {
            self.generate::<true, _>(
                sink,
                [first; STORED],
                #[inline(always)]
                |key| {
                    let (mixed, low) = bloom_mix(key);
                    let mut pending = [first; STORED];
                    for (place, shard) in pending.iter_mut().zip(blocks) {
                        *place = bloom_block(shard, mixed).prefetch();
                    }
                    (pending, low)
                },
                #[inline(always)]
                |pending, low| {
                    let bits = mask(low);
                    for block in &pending[..blocks.len()] {
                        if test(block, bits) {
                            return true;
                        }
                    }
                    false
                },
            );
        } else {
            // Recompute the addresses from the mixed key to keep the ring
            // independent of shard count.
            self.generate::<true, _>(
                sink,
                0,
                #[inline(always)]
                |key| {
                    let (mixed, low) = bloom_mix(key);
                    for shard in blocks {
                        bloom_block(shard, mixed).prefetch();
                    }
                    (mixed, low)
                },
                #[inline(always)]
                |mixed, low| {
                    let bits = mask(low);
                    for shard in blocks {
                        if test(bloom_block(shard, mixed), bits) {
                            return true;
                        }
                    }
                    false
                },
            );
        }
    }

    #[inline(always)]
    fn generate<const OVERFLOW: bool, T: Copy>(
        &self,
        sink: &mut LookupSink<impl LookupItem>,
        initial: T,
        prefetch: impl Fn(u64) -> (T, u32),
        allows: impl Fn(T, u32) -> bool,
    ) {
        let mut keys = [0; FILTER_AHEAD];
        let mut positions = [0; FILTER_AHEAD];
        let mut probes = [initial; FILTER_AHEAD];
        let mut lows = [0; FILTER_AHEAD];
        let mut count = 0usize;
        sink.made.all += self.emit(
            false,
            #[inline(always)]
            |raw, overflow, position| {
                sink.made.main += u64::from(!overflow);
                // Queue main keys too so a pending overflow probe cannot change key order.
                let key = tagged_key(overflow, raw);
                let (probe, low) = if OVERFLOW && !overflow {
                    (initial, 0)
                } else {
                    prefetch(if OVERFLOW { raw } else { key })
                };
                let slot = count % FILTER_AHEAD;
                if count >= FILTER_AHEAD
                    && (OVERFLOW && keys[slot] >> 63 == 0 || allows(probes[slot], lows[slot]))
                {
                    sink.keep((keys[slot], positions[slot]));
                }
                keys[slot] = key;
                positions[slot] = position;
                probes[slot] = probe;
                lows[slot] = low;
                count += 1;
            },
        );
        for index in count.saturating_sub(FILTER_AHEAD)..count {
            let slot = index % FILTER_AHEAD;
            if OVERFLOW && keys[slot] >> 63 == 0 || allows(probes[slot], lows[slot]) {
                sink.keep((keys[slot], positions[slot]));
            }
        }
    }

    #[inline(always)]
    fn emit(&self, main_only: bool, mut emit: impl FnMut(u64, bool, u32)) -> u64 {
        let mut count = 0;
        let sampled = self
            .plan
            .are_sampled(self.positions.start as u64..self.positions.end as u64);
        for (position, sampled) in self.positions.clone().zip(sampled) {
            let level = self.plan.full + usize::from(sampled);
            let mode = if level >= 2 && self.plan.indels {
                3
            } else {
                level
            };
            count += self.seeder.emit_lookups(
                &self.scanned[position..],
                level,
                self.plan.indels,
                |window| main_only || self.filter.rejects_window(window, mode),
                #[inline(always)]
                |raw, overflow| emit(raw, overflow, position as u32),
            );
        }
        count
    }
}

#[derive(Default)]
struct LookupSink<T = (u64, u32)> {
    made: MadeLookups,
    kept: Vec<T>,
    /// Both allocations count while the buffer moves.
    #[cfg(test)]
    peak: usize,
}

impl<T: LookupItem> LookupSink<T> {
    #[inline(always)]
    fn keep(&mut self, lookup: (u64, u32)) {
        #[cfg(test)]
        if self.kept.len() == self.kept.capacity() {
            let before = self.kept.capacity();
            self.kept.reserve(1);
            self.record_peak(before);
        }
        self.kept.push(T::from_lookup(lookup));
    }

    #[cfg(test)]
    fn record_peak(&mut self, before: usize) {
        if self.kept.capacity() != before {
            self.peak = self.peak.max(before + self.kept.capacity());
        }
    }
}

trait LookupItem: Default {
    fn from_lookup(lookup: (u64, u32)) -> Self;
}

impl LookupItem for u64 {
    #[inline(always)]
    fn from_lookup((key, _): (u64, u32)) -> Self {
        key
    }
}

impl LookupItem for (u64, u32) {
    #[inline(always)]
    fn from_lookup(lookup: (u64, u32)) -> Self {
        lookup
    }
}

/// The bit of the seed key `key` in a `HeldBits` table of `64 - shift` bits: the top bits of a
/// multiplicative hash of the whole key, so keys of any width and either tier spread evenly.
#[inline(always)]
pub(crate) fn held_slot(key: u64, shift: u32) -> u64 {
    key.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> shift
}

/// The most bytes that `QueryKmers::all_lookups` holds for `lookups` lookups (a bound of the
/// plan) on `threads` threads: the buffer of the lookups, twice when a `filtered` buffer grows
/// and moves, and one chunk for each thread.
pub fn lookups_bytes(lookups: u64, threads: usize, filtered: bool) -> u64 {
    let wave = CHUNK_LOOKUPS.saturating_mul(threads.max(1) as u64);
    let buffers = lookups.saturating_mul(if filtered { 2 } else { 1 });
    buffers
        .saturating_add(wave)
        .saturating_mul(size_of::<(u64, u32)>() as u64)
}

#[cfg(test)]
mod tests {
    use super::super::sketch_stage::held_seeds_filtered;
    use super::*;
    use crate::index::Shard;
    use crate::seeds::SeedScheme;
    use crate::test_support::{gated_shard, random_bases, rng, shard_with_scheme};

    fn seeder() -> Seeder {
        // The smallest k: its anchor is 7 + (9 - 7) mod 3 = 9 bases.
        Seeder::new(SeedScheme {
            min_entropy: 0.0,
            ..SeedScheme::for_window(9, 3)
        })
        .unwrap()
    }

    #[test]
    fn deletion_across_shards() {
        let scheme = SeedScheme::default();
        let seeder = Seeder::new(scheme).unwrap();
        let data = random_bases(&mut rng(678), 10_000);
        let target = data
            .windows(25)
            .find(|word| (scheme.gate_ranks..8192).contains(&crate::seeds::kmer_order(word)))
            .unwrap();
        let mut key = 0;
        seeder.query_kmers(target, |kmer| key = kmer.hash);
        let directories = [tempfile::tempdir().unwrap(), tempfile::tempdir().unwrap()];
        let first = shard_with_scheme(directories[0].path(), &[vec![vec![b'A'; 300]]], scheme);
        let second = shard_with_scheme(directories[1].path(), &[vec![target.to_vec()]], scheme);
        let files = [first.seed_file(), second.seed_file()];
        assert!(files[0].find_key(key).unwrap().is_none());
        assert!(files[1].find_key(key).unwrap().unwrap().overflow);
        let mut query = target.to_vec();
        query.insert(3, b'A');
        query[9] = if query[9] == b'C' { b'T' } else { b'C' };
        let plan = LookupPlan::full(3);
        let emit = |length, filter| -> LookupSink {
            chunk_lookups(&seeder, &query[..length], (&plan, filter), 0..1)
        };
        let all = emit(26, LookupFilter::None);
        LookupFilter::AnyOverflow(&files).prepare_pairs(&plan, 4096);
        let group = emit(26, LookupFilter::AnyOverflow(&files));
        let single = emit(26, LookupFilter::Overflow(files[1]));
        assert_eq!(all.made, group.made);
        assert_eq!(single.made, group.made);
        assert!(files.iter().all(|file| file.pair_bytes().is_some()));
        assert!(single.kept.contains(&(key, 0)));
        assert!(group.kept.contains(&(key, 0)));
        assert!(!emit(25, LookupFilter::None).kept.contains(&(key, 0)));
    }

    #[test]
    fn sparse_batch_fits() {
        let directory = tempfile::tempdir().unwrap();
        let scheme = SeedScheme::for_window(21, 20);
        let mut random = rng(731);
        let first = random_bases(&mut random, 3000);
        let second = random_bases(&mut random, 3000);
        let shard = shard_with_scheme(directory.path(), &[vec![first.clone()]], scheme);
        let seeder = Seeder::new(scheme).unwrap();
        let queries = [(&first[..], false), (&second[..], false)];
        let plan = LookupPlan::full(1);
        let bytes = 2 * lookup_bound(&plan, 3000, scheme.k) * 32;
        rayon::ThreadPoolBuilder::new()
            .num_threads(2)
            .build()
            .unwrap()
            .install(|| {
                let run = |limit| {
                    batch_lookups(
                        &seeder,
                        &[shard.seed_file()],
                        &queries,
                        |_, _| Some(plan),
                        limit,
                    )
                    .unwrap()
                    .unwrap()
                    .remove(0)
                };
                let sparse = run(bytes);
                assert!(!sparse.retained && sparse.unique * 56 > bytes);
                assert!(!sparse.held.is_empty());
                let full = run(u64::MAX);
                assert_eq!(sparse.held, full.held);
                for (a, b) in sparse.queries.iter().zip(full.queries.iter()) {
                    assert_eq!(a.as_ref().unwrap().kept, b.as_ref().unwrap().kept);
                }
            });
    }

    #[test]
    fn homologous_windows_match() {
        let directory = tempfile::tempdir().unwrap();
        let sequence = random_bases(&mut rng(431), 110);
        let scheme = SeedScheme::for_window(25, 100);
        let shard = shard_with_scheme(directory.path(), &[vec![sequence.clone()]], scheme);
        let file = shard.seed_file();
        let seeder = Seeder::new(scheme).unwrap();
        let mut partial = sequence.clone();
        partial[24] = b'N';
        let reverse = crate::seeds::reverse_complement(&sequence);
        let batch = [
            (&sequence[..], false),
            (&sequence, true),
            (&sequence, true),
            (&partial, false),
            (&partial, true),
            (&sequence[..25], false),
            (&reverse, false),
        ];
        let sampled = LookupPlan {
            sampled: 48,
            starts: 110,
            ..LookupPlan::full(1)
        };
        let plan = |query: &[u8], circular| {
            Some(if circular || query.len() == 25 {
                LookupPlan::full(3)
            } else {
                sampled
            })
        };
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(2)
            .build()
            .unwrap();
        pool.install(|| {
            let run = |bytes| {
                batch_lookups(&seeder, &[file], &batch, plan, bytes)
                    .unwrap()
                    .map(|mut all| all.remove(0))
            };
            assert!(run(4096).is_none());
            let saved = run(u64::MAX).unwrap();
            let replayed = run(32 << 20).unwrap();
            assert!(saved.retained && !replayed.retained);
            assert!(saved.unique < saved.queries.iter().flatten().map(|q| q.made.all).sum());
            assert_eq!(saved.unique, replayed.unique);
            assert_eq!(saved.held, replayed.held);
            assert!(!saved.held.is_empty());
            for (id, &(query, circular)) in batch.iter().enumerate() {
                let plan = plan(query, circular).unwrap();
                let (mut expected, exact, made, _) = QueryKmers::all_lookups_filtered(
                    &seeder,
                    query,
                    circular,
                    (&plan, LookupFilter::None),
                );
                super::super::sketch_stage::keep_found(file, &mut expected).unwrap();
                for pass in [&saved, &replayed] {
                    let result = pass.queries[id].as_ref().unwrap();
                    assert_eq!((result.exact, result.made), (exact, made));
                    assert!(result.kept == expected);
                }
            }
        });
    }

    /// Parallel rolling chunk extraction, sorting, and KeyBits sparse Pass 2 match single-query
    /// lookups exactly across multi-chunk linear/circular queries, N-runs, and multiple shards.
    #[test]
    fn batch_rolling_parity() {
        let dirs = [tempfile::tempdir().unwrap(), tempfile::tempdir().unwrap()];
        let mut draws = rng(0xb47c);
        let mut long = random_bases(&mut draws, SCAN_CHUNK + 4_500);
        long[SCAN_CHUNK - 10..SCAN_CHUNK + 10].make_ascii_lowercase();
        long[SCAN_CHUNK + 100] = b'N';
        let other = random_bases(&mut draws, 4_000);
        let scheme = SeedScheme::for_window(25, 90);
        let shard_a = shard_with_scheme(dirs[0].path(), &[vec![long[..20_000].to_vec()]], scheme);
        let shard_b = shard_with_scheme(
            dirs[1].path(),
            &[vec![long[SCAN_CHUNK - 1_000..].to_vec(), other.clone()]],
            scheme,
        );
        let files = [shard_a.seed_file(), shard_b.seed_file()];
        let seeder = Seeder::new(scheme).unwrap();
        let queries = [
            (&long[..], false),
            (&long[..], true),
            (&other[..], false),
            (&other[..], true),
        ];
        let sampled = LookupPlan {
            sampled: 500,
            starts: (other.len() - 24) as u64,
            ..LookupPlan::full(0)
        };
        let plan = |query: &[u8], circular: bool| {
            if query.len() > SCAN_CHUNK {
                Some(LookupPlan::full(0))
            } else if circular {
                Some(LookupPlan::full(1))
            } else {
                Some(sampled)
            }
        };
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap();
        pool.install(|| {
            let full = batch_lookups(&seeder, &files, &queries, plan, u64::MAX)
                .unwrap()
                .unwrap();
            let tight = 24 << 20;
            let sparse = batch_lookups(&seeder, &files, &queries, plan, tight)
                .unwrap()
                .unwrap();
            assert!(full[0].retained && !sparse[0].retained);
            for shard in 0..2 {
                assert_eq!(full[shard].held, sparse[shard].held);
                assert!(!full[shard].held.is_empty());
                for (id, &(query, circular)) in queries.iter().enumerate() {
                    let plan = plan(query, circular).unwrap();
                    let (mut expected, exact, made, _) = QueryKmers::all_lookups_filtered(
                        &seeder,
                        query,
                        circular,
                        (&plan, LookupFilter::None),
                    );
                    super::super::sketch_stage::keep_found(files[shard], &mut expected).unwrap();
                    for run in [&full[shard], &sparse[shard]] {
                        let got = run.queries[id].as_ref().unwrap();
                        assert_eq!((got.exact, got.made), (exact, made), "shard {shard} q {id}");
                        assert!(got.kept == expected, "shard {shard} q {id}");
                    }
                }
            }
        });
    }

    #[test]
    fn emitted_lookups_match() {
        let mut draws = rng(0x10_0c);
        for (k, w) in [
            (9, 3),
            (10, 3),
            (11, 5),
            (21, 10),
            (25, 10),
            (31, 10),
            (32, 7),
        ] {
            for window in [w, 100] {
                if k % 2 == 0 && window == 100 {
                    assert!(Seeder::new(SeedScheme::for_window(k, window)).is_err());
                    continue;
                }
                let seeder = if k == 10 {
                    Seeder::ten_base_lookup()
                } else {
                    Seeder::new(SeedScheme::for_window(k, window)).unwrap()
                };
                let mut query = random_bases(&mut draws, usize::from(k) + 4);
                query[..4].make_ascii_lowercase();
                for circular in [true, false] {
                    if !circular {
                        query[usize::from(k) + 1] = b'N';
                    }
                    let (bases, exact) = scanned(&seeder, &query, circular);
                    assert_eq!(matches!(bases, Cow::Borrowed(_)), !circular);
                    for level in 0..=3 {
                        let mut expected = Vec::new();
                        let mut add = |kmer: crate::seeds::Kmer| {
                            if kmer.position < query.len() as u64 {
                                expected.push((kmer.hash, kmer.position as u32));
                            }
                        };
                        seeder.query_kmers(&bases, &mut add);
                        if level >= 1 {
                            seeder.query_neighbours(&bases, &mut add);
                        }
                        if level >= 2 {
                            seeder.query_neighbours_two(&bases, &mut add);
                        }
                        if level == 3 {
                            seeder.query_neighbours_indel(&bases, true, &mut add);
                        }
                        if level == 0 {
                            assert_eq!(exact, expected.len() as u64);
                        }
                        let (mut got, count, _) = QueryKmers::all_lookups(
                            &seeder,
                            &query,
                            circular,
                            &LookupPlan::full(level),
                        );
                        assert_eq!(exact, count);
                        expected.sort_unstable();
                        got.sort_unstable();
                        assert!(
                            got == expected,
                            "k={k} w={window} circular={circular} level={level}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn matched_positions_exact() {
        let bases = random_bases(&mut rng(383), 4100);
        let query = [
            bases.as_slice(),
            b"NNNN",
            &bases.to_ascii_lowercase(),
            &[b'A'; 64],
        ]
        .concat();
        for seeder in [
            seeder(),
            Seeder::new(SeedScheme::for_window(25, 10)).unwrap(),
        ] {
            let full = QueryKmers::new(&seeder, &query, false);
            let selected = full
                .distinct()
                .iter()
                .step_by(13)
                .map(|key| key.hash)
                .collect();
            for hashes in [crate::FastSet::default(), selected] {
                let found = QueryKmers::matched_kmers(&seeder, &query, &hashes);
                let surveyed = QueryKmers::surveyed(query.len(), hashes.iter().copied());
                assert!(
                    surveyed
                        .distinct()
                        .iter()
                        .map(|seed| seed.hash)
                        .eq(found.distinct().iter().map(|seed| seed.hash))
                );
                assert_eq!(found.length(), full.length());
                assert_eq!(found.kmers(), full.kmers());
                assert_eq!(found.lookups, full.lookups);
                let mut expected = pairs(&full);
                expected.retain(|pair| hashes.contains(&pair.1));
                assert_eq!(pairs(&found), expected);
            }
        }
    }

    #[test]
    fn repeats_share_kmer() {
        // The second half is the reverse complement of the first.
        let query = b"ACGTTGCAATTGCAACGT";
        let kmers = QueryKmers::new(&seeder(), query, false);
        assert_eq!(kmers.kmers(), 10);
        let all: Vec<u32> = (0..kmers.distinct().len() as u32).collect();
        assert_eq!(kmers.sorted_positions(&all), (0..10).collect::<Vec<_>>());
        let first = (0..kmers.distinct().len() as u32)
            .find(|&seed| kmers.positions(seed).contains(&0))
            .unwrap();
        assert_eq!(kmers.positions(first), &[0, 9]);
    }

    #[test]
    fn circular_kmers_wrap() {
        let query = b"ACGTTGCAAGGT";
        let linear = QueryKmers::new(&seeder(), query, false);
        let circular = QueryKmers::new(&seeder(), query, true);
        assert_eq!(linear.kmers(), 4);
        assert_eq!(circular.kmers(), 12);
        let all: Vec<u32> = (0..circular.distinct().len() as u32).collect();
        assert_eq!(circular.sorted_positions(&all), (0..12).collect::<Vec<_>>());
    }

    /// Every rotation of a circular query makes the same lookups at the same starts, deletions at
    /// the last start included, also when the query has k bases or holds an N.
    #[test]
    fn circular_indels_rotate() {
        let seeder = seeder();
        for (query, exact) in [
            (&b"ACGTTGCAAGGT"[..], 12),
            (b"ACGTTGCAA", 9),
            (b"ACGTTNCAAGGT", 3),
        ] {
            let length = query.len();
            let rotated = |r: usize| {
                let turned = [&query[r..], &query[..r]].concat();
                let kmers = QueryKmers::with_indel_neighbours(&seeder, &turned, true);
                assert_eq!(kmers.kmers(), exact, "{r}");
                let mut moved: Vec<(u32, u64)> = (pairs(&kmers).into_iter())
                    .map(|(at, hash)| ((at as usize + r) as u32 % length as u32, hash))
                    .collect();
                moved.sort_unstable();
                (moved, kmers.lookups())
            };
            let (first, lookups) = rotated(0);
            assert!(first.iter().all(|&(at, _)| (at as usize) < length));
            if exact == length as u64 {
                assert_eq!(lookups, 1_360 * length as u64);
                for start in 0..length as u32 {
                    let made = first.iter().filter(|(at, _)| *at == start).count();
                    assert_eq!(made, 1_360, "{start}");
                }
            }
            for r in 1..length {
                assert_eq!(rotated(r), (first.clone(), lookups), "{r}");
            }
        }
    }

    #[test]
    fn unknown_bases_skipped() {
        let query = b"ACGTTGCAAGNGCAAGGTCAT";
        let kmers = QueryKmers::new(&seeder(), query, false);
        let all: Vec<u32> = (0..kmers.distinct().len() as u32).collect();
        assert_eq!(kmers.sorted_positions(&all), vec![0, 1, 11, 12]);
    }

    #[test]
    fn shared_starts_once() {
        let query = b"ACGTTGCAAGGTCATG";
        let kmers = QueryKmers::with_neighbours(&seeder(), query, false);
        let all: Vec<u32> = (0..kmers.distinct().len() as u32).collect();
        let total: usize = all.iter().map(|&seed| kmers.positions(seed).len()).sum();
        assert!(total > kmers.kmers() as usize);
        assert_eq!(kmers.sorted_positions(&all), (0..8).collect::<Vec<_>>());
    }

    #[test]
    fn indel_lookups_added() {
        let seeder = seeder();
        let pairs = |kmers: &QueryKmers| -> usize {
            let all = 0..kmers.distinct().len() as u32;
            all.map(|seed| kmers.positions(seed).len()).sum()
        };
        // A k-mer of 15 query bases with the eighth of 16 removed: one indel, many substitutions.
        let wide = Seeder::new(SeedScheme {
            min_entropy: 0.0,
            ..SeedScheme::for_window(15, 10)
        })
        .unwrap();
        let query = random_bases(&mut rng(4), 40);
        let mut removed = Vec::new();
        wide.query_kmers(&[&query[..7], &query[8..16]].concat(), |kmer| {
            removed.push(kmer.hash)
        });
        let kmers = QueryKmers::with_indel_neighbours(&wide, &query, false);
        assert!(kmers.distinct().iter().any(|kmer| kmer.hash == removed[0]));
        // Two neighbours are substitutions only: 1 + 27 + 324 lookups per k-mer of 9 bases.
        let long = random_bases(&mut rng(3), 1200);
        let two = QueryKmers::with_two_neighbours(&seeder, &long, false);
        assert_eq!(pairs(&two), 1192 * 352);
        let indel = QueryKmers::with_indel_neighbours(&seeder, &long, false);
        assert!(pairs(&indel) > 1192 * 352);
    }

    /// The pairs of query start and hash, sorted.
    fn pairs(kmers: &QueryKmers) -> Vec<(u32, u64)> {
        let mut pairs: Vec<(u32, u64)> = (0..kmers.distinct().len() as u32)
            .flat_map(|seed| kmers.positions(seed).iter().map(move |&at| (at, seed)))
            .map(|(at, seed)| (at, kmers.distinct()[seed as usize].hash))
            .collect();
        pairs.sort_unstable();
        pairs
    }

    /// A sampled position gets exactly the lookups that the whole query gives it at the higher
    /// level, the terminal indel lookups of the last k - 1 bases too; the others those of the
    /// full level.
    #[test]
    fn sampled_like_full() {
        let seeder = seeder();
        let query = random_bases(&mut rng(7), 300);
        let mut plan = LookupPlan {
            full: 1,
            sampled: 150,
            starts: 292,
            indels: true,
            proven: false,
            expected_hits: 0.0,
        };
        // A share near half that samples position 292, which holds only k - 1 bases.
        while !plan.is_sampled(292) {
            plan.sampled += 1;
        }
        let planned = pairs(&QueryKmers::planned(&seeder, &query, false, &plan));
        let high = pairs(&QueryKmers::with_indel_neighbours(&seeder, &query, false));
        let low = pairs(&QueryKmers::with_neighbours(&seeder, &query, false));
        let mut expected: Vec<(u32, u64)> = (high.iter())
            .filter(|(at, _)| plan.is_sampled(u64::from(*at)))
            .chain(
                low.iter()
                    .filter(|(at, _)| !plan.is_sampled(u64::from(*at))),
            )
            .copied()
            .collect();
        expected.sort_unstable();
        assert_eq!(planned, expected);
        assert!(planned.iter().any(|&(at, _)| at == 292));
    }

    /// Lookups dropped batch by batch leave the same k-mers as dropping them at the end.
    #[test]
    fn filtered_batches_keep() {
        let seeder = seeder();
        let query = random_bases(&mut rng(8), 3_000);
        let plan = LookupPlan::full(2);
        let even = |pairs: &mut Vec<(u64, u32)>| {
            pairs.retain(|&(hash, _)| hash % 2 == 0);
            Ok::<(), ()>(())
        };
        let kept = QueryKmers::filtered(&seeder, &query, false, (&plan, None), even).unwrap();
        let all = QueryKmers::planned(&seeder, &query, false, &plan);
        let mut expected = pairs(&all);
        expected.retain(|&(_, hash)| hash % 2 == 0);
        assert_eq!(pairs(&kept), expected);
        assert_eq!((kept.kmers(), kept.lookups()), (all.kmers(), all.lookups()));
    }

    /// The bound of a plan is never below the lookups it makes, and the keys made at once are
    /// those of all lookups.
    #[test]
    fn bound_holds_keys() {
        // The counts of the indexes with k 25 stay those of the fixed table they replace.
        assert_eq!(lookups_per_position(25), [1, 76, 2_776, 2_776 + 116 * 76]);
        assert_eq!(lookups_per_position(32)[2], 4_561);
        let seeder = seeder();
        let query = random_bases(&mut rng(9), 2_000);
        for (full, sampled, indels) in [
            (0, 0, false),
            (0, 700, false),
            (1, 1_300, true),
            (2, 0, true),
        ] {
            let plan = LookupPlan {
                full,
                sampled,
                starts: 1_992,
                indels,
                proven: false,
                expected_hits: 0.0,
            };
            let all = QueryKmers::planned(&seeder, &query, false, &plan);
            let k = seeder.scheme().k;
            assert!(lookup_bound(&plan, 2_000, k) >= all.lookups(), "{plan:?}");
            let (count, keys) = QueryKmers::made_keys(&seeder, &query, false, (&plan, None));
            assert_eq!(count, all.lookups());
            let expected: Vec<u64> = all.distinct().iter().map(|kmer| kmer.hash).collect();
            assert_eq!(keys, expected);
        }
    }

    #[test]
    fn probe_paths_agree() {
        let directory = tempfile::tempdir().unwrap();
        let entry = random_bases(&mut rng(33), 2_000);
        let scheme = SeedScheme {
            gate_ranks: 64,
            ..SeedScheme::for_window(25, 100)
        };
        let shard = shard_with_scheme(directory.path(), &[vec![entry.clone()]], scheme);
        let file = shard.seed_file();
        let blocks = file.overflow_filter().blocks();
        assert!(!blocks.is_empty());
        let other = tempfile::tempdir().unwrap();
        let second = shard_with_scheme(
            other.path(),
            &[vec![random_bases(&mut rng(34), 2_000)]],
            scheme,
        );
        let mut files = [second.seed_file(); 12];
        files[11] = file;
        let tables = files.map(|file| file.overflow_filter().blocks());
        let blank = tempfile::tempdir().unwrap();
        let empty_shard = shard_with_scheme(blank.path(), &[vec![vec![b'N'; 200]]], scheme);
        let empty_file = empty_shard.seed_file();
        assert!(empty_file.overflow_filter().blocks().is_empty());
        let seeder = Seeder::new(scheme).unwrap();
        let plan = LookupPlan::full(1);
        for length in [1, 31, 32, 33, 256] {
            let positions = 0..length;
            let make = |filter| -> LookupSink {
                chunk_lookups(&seeder, &entry, (&plan, filter), positions.clone())
            };
            let chunk = LookupChunk {
                seeder: &seeder,
                filter: LookupFilter::None,
                scanned: &entry,
                plan: &plan,
                positions: positions.clone(),
            };
            for count in [1, 4, 12] {
                let group = &files[12 - count..];
                let mut scalar: LookupSink = LookupSink::default();
                chunk.probe(&mut scalar, &tables[12 - count..], bloom_bits, test_block);
                let actual = make(LookupFilter::AnyOverflow(group));
                if count == 1 {
                    let single = make(LookupFilter::Overflow(file));
                    assert_eq!(single.made, actual.made);
                    assert!(single.kept == actual.kept);
                }
                assert_eq!(scalar.made, actual.made);
                assert!(scalar.kept == actual.kept);
                let mut expected = make(LookupFilter::None);
                expected
                    .kept
                    .retain(|&(key, _)| group.iter().any(|file| file.may_hold_key(key)));
                assert!(actual.kept == expected.kept);
            }
            let empty = make(LookupFilter::AnyOverflow(&[]));
            let single = make(LookupFilter::Overflow(empty_file));
            assert!(single.kept == empty.kept);
            assert_eq!(empty.made.main as usize, empty.kept.len());
            assert!(
                empty
                    .kept
                    .iter()
                    .all(|&(key, _)| !file.widths().is_overflow(key))
            );
        }
    }

    /// Lookups filtered for two shards keep every main-tier lookup and each overflow lookup that
    /// the filter of one shard allows, among them those of the keys each shard holds, and count
    /// all lookups made.
    #[test]
    fn any_overflow_kept() {
        let directories = [tempfile::tempdir().unwrap(), tempfile::tempdir().unwrap()];
        let mut random = rng(11);
        let entries = [
            random_bases(&mut random, 3_000),
            random_bases(&mut random, 3_000),
        ];
        let shards =
            [0, 1].map(|at| gated_shard(directories[at].path(), &[vec![entries[at].clone()]]));
        let files = shards.each_ref().map(Shard::seed_file);
        let middle = random_bases(&mut random, 1_000);
        let query = [&entries[0][..1_000], &middle, &entries[1][..1_000]].concat();
        let seeder = Seeder::new(shards[0].manifest().parameters.scheme).unwrap();
        let plan = (&LookupPlan::full(1), LookupFilter::None);
        let (all, exact, made, _) = QueryKmers::all_lookups_filtered(&seeder, &query, false, plan);
        let plan = (plan.0, LookupFilter::AnyOverflow(&files));
        let (kept, kept_exact, kept_made, _) =
            QueryKmers::all_lookups_filtered(&seeder, &query, false, plan);
        assert_eq!((kept_exact, kept_made), (exact, made));
        let widths = seeder.widths();
        let counted = MadeLookups::of(all.iter().map(|lookup| lookup.0), widths);
        assert_eq!(made, counted);
        let allowed = |key| files.iter().any(|file| file.may_hold_key(key));
        let expected: Vec<(u64, u32)> = (all.iter().copied())
            .filter(|&(key, _)| allowed(key))
            .collect();
        assert_eq!(kept, expected);
        assert!(kept.len() < all.len());
        let main = |lookups: &[(u64, u32)]| {
            (lookups.iter())
                .filter(|lookup| !widths.is_overflow(lookup.0))
                .count()
        };
        assert_eq!(main(&kept), main(&all));
        let kept_keys: Vec<u64> = kept.iter().map(|lookup| lookup.0).collect();
        for (file, other) in [(files[0], files[1]), (files[1], files[0])] {
            let keys = all.iter().map(|lookup| lookup.0).collect();
            let held = held_seeds_filtered(file, keys).unwrap();
            assert!(held.iter().all(|(key, _)| kept_keys.contains(key)));
            let own = |&&(key, _): &&(u64, _)| widths.is_overflow(key) && !other.may_hold_key(key);
            assert!(held.iter().any(|held| own(&held)));
        }
    }

    /// All lookups made into one buffer are those made in pieces, and the bytes held at the peak
    /// of making them, the capacities of the buffer and of the pieces of a wave, stay within the
    /// bytes charged for them.
    #[test]
    fn one_buffer_peak() {
        let seeder = seeder();
        let query = random_bases(&mut rng(10), 20_000);
        let k = seeder.scheme().k;
        for (threads, full) in [(1, 0), (3, 1), (3, 2), (8, 2)] {
            let plan = LookupPlan::full(full);
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap();
            let (all, exact, peak) =
                pool.install(|| QueryKmers::all_lookups(&seeder, &query, false, &plan));
            let (scanned, kmers) = scanned(&seeder, &query, false);
            let (made, pieces) = make(
                &seeder,
                &scanned,
                (&plan, LookupFilter::None),
                0..query.len(),
            );
            assert_eq!(all, pieces);
            let counted = MadeLookups::of(all.iter().map(|lookup| lookup.0), seeder.widths());
            assert_eq!(counted, made);
            assert_eq!(exact, kmers);
            assert!(peak >= (all.capacity() * size_of::<(u64, u32)>()) as u64);
            let bound = lookup_bound(&plan, query.len() as u64, k);
            assert!(
                peak <= lookups_bytes(bound, threads, false),
                "{threads} {full}"
            );
        }
        // A filtered charge doubles the buffer, never the wave, and saturates.
        let entry = size_of::<(u64, u32)>() as u64;
        assert_eq!(
            lookups_bytes(10, 2, false),
            (10 + 2 * CHUNK_LOOKUPS) * entry
        );
        assert_eq!(lookups_bytes(10, 2, true), (20 + 2 * CHUNK_LOOKUPS) * entry);
        assert_eq!(lookups_bytes(10, 0, true), lookups_bytes(10, 1, true));
        assert_eq!(lookups_bytes(u64::MAX / 2 + 1, 1, true), u64::MAX);
        assert_eq!(lookups_bytes(u64::MAX, usize::MAX, false), u64::MAX);
    }

    /// A filtered buffer grows to the bound of the plan at most, also when every lookup passes
    /// the filter, and the bytes held at the peak of making it and those it keeps stay within
    /// the bytes charged for them.
    #[test]
    fn filtered_buffer_bounded() {
        let entry = random_bases(&mut rng(12), 20_000);
        let entries = [vec![entry.clone()]];
        // With k > w every lookup is main-tier and kept; with k <= w the gate drops most.
        let gated = Seeder::new(SeedScheme::for_window(21, 25)).unwrap();
        for (seeder, all_kept) in [(seeder(), true), (gated, false)] {
            let directory = tempfile::tempdir().unwrap();
            let shard = shard_with_scheme(directory.path(), &entries, seeder.scheme());
            let files = [shard.seed_file()];
            let k = seeder.scheme().k;
            for (threads, full) in [(1, 0), (3, 0), (3, 1), (8, 1)] {
                let plan = LookupPlan::full(full);
                let bound = lookup_bound(&plan, entry.len() as u64, k);
                let pool = rayon::ThreadPoolBuilder::new()
                    .num_threads(threads)
                    .build()
                    .unwrap();
                let filters = [
                    LookupFilter::None,
                    LookupFilter::Overflow(files[0]),
                    LookupFilter::AnyOverflow(&files),
                ];
                for filter in filters {
                    let filtered = !filter.keeps_all();
                    let charged = lookups_bytes(bound, threads, filtered);
                    let run = |limit| {
                        pool.install(|| {
                            lookup_waves(&seeder, &entry, false, (&plan, filter), limit)
                        })
                    };
                    let SharedBatch {
                        kept, made, peak, ..
                    } = run(charged).unwrap();
                    if all_kept && filtered {
                        assert!(run(lookups_bytes(bound / 2, threads, true)).is_none());
                    }
                    assert_eq!(kept.len() as u64 == made.all, all_kept || !filtered);
                    assert!(kept.capacity() as u64 <= bound, "{threads} {full}");
                    let retained = (kept.capacity() * size_of::<(u64, u32)>()) as u64;
                    assert!(retained <= peak && peak <= charged, "{threads} {full}");
                }
            }
        }
    }
}
