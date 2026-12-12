//! The query k-mers of one search, grouped by seed key, so each distinct k-mer is looked up once.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::seed_mismatches::LookupPlan;
use crate::index::SeedFile;
use crate::seeds::{KeyWidths, Seeder, find_non_acgt};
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
        keys.for_each(|key| made.count(key, widths));
        made
    }

    #[inline]
    fn count(&mut self, key: u64, widths: KeyWidths) {
        self.all += 1;
        self.main += u64::from(!widths.is_overflow(key));
    }

    fn add(&mut self, other: Self) {
        self.all += other.all;
        self.main += other.main;
    }
}

/// Inline filter applied as lookups are generated inside each chunk.
#[derive(Clone, Copy)]
pub(crate) enum LookupFilter<'a> {
    /// Keep every generated lookup.
    None,
    /// Drop overflow lookups rejected by the shard's overflow Bloom filter.
    Overflow(&'a SeedFile),
    /// Drop overflow lookups rejected by the overflow filters of all these shards.
    AnyOverflow(&'a [&'a SeedFile]),
    /// Keep only lookups whose seed key sets a bit in the batch `HeldBits` table.
    Held(&'a [u64], u32),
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
    pub(crate) fn filtered_with<E>(
        seeder: &Seeder,
        query: &[u8],
        circular: bool,
        (plan, filter): (&LookupPlan, LookupFilter<'_>),
        mut keep: impl FnMut(&mut Vec<(u64, u32)>) -> Result<(), E>,
    ) -> Result<Self, E> {
        let (scanned, exact) = scanned(seeder, query, circular);
        let per_position = lookups_per_position(seeder.scheme().k)[plan.level()];
        let batch = (BATCH_LOOKUPS / per_position).max(1) as usize;
        let (mut kmers, mut lookups) = (Vec::new(), MadeLookups::default());
        for first in (0..query.len()).step_by(batch) {
            let end = (first + batch).min(query.len());
            let (count, mut made) = make(seeder, &scanned, (plan, filter), first..end);
            lookups.add(count);
            keep(&mut made)?;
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
            lookup_waves(seeder, query, circular, (plan, LookupFilter::None));
        (all, exact, peak)
    }

    /// As `all_lookups`, keeping the lookups that `filter` allows, with the counts of all lookups
    /// made, kept or not, before the most bytes held. A filtered buffer starts empty and grows by
    /// the kept lookups only, to the bound of the plan at most.
    pub(crate) fn all_lookups_filtered(
        seeder: &Seeder,
        query: &[u8],
        circular: bool,
        (plan, filter): (&LookupPlan, LookupFilter<'_>),
    ) -> (Vec<(u64, u32)>, u64, MadeLookups, u64) {
        lookup_waves(seeder, query, circular, (plan, filter))
    }

    /// The number of lookups that `plan` makes on `query`, and the distinct seed keys of those
    /// that the overflow filter of `index` allows, ascending. Each chunk of lookups is turned
    /// into keys at once, so the lookups are never held together.
    pub fn made_keys(
        seeder: &Seeder,
        query: &[u8],
        circular: bool,
        (plan, index): (&LookupPlan, Option<&SeedFile>),
    ) -> (u64, Vec<u64>) {
        let (scanned, _) = scanned(seeder, query, circular);
        let chunk = chunk_positions(seeder, plan);
        let firsts: Vec<usize> = (0..query.len()).step_by(chunk).collect();
        let filter = index.map_or(LookupFilter::None, LookupFilter::Overflow);
        let pieces: Vec<(u64, Vec<u64>)> = (firsts.into_par_iter())
            .map(|start| {
                let positions = start..(start + chunk).min(query.len());
                let sink = chunk_lookups(seeder, &scanned, (plan, filter), positions);
                let made = sink.kept.iter();
                let mut keys: Vec<u64> = made.map(|&(key, _)| key).collect();
                keys.sort_unstable();
                keys.dedup();
                (sink.made.all, keys)
            })
            .collect();
        let count = pieces.iter().map(|(count, _)| count).sum();
        let mut keys: Vec<u64> = pieces.into_iter().flat_map(|(_, keys)| keys).collect();
        keys.par_sort_unstable();
        keys.dedup();
        (count, keys)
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
        kmers.par_sort_unstable();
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

/// The lookups of `plan` on `query` that `filter` allows, the query k-mers, the lookups made and
/// the most bytes held, made in waves of one chunk per thread. Only an unfiltered buffer is sized
/// for the bound of the plan at once; a filtered one grows to that bound at most.
fn lookup_waves(
    seeder: &Seeder,
    query: &[u8],
    circular: bool,
    (plan, filter): (&LookupPlan, LookupFilter<'_>),
) -> (Vec<(u64, u32)>, u64, MadeLookups, u64) {
    let (scanned, exact) = scanned(seeder, query, circular);
    let bound = lookup_bound(plan, query.len() as u64, seeder.scheme().k);
    let bound = usize::try_from(bound).unwrap_or(usize::MAX);
    let capacity = match filter {
        LookupFilter::None => bound,
        LookupFilter::Overflow(_) | LookupFilter::AnyOverflow(_) | LookupFilter::Held(_, _) => 0,
    };
    let mut all = Vec::with_capacity(capacity);
    let chunk = chunk_positions(seeder, plan);
    let firsts: Vec<usize> = (0..query.len()).step_by(chunk).collect();
    let (mut peak, mut made) = (0, MadeLookups::default());
    for wave in firsts.chunks(rayon::current_num_threads().max(1)) {
        let pieces: Vec<LookupSink<'_>> = (wave.par_iter())
            .map(|&start| {
                let positions = start..query.len().min(start + chunk);
                chunk_lookups(seeder, &scanned, (plan, filter), positions)
            })
            .collect();
        // The chunks of a wave may all reach their peaks at once.
        peak = peak.max(all.capacity() + pieces.iter().map(|sink| sink.peak).sum::<usize>());
        let mut held: usize = pieces.iter().map(|sink| sink.kept.capacity()).sum();
        for sink in pieces {
            let needed = all.len() + sink.kept.len();
            let before = all.capacity();
            // Doubling past half the bound could pass it, so the buffer takes the bound at once.
            if needed > before && needed > bound / 2 {
                all.reserve_exact(bound.saturating_sub(all.len()));
            }
            let piece = sink.kept.capacity();
            made.add(sink.made);
            all.extend(sink.kept);
            // A buffer that grows holds its old and its new allocation while it moves.
            let moving = if all.capacity() > before { before } else { 0 };
            peak = peak.max(all.capacity() + moving + held);
            held -= piece;
        }
    }
    let peak = peak.max(all.capacity()) * size_of::<(u64, u32)>();
    (all, exact, made, peak as u64)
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
    let pieces: Vec<LookupSink<'_>> = (firsts.into_par_iter())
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
fn chunk_lookups<'a>(
    seeder: &Seeder,
    scanned: &[u8],
    (plan, filter): (&LookupPlan, LookupFilter<'a>),
    positions: Range<usize>,
) -> LookupSink<'a> {
    let per_position = lookups_per_position(seeder.scheme().k)[plan.level()] as usize;
    let capacity = match filter {
        LookupFilter::None => positions.len() * per_position,
        LookupFilter::Overflow(_) | LookupFilter::AnyOverflow(_) | LookupFilter::Held(_, _) => 0,
    };
    let mut sink = LookupSink::new(filter, capacity, seeder.widths());
    let sampled = plan.are_sampled(positions.start as u64..positions.end as u64);
    for (position, sampled) in positions.zip(sampled) {
        let level = plan.full + usize::from(sampled);
        seeder.emit_lookups(&scanned[position..], level, plan.indels, |hash| {
            sink.push(hash, position as u32);
        });
    }
    sink.finish();
    sink
}

/// Lookups whose overflow filter block is prefetched before they are tested.
const FILTER_AHEAD: usize = 16;

/// The lookups of one chunk as they are made, applying `filter` inline to keep buffers small.
struct LookupSink<'a> {
    filter: LookupFilter<'a>,
    widths: KeyWidths,
    ring: [(u64, u32); FILTER_AHEAD],
    /// Where the oldest waiting lookup lies in `ring`, and how many wait.
    first: usize,
    waiting: usize,
    /// Lookups made, kept or not.
    made: MadeLookups,
    kept: Vec<(u64, u32)>,
    /// The most lookups that `kept` held at once, its old and new allocations while it moved.
    peak: usize,
}

impl<'a> LookupSink<'a> {
    fn new(filter: LookupFilter<'a>, capacity: usize, widths: KeyWidths) -> Self {
        Self {
            filter,
            widths,
            ring: [(0, 0); FILTER_AHEAD],
            first: 0,
            waiting: 0,
            made: MadeLookups::default(),
            kept: Vec::with_capacity(capacity),
            peak: capacity,
        }
    }

    /// Keeps a filtered lookup in `kept`, which grows by doubling, counting both allocations of
    /// each move.
    #[inline(always)]
    fn keep(&mut self, lookup: (u64, u32)) {
        if self.kept.len() == self.kept.capacity() {
            let before = self.kept.capacity();
            self.kept.reserve(1);
            self.peak = self.peak.max(before + self.kept.capacity());
        }
        self.kept.push(lookup);
    }

    #[inline]
    fn push(&mut self, hash: u64, position: u32) {
        self.made.count(hash, self.widths);
        match self.filter {
            LookupFilter::None => self.kept.push((hash, position)),
            LookupFilter::Held(words, shift) => {
                let slot = held_slot(hash, shift);
                if (words[(slot / 64) as usize] >> (slot % 64)) & 1 != 0 {
                    self.keep((hash, position));
                }
            }
            LookupFilter::Overflow(index) => {
                let prefetch = |key| index.prefetch_key(key);
                self.screen((hash, position), prefetch, |key| index.may_hold_key(key));
            }
            LookupFilter::AnyOverflow(files) => {
                let prefetch = |key| files.iter().for_each(|file| file.prefetch_key(key));
                self.screen((hash, position), prefetch, |key| any_holds(files, key));
            }
        }
    }

    /// Keeps a main-tier lookup at once; an overflow lookup waits in `ring` while its filter
    /// blocks are prefetched, and is kept when `allows` its seed key.
    #[inline(always)]
    fn screen(
        &mut self,
        (hash, position): (u64, u32),
        prefetch: impl Fn(u64),
        allows: impl Fn(u64) -> bool,
    ) {
        if !self.widths.is_overflow(hash) {
            self.keep((hash, position));
            return;
        }
        prefetch(hash);
        if self.waiting == FILTER_AHEAD {
            self.test(&allows);
        }
        self.ring[(self.first + self.waiting) % FILTER_AHEAD] = (hash, position);
        self.waiting += 1;
    }

    /// Tests the oldest waiting lookup, keeping it when `allows` its seed key.
    #[inline(always)]
    fn test(&mut self, allows: impl Fn(u64) -> bool) {
        let lookup = self.ring[self.first];
        if allows(lookup.0) {
            self.keep(lookup);
        }
        self.first = (self.first + 1) % FILTER_AHEAD;
        self.waiting -= 1;
    }

    /// Tests the lookups that still wait.
    fn finish(&mut self) {
        while self.waiting > 0 {
            match self.filter {
                LookupFilter::Overflow(index) => self.test(|key| index.may_hold_key(key)),
                LookupFilter::AnyOverflow(files) => self.test(|key| any_holds(files, key)),
                LookupFilter::None | LookupFilter::Held(_, _) => break,
            }
        }
        if !matches!(self.filter, LookupFilter::None) {
            let before = self.kept.capacity();
            self.kept.shrink_to_fit();
            if self.kept.capacity() != before {
                self.peak = self.peak.max(before + self.kept.capacity());
            }
        }
    }
}

/// The bit of the seed key `key` in a `HeldBits` table of `64 - shift` bits: the top bits of a
/// multiplicative hash of the whole key, so keys of any width and either tier spread evenly.
#[inline(always)]
pub(crate) fn held_slot(key: u64, shift: u32) -> u64 {
    key.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> shift
}

/// Whether the overflow filter of one of `files` allows the seed key `key`.
#[inline(always)]
fn any_holds(files: &[&SeedFile], key: u64) -> bool {
    files.iter().any(|file| file.may_hold_key(key))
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
    use crate::test_support::{gated_shard, random_bases, rng};

    fn seeder() -> Seeder {
        // The smallest k: its anchor is 7 + (9 - 7) mod 3 = 9 bases.
        Seeder::new(SeedScheme {
            min_entropy: 0.0,
            ..SeedScheme::for_window(9, 3)
        })
        .unwrap()
    }

    #[test]
    fn emitted_lookups_match() {
        let mut draws = rng(0x10_0c);
        for (k, w) in [(9, 3), (21, 10), (25, 10), (31, 10), (32, 7)] {
            for window in [w, 100] {
                if k == 32 && window == 100 {
                    continue;
                }
                let seeder = Seeder::new(SeedScheme::for_window(k, window)).unwrap();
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
        let (mut kept, kept_exact, kept_made, _) =
            QueryKmers::all_lookups_filtered(&seeder, &query, false, plan);
        // Main-tier lookups pass the waiting overflow ones, so the order differs.
        kept.sort_unstable();
        assert_eq!((kept_exact, kept_made), (exact, made));
        let widths = seeder.widths();
        let counted = MadeLookups::of(all.iter().map(|lookup| lookup.0), widths);
        assert_eq!(made, counted);
        let allowed = |key| files.iter().any(|file| file.may_hold_key(key));
        let mut expected: Vec<(u64, u32)> = (all.iter().copied())
            .filter(|&(key, _)| allowed(key))
            .collect();
        expected.sort_unstable();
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
        let directory = tempfile::tempdir().unwrap();
        let entry = random_bases(&mut rng(12), 20_000);
        let shard = gated_shard(directory.path(), &[vec![entry.clone()]]);
        let files = [shard.seed_file()];
        // With k > w every lookup is main-tier and kept; with k <= w the gate drops most.
        let gated = Seeder::new(shard.manifest().parameters.scheme).unwrap();
        for (seeder, all_kept) in [(seeder(), true), (gated, false)] {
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
                    let (kept, _, made, peak) = pool.install(|| {
                        QueryKmers::all_lookups_filtered(&seeder, &entry, false, (&plan, filter))
                    });
                    let filtered = !matches!(filter, LookupFilter::None);
                    let charged = lookups_bytes(bound, threads, filtered);
                    assert_eq!(kept.len() as u64 == made.all, all_kept || !filtered);
                    assert!(kept.capacity() as u64 <= bound, "{threads} {full}");
                    let retained = (kept.capacity() * size_of::<(u64, u32)>()) as u64;
                    assert!(retained <= peak && peak <= charged, "{threads} {full}");
                }
            }
        }
    }
}
