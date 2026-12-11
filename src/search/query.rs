//! The query k-mers of one search, grouped by hash, so each distinct k-mer is looked up once.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::seed_mismatches::LookupPlan;
use crate::index::{SeedFile, is_overflow_key, seed_key};
use crate::seeds::{Kmer, SeedScheme, Seeder};
use rayon::prelude::*;
use std::convert::Infallible;
use std::ops::Range;

/// One distinct query k-mer and where it occurs on the query.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct DistinctKmer {
    /// jamhash of the canonical k-mer, salted below the entropy limit, as the index stores it.
    pub hash: u64,
    /// Its starts on the query, as a range into `QueryKmers::positions`.
    positions: Range<u32>,
}

/// Lookups made, counting repeats, and those of them whose hash lies in the main tier.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub struct MadeLookups {
    /// Total lookups made, counting repeats.
    pub all: u64,
    /// Lookups whose index hash lies in the main tier.
    pub main: u64,
}

impl MadeLookups {
    /// The lookups of these hashes.
    pub fn of(hashes: impl Iterator<Item = u64>) -> Self {
        let mut made = Self::default();
        hashes.for_each(|hash| made.count(hash));
        made
    }

    #[inline]
    fn count(&mut self, hash: u64) {
        self.all += 1;
        self.main += u64::from(hash >> 60 == 0);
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
    /// Keep only lookups whose seed key sets a bit in the batch `HeldBits` table.
    Held(&'a [u64], u32),
}

/// The query k-mers of one query. On a circular query the k-mers over the end are included, so
/// every start from 0 to the query length minus 1 can hold a k-mer.
#[derive(Clone, Debug)]
pub struct QueryKmers {
    length: u64,
    scheme: SeedScheme,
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
    pub fn with_two_neighbours(seeder: &Seeder, query: &[u8], circular: bool) -> Self {
        Self::planned(seeder, query, circular, &LookupPlan::full(2))
    }

    /// As `with_two_neighbours`, adding every k-mer one indel and at most one substitution away.
    pub fn with_indel_neighbours(seeder: &Seeder, query: &[u8], circular: bool) -> Self {
        Self::planned(seeder, query, circular, &LookupPlan::full(3))
    }

    /// Hashes every k-mer of `query` with the lookups of `plan`: those of its full level at every
    /// query position, and those of the next level at its sampled positions.
    pub fn planned(seeder: &Seeder, query: &[u8], circular: bool, plan: &LookupPlan) -> Self {
        let keep = |_: &mut Vec<(u64, u32)>| Ok::<(), Infallible>(());
        let kept = Self::filtered(seeder, query, circular, (plan, None), keep);
        match kept {
            Ok(kmers) => kmers,
            Err(never) => match never {},
        }
    }

    /// As `planned`, making lookups in parallel position batches passed to `keep`, so only kept
    /// lookups stay in memory. With an `index`, lookups rejected by its overflow filter are
    /// dropped as they are made before `keep` runs.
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
    pub fn all_lookups(
        seeder: &Seeder,
        query: &[u8],
        circular: bool,
        plan: &LookupPlan,
    ) -> (Vec<(u64, u32)>, u64, u64) {
        let (scanned, exact) = scanned(seeder, query, circular);
        let bound = lookup_bound(plan, query.len() as u64, seeder.scheme().k);
        let mut all = Vec::with_capacity(usize::try_from(bound).unwrap_or(usize::MAX));
        let chunk = chunk_positions(seeder, plan);
        let firsts: Vec<usize> = (0..query.len()).step_by(chunk).collect();
        let mut peak = 0;
        for wave in firsts.chunks(rayon::current_num_threads().max(1)) {
            let pieces: Vec<Vec<(u64, u32)>> = (wave.par_iter())
                .map(|&start| {
                    let positions = start..query.len().min(start + chunk);
                    chunk_lookups(seeder, &scanned, (plan, LookupFilter::None), positions).kept
                })
                .collect();
            let held: usize = pieces.iter().map(Vec::capacity).sum();
            peak = peak.max(all.capacity() + held);
            for piece in pieces {
                all.extend(piece);
            }
        }
        let peak = peak.max(all.capacity()) * size_of::<(u64, u32)>();
        (all, exact, peak as u64)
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
                let mut keys: Vec<u64> = made.map(|&(hash, _)| seed_key(hash)).collect();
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
            scheme: seeder.scheme(),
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
        let expected = self.scheme.expected_in(self.kmers as f64, self.density);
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

/// The query with the first k - 1 bases appended when it is circular, and its query k-mers.
fn scanned(seeder: &Seeder, query: &[u8], circular: bool) -> (Vec<u8>, u64) {
    let k = usize::from(seeder.scheme().k);
    let mut scanned = query.to_vec();
    if circular {
        scanned.extend_from_slice(&query[..(k - 1).min(query.len())]);
    }
    let mut exact = 0;
    seeder.query_kmers(&scanned, |kmer| {
        exact += u64::from(kmer.position < query.len() as u64);
    });
    (scanned, exact)
}

/// The number of lookups of `plan` at the query positions `positions`, made in parallel chunks,
/// and those of them that the overflow filter of `index` allows.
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

/// The lookups of `plan` at the query positions `positions` that the overflow filter of `index`
/// allows. Without an index they go into a buffer of the most they make.
fn chunk_lookups<'a>(
    seeder: &Seeder,
    scanned: &[u8],
    (plan, filter): (&LookupPlan, LookupFilter<'a>),
    positions: Range<usize>,
) -> LookupSink<'a> {
    let per_position = lookups_per_position(seeder.scheme().k)[plan.level()] as usize;
    let capacity = match filter {
        LookupFilter::None => positions.len() * per_position,
        LookupFilter::Overflow(_) | LookupFilter::Held(_, _) => 0,
    };
    let mut sink = LookupSink::new(filter, capacity);
    let sampled = plan.are_sampled(positions.start as u64..positions.end as u64);
    for (position, sampled) in positions.zip(sampled) {
        lookups_at(seeder, scanned, plan, (position, sampled), &mut sink);
    }
    sink.finish();
    sink
}

/// Lookups whose overflow filter block is prefetched before they are tested.
const FILTER_AHEAD: usize = 16;

/// The lookups of one chunk as they are made, applying `filter` inline to keep buffers small.
struct LookupSink<'a> {
    filter: LookupFilter<'a>,
    ring: [(u64, u32); FILTER_AHEAD],
    /// Where the oldest waiting lookup lies in `ring`, and how many wait.
    first: usize,
    waiting: usize,
    /// Lookups made, kept or not.
    made: MadeLookups,
    kept: Vec<(u64, u32)>,
}

impl<'a> LookupSink<'a> {
    fn new(filter: LookupFilter<'a>, capacity: usize) -> Self {
        Self {
            filter,
            ring: [(0, 0); FILTER_AHEAD],
            first: 0,
            waiting: 0,
            made: MadeLookups::default(),
            kept: Vec::with_capacity(capacity),
        }
    }

    #[inline]
    fn push(&mut self, hash: u64, position: u32) {
        self.made.count(hash);
        match self.filter {
            LookupFilter::None => self.kept.push((hash, position)),
            LookupFilter::Held(words, shift) => {
                let slot = seed_key(hash) >> shift;
                if (words[(slot / 64) as usize] >> (slot % 64)) & 1 != 0 {
                    self.kept.push((hash, position));
                }
            }
            LookupFilter::Overflow(index) => {
                let key = seed_key(hash);
                if !is_overflow_key(key) {
                    self.kept.push((hash, position));
                    return;
                }
                index.prefetch_key(key);
                if self.waiting == FILTER_AHEAD {
                    self.test(index);
                }
                self.ring[(self.first + self.waiting) % FILTER_AHEAD] = (hash, position);
                self.waiting += 1;
            }
        }
    }

    /// Tests the oldest waiting lookup against the overflow filter.
    #[inline]
    fn test(&mut self, index: &SeedFile) {
        let lookup = self.ring[self.first];
        if index.may_hold_key(seed_key(lookup.0)) {
            self.kept.push(lookup);
        }
        self.first = (self.first + 1) % FILTER_AHEAD;
        self.waiting -= 1;
    }

    /// Tests the lookups that still wait.
    fn finish(&mut self) {
        if let LookupFilter::Overflow(index) = self.filter {
            while self.waiting > 0 {
                self.test(index);
            }
        }
        if !matches!(self.filter, LookupFilter::None) {
            self.kept.shrink_to_fit();
        }
    }
}

/// The most bytes that `QueryKmers::all_lookups` holds for `lookups` lookups (a bound of the
/// plan) on `threads` threads: the buffer of the lookups and one chunk for each thread.
pub fn lookups_bytes(lookups: u64, threads: usize) -> u64 {
    let wave = CHUNK_LOOKUPS.saturating_mul(threads.max(1) as u64);
    lookups
        .saturating_add(wave)
        .saturating_mul(size_of::<(u64, u32)>() as u64)
}

/// Adds to `made` the lookups that `plan` makes at query position `position` (with whether it is
/// sampled), each on the bases from there alone
/// (k, or k + 1 for the indel lookups, fewer at the end), so a position gets exactly the lookups
/// that enumerating the whole query gives it. An indel lookup also starts at the last k - 1 bases.
fn lookups_at(
    seeder: &Seeder,
    scanned: &[u8],
    plan: &LookupPlan,
    (position, sampled): (usize, bool),
    made: &mut LookupSink<'_>,
) {
    let k = usize::from(seeder.scheme().k);
    let bases = &scanned[position..(position + k + 1).min(scanned.len())];
    let level = plan.full + usize::from(sampled);
    let mut push = |kmer: Kmer| {
        if kmer.position == 0 {
            made.push(kmer.hash, position as u32);
        }
    };
    if bases.len() >= k {
        seeder.query_kmers(&bases[..k], &mut push);
        if level >= 1 {
            seeder.query_neighbours(&bases[..k], &mut push);
        }
        if level >= 2 {
            seeder.query_neighbours_two(&bases[..k], &mut push);
        }
    }
    if level >= 2 && plan.indels {
        seeder.query_neighbours_indel_at(bases, true, &mut push);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::seeds::SeedScheme;
    use crate::test_support::{random_bases, rng};

    fn seeder() -> Seeder {
        Seeder::new(SeedScheme {
            k: 5,
            w: 3,
            min_entropy: 0.0,
            ..SeedScheme::default()
        })
        .unwrap()
    }

    #[test]
    fn repeats_share_kmer() {
        let query = b"ACGTTGCAACGTTGCA";
        let kmers = QueryKmers::new(&seeder(), query, false);
        assert_eq!(kmers.kmers(), 12);
        let all: Vec<u32> = (0..kmers.distinct().len() as u32).collect();
        assert_eq!(kmers.sorted_positions(&all), (0..12).collect::<Vec<_>>());
        let first = (0..kmers.distinct().len() as u32)
            .find(|&seed| kmers.positions(seed).contains(&0))
            .unwrap();
        assert_eq!(kmers.positions(first), &[0, 7, 8]);
    }

    #[test]
    fn circular_kmers_wrap() {
        let query = b"ACGTTGCAAGGT";
        let linear = QueryKmers::new(&seeder(), query, false);
        let circular = QueryKmers::new(&seeder(), query, true);
        assert_eq!(linear.kmers(), 8);
        assert_eq!(circular.kmers(), 12);
        let all: Vec<u32> = (0..circular.distinct().len() as u32).collect();
        assert_eq!(circular.sorted_positions(&all), (0..12).collect::<Vec<_>>());
    }

    #[test]
    fn unknown_bases_skipped() {
        let query = b"ACGTTNGCAAGGT";
        let kmers = QueryKmers::new(&seeder(), query, false);
        let all: Vec<u32> = (0..kmers.distinct().len() as u32).collect();
        assert_eq!(kmers.sorted_positions(&all), vec![0, 6, 7, 8]);
    }

    #[test]
    fn shared_starts_once() {
        let query = b"ACGTTGCAAGGTCATG";
        let kmers = QueryKmers::with_neighbours(&seeder(), query, false);
        let all: Vec<u32> = (0..kmers.distinct().len() as u32).collect();
        let total: usize = all.iter().map(|&seed| kmers.positions(seed).len()).sum();
        assert!(total > kmers.kmers() as usize);
        assert_eq!(kmers.sorted_positions(&all), (0..12).collect::<Vec<_>>());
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
            k: 15,
            w: 10,
            min_entropy: 0.0,
            ..SeedScheme::default()
        })
        .unwrap();
        let query = random_bases(&mut rng(4), 40);
        let mut removed = Vec::new();
        wide.query_kmers(&[&query[..7], &query[8..16]].concat(), |kmer| {
            removed.push(kmer.hash)
        });
        let kmers = QueryKmers::with_indel_neighbours(&wide, &query, false);
        assert!(kmers.distinct().iter().any(|kmer| kmer.hash == removed[0]));
        // Two neighbours are substitutions only: 1 + 15 + 90 lookups per k-mer of 5 bases.
        let long = random_bases(&mut rng(3), 1200);
        let two = QueryKmers::with_two_neighbours(&seeder, &long, false);
        assert_eq!(pairs(&two), 1196 * 106);
        let indel = QueryKmers::with_indel_neighbours(&seeder, &long, false);
        assert!(pairs(&indel) > 1196 * 106);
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
            starts: 296,
            indels: true,
            proven: false,
            expected_hits: 0.0,
        };
        // A share near half that samples position 296, which holds only k - 1 bases.
        while !plan.is_sampled(296) {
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
        assert!(planned.iter().any(|&(at, _)| at == 296));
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
                starts: 1_996,
                indels,
                proven: false,
                expected_hits: 0.0,
            };
            let all = QueryKmers::planned(&seeder, &query, false, &plan);
            let k = seeder.scheme().k;
            assert!(lookup_bound(&plan, 2_000, k) >= all.lookups(), "{plan:?}");
            let (count, keys) = QueryKmers::made_keys(&seeder, &query, false, (&plan, None));
            assert_eq!(count, all.lookups());
            let mut expected: Vec<u64> = (all.distinct().iter())
                .map(|kmer| seed_key(kmer.hash))
                .collect();
            expected.sort_unstable();
            expected.dedup();
            assert_eq!(keys, expected);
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
            let (made, pieces) =
                make(&seeder, &scanned, (&plan, LookupFilter::None), 0..query.len());
            assert_eq!(all, pieces);
            assert_eq!(MadeLookups::of(all.iter().map(|lookup| lookup.0)), made);
            assert_eq!(exact, kmers);
            assert!(peak >= (all.capacity() * size_of::<(u64, u32)>()) as u64);
            let bound = lookup_bound(&plan, query.len() as u64, k);
            assert!(peak <= lookups_bytes(bound, threads), "{threads} {full}");
        }
    }
}
