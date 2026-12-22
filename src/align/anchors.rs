//! Exact anchors between the query and an alignment window, found through the query table.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

// Every `stride`-th window position is looked up, so an identical stretch of a + stride - 1
// bases always gives an anchor. A circular query also holds the k-mers across its origin.

use super::chains::{ChainConfig, packed_word};
use super::{AlignmentError, Strand};
use crate::seeds::{base_code, complement, kmers, reverse_code};
use jamhash::jamhash_u64;
use rayon::prelude::*;
use std::ops::Range;
use std::sync::atomic::{AtomicU64, Ordering};

/// Monotonic identifier distinguishing every `QueryTable` instance for chain-alignment caching.
static NEXT_TABLE_ID: AtomicU64 = AtomicU64::new(1);

fn next_table_id() -> u64 {
    NEXT_TABLE_ID.fetch_add(1, Ordering::Relaxed)
}

/// How anchors are found.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AnchorConfig {
    /// The anchor length a.
    pub a: u8,
    /// Window positions looked up: every `stride`-th, a power of two.
    pub stride: u8,
    /// Query k-mers whose base entropy (bits) is lower give no anchors; dense walks cover them.
    pub min_entropy: f64,
}

impl Default for AnchorConfig {
    fn default() -> Self {
        Self {
            a: 15,
            stride: 4,
            min_entropy: 1.0,
        }
    }
}

impl AnchorConfig {
    /// Checks a (8 to 31), a power-of-two stride and a finite entropy limit.
    pub fn validate(self) -> Result<(), AlignmentError> {
        if !(8..=31).contains(&self.a)
            || self.stride == 0
            || !self.stride.is_power_of_two()
            || !self.min_entropy.is_finite()
        {
            return Err(AlignmentError::InvalidAnchorConfig);
        }
        Ok(())
    }
}

/// A shared k-mer. `contig` is the oriented window position: the k-mer start in the window for
/// the forward strand, and in the reverse complement of the window for the reverse strand.
#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
pub struct Anchor {
    /// The contig strand of the match.
    pub strand: Strand,
    /// The oriented window position.
    pub contig: u32,
    /// The query position.
    pub query: u32,
}

/// Queries of at most this many bases align chains of a single anchor: a short or low-identity
/// copy may hold fewer than three anchors, and the alignments of a short query are cheap.
pub(crate) const SINGLE_ANCHOR_BASES: u32 = 1_000;

/// Reusable buffers for building [`QueryTable`] across consecutive batches without repeating
/// oversize `mmap`/`munmap` allocations and minor page faults.
#[derive(Default)]
pub struct TableScratch {
    kept: Vec<KmerPair>,
    slots: Vec<Slot>,
    filter: Vec<u64>,
    occurrences: Vec<u32>,
    left: Vec<u8>,
    scanned: Vec<u8>,
    spacers: Vec<(u32, u32)>,
}

/// Largest slot-table capacity retained in `TableScratch` (4 Mi slots = 64 MiB).
const MAX_RECYCLED_SLOTS: usize = 4 << 20;

/// Every k-mer of the query on both strands, stored once under the smaller of its 2-bit code and
/// that of its reverse complement. The forward occurrences of a k-mer come first, ordered by the
/// code of the query base before them (4 for none or another byte), then its reverse occurrences.
pub struct QueryTable {
    pub(crate) silent_runs: Option<(u64, u64)>,
    table_id: u64,
    query_clean: bool,
    anchors: AnchorConfig,
    chains: ChainConfig,
    query_length: u32,
    circular: bool,
    period: Option<usize>,
    slots: Vec<Slot>,
    /// One bit for each key read on either strand, so that most window k-mers that the query lacks
    /// are rejected without a slot key or a probe into `slots`. It never rejects a key of the table.
    filter: Vec<u64>,
    /// The most occurrences of any one k-mer.
    max_occurrences: usize,
    /// The occurrences of keys seen more than once. A key seen once keeps its occurrence and
    /// left code in its slot.
    occurrences: Vec<u32>,
    /// For each occurrence: the code of the base before a forward occurrence, 5 for a reverse one.
    left: Vec<u8>,
    query: Vec<u8>,
    /// Maximal runs of >= 16 unknown bases in `query`, sorted and disjoint.
    spacers: Vec<(u32, u32)>,
    /// Set for the table of the k-mers below the entropy limit, which holds no k-mer that
    /// reaches it on either strand.
    pub(super) below: Option<EntropyLimit>,
}

impl QueryTable {
    /// The table of the query k-mers that pass the entropy limit.
    #[cfg(test)]
    pub fn new(
        query: &[u8],
        circular: bool,
        anchors: AnchorConfig,
        chains: ChainConfig,
    ) -> Result<Self, AlignmentError> {
        Ok(Self::split_optional(query, circular, anchors, chains, false)?.0)
    }

    /// The table of the query k-mers that pass the entropy limit, and the table of the k-mers
    /// below it, all left to dense walks, from one scan of the query. Short conserved blocks of
    /// the second can rebuild a longer copy across a clustered difference.
    pub fn split(
        query: &[u8],
        circular: bool,
        anchors: AnchorConfig,
        chains: ChainConfig,
    ) -> Result<(Self, Self), AlignmentError> {
        if rayon::current_thread_index().is_none() {
            return Self::split_serial(query, circular, anchors, chains);
        }
        let (shape, passes, scanned, kept, low) =
            scan_pairs(query, circular, anchors, chains, true, true)?;
        let low_scanned = scanned.clone();
        Ok(rayon::join(
            || shape.table(kept, scanned, None),
            || shape.table(low, low_scanned, Some(passes)),
        ))
    }

    /// As [`Self::split`], without entering Rayon so callers holding a lock in a Rayon pool
    /// cannot self-deadlock through work stealing.
    pub fn split_serial(
        query: &[u8],
        circular: bool,
        anchors: AnchorConfig,
        chains: ChainConfig,
    ) -> Result<(Self, Self), AlignmentError> {
        let (shape, passes, scanned, kept, low) =
            scan_pairs(query, circular, anchors, chains, true, false)?;
        let low_scanned = scanned.clone();
        Ok((
            shape.table(kept, scanned, None),
            shape.table(low, low_scanned, Some(passes)),
        ))
    }

    /// The table of the query k-mers that pass the entropy limit, and optionally the table of the
    /// k-mers below it when `build_low` is true. When `build_low` is false, low-complexity k-mers
    /// are skipped during scanning and no second table is allocated or sorted.
    pub fn split_optional(
        query: &[u8],
        circular: bool,
        anchors: AnchorConfig,
        chains: ChainConfig,
        build_low: bool,
    ) -> Result<(Self, Option<Self>), AlignmentError> {
        if build_low {
            let (table, low) = Self::split(query, circular, anchors, chains)?;
            return Ok((table, Some(low)));
        }
        let parallel = rayon::current_thread_index().is_some();
        let (shape, _, scanned, kept, _) =
            scan_pairs(query, circular, anchors, chains, false, parallel)?;
        Ok((shape.table(kept, scanned, None), None))
    }

    /// Builds the main table (and optional low-complexity table) reusing `scratch` buffers.
    pub(crate) fn build_into(
        query: &[u8],
        circular: bool,
        anchors: AnchorConfig,
        chains: ChainConfig,
        build_low: bool,
        parallel: bool,
        scratch: &mut TableScratch,
    ) -> Result<(Self, Option<Self>), AlignmentError> {
        let parallel = parallel && rayon::current_thread_index().is_some();
        if build_low {
            let (mut table, mut low) = if parallel {
                Self::split(query, circular, anchors, chains)?
            } else {
                Self::split_serial(query, circular, anchors, chains)?
            };
            table.query.make_ascii_uppercase();
            table.query_clean = super::known_bases(table.query());
            low.query.make_ascii_uppercase();
            low.query_clean = super::known_bases(low.query());
            return Ok((table, Some(low)));
        }
        let shape = scan_into_kept(query, circular, anchors, chains, parallel, scratch)?;
        let table = shape.table_from_scratch(scratch);
        Ok((table, None))
    }

    /// Returns this table's heap buffers to `scratch` for reuse by the next batch.
    pub(crate) fn recycle(self, scratch: &mut TableScratch) {
        if self.slots.capacity() <= MAX_RECYCLED_SLOTS {
            scratch.slots = self.slots;
            scratch.filter = self.filter;
            scratch.occurrences = self.occurrences;
            scratch.left = self.left;
            scratch.scanned = self.query;
            scratch.spacers = self.spacers;
        }
    }

    /// The occurrences of `key`: query positions, with `REVERSE` set for the reverse strand.
    #[cfg(test)]
    fn get(&self, key: u64) -> Vec<u32> {
        self.entries(key)
            .pairs()
            .map(|(position, _)| position)
            .collect()
    }

    #[inline(always)]
    pub(crate) fn has_kmer(&self, key: u64) -> bool {
        self.multiplicity(key) > 0
    }

    /// The first occurrence is forward if this orientation passed the entropy test.
    pub(crate) fn has_forward(&self, key: u64) -> bool {
        let first = match self.entries(key) {
            Entries::One(position, _) => Some(position),
            Entries::Run(positions, _) => positions.first().copied(),
        };
        first.is_some_and(|position| position & REVERSE == 0)
    }

    /// Both strands contribute positions. A palindrome occurs twice at the same position.
    pub(crate) fn kmer_span(&self, key: u64) -> Option<(u32, u32, usize)> {
        let (positions, codes) = match self.entries(key) {
            Entries::One(position, _) => {
                let position = position & !REVERSE;
                return Some((position, position, 1));
            }
            Entries::Run(positions, codes) => (positions, codes),
        };
        if positions.is_empty() {
            return None;
        }
        let (mut first, mut last) = (u32::MAX, 0);
        // Each preceding-base group is sorted. Long repeats need only its two endpoints.
        let mut start = 0;
        while start < positions.len() {
            let code = codes[start];
            let end = start + 1 + codes[start + 1..].partition_point(|&next| next == code);
            first = first.min(positions[start] & !REVERSE);
            last = last.max(positions[end - 1] & !REVERSE);
            start = end;
        }
        Some((first, last, positions.len()))
    }

    /// Opposite orientations can round to different sides of an entropy threshold.
    pub(crate) fn combined_maximum(&self, low: &Self) -> usize {
        low.slots
            .iter()
            .filter(|slot| slot.key != EMPTY)
            .fold(self.max_occurrences, |maximum, slot| {
                maximum.max(slot.len() + self.multiplicity(slot.key))
            })
    }

    /// Whether the Bloom-like bit filter accepts `key`.
    #[inline(always)]
    pub(super) fn filter_may_hold(&self, key: u64) -> bool {
        let (hash, words) = (filter_hash(key), self.filter.len());
        let word = self.filter[filter_word(hash, words) & (words - 1)];
        let mask = filter_mask(hash);
        (word & mask) == mask
    }

    /// The first position of `starts`, or one a multiple of four later, from which the filter may
    /// hold one of the four k-mers that start in its byte of `packed`, else one past the range.
    /// `mask` covers a k-mer that a word holds from any of the four.
    pub(super) fn next_held(&self, packed: &[u8], starts: Range<usize>, mask: u64) -> usize {
        let mut first = starts.start;
        #[cfg(target_arch = "x86_64")]
        if std::arch::is_x86_feature_detected!("avx2") {
            // SAFETY: AVX2 was detected.
            let (next, held) = unsafe { self.next_held_avx2(packed, starts.clone(), mask) };
            if held {
                return next;
            }
            first = next;
        }
        while first < starts.end {
            let word = packed_word(packed, first);
            let held = |lane: usize| self.filter_may_hold(!(word >> (2 * lane)) & mask);
            if held(0) | held(1) | held(2) | held(3) {
                break;
            }
            first += 4;
        }
        first
    }

    /// As `next_held` while whole words follow, else where it stopped and false.
    /// # Safety
    /// The processor must have AVX2.
    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    unsafe fn next_held_avx2(
        &self,
        packed: &[u8],
        starts: Range<usize>,
        mask: u64,
    ) -> (usize, bool) {
        use std::arch::x86_64::*;
        let words = self.filter.len();
        let place = _mm_cvtsi32_si128(64 - words.trailing_zeros() as i32);
        let (low, high) = (FILTER_FACTOR as u32, FILTER_FACTOR >> 32);
        let (low, high) = (
            _mm256_set1_epi64x(low.into()),
            _mm256_set1_epi64x(high as i64),
        );
        let (mask, six) = (_mm256_set1_epi64x(mask as i64), _mm256_set1_epi64x(63));
        let (lanes, one) = (_mm256_set_epi64x(6, 4, 2, 0), _mm256_set1_epi64x(1));
        let mut first = starts.start;
        while first < starts.end
            && let Some(word) = packed[first / 4..].first_chunk()
        {
            let word = _mm256_set1_epi64x(i64::from_le_bytes(*word));
            let kmers = _mm256_andnot_si256(_mm256_srlv_epi64(word, lanes), mask);
            // The product with `FILTER_FACTOR` modulo 2^64, from 32-bit halves.
            let crossed = _mm256_add_epi64(
                _mm256_mul_epu32(kmers, high),
                _mm256_mul_epu32(_mm256_srli_epi64::<32>(kmers), low),
            );
            let product = _mm256_mul_epu32(kmers, low);
            let hash = _mm256_add_epi64(product, _mm256_slli_epi64::<32>(crossed));
            let bit = |from: __m256i| _mm256_sllv_epi64(one, _mm256_and_si256(from, six));
            let wanted = _mm256_or_si256(
                _mm256_or_si256(
                    bit(_mm256_srli_epi64::<24>(hash)),
                    bit(_mm256_srli_epi64::<30>(hash)),
                ),
                bit(_mm256_srli_epi64::<36>(hash)),
            );
            let index = _mm256_srl_epi64(hash, place);
            // SAFETY: `place` leaves as many bits of a hash as number the words of the filter.
            let found = unsafe { _mm256_i64gather_epi64::<8>(self.filter.as_ptr().cast(), index) };
            let lacks = _mm256_andnot_si256(found, wanted);
            let held = _mm256_cmpeq_epi64(lacks, _mm256_setzero_si256());
            if _mm256_testz_si256(held, held) == 0 {
                return (first, true);
            }
            first += 4;
        }
        (first, false)
    }

    /// The slot key of `key`, the smaller of it and its reverse complement, and whether `key`
    /// reads that slot key on the other strand.
    #[inline(always)]
    fn slot_key(&self, key: u64) -> (u64, bool) {
        let reverse = reverse_code(key, usize::from(self.anchors.a));
        if reverse < key {
            (reverse, true)
        } else {
            (key, false)
        }
    }

    /// The occurrences of the slot key `key`, read on the other strand when `flip`, probing
    /// `self.slots` with `hash`.
    #[inline(always)]
    fn slot_entries(&self, key: u64, flip: bool, hash: u64) -> Entries<'_> {
        let mask = self.slots.len() - 1;
        let mut slot = home_slot(hash, self.slots.len());
        loop {
            let found = &self.slots[slot];
            if found.key == key {
                if found.count >= INLINE {
                    let position = found.start & !REVERSE;
                    return if (found.start & REVERSE != 0) == flip {
                        Entries::One(position, (found.count - INLINE) as u8)
                    } else {
                        Entries::One(position | REVERSE, 5)
                    };
                }
                let count = found.count as usize;
                let start = found.start as usize + if flip { count } else { 0 };
                let range = start..start + count;
                return Entries::Run(&self.occurrences[range.clone()], &self.left[range]);
            }
            if found.key == EMPTY {
                return Entries::NONE;
            }
            slot = (slot + 1) & mask;
        }
    }

    /// The occurrences of `key` and their left codes, empty when the query lacks it.
    fn entries(&self, key: u64) -> Entries<'_> {
        if !self.filter_may_hold(key) {
            return Entries::NONE;
        }
        let (key, flip, hash) = self.slot_hash(key);
        self.slot_entries(key, flip, hash)
    }

    /// The slot key of `key` with its hash.
    #[inline(always)]
    fn slot_hash(&self, key: u64) -> (u64, bool, u64) {
        let (slot, flip) = self.slot_key(key);
        (slot, flip, jamhash_u64(slot))
    }

    /// The table without its entropy limit, so every window k-mer is looked up.
    #[cfg(test)]
    pub(super) fn without_limit(mut self) -> Self {
        self.below = None;
        self
    }

    /// Slot probe after `filter_may_hold` succeeds, kept out of line to keep hot loops compact.
    #[cold]
    #[inline(never)]
    pub(super) fn multiplicity_slow(&self, key: u64) -> usize {
        let (slot_key, flip, slot_hash) = self.slot_hash(key);
        self.slot_entries(slot_key, flip, slot_hash).len()
    }

    /// Occurrences of `key` on both strands.
    #[inline(always)]
    pub(super) fn multiplicity(&self, key: u64) -> usize {
        if !self.filter_may_hold(key) {
            return 0;
        }
        self.multiplicity_slow(key)
    }

    /// Forward query positions of `key` that do not follow a base of code `left`, when `key` has
    /// more than `above` query occurrences across both strands. Uses a single table probe and
    /// computes `left` lazily only on hits.
    pub(super) fn match_starts_above(
        &self,
        key: u64,
        above: usize,
        left: impl FnOnce() -> u8,
    ) -> Option<impl Iterator<Item = u32> + '_> {
        let entries = self.entries(key);
        if entries.len() <= above {
            return None;
        }
        let left = left();
        let (occurrences, codes, one) = match entries {
            Entries::One(position, code) => {
                let starts = position & REVERSE == 0 && (left >= 4 || code != left);
                (&[][..], &[][..], starts.then_some(position))
            }
            Entries::Run(occurrences, codes) => (occurrences, codes, None),
        };
        let forward = codes.partition_point(|code| *code < 5);
        let (low, high) = if left < 4 {
            (
                codes.partition_point(|code| *code < left),
                codes.partition_point(|code| *code <= left),
            )
        } else {
            (forward, forward)
        };
        Some(
            occurrences[..low]
                .iter()
                .chain(&occurrences[high..forward])
                .copied()
                .chain(one),
        )
    }

    /// The query as scanned: for a circular query, followed by its first a - 1 bases.
    pub(super) fn scanned(&self) -> &[u8] {
        &self.query
    }

    /// Appends `span` query bases from `start` on to `bases`; on a circular query they run on
    /// over the origin.
    pub(super) fn copy_bases(
        &self,
        start: u64,
        span: u64,
        bases: &mut Vec<u8>,
    ) -> Result<(), AlignmentError> {
        let query = self.query();
        let (start, span) = (start as usize, span as usize);
        if !self.circular {
            let piece = query.get(start..start + span);
            bases.extend_from_slice(piece.ok_or(AlignmentError::EndpointOutsideWindow)?);
            return Ok(());
        }
        if query.is_empty() {
            return Err(AlignmentError::EmptyQuery);
        }
        let (mut position, mut left) = (start % query.len(), span);
        while left > 0 {
            let count = left.min(query.len() - position);
            bases.extend_from_slice(&query[position..position + count]);
            (position, left) = (0, left - count);
        }
        Ok(())
    }

    /// The query bases, without the bases a circular query repeats.
    pub fn query(&self) -> &[u8] {
        &self.query[..self.query_length as usize]
    }

    /// Unique identifier of this query table instance.
    pub(in crate::align) fn table_id(&self) -> u64 {
        self.table_id
    }

    /// Whether every base of `self.query()` is an upper-case `A`, `C`, `G`, or `T`.
    pub(in crate::align) fn query_clean(&self) -> bool {
        self.query_clean
    }

    /// Spacer-delimited piece `(piece_start, piece_end)` strictly containing `[start, end)`,
    /// returning `None` if no spacers exist or a spacer overlaps `[start, end)`.
    pub(in crate::align) fn piece_bounds(&self, start: u64, end: u64) -> Option<(u64, u64)> {
        if self.spacers.is_empty() || start >= end {
            return None;
        }
        let idx = self
            .spacers
            .partition_point(|&(_, sp_end)| u64::from(sp_end) <= start);
        if idx < self.spacers.len() && u64::from(self.spacers[idx].0) < end {
            return None;
        }
        let lo = if idx > 0 {
            u64::from(self.spacers[idx - 1].1)
        } else {
            0
        };
        let hi = if idx < self.spacers.len() {
            u64::from(self.spacers[idx].0)
        } else {
            u64::from(self.query_length)
        };
        Some((lo, hi))
    }

    /// The number of query bases.
    pub fn query_length(&self) -> u32 {
        self.query_length
    }

    /// Whether the query is circular.
    pub fn circular(&self) -> bool {
        self.circular
    }

    /// Whether the query is a pure repeat of period at most `a`.
    pub fn is_periodic(&self) -> bool {
        self.period.is_some()
    }

    /// The anchor settings the table was built with.
    pub fn anchors(&self) -> AnchorConfig {
        self.anchors
    }

    /// The fewest anchors of a chain: one for a query of at most `SINGLE_ANCHOR_BASES`, else
    /// the chaining limit.
    pub fn fewest_anchors(&self) -> u32 {
        if self.query_length <= SINGLE_ANCHOR_BASES {
            1
        } else {
            self.chains.min_anchors
        }
    }

    /// The chaining limits the table was built with.
    pub fn chains(&self) -> ChainConfig {
        self.chains
    }

    /// The most occurrences of any one k-mer.
    pub fn max_occurrences(&self) -> usize {
        self.max_occurrences
    }

    /// When the query is a repeat of a period of at most a bases and `window` is a copy of the
    /// same repeat: the period and, per strand, the diagonal of one exact copy.
    pub(super) fn periodic_pair(&self, window: &[u8]) -> Option<Periodic> {
        if self.max_occurrences == 0 || self.query.is_empty() || window.is_empty() {
            return None;
        }
        let period = self.period?;
        let query = self.query();
        if window.iter().any(|base| base_code(*base).is_none()) {
            return None;
        }
        let mut phases = Vec::new();
        for strand in [Strand::Forward, Strand::Reverse] {
            let base = |at: usize| {
                if strand.is_reverse() {
                    complement(window[window.len() - 1 - at]).to_ascii_uppercase()
                } else {
                    window[at].to_ascii_uppercase()
                }
            };
            for shift in 0..period {
                if (0..window.len())
                    .all(|at| base(at) == query[(at + shift) % period].to_ascii_uppercase())
                {
                    let diagonal = -(shift as i64);
                    phases.push(Phase { strand, diagonal });
                    break;
                }
            }
        }
        (!phases.is_empty()).then_some(Periodic { period, phases })
    }
}

/// Appends the anchors of `window`, sorted by strand, contig and query position. K-mers with
/// more than `above` query occurrences give none, when it is set; `expected` anchors are
/// reserved first.
pub(super) fn find_anchors(
    table: &QueryTable,
    window: &[u8],
    anchors: &mut Vec<Anchor>,
    above: Option<usize>,
    expected: usize,
) {
    let _ = find_anchors_range(
        table,
        window,
        0,
        window.len(),
        anchors,
        above,
        expected,
        usize::MAX,
    );
}

/// Appends sorted anchors of `subslice` in full-window coordinates, stopping before exceeding
/// `max_anchors`. Returns `false` if `window_len` overflows `u32`, bounds fail, or the cap hits.
pub(crate) fn find_subslice_anchors(
    table: &QueryTable,
    subslice: &[u8],
    base_offset: usize,
    window_len: usize,
    max_anchors: usize,
    anchors: &mut Vec<Anchor>,
) -> bool {
    if u32::try_from(window_len).is_err()
        || base_offset
            .checked_add(subslice.len())
            .is_none_or(|end| end > window_len)
    {
        return false;
    }
    find_anchors_range(
        table,
        subslice,
        base_offset,
        window_len,
        anchors,
        None,
        0,
        max_anchors,
    )
}

#[inline(always)]
fn prefetch_read<T>(ptr: *const T) {
    #[cfg(target_arch = "x86_64")]
    // SAFETY: `_mm_prefetch` is a non-faulting hint available on all x86_64 CPUs.
    unsafe {
        std::arch::x86_64::_mm_prefetch(ptr.cast::<i8>(), std::arch::x86_64::_MM_HINT_T0);
    }
    #[cfg(not(target_arch = "x86_64"))]
    let _ = ptr;
}

/// Appends sorted anchors directly from clean 2-bit packed chunks (`A=0, C=1, G=2, T=3`,
/// LSB-first per byte), starting at `start_base` for `window_len` bases.
#[allow(dead_code)]
pub(crate) fn find_packed_anchors(
    table: &QueryTable,
    chunks: &[&[u8]],
    start_base: usize,
    window_len: usize,
    anchors: &mut Vec<Anchor>,
    above: Option<usize>,
    expected: usize,
) {
    let _ = collect_anchors(
        table,
        AnchorSource::Packed { chunks, start_base },
        window_len,
        anchors,
        above,
        expected,
        usize::MAX,
    );
}

enum AnchorSource<'a> {
    Ascii {
        slice: &'a [u8],
        base_offset: usize,
    },
    Packed {
        chunks: &'a [&'a [u8]],
        start_base: usize,
    },
}

#[allow(clippy::too_many_arguments)]
fn find_anchors_range(
    table: &QueryTable,
    slice: &[u8],
    base_offset: usize,
    window_len: usize,
    anchors: &mut Vec<Anchor>,
    above: Option<usize>,
    expected: usize,
    max_anchors: usize,
) -> bool {
    collect_anchors(
        table,
        AnchorSource::Ascii { slice, base_offset },
        window_len,
        anchors,
        above,
        expected,
        max_anchors,
    )
}

#[allow(clippy::too_many_arguments)]
fn collect_anchors(
    table: &QueryTable,
    source: AnchorSource<'_>,
    window_len: usize,
    anchors: &mut Vec<Anchor>,
    above: Option<usize>,
    expected: usize,
    max_anchors: usize,
) -> bool {
    let a = u32::from(table.anchors.a);
    let length = window_len as u32;
    let first = anchors.len();
    if anchors.capacity() < first + expected {
        anchors.reserve_exact(expected);
    }
    thread_local! {
        static REVERSE_ANCHORS: std::cell::Cell<Vec<Anchor>> =
            const { std::cell::Cell::new(Vec::new()) };
    }
    let mut reverse = REVERSE_ANCHORS.take();
    let filter_len = table.filter.len();
    let slots_len = table.slots.len();
    let append = |(start, key, flip, hash): (u32, u64, bool, u64),
                  anchors: &mut Vec<Anchor>,
                  reverse: &mut Vec<Anchor>| {
        let entries = table.slot_entries(key, flip, hash);
        let count = entries.len();
        if count == 0 || above.is_some_and(|threshold| count > threshold) {
            return true;
        }
        if max_anchors != usize::MAX {
            let used = (anchors.len() - first) + reverse.len();
            if count > max_anchors.saturating_sub(used) {
                return false;
            }
        }
        let occurrences = match entries {
            Entries::One(occurrence, _) => {
                if occurrence & REVERSE == 0 {
                    anchors.push(Anchor {
                        strand: Strand::Forward,
                        contig: start,
                        query: occurrence,
                    });
                } else {
                    reverse.push(Anchor {
                        strand: Strand::Reverse,
                        contig: length - a - start,
                        query: occurrence & !REVERSE,
                    });
                }
                return true;
            }
            Entries::Run(occurrences, _) => occurrences,
        };
        // Forward occurrences precede reverse occurrences in `table.occurrences`.
        let forward_start = anchors.len();
        let mut reverse_start = occurrences.len();
        for (index, &occurrence) in occurrences.iter().enumerate() {
            if occurrence & REVERSE == 0 {
                anchors.push(Anchor {
                    strand: Strand::Forward,
                    contig: start,
                    query: occurrence,
                });
            } else {
                reverse_start = index;
                break;
            }
        }
        let forward_count = anchors.len() - forward_start;
        if forward_count == 2 {
            if anchors[forward_start].query > anchors[forward_start + 1].query {
                anchors.swap(forward_start, forward_start + 1);
            }
        } else if forward_count > 2 {
            anchors[forward_start..].sort_unstable_by_key(|anchor| anchor.query);
        }
        if reverse_start < occurrences.len() {
            let reverse_contig = length - a - start;
            // Reverse occurrences share `left == 5` and ascend by `query`; pushing in reverse
            // yields non-increasing `(contig, query)` so one final reverse sorts them.
            for &occurrence in occurrences[reverse_start..].iter().rev() {
                debug_assert!(occurrence & REVERSE != 0);
                reverse.push(Anchor {
                    strand: Strand::Reverse,
                    contig: reverse_contig,
                    query: occurrence & !REVERSE,
                });
            }
        }
        true
    };
    let mut within_cap = true;
    if filter_len * size_of::<u64>() <= 16_384 {
        scan_anchor_source(
            source,
            window_len,
            table.anchors.a,
            table.anchors.stride,
            |start, forward| {
                within_cap = !table.filter_may_hold(forward) || {
                    let (key, flip, hash) = table.slot_hash(forward);
                    append((start as u32, key, flip, hash), anchors, &mut reverse)
                };
                within_cap
            },
        );
    } else {
        // A filter miss still advances the pipeline. Both probes get a full turn of
        // latency, even when only a few keys reach the slot table.
        const DISTANCE: usize = 16;
        let mut filters = [None; DISTANCE];
        let mut slots = [None; DISTANCE];
        let mut cursor = 0;
        let mut step = |next: Option<(u32, u64)>| {
            let ready = std::mem::replace(&mut filters[cursor], next);
            let hit = (ready.filter(|&(_, forward)| table.filter_may_hold(forward))).map(
                |(start, forward)| {
                    let (key, flip, hash) = table.slot_hash(forward);
                    (start, key, flip, hash)
                },
            );
            if let Some((_, _, _, hash)) = hit {
                prefetch_read(&raw const table.slots[home_slot(hash, slots_len)]);
            }
            let probe = std::mem::replace(&mut slots[cursor], hit);
            cursor = (cursor + 1) & (DISTANCE - 1);
            probe.is_none_or(|key| append(key, anchors, &mut reverse))
        };
        scan_anchor_source(
            source,
            window_len,
            table.anchors.a,
            table.anchors.stride,
            |start, forward| {
                let word = filter_word(filter_hash(forward), filter_len);
                prefetch_read(&raw const table.filter[word]);
                within_cap = step(Some((start as u32, forward)));
                within_cap
            },
        );
        within_cap = within_cap && (0..2 * DISTANCE).all(|_| step(None));
    }
    if within_cap {
        anchors.extend(reverse.drain(..).rev());
    } else {
        anchors.truncate(first);
        reverse.clear();
    }
    // Retain at most one small window per worker. Large repeats release their storage.
    if reverse.capacity() <= 32_768 {
        REVERSE_ANCHORS.set(reverse);
    }
    debug_assert!(anchors[first..].is_sorted());
    within_cap
}

/// The anchors that the looked-up positions of `window` give.
pub(super) fn count_anchors(table: &QueryTable, window: &[u8]) -> usize {
    let mut count = 0usize;
    strided_kmers(
        window,
        table.anchors.a,
        table.anchors.stride,
        |_, forward| {
            count = count.saturating_add(table.multiplicity(forward));
        },
    );
    count
}

/// Clean 2-bit bases of a window, borrowed in order: four per byte, lowest bits first (A 0, C 1,
/// G 2, T 3), from base `first` of the first chunk on.
#[derive(Clone, Copy, Debug)]
pub(crate) struct PackedBases<'a> {
    pub chunks: &'a [&'a [u8]],
    pub first: usize,
    pub len: usize,
}

/// The anchors that the looked-up positions of a packed window give, as `count_anchors` counts
/// them in its bases; `None` as soon as their running count leaves `fits`.
pub(super) fn packed_count(
    table: &QueryTable,
    bases: PackedBases<'_>,
    fits: impl Fn(usize) -> bool,
) -> Option<usize> {
    // Words are looked up in batches, whose independent multiplies and filter loads overlap.
    const BATCH: usize = 64;
    let (mut words, mut held) = ([0u64; BATCH], 0);
    let mut count = 0usize;
    let mut within = fits(0);
    let look_up = |words: &[u64], count: &mut usize| {
        for &word in words {
            if !table.filter_may_hold(word) {
                continue;
            }
            let more = table.multiplicity_slow(word);
            if more > 0 {
                *count = count.saturating_add(more);
                if !fits(*count) {
                    return false;
                }
            }
        }
        true
    };
    if within {
        let anchors = table.anchors;
        let (chunks, first) = (bases.chunks, bases.first);
        scan_packed_strided(
            chunks,
            first,
            bases.len,
            anchors.a,
            anchors.stride,
            |_, forward| {
                words[held] = forward;
                held += 1;
                if held == BATCH {
                    held = 0;
                    within = look_up(&words, &mut count);
                }
                within
            },
        );
        within = within && look_up(&words[..held], &mut count);
    }
    within.then_some(count)
}

/// Whether no k-mer of a packed window (read as reverse complement when `reverse`) occurs in
/// `low` on either strand at any position whose oriented base counts `low` could hold.
pub(super) fn packed_low_free(low: &QueryTable, bases: PackedBases<'_>, reverse: bool) -> bool {
    let a = usize::from(low.anchors.a);
    // QueryTable stores canonical k-mers, so `has_kmer` checks both strands at once.
    match (low.below.as_ref(), reverse) {
        (Some(limit), false) => kmers_free(bases, a, |counts, kmer| {
            limit.below_limit(counts) && low.has_kmer(kmer)
        }),
        (Some(limit), true) => kmers_free(bases, a, |counts, kmer| {
            limit.below_reverse(counts) && low.has_kmer(kmer)
        }),
        (None, _) => kmers_free(bases, a, |_, kmer| low.has_kmer(kmer)),
    }
}

/// Whether `hit` is false for the base counts (one byte lane per base, A lowest) and the code of
/// every k-mer of `a` bases of a packed window.
fn kmers_free(bases: PackedBases<'_>, a: usize, hit: impl Fn(u32, u64) -> bool) -> bool {
    // One entry adds the base that enters a k-mer and removes the one that leaves it. The counts
    // start as a run of A, the k-mer of code zero, and wrap as a whole as no lane leaves 0..=a.
    const STEP: [u32; 16] = {
        let mut step = [0u32; 16];
        let mut at = 0;
        while at < 16 {
            step[at] = (1u32 << (8 * (at >> 2))).wrapping_sub(1 << (8 * (at & 3)));
            at += 1;
        }
        step
    };
    let (mask, shift) = ((1u64 << (2 * a)) - 1, 2 * (a - 1));
    let (mut kmer, mut counts, mut seen) = (0u64, a as u32, 0usize);
    packed_codes(bases, |code| {
        counts = counts.wrapping_add(STEP[((code << 2) | (kmer >> shift)) as usize]);
        kmer = ((kmer << 2) | code) & mask;
        seen += 1;
        seen < a || !hit(counts, kmer)
    })
}

/// Calls `visit` with the code of every base of a packed window in order while it says yes, and
/// returns whether it always did.
#[inline(always)]
fn packed_codes(bases: PackedBases<'_>, mut visit: impl FnMut(u64) -> bool) -> bool {
    let (mut skip, mut left) = (bases.first, bases.len);
    for chunk in bases.chunks {
        let held = chunk.len() * 4;
        if skip >= held {
            skip -= held;
            continue;
        }
        let (from, to) = (skip, skip + (held - skip).min(left));
        (skip, left) = (0, left - (to - from));
        // One call site, so that `visit` is inlined and its state stays in registers.
        for (index, &byte) in chunk.iter().enumerate().take(to.div_ceil(4)).skip(from / 4) {
            let lanes = from.saturating_sub(4 * index)..(to - 4 * index).min(4);
            for lane in 0..4 {
                if lanes.contains(&lane) && !visit(u64::from((byte >> (2 * lane)) & 3)) {
                    return false;
                }
            }
        }
        if left == 0 {
            break;
        }
    }
    true
}

/// How many looked-up positions of `window` have k-mers of each query occurrence count.
pub(super) fn occurrence_counts(
    table: &QueryTable,
    window: &[u8],
) -> std::collections::BTreeMap<usize, usize> {
    let mut positions = std::collections::BTreeMap::<usize, usize>::new();
    strided_kmers(
        window,
        table.anchors.a,
        table.anchors.stride,
        |_, forward| {
            let occurrences = table.multiplicity(forward);
            if occurrences > 0 {
                *positions.entry(occurrences).or_default() += 1;
            }
        },
    );
    positions
}

/// Branchless 2-bit code (A 0, C 1, G 2, T 3) for a byte known to be in `ACGTacgt`.
#[inline(always)]
pub(super) fn clean_base_code(byte: u8) -> u64 {
    let shifted = (byte >> 1) & 3;
    u64::from(shifted ^ (shifted >> 1))
}

#[inline(always)]
fn pack_four(chunk: &[u8; 4]) -> u64 {
    let shifted = (u32::from_le_bytes(*chunk) >> 1) & 0x0303_0303;
    let codes = shifted ^ ((shifted >> 1) & 0x0101_0101);
    u64::from(codes.wrapping_mul(0x4010_0401) >> 24)
}

/// First index in `bytes` that is not an ASCII DNA base (`ACGTacgt`), or `bytes.len()`.
#[inline]
fn find_non_acgt(bytes: &[u8]) -> usize {
    #[cfg(target_arch = "x86_64")]
    if bytes.len() >= 32 && is_x86_feature_detected!("avx2") {
        // SAFETY: AVX2 support verified at runtime above.
        return unsafe { find_ambiguous_avx2(bytes) };
    }
    find_ambiguous_swar(bytes)
}

#[inline]
fn find_ambiguous_swar(bytes: &[u8]) -> usize {
    let mut offset = 0usize;
    let (chunks, tail) = bytes.as_chunks::<8>();
    for &chunk in chunks {
        let word = u64::from_ne_bytes(chunk) & 0xdfdf_dfdf_dfdf_dfdf;
        let invalid = super::known_upper_mask_u64(word) ^ super::HIGH_BITS;
        if invalid != 0 {
            return offset + super::first_high_bit_byte(invalid);
        }
        offset += 8;
    }
    for (idx, &byte) in tail.iter().enumerate() {
        let upper = byte & !0x20;
        if upper != b'A' && upper != b'C' && upper != b'G' && upper != b'T' {
            return offset + idx;
        }
    }
    bytes.len()
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn find_ambiguous_avx2(bytes: &[u8]) -> usize {
    use std::arch::x86_64::*;
    let mask_df = _mm256_set1_epi8(!0x20u8 as i8);
    let lut = _mm256_setr_epi8(
        -1, b'A' as i8, -1, b'C' as i8, b'T' as i8, -1, -1, b'G' as i8, -1, -1, -1, -1, -1, -1, -1,
        -1, -1, b'A' as i8, -1, b'C' as i8, b'T' as i8, -1, -1, b'G' as i8, -1, -1, -1, -1, -1, -1,
        -1, -1,
    );
    let mut offset = 0usize;
    let len = bytes.len();
    let ptr = bytes.as_ptr();
    while offset + 64 <= len {
        // SAFETY: `offset + 64 <= len`.
        let (v0, v1) = unsafe {
            (
                _mm256_loadu_si256(ptr.add(offset).cast()),
                _mm256_loadu_si256(ptr.add(offset + 32).cast()),
            )
        };
        let u0 = _mm256_and_si256(v0, mask_df);
        let u1 = _mm256_and_si256(v1, mask_df);
        let eq0 = _mm256_cmpeq_epi8(u0, _mm256_shuffle_epi8(lut, u0));
        let eq1 = _mm256_cmpeq_epi8(u1, _mm256_shuffle_epi8(lut, u1));
        if _mm256_movemask_epi8(_mm256_and_si256(eq0, eq1)) as u32 != u32::MAX {
            let m0 = _mm256_movemask_epi8(eq0) as u32;
            if m0 != u32::MAX {
                return offset + (!m0).trailing_zeros() as usize;
            }
            let m1 = _mm256_movemask_epi8(eq1) as u32;
            return offset + 32 + (!m1).trailing_zeros() as usize;
        }
        offset += 64;
    }
    while offset + 32 <= len {
        // SAFETY: `offset + 32 <= len`.
        let v = unsafe { _mm256_loadu_si256(ptr.add(offset).cast()) };
        let u = _mm256_and_si256(v, mask_df);
        let eq = _mm256_cmpeq_epi8(u, _mm256_shuffle_epi8(lut, u));
        let m = _mm256_movemask_epi8(eq) as u32;
        if m != u32::MAX {
            return offset + (!m).trailing_zeros() as usize;
        }
        offset += 32;
    }
    offset + find_ambiguous_swar(&bytes[offset..])
}

fn scan_anchor_source(
    source: AnchorSource<'_>,
    window_len: usize,
    a: u8,
    stride: u8,
    visit: impl FnMut(usize, u64) -> bool,
) {
    match source {
        AnchorSource::Ascii { slice, base_offset } => {
            scan_strided_offset(slice, base_offset, a, stride, visit);
        }
        AnchorSource::Packed { chunks, start_base } => {
            scan_packed_strided(chunks, start_base, window_len, a, stride, visit);
        }
    }
}

/// Reverses the four 2-bit bases in one packed byte from LSB-first to MSB-first k-mer order.
static PACKED_QUAD: [u8; 256] = {
    let mut table = [0u8; 256];
    let mut byte = 0;
    while byte < 256 {
        table[byte] = (((byte & 0x03) << 6)
            | ((byte & 0x0c) << 2)
            | ((byte & 0x30) >> 2)
            | ((byte & 0xc0) >> 6)) as u8;
        byte += 1;
    }
    table
};

#[inline(always)]
fn read_packed_quad(chunks: &[&[u8]], chunk_index: &mut usize, byte_index: &mut usize) -> u64 {
    let quad = u64::from(PACKED_QUAD[usize::from(chunks[*chunk_index][*byte_index])]);
    *byte_index += 1;
    while *chunk_index < chunks.len() && *byte_index == chunks[*chunk_index].len() {
        *chunk_index += 1;
        *byte_index = 0;
    }
    quad
}

/// Direct 2-bit strided k-mer scanner over clean packed chunks (`A=0, C=1, G=2, T=3`, LSB-first).
/// Avoids unpacking to ASCII, validating, and repacking on clean windows.
fn scan_packed_strided(
    chunks: &[&[u8]],
    start_base: usize,
    base_len: usize,
    a: u8,
    stride: u8,
    mut visit: impl FnMut(usize, u64) -> bool,
) {
    let (a, stride) = (usize::from(a), usize::from(stride));
    debug_assert!((8..=31).contains(&a) && stride > 0 && stride.is_power_of_two());
    if base_len < a {
        return;
    }
    let (mask, last_start) = ((1u64 << (2 * a)) - 1, base_len - a);
    let (mut chunk_index, mut offset) = (0usize, start_base);
    while chunk_index < chunks.len() && offset >= chunks[chunk_index].len() * 4 {
        offset -= chunks[chunk_index].len() * 4;
        chunk_index += 1;
    }
    let (mut byte_index, mut lane) = (offset >> 2, offset & 3);
    let mut forward = 0u64;
    for _ in 0..a {
        forward = (forward << 2) | u64::from((chunks[chunk_index][byte_index] >> (2 * lane)) & 3);
        lane += 1;
        if lane == 4 {
            lane = 0;
            let _ = read_packed_quad(chunks, &mut chunk_index, &mut byte_index);
        }
    }
    if !visit(0, forward) {
        return;
    }
    let mut position = 0usize;
    if stride == 4 && position + 4 <= last_start {
        let shift = lane * 2;
        let mut carry = if shift == 0 {
            0
        } else {
            read_packed_quad(chunks, &mut chunk_index, &mut byte_index)
        };
        while position + 4 <= last_start {
            let next = read_packed_quad(chunks, &mut chunk_index, &mut byte_index);
            let quad = if shift == 0 {
                next
            } else {
                ((carry << shift) | (next >> (8 - shift))) & 0xff
            };
            carry = next;
            forward = ((forward << 8) | quad) & mask;
            position += 4;
            if !visit(position, forward) {
                return;
            }
        }
        return;
    }
    while position + stride <= last_start {
        for _ in 0..stride {
            forward =
                (forward << 2) | u64::from((chunks[chunk_index][byte_index] >> (2 * lane)) & 3);
            lane += 1;
            if lane == 4 {
                lane = 0;
                let _ = read_packed_quad(chunks, &mut chunk_index, &mut byte_index);
            }
        }
        forward &= mask;
        position += stride;
        if !visit(position, forward) {
            return;
        }
    }
}

/// Forward-only strided k-mer scanner over `window`: visits valid `a`-mers (`8..=31`) at
/// multiples of power-of-two `stride`.
fn strided_kmers(window: &[u8], a: u8, stride: u8, mut visit: impl FnMut(usize, u64)) {
    scan_strided_offset(window, 0, a, stride, |pos, code| {
        visit(pos, code);
        true
    });
}

/// Forward-only strided k-mer scanner over `slice` at `base_offset` within a window.
/// Stops early as soon as `visit` returns `false`.
fn scan_strided_offset(
    slice: &[u8],
    base_offset: usize,
    a: u8,
    stride: u8,
    mut visit: impl FnMut(usize, u64) -> bool,
) {
    let a = usize::from(a);
    let stride = usize::from(stride);
    debug_assert!((8..=31).contains(&a));
    debug_assert!(stride > 0 && stride.is_power_of_two());
    if slice.len() < a {
        return;
    }
    let mask = (1u64 << (2 * a)) - 1;
    let mut run_start = 0usize;
    while run_start < slice.len() {
        let rel_end = find_non_acgt(&slice[run_start..]);
        let run_end = run_start + rel_end;
        if rel_end >= a {
            let abs_run_start = base_offset + run_start;
            let first_start = ((abs_run_start + stride - 1) & !(stride - 1)) - base_offset;
            let last_start = run_end - a;
            if first_start <= last_start {
                let mut forward = 0u64;
                for &byte in &slice[first_start..first_start + a] {
                    forward = (forward << 2) | clean_base_code(byte);
                }
                if !visit(base_offset + first_start, forward) {
                    return;
                }
                let tail = &slice[first_start + a..last_start + a];
                let mut pos = base_offset + first_start;
                match stride {
                    4 => {
                        let (pairs, rest) = tail.as_chunks::<8>();
                        for &pair in pairs {
                            // One multiply packs each group of four into its high byte.
                            // The overlapping partial products sum to at most 255.
                            let shifted = (u64::from_le_bytes(pair) >> 1) & 0x0303_0303_0303_0303;
                            let codes = shifted ^ ((shifted >> 1) & 0x0101_0101_0101_0101);
                            let packed = codes.wrapping_mul(0x4010_0401);
                            forward = ((forward << 8) | ((packed >> 24) & 255)) & mask;
                            if !visit(pos + 4, forward) {
                                return;
                            }
                            forward = ((forward << 8) | (packed >> 56)) & mask;
                            pos += 8;
                            if !visit(pos, forward) {
                                return;
                            }
                        }
                        if let Some(chunk) = rest.first_chunk::<4>() {
                            forward = ((forward << 8) | pack_four(chunk)) & mask;
                            pos += 4;
                            if !visit(pos, forward) {
                                return;
                            }
                        }
                    }
                    1 => {
                        for &byte in tail {
                            forward = ((forward << 2) | clean_base_code(byte)) & mask;
                            pos += 1;
                            if !visit(pos, forward) {
                                return;
                            }
                        }
                    }
                    2 => {
                        for chunk in tail.as_chunks::<2>().0 {
                            let c0 = clean_base_code(chunk[0]);
                            let c1 = clean_base_code(chunk[1]);
                            forward = ((forward << 4) | (c0 << 2) | c1) & mask;
                            pos += 2;
                            if !visit(pos, forward) {
                                return;
                            }
                        }
                    }
                    8 => {
                        for chunk in tail.as_chunks::<8>().0 {
                            let packed = (clean_base_code(chunk[0]) << 14)
                                | (clean_base_code(chunk[1]) << 12)
                                | (clean_base_code(chunk[2]) << 10)
                                | (clean_base_code(chunk[3]) << 8)
                                | (clean_base_code(chunk[4]) << 6)
                                | (clean_base_code(chunk[5]) << 4)
                                | (clean_base_code(chunk[6]) << 2)
                                | clean_base_code(chunk[7]);
                            forward = ((forward << 16) | packed) & mask;
                            pos += 8;
                            if !visit(pos, forward) {
                                return;
                            }
                        }
                    }
                    _ if stride < a => {
                        for chunk in tail.chunks_exact(stride) {
                            for &byte in chunk {
                                forward = (forward << 2) | clean_base_code(byte);
                            }
                            forward &= mask;
                            pos += stride;
                            if !visit(pos, forward) {
                                return;
                            }
                        }
                    }
                    _ => {
                        let mut rel_pos = first_start + stride;
                        while rel_pos <= last_start {
                            let mut code = 0u64;
                            for &byte in &slice[rel_pos..rel_pos + a] {
                                code = (code << 2) | clean_base_code(byte);
                            }
                            if !visit(base_offset + rel_pos, code) {
                                return;
                            }
                            rel_pos += stride;
                        }
                    }
                }
            }
        }
        run_start = run_end + 1;
    }
}

/// A query that repeats a short period, and an alignment window that copies the repeat.
pub(super) struct Periodic {
    /// The period in bases.
    pub(super) period: usize,
    /// The diagonal of one exact copy per strand that has one.
    pub(super) phases: Vec<Phase>,
}

/// The diagonal of one exact copy of a periodic query on one strand.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(super) struct Phase {
    /// The contig strand of the copy.
    pub(super) strand: Strand,
    /// Oriented window position minus query position, at most zero.
    pub(super) diagonal: i64,
}

/// The slot key of a query k-mer, its left code and its position, with `REVERSE` set when the
/// slot key is the reverse complement of the k-mer.
type KmerPair = (u64, u8, u32);

/// The pair of the k-mer at `start` read as `forward` and `reverse`.
#[inline(always)]
fn slot_pair(forward: u64, reverse: u64, left: u8, start: usize) -> KmerPair {
    if reverse < forward {
        (reverse, left, start as u32 | REVERSE)
    } else {
        (forward, left, start as u32)
    }
}

/// Query positions that one thread scans for k-mers at a time.
const SCAN_PIECE: usize = 1 << 16;

/// Scans `query` on all threads into k-mer pairs passing the entropy limit and, when `build_low`
/// is true, pairs below it.
type ScannedPairs = (
    TableShape,
    EntropyLimit,
    Vec<u8>,
    Vec<KmerPair>,
    Vec<KmerPair>,
);

fn scan_pairs(
    query: &[u8],
    circular: bool,
    anchors: AnchorConfig,
    chains: ChainConfig,
    build_low: bool,
    parallel: bool,
) -> Result<ScannedPairs, AlignmentError> {
    anchors.validate()?;
    chains.validate()?;
    let query_length = u32::try_from(query.len())
        .ok()
        .filter(|&length| length < REVERSE)
        .ok_or(AlignmentError::QueryTooLong)?;
    let a = usize::from(anchors.a);
    let mut scanned = query.to_vec();
    if circular && query.len() >= a {
        scanned.extend_from_slice(&query[..a - 1]);
    }
    let before = |start: usize| match start.checked_sub(1) {
        Some(at) => query[at],
        None if circular => query[query.len() - 1],
        None => b'N',
    };
    let passes = EntropyLimit::new(anchors);
    let scan_piece = |from: usize| {
        let (mut kept, mut low): (Vec<KmerPair>, Vec<KmerPair>) = (Vec::new(), Vec::new());
        let to = (from + SCAN_PIECE).min(query.len());
        let piece = &scanned[from..(to + a - 1).min(scanned.len())];
        kmers(piece, anchors.a, |kmer| {
            let start = from + kmer.position;
            let (forward, reverse) = (kmer.forward, kmer.reverse);
            let pairs = if passes.holds(forward) {
                &mut kept
            } else if build_low {
                &mut low
            } else {
                return;
            };
            let left = base_code(before(start)).unwrap_or(4);
            pairs.push(slot_pair(forward, reverse, left, start));
        });
        (kept, low)
    };
    let shape = TableShape {
        anchors,
        chains,
        query_length,
        circular,
        period: period(query, circular, a),
    };
    if !parallel || query.len() <= SCAN_PIECE {
        let mut kept = Vec::new();
        let mut low = Vec::new();
        for from in (0..query.len()).step_by(SCAN_PIECE) {
            let (part_kept, part_low) = scan_piece(from);
            kept.extend(part_kept);
            low.extend(part_low);
        }
        return Ok((shape, passes, scanned, kept, low));
    }
    // Indexed collection keeps the pieces in query order for both strands.
    let pieces: Vec<(Vec<KmerPair>, Vec<KmerPair>)> = (0..query.len())
        .into_par_iter()
        .step_by(SCAN_PIECE)
        .map(scan_piece)
        .collect();
    let kept: Vec<KmerPair> = pieces
        .par_iter()
        .flat_map_iter(|piece| piece.0.iter().copied())
        .collect();
    let low: Vec<KmerPair> = if build_low {
        pieces
            .par_iter()
            .flat_map_iter(|piece| piece.1.iter().copied())
            .collect()
    } else {
        Vec::new()
    };
    Ok((shape, passes, scanned, kept, low))
}

/// Scans `query` into `scratch.kept` and `scratch.scanned` (entropy-passing k-mers only),
/// reusing existing buffer capacities across batches.
fn scan_into_kept(
    query: &[u8],
    circular: bool,
    anchors: AnchorConfig,
    chains: ChainConfig,
    parallel: bool,
    scratch: &mut TableScratch,
) -> Result<TableShape, AlignmentError> {
    anchors.validate()?;
    chains.validate()?;
    let query_length = u32::try_from(query.len())
        .ok()
        .filter(|&length| length < REVERSE)
        .ok_or(AlignmentError::QueryTooLong)?;
    let a = usize::from(anchors.a);
    scratch.scanned.clear();
    scratch.scanned.extend_from_slice(query);
    if circular && query.len() >= a {
        scratch.scanned.extend_from_slice(&query[..a - 1]);
    }
    scratch.scanned.make_ascii_uppercase();
    let scanned = &scratch.scanned;
    let before = |start: usize| match start.checked_sub(1) {
        Some(at) => query[at],
        None if circular => query[query.len() - 1],
        None => b'N',
    };
    let passes = EntropyLimit::new(anchors);
    scratch.kept.clear();
    if !parallel || query.len() <= SCAN_PIECE {
        for from in (0..query.len()).step_by(SCAN_PIECE) {
            let to = (from + SCAN_PIECE).min(query.len());
            let piece = &scanned[from..(to + a - 1).min(scanned.len())];
            kmers(piece, anchors.a, |kmer| {
                let start = from + kmer.position;
                if !passes.holds(kmer.forward) {
                    return;
                }
                let left = base_code(before(start)).unwrap_or(4);
                scratch
                    .kept
                    .push(slot_pair(kmer.forward, kmer.reverse, left, start));
            });
        }
    } else {
        let pieces: Vec<Vec<KmerPair>> = (0..query.len())
            .into_par_iter()
            .step_by(SCAN_PIECE)
            .map(|from| {
                let mut kept = Vec::new();
                let to = (from + SCAN_PIECE).min(query.len());
                let piece = &scanned[from..(to + a - 1).min(scanned.len())];
                kmers(piece, anchors.a, |kmer| {
                    let start = from + kmer.position;
                    if !passes.holds(kmer.forward) {
                        return;
                    }
                    let left = base_code(before(start)).unwrap_or(4);
                    kept.push(slot_pair(kmer.forward, kmer.reverse, left, start));
                });
                kept
            })
            .collect();
        let total: usize = pieces.iter().map(Vec::len).sum();
        scratch.kept.reserve(total);
        for piece in pieces {
            scratch.kept.extend_from_slice(&piece);
        }
    }
    Ok(TableShape {
        anchors,
        chains,
        query_length,
        circular,
        period: period(query, circular, a),
    })
}

/// What the two tables of one query share.
#[derive(Clone, Copy)]
struct TableShape {
    anchors: AnchorConfig,
    chains: ChainConfig,
    query_length: u32,
    circular: bool,
    period: Option<usize>,
}

impl TableShape {
    /// The table of the k-mer `pairs` of the query `scanned`.
    fn table(
        self,
        pairs: Vec<KmerPair>,
        scanned: Vec<u8>,
        below: Option<EntropyLimit>,
    ) -> QueryTable {
        let mut scratch = TableScratch {
            kept: pairs,
            scanned,
            ..TableScratch::default()
        };
        self.build(&mut scratch, below, None)
    }

    fn table_from_scratch(self, scratch: &mut TableScratch) -> QueryTable {
        let silent_runs = (!self.circular).then(|| self.silent_runs(scratch));
        self.build(scratch, None, silent_runs)
    }

    fn build(
        self,
        scratch: &mut TableScratch,
        below: Option<EntropyLimit>,
        silent_runs: Option<(u64, u64)>,
    ) -> QueryTable {
        let mut filter = std::mem::take(&mut scratch.filter);
        let mut table = std::mem::take(&mut scratch.slots);
        let mut occurrences = std::mem::take(&mut scratch.occurrences);
        let mut left = std::mem::take(&mut scratch.left);
        let max_occurrences = index_pairs(
            &scratch.kept,
            &mut table,
            &mut filter,
            (&mut occurrences, &mut left),
            self.anchors.a,
        );
        let scanned = std::mem::take(&mut scratch.scanned);
        scratch.kept.clear();
        if scratch.kept.capacity() > MAX_RECYCLED_SLOTS {
            scratch.kept = Vec::new();
        }
        let query_clean = super::known_bases(&scanned[..self.query_length as usize]);
        let mut spacers = std::mem::take(&mut scratch.spacers);
        spacers.clear();
        if !query_clean {
            collect_spacers(&scanned[..self.query_length as usize], &mut spacers);
        }
        QueryTable {
            silent_runs,
            table_id: next_table_id(),
            query_clean,
            anchors: self.anchors,
            chains: self.chains,
            query_length: self.query_length,
            circular: self.circular,
            period: self.period,
            slots: table,
            filter,
            max_occurrences,
            occurrences,
            left,
            query: scanned,
            spacers,
            below,
        }
    }

    /// One pair per retained query position, in query order.
    fn silent_runs(self, scratch: &TableScratch) -> (u64, u64) {
        let stride = usize::from(self.anchors.stride);
        let mut positions = (scratch.kept.iter())
            .map(|pair| (pair.2 & !REVERSE) as usize)
            .peekable();
        let (mut silent, mut strided, mut start) = (0, 0, 0);
        let phases = &mut [0usize; 128][..stride];
        while start < scratch.scanned.len() {
            let end = start + find_non_acgt(&scratch.scanned[start..]);
            let mut last = start;
            phases.fill(start);
            while let Some(at) = positions.next_if(|&at| at < end) {
                let until = at + usize::from(self.anchors.a) - 1;
                let phase = &mut phases[at & (stride - 1)];
                silent = silent.max(until - last);
                strided = strided.max(until - *phase);
                last = at + 1;
                *phase = last;
            }
            silent = silent.max(end - last);
            for &phase in phases.iter() {
                strided = strided.max(end - phase);
            }
            start = end + 1;
        }
        (silent as u64, strided as u64)
    }
}

/// Collects maximal runs of >= 16 non-ACGT bytes (case-insensitive) in `query`.
fn collect_spacers(query: &[u8], out: &mut Vec<(u32, u32)>) {
    const MIN_RUN: usize = 16;
    let known = |b: u8| matches!(b | 0x20, b'a' | b'c' | b'g' | b't');
    let len = query.len();
    let mut pos = MIN_RUN.saturating_sub(1);
    while pos < len {
        if known(query[pos]) {
            pos += MIN_RUN;
            continue;
        }
        let mut start = pos;
        while start > 0 && !known(query[start - 1]) {
            start -= 1;
        }
        let mut end = pos + 1;
        while end < len && !known(query[end]) {
            end += 1;
        }
        if end - start >= MIN_RUN {
            out.push((start as u32, end as u32));
        }
        pos = end + MIN_RUN - 1;
    }
}

/// Index each slot key once in scan order. A key seen once keeps its occurrence and left code
/// inline. A repeated key gets one run per strand it is read on, each its forward occurrences
/// grouped by left code, then its reverse occurrences, every group in scan order.
fn index_pairs(
    pairs: &[KmerPair],
    slots: &mut Vec<Slot>,
    filter: &mut Vec<u64>,
    (occurrences, left): (&mut Vec<u32>, &mut Vec<u8>),
    a: u8,
) -> usize {
    const FREE: Slot = Slot {
        key: EMPTY,
        start: 0,
        count: 0,
    };
    // At most one key per pair keeps the load at one half without counting keys first. The
    // blocked 3-bit filter holds both strands per key; short queries get 2x words within 16 KiB.
    let bits = if pairs.len() <= 4_096 {
        pairs.len() * 32
    } else {
        pairs.len() * 16
    };
    let words = bits.next_power_of_two().max(1024) / 64;
    filter.clear();
    filter.resize(words, 0);
    slots.clear();
    slots.resize((pairs.len() * 2).next_power_of_two().max(16), FREE);
    // Only a k-mer of even length can be its own reverse complement, read on both strands at once.
    let palindrome = |key: u64| a.is_multiple_of(2) && reverse_code(key, usize::from(a)) == key;
    let group =
        |position: u32, code: u8| usize::from(code) + if position & REVERSE == 0 { 0 } else { 6 };
    // Per repeated key: its slot, whether it is a palindrome and its occurrences per strand and
    // left code; per occurrence: key, code, position.
    let mut repeated: Vec<(usize, bool, [u32; 12])> = Vec::new();
    let mut links: Vec<(u32, u8, u32)> = Vec::new();
    let mut maximum = 0;
    for chunk in pairs.chunks(32) {
        let mut hashes = [(0u64, [0u64; 2]); 32];
        for (entry, pair) in hashes.iter_mut().zip(chunk) {
            let strands = [pair.0, reverse_code(pair.0, usize::from(a))].map(filter_hash);
            *entry = (jamhash_u64(pair.0), strands);
            prefetch_read(&raw const slots[home_slot(entry.0, slots.len())]);
            for hash in strands {
                prefetch_read(&raw const filter[filter_word(hash, words)]);
            }
        }
        for (&(hash, strands), &(key, code, position)) in hashes.iter().zip(chunk) {
            let at = key_slot(slots, key, hash);
            let slot = &mut slots[at];
            if slot.key == EMPTY {
                for h in strands {
                    filter[filter_word(h, words)] |= filter_mask(h);
                }
                if !palindrome(key) {
                    *slot = Slot {
                        key,
                        start: position,
                        count: INLINE + u32::from(code),
                    };
                    maximum = maximum.max(1);
                    continue;
                }
                *slot = Slot {
                    key,
                    start: repeated.len() as u32,
                    count: 0,
                };
                repeated.push((at, true, [0; 12]));
            } else if slot.count >= INLINE {
                let first = (slot.count - INLINE) as u8;
                let mut counts = [0; 12];
                counts[group(slot.start, first)] = 1;
                links.push((repeated.len() as u32, first, slot.start));
                *slot = Slot {
                    key,
                    start: repeated.len() as u32,
                    count: 1,
                };
                repeated.push((at, false, counts));
            }
            let entry = &mut repeated[slot.start as usize];
            entry.2[group(position, code)] += 1;
            slot.count += if entry.1 { 2 } else { 1 };
            links.push((slot.start, code, position));
            maximum = maximum.max(slot.count);
        }
    }
    // The run of the key itself, then the run of its reverse complement. Each counts the
    // occurrences of one strand per left code (slots 0 to 4 and 6 to 10) and the other strand.
    let mut total = 0;
    for (at, palindrome, counts) in &mut repeated {
        slots[*at].start = total;
        let (forward, reverse) = (counts[..5].iter().sum::<u32>(), counts[6..11].iter().sum());
        for count in &mut counts[..5] {
            (*count, total) = (total, total + *count);
        }
        (counts[5], total) = (total, total + if *palindrome { forward } else { reverse });
        if !*palindrome {
            for count in &mut counts[6..11] {
                (*count, total) = (total, total + *count);
            }
            (counts[11], total) = (total, total + forward);
        }
    }
    occurrences.clear();
    occurrences.resize(total as usize, 0);
    left.clear();
    left.resize(total as usize, 0);
    for (key, code, position) in links {
        let (_, palindrome, cursors) = &mut repeated[key as usize];
        let other = if *palindrome || position & REVERSE != 0 {
            5
        } else {
            11
        };
        let plain = position & !REVERSE;
        for (cursor, position, code) in [
            (group(position, code), plain, code),
            (other, plain | REVERSE, 5),
        ] {
            let next = &mut cursors[cursor];
            occurrences[*next as usize] = position;
            left[*next as usize] = code;
            *next += 1;
        }
    }
    maximum as usize
}

/// The index of the slot of `key`: where it is, or the free slot that will take it.
#[inline]
fn key_slot(slots: &[Slot], key: u64, hash: u64) -> usize {
    let mut at = home_slot(hash, slots.len());
    while slots[at].key != EMPTY && slots[at].key != key {
        at = (at + 1) & (slots.len() - 1);
    }
    at
}

/// Which compositions of an anchor k-mer reach the entropy limit, by base counts, so a scan
/// counts bases instead of taking logarithms.
pub(super) struct EntropyLimit {
    a: usize,
    bias: u32,
    passes: Vec<bool>,
}

impl EntropyLimit {
    fn new(anchors: AnchorConfig) -> Self {
        let a = usize::from(anchors.a);
        let side = a + 1;
        let mut passes = vec![false; side * side * side];
        let mut safe_max = a;
        for count_a in 0..=a {
            for count_c in 0..=a - count_a {
                for count_g in 0..=a - count_a - count_c {
                    let counts = [count_a, count_c, count_g, a - count_a - count_c - count_g];
                    let pass = base_entropy(counts, a) >= anchors.min_entropy;
                    passes[(count_a * side + count_c) * side + count_g] = pass;
                    if !pass {
                        let largest = count_a.max(count_c).max(count_g).max(counts[3]);
                        safe_max = safe_max.min(largest - 1);
                    }
                }
            }
        }
        let bias = (127 - safe_max as u32) * 0x0101_0101;
        Self { a, passes, bias }
    }

    #[inline(always)]
    pub(super) fn bias(&self) -> u32 {
        self.bias
    }

    #[inline(always)]
    fn below_passes(&self, counts: u32) -> bool {
        let [adenine, cytosine, guanine, _] = counts.to_le_bytes().map(usize::from);
        let side = self.a + 1;
        !self.passes[(adenine * side + cytosine) * side + guanine]
    }

    // Counts fit in five bits. Adding the bias sets a high bit exactly above the safe maximum.
    #[inline(always)]
    pub(super) fn below_limit(&self, counts: u32) -> bool {
        if (counts + self.bias) & 0x8080_8080 == 0 {
            return false;
        }
        self.below_passes(counts)
    }

    /// Whether the reverse-complement base counts of `counts` fall below the entropy limit.
    #[inline(always)]
    pub(super) fn below_reverse(&self, counts: u32) -> bool {
        if (counts + self.bias) & 0x8080_8080 == 0 {
            return false;
        }
        self.below_passes(counts.swap_bytes())
    }

    /// Whether `counts` or its reverse-complement byte order falls below the entropy limit.
    #[inline(always)]
    pub(super) fn below_either(&self, counts: u32) -> bool {
        if (counts + self.bias) & 0x8080_8080 == 0 {
            return false;
        }
        self.below_passes(counts) || self.below_passes(counts.swap_bytes())
    }

    /// Whether the 2-bit k-mer `kmer` reaches the limit.
    pub(super) fn holds(&self, kmer: u64) -> bool {
        let mask = (u64::MAX >> (64 - 2 * self.a)) & 0x5555_5555_5555_5555;
        let (high, low) = ((kmer >> 1) & mask, kmer & mask);
        let t = (high & low).count_ones() as usize;
        let g = (high & !low).count_ones() as usize;
        let c = (!high & low & mask).count_ones() as usize;
        let side = self.a + 1;
        self.passes[((self.a - t - g - c) * side + c) * side + g]
    }
}

/// One slot of the open-addressing table: a k-mer or reverse complement, whichever is smaller,
/// and where its occurrences lie. A key seen once stores its occurrence in `start`, `REVERSE` set
/// when the query reads it on the reverse strand, and `INLINE` plus its left code in `count`.
#[derive(Clone, Copy)]
struct Slot {
    key: u64,
    start: u32,
    count: u32,
}

impl Slot {
    /// The occurrences of the key of this slot.
    fn len(self) -> usize {
        if self.count >= INLINE {
            1
        } else {
            self.count as usize
        }
    }
}

/// The occurrences of one k-mer: query positions, with `REVERSE` set on the reverse strand, and
/// their left codes. A slot key seen once holds its occurrence inline.
#[derive(Clone, Copy, Debug)]
enum Entries<'a> {
    One(u32, u8),
    Run(&'a [u32], &'a [u8]),
}

impl Entries<'_> {
    const NONE: Self = Self::Run(&[], &[]);

    fn len(self) -> usize {
        match self {
            Self::One(..) => 1,
            Self::Run(positions, _) => positions.len(),
        }
    }

    /// Each occurrence with its left code, in table order.
    #[cfg(test)]
    fn pairs(self) -> impl Iterator<Item = (u32, u8)> {
        let (one, positions, codes) = match self {
            Self::One(position, code) => (Some((position, code)), &[][..], &[][..]),
            Self::Run(positions, codes) => (None, positions, codes),
        };
        one.into_iter()
            .chain(positions.iter().copied().zip(codes.iter().copied()))
    }
}

/// The smallest `count` of a slot that stores its only occurrence inline. A key occurs at most
/// once per position and strand and never on both at adjacent positions, so counts stay below.
const INLINE: u32 = u32::MAX - 7;

/// The key of an empty slot; no k-mer of at most 31 bases has it.
const EMPTY: u64 = u64::MAX;
/// The bit of an occurrence that marks the reverse strand; a query stays shorter than it.
const REVERSE: u32 = 1 << 31;

/// The first slot to probe, using the high bits of the hash.
#[inline(always)]
fn home_slot(hash: u64, slots: usize) -> usize {
    (hash >> (64 - slots.trailing_zeros())) as usize
}

/// The hash of a k-mer for the filter: one multiplication, as few window k-mers get past it. Its
/// high bits depend on all bases.
#[inline(always)]
fn filter_hash(key: u64) -> u64 {
    key.wrapping_mul(FILTER_FACTOR)
}

/// The odd number next to 2^64 over the golden ratio, which spreads close keys.
const FILTER_FACTOR: u64 = 0x9e37_79b9_7f4a_7c15;

/// The 64-bit word of `hash` in a blocked filter of `words` words (a power of two >= 16).
#[inline(always)]
fn filter_word(hash: u64, words: usize) -> usize {
    (hash >> (64 - words.trailing_zeros())) as usize
}

/// Three bit positions within one 64-bit filter word from 18 bits of `hash` below those that
/// choose the word.
#[inline(always)]
fn filter_mask(hash: u64) -> u64 {
    [24, 30, 36]
        .map(|from| 1u64 << ((hash >> from) & 63))
        .iter()
        .fold(0, |all, bit| all | bit)
}

/// The Shannon entropy in bits of `k` bases with the base counts `counts`.
fn base_entropy(counts: [usize; 4], k: usize) -> f64 {
    counts
        .iter()
        .filter(|&&count| count > 0)
        .map(|&count| {
            let share = count as f64 / k as f64;
            -share * share.log2()
        })
        .sum()
}

/// The shortest period of at most a bases of a query of plain bases; a circular query must hold
/// a whole number of periods.
fn period(query: &[u8], circular: bool, a: usize) -> Option<usize> {
    if query.iter().any(|base| base_code(*base).is_none()) {
        return None;
    }
    (1..=a.min(query.len())).find(|&candidate| {
        (!circular || query.len().is_multiple_of(candidate))
            && query
                .iter()
                .enumerate()
                .all(|(at, base)| base.eq_ignore_ascii_case(&query[at % candidate]))
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::seeds::reverse_complement;
    use crate::test_support::{random_bases, rng};
    use rand::RngExt;
    use std::collections::HashMap;

    fn reference_find_anchors(
        table: &QueryTable,
        window: &[u8],
        anchors: &mut Vec<Anchor>,
        above: Option<usize>,
    ) {
        let a = u32::from(table.anchors.a);
        let stride = u32::from(table.anchors.stride);
        let length = window.len() as u32;
        let first = anchors.len();
        kmers(window, table.anchors.a, |kmer| {
            let start = kmer.position as u32;
            if !start.is_multiple_of(stride) {
                return;
            }
            let occurrences = table.get(kmer.forward);
            if above.is_some_and(|threshold| occurrences.len() > threshold) {
                return;
            }
            for occurrence in occurrences {
                let (strand, contig) = match occurrence & REVERSE {
                    0 => (Strand::Forward, start),
                    _ => (Strand::Reverse, length - a - start),
                };
                anchors.push(Anchor {
                    strand,
                    contig,
                    query: occurrence & !REVERSE,
                });
            }
        });
        anchors[first..].sort_unstable();
    }

    fn reference_count_anchors(table: &QueryTable, window: &[u8]) -> usize {
        let stride = usize::from(table.anchors.stride);
        let mut count = 0usize;
        kmers(window, table.anchors.a, |kmer| {
            if kmer.position % stride == 0 {
                count = count.saturating_add(table.multiplicity(kmer.forward));
            }
        });
        count
    }

    fn reference_occurrence_counts(
        table: &QueryTable,
        window: &[u8],
    ) -> std::collections::BTreeMap<usize, usize> {
        let stride = usize::from(table.anchors.stride);
        let mut positions = std::collections::BTreeMap::<usize, usize>::new();
        kmers(window, table.anchors.a, |kmer| {
            if kmer.position % stride == 0 {
                let occ = table.multiplicity(kmer.forward);
                if occ > 0 {
                    *positions.entry(occ).or_default() += 1;
                }
            }
        });
        positions
    }

    #[test]
    fn four_bases_exact() {
        for value in 0..4096usize {
            let chunk = std::array::from_fn(|index| b"ACGTacgt"[(value >> (index * 3)) & 7]);
            let expected = chunk.iter().fold(0u64, |packed, &base| {
                (packed << 2) | u64::from(base_code(base).unwrap())
            });
            assert_eq!(pack_four(&chunk), expected);
        }
    }

    #[test]
    fn prefetch_order_exact() {
        let mut random = rng(0x5ca1_ab1e);
        let mut query = random_bases(&mut random, 28_000);
        query.extend_from_within(..500);
        let table = QueryTable::new(
            &query,
            false,
            AnchorConfig::default(),
            ChainConfig::default(),
        )
        .unwrap();
        assert!(table.filter.len() * size_of::<u64>() > 16_384);
        let mut window = reverse_complement(&query[..500]);
        window.extend_from_slice(b"NnR");
        window.extend(&query[200..900]);
        window.extend(random_bases(&mut random, 800));
        for len in (15..=155).chain(1800..=window.len()) {
            let slice = &window[..len];
            let mut expected = Vec::new();
            reference_find_anchors(&table, slice, &mut expected, None);
            let mut got = Vec::new();
            assert!(find_subslice_anchors(
                &table,
                slice,
                0,
                len,
                expected.len(),
                &mut got
            ));
            assert_eq!(got, expected);
            if !expected.is_empty() {
                assert!(!find_subslice_anchors(
                    &table,
                    slice,
                    0,
                    len,
                    expected.len() - 1,
                    &mut got
                ));
                assert_eq!(got, expected);
            }
        }
    }

    #[test]
    fn strided_anchors_exact() {
        let mut random = rng(0xa4c4_0001);
        let unit_a = random_bases(&mut random, 40);
        let unit_b = random_bases(&mut random, 25);

        // Query containing unique regions, exact repeats (both strands), palindromes, and
        // low-complexity motifs so single-contig ties hit fwd_count == 1, 2, >2 and reverse ties.
        let mut query = Vec::new();
        query.extend(random_bases(&mut random, 120));
        for _ in 0..4 {
            query.extend_from_slice(&unit_a);
            query.push(b"ACGT"[random.random_range(0..4)]);
            query.extend(reverse_complement(&unit_a));
            query.push(b"ACGT"[random.random_range(0..4)]);
        }
        query.extend(b"AT".repeat(30));
        query.extend(vec![b'G'; 35]);
        for _ in 0..5 {
            query.extend_from_slice(&unit_b);
            query.push(b'N');
        }
        query.extend(random_bases(&mut random, 150));

        // Build diverse test windows: random, repetitive, low-complexity, mixed-case, N/IUPAC,
        // empty, and short boundary lengths.
        let mut mixed = Vec::new();
        mixed.extend_from_slice(&query[50..350]);
        mixed.extend(b"NNnR-Y");
        mixed.extend(reverse_complement(&query[100..450]).to_ascii_lowercase());
        mixed.push(b'N');
        mixed.extend_from_slice(&unit_a);
        mixed.push(b'X');
        mixed.extend(b"atAT".repeat(25));
        mixed.extend(vec![b'g'; 40]);
        mixed.extend(random_bases(&mut random, 200));

        let windows: Vec<Vec<u8>> = vec![
            vec![],
            b"ACGT".to_vec(),
            vec![b'N'; 64],
            query.clone(),
            reverse_complement(&query),
            mixed,
            [&unit_a[..], &reverse_complement(&unit_a), &unit_b[..]].concat(),
            random_bases(&mut random, 333),
        ];

        let mut total_anchors = 0usize;
        for &a in &[8u8, 15, 21, 31] {
            for &stride in &[1u8, 2, 4, 8, 16, 32] {
                for &circular in &[false, true] {
                    let config = AnchorConfig {
                        a,
                        stride,
                        min_entropy: if stride == 4 { 0.0 } else { 1.0 },
                    };
                    let table =
                        QueryTable::new(&query, circular, config, ChainConfig::default()).unwrap();
                    for (w_idx, window) in windows.iter().enumerate() {
                        assert_eq!(
                            count_anchors(&table, window),
                            reference_count_anchors(&table, window),
                            "count_anchors a={a} stride={stride} circular={circular} w={w_idx}"
                        );
                        assert_eq!(
                            occurrence_counts(&table, window),
                            reference_occurrence_counts(&table, window),
                            "occurrence_counts a={a} stride={stride} circular={circular} w={w_idx}"
                        );
                        for above in [None, Some(2), Some(8)] {
                            // Seed both vecs with a prefix anchor to verify `first` preservation.
                            let prefix = Anchor {
                                strand: Strand::Reverse,
                                contig: 999_999,
                                query: 7,
                            };
                            let mut got = vec![prefix];
                            let mut expected = vec![prefix];
                            find_anchors(&table, window, &mut got, above, 16);
                            reference_find_anchors(&table, window, &mut expected, above);
                            assert_eq!(
                                got, expected,
                                "find_anchors a={a} stride={stride} circular={circular} w={w_idx} above={above:?}"
                            );
                            total_anchors += got.len() - 1;
                        }
                    }
                }
            }
        }
        assert!(total_anchors > 10_000, "{total_anchors}");
    }

    /// The occurrences of every k-mer as the former table kept them: both strands of each
    /// query position, each key's forward occurrences grouped by left code, then its reverse ones.
    fn strand_entries(a: u8, pairs: &[KmerPair]) -> HashMap<u64, Vec<(u32, u8)>> {
        let mut entries: HashMap<u64, Vec<(u32, u8)>> = HashMap::new();
        for &(key, code, position) in pairs {
            let other = reverse_code(key, usize::from(a));
            let (forward, reverse) = if position & REVERSE == 0 {
                (key, other)
            } else {
                (other, key)
            };
            let plain = position & !REVERSE;
            entries.entry(forward).or_default().push((plain, code));
            entries
                .entry(reverse)
                .or_default()
                .push((plain | REVERSE, 5));
        }
        for list in entries.values_mut() {
            list.sort_by_key(|&(_, code)| code);
        }
        entries
    }

    fn check_table(table: &QueryTable, entries: &HashMap<u64, Vec<(u32, u8)>>) {
        let most = entries.values().map(Vec::len).max().unwrap_or(0);
        assert_eq!(table.max_occurrences(), most);
        let repeated = entries.values().map(Vec::len).filter(|&count| count > 1);
        assert_eq!(table.occurrences.len(), repeated.sum::<usize>());
        let a = usize::from(table.anchors.a);
        for (&key, list) in entries {
            assert!(table.entries(key).pairs().eq(list.iter().copied()), "{key}");
            for &(position, _) in list {
                let start = (position & !REVERSE) as usize;
                kmers(
                    &table.scanned()[start..start + a],
                    table.anchors.a,
                    |kmer| {
                        let read = if position & REVERSE == 0 {
                            kmer.forward
                        } else {
                            kmer.reverse
                        };
                        assert_eq!(read, key, "{position}");
                    },
                );
            }
            let absent = key ^ 1;
            if !entries.contains_key(&absent) {
                assert_eq!(table.multiplicity(absent), 0);
            }
        }
        let query = table.query();
        let window = &query[..query.len().min(64)];
        for above in [None, Some(1)] {
            let (mut got, mut want) = (Vec::new(), Vec::new());
            find_anchors(table, window, &mut got, above, 0);
            reference_find_anchors(table, window, &mut want, above);
            assert_eq!(got, want);
        }
    }

    #[test]
    fn direct_table_exact() {
        assert_eq!(size_of::<KmerPair>(), 16);
        let mut random = rng(0x2917);
        let mut mixed = random_bases(&mut random, SCAN_PIECE + 300);
        mixed.copy_within(0..300, 10_000);
        mixed[20_000..20_100].fill(b'N');
        mixed[24_000..24_500].fill(b'A');
        let queries = [
            Vec::new(),
            b"ACGT".to_vec(),
            b"ACGT".repeat(900),
            vec![b'A'; 500],
            b"ACGTTGCAACGTTGCANCCGTTGCAACGTTGCA".repeat(42),
            random_bases(&mut random, 2_085),
            mixed,
        ];
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(3)
            .build()
            .unwrap();
        let mut scratch = TableScratch::default();
        for (i, query) in queries.iter().enumerate() {
            let config = AnchorConfig {
                a: if i == 4 { 8 } else { 15 },
                ..AnchorConfig::default()
            };
            let chains = ChainConfig::default();
            for circular in [false, true] {
                let (shape, _, scanned, kept, low) =
                    scan_pairs(query, circular, config, chains, true, false).unwrap();
                let main = strand_entries(config.a, &kept);
                let below = strand_entries(config.a, &low);
                let silent = (!circular).then(|| {
                    shape.silent_runs(&TableScratch {
                        kept,
                        scanned,
                        ..TableScratch::default()
                    })
                });
                for parallel in [false, true] {
                    let (high, low) = if parallel {
                        pool.install(|| QueryTable::split(query, circular, config, chains))
                    } else {
                        QueryTable::split_serial(query, circular, config, chains)
                    }
                    .unwrap();
                    check_table(&high, &main);
                    check_table(&low, &below);
                    assert!(high.silent_runs.is_none() && low.silent_runs.is_none());
                    let (built, _) = pool
                        .install(|| {
                            QueryTable::build_into(
                                query,
                                circular,
                                config,
                                chains,
                                false,
                                parallel,
                                &mut scratch,
                            )
                        })
                        .unwrap();
                    check_table(&built, &main);
                    assert_eq!(built.silent_runs, silent);
                    built.recycle(&mut scratch);
                }
            }
        }
    }

    #[test]
    fn prefix_table_exact() {
        let mut query = random_bases(&mut rng(257), 86_000);
        query.copy_within(0..10_000, 30_000);
        query[50_000..70_000].fill(b'A');
        let anchors = AnchorConfig::default();
        let chains = ChainConfig::default();
        let (main, low) = QueryTable::split_serial(&query, true, anchors, chains).unwrap();
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(3)
            .build()
            .unwrap();
        let (high, below) = pool
            .install(|| QueryTable::split(&query, true, anchors, chains))
            .unwrap();
        for (serial, parallel) in [(&main, &high), (&low, &below)] {
            let slot = |s: &Slot| (s.key, s.start, s.count);
            assert!(
                serial
                    .slots
                    .iter()
                    .map(slot)
                    .eq(parallel.slots.iter().map(slot))
            );
            assert_eq!(serial.filter, parallel.filter);
            assert_eq!(serial.occurrences, parallel.occurrences);
            assert_eq!(serial.left, parallel.left);
            assert_eq!(serial.max_occurrences, parallel.max_occurrences);
            let (mut expected, mut actual) = (Vec::new(), Vec::new());
            find_anchors(serial, &query[500..1500], &mut expected, None, 16);
            find_anchors(parallel, &query[500..1500], &mut actual, None, 16);
            assert_eq!(actual, expected);
        }
    }

    #[test]
    fn table_scratch_exact() {
        let mut random = rng(0x5c2a_7c41);
        let queries = [
            random_bases(&mut random, 1_500),
            random_bases(&mut random, 80_000),
            random_bases(&mut random, 4_000),
        ];
        let anchors = AnchorConfig::default();
        let chains = ChainConfig::default();
        let mut scratch = TableScratch::default();
        for parallel in [false, true] {
            for query in &queries {
                let window = &query[100..900];
                let expected = QueryTable::new(query, false, anchors, chains).unwrap();
                let (built, low) = QueryTable::build_into(
                    query,
                    false,
                    anchors,
                    chains,
                    false,
                    parallel,
                    &mut scratch,
                )
                .unwrap();
                assert!(low.is_none());
                let (mut got, mut want) = (Vec::new(), Vec::new());
                find_anchors(&built, window, &mut got, None, 16);
                find_anchors(&expected, window, &mut want, None, 16);
                assert_eq!(got, want);
                assert_eq!(
                    count_anchors(&built, window),
                    count_anchors(&expected, window)
                );
                built.recycle(&mut scratch);
                assert!(scratch.slots.capacity() >= 16);
            }
        }
    }

    #[test]
    fn packed_anchors_match() {
        let mut random = rng(0x2b17_a0c4);
        let query = random_bases(&mut random, 300);
        let prefix = random_bases(&mut random, 25);
        let full = [
            prefix,
            query.clone(),
            reverse_complement(&query),
            random_bases(&mut random, 120),
        ]
        .concat();
        let mut packed = vec![0u8; full.len().div_ceil(4)];
        for (i, &base) in full.iter().enumerate() {
            packed[i / 4] |= (clean_base_code(base) as u8) << (2 * (i & 3));
        }
        // Split across uneven byte chunks to stress multi-block cursor transitions.
        let chunks = [&packed[..17], &packed[17..61], &packed[61..]];
        for a in [8u8, 15, 21] {
            for stride in [1u8, 2, 4, 8] {
                let config = AnchorConfig {
                    a,
                    stride,
                    min_entropy: 0.0,
                };
                let table = QueryTable::new(&query, false, config, ChainConfig::default()).unwrap();
                for start_base in [0usize, 1, 2, 3, 12, 13, 15, 65, 67, 68] {
                    for window_len in [0usize, usize::from(a), 50, full.len() - start_base] {
                        let slice = &full[start_base..start_base + window_len];
                        let (mut expected, mut actual) = (Vec::new(), Vec::new());
                        find_anchors(&table, slice, &mut expected, None, 16);
                        find_packed_anchors(
                            &table,
                            &chunks,
                            start_base,
                            window_len,
                            &mut actual,
                            None,
                            16,
                        );
                        assert_eq!(
                            actual, expected,
                            "a={a} stride={stride} start={start_base} len={window_len}"
                        );
                    }
                }
            }
        }
    }
}
