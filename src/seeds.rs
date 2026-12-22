//! Canonical k-mers, their exact seed keys, and the seeds of a contig: open-closed mod-minimizers
//! with a rank gate, and seeds of low-complexity stretches.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

// K-mers below the entropy limit yield in mixed windows. Low-complexity windows and runs
// get seeds too. A rank gate directs those seeds to the overflow tier.

#[path = "seeds_simd.rs"]
mod simd;

use serde::{Deserialize, Serialize};
use simd::clean_base_code;
#[cfg(test)]
use simd::is_acgt;
use std::collections::{HashMap, VecDeque};
use std::ops::Range;
use std::sync::{Mutex, OnceLock};
use thiserror::Error;

/// Errors of the seeds module.
#[derive(Clone, Debug, Error, PartialEq)]
pub enum SeedError {
    /// The seed scheme has a value outside its range.
    #[error("invalid seed scheme: {0}")]
    Scheme(&'static str),
}

/// How seeds are chosen: open-closed mod-minimizers of k-mers in windows of w k-mers, ordered
/// by the ranks of their 7-mers, and the entropy limit of an ordinary seed.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct SeedScheme {
    /// Bases per k-mer, 9 to 32.
    pub k: u8,
    /// K-mers per window (w), at least 3; with k > w, 7 + (k - 7) mod w must be odd and at least 9.
    pub w: u16,
    /// The lowest Shannon entropy (bits, 0 to 2) of an ordinary seed.
    pub min_entropy: f64,
    /// Open k-mers whose least 7-mer rank lies below this value form the main tier: 1 to 8192
    /// with k <= w, else 0 (no gate).
    pub gate_ranks: u16,
}

/// The rank gate of the main tier with k <= w.
pub const DEFAULT_GATE: u16 = 1024;

impl Default for SeedScheme {
    fn default() -> Self {
        Self::for_window(25, 90)
    }
}

impl SeedScheme {
    /// The scheme of k and w with the default entropy limit and the default gate where k <= w.
    pub fn for_window(k: u8, w: u16) -> Self {
        Self {
            k,
            w,
            min_entropy: 1.0,
            gate_ranks: match u16::from(k) <= w {
                true => DEFAULT_GATE,
                false => 0,
            },
        }
    }

    /// Checks that every value lies in its range and that the anchors are odd and at least 9.
    pub fn validate(&self) -> Result<(), SeedError> {
        if !(9..=32).contains(&self.k) {
            return Err(SeedError::Scheme("k must be 9 to 32"));
        }
        if self.w < 3 {
            return Err(SeedError::Scheme(
                "w (k-mers per window) must be at least 3",
            ));
        }
        if !(0.0..=2.0).contains(&self.min_entropy) {
            return Err(SeedError::Scheme("the entropy limit must be 0 to 2"));
        }
        let anchor = self.anchor_bases();
        if anchor < 9 || anchor.is_multiple_of(2) {
            return Err(SeedError::Scheme(
                "the anchor (k when k <= w, else 7 + (k - 7) mod w) must be odd and at least 9",
            ));
        }
        match u16::from(self.k) <= self.w {
            true if !(1..=RANK_COUNT).contains(&self.gate_ranks) => Err(SeedError::Scheme(
                "the gate ranks must be 1 to 8192 when k <= w",
            )),
            false if self.gate_ranks != 0 => {
                Err(SeedError::Scheme("the gate ranks must be 0 when k > w"))
            }
            _ => Ok(()),
        }
    }

    /// Bases of the anchors that order the windows: k when k <= w, else 7 + (k - 7) mod w, so the
    /// anchor that wins a window lies inside the k-mer it selects.
    pub(crate) fn anchor_bases(&self) -> usize {
        let (k, w) = (usize::from(self.k), usize::from(self.w));
        match k <= w {
            true => k,
            false => RANK_BASES + (k - RANK_BASES) % w,
        }
    }

    /// An ungated key belongs in the Bloom filter if either endpoint ties or beats every
    /// interior anchor. The order and the pair of endpoints are strand symmetric.
    pub(crate) fn endpoint_wins(self, key: u64) -> bool {
        let k = usize::from(self.k);
        let anchor = self.anchor_bases();
        if k <= anchor + 1 {
            return true;
        }
        let word = strand_word(unmix_key(key, self.tier_widths().main), k);
        let ranks = ranks();
        let count = k - RANK_BASES + 1;
        let mut r = [0u16; 32];
        let mut w = word;
        for slot in &mut r[..count] {
            *slot = ranks[(w & 0x3fff) as usize];
            w >>= 2;
        }
        let span = anchor - RANK_BASES;
        let last = k - anchor;
        let endpoint = slice_class(&r[..=span]).min(slice_class(&r[last..=last + span]));
        // Only an open anchor beats an open endpoint, and its lower rank lies at its middle.
        let (open, middle) = (endpoint >> 13 == 0, span.div_ceil(2));
        (1..last).all(|at| {
            (open && r[at + middle] >= endpoint) || endpoint <= slice_class(&r[at..=at + span])
        })
    }

    pub(crate) fn endpoint_orders(self, key: u64) -> (u16, u16) {
        let k = usize::from(self.k);
        let anchor = self.anchor_bases();
        let word = strand_word(unmix_key(key, self.tier_widths().main), k);
        let mask = kmer_mask(anchor as u32);
        let first = anchor_class(word & mask, anchor);
        let last = anchor_class(word >> (2 * (k - anchor)), anchor);
        (first, last)
    }

    /// The expected share of k-mers that are seeds: the cached density on a fixed random sequence.
    pub fn expected_density(&self) -> f64 {
        cached_density(*self).unwrap_or(2.0 / (f64::from(self.w) + 1.0))
    }

    /// The key widths of each tier, at least 8 bits: a gated main key holds the rank of its middle
    /// 7-mer and both flanks, any other key 2 k bits, less one with odd k.
    pub fn tier_widths(&self) -> KeyWidths {
        let k = u32::from(self.k);
        let strand = (2 * k - k % 2).max(8);
        match self.gate_ranks {
            0 => KeyWidths {
                main: strand,
                overflow: 0,
            },
            gate => {
                let flanks = 2 * k.saturating_sub(RANK_BASES as u32);
                let rank_bits = u16::BITS - (gate - 1).leading_zeros();
                KeyWidths {
                    main: (flanks + rank_bits).max(8),
                    overflow: strand,
                }
            }
        }
    }
}

/// Bits of the stored seed keys of each tier: exact, reversible codes of canonical k-mers.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct KeyWidths {
    /// Bits of a main-tier key.
    pub main: u32,
    /// Bits of an overflow-tier key, or 0 without a rank gate, where all keys lie in the main tier.
    pub overflow: u32,
}

impl KeyWidths {
    /// Whether the seed key `key` lies in the overflow tier. Only a gated scheme has that tier and
    /// tags its keys in bit 63, above every key of either tier.
    #[inline(always)]
    pub fn is_overflow(self, key: u64) -> bool {
        self.overflow != 0 && key >= OVERFLOW_TAG
    }

    /// Bits of the keys of the overflow tier when `overflow`, else of the main tier.
    pub fn bits(self, overflow: bool) -> u32 {
        match overflow {
            true => self.overflow,
            false => self.main,
        }
    }

    /// The key within its tier: the seed key without the tag of the overflow tier.
    #[inline(always)]
    pub fn payload(self, key: u64) -> u64 {
        match self.overflow {
            0 => key,
            _ => key & !OVERFLOW_TAG,
        }
    }
}

/// The tag of an overflow-tier seed key, so the keys of both tiers sort main tier first.
pub(crate) const OVERFLOW_TAG: u64 = 1 << 63;

/// A canonical k-mer with its seed key at a position of a sequence.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct Kmer {
    /// The seed key of the canonical k-mer: its exact code within its tier, with the tag of the
    /// overflow tier where it lies there.
    pub hash: u64,
    /// Start of the k-mer in the sequence.
    pub position: u64,
    /// The canonical k-mer is the reverse complement of the k-mer read on the sequence.
    pub reverse: bool,
}

/// Chooses seeds and query k-mers with one seed scheme.
pub struct Seeder {
    scheme: SeedScheme,
    /// Bitset of whether a k-mer passes the entropy limit, by its count of A, C and G (T is the rest).
    passes: Vec<u64>,
    /// Every composition with at most this many of each base passes.
    safe_max: u8,
    /// The rank gate of the main tier of open-closed seeds with k <= w.
    gate: Option<Box<RankGate>>,
    /// Bits of the keys of each tier.
    widths: KeyWidths,
    keys: KeyPacking,
    main_mix: KeyMixer,
    strand_mix: KeyMixer,
    /// The expected share of k-mers that are seeds.
    density: f64,
}

/// Batch size emitted by [`Seeder::query_key_batches`].
pub(crate) const HASH_BATCH: usize = 1024;

impl Seeder {
    /// Prepares the entropy table, the rank gate and the seed density of a valid scheme.
    pub fn new(scheme: SeedScheme) -> Result<Self, SeedError> {
        let mut seeder = Self::build(scheme)?;
        seeder.density = scheme.expected_density();
        Ok(seeder)
    }

    /// The seeder of a valid scheme without its seed density.
    fn build(scheme: SeedScheme) -> Result<Self, SeedError> {
        scheme.validate()?;
        let k = usize::from(scheme.k);
        let side = k + 1;
        let total = side * side * side;
        let mut passes = vec![0u64; total.div_ceil(64)];
        let mut safe_max = scheme.k;
        for a in 0..=k {
            for c in 0..=k - a {
                for g in 0..=k - a - c {
                    let counts = [a, c, g, k - a - c - g];
                    if shannon_entropy(counts, k) >= scheme.min_entropy {
                        let idx = (a * side + c) * side + g;
                        passes[idx >> 6] |= 1u64 << (idx & 63);
                    } else {
                        let largest = a.max(c).max(g).max(counts[3]);
                        safe_max = safe_max.min(largest as u8 - 1);
                    }
                }
            }
        }
        let gate = (scheme.gate_ranks != 0)
            .then(|| Box::new(RankGate::new(usize::from(scheme.k), scheme.gate_ranks)));
        let widths = scheme.tier_widths();
        Ok(Self {
            scheme,
            passes,
            safe_max,
            gate,
            widths,
            keys: KeyPacking::new(k),
            main_mix: KeyMixer::new(widths.main),
            strand_mix: KeyMixer::new(widths.bits(widths.overflow != 0)),
            density: 0.0,
        })
    }

    /// The expected share of k-mers that are seeds, as `SeedScheme::expected_density` gives it.
    pub fn density(&self) -> f64 {
        self.density
    }

    /// The share of the k-mers of a fixed random sequence that are seeds.
    fn measured_density(&self) -> f64 {
        let mut state = 0x6a61_6d20_7365_6564u64;
        let bases: Vec<u8> = (0..DENSITY_BASES)
            .map(|_| {
                let mixed = splitmix(state);
                state = state.wrapping_add(MIX_ADD);
                b"ACGT"[(mixed >> 62) as usize]
            })
            .collect();
        let mut seeds = 0u64;
        self.seeds(&bases, |_| seeds += 1);
        let kmers = DENSITY_BASES + 1 - usize::from(self.scheme.k);
        seeds as f64 / kmers as f64
    }

    /// The scheme this seeder uses.
    pub fn scheme(&self) -> SeedScheme {
        self.scheme
    }

    /// Bits of the keys of each tier.
    pub fn widths(&self) -> KeyWidths {
        self.widths
    }

    /// The seed key of a k-mer read as `forward` and `reverse` that `passes` the entropy limit or
    /// not; only one that passes may open the gate of the main tier. Ordinary seeds get their key
    /// through the same `ranked_key` from their anchor order, so seeds and queries meet.
    #[inline(always)]
    fn seed_key(&self, forward: u64, reverse: u64, passes: bool) -> u64 {
        let rank = match &self.gate {
            Some(gate) if passes => gate.open_rank(forward),
            _ => None,
        };
        self.ranked_key(forward, reverse, rank)
    }

    /// The seed key of a k-mer read as `forward` and `reverse`: in the main tier with the `rank`
    /// of its middle 7-mer when it opens the gate, or when the scheme has none; else tagged in the
    /// overflow tier.
    #[inline(always)]
    fn ranked_key(&self, forward: u64, reverse: u64, rank: Option<u16>) -> u64 {
        if let Some(rank) = rank {
            return self
                .main_mix
                .mix(self.keys.rank_code(forward, reverse, rank));
        }
        let packed = if self.scheme.k.is_multiple_of(2) {
            forward.min(reverse)
        } else {
            self.keys.strand_odd(forward, reverse)
        };
        self.mix_strand(packed)
    }

    #[inline(always)]
    fn mix_strand(&self, packed: u64) -> u64 {
        (u64::from(self.gate.is_some()) << 63) | self.strand_mix.mix(packed)
    }

    #[inline(always)]
    fn query_hash(&self, forward: u64, reverse: u64) -> u64 {
        let rank = self
            .gate
            .as_ref()
            .and_then(|gate| gate.open_rank(forward))
            .filter(|_| self.passes_entropy(forward));
        self.ranked_key(forward, reverse, rank)
    }

    /// Whether a k-mer with counts `a`, `c`, `g` reaches the entropy limit.
    #[inline(always)]
    fn passes_counts(&self, a: usize, c: usize, g: usize) -> bool {
        let side = usize::from(self.scheme.k) + 1;
        let idx = (a * side + c) * side + g;
        (self.passes[idx >> 6] >> (idx & 63)) & 1 != 0
    }

    /// Whether a 2-bit k-mer reaches the entropy limit.
    fn passes_entropy(&self, kmer: u64) -> bool {
        let [a, c, g, _] = self.base_counts(kmer);
        self.passes_counts(a as usize, c as usize, g as usize)
    }

    fn base_counts(&self, kmer: u64) -> [u32; 4] {
        let k = u32::from(self.scheme.k);
        let mask = kmer_mask(k) & 0x5555_5555_5555_5555;
        let (high, low) = ((kmer >> 1) & mask, kmer & mask);
        let t = (high & low).count_ones();
        let g = (high & !low).count_ones();
        let c = (!high & low & mask).count_ones();
        let a = k - t - g - c;
        [a, c, g, t]
    }

    /// Calls `emit` for every seed of a contig, run by run in ascending position: the open-closed
    /// mod-minimizer among the k-mers above the entropy limit of each window of w k-mers of a clean
    /// run, or of a run shorter than one. Seeds of low-complexity stretches follow.
    pub fn seeds(&self, contig: &[u8], emit: impl FnMut(Kmer)) {
        self.seeds_into(contig, &mut SeedScratch::new(self.scheme), emit);
    }

    pub(crate) fn seeds_into(
        &self,
        contig: &[u8],
        scratch: &mut SeedScratch,
        emit: impl FnMut(Kmer),
    ) {
        self.seeds_with(contig, scratch, simd::has_avx2(), emit);
    }

    fn seeds_with(
        &self,
        contig: &[u8],
        scratch: &mut SeedScratch,
        use_avx2: simd::Avx2Flag,
        mut emit: impl FnMut(Kmer),
    ) {
        let k = usize::from(self.scheme.k);
        let SeedScratch { scan, low } = scratch;
        low.seeds.clear();
        low.minimizer.reset();
        low.passing = false;
        let mut start = 0;
        while start < contig.len() {
            let end = start + simd::scan_bases(&contig[start..], use_avx2);
            if end - start >= k {
                let run = &contig[start..end];
                self.open_closed(run, start, &mut emit, low, scan, use_avx2);
            }
            start = end + 1;
        }
        for &entry in &low.seeds {
            emit(self.low_seed(entry, contig));
        }
    }

    /// Calls `emit` for every k-mer of a query, in order, with the key that a seed of it has.
    pub fn query_kmers(&self, query: &[u8], mut emit: impl FnMut(Kmer)) {
        kmers(query, self.scheme.k, |code| emit(self.query_kmer(code)));
    }

    /// Pack only endpoint winners and possible exceptions, reusing `scan`. The caller sorts hits.
    pub(crate) fn endpoint_keys_with(
        &self,
        query: &[u8],
        table: Option<ExceptionTable<'_>>,
        scan: &mut BlockScan,
        mut emit: impl FnMut(u64, bool),
    ) {
        let k = scan.k;
        let last = k - scan.anchor;
        debug_assert!(last >= 3);
        let vector = simd::has_avx2();
        #[cfg(target_arch = "x86_64")]
        let use_avx2 = std::arch::is_x86_feature_detected!("avx2");
        #[cfg(not(target_arch = "x86_64"))]
        let use_avx2 = false;
        let mut start = 0;
        while start < query.len() {
            let end = start + simd::scan_bases(&query[start..], vector);
            let run = &query[start..end];
            start = end + 1;
            let count = run.len().saturating_sub(k - 1);
            for offset in (0..count).step_by(BLOCK_WINDOWS) {
                let len = (count - offset).min(BLOCK_WINDOWS);
                scan.fill(&run[offset..offset + len + k - 1], vector);
                let orders = &scan.orders;
                let interior = simd::sliding_least_from(
                    &orders[1..orders.len() - 1],
                    last - 1,
                    &mut scan.sides,
                    &mut scan.spare_ranks,
                    vector,
                );
                let key = |at: usize| self.endpoint_key(&scan.codes[at..at + k], k);
                for at in (0..len).step_by(16) {
                    let lanes = (len - at).min(16);
                    let mut wins = simd::endpoint_mask(
                        &orders[at..],
                        &orders[at + last..],
                        &interior[at..],
                        vector,
                    );
                    if let Some(table) = table {
                        let mut mask =
                            table.probe_lanes(&orders[at..], &orders[at + last..], lanes, use_avx2);
                        while mask != 0 {
                            let lane = mask.trailing_zeros() as usize;
                            mask &= mask - 1;
                            if wins & (1 << (2 * lane)) == 0 {
                                emit(key(at + lane), false);
                            }
                        }
                    }
                    while wins != 0 {
                        let lane = wins.trailing_zeros() as usize / 2;
                        wins &= wins - 1;
                        emit(key(at + lane), true);
                    }
                }
            }
        }
    }

    #[inline(always)]
    fn endpoint_key(&self, codes: &[u8], k: usize) -> u64 {
        let forward = pack_codes(codes);
        let packed = if k.is_multiple_of(2) {
            forward.min(reverse_code(forward, k))
        } else if forward & self.keys.middle_high == 0 {
            self.keys.pack_strand(forward)
        } else {
            self.keys.pack_strand(reverse_code(forward, k))
        };
        self.mix_strand(packed)
    }

    /// A gated shard without overflow keys needs only the open, passing k-mers.
    pub(crate) fn gated_main(&self, query: &[u8], mut emit: impl FnMut(u64)) {
        let gate = self.gate.as_ref().unwrap();
        kmers(query, self.scheme.k, |code| {
            if let Some(rank) = gate.open_rank(code.forward)
                && self.passes_entropy(code.forward)
            {
                emit(self.ranked_key(code.forward, code.reverse, Some(rank)));
            }
        });
    }

    /// Streams the seed keys of every k-mer of `query` in order, invoking `emit` with non-empty
    /// slices of up to `BATCH` keys so callers can probe filters in prefetched batches without
    /// per-k-mer position/strand packing or closure branches.
    #[inline(never)]
    pub(crate) fn query_key_batches<const BATCH: usize>(
        &self,
        query: &[u8],
        mut emit: impl FnMut(&[u64]),
    ) {
        const { assert!(BATCH >= 8) };
        let mut batch = vec![0u64; BATCH];
        match &self.gate {
            None => {
                let mut count = 0;
                kmers(query, self.scheme.k, |code| {
                    batch[count] = self.ranked_key(code.forward, code.reverse, None);
                    count += 1;
                    if count == BATCH {
                        emit(&batch);
                        count = 0;
                    }
                });
                if count != 0 {
                    emit(&batch[..count]);
                }
            }
            Some(gate) if self.scheme.k == 25 => {
                self.gated_batches(query, &mut batch, emit, |forward, reverse, lanes| {
                    self.emit_octet_k25(gate, forward, reverse, lanes)
                });
            }
            Some(gate) => self.gated_batches(query, &mut batch, emit, |forward, reverse, lanes| {
                self.emit_octet(gate, forward, reverse, lanes, self.keys, self.strand_mix)
            }),
        }
    }

    fn gated_batches(
        &self,
        query: &[u8],
        batch: &mut [u64],
        mut emit: impl FnMut(&[u64]),
        mut octet: impl FnMut([u64; 8], [u64; 8], &mut [u64]),
    ) {
        let k = usize::from(self.scheme.k);
        let mask = kmer_mask(k as u32);
        let shift = 2 * (k - 1);
        let use_avx2 = simd::has_avx2();
        let mut codes = [0u8; CODE_BLOCK];
        let (mut count, mut start) = (0, 0);
        while start < query.len() {
            let end = start + simd::scan_bases(&query[start..], use_avx2);
            let run = &query[start..end];
            start = end + 1;
            if run.len() < k {
                continue;
            }
            let (mut forward, mut reverse) = (0, 0);
            let mut roll = |code: u64| {
                forward = ((forward << 2) | code) & mask;
                reverse = (reverse >> 2) | ((3 ^ code) << shift);
                (forward, reverse)
            };
            for &byte in &run[..k - 1] {
                roll(clean_base_code(byte));
            }
            let mut rest = &run[k - 1..];
            while !rest.is_empty() {
                let len = rest.len().min(CODE_BLOCK).min(batch.len() - count);
                simd::encode_bases(&rest[..len], &mut codes[..len], use_avx2);
                rest = &rest[len..];
                let (octets, tail) = codes[..len].as_chunks::<8>();
                for bases in octets {
                    let (mut forwards, mut reverses) = ([0; 8], [0; 8]);
                    for lane in 0..8 {
                        (forwards[lane], reverses[lane]) = roll(u64::from(bases[lane]));
                    }
                    octet(forwards, reverses, &mut batch[count..count + 8]);
                    count += 8;
                }
                for &base in tail {
                    let (forward, reverse) = roll(u64::from(base));
                    batch[count] = self.query_hash(forward, reverse);
                    count += 1;
                }
                if count == batch.len() {
                    emit(batch);
                    count = 0;
                }
            }
        }
        if count != 0 {
            emit(&batch[..count]);
        }
    }

    #[inline(always)]
    fn emit_octet_k25(
        &self,
        gate: &RankGate,
        forwards: [u64; 8],
        reverses: [u64; 8],
        lanes: &mut [u64],
    ) {
        // The strand choice saves one bit, so a packed 25-mer needs 49 bits.
        debug_assert_eq!(self.widths.overflow, 49);
        self.emit_octet(
            gate,
            forwards,
            reverses,
            lanes,
            KeyPacking::new(25),
            KeyMixer::new(49),
        )
    }

    #[inline(always)]
    fn emit_octet(
        &self,
        gate: &RankGate,
        forwards: [u64; 8],
        reverses: [u64; 8],
        lanes: &mut [u64],
        keys: KeyPacking,
        mixer: KeyMixer,
    ) {
        let mut hits = 0u8;
        for lane in 0..8 {
            let forward = forwards[lane];
            let middle = ((forward & keys.rank_middle) >> keys.rank_flank) as usize;
            hits |= u8::from(gate.below_hit(middle)) << lane;
            lanes[lane] = OVERFLOW_TAG | mixer.mix(keys.strand_odd(forward, reverses[lane]));
        }
        while hits != 0 {
            let lane = hits.trailing_zeros() as usize;
            hits &= hits - 1;
            let forward = forwards[lane];
            let middle = ((forward & keys.rank_middle) >> keys.rank_flank) as usize;
            if let Some(rank) = gate.open_rank_rest(forward, middle)
                && self.passes_entropy(forward)
            {
                lanes[lane] = self
                    .main_mix
                    .mix(keys.rank_code(forward, reverses[lane], rank));
            }
        }
    }

    /// Calls `emit` for every k-mer with one substitution against a k-mer of the query (3 k per
    /// query k-mer), at the start of the query k-mer, so a seed with one mismatch is found too.
    #[cfg(test)]
    pub fn query_neighbours(&self, query: &[u8], mut emit: impl FnMut(Kmer)) {
        kmers(query, self.scheme.k, |code| {
            self.substitutions(code, &mut emit)
        });
    }

    #[cfg(test)]
    fn substitutions(&self, code: KmerCode, emit: &mut impl FnMut(Kmer)) {
        for base in 0..usize::from(self.scheme.k) {
            for change in 1..4u64 {
                emit(self.query_kmer(code.changed(self.keys.flank, base, change)));
            }
        }
    }

    /// Calls `emit` for every k-mer with two substitutions against a k-mer of the query (9 k (k - 1)
    /// / 2 per query k-mer), at the start of the query k-mer, so a seed with two mismatches is found.
    #[cfg(test)]
    pub fn query_neighbours_two(&self, query: &[u8], mut emit: impl FnMut(Kmer)) {
        let k = usize::from(self.scheme.k);
        kmers(query, self.scheme.k, |code| {
            for first in 0..k {
                for second in first + 1..k {
                    for a in 1..4u64 {
                        for b in 1..4u64 {
                            let forward =
                                (a << (2 * (k - 1 - first))) ^ (b << (2 * (k - 1 - second)));
                            let reverse = (a << (2 * first)) ^ (b << (2 * second));
                            emit(self.query_kmer(KmerCode {
                                forward: code.forward ^ forward,
                                reverse: code.reverse ^ reverse,
                                ..code
                            }));
                        }
                    }
                }
            }
        });
    }

    /// Calls `emit` for every k-mer one indel away from the query at a start of the query: a
    /// base inserted into, or removed from, the inside of k bases. With `substituted`, also every
    /// k-mer one substitution away from those.
    #[cfg(test)]
    pub fn query_neighbours_indel(
        &self,
        query: &[u8],
        substituted: bool,
        mut emit: impl FnMut(Kmer),
    ) {
        for start in 0..query.len() {
            self.query_neighbours_indel_at(&query[start..], substituted, |mut kmer| {
                kmer.position = start as u64;
                emit(kmer);
            });
        }
    }

    /// Calls `emit` for each internal indel at the first start, optionally with one substitution.
    #[cfg(test)]
    pub fn query_neighbours_indel_at(
        &self,
        query: &[u8],
        substituted: bool,
        mut emit: impl FnMut(Kmer),
    ) {
        let k = usize::from(self.scheme.k);
        if let Some(window) = QueryWindow::new(query, k) {
            window.indels(k, |code| {
                let code = KmerCode::first(code.forward, k);
                emit(self.query_kmer(code));
                if substituted {
                    self.substitutions(code, &mut emit);
                }
            });
        }
    }

    /// Only substitutions are strand symmetric. For indels keep both end codes, with
    /// OTHER marking each missing base independently, even when k + 1 exceeds 32.
    pub(crate) fn window_key(&self, query: &[u8], mode: u8) -> Option<(u64, u8)> {
        let window = QueryWindow::new(query, self.keys.flank + 1)?;
        if mode != 3 {
            return Some((window.exact?.canonical(), 0));
        }
        let last = window.exact.map_or(OTHER, |code| (code.forward & 3) as u8);
        let trailing = window.trailing.map_or(OTHER, |base| base as u8);
        Some((window.kept, last | (trailing << 3)))
    }

    /// Emits all keys at the first start, retaining the multiplicity of indel variants.
    #[inline(always)]
    pub(crate) fn emit_lookups(
        &self,
        query: &[u8],
        level: usize,
        indels: bool,
        reject_overflow: impl FnOnce(&QueryWindow) -> bool,
        emit: impl FnMut(u64, bool),
    ) -> u64 {
        let k = usize::from(self.scheme.k);
        let Some(window) = QueryWindow::new(query, k) else {
            return 0;
        };
        let mut sink = ChangeSink {
            seeder: self,
            main_only: self.gate.is_some() && reject_overflow(&window),
            emit,
            packed: [0; 4],
            pending: 0,
        };
        // Two edits, including replacing an end base through an indel, leave at worst
        // (13, 11, 1, 0). A maximum of 12 can instead reach (13, 12, 0, 0).
        let safe = level >= 2
            && k == 25
            && self.scheme.min_entropy == 1.0
            && window
                .exact
                .is_some_and(|code| self.base_counts(code.forward).iter().all(|&n| n <= 11));
        let mut count = 0;
        if let Some(code) = window.exact {
            sink.exact(code, safe);
            count = 1;
            if level >= 1 {
                let changes = Substitutions::new(self, code, safe);
                changes.emit_one_change(&mut sink);
                count += 3 * k;
                if level >= 2 {
                    changes.emit_two_changes(&mut sink);
                    count += 9 * k * (k - 1) / 2;
                }
            }
        }
        if level >= 2 && indels {
            window.indels(
                k,
                #[inline(always)]
                |code| {
                    sink.exact(code, safe);
                    Substitutions::new(self, code, safe).emit_one_change(&mut sink);
                    count += 1 + 3 * k;
                },
            );
        }
        sink.finish();
        count as u64
    }

    /// The seed key and strand of one query k-mer.
    fn query_kmer(&self, code: KmerCode) -> Kmer {
        Kmer {
            hash: self.query_hash(code.forward, code.reverse),
            position: code.position as u64,
            reverse: code.reverse < code.forward,
        }
    }

    /// Emits the open-closed seeds of a clean run of at least k bases at `offset` in ascending
    /// position, block by block, and records the seeds of its low-complexity stretches:
    /// those of full windows, and with no k-mer above the entropy limit that of the whole run.
    fn open_closed(
        &self,
        run: &[u8],
        offset: usize,
        emit: &mut impl FnMut(Kmer),
        low: &mut LowRuns,
        scan: &mut BlockScan,
        use_avx2: simd::Avx2Flag,
    ) {
        let (k, w) = (usize::from(self.scheme.k), usize::from(self.scheme.w));
        let kmers = run.len() + 1 - k;
        low.passing = false;
        if kmers < w {
            scan.fill(run, use_avx2);
            self.low_kmers(scan, kmers, offset, low, use_avx2);
            self.short_run(scan, kmers, offset, emit);
        } else {
            let windows = kmers + 1 - w;
            let (mut first, mut last) = (0, usize::MAX);
            while first < windows {
                let count = BLOCK_WINDOWS.min(windows - first);
                scan.fill(&run[first..first + count + w + k - 2], use_avx2);
                let block_kmers = match first + count == windows {
                    true => kmers - first,
                    false => count,
                };
                self.low_kmers(scan, block_kmers, offset + first, low, use_avx2);
                if scan.anchor == scan.k {
                    self.scan_same_anchor(scan, (first, count), &mut last, offset, emit, use_avx2);
                } else {
                    scan.window_keys(count, use_avx2);
                    for at in 0..count {
                        let Some(best) = scan.window_kmer(at) else {
                            continue;
                        };
                        let Some(best) = (scan.all_pass || scan.passes[best])
                            .then_some(best)
                            .or_else(|| scan.passing_kmer(at))
                        else {
                            continue;
                        };
                        if first + best != last {
                            last = first + best;
                            self.emit_kmer(scan, best, offset + first, emit);
                        }
                    }
                }
                first += count;
            }
        }
        let short = low.minimizer.finish();
        if !low.passing {
            low.seeds.extend(short);
        }
    }

    /// Fast path when `anchor == k`: computes one `u16` sliding minimum over `orders` and scans
    /// unique-minimum runs in one AVX2 pass instead of packing and reducing two `u32` arrays.
    fn scan_same_anchor(
        &self,
        scan: &mut BlockScan,
        (first, count): (usize, usize),
        last: &mut usize,
        offset: usize,
        emit: &mut impl FnMut(Kmer),
        use_avx2: simd::Avx2Flag,
    ) {
        let span = scan.span;
        if span == 1 {
            scan.win_mins.clear();
            scan.win_mins.extend_from_slice(&scan.orders[..count]);
        } else {
            let _ = simd::sliding_least_from(
                &scan.orders,
                span,
                &mut scan.win_mins,
                &mut scan.spare_ranks,
                use_avx2,
            );
        }
        debug_assert_eq!(scan.win_mins.len(), count);
        simd::scan_min_u16(
            &scan.orders,
            &scan.win_mins,
            span,
            LOW_ORDER,
            &mut scan.win_picks,
            use_avx2,
        );
        for idx in 0..scan.win_picks.len() {
            let entry = scan.win_picks[idx];
            let best = if entry & simd::TIE_MARK == 0 {
                entry as usize
            } else {
                let at = (entry & !simd::TIE_MARK) as usize;
                let least = scan.win_mins[at];
                let left = at
                    + scan.orders[at..at + span]
                        .iter()
                        .position(|&v| v == least)
                        .unwrap_or(0);
                scan.tied_kmer(at, left, least)
            };
            if first + best != *last {
                *last = first + best;
                self.emit_kmer(scan, best, offset + first, emit);
            }
        }
    }

    /// Selects once in a run shorter than one window, among the anchors whose k-mer it holds and
    /// reaches the entropy limit.
    fn short_run(
        &self,
        scan: &mut BlockScan,
        kmers: usize,
        offset: usize,
        emit: &mut impl FnMut(Kmer),
    ) {
        let w = scan.w;
        let held = |at: &usize| at % w < kmers && (scan.all_pass || scan.passes[at % w]);
        let orders = &scan.orders;
        let Some(least) = (0..orders.len()).filter(held).map(|at| orders[at]).min() else {
            return;
        };
        let tied = (0..orders.len()).filter(|at| held(at) && orders[*at] == least);
        let best = tied.min_by_key(|&at| (scan.anchor_key(at), scan.kmer_key(at % w)));
        if let Some(best) = best {
            self.emit_kmer(scan, best % w, offset, emit);
        }
    }

    /// Emits the k-mer at `at` of the block at `offset`, above the entropy limit, as a seed. With
    /// k <= w its anchor order is the rank of its middle 7-mer when it opens the gate.
    #[inline]
    fn emit_kmer(&self, scan: &BlockScan, at: usize, offset: usize, emit: &mut impl FnMut(Kmer)) {
        debug_assert!(scan.all_pass || scan.passes[at]);
        let (forward, reverse) = code_pair(&scan.codes[at..], scan.k);
        let order = scan.orders[at];
        let rank = (order < self.scheme.gate_ranks).then_some(order);
        debug_assert!((self.gate.as_ref()).is_none_or(|gate| gate.open_rank(forward) == rank));
        emit(Kmer {
            hash: self.ranked_key(forward, reverse, rank),
            position: (offset + at) as u64,
            reverse: reverse < forward,
        });
    }

    /// Record entropy passes and feed the first `kmers` to the low-complexity scanner.
    /// When anchor == k, low-complexity k-mers take `LOW_ORDER` so they yield in mixed windows.
    fn low_kmers(
        &self,
        scan: &mut BlockScan,
        kmers: usize,
        offset: usize,
        low: &mut LowRuns,
        use_avx2: simd::Avx2Flag,
    ) {
        let k = scan.k;
        let delta = |code: u8| COUNT_DELTA[usize::from(code & 3)];
        let codes = &scan.codes;
        scan.all_pass = true;
        if self.safe_max < self.scheme.k {
            let done = simd::safe_kmer_prefix(codes, k, self.safe_max, &self.passes, use_avx2);
            if done < codes.len() + 1 - k {
                // Each byte holds at most 32. Adding the bias sets its high bit exactly above
                // the safe count and cannot carry into the next byte.
                let bias = 0x0101_0101 * u32::from(127 - self.safe_max);
                let mut counts: u32 = codes[done..done + k - 1]
                    .iter()
                    .map(|&code| delta(code))
                    .sum();
                for (step, (&incoming, &outgoing)) in
                    codes[done + k - 1..].iter().zip(&codes[done..]).enumerate()
                {
                    let at = done + step;
                    counts += delta(incoming);
                    let pass = (counts + bias) & 0x8080_8080 == 0
                        || self.passes_counts(
                            (counts & 255) as usize,
                            ((counts >> 8) & 255) as usize,
                            ((counts >> 16) & 255) as usize,
                        );
                    counts -= delta(outgoing);
                    if scan.all_pass {
                        if pass {
                            continue;
                        }
                        scan.all_pass = false;
                        scan.passes.clear();
                        scan.passes.reserve(codes.len() + 1 - k);
                        scan.passes.resize(at, true);
                    }
                    scan.passes.push(pass);
                }
            }
        }
        if scan.all_pass {
            low.passing = true;
            low.minimizer.reset();
            return;
        }
        if scan.anchor == k {
            for (order, &passes) in scan.orders.iter_mut().zip(&scan.passes) {
                if !passes {
                    *order = LOW_ORDER;
                }
            }
        }
        for (at, &passes) in scan.passes[..kmers].iter().enumerate() {
            if !passes {
                self.push_low(&scan.codes[at..], offset + at, low);
            } else if !low.minimizer.is_empty() {
                low.minimizer.reset();
            }
            low.passing |= passes;
        }
    }

    /// Pushes the k-mer at the start of `codes`, below the entropy limit, to the minimizer of
    /// its low-complexity stretch, which gives the seeds of full windows.
    #[cold]
    fn push_low(&self, codes: &[u8], position: usize, low: &mut LowRuns) {
        let (forward, reverse) = code_pair(codes, usize::from(self.scheme.k));
        let entry = MinEntry {
            hash: jamhash::jamhash_u64(forward.min(reverse)),
            pos_flags: position as u64 | (u64::from(reverse < forward) << REVERSE_SHIFT),
        };
        let full = low.minimizer.push(entry);
        low.seeds.extend(full);
    }

    /// The seed of a low-complexity stretch at `entry`, its k-mer read again from `contig`. Below
    /// the entropy limit, it takes the overflow tier of a gated scheme.
    fn low_seed(&self, entry: MinEntry, contig: &[u8]) -> Kmer {
        let position = entry.pos_flags & POS_MASK;
        let bases = &contig[position as usize..][..usize::from(self.scheme.k)];
        let code = |word, &base: &u8| (word << 2) | u64::from(CODE[usize::from(base)]);
        let forward = bases.iter().fold(0, code);
        Kmer {
            hash: self.seed_key(forward, reverse_code(forward, bases.len()), false),
            position,
            reverse: entry.pos_flags & REVERSE_BIT != 0,
        }
    }
}

/// One start can have insertion neighbours even when its last base is missing or ambiguous.
pub(crate) struct QueryWindow {
    kept: u64,
    kept_reverse: u64,
    exact: Option<KmerCode>,
    trailing: Option<u64>,
}

impl QueryWindow {
    #[inline]
    fn new(query: &[u8], k: usize) -> Option<Self> {
        let mut codes = [OTHER; 33];
        for (code, &byte) in codes[..=k].iter_mut().zip(query) {
            *code = CODE[usize::from(byte)];
        }
        let mut kept = 0;
        for &code in &codes[..k - 1] {
            if code == OTHER {
                return None;
            }
            kept = (kept << 2) | u64::from(code);
        }
        let kept_reverse = reverse_code(kept, k - 1);
        let last = u64::from(codes[k - 1]);
        let exact = (codes[k - 1] != OTHER).then_some(KmerCode {
            position: 0,
            forward: (kept << 2) | last,
            reverse: kept_reverse | ((last ^ 3) << (2 * (k - 1))),
        });
        let trailing = (codes[k] != OTHER).then_some(u64::from(codes[k]));
        Some(Self {
            kept,
            kept_reverse,
            exact,
            trailing,
        })
    }

    /// Two edits can spoil at most two of the four target blocks. Orient each source
    /// before extracting blocks because the last block is longer.
    pub(crate) fn matches_pairs(&self, indels: bool, mut test: impl FnMut(u64) -> bool) -> bool {
        if let Some(code) = self.exact {
            for word in [code.forward, code.reverse] {
                if target_pairs(word, &mut test) {
                    return true;
                }
            }
        }
        if !indels {
            return false;
        }
        for word in [self.kept, self.kept_reverse] {
            if shifted_pairs(word << 2, word, true, true, &mut test) {
                return true;
            }
        }
        if let (Some(code), Some(last)) = (self.exact, self.trailing) {
            let longer = (code.forward << 2) | last;
            let reverse = reverse_code(longer, 26);
            // The unshifted forward prefix and reverse suffix were tested at length 25.
            return shifted_pairs(longer >> 2, longer, false, true, &mut test)
                || shifted_pairs(reverse >> 2, reverse, true, false, &mut test);
        }
        false
    }

    #[inline(always)]
    fn indels(&self, k: usize, mut emit: impl FnMut(KmerCode)) {
        for at in 1..k - 1 {
            let shift = 2 * (k - 1 - at);
            let mask = (1 << shift) - 1;
            let split = ((self.kept & !mask) << 2) | (self.kept & mask);
            let low = (1 << (2 * at)) - 1;
            let reverse = ((self.kept_reverse & !low) << 2) | (self.kept_reverse & low);
            for added in 0..4 {
                emit(KmerCode {
                    position: 0,
                    forward: split | (added << shift),
                    reverse: reverse | ((added ^ 3) << (2 * at)),
                });
            }
        }
        if let (Some(code), Some(trailing)) = (self.exact, self.trailing) {
            // At k = 32 the prefix keeps the two bits shifted out of the longer word.
            let longer = (code.forward << 2) | trailing;
            let reverse = (code.reverse >> 2) | ((trailing ^ 3) << (2 * (k - 1)));
            for at in 1..k {
                let mask = (1 << (2 * (k - at))) - 1;
                let low = (1 << (2 * at)) - 1;
                emit(KmerCode {
                    position: 0,
                    forward: (code.forward & !mask) | (longer & mask),
                    reverse: (code.reverse & low) | (reverse & !low),
                });
            }
        }
    }
}

const BLOCK_PAIRS: [(usize, usize); 6] = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];

fn target_blocks(word: u64) -> [u64; 4] {
    [
        (word >> 38) & 0xfff,
        (word >> 26) & 0xfff,
        (word >> 14) & 0xfff,
        word & 0x3fff,
    ]
}

fn pair_key(pair: (usize, usize), before: &[u64; 4], after: &[u64; 4]) -> u64 {
    let (left, right) = pair;
    (((left * 4 + right) as u64) << 26) | (before[left] << 14) | after[right]
}

pub(crate) fn target_pairs(word: u64, mut test: impl FnMut(u64) -> bool) -> bool {
    let blocks = target_blocks(word);
    BLOCK_PAIRS
        .into_iter()
        .any(|pair| test(pair_key(pair, &blocks, &blocks)))
}

/// The indel falls in a block before, between or after the two intact blocks.
fn shifted_pairs(
    prefix: u64,
    suffix: u64,
    use_prefix: bool,
    use_suffix: bool,
    test: &mut impl FnMut(u64) -> bool,
) -> bool {
    let before = target_blocks(prefix);
    let after = target_blocks(suffix);
    BLOCK_PAIRS.into_iter().any(|pair @ (left, right)| {
        (use_prefix && right < 3 && test(pair_key(pair, &before, &before)))
            || (use_suffix && left > 0 && test(pair_key(pair, &after, &after)))
            || (right > left + 1 && test(pair_key(pair, &before, &after)))
    })
}

const COVER: [u32; 25] = {
    let mut masks = [0; 25];
    let mut position = 0;
    while position < 25 {
        masks[position] = ((0x7fu32 << position) >> 6) & 0x7ffff;
        position += 1;
    }
    masks
};

struct Substitutions<'a> {
    seeder: &'a Seeder,
    code: KmerCode,
    safe: bool,
    base_hit: bool,
    middle_hits: u32,
    middle: Range<usize>,
    packed: u64,
    reversed: bool,
}

impl<'a> Substitutions<'a> {
    #[inline(always)]
    fn new(seeder: &'a Seeder, code: KmerCode, safe: bool) -> Self {
        let keys = seeder.keys;
        let center = keys.flank / 2;
        let mut middle = center..center + 1;
        let mut base_hit = false;
        let mut middle_hits = 0;
        if let Some(gate) = &seeder.gate {
            middle = center - 3..center + 4;
            let word = ((code.forward >> keys.rank_flank) & 0x3fff) as usize;
            base_hit = gate.below_hit(word);
            middle_hits = gate.changes(word);
        }
        let reversed = code.forward & keys.middle_high != 0;
        let packed = keys.pack_strand(if reversed { code.reverse } else { code.forward });
        Self {
            seeder,
            code,
            safe,
            base_hit,
            middle_hits,
            middle,
            packed,
            reversed,
        }
    }

    #[inline(always)]
    fn hits(&self, base: usize) -> u32 {
        if self.middle.contains(&base) {
            (self.middle_hits >> ((base - self.middle.start) * 3)) & 7
        } else {
            u32::from(self.base_hit) * 7
        }
    }

    #[inline(always)]
    fn packed_shift(&self, base: usize) -> usize {
        let flank = self.seeder.keys.flank;
        let shift = 2 * if self.reversed { base } else { flank - base };
        shift - 2 * usize::from(shift > flank)
    }

    #[inline(always)]
    fn candidate(
        &self,
        code: KmerCode,
        hit: bool,
        sink: &mut ChangeSink<'_, impl FnMut(u64, bool)>,
    ) {
        let mut rank = None;
        if hit && let Some(gate) = &self.seeder.gate {
            let middle = ((code.forward >> self.seeder.keys.rank_flank) & 0x3fff) as usize;
            rank = gate.open_rank_rest(code.forward, middle);
        }
        sink.ranked(code, rank, self.safe);
    }

    #[inline(always)]
    fn emit_one_change(&self, sink: &mut ChangeSink<'_, impl FnMut(u64, bool)>) {
        let flank = self.seeder.keys.flank;
        let bases = if sink.main_only && !self.base_hit {
            self.middle.clone()
        } else {
            0..flank + 1
        };
        for base in bases {
            let fixed = flank.is_multiple_of(2) && base != flank / 2;
            let shift = self.packed_shift(base);
            let hits = self.hits(base);
            for change in 1..4 {
                let hit = hits & (1 << (change - 1)) != 0;
                if sink.main_only && !hit {
                    continue;
                } else if fixed && !hit {
                    sink.push_strand(self.packed ^ (change << shift));
                } else {
                    self.candidate(self.code.changed(flank, base, change), hit, sink);
                }
            }
        }
    }

    fn emit_flanks(&self, sink: &mut ChangeSink<'_, impl FnMut(u64, bool)>) {
        let word = self.code.forward;
        let ranks = ranks();
        let rank = ranks[((word >> 18) & 0x3fff) as usize];
        let blockers = |word: u64, mut starts: u32| {
            let mut blocked = 0;
            while starts != 0 {
                let start = starts.trailing_zeros();
                starts &= starts - 1;
                let part = (word >> (2 * (18 - start))) & 0x3fff;
                blocked |= u32::from(ranks[part as usize] <= rank) << start;
            }
            blocked
        };
        let open_blockers = blockers(word, 0x7ffff ^ (1 << 9));
        let mut valid = [0u8; 25];
        for side in [0..9, 16..25] {
            let mask = if side.start == 0 { 0x1ff } else { 0x1ff << 10 };
            for first in side.clone() {
                if open_blockers & mask & !COVER[first] == 0 {
                    for change in 1..4 {
                        let changed = self.code.changed(24, first, change);
                        if blockers(changed.forward, COVER[first]) == 0 {
                            valid[first] |= 1 << change;
                        }
                    }
                }
                for (second, &cover) in COVER[..side.end].iter().enumerate().skip(first + 1) {
                    let affected = COVER[first] | cover;
                    let covered = open_blockers & !affected == 0;
                    if sink.main_only && !covered {
                        continue;
                    }
                    for a in 1..4 {
                        let changed = self.code.changed(24, first, a);
                        for b in 1..4 {
                            let code = changed.changed(24, second, b);
                            let open = covered && blockers(code.forward, affected) == 0;
                            sink.ranked(code, open.then_some(rank), self.safe);
                        }
                    }
                }
            }
        }
        // The middle stays fixed. No other 7-mer touches both flanks.
        for (first, &left) in valid[..9].iter().enumerate() {
            for a in 1..4 {
                let allowed = left & (1 << a) != 0;
                if sink.main_only && !allowed {
                    continue;
                }
                let changed = self.code.changed(24, first, a);
                for (second, &right) in valid.iter().enumerate().skip(16) {
                    let mut choices = if sink.main_only { right } else { 0b1110 };
                    while choices != 0 {
                        let b = choices.trailing_zeros();
                        choices &= choices - 1;
                        let code = changed.changed(24, second, u64::from(b));
                        let open = allowed && right & (1 << b) != 0;
                        sink.ranked(code, open.then_some(rank), self.safe);
                    }
                }
            }
        }
    }

    #[inline(always)]
    fn emit_two_changes(&self, sink: &mut ChangeSink<'_, impl FnMut(u64, bool)>) {
        let flank = self.seeder.keys.flank;
        let center = flank / 2;
        let factored = self.base_hit && flank == 24 && self.seeder.gate.is_some();
        if factored {
            self.emit_flanks(sink);
        }
        if sink.main_only {
            let mut hits = self.middle_hits;
            while hits != 0 {
                let bit = hits.trailing_zeros() as usize;
                hits &= hits - 1;
                let first = self.middle.start + bit / 3;
                let changed = self.code.changed(flank, first, (bit % 3 + 1) as u64);
                for second in (0..self.middle.start).chain(self.middle.end..=flank) {
                    for change in 1..4 {
                        self.candidate(changed.changed(flank, second, change), true, sink);
                    }
                }
            }
        }
        let middle_only = sink.main_only && (factored || !self.base_hit);
        let bases = if middle_only {
            self.middle.clone()
        } else {
            0..flank + 1
        };
        for first in bases.clone() {
            let inside = self.middle.contains(&first);
            let first_hits = self.hits(first);
            let left = self.packed_shift(first);
            for second in first + 1..bases.end {
                let other = self.middle.contains(&second);
                if (factored && !inside && !other) || (sink.main_only && inside != other) {
                    continue;
                }
                let fixed = flank.is_multiple_of(2) && first != center && second != center;
                let right = self.packed_shift(second);
                if fixed && !inside && !other && !self.base_hit {
                    for a in 1..4 {
                        let packed = self.packed ^ (a << left);
                        for b in 1..4 {
                            sink.push_strand(packed ^ (b << right));
                        }
                    }
                    continue;
                }
                let second_hits = self.hits(second);
                for a in 1..4 {
                    let changed = self.code.changed(flank, first, a);
                    for b in 1..4 {
                        let hit = if inside && other {
                            let forward = changed.forward ^ (b << (2 * (flank - second)));
                            let middle =
                                ((forward >> self.seeder.keys.rank_flank) & 0x3fff) as usize;
                            self.seeder
                                .gate
                                .as_ref()
                                .is_some_and(|gate| gate.below_hit(middle))
                        } else if other {
                            second_hits & (1 << (b - 1)) != 0
                        } else {
                            first_hits & (1 << (a - 1)) != 0
                        };
                        if sink.main_only && !hit {
                            continue;
                        } else if fixed && !hit {
                            sink.push_strand(self.packed ^ (a << left) ^ (b << right));
                        } else {
                            self.candidate(changed.changed(flank, second, b), hit, sink);
                        }
                    }
                }
            }
        }
    }
}

/// Packed strand keys at one query position can be mixed together before filtering.
struct ChangeSink<'a, F> {
    seeder: &'a Seeder,
    main_only: bool,
    emit: F,
    packed: [u64; 4],
    pending: usize,
}

impl<F: FnMut(u64, bool)> ChangeSink<'_, F> {
    #[inline(always)]
    fn exact(&mut self, code: KmerCode, safe: bool) {
        let rank = self
            .seeder
            .gate
            .as_ref()
            .and_then(|gate| gate.open_rank(code.forward));
        self.ranked(code, rank, safe);
    }

    #[inline(always)]
    fn ranked(&mut self, code: KmerCode, rank: Option<u16>, safe: bool) {
        let rank = rank.filter(|_| safe || self.seeder.passes_entropy(code.forward));
        if rank.is_some() || !self.main_only {
            self.push(self.seeder.ranked_key(code.forward, code.reverse, rank));
        }
    }

    #[inline(always)]
    fn push(&mut self, key: u64) {
        let widths = self.seeder.widths;
        (self.emit)(widths.payload(key), widths.is_overflow(key));
    }

    #[inline(always)]
    fn push_strand(&mut self, packed: u64) {
        self.packed[self.pending] = packed;
        self.pending += 1;
        if self.pending == 4 {
            let keys = self.seeder.strand_mix.mix_four(self.packed);
            if self.seeder.gate.is_some() {
                self.push_overflow(keys);
            } else {
                for key in keys {
                    (self.emit)(key, false);
                }
            }
            self.pending = 0;
        }
    }

    #[inline(always)]
    fn push_overflow(&mut self, keys: [u64; 4]) {
        for raw in keys {
            (self.emit)(raw, true);
        }
    }

    #[inline(always)]
    fn finish(mut self) {
        for &packed in &self.packed[..self.pending] {
            (self.emit)(
                self.seeder.strand_mix.mix(packed),
                self.seeder.gate.is_some(),
            );
        }
    }
}

/// A k-mer of a sequence in 2-bit code (A 0, C 1, G 2, T 3), read on both strands.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct KmerCode {
    /// Start of the k-mer in the sequence.
    pub position: usize,
    /// The k-mer as read on the sequence, its first base in the highest bits.
    pub forward: u64,
    /// The reverse complement of the k-mer in the same code.
    pub reverse: u64,
}

impl KmerCode {
    #[cfg(test)]
    #[inline(always)]
    fn first(forward: u64, k: usize) -> Self {
        Self {
            position: 0,
            forward,
            reverse: reverse_code(forward, k),
        }
    }

    #[inline(always)]
    fn changed(self, flank: usize, base: usize, change: u64) -> Self {
        Self {
            forward: self.forward ^ (change << (2 * (flank - base))),
            reverse: self.reverse ^ (change << (2 * base)),
            ..self
        }
    }

    /// The canonical k-mer: the smaller of the k-mer and its reverse complement.
    pub fn canonical(self) -> u64 {
        self.forward.min(self.reverse)
    }
}

/// Calls `visit` for every k-mer of `sequence` that holds only A, C, G and T (either case).
/// `k` is 1 to 32.
pub fn kmers(sequence: &[u8], k: u8, mut visit: impl FnMut(KmerCode)) {
    let k_usize = usize::from(k);
    let mask = kmer_mask(u32::from(k));
    let rev_shift = 2 * (k_usize - 1);
    let rev_base = [
        3u64 << rev_shift,
        2u64 << rev_shift,
        1u64 << rev_shift,
        0u64,
    ];
    let use_avx2 = simd::has_avx2();
    let mut codes = [0u8; CODE_BLOCK];
    let mut start = 0;
    while start < sequence.len() {
        let rel_end = simd::scan_bases(&sequence[start..], use_avx2);
        let end = start + rel_end;
        if rel_end >= k_usize {
            let run = &sequence[start..end];
            let (mut forward, mut reverse) = (0u64, 0u64);
            for &byte in &run[..k_usize - 1] {
                let code = clean_base_code(byte);
                forward = (forward << 2) | code;
                reverse = (reverse >> 2) | rev_base[code as usize];
            }
            let mut pos = start;
            let first_code = clean_base_code(run[k_usize - 1]);
            forward = ((forward << 2) | first_code) & mask;
            reverse = (reverse >> 2) | rev_base[first_code as usize];
            visit(KmerCode {
                position: pos,
                forward,
                reverse,
            });
            for chunk in run[k_usize..].chunks(CODE_BLOCK) {
                let len = chunk.len();
                simd::encode_bases(chunk, &mut codes[..len], use_avx2);
                let (quads, rem) = codes[..len].as_chunks::<4>();
                for &[c0, c1, c2, c3] in quads {
                    let b0 = usize::from(c0);
                    forward = ((forward << 2) | b0 as u64) & mask;
                    reverse = (reverse >> 2) | rev_base[b0];
                    pos += 1;
                    visit(KmerCode {
                        position: pos,
                        forward,
                        reverse,
                    });

                    let b1 = usize::from(c1);
                    forward = ((forward << 2) | b1 as u64) & mask;
                    reverse = (reverse >> 2) | rev_base[b1];
                    pos += 1;
                    visit(KmerCode {
                        position: pos,
                        forward,
                        reverse,
                    });

                    let b2 = usize::from(c2);
                    forward = ((forward << 2) | b2 as u64) & mask;
                    reverse = (reverse >> 2) | rev_base[b2];
                    pos += 1;
                    visit(KmerCode {
                        position: pos,
                        forward,
                        reverse,
                    });

                    let b3 = usize::from(c3);
                    forward = ((forward << 2) | b3 as u64) & mask;
                    reverse = (reverse >> 2) | rev_base[b3];
                    pos += 1;
                    visit(KmerCode {
                        position: pos,
                        forward,
                        reverse,
                    });
                }
                for &c in rem {
                    let b = usize::from(c);
                    forward = ((forward << 2) | b as u64) & mask;
                    reverse = (reverse >> 2) | rev_base[b];
                    pos += 1;
                    visit(KmerCode {
                        position: pos,
                        forward,
                        reverse,
                    });
                }
            }
        }
        start = end + 1;
    }
}

/// Counts ASCII DNA bases (`ACGTacgt`) in `bytes` using runtime-dispatched AVX2 or 8-byte SWAR.
pub(crate) fn count_acgt(bytes: &[u8]) -> usize {
    simd::count_acgt_with(bytes, simd::has_avx2())
}

/// First index in `bytes` that is not an ASCII DNA base (`ACGTacgt`), or `bytes.len()`.
pub(crate) fn find_non_acgt(bytes: &[u8]) -> usize {
    simd::scan_bases(bytes, simd::has_avx2())
}

/// The 2-bit code of a base (A 0, C 1, G 2, T 3, either case), `None` for any other byte.
pub fn base_code(byte: u8) -> Option<u8> {
    let code = CODE[usize::from(byte)];
    (code != OTHER).then_some(code)
}

/// The complement of an IUPAC base, in upper case; other bytes stay as they are.
pub fn complement(base: u8) -> u8 {
    match base.to_ascii_uppercase() {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' | b'U' => b'A',
        b'R' => b'Y',
        b'Y' => b'R',
        b'K' => b'M',
        b'M' => b'K',
        b'B' => b'V',
        b'V' => b'B',
        b'D' => b'H',
        b'H' => b'D',
        other => other,
    }
}

/// The reverse complement of `bases`.
pub fn reverse_complement(bases: &[u8]) -> Vec<u8> {
    bases.iter().rev().map(|&base| complement(base)).collect()
}

/// The low-complexity stretches of `sequence`, ascending and disjoint: the union of the DUST
/// windows whose triplet score passes `DUST_LIMIT`. A window holds `DUST_WINDOW` bases, or the
/// whole sequence when it is shorter; triplets with other bytes than A, C, G and T add no pairs.
pub fn low_complexity_mask(sequence: &[u8]) -> Vec<Range<usize>> {
    let window = DUST_WINDOW.min(sequence.len());
    let mut masked: Vec<Range<usize>> = Vec::new();
    if window < 3 {
        return masked;
    }
    let triplet = |at: usize| -> Option<usize> {
        let mut codes = sequence[at..at + 3].iter().map(|byte| base_code(*byte));
        codes.try_fold(0, |value, code| Some(value * 4 + usize::from(code?)))
    };
    let per_window = window - 2;
    let pairs_limit = DUST_LIMIT * (per_window as u64 - 1);
    let (mut counts, mut score) = ([0u64; 64], 0u64);
    for end in 0..sequence.len() - 2 {
        if let Some(code) = triplet(end) {
            score += counts[code];
            counts[code] += 1;
        }
        if end >= per_window
            && let Some(code) = triplet(end - per_window)
        {
            counts[code] -= 1;
            score -= counts[code];
        }
        // The score pairs equal triplets: sum of c (c - 1) / 2 over the triplet counts c.
        if end + 1 >= per_window && score * 10 > pairs_limit {
            let start = end + 1 - per_window;
            match masked.last_mut() {
                Some(last) if last.end >= start => last.end = start + window,
                _ => masked.push(start..start + window),
            }
        }
    }
    masked
}

/// Bases in one DUST window, as in BLAST and minimap2 (sdust).
const DUST_WINDOW: usize = 64;
/// The DUST score limit, ten times the mean pairs of equal triplets per triplet (sdust `-t`).
const DUST_LIMIT: u64 = 20;

/// The code of every byte that is not A, C, G or T.
const OTHER: u8 = 4;

/// The 2-bit code of every byte, `OTHER` for bytes other than A, C, G and T.
const CODE: [u8; 256] = {
    let mut code = [OTHER; 256];
    let mut index = 0;
    while index < 4 {
        code[b"ACGT"[index] as usize] = index as u8;
        code[b"acgt"[index] as usize] = index as u8;
        index += 1;
    }
    code
};

/// Shannon entropy in bits of a k-mer with the given base counts, summed in sorted order so
/// that both strands of a k-mer give the same bits.
fn shannon_entropy(mut counts: [usize; 4], k: usize) -> f64 {
    counts.sort_unstable();
    counts
        .iter()
        .filter(|count| **count > 0)
        .map(|count| {
            let share = *count as f64 / k as f64;
            -share * share.log2()
        })
        .sum()
}

/// The low `2 * k` bits, which hold a 2-bit k-mer.
fn kmer_mask(k: u32) -> u64 {
    if k == 32 {
        u64::MAX
    } else {
        (1u64 << (2 * k)) - 1
    }
}

/// Bases of the ranked parts of the anchors of open-closed seeds.
const RANK_BASES: usize = 7;

/// Canonical 7-mers, each with its own rank.
pub(crate) const RANK_COUNT: u16 = 8192;

/// Bases of the fixed random sequence on which seed density is measured once per scheme.
const DENSITY_BASES: usize = 1 << 18;

/// Cached measured densities keyed by `(k, w)`.
type DensityCache = Mutex<HashMap<(u8, u16), f64>>;

/// Process-wide cache of measured densities, keyed by (k, w).
fn cached_density(scheme: SeedScheme) -> Option<f64> {
    static CACHE: OnceLock<DensityCache> = OnceLock::new();
    let key = (scheme.k, scheme.w);
    let cache = CACHE.get_or_init(|| Mutex::new(HashMap::new()));
    if let Some(&density) = cache.lock().ok()?.get(&key) {
        return Some(density);
    }
    let every = SeedScheme {
        min_entropy: 0.0,
        ..scheme
    };
    let density = Seeder::build(every).ok()?.measured_density();
    if let Ok(mut map) = cache.lock() {
        map.insert(key, density);
    }
    Some(density)
}

/// The rank of every 7-mer code: canonical 7-mers ordered by jamhash, then by code, so a 7-mer
/// and its reverse complement share one rank and distinct pairs never tie.
fn ranks() -> &'static [u16; 1 << 14] {
    static RANKS: OnceLock<Box<[u16; 1 << 14]>> = OnceLock::new();
    RANKS.get_or_init(|| {
        let reverse = |code: u64| reverse_code(code, RANK_BASES);
        let mut canonical: Vec<u64> = (0..1u64 << 14).filter(|&c| c < reverse(c)).collect();
        canonical.sort_unstable_by_key(|&code| (jamhash::jamhash_u64(code), code));
        let mut ranks = Box::new([0u16; 1 << 14]);
        for (rank, &code) in canonical.iter().enumerate() {
            ranks[code as usize] = rank as u16;
            ranks[reverse(code) as usize] = rank as u16;
        }
        ranks
    })
}

/// The canonical 7-mer code of every rank, the inverse of `ranks`.
#[cfg(test)]
fn rank_codes() -> &'static [u16; RANK_COUNT as usize] {
    static CODES: OnceLock<Box<[u16; RANK_COUNT as usize]>> = OnceLock::new();
    CODES.get_or_init(|| {
        let mut codes = Box::new([0u16; RANK_COUNT as usize]);
        for (code, &rank) in ranks().iter().enumerate() {
            if (code as u64) < reverse_code(code as u64, RANK_BASES) {
                codes[usize::from(rank)] = code as u16;
            }
        }
        codes
    })
}

/// The window order of a k-mer that is its own anchor (k <= w, or 7 + (k - 7) mod w = k), for
/// tests that plant a seed: order 0 is selected by every window that holds it.
#[cfg(test)]
pub(crate) fn kmer_order(bases: &[u8]) -> u16 {
    let code = bases.iter().fold(0, |word, &base| {
        (word << 2) | u64::from(CODE[usize::from(base)])
    });
    anchor_class(code, bases.len())
}

/// Class and least 7-mer rank of an anchor given its 7-mer ranks from low to high shift.
#[inline]
fn slice_class(r: &[u16]) -> u16 {
    let span = r.len() - 1;
    let mid_j = span.div_ceil(2);
    let mut least = r[0];
    let mut count = 1u32;
    for &rank in &r[1..] {
        if rank < least {
            least = rank;
            count = 1;
        } else if rank == least {
            count += 1;
        }
    }
    let class = if r[mid_j] == least && count == 1 {
        0
    } else if r[0] == least || r[span] == least {
        1
    } else {
        2
    };
    (class << 13) | least
}

/// The class of an anchor of `bases` bases read as `anchor`, the same on both strands: open (0)
/// when its least 7-mer rank lies alone at its middle, closed (1) when at either end, else 2,
/// in the top bits, and that least rank in the low 13.
#[inline]
fn anchor_class(mut anchor: u64, bases: usize) -> u16 {
    let ranks = ranks();
    let span = bases - RANK_BASES;
    let mid_j = span.div_ceil(2);
    let r_last = ranks[(anchor & 0x3fff) as usize];
    let mut least = r_last;
    let mut count = 1u32;
    let mut r_mid = r_last;
    let mut r_first = r_last;
    for j in 1..=span {
        anchor >>= 2;
        let rank = ranks[(anchor & 0x3fff) as usize];
        if j == mid_j {
            r_mid = rank;
        }
        if j == span {
            r_first = rank;
        }
        if rank < least {
            least = rank;
            count = 1;
        } else if rank == least {
            count += 1;
        }
    }
    let class = if r_mid == least && count == 1 {
        0
    } else if r_first == least || r_last == least {
        1
    } else {
        2
    };
    (class << 13) | least
}

/// The gate of the main tier of open-closed seeds with k <= w: open k-mers whose least 7-mer rank
/// lies below the gate ranks of the scheme.
struct RankGate {
    ranks: &'static [u16; 1 << 14],
    /// One bit per 7-mer code whose rank lies below the gate (2 KiB).
    below: [u64; 256],
    changes: OnceLock<Box<[u32]>>,
    k: usize,
}

impl RankGate {
    fn new(k: usize, gate_ranks: u16) -> Self {
        let ranks = ranks();
        let mut below = [0u64; 256];
        for (code, &rank) in ranks.iter().enumerate() {
            if rank < gate_ranks {
                below[code >> 6] |= 1 << (code & 63);
            }
        }
        Self {
            ranks,
            below,
            k,
            changes: OnceLock::new(),
        }
    }

    // One bit per substitution of the middle seven bases, shared by every indel variant.
    fn changes(&self, word: usize) -> u32 {
        self.changes.get_or_init(|| {
            let mut masks = vec![0; 1 << 14];
            for (middle, mask) in masks.iter_mut().enumerate() {
                for base in 0..RANK_BASES {
                    for change in 1..4 {
                        let shift = 2 * (RANK_BASES - 1 - base);
                        let hit = self.below_hit(middle ^ (change << shift));
                        *mask |= u32::from(hit) << (base * 3 + change - 1);
                    }
                }
            }
            masks.into_boxed_slice()
        })[word]
    }

    /// The rank of the middle 7-mer of the k-mer `kmer` (either strand) when the k-mer is open with
    /// that rank below the gate. Most fail on the bit of their middle 7-mer; the rest end at the
    /// first other 7-mer of no higher rank.
    #[inline]
    fn open_rank(&self, kmer: u64) -> Option<u16> {
        // Each rank is strand symmetric and gated k is odd.
        let middle = ((kmer >> (self.k - RANK_BASES)) & 0x3fff) as usize;
        if !self.below_hit(middle) {
            return None;
        }
        self.open_rank_rest(kmer, middle)
    }

    #[inline(always)]
    fn below_hit(&self, middle: usize) -> bool {
        (self.below[middle >> 6] >> (middle & 63)) & 1 != 0
    }

    #[inline]
    fn open_rank_rest(&self, mut word: u64, middle: usize) -> Option<u16> {
        let rank = self.ranks[middle];
        let half = (self.k - RANK_BASES) / 2;
        for _ in 0..half {
            if self.ranks[(word & 0x3fff) as usize] <= rank {
                return None;
            }
            word >>= 2;
        }
        for _ in 0..half {
            word >>= 2;
            if self.ranks[(word & 0x3fff) as usize] <= rank {
                return None;
            }
        }
        Some(rank)
    }
}

#[derive(Clone, Copy)]
struct KeyPacking {
    flank: usize,
    middle_high: u64,
    middle_low: u64,
    left_mask: u64,
    right_mask: u64,
    rank_flank: usize,
    rank_middle: u64,
    rank_left: u64,
    rank_right: u64,
    rank_shift: usize,
}

impl KeyPacking {
    const fn new(k: usize) -> Self {
        let flank = k - 1;
        let rank_flank = k - RANK_BASES;
        let right_mask = (1 << flank) - 1;
        let rank_right = (1 << rank_flank) - 1;
        Self {
            flank,
            middle_high: 2 << flank,
            middle_low: 1 << flank,
            left_mask: right_mask << flank,
            right_mask,
            rank_flank,
            rank_middle: 0x3fff << rank_flank,
            rank_left: rank_right << rank_flank,
            rank_right,
            rank_shift: 2 * rank_flank,
        }
    }

    #[inline(always)]
    fn strand_odd(self, forward: u64, reverse: u64) -> u64 {
        let word = if forward & self.middle_high == 0 {
            forward
        } else {
            reverse
        };
        self.pack_strand(word)
    }

    #[inline(always)]
    fn pack_strand(self, word: u64) -> u64 {
        ((word & self.middle_low) << self.flank)
            | ((word >> 2) & self.left_mask)
            | (word & self.right_mask)
    }

    #[inline(always)]
    fn rank_code(self, forward: u64, reverse: u64, rank: u16) -> u64 {
        let word = if forward & self.rank_middle < reverse & self.rank_middle {
            forward
        } else {
            reverse
        };
        (u64::from(rank) << self.rank_shift)
            | ((word >> 14) & self.rank_left)
            | (word & self.rank_right)
    }
}

#[derive(Clone, Copy)]
struct KeyMixer {
    mask: u64,
    shift: u32,
}

impl KeyMixer {
    const fn new(width: u32) -> Self {
        Self {
            mask: u64::MAX >> (64 - width),
            shift: width.div_ceil(2),
        }
    }

    #[inline(always)]
    fn mix_four(self, [first, second, third, fourth]: [u64; 4]) -> [u64; 4] {
        [
            self.mix(first),
            self.mix(second),
            self.mix(third),
            self.mix(fourth),
        ]
    }

    #[inline(always)]
    fn mix(self, key: u64) -> u64 {
        let Self { mask, shift } = self;
        let mut mixed = key.wrapping_add(MIX_ADD) & mask;
        mixed = (mixed ^ (mixed >> shift)).wrapping_mul(MIX_FIRST) & mask;
        mixed = (mixed ^ (mixed >> shift)).wrapping_mul(MIX_SECOND) & mask;
        mixed ^ (mixed >> shift)
    }
}

/// The reverse complement of a 2-bit k-mer of `k` bases.
pub(crate) fn reverse_code(forward: u64, k: usize) -> u64 {
    let mut word = !forward;
    word = ((word >> 2) & 0x3333_3333_3333_3333) | ((word & 0x3333_3333_3333_3333) << 2);
    word = ((word >> 4) & 0x0f0f_0f0f_0f0f_0f0f) | ((word & 0x0f0f_0f0f_0f0f_0f0f) << 4);
    word.swap_bytes() >> (64 - 2 * k)
}

/// The main-tier key of a k-mer of odd `k` bases read as `forward` and `reverse` (in either order)
/// whose middle 7-mer has rank `rank`: the rank, then both flanks of the strand whose middle 7-mer
/// is the canonical one. No 7-mer is its own reverse complement, so that strand is unique.
#[cfg(test)]
pub(crate) fn rank_key(forward: u64, reverse: u64, rank: u16, k: usize) -> u64 {
    let flank = k - RANK_BASES;
    let middle = |word: u64| (word >> flank) & 0x3fff;
    let word = if middle(forward) < middle(reverse) {
        forward
    } else {
        reverse
    };
    let (left, right) = (word >> (flank + 2 * RANK_BASES), word & ((1 << flank) - 1));
    (u64::from(rank) << (2 * flank)) | (left << flank) | right
}

/// The canonical k-mer of the main-tier key `key` of k-mers of odd `k` bases.
#[cfg(test)]
pub(crate) fn rank_word(key: u64, k: usize) -> u64 {
    let flank = k - RANK_BASES;
    let side = (1 << flank) - 1;
    let middle = u64::from(rank_codes()[(key >> (2 * flank)) as usize]);
    let left = (key >> flank) & side;
    let word = (left << (flank + 2 * RANK_BASES)) | (middle << flank) | (key & side);
    word.min(reverse_code(word, k))
}

/// The key of any other k-mer read as `forward` and `reverse` (in either order): with odd `k` the
/// low bit of its middle base and both flanks of the strand whose middle base is A or C, as G and
/// T complement them; with even `k` the canonical k-mer.
#[cfg(test)]
pub(crate) fn strand_key(forward: u64, reverse: u64, k: usize) -> u64 {
    if k.is_multiple_of(2) {
        return forward.min(reverse);
    }
    let flank = k - 1;
    let word = match (forward >> flank) & 2 {
        0 => forward,
        _ => reverse,
    };
    let (left, right) = (word >> (flank + 2), word & ((1 << flank) - 1));
    (((word >> flank) & 1) << (2 * flank)) | (left << flank) | right
}

/// The canonical k-mer of the key `key` that `strand_key` gives k-mers of `k` bases.
pub(crate) fn strand_word(key: u64, k: usize) -> u64 {
    if k.is_multiple_of(2) {
        return key;
    }
    let flank = k - 1;
    let side = (1 << flank) - 1;
    let middle = (key >> (2 * flank)) & 1;
    let word = (((key >> flank) & side) << (flank + 2)) | (middle << flank) | (key & side);
    word.min(reverse_code(word, k))
}

/// One SplitMix64 step for sampling positions and measuring seed density.
pub(crate) fn splitmix(value: u64) -> u64 {
    let mut mixed = value.wrapping_add(MIX_ADD);
    mixed = (mixed ^ (mixed >> 30)).wrapping_mul(MIX_FIRST);
    mixed = (mixed ^ (mixed >> 27)).wrapping_mul(MIX_SECOND);
    mixed ^ (mixed >> 31)
}

/// Spreads keys of `width` bits (1 to 64) evenly over all their values, so the top bits of a key
/// pick even buckets: the steps of splitmix64 within `width` bits, each of them invertible.
#[cfg(test)]
pub(crate) fn mix_key(key: u64, width: u32) -> u64 {
    KeyMixer::new(width).mix(key)
}

/// The key of `width` bits that `mix_key` spreads to `mixed`. One xorshift undoes another, as the
/// shift is at least half the width.
pub(crate) fn unmix_key(mixed: u64, width: u32) -> u64 {
    let (mask, shift) = (u64::MAX >> (64 - width), width.div_ceil(2));
    let mut key = mixed ^ (mixed >> shift);
    key = key.wrapping_mul(UNMIX_SECOND) & mask;
    key ^= key >> shift;
    key = key.wrapping_mul(UNMIX_FIRST) & mask;
    key ^= key >> shift;
    key.wrapping_sub(MIX_ADD) & mask
}

// The increment and multipliers of splitmix64, and the inverses of the multipliers mod 2^64.
const MIX_ADD: u64 = 0x9e37_79b9_7f4a_7c15;
const MIX_FIRST: u64 = 0xbf58_476d_1ce4_e5b9;
const MIX_SECOND: u64 = 0x94d0_49bb_1331_11eb;
const UNMIX_FIRST: u64 = 0x96de_1b17_3f11_9089;
const UNMIX_SECOND: u64 = 0x3196_42b2_d24d_8ec3;

/// Stack block size for vectorized ASCII-to-2-bit conversion in clean runs.
const CODE_BLOCK: usize = 256;

/// Packed byte-count increment for each 2-bit base code (A 0, C 1, G 2, T 3).
const COUNT_DELTA: [u32; 4] = [1, 1 << 8, 1 << 16, 1 << 24];

/// Windows per block of the open-closed scanner. A block computes again the w + k - 2 bases it
/// shares with the next one.
const BLOCK_WINDOWS: usize = 4096;

// The anchors of a block, at most BLOCK_WINDOWS + w + k, must fit the index bits of window keys.
const _: () = assert!(BLOCK_WINDOWS + u16::MAX as usize + 32 <= simd::INDEX_MASK as usize);

/// The order of an anchor whose k-mer lies below the entropy limit, when anchor == k: above every
/// order of `simd::anchor_orders` (class 3), so such k-mers yield to the others in a window.
const LOW_ORDER: u16 = 0x7fff;

/// Reusable contig buffers for one seed scheme.
pub(crate) struct SeedScratch {
    scan: BlockScan,
    low: LowRuns,
}

impl SeedScratch {
    pub(crate) fn new(scheme: SeedScheme) -> Self {
        Self {
            scan: BlockScan::new(scheme),
            low: LowRuns {
                minimizer: StreamingMinimizer::new(usize::from(scheme.w)),
                seeds: Vec::new(),
                passing: false,
            },
        }
    }
}

/// The seeds of the low-complexity stretches of a contig: the minima of full windows of k-mers
/// below the entropy limit, and that of a clean run that holds no other k-mer.
struct LowRuns {
    minimizer: StreamingMinimizer,
    seeds: Vec<MinEntry>,
    /// Whether the current clean run holds a k-mer that reaches the entropy limit.
    passing: bool,
}

/// Multiplicative hash constant for endpoint-pair exception bit tables.
const EXCEPTION_FACTOR: u32 = 0x9e37_79b9;

/// Word index and bit mask of the strand-symmetric endpoint pair `(left, right)`.
#[inline(always)]
pub(crate) fn exception_slot(left: u16, right: u16, shift: u32) -> (usize, u32) {
    let pair = (u32::from(left.min(right)) << 16) | u32::from(left.max(right));
    let index = pair.wrapping_mul(EXCEPTION_FACTOR) >> shift;
    ((index >> 5) as usize, 1u32 << (index & 31))
}

/// Borrowed power-of-two exception bitset probed 16 endpoint pairs at a time.
#[derive(Clone, Copy)]
pub(crate) struct ExceptionTable<'a> {
    words: &'a [u32],
    shift: u32,
}

impl<'a> ExceptionTable<'a> {
    pub(crate) fn new(words: &'a [u32], shift: u32) -> Self {
        assert!((2..=27).contains(&shift) && words.len() == (1usize << (27 - shift)));
        Self { words, shift }
    }

    /// Returns a 16-bit mask with bit `lane` set where `(left[lane], right[lane])` hits.
    #[inline]
    fn probe_lanes(&self, left: &[u16], right: &[u16], lanes: usize, use_avx2: bool) -> u16 {
        #[cfg(target_arch = "x86_64")]
        if use_avx2
            && lanes == 16
            && let (Some(left), Some(right)) = (left.first_chunk::<16>(), right.first_chunk::<16>())
        {
            // SAFETY: Caller sets `use_avx2` only under runtime AVX2 detection; both chunks hold 16 orders.
            return unsafe { self.probe_avx2(left, right) };
        }
        #[cfg(not(target_arch = "x86_64"))]
        let _ = use_avx2;
        self.probe_scalar(left, right, lanes)
    }

    fn probe_scalar(&self, left: &[u16], right: &[u16], lanes: usize) -> u16 {
        let mut mask = 0u16;
        for lane in 0..lanes {
            let (word, bit) = exception_slot(left[lane], right[lane], self.shift);
            if self.words[word] & bit != 0 {
                mask |= 1u16 << lane;
            }
        }
        mask
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    unsafe fn probe_avx2(&self, left: &[u16; 16], right: &[u16; 16]) -> u16 {
        use std::arch::x86_64::*;

        // SAFETY: Each unaligned load reads one 32-byte array.
        let left = unsafe { _mm256_loadu_si256(left.as_ptr().cast()) };
        let right = unsafe { _mm256_loadu_si256(right.as_ptr().cast()) };
        let low = _mm256_min_epu16(left, right);
        let high = _mm256_max_epu16(left, right);
        let first = _mm256_unpacklo_epi16(high, low);
        let second = _mm256_unpackhi_epi16(high, low);
        let base = self.words.as_ptr().cast::<i32>();
        // SAFETY: `self.words.len() == 1 << (27 - self.shift)` bounds every gathered index.
        let (lo, hi) = unsafe {
            (
                probe_eight(first, base, self.shift),
                probe_eight(second, base, self.shift),
            )
        };
        ((lo & 0x0f) | ((hi & 0x0f) << 4) | ((lo & 0xf0) << 4) | ((hi & 0xf0) << 8)) as u16
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
unsafe fn probe_eight(pairs: std::arch::x86_64::__m256i, base: *const i32, shift: u32) -> u32 {
    use std::arch::x86_64::*;

    let factor = _mm256_set1_epi32(EXCEPTION_FACTOR as i32);
    let shift = _mm_cvtsi32_si128(shift as i32);
    let index = _mm256_srl_epi32(_mm256_mullo_epi32(pairs, factor), shift);
    let word = _mm256_srli_epi32::<5>(index);
    let bit = _mm256_sllv_epi32(
        _mm256_set1_epi32(1),
        _mm256_and_si256(index, _mm256_set1_epi32(31)),
    );
    // SAFETY: Caller enforces `words.len() == 1 << (27 - shift)`, so every index is in bounds.
    let loaded = unsafe { _mm256_i32gather_epi32::<4>(base, word) };
    let miss = _mm256_cmpeq_epi32(_mm256_and_si256(loaded, bit), _mm256_setzero_si256());
    (!_mm256_movemask_ps(_mm256_castsi256_ps(miss)) as u32) & 0xff
}

/// The working arrays of the open-closed scanner for one block of a clean run: base codes, 7-mer
/// ranks, anchor orders and the least keys of the windows, kept across the runs of a contig.
pub(crate) struct BlockScan {
    k: usize,
    w: usize,
    /// Bases per anchor.
    anchor: usize,
    /// Anchors per window: w + k - anchor.
    span: usize,
    /// 7-mers on each side of the middle 7-mer of an anchor.
    half: usize,
    codes: Vec<u8>,
    /// Whether each k-mer of the block reaches the entropy limit.
    passes: Vec<bool>,
    all_pass: bool,
    quads: Vec<u8>,
    ranks: Vec<u16>,
    /// The least rank of the `half` 7-mers from each 7-mer on.
    sides: Vec<u16>,
    /// Class and least rank of each anchor, as `simd::anchor_orders` gives them.
    orders: Vec<u16>,
    /// Least order of each window when `anchor == k`.
    win_mins: Vec<u16>,
    /// Selected unique positions or marked tied windows from `simd::scan_min_u16`.
    win_picks: Vec<u32>,
    /// The least order of each window with its leftmost, and with its rightmost anchor.
    lefts: Vec<u32>,
    rights: Vec<u32>,
    /// Scratch of `simd::sliding_least` for the ranks and for the window keys.
    spare_ranks: Vec<u16>,
    spare_keys: Vec<u32>,
    /// Anchors of the least order of tied windows, by rising key.
    ties: VecDeque<TiedAnchor>,
    tie_run: Option<TieRun>,
    /// Keys of the last window examined; the same keys keep its k-mer when anchor == k.
    previous: WindowKeys,
    /// Keys of the k-mers that tied windows compared, filled on first use in a block.
    kmer_keys: Vec<Option<HashKey>>,
}

impl BlockScan {
    pub(crate) fn new(scheme: SeedScheme) -> Self {
        let (k, w) = (usize::from(scheme.k), usize::from(scheme.w));
        let anchor = scheme.anchor_bases();
        Self {
            k,
            w,
            anchor,
            span: w + k - anchor,
            half: (anchor - RANK_BASES) / 2,
            codes: Vec::new(),
            passes: Vec::new(),
            all_pass: true,
            quads: Vec::new(),
            ranks: Vec::new(),
            sides: Vec::new(),
            orders: Vec::new(),
            win_mins: Vec::new(),
            win_picks: Vec::new(),
            lefts: Vec::new(),
            rights: Vec::new(),
            spare_ranks: Vec::new(),
            spare_keys: Vec::new(),
            ties: VecDeque::new(),
            tie_run: None,
            previous: WindowKeys::NONE,
            kmer_keys: Vec::new(),
        }
    }

    /// Codes, 7-mer ranks and anchor orders of the clean `bases`, at least one anchor long.
    fn fill(&mut self, bases: &[u8], use_avx2: simd::Avx2Flag) {
        self.codes.resize(bases.len(), 0);
        simd::encode_bases(bases, &mut self.codes, use_avx2);
        simd::rank_sevenmers(
            &self.codes,
            ranks(),
            &mut self.quads,
            &mut self.ranks,
            use_avx2,
        );
        let sides = simd::sliding_least_from(
            &self.ranks,
            self.half,
            &mut self.sides,
            &mut self.spare_ranks,
            use_avx2,
        );
        self.orders.resize(bases.len() + 1 - self.anchor, 0);
        simd::anchor_orders(&self.ranks, sides, self.half, &mut self.orders, use_avx2);
        self.tie_run = None;
        self.previous = WindowKeys::NONE;
        self.kmer_keys.clear();
    }

    /// The least keys of the windows of the block, one per window.
    fn window_keys(&mut self, count: usize, use_avx2: simd::Avx2Flag) {
        simd::pack_keys(&self.orders, &mut self.lefts, &mut self.rights, use_avx2);
        simd::sliding_least(&mut self.lefts, self.span, &mut self.spare_keys, use_avx2);
        simd::sliding_least(&mut self.rights, self.span, &mut self.spare_keys, use_avx2);
        debug_assert_eq!(self.lefts.len(), count);
    }

    /// The k-mer that window `at` of the block selects, or `None` when it keeps the k-mer of
    /// the last window examined or, when anchor == k, holds only k-mers below the entropy limit.
    #[inline(always)]
    fn window_kmer(&mut self, at: usize) -> Option<usize> {
        let keys = WindowKeys {
            left: self.lefts[at],
            right: self.rights[at],
        };
        if keys == self.previous && self.anchor == self.k {
            return None;
        }
        self.previous = keys;
        let least = (keys.left >> simd::INDEX_BITS) as u16;
        if least == LOW_ORDER {
            return None;
        }
        let left = (keys.left & simd::INDEX_MASK) as usize;
        let right = (simd::INDEX_MASK - (keys.right & simd::INDEX_MASK)) as usize;
        if left != right {
            return Some(self.tied_kmer(at, left, least));
        }
        self.tie_run = None;
        Some(self.kmer_of(at, left))
    }

    /// The k-mer of window `at` above the entropy limit whose best anchor has the least (order,
    /// anchor key, k-mer key), for k > w when the least anchor holds a k-mer below the limit.
    #[cold]
    #[inline(never)]
    fn passing_kmer(&self, at: usize) -> Option<usize> {
        let anchors =
            (at..at + self.span).filter(|&anchor_at| self.passes[self.kmer_of(at, anchor_at)]);
        let best = anchors.min_by_key(|&anchor_at| {
            let kmer = self.kmer_of(at, anchor_at);
            (
                self.orders[anchor_at],
                self.anchor_key(anchor_at),
                self.kmer_key(kmer),
            )
        })?;
        Some(self.kmer_of(at, best))
    }

    /// The k-mer of window `at` that holds anchor `anchor_at`: the anchor's own k-mer when
    /// anchor == k, else the one that starts a multiple of w before the anchor.
    #[inline(always)]
    fn kmer_of(&self, at: usize, anchor_at: usize) -> usize {
        let mut shift = anchor_at - at;
        while shift >= self.w {
            shift -= self.w;
        }
        at + shift
    }

    /// The k-mer of window `at` whose least order `least` lies at several anchors from `left` on:
    /// the anchor of the least (jamhash, canonical code), leftmost on ties, from a rising queue
    /// kept while the next windows tie at the same order. Equal anchors compare their k-mers.
    #[cold]
    #[inline(never)]
    fn tied_kmer(&mut self, at: usize, left: usize, least: u16) -> usize {
        let last = at + self.span - 1;
        let from = match self.tie_run {
            Some(run) if run.order == least && run.end + 1 == last => run.end + 1,
            _ => {
                self.ties.clear();
                left
            }
        };
        for anchor_at in from..=last {
            if self.orders[anchor_at] == least {
                let key = self.anchor_key(anchor_at);
                while (self.ties.back()).is_some_and(|tie| tie.key > key) {
                    self.ties.pop_back();
                }
                self.ties.push_back(TiedAnchor { key, at: anchor_at });
            }
        }
        self.tie_run = Some(TieRun {
            order: least,
            end: last,
        });
        while self.ties.front().is_some_and(|tie| tie.at < at) {
            self.ties.pop_front();
        }
        let TiedAnchor { key, at: best } = self.ties[0];
        if self.anchor == self.k {
            return best;
        }
        // Repeats tie in every window, so each k-mer key is hashed once per block.
        let (w, k, codes, cache) = (self.w, self.k, &self.codes, &mut self.kmer_keys);
        let equal = self.ties.iter().take_while(|tie| tie.key == key);
        let kmers = equal.map(|tie| at + (tie.at - at) % w);
        kmers
            .min_by_key(|&kmer| (cached_key(cache, codes, k, kmer), kmer))
            .unwrap_or(best)
    }

    /// The jamhash and canonical code of the anchor at `at`.
    fn anchor_key(&self, at: usize) -> HashKey {
        hash_key(code_pair(&self.codes[at..], self.anchor))
    }

    /// The order of equal anchors by their k-mers: jamhash, canonical code, then start.
    fn kmer_key(&self, at: usize) -> (HashKey, usize) {
        (hash_key(code_pair(&self.codes[at..], self.k)), at)
    }
}

/// The jamhash and the canonical code of an anchor or a k-mer, which order equal window orders.
#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
struct HashKey {
    raw: u64,
    canonical: u64,
}

/// An anchor of the least order of tied windows.
#[derive(Clone, Copy, Debug)]
struct TiedAnchor {
    key: HashKey,
    at: usize,
}

/// The order of the queued ties and the last anchor examined for them.
#[derive(Clone, Copy, Debug)]
struct TieRun {
    order: u16,
    end: usize,
}

/// The least keys of a window with its leftmost and with its rightmost anchor.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct WindowKeys {
    left: u32,
    right: u32,
}

impl WindowKeys {
    /// The keys before the first window of a block, equal to no window's.
    const NONE: Self = Self {
        left: u32::MAX,
        right: u32::MAX,
    };
}

/// The key of a code pair as `code_pair` gives it.
fn hash_key((forward, reverse): (u64, u64)) -> HashKey {
    let canonical = forward.min(reverse);
    HashKey {
        raw: jamhash::jamhash_u64(canonical),
        canonical,
    }
}

/// The key of the k-mer at `at` of `codes`, from `cache` or computed into it; an empty cache
/// first takes one slot per k-mer of `codes`.
fn cached_key(cache: &mut Vec<Option<HashKey>>, codes: &[u8], k: usize, at: usize) -> HashKey {
    if cache.is_empty() {
        cache.resize(codes.len() + 1 - k, None);
    }
    *cache[at].get_or_insert_with(|| hash_key(code_pair(&codes[at..], k)))
}

#[inline(always)]
fn pack_eight(chunk: [u8; 8]) -> u64 {
    let word = u64::from_be_bytes(chunk);
    let pairs = ((word >> 6) | word) & 0x000f_000f_000f_000f;
    let quads = ((pairs >> 12) | pairs) & 0x0000_00ff_0000_00ff;
    ((quads >> 24) | quads) & 0xffff
}

#[inline(always)]
fn pack_four(chunk: [u8; 4]) -> u64 {
    let word = u32::from_be_bytes(chunk);
    let pairs = ((word >> 6) | word) & 0x000f_000f;
    u64::from(((pairs >> 12) | pairs) & 0xff)
}

/// Packs 2-bit base codes (`0..4`) into a word, first base in the highest bits.
#[inline(always)]
fn pack_codes(codes: &[u8]) -> u64 {
    if codes.len() == 21 {
        let first = pack_eight(codes[0..8].try_into().unwrap());
        let second = pack_eight(codes[8..16].try_into().unwrap());
        let third = pack_four(codes[16..20].try_into().unwrap());
        return (first << 26) | (second << 10) | (third << 2) | u64::from(codes[20]);
    }
    let mut word = 0u64;
    let (eights, rest) = codes.as_chunks::<8>();
    for &chunk in eights {
        word = (word << 16) | pack_eight(chunk);
    }
    let (fours, tail) = rest.as_chunks::<4>();
    for &chunk in fours {
        word = (word << 8) | pack_four(chunk);
    }
    for &code in tail {
        word = (word << 2) | u64::from(code);
    }
    word
}

/// The 2-bit codes of the first `bases` codes of `codes` as read and as reverse complement.
#[inline]
fn code_pair(codes: &[u8], bases: usize) -> (u64, u64) {
    let forward = pack_codes(&codes[..bases]);
    (forward, reverse_code(forward, bases))
}

/// Position and flag packed into one `u64`: position in bits 0..62, reverse in bit 62.
const POS_MASK: u64 = (1u64 << 62) - 1;
const REVERSE_SHIFT: u32 = 62;
const REVERSE_BIT: u64 = 1u64 << REVERSE_SHIFT;

/// One k-mer candidate in a streaming minimizer window (16 bytes).
#[derive(Clone, Copy, Default)]
struct MinEntry {
    /// The window order key, the jamhash of the canonical k-mer.
    hash: u64,
    pos_flags: u64,
}

/// Fixed-memory two-stack (block prefix/suffix) sliding-window minimizer.
/// Selects the smallest hash (leftmost on ties) of every window of `w` items, or of the entire
/// run when shorter than `w`, with zero per-run allocations and L1-resident working storage.
struct StreamingMinimizer {
    w: usize,
    ring: Vec<MinEntry>,
    suffix_min: Vec<MinEntry>,
    prefix_min: MinEntry,
    count: usize,
    slot: usize,
    last_emitted: u64,
}

impl StreamingMinimizer {
    fn new(w: usize) -> Self {
        debug_assert!(w >= 2);
        Self {
            w,
            ring: Vec::new(),
            suffix_min: Vec::new(),
            prefix_min: MinEntry::default(),
            count: 0,
            slot: 0,
            last_emitted: u64::MAX,
        }
    }

    #[inline(always)]
    fn is_empty(&self) -> bool {
        self.count == 0
    }

    /// Cold block-boundary transition: initializes buffers on first use or recomputes suffix
    /// minima once every `w` items.
    #[cold]
    #[inline(never)]
    fn start_block(&mut self, entry: MinEntry) {
        if self.count > 0 {
            let last = self.w - 1;
            let mut min = self.ring[last];
            self.suffix_min[last] = min;
            for s in (1..last).rev() {
                let cur = self.ring[s];
                if cur.hash <= min.hash {
                    min = cur;
                }
                self.suffix_min[s] = min;
            }
        } else if self.ring.is_empty() {
            self.ring.resize(self.w, MinEntry::default());
            self.suffix_min.resize(self.w, MinEntry::default());
        }
        self.prefix_min = entry;
    }

    #[inline(always)]
    fn push(&mut self, entry: MinEntry) -> Option<MinEntry> {
        let cur_slot = self.slot;
        if cur_slot == 0 {
            self.start_block(entry);
        } else if entry.hash < self.prefix_min.hash {
            self.prefix_min = entry;
        }
        self.ring[cur_slot] = entry;
        self.count += 1;
        let next_slot = cur_slot + 1;
        if next_slot == self.w {
            self.slot = 0;
            let best = self.prefix_min;
            if best.pos_flags == self.last_emitted {
                return None;
            }
            self.last_emitted = best.pos_flags;
            return Some(best);
        }
        self.slot = next_slot;
        if self.count < self.w {
            return None;
        }
        let left = self.suffix_min[next_slot];
        let best = if left.hash <= self.prefix_min.hash {
            left
        } else {
            self.prefix_min
        };
        if best.pos_flags == self.last_emitted {
            return None;
        }
        self.last_emitted = best.pos_flags;
        Some(best)
    }

    /// Ends the stretch, with the minimum of a stretch shorter than one window.
    #[inline(always)]
    fn finish(&mut self) -> Option<MinEntry> {
        if self.count == 0 {
            return None;
        }
        let short = (self.count < self.w).then_some(self.prefix_min);
        self.reset();
        short
    }

    /// Ends the stretch without a minimum.
    #[inline(always)]
    fn reset(&mut self) {
        self.count = 0;
        self.slot = 0;
        self.last_emitted = u64::MAX;
    }
}

#[cfg(test)]
#[path = "seeds_tests.rs"]
mod tests;

#[cfg(test)]
mod endpoint_tests {
    use super::*;
    use crate::test_support::{random_bases, rng};
    use rand::RngExt;

    #[test]
    fn code_pair_parity() {
        let mut random = rng(0x5eed_c0de);
        let codes: Vec<u8> = (0..64).map(|_| random.random_range(0..4)).collect();
        for bases in 1..=32 {
            let shift = 2 * (bases - 1);
            let expected = codes[..bases]
                .iter()
                .fold((0u64, 0u64), |(forward, reverse), &code| {
                    let code = u64::from(code);
                    (
                        (forward << 2) | code,
                        (reverse >> 2) | ((3 - code) << shift),
                    )
                });
            assert_eq!(code_pair(&codes, bases), expected, "bases={bases}");
        }
    }

    #[test]
    fn exception_table_parity() {
        let mut random = rng(0x5eed_e4c0);
        for shift in [16u32, 14, 12] {
            let mut words = vec![0u32; 1usize << (27 - shift)];
            for _ in 0..2000 {
                let (word, bit) = exception_slot(
                    random.random_range(0..32768),
                    random.random_range(0..32768),
                    shift,
                );
                words[word] |= bit;
            }
            let table = ExceptionTable::new(&words, shift);
            for lanes in 0..=16 {
                let left: Vec<u16> = (0..lanes).map(|_| random.random_range(0..32768)).collect();
                let right: Vec<u16> = (0..lanes).map(|_| random.random_range(0..32768)).collect();
                let scalar = table.probe_scalar(&left, &right, lanes);
                #[cfg(target_arch = "x86_64")]
                let use_avx2 = std::arch::is_x86_feature_detected!("avx2");
                #[cfg(not(target_arch = "x86_64"))]
                let use_avx2 = false;
                let vector = table.probe_lanes(&left, &right, lanes, use_avx2);
                assert_eq!(vector, scalar, "shift={shift} lanes={lanes}");
            }
        }
    }

    #[test]
    fn endpoint_keys_parity() {
        let mut random = rng(0x5eed_e1d0);
        let mut query = Vec::new();
        for len in [0, 20, 21, 36, 37, 500, 4115] {
            query.extend(random_bases(&mut random, len));
            query.push(b'N');
        }
        let all_ones = vec![u32::MAX; 2048];
        let full = ExceptionTable::new(&all_ones, 16);
        for (k, w) in [(21, 10), (22, 11)] {
            let scheme = SeedScheme::for_window(k, w);
            let seeder = Seeder::new(scheme).unwrap();
            let mut expected = Vec::new();
            seeder.query_kmers(&query, |kmer| {
                expected.push((kmer.hash, scheme.endpoint_wins(kmer.hash)));
            });
            let mut scan = BlockScan::new(scheme);
            let mut actual = Vec::new();
            seeder.endpoint_keys_with(&query, Some(full), &mut scan, |key, main| {
                actual.push((key, main));
            });
            expected.sort_unstable();
            actual.sort_unstable();
            assert_eq!(actual, expected, "k={k} w={w}");
        }
    }
}
