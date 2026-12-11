//! Canonical k-mers, their jamhash values, and the seeds of a contig: the smallest k-mer of each
//! minimizer window, with the low-complexity filter.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

//! A k-mer below the entropy limit is never an ordinary seed; its runs get salted seeds of their
//! own, and the query side salts such query k-mers too, so both sides meet.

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

/// How seeds are chosen: k-mer size, minimizer window, entropy limit and the kind of selection.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct SeedScheme {
    /// Bases per k-mer, 1 to 32.
    pub k: u8,
    /// K-mers per minimizer window (w), at least 1.
    pub w: u16,
    /// The lowest Shannon entropy (bits, 0 to 2) of an ordinary seed.
    pub min_entropy: f64,
    /// How seeds are chosen among the k-mers.
    pub kind: SeedKind,
}

impl Default for SeedScheme {
    fn default() -> Self {
        Self {
            k: 25,
            w: 100,
            min_entropy: 1.0,
            kind: SeedKind::Minimizer,
        }
    }
}

/// How seeds are chosen among the k-mers of a sequence.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq, Serialize, Deserialize)]
pub enum SeedKind {
    /// The k-mer of the smallest jamhash in each window of w k-mers.
    #[default]
    Minimizer,
    /// The open-closed (mod-)minimizer by the ranks of canonical 7-mers. With k <= w, the main
    /// tier holds the open seeds whose least 7-mer rank lies in the lowest 2^-`gate_bits` ranks.
    OpenClosed {
        /// Bits of the rank gate of the main tier, 1 to 12.
        gate_bits: u8,
    },
    /// Every k-mer whose least canonical s-mer lies alone at its middle, all in the main tier;
    /// no window guarantee, so only `jam screen` takes them.
    OpenSyncmer {
        /// Bases per s-mer, below k with k - s even.
        s: u8,
    },
}

impl SeedScheme {
    /// Checks that every value lies in its range.
    pub fn validate(&self) -> Result<(), SeedError> {
        if !(1..=32).contains(&self.k) {
            return Err(SeedError::Scheme("k must be 1 to 32"));
        }
        if self.w == 0 {
            return Err(SeedError::Scheme(
                "w (k-mers per minimizer window) must be at least 1",
            ));
        }
        if !(0.0..=2.0).contains(&self.min_entropy) {
            return Err(SeedError::Scheme("the entropy limit must be 0 to 2"));
        }
        match self.kind {
            SeedKind::Minimizer => {}
            SeedKind::OpenClosed { gate_bits } => {
                if !(1..=12).contains(&gate_bits) {
                    return Err(SeedError::Scheme(
                        "the open-closed gate must be 1 to 12 bits",
                    ));
                }
                let anchor = self.anchor_bases();
                if u16::from(self.k) <= self.w && (anchor < 9 || anchor.is_multiple_of(2)) {
                    return Err(SeedError::Scheme(
                        "open-closed seeds with k <= w need an odd k of at least 9",
                    ));
                }
                if anchor < 9 || anchor.is_multiple_of(2) {
                    return Err(SeedError::Scheme(
                        "open-closed seeds with k > w need 7 + (k - 7) mod w odd and at least 9",
                    ));
                }
            }
            SeedKind::OpenSyncmer { s } => {
                if s == 0 || s >= self.k || !(self.k - s).is_multiple_of(2) {
                    return Err(SeedError::Scheme(
                        "open syncmers need s below k with k - s even",
                    ));
                }
            }
        }
        Ok(())
    }

    /// Bases of the anchors that order the windows of open-closed seeds: k when k <= w, else
    /// 7 + (k - 7) mod w, so the anchor that wins a window lies inside the k-mer it selects.
    fn anchor_bases(&self) -> usize {
        let (k, w) = (usize::from(self.k), usize::from(self.w));
        match k <= w || k < RANK_BASES {
            true => k,
            false => RANK_BASES + (k - RANK_BASES) % w,
        }
    }

    /// Whether every clean window of w + k - 1 bases is guaranteed to hold a seed.
    pub fn has_window(&self) -> bool {
        !matches!(self.kind, SeedKind::OpenSyncmer { .. })
    }

    /// Expected seeds among `count` k-mers, preserving the minimizer division order.
    pub fn expected_in(&self, count: f64, density: f64) -> f64 {
        match self.kind {
            SeedKind::Minimizer => count * 2.0 / (f64::from(self.w) + 1.0),
            _ => count * density,
        }
    }

    /// The expected share of k-mers that are seeds: 2 / (w + 1) for minimizers, tie-aware density
    /// for open syncmers, and the cached density on a fixed random sequence for open-closed seeds.
    pub fn expected_density(&self) -> f64 {
        let minimizer = 2.0 / (f64::from(self.w) + 1.0);
        match self.kind {
            SeedKind::Minimizer => minimizer,
            SeedKind::OpenSyncmer { s } if s >= 8 => {
                1.0 / (f64::from(self.k.saturating_sub(s)) + 1.0)
            }
            SeedKind::OpenSyncmer { .. } | SeedKind::OpenClosed { .. } => {
                cached_density(*self).unwrap_or(minimizer)
            }
        }
    }

    /// Top jamhash bits that must be zero for a seed of the main tier, so a wider window keeps
    /// about the same share of seeds in the main tier: 4 bits at w = 100, 1 bit at w = 10.
    pub fn prefix_bits(&self) -> u32 {
        match self.kind {
            SeedKind::OpenSyncmer { .. } => return 0,
            SeedKind::OpenClosed { .. } if u16::from(self.k) > self.w => return 0,
            _ => {}
        }
        match self.w {
            0..=6 => 0,
            7..=12 => 1,
            13..=24 => 2,
            25..=99 => 3,
            100..=199 => 4,
            200..=399 => 5,
            _ => 6,
        }
    }
}

/// A hashed canonical k-mer at a position of a sequence.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct Kmer {
    /// jamhash of the canonical k-mer, salted for k-mers below the entropy limit.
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
    /// Top bits of a jamhash that must be zero for the main tier.
    prefix_bits: u32,
    /// The rank gate of the main tier of open-closed seeds with k <= w.
    gate: Option<Box<RankGate>>,
    /// The expected share of k-mers that are seeds.
    density: f64,
}

/// Batch size emitted by [`Seeder::query_kmer_hashes_batched`].
pub(crate) const HASH_BATCH: usize = 256;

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
        for a in 0..=k {
            for c in 0..=k - a {
                for g in 0..=k - a - c {
                    let entropy = shannon_entropy([a, c, g, k - a - c - g], k);
                    if entropy >= scheme.min_entropy {
                        let idx = (a * side + c) * side + g;
                        passes[idx >> 6] |= 1u64 << (idx & 63);
                    }
                }
            }
        }
        let gate = match scheme.kind {
            SeedKind::OpenClosed { gate_bits } if u16::from(scheme.k) <= scheme.w => {
                Some(Box::new(RankGate::new(gate_bits, usize::from(scheme.k))))
            }
            _ => None,
        };
        Ok(Self {
            scheme,
            passes,
            prefix_bits: scheme.prefix_bits(),
            gate,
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
                // splitmix64: a Weyl sequence through a full mixer.
                state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
                let mut mixed = (state ^ (state >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
                mixed = (mixed ^ (mixed >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
                b"ACGT"[((mixed ^ (mixed >> 31)) >> 62) as usize]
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

    /// The index hash that seeds and query k-mers carry, from the canonical k-mer, its jamhash
    /// and the salt of a k-mer below the entropy limit (else 0): zero top 4 bits for the main
    /// tier. Every seed and query k-mer gets its hash here, so both sides always meet.
    #[inline(always)]
    pub(crate) fn index_hash(&self, canonical: u64, raw: u64, salt: u64) -> u64 {
        match &self.gate {
            Some(gate) => gate.hash(canonical, raw, salt),
            None => self.tier_hash(raw ^ salt),
        }
    }

    /// The index hash of a salted jamhash by its top `prefix_bits`: the main tier holds the
    /// jamhashes whose top bits are zero; the overflow tier keeps the low 60 bits and a non-zero
    /// top nibble.
    #[inline(always)]
    pub(crate) fn tier_hash(&self, salted: u64) -> u64 {
        let bits = self.prefix_bits;
        let main = (salted >> (63 - bits)) >> 1 == 0;
        let overflow = salted | (u64::from(salted >> 60 == 0) << 60);
        if main {
            (salted << bits) >> 4
        } else {
            overflow
        }
    }

    /// The seed of a window minimum, salted with `salt` for a low-complexity run.
    #[inline(always)]
    fn seed_kmer(&self, entry: MinEntry, salt: u64) -> Kmer {
        Kmer {
            hash: self.tier_hash(entry.hash ^ salt),
            position: entry.pos_flags & POS_MASK,
            reverse: entry.pos_flags & REVERSE_BIT != 0,
        }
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
        let k = u32::from(self.scheme.k);
        let mask = kmer_mask(k) & 0x5555_5555_5555_5555;
        let (high, low) = ((kmer >> 1) & mask, kmer & mask);
        let t = (high & low).count_ones();
        let g = (high & !low).count_ones();
        let c = (!high & low & mask).count_ones();
        let a = k - t - g - c;
        self.passes_counts(a as usize, c as usize, g as usize)
    }

    /// Calls `emit` for every seed of a contig: the smallest hash (leftmost on ties) of each
    /// minimizer window of a clean run, or of a whole clean run shorter than one. Selected k-mers
    /// below the entropy limit give no seed; their runs select salted seeds of their own.
    pub fn seeds(&self, contig: &[u8], mut emit: impl FnMut(Kmer)) {
        if self.scheme.kind != SeedKind::Minimizer {
            return self.open_seeds(contig, &mut emit);
        }
        let (k, w) = (usize::from(self.scheme.k), usize::from(self.scheme.w));
        let use_avx2 = simd::has_avx2();
        let mut all_min = StreamingMinimizer::new(w);
        let mut low_min = StreamingMinimizer::new(w);
        let mut low_seeds = Vec::new();
        let mut start = 0;
        while start < contig.len() {
            let rel_end = simd::find_non_acgt_with(&contig[start..], use_avx2);
            let end = start + rel_end;
            if rel_end >= k {
                self.seed_run(
                    &contig[start..end],
                    start,
                    use_avx2,
                    &mut all_min,
                    &mut low_min,
                    &mut emit,
                    &mut low_seeds,
                );
            }
            start = end + 1;
        }
        low_seeds.into_iter().for_each(emit);
    }

    /// Streams one clean run (all bytes in ACGTacgt, length at least `k`) through the two-stack
    /// minimizers, emitting ordinary seeds directly and recording salted low-complexity seeds.
    #[allow(clippy::too_many_arguments)]
    fn seed_run(
        &self,
        run: &[u8],
        offset: usize,
        use_avx2: simd::Avx2Flag,
        all_min: &mut StreamingMinimizer,
        low_min: &mut StreamingMinimizer,
        emit: &mut impl FnMut(Kmer),
        low_seeds: &mut Vec<Kmer>,
    ) {
        let k = usize::from(self.scheme.k);
        let mask = kmer_mask(k as u32);
        let rev_shift = 2 * (k - 1);
        let rev_base = [
            3u64 << rev_shift,
            2u64 << rev_shift,
            1u64 << rev_shift,
            0u64,
        ];
        let (mut forward, mut reverse, mut counts) = (0u64, 0u64, 0u32);

        // Warm up the first k - 1 bases without emitting k-mers or subtracting outgoing bases.
        for &byte in &run[..k - 1] {
            let code = clean_base_code(byte);
            counts += COUNT_DELTA[code as usize];
            forward = (forward << 2) | code;
            reverse = (reverse >> 2) | rev_base[code as usize];
        }

        // First complete k-mer at run[k - 1], starting at `offset`.
        let mut pos = offset as u64;
        let first_code = clean_base_code(run[k - 1]);
        counts += COUNT_DELTA[first_code as usize];
        forward = ((forward << 2) | first_code) & mask;
        reverse = (reverse >> 2) | rev_base[first_code as usize];
        let (first_canon, first_pf) = self.make_canon_flags(forward, reverse, counts, pos);
        let first_entry = MinEntry {
            hash: jamhash::jamhash_u64(first_canon),
            pos_flags: first_pf,
        };
        self.feed_entry(first_entry, all_min, low_min, emit, low_seeds);

        // Hot loop: batch-convert 256-byte blocks to 2-bit codes, then process 4 k-mers per
        // iteration so 4 independent `jamhash_u64` chains execute in parallel out of order.
        let mut codes = [0u8; CODE_BLOCK];
        for chunk in run[k..].chunks(CODE_BLOCK) {
            let len = chunk.len();
            simd::ascii_to_2bit_with(chunk, &mut codes[..len], use_avx2);
            let (quads, rem) = codes[..len].as_chunks::<4>();
            for &[c0, c1, c2, c3] in quads {
                let outgoing0 = ((forward >> rev_shift) & 3) as usize;
                let code0 = usize::from(c0);
                counts = counts + COUNT_DELTA[code0] - COUNT_DELTA[outgoing0];
                forward = ((forward << 2) | code0 as u64) & mask;
                reverse = (reverse >> 2) | rev_base[code0];
                pos += 1;
                let (canon0, pf0) = self.make_canon_flags(forward, reverse, counts, pos);

                let outgoing1 = ((forward >> rev_shift) & 3) as usize;
                let code1 = usize::from(c1);
                counts = counts + COUNT_DELTA[code1] - COUNT_DELTA[outgoing1];
                forward = ((forward << 2) | code1 as u64) & mask;
                reverse = (reverse >> 2) | rev_base[code1];
                pos += 1;
                let (canon1, pf1) = self.make_canon_flags(forward, reverse, counts, pos);

                let outgoing2 = ((forward >> rev_shift) & 3) as usize;
                let code2 = usize::from(c2);
                counts = counts + COUNT_DELTA[code2] - COUNT_DELTA[outgoing2];
                forward = ((forward << 2) | code2 as u64) & mask;
                reverse = (reverse >> 2) | rev_base[code2];
                pos += 1;
                let (canon2, pf2) = self.make_canon_flags(forward, reverse, counts, pos);

                let outgoing3 = ((forward >> rev_shift) & 3) as usize;
                let code3 = usize::from(c3);
                counts = counts + COUNT_DELTA[code3] - COUNT_DELTA[outgoing3];
                forward = ((forward << 2) | code3 as u64) & mask;
                reverse = (reverse >> 2) | rev_base[code3];
                pos += 1;
                let (canon3, pf3) = self.make_canon_flags(forward, reverse, counts, pos);

                let h0 = jamhash::jamhash_u64(canon0);
                let h1 = jamhash::jamhash_u64(canon1);
                let h2 = jamhash::jamhash_u64(canon2);
                let h3 = jamhash::jamhash_u64(canon3);

                let entries = [
                    MinEntry {
                        hash: h0,
                        pos_flags: pf0,
                    },
                    MinEntry {
                        hash: h1,
                        pos_flags: pf1,
                    },
                    MinEntry {
                        hash: h2,
                        pos_flags: pf2,
                    },
                    MinEntry {
                        hash: h3,
                        pos_flags: pf3,
                    },
                ];
                if (pf0 & pf1 & pf2 & pf3) & PASSES_BIT != 0 && low_min.is_empty() {
                    for entry in entries {
                        if let Some(best) = all_min.push(entry)
                            && best.passes()
                        {
                            emit(self.seed_kmer(best, 0));
                        }
                    }
                } else {
                    for entry in entries {
                        self.feed_entry(entry, all_min, low_min, emit, low_seeds);
                    }
                }
            }
            for &c in rem {
                let outgoing = ((forward >> rev_shift) & 3) as usize;
                let code = usize::from(c);
                counts = counts + COUNT_DELTA[code] - COUNT_DELTA[outgoing];
                forward = ((forward << 2) | code as u64) & mask;
                reverse = (reverse >> 2) | rev_base[code];
                pos += 1;
                let (canon, pf) = self.make_canon_flags(forward, reverse, counts, pos);
                let entry = MinEntry {
                    hash: jamhash::jamhash_u64(canon),
                    pos_flags: pf,
                };
                self.feed_entry(entry, all_min, low_min, emit, low_seeds);
            }
        }

        if let Some(best) = all_min.finish()
            && best.passes()
        {
            emit(self.seed_kmer(best, 0));
        }
        if let Some(best) = low_min.finish() {
            low_seeds.push(self.seed_kmer(best, LOW_COMPLEXITY_SALT));
        }
    }

    #[inline(always)]
    fn make_canon_flags(
        &self,
        forward: u64,
        reverse: u64,
        counts: u32,
        position: u64,
    ) -> (u64, u64) {
        debug_assert!(position <= POS_MASK);
        // The canonical k-mer is the reverse complement when it is the smaller: its A, C and
        // G are the T, G and C of the k-mer read on the run.
        let backward = reverse < forward;
        let canonical = if backward { reverse } else { forward };
        let a = (counts & 0xff) as usize;
        let c = ((counts >> 8) & 0xff) as usize;
        let g = ((counts >> 16) & 0xff) as usize;
        let t = (counts >> 24) as usize;
        let (c0, c1, c2) = if backward { (t, g, c) } else { (a, c, g) };
        let passes = self.passes_counts(c0, c1, c2);
        let pos_flags =
            position | (u64::from(backward) << REVERSE_SHIFT) | (u64::from(passes) << PASSES_SHIFT);
        (canonical, pos_flags)
    }

    #[inline(always)]
    fn feed_entry(
        &self,
        entry: MinEntry,
        all_min: &mut StreamingMinimizer,
        low_min: &mut StreamingMinimizer,
        emit: &mut impl FnMut(Kmer),
        low_seeds: &mut Vec<Kmer>,
    ) {
        if let Some(best) = all_min.push(entry)
            && best.passes()
        {
            emit(self.seed_kmer(best, 0));
        }
        if entry.passes() {
            if let Some(best) = low_min.finish() {
                low_seeds.push(self.seed_kmer(best, LOW_COMPLEXITY_SALT));
            }
        } else if let Some(best) = low_min.push(entry) {
            low_seeds.push(self.seed_kmer(best, LOW_COMPLEXITY_SALT));
        }
    }

    /// Calls `emit` for every k-mer of a query, in order. A k-mer below the entropy limit gets the
    /// salted hash, as the seeds of low-complexity runs do.
    pub fn query_kmers(&self, query: &[u8], mut emit: impl FnMut(Kmer)) {
        let k = usize::from(self.scheme.k);
        let mask = kmer_mask(k as u32);
        let rev_shift = 2 * (k - 1);
        let rev_base = [
            3u64 << rev_shift,
            2u64 << rev_shift,
            1u64 << rev_shift,
            0u64,
        ];
        let use_avx2 = simd::has_avx2();
        let mut codes = [0u8; CODE_BLOCK];
        let mut start = 0;
        while start < query.len() {
            let rel_end = simd::find_non_acgt_with(&query[start..], use_avx2);
            let end = start + rel_end;
            if rel_end >= k {
                let run = &query[start..end];
                let (mut forward, mut reverse, mut counts) = (0u64, 0u64, 0u32);
                for &byte in &run[..k - 1] {
                    let code = clean_base_code(byte);
                    counts += COUNT_DELTA[code as usize];
                    forward = (forward << 2) | code;
                    reverse = (reverse >> 2) | rev_base[code as usize];
                }
                let mut pos = start as u64;
                let first_code = clean_base_code(run[k - 1]);
                counts += COUNT_DELTA[first_code as usize];
                forward = ((forward << 2) | first_code) & mask;
                reverse = (reverse >> 2) | rev_base[first_code as usize];
                let (canon, pf) = self.make_canon_flags(forward, reverse, counts, pos);
                let salt = if pf & PASSES_BIT == 0 {
                    LOW_COMPLEXITY_SALT
                } else {
                    0
                };
                emit(Kmer {
                    hash: self.index_hash(canon, jamhash::jamhash_u64(canon), salt),
                    position: pos,
                    reverse: pf & REVERSE_BIT != 0,
                });

                for chunk in run[k..].chunks(CODE_BLOCK) {
                    let len = chunk.len();
                    simd::ascii_to_2bit_with(chunk, &mut codes[..len], use_avx2);
                    let (quads, rem) = codes[..len].as_chunks::<4>();
                    for &[c0, c1, c2, c3] in quads {
                        let out0 = ((forward >> rev_shift) & 3) as usize;
                        let code0 = usize::from(c0);
                        counts = counts + COUNT_DELTA[code0] - COUNT_DELTA[out0];
                        forward = ((forward << 2) | code0 as u64) & mask;
                        reverse = (reverse >> 2) | rev_base[code0];
                        pos += 1;
                        let (canon0, pf0) = self.make_canon_flags(forward, reverse, counts, pos);

                        let out1 = ((forward >> rev_shift) & 3) as usize;
                        let code1 = usize::from(c1);
                        counts = counts + COUNT_DELTA[code1] - COUNT_DELTA[out1];
                        forward = ((forward << 2) | code1 as u64) & mask;
                        reverse = (reverse >> 2) | rev_base[code1];
                        pos += 1;
                        let (canon1, pf1) = self.make_canon_flags(forward, reverse, counts, pos);

                        let out2 = ((forward >> rev_shift) & 3) as usize;
                        let code2 = usize::from(c2);
                        counts = counts + COUNT_DELTA[code2] - COUNT_DELTA[out2];
                        forward = ((forward << 2) | code2 as u64) & mask;
                        reverse = (reverse >> 2) | rev_base[code2];
                        pos += 1;
                        let (canon2, pf2) = self.make_canon_flags(forward, reverse, counts, pos);

                        let out3 = ((forward >> rev_shift) & 3) as usize;
                        let code3 = usize::from(c3);
                        counts = counts + COUNT_DELTA[code3] - COUNT_DELTA[out3];
                        forward = ((forward << 2) | code3 as u64) & mask;
                        reverse = (reverse >> 2) | rev_base[code3];
                        pos += 1;
                        let (canon3, pf3) = self.make_canon_flags(forward, reverse, counts, pos);

                        let h0 =
                            self.index_hash(canon0, jamhash::jamhash_u64(canon0), salt_of(pf0));
                        let h1 =
                            self.index_hash(canon1, jamhash::jamhash_u64(canon1), salt_of(pf1));
                        let h2 =
                            self.index_hash(canon2, jamhash::jamhash_u64(canon2), salt_of(pf2));
                        let h3 =
                            self.index_hash(canon3, jamhash::jamhash_u64(canon3), salt_of(pf3));

                        emit(Kmer {
                            hash: h0,
                            position: pf0 & POS_MASK,
                            reverse: pf0 & REVERSE_BIT != 0,
                        });
                        emit(Kmer {
                            hash: h1,
                            position: pf1 & POS_MASK,
                            reverse: pf1 & REVERSE_BIT != 0,
                        });
                        emit(Kmer {
                            hash: h2,
                            position: pf2 & POS_MASK,
                            reverse: pf2 & REVERSE_BIT != 0,
                        });
                        emit(Kmer {
                            hash: h3,
                            position: pf3 & POS_MASK,
                            reverse: pf3 & REVERSE_BIT != 0,
                        });
                    }
                    for &c in rem {
                        let out = ((forward >> rev_shift) & 3) as usize;
                        let code = usize::from(c);
                        counts = counts + COUNT_DELTA[code] - COUNT_DELTA[out];
                        forward = ((forward << 2) | code as u64) & mask;
                        reverse = (reverse >> 2) | rev_base[code];
                        pos += 1;
                        let (canon, pf) = self.make_canon_flags(forward, reverse, counts, pos);
                        let hash = self.index_hash(canon, jamhash::jamhash_u64(canon), salt_of(pf));
                        emit(Kmer {
                            hash,
                            position: pos,
                            reverse: pf & REVERSE_BIT != 0,
                        });
                    }
                }
            }
            start = end + 1;
        }
    }

    /// Streams the salted canonical hashes of every k-mer of `query` in order, invoking `emit`
    /// with non-empty slices of up to `BATCH` hashes so callers can probe filters in prefetched
    /// batches without per-k-mer position/strand packing or closure branches.
    pub(crate) fn query_kmer_hashes_batched<const BATCH: usize>(
        &self,
        query: &[u8],
        mut emit: impl FnMut(&[u64]),
    ) {
        const { assert!(BATCH >= 8) };
        let k = usize::from(self.scheme.k);
        let mask = kmer_mask(k as u32);
        let rev_shift = 2 * (k - 1);
        let rev_base = [
            3u64 << rev_shift,
            2u64 << rev_shift,
            1u64 << rev_shift,
            0u64,
        ];
        let use_avx2 = simd::has_avx2();
        let mut codes = [0u8; CODE_BLOCK];
        let mut batch = [0u64; BATCH];
        let mut n = 0usize;
        let mut start = 0usize;

        while start < query.len() {
            let rel_end = simd::find_non_acgt_with(&query[start..], use_avx2);
            let end = start + rel_end;
            if rel_end >= k {
                let run = &query[start..end];
                let (mut forward, mut reverse, mut counts) = (0u64, 0u64, 0u32);
                for &byte in &run[..k - 1] {
                    let code = clean_base_code(byte);
                    counts += COUNT_DELTA[code as usize];
                    forward = (forward << 2) | code;
                    reverse = (reverse >> 2) | rev_base[code as usize];
                }
                let first_code = clean_base_code(run[k - 1]);
                counts += COUNT_DELTA[first_code as usize];
                forward = ((forward << 2) | first_code) & mask;
                reverse = (reverse >> 2) | rev_base[first_code as usize];
                let (canon, salt) = self.canon_and_salt(forward, reverse, counts);
                batch[n] = self.index_hash(canon, jamhash::jamhash_u64(canon), salt);
                n += 1;
                if n == BATCH {
                    emit(&batch);
                    n = 0;
                }

                for chunk in run[k..].chunks(CODE_BLOCK) {
                    let len = chunk.len();
                    simd::ascii_to_2bit_with(chunk, &mut codes[..len], use_avx2);
                    let (octets, rem) = codes[..len].as_chunks::<8>();
                    for &octet in octets {
                        if n > BATCH - 8 {
                            emit(&batch[..n]);
                            n = 0;
                        }
                        let mut canons = [0u64; 8];
                        let mut salts = [0u64; 8];
                        for lane in 0..8 {
                            let code = usize::from(octet[lane]);
                            let out = ((forward >> rev_shift) & 3) as usize;
                            counts = counts + COUNT_DELTA[code] - COUNT_DELTA[out];
                            forward = ((forward << 2) | code as u64) & mask;
                            reverse = (reverse >> 2) | rev_base[code];
                            let (canon, salt) = self.canon_and_salt(forward, reverse, counts);
                            canons[lane] = canon;
                            salts[lane] = salt;
                        }
                        batch[n] =
                            self.index_hash(canons[0], jamhash::jamhash_u64(canons[0]), salts[0]);
                        batch[n + 1] =
                            self.index_hash(canons[1], jamhash::jamhash_u64(canons[1]), salts[1]);
                        batch[n + 2] =
                            self.index_hash(canons[2], jamhash::jamhash_u64(canons[2]), salts[2]);
                        batch[n + 3] =
                            self.index_hash(canons[3], jamhash::jamhash_u64(canons[3]), salts[3]);
                        batch[n + 4] =
                            self.index_hash(canons[4], jamhash::jamhash_u64(canons[4]), salts[4]);
                        batch[n + 5] =
                            self.index_hash(canons[5], jamhash::jamhash_u64(canons[5]), salts[5]);
                        batch[n + 6] =
                            self.index_hash(canons[6], jamhash::jamhash_u64(canons[6]), salts[6]);
                        batch[n + 7] =
                            self.index_hash(canons[7], jamhash::jamhash_u64(canons[7]), salts[7]);
                        n += 8;
                        if n == BATCH {
                            emit(&batch);
                            n = 0;
                        }
                    }
                    for &c in rem {
                        let out = ((forward >> rev_shift) & 3) as usize;
                        let code = usize::from(c);
                        counts = counts + COUNT_DELTA[code] - COUNT_DELTA[out];
                        forward = ((forward << 2) | code as u64) & mask;
                        reverse = (reverse >> 2) | rev_base[code];
                        let (canon, salt) = self.canon_and_salt(forward, reverse, counts);
                        batch[n] = self.index_hash(canon, jamhash::jamhash_u64(canon), salt);
                        n += 1;
                        if n == BATCH {
                            emit(&batch);
                            n = 0;
                        }
                    }
                }
            }
            start = end + 1;
        }
        if n > 0 {
            emit(&batch[..n]);
        }
    }

    /// As `query_kmer_hashes_batched`, for open syncmers with only the open syncmers of `query`,
    /// the only k-mers that can be seeds: the others are never hashed.
    pub(crate) fn probe_hashes_batched<const BATCH: usize>(
        &self,
        query: &[u8],
        mut emit: impl FnMut(&[u64]),
    ) {
        let SeedKind::OpenSyncmer { s } = self.scheme.kind else {
            return self.query_kmer_hashes_batched::<BATCH>(query, emit);
        };
        let k = usize::from(self.scheme.k);
        let (mut batch, mut n) = ([0u64; BATCH], 0usize);
        let mut start = 0;
        while start < query.len() {
            let end = start + find_non_acgt(&query[start..]);
            if end - start >= k {
                self.open_syncmers(
                    &query[start..end],
                    usize::from(s),
                    |at, forward, reverse| {
                        let code = KmerCode {
                            position: at,
                            forward,
                            reverse,
                        };
                        batch[n] = self.query_kmer(code).hash;
                        n += 1;
                        if n == BATCH {
                            emit(&batch);
                            n = 0;
                        }
                    },
                );
            }
            start = end + 1;
        }
        if n > 0 {
            emit(&batch[..n]);
        }
    }

    /// Streams salted canonical hashes in non-empty slices of up to 64 hashes.
    pub(crate) fn query_kmer_hashes(&self, query: &[u8], emit: impl FnMut(&[u64])) {
        self.query_kmer_hashes_batched::<64>(query, emit);
    }

    #[inline(always)]
    fn canon_and_salt(&self, forward: u64, reverse: u64, counts: u32) -> (u64, u64) {
        let backward = reverse < forward;
        let canonical = if backward { reverse } else { forward };
        let a = (counts & 0xff) as usize;
        let c = ((counts >> 8) & 0xff) as usize;
        let g = ((counts >> 16) & 0xff) as usize;
        let t = (counts >> 24) as usize;
        let (c0, c1, c2) = if backward { (t, g, c) } else { (a, c, g) };
        let fails = u64::from(!self.passes_counts(c0, c1, c2));
        let salt = fails.wrapping_neg() & LOW_COMPLEXITY_SALT;
        (canonical, salt)
    }

    /// Calls `emit` for every k-mer with one substitution against a k-mer of the query (3 k per
    /// query k-mer), at the start of the query k-mer, so a seed with one mismatch is found too.
    pub fn query_neighbours(&self, query: &[u8], mut emit: impl FnMut(Kmer)) {
        let k = usize::from(self.scheme.k);
        kmers(query, self.scheme.k, |code| {
            for base in 0..k {
                for change in 1..4u64 {
                    emit(self.query_kmer(KmerCode {
                        forward: code.forward ^ (change << (2 * (k - 1 - base))),
                        reverse: code.reverse ^ (change << (2 * base)),
                        ..code
                    }));
                }
            }
        });
    }

    /// Calls `emit` for every k-mer with two substitutions against a k-mer of the query (9 k (k - 1)
    /// / 2 per query k-mer), at the start of the query k-mer, so a seed with two mismatches is found.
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
    pub fn query_neighbours_indel(&self, query: &[u8], substituted: bool, emit: impl FnMut(Kmer)) {
        self.indel_neighbours(query, 0..query.len(), substituted, emit);
    }

    /// As `query_neighbours_indel`, for the first start of `query` only.
    pub fn query_neighbours_indel_at(
        &self,
        query: &[u8],
        substituted: bool,
        emit: impl FnMut(Kmer),
    ) {
        self.indel_neighbours(query, 0..1, substituted, emit);
    }

    /// The k-mers one indel away (and with `substituted` one substitution more) at `starts`.
    fn indel_neighbours(
        &self,
        query: &[u8],
        starts: Range<usize>,
        substituted: bool,
        mut emit: impl FnMut(Kmer),
    ) {
        let k = usize::from(self.scheme.k);
        let codes: Vec<u8> = query.iter().map(|&byte| CODE[usize::from(byte)]).collect();
        let clean = |range: Range<usize>| {
            range.end <= codes.len() && codes[range].iter().all(|&code| code != OTHER)
        };
        let mut push = |position: usize, bases: &mut dyn Iterator<Item = u8>| {
            let forward = bases.fold(0u64, |word, code| (word << 2) | u64::from(code));
            let reverse = reverse_code(forward, k);
            let code = KmerCode {
                position,
                forward,
                reverse,
            };
            emit(self.query_kmer(code));
            if substituted {
                for base in 0..k {
                    for change in 1..4u64 {
                        emit(self.query_kmer(KmerCode {
                            forward: forward ^ (change << (2 * (k - 1 - base))),
                            reverse: reverse ^ (change << (2 * base)),
                            position,
                        }));
                    }
                }
            }
        };
        for start in starts.start..starts.end.min(codes.len()) {
            if clean(start..start + k - 1) {
                let kept = &codes[start..start + k - 1];
                for at in 1..k - 1 {
                    for added in 0..4u8 {
                        let mut bases = kept[..at]
                            .iter()
                            .copied()
                            .chain([added])
                            .chain(kept[at..].iter().copied());
                        push(start, &mut bases);
                    }
                }
            }
            if clean(start..start + k + 1) {
                let longer = &codes[start..start + k + 1];
                for at in 1..k {
                    let mut bases = longer[..at].iter().chain(&longer[at + 1..]).copied();
                    push(start, &mut bases);
                }
            }
        }
    }

    /// The hash and strand of one query k-mer, salted below the entropy limit.
    fn query_kmer(&self, code: KmerCode) -> Kmer {
        let canonical = code.canonical();
        let salt = match self.passes_entropy(canonical) {
            true => 0,
            false => LOW_COMPLEXITY_SALT,
        };
        Kmer {
            hash: self.index_hash(canonical, jamhash::jamhash_u64(canonical), salt),
            position: code.position as u64,
            reverse: code.reverse < code.forward,
        }
    }

    /// The seeds of open-closed and open syncmer schemes, run by run in ascending position; as
    /// with minimizers, the salted seeds of low-complexity runs follow at the end.
    fn open_seeds(&self, contig: &[u8], emit: &mut impl FnMut(Kmer)) {
        let k = usize::from(self.scheme.k);
        let mut low = (
            StreamingMinimizer::new(usize::from(self.scheme.w)),
            Vec::new(),
        );
        let mut start = 0;
        while start < contig.len() {
            let end = start + find_non_acgt(&contig[start..]);
            if end - start >= k {
                let run = &contig[start..end];
                match self.scheme.kind {
                    SeedKind::OpenSyncmer { s } => {
                        self.open_syncmers(run, usize::from(s), |at, forward, reverse| {
                            let code = KmerCode {
                                position: start + at,
                                forward,
                                reverse,
                            };
                            emit(self.query_kmer(code));
                        });
                    }
                    _ => self.open_closed(run, start, emit, (&mut low.0, &mut low.1)),
                }
            }
            start = end + 1;
        }
        low.1.into_iter().for_each(emit);
    }

    /// Emits the open-closed seeds of a clean run of at least k bases at `offset`, in ascending
    /// position order and using O(w) working memory via streaming 7-mer rank and window deques.
    fn open_closed(
        &self,
        run: &[u8],
        offset: usize,
        emit: &mut impl FnMut(Kmer),
        (low_min, low_seeds): (&mut StreamingMinimizer, &mut Vec<Kmer>),
    ) {
        let (k, w) = (usize::from(self.scheme.k), usize::from(self.scheme.w));
        let anchor = self.scheme.anchor_bases();
        let kmers = run.len() + 1 - k;
        let r_len = anchor - RANK_BASES + 1;
        let r_mid = (anchor - RANK_BASES) / 2;
        let ranks = ranks();
        let (kmer_bits, anchor_bits) = (kmer_mask(k as u32), kmer_mask(anchor as u32));
        let (mut forward, mut reverse, mut anchor_fwd, mut anchor_rev) = (0u64, 0u64, 0u64, 0u64);
        let mut rmer_fwd = 0u64;
        let mut rmer_ranks = vec![0u16; r_len];
        let mut rank_q: VecDeque<(u16, usize)> = VecDeque::with_capacity(r_len);
        let mut ring = vec![RunKmer::default(); w];
        let mut orders = if kmers < w {
            vec![AnchorOrder::default(); kmers + k - anchor]
        } else {
            Vec::new()
        };
        let mut queue: VecDeque<(AnchorOrder, usize)> = VecDeque::with_capacity(w + k - anchor);
        let kmer_order = |ring: &[RunKmer], at: usize| {
            let kmer = ring[at % w];
            (kmer.raw, kmer.forward.min(kmer.reverse), at)
        };
        let emit_slot = |slot: RunKmer, at: usize, emit: &mut dyn FnMut(Kmer)| {
            if slot.selected {
                let canonical = slot.forward.min(slot.reverse);
                emit(Kmer {
                    hash: self.index_hash(canonical, slot.raw, 0),
                    position: (offset + at) as u64,
                    reverse: slot.reverse < slot.forward,
                });
            }
        };
        for (index, &byte) in run.iter().enumerate() {
            let code = clean_base_code(byte);
            forward = ((forward << 2) | code) & kmer_bits;
            reverse = (reverse >> 2) | ((3 - code) << (2 * (k - 1)));
            anchor_fwd = ((anchor_fwd << 2) | code) & anchor_bits;
            anchor_rev = (anchor_rev >> 2) | ((3 - code) << (2 * (anchor - 1)));
            rmer_fwd = ((rmer_fwd << 2) | code) & 0x3fff;
            if index + 1 >= RANK_BASES {
                let r_at = index + 1 - RANK_BASES;
                let rank = ranks[rmer_fwd as usize];
                rmer_ranks[r_at % r_len] = rank;
                while rank_q.back().is_some_and(|&(back, _)| back > rank) {
                    rank_q.pop_back();
                }
                rank_q.push_back((rank, r_at));
            }
            let kmer = (index + 1 >= k).then(|| {
                let at = index + 1 - k;
                if at >= w {
                    emit_slot(ring[at % w], at - w, emit);
                }
                let canonical = forward.min(reverse);
                let kmer = RunKmer {
                    forward,
                    reverse,
                    raw: jamhash::jamhash_u64(canonical),
                    passes: self.passes_entropy(canonical),
                    selected: false,
                };
                ring[at % w] = kmer;
                kmer
            });
            if index + 1 >= anchor {
                let a_at = index + 1 - anchor;
                while rank_q.front().is_some_and(|&(_, pos)| pos < a_at) {
                    rank_q.pop_front();
                }
                let (least_r, r_pos) = rank_q[0];
                let open = r_pos == a_at + r_mid
                    && rank_q.get(1).is_none_or(|&(next, _)| next != least_r);
                let class = if open {
                    0u16
                } else if rmer_ranks[a_at % r_len] == least_r
                    || rmer_ranks[(a_at + r_len - 1) % r_len] == least_r
                {
                    1u16
                } else {
                    2u16
                };
                let canonical = anchor_fwd.min(anchor_rev);
                let raw = match kmer.filter(|_| anchor == k) {
                    Some(kmer) => kmer.raw,
                    None => jamhash::jamhash_u64(canonical),
                };
                let order = ((class << 13) | least_r, raw, canonical);
                if kmers < w {
                    orders[a_at] = order;
                }
                while queue.back().is_some_and(|(back, _)| *back > order) {
                    queue.pop_back();
                }
                queue.push_back((order, a_at));
            }
            let Some(kmer) = kmer else {
                continue;
            };
            let at = index + 1 - k;
            let entry = MinEntry {
                hash: kmer.raw,
                pos_flags: (offset + at) as u64
                    | (u64::from(kmer.reverse < kmer.forward) << REVERSE_SHIFT),
            };
            let low = match kmer.passes {
                true => low_min.finish(),
                false => low_min.push(entry),
            };
            low_seeds.extend(low.map(|best| self.low_seed(best)));
            if at + 1 < w {
                continue;
            }
            let first = at + 1 - w;
            while queue.front().is_some_and(|&(_, q_at)| q_at < first) {
                queue.pop_front();
            }
            let best = if anchor == k {
                queue[0].1
            } else {
                let least = queue[0].0;
                if queue.get(1).is_none_or(|(next, _)| *next != least) {
                    first + (queue[0].1 - first) % w
                } else {
                    let ties = queue.iter().take_while(|(order, _)| *order == least);
                    let selected = ties.map(|&(_, anchor_at)| first + (anchor_at - first) % w);
                    selected
                        .min_by_key(|&pos| kmer_order(&ring, pos))
                        .unwrap_or(first)
                }
            };
            if ring[best % w].passes {
                ring[best % w].selected = true;
            }
        }
        // A run shorter than one window selects once among the anchors whose k-mer it holds.
        if kmers < w {
            let anchors = (0..kmers + k - anchor).filter(|at| at % w < kmers);
            if let Some(best) = anchors.min_by_key(|&at| (orders[at], kmer_order(&ring, at % w)))
                && ring[best % w].passes
            {
                ring[best % w].selected = true;
            }
        }
        for pos in kmers.saturating_sub(w)..kmers {
            emit_slot(ring[pos % w], pos, emit);
        }
        low_seeds.extend(low_min.finish().map(|best| self.low_seed(best)));
    }

    /// The salted seed of a low-complexity run; a salted index hash needs no canonical k-mer.
    fn low_seed(&self, entry: MinEntry) -> Kmer {
        Kmer {
            hash: self.index_hash(0, entry.hash, LOW_COMPLEXITY_SALT),
            position: entry.pos_flags & POS_MASK,
            reverse: entry.pos_flags & REVERSE_BIT != 0,
        }
    }

    /// Calls `visit` with the start in `run` and the codes of every open syncmer of a clean run of
    /// at least k bases: every k-mer whose least canonical s-mer lies alone at its middle.
    fn open_syncmers(&self, run: &[u8], s: usize, mut visit: impl FnMut(usize, u64, u64)) {
        let k = usize::from(self.scheme.k);
        let middle = (k - s) / 2;
        let (kmer_bits, smer_bits) = (kmer_mask(k as u32), kmer_mask(s as u32));
        let (mut forward, mut reverse, mut smer_fwd, mut smer_rev) = (0u64, 0u64, 0u64, 0u64);
        let mut queue: VecDeque<(u64, usize)> = VecDeque::new();
        for (index, &byte) in run.iter().enumerate() {
            let code = clean_base_code(byte);
            forward = ((forward << 2) | code) & kmer_bits;
            reverse = (reverse >> 2) | ((3 - code) << (2 * (k - 1)));
            smer_fwd = ((smer_fwd << 2) | code) & smer_bits;
            smer_rev = (smer_rev >> 2) | ((3 - code) << (2 * (s - 1)));
            if index + 1 >= s {
                let order = smer_order(smer_fwd.min(smer_rev));
                while queue.back().is_some_and(|(back, _)| *back > order) {
                    queue.pop_back();
                }
                queue.push_back((order, index + 1 - s));
            }
            if index + 1 < k {
                continue;
            }
            let at = index + 1 - k;
            while queue.front().is_some_and(|&(_, smer)| smer < at) {
                queue.pop_front();
            }
            let (least, smer) = queue[0];
            if smer == at + middle && queue.get(1).is_none_or(|(next, _)| *next != least) {
                visit(at, forward, reverse);
            }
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
        let rel_end = simd::find_non_acgt_with(&sequence[start..], use_avx2);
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
                simd::ascii_to_2bit_with(chunk, &mut codes[..len], use_avx2);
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
    simd::find_non_acgt_with(bytes, simd::has_avx2())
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

/// Mixed into the hash of a seed of a low-complexity run, so it differs from the hash of the same
/// k-mer as an ordinary seed.
const LOW_COMPLEXITY_SALT: u64 = 0x6c6f_7720_636f_6d70;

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

/// Shannon entropy in bits of a k-mer with the given base counts.
fn shannon_entropy(counts: [usize; 4], k: usize) -> f64 {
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

/// The salt of a k-mer by its packed flags: 0 when it passes the entropy limit.
#[inline(always)]
fn salt_of(pos_flags: u64) -> u64 {
    match pos_flags & PASSES_BIT {
        0 => LOW_COMPLEXITY_SALT,
        _ => 0,
    }
}

/// Bases of the ranked parts of the anchors of open-closed seeds.
const RANK_BASES: usize = 7;

/// Canonical 7-mers, each with its own rank.
const RANK_COUNT: u16 = 8192;

/// Bases of the fixed random sequence on which seed density is measured once per scheme.
const DENSITY_BASES: usize = 1 << 18;

/// Cached measured densities keyed by `(k, w, s)` with `s = 0` for open-closed.
type DensityCache = Mutex<HashMap<(u8, u16, u8), f64>>;

/// Process-wide cache of measured densities, keyed by (k, w, s) with s = 0 for open-closed.
fn cached_density(scheme: SeedScheme) -> Option<f64> {
    static CACHE: OnceLock<DensityCache> = OnceLock::new();
    let key = match scheme.kind {
        SeedKind::OpenClosed { .. } => (scheme.k, scheme.w, 0),
        SeedKind::OpenSyncmer { s } => (scheme.k, 0, s),
        SeedKind::Minimizer => return None,
    };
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

/// The low 60 bits of a hash, which the overflow tier keeps.
const LOW_BITS: u64 = (1 << 60) - 1;

/// The order of an anchor in its window: its class and least 7-mer rank, its jamhash, and its
/// canonical code, so that only equal anchors tie.
type AnchorOrder = (u16, u64, u64);

/// A k-mer of a run, kept while windows that hold it are open.
#[derive(Clone, Copy, Debug, Default)]
struct RunKmer {
    forward: u64,
    reverse: u64,
    raw: u64,
    passes: bool,
    selected: bool,
}

/// The rank of every 7-mer code: canonical 7-mers ordered by jamhash, then by code, so a 7-mer
/// and its reverse complement share one rank and distinct pairs never tie.
fn ranks() -> &'static [u16] {
    static RANKS: OnceLock<Vec<u16>> = OnceLock::new();
    RANKS.get_or_init(|| {
        let reverse = |code: u64| reverse_code(code, RANK_BASES);
        let mut canonical: Vec<u64> = (0..1u64 << 14).filter(|&c| c < reverse(c)).collect();
        canonical.sort_unstable_by_key(|&code| (jamhash::jamhash_u64(code), code));
        let mut ranks = vec![0u16; 1 << 14];
        for (rank, &code) in canonical.iter().enumerate() {
            ranks[code as usize] = rank as u16;
            ranks[reverse(code) as usize] = rank as u16;
        }
        ranks
    })
}

/// The class of an anchor of `bases` bases read as `anchor`, the same on both strands: open (0)
/// when its least 7-mer rank lies alone at its middle, closed (1) when at either end, else 2,
/// in the top bits, and that least rank in the low 13.
#[cfg(test)]
fn anchor_class(anchor: u64, bases: usize) -> u16 {
    let ranks = ranks();
    let last = bases - RANK_BASES;
    let rank_at = |at: usize| ranks[((anchor >> (2 * (last - at))) & 0x3fff) as usize];
    let least = (0..=last).map(rank_at).min().unwrap_or(0);
    let middle = last / 2;
    let open = (0..=last).all(|at| (at == middle) == (rank_at(at) == least));
    let class = match open {
        true => 0,
        false if rank_at(0) == least || rank_at(last) == least => 1,
        false => 2,
    };
    (class << 13) | least
}

/// The gate of the main tier of open-closed seeds with k <= w: open k-mers whose least 7-mer rank
/// lies below `RANK_COUNT >> gate_bits`.
struct RankGate {
    ranks: &'static [u16],
    /// One bit per 7-mer code whose rank lies below the gate (2 KiB).
    below: [u64; 256],
    k: usize,
}

impl RankGate {
    fn new(gate_bits: u8, k: usize) -> Self {
        let ranks = ranks();
        let limit = RANK_COUNT >> gate_bits;
        let mut below = [0u64; 256];
        for (code, &rank) in ranks.iter().enumerate() {
            if rank < limit {
                below[code >> 6] |= 1 << (code & 63);
            }
        }
        Self { ranks, below, k }
    }

    /// Whether the k-mer `kmer` (either strand) is open with its rank below the gate. Most fail
    /// on the bit of their middle 7-mer; the rest end at the first other 7-mer of no higher rank.
    #[inline]
    fn opens(&self, kmer: u64) -> bool {
        let last = self.k - RANK_BASES;
        let code_at = |at: usize| ((kmer >> (2 * (last - at))) & 0x3fff) as usize;
        let middle = code_at(last / 2);
        if (self.below[middle >> 6] >> (middle & 63)) & 1 == 0 {
            return false;
        }
        let rank = self.ranks[middle];
        (0..=last)
            .filter(|&at| at != last / 2)
            .all(|at| self.ranks[code_at(at)] > rank)
    }

    /// The index hash of a k-mer: its jamhash shifted into the main tier when it opens the gate,
    /// else its jamhash with a non-zero top nibble; salted ones keep 0x6 there.
    #[inline]
    fn hash(&self, canonical: u64, raw: u64, salt: u64) -> u64 {
        if salt != 0 {
            ((raw ^ salt) & LOW_BITS) | (6 << 60)
        } else if self.opens(canonical) {
            raw >> 4
        } else {
            raw | (u64::from(raw >> 60 == 0) << 60)
        }
    }
}

/// The order of canonical s-mers of open syncmers: an invertible mix, so distinct s-mers never
/// tie.
#[inline]
fn smer_order(canonical: u64) -> u64 {
    let mixed = (canonical ^ 0x9e37_79b9_7f4a_7c15).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    mixed ^ (mixed >> 31)
}

/// The reverse complement of a 2-bit k-mer of `k` bases.
fn reverse_code(forward: u64, k: usize) -> u64 {
    let mut word = !forward;
    word = ((word >> 2) & 0x3333_3333_3333_3333) | ((word & 0x3333_3333_3333_3333) << 2);
    word = ((word >> 4) & 0x0f0f_0f0f_0f0f_0f0f) | ((word & 0x0f0f_0f0f_0f0f_0f0f) << 4);
    word.swap_bytes() >> (64 - 2 * k)
}

/// Stack block size for vectorized ASCII-to-2-bit conversion in clean runs.
const CODE_BLOCK: usize = 256;

/// Packed byte-count increment for each 2-bit base code (A 0, C 1, G 2, T 3).
const COUNT_DELTA: [u32; 4] = [1, 1 << 8, 1 << 16, 1 << 24];

/// One step of a scan: a k-mer, or a byte other than A, C, G or T that ends a clean run.
#[cfg(test)]
enum Step {
    Kmer(KmerCode),
    Break,
}

/// Calls `visit` for every k-mer of `sequence` and for every byte that breaks a run.
#[cfg(test)]
fn scan(sequence: &[u8], k: u8, mut visit: impl FnMut(Step)) {
    let k = u32::from(k);
    let mask = kmer_mask(k);
    let (mut forward, mut reverse, mut bases) = (0u64, 0u64, 0u32);
    for (index, &byte) in sequence.iter().enumerate() {
        let code = CODE[usize::from(byte)];
        if code == OTHER {
            bases = 0;
            visit(Step::Break);
            continue;
        }
        let code = u64::from(code);
        forward = ((forward << 2) | code) & mask;
        reverse = (reverse >> 2) | ((3 - code) << (2 * (k - 1)));
        bases = (bases + 1).min(k);
        if bases == k {
            visit(Step::Kmer(KmerCode {
                position: index + 1 - k as usize,
                forward,
                reverse,
            }));
        }
    }
}

/// Position and flags packed into one `u64`: position in bits 0..62, reverse in bit 62,
/// entropy-pass in bit 63.
const POS_MASK: u64 = (1u64 << 62) - 1;
const REVERSE_SHIFT: u32 = 62;
const PASSES_SHIFT: u32 = 63;
const REVERSE_BIT: u64 = 1u64 << REVERSE_SHIFT;
const PASSES_BIT: u64 = 1u64 << PASSES_SHIFT;

/// One k-mer candidate in a streaming minimizer window (16 bytes).
#[derive(Clone, Copy, Default)]
struct MinEntry {
    /// The window order key, the jamhash of the canonical k-mer; seeds carry its index hash.
    hash: u64,
    pos_flags: u64,
}

impl MinEntry {
    #[inline(always)]
    fn passes(self) -> bool {
        self.pos_flags & PASSES_BIT != 0
    }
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
        if self.w == 1 {
            return Some(entry);
        }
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

    #[inline(always)]
    fn finish(&mut self) -> Option<MinEntry> {
        if self.count == 0 {
            return None;
        }
        let short = (self.count < self.w).then_some(self.prefix_min);
        self.count = 0;
        self.slot = 0;
        self.last_emitted = u64::MAX;
        short
    }
}

#[cfg(test)]
#[path = "seeds_tests.rs"]
mod tests;
