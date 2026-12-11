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

/// How seeds are chosen: open-closed mod-minimizers of k-mers in windows of w k-mers, ordered
/// by the ranks of their 7-mers, and the entropy limit of an ordinary seed.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct SeedScheme {
    /// Bases per k-mer, 9 to 32.
    pub k: u8,
    /// K-mers per window (w), at least 1.
    pub w: u16,
    /// The lowest Shannon entropy (bits, 0 to 2) of an ordinary seed.
    pub min_entropy: f64,
}

impl Default for SeedScheme {
    fn default() -> Self {
        Self {
            k: 25,
            w: 100,
            min_entropy: 1.0,
        }
    }
}

impl SeedScheme {
    /// Checks that every value lies in its range and that the anchors are odd and at least 9.
    pub fn validate(&self) -> Result<(), SeedError> {
        if !(9..=32).contains(&self.k) {
            return Err(SeedError::Scheme("k must be 9 to 32"));
        }
        if self.w == 0 {
            return Err(SeedError::Scheme(
                "w (k-mers per window) must be at least 1",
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
        Ok(())
    }

    /// Bases of the anchors that order the windows: k when k <= w, else 7 + (k - 7) mod w, so the
    /// anchor that wins a window lies inside the k-mer it selects.
    fn anchor_bases(&self) -> usize {
        let (k, w) = (usize::from(self.k), usize::from(self.w));
        match k <= w || k < RANK_BASES {
            true => k,
            false => RANK_BASES + (k - RANK_BASES) % w,
        }
    }

    /// The expected share of k-mers that are seeds: the cached density on a fixed random sequence.
    pub fn expected_density(&self) -> f64 {
        cached_density(*self).unwrap_or(2.0 / (f64::from(self.w) + 1.0))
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
        let gate = (u16::from(scheme.k) <= scheme.w)
            .then(|| Box::new(RankGate::new(usize::from(scheme.k))));
        Ok(Self {
            scheme,
            passes,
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
            None => (raw ^ salt) >> 4,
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

    /// Calls `emit` for every seed of a contig, run by run in ascending position: the open-closed
    /// mod-minimizer of each window of w k-mers of a clean run, or of a whole run shorter than one.
    /// Selected k-mers below the entropy limit give no seed; the salted seeds of their runs follow.
    pub fn seeds(&self, contig: &[u8], emit: impl FnMut(Kmer)) {
        self.seeds_with(contig, simd::has_avx2(), emit);
    }

    /// As `seeds`, with or without AVX2.
    fn seeds_with(&self, contig: &[u8], use_avx2: simd::Avx2Flag, mut emit: impl FnMut(Kmer)) {
        let k = usize::from(self.scheme.k);
        let mut scan = BlockScan::new(self.scheme);
        let mut low = (
            StreamingMinimizer::new(usize::from(self.scheme.w)),
            Vec::new(),
        );
        let mut start = 0;
        while start < contig.len() {
            let end = start + simd::find_non_acgt_with(&contig[start..], use_avx2);
            if end - start >= k {
                let run = &contig[start..end];
                self.open_closed(run, start, &mut emit, &mut low, &mut scan, use_avx2);
            }
            start = end + 1;
        }
        low.1.into_iter().for_each(emit);
    }

    /// The canonical k-mer and the packed position, strand and entropy flags of a k-mer read as
    /// `forward` and `reverse` with base counts `counts` at `position`.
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

    /// Emits the open-closed seeds of a clean run of at least k bases at `offset` in ascending
    /// position, block by block, and records the salted seeds of its low-complexity stretches.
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
        if kmers < w {
            scan.fill(run, use_avx2);
            self.low_kmers(&scan.codes, kmers, offset, low);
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
                self.low_kmers(&scan.codes, block_kmers, offset + first, low);
                scan.window_keys(count, use_avx2);
                for at in 0..count {
                    let Some(best) = scan.window_kmer(at) else {
                        continue;
                    };
                    if first + best != last {
                        last = first + best;
                        self.emit_kmer(scan, best, offset + first, emit);
                    }
                }
                first += count;
            }
        }
        low.1.extend(low.0.finish().map(|best| self.low_seed(best)));
    }

    /// Selects once in a run shorter than one window, among the anchors whose k-mer it holds.
    fn short_run(
        &self,
        scan: &mut BlockScan,
        kmers: usize,
        offset: usize,
        emit: &mut impl FnMut(Kmer),
    ) {
        let w = scan.w;
        let held = |at: &usize| at % w < kmers;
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

    /// Emits the k-mer at `at` of the block at `offset` as a seed when it reaches the entropy
    /// limit. With k <= w its anchor order tells whether it opens the gate of the main tier.
    #[inline]
    fn emit_kmer(&self, scan: &BlockScan, at: usize, offset: usize, emit: &mut impl FnMut(Kmer)) {
        let (forward, reverse) = code_pair(&scan.codes[at..], scan.k);
        let canonical = forward.min(reverse);
        if !self.passes_entropy(canonical) {
            return;
        }
        let raw = jamhash::jamhash_u64(canonical);
        let hash = match &self.gate {
            Some(gate) => {
                let opens = scan.orders[at] < GATE_LIMIT;
                debug_assert_eq!(opens, gate.opens(canonical));
                match opens {
                    true => raw >> 4,
                    false => raw | (u64::from(raw >> 60 == 0) << 60),
                }
            }
            None => raw >> 4,
        };
        emit(Kmer {
            hash,
            position: (offset + at) as u64,
            reverse: reverse < forward,
        });
    }

    /// Feeds the first `kmers` k-mers of a block at `offset` to the minimizer of low-complexity
    /// stretches. The base counts roll; only k-mers below the entropy limit are hashed.
    fn low_kmers(&self, codes: &[u8], kmers: usize, offset: usize, low: &mut LowRuns) {
        let k = usize::from(self.scheme.k);
        let delta = |code: u8| COUNT_DELTA[usize::from(code & 3)];
        let mut counts: u32 = codes[..k - 1].iter().map(|&code| delta(code)).sum();
        for (at, (&incoming, &outgoing)) in codes[k - 1..].iter().zip(codes).take(kmers).enumerate()
        {
            counts += delta(incoming);
            let (a, c, g) = (counts & 0xff, (counts >> 8) & 0xff, (counts >> 16) & 0xff);
            if !self.passes_counts(a as usize, c as usize, g as usize) {
                self.push_low(&codes[at..], offset + at, low);
            } else if !low.0.is_empty() {
                low.1.extend(low.0.finish().map(|best| self.low_seed(best)));
            }
            counts -= delta(outgoing);
        }
    }

    /// Pushes the k-mer at the start of `codes`, below the entropy limit, to the minimizer of
    /// its low-complexity stretch.
    #[cold]
    fn push_low(&self, codes: &[u8], position: usize, low: &mut LowRuns) {
        let (forward, reverse) = code_pair(codes, usize::from(self.scheme.k));
        let entry = MinEntry {
            hash: jamhash::jamhash_u64(forward.min(reverse)),
            pos_flags: position as u64 | (u64::from(reverse < forward) << REVERSE_SHIFT),
        };
        low.1
            .extend(low.0.push(entry).map(|best| self.low_seed(best)));
    }

    /// The salted seed of a low-complexity run; a salted index hash needs no canonical k-mer.
    fn low_seed(&self, entry: MinEntry) -> Kmer {
        Kmer {
            hash: self.index_hash(0, entry.hash, LOW_COMPLEXITY_SALT),
            position: entry.pos_flags & POS_MASK,
            reverse: entry.pos_flags & REVERSE_BIT != 0,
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

/// The low 60 bits of a hash, which the overflow tier keeps.
const LOW_BITS: u64 = (1 << 60) - 1;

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

/// The window order of a k-mer that is its own anchor (k <= w, or 7 + (k - 7) mod w = k), for
/// tests that plant a seed: order 0 is selected by every window that holds it.
#[cfg(test)]
pub(crate) fn kmer_order(bases: &[u8]) -> u16 {
    let code = bases.iter().fold(0, |word, &base| {
        (word << 2) | u64::from(CODE[usize::from(base)])
    });
    anchor_class(code, bases.len())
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

/// Bits of the rank gate of the main tier: it holds the open k-mers whose least 7-mer rank lies in
/// the lowest 1/16 of the ranks.
const GATE_BITS: u8 = 4;

/// Anchor orders below this value are open with a least rank that opens the gate.
const GATE_LIMIT: u16 = RANK_COUNT >> GATE_BITS;

/// The gate of the main tier of open-closed seeds with k <= w: open k-mers whose least 7-mer rank
/// lies below `GATE_LIMIT`.
struct RankGate {
    ranks: &'static [u16; 1 << 14],
    /// One bit per 7-mer code whose rank lies below the gate (2 KiB).
    below: [u64; 256],
    k: usize,
}

impl RankGate {
    fn new(k: usize) -> Self {
        let ranks = ranks();
        let mut below = [0u64; 256];
        for (code, &rank) in ranks.iter().enumerate() {
            if rank < GATE_LIMIT {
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

/// Windows per block of the open-closed scanner. A block computes again the w + k - 2 bases it
/// shares with the next one.
const BLOCK_WINDOWS: usize = 4096;

/// The minimizer and the salted seeds of the low-complexity stretches of a contig.
type LowRuns = (StreamingMinimizer, Vec<Kmer>);

/// The working arrays of the open-closed scanner for one block of a clean run: base codes, 7-mer
/// ranks, anchor orders and the least keys of the windows, kept across the runs of a contig.
struct BlockScan {
    k: usize,
    w: usize,
    /// Bases per anchor.
    anchor: usize,
    /// Anchors per window: w + k - anchor.
    span: usize,
    /// 7-mers on each side of the middle 7-mer of an anchor.
    half: usize,
    codes: Vec<u8>,
    quads: Vec<u8>,
    ranks: Vec<u16>,
    /// The least rank of the `half` 7-mers from each 7-mer on.
    sides: Vec<u16>,
    /// Class and least rank of each anchor, as `simd::anchor_orders` gives them.
    orders: Vec<u16>,
    /// The least order of each window with its leftmost, and with its rightmost anchor.
    lefts: Vec<u32>,
    rights: Vec<u32>,
    spare: (Vec<u16>, Vec<u32>),
    /// Anchors of the least order of tied windows, by rising (jamhash, canonical code).
    ties: VecDeque<(u64, u64, usize)>,
    /// The order of the queued ties and the last anchor examined for them.
    tie_state: Option<(u16, usize)>,
    /// Keys of the last window examined; the same keys keep its k-mer when anchor == k.
    previous: (u32, u32),
}

impl BlockScan {
    fn new(scheme: SeedScheme) -> Self {
        let (k, w) = (usize::from(scheme.k), usize::from(scheme.w));
        let anchor = scheme.anchor_bases();
        Self {
            k,
            w,
            anchor,
            span: w + k - anchor,
            half: (anchor - RANK_BASES) / 2,
            codes: Vec::new(),
            quads: Vec::new(),
            ranks: Vec::new(),
            sides: Vec::new(),
            orders: Vec::new(),
            lefts: Vec::new(),
            rights: Vec::new(),
            spare: (Vec::new(), Vec::new()),
            ties: VecDeque::new(),
            tie_state: None,
            previous: (u32::MAX, u32::MAX),
        }
    }

    /// Codes, 7-mer ranks and anchor orders of the clean `bases`, at least one anchor long.
    fn fill(&mut self, bases: &[u8], use_avx2: simd::Avx2Flag) {
        self.codes.resize(bases.len(), 0);
        simd::ascii_to_2bit_with(bases, &mut self.codes, use_avx2);
        simd::rank_rmers(&self.codes, ranks(), &mut self.quads, &mut self.ranks);
        self.sides.clone_from(&self.ranks);
        simd::sliding_least(&mut self.sides, self.half, &mut self.spare.0, use_avx2);
        self.orders.resize(bases.len() + 1 - self.anchor, 0);
        let (ranks, sides) = (&self.ranks, &self.sides);
        simd::anchor_orders(ranks, sides, self.half, &mut self.orders, use_avx2);
        self.tie_state = None;
        self.previous = (u32::MAX, u32::MAX);
    }

    /// The least keys of the windows of the block, one per window.
    fn window_keys(&mut self, count: usize, use_avx2: simd::Avx2Flag) {
        simd::pack_keys(&self.orders, &mut self.lefts, &mut self.rights);
        simd::sliding_least(&mut self.lefts, self.span, &mut self.spare.1, use_avx2);
        simd::sliding_least(&mut self.rights, self.span, &mut self.spare.1, use_avx2);
        debug_assert_eq!(self.lefts.len(), count);
    }

    /// The k-mer that window `at` of the block selects, or `None` when it keeps the k-mer of
    /// the last window examined.
    #[inline(always)]
    fn window_kmer(&mut self, at: usize) -> Option<usize> {
        let keys = (self.lefts[at], self.rights[at]);
        if keys == self.previous && self.anchor == self.k {
            return None;
        }
        self.previous = keys;
        let left = (keys.0 & simd::INDEX_MASK) as usize;
        let right = (simd::INDEX_MASK - (keys.1 & simd::INDEX_MASK)) as usize;
        if left != right {
            return Some(self.tied_kmer(at, left, (keys.0 >> simd::INDEX_BITS) as u16));
        }
        self.tie_state = None;
        Some(self.kmer_of(at, left))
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
        let from = match self.tie_state {
            Some((order, end)) if order == least => end + 1,
            _ => {
                self.ties.clear();
                left
            }
        };
        for anchor_at in from..=last {
            if self.orders[anchor_at] == least {
                let (raw, canonical) = self.anchor_key(anchor_at);
                while (self.ties.back()).is_some_and(|tie| (tie.0, tie.1) > (raw, canonical)) {
                    self.ties.pop_back();
                }
                self.ties.push_back((raw, canonical, anchor_at));
            }
        }
        self.tie_state = Some((least, last));
        while self.ties.front().is_some_and(|tie| tie.2 < at) {
            self.ties.pop_front();
        }
        let (raw, canonical, best) = self.ties[0];
        if self.anchor == self.k {
            return best;
        }
        let equal = self
            .ties
            .iter()
            .take_while(|tie| (tie.0, tie.1) == (raw, canonical));
        let kmers = equal.map(|tie| self.kmer_of(at, tie.2));
        kmers
            .min_by_key(|&kmer| self.kmer_key(kmer))
            .unwrap_or(best)
    }

    /// The jamhash and canonical code of the anchor at `at`.
    fn anchor_key(&self, at: usize) -> (u64, u64) {
        let (forward, reverse) = code_pair(&self.codes[at..], self.anchor);
        let canonical = forward.min(reverse);
        (jamhash::jamhash_u64(canonical), canonical)
    }

    /// The order of equal anchors by their k-mers: jamhash, canonical code, then start.
    fn kmer_key(&self, at: usize) -> (u64, u64, usize) {
        let (forward, reverse) = code_pair(&self.codes[at..], self.k);
        let canonical = forward.min(reverse);
        (jamhash::jamhash_u64(canonical), canonical, at)
    }
}

/// The 2-bit codes of the first `bases` codes of `codes` as read and as reverse complement.
#[inline]
fn code_pair(codes: &[u8], bases: usize) -> (u64, u64) {
    let shift = 2 * (bases - 1);
    codes[..bases]
        .iter()
        .fold((0, 0), |(forward, reverse), &code| {
            let code = u64::from(code);
            (
                (forward << 2) | code,
                (reverse >> 2) | ((3 - code) << shift),
            )
        })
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
