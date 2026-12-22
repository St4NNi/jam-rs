//! Chains: anchors of one strand in order along nearly the same diagonal.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::anchors::{
    Anchor, PackedBases, QueryTable, clean_base_code, count_anchors, find_anchors,
    occurrence_counts, packed_count, packed_low_free,
};
use super::{AlignmentError, Budgeted, Strand};
use crate::seeds::reverse_code;
use std::ops::Range;

/// Colinear anchors of one strand, in increasing oriented contig position.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Chain {
    /// The contig strand of all anchors.
    pub strand: Strand,
    /// The anchors in order.
    pub anchors: Vec<Anchor>,
    /// Query offset of every anchor from the first, counted across the origin of a circular query.
    pub offsets: Vec<u32>,
    /// The chain score: matched anchor bases less the cost of drifting links.
    pub score: i64,
}

/// How anchors are chained.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct ChainConfig {
    /// Largest contig and query distance between consecutive anchors of a chain.
    pub max_gap: u32,
    /// The fewest anchors of a chain.
    pub min_anchors: u32,
    /// The shortest exact stretch a chain must reach. Its score may fall 2 (stride - 1) below,
    /// as the anchors of such a stretch can miss bases at both ends.
    pub min_score: i64,
}

impl Default for ChainConfig {
    fn default() -> Self {
        Self {
            max_gap: 5_000,
            min_anchors: 3,
            min_score: 40,
        }
    }
}

impl ChainConfig {
    /// Checks that the gap and the anchor count are positive.
    pub fn validate(self) -> Result<(), AlignmentError> {
        if self.max_gap == 0 || self.min_anchors == 0 {
            return Err(AlignmentError::InvalidChainConfig);
        }
        Ok(())
    }

    /// The shortest stretch a chain of anchors of length `a` can span; walks must reach it too.
    pub fn min_length(self, a: u8) -> u64 {
        let a = u64::from(a);
        a.max(self.min_score.max(1) as u64)
            .max(a + u64::from(self.min_anchors) - 1)
    }
}

/// Bytes of anchors and chaining arrays of one window.
pub const CHAINING_BYTES: usize = 64 << 20;

/// The chains of an alignment window, and the k-mers it leaves to dense walks.
pub struct WindowChains {
    /// The chains, best score first per strand.
    pub chains: Vec<Chain>,
    /// K-mers with more query occurrences than this gave no anchors, so dense walks recover
    /// their copies (0: every k-mer). `None` when every k-mer gave anchors.
    pub dense_above: Option<usize>,
}

/// The chains of a window within the chaining budget. The chains of a periodic window may hold
/// at most `periodic_bytes`, and chaining may examine at most `max_examined` predecessors.
/// `stopped` is asked now and then while chaining; when it says yes, chaining ends with
/// `AlignmentError::Stopped`.
pub fn window_chains(
    table: &QueryTable,
    window: &[u8],
    scratch: &mut Vec<Anchor>,
    periodic_bytes: usize,
    max_examined: u64,
    stopped: &dyn Fn() -> bool,
) -> Result<WindowChains, AlignmentError> {
    chains_with_anchors(
        table,
        window,
        scratch,
        None,
        periodic_bytes,
        max_examined,
        stopped,
    )
    .map(|(found, _)| found)
}

/// As `window_chains`, reusing valid full-window `precomputed` anchors to avoid rescanning, and
/// returning both `WindowChains` and the anchor count of the window.
pub(crate) fn chains_with_anchors(
    table: &QueryTable,
    window: &[u8],
    scratch: &mut Vec<Anchor>,
    precomputed: Option<&[Anchor]>,
    periodic_bytes: usize,
    max_examined: u64,
    stopped: &dyn Fn() -> bool,
) -> Result<(WindowChains, usize), AlignmentError> {
    if let Some(pre) = precomputed
        && !table.circular()
        && !table.is_periodic()
        && anchor_bytes(pre.len(), table) <= CHAINING_BYTES
    {
        let mut chains = Vec::new();
        let split = pre.partition_point(|anchor| anchor.strand == Strand::Forward);
        let mut examined = Examined::new(max_examined, stopped);
        examined.window_anchors = pre.len();
        for strand in [&pre[..split], &pre[split..]] {
            chain_anchors(table, strand, &mut chains, &mut examined)?;
        }
        return Ok((
            WindowChains {
                chains,
                dense_above: None,
            },
            pre.len(),
        ));
    }
    scratch.clear();
    // Every copy of a circular repeat is on many diagonals at once; dense walks take them all.
    if table.circular() && table.periodic_pair(window).is_some() {
        let chains = Vec::new();
        return Ok((
            WindowChains {
                chains,
                dense_above: Some(0),
            },
            0,
        ));
    }
    if let Some(chains) = periodic_chains(table, window, periodic_bytes)? {
        return Ok((
            WindowChains {
                chains,
                dense_above: None,
            },
            0,
        ));
    }
    // The cut depends on this window alone; a larger buffer kept from an earlier window is
    // shrunk, so it neither changes the cut nor holds memory beyond the budget.
    let budget = anchor_budget(table, window);
    scratch.shrink_to(budget.expected);
    find_anchors(table, window, scratch, budget.above, budget.expected);
    let mut chains = Vec::new();
    let split = scratch.partition_point(|anchor| anchor.strand == Strand::Forward);
    let mut examined = Examined::new(max_examined, stopped);
    examined.window_anchors = scratch.len();
    for strand in [&scratch[..split], &scratch[split..]] {
        chain_anchors(table, strand, &mut chains, &mut examined)?;
    }
    Ok((
        WindowChains {
            chains,
            dense_above: budget.above,
        },
        scratch.len(),
    ))
}

/// Whether `count` anchors cannot form a chain, stay within `CHAINING_BYTES`, and examine fewer
/// predecessors than both `max_examined` and `STOP_CHECK`.
pub(crate) fn empty_fits(table: &QueryTable, max_examined: u64, count: usize) -> bool {
    let fewest = table.fewest_anchors() as usize;
    let pairs = (count as u64).saturating_mul(count.saturating_sub(1) as u64) / 2;
    count < fewest
        && anchor_bytes(count, table) <= CHAINING_BYTES
        && pairs <= max_examined
        && pairs < STOP_CHECK
}

/// The anchors of a window whose clean packed `bases` (read as reverse complement when `reverse`)
/// provably give no chain in `chains_with_anchors` and no dense walk of `table` or `low`; `None`
/// when not proven.
pub(crate) fn packed_empty_oriented(
    table: &QueryTable,
    low: Option<&QueryTable>,
    bases: PackedBases<'_>,
    reverse: bool,
    dense_bytes: usize,
    max_examined: u64,
) -> Option<usize> {
    // Periodic and circular queries chain or walk copies without anchors, and low walks price
    // the window itself against the dense budget even when they find no start.
    if table.circular()
        || table.is_periodic()
        || u32::try_from(bases.len).is_err()
        || (low.is_some() && bases.len > dense_bytes)
    {
        return None;
    }
    let a = usize::from(table.anchors().a);
    let stride = usize::from(table.anchors().stride);
    // Strided offsets `0, stride, ...` of `rc(R)` visit the same canonical k-mers as forward
    // offsets `phase, phase + stride, ...` where `phase = (len - a) % stride`.
    let oriented = if reverse && bases.len >= a {
        let phase = (bases.len - a) & (stride - 1);
        PackedBases {
            chunks: bases.chunks,
            first: bases.first + phase,
            len: bases.len - phase,
        }
    } else {
        bases
    };
    let count = packed_count(table, oriented, |count| {
        empty_fits(table, max_examined, count)
    })?;
    low.is_none_or(|low| packed_low_free(low, bases, reverse))
        .then_some(count)
}

/// The anchors of a window whose clean packed `bases` provably give no chain in
/// `chains_with_anchors` and no dense walk of `table` or `low`; `None` when not proven.
pub(crate) fn packed_empty(
    table: &QueryTable,
    low: Option<&QueryTable>,
    bases: PackedBases<'_>,
    dense_bytes: usize,
    max_examined: u64,
) -> Option<usize> {
    packed_empty_oriented(table, low, bases, false, dense_bytes, max_examined)
}

/// Rolling base-count step table: adds incoming 2-bit base (high 2 bits) and removes leaving
/// base (low 2 bits) in one packed `u32` (byte lanes A, C, G, T).
const BASE_STEP: [u32; 16] = {
    let mut step = [0u32; 16];
    let mut at = 0;
    while at < 16 {
        step[at] = (1u32 << (8 * (at >> 2))).wrapping_sub(1 << (8 * (at & 3)));
        at += 1;
    }
    step
};

/// Packed edge bases (`<= 30` 2-bit bases each) of one reference tile for seam k-mer checks.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) struct TileEdges {
    left: u64,
    right: u64,
    len: usize,
}

impl TileEdges {
    pub(crate) fn full_edge(self) -> bool {
        self.len >= 30
    }
}

/// Pre-scanned query anchor positions of one cluster reference tile `Rep(t)`. Proves emptiness
/// of any single-tile exact copy (forward or reverse) in O(log H) without touching tile bases.
pub(crate) struct TileAnchors {
    hits: Box<[(u32, u32)]>,
    low_hits: Box<[u32]>,
    len: usize,
    left_edge: u64,
    right_edge: u64,
    #[allow(dead_code)]
    pub(crate) right_seam_empty: bool,
    k: u8,
    low_k: u8,
    stride: u8,
    has_low: bool,
}

/// Packs `count <= 30` 2-bit bases starting at `start` in `packed` into bits `0..2*count`.
fn pack_edge(packed: &[u8], start: usize, count: usize) -> u64 {
    let mut bits = 0u64;
    for i in 0..count {
        let at = start + i;
        let code = u64::from((packed[at / 4] >> (2 * (at % 4))) & 3);
        bits |= code << (2 * i);
    }
    bits
}

impl TileAnchors {
    /// Scans all k-mer positions of clean 2-bit `packed` (`len` bases) once against `table` and
    /// optional `low`. Returns `None` for circular/periodic queries or truncated tile bytes.
    pub(crate) fn build(
        table: &QueryTable,
        low: Option<&QueryTable>,
        packed: &[u8],
        len: usize,
    ) -> Option<Self> {
        if table.circular()
            || table.is_periodic()
            || u32::try_from(len).is_err()
            || len.div_ceil(4) > packed.len()
        {
            return None;
        }
        let k = table.anchors().a;
        let stride = table.anchors().stride;
        let (hits, low_hits, low_k, has_low) = match low {
            None => (
                scan_tile_main(table, packed, len, usize::from(k)),
                Vec::new(),
                0,
                false,
            ),
            Some(low) if low.anchors().a == k => {
                let (hits, low_hits) = scan_tile_both(table, low, packed, len, usize::from(k));
                (hits, low_hits, k, true)
            }
            Some(low) => {
                let low_k = low.anchors().a;
                let hits = scan_tile_main(table, packed, len, usize::from(k));
                let low_hits = scan_tile_low(low, packed, len, usize::from(low_k));
                (hits, low_hits, low_k, true)
            }
        };
        let edge = len.min(30);
        let left_edge = pack_edge(packed, 0, edge);
        let right_edge = pack_edge(packed, len - edge, edge);
        Some(Self {
            hits: hits.into_boxed_slice(),
            low_hits: low_hits.into_boxed_slice(),
            len,
            left_edge,
            right_edge,
            right_seam_empty: false,
            k,
            low_k,
            stride,
            has_low,
        })
    }

    /// Whether the entire tile holds zero query anchors and zero low-complexity hits.
    pub(crate) fn is_empty(&self) -> bool {
        self.hits.is_empty() && self.low_hits.is_empty()
    }

    /// Number of reference bases covered by this tile.
    pub(crate) fn len(&self) -> usize {
        self.len
    }

    /// Packed edge bases of this tile for lock-free inter-tile seam certification.
    pub(crate) fn edges(&self) -> TileEdges {
        TileEdges {
            left: self.left_edge,
            right: self.right_edge,
            len: self.len,
        }
    }

    /// Records the certified emptiness state of the seam to the following tile.
    #[allow(dead_code)]
    pub(crate) fn set_right_seam(&mut self, empty: bool) {
        self.right_seam_empty = empty;
    }

    /// Whether this tile index was built for a query with matching k-mer and low parameters.
    pub(crate) fn matches_query(&self, table: &QueryTable, low: Option<&QueryTable>) -> bool {
        !table.circular()
            && !table.is_periodic()
            && table.anchors().a == self.k
            && table.anchors().stride == self.stride
            && low.is_some() == self.has_low
            && low.map_or(0, |l| l.anchors().a) == self.low_k
    }

    /// Whether zero anchors satisfy `empty_fits` for `table` and `max_examined`.
    pub(crate) fn empty_zero_fits(table: &QueryTable, max_examined: u64) -> bool {
        empty_fits(table, max_examined, 0)
    }

    /// Whether no query anchor at `phase` (modulo `stride`) and no `low` hit starts in `starts`.
    pub(crate) fn range_empty(
        &self,
        starts: Range<usize>,
        phase: Option<u8>,
        has_low: bool,
    ) -> bool {
        if starts.start >= starts.end {
            return true;
        }
        if has_low && !self.low_hits.is_empty() {
            let at = self
                .low_hits
                .partition_point(|&pos| pos < starts.start as u32);
            if self
                .low_hits
                .get(at)
                .is_some_and(|&pos| (pos as usize) < starts.end)
            {
                return false;
            }
        }
        if let Some(phase) = phase
            && !self.hits.is_empty()
        {
            let mask = u32::from(self.stride) - 1;
            let want = u32::from(phase) & mask;
            let at = self
                .hits
                .partition_point(|&(pos, _)| pos < starts.start as u32);
            for &(pos, _) in &self.hits[at..] {
                if pos as usize >= starts.end {
                    break;
                }
                if (pos & mask) == want {
                    return false;
                }
            }
        }
        true
    }

    /// Checks all canonical k-mers straddling `left || right` (`2*(max(a, low_k)-1)` bases)
    /// against `table` and `low` (`below_either`). Returns `false` if a tile is too short.
    pub(crate) fn seam_empty(
        table: &QueryTable,
        low: Option<&QueryTable>,
        left: TileEdges,
        right: TileEdges,
        require_right: bool,
    ) -> bool {
        if table.circular() || table.is_periodic() {
            return false;
        }
        let a = usize::from(table.anchors().a);
        let low_k = low.map_or(0, |l| usize::from(l.anchors().a));
        let pad = a.max(low_k).saturating_sub(1);
        if pad > 30 || left.len < pad || (require_right && right.len < pad) {
            return false;
        }
        if pad == 0 {
            return true;
        }
        let l_take = left.len.min(pad);
        let r_take = right.len.min(pad);
        let l_edge_len = left.len.min(30);
        let l_skip = l_edge_len - l_take;
        let mut codes = [0u8; 60];
        for (i, slot) in codes.iter_mut().enumerate().take(l_take) {
            *slot = ((left.right >> (2 * (l_skip + i))) & 3) as u8;
        }
        for (i, slot) in codes[l_take..l_take + r_take].iter_mut().enumerate() {
            *slot = ((right.left >> (2 * i)) & 3) as u8;
        }
        let total = l_take + r_take;
        if total >= a {
            let mask = (1u64 << (2 * a)) - 1;
            let mut kmer = 0u64;
            for (idx, &code) in codes[..total].iter().enumerate() {
                kmer = ((kmer << 2) | u64::from(code)) & mask;
                if idx + 1 >= a {
                    let start = idx + 1 - a;
                    if start < l_take && start + a > l_take && table.multiplicity(kmer) > 0 {
                        return false;
                    }
                }
            }
        }
        if let Some(low) = low
            && total >= low_k
        {
            let (mask, shift) = ((1u64 << (2 * low_k)) - 1, 2 * (low_k - 1));
            let (mut kmer, mut counts) = (0u64, low_k as u32);
            for (idx, &code) in codes[..total].iter().enumerate() {
                let c = u64::from(code);
                counts = counts.wrapping_add(BASE_STEP[((c << 2) | (kmer >> shift)) as usize]);
                kmer = ((kmer << 2) | c) & mask;
                if idx + 1 >= low_k {
                    let start = idx + 1 - low_k;
                    if start < l_take && start + low_k > l_take && tile_low_hit(low, counts, kmer) {
                        return false;
                    }
                }
            }
        }
        true
    }

    /// Exact anchor count for an exact-copy window `range` (tile coordinates, on `reverse`
    /// strand when true) when it provably matches `packed_empty`; `None` otherwise.
    pub(crate) fn prove_empty(
        &self,
        table: &QueryTable,
        has_low: bool,
        range: Range<usize>,
        reverse: bool,
        dense_bytes: usize,
        max_examined: u64,
    ) -> Option<usize> {
        let len = range.end.checked_sub(range.start)?;
        let k = usize::from(self.k);
        if range.end > self.len
            || len < k
            || table.circular()
            || table.is_periodic()
            || table.anchors().a != self.k
            || table.anchors().stride != self.stride
            || has_low != self.has_low
            || u32::try_from(len).is_err()
            || (has_low && len > dense_bytes)
        {
            return None;
        }
        if has_low && !self.low_hits.is_empty() {
            let low_k = usize::from(self.low_k);
            if len >= low_k {
                let max_pos = (range.end - low_k) as u32;
                let at = self
                    .low_hits
                    .partition_point(|&pos| pos < range.start as u32);
                if self.low_hits.get(at).is_some_and(|&pos| pos <= max_pos) {
                    return None;
                }
            }
        }
        if !empty_fits(table, max_examined, 0) {
            return None;
        }
        let mut count = 0usize;
        if !self.hits.is_empty() {
            let max_pos = (range.end - k) as u32;
            let mask = u32::from(self.stride) - 1;
            // Forward samples tile positions congruent to `start`; reverse samples `end - k`.
            let phase = if reverse {
                max_pos & mask
            } else {
                (range.start as u32) & mask
            };
            let at = self
                .hits
                .partition_point(|&(pos, _)| pos < range.start as u32);
            for &(pos, mult) in &self.hits[at..] {
                if pos > max_pos {
                    break;
                }
                if (pos & mask) == phase {
                    count = count.saturating_add(mult as usize);
                    if !empty_fits(table, max_examined, count) {
                        return None;
                    }
                }
            }
        }
        Some(count)
    }

    /// The anchors of the k-mers that start at every `stride`-th base of `run`, those without a
    /// change from this index and the others from the bases of the tile, `packed`. `None` when a
    /// k-mer may start a dense walk of `low`.
    pub(crate) fn run_anchors(
        &self,
        table: &QueryTable,
        low: Option<&QueryTable>,
        packed: &[u8],
        run: &TileRun<'_>,
    ) -> Option<usize> {
        let (k, stride) = (u32::from(self.k), u32::from(self.stride));
        let last = (run.bases.end.checked_sub(k)).filter(|&last| last >= run.bases.start)?;
        // Whether a k-mer holds none of the sites, of which `passed` lie before it. It is asked of
        // ascending positions.
        let intact = |passed: &mut usize, at: u32| {
            *passed += run.sites[*passed..].partition_point(|site| site >> 2 < at);
            (run.sites.get(*passed)).is_none_or(|site| site >> 2 >= at + k)
        };
        let (mut low_passed, mut passed) = (0, 0);
        let first = self.low_hits.partition_point(|&at| at < run.bases.start);
        let mut low_hits = self.low_hits[first..].iter().take_while(|&&at| at <= last);
        if low_hits.any(|&at| intact(&mut low_passed, at)) {
            return None;
        }
        let first = self.hits.partition_point(|&(at, _)| at < run.bases.start);
        let mut count = (self.hits[first..].iter())
            .take_while(|(at, _)| *at <= last)
            .filter(|&&(at, _)| {
                at & (stride - 1) == run.phase & (stride - 1) && intact(&mut passed, at)
            })
            .map(|&(_, more)| more as usize)
            .sum::<usize>();
        let (mask, mut from) = ((1u64 << (2 * k)) - 1, run.bases.start);
        for (index, site) in run.sites.iter().enumerate() {
            let position = site >> 2;
            from = from.max((position + 1).saturating_sub(k));
            for at in from..=position.min(last) {
                let looked_up = at & (stride - 1) == run.phase & (stride - 1);
                if !looked_up && low.is_none() {
                    continue;
                }
                let mut word = packed_word(packed, at as usize);
                let held = run.sites[index..].iter();
                for site in held.take_while(|site| *site >> 2 < at + k) {
                    word ^= u64::from(site & 3) << (2 * ((site >> 2) - at));
                }
                // The first base lies lowest, so the inverse is the k-mer of the other strand.
                let kmer = !word & mask;
                if low.is_some_and(|low| low.has_kmer(kmer)) {
                    return None;
                }
                if looked_up {
                    count = count.saturating_add(table.multiplicity(kmer));
                }
            }
            from = from.max(position + 1);
        }
        Some(count)
    }

    /// Whether `run_anchors` can look at the k-mers of `table` and `low`: both have one length,
    /// which `packed_word` holds.
    pub(crate) fn takes_runs(table: &QueryTable, low: Option<&QueryTable>) -> bool {
        let k = table.anchors().a;
        usize::from(k) <= WORD_BASES && low.is_none_or(|low| low.anchors().a == k)
    }

    /// Strand-general packed empty-window proof delegating to `packed_empty_oriented`.
    pub(crate) fn prove_packed(
        table: &QueryTable,
        low: Option<&QueryTable>,
        bases: PackedBases<'_>,
        reverse: bool,
        dense_bytes: usize,
        max_examined: u64,
    ) -> Option<usize> {
        packed_empty_oriented(table, low, bases, reverse, dense_bytes, max_examined)
    }

    /// Approximate heap and inline bytes held by this tile anchor index.
    pub(crate) fn bytes(&self) -> usize {
        std::mem::size_of::<Self>()
            + self.hits.len() * std::mem::size_of::<(u32, u32)>()
            + self.low_hits.len() * std::mem::size_of::<u32>()
    }
}

/// Bases `bases` of a reference tile with the substitutions `sites`, `position << 2 | xor` in
/// ascending order, where k-mers at positions equal to `phase` modulo the stride are looked up.
pub(crate) struct TileRun<'a> {
    pub bases: Range<u32>,
    pub sites: &'a [u32],
    pub phase: u32,
    /// Whether the window reads the bases as their reverse complement.
    pub reverse: bool,
}

impl TileRun<'_> {
    /// The first and the last `count` bases of the run as the window reads them, the first one
    /// lowest, from the bases of the tile.
    pub(crate) fn edges(&self, packed: &[u8], count: usize) -> (u64, u64) {
        let edge = |from: u32| {
            let mut word = packed_word(packed, from as usize) & ((1 << (2 * count)) - 1);
            let first = self.sites.partition_point(|site| site >> 2 < from);
            let held = self.sites[first..].iter();
            for site in held.take_while(|site| *site >> 2 < from + count as u32) {
                word ^= u64::from(site & 3) << (2 * ((site >> 2) - from));
            }
            word
        };
        let (low, high) = (edge(self.bases.start), edge(self.bases.end - count as u32));
        match self.reverse {
            true => (reverse_code(high, count), reverse_code(low, count)),
            false => (low, high),
        }
    }
}

/// The longest k-mers whose `k - 1` bases on both sides of a seam one word holds.
const SEAM_K: usize = 17;

/// The anchors of the k-mers across the seam of two runs that follow each other, of which `tail`
/// and `head` are the `k - 1` bases beside it. The k-mer at `first` and each `stride`-th after it
/// are looked up. `None` for longer k-mers, and when one may start a dense walk of `low`.
pub(crate) fn seam_anchors(
    table: &QueryTable,
    low: Option<&QueryTable>,
    (tail, head): (u64, u64),
    first: usize,
) -> Option<usize> {
    let (k, stride) = (
        usize::from(table.anchors().a),
        usize::from(table.anchors().stride),
    );
    if k > SEAM_K {
        return None;
    }
    let (word, mask) = (tail | head << (2 * (k - 1)), (1u64 << (2 * k)) - 1);
    let kmer = |at: usize| !(word >> (2 * at)) & mask;
    if low.is_some_and(|low| (0..k - 1).any(|at| low.has_kmer(kmer(at)))) {
        return None;
    }
    let looked_up = (first..k - 1).step_by(stride);
    Some(looked_up.map(|at| table.multiplicity(kmer(at))).sum())
}

/// The bases that `packed_word` gives from any position, also three positions further on.
const WORD_BASES: usize = 28;

/// At least `WORD_BASES` bases of `packed` from base `at` on, the first one lowest; zeros past the
/// end.
#[inline(always)]
pub(super) fn packed_word(packed: &[u8], at: usize) -> u64 {
    let rest = &packed[at / 4..];
    let word = match rest.first_chunk() {
        Some(bytes) => u64::from_le_bytes(*bytes),
        None => (rest.iter().rev()).fold(0, |word, &byte| word << 8 | u64::from(byte)),
    };
    word >> (2 * (at % 4))
}

/// The anchors of the k-mers at every `stride`-th base of clean ASCII `bases` from `first` on.
/// `None` when a k-mer from the first base on may start a dense walk of `low`.
pub(crate) fn gap_anchors(
    table: &QueryTable,
    low: Option<&QueryTable>,
    bases: &[u8],
    first: usize,
) -> Option<usize> {
    if low.is_some_and(|low| !ascii_low_run(low, bases)) {
        return None;
    }
    let (a, stride) = (
        usize::from(table.anchors().a),
        usize::from(table.anchors().stride),
    );
    let starts = (first..(bases.len() + 1).saturating_sub(a)).step_by(stride);
    let codes = |at: usize| {
        let kmer = bases[at..at + a].iter();
        kmer.fold(0u64, |kmer, &base| kmer << 2 | clean_base_code(base))
    };
    Some(starts.map(|at| table.multiplicity(codes(at))).sum())
}

/// The positions of a tile whose k-mers the query holds, ascending, with their occurrences.
fn scan_tile_main(table: &QueryTable, packed: &[u8], len: usize, k: usize) -> Vec<(u32, u32)> {
    let mut hits = Vec::new();
    let mask = (1u64 << (2 * k)) - 1;
    if k > WORD_BASES {
        let (mut kmer, mut seen) = (0u64, 0usize);
        visit_packed_tile(packed, len, |code| {
            (kmer, seen) = ((kmer << 2 | code) & mask, seen + 1);
            let more = if seen < k {
                0
            } else {
                table.multiplicity(kmer)
            };
            if more > 0 {
                hits.push(((seen - k) as u32, more as u32));
            }
        });
        return hits;
    }
    // One word holds the k-mers of the four positions of a byte, each as its reverse complement.
    let starts = (len + 1).saturating_sub(k);
    let mut first = 0;
    while first < starts {
        first = table.next_held(packed, first..starts, mask);
        if first >= starts {
            break;
        }
        let word = packed_word(packed, first);
        let kmer = |lane: usize| !(word >> (2 * lane)) & mask;
        for at in first..starts.min(first + 4) {
            let more = table.multiplicity(kmer(at - first));
            if more > 0 {
                hits.push((at as u32, more as u32));
            }
        }
        first += 4;
    }
    hits
}

#[inline(always)]
fn tile_low_hit(low: &QueryTable, counts: u32, kmer: u64) -> bool {
    match low.below.as_ref() {
        // Check both strand count orders to stay sound across 1-ULP entropy boundary rounding.
        Some(limit) => limit.below_either(counts) && low.has_kmer(kmer),
        None => low.has_kmer(kmer),
    }
}

#[inline(always)]
fn visit_packed_tile(packed: &[u8], len: usize, mut visit: impl FnMut(u64)) {
    let full = len / 4;
    for &byte in &packed[..full] {
        visit(u64::from(byte & 3));
        visit(u64::from((byte >> 2) & 3));
        visit(u64::from((byte >> 4) & 3));
        visit(u64::from((byte >> 6) & 3));
    }
    let tail = len % 4;
    if tail > 0 {
        let byte = packed[full];
        for lane in 0..tail {
            visit(u64::from((byte >> (2 * lane)) & 3));
        }
    }
}

fn scan_tile_both(
    table: &QueryTable,
    low: &QueryTable,
    packed: &[u8],
    len: usize,
    k: usize,
) -> (Vec<(u32, u32)>, Vec<u32>) {
    let (mut hits, mut low_hits) = (Vec::new(), Vec::new());
    if len < k {
        return (hits, low_hits);
    }
    let (mask, shift) = ((1u64 << (2 * k)) - 1, 2 * (k - 1));
    let (mut kmer, mut counts, mut seen) = (0u64, k as u32, 0usize);
    visit_packed_tile(packed, len, |code| {
        counts = counts.wrapping_add(BASE_STEP[((code << 2) | (kmer >> shift)) as usize]);
        kmer = ((kmer << 2) | code) & mask;
        seen += 1;
        if seen >= k {
            let pos = (seen - k) as u32;
            let mult = table.multiplicity(kmer);
            if mult > 0 {
                hits.push((pos, mult as u32));
            }
            if tile_low_hit(low, counts, kmer) {
                low_hits.push(pos);
            }
        }
    });
    (hits, low_hits)
}

fn scan_tile_low(low: &QueryTable, packed: &[u8], len: usize, k: usize) -> Vec<u32> {
    let mut low_hits = Vec::new();
    if len < k {
        return low_hits;
    }
    let (mask, shift) = ((1u64 << (2 * k)) - 1, 2 * (k - 1));
    let (mut kmer, mut counts, mut seen) = (0u64, k as u32, 0usize);
    visit_packed_tile(packed, len, |code| {
        counts = counts.wrapping_add(BASE_STEP[((code << 2) | (kmer >> shift)) as usize]);
        kmer = ((kmer << 2) | code) & mask;
        seen += 1;
        if seen >= k && tile_low_hit(low, counts, kmer) {
            low_hits.push((seen - k) as u32);
        }
    });
    low_hits
}

/// Base count increment per ASCII byte (A/a lane 0, C/c lane 1, G/g lane 2, T/t lane 3).
const BASE_LANE: [u32; 256] = {
    let mut table = [0u32; 256];
    table[b'A' as usize] = 1;
    table[b'a' as usize] = 1;
    table[b'C' as usize] = 1 << 8;
    table[b'c' as usize] = 1 << 8;
    table[b'G' as usize] = 1 << 16;
    table[b'g' as usize] = 1 << 16;
    table[b'T' as usize] = 1 << 24;
    table[b't' as usize] = 1 << 24;
    table
};

/// The anchors of an ASCII `window` that provably gives no chain in `chains_with_anchors` and no
/// dense walk of `table` or `low`; `None` when not proven.
pub(crate) fn ascii_empty(
    table: &QueryTable,
    low: Option<&QueryTable>,
    window: &[u8],
    dense_bytes: usize,
    max_examined: u64,
) -> Option<usize> {
    if table.circular()
        || table.is_periodic()
        || u32::try_from(window.len()).is_err()
        || (low.is_some() && window.len() > dense_bytes)
        || !empty_fits(table, max_examined, 0)
    {
        return None;
    }
    let a = usize::from(table.anchors().a);
    let stride = usize::from(table.anchors().stride);
    let mask = (1u64 << (2 * a)) - 1;
    let mut count = 0usize;
    let first_bad = crate::seeds::find_non_acgt(window);
    if first_bad == window.len() {
        ascii_main_run(
            table,
            window,
            0,
            window.len(),
            a,
            stride,
            mask,
            max_examined,
            &mut count,
        )?;
        return low
            .is_none_or(|low| ascii_low_run(low, window))
            .then_some(count);
    }
    let mut run_start = 0usize;
    let mut run_end = first_bad;
    loop {
        if run_end - run_start >= a {
            ascii_main_run(
                table,
                window,
                run_start,
                run_end,
                a,
                stride,
                mask,
                max_examined,
                &mut count,
            )?;
        }
        if let Some(low) = low
            && !ascii_low_run(low, &window[run_start..run_end])
        {
            return None;
        }
        run_start = run_end + 1;
        if run_start >= window.len() {
            break;
        }
        run_end = run_start + crate::seeds::find_non_acgt(&window[run_start..]);
    }
    Some(count)
}

#[allow(clippy::too_many_arguments)]
fn ascii_main_run(
    table: &QueryTable,
    window: &[u8],
    run_start: usize,
    run_end: usize,
    a: usize,
    stride: usize,
    mask: u64,
    max_examined: u64,
    count: &mut usize,
) -> Option<()> {
    if run_end - run_start < a {
        return Some(());
    }
    let first = (run_start + stride - 1) & !(stride - 1);
    let last = run_end - a;
    if first > last {
        return Some(());
    }
    let mut kmer = 0u64;
    for &base in &window[first..first + a] {
        kmer = (kmer << 2) | clean_base_code(base);
    }
    let more = table.multiplicity(kmer);
    if more > 0 {
        *count = count.saturating_add(more);
        if !empty_fits(table, max_examined, *count) {
            return None;
        }
    }
    let mut pos = first;
    if stride == 4 {
        let tail = &window[first + a..last + a];
        let (quads, rem) = tail.as_chunks::<16>();
        for quad in quads {
            let w0 = u64::from_le_bytes(quad[0..8].try_into().unwrap());
            let w1 = u64::from_le_bytes(quad[8..16].try_into().unwrap());
            let s0 = (w0 >> 1) & 0x0303_0303_0303_0303;
            let c0 = s0 ^ ((s0 >> 1) & 0x0101_0101_0101_0101);
            let p0 = c0.wrapping_mul(0x4010_0401);
            let s1 = (w1 >> 1) & 0x0303_0303_0303_0303;
            let c1 = s1 ^ ((s1 >> 1) & 0x0101_0101_0101_0101);
            let p1 = c1.wrapping_mul(0x4010_0401);
            let k0 = ((kmer << 8) | ((p0 >> 24) & 255)) & mask;
            let k1 = ((k0 << 8) | (p0 >> 56)) & mask;
            let k2 = ((k1 << 8) | ((p1 >> 24) & 255)) & mask;
            let k3 = ((k2 << 8) | (p1 >> 56)) & mask;
            kmer = k3;
            if table.filter_may_hold(k0)
                | table.filter_may_hold(k1)
                | table.filter_may_hold(k2)
                | table.filter_may_hold(k3)
            {
                for word in [k0, k1, k2, k3] {
                    let more = table.multiplicity(word);
                    if more > 0 {
                        *count = count.saturating_add(more);
                        if !empty_fits(table, max_examined, *count) {
                            return None;
                        }
                    }
                }
            }
        }
        for &chunk in rem.as_chunks::<4>().0 {
            let shifted = (u32::from_le_bytes(chunk) >> 1) & 0x0303_0303;
            let codes = shifted ^ ((shifted >> 1) & 0x0101_0101);
            let packed = u64::from(codes.wrapping_mul(0x4010_0401) >> 24);
            kmer = ((kmer << 8) | packed) & mask;
            let more = table.multiplicity(kmer);
            if more > 0 {
                *count = count.saturating_add(more);
                if !empty_fits(table, max_examined, *count) {
                    return None;
                }
            }
        }
    } else if stride < a {
        while pos + stride <= last {
            for &base in &window[pos + a..pos + a + stride] {
                kmer = (kmer << 2) | clean_base_code(base);
            }
            kmer &= mask;
            pos += stride;
            let more = table.multiplicity(kmer);
            if more > 0 {
                *count = count.saturating_add(more);
                if !empty_fits(table, max_examined, *count) {
                    return None;
                }
            }
        }
    } else {
        pos += stride;
        while pos <= last {
            kmer = 0;
            for &base in &window[pos..pos + a] {
                kmer = (kmer << 2) | clean_base_code(base);
            }
            let more = table.multiplicity(kmer);
            if more > 0 {
                *count = count.saturating_add(more);
                if !empty_fits(table, max_examined, *count) {
                    return None;
                }
            }
            pos += stride;
        }
    }
    Some(())
}

/// Whether no valid k-mer of clean ASCII `run` can start a dense walk in `low`.
fn ascii_low_run(low: &QueryTable, run: &[u8]) -> bool {
    let a = usize::from(low.anchors().a);
    if run.len() < a {
        return true;
    }
    let mask = (1u64 << (2 * a)) - 1;
    let Some(limit) = low.below.as_ref() else {
        let mut kmer = 0u64;
        for &base in &run[..a] {
            kmer = (kmer << 2) | clean_base_code(base);
        }
        if low.has_kmer(kmer) {
            return false;
        }
        for &base in &run[a..] {
            kmer = ((kmer << 2) | clean_base_code(base)) & mask;
            if low.has_kmer(kmer) {
                return false;
            }
        }
        return true;
    };
    let mut counts = 0u32;
    for &base in &run[..a] {
        counts = counts.wrapping_add(BASE_LANE[usize::from(base)]);
    }
    let mut kmer = 0u64;
    let mut next_roll = usize::MAX;
    let mut check_at = |at: usize| -> bool {
        if at == next_roll {
            kmer = ((kmer << 2) | clean_base_code(run[at + a - 1])) & mask;
        } else {
            kmer = 0;
            for &base in &run[at..at + a] {
                kmer = (kmer << 2) | clean_base_code(base);
            }
        }
        next_roll = at + 1;
        low.has_kmer(kmer)
    };
    if limit.below_limit(counts) && check_at(0) {
        return false;
    }
    let bias = limit.bias();
    let steps = run.len() - a;
    let mut pos = 0usize;
    while pos + 4 <= steps {
        let c0 = counts
            .wrapping_add(BASE_LANE[usize::from(run[pos + a])])
            .wrapping_sub(BASE_LANE[usize::from(run[pos])]);
        let c1 = c0
            .wrapping_add(BASE_LANE[usize::from(run[pos + a + 1])])
            .wrapping_sub(BASE_LANE[usize::from(run[pos + 1])]);
        let c2 = c1
            .wrapping_add(BASE_LANE[usize::from(run[pos + a + 2])])
            .wrapping_sub(BASE_LANE[usize::from(run[pos + 2])]);
        let c3 = c2
            .wrapping_add(BASE_LANE[usize::from(run[pos + a + 3])])
            .wrapping_sub(BASE_LANE[usize::from(run[pos + 3])]);
        counts = c3;
        if (c0.wrapping_add(bias)
            | c1.wrapping_add(bias)
            | c2.wrapping_add(bias)
            | c3.wrapping_add(bias))
            & 0x8080_8080
            != 0
        {
            for (off, c) in [(1, c0), (2, c1), (3, c2), (4, c3)] {
                if limit.below_limit(c) && check_at(pos + off) {
                    return false;
                }
            }
        }
        pos += 4;
    }
    while pos < steps {
        counts = counts
            .wrapping_add(BASE_LANE[usize::from(run[pos + a])])
            .wrapping_sub(BASE_LANE[usize::from(run[pos])]);
        pos += 1;
        if limit.below_limit(counts) && check_at(pos) {
            return false;
        }
    }
    true
}

/// Forward window positions `start..end` covered by the anchors of a chain.
pub fn forward_extent(chain: &Chain, window: u64, a: u64) -> (u64, u64) {
    let first = u64::from(chain.anchors[0].contig);
    let last = u64::from(chain.anchors[chain.anchors.len() - 1].contig) + a;
    if chain.strand.is_reverse() {
        (window - last, window - first)
    } else {
        (first, last)
    }
}

/// Splits a chain where its anchors drift more than `max_drift` off the first diagonal; parts of
/// fewer than `min_anchors` anchors are dropped.
pub fn split_by_drift(chain: &Chain, max_drift: u32, min_anchors: u32) -> Vec<Chain> {
    let mut parts: Vec<Chain> = Vec::new();
    let mut start = 0;
    for index in 0..=chain.anchors.len() {
        let drift = |index: usize| {
            let contig =
                i64::from(chain.anchors[index].contig) - i64::from(chain.anchors[start].contig);
            let query = i64::from(chain.offsets[index]) - i64::from(chain.offsets[start]);
            (contig - query).unsigned_abs()
        };
        if index < chain.anchors.len() && drift(index) <= u64::from(max_drift) {
            continue;
        }
        if index - start >= min_anchors as usize {
            let base = chain.offsets[start];
            parts.push(Chain {
                strand: chain.strand,
                anchors: chain.anchors[start..index].to_vec(),
                offsets: chain.offsets[start..index]
                    .iter()
                    .map(|offset| offset - base)
                    .collect(),
                score: chain.score,
            });
        }
        start = index;
    }
    parts
}

/// The anchors a window may give within `CHAINING_BYTES` and the query occurrence count above
/// which k-mers give none (`None`: all fit). When all anchors would not fit, only k-mers with the
/// fewest occurrences give anchors, those that fit half of the budget.
fn anchor_budget(table: &QueryTable, window: &[u8]) -> AnchorBudget {
    let price = |count: usize| anchor_bytes(count, table);
    // The most anchors a window can give, before its k-mers are looked up.
    let stride = usize::from(table.anchors().stride);
    let bound = (window.len() / stride + 1).saturating_mul(table.max_occurrences());
    if price(bound) <= CHAINING_BYTES {
        // Even a window of the most frequent k-mers fits, so the lookups need not be counted.
        return AnchorBudget {
            expected: bound,
            above: None,
        };
    }
    let count = count_anchors(table, window);
    if price(count) <= CHAINING_BYTES {
        return AnchorBudget {
            expected: count,
            above: None,
        };
    }
    let (mut sparse, mut threshold) = (0usize, 0usize);
    for (occurrences, count) in occurrence_counts(table, window) {
        let next = sparse.saturating_add(occurrences.saturating_mul(count));
        if price(next) > CHAINING_BYTES / 2 {
            break;
        }
        (sparse, threshold) = (next, occurrences);
    }
    AnchorBudget {
        expected: sparse,
        above: Some(threshold),
    }
}

/// The anchors a window gives at most, and the query occurrence count above which its k-mers
/// give none (`None`: all fit).
struct AnchorBudget {
    expected: usize,
    above: Option<usize>,
}

/// Bytes of `count` anchors and of the chaining arrays, traceback and chain headers that can
/// coexist with them.
pub(crate) fn anchor_bytes_for(count: usize, min_anchors: u32) -> usize {
    use std::mem::size_of;
    count
        .saturating_mul(
            2 * size_of::<Anchor>()
                + 2 * size_of::<i64>()
                + 4 * size_of::<usize>()
                + size_of::<bool>()
                + size_of::<u32>(),
        )
        .saturating_add(
            (2 * count / (min_anchors.max(1) as usize) + 4).saturating_mul(size_of::<Chain>()),
        )
}

fn anchor_bytes(count: usize, table: &QueryTable) -> usize {
    anchor_bytes_for(count, table.chains().min_anchors)
}

/// The chains of a linear periodic query in a window that is a copy of its repeat: one chain on
/// every diagonal of an exact copy, without storing the dense anchors, within `budget` bytes.
fn periodic_chains(
    table: &QueryTable,
    window: &[u8],
    budget: usize,
) -> Result<Option<Vec<Chain>>, AlignmentError> {
    if table.circular() {
        return Ok(None);
    }
    let Some(periodic) = table.periodic_pair(window) else {
        return Ok(None);
    };
    let (period, phases) = (periodic.period, periodic.phases);
    let a = u64::from(table.anchors().a);
    let anchors = table.chains().min_anchors as usize;
    let minimum = table.chains().min_length(table.anchors().a);
    // No diagonal of a shorter query or window has room for the anchors of a chain.
    if u64::from(table.query_length()) < minimum || (window.len() as u64) < minimum {
        return Ok(None);
    }
    let low = minimum as i64 - i64::from(table.query_length());
    let high = window.len() as i64 - minimum as i64;
    let mut total = 0usize;
    for phase in &phases {
        let first = low + (phase.diagonal - low).rem_euclid(period as i64);
        if first <= high {
            total = total.saturating_add(((high - first) / period as i64 + 1) as usize);
        }
    }
    let bytes = total.saturating_mul(
        2 * std::mem::size_of::<Chain>()
            + anchors.saturating_mul(std::mem::size_of::<Anchor>() + std::mem::size_of::<u32>()),
    );
    if bytes > budget {
        let needed = Some(bytes as u64);
        return Err(AlignmentError::ChainingBudget(
            Budgeted::PeriodicChains,
            needed,
        ));
    }
    let mut chains = Vec::with_capacity(total);
    for phase in phases {
        let mut diagonal = low + (phase.diagonal - low).rem_euclid(period as i64);
        while diagonal <= high {
            let (query_start, contig_start) = ((-diagonal).max(0) as u64, diagonal.max(0) as u64);
            let length = (u64::from(table.query_length()) - query_start)
                .min(window.len() as u64 - contig_start);
            let mut positions = Vec::with_capacity(anchors);
            let mut offsets = Vec::with_capacity(anchors);
            for at in 0..anchors {
                let step = (length - a) * at as u64 / anchors.saturating_sub(1).max(1) as u64;
                positions.push(Anchor {
                    strand: phase.strand,
                    contig: (contig_start + step) as u32,
                    query: (query_start + step) as u32,
                });
                offsets.push(step as u32);
            }
            chains.push(Chain {
                strand: phase.strand,
                anchors: positions,
                offsets,
                score: length as i64,
            });
            diagonal += period as i64;
        }
    }
    chains.sort_unstable_by_key(|chain| std::cmp::Reverse(chain.score));
    Ok(Some(chains))
}

/// Chains a caller-provided single-strand slice of anchors sorted by `(contig, query)` using the
/// exact same scoring and traceback rules as `window_chains`, returning chains best-score first.
pub(crate) fn chain_anchor_slice(
    table: &QueryTable,
    anchors: &[Anchor],
    max_examined: u64,
) -> Result<Vec<Chain>, AlignmentError> {
    let mut out = Vec::new();
    let never = || false;
    let mut examined = Examined::new(max_examined, &never);
    examined.window_anchors = anchors.len();
    chain_anchors(table, anchors, &mut out, &mut examined)?;
    Ok(out)
}

/// Chains the anchors of one strand (sorted by contig, then query position), best score first.
/// Every anchor joins at most one chain. A chain of a circular query may cross the origin but
/// never covers more than the query length.
pub(super) fn chain_anchors(
    table: &QueryTable,
    anchors: &[Anchor],
    out: &mut Vec<Chain>,
    examined: &mut Examined<'_>,
) -> Result<(), AlignmentError> {
    let Some(score) = diagonal_score(table, anchors) else {
        return chain_general(table, anchors, out, examined);
    };
    // The DP counts the first predecessor beyond the gap too, unless LOOKBACK stops it.
    // All predecessors share one index bucket and the nearest is always within the gap.
    let mut first = 0;
    for (i, anchor) in anchors.iter().enumerate() {
        while anchor.contig - anchors[first].contig > table.chains().max_gap {
            first += 1;
        }
        let scanned = (i - first.saturating_sub(1)).min(LOOKBACK);
        examined.add(scanned as u64)?;
    }
    let (fewest, lowest) = chain_limits(table);
    if anchors.len() >= fewest && score >= lowest {
        let origin = anchors[0].query;
        out.push(Chain {
            strand: anchors[0].strand,
            anchors: anchors.to_vec(),
            offsets: anchors.iter().map(|anchor| anchor.query - origin).collect(),
            score,
        });
    }
    Ok(())
}

fn diagonal_score(table: &QueryTable, anchors: &[Anchor]) -> Option<i64> {
    let start = anchors.first()?;
    let a = u32::from(table.anchors().a);
    let span = anchors.last()?.query.checked_sub(start.query)?;
    if span.checked_add(a)? > table.query_length() {
        return None;
    }
    // On a strict diagonal, adding each capped step scores at least as much as skipping
    // steps. The nearest predecessor wins ties because the DP visits it first.
    let mut score = i64::from(a);
    for [prev, next] in anchors.array_windows() {
        let step = next.contig.checked_sub(prev.contig)?;
        if step == 0
            || step > table.chains().max_gap
            || next.query.checked_sub(prev.query) != Some(step)
            || next.strand != start.strand
        {
            return None;
        }
        score += i64::from(step.min(a));
    }
    Some(score)
}

fn chain_limits(table: &QueryTable) -> (usize, i64) {
    let config = table.chains();
    // Lookups every `stride` positions can miss up to stride - 1 bases at each end of an exact
    // stretch, so a stretch of `min_score` bases may score 2 (stride - 1) less.
    let mut lowest = config.min_score - 2 * (i64::from(table.anchors().stride) - 1);
    // A chain of a short query may be one anchor, which scores a.
    let fewest = table.fewest_anchors();
    if fewest < config.min_anchors {
        lowest = lowest.min(i64::from(table.anchors().a));
    }
    (fewest as usize, lowest)
}

fn chain_general(
    table: &QueryTable,
    anchors: &[Anchor],
    out: &mut Vec<Chain>,
    examined: &mut Examined<'_>,
) -> Result<(), AlignmentError> {
    let (fewest, lowest) = chain_limits(table);
    let links = chain_links(table, anchors, examined)?;
    let mut order: Vec<usize> = (0..anchors.len()).collect();
    order.sort_unstable_by_key(|&index| (std::cmp::Reverse(links[index].score), index));
    let mut used = vec![false; anchors.len()];
    for end in order {
        if used[end] || i64::from(links[end].score) < lowest {
            continue;
        }
        let (mut path, mut base, mut at) = (Vec::new(), 0, end);
        loop {
            if used[at] {
                base = i64::from(links[at].score);
                break;
            }
            used[at] = true;
            path.push(at);
            if links[at].previous == usize::MAX {
                break;
            }
            at = links[at].previous;
        }
        if path.len() < fewest || i64::from(links[end].score) - base < lowest {
            continue;
        }
        path.reverse();
        let origin = links[path[0]].span;
        out.push(Chain {
            strand: anchors[end].strand,
            anchors: path.iter().map(|&index| anchors[index]).collect(),
            offsets: path
                .iter()
                .map(|&index| links[index].span - origin)
                .collect(),
            score: i64::from(links[end].score) - base,
        });
    }
    Ok(())
}

/// Predecessors with a valid link that one anchor considers at most.
const LOOKBACK: usize = 64;

/// Minimum anchors on one strand before triggering the diagonal index early.
const INDEX_MIN_ANCHORS: usize = 256;
/// Predecessors examined per anchor before building the diagonal index.
const INDEX_FACTOR: usize = 8;

/// Largest and smallest diagonal bucket widths (powers of two) of the diagonal index.
const MAX_DIAGONALS: i64 = 1 << 10;
const MIN_DIAGONALS: i64 = 1 << 6;

/// The anchors of one strand grouped by diagonal (contig less query position), each group in
/// anchor order, with a monotonically advancing cursor per group.
struct DiagonalIndex {
    lowest: i64,
    bucket_shift: u32,
    starts: Vec<u32>,
    cursors: Vec<u32>,
    order: Vec<u32>,
}

impl DiagonalIndex {
    /// The index of `anchors`, whose window gives `window_anchors` anchors, for links that drift
    /// at most `drift`. Picks the tightest power-of-two bucket width in `[MIN_DIAGONALS, MAX_DIAGONALS]`
    /// that keeps lookups within `NEAR_GROUPS` and memory within `CHAINING_BYTES`.
    fn new(
        table: &QueryTable,
        anchors: &[Anchor],
        window_anchors: usize,
        drift: i64,
    ) -> Option<Self> {
        let centres = if table.circular() { 2 } else { 1 };
        let mut bucket = MIN_DIAGONALS;
        while bucket < MAX_DIAGONALS && centres * ((2 * drift) / bucket + 2) > NEAR_GROUPS as i64 {
            bucket <<= 1;
        }
        if centres * ((2 * drift) / bucket + 2) > NEAR_GROUPS as i64 {
            return None;
        }
        let diagonal = |anchor: &Anchor| i64::from(anchor.contig) - i64::from(anchor.query);
        let lowest = anchors.iter().map(diagonal).min().unwrap_or(0);
        let highest = anchors.iter().map(diagonal).max().unwrap_or(0);
        let priced = anchor_bytes(window_anchors.max(anchors.len()), table);
        let groups = loop {
            let g = ((highest - lowest) / bucket) as usize + 1;
            let bytes = (anchors.len() + 2 * g + 2) * std::mem::size_of::<u32>();
            if priced.saturating_add(bytes) <= CHAINING_BYTES {
                break g;
            }
            if bucket >= MAX_DIAGONALS {
                return None;
            }
            bucket <<= 1;
        };
        let bucket_shift = bucket.trailing_zeros();
        let group = |anchor: &Anchor| ((diagonal(anchor) - lowest) >> bucket_shift) as usize;
        // Counts at `group + 2`, summed: `starts[group + 1]` is where the group starts, and it
        // moves to the group's end as its anchors are placed.
        let mut starts = vec![0u32; groups + 2];
        for anchor in anchors {
            starts[group(anchor) + 2] += 1;
        }
        for at in 1..starts.len() {
            starts[at] += starts[at - 1];
        }
        let mut order = vec![0u32; anchors.len()];
        for (index, anchor) in anchors.iter().enumerate() {
            let at = &mut starts[group(anchor) + 1];
            order[*at as usize] = index as u32;
            *at += 1;
        }
        starts.pop();
        let cursors = starts[..groups].to_vec();
        Some(Self {
            lowest,
            bucket_shift,
            starts,
            cursors,
            order,
        })
    }

    /// The anchors before index `end` whose diagonal is within `drift` of the diagonal of
    /// `anchor` or, on a circular query, of that diagonal less the query length, from the last
    /// to the first. Groups whose highest remaining anchor already lies past `max_gap` are
    /// skipped immediately, preserving exact predecessor order for every anchor within `max_gap`.
    fn near(
        &mut self,
        table: &QueryTable,
        anchors: &[Anchor],
        anchor: &Anchor,
        end: usize,
        drift: i64,
        max_gap: i64,
    ) -> Near<'_> {
        let diagonal = i64::from(anchor.contig) - i64::from(anchor.query);
        let length = i64::from(table.query_length());
        let last = self.starts.len() as i64 - 2;
        let shift = self.bucket_shift;
        let min_contig = i64::from(anchor.contig) - max_gap;
        let mut near = Near {
            heads: [&[]; NEAR_GROUPS],
            ranges: [(0, 0); NEAR_GROUPS],
            count: 0,
        };
        let mut previous = -1;
        let centres = [diagonal - length, diagonal];
        for &centre in &centres[usize::from(!table.circular())..] {
            let first = ((centre - drift - self.lowest) >> shift).max(previous + 1);
            let high = ((centre + drift - self.lowest) >> shift).min(last);
            for group in first.max(0)..=high {
                let group = group as usize;
                let group_start = self.starts[group] as usize;
                let group_end = self.starts[group + 1] as usize;
                let mut cut = self.cursors[group] as usize;
                if cut < group_end && (self.order[cut] as usize) < end {
                    if group_end - cut > 64 && (self.order[cut + 64] as usize) < end {
                        cut += self.order[cut..group_end]
                            .partition_point(|&index| (index as usize) < end);
                    } else {
                        while cut < group_end && (self.order[cut] as usize) < end {
                            cut += 1;
                        }
                    }
                    self.cursors[group] = cut as u32;
                }
                if cut > group_start {
                    let highest_idx = self.order[cut - 1] as usize;
                    if i64::from(anchors[highest_idx].contig) >= min_contig {
                        near.heads[near.count] = &self.order[group_start..cut];
                        near.ranges[near.count] = (group_start, cut);
                        near.count += 1;
                    }
                }
                previous = group as i64;
            }
        }
        near
    }
}

/// Whether a strand of `anchors` anchors that examined `total` predecessors so far looks up
/// the next ones by diagonal.
fn index_from(total: u64, anchors: usize) -> bool {
    anchors >= INDEX_MIN_ANCHORS && total > (INDEX_FACTOR * anchors) as u64
}

/// Groups of the diagonal index that one lookup reads at most.
const NEAR_GROUPS: usize = 8;

/// Non-empty anchor index slices from up to `NEAR_GROUPS` groups of the diagonal index,
/// yielded highest index first.
struct Near<'a> {
    heads: [&'a [u32]; NEAR_GROUPS],
    ranges: [(usize, usize); NEAR_GROUPS],
    count: usize,
}

impl<'a> Near<'a> {
    /// The indices of its one group (empty without groups), or `None` when it merges several.
    fn single(&self) -> Option<&'a [u32]> {
        match self.count {
            0 => Some(&[]),
            1 => Some(self.heads[0]),
            _ => None,
        }
    }

    /// The `(start, end)` range in `DiagonalIndex::order` when at most one group is active.
    fn single_range(&self) -> Option<(usize, usize)> {
        match self.count {
            0 => Some((0, 0)),
            1 => Some(self.ranges[0]),
            _ => None,
        }
    }
}

impl Iterator for Near<'_> {
    type Item = usize;

    #[inline(always)]
    fn next(&mut self) -> Option<usize> {
        match self.count {
            0 => None,
            1 => {
                let head = self.heads[0];
                let last = head.len() - 1;
                let index = head[last] as usize;
                if last == 0 {
                    self.count = 0;
                } else {
                    self.heads[0] = &head[..last];
                }
                Some(index)
            }
            n => {
                let mut best = 0;
                let mut best_index = self.heads[0][self.heads[0].len() - 1];
                for at in 1..n {
                    let idx = self.heads[at][self.heads[at].len() - 1];
                    if idx > best_index {
                        best = at;
                        best_index = idx;
                    }
                }
                let last = self.heads[best].len() - 1;
                if last == 0 {
                    self.count = n - 1;
                    self.heads[best] = self.heads[self.count];
                } else {
                    self.heads[best] = &self.heads[best][..last];
                }
                Some(best_index as usize)
            }
        }
    }
}

/// Predecessors that the chaining of one window may examine by default, valid or not: seconds
/// of work. A window past it fails with `ChainingBudget` rather than chaining fewer anchors.
pub const MAX_EXAMINED: u64 = 1 << 32;

/// Predecessors examined between two questions whether to stop.
const STOP_CHECK: u64 = 1 << 20;

/// The predecessors examined so far in one window, their limit and the stop question.
pub(super) struct Examined<'a> {
    count: u64,
    limit: u64,
    stopped: &'a dyn Fn() -> bool,
    /// The anchors of the window, priced by `anchor_bytes` (0: those of one strand).
    window_anchors: usize,
}

impl<'a> Examined<'a> {
    pub(super) fn new(limit: u64, stopped: &'a dyn Fn() -> bool) -> Self {
        Self {
            count: 0,
            limit,
            stopped,
            window_anchors: 0,
        }
    }

    /// Adds `more` examined predecessors; fails past the limit or when asked to stop.
    fn add(&mut self, more: u64) -> Result<(), AlignmentError> {
        let before = self.count;
        self.count = self.count.saturating_add(more);
        if self.count > self.limit {
            return Err(AlignmentError::ChainingBudget(Budgeted::ChainingWork, None));
        }
        if before / STOP_CHECK != self.count / STOP_CHECK && (self.stopped)() {
            return Err(AlignmentError::Stopped);
        }
        Ok(())
    }
}

/// A link may leave the diagonal by this many bases plus one part in `DRIFT_SHARE` of its length.
const DRIFT_BASES: i64 = 50;
const DRIFT_SHARE: i64 = 5;

/// A link that leaves the diagonal costs one per this many drifted bases, plus one, plus half
/// the bits of the drift.
const DRIFT_COST: i64 = 10;

/// The best chain that ends in an anchor: its score, the anchor before (`usize::MAX` for none)
/// and the query span from the chain start.
#[derive(Clone, Copy)]
struct Link {
    previous: usize,
    // Each gain is at most the query step. Both span and score fit the query length.
    score: u32,
    span: u32,
}

/// Compact 16-byte hot fields read on every predecessor check during chaining.
#[derive(Clone, Copy)]
struct HotLink {
    contig: u32,
    query: u32,
    score: u32,
    span: u32,
}

/// The best link of every anchor.
fn chain_links(
    table: &QueryTable,
    anchors: &[Anchor],
    examined: &mut Examined<'_>,
) -> Result<Vec<Link>, AlignmentError> {
    if table.circular() {
        chain_links_mode::<true>(table, anchors, examined)
    } else {
        chain_links_mode::<false>(table, anchors, examined)
    }
}

/// Contiguous SoA arrays aligned to `DiagonalIndex::order` for 8-wide AVX2 predecessor scans.
#[cfg(target_arch = "x86_64")]
struct GroupSoa {
    contigs: Vec<i32>,
    queries: Vec<i32>,
    scores: Vec<i32>,
    slots: Vec<u32>,
}

#[cfg(target_arch = "x86_64")]
impl GroupSoa {
    fn new(order: &[u32], anchors: &[Anchor], hot: &[HotLink]) -> Self {
        let len = anchors.len();
        let mut contigs = vec![0i32; len];
        let mut queries = vec![0i32; len];
        let mut scores = vec![0i32; len];
        let mut slots = vec![0u32; len];
        for (slot, &aid) in order.iter().enumerate() {
            let i = aid as usize;
            contigs[slot] = anchors[i].contig as i32;
            queries[slot] = anchors[i].query as i32;
            if i < hot.len() {
                scores[slot] = hot[i].score as i32;
            }
            slots[i] = slot as u32;
        }
        Self {
            contigs,
            queries,
            scores,
            slots,
        }
    }
}

/// 8-wide AVX2 backward predecessor scan for non-circular chains, exact on score, ties, and count.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[allow(clippy::too_many_arguments)]
unsafe fn scan_chain_avx2(
    contigs: &[i32],
    queries: &[i32],
    scores: &[i32],
    order: Option<&[u32]>,
    (lo, hi): (usize, usize),
    (contig, query, a, max_gap): (i32, i32, i32, i32),
) -> (i64, usize, u64) {
    use std::arch::x86_64::*;

    let (mut best, mut from) = (a, usize::MAX);
    let (mut eligible, mut scanned) = (0usize, 0u64);
    let mut pos = hi;

    let v_contig = _mm256_set1_epi32(contig);
    let v_query = _mm256_set1_epi32(query);
    let v_max_p1 = _mm256_set1_epi32(max_gap + 1);
    let v_zero = _mm256_setzero_si256();
    let v_a = _mm256_set1_epi32(a);
    let v_251 = _mm256_set1_epi32((DRIFT_BASES * DRIFT_SHARE + 1) as i32);
    let mut v_best = _mm256_set1_epi32(best);
    let c_ptr = contigs.as_ptr();
    let q_ptr = queries.as_ptr();
    let s_ptr = scores.as_ptr();

    while pos >= lo + 8 {
        let base = pos - 8;
        // SAFETY: `lo <= base` and `base + 8 <= hi <= contigs.len() == queries.len() == scores.len()`.
        let (vc, vq) = unsafe {
            (
                _mm256_loadu_si256(c_ptr.add(base).cast()),
                _mm256_loadu_si256(q_ptr.add(base).cast()),
            )
        };
        let cs = _mm256_sub_epi32(v_contig, vc);
        let in_gap = _mm256_cmpgt_epi32(v_max_p1, cs);
        let gap_mask = _mm256_movemask_ps(_mm256_castsi256_ps(in_gap)) as u32;
        if gap_mask != 0xFF {
            break;
        }
        let qs = _mm256_sub_epi32(v_query, vq);
        let q_ok = _mm256_and_si256(
            _mm256_cmpgt_epi32(qs, v_zero),
            _mm256_cmpgt_epi32(v_max_p1, qs),
        );
        let step = _mm256_min_epi32(cs, qs);
        let drift = _mm256_abs_epi32(_mm256_sub_epi32(cs, qs));
        let five_d = _mm256_add_epi32(_mm256_slli_epi32::<2>(drift), drift);
        let drift_ok = _mm256_cmpgt_epi32(_mm256_add_epi32(v_251, step), five_d);
        let elig_v = _mm256_and_si256(q_ok, drift_ok);
        let elig_mask = _mm256_movemask_ps(_mm256_castsi256_ps(elig_v)) as u32;
        let elig_cnt = elig_mask.count_ones() as usize;
        if eligible + elig_cnt >= LOOKBACK {
            break;
        }
        scanned += 8;
        eligible += elig_cnt;
        // SAFETY: same bounds as `vc` and `vq`.
        let vs = unsafe { _mm256_loadu_si256(s_ptr.add(base).cast()) };
        let gain = _mm256_add_epi32(vs, _mm256_min_epi32(step, v_a));
        let beat_v = _mm256_and_si256(elig_v, _mm256_cmpgt_epi32(gain, v_best));
        let mut beat_mask = _mm256_movemask_ps(_mm256_castsi256_ps(beat_v)) as u32;
        while beat_mask != 0 {
            let lane = (31 - beat_mask.leading_zeros()) as usize;
            beat_mask &= !(1u32 << lane);
            let at = base + lane;
            let l_cs = contig - contigs[at];
            let l_qs = query - queries[at];
            let l_step = l_cs.min(l_qs);
            let l_drift = (l_cs - l_qs).abs();
            let l_gain = scores[at] + l_step.min(a);
            if l_gain > best {
                let cost = if l_drift == 0 {
                    0
                } else {
                    l_drift / (DRIFT_COST as i32)
                        + 1
                        + (32 - (l_drift as u32).leading_zeros() as i32) / 2
                };
                if l_gain - cost > best {
                    best = l_gain - cost;
                    from = match order {
                        Some(ord) => ord[at] as usize,
                        None => at,
                    };
                    v_best = _mm256_set1_epi32(best);
                }
            }
        }
        pos = base;
    }

    while pos > lo {
        pos -= 1;
        scanned += 1;
        let l_cs = contig - contigs[pos];
        if l_cs > max_gap {
            break;
        }
        let l_qs = query - queries[pos];
        if l_qs <= 0 || l_qs > max_gap {
            continue;
        }
        let l_step = l_cs.min(l_qs);
        let l_drift = (l_cs - l_qs).abs();
        if l_drift * (DRIFT_SHARE as i32) > (DRIFT_BASES * DRIFT_SHARE) as i32 + l_step {
            continue;
        }
        eligible += 1;
        let l_gain = scores[pos] + l_step.min(a);
        if l_gain > best {
            let cost = if l_drift == 0 {
                0
            } else {
                l_drift / (DRIFT_COST as i32)
                    + 1
                    + (32 - (l_drift as u32).leading_zeros() as i32) / 2
            };
            if l_gain - cost > best {
                best = l_gain - cost;
                from = match order {
                    Some(ord) => ord[pos] as usize,
                    None => pos,
                };
            }
        }
        if eligible >= LOOKBACK {
            break;
        }
    }
    (i64::from(best), from, scanned)
}

fn chain_links_mode<const CIRCULAR: bool>(
    table: &QueryTable,
    anchors: &[Anchor],
    examined: &mut Examined<'_>,
) -> Result<Vec<Link>, AlignmentError> {
    let a = i64::from(table.anchors().a);
    let max_gap = i64::from(table.chains().max_gap);
    let length = i64::from(table.query_length());
    // A link drifts at most this far from the diagonal, as its query step is at most the gap.
    let band = DRIFT_BASES + max_gap / DRIFT_SHARE;
    let max_span = length - a;
    #[cfg(target_arch = "x86_64")]
    let use_avx2 = !CIRCULAR
        && is_x86_feature_detected!("avx2")
        && max_gap <= 100_000_000
        && a <= 100_000
        && length <= i64::from(i32::MAX) - 64
        && anchors.last().is_some_and(|x| x.contig <= i32::MAX as u32)
        && anchors.iter().all(|x| i64::from(x.query) <= max_span);
    let (mut index, mut tried, mut total) = (None, false, 0u64);
    let mut hot: Vec<HotLink> = Vec::with_capacity(anchors.len());
    let mut prevs: Vec<usize> = Vec::with_capacity(anchors.len());
    #[cfg(target_arch = "x86_64")]
    let (mut s_contigs, mut s_queries, mut s_scores, mut soa): (
        Vec<i32>,
        Vec<i32>,
        Vec<i32>,
        Option<GroupSoa>,
    ) = if use_avx2 {
        (
            Vec::with_capacity(anchors.len()),
            Vec::with_capacity(anchors.len()),
            Vec::with_capacity(anchors.len()),
            None,
        )
    } else {
        (Vec::new(), Vec::new(), Vec::new(), None)
    };
    let mut end = 0usize;
    for (current, anchor) in anchors.iter().enumerate() {
        let (mut best, mut from, mut best_span) = (a, usize::MAX, 0);
        if current > 0 && anchors[current - 1].contig < anchor.contig {
            end = current;
        }
        debug_assert_eq!(
            end,
            anchors[..current].partition_point(|earlier| earlier.contig < anchor.contig)
        );
        let (mut eligible, mut scanned) = (0, 0u64);
        // Once examined predecessors exceed the trigger threshold, switch to diagonal-indexed
        // lookup in the exact same decreasing anchor-index order.
        if !tried && index_from(total, anchors.len()) {
            tried = true;
            index = DiagonalIndex::new(table, anchors, examined.window_anchors, band);
            #[cfg(target_arch = "x86_64")]
            if use_avx2
                && let Some(ref idx) = index
                && anchors.len().saturating_mul(16) <= CHAINING_BYTES / 4
            {
                soa = Some(GroupSoa::new(&idx.order, anchors, &hot));
            }
        }
        let contig = i64::from(anchor.contig);
        let query = i64::from(anchor.query);
        let hot_slice = hot.as_slice();
        let mut consider = |earlier: usize| {
            scanned += 1;
            let prior = hot_slice[earlier];
            let contig_step = contig - i64::from(prior.contig);
            if contig_step > max_gap {
                return false;
            }
            let mut query_step = query - i64::from(prior.query);
            if CIRCULAR && query_step <= 0 {
                query_step += length;
            }
            let span = i64::from(prior.span) + query_step;
            if !(1..=max_gap).contains(&query_step) || span > max_span {
                return true;
            }
            let step = contig_step.min(query_step);
            let drift = (contig_step - query_step).abs();
            if drift * DRIFT_SHARE > DRIFT_BASES * DRIFT_SHARE + step {
                return true;
            }
            eligible += 1;
            let gain = i64::from(prior.score) + step.min(a);
            if gain > best {
                let cost = if drift == 0 {
                    0
                } else {
                    drift / DRIFT_COST + 1 + i64::from(64 - (drift as u64).leading_zeros()) / 2
                };
                if gain - cost > best {
                    (best, from, best_span) = (gain - cost, earlier, span);
                }
            }
            eligible < LOOKBACK
        };
        // Choose the iterator once per anchor. Both include the first step past the gap.
        match &mut index {
            Some(index) => {
                let mut near = index.near(table, anchors, anchor, end, band, max_gap);
                #[cfg(target_arch = "x86_64")]
                if let (Some((lo, hi)), Some(soa_ref)) = (near.single_range(), soa.as_ref()) {
                    // SAFETY: `use_avx2` verified AVX2 support and i32 range bounds.
                    let (b, f, s) = unsafe {
                        scan_chain_avx2(
                            &soa_ref.contigs,
                            &soa_ref.queries,
                            &soa_ref.scores,
                            Some(&index.order),
                            (lo, hi),
                            (contig as i32, query as i32, a as i32, max_gap as i32),
                        )
                    };
                    (best, from, scanned) = (b, f, s);
                    if from != usize::MAX {
                        best_span =
                            i64::from(hot[from].span) + (query - i64::from(hot[from].query));
                    }
                } else {
                    match near.single() {
                        Some(group) => group
                            .iter()
                            .rev()
                            .all(|&earlier| consider(earlier as usize)),
                        None => near.all(consider),
                    };
                }
                #[cfg(not(target_arch = "x86_64"))]
                match near.single() {
                    Some(group) => group
                        .iter()
                        .rev()
                        .all(|&earlier| consider(earlier as usize)),
                    None => near.all(consider),
                };
            }
            None => {
                #[cfg(target_arch = "x86_64")]
                if use_avx2 {
                    // SAFETY: `use_avx2` verified AVX2 support and i32 range bounds.
                    let (b, f, s) = unsafe {
                        scan_chain_avx2(
                            &s_contigs,
                            &s_queries,
                            &s_scores,
                            None,
                            (0, end),
                            (contig as i32, query as i32, a as i32, max_gap as i32),
                        )
                    };
                    (best, from, scanned) = (b, f, s);
                    if from != usize::MAX {
                        best_span =
                            i64::from(hot[from].span) + (query - i64::from(hot[from].query));
                    }
                } else {
                    (0..end).rev().all(consider);
                }
                #[cfg(not(target_arch = "x86_64"))]
                (0..end).rev().all(consider);
            }
        }
        total += scanned;
        examined.add(scanned)?;
        hot.push(HotLink {
            contig: anchor.contig,
            query: anchor.query,
            score: best as u32,
            span: best_span as u32,
        });
        prevs.push(from);
        #[cfg(target_arch = "x86_64")]
        if use_avx2 {
            s_contigs.push(anchor.contig as i32);
            s_queries.push(anchor.query as i32);
            s_scores.push(best as i32);
            if let Some(soa_mut) = &mut soa {
                soa_mut.scores[soa_mut.slots[current] as usize] = best as i32;
            }
        }
    }
    Ok(hot
        .into_iter()
        .zip(prevs)
        .map(|(h, previous)| Link {
            previous,
            score: h.score,
            span: h.span,
        })
        .collect())
}

#[cfg(test)]
#[path = "chains_tests.rs"]
mod tests;

#[cfg(test)]
mod tile_tests {
    use super::*;
    use crate::align::{AnchorConfig, BandConfig};
    use crate::seeds::reverse_complement;
    use crate::test_support::{random_bases, rng};
    use rand::RngExt;

    fn pack_tile(bases: &[u8]) -> Vec<u8> {
        let mut packed = vec![0u8; bases.len().div_ceil(4)];
        for (at, &base) in bases.iter().enumerate() {
            packed[at / 4] |= (clean_base_code(base) as u8) << (2 * (at % 4));
        }
        packed
    }

    fn read_empty(
        table: &QueryTable,
        low: Option<&QueryTable>,
        window: &[u8],
        (dense, examined): (usize, u64),
    ) -> Option<usize> {
        let band = BandConfig::default();
        let mut scratch = Vec::new();
        let (found, count) =
            chains_with_anchors(table, window, &mut scratch, None, dense, examined, &|| {
                false
            })
            .ok()?;
        let main = found.dense_above.map(|above| (table, above));
        for (tbl, above) in main.into_iter().chain(low.map(|low| (low, 0))) {
            let walks = crate::align::dense_walks(tbl, window, above, band, dense).ok()?;
            if !walks.walks.is_empty() {
                return None;
            }
        }
        found.chains.is_empty().then_some(count)
    }

    /// The scan of a packed tile finds the k-mers of the query that a lookup of each position
    /// finds, for lengths around a word and for k-mers that a word holds or not.
    #[test]
    fn tile_scan_exact() {
        let mut random = rng(0x5ca9);
        for (k, length) in [(15u8, 30_000), (15, 1_500), (24, 1_500), (31, 1_500)] {
            let query = random_bases(&mut random, length);
            let anchors = AnchorConfig {
                a: k,
                ..AnchorConfig::default()
            };
            let table = QueryTable::new(&query, false, anchors, ChainConfig::default()).unwrap();
            let mut tile = random_bases(&mut random, 4_000);
            for at in (0..3_900).step_by(97) {
                tile[at..at + 40].copy_from_slice(&query[at % 1_400..][..40]);
            }
            for bases in [0, 14, 15, 16, 31, 61, 62, 63, 64, 65, 2_047, 4_000] {
                let tile = &tile[..bases];
                let k = usize::from(k);
                let looked_up = tile.windows(k).enumerate().filter_map(|(at, bases)| {
                    let code = |kmer, &base| kmer << 2 | clean_base_code(base);
                    let more = table.multiplicity(bases.iter().fold(0u64, code));
                    (more > 0).then_some((at as u32, more as u32))
                });
                let looked_up: Vec<_> = looked_up.collect();
                assert_eq!(
                    scan_tile_main(&table, &pack_tile(tile), bases, k),
                    looked_up
                );
                assert!(bases < 2_000 || !looked_up.is_empty());
            }
        }
    }

    #[test]
    fn tile_anchors_exact() {
        let mut random = rng(0x711e_a4c4);
        let long = random_bases(&mut random, 1_542);
        let short = random_bases(&mut random, 300);
        let runs = [
            random_bases(&mut random, 600),
            vec![b'A'; 64],
            b"AT".repeat(32),
            random_bases(&mut random, 600),
        ]
        .concat();
        // Odd tile length (not multiple of 4) verifies tail-lane handling too.
        let mut tile = random_bases(&mut random, 12_003);
        let planted: [(usize, Vec<u8>); 9] = [
            (200, long[..300].to_vec()),
            (2_000, reverse_complement(&long[400..700])),
            (4_000, long[800..821].to_vec()),
            (5_000, reverse_complement(&long[900..921])),
            (6_000, short[50..180].to_vec()),
            (7_500, vec![b'T'; 80]),
            (8_500, vec![b'A'; 80]),
            (9_500, b"TA".repeat(40)),
            (11_000, runs[580..720].to_vec()),
        ];
        for (at, seq) in &planted {
            tile[*at..*at + seq.len()].copy_from_slice(seq);
        }
        let packed = pack_tile(&tile);
        let mut ranges = Vec::new();
        for &(point, _) in &planted {
            for lane in 0..4usize {
                for length in [15usize, 31, 64, 250, 900] {
                    let start = point.saturating_sub(lane + 23);
                    let end = (start + length).min(tile.len());
                    ranges.push(start..end);
                }
            }
        }
        for _ in 0..120 {
            let start = random.random_range(0..tile.len() - 32);
            let length = random.random_range(16..1_500).min(tile.len() - start);
            ranges.push(start..start + length);
        }
        ranges.push(tile.len() - 31..tile.len());
        let (dense, examined) = (CHAINING_BYTES, MAX_EXAMINED);
        let (mut fwd_ok, mut rev_ok) = (0usize, 0usize);
        for (a, stride) in [(8u8, 1u8), (15, 4), (15, 8), (31, 4), (15, 32)] {
            let anchors = AnchorConfig {
                a,
                stride,
                ..AnchorConfig::default()
            };
            for query in [&long, &short, &runs] {
                let (table, low_all) =
                    QueryTable::split(query, false, anchors, ChainConfig::default()).unwrap();
                let low_opt = (low_all.max_occurrences() > 0).then_some(&low_all);
                for low in [low_opt, None] {
                    let index = TileAnchors::build(&table, low, &packed, tile.len()).unwrap();
                    for range in &ranges {
                        for reverse in [false, true] {
                            let window = if reverse {
                                reverse_complement(&tile[range.clone()])
                            } else {
                                tile[range.clone()].to_vec()
                            };
                            let w_packed = pack_tile(&window);
                            let w_chunks = [w_packed.as_slice()];
                            let w_bases = PackedBases {
                                chunks: &w_chunks,
                                first: 0,
                                len: window.len(),
                            };
                            let via_packed = packed_empty(&table, low, w_bases, dense, examined);
                            let via_tile = index.prove_empty(
                                &table,
                                low.is_some(),
                                range.clone(),
                                reverse,
                                dense,
                                examined,
                            );
                            if let Some(count) = via_tile {
                                assert_eq!(
                                    via_packed,
                                    Some(count),
                                    "tile vs packed a={a} stride={stride} rev={reverse} {range:?}"
                                );
                                assert_eq!(
                                    read_empty(&table, low, &window, (dense, examined)),
                                    Some(count),
                                    "tile vs read a={a} stride={stride} rev={reverse} {range:?}"
                                );
                                if reverse {
                                    rev_ok += 1;
                                } else {
                                    fwd_ok += 1;
                                }
                            } else if low.is_none() && range.len() >= usize::from(a) {
                                // Without low-complexity rounding edge cases, TileAnchors is exact.
                                assert_eq!(
                                    via_packed, None,
                                    "missed proof a={a} stride={stride} rev={reverse} {range:?}"
                                );
                            }
                        }
                    }
                }
            }
        }
        assert!(fwd_ok > 1_000 && rev_ok > 1_000, "{fwd_ok} {rev_ok}");
    }

    #[test]
    fn ascii_empty_exact() {
        let mut random = rng(0xa5c1_1e00);
        let query = [
            random_bases(&mut random, 800),
            vec![b'A'; 60],
            random_bases(&mut random, 700),
        ]
        .concat();
        let mut contig = random_bases(&mut random, 6_000);
        contig[400..421].copy_from_slice(&query[100..121]);
        contig[1_200..1_500].copy_from_slice(&query[200..500]);
        contig[2_200..2_240].fill(b'N');
        contig[2_240..2_261].copy_from_slice(&query[300..321]);
        contig[3_000..3_080].fill(b'T');
        contig[4_000..4_200].make_ascii_lowercase();
        contig[4_100] = b'R';
        let (dense, examined) = (CHAINING_BYTES, MAX_EXAMINED);
        for (a, stride) in [(8u8, 1u8), (15, 2), (15, 4), (15, 16), (31, 4)] {
            let anchors = AnchorConfig {
                a,
                stride,
                ..AnchorConfig::default()
            };
            let (table, low_all) =
                QueryTable::split(&query, false, anchors, ChainConfig::default()).unwrap();
            let low_opt = (low_all.max_occurrences() > 0).then_some(&low_all);
            for low in [low_opt, None] {
                for start in (0..contig.len() - 600).step_by(173) {
                    for len in [15usize, 100, 500, 900] {
                        let slice = &contig[start..(start + len).min(contig.len())];
                        let got = ascii_empty(&table, low, slice, dense, examined);
                        if let Some(count) = got {
                            assert_eq!(
                                read_empty(&table, low, slice, (dense, examined)),
                                Some(count),
                                "a={a} stride={stride} start={start} len={len}"
                            );
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn packed_oriented_exact() {
        let mut random = rng(0x01e4_7ed1);
        let plain = random_bases(&mut random, 1_542);
        let low_q = [
            random_bases(&mut random, 600),
            vec![b'A'; 48],
            b"AT".repeat(24),
            b"CG".repeat(20),
            random_bases(&mut random, 600),
        ]
        .concat();
        // Contig with exact, reverse, single-anchor, and low-complexity islands.
        let mut contig = random_bases(&mut random, 400);
        contig[40..57].copy_from_slice(&plain[100..117]);
        contig[90..107].copy_from_slice(&reverse_complement(&plain[300..317]));
        contig[140..172].fill(b'T');
        contig[200..232].copy_from_slice(&b"TA".repeat(16));
        contig[260..340].copy_from_slice(&plain[500..580]);
        let packed = pack_tile(&contig);
        // Uneven multi-chunk split stresses cross-chunk phase shifting and 4-base reading.
        let multi = [&packed[..7], &packed[7..23], &packed[23..53], &packed[53..]];
        let single = [packed.as_slice()];
        let (dense, examined) = (CHAINING_BYTES, MAX_EXAMINED);
        let (mut fwd_proven, mut rev_proven, mut rev_unproven) = (0usize, 0usize, 0usize);
        for &a in &[8u8, 15, 21, 31] {
            for &stride in &[1u8, 2, 4, 8, 16, 32] {
                let anchors = AnchorConfig {
                    a,
                    stride,
                    ..AnchorConfig::default()
                };
                for query in [&plain, &low_q] {
                    let (table, low_all) =
                        QueryTable::split(query, false, anchors, ChainConfig::default()).unwrap();
                    let low_opt = (low_all.max_occurrences() > 0).then_some(&low_all);
                    let max_len = (usize::from(a) + 200).min(contig.len() - 7);
                    for len in [0usize, 1, usize::from(a) - 1]
                        .into_iter()
                        .chain(usize::from(a)..=max_len)
                    {
                        let first = (len * 3) % 8;
                        let slice = &contig[first..first + len];
                        let rc_slice = reverse_complement(slice);
                        let chunks: &[&[u8]] = if len.is_multiple_of(2) {
                            &multi
                        } else {
                            &single
                        };
                        let bases = PackedBases { chunks, first, len };
                        for low in [low_opt, None] {
                            let fwd =
                                packed_empty_oriented(&table, low, bases, false, dense, examined);
                            let fwd_ascii = ascii_empty(&table, low, slice, dense, examined);
                            assert_eq!(
                                fwd, fwd_ascii,
                                "fwd a={a} stride={stride} first={first} len={len}"
                            );
                            let rev =
                                packed_empty_oriented(&table, low, bases, true, dense, examined);
                            let rev_ascii = ascii_empty(&table, low, &rc_slice, dense, examined);
                            assert_eq!(
                                rev, rev_ascii,
                                "rev a={a} stride={stride} first={first} len={len}"
                            );
                            if let Some(count) = fwd {
                                fwd_proven += 1;
                                if len % 29 == 0 {
                                    assert_eq!(
                                        read_empty(&table, low, slice, (dense, examined)),
                                        Some(count)
                                    );
                                }
                            }
                            if let Some(count) = rev {
                                rev_proven += 1;
                                if len % 29 == 0 {
                                    assert_eq!(
                                        read_empty(&table, low, &rc_slice, (dense, examined)),
                                        Some(count)
                                    );
                                }
                            } else {
                                rev_unproven += 1;
                            }
                        }
                    }
                }
            }
        }
        assert!(
            fwd_proven > 10_000 && rev_proven > 10_000 && rev_unproven > 500,
            "{fwd_proven} {rev_proven} {rev_unproven}"
        );
    }

    #[test]
    fn packed_oriented_entropy() {
        let mut random = rng(0xe472_0b01);
        let a = 15usize;
        let motif = b"AAAAAAAAACCCCGG";
        let rc_motif = reverse_complement(motif);
        let mut counts = [0usize; 4];
        for &b in motif {
            counts[clean_base_code(b) as usize] += 1;
        }
        let exact_ent: f64 = counts
            .iter()
            .filter(|&&c| c > 0)
            .map(|&c| {
                let p = c as f64 / a as f64;
                -p * p.log2()
            })
            .sum();
        let query = [
            random_bases(&mut random, 400),
            motif.to_vec(),
            rc_motif.clone(),
            random_bases(&mut random, 400),
        ]
        .concat();
        for delta in [-1e-12, 0.0, 1e-15, 1e-12] {
            let anchors = AnchorConfig {
                a: a as u8,
                stride: 4,
                min_entropy: exact_ent + delta,
            };
            let (table, low) =
                QueryTable::split(&query, false, anchors, ChainConfig::default()).unwrap();
            let low_opt = (low.max_occurrences() > 0).then_some(&low);
            for window_body in [motif.as_slice(), rc_motif.as_slice()] {
                let win = [
                    random_bases(&mut random, 37),
                    window_body.to_vec(),
                    random_bases(&mut random, 41),
                ]
                .concat();
                let rc_win = reverse_complement(&win);
                let packed = pack_tile(&win);
                let chunks = [&packed[..5], &packed[5..]];
                let bases = PackedBases {
                    chunks: &chunks,
                    first: 0,
                    len: win.len(),
                };
                for dense in [win.len() - 1, win.len(), CHAINING_BYTES] {
                    let rev =
                        packed_empty_oriented(&table, low_opt, bases, true, dense, MAX_EXAMINED);
                    let asc = ascii_empty(&table, low_opt, &rc_win, dense, MAX_EXAMINED);
                    assert_eq!(rev, asc, "delta={delta:e} dense={dense}");
                    if let Some(count) = rev {
                        assert_eq!(
                            read_empty(&table, low_opt, &rc_win, (dense, MAX_EXAMINED)),
                            Some(count)
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn tile_seam_exact() {
        let mut random = rng(0x711e_5ea4);
        let a = 15usize;
        let query = [random_bases(&mut random, 400), vec![b'A'; 40]].concat();
        let (table, low_all) = QueryTable::split(
            &query,
            false,
            AnchorConfig::default(),
            ChainConfig::default(),
        )
        .unwrap();
        let low = (low_all.max_occurrences() > 0).then_some(&low_all);
        let left_clean = random_bases(&mut random, 128);
        let right_clean = random_bases(&mut random, 128);
        let mut t_left =
            TileAnchors::build(&table, low, &pack_tile(&left_clean), left_clean.len()).unwrap();
        let t_right =
            TileAnchors::build(&table, low, &pack_tile(&right_clean), right_clean.len()).unwrap();
        assert!(t_left.is_empty() && t_right.is_empty());
        assert!(t_left.range_empty(0..left_clean.len(), Some(0), low.is_some()));
        let seam_ok = TileAnchors::seam_empty(&table, low, t_left.edges(), t_right.edges(), true);
        assert!(seam_ok);
        t_left.set_right_seam(seam_ok);
        assert!(t_left.right_seam_empty);
        // Plant an exact query 15-mer (and its reverse complement) straddling every split offset.
        for word in [
            &query[80..80 + a],
            reverse_complement(&query[80..80 + a]).as_slice(),
        ] {
            for split in 1..a {
                let mut l = left_clean.clone();
                let mut r = right_clean.clone();
                let l_len = l.len();
                l[l_len - split..].copy_from_slice(&word[..split]);
                r[..a - split].copy_from_slice(&word[split..]);
                let tl = TileAnchors::build(&table, low, &pack_tile(&l), l.len()).unwrap();
                let tr = TileAnchors::build(&table, low, &pack_tile(&r), r.len()).unwrap();
                assert!(
                    !TileAnchors::seam_empty(&table, low, tl.edges(), tr.edges(), true),
                    "split={split}"
                );
            }
        }
        // Plant a low-complexity poly-A run straddling the seam.
        let mut l = left_clean.clone();
        let mut r = right_clean.clone();
        let l_len = l.len();
        l[l_len - 8..].fill(b'A');
        r[..8].fill(b'A');
        let tl = TileAnchors::build(&table, low, &pack_tile(&l), l.len()).unwrap();
        let tr = TileAnchors::build(&table, low, &pack_tile(&r), r.len()).unwrap();
        assert!(tl.is_empty() && tr.is_empty());
        assert!(!TileAnchors::seam_empty(
            &table,
            low,
            tl.edges(),
            tr.edges(),
            true
        ));
    }
}
