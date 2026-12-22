//! Reading one alignment window and finding its chains and dense walks, or proving from its packed
//! bases that it has neither.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::{
    AlignStageConfig, AlignStageError, AlignWork, ExactReuse, PreparedQuery, SearchControl,
};
use crate::align::{
    AlignmentError, Anchor, Chain, DenseWalks, PackedBases, TileAnchors, TileRun, Walk,
    ascii_empty, chains_with_anchors, dense_walks, empty_fits, forward_extent, gap_anchors,
    packed_empty, seam_anchors,
};
use crate::index::{ClusterSequence, CopyRuns, ExactKey, PackedSequence};
use std::mem::size_of;
use std::ops::Range;
#[cfg(test)]
use std::sync::atomic::{AtomicBool, Ordering};

/// Set by tests to read every window, as without packed proofs.
#[cfg(test)]
pub(super) static PACKED_OFF: AtomicBool = AtomicBool::new(false);

#[cfg(test)]
static PACKED_LOCK: std::sync::RwLock<()> = std::sync::RwLock::new(());

/// Runs `work` with packed proofs guaranteed enabled against concurrent `with_and_without` tests.
#[cfg(test)]
fn with_proofs<T>(work: impl FnOnce() -> T) -> T {
    let _held = PACKED_LOCK
        .read()
        .unwrap_or_else(std::sync::PoisonError::into_inner);
    work()
}

/// Runs `work` with packed proofs and then without them, one such test at a time, and returns
/// both results.
#[cfg(test)]
pub(super) fn with_and_without<T>(mut work: impl FnMut() -> T) -> (T, T) {
    struct Restore;
    impl Drop for Restore {
        fn drop(&mut self) {
            PACKED_OFF.store(false, Ordering::Relaxed);
        }
    }
    let _held = PACKED_LOCK
        .write()
        .unwrap_or_else(std::sync::PoisonError::into_inner);
    let with = work();
    let _restore = Restore;
    PACKED_OFF.store(true, Ordering::Relaxed);
    (with, work())
}

/// Whether packed/tile/ASCII empty-window proofs are disabled by test parity harnesses.
pub(super) fn proofs_disabled() -> bool {
    #[cfg(test)]
    {
        PACKED_OFF.load(Ordering::Relaxed)
    }
    #[cfg(not(test))]
    {
        false
    }
}

/// Largest scratch base buffer retained across entries per worker.
const MAX_SCRATCH_BASES: usize = 64 << 10;

/// Buffers of window reads, kept across rounds and entries.
#[derive(Default)]
pub(super) struct WindowBuffers {
    anchors: Vec<Anchor>,
    pub(super) bases: Vec<u8>,
    copied: CopyRuns,
    lent: LendGate,
}

impl WindowBuffers {
    /// Releases oversized scratch base buffers so one wide window never pins RAM per worker.
    pub(super) fn trim_bases(&mut self) {
        self.bases.clear();
        if self.bases.capacity() > MAX_SCRATCH_BASES {
            self.bases = Vec::new();
        }
    }
}

/// Proofs tried on windows that a cluster or slot pack holds, and how many held, halved now and
/// then: a try that fails costs lookups or a scan beside the read, so tries go on while most hold.
#[derive(Debug, Default)]
struct LendGate {
    tries: u32,
    proofs: u32,
    skipped: u32,
}

/// Tries of a gate before its counts decide, the share of skipped windows still tried to see a
/// change, and the tries at which both counts halve, so the gate follows the current query.
const WARMUP: u32 = 32;
const PROBE: u32 = 16;
const DECAY: u32 = 1_024;

impl LendGate {
    /// Whether to try the next lent window: within the warmup, while at least a quarter of tries
    /// held, else one in `PROBE`. A window not tried is read, so the gate never changes results.
    fn open(&mut self) -> bool {
        if self.tries < WARMUP || 4 * self.proofs >= self.tries {
            return true;
        }
        self.skipped = self.skipped.wrapping_add(1);
        self.skipped.is_multiple_of(PROBE)
    }

    fn record(&mut self, proven: bool) {
        self.tries += 1;
        self.proofs += u32::from(proven);
        if self.tries >= DECAY {
            (self.tries, self.proofs) = (self.tries / 2, self.proofs / 2);
        }
    }
}

/// One window of a round: read with its chains and dense walks, or kept without its bases once
/// its packed bases prove that it has neither.
pub(super) enum RoundWindow {
    Read(PreparedWindow),
    /// The contig positions of a window without chains and walks.
    Empty(Range<u64>),
}

impl RoundWindow {
    /// The contig positions of the window.
    pub fn range(&self) -> Range<u64> {
        match self {
            Self::Read(window) => window.range(),
            Self::Empty(range) => range.clone(),
        }
    }

    /// The window as read, unless it was proven empty.
    pub fn read(&self) -> Option<&PreparedWindow> {
        match self {
            Self::Read(window) => Some(window),
            Self::Empty(_) => None,
        }
    }

    /// Bytes held by the window. An empty one counts the bases its read would hold, so limits
    /// and kept rounds act as when it is read.
    pub fn bytes(&self) -> usize {
        match self {
            Self::Read(window) => window.bytes(),
            Self::Empty(range) => (range.end - range.start) as usize,
        }
    }

    /// Whether a chain or walk lies within `reach` bases of the window's start and its end.
    pub fn near_edges(&self, k: u64, reach: u64) -> (bool, bool) {
        match self {
            Self::Read(window) => window.near_edges(k, reach),
            Self::Empty(_) => (false, false),
        }
    }

    /// Whether the window has neither chains nor dense walks.
    pub fn is_empty(&self) -> bool {
        match self {
            Self::Empty(_) => true,
            Self::Read(window) => window.chains.is_empty() && window.walks.is_empty(),
        }
    }
}

/// One alignment window as read in one widening round, with its chains and dense walks.
pub(super) struct PreparedWindow {
    /// Contig position of the first base.
    pub start: u64,
    pub bases: Vec<u8>,
    /// Chains of anchors, best score first per strand.
    pub chains: Vec<Chain>,
    /// Copies in dense repeats and low-complexity runs, walked along their diagonals.
    pub walks: Vec<Walk>,
    /// The reverse complement of the window, which reverse walks are read from.
    pub reverse: Vec<u8>,
}

impl PreparedWindow {
    /// The contig positions of the window.
    pub fn range(&self) -> Range<u64> {
        self.start..self.start + self.bases.len() as u64
    }

    /// The window bases on a walk's strand.
    pub fn oriented(&self, walk: &Walk) -> &[u8] {
        if walk.strand.is_reverse() {
            &self.reverse
        } else {
            &self.bases
        }
    }

    /// Bytes held by the bases, chains and walks.
    pub fn bytes(&self) -> usize {
        let chains: usize = self
            .chains
            .iter()
            .map(|chain| {
                size_of::<Chain>()
                    + chain.anchors.capacity() * size_of::<Anchor>()
                    + chain.offsets.capacity() * size_of::<u32>()
            })
            .sum();
        self.bases.capacity()
            + self.reverse.capacity()
            + self.walks.capacity() * size_of::<Walk>()
            + chains
    }

    /// Whether a chain or walk lies within `reach` bases of the window's start and its end.
    pub fn near_edges(&self, k: u64, reach: u64) -> (bool, bool) {
        let length = self.bases.len() as u64;
        let walked = self.walks.iter().map(|walk| walk_extent(walk, length));
        let extents = self
            .chains
            .iter()
            .map(|chain| forward_extent(chain, length, k))
            .chain(walked);
        let (mut left, mut right) = (false, false);
        for (low, high) in extents {
            left |= low < reach;
            right |= high + reach > length;
        }
        (left, right)
    }
}

/// Forward window positions `start..end` of a walk.
pub(super) fn walk_extent(walk: &Walk, window_length: u64) -> (u64, u64) {
    let (low, high) = (u64::from(walk.contig), u64::from(walk.contig + walk.length));
    if walk.strand.is_reverse() {
        (window_length - high, window_length - low)
    } else {
        (low, high)
    }
}

/// Reads bases `range` of a contig, unless `preread` holds them, and finds their chains and
/// dense walks. A window whose clean packed bases prove that it has neither is not read; it
/// counts as read in `work`.
#[allow(clippy::too_many_arguments)]
pub(super) fn prepare_window(
    packed: &PackedSequence,
    contig: u32,
    range: Range<u64>,
    query: &PreparedQuery,
    config: &AlignStageConfig,
    buffers: &mut WindowBuffers,
    precomputed_anchors: Option<&[Anchor]>,
    work: &mut AlignWork,
    control: SearchControl<'_>,
    preread: Option<&[u8]>,
    skip_copied: bool,
) -> Result<RoundWindow, AlignStageError> {
    // Bases and anchors at hand are taken as they are; known non-copy pack windows skip lent check.
    if preread.is_none()
        && precomputed_anchors.is_none()
        && !(skip_copied && packed.in_pack(contig as usize))
    {
        let mut scratch = std::mem::take(&mut buffers.bases);
        let probe = probe_packed(
            packed,
            contig,
            &range,
            query,
            config,
            &mut buffers.lent,
            Some(&mut scratch),
        );
        match probe {
            Err(err) => {
                buffers.bases = scratch;
                return Err(err);
            }
            Ok(PackedProbe::Empty(anchors)) => {
                buffers.bases = scratch;
                buffers.anchors.clear();
                return Ok(empty_window(
                    packed, contig, range, query, config, anchors, work,
                ));
            }
            Ok(PackedProbe::Unpacked) => {
                let prepared =
                    prepare_preread(range, &scratch, query, config, buffers, None, work, control);
                buffers.bases = scratch;
                return prepared;
            }
            Ok(PackedProbe::Missed) => {
                buffers.bases = scratch;
            }
        }
    }
    if let Some(read) = preread {
        return prepare_preread(
            range,
            read,
            query,
            config,
            buffers,
            precomputed_anchors,
            work,
            control,
        );
    }
    if precomputed_anchors.is_none() && !proofs_disabled() {
        // Read into scratch once and short-circuit empty windows via `ascii_empty` before
        // allocating a `PreparedWindow` or chaining.
        let mut scratch = std::mem::take(&mut buffers.bases);
        scratch.clear();
        let read_res = packed.read(contig as usize, range.clone(), &mut scratch);
        if let Err(err) = read_res {
            buffers.bases = scratch;
            return Err(err.into());
        }
        if let Some(anchors) = prove_bases(&scratch, query, config) {
            buffers.bases = scratch;
            buffers.anchors.clear();
            return Ok(empty_window(
                packed, contig, range, query, config, anchors, work,
            ));
        }
        let prepared =
            prepare_preread(range, &scratch, query, config, buffers, None, work, control);
        buffers.bases = scratch;
        return prepared;
    }
    let window = read_window(
        packed,
        contig,
        range,
        query,
        config,
        buffers,
        precomputed_anchors,
        work,
        control,
        None,
    )?;
    Ok(RoundWindow::Read(window))
}

/// Scans already-read window bases `read` without copying them into a `Vec` when empty, only
/// cloning into `PreparedWindow` if chains or dense walks exist (or the window is shorter than k).
#[allow(clippy::too_many_arguments)]
fn prepare_preread(
    range: Range<u64>,
    read: &[u8],
    query: &PreparedQuery,
    config: &AlignStageConfig,
    buffers: &mut WindowBuffers,
    precomputed_anchors: Option<&[Anchor]>,
    work: &mut AlignWork,
    control: SearchControl<'_>,
) -> Result<RoundWindow, AlignStageError> {
    work.windows += 1;
    work.bases_read += read.len() as u64;
    let stopped = || control.check().is_err();
    let (dense_bytes, examined) = (config.max_dense_bytes, config.max_examined);
    let anchors = &mut buffers.anchors;
    let (found, anchor_count) = match chains_with_anchors(
        &query.table,
        read,
        anchors,
        precomputed_anchors,
        dense_bytes,
        examined,
        &stopped,
    ) {
        Err(AlignmentError::Stopped) => {
            control.check()?;
            return Err(AlignmentError::Stopped.into());
        }
        found => found?,
    };
    let chains = found.chains;
    work.anchors += anchor_count as u64;
    let mut dense = match found.dense_above {
        Some(above) => dense_walks(&query.table, read, above, config.band, dense_bytes)?,
        None => DenseWalks::default(),
    };
    if let Some(low) = &query.low {
        let more = dense_walks(low, read, 0, config.band, dense_bytes)?;
        dense.walks.extend(more.walks);
        if dense.reverse.is_empty() {
            dense.reverse = more.reverse;
        }
    }
    let DenseWalks { walks, reverse } = dense;
    if chains.is_empty()
        && walks.is_empty()
        && reverse.is_empty()
        && read.len() >= usize::from(config.anchors.a)
    {
        return Ok(RoundWindow::Empty(range));
    }
    Ok(RoundWindow::Read(PreparedWindow {
        start: range.start,
        bases: read.to_vec(),
        chains,
        walks,
        reverse,
    }))
}

/// The anchors of decoded ASCII `bases` when they provably give no chain and no dense walk;
/// `None` when not proven or shorter than one anchor (so empty byte accounting matches reads).
pub(super) fn prove_bases(
    bases: &[u8],
    query: &PreparedQuery,
    config: &AlignStageConfig,
) -> Option<usize> {
    if proofs_disabled() || bases.len() < usize::from(config.anchors.a) {
        return None;
    }
    ascii_empty(
        &query.table,
        query.low.as_ref(),
        bases,
        config.max_dense_bytes,
        config.max_examined,
    )
}

/// What the reference copies of a window tell of its anchors.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(super) enum CopyProof {
    /// No chain and no walk starts in the window, which has this many anchors.
    Empty(usize),
    /// The window has too many anchors to be proven empty.
    Anchored,
    /// The window must be read.
    Unknown,
}

/// Finds what window `range` of a contig copies, for `prove_copied`. Gives the cluster, and the
/// key of the window when it copies the reference without a change.
pub(super) fn find_copies<'a>(
    packed: &'a PackedSequence,
    contig: u32,
    range: &Range<u64>,
    buffers: &mut WindowBuffers,
) -> Option<(&'a ClusterSequence, Option<ExactKey>)> {
    let cluster = packed.copy_runs(contig as usize, range, &mut buffers.copied)?;
    let key = buffers.copied.exact_key(cluster, range.end - range.start);
    Some((cluster, key))
}

/// Counts the anchors of window `range` of a contig from those of the tiles of `cluster` that it
/// copies, as `find_copies` found last, looking up only k-mers that hold a change or join copies.
#[allow(clippy::too_many_arguments)]
pub(super) fn prove_copied(
    cluster: &ClusterSequence,
    packed: &PackedSequence,
    contig: u32,
    range: &Range<u64>,
    query: &PreparedQuery,
    config: &AlignStageConfig,
    reuse: &ExactReuse,
    buffers: &mut WindowBuffers,
) -> CopyProof {
    let (contig, table, low) = (contig as usize, &query.table, query.low.as_ref());
    let (k, stride) = (
        u64::from(config.anchors.a),
        u64::from(config.anchors.stride),
    );
    let length = range.end - range.start;
    let fits = |count: usize| empty_fits(table, config.max_examined, count);
    if proofs_disabled()
        || length < k
        || table.circular()
        || table.is_periodic()
        || !TileAnchors::takes_runs(table, low)
        || u32::try_from(length).is_err()
        || low.is_some() && length > config.max_dense_bytes as u64
        || !fits(0)
    {
        return CopyProof::Unknown;
    }
    let WindowBuffers { bases, copied, .. } = buffers;
    let runs = (copied.runs.iter()).filter(|run| u64::from(run.bases.end - run.bases.start) >= k);
    // The k-mers from `next` on up to the next run hold bases of two runs or of none; `tail` is
    // the last bases of the run before.
    let (mut count, mut next, mut tail) = (0usize, 0u64, None);
    let step = |from: u64| (from.next_multiple_of(stride) - from) as usize;
    let mut read_gap = |from: u64, to: u64| {
        if from >= to {
            return Some(0);
        }
        let gap = range.start + from..range.start + (to + k - 1).min(length);
        packed.read(contig, gap, bases).ok()?;
        gap_anchors(table, low, bases, step(from))
    };
    for run in runs {
        let phase = match run.reverse {
            true => u64::from(run.bases.end) + run.start - k,
            // Adding the start `stride - 1` times subtracts it modulo the stride.
            false => u64::from(run.bases.start) + run.start * (stride - 1),
        };
        let tile_run = TileRun {
            bases: run.bases.clone(),
            sites: &copied.sites[run.sites.clone()],
            phase: (phase & (stride - 1)) as u32,
            reverse: run.reverse,
        };
        let load = || packed.rep_tile_of(contig, run.tile);
        let found = reuse.with_tile((cluster.id(), run.tile), query, load, |anchors| {
            cluster.with_rep(run.tile, |tile| {
                let found = anchors.run_anchors(table, low, tile, &tile_run)?;
                Some((found, tile_run.edges(tile, k as usize - 1)))
            })
        });
        let Some(Some(Some((found, (head, end))))) = found else {
            return CopyProof::Unknown;
        };
        let seam = (tail.filter(|_| run.start == next + k - 1))
            .and_then(|tail| seam_anchors(table, low, (tail, head), step(next)));
        let Some(gap) = seam.or_else(|| read_gap(next, run.start)) else {
            return CopyProof::Unknown;
        };
        tail = Some(end);
        count = count.saturating_add(gap).saturating_add(found);
        if !fits(count) {
            return CopyProof::Anchored;
        }
        next = run.start + u64::from(run.bases.end - run.bases.start) - k + 1;
    }
    match read_gap(next, length - k + 1) {
        Some(gap) if fits(count.saturating_add(gap)) => CopyProof::Empty(count + gap),
        Some(_) => CopyProof::Anchored,
        None => CopyProof::Unknown,
    }
}

/// The anchors of window `range` of a contig when its clean packed bases prove it empty, as
/// `prepare_window` would before reading it; `None` when not proven, also on a damaged frame,
/// which the read of the window then reports.
pub(super) fn prove_empty(
    packed: &PackedSequence,
    contig: u32,
    range: &Range<u64>,
    query: &PreparedQuery,
    config: &AlignStageConfig,
    buffers: &mut WindowBuffers,
) -> Option<usize> {
    match probe_packed(
        packed,
        contig,
        range,
        query,
        config,
        &mut buffers.lent,
        None,
    ) {
        Ok(PackedProbe::Empty(anchors)) => Some(anchors),
        _ => None,
    }
}

/// Window `range` of a contig proven empty with `anchors`, counted in `work` as when read.
pub(super) fn empty_window(
    packed: &PackedSequence,
    contig: u32,
    range: Range<u64>,
    query: &PreparedQuery,
    config: &AlignStageConfig,
    anchors: usize,
    work: &mut AlignWork,
) -> RoundWindow {
    #[cfg(test)]
    replay_empty(packed, contig, &range, query, config, anchors);
    #[cfg(not(test))]
    let _ = (packed, contig, query, config);
    work.windows += 1;
    work.bases_read += range.end - range.start;
    work.anchors += anchors as u64;
    RoundWindow::Empty(range)
}

/// Oriented packed-base empty proof shared by clean-frame and lent-copy checks.
fn prove_packed_view(
    chunks: &[&[u8]],
    first: usize,
    len: usize,
    reverse: bool,
    query: &PreparedQuery,
    config: &AlignStageConfig,
) -> Option<usize> {
    let bases = PackedBases { chunks, first, len };
    let low = query.low.as_ref();
    let (dense, examined) = (config.max_dense_bytes, config.max_examined);
    if reverse {
        TileAnchors::prove_packed(&query.table, low, bases, true, dense, examined)
    } else {
        packed_empty(&query.table, low, bases, dense, examined)
    }
}

/// Outcome of probing a window's clean packed 2-bit view without a second storage read.
pub(super) enum PackedProbe {
    Empty(usize),
    Unpacked,
    Missed,
}

/// Unpacks clean 2-bit packed `chunks` (`first` base offset, `len` bases) into uppercase ASCII
/// in `out`, reverse-complementing in place when `reverse` is set.
fn decode_packed_view(
    chunks: &[&[u8]],
    first: usize,
    len: usize,
    reverse: bool,
    out: &mut Vec<u8>,
) {
    const BASES: [u8; 4] = *b"ACGT";
    out.clear();
    out.reserve(len);
    let (mut skip, mut left) = (first, len);
    for chunk in chunks {
        let held = chunk.len() * 4;
        if skip >= held {
            skip -= held;
            continue;
        }
        let mut at = skip;
        let end = (skip + left).min(held);
        while at < end && (at & 3) != 0 {
            let code = (chunk[at >> 2] >> (2 * (at & 3))) & 3;
            out.push(BASES[usize::from(code)]);
            at += 1;
        }
        let full_end = end & !3;
        for &byte in &chunk[at >> 2..full_end >> 2] {
            out.extend_from_slice(&[
                BASES[usize::from(byte & 3)],
                BASES[usize::from((byte >> 2) & 3)],
                BASES[usize::from((byte >> 4) & 3)],
                BASES[usize::from((byte >> 6) & 3)],
            ]);
        }
        at = full_end;
        while at < end {
            let code = (chunk[at >> 2] >> (2 * (at & 3))) & 3;
            out.push(BASES[usize::from(code)]);
            at += 1;
        }
        left -= end - skip;
        skip = 0;
        if left == 0 {
            break;
        }
    }
    if reverse {
        out.reverse();
        for base in out.iter_mut() {
            *base = match *base {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                other => other,
            };
        }
    }
    debug_assert_eq!(out.len(), len);
}

/// Probes clean packed bases of `range`: returns `Empty(anchors)` when proven empty, unpacks
/// directly into `out` as `Unpacked` when non-empty (avoiding a second disk read), or `Missed`.
fn probe_packed(
    packed: &PackedSequence,
    contig: u32,
    range: &Range<u64>,
    query: &PreparedQuery,
    config: &AlignStageConfig,
    gate: &mut LendGate,
    mut out: Option<&mut Vec<u8>>,
) -> Result<PackedProbe, AlignStageError> {
    #[cfg(test)]
    if PACKED_OFF.load(Ordering::Relaxed) {
        return Ok(PackedProbe::Missed);
    }
    // From one anchor on, a read buffer holds exactly the bases that an empty window charges.
    let expected_len = range.end - range.start;
    if expected_len < u64::from(config.anchors.a) {
        return Ok(PackedProbe::Missed);
    }
    let copied = packed.in_pack(contig as usize);
    if copied && !gate.open() {
        return Ok(PackedProbe::Missed);
    }
    let mut inspect = |chunks: &[&[u8]], first: usize, len: usize, reverse: bool| {
        if let Some(anchors) = prove_packed_view(chunks, first, len, reverse, query, config) {
            return PackedProbe::Empty(anchors);
        }
        if let Some(buf) = out.as_deref_mut()
            && len as u64 == expected_len
        {
            decode_packed_view(chunks, first, len, reverse, buf);
            return PackedProbe::Unpacked;
        }
        PackedProbe::Missed
    };
    let (contig, range) = (contig as usize, range.clone());
    let outcome = match copied {
        true => {
            let hit = packed.visit_copied_oriented(contig, range.clone(), |v, reverse| {
                inspect(v.chunks, v.first_base_offset, v.len, reverse)
            });
            match hit {
                Some(res) => res,
                None => packed
                    .visit_literal(contig, range, |v| {
                        inspect(v.chunks, v.first_base_offset, v.len, false)
                    })
                    .unwrap_or(PackedProbe::Missed),
            }
        }
        false => packed
            .visit_clean_packed(contig, range, |v| {
                inspect(v.chunks, v.first_base_offset, v.len, false)
            })?
            .unwrap_or(PackedProbe::Missed),
    };
    // A window whose tile is not decoded yet lends nothing and counts as a failed try too.
    if copied {
        gate.record(matches!(outcome, PackedProbe::Empty(_)));
    }
    Ok(outcome)
}

/// Probes clean 2-bit literal tiles of a cluster or slot-pack window without decoding slices or
/// unpacking ASCII; unpacks directly into `out` when non-empty.
pub(super) fn probe_literal(
    packed: &PackedSequence,
    contig: u32,
    range: &Range<u64>,
    query: &PreparedQuery,
    config: &AlignStageConfig,
    out: Option<&mut Vec<u8>>,
) -> PackedProbe {
    if proofs_disabled() {
        return PackedProbe::Missed;
    }
    let expected_len = range.end - range.start;
    if expected_len < u64::from(config.anchors.a) {
        return PackedProbe::Missed;
    }
    packed
        .visit_literal(contig as usize, range.clone(), |v| {
            if let Some(anchors) =
                prove_packed_view(v.chunks, v.first_base_offset, v.len, false, query, config)
            {
                return PackedProbe::Empty(anchors);
            }
            if let Some(buf) = out
                && v.len as u64 == expected_len
            {
                decode_packed_view(v.chunks, v.first_base_offset, v.len, false, buf);
                return PackedProbe::Unpacked;
            }
            PackedProbe::Missed
        })
        .unwrap_or(PackedProbe::Missed)
}

/// Reads a window proven empty as before the proof and checks that it has no chain and no walk,
/// the same anchors and the same bytes, so that no proof drops a hit.
#[cfg(test)]
fn replay_empty(
    packed: &PackedSequence,
    contig: u32,
    range: &Range<u64>,
    query: &PreparedQuery,
    config: &AlignStageConfig,
    anchors: usize,
) {
    let (mut buffers, mut work) = (WindowBuffers::default(), AlignWork::default());
    let control = crate::test_support::no_stop();
    let span = range.clone();
    let read = read_window(
        packed,
        contig,
        span,
        query,
        config,
        &mut buffers,
        None,
        &mut work,
        control,
        None,
    )
    .expect("a window proven empty reads as before");
    assert!(read.chains.is_empty() && read.walks.is_empty(), "{range:?}");
    assert_eq!(read.range(), *range);
    assert_eq!(
        read.bytes(),
        (range.end - range.start) as usize,
        "{range:?}"
    );
    assert_eq!(work.anchors, anchors as u64, "{range:?}");
}

/// Reads bases `range` of a contig, unless `preread` holds them, and finds their chains and
/// dense walks.
#[allow(clippy::too_many_arguments)]
fn read_window(
    packed: &PackedSequence,
    contig: u32,
    range: Range<u64>,
    query: &PreparedQuery,
    config: &AlignStageConfig,
    buffers: &mut WindowBuffers,
    precomputed_anchors: Option<&[Anchor]>,
    work: &mut AlignWork,
    control: SearchControl<'_>,
    preread: Option<&[u8]>,
) -> Result<PreparedWindow, AlignStageError> {
    let mut bases = Vec::new();
    match preread {
        Some(read) => bases.extend_from_slice(read),
        None => packed.read(contig as usize, range.clone(), &mut bases)?,
    }
    work.windows += 1;
    work.bases_read += bases.len() as u64;
    let stopped = || control.check().is_err();
    let (dense_bytes, examined) = (config.max_dense_bytes, config.max_examined);
    let anchors = &mut buffers.anchors;
    let (found, anchor_count) = match chains_with_anchors(
        &query.table,
        &bases,
        anchors,
        precomputed_anchors,
        dense_bytes,
        examined,
        &stopped,
    ) {
        // A stop flag stays set and a deadline stays passed, so the check fails again.
        Err(AlignmentError::Stopped) => {
            control.check()?;
            return Err(AlignmentError::Stopped.into());
        }
        found => found?,
    };
    let chains = found.chains;
    work.anchors += anchor_count as u64;
    // K-mers too frequent for anchors, and those of low-complexity runs: their copies are
    // walked along their diagonals.
    let mut dense = match found.dense_above {
        Some(above) => dense_walks(&query.table, &bases, above, config.band, dense_bytes)?,
        None => DenseWalks::default(),
    };
    if let Some(low) = &query.low {
        let more = dense_walks(low, &bases, 0, config.band, dense_bytes)?;
        dense.walks.extend(more.walks);
        if dense.reverse.is_empty() {
            dense.reverse = more.reverse;
        }
    }
    let DenseWalks { walks, reverse } = dense;
    Ok(PreparedWindow {
        start: range.start,
        bases,
        chains,
        walks,
        reverse,
    })
}

/// Sorts spans and merges those that overlap or touch.
pub(super) fn merge_spans(spans: &mut Vec<Range<u64>>) {
    if spans.len() <= 1 {
        return;
    }
    spans.sort_unstable_by_key(|span| (span.start, span.end));
    let mut merged: Vec<Range<u64>> = Vec::with_capacity(spans.len());
    for span in spans.drain(..) {
        match merged.last_mut() {
            Some(last) if span.start <= last.end => last.end = last.end.max(span.end),
            _ => merged.push(span),
        }
    }
    *spans = merged;
}

/// Grows `span` by `step` bases beyond the bases `read` on the sides asked, within a contig of
/// `contig_length` bases. Returns whether it grew.
pub(super) fn widen(
    span: &mut Range<u64>,
    read: &Range<u64>,
    (left, right): (bool, bool),
    step: u64,
    contig_length: u64,
) -> bool {
    let before = span.clone();
    if left {
        span.start = span.start.min(read.start.saturating_sub(step));
    }
    if right {
        span.end = span
            .end
            .max(read.end.saturating_add(step).min(contig_length));
    }
    *span != before
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::align::Strand;
    use crate::index::{BuildOptions, EntryInput, Parameters, Shard, build_shard};
    use crate::test_support::{random_bases, rng};

    /// A shard of one entry with one contig.
    fn shard_of(directory: &std::path::Path, contig: &[u8]) -> Shard {
        let path = directory.join("entry.fa");
        std::fs::write(&path, [b">c\n".as_slice(), contig, b"\n"].concat()).unwrap();
        let options = BuildOptions {
            parameters: Parameters::default(),
            bucket_bits: Some(8),
            threads: 1,
            temporary_directory: directory.to_path_buf(),
            singleton: false,
            sketch_only: false,
            chunks: 1,
        };
        let root = directory.join("shard.jam");
        build_shard(&[EntryInput::from_path(path)], &root, &options).unwrap();
        Shard::open(&root).unwrap()
    }

    /// The window as read; it must not have been proven empty.
    fn read_of(window: RoundWindow) -> PreparedWindow {
        match window {
            RoundWindow::Read(window) => window,
            RoundWindow::Empty(range) => panic!("{range:?} was proven empty"),
        }
    }

    /// The chains and walks of a window, none when it was proven empty.
    fn found(window: &RoundWindow) -> (&[Chain], &[Walk]) {
        window
            .read()
            .map_or((&[], &[]), |read| (&read.chains, &read.walks))
    }

    #[test]
    fn window_read_parts() {
        let directory = tempfile::tempdir().unwrap();
        let contig = [random_bases(&mut rng(7), 3000), vec![b'T'; 200]].concat();
        let shard = shard_of(directory.path(), &contig);
        let packed = shard.packed(0).unwrap();
        let config = AlignStageConfig::default();
        let bases = [&contig[1000..2000], &[b'A'; 100][..]].concat();
        let query = PreparedQuery::new(&bases, false, &config).unwrap();
        let (mut buffers, mut work) = (WindowBuffers::default(), AlignWork::default());
        let mut read = |range: Range<u64>, buffers: &mut WindowBuffers| {
            let control = crate::test_support::no_stop();
            read_of(
                prepare_window(
                    &packed, 0, range, &query, &config, buffers, None, &mut work, control, None,
                    false,
                )
                .unwrap(),
            )
        };
        let copy = read(900..2100, &mut buffers);
        assert_eq!(copy.range(), 900..2100);
        assert_eq!(copy.bases, contig[900..2100]);
        // The copy lies 100 bases inside each end of the window.
        assert!(copy.walks.is_empty());
        // Anchors start at every fourth window position: the last one at 1,084.
        assert_eq!(forward_extent(&copy.chains[0], 1200, 15), (100, 1099));
        assert_eq!(copy.near_edges(15, 200), (true, true));
        assert_eq!(copy.near_edges(15, 50), (false, false));
        let run = read(3000..3200, &mut buffers);
        // The run of T pairs the run of A of the query on the reverse strand only, as walks.
        assert!(!run.walks.is_empty() && run.walks.iter().all(|walk| walk.strand.is_reverse()));
        assert_eq!(run.oriented(&run.walks[0]), vec![b'A'; 200]);
        assert!(run.bytes() >= 400);
        assert_eq!((work.windows, work.bases_read), (2, 1400));
    }

    #[test]
    fn packed_window_parity() {
        let directory = tempfile::tempdir().unwrap();
        let mut contig = random_bases(&mut rng(98), 17_701);
        contig[15_900] = b'N';
        let shard = shard_of(directory.path(), &contig);
        let packed = shard.packed(0).unwrap();
        let config = AlignStageConfig::default();
        let query = PreparedQuery::new(&contig[16_122..17_600], false, &config).unwrap();
        let mut buffers = WindowBuffers::default();
        for start in [15_899, 16_000, 16_001, 16_002, 16_003] {
            let range = start..contig.len() as u64;
            let cached = packed.batch(0, std::iter::once(&range)).unwrap();
            let mut anchors = Vec::new();
            let expected = crate::align::window_chains(
                &query.table,
                &contig[start as usize..],
                &mut anchors,
                config.max_dense_bytes,
                config.max_examined,
                &|| false,
            )
            .unwrap();
            for source in [&packed, &cached] {
                let mut work = AlignWork::default();
                let window = read_of(
                    prepare_window(
                        source,
                        0,
                        range.clone(),
                        &query,
                        &config,
                        &mut buffers,
                        None,
                        &mut work,
                        crate::test_support::no_stop(),
                        None,
                        false,
                    )
                    .unwrap(),
                );
                assert_eq!(window.chains, expected.chains);
                assert_eq!(window.range(), range);
                assert_eq!(work.bases_read, range.end - range.start);
                assert_eq!(buffers.anchors, anchors);
                assert_eq!(work.anchors, anchors.len() as u64);
            }
        }
    }

    #[test]
    fn low_complexity_walks_skipped() {
        let directory = tempfile::tempdir().unwrap();
        let contig = [random_bases(&mut rng(7), 3000), vec![b'T'; 200]].concat();
        let shard = shard_of(directory.path(), &contig);
        let packed = shard.packed(0).unwrap();
        let config = AlignStageConfig::default();
        let bases = [&contig[1000..2000], &[b'A'; 100][..]].concat();
        let kept = PreparedQuery::new(&bases, false, &config).unwrap();
        let mut skipped = PreparedQuery::new(&bases, false, &config).unwrap();
        skipped.skip_low_complexity_walks();
        let read = |range: Range<u64>, query: &PreparedQuery| {
            let (buffers, work) = (&mut WindowBuffers::default(), &mut AlignWork::default());
            let control = crate::test_support::no_stop();
            prepare_window(
                &packed, 0, range, query, &config, buffers, None, work, control, None, false,
            )
            .unwrap()
        };
        // The run of T has only anchors of low-complexity k-mers: walks with the table, none
        // without it.
        let (with, without) = (read(3000..3200, &kept), read(3000..3200, &skipped));
        let (with, without) = (found(&with), found(&without));
        assert!(with.0.is_empty() && without.0.is_empty());
        assert!(!with.1.is_empty() && without.1.is_empty());
        // A window of ordinary k-mers is read the same both ways.
        let (with, without) = (read(900..2100, &kept), read(900..2100, &skipped));
        assert_eq!(found(&with), found(&without));
        assert!(!found(&with).0.is_empty() && found(&with).1.is_empty());
    }

    #[test]
    fn touching_spans_merge() {
        let mut spans = vec![30..40, 0..10, 5..20, 20..25, 50..60];
        merge_spans(&mut spans);
        assert_eq!(spans, [0..25, 30..40, 50..60]);
    }

    /// A contig of three frames with copies of `query` parts and runs of single bases.
    fn planted_contig(query: &[u8]) -> Vec<u8> {
        let frame = 16_368;
        let mut contig = random_bases(&mut rng(0x5e7), 2 * frame + 3_000);
        let copies = [
            (100, query[..300].to_vec()),
            (frame - 150, query[400..700].to_vec()),
            (9_000, crate::seeds::reverse_complement(&query[900..1_100])),
            (11_000, query[1_200..1_218].to_vec()),
            (13_000, vec![b'T'; 120]),
            (2 * frame - 7, vec![b'A'; 90]),
        ];
        for (at, bases) in copies {
            contig[at..at + bases.len()].copy_from_slice(&bases);
        }
        contig
    }

    #[test]
    fn packed_proofs_parity() {
        // Windows proven empty count, charge and range as when read, from mapped and resident
        // frames, at every start lane and across frames; windows with chains or walks are read.
        let directory = tempfile::tempdir().unwrap();
        let mut random = rng(0x5e8);
        let long = [random_bases(&mut random, 1_500), vec![b'A'; 80]].concat();
        let contig = planted_contig(&long);
        let shard = shard_of(directory.path(), &contig);
        let packed = shard.packed(0).unwrap();
        let config = AlignStageConfig::default();
        let mut queries = vec![
            PreparedQuery::new(&long, false, &config).unwrap(),
            PreparedQuery::new(&long[..600], false, &config).unwrap(),
        ];
        let mut skipped = PreparedQuery::new(&long, false, &config).unwrap();
        skipped.skip_low_complexity_walks();
        queries.push(skipped);
        assert!(queries[0].low.is_some());
        let mut ranges = Vec::new();
        for point in [0u64, 100, 9_000, 11_000, 13_000, 16_368, 32_729, 32_736] {
            for lane in 0..4 {
                for length in [15, 120, 806, 2_400, 17_000] {
                    let start = (point + lane).saturating_sub(40);
                    ranges.push(start..(start + length).min(contig.len() as u64));
                }
            }
        }
        let (mut empty, mut read) = (0, 0);
        with_proofs(|| {
            for query in &queries {
                for range in &ranges {
                    let batch = packed.batch(0, std::iter::once(range)).unwrap();
                    for source in [&packed, &batch] {
                        let prepare = |preread: Option<&[u8]>| {
                            let (mut buffers, mut work) =
                                (WindowBuffers::default(), AlignWork::default());
                            let control = crate::test_support::no_stop();
                            let (window, buffers) = (range.clone(), &mut buffers);
                            let prepared = prepare_window(
                                source, 0, window, query, &config, buffers, None, &mut work,
                                control, preread, false,
                            );
                            (prepared.unwrap(), work)
                        };
                        let bases = &contig[range.start as usize..range.end as usize];
                        let (window, work) = prepare(None);
                        let (expected, expected_work) = prepare(Some(bases));
                        assert_eq!(window.range(), expected.range());
                        assert_eq!(window.bytes(), expected.bytes(), "{range:?}");
                        assert_eq!(work, expected_work, "{range:?}");
                        assert_eq!(found(&window), found(&expected), "{range:?}");
                        match window {
                            RoundWindow::Empty(_) => empty += 1,
                            RoundWindow::Read(_) => read += 1,
                        }
                    }
                }
            }
        });
        assert!(empty > 200 && read > 200, "{empty} proven, {read} read");
    }

    #[test]
    fn damaged_frame_fails() {
        // A flipped bit in the second frame fails a window there, with and without proofs; a
        // window of the intact first frame is still proven empty.
        let directory = tempfile::tempdir().unwrap();
        let contig = random_bases(&mut rng(0x5e9), 40_000);
        let shard = shard_of(directory.path(), &contig);
        drop(shard);
        let frame = 16_368;
        let mut pattern = vec![0u8; 16];
        for (at, &base) in contig[frame..frame + 64].iter().enumerate() {
            let code = crate::seeds::base_code(base).unwrap();
            pattern[at / 4] |= code << (2 * (at % 4));
        }
        let damaged = std::fs::read_dir(directory.path())
            .unwrap()
            .find_map(|file| {
                let path = file.unwrap().path();
                let mut bytes = std::fs::read(&path).ok()?;
                let at = bytes.windows(16).position(|bytes| bytes == pattern)?;
                bytes[at + 8] ^= 4;
                std::fs::write(&path, bytes).unwrap();
                Some(path)
            });
        assert!(damaged.is_some());
        let shard = Shard::open(&directory.path().join("shard.jam")).unwrap();
        let packed = shard.packed(0).unwrap();
        let config = AlignStageConfig::default();
        let query = PreparedQuery::new(&random_bases(&mut rng(0x5ea), 900), false, &config);
        let query = query.unwrap();
        let prepare = |range: Range<u64>| {
            let (mut buffers, mut work) = (WindowBuffers::default(), AlignWork::default());
            let control = crate::test_support::no_stop();
            let buffers = &mut buffers;
            prepare_window(
                &packed, 0, range, &query, &config, buffers, None, &mut work, control, None, false,
            )
        };
        let intact = with_proofs(|| prepare(100..900).unwrap());
        assert!(matches!(intact, RoundWindow::Empty(_)));
        let (with, without) = with_and_without(|| prepare(17_000..17_800).err());
        for error in [with, without] {
            assert!(
                matches!(
                    error,
                    Some(AlignStageError::Index(crate::index::IndexError::Checksum(
                        _
                    )))
                ),
                "{error:?}"
            );
        }
    }

    /// A gate tries every lent window while at least half are proven, then one in `PROBE`, and
    /// opens again once probes hold; halving keeps its counts bounded.
    #[test]
    fn gate_follows_proofs() {
        let mut gate = LendGate::default();
        for _ in 0..WARMUP {
            assert!(gate.open());
            gate.record(false);
        }
        let tried = (0..10 * PROBE).filter(|_| gate.open()).count();
        assert_eq!(tried as u32, 10);
        for _ in 0..2 * WARMUP {
            gate.record(true);
        }
        assert!((0..PROBE).all(|_| gate.open()));
        for _ in 0..4 * DECAY {
            gate.record(true);
        }
        assert!(gate.tries < DECAY && gate.open());
    }

    #[test]
    fn spans_widen_once() {
        let read = 100..200;
        let mut span = read.clone();
        assert!(widen(&mut span, &read, (true, false), 64, 1000));
        assert_eq!(span, 36..200);
        // A second request in the same round does not grow it again.
        assert!(!widen(&mut span, &read, (true, false), 64, 1000));
        assert!(widen(&mut span, &read, (true, true), 1000, 1000));
        assert_eq!(span, 0..1000);
        assert!(!widen(&mut span, &read, (true, true), 1000, 1000));
    }

    #[test]
    fn reverse_walks_read() {
        let walk = Walk {
            strand: Strand::Reverse,
            contig: 10,
            query: 0,
            length: 30,
        };
        assert_eq!(walk_extent(&walk, 100), (60, 90));
        let forward = Walk {
            strand: Strand::Forward,
            ..walk
        };
        assert_eq!(walk_extent(&forward, 100), (10, 40));
    }
}
