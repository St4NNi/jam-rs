//! Reading one alignment window and finding its chains and dense walks.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::{AlignStageConfig, AlignStageError, AlignWork, PreparedQuery, SearchControl};
use crate::align::{
    AlignmentError, Anchor, Chain, DenseWalks, Walk, chains_with_anchors, dense_walks,
    find_packed_anchors, forward_extent,
};
use crate::index::{BLOCK_BYTES, PackedSequence, PackedSpan};
use std::mem::size_of;
use std::ops::Range;

/// Buffers of window reads, kept across rounds and entries.
#[derive(Default)]
pub(super) struct WindowBuffers {
    anchors: Vec<Anchor>,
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

/// Reads bases `range` of a contig and finds their chains and dense walks.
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
) -> Result<PreparedWindow, AlignStageError> {
    let mut bases = Vec::new();
    packed.read(contig as usize, range.clone(), &mut bases)?;
    work.windows += 1;
    work.bases_read += bases.len() as u64;
    let stopped = || control.check().is_err();
    let (dense_bytes, examined) = (config.max_dense_bytes, config.max_examined);
    let anchors = &mut buffers.anchors;
    let scan_packed = |anchors: &mut Vec<Anchor>, above, expected| {
        if precomputed_anchors.is_some() || query.table.circular() || query.table.is_periodic() {
            return false;
        }
        // The window read checked each block. Exclude its trailing CRC from the scanner.
        packed
            .with_packed(contig as usize, range.clone(), |offset, span| {
                let chunks: Vec<_> = match &span {
                    PackedSpan::Mapped(bytes) => bytes
                        .chunks(BLOCK_BYTES as usize)
                        .map(|block| &block[..block.len() - 4])
                        .collect(),
                    PackedSpan::Cached(blocks) => blocks
                        .iter()
                        .map(|block| &block[..block.len() - 4])
                        .collect(),
                };
                find_packed_anchors(
                    &query.table,
                    &chunks,
                    offset as usize,
                    bases.len(),
                    anchors,
                    above,
                    expected,
                );
            })
            .is_some()
    };
    let (found, anchor_count) = match chains_with_anchors(
        &query.table,
        &bases,
        anchors,
        precomputed_anchors,
        scan_packed,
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
            prepare_window(
                &packed, 0, range, &query, &config, buffers, None, &mut work, control,
            )
            .unwrap()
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
                let window = prepare_window(
                    source,
                    0,
                    range.clone(),
                    &query,
                    &config,
                    &mut buffers,
                    None,
                    &mut work,
                    crate::test_support::no_stop(),
                )
                .unwrap();
                assert_eq!(window.chains, expected.chains);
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
                &packed, 0, range, query, &config, buffers, None, work, control,
            )
            .unwrap()
        };
        // The run of T has only anchors of low-complexity k-mers: walks with the table, none
        // without it.
        let (with, without) = (read(3000..3200, &kept), read(3000..3200, &skipped));
        assert!(with.chains.is_empty() && without.chains.is_empty());
        assert!(!with.walks.is_empty() && without.walks.is_empty());
        // A window of ordinary k-mers is read the same both ways.
        let (with, without) = (read(900..2100, &kept), read(900..2100, &skipped));
        assert_eq!(with.chains, without.chains);
        assert_eq!(with.walks, without.walks);
        assert!(!with.chains.is_empty() && with.walks.is_empty());
    }

    #[test]
    fn touching_spans_merge() {
        let mut spans = vec![30..40, 0..10, 5..20, 20..25, 50..60];
        merge_spans(&mut spans);
        assert_eq!(spans, [0..25, 30..40, 50..60]);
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
