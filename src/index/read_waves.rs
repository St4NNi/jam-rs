//! Read-ahead of clusters and slot packs for the windows of a search: the directory pages, then
//! the slices, then the tiles that these copy, each wave in batches of joined reads per file.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::delta::{ClusterSequence, LitTiles};
use super::scratch::{use_mmap, with_bytes};
use crate::storage::{ReadAt, lock, will_need_ranges};
use rayon::prelude::*;
use std::ops::Range;
use std::sync::{Arc, Mutex};

/// Bytes and joined reads of one batch of a source that does not map its file. Each thread holds
/// one, and a few threads keep all readers of a network file system busy.
const WAVE_BYTES: usize = 2 << 20;
const WAVE_READS: usize = 16;
/// Bytes between two blocks up to which one read takes both. Blocks of a wave are small and many
/// reads run at once, so wider gaps would mostly fetch bytes that nothing needs.
const WAVE_GAP: u64 = 8 << 10;

/// An open cluster or slot pack, where it starts in its sequence file, and the windows of its
/// entries or slots that a search reads next.
pub(super) struct PackReads {
    pub pack: Arc<ClusterSequence>,
    pub base: u64,
    pub requests: Vec<(usize, Range<u64>)>,
}

/// A stored block of a wave: its place in the file, and what its bytes are.
type Job<T> = (Range<u64>, T);

/// Decodes the directory pages that `packs` lack into their caches, up to about `budget` decoded
/// bytes. Like the other waves it leaves what it cannot read to the reads that need it.
pub(super) fn warm_pages(source: &dyn ReadAt, packs: &[PackReads], budget: usize) {
    let mut room = budget;
    let mut jobs = Vec::new();
    for (at, reads) in packs.iter().enumerate() {
        for (page, range) in reads.pack.missing_pages(&reads.requests) {
            if take(&mut room, &range, 4 << 10) {
                jobs.push((shift(reads, range), (at, page)));
            }
        }
    }
    read_wave(source, jobs, |&(at, page), bytes| {
        packs[at].pack.install_page(page, bytes)
    });
}

/// Decodes the slices of the windows of `packs`, then the tiles that these copy, each block once
/// for all windows that share it, and asks for the raw tiles that local reads borrow. With `keep`
/// literal tiles stay in the cache; else they are returned for the reader that asked.
pub(super) fn warm_blocks(
    source: &dyn ReadAt,
    packs: &[PackReads],
    (budget, keep): (usize, bool),
) -> LitTiles {
    let mut room = budget;
    let mut jobs = Vec::new();
    for (at, reads) in packs.iter().enumerate() {
        for (tile, group, page, range) in reads.pack.missing_slices(&reads.requests) {
            if take(&mut room, &range, 2 << 10) {
                jobs.push((shift(reads, range), (at, tile, group, page)));
            }
        }
    }
    read_wave(source, jobs, |&(at, tile, group, page), bytes| {
        packs[at].pack.install_slice((tile, group), page, bytes);
    });
    let mut room = budget;
    let (mut jobs, mut lent) = (Vec::new(), Vec::new());
    for (at, reads) in packs.iter().enumerate() {
        for read in reads.pack.needed_tiles(&reads.requests) {
            let range = shift(reads, read.range.clone());
            // A local read takes a raw tile from the file, and a literal tile that one window
            // needs is decoded there.
            if read.lent || (reads.pack.is_local() && read.literal && read.windows < 2) {
                lent.push((range.start, range.end));
            } else if take(&mut room, &read.range, 8 << 10) {
                jobs.push((range, (at, read.literal, read.tile)));
            }
        }
    }
    will_need_ranges(source, &mut lent);
    let literals = Mutex::new(LitTiles::default());
    read_wave(source, jobs, |&(at, literal, tile), bytes| {
        let pack = &packs[at].pack;
        if let Some(codes) = pack.install_tile((literal, tile), bytes, keep) {
            lock(&literals).insert((pack.id(), tile), codes);
        }
    });
    literals.into_inner().unwrap_or_else(|e| e.into_inner())
}

/// Takes twice the stored bytes of `range`, at least `least`, from `room` for a decoded block.
fn take(room: &mut usize, range: &Range<u64>, least: usize) -> bool {
    let bytes = ((range.end - range.start) as usize)
        .saturating_mul(2)
        .max(least);
    match room.checked_sub(bytes) {
        Some(left) => {
            *room = left;
            true
        }
        None => false,
    }
}

/// `range` of a pack as a range of its sequence file.
fn shift(reads: &PackReads, range: Range<u64>) -> Range<u64> {
    reads.base + range.start..reads.base + range.end
}

/// Gives the bytes of each job to `visit` on all threads. The kernel is advised of all ranges of a
/// mapped file at once. Any other source is read in joined ranges, a batch at a time, as advice
/// alone may be dropped on a network file system, and each block would then wait on its own.
fn read_wave<T: Sync>(
    source: &dyn ReadAt,
    mut jobs: Vec<Job<T>>,
    visit: impl Fn(&T, &[u8]) + Sync,
) {
    jobs.sort_unstable_by_key(|(range, _)| range.start);
    if use_mmap(source) {
        let mut ranges: Vec<(u64, u64)> =
            (jobs.iter().map(|(range, _)| (range.start, range.end))).collect();
        will_need_ranges(source, &mut ranges);
        jobs.par_iter().for_each(|(range, item)| {
            let _ = with_bytes(source, range.clone(), &[], |bytes| {
                visit(item, bytes);
                Ok(())
            });
        });
        return;
    }
    let limits = (WAVE_GAP, source.read_cost().join_limit(), WAVE_BYTES);
    read_coalesced(source, &jobs, limits, visit);
}

/// Reads offset-sorted `jobs` in `read_ranges_at` batches of up to `most` bytes, joining those
/// within `gap` of each other into reads of up to `limit` bytes. Each thread visits its batch as
/// soon as it arrives, while the readers of the source go on with those of other threads.
fn read_coalesced<T: Sync>(
    source: &dyn ReadAt,
    jobs: &[Job<T>],
    limits: (u64, u64, usize),
    visit: impl Fn(&T, &[u8]) + Sync,
) {
    let (mut batches, mut left) = (Vec::new(), jobs);
    while let Some(batch) = Batch::of(left, limits) {
        left = &left[batch.jobs.len()..];
        batches.push(batch);
    }
    // Advice of the same ranges lets the kernel fetch more at once than there are readers. Where
    // it drops some under memory pressure, the batches still bring them in joined reads.
    if source.kernel_advice() {
        for (read, ..) in batches.iter().flat_map(|batch| &batch.reads) {
            source.will_need(read.start, read.end - read.start);
        }
    }
    (batches.into_par_iter()).for_each(|batch| batch.read(source).visit(&visit));
}

/// Jobs that one batch of joined reads brings.
struct Batch<'a, T> {
    jobs: &'a [Job<T>],
    /// Each joined read with its bytes and the end of its jobs.
    reads: Vec<(Range<u64>, Vec<u8>, usize)>,
}

impl<'a, T: Sync> Batch<'a, T> {
    /// The first of the offset-sorted `jobs` that one batch takes, not read yet.
    fn of(jobs: &'a [Job<T>], (gap, limit, most): (u64, u64, usize)) -> Option<Self> {
        let mut reads: Vec<(Range<u64>, Vec<u8>, usize)> = Vec::new();
        let (mut bytes, mut count) = (0usize, 0usize);
        for (range, _) in jobs {
            let joins = reads.last().is_some_and(|(read, ..)| {
                range.start <= read.end.saturating_add(gap)
                    && range.end.max(read.end) - read.start <= limit
            });
            let end = reads.last().filter(|_| joins).map(|(read, ..)| read.end);
            let more = range.end.saturating_sub(end.unwrap_or(range.start)) as usize;
            let full = bytes + more > most || (!joins && reads.len() >= WAVE_READS);
            if count > 0 && full {
                break;
            }
            (bytes, count) = (bytes + more, count + 1);
            match reads.last_mut().filter(|_| joins) {
                Some((read, _, last)) => (read.end, *last) = (read.end.max(range.end), count),
                None => reads.push((range.clone(), Vec::new(), count)),
            }
        }
        (count > 0).then(|| Self {
            jobs: &jobs[..count],
            reads,
        })
    }

    /// Reads the bytes of the batch; after an error it holds none.
    fn read(mut self, source: &dyn ReadAt) -> Self {
        let mut ranges: Vec<(u64, &mut [u8])> = (self.reads.iter_mut())
            .map(|(read, bytes, _)| {
                bytes.resize((read.end - read.start) as usize, 0);
                (read.start, bytes.as_mut_slice())
            })
            .collect();
        if source.read_ranges_at(&mut ranges).is_err() {
            self.reads.clear();
        }
        self
    }

    /// Gives the bytes of each job to `visit`.
    fn visit(&self, visit: &impl Fn(&T, &[u8])) {
        let mut first = 0;
        for (read, bytes, end) in &self.reads {
            for (range, item) in &self.jobs[first..*end] {
                let at = (range.start - read.start) as usize..(range.end - read.start) as usize;
                visit(item, &bytes[at]);
            }
            first = *end;
        }
    }
}
