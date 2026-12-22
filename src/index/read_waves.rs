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

/// Bytes and joined reads of one wave of a source that does not map its file. The source reads
/// them side by side, so one wave at a time keeps a network file system busy.
const WAVE_BYTES: usize = 8 << 20;
const WAVE_READS: usize = 256;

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
/// mapped file at once; any other source is read in waves of joined ranges.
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
    let cost = source.read_cost();
    let limits = (cost.join_gap(), cost.join_limit(), WAVE_BYTES);
    let mut left = jobs.as_slice();
    while let Some(wave) = Wave::of(left, limits) {
        left = &left[wave.jobs.len()..];
        wave.read(source).visit(&visit);
    }
}

/// Jobs that one `read_ranges_at` of joined reads brings.
struct Wave<'a, T> {
    jobs: &'a [Job<T>],
    /// Each joined read with its bytes and its jobs.
    reads: Vec<(Range<u64>, Vec<u8>, Range<usize>)>,
}

impl<'a, T: Sync> Wave<'a, T> {
    /// The first of the offset-sorted `jobs`, up to `most` bytes, not read yet: those within `gap`
    /// of each other join into reads of up to `limit` bytes.
    fn of(jobs: &'a [Job<T>], (gap, limit, most): (u64, u64, usize)) -> Option<Self> {
        let mut reads: Vec<(Range<u64>, Vec<u8>, Range<usize>)> = Vec::new();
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
            match reads.last_mut().filter(|_| joins) {
                Some((read, _, held)) => {
                    (read.end, held.end) = (read.end.max(range.end), count + 1);
                }
                None => reads.push((range.clone(), Vec::new(), count..count + 1)),
            }
            (bytes, count) = (bytes + more, count + 1);
        }
        (count > 0).then(|| Self {
            jobs: &jobs[..count],
            reads,
        })
    }

    /// Reads the bytes of the wave; after an error it holds none.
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

    /// Gives the bytes of each job to `visit` on all threads.
    fn visit(&self, visit: &(impl Fn(&T, &[u8]) + Sync)) {
        self.reads.par_iter().for_each(|(read, bytes, held)| {
            for (range, item) in &self.jobs[held.clone()] {
                let at = (range.start - read.start) as usize..(range.end - read.start) as usize;
                visit(item, &bytes[at]);
            }
        });
    }
}
