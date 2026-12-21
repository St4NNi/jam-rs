//! Read-ahead of clusters and slot packs for the windows of a search: the directory pages, then
//! the slices, then the tiles that these copy, each wave in one batch of reads per file.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::delta::{ClusterSequence, LitTiles};
use super::scratch::{use_mmap, with_bytes};
use crate::storage::{ReadAt, lock, will_need_ranges};
use rayon::prelude::*;
use std::ops::Range;
use std::sync::{Arc, Mutex};

/// Bytes read at once by one wave of a source that does not map its file.
const WAVE_BYTES: usize = 16 << 20;
/// Most joined reads of one batch.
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

/// Gives the bytes of each job to `visit` on all threads. A file that the kernel reads ahead is
/// advised of all of them at once; another one is read in joined ranges, a batch at a time.
fn read_wave<T: Sync>(
    source: &dyn ReadAt,
    mut jobs: Vec<Job<T>>,
    visit: impl Fn(&T, &[u8]) + Sync,
) {
    jobs.sort_unstable_by_key(|(range, _)| range.start);
    if use_mmap(source) || source.kernel_advice() {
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
    read_coalesced(source, &jobs, limits, visit);
}

/// Reads offset-sorted `jobs` in `read_ranges_at` batches of up to `most` bytes, joining those
/// within `gap` of each other into reads of up to `limit` bytes, and visits each batch in parallel.
fn read_coalesced<T: Sync>(
    source: &dyn ReadAt,
    jobs: &[Job<T>],
    (gap, limit, most): (u64, u64, usize),
    visit: impl Fn(&T, &[u8]) + Sync,
) {
    let mut left = jobs;
    while !left.is_empty() {
        // Joined reads: their file range and how many jobs they hold.
        let mut joined: Vec<(Range<u64>, usize)> = Vec::new();
        let (mut bytes, mut count) = (0usize, 0usize);
        for (range, _) in left {
            let joins = joined.last().is_some_and(|(read, _)| {
                range.start <= read.end.saturating_add(gap)
                    && range.end.max(read.end) - read.start <= limit
            });
            let end = joined.last().filter(|_| joins).map(|(read, _)| read.end);
            let more = range.end.saturating_sub(end.unwrap_or(range.start)) as usize;
            let full = bytes + more > most || (!joins && joined.len() >= WAVE_READS);
            if count > 0 && full {
                break;
            }
            match joined.last_mut().filter(|_| joins) {
                Some((read, jobs)) => (read.end, *jobs) = (read.end.max(range.end), *jobs + 1),
                None => joined.push((range.clone(), 1)),
            }
            (bytes, count) = (bytes + more, count + 1);
        }
        let mut buffers: Vec<Vec<u8>> = (joined.iter())
            .map(|(read, _)| vec![0; (read.end - read.start) as usize])
            .collect();
        let mut reads: Vec<(u64, &mut [u8])> = (joined.iter().zip(&mut buffers))
            .map(|((read, _), buffer)| (read.start, buffer.as_mut_slice()))
            .collect();
        let read = source.read_ranges_at(&mut reads);
        let (batch, rest) = left.split_at(count);
        left = rest;
        if read.is_err() {
            continue;
        }
        // The end of the jobs of each joined read in the batch.
        let ends = joined.iter().scan(0, |end, (_, jobs)| {
            *end += jobs;
            Some(*end)
        });
        let ends: Vec<usize> = ends.collect();
        (joined.par_iter().zip(&buffers).zip(&ends)).for_each(|(((read, jobs), buffer), &end)| {
            for (range, item) in &batch[end - jobs..end] {
                let at = (range.start - read.start) as usize..(range.end - read.start) as usize;
                visit(item, &buffer[at]);
            }
        });
    }
}
