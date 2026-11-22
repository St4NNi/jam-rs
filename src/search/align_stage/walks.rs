//! Aligning the dense walks of one window: copies in dense repeats and low-complexity runs.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::contig::{ContigJob, WindowOutput};
use super::paths::{AlignedPath, PathIndex};
use super::place::query_room;
use super::window::PreparedWindow;
use super::{AlignStageError, AlignStageWorkspace, Limit, WindowWorkspace};
use crate::align::{
    Alignment, AlignmentError, DenseResults, DenseWalk, EditCounts, EditOperation, JoinContext,
    JoinLimits, JoinScratch, KernelInput, Walk, align_dense_walk, gap_continuation, holds_walk,
    long_enough, walk_alignment,
};
use crate::decide::Fragment;
use crate::seeds::base_code;
use rayon::prelude::*;
use std::cmp::Reverse;

/// Walks shorter than this, or than the rule's fragment minimum when it is larger, are tried for
/// joins with their neighbours. A join counts from the rule's fragment minimum.
const SHORT_WALK_LENGTH: u64 = 100;

/// Short walks of a window from which their joins are computed ahead on all threads.
const JOINS_AHEAD_FROM: usize = 512;

/// Short walks per thread in one block of joins computed ahead, and maximum walks in one task.
const JOINS_PER_THREAD: usize = 1_024;
const JOINS_PER_TASK: usize = 64;

/// Walks of a window from which the kernel results of their gapped alignments are computed
/// ahead on all threads.
const WALKS_AHEAD_FROM: usize = 512;

/// Walks per thread in one block of kernel results computed ahead, and maximum walks in one task.
const WALKS_PER_THREAD: usize = 1_024;
const WALKS_PER_TASK: usize = 128;

/// Whether results are computed ahead: 0 by the size of the window, 1 always, 2 never.
#[cfg(test)]
pub(crate) static AHEAD: std::sync::atomic::AtomicU8 = std::sync::atomic::AtomicU8::new(0);

/// Results computed ahead, for tests.
#[cfg(test)]
pub(crate) static COMPUTED_AHEAD: std::sync::atomic::AtomicU64 =
    std::sync::atomic::AtomicU64::new(0);

/// Whether test hooks disable indexed lookups so tests can compare against full scans.
#[inline(always)]
fn same_off() -> bool {
    #[cfg(test)]
    {
        crate::align::SAME_OFF.load(std::sync::atomic::Ordering::Relaxed)
    }
    #[cfg(not(test))]
    {
        false
    }
}

/// Whether the results of `items` items of a window are computed ahead on the threads of the
/// current pool: from `from` items, when the pool has several threads.
fn ahead(items: usize, from: usize) -> bool {
    #[cfg(test)]
    match AHEAD.load(std::sync::atomic::Ordering::Relaxed) {
        1 => return true,
        2 => return false,
        _ => {}
    }
    items >= from && rayon::current_num_threads() > 1
}

/// Aligns the walks of `window`: every long walk is an ungapped fragment, and long walks with
/// changes are also aligned with gaps (kept once per copy). Short walks are joined later, by
/// `join_short_walks`.
pub(super) fn align_walks(
    job: &ContigJob<'_>,
    window: &PreparedWindow,
    output: &mut WindowOutput,
    workspace: &mut WindowWorkspace,
    pool: &AlignStageWorkspace,
) -> Result<(), AlignStageError> {
    if window.walks.is_empty() {
        return Ok(());
    }
    let gapped = walk_fragments(job, window, output, workspace, pool)?;
    keep_gapped(job, window, output, gapped)
}

/// Keeps the ungapped fragment of every long walk that no earlier alignment covers, and returns
/// the gapped alignments of walks that ask for one, with the walk index. In a window with many
/// walks, the kernel results of each block of walks are computed ahead on all threads, with the
/// buffers of `pool`.
fn walk_fragments(
    job: &ContigJob<'_>,
    window: &PreparedWindow,
    output: &mut WindowOutput,
    workspace: &mut WindowWorkspace,
    pool: &AlignStageWorkspace,
) -> Result<Vec<(Alignment, usize)>, AlignStageError> {
    let (query, config) = (job.query, job.config);
    let compute = ahead(window.walks.len(), WALKS_AHEAD_FROM);
    let mut results = if compute {
        DenseResults::with_shared_cache()
    } else {
        DenseResults::default()
    };
    let mut gapped = Vec::new();
    let block = WALKS_PER_THREAD * rayon::current_num_threads();
    for (index, walk) in window.walks.iter().enumerate() {
        job.control.check()?;
        if compute && index % block == 0 {
            let walks = index..(index + block).min(window.walks.len());
            let made = kernels_ahead(job, window, walks, &output.paths, &results, pool);
            results.set_ahead(made);
        }
        // A walk shorter than a chain is only joined. A gapped alignment around it would fill
        // a box of millions of cells, mostly to find a few dozen matching bases.
        if !long_enough(walk, &query.table) {
            continue;
        }
        if output
            .paths
            .covers_walk(walk, query.length(), query.circular())
        {
            output.work.redundant_chains += 1;
            continue;
        }
        output.work.chains += 1;
        output.work.alignments += 1;
        let oriented = window.oriented(walk);
        let alignment = walk_alignment(walk, oriented, window.start, &query.table, config.band)?;
        let walked = WalkAlignment {
            walk,
            later: &window.walks[index + 1..],
            alignment: &alignment,
        };
        if let Some(joined) =
            gapped_alignment(job, window, output, workspace, walked, &mut results)?
        {
            gapped.push((joined, index));
        }
        let room = walk_room(walk, job);
        if output.keep_or_widen(job, window, alignment, room)? {
            output.paths.add_walk(walk);
        }
    }
    Ok(gapped)
}

/// The kernel results that the gapped alignments of the walks `range` of `window` may need,
/// computed on all threads. Each task runs the steps of `walk_fragments` that lead to a kernel
/// over a run of walks, with its own buffers and box results sharing the window's concurrent
/// identical-box cache in `shared`, and skips the walks that `paths` or its own alignments cover.
fn kernels_ahead(
    job: &ContigJob<'_>,
    window: &PreparedWindow,
    range: std::ops::Range<usize>,
    paths: &PathIndex,
    shared: &DenseResults,
    pool: &AlignStageWorkspace,
) -> Vec<(KernelInput, Option<Alignment>)> {
    let (query, config) = (job.query, job.config);
    let (length, circular) = (query.length(), query.circular());
    let band = i64::from(config.band.max_band());
    let walks: Vec<usize> = range.collect();
    let run = |task: &[usize], buffers: &mut WindowWorkspace| {
        let (mut results, mut own) = (shared.keeping_made_sharing(), PathIndex::default());
        for &index in task {
            let walk = &window.walks[index];
            let covered = |paths: &PathIndex| paths.covers_walk(walk, length, circular);
            if job.control.check().is_err() {
                break;
            }
            if !long_enough(walk, &query.table) || covered(paths) || covered(&own) {
                continue;
            }
            let oriented = window.oriented(walk);
            let ungapped = walk_alignment(walk, oriented, window.start, &query.table, config.band);
            let Ok(alignment) = ungapped else {
                continue;
            };
            let walked = WalkAlignment {
                walk,
                later: &window.walks[index + 1..],
                alignment: &alignment,
            };
            let (table, probe) = (&query.table, &mut buffers.probe);
            let asks = mismatched(walked, oriented, query.bases())
                || (u64::from(walk.length) < length
                    && gap_continuation(walk, oriented, table, config.band, probe)
                        .unwrap_or(false));
            let around = |paths: &PathIndex| paths.aligned_around(walk, band, length, circular);
            if asks && !around(paths) && !around(&own) {
                let input = DenseWalk {
                    walk,
                    later: walked.later,
                    window: &window.bases,
                    offset: window.start,
                    table: &query.table,
                };
                let alignment = &mut buffers.alignment;
                if let Ok(Some(joined)) =
                    align_dense_walk(input, config.band, alignment, &mut results)
                {
                    own.add(&AlignedPath::of(
                        &joined,
                        window.bases.len() as u64,
                        window.start,
                    ));
                }
            }
            own.add_walk(walk);
        }
        results.take_made()
    };
    let task_size = (walks.len() / (rayon::current_num_threads() * 4)).clamp(16, WALKS_PER_TASK);
    let tasks: Vec<Vec<_>> = walks
        .par_chunks(task_size)
        .map(|task| pool.lend(|buffers| run(task, buffers)))
        .collect();
    #[cfg(test)]
    COMPUTED_AHEAD.fetch_add(
        tasks.iter().map(Vec::len).sum::<usize>() as u64,
        std::sync::atomic::Ordering::Relaxed,
    );
    tasks.into_iter().flatten().collect()
}

/// A walk, the walks of its window after it, and its ungapped alignment.
#[derive(Clone, Copy)]
struct WalkAlignment<'a> {
    walk: &'a Walk,
    later: &'a [Walk],
    alignment: &'a Alignment,
}

/// Whether the query has bases before and after a walk.
fn walk_room(walk: &Walk, job: &ContigJob<'_>) -> (bool, bool) {
    let (length, span) = (job.query.length(), u64::from(walk.length));
    if job.query.circular() {
        (span < length, span < length)
    } else {
        let start = u64::from(walk.query);
        (start > 0, start + span < length)
    }
}

/// Whether the ungapped alignment of a walk has a substitution of two real bases, or a run of
/// several substitutions. A single substitution against another byte (such as an IUPAC code)
/// keeps its compact ungapped path.
fn mismatched(walked: WalkAlignment<'_>, oriented: &[u8], query: &[u8]) -> bool {
    let walk = walked.walk;
    let mut at = 0usize;
    walked.alignment.runs.iter().any(|run| {
        let from = at;
        let run_length = run.length();
        at += run_length as usize;
        run.operation() == EditOperation::Substitution
            && (run_length > 1
                || (from..at).any(|at| {
                    base_code(oriented[walk.contig as usize + at]).is_some()
                        && base_code(query[(walk.query as usize + at) % query.len()]).is_some()
                }))
    })
}

/// The gapped alignment around a walk that differs from the query, or whose end can reach a
/// conserved block on another diagonal. `None` when the walk asks for none, kernel alignments
/// already pair it, the alignment has no gap or scores below the walk, or it widens the window.
fn gapped_alignment(
    job: &ContigJob<'_>,
    window: &PreparedWindow,
    output: &mut WindowOutput,
    workspace: &mut WindowWorkspace,
    walked: WalkAlignment<'_>,
    results: &mut DenseResults,
) -> Result<Option<Alignment>, AlignStageError> {
    let (query, config) = (job.query, job.config);
    let walk = walked.walk;
    let oriented = window.oriented(walk);
    let asks = mismatched(walked, oriented, query.bases())
        || (u64::from(walk.length) < query.length()
            && gap_continuation(
                walk,
                oriented,
                &query.table,
                config.band,
                &mut workspace.probe,
            )?);
    let band = i64::from(config.band.max_band());
    if !asks
        || output
            .paths
            .aligned_around(walk, band, query.length(), query.circular())
    {
        return Ok(None);
    }
    let input = DenseWalk {
        walk,
        later: walked.later,
        window: &window.bases,
        offset: window.start,
        table: &query.table,
    };
    let aligned = align_dense_walk(input, config.band, &mut workspace.alignment, results)?;
    let Some(joined) = aligned else {
        return Ok(None);
    };
    let counts = joined.counts();
    if counts.insertions + counts.deletions == 0 || joined.score < walked.alignment.score {
        return Ok(None);
    }
    let room = query_room(joined.query_interval, query);
    if output.widen_at_edges(job, window, &joined, room) {
        return Ok(None);
    }
    output.paths.add(&AlignedPath::of(
        &joined,
        window.bases.len() as u64,
        window.start,
    ));
    Ok(Some(joined))
}

/// Keeps the gapped walk alignments, best first, except those whose paired bases all lie on a
/// better one. Kernels started from several walks of one copy (as on other rotations of a
/// circular query) find parts of its best alignment: duplicate support, not another copy.
fn keep_gapped(
    job: &ContigJob<'_>,
    window: &PreparedWindow,
    output: &mut WindowOutput,
    mut gapped: Vec<(Alignment, usize)>,
) -> Result<(), AlignStageError> {
    gapped.sort_unstable_by_key(|(alignment, index)| (Reverse(alignment.score), *index));
    let length = job.query.length();
    let mut kept = PathIndex::default();
    for (alignment, _) in gapped {
        job.control.check()?;
        let path = AlignedPath::of(&alignment, window.bases.len() as u64, window.start);
        let runs: Vec<Walk> = path.walks(length).collect();
        if runs.iter().all(|run| kept.covers_walk(run, length, true)) {
            continue;
        }
        for run in &runs {
            kept.add_walk(run);
        }
        output.work.alignments += 1;
        output.fragments.push(Fragment::place(
            job.contig,
            alignment,
            job.query.length(),
            job.query.circular(),
        )?);
    }
    Ok(())
}

/// Joins walks shorter than a fragment that no counted fragment of the window (in `aligned` or a
/// join made before) holds, longest first, across the divergent pieces between them. Returns the
/// joins that reach the fragment limits of the rule, whatever their score.
pub(super) fn join_short_walks(
    job: &ContigJob<'_>,
    window: &PreparedWindow,
    aligned: &[Fragment],
    scratch: &mut JoinScratch,
) -> Result<Vec<Fragment>, AlignStageError> {
    let (query, rule, walks) = (job.query, job.rule, &window.walks);
    let mut joined: Vec<Fragment> = Vec::new();
    let holds = |fragment: &Fragment, walk: &Walk| {
        rule.counts_edit_counts(fragment.counts())
            && holds_walk(
                &fragment.alignment,
                walk,
                window.bases.len(),
                window.start,
                query.length(),
            )
    };
    let held = |fragments: &[Fragment], walk: &Walk| {
        fragments.iter().any(|fragment| holds(fragment, walk))
    };
    // A window with many fragments looks up the fragments that can hold a walk on the contig.
    let index = (held_index_from(aligned.len()) && !same_off()).then(|| HeldIndex::new(aligned));
    let held_aligned = |walk: &Walk| match &index {
        Some(index) => index
            .near_entries(walk, window.bases.len() as u64, window.start)
            .any(|(at, counts)| {
                rule.counts_edit_counts(counts)
                    && holds_walk(
                        &aligned[at].alignment,
                        walk,
                        window.bases.len(),
                        window.start,
                        query.length(),
                    )
            }),
        None => held(aligned, walk),
    };
    // The deadline is checked for each walk, as a window with many walks takes long here.
    let mut short: Vec<usize> = Vec::new();
    let shorter = SHORT_WALK_LENGTH.max(rule.min_fragment_columns);
    for (index, walk) in walks.iter().enumerate() {
        job.control.check()?;
        if u64::from(walk.length) < shorter && !held_aligned(walk) {
            short.push(index);
        }
    }
    if short.is_empty() {
        return Ok(joined);
    }
    let context = JoinContext {
        table: &query.table,
        band: job.config.band,
        limits: JoinLimits {
            min_columns: rule.min_fragment_columns,
            min_identity: rule.min_fragment_identity,
        },
    };
    let bytes = JoinScratch::bytes(walks.len(), &context);
    if bytes > job.config.max_prepared_bytes {
        return Err(AlignStageError::TooLarge {
            what: "the joins of one window",
            needed: bytes as u64,
            limit: job.config.max_prepared_bytes as u64,
            kind: Limit::PreparedBytes,
        });
    }
    scratch.prepare(walks, &context);
    // Drop isolated walks that have no neighbour on either side before sorting or parallel joins.
    short.retain(|&index| scratch.has_any_link(index));
    if short.is_empty() {
        return Ok(joined);
    }
    // Longer walks first, so shifted copies inside a kept join are not joined again.
    short.sort_unstable_by_key(|&index| (Reverse(walks[index].length), index));
    // No fragment of `aligned` holds a short walk, so only the joins made before are asked.
    let mut made_before = JoinedIndex::default();
    let length = window.bases.len() as u64;
    let is_held = |joined: &[Fragment], made_before: &JoinedIndex, walk: &Walk| {
        #[cfg(test)]
        if same_off() {
            return held(joined, walk);
        }
        made_before.holds(joined, walk, length, window.start, &holds)
    };
    // In blocks: the joins of a block are computed ahead on all threads, then taken in order.
    let compute = ahead(short.len(), JOINS_AHEAD_FROM);
    let block = if compute {
        let max_block = JOINS_PER_THREAD * rayon::current_num_threads();
        if short.len() < max_block {
            (short.len() / 2).clamp(256, max_block).min(short.len())
        } else {
            max_block
        }
    } else {
        short.len()
    };
    // Reuse worker `JoinScratch` instances (their matrices and WFA buffers) across blocks of this
    // window while all workers share `scratch`'s concurrent bounded gap cache; freed immediately
    // when `join_short_walks` returns.
    let workers = std::sync::Mutex::new(Vec::<JoinScratch>::new());
    for part in short.chunks(block) {
        let unheld = |&index: &usize| !is_held(&joined, &made_before, &walks[index]);
        let mut computed = if compute {
            joins_ahead(job, window, part, &unheld, &*scratch, &context, &workers)
        } else {
            Vec::new()
        };
        for (at, &index) in part.iter().enumerate() {
            job.control.check()?;
            if scratch.is_dead(index, &context) || is_held(&joined, &made_before, &walks[index]) {
                continue;
            }
            let oriented = window.oriented(&walks[index]);
            let join = match computed.get_mut(at).and_then(Option::take) {
                Some(join) => join,
                None => scratch.join_through(walks, index, oriented, window.start, &context),
            };
            if let Some(join) = join? {
                joined.push(Fragment::place(
                    job.contig,
                    join,
                    query.length(),
                    query.circular(),
                )?);
                made_before.grow(&joined);
            }
        }
    }
    Ok(joined)
}

/// RAII guard returning a worker's warm `JoinScratch` to the window-local pool after each block.
struct PooledJoin<'a> {
    pool: &'a std::sync::Mutex<Vec<JoinScratch>>,
    scratch: Option<JoinScratch>,
}

impl Drop for PooledJoin<'_> {
    fn drop(&mut self) {
        if let Some(scratch) = self.scratch.take() {
            crate::storage::lock(self.pool).push(scratch);
        }
    }
}

/// The join through each short walk of `part` (indexes into the walks of `window`) that is
/// `unheld`, computed on all threads with pooled worker buffers sharing the precomputed links of
/// `prepared`. `None` for the walks left out and after a stop.
fn joins_ahead(
    job: &ContigJob<'_>,
    window: &PreparedWindow,
    part: &[usize],
    unheld: &(dyn Fn(&usize) -> bool + Sync),
    prepared: &JoinScratch,
    context: &JoinContext<'_>,
    workers: &std::sync::Mutex<Vec<JoinScratch>>,
) -> Vec<Option<Result<Option<Alignment>, AlignmentError>>> {
    let walks = &window.walks;
    let task_size = (part.len() / (rayon::current_num_threads() * 4)).clamp(16, JOINS_PER_TASK);
    let tasks: Vec<Vec<_>> = part
        .par_chunks(task_size)
        .map_init(
            || {
                let scratch = crate::storage::lock(workers)
                    .pop()
                    .unwrap_or_else(|| JoinScratch::sharing(context));
                PooledJoin {
                    pool: workers,
                    scratch: Some(scratch),
                }
            },
            |pooled, task| {
                let scratch = pooled.scratch.as_mut().expect("pooled join scratch");
                let join = |index: &usize| {
                    let at = *index;
                    if job.control.check().is_err() {
                        return None;
                    }
                    if prepared.is_dead(at, context) {
                        return Some(Ok(None));
                    }
                    unheld(index).then(|| {
                        let oriented = window.oriented(&walks[at]);
                        scratch.join_shared(prepared, walks, at, oriented, window.start, context)
                    })
                };
                task.iter().map(join).collect()
            },
        )
        .collect();
    #[cfg(test)]
    COMPUTED_AHEAD.fetch_add(
        tasks.iter().flatten().flatten().count() as u64,
        std::sync::atomic::Ordering::Relaxed,
    );
    tasks.into_iter().flatten().collect()
}

/// The joins made so far in a window, looked up by contig position as they grow: runs of joins
/// each with a `HeldIndex`, halving in length from the first, then the joins added since.
#[derive(Default)]
struct JoinedIndex {
    /// The first join of each run and the index of the run.
    runs: Vec<(usize, HeldIndex)>,
    /// The first join in no run.
    indexed: usize,
}

impl JoinedIndex {
    /// Whether a join of `joined` holds `walk`, as `holds` decides, in a window of `length` bases
    /// from contig position `offset`.
    fn holds(
        &self,
        joined: &[Fragment],
        walk: &Walk,
        length: u64,
        offset: u64,
        holds: &dyn Fn(&Fragment, &Walk) -> bool,
    ) -> bool {
        let mut indexed = self.runs.iter().flat_map(|(first, index)| {
            let near = index.near(walk, length, offset);
            near.map(move |at| first + at)
        });
        indexed.any(|at| holds(&joined[at], walk))
            || joined[self.indexed..].iter().any(|join| holds(join, walk))
    }

    /// Indexes the joins added since the last run once they are `HELD_INDEX_FROM`, together with
    /// the runs before that are not longer, so each join is indexed again only a few times.
    fn grow(&mut self, joined: &[Fragment]) {
        if !held_index_from(joined.len() - self.indexed) {
            return;
        }
        let mut first = self.indexed;
        while let Some(&(start, _)) = self.runs.last()
            && first - start <= joined.len() - first
        {
            self.runs.pop();
            first = start;
        }
        self.runs.push((first, HeldIndex::new(&joined[first..])));
        self.indexed = joined.len();
    }
}

/// Fragments of a window above this many are looked up through `HeldIndex`.
const HELD_INDEX_FROM: usize = 64;

/// Whether the fragments of a window that hold a walk are looked up through `HeldIndex`.
fn held_index_from(fragments: usize) -> bool {
    fragments > HELD_INDEX_FROM
}

/// Fragments in one group of `HeldIndex`, which keeps the largest contig end of each group.
const HELD_GROUP: usize = 32;

/// One indexed fragment: contig span, slice index, and cached base counts.
#[derive(Clone, Copy)]
struct HeldEntry {
    start: u64,
    end: u64,
    index: usize,
    counts: EditCounts,
}

/// The fragments of a window by strand and contig start, with the largest contig end of each
/// group of `HELD_GROUP`, to find those that can hold a walk without asking every fragment.
struct HeldIndex {
    /// Per strand (forward, reverse): indexed fragments by contig start.
    sorted: [Vec<HeldEntry>; 2],
    ends: [Vec<u64>; 2],
}

impl HeldIndex {
    fn new(fragments: &[Fragment]) -> Self {
        let mut sorted: [Vec<HeldEntry>; 2] = [Vec::new(), Vec::new()];
        for (at, fragment) in fragments.iter().enumerate() {
            let contig = fragment.alignment.contig_interval;
            let strand = usize::from(fragment.alignment.strand.is_reverse());
            sorted[strand].push(HeldEntry {
                start: contig.start,
                end: contig.end,
                index: at,
                counts: fragment.counts(),
            });
        }
        let ends = sorted.each_mut().map(|list| {
            list.sort_unstable_by_key(|entry| (entry.start, entry.end, entry.index));
            list.chunks(HELD_GROUP)
                .map(|group| group.iter().map(|entry| entry.end).max().unwrap_or(0))
                .collect()
        });
        Self { sorted, ends }
    }

    /// The fragments on the strand of `walk` whose contig positions hold the walk's, with their
    /// cached base counts, in no particular order: all that `holds_walk` can accept, and maybe
    /// others.
    fn near_entries<'a>(
        &'a self,
        walk: &Walk,
        length: u64,
        offset: u64,
    ) -> impl Iterator<Item = (usize, EditCounts)> + 'a {
        // As in `holds_walk`: the walk's contig positions on the forward strand.
        let (low, high) = (u64::from(walk.contig), u64::from(walk.contig + walk.length));
        let (low, high) = if walk.strand.is_reverse() {
            (length - high, length - low)
        } else {
            (low, high)
        };
        let (low, high) = (offset + low, offset + high);
        let strand = usize::from(walk.strand.is_reverse());
        let (sorted, ends) = (&self.sorted[strand], &self.ends[strand]);
        let before = sorted.partition_point(|entry| entry.start <= low);
        (0..before.div_ceil(HELD_GROUP))
            .rev()
            .filter(move |&group| ends[group] >= high)
            .flat_map(move |group| {
                let end = ((group + 1) * HELD_GROUP).min(before);
                sorted[group * HELD_GROUP..end].iter()
            })
            .filter(move |entry| entry.end >= high)
            .map(|entry| (entry.index, entry.counts))
    }

    /// The fragment indices returned by `near_entries`.
    fn near<'a>(
        &'a self,
        walk: &Walk,
        length: u64,
        offset: u64,
    ) -> impl Iterator<Item = usize> + 'a {
        self.near_entries(walk, length, offset).map(|(at, _)| at)
    }
}

#[cfg(test)]
mod held_tests {
    use super::*;
    use crate::align::{EditOperation, EditRun, Interval, Strand};
    use crate::test_support::rng;
    use rand::RngExt;

    #[test]
    fn index_from_65_fragments() {
        assert!(!held_index_from(64));
        assert!(held_index_from(65));
    }

    #[test]
    fn index_finds_every_holding_fragment() {
        // Fragments and walks on both strands of a window of 5,000 bases from contig position
        // 1,000 and a circular query of 800 bases: the index offers every fragment that holds.
        let (length, offset, query_length) = (5_000u64, 1_000u64, 800u64);
        let mut random = rng(70);
        let strand = |reverse: bool| {
            if reverse {
                Strand::Reverse
            } else {
                Strand::Forward
            }
        };
        let fragments: Vec<Fragment> = (0..300)
            .map(|_| {
                let span = random.random_range(20..400u64);
                let contig = offset + random.random_range(0..length - span);
                let query = random.random_range(0..query_length);
                let alignment = Alignment {
                    score: 2 * span as i32,
                    strand: strand(random.random_range(0..2) == 1),
                    query_interval: Interval::new(query, query + span).unwrap(),
                    contig_interval: Interval::new(contig, contig + span).unwrap(),
                    runs: vec![EditRun::new(EditOperation::Match, span as u32)],
                };
                Fragment::place(0, alignment, query_length, true).unwrap()
            })
            .collect();
        let index = HeldIndex::new(&fragments);
        let mut held = 0;
        for _ in 0..2_000 {
            let span = random.random_range(1..60u32);
            let walk = Walk {
                strand: strand(random.random_range(0..2) == 1),
                contig: random.random_range(0..length as u32 - span),
                query: random.random_range(0..query_length as u32),
                length: span,
            };
            let holds = |fragment: &Fragment| {
                holds_walk(
                    &fragment.alignment,
                    &walk,
                    length as usize,
                    offset,
                    query_length,
                )
            };
            let mut offered: Vec<usize> = index.near(&walk, length, offset).collect();
            offered.sort_unstable();
            let holding: Vec<usize> = (0..fragments.len())
                .filter(|&at| holds(&fragments[at]))
                .collect();
            held += holding.len();
            assert!(holding.iter().all(|at| offered.binary_search(at).is_ok()));
        }
        assert!(held > 100, "{held}");
    }

    #[test]
    fn growing_joins_found() {
        // Joins added one at a time: the runs and the joins since answer as a scan of all.
        let (length, offset, query_length) = (5_000u64, 1_000u64, 800u64);
        let mut random = rng(71);
        let strand = |reverse: bool| {
            if reverse {
                Strand::Reverse
            } else {
                Strand::Forward
            }
        };
        let holds = |fragment: &Fragment, walk: &Walk| {
            holds_walk(
                &fragment.alignment,
                walk,
                length as usize,
                offset,
                query_length,
            )
        };
        let (mut joined, mut index, mut held) = (Vec::new(), JoinedIndex::default(), 0);
        for _ in 0..600 {
            let span = random.random_range(20..400u64);
            let contig = offset + random.random_range(0..length - span);
            let query = random.random_range(0..query_length);
            let alignment = Alignment {
                score: 2 * span as i32,
                strand: strand(random.random_range(0..2) == 1),
                query_interval: Interval::new(query, query + span).unwrap(),
                contig_interval: Interval::new(contig, contig + span).unwrap(),
                runs: vec![EditRun::new(EditOperation::Match, span as u32)],
            };
            joined.push(Fragment::place(0, alignment, query_length, true).unwrap());
            index.grow(&joined);
            for _ in 0..20 {
                let span = random.random_range(1..60u32);
                let walk = Walk {
                    strand: strand(random.random_range(0..2) == 1),
                    contig: random.random_range(0..length as u32 - span),
                    query: random.random_range(0..query_length as u32),
                    length: span,
                };
                let scan = joined.iter().any(|join| holds(join, &walk));
                assert_eq!(index.holds(&joined, &walk, length, offset, &holds), scan);
                held += usize::from(scan);
            }
        }
        // Several runs were made and merged, and many walks were held.
        assert!(
            index.runs.len() > 1 && index.indexed > 500,
            "{}",
            index.runs.len()
        );
        assert!(held > 100, "{held}");
    }
}
