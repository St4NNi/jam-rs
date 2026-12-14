//! The screen of one assembly: the survey of all its batches, the alignments of the batches that
//! reached a kept entry, the decisions, and the contig output.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::batch::{AssemblyContigs, Batch, ContigSink, read_batches};
use super::decision::decide_entries;
use super::dedup::{AnchorBudget, MemoryAdmission, MemoryPermit as AlignPermit};
use super::fragments::{
    BatchAlignment, BatchFirstPass, BatchScratch, EntryContig, FragmentWork, ScreenFragment,
};
use super::key_filter::KeyFilter;
use super::records::{AssemblySummary, ScreenEntry};
use super::ref_index::RefIndex;
use super::survey::{
    PieceSeed, SEEDS_PART, SurveyLimits, Surveyed, expected_seeds, found_seeds, kept_seed_hits,
    query_seeds, survey,
};
use super::{RetainedContig, ScreenConfig, ScreenError, write_contigs, write_retained_contigs};
use crate::decide::Fragment;
use crate::index::{ColorSets, Shard};
use crate::loss::MissModel;
use crate::search::{AlignStageWorkspace, QueryKmers};
use crate::search::{SearchControl, Stopped, install};
use crate::seeds::Seeder;
use crate::storage::lock;
use crate::{FastMap, FastSet};
use rayon::prelude::*;
use std::cell::RefCell;
use std::collections::VecDeque;
use std::path::Path;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::mpsc::sync_channel;
use std::sync::{Arc, Mutex};
use std::time::Instant;

/// Bound the reader's lookahead independently of the size of the worker pool.
const MAX_CONCURRENT_BATCHES: usize = 16;

struct ScreenAdmission {
    retained: AtomicUsize,
    cap: usize,
    alignments: MemoryAdmission,
    scratches: usize,
}

impl ScreenAdmission {
    fn new(threads: usize, budget: u64, batch_bases: usize) -> Self {
        // Allow for two occurrences per base, their scan buffers, up to eight 16-byte slots
        // per base, and the per-batch cache. A single batch must always be able to run.
        let batch_bytes = (batch_bases as u64)
            .saturating_mul(224)
            .saturating_add(8 << 20);
        let batches = (budget / batch_bytes).clamp(1, threads.max(1) as u64);
        Self {
            retained: AtomicUsize::new(0),
            cap: (budget / 8).min(384 << 20) as usize,
            alignments: MemoryAdmission::new(batches),
            scratches: (batches as usize).min(MAX_CONCURRENT_BATCHES),
        }
    }

    fn retain(&self, limit: usize) -> RetainGuard<'_> {
        RetainGuard {
            admission: self,
            used: AtomicUsize::new(0),
            limit,
        }
    }
}

struct RetainGuard<'a> {
    admission: &'a ScreenAdmission,
    used: AtomicUsize,
    limit: usize,
}

impl RetainGuard<'_> {
    fn reserve(&self, bytes: usize) -> bool {
        if !try_reserve_bytes(&self.used, bytes, self.limit) {
            return false;
        }
        if try_reserve_bytes(&self.admission.retained, bytes, self.admission.cap) {
            return true;
        }
        self.used.fetch_sub(bytes, Ordering::Relaxed);
        false
    }

    fn release(&self, bytes: usize) {
        self.used.fetch_sub(bytes, Ordering::Relaxed);
        self.admission.retained.fetch_sub(bytes, Ordering::Relaxed);
    }
}

impl Drop for RetainGuard<'_> {
    fn drop(&mut self) {
        self.release(self.used.load(Ordering::Relaxed));
    }
}

/// Atomically reserves `add` bytes out of `max` from a shared `AtomicUsize` retention budget.
pub(super) fn try_reserve_bytes(used: &AtomicUsize, add: usize, max: usize) -> bool {
    used.try_update(Ordering::Relaxed, Ordering::Relaxed, |current| {
        let next = current.checked_add(add)?;
        (next <= max).then_some(next)
    })
    .is_ok()
}

/// Screens assemblies against the entries of one shard, several at once from different threads.
/// The contigs of an assembly are joined into batches, surveyed (stage 1), and the batches that
/// reached a kept entry are located and aligned (stages 2 and 3), with the batch as the query.
pub struct Screener<'a> {
    shard: &'a Shard,
    config: ScreenConfig,
    seeder: Seeder,
    /// The miss model of stage 2, whose bound keeps every entry in the screen.
    model: MissModel,
    /// The stored seed keys of the shard, so that most k-mers skip the sketch buckets.
    filter: KeyFilter,
    reference: Option<RefIndex>,
    /// Process-wide memory admission bounding concurrent limit-raising retries across assemblies.
    admission: MemoryAdmission,
    screen: ScreenAdmission,
    /// Shared nonblocking budget for Pass-1 cached anchors across concurrent batches.
    anchor_budget: Arc<AnchorBudget>,
    /// Reusable per-worker batch scratches avoiding repeated oversize `mmap`/`munmap` churn.
    scratches: Mutex<Vec<BatchScratch>>,
    align_pool: AlignStageWorkspace,
    /// The threads that survey and align the batches, when the caller is not one of them.
    pool: Option<&'a rayon::ThreadPool>,
}

struct ContigHold<'a>(Option<RetainedContig>, usize, &'a RetainGuard<'a>);

impl<'a> ContigHold<'a> {
    fn reserve(contig: RetainedContig, retention: &'a RetainGuard<'a>) -> Option<Arc<Self>> {
        let bytes = contig.header.len() + contig.sequence.len() + size_of::<RetainedContig>();
        retention
            .reserve(bytes)
            .then(|| Arc::new(Self(Some(contig), bytes, retention)))
    }
}

impl Drop for ContigHold<'_> {
    fn drop(&mut self) {
        if self.1 > 0 {
            self.2.release(self.1);
        }
    }
}

enum BatchContig<'a> {
    Single(Vec<u8>),
    Multi(Option<Arc<ContigHold<'a>>>),
}

type BatchContigs<'a> = Vec<(u32, BatchContig<'a>)>;

fn retain_matches<'a>(
    batch: &Batch,
    counted: &[Surveyed],
    contigs: BatchContigs<'a>,
    retention: &'a RetainGuard<'a>,
) -> (Vec<Arc<ContigHold<'a>>>, bool) {
    if counted.is_empty() || contigs.is_empty() {
        return (Vec::new(), false);
    }
    let matched: FastSet<u32> = counted.iter().map(|hit| hit.contig).collect();
    let (mut kept, mut missed) = (Vec::new(), false);
    for (id, item) in contigs.into_iter().filter(|(id, _)| matched.contains(id)) {
        let hold = match item {
            BatchContig::Single(header) => {
                let index = batch.pieces.binary_search_by_key(&id, |piece| piece.contig);
                let piece = batch.pieces[index.unwrap()];
                let sequence = batch.bases[piece.start as usize..piece.end() as usize].to_vec();
                ContigHold::reserve(
                    RetainedContig {
                        id,
                        header,
                        sequence,
                    },
                    retention,
                )
            }
            BatchContig::Multi(hold) => hold,
        };
        match hold {
            Some(hold) => kept.push(hold),
            None => missed = true,
        }
    }
    (kept, missed)
}

/// Hit pieces of a batch retained from pass 1 so stage 2/3 can align without re-reading the file.
struct RetainedBatch {
    /// Original piece indices of the batch kept in `batch`, sorted ascending.
    original_pieces: Vec<u32>,
    batch: Batch,
}

/// The searched contigs of an assembly and, for each batch, the entries its pieces count for.
struct SurveyedAssembly {
    contigs: AssemblyContigs,
    surveyed: Vec<Vec<Surveyed>>,
    /// The found seeds of each batch in the pieces that count for some entry, and their color
    /// sets, so that stage 2 does not look them up again. Empty in `--survey-only`.
    found: Vec<BatchSeeds>,
    /// Retained hit-only subset of each batch when within `config.retained_bytes`.
    retained_batches: Vec<Option<RetainedBatch>>,
    /// Retained searched contigs when `--contig-dir` is set and the whole assembly fits within
    /// `config.retained_bytes`.
    retained_contigs: Option<Vec<RetainedContig>>,
}

/// Found seeds of the pieces of a batch, sorted by piece, and their color sets.
type BatchSeeds = (Vec<PieceSeed>, ColorSets);

/// The kept pieces of a batch joined into a smaller batch, as preparing the query of stage 3
/// costs time in proportion to its length, with the kept pieces of each entry and the found seeds
/// renumbered to it.
fn kept_subset(
    batch: Batch,
    kept: &FastMap<u32, Vec<u32>>,
    (seeds, color_sets): BatchSeeds,
) -> (Batch, FastMap<u32, Vec<u32>>, BatchSeeds) {
    let mut pieces: Vec<u32> = kept.values().flatten().copied().collect();
    pieces.sort_unstable();
    pieces.dedup();
    let renumber = |piece: &u32| pieces.binary_search(piece).ok().map(|piece| piece as u32);
    let kept = (kept.iter())
        .map(|(&entry, old)| (entry, old.iter().filter_map(renumber).collect()))
        .collect();
    let seeds = (seeds.into_iter())
        .filter_map(|seed| {
            let piece = renumber(&seed.piece)?;
            Some(PieceSeed { piece, ..seed })
        })
        .collect();
    (batch.subset(&pieces), kept, (seeds, color_sets))
}

/// As `kept_subset`, built directly from a `RetainedBatch` captured during pass 1.
fn kept_subset_retained(
    retained: RetainedBatch,
    kept: &FastMap<u32, Vec<u32>>,
    (seeds, color_sets): BatchSeeds,
) -> (Batch, FastMap<u32, Vec<u32>>, BatchSeeds) {
    let mut orig_pieces: Vec<u32> = kept.values().flatten().copied().collect();
    orig_pieces.sort_unstable();
    orig_pieces.dedup();
    let sub_pieces: Vec<u32> = orig_pieces
        .iter()
        .map(|orig| {
            retained
                .original_pieces
                .binary_search(orig)
                .expect("kept piece must be present in retained hit subset") as u32
        })
        .collect();
    let renumber = |piece: &u32| {
        orig_pieces
            .binary_search(piece)
            .ok()
            .map(|piece| piece as u32)
    };
    let kept = (kept.iter())
        .map(|(&entry, old)| (entry, old.iter().filter_map(renumber).collect()))
        .collect();
    let seeds = (seeds.into_iter())
        .filter_map(|seed| {
            let piece = renumber(&seed.piece)?;
            Some(PieceSeed { piece, ..seed })
        })
        .collect();
    (
        retained.batch.subset(&sub_pieces),
        kept,
        (seeds, color_sets),
    )
}

/// Receives every entry contig found in an assembly.
pub type EntrySink<'a> = dyn FnMut(ScreenEntry) -> Result<(), ScreenError> + 'a;

impl<'a> Screener<'a> {
    /// A screener of `shard` with `config`, which builds the key filter of the shard.
    pub fn new(shard: &'a Shard, config: ScreenConfig) -> Result<Self, ScreenError> {
        Self::new_with(shard, config, None)
    }

    /// A screener of `shard` with `config` and the key filter `filter` of the shard, such as one
    /// mapped from its filter file; without one, it builds the filter.
    pub fn new_with(
        shard: &'a Shard,
        config: ScreenConfig,
        filter: Option<KeyFilter>,
    ) -> Result<Self, ScreenError> {
        config.validate()?;
        if !shard.seed_file().has_locators() {
            let message = "the shard was built with the sketch part only and cannot be screened";
            return Err(crate::index::IndexError::Input(message.into()).into());
        }
        let scheme = shard.manifest().parameters.scheme;
        let seeder = Seeder::new(scheme)?;
        let model = MissModel::new(scheme, 0)?;
        let filter = match filter {
            Some(filter) => filter,
            None => KeyFilter::new(shard.seed_file())?,
        };
        let admission = MemoryAdmission::new(config.align.memory_budget);
        let anchor_budget = AnchorBudget::default_shared();
        let reference =
            crate::cli::memory::free_room().and_then(|free| RefIndex::build(shard, &config, free));
        Ok(Self {
            shard,
            reference,
            screen: ScreenAdmission::new(
                rayon::current_thread_index().map_or(usize::MAX, |_| rayon::current_num_threads()),
                config.align.memory_budget,
                config.batch_bases,
            ),
            config,
            seeder,
            model,
            filter,
            admission,
            anchor_budget,
            scratches: Mutex::default(),
            align_pool: AlignStageWorkspace::default(),
            pool: None,
        })
    }

    pub(crate) fn with_feeders(mut self, threads: usize) -> Self {
        self.screen = ScreenAdmission::new(
            threads,
            self.config.align.memory_budget,
            self.config.batch_bases,
        );
        self
    }

    /// Hands the batches to the threads of `pool`. A caller outside the pool then waits for its
    /// batches instead of taking up the work of other assemblies while it waits.
    pub fn with_pool(mut self, pool: &'a rayon::ThreadPool) -> Self {
        self.pool = Some(pool);
        self.with_feeders(pool.current_num_threads())
    }

    /// Reads the assembly at `path` (plain or gzip FASTA), screens it and passes every entry
    /// contig found to `emit`. `name` names the assembly in the records and the contig output.
    pub fn screen_assembly(
        &self,
        path: &Path,
        name: &str,
        control: SearchControl<'_>,
        emit: &mut EntrySink<'_>,
    ) -> Result<AssemblySummary, ScreenError> {
        self.screen_assembly_in(path, name, self.pool, control, emit)
    }

    /// As [`Self::screen_assembly`], dispatching batch work into `pool` while keeping feeder I/O
    /// and limit-raising retry admission outside `pool`.
    pub fn screen_assembly_in(
        &self,
        path: &Path,
        name: &str,
        pool: Option<&rayon::ThreadPool>,
        control: SearchControl<'_>,
        emit: &mut EntrySink<'_>,
    ) -> Result<AssemblySummary, ScreenError> {
        let mut summary = AssemblySummary {
            kind: "assembly",
            assembly: name.to_string(),
            ..AssemblySummary::default()
        };
        let started = Instant::now();
        let retention = self.screen.retain(self.config.retained_bytes);
        let Some(SurveyedAssembly {
            contigs,
            surveyed,
            found,
            retained_batches,
            retained_contigs,
        }) = self.survey_assembly(path, pool, control, &mut summary, &retention)?
        else {
            return Ok(summary);
        };
        let kept = self.kept_entries(&surveyed)?;
        summary.surveyed_entries = kept.len() as u64;
        let matched: FastSet<u32> = surveyed
            .iter()
            .flatten()
            .filter(|found| kept.contains(&found.entry))
            .map(|found| found.contig)
            .collect();
        summary.matched_contigs = matched.len() as u64;
        summary.matched_bases = matched
            .iter()
            .map(|&contig| contigs.list[contig as usize].length)
            .sum();
        summary.survey_seconds = started.elapsed().as_secs_f64();
        if self.config.survey_only {
            if let Some(directory) = &self.config.contig_dir {
                self.emit_contigs(
                    path,
                    name,
                    directory,
                    &matched,
                    retained_contigs.as_deref(),
                    control,
                )?;
            }
            return Ok(summary);
        }
        let started = Instant::now();
        // Only feeders can wait. A Rayon worker may be needed by another permit holder.
        let permit: Option<AlignPermit<'_>> = if rayon::current_thread_index().is_none() {
            self.screen.alignments.acquire(1, control)?
        } else {
            None
        };
        let found = self.align_assembly(
            path,
            pool,
            &surveyed,
            found,
            retained_batches,
            &kept,
            control,
            &mut summary,
        )?;
        drop(permit);
        let entry_contig = |key: EntryContig| self.entry_contig(key);
        let reported = install(pool, || {
            decide_entries(
                found,
                &contigs.list,
                &self.config.rule,
                self.config.closest_margin,
                name,
                control,
                &entry_contig,
            )
        })?;
        let raw_reported = reported.len() as u64;
        if self.config.accept.is_active() {
            summary.raw_reported_entries = Some(raw_reported);
        }
        let mut reported_contigs = FastSet::default();
        for found in reported {
            let Some(found) = self.config.accept.apply(found, &self.config.rule) else {
                summary.filtered_entries += 1;
                continue;
            };
            reported_contigs.extend(found.contigs.iter().map(|contig| contig.id));
            summary.reported_entries += 1;
            emit(found)?;
        }
        summary.reported_contigs = reported_contigs.len() as u64;
        summary.reported_bases = reported_contigs
            .iter()
            .map(|&contig| contigs.list[contig as usize].length)
            .sum();
        if let Some(directory) = &self.config.contig_dir {
            self.emit_contigs(
                path,
                name,
                directory,
                &reported_contigs,
                retained_contigs.as_deref(),
                control,
            )?;
        }
        summary.align_seconds = started.elapsed().as_secs_f64();
        Ok(summary)
    }

    fn emit_contigs(
        &self,
        path: &Path,
        name: &str,
        directory: &Path,
        chosen: &FastSet<u32>,
        retained: Option<&[RetainedContig]>,
        control: SearchControl<'_>,
    ) -> Result<(), ScreenError> {
        match retained {
            Some(retained) => write_retained_contigs(name, directory, chosen, retained, control),
            None => write_contigs(path, name, &self.config, directory, chosen, control),
        }
    }

    /// Reads the batches of the assembly and surveys each. `None` for an empty file.
    fn survey_assembly<'r>(
        &self,
        path: &Path,
        pool: Option<&rayon::ThreadPool>,
        control: SearchControl<'_>,
        summary: &mut AssemblySummary,
        retention: &'r RetainGuard<'r>,
    ) -> Result<Option<SurveyedAssembly>, ScreenError> {
        let rule = &self.config.rule;
        let limits = SurveyLimits {
            identity: rule.min_identity.max(rule.min_contig_identity),
            min_contig_coverage: rule.min_contig_coverage,
            closest_margin: self.config.closest_margin,
        };
        let seed_file = self.shard.seed_file();
        let survey_only = self.config.survey_only;
        let max_retained = self.config.retained_bytes;
        let retain_contigs = self.config.contig_dir.is_some() && max_retained > 0;
        let survey_batch = |(batch, contigs): (Batch, BatchContigs<'r>)| {
            let found = found_seeds(seed_file, &self.filter, &self.seeder, &batch, control)?;
            let counted = survey(&self.seeder, &batch, &found, limits, control)?;
            let kept = retain_matches(&batch, &counted, contigs, retention);
            if survey_only {
                return Ok::<_, ScreenError>((counted, BatchSeeds::default(), None, kept));
            }
            // Only the pieces that count for some entry can be aligned.
            let mut pieces: Vec<u32> = counted.iter().map(|counted| counted.piece).collect();
            pieces.sort_unstable();
            pieces.dedup();
            let (mut seeds, color_sets) = found;
            let mut selected = pieces.iter().copied().peekable();
            seeds.retain(|seed| {
                while selected.next_if(|&piece| piece < seed.piece).is_some() {}
                selected.peek() == Some(&seed.piece)
            });
            if seeds.is_empty() {
                return Ok((counted, BatchSeeds::default(), None, kept));
            }
            let retained = if max_retained > 0 {
                let size = batch.retained_size(&pieces) + pieces.capacity() * size_of::<u32>();
                if retention.reserve(size) {
                    Some(RetainedBatch {
                        batch: batch.subset(&pieces),
                        original_pieces: pieces,
                    })
                } else {
                    None
                }
            } else {
                None
            };
            Ok((counted, (seeds, color_sets), retained, kept))
        };
        let (contigs, done) = self.streamed_batches(
            path,
            pool,
            control,
            retain_contigs.then_some(retention),
            survey_batch,
        )?;
        let Some(contigs) = contigs else {
            return Ok(None);
        };
        let mut surveyed = Vec::with_capacity(done.len());
        let mut kept_seeds = Vec::with_capacity(done.len());
        let mut retained_batches = Vec::with_capacity(done.len());
        let (mut missed_contig, mut kept_map) =
            (false, FastMap::<u32, Arc<ContigHold<'_>>>::default());
        for (counts, seeds, retained, (kept, missed)) in done {
            surveyed.push(counts);
            kept_seeds.push(seeds);
            retained_batches.push(retained);
            missed_contig |= missed;
            for hold in kept {
                kept_map.entry(hold.0.as_ref().unwrap().id).or_insert(hold);
            }
        }
        let retained_contigs = (retain_contigs && !missed_contig).then(|| {
            let mut list: Vec<RetainedContig> = kept_map
                .into_values()
                .map(|arc| {
                    let mut hold = Arc::try_unwrap(arc).ok().unwrap();
                    hold.1 = 0;
                    hold.0.take().unwrap()
                })
                .collect();
            list.sort_unstable_by_key(|contig| contig.id);
            list
        });
        summary.contigs = contigs.list.len() as u64;
        summary.bases = contigs.bases;
        summary.skipped_contigs = contigs.skipped;
        summary.batches = surveyed.len() as u64;
        Ok(Some(SurveyedAssembly {
            contigs,
            surveyed,
            found: kept_seeds,
            retained_batches,
            retained_contigs,
        }))
    }

    /// The entries that the surveyed contigs of the assembly share enough seeds with to cover the
    /// query coverage that is asked for.
    fn kept_entries(&self, surveyed: &[Vec<Surveyed>]) -> Result<FastSet<u32>, ScreenError> {
        let mut shared: FastMap<u32, u64> = FastMap::default();
        for found in surveyed.iter().flatten() {
            *shared.entry(found.entry).or_default() += found.seeds;
        }
        let rule = &self.config.rule;
        let identity = rule.min_identity.max(rule.min_contig_identity);
        let mut kept = FastSet::default();
        for (entry, seeds) in shared {
            let length = self.query_length(entry);
            let required = rule.min_query_coverage.required_bases(length) as f64;
            // Rounded down, so that a short entry is kept with one seed fewer than its share.
            let needed = (SEEDS_PART * expected_seeds(&self.seeder, required, identity)).floor();
            if seeds as f64 >= needed.max(1.0) {
                kept.insert(entry);
            }
        }
        Ok(kept)
    }

    /// Aligns batches that reached a kept entry, using hit subsets retained from pass 1 and only
    /// re-reading the input file for any batch that exceeded `config.retained_bytes`. Returns the
    /// fragments of each entry contig, cut at the contig borders and turned around, for the
    /// decision.
    #[allow(clippy::too_many_arguments)]
    fn align_assembly(
        &self,
        path: &Path,
        pool: Option<&rayon::ThreadPool>,
        surveyed: &[Vec<Surveyed>],
        mut seeds: Vec<BatchSeeds>,
        mut retained_batches: Vec<Option<RetainedBatch>>,
        kept: &FastSet<u32>,
        control: SearchControl<'_>,
        summary: &mut AssemblySummary,
    ) -> Result<FastMap<EntryContig, Vec<Fragment>>, ScreenError> {
        let pieces: Vec<FastMap<u32, Vec<u32>>> = surveyed
            .iter()
            .map(|batch| {
                let mut pieces: FastMap<u32, Vec<u32>> = FastMap::default();
                for found in batch.iter().filter(|found| kept.contains(&found.entry)) {
                    pieces.entry(found.entry).or_default().push(found.piece);
                }
                pieces
            })
            .collect();
        let mut found: FastMap<EntryContig, Vec<Fragment>> = FastMap::default();
        if pieces.iter().all(FastMap::is_empty) {
            return Ok(found);
        }
        let aligner = BatchAlignment {
            shard: self.shard,
            reference: self.reference.as_ref(),
            model: &self.model,
            rule: &self.config.rule,
            align: &self.config.align,
            flank: self.config.flank,
            low_complexity_walks: self.config.low_complexity_walks,
            dedup_windows: self.config.dedup_windows,
            admission: &self.admission,
            anchor_budget: &self.anchor_budget,
            align_pool: &self.align_pool,
            control,
        };
        let mut ready = Vec::new();
        let mut missing = FastSet::default();
        for (index, kept_pieces) in pieces.iter().enumerate() {
            if kept_pieces.is_empty() {
                continue;
            }
            if let Some(retained) = retained_batches.get_mut(index).and_then(Option::take) {
                let batch_seeds = std::mem::take(&mut seeds[index]);
                let (batch, kept_map, batch_seeds) =
                    kept_subset_retained(retained, kept_pieces, batch_seeds);
                ready.push((index, batch, kept_map, batch_seeds));
            } else {
                missing.insert(index);
            }
        }
        let threads = pool.map_or_else(rayon::current_num_threads, |pool| {
            pool.current_num_threads()
        });
        let active_limit = threads.min(self.screen.alignments.budget() as usize);
        let mut done: Vec<(usize, Vec<ScreenFragment>, FragmentWork)> = Vec::new();
        if !ready.is_empty() {
            let workers = active_limit.min(ready.len());
            let parallel_query = workers < threads;
            let mut ready_iter = ready.into_iter();
            self.drain_batches(
                &aligner,
                pool,
                threads,
                workers,
                parallel_query,
                &mut ready_iter,
                &mut done,
            )?;
        }
        if !missing.is_empty() {
            let (sender, receiver) =
                sync_channel::<(usize, Batch, FastMap<u32, Vec<u32>>, BatchSeeds)>(
                    active_limit.min(MAX_CONCURRENT_BATCHES),
                );
            let missing_ref = &missing;
            let pieces_ref = &pieces;
            let mut seeds_slot = seeds;
            let workers = active_limit.min(missing.len());
            let parallel_query = workers < threads;
            std::thread::scope(|scope| {
                let reader = scope.spawn(move || {
                    read_batches(
                        path,
                        self.config.batch_bases,
                        self.config.overlap(),
                        self.config.rule.min_fragment_columns as usize,
                        control,
                        &mut |index, batch| {
                            if !missing_ref.contains(&index) {
                                return Ok(());
                            }
                            let Some(kept_map) =
                                pieces_ref.get(index).filter(|kept| !kept.is_empty())
                            else {
                                return Ok(());
                            };
                            let batch_seeds = std::mem::take(&mut seeds_slot[index]);
                            let (subset, kept_sub, sub_seeds) =
                                kept_subset(batch, kept_map, batch_seeds);
                            sender
                                .send((index, subset, kept_sub, sub_seeds))
                                .map_err(|_| Stopped::Asked.into())
                        },
                        None,
                    )
                });
                let stream_result = {
                    let mut incoming = receiver.into_iter();
                    self.drain_batches(
                        &aligner,
                        pool,
                        threads,
                        workers,
                        parallel_query,
                        &mut incoming,
                        &mut done,
                    )
                };
                let read_result = reader
                    .join()
                    .unwrap_or_else(|panic| std::panic::resume_unwind(panic));
                stream_result?;
                read_result?;
                Ok::<_, ScreenError>(())
            })?;
        }
        done.sort_unstable_by_key(|&(index, _, _)| index);
        let mut work = FragmentWork::default();
        // In batch order, so that the fragments of an entry contig keep their order.
        for (_, turned, part) in done {
            work.add(&part);
            for turned in turned {
                found
                    .entry((turned.entry, turned.entry_contig))
                    .or_default()
                    .push(turned.fragment);
            }
        }
        summary.aligned_entries = work.aligned_entries;
        summary.limited_entries = work.limited_entries;
        summary.alignments = work.align.alignments;
        summary.fragments = found.values().map(|list| list.len() as u64).sum();
        Ok(found)
    }

    /// Streams batches across up to `workers` concurrent Rayon tasks without wave barriers,
    /// exiting the pool only when a batch defers retries so `MemoryAdmission` runs off-pool.
    #[allow(clippy::too_many_arguments)]
    fn drain_batches<I>(
        &self,
        aligner: &BatchAlignment<'_>,
        pool: Option<&rayon::ThreadPool>,
        threads: usize,
        workers: usize,
        parallel_query: bool,
        source: &mut I,
        done: &mut Vec<(usize, Vec<ScreenFragment>, FragmentWork)>,
    ) -> Result<(), ScreenError>
    where
        I: Iterator<Item = (usize, Batch, FastMap<u32, Vec<u32>>, BatchSeeds)> + Send,
    {
        let shared = Mutex::new(source);
        loop {
            let has_pending = AtomicBool::new(false);
            let halted = AtomicBool::new(false);
            let exhausted = AtomicBool::new(false);
            let worker_results: Vec<Result<Vec<(usize, BatchFirstPass)>, ScreenError>> =
                install(pool, || {
                    (0..workers.max(1))
                        .into_par_iter()
                        .map(|worker| {
                            // The feeder holds one permit. Extra workers must never wait in Rayon.
                            let _permit = if worker == 0 {
                                None
                            } else if let Some(permit) = self.screen.alignments.try_one() {
                                Some(permit)
                            } else {
                                return Ok(Vec::new());
                            };
                            let mut scratch = self.take_scratch();
                            let mut local = Vec::new();
                            let mut failure = None;
                            loop {
                                if halted.load(Ordering::Relaxed)
                                    || has_pending.load(Ordering::Relaxed)
                                {
                                    break;
                                }
                                let next = lock(&shared).next();
                                let Some((index, batch, kept_map, batch_seeds)) = next else {
                                    exhausted.store(true, Ordering::Relaxed);
                                    break;
                                };
                                match self.align_batch(
                                    aligner,
                                    batch,
                                    &kept_map,
                                    batch_seeds,
                                    parallel_query,
                                    &mut scratch,
                                ) {
                                    Ok(first) => {
                                        if first.pending.is_some() {
                                            has_pending.store(true, Ordering::Relaxed);
                                        }
                                        local.push((index, first));
                                    }
                                    Err(error) => {
                                        halted.store(true, Ordering::Relaxed);
                                        failure = Some(error);
                                        break;
                                    }
                                }
                            }
                            self.return_scratch(scratch);
                            match failure {
                                Some(error) => Err(error),
                                None => Ok(local),
                            }
                        })
                        .collect()
                });
            let mut batch_results = Vec::new();
            for result in worker_results {
                batch_results.extend(result?);
            }
            for (index, mut first) in batch_results {
                if let Some(pending) = first.pending {
                    let (retry_frags, retry_work) =
                        aligner.retry_pending(pending, threads, pool)?;
                    first.fragments.extend(retry_frags);
                    first.work.add(&retry_work);
                }
                done.push((index, first.fragments, first.work));
            }
            if exhausted.load(Ordering::Relaxed) {
                return Ok(());
            }
        }
    }

    fn take_scratch(&self) -> BatchScratch {
        lock(&self.scratches).pop().unwrap_or_default()
    }

    fn return_scratch(&self, scratch: BatchScratch) {
        let mut pool = lock(&self.scratches);
        if pool.len() < self.screen.scratches {
            pool.push(scratch);
        }
    }

    /// Runs stage 2 and the first stage-3 pass for one batch; any limit-hitting candidates are
    /// returned in `BatchFirstPass::pending` to retry outside the Rayon pool.
    fn align_batch(
        &self,
        aligner: &BatchAlignment<'_>,
        batch: Batch,
        kept: &FastMap<u32, Vec<u32>>,
        (seeds, color_sets): BatchSeeds,
        parallel_query: bool,
        scratch: &mut BatchScratch,
    ) -> Result<BatchFirstPass, ScreenError> {
        let kmers = QueryKmers::surveyed(batch.bases.len(), seeds.iter().map(|seed| seed.hash));
        let (resolved, query_seeds) = query_seeds(&kmers, &seeds, color_sets);
        let seed_hits = kept_seed_hits(resolved, &query_seeds, kept);
        aligner.first_pass(
            batch,
            &kmers,
            seed_hits,
            &query_seeds,
            parallel_query,
            scratch,
        )
    }

    /// Reads the batches of the assembly on another thread, which turns each into an item with
    /// `item`, and hands each item to `work` on the threads as soon as one is free, a bounded number
    /// ahead of the work. Returns the contigs (`None` for an empty file) and the results in batch
    /// order.
    fn streamed_batches<'r, R: Send>(
        &self,
        path: &Path,
        pool: Option<&rayon::ThreadPool>,
        control: SearchControl<'_>,
        retention: Option<&'r RetainGuard<'r>>,
        work: impl Fn((Batch, BatchContigs<'r>)) -> Result<R, ScreenError> + Sync + Send,
    ) -> Result<(Option<AssemblyContigs>, Vec<R>), ScreenError> {
        let threads = pool.map_or_else(rayon::current_num_threads, |pool| {
            pool.current_num_threads()
        });
        let workers = threads.min(MAX_CONCURRENT_BATCHES);
        let (sender, receiver) = sync_channel::<(usize, (Batch, BatchContigs<'r>))>(workers);
        let batch_bases = self.config.batch_bases as u64;
        std::thread::scope(|scope| {
            let reader = scope.spawn(move || {
                let mut sent = 0;
                let pending: RefCell<VecDeque<(u32, u64, BatchContig<'r>)>> = RefCell::default();
                let mut contig_sink = |id: u32, header: &[u8], sequence: &[u8]| {
                    let len = sequence.len() as u64;
                    let item = if len <= batch_bases {
                        BatchContig::Single(header.to_vec())
                    } else {
                        let contig = RetainedContig {
                            id,
                            header: header.to_vec(),
                            sequence: sequence.to_vec(),
                        };
                        BatchContig::Multi(ContigHold::reserve(contig, retention.unwrap()))
                    };
                    pending.borrow_mut().push_back((id, len, item));
                    Ok(())
                };
                let sink = retention.map(|_| &mut contig_sink as &mut ContigSink<'_>);
                read_batches(
                    path,
                    self.config.batch_bases,
                    self.config.overlap(),
                    self.config.rule.min_fragment_columns as usize,
                    control,
                    &mut |_, batch| {
                        let mut contigs = Vec::new();
                        if retention.is_some() {
                            let mut queue = pending.borrow_mut();
                            for piece in &batch.pieces {
                                while queue.front().is_some_and(|&(id, _, _)| id < piece.contig) {
                                    queue.pop_front();
                                }
                                let item = if piece.offset + piece.length == queue[0].1 {
                                    let (id, _, item) = queue.pop_front().unwrap();
                                    (id, item)
                                } else if let (id, _, BatchContig::Multi(hold)) = &queue[0] {
                                    (*id, BatchContig::Multi(hold.clone()))
                                } else {
                                    continue;
                                };
                                contigs.push(item);
                            }
                        }
                        sent += 1;
                        sender
                            .send((sent, (batch, contigs)))
                            .map_err(|_| Stopped::Asked.into())
                    },
                    sink,
                )
            });
            // One receive loop per thread even when nested parallel work steals a sibling.
            // Drop the receiver before joining the reader, including on failure.
            let run = move || {
                let incoming = Mutex::new(receiver);
                let started: Vec<_> = (0..threads).map(|_| AtomicBool::new(false)).collect();
                let halted = AtomicBool::new(false);
                (0..workers)
                    .into_par_iter()
                    .map(|_| {
                        let mut local = Vec::new();
                        let worker = rayon::current_thread_index().unwrap_or(0);
                        if started[worker].swap(true, Ordering::Relaxed) {
                            return Ok(local);
                        }
                        while !halted.load(Ordering::Relaxed) {
                            let next = lock(&incoming).recv();
                            let Ok((at, item)) = next else { break };
                            let result = work(item)
                                .inspect_err(|_| halted.store(true, Ordering::Relaxed))?;
                            local.push((at, result));
                        }
                        Ok::<_, ScreenError>(local)
                    })
                    .try_reduce(Vec::new, |mut left, right| {
                        left.extend(right);
                        Ok(left)
                    })
            };
            let done = install(pool, run);
            let read = reader
                .join()
                .unwrap_or_else(|panic| std::panic::resume_unwind(panic));
            let mut done = done?;
            done.sort_unstable_by_key(|&(at, _)| at);
            Ok((read?, done.into_iter().map(|(_, done)| done).collect()))
        })
    }

    /// The length the survey compares an entry with: its bases, or for an entry with more than
    /// one contig its shortest contig, as each contig is a query of its own.
    fn query_length(&self, entry: u32) -> u64 {
        self.shard.manifest().entries[entry as usize].shortest_contig
    }

    /// The name and length of an entry contig: the entry name, with the contig name when the
    /// entry has more than one contig.
    fn entry_contig(&self, (entry, contig): EntryContig) -> Result<(String, u64), ScreenError> {
        let record = &self.shard.manifest().entries[entry as usize];
        if record.contigs == 1 && contig == 0 {
            return Ok((record.name.clone(), record.bases));
        }
        let packed = self.shard.packed(entry)?;
        let range = packed.contig_range(contig as usize)?;
        let length = range.end - range.start;
        if record.contigs <= 1 {
            return Ok((record.name.clone(), length));
        }
        let contig_name = packed.contig_name(contig as usize)?;
        let contig_name = String::from_utf8_lossy(&contig_name);
        Ok((format!("{}/{contig_name}", record.name), length))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_support::{gated_shard, no_stop, random_bases, rng, test_shard};

    #[test]
    fn survey_worker_stack() {
        let sequence = random_bases(&mut rng(37), 128);
        let contigs = vec![("piece", sequence.clone()); 48 * 64];
        let pool = |threads| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .stack_size(2 << 20)
                .build()
                .unwrap()
        };
        let (serial, parallel) = (pool(1), pool(16));
        for build in [test_shard, gated_shard] {
            let directory = tempfile::tempdir().unwrap();
            let shard = build(directory.path(), &[vec![sequence.clone()]]);
            let path = super::super::tests::write_assembly(directory.path(), &contigs);
            let config = ScreenConfig {
                batch_bases: 64 * (128 + super::super::batch::SPACER),
                ..ScreenConfig::default()
            };
            let screen = Screener::new(&shard, config).unwrap();
            let run = |pool| {
                screen
                    .streamed_batches(&path, Some(pool), no_stop(), None, |(batch, _)| {
                        let (found, colors) = found_seeds(
                            shard.seed_file(),
                            &screen.filter,
                            &screen.seeder,
                            &batch,
                            no_stop(),
                        )?;
                        let hits: Vec<_> = found
                            .iter()
                            .map(|seed| {
                                assert_eq!(colors.entries(seed.stored.color_set), Some(&[0][..]));
                                (seed.hash, seed.piece, seed.stored)
                            })
                            .collect();
                        Ok((batch.pieces[0].contig, hits))
                    })
                    .unwrap()
                    .1
            };
            let expected = run(&serial);
            assert_eq!(expected.len(), 48);
            assert!(!expected[0].1.is_empty());
            assert_eq!(run(&parallel), expected);
            let failed = screen.streamed_batches(&path, Some(&parallel), no_stop(), None, |_| {
                Err::<(), _>(ScreenError::Input("survey".into()))
            });
            assert!(matches!(failed, Err(ScreenError::Input(_))));
        }
    }

    #[test]
    fn indexed_screen_parity() {
        use super::super::tests::write_assembly;
        use crate::seeds::reverse_complement;
        use crate::test_support::diverged;

        let dir = tempfile::tempdir().unwrap();
        let mut random = rng(3012);
        let first = random_bases(&mut random, 3000);
        let second = random_bases(&mut random, 3100);
        let tandem = [first.clone(), first.clone()].concat();
        let embedded = [
            random_bases(&mut random, 9000),
            second.clone(),
            random_bases(&mut random, 9000),
        ]
        .concat();
        let shard = test_shard(
            dir.path(),
            &[
                vec![first.clone(), second.clone()],
                vec![tandem],
                vec![embedded],
                vec![diverged(&mut random, &first, 0.994)],
            ],
        );
        let mut copy = reverse_complement(&second);
        copy.insert(1500, b'A');
        let file = write_assembly(dir.path(), &[("forward", first), ("reverse", copy)]);
        for (flank, margin, limit) in [
            (8192, None, false),
            (64, Some(0.001), false),
            (64, None, true),
        ] {
            let mut config = ScreenConfig {
                flank,
                closest_margin: margin,
                ..ScreenConfig::default()
            };
            config.rule.min_query_coverage = "0.05".parse().unwrap();
            if limit {
                config.align.max_fragment_bytes = 1;
                config.align.memory_budget = 32 << 20;
            }
            let mut screen = Screener::new(&shard, config).unwrap();
            // Exercise both paths even on hosts without a readable memory limit.
            if screen.reference.is_none() {
                screen.reference = RefIndex::build(&shard, &screen.config, 8 << 30);
            }
            assert!(screen.reference.is_some());
            let run = |screen: &Screener<'_>| {
                let mut entries = Vec::new();
                let summary = screen
                    .screen_assembly(&file, "assembly", no_stop(), &mut |entry| {
                        entries.push(entry);
                        Ok(())
                    })
                    .unwrap();
                assert_eq!(screen.anchor_budget.used(), 0);
                let mut cigars = Vec::new();
                for entry in &entries {
                    for part in &entry.primary {
                        let alignment = &part.fragment.alignment;
                        cigars.push((
                            alignment.strand,
                            crate::align::format_cigar(&alignment.runs),
                        ));
                    }
                }
                if limit {
                    assert!(summary.limited_entries > 0);
                } else {
                    assert!(cigars.iter().any(|(strand, _)| strand.is_reverse()));
                    assert!(summary.fragments > 0);
                }
                (
                    serde_json::to_vec(&entries).unwrap(),
                    cigars,
                    summary.fragments,
                    summary.alignments,
                    summary.limited_entries,
                )
            };
            let actual = run(&screen);
            screen.reference = None;
            assert_eq!(actual, run(&screen));
        }
    }

    #[test]
    fn batch_cache_lifetime() {
        use super::super::tests::{plasmids, write_assembly};

        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(1)
            .build()
            .unwrap();
        let entry = random_bases(&mut rng(809), 2_000);
        let mut copy = entry.clone();
        copy[800] = if copy[800] == b'A' { b'C' } else { b'A' };
        let entries = [("one", &entry[..]), ("two", &entry[..])];
        let run = |count: usize| {
            let directory = tempfile::tempdir().unwrap();
            let shard = plasmids(directory.path(), &entries[..count]);
            let path = write_assembly(directory.path(), &[("copy", copy.clone())]);
            let config = ScreenConfig {
                dedup_windows: false,
                ..ScreenConfig::default()
            };
            let screen = Screener::new(&shard, config).unwrap().with_pool(&pool);
            let mut reported = Vec::new();
            let summary = screen
                .screen_assembly(&path, "assembly", no_stop(), &mut |record| {
                    reported.push(record.primary);
                    Ok(())
                })
                .unwrap();
            assert_eq!(summary.limited_entries, 0);
            assert_eq!(reported.len(), count);
            let usage = lock(&screen.scratches)[0].cache_usage();
            (reported, usage)
        };
        let (single, usage) = run(1);
        assert_eq!(usage, None);
        let (double, usage) = run(2);
        assert_eq!(double[0], single[0]);
        assert_eq!(double[1], single[0]);
        let (hits, bytes) = usage.unwrap();
        assert!(hits > 0);
        assert_eq!(bytes, 0);
    }

    #[test]
    fn alignment_admission() {
        for threads in [1, 6, 8, 16, 64] {
            let screen = ScreenAdmission::new(threads, 8 << 30, 500_000);
            assert_eq!(screen.alignments.budget(), threads as u64);
        }
        let screen = ScreenAdmission::new(16, 0, 500_000);
        let permit = screen.alignments.try_one().unwrap();
        assert!(screen.alignments.try_one().is_none());
        drop(permit);
        assert!(screen.alignments.try_one().is_some());
    }

    #[test]
    fn retention_is_shared() {
        let screen = ScreenAdmission::new(8, 800, 500_000);
        let first = screen.retain(90);
        {
            let second = screen.retain(100);
            assert!(second.reserve(80));
            assert!(!first.reserve(21));
            assert!(first.reserve(20));
            second.release(5);
            assert!(first.reserve(5));
        }
        assert!(first.reserve(65));
        assert!(!first.reserve(1));
        drop(first);
        assert!(screen.retain(100).reserve(100));
        assert_eq!(ScreenAdmission::new(2, u64::MAX, 500_000).cap, 384 << 20);
    }
}
