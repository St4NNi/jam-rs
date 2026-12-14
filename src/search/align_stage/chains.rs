//! Aligning the chains of one window; a chain whose anchors already lie on an alignment of the
//! window is skipped.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::contig::{ContigJob, WindowOutput};
use super::paths::AlignedPath;
use super::place::query_room;
use super::window::PreparedWindow;
use super::{AlignStageConfig, AlignStageError, AlignStageWorkspace, resident_cell_budget};
use crate::align::{Alignment, AlignmentWorkspace, Chain, align_chain_cached, split_by_drift};
use rayon::prelude::*;

/// Query bases that the alignment of leftover anchors may reach beyond them on each side. Blocks
/// that one alignment would have joined lie closer than this, so the window of the second block
/// holds no part of the first.
const LEFTOVER_REACH: u64 = 64;

/// Initial drift-split chain parts from which independent batches align in parallel across worker
/// threads while committing results in exact chain order.
pub(crate) const PARALLEL_CHAINS_FROM: usize = 16;

/// Chain parts per thread in one speculative parallel batch.
const CHAINS_PER_THREAD: usize = 8;

/// Aligns every chain of `window`. Anchors that an alignment leaves out, such as a second
/// conserved block beyond a costly insertion, are aligned again on their own.
pub(super) fn align_chains(
    job: &ContigJob<'_>,
    window: &PreparedWindow,
    output: &mut WindowOutput,
    workspace: &mut AlignmentWorkspace,
    pool: &AlignStageWorkspace,
) -> Result<(), AlignStageError> {
    let config = job.config;
    let length = job.query.length();
    let fewest = job.query.table.fewest_anchors();
    let parts: Vec<Chain> = window
        .chains
        .iter()
        .flat_map(|chain| split_by_drift(chain, config.band.max_drift, fewest))
        .collect();
    let threads = rayon::current_num_threads();
    let resident_cells = resident_cell_budget(config.memory_budget, threads);
    if parts.len() < PARALLEL_CHAINS_FROM || threads <= 1 {
        for part in parts {
            align_with_leftovers(job, window, output, workspace, part, length)?;
        }
        return Ok(());
    }
    let batch_size = (CHAINS_PER_THREAD * threads).max(PARALLEL_CHAINS_FROM);
    for chunk in parts.chunks(batch_size) {
        let candidates: Vec<bool> = chunk
            .iter()
            .map(|part| !output.paths.redundant(part, length) && !chain_too_sparse(config, part))
            .collect();
        let computed: Vec<Option<Result<Option<Alignment>, crate::align::AlignmentError>>> = chunk
            .par_iter()
            .zip(candidates.par_iter())
            .map(|(part, &run)| {
                if !run || job.control.check().is_err() {
                    return None;
                }
                Some(pool.lend(|buffers| {
                    buffers.alignment.set_resident_cells(resident_cells);
                    align_chain_cached(
                        part,
                        &window.bases,
                        window.start,
                        &job.query.table,
                        config.band,
                        &mut buffers.alignment,
                        job.cache,
                        length,
                    )
                }))
            })
            .collect();
        for (part, precomputed) in chunk.iter().zip(computed) {
            job.control.check()?;
            if output.paths.redundant(part, length) {
                output.work.redundant_chains += 1;
                continue;
            }
            if chain_too_sparse(config, part) {
                continue;
            }
            let aligned = match precomputed {
                Some(result) => result?,
                None => align_chain_cached(
                    part,
                    &window.bases,
                    window.start,
                    &job.query.table,
                    config.band,
                    workspace,
                    job.cache,
                    length,
                )?,
            };
            if let Some(rest) = record_alignment(job, window, output, part, aligned)? {
                align_with_leftovers(job, window, output, workspace, rest, LEFTOVER_REACH)?;
            }
        }
    }
    Ok(())
}

/// Aligns one chain part and any uncovered leftover anchors iteratively in exact stack order.
fn align_with_leftovers(
    job: &ContigJob<'_>,
    window: &PreparedWindow,
    output: &mut WindowOutput,
    workspace: &mut AlignmentWorkspace,
    first: Chain,
    first_reach: u64,
) -> Result<(), AlignStageError> {
    let config = job.config;
    let length = job.query.length();
    let mut pending = vec![(first, first_reach)];
    while let Some((part, reach)) = pending.pop() {
        job.control.check()?;
        if output.paths.redundant(&part, length) {
            output.work.redundant_chains += 1;
            continue;
        }
        if chain_too_sparse(config, &part) {
            continue;
        }
        let aligned = align_chain_cached(
            &part,
            &window.bases,
            window.start,
            &job.query.table,
            config.band,
            workspace,
            job.cache,
            reach,
        )?;
        if let Some(rest) = record_alignment(job, window, output, &part, aligned)? {
            pending.push((rest, LEFTOVER_REACH));
        }
    }
    Ok(())
}

/// Whether the anchors of a chain are too few for the chain identity of `config`: at identity `p`
/// an anchor survives with chance `p^a`. Short chains are never judged, as too few anchors tell
/// nothing.
fn chain_too_sparse(config: &AlignStageConfig, chain: &Chain) -> bool {
    const MIN_ANCHORS: usize = 24;
    if config.min_chain_identity <= 0.0 || chain.anchors.len() < MIN_ANCHORS {
        return false;
    }
    let k = u64::from(config.anchors.a);
    let stride = u64::from(config.anchors.stride);
    let first = u64::from(chain.anchors[0].contig);
    let last = u64::from(chain.anchors[chain.anchors.len() - 1].contig);
    let sampled = ((last + k).saturating_sub(first) / stride).max(1);
    let density = (chain.anchors.len() as f64 / sampled as f64).min(1.0);
    density.powf(1.0 / k as f64) < config.min_chain_identity
}

/// Records the result of aligning `part`. When its alignment is kept, returns the anchors it
/// leaves out.
fn record_alignment(
    job: &ContigJob<'_>,
    window: &PreparedWindow,
    output: &mut WindowOutput,
    part: &Chain,
    aligned: Option<Alignment>,
) -> Result<Option<Chain>, AlignStageError> {
    output.work.chains += 1;
    let Some(alignment) = aligned else {
        return Ok(None);
    };
    output.work.alignments += 1;
    let path = AlignedPath::of(&alignment, window.bases.len() as u64, window.start);
    let room = query_room(alignment.query_interval, job.query);
    if !output.keep_or_widen(job, window, alignment, room)? {
        return Ok(None);
    }
    output.paths.add(&path);
    Ok(output
        .paths
        .uncovered(part, job.query.length(), job.query.table.fewest_anchors()))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::align::{Anchor, Strand, window_chains};
    use crate::decide::DecisionRule;
    use crate::search::align_stage::{AlignWork, PreparedQuery};
    use crate::seeds::reverse_complement;
    use crate::test_support::{no_stop, random_bases, rng, with_substitutions};

    fn chain(anchors: usize, spacing: u32) -> Chain {
        Chain {
            strand: Strand::Forward,
            anchors: (0..anchors as u32)
                .map(|i| Anchor {
                    strand: Strand::Forward,
                    contig: i * spacing,
                    query: i * spacing,
                })
                .collect(),
            offsets: (0..anchors as u32).map(|i| i * spacing).collect(),
            score: 100,
        }
    }

    #[test]
    fn sparse_chains_skipped() {
        let asked = AlignStageConfig {
            min_chain_identity: 0.9,
            ..AlignStageConfig::default()
        };
        // An anchor at every looked-up position: identity 1.
        assert!(!chain_too_sparse(&asked, &chain(30, 4)));
        // One anchor in 100 looked-up positions: about 0.74.
        assert!(chain_too_sparse(&asked, &chain(30, 400)));
        assert!(!chain_too_sparse(&asked, &chain(20, 400)));
        assert!(!chain_too_sparse(
            &AlignStageConfig::default(),
            &chain(30, 400)
        ));
    }

    #[test]
    fn parallel_chains_match_sequential() {
        let mut random = rng(0xc4a1_0001);
        let query = random_bases(&mut random, 400);
        let mut bases = random_bases(&mut random, 120);
        for copy in 0..24usize {
            let mutated = with_substitutions(&mut random, &query, 0.97);
            if copy % 2 == 0 {
                bases.extend_from_slice(&mutated);
            } else {
                bases.extend(reverse_complement(&mutated));
            }
            bases.extend(random_bases(&mut random, 80));
        }
        let config = AlignStageConfig::default();
        let prepared = PreparedQuery::new(&query, false, &config).unwrap();
        let mut anchor_buf = Vec::new();
        let chains = window_chains(
            &prepared.table,
            &bases,
            &mut anchor_buf,
            config.max_dense_bytes,
            config.max_examined,
            &|| false,
        )
        .unwrap()
        .chains;
        assert!(chains.len() >= PARALLEL_CHAINS_FROM, "{}", chains.len());
        let window = PreparedWindow {
            start: 0,
            bases: bases.clone(),
            chains,
            walks: Vec::new(),
            reverse: Vec::new(),
        };
        let directory = tempfile::tempdir().unwrap();
        let shard = crate::test_support::test_shard(directory.path(), &[vec![bases]]);
        let packed = shard.packed(0).unwrap();
        let rule = DecisionRule::default();
        let run = |threads: usize, candidates| {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap();
            let shared = AlignStageWorkspace::default();
            let mut job =
                ContigJob::new(&packed, 0, &prepared, &config, &rule, None, no_stop()).unwrap();
            let cache = AlignStageWorkspace::chain_cache(candidates, config.memory_budget);
            job.cache = cache.as_ref();
            let mut ws = AlignmentWorkspace::default();
            let mut output = WindowOutput {
                span: window.range(),
                step: 1024,
                grown: false,
                paths: super::super::paths::PathIndex::default(),
                fragments: Vec::new(),
                work: AlignWork::default(),
            };
            pool.install(|| align_chains(&job, &window, &mut output, &mut ws, &shared))
                .unwrap();
            (output.fragments, output.work, output.span, output.grown)
        };
        let seq = run(1, 511);
        assert_eq!(run(4, 511), seq);
        assert_eq!(run(4, 512), seq);
        assert!(seq.0.len() >= 24, "{}", seq.0.len());
    }
}
