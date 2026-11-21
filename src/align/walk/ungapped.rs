//! The ungapped alignment of a walk, and the probes that decide whether to align it again.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::dense::Walk;
use crate::align::BandConfig;
use crate::align::anchors::QueryTable;
use crate::align::cigar::{counts, push_run_len};
use crate::align::{
    Alignment, AlignmentError, EditOperation, EditRun, HIGH_BITS, Interval, bases_match,
    bases_match_mask_u64, first_high_bit_byte, known_bases,
};
use crate::seeds::base_code;
use rustc_hash::FxHashMap;

/// The ungapped alignment of one walk. `oriented` is the window on the walk's strand (the
/// reverse complement for the reverse strand); the window starts `offset` bases into the contig.
pub fn walk_alignment(
    walk: &Walk,
    oriented: &[u8],
    offset: u64,
    table: &QueryTable,
    config: BandConfig,
) -> Result<Alignment, AlignmentError> {
    let query = table.query();
    let length = query.len();
    let mut runs: Vec<EditRun> = Vec::new();
    let (mut matches, mut substitutions) = (0i64, 0i64);
    let (contig, mut at) = (walk.contig as usize, 0usize);
    while at < walk.length as usize {
        // The longest piece in which the query does not wrap.
        let from = (walk.query as usize + at) % length;
        let piece = (walk.length as usize - at).min(length - from);
        let (contig_piece, query_piece) = (
            &oriented[contig + at..contig + at + piece],
            &query[from..from + piece],
        );
        let mut step = 0;
        while step < piece {
            let equal = step;
            let mut swar_mismatch = false;
            while step + 8 <= piece {
                let cw = u64::from_ne_bytes(contig_piece[step..step + 8].try_into().unwrap());
                let qw = u64::from_ne_bytes(query_piece[step..step + 8].try_into().unwrap());
                let mismatch = (!bases_match_mask_u64(cw, qw)) & HIGH_BITS;
                if mismatch == 0 {
                    step += 8;
                } else {
                    step += first_high_bit_byte(mismatch);
                    swar_mismatch = true;
                    break;
                }
            }
            if !swar_mismatch {
                while step < piece && bases_match(contig_piece[step], query_piece[step]) {
                    step += 1;
                }
            }
            if step > equal {
                push_run_len(&mut runs, EditOperation::Match, (step - equal) as u64);
                matches += (step - equal) as i64;
            }
            if step < piece {
                push_run_len(&mut runs, EditOperation::Substitution, 1);
                (substitutions, step) = (substitutions + 1, step + 1);
            }
        }
        at += piece;
    }
    let score = i64::from(config.alignment.match_score) * matches
        + i64::from(config.alignment.mismatch_score) * substitutions;
    oriented_alignment(runs, score, walk, oriented.len(), offset)
}

/// Whether an end of `walk` can reach a conserved block on another diagonal: an exact k-mer
/// within the drift beyond the query end pairs with one beyond the contig end at another
/// distance. `distances` is reused scratch: the nearest and farthest distance of each query k-mer.
pub fn gap_continuation(
    walk: &Walk,
    oriented: &[u8],
    table: &QueryTable,
    config: BandConfig,
    distances: &mut FxHashMap<u64, (u32, u32)>,
) -> Result<bool, AlignmentError> {
    let query = table.query();
    let a = usize::from(table.anchors().a);
    let reach = config.max_drift as usize + a;
    for right in [false, true] {
        let contig = walk.contig as usize + if right { walk.length as usize } else { 0 };
        let edge = walk.query as usize + if right { walk.length as usize } else { 0 };
        let room = if table.circular() {
            query.len() - walk.length as usize
        } else if right {
            query.len() - edge
        } else {
            edge
        };
        let query_bases = room.min(reach);
        let contig_bases = if right {
            oriented.len().saturating_sub(contig)
        } else {
            contig
        }
        .min(reach);
        if query_bases < a || contig_bases < a {
            continue;
        }
        // The bases beyond the end, in query order; a k-mer's distance from the end counts the
        // bases between them. Borrow directly when the slice does not wrap across a circular
        // origin to avoid per-walk heap allocations.
        let query_from = if right {
            edge
        } else {
            edge + query.len() - query_bases
        };
        let from = query_from % query.len();
        let mut wrapped = Vec::new();
        let query_side: &[u8] = if from + query_bases <= query.len() {
            &query[from..from + query_bases]
        } else {
            wrapped.reserve_exact(query_bases);
            table.copy_bases(from as u64, query_bases as u64, &mut wrapped)?;
            &wrapped
        };
        let contig_side = if right {
            &oriented[contig..contig + contig_bases]
        } else {
            &oriented[contig - contig_bases..contig]
        };
        let distance = |at: usize, bases: usize| if right { at } else { bases - a - at };
        // The end continues on its own diagonal, as at a circular query's whole length.
        let (query_end, contig_end) = (
            &query_side[distance(0, query_bases)..][..a],
            &contig_side[distance(0, contig_bases)..][..a],
        );
        if query_end == contig_end && known_bases(query_end) {
            continue;
        }
        let mask = (1u64 << (2 * a)) - 1;
        distances.clear();
        let (mut code, mut run) = (0u64, 0usize);
        for (pos, &byte) in query_side.iter().enumerate() {
            if let Some(base) = base_code(byte) {
                code = ((code << 2) | u64::from(base)) & mask;
                run += 1;
                if run >= a {
                    let at = distance(pos + 1 - a, query_bases) as u32;
                    let span = distances.entry(code).or_insert((at, at));
                    *span = (span.0.min(at), span.1.max(at));
                }
            } else {
                (code, run) = (0, 0);
            }
        }
        (code, run) = (0, 0);
        for (pos, &byte) in contig_side.iter().enumerate() {
            if let Some(base) = base_code(byte) {
                code = ((code << 2) | u64::from(base)) & mask;
                run += 1;
                if run >= a {
                    let at = distance(pos + 1 - a, contig_bases) as u32;
                    // Another distance of the code exists when the nearest or the farthest differs.
                    if distances
                        .get(&code)
                        .is_some_and(|&(nearest, farthest)| nearest != at || farthest != at)
                    {
                        return Ok(true);
                    }
                }
            } else {
                (code, run) = (0, 0);
            }
        }
    }
    Ok(false)
}

/// Whether `alignment` pairs the query positions of `walk` within its contig positions, on its
/// strand. The walk comes from an alignment window of `window_length` bases that starts `offset`
/// bases into the contig.
pub fn holds_walk(
    alignment: &Alignment,
    walk: &Walk,
    window_length: usize,
    offset: u64,
    query_length: u64,
) -> bool {
    if alignment.strand != walk.strand {
        return false;
    }
    let (low, high) = (u64::from(walk.contig), u64::from(walk.contig + walk.length));
    let (low, high) = if walk.strand.is_reverse() {
        (window_length as u64 - high, window_length as u64 - low)
    } else {
        (low, high)
    };
    let contig = alignment.contig_interval;
    if offset + low < contig.start || offset + high > contig.end {
        return false;
    }
    // The query positions of the alignment may run on over the origin.
    let walk_query = Interval {
        start: u64::from(walk.query),
        end: u64::from(walk.query + walk.length),
    };
    walk_query.wrap(query_length).all(|piece| {
        alignment
            .query_interval
            .wrap(query_length)
            .any(|segment| segment.start <= piece.start && piece.end <= segment.end)
    })
}

/// The alignment of `runs` starting at the oriented window and query positions of `first`, in
/// contig positions. Query positions run on over the origin of a circular query.
pub(super) fn oriented_alignment(
    runs: Vec<EditRun>,
    score: i64,
    first: &Walk,
    window_length: usize,
    offset: u64,
) -> Result<Alignment, AlignmentError> {
    let counts = counts(&runs);
    let (contig_span, query_span) = (counts.contig_bases(), counts.query_bases());
    let low = u64::from(first.contig);
    let (start, end) = if first.strand.is_reverse() {
        let window_length = window_length as u64;
        (window_length - low - contig_span, window_length - low)
    } else {
        (low, low + contig_span)
    };
    let query_start = u64::from(first.query);
    Ok(Alignment {
        score: i32::try_from(score).map_err(|_| AlignmentError::LengthOverflow)?,
        strand: first.strand,
        query_interval: Interval::new(query_start, query_start + query_span)?,
        contig_interval: Interval::new(offset + start, offset + end)?,
        runs,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::align::{AnchorConfig, ChainConfig, Strand, format_cigar};
    use crate::test_support::{random_bases, rng};
    use rand::RngExt;

    #[test]
    fn walk_alignment_u64_matches_bytewise() {
        let mut random = rng(0x0a1c_51a9);
        let alphabet = b"ACGTacgtNnR";
        for circular in [false, true] {
            for len in 1..=65usize {
                let mut query = random_bases(&mut random, 48);
                for b in query.iter_mut().step_by(5) {
                    *b = b.to_ascii_lowercase();
                }
                query[13] = b'N';
                let q_start = if circular {
                    random.random_range(0..query.len())
                } else {
                    0
                };
                let walk_len = if circular {
                    len.min(query.len())
                } else {
                    len.min(query.len() - q_start)
                };
                let mut contig = Vec::with_capacity(walk_len + 10);
                contig.extend_from_slice(b"ACGT");
                for step in 0..walk_len {
                    let qb = query[(q_start + step) % query.len()];
                    let cb = if random.random_bool(0.2) {
                        alphabet[random.random_range(0..alphabet.len())]
                    } else if random.random_bool(0.35) {
                        qb.to_ascii_lowercase()
                    } else {
                        qb.to_ascii_uppercase()
                    };
                    contig.push(cb);
                }
                let table = QueryTable::new(
                    &query,
                    circular,
                    AnchorConfig::default(),
                    ChainConfig::default(),
                )
                .unwrap();
                let walk = Walk {
                    strand: Strand::Forward,
                    contig: 4,
                    query: q_start as u32,
                    length: walk_len as u32,
                };
                let got =
                    walk_alignment(&walk, &contig, 10, &table, BandConfig::default()).unwrap();
                // Byte-by-byte oracle.
                let mut ops = Vec::with_capacity(walk_len);
                let mut m = 0i64;
                let mut x = 0i64;
                for step in 0..walk_len {
                    if bases_match(contig[4 + step], query[(q_start + step) % query.len()]) {
                        ops.push(EditOperation::Match);
                        m += 1;
                    } else {
                        ops.push(EditOperation::Substitution);
                        x += 1;
                    }
                }
                let expected_runs = crate::align::cigar::runs_of(&ops).unwrap();
                let cfg = BandConfig::default().alignment;
                let expected_score = i32::try_from(
                    i64::from(cfg.match_score) * m + i64::from(cfg.mismatch_score) * x,
                )
                .unwrap();
                assert_eq!(got.score, expected_score);
                assert_eq!(
                    format_cigar(&got.runs),
                    format_cigar(&expected_runs),
                    "circular {circular} len {walk_len}"
                );
            }
        }
    }
}
