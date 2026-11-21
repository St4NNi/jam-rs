//! The output records of a screen: one entry record for each entry contig found in an assembly,
//! and one summary record for each assembly. Both are written as JSON lines.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::ScreenError;
use crate::align::{EditCounts, EditOperation, Interval};
use crate::decide::{DecisionRule, Fragment, SelectedFragment};
use crate::{FastMap, FastSet};
use serde::Serialize;

/// An entry contig (the query of the screen) found in an assembly.
#[derive(Clone, Debug, Serialize)]
pub struct ScreenEntry {
    /// Always `entry`.
    #[serde(rename = "type")]
    pub kind: &'static str,
    /// The entry name, followed by `/` and the contig name when the entry has more than one
    /// contig.
    pub entry: String,
    /// Bases of the entry contig.
    pub entry_length: u64,
    pub assembly: String,
    /// Bases of the entry contig covered by the mosaic, and their share of it.
    pub covered_bases: u64,
    pub query_coverage: f64,
    /// Matches over alignment columns of the covered query bases, each counted once.
    pub identity: f64,
    pub matches: u64,
    pub substitutions: u64,
    pub insertions: u64,
    pub deletions: u64,
    /// The assembly contigs that the fragments of the mosaic lie on, by id.
    pub contigs: Vec<ScreenContig>,
    /// The fragments of the mosaic: query intervals on the entry contig, contig intervals on the
    /// assembly contig named by `contig_index` (its id), CIGAR with the assembly contig as the
    /// reference.
    pub primary: Vec<SelectedFragment>,
    pub alternatives: Vec<Fragment>,
    /// The stretches of the entry contig that no fragment covers.
    pub gaps: Vec<Interval>,
}

/// A fragment in a compact record: assembly contig id, contig start and end, strand (`+` or `-`),
/// entry contig start and end, identity, matches, and 1 for a fragment of the mosaic or 0 for an
/// alternative.
pub type CompactFragment = (u32, u64, u64, &'static str, u64, u64, f64, u64, u8);

/// An assembly contig in a compact record: id, name, length, aligned bases, identity, score, best
/// score and entries, as in `ScreenContig`.
pub type CompactContig = (u32, String, u64, u64, f64, f64, f64, u32);

/// An entry record without alignments, for large result sets: the fields of `ScreenEntry`, its
/// contigs and its fragments as arrays, and no CIGAR or gaps.
#[derive(Clone, Debug, Serialize)]
pub struct CompactEntry {
    /// Always `pair`.
    #[serde(rename = "type")]
    pub kind: &'static str,
    pub entry: String,
    pub entry_length: u64,
    pub assembly: String,
    pub covered_bases: u64,
    pub query_coverage: f64,
    pub identity: f64,
    pub matches: u64,
    pub substitutions: u64,
    pub insertions: u64,
    pub deletions: u64,
    pub contigs: Vec<CompactContig>,
    pub fragments: Vec<CompactFragment>,
}

impl From<ScreenEntry> for CompactEntry {
    fn from(entry: ScreenEntry) -> Self {
        let round = |value: f64| (value * 1e4).round() / 1e4;
        let fragment = |fragment: &Fragment, primary: u8| {
            let alignment = &fragment.alignment;
            let strand = if alignment.strand.is_reverse() {
                "-"
            } else {
                "+"
            };
            let (query, contig) = (alignment.query_interval, alignment.contig_interval);
            let counts = fragment.counts();
            let (matches, identity) = (counts.matches, round(counts.identity()));
            let contig_id = fragment.contig_index;
            (
                contig_id,
                contig.start,
                contig.end,
                strand,
                query.start,
                query.end,
                identity,
                matches,
                primary,
            )
        };
        let primary = entry
            .primary
            .iter()
            .map(|selected| fragment(&selected.fragment, 1));
        let alternatives = entry.alternatives.iter().map(|other| fragment(other, 0));
        let contigs = (entry.contigs.into_iter())
            .map(|c| {
                let (identity, score, best) =
                    (round(c.identity), round(c.score), round(c.best_score));
                (
                    c.id, c.name, c.length, c.aligned, identity, score, best, c.entries,
                )
            })
            .collect();
        Self {
            kind: "pair",
            fragments: primary.chain(alternatives).collect(),
            contigs,
            entry: entry.entry,
            entry_length: entry.entry_length,
            assembly: entry.assembly,
            covered_bases: entry.covered_bases,
            query_coverage: entry.query_coverage,
            identity: entry.identity,
            matches: entry.matches,
            substitutions: entry.substitutions,
            insertions: entry.insertions,
            deletions: entry.deletions,
        }
    }
}

/// An assembly contig that a reported entry contig lies on.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct ScreenContig {
    /// The id of the contig: its rank among the searched contigs of the assembly.
    pub id: u32,
    /// The first word of the FASTA header.
    pub name: String,
    pub length: u64,
    /// Bases of the contig in the fragments of the mosaic, counted once.
    pub aligned: u64,
    /// Matches over columns of all fragments of the contig with the entry contig.
    pub identity: f64,
    /// How close the entry contig is to the contig: the aligned share of the contig times the
    /// identity. `best_score` is the highest score any entry contig reaches for this contig in the
    /// assembly, so a loose screen can be reduced to the closest entries later.
    pub score: f64,
    pub best_score: f64,
    /// The entry contigs that this contig counts for in the assembly, this one included. A contig
    /// that counts for many (an insertion sequence, a common backbone) says little about any one.
    pub entries: u32,
}

/// The summary of one screened assembly.
#[derive(Clone, Debug, Default, PartialEq, Serialize)]
pub struct AssemblySummary {
    /// Always `assembly`.
    #[serde(rename = "type")]
    pub kind: &'static str,
    pub assembly: String,
    /// Searched contigs and their bases, and contigs skipped as too short or unknown.
    pub contigs: u64,
    pub bases: u64,
    pub skipped_contigs: u64,
    pub batches: u64,
    /// Entries that enough contigs share enough seeds with to be aligned.
    pub surveyed_entries: u64,
    /// Entries aligned in a batch, counted once per batch.
    pub aligned_entries: u64,
    /// Fragments after the cut at contig borders.
    pub fragments: u64,
    pub alignments: u64,
    pub reported_entries: u64,
    /// Contigs that share enough seeds with a kept entry, and their bases.
    pub matched_contigs: u64,
    pub matched_bases: u64,
    /// Contigs that reported entry contigs lie on, and their bases.
    pub reported_contigs: u64,
    pub reported_bases: u64,
    /// Wall time of the survey and of the alignments.
    pub survey_seconds: f64,
    pub align_seconds: f64,
    /// Entries of a batch decided within their limits, as the memory budget could not raise a
    /// limit they passed; they may have lost fragments. Counted once per batch, written only
    /// when some were.
    #[serde(skip_serializing_if = "is_zero")]
    pub limited_entries: u64,
    /// Entries that passed the decision rule before an in-process acceptance filter; written only
    /// when an acceptance filter is configured.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub raw_reported_entries: Option<u64>,
    /// Entries dropped by the in-process acceptance filter; written only when non-zero.
    #[serde(skip_serializing_if = "is_zero")]
    pub filtered_entries: u64,
}

/// In-process exact acceptance filter applied to `ScreenEntry` records before output so rejected
/// pairs never reach disk while exact raw and accepted counts stay in `AssemblySummary`.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct AcceptFilter {
    /// Minimum per-fragment identity (`matches / columns`) required to keep a fragment.
    pub min_fragment_identity: Option<f64>,
    /// Minimum pooled identity (`sum(matches) / sum(columns)`) across kept deduplicated fragments.
    pub min_pooled_identity: Option<f64>,
    /// Minimum counted-contig union share (`union_aligned_bases / contig_length`) over kept
    /// fragments.
    pub min_contig_share: Option<f64>,
}

/// Fixed-point denominator matching `decide::segments::SCALE` so threshold checks at 9 decimal
/// places never suffer IEEE-754 rounding rejections (e.g. 55/100 vs 0.55 or 243/300 vs 0.81).
const RATIO_SCALE: i128 = 1_000_000_000;

fn limit_steps(limit: f64) -> i128 {
    (limit.clamp(0.0, 1.0) * RATIO_SCALE as f64).round() as i128
}

/// Exact integer comparison for `numerator / denominator >= limit` (rounded to 1e-9 steps).
fn reaches_ratio(numerator: u64, denominator: u64, limit: f64) -> bool {
    denominator > 0
        && i128::from(numerator) * RATIO_SCALE >= limit_steps(limit) * i128::from(denominator)
}

type FragDedupKey = (u32, u64, u64, bool, Vec<(u64, u64)>, Vec<(u8, u32)>);

fn fragment_dedup_key(fragment: &Fragment) -> FragDedupKey {
    let aln = &fragment.alignment;
    let segments = fragment
        .query_segments
        .iter()
        .map(|s| (s.start, s.end))
        .collect();
    let runs = aln
        .runs
        .iter()
        .map(|r| {
            let op = match r.operation() {
                EditOperation::Match => 0u8,
                EditOperation::Substitution => 1,
                EditOperation::Insertion => 2,
                EditOperation::Deletion => 3,
            };
            (op, r.length())
        })
        .collect();
    (
        fragment.contig_index,
        aln.contig_interval.start,
        aln.contig_interval.end,
        aln.strand.is_reverse(),
        segments,
        runs,
    )
}

impl AcceptFilter {
    /// Whether any acceptance threshold is configured.
    pub fn is_active(self) -> bool {
        self.min_fragment_identity.is_some()
            || self.min_pooled_identity.is_some()
            || self.min_contig_share.is_some()
    }

    /// Validates that configured thresholds are finite and within `0.0..=1.0`.
    pub fn validate(self) -> Result<(), ScreenError> {
        for value in [
            self.min_fragment_identity,
            self.min_pooled_identity,
            self.min_contig_share,
        ]
        .into_iter()
        .flatten()
        {
            if !value.is_finite() || !(0.0..=1.0).contains(&value) {
                return Err(ScreenError::InvalidConfig(
                    "acceptance filter thresholds must be from 0 to 1",
                ));
            }
        }
        Ok(())
    }

    /// Applies exact fragment deduplication, per-fragment identity filtering, per-contig union
    /// share and pooled identity filtering, overall pooled identity, and mosaic recomputation to
    /// `entry`.
    pub fn apply(self, mut entry: ScreenEntry, rule: &DecisionRule) -> Option<ScreenEntry> {
        if !self.is_active() {
            return Some(entry);
        }
        let original_count = entry.primary.len() + entry.alternatives.len();
        // 1. O(N) exact fragment deduplication via FastSet, visiting primary before alternatives.
        let mut seen: FastSet<FragDedupKey> =
            FastSet::with_capacity_and_hasher(original_count, Default::default());
        let mut deduped: Vec<(bool, u64, Fragment)> = Vec::with_capacity(original_count);
        for selected in std::mem::take(&mut entry.primary) {
            if seen.insert(fragment_dedup_key(&selected.fragment)) {
                deduped.push((true, selected.new_bases, selected.fragment));
            }
        }
        for alt in std::mem::take(&mut entry.alternatives) {
            if seen.insert(fragment_dedup_key(&alt)) {
                deduped.push((false, 0, alt));
            }
        }

        // 2. Per-fragment identity check using exact scaled integer math.
        if let Some(min_frag) = self.min_fragment_identity {
            deduped.retain(|(_, _, fragment)| {
                let counts = fragment.counts();
                reaches_ratio(counts.matches, counts.columns(), min_frag)
            });
        }
        if deduped.is_empty() {
            return None;
        }

        // 3. Per-contig union share AND per-contig pooled identity check.
        let contig_lengths: FastMap<u32, u64> =
            entry.contigs.iter().map(|c| (c.id, c.length)).collect();
        if self.min_contig_share.is_some() || self.min_pooled_identity.is_some() {
            let union_aligned = contig_union_aligned(deduped.iter().map(|(_, _, f)| f));
            let per_contig = contig_edit_counts(deduped.iter().map(|(_, _, f)| f));
            let allowed: FastSet<u32> = union_aligned
                .iter()
                .filter(|&(&contig, &aligned)| {
                    let share_ok = self.min_contig_share.is_none_or(|min_share| {
                        contig_lengths
                            .get(&contig)
                            .is_some_and(|&len| reaches_ratio(aligned, len, min_share))
                    });
                    let id_ok = self.min_pooled_identity.is_none_or(|min_pooled| {
                        per_contig.get(&contig).is_some_and(|counts| {
                            reaches_ratio(counts.matches, counts.columns(), min_pooled)
                        })
                    });
                    share_ok && id_ok
                })
                .map(|(&contig, _)| contig)
                .collect();
            deduped.retain(|(_, _, fragment)| allowed.contains(&fragment.contig_index));
        }
        if deduped.is_empty() {
            return None;
        }

        // 4. Overall pooled identity across kept deduplicated fragments.
        if let Some(min_pooled) = self.min_pooled_identity {
            let mut pooled = EditCounts::default();
            for (_, _, fragment) in &deduped {
                pooled += fragment.counts();
            }
            if !reaches_ratio(pooled.matches, pooled.columns(), min_pooled) {
                return None;
            }
        }

        let dropped_any = deduped.len() != original_count;
        if !dropped_any {
            if !rule
                .min_query_coverage
                .accepts(entry.covered_bases, entry.entry_length)
            {
                return None;
            }
            for (is_primary, new_bases, fragment) in deduped {
                if is_primary {
                    entry.primary.push(SelectedFragment {
                        new_bases,
                        fragment,
                    });
                } else {
                    entry.alternatives.push(fragment);
                }
            }
            return Some(entry);
        }

        // 5. Rebuild the mosaic over surviving fragments so primary promotion, alternatives, gaps,
        // non-overlapping mosaic counts, and contig stats remain strictly consistent.
        let kept_fragments: Vec<Fragment> = deduped.into_iter().map(|(_, _, f)| f).collect();
        let rebuild_rule = DecisionRule {
            min_query_coverage: rule.min_query_coverage,
            min_identity: rule.min_identity,
            min_fragment_identity: 0.0,
            min_fragment_columns: 1,
            min_contig_coverage: 0.0,
            min_contig_identity: 0.0,
        };
        let decision = rebuild_rule
            .decide(entry.entry_length, kept_fragments, &[], || false, |_| 0)
            .ok()?;
        if !decision.qualifies || decision.mosaic.primary.is_empty() {
            return None;
        }
        let mosaic = decision.mosaic;
        let counts = decision.counts;
        entry.primary = mosaic.primary;
        entry.alternatives = mosaic.alternatives;
        entry.covered_bases = mosaic.covered_bases;
        entry.query_coverage = mosaic.covered_bases as f64 / entry.entry_length.max(1) as f64;
        entry.matches = counts.matches;
        entry.substitutions = counts.substitutions;
        entry.insertions = counts.insertions;
        entry.deletions = counts.deletions;
        entry.identity = counts.identity();
        entry.gaps = mosaic.gaps;

        let all_frags = || {
            entry
                .primary
                .iter()
                .map(|selected| &selected.fragment)
                .chain(&entry.alternatives)
        };
        let kept_aligned = contig_union_aligned(all_frags());
        let kept_counts = contig_edit_counts(all_frags());
        entry.contigs.retain_mut(|contig| {
            let Some(&aligned) = kept_aligned.get(&contig.id) else {
                return false;
            };
            let contig_counts = kept_counts.get(&contig.id).copied().unwrap_or_default();
            contig.aligned = aligned;
            contig.identity = contig_counts.identity();
            contig.score = (aligned as f64 / contig.length.max(1) as f64) * contig.identity;
            true
        });
        Some(entry)
    }
}

fn contig_union_aligned<'a>(fragments: impl Iterator<Item = &'a Fragment>) -> FastMap<u32, u64> {
    let mut by_contig: FastMap<u32, Vec<Interval>> = FastMap::default();
    for fragment in fragments {
        by_contig
            .entry(fragment.contig_index)
            .or_default()
            .push(fragment.alignment.contig_interval);
    }
    by_contig
        .into_iter()
        .map(|(contig, intervals)| (contig, Interval::total_length(&Interval::union(intervals))))
        .collect()
}

fn contig_edit_counts<'a>(
    fragments: impl Iterator<Item = &'a Fragment>,
) -> FastMap<u32, EditCounts> {
    let mut by_contig: FastMap<u32, EditCounts> = FastMap::default();
    for fragment in fragments {
        *by_contig.entry(fragment.contig_index).or_default() += fragment.counts();
    }
    by_contig
}

fn is_zero(count: &u64) -> bool {
    *count == 0
}

/// An assembly that could not be screened; the other assemblies go on.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct AssemblyFailure {
    /// Always `failed`.
    #[serde(rename = "type")]
    pub kind: &'static str,
    pub assembly: String,
    /// What went wrong.
    pub error: String,
}

impl AssemblyFailure {
    /// The failure record of `assembly`.
    pub fn new(assembly: &str, error: &dyn std::error::Error) -> Self {
        Self {
            kind: "failed",
            assembly: assembly.to_string(),
            error: error.to_string(),
        }
    }
}
