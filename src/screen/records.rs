//! The output records of a screen: one entry record for each entry contig found in an assembly,
//! and one summary record for each assembly. Both are written as JSON lines.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::ScreenError;
use crate::align::{EditCounts, EditOperation, Interval};
use crate::decide::{DecisionRule, Fragment, SelectedFragment};
use serde::Serialize;
use std::collections::{HashMap, HashSet};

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
            let counts = alignment.counts();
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

    /// Applies exact fragment deduplication, per-fragment identity filtering, counted-contig union
    /// share filtering, pooled identity, and paired plasmid coverage validation to `entry`.
    pub fn apply(self, mut entry: ScreenEntry, rule: &DecisionRule) -> Option<ScreenEntry> {
        if !self.is_active() {
            return Some(entry);
        }
        let original_count = entry.primary.len() + entry.alternatives.len();
        // 1. Exact fragment deduplication, preferring primary status when identical fragments exist.
        let mut deduped: Vec<(bool, u64, Fragment)> = Vec::with_capacity(original_count);
        let mut push_dedup = |is_primary: bool, new_bases: u64, fragment: Fragment| {
            if let Some(existing) = deduped.iter_mut().find(|(_, _, f)| *f == fragment) {
                if is_primary {
                    existing.0 = true;
                    existing.1 = existing.1.max(new_bases);
                }
            } else {
                deduped.push((is_primary, new_bases, fragment));
            }
        };
        for selected in std::mem::take(&mut entry.primary) {
            push_dedup(true, selected.new_bases, selected.fragment);
        }
        for alt in std::mem::take(&mut entry.alternatives) {
            push_dedup(false, 0, alt);
        }

        // 2. Per-fragment identity check.
        if let Some(min_frag) = self.min_fragment_identity {
            deduped.retain(|(_, _, fragment)| {
                let counts = fragment.alignment.counts();
                counts.columns() > 0 && counts.reaches_identity(min_frag)
            });
        }
        if deduped.is_empty() {
            return None;
        }

        // 3. Counted-contig union share check.
        let contig_lengths: HashMap<u32, u64> =
            entry.contigs.iter().map(|c| (c.id, c.length)).collect();
        let union_aligned = contig_union_aligned(deduped.iter().map(|(_, _, f)| f));
        if let Some(min_share) = self.min_contig_share {
            let allowed: HashSet<u32> = union_aligned
                .iter()
                .filter(|&(&contig, &aligned)| {
                    contig_lengths
                        .get(&contig)
                        .is_some_and(|&len| len > 0 && aligned as f64 >= min_share * len as f64)
                })
                .map(|(&contig, _)| contig)
                .collect();
            deduped.retain(|(_, _, fragment)| allowed.contains(&fragment.contig_index));
        }
        if deduped.is_empty() {
            return None;
        }

        // 4. Pooled identity over all kept deduplicated fragments.
        let mut pooled = EditCounts::default();
        for (_, _, fragment) in &deduped {
            pooled += fragment.alignment.counts();
        }
        if let Some(min_pooled) = self.min_pooled_identity
            && (pooled.columns() == 0 || !pooled.reaches_identity(min_pooled))
        {
            return None;
        }

        // 5. Paired plasmid coverage over kept fragments.
        let covered = covered_query_union(deduped.iter().map(|(_, _, f)| f));
        let covered_bases = Interval::total_length(&covered);
        let required = rule.min_query_coverage.required_bases(entry.entry_length);
        if covered_bases < required {
            return None;
        }

        let kept_aligned = contig_union_aligned(deduped.iter().map(|(_, _, f)| f));
        let dropped_any = deduped.len() != original_count;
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
        entry.contigs.retain_mut(|contig| {
            let Some(&aligned) = kept_aligned.get(&contig.id) else {
                return false;
            };
            contig.aligned = aligned;
            true
        });
        if dropped_any {
            entry.covered_bases = covered_bases;
            entry.query_coverage = covered_bases as f64 / entry.entry_length.max(1) as f64;
            entry.matches = pooled.matches;
            entry.substitutions = pooled.substitutions;
            entry.insertions = pooled.insertions;
            entry.deletions = pooled.deletions;
            entry.identity = pooled.identity();
            entry.gaps = query_gaps(&covered, entry.entry_length);
        }
        Some(entry)
    }
}

fn contig_union_aligned<'a>(fragments: impl Iterator<Item = &'a Fragment>) -> HashMap<u32, u64> {
    let mut by_contig: HashMap<u32, Vec<Interval>> = HashMap::new();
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

fn covered_query_union<'a>(fragments: impl Iterator<Item = &'a Fragment>) -> Vec<Interval> {
    let mut intervals = Vec::new();
    for fragment in fragments {
        let segments = &fragment.query_segments;
        let mut offset = 0u64;
        for run in &fragment.alignment.runs {
            let length = u64::from(run.length);
            match run.operation {
                EditOperation::Match | EditOperation::Substitution => {
                    let mut rem_off = offset;
                    let mut rem_len = length;
                    for segment in segments {
                        if rem_off >= segment.len() {
                            rem_off -= segment.len();
                            continue;
                        }
                        let take = rem_len.min(segment.len() - rem_off);
                        let start = segment.start + rem_off;
                        if let Ok(span) = Interval::new(start, start + take) {
                            intervals.push(span);
                        }
                        rem_len -= take;
                        rem_off = 0;
                        if rem_len == 0 {
                            break;
                        }
                    }
                    offset += length;
                }
                EditOperation::Insertion => offset += length,
                EditOperation::Deletion => {}
            }
        }
    }
    Interval::union(intervals)
}

fn query_gaps(covered: &[Interval], query_length: u64) -> Vec<Interval> {
    let mut gaps = Vec::new();
    let mut cursor = 0u64;
    for span in covered {
        if span.start > cursor
            && let Ok(gap) = Interval::new(cursor, span.start)
        {
            gaps.push(gap);
        }
        cursor = cursor.max(span.end);
    }
    if cursor < query_length
        && let Ok(gap) = Interval::new(cursor, query_length)
    {
        gaps.push(gap);
    }
    gaps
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
