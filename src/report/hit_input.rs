//! Input reader for `jam hit-table`: streams `ScreenEntry` records from native binary screen
//! files (`JAMBIN01`), plain JSONL, or gzipped JSONL (supporting both full `entry` and compact
//! `pair` records).
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::binary::{BinaryError, BinaryScreenReader, MAGIC, ScreenRecord};
use crate::align::{Alignment, EditOperation, EditRun, Interval, Strand};
use crate::decide::{Fragment, SelectedFragment};
use crate::screen::{ScreenContig, ScreenEntry};
use serde::Deserialize;
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::Path;

/// Streams every `ScreenEntry` from `path` (native `.jambin`, plain JSONL, or `.jsonl.gz`) into
/// `visit`, skipping `assembly` summary and `failed` lines.
pub fn stream_screen_entries(
    path: &Path,
    mut visit: impl FnMut(ScreenEntry) -> Result<(), BinaryError>,
) -> Result<(), BinaryError> {
    let mut file = File::open(path)?;
    let mut head = [0u8; 8];
    let read = read_prefix(&mut file, &mut head)?;
    drop(file);
    if read >= 8 && head == MAGIC {
        let file = File::open(path)?;
        let mut reader = BinaryScreenReader::open(BufReader::new(file))?;
        return reader.visit_all(|record| match record {
            ScreenRecord::Entry(entry) => visit(entry),
            ScreenRecord::Summary(_) | ScreenRecord::Failure(_) => Ok(()),
        });
    }
    let file = File::open(path)?;
    let buffered = BufReader::with_capacity(1 << 20, file);
    let reader: Box<dyn BufRead> = if read >= 2 && head[..2] == [0x1f, 0x8b] {
        Box::new(BufReader::with_capacity(
            1 << 20,
            flate2::bufread::MultiGzDecoder::new(buffered),
        ))
    } else {
        Box::new(buffered)
    };
    for line in reader.lines() {
        let line = line?;
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        if let Some(entry) = parse_json_line(trimmed)? {
            visit(entry)?;
        }
    }
    Ok(())
}

fn read_prefix(file: &mut File, buf: &mut [u8]) -> std::io::Result<usize> {
    let mut total = 0;
    while total < buf.len() {
        let n = file.read(&mut buf[total..])?;
        if n == 0 {
            break;
        }
        total += n;
    }
    Ok(total)
}

#[derive(Deserialize)]
struct TypeProbe {
    #[serde(rename = "type")]
    kind: String,
}

#[derive(Deserialize)]
struct JsonContig {
    id: u32,
    name: String,
    length: u64,
    aligned: u64,
    identity: f64,
    score: f64,
    best_score: f64,
    entries: u32,
}

#[derive(Deserialize)]
struct JsonAlignment {
    score: i32,
    strand: Strand,
    query_interval: Interval,
    contig_interval: Interval,
    cigar: String,
}

#[derive(Deserialize)]
struct JsonFragment {
    contig_index: u32,
    query_segments: Vec<Interval>,
    alignment: JsonAlignment,
}

#[derive(Deserialize)]
struct JsonSelected {
    new_bases: u64,
    fragment: JsonFragment,
}

#[derive(Deserialize)]
struct JsonEntry {
    entry: String,
    entry_length: u64,
    assembly: String,
    covered_bases: u64,
    query_coverage: f64,
    identity: f64,
    matches: u64,
    substitutions: u64,
    insertions: u64,
    deletions: u64,
    contigs: Vec<JsonContig>,
    primary: Vec<JsonSelected>,
    #[serde(default)]
    alternatives: Vec<JsonFragment>,
    #[serde(default)]
    gaps: Vec<Interval>,
}

type JsonCompactContig = (u32, String, u64, u64, f64, f64, f64, u32);
type JsonCompactFragment = (u32, u64, u64, String, u64, u64, f64, u64, u8);

#[derive(Deserialize)]
struct JsonPair {
    entry: String,
    entry_length: u64,
    assembly: String,
    covered_bases: u64,
    query_coverage: f64,
    identity: f64,
    matches: u64,
    substitutions: u64,
    insertions: u64,
    deletions: u64,
    contigs: Vec<JsonCompactContig>,
    fragments: Vec<JsonCompactFragment>,
}

fn parse_json_line(line: &str) -> Result<Option<ScreenEntry>, BinaryError> {
    let probe: TypeProbe = serde_json::from_str(line)
        .map_err(|_| BinaryError::Corrupt("invalid JSON line in screen input"))?;
    match probe.kind.as_str() {
        "entry" => {
            let parsed: JsonEntry = serde_json::from_str(line)
                .map_err(|_| BinaryError::Corrupt("invalid entry JSON record"))?;
            let primary = parsed
                .primary
                .into_iter()
                .map(|s| {
                    Ok(SelectedFragment {
                        new_bases: s.new_bases,
                        fragment: into_fragment(s.fragment)?,
                    })
                })
                .collect::<Result<Vec<_>, BinaryError>>()?;
            let alternatives = parsed
                .alternatives
                .into_iter()
                .map(into_fragment)
                .collect::<Result<Vec<_>, BinaryError>>()?;
            Ok(Some(ScreenEntry {
                kind: "entry",
                entry: parsed.entry,
                entry_length: parsed.entry_length,
                assembly: parsed.assembly,
                covered_bases: parsed.covered_bases,
                query_coverage: parsed.query_coverage,
                identity: parsed.identity,
                matches: parsed.matches,
                substitutions: parsed.substitutions,
                insertions: parsed.insertions,
                deletions: parsed.deletions,
                contigs: parsed
                    .contigs
                    .into_iter()
                    .map(|c| ScreenContig {
                        id: c.id,
                        name: c.name,
                        length: c.length,
                        aligned: c.aligned,
                        identity: c.identity,
                        score: c.score,
                        best_score: c.best_score,
                        entries: c.entries,
                    })
                    .collect(),
                primary,
                alternatives,
                gaps: parsed.gaps,
            }))
        }
        "pair" => {
            let parsed: JsonPair = serde_json::from_str(line)
                .map_err(|_| BinaryError::Corrupt("invalid pair JSON record"))?;
            let mut primary = Vec::new();
            let mut alternatives = Vec::new();
            for (cid, c_start, c_end, strand_str, q_start, q_end, _id, matches, is_primary) in
                parsed.fragments
            {
                let strand = if strand_str == "-" {
                    Strand::Reverse
                } else {
                    Strand::Forward
                };
                let q_int = Interval::new(q_start, q_end)
                    .map_err(|_| BinaryError::Corrupt("invalid pair query interval"))?;
                let c_int = Interval::new(c_start, c_end)
                    .map_err(|_| BinaryError::Corrupt("invalid pair contig interval"))?;
                let q_len = q_int.len();
                let c_len = c_int.len();
                let paired = q_len.min(c_len);
                let m = matches.min(paired);
                let x = paired - m;
                let mut runs = Vec::new();
                push_cigar_run(&mut runs, EditOperation::Match, m);
                push_cigar_run(&mut runs, EditOperation::Substitution, x);
                if q_len > c_len {
                    push_cigar_run(&mut runs, EditOperation::Insertion, q_len - c_len);
                } else if c_len > q_len {
                    push_cigar_run(&mut runs, EditOperation::Deletion, c_len - q_len);
                }
                let alignment = Alignment {
                    score: 0,
                    strand,
                    query_interval: q_int,
                    contig_interval: c_int,
                    runs,
                };
                alignment
                    .validate()
                    .map_err(|_| BinaryError::Corrupt("invalid synthesized pair CIGAR"))?;
                let frag = Fragment {
                    contig_index: cid,
                    query_segments: vec![q_int],
                    alignment,
                };
                if is_primary != 0 {
                    primary.push(SelectedFragment {
                        new_bases: q_int.len(),
                        fragment: frag,
                    });
                } else {
                    alternatives.push(frag);
                }
            }
            Ok(Some(ScreenEntry {
                kind: "entry",
                entry: parsed.entry,
                entry_length: parsed.entry_length,
                assembly: parsed.assembly,
                covered_bases: parsed.covered_bases,
                query_coverage: parsed.query_coverage,
                identity: parsed.identity,
                matches: parsed.matches,
                substitutions: parsed.substitutions,
                insertions: parsed.insertions,
                deletions: parsed.deletions,
                contigs: parsed
                    .contigs
                    .into_iter()
                    .map(
                        |(id, name, length, aligned, identity, score, best_score, entries)| {
                            ScreenContig {
                                id,
                                name,
                                length,
                                aligned,
                                identity,
                                score,
                                best_score,
                                entries,
                            }
                        },
                    )
                    .collect(),
                primary,
                alternatives,
                gaps: Vec::new(),
            }))
        }
        "assembly" | "failed" => Ok(None),
        _ => Ok(None),
    }
}

fn push_cigar_run(runs: &mut Vec<EditRun>, operation: EditOperation, mut length: u64) {
    while length > 0 {
        let step = u32::try_from(length).unwrap_or(u32::MAX);
        runs.push(EditRun {
            operation,
            length: step,
        });
        length -= u64::from(step);
    }
}

fn into_fragment(f: JsonFragment) -> Result<Fragment, BinaryError> {
    let runs = parse_cigar_runs(&f.alignment.cigar)?;
    Ok(Fragment {
        contig_index: f.contig_index,
        query_segments: f.query_segments,
        alignment: Alignment {
            score: f.alignment.score,
            strand: f.alignment.strand,
            query_interval: f.alignment.query_interval,
            contig_interval: f.alignment.contig_interval,
            runs,
        },
    })
}

fn parse_cigar_runs(cigar: &str) -> Result<Vec<EditRun>, BinaryError> {
    let mut runs = Vec::new();
    let mut len = 0u32;
    for b in cigar.bytes() {
        if b.is_ascii_digit() {
            len = len
                .checked_mul(10)
                .and_then(|v| v.checked_add(u32::from(b - b'0')))
                .ok_or(BinaryError::Corrupt("cigar run length overflow"))?;
            continue;
        }
        let operation = match b {
            b'=' => EditOperation::Match,
            b'X' => EditOperation::Substitution,
            b'I' => EditOperation::Insertion,
            b'D' => EditOperation::Deletion,
            _ => return Err(BinaryError::Corrupt("invalid cigar operation")),
        };
        if len == 0 {
            return Err(BinaryError::Corrupt("zero-length cigar run"));
        }
        runs.push(EditRun {
            operation,
            length: len,
        });
        len = 0;
    }
    if len != 0 || runs.is_empty() {
        return Err(BinaryError::Corrupt("incomplete cigar string"));
    }
    Ok(runs)
}
