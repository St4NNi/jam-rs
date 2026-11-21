//! External-merge run spilling and k-way `BinaryHeap` merge helpers for `jam hit-table`.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::binary::BinaryError;
use crate::FastSet;
use std::cmp::Ordering;
use std::collections::BinaryHeap;
use std::fs::File;
use std::io::{BufWriter, Read, Write};
use std::path::Path;
use tempfile::{NamedTempFile, TempPath};

/// Maximum spilled run files opened simultaneously per external-merge wave to stay well below
/// OS open-file limits (`EMFILE`) and bound concurrent zstd decoder memory.
pub(super) const MAX_MERGE_FANIN: usize = 64;

/// One forward-ordered record held in RAM or spilled in a sorted run.
#[derive(Clone)]
pub(super) struct ForwardRecord {
    pub plasmid_id: u32,
    pub assembly_id: u32,
    pub identity: f64,
    pub query_coverage: f64,
    pub covered_bases: u64,
    pub matches: u64,
    pub substitutions: u64,
    pub insertions: u64,
    pub deletions: u64,
    pub contig_count: u32,
    pub fragment_count: u32,
    pub encoded_entry: Vec<u8>,
}

impl ForwardRecord {
    pub fn cmp_closeness(&self, other: &Self) -> Ordering {
        self.plasmid_id
            .cmp(&other.plasmid_id)
            .then_with(|| other.identity.total_cmp(&self.identity))
            .then_with(|| other.query_coverage.total_cmp(&self.query_coverage))
            .then_with(|| self.assembly_id.cmp(&other.assembly_id))
    }

    pub fn approx_bytes(&self) -> usize {
        std::mem::size_of::<Self>() + self.encoded_entry.len()
    }
}

/// Compact reverse-index record sorted by `(assembly_id, identity DESC, coverage DESC, plasmid_id)`.
#[derive(Clone, Copy)]
pub(super) struct ReverseStub {
    pub assembly_id: u32,
    pub plasmid_id: u32,
    pub identity: f64,
    pub query_coverage: f64,
    pub covered_bases: u32,
    pub matches: u32,
    pub edits: u32,
    pub contig_count: u16,
    pub fragment_count: u16,
    pub align_block: u32,
    pub align_pair_offset: u32,
}

pub(super) const REVERSE_STUB_BYTES: usize = 48;

impl ReverseStub {
    pub fn cmp_reverse(&self, other: &Self) -> Ordering {
        self.assembly_id
            .cmp(&other.assembly_id)
            .then_with(|| other.identity.total_cmp(&self.identity))
            .then_with(|| other.query_coverage.total_cmp(&self.query_coverage))
            .then_with(|| self.plasmid_id.cmp(&other.plasmid_id))
    }

    fn write_to(&self, w: &mut impl Write) -> std::io::Result<()> {
        let mut buf = [0u8; REVERSE_STUB_BYTES];
        buf[0..4].copy_from_slice(&self.assembly_id.to_le_bytes());
        buf[4..8].copy_from_slice(&self.plasmid_id.to_le_bytes());
        buf[8..16].copy_from_slice(&self.identity.to_bits().to_le_bytes());
        buf[16..24].copy_from_slice(&self.query_coverage.to_bits().to_le_bytes());
        buf[24..28].copy_from_slice(&self.covered_bases.to_le_bytes());
        buf[28..32].copy_from_slice(&self.matches.to_le_bytes());
        buf[32..36].copy_from_slice(&self.edits.to_le_bytes());
        buf[36..38].copy_from_slice(&self.contig_count.to_le_bytes());
        buf[38..40].copy_from_slice(&self.fragment_count.to_le_bytes());
        buf[40..44].copy_from_slice(&self.align_block.to_le_bytes());
        buf[44..48].copy_from_slice(&self.align_pair_offset.to_le_bytes());
        w.write_all(&buf)
    }

    fn read_from(r: &mut impl Read) -> std::io::Result<Option<Self>> {
        let mut buf = [0u8; REVERSE_STUB_BYTES];
        let mut filled = 0;
        while filled < REVERSE_STUB_BYTES {
            let n = r.read(&mut buf[filled..])?;
            if n == 0 {
                if filled == 0 {
                    return Ok(None);
                }
                return Err(std::io::Error::new(
                    std::io::ErrorKind::UnexpectedEof,
                    "truncated reverse stub",
                ));
            }
            filled += n;
        }
        Ok(Some(Self {
            assembly_id: u32::from_le_bytes(buf[0..4].try_into().unwrap()),
            plasmid_id: u32::from_le_bytes(buf[4..8].try_into().unwrap()),
            identity: f64::from_bits(u64::from_le_bytes(buf[8..16].try_into().unwrap())),
            query_coverage: f64::from_bits(u64::from_le_bytes(buf[16..24].try_into().unwrap())),
            covered_bases: u32::from_le_bytes(buf[24..28].try_into().unwrap()),
            matches: u32::from_le_bytes(buf[28..32].try_into().unwrap()),
            edits: u32::from_le_bytes(buf[32..36].try_into().unwrap()),
            contig_count: u16::from_le_bytes(buf[36..38].try_into().unwrap()),
            fragment_count: u16::from_le_bytes(buf[38..40].try_into().unwrap()),
            align_block: u32::from_le_bytes(buf[40..44].try_into().unwrap()),
            align_pair_offset: u32::from_le_bytes(buf[44..48].try_into().unwrap()),
        }))
    }
}

pub(super) fn spill_forward_run(
    records: &mut Vec<ForwardRecord>,
    dir: &Path,
) -> Result<TempPath, BinaryError> {
    records.sort_by(ForwardRecord::cmp_closeness);
    let temp = NamedTempFile::new_in(dir)?;
    let mut enc = zstd::stream::write::Encoder::new(BufWriter::new(temp.as_file()), 1)?;
    for rec in records.drain(..) {
        write_forward_spill_record(&mut enc, &rec)?;
    }
    enc.finish()?.flush()?;
    Ok(temp.into_temp_path())
}

fn write_forward_spill_record(w: &mut impl Write, r: &ForwardRecord) -> std::io::Result<()> {
    let payload_len = u32::try_from(r.encoded_entry.len())
        .map_err(|_| std::io::Error::other("encoded entry exceeds u32::MAX"))?;
    w.write_all(&r.plasmid_id.to_le_bytes())?;
    w.write_all(&r.assembly_id.to_le_bytes())?;
    w.write_all(&r.identity.to_bits().to_le_bytes())?;
    w.write_all(&r.query_coverage.to_bits().to_le_bytes())?;
    w.write_all(&r.covered_bases.to_le_bytes())?;
    w.write_all(&r.matches.to_le_bytes())?;
    w.write_all(&r.substitutions.to_le_bytes())?;
    w.write_all(&r.insertions.to_le_bytes())?;
    w.write_all(&r.deletions.to_le_bytes())?;
    w.write_all(&r.contig_count.to_le_bytes())?;
    w.write_all(&r.fragment_count.to_le_bytes())?;
    w.write_all(&payload_len.to_le_bytes())?;
    w.write_all(&r.encoded_entry)
}

fn read_forward_spill_record(r: &mut impl Read) -> std::io::Result<Option<ForwardRecord>> {
    let mut head = [0u8; 76];
    let mut filled = 0;
    while filled < head.len() {
        let n = r.read(&mut head[filled..])?;
        if n == 0 {
            if filled == 0 {
                return Ok(None);
            }
            return Err(std::io::Error::new(
                std::io::ErrorKind::UnexpectedEof,
                "truncated forward spill record",
            ));
        }
        filled += n;
    }
    let payload_len = u32::from_le_bytes(head[72..76].try_into().unwrap()) as usize;
    let mut encoded_entry = vec![0u8; payload_len];
    r.read_exact(&mut encoded_entry)?;
    Ok(Some(ForwardRecord {
        plasmid_id: u32::from_le_bytes(head[0..4].try_into().unwrap()),
        assembly_id: u32::from_le_bytes(head[4..8].try_into().unwrap()),
        identity: f64::from_bits(u64::from_le_bytes(head[8..16].try_into().unwrap())),
        query_coverage: f64::from_bits(u64::from_le_bytes(head[16..24].try_into().unwrap())),
        covered_bases: u64::from_le_bytes(head[24..32].try_into().unwrap()),
        matches: u64::from_le_bytes(head[32..40].try_into().unwrap()),
        substitutions: u64::from_le_bytes(head[40..48].try_into().unwrap()),
        insertions: u64::from_le_bytes(head[48..56].try_into().unwrap()),
        deletions: u64::from_le_bytes(head[56..64].try_into().unwrap()),
        contig_count: u32::from_le_bytes(head[64..68].try_into().unwrap()),
        fragment_count: u32::from_le_bytes(head[68..72].try_into().unwrap()),
        encoded_entry,
    }))
}

struct HeapForward {
    record: ForwardRecord,
    source: usize,
}

impl PartialEq for HeapForward {
    fn eq(&self, other: &Self) -> bool {
        self.record.cmp_closeness(&other.record) == Ordering::Equal && self.source == other.source
    }
}
impl Eq for HeapForward {}
impl PartialOrd for HeapForward {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for HeapForward {
    fn cmp(&self, other: &Self) -> Ordering {
        other
            .record
            .cmp_closeness(&self.record)
            .then_with(|| other.source.cmp(&self.source))
    }
}

/// Multi-pass bounded-fan-in (`<= MAX_MERGE_FANIN`) forward external merge, deduplicating
/// repeated `(plasmid_id, assembly_id)` pairs by keeping the highest-closeness record.
pub(super) fn merge_forward_runs(
    in_mem: &mut Vec<ForwardRecord>,
    mut runs: Vec<TempPath>,
    temp_dir: &Path,
    mut emit: impl FnMut(ForwardRecord) -> Result<(), BinaryError>,
) -> Result<(), BinaryError> {
    while runs.len() > MAX_MERGE_FANIN {
        let mut next_runs = Vec::with_capacity(runs.len().div_ceil(MAX_MERGE_FANIN));
        let mut iter = runs.into_iter();
        loop {
            let wave: Vec<TempPath> = iter.by_ref().take(MAX_MERGE_FANIN).collect();
            if wave.is_empty() {
                break;
            }
            if wave.len() == 1 {
                next_runs.push(wave.into_iter().next().unwrap());
                continue;
            }
            let temp = NamedTempFile::new_in(temp_dir)?;
            let mut enc = zstd::stream::write::Encoder::new(BufWriter::new(temp.as_file()), 1)?;
            merge_forward_dedup(&mut Vec::new(), &wave, |rec| {
                write_forward_spill_record(&mut enc, &rec)?;
                Ok(())
            })?;
            enc.finish()?.flush()?;
            drop(wave);
            next_runs.push(temp.into_temp_path());
        }
        runs = next_runs;
    }
    merge_forward_dedup(in_mem, &runs, &mut emit)
}

fn merge_forward_dedup(
    in_mem: &mut Vec<ForwardRecord>,
    runs: &[TempPath],
    mut emit: impl FnMut(ForwardRecord) -> Result<(), BinaryError>,
) -> Result<(), BinaryError> {
    let mut current_plasmid: Option<u32> = None;
    let mut seen_assemblies: FastSet<u32> = FastSet::default();
    merge_forward_slice(in_mem, runs, |rec| {
        if current_plasmid != Some(rec.plasmid_id) {
            current_plasmid = Some(rec.plasmid_id);
            seen_assemblies.clear();
        }
        if seen_assemblies.insert(rec.assembly_id) {
            emit(rec)?;
        }
        Ok(())
    })
}

fn merge_forward_slice(
    in_mem: &mut Vec<ForwardRecord>,
    runs: &[TempPath],
    mut emit: impl FnMut(ForwardRecord) -> Result<(), BinaryError>,
) -> Result<(), BinaryError> {
    if runs.is_empty() {
        for rec in in_mem.drain(..) {
            emit(rec)?;
        }
        return Ok(());
    }
    let mut mem_iter = std::mem::take(in_mem).into_iter();
    let mut readers = runs
        .iter()
        .map(|path| zstd::stream::read::Decoder::new(File::open(path)?))
        .collect::<std::io::Result<Vec<_>>>()?;
    let mut heap = BinaryHeap::new();
    if let Some(first) = mem_iter.next() {
        heap.push(HeapForward {
            record: first,
            source: 0,
        });
    }
    for (idx, reader) in readers.iter_mut().enumerate() {
        if let Some(first) = read_forward_spill_record(reader)? {
            heap.push(HeapForward {
                record: first,
                source: idx + 1,
            });
        }
    }
    while let Some(HeapForward { record, source }) = heap.pop() {
        emit(record)?;
        let next = if source == 0 {
            mem_iter.next()
        } else {
            read_forward_spill_record(&mut readers[source - 1])?
        };
        if let Some(next_rec) = next {
            heap.push(HeapForward {
                record: next_rec,
                source,
            });
        }
    }
    Ok(())
}

pub(super) fn spill_reverse_run(
    stubs: &mut Vec<ReverseStub>,
    dir: &Path,
) -> Result<TempPath, BinaryError> {
    stubs.sort_by(ReverseStub::cmp_reverse);
    let temp = NamedTempFile::new_in(dir)?;
    let mut enc = zstd::stream::write::Encoder::new(BufWriter::new(temp.as_file()), 1)?;
    for stub in stubs.drain(..) {
        stub.write_to(&mut enc)?;
    }
    enc.finish()?.flush()?;
    Ok(temp.into_temp_path())
}

struct HeapReverse {
    stub: ReverseStub,
    source: usize,
}

impl PartialEq for HeapReverse {
    fn eq(&self, other: &Self) -> bool {
        self.stub.cmp_reverse(&other.stub) == Ordering::Equal && self.source == other.source
    }
}
impl Eq for HeapReverse {}
impl PartialOrd for HeapReverse {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for HeapReverse {
    fn cmp(&self, other: &Self) -> Ordering {
        other
            .stub
            .cmp_reverse(&self.stub)
            .then_with(|| other.source.cmp(&self.source))
    }
}

/// Multi-pass bounded-fan-in (`<= MAX_MERGE_FANIN`) reverse external merge.
pub(super) fn merge_reverse_runs(
    in_mem: &mut Vec<ReverseStub>,
    mut runs: Vec<TempPath>,
    temp_dir: &Path,
    mut emit: impl FnMut(ReverseStub) -> Result<(), BinaryError>,
) -> Result<(), BinaryError> {
    while runs.len() > MAX_MERGE_FANIN {
        let mut next_runs = Vec::with_capacity(runs.len().div_ceil(MAX_MERGE_FANIN));
        let mut iter = runs.into_iter();
        loop {
            let wave: Vec<TempPath> = iter.by_ref().take(MAX_MERGE_FANIN).collect();
            if wave.is_empty() {
                break;
            }
            if wave.len() == 1 {
                next_runs.push(wave.into_iter().next().unwrap());
                continue;
            }
            let temp = NamedTempFile::new_in(temp_dir)?;
            let mut enc = zstd::stream::write::Encoder::new(BufWriter::new(temp.as_file()), 1)?;
            merge_reverse_slice(&mut Vec::new(), &wave, |stub| {
                stub.write_to(&mut enc)?;
                Ok(())
            })?;
            enc.finish()?.flush()?;
            drop(wave);
            next_runs.push(temp.into_temp_path());
        }
        runs = next_runs;
    }
    merge_reverse_slice(in_mem, &runs, &mut emit)
}

fn merge_reverse_slice(
    in_mem: &mut Vec<ReverseStub>,
    runs: &[TempPath],
    mut emit: impl FnMut(ReverseStub) -> Result<(), BinaryError>,
) -> Result<(), BinaryError> {
    if runs.is_empty() {
        for stub in in_mem.drain(..) {
            emit(stub)?;
        }
        return Ok(());
    }
    let mut mem_iter = std::mem::take(in_mem).into_iter();
    let mut readers = runs
        .iter()
        .map(|path| zstd::stream::read::Decoder::new(File::open(path)?))
        .collect::<std::io::Result<Vec<_>>>()?;
    let mut heap = BinaryHeap::new();
    if let Some(first) = mem_iter.next() {
        heap.push(HeapReverse {
            stub: first,
            source: 0,
        });
    }
    for (idx, reader) in readers.iter_mut().enumerate() {
        if let Some(first) = ReverseStub::read_from(reader)? {
            heap.push(HeapReverse {
                stub: first,
                source: idx + 1,
            });
        }
    }
    while let Some(HeapReverse { stub, source }) = heap.pop() {
        emit(stub)?;
        let next = if source == 0 {
            mem_iter.next()
        } else {
            ReverseStub::read_from(&mut readers[source - 1])?
        };
        if let Some(next_stub) = next {
            heap.push(HeapReverse {
                stub: next_stub,
                source,
            });
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reverse_multi_wave_merge_over_64_runs() {
        let dir = tempfile::tempdir().unwrap();
        let mut runs = Vec::new();
        for i in 0..75u32 {
            let mut stubs = vec![ReverseStub {
                assembly_id: i % 5,
                plasmid_id: i,
                identity: 0.80 + (i % 20) as f64 * 0.01,
                query_coverage: 0.9,
                covered_bases: 900,
                matches: 850,
                edits: 50,
                contig_count: 1,
                fragment_count: 1,
                align_block: 0,
                align_pair_offset: i,
            }];
            runs.push(spill_reverse_run(&mut stubs, dir.path()).unwrap());
        }
        assert!(runs.len() > MAX_MERGE_FANIN);
        let mut out = Vec::new();
        merge_reverse_runs(&mut Vec::new(), runs, dir.path(), |stub| {
            out.push(stub);
            Ok(())
        })
        .unwrap();
        assert_eq!(out.len(), 75);
        for pair in out.windows(2) {
            assert_ne!(pair[0].cmp_reverse(&pair[1]), Ordering::Greater);
        }
    }
}
