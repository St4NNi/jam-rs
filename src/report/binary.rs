//! Lossless native binary format for `jam screen` output (`--format bin`): zstd-framed seekable
//! blocks with string dictionaries, fixed 32-byte pair headers, fixed 20-byte fragment headers,
//! and varint binary CIGAR runs `(len << 2) | op`.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::binary_codec::{encode_entry, put_var_u64};
use crate::RandomMap;
use crate::screen::{AssemblyFailure, AssemblySummary, ScreenEntry};
use serde::{Deserialize, Serialize};
use std::io::Write;
use thiserror::Error;

pub use super::binary_reader::BinaryScreenReader;

/// File magic at byte 0 of a binary screen file.
pub const MAGIC: [u8; 8] = *b"JAMBIN01";
/// Footer magic in the last 8 bytes of a binary screen file.
pub const FOOTER_MAGIC: [u8; 8] = *b"JAMEND01";
/// Format version written and read by this implementation (v2: block-local contig names and
/// CRC-32 verified EOF seek table).
pub const VERSION: u32 = 2;
/// Fixed header size of every pair record inside an entries block.
pub const PAIR_HEADER_BYTES: usize = 32;
/// Fixed header size of every fragment record inside a pair record.
pub const FRAGMENT_HEADER_BYTES: usize = 20;
/// Default entry records per zstd-framed block.
pub const DEFAULT_BLOCK_RECORDS: usize = 1_024;
/// Default raw byte threshold before flushing an entries block (4 MiB) so blocks stay small and
/// never approach `u32::MAX`.
pub const DEFAULT_MAX_BLOCK_RAW_BYTES: usize = 4 << 20;
pub(super) const FILE_HEADER_BYTES: usize = 16;
pub(super) const BLOCK_HEADER_BYTES: usize = 16;
pub(super) const FOOTER_BYTES: usize = 28;
/// Upper bound on uncompressed EOF seek table size (256 MiB) to reject corrupt lengths safely.
pub(super) const MAX_INDEX_RAW_BYTES: usize = 256 << 20;
/// Upper bound on a single decompressed block payload (512 MiB).
pub(super) const MAX_BLOCK_RAW_BYTES: usize = 512 << 20;
const ZSTD_LEVEL: i32 = 3;

/// Errors reading or writing the lossless binary screen format.
#[derive(Debug, Error)]
pub enum BinaryError {
    #[error("binary screen I/O error: {0}")]
    Io(#[from] std::io::Error),
    #[error("corrupt binary screen file: {0}")]
    Corrupt(&'static str),
    #[error("binary screen metadata codec error: {0}")]
    Codec(#[from] postcard::Error),
}

/// Typed block kinds inside a binary screen file.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
#[repr(u8)]
pub enum BlockKind {
    Dictionary = 1,
    Entries = 2,
    Summaries = 3,
    Failures = 4,
}

impl BlockKind {
    pub(super) fn from_byte(byte: u8) -> Result<Self, BinaryError> {
        match byte {
            1 => Ok(Self::Dictionary),
            2 => Ok(Self::Entries),
            3 => Ok(Self::Summaries),
            4 => Ok(Self::Failures),
            _ => Err(BinaryError::Corrupt("unknown block kind")),
        }
    }
}

/// One entry of the EOF seek table describing a zstd-compressed block.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct BlockIndexEntry {
    pub offset: u64,
    pub raw_len: u32,
    pub compressed_len: u32,
    pub kind: BlockKind,
    pub record_count: u32,
}

/// Any record stored losslessly in a binary screen file.
#[derive(Clone, Debug)]
pub enum ScreenRecord {
    Entry(ScreenEntry),
    Summary(AssemblySummary),
    Failure(AssemblyFailure),
}

#[derive(Serialize, Deserialize)]
pub(super) struct WireSummary {
    assembly: String,
    contigs: u64,
    bases: u64,
    skipped_contigs: u64,
    batches: u64,
    surveyed_entries: u64,
    aligned_entries: u64,
    fragments: u64,
    alignments: u64,
    reported_entries: u64,
    matched_contigs: u64,
    matched_bases: u64,
    reported_contigs: u64,
    reported_bases: u64,
    survey_seconds: f64,
    align_seconds: f64,
    limited_entries: u64,
    raw_reported_entries: Option<u64>,
    filtered_entries: u64,
}

impl From<&AssemblySummary> for WireSummary {
    fn from(s: &AssemblySummary) -> Self {
        Self {
            assembly: s.assembly.clone(),
            contigs: s.contigs,
            bases: s.bases,
            skipped_contigs: s.skipped_contigs,
            batches: s.batches,
            surveyed_entries: s.surveyed_entries,
            aligned_entries: s.aligned_entries,
            fragments: s.fragments,
            alignments: s.alignments,
            reported_entries: s.reported_entries,
            matched_contigs: s.matched_contigs,
            matched_bases: s.matched_bases,
            reported_contigs: s.reported_contigs,
            reported_bases: s.reported_bases,
            survey_seconds: s.survey_seconds,
            align_seconds: s.align_seconds,
            limited_entries: s.limited_entries,
            raw_reported_entries: s.raw_reported_entries,
            filtered_entries: s.filtered_entries,
        }
    }
}

impl From<WireSummary> for AssemblySummary {
    fn from(w: WireSummary) -> Self {
        Self {
            kind: "assembly",
            assembly: w.assembly,
            contigs: w.contigs,
            bases: w.bases,
            skipped_contigs: w.skipped_contigs,
            batches: w.batches,
            surveyed_entries: w.surveyed_entries,
            aligned_entries: w.aligned_entries,
            fragments: w.fragments,
            alignments: w.alignments,
            reported_entries: w.reported_entries,
            matched_contigs: w.matched_contigs,
            matched_bases: w.matched_bases,
            reported_contigs: w.reported_contigs,
            reported_bases: w.reported_bases,
            survey_seconds: w.survey_seconds,
            align_seconds: w.align_seconds,
            limited_entries: w.limited_entries,
            raw_reported_entries: w.raw_reported_entries,
            filtered_entries: w.filtered_entries,
        }
    }
}

#[derive(Serialize, Deserialize)]
pub(super) struct WireFailure {
    pub(super) assembly: String,
    pub(super) error: String,
}

#[derive(Default)]
struct StringTable {
    by_name: RandomMap<String, u32>,
    pending: Vec<String>,
    total: u32,
}

impl StringTable {
    fn intern(&mut self, value: &str) -> u32 {
        *self.by_name.entry_ref(value).or_insert_with(|| {
            let id = self.total;
            self.total += 1;
            self.pending.push(value.to_string());
            id
        })
    }

    fn has_pending(&self) -> bool {
        !self.pending.is_empty()
    }
}

/// Streaming writer for lossless zstd-framed seekable binary screen files.
pub struct BinaryScreenWriter<W: Write> {
    writer: W,
    offset: u64,
    block_records: usize,
    max_block_raw_bytes: usize,
    entries_dict: StringTable,
    assemblies_dict: StringTable,
    block_contigs_map: RandomMap<String, u32>,
    block_contigs: Vec<String>,
    entry_buf: Vec<u8>,
    contig_ids: Vec<u32>,
    raw: Vec<u8>,
    entry_count: u32,
    entry_blocks_written: u32,
    summaries: Vec<WireSummary>,
    failures: Vec<WireFailure>,
    index: Vec<BlockIndexEntry>,
    finished: bool,
}

impl<W: Write> BinaryScreenWriter<W> {
    /// Starts a new binary screen file by writing the 16-byte header.
    pub fn new(mut writer: W) -> Result<Self, BinaryError> {
        let mut header = [0u8; FILE_HEADER_BYTES];
        header[..8].copy_from_slice(&MAGIC);
        header[8..12].copy_from_slice(&VERSION.to_le_bytes());
        writer.write_all(&header)?;
        Ok(Self {
            writer,
            offset: FILE_HEADER_BYTES as u64,
            block_records: DEFAULT_BLOCK_RECORDS,
            max_block_raw_bytes: DEFAULT_MAX_BLOCK_RAW_BYTES,
            entries_dict: StringTable::default(),
            assemblies_dict: StringTable::default(),
            block_contigs_map: RandomMap::new(),
            block_contigs: Vec::new(),
            entry_buf: Vec::new(),
            contig_ids: Vec::new(),
            raw: Vec::new(),
            entry_count: 0,
            entry_blocks_written: 0,
            summaries: Vec::new(),
            failures: Vec::new(),
            index: Vec::new(),
            finished: false,
        })
    }

    /// Overrides the maximum entry records buffered before flushing a zstd block.
    pub fn with_block_records(mut self, count: usize) -> Self {
        self.block_records = count.max(1);
        self
    }

    /// Overrides the maximum raw bytes buffered before flushing an entries block.
    pub fn with_max_block_raw_bytes(mut self, bytes: usize) -> Self {
        self.max_block_raw_bytes = bytes.max(1);
        self
    }

    fn intern_block_contig(&mut self, name: &str) -> u32 {
        *self.block_contigs_map.entry_ref(name).or_insert_with(|| {
            let id = self.block_contigs.len() as u32;
            self.block_contigs.push(name.to_string());
            id
        })
    }

    /// Appends one `ScreenEntry` losslessly and returns `(entry_block_index, pair_offset)` so
    /// downstream stores can address this pair directly in one seekable block read.
    pub fn write_entry(&mut self, entry: &ScreenEntry) -> Result<(u32, u32), BinaryError> {
        if self.entry_count > 0 && self.entry_buf.len() >= self.max_block_raw_bytes {
            self.flush_entries()?;
        }
        let location = (self.entry_blocks_written, self.entry_count);
        let plasmid_id = self.entries_dict.intern(&entry.entry);
        let assembly_id = self.assemblies_dict.intern(&entry.assembly);
        self.contig_ids.clear();
        for contig in &entry.contigs {
            let id = self.intern_block_contig(&contig.name);
            self.contig_ids.push(id);
        }
        encode_entry(
            entry,
            plasmid_id,
            assembly_id,
            &self.contig_ids,
            &mut self.entry_buf,
        );
        self.entry_count += 1;
        if self.entry_count as usize >= self.block_records
            || self.entry_buf.len() >= self.max_block_raw_bytes
        {
            self.flush_entries()?;
        }
        Ok(location)
    }

    /// Appends one `AssemblySummary` losslessly.
    pub fn write_summary(&mut self, summary: &AssemblySummary) -> Result<(), BinaryError> {
        self.summaries.push(WireSummary::from(summary));
        if self.summaries.len() >= self.block_records {
            self.flush_summaries()?;
        }
        Ok(())
    }

    /// Appends one `AssemblyFailure` losslessly.
    pub fn write_failure(&mut self, failure: &AssemblyFailure) -> Result<(), BinaryError> {
        self.failures.push(WireFailure {
            assembly: failure.assembly.clone(),
            error: failure.error.clone(),
        });
        if self.failures.len() >= self.block_records {
            self.flush_failures()?;
        }
        Ok(())
    }

    /// Total number of `Entries` blocks finalized so far (including any pending partial block
    /// once `finish` is called).
    pub fn entry_blocks_written(&self) -> u32 {
        self.entry_blocks_written + u32::from(self.entry_count > 0)
    }

    /// Flushes all pending blocks, writes the seekable block index and 28-byte footer, and
    /// flushes the underlying writer.
    pub fn finish(mut self) -> Result<W, BinaryError> {
        self.finish_in_place()?;
        Ok(self.writer)
    }

    /// Flushes remaining data and appends the seek table + footer without consuming `self`.
    pub fn finish_in_place(&mut self) -> Result<(), BinaryError> {
        if self.finished {
            return Ok(());
        }
        self.flush_entries()?;
        self.flush_summaries()?;
        self.flush_failures()?;
        self.write_index_and_footer()?;
        self.writer.flush()?;
        self.finished = true;
        Ok(())
    }

    fn flush_dictionary(&mut self) -> Result<(), BinaryError> {
        if !self.entries_dict.has_pending() && !self.assemblies_dict.has_pending() {
            return Ok(());
        }
        let mut raw = std::mem::take(&mut self.raw);
        raw.clear();
        let mut total = 0u32;
        for table in [&mut self.entries_dict, &mut self.assemblies_dict] {
            put_var_u64(table.pending.len() as u64, &mut raw);
            total = total.saturating_add(table.pending.len() as u32);
            for s in table.pending.drain(..) {
                let bytes = s.as_bytes();
                put_var_u64(bytes.len() as u64, &mut raw);
                raw.extend_from_slice(bytes);
            }
        }
        self.write_block(BlockKind::Dictionary, total, &raw)?;
        self.raw = raw;
        Ok(())
    }

    fn flush_entries(&mut self) -> Result<(), BinaryError> {
        if self.entry_count == 0 {
            return Ok(());
        }
        self.flush_dictionary()?;
        let mut raw = std::mem::take(&mut self.raw);
        raw.clear();
        put_var_u64(self.block_contigs.len() as u64, &mut raw);
        for name in self.block_contigs.drain(..) {
            let bytes = name.as_bytes();
            put_var_u64(bytes.len() as u64, &mut raw);
            raw.extend_from_slice(bytes);
        }
        self.block_contigs_map.clear();
        raw.extend_from_slice(&self.entry_count.to_le_bytes());
        raw.extend_from_slice(&self.entry_buf);
        let count = self.entry_count;
        self.entry_buf.clear();
        self.entry_count = 0;
        self.entry_blocks_written += 1;
        self.write_block(BlockKind::Entries, count, &raw)?;
        self.raw = raw;
        Ok(())
    }

    fn flush_summaries(&mut self) -> Result<(), BinaryError> {
        if self.summaries.is_empty() {
            return Ok(());
        }
        let count = self.summaries.len() as u32;
        let raw = postcard::to_allocvec(&self.summaries)?;
        self.summaries.clear();
        self.write_block(BlockKind::Summaries, count, &raw)
    }

    fn flush_failures(&mut self) -> Result<(), BinaryError> {
        if self.failures.is_empty() {
            return Ok(());
        }
        let count = self.failures.len() as u32;
        let raw = postcard::to_allocvec(&self.failures)?;
        self.failures.clear();
        self.write_block(BlockKind::Failures, count, &raw)
    }

    fn write_block(
        &mut self,
        kind: BlockKind,
        record_count: u32,
        raw: &[u8],
    ) -> Result<(), BinaryError> {
        let compressed = zstd::bulk::compress(raw, ZSTD_LEVEL)?;
        let raw_len =
            u32::try_from(raw.len()).map_err(|_| BinaryError::Corrupt("block raw size > 4GiB"))?;
        let compressed_len = u32::try_from(compressed.len())
            .map_err(|_| BinaryError::Corrupt("block compressed size > 4GiB"))?;
        let crc = crc32fast::hash(&compressed);
        let offset = self.offset;
        let mut header = [0u8; BLOCK_HEADER_BYTES];
        header[0] = kind as u8;
        header[4..8].copy_from_slice(&raw_len.to_le_bytes());
        header[8..12].copy_from_slice(&compressed_len.to_le_bytes());
        header[12..16].copy_from_slice(&crc.to_le_bytes());
        self.writer.write_all(&header)?;
        self.writer.write_all(&compressed)?;
        self.offset += BLOCK_HEADER_BYTES as u64 + u64::from(compressed_len);
        self.index.push(BlockIndexEntry {
            offset,
            raw_len,
            compressed_len,
            kind,
            record_count,
        });
        Ok(())
    }

    fn write_index_and_footer(&mut self) -> Result<(), BinaryError> {
        let index_offset = self.offset;
        let mut raw = Vec::with_capacity(4 + self.index.len() * 21);
        raw.extend_from_slice(&(self.index.len() as u32).to_le_bytes());
        for entry in &self.index {
            raw.extend_from_slice(&entry.offset.to_le_bytes());
            raw.extend_from_slice(&entry.raw_len.to_le_bytes());
            raw.extend_from_slice(&entry.compressed_len.to_le_bytes());
            raw.push(entry.kind as u8);
            raw.extend_from_slice(&entry.record_count.to_le_bytes());
        }
        let compressed = zstd::bulk::compress(&raw, ZSTD_LEVEL)?;
        let raw_len =
            u32::try_from(raw.len()).map_err(|_| BinaryError::Corrupt("index raw size > 4GiB"))?;
        let compressed_len = u32::try_from(compressed.len())
            .map_err(|_| BinaryError::Corrupt("index compressed size > 4GiB"))?;
        let index_crc = crc32fast::hash(&compressed);
        self.writer.write_all(&compressed)?;
        let mut footer = [0u8; FOOTER_BYTES];
        footer[..8].copy_from_slice(&index_offset.to_le_bytes());
        footer[8..12].copy_from_slice(&raw_len.to_le_bytes());
        footer[12..16].copy_from_slice(&compressed_len.to_le_bytes());
        footer[16..20].copy_from_slice(&index_crc.to_le_bytes());
        footer[20..28].copy_from_slice(&FOOTER_MAGIC);
        self.writer.write_all(&footer)?;
        self.offset += u64::from(compressed_len) + FOOTER_BYTES as u64;
        Ok(())
    }
}

#[cfg(test)]
#[path = "binary_tests.rs"]
mod tests;
