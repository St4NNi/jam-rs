//! Seekable reader for lossless binary screen files (`JAMBIN01`).
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::binary::{
    BLOCK_HEADER_BYTES, BinaryError, BlockIndexEntry, BlockKind, FILE_HEADER_BYTES, FOOTER_BYTES,
    FOOTER_MAGIC, MAGIC, MAX_BLOCK_RAW_BYTES, MAX_INDEX_RAW_BYTES, ScreenRecord, VERSION,
    WireFailure, WireSummary,
};
use super::binary_codec::{decode_dictionary_into, decode_entries_block, decode_seek_table};
use crate::screen::{AssemblyFailure, AssemblySummary, ScreenEntry};
use std::io::{Read, Seek, SeekFrom};

/// Seekable reader for lossless binary screen files.
pub struct BinaryScreenReader<R: Read + Seek> {
    reader: R,
    blocks: Vec<BlockIndexEntry>,
    entry_block_positions: Vec<usize>,
    entries_dict: Vec<String>,
    assemblies_dict: Vec<String>,
}

impl<R: Read + Seek> BinaryScreenReader<R> {
    /// Opens a binary screen file, validates header, footer, and seek-table CRC-32, loads its
    /// seek table, and decodes the plasmid/assembly dictionaries. Contig names are stored
    /// block-locally inside each `Entries` block so reader memory stays bounded.
    pub fn open(mut reader: R) -> Result<Self, BinaryError> {
        let len = reader.seek(SeekFrom::End(0))?;
        if len < (FILE_HEADER_BYTES + FOOTER_BYTES) as u64 {
            return Err(BinaryError::Corrupt("file shorter than header + footer"));
        }
        reader.seek(SeekFrom::Start(0))?;
        let mut header = [0u8; FILE_HEADER_BYTES];
        reader.read_exact(&mut header)?;
        if header[..8] != MAGIC {
            return Err(BinaryError::Corrupt("bad file magic"));
        }
        let version = u32::from_le_bytes(header[8..12].try_into().unwrap());
        if version != VERSION {
            return Err(BinaryError::Corrupt("unsupported binary screen version"));
        }
        reader.seek(SeekFrom::End(-(FOOTER_BYTES as i64)))?;
        let mut footer = [0u8; FOOTER_BYTES];
        reader.read_exact(&mut footer)?;
        if footer[20..28] != FOOTER_MAGIC {
            return Err(BinaryError::Corrupt("bad footer magic"));
        }
        let index_offset = u64::from_le_bytes(footer[..8].try_into().unwrap());
        let index_raw_len = u32::from_le_bytes(footer[8..12].try_into().unwrap()) as usize;
        let index_comp_len = u32::from_le_bytes(footer[12..16].try_into().unwrap()) as usize;
        let expected_index_crc = u32::from_le_bytes(footer[16..20].try_into().unwrap());
        if index_offset < FILE_HEADER_BYTES as u64 {
            return Err(BinaryError::Corrupt("seek table offset inside file header"));
        }
        if index_raw_len > MAX_INDEX_RAW_BYTES || index_comp_len > MAX_INDEX_RAW_BYTES {
            return Err(BinaryError::Corrupt(
                "seek table exceeds maximum allowed size",
            ));
        }
        let expected_end = index_offset
            .checked_add(index_comp_len as u64)
            .and_then(|v| v.checked_add(FOOTER_BYTES as u64))
            .ok_or(BinaryError::Corrupt("seek table bounds overflow"))?;
        if expected_end != len {
            return Err(BinaryError::Corrupt("seek table bounds mismatch"));
        }
        reader.seek(SeekFrom::Start(index_offset))?;
        let mut comp = vec![0u8; index_comp_len];
        reader.read_exact(&mut comp)?;
        if crc32fast::hash(&comp) != expected_index_crc {
            return Err(BinaryError::Corrupt("seek table CRC mismatch"));
        }
        let raw = zstd::bulk::decompress(&comp, index_raw_len)?;
        if raw.len() != index_raw_len {
            return Err(BinaryError::Corrupt(
                "seek table decompressed length mismatch",
            ));
        }
        let blocks = decode_seek_table(&raw)?;
        let entry_block_positions = blocks
            .iter()
            .enumerate()
            .filter(|(_, b)| b.kind == BlockKind::Entries)
            .map(|(i, _)| i)
            .collect();
        let mut me = Self {
            reader,
            blocks,
            entry_block_positions,
            entries_dict: Vec::new(),
            assemblies_dict: Vec::new(),
        };
        let dict_indices: Vec<usize> = me
            .blocks
            .iter()
            .enumerate()
            .filter(|(_, b)| b.kind == BlockKind::Dictionary)
            .map(|(i, _)| i)
            .collect();
        for idx in dict_indices {
            let block = me.blocks[idx];
            let payload = me.read_block_raw(&block)?;
            decode_dictionary_into(&payload, &mut me.entries_dict, &mut me.assemblies_dict)?;
        }
        Ok(me)
    }

    /// Returns the seek table of all blocks in this file.
    pub fn blocks(&self) -> &[BlockIndexEntry] {
        &self.blocks
    }

    /// Number of `Entries` blocks in this file.
    pub fn entry_block_count(&self) -> usize {
        self.entry_block_positions.len()
    }

    /// Reads and decodes one `Entries` block directly by its logical entry-block index (0..N)
    /// using a single seek and read.
    pub fn read_entry_block(&mut self, entry_block: u32) -> Result<Vec<ScreenEntry>, BinaryError> {
        let block_index = *self
            .entry_block_positions
            .get(entry_block as usize)
            .ok_or(BinaryError::Corrupt("entry block index out of range"))?;
        let block = self.blocks[block_index];
        let raw = self.read_block_raw(&block)?;
        decode_entries_block(&raw, &self.entries_dict, &self.assemblies_dict)
    }

    /// Reads one `ScreenEntry` directly by `(entry_block, pair_offset)` in one seekable read.
    pub fn read_entry(
        &mut self,
        entry_block: u32,
        pair_offset: u32,
    ) -> Result<ScreenEntry, BinaryError> {
        let mut entries = self.read_entry_block(entry_block)?;
        let idx = pair_offset as usize;
        if idx >= entries.len() {
            return Err(BinaryError::Corrupt("pair offset out of range"));
        }
        Ok(entries.swap_remove(idx))
    }

    /// Reads and decodes a single block directly by its index in `blocks()`.
    pub fn read_block(&mut self, block_index: usize) -> Result<Vec<ScreenRecord>, BinaryError> {
        let block = *self
            .blocks
            .get(block_index)
            .ok_or(BinaryError::Corrupt("block index out of range"))?;
        let raw = self.read_block_raw(&block)?;
        match block.kind {
            BlockKind::Dictionary => Ok(Vec::new()),
            BlockKind::Entries => {
                let entries =
                    decode_entries_block(&raw, &self.entries_dict, &self.assemblies_dict)?;
                Ok(entries.into_iter().map(ScreenRecord::Entry).collect())
            }
            BlockKind::Summaries => {
                let wire: Vec<WireSummary> = postcard::from_bytes(&raw)?;
                Ok(wire
                    .into_iter()
                    .map(|w| ScreenRecord::Summary(AssemblySummary::from(w)))
                    .collect())
            }
            BlockKind::Failures => {
                let wire: Vec<WireFailure> = postcard::from_bytes(&raw)?;
                Ok(wire
                    .into_iter()
                    .map(|w| {
                        ScreenRecord::Failure(AssemblyFailure {
                            kind: "failed",
                            assembly: w.assembly,
                            error: w.error,
                        })
                    })
                    .collect())
            }
        }
    }

    /// Streams all records across every block in file order, calling `visit` on each.
    pub fn visit_all(
        &mut self,
        mut visit: impl FnMut(ScreenRecord) -> Result<(), BinaryError>,
    ) -> Result<(), BinaryError> {
        for idx in 0..self.blocks.len() {
            if self.blocks[idx].kind == BlockKind::Dictionary {
                continue;
            }
            for record in self.read_block(idx)? {
                visit(record)?;
            }
        }
        Ok(())
    }

    fn read_block_raw(&mut self, block: &BlockIndexEntry) -> Result<Vec<u8>, BinaryError> {
        if block.offset < FILE_HEADER_BYTES as u64 {
            return Err(BinaryError::Corrupt("block offset inside file header"));
        }
        if block.raw_len as usize > MAX_BLOCK_RAW_BYTES
            || block.compressed_len as usize > MAX_BLOCK_RAW_BYTES
        {
            return Err(BinaryError::Corrupt("block exceeds maximum allowed size"));
        }
        self.reader.seek(SeekFrom::Start(block.offset))?;
        let mut header = [0u8; BLOCK_HEADER_BYTES];
        self.reader.read_exact(&mut header)?;
        if BlockKind::from_byte(header[0])? != block.kind {
            return Err(BinaryError::Corrupt("block kind mismatch"));
        }
        let raw_len = u32::from_le_bytes(header[4..8].try_into().unwrap());
        let comp_len = u32::from_le_bytes(header[8..12].try_into().unwrap());
        let expected_crc = u32::from_le_bytes(header[12..16].try_into().unwrap());
        if raw_len != block.raw_len || comp_len != block.compressed_len {
            return Err(BinaryError::Corrupt("block length mismatch"));
        }
        let mut comp = vec![0u8; comp_len as usize];
        self.reader.read_exact(&mut comp)?;
        if crc32fast::hash(&comp) != expected_crc {
            return Err(BinaryError::Corrupt("block CRC mismatch"));
        }
        let raw = zstd::bulk::decompress(&comp, raw_len as usize)?;
        if raw.len() != raw_len as usize {
            return Err(BinaryError::Corrupt("block decompressed length mismatch"));
        }
        Ok(raw)
    }
}
