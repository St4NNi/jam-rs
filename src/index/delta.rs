//! Split-tile reference-delta sequences of one cluster: small representative tiles, member edit
//! slices per tile and member group, and literal tiles for member spans that do not map.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

#![allow(
    dead_code,
    reason = "build and shard reads take this layout in the integration step"
)]

use super::IndexError;
use super::contig_table::ContigTable;
use super::packed::{PackedWriter, decode_block, encode_block};
use crate::FastMap;
use crate::seeds::{Seeder, base_code};
use crate::storage::ReadAt;
use serde::{Deserialize, Serialize};
use std::collections::BTreeSet;
use std::ops::Range;
use std::sync::Arc;

const MAGIC: [u8; 16] = *b"jam-rs delta seq";
const VERSION: u32 = 1;
/// Magic, version, the stored bytes of the directory block and four reserved bytes.
const HEADER_BYTES: u64 = 32;
/// The zstd level of contig names, as in packed sequences.
const NAME_LEVEL: i32 = 3;
/// Mapped pieces shorter than this are literal: their record costs about as much as the bases.
const MIN_PIECE: u64 = 48;
/// Most member or representative bases between two anchors that one segment bridges.
const MAX_GAP: u64 = 2_048;
/// Most diagonal shift (one indel) between two anchors that one segment bridges.
const MAX_SHIFT: u64 = 256;
/// Score drop that ends an ungapped extension, at +1 per match and -3 per mismatch.
const X_DROP: i64 = 30;
const MISMATCH: i64 = 3;
/// Upper bound of a decoded directory or slice; stored blocks above it are damaged.
const BLOCK_LIMIT: usize = 1 << 30;
/// Piece flags: the member reads the representative on the reverse strand; the piece starts
/// at its contig start; it ends at its contig end.
const REVERSE: u8 = 1;
const LEFT_EDGE: u8 = 2;
const RIGHT_EDGE: u8 = 4;

/// Settings of the split-tile layout.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) struct DeltaOptions {
    /// Bases of one representative or literal tile: 32,768 bases are 8 KiB packed.
    pub tile_bases: u32,
    /// Members whose pieces share one delta slice.
    pub group: u32,
    /// Most stored bytes of one delta slice; the largest pieces of a fuller slice turn literal.
    pub slice_cap: u32,
}

impl Default for DeltaOptions {
    fn default() -> Self {
        Self {
            tile_bases: 32_768,
            group: 16,
            slice_cap: 8 << 10,
        }
    }
}

impl DeltaOptions {
    fn validate(&self) -> Result<(), IndexError> {
        let tile_ok = (1_024..=1 << 20).contains(&self.tile_bases) && self.tile_bases % 4 == 0;
        if !tile_ok || self.group == 0 || self.slice_cap < 256 {
            return Err(IndexError::Input(format!("invalid delta options {self:?}")));
        }
        Ok(())
    }
}

/// The contigs of one entry, each a name and its bases.
pub(crate) type EntryContigs<'a> = &'a [(&'a [u8], &'a [u8])];

/// A cluster file and what its bytes hold.
pub(crate) struct EncodedCluster {
    pub bytes: Vec<u8>,
    pub stats: ClusterStats,
}

/// Stored bytes and pieces of one cluster file.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub(crate) struct ClusterStats {
    /// Header and directory block.
    pub directory_bytes: u64,
    pub rep_bytes: u64,
    pub slice_bytes: u64,
    pub literal_bytes: u64,
    /// Mapped member pieces, and those that copy the representative without edits.
    pub pieces: u64,
    pub exact_pieces: u64,
    /// Member bases stored as literal tiles.
    pub literal_bases: u64,
}

/// Encodes a cluster: the representative `rep` as tiles (entry 0), and each of `members` (entry
/// 1 on) as edit pieces against it where it maps and as literal tiles elsewhere. Every piece is
/// rebuilt and compared before it is kept, so decoding is lossless.
pub(crate) fn encode_cluster(
    rep: EntryContigs<'_>,
    members: &[EntryContigs<'_>],
    seeder: &Seeder,
    options: &DeltaOptions,
) -> Result<EncodedCluster, IndexError> {
    options.validate()?;
    let tile = u64::from(options.tile_bases);
    let reference = Reference::new(rep, seeder)?;
    let tiles = reference.length().div_ceil(tile) as usize;
    let group = options.group as usize;
    let groups = members.len().div_ceil(group);
    let mut entries = vec![reference.meta.clone()];
    let mut maps = Vec::with_capacity(members.len());
    for (index, &member) in members.iter().enumerate() {
        let (meta, codes) = pack_entry(member)?;
        let table = decode_table(&meta)?;
        let mapper = Mapper {
            reference: &reference,
            seeder,
            tile,
        };
        maps.push((table, mapper.pieces(member, &codes, index as u32 + 1)));
        entries.push(meta);
    }
    let mut slices: Vec<Vec<(usize, usize)>> = vec![Vec::new(); tiles * groups];
    for (index, (_, pieces)) in maps.iter().enumerate() {
        for (at, piece) in pieces.iter().enumerate() {
            let t = (u64::from(piece.record.rep_start) / tile) as usize;
            slices[t * groups + index / group].push((index, at));
        }
    }
    let mut stats = ClusterStats::default();
    let mut stored_slices = Vec::with_capacity(slices.len());
    for members_at in &mut slices {
        stored_slices.push(cap_slice(members_at, &mut maps, tile, options.slice_cap)?);
    }
    let mut rep_tiles = Vec::with_capacity(tiles);
    let mut body = Vec::new();
    for (t, packed) in reference.packed.chunks(tile as usize / 4).enumerate() {
        let start = body.len();
        encode_block(packed, &mut body)?;
        rep_tiles.push((body.len() - start) as u32);
        stats.rep_bytes += (body.len() - start) as u64;
        for stored in &stored_slices[t * groups..(t + 1) * groups] {
            body.extend_from_slice(stored);
            stats.slice_bytes += stored.len() as u64;
        }
    }
    for (((table, pieces), meta), &member) in maps.iter().zip(&mut entries[1..]).zip(members) {
        let codes = codes_of(member);
        let kept = pieces.iter().filter(|piece| !piece.literal);
        stats.pieces += kept.clone().count() as u64;
        stats.exact_pieces += kept.clone().filter(|piece| piece.script.is_empty()).count() as u64;
        let spans: Vec<Range<u64>> = kept.map(|piece| piece.entry_span(table)).collect();
        meta.tiles = member_tiles(pieces, table, tile);
        meta.literals = literal_spans(spans, table.bases());
        let mut literal = Vec::new();
        for &(start, length) in &meta.literals {
            literal.extend_from_slice(&codes[start as usize..(start + length) as usize]);
        }
        stats.literal_bases += literal.len() as u64;
        for chunk in literal.chunks(tile as usize) {
            let start = body.len();
            encode_block(&pack_codes(chunk), &mut body)?;
            meta.literal_tiles.push((body.len() - start) as u32);
            stats.literal_bytes += (body.len() - start) as u64;
        }
    }
    let directory = Directory {
        tile_bases: options.tile_bases,
        group: options.group,
        rep_tiles,
        slices: stored_slices.iter().map(|s| s.len() as u32).collect(),
        entries,
    };
    let encoded = postcard::to_allocvec(&directory).map_err(layout_error)?;
    let mut bytes = Vec::with_capacity(HEADER_BYTES as usize + encoded.len() + body.len());
    bytes.extend_from_slice(&MAGIC);
    bytes.extend_from_slice(&VERSION.to_le_bytes());
    bytes.extend_from_slice(&[0; 12]);
    encode_block(&encoded, &mut bytes)?;
    let stored = bytes.len() as u64 - HEADER_BYTES;
    bytes[20..28].copy_from_slice(&stored.to_le_bytes());
    stats.directory_bytes = bytes.len() as u64;
    bytes.extend_from_slice(&body);
    Ok(EncodedCluster { bytes, stats })
}

