//! Split-tile reference-delta sequences of one cluster: small representative tiles, member edit
//! slices per tile and member group, and literal tiles for member spans that do not map.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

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
        let tile_ok =
            (1_024..=1 << 20).contains(&self.tile_bases) && self.tile_bases.is_multiple_of(4);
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

/// An open cluster file: the directory and the place of every stored block. Each read asks for
/// the representative tiles, delta slices and literal tiles it needs at once.
pub(crate) struct ClusterSequence {
    source: Arc<dyn ReadAt>,
    tile: u64,
    group: usize,
    groups: usize,
    entries: Vec<EntryMeta>,
    tables: Vec<Arc<ContigTable>>,
    /// Stored ranges of the representative tiles, of the slices (tile-major) and of the
    /// literal tiles of each entry.
    rep_at: Vec<Range<u64>>,
    slice_at: Vec<Range<u64>>,
    literal_at: Vec<Vec<Range<u64>>>,
    /// Literal stream position of each literal span of each entry.
    literal_starts: Vec<Vec<u64>>,
}

/// One stored block a read needs.
#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
enum Block {
    Rep(usize),
    Slice(usize),
    Literal(usize, usize),
}

impl ClusterSequence {
    /// Opens a cluster file and checks its header, directory and block layout.
    pub(crate) fn open(source: Arc<dyn ReadAt>) -> Result<Self, IndexError> {
        let mut header = [0u8; HEADER_BYTES as usize];
        source.read_exact_at(0, &mut header)?;
        let wrong = || IndexError::format("cluster sequence layout");
        if header[..16] != MAGIC || header[16..20] != VERSION.to_le_bytes() {
            return Err(IndexError::format("not a cluster sequence of this version"));
        }
        let stored = u64::from_le_bytes(header[20..28].try_into().map_err(|_| wrong())?);
        let body_at = HEADER_BYTES.checked_add(stored).ok_or_else(wrong)?;
        if body_at > source.size() || stored > BLOCK_LIMIT as u64 {
            return Err(wrong());
        }
        let mut block = vec![0u8; stored as usize];
        source.read_exact_at(HEADER_BYTES, &mut block)?;
        let encoded = decode_block(&block, BLOCK_LIMIT)?;
        let directory: Directory = postcard::from_bytes(&encoded).map_err(layout_error)?;
        Self::layout(source, directory, body_at)
    }

    /// Checks the directory against the tables and places every stored block after `body_at`.
    fn layout(
        source: Arc<dyn ReadAt>,
        directory: Directory,
        body_at: u64,
    ) -> Result<Self, IndexError> {
        let wrong = || IndexError::format("cluster sequence layout");
        let options = DeltaOptions {
            tile_bases: directory.tile_bases,
            group: directory.group,
            slice_cap: u32::MAX,
        };
        options.validate()?;
        let tile = u64::from(directory.tile_bases);
        let tables = (directory.entries.iter())
            .map(|entry| decode_table(entry).map(Arc::new))
            .collect::<Result<Vec<_>, _>>()?;
        let rep_bases = tables.first().ok_or_else(wrong)?.bases();
        let tiles = rep_bases.div_ceil(tile) as usize;
        let group = directory.group as usize;
        let groups = (tables.len() - 1).div_ceil(group);
        if directory.rep_tiles.len() != tiles || directory.slices.len() != tiles * groups {
            return Err(wrong());
        }
        let mut at = body_at;
        let mut take = |bytes: u32| {
            let start = at;
            at += u64::from(bytes);
            start..at
        };
        let (mut rep_at, mut slice_at) = (Vec::new(), Vec::new());
        for t in 0..tiles {
            rep_at.push(take(directory.rep_tiles[t]));
            for &bytes in &directory.slices[t * groups..(t + 1) * groups] {
                slice_at.push(take(bytes));
            }
        }
        let (mut literal_at, mut literal_starts) = (Vec::new(), Vec::new());
        for (entry, table) in directory.entries.iter().zip(&tables) {
            let mut starts = Vec::with_capacity(entry.literals.len());
            let mut total = 0u64;
            let mut end = 0u64;
            for &(start, length) in &entry.literals {
                let past = start.checked_add(length).is_none_or(|e| e > table.bases());
                if start < end || length == 0 || past {
                    return Err(wrong());
                }
                starts.push(total);
                total += length;
                end = start + length;
            }
            let member_tiles = table.bases().div_ceil(tile) as usize;
            let tiles_ok = entry
                .tiles
                .iter()
                .all(|&(lo, hi)| lo <= hi && hi as usize <= tiles);
            if entry.literal_tiles.len() as u64 != total.div_ceil(tile)
                || !tiles_ok
                || (entry.tiles.len() != member_tiles && !entry.tiles.is_empty())
            {
                return Err(wrong());
            }
            literal_at.push(entry.literal_tiles.iter().map(|&b| take(b)).collect());
            literal_starts.push(starts);
        }
        if at != source.size() {
            return Err(wrong());
        }
        Ok(Self {
            source,
            tile,
            group,
            groups,
            entries: directory.entries,
            tables,
            rep_at,
            slice_at,
            literal_at,
            literal_starts,
        })
    }

    /// Entries of the cluster, the representative first.
    pub(crate) fn entry_count(&self) -> usize {
        self.tables.len()
    }

    /// The contig table of an entry.
    pub(crate) fn table(&self, entry: usize) -> Result<&Arc<ContigTable>, IndexError> {
        (self.tables.get(entry)).ok_or_else(|| IndexError::NoEntry(entry as u32))
    }

    /// The source of the cluster file, which its stored ranges are offsets into.
    pub(crate) fn source(&self) -> &Arc<dyn ReadAt> {
        &self.source
    }

    /// The contig names of an entry, in contig order.
    pub(crate) fn contig_names(&self, entry: usize) -> Result<Vec<Vec<u8>>, IndexError> {
        let table = self.table(entry)?;
        let wrong = || IndexError::format("cluster sequence names");
        let names = &self.entries[entry].names;
        let lines = zstd::bulk::decompress(names, BLOCK_LIMIT).map_err(|_| wrong())?;
        let names: Vec<Vec<u8>> = (lines.split_inclusive(|b| *b == b'\n'))
            .map(|line| line[..line.len() - 1].to_vec())
            .collect();
        if names.len() != table.contig_count() {
            return Err(wrong());
        }
        Ok(names)
    }

    /// Replaces `out` with bases `range` of a contig of an entry (contig coordinates) as upper
    /// case ASCII, as `PackedSequence::read` does.
    #[cfg(test)]
    pub(crate) fn read(
        &self,
        entry: usize,
        contig: usize,
        range: Range<u64>,
        out: &mut Vec<u8>,
    ) -> Result<(), IndexError> {
        let bounds = self.table(entry)?.contig_range(contig)?;
        if range.start > range.end || range.end > bounds.end - bounds.start {
            return Err(IndexError::Input(format!(
                "bases {range:?} lie outside contig {contig}"
            )));
        }
        self.read_bases(
            entry,
            bounds.start + range.start..bounds.start + range.end,
            out,
        )
    }

    /// Replaces `out` with bases `range` of an entry (entry coordinates) as upper case ASCII.
    /// Every block is checked against its CRC-32, and every base must be rebuilt exactly once.
    pub(crate) fn read_bases(
        &self,
        entry: usize,
        range: Range<u64>,
        out: &mut Vec<u8>,
    ) -> Result<(), IndexError> {
        out.clear();
        let table = self.table(entry)?;
        if range.start > range.end || range.end > table.bases() {
            return Err(IndexError::Input(format!(
                "bases {range:?} lie outside the entry"
            )));
        }
        if range.is_empty() {
            return Ok(());
        }
        let blocks = self.blocks(entry, &range);
        let fetched = self.fetch(&blocks)?;
        let mut codes = vec![UNSET; (range.end - range.start) as usize];
        if entry == 0 {
            self.copy_rep(&range, &blocks, &fetched, &mut codes)?;
        } else {
            self.copy_pieces(entry, &range, &blocks, &fetched, &mut codes)?;
            self.copy_literals(entry, &range, &blocks, &fetched, &mut codes)?;
        }
        if codes.contains(&UNSET) {
            return Err(IndexError::format("cluster sequence coverage"));
        }
        out.extend(codes.iter().map(|&code| b"ACGT"[usize::from(code)]));
        for run in table.runs_in(range.clone()) {
            let from = run.start.max(range.start) - range.start;
            let to = (run.start + u64::from(run.length)).min(range.end) - range.start;
            out[from as usize..to as usize].fill(run.byte);
        }
        Ok(())
    }

    /// The stored byte ranges that reads of these entry ranges need, in file order with adjacent
    /// blocks joined: members of one group share slices, and one tile's slices lie together.
    /// Hints pad their windows, so ranges are cut at the entry end.
    pub(crate) fn plan_reads(&self, requests: &[(usize, Range<u64>)]) -> Vec<Range<u64>> {
        let mut blocks = BTreeSet::new();
        for (entry, range) in requests {
            let Some(table) = self.tables.get(*entry) else {
                continue;
            };
            let range = range.start..range.end.min(table.bases());
            if !range.is_empty() {
                blocks.extend(self.blocks(*entry, &range));
            }
        }
        join_ranges(blocks.iter().map(|b| self.stored(*b)).collect())
    }

    /// The blocks of one entry range, found in the resident directory alone.
    fn blocks(&self, entry: usize, range: &Range<u64>) -> Vec<Block> {
        let mut blocks = BTreeSet::new();
        let meta = &self.entries[entry];
        let (first, last) = (range.start / self.tile, (range.end - 1) / self.tile);
        if entry == 0 {
            blocks.extend((first..=last).map(|t| Block::Rep(t as usize)));
        } else {
            let group = (entry - 1) / self.group;
            for k in first..=last {
                let Some(&(lo, hi)) = meta.tiles.get(k as usize) else {
                    continue;
                };
                for t in lo as usize..hi as usize {
                    blocks.insert(Block::Rep(t));
                    blocks.insert(Block::Slice(t * self.groups + group));
                }
            }
            for at in self.literal_tiles(entry, range) {
                blocks.insert(Block::Literal(entry, at));
            }
        }
        blocks.into_iter().collect()
    }

    /// Literal tiles of the literal spans of an entry that overlap `range`.
    fn literal_tiles(&self, entry: usize, range: &Range<u64>) -> Vec<usize> {
        let spans = &self.entries[entry].literals;
        let first = spans.partition_point(|&(start, length)| start + length <= range.start);
        let mut tiles = Vec::new();
        for (at, &(start, length)) in spans.iter().enumerate().skip(first) {
            if start >= range.end {
                break;
            }
            let from = self.literal_starts[entry][at] + range.start.max(start) - start;
            let to = self.literal_starts[entry][at] + range.end.min(start + length) - start;
            for tile in from / self.tile..=(to - 1) / self.tile {
                if tiles.last() != Some(&(tile as usize)) {
                    tiles.push(tile as usize);
                }
            }
        }
        tiles
    }

    fn stored(&self, block: Block) -> Range<u64> {
        match block {
            Block::Rep(t) => self.rep_at[t].clone(),
            Block::Slice(at) => self.slice_at[at].clone(),
            Block::Literal(entry, at) => self.literal_at[entry][at].clone(),
        }
    }

    /// Reads all blocks in one request of joined ranges, so they arrive in one round trip.
    fn fetch(&self, blocks: &[Block]) -> Result<Vec<Vec<u8>>, IndexError> {
        let ranges: Vec<Range<u64>> = blocks.iter().map(|&block| self.stored(block)).collect();
        let joined = join_ranges(ranges.clone());
        let mut buffers: Vec<Vec<u8>> = (joined.iter())
            .map(|range| vec![0u8; (range.end - range.start) as usize])
            .collect();
        let mut reads: Vec<(u64, &mut [u8])> = (joined.iter().zip(&mut buffers))
            .map(|(range, buffer)| (range.start, buffer.as_mut_slice()))
            .collect();
        self.source.read_ranges_at(&mut reads)?;
        let block = |range: &Range<u64>| {
            if range.is_empty() {
                return Vec::new();
            }
            let at = joined.partition_point(|joined| joined.end <= range.start);
            let start = (range.start - joined[at].start) as usize;
            buffers[at][start..start + (range.end - range.start) as usize].to_vec()
        };
        Ok(ranges.iter().map(block).collect())
    }

    fn copy_rep(
        &self,
        range: &Range<u64>,
        blocks: &[Block],
        fetched: &[Vec<u8>],
        codes: &mut [u8],
    ) -> Result<(), IndexError> {
        for (block, stored) in blocks.iter().zip(fetched) {
            let Block::Rep(t) = *block else { continue };
            let tile_codes = self.tile_codes(t, stored)?;
            let start = t as u64 * self.tile;
            copy_overlap(&tile_codes, start, range, codes);
        }
        Ok(())
    }

    /// Rebuilds the pieces of `entry` that overlap `range` from their representative tiles.
    fn copy_pieces(
        &self,
        entry: usize,
        range: &Range<u64>,
        blocks: &[Block],
        fetched: &[Vec<u8>],
        codes: &mut [u8],
    ) -> Result<(), IndexError> {
        let table = &self.tables[entry];
        let mut tiles = FastMap::default();
        for (block, stored) in blocks.iter().zip(fetched) {
            if let Block::Rep(t) = *block {
                tiles.insert(t, self.tile_codes(t, stored)?);
            }
        }
        let mut oriented = Vec::new();
        let mut rebuilt = Vec::new();
        for (block, stored) in blocks.iter().zip(fetched) {
            let Block::Slice(at) = *block else { continue };
            if stored.is_empty() {
                continue;
            }
            let tile_codes = tiles.get(&(at / self.groups)).ok_or_else(layout_wrong)?;
            let slice: Slice =
                postcard::from_bytes(&decode_block(stored, BLOCK_LIMIT)?).map_err(layout_error)?;
            for piece in slice.pieces.iter().filter(|p| p.member as usize == entry) {
                let start = table.contig_range(piece.contig as usize)?.start + piece.offset;
                let span = start..start + u64::from(piece.length);
                if span.end <= range.start || span.start >= range.end {
                    continue;
                }
                let rep = piece.rep_start as usize..(piece.rep_start + piece.rep_length) as usize;
                let bases = tile_codes.get(rep).ok_or_else(layout_wrong)?;
                orient(bases, piece.flags & REVERSE != 0, &mut oriented);
                let script = match piece.script {
                    0 => &[][..],
                    id => slice
                        .scripts
                        .get(id as usize - 1)
                        .ok_or_else(layout_wrong)?,
                };
                rebuild(&oriented, script, &mut rebuilt)?;
                if rebuilt.len() as u64 != u64::from(piece.length) {
                    return Err(layout_wrong());
                }
                copy_overlap(&rebuilt, start, range, codes);
            }
        }
        Ok(())
    }

    fn copy_literals(
        &self,
        entry: usize,
        range: &Range<u64>,
        blocks: &[Block],
        fetched: &[Vec<u8>],
        codes: &mut [u8],
    ) -> Result<(), IndexError> {
        let mut stream = FastMap::default();
        for (block, stored) in blocks.iter().zip(fetched) {
            if let Block::Literal(_, at) = *block {
                let packed = decode_block(stored, self.tile as usize / 4)?;
                stream.insert(at, unpack_codes(&packed, self.tile as usize));
            }
        }
        let spans = &self.entries[entry].literals;
        let first = spans.partition_point(|&(start, length)| start + length <= range.start);
        for (at, &(start, length)) in spans.iter().enumerate().skip(first) {
            if start >= range.end {
                break;
            }
            let (mut base, to) = (range.start.max(start), range.end.min(start + length));
            let mut position = self.literal_starts[entry][at] + base - start;
            while base < to {
                let tile_codes = stream
                    .get(&((position / self.tile) as usize))
                    .ok_or_else(layout_wrong)?;
                let offset = (position % self.tile) as usize;
                let count = ((to - base) as usize).min(tile_codes.len().saturating_sub(offset));
                if count == 0 {
                    return Err(layout_wrong());
                }
                let at = (base - range.start) as usize;
                codes[at..at + count].copy_from_slice(&tile_codes[offset..offset + count]);
                (base, position) = (base + count as u64, position + count as u64);
            }
        }
        Ok(())
    }

    fn tile_codes(&self, t: usize, stored: &[u8]) -> Result<Vec<u8>, IndexError> {
        let packed = decode_block(stored, self.tile as usize / 4)?;
        let bases = (self.tables[0].bases() - t as u64 * self.tile).min(self.tile) as usize;
        if packed.len() != bases.div_ceil(4) {
            return Err(layout_wrong());
        }
        Ok(unpack_codes(&packed, bases))
    }
}

/// What a reader keeps of one entry: its contig table, its zstd names, the representative tiles
/// each of its member tiles needs, its literal spans and the stored bytes of its literal tiles.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
struct EntryMeta {
    table: Vec<u8>,
    runs_offset: u64,
    names: Vec<u8>,
    /// Per member tile, the representative tiles `lo..hi` its pieces use.
    tiles: Vec<(u32, u32)>,
    /// Literal spans in entry coordinates, ascending and disjoint: start and length.
    literals: Vec<(u64, u64)>,
    literal_tiles: Vec<u32>,
}

/// The directory block: layout settings, stored bytes of every block, and the entries.
#[derive(Serialize, Deserialize)]
struct Directory {
    tile_bases: u32,
    group: u32,
    rep_tiles: Vec<u32>,
    /// Tile-major: the slice of tile t and group g is `t * groups + g`.
    slices: Vec<u32>,
    entries: Vec<EntryMeta>,
}

/// The pieces of one representative tile and one member group, with their deduplicated edit
/// scripts. Script 0 is the exact copy and is not stored.
#[derive(Default, Serialize, Deserialize)]
struct Slice {
    scripts: Vec<Vec<Edit>>,
    pieces: Vec<Piece>,
}

/// One difference of a member piece from its oriented representative bases, `skip` bases after
/// the previous one.
#[derive(Clone, Debug, Eq, Hash, PartialEq, Serialize, Deserialize)]
enum Edit {
    /// One base replaced by `code`.
    Snp { skip: u32, code: u8 },
    /// Representative bases left out.
    Del { skip: u32, length: u32 },
    /// Member bases (two bits each) put in before the next representative base.
    Ins {
        skip: u32,
        length: u32,
        packed: Vec<u8>,
    },
}

/// One member stretch within one contig that copies bases of one representative tile.
#[derive(Clone, Debug, Serialize, Deserialize)]
struct Piece {
    member: u32,
    contig: u32,
    /// Contig position of the first member base.
    offset: u64,
    /// Member bases.
    length: u32,
    /// Representative bases `rep_start..rep_start + rep_length` within the tile.
    rep_start: u32,
    rep_length: u32,
    flags: u8,
    script: u32,
}

/// A piece while a cluster is encoded: its record with the representative start in entry
/// coordinates, its script, and whether it was moved to the literal tiles.
struct Drafted {
    record: Piece,
    script: Vec<Edit>,
    literal: bool,
}

impl Drafted {
    fn entry_span(&self, table: &ContigTable) -> Range<u64> {
        let start = table
            .contig_range(self.record.contig as usize)
            .map_or(0, |r| r.start);
        let start = start + self.record.offset;
        start..start + u64::from(self.record.length)
    }

    /// Bytes the script adds to its slice, roughly, to choose which pieces turn literal.
    fn weight(&self) -> usize {
        16 + (self.script.iter())
            .map(|edit| match edit {
                Edit::Ins { packed, .. } => 8 + packed.len(),
                _ => 6,
            })
            .sum::<usize>()
    }
}

/// The representative prepared for mapping: its codes on both strands, its packed bases and the
/// single position and strand of each of its seeds that occurs once.
struct Reference {
    forward: Vec<u8>,
    reverse: Vec<u8>,
    seeds: FastMap<u64, (u32, bool)>,
    k: u64,
    meta: EntryMeta,
    packed: Vec<u8>,
}

/// Position marking a seed that occurs more than once in the representative.
const REPEATED: u32 = u32::MAX;

impl Reference {
    fn new(rep: EntryContigs<'_>, seeder: &Seeder) -> Result<Self, IndexError> {
        let mut writer = PackedWriter::new();
        for &(name, bases) in rep {
            writer.add_contig(name, bases)?;
        }
        if writer.bases() >= u64::from(REPEATED) {
            return Err(IndexError::Input(
                "a cluster representative needs fewer than 4 Gbp".into(),
            ));
        }
        let meta = entry_meta(&writer)?;
        let forward = codes_of(rep);
        let reverse = forward.iter().rev().map(|&code| 3 - code).collect();
        let mut seeds: FastMap<u64, (u32, bool)> = FastMap::default();
        let mut start = 0u32;
        for &(_, bases) in rep {
            seeder.seeds(bases, |kmer| {
                let position = start + kmer.position as u32;
                seeds
                    .entry(kmer.hash)
                    .and_modify(|seen| seen.0 = REPEATED)
                    .or_insert((position, kmer.reverse));
            });
            start += bases.len() as u32;
        }
        let mut packed = writer.packed_bytes().to_vec();
        packed.resize(writer.bases().div_ceil(4) as usize, 0);
        Ok(Self {
            forward,
            reverse,
            seeds,
            k: u64::from(seeder.scheme().k),
            meta,
            packed,
        })
    }

    fn length(&self) -> u64 {
        self.forward.len() as u64
    }

    fn strand(&self, reverse: bool) -> &[u8] {
        if reverse {
            &self.reverse
        } else {
            &self.forward
        }
    }
}

/// A verified seed match: member contig position, oriented representative position, strand.
#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
struct Anchor {
    member: u64,
    reverse: bool,
    rep: u64,
}

/// One difference at oriented representative position `at` while a segment is built.
#[derive(Clone, Debug, Eq, PartialEq)]
struct Change {
    at: u64,
    kind: ChangeKind,
}

#[derive(Clone, Debug, Eq, PartialEq)]
enum ChangeKind {
    Snp(u8),
    Del(u64),
    Ins(Vec<u8>),
}

/// Member contig bases `member` that copy oriented representative bases `rep` with `changes`.
struct Segment {
    member: Range<u64>,
    rep: Range<u64>,
    reverse: bool,
    changes: Vec<Change>,
}

/// Maps member contigs onto one representative with the seeder that indexed it.
struct Mapper<'a> {
    reference: &'a Reference,
    seeder: &'a Seeder,
    tile: u64,
}

impl Mapper<'_> {
    /// The pieces of one member: every mapped segment of every contig, cut at representative
    /// tile boundaries. A piece that does not rebuild its member bases exactly is literal.
    fn pieces(&self, contigs: EntryContigs<'_>, codes: &[u8], member: u32) -> Vec<Drafted> {
        let mut pieces = Vec::new();
        let mut start = 0usize;
        for (contig, &(_, bases)) in contigs.iter().enumerate() {
            let contig_codes = &codes[start..start + bases.len()];
            start += bases.len();
            let anchors = self.anchors(bases, contig_codes);
            let length = bases.len() as u64;
            for segment in build_segments(self.reference, contig_codes, &anchors) {
                for mut piece in cut_segment(self.reference, segment, self.tile, contig_codes) {
                    let record = &mut piece.record;
                    (record.member, record.contig) = (member, contig as u32);
                    let end = record.offset + u64::from(record.length);
                    record.flags |= if record.offset == 0 { LEFT_EDGE } else { 0 };
                    record.flags |= if end == length { RIGHT_EDGE } else { 0 };
                    pieces.push(piece);
                }
            }
        }
        pieces
    }

    /// The seeds of a member contig that occur once in the representative, checked base by
    /// base, in member order.
    fn anchors(&self, bases: &[u8], codes: &[u8]) -> Vec<Anchor> {
        let reference = self.reference;
        let (k, length) = (reference.k, reference.length());
        let mut anchors = Vec::new();
        self.seeder.seeds(bases, |kmer| {
            let Some(&(position, flipped)) = reference.seeds.get(&kmer.hash) else {
                return;
            };
            if position == REPEATED {
                return;
            }
            let reverse = kmer.reverse != flipped;
            let rep = match reverse {
                true => length - u64::from(position) - k,
                false => u64::from(position),
            };
            let (member, oriented) = (kmer.position as usize, reference.strand(reverse));
            let seed = codes.get(member..member + k as usize);
            if seed.is_some() && seed == oriented.get(rep as usize..(rep + k) as usize) {
                anchors.push(Anchor {
                    member: kmer.position,
                    reverse,
                    rep,
                });
            }
        });
        anchors.sort_unstable();
        anchors.dedup();
        anchors
    }
}

/// Mapped segments of a member contig, greedily in member order: each starts at the first anchor
/// past the last one, extends both ways without gaps and bridges to near anchors past gaps.
fn build_segments(reference: &Reference, codes: &[u8], anchors: &[Anchor]) -> Vec<Segment> {
    let mut segments = Vec::new();
    let mut covered = 0u64;
    let mut next = 0usize;
    while next < anchors.len() {
        if anchors[next].member < covered {
            next += 1;
            continue;
        }
        let segment = extend_anchor(reference, codes, anchors, next, covered);
        if segment.member.end - segment.member.start < MIN_PIECE {
            next += 1;
            continue;
        }
        covered = segment.member.end;
        segments.push(segment);
        next = anchors.partition_point(|anchor| anchor.member < covered);
    }
    segments
}

/// The segment grown from anchor `first`: left of it down to `floor`, right of it through every
/// anchor it can bridge.
fn extend_anchor(
    reference: &Reference,
    codes: &[u8],
    anchors: &[Anchor],
    first: usize,
    floor: u64,
) -> Segment {
    let anchor = anchors[first];
    let oriented = reference.strand(anchor.reverse);
    let (left, mut changes) = extend_left(oriented, codes, anchor.member, anchor.rep, floor);
    let (mut member, mut rep, mut index) = (anchor.member, anchor.rep, first);
    loop {
        let (end_member, end_rep) = extend_right(oriented, codes, member, rep, &mut changes);
        match bridge(anchors, index, end_member, end_rep, anchor.reverse) {
            Some(next) => {
                let target = anchors[next];
                bridge_gap(
                    oriented,
                    codes,
                    (end_member, end_rep),
                    (target.member, target.rep),
                    &mut changes,
                );
                (member, rep, index) = (target.member, target.rep, next);
            }
            None => {
                let start = anchor.member - left;
                return Segment {
                    member: start..end_member,
                    rep: anchor.rep - left..end_rep,
                    reverse: anchor.reverse,
                    changes,
                };
            }
        }
    }
}

/// Extends left of member `member` and oriented representative `rep` without gaps, not below
/// member `floor`. Returns the bases taken and their substitutions, ascending.
fn extend_left(
    oriented: &[u8],
    codes: &[u8],
    member: u64,
    rep: u64,
    floor: u64,
) -> (u64, Vec<Change>) {
    let reach = (member - floor).min(rep);
    let (mut score, mut best, mut taken) = (0i64, 0i64, 0u64);
    let mut seen = Vec::new();
    for step in 1..=reach {
        let (m, r) = ((member - step) as usize, (rep - step) as usize);
        if codes[m] == oriented[r] {
            score += 1;
        } else {
            score -= MISMATCH;
            seen.push(Change {
                at: r as u64,
                kind: ChangeKind::Snp(codes[m]),
            });
        }
        if score > best {
            (best, taken) = (score, step);
        } else if score < best - X_DROP {
            break;
        }
    }
    seen.retain(|change| change.at >= rep - taken);
    seen.reverse();
    (taken, seen)
}

/// Extends right of a matched start without gaps and adds the substitutions of the kept part.
/// Returns the member and representative ends.
fn extend_right(
    oriented: &[u8],
    codes: &[u8],
    member: u64,
    rep: u64,
    changes: &mut Vec<Change>,
) -> (u64, u64) {
    let reach = (codes.len() as u64 - member).min(oriented.len() as u64 - rep);
    let (mut score, mut best, mut taken) = (0i64, 0i64, 0u64);
    let mark = changes.len();
    for step in 0..reach {
        let (m, r) = ((member + step) as usize, (rep + step) as usize);
        if codes[m] == oriented[r] {
            score += 1;
        } else {
            score -= MISMATCH;
            changes.push(Change {
                at: r as u64,
                kind: ChangeKind::Snp(codes[m]),
            });
        }
        if score > best {
            (best, taken) = (score, step + 1);
        } else if score < best - X_DROP {
            break;
        }
    }
    let end = rep + taken;
    let kept = changes[mark..].iter().take_while(|c| c.at < end).count();
    changes.truncate(mark + kept);
    (member + taken, end)
}

/// The first anchor after `index` on the same strand that one gap and at most one indel away
/// from the ends reaches.
fn bridge(anchors: &[Anchor], index: usize, member: u64, rep: u64, reverse: bool) -> Option<usize> {
    let from = anchors.partition_point(|anchor| anchor.member < member);
    (from.max(index + 1)..anchors.len())
        .take_while(|&at| anchors[at].member - member <= MAX_GAP)
        .find(|&at| {
            let anchor = anchors[at];
            let shift = (anchor.rep as i64 - rep as i64) - (anchor.member as i64 - member as i64);
            anchor.reverse == reverse
                && anchor.rep >= rep
                && anchor.rep - rep <= MAX_GAP
                && shift.unsigned_abs() <= MAX_SHIFT
        })
}

/// Adds the changes that turn representative bases `from.1..to.1` into member bases
/// `from.0..to.0`: matches kept on both diagonals, substitutions, then one indel.
fn bridge_gap(
    oriented: &[u8],
    codes: &[u8],
    from: (u64, u64),
    to: (u64, u64),
    changes: &mut Vec<Change>,
) {
    let (member, rep) = ((to.0 - from.0) as usize, (to.1 - from.1) as usize);
    let (m, r) = (from.0 as usize, from.1 as usize);
    let common = member.min(rep);
    let prefix = (0..common)
        .take_while(|&at| codes[m + at] == oriented[r + at])
        .count();
    let suffix = (0..common - prefix)
        .take_while(|&at| codes[m + member - 1 - at] == oriented[r + rep - 1 - at])
        .count();
    let (inner_member, inner_rep) = (member - prefix - suffix, rep - prefix - suffix);
    let paired = inner_member.min(inner_rep);
    for at in prefix..prefix + paired {
        if codes[m + at] != oriented[r + at] {
            changes.push(Change {
                at: (r + at) as u64,
                kind: ChangeKind::Snp(codes[m + at]),
            });
        }
    }
    let at = (r + prefix + paired) as u64;
    if inner_rep > paired {
        changes.push(Change {
            at,
            kind: ChangeKind::Del((inner_rep - paired) as u64),
        });
    } else if inner_member > paired {
        let inserted = codes[m + prefix + paired..m + prefix + inner_member].to_vec();
        changes.push(Change {
            at,
            kind: ChangeKind::Ins(inserted),
        });
    }
}

/// Cuts a segment at the oriented representative tile boundaries into pieces with block-local
/// scripts. Each piece is rebuilt and compared; one that differs or costs too much is literal.
fn cut_segment(reference: &Reference, segment: Segment, tile: u64, codes: &[u8]) -> Vec<Drafted> {
    let Segment {
        member,
        rep,
        reverse,
        mut changes,
    } = segment;
    let length = reference.length();
    let oriented = reference.strand(reverse);
    let mut pieces = Vec::new();
    let (mut cursor, mut next) = (member.start, 0usize);
    let mut start = rep.start;
    let mut rebuilt = Vec::new();
    while start < rep.end {
        let cut = if reverse {
            // Oriented position o is representative position length - 1 - o.
            let rest = (length - start) % tile;
            start + if rest == 0 { tile } else { rest }
        } else {
            (start / tile + 1) * tile
        };
        let end = cut.min(rep.end);
        let (piece_start, mut last) = (cursor, start);
        let mut script = Vec::new();
        while let Some(change) = changes.get(next).cloned() {
            let inside = change.at < end
                || (change.at == end
                    && end == rep.end
                    && matches!(change.kind, ChangeKind::Ins(_)));
            if !inside {
                break;
            }
            let skip = (change.at - last) as u32;
            cursor += change.at - last;
            match &change.kind {
                ChangeKind::Snp(code) => {
                    script.push(Edit::Snp { skip, code: *code });
                    (last, cursor) = (change.at + 1, cursor + 1);
                }
                ChangeKind::Del(deleted) => {
                    let here = (*deleted).min(end - change.at);
                    script.push(Edit::Del {
                        skip,
                        length: here as u32,
                    });
                    last = change.at + here;
                    if here < *deleted {
                        changes[next] = Change {
                            at: end,
                            kind: ChangeKind::Del(deleted - here),
                        };
                        break;
                    }
                }
                ChangeKind::Ins(bases) => {
                    script.push(Edit::Ins {
                        skip,
                        length: bases.len() as u32,
                        packed: pack_codes(bases),
                    });
                    (last, cursor) = (change.at, cursor + bases.len() as u64);
                }
            }
            next += 1;
        }
        cursor += end - last;
        let member_bases = cursor - piece_start;
        let rep_start = if reverse { length - end } else { start };
        let mut drafted = Drafted {
            record: Piece {
                member: 0,
                contig: 0,
                offset: piece_start,
                length: member_bases as u32,
                rep_start: rep_start as u32,
                rep_length: (end - start) as u32,
                flags: if reverse { REVERSE } else { 0 },
                script: 0,
            },
            script,
            literal: false,
        };
        let expected = &codes[piece_start as usize..cursor as usize];
        let exact = rebuild(
            &oriented[start as usize..end as usize],
            &drafted.script,
            &mut rebuilt,
        )
        .is_ok_and(|()| rebuilt == expected);
        debug_assert!(exact, "a delta piece must rebuild its member bases");
        let costly = drafted.weight() as u64 * 8 > member_bases;
        drafted.literal = !exact || costly || member_bases < MIN_PIECE;
        if member_bases > 0 {
            pieces.push(drafted);
        }
        start = end;
    }
    pieces
}

/// Moves the heaviest pieces of one slice to the literal tiles until it fits `cap`, then returns
/// its stored bytes, or none for an empty slice.
fn cap_slice(
    members_at: &mut [(usize, usize)],
    maps: &mut [(ContigTable, Vec<Drafted>)],
    tile: u64,
    cap: u32,
) -> Result<Vec<u8>, IndexError> {
    members_at.sort_unstable_by_key(|&(index, at)| {
        let piece = &maps[index].1[at];
        std::cmp::Reverse(piece.weight())
    });
    let mut dropped = 0;
    loop {
        let mut slice = Slice::default();
        let mut ids: FastMap<Vec<Edit>, u32> = FastMap::default();
        let mut kept: Vec<(usize, usize)> = (members_at[dropped..].iter())
            .filter(|&&(index, at)| !maps[index].1[at].literal)
            .copied()
            .collect();
        kept.sort_unstable();
        for (index, at) in kept {
            let piece = &maps[index].1[at];
            let mut record = piece.record.clone();
            record.rep_start = (u64::from(record.rep_start) % tile) as u32;
            record.script = match piece.script.is_empty() {
                true => 0,
                false => *ids.entry(piece.script.clone()).or_insert_with(|| {
                    slice.scripts.push(piece.script.clone());
                    slice.scripts.len() as u32
                }),
            };
            slice.pieces.push(record);
        }
        if slice.pieces.is_empty() {
            return Ok(Vec::new());
        }
        let encoded = postcard::to_allocvec(&slice).map_err(layout_error)?;
        let mut stored = Vec::new();
        encode_block(&encoded, &mut stored)?;
        if stored.len() <= cap as usize || dropped == members_at.len() {
            return Ok(stored);
        }
        let (index, at) = members_at[dropped];
        maps[index].1[at].literal = true;
        dropped += 1;
    }
}

/// For each member tile, the representative tiles its kept pieces use.
fn member_tiles(pieces: &[Drafted], table: &ContigTable, tile: u64) -> Vec<(u32, u32)> {
    let mut tiles = vec![(u32::MAX, 0u32); table.bases().div_ceil(tile) as usize];
    for piece in pieces.iter().filter(|piece| !piece.literal) {
        let span = piece.entry_span(table);
        let t = (u64::from(piece.record.rep_start) / tile) as u32;
        for k in span.start / tile..=(span.end - 1) / tile {
            let slot = &mut tiles[k as usize];
            *slot = (slot.0.min(t), slot.1.max(t + 1));
        }
    }
    for slot in &mut tiles {
        if slot.0 == u32::MAX {
            *slot = (0, 0);
        }
    }
    tiles
}

/// The parts of `0..bases` that no mapped span covers, ascending.
fn literal_spans(mut mapped: Vec<Range<u64>>, bases: u64) -> Vec<(u64, u64)> {
    mapped.sort_unstable_by_key(|span| span.start);
    let mut spans = Vec::new();
    let mut at = 0u64;
    for span in mapped {
        if span.start > at {
            spans.push((at, span.start - at));
        }
        at = at.max(span.end);
    }
    if bases > at {
        spans.push((at, bases - at));
    }
    spans
}

/// Rebuilds member codes from oriented representative codes and a piece script.
fn rebuild(oriented: &[u8], script: &[Edit], out: &mut Vec<u8>) -> Result<(), IndexError> {
    out.clear();
    let mut at = 0usize;
    let take = |at: usize, skip: u32| {
        let end = at
            .checked_add(skip as usize)
            .filter(|&end| end <= oriented.len());
        end.ok_or_else(layout_wrong)
    };
    for edit in script {
        match edit {
            Edit::Snp { skip, code } => {
                let end = take(at, *skip)?;
                out.extend_from_slice(&oriented[at..end]);
                if end >= oriented.len() || *code > 3 {
                    return Err(layout_wrong());
                }
                out.push(*code);
                at = end + 1;
            }
            Edit::Del { skip, length } => {
                let end = take(at, *skip)?;
                out.extend_from_slice(&oriented[at..end]);
                at = take(end, *length)?;
            }
            Edit::Ins {
                skip,
                length,
                packed,
            } => {
                let end = take(at, *skip)?;
                out.extend_from_slice(&oriented[at..end]);
                if packed.len() != (*length as usize).div_ceil(4) {
                    return Err(layout_wrong());
                }
                out.extend_from_slice(&unpack_codes(packed, *length as usize));
                at = end;
            }
        }
    }
    out.extend_from_slice(&oriented[at..]);
    Ok(())
}

/// Representative codes as the member reads them: as they are, or reverse complemented.
fn orient(bases: &[u8], reverse: bool, out: &mut Vec<u8>) {
    out.clear();
    if reverse {
        out.extend(bases.iter().rev().map(|&code| 3 - code));
    } else {
        out.extend_from_slice(bases);
    }
}

/// Sorts ranges, drops empty ones and joins those that touch or overlap.
fn join_ranges(mut ranges: Vec<Range<u64>>) -> Vec<Range<u64>> {
    ranges.sort_unstable_by_key(|range| range.start);
    let mut joined: Vec<Range<u64>> = Vec::with_capacity(ranges.len());
    for range in ranges.into_iter().filter(|range| !range.is_empty()) {
        match joined.last_mut() {
            Some(last) if last.end >= range.start => last.end = last.end.max(range.end),
            _ => joined.push(range),
        }
    }
    joined
}

/// Marks a base no block has written yet.
const UNSET: u8 = 4;

/// Copies the codes of entry positions `start..` that fall inside `range` into `codes`.
fn copy_overlap(source: &[u8], start: u64, range: &Range<u64>, codes: &mut [u8]) {
    let from = range.start.max(start);
    let to = range.end.min(start + source.len() as u64);
    if from < to {
        let (a, b) = ((from - start) as usize, (to - start) as usize);
        let at = (from - range.start) as usize;
        codes[at..at + b - a].copy_from_slice(&source[a..b]);
    }
}

/// The metadata and per-base codes (A for bytes other than A, C, G, T) of one entry.
fn pack_entry(contigs: EntryContigs<'_>) -> Result<(EntryMeta, Vec<u8>), IndexError> {
    let mut writer = PackedWriter::new();
    for &(name, bases) in contigs {
        writer.add_contig(name, bases)?;
    }
    Ok((entry_meta(&writer)?, codes_of(contigs)))
}

fn entry_meta(writer: &PackedWriter) -> Result<EntryMeta, IndexError> {
    let mut table = Vec::new();
    let runs_offset = writer.contig_table().encode(&mut table);
    let names = zstd::bulk::compress(writer.name_lines(), NAME_LEVEL)?;
    Ok(EntryMeta {
        table,
        runs_offset,
        names,
        ..EntryMeta::default()
    })
}

fn decode_table(meta: &EntryMeta) -> Result<ContigTable, IndexError> {
    ContigTable::decode(&meta.table, meta.runs_offset)
}

fn codes_of(contigs: EntryContigs<'_>) -> Vec<u8> {
    (contigs.iter())
        .flat_map(|(_, bases)| bases.iter().map(|&byte| base_code(byte).unwrap_or(0)))
        .collect()
}

/// Packs codes four per byte, the first lowest, as packed sequences do.
fn pack_codes(codes: &[u8]) -> Vec<u8> {
    (codes.chunks(4))
        .map(|quad| (quad.iter().enumerate()).fold(0u8, |byte, (at, &c)| byte | c << (2 * at)))
        .collect()
}

/// The first `bases` codes of packed bytes.
fn unpack_codes(packed: &[u8], bases: usize) -> Vec<u8> {
    let mut codes = Vec::with_capacity(bases);
    for &byte in packed {
        for at in 0..4 {
            if codes.len() < bases {
                codes.push((byte >> (2 * at)) & 3);
            }
        }
    }
    codes
}

fn layout_error(_: postcard::Error) -> IndexError {
    layout_wrong()
}

fn layout_wrong() -> IndexError {
    IndexError::format("cluster sequence layout")
}

#[cfg(test)]
#[path = "delta_tests.rs"]
mod tests;
