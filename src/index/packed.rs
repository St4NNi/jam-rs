//! The packed sequence of one entry (stage 3): contigs at 2 bits per base in checked blocks, and
//! the contig names in checked zstd blocks, so a read fetches only the blocks it needs.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::IndexError;
use super::bits::{u32_at, u64_at};
use super::contig_table::{ContigTable, Run};
use super::delta::{
    ClusterSequence, CopyRuns, DecodedCache, DirPage, ExactKey, LitTiles, TileBytes,
};
use super::placement::Placement;
#[cfg(test)]
use super::scratch::SKIP_MMAP;
use super::scratch::{use_mmap, with_bytes};
use crate::seeds::base_code;
use crate::storage::{ReadAt, ReadCost, will_need_ranges};
use rayon::prelude::*;
use std::borrow::Cow;
use std::cell::RefCell;
use std::collections::BTreeMap;
use std::ops::Range;
use std::sync::atomic::{AtomicU16, Ordering};
use std::sync::{Arc, OnceLock, RwLock, Weak};

const MAGIC: [u8; 16] = *b"jam-rs 2bit seq\0";
const VERSION: u32 = 1;
/// Fixed fields before the name-block ends, contig table and optional names.
pub(super) const HEADER_BYTES: u64 = 72;
/// Bytes of one stored block: packed bases, then their CRC-32.
pub(crate) const BLOCK_BYTES: u64 = 4096;
/// Packed bases of one block, so 16,368 bases.
const BLOCK_DATA: u64 = BLOCK_BYTES - 4;
/// Fewest contigs whose names form one name block.
const NAME_BLOCK: u64 = 256;
const INLINE_NAMES_MAX: u64 = 64 << 10;
/// Flag in header[52..56] marking Markov-rANS compressed superblocks with trailing `base_bytes`.
const COMP_FLAG: u32 = 1 << 31;
/// Bases per compressed rANS sub-chunk inside a 32,768-base superblock (`2 KiB` raw 2-bit).
const SUB_BASES: u64 = 8_192;
/// Packed 2-bit bytes of one full 8,192-base sub-chunk.
const SUB_PACKED: usize = (SUB_BASES / 4) as usize;
/// Cache key bit distinguishing decoded compressed sub-chunks from raw 4 KiB frame offsets.
const SUPER_KEY: u64 = 1 << 63;

/// Keep the fixed fields and name-block directory within 4 KiB.
const INDEX_SLOTS: u64 = (BLOCK_BYTES - HEADER_BYTES) / 8;
/// The zstd level of name blocks: level 1 compresses ~2.5x faster with near-identical ratio.
const NAME_LEVEL: i32 = 1;

/// Collects the contigs of one entry and encodes its packed sequence file.
#[derive(Default)]
pub struct PackedWriter {
    starts: Vec<u64>,
    /// Every contig name followed by a line feed.
    names: Vec<u8>,
    runs: Vec<Run>,
    packed: Vec<u8>,
    bases: u64,
    shortest: u64,
}

impl PackedWriter {
    /// An empty entry.
    pub fn new() -> Self {
        Self::default()
    }

    /// Adds the next contig; `name` must be one word.
    pub fn add_contig(&mut self, name: &[u8], sequence: &[u8]) -> Result<(), IndexError> {
        if !valid_name(name) {
            return Err(IndexError::Input(format!(
                "contig name {:?} is empty or holds white space",
                String::from_utf8_lossy(name)
            )));
        }
        let length = sequence.len() as u64;
        self.shortest = if self.starts.is_empty() {
            length
        } else {
            self.shortest.min(length)
        };
        self.starts.push(self.bases);
        self.names.extend_from_slice(name);
        self.names.push(b'\n');
        self.packed.reserve(sequence.len().div_ceil(4));
        let fill = (4 - (self.bases & 3) as usize) & 3;
        let (head, rest) = sequence.split_at(fill.min(sequence.len()));
        for &byte in head {
            self.push_base(byte);
        }
        // From a byte boundary on, pack 32 clean bases at once via AVX2 when available, falling
        // back to scalar quads/bases for any chunk containing non-ACGT bytes or the final tail.
        let mut pos = 0usize;
        #[cfg(target_arch = "x86_64")]
        if rest.len() >= 32 && has_avx2() {
            while pos + 32 <= rest.len() {
                // SAFETY: `has_avx2()` was verified above and `self.bases & 3 == 0` holds.
                let consumed = unsafe { pack_clean_avx2(&rest[pos..], &mut self.packed) };
                pos += consumed;
                self.bases += consumed as u64;
                if pos + 32 <= rest.len() {
                    self.push_aligned_scalar(&rest[pos..pos + 32]);
                    pos += 32;
                }
            }
        }
        self.push_aligned_scalar(&rest[pos..]);
        Ok(())
    }

    /// Packs `slice` starting from a 4-base byte boundary (`self.bases & 3 == 0`) using scalar
    /// four-base chunks and falling back to `push_base` on any non-ACGT byte or tail.
    fn push_aligned_scalar(&mut self, slice: &[u8]) {
        let (quads, remainder) = slice.as_chunks::<4>();
        for quad in quads {
            match quad.map(base_code) {
                [Some(one), Some(two), Some(three), Some(four)] => {
                    self.packed
                        .push(one | (two << 2) | (three << 4) | (four << 6));
                    self.bases += 4;
                }
                _ => quad.iter().for_each(|&byte| self.push_base(byte)),
            }
        }
        for &byte in remainder {
            self.push_base(byte);
        }
    }

    /// Adds one base: its code in the last byte, or a run for a byte other than A, C, G or T.
    fn push_base(&mut self, byte: u8) {
        let slot = self.bases & 3;
        if slot == 0 {
            self.packed.push(0);
        }
        match base_code(byte) {
            None => self.push_run(byte.to_ascii_uppercase()),
            Some(code) => {
                if let Some(last) = self.packed.last_mut() {
                    *last |= code << (2 * slot);
                }
            }
        }
        self.bases += 1;
    }

    /// Bases added so far.
    pub fn bases(&self) -> u64 {
        self.bases
    }

    /// Contigs added so far.
    pub fn contig_count(&self) -> u64 {
        self.starts.len() as u64
    }

    /// Bases of the shortest contig added so far (0 when no contig has been added).
    pub fn shortest_contig(&self) -> u64 {
        self.shortest
    }

    /// The contig table of the contigs added so far.
    pub(crate) fn contig_table(&self) -> ContigTable {
        let ends = self.starts.iter().skip(1).chain([&self.bases]);
        let lengths = self.starts.iter().zip(ends).map(|(start, end)| end - start);
        ContigTable::new(lengths, self.runs.clone())
    }

    /// The file in parts, so a caller can write them without copying the bases.
    pub fn finish(self) -> Result<PackedFile, IndexError> {
        self.finish_with(true)
    }

    /// The file in parts with raw 4 KiB 2-bit frames, skipping Markov-rANS compression.
    pub(crate) fn finish_raw(self) -> Result<PackedFile, IndexError> {
        self.finish_with(false)
    }

    fn finish_with(mut self, compress: bool) -> Result<PackedFile, IndexError> {
        let mut index = Vec::new();
        let mut names = Vec::new();
        let lines: Vec<&[u8]> = self.names.split_inclusive(|b| *b == b'\n').collect();
        let block_contigs = name_block(lines.len() as u64) as usize;
        // Name blocks are compressed on their own, so a large entry compresses them in parallel.
        let blocks = (lines.par_chunks(block_contigs))
            .map(|block| zstd_compress(&block.concat(), NAME_LEVEL))
            .collect::<Result<Vec<_>, IndexError>>()?;
        for block in blocks {
            let start = names.len();
            names.extend(block);
            let crc = crc32fast::hash(&names[start..]);
            names.extend_from_slice(&crc.to_le_bytes());
            index.extend_from_slice(&(names.len() as u64).to_le_bytes());
        }
        let table_at = table_start(self.starts.len() as u64) as usize;
        let mut header = vec![0u8; table_at];
        let runs_offset = self.contig_table().encode(&mut header);
        let table_bytes = (header.len() - table_at) as u64;
        header[HEADER_BYTES as usize..table_at].copy_from_slice(&index);
        header[..16].copy_from_slice(&MAGIC);
        header[16..20].copy_from_slice(&VERSION.to_le_bytes());
        header[20..24].copy_from_slice(&(table_at as u32).to_le_bytes());
        let fields = [self.starts.len() as u64, self.bases, names.len() as u64];
        for (at, value) in fields.into_iter().enumerate() {
            header[24 + 8 * at..32 + 8 * at].copy_from_slice(&value.to_le_bytes());
        }
        header[56..64].copy_from_slice(&table_bytes.to_le_bytes());
        header[64..72].copy_from_slice(&runs_offset.to_le_bytes());
        let compressed = if compress {
            self.build_compressed()?
        } else {
            None
        };
        let inline_len = if names.len() as u64 <= INLINE_NAMES_MAX {
            let len = names.len() as u32;
            header.append(&mut names);
            len
        } else {
            0
        };
        if let Some(comp_bytes) = compressed {
            header[52..56].copy_from_slice(&(inline_len | COMP_FLAG).to_le_bytes());
            header.extend_from_slice(&(comp_bytes.len() as u64).to_le_bytes());
            let header_crc = meta_crc(&header);
            header[48..52].copy_from_slice(&header_crc.to_le_bytes());
            return Ok(PackedFile {
                meta: header,
                table_bytes,
                packed: comp_bytes,
                block_crcs: Vec::new(),
                names,
            });
        }
        header[52..56].copy_from_slice(&inline_len.to_le_bytes());
        let header_crc = meta_crc(&header);
        header[48..52].copy_from_slice(&header_crc.to_le_bytes());
        self.packed
            .resize(self.packed.len().next_multiple_of(BLOCK_DATA as usize), 0);
        let block_crcs = (self.packed.chunks(BLOCK_DATA as usize))
            .map(|block| crc32fast::hash(block).to_le_bytes())
            .collect();
        Ok(PackedFile {
            meta: header,
            table_bytes,
            packed: self.packed,
            block_crcs,
            names,
        })
    }

    /// Base frames of the contigs added, either Markov-rANS compressed superblocks or raw 4 KiB
    /// CRC-checked frames; returns `(bytes, compressed)`.
    pub(crate) fn into_frames(mut self) -> Result<(Vec<u8>, bool), IndexError> {
        if let Some(comp_bytes) = self.build_compressed()? {
            return Ok((comp_bytes, true));
        }
        let data = BLOCK_DATA as usize;
        self.packed
            .resize(self.packed.len().next_multiple_of(data), 0);
        let mut frames = Vec::with_capacity(self.packed.len() / data * BLOCK_BYTES as usize);
        for block in self.packed.chunks(data) {
            frames.extend_from_slice(block);
            frames.extend_from_slice(&crc32fast::hash(block).to_le_bytes());
        }
        Ok((frames, false))
    }

    /// Tries Markov-rANS superblock compression on `self.packed`; returns `None` when the entry
    /// is too short or saves less than `1/16` against raw 4 KiB frames.
    fn build_compressed(&self) -> Result<Option<Vec<u8>>, IndexError> {
        compress_packed(&self.packed, self.bases)
    }

    /// Adds one byte other than A, C, G or T, extending the last run when it continues it.
    fn push_run(&mut self, byte: u8) {
        if let Some(run) = self.runs.last_mut()
            && run.byte == byte
            && run.start + u64::from(run.length) == self.bases
            && run.length < u32::MAX
        {
            run.length += 1;
            return;
        }
        self.runs.push(Run {
            start: self.bases,
            length: 1,
            byte,
        });
    }
}

/// A packed sequence file in parts, written in the order of [`PackedFile::parts`].
pub struct PackedFile {
    pub(super) meta: Vec<u8>,
    table_bytes: u64,
    packed: Vec<u8>,
    block_crcs: Vec<[u8; 4]>,
    /// Only name blocks too large to store inline.
    names: Vec<u8>,
}

impl PackedFile {
    /// Bytes of the encoded contig table stored after the name-block ends.
    pub(crate) fn table_bytes(&self) -> u64 {
        self.table_bytes
    }

    /// The bytes of the file as consecutive slices.
    pub fn parts(&self) -> Vec<&[u8]> {
        if self.block_crcs.is_empty() {
            return vec![&self.meta[..], &self.packed[..], &self.names[..]];
        }
        let blocks = self
            .packed
            .chunks(BLOCK_DATA as usize)
            .zip(&self.block_crcs);
        let mut parts = vec![&self.meta[..]];
        parts.extend(blocks.flat_map(|(block, crc)| [block, &crc[..]]));
        parts.push(&self.names);
        parts
    }
}

/// Bases of the shortest standalone sequence that may pay for a model of its own.
pub(crate) const MIN_COMPRESSED: u64 = 16_384;

/// The model order of a standalone sequence of `bases` bases, and the bytes that its superblocks
/// take beyond their coded bases: the model, and the states, tag, CRC and length of each
/// sub-chunk. `None` for one too short to pay for a model.
fn superblock_shape(bases: u64) -> Option<(u8, usize)> {
    let (order, model) = match bases {
        ..MIN_COMPRESSED => return None,
        MIN_COMPRESSED..262_144 => (4, 450),
        _ => (5, 1_400),
    };
    Some((order, model + 16 + 40 * bases.div_ceil(SUB_BASES) as usize))
}

/// The superblocks of `bases` contiguous 2-bit bases, or `None` when a sample or the encoded
/// bytes save less than `1/16` against raw frames.
pub(crate) fn compress_packed(packed: &[u8], bases: u64) -> Result<Option<Vec<u8>>, IndexError> {
    let Some((order, overhead)) = superblock_shape(bases) else {
        return Ok(None);
    };
    match MarkovModel::train_packed(packed, bases as usize, order, overhead) {
        Some((model, _)) => encode_superblocks(packed, bases, &model),
        None => Ok(None),
    }
}

/// Encodes `bases` packed 2-bit bases into 8,192-base Markov-rANS sub-chunks sharing `model`,
/// returning `None` if total size fails the `1/16` saving gate against raw 4 KiB frames.
pub(crate) fn encode_superblocks(
    packed: &[u8],
    bases: u64,
    model: &MarkovModel,
) -> Result<Option<Vec<u8>>, IndexError> {
    let blocks = bases.div_ceil(SUB_BASES) as usize;
    let encoded: Vec<Vec<u8>> = (0..blocks)
        .into_par_iter()
        .map_init(
            || Vec::with_capacity(SUB_BASES as usize),
            |codes, sb| {
                let first = sb as u64 * SUB_BASES;
                let sb_bases = (bases - first).min(SUB_BASES) as usize;
                let byte_start = sb * SUB_PACKED;
                let byte_end = (byte_start + sb_bases.div_ceil(4)).min(packed.len());
                let raw_slice = &packed[byte_start..byte_end];
                unpack_codes_into(raw_slice, sb_bases, codes);
                let mut out = Vec::new();
                encode_tile_inner(
                    codes,
                    sb_bases.is_multiple_of(4).then_some(raw_slice),
                    Some((0, model)),
                    BLOCK_SAVING,
                    false,
                    &mut out,
                )?;
                Ok(out)
            },
        )
        .collect::<Result<Vec<_>, IndexError>>()?;
    let model_zstd = zstd_compress(&model.to_bytes(), BLOCK_LEVEL)?;
    let hdr_len = 12 + model_zstd.len() + 4 * blocks + 4;
    let body_len: usize = encoded.iter().map(Vec::len).sum();
    let total = hdr_len + body_len;
    let raw_len = frame_bytes(bases) as usize;
    if total + raw_len / BLOCK_SAVING >= raw_len {
        return Ok(None);
    }
    let mut out = Vec::with_capacity(total);
    out.extend_from_slice(&(hdr_len as u32).to_le_bytes());
    out.extend_from_slice(&(blocks as u32).to_le_bytes());
    out.extend_from_slice(&(model_zstd.len() as u32).to_le_bytes());
    out.extend_from_slice(&model_zstd);
    for block in &encoded {
        out.extend_from_slice(&(block.len() as u32).to_le_bytes());
    }
    let crc = crc32fast::hash(&out);
    out.extend_from_slice(&crc.to_le_bytes());
    for block in encoded {
        out.extend_from_slice(&block);
    }
    Ok(Some(out))
}

/// Fast-samples up to 1 Mbp from raw 4 KiB frames at `frames_at`, trains a `MarkovModel` and
/// estimates the bytes of all superblocks with it; returns `None` without reading the full file
/// when the entry cannot pass the `1/16` gate.
pub(crate) fn train_raw_frames(
    source: &dyn ReadAt,
    frames_at: u64,
    bases: u64,
) -> Result<Option<(MarkovModel, u64)>, IndexError> {
    let Some((order, overhead)) = superblock_shape(bases) else {
        return Ok(None);
    };
    if bases <= TRAIN_SAMPLE as u64 {
        let packed = unpack_raw_frames(source, frames_at, bases)?;
        return Ok(MarkovModel::train_packed(
            &packed,
            bases as usize,
            order,
            overhead,
        ));
    }
    let raw_blocks = bases.div_ceil(4 * BLOCK_DATA) as usize;
    let sample_blocks = 64usize;
    let max_idx = raw_blocks - 2;
    let mut bufs: Vec<Vec<u8>> = (0..sample_blocks)
        .map(|_| vec![0u8; BLOCK_BYTES as usize])
        .collect();
    {
        let mut reads: Vec<(u64, &mut [u8])> = bufs
            .iter_mut()
            .enumerate()
            .map(|(w, buf)| {
                let idx = (w * max_idx) / (sample_blocks - 1);
                (frames_at + idx as u64 * BLOCK_BYTES, buf.as_mut_slice())
            })
            .collect();
        source.read_ranges_at(&mut reads)?;
    }
    let mask = (1usize << (2 * usize::from(order))) - 1;
    let mut counts = vec![[0u32; 4]; mask + 1];
    let block_bases = (4 * BLOCK_DATA) as usize;
    for block in &bufs {
        verify_blocks(block)?;
        count_packed(
            &block[..BLOCK_DATA as usize],
            block_bases,
            mask,
            &mut counts,
        );
    }
    let sampled = (sample_blocks * block_bases) as u64;
    let trained = MarkovModel::from_counts(&counts, sampled, bases, order, overhead, BLOCK_SAVING);
    Ok(trained.map(|(model, bytes)| (model, bytes.ceil() as u64)))
}

/// Reads and CRC-checks raw 4 KiB frames at `frames_at` into contiguous 2-bit packed bytes.
pub(crate) fn unpack_raw_frames(
    source: &dyn ReadAt,
    frames_at: u64,
    bases: u64,
) -> Result<Vec<u8>, IndexError> {
    let raw_len = frame_bytes(bases) as usize;
    let mut raw = vec![0u8; raw_len];
    source.read_exact_at(frames_at, &mut raw)?;
    verify_blocks(&raw)?;
    let need = bases.div_ceil(4) as usize;
    let mut packed = Vec::with_capacity(need);
    for block in raw.chunks(BLOCK_BYTES as usize) {
        let take = (BLOCK_DATA as usize).min(need - packed.len());
        packed.extend_from_slice(&block[..take]);
    }
    Ok(packed)
}

/// Unpacks `bases` 2-bit codes from LSB-first `packed` bytes into `out`.
fn unpack_codes_into(packed: &[u8], bases: usize, out: &mut Vec<u8>) {
    out.clear();
    let full = bases / 4;
    for &byte in &packed[..full] {
        out.push(byte & 3);
        out.push((byte >> 2) & 3);
        out.push((byte >> 4) & 3);
        out.push((byte >> 6) & 3);
    }
    if !bases.is_multiple_of(4) {
        let last = packed[full];
        for pos in 0..(bases % 4) {
            out.push((last >> (2 * pos)) & 3);
        }
    }
}

/// Updates `meta`'s compressed-frame flag, trailing `base_bytes` (when compressed), and CRC-32.
pub(crate) fn patch_meta_frames(
    meta: &[u8],
    compressed: bool,
    base_bytes: u64,
) -> Result<Vec<u8>, IndexError> {
    if meta.len() < HEADER_BYTES as usize {
        return Err(IndexError::format("packed sequence layout"));
    }
    let raw_inline = u32_at(meta, 52).unwrap_or(0);
    let was_comp = (raw_inline & COMP_FLAG) != 0;
    let inline_len = raw_inline & !COMP_FLAG;
    let base_len = if was_comp {
        meta.len()
            .checked_sub(8)
            .ok_or_else(|| IndexError::format("packed sequence layout"))?
    } else {
        meta.len()
    };
    let mut out = meta[..base_len].to_vec();
    if compressed {
        out[52..56].copy_from_slice(&(inline_len | COMP_FLAG).to_le_bytes());
        out.extend_from_slice(&base_bytes.to_le_bytes());
    } else {
        out[52..56].copy_from_slice(&inline_len.to_le_bytes());
    }
    let crc = meta_crc(&out);
    out[48..52].copy_from_slice(&crc.to_le_bytes());
    Ok(out)
}

thread_local! {
    static ZSTD_ENC: RefCell<Option<(i32, zstd::bulk::Compressor<'static>)>> =
        const { RefCell::new(None) };
    static ZSTD_DEC: RefCell<Option<zstd::bulk::Decompressor<'static>>> =
        const { RefCell::new(None) };
}

/// Compresses `bytes` at `level` reusing a thread-local zstd context.
pub(crate) fn zstd_compress(bytes: &[u8], level: i32) -> Result<Vec<u8>, IndexError> {
    ZSTD_ENC.with_borrow_mut(|slot| {
        let enc = match slot {
            Some((cached, enc)) if *cached == level => enc,
            _ => &mut slot.insert((level, zstd::bulk::Compressor::new(level)?)).1,
        };
        Ok(enc.compress(bytes)?)
    })
}

/// Decompresses a zstd frame of at most `limit` bytes reusing a thread-local zstd context.
pub(crate) fn zstd_decompress(bytes: &[u8], limit: usize) -> Result<Vec<u8>, IndexError> {
    ZSTD_DEC.with_borrow_mut(|slot| {
        let dec = match slot {
            Some(dec) => dec,
            None => slot.insert(zstd::bulk::Decompressor::new()?),
        };
        let size = zstd::bulk::Decompressor::upper_bound(bytes).map_or(limit, |s| s.min(limit));
        dec.decompress(bytes, size)
            .map_err(|_| IndexError::format("stored block"))
    })
}

/// Tag of a stored block that holds its bytes as they are.
pub(crate) const BLOCK_RAW: u8 = 0;
/// Tag of a stored block that holds its bytes compressed with zstd.
const BLOCK_ZSTD: u8 = 1;
/// The zstd level of stored blocks, as for name blocks.
const BLOCK_LEVEL: i32 = 1;
/// The zstd level of directories, edit slices and names of whole-entry clusters, and of slot
/// packs, whose slices hold few shared sites: the densest levels save little more for far longer.
pub(super) const ENTRY_LEVEL: i32 = 12;
pub(super) const SLOT_LEVEL: i32 = 3;
/// Zstd must save at least 1/16 of a block, as random bases do not compress and decoding costs.
const BLOCK_SAVING: usize = 16;
/// Delta tiles must save at least 1/20 (5.0%) so balanced-GC tiles stay zero-decode raw 2-bit.
pub(crate) const DELTA_SAVING: usize = 20;
/// Maximum bases scanned when training a Markov model; longer inputs sample 8 KiB windows.
const TRAIN_SAMPLE: usize = 1 << 20;
const TRAIN_WINDOW: usize = 8_192;
const TRAIN_WINDOWS: usize = TRAIN_SAMPLE / TRAIN_WINDOW;

/// Tag of a stored tile that holds the zstd frame of one code per base. It sees repeats at every
/// offset, where packed bytes show one in four, but costs more on unique bases.
const BLOCK_CODES: u8 = 2;
/// Tag of a stored tile with an inline Markov model followed by 8-way interleaved rANS bytes.
const BLOCK_MARKOV: u8 = 3;
/// Tag base for a stored tile using shared model `0..MAX_MODELS` from the enclosing bank.
const BLOCK_MODEL: u8 = 4;
const MAX_MODELS: usize = 4;

/// Lower normalization bound for 16-bit renormalized 32-bit rANS states.
const RANS_L: u32 = 1 << 16;
/// Interleaved rANS lanes decoded in parallel across one 256-bit AVX2 vector.
const RANS_LANES: usize = 8;
/// Initial state header bytes for 8-way interleaved rANS (`8 * 4`).
const RANS_HEAD: usize = RANS_LANES * 4;

/// Exact 64-bit `(recip, shift)` for branch-free rANS encoding (`d` in `1..=255`):
/// for every `x < d << 24`, `((x as u64 * recip) >> shift) == x / d` without overflow.
const RANS_RECIP: [(u64, u32); 256] = {
    let mut table = [(0u64, 0u32); 256];
    let mut d = 1usize;
    while d < 256 {
        let shift = 33 + (7 - (d as u8).leading_zeros());
        table[d] = ((1u64 << shift).div_ceil(d as u64), shift);
        d += 1;
    }
    table
};

thread_local! {
    static RANS_WORDS: RefCell<Vec<u16>> = const { RefCell::new(Vec::new()) };
}

/// 256-bit `vpshufb` masks placing incoming `u16` renorm words from a broadcast 16-byte window
/// into the low halves of lanes set in the 8-bit refill mask `m`.
#[cfg(target_arch = "x86_64")]
const W_SHUF256: [[u8; 32]; 256] = {
    let mut tbl = [[0x80u8; 32]; 256];
    let mut m = 0usize;
    while m < 256 {
        let mut src = 0u8;
        let mut lane = 0usize;
        while lane < 8 {
            if (m & (1 << lane)) != 0 {
                tbl[m][lane * 4] = src;
                tbl[m][lane * 4 + 1] = src + 1;
                src += 2;
            }
            lane += 1;
        }
        m += 1;
    }
    tbl
};

/// Accumulates order-k transitions from `bases` 2-bit packed bases into `counts`.
fn count_packed(packed: &[u8], bases: usize, mask: usize, counts: &mut [[u32; 4]]) {
    let full = bases / 4;
    let (words, rest) = packed[..full].as_chunks::<4>();
    let flat = counts.as_flattened_mut();
    let (seen, rest) = match flat.len() {
        0x100 => (count_words::<0x100>(words, flat), rest),
        0x400 => (count_words::<0x400>(words, flat), rest),
        0x1000 => (count_words::<0x1000>(words, flat), rest),
        _ => (0, &packed[..full]),
    };
    let mut ctx = seen as usize & mask;
    for &byte in rest {
        for shift in [0u8, 2, 4, 6] {
            let sym = usize::from((byte >> shift) & 3);
            counts[ctx][sym] += 1;
            ctx = ((ctx << 2) | sym) & mask;
        }
    }
    if !bases.is_multiple_of(4) {
        let last = packed[full];
        for pos in 0..(bases % 4) {
            let sym = usize::from((last >> (2 * pos)) & 3);
            counts[ctx][sym] += 1;
            ctx = ((ctx << 2) | sym) & mask;
        }
    }
}

/// Counts each base of `words` after those before it as one window of `N` in `counts`, which holds
/// a context and its base; the known size spares each count a check. Gives the last bases seen.
fn count_words<const N: usize>(words: &[[u8; 4]], counts: &mut [u32]) -> u64 {
    let mut seen = 0u64;
    let Ok(counts) = <&mut [u32; N]>::try_from(counts) else {
        return seen;
    };
    for word in words {
        // The bases in reading order, the last one lowest.
        let bits = u32::from_le_bytes(*word).reverse_bits();
        let turned = (bits >> 1 & 0x5555_5555) | (bits & 0x5555_5555) << 1;
        seen = seen << 32 | u64::from(turned);
        for at in 0..16 {
            counts[(seen >> (2 * at)) as usize & (N - 1)] += 1;
        }
    }
    seen
}

/// GC content of 1-byte DNA `codes` (`0..4`) in permille (`0..=1000`).
fn tile_gc(codes: &[u8]) -> u16 {
    if codes.is_empty() {
        return 500;
    }
    // Sums of bytes, each over few enough codes to fit one, take many codes per vector.
    let strong = |codes: &[u8]| codes.iter().map(|&c| (c ^ (c >> 1)) & 1).sum::<u8>();
    let gc: usize = codes.chunks(255).map(|c| usize::from(strong(c))).sum();
    ((gc * 1_000) / codes.len()) as u16
}

/// Precomputed rANS encode parameters for one `(context, symbol)` pair (16 bytes, L1-resident).
#[derive(Clone, Copy, Debug)]
struct EncSym {
    recip: u64,
    start: u16,
    freq: u16,
    shift: u32,
}

/// Order-3, 4, or 5 Markov probability table (`M = 256`) for 8-way interleaved DNA rANS coding.
#[derive(Debug)]
pub(crate) struct MarkovModel {
    order: u8,
    mask: usize,
    /// Cumulative thresholds `[t1, t2, t3, 0]` per context with `1 <= t1 < t2 < t3 <= 255`.
    lut: Vec<[u8; 4]>,
    /// Lazily built encode LUT (`4 * lut.len()` entries), allocated only when encoding.
    enc: OnceLock<Box<[EncSym]>>,
}

impl Clone for MarkovModel {
    fn clone(&self) -> Self {
        Self {
            order: self.order,
            mask: self.mask,
            lut: self.lut.clone(),
            enc: OnceLock::new(),
        }
    }
}

impl PartialEq for MarkovModel {
    fn eq(&self, other: &Self) -> bool {
        self.order == other.order && self.mask == other.mask && self.lut == other.lut
    }
}

impl Eq for MarkovModel {}

impl MarkovModel {
    /// Trains an order `order` (`3..=5`) model from 1-byte DNA code slices (`0..4`). Samples
    /// evenly spaced 8 KiB windows when total bases exceed 1 Mbp.
    #[cfg(test)]
    pub(crate) fn train_codes<'a>(
        chunks: impl IntoIterator<Item = &'a [u8]>,
        order: u8,
        overhead: usize,
    ) -> Option<Self> {
        let chunks: Vec<&'a [u8]> = chunks.into_iter().collect();
        let total: u64 = chunks.iter().map(|c| c.len() as u64).sum();
        Self::train_codes_with(&chunks, order, overhead, BLOCK_SAVING, total, TRAIN_SAMPLE)
            .map(|(model, _)| model)
    }

    fn train_codes_with(
        chunks: &[&[u8]],
        order: u8,
        overhead: usize,
        saving: usize,
        real_bases: u64,
        sample_cap: usize,
    ) -> Option<(Self, f64)> {
        debug_assert!((3..=5).contains(&order));
        let mask = (1usize << (2 * usize::from(order))) - 1;
        let mut counts = vec![[0u32; 4]; mask + 1];
        let chunk_total: u64 = chunks.iter().map(|c| c.len() as u64).sum();
        let sampled = if chunk_total <= sample_cap as u64 {
            for chunk in chunks {
                let mut ctx = 0usize;
                for &code in *chunk {
                    let sym = usize::from(code & 3);
                    counts[ctx][sym] += 1;
                    ctx = ((ctx << 2) | sym) & mask;
                }
            }
            chunk_total
        } else {
            let windows = (sample_cap / TRAIN_WINDOW).max(1);
            let mut ends = Vec::with_capacity(chunks.len());
            let mut acc = 0u64;
            for chunk in chunks {
                acc += chunk.len() as u64;
                ends.push(acc);
            }
            let max_start = chunk_total - TRAIN_WINDOW as u64;
            for w in 0..windows {
                let mut pos = if windows == 1 {
                    0
                } else {
                    w as u64 * max_start / (windows as u64 - 1)
                };
                let mut left = TRAIN_WINDOW;
                let mut ctx = 0usize;
                let mut ci = ends.partition_point(|&end| end <= pos);
                while left > 0 && ci < chunks.len() {
                    let start = if ci == 0 { 0 } else { ends[ci - 1] };
                    let off = (pos - start) as usize;
                    let take = left.min(chunks[ci].len() - off);
                    for &code in &chunks[ci][off..off + take] {
                        let sym = usize::from(code & 3);
                        counts[ctx][sym] += 1;
                        ctx = ((ctx << 2) | sym) & mask;
                    }
                    pos += take as u64;
                    left -= take;
                    ci += 1;
                }
            }
            (windows * TRAIN_WINDOW) as u64
        };
        Self::from_counts(&counts, sampled, real_bases, order, overhead, saving)
    }

    /// Trains an order `order` (`3..=5`) model directly from 2-bit packed bytes of `bases` bases,
    /// sampling evenly spaced 8 KiB windows totaling 1 Mbp for longer inputs, and estimates the
    /// bytes of all of them.
    pub(crate) fn train_packed(
        packed: &[u8],
        bases: usize,
        order: u8,
        overhead: usize,
    ) -> Option<(Self, u64)> {
        debug_assert!((3..=5).contains(&order));
        let mask = (1usize << (2 * usize::from(order))) - 1;
        let mut counts = vec![[0u32; 4]; mask + 1];
        let sampled = if bases <= TRAIN_SAMPLE {
            count_packed(packed, bases, mask, &mut counts);
            bases as u64
        } else {
            let max_start = bases - TRAIN_WINDOW;
            let win_bytes = TRAIN_WINDOW / 4;
            for w in 0..TRAIN_WINDOWS {
                let start = (w * max_start / (TRAIN_WINDOWS - 1)) & !3;
                let at = start / 4;
                count_packed(&packed[at..at + win_bytes], TRAIN_WINDOW, mask, &mut counts);
            }
            (TRAIN_WINDOWS * TRAIN_WINDOW) as u64
        };
        Self::from_counts(
            &counts,
            sampled,
            bases as u64,
            order,
            overhead,
            BLOCK_SAVING,
        )
        .map(|(model, bytes)| (model, bytes.ceil() as u64))
    }

    /// Smooths empirical context counts with hierarchical backoff, quantizes to `M = 256`, and
    /// checks the `1/saving` gate scaled from `sampled` to `real_bases` for `overhead`.
    fn from_counts(
        counts: &[[u32; 4]],
        sampled: u64,
        real_bases: u64,
        order: u8,
        overhead: usize,
        saving: usize,
    ) -> Option<(Self, f64)> {
        if sampled < 256 || real_bases < 256 {
            return None;
        }
        let n = counts.len();
        let suf_bits = 2 * (usize::from(order) - 1);
        let suf_n = 1usize << suf_bits;
        let suf_mask = suf_n - 1;
        let mut base_cnt = [0u64; 4];
        let mut suf_cnt = vec![[0u64; 4]; suf_n];
        for (c, cnt) in counts.iter().enumerate() {
            let suf = c & suf_mask;
            for s in 0..4 {
                let v = u64::from(cnt[s]);
                base_cnt[s] += v;
                suf_cnt[suf][s] += v;
            }
        }
        let inv_tot = 1.0 / (sampled as f64);
        let p0 = base_cnt.map(|v| v as f64 * inv_tot);
        let mut p_suf = vec![[0.0f64; 4]; suf_n];
        for suf in 0..suf_n {
            let tot = suf_cnt[suf].iter().sum::<u64>() as f64;
            let denom = tot + 8.0;
            for s in 0..4 {
                p_suf[suf][s] = (suf_cnt[suf][s] as f64 + 8.0 * p0[s]) / denom;
            }
        }
        let mut lut = vec![[0u8; 4]; n];
        let mut est_bits = 0.0f64;
        for (c, cnt) in counts.iter().enumerate() {
            let suf = c & suf_mask;
            let tot = cnt.iter().sum::<u32>() as f64;
            let denom = tot + 4.0;
            let mut exact = [0.0f64; 4];
            let mut freqs = [1u16; 4];
            let mut sum = 4u16;
            for s in 0..4 {
                let p = (f64::from(cnt[s]) + 4.0 * p_suf[suf][s]) / denom;
                let scaled = p * 252.0;
                let add = scaled as u16;
                freqs[s] += add;
                sum += add;
                exact[s] = scaled - f64::from(add);
            }
            let rem = 256u16.saturating_sub(sum);
            for _ in 0..rem {
                let mut best = 0usize;
                for s in 1..4 {
                    if exact[s] > exact[best] {
                        best = s;
                    }
                }
                freqs[best] += 1;
                exact[best] = -1.0;
            }
            let t1 = freqs[0] as u8;
            let t2 = (freqs[0] + freqs[1]) as u8;
            let t3 = (freqs[0] + freqs[1] + freqs[2]) as u8;
            lut[c] = [t1, t2, t3, 0];
            for s in 0..4 {
                if cnt[s] > 0 {
                    est_bits += f64::from(cnt[s]) * (8.0 - f64::from(freqs[s]).log2());
                }
            }
        }
        let scale = real_bases as f64 / sampled as f64;
        let raw_bytes = real_bases.div_ceil(4) as f64;
        let est_bytes = (est_bits / 8.0) * scale + overhead as f64 + 24.0;
        if est_bytes + raw_bytes / (saving as f64) >= raw_bytes {
            return None;
        }
        Some((
            Self {
                order,
                mask: n - 1,
                lut,
                enc: OnceLock::new(),
            },
            est_bytes,
        ))
    }

    /// Heap bytes held by this model's lookup table.
    pub(crate) fn memory_bytes(&self) -> usize {
        self.lut.capacity() * size_of::<[u8; 4]>()
    }

    /// Serializes the model as `order` followed by three suffix-major frequency planes.
    pub(crate) fn to_bytes(&self) -> Vec<u8> {
        let n = self.lut.len();
        let suf_bits = 2 * (usize::from(self.order) - 1);
        let suf_n = 1usize << suf_bits;
        let mut out = Vec::with_capacity(1 + 3 * n);
        out.push(self.order);
        for plane in 0..3 {
            for suf in 0..suf_n {
                for old in 0..4 {
                    let [t1, t2, t3, _] = self.lut[(old << suf_bits) | suf];
                    out.push(match plane {
                        0 => t1,
                        1 => t2 - t1,
                        _ => t3 - t2,
                    });
                }
            }
        }
        out
    }

    /// Parses and validates a serialized model from the start of `bytes`, returning bytes used.
    pub(crate) fn from_bytes(bytes: &[u8]) -> Result<(Self, usize), IndexError> {
        let wrong = || IndexError::format("stored block");
        let order = *bytes.first().ok_or_else(wrong)?;
        if !(3..=5).contains(&order) {
            return Err(wrong());
        }
        let n = 1usize << (2 * usize::from(order));
        let used = 1 + 3 * n;
        if bytes.len() < used {
            return Err(wrong());
        }
        let suf_bits = 2 * (usize::from(order) - 1);
        let suf_n = 1usize << suf_bits;
        let p0 = &bytes[1..1 + n];
        let p1 = &bytes[1 + n..1 + 2 * n];
        let p2 = &bytes[1 + 2 * n..used];
        let mut lut = vec![[0u8; 4]; n];
        let mut idx = 0usize;
        for suf in 0..suf_n {
            for old in 0..4 {
                let (f0, f1, f2) = (p0[idx], p1[idx], p2[idx]);
                idx += 1;
                if f0 == 0 || f1 == 0 || f2 == 0 {
                    return Err(wrong());
                }
                let s12 = u16::from(f0) + u16::from(f1);
                let s123 = s12 + u16::from(f2);
                if s123 > 255 {
                    return Err(wrong());
                }
                lut[(old << suf_bits) | suf] = [f0, s12 as u8, s123 as u8, 0];
            }
        }
        Ok((
            Self {
                order,
                mask: n - 1,
                lut,
                enc: OnceLock::new(),
            },
            used,
        ))
    }

    /// Lazily builds the flat `(ctx << 2) | sym` rANS encode table for single-lookup coding.
    fn enc_table(&self) -> &[EncSym] {
        self.enc.get_or_init(|| {
            let mut out = Vec::with_capacity(self.lut.len() * 4);
            for &[t1, t2, t3, _] in &self.lut {
                let bounds = [0u16, u16::from(t1), u16::from(t2), u16::from(t3), 256u16];
                for sym in 0..4 {
                    let start = bounds[sym];
                    let freq = bounds[sym + 1] - start;
                    let (recip, shift) = RANS_RECIP[usize::from(freq)];
                    out.push(EncSym {
                        recip,
                        start,
                        freq,
                        shift,
                    });
                }
            }
            out.into_boxed_slice()
        })
    }

    /// Encodes 1-byte DNA `codes` (`0..4`) into 8-way interleaved rANS bytes appended to `out`.
    #[cfg(test)]
    pub(crate) fn encode_codes(&self, codes: &[u8], out: &mut Vec<u8>) {
        let _ = self.encode_bounded(codes, usize::MAX, out);
    }

    /// Samples four 256-base windows to skip full rANS encoding on tiles clearly above `limit`.
    fn likely_fits(&self, codes: &[u8], limit: usize) -> bool {
        let len = codes.len();
        if len < 4_096 || limit == usize::MAX {
            return true;
        }
        let ord = usize::from(self.order);
        let enc = self.enc_table();
        let bits_lut = neg_log2_q8();
        let span = 256usize;
        let stride = (len - span - ord) / 4;
        let mut sum_q8 = 0u64;
        for w in 0..4 {
            let start = w * stride;
            let mut ctx = 0usize;
            for &b in &codes[start..start + ord] {
                ctx = (ctx << 2) | usize::from(b & 3);
            }
            ctx &= self.mask;
            for &b in &codes[start + ord..start + ord + span] {
                let sym = usize::from(b & 3);
                let freq = usize::from(enc[(ctx << 2) | sym].freq);
                sum_q8 += u64::from(bits_lut[freq]);
                ctx = ((ctx << 2) | sym) & self.mask;
            }
        }
        // `sum_q8` is bits*256 across 1,024 bases; allow +4% headroom for uneven tile entropy.
        let est_bytes = ((sum_q8 * len as u64) >> 21) as usize + RANS_HEAD;
        est_bytes <= limit + limit / 25
    }

    /// Encodes `codes` into 8-way interleaved rANS bytes appended to `out`, aborting early and
    /// returning `false` if the output would reach `limit` bytes.
    pub(crate) fn encode_bounded(&self, codes: &[u8], limit: usize, out: &mut Vec<u8>) -> bool {
        let len = codes.len();
        let lane_bytes = len / (RANS_LANES * 4);
        let q_bases = lane_bytes * 4;
        let main_bases = q_bases * RANS_LANES;
        let tail_bytes = (len - main_bases).div_ceil(4);
        if RANS_HEAD.saturating_add(tail_bytes) >= limit {
            return false;
        }
        let word_limit = if limit == usize::MAX {
            usize::MAX
        } else {
            (limit - RANS_HEAD - tail_bytes).div_ceil(2)
        };
        let mut state = [RANS_L; RANS_LANES];
        let enc = self.enc_table();
        RANS_WORDS.with_borrow_mut(|words| {
            words.clear();
            if q_bases > 0 {
                let ord = usize::from(self.order);
                let top_shift = 2 * (ord - 1);
                let mut ctx = [0usize; RANS_LANES];
                let slices: [&[u8]; RANS_LANES] =
                    std::array::from_fn(|i| &codes[i * q_bases..(i + 1) * q_bases]);
                let from = (q_bases - 1).saturating_sub(ord);
                for i in 0..RANS_LANES {
                    let mut c = 0usize;
                    for &b in &slices[i][from..q_bases - 1] {
                        c = (c << 2) | usize::from(b & 3);
                    }
                    ctx[i] = c & self.mask;
                }
                let boundary = ord.min(q_bases - 1);
                for pos in (boundary + 1..q_bases).rev() {
                    if (pos & 15) == 0 && words.len() >= word_limit {
                        return false;
                    }
                    let pre_at = pos - 1 - ord;
                    for i in (0..RANS_LANES).rev() {
                        let s = slices[i];
                        let sym = usize::from(s[pos] & 3);
                        let e = enc[(ctx[i] << 2) | sym];
                        let freq = u32::from(e.freq);
                        if state[i] >= (freq << 24) {
                            words.push((state[i] & 0xFFFF) as u16);
                            state[i] >>= 16;
                        }
                        let q = ((u64::from(state[i]) * e.recip) >> e.shift) as u32;
                        state[i] = (q << 8) + (state[i] - q * freq) + u32::from(e.start);
                        let pre = usize::from(s[pre_at] & 3);
                        ctx[i] = (ctx[i] >> 2) | (pre << top_shift);
                    }
                }
                for pos in (0..=boundary).rev() {
                    if words.len() >= word_limit {
                        return false;
                    }
                    for i in (0..RANS_LANES).rev() {
                        let s = slices[i];
                        let sym = usize::from(s[pos] & 3);
                        let e = enc[(ctx[i] << 2) | sym];
                        let freq = u32::from(e.freq);
                        if state[i] >= (freq << 24) {
                            words.push((state[i] & 0xFFFF) as u16);
                            state[i] >>= 16;
                        }
                        let q = ((u64::from(state[i]) * e.recip) >> e.shift) as u32;
                        state[i] = (q << 8) + (state[i] - q * freq) + u32::from(e.start);
                        if pos > 0 {
                            let pre = if pos > ord {
                                usize::from(s[pos - 1 - ord] & 3)
                            } else {
                                0
                            };
                            ctx[i] = (ctx[i] >> 2) | (pre << top_shift);
                        }
                    }
                }
            }
            if words.len() >= word_limit {
                return false;
            }
            out.reserve(RANS_HEAD + words.len() * 2 + tail_bytes);
            for s in state {
                out.extend_from_slice(&s.to_le_bytes());
            }
            for &word in words.iter().rev() {
                out.extend_from_slice(&word.to_le_bytes());
            }
            if main_bases < len {
                let tail = pack_codes(&codes[main_bases..]);
                out.extend_from_slice(&tail);
            }
            true
        })
    }

    /// Decodes 8-way interleaved rANS `src` of `bases` bases directly into 2-bit packed bytes.
    pub(crate) fn decode_packed(&self, src: &[u8], bases: usize) -> Result<Vec<u8>, IndexError> {
        let mut packed = vec![0u8; bases.div_ceil(4)];
        self.decode_into(src, bases, &mut packed)?;
        Ok(packed)
    }

    /// Decodes 8-way interleaved rANS `src` of `bases` bases directly into caller-provided `out`.
    pub(crate) fn decode_into(
        &self,
        src: &[u8],
        bases: usize,
        out: &mut [u8],
    ) -> Result<(), IndexError> {
        let wrong = || IndexError::format("stored block");
        if out.len() != bases.div_ceil(4) {
            return Err(wrong());
        }
        let lane_bytes = bases / (RANS_LANES * 4);
        let main_bases = lane_bytes * (RANS_LANES * 4);
        let tail_bases = bases - main_bases;
        let tail_bytes = tail_bases.div_ceil(4);
        if src.len() < RANS_HEAD + tail_bytes {
            return Err(wrong());
        }
        let word_bytes = &src[RANS_HEAD..src.len() - tail_bytes];
        if !word_bytes.len().is_multiple_of(2) {
            return Err(wrong());
        }
        let mut states = [0u32; RANS_LANES];
        for (i, slot) in states.iter_mut().enumerate() {
            let s = u32_at(src, i * 4).ok_or_else(wrong)?;
            if s < RANS_L {
                return Err(wrong());
            }
            *slot = s;
        }
        let mut at = 0usize;
        if lane_bytes > 0 {
            let lut = self.lut.as_slice();
            let mask = self.mask;
            if lut.len() != mask + 1 || !lut.len().is_power_of_two() {
                return Err(wrong());
            }
            let mut ctxs = [0u32; RANS_LANES];
            let mut idx = 0usize;
            #[cfg(target_arch = "x86_64")]
            if has_avx2() && word_bytes.len() >= 64 {
                // SAFETY: `has_avx2()` holds, `lut.len() == mask + 1`, and `out` fits `8 * lane_bytes`.
                (idx, at) = unsafe {
                    decode_packed_avx2(
                        lut,
                        mask,
                        word_bytes,
                        &mut states,
                        &mut ctxs,
                        out,
                        lane_bytes,
                    )
                };
            }
            let [
                mut s0,
                mut s1,
                mut s2,
                mut s3,
                mut s4,
                mut s5,
                mut s6,
                mut s7,
            ] = states;
            let [
                mut c0,
                mut c1,
                mut c2,
                mut c3,
                mut c4,
                mut c5,
                mut c6,
                mut c7,
            ] = ctxs.map(|x| x as usize);
            macro_rules! decode_sym {
                ($s:ident, $c:ident, $b:ident) => {{
                    let [t1, t2, t3, _] = lut[$c & mask];
                    let lo = ($s & 0xFF) as u8;
                    let sym = usize::from(lo >= t1) + usize::from(lo >= t2) + usize::from(lo >= t3);
                    let bounds = [0u32, u32::from(t1), u32::from(t2), u32::from(t3), 256];
                    let start = bounds[sym];
                    let end = bounds[sym + 1];
                    $s = (end - start) * ($s >> 8) + (u32::from(lo) - start);
                    $c = (($c << 2) | sym) & mask;
                    $b = ($b >> 2) | ((sym as u8) << 6);
                }};
            }
            macro_rules! renorm_fast {
                ($s:ident) => {{
                    let need = $s < RANS_L;
                    let w = u16::from_le_bytes([word_bytes[at], word_bytes[at + 1]]);
                    $s = std::hint::select_unpredictable(need, ($s << 16) | u32::from(w), $s);
                    at += usize::from(need) * 2;
                }};
            }
            macro_rules! renorm_checked {
                ($s:ident) => {{
                    if $s < RANS_L {
                        if at + 2 > word_bytes.len() {
                            return Err(wrong());
                        }
                        let w = u16::from_le_bytes([word_bytes[at], word_bytes[at + 1]]);
                        at += 2;
                        $s = ($s << 16) | u32::from(w);
                    }
                }};
            }
            let wlen = word_bytes.len();
            while idx < lane_bytes && at + 64 <= wlen {
                let (mut b0, mut b1, mut b2, mut b3) = (0u8, 0u8, 0u8, 0u8);
                let (mut b4, mut b5, mut b6, mut b7) = (0u8, 0u8, 0u8, 0u8);
                for _ in 0..4 {
                    decode_sym!(s0, c0, b0);
                    decode_sym!(s1, c1, b1);
                    decode_sym!(s2, c2, b2);
                    decode_sym!(s3, c3, b3);
                    decode_sym!(s4, c4, b4);
                    decode_sym!(s5, c5, b5);
                    decode_sym!(s6, c6, b6);
                    decode_sym!(s7, c7, b7);
                    renorm_fast!(s0);
                    renorm_fast!(s1);
                    renorm_fast!(s2);
                    renorm_fast!(s3);
                    renorm_fast!(s4);
                    renorm_fast!(s5);
                    renorm_fast!(s6);
                    renorm_fast!(s7);
                }
                out[idx] = b0;
                out[idx + lane_bytes] = b1;
                out[idx + 2 * lane_bytes] = b2;
                out[idx + 3 * lane_bytes] = b3;
                out[idx + 4 * lane_bytes] = b4;
                out[idx + 5 * lane_bytes] = b5;
                out[idx + 6 * lane_bytes] = b6;
                out[idx + 7 * lane_bytes] = b7;
                idx += 1;
            }
            while idx < lane_bytes {
                let (mut b0, mut b1, mut b2, mut b3) = (0u8, 0u8, 0u8, 0u8);
                let (mut b4, mut b5, mut b6, mut b7) = (0u8, 0u8, 0u8, 0u8);
                for _ in 0..4 {
                    decode_sym!(s0, c0, b0);
                    decode_sym!(s1, c1, b1);
                    decode_sym!(s2, c2, b2);
                    decode_sym!(s3, c3, b3);
                    decode_sym!(s4, c4, b4);
                    decode_sym!(s5, c5, b5);
                    decode_sym!(s6, c6, b6);
                    decode_sym!(s7, c7, b7);
                    renorm_checked!(s0);
                    renorm_checked!(s1);
                    renorm_checked!(s2);
                    renorm_checked!(s3);
                    renorm_checked!(s4);
                    renorm_checked!(s5);
                    renorm_checked!(s6);
                    renorm_checked!(s7);
                }
                out[idx] = b0;
                out[idx + lane_bytes] = b1;
                out[idx + 2 * lane_bytes] = b2;
                out[idx + 3 * lane_bytes] = b3;
                out[idx + 4 * lane_bytes] = b4;
                out[idx + 5 * lane_bytes] = b5;
                out[idx + 6 * lane_bytes] = b6;
                out[idx + 7 * lane_bytes] = b7;
                idx += 1;
            }
            states = [s0, s1, s2, s3, s4, s5, s6, s7];
        }
        if at != word_bytes.len() || states != [RANS_L; RANS_LANES] {
            return Err(wrong());
        }
        let tail = &src[src.len() - tail_bytes..];
        if !tail_bases.is_multiple_of(4) {
            let used = 2 * (tail_bases % 4);
            if tail[tail_bytes - 1] >> used != 0 {
                return Err(wrong());
            }
        }
        out[lane_bytes * RANS_LANES..].copy_from_slice(tail);
        Ok(())
    }
}

/// Branchless 256-bit AVX2 8-way rANS core decoding `lane_bytes` 32-base stripes while at least
/// 64 renorm bytes remain; returns `(next_idx, next_at)` for the checked scalar tail.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn decode_packed_avx2(
    lut: &[[u8; 4]],
    mask: usize,
    word_bytes: &[u8],
    states: &mut [u32; RANS_LANES],
    ctxs: &mut [u32; RANS_LANES],
    packed: &mut [u8],
    lane_bytes: usize,
) -> (usize, usize) {
    use std::arch::x86_64::*;

    // SAFETY: Caller verified `has_avx2()`, `lut.len() == mask + 1`, and `packed.len() >= 8 * lane_bytes`.
    let mut s = unsafe { _mm256_loadu_si256(states.as_ptr().cast()) };
    let mut c = _mm256_setzero_si256();
    let lut_ptr = lut.as_ptr().cast::<i32>();
    let v_mask = _mm256_set1_epi32(mask as i32);
    let wlen = word_bytes.len();
    let wptr = word_bytes.as_ptr();
    let out_ptr = packed.as_mut_ptr();
    let v_ff = _mm256_set1_epi32(0xFF);
    let v_3 = _mm256_set1_epi32(3);
    let v_zero = _mm256_setzero_si256();
    let mut idx = 0usize;
    let mut at = 0usize;
    while idx < lane_bytes && at + 64 <= wlen {
        let mut acc = v_zero;
        for _ in 0..4 {
            // SAFETY: Every lane of `c` is masked by `mask < lut.len()`.
            let pack = unsafe { _mm256_i32gather_epi32::<4>(lut_ptr, c) };
            let freqs = _mm256_sub_epi8(pack, _mm256_slli_epi32(pack, 8));
            let t1 = _mm256_and_si256(pack, v_ff);
            let t2 = _mm256_and_si256(_mm256_srli_epi32(pack, 8), v_ff);
            let t3 = _mm256_srli_epi32(pack, 16);
            let f1 = _mm256_and_si256(_mm256_srli_epi32(freqs, 8), v_ff);
            let f2 = _mm256_and_si256(_mm256_srli_epi32(freqs, 16), v_ff);
            let f3 = _mm256_srli_epi32(freqs, 24);
            let lo = _mm256_and_si256(s, v_ff);
            let lt1 = _mm256_cmpgt_epi32(t1, lo);
            let lt2 = _mm256_cmpgt_epi32(t2, lo);
            let lt3 = _mm256_cmpgt_epi32(t3, lo);
            let sym = _mm256_add_epi32(_mm256_add_epi32(v_3, lt1), _mm256_add_epi32(lt2, lt3));
            c = _mm256_and_si256(_mm256_or_si256(_mm256_slli_epi32(c, 2), sym), v_mask);
            acc = _mm256_or_si256(_mm256_srli_epi32(acc, 2), _mm256_slli_epi32(sym, 6));

            let st_lo = _mm256_andnot_si256(lt1, t1);
            let st_hi = _mm256_blendv_epi8(t3, t2, lt3);
            let st = _mm256_blendv_epi8(st_hi, st_lo, lt2);
            let fr_lo = _mm256_blendv_epi8(f1, t1, lt1);
            let fr_hi = _mm256_blendv_epi8(f3, f2, lt3);
            let fr = _mm256_blendv_epi8(fr_hi, fr_lo, lt2);
            let q = _mm256_srli_epi32(s, 8);
            s = _mm256_add_epi32(_mm256_mullo_epi32(fr, q), _mm256_sub_epi32(lo, st));

            // High 16 bits of lane `i` are zero iff `s[i] < RANS_L`; sign-extend to 32-bit mask.
            let need16 = _mm256_cmpeq_epi16(s, v_zero);
            let m = _mm256_movemask_ps(_mm256_castsi256_ps(need16)) as usize;
            let need32 = _mm256_srai_epi32(need16, 16);
            let shifted = _mm256_blendv_epi8(s, _mm256_slli_epi32(s, 16), need32);
            // SAFETY: Loop entry checked `at + 64 <= wlen` and each of 4 rounds reads/advances <= 16 B.
            let raw128 = unsafe { _mm_loadu_si128(wptr.add(at).cast()) };
            let raw_words = _mm256_broadcastsi128_si256(raw128);
            // SAFETY: `m` is an 8-bit mask (`0..256`) indexing the 256-entry shuffle table.
            let w_shuf = unsafe { _mm256_loadu_si256(W_SHUF256.as_ptr().add(m).cast()) };
            s = _mm256_or_si256(shifted, _mm256_shuffle_epi8(raw_words, w_shuf));
            at += (m.count_ones() as usize) * 2;
        }
        let lo128 = _mm256_castsi256_si128(acc);
        let hi128 = _mm256_extracti128_si256::<1>(acc);
        let a01 = _mm_cvtsi128_si64(lo128) as u64;
        let a23 = _mm_extract_epi64(lo128, 1) as u64;
        let a45 = _mm_cvtsi128_si64(hi128) as u64;
        let a67 = _mm_extract_epi64(hi128, 1) as u64;
        // SAFETY: `idx < lane_bytes` and `packed.len() >= 8 * lane_bytes`.
        unsafe {
            *out_ptr.add(idx) = a01 as u8;
            *out_ptr.add(idx + lane_bytes) = (a01 >> 32) as u8;
            *out_ptr.add(idx + 2 * lane_bytes) = a23 as u8;
            *out_ptr.add(idx + 3 * lane_bytes) = (a23 >> 32) as u8;
            *out_ptr.add(idx + 4 * lane_bytes) = a45 as u8;
            *out_ptr.add(idx + 5 * lane_bytes) = (a45 >> 32) as u8;
            *out_ptr.add(idx + 6 * lane_bytes) = a67 as u8;
            *out_ptr.add(idx + 7 * lane_bytes) = (a67 >> 32) as u8;
        }
        idx += 1;
    }
    // SAFETY: `states` and `ctxs` are 32-byte arrays.
    unsafe {
        _mm256_storeu_si256(states.as_mut_ptr().cast(), s);
        _mm256_storeu_si256(ctxs.as_mut_ptr().cast(), c);
    }
    (idx, at)
}

/// Fast phase-invariant 16-mer check: returns true when `codes` has enough internal repeats
/// that running zstd on one-byte codes is worthwhile, avoiding wasted zstd work on unique DNA.
fn has_repeats(codes: &[u8]) -> bool {
    if codes.len() < 64 {
        return false;
    }
    let mut table = [u32::MAX; 1024];
    let mut kmer = 0u32;
    for &code in &codes[..15] {
        kmer = (kmer << 2) | u32::from(code & 3);
    }
    let mut hits = 0usize;
    let mut probes = 0usize;
    for &code in &codes[15..] {
        kmer = (kmer << 2) | u32::from(code & 3);
        let h = kmer.wrapping_mul(0x9e37_79b1);
        if (h & 31) != 0 {
            continue;
        }
        probes += 1;
        let slot = ((h >> 5) as usize) & 1023;
        if table[slot] == kmer {
            hits += 1;
        } else {
            table[slot] = kmer;
        }
    }
    hits >= 16 && hits * 8 >= probes
}

/// One to four shared Markov models for delta tiles: either a single narrow-GC model or a
/// GC-stratified Order-4 bank selected per tile by tile GC content.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(crate) struct ModelBank {
    models: Vec<MarkovModel>,
    /// Training GC bins `(mean_gc, model_idx)`; `None` marks bins that missed `DELTA_SAVING`.
    bins: Vec<(u16, Option<usize>)>,
}

impl ModelBank {
    /// Trains either a 4-GC-bin Order-4 bank (when GC spread >= 4%) or a single pack-wide model
    /// on `tiles`, avoiding double training by checking GC spread first.
    pub(crate) fn train_tiles(tiles: &[&[u8]]) -> Option<Self> {
        let total: u64 = tiles.iter().map(|t| t.len() as u64).sum();
        if total < 4_096 {
            return None;
        }
        if tiles.len() >= 8 && total >= 128_000 {
            let limit = tiles.len().min(512);
            let mut scored: Vec<(u16, usize)> = (0..limit)
                .filter_map(|k| {
                    let idx = if limit == tiles.len() {
                        k
                    } else {
                        (k * (tiles.len() - 1)) / (limit - 1)
                    };
                    (tiles[idx].len() >= 1_024).then(|| (tile_gc(tiles[idx]), idx))
                })
                .collect();
            if scored.len() >= 8 {
                scored.sort_unstable();
                let n = scored.len();
                let spread = scored[(n * 9) / 10].0.saturating_sub(scored[n / 10].0);
                if spread >= 40 {
                    let sampled_bases: u64 =
                        scored.iter().map(|&(_, i)| tiles[i].len() as u64).sum();
                    let mut models = Vec::with_capacity(MAX_MODELS);
                    let mut bins = Vec::with_capacity(MAX_MODELS);
                    for q in 0..MAX_MODELS {
                        let lo = (q * n) / MAX_MODELS;
                        let hi = ((q + 1) * n) / MAX_MODELS;
                        let slice = &scored[lo..hi];
                        let bin_tiles: Vec<&[u8]> = slice.iter().map(|&(_, i)| tiles[i]).collect();
                        let bin_sampled: u64 = bin_tiles.iter().map(|t| t.len() as u64).sum();
                        let bin_real = ((u128::from(bin_sampled) * u128::from(total))
                            / u128::from(sampled_bases))
                            as u64;
                        let mean_gc = (slice.iter().map(|&(gc, _)| u64::from(gc)).sum::<u64>()
                            / slice.len() as u64) as u16;
                        if let Some((model, _)) = MarkovModel::train_codes_with(
                            &bin_tiles,
                            4,
                            200,
                            DELTA_SAVING + 4,
                            bin_real,
                            TRAIN_SAMPLE / MAX_MODELS,
                        ) {
                            let idx = models.len();
                            models.push(model);
                            bins.push((mean_gc, Some(idx)));
                        } else {
                            bins.push((mean_gc, None));
                        }
                    }
                    return (!models.is_empty()).then_some(Self { models, bins });
                }
            }
        }
        let (order, overhead) = match total {
            64_000.. => (5u8, 1_200usize),
            8_192.. => (4u8, 350usize),
            _ => (3u8, 120usize),
        };
        MarkovModel::train_codes_with(tiles, order, overhead, DELTA_SAVING, total, TRAIN_SAMPLE)
            .map(|(model, _)| Self {
                models: vec![model],
                bins: vec![(500, Some(0))],
            })
    }

    /// Serializes the bank as its model count (`1..=4`) followed by each model's bytes.
    pub(crate) fn to_bytes(&self) -> Vec<u8> {
        let mut out = Vec::new();
        out.push(self.models.len() as u8);
        for model in &self.models {
            out.extend_from_slice(&model.to_bytes());
        }
        out
    }

    /// Parses a serialized bank from the start of `bytes`, returning the bank and bytes used.
    pub(crate) fn from_bytes(bytes: &[u8]) -> Result<(Self, usize), IndexError> {
        let wrong = || IndexError::format("stored block");
        let count = usize::from(*bytes.first().ok_or_else(wrong)?);
        if !(1..=MAX_MODELS).contains(&count) {
            return Err(wrong());
        }
        let mut offset = 1usize;
        let mut models = Vec::with_capacity(count);
        for _ in 0..count {
            let (model, used) = MarkovModel::from_bytes(&bytes[offset..])?;
            offset += used;
            models.push(model);
        }
        Ok((
            Self {
                models,
                bins: Vec::new(),
            },
            offset,
        ))
    }

    pub(crate) fn into_models(self) -> Vec<MarkovModel> {
        self.models
    }

    /// Picks the active model whose training GC bin best matches `codes`; `None` for dead bins.
    fn pick(&self, codes: &[u8]) -> Option<(usize, &MarkovModel)> {
        if self.bins.len() <= 1 {
            return self.models.first().map(|m| (0, m));
        }
        let gc = tile_gc(codes);
        let &(_, slot) = self
            .bins
            .iter()
            .min_by_key(|&&(bin_gc, _)| gc.abs_diff(bin_gc))?;
        slot.map(|idx| (idx, &self.models[idx]))
    }
}

/// Appends one stored tile of `codes`, picking the smallest of raw 2-bit, zstd codes (when
/// repeats exist), and Markov rANS (when it saves at least 1/16).
#[cfg(test)]
pub(crate) fn encode_tile(codes: &[u8], out: &mut Vec<u8>) -> Result<(), IndexError> {
    encode_tile_model(codes, None, out)
}

/// As `encode_tile`, using `model` when supplied so tiles pay zero per-tile model overhead.
#[cfg(test)]
pub(crate) fn encode_tile_model(
    codes: &[u8],
    model: Option<&MarkovModel>,
    out: &mut Vec<u8>,
) -> Result<(), IndexError> {
    encode_tile_inner(
        codes,
        None,
        model.map(|m| (0usize, m)),
        BLOCK_SAVING,
        model.is_none(),
        out,
    )
}

/// As `encode_tile`, picking the best active model from `bank` with a `1/saving` size gate.
pub(crate) fn encode_tile_bank(
    codes: &[u8],
    bank: Option<&ModelBank>,
    saving: usize,
    out: &mut Vec<u8>,
) -> Result<(), IndexError> {
    let picked = bank.and_then(|b| b.pick(codes));
    encode_tile_inner(codes, None, picked, saving, false, out)
}

fn neg_log2_q8() -> &'static [u16; 257] {
    static LUT: OnceLock<[u16; 257]> = OnceLock::new();
    LUT.get_or_init(|| {
        let mut table = [0u16; 257];
        for (f, slot) in table.iter_mut().enumerate().skip(1) {
            *slot = (-(f as f64 / 256.0).log2() * 256.0).round() as u16;
        }
        table
    })
}

thread_local! {
    static TILE_BUF: RefCell<Vec<u8>> = const { RefCell::new(Vec::new()) };
}

fn encode_tile_inner(
    codes: &[u8],
    raw_packed: Option<&[u8]>,
    picked: Option<(usize, &MarkovModel)>,
    saving: usize,
    allow_inline: bool,
    out: &mut Vec<u8>,
) -> Result<(), IndexError> {
    let start = out.len();
    let raw_len = codes.len().div_ceil(4);
    let threshold = raw_len - raw_len / saving;
    let mut best_tag = BLOCK_RAW;
    let mut best_payload: Option<Vec<u8>> = None;
    let mut best_len = threshold;
    if has_repeats(codes) {
        let frame = zstd_compress(codes, BLOCK_LEVEL)?;
        if frame.len() < best_len {
            best_len = frame.len();
            best_tag = BLOCK_CODES;
            best_payload = Some(frame);
        }
    }
    if let Some((idx, shared)) = picked {
        if codes.len() >= 128 && shared.likely_fits(codes, best_len) {
            let kept = TILE_BUF.with_borrow_mut(|buf| {
                buf.clear();
                if shared.encode_bounded(codes, best_len, buf) {
                    Some(buf.clone())
                } else {
                    None
                }
            });
            if let Some(buf) = kept {
                best_tag = BLOCK_MODEL + idx as u8;
                best_payload = Some(buf);
            }
        }
    } else if allow_inline && codes.len() >= 4_096 {
        let hdr = 1 + 3 * 64;
        if best_len > hdr
            && let Some((inline, _)) = MarkovModel::train_codes_with(
                &[codes],
                3,
                hdr,
                saving,
                codes.len() as u64,
                TRAIN_SAMPLE,
            )
        {
            let mut buf = inline.to_bytes();
            if inline.encode_bounded(codes, best_len - hdr, &mut buf) {
                best_tag = BLOCK_MARKOV;
                best_payload = Some(buf);
            }
        }
    }
    match best_payload {
        Some(payload) => {
            out.extend_from_slice(&payload);
            out.push(best_tag);
        }
        None => {
            match raw_packed {
                Some(raw) if raw.len() == raw_len => out.extend_from_slice(raw),
                _ => pack_codes_into(codes, out),
            }
            out.push(BLOCK_RAW);
        }
    }
    let crc = crc32fast::hash(&out[start..]);
    out.extend_from_slice(&crc.to_le_bytes());
    Ok(())
}

/// Borrows the raw 2-bit payload of `stored` when tagged `BLOCK_RAW` (`Ok(None)` for compressed
/// tiles), verifying the trailing CRC-32 unless `verified` is already set.
pub(crate) fn raw_tile_payload(
    stored: &[u8],
    bases: usize,
    verified: bool,
) -> Result<Option<&[u8]>, IndexError> {
    let damaged = || IndexError::Checksum("stored block".into());
    let (body, crc) = stored.split_at(stored.len().checked_sub(4).ok_or_else(damaged)?);
    let (&tag, payload) = body.split_last().ok_or_else(damaged)?;
    if tag != BLOCK_RAW {
        return Ok(None);
    }
    if !verified && u32_at(crc, 0) != Some(crc32fast::hash(body)) {
        return Err(damaged());
    }
    if payload.len() != bases.div_ceil(4) {
        return Err(IndexError::format("stored block"));
    }
    Ok(Some(payload))
}

/// Whether a stored tile uses any shared model from the enclosing pack's `ModelBank`.
pub(crate) fn uses_model(stored: &[u8]) -> bool {
    stored.len() >= 5
        && (BLOCK_MODEL..BLOCK_MODEL + MAX_MODELS as u8).contains(&stored[stored.len() - 5])
}

/// The packed bytes of a stored tile of `bases` bases after checking its CRC-32.
#[cfg(test)]
pub(crate) fn decode_tile(stored: &[u8], bases: usize) -> Result<Cow<'_, [u8]>, IndexError> {
    decode_tile_models(stored, bases, &[])
}

/// As `decode_tile`, supplying a single shared `model` for `BLOCK_MODEL` tiles.
pub(crate) fn decode_tile_model<'a>(
    stored: &'a [u8],
    bases: usize,
    model: Option<&MarkovModel>,
) -> Result<Cow<'a, [u8]>, IndexError> {
    decode_tile_models(stored, bases, model.map_or(&[], std::slice::from_ref))
}

/// Decodes a stored tile directly into caller-provided `out` without heap allocation on raw or
/// shared-model rANS tiles, returning the packed byte count written.
fn decode_tile_into(
    stored: &[u8],
    bases: usize,
    model: Option<&MarkovModel>,
    out: &mut [u8],
) -> Result<usize, IndexError> {
    let damaged = || IndexError::Checksum("stored block".into());
    let (body, crc) = stored.split_at(stored.len().checked_sub(4).ok_or_else(damaged)?);
    if u32_at(crc, 0) != Some(crc32fast::hash(body)) {
        return Err(damaged());
    }
    let wrong = || IndexError::format("stored block");
    let (&tag, payload) = body.split_last().ok_or_else(wrong)?;
    let limit = bases.div_ceil(4);
    if out.len() < limit {
        return Err(wrong());
    }
    match tag {
        BLOCK_RAW if payload.len() == limit => {
            out[..limit].copy_from_slice(payload);
            Ok(limit)
        }
        BLOCK_MODEL => {
            let shared = model.ok_or_else(wrong)?;
            shared.decode_into(payload, bases, &mut out[..limit])?;
            Ok(limit)
        }
        _ => {
            let decoded = decode_tile_model(stored, bases, model)?;
            if decoded.len() != limit {
                return Err(wrong());
            }
            out[..limit].copy_from_slice(&decoded);
            Ok(limit)
        }
    }
}

/// As `decode_tile`, supplying the enclosing pack's shared `models` slice for bank tiles.
pub(crate) fn decode_tile_models<'a>(
    stored: &'a [u8],
    bases: usize,
    models: &[MarkovModel],
) -> Result<Cow<'a, [u8]>, IndexError> {
    let damaged = || IndexError::Checksum("stored block".into());
    let (body, crc) = stored.split_at(stored.len().checked_sub(4).ok_or_else(damaged)?);
    if u32_at(crc, 0) != Some(crc32fast::hash(body)) {
        return Err(damaged());
    }
    let wrong = || IndexError::format("stored block");
    let (&tag, payload) = body.split_last().ok_or_else(wrong)?;
    let limit = bases.div_ceil(4);
    match tag {
        BLOCK_RAW if payload.len() <= limit => Ok(payload.into()),
        BLOCK_ZSTD => zstd_decompress(payload, limit).map(Into::into),
        BLOCK_CODES => {
            let codes = zstd_decompress(payload, bases)?;
            if codes.len() != bases || codes.iter().any(|&code| code > 3) {
                return Err(wrong());
            }
            Ok(pack_codes(&codes).into())
        }
        BLOCK_MARKOV => {
            let (inline, used) = MarkovModel::from_bytes(payload)?;
            inline
                .decode_packed(&payload[used..], bases)
                .map(Into::into)
        }
        t if (BLOCK_MODEL..BLOCK_MODEL + MAX_MODELS as u8).contains(&t) => {
            let shared = models.get(usize::from(t - BLOCK_MODEL)).ok_or_else(wrong)?;
            shared.decode_packed(payload, bases).map(Into::into)
        }
        _ => Err(wrong()),
    }
}

/// Packs codes four per byte, the first lowest, as packed sequences do.
pub(crate) fn pack_codes(codes: &[u8]) -> Vec<u8> {
    let mut packed = Vec::with_capacity(codes.len().div_ceil(4));
    pack_codes_into(codes, &mut packed);
    packed
}

fn pack_codes_into(codes: &[u8], out: &mut Vec<u8>) {
    let (quads, tail) = codes.as_chunks::<4>();
    out.reserve(codes.len().div_ceil(4));
    out.extend((quads.iter()).map(|&[a, b, c, d]| a | b << 2 | c << 4 | d << 6));
    if !tail.is_empty() {
        out.push((tail.iter().enumerate()).fold(0, |byte, (at, &c)| byte | c << (2 * at)));
    }
}

/// Appends one stored block of the split-tile layout: the smaller of `bytes` and their zstd
/// frame, a tag byte, then the CRC-32 of both. Raw blocks keep their bytes at offset 0.
pub(crate) fn encode_block(bytes: &[u8], level: i32, out: &mut Vec<u8>) -> Result<(), IndexError> {
    let start = out.len();
    let compressed = zstd_compress(bytes, level)?;
    if compressed.len() + bytes.len() / BLOCK_SAVING < bytes.len() {
        out.extend_from_slice(&compressed);
        out.push(BLOCK_ZSTD);
    } else {
        out.extend_from_slice(bytes);
        out.push(BLOCK_RAW);
    }
    let crc = crc32fast::hash(&out[start..]);
    out.extend_from_slice(&crc.to_le_bytes());
    Ok(())
}

/// The bytes of one stored block after checking its CRC-32: borrowed when raw, else decoded
/// into at most `limit` bytes.
pub(crate) fn decode_block(stored: &[u8], limit: usize) -> Result<Cow<'_, [u8]>, IndexError> {
    let damaged = || IndexError::Checksum("stored block".into());
    let (body, crc) = stored.split_at(stored.len().checked_sub(4).ok_or_else(damaged)?);
    if u32_at(crc, 0) != Some(crc32fast::hash(body)) {
        return Err(damaged());
    }
    match body.split_last() {
        Some((&BLOCK_RAW, bytes)) if bytes.len() <= limit => Ok(bytes.into()),
        Some((&BLOCK_ZSTD, bytes)) => zstd_decompress(bytes, limit).map(Into::into),
        _ => Err(IndexError::format("stored block")),
    }
}

/// The name and length of one contig of an entry.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Contig {
    pub name: String,
    pub length: u64,
}

/// The four bases of each packed byte, the lowest two bits first.
static UNPACKED: [[u8; 4]; 256] = {
    let mut table = [[0u8; 4]; 256];
    let mut byte = 0;
    while byte < 256 {
        let mut base = 0;
        while base < 4 {
            table[byte][base] = b"ACGT"[(byte >> (2 * base)) & 3];
            base += 1;
        }
        byte += 1;
    }
    table
};

/// The four 0..=3 base codes of each packed byte, the lowest two bits first.
static UNPACKED_CODES: [[u8; 4]; 256] = {
    let mut table = [[0u8; 4]; 256];
    let mut byte = 0;
    while byte < 256 {
        let mut base = 0;
        while base < 4 {
            table[byte][base] = ((byte >> (2 * base)) & 3) as u8;
            base += 1;
        }
        byte += 1;
    }
    table
};

/// Decoded superblock directory and shared Markov model of a compressed packed sequence.
pub(super) struct SuperIndex {
    model: MarkovModel,
    /// Cumulative byte offsets of superblocks `0..=blocks`, relative to `bases_at`.
    offsets: Vec<u64>,
}

impl SuperIndex {
    /// Approximate heap bytes held by this superblock directory and its Markov model.
    pub(super) fn memory_bytes(&self) -> usize {
        size_of::<Self>() + self.model.memory_bytes() + self.offsets.capacity() * size_of::<u64>()
    }
}

/// An open packed sequence with the contig table of its entry. Opening only hints the header,
/// which the first read checks; names are read only for the contigs asked for.
pub struct PackedSequence {
    source: Arc<dyn ReadAt>,
    table: Arc<ContigTable>,
    pub(super) names: OnceLock<NameBlocks>,
    /// Shared superblock index slot from `ContigTables`, when cached across queries.
    pub(super) super_index: Option<Arc<OnceLock<Arc<SuperIndex>>>>,
    local_super: OnceLock<Arc<SuperIndex>>,
    pub(super) cache: Option<(std::sync::Weak<Blocks>, u64, u32)>,
    /// Decoded superblock cache shared with clusters on local storage: `(cache, shard_uid, entry)`.
    pub(super) decoded: Option<(Arc<DecodedCache>, u64, u32)>,
    windows: BTreeMap<u64, TileBytes>,
    pub(super) network: Option<(Arc<dyn ReadAt>, u64)>,
    pub(super) verified: Option<(Arc<[AtomicU16]>, u64)>,
    /// CLI search on CephFS: window hints reach the kernel as read-ahead advice.
    pub(super) advised: bool,
    /// The cluster that stores the entry instead of a packed file, if one does.
    cluster: Option<ClusterMember>,
    /// The placement and packs of a mixed sample, whose frames hold only its own contigs.
    pub(super) mixed: Option<Arc<MixedSample>>,
    /// Per-entry prefetched literal tiles populated on CephFS before aligning, dropped with self.
    lits: OnceLock<Arc<LitTiles>>,
}

/// Opens the slot packs of a shard by their place in its list of clusters.
pub(crate) trait PackOpener: Send + Sync {
    /// The pack, opened now unless it is open.
    fn open_pack(&self, cluster: u32) -> Result<Arc<ClusterSequence>, IndexError>;
    /// The pack if it is open, without any read.
    fn open_already(&self, cluster: u32) -> Option<Arc<ClusterSequence>>;
}

/// The reads of windows of a mixed sample: stored ranges of its own frames, and the slot ranges
/// (slot coordinates) that each pack, by cluster, holds.
#[derive(Debug, Default)]
pub(crate) struct MixedReads {
    pub frames: Vec<Range<u64>>,
    pub slots: BTreeMap<u32, Vec<(usize, Range<u64>)>>,
}

/// What a mixed sample reads besides its frames: the bases these hold, its checked placement
/// map, the cluster of each pack that the map names, and the opener of these packs.
pub(crate) struct MixedSample {
    pub(super) local_bases: u64,
    pub(super) placement: Arc<Placement>,
    pub(super) packs: Vec<u32>,
    pub(super) opener: Arc<dyn PackOpener>,
    /// The packs this sample opened, held weakly so that none is pinned.
    pub(super) held: PackHandles,
}

/// Weak handles to the packs of a sample by their place in its list, refreshed after eviction.
#[derive(Default)]
pub(crate) struct PackHandles(OnceLock<Box<[RwLock<Weak<ClusterSequence>>]>>);

impl PackHandles {
    /// Pack `index` of `count` if a reader or the pool still holds it, else the pack that `open`
    /// gives, updating the weak handle so later reads hit without a pool lookup.
    fn pack<E>(
        &self,
        (index, count): (usize, usize),
        open: impl FnOnce() -> Result<Option<Arc<ClusterSequence>>, E>,
    ) -> Result<Option<Arc<ClusterSequence>>, E> {
        let handles = self
            .0
            .get_or_init(|| (0..count).map(|_| RwLock::new(Weak::new())).collect());
        let Some(handle) = handles.get(index) else {
            return open();
        };
        if let Some(pack) = handle.read().unwrap_or_else(|e| e.into_inner()).upgrade() {
            return Ok(Some(pack));
        }
        let pack = open()?;
        if let Some(pack) = &pack {
            *handle.write().unwrap_or_else(|e| e.into_inner()) = Arc::downgrade(pack);
        }
        Ok(pack)
    }
}

impl MixedSample {
    /// The open pack and slot of a clustered contig of `length` bases, checked against it.
    fn slot_of(
        &self,
        contig: usize,
        length: u64,
    ) -> Result<Option<(Arc<ClusterSequence>, usize)>, IndexError> {
        let Some(slot) = self.placement.slot(contig) else {
            return Ok(None);
        };
        let wrong = || IndexError::format("mixed sample slot");
        let index = slot.pack as usize;
        let cluster = *self.packs.get(index).ok_or_else(wrong)?;
        let count = self.packs.len();
        let opened = (self.held).pack((index, count), || self.opener.open_pack(cluster).map(Some));
        let pack = opened?.ok_or_else(wrong)?;
        let slot = slot.slot as usize;
        if !pack.slot_pack() || slot >= pack.entry_count() || pack.slot_len(slot)? != length {
            return Err(wrong());
        }
        Ok(Some((pack, slot)))
    }

    /// As `slot_of`, from a pack that is open already, held by the sample or kept by the pool;
    /// `None` otherwise, or when the slot does not match.
    fn open_slot(&self, contig: usize, length: u64) -> Option<(Arc<ClusterSequence>, usize)> {
        let slot = self.placement.slot(contig)?;
        let index = slot.pack as usize;
        let cluster = *self.packs.get(index)?;
        let already = || Ok::<_, ()>(self.opener.open_already(cluster));
        let pack = (self.held)
            .pack((index, self.packs.len()), already)
            .ok()??;
        let slot = slot.slot as usize;
        let fits = pack.slot_pack() && slot < pack.entry_count();
        (fits && pack.slot_len_resident(slot) == Some(length)).then_some((pack, slot))
    }
}

/// An entry stored in a cluster: the open cluster, the entry there, and the bases that `batch`
/// read ahead, by their first base in entry coordinates.
#[derive(Clone)]
struct ClusterMember {
    cluster: Arc<ClusterSequence>,
    local: usize,
    spans: BTreeMap<u64, Arc<[u8]>>,
    order: Box<[u32]>,
    /// The directory page of the entry, held while the entry is open so that no window looks it
    /// up, also when the decoded cache has no room for it.
    page: Arc<DirPage>,
}

impl ClusterMember {
    /// The entry in its cluster with the page held for it.
    fn place(&self) -> (usize, Option<&DirPage>) {
        (self.local, Some(&self.page))
    }

    /// Bases `range` (entry coordinates) from the bases read ahead when they hold all of them,
    /// else from the cluster.
    fn read(
        &self,
        range: Range<u64>,
        lits: Option<&LitTiles>,
        out: &mut Vec<u8>,
    ) -> Result<(), IndexError> {
        if let Some((&start, bases)) = self.spans.range(..=range.start).next_back()
            && range.end <= start + bases.len() as u64
        {
            out.clear();
            out.extend_from_slice(
                &bases[(range.start - start) as usize..(range.end - start) as usize],
            );
            return Ok(());
        }
        (self.cluster).read_bases_lits(self.place(), range, lits, out)
    }
}

impl PackedSequence {
    /// Reads and checks the block-indexed contig table stored at the front of a packed sequence
    /// `source` after the name-block ends.
    pub fn read_contig_table(source: &dyn ReadAt) -> Result<ContigTable, IndexError> {
        read_contig_table(source)
    }

    /// Opens a packed sequence with the contig table of its entry, and hints its header.
    pub fn open(source: Arc<dyn ReadAt>, table: impl Into<Arc<ContigTable>>) -> Self {
        if !use_mmap(source.as_ref()) || !source.with_mapped(0, HEADER_BYTES, &mut |_| {}) {
            source.will_need(0, HEADER_BYTES);
        }
        Self {
            source,
            table: table.into(),
            names: OnceLock::new(),
            super_index: None,
            local_super: OnceLock::new(),
            cache: None,
            decoded: None,
            windows: BTreeMap::new(),
            network: None,
            verified: None,
            advised: false,
            cluster: None,
            mixed: None,
            lits: OnceLock::new(),
        }
    }

    /// Opens the base slice with metadata already verified from the file prefix.
    pub(crate) fn open_checked(
        source: Arc<dyn ReadAt>,
        table: Arc<ContigTable>,
        names: NameBlocks,
    ) -> Self {
        Self {
            source,
            table,
            names: OnceLock::from(names),
            super_index: None,
            local_super: OnceLock::new(),
            cache: None,
            decoded: None,
            windows: BTreeMap::new(),
            network: None,
            verified: None,
            advised: false,
            cluster: None,
            mixed: None,
            lits: OnceLock::new(),
        }
    }

    /// Opens entry `local` of an open cluster.
    pub(crate) fn from_cluster(
        cluster: Arc<ClusterSequence>,
        local: usize,
    ) -> Result<Self, IndexError> {
        let (table, order, page) = cluster.open_entry(local)?;
        Ok(Self {
            source: cluster.source().clone(),
            table,
            names: OnceLock::new(),
            super_index: None,
            local_super: OnceLock::new(),
            cache: None,
            decoded: None,
            windows: BTreeMap::new(),
            network: None,
            verified: None,
            advised: false,
            cluster: Some(ClusterMember {
                cluster,
                local,
                spans: BTreeMap::new(),
                order,
                page,
            }),
            mixed: None,
            lits: OnceLock::new(),
        })
    }

    /// Bases of all contigs.
    pub fn bases(&self) -> u64 {
        self.table.bases()
    }

    /// Input contig index of each stored contig when reordered; empty in input order.
    pub(crate) fn contig_order(&self) -> &[u32] {
        self.cluster.as_ref().map_or(&[], |member| &member.order)
    }

    /// Contigs of the entry.
    pub fn contig_count(&self) -> usize {
        self.table.contig_count()
    }

    /// Entry coordinates of a contig.
    pub fn contig_range(&self, contig: usize) -> Result<Range<u64>, IndexError> {
        self.table.contig_range(contig)
    }

    /// Calls `visit(contig_index, contig_range)` for every non-empty contig whose entry range
    /// overlaps `range`, in ascending contig order.
    pub fn contigs_overlapping(
        &self,
        range: Range<u64>,
        visit: impl FnMut(u32, Range<u64>),
    ) -> Result<(), IndexError> {
        self.table.contigs_overlapping(range, visit)
    }

    /// The contig covering entry coordinate `pos` and its entry range, or `None` past the end.
    pub fn contig_at(&self, pos: u64) -> Option<(usize, Range<u64>)> {
        self.table.contig_at(pos)
    }

    /// The start of each contig in entry coordinates, then the bases of the entry.
    #[cfg(test)]
    pub fn contig_starts(&self) -> Vec<u64> {
        self.table.starts()
    }

    pub(crate) fn table_arc(&self) -> &Arc<ContigTable> {
        &self.table
    }

    /// The name of a contig, read with the names of its name block.
    pub fn contig_name(&self, contig: usize) -> Result<Vec<u8>, IndexError> {
        let index = u32::try_from(contig).map_err(|_| no_contig(contig))?;
        let mut names = self.read_names(vec![index], true, None)?;
        names.remove(&index).ok_or_else(|| no_contig(contig))
    }

    /// The names and lengths of the given contigs, by contig index.
    pub fn contigs(
        &self,
        contigs: impl IntoIterator<Item = u32>,
    ) -> Result<BTreeMap<u32, Contig>, IndexError> {
        self.load_contigs(contigs.into_iter().collect(), true, None)
    }

    pub(crate) fn load_contigs(
        &self,
        contigs: Vec<u32>,
        hint: bool,
        fetched: Option<&BTreeMap<u64, Vec<u8>>>,
    ) -> Result<BTreeMap<u32, Contig>, IndexError> {
        let names = self.read_names(contigs, hint, fetched)?;
        (names.into_iter())
            .map(|(contig, name)| {
                let range = self.contig_range(contig as usize)?;
                let name = String::from_utf8_lossy(&name).into_owned();
                let length = range.end - range.start;
                Ok((contig, Contig { name, length }))
            })
            .collect()
    }

    /// The names of all contigs, in contig order.
    pub(crate) fn contig_names(&self) -> Result<Vec<Vec<u8>>, IndexError> {
        let contigs = (0..self.contig_count() as u32).collect();
        Ok(self
            .read_names(contigs, false, None)?
            .into_values()
            .collect())
    }

    pub(crate) fn batched_names(&self) -> bool {
        self.cluster.is_none()
            && matches!(
                self.source.read_cost_at(0, self.source.size()),
                ReadCost::Request | ReadCost::Network
            )
    }

    pub(crate) fn names_prefetched(&self) -> bool {
        self.cluster.is_some()
            || (self.names.get()).is_some_and(|names| names.inline_names.is_some())
    }

    /// Hints only the compressed name blocks of the confirmed contigs.
    pub fn will_need_names(&self, contigs: &[u32]) {
        let mut hints = self.name_hints(contigs);
        will_need_ranges(self.source.as_ref(), &mut hints);
    }

    pub(super) fn name_hints(&self, contigs: &[u32]) -> Vec<(u64, u64)> {
        if self.cluster.is_some() {
            return Vec::new();
        }
        let Ok(names) = self.check_header() else {
            return Vec::new();
        };
        let size = name_block(self.contig_count() as u64);
        if names.inline_names.is_some() {
            return Vec::new();
        }
        let ends = &names.ends;
        let names = self.names_at();
        let mut hints = Vec::with_capacity(contigs.len());
        for &contig in contigs {
            let block = (u64::from(contig) / size) as usize;
            if let Some((cache, key)) = self.cached(block as u64)
                && cache.names.contains(&key)
            {
                continue;
            }
            if let Some(&end) = ends.get(block) {
                let start = block.checked_sub(1).map_or(0, |i| ends[i]);
                hints.push((names + start, names + end));
            }
        }
        hints
    }

    /// Asks the source for the stored blocks that hold these ranges of contigs (contig
    /// coordinates) at once, joining close ones, so later reads find them. Names are not asked
    /// for: only a confirmed entry reads them.
    pub fn will_need<'a>(&self, ranges: impl IntoIterator<Item = (usize, &'a Range<u64>)>) {
        self.hint_windows(ranges, 0);
    }

    pub(crate) fn hint_windows<'a>(
        &self,
        ranges: impl IntoIterator<Item = (usize, &'a Range<u64>)>,
        ahead: u64,
    ) {
        let ranges = ranges.into_iter();
        if let Some(mixed) = &self.mixed {
            self.hint_mixed(mixed, ranges, ahead);
            return;
        }
        let bases = ranges.filter_map(|(contig, range)| {
            let start = self.contig_range(contig).ok()?.start;
            Some(start + range.start..start + range.end)
        });
        if let Some(member) = &self.cluster {
            let requests: Vec<_> = bases.map(|range| (member.local, range)).collect();
            let planned = member.cluster.plan_reads(&requests).into_iter();
            let stored = planned.map(|r| (r.start, r.end)).collect();
            self.hint_stored(member.cluster.source().as_ref(), stored, ahead);
            return;
        }
        if self.check_header().is_err() {
            return;
        }
        let stored = (bases.filter_map(|range| self.stored_range(range)))
            .map(|r| (r.start, r.end))
            .collect();
        self.hint_stored(self.source.as_ref(), stored, ahead);
    }

    /// Hints the frames of the own contigs of a mixed sample, and the stored blocks of its
    /// clustered contigs in packs that are open already: a hint never opens a pack.
    fn hint_mixed<'a>(
        &self,
        mixed: &MixedSample,
        ranges: impl Iterator<Item = (usize, &'a Range<u64>)>,
        ahead: u64,
    ) {
        let parts = ranges.filter_map(|(contig, range)| {
            let bounds = self.contig_range(contig).ok()?;
            let end = (bounds.start + range.end).min(bounds.end);
            Some((contig, (bounds.start + range.start).min(end)..end, bounds))
        });
        let reads = self.split_mixed(mixed, parts);
        if self.check_header().is_ok() {
            let stored = reads.frames.into_iter().map(|r| (r.start, r.end)).collect();
            self.hint_stored(self.source.as_ref(), stored, ahead);
        }
        for (cluster, requests) in reads.slots {
            if let Some(pack) = mixed.opener.open_already(cluster) {
                let planned = pack.plan_slot_reads(&requests).into_iter();
                let planned = planned.map(|r| (r.start, r.end)).collect();
                self.hint_stored(pack.source().as_ref(), planned, ahead);
            }
        }
    }

    /// What bases `ranges` (entry coordinates) of a mixed sample read: the stored ranges of its
    /// own frames and the slot ranges of each pack. `None` for another entry.
    pub(crate) fn mixed_reads(&self, ranges: &[Range<u64>]) -> Option<MixedReads> {
        let mixed = self.mixed.as_ref()?;
        let mut parts = Vec::new();
        for range in ranges {
            let range = range.start..range.end.min(self.bases());
            let found = self
                .table
                .contigs_overlapping(range.clone(), |contig, bounds| {
                    let absolute = range.start.max(bounds.start)..range.end.min(bounds.end);
                    parts.push((contig as usize, absolute, bounds));
                });
            found.ok()?;
        }
        self.check_header().ok()?;
        if self.is_compressed() {
            let _ = self.load_super();
        }
        Some(self.split_mixed(mixed, parts.into_iter()))
    }

    /// Splits `parts`, each a contig, its bases to read and its bounds (entry coordinates), into
    /// the stored ranges of the own frames and the slot ranges by pack.
    fn split_mixed(
        &self,
        mixed: &MixedSample,
        parts: impl Iterator<Item = (usize, Range<u64>, Range<u64>)>,
    ) -> MixedReads {
        let mut reads = MixedReads::default();
        let mut next_local: Option<(usize, u64)> = None;
        for (contig, absolute, bounds) in parts {
            let inner = absolute.start - bounds.start..absolute.end - bounds.start;
            match mixed.placement.slot(contig) {
                Some(slot) => {
                    if let Some((expected, local)) = next_local {
                        next_local = (expected == contig).then_some((contig + 1, local));
                    }
                    let Some(&cluster) = mixed.packs.get(slot.pack as usize) else {
                        continue;
                    };
                    let requests = reads.slots.entry(cluster).or_default();
                    requests.push((slot.slot as usize, inner));
                }
                None => {
                    let start = match next_local {
                        Some((expected, local)) if expected == contig => Some(local),
                        _ => mixed.placement.local_start(&self.table, contig).ok(),
                    };
                    if let Some(start) = start {
                        next_local = Some((contig + 1, start + (bounds.end - bounds.start)));
                        let local = start + inner.start..start + inner.end;
                        reads.frames.extend(self.stored_range(local));
                    } else {
                        next_local = None;
                    }
                }
            }
        }
        reads
    }

    /// Hints stored ranges of `source` once they pass `ahead` bytes. Ranges on a network file
    /// system are hinted only as read-ahead advice; a local pin before one is checked per range.
    fn hint_stored(&self, source: &dyn ReadAt, mut stored: Vec<(u64, u64)>, ahead: u64) {
        if !self.advised {
            stored.retain(|&(start, end)| {
                source.read_cost_at(start, end - start) != ReadCost::Network
            });
        }
        if stored.iter().map(|(start, end)| end - start).sum::<u64>() > ahead {
            will_need_ranges(source, &mut stored);
        }
    }

    pub(crate) fn batch<'a>(
        &self,
        contig: usize,
        spans: impl Iterator<Item = &'a Range<u64>>,
    ) -> Result<Self, IndexError> {
        let start = self.contig_range(contig)?.start;
        if let Some(member) = &self.cluster {
            let mut read = member.clone();
            for span in spans {
                let mut bases = Vec::new();
                let range = start + span.start..start + span.end;
                member.read(range.clone(), self.lits.get().map(Arc::as_ref), &mut bases)?;
                read.spans.insert(range.start, bases.into());
            }
            return Ok(Self {
                cluster: Some(read),
                ..Self::from_cluster(member.cluster.clone(), member.local)?
            });
        }
        self.check_header()?;
        let base = self.local_base(contig, start);
        let windows = if self.is_compressed() {
            let mut sbs = Vec::new();
            for r in spans {
                if let Some(base) = base
                    && r.start < r.end
                {
                    let first = ((base + r.start) / SUB_BASES) as usize;
                    let last = ((base + r.end - 1) / SUB_BASES) as usize;
                    sbs.extend(first..=last);
                }
            }
            sbs.sort_unstable();
            sbs.dedup();
            self.read_super_blocks(sbs.into_iter())?
        } else {
            let ranges = spans.filter_map(|r| {
                let base = base?;
                self.stored_range(base + r.start..base + r.end)
            });
            self.read_blocks(ranges)?
        };
        Ok(Self {
            source: self.source.clone(),
            table: self.table.clone(),
            names: self.names.clone(),
            super_index: self.super_index.clone(),
            local_super: self.local_super.clone(),
            cache: self.cache.clone(),
            decoded: self.decoded.clone(),
            windows,
            network: self.network.clone(),
            verified: self.verified.clone(),
            advised: self.advised,
            cluster: None,
            mixed: self.mixed.clone(),
            lits: OnceLock::new(),
        })
    }

    /// Stores per-entry prefetched literal tiles for subsequent network window reads.
    pub(crate) fn set_lits(&self, lits: LitTiles) {
        if !lits.is_empty() {
            let _ = self.lits.set(Arc::new(lits));
        }
    }

    /// Cluster and local member index when this sequence is backed by a whole-entry cluster.
    pub(crate) fn cluster_member(&self) -> Option<(&Arc<ClusterSequence>, usize)> {
        self.cluster
            .as_ref()
            .map(|member| (&member.cluster, member.local))
    }

    /// Batch-reads own frames (raw or compressed superblocks) of `windows` on CephFS into the
    /// entry's caches up to `max_bytes`, avoiding serial per-window reads.
    pub(crate) fn warm_own_network(&self, windows: &[(u32, &[Range<u64>])], max_bytes: u64) {
        if self.cluster.is_some() || windows.is_empty() || self.check_header().is_err() {
            return;
        }
        let mut local_ranges: Vec<Range<u64>> = Vec::new();
        let mut next_local: Option<(usize, u64)> = None;
        for &(contig, ranges) in windows {
            let contig = contig as usize;
            let Ok(bounds) = self.contig_range(contig) else {
                continue;
            };
            let len = bounds.end - bounds.start;
            let base = match &self.mixed {
                None => bounds.start,
                Some(mixed) => {
                    if mixed.placement.slot(contig).is_some() {
                        if let Some((expected, loc)) = next_local {
                            next_local = (expected == contig).then_some((contig + 1, loc));
                        }
                        continue;
                    }
                    let start = match next_local {
                        Some((expected, loc)) if expected == contig => Ok(loc),
                        _ => mixed.placement.local_start(&self.table, contig),
                    };
                    let Ok(start) = start else {
                        next_local = None;
                        continue;
                    };
                    next_local = Some((contig + 1, start + len));
                    start
                }
            };
            for r in ranges {
                let end = r.end.min(len);
                if r.start < end {
                    local_ranges.push(base + r.start..base + end);
                }
            }
        }
        if local_ranges.is_empty() {
            return;
        }
        if self.is_compressed() {
            let mut sbs = Vec::new();
            for r in local_ranges {
                let first = (r.start / SUB_BASES) as usize;
                let last = ((r.end - 1) / SUB_BASES) as usize;
                for sb in first..=last {
                    sbs.push(sb);
                }
            }
            sbs.sort_unstable();
            sbs.dedup();
            let cap = (max_bytes / (SUB_PACKED as u64)).max(1) as usize;
            sbs.truncate(cap);
            let _ = self.read_super_blocks(sbs.into_iter());
            return;
        }
        let mut stored = Vec::new();
        let mut total = 0u64;
        for r in local_ranges {
            if let Some(span) = self.stored_range(r) {
                let bytes = span.end - span.start;
                if total.saturating_add(bytes) > max_bytes {
                    break;
                }
                total += bytes;
                stored.push(span);
            }
        }
        if !stored.is_empty() {
            let _ = self.read_blocks(stored.into_iter());
        }
    }

    fn read_blocks(
        &self,
        ranges: impl Iterator<Item = Range<u64>>,
    ) -> Result<BTreeMap<u64, TileBytes>, IndexError> {
        let mut blocks = BTreeMap::new();
        let mut missing: Vec<Range<u64>> = Vec::new();
        for range in ranges {
            for at in (range.start..range.end).step_by(BLOCK_BYTES as usize) {
                if missing.last().is_some_and(|last| at < last.end) {
                    continue;
                }
                if let Some((cache, key)) = self.cached(at)
                    && let Some(data) = cache.bases.get(&key)
                {
                    blocks.insert(at, data.value().clone());
                    continue;
                }
                let end = (at + BLOCK_BYTES).min(range.end);
                if let Some(last) = missing.last_mut()
                    && last.end == at
                {
                    last.end = end;
                } else {
                    missing.push(at..end);
                }
            }
        }
        let buffers = self.read_ranges(missing.iter().cloned(), false)?;
        for (range, bytes) in missing.into_iter().zip(buffers) {
            for (index, block) in bytes.chunks(BLOCK_BYTES as usize).enumerate() {
                let at = range.start + index as u64 * BLOCK_BYTES;
                self.verify_stored(at, block)?;
                let data = TileBytes::from(block);
                if let Some((cache, key)) = self.cached(at) {
                    cache.bases.insert(key, data.clone());
                }
                blocks.insert(at, data);
            }
        }
        Ok(blocks)
    }

    fn verify_stored(&self, start: u64, bytes: &[u8]) -> Result<(), IndexError> {
        if let Some((checks, offset)) = &self.verified {
            let first = ((offset + start) / BLOCK_BYTES) as usize;
            for (index, block) in bytes.chunks(BLOCK_BYTES as usize).enumerate() {
                let check = &checks[first + index];
                // The backing copy cannot change.
                if check.load(Ordering::Relaxed) != block.len() as u16 {
                    verify_blocks(block)?;
                    check.store(block.len() as u16, Ordering::Relaxed);
                }
            }
        } else {
            verify_blocks(bytes)?;
        }
        Ok(())
    }

    fn cached(&self, block: u64) -> Option<(Arc<Blocks>, BlockKey)> {
        let (blocks, shard, entry) = self.cache.as_ref()?;
        Some((blocks.upgrade()?, (*shard, *entry, block)))
    }

    /// Batch missing blocks by backing file. Cache eviction simply falls back to a normal read.
    pub(crate) fn warm_windows<'a>(
        windows: impl Iterator<Item = (&'a Self, usize, Range<u64>)>,
    ) -> Result<(), IndexError> {
        let mut pending = Vec::new();
        for (packed, contig, range) in windows {
            let Some((file, offset)) = &packed.network else {
                continue;
            };
            let start = packed.contig_range(contig)?.start;
            let absolute = start + range.start..start + range.end;
            if packed.table.runs_in(absolute.clone()).next().is_some() {
                continue;
            }
            packed.check_header()?;
            if packed.is_compressed() {
                continue;
            }
            let local = packed.local_span(contig, start, range);
            let Some(stored) = local.and_then(|local| packed.stored_range(local)) else {
                continue;
            };
            for at in (stored.start..stored.end).step_by(BLOCK_BYTES as usize) {
                let Some((cache, key)) = packed.cached(at) else {
                    break;
                };
                if !cache.bases.contains(&key) {
                    pending.push(ColdBlock {
                        file,
                        at: offset + at,
                        len: BLOCK_BYTES.min(stored.end - at),
                        packed,
                        key,
                    });
                    if pending.len() == 256 {
                        read_cold(&mut pending)?;
                        pending.clear();
                    }
                }
            }
        }
        read_cold(&mut pending)
    }

    /// Borrow complete mapped blocks, including checksums, and the window's offset in them.
    /// Mapped blocks still need verification before their bases can be trusted.
    pub(crate) fn with_packed<T>(
        &self,
        contig: usize,
        range: Range<u64>,
        mut visit: impl FnMut(u64, PackedSpan<'_>) -> T,
    ) -> Option<T> {
        let bounds = self.contig_range(contig).ok()?;
        if range.is_empty() || range.end > bounds.end - bounds.start {
            return None;
        }
        let absolute = bounds.start + range.start..bounds.start + range.end;
        if self.table.runs_in(absolute.clone()).next().is_some() {
            return None;
        }
        let absolute = match self.local_span(contig, bounds.start, range) {
            Some(local) => local,
            None => {
                let mut bases = Vec::new();
                self.read_bases(absolute, &mut bases).ok()?;
                return Some(visit(0, PackedSpan::Cached(packed_blocks(&bases))));
            }
        };
        if let Some(member) = &self.cluster {
            // Only lend already-cached whole blocks; never rebuild a cold entry for one hash.
            if let Some(whole) = member.cluster.cached_whole(member.local) {
                let frame = 4 * BLOCK_DATA;
                let (first, last) = (absolute.start / frame, (absolute.end - 1) / frame);
                let blocks = whole.get(first as usize..=last as usize)?.to_vec();
                return Some(visit(absolute.start % frame, PackedSpan::Cached(blocks)));
            }
            let mut bases = Vec::new();
            self.read_bases(absolute, &mut bases).ok()?;
            return Some(visit(0, PackedSpan::Cached(packed_blocks(&bases))));
        }
        self.check_header().ok()?;
        if self.is_compressed() {
            let mut bases = Vec::new();
            self.read_frames(absolute, &mut bases).ok()?;
            return Some(visit(0, PackedSpan::Cached(packed_blocks(&bases))));
        }
        let stored = self.stored_range(absolute.clone())?;
        let offset = absolute.start % (4 * BLOCK_DATA);
        if self.cache.is_some() || !self.windows.is_empty() {
            let mut blocks = Vec::new();
            for at in (stored.start..stored.end).step_by(BLOCK_BYTES as usize) {
                let block = self.windows.get(&at).cloned().or_else(|| {
                    let (cache, key) = self.cached(at)?;
                    cache.bases.get(&key).map(|data| data.value().clone())
                })?;
                blocks.push(block);
            }
            return Some(visit(offset, PackedSpan::Cached(blocks)));
        }
        if use_mmap(self.source.as_ref()) {
            let mut result = None;
            self.source
                .with_mapped(stored.start, stored.end - stored.start, &mut |bytes| {
                    result = Some(visit(offset, PackedSpan::Mapped(bytes)));
                });
            if let Some(res) = result {
                return Some(res);
            }
        }
        let len = usize::try_from(stored.end - stored.start).ok()?;
        let mut buf = vec![0u8; len];
        self.source.read_exact_at(stored.start, &mut buf).ok()?;
        self.verify_stored(stored.start, &buf).ok()?;
        let blocks: Vec<TileBytes> = buf
            .chunks(BLOCK_BYTES as usize)
            .map(TileBytes::from)
            .collect();
        Some(visit(offset, PackedSpan::Cached(blocks)))
    }

    /// Lends the clean 2-bit bases `range` (contig coordinates) to `visit` from checked frames
    /// that are resident or mapped, never reading or rebuilding; `None` when that is not possible
    /// or the window holds an ambiguity run. A damaged mapped frame is an error, never `None`.
    pub(crate) fn visit_clean_packed<T>(
        &self,
        contig: usize,
        range: Range<u64>,
        visit: impl FnOnce(CleanPackedView<'_>) -> T,
    ) -> Result<Option<T>, IndexError> {
        let Ok(bounds) = self.contig_range(contig) else {
            return Ok(None);
        };
        if range.is_empty() || range.end > bounds.end - bounds.start {
            return Ok(None);
        }
        let absolute = bounds.start + range.start..bounds.start + range.end;
        if self.table.runs_in(absolute.clone()).next().is_some() {
            return Ok(None);
        }
        if let Some(member) = &self.cluster {
            if let Some(whole) = member.cluster.cached_whole(member.local) {
                let frame = 4 * BLOCK_DATA;
                let (first, last) = (absolute.start / frame, (absolute.end - 1) / frame);
                if let Some(slice) = whole.get(first as usize..=last as usize) {
                    let blocks = slice.iter().map(|block| &block[..]);
                    let off = (absolute.start % frame) as usize;
                    let len = (absolute.end - absolute.start) as usize;
                    return Ok(Some(lend_frames(blocks, (off, len), visit)));
                }
            }
            return Ok(None);
        }
        let Some(absolute) = self.local_span(contig, bounds.start, range) else {
            return Ok(None);
        };
        self.check_header()?;
        if self.is_compressed() {
            let first_sb = (absolute.start / SUB_BASES) as usize;
            let last_sb = ((absolute.end - 1) / SUB_BASES) as usize;
            let count = last_sb - first_sb + 1;
            let can_decode = self.decoded.is_some()
                && count <= 4
                && self.source.read_cost_at(0, self.source.size()) == ReadCost::Local;
            if count <= 4 {
                let mut held: [Option<TileBytes>; 4] = Default::default();
                let mut stack = [[0u8; SUB_PACKED]; 4];
                let mut stack_lens = [0usize; 4];
                for i in 0..count {
                    let sb = first_sb + i;
                    if let Some(data) = self.cached_super(sb) {
                        held[i] = Some(data);
                    } else if can_decode {
                        let used = self.decode_super_into(sb, &mut stack[i])?;
                        stack_lens[i] = used;
                        if let Some((decoded, shard, entry)) = &self.decoded
                            && (decoded.touch_super(*shard, *entry, sb) || decoded.is_cold_empty())
                        {
                            let data: TileBytes = TileBytes::from(&stack[i][..used]);
                            self.keep_super(sb, &data);
                        }
                    } else {
                        return Ok(None);
                    }
                }
                let mut chunks: [&[u8]; 4] = [&[]; 4];
                for i in 0..count {
                    chunks[i] = match &held[i] {
                        Some(data) => &data[..],
                        None => &stack[i][..stack_lens[i]],
                    };
                }
                return Ok(Some(visit(CleanPackedView {
                    first_base_offset: (absolute.start % SUB_BASES) as usize,
                    len: (absolute.end - absolute.start) as usize,
                    chunks: &chunks[..count],
                })));
            }
            let Some(held) = (first_sb..=last_sb)
                .map(|sb| self.cached_super(sb))
                .collect::<Option<Vec<_>>>()
            else {
                return Ok(None);
            };
            let chunks: Vec<&[u8]> = held.iter().map(|b| &b[..]).collect();
            return Ok(Some(visit(CleanPackedView {
                first_base_offset: (absolute.start % SUB_BASES) as usize,
                len: (absolute.end - absolute.start) as usize,
                chunks: &chunks,
            })));
        }
        let Some(stored) = self.stored_range(absolute.clone()) else {
            return Ok(None);
        };
        let first = (absolute.start % (4 * BLOCK_DATA)) as usize;
        let length = (absolute.end - absolute.start) as usize;
        let frames = (stored.start..stored.end).step_by(BLOCK_BYTES as usize);
        let count = (stored.end - stored.start).div_ceil(BLOCK_BYTES) as usize;
        let bases_at = self.bases_at();
        let resident = |at: u64| {
            (self.windows.get(&at).cloned())
                .or_else(|| {
                    let (cache, key) = self.cached(at)?;
                    cache.bases.get(&key).map(|data| data.value().clone())
                })
                .or_else(|| {
                    let (decoded, shard, entry) = self.decoded.as_ref()?;
                    let frame = usize::try_from((at - bases_at) / BLOCK_BYTES).ok()?;
                    decoded.get_super(*shard, *entry, frame)
                })
        };
        let mut visit = Some(visit);
        if count <= VIEW_FRAMES {
            let mut held: [Option<TileBytes>; VIEW_FRAMES] = Default::default();
            for (slot, at) in held.iter_mut().zip(frames.clone()) {
                *slot = resident(at);
            }
            let held = &held[..count];
            if let Some(visit) = visit.take_if(|_| held.iter().all(Option::is_some)) {
                let blocks = held
                    .iter()
                    .map(|block| block.as_deref().unwrap_or_default());
                return Ok(Some(lend_frames(blocks, (first, length), visit)));
            }
        } else if let Some(held) = frames.clone().map(resident).collect::<Option<Vec<_>>>()
            && let Some(visit) = visit.take()
        {
            let blocks = held.iter().map(|block| &block[..]);
            return Ok(Some(lend_frames(blocks, (first, length), visit)));
        }
        let length_bytes = stored.end - stored.start;
        if use_mmap(self.source.as_ref()) {
            let mut lent = None;
            self.source
                .with_mapped(stored.start, length_bytes, &mut |bytes| {
                    let checked = self.verify_stored(stored.start, bytes);
                    lent = Some(checked.map(|()| {
                        let visit = visit.take()?;
                        let blocks = bytes.chunks(BLOCK_BYTES as usize);
                        Some(lend_frames(blocks, (first, length), visit))
                    }));
                });
            if let Some(res) = lent {
                return res;
            }
        }
        if self.source.read_cost_at(stored.start, length_bytes) != ReadCost::Local {
            return Ok(None);
        }
        with_bytes(self.source.as_ref(), stored.clone(), &[], |bytes| {
            self.verify_stored(stored.start, bytes)?;
            if let Some((decoded, shard, entry)) = &self.decoded
                && count <= VIEW_FRAMES
            {
                let first_frame = ((stored.start - bases_at) / BLOCK_BYTES) as usize;
                for (i, block) in bytes.chunks(BLOCK_BYTES as usize).enumerate() {
                    let frame = first_frame + i;
                    if decoded.touch_super(*shard, *entry, frame) {
                        decoded.put_super(*shard, *entry, frame, TileBytes::from(block));
                    }
                }
            }
            let Some(visit) = visit.take() else {
                return Ok(None);
            };
            let blocks = bytes.chunks(BLOCK_BYTES as usize);
            Ok(Some(lend_frames(blocks, (first, length), visit)))
        })
    }

    /// Lends the clean 2-bit bases `range` (contig coordinates) of a contig in a cluster or an
    /// open slot pack when they copy contiguous reference tiles forward without a change; `None`
    /// else, also on any failure there, which the read of the window then reports as before.
    #[cfg(test)]
    pub(crate) fn visit_copied<T>(
        &self,
        contig: usize,
        range: Range<u64>,
        visit: impl FnOnce(CleanPackedView<'_>) -> T,
    ) -> Option<T> {
        let mut visit = Some(visit);
        self.visit_copied_oriented(contig, range, |view, reverse| {
            if reverse {
                return None;
            }
            visit.take().map(|f| f(view))
        })
        .flatten()
    }

    /// Lends the clean 2-bit bases `range` (contig coordinates) of a contig in a cluster or an
    /// open slot pack when they copy contiguous reference tiles on either strand without a change,
    /// passing `(view, reverse)` to `visit`; `None` otherwise or on any failure.
    pub(crate) fn visit_copied_oriented<T>(
        &self,
        contig: usize,
        range: Range<u64>,
        visit: impl FnOnce(CleanPackedView<'_>, bool) -> T,
    ) -> Option<T> {
        let bounds = self.contig_range(contig).ok()?;
        if range.is_empty() || range.end > bounds.end - bounds.start {
            return None;
        }
        let absolute = bounds.start + range.start..bounds.start + range.end;
        if self.table.runs_in(absolute.clone()).next().is_some() {
            return None;
        }
        if let Some(member) = &self.cluster {
            return member
                .cluster
                .lend_copy_oriented(member.local, absolute, None, visit)
                .ok()?;
        }
        let (pack, slot) = self
            .mixed
            .as_ref()?
            .open_slot(contig, bounds.end - bounds.start)?;
        pack.lend_copy_oriented(slot, range, None, visit).ok()?
    }

    /// Lends clean 2-bit bases `range` (contig coordinates) of a pure-literal cluster or slot-pack
    /// window directly from mapped raw or cached literal tiles; `None` if ambiguous or unavailable.
    pub(crate) fn visit_literal<T>(
        &self,
        contig: usize,
        range: Range<u64>,
        visit: impl FnOnce(CleanPackedView<'_>) -> T,
    ) -> Option<T> {
        let bounds = self.contig_range(contig).ok()?;
        if range.is_empty() || range.end > bounds.end - bounds.start {
            return None;
        }
        let absolute = bounds.start + range.start..bounds.start + range.end;
        if self.table.runs_in(absolute.clone()).next().is_some() {
            return None;
        }
        if let Some(member) = &self.cluster {
            return member
                .cluster
                .lend_literal(member.place(), absolute, visit)
                .ok()?;
        }
        let (pack, slot) = self
            .mixed
            .as_ref()?
            .open_slot(contig, bounds.end - bounds.start)?;
        pack.lend_literal((slot, None), range, visit).ok()?
    }

    /// Lends an already-resolved reference `range` (with strand `reverse`) of `cluster` from
    /// local raw mmap or decoded cache without re-checking slices or allocating; `None` if not
    /// raw/cached or if `cluster` mismatches.
    pub(crate) fn visit_known_span<T>(
        &self,
        contig: usize,
        cluster: u64,
        reverse: bool,
        range: Range<u64>,
        visit: impl FnOnce(CleanPackedView<'_>, bool) -> T,
    ) -> Option<T> {
        let pack = match (&self.cluster, &self.mixed) {
            (Some(member), _) => member.cluster.clone(),
            (None, Some(mixed)) => {
                let bounds = self.contig_range(contig).ok()?;
                mixed.open_slot(contig, bounds.end - bounds.start)?.0
            }
            (None, None) => return None,
        };
        if pack.id() != cluster {
            return None;
        }
        let span = super::delta::ExactSpan {
            reverse,
            start: range.start,
            end: range.end,
        };
        pack.lend_span(span, visit).ok()?
    }

    /// Where windows `spans` (contig coordinates) of a contig copy the shared reference of its
    /// cluster without a change, found without reading bases: equal keys hold equal bases.
    /// `None` for a packed entry and when any window differs.
    pub(crate) fn exact_key(&self, contig: usize, spans: &[Range<u64>]) -> Option<ExactKey> {
        if let Some(mixed) = &self.mixed {
            return self.exact_slot_key(mixed, contig, spans);
        }
        let member = self.cluster.as_ref()?;
        let start = self.contig_range(contig).ok()?.start;
        let copies = (spans.iter())
            .map(|span| {
                let range = start + span.start..start + span.end;
                member
                    .cluster
                    .exact_span(member.local, range)
                    .ok()
                    .flatten()
            })
            .collect::<Option<Vec<_>>>()?;
        let cluster = member.cluster.id();
        Some(ExactKey { cluster, copies })
    }

    /// Replaces `found` with what window `range` of a contig of a local cluster member copies of
    /// the reference, and gives the cluster. `None` for any other entry, the representative and a
    /// window with an ambiguity run.
    pub(crate) fn copy_runs(
        &self,
        contig: usize,
        range: &Range<u64>,
        found: &mut CopyRuns,
    ) -> Option<&ClusterSequence> {
        let member = self.cluster.as_ref()?;
        let bounds = self.contig_range(contig).ok()?;
        let absolute = bounds.start + range.start..bounds.start + range.end;
        if absolute.end > bounds.end || self.table.runs_in(absolute.clone()).next().is_some() {
            return None;
        }
        (member.cluster.copy_runs(member.place(), &absolute, found)).map(|()| &*member.cluster)
    }

    /// Whether the bases of `contig` lie in a cluster or a slot pack, which lend only copies.
    pub(crate) fn in_pack(&self, contig: usize) -> bool {
        let slotted = |mixed: &Arc<MixedSample>| mixed.placement.slot(contig).is_some();
        self.cluster.is_some() || self.mixed.as_ref().is_some_and(slotted)
    }

    /// Warms whole-entry 2-bit blocks for a hot small clustered entry on its 2nd+ touch.
    pub(crate) fn warm_whole(&self) -> bool {
        self.cluster
            .as_ref()
            .is_some_and(|member| member.cluster.warm_whole(member.local))
    }

    /// Whether whole-entry 2-bit blocks for this clustered entry are cached in RAM.
    pub(crate) fn has_whole(&self) -> bool {
        self.cluster
            .as_ref()
            .is_some_and(|member| member.cluster.cached_whole(member.local).is_some())
    }

    /// As `exact_key`, from local or decoded bytes of a cluster or pack that is open already:
    /// `None` when finding it would read anything else, or open a pack.
    pub(crate) fn resident_key(&self, contig: usize, spans: &[Range<u64>]) -> Option<ExactKey> {
        let bounds = self.contig_range(contig).ok()?;
        let ambiguous = |span: &Range<u64>| {
            let absolute = bounds.start + span.start..bounds.start + span.end;
            self.table.runs_in(absolute).next().is_some()
        };
        if spans.iter().any(ambiguous) {
            return None;
        }
        let (pack, slot, start) = match (&self.cluster, &self.mixed) {
            (Some(member), _) => (member.cluster.clone(), member.place(), bounds.start),
            (None, Some(mixed)) => {
                let (pack, slot) = mixed.open_slot(contig, bounds.end - bounds.start)?;
                (pack, (slot, None), 0)
            }
            (None, None) => return None,
        };
        let copies = (spans.iter())
            .map(|span| pack.resident_span(slot, start + span.start..start + span.end))
            .collect::<Option<Vec<_>>>()?;
        let cluster = pack.id();
        Some(ExactKey { cluster, copies })
    }

    /// Reference tile geometry and packed 2-bit bytes for an already-open cluster or slot pack
    /// holding `contig`: `(cluster_id, tile_width, tile_bases, packed_bytes)`.
    #[allow(dead_code)]
    pub(crate) fn rep_tile_of(
        &self,
        contig: usize,
        tile: usize,
    ) -> Option<(u64, u64, usize, TileBytes)> {
        let pack = match (&self.cluster, &self.mixed) {
            (Some(member), _) => member.cluster.clone(),
            (None, Some(mixed)) => {
                let bounds = self.contig_range(contig).ok()?;
                mixed.open_slot(contig, bounds.end - bounds.start)?.0
            }
            (None, None) => return None,
        };
        let width = pack.tile_bases_const();
        let total = pack.reference_bases();
        let start = (tile as u64).checked_mul(width)?;
        if start >= total {
            return None;
        }
        let bases = (total - start).min(width) as usize;
        let bytes = pack.rep_tile_packed(tile).ok()?;
        Some((pack.id(), width, bases, bytes))
    }

    /// Configured reference tile width for an already-open cluster or slot pack holding `contig`.
    #[allow(dead_code)]
    pub(crate) fn rep_tile_width(&self, contig: usize) -> Option<(u64, u64)> {
        let pack = match (&self.cluster, &self.mixed) {
            (Some(member), _) => member.cluster.clone(),
            (None, Some(mixed)) => {
                let bounds = self.contig_range(contig).ok()?;
                mixed.open_slot(contig, bounds.end - bounds.start)?.0
            }
            (None, None) => return None,
        };
        Some((pack.id(), pack.tile_bases_const()))
    }

    /// Slice-free certificate for `range` of `contig`: `(cluster_id, tiles, count)` with 1 to 4
    /// consecutive reference tiles, only when no ambiguity run overlaps it, all its rows are exact
    /// and the boundaries between them seamless.
    pub(crate) fn certified_tiles(
        &self,
        contig: usize,
        range: &Range<u64>,
    ) -> Option<(u64, [usize; 4], usize)> {
        let bounds = self.contig_range(contig).ok()?;
        if range.is_empty() || range.end > bounds.end - bounds.start {
            return None;
        }
        let absolute = bounds.start + range.start..bounds.start + range.end;
        if self.table.runs_in(absolute.clone()).next().is_some() {
            return None;
        }
        if let Some(member) = &self.cluster {
            return member.cluster.certified_tiles(member.place(), absolute);
        }
        let (pack, slot) = self
            .mixed
            .as_ref()?
            .open_slot(contig, bounds.end - bounds.start)?;
        pack.certified_tiles((slot, None), range.clone())
    }

    /// The exact key of windows of a clustered contig of a mixed sample: each window must copy
    /// the pack reference without a change and hold no ambiguity run of the sample.
    fn exact_slot_key(
        &self,
        mixed: &MixedSample,
        contig: usize,
        spans: &[Range<u64>],
    ) -> Option<ExactKey> {
        let bounds = self.contig_range(contig).ok()?;
        let ambiguous = |span: &Range<u64>| {
            let absolute = bounds.start + span.start..bounds.start + span.end;
            self.table.runs_in(absolute).next().is_some()
        };
        if spans.iter().any(ambiguous) {
            return None;
        }
        let (pack, slot) = mixed.slot_of(contig, bounds.end - bounds.start).ok()??;
        let copies = (spans.iter())
            .map(|span| pack.exact_slot_span(slot, span.clone()).ok().flatten())
            .collect::<Option<Vec<_>>>()?;
        let cluster = pack.id();
        Some(ExactKey { cluster, copies })
    }

    /// Replaces `out` with bases `range` of a contig (contig coordinates) as upper case ASCII.
    pub fn read(
        &self,
        contig: usize,
        range: Range<u64>,
        out: &mut Vec<u8>,
    ) -> Result<(), IndexError> {
        let bounds = self.contig_range(contig)?;
        if range.start > range.end || range.end > bounds.end - bounds.start {
            return Err(IndexError::Input(format!(
                "bases {range:?} lie outside contig {contig}"
            )));
        }
        let absolute = bounds.start + range.start..bounds.start + range.end;
        let Some(mixed) = self.mixed.as_ref().filter(|_| self.cluster.is_none()) else {
            return self.read_bases(absolute, out);
        };
        // One contig of a mixed sample reads its slot or its frames straight into `out`.
        out.clear();
        self.check_header()?;
        self.read_contig(mixed, contig, bounds.end - bounds.start, range, out)?;
        self.overlay_runs(absolute, out);
        Ok(())
    }

    /// Replaces `out` with the clean bases `inner` (contig coordinates) of `contig` of a mixed
    /// sample, which holds `length` bases: from its slot, or from its own frames.
    fn read_contig(
        &self,
        mixed: &MixedSample,
        contig: usize,
        length: u64,
        inner: Range<u64>,
        out: &mut Vec<u8>,
    ) -> Result<(), IndexError> {
        if let Some((pack, slot)) = mixed.slot_of(contig, length)? {
            return pack.read_slot_lits((slot, None), inner, self.lits.get().map(Arc::as_ref), out);
        }
        let start = mixed.placement.local_start(&self.table, contig)?;
        self.read_frames(start + inner.start..start + inner.end, out)?;
        if out.len() as u64 != inner.end - inner.start {
            return Err(IndexError::format("mixed sample bases"));
        }
        Ok(())
    }

    /// Writes the runs of other bytes that overlap bases `range` (entry coordinates) over `out`,
    /// which holds the clean bases of the range.
    fn overlay_runs(&self, range: Range<u64>, out: &mut [u8]) {
        for run in self.table.runs_in(range.clone()) {
            let from = run.start.max(range.start) - range.start;
            let to = (run.start + u64::from(run.length)).min(range.end) - range.start;
            out[from as usize..to as usize].fill(run.byte);
        }
    }

    /// Replaces `out` with bases `range` in entry coordinates. Every block read is checked
    /// against its CRC-32.
    pub fn read_bases(&self, range: Range<u64>, out: &mut Vec<u8>) -> Result<(), IndexError> {
        out.clear();
        if range.start > range.end || range.end > self.bases() {
            return Err(IndexError::Input(format!(
                "bases {range:?} lie outside the entry"
            )));
        }
        if let Some(member) = &self.cluster {
            return member.read(range, self.lits.get().map(Arc::as_ref), out);
        }
        self.check_header()?;
        match &self.mixed {
            Some(mixed) => self.read_mixed(mixed, range.clone(), out)?,
            None => self.read_frames(range.clone(), out)?,
        }
        self.overlay_runs(range, out);
        Ok(())
    }

    /// Appends the clean bases `range` of the frames (frame coordinates).
    fn read_frames(&self, range: Range<u64>, out: &mut Vec<u8>) -> Result<(), IndexError> {
        if range.is_empty() {
            return Ok(());
        }
        if self.is_compressed() {
            return self.read_super_range(range, out);
        }
        let Some(stored) = self.stored_range(range.clone()) else {
            return Ok(());
        };
        if self.windows.is_empty() && self.cache.is_none() {
            return unpack_stored(self, stored, self.bases_at(), range, out);
        }
        let loaded = self
            .windows
            .is_empty()
            .then(|| self.read_blocks(std::iter::once(stored.clone())))
            .transpose()?;
        let source = loaded.as_ref().unwrap_or(&self.windows);
        out.reserve((range.end - range.start) as usize);
        for at in (stored.start..stored.end).step_by(BLOCK_BYTES as usize) {
            let block = source
                .get(&at)
                .ok_or_else(|| IndexError::format("packed bases"))?;
            unpack_stored_bytes(block, at, self.bases_at(), &range, out);
        }
        Ok(())
    }

    pub(super) fn is_compressed(&self) -> bool {
        self.names
            .get()
            .is_some_and(|names| names.base_bytes.is_some())
    }

    fn super_slot(&self) -> &OnceLock<Arc<SuperIndex>> {
        match &self.super_index {
            Some(shared) => shared.as_ref(),
            None => &self.local_super,
        }
    }

    fn load_super(&self) -> Result<&Arc<SuperIndex>, IndexError> {
        let slot = self.super_slot();
        if let Some(index) = slot.get() {
            return Ok(index);
        }
        let wrong = || IndexError::format("packed sequence layout");
        let base_bytes = self
            .names
            .get()
            .and_then(|n| n.base_bytes)
            .ok_or_else(wrong)?;
        let bases_at = self.bases_at();
        if base_bytes < 16 {
            return Err(wrong());
        }
        let hdr_len = with_bytes(self.source.as_ref(), bases_at..bases_at + 4, &[], |b| {
            u32_at(b, 0).map(u64::from).ok_or_else(wrong)
        })?;
        if hdr_len < 16 || hdr_len > base_bytes || hdr_len > 16 << 20 {
            return Err(wrong());
        }
        let index = with_bytes(
            self.source.as_ref(),
            bases_at..bases_at + hdr_len,
            &[],
            |hdr| {
                let (body, crc) = hdr.split_at(hdr.len() - 4);
                if u32_at(crc, 0) != Some(crc32fast::hash(body)) {
                    return Err(IndexError::Checksum("packed bases".into()));
                }
                let blocks = u32_at(body, 4).ok_or_else(wrong)? as usize;
                let model_len = u32_at(body, 8).ok_or_else(wrong)? as usize;
                let expected = self.frame_bases().div_ceil(SUB_BASES) as usize;
                let lengths_at = 12usize.checked_add(model_len).ok_or_else(wrong)?;
                let lengths_end = lengths_at
                    .checked_add(blocks.checked_mul(4).ok_or_else(wrong)?)
                    .ok_or_else(wrong)?;
                if blocks != expected || lengths_end != body.len() {
                    return Err(wrong());
                }
                let raw_model = zstd_decompress(&body[12..lengths_at], 1 + 3 * 1024)?;
                let (model, used) = MarkovModel::from_bytes(&raw_model)?;
                if used != raw_model.len() {
                    return Err(wrong());
                }
                let mut offsets = Vec::with_capacity(blocks + 1);
                let mut cursor = hdr_len;
                offsets.push(cursor);
                for sb in 0..blocks {
                    let len = u32_at(body, lengths_at + 4 * sb).ok_or_else(wrong)?;
                    if len == 0 {
                        return Err(wrong());
                    }
                    cursor = cursor.checked_add(u64::from(len)).ok_or_else(wrong)?;
                    offsets.push(cursor);
                }
                if cursor != base_bytes {
                    return Err(wrong());
                }
                Ok(Arc::new(SuperIndex { model, offsets }))
            },
        )?;
        Ok(slot.get_or_init(|| index))
    }

    fn super_bases(&self, sb: usize) -> usize {
        let first = sb as u64 * SUB_BASES;
        (self.frame_bases() - first).min(SUB_BASES) as usize
    }

    fn cached_super(&self, sb: usize) -> Option<TileBytes> {
        let key_off = (sb as u64) | SUPER_KEY;
        if let Some(data) = self.windows.get(&key_off) {
            return Some(data.clone());
        }
        if let Some((cache, key)) = self.cached(key_off)
            && let Some(data) = cache.bases.get(&key)
        {
            return Some(data.value().clone());
        }
        if let Some((decoded, shard, entry)) = &self.decoded {
            return decoded.get_super(*shard, *entry, sb);
        }
        None
    }

    fn keep_super(&self, sb: usize, data: &TileBytes) {
        let key_off = (sb as u64) | SUPER_KEY;
        if let Some((cache, key)) = self.cached(key_off) {
            cache.bases.insert(key, data.clone());
        }
        if let Some((decoded, shard, entry)) = &self.decoded {
            decoded.put_super(*shard, *entry, sb, data.clone());
        }
    }

    fn decode_super_into(&self, sb: usize, out: &mut [u8]) -> Result<usize, IndexError> {
        let index = self.load_super()?;
        let bases_at = self.bases_at();
        let span = bases_at + index.offsets[sb]..bases_at + index.offsets[sb + 1];
        let sb_bases = self.super_bases(sb);
        with_bytes(self.source.as_ref(), span, &[], |bytes| {
            decode_tile_into(bytes, sb_bases, Some(&index.model), out)
        })
    }

    fn decode_super_one(&self, sb: usize) -> Result<TileBytes, IndexError> {
        let mut buf = [0u8; SUB_PACKED];
        let used = self.decode_super_into(sb, &mut buf)?;
        let data: TileBytes = TileBytes::from(&buf[..used]);
        self.keep_super(sb, &data);
        Ok(data)
    }

    fn read_super_blocks(
        &self,
        sbs: impl Iterator<Item = usize>,
    ) -> Result<BTreeMap<u64, TileBytes>, IndexError> {
        let index = self.load_super()?;
        let bases_at = self.bases_at();
        let mut found = BTreeMap::new();
        let mut missing = Vec::new();
        for sb in sbs {
            let key_off = (sb as u64) | SUPER_KEY;
            if let Some(data) = self.cached_super(sb) {
                found.insert(key_off, data);
                continue;
            }
            missing.push(sb);
        }
        if missing.is_empty() {
            return Ok(found);
        }
        let ranges: Vec<Range<u64>> = missing
            .iter()
            .map(|&sb| bases_at + index.offsets[sb]..bases_at + index.offsets[sb + 1])
            .collect();
        let buffers = self.read_ranges(ranges.into_iter(), false)?;
        for (sb, bytes) in missing.into_iter().zip(buffers) {
            let decoded = decode_tile_model(&bytes, self.super_bases(sb), Some(&index.model))?;
            let data: TileBytes = TileBytes::from(decoded.as_ref());
            self.keep_super(sb, &data);
            found.insert((sb as u64) | SUPER_KEY, data);
        }
        Ok(found)
    }

    fn read_super_range(&self, range: Range<u64>, out: &mut Vec<u8>) -> Result<(), IndexError> {
        let first = (range.start / SUB_BASES) as usize;
        let last = ((range.end - 1) / SUB_BASES) as usize;
        out.reserve((range.end - range.start) as usize);
        if first == last {
            let sb_start = first as u64 * SUB_BASES;
            if let Some(packed) = self.cached_super(first) {
                unpack_2bit_slice(
                    &packed,
                    0,
                    range.start - sb_start..range.end - sb_start,
                    out,
                );
                return Ok(());
            }
            if self.windows.is_empty() && self.cache.is_none() && self.decoded.is_none() {
                let mut buf = [0u8; SUB_PACKED];
                let used = self.decode_super_into(first, &mut buf)?;
                unpack_2bit_slice(
                    &buf[..used],
                    0,
                    range.start - sb_start..range.end - sb_start,
                    out,
                );
                return Ok(());
            }
            let packed = self.decode_super_one(first)?;
            unpack_2bit_slice(
                &packed,
                0,
                range.start - sb_start..range.end - sb_start,
                out,
            );
            return Ok(());
        }
        let blocks = self.read_super_blocks(first..=last)?;
        for sb in first..=last {
            let key_off = (sb as u64) | SUPER_KEY;
            let packed = blocks
                .get(&key_off)
                .ok_or_else(|| IndexError::format("packed bases"))?;
            let sb_start = sb as u64 * SUB_BASES;
            let sub_start = range.start.max(sb_start) - sb_start;
            let sub_end = range.end.min(sb_start + self.super_bases(sb) as u64) - sb_start;
            unpack_2bit_slice(packed, 0, sub_start..sub_end, out);
        }
        Ok(())
    }

    /// Appends the clean bases `range` (entry coordinates) of a mixed sample, contig by contig
    /// from its frames or the slots of its packs, in the order of its contigs.
    fn read_mixed(
        &self,
        mixed: &MixedSample,
        range: Range<u64>,
        out: &mut Vec<u8>,
    ) -> Result<(), IndexError> {
        let mut parts = Vec::new();
        (self.table).contigs_overlapping(range.clone(), |contig, bounds| {
            parts.push((contig as usize, bounds));
        })?;
        out.reserve((range.end - range.start) as usize);
        let (mut next_local, mut slot_bases) = (None, Vec::new());
        for (contig, bounds) in parts {
            let inner = range.start.max(bounds.start) - bounds.start
                ..range.end.min(bounds.end) - bounds.start;
            if let Some((pack, slot)) = mixed.slot_of(contig, bounds.end - bounds.start)? {
                pack.read_slot_lits(
                    (slot, None),
                    inner,
                    self.lits.get().map(Arc::as_ref),
                    &mut slot_bases,
                )?;
                out.extend_from_slice(&slot_bases);
                continue;
            }
            let start = match next_local {
                Some(start) => start,
                None => mixed.placement.local_start(&self.table, contig)?,
            };
            next_local = Some(start + (bounds.end - bounds.start));
            self.read_frames(start + inner.start..start + inner.end, out)?;
        }
        if out.len() as u64 != range.end - range.start {
            return Err(IndexError::format("mixed sample bases"));
        }
        Ok(())
    }

    /// Frame start of `contig` starting at `contig_start` (entry coordinates): `contig_start`
    /// for a packed entry, its own-frame start for a mixed sample, `None` in a slot pack.
    fn local_base(&self, contig: usize, contig_start: u64) -> Option<u64> {
        let Some(mixed) = &self.mixed else {
            return Some(contig_start);
        };
        if mixed.placement.slot(contig).is_some() {
            return None;
        }
        mixed.placement.local_start(&self.table, contig).ok()
    }

    /// Frame coordinates of bases `range` (contig coordinates) of `contig` at `contig_start`.
    fn local_span(
        &self,
        contig: usize,
        contig_start: u64,
        range: Range<u64>,
    ) -> Option<Range<u64>> {
        let base = self.local_base(contig, contig_start)?;
        Some(base + range.start..base + range.end)
    }

    fn bases_at(&self) -> u64 {
        self.names.get().map_or(0, |names| names.frames_at)
    }

    /// Bases of the frames: all bases of a packed entry, the own contigs of a mixed sample.
    fn frame_bases(&self) -> u64 {
        (self.mixed.as_ref()).map_or(self.bases(), |mixed| mixed.local_bases)
    }

    fn stored_range(&self, range: Range<u64>) -> Option<Range<u64>> {
        if self.is_compressed() {
            if range.is_empty() {
                return None;
            }
            let index = self.super_slot().get()?;
            let first = (range.start / SUB_BASES) as usize;
            let last = ((range.end - 1) / SUB_BASES) as usize;
            let start = self.bases_at().checked_add(*index.offsets.get(first)?)?;
            let end = self.bases_at().checked_add(*index.offsets.get(last + 1)?)?;
            return (start < end).then_some(start..end);
        }
        stored_range(self.frame_bases(), self.bases_at(), range)
    }

    fn names_at(&self) -> u64 {
        let base_bytes = self.names.get().map_or_else(
            || frame_bytes(self.frame_bases()),
            |n| n.stored_base_bytes(self.frame_bases()),
        );
        self.bases_at() + base_bytes
    }

    /// Standalone pieces include their metadata. Shard reads already have it.
    fn check_header(&self) -> Result<&NameBlocks, IndexError> {
        if let Some(names) = self.names.get() {
            return Ok(names);
        }
        let (table, names) = read_table_header(self.source.as_ref())?;
        if table != *self.table {
            return Err(IndexError::format("packed sequence layout"));
        }
        Ok(self.names.get_or_init(|| names))
    }

    fn read_names(
        &self,
        mut wanted: Vec<u32>,
        hint: bool,
        fetched: Option<&BTreeMap<u64, Vec<u8>>>,
    ) -> Result<BTreeMap<u32, Vec<u8>>, IndexError> {
        wanted.sort_unstable();
        wanted.dedup();
        if let Some(&last) = wanted.last() {
            self.contig_range(last as usize)?;
        }
        if let Some(member) = &self.cluster {
            let names = member.cluster.contig_names_of(member.local, &wanted)?;
            return Ok(names.into_iter().collect());
        }
        let names = self.check_header()?;
        let ends = &names.ends;
        let size = name_block(self.contig_count() as u64);
        let mut blocks: Vec<u64> = wanted.iter().map(|&c| u64::from(c) / size).collect();
        blocks.dedup();
        let names_at = self.names_at();
        let mut decoded = BTreeMap::new();
        let ranges = blocks.iter().filter_map(|&block| {
            if let Some((cache, key)) = self.cached(block)
                && let Some(names) = cache.names.get(&key)
            {
                decoded.insert(block, names.value().clone());
                return None;
            }
            let start = (block.checked_sub(1)).map_or(0, |before| ends[before as usize]);
            Some(names_at + start..names_at + ends[block as usize])
        });
        let supplied = |at| fetched.and_then(|parts| parts.get(&at)).map(Vec::as_slice);
        let read = self.read_ranges(
            ranges.filter(|range| names.inline_names.is_none() && supplied(range.start).is_none()),
            hint,
        )?;
        let mut read = read.iter();
        let mut found = BTreeMap::new();
        for block in blocks {
            let names = if let Some(names) = decoded.remove(&block) {
                names
            } else {
                let at = names_at + block.checked_sub(1).map_or(0, |i| ends[i as usize]);
                let inline = names
                    .inline_names
                    .as_ref()
                    .map(|bytes| &bytes[(at - names_at) as usize..ends[block as usize] as usize]);
                let bytes = inline
                    .or_else(|| supplied(at))
                    .or_else(|| read.next().map(Vec::as_slice))
                    .ok_or_else(|| IndexError::format("packed names"))?;
                let names: Arc<[Vec<u8>]> = self.block_names(block, size, bytes)?.into();
                if let Some((cache, key)) = self.cached(block)
                    && name_weight(&names) <= cache.names.capacity() / cache.name_shards
                {
                    cache.names.insert(key, names.clone());
                }
                names
            };
            let inside = wanted.iter().filter(|&&c| u64::from(c) / size == block);
            for &contig in inside {
                let name = &names[(u64::from(contig) - block * size) as usize];
                found.insert(contig, name.clone());
            }
        }
        Ok(found)
    }

    /// Hints can be shared across entries before this read.
    fn read_ranges(
        &self,
        ranges: impl Iterator<Item = Range<u64>>,
        hint: bool,
    ) -> Result<Vec<Vec<u8>>, IndexError> {
        let ranges: Vec<Range<u64>> = ranges.collect();
        if ranges.is_empty() {
            return Ok(Vec::new());
        }
        if hint {
            let mut hints: Vec<(u64, u64)> = ranges.iter().map(|r| (r.start, r.end)).collect();
            will_need_ranges(self.source.as_ref(), &mut hints);
        }
        let mut buffers: Vec<Vec<u8>> = ranges
            .iter()
            .map(|range| vec![0u8; (range.end - range.start) as usize])
            .collect();
        {
            let mut io_ranges: Vec<(u64, &mut [u8])> = ranges
                .iter()
                .zip(buffers.iter_mut())
                .map(|(range, buf)| (range.start, buf.as_mut_slice()))
                .collect();
            self.source.read_ranges_at(&mut io_ranges)?;
        }
        Ok(buffers)
    }

    /// Checks a name block of `size` contigs against its CRC-32, unpacks it and splits it into
    /// the names of its contigs.
    fn block_names(&self, block: u64, size: u64, bytes: &[u8]) -> Result<Vec<Vec<u8>>, IndexError> {
        let damaged = || IndexError::Checksum("packed sequence names".into());
        let (packed, crc) = bytes.split_at(bytes.len().checked_sub(4).ok_or_else(damaged)?);
        if u32_at(crc, 0) != Some(crc32fast::hash(packed)) {
            return Err(damaged());
        }
        let wrong = || IndexError::format("packed sequence names");
        let lines = match zstd::bulk::Decompressor::upper_bound(packed) {
            Some(size) if size <= 1 << 28 => zstd_decompress(packed, size).map_err(|_| wrong())?,
            _ => zstd::stream::decode_all(packed).map_err(|_| wrong())?,
        };
        let lines = lines.strip_suffix(b"\n").ok_or_else(wrong)?;
        let names: Vec<Vec<u8>> = lines.split(|b| *b == b'\n').map(<[u8]>::to_vec).collect();
        let count = (self.contig_count() as u64 - block * size).min(size);
        if names.len() as u64 != count || !names.iter().all(|name| valid_name(name)) {
            return Err(wrong());
        }
        Ok(names)
    }
}

type BlockKey = (u64, u32, u64);

pub(super) struct Blocks {
    bases: foyer::Cache<BlockKey, TileBytes>,
    names: foyer::Cache<BlockKey, Arc<[Vec<u8>]>>,
    name_shards: usize,
}

impl Blocks {
    pub(super) fn contains(&self, key: (u64, u32, u64)) -> bool {
        self.bases.contains(&key)
    }

    pub(super) fn keep(&self, key: (u64, u32, u64), data: &[u8]) {
        if verify_blocks(data).is_ok() {
            self.bases.insert(key, TileBytes::from(data));
        }
    }

    pub(super) fn new(bytes: usize) -> Self {
        let names = bytes / 5;
        let name_shards = if names >= 1 << 20 { 8 } else { 1 };
        Self {
            bases: foyer::CacheBuilder::new(bytes - names)
                .with_shards(if bytes - names >= 1 << 20 { 16 } else { 1 })
                .with_eviction_config(foyer::SieveConfig {})
                .with_weighter(|_: &BlockKey, data: &TileBytes| data.len() + 64)
                .build(),
            names: foyer::CacheBuilder::new(names)
                .with_shards(name_shards)
                .with_eviction_config(foyer::SieveConfig {})
                .with_weighter(|_: &BlockKey, data: &Arc<[Vec<u8>]>| name_weight(data))
                .build(),
            name_shards,
        }
    }

    #[cfg(test)]
    pub(super) fn usage(&self) -> usize {
        self.bases.usage() + self.names.usage()
    }
}

fn name_weight(names: &[Vec<u8>]) -> usize {
    64 + std::mem::size_of_val(names) + names.iter().map(Vec::capacity).sum::<usize>()
}

/// Frames a borrowed view lends from the stack, about 260,000 bases; longer windows allocate.
const VIEW_FRAMES: usize = 16;

/// Clean 2-bit bases of one window, borrowed from checked frames for one callback: the first
/// base's offset in the first chunk, the bases, and each touched frame without its CRC-32.
pub(crate) struct CleanPackedView<'a> {
    pub first_base_offset: usize,
    pub len: usize,
    pub chunks: &'a [&'a [u8]],
}

/// Calls `visit` with the view of `blocks`, whole stored frames with their CRC-32, from the stack
/// when they are few.
fn lend_frames<'a, T>(
    blocks: impl ExactSizeIterator<Item = &'a [u8]>,
    (first, length): (usize, usize),
    visit: impl FnOnce(CleanPackedView<'_>) -> T,
) -> T {
    let count = blocks.len();
    let payload = |block: &'a [u8]| &block[..block.len().saturating_sub(4)];
    let view = |chunks| CleanPackedView {
        first_base_offset: first,
        len: length,
        chunks,
    };
    if count <= VIEW_FRAMES {
        let mut chunks: [&[u8]; VIEW_FRAMES] = [&[]; VIEW_FRAMES];
        for (slot, block) in chunks.iter_mut().zip(blocks) {
            *slot = payload(block);
        }
        return visit(view(&chunks[..count]));
    }
    let chunks: Vec<&[u8]> = blocks.map(payload).collect();
    visit(view(&chunks))
}

#[derive(PartialEq, Eq, Hash)]
pub(crate) enum PackedSpan<'a> {
    Mapped(&'a [u8]),
    Cached(Vec<TileBytes>),
}

impl PackedSpan<'_> {
    pub(super) fn verified(&self) -> bool {
        match self {
            Self::Mapped(bytes) => verify_blocks(bytes).is_ok(),
            Self::Cached(_) => true,
        }
    }
}

struct ColdBlock<'a> {
    file: &'a Arc<dyn ReadAt>,
    at: u64,
    len: u64,
    packed: &'a PackedSequence,
    key: BlockKey,
}

fn read_cold(blocks: &mut [ColdBlock<'_>]) -> Result<(), IndexError> {
    let identity = |block: &ColdBlock<'_>| Arc::as_ptr(block.file).cast::<()>();
    blocks.sort_unstable_by_key(|block| (identity(block), block.at));
    for group in blocks.chunk_by(|a, b| identity(a) == identity(b)) {
        let mut spans: Vec<Range<u64>> = Vec::new();
        for block in group {
            let end = block.at + block.len;
            if let Some(last) = spans.last_mut()
                && block.at <= last.end
            {
                last.end = last.end.max(end);
            } else {
                spans.push(block.at..end);
            }
        }
        let mut buffers: Vec<_> = spans
            .iter()
            .map(|r| vec![0; (r.end - r.start) as usize])
            .collect();
        let mut reads: Vec<_> = spans
            .iter()
            .zip(&mut buffers)
            .map(|(r, bytes)| (r.start, bytes.as_mut_slice()))
            .collect();
        group[0].file.read_ranges_at(&mut reads)?;
        let mut slot = 0;
        for block in group {
            while block.at >= spans[slot].end {
                slot += 1;
            }
            let start = (block.at - spans[slot].start) as usize;
            let data = &buffers[slot][start..start + block.len as usize];
            verify_blocks(data)?;
            if let Some((cache, key)) = block.packed.cached(block.key.2) {
                cache.bases.insert(key, TileBytes::from(data));
            }
        }
    }
    Ok(())
}

/// Bases packed four per byte (other bytes as A) into blocks of a packed sequence, each with its
/// CRC-32, so a cluster entry lends its windows to the same 2-bit comparisons.
pub(crate) fn packed_blocks(bases: &[u8]) -> Vec<TileBytes> {
    let mut packed = Vec::with_capacity(bases.len().div_ceil(4));
    let mut at = 0;
    #[cfg(target_arch = "x86_64")]
    if has_avx2() {
        while at + 32 <= bases.len() {
            // SAFETY: `has_avx2()` was verified above, and `at` is a multiple of four bases.
            let consumed = unsafe { pack_clean_avx2(&bases[at..], &mut packed) };
            if consumed == 0 {
                break;
            }
            at += consumed;
        }
    }
    let code = |byte: u8| base_code(byte).unwrap_or(0);
    packed.extend((bases[at..].chunks(4)).map(|quad| {
        (quad.iter().enumerate()).fold(0, |byte, (at, &b)| byte | code(b) << (2 * at))
    }));
    (packed.chunks(BLOCK_DATA as usize))
        .map(|data| [data, &crc32fast::hash(data).to_le_bytes()].concat().into())
        .collect()
}

/// Name-block directory and optional inline data from a verified record.
#[derive(Clone, Debug, Default)]
pub(crate) struct NameBlocks {
    pub(super) ends: Arc<[u64]>,
    pub(super) inline_names: Option<Arc<[u8]>>,
    frames_at: u64,
    /// Stored base-region bytes when Markov-rANS compressed; `None` for raw 4 KiB frames.
    pub(super) base_bytes: Option<u64>,
    /// The checked placement map of a mixed sample.
    pub(super) placement: Option<Arc<Placement>>,
}

impl NameBlocks {
    pub(crate) fn stored_base_bytes(&self, frame_bases: u64) -> u64 {
        self.base_bytes.unwrap_or_else(|| frame_bytes(frame_bases))
    }
}

pub(super) fn table_from_bytes(
    bytes: &[u8],
    size: u64,
    table_bytes: u64,
    frames: Option<u64>,
) -> Result<TableHeader, IndexError> {
    let wrong = || IndexError::format("packed sequence layout");
    let Some(header) = bytes.get(..HEADER_BYTES as usize) else {
        return Err(IndexError::format("packed sequence header truncated"));
    };
    if header[..16] != MAGIC || u32_at(header, 16) != Some(VERSION) {
        return Err(IndexError::format("not a packed sequence of this version"));
    }
    let [contigs, bases, names] = [24, 32, 40].map(|at| u64_at(header, at).unwrap_or(0));
    let runs_offset = u64_at(header, 64).unwrap_or(0);
    let table_at = table_start(contigs);
    let inline = if names <= INLINE_NAMES_MAX { names } else { 0 };
    let raw_inline = u32_at(header, 52).ok_or_else(wrong)?;
    let compressed = (raw_inline & COMP_FLAG) != 0;
    let table_end = table_at.checked_add(table_bytes).ok_or_else(wrong)?;
    let extra = if compressed { 8u64 } else { 0 };
    if u32_at(header, 20).map(u64::from) != Some(table_at)
        || u64_at(header, 56) != Some(table_bytes)
        || u64::from(raw_inline & !COMP_FLAG) != inline
        || table_end
            .checked_add(inline)
            .and_then(|end| end.checked_add(extra))
            != Some(bytes.len() as u64)
        || runs_offset > table_bytes
    {
        return Err(wrong());
    }
    let base_bytes = if compressed {
        let len = u64_at(bytes, (table_end + inline) as usize).ok_or_else(wrong)?;
        if len.checked_add(names - inline) != Some(size) {
            return Err(wrong());
        }
        Some(len)
    } else {
        if frame_bytes(frames.unwrap_or(bases)).checked_add(names - inline) != Some(size) {
            return Err(wrong());
        }
        None
    };
    check_meta(bytes)?;
    let name_ends: Arc<[u64]> = (HEADER_BYTES as usize..table_at as usize)
        .step_by(8)
        .map(|at| u64_at(bytes, at).unwrap_or(0))
        .collect();
    let table = ContigTable::decode(&bytes[table_at as usize..table_end as usize], runs_offset)?;
    if table.contig_count() as u64 != contigs
        || table.bases() != bases
        || !name_ends.is_sorted()
        || name_ends.last().copied().unwrap_or(0) != names
    {
        return Err(wrong());
    }
    let inline_end = (table_end + inline) as usize;
    let inline_names = (names == inline).then(|| Arc::from(&bytes[table_end as usize..inline_end]));
    Ok((
        table,
        NameBlocks {
            ends: name_ends,
            inline_names,
            frames_at: 0,
            base_bytes,
            placement: None,
        },
    ))
}

pub(crate) type TableHeader = (ContigTable, NameBlocks);

/// A standalone piece stores its base frames directly after its metadata.
pub(crate) fn read_table_header(source: &dyn ReadAt) -> Result<TableHeader, IndexError> {
    with_bytes(source, 0..HEADER_BYTES, &[], |head| {
        let start = table_start(u64_at(head, 24).unwrap_or(0));
        let table_bytes = u64_at(head, 56).unwrap_or(0);
        let raw_inline = u32_at(head, 52).unwrap_or(0);
        let inline = u64::from(raw_inline & !COMP_FLAG);
        let extra = if (raw_inline & COMP_FLAG) != 0 { 8 } else { 0 };
        let total = start
            .checked_add(table_bytes)
            .and_then(|end| end.checked_add(inline))
            .and_then(|end| end.checked_add(extra))
            .filter(|&end| end <= source.size())
            .ok_or_else(|| IndexError::format("packed sequence layout"))?;
        with_bytes(source, 0..total, head, |bytes| {
            let size = source.size() - total;
            let (table, mut names) = table_from_bytes(bytes, size, table_bytes, None)?;
            names.frames_at = total;
            Ok((table, names))
        })
    })
}

/// The manifest supplies the exact metadata range, the size of the separate base slice and,
/// for a mixed sample, the bases of its frames.
pub(crate) fn read_table_sized(
    source: &dyn ReadAt,
    size: u64,
    table_bytes: u64,
    frames: Option<u64>,
) -> Result<TableHeader, IndexError> {
    if source.size().saturating_sub(table_bytes) > BLOCK_BYTES + INLINE_NAMES_MAX + 8 {
        return Err(IndexError::format("packed sequence metadata length"));
    }
    with_bytes(source, 0..source.size(), &[], |bytes| {
        table_from_bytes(bytes, size, table_bytes, frames)
    })
}

pub(super) fn verify_meta(source: &dyn ReadAt) -> Result<(), IndexError> {
    with_bytes(source, 0..source.size(), &[], check_meta)
}

fn check_meta(bytes: &[u8]) -> Result<(), IndexError> {
    if bytes.len() < HEADER_BYTES as usize || u32_at(bytes, 48) != Some(meta_crc(bytes)) {
        return Err(IndexError::Checksum("packed sequence metadata".into()));
    }
    Ok(())
}

/// Reads and checks the block-indexed contig table of a packed sequence from `source`.
pub(crate) fn read_contig_table(source: &dyn ReadAt) -> Result<ContigTable, IndexError> {
    read_table_header(source).map(|(table, _)| table)
}

/// Reads and unpacks stored 2-bit base blocks `stored` (where packed bases start at `bases_at`)
/// for entry coordinates `range` into `out`.
fn unpack_stored(
    packed: &PackedSequence,
    stored: Range<u64>,
    bases_at: u64,
    range: Range<u64>,
    out: &mut Vec<u8>,
) -> Result<(), IndexError> {
    let count = (stored.end - stored.start).div_ceil(BLOCK_BYTES) as usize;
    if !use_mmap(packed.source.as_ref())
        && count <= VIEW_FRAMES
        && let Some((decoded, shard, entry)) = &packed.decoded
    {
        let first_frame = ((stored.start - bases_at) / BLOCK_BYTES) as usize;
        let mut held: [Option<TileBytes>; VIEW_FRAMES] = Default::default();
        let mut all = true;
        for (i, slot) in held[..count].iter_mut().enumerate() {
            if let Some(block) = decoded.get_super(*shard, *entry, first_frame + i) {
                *slot = Some(block);
            } else {
                all = false;
                break;
            }
        }
        if all {
            out.reserve((range.end - range.start) as usize);
            for (i, slot) in held[..count].iter().enumerate() {
                let at = stored.start + i as u64 * BLOCK_BYTES;
                unpack_stored_bytes(
                    slot.as_deref().unwrap_or_default(),
                    at,
                    bases_at,
                    &range,
                    out,
                );
            }
            return Ok(());
        }
    }
    with_bytes(packed.source.as_ref(), stored.clone(), &[], |bytes| {
        packed.verify_stored(stored.start, bytes)?;
        if !use_mmap(packed.source.as_ref())
            && count <= VIEW_FRAMES
            && let Some((decoded, shard, entry)) = &packed.decoded
        {
            let first_frame = ((stored.start - bases_at) / BLOCK_BYTES) as usize;
            for (i, block) in bytes.chunks(BLOCK_BYTES as usize).enumerate() {
                let frame = first_frame + i;
                if decoded.touch_super(*shard, *entry, frame) {
                    decoded.put_super(*shard, *entry, frame, TileBytes::from(block));
                }
            }
        }
        out.reserve((range.end - range.start) as usize);
        unpack_stored_bytes(bytes, stored.start, bases_at, &range, out);
        Ok(())
    })
}

fn verify_blocks(bytes: &[u8]) -> Result<(), IndexError> {
    for block in bytes.chunks(BLOCK_BYTES as usize) {
        let (data, crc) = block.split_at(block.len().saturating_sub(4));
        if u32_at(crc, 0) != Some(crc32fast::hash(data)) {
            return Err(IndexError::Checksum("packed bases".into()));
        }
    }
    Ok(())
}

/// Appends bases `range` as ASCII from the blocks of a packed sequence that start at base 0,
/// each with its CRC-32.
pub(crate) fn unpack_blocks(blocks: &[TileBytes], range: Range<u64>, out: &mut Vec<u8>) {
    let frame = 4 * BLOCK_DATA;
    for at in range.start / frame..range.end.div_ceil(frame) {
        let Some(block) = blocks.get(at as usize) else {
            return;
        };
        let data = &block[..block.len().saturating_sub(4)];
        let first = at * BLOCK_DATA;
        let end = (4 * (first + data.len() as u64)).min(range.end);
        unpack_2bit_slice(data, first, range.start.max(4 * first)..end, out);
    }
}

fn unpack_stored_bytes(
    bytes: &[u8],
    start: u64,
    bases_at: u64,
    range: &Range<u64>,
    out: &mut Vec<u8>,
) {
    let first_byte = (start - bases_at) / BLOCK_BYTES * BLOCK_DATA;
    for (block_idx, block) in bytes.chunks(BLOCK_BYTES as usize).enumerate() {
        let data = &block[..block.len().saturating_sub(4)];
        let block_first_byte = first_byte + block_idx as u64 * BLOCK_DATA;
        let block_base_start = 4 * block_first_byte;
        let block_base_end = 4 * (block_first_byte + data.len() as u64);
        let sub_start = range.start.max(block_base_start);
        let sub_end = range.end.min(block_base_end);
        if sub_start < sub_end {
            unpack_2bit_slice(data, block_first_byte, sub_start..sub_end, out);
        }
    }
}

/// Runtime detection of x86_64 AVX2 for 2-bit sequence packing and unpacking.
#[cfg(target_arch = "x86_64")]
#[inline(always)]
fn has_avx2() -> bool {
    std::arch::is_x86_feature_detected!("avx2")
}

/// Packs `src` in chunks of 32 clean `ACGTacgt` bases, each into 8 bytes appended to `out` (`A=0,
/// C=1, G=2, T=3`, the first base lowest). Stops at the first chunk with another byte or the tail
/// below 32 bases, and returns the bases consumed.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn pack_clean_avx2(src: &[u8], out: &mut Vec<u8>) -> usize {
    use std::arch::x86_64::*;

    let mask_df = _mm256_set1_epi8(!0x20u8 as i8);
    // Low nibbles of uppercased valid bases: 'A'(0x41->1), 'C'(0x43->3), 'T'(0x54->4),
    // 'G'(0x47->7). All other nibbles map to 0xFF (which cannot equal `byte & 0xDF`). Bytes with
    // bit 7 set cause `vpshufb` to emit 0x00, which never equals a byte with bit 7 set.
    let valid_lut = _mm256_setr_epi8(
        -1, b'A' as i8, -1, b'C' as i8, b'T' as i8, -1, -1, b'G' as i8, -1, -1, -1, -1, -1, -1, -1,
        -1, -1, b'A' as i8, -1, b'C' as i8, b'T' as i8, -1, -1, b'G' as i8, -1, -1, -1, -1, -1, -1,
        -1, -1,
    );
    // Low nibble -> 2-bit code: A/a(1)->0, C/c(3)->1, T/t(4)->3, G/g(7)->2.
    let code_lut = _mm256_setr_epi8(
        0, 0, 0, 1, 3, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 3, 0, 0, 2, 0, 0, 0, 0, 0, 0,
        0, 0,
    );
    let mult_pair = _mm256_set1_epi16(0x0401);
    let mult_quad = _mm256_set1_epi32(0x0010_0001);
    let pack_shuf = _mm256_setr_epi8(
        0, 4, 8, 12, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, 0, 4, 8, 12, -1, -1, -1, -1,
        -1, -1, -1, -1, -1, -1, -1, -1,
    );

    let len = src.len();
    let ptr = src.as_ptr();
    let start = out.len();
    out.reserve(len / 4);
    let output = out.as_mut_ptr();
    let mut pos = 0usize;
    while pos + 32 <= len {
        // SAFETY: `pos + 32 <= len`.
        let v = unsafe { _mm256_loadu_si256(ptr.add(pos).cast()) };
        let u = _mm256_and_si256(v, mask_df);
        let eq = _mm256_cmpeq_epi8(u, _mm256_shuffle_epi8(valid_lut, u));
        if _mm256_movemask_epi8(eq) as u32 != u32::MAX {
            break;
        }
        let codes = _mm256_shuffle_epi8(code_lut, v);
        let pairs = _mm256_maddubs_epi16(codes, mult_pair);
        let quads = _mm256_madd_epi16(pairs, mult_quad);
        let packed = _mm256_shuffle_epi8(quads, pack_shuf);
        let lo = _mm256_cvtsi256_si32(packed) as u32;
        let hi = _mm256_extract_epi32(packed, 4) as u32;
        let word = u64::from(lo) | (u64::from(hi) << 32);
        // SAFETY: Each complete 32-base chunk fits eight bytes in the reserved tail.
        unsafe {
            output
                .add(start + pos / 4)
                .cast::<u64>()
                .write_unaligned(word.to_le());
        }
        pos += 32;
    }
    // SAFETY: Only complete chunks were consumed, each initializing its eight bytes.
    unsafe { out.set_len(start + pos / 4) };
    pos
}

/// Unpacks whole packed 2-bit bytes into ASCII bases (`CODES = false`) or 0..=3 codes
/// (`CODES = true`) via AVX2 (8 packed bytes -> 32 output bytes per iteration).
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn unpack_bytes_avx2<const CODES: bool>(packed: &[u8], out: &mut Vec<u8>) {
    use std::arch::x86_64::*;

    let dup_shuf = _mm256_setr_epi8(
        0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 6, 6, 6, 6, 7, 7,
        7, 7,
    );
    let even_mask = _mm256_set1_epi32(0x0000_0C03);
    let odd_mask = _mm256_set1_epi32(0x0C03_0000);
    // Low 2-bit codes use indices {0, 1, 2, 3}; bits 3:2 codes use indices {0, 4, 8, 12}.
    // They overlap only at 0, which maps to A / 0 for both positions.
    let lut = if CODES {
        _mm256_setr_epi8(
            0, 1, 2, 3, 1, 0, 0, 0, 2, 0, 0, 0, 3, 0, 0, 0, 0, 1, 2, 3, 1, 0, 0, 0, 2, 0, 0, 0, 3,
            0, 0, 0,
        )
    } else {
        _mm256_setr_epi8(
            b'A' as i8, b'C' as i8, b'G' as i8, b'T' as i8, b'C' as i8, 0, 0, 0, b'G' as i8, 0, 0,
            0, b'T' as i8, 0, 0, 0, b'A' as i8, b'C' as i8, b'G' as i8, b'T' as i8, b'C' as i8, 0,
            0, 0, b'G' as i8, 0, 0, 0, b'T' as i8, 0, 0, 0,
        )
    };
    let table = if CODES { &UNPACKED_CODES } else { &UNPACKED };

    let full_chunks = packed.len() / 8;
    out.reserve(packed.len() * 4);
    let start_len = out.len();
    // SAFETY: `out.reserve(packed.len() * 4)` guarantees space for `full_chunks * 32` bytes.
    let dst = unsafe { out.as_mut_ptr().add(start_len) };
    let (chunks, tail) = packed.as_chunks::<8>();
    for (i, chunk) in chunks.iter().enumerate() {
        let word = u64::from_le_bytes(*chunk);
        let v64 = _mm256_set1_epi64x(word as i64);
        let dup = _mm256_shuffle_epi8(v64, dup_shuf);
        let shr4 = _mm256_srli_epi16(dup, 4);
        let even_half = _mm256_and_si256(dup, even_mask);
        let odd_half = _mm256_and_si256(shr4, odd_mask);
        let idx = _mm256_or_si256(even_half, odd_half);
        let mapped = _mm256_shuffle_epi8(lut, idx);
        // SAFETY: `i * 32 + 32 <= full_chunks * 32 <= out.capacity() - start_len`.
        unsafe { _mm256_storeu_si256(dst.add(i * 32).cast(), mapped) };
    }
    // SAFETY: all `full_chunks * 32` bytes after `start_len` were initialized above.
    unsafe { out.set_len(start_len + full_chunks * 32) };
    for &byte in tail {
        out.extend_from_slice(&table[usize::from(byte)]);
    }
}

/// Scalar 2-bit unpacker for `range` within `packed` starting at packed byte `first_byte`.
fn unpack_slice_scalar<const CODES: bool>(
    packed: &[u8],
    first_byte: u64,
    range: Range<u64>,
    out: &mut Vec<u8>,
) {
    if range.is_empty() {
        return;
    }
    let table = if CODES { &UNPACKED_CODES } else { &UNPACKED };
    let (first, last) = (range.start / 4, range.end.div_ceil(4));
    for at in first..last {
        let bases = &table[usize::from(packed[(at - first_byte) as usize])];
        let from = (range.start.max(4 * at) - 4 * at) as usize;
        let to = (range.end.min(4 * at + 4) - 4 * at) as usize;
        out.extend_from_slice(&bases[from..to]);
    }
}

fn unpack_2bit_with<const CODES: bool>(
    packed: &[u8],
    first_byte: u64,
    range: Range<u64>,
    out: &mut Vec<u8>,
) {
    if range.is_empty() {
        return;
    }
    #[cfg(target_arch = "x86_64")]
    if range.end - range.start >= 32 && has_avx2() {
        let table = if CODES { &UNPACKED_CODES } else { &UNPACKED };
        let mut pos = range.start;
        let head_rem = (pos & 3) as usize;
        if head_rem != 0 {
            let byte_idx = (pos / 4 - first_byte) as usize;
            let bases = &table[usize::from(packed[byte_idx])];
            let take = (4 - head_rem).min((range.end - pos) as usize);
            out.extend_from_slice(&bases[head_rem..head_rem + take]);
            pos += take as u64;
        }
        let aligned_end = range.end & !3;
        if aligned_end > pos {
            let start_byte = (pos / 4 - first_byte) as usize;
            let end_byte = (aligned_end / 4 - first_byte) as usize;
            // SAFETY: `has_avx2()` was verified above.
            unsafe { unpack_bytes_avx2::<CODES>(&packed[start_byte..end_byte], out) };
            pos = aligned_end;
        }
        if pos < range.end {
            let byte_idx = (pos / 4 - first_byte) as usize;
            let bases = &table[usize::from(packed[byte_idx])];
            let take = (range.end - pos) as usize;
            out.extend_from_slice(&bases[..take]);
        }
        return;
    }
    unpack_slice_scalar::<CODES>(packed, first_byte, range, out);
}

/// Unpacks 2-bit bases for `range` from `packed` (which starts at packed byte `first_byte`) into
/// `out` as ASCII `A`/`C`/`G`/`T`, dispatching the byte-aligned middle to AVX2 when available.
pub(super) fn unpack_2bit_slice(
    packed: &[u8],
    first_byte: u64,
    range: Range<u64>,
    out: &mut Vec<u8>,
) {
    unpack_2bit_with::<false>(packed, first_byte, range, out);
}

/// Unpacks 2-bit bases for `range` directly into 0..=3 codes without an ASCII round-trip.
pub(super) fn unpack_2bit_codes(
    packed: &[u8],
    first_byte: u64,
    range: Range<u64>,
    out: &mut Vec<u8>,
) {
    unpack_2bit_with::<true>(packed, first_byte, range, out);
}

#[cfg(test)]
fn unpack_scalar_bases(packed: &[u8], first_byte: u64, range: Range<u64>, out: &mut Vec<u8>) {
    unpack_slice_scalar::<false>(packed, first_byte, range, out);
}

pub(crate) fn frame_bytes(bases: u64) -> u64 {
    bases.div_ceil(4 * BLOCK_DATA) * BLOCK_BYTES
}

fn stored_range(bases: u64, bases_at: u64, range: Range<u64>) -> Option<Range<u64>> {
    if range.is_empty() {
        return None;
    }
    let first = range.start / 4 / BLOCK_DATA;
    let last = (range.end - 1) / 4 / BLOCK_DATA;
    let start = bases_at.checked_add(first * BLOCK_BYTES)?;
    let end = bases_at.checked_add(((last + 1) * BLOCK_BYTES).min(frame_bytes(bases)))?;
    (start < end).then_some(start..end)
}

pub(crate) fn base_hints(
    bases: u64,
    ranges: impl IntoIterator<Item = Range<u64>>,
) -> impl Iterator<Item = Range<u64>> {
    ranges
        .into_iter()
        .filter_map(move |range| stored_range(bases, 0, range))
}

/// Contigs per name block for an entry of `contigs` contigs: a power of two of at least
/// `NAME_BLOCK`, so all the ends together fit within 4 KiB.
fn name_block(contigs: u64) -> u64 {
    contigs
        .div_ceil(INDEX_SLOTS)
        .next_power_of_two()
        .max(NAME_BLOCK)
}

/// Where the contig table of an entry of `contigs` contigs starts: after the end of each of its
/// name blocks.
fn table_start(contigs: u64) -> u64 {
    HEADER_BYTES + 8 * contigs.div_ceil(name_block(contigs))
}

/// CRC-32 of the entire metadata record excluding its CRC field.
fn meta_crc(page: &[u8]) -> u32 {
    let mut hasher = crc32fast::Hasher::new();
    hasher.update(&page[..48]);
    hasher.update(&page[52..]);
    hasher.finalize()
}

/// A contig name is one word.
fn valid_name(name: &[u8]) -> bool {
    !name.is_empty() && !name.iter().any(u8::is_ascii_whitespace)
}

fn no_contig(contig: usize) -> IndexError {
    IndexError::Input(format!("contig {contig} is not in this entry"))
}

#[cfg(test)]
#[path = "packed_tests.rs"]
mod tests;

#[cfg(test)]
mod rans_tests {
    use super::*;
    use crate::test_support::rng;
    use rand::RngExt;

    /// Generates `len` 1-byte DNA codes with `gc_pct` GC content and mild Markov correlation.
    fn skewed_codes(seed: u64, len: usize, gc_pct: usize) -> Vec<u8> {
        let mut draw = rng(seed);
        let gc = gc_pct.clamp(20, 80);
        let at = 100 - gc;
        let mut out = Vec::with_capacity(len);
        for _ in 0..len {
            let r = draw.random_range(0..200);
            let sym = if r < at {
                0
            } else if r < at + gc {
                1
            } else if r < at + 2 * gc {
                2
            } else {
                3
            };
            out.push(sym);
        }
        out
    }

    #[test]
    fn dead_bins_raw() {
        let mut tiles = Vec::new();
        for i in 0..24 {
            let gc = [26, 28, 50, 50, 72, 74][i % 6];
            tiles.push(skewed_codes(0xd00d + i as u64, 32_768, gc));
        }
        let slices: Vec<&[u8]> = tiles.iter().map(Vec::as_slice).collect();
        let bank = ModelBank::train_tiles(&slices).unwrap();
        assert!(bank.bins.iter().any(|&(_, slot)| slot.is_none()));
        assert!(bank.bins.iter().any(|&(_, slot)| slot.is_some()));
        let balanced = skewed_codes(0x5050, 32_768, 50);
        assert!(bank.pick(&balanced).is_none());
        let mut raw_out = Vec::new();
        encode_tile_bank(&balanced, Some(&bank), DELTA_SAVING, &mut raw_out).unwrap();
        assert_eq!(raw_out[raw_out.len() - 5], BLOCK_RAW);

        let skewed = skewed_codes(0x2828, 32_768, 26);
        assert!(bank.pick(&skewed).is_some());
        let mut comp_out = Vec::new();
        encode_tile_bank(&skewed, Some(&bank), DELTA_SAVING, &mut comp_out).unwrap();
        assert_ne!(comp_out[comp_out.len() - 5], BLOCK_RAW);
        let decoded = decode_tile_models(&comp_out, skewed.len(), &bank.models).unwrap();
        assert_eq!(decoded.as_ref(), pack_codes(&skewed).as_slice());
    }

    #[test]
    fn rans_tail_shapes() {
        let sample = skewed_codes(0x9999, 65_536, 28);
        let model = MarkovModel::train_codes([sample.as_slice()], 4, 0).unwrap();
        for len in [
            0usize, 1, 3, 4, 31, 32, 33, 63, 64, 65, 127, 128, 1_000, 8_192,
        ] {
            let codes = skewed_codes(0x7000 + len as u64, len, 28);
            let mut enc = Vec::new();
            model.encode_codes(&codes, &mut enc);
            let expected = pack_codes(&codes);
            assert_eq!(
                model.decode_packed(&enc, len).unwrap(),
                expected,
                "len={len}"
            );
            // Early-abort rejects tight limits and succeeds at exact len + 1.
            let mut bounded = Vec::new();
            assert!(!model.encode_bounded(&codes, enc.len(), &mut bounded));
            bounded.clear();
            assert!(model.encode_bounded(&codes, enc.len() + 1, &mut bounded));
            assert_eq!(bounded, enc);
        }
    }

    #[test]
    fn rans_decode_bench() {
        let mut sample = Vec::new();
        for i in 0..8 {
            sample.extend_from_slice(&skewed_codes(0xbac0 + i, 32_768, 26));
        }
        let model = MarkovModel::train_codes([sample.as_slice()], 5, 0).unwrap();
        let tiles: Vec<(Vec<u8>, Vec<u8>)> = (0..32)
            .map(|i| {
                let codes = skewed_codes(0x1000 + i * 31, 32_768, 26);
                let mut enc = Vec::new();
                model.encode_codes(&codes, &mut enc);
                (enc, pack_codes(&codes))
            })
            .collect();
        for (enc, expected) in &tiles {
            assert_eq!(model.decode_packed(enc, 32_768).unwrap(), *expected);
        }
        let rounds = 4usize;
        let started = std::time::Instant::now();
        for _ in 0..rounds {
            for (enc, _) in &tiles {
                std::hint::black_box(model.decode_packed(enc, 32_768).unwrap());
            }
        }
        let secs = started.elapsed().as_secs_f64();
        let mbps = (rounds * tiles.len() * 32_768) as f64 / 1e6 / secs;
        eprintln!("branchless rANS 32-tile decode: {mbps:.1} Mbp/s");
    }
}
