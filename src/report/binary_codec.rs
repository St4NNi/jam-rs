//! Low-level binary codec for lossless screen records: varint binary CIGAR `(len << 2) | op`,
//! fixed 32-byte pair headers, fixed 20-byte fragment headers, string dictionaries, and seek table.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::binary::{
    BinaryError, BlockIndexEntry, BlockKind, FRAGMENT_HEADER_BYTES, PAIR_HEADER_BYTES,
};
use crate::align::{Alignment, EditOperation, EditRun, Interval, MAX_RUN_LENGTH, Strand};
use crate::decide::{Fragment, SelectedFragment};
use crate::screen::{ScreenContig, ScreenEntry};
use integer_encoding::VarInt;

const PAIR_FLAG_U64_EXT: u8 = 1 << 0;
const PAIR_FLAG_HAS_GAPS: u8 = 1 << 1;

const FRAG_FLAG_REVERSE: u8 = 1 << 0;
const FRAG_FLAG_PRIMARY: u8 = 1 << 1;
const FRAG_FLAG_U64_COORDS: u8 = 1 << 2;
const FRAG_FLAG_CUSTOM_SEGMENTS: u8 = 1 << 3;

/// Encodes CIGAR runs as unsigned varints `((len << 2) | op_code)` prefixed by the run count.
/// Operation codes: `0 = '='`, `1 = 'X'`, `2 = 'I'`, `3 = 'D'`.
pub fn encode_binary_cigar(runs: &[EditRun], out: &mut Vec<u8>) {
    put_var_u64(runs.len() as u64, out);
    for run in runs {
        let op = match run.operation() {
            EditOperation::Match => 0u64,
            EditOperation::Substitution => 1u64,
            EditOperation::Insertion => 2u64,
            EditOperation::Deletion => 3u64,
        };
        put_var_u64((u64::from(run.length()) << 2) | op, out);
    }
}

/// Decodes a varint binary CIGAR encoded by `encode_binary_cigar`.
pub fn decode_binary_cigar(bytes: &[u8], cursor: &mut usize) -> Result<Vec<EditRun>, BinaryError> {
    let count = usize::try_from(take_var_u64(bytes, cursor)?)
        .map_err(|_| BinaryError::Corrupt("cigar run count overflow"))?;
    let mut runs = Vec::with_capacity(count.min(bytes.len().saturating_sub(*cursor)));
    for _ in 0..count {
        let packed = take_var_u64(bytes, cursor)?;
        let operation = match packed & 3 {
            0 => EditOperation::Match,
            1 => EditOperation::Substitution,
            2 => EditOperation::Insertion,
            3 => EditOperation::Deletion,
            _ => unreachable!(),
        };
        let length = u32::try_from(packed >> 2)
            .map_err(|_| BinaryError::Corrupt("cigar run length overflow"))?;
        if length == 0 || length > MAX_RUN_LENGTH {
            return Err(BinaryError::Corrupt("invalid cigar run length"));
        }
        runs.push(EditRun::new(operation, length));
    }
    Ok(runs)
}

/// Encodes one `ScreenEntry` starting with a fixed 32-byte pair header and fixed 20-byte fragment
/// headers plus varint binary CIGARs.
pub(super) fn encode_entry(
    entry: &ScreenEntry,
    plasmid_id: u32,
    assembly_id: u32,
    contig_name_ids: &[u32],
    out: &mut Vec<u8>,
) {
    let total_fragments = entry.primary.len() + entry.alternatives.len();
    let needs_u64 = entry.entry_length > u64::from(u32::MAX)
        || entry.covered_bases > u64::from(u32::MAX)
        || entry.matches > u64::from(u32::MAX)
        || entry.substitutions > u64::from(u32::MAX)
        || entry.insertions >= u64::from(u16::MAX)
        || entry.deletions >= u64::from(u16::MAX)
        || entry.contigs.len() >= usize::from(u16::MAX)
        || total_fragments >= usize::from(u16::MAX);

    let mut header = [0u8; PAIR_HEADER_BYTES];
    header[0..4].copy_from_slice(&plasmid_id.to_le_bytes());
    header[4..8].copy_from_slice(&assembly_id.to_le_bytes());
    header[8..12]
        .copy_from_slice(&(u32::try_from(entry.entry_length).unwrap_or(u32::MAX)).to_le_bytes());
    header[12..16]
        .copy_from_slice(&(u32::try_from(entry.covered_bases).unwrap_or(u32::MAX)).to_le_bytes());
    header[16..20]
        .copy_from_slice(&(u32::try_from(entry.matches).unwrap_or(u32::MAX)).to_le_bytes());
    header[20..24]
        .copy_from_slice(&(u32::try_from(entry.substitutions).unwrap_or(u32::MAX)).to_le_bytes());
    header[24..26]
        .copy_from_slice(&(u16::try_from(entry.insertions).unwrap_or(u16::MAX)).to_le_bytes());
    header[26..28]
        .copy_from_slice(&(u16::try_from(entry.deletions).unwrap_or(u16::MAX)).to_le_bytes());
    header[28..30]
        .copy_from_slice(&(u16::try_from(entry.contigs.len()).unwrap_or(u16::MAX)).to_le_bytes());
    header[30..32]
        .copy_from_slice(&(u16::try_from(total_fragments).unwrap_or(u16::MAX)).to_le_bytes());
    out.extend_from_slice(&header);

    let mut flags = 0u8;
    if needs_u64 {
        flags |= PAIR_FLAG_U64_EXT;
    }
    if !entry.gaps.is_empty() {
        flags |= PAIR_FLAG_HAS_GAPS;
    }
    out.push(flags);
    out.extend_from_slice(&entry.query_coverage.to_bits().to_le_bytes());
    out.extend_from_slice(&entry.identity.to_bits().to_le_bytes());
    if needs_u64 {
        put_var_u64(entry.entry_length, out);
        put_var_u64(entry.covered_bases, out);
        put_var_u64(entry.matches, out);
        put_var_u64(entry.substitutions, out);
        put_var_u64(entry.insertions, out);
        put_var_u64(entry.deletions, out);
        put_var_u64(entry.contigs.len() as u64, out);
        put_var_u64(total_fragments as u64, out);
    }

    for (contig, &name_id) in entry.contigs.iter().zip(contig_name_ids) {
        out.extend_from_slice(&contig.id.to_le_bytes());
        out.extend_from_slice(&name_id.to_le_bytes());
        put_var_u64(contig.length, out);
        put_var_u64(contig.aligned, out);
        out.extend_from_slice(&contig.identity.to_bits().to_le_bytes());
        out.extend_from_slice(&contig.score.to_bits().to_le_bytes());
        out.extend_from_slice(&contig.best_score.to_bits().to_le_bytes());
        put_var_u64(u64::from(contig.entries), out);
    }

    for selected in &entry.primary {
        encode_fragment(&selected.fragment, Some(selected.new_bases), out);
    }
    for alt in &entry.alternatives {
        encode_fragment(alt, None, out);
    }

    if !entry.gaps.is_empty() {
        put_var_u64(entry.gaps.len() as u64, out);
        for gap in &entry.gaps {
            put_var_u64(gap.start, out);
            put_var_u64(gap.end - gap.start, out);
        }
    }
}

fn encode_fragment(fragment: &Fragment, new_bases: Option<u64>, out: &mut Vec<u8>) {
    let aln = &fragment.alignment;
    let q = aln.query_interval;
    let c = aln.contig_interval;
    let u64_coords = q.start > u64::from(u32::MAX)
        || q.end > u64::from(u32::MAX)
        || c.start > u64::from(u32::MAX)
        || c.end > u64::from(u32::MAX);
    let custom_segments = fragment.query_segments.as_slice() != [q];

    let mut header = [0u8; FRAGMENT_HEADER_BYTES];
    header[0..4].copy_from_slice(&fragment.contig_index.to_le_bytes());
    header[4..8].copy_from_slice(&(u32::try_from(q.start).unwrap_or(u32::MAX)).to_le_bytes());
    header[8..12].copy_from_slice(&(u32::try_from(q.end).unwrap_or(u32::MAX)).to_le_bytes());
    header[12..16].copy_from_slice(&(u32::try_from(c.start).unwrap_or(u32::MAX)).to_le_bytes());
    header[16..20].copy_from_slice(&(u32::try_from(c.end).unwrap_or(u32::MAX)).to_le_bytes());
    out.extend_from_slice(&header);

    let mut flags = 0u8;
    if aln.strand.is_reverse() {
        flags |= FRAG_FLAG_REVERSE;
    }
    if new_bases.is_some() {
        flags |= FRAG_FLAG_PRIMARY;
    }
    if u64_coords {
        flags |= FRAG_FLAG_U64_COORDS;
    }
    if custom_segments {
        flags |= FRAG_FLAG_CUSTOM_SEGMENTS;
    }
    out.push(flags);
    out.extend_from_slice(&aln.score.to_le_bytes());
    if let Some(nb) = new_bases {
        put_var_u64(nb, out);
    }
    if u64_coords {
        put_var_u64(q.start, out);
        put_var_u64(q.end, out);
        put_var_u64(c.start, out);
        put_var_u64(c.end, out);
    }
    if custom_segments {
        put_var_u64(fragment.query_segments.len() as u64, out);
        for seg in &fragment.query_segments {
            put_var_u64(seg.start, out);
            put_var_u64(seg.end - seg.start, out);
        }
    }
    encode_binary_cigar(&aln.runs, out);
}

/// Encodes one self-contained `Entries` block payload holding a single `ScreenEntry` with its
/// block-local contig name dictionary (used for spilled external-merge runs).
pub(super) fn encode_single_entry_block(
    entry: &ScreenEntry,
    plasmid_id: u32,
    assembly_id: u32,
) -> Vec<u8> {
    let mut local_map: std::collections::HashMap<&str, u32> = std::collections::HashMap::new();
    let mut local_names: Vec<&str> = Vec::with_capacity(entry.contigs.len());
    let mut contig_ids = Vec::with_capacity(entry.contigs.len());
    for c in &entry.contigs {
        let id = if let Some(&id) = local_map.get(c.name.as_str()) {
            id
        } else {
            let id = local_names.len() as u32;
            local_map.insert(c.name.as_str(), id);
            local_names.push(c.name.as_str());
            id
        };
        contig_ids.push(id);
    }
    let mut raw = Vec::new();
    put_var_u64(local_names.len() as u64, &mut raw);
    for name in local_names {
        let bytes = name.as_bytes();
        put_var_u64(bytes.len() as u64, &mut raw);
        raw.extend_from_slice(bytes);
    }
    raw.extend_from_slice(&1u32.to_le_bytes());
    encode_entry(entry, plasmid_id, assembly_id, &contig_ids, &mut raw);
    raw
}

pub(super) fn decode_entries_block(
    raw: &[u8],
    entries_dict: &[String],
    assemblies_dict: &[String],
) -> Result<Vec<ScreenEntry>, BinaryError> {
    let mut cursor = 0usize;
    let contig_dict_len = usize::try_from(take_var_u64(raw, &mut cursor)?)
        .map_err(|_| BinaryError::Corrupt("block contig dictionary count overflow"))?;
    let mut block_contigs =
        Vec::with_capacity(contig_dict_len.min(raw.len().saturating_sub(cursor)));
    for _ in 0..contig_dict_len {
        let len = usize::try_from(take_var_u64(raw, &mut cursor)?)
            .map_err(|_| BinaryError::Corrupt("block contig name length overflow"))?;
        let bytes = take_bytes(raw, &mut cursor, len)?;
        let s = std::str::from_utf8(bytes)
            .map_err(|_| BinaryError::Corrupt("non-utf8 block contig name"))?;
        block_contigs.push(s.to_string());
    }
    let count = take_u32(raw, &mut cursor)? as usize;
    let mut out = Vec::with_capacity(count.min(raw.len() / PAIR_HEADER_BYTES));
    for _ in 0..count {
        let header = take_bytes(raw, &mut cursor, PAIR_HEADER_BYTES)?;
        let plasmid_id = u32::from_le_bytes(header[0..4].try_into().unwrap()) as usize;
        let assembly_id = u32::from_le_bytes(header[4..8].try_into().unwrap()) as usize;
        let mut entry_length = u64::from(u32::from_le_bytes(header[8..12].try_into().unwrap()));
        let mut covered_bases = u64::from(u32::from_le_bytes(header[12..16].try_into().unwrap()));
        let mut matches = u64::from(u32::from_le_bytes(header[16..20].try_into().unwrap()));
        let mut substitutions = u64::from(u32::from_le_bytes(header[20..24].try_into().unwrap()));
        let mut insertions = u64::from(u16::from_le_bytes(header[24..26].try_into().unwrap()));
        let mut deletions = u64::from(u16::from_le_bytes(header[26..28].try_into().unwrap()));
        let mut contig_count = usize::from(u16::from_le_bytes(header[28..30].try_into().unwrap()));
        let mut fragment_count =
            usize::from(u16::from_le_bytes(header[30..32].try_into().unwrap()));

        let flags = take_u8(raw, &mut cursor)?;
        let query_coverage = f64::from_bits(take_u64(raw, &mut cursor)?);
        let identity = f64::from_bits(take_u64(raw, &mut cursor)?);
        if flags & PAIR_FLAG_U64_EXT != 0 {
            entry_length = take_var_u64(raw, &mut cursor)?;
            covered_bases = take_var_u64(raw, &mut cursor)?;
            matches = take_var_u64(raw, &mut cursor)?;
            substitutions = take_var_u64(raw, &mut cursor)?;
            insertions = take_var_u64(raw, &mut cursor)?;
            deletions = take_var_u64(raw, &mut cursor)?;
            contig_count = usize::try_from(take_var_u64(raw, &mut cursor)?)
                .map_err(|_| BinaryError::Corrupt("contig count overflow"))?;
            fragment_count = usize::try_from(take_var_u64(raw, &mut cursor)?)
                .map_err(|_| BinaryError::Corrupt("fragment count overflow"))?;
        }
        let entry_name = entries_dict
            .get(plasmid_id)
            .ok_or(BinaryError::Corrupt("plasmid dictionary id out of range"))?
            .clone();
        let assembly_name = assemblies_dict
            .get(assembly_id)
            .ok_or(BinaryError::Corrupt("assembly dictionary id out of range"))?
            .clone();

        let mut contigs = Vec::with_capacity(contig_count.min(raw.len().saturating_sub(cursor)));
        for _ in 0..contig_count {
            let id = take_u32(raw, &mut cursor)?;
            let name_id = take_u32(raw, &mut cursor)? as usize;
            let name = block_contigs
                .get(name_id)
                .ok_or(BinaryError::Corrupt(
                    "block contig dictionary id out of range",
                ))?
                .clone();
            let length = take_var_u64(raw, &mut cursor)?;
            let aligned = take_var_u64(raw, &mut cursor)?;
            let c_identity = f64::from_bits(take_u64(raw, &mut cursor)?);
            let score = f64::from_bits(take_u64(raw, &mut cursor)?);
            let best_score = f64::from_bits(take_u64(raw, &mut cursor)?);
            let entries = u32::try_from(take_var_u64(raw, &mut cursor)?)
                .map_err(|_| BinaryError::Corrupt("contig entries count overflow"))?;
            contigs.push(ScreenContig {
                id,
                name,
                length,
                aligned,
                identity: c_identity,
                score,
                best_score,
                entries,
            });
        }

        let mut primary = Vec::new();
        let mut alternatives = Vec::new();
        for _ in 0..fragment_count {
            let (fragment, new_bases) = decode_fragment(raw, &mut cursor)?;
            match new_bases {
                Some(nb) => primary.push(SelectedFragment {
                    new_bases: nb,
                    fragment,
                }),
                None => alternatives.push(fragment),
            }
        }

        let mut gaps = Vec::new();
        if flags & PAIR_FLAG_HAS_GAPS != 0 {
            let gap_count = usize::try_from(take_var_u64(raw, &mut cursor)?)
                .map_err(|_| BinaryError::Corrupt("gap count overflow"))?;
            gaps.reserve(gap_count.min(raw.len().saturating_sub(cursor)));
            for _ in 0..gap_count {
                let start = take_var_u64(raw, &mut cursor)?;
                let len = take_var_u64(raw, &mut cursor)?;
                let end = start
                    .checked_add(len)
                    .ok_or(BinaryError::Corrupt("gap end overflow"))?;
                gaps.push(Interval::new(start, end).map_err(|_| BinaryError::Corrupt("bad gap"))?);
            }
        }

        out.push(ScreenEntry {
            kind: "entry",
            entry: entry_name,
            entry_length,
            assembly: assembly_name,
            covered_bases,
            query_coverage,
            identity,
            matches,
            substitutions,
            insertions,
            deletions,
            contigs,
            primary,
            alternatives,
            gaps,
        });
    }
    if cursor != raw.len() {
        return Err(BinaryError::Corrupt("trailing bytes in entries block"));
    }
    Ok(out)
}

fn decode_fragment(raw: &[u8], cursor: &mut usize) -> Result<(Fragment, Option<u64>), BinaryError> {
    let header = take_bytes(raw, cursor, FRAGMENT_HEADER_BYTES)?;
    let contig_index = u32::from_le_bytes(header[0..4].try_into().unwrap());
    let mut q_start = u64::from(u32::from_le_bytes(header[4..8].try_into().unwrap()));
    let mut q_end = u64::from(u32::from_le_bytes(header[8..12].try_into().unwrap()));
    let mut c_start = u64::from(u32::from_le_bytes(header[12..16].try_into().unwrap()));
    let mut c_end = u64::from(u32::from_le_bytes(header[16..20].try_into().unwrap()));

    let flags = take_u8(raw, cursor)?;
    let strand = if flags & FRAG_FLAG_REVERSE != 0 {
        Strand::Reverse
    } else {
        Strand::Forward
    };
    let score = i32::from_le_bytes(take_bytes(raw, cursor, 4)?.try_into().unwrap());
    let new_bases = if flags & FRAG_FLAG_PRIMARY != 0 {
        Some(take_var_u64(raw, cursor)?)
    } else {
        None
    };
    if flags & FRAG_FLAG_U64_COORDS != 0 {
        q_start = take_var_u64(raw, cursor)?;
        q_end = take_var_u64(raw, cursor)?;
        c_start = take_var_u64(raw, cursor)?;
        c_end = take_var_u64(raw, cursor)?;
    }
    let query_interval =
        Interval::new(q_start, q_end).map_err(|_| BinaryError::Corrupt("bad query interval"))?;
    let contig_interval =
        Interval::new(c_start, c_end).map_err(|_| BinaryError::Corrupt("bad contig interval"))?;
    let query_segments = if flags & FRAG_FLAG_CUSTOM_SEGMENTS != 0 {
        let seg_count = usize::try_from(take_var_u64(raw, cursor)?)
            .map_err(|_| BinaryError::Corrupt("segment count overflow"))?;
        let mut segs = Vec::with_capacity(seg_count.min(raw.len().saturating_sub(*cursor)));
        for _ in 0..seg_count {
            let start = take_var_u64(raw, cursor)?;
            let len = take_var_u64(raw, cursor)?;
            let end = start
                .checked_add(len)
                .ok_or(BinaryError::Corrupt("segment end overflow"))?;
            segs.push(
                Interval::new(start, end).map_err(|_| BinaryError::Corrupt("bad query segment"))?,
            );
        }
        segs
    } else {
        vec![query_interval]
    };
    let runs = decode_binary_cigar(raw, cursor)?;
    let fragment = Fragment::new(
        contig_index,
        query_segments,
        Alignment {
            score,
            strand,
            query_interval,
            contig_interval,
            runs,
        },
    );
    Ok((fragment, new_bases))
}

pub(super) fn decode_dictionary_into(
    raw: &[u8],
    entries: &mut Vec<String>,
    assemblies: &mut Vec<String>,
) -> Result<(), BinaryError> {
    let mut cursor = 0usize;
    for target in [entries, assemblies] {
        let count = usize::try_from(take_var_u64(raw, &mut cursor)?)
            .map_err(|_| BinaryError::Corrupt("dictionary count overflow"))?;
        target.reserve(count.min(raw.len().saturating_sub(cursor)));
        for _ in 0..count {
            let len = usize::try_from(take_var_u64(raw, &mut cursor)?)
                .map_err(|_| BinaryError::Corrupt("dictionary string length overflow"))?;
            let bytes = take_bytes(raw, &mut cursor, len)?;
            let s = std::str::from_utf8(bytes)
                .map_err(|_| BinaryError::Corrupt("non-utf8 dictionary entry"))?;
            target.push(s.to_string());
        }
    }
    if cursor != raw.len() {
        return Err(BinaryError::Corrupt("trailing bytes in dictionary block"));
    }
    Ok(())
}

pub(super) fn decode_seek_table(raw: &[u8]) -> Result<Vec<BlockIndexEntry>, BinaryError> {
    let mut cursor = 0usize;
    let count = take_u32(raw, &mut cursor)? as usize;
    let expected = count
        .checked_mul(21)
        .and_then(|n| n.checked_add(4))
        .ok_or(BinaryError::Corrupt("seek table entry count overflow"))?;
    if expected != raw.len() {
        return Err(BinaryError::Corrupt("seek table length mismatch"));
    }
    let mut blocks = Vec::with_capacity(count);
    for _ in 0..count {
        let offset = take_u64(raw, &mut cursor)?;
        let raw_len = take_u32(raw, &mut cursor)?;
        let compressed_len = take_u32(raw, &mut cursor)?;
        let kind = BlockKind::from_byte(take_u8(raw, &mut cursor)?)?;
        let record_count = take_u32(raw, &mut cursor)?;
        blocks.push(BlockIndexEntry {
            offset,
            raw_len,
            compressed_len,
            kind,
            record_count,
        });
    }
    if cursor != raw.len() {
        return Err(BinaryError::Corrupt("trailing bytes in seek table"));
    }
    Ok(blocks)
}

pub(super) fn put_var_u64(value: u64, out: &mut Vec<u8>) {
    let mut buf = [0u8; 10];
    let used = value.encode_var(&mut buf);
    out.extend_from_slice(&buf[..used]);
}

fn take_var_u64(bytes: &[u8], cursor: &mut usize) -> Result<u64, BinaryError> {
    let slice = bytes
        .get(*cursor..)
        .ok_or(BinaryError::Corrupt("unexpected EOF in varint"))?;
    let (value, used) =
        u64::decode_var(slice).ok_or(BinaryError::Corrupt("invalid varint encoding"))?;
    *cursor += used;
    Ok(value)
}

fn take_bytes<'a>(
    bytes: &'a [u8],
    cursor: &mut usize,
    len: usize,
) -> Result<&'a [u8], BinaryError> {
    let end = cursor
        .checked_add(len)
        .ok_or(BinaryError::Corrupt("slice length overflow"))?;
    let slice = bytes
        .get(*cursor..end)
        .ok_or(BinaryError::Corrupt("unexpected EOF in block"))?;
    *cursor = end;
    Ok(slice)
}

fn take_u8(bytes: &[u8], cursor: &mut usize) -> Result<u8, BinaryError> {
    Ok(take_bytes(bytes, cursor, 1)?[0])
}

fn take_u32(bytes: &[u8], cursor: &mut usize) -> Result<u32, BinaryError> {
    Ok(u32::from_le_bytes(
        take_bytes(bytes, cursor, 4)?.try_into().unwrap(),
    ))
}

fn take_u64(bytes: &[u8], cursor: &mut usize) -> Result<u64, BinaryError> {
    Ok(u64::from_le_bytes(
        take_bytes(bytes, cursor, 8)?.try_into().unwrap(),
    ))
}
