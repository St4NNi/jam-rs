//! PostgreSQL `COPY BINARY` writer/reader and packed immutable 64-pair `bytea` page codec for
//! `jam hit-table`.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::binary::BinaryError;
use std::io::{Read, Write};

/// Standard 11-byte PostgreSQL COPY BINARY file signature.
pub const PGCOPY_SIGNATURE: [u8; 11] = *b"PGCOPY\n\xff\r\n\0";
/// Packed page payload version.
pub const PACKED_PAGE_VERSION: u8 = 1;
/// Orientation tag for forward plasmid-ordered packed pages (`plasmid_id -> assemblies`).
pub const ORIENTATION_BY_PLASMID: u8 = 0;
/// Orientation tag for reverse sample-ordered packed pages (`assembly_id -> plasmids`).
pub const ORIENTATION_BY_SAMPLE: u8 = 1;
/// Fixed byte stride of each pair entry inside a packed `bytea` page payload.
pub const PACKED_PAIR_BYTES: usize = 36;
/// Default number of pairs stored in each immutable packed `bytea` page.
pub const DEFAULT_PAGE_SIZE: usize = 64;

/// One pair inside an immutable packed `bytea` page payload (36 bytes on wire).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PackedPageEntry {
    /// Assembly ID in forward plasmid pages, or plasmid ID in reverse sample pages.
    pub peer_id: u32,
    pub identity: f32,
    pub query_coverage: f32,
    pub covered_bases: u32,
    pub matches: u32,
    pub edits: u32,
    pub contig_count: u16,
    pub fragment_count: u16,
    /// Logical entry-block index inside closeness-ordered `alignments.jambin`.
    pub align_block: u32,
    /// Pair offset within `align_block`.
    pub align_pair_offset: u32,
}

/// Encodes up to `u16::MAX` pairs into a compact immutable `bytea` page payload.
pub fn encode_packed_page(orientation: u8, pairs: &[PackedPageEntry]) -> Vec<u8> {
    let count = u16::try_from(pairs.len()).unwrap_or(u16::MAX);
    let mut buf = Vec::with_capacity(4 + usize::from(count) * PACKED_PAIR_BYTES);
    buf.push(PACKED_PAGE_VERSION);
    buf.push(orientation);
    buf.extend_from_slice(&count.to_le_bytes());
    for pair in pairs.iter().take(usize::from(count)) {
        buf.extend_from_slice(&pair.peer_id.to_le_bytes());
        buf.extend_from_slice(&pair.identity.to_bits().to_le_bytes());
        buf.extend_from_slice(&pair.query_coverage.to_bits().to_le_bytes());
        buf.extend_from_slice(&pair.covered_bases.to_le_bytes());
        buf.extend_from_slice(&pair.matches.to_le_bytes());
        buf.extend_from_slice(&pair.edits.to_le_bytes());
        buf.extend_from_slice(&pair.contig_count.to_le_bytes());
        buf.extend_from_slice(&pair.fragment_count.to_le_bytes());
        buf.extend_from_slice(&pair.align_block.to_le_bytes());
        buf.extend_from_slice(&pair.align_pair_offset.to_le_bytes());
    }
    buf
}

/// Decodes an immutable packed `bytea` page written by `encode_packed_page`.
pub fn decode_packed_page(bytes: &[u8]) -> Result<(u8, Vec<PackedPageEntry>), BinaryError> {
    if bytes.len() < 4 {
        return Err(BinaryError::Corrupt("packed page shorter than header"));
    }
    if bytes[0] != PACKED_PAGE_VERSION {
        return Err(BinaryError::Corrupt("unsupported packed page version"));
    }
    let orientation = bytes[1];
    let count = usize::from(u16::from_le_bytes([bytes[2], bytes[3]]));
    if bytes.len() != 4 + count * PACKED_PAIR_BYTES {
        return Err(BinaryError::Corrupt("packed page payload length mismatch"));
    }
    let mut entries = Vec::with_capacity(count);
    for chunk in bytes[4..].as_chunks::<PACKED_PAIR_BYTES>().0 {
        entries.push(PackedPageEntry {
            peer_id: u32::from_le_bytes(chunk[0..4].try_into().unwrap()),
            identity: f32::from_bits(u32::from_le_bytes(chunk[4..8].try_into().unwrap())),
            query_coverage: f32::from_bits(u32::from_le_bytes(chunk[8..12].try_into().unwrap())),
            covered_bases: u32::from_le_bytes(chunk[12..16].try_into().unwrap()),
            matches: u32::from_le_bytes(chunk[16..20].try_into().unwrap()),
            edits: u32::from_le_bytes(chunk[20..24].try_into().unwrap()),
            contig_count: u16::from_le_bytes(chunk[24..26].try_into().unwrap()),
            fragment_count: u16::from_le_bytes(chunk[26..28].try_into().unwrap()),
            align_block: u32::from_le_bytes(chunk[28..32].try_into().unwrap()),
            align_pair_offset: u32::from_le_bytes(chunk[32..36].try_into().unwrap()),
        });
    }
    Ok((orientation, entries))
}

/// Streaming PostgreSQL `COPY ... FROM STDIN WITH (FORMAT binary)` writer.
pub struct PgCopyWriter<W: Write> {
    writer: W,
    rows: u64,
    finished: bool,
}

impl<W: Write> PgCopyWriter<W> {
    /// Writes the 19-byte PostgreSQL binary COPY header.
    pub fn new(mut writer: W) -> std::io::Result<Self> {
        writer.write_all(&PGCOPY_SIGNATURE)?;
        writer.write_all(&0u32.to_be_bytes())?; // flags
        writer.write_all(&0u32.to_be_bytes())?; // header extension length
        Ok(Self {
            writer,
            rows: 0,
            finished: false,
        })
    }

    /// Starts one tuple with `column_count` fields.
    pub fn begin_row(&mut self, column_count: i16) -> std::io::Result<()> {
        self.rows += 1;
        self.writer.write_all(&column_count.to_be_bytes())
    }

    pub fn write_i32(&mut self, value: i32) -> std::io::Result<()> {
        self.writer.write_all(&4i32.to_be_bytes())?;
        self.writer.write_all(&value.to_be_bytes())
    }

    pub fn write_i64(&mut self, value: i64) -> std::io::Result<()> {
        self.writer.write_all(&8i32.to_be_bytes())?;
        self.writer.write_all(&value.to_be_bytes())
    }

    pub fn write_f64(&mut self, value: f64) -> std::io::Result<()> {
        self.writer.write_all(&8i32.to_be_bytes())?;
        self.writer.write_all(&value.to_bits().to_be_bytes())
    }

    pub fn write_bytes(&mut self, bytes: &[u8]) -> std::io::Result<()> {
        let len = i32::try_from(bytes.len())
            .map_err(|_| std::io::Error::other("pgcopy field exceeds i32::MAX"))?;
        self.writer.write_all(&len.to_be_bytes())?;
        self.writer.write_all(bytes)
    }

    pub fn rows_written(&self) -> u64 {
        self.rows
    }

    /// Writes the `-1i16` trailer and flushes.
    pub fn finish(mut self) -> std::io::Result<W> {
        if !self.finished {
            self.writer.write_all(&(-1i16).to_be_bytes())?;
            self.writer.flush()?;
            self.finished = true;
        }
        Ok(self.writer)
    }
}

/// Decodes a PostgreSQL `COPY BINARY` stream into rows of optional raw big-endian column bytes
/// (used for validation and tests).
pub fn decode_pgcopy_rows<R: Read>(
    mut reader: R,
) -> Result<Vec<Vec<Option<Vec<u8>>>>, BinaryError> {
    let mut header = [0u8; 19];
    reader.read_exact(&mut header)?;
    if header[..11] != PGCOPY_SIGNATURE {
        return Err(BinaryError::Corrupt("bad PGCOPY signature"));
    }
    let ext_len = u32::from_be_bytes(header[15..19].try_into().unwrap()) as usize;
    if ext_len > 0 {
        let mut skip = vec![0u8; ext_len];
        reader.read_exact(&mut skip)?;
    }
    let mut rows = Vec::new();
    let mut count_buf = [0u8; 2];
    loop {
        reader.read_exact(&mut count_buf)?;
        let cols = i16::from_be_bytes(count_buf);
        if cols == -1 {
            break;
        }
        if cols < 0 {
            return Err(BinaryError::Corrupt("negative column count in PGCOPY"));
        }
        let mut row = Vec::with_capacity(cols as usize);
        let mut len_buf = [0u8; 4];
        for _ in 0..cols {
            reader.read_exact(&mut len_buf)?;
            let len = i32::from_be_bytes(len_buf);
            if len == -1 {
                row.push(None);
            } else if len < 0 {
                return Err(BinaryError::Corrupt("negative field length in PGCOPY"));
            } else {
                let mut field = vec![0u8; len as usize];
                reader.read_exact(&mut field)?;
                row.push(Some(field));
            }
        }
        rows.push(row);
    }
    Ok(rows)
}

/// Generates PostgreSQL DDL + `COPY ... WITH (FORMAT binary)` statements matching the binary
/// outputs produced by `jam hit-table`.
pub fn postgres_schema_sql(include_packed: bool, include_narrow: bool) -> String {
    let mut sql = String::from(
        "-- Generated by jam hit-table\n\
         CREATE TABLE IF NOT EXISTS jam_plasmids (\n\
             plasmid_id INT4 PRIMARY KEY,\n\
             name TEXT NOT NULL\n\
         );\n\
         CREATE TABLE IF NOT EXISTS jam_assemblies (\n\
             assembly_id INT4 PRIMARY KEY,\n\
             name TEXT NOT NULL\n\
         );\n",
    );
    if include_narrow {
        sql.push_str(
            "CREATE TABLE IF NOT EXISTS jam_hits_narrow (\n\
                 plasmid_id INT4 NOT NULL,\n\
                 assembly_id INT4 NOT NULL,\n\
                 identity FLOAT8 NOT NULL,\n\
                 query_coverage FLOAT8 NOT NULL,\n\
                 covered_bases INT8 NOT NULL,\n\
                 matches INT8 NOT NULL,\n\
                 substitutions INT8 NOT NULL,\n\
                 insertions INT8 NOT NULL,\n\
                 deletions INT8 NOT NULL,\n\
                 contig_count INT4 NOT NULL,\n\
                 fragment_count INT4 NOT NULL,\n\
                 align_block INT4 NOT NULL,\n\
                 align_pair_offset INT4 NOT NULL,\n\
                 PRIMARY KEY (plasmid_id, assembly_id)\n\
             );\n",
        );
    }
    if include_packed {
        sql.push_str(
            "CREATE TABLE IF NOT EXISTS jam_pages_by_plasmid (\n\
                 plasmid_id INT4 NOT NULL,\n\
                 page_index INT4 NOT NULL,\n\
                 pair_count INT4 NOT NULL,\n\
                 max_identity FLOAT8 NOT NULL,\n\
                 min_identity FLOAT8 NOT NULL,\n\
                 payload BYTEA NOT NULL,\n\
                 PRIMARY KEY (plasmid_id, page_index)\n\
             );\n\
             CREATE TABLE IF NOT EXISTS jam_pages_by_sample (\n\
                 assembly_id INT4 NOT NULL,\n\
                 page_index INT4 NOT NULL,\n\
                 pair_count INT4 NOT NULL,\n\
                 max_identity FLOAT8 NOT NULL,\n\
                 min_identity FLOAT8 NOT NULL,\n\
                 payload BYTEA NOT NULL,\n\
                 PRIMARY KEY (assembly_id, page_index)\n\
             );\n",
        );
    }
    sql.push_str(
        "-- Load dictionaries:\n\
         -- \\copy jam_plasmids FROM 'plasmids.pgbin' WITH (FORMAT binary)\n\
         -- \\copy jam_assemblies FROM 'assemblies.pgbin' WITH (FORMAT binary)\n",
    );
    if include_narrow {
        sql.push_str("-- \\copy jam_hits_narrow FROM 'hits_narrow.pgbin' WITH (FORMAT binary)\n");
    }
    if include_packed {
        sql.push_str(
            "-- \\copy jam_pages_by_plasmid FROM 'pages_by_plasmid.pgbin' WITH (FORMAT binary)\n\
             -- \\copy jam_pages_by_sample FROM 'pages_by_sample.pgbin' WITH (FORMAT binary)\n",
        );
    }
    sql
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    #[test]
    fn packed_page_round_trips() {
        let pairs = vec![
            PackedPageEntry {
                peer_id: 42,
                identity: 0.995,
                query_coverage: 0.98,
                covered_bases: 5_000,
                matches: 4_975,
                edits: 25,
                contig_count: 2,
                fragment_count: 3,
                align_block: 11,
                align_pair_offset: 7,
            },
            PackedPageEntry {
                peer_id: 99,
                identity: 0.9125,
                query_coverage: 0.85,
                covered_bases: 4_250,
                matches: 3_880,
                edits: 370,
                contig_count: 1,
                fragment_count: 1,
                align_block: 11,
                align_pair_offset: 8,
            },
        ];
        let payload = encode_packed_page(ORIENTATION_BY_PLASMID, &pairs);
        assert_eq!(payload.len(), 4 + 2 * PACKED_PAIR_BYTES);
        let (orientation, back) = decode_packed_page(&payload).unwrap();
        assert_eq!(orientation, ORIENTATION_BY_PLASMID);
        assert_eq!(back, pairs);
    }

    #[test]
    fn pgcopy_binary_round_trips() {
        let mut writer = PgCopyWriter::new(Vec::new()).unwrap();
        writer.begin_row(3).unwrap();
        writer.write_i32(7).unwrap();
        writer.write_f64(0.99).unwrap();
        writer.write_bytes(b"hello").unwrap();
        assert_eq!(writer.rows_written(), 1);
        let bytes = writer.finish().unwrap();

        let rows = decode_pgcopy_rows(Cursor::new(bytes)).unwrap();
        assert_eq!(rows.len(), 1);
        assert_eq!(rows[0].len(), 3);
        assert_eq!(
            i32::from_be_bytes(rows[0][0].as_ref().unwrap().as_slice().try_into().unwrap()),
            7
        );
        assert_eq!(
            f64::from_bits(u64::from_be_bytes(
                rows[0][1].as_ref().unwrap().as_slice().try_into().unwrap()
            )),
            0.99
        );
        assert_eq!(rows[0][2].as_deref(), Some(b"hello".as_slice()));
    }
}
