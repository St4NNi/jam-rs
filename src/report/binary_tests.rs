//! Round-trip and seekable random-access tests for the lossless binary screen format.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::*;
use crate::align::{Alignment, Interval, Strand, parse_cigar};
use crate::decide::{Fragment, SelectedFragment};
use crate::report::{decode_binary_cigar, encode_binary_cigar};
use crate::screen::ScreenContig;
use std::io::Cursor;

fn sample_entry(name: &str, assembly: &str, circular: bool) -> ScreenEntry {
    let primary_runs = parse_cigar("100=2X3I50=4D200=").unwrap();
    let alt_runs = parse_cigar("80=1X19=").unwrap();
    let q_interval = Interval::new(0, 355).unwrap();
    let q_segments = if circular {
        vec![
            Interval::new(300, 400).unwrap(),
            Interval::new(0, 255).unwrap(),
        ]
    } else {
        vec![q_interval]
    };
    ScreenEntry {
        kind: "entry",
        entry: name.to_string(),
        entry_length: 400,
        assembly: assembly.to_string(),
        covered_bases: 352,
        query_coverage: 352.0 / 400.0,
        identity: 350.0 / 359.0,
        matches: 350,
        substitutions: 2,
        insertions: 3,
        deletions: 4,
        contigs: vec![ScreenContig {
            id: 7,
            name: "contig_seven".into(),
            length: 12_345,
            aligned: 356,
            identity: 350.0 / 359.0,
            score: 0.0281,
            best_score: 0.0312,
            entries: 3,
        }],
        primary: vec![SelectedFragment {
            new_bases: 352,
            fragment: Fragment {
                contig_index: 7,
                query_segments: q_segments,
                alignment: Alignment {
                    score: 678,
                    strand: Strand::Reverse,
                    query_interval: q_interval,
                    contig_interval: Interval::new(1_000, 1_356).unwrap(),
                    runs: primary_runs,
                },
            },
        }],
        alternatives: vec![Fragment {
            contig_index: 7,
            query_segments: vec![Interval::new(10, 110).unwrap()],
            alignment: Alignment {
                score: 195,
                strand: Strand::Forward,
                query_interval: Interval::new(10, 110).unwrap(),
                contig_interval: Interval::new(5_000, 5_100).unwrap(),
                runs: alt_runs,
            },
        }],
        gaps: vec![Interval::new(355, 400).unwrap()],
    }
}

#[test]
fn binary_cigar_round_trips() {
    let runs = parse_cigar("1200=1X3I40000=2D5X").unwrap();
    let mut encoded = Vec::new();
    encode_binary_cigar(&runs, &mut encoded);
    let mut cursor = 0;
    let decoded = decode_binary_cigar(&encoded, &mut cursor).unwrap();
    assert_eq!(cursor, encoded.len());
    assert_eq!(decoded, runs);
}

#[test]
fn binary_screen_lossless_and_seekable() {
    let e1 = sample_entry("pA", "asm1.fa", false);
    let e2 = sample_entry("pB", "asm1.fa", true);
    let e3 = sample_entry("pA", "asm2.fa", false);
    let summary = AssemblySummary {
        kind: "assembly",
        assembly: "asm1.fa".into(),
        contigs: 10,
        bases: 500_000,
        reported_entries: 2,
        raw_reported_entries: Some(3),
        filtered_entries: 1,
        survey_seconds: 0.125,
        align_seconds: 0.375,
        ..AssemblySummary::default()
    };
    let failure = AssemblyFailure {
        kind: "failed",
        assembly: "broken.fa".into(),
        error: "corrupt gzip".into(),
    };

    let mut writer = BinaryScreenWriter::new(Vec::new())
        .unwrap()
        .with_block_records(2);
    assert_eq!(writer.write_entry(&e1).unwrap(), (0, 0));
    assert_eq!(writer.write_entry(&e2).unwrap(), (0, 1));
    assert_eq!(writer.write_entry(&e3).unwrap(), (1, 0));
    writer.write_summary(&summary).unwrap();
    writer.write_failure(&failure).unwrap();
    let bytes = writer.finish().unwrap();

    let mut reader = BinaryScreenReader::open(Cursor::new(bytes)).unwrap();
    assert_eq!(reader.entry_block_count(), 2);

    // Random-access read of a single pair by (entry_block, pair_offset).
    let got3 = reader.read_entry(1, 0).unwrap();
    assert_eq!(
        serde_json::to_string(&got3).unwrap(),
        serde_json::to_string(&e3).unwrap()
    );

    // Full sequential lossless round-trip of all entries, summaries, and failures.
    let mut entries = Vec::new();
    let mut summaries = Vec::new();
    let mut failures = Vec::new();
    reader
        .visit_all(|rec| {
            match rec {
                ScreenRecord::Entry(e) => entries.push(e),
                ScreenRecord::Summary(s) => summaries.push(s),
                ScreenRecord::Failure(f) => failures.push(f),
            }
            Ok(())
        })
        .unwrap();
    assert_eq!(entries.len(), 3);
    for (got, expected) in entries.iter().zip([&e1, &e2, &e3]) {
        assert_eq!(
            serde_json::to_string(got).unwrap(),
            serde_json::to_string(expected).unwrap()
        );
        assert_eq!(got.primary, expected.primary);
        assert_eq!(got.alternatives, expected.alternatives);
        assert_eq!(got.gaps, expected.gaps);
        assert_eq!(
            got.query_coverage.to_bits(),
            expected.query_coverage.to_bits()
        );
        assert_eq!(got.identity.to_bits(), expected.identity.to_bits());
    }
    assert_eq!(summaries, vec![summary]);
    assert_eq!(failures, vec![failure]);
}

#[test]
fn binary_screen_rejects_corrupt_footer_and_crc_and_flushes_by_bytes() {
    use super::super::binary_codec::{decode_entries_block, decode_seek_table};

    let e1 = sample_entry("pA", "asm1.fa", false);
    let e2 = sample_entry("pB", "asm2.fa", true);

    // Flushing by raw byte threshold splits entries into separate blocks even when block_records
    // is large, and block-local contig dictionaries still round-trip losslessly.
    let mut writer = BinaryScreenWriter::new(Vec::new())
        .unwrap()
        .with_block_records(1_000)
        .with_max_block_raw_bytes(64);
    assert_eq!(writer.write_entry(&e1).unwrap(), (0, 0));
    assert_eq!(writer.write_entry(&e2).unwrap(), (1, 0));
    let good = writer.finish().unwrap();

    let mut reader = BinaryScreenReader::open(Cursor::new(good.clone())).unwrap();
    assert_eq!(reader.entry_block_count(), 2);
    assert_eq!(
        reader.read_entry(0, 0).unwrap().contigs[0].name,
        "contig_seven"
    );
    assert_eq!(
        reader.read_entry(1, 0).unwrap().contigs[0].name,
        "contig_seven"
    );

    // Corrupting the EOF seek-table CRC-32 is rejected.
    let mut bad_crc = good.clone();
    let crc_pos = bad_crc.len() - FOOTER_BYTES + 16;
    bad_crc[crc_pos] ^= 0xff;
    assert!(matches!(
        BinaryScreenReader::open(Cursor::new(bad_crc)),
        Err(BinaryError::Corrupt("seek table CRC mismatch"))
    ));

    // Overflowing index_offset + index_comp_len in the footer is rejected cleanly via checked_add.
    let mut overflow_footer = good.clone();
    let off_pos = overflow_footer.len() - FOOTER_BYTES;
    overflow_footer[off_pos..off_pos + 8].copy_from_slice(&u64::MAX.to_le_bytes());
    assert!(matches!(
        BinaryScreenReader::open(Cursor::new(overflow_footer)),
        Err(BinaryError::Corrupt("seek table bounds overflow"))
    ));

    // index_offset inside file header is rejected.
    let mut header_off = good.clone();
    let off_pos = header_off.len() - FOOTER_BYTES;
    header_off[off_pos..off_pos + 8].copy_from_slice(&4u64.to_le_bytes());
    assert!(matches!(
        BinaryScreenReader::open(Cursor::new(header_off)),
        Err(BinaryError::Corrupt("seek table offset inside file header"))
    ));

    // Oversized index_raw_len is rejected before decompression allocates.
    let mut huge_raw = good.clone();
    let raw_pos = huge_raw.len() - FOOTER_BYTES + 8;
    huge_raw[raw_pos..raw_pos + 4].copy_from_slice(&u32::MAX.to_le_bytes());
    assert!(matches!(
        BinaryScreenReader::open(Cursor::new(huge_raw)),
        Err(BinaryError::Corrupt(
            "seek table exceeds maximum allowed size"
        ))
    ));

    // Trailing garbage in seek table and entries block is rejected.
    let mut seek_with_garbage = vec![0u8; 4]; // 0 entries
    seek_with_garbage.push(0x99);
    assert!(matches!(
        decode_seek_table(&seek_with_garbage),
        Err(BinaryError::Corrupt(_))
    ));
    let mut entries_with_garbage = vec![0u8]; // 0 local contigs
    entries_with_garbage.extend_from_slice(&0u32.to_le_bytes()); // 0 entries
    entries_with_garbage.push(0x42);
    assert!(matches!(
        decode_entries_block(&entries_with_garbage, &[], &[]),
        Err(BinaryError::Corrupt("trailing bytes in entries block"))
    ));
}
