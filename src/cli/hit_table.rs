//! `jam hit-table`: memory-bounded streaming external-merge builder that converts binary or
//! JSONL/JSONL.gz screen outputs into a closeness-ordered seekable binary alignment store and
//! PostgreSQL `COPY BINARY` outputs (narrow rows and packed immutable 64-pair `bytea` pages in
//! both forward plasmid and reverse sample orientations).
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::CliError;
use crate::report::{DEFAULT_PAGE_SIZE, HitTableConfig, PostgresMode, build_hit_table};
use bytesize::ByteSize;
use clap::Args;
use std::path::PathBuf;

/// The options of `jam hit-table`.
#[derive(Debug, Args)]
pub struct HitTableArgs {
    /// Input screen files (native `--format bin` `.jambin`, `.jsonl`, or `.jsonl.gz`)
    #[arg(required = true)]
    inputs: Vec<PathBuf>,
    /// Output directory for `alignments.jambin`, `lookup.idx`, `*.pgbin`, `schema.sql`, and
    /// `census.json`
    #[arg(short, long)]
    output_dir: PathBuf,
    /// In-memory sort buffer budget before spilling sorted external-merge runs [default: 2GiB]
    #[arg(long, default_value = "2GiB")]
    memory: ByteSize,
    /// Pairs packed into each immutable PostgreSQL `bytea` page [default: 64]
    #[arg(long, default_value_t = DEFAULT_PAGE_SIZE)]
    page_size: usize,
    /// Pairs per zstd-seekable block inside `alignments.jambin` [default: --page-size]
    #[arg(long)]
    block_records: Option<usize>,
    /// Which PostgreSQL COPY BINARY tables to write: `both`, `packed`, or `narrow`
    #[arg(long, value_enum, default_value_t = PostgresMode::Both)]
    postgres_mode: PostgresMode,
}

/// Runs `jam hit-table`.
pub fn run(args: &HitTableArgs) -> Result<(), CliError> {
    if args.page_size == 0 || args.page_size > usize::from(u16::MAX) {
        return Err(CliError::Usage(format!(
            "--page-size must be between 1 and {}",
            u16::MAX
        )));
    }
    let block_records = args.block_records.unwrap_or(args.page_size);
    if block_records == 0 {
        return Err(CliError::Usage("--block-records must be at least 1".into()));
    }
    let config = HitTableConfig {
        inputs: args.inputs.clone(),
        output_dir: args.output_dir.clone(),
        memory_budget: usize::try_from(args.memory.as_u64()).unwrap_or(usize::MAX),
        page_size: args.page_size,
        block_records,
        postgres_mode: args.postgres_mode,
    };
    let census =
        build_hit_table(&config).map_err(|error| CliError::Output(std::io::Error::other(error)))?;
    println!(
        "jam hit-table: {} pairs ({} plasmids, {} assemblies), {} alignment blocks, {} forward pages, {} reverse pages",
        census.total_pairs,
        census.unique_plasmids,
        census.unique_assemblies,
        census.alignment_blocks,
        census.forward_pages,
        census.reverse_pages,
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::align::{Alignment, Interval, Strand, parse_cigar};
    use crate::decide::{Fragment, SelectedFragment};
    use crate::report::{
        BinaryScreenReader, BinaryScreenWriter, HitTableCensus, ORIENTATION_BY_PLASMID,
        ORIENTATION_BY_SAMPLE, decode_packed_page, decode_pgcopy_rows, read_lookup_index,
    };
    use crate::screen::{CompactEntry, ScreenContig, ScreenEntry};
    use std::fs::File;
    use std::io::Write;

    fn make_entry(plasmid: &str, assembly: &str, identity: f64, coverage: f64) -> ScreenEntry {
        let length = 1_000u64;
        let covered = (length as f64 * coverage).round() as u64;
        let matches = (covered as f64 * identity).round() as u64;
        let subs = covered.saturating_sub(matches);
        let cigar = if subs == 0 {
            format!("{matches}=")
        } else {
            format!("{matches}={subs}X")
        };
        let q_int = Interval::new(0, covered).unwrap();
        let c_int = Interval::new(100, 100 + covered).unwrap();
        ScreenEntry {
            kind: "entry",
            entry: plasmid.to_string(),
            entry_length: length,
            assembly: assembly.to_string(),
            covered_bases: covered,
            query_coverage: coverage,
            identity,
            matches,
            substitutions: subs,
            insertions: 0,
            deletions: 0,
            contigs: vec![ScreenContig {
                id: 0,
                name: format!("{assembly}_c0"),
                length: 10_000,
                aligned: covered,
                identity,
                score: coverage * identity,
                best_score: coverage * identity,
                entries: 1,
            }],
            primary: vec![SelectedFragment {
                new_bases: covered,
                fragment: Fragment {
                    contig_index: 0,
                    query_segments: vec![q_int],
                    alignment: Alignment {
                        score: matches as i32 * 2 - subs as i32 * 4,
                        strand: Strand::Forward,
                        query_interval: q_int,
                        contig_interval: c_int,
                        runs: parse_cigar(&cigar).unwrap(),
                    },
                },
            }],
            alternatives: Vec::new(),
            gaps: Vec::new(),
        }
    }

    /// End-to-end verification: native binary input + gzipped JSONL (`entry` and `pair`) ->
    /// `jam hit-table` with tiny memory budget forcing multi-run external spills -> closeness-ordered
    /// seekable alignment store + narrow and forward/reverse packed `PGCOPY` binary validation.
    #[test]
    fn hit_table_external_merge_and_pgcopy_round_trip() {
        let dir = tempfile::tempdir().unwrap();
        let bin_path = dir.path().join("part1.jambin");
        let gz_path = dir.path().join("part2.jsonl.gz");
        let out_dir = dir.path().join("out");

        // Write 30 entries across 3 plasmids and 10 assemblies into part1.jambin, and 15 more
        // (mix of full `entry` and compact `pair`) into part2.jsonl.gz.
        let mut bw = BinaryScreenWriter::new(File::create(&bin_path).unwrap()).unwrap();
        for a in 0..10 {
            let asm = format!("sample_{a:02}.fa");
            for p in 0..3 {
                let plasmid = format!("p{p}");
                let id = 0.90 + ((a * 7 + p * 3) % 10) as f64 * 0.01;
                let cov = 0.80 + (p as f64) * 0.05;
                bw.write_entry(&make_entry(&plasmid, &asm, id, cov))
                    .unwrap();
            }
        }
        bw.finish().unwrap();

        let mut gz = flate2::write::GzEncoder::new(
            File::create(&gz_path).unwrap(),
            flate2::Compression::fast(),
        );
        for a in 10..15 {
            let asm = format!("sample_{a:02}.fa");
            for p in 0..3 {
                let entry = make_entry(&format!("p{p}"), &asm, 0.91 + (a - 10) as f64 * 0.015, 0.9);
                if a % 2 == 0 {
                    writeln!(gz, "{}", serde_json::to_string(&entry).unwrap()).unwrap();
                } else {
                    let pair = CompactEntry::from(entry);
                    writeln!(gz, "{}", serde_json::to_string(&pair).unwrap()).unwrap();
                }
            }
        }
        gz.finish().unwrap();

        let args = HitTableArgs {
            inputs: vec![bin_path, gz_path],
            output_dir: out_dir.clone(),
            // Force multiple external spill runs in both forward and reverse passes.
            memory: ByteSize::b(2_048),
            page_size: 4,
            block_records: Some(4),
            postgres_mode: PostgresMode::Both,
        };
        run(&args).unwrap();

        let census: HitTableCensus =
            serde_json::from_str(&std::fs::read_to_string(out_dir.join("census.json")).unwrap())
                .unwrap();
        assert_eq!(census.total_pairs, 45);
        assert_eq!(census.unique_plasmids, 3);
        assert_eq!(census.unique_assemblies, 15);
        assert_eq!(census.narrow_rows, 45);
        // 3 plasmids * ceil(15 / 4) = 12 forward pages; 15 assemblies * ceil(3 / 4) = 15 reverse pages.
        assert_eq!(census.forward_pages, 12);
        assert_eq!(census.reverse_pages, 15);
        assert!(census.forward_spill_runs >= 2, "{census:?}");
        assert!(census.reverse_spill_runs >= 1, "{census:?}");

        // Verify schema.sql exists and names all expected tables.
        let ddl = std::fs::read_to_string(out_dir.join("schema.sql")).unwrap();
        assert!(ddl.contains("jam_hits_narrow"));
        assert!(ddl.contains("jam_pages_by_plasmid"));
        assert!(ddl.contains("jam_pages_by_sample"));

        // Verify lookup.idx maps every plasmid to contiguous blocks.
        let lookup = read_lookup_index(&out_dir.join("lookup.idx")).unwrap();
        assert_eq!(lookup.len(), 3);
        assert_eq!(lookup.iter().map(|r| r.pair_count).sum::<u64>(), 45);

        // Decode forward packed PGCOPY pages and verify closeness order + direct seekable reads
        // into `alignments.jambin`.
        let fwd_rows =
            decode_pgcopy_rows(File::open(out_dir.join("pages_by_plasmid.pgbin")).unwrap())
                .unwrap();
        assert_eq!(fwd_rows.len(), 12);
        let mut align_reader =
            BinaryScreenReader::open(File::open(out_dir.join("alignments.jambin")).unwrap())
                .unwrap();
        let mut last_plasmid = None;
        let mut prev_id = f32::INFINITY;
        let mut total_fwd = 0usize;
        for row in &fwd_rows {
            let pid = i32::from_be_bytes(row[0].as_ref().unwrap().as_slice().try_into().unwrap());
            let payload = row[5].as_ref().unwrap();
            let (orient, pairs) = decode_packed_page(payload).unwrap();
            assert_eq!(orient, ORIENTATION_BY_PLASMID);
            if last_plasmid != Some(pid) {
                last_plasmid = Some(pid);
                prev_id = f32::INFINITY;
            }
            for pair in pairs {
                assert!(pair.identity <= prev_id + 1e-6);
                prev_id = pair.identity;
                // Seek directly to this pair in `alignments.jambin` in 1 block read.
                let entry = align_reader
                    .read_entry(pair.align_block, pair.align_pair_offset)
                    .unwrap();
                assert_eq!(entry.covered_bases as u32, pair.covered_bases);
                assert!(!entry.primary.is_empty());
                total_fwd += 1;
            }
        }
        assert_eq!(total_fwd, 45);

        // Decode reverse packed PGCOPY pages and verify per-sample closeness order + alignment links.
        let rev_rows =
            decode_pgcopy_rows(File::open(out_dir.join("pages_by_sample.pgbin")).unwrap()).unwrap();
        assert_eq!(rev_rows.len(), 15);
        let mut total_rev = 0usize;
        for row in &rev_rows {
            let payload = row[5].as_ref().unwrap();
            let (orient, pairs) = decode_packed_page(payload).unwrap();
            assert_eq!(orient, ORIENTATION_BY_SAMPLE);
            let mut prev = f32::INFINITY;
            for pair in pairs {
                assert!(pair.identity <= prev + 1e-6);
                prev = pair.identity;
                let entry = align_reader
                    .read_entry(pair.align_block, pair.align_pair_offset)
                    .unwrap();
                assert_eq!(entry.matches as u32, pair.matches);
                total_rev += 1;
            }
        }
        assert_eq!(total_rev, 45);

        // Verify narrow PGCOPY rows match count.
        let narrow_rows =
            decode_pgcopy_rows(File::open(out_dir.join("hits_narrow.pgbin")).unwrap()).unwrap();
        assert_eq!(narrow_rows.len(), 45);
    }
}
