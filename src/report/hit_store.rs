//! Memory-bounded streaming external-merge builder for `jam hit-table`: reads native binary
//! screen files and JSONL/JSONL.gz inputs, builds closeness-ordered zstd-seekable binary
//! alignment stores plus narrow and packed 64-pair `bytea` PostgreSQL `COPY BINARY` outputs
//! (forward plasmid-ordered and reverse sample-ordered), schema DDL, and exact census JSON.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::binary::{BinaryError, BinaryScreenWriter};
use super::binary_codec::{decode_entries_block, encode_single_entry_block};
use super::hit_input::stream_screen_entries;
use super::hit_merge::{
    ForwardRecord, REVERSE_STUB_BYTES, ReverseStub, merge_forward_runs, merge_reverse_runs,
    spill_forward_run, spill_reverse_run,
};
use super::pgcopy::{
    DEFAULT_PAGE_SIZE, ORIENTATION_BY_PLASMID, ORIENTATION_BY_SAMPLE, PackedPageEntry,
    PgCopyWriter, encode_packed_page, postgres_schema_sql,
};
use serde::{Deserialize, Serialize};
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use tempfile::NamedTempFile;

/// Which PostgreSQL COPY BINARY table outputs to generate.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq, clap::ValueEnum)]
pub enum PostgresMode {
    /// Emit both narrow pair rows and packed immutable 64-pair `bytea` pages.
    #[default]
    Both,
    /// Emit only packed immutable `bytea` pages (forward by plasmid and reverse by sample).
    Packed,
    /// Emit only narrow pair rows.
    Narrow,
}

impl PostgresMode {
    pub fn write_packed(self) -> bool {
        matches!(self, Self::Both | Self::Packed)
    }

    pub fn write_narrow(self) -> bool {
        matches!(self, Self::Both | Self::Narrow)
    }
}

/// Configuration for `build_hit_table`.
#[derive(Clone, Debug)]
pub struct HitTableConfig {
    pub inputs: Vec<PathBuf>,
    pub output_dir: PathBuf,
    /// Maximum in-memory run buffer before spilling a sorted run to disk.
    pub memory_budget: usize,
    /// Pairs packed into each immutable `bytea` page (default 64).
    pub page_size: usize,
    /// Entries per zstd block inside closeness-ordered `alignments.jambin` (defaults to
    /// `page_size` so one UI page resolves in 1 to 2 block reads).
    pub block_records: usize,
    pub postgres_mode: PostgresMode,
}

impl Default for HitTableConfig {
    fn default() -> Self {
        Self {
            inputs: Vec::new(),
            output_dir: PathBuf::new(),
            memory_budget: 2 << 30,
            page_size: DEFAULT_PAGE_SIZE,
            block_records: DEFAULT_PAGE_SIZE,
            postgres_mode: PostgresMode::Both,
        }
    }
}

/// Exact census counts emitted to `census.json`.
#[derive(Clone, Debug, Default, Eq, PartialEq, Serialize, Deserialize)]
pub struct HitTableCensus {
    pub total_pairs: u64,
    pub unique_plasmids: u64,
    pub unique_assemblies: u64,
    pub alignment_blocks: u64,
    pub narrow_rows: u64,
    pub forward_pages: u64,
    pub reverse_pages: u64,
    pub forward_spill_runs: u64,
    pub reverse_spill_runs: u64,
}

/// Compact per-plasmid block directory entry written to `lookup.idx`.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Serialize, Deserialize)]
pub struct PlasmidBlockRange {
    pub plasmid_id: u32,
    pub first_block: u32,
    pub last_block: u32,
    pub pair_count: u64,
}

#[derive(Default)]
struct Interner {
    map: HashMap<String, u32>,
    list: Vec<String>,
}

impl Interner {
    fn intern(&mut self, value: &str) -> u32 {
        if let Some(&id) = self.map.get(value) {
            return id;
        }
        let id = self.list.len() as u32;
        let owned = value.to_string();
        self.map.insert(owned.clone(), id);
        self.list.push(owned);
        id
    }
}

/// Runs the full memory-bounded streaming external-merge hit-table build and returns exact census
/// counts.
pub fn build_hit_table(config: &HitTableConfig) -> Result<HitTableCensus, BinaryError> {
    if config.page_size == 0 || config.page_size > usize::from(u16::MAX) {
        return Err(BinaryError::Corrupt(
            "page_size must be between 1 and 65535",
        ));
    }
    if config.block_records == 0 {
        return Err(BinaryError::Corrupt("block_records must be at least 1"));
    }
    std::fs::create_dir_all(&config.output_dir)?;
    let budget = config.memory_budget.max(1024);
    let page_size = config.page_size;
    let block_records = config.block_records;

    let mut plasmids = Interner::default();
    let mut assemblies = Interner::default();

    // Pass 1: stream all input files, intern plasmid/assembly dictionaries, spill sorted closeness
    // runs when RAM hits `budget`. Contig names stay block-local inside each encoded entry.
    let mut run_buf: Vec<ForwardRecord> = Vec::new();
    let mut run_bytes = 0usize;
    let mut forward_runs: Vec<NamedTempFile> = Vec::new();
    for path in &config.inputs {
        stream_screen_entries(path, |entry| {
            let plasmid_id = plasmids.intern(&entry.entry);
            let assembly_id = assemblies.intern(&entry.assembly);
            let contig_count = u32::try_from(entry.contigs.len())
                .map_err(|_| BinaryError::Corrupt("contig count exceeds u32::MAX"))?;
            let fragment_count = u32::try_from(entry.primary.len() + entry.alternatives.len())
                .map_err(|_| BinaryError::Corrupt("fragment count exceeds u32::MAX"))?;
            let encoded_entry = encode_single_entry_block(&entry, plasmid_id, assembly_id);
            let rec = ForwardRecord {
                plasmid_id,
                assembly_id,
                identity: entry.identity,
                query_coverage: entry.query_coverage,
                covered_bases: entry.covered_bases,
                matches: entry.matches,
                substitutions: entry.substitutions,
                insertions: entry.insertions,
                deletions: entry.deletions,
                contig_count,
                fragment_count,
                encoded_entry,
            };
            run_bytes += rec.approx_bytes();
            run_buf.push(rec);
            if run_bytes >= budget {
                forward_runs.push(spill_forward_run(&mut run_buf, &config.output_dir)?);
                run_bytes = 0;
            }
            Ok(())
        })?;
    }
    // Spill any remaining forward buffer before Pass 2 begins so forward and reverse buffers
    // never concurrently occupy double peak RAM.
    if !run_buf.is_empty() {
        if !forward_runs.is_empty() || config.postgres_mode.write_packed() {
            forward_runs.push(spill_forward_run(&mut run_buf, &config.output_dir)?);
            run_buf.shrink_to_fit();
        } else {
            run_buf.sort_by(ForwardRecord::cmp_closeness);
        }
    }

    write_dictionary_pgcopy(&config.output_dir.join("plasmids.pgbin"), &plasmids.list)?;
    write_dictionary_pgcopy(
        &config.output_dir.join("assemblies.pgbin"),
        &assemblies.list,
    )?;

    // Pass 2: k-way external merge of forward closeness-ordered stream -> write
    // `alignments.jambin`, `lookup.idx`, `hits_narrow.pgbin`, `pages_by_plasmid.pgbin`, and
    // feed reverse stubs into bounded reverse external sort.
    let mut align_writer = BinaryScreenWriter::new(BufWriter::new(File::create(
        config.output_dir.join("alignments.jambin"),
    )?))?
    .with_block_records(block_records);
    let mut narrow_writer = config
        .postgres_mode
        .write_narrow()
        .then(|| {
            PgCopyWriter::new(BufWriter::new(File::create(
                config.output_dir.join("hits_narrow.pgbin"),
            )?))
        })
        .transpose()?;
    let mut fwd_page_writer = config
        .postgres_mode
        .write_packed()
        .then(|| {
            PgCopyWriter::new(BufWriter::new(File::create(
                config.output_dir.join("pages_by_plasmid.pgbin"),
            )?))
        })
        .transpose()?;

    let mut census = HitTableCensus {
        unique_plasmids: plasmids.list.len() as u64,
        unique_assemblies: assemblies.list.len() as u64,
        forward_spill_runs: forward_runs.len() as u64,
        ..HitTableCensus::default()
    };
    let mut lookup: Vec<PlasmidBlockRange> = Vec::new();
    let mut fwd_pager = PageAccumulator::new(ORIENTATION_BY_PLASMID, page_size);
    let mut rev_buf: Vec<ReverseStub> = Vec::new();
    let mut rev_runs: Vec<NamedTempFile> = Vec::new();
    let rev_cap = (budget / REVERSE_STUB_BYTES).max(16);

    merge_forward_runs(&mut run_buf, forward_runs, &config.output_dir, |rec| {
        let mut entries =
            decode_entries_block(&rec.encoded_entry, &plasmids.list, &assemblies.list)?;
        let entry = entries
            .pop()
            .ok_or(BinaryError::Corrupt("empty decoded run record"))?;
        let (align_block, align_pair_offset) = align_writer.write_entry(&entry)?;
        census.total_pairs += 1;

        match lookup.last_mut() {
            Some(last) if last.plasmid_id == rec.plasmid_id => {
                last.last_block = align_block;
                last.pair_count += 1;
            }
            _ => lookup.push(PlasmidBlockRange {
                plasmid_id: rec.plasmid_id,
                first_block: align_block,
                last_block: align_block,
                pair_count: 1,
            }),
        }

        if let Some(narrow) = narrow_writer.as_mut() {
            narrow.begin_row(13)?;
            narrow.write_i32(pg_i32(rec.plasmid_id)?)?;
            narrow.write_i32(pg_i32(rec.assembly_id)?)?;
            narrow.write_f64(rec.identity)?;
            narrow.write_f64(rec.query_coverage)?;
            narrow.write_i64(pg_i64(rec.covered_bases)?)?;
            narrow.write_i64(pg_i64(rec.matches)?)?;
            narrow.write_i64(pg_i64(rec.substitutions)?)?;
            narrow.write_i64(pg_i64(rec.insertions)?)?;
            narrow.write_i64(pg_i64(rec.deletions)?)?;
            narrow.write_i32(pg_i32(rec.contig_count)?)?;
            narrow.write_i32(pg_i32(rec.fragment_count)?)?;
            narrow.write_i32(pg_i32(align_block)?)?;
            narrow.write_i32(pg_i32(align_pair_offset)?)?;
        }

        let edits = u32::try_from(
            rec.substitutions
                .saturating_add(rec.insertions)
                .saturating_add(rec.deletions),
        )
        .unwrap_or(u32::MAX);
        let covered_u32 = u32::try_from(rec.covered_bases).unwrap_or(u32::MAX);
        let matches_u32 = u32::try_from(rec.matches).unwrap_or(u32::MAX);
        let packed_contigs = u16::try_from(rec.contig_count).unwrap_or(u16::MAX);
        let packed_fragments = u16::try_from(rec.fragment_count).unwrap_or(u16::MAX);

        if let Some(writer) = fwd_page_writer.as_mut() {
            let item = PackedPageEntry {
                peer_id: rec.assembly_id,
                identity: rec.identity as f32,
                query_coverage: rec.query_coverage as f32,
                covered_bases: covered_u32,
                matches: matches_u32,
                edits,
                contig_count: packed_contigs,
                fragment_count: packed_fragments,
                align_block,
                align_pair_offset,
            };
            fwd_pager.push(rec.plasmid_id, rec.identity, item, writer)?;
        }

        if config.postgres_mode.write_packed() {
            rev_buf.push(ReverseStub {
                assembly_id: rec.assembly_id,
                plasmid_id: rec.plasmid_id,
                identity: rec.identity,
                query_coverage: rec.query_coverage,
                covered_bases: covered_u32,
                matches: matches_u32,
                edits,
                contig_count: packed_contigs,
                fragment_count: packed_fragments,
                align_block,
                align_pair_offset,
            });
            if rev_buf.len() >= rev_cap {
                rev_runs.push(spill_reverse_run(&mut rev_buf, &config.output_dir)?);
            }
        }
        Ok(())
    })?;

    census.alignment_blocks = u64::from(align_writer.entry_blocks_written());
    align_writer.finish()?;
    if let Some(narrow) = narrow_writer {
        census.narrow_rows = narrow.rows_written();
        narrow.finish()?;
    }
    if let Some(mut writer) = fwd_page_writer {
        fwd_pager.flush(&mut writer)?;
        census.forward_pages = writer.rows_written();
        writer.finish()?;
    }

    // Pass 3: k-way external merge of reverse sample-ordered stubs -> `pages_by_sample.pgbin`.
    if config.postgres_mode.write_packed() {
        census.reverse_spill_runs = rev_runs.len() as u64;
        if !rev_buf.is_empty() {
            rev_buf.sort_by(ReverseStub::cmp_reverse);
        }
        let mut rev_page_writer = PgCopyWriter::new(BufWriter::new(File::create(
            config.output_dir.join("pages_by_sample.pgbin"),
        )?))?;
        let mut rev_pager = PageAccumulator::new(ORIENTATION_BY_SAMPLE, page_size);
        merge_reverse_runs(&mut rev_buf, rev_runs, &config.output_dir, |stub| {
            let item = PackedPageEntry {
                peer_id: stub.plasmid_id,
                identity: stub.identity as f32,
                query_coverage: stub.query_coverage as f32,
                covered_bases: stub.covered_bases,
                matches: stub.matches,
                edits: stub.edits,
                contig_count: stub.contig_count,
                fragment_count: stub.fragment_count,
                align_block: stub.align_block,
                align_pair_offset: stub.align_pair_offset,
            };
            rev_pager.push(stub.assembly_id, stub.identity, item, &mut rev_page_writer)?;
            Ok(())
        })?;
        rev_pager.flush(&mut rev_page_writer)?;
        census.reverse_pages = rev_page_writer.rows_written();
        rev_page_writer.finish()?;
    }

    let lookup_bytes = postcard::to_allocvec(&lookup)?;
    std::fs::write(config.output_dir.join("lookup.idx"), lookup_bytes)?;
    let schema = postgres_schema_sql(
        config.postgres_mode.write_packed(),
        config.postgres_mode.write_narrow(),
    );
    std::fs::write(config.output_dir.join("schema.sql"), schema)?;
    let census_json = serde_json::to_string_pretty(&census)
        .map_err(|_| BinaryError::Corrupt("failed to serialize census JSON"))?;
    std::fs::write(config.output_dir.join("census.json"), census_json)?;
    Ok(census)
}

/// Reads the compact per-plasmid alignment block directory written to `lookup.idx`.
pub fn read_lookup_index(path: &Path) -> Result<Vec<PlasmidBlockRange>, BinaryError> {
    let bytes = std::fs::read(path)?;
    Ok(postcard::from_bytes(&bytes)?)
}

fn pg_i32(value: u32) -> Result<i32, BinaryError> {
    i32::try_from(value).map_err(|_| BinaryError::Corrupt("PostgreSQL INT4 overflow"))
}

fn pg_i64(value: u64) -> Result<i64, BinaryError> {
    i64::try_from(value).map_err(|_| BinaryError::Corrupt("PostgreSQL INT8 overflow"))
}

fn write_dictionary_pgcopy(path: &Path, values: &[String]) -> Result<(), BinaryError> {
    let mut writer = PgCopyWriter::new(BufWriter::new(File::create(path)?))?;
    for (id, name) in values.iter().enumerate() {
        let id = i32::try_from(id).map_err(|_| BinaryError::Corrupt("dictionary INT4 overflow"))?;
        writer.begin_row(2)?;
        writer.write_i32(id)?;
        writer.write_bytes(name.as_bytes())?;
    }
    writer.finish()?;
    Ok(())
}

struct PageAccumulator {
    orientation: u8,
    page_size: usize,
    current_key: Option<u32>,
    page_index: i32,
    max_identity: f64,
    min_identity: f64,
    items: Vec<PackedPageEntry>,
}

impl PageAccumulator {
    fn new(orientation: u8, page_size: usize) -> Self {
        Self {
            orientation,
            page_size,
            current_key: None,
            page_index: 0,
            max_identity: 0.0,
            min_identity: 1.0,
            items: Vec::with_capacity(page_size),
        }
    }

    fn push<W: Write>(
        &mut self,
        key: u32,
        identity: f64,
        item: PackedPageEntry,
        writer: &mut PgCopyWriter<W>,
    ) -> std::io::Result<()> {
        if self.current_key.is_some_and(|prev| prev != key) {
            self.flush(writer)?;
            self.page_index = 0;
        }
        self.current_key = Some(key);
        if self.items.is_empty() {
            self.max_identity = identity;
            self.min_identity = identity;
        } else {
            self.max_identity = self.max_identity.max(identity);
            self.min_identity = self.min_identity.min(identity);
        }
        self.items.push(item);
        if self.items.len() >= self.page_size {
            self.flush(writer)?;
            self.page_index += 1;
        }
        Ok(())
    }

    fn flush<W: Write>(&mut self, writer: &mut PgCopyWriter<W>) -> std::io::Result<()> {
        let Some(key) = self.current_key else {
            return Ok(());
        };
        if self.items.is_empty() {
            return Ok(());
        }
        let payload = encode_packed_page(self.orientation, &self.items);
        let pg_key = i32::try_from(key)
            .map_err(|_| std::io::Error::other("packed page key exceeds INT4"))?;
        let pg_count = i32::try_from(self.items.len())
            .map_err(|_| std::io::Error::other("packed page count exceeds INT4"))?;
        writer.begin_row(6)?;
        writer.write_i32(pg_key)?;
        writer.write_i32(self.page_index)?;
        writer.write_i32(pg_count)?;
        writer.write_f64(self.max_identity)?;
        writer.write_f64(self.min_identity)?;
        writer.write_bytes(&payload)?;
        self.items.clear();
        Ok(())
    }
}
