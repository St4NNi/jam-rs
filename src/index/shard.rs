//! An open shard: its manifest, the seeds file, and the packed sequences on request, read from
//! a local directory or an S3 prefix.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::IndexError;
use super::contig_table::ContigTable;
use super::manifest::{EntryRecord, Manifest, SequenceRecord};
#[cfg(test)]
use super::manifest::{sha256_range, verify_source};
use super::packed::{self, PackedSequence};
#[cfg(test)]
use super::seed_file::HEADER_BYTES;
use super::seed_file::SeedFile;
use super::sources::{IndexHead, Location, ShardFiles, ShardOptions};
use crate::storage::SliceSource;
use serde::Serialize;
use std::ops::Range;
#[cfg(test)]
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::time::Instant;

/// Decoded contig tables kept for the next uses of their entries, shared by all shards opened
/// with it, within one budget in bytes. A table larger than the budget is never kept.
pub struct ContigTables {
    tables: foyer::Cache<(u64, u32), Arc<ContigTable>>,
    bytes: usize,
}

impl ContigTables {
    /// Tables that hold at most `bytes` bytes together.
    pub fn new(bytes: usize) -> Self {
        // One part, so the budget bounds all tables together and not each part of it.
        let tables = foyer::CacheBuilder::new(bytes.max(1))
            .with_shards(1)
            .with_weighter(|_: &(u64, u32), table: &Arc<ContigTable>| table.memory_bytes())
            .build();
        Self { tables, bytes }
    }

    /// The budget in bytes.
    pub fn bytes(&self) -> usize {
        self.bytes
    }

    /// The bytes that the kept tables take.
    #[cfg(test)]
    pub(crate) fn usage(&self) -> usize {
        self.tables.usage()
    }

    fn get(&self, shard: u64, entry: u32) -> Option<Arc<ContigTable>> {
        (self.tables.get(&(shard, entry))).map(|kept| Arc::clone(kept.value()))
    }

    /// Keeps `table` if it fits the budget; older tables make room for it.
    fn keep(&self, shard: u64, entry: u32, table: &Arc<ContigTable>) {
        if table.memory_bytes() <= self.bytes {
            self.tables.insert((shard, entry), Arc::clone(table));
        }
    }
}

/// The number that the next shard opened takes, so shards share one table budget.
static NEXT_SHARD: AtomicU64 = AtomicU64::new(0);

/// Sizes and counts of a shard, for `jam stats`.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq, Serialize)]
pub struct ShardStats {
    /// Entries of the shard.
    pub entries: u64,
    /// Contigs of all entries.
    pub contigs: u64,
    /// Bases of all entries.
    pub bases: u64,
    /// Stored seeds of the sketch.
    pub seeds: u64,
    /// Distinct color sets of the sketch.
    pub color_sets: u64,
    /// Seed locations of all entries.
    pub seed_locations: u64,
    /// Bytes of the sketch part of the seeds file.
    pub sketch_bytes: u64,
    /// Bytes of the locator part of the seeds file, 0 without it.
    pub locator_bytes: u64,
    /// Bytes of the packed sequences of all entries.
    pub packed_bytes: u64,
}

/// A shard opened from a local directory or an S3 prefix.
pub struct Shard {
    files: ShardFiles,
    head: IndexHead,
    seeds: SeedFile,
    /// Wall seconds that opening took.
    open_seconds: f64,
    /// Whether a search has reported `open_seconds` already.
    open_reported: AtomicBool,
    /// The checked contig tables that the shards opened with them keep, so the queries of a run
    /// decode the table of an entry they all reach once; `None` keeps none.
    tables: Option<Arc<ContigTables>>,
    /// The number of the shard in `tables`.
    number: u64,
}

impl Shard {
    /// Whether an S3 object was found replaced since the shard was opened. Its reads then fail
    /// until the shard is opened again, with a new manifest.
    pub fn is_stale(&self) -> bool {
        self.files.is_stale()
    }

    /// Opens the local index file at `path`, with its sequence file next to it.
    #[cfg(test)]
    pub fn open(path: &Path) -> Result<Self, IndexError> {
        let location = Location::File(path.to_path_buf());
        Self::open_with(&location, &ShardOptions::default())
    }

    /// Opens the shard at `location` as `options` say. Only headers and sizes are checked;
    /// `verify` reads everything.
    pub fn open_with(location: &Location, options: &ShardOptions) -> Result<Self, IndexError> {
        Self::open_with_head(location, options, location.head()?)
    }

    /// Opens the shard at `location` as `options` say, with the head of its seeds file already
    /// read.
    pub fn open_with_head(
        location: &Location,
        options: &ShardOptions,
        head: IndexHead,
    ) -> Result<Self, IndexError> {
        let started = Instant::now();
        let files = ShardFiles::new(location, options, &head)?;
        let manifest = &head.manifest;
        let parameters = manifest.parameters;
        let entries = manifest.entries.len() as u64;
        let seeds = SeedFile::open(files.open_seeds()?)?;
        if seeds.entry_count() != entries
            || seeds.bucket_bits() != u32::from(parameters.bucket_bits)
            || seeds.seed_count() != manifest.stored_seeds
            || seeds.sketch_part() != manifest.sketch_part
            || seeds.locator_part() != manifest.locator_part
            || seeds.manifest_range().end != head.bytes
        {
            return Err(IndexError::format(
                "the seeds file differs from the manifest",
            ));
        }
        Ok(Self {
            files,
            head,
            seeds,
            open_seconds: started.elapsed().as_secs_f64(),
            open_reported: AtomicBool::new(false),
            tables: options.tables.clone(),
            number: NEXT_SHARD.fetch_add(1, Ordering::Relaxed),
        })
    }

    /// The SHA-256 digest of the manifest, which names this version of the shard.
    #[cfg(test)]
    pub fn digest(&self) -> &str {
        &self.head.digest
    }

    /// The head of the seeds file: manifest, digest, size and name.
    #[cfg(test)]
    pub fn head(&self) -> &IndexHead {
        &self.head
    }

    /// Wall seconds that opening the shard took, the first time they are asked for, then 0: a
    /// shard kept open, as by a server, counts its open once.
    pub fn take_open_seconds(&self) -> f64 {
        match self.open_reported.swap(true, Ordering::Relaxed) {
            false => self.open_seconds,
            true => 0.0,
        }
    }

    /// The manifest of the shard.
    pub fn manifest(&self) -> &Manifest {
        &self.head.manifest
    }

    /// The RAM of the block cache that the shard is read through, if any.
    pub fn cache_ram(&self) -> Option<u64> {
        self.files.cache_ram()
    }

    /// The seeds file (stages 1 and 2).
    pub fn seed_file(&self) -> &SeedFile {
        &self.seeds
    }

    /// The local path of the sequence file of an entry; an error when it lies on S3.
    #[cfg(test)]
    pub fn sequence_path(&self, entry: u32) -> Result<PathBuf, IndexError> {
        let (record, sequence) = self.packed_record(entry)?;
        self.files.sequence_path(sequence.file).ok_or_else(|| {
            IndexError::Input(format!("the packed sequence of {} is on S3", record.name))
        })
    }

    /// The contig table of an entry from the locator part of the seeds file, checked against
    /// the manifest.
    pub fn contig_table(&self, entry: u32) -> Result<ContigTable, IndexError> {
        let (record, _) = self.packed_record(entry)?;
        let table = self.seeds.contig_table(entry)?;
        if table.contig_count() as u64 != record.contigs || table.bases() != record.bases {
            return Err(IndexError::format(format!(
                "the contig table of {} differs from the manifest",
                record.name
            )));
        }
        Ok(table)
    }

    /// Opens the packed sequence of an entry (stage 3) with its contig table. Its header is
    /// checked by the first read.
    pub fn packed(&self, entry: u32) -> Result<PackedSequence, IndexError> {
        let kept = (self.tables.as_ref()).and_then(|tables| tables.get(self.number, entry));
        let table = match kept {
            Some(table) => table,
            None => {
                let table = Arc::new(self.contig_table(entry)?);
                if let Some(tables) = &self.tables {
                    tables.keep(self.number, entry, &table);
                }
                table
            }
        };
        let (_, sequence) = self.packed_record(entry)?;
        let file = self.files.sequence(sequence.file)?;
        let source = SliceSource::new(file, sequence.range())?;
        Ok(PackedSequence::open(Arc::new(source), table))
    }

    /// Asks for the header page and the stored blocks of bases `ranges` (entry coordinates) of
    /// the packed sequence of an entry, so later reads find them. It never changes what is read.
    pub fn will_need_bases(&self, entry: u32, ranges: impl IntoIterator<Item = Range<u64>>) {
        let Ok((record, sequence)) = self.packed_record(entry) else {
            return;
        };
        let Ok(file) = self.files.sequence(sequence.file) else {
            return;
        };
        if let Ok(source) = SliceSource::new(file, sequence.range()) {
            packed::will_need_bases(&source, record.bases, ranges);
        }
    }

    /// Checks the SHA-256 digest of the seeds and of every sequence file, and the checksums of
    /// every section and of the manifest.
    #[cfg(test)]
    pub fn verify(&self) -> Result<(), IndexError> {
        let file = self.files.open_seeds_uncached()?;
        let seeds = HEADER_BYTES..self.seeds.manifest_range().start;
        if sha256_range(file.as_ref(), seeds)? != self.manifest().seeds_sha256 {
            return Err(IndexError::Checksum(
                "the seeds differ from the manifest".into(),
            ));
        }
        self.seeds.verify_checksums()?;
        for file in 0..self.manifest().sequence_files.len() {
            let (source, record) = self.files.open_uncached(file)?;
            verify_source(source.as_ref(), record)?;
        }
        Ok(())
    }

    /// Sizes and counts of the shard.
    pub fn stats(&self) -> ShardStats {
        let entries = &self.manifest().entries;
        ShardStats {
            entries: entries.len() as u64,
            contigs: entries.iter().map(|entry| entry.contigs).sum(),
            bases: entries.iter().map(|entry| entry.bases).sum(),
            seeds: self.manifest().stored_seeds,
            color_sets: self.manifest().color_sets,
            seed_locations: self.manifest().seed_locations,
            sketch_bytes: part_bytes(Some(&self.manifest().sketch_part)),
            locator_bytes: part_bytes(self.manifest().locator_part.as_ref()),
            packed_bytes: (entries.iter().filter_map(|entry| entry.sequence.as_ref()))
                .map(|sequence| sequence.bytes)
                .sum(),
        }
    }

    /// The manifest record of an entry and where its packed sequence lies; an error for a shard
    /// built with the sketch part only.
    fn packed_record(&self, entry: u32) -> Result<(&EntryRecord, &SequenceRecord), IndexError> {
        let record = (self.manifest().entries.get(entry as usize))
            .ok_or_else(|| IndexError::Input(format!("entry {entry} is not in this shard")))?;
        let sequence = record.sequence.as_ref().ok_or_else(|| {
            IndexError::Input("the shard was built with the sketch part only".into())
        })?;
        Ok((record, sequence))
    }
}

/// Bytes of a part of the seeds file, 0 without it.
fn part_bytes(part: Option<&std::ops::Range<u64>>) -> u64 {
    part.map_or(0, |part| part.end - part.start)
}
