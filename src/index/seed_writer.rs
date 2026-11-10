//! Writes the seeds of an index file bucket by bucket: each part goes to a temporary file, and
//! both are joined behind the header and the bucket table at the end; the manifest follows.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::bits::u32_at;
use super::pages::{PartLayout, PartTable};
use super::seed_file::{
    BUCKET_BITS_AT, CRCS_AT, ENTRIES_AT, HEADER_BYTES, HEADER_CRC_AT, KEY_BITS_AT, MAGIC,
    MANIFEST_AT, PAGE_BITS, PAGE_BITS_AT, SECTIONS, SEED_KEY_BITS, UNIT_CHECK_BYTES, VERSION,
    VERSION_AT, unit_check,
};
use super::{AtPath, IndexError};
use sha2::{Digest, Sha256};
use std::fs::File;
use std::io::{BufWriter, Read, Seek, SeekFrom, Write};
use std::ops::Range;
use std::os::unix::fs::FileExt;
use std::path::{Path, PathBuf};

/// The shape of a seeds file, fixed before its first bucket.
#[derive(Clone, Copy, Debug)]
pub(crate) struct SeedFileShape {
    pub(crate) bucket_bits: u32,
    /// Bytes per page, as a power of two.
    pub(crate) page_bits: u32,
    pub(crate) entries: u64,
    /// Whether the locator part is written.
    pub(crate) locators: bool,
}

/// One part, written to its own temporary file.
struct PartFile {
    file: BufWriter<File>,
    path: PathBuf,
    layout: PartLayout,
    crc: crc32fast::Hasher,
}

impl PartFile {
    fn create(path: PathBuf, page_bits: u32) -> Result<Self, IndexError> {
        let file = File::create_new(&path).at(&path)?;
        Ok(Self {
            file: BufWriter::with_capacity(1 << 20, file),
            path,
            layout: PartLayout::new(page_bits),
            crc: crc32fast::Hasher::new(),
        })
    }

    /// Appends bucket `index` and its CRC-32, after the padding that keeps it within a page.
    fn push(&mut self, bucket: &[u8], index: u32) -> Result<(), IndexError> {
        let check = (!bucket.is_empty()).then(|| unit_check(index, bucket));
        let check = check.as_ref().map_or(&[][..], |check| &check[..]);
        let length = (bucket.len() + check.len()) as u64;
        let padding = vec![0u8; self.layout.place(length) as usize];
        for bytes in [&padding[..], bucket, check] {
            self.file.write_all(bytes).at(&self.path)?;
            self.crc.update(bytes);
        }
        Ok(())
    }

    fn finish(self) -> Result<FinishedPart, IndexError> {
        let path = self.path;
        let mut file = self
            .file
            .into_inner()
            .map_err(|error| error.into_error())
            .at(&path)?;
        file.seek(SeekFrom::Start(0)).at(&path)?;
        Ok(FinishedPart {
            bytes: self.layout.written(),
            table: self.layout.finish(),
            crc: self.crc.finalize(),
            file,
        })
    }
}

/// Writes a seeds file; buckets come in ascending order.
pub(crate) struct SeedWriter {
    path: PathBuf,
    shape: SeedFileShape,
    sketch: PartFile,
    locators: Option<PartFile>,
    next_bucket: usize,
    seeds: u64,
    locations: u64,
    _temporary: tempfile::TempDir,
}

impl SeedWriter {
    /// Creates the file at `path`, with temporary files in `temporary_directory`.
    pub(crate) fn create(
        path: &Path,
        temporary_directory: &Path,
        shape: SeedFileShape,
    ) -> Result<Self, IndexError> {
        if !PAGE_BITS.contains(&shape.page_bits) {
            return Err(IndexError::Input("pages must be 64 bytes to 64 KiB".into()));
        }
        let temporary = tempfile::Builder::new()
            .prefix("jam-seeds")
            .tempdir_in(temporary_directory)
            .at(temporary_directory)?;
        let part = |name: &str| PartFile::create(temporary.path().join(name), shape.page_bits);
        let sketch = part("sketch")?;
        let locators = shape.locators.then(|| part("locators")).transpose()?;
        File::create_new(path).at(path)?;
        Ok(Self {
            path: path.to_path_buf(),
            shape,
            sketch,
            locators,
            next_bucket: 0,
            seeds: 0,
            locations: 0,
            _temporary: temporary,
        })
    }

    /// Appends the sketch bucket and the locator bucket of `bucket`; buckets skipped since the
    /// last one are empty. The locator bucket is ignored without a locator part.
    pub(crate) fn push_bucket(
        &mut self,
        bucket: usize,
        sketch: &[u8],
        locators: &[u8],
    ) -> Result<(), IndexError> {
        if bucket < self.next_bucket || bucket >= 1 << self.shape.bucket_bits {
            return Err(IndexError::format("seeds buckets out of order"));
        }
        while self.next_bucket < bucket {
            self.push_one(&[], &[])?;
        }
        self.push_one(sketch, locators)
    }

    fn push_one(&mut self, sketch: &[u8], locators: &[u8]) -> Result<(), IndexError> {
        self.seeds += u64::from(u32_at(sketch, 0).unwrap_or_default());
        let index = self.next_bucket as u32;
        self.sketch.push(sketch, index)?;
        if let Some(part) = &mut self.locators {
            self.locations += u64::from(u32_at(locators, 4).unwrap_or_default());
            part.push(locators, index)?;
        }
        self.next_bucket += 1;
        Ok(())
    }

    /// Writes the color sets (encoded, in id order), the contig tables (encoded, in entry order;
    /// ignored without a locator part), the header and the table, and joins the parts into the
    /// file.
    pub(crate) fn finish(
        mut self,
        color_sets: &[impl AsRef<[u8]>],
        contig_tables: &[Vec<u8>],
    ) -> Result<WrittenSeeds, IndexError> {
        while self.next_bucket < 1 << self.shape.bucket_bits {
            self.push_one(&[], &[])?;
        }
        let header = HeaderFields {
            shape: self.shape,
            seeds: self.seeds,
            locations: self.locations,
            color_sets: color_sets.len() as u64,
        };
        let sketch = self.sketch.finish()?;
        let locators = self.locators.map(PartFile::finish).transpose()?;
        let mut table = Vec::new();
        sketch.table.encode(&mut table);
        if let Some(part) = &locators {
            part.table.encode(&mut table);
        }
        let mut offsets = Vec::with_capacity(8 * (color_sets.len() + 1));
        let mut set_bytes = 0u64;
        offsets.extend_from_slice(&0u64.to_le_bytes());
        let mut set_crc = crc32fast::Hasher::new();
        let checks: Vec<_> = (color_sets.iter().enumerate())
            .map(|(id, set)| unit_check(id as u32, set.as_ref()))
            .collect();
        for (set, check) in color_sets.iter().zip(&checks) {
            set_bytes += (set.as_ref().len() + UNIT_CHECK_BYTES) as u64;
            set_crc.update(set.as_ref());
            set_crc.update(check);
            offsets.extend_from_slice(&set_bytes.to_le_bytes());
        }
        let page = 1u64 << self.shape.page_bits;
        let mut sections = [(0u64, 0u64); SECTIONS];
        sections[0] = (HEADER_BYTES, table.len() as u64);
        let sketch_at = (HEADER_BYTES + table.len() as u64).next_multiple_of(page);
        sections[1] = (sketch_at, sketch.bytes);
        sections[2] = (
            (sketch_at + sketch.bytes).next_multiple_of(8),
            offsets.len() as u64,
        );
        sections[3] = (sections[2].0 + offsets.len() as u64, set_bytes);
        let sets_end = sections[3].0 + set_bytes;
        sections[4] = match &locators {
            Some(part) => (sets_end.next_multiple_of(page), part.bytes),
            None => (sets_end, 0),
        };
        let tables = match &locators {
            Some(_) => encode_tables(contig_tables, self.shape.entries)?,
            None => Vec::new(),
        };
        let locators_end = sections[4].0 + sections[4].1;
        sections[5] = (locators_end.next_multiple_of(8), tables.len() as u64);
        if locators.is_none() {
            sections[5].0 = locators_end;
        }
        let crcs = [
            crc32fast::hash(&table),
            sketch.crc,
            crc32fast::hash(&offsets),
            set_crc.finalize(),
            locators.as_ref().map_or(0, |part| part.crc),
            crc32fast::hash(&tables),
        ];
        let pages = [
            sketch.table.page_count() as u64,
            locators
                .as_ref()
                .map_or(0, |part| part.table.page_count() as u64),
        ];
        let header = header.encode(&sections, &crcs, pages);
        let path = &self.path;
        let mut out = Output {
            file: BufWriter::with_capacity(1 << 20, File::create(path).at(path)?),
            written: 0,
            digest: Sha256::new(),
        };
        out.put(0, &header).at(path)?;
        out.put(sections[0].0, &table).at(path)?;
        out.copy(sections[1].0, sketch).at(path)?;
        out.put(sections[2].0, &offsets).at(path)?;
        for (set, check) in color_sets.iter().zip(&checks) {
            out.put(out.written, set.as_ref()).at(path)?;
            out.put(out.written, check).at(path)?;
        }
        let locators_written = locators.is_some();
        if let Some(part) = locators {
            out.copy(sections[4].0, part).at(path)?;
            out.put(sections[5].0, &tables).at(path)?;
        }
        let file = (out.file.into_inner())
            .map_err(|error| error.into_error())
            .at(path)?;
        let part = |at: usize| sections[at].0..sections[at].0 + sections[at].1;
        Ok(WrittenSeeds {
            file,
            path: path.clone(),
            header,
            end: out.written,
            sha256: hex::encode(out.digest.finalize()),
            sketch_part: part(1).start..part(3).end,
            locator_part: locators_written.then(|| part(4).start..part(5).end),
        })
    }
}

/// The seeds of an index file, written up to the manifest.
pub(crate) struct WrittenSeeds {
    file: File,
    path: PathBuf,
    header: Vec<u8>,
    end: u64,
    /// The SHA-256 digest of the bytes after the header, lower case hex.
    pub(crate) sha256: String,
    pub(crate) sketch_part: Range<u64>,
    pub(crate) locator_part: Option<Range<u64>>,
}

impl WrittenSeeds {
    /// Appends the manifest and names its bytes in the header.
    pub(crate) fn append_manifest(mut self, manifest: &[u8]) -> Result<(), IndexError> {
        let path = &self.path;
        self.file.write_all_at(manifest, self.end).at(path)?;
        let fields = [self.end, manifest.len() as u64];
        for (index, value) in fields.into_iter().enumerate() {
            let at = MANIFEST_AT + 8 * index;
            self.header[at..at + 8].copy_from_slice(&value.to_le_bytes());
        }
        let crc = crc32fast::hash(manifest).to_le_bytes();
        self.header[MANIFEST_AT + 16..MANIFEST_AT + 20].copy_from_slice(&crc);
        let header_crc = crc32fast::hash(&self.header[..HEADER_CRC_AT]);
        self.header[HEADER_CRC_AT..].copy_from_slice(&header_crc.to_le_bytes());
        self.file.write_all_at(&self.header, 0).at(path)?;
        self.file.sync_all().at(path)
    }
}

/// The contig tables section: where each table starts within it, then where the last ends
/// (u64 each), then the tables, each with its CRC-32.
fn encode_tables(tables: &[Vec<u8>], entries: u64) -> Result<Vec<u8>, IndexError> {
    if tables.len() as u64 != entries {
        return Err(IndexError::format("a contig table for every entry"));
    }
    let mut section = Vec::new();
    let mut at = 8 * (tables.len() as u64 + 1);
    section.extend_from_slice(&at.to_le_bytes());
    for table in tables {
        at += (table.len() + UNIT_CHECK_BYTES) as u64;
        section.extend_from_slice(&at.to_le_bytes());
    }
    for (entry, table) in tables.iter().enumerate() {
        section.extend_from_slice(table);
        section.extend_from_slice(&unit_check(entry as u32, table));
    }
    Ok(section)
}

/// A finished part: its table, bytes and CRC-32, and its file ready to be read from the start.
struct FinishedPart {
    table: PartTable,
    bytes: u64,
    crc: u32,
    file: File,
}

/// The file being joined, with the bytes written so far and the digest of those after the
/// header.
struct Output {
    file: BufWriter<File>,
    written: u64,
    digest: Sha256,
}

impl Output {
    /// Writes zero bytes up to `at`, then `bytes`.
    fn put(&mut self, at: u64, bytes: &[u8]) -> std::io::Result<()> {
        let padding = vec![0u8; at.saturating_sub(self.written) as usize];
        for part in [&padding[..], bytes] {
            self.file.write_all(part)?;
            if self.written >= HEADER_BYTES {
                self.digest.update(part);
            }
        }
        self.written = at.max(self.written) + bytes.len() as u64;
        Ok(())
    }

    /// Writes zero bytes up to `at`, then the bytes of a finished part.
    fn copy(&mut self, at: u64, mut part: FinishedPart) -> std::io::Result<()> {
        self.put(at, &[])?;
        let mut buffer = vec![0u8; 1 << 20];
        loop {
            let read = part.file.read(&mut buffer)?;
            if read == 0 {
                return Ok(());
            }
            self.put(self.written, &buffer[..read])?;
        }
    }
}

/// The counts that the header holds besides the sections.
struct HeaderFields {
    shape: SeedFileShape,
    seeds: u64,
    locations: u64,
    color_sets: u64,
}

impl HeaderFields {
    /// The header of the file with these sections, CRC-32s and page rows per part.
    fn encode(
        &self,
        sections: &[(u64, u64); SECTIONS],
        crcs: &[u32; SECTIONS],
        pages: [u64; 2],
    ) -> Vec<u8> {
        let mut header = vec![0u8; HEADER_BYTES as usize];
        header[..16].copy_from_slice(&MAGIC);
        header[VERSION_AT..VERSION_AT + 4].copy_from_slice(&VERSION.to_le_bytes());
        header[BUCKET_BITS_AT] = self.shape.bucket_bits as u8;
        header[KEY_BITS_AT] = SEED_KEY_BITS as u8;
        header[PAGE_BITS_AT] = self.shape.page_bits as u8;
        let counts = [
            self.shape.entries,
            self.seeds,
            self.color_sets,
            self.locations,
            pages[0],
            pages[1],
        ];
        let fields = counts
            .into_iter()
            .chain(sections.iter().flat_map(|&(offset, bytes)| [offset, bytes]));
        for (index, value) in fields.enumerate() {
            let at = ENTRIES_AT + 8 * index;
            header[at..at + 8].copy_from_slice(&value.to_le_bytes());
        }
        for (index, crc) in crcs.iter().enumerate() {
            let at = CRCS_AT + 4 * index;
            header[at..at + 4].copy_from_slice(&crc.to_le_bytes());
        }
        let header_crc = crc32fast::hash(&header[..HEADER_CRC_AT]);
        header[HEADER_CRC_AT..].copy_from_slice(&header_crc.to_le_bytes());
        header
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::index::buckets::{encode_locator_bucket, encode_sketch_bucket};
    use crate::index::contig_table::ContigTable;
    use crate::index::seed_file::SeedFile;
    use crate::index::seed_file::{ColorSetId, encode_color_set};
    use crate::storage::{LocalFile, ReadAt};
    use crate::test_support::rng;
    use rand::RngExt;
    use std::collections::BTreeMap;
    use std::sync::Arc;

    /// The most bytes of one lent span in the tests of mapped reads, so they map many spans.
    const MAP_BYTES: u64 = 4 << 10;

    /// Random stored seeds by key: color set id and, per entry of the set, seed locations.
    type Seeds = BTreeMap<u64, (u32, Vec<Vec<u32>>)>;

    fn random_seeds(bucket_bits: u32) -> (Seeds, Vec<Vec<u32>>) {
        let mut draws = rng(0x5eed + u64::from(bucket_bits));
        let sets: Vec<Vec<u32>> = (0..300)
            .map(|_| {
                let mut set: Vec<u32> = (0..draws.random_range(1..21))
                    .map(|_| draws.random_range(0..5000))
                    .collect();
                set.sort_unstable();
                set.dedup();
                set
            })
            .collect();
        let mut seeds = Seeds::new();
        for _ in 0..20_000 {
            let key = draws.random::<u64>() >> (64 - SEED_KEY_BITS);
            let id = match draws.random_range(0..10) {
                0 => draws.random_range(0..300),
                _ => draws.random_range(0..4),
            };
            let locations = (sets[id as usize].iter())
                .map(|_| {
                    let mut values: Vec<u32> = (0..draws.random_range(1..4))
                        .map(|_| draws.random_range(0..1 << 20))
                        .collect();
                    values.sort_unstable();
                    values.dedup();
                    values
                })
                .collect();
            seeds.insert(key, (id as u32, locations));
        }
        (seeds, sets)
    }

    /// A contig table per entry, with contigs of the entry number plus one and seven bases.
    fn contig_tables(entries: u64) -> Vec<Vec<u8>> {
        (0..entries)
            .map(|entry| {
                let mut bytes = Vec::new();
                ContigTable::new([entry + 1, 7], Vec::new()).encode(&mut bytes);
                bytes
            })
            .collect()
    }

    /// Writes the seeds into a file in `directory` and opens it from RAM.
    fn write(directory: &Path, seeds: &Seeds, sets: &[Vec<u32>], shape: SeedFileShape) -> SeedFile {
        let path = directory.join(format!("seeds-{}", shape.page_bits));
        let mut writer = SeedWriter::create(&path, directory, shape).unwrap();
        let check_bits = SEED_KEY_BITS - shape.bucket_bits;
        let bucket_of = |key: &u64| key >> check_bits;
        let all: Vec<_> = seeds.iter().collect();
        for group in all.chunk_by(|a, b| bucket_of(a.0) == bucket_of(b.0)) {
            let mut sketch = Vec::new();
            let checks: Vec<(u64, u32)> = (group.iter())
                .map(|(key, (id, _))| (**key & ((1 << check_bits) - 1), *id))
                .collect();
            encode_sketch_bucket(&checks, check_bits, &mut sketch);
            let seed_pairs: Vec<u32> = group.iter().map(|(_, (_, l))| l.len() as u32).collect();
            let lists = group.iter().flat_map(|(_, (_, lists))| lists);
            let pair_locations: Vec<u32> = lists.clone().map(|list| list.len() as u32).collect();
            let values: Vec<u32> = lists.flatten().copied().collect();
            let mut locators = Vec::new();
            encode_locator_bucket(&seed_pairs, &pair_locations, &values, &mut locators);
            let bucket = bucket_of(group[0].0) as usize;
            writer.push_bucket(bucket, &sketch, &locators).unwrap();
        }
        let encoded: Vec<Vec<u8>> = (sets.iter())
            .map(|set| {
                let mut bytes = Vec::new();
                encode_color_set(set, &mut bytes);
                bytes
            })
            .collect();
        let written = writer.finish(&encoded, &contig_tables(shape.entries));
        written.unwrap().append_manifest(b"{}").unwrap();
        SeedFile::open(Arc::new(std::fs::read(&path).unwrap())).unwrap()
    }

    #[test]
    fn seeds_read_back() {
        let directory = tempfile::tempdir().unwrap();
        for (bucket_bits, page_bits, locators) in [(10, 16, true), (12, 6, true), (8, 12, false)] {
            let (seeds, sets) = random_seeds(bucket_bits);
            let shape = SeedFileShape {
                bucket_bits,
                page_bits,
                entries: 5000,
                locators,
            };
            let file = write(directory.path(), &seeds, &sets, shape);
            file.verify_checksums().unwrap();
            assert_eq!(file.seed_count(), seeds.len() as u64);
            assert_eq!(file.has_locators(), locators);
            let mut keys: Vec<u64> = seeds.keys().flat_map(|key| [*key, key ^ 1]).collect();
            keys.sort_unstable();
            keys.dedup();
            let found = file.find_seeds(&keys).unwrap();
            let ids = found.iter().flatten().map(|seed| seed.color_set);
            let read = file.read_color_sets(ids).unwrap();
            let mut wanted = Vec::new();
            for (key, seed) in keys.iter().zip(&found) {
                let Some((id, lists)) = seeds.get(key) else {
                    assert_eq!(*seed, None);
                    continue;
                };
                let seed = seed.unwrap();
                assert_eq!(seed.color_set, ColorSetId(*id));
                assert_eq!(read.entries(seed.color_set), Some(&sets[*id as usize][..]));
                wanted.push((seed, lists));
            }
            if !locators {
                assert!(file.read_locator_buckets(&[0], |_, _| Ok(())).is_err());
                assert!(file.contig_table(0).is_err());
                continue;
            }
            for entry in [0, 17, 4999] {
                let table = file.contig_table(entry).unwrap();
                assert_eq!(
                    table.starts(),
                    &[0, u64::from(entry) + 1, u64::from(entry) + 8]
                );
            }
            assert!(file.contig_table(5000).is_err());
            let mut buckets: Vec<u32> = wanted.iter().map(|(seed, _)| seed.bucket).collect();
            buckets.dedup();
            let mut next = 0;
            file.read_locator_buckets(&buckets, |bucket, part| {
                while let Some((seed, lists)) = wanted.get(next).filter(|w| w.0.bucket == bucket) {
                    for (rank, list) in lists.iter().enumerate() {
                        let mut out = Vec::new();
                        part.locations(seed.place, rank as u32, &mut out).unwrap();
                        assert_eq!(&out, list);
                    }
                    next += 1;
                }
                Ok(())
            })
            .unwrap();
            assert_eq!(next, wanted.len());
        }
    }

    /// A local file lends its mapped bytes to the reads of seeds, color sets and locations, and
    /// they give what the reads of a copy give.
    #[test]
    fn mapped_reads_same() {
        let directory = tempfile::tempdir().unwrap();
        let (seeds, sets) = random_seeds(10);
        let shape = SeedFileShape {
            bucket_bits: 10,
            page_bits: 12,
            entries: 5000,
            locators: true,
        };
        let copied = write(directory.path(), &seeds, &sets, shape);
        let local = LocalFile::open(directory.path().join("seeds-12")).unwrap();
        assert!(local.with_mapped(0, 8, &mut |_| {}));
        let mapped = SeedFile::open(Arc::new(local))
            .unwrap()
            .with_map_bytes(MAP_BYTES);
        let keys: Vec<u64> = seeds.keys().flat_map(|key| [*key, key + 1]).collect();
        let found = copied.find_seeds(&keys).unwrap();
        assert_eq!(mapped.find_seeds(&keys).unwrap(), found);
        let ids: Vec<ColorSetId> = found.iter().flatten().map(|seed| seed.color_set).collect();
        let (one, two) = (
            copied.read_color_sets(ids.clone()),
            mapped.read_color_sets(ids.clone()),
        );
        let (one, two) = (one.unwrap(), two.unwrap());
        assert!(
            ids.iter()
                .all(|&id| one.entries(id).is_some() && one.entries(id) == two.entries(id))
        );
        let mut buckets: Vec<u32> = found.iter().flatten().map(|seed| seed.bucket).collect();
        buckets.dedup();
        let locations = |file: &SeedFile| {
            let mut all = Vec::new();
            file.read_locator_buckets(&buckets, |bucket, part| {
                for seed in found.iter().flatten().filter(|seed| seed.bucket == bucket) {
                    let mut out = Vec::new();
                    part.locations(seed.place, 0, &mut out).unwrap();
                    all.push(out);
                }
                Ok(())
            })
            .unwrap();
            all
        };
        assert_eq!(locations(&mapped), locations(&copied));
    }

    /// A source in memory that lends its bytes, and the longest read it lent and copied.
    struct Lending(Vec<u8>, [std::sync::atomic::AtomicU64; 2]);

    impl ReadAt for Lending {
        fn read_exact_at(&self, offset: u64, buffer: &mut [u8]) -> std::io::Result<()> {
            self.1[1].fetch_max(buffer.len() as u64, std::sync::atomic::Ordering::Relaxed);
            self.0.read_exact_at(offset, buffer)
        }

        fn size(&self) -> u64 {
            self.0.len() as u64
        }

        fn with_mapped(&self, offset: u64, length: u64, visit: &mut dyn FnMut(&[u8])) -> bool {
            self.1[0].fetch_max(length, std::sync::atomic::Ordering::Relaxed);
            let bytes = &self.0[offset as usize..(offset + length) as usize];
            visit(bytes);
            true
        }
    }

    /// The spans a source still lends, and each hint, lent span and copied read as (kind,
    /// offset, length).
    type Calls = (usize, Vec<(u8, u64, u64)>);

    /// A source in memory that lends its first spans, then refuses, and records its calls.
    struct Recording(Vec<u8>, std::sync::Mutex<Calls>);

    impl ReadAt for Recording {
        fn read_exact_at(&self, offset: u64, buffer: &mut [u8]) -> std::io::Result<()> {
            let length = buffer.len() as u64;
            self.1.lock().unwrap().1.push((b'r', offset, length));
            self.0.read_exact_at(offset, buffer)
        }

        fn size(&self) -> u64 {
            self.0.len() as u64
        }

        fn will_need(&self, offset: u64, length: u64) {
            self.1.lock().unwrap().1.push((b'h', offset, length));
        }

        fn with_mapped(&self, offset: u64, length: u64, visit: &mut dyn FnMut(&[u8])) -> bool {
            let mut calls = self.1.lock().unwrap();
            if calls.0 == 0 {
                return false;
            }
            calls.0 -= 1;
            calls.1.push((b'm', offset, length));
            drop(calls);
            visit(&self.0[offset as usize..(offset + length) as usize]);
            true
        }
    }

    /// The hints, lent spans and copied reads of seed, color set and locator reads stay as
    /// they are: spans are lent until the source refuses one, then joined groups are read.
    #[test]
    fn reads_and_lends_kept() {
        let directory = tempfile::tempdir().unwrap();
        let (seeds, sets) = random_seeds(10);
        let shape = SeedFileShape {
            bucket_bits: 10,
            page_bits: 12,
            entries: 5000,
            locators: true,
        };
        write(directory.path(), &seeds, &sets, shape);
        let bytes = std::fs::read(directory.path().join("seeds-12")).unwrap();
        let source = Arc::new(Recording(bytes, Default::default()));
        let file = SeedFile::open(source.clone())
            .unwrap()
            .with_map_bytes(MAP_BYTES);
        *source.1.lock().unwrap() = (3, Vec::new());
        let keys: Vec<u64> = seeds.keys().step_by(7).copied().collect();
        let found = file.find_seeds(&keys).unwrap();
        let ids: Vec<ColorSetId> = found.iter().flatten().map(|seed| seed.color_set).collect();
        source.1.lock().unwrap().0 = 2;
        file.read_color_sets(ids).unwrap();
        let mut buckets: Vec<u32> = found.iter().flatten().map(|seed| seed.bucket).collect();
        buckets.dedup();
        source.1.lock().unwrap().0 = 1;
        file.read_locator_buckets(&buckets, |_, _| Ok(())).unwrap();
        let calls = std::mem::take(&mut source.1.lock().unwrap().1);
        let count = |kind: u8| calls.iter().filter(|call| call.0 == kind).count();
        let bytes = |kind: u8| {
            (calls.iter())
                .filter(|call| call.0 == kind)
                .map(|c| c.2)
                .sum::<u64>()
        };
        let digest = (calls.iter()).fold(0u64, |digest, &(kind, offset, length)| {
            let call = u64::from(kind) ^ offset.rotate_left(8) ^ length.rotate_left(40);
            digest.rotate_left(5) ^ call
        });
        let counts = b"hmr".map(|kind| (count(kind), bytes(kind)));
        let expected = [(5, 2_203_630), (6, 21_584), (4, 2_201_222)];
        assert_eq!((counts, digest), (expected, 12_782_411_946_241_026_716));
    }

    /// A bucket larger than one mapping is read as a copy, and the others are lent, with the
    /// stored seeds of a copy of the whole file.
    #[test]
    fn large_unit_copied() {
        let directory = tempfile::tempdir().unwrap();
        let check_bits = SEED_KEY_BITS - 8;
        // Three thousand seeds in bucket 5, and one in each of a few others.
        let in_five = (0..3_000u64).map(|at| (5 << check_bits) | (at * 7_919_993));
        let others = [1u64, 9, 200].map(|bucket| bucket << check_bits);
        let seeds: Seeds = (in_five.chain(others))
            .map(|key| (key, (0, vec![vec![(key % 1_000) as u32]])))
            .collect();
        let shape = SeedFileShape {
            bucket_bits: 8,
            page_bits: 12,
            entries: 2,
            locators: true,
        };
        let copied = write(directory.path(), &seeds, &[vec![1]], shape);
        let bytes = std::fs::read(directory.path().join("seeds-12")).unwrap();
        let lending = Arc::new(Lending(bytes, Default::default()));
        let file = SeedFile::open(lending.clone())
            .unwrap()
            .with_map_bytes(MAP_BYTES);
        lending
            .1
            .iter()
            .for_each(|most| most.store(0, std::sync::atomic::Ordering::Relaxed));
        let keys: Vec<u64> = seeds.keys().copied().collect();
        let found = file.find_seeds(&keys).unwrap();
        assert_eq!(found, copied.find_seeds(&keys).unwrap());
        assert!(found.iter().all(Option::is_some));
        let [lent, read] = lending
            .1
            .each_ref()
            .map(|most| most.load(std::sync::atomic::Ordering::Relaxed));
        assert!(lent > 0 && lent <= MAP_BYTES, "{lent}");
        assert!(read > MAP_BYTES, "{read}");
    }

    /// A flipped check-value bit in a singleton sketch bucket fails the lookup; without the
    /// bucket's CRC-32 it would only miss the seed.
    #[test]
    fn bucket_damage_found() {
        let directory = tempfile::tempdir().unwrap();
        let key = 0x0aa_5555_1234;
        let seeds: Seeds = [(key, (0, vec![vec![5]]))].into();
        let shape = SeedFileShape {
            bucket_bits: 8,
            page_bits: 10,
            entries: 2,
            locators: true,
        };
        let file = write(directory.path(), &seeds, &[vec![1]], shape);
        assert!(file.find_seeds(&[key]).unwrap()[0].is_some());
        let check_bits = SEED_KEY_BITS - 8;
        let mut bucket = Vec::new();
        encode_sketch_bucket(
            &[(key & ((1 << check_bits) - 1), 0)],
            check_bits,
            &mut bucket,
        );
        let mut bytes = std::fs::read(directory.path().join("seeds-10")).unwrap();
        bytes[(file.sketch_part().start as usize) + bucket.len() - 1] ^= 1;
        let damaged = SeedFile::open(Arc::new(bytes)).unwrap();
        assert!(matches!(
            damaged.find_seeds(&[key]),
            Err(IndexError::Checksum(_))
        ));
    }

    #[test]
    fn damage_found() {
        let directory = tempfile::tempdir().unwrap();
        let (seeds, sets) = random_seeds(9);
        let shape = SeedFileShape {
            bucket_bits: 9,
            page_bits: 10,
            entries: 5000,
            locators: true,
        };
        write(directory.path(), &seeds, &sets, shape);
        let bytes = std::fs::read(directory.path().join("seeds-10")).unwrap();
        for at in [20, 300, bytes.len() / 2, bytes.len() - 3] {
            let mut damaged = bytes.clone();
            damaged[at] ^= 0x10;
            let opened = SeedFile::open(Arc::new(damaged));
            assert!(opened.is_err() || opened.unwrap().verify_checksums().is_err());
        }
        let cut = bytes[..bytes.len() - 1].to_vec();
        assert!(SeedFile::open(Arc::new(cut)).is_err());
        assert!(Arc::new(bytes).size() > 0);
    }
}
