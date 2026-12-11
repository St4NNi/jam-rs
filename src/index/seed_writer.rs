//! Writes the seeds of an index file bucket by bucket: main and overflow sketch buckets stream
//! directly into the final file with zero sketch temp copy, while optional locator buckets stream
//! to temporary files and append after the sketch directory; the manifest follows.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::bits::u32_at;
use super::color_offsets::encode_color_offsets;
use super::pages::{PartLayout, PartTable};
use super::seed_file::{
    BUCKET_BITS_AT, CRCS_AT, ENTRIES_AT, FILTER_BITS, FILTER_BITS_AT, FILTER_KIND_AT,
    GATE_RANKS_AT, HEADER_BYTES, HEADER_CRC_AT, KEY_BITS_AT, KEY_KIND_AT, MAGIC, MANIFEST_AT,
    OVERFLOW_BUCKET_BITS_AT, OVERFLOW_KEY_AT, OverflowFilter, PAGE_BITS, PAGE_BITS_AT, PAGES_AT,
    ROTATED_HASH, SECTIONS, SECTIONS_AT, SEED_HEADER_BYTES, SPLIT_BLOOM, VERSION, VERSION_AT,
};
use super::{AtPath, IndexError};
use crate::seeds::KeyWidths;
use crate::storage::S3MultipartUpload;
use sha2::{Digest, Sha256};
use std::fs::File;
use std::io::{BufWriter, Read, Seek, SeekFrom, Write};
use std::ops::Range;
use std::os::unix::fs::FileExt;
use std::path::{Path, PathBuf};

/// Static zero page for padding writes without per-bucket heap allocations.
static ZERO_PAGE: [u8; 65_536] = [0u8; 65_536];

/// The shape of a seeds file, fixed before its first bucket.
#[derive(Clone, Copy, Debug)]
pub(crate) struct SeedFileShape {
    pub(crate) bucket_bits: u32,
    /// Overflow bucket bits (0 when there are no overflow seeds).
    pub(crate) overflow_bucket_bits: u32,
    /// Bits of the keys of each tier, at least the bucket bits of the tier.
    pub(crate) widths: KeyWidths,
    /// Bytes per page, as a power of two.
    pub(crate) page_bits: u32,
    /// The gate ranks of the seed scheme (0 when k > w).
    pub(crate) gate_ranks: u16,
    pub(crate) entries: u64,
    /// Whether the locator part is written.
    pub(crate) locators: bool,
}

/// Computes one CRC-32 per page (`1 << page_bits` bytes) of a streamed section.
struct PageCrcAccumulator {
    page_bytes: usize,
    in_page: usize,
    current: crc32fast::Hasher,
    crcs: Vec<u32>,
}

impl PageCrcAccumulator {
    fn new(page_bits: u32) -> Self {
        Self {
            page_bytes: 1usize << page_bits,
            in_page: 0,
            current: crc32fast::Hasher::new(),
            crcs: Vec::new(),
        }
    }

    fn update(&mut self, mut bytes: &[u8]) {
        while !bytes.is_empty() {
            let take = bytes.len().min(self.page_bytes - self.in_page);
            self.current.update(&bytes[..take]);
            self.in_page += take;
            bytes = &bytes[take..];
            if self.in_page == self.page_bytes {
                let finished = std::mem::replace(&mut self.current, crc32fast::Hasher::new());
                self.crcs.push(finished.finalize());
                self.in_page = 0;
            }
        }
    }

    fn finish(mut self) -> Vec<u32> {
        if self.in_page > 0 {
            self.crcs.push(self.current.finalize());
        }
        self.crcs
    }
}

/// Streams a bucket part directly into an open `Output`, tracking its `PartLayout`, section
/// CRC-32, and per-page CRC-32s.
struct DirectPart {
    start: u64,
    layout: PartLayout,
    crc: crc32fast::Hasher,
    page_crcs: PageCrcAccumulator,
}

impl DirectPart {
    fn new(start: u64, page_bits: u32) -> Self {
        Self {
            start,
            layout: PartLayout::new(page_bits),
            crc: crc32fast::Hasher::new(),
            page_crcs: PageCrcAccumulator::new(page_bits),
        }
    }

    fn push(&mut self, bucket: &[u8], out: &mut Output, path: &Path) -> Result<(), IndexError> {
        let (crc, page_crcs) = (&mut self.crc, &mut self.page_crcs);
        let mut emit = |bytes: &[u8]| {
            crc.update(bytes);
            page_crcs.update(bytes);
            out.write_bytes(bytes).at(path)
        };
        self.layout.place(bucket.len() as u64, &mut emit)?;
        if !bucket.is_empty() {
            emit(bucket)?;
        }
        Ok(())
    }

    fn finish(mut self, out: &mut Output, path: &Path) -> Result<FinishedDirectPart, IndexError> {
        let table = self.layout.finish(|bytes| {
            self.crc.update(bytes);
            self.page_crcs.update(bytes);
            out.write_bytes(bytes).at(path)
        })?;
        Ok(FinishedDirectPart {
            start: self.start,
            bytes: table.byte_len(),
            table,
            crc: self.crc.finalize(),
            page_crcs: self.page_crcs.finish(),
        })
    }
}

struct FinishedDirectPart {
    start: u64,
    bytes: u64,
    table: PartTable,
    crc: u32,
    page_crcs: Vec<u32>,
}

/// One locator part written to a temporary file while sketch buckets stream into the final file.
struct PartFile {
    file: BufWriter<File>,
    path: PathBuf,
    layout: PartLayout,
    crc: crc32fast::Hasher,
    page_crcs: PageCrcAccumulator,
}

impl PartFile {
    fn create(path: PathBuf, page_bits: u32) -> Result<Self, IndexError> {
        let file = File::create_new(&path).at(&path)?;
        Ok(Self {
            file: BufWriter::with_capacity(1 << 20, file),
            path,
            layout: PartLayout::new(page_bits),
            crc: crc32fast::Hasher::new(),
            page_crcs: PageCrcAccumulator::new(page_bits),
        })
    }

    fn push(&mut self, bucket: &[u8]) -> Result<(), IndexError> {
        let (crc, page_crcs) = (&mut self.crc, &mut self.page_crcs);
        let (file, path) = (&mut self.file, &self.path);
        let mut emit = |bytes: &[u8]| {
            crc.update(bytes);
            page_crcs.update(bytes);
            file.write_all(bytes).at(path)
        };
        self.layout.place(bucket.len() as u64, &mut emit)?;
        if !bucket.is_empty() {
            emit(bucket)?;
        }
        Ok(())
    }

    fn finish(mut self) -> Result<FinishedPart, IndexError> {
        let path = self.path;
        let table = self.layout.finish(|bytes| {
            self.crc.update(bytes);
            self.page_crcs.update(bytes);
            self.file.write_all(bytes).at(&path)
        })?;
        let mut file = self
            .file
            .into_inner()
            .map_err(|error| error.into_error())
            .at(&path)?;
        file.seek(SeekFrom::Start(0)).at(&path)?;
        Ok(FinishedPart {
            bytes: table.byte_len(),
            table,
            crc: self.crc.finalize(),
            page_crcs: self.page_crcs.finish(),
            file,
        })
    }
}

struct FinishedPart {
    table: PartTable,
    bytes: u64,
    crc: u32,
    page_crcs: Vec<u32>,
    file: File,
}

/// Writes a seeds file; main buckets arrive in ascending order, then overflow buckets in ascending
/// order. Main and overflow sketch buckets stream directly into the final file.
pub(crate) struct SeedWriter {
    path: PathBuf,
    shape: SeedFileShape,
    out: Output,
    main_sketch: Option<DirectPart>,
    finished_main_sketch: Option<FinishedDirectPart>,
    overflow_sketch: Option<DirectPart>,
    locators: Option<PartFile>,
    overflow_locators: Option<PartFile>,
    next_bucket: usize,
    next_overflow_bucket: usize,
    main_seeds: u64,
    overflow_seeds: u64,
    locations: u64,
    _temporary: Option<tempfile::TempDir>,
}

impl SeedWriter {
    /// Creates the file at `path`; temporary files are created in `temporary_directory` only when
    /// `shape.locators` is true.
    pub(crate) fn create(
        path: &Path,
        temporary_directory: &Path,
        shape: SeedFileShape,
    ) -> Result<Self, IndexError> {
        if !PAGE_BITS.contains(&shape.page_bits) {
            return Err(IndexError::Input("pages must be 64 bytes to 64 KiB".into()));
        }
        let has_overflow = shape.overflow_bucket_bits > 0;
        let temporary = shape
            .locators
            .then(|| {
                tempfile::Builder::new()
                    .prefix("jam-seeds")
                    .tempdir_in(temporary_directory)
                    .at(temporary_directory)
            })
            .transpose()?;
        let locators = temporary
            .as_ref()
            .map(|dir| PartFile::create(dir.path().join("locators"), shape.page_bits))
            .transpose()?;
        let overflow_locators = temporary
            .as_ref()
            .filter(|_| has_overflow)
            .map(|dir| PartFile::create(dir.path().join("overflow-locators"), shape.page_bits))
            .transpose()?;
        let file = File::create_new(path).at(path)?;
        let mut out = Output {
            file: BufWriter::with_capacity(1 << 20, file),
            written: 0,
            digest: Sha256::new(),
        };
        out.write_header_placeholder().at(path)?;
        let page = 1u64 << shape.page_bits;
        let main_start = HEADER_BYTES.next_multiple_of(page);
        out.pad_to(main_start).at(path)?;
        Ok(Self {
            path: path.to_path_buf(),
            shape,
            out,
            main_sketch: Some(DirectPart::new(main_start, shape.page_bits)),
            finished_main_sketch: None,
            overflow_sketch: None,
            locators,
            overflow_locators,
            next_bucket: 0,
            next_overflow_bucket: 0,
            main_seeds: 0,
            overflow_seeds: 0,
            locations: 0,
            _temporary: temporary,
        })
    }

    /// Appends the main sketch and locator buckets of `bucket`; skipped buckets are empty.
    pub(crate) fn push_bucket(
        &mut self,
        bucket: usize,
        sketch: &[u8],
        locators: &[u8],
    ) -> Result<(), IndexError> {
        if self.finished_main_sketch.is_some()
            || bucket < self.next_bucket
            || bucket >= 1 << self.shape.bucket_bits
        {
            return Err(IndexError::format("seeds buckets out of order"));
        }
        while self.next_bucket < bucket {
            self.push_one(&[], &[])?;
        }
        self.push_one(sketch, locators)
    }

    /// Appends the overflow sketch and locator buckets of `bucket`; skipped buckets are empty.
    /// Automatically finishes the main sketch tier before starting overflow streaming.
    pub(crate) fn push_overflow_bucket(
        &mut self,
        bucket: usize,
        sketch: &[u8],
        locators: &[u8],
    ) -> Result<(), IndexError> {
        if self.shape.overflow_bucket_bits == 0
            || bucket < self.next_overflow_bucket
            || bucket >= 1 << self.shape.overflow_bucket_bits
        {
            return Err(IndexError::format("seeds overflow buckets out of order"));
        }
        if self.finished_main_sketch.is_none() {
            self.finish_main_tier()?;
        }
        while self.next_overflow_bucket < bucket {
            self.push_one_overflow(&[], &[])?;
        }
        self.push_one_overflow(sketch, locators)
    }

    fn push_one(&mut self, sketch: &[u8], locators: &[u8]) -> Result<(), IndexError> {
        self.main_seeds += u64::from(u32_at(sketch, 0).unwrap_or_default());
        if let Some(part) = &mut self.main_sketch {
            part.push(sketch, &mut self.out, &self.path)?;
        }
        if let Some(part) = &mut self.locators {
            self.locations += u64::from(u32_at(locators, 4).unwrap_or_default());
            part.push(locators)?;
        }
        self.next_bucket += 1;
        Ok(())
    }

    fn finish_main_tier(&mut self) -> Result<(), IndexError> {
        if self.finished_main_sketch.is_some() {
            return Ok(());
        }
        while self.next_bucket < 1 << self.shape.bucket_bits {
            self.push_one(&[], &[])?;
        }
        if let Some(main) = self.main_sketch.take() {
            self.finished_main_sketch = Some(main.finish(&mut self.out, &self.path)?);
        }
        if self.shape.overflow_bucket_bits > 0 {
            let page = 1u64 << self.shape.page_bits;
            let ov_start = self.out.written.next_multiple_of(page);
            self.out.pad_to(ov_start).at(&self.path)?;
            self.overflow_sketch = Some(DirectPart::new(ov_start, self.shape.page_bits));
        }
        Ok(())
    }

    fn push_one_overflow(&mut self, sketch: &[u8], locators: &[u8]) -> Result<(), IndexError> {
        self.overflow_seeds += u64::from(u32_at(sketch, 0).unwrap_or_default());
        if let Some(part) = &mut self.overflow_sketch {
            part.push(sketch, &mut self.out, &self.path)?;
        }
        if let Some(part) = &mut self.overflow_locators {
            self.locations += u64::from(u32_at(locators, 4).unwrap_or_default());
            part.push(locators)?;
        }
        self.next_overflow_bucket += 1;
        Ok(())
    }

    /// Writes the overflow filter, Elias-Fano multi-entry color-set offsets, multi-entry color
    /// sets, sketch directory, optional locator buckets and locator directory, and returns the
    /// handle to append the manifest and write the real header.
    pub(crate) fn finish<'a>(
        mut self,
        overflow_filter: &OverflowFilter,
        multi_color_sets: impl ExactSizeIterator<Item = &'a [u8]> + Clone,
    ) -> Result<WrittenSeeds, IndexError> {
        self.finish_main_tier()?;
        if self.shape.overflow_bucket_bits > 0 {
            while self.next_overflow_bucket < 1 << self.shape.overflow_bucket_bits {
                self.push_one_overflow(&[], &[])?;
            }
        }
        let main_sketch = self
            .finished_main_sketch
            .take()
            .ok_or_else(|| IndexError::format("missing main sketch"))?;
        let overflow_sketch = (self.overflow_sketch.take())
            .map(|part| part.finish(&mut self.out, &self.path))
            .transpose()?;
        let page = 1u64 << self.shape.page_bits;
        let path = self.path.clone();
        let mut sections = [(0u64, 0u64); SECTIONS];
        let mut crcs = [0u32; SECTIONS];
        // Section 0: main sketch buckets (already streamed).
        sections[0] = (main_sketch.start, main_sketch.bytes);
        crcs[0] = main_sketch.crc;
        // Section 1: overflow sketch buckets (already streamed).
        sections[1] = match &overflow_sketch {
            Some(part) => (part.start, part.bytes),
            None => (self.out.written, 0),
        };
        crcs[1] = overflow_sketch.as_ref().map_or(0, |part| part.crc);
        // Section 2: overflow Bloom filter.
        let filter_len = overflow_filter.byte_len();
        if filter_len > 0 {
            let at = self.out.written.next_multiple_of(8);
            self.out.pad_to(at).at(&path)?;
            let mut hasher = crc32fast::Hasher::new();
            overflow_filter.write_with(|bytes| {
                hasher.update(bytes);
                self.out.write_bytes(bytes).at(&path)
            })?;
            sections[2] = (at, filter_len);
            crcs[2] = hasher.finalize();
        } else {
            sections[2] = (self.out.written, 0);
        }
        // Section 3: Elias-Fano multi-entry color-set offsets.
        let multi_count = multi_color_sets.len() as u64;
        let ef_offsets = encode_color_offsets(multi_color_sets.clone().map(<[u8]>::len));
        let mut offsets_page_crcs = Vec::new();
        if !ef_offsets.is_empty() {
            let at = self.out.written.next_multiple_of(page);
            self.out.pad_to(at).at(&path)?;
            let mut page_acc = PageCrcAccumulator::new(self.shape.page_bits);
            page_acc.update(&ef_offsets);
            offsets_page_crcs = page_acc.finish();
            self.out.write_bytes(&ef_offsets).at(&path)?;
            sections[3] = (at, ef_offsets.len() as u64);
            crcs[3] = crc32fast::hash(&ef_offsets);
        } else {
            sections[3] = (self.out.written, 0);
        }
        // Section 4: multi-entry color sets.
        let mut color_sets_page_crcs = Vec::new();
        if multi_count > 0 {
            let at = self.out.written.next_multiple_of(page);
            self.out.pad_to(at).at(&path)?;
            let mut hasher = crc32fast::Hasher::new();
            let mut page_acc = PageCrcAccumulator::new(self.shape.page_bits);
            let mut set_bytes = 0u64;
            for bytes in multi_color_sets {
                hasher.update(bytes);
                page_acc.update(bytes);
                self.out.write_bytes(bytes).at(&path)?;
                set_bytes += bytes.len() as u64;
            }
            color_sets_page_crcs = page_acc.finish();
            sections[4] = (at, set_bytes);
            crcs[4] = hasher.finalize();
        } else {
            sections[4] = (self.out.written, 0);
        }
        // Section 5: sketch directory (main & overflow sketch tables + page CRCs).
        {
            let at = self.out.written.next_multiple_of(8);
            self.out.pad_to(at).at(&path)?;
            let mut hasher = crc32fast::Hasher::new();
            let mut write_dir = |bytes: &[u8]| -> Result<(), IndexError> {
                hasher.update(bytes);
                self.out.write_bytes(bytes).at(&path)
            };
            main_sketch.table.write_with(&mut write_dir)?;
            if let Some(part) = &overflow_sketch {
                part.table.write_with(&mut write_dir)?;
            }
            write_u32_slice(&main_sketch.page_crcs, &mut write_dir)?;
            if let Some(part) = &overflow_sketch {
                write_u32_slice(&part.page_crcs, &mut write_dir)?;
            }
            write_u32_slice(&offsets_page_crcs, &mut write_dir)?;
            write_u32_slice(&color_sets_page_crcs, &mut write_dir)?;
            sections[5] = (at, self.out.written - at);
            crcs[5] = hasher.finalize();
        }
        // Sections 6..=8: optional locator part.
        let locators = self.locators.map(PartFile::finish).transpose()?;
        let overflow_locators = self.overflow_locators.map(PartFile::finish).transpose()?;
        let locators_written = locators.is_some();
        let (loc_pages, ov_loc_pages) = if let Some(part) = locators {
            let loc_at = self.out.written.next_multiple_of(page);
            self.out.pad_to(loc_at).at(&path)?;
            let loc_bytes = part.bytes;
            let loc_crc = part.crc;
            let loc_table = part.table;
            let loc_page_crcs = part.page_crcs;
            self.out.copy_file(part.file).at(&path)?;
            sections[6] = (loc_at, loc_bytes);
            crcs[6] = loc_crc;
            let ov_meta = if let Some(ov) = overflow_locators {
                let ov_at = self.out.written.next_multiple_of(page);
                self.out.pad_to(ov_at).at(&path)?;
                let ov_bytes = ov.bytes;
                let ov_crc = ov.crc;
                let ov_table = ov.table;
                let ov_page_crcs = ov.page_crcs;
                self.out.copy_file(ov.file).at(&path)?;
                sections[7] = (ov_at, ov_bytes);
                crcs[7] = ov_crc;
                Some((ov_table, ov_page_crcs))
            } else {
                sections[7] = (self.out.written, 0);
                None
            };
            let dir_at = self.out.written.next_multiple_of(8);
            self.out.pad_to(dir_at).at(&path)?;
            let mut hasher = crc32fast::Hasher::new();
            let mut write_dir = |bytes: &[u8]| -> Result<(), IndexError> {
                hasher.update(bytes);
                self.out.write_bytes(bytes).at(&path)
            };
            loc_table.write_with(&mut write_dir)?;
            if let Some((ov_table, _)) = &ov_meta {
                ov_table.write_with(&mut write_dir)?;
            }
            write_u32_slice(&loc_page_crcs, &mut write_dir)?;
            if let Some((_, ov_page_crcs)) = &ov_meta {
                write_u32_slice(ov_page_crcs, &mut write_dir)?;
            }
            sections[8] = (dir_at, self.out.written - dir_at);
            crcs[8] = hasher.finalize();
            (
                loc_table.page_count() as u32,
                ov_meta
                    .as_ref()
                    .map_or(0, |(table, _)| table.page_count() as u32),
            )
        } else {
            sections[6] = (self.out.written, 0);
            sections[7] = (self.out.written, 0);
            sections[8] = (self.out.written, 0);
            (0, 0)
        };
        let pages = [
            main_sketch.table.page_count() as u32,
            overflow_sketch
                .as_ref()
                .map_or(0, |part| part.table.page_count() as u32),
            loc_pages,
            ov_loc_pages,
        ];
        let header_fields = HeaderFields {
            shape: self.shape,
            main_seeds: self.main_seeds,
            overflow_seeds: self.overflow_seeds,
            locations: self.locations,
            multi_color_sets: multi_count,
        };
        let header = header_fields.encode(&sections, &crcs, pages);
        let file = (self.out.file.into_inner())
            .map_err(|error| error.into_error())
            .at(&path)?;
        let part = |at: usize| sections[at].0..sections[at].0 + sections[at].1;
        Ok(WrittenSeeds {
            file,
            path,
            header,
            end: self.out.written,
            sha256: hex::encode(self.out.digest.finalize()),
            sketch_part: part(0).start..part(5).end,
            locator_part: locators_written.then(|| part(6).start..part(8).end),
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
    /// Appends the manifest and writes the completed header at offset 0.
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

/// Metadata produced by [`StreamingSeedWriter`] before the manifest is appended.
pub(crate) struct WrittenMeta {
    /// The SHA-256 digest of the bytes after the header, lower case hex.
    pub(crate) sha256: String,
    pub(crate) sketch_part: Range<u64>,
    pub(crate) locator_part: Option<Range<u64>>,
}

/// Destination byte stream for [`StreamingSeedWriter`].
pub(crate) enum SeedSink {
    File {
        file: BufWriter<File>,
        path: PathBuf,
    },
    S3 {
        upload: Box<S3MultipartUpload>,
    },
}

struct StreamOutput {
    sink: SeedSink,
    written: u64,
    digest: Sha256,
}

impl StreamOutput {
    fn write_raw(&mut self, bytes: &[u8]) -> Result<(), IndexError> {
        if bytes.is_empty() {
            return Ok(());
        }
        match &mut self.sink {
            SeedSink::File { file, path } => file.write_all(bytes).at(path)?,
            SeedSink::S3 { upload } => upload.write_all(bytes)?,
        }
        self.written += bytes.len() as u64;
        Ok(())
    }

    fn write_header_placeholder(&mut self) -> Result<(), IndexError> {
        self.write_raw(&ZERO_PAGE[..SEED_HEADER_BYTES])
    }

    fn write_bytes(&mut self, bytes: &[u8]) -> Result<(), IndexError> {
        if bytes.is_empty() {
            return Ok(());
        }
        self.digest.update(bytes);
        self.write_raw(bytes)
    }

    fn pad_to(&mut self, at: u64) -> Result<(), IndexError> {
        let padding = at.saturating_sub(self.written);
        write_zeros(padding, |zeros| self.write_bytes(zeros))
    }

    fn finish_with_header(self, header: &[u8]) -> Result<Option<String>, IndexError> {
        match self.sink {
            SeedSink::File { file, path } => {
                let file = file
                    .into_inner()
                    .map_err(|error| error.into_error())
                    .at(&path)?;
                file.write_all_at(header, 0).at(&path)?;
                file.sync_all().at(&path)?;
                Ok(None)
            }
            SeedSink::S3 { upload } => Ok(Some(upload.finish(header)?)),
        }
    }
}

struct StreamDirectPart {
    start: u64,
    layout: PartLayout,
    crc: crc32fast::Hasher,
    page_crcs: PageCrcAccumulator,
}

impl StreamDirectPart {
    fn new(start: u64, page_bits: u32) -> Self {
        Self {
            start,
            layout: PartLayout::new(page_bits),
            crc: crc32fast::Hasher::new(),
            page_crcs: PageCrcAccumulator::new(page_bits),
        }
    }

    fn push(&mut self, bucket: &[u8], out: &mut StreamOutput) -> Result<(), IndexError> {
        let (crc, page_crcs) = (&mut self.crc, &mut self.page_crcs);
        let mut emit = |bytes: &[u8]| {
            crc.update(bytes);
            page_crcs.update(bytes);
            out.write_bytes(bytes)
        };
        self.layout.place(bucket.len() as u64, &mut emit)?;
        if !bucket.is_empty() {
            emit(bucket)?;
        }
        Ok(())
    }

    fn finish(mut self, out: &mut StreamOutput) -> Result<FinishedDirectPart, IndexError> {
        let table = self.layout.finish(|bytes| {
            self.crc.update(bytes);
            self.page_crcs.update(bytes);
            out.write_bytes(bytes)
        })?;
        Ok(FinishedDirectPart {
            start: self.start,
            bytes: table.byte_len(),
            table,
            crc: self.crc.finalize(),
            page_crcs: self.page_crcs.finish(),
        })
    }
}

/// Two-stage zero-temp seeds writer that streams Sections 0..5 (Pass 2A) directly to `SeedSink`
/// and then streams optional Sections 6..8 (Pass 2B) directly to `SeedSink` without any temporary
/// locator `PartFile`. Produces bytes bit-for-bit identical to [`SeedWriter`].
pub(crate) struct StreamingSeedWriter {
    shape: SeedFileShape,
    out: StreamOutput,
    sections: [(u64, u64); SECTIONS],
    crcs: [u32; SECTIONS],
    main_sketch: Option<StreamDirectPart>,
    finished_main_sketch: Option<FinishedDirectPart>,
    overflow_sketch: Option<StreamDirectPart>,
    main_sketch_pages: u32,
    overflow_sketch_pages: u32,
    sketch_finished: bool,
    main_locators: Option<StreamDirectPart>,
    finished_main_locators: Option<FinishedDirectPart>,
    overflow_locators: Option<StreamDirectPart>,
    next_sketch_bucket: usize,
    next_overflow_sketch_bucket: usize,
    next_locator_bucket: usize,
    next_overflow_locator_bucket: usize,
    main_seeds: u64,
    overflow_seeds: u64,
    locations: u64,
    multi_color_sets: u64,
}

impl StreamingSeedWriter {
    /// Creates a streaming writer targeting a new local file at `path` (zero temporary files).
    pub(crate) fn create_file(path: &Path, shape: SeedFileShape) -> Result<Self, IndexError> {
        let file = File::create_new(path).at(path)?;
        let sink = SeedSink::File {
            file: BufWriter::with_capacity(1 << 20, file),
            path: path.to_path_buf(),
        };
        Self::create(sink, shape)
    }

    /// Creates a streaming writer targeting an S3 multipart upload (zero local disk/tmpfs).
    pub(crate) fn create_s3(
        upload: S3MultipartUpload,
        shape: SeedFileShape,
    ) -> Result<Self, IndexError> {
        Self::create(
            SeedSink::S3 {
                upload: Box::new(upload),
            },
            shape,
        )
    }

    fn create(sink: SeedSink, shape: SeedFileShape) -> Result<Self, IndexError> {
        if !PAGE_BITS.contains(&shape.page_bits) {
            return Err(IndexError::Input("pages must be 64 bytes to 64 KiB".into()));
        }
        let mut out = StreamOutput {
            sink,
            written: 0,
            digest: Sha256::new(),
        };
        out.write_header_placeholder()?;
        let page = 1u64 << shape.page_bits;
        let main_start = HEADER_BYTES.next_multiple_of(page);
        out.pad_to(main_start)?;
        Ok(Self {
            shape,
            out,
            sections: [(0, 0); SECTIONS],
            crcs: [0; SECTIONS],
            main_sketch: Some(StreamDirectPart::new(main_start, shape.page_bits)),
            finished_main_sketch: None,
            overflow_sketch: None,
            main_sketch_pages: 0,
            overflow_sketch_pages: 0,
            sketch_finished: false,
            main_locators: None,
            finished_main_locators: None,
            overflow_locators: None,
            next_sketch_bucket: 0,
            next_overflow_sketch_bucket: 0,
            next_locator_bucket: 0,
            next_overflow_locator_bucket: 0,
            main_seeds: 0,
            overflow_seeds: 0,
            locations: 0,
            multi_color_sets: 0,
        })
    }

    /// Streams main sketch bucket `bucket` directly to output; skipped buckets are empty.
    pub(crate) fn push_sketch_bucket(
        &mut self,
        bucket: usize,
        sketch: &[u8],
    ) -> Result<(), IndexError> {
        if self.sketch_finished
            || self.finished_main_sketch.is_some()
            || bucket < self.next_sketch_bucket
            || bucket >= 1 << self.shape.bucket_bits
        {
            return Err(IndexError::format("seeds buckets out of order"));
        }
        while self.next_sketch_bucket < bucket {
            self.push_one_sketch(&[])?;
        }
        self.push_one_sketch(sketch)
    }

    /// Streams overflow sketch bucket `bucket` directly to output; skipped buckets are empty.
    pub(crate) fn push_overflow_sketch_bucket(
        &mut self,
        bucket: usize,
        sketch: &[u8],
    ) -> Result<(), IndexError> {
        if self.sketch_finished
            || self.shape.overflow_bucket_bits == 0
            || bucket < self.next_overflow_sketch_bucket
            || bucket >= 1 << self.shape.overflow_bucket_bits
        {
            return Err(IndexError::format("seeds overflow buckets out of order"));
        }
        if self.finished_main_sketch.is_none() {
            self.finish_main_sketch_tier()?;
        }
        while self.next_overflow_sketch_bucket < bucket {
            self.push_one_overflow_sketch(&[])?;
        }
        self.push_one_overflow_sketch(sketch)
    }

    fn push_one_sketch(&mut self, sketch: &[u8]) -> Result<(), IndexError> {
        self.main_seeds += u64::from(u32_at(sketch, 0).unwrap_or_default());
        if let Some(part) = &mut self.main_sketch {
            part.push(sketch, &mut self.out)?;
        }
        self.next_sketch_bucket += 1;
        Ok(())
    }

    fn finish_main_sketch_tier(&mut self) -> Result<(), IndexError> {
        if self.finished_main_sketch.is_some() {
            return Ok(());
        }
        while self.next_sketch_bucket < 1 << self.shape.bucket_bits {
            self.push_one_sketch(&[])?;
        }
        if let Some(main) = self.main_sketch.take() {
            self.finished_main_sketch = Some(main.finish(&mut self.out)?);
        }
        if self.shape.overflow_bucket_bits > 0 {
            let page = 1u64 << self.shape.page_bits;
            let ov_start = self.out.written.next_multiple_of(page);
            self.out.pad_to(ov_start)?;
            self.overflow_sketch = Some(StreamDirectPart::new(ov_start, self.shape.page_bits));
        }
        Ok(())
    }

    fn push_one_overflow_sketch(&mut self, sketch: &[u8]) -> Result<(), IndexError> {
        self.overflow_seeds += u64::from(u32_at(sketch, 0).unwrap_or_default());
        if let Some(part) = &mut self.overflow_sketch {
            part.push(sketch, &mut self.out)?;
        }
        self.next_overflow_sketch_bucket += 1;
        Ok(())
    }

    /// Writes Sections 2..5 (overflow filter, Elias-Fano offsets, multi-entry color sets, sketch
    /// directory) and prepares Section 6 for locator streaming if `shape.locators` is true.
    /// After this returns, the caller may immediately drop `ColorTable` and pinned color sets.
    pub(crate) fn finish_sketch_part<'a>(
        &mut self,
        overflow_filter: &OverflowFilter,
        multi_color_sets: impl ExactSizeIterator<Item = &'a [u8]> + Clone,
    ) -> Result<(), IndexError> {
        if self.sketch_finished {
            return Err(IndexError::format("sketch part already finished"));
        }
        self.finish_main_sketch_tier()?;
        if self.shape.overflow_bucket_bits > 0 {
            while self.next_overflow_sketch_bucket < 1 << self.shape.overflow_bucket_bits {
                self.push_one_overflow_sketch(&[])?;
            }
        }
        let main_sketch = self
            .finished_main_sketch
            .take()
            .ok_or_else(|| IndexError::format("missing main sketch"))?;
        let overflow_sketch = (self.overflow_sketch.take())
            .map(|part| part.finish(&mut self.out))
            .transpose()?;
        let page = 1u64 << self.shape.page_bits;
        self.sections[0] = (main_sketch.start, main_sketch.bytes);
        self.crcs[0] = main_sketch.crc;
        self.sections[1] = match &overflow_sketch {
            Some(part) => (part.start, part.bytes),
            None => (self.out.written, 0),
        };
        self.crcs[1] = overflow_sketch.as_ref().map_or(0, |part| part.crc);
        // Section 2: overflow Bloom filter.
        let filter_len = overflow_filter.byte_len();
        if filter_len > 0 {
            let at = self.out.written.next_multiple_of(8);
            self.out.pad_to(at)?;
            let mut hasher = crc32fast::Hasher::new();
            overflow_filter.write_with(|bytes| {
                hasher.update(bytes);
                self.out.write_bytes(bytes)
            })?;
            self.sections[2] = (at, filter_len);
            self.crcs[2] = hasher.finalize();
        } else {
            self.sections[2] = (self.out.written, 0);
        }
        // Section 3: Elias-Fano multi-entry color-set offsets.
        let multi_count = multi_color_sets.len() as u64;
        self.multi_color_sets = multi_count;
        let ef_offsets = encode_color_offsets(multi_color_sets.clone().map(<[u8]>::len));
        let mut offsets_page_crcs = Vec::new();
        if !ef_offsets.is_empty() {
            let at = self.out.written.next_multiple_of(page);
            self.out.pad_to(at)?;
            let mut page_acc = PageCrcAccumulator::new(self.shape.page_bits);
            page_acc.update(&ef_offsets);
            offsets_page_crcs = page_acc.finish();
            self.out.write_bytes(&ef_offsets)?;
            self.sections[3] = (at, ef_offsets.len() as u64);
            self.crcs[3] = crc32fast::hash(&ef_offsets);
        } else {
            self.sections[3] = (self.out.written, 0);
        }
        // Section 4: multi-entry color sets.
        let mut color_sets_page_crcs = Vec::new();
        if multi_count > 0 {
            let at = self.out.written.next_multiple_of(page);
            self.out.pad_to(at)?;
            let mut hasher = crc32fast::Hasher::new();
            let mut page_acc = PageCrcAccumulator::new(self.shape.page_bits);
            let mut set_bytes = 0u64;
            for bytes in multi_color_sets {
                hasher.update(bytes);
                page_acc.update(bytes);
                self.out.write_bytes(bytes)?;
                set_bytes += bytes.len() as u64;
            }
            color_sets_page_crcs = page_acc.finish();
            self.sections[4] = (at, set_bytes);
            self.crcs[4] = hasher.finalize();
        } else {
            self.sections[4] = (self.out.written, 0);
        }
        // Section 5: sketch directory.
        {
            let at = self.out.written.next_multiple_of(8);
            self.out.pad_to(at)?;
            let mut hasher = crc32fast::Hasher::new();
            let mut write_dir = |bytes: &[u8]| -> Result<(), IndexError> {
                hasher.update(bytes);
                self.out.write_bytes(bytes)
            };
            main_sketch.table.write_with(&mut write_dir)?;
            if let Some(part) = &overflow_sketch {
                part.table.write_with(&mut write_dir)?;
            }
            write_u32_slice(&main_sketch.page_crcs, &mut write_dir)?;
            if let Some(part) = &overflow_sketch {
                write_u32_slice(&part.page_crcs, &mut write_dir)?;
            }
            write_u32_slice(&offsets_page_crcs, &mut write_dir)?;
            write_u32_slice(&color_sets_page_crcs, &mut write_dir)?;
            self.sections[5] = (at, self.out.written - at);
            self.crcs[5] = hasher.finalize();
        }
        self.main_sketch_pages = main_sketch.table.page_count() as u32;
        self.overflow_sketch_pages = overflow_sketch
            .as_ref()
            .map_or(0, |part| part.table.page_count() as u32);
        self.sketch_finished = true;
        if self.shape.locators {
            let loc_at = self.out.written.next_multiple_of(page);
            self.out.pad_to(loc_at)?;
            self.main_locators = Some(StreamDirectPart::new(loc_at, self.shape.page_bits));
        }
        Ok(())
    }

    /// Streams main locator bucket `bucket` directly to output; skipped buckets are empty.
    pub(crate) fn push_locator_bucket(
        &mut self,
        bucket: usize,
        locators: &[u8],
    ) -> Result<(), IndexError> {
        if !self.sketch_finished
            || !self.shape.locators
            || self.finished_main_locators.is_some()
            || bucket < self.next_locator_bucket
            || bucket >= 1 << self.shape.bucket_bits
        {
            return Err(IndexError::format("seeds locator buckets out of order"));
        }
        while self.next_locator_bucket < bucket {
            self.push_one_locator(&[])?;
        }
        self.push_one_locator(locators)
    }

    /// Streams overflow locator bucket `bucket` directly to output; skipped buckets are empty.
    pub(crate) fn push_overflow_locator_bucket(
        &mut self,
        bucket: usize,
        locators: &[u8],
    ) -> Result<(), IndexError> {
        if !self.sketch_finished
            || !self.shape.locators
            || self.shape.overflow_bucket_bits == 0
            || bucket < self.next_overflow_locator_bucket
            || bucket >= 1 << self.shape.overflow_bucket_bits
        {
            return Err(IndexError::format(
                "seeds overflow locator buckets out of order",
            ));
        }
        if self.finished_main_locators.is_none() {
            self.finish_main_locator_tier()?;
        }
        while self.next_overflow_locator_bucket < bucket {
            self.push_one_overflow_locator(&[])?;
        }
        self.push_one_overflow_locator(locators)
    }

    fn push_one_locator(&mut self, locators: &[u8]) -> Result<(), IndexError> {
        self.locations += u64::from(u32_at(locators, 4).unwrap_or_default());
        if let Some(part) = &mut self.main_locators {
            part.push(locators, &mut self.out)?;
        }
        self.next_locator_bucket += 1;
        Ok(())
    }

    fn finish_main_locator_tier(&mut self) -> Result<(), IndexError> {
        if self.finished_main_locators.is_some() {
            return Ok(());
        }
        while self.next_locator_bucket < 1 << self.shape.bucket_bits {
            self.push_one_locator(&[])?;
        }
        if let Some(main) = self.main_locators.take() {
            self.finished_main_locators = Some(main.finish(&mut self.out)?);
        }
        if self.shape.overflow_bucket_bits > 0 {
            let page = 1u64 << self.shape.page_bits;
            let ov_at = self.out.written.next_multiple_of(page);
            self.out.pad_to(ov_at)?;
            self.overflow_locators = Some(StreamDirectPart::new(ov_at, self.shape.page_bits));
        }
        Ok(())
    }

    fn push_one_overflow_locator(&mut self, locators: &[u8]) -> Result<(), IndexError> {
        self.locations += u64::from(u32_at(locators, 4).unwrap_or_default());
        if let Some(part) = &mut self.overflow_locators {
            part.push(locators, &mut self.out)?;
        }
        self.next_overflow_locator_bucket += 1;
        Ok(())
    }

    /// Finishes optional locator sections, invokes `build_manifest` with the finalized seed
    /// metadata, appends the manifest, patches the 384-byte header at offset 0, and completes the
    /// underlying file or S3 multipart upload. Returns the S3 ETag when targeting S3.
    pub(crate) fn finish_all(
        mut self,
        build_manifest: impl FnOnce(WrittenMeta) -> Result<Vec<u8>, IndexError>,
    ) -> Result<Option<String>, IndexError> {
        if !self.sketch_finished {
            return Err(IndexError::format(
                "sketch part not finished before finish_all",
            ));
        }
        let (loc_pages, ov_loc_pages) = if self.shape.locators {
            self.finish_main_locator_tier()?;
            if self.shape.overflow_bucket_bits > 0 {
                while self.next_overflow_locator_bucket < 1 << self.shape.overflow_bucket_bits {
                    self.push_one_overflow_locator(&[])?;
                }
            }
            let loc = self
                .finished_main_locators
                .take()
                .ok_or_else(|| IndexError::format("missing main locators"))?;
            self.sections[6] = (loc.start, loc.bytes);
            self.crcs[6] = loc.crc;
            let ov_loc = (self.overflow_locators.take())
                .map(|part| part.finish(&mut self.out))
                .transpose()?;
            if let Some(ov) = &ov_loc {
                self.sections[7] = (ov.start, ov.bytes);
                self.crcs[7] = ov.crc;
            } else {
                self.sections[7] = (self.out.written, 0);
            }
            let dir_at = self.out.written.next_multiple_of(8);
            self.out.pad_to(dir_at)?;
            let mut hasher = crc32fast::Hasher::new();
            let mut write_dir = |bytes: &[u8]| -> Result<(), IndexError> {
                hasher.update(bytes);
                self.out.write_bytes(bytes)
            };
            loc.table.write_with(&mut write_dir)?;
            if let Some(ov) = &ov_loc {
                ov.table.write_with(&mut write_dir)?;
            }
            write_u32_slice(&loc.page_crcs, &mut write_dir)?;
            if let Some(ov) = &ov_loc {
                write_u32_slice(&ov.page_crcs, &mut write_dir)?;
            }
            self.sections[8] = (dir_at, self.out.written - dir_at);
            self.crcs[8] = hasher.finalize();
            (
                loc.table.page_count() as u32,
                ov_loc.as_ref().map_or(0, |ov| ov.table.page_count() as u32),
            )
        } else {
            self.sections[6] = (self.out.written, 0);
            self.sections[7] = (self.out.written, 0);
            self.sections[8] = (self.out.written, 0);
            (0, 0)
        };
        let pages = [
            self.main_sketch_pages,
            self.overflow_sketch_pages,
            loc_pages,
            ov_loc_pages,
        ];
        let header_fields = HeaderFields {
            shape: self.shape,
            main_seeds: self.main_seeds,
            overflow_seeds: self.overflow_seeds,
            locations: self.locations,
            multi_color_sets: self.multi_color_sets,
        };
        let mut header = header_fields.encode(&self.sections, &self.crcs, pages);
        let part = |at: usize| self.sections[at].0..self.sections[at].0 + self.sections[at].1;
        let meta = WrittenMeta {
            sha256: hex::encode(self.out.digest.clone().finalize()),
            sketch_part: part(0).start..part(5).end,
            locator_part: self.shape.locators.then(|| part(6).start..part(8).end),
        };
        let manifest = build_manifest(meta)?;
        let manifest_start = self.out.written;
        self.out.write_raw(&manifest)?;
        let fields = [manifest_start, manifest.len() as u64];
        for (index, value) in fields.into_iter().enumerate() {
            let at = MANIFEST_AT + 8 * index;
            header[at..at + 8].copy_from_slice(&value.to_le_bytes());
        }
        let crc = crc32fast::hash(&manifest).to_le_bytes();
        header[MANIFEST_AT + 16..MANIFEST_AT + 20].copy_from_slice(&crc);
        let header_crc = crc32fast::hash(&header[..HEADER_CRC_AT]);
        header[HEADER_CRC_AT..].copy_from_slice(&header_crc.to_le_bytes());
        self.out.finish_with_header(&header)
    }
}

struct Output {
    file: BufWriter<File>,
    written: u64,
    digest: Sha256,
}

impl Output {
    fn write_header_placeholder(&mut self) -> std::io::Result<()> {
        self.file.write_all(&ZERO_PAGE[..SEED_HEADER_BYTES])?;
        self.written = HEADER_BYTES;
        Ok(())
    }

    fn write_bytes(&mut self, bytes: &[u8]) -> std::io::Result<()> {
        if bytes.is_empty() {
            return Ok(());
        }
        self.file.write_all(bytes)?;
        self.digest.update(bytes);
        self.written += bytes.len() as u64;
        Ok(())
    }

    fn pad_to(&mut self, at: u64) -> std::io::Result<()> {
        let padding = at.saturating_sub(self.written);
        write_zeros(padding, |zeros| self.write_bytes(zeros))
    }

    fn copy_file(&mut self, mut file: File) -> std::io::Result<()> {
        let mut buffer = vec![0u8; 1 << 20];
        loop {
            let read = file.read(&mut buffer)?;
            if read == 0 {
                return Ok(());
            }
            self.write_bytes(&buffer[..read])?;
        }
    }
}

fn write_zeros<E>(mut count: u64, mut write: impl FnMut(&[u8]) -> Result<(), E>) -> Result<(), E> {
    while count > 0 {
        let chunk = count.min(ZERO_PAGE.len() as u64) as usize;
        write(&ZERO_PAGE[..chunk])?;
        count -= chunk as u64;
    }
    Ok(())
}

fn write_u32_slice<E>(
    values: &[u32],
    mut write: impl FnMut(&[u8]) -> Result<(), E>,
) -> Result<(), E> {
    if values.is_empty() {
        return Ok(());
    }
    #[cfg(target_endian = "little")]
    {
        write(bytemuck::cast_slice(values))?;
    }
    #[cfg(target_endian = "big")]
    {
        for value in values {
            write(&value.to_le_bytes())?;
        }
    }
    Ok(())
}

struct HeaderFields {
    shape: SeedFileShape,
    main_seeds: u64,
    overflow_seeds: u64,
    locations: u64,
    multi_color_sets: u64,
}

impl HeaderFields {
    fn encode(
        &self,
        sections: &[(u64, u64); SECTIONS],
        crcs: &[u32; SECTIONS],
        pages: [u32; 4],
    ) -> Vec<u8> {
        let mut header = vec![0u8; SEED_HEADER_BYTES];
        header[..16].copy_from_slice(&MAGIC);
        header[VERSION_AT..VERSION_AT + 4].copy_from_slice(&VERSION.to_le_bytes());
        header[BUCKET_BITS_AT] = self.shape.bucket_bits as u8;
        header[OVERFLOW_BUCKET_BITS_AT] = self.shape.overflow_bucket_bits as u8;
        header[KEY_BITS_AT] = self.shape.widths.main as u8;
        header[PAGE_BITS_AT] = self.shape.page_bits as u8;
        let gate = self.shape.gate_ranks;
        header[GATE_RANKS_AT..GATE_RANKS_AT + 2].copy_from_slice(&gate.to_le_bytes());
        header[KEY_KIND_AT] = ROTATED_HASH;
        header[FILTER_KIND_AT] = SPLIT_BLOOM;
        header[FILTER_BITS_AT] = FILTER_BITS;
        header[OVERFLOW_KEY_AT] = self.shape.widths.overflow as u8;
        let counts = [
            self.shape.entries,
            self.main_seeds,
            self.overflow_seeds,
            self.multi_color_sets,
            self.locations,
        ];
        for (index, value) in counts.into_iter().enumerate() {
            let at = ENTRIES_AT + 8 * index;
            header[at..at + 8].copy_from_slice(&value.to_le_bytes());
        }
        for (index, value) in pages.into_iter().enumerate() {
            let at = PAGES_AT + 4 * index;
            header[at..at + 4].copy_from_slice(&value.to_le_bytes());
        }
        for (index, &(offset, bytes)) in sections.iter().enumerate() {
            let at = SECTIONS_AT + 16 * index;
            header[at..at + 8].copy_from_slice(&offset.to_le_bytes());
            header[at + 8..at + 16].copy_from_slice(&bytes.to_le_bytes());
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
    use crate::index::seed_file::{
        ColorSetId, SeedFile, encode_color_set, header_sections, seed_key, tagged_key,
    };
    use crate::seeds::DEFAULT_GATE;
    use crate::storage::{LocalFile, ReadAt};
    use crate::test_support::rng;
    use rand::RngExt;
    use std::collections::BTreeMap;
    use std::sync::Arc;
    use std::sync::atomic::Ordering;

    const MAP_BYTES: u64 = 4 << 10;
    const TEST_ENTRIES: u32 = 5_000;
    /// The key widths of the files of these tests, where a test names no others.
    const WIDTHS: KeyWidths = KeyWidths {
        main: 44,
        overflow: 44,
    };

    type Seeds = BTreeMap<u64, (u32, Vec<Vec<u32>>)>;

    fn random_seeds(bucket_bits: u32, widths: KeyWidths) -> (Seeds, Vec<Vec<u32>>) {
        let mut draws = rng(0x5eed + u64::from(bucket_bits));
        let multi_sets: Vec<Vec<u32>> = (0..300)
            .map(|_| {
                let mut set: Vec<u32> = (0..draws.random_range(2..21))
                    .map(|_| draws.random_range(0..TEST_ENTRIES))
                    .collect();
                set.sort_unstable();
                set.dedup();
                if set.len() < 2 {
                    set = vec![0, 1];
                }
                set
            })
            .collect();
        let mut seeds = Seeds::new();
        for index in 0..20_000 {
            let overflow = index % 10 == 0 && widths.overflow > 0;
            let bits = if overflow {
                widths.overflow
            } else {
                widths.main
            };
            let key = tagged_key(overflow, draws.random::<u64>() >> (64 - bits));
            let (id, count) = match draws.random_range(0..10) {
                0 => {
                    let multi = draws.random_range(0..300u32);
                    (TEST_ENTRIES + multi, multi_sets[multi as usize].len())
                }
                1 => {
                    let multi = draws.random_range(0..4u32);
                    (TEST_ENTRIES + multi, multi_sets[multi as usize].len())
                }
                _ => (draws.random_range(0..TEST_ENTRIES), 1),
            };
            let locations = (0..count)
                .map(|_| {
                    let mut values: Vec<u32> = (0..draws.random_range(1..4))
                        .map(|_| draws.random_range(0..1 << 20))
                        .collect();
                    values.sort_unstable();
                    values.dedup();
                    values
                })
                .collect();
            seeds.insert(key, (id, locations));
        }
        (seeds, multi_sets)
    }

    type GroupedSeed<'a> = (&'a u64, &'a (u32, Vec<Vec<u32>>));

    fn encode_group(group: &[GroupedSeed<'_>], check_bits: u32) -> (Vec<u8>, Vec<u8>) {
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
        (sketch, locators)
    }

    fn write(
        directory: &Path,
        seeds: &Seeds,
        multi_sets: &[Vec<u32>],
        shape: SeedFileShape,
    ) -> SeedFile {
        let path = directory.join(format!("seeds-{}", shape.page_bits));
        let _ = std::fs::remove_file(&path);
        let mut writer = SeedWriter::create(&path, directory, shape).unwrap();
        let widths = shape.widths;
        let (overflow, main): (Vec<_>, Vec<_>) =
            seeds.iter().partition(|(k, _)| widths.is_overflow(**k));
        let check_bits = widths.main - shape.bucket_bits;
        let bucket_of = |key: &u64| *key >> check_bits;
        for group in main.chunk_by(|a, b| bucket_of(a.0) == bucket_of(b.0)) {
            let (sketch, locators) = encode_group(group, check_bits);
            writer
                .push_bucket(bucket_of(group[0].0) as usize, &sketch, &locators)
                .unwrap();
        }
        let mut filter = OverflowFilter::new(overflow.len() as u64);
        if shape.overflow_bucket_bits > 0 {
            let ov_check_bits = widths.overflow - shape.overflow_bucket_bits;
            let ov_bucket_of = |key: &u64| widths.payload(*key) >> ov_check_bits;
            for &(key, _) in &overflow {
                filter.insert(widths.payload(*key));
            }
            for group in overflow.chunk_by(|a, b| ov_bucket_of(a.0) == ov_bucket_of(b.0)) {
                let (sketch, locators) = encode_group(group, ov_check_bits);
                writer
                    .push_overflow_bucket(ov_bucket_of(group[0].0) as usize, &sketch, &locators)
                    .unwrap();
            }
        }
        let encoded: Vec<Vec<u8>> = (multi_sets.iter())
            .map(|set| {
                let mut bytes = Vec::new();
                encode_color_set(set, &mut bytes);
                bytes
            })
            .collect();
        let written = writer.finish(&filter, encoded.iter().map(Vec::as_slice));
        written.unwrap().append_manifest(b"{}").unwrap();
        SeedFile::open(Arc::new(std::fs::read(&path).unwrap())).unwrap()
    }

    #[test]
    fn seeds_read_back() {
        let directory = tempfile::tempdir().unwrap();
        let cases = [
            (10, 16, true, 512, (45, 49)),
            (12, 6, true, 8192, (61, 61)),
            (8, 12, false, 1, (44, 44)),
            (9, 10, true, 0, (64, 0)),
        ];
        for (bucket_bits, page_bits, locators, gate_ranks, (main, overflow)) in cases {
            let widths = KeyWidths { main, overflow };
            let (seeds, multi_sets) = random_seeds(bucket_bits, widths);
            let shape = SeedFileShape {
                bucket_bits,
                overflow_bucket_bits: if overflow == 0 { 0 } else { 8 },
                widths,
                page_bits,
                gate_ranks,
                entries: u64::from(TEST_ENTRIES),
                locators,
            };
            let file = write(directory.path(), &seeds, &multi_sets, shape);
            file.verify_checksums().unwrap();
            assert_eq!(file.seed_count(), seeds.len() as u64);
            assert_eq!(file.has_locators(), locators);
            let mut keys: Vec<u64> = seeds.keys().flat_map(|key| [*key, key ^ 1]).collect();
            keys.sort_unstable();
            keys.dedup();
            let found = file.find_seeds(&keys).unwrap();
            let ids = found.iter().flatten().map(|seed| seed.color_set);
            let read = file.read_color_sets(ids).unwrap();
            let mut wanted_main = Vec::new();
            let mut wanted_overflow = Vec::new();
            for (key, seed) in keys.iter().zip(&found) {
                let Some((id, lists)) = seeds.get(key) else {
                    assert_eq!(*seed, None);
                    continue;
                };
                let seed = seed.unwrap();
                assert_eq!(seed.color_set, ColorSetId(*id));
                assert_eq!(seed.overflow, widths.is_overflow(*key));
                let expected_entries: Vec<u32> = if *id < TEST_ENTRIES {
                    vec![*id]
                } else {
                    multi_sets[(*id - TEST_ENTRIES) as usize].clone()
                };
                assert_eq!(read.entries(seed.color_set), Some(&expected_entries[..]));
                if seed.overflow {
                    wanted_overflow.push((seed, lists));
                } else {
                    wanted_main.push((seed, lists));
                }
            }
            if !locators {
                assert!(file.read_locator_buckets(&[0], |_, _| Ok(())).is_err());
                continue;
            }
            let mut buckets: Vec<u32> = wanted_main.iter().map(|(seed, _)| seed.bucket).collect();
            buckets.dedup();
            let mut next = 0;
            file.read_locator_buckets(&buckets, |bucket, part| {
                while let Some((seed, lists)) =
                    wanted_main.get(next).filter(|w| w.0.bucket == bucket)
                {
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
            assert_eq!(next, wanted_main.len());
            let mut ov_buckets: Vec<u32> = wanted_overflow
                .iter()
                .map(|(seed, _)| seed.bucket)
                .collect();
            ov_buckets.dedup();
            let mut next = 0;
            file.read_overflow_locator_buckets(&ov_buckets, |bucket, part| {
                while let Some((seed, lists)) =
                    wanted_overflow.get(next).filter(|w| w.0.bucket == bucket)
                {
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
            assert_eq!(next, wanted_overflow.len());
        }
    }

    #[test]
    fn two_tier_hashes_exact_and_filter_rejects() {
        let directory = tempfile::tempdir().unwrap();
        let mut draws = rng(0x71e2);
        let low_hashes: Vec<u64> = (0..500).map(|_| draws.random::<u64>() >> 4).collect();
        let high_hashes: Vec<u64> = (0..200)
            .map(|i| ((1 + (i % 15)) << 60) | (draws.random::<u64>() >> 4))
            .collect();
        let mut seeds = Seeds::new();
        for &hash in low_hashes.iter().chain(&high_hashes) {
            seeds.insert(seed_key(hash), (0, vec![vec![1]]));
        }
        let shape = SeedFileShape {
            bucket_bits: 8,
            overflow_bucket_bits: 8,
            widths: WIDTHS,
            page_bits: 12,
            gate_ranks: DEFAULT_GATE,
            entries: 2,
            locators: true,
        };
        let file = write(directory.path(), &seeds, &[], shape);
        assert_eq!(file.main_seed_count(), low_hashes.len() as u64);
        assert_eq!(file.overflow_seed_count(), high_hashes.len() as u64);
        let all: Vec<u64> = low_hashes.iter().chain(&high_hashes).copied().collect();
        let found = file.find_hashes(&all).unwrap();
        for (&hash, stored) in all.iter().zip(&found) {
            let stored = stored.expect("stored seed missing");
            assert_eq!(stored.overflow, (hash >> 60) != 0);
            assert_eq!(file.find_hash(hash).unwrap(), Some(stored));
        }
        // Main tier uses bits 4..48 from MSB, so flipping bit 16 changes the key.
        let low = low_hashes[0];
        assert_ne!(seed_key(low), seed_key(low ^ (1 << 16)));
        // Overflow Bloom filter rejects >99% of absent high hashes without touching buckets.
        let mut rejected = 0usize;
        for i in 0..10_000u64 {
            let probe = ((1 + (i % 15)) << 60) | (draws.random::<u64>() >> 4);
            let key = seed_key(probe);
            if !seeds.contains_key(&key) && !file.may_hold_key(key) {
                rejected += 1;
            }
        }
        assert!(rejected > 9_900, "only {rejected} of 10000 rejected");
    }

    #[test]
    fn mapped_reads_same() {
        let directory = tempfile::tempdir().unwrap();
        let (seeds, multi_sets) = random_seeds(10, WIDTHS);
        let shape = SeedFileShape {
            bucket_bits: 10,
            overflow_bucket_bits: 8,
            widths: WIDTHS,
            page_bits: 12,
            gate_ranks: DEFAULT_GATE,
            entries: u64::from(TEST_ENTRIES),
            locators: true,
        };
        let copied = write(directory.path(), &seeds, &multi_sets, shape);
        let local = LocalFile::open(directory.path().join("seeds-12")).unwrap();
        assert!(local.with_mapped(0, 8, &mut |_| {}));
        let mapped = SeedFile::open(Arc::new(local))
            .unwrap()
            .with_map_bytes(MAP_BYTES);
        let mut keys: Vec<u64> = seeds.keys().flat_map(|key| [*key, key ^ 1]).collect();
        keys.sort_unstable();
        keys.dedup();
        let found = copied.find_seeds(&keys).unwrap();
        assert_eq!(mapped.find_seeds(&keys).unwrap(), found);
        let ids: Vec<ColorSetId> = found.iter().flatten().map(|seed| seed.color_set).collect();
        let (one, two) = (
            copied.read_color_sets(ids.clone()).unwrap(),
            mapped.read_color_sets(ids.clone()).unwrap(),
        );
        assert!(
            ids.iter()
                .all(|&id| one.entries(id).is_some() && one.entries(id) == two.entries(id))
        );
    }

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

    #[test]
    fn large_unit_copied() {
        let directory = tempfile::tempdir().unwrap();
        let check_bits = WIDTHS.main - 8;
        let in_five = (0..3_000u64).map(|at| (5 << check_bits) | (at * 7_919_993));
        let others = [1u64, 9, 200].map(|bucket| bucket << check_bits);
        let seeds: Seeds = (in_five.chain(others))
            .map(|key| (key, (1, vec![vec![(key % 1_000) as u32]])))
            .collect();
        let shape = SeedFileShape {
            bucket_bits: 8,
            overflow_bucket_bits: 0,
            widths: WIDTHS,
            page_bits: 12,
            gate_ranks: DEFAULT_GATE,
            entries: 2,
            locators: true,
        };
        let copied = write(directory.path(), &seeds, &[], shape);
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

    #[test]
    fn bucket_damage_found() {
        let directory = tempfile::tempdir().unwrap();
        let key = 0x0aa_5555_1234;
        let seeds: Seeds = [(key, (1, vec![vec![5]]))].into();
        let shape = SeedFileShape {
            bucket_bits: 8,
            overflow_bucket_bits: 0,
            widths: WIDTHS,
            page_bits: 10,
            gate_ranks: DEFAULT_GATE,
            entries: 2,
            locators: true,
        };
        let file = write(directory.path(), &seeds, &[], shape);
        assert!(file.find_seeds(&[key]).unwrap()[0].is_some());
        let check_bits = WIDTHS.main - 8;
        let mut bucket = Vec::new();
        encode_sketch_bucket(
            &[(key & ((1 << check_bits) - 1), 1)],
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
        let (seeds, multi_sets) = random_seeds(9, WIDTHS);
        let shape = SeedFileShape {
            bucket_bits: 9,
            overflow_bucket_bits: 8,
            widths: WIDTHS,
            page_bits: 10,
            gate_ranks: DEFAULT_GATE,
            entries: u64::from(TEST_ENTRIES),
            locators: true,
        };
        let file = write(directory.path(), &seeds, &multi_sets, shape);
        let bytes = std::fs::read(directory.path().join("seeds-10")).unwrap();
        for at in [
            20,
            file.sketch_part().start as usize + 5,
            bytes.len() / 2,
            bytes.len() - 3,
        ] {
            let mut damaged = bytes.clone();
            damaged[at] ^= 0x10;
            let opened = SeedFile::open(Arc::new(damaged));
            assert!(opened.is_err() || opened.unwrap().verify_checksums().is_err());
        }
        let cut = bytes[..bytes.len() - 1].to_vec();
        assert!(SeedFile::open(Arc::new(cut)).is_err());
        // Unknown encodings, gates past the ranks, overflow seeds without a gate and key widths
        // out of range or below the bucket bits are refused.
        let gate = |ranks: u16| ranks.to_le_bytes().to_vec();
        for (at, value) in [
            (KEY_BITS_AT, vec![65]),
            (KEY_BITS_AT, vec![8]),
            (OVERFLOW_KEY_AT, vec![7]),
            (KEY_KIND_AT, vec![2]),
            (FILTER_KIND_AT, vec![0]),
            (FILTER_BITS_AT, vec![13]),
            (OVERFLOW_KEY_AT, vec![0]),
            (GATE_RANKS_AT, gate(8193)),
            (
                GATE_RANKS_AT,
                vec![0, 0, ROTATED_HASH, SPLIT_BLOOM, FILTER_BITS, 0],
            ),
        ] {
            let mut damaged = bytes.clone();
            damaged[at..at + value.len()].copy_from_slice(&value);
            let crc = crc32fast::hash(&damaged[..HEADER_CRC_AT]);
            damaged[HEADER_CRC_AT..SEED_HEADER_BYTES].copy_from_slice(&crc.to_le_bytes());
            assert!(SeedFile::open(Arc::new(damaged)).is_err(), "{at}");
        }
        assert!(Arc::new(bytes).size() > 0);
    }

    #[test]
    fn verified_page_cache_skips_rehash_and_rejects_corruption() {
        let directory = tempfile::tempdir().unwrap();
        let (seeds, multi_sets) = random_seeds(10, WIDTHS);
        let shape = SeedFileShape {
            bucket_bits: 10,
            overflow_bucket_bits: 8,
            widths: WIDTHS,
            page_bits: 12,
            gate_ranks: DEFAULT_GATE,
            entries: u64::from(TEST_ENTRIES),
            locators: true,
        };
        let unmapped = write(directory.path(), &seeds, &multi_sets, shape);
        let bytes = std::fs::read(directory.path().join("seeds-12")).unwrap();

        // 1. Mapped source verifies each touched page once and skips CRC re-hashing on repeat
        // reads; a bucket is sliced from its whole page by the page's start table.
        let lending = Arc::new(Lending(bytes.clone(), Default::default()));
        let mapped = SeedFile::open(lending.clone()).unwrap();
        let keys: Vec<u64> = seeds.keys().copied().collect();
        let first_found = mapped.find_seeds(&keys).unwrap();
        assert!(mapped.page_crc_checks() > 0);
        assert_eq!(first_found, unmapped.find_seeds(&keys).unwrap());

        mapped.reset_page_crc_checks();
        let second_found = mapped.find_seeds(&keys).unwrap();
        assert_eq!(mapped.page_crc_checks(), 0);
        assert_eq!(second_found, first_found);

        // Single already-verified bucket read lends exactly its one page.
        let sample_key = keys[0];
        lending.1[0].store(0, std::sync::atomic::Ordering::Relaxed);
        let single = mapped.find_seeds(&[sample_key]).unwrap();
        assert_eq!(single[0], first_found[0]);
        assert_eq!(mapped.page_crc_checks(), 0);
        let lent_len = lending.1[0].load(std::sync::atomic::Ordering::Relaxed);
        assert_eq!(lent_len, 1u64 << shape.page_bits);

        // Locator buckets also verify once and skip re-hashing on subsequent reads.
        let mut main_buckets: Vec<u32> = first_found
            .iter()
            .flatten()
            .filter(|s| !s.overflow)
            .map(|s| s.bucket)
            .collect();
        main_buckets.sort_unstable();
        main_buckets.dedup();
        mapped.will_need_locator_buckets(&main_buckets, &[]);
        mapped.reset_page_crc_checks();
        let mut first_locs = Vec::new();
        mapped
            .read_locator_buckets(&main_buckets, |bucket, part| {
                part.for_each(|place, rank, value| {
                    first_locs.push((bucket, place, rank, value));
                    Ok(())
                })
            })
            .unwrap();
        assert!(mapped.page_crc_checks() > 0);
        mapped.reset_page_crc_checks();
        let mut second_locs = Vec::new();
        mapped
            .read_locator_buckets(&main_buckets, |bucket, part| {
                part.for_each(|place, rank, value| {
                    second_locs.push((bucket, place, rank, value));
                    Ok(())
                })
            })
            .unwrap();
        assert_eq!(mapped.page_crc_checks(), 0);
        assert_eq!(second_locs, first_locs);

        // 2. Non-mapped source keeps per-read page CRC checks intact, while mapped `Vec<u8>`
        // caches verified pages like any in-memory mapping.
        struct UnmappedBytes(Vec<u8>);
        impl ReadAt for UnmappedBytes {
            fn read_exact_at(&self, offset: u64, buffer: &mut [u8]) -> std::io::Result<()> {
                self.0.read_exact_at(offset, buffer)
            }
            fn size(&self) -> u64 {
                self.0.size()
            }
        }
        let remote_like = SeedFile::open(Arc::new(UnmappedBytes(bytes.clone()))).unwrap();
        remote_like.reset_page_crc_checks();
        assert_eq!(
            remote_like.find_seeds(&[sample_key]).unwrap()[0],
            first_found[0]
        );
        assert!(remote_like.page_crc_checks() > 0);
        remote_like.reset_page_crc_checks();
        assert_eq!(
            remote_like.find_seeds(&[sample_key]).unwrap()[0],
            first_found[0]
        );
        assert!(remote_like.page_crc_checks() > 0);
        // `unmapped` (`Vec<u8>` returned by `write`) is mapped in RAM, so repeat lookups skip CRC.
        unmapped.reset_page_crc_checks();
        assert_eq!(
            unmapped.find_seeds(&[sample_key]).unwrap()[0],
            first_found[0]
        );
        assert_eq!(unmapped.page_crc_checks(), 0);

        // 3. Corrupted page on a mapped source is rejected on first read and remains unverified
        // so subsequent reads also reject it.
        let mut corrupted_bytes = bytes.clone();
        corrupted_bytes[mapped.sketch_part().start as usize + 1] ^= 0xff;
        let corrupted =
            SeedFile::open(Arc::new(Lending(corrupted_bytes, Default::default()))).unwrap();
        assert!(matches!(
            corrupted.find_seeds(&keys),
            Err(IndexError::Checksum(_))
        ));
        assert!(matches!(
            corrupted.find_seeds(&keys),
            Err(IndexError::Checksum(_))
        ));

        // 4. Multi-threaded concurrent verification over a shared mapped SeedFile is race-free.
        let shared = Arc::new(
            SeedFile::open(Arc::new(
                crate::storage::MappedFile::open(&directory.path().join("seeds-12"), false)
                    .unwrap(),
            ))
            .unwrap(),
        );
        let ids: Vec<ColorSetId> = first_found.iter().flatten().map(|s| s.color_set).collect();
        std::thread::scope(|scope| {
            for _ in 0..8 {
                let shared = Arc::clone(&shared);
                let keys = &keys;
                let first_found = &first_found;
                let main_buckets = &main_buckets;
                let first_locs = &first_locs;
                let ids = &ids;
                scope.spawn(move || {
                    for _ in 0..3 {
                        assert_eq!(shared.find_seeds(keys).unwrap(), *first_found);
                        let sets = shared.read_color_sets(ids.iter().copied()).unwrap();
                        assert!(ids.iter().all(|&id| sets.entries(id).is_some()));
                        let mut locs = Vec::new();
                        shared
                            .read_locator_buckets(main_buckets, |bucket, part| {
                                part.for_each(|place, rank, value| {
                                    locs.push((bucket, place, rank, value));
                                    Ok(())
                                })
                            })
                            .unwrap();
                        assert_eq!(locs, *first_locs);
                    }
                });
            }
        });
        shared.reset_page_crc_checks();
        assert_eq!(shared.find_seeds(&keys).unwrap(), first_found);
        assert_eq!(shared.page_crc_checks(), 0);
    }

    /// Simulates a non-tmpfs block device (e.g. OpenStack Cinder PVC) supporting both batched
    /// `read_ranges_at` (cold multi-span I/O) and persistent `with_mapped` (warm page-cache I/O).
    struct BatchedMapped {
        bytes: Vec<u8>,
        batched_calls: std::sync::atomic::AtomicU64,
        batched_ranges: std::sync::atomic::AtomicU64,
        mapped_calls: std::sync::atomic::AtomicU64,
    }

    impl BatchedMapped {
        fn new(bytes: Vec<u8>) -> Self {
            Self {
                bytes,
                batched_calls: Default::default(),
                batched_ranges: Default::default(),
                mapped_calls: Default::default(),
            }
        }

        fn reset_counts(&self) {
            self.batched_calls.store(0, Ordering::Relaxed);
            self.batched_ranges.store(0, Ordering::Relaxed);
            self.mapped_calls.store(0, Ordering::Relaxed);
        }
    }

    impl ReadAt for BatchedMapped {
        fn read_exact_at(&self, offset: u64, buffer: &mut [u8]) -> std::io::Result<()> {
            self.bytes.read_exact_at(offset, buffer)
        }

        fn read_ranges_at(&self, ranges: &mut [(u64, &mut [u8])]) -> std::io::Result<()> {
            self.batched_calls.fetch_add(1, Ordering::Relaxed);
            self.batched_ranges
                .fetch_add(ranges.len() as u64, Ordering::Relaxed);
            for (offset, buffer) in ranges {
                self.bytes.read_exact_at(*offset, buffer)?;
            }
            Ok(())
        }

        fn size(&self) -> u64 {
            self.bytes.len() as u64
        }

        fn with_mapped(&self, offset: u64, length: u64, visit: &mut dyn FnMut(&[u8])) -> bool {
            self.mapped_calls.fetch_add(1, Ordering::Relaxed);
            let start = offset as usize;
            let end = start + length as usize;
            if end > self.bytes.len() {
                return false;
            }
            visit(&self.bytes[start..end]);
            true
        }

        fn prefers_batched_reads(&self, offset: u64, length: u64) -> bool {
            offset
                .checked_add(length)
                .is_some_and(|end| end <= self.size())
        }
    }

    #[test]
    fn hybrid_cold_batched_then_warm_mapped_and_mixed_batches() {
        let directory = tempfile::tempdir().unwrap();
        let (seeds, multi_sets) = random_seeds(10, WIDTHS);
        let shape = SeedFileShape {
            bucket_bits: 10,
            overflow_bucket_bits: 8,
            widths: WIDTHS,
            page_bits: 10,
            gate_ranks: DEFAULT_GATE,
            entries: u64::from(TEST_ENTRIES),
            locators: true,
        };
        let reference = write(directory.path(), &seeds, &multi_sets, shape);
        let bytes = std::fs::read(directory.path().join("seeds-10")).unwrap();
        let keys: Vec<u64> = seeds.keys().copied().collect();
        let expected = reference.find_seeds(&keys).unwrap();

        let source = Arc::new(BatchedMapped::new(bytes.clone()));
        let file = SeedFile::open(source.clone()).unwrap();
        source.reset_counts();

        // 1. First read of widely spaced sparse main keys (gaps > 8 KiB join_gap) is cold ->
        // submits multiple non-contiguous ranges in `read_ranges_at`, verifies CRCs, and marks
        // pages verified.
        let main_count = keys.partition_point(|&k| !WIDTHS.is_overflow(k));
        let stride = (main_count / 5).max(1);
        let sparse_idx: Vec<usize> = (0..main_count).step_by(stride).collect();
        let sparse_keys: Vec<u64> = sparse_idx.iter().map(|&i| keys[i]).collect();
        let sparse_expected: Vec<_> = sparse_idx.iter().map(|&i| expected[i]).collect();
        let sparse_got = file.find_seeds(&sparse_keys).unwrap();
        assert_eq!(sparse_got, sparse_expected);
        assert!(source.batched_calls.load(Ordering::Relaxed) >= 1);
        assert!(source.batched_ranges.load(Ordering::Relaxed) >= 2);
        assert!(file.page_crc_checks() > 0);

        // 2. Repeat read of the exact same verified sparse keys is warm -> zero `read_ranges_at`,
        // zero CRC re-hashing, served via persistent `with_mapped`.
        source.reset_counts();
        file.reset_page_crc_checks();
        assert_eq!(file.find_seeds(&sparse_keys).unwrap(), sparse_expected);
        assert_eq!(source.batched_calls.load(Ordering::Relaxed), 0);
        assert!(source.mapped_calls.load(Ordering::Relaxed) >= 1);
        assert_eq!(file.page_crc_checks(), 0);

        // 3. Mixed batch over ALL keys (already-verified sparse pages + unverified remaining
        // pages) uses `read_ranges_at` for cold spans and `with_mapped` for warm spans, preserving
        // exact output order.
        source.reset_counts();
        file.reset_page_crc_checks();
        assert_eq!(file.find_seeds(&keys).unwrap(), expected);
        assert!(source.batched_calls.load(Ordering::Relaxed) >= 1);
        assert!(source.mapped_calls.load(Ordering::Relaxed) >= 1);
        assert!(file.page_crc_checks() > 0);

        // 4. Subsequent full read is 100% warm via `with_mapped` with zero CRC checks.
        source.reset_counts();
        file.reset_page_crc_checks();
        assert_eq!(file.find_seeds(&keys).unwrap(), expected);
        assert_eq!(source.batched_calls.load(Ordering::Relaxed), 0);
        assert_eq!(file.page_crc_checks(), 0);

        // 5. Locator buckets follow the exact same cold-batched -> warm-mapped transition.
        let mut main_buckets: Vec<u32> = expected
            .iter()
            .flatten()
            .filter(|s| !s.overflow)
            .map(|s| s.bucket)
            .collect();
        main_buckets.sort_unstable();
        main_buckets.dedup();
        source.reset_counts();
        file.reset_page_crc_checks();
        let mut locs_cold = Vec::new();
        file.read_locator_buckets(&main_buckets, |bucket, part| {
            part.for_each(|place, rank, value| {
                locs_cold.push((bucket, place, rank, value));
                Ok(())
            })
        })
        .unwrap();
        assert!(source.batched_calls.load(Ordering::Relaxed) >= 1);
        assert!(file.page_crc_checks() > 0);

        source.reset_counts();
        file.reset_page_crc_checks();
        let mut locs_warm = Vec::new();
        file.read_locator_buckets(&main_buckets, |bucket, part| {
            part.for_each(|place, rank, value| {
                locs_warm.push((bucket, place, rank, value));
                Ok(())
            })
        })
        .unwrap();
        assert_eq!(locs_warm, locs_cold);
        assert_eq!(source.batched_calls.load(Ordering::Relaxed), 0);
        assert_eq!(file.page_crc_checks(), 0);

        // 6. Corrupted page on cold batched path fails CRC and stays unverified on retry.
        let mut bad_bytes = bytes;
        bad_bytes[file.sketch_part().start as usize + 5] ^= 0xff;
        let bad_source = Arc::new(BatchedMapped::new(bad_bytes));
        let bad_file = SeedFile::open(bad_source).unwrap();
        assert!(matches!(
            bad_file.find_seeds(&keys),
            Err(IndexError::Checksum(_))
        ));
        assert!(matches!(
            bad_file.find_seeds(&keys),
            Err(IndexError::Checksum(_))
        ));
    }

    #[test]
    fn streaming_writer_matches_seed_writer_bit_for_bit() {
        let dir = tempfile::tempdir().unwrap();
        let manifest = b"sample-manifest-payload-for-parity-check";
        let (server, _) = crate::test_support::serve_store(dir.path());
        let s3_cfg = crate::storage::S3Config::new(
            "test",
            Some(server.address.as_str()),
            true,
            crate::storage::S3Limits::default(),
            crate::test_support::runtime(),
        )
        .unwrap()
        .unsigned();

        // Locators, overflow seeds, gate and key widths: asymmetric tiers, a tier of 41 bits and
        // one of 64 bits come last.
        let cases = [
            (true, true, 640, (44, 44)),
            (true, false, 0, (44, 0)),
            (false, true, 8192, (44, 44)),
            (false, false, 512, (44, 44)),
            (true, true, 768, (46, 49)),
            (true, false, 0, (41, 0)),
            (false, false, 0, (64, 0)),
        ];
        for (case_idx, (locators, has_ov, gate_ranks, (main, overflow))) in
            cases.into_iter().enumerate()
        {
            let widths = KeyWidths { main, overflow };
            let (seeds, multi_sets) = random_seeds(4, widths);
            let encoded_sets: Vec<Vec<u8>> = (multi_sets.iter())
                .map(|set| {
                    let mut bytes = Vec::new();
                    encode_color_set(set, &mut bytes);
                    bytes
                })
                .collect();
            let (overflow, main): (Vec<_>, Vec<_>) =
                seeds.iter().partition(|(k, _)| widths.is_overflow(**k));
            let ov_bits = if has_ov { 3 } else { 0 };
            let shape = SeedFileShape {
                bucket_bits: 4,
                overflow_bucket_bits: ov_bits,
                widths,
                page_bits: 8,
                gate_ranks,
                entries: u64::from(TEST_ENTRIES),
                locators,
            };
            let ref_path = dir.path().join(format!("ref-{case_idx}.jam"));
            let mut ref_w = SeedWriter::create(&ref_path, dir.path(), shape).unwrap();
            let check_bits = widths.main - shape.bucket_bits;
            let mut main_buckets = Vec::new();
            for bucket in 0..(1usize << shape.bucket_bits) {
                let group: Vec<_> = main
                    .iter()
                    .copied()
                    .filter(|(k, _)| (**k >> check_bits) as usize == bucket)
                    .collect();
                let (sk, loc) = encode_group(&group, check_bits);
                ref_w.push_bucket(bucket, &sk, &loc).unwrap();
                main_buckets.push((bucket, sk, loc));
            }
            let mut ov_buckets = Vec::new();
            if has_ov {
                let ov_check = widths.overflow - ov_bits;
                for bucket in 0..(1usize << ov_bits) {
                    let group: Vec<_> = overflow
                        .iter()
                        .copied()
                        .filter(|(k, _)| (widths.payload(**k) >> ov_check) as usize == bucket)
                        .collect();
                    let (sk, loc) = encode_group(&group, ov_check);
                    ref_w.push_overflow_bucket(bucket, &sk, &loc).unwrap();
                    ov_buckets.push((bucket, sk, loc));
                }
            }
            let mut active_filter = OverflowFilter::new(0);
            if has_ov {
                active_filter = OverflowFilter::new(overflow.len() as u64);
                for (key, _) in &overflow {
                    active_filter.insert(widths.payload(**key));
                }
            }
            let ref_written = ref_w
                .finish(&active_filter, encoded_sets.iter().map(Vec::as_slice))
                .unwrap();
            let ref_sha = ref_written.sha256.clone();
            ref_written.append_manifest(manifest).unwrap();
            let ref_bytes = std::fs::read(&ref_path).unwrap();
            let header = ref_bytes[..SEED_HEADER_BYTES].try_into().unwrap();
            header_sections(header).unwrap();
            let written = (header[KEY_BITS_AT], header[OVERFLOW_KEY_AT]);
            assert_eq!(written, (widths.main as u8, widths.overflow as u8));

            // 1. StreamingSeedWriter -> local file (zero temp files).
            let file_path = dir.path().join(format!("stream-{case_idx}.jam"));
            let mut sw = StreamingSeedWriter::create_file(&file_path, shape).unwrap();
            for (bucket, sk, _) in &main_buckets {
                sw.push_sketch_bucket(*bucket, sk).unwrap();
            }
            for (bucket, sk, _) in &ov_buckets {
                sw.push_overflow_sketch_bucket(*bucket, sk).unwrap();
            }
            sw.finish_sketch_part(&active_filter, encoded_sets.iter().map(Vec::as_slice))
                .unwrap();
            if locators {
                for (bucket, _, loc) in &main_buckets {
                    sw.push_locator_bucket(*bucket, loc).unwrap();
                }
                for (bucket, _, loc) in &ov_buckets {
                    sw.push_overflow_locator_bucket(*bucket, loc).unwrap();
                }
            }
            let mut stream_sha = String::new();
            let etag = sw
                .finish_all(|meta| {
                    stream_sha = meta.sha256;
                    Ok(manifest.to_vec())
                })
                .unwrap();
            assert!(etag.is_none());
            assert_eq!(stream_sha, ref_sha);
            assert_eq!(std::fs::read(&file_path).unwrap(), ref_bytes);

            // 2. StreamingSeedWriter -> S3 multipart upload (small 4 KiB parts to exercise
            // multi-part streaming + Part 1 header patching).
            let key = format!("stream-s3-{case_idx}.jam");
            let upload = s3_cfg
                .start_multipart_upload_with_part_bytes(&format!("s3://bucket/{key}"), 4096)
                .unwrap();
            let mut s3w = StreamingSeedWriter::create_s3(upload, shape).unwrap();
            for (bucket, sk, _) in &main_buckets {
                s3w.push_sketch_bucket(*bucket, sk).unwrap();
            }
            for (bucket, sk, _) in &ov_buckets {
                s3w.push_overflow_sketch_bucket(*bucket, sk).unwrap();
            }
            s3w.finish_sketch_part(&active_filter, encoded_sets.iter().map(Vec::as_slice))
                .unwrap();
            if locators {
                for (bucket, _, loc) in &main_buckets {
                    s3w.push_locator_bucket(*bucket, loc).unwrap();
                }
                for (bucket, _, loc) in &ov_buckets {
                    s3w.push_overflow_locator_bucket(*bucket, loc).unwrap();
                }
            }
            let s3_etag = s3w
                .finish_all(|meta| {
                    assert_eq!(meta.sha256, ref_sha);
                    Ok(manifest.to_vec())
                })
                .unwrap();
            assert!(s3_etag.is_some());
            assert_eq!(std::fs::read(dir.path().join(&key)).unwrap(), ref_bytes);
        }
    }
}
