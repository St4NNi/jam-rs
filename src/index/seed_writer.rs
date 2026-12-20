//! Write sketch buckets to the index file, then append optional locator buckets
//! and the manifest after the sketch directory.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::bits::u32_at;
use super::color_offsets::{BlockPacker, encode_color_offsets};
use super::locator_sets::{SetBlocks, SetPacker, SetRow, SetTable};
use super::pages::{PartLayout, PartTable};
use super::seed_file::{
    BUCKET_BITS_AT, COLOR_BYTES_AT, CRCS_AT, ENTRIES_AT, EXACT_REVERSIBLE, FILTER_BITS,
    FILTER_BITS_AT, FILTER_KIND_AT, GATE_RANKS_AT, HEADER_BYTES, HEADER_CRC_AT, KEY_BITS_AT,
    KEY_KIND_AT, LOCATOR_BITS_AT, LOCATOR_DIRECTORY, MAGIC, MAIN_LOCATORS, MANIFEST_AT,
    OVERFLOW_BUCKETS_AT, OVERFLOW_KEY_AT, OverflowFilter, PAGE_BITS, PAGE_BITS_AT, PAGES_AT,
    POSTING_BLOCKS_AT, POSTINGS, POSTINGS_AT, SECTIONS, SECTIONS_AT, SEED_HEADER_BYTES,
    SPLIT_BLOOM, VERSION, VERSION_AT,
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
    pub(crate) locator_page_bits: u32,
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

trait PartSink {
    fn write_bytes(&mut self, bytes: &[u8]) -> Result<(), IndexError>;
}

/// Locators wait on disk while the sketches stream to their destination.
struct LocatorFile {
    file: BufWriter<File>,
    path: PathBuf,
}

impl LocatorFile {
    fn create(path: PathBuf) -> Result<Self, IndexError> {
        let file = File::create_new(&path).at(&path)?;
        Ok(Self {
            file: BufWriter::with_capacity(1 << 20, file),
            path,
        })
    }
}

impl PartSink for LocatorFile {
    fn write_bytes(&mut self, bytes: &[u8]) -> Result<(), IndexError> {
        self.file.write_all(bytes).at(&self.path)
    }
}

struct FinishedDirectPart {
    start: u64,
    bytes: u64,
    table: PartTable,
    crc: u32,
    page_crcs: Vec<u32>,
}

/// Writes a seeds file; main buckets arrive in ascending order, then overflow buckets in ascending
/// order. Main and overflow sketch buckets stream directly into the final file.
pub(crate) struct SeedWriter {
    writer: StreamingSeedWriter,
    locators: Option<TierPair<LocatorFile>>,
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
        if !PAGE_BITS.contains(&shape.page_bits) || !PAGE_BITS.contains(&shape.locator_page_bits) {
            return Err(IndexError::Input("pages must be 64 bytes to 64 KiB".into()));
        }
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
            .map(|directory| {
                LocatorFile::create(directory.path().join("locators"))
                    .map(|file| TierPair::new(file, 0, shape, true))
            })
            .transpose()?;
        Ok(Self {
            writer: StreamingSeedWriter::create_file(path, shape)?,
            locators,
            _temporary: temporary,
        })
    }

    /// Appends the main sketch and locator buckets of `bucket`, whose seeds have `locations`
    /// seed locations in all; skipped buckets are empty.
    pub(crate) fn push_bucket(
        &mut self,
        bucket: usize,
        sketch: &[u8],
        locators: &[u8],
        locations: u64,
    ) -> Result<(), IndexError> {
        self.writer.push_sketch_bucket(bucket, sketch)?;
        self.push_locators(false, bucket, locators, locations)
    }

    /// Appends the overflow sketch and locator buckets of `bucket`, as `push_bucket` does.
    /// Automatically finishes the main sketch tier before starting overflow streaming.
    pub(crate) fn push_overflow_bucket(
        &mut self,
        bucket: usize,
        sketch: &[u8],
        locators: &[u8],
        locations: u64,
    ) -> Result<(), IndexError> {
        self.writer.push_overflow_sketch(bucket, sketch)?;
        self.push_locators(true, bucket, locators, locations)
    }

    fn push_locators(
        &mut self,
        overflow: bool,
        bucket: usize,
        bytes: &[u8],
        locations: u64,
    ) -> Result<(), IndexError> {
        if let Some(tiers) = &mut self.locators {
            tiers.push(overflow, bucket, bytes)?;
            self.writer.locations += locations;
        }
        Ok(())
    }

    /// Writes the overflow filter, Elias-Fano multi-entry color-set offsets, multi-entry color
    /// sets, sketch directory, optional posting table, locator buckets and locator directory,
    /// and returns the handle to append the manifest and write the real header.
    pub(crate) fn finish<'a>(
        mut self,
        overflow_filter: &OverflowFilter,
        multi_color_sets: impl ExactSizeIterator<Item = &'a [u8]> + Clone,
        postings: &SetTable,
    ) -> Result<WrittenSeeds, IndexError> {
        self.writer
            .finish_sketch_part(overflow_filter, multi_color_sets)?;
        if self.locators.is_some() {
            self.writer.write_postings(postings)?;
        }
        let locators = if let Some(mut tiers) = self.locators {
            let mut parts = tiers.finish()?;
            let out = &mut self.writer.tiers.sink;
            parts.main.start += out.written;
            if let Some(overflow) = &mut parts.overflow {
                overflow.start += out.written;
            }
            out.copy_file(tiers.sink)?;
            Some(parts)
        } else {
            None
        };
        let (header, meta) = self.writer.finish_sections(locators)?;
        let out = self.writer.tiers.sink;
        let SeedSink::File { file, path } = out.sink else {
            return Err(IndexError::Input(
                "seed writer requires a local file".into(),
            ));
        };
        let file = file
            .into_inner()
            .map_err(|error| error.into_error())
            .at(&path)?;
        Ok(WrittenSeeds {
            file,
            path,
            header,
            end: out.written,
            sha256: meta.sha256,
            sketch_part: meta.sketch_part,
            locator_part: meta.locator_part,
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
        set_manifest(&mut self.header, self.end, manifest);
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

impl SeedSink {
    fn file(path: &Path) -> Result<Self, IndexError> {
        let file = File::create_new(path).at(path)?;
        Ok(Self::File {
            file: BufWriter::with_capacity(1 << 20, file),
            path: path.to_path_buf(),
        })
    }
}

struct StreamOutput {
    sink: SeedSink,
    written: u64,
    digest: Sha256,
}

impl StreamOutput {
    fn new(sink: SeedSink, page_bits: u32) -> Result<Self, IndexError> {
        let mut out = Self {
            sink,
            written: 0,
            digest: Sha256::new(),
        };
        out.write_header_placeholder()?;
        out.pad_to(HEADER_BYTES.next_multiple_of(1 << page_bits))?;
        Ok(out)
    }

    fn copy_file(&mut self, source: LocatorFile) -> Result<(), IndexError> {
        let path = &source.path;
        let mut file = source
            .file
            .into_inner()
            .map_err(|error| error.into_error())
            .at(path)?;
        file.seek(SeekFrom::Start(0)).at(path)?;
        let mut buffer = vec![0u8; 1 << 20];
        loop {
            let read = file.read(&mut buffer).at(path)?;
            if read == 0 {
                return Ok(());
            }
            self.write_bytes(&buffer[..read])?;
        }
    }

    fn write_directory(
        &mut self,
        main: &FinishedDirectPart,
        overflow: Option<&FinishedDirectPart>,
        extra: &[&[u32]],
        (ends, rows): (&[u64], &[u8]),
    ) -> Result<((u64, u64), u32), IndexError> {
        let start = self.written.next_multiple_of(8);
        self.pad_to(start)?;
        let mut hasher = crc32fast::Hasher::new();
        let mut write = |bytes: &[u8]| {
            hasher.update(bytes);
            self.write_bytes(bytes)
        };
        let parts = std::iter::once(main).chain(overflow);
        for part in parts.clone() {
            part.table.write_with(&mut write)?;
        }
        for part in parts {
            write_u32_slice(&part.page_crcs, &mut write)?;
        }
        for checksums in extra {
            write_u32_slice(checksums, &mut write)?;
        }
        for end in ends {
            write(&end.to_le_bytes())?;
        }
        write(rows)?;
        Ok(((start, self.written - start), hasher.finalize()))
    }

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

impl PartSink for StreamOutput {
    fn write_bytes(&mut self, bytes: &[u8]) -> Result<(), IndexError> {
        if bytes.is_empty() {
            return Ok(());
        }
        self.digest.update(bytes);
        self.write_raw(bytes)
    }
}

struct StreamDirectPart {
    start: u64,
    layout: PartLayout,
    page_crcs: PageCrcAccumulator,
}

impl StreamDirectPart {
    fn new(start: u64, page_bits: u32) -> Self {
        Self {
            start,
            layout: PartLayout::new(page_bits),
            page_crcs: PageCrcAccumulator::new(page_bits),
        }
    }

    fn push(&mut self, bucket: &[u8], out: &mut impl PartSink) -> Result<(), IndexError> {
        self.layout.push(bucket, |bytes: &[u8]| {
            self.page_crcs.update(bytes);
            out.write_bytes(bytes)
        })
    }

    fn finish(mut self, out: &mut impl PartSink) -> Result<FinishedDirectPart, IndexError> {
        let table = self.layout.finish(|bytes| {
            self.page_crcs.update(bytes);
            out.write_bytes(bytes)
        })?;
        let page_bytes = self.page_crcs.page_bytes as u64;
        let page_crcs = self.page_crcs.finish();
        let mut remaining = table.byte_len();
        let mut crc = crc32fast::Hasher::new();
        for &checksum in &page_crcs {
            let bytes = remaining.min(page_bytes);
            crc.combine(&crc32fast::Hasher::new_with_initial_len(checksum, bytes));
            remaining -= bytes;
        }
        debug_assert_eq!(remaining, 0);
        Ok(FinishedDirectPart {
            start: self.start,
            bytes: table.byte_len(),
            table,
            crc: crc.finalize(),
            page_crcs,
        })
    }
}

/// A tier ends on a page boundary. An omitted bucket still needs a start in its page.
struct TierPair<S> {
    sink: S,
    part: StreamDirectPart,
    main: Option<FinishedDirectPart>,
    next: usize,
    buckets: [usize; 2],
    page_bits: u32,
    locators: bool,
}

struct FinishedTiers {
    main: FinishedDirectPart,
    overflow: Option<FinishedDirectPart>,
}

impl<S: PartSink> TierPair<S> {
    fn new(sink: S, start: u64, shape: SeedFileShape, locators: bool) -> Self {
        let overflow = match shape.overflow_bucket_bits {
            0 => 0,
            bits => 1 << bits,
        };
        let page_bits = if locators {
            shape.locator_page_bits
        } else {
            shape.page_bits
        };
        Self {
            sink,
            part: StreamDirectPart::new(start, page_bits),
            main: None,
            next: 0,
            buckets: [1 << shape.bucket_bits, overflow],
            page_bits,
            locators,
        }
    }

    fn push(&mut self, overflow: bool, bucket: usize, bytes: &[u8]) -> Result<(), IndexError> {
        let in_overflow = self.main.is_some();
        if bucket >= self.buckets[usize::from(overflow)]
            || (!overflow && in_overflow)
            || (overflow == in_overflow && bucket < self.next)
        {
            return Err(IndexError::format(match (self.locators, overflow) {
                (false, false) => "seeds buckets out of order",
                (false, true) => "seeds overflow buckets out of order",
                (true, false) => "seeds locator buckets out of order",
                (true, true) => "seeds overflow locator buckets out of order",
            }));
        }
        if overflow && !in_overflow {
            self.main = Some(self.finish_part(self.buckets[0])?);
        }
        self.fill_to(bucket)?;
        self.part.push(bytes, &mut self.sink)?;
        self.next += 1;
        Ok(())
    }

    fn fill_to(&mut self, end: usize) -> Result<(), IndexError> {
        while self.next < end {
            self.part.push(&[], &mut self.sink)?;
            self.next += 1;
        }
        Ok(())
    }

    fn finish_part(&mut self, end: usize) -> Result<FinishedDirectPart, IndexError> {
        self.fill_to(end)?;
        let part = std::mem::replace(&mut self.part, StreamDirectPart::new(0, self.page_bits));
        let finished = part.finish(&mut self.sink)?;
        self.part.start = finished.start + finished.bytes;
        self.next = 0;
        Ok(finished)
    }

    fn finish(&mut self) -> Result<FinishedTiers, IndexError> {
        let main = match self.main.take() {
            Some(part) => part,
            None => self.finish_part(self.buckets[0])?,
        };
        let overflow = (self.buckets[1] > 0)
            .then(|| self.finish_part(self.buckets[1]))
            .transpose()?;
        Ok(FinishedTiers { main, overflow })
    }
}

/// Streams sketch and locator tiers in separate passes without temporary files.
/// Produces bytes bit-for-bit identical to [`SeedWriter`].
pub(crate) struct StreamingSeedWriter {
    shape: SeedFileShape,
    tiers: TierPair<StreamOutput>,
    sections: [(u64, u64); SECTIONS],
    crcs: [u32; SECTIONS],
    pages: [u32; 4],
    sketch_finished: bool,
    main_seeds: u64,
    overflow_seeds: u64,
    locations: u64,
    multi_color_sets: u64,
    /// Logical bytes of the multi-entry color sets.
    color_bytes: u64,
    /// The postings of the table, its block rows and the CRC-32 of each of its pages.
    postings: u64,
    posting_rows: Vec<SetRow>,
    posting_crcs: Vec<u32>,
}

impl StreamingSeedWriter {
    /// Creates a streaming writer targeting a new local file at `path` (zero temporary files).
    pub(crate) fn create_file(path: &Path, shape: SeedFileShape) -> Result<Self, IndexError> {
        Self::create(SeedSink::file(path)?, shape)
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
        if !PAGE_BITS.contains(&shape.page_bits) || !PAGE_BITS.contains(&shape.locator_page_bits) {
            return Err(IndexError::Input("pages must be 64 bytes to 64 KiB".into()));
        }
        let out = StreamOutput::new(sink, shape.page_bits)?;
        let main_start = out.written;
        Ok(Self {
            shape,
            tiers: TierPair::new(out, main_start, shape, false),
            sections: [(0, 0); SECTIONS],
            crcs: [0; SECTIONS],
            pages: [0; 4],
            sketch_finished: false,
            main_seeds: 0,
            overflow_seeds: 0,
            locations: 0,
            multi_color_sets: 0,
            color_bytes: 0,
            postings: 0,
            posting_rows: Vec::new(),
            posting_crcs: Vec::new(),
        })
    }

    /// Streams main sketch bucket `bucket` directly to output; skipped buckets are empty.
    pub(crate) fn push_sketch_bucket(
        &mut self,
        bucket: usize,
        sketch: &[u8],
    ) -> Result<(), IndexError> {
        if self.sketch_finished {
            return Err(IndexError::format("seeds buckets out of order"));
        }
        self.tiers.push(false, bucket, sketch)?;
        self.main_seeds += u64::from(u32_at(sketch, 0).unwrap_or_default());
        Ok(())
    }

    /// Streams overflow sketch bucket `bucket` directly to output; skipped buckets are empty.
    pub(crate) fn push_overflow_sketch(
        &mut self,
        bucket: usize,
        sketch: &[u8],
    ) -> Result<(), IndexError> {
        if self.sketch_finished {
            return Err(IndexError::format("seeds overflow buckets out of order"));
        }
        self.tiers.push(true, bucket, sketch)?;
        self.overflow_seeds += u64::from(u32_at(sketch, 0).unwrap_or_default());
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
        let sketches = self.tiers.finish()?;
        self.record_tiers(&sketches, 0, 0);
        let page = 1u64 << self.shape.page_bits;
        let out = &mut self.tiers.sink;
        // Section 2: overflow Bloom filter.
        let filter_len = overflow_filter.byte_len();
        if filter_len > 0 {
            let at = out.written.next_multiple_of(8);
            out.pad_to(at)?;
            let mut hasher = crc32fast::Hasher::new();
            overflow_filter.write_with(|bytes| {
                hasher.update(bytes);
                out.write_bytes(bytes)
            })?;
            self.sections[2] = (at, filter_len);
            self.crcs[2] = hasher.finalize();
        } else {
            self.sections[2] = (out.written, 0);
        }
        // Section 3: Elias-Fano multi-entry color-set offsets.
        let multi_count = multi_color_sets.len() as u64;
        self.multi_color_sets = multi_count;
        let offsets = encode_color_offsets(multi_color_sets.clone().map(<[u8]>::len));
        let mut offsets_page_crcs = Vec::new();
        if !offsets.is_empty() {
            let at = out.written.next_multiple_of(page);
            out.pad_to(at)?;
            let mut page_checksums = PageCrcAccumulator::new(self.shape.page_bits);
            page_checksums.update(&offsets);
            offsets_page_crcs = page_checksums.finish();
            out.write_bytes(&offsets)?;
            self.sections[3] = (at, offsets.len() as u64);
            self.crcs[3] = crc32fast::hash(&offsets);
        } else {
            self.sections[3] = (out.written, 0);
        }
        // Section 4: multi-entry color sets, in blocks of their logical stream.
        let mut color_sets_page_crcs = Vec::new();
        let mut color_ends = Vec::new();
        if multi_count > 0 {
            let at = out.written.next_multiple_of(page);
            out.pad_to(at)?;
            let mut hasher = crc32fast::Hasher::new();
            let mut page_checksums = PageCrcAccumulator::new(self.shape.page_bits);
            let mut packer = BlockPacker::new()?;
            let mut emit = |bytes: &[u8]| {
                hasher.update(bytes);
                page_checksums.update(bytes);
                out.write_bytes(bytes)
            };
            for bytes in multi_color_sets {
                packer.push(bytes, &mut emit)?;
                self.color_bytes += bytes.len() as u64;
            }
            color_ends = packer.finish(&mut emit)?;
            color_sets_page_crcs = page_checksums.finish();
            self.sections[4] = (at, color_ends.last().copied().unwrap_or(0));
            self.crcs[4] = hasher.finalize();
        } else {
            self.sections[4] = (out.written, 0);
        }
        (self.sections[5], self.crcs[5]) = out.write_directory(
            &sketches.main,
            sketches.overflow.as_ref(),
            &[&offsets_page_crcs, &color_sets_page_crcs],
            (&color_ends, &[]),
        )?;
        self.sketch_finished = true;
        if self.shape.locators {
            let bits = self.shape.locator_page_bits;
            out.pad_to(out.written.next_multiple_of(1 << bits))?;
            self.sections[POSTINGS] = (out.written, 0);
            self.tiers.part = StreamDirectPart::new(out.written, bits);
            self.tiers.page_bits = bits;
            self.tiers.locators = true;
        }
        Ok(())
    }

    /// Writes Section 9, the posting table that locator buckets name, at the start of the locator
    /// part, and starts the locator buckets on the next locator page. Call it after
    /// `finish_sketch_part` and before any locator bucket; without it the table is empty.
    pub(crate) fn write_postings(&mut self, table: &SetTable) -> Result<(), IndexError> {
        let started = self.tiers.next > 0 || self.tiers.main.is_some();
        if !self.sketch_finished || !self.shape.locators || started || self.postings > 0 {
            return Err(IndexError::format("seeds locator postings out of order"));
        }
        if table.is_empty() {
            return Ok(());
        }
        let bits = self.shape.locator_page_bits;
        let out = &mut self.tiers.sink;
        let at = out.written;
        let mut hasher = crc32fast::Hasher::new();
        let mut pages = PageCrcAccumulator::new(bits);
        let mut packer = SetPacker::new()?;
        let mut emit = |bytes: &[u8]| {
            hasher.update(bytes);
            pages.update(bytes);
            out.write_bytes(bytes)
        };
        for posting in table.postings() {
            packer.push(posting, &mut emit)?;
        }
        self.posting_rows = packer.finish(&mut emit)?;
        self.sections[POSTINGS] = (at, out.written - at);
        self.crcs[POSTINGS] = hasher.finalize();
        self.posting_crcs = pages.finish();
        self.postings = table.len() as u64;
        out.pad_to(out.written.next_multiple_of(1 << bits))?;
        self.tiers.part = StreamDirectPart::new(out.written, bits);
        Ok(())
    }

    fn record_tiers(&mut self, tiers: &FinishedTiers, section: usize, page: usize) {
        self.sections[section + 1] = (self.tiers.sink.written, 0);
        for (index, part) in std::iter::once(&tiers.main)
            .chain(&tiers.overflow)
            .enumerate()
        {
            self.sections[section + index] = (part.start, part.bytes);
            self.crcs[section + index] = part.crc;
            self.pages[page + index] = part.table.page_count() as u32;
        }
    }

    /// Streams main locator bucket `bucket`, whose seeds have `locations` seed locations in all,
    /// directly to output; skipped buckets are empty.
    pub(crate) fn push_locator_bucket(
        &mut self,
        bucket: usize,
        locators: &[u8],
        locations: u64,
    ) -> Result<(), IndexError> {
        if !self.sketch_finished || !self.shape.locators {
            return Err(IndexError::format("seeds locator buckets out of order"));
        }
        self.tiers.push(false, bucket, locators)?;
        self.locations += locations;
        Ok(())
    }

    /// Streams overflow locator bucket `bucket` as `push_locator_bucket` does.
    pub(crate) fn push_overflow_locator(
        &mut self,
        bucket: usize,
        locators: &[u8],
        locations: u64,
    ) -> Result<(), IndexError> {
        if !self.sketch_finished || !self.shape.locators {
            return Err(IndexError::format(
                "seeds overflow locator buckets out of order",
            ));
        }
        self.tiers.push(true, bucket, locators)?;
        self.locations += locations;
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
        let locators = self
            .shape
            .locators
            .then(|| self.tiers.finish())
            .transpose()?;
        let (mut header, meta) = self.finish_sections(locators)?;
        let mut out = self.tiers.sink;
        let manifest = build_manifest(meta)?;
        let manifest_start = out.written;
        out.write_raw(&manifest)?;
        set_manifest(&mut header, manifest_start, &manifest);
        out.finish_with_header(&header)
    }

    fn finish_sections(
        &mut self,
        locators: Option<FinishedTiers>,
    ) -> Result<(Vec<u8>, WrittenMeta), IndexError> {
        if let Some(tiers) = locators {
            self.record_tiers(&tiers, MAIN_LOCATORS, 2);
            let rows = SetBlocks::encode_rows(&self.posting_rows);
            (
                self.sections[LOCATOR_DIRECTORY],
                self.crcs[LOCATOR_DIRECTORY],
            ) = self.tiers.sink.write_directory(
                &tiers.main,
                tiers.overflow.as_ref(),
                &[&self.posting_crcs],
                (&[], &rows),
            )?;
        } else {
            self.sections[MAIN_LOCATORS..].fill((self.tiers.sink.written, 0));
        }
        let header_fields = HeaderFields {
            shape: self.shape,
            main_seeds: self.main_seeds,
            overflow_seeds: self.overflow_seeds,
            locations: self.locations,
            multi_color_sets: self.multi_color_sets,
            color_bytes: self.color_bytes,
            postings: (self.postings, self.posting_rows.len() as u64),
        };
        let header = header_fields.encode(&self.sections, &self.crcs, self.pages);
        let part = |at: usize| self.sections[at].0..self.sections[at].0 + self.sections[at].1;
        let meta = WrittenMeta {
            sha256: hex::encode(self.tiers.sink.digest.clone().finalize()),
            sketch_part: part(0).start..part(5).end,
            locator_part: (self.shape.locators)
                .then(|| part(POSTINGS).start..part(LOCATOR_DIRECTORY).end),
        };
        Ok((header, meta))
    }
}

fn set_manifest(header: &mut [u8], manifest_start: u64, manifest: &[u8]) {
    let fields = [manifest_start, manifest.len() as u64];
    for (index, value) in fields.into_iter().enumerate() {
        let at = MANIFEST_AT + 8 * index;
        header[at..at + 8].copy_from_slice(&value.to_le_bytes());
    }
    let crc = crc32fast::hash(manifest).to_le_bytes();
    header[MANIFEST_AT + 16..MANIFEST_AT + 20].copy_from_slice(&crc);
    let header_crc = crc32fast::hash(&header[..HEADER_CRC_AT]);
    header[HEADER_CRC_AT..].copy_from_slice(&header_crc.to_le_bytes());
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
    color_bytes: u64,
    /// Postings of the table and its blocks.
    postings: (u64, u64),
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
        header[OVERFLOW_BUCKETS_AT] = self.shape.overflow_bucket_bits as u8;
        header[KEY_BITS_AT] = self.shape.widths.main as u8;
        header[PAGE_BITS_AT] = self.shape.page_bits as u8;
        header[LOCATOR_BITS_AT] = self.shape.locator_page_bits as u8;
        let gate = self.shape.gate_ranks;
        header[GATE_RANKS_AT..GATE_RANKS_AT + 2].copy_from_slice(&gate.to_le_bytes());
        header[KEY_KIND_AT] = EXACT_REVERSIBLE;
        header[FILTER_KIND_AT] = SPLIT_BLOOM;
        header[FILTER_BITS_AT] = FILTER_BITS;
        header[OVERFLOW_KEY_AT] = self.shape.widths.overflow as u8;
        let color = self.color_bytes.to_le_bytes();
        header[COLOR_BYTES_AT..COLOR_BYTES_AT + 8].copy_from_slice(&color);
        let (postings, blocks) = (self.postings.0.to_le_bytes(), self.postings.1.to_le_bytes());
        header[POSTINGS_AT..POSTINGS_AT + 8].copy_from_slice(&postings);
        header[POSTING_BLOCKS_AT..POSTING_BLOCKS_AT + 8].copy_from_slice(&blocks);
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
        ColorSetId, SeedFile, encode_color_set, header_sections, tagged_key,
    };
    use crate::seeds::DEFAULT_GATE;
    use crate::storage::{LocalFile, ReadAt, ReadCost};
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

    /// The sketch and locator buckets of `group` and its seed locations.
    fn encode_group(group: &[GroupedSeed<'_>], check_bits: u32) -> (Vec<u8>, Vec<u8>, u64) {
        let mut sketch = Vec::new();
        let checks: Vec<(u64, u32)> = (group.iter())
            .map(|(key, (id, _))| (**key & ((1 << check_bits) - 1), *id))
            .collect();
        let mut widths = Vec::new();
        encode_sketch_bucket(&checks, check_bits, &mut sketch, &mut widths);
        let seed_pairs: Vec<u32> = group.iter().map(|(_, (_, l))| l.len() as u32).collect();
        let lists = group.iter().flat_map(|(_, (_, lists))| lists);
        let pair_locations: Vec<u32> = lists.clone().map(|list| list.len() as u32).collect();
        let values: Vec<u32> = lists.flatten().copied().collect();
        let mut locators = Vec::new();
        encode_locator_bucket(
            &seed_pairs,
            &pair_locations,
            &values,
            &[],
            &mut locators,
            &mut widths,
        );
        (sketch, locators, values.len() as u64)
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
            let (sketch, locators, locations) = encode_group(group, check_bits);
            let bucket = bucket_of(group[0].0) as usize;
            writer
                .push_bucket(bucket, &sketch, &locators, locations)
                .unwrap();
        }
        let mut filter = OverflowFilter::new(overflow.len() as u64);
        if shape.overflow_bucket_bits > 0 {
            let overflow_check_bits = widths.overflow - shape.overflow_bucket_bits;
            let overflow_bucket = |key: &u64| widths.payload(*key) >> overflow_check_bits;
            for &(key, _) in &overflow {
                filter.insert(widths.payload(*key));
            }
            for group in overflow.chunk_by(|a, b| overflow_bucket(a.0) == overflow_bucket(b.0)) {
                let (sketch, locators, locations) = encode_group(group, overflow_check_bits);
                let bucket = overflow_bucket(group[0].0) as usize;
                writer
                    .push_overflow_bucket(bucket, &sketch, &locators, locations)
                    .unwrap();
            }
        }
        let encoded: Vec<Vec<u8>> = (multi_sets.iter())
            .map(|set| {
                let mut bytes = Vec::new();
                encode_color_set(set, TEST_ENTRIES, &mut bytes);
                bytes
            })
            .collect();
        let written = writer.finish(
            &filter,
            encoded.iter().map(Vec::as_slice),
            &SetTable::default(),
        );
        written.unwrap().append_manifest(b"{}").unwrap();
        SeedFile::open(Arc::new(std::fs::read(&path).unwrap())).unwrap()
    }

    /// The lists of the seeds of one bucket in one of six styles: random, clonal, drifting,
    /// mostly simple with small bins, named from a small pool, or in runs of equal lists.
    fn styled_lists(draws: &mut rand::rngs::StdRng, style: usize) -> Vec<Vec<Vec<u32>>> {
        let list = |draws: &mut rand::rngs::StdRng, count: usize| {
            let mut bins: Vec<u32> = (0..count).map(|_| draws.random_range(0..1 << 20)).collect();
            bins.sort_unstable();
            bins.dedup();
            bins
        };
        let pool: Vec<Vec<Vec<u32>>> = (0..5)
            .map(|at| vec![vec![at, at + 9, at + 40]; 3])
            .collect();
        let seeds = [8, 20, 60, 300, 40, 10][style];
        (0..seeds)
            .map(|_| {
                let mut common = list(draws, 3);
                let mut bin = draws.random_range(0..300u32);
                let pairs = match style {
                    0 => draws.random_range(2..4),
                    3 | 4 => 2,
                    _ => draws.random_range(10..60),
                };
                if draws.random_range(0..20) < [0, 0, 0, 19, 6, 0][style] {
                    return vec![vec![draws.random_range(0..1 << (4 * style as u32))]];
                }
                if style == 4 {
                    return pool[draws.random_range(0..pool.len())].clone();
                }
                (0..pairs)
                    .map(|at| match (style, draws.random_range(0..10)) {
                        (1, 0..6) => common.clone(),
                        (2, _) => {
                            bin = bin.saturating_add_signed(draws.random_range(-1..=1));
                            vec![bin]
                        }
                        (5, _) => {
                            if at % 6 == 0 {
                                common = list(draws, 3);
                            }
                            common.clone()
                        }
                        _ => {
                            let count = draws.random_range(1..4);
                            list(draws, count)
                        }
                    })
                    .collect()
            })
            .collect()
    }

    /// The header counts the seed locations of buckets of every encoding as a walk over all
    /// buckets finds them, from both writers; a sketch-only file counts none.
    #[test]
    fn header_locations_exact() {
        use crate::index::buckets::{LocatorBucket, encode_posting};
        use crate::index::locator_sets::SetCounter;
        let directory = tempfile::tempdir().unwrap();
        let mut draws = rng(0x10c5);
        let buckets: Vec<Vec<Vec<Vec<u32>>>> =
            (0..36).map(|at| styled_lists(&mut draws, at % 6)).collect();
        let flat = |seeds: &[Vec<Vec<u32>>]| {
            let pairs: Vec<u32> = seeds.iter().map(|pairs| pairs.len() as u32).collect();
            let lengths: Vec<u32> = seeds.iter().flatten().map(|l| l.len() as u32).collect();
            let values: Vec<u32> = seeds.iter().flatten().flatten().copied().collect();
            (pairs, lengths, values)
        };
        let posting = |pairs: &[Vec<u32>]| {
            let lengths: Vec<u32> = pairs.iter().map(|list| list.len() as u32).collect();
            let values: Vec<u32> = pairs.iter().flatten().copied().collect();
            let mut bytes = Vec::new();
            encode_posting(&lengths, &values, &mut Vec::new(), &mut bytes);
            bytes
        };
        let mut counter = SetCounter::new(usize::MAX);
        for seeds in buckets.iter().skip(4).step_by(6) {
            for pairs in seeds.iter().filter(|pairs| pairs.len() > 1) {
                counter.add(&posting(pairs), 1);
            }
        }
        let table = counter.finish();
        assert!(!table.is_empty());
        let shape = |locators| SeedFileShape {
            bucket_bits: 8,
            overflow_bucket_bits: 0,
            widths: WIDTHS,
            page_bits: 12,
            locator_page_bits: 12,
            gate_ranks: DEFAULT_GATE,
            entries: u64::from(TEST_ENTRIES),
            locators,
        };
        let mut expected = 0u64;
        let encoded: Vec<(Vec<u8>, Vec<u8>, u64)> = (buckets.iter().enumerate())
            .map(|(at, seeds)| {
                let (pairs, lengths, values) = flat(seeds);
                let ids: Vec<u32> = match at % 6 {
                    4 => seeds
                        .iter()
                        .map(|pairs| table.id_of(&posting(pairs)))
                        .collect(),
                    _ => Vec::new(),
                };
                let (mut sketch, mut locators, mut widths) = (Vec::new(), Vec::new(), Vec::new());
                let checks: Vec<(u64, u32)> = (0..seeds.len() as u64).map(|c| (c, 0)).collect();
                encode_sketch_bucket(&checks, WIDTHS.main - 8, &mut sketch, &mut widths);
                let lists = (&pairs[..], &lengths[..], &values[..]);
                encode_locator_bucket(lists.0, lists.1, lists.2, &ids, &mut locators, &mut widths);
                expected += values.len() as u64;
                (sketch, locators, values.len() as u64)
            })
            .collect();
        let filter = OverflowFilter::new(0);
        let read = |path: &Path| SeedFile::open(Arc::new(std::fs::read(path).unwrap())).unwrap();
        for locators in [true, false] {
            let path = directory.path().join(format!("seeds-{locators}"));
            let mut writer = SeedWriter::create(&path, directory.path(), shape(locators)).unwrap();
            for (bucket, (sketch, bytes, locations)) in encoded.iter().enumerate() {
                (writer.push_bucket(bucket, sketch, bytes, *locations)).unwrap();
            }
            let written = writer.finish(&filter, std::iter::empty(), &table).unwrap();
            written.append_manifest(b"{}").unwrap();
            let totals = read(&path).location_totals().unwrap();
            let wanted = if locators {
                (expected, Some(expected))
            } else {
                (0, None)
            };
            assert_eq!(totals, wanted);
        }
        let path = directory.path().join("streamed");
        let mut writer = StreamingSeedWriter::create_file(&path, shape(true)).unwrap();
        for (bucket, (sketch, ..)) in encoded.iter().enumerate() {
            writer.push_sketch_bucket(bucket, sketch).unwrap();
        }
        writer
            .finish_sketch_part(&filter, std::iter::empty())
            .unwrap();
        writer.write_postings(&table).unwrap();
        for (bucket, (_, bytes, locations)) in encoded.iter().enumerate() {
            writer
                .push_locator_bucket(bucket, bytes, *locations)
                .unwrap();
        }
        writer.finish_all(|_| Ok(b"{}".to_vec())).unwrap();
        let file = read(&path);
        assert_eq!(file.location_totals().unwrap(), (expected, Some(expected)));
        let mut kinds = std::collections::BTreeSet::new();
        let all: Vec<u32> = (0..encoded.len() as u32).collect();
        file.read_locator_buckets(&all, |_, bucket: LocatorBucket<'_>| {
            kinds.insert(bucket.encoding());
            Ok(())
        })
        .unwrap();
        let wanted = ["layered", "modal", "named", "packed", "raw", "runs"];
        assert_eq!(kinds, wanted.into_iter().collect());
    }

    #[test]
    fn color_blocks_exact() {
        let directory = tempfile::tempdir().unwrap();
        let entries = 1u32 << 26;
        let mut draws = rng(0xb10c);
        // Clonal small sets compress; sparse sets of 20,000 members stay raw across blocks.
        let mut sets: Vec<Vec<u32>> = Vec::new();
        for round in 0..3u32 {
            sets.extend((0..6_000u32).map(|at| vec![7, 9 + at % 5, 1_000 + round]));
            sets.extend((0..2).map(|_| {
                let set = (0..20_000).map(|_| draws.random_range(0..entries));
                let mut set: Vec<u32> = set.collect();
                set.sort_unstable();
                set.dedup();
                set
            }));
        }
        let encoded: Vec<Vec<u8>> = (sets.iter())
            .map(|set| {
                let mut bytes = Vec::new();
                encode_color_set(set, entries, &mut bytes);
                bytes
            })
            .collect();
        let logical: u64 = encoded.iter().map(|bytes| bytes.len() as u64).sum();
        let shape = SeedFileShape {
            bucket_bits: 8,
            overflow_bucket_bits: 0,
            widths: WIDTHS,
            page_bits: 12,
            locator_page_bits: 14,
            gate_ranks: DEFAULT_GATE,
            entries: u64::from(entries),
            locators: false,
        };
        let path = directory.path().join("colors");
        let writer = SeedWriter::create(&path, directory.path(), shape).unwrap();
        let filter = OverflowFilter::new(0);
        let written = writer.finish(
            &filter,
            encoded.iter().map(Vec::as_slice),
            &SetTable::default(),
        );
        written.unwrap().append_manifest(b"{}").unwrap();
        let bytes = std::fs::read(&path).unwrap();
        let file = SeedFile::open(Arc::new(bytes.clone())).unwrap();
        file.verify_checksums().unwrap();
        let stored = file.section_range(4);
        let (raw, blocks) = file.color_modes();
        assert!(raw > 0 && raw < blocks, "{raw} of {blocks}");
        assert!(stored.end - stored.start < logical);
        let ids: Vec<ColorSetId> = (0..sets.len() as u32)
            .map(|rank| ColorSetId(entries + rank))
            .collect();
        let large: Vec<usize> = (0..sets.len()).filter(|&r| sets[r].len() > 3).collect();
        let check = |file: &SeedFile, wanted: &[usize]| {
            let read = file
                .read_color_sets(wanted.iter().map(|&r| ids[r]))
                .unwrap();
            for &rank in wanted {
                assert_eq!(read.entries(ids[rank]), Some(&sets[rank][..]), "set {rank}");
            }
        };
        let all: Vec<usize> = (0..sets.len()).collect();
        let mut indexed = SeedFile::open(Arc::new(bytes.clone())).unwrap();
        indexed.index_colors(u64::MAX);
        assert!(indexed.has_offsets());
        for file in [&file, &indexed] {
            // Repeats take the decoded blocks this thread kept.
            check(file, &all);
            check(file, &all);
            check(file, &large);
            for _ in 0..200 {
                let mut wanted: Vec<usize> = (0..draws.random_range(1..12))
                    .map(|_| draws.random_range(0..sets.len()))
                    .collect();
                wanted.sort_unstable();
                wanted.dedup();
                check(file, &wanted);
            }
        }
        let pinned = file.extract_pinned_colors().unwrap();
        let mut members = Vec::new();
        for (rank, set) in sets.iter().enumerate() {
            members.clear();
            pinned.decode_into(ids[rank], &mut members).unwrap();
            assert_eq!(&members, set);
            assert_eq!(pinned.shared_bytes(rank).unwrap(), encoded[rank]);
        }
        // A damaged stored byte fails the page checksum of its block.
        let mut damaged = bytes;
        damaged[stored.start as usize + 100] ^= 1;
        let damaged = SeedFile::open(Arc::new(damaged)).unwrap();
        let error = damaged.read_color_sets(ids.iter().copied()).unwrap_err();
        assert!(matches!(error, IndexError::Checksum(_)), "{error:?}");
        assert!(damaged.extract_pinned_colors().is_err());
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
                locator_page_bits: 14,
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
            let mut overflow_buckets: Vec<u32> = wanted_overflow
                .iter()
                .map(|(seed, _)| seed.bucket)
                .collect();
            overflow_buckets.dedup();
            let mut next = 0;
            file.read_overflow_locator_buckets(&overflow_buckets, |bucket, part| {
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

    /// Keys of both tiers are found in any order, and the overflow filter rejects almost every
    /// absent overflow key without reading a bucket.
    #[test]
    fn tier_keys_exact() {
        let directory = tempfile::tempdir().unwrap();
        let mut draws = rng(0x71e2);
        let mut key = |overflow| tagged_key(overflow, draws.random::<u64>() >> 20);
        let main_keys: Vec<u64> = (0..500).map(|_| key(false)).collect();
        let overflow_keys: Vec<u64> = (0..200).map(|_| key(true)).collect();
        let mut seeds = Seeds::new();
        for &key in main_keys.iter().chain(&overflow_keys) {
            seeds.insert(key, (0, vec![vec![1]]));
        }
        let shape = SeedFileShape {
            bucket_bits: 8,
            overflow_bucket_bits: 8,
            widths: WIDTHS,
            page_bits: 12,
            locator_page_bits: 14,
            gate_ranks: DEFAULT_GATE,
            entries: 2,
            locators: true,
        };
        let file = write(directory.path(), &seeds, &[], shape);
        assert_eq!(file.main_seed_count(), main_keys.len() as u64);
        assert_eq!(file.overflow_seed_count(), overflow_keys.len() as u64);
        let all: Vec<u64> = overflow_keys.iter().chain(&main_keys).copied().collect();
        let found = file.find_keys(&all).unwrap();
        for (&key, stored) in all.iter().zip(&found) {
            let stored = stored.expect("stored seed missing");
            assert_eq!(stored.overflow, WIDTHS.is_overflow(key));
            assert_eq!(file.find_key(key).unwrap(), Some(stored));
        }
        assert_eq!(file.find_key(main_keys[0] ^ 1).unwrap(), None);
        // Overflow Bloom filter rejects >99% of absent overflow keys without touching buckets.
        let mut rejected = 0usize;
        for _ in 0..10_000u64 {
            let key = tagged_key(true, draws.random::<u64>() >> 20);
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
            locator_page_bits: 14,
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

        fn is_memory_backed(&self) -> bool {
            true
        }
    }

    #[test]
    fn large_unit_copied() {
        let directory = tempfile::tempdir().unwrap();
        let check_bits = WIDTHS.main - 8;
        let in_five = (0..3_000u64).map(|at| (5 << check_bits) | (at * 7_919_993));
        let others = [100u64, 109, 200].map(|bucket| bucket << check_bits);
        // Unread buckets between keep the small buckets off the pages of the large one.
        let filler = (20..60u64).flat_map(|bucket| (0..200).map(move |at| (bucket, at)));
        let filler = filler.map(|(bucket, at)| (bucket << check_bits) | (at * 7_919_993));
        let seeds: Seeds = (in_five.clone().chain(others).chain(filler))
            .map(|key| (key, (1, vec![vec![(key % 1_000) as u32]])))
            .collect();
        let shape = SeedFileShape {
            bucket_bits: 8,
            overflow_bucket_bits: 0,
            widths: WIDTHS,
            page_bits: 12,
            locator_page_bits: 14,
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
        let mut keys: Vec<u64> = in_five.chain(others).collect();
        keys.sort_unstable();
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
            locator_page_bits: 14,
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
            &mut Vec::new(),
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
            locator_page_bits: 14,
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
            (LOCATOR_BITS_AT, vec![17]),
            (KEY_BITS_AT, vec![65]),
            (KEY_BITS_AT, vec![8]),
            (OVERFLOW_KEY_AT, vec![7]),
            (KEY_KIND_AT, vec![1]),
            (FILTER_KIND_AT, vec![0]),
            (FILTER_BITS_AT, vec![13]),
            (OVERFLOW_KEY_AT, vec![0]),
            (GATE_RANKS_AT, gate(8193)),
            (
                GATE_RANKS_AT,
                vec![0, 0, EXACT_REVERSIBLE, SPLIT_BLOOM, FILTER_BITS, 0],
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
            locator_page_bits: 14,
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

        // Only request-backed copies must be rechecked after a page was verified.
        struct UnmappedBytes(Vec<u8>, ReadCost);
        impl ReadAt for UnmappedBytes {
            fn read_cost(&self) -> ReadCost {
                self.1
            }
            fn read_exact_at(&self, offset: u64, buffer: &mut [u8]) -> std::io::Result<()> {
                self.0.read_exact_at(offset, buffer)
            }
            fn size(&self) -> u64 {
                self.0.size()
            }
        }
        for cost in [ReadCost::Local, ReadCost::Network] {
            let file = SeedFile::open(Arc::new(UnmappedBytes(bytes.clone(), cost))).unwrap();
            assert_eq!(file.find_seeds(&[sample_key]).unwrap()[0], first_found[0]);
            assert!(file.page_crc_checks() > 0);
            file.reset_page_crc_checks();
            assert_eq!(file.find_seeds(&[sample_key]).unwrap()[0], first_found[0]);
            assert_eq!(file.page_crc_checks(), 0);
        }
        let remote_like =
            SeedFile::open(Arc::new(UnmappedBytes(bytes.clone(), ReadCost::Request))).unwrap();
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

        let mut damaged = bytes.clone();
        damaged[mapped.locator_part().unwrap().start as usize] ^= 1;
        let corrupted = SeedFile::open(Arc::new(damaged)).unwrap();
        assert!(matches!(
            corrupted.read_locator_buckets(&main_buckets, |_, _| Ok(())),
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

    /// Simulates a block device (`memory_backed = false`) or RAM-mapped source
    /// (`memory_backed = true`) supporting batched `read_ranges_at` and `with_mapped`.
    struct BatchedMapped {
        bytes: Vec<u8>,
        cost: ReadCost,
        memory_backed: bool,
        hints: std::sync::Mutex<Vec<(u64, u64)>>,
        batched_calls: std::sync::atomic::AtomicU64,
        batched_ranges: std::sync::atomic::AtomicU64,
        mapped: std::sync::Mutex<Vec<(u64, u64)>>,
    }

    impl BatchedMapped {
        fn new(bytes: Vec<u8>) -> Self {
            Self {
                bytes,
                cost: ReadCost::Local,
                memory_backed: false,
                hints: Default::default(),
                batched_calls: Default::default(),
                batched_ranges: Default::default(),
                mapped: Default::default(),
            }
        }

        fn reset_counts(&self) {
            self.hints.lock().unwrap().clear();
            self.batched_calls.store(0, Ordering::Relaxed);
            self.batched_ranges.store(0, Ordering::Relaxed);
            self.mapped.lock().unwrap().clear();
        }
    }

    impl ReadAt for BatchedMapped {
        fn read_cost(&self) -> ReadCost {
            self.cost
        }

        fn will_need(&self, offset: u64, length: u64) {
            self.hints.lock().unwrap().push((offset, length));
        }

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
            if self.cost == ReadCost::Network {
                return false;
            }
            self.mapped.lock().unwrap().push((offset, length));
            let start = offset as usize;
            let end = start + length as usize;
            if end > self.bytes.len() {
                return false;
            }
            visit(&self.bytes[start..end]);
            true
        }

        fn prefers_batched_reads(&self, offset: u64, length: u64) -> bool {
            !self.memory_backed
                && offset
                    .checked_add(length)
                    .is_some_and(|end| end <= self.size())
        }

        fn is_memory_backed(&self) -> bool {
            self.memory_backed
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
            locator_page_bits: 14,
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
        assert!(source.hints.lock().unwrap().is_empty());
        assert!(source.batched_calls.load(Ordering::Relaxed) >= 1);
        assert!(source.batched_ranges.load(Ordering::Relaxed) >= 2);
        assert!(file.page_crc_checks() > 0);

        // 2. Repeat read of the exact same verified sparse keys on disk is warm -> zero CRC
        // re-hashing and zero-copy via `with_warm_mapped` (no `read_ranges_at` copies).
        source.reset_counts();
        file.reset_page_crc_checks();
        assert_eq!(file.find_seeds(&sparse_keys).unwrap(), sparse_expected);
        assert!(source.hints.lock().unwrap().is_empty());
        assert_eq!(source.batched_calls.load(Ordering::Relaxed), 0);
        assert!(!source.mapped.lock().unwrap().is_empty());
        assert_eq!(file.page_crc_checks(), 0);

        // 3. Mixed batch over ALL keys (already-verified sparse pages + unverified remaining
        // pages) uses `read_ranges_at` for cold spans, preserving exact order.
        source.reset_counts();
        file.reset_page_crc_checks();
        assert_eq!(file.find_seeds(&keys).unwrap(), expected);
        assert!(source.hints.lock().unwrap().is_empty());
        assert!(source.batched_calls.load(Ordering::Relaxed) >= 1);
        assert!(file.page_crc_checks() > 0);

        // 4. Subsequent full read on disk has zero CRC checks and serves via `with_warm_mapped`.
        source.reset_counts();
        file.reset_page_crc_checks();
        assert_eq!(file.find_seeds(&keys).unwrap(), expected);
        assert!(source.hints.lock().unwrap().is_empty());
        assert_eq!(source.batched_calls.load(Ordering::Relaxed), 0);
        assert!(!source.mapped.lock().unwrap().is_empty());
        assert_eq!(file.page_crc_checks(), 0);

        // 4b. Memory-backed source (`is_memory_backed = true`) serves zero-copy via `with_mapped`.
        let ram_source = Arc::new(BatchedMapped {
            memory_backed: true,
            ..BatchedMapped::new(bytes.clone())
        });
        let ram_file = SeedFile::open(ram_source.clone()).unwrap();
        ram_source.reset_counts();
        assert_eq!(ram_file.find_seeds(&sparse_keys).unwrap(), sparse_expected);
        assert_eq!(ram_source.batched_calls.load(Ordering::Relaxed), 0);
        assert!(!ram_source.mapped.lock().unwrap().is_empty());
        ram_source.reset_counts();
        ram_file.reset_page_crc_checks();
        assert_eq!(ram_file.find_seeds(&sparse_keys).unwrap(), sparse_expected);
        assert_eq!(ram_source.batched_calls.load(Ordering::Relaxed), 0);
        assert!(!ram_source.mapped.lock().unwrap().is_empty());
        assert_eq!(ram_file.page_crc_checks(), 0);

        // 5. Locator buckets follow the same hybrid cold-batched / warm-mapped path on disk.
        let mut main_buckets: Vec<u32> = expected
            .iter()
            .flatten()
            .filter(|s| !s.overflow)
            .map(|s| s.bucket)
            .collect();
        main_buckets.sort_unstable();
        main_buckets.dedup();
        // Straddling buckets chain a full read into one span; spaced buckets keep several.
        let spaced: Vec<u32> = main_buckets.iter().copied().step_by(97).collect();
        source.reset_counts();
        file.reset_page_crc_checks();
        let mut locs_cold = Vec::new();
        file.read_locator_buckets(&spaced[..1], |_, _| Ok(()))
            .unwrap();
        source.reset_counts();
        file.read_locator_buckets_prehinted(&spaced, |bucket, part| {
            part.for_each(|place, rank, value| {
                locs_cold.push((bucket, place, rank, value));
                Ok(())
            })
        })
        .unwrap();
        assert!(source.hints.lock().unwrap().is_empty());
        assert!(source.batched_calls.load(Ordering::Relaxed) >= 1);
        assert!(!source.mapped.lock().unwrap().is_empty());
        assert!(file.page_crc_checks() > 0);

        source.reset_counts();
        file.reset_page_crc_checks();
        let mut locs_warm = Vec::new();
        file.read_locator_buckets(&spaced, |bucket, part| {
            part.for_each(|place, rank, value| {
                locs_warm.push((bucket, place, rank, value));
                Ok(())
            })
        })
        .unwrap();
        assert_eq!(locs_warm, locs_cold);
        assert_eq!(source.batched_calls.load(Ordering::Relaxed), 0);
        assert!(!source.mapped.lock().unwrap().is_empty());
        assert_eq!(file.page_crc_checks(), 0);

        let network = Arc::new(BatchedMapped {
            cost: ReadCost::Network,
            ..BatchedMapped::new(bytes.clone())
        });
        let file = SeedFile::open(network.clone()).unwrap();
        network.reset_counts();
        assert_eq!(file.find_seeds(&sparse_keys).unwrap(), sparse_expected);
        assert!(network.batched_calls.load(Ordering::Relaxed) > 0);
        assert!(network.hints.lock().unwrap().is_empty());
        network.reset_counts();
        file.will_need_locator_buckets(&main_buckets, &[]);
        assert!(network.hints.lock().unwrap().is_empty());
        network.reset_counts();
        file.read_locator_buckets_prehinted(&main_buckets, |_, _| Ok(()))
            .unwrap();
        assert!(network.hints.lock().unwrap().is_empty());
        assert_eq!(file.find_seeds(&sparse_keys).unwrap(), sparse_expected);
        file.will_need_locator_buckets(&main_buckets, &[]);
        assert!(network.hints.lock().unwrap().is_empty());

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
        for (case_index, (locators, has_overflow, gate_ranks, (main, overflow))) in
            cases.into_iter().enumerate()
        {
            let widths = KeyWidths { main, overflow };
            let (seeds, multi_sets) = random_seeds(4, widths);
            let encoded_sets: Vec<Vec<u8>> = (multi_sets.iter())
                .map(|set| {
                    let mut bytes = Vec::new();
                    encode_color_set(set, TEST_ENTRIES, &mut bytes);
                    bytes
                })
                .collect();
            let (overflow, main): (Vec<_>, Vec<_>) =
                seeds.iter().partition(|(k, _)| widths.is_overflow(**k));
            let overflow_bits = if has_overflow { 3 } else { 0 };
            let shape = SeedFileShape {
                bucket_bits: 4,
                overflow_bucket_bits: overflow_bits,
                widths,
                page_bits: 8,
                locator_page_bits: 14,
                gate_ranks,
                entries: u64::from(TEST_ENTRIES),
                locators,
            };
            let ref_path = dir.path().join(format!("ref-{case_index}.jam"));
            let mut ref_w = SeedWriter::create(&ref_path, dir.path(), shape).unwrap();
            let check_bits = widths.main - shape.bucket_bits;
            let mut main_buckets = Vec::new();
            for bucket in 0..(1usize << shape.bucket_bits) {
                let group: Vec<_> = main
                    .iter()
                    .copied()
                    .filter(|(k, _)| (**k >> check_bits) as usize == bucket)
                    .collect();
                let (sk, loc, locations) = encode_group(&group, check_bits);
                ref_w.push_bucket(bucket, &sk, &loc, locations).unwrap();
                main_buckets.push((bucket, sk, (loc, locations)));
            }
            let mut overflow_buckets = Vec::new();
            if has_overflow {
                let overflow_check = widths.overflow - overflow_bits;
                for bucket in 0..(1usize << overflow_bits) {
                    let group: Vec<_> = overflow
                        .iter()
                        .copied()
                        .filter(|(k, _)| (widths.payload(**k) >> overflow_check) as usize == bucket)
                        .collect();
                    let (sk, loc, locations) = encode_group(&group, overflow_check);
                    ref_w
                        .push_overflow_bucket(bucket, &sk, &loc, locations)
                        .unwrap();
                    overflow_buckets.push((bucket, sk, (loc, locations)));
                }
            }
            let mut active_filter = OverflowFilter::new(0);
            if has_overflow {
                active_filter = OverflowFilter::new(overflow.len() as u64);
                for (key, _) in &overflow {
                    active_filter.insert(widths.payload(**key));
                }
            }
            let sets = encoded_sets.iter().map(Vec::as_slice);
            let ref_written = ref_w
                .finish(&active_filter, sets, &SetTable::default())
                .unwrap();
            let ref_sha = ref_written.sha256.clone();
            ref_written.append_manifest(manifest).unwrap();
            let ref_bytes = std::fs::read(&ref_path).unwrap();
            let header = ref_bytes[..SEED_HEADER_BYTES].try_into().unwrap();
            header_sections(header).unwrap();
            let written = (header[KEY_BITS_AT], header[OVERFLOW_KEY_AT]);
            assert_eq!(written, (widths.main as u8, widths.overflow as u8));

            // 1. StreamingSeedWriter -> local file (zero temp files).
            let file_path = dir.path().join(format!("stream-{case_index}.jam"));
            let mut sw = StreamingSeedWriter::create_file(&file_path, shape).unwrap();
            for (bucket, sk, _) in &main_buckets {
                sw.push_sketch_bucket(*bucket, sk).unwrap();
            }
            for (bucket, sk, _) in &overflow_buckets {
                sw.push_overflow_sketch(*bucket, sk).unwrap();
            }
            sw.finish_sketch_part(&active_filter, encoded_sets.iter().map(Vec::as_slice))
                .unwrap();
            if locators {
                for (bucket, _, (loc, locations)) in &main_buckets {
                    sw.push_locator_bucket(*bucket, loc, *locations).unwrap();
                }
                for (bucket, _, (loc, locations)) in &overflow_buckets {
                    sw.push_overflow_locator(*bucket, loc, *locations).unwrap();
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
            let key = format!("stream-s3-{case_index}.jam");
            let upload = s3_cfg
                .start_multipart_upload_with_part_bytes(&format!("s3://bucket/{key}"), 4096)
                .unwrap();
            let mut s3w = StreamingSeedWriter::create_s3(upload, shape).unwrap();
            for (bucket, sk, _) in &main_buckets {
                s3w.push_sketch_bucket(*bucket, sk).unwrap();
            }
            for (bucket, sk, _) in &overflow_buckets {
                s3w.push_overflow_sketch(*bucket, sk).unwrap();
            }
            s3w.finish_sketch_part(&active_filter, encoded_sets.iter().map(Vec::as_slice))
                .unwrap();
            if locators {
                for (bucket, _, (loc, locations)) in &main_buckets {
                    s3w.push_locator_bucket(*bucket, loc, *locations).unwrap();
                }
                for (bucket, _, (loc, locations)) in &overflow_buckets {
                    s3w.push_overflow_locator(*bucket, loc, *locations).unwrap();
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
