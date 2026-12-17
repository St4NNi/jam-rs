//! The page table of a seeds part: one row per page in RAM, and per page a table of the buckets
//! that start in it, so every bucket is one contiguous slice of its pages.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::IndexError;
use super::bits::u16_at;
#[cfg(test)]
use super::bits::u32_at;
use crate::storage::{ReadAt, read_exact_ahead};
use bytemuck::{Pod, Zeroable};
use std::ops::Range;

/// Bytes of one page row: starts before the page (u32), prefix (u16), payload bytes - 1 (u16).
pub(crate) const PAGE_ROW_BYTES: usize = 8;

/// The prefix of a row whose page starts buckets but holds no payload; its payload field is 0.
const NO_PAYLOAD: u16 = u16::MAX;

/// One page of a part, laid out as `[prefix][starts][payload][padding]`: the end of the bucket of
/// the page before, the u16 starts of the later buckets that begin here, then their bytes.
#[repr(C)]
#[derive(Clone, Copy, Debug, Eq, PartialEq, Pod, Zeroable)]
struct PageRow {
    /// Buckets that start in earlier pages, so the first bucket that may start in this page.
    starts_before: u32,
    /// Payload bytes before the first start; 0 in a page without starts.
    prefix: u16,
    /// Payload bytes, without starts and padding, minus one.
    payload_minus_one: u16,
}

/// The decoded row of one page.
#[derive(Clone, Copy, Debug)]
struct PageShape {
    /// Buckets that start in the page.
    count: u32,
    /// Payload bytes of the bucket from the page before.
    prefix: u32,
    /// Payload bytes of the page.
    payload: u32,
}

impl PageShape {
    /// Bytes of the starts after the first.
    fn starts(self) -> u32 {
        2 * self.count.saturating_sub(1)
    }
}

/// Where the pages of every bucket of one part lie. A page holds the continuation of the bucket
/// before it, the u16 starts of its buckets after the first, then their payload.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(crate) struct PartTable {
    page_bits: u32,
    pages: Vec<PageRow>,
    buckets: u32,
}

/// Where one bucket lies: the whole pages that hold it and its place among their buckets.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(crate) struct BucketSlot {
    /// The pages within the part, empty when the bucket is known to be empty.
    pub(crate) pages: Range<u64>,
    /// The place of the bucket among the buckets that start in its first page.
    index: u32,
    /// Buckets that start in its first page.
    count: u32,
    /// Where the starts lie in the first page: after the prefix.
    table: u32,
    /// Where the payload of the first bucket that starts in the first page begins.
    base: u32,
    /// The end of the last bucket that starts in the first page, past the pages it continues in.
    tail: u64,
}

impl BucketSlot {
    #[inline]
    fn start_of(&self, bytes: &[u8], slot: u32) -> Option<usize> {
        let base = self.base as usize;
        match slot {
            0 => Some(base),
            slot => {
                let entry = self.table as usize + 2 * (slot as usize - 1);
                u16_at(bytes, entry).map(|start| base + usize::from(start))
            }
        }
    }

    /// The bucket within the bytes of its pages, or `None` when the start table is damaged.
    pub(crate) fn slice<'a>(&self, bytes: &'a [u8]) -> Option<&'a [u8]> {
        if self.pages.is_empty() {
            return Some(&[]);
        }
        let start = self.start_of(bytes, self.index)?;
        let end = match self.index + 1 < self.count {
            true => self.start_of(bytes, self.index + 1)?,
            false => usize::try_from(self.tail).ok()?,
        };
        bytes.get(start..end)
    }

    /// Where the bucket or its start entry lies in its pages, for a prefetch before the slice.
    pub(crate) fn table_at(&self) -> u64 {
        match self.index {
            0 => u64::from(self.base),
            index => u64::from(self.table) + 2 * u64::from(index - 1),
        }
    }

    /// Whether the start of the bucket is read from its first page.
    pub(crate) fn has_entry(&self) -> bool {
        self.index > 0
    }

    /// Start offset of this bucket inside its first page, for two-stage prefetching.
    pub(crate) fn start_in(&self, bytes: &[u8]) -> Option<usize> {
        self.start_of(bytes, self.index)
    }
}

impl PartTable {
    /// Reads a part table directly from `source` at `offset` into an exact-sized row buffer,
    /// updating `hasher` with the raw bytes.
    pub(crate) fn read_from(
        source: &dyn ReadAt,
        offset: u64,
        page_bits: u32,
        buckets: usize,
        pages: usize,
        part_bytes: u64,
        hasher: &mut crc32fast::Hasher,
    ) -> Result<Self, IndexError> {
        let mut rows = vec![PageRow::zeroed(); pages];
        let row_bytes = bytemuck::cast_slice_mut::<PageRow, u8>(&mut rows);
        read_exact_ahead(source, offset, row_bytes)?;
        hasher.update(row_bytes);
        #[cfg(target_endian = "big")]
        for row in &mut rows {
            row.starts_before = u32::from_le(row.starts_before);
            row.prefix = u16::from_le(row.prefix);
            row.payload_minus_one = u16::from_le(row.payload_minus_one);
        }
        Self::validated(rows, page_bits, buckets, part_bytes)
    }

    /// Decodes the table of a part of `buckets` buckets with `pages` page rows from `bytes`.
    #[cfg(test)]
    pub(crate) fn decode(
        bytes: &[u8],
        page_bits: u32,
        buckets: usize,
        pages: usize,
        part_bytes: u64,
    ) -> Result<Self, IndexError> {
        let rows = (0..pages)
            .map(|page| {
                let at = page * PAGE_ROW_BYTES;
                Some(PageRow {
                    starts_before: u32_at(bytes, at)?,
                    prefix: u16_at(bytes, at + 4)?,
                    payload_minus_one: u16_at(bytes, at + 6)?,
                })
            })
            .collect::<Option<Vec<_>>>()
            .ok_or_else(|| IndexError::format("seeds bucket table"))?;
        if bytes.len() != pages * PAGE_ROW_BYTES {
            return Err(IndexError::format("seeds bucket table"));
        }
        Self::validated(rows, page_bits, buckets, part_bytes)
    }

    /// Checks every row: ascending starts, a first page that starts the first bucket, canonical
    /// prefixes and payloads that fit their pages, and continuations only after full pages.
    fn validated(
        rows: Vec<PageRow>,
        page_bits: u32,
        buckets: usize,
        part_bytes: u64,
    ) -> Result<Self, IndexError> {
        let damaged = || IndexError::format("seeds bucket table");
        let buckets = u32::try_from(buckets).map_err(|_| damaged())?;
        let page_bytes = 1u64 << page_bits;
        let table = Self {
            page_bits,
            pages: rows,
            buckets,
        };
        let whole = (table.pages.len() as u64).checked_mul(page_bytes) == Some(part_bytes);
        if !whole || table.pages.is_empty() != (buckets == 0) {
            return Err(damaged());
        }
        // Whether the page before ends full with a bucket that may continue here.
        let mut feeds = false;
        for (page, row) in table.pages.iter().enumerate() {
            if row.starts_before > table.next_before(page) || page == 0 && row.starts_before != 0 {
                return Err(damaged());
            }
            let shape = table.shape(page);
            let canonical = match shape.count {
                0 => page > 0 && row.prefix == 0,
                _ => u64::from(shape.prefix) < page_bytes && shape.prefix <= shape.payload,
            };
            let used = u64::from(shape.payload) + u64::from(shape.starts());
            if !canonical || used > page_bytes || shape.prefix > 0 && !feeds {
                return Err(damaged());
            }
            // An empty last start never continues: the bucket of a page ends at its payload end.
            let last_empty = shape.count > 0 && shape.payload == shape.prefix;
            feeds = used == page_bytes && !last_empty;
        }
        Ok(table)
    }

    /// Bytes of the encoded table of a part.
    pub(crate) fn encoded_bytes(pages: usize) -> usize {
        pages * PAGE_ROW_BYTES
    }

    /// Bytes of the table in RAM.
    pub(crate) fn resident_bytes(&self) -> u64 {
        (self.pages.capacity() * PAGE_ROW_BYTES) as u64
    }

    /// Bytes of the part: its whole pages.
    pub(crate) fn byte_len(&self) -> u64 {
        (self.pages.len() as u64) << self.page_bits
    }

    /// Page rows of the table.
    pub(crate) fn page_count(&self) -> usize {
        self.pages.len()
    }

    /// Checks the start table of `page` against its row: ascending starts within its payload,
    /// and no empty last start before a continuation.
    pub(crate) fn check_page(&self, page: usize, bytes: &[u8]) -> bool {
        let Some(shape) = (page < self.pages.len()).then(|| self.shape(page)) else {
            return false;
        };
        if shape.count < 2 {
            return true;
        }
        let span = shape.payload - shape.prefix;
        let mut previous = 0u32;
        for slot in 1..shape.count {
            let entry = (shape.prefix + 2 * (slot - 1)) as usize;
            let Some(start) = u16_at(bytes, entry).map(u32::from) else {
                return false;
            };
            if start < previous || start > span {
                return false;
            }
            previous = start;
        }
        previous < span || !self.continues(page)
    }

    /// Where `bucket` lies, or `None` for a bucket past the last.
    pub(crate) fn locate(&self, bucket: usize) -> Option<BucketSlot> {
        let bucket = u32::try_from(bucket).ok().filter(|b| *b < self.buckets)?;
        let first = self
            .pages
            .partition_point(|row| row.starts_before <= bucket)
            .checked_sub(1)?;
        Some(self.slot(bucket, first))
    }

    /// Reuse the last page for ascending lookups. Continuation rows have equal start counts.
    pub(crate) fn locate_from(&self, bucket: usize, cursor: &mut usize) -> Option<BucketSlot> {
        let bucket = u32::try_from(bucket).ok().filter(|b| *b < self.buckets)?;
        let mut first = *cursor;
        if self
            .pages
            .get(first)
            .is_none_or(|row| row.starts_before > bucket)
        {
            first = 0;
        }
        if self.next_before(first) <= bucket {
            let mut step = 1;
            first += 1;
            while self
                .pages
                .get(first + step)
                .is_some_and(|row| row.starts_before <= bucket)
            {
                first += step;
                step *= 2;
            }
            let end = (first + step).min(self.pages.len());
            first += self.pages[first + 1..end].partition_point(|row| row.starts_before <= bucket);
        }
        *cursor = first;
        Some(self.slot(bucket, first))
    }

    fn slot(&self, bucket: u32, first: usize) -> BucketSlot {
        let shape = self.shape(first);
        let index = bucket - self.pages[first].starts_before;
        let page_bytes = 1u64 << self.page_bits;
        let mut last = first;
        let mut tail = u64::from(shape.payload + shape.starts());
        if index + 1 == shape.count {
            while last + 1 < self.pages.len() {
                let next = self.shape(last + 1);
                if next.prefix == 0 {
                    break;
                }
                last += 1;
                tail = (last - first) as u64 * page_bytes + u64::from(next.prefix);
                if next.count > 0 {
                    break;
                }
            }
        }
        let start = (first as u64) << self.page_bits;
        let end = match shape.payload == shape.prefix {
            true => start,
            false => (last as u64 + 1) << self.page_bits,
        };
        BucketSlot {
            pages: start..end,
            index,
            count: shape.count,
            table: shape.prefix,
            base: shape.prefix + shape.starts(),
            tail,
        }
    }

    /// Writes the table: the page rows.
    #[cfg(test)]
    pub(crate) fn encode(&self, out: &mut Vec<u8>) {
        for row in &self.pages {
            out.extend_from_slice(&row.starts_before.to_le_bytes());
            out.extend_from_slice(&row.prefix.to_le_bytes());
            out.extend_from_slice(&row.payload_minus_one.to_le_bytes());
        }
    }

    /// Streams the encoded table to `write` without building an intermediate byte vector.
    pub(crate) fn write_with<E>(
        &self,
        mut write: impl FnMut(&[u8]) -> Result<(), E>,
    ) -> Result<(), E> {
        #[cfg(target_endian = "little")]
        write(bytemuck::cast_slice(&self.pages))?;
        #[cfg(target_endian = "big")]
        for row in &self.pages {
            write(&row.starts_before.to_le_bytes())?;
            write(&row.prefix.to_le_bytes())?;
            write(&row.payload_minus_one.to_le_bytes())?;
        }
        Ok(())
    }

    /// The decoded row of `page`. A page without starts holds only its prefix.
    fn shape(&self, page: usize) -> PageShape {
        let row = self.pages[page];
        let count = self.count(page);
        let payload = u32::from(row.payload_minus_one) + 1;
        let (prefix, payload) = match (count, row.prefix, row.payload_minus_one) {
            (0, _, _) => (payload, payload),
            (_, NO_PAYLOAD, 0) => (0, 0),
            (_, prefix, _) => (u32::from(prefix), payload),
        };
        PageShape {
            count,
            prefix,
            payload,
        }
    }

    /// Whether the last bucket of `page` continues into the next page.
    fn continues(&self, page: usize) -> bool {
        page + 1 < self.pages.len() && self.shape(page + 1).prefix > 0
    }

    /// Buckets that start in `page`.
    fn count(&self, page: usize) -> u32 {
        self.next_before(page)
            .saturating_sub(self.pages[page].starts_before)
    }

    /// Buckets that start before the page after `page`.
    fn next_before(&self, page: usize) -> u32 {
        self.pages
            .get(page + 1)
            .map_or(self.buckets, |row| row.starts_before)
    }
}

/// Places the buckets of one part as they are written, in bucket order. The open page waits in a
/// staging buffer until its starts are known; whole pages of a large bucket stream through.
pub(crate) struct PartLayout {
    table: PartTable,
    /// The open page: the prefix it continues, then the payload of the buckets that start in it.
    stage: Vec<u8>,
    /// Bytes of `stage` that continue the bucket of the page before.
    prefix: usize,
    /// Starts of the open page after its first, relative to the end of its starts.
    starts: Vec<u16>,
    /// Buckets that start in the open page, or `None` when no page is open.
    open: Option<u32>,
    /// Buckets that start before the open page.
    before: u32,
}

impl PartLayout {
    /// An empty part with pages of 2^`page_bits` bytes (64 bytes to 64 KiB).
    pub(crate) fn new(page_bits: u32) -> Self {
        Self {
            table: PartTable {
                page_bits,
                pages: Vec::new(),
                buckets: 0,
            },
            stage: Vec::with_capacity(1 << page_bits),
            prefix: 0,
            starts: Vec::new(),
            open: None,
            before: 0,
        }
    }

    /// Places the next bucket and hands every finished page to `emit`, in file order.
    pub(crate) fn push<E>(
        &mut self,
        bucket: &[u8],
        mut emit: impl FnMut(&[u8]) -> Result<(), E>,
    ) -> Result<(), E> {
        let page_bytes = 1usize << self.table.page_bits;
        loop {
            if let Some(count) = self.open {
                let held = self.stage.len();
                // The start of a later bucket takes two bytes, and a bucket starts at its payload.
                let starts = 2 * count as usize;
                let least = starts + held + usize::from(!bucket.is_empty());
                if held < page_bytes && least <= page_bytes {
                    if count > 0 {
                        self.starts.push((held - self.prefix) as u16);
                    }
                    self.open = Some(count + 1);
                    self.table.buckets += 1;
                    let take = bucket.len().min(page_bytes - starts - held);
                    self.stage.extend_from_slice(&bucket[..take]);
                    if take < bucket.len() {
                        self.close(&mut emit)?;
                        self.carry(&bucket[take..], &mut emit)?;
                    }
                    return Ok(());
                }
                self.close(&mut emit)?;
            }
            self.open = Some(0);
            self.before = self.table.buckets;
        }
    }

    /// Ends the part: hands its last page to `emit`.
    pub(crate) fn finish<E>(
        mut self,
        mut emit: impl FnMut(&[u8]) -> Result<(), E>,
    ) -> Result<PartTable, E> {
        self.close(&mut emit)?;
        Ok(self.table)
    }

    /// Streams the whole pages of the rest of a bucket and opens a page with what remains.
    fn carry<E>(
        &mut self,
        mut rest: &[u8],
        mut emit: impl FnMut(&[u8]) -> Result<(), E>,
    ) -> Result<(), E> {
        let page_bytes = 1usize << self.table.page_bits;
        while rest.len() >= page_bytes {
            let (page, after) = rest.split_at(page_bytes);
            self.table.pages.push(PageRow {
                starts_before: self.table.buckets,
                prefix: 0,
                payload_minus_one: (page_bytes - 1) as u16,
            });
            emit(page)?;
            rest = after;
        }
        if !rest.is_empty() {
            self.stage.extend_from_slice(rest);
            self.prefix = rest.len();
            self.open = Some(0);
            self.before = self.table.buckets;
        }
        Ok(())
    }

    /// Writes the open page: its prefix, the starts, the payload, then padding to its end.
    fn close<E>(&mut self, mut emit: impl FnMut(&[u8]) -> Result<(), E>) -> Result<(), E> {
        let Some(count) = self.open.take() else {
            return Ok(());
        };
        let (prefix, held) = (self.prefix, self.stage.len());
        let (prefix_field, payload_field) = match (count, held) {
            (0, _) => (0, held - 1),
            (_, 0) => (NO_PAYLOAD, 0),
            _ => (prefix as u16, held - 1),
        };
        self.table.pages.push(PageRow {
            starts_before: self.before,
            prefix: prefix_field,
            payload_minus_one: payload_field as u16,
        });
        emit_some(&self.stage[..prefix], &mut emit)?;
        let mut buffer = [0u8; 4096];
        for chunk in self.starts.chunks(buffer.len() / 2) {
            for (index, &start) in chunk.iter().enumerate() {
                buffer[2 * index..2 * index + 2].copy_from_slice(&start.to_le_bytes());
            }
            emit(&buffer[..2 * chunk.len()])?;
        }
        emit_some(&self.stage[prefix..], &mut emit)?;
        let page_bytes = 1usize << self.table.page_bits;
        let mut padding = page_bytes - held - 2 * self.starts.len();
        while padding > 0 {
            let take = padding.min(ZERO_PAGE.len());
            emit(&ZERO_PAGE[..take])?;
            padding -= take;
        }
        self.stage.clear();
        self.starts.clear();
        self.prefix = 0;
        Ok(())
    }
}

fn emit_some<E>(bytes: &[u8], mut emit: impl FnMut(&[u8]) -> Result<(), E>) -> Result<(), E> {
    match bytes.is_empty() {
        true => Ok(()),
        false => emit(bytes),
    }
}

/// Zero bytes for padding without allocations.
static ZERO_PAGE: [u8; 4096] = [0u8; 4096];

#[cfg(test)]
#[path = "pages_tests.rs"]
mod tests;
