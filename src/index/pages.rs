//! The page table of a seeds part: one row per page in RAM, and per page a trailing table of the
//! starts of the buckets that share it, so a lookup reads whole pages and slices one bucket.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::IndexError;
use super::bits::u16_at;
#[cfg(test)]
use super::bits::u32_at;
use crate::storage::{ReadAt, read_exact_ahead};
use bytemuck::{Pod, Zeroable};
use std::ops::Range;

/// Bytes of one page row: buckets that start before the page (u32), data end in the page (u32).
pub(crate) const PAGE_ROW_BYTES: usize = 8;

/// One page of a part.
#[repr(C)]
#[derive(Clone, Copy, Debug, Eq, PartialEq, Pod, Zeroable)]
struct PageRow {
    /// Buckets that start in earlier pages, so the first bucket that may start in this page.
    starts_before: u32,
    /// Bytes of bucket data in this page; the start table and then padding follow.
    data_end: u32,
}

/// Where the pages of every bucket of one part lie. A page that holds `k >= 2` buckets ends its
/// data with the starts of buckets `1..k` as u16; a bucket larger than a page owns whole pages.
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
    /// Bytes of bucket data from the first page on, before the start table.
    data_end: u64,
}

impl BucketSlot {
    #[inline]
    fn start_of(&self, bytes: &[u8], slot: u32) -> Option<usize> {
        if slot == 0 {
            return Some(0);
        }
        let end = usize::try_from(self.data_end).ok()?;
        let start = u16_at(bytes, end + 2 * (slot as usize - 1)).map(usize::from)?;
        (start <= end).then_some(start)
    }

    /// The bucket within the bytes of its pages, or `None` when the start table is damaged.
    pub(crate) fn slice<'a>(&self, bytes: &'a [u8]) -> Option<&'a [u8]> {
        let data_end = usize::try_from(self.data_end).ok()?;
        if self.pages.is_empty() {
            return Some(&[]);
        }
        if self.count <= 1 {
            return bytes.get(..data_end);
        }
        let start = self.start_of(bytes, self.index)?;
        let end = match self.index + 1 < self.count {
            true => self.start_of(bytes, self.index + 1)?,
            false => data_end,
        };
        bytes.get(start..end)
    }

    /// Where the start of the bucket lies in its pages, for a prefetch before the slice.
    pub(crate) fn table_at(&self) -> u64 {
        match self.index {
            0 => 0,
            index => self.data_end + 2 * u64::from(index - 1),
        }
    }

    /// Start offset of this bucket inside its first page, for two-stage prefetching.
    pub(crate) fn start_in(&self, bytes: &[u8]) -> Option<usize> {
        self.start_of(bytes, self.index)
    }

    /// Checks that every bucket start in the page trailer is non-decreasing and within `data_end`.
    pub(crate) fn check_trailer(&self, page_bytes: &[u8]) -> bool {
        if self.count <= 1 {
            return true;
        }
        let mut previous = 0usize;
        for slot in 1..self.count {
            let Some(start) = self.start_of(page_bytes, slot) else {
                return false;
            };
            if start < previous {
                return false;
            }
            previous = start;
        }
        true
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
            row.data_end = u32::from_le(row.data_end);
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
                    data_end: u32_at(bytes, at + 4)?,
                })
            })
            .collect::<Option<Vec<_>>>()
            .ok_or_else(|| IndexError::format("seeds bucket table"))?;
        if bytes.len() != pages * PAGE_ROW_BYTES {
            return Err(IndexError::format("seeds bucket table"));
        }
        Self::validated(rows, page_bits, buckets, part_bytes)
    }

    /// Checks that every page holds its start table, that only the pages of a bucket larger than
    /// one page hold no start, and that the pages fill `part_bytes`.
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
        let mut ordered = table
            .pages
            .first()
            .map_or(buckets == 0 && part_bytes == 0, |row| {
                row.starts_before == 0 && (table.pages.len() as u64) << page_bits == part_bytes
            });
        let mut whole = false;
        for (page, row) in table.pages.iter().enumerate() {
            let count = table.count(page);
            let trailer = 2 * u64::from(count.saturating_sub(1));
            ordered &= u64::from(row.data_end) + trailer <= page_bytes
                && table.next_before(page) >= row.starts_before
                && (count > 0 || whole);
            // Only a page filled to its end may continue into the next page.
            whole = count <= 1 && u64::from(row.data_end) == page_bytes;
        }
        if !ordered {
            return Err(damaged());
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

    pub(crate) fn check_page(&self, page: usize, bytes: &[u8]) -> bool {
        self.count(page) <= 1
            || self
                .slot(self.pages[page].starts_before, page)
                .check_trailer(bytes)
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
        let count = self.count(first);
        let mut last = first;
        while count == 1 && last + 1 < self.pages.len() && self.count(last + 1) == 0 {
            last += 1;
        }
        let page_bytes = 1u64 << self.page_bits;
        let data_end = ((last - first) as u64) * page_bytes + u64::from(self.pages[last].data_end);
        let start = (first as u64) << self.page_bits;
        let end = ((last as u64) + 1) << self.page_bits;
        BucketSlot {
            pages: if data_end == 0 {
                start..start
            } else {
                start..end
            },
            index: bucket - self.pages[first].starts_before,
            count,
            data_end,
        }
    }

    /// Writes the table: the page rows.
    #[cfg(test)]
    pub(crate) fn encode(&self, out: &mut Vec<u8>) {
        for row in &self.pages {
            out.extend_from_slice(&row.starts_before.to_le_bytes());
            out.extend_from_slice(&row.data_end.to_le_bytes());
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
            write(&row.data_end.to_le_bytes())?;
        }
        Ok(())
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

/// Places the buckets of one part as they are written, in bucket order, and hands out the start
/// tables and padding that close each page.
pub(crate) struct PartLayout {
    table: PartTable,
    /// Bytes of the part so far, start tables and padding included.
    written: u64,
    /// Starts in the open page of its buckets after the first.
    starts: Vec<u16>,
    /// Whether the last page takes more buckets; false after a bucket larger than a page.
    open: bool,
    /// Whether the start table and padding of the last page are written.
    closed: bool,
}

impl PartLayout {
    /// An empty part with pages of 2^`page_bits` bytes (at most 64 KiB).
    pub(crate) fn new(page_bits: u32) -> Self {
        Self {
            table: PartTable {
                page_bits,
                pages: Vec::new(),
                buckets: 0,
            },
            written: 0,
            starts: Vec::new(),
            open: false,
            closed: true,
        }
    }

    /// Places the next bucket of `length` bytes. Hands the bytes that close the previous page to
    /// `emit` when the bucket does not fit it; the caller writes the bucket after this call.
    pub(crate) fn place<E>(
        &mut self,
        length: u64,
        emit: impl FnMut(&[u8]) -> Result<(), E>,
    ) -> Result<(), E> {
        let page_bytes = 1u64 << self.table.page_bits;
        if self.open {
            let in_page = self.in_page();
            let trailer = 2 * (self.starts.len() as u64 + 1);
            if in_page + length + trailer <= page_bytes {
                self.starts.push(in_page as u16);
                self.table.buckets += 1;
                self.written += length;
                return Ok(());
            }
        }
        self.close(emit)?;
        let mut starts_before = self.table.buckets;
        let mut rest = length;
        loop {
            let data = rest.min(page_bytes);
            self.table.pages.push(PageRow {
                starts_before,
                data_end: data as u32,
            });
            rest -= data;
            if rest == 0 {
                break;
            }
            starts_before = self.table.buckets + 1;
        }
        self.table.buckets += 1;
        self.written += length;
        self.open = length <= page_bytes;
        self.closed = false;
        Ok(())
    }

    /// Ends the part: hands the bytes that close its last page to `emit`.
    pub(crate) fn finish<E>(
        mut self,
        emit: impl FnMut(&[u8]) -> Result<(), E>,
    ) -> Result<PartTable, E> {
        self.close(emit)?;
        Ok(self.table)
    }

    /// Bytes of data in the last page.
    fn in_page(&self) -> u64 {
        let page_bytes = 1u64 << self.table.page_bits;
        let start = ((self.table.pages.len() as u64).saturating_sub(1)) * page_bytes;
        self.written - start
    }

    /// Writes the start table of the last page and pads it to its end.
    fn close<E>(&mut self, mut emit: impl FnMut(&[u8]) -> Result<(), E>) -> Result<(), E> {
        let data_end = self.in_page();
        let Some(last) = self.table.pages.last_mut().filter(|_| !self.closed) else {
            return Ok(());
        };
        last.data_end = data_end as u32;
        let end = self.table.byte_len();
        if !self.starts.is_empty() {
            let mut buffer = [0u8; 4096];
            for chunk in self.starts.chunks(buffer.len() / 2) {
                for (index, &start) in chunk.iter().enumerate() {
                    buffer[2 * index..2 * index + 2].copy_from_slice(&start.to_le_bytes());
                }
                let len = chunk.len() * 2;
                emit(&buffer[..len])?;
                self.written += len as u64;
            }
            self.starts.clear();
        }
        while self.written < end {
            let take = (end - self.written).min(ZERO_PAGE.len() as u64);
            emit(&ZERO_PAGE[..take as usize])?;
            self.written += take;
        }
        self.open = false;
        self.closed = true;
        Ok(())
    }
}

/// Zero bytes for padding without allocations.
static ZERO_PAGE: [u8; 4096] = [0u8; 4096];

#[cfg(test)]
#[path = "pages_tests.rs"]
mod tests;
