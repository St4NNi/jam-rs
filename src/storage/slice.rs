//! A source that reads one byte range of another source as a whole file.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::{ReadAt, ReadCost, checked_end};
use std::io;
use std::ops::Range;
use std::sync::Arc;

/// The bytes `range` of `inner`, read from offset 0, for example one assembly in a sequence file.
pub struct SliceSource {
    inner: Arc<dyn ReadAt>,
    range: Range<u64>,
}

impl SliceSource {
    /// The bytes `range` of `inner`; it fails when the range does not lie within `inner`.
    pub fn new(inner: Arc<dyn ReadAt>, range: Range<u64>) -> io::Result<Self> {
        let length = (range.end.checked_sub(range.start)).ok_or_else(super::past_the_end)?;
        checked_end(range.start, length as usize, inner.size())?;
        Ok(Self { inner, range })
    }
}

impl ReadAt for SliceSource {
    fn read_exact_at(&self, offset: u64, buffer: &mut [u8]) -> io::Result<()> {
        checked_end(offset, buffer.len(), self.size())?;
        self.inner.read_exact_at(self.range.start + offset, buffer)
    }

    fn read_ranges_at(&self, ranges: &mut [(u64, &mut [u8])]) -> io::Result<()> {
        let size = self.size();
        for (offset, buffer) in ranges.iter() {
            checked_end(*offset, buffer.len(), size)?;
        }
        let mut shifted: Vec<(u64, &mut [u8])> = ranges
            .iter_mut()
            .map(|(offset, buffer)| (self.range.start + *offset, &mut **buffer))
            .collect();
        self.inner.read_ranges_at(&mut shifted)
    }

    fn size(&self) -> u64 {
        self.range.end - self.range.start
    }

    fn version(&self) -> io::Result<u64> {
        self.inner.version()
    }

    fn will_need(&self, offset: u64, length: u64) {
        let length = length.min(self.size().saturating_sub(offset));
        if length > 0 {
            self.inner.will_need(self.range.start + offset, length);
        }
    }

    fn will_need_kept(&self, offset: u64, length: u64, keep: &[Range<u64>]) {
        let end = offset.saturating_add(length).min(self.size());
        if offset < end {
            super::hint_segment(
                self.inner.as_ref(),
                offset..end,
                self.range.start + offset,
                keep,
            );
        }
    }

    fn kernel_advice(&self) -> bool {
        self.inner.kernel_advice()
    }

    fn read_cost(&self) -> ReadCost {
        self.inner.read_cost()
    }

    fn with_mapped(&self, offset: u64, length: u64, visit: &mut dyn FnMut(&[u8])) -> bool {
        let fits = usize::try_from(length)
            .is_ok_and(|bytes| checked_end(offset, bytes, self.size()).is_ok());
        if !fits {
            return false;
        }
        self.inner
            .with_mapped(self.range.start + offset, length, visit)
    }

    fn read_cost_at(&self, offset: u64, length: u64) -> ReadCost {
        self.inner
            .read_cost_at(self.range.start.saturating_add(offset), length)
    }

    fn with_warm_mapped(&self, offset: u64, length: u64, visit: &mut dyn FnMut(&[u8])) -> bool {
        let fits = usize::try_from(length)
            .is_ok_and(|bytes| checked_end(offset, bytes, self.size()).is_ok());
        if !fits {
            return false;
        }
        self.inner
            .with_warm_mapped(self.range.start + offset, length, visit)
    }

    fn prefers_batched_reads(&self, offset: u64, length: u64) -> bool {
        let fits = usize::try_from(length)
            .is_ok_and(|bytes| checked_end(offset, bytes, self.size()).is_ok());
        fits && self
            .inner
            .prefers_batched_reads(self.range.start + offset, length)
    }

    fn is_memory_backed(&self) -> bool {
        self.inner.is_memory_backed()
    }

    fn memory_backed_at(&self, offset: u64, length: u64) -> bool {
        let fits = usize::try_from(length)
            .is_ok_and(|bytes| checked_end(offset, bytes, self.size()).is_ok());
        fits && self
            .inner
            .memory_backed_at(self.range.start + offset, length)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn slice_reads_range() {
        let data: Vec<u8> = (0..=255).cycle().take(10_000).collect();
        let source = SliceSource::new(Arc::new(data.clone()), 4_096..6_000).unwrap();
        assert_eq!(source.size(), 1_904);
        let mut buffer = vec![0; 100];
        source.read_exact_at(1_804, &mut buffer).unwrap();
        assert_eq!(buffer, data[5_900..6_000]);
        assert!(source.read_exact_at(1_805, &mut buffer).is_err());
        assert!(SliceSource::new(Arc::new(data.clone()), 9_000..10_001).is_err());
        let (start, end) = (5, 4);
        assert!(SliceSource::new(Arc::new(data.clone()), start..end).is_err());
        source.will_need(1_900, 100);

        let mut a = vec![0u8; 32];
        let mut b = vec![0u8; 64];
        source
            .read_ranges_at(&mut [(10, &mut a), (1_800, &mut b)])
            .unwrap();
        assert_eq!(a, data[4_106..4_138]);
        assert_eq!(b, data[5_896..5_960]);
        assert!(source.read_ranges_at(&mut [(1_850, &mut b)]).is_err());

        let mapped = super::super::MappedFile::read_from(&data).unwrap();
        let mapped_slice = SliceSource::new(Arc::new(mapped), 4_096..6_000).unwrap();
        assert!(mapped_slice.is_memory_backed());
        assert!(mapped_slice.memory_backed_at(100, 50));
        assert!(!mapped_slice.memory_backed_at(1_900, 10));
        let mut lent = Vec::new();
        assert!(mapped_slice.with_mapped(100, 50, &mut |bytes| lent = bytes.to_vec()));
        assert_eq!(lent, data[4_196..4_246]);
        assert!(!mapped_slice.with_mapped(1_900, 10, &mut |_| {}));
    }
}
