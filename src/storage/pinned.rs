//! A source with one byte range held locally (pinned), and the rest read from another source.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::counts::count_pinned;
use super::{ReadAt, ReadCost, checked_end};
use std::io;
use std::ops::Range;
use std::sync::Arc;

/// A source whose bytes `range` come from a local copy and all others from `rest`, for example
/// S3 through the block cache.
pub struct PinnedSource {
    pinned: Arc<dyn ReadAt>,
    range: Range<u64>,
    rest: Arc<dyn ReadAt>,
}

impl PinnedSource {
    /// Reads `range` from `pinned`, which holds exactly those bytes, and the rest from `rest`.
    pub fn new(pinned: Arc<dyn ReadAt>, range: Range<u64>, rest: Arc<dyn ReadAt>) -> Self {
        Self {
            pinned,
            range,
            rest,
        }
    }

    /// The part of `offset..end` that lies in the pinned range; empty at the end of the part
    /// before it when they do not meet.
    fn inside(&self, offset: u64, end: u64) -> Range<u64> {
        let start = offset.max(self.range.start).min(end);
        start..end.min(self.range.end).max(start)
    }

    fn lend(&self, offset: u64, length: u64, warm: bool, visit: &mut dyn FnMut(&[u8])) -> bool {
        let Some(end) = offset
            .checked_add(length)
            .filter(|&end| end <= self.rest.size())
        else {
            return false;
        };
        let place = if self.range.start <= offset && end <= self.range.end {
            Some(offset - self.range.start)
        } else if end <= self.range.start || offset >= self.range.end {
            None
        } else {
            return false;
        };
        let (source, at) = place.map_or((&self.rest, offset), |at| (&self.pinned, at));
        let lent = if warm {
            source.with_warm_mapped(at, length, visit)
        } else {
            source.with_mapped(at, length, visit)
        };
        if lent && place.is_some() {
            count_pinned();
        }
        lent
    }
}

impl ReadAt for PinnedSource {
    fn read_exact_at(&self, offset: u64, buffer: &mut [u8]) -> io::Result<()> {
        let end = checked_end(offset, buffer.len(), self.rest.size())?;
        let inside = self.inside(offset, end);
        let (head, tail) = buffer.split_at_mut((inside.start - offset) as usize);
        let (middle, tail) = tail.split_at_mut((inside.end - inside.start) as usize);
        if !head.is_empty() {
            self.rest.read_exact_at(offset, head)?;
        }
        if !middle.is_empty() {
            count_pinned();
            self.pinned
                .read_exact_at(inside.start - self.range.start, middle)?;
        }
        if !tail.is_empty() {
            self.rest.read_exact_at(inside.end, tail)?;
        }
        Ok(())
    }

    fn size(&self) -> u64 {
        self.rest.size()
    }

    fn version(&self) -> io::Result<u64> {
        self.rest.version()
    }

    fn kernel_advice(&self) -> bool {
        self.rest.kernel_advice()
    }

    fn will_need(&self, offset: u64, length: u64) {
        let end = offset.saturating_add(length);
        let inside = self.inside(offset, end);
        if inside.start < inside.end {
            let at = inside.start - self.range.start;
            self.pinned.will_need(at, inside.end - inside.start);
        }
        if offset < inside.start {
            self.rest.will_need(offset, inside.start - offset);
        }
        if inside.end < end {
            self.rest.will_need(inside.end, end - inside.end);
        }
    }

    fn will_need_kept(&self, offset: u64, length: u64, keep: &[Range<u64>]) {
        let end = offset.saturating_add(length).min(self.size());
        let inside = self.inside(offset, end);
        if !inside.is_empty() {
            let at = inside.start - self.range.start;
            super::hint_segment(self.pinned.as_ref(), inside.clone(), at, keep);
        }
        super::hint_segment(self.rest.as_ref(), offset..inside.start, offset, keep);
        super::hint_segment(self.rest.as_ref(), inside.end..end, inside.end, keep);
    }

    /// A part is pinned so that its reads are local, so they cost what the local copy's cost.
    fn read_cost(&self) -> ReadCost {
        self.pinned.read_cost()
    }

    fn read_cost_at(&self, offset: u64, length: u64) -> ReadCost {
        if self.range.start <= offset
            && offset
                .checked_add(length)
                .is_some_and(|end| end <= self.range.end)
        {
            self.pinned.read_cost_at(offset - self.range.start, length)
        } else {
            self.rest.read_cost_at(offset, length)
        }
    }

    fn with_mapped(&self, offset: u64, length: u64, visit: &mut dyn FnMut(&[u8])) -> bool {
        self.lend(offset, length, false, visit)
    }

    fn with_warm_mapped(&self, offset: u64, length: u64, visit: &mut dyn FnMut(&[u8])) -> bool {
        self.lend(offset, length, true, visit)
    }

    fn read_ranges_at(&self, ranges: &mut [(u64, &mut [u8])]) -> io::Result<()> {
        let size = self.rest.size();
        for (offset, buffer) in ranges.iter() {
            checked_end(*offset, buffer.len(), size)?;
        }
        let mut pinned_ranges: Vec<(u64, &mut [u8])> = Vec::new();
        let mut rest_ranges: Vec<(u64, &mut [u8])> = Vec::new();
        for (offset, buffer) in ranges.iter_mut() {
            let offset = *offset;
            let end = offset + buffer.len() as u64;
            let inside = self.inside(offset, end);
            let (head, tail) = buffer.split_at_mut((inside.start - offset) as usize);
            let (middle, tail) = tail.split_at_mut((inside.end - inside.start) as usize);
            if !head.is_empty() {
                rest_ranges.push((offset, head));
            }
            if !middle.is_empty() {
                count_pinned();
                pinned_ranges.push((inside.start - self.range.start, middle));
            }
            if !tail.is_empty() {
                rest_ranges.push((inside.end, tail));
            }
        }
        if !pinned_ranges.is_empty() {
            self.pinned.read_ranges_at(&mut pinned_ranges)?;
        }
        if !rest_ranges.is_empty() {
            self.rest.read_ranges_at(&mut rest_ranges)?;
        }
        Ok(())
    }

    fn prefers_batched_reads(&self, offset: u64, length: u64) -> bool {
        let Some(end) = offset.checked_add(length) else {
            return false;
        };
        if self.range.start <= offset && end <= self.range.end {
            return self
                .pinned
                .prefers_batched_reads(offset - self.range.start, length);
        }
        if end <= self.range.start || offset >= self.range.end {
            return self.rest.prefers_batched_reads(offset, length);
        }
        false
    }

    fn is_memory_backed(&self) -> bool {
        if self.range.start == 0 && self.range.end >= self.rest.size() {
            self.pinned.is_memory_backed()
        } else {
            self.rest.is_memory_backed()
        }
    }

    fn memory_backed_at(&self, offset: u64, length: u64) -> bool {
        let Some(end) = offset.checked_add(length) else {
            return false;
        };
        if self.range.start <= offset && end <= self.range.end {
            self.pinned
                .memory_backed_at(offset - self.range.start, length)
        } else if end <= self.range.start || offset >= self.range.end {
            self.rest.memory_backed_at(offset, length)
        } else {
            self.pinned.is_memory_backed() && self.rest.is_memory_backed()
        }
    }
}

/// A source whose pages of `page` bytes at `starts` come from a local copy that holds them one
/// after another, and all other bytes from `rest`. A shard pins the header page of every packed
/// sequence of a sequence file this way.
pub struct PinnedPages {
    pinned: Arc<dyn ReadAt>,
    /// Where the pages start, ascending, each at least `page` bytes after the one before.
    starts: Vec<u64>,
    page: u64,
    rest: Arc<dyn ReadAt>,
}

impl PinnedPages {
    /// Reads the pages at `starts` (ascending, not overlapping) from `pinned`, the rest from
    /// `rest`.
    pub fn new(
        pinned: Arc<dyn ReadAt>,
        starts: Vec<u64>,
        page: u64,
        rest: Arc<dyn ReadAt>,
    ) -> Self {
        Self {
            pinned,
            starts,
            page,
            rest,
        }
    }

    /// The part of `at..end` that starts at `at` and lies in one page, or before the next one:
    /// its end, and the place of its page in the pinned copy when it is pinned.
    fn piece(&self, at: u64, end: u64) -> (u64, Option<u64>) {
        let next = self.starts.partition_point(|&start| start <= at);
        if let Some(index) = next.checked_sub(1) {
            let start = self.starts[index];
            if at < start + self.page {
                let place = index as u64 * self.page + at - start;
                return ((start + self.page).min(end), Some(place));
            }
        }
        let stop = self.starts.get(next).map_or(end, |&start| start.min(end));
        (stop, None)
    }

    fn lend(&self, offset: u64, length: u64, warm: bool, visit: &mut dyn FnMut(&[u8])) -> bool {
        let Some(end) = offset
            .checked_add(length)
            .filter(|&end| end <= self.rest.size())
        else {
            return false;
        };
        let (stop, place) = self.piece(offset, end);
        if stop != end {
            return false;
        }
        let (source, at) = place.map_or((&self.rest, offset), |at| (&self.pinned, at));
        let lent = if warm {
            source.with_warm_mapped(at, length, visit)
        } else {
            source.with_mapped(at, length, visit)
        };
        if lent && place.is_some() {
            count_pinned();
        }
        lent
    }
}

impl ReadAt for PinnedPages {
    fn read_exact_at(&self, offset: u64, buffer: &mut [u8]) -> io::Result<()> {
        let end = checked_end(offset, buffer.len(), self.rest.size())?;
        let mut at = offset;
        while at < end {
            let (stop, place) = self.piece(at, end);
            let part = &mut buffer[(at - offset) as usize..(stop - offset) as usize];
            match place {
                Some(place) => {
                    count_pinned();
                    self.pinned.read_exact_at(place, part)?;
                }
                None => self.rest.read_exact_at(at, part)?,
            }
            at = stop;
        }
        Ok(())
    }

    fn size(&self) -> u64 {
        self.rest.size()
    }

    fn version(&self) -> io::Result<u64> {
        self.rest.version()
    }

    fn kernel_advice(&self) -> bool {
        self.rest.kernel_advice()
    }

    fn will_need(&self, offset: u64, length: u64) {
        let end = offset.saturating_add(length).min(self.rest.size());
        let mut at = offset;
        while at < end {
            let (stop, place) = self.piece(at, end);
            match place {
                Some(place) => self.pinned.will_need(place, stop - at),
                None => self.rest.will_need(at, stop - at),
            }
            at = stop;
        }
    }

    fn will_need_kept(&self, offset: u64, length: u64, keep: &[Range<u64>]) {
        let end = offset.saturating_add(length).min(self.size());
        let mut at = offset;
        while at < end {
            let (stop, place) = self.piece(at, end);
            let (source, start) = place.map_or((&self.rest, at), |p| (&self.pinned, p));
            super::hint_segment(source.as_ref(), at..stop, start, keep);
            at = stop;
        }
    }

    /// Most bytes are not in the pages, so reads cost what those of the rest cost.
    fn read_cost(&self) -> ReadCost {
        self.rest.read_cost()
    }

    fn read_cost_at(&self, offset: u64, length: u64) -> ReadCost {
        if let Some(end) = offset.checked_add(length)
            && let (stop, Some(place)) = self.piece(offset, end)
            && stop == end
        {
            return self.pinned.read_cost_at(place, length);
        }
        self.rest.read_cost_at(offset, length)
    }

    fn with_mapped(&self, offset: u64, length: u64, visit: &mut dyn FnMut(&[u8])) -> bool {
        self.lend(offset, length, false, visit)
    }

    fn with_warm_mapped(&self, offset: u64, length: u64, visit: &mut dyn FnMut(&[u8])) -> bool {
        self.lend(offset, length, true, visit)
    }

    fn read_ranges_at(&self, ranges: &mut [(u64, &mut [u8])]) -> io::Result<()> {
        let size = self.rest.size();
        for (offset, buffer) in ranges.iter() {
            checked_end(*offset, buffer.len(), size)?;
        }
        let mut pinned_ranges: Vec<(u64, &mut [u8])> = Vec::new();
        let mut rest_ranges: Vec<(u64, &mut [u8])> = Vec::new();
        for (offset, buffer) in ranges.iter_mut() {
            let mut at = *offset;
            let end = at + buffer.len() as u64;
            let mut rem: &mut [u8] = buffer;
            while at < end {
                let (stop, place) = self.piece(at, end);
                let (part, tail) = rem.split_at_mut((stop - at) as usize);
                rem = tail;
                match place {
                    Some(place) => {
                        count_pinned();
                        pinned_ranges.push((place, part));
                    }
                    None => rest_ranges.push((at, part)),
                }
                at = stop;
            }
        }
        if !pinned_ranges.is_empty() {
            self.pinned.read_ranges_at(&mut pinned_ranges)?;
        }
        if !rest_ranges.is_empty() {
            self.rest.read_ranges_at(&mut rest_ranges)?;
        }
        Ok(())
    }

    fn prefers_batched_reads(&self, offset: u64, length: u64) -> bool {
        let Some(end) = offset.checked_add(length) else {
            return false;
        };
        if end > self.rest.size() {
            return false;
        }
        let (stop, place) = self.piece(offset, end);
        if stop == end {
            match place {
                Some(place) => self.pinned.prefers_batched_reads(place, length),
                None => self.rest.prefers_batched_reads(offset, length),
            }
        } else {
            self.rest.prefers_batched_reads(offset, length)
        }
    }

    fn is_memory_backed(&self) -> bool {
        self.rest.is_memory_backed()
    }

    fn memory_backed_at(&self, offset: u64, length: u64) -> bool {
        let Some(end) = offset
            .checked_add(length)
            .filter(|&end| end <= self.rest.size())
        else {
            return false;
        };
        let (stop, place) = self.piece(offset, end);
        if stop == end {
            match place {
                Some(place) => self.pinned.memory_backed_at(place, length),
                None => self.rest.memory_backed_at(offset, length),
            }
        } else {
            self.pinned.is_memory_backed() && self.rest.is_memory_backed()
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ranges_split_exactly() {
        let data: Vec<u8> = (0..=255).cycle().take(10_000).collect();
        let pinned = Arc::new(data[3_000..7_000].to_vec());
        // The rest holds zeros where the pin lies, so bytes from the wrong side show.
        let mut rest = data.clone();
        rest[3_000..7_000].fill(0);
        let source = PinnedSource::new(pinned, 3_000..7_000, Arc::new(rest.clone()));
        assert_eq!(source.size(), 10_000);
        // In-memory Vec<u8> pins lend their mapped bytes directly; unmapped sources do not.
        let mut seen_vec = Vec::new();
        assert!(source.with_mapped(3_100, 50, &mut |bytes| seen_vec = bytes.to_vec()));
        assert_eq!(seen_vec, data[3_100..3_150]);
        assert!(!source.with_mapped(2_990, 20, &mut |_| {}));
        struct Unmapped(Vec<u8>);
        impl ReadAt for Unmapped {
            fn read_exact_at(&self, offset: u64, buffer: &mut [u8]) -> io::Result<()> {
                self.0.read_exact_at(offset, buffer)
            }
            fn size(&self) -> u64 {
                self.0.size()
            }
            fn read_cost(&self) -> ReadCost {
                ReadCost::Request
            }
        }
        let mixed = PinnedSource::new(
            Arc::new(data[3000..7000].to_vec()),
            3000..7000,
            Arc::new(Unmapped(rest.clone())),
        );
        assert_eq!(mixed.read_cost_at(3000, 4000), ReadCost::Local);
        assert_eq!(mixed.read_cost_at(2999, 2), ReadCost::Request);
        assert_eq!(mixed.read_cost_at(7000, 1), ReadCost::Request);
        assert!(!mixed.is_memory_backed());
        assert!(mixed.memory_backed_at(3000, 4000));
        assert!(!mixed.memory_backed_at(2999, 2));
        assert!(!mixed.memory_backed_at(7000, 1));
        let whole_pin = PinnedSource::new(
            Arc::new(data.clone()),
            0..data.len() as u64,
            Arc::new(Unmapped(rest.clone())),
        );
        assert!(whole_pin.is_memory_backed());
        assert!(mixed.with_warm_mapped(3010, 10, &mut |b| assert_eq!(b, &data[3010..3020])));
        let unmapped = PinnedSource::new(
            Arc::new(Unmapped(data[3_000..7_000].to_vec())),
            3_000..7_000,
            Arc::new(Unmapped(rest.clone())),
        );
        assert!(!unmapped.with_mapped(3_100, 50, &mut |_| {}));
        // A MappedFile pin also lends the bytes that lie wholly inside it.
        let lent = super::super::MappedFile::read_from(&data[3_000..7_000].to_vec()).unwrap();
        let lent = PinnedSource::new(Arc::new(lent), 3_000..7_000, Arc::new(rest));
        let mut seen = Vec::new();
        assert!(lent.with_mapped(3_100, 50, &mut |bytes| seen = bytes.to_vec()));
        assert_eq!(seen, data[3_100..3_150]);
        assert!(!lent.with_mapped(2_990, 20, &mut |_| {}));
        // Stacked mapped pins (e.g., sketch in RAM underneath locators on SSD) lend both ranges.
        let second = super::super::MappedFile::read_from(&data[7_000..9_000].to_vec()).unwrap();
        let stacked = PinnedSource::new(Arc::new(second), 7_000..9_000, Arc::new(lent));
        let mut seen_inner = Vec::new();
        assert!(stacked.with_mapped(3_100, 50, &mut |bytes| seen_inner = bytes.to_vec()));
        assert_eq!(seen_inner, data[3_100..3_150]);
        let mut seen_outer = Vec::new();
        assert!(stacked.with_mapped(7_200, 40, &mut |bytes| seen_outer = bytes.to_vec()));
        assert_eq!(seen_outer, data[7_200..7_240]);
        assert!(!stacked.with_mapped(6_990, 20, &mut |_| {}));
        for (offset, length) in [
            (0, 100),
            (2_990, 20),
            (3_000, 4_000),
            (6_990, 20),
            (0, 10_000),
            (8_000, 50),
        ] {
            let mut buffer = vec![0; length];
            source.read_exact_at(offset as u64, &mut buffer).unwrap();
            assert_eq!(buffer, data[offset..offset + length], "{offset} {length}");
        }
        assert!(source.read_exact_at(9_999, &mut [0; 2]).is_err());
        source.will_need(0, 10_000);
        source.will_need(9_000, u64::MAX);

        // Batched reads split cleanly across pinned and rest ranges.
        let mut b0 = vec![0; 100];
        let mut b1 = vec![0; 200];
        let mut b2 = vec![0; 500];
        let mut b3 = vec![0; 150];
        source
            .read_ranges_at(&mut [
                (0, &mut b0),
                (2_900, &mut b1),
                (4_000, &mut b2),
                (6_950, &mut b3),
            ])
            .unwrap();
        assert_eq!(b0, data[0..100]);
        assert_eq!(b1, data[2_900..3_100]);
        assert_eq!(b2, data[4_000..4_500]);
        assert_eq!(b3, data[6_950..7_100]);
        assert!(source.read_ranges_at(&mut [(9_950, &mut b0)]).is_err());
    }

    #[test]
    fn pages_split_exactly() {
        let data: Vec<u8> = (0..=255).cycle().take(10_000).collect();
        let starts = vec![1_000, 4_000, 4_100];
        let page = 100;
        let pinned: Vec<u8> = (starts.iter())
            .flat_map(|&start| data[start as usize..(start + page) as usize].to_vec())
            .collect();
        let mut rest = data.clone();
        for &start in &starts {
            rest[start as usize..(start + page) as usize].fill(0);
        }
        let source = PinnedPages::new(Arc::new(pinned), starts, page, Arc::new(rest));
        assert!(source.with_mapped(4000, 100, &mut |b| assert_eq!(b, &data[4000..4100])));
        assert!(source.with_warm_mapped(4150, 50, &mut |b| assert_eq!(b, &data[4150..4200])));
        assert!(!source.with_mapped(4099, 2, &mut |_| panic!()));
        assert!(!source.with_warm_mapped(999, 2, &mut |_| panic!()));
        assert_eq!(source.size(), 10_000);
        for (offset, length) in [
            (0, 100),
            (990, 20),
            (1_000, 100),
            (1_050, 3_100),
            (4_000, 200),
            (4_150, 10),
            (0, 10_000),
            (9_999, 1),
        ] {
            let mut buffer = vec![0; length];
            source.read_exact_at(offset as u64, &mut buffer).unwrap();
            assert_eq!(buffer, data[offset..offset + length], "{offset} {length}");
        }
        assert!(source.read_exact_at(9_999, &mut [0; 2]).is_err());
        source.will_need(0, 10_000);
        source.will_need(9_000, u64::MAX);

        // Batched reads split cleanly across pinned pages (1_000, 4_000, 4_100) and rest ranges.
        let mut p0 = vec![0; 120];
        let mut p1 = vec![0; 3_100];
        let mut p2 = vec![0; 50];
        source
            .read_ranges_at(&mut [(990, &mut p0), (1_050, &mut p1), (4_150, &mut p2)])
            .unwrap();
        assert_eq!(p0, data[990..1_110]);
        assert_eq!(p1, data[1_050..4_150]);
        assert_eq!(p2, data[4_150..4_200]);
        assert!(source.read_ranges_at(&mut [(9_980, &mut p2)]).is_err());
    }
}
