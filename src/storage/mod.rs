//! Reading bytes by offset from local files, S3 byte ranges, pinned ranges and the block cache.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

mod cache;
mod checked;
mod counts;
mod error;
mod etags;
mod kept;
mod local;
mod mapped;
mod pack_index;
mod packs;
mod pinned;
mod readahead;
mod s3;
mod slice;

pub use cache::{BlockCache, CacheConfig, CachedSource, DiskConfig};
pub use checked::Checked;
pub use counts::StorageCounts;
pub use error::StorageError;
pub use etags::{ChangedError, is_changed};
pub use local::LocalFile;
pub(crate) use local::warm_map_cap;
pub use mapped::MappedFile;
pub use packs::DiskCounts;
pub use pinned::{PinnedPages, PinnedSource};
pub use s3::{ChangeHook, S3Config, S3Limits, S3MultipartUpload, S3Object};
pub use slice::SliceSource;

use futures_util::future::BoxFuture;
use std::io;
use std::ops::Range;
use std::sync::{Mutex, MutexGuard, PoisonError};
use tokio_util::bytes::Bytes;

/// Positional reads from an immutable file or object, shared by many threads.
pub trait ReadAt: Send + Sync {
    /// Fills `buffer` with the bytes that start at `offset`, or fails.
    fn read_exact_at(&self, offset: u64, buffer: &mut [u8]) -> io::Result<()>;

    /// Fetches a cache run. Remote sources can return their received buffer directly.
    fn read_bytes(&self, range: Range<u64>) -> BoxFuture<'_, io::Result<Bytes>> {
        Box::pin(async move {
            let length = range
                .end
                .checked_sub(range.start)
                .filter(|_| range.end <= self.size())
                .ok_or_else(past_the_end)?;
            let mut bytes = vec![0; usize::try_from(length).map_err(|_| past_the_end())?];
            self.read_exact_at(range.start, &mut bytes)?;
            Ok(bytes.into())
        })
    }

    /// The size of the file or object in bytes.
    fn size(&self) -> u64;

    /// Tells the source that a range will be read soon. It never changes what is read.
    fn will_need(&self, _offset: u64, _length: u64) {}

    /// Whether `will_need` on this slow source only advises the kernel, so that bulk reads may
    /// advise ahead of demand without starting fetches of their own.
    fn kernel_advice(&self) -> bool {
        false
    }

    /// Fetch a joined span. Only the absolute byte ranges in `keep` need caching.
    fn will_need_kept(&self, offset: u64, length: u64, _keep: &[Range<u64>]) {
        self.will_need(offset, length);
    }

    /// A number that names the version of the bytes; it differs when the object was replaced.
    /// A source that never changes gives 0.
    fn version(&self) -> io::Result<u64> {
        Ok(0)
    }

    /// Returns the version without I/O, or None to defer the lookup to a hint worker.
    fn ready_version(&self) -> io::Result<Option<u64>> {
        Ok(None)
    }

    /// What each read costs beyond its bytes, which decides how close ranges are read together.
    fn read_cost(&self) -> ReadCost {
        ReadCost::Local
    }

    /// The cost of this range, including any pins covering it.
    fn read_cost_at(&self, _offset: u64, _length: u64) -> ReadCost {
        self.read_cost()
    }

    /// Calls `visit` with the bytes `offset..offset + length` without a copy and returns true,
    /// when the source maps them from a local file or holds them in memory. Otherwise it calls
    /// nothing and returns false, and the bytes must be read by `read_exact_at`.
    fn with_mapped(&self, _offset: u64, _length: u64, _visit: &mut dyn FnMut(&[u8])) -> bool {
        false
    }

    /// Lends bytes already read and verified by the caller.
    fn with_warm_mapped(&self, offset: u64, length: u64, visit: &mut dyn FnMut(&[u8])) -> bool {
        self.with_mapped(offset, length, visit)
    }

    /// Fills each `(offset, buffer)` range from the source, failing if any range lies past the
    /// end or fails to read. Sources backed by asynchronous local I/O may submit ranges in
    /// concurrent batches; the default reads each range in order with `read_exact_at`.
    fn read_ranges_at(&self, ranges: &mut [(u64, &mut [u8])]) -> io::Result<()> {
        for (offset, buffer) in ranges {
            self.read_exact_at(*offset, buffer)?;
        }
        Ok(())
    }

    /// Whether cold multi-span reads within `offset..offset + length` should use batched
    /// `read_ranges_at` (for example Linux `io_uring` on block storage) rather than synchronous
    /// page faults through `with_mapped`.
    fn prefers_batched_reads(&self, _offset: u64, _length: u64) -> bool {
        false
    }

    /// Whether this source resides in RAM so zero-copy `with_mapped` incurs no disk page faults.
    fn is_memory_backed(&self) -> bool {
        false
    }

    /// Whether `offset..offset + length` resides in RAM, including RAM-pinned sub-ranges.
    fn memory_backed_at(&self, _offset: u64, _length: u64) -> bool {
        self.is_memory_backed()
    }
}

/// What one read of a source costs beyond its bytes. Two ranges are read as one when the bytes
/// between them cost less than one more read; the joined read stops growing at a limit, and the
/// block cache fetches it in parts, several at once.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ReadCost {
    /// A local disk: one more read costs about the system time of copying 5 KiB more (measured
    /// on worm).
    Local,
    /// A network file system such as CephFS: one more read costs about as much as 64 KiB more.
    Network,
    /// A store where each read is one request, as S3: about 60 ms per request. With 256
    /// requests in flight on a link of 1 GiB/s, one stream moves about 4 MiB/s, so 60 ms of it
    /// are about 256 KiB.
    Request,
}

impl ReadCost {
    /// Ranges with fewer bytes than this between them are read as one.
    pub fn join_gap(self) -> u64 {
        match self {
            Self::Local => 8 << 10,
            Self::Network => 64 << 10,
            Self::Request => 256 << 10,
        }
    }

    /// Joined reads stop growing at this size.
    pub fn join_limit(self) -> u64 {
        match self {
            Self::Local => 1 << 20,
            Self::Network | Self::Request => 4 << 20,
        }
    }

    /// Most bytes that the block cache fetches with one request. A larger read is fetched in
    /// parts, several at once.
    pub fn part_bytes(self) -> u64 {
        1 << 20
    }
}

impl<T: ReadAt + ?Sized> ReadAt for Box<T> {
    fn read_exact_at(&self, offset: u64, buffer: &mut [u8]) -> io::Result<()> {
        (**self).read_exact_at(offset, buffer)
    }

    fn read_bytes(&self, range: Range<u64>) -> BoxFuture<'_, io::Result<Bytes>> {
        (**self).read_bytes(range)
    }

    fn size(&self) -> u64 {
        (**self).size()
    }

    fn will_need(&self, offset: u64, length: u64) {
        (**self).will_need(offset, length)
    }
    fn kernel_advice(&self) -> bool {
        (**self).kernel_advice()
    }
    fn will_need_kept(&self, offset: u64, length: u64, keep: &[Range<u64>]) {
        (**self).will_need_kept(offset, length, keep)
    }
    fn version(&self) -> io::Result<u64> {
        (**self).version()
    }

    fn ready_version(&self) -> io::Result<Option<u64>> {
        (**self).ready_version()
    }

    fn read_cost(&self) -> ReadCost {
        (**self).read_cost()
    }

    fn with_mapped(&self, offset: u64, length: u64, visit: &mut dyn FnMut(&[u8])) -> bool {
        (**self).with_mapped(offset, length, visit)
    }

    fn with_warm_mapped(&self, offset: u64, length: u64, visit: &mut dyn FnMut(&[u8])) -> bool {
        (**self).with_warm_mapped(offset, length, visit)
    }

    fn read_cost_at(&self, offset: u64, length: u64) -> ReadCost {
        (**self).read_cost_at(offset, length)
    }

    fn read_ranges_at(&self, ranges: &mut [(u64, &mut [u8])]) -> io::Result<()> {
        (**self).read_ranges_at(ranges)
    }

    fn prefers_batched_reads(&self, offset: u64, length: u64) -> bool {
        (**self).prefers_batched_reads(offset, length)
    }

    fn is_memory_backed(&self) -> bool {
        (**self).is_memory_backed()
    }

    fn memory_backed_at(&self, offset: u64, length: u64) -> bool {
        (**self).memory_backed_at(offset, length)
    }
}

impl<T: ReadAt + ?Sized> ReadAt for std::sync::Arc<T> {
    fn read_exact_at(&self, offset: u64, buffer: &mut [u8]) -> io::Result<()> {
        (**self).read_exact_at(offset, buffer)
    }

    fn read_bytes(&self, range: Range<u64>) -> BoxFuture<'_, io::Result<Bytes>> {
        (**self).read_bytes(range)
    }

    fn size(&self) -> u64 {
        (**self).size()
    }

    fn will_need(&self, offset: u64, length: u64) {
        (**self).will_need(offset, length)
    }
    fn kernel_advice(&self) -> bool {
        (**self).kernel_advice()
    }
    fn will_need_kept(&self, offset: u64, length: u64, keep: &[Range<u64>]) {
        (**self).will_need_kept(offset, length, keep)
    }

    fn version(&self) -> io::Result<u64> {
        (**self).version()
    }

    fn ready_version(&self) -> io::Result<Option<u64>> {
        (**self).ready_version()
    }

    fn read_cost(&self) -> ReadCost {
        (**self).read_cost()
    }

    fn with_mapped(&self, offset: u64, length: u64, visit: &mut dyn FnMut(&[u8])) -> bool {
        (**self).with_mapped(offset, length, visit)
    }

    fn with_warm_mapped(&self, offset: u64, length: u64, visit: &mut dyn FnMut(&[u8])) -> bool {
        (**self).with_warm_mapped(offset, length, visit)
    }

    fn read_cost_at(&self, offset: u64, length: u64) -> ReadCost {
        (**self).read_cost_at(offset, length)
    }

    fn read_ranges_at(&self, ranges: &mut [(u64, &mut [u8])]) -> io::Result<()> {
        (**self).read_ranges_at(ranges)
    }

    fn prefers_batched_reads(&self, offset: u64, length: u64) -> bool {
        (**self).prefers_batched_reads(offset, length)
    }

    fn is_memory_backed(&self) -> bool {
        (**self).is_memory_backed()
    }

    fn memory_backed_at(&self, offset: u64, length: u64) -> bool {
        (**self).memory_backed_at(offset, length)
    }
}

impl ReadAt for Vec<u8> {
    fn read_exact_at(&self, offset: u64, buffer: &mut [u8]) -> io::Result<()> {
        read_slice(self, offset, buffer)
    }

    fn size(&self) -> u64 {
        self.len() as u64
    }

    fn with_mapped(&self, offset: u64, length: u64, visit: &mut dyn FnMut(&[u8])) -> bool {
        let Some(slice) = slice_at(self, offset, length) else {
            return false;
        };
        visit(slice);
        true
    }

    fn is_memory_backed(&self) -> bool {
        true
    }
}

/// Ranges closer than this many bytes are hinted as one at least, so low-IOPS volumes such as
/// Cinder merge nearby random bucket prefetches into fewer streaming `MADV_WILLNEED` IOs.
const HINT_GAP: u64 = 128 << 10;

/// Minimum maximum span for coalesced prefetch hints so Cinder can stream up to 2 MiB per hint
/// without changing `ReadCost::Local` `read_exact_at` grouping.
const HINT_LIMIT: u64 = 2 << 20;

/// Kept hints join remote ranges across smaller gaps and into smaller spans than plain hints:
/// the bytes between kept ranges are fetched but never cached.
const KEPT_GAP: u64 = 128 << 10;
const KEPT_LIMIT: u64 = 1 << 20;

/// Tells `source` that the byte ranges `start..end` will be read soon, joining ranges that lie
/// close together by their read cost. It never changes what is read.
pub fn will_need_ranges(source: &dyn ReadAt, ranges: &mut [(u64, u64)]) {
    ranges.sort_unstable();
    hint_sorted(source, ranges.iter().map(|&(start, end)| start..end));
}

/// Like [`will_need_ranges`], but ranges read by request join across at most 128 KiB into spans
/// of at most 1 MiB, and a block cache keeps only the blocks of the ranges themselves.
pub fn hint_kept_ranges(source: &dyn ReadAt, ranges: &mut [(u64, u64)]) {
    ranges.sort_unstable();
    let remote = hint_local(source, ranges.iter().map(|&(start, end)| start..end));
    hint_joined_kept(source, remote.into_iter(), KEPT_GAP, KEPT_LIMIT);
}

/// Input ranges must be in ascending order by start offset.
pub(crate) fn hint_sorted(source: &dyn ReadAt, ranges: impl Iterator<Item = Range<u64>>) {
    let remote = hint_local(source, ranges);
    hint_cost(source, ReadCost::Request, remote.into_iter());
}

/// Hints the ascending `ranges` read without requests, in runs of one cost with no request bytes
/// between, and returns the others. The cost of each range decides, so a local pin of part of a
/// remote file neither sets the policy of its remote ranges nor joins across remote bytes.
fn hint_local(source: &dyn ReadAt, ranges: impl Iterator<Item = Range<u64>>) -> Vec<Range<u64>> {
    let mut remote = Vec::new();
    let mut run = Vec::new();
    let (mut cost, mut end) = (ReadCost::Local, 0);
    for range in ranges.filter(|range| !range.is_empty()) {
        let at = source.read_cost_at(range.start, range.end - range.start);
        if at == ReadCost::Request {
            remote.push(range);
            continue;
        }
        let gap = range.start.saturating_sub(end);
        let joined =
            !run.is_empty() && at == cost && (gap == 0 || source.read_cost_at(end, gap) == cost);
        if !joined {
            hint_cost(source, cost, run.drain(..));
            (cost, end) = (at, 0);
        }
        end = end.max(range.end);
        run.push(range);
    }
    hint_cost(source, cost, run.into_iter());
    remote
}

/// Joins ascending `ranges` as reads of cost `cost` would be joined, and hints each span.
fn hint_cost(source: &dyn ReadAt, cost: ReadCost, ranges: impl Iterator<Item = Range<u64>>) {
    let (gap, limit) = (
        cost.join_gap().max(HINT_GAP),
        cost.join_limit().max(HINT_LIMIT),
    );
    hint_joined(ranges, gap, limit, |offset, length| {
        source.will_need(offset, length)
    });
}

/// Joins ascending `ranges` across gaps up to `gap` into spans up to `limit` and emits each.
pub(crate) fn hint_joined(
    ranges: impl Iterator<Item = Range<u64>>,
    gap: u64,
    limit: u64,
    mut emit: impl FnMut(u64, u64),
) {
    let mut ranges = ranges.filter(|range| !range.is_empty());
    let Some(mut span) = ranges.next() else {
        return;
    };
    for range in ranges {
        let end = span.end.max(range.end);
        if range.start > span.end.saturating_add(gap) || end - span.start > limit {
            emit(span.start, span.end - span.start);
            span = range;
        } else {
            span.end = end;
        }
    }
    emit(span.start, span.end - span.start);
}

pub(crate) fn hint_joined_kept(
    source: &dyn ReadAt,
    ranges: impl Iterator<Item = Range<u64>>,
    gap: u64,
    limit: u64,
) {
    let mut keep = Vec::<Range<u64>>::new();
    for Range { start, end } in ranges {
        if start >= end {
            continue;
        }
        if let Some(first) = keep.first().map(|range| range.start)
            && let Some(last) = keep.last_mut()
        {
            if start > last.end.saturating_add(gap) || end.max(last.end) - first > limit {
                source.will_need_kept(first, last.end - first, &keep);
                keep.clear();
            } else if start <= last.end {
                last.end = last.end.max(end);
                continue;
            }
        }
        keep.push(start..end);
    }
    if let Some(last) = keep.last() {
        source.will_need_kept(keep[0].start, last.end - keep[0].start, &keep);
    }
}

/// Clip wanted ranges to a source segment and translate to its backing file.
fn hint_segment(source: &dyn ReadAt, range: Range<u64>, at: u64, keep: &[Range<u64>]) {
    let wanted: Vec<_> = keep
        .iter()
        .filter_map(|item| {
            let start = item.start.max(range.start);
            let end = item.end.min(range.end);
            (start < end).then(|| at + (start - range.start)..at + (end - range.start))
        })
        .collect();
    if !wanted.is_empty() {
        source.will_need_kept(at, range.end - range.start, &wanted);
    }
}

/// Bytes of one piece of a long read, and the pieces asked for ahead of the one being read.
const AHEAD_PIECE: usize = 16 << 20;
const AHEAD_PIECES: u64 = 4;

/// Reads like `read_exact_at`, in pieces, and asks for the next pieces before each is read, so a
/// long read of a slow source has many requests in flight but only a few pieces ahead.
pub fn read_exact_ahead(source: &dyn ReadAt, offset: u64, buffer: &mut [u8]) -> io::Result<()> {
    let end = checked_end(offset, buffer.len(), source.size())?;
    let network = source.read_cost_at(offset, buffer.len() as u64) == ReadCost::Network;
    let advise = !network || source.kernel_advice();
    let mut hinted = offset;
    for (index, piece) in buffer.chunks_mut(AHEAD_PIECE).enumerate() {
        let start = offset + (index * AHEAD_PIECE) as u64;
        let until = end.min(start.saturating_add(AHEAD_PIECES * AHEAD_PIECE as u64));
        if advise && hinted < until {
            source.will_need(hinted, until - hinted);
            hinted = until;
        }
        if network {
            let mut ranges: Vec<_> = (piece.chunks_mut(1 << 20).enumerate())
                .map(|(i, part)| (start + (i << 20) as u64, part))
                .collect();
            source.read_ranges_at(&mut ranges)?;
        } else {
            source.read_exact_at(start, piece)?;
        }
    }
    Ok(())
}

/// Locks `mutex`. A thread that panicked while holding it leaves data that is still whole here,
/// so the lock is taken anyway.
pub(crate) fn lock<T>(mutex: &Mutex<T>) -> MutexGuard<'_, T> {
    mutex.lock().unwrap_or_else(PoisonError::into_inner)
}

/// Fills `buffer` with the bytes of `bytes` that start at `offset`, or fails past the end.
pub(crate) fn read_slice(bytes: &[u8], offset: u64, buffer: &mut [u8]) -> io::Result<()> {
    let part = usize::try_from(offset)
        .ok()
        .and_then(|start| bytes.get(start..start.checked_add(buffer.len())?))
        .ok_or_else(past_the_end)?;
    buffer.copy_from_slice(part);
    Ok(())
}

/// The bytes `offset..offset + length` of `bytes`, if they lie within it.
pub(crate) fn slice_at(bytes: &[u8], offset: u64, length: u64) -> Option<&[u8]> {
    let start = usize::try_from(offset).ok()?;
    bytes.get(start..start.checked_add(usize::try_from(length).ok()?)?)
}

/// The error of a read that starts or ends after the last byte.
pub(crate) fn past_the_end() -> io::Error {
    io::Error::new(io::ErrorKind::UnexpectedEof, "read past the end")
}

/// The end of the range `offset..offset + length`, if it lies within `size` bytes.
pub(crate) fn checked_end(offset: u64, length: usize, size: u64) -> io::Result<u64> {
    offset
        .checked_add(length as u64)
        .filter(|end| *end <= size)
        .ok_or_else(past_the_end)
}

#[cfg(test)]
pub(crate) use tests::Hinted;

#[cfg(test)]
mod tests {
    use super::*;

    /// Records the hints it gets; its reads cost `.1`.
    pub(crate) struct Hinted(pub(crate) Mutex<Vec<(u64, u64)>>, pub(crate) ReadCost);

    impl Default for Hinted {
        fn default() -> Self {
            Self(Mutex::default(), ReadCost::Local)
        }
    }

    impl ReadAt for Hinted {
        fn read_exact_at(&self, _offset: u64, _buffer: &mut [u8]) -> io::Result<()> {
            Ok(())
        }

        fn size(&self) -> u64 {
            u64::MAX
        }

        fn will_need(&self, offset: u64, length: u64) {
            lock(&self.0).push((offset, length));
        }

        fn read_cost(&self) -> ReadCost {
            self.1
        }
    }

    #[test]
    fn kept_ranges_forwarded() {
        use std::sync::Arc;
        #[derive(Default)]
        struct Wanted(Mutex<Vec<Range<u64>>>);
        impl ReadAt for Wanted {
            fn read_exact_at(&self, _: u64, _: &mut [u8]) -> io::Result<()> {
                panic!("unexpected read")
            }
            fn size(&self) -> u64 {
                100
            }
            fn will_need_kept(&self, offset: u64, length: u64, keep: &[Range<u64>]) {
                assert!(
                    keep.iter()
                        .all(|r| r.start >= offset && r.end <= offset + length)
                );
                lock(&self.0).extend_from_slice(keep);
            }
        }
        let config = S3Config::new(
            "test",
            None,
            true,
            S3Limits::default(),
            crate::test_support::runtime(),
        )
        .unwrap()
        .unsigned();
        let object = Arc::new(S3Object::open(&config, "s3://bucket/key", 100).unwrap());
        let rest = Arc::new(Wanted::default());
        let pinned = Arc::new(Wanted::default());
        let checked = Arc::new(Checked::new(rest.clone(), object));
        let source = PinnedSource::new(pinned.clone(), 20..40, checked);
        let slice = Box::new(SliceSource::new(Arc::new(source), 10..70).unwrap());
        hint_joined_kept(&slice, [1..14, 8..16, 25..35, 50..90].into_iter(), 20, 100);
        assert_eq!(*lock(&pinned.0), [0..6, 15..20]);
        assert_eq!(*lock(&rest.0), [11..20, 40..45, 60..70]);
        lock(&rest.0).clear();
        lock(&pinned.0).clear();
        let pages = PinnedPages::new(pinned.clone(), vec![20, 60], 10, rest.clone());
        pages.will_need_kept(0, 100, &[15..27, 45..48, 69..71]);
        assert_eq!(*lock(&pinned.0), [0..7, 19..20]);
        assert_eq!(*lock(&rest.0), [15..20, 45..48, 70..71]);
    }

    #[test]
    fn close_ranges_joined() {
        let source = Hinted::default();
        let mut ranges = [(HINT_GAP * 10, HINT_GAP * 10 + 8), (0, 8), (100, 4_000)];
        will_need_ranges(&source, &mut ranges);
        assert_eq!(*lock(&source.0), vec![(0, 4_000), (HINT_GAP * 10, 8)]);
        will_need_ranges(&source, &mut []);
        assert_eq!(lock(&source.0).len(), 2);
    }

    /// Long reads advise ahead on fast sources, and on slow ones only where advice reaches the
    /// kernel.
    #[test]
    fn bulk_advice_gated() {
        struct Advised(Hinted, bool);
        impl ReadAt for Advised {
            fn read_exact_at(&self, offset: u64, buffer: &mut [u8]) -> io::Result<()> {
                self.0.read_exact_at(offset, buffer)
            }
            fn size(&self) -> u64 {
                self.0.size()
            }
            fn will_need(&self, offset: u64, length: u64) {
                self.0.will_need(offset, length)
            }
            fn kernel_advice(&self) -> bool {
                self.1
            }
            fn read_cost(&self) -> ReadCost {
                self.0.read_cost()
            }
        }
        let piece = AHEAD_PIECE as u64;
        let mut buffer = vec![0; 4 * AHEAD_PIECE + 1];
        for (cost, kernel, advised) in [
            (ReadCost::Local, false, true),
            (ReadCost::Network, false, false),
            (ReadCost::Network, true, true),
        ] {
            let source = Advised(Hinted(Mutex::default(), cost), kernel);
            read_exact_ahead(&source, 3, &mut buffer).unwrap();
            let rolling = [(3, 4 * piece), (3 + 4 * piece, 1)];
            assert_eq!(*lock(&source.0.0), &rolling[..2 * advised as usize]);
        }
    }

    /// A source of requests joins ranges 200 KiB apart, up to the join limit.
    #[test]
    fn requests_joined_wider() {
        let source = Hinted(Mutex::default(), ReadCost::Request);
        let step = 200 << 10;
        let mut ranges: Vec<(u64, u64)> = (0..50).map(|at| (at * step, at * step + 8)).collect();
        will_need_ranges(&source, &mut ranges);
        let hints = lock(&source.0).clone();
        let limit = ReadCost::Request.join_limit();
        assert_eq!(ReadCost::Request.join_gap(), 256 << 10);
        assert_eq!(limit, 4 << 20);
        assert_eq!(hints.len(), 3, "{hints:?}");
        assert!(hints.iter().all(|(_, length)| *length <= limit));
        let local = Hinted::default();
        will_need_ranges(&local, &mut ranges);
        assert_eq!(lock(&local.0).len(), 50);
    }

    #[test]
    fn local_hints_coalesce_across_cinder_gaps() {
        assert_eq!(ReadCost::Local.join_gap(), 8 << 10);
        assert_eq!(ReadCost::Local.join_limit(), 1 << 20);
        let source = Hinted::default();
        // 100 KiB step is within HINT_GAP (128 KiB), so adjacent hints coalesce up to HINT_LIMIT (2 MiB).
        let step = 100 << 10;
        let mut ranges: Vec<(u64, u64)> = (0..40).map(|at| (at * step, at * step + 64)).collect();
        will_need_ranges(&source, &mut ranges);
        let hints = lock(&source.0).clone();
        assert_eq!(hints.len(), 2, "{hints:?}");
        assert!(hints.iter().all(|(_, length)| *length <= HINT_LIMIT));
        // Gaps above HINT_GAP stay separate.
        let wide = Hinted::default();
        let mut separate = [(0, 64), (HINT_GAP + 65, HINT_GAP + 128)];
        will_need_ranges(&wide, &mut separate);
        assert_eq!(lock(&wide.0).len(), 2);
    }

    #[test]
    fn vec_reads_offsets() {
        let data: Vec<u8> = (0..100).collect();
        let mut buffer = [0; 10];
        data.read_exact_at(90, &mut buffer).unwrap();
        assert_eq!(buffer, [90, 91, 92, 93, 94, 95, 96, 97, 98, 99]);
        assert_eq!(
            data.read_exact_at(91, &mut buffer).unwrap_err().kind(),
            io::ErrorKind::UnexpectedEof
        );
        assert!(data.read_exact_at(u64::MAX, &mut buffer).is_err());
        assert_eq!(data.size(), 100);

        // Default `read_ranges_at` plus `Box<T>` and `Arc<T>` forwarding.
        let mut a = [0u8; 5];
        let mut b = [0u8; 7];
        data.read_ranges_at(&mut [(10, &mut a), (90, &mut b)])
            .unwrap();
        assert_eq!(a, [10, 11, 12, 13, 14]);
        assert_eq!(b, [90, 91, 92, 93, 94, 95, 96]);

        let boxed: Box<dyn ReadAt> = Box::new(data.clone());
        let arc = std::sync::Arc::new(data);
        let (mut ba, mut bb) = ([0u8; 4], [0u8; 6]);
        boxed
            .read_ranges_at(&mut [(0, &mut ba), (94, &mut bb)])
            .unwrap();
        assert_eq!(ba, [0, 1, 2, 3]);
        assert_eq!(bb, [94, 95, 96, 97, 98, 99]);
        let (mut aa, mut ab) = ([0u8; 4], [0u8; 6]);
        arc.read_ranges_at(&mut [(0, &mut aa), (94, &mut ab)])
            .unwrap();
        assert_eq!(aa, ba);
        assert_eq!(ab, bb);
        assert!(!boxed.prefers_batched_reads(0, 10));
        assert!(!arc.prefers_batched_reads(0, 10));
        assert!(boxed.is_memory_backed());
        assert!(arc.is_memory_backed());
        assert!(arc.memory_backed_at(0, 10));
        let mut mapped = Vec::new();
        assert!(arc.with_mapped(10, 5, &mut |bytes| mapped = bytes.to_vec()));
        assert_eq!(mapped, [10, 11, 12, 13, 14]);
        assert!(!arc.with_mapped(96, 5, &mut |_| {}));
    }
}
