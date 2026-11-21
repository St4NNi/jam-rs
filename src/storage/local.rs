//! A local file read by offset.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::{ReadAt, ReadCost, StorageError, checked_end, readahead, slice_at};
#[cfg(target_os = "linux")]
use std::cell::RefCell;
use std::fs::File;
use std::io;
use std::path::Path;
use std::sync::OnceLock;
#[cfg(target_os = "linux")]
use std::sync::atomic::{AtomicBool, Ordering};

/// Smallest tmpfs mapping size that asks Linux for transparent huge pages.
#[cfg(target_os = "linux")]
const HUGE_PAGE_MIN: usize = 2 << 20;

/// Maximum concurrent `io_uring` read SQEs submitted in one `submit_and_wait` call.
#[cfg(target_os = "linux")]
const URING_BATCH: usize = 64;

/// Process-wide latch set if `io_uring` setup or submission fails (e.g. seccomp `ENOSYS`/`EPERM`,
/// `ENOMEM`, or unsupported read opcode), causing all future calls to fall back directly to
/// `read_exact_at`.
#[cfg(target_os = "linux")]
static URING_DISABLED: AtomicBool = AtomicBool::new(false);

#[cfg(target_os = "linux")]
thread_local! {
    /// Per-thread reusable `io_uring` instance, dropped cleanly on thread exit.
    static THREAD_RING: RefCell<Option<io_uring::IoUring>> = const { RefCell::new(None) };
}

#[cfg(target_os = "linux")]
#[inline]
fn uring_disabled() -> bool {
    URING_DISABLED.load(Ordering::Relaxed)
}

#[cfg(target_os = "linux")]
#[inline]
fn disable_uring() {
    URING_DISABLED.store(true, Ordering::Relaxed);
}

/// A local file with the size it had when it was opened. Reads are positional, so threads never
/// share a file position. The file is advised for random access, so reads are exact and
/// read-ahead hints do not wait for the data (measured on CephFS). A lazy persistent read-only
/// mapping backs `with_mapped` on non-CephFS files so concurrent lookups slice directly into RAM
/// or page cache without per-span `mmap`/`munmap` TLB shootdowns.
pub struct LocalFile {
    file: File,
    size: u64,
    /// Whether the file lies on CephFS, where each read costs much system time.
    on_ceph: bool,
    /// Whether the file lies on tmpfs, where its bytes already reside in RAM.
    on_tmpfs: bool,
    /// Lazy persistent whole-file read-only mapping for `with_mapped`.
    map: OnceLock<Option<memmap2::Mmap>>,
}

/// The `f_type` of CephFS in `statfs`.
#[cfg(target_os = "linux")]
const CEPH_SUPER_MAGIC: i64 = 0x00c3_6400;

/// Whether a Linux `statfs::f_type` value names tmpfs.
#[cfg(target_os = "linux")]
#[allow(clippy::unnecessary_cast)]
pub(crate) fn is_tmpfs_magic(f_type: i64) -> bool {
    f_type == libc::TMPFS_MAGIC as i64
}

/// The Linux filesystem magic of an open file descriptor, if `fstatfs` succeeds.
#[cfg(target_os = "linux")]
fn fs_type(file: &File) -> Option<i64> {
    use std::os::fd::AsRawFd;
    // SAFETY: the descriptor is open, and `stats` is written by the call before use.
    let mut stats: libc::statfs = unsafe { std::mem::zeroed() };
    (unsafe { libc::fstatfs(file.as_raw_fd(), &mut stats) } == 0).then_some(stats.f_type as i64)
}

/// Whether `file` resides on tmpfs (Linux only).
pub(crate) fn is_tmpfs_file(file: &File) -> bool {
    #[cfg(target_os = "linux")]
    {
        fs_type(file).is_some_and(is_tmpfs_magic)
    }
    #[cfg(not(target_os = "linux"))]
    {
        let _ = file;
        false
    }
}

impl LocalFile {
    /// Opens the file at `path` for reading.
    pub fn open(path: impl AsRef<Path>) -> Result<Self, StorageError> {
        let path = path.as_ref();
        let failed = |source| StorageError::File {
            path: path.to_path_buf(),
            source,
        };
        let file = File::open(path).map_err(failed)?;
        let size = file.metadata().map_err(failed)?.len();
        #[cfg(target_os = "linux")]
        let (on_ceph, on_tmpfs) = {
            use std::os::fd::AsRawFd;
            // SAFETY: the descriptor is open, and the call only sets advice.
            unsafe { libc::posix_fadvise(file.as_raw_fd(), 0, 0, libc::POSIX_FADV_RANDOM) };
            let magic = fs_type(&file);
            (
                magic == Some(CEPH_SUPER_MAGIC),
                magic.is_some_and(is_tmpfs_magic),
            )
        };
        #[cfg(not(target_os = "linux"))]
        let (on_ceph, on_tmpfs) = (false, false);
        Ok(Self {
            file,
            size,
            on_ceph,
            on_tmpfs,
            map: OnceLock::new(),
        })
    }

    /// Whether the file lies on tmpfs, where its pages already live in RAM.
    pub fn is_tmpfs(&self) -> bool {
        self.on_tmpfs
    }

    /// Lazily maps the entire immutable file once for zero-syscall `with_mapped` reads.
    fn mapped(&self) -> Option<&memmap2::Mmap> {
        if self.on_ceph || self.size == 0 {
            return None;
        }
        self.map
            .get_or_init(|| {
                let len = usize::try_from(self.size).ok()?;
                let mut options = memmap2::MmapOptions::new();
                options.len(len);
                // SAFETY: index, sequence, and pin files opened via `LocalFile` are written once
                // under a staging path, synced, and renamed into place without in-place mutation.
                let map = unsafe { options.map(&self.file) }.ok()?;
                // Advice only: without it page faults read around as well.
                let _ = map.advise(memmap2::Advice::Random);
                #[cfg(target_os = "linux")]
                if self.on_tmpfs && map.len() >= HUGE_PAGE_MIN {
                    let _ = map.advise(memmap2::Advice::HugePage);
                }
                Some(map)
            })
            .as_ref()
    }

    fn read_ranges_fallback(&self, ranges: &mut [(u64, &mut [u8])]) -> io::Result<()> {
        for (offset, buffer) in ranges {
            if !buffer.is_empty() {
                self.read_exact_at(*offset, buffer)?;
            }
        }
        Ok(())
    }

    /// Completes one `io_uring` CQE result for `(offset, buf)`, retrying short reads and
    /// transient `EINTR`/`EAGAIN` synchronously via `read_exact_at`. Returns `Ok(true)` when the
    /// kernel indicates `IORING_OP_READ` is unsupported so the caller can disable `io_uring`.
    #[cfg(target_os = "linux")]
    fn finish_uring_cqe(&self, offset: u64, buf: &mut [u8], cqe_res: i32) -> io::Result<bool> {
        if cqe_res >= 0 {
            let read = cqe_res as usize;
            if read == buf.len() {
                return Ok(false);
            }
            if read < buf.len() {
                self.read_exact_at(offset + read as u64, &mut buf[read..])?;
                return Ok(false);
            }
            return Err(io::Error::other(
                "io_uring read returned more bytes than requested",
            ));
        }
        let errno = -cqe_res;
        match errno {
            libc::EINTR | libc::EAGAIN => {
                self.read_exact_at(offset, buf)?;
                Ok(false)
            }
            libc::ENOSYS | libc::EOPNOTSUPP | libc::EINVAL => {
                self.read_exact_at(offset, buf)?;
                Ok(true)
            }
            _ => Err(io::Error::from_raw_os_error(errno)),
        }
    }

    /// Submits `ranges` in batches of up to `URING_BATCH` concurrent `io_uring` `Read` SQEs using
    /// a thread-local ring. Falls back cleanly to `read_exact_at` if `io_uring` is unavailable.
    #[cfg(target_os = "linux")]
    fn read_ranges_uring(&self, ranges: &mut [(u64, &mut [u8])]) -> io::Result<()> {
        use std::os::fd::AsRawFd;

        let fd = self.file.as_raw_fd();
        let outcome: io::Result<Option<usize>> = THREAD_RING
            .try_with(|cell| {
                let Ok(mut slot) = cell.try_borrow_mut() else {
                    return Ok(Some(0));
                };
                if slot.is_none() {
                    match io_uring::IoUring::new(URING_BATCH as u32) {
                        Ok(ring) => *slot = Some(ring),
                        Err(_) => {
                            disable_uring();
                            return Ok(Some(0));
                        }
                    }
                }
                let mut done = 0usize;
                for chunk in ranges.chunks_mut(URING_BATCH) {
                    let chunk_len = chunk.len();
                    let mut pending = [0usize; URING_BATCH];
                    let mut submitted = 0usize;
                    let mut huge_count = 0usize;
                    for (idx, (_, buf)) in chunk.iter().enumerate() {
                        if buf.is_empty() {
                            continue;
                        }
                        if buf.len() > i32::MAX as usize {
                            huge_count += 1;
                            continue;
                        }
                        pending[submitted] = idx;
                        submitted += 1;
                    }
                    if submitted <= 1 {
                        for (offset, buf) in chunk.iter_mut() {
                            if !buf.is_empty() {
                                self.read_exact_at(*offset, buf)?;
                            }
                        }
                        done += chunk_len;
                        continue;
                    }
                    let mut results = [None::<i32>; URING_BATCH];
                    let submitted_ok = {
                        let Some(ring) = slot.as_mut() else {
                            return Ok(Some(done));
                        };
                        let mut push_ok = true;
                        {
                            let mut sq = ring.submission();
                            for (pos, &idx) in pending[..submitted].iter().enumerate() {
                                let (offset, ref mut buf) = chunk[idx];
                                let entry = io_uring::opcode::Read::new(
                                    io_uring::types::Fd(fd),
                                    buf.as_mut_ptr(),
                                    buf.len() as u32,
                                )
                                .offset(offset)
                                .build()
                                .user_data(pos as u64);
                                // SAFETY: every buffer in `chunk` stays live and unmoved until all
                                // `submitted` CQEs are reaped below (or the ring is dropped on
                                // fatal error, cancelling in-flight operations synchronously).
                                if unsafe { sq.push(&entry) }.is_err() {
                                    push_ok = false;
                                    break;
                                }
                            }
                        }
                        if !push_ok {
                            false
                        } else {
                            let mut completed = 0usize;
                            let mut wait_ok = true;
                            while completed < submitted {
                                let remaining = submitted - completed;
                                match ring.submit_and_wait(remaining) {
                                    Ok(_) => {}
                                    Err(err)
                                        if err.kind() == io::ErrorKind::Interrupted
                                            || err.raw_os_error() == Some(libc::EAGAIN) => {}
                                    Err(_) => {
                                        wait_ok = false;
                                        break;
                                    }
                                }
                                for cqe in ring.completion() {
                                    let pos = cqe.user_data() as usize;
                                    if pos < submitted && results[pos].is_none() {
                                        results[pos] = Some(cqe.result());
                                        completed += 1;
                                    }
                                }
                            }
                            wait_ok
                        }
                    };
                    if !submitted_ok {
                        // Drop the ring first so the kernel synchronously cancels any in-flight
                        // operations referencing `chunk` buffers before returning.
                        *slot = None;
                        disable_uring();
                        return Ok(Some(done));
                    }
                    let mut unsupported = false;
                    for (pos, &idx) in pending[..submitted].iter().enumerate() {
                        let (offset, ref mut buf) = chunk[idx];
                        let res = results[pos].unwrap_or(-libc::EIO);
                        if self.finish_uring_cqe(offset, buf, res)? {
                            unsupported = true;
                        }
                    }
                    if huge_count > 0 {
                        for (offset, buf) in chunk.iter_mut() {
                            if buf.len() > i32::MAX as usize {
                                self.read_exact_at(*offset, buf)?;
                            }
                        }
                    }
                    done += chunk_len;
                    if unsupported {
                        *slot = None;
                        disable_uring();
                        return Ok(Some(done));
                    }
                }
                Ok(None)
            })
            .unwrap_or(Ok(Some(0)));

        if let Some(fallback_from) = outcome? {
            self.read_ranges_fallback(&mut ranges[fallback_from..])?;
        }
        Ok(())
    }
}

impl ReadAt for LocalFile {
    fn read_exact_at(&self, offset: u64, buffer: &mut [u8]) -> io::Result<()> {
        checked_end(offset, buffer.len(), self.size)?;
        std::os::unix::fs::FileExt::read_exact_at(&self.file, buffer, offset)
    }

    fn read_ranges_at(&self, ranges: &mut [(u64, &mut [u8])]) -> io::Result<()> {
        for (offset, buffer) in ranges.iter() {
            checked_end(*offset, buffer.len(), self.size)?;
        }
        if ranges.is_empty() {
            return Ok(());
        }
        if ranges.len() == 1 {
            let (offset, buffer) = &mut ranges[0];
            return if buffer.is_empty() {
                Ok(())
            } else {
                self.read_exact_at(*offset, buffer)
            };
        }
        #[cfg(target_os = "linux")]
        if !uring_disabled() {
            return self.read_ranges_uring(ranges);
        }
        self.read_ranges_fallback(ranges)
    }

    fn size(&self) -> u64 {
        self.size
    }

    fn will_need(&self, offset: u64, length: u64) {
        if !self.on_tmpfs {
            readahead::will_need(&self.file, offset, length);
        }
    }

    fn read_cost(&self) -> ReadCost {
        if self.on_ceph {
            ReadCost::Network
        } else {
            ReadCost::Local
        }
    }

    /// Slices directly into a lazy persistent read-only mapping of the file in O(1) with zero
    /// syscalls and zero per-span TLB shootdowns. A file on CephFS is not mapped, as each page
    /// fault would cost a remote read.
    fn with_mapped(&self, offset: u64, length: u64, visit: &mut dyn FnMut(&[u8])) -> bool {
        if self.on_ceph || length == 0 {
            return false;
        }
        let Some(map) = self.mapped() else {
            return false;
        };
        let Some(slice) = slice_at(map, offset, length) else {
            return false;
        };
        visit(slice);
        true
    }

    fn prefers_batched_reads(&self, offset: u64, length: u64) -> bool {
        #[cfg(target_os = "linux")]
        {
            !self.on_ceph
                && !self.on_tmpfs
                && self.size > 0
                && !uring_disabled()
                && usize::try_from(length)
                    .is_ok_and(|bytes| checked_end(offset, bytes, self.size).is_ok())
        }
        #[cfg(not(target_os = "linux"))]
        {
            let _ = (offset, length);
            false
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reads_stop_end() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("data");
        let data: Vec<u8> = (0..=255).cycle().take(10_000).collect();
        std::fs::write(&path, &data).unwrap();
        let file = LocalFile::open(&path).unwrap();
        assert_eq!(file.size(), 10_000);
        let mut buffer = vec![0; 300];
        file.read_exact_at(9_700, &mut buffer).unwrap();
        assert_eq!(buffer, data[9_700..]);
        assert!(file.read_exact_at(9_701, &mut buffer).is_err());
        file.will_need(0, 4096);
        let mut seen = Vec::new();
        assert!(file.with_mapped(9_700, 300, &mut |bytes| seen = bytes.to_vec()));
        assert_eq!(seen, data[9_700..]);
        assert!(!file.with_mapped(9_701, 300, &mut |_| {}));
        // A temporary directory is not on CephFS.
        assert_eq!(file.read_cost(), ReadCost::Local);
        assert!(LocalFile::open(directory.path().join("missing")).is_err());
    }

    #[test]
    fn tmpfs_detection_matches_magic() {
        #[cfg(target_os = "linux")]
        {
            #[allow(clippy::unnecessary_cast)]
            let tmpfs_magic = libc::TMPFS_MAGIC as i64;
            assert!(is_tmpfs_magic(tmpfs_magic));
            assert!(!is_tmpfs_magic(CEPH_SUPER_MAGIC));
            assert!(!is_tmpfs_magic(0));
            if let Ok(shm) = File::open("/dev/shm")
                && let Some(magic) = fs_type(&shm)
            {
                assert_eq!(is_tmpfs_file(&shm), is_tmpfs_magic(magic));
            }
        }
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("probe");
        std::fs::write(&path, b"hello").unwrap();
        let local = LocalFile::open(&path).unwrap();
        assert_eq!(local.is_tmpfs(), is_tmpfs_file(&local.file));
    }

    #[test]
    fn threads_share_file() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("data");
        let data: Vec<u8> = (0..=250).cycle().take(100_000).collect();
        std::fs::write(&path, &data).unwrap();
        let file = LocalFile::open(&path).unwrap();
        std::thread::scope(|scope| {
            for thread in 0..8usize {
                let (file, data) = (&file, &data);
                scope.spawn(move || {
                    for step in 0..200usize {
                        let start = (thread * 7919 + step * 331) % 99_000;
                        let mut out = vec![0; 500];
                        file.read_exact_at(start as u64, &mut out).unwrap();
                        assert_eq!(out, data[start..start + 500]);
                    }
                });
            }
        });
    }

    #[test]
    fn concurrent_with_mapped_matches_read_exact_at() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("mapped_data");
        let data: Vec<u8> = (0..=251).cycle().take(256_000).collect();
        std::fs::write(&path, &data).unwrap();
        let file = LocalFile::open(&path).unwrap();
        // Empty file returns false for `with_mapped` without failing.
        let empty_path = directory.path().join("empty");
        std::fs::write(&empty_path, []).unwrap();
        let empty = LocalFile::open(&empty_path).unwrap();
        assert!(!empty.with_mapped(0, 0, &mut |_| {}));
        assert!(!empty.with_mapped(0, 1, &mut |_| {}));

        std::thread::scope(|scope| {
            for thread in 0..8usize {
                let (file, data) = (&file, &data);
                scope.spawn(move || {
                    let mut exact = vec![0u8; 1_024];
                    for step in 0..300usize {
                        let len = 1 + ((thread * 131 + step * 53) % 1_024);
                        let start = (thread * 17_389 + step * 4_099) % (data.len() - len);
                        file.read_exact_at(start as u64, &mut exact[..len]).unwrap();
                        let mut mapped_bytes = Vec::new();
                        let lent = file.with_mapped(start as u64, len as u64, &mut |slice| {
                            mapped_bytes.extend_from_slice(slice);
                        });
                        assert!(lent);
                        assert_eq!(mapped_bytes, exact[..len]);
                        assert_eq!(mapped_bytes, data[start..start + len]);
                    }
                });
            }
        });
        // Persistent mapping should have been initialized once and reused by all threads.
        assert!(file.map.get().and_then(Option::as_ref).is_some());
    }

    #[test]
    fn read_ranges_at_batches_and_falls_back_cleanly() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("batched");
        let data: Vec<u8> = (0..=249).cycle().take(300_000).collect();
        std::fs::write(&path, &data).unwrap();
        let file = LocalFile::open(&path).unwrap();

        // Empty and single-range batches.
        file.read_ranges_at(&mut []).unwrap();
        let mut single = vec![0u8; 77];
        file.read_ranges_at(&mut [(123, &mut single)]).unwrap();
        assert_eq!(single, data[123..200]);

        // Multi-batch read (> URING_BATCH = 64), including zero-length, overlapping, and
        // unaligned spans across 200 ranges.
        let specs: Vec<(usize, usize)> = (0..200usize)
            .map(|i| {
                if i % 29 == 0 {
                    ((i * 1_009) % data.len(), 0)
                } else {
                    let len = 1 + (i * 97) % 1_500;
                    let start = (i * 7_919) % (data.len() - len);
                    (start, len)
                }
            })
            .collect();
        let mut bufs: Vec<Vec<u8>> = specs.iter().map(|&(_, len)| vec![0u8; len]).collect();
        {
            let mut ranges: Vec<(u64, &mut [u8])> = specs
                .iter()
                .zip(bufs.iter_mut())
                .map(|(&(start, _), buf)| (start as u64, buf.as_mut_slice()))
                .collect();
            file.read_ranges_at(&mut ranges).unwrap();
        }
        for (&(start, len), buf) in specs.iter().zip(&bufs) {
            assert_eq!(buf.as_slice(), &data[start..start + len]);
        }

        // Fallback path matches bit-for-bit.
        let mut fallback_bufs: Vec<Vec<u8>> =
            specs.iter().map(|&(_, len)| vec![0u8; len]).collect();
        {
            let mut ranges: Vec<(u64, &mut [u8])> = specs
                .iter()
                .zip(fallback_bufs.iter_mut())
                .map(|(&(start, _), buf)| (start as u64, buf.as_mut_slice()))
                .collect();
            file.read_ranges_fallback(&mut ranges).unwrap();
        }
        assert_eq!(fallback_bufs, bufs);

        // Out-of-bounds range is rejected cleanly.
        let mut ok_buf = vec![0u8; 16];
        let mut oob_buf = vec![0u8; 16];
        let err = file
            .read_ranges_at(&mut [(0, &mut ok_buf), (data.len() as u64 - 8, &mut oob_buf)])
            .unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);

        // Concurrent threads sharing `LocalFile::read_ranges_at` and `with_mapped`.
        std::thread::scope(|scope| {
            for thread in 0..6usize {
                let (file, data) = (&file, &data);
                scope.spawn(move || {
                    for round in 0..10usize {
                        let mut outs: Vec<(usize, Vec<u8>)> = (0..80usize)
                            .map(|i| {
                                let len = 17 + ((thread * 31 + round * 13 + i * 7) % 600);
                                let start = (thread * 31_337 + round * 4_001 + i * 1_237)
                                    % (data.len() - len);
                                (start, vec![0u8; len])
                            })
                            .collect();
                        {
                            let mut ranges: Vec<(u64, &mut [u8])> = outs
                                .iter_mut()
                                .map(|(start, buf)| (*start as u64, buf.as_mut_slice()))
                                .collect();
                            file.read_ranges_at(&mut ranges).unwrap();
                        }
                        for (start, buf) in &outs {
                            assert_eq!(buf.as_slice(), &data[*start..*start + buf.len()]);
                        }
                    }
                });
            }
        });
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn uring_cqe_short_reads_and_errors_handled() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("cqe");
        let data: Vec<u8> = (0..=255).cycle().take(4_096).collect();
        std::fs::write(&path, &data).unwrap();
        let file = LocalFile::open(&path).unwrap();

        // Exact read.
        let mut buf = data[100..200].to_vec();
        assert!(!file.finish_uring_cqe(100, &mut buf, 100).unwrap());
        assert_eq!(buf, data[100..200]);

        // Short read (prefix already filled by kernel, tail retried via read_exact_at).
        let mut buf = vec![0u8; 100];
        buf[..37].copy_from_slice(&data[500..537]);
        assert!(!file.finish_uring_cqe(500, &mut buf, 37).unwrap());
        assert_eq!(buf, data[500..600]);

        // Zero-byte short read retries full slice.
        let mut buf = vec![0u8; 64];
        assert!(!file.finish_uring_cqe(800, &mut buf, 0).unwrap());
        assert_eq!(buf, data[800..864]);

        // EINTR and EAGAIN retry full slice without disabling io_uring.
        for errno in [libc::EINTR, libc::EAGAIN] {
            let mut buf = vec![0u8; 80];
            assert!(!file.finish_uring_cqe(1_000, &mut buf, -errno).unwrap());
            assert_eq!(buf, data[1_000..1_080]);
        }

        // ENOSYS / EOPNOTSUPP / EINVAL retry full slice and request disabling io_uring.
        for errno in [libc::ENOSYS, libc::EOPNOTSUPP, libc::EINVAL] {
            let mut buf = vec![0u8; 80];
            assert!(file.finish_uring_cqe(1_200, &mut buf, -errno).unwrap());
            assert_eq!(buf, data[1_200..1_280]);
        }

        // Real OS error propagates cleanly.
        let mut buf = vec![0u8; 16];
        let err = file.finish_uring_cqe(0, &mut buf, -libc::EIO).unwrap_err();
        assert_eq!(err.raw_os_error(), Some(libc::EIO));

        // Over-read error propagates cleanly.
        let err = file.finish_uring_cqe(0, &mut buf, 32).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::Other);
    }
}
