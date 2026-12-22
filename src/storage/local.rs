//! A local file read by offset.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::{ReadAt, ReadCost, StorageError, checked_end, readahead, slice_at};
#[cfg(target_os = "linux")]
use std::cell::RefCell;
use std::fs::File;
use std::io;
use std::path::Path;
#[cfg(target_os = "linux")]
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex, OnceLock, mpsc};

/// Smallest tmpfs mapping size that asks Linux for transparent huge pages.
#[cfg(target_os = "linux")]
const HUGE_PAGE_MIN: usize = 2 << 20;

/// Maximum concurrent `io_uring` read SQEs submitted in one `submit_and_wait` call.
#[cfg(target_os = "linux")]
const URING_BATCH: usize = 64;

/// Maximum consecutive `EAGAIN` (or zero-progress) retries when zero SQEs are in flight
/// (`completed == consumed`) before abandoning the ring for the current batch and falling back
/// to `read_exact_at` without permanently disabling `io_uring`.
#[cfg(target_os = "linux")]
const MAX_IDLE_EAGAIN_RETRIES: usize = 2;

/// Outcome of driving one pushed `io_uring` batch to completion or a sound fallback boundary.
#[cfg(target_os = "linux")]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum BatchOutcome {
    /// Every pushed SQE completed and its CQE result was recorded.
    Complete,
    /// Zero SQEs remain in flight (`completed == consumed`), so dropping the ring and falling
    /// back to `read_exact_at` is sound. `disable` is true for permanent/non-EAGAIN failures
    /// and false for bounded transient `EAGAIN` pressure.
    Fallback { disable: bool },
}

/// Narrow abstraction over `io_uring::IoUring` operations so the submit/reap/cancel/drain state
/// machine can be tested deterministically against synthetic kernel error and `EAGAIN` sequences.
#[cfg(target_os = "linux")]
trait UringOps {
    fn submit_and_wait(&mut self, want: usize) -> io::Result<usize>;
    fn wait_events(&mut self, min_complete: u32) -> io::Result<usize>;
    fn sq_pending(&mut self) -> usize;
    fn drain_cqes(&mut self, visit: &mut dyn FnMut(u64, i32));
    fn sync_cancel_any(&mut self);
}

#[cfg(target_os = "linux")]
impl UringOps for io_uring::IoUring {
    fn submit_and_wait(&mut self, want: usize) -> io::Result<usize> {
        io_uring::IoUring::submit_and_wait(self, want)
    }

    fn wait_events(&mut self, min_complete: u32) -> io::Result<usize> {
        // SAFETY: `to_submit == 0` submits no new SQEs and `arg == None` passes a null sigset.
        unsafe {
            self.submitter().enter::<libc::sigset_t>(
                0,
                min_complete,
                io_uring::EnterFlags::GETEVENTS.bits(),
                None,
            )
        }
    }

    fn sq_pending(&mut self) -> usize {
        let mut sq = self.submission();
        sq.sync();
        sq.len()
    }

    fn drain_cqes(&mut self, visit: &mut dyn FnMut(u64, i32)) {
        for cqe in self.completion() {
            visit(cqe.user_data(), cqe.result());
        }
    }

    fn sync_cancel_any(&mut self) {
        let _ = self
            .submitter()
            .register_sync_cancel(None, io_uring::types::CancelBuilder::any());
    }
}

/// Aborts the process if dropped while kernel `io_uring` requests may still be in flight
/// referencing caller buffers, preventing kernel-to-userspace use-after-free on unwind.
#[cfg(target_os = "linux")]
struct InFlightGuard {
    active: bool,
}

#[cfg(target_os = "linux")]
impl InFlightGuard {
    fn new() -> Self {
        Self { active: false }
    }

    fn set_active(&mut self, active: bool) {
        self.active = active;
    }
}

#[cfg(target_os = "linux")]
impl Drop for InFlightGuard {
    fn drop(&mut self) {
        if self.active {
            std::process::abort();
        }
    }
}

/// Drives `submitted` pushed SQEs through `ops` until either all `submitted` CQEs are reaped or
/// zero SQEs remain in flight (`completed == consumed`), calling `on_unreapable` if in-flight
/// kernel operations cannot be reaped after a fatal error.
#[cfg(target_os = "linux")]
fn drive_uring_batch(
    ops: &mut impl UringOps,
    submitted: usize,
    results: &mut [Option<i32>; URING_BATCH],
    on_unreapable: impl FnOnce(),
) -> BatchOutcome {
    let mut completed = 0usize;
    let mut idle_eagain_retries = 0usize;
    let mut need_drain_before_submit = false;
    let mut guard = InFlightGuard::new();
    guard.set_active(true);

    let drain = |ops: &mut _, completed: &mut usize, results: &mut [Option<i32>; URING_BATCH]| {
        UringOps::drain_cqes(ops, &mut |user_data, res| {
            let pos = user_data as usize;
            if pos < submitted && results[pos].is_none() {
                results[pos] = Some(res);
                *completed += 1;
            }
        });
    };

    while completed < submitted {
        let prev_sq_pending = ops.sq_pending();
        let prev_completed = completed;
        let prev_consumed = submitted.saturating_sub(prev_sq_pending);
        let prev_in_flight = prev_consumed.saturating_sub(prev_completed);

        let wait_only = prev_sq_pending == 0 || (need_drain_before_submit && prev_in_flight > 0);
        let res = if wait_only {
            let min_complete = if prev_sq_pending == 0 {
                (submitted - completed) as u32
            } else {
                1
            };
            ops.wait_events(min_complete)
        } else {
            ops.submit_and_wait(submitted - completed)
        };

        // Always drain any completions posted before or alongside an error.
        drain(ops, &mut completed, results);
        if completed >= submitted {
            guard.set_active(false);
            return BatchOutcome::Complete;
        }

        let sq_pending = ops.sq_pending();
        let consumed = submitted.saturating_sub(sq_pending);
        let in_flight = consumed.saturating_sub(completed);

        match res {
            Ok(_) => {
                if completed > prev_completed || sq_pending < prev_sq_pending {
                    idle_eagain_retries = 0;
                    if completed > prev_completed || in_flight == 0 {
                        need_drain_before_submit = false;
                    }
                } else if in_flight > 0 {
                    need_drain_before_submit = true;
                } else {
                    idle_eagain_retries += 1;
                    if idle_eagain_retries > MAX_IDLE_EAGAIN_RETRIES {
                        guard.set_active(false);
                        return BatchOutcome::Fallback { disable: false };
                    }
                }
            }
            Err(err) if err.kind() == io::ErrorKind::Interrupted => {
                if completed > prev_completed || in_flight == 0 {
                    need_drain_before_submit = false;
                }
            }
            Err(err) if err.raw_os_error() == Some(libc::EAGAIN) => {
                if in_flight > 0 {
                    // Requests are active in the kernel: sleep on GETEVENTS without attempting
                    // further submissions until at least one in-flight CQE completes.
                    idle_eagain_retries = 0;
                    need_drain_before_submit = true;
                    if wait_only && completed == prev_completed {
                        std::thread::yield_now();
                    }
                } else {
                    // Zero SQEs are in flight: bound EAGAIN retries so resource limits such as
                    // `pids.max` / `RLIMIT_NPROC` fall back cleanly instead of busy-spinning.
                    need_drain_before_submit = false;
                    idle_eagain_retries += 1;
                    if idle_eagain_retries > MAX_IDLE_EAGAIN_RETRIES {
                        guard.set_active(false);
                        return BatchOutcome::Fallback { disable: false };
                    }
                }
            }
            Err(_) => {
                if in_flight == 0 {
                    // Zero SQEs are in flight in the kernel; dropping the ring is sound.
                    guard.set_active(false);
                    return BatchOutcome::Fallback { disable: true };
                }
                // Requests are still active in the kernel referencing caller buffers: keep the
                // ring alive, attempt synchronous cancel, and reap every in-flight CQE before
                // returning. Dropping the ring fd while `completed < consumed` would allow
                // async `io_ring_exit_work` to DMA into freed/reused buffers.
                ops.sync_cancel_any();
                drain(ops, &mut completed, results);
                while completed < consumed {
                    let prev = completed;
                    let wait_res = ops.wait_events(1);
                    drain(ops, &mut completed, results);
                    if completed >= consumed {
                        break;
                    }
                    match wait_res {
                        Ok(_) => {}
                        Err(err) if err.kind() == io::ErrorKind::Interrupted => {}
                        Err(err) if err.raw_os_error() == Some(libc::EAGAIN) => {
                            if completed == prev {
                                std::thread::yield_now();
                            }
                        }
                        Err(_) => {
                            // Cannot prove the kernel stopped writing to caller buffers.
                            guard.set_active(false);
                            on_unreapable();
                            std::process::abort();
                        }
                    }
                }
                guard.set_active(false);
                return BatchOutcome::Fallback { disable: true };
            }
        }
    }

    guard.set_active(false);
    BatchOutcome::Complete
}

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

/// Positional reads share an immutable file. Cold CephFS pages are never mapped.
pub struct LocalFile {
    file: Arc<File>,
    size: u64,
    /// Whether the file lies on CephFS, where each read costs much system time.
    on_ceph: bool,
    /// Whether the file lies on tmpfs, where its bytes already reside in RAM.
    on_tmpfs: bool,
    /// Whether the file lies on ZFS. Its cache is not the page cache: a mapping copies each page
    /// from it at a fault, and advice on a range with mapped pages waits for the read.
    on_zfs: bool,
    /// CLI search on CephFS: advice reaches the kernel and multi-range reads run via `CephPool`.
    direct: bool,
    /// Lazy persistent whole-file read-only mapping for `with_mapped`.
    map: OnceLock<Option<memmap2::Mmap>>,
}

/// The `f_type` of CephFS in `statfs`.
#[cfg(target_os = "linux")]
const CEPH_SUPER_MAGIC: i64 = 0x00c3_6400;

/// The `f_type` of ZFS in `statfs`.
#[cfg(target_os = "linux")]
const ZFS_SUPER_MAGIC: i64 = 0x2fc1_2fc1;

/// The `f_type` of ramfs in `statfs` (`linux/magic.h`).
#[cfg(target_os = "linux")]
const RAMFS_MAGIC: i64 = 0x8584_58f6;

/// Whether a Linux `statfs::f_type` value names an in-RAM filesystem (tmpfs or ramfs).
#[cfg(target_os = "linux")]
#[allow(clippy::unnecessary_cast)]
pub(crate) fn is_tmpfs_magic(f_type: i64) -> bool {
    f_type == libc::TMPFS_MAGIC as i64 || f_type == RAMFS_MAGIC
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

pub(crate) fn warm_map_cap() -> u64 {
    (crate::cli::memory::available().unwrap_or_default() / 4).min(4 << 30)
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
        let (on_ceph, on_tmpfs, on_zfs) = {
            use std::os::fd::AsRawFd;
            // SAFETY: the descriptor is open, and the call only sets advice.
            unsafe { libc::posix_fadvise(file.as_raw_fd(), 0, 0, libc::POSIX_FADV_RANDOM) };
            let magic = fs_type(&file);
            (
                magic == Some(CEPH_SUPER_MAGIC),
                magic.is_some_and(is_tmpfs_magic),
                magic == Some(ZFS_SUPER_MAGIC),
            )
        };
        #[cfg(not(target_os = "linux"))]
        let (on_ceph, on_tmpfs, on_zfs) = (false, false, false);
        Ok(Self {
            file: Arc::new(file),
            size,
            on_ceph,
            on_tmpfs,
            on_zfs,
            direct: false,
            map: OnceLock::new(),
        })
    }

    /// The file as CLI search reads it: on CephFS, with read-ahead advice and direct range reads.
    pub(crate) fn for_search(mut self) -> Self {
        self.direct = self.on_ceph;
        self
    }

    /// Whether the file lies on tmpfs, where its pages already live in RAM.
    pub fn is_tmpfs(&self) -> bool {
        self.on_tmpfs
    }

    /// Whether the file lies on CephFS, where `mmap` faults are avoided and `pread` is costly.
    pub fn is_ceph(&self) -> bool {
        self.on_ceph
    }

    #[cfg(test)]
    pub(crate) fn simulate_ceph(&mut self) {
        self.on_ceph = true;
        self.on_tmpfs = false;
    }

    #[cfg(test)]
    pub(crate) fn allow_map(&mut self) {
        self.on_zfs = false;
    }

    /// Lazily maps the entire immutable file once for zero-syscall `with_mapped` reads.
    fn mapped(&self) -> Option<&memmap2::Mmap> {
        if self.on_ceph || self.on_zfs || self.size == 0 {
            return None;
        }
        self.map
            .get_or_init(|| {
                let len = usize::try_from(self.size).ok()?;
                let mut options = memmap2::MmapOptions::new();
                options.len(len);
                // SAFETY: index, sequence, and pin files opened via `LocalFile` are written once
                // under a staging path, synced, and renamed into place without in-place mutation.
                let map = unsafe { options.map(&*self.file) }.ok()?;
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
        if cqe_res == i32::MIN {
            return Err(io::Error::other(
                "io_uring read returned invalid error code",
            ));
        }
        let errno = cqe_res.wrapping_neg();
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
                    let batch_outcome = {
                        let Some(ring) = slot.as_mut() else {
                            return Ok(Some(done));
                        };
                        let mut push_ok = true;
                        {
                            let mut sq = ring.submission();
                            sq.sync();
                            if !sq.is_empty() {
                                push_ok = false;
                            } else {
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
                                    // SAFETY: `drive_uring_batch` holds `InFlightGuard` and never
                                    // returns while any consumed SQE remains unreaped, so every
                                    // buffer in `chunk` stays live and unmoved until all kernel
                                    // accesses complete.
                                    if unsafe { sq.push(&entry) }.is_err() {
                                        push_ok = false;
                                        break;
                                    }
                                }
                            }
                        }
                        if !push_ok {
                            // Zero SQEs were submitted to the kernel in this batch.
                            BatchOutcome::Fallback { disable: true }
                        } else {
                            drive_uring_batch(ring, submitted, &mut results, || {
                                std::process::abort()
                            })
                        }
                    };
                    if let BatchOutcome::Fallback { disable } = batch_outcome {
                        // `drive_uring_batch` guarantees zero SQEs remain in flight here, so
                        // dropping the ring (discarding any unconsumed SQ entries) is sound.
                        *slot = None;
                        if disable {
                            disable_uring();
                        }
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
        std::os::unix::fs::FileExt::read_exact_at(&*self.file, buffer, offset)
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
        if self.on_ceph {
            if let Some(pool) = CephPool::shared() {
                let file = self.file.clone();
                return pool.read(ranges, move |offset, bytes| {
                    std::os::unix::fs::FileExt::read_exact_at(&*file, bytes, offset)
                });
            }
            return self.read_ranges_fallback(ranges);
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
        let inside = offset
            .checked_add(length)
            .is_some_and(|end| end <= self.size);
        let ceph = self.direct && length > 0 && inside;
        if !self.on_tmpfs && (!self.on_ceph || ceph) {
            readahead::will_need(&self.file, offset, length);
        }
    }

    fn kernel_advice(&self) -> bool {
        self.direct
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
    /// fault would cost a remote read, nor is one on ZFS.
    fn with_mapped(&self, offset: u64, length: u64, visit: &mut dyn FnMut(&[u8])) -> bool {
        if self.on_ceph || self.on_zfs || length == 0 {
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

    fn with_warm_mapped(&self, offset: u64, length: u64, visit: &mut dyn FnMut(&[u8])) -> bool {
        if !self.on_tmpfs {
            return false;
        }
        self.with_mapped(offset, length, visit)
    }

    fn is_memory_backed(&self) -> bool {
        self.on_tmpfs
    }

    fn prefers_batched_reads(&self, offset: u64, length: u64) -> bool {
        #[cfg(target_os = "linux")]
        {
            !self.on_tmpfs
                && self.size > 0
                && (self.on_ceph || !uring_disabled())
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

type ReadJob = Box<dyn FnOnce() + Send>;

struct CephPool(mpsc::SyncSender<ReadJob>);

impl CephPool {
    fn shared() -> Option<&'static Self> {
        static POOL: OnceLock<Option<CephPool>> = OnceLock::new();
        // Bound concurrent CephFS preads to 32 to hide OSD latency without client contention.
        POOL.get_or_init(|| Self::start(32).ok()).as_ref()
    }

    fn start(workers: usize) -> io::Result<Self> {
        let (send, receive) = mpsc::sync_channel::<ReadJob>(workers * 2);
        let receive = Arc::new(Mutex::new(receive));
        for _ in 0..workers {
            let queue = receive.clone();
            std::thread::Builder::new()
                .name("ceph-read".into())
                .stack_size(512 << 10)
                .spawn(move || {
                    loop {
                        let Ok(job) = super::lock(&queue).recv() else {
                            break;
                        };
                        job();
                    }
                })?;
        }
        Ok(Self(send))
    }

    fn read(
        &self,
        mut ranges: &mut [(u64, &mut [u8])],
        read: impl Fn(u64, &mut [u8]) -> io::Result<()> + Send + Sync + 'static,
    ) -> io::Result<()> {
        let read = Arc::new(read);
        while !ranges.is_empty() {
            // Bound owned replies per caller. Workers never wait for the caller to drain them.
            let mut left = 8 << 20;
            let count = ranges
                .iter()
                .take(64)
                .map(|r| r.1.len())
                .map_while(|len| {
                    left = usize::checked_sub(left, len)?;
                    Some(())
                })
                .count();
            if count < 2 {
                let (offset, buffer) = &mut ranges[0];
                read(*offset, buffer)?;
                ranges = &mut ranges[1..];
                continue;
            }
            let (batch, rest) = ranges.split_at_mut(count);
            ranges = rest;
            let (done, results) = mpsc::channel();
            for (index, &(offset, ref buffer)) in batch.iter().enumerate() {
                let len = buffer.len();
                let read = read.clone();
                let reply = done.clone();
                self.0
                    .send(Box::new(move || {
                        let mut bytes = vec![0; len];
                        let result = read(offset, &mut bytes);
                        let _ = reply.send((index, bytes, result));
                    }))
                    .map_err(|_| io::Error::other("CephFS reader stopped"))?;
            }
            drop(done);
            let mut first = None;
            let mut received = 0;
            for (index, bytes, result) in results {
                received += 1;
                match result {
                    Ok(()) => batch[index].1.copy_from_slice(&bytes),
                    Err(error) if first.as_ref().is_none_or(|&(at, _)| index < at) => {
                        first = Some((index, error));
                    }
                    Err(_) => {}
                }
            }
            if let Some((_, error)) = first {
                return Err(error);
            }
            if received != count {
                return Err(io::Error::other("CephFS reader stopped"));
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parallel_range_error() {
        let pool = CephPool::start(2).unwrap();
        let barrier = std::sync::Barrier::new(2);
        let mut bytes = [0; 2];
        let (first, last) = bytes.split_at_mut(1);
        let result = pool.read(&mut [(0, first), (1, last)], move |offset, buffer| {
            barrier.wait();
            if offset == 0 {
                return Err(io::ErrorKind::UnexpectedEof.into());
            }
            buffer.fill(42);
            Ok(())
        });
        assert_eq!(result.unwrap_err().kind(), io::ErrorKind::UnexpectedEof);
        assert_eq!(bytes, [0, 42]);
    }

    #[test]
    fn reads_stop_end() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("data");
        let data: Vec<u8> = (0..=255).cycle().take(10_000).collect();
        std::fs::write(&path, &data).unwrap();
        let mut file = LocalFile::open(&path).unwrap();
        file.allow_map();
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
        assert_eq!(file.is_memory_backed(), file.is_tmpfs());
        let mut disk = file;
        disk.on_tmpfs = false;
        assert!(!disk.is_memory_backed());
        assert!(!disk.with_warm_mapped(9700, 300, &mut |_| panic!()));
        let mut ram = LocalFile::open(&path).unwrap();
        ram.allow_map();
        ram.on_tmpfs = true;
        assert!(ram.is_memory_backed());
        assert!(ram.with_warm_mapped(9700, 300, &mut |bytes| assert_eq!(bytes, &data[9700..])));
        let mut zfs = LocalFile::open(&path).unwrap();
        (zfs.on_zfs, zfs.on_tmpfs) = (true, false);
        assert!(!zfs.with_mapped(0, 300, &mut |_| panic!()));
        assert!(!zfs.with_warm_mapped(9700, 300, &mut |_| panic!()));
        let mut network = disk;
        network.on_ceph = true;
        network.on_tmpfs = false;
        assert!(!network.is_memory_backed());
        assert!(!network.with_mapped(0, 300, &mut |_| panic!()));
        assert!(!network.with_warm_mapped(9700, 300, &mut |_| panic!()));
        #[cfg(target_os = "linux")]
        assert!(network.prefers_batched_reads(0, 300));
        assert!(LocalFile::open(directory.path().join("missing")).is_err());
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn ceph_skips_uring() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("ranges");
        std::fs::write(&path, b"abcdef").unwrap();
        let mut file = LocalFile::open(&path).unwrap();
        file.on_tmpfs = false;
        let read = |file: &LocalFile| {
            let (mut first, mut last) = ([0; 2], [0; 2]);
            file.read_ranges_at(&mut [(0, &mut first), (4, &mut last)])
                .unwrap();
            assert_eq!((&first, &last), (b"ab", b"ef"));
        };
        THREAD_RING.take();
        file.on_ceph = true;
        assert!(file.prefers_batched_reads(0, 6));
        read(&file);
        let mut bytes = [0; 6];
        let mut ranges: Vec<_> = bytes
            .chunks_mut(1)
            .enumerate()
            .map(|(index, chunk)| (index as u64, chunk))
            .collect();
        file.read_ranges_at(&mut ranges).unwrap();
        assert_eq!(&bytes, b"abcdef");
        assert!(THREAD_RING.with_borrow(Option::is_none));
        file.on_ceph = false;
        read(&file);
        assert!(uring_disabled() || THREAD_RING.with_borrow(Option::is_some));
    }

    /// Search opts in only on CephFS, where advice reaches the kernel and multi-range reads run
    /// concurrently via `CephPool` without mapping or `io_uring`.
    #[test]
    fn ceph_search_direct() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("ranges");
        std::fs::write(&path, b"abcdef").unwrap();
        let mut file = LocalFile::open(&path).unwrap();
        (file.on_tmpfs, file.on_ceph) = (false, false);
        let mut file = file.for_search();
        assert!(!file.direct && !file.kernel_advice());
        file.on_ceph = true;
        assert!(!file.kernel_advice());
        let file = file.for_search();
        assert!(file.kernel_advice());
        assert!(!file.is_memory_backed());
        assert!(!file.with_mapped(0, 6, &mut |_| panic!()));
        assert!(!file.with_warm_mapped(0, 6, &mut |_| panic!()));
        #[cfg(target_os = "linux")]
        THREAD_RING.take();
        let (mut first, mut last) = ([0; 2], [0; 2]);
        file.read_ranges_at(&mut [(4, &mut last), (0, &mut first)])
            .unwrap();
        assert_eq!((&first, &last), (b"ab", b"ef"));
        #[cfg(target_os = "linux")]
        assert!(THREAD_RING.with_borrow(Option::is_none));
        file.will_need(0, 6);
        file.will_need(4, 8);
        let mut bytes = [0; 6];
        crate::storage::read_exact_ahead(&file, 0, &mut bytes).unwrap();
        assert_eq!(&bytes, b"abcdef");
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn ceph_concurrent_ranges() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("ranges");
        let data: Vec<_> = (0..=255u8).collect();
        std::fs::write(&path, &data).unwrap();
        let mut file = LocalFile::open(&path).unwrap();
        file.on_ceph = true;
        std::thread::scope(|scope| {
            for _ in 0..8 {
                scope.spawn(|| {
                    for _ in 0..8 {
                        let mut bytes = [0; 256];
                        let mut ranges: Vec<_> = bytes
                            .chunks_mut(2)
                            .enumerate()
                            .map(|(index, pair)| (2 * index as u64, pair))
                            .rev()
                            .collect();
                        file.read_ranges_at(&mut ranges).unwrap();
                        assert_eq!(bytes[..], data);
                    }
                });
            }
        });
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn ceph_short_read() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("ranges");
        std::fs::write(&path, [1; 128]).unwrap();
        let mut file = LocalFile::open(&path).unwrap();
        file.on_ceph = true;
        std::fs::write(&path, [1; 127]).unwrap();
        let mut bytes = [0; 128];
        let mut ranges: Vec<_> = bytes
            .chunks_mut(1)
            .enumerate()
            .map(|(index, byte)| (index as u64, byte))
            .collect();
        ranges.swap(65, 127);
        let error = file.read_ranges_at(&mut ranges).unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::UnexpectedEof);
        assert!(bytes[..127].iter().all(|&byte| byte == 1));
    }

    #[test]
    fn tmpfs_detection_matches_magic() {
        #[cfg(target_os = "linux")]
        {
            #[allow(clippy::unnecessary_cast)]
            let tmpfs_magic = libc::TMPFS_MAGIC as i64;
            assert!(is_tmpfs_magic(tmpfs_magic));
            assert!(is_tmpfs_magic(RAMFS_MAGIC));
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
        let mut file = LocalFile::open(&path).unwrap();
        file.allow_map();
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

        // `i32::MIN` must not overflow on negation in debug builds.
        let err = file.finish_uring_cqe(0, &mut buf, i32::MIN).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::Other);
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn uring_batch_state_machine_prevents_uaf_and_eagain_livelock() {
        use std::collections::VecDeque;

        #[derive(Clone, Debug)]
        enum Step {
            Submit {
                consume: usize,
                post: Vec<(u64, i32)>,
                result: Result<usize, i32>,
            },
            Wait {
                expect_min: u32,
                post: Vec<(u64, i32)>,
                result: Result<usize, i32>,
            },
        }

        struct MockRing {
            sq_pending: usize,
            cq: VecDeque<(u64, i32)>,
            steps: VecDeque<Step>,
            cancel_post: Vec<(u64, i32)>,
            cancels: usize,
            submits: usize,
            waits: usize,
        }

        impl MockRing {
            fn new(submitted: usize, steps: impl Into<VecDeque<Step>>) -> Self {
                Self {
                    sq_pending: submitted,
                    cq: VecDeque::new(),
                    steps: steps.into(),
                    cancel_post: Vec::new(),
                    cancels: 0,
                    submits: 0,
                    waits: 0,
                }
            }
        }

        impl UringOps for MockRing {
            fn submit_and_wait(&mut self, _want: usize) -> io::Result<usize> {
                self.submits += 1;
                match self.steps.pop_front().expect("unexpected submit_and_wait") {
                    Step::Submit {
                        consume,
                        post,
                        result,
                    } => {
                        self.sq_pending -= consume;
                        self.cq.extend(post);
                        result.map_err(io::Error::from_raw_os_error)
                    }
                    other => panic!("expected Submit step, got {other:?}"),
                }
            }

            fn wait_events(&mut self, min_complete: u32) -> io::Result<usize> {
                self.waits += 1;
                match self.steps.pop_front().expect("unexpected wait_events") {
                    Step::Wait {
                        expect_min,
                        post,
                        result,
                    } => {
                        assert_eq!(min_complete, expect_min);
                        self.cq.extend(post);
                        result.map_err(io::Error::from_raw_os_error)
                    }
                    other => panic!("expected Wait step, got {other:?}"),
                }
            }

            fn sq_pending(&mut self) -> usize {
                self.sq_pending
            }

            fn drain_cqes(&mut self, visit: &mut dyn FnMut(u64, i32)) {
                while let Some((ud, res)) = self.cq.pop_front() {
                    visit(ud, res);
                }
            }

            fn sync_cancel_any(&mut self) {
                self.cancels += 1;
                self.cq.extend(self.cancel_post.drain(..));
            }
        }

        let no_abort = || panic!("unexpected abort");

        // 1. Immediate EPERM with consumed == 0 -> instant safe fallback & disable, zero waits.
        let mut ring = MockRing::new(
            4,
            [Step::Submit {
                consume: 0,
                post: vec![],
                result: Err(libc::EPERM),
            }],
        );
        let mut results = [None; URING_BATCH];
        assert_eq!(
            drive_uring_batch(&mut ring, 4, &mut results, no_abort),
            BatchOutcome::Fallback { disable: true }
        );
        assert_eq!((ring.submits, ring.waits, ring.cancels), (1, 0, 0));

        // 2. Repeated EAGAIN with consumed == 0 -> bounded retry then transient fallback (no spin,
        // does not permanently disable io_uring).
        let mut ring = MockRing::new(
            4,
            (0..=MAX_IDLE_EAGAIN_RETRIES)
                .map(|_| Step::Submit {
                    consume: 0,
                    post: vec![],
                    result: Err(libc::EAGAIN),
                })
                .collect::<Vec<_>>(),
        );
        let mut results = [None; URING_BATCH];
        assert_eq!(
            drive_uring_batch(&mut ring, 4, &mut results, no_abort),
            BatchOutcome::Fallback { disable: false }
        );
        assert_eq!(ring.submits, MAX_IDLE_EAGAIN_RETRIES + 1);
        assert_eq!((ring.waits, ring.cancels), (0, 0));

        // 3. Partial submit + EAGAIN with in-flight SQEs -> MUST sleep on wait_events(1) before
        // resubmitting remaining SQEs, then completes the full batch.
        let mut ring = MockRing::new(
            4,
            [
                Step::Submit {
                    consume: 2,
                    post: vec![],
                    result: Err(libc::EAGAIN),
                },
                Step::Wait {
                    expect_min: 1,
                    post: vec![(0, 16), (1, 16)],
                    result: Ok(0),
                },
                Step::Submit {
                    consume: 2,
                    post: vec![(2, 16), (3, 16)],
                    result: Ok(2),
                },
            ],
        );
        let mut results = [None; URING_BATCH];
        assert_eq!(
            drive_uring_batch(&mut ring, 4, &mut results, no_abort),
            BatchOutcome::Complete
        );
        assert_eq!((ring.submits, ring.waits, ring.cancels), (2, 1, 0));
        assert_eq!(&results[..4], &[Some(16), Some(16), Some(16), Some(16)]);

        // 4. Fatal error while completed < consumed -> cancels and reaps ALL in-flight CQEs via
        // wait_events(1) (tolerating EINTR/EAGAIN) before returning Fallback { disable: true }.
        let mut ring = MockRing::new(
            4,
            [
                Step::Submit {
                    consume: 3,
                    post: vec![(0, 16)],
                    result: Err(libc::ENOMEM),
                },
                Step::Wait {
                    expect_min: 1,
                    post: vec![],
                    result: Err(libc::EINTR),
                },
                Step::Wait {
                    expect_min: 1,
                    post: vec![],
                    result: Err(libc::EAGAIN),
                },
                Step::Wait {
                    expect_min: 1,
                    post: vec![(2, -libc::ECANCELED)],
                    result: Ok(0),
                },
            ],
        );
        ring.cancel_post = vec![(1, -libc::ECANCELED)];
        let mut results = [None; URING_BATCH];
        assert_eq!(
            drive_uring_batch(&mut ring, 4, &mut results, no_abort),
            BatchOutcome::Fallback { disable: true }
        );
        assert_eq!((ring.submits, ring.waits, ring.cancels), (1, 3, 1));
        assert_eq!(
            &results[..4],
            &[
                Some(16),
                Some(-libc::ECANCELED),
                Some(-libc::ECANCELED),
                None
            ]
        );

        // 5. Fatal wait_events error while completed < consumed -> invokes on_unreapable instead
        // of returning with dangling kernel DMA buffers.
        let mut ring = MockRing::new(
            4,
            [
                Step::Submit {
                    consume: 2,
                    post: vec![],
                    result: Err(libc::EIO),
                },
                Step::Wait {
                    expect_min: 1,
                    post: vec![],
                    result: Err(libc::EBADF),
                },
            ],
        );
        let mut results = [None; URING_BATCH];
        let caught = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            drive_uring_batch(&mut ring, 4, &mut results, || {
                panic!("unreapable-abort-sentinel")
            })
        }));
        let msg = caught
            .expect_err("expected unreapable abort hook")
            .downcast::<&str>()
            .map(|s| *s)
            .unwrap_or_default();
        assert_eq!(msg, "unreapable-abort-sentinel");
        assert_eq!(ring.cancels, 1);
    }
}
