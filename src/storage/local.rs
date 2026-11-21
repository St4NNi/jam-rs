//! A local file read by offset.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::{ReadAt, ReadCost, StorageError, checked_end, readahead};
use std::fs::File;
use std::io;
use std::path::Path;

/// A local file with the size it had when it was opened. Reads are positional, so threads never
/// share a file position. The file is advised for random access, so reads are exact and
/// read-ahead hints do not wait for the data (measured on CephFS).
pub struct LocalFile {
    file: File,
    size: u64,
    /// Whether the file lies on CephFS, where each read costs much system time.
    on_ceph: bool,
    /// Whether the file lies on tmpfs, where its bytes already reside in RAM.
    on_tmpfs: bool,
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
        })
    }

    /// Whether the file lies on tmpfs, where its pages already live in RAM.
    pub fn is_tmpfs(&self) -> bool {
        self.on_tmpfs
    }
}

/// Bytes of the pages that a mapping starts on.
const PAGE_BYTES: u64 = 4096;

impl ReadAt for LocalFile {
    fn read_exact_at(&self, offset: u64, buffer: &mut [u8]) -> io::Result<()> {
        checked_end(offset, buffer.len(), self.size)?;
        std::os::unix::fs::FileExt::read_exact_at(&self.file, buffer, offset)
    }

    fn size(&self) -> u64 {
        self.size
    }

    fn will_need(&self, offset: u64, length: u64) {
        readahead::will_need(&self.file, offset, length);
    }

    fn read_cost(&self) -> ReadCost {
        if self.on_ceph {
            ReadCost::Network
        } else {
            ReadCost::Local
        }
    }

    /// Maps the pages of the bytes for the call alone, so after it no page of the file counts
    /// toward the resident memory of the process. The mapping is advised for random access, so
    /// a page fault reads only its page and hints read ahead as for `read_exact_at`. A file on
    /// CephFS is not mapped, as each page fault would cost a remote read.
    fn with_mapped(&self, offset: u64, length: u64, visit: &mut dyn FnMut(&[u8])) -> bool {
        let fits = usize::try_from(length)
            .is_ok_and(|bytes| checked_end(offset, bytes, self.size).is_ok());
        if self.on_ceph || length == 0 || !fits {
            return false;
        }
        let start = offset / PAGE_BYTES * PAGE_BYTES;
        let (skip, mapped) = (
            (offset - start) as usize,
            (offset - start + length) as usize,
        );
        let mut options = memmap2::MmapOptions::new();
        options.offset(start).len(mapped);
        // SAFETY: index files are written once under another name, then renamed, and never
        // changed.
        let Ok(map) = (unsafe { options.map(&self.file) }) else {
            return false;
        };
        // Advice only: without it page faults read around as well.
        let _ = map.advise(memmap2::Advice::Random);
        visit(&map[skip..]);
        true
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
}
