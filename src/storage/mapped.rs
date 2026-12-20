//! A local file mapped into memory, or a copy of a source in anonymous memory, read by offset.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::{ReadAt, StorageError, read_slice, slice_at};
use rayon::prelude::*;
use std::io;
use std::path::Path;

/// Reads of at least this many bytes ask the kernel for all their pages at once, so they are read
/// in large requests instead of one page fault after another.
const LARGE_READ: usize = 256 << 10;

/// Bytes per read when a source is copied into memory; the reads run on all threads.
const COPY_CHUNK: usize = 8 << 20;

/// Smallest mapping size that asks Linux for transparent huge pages.
#[cfg(target_os = "linux")]
const HUGE_PAGE_MIN: usize = 2 << 20;

/// A local file mapped into memory, or a copy of a source in anonymous memory, read by offset.
/// It suits files that are read whole or often, such as the sketch.
pub struct MappedFile {
    map: Option<memmap2::Mmap>,
    /// Whether the bytes are already in RAM (anonymous copy or tmpfs), where hints cannot help.
    in_ram: bool,
}

impl MappedFile {
    /// Maps the file at `path`; `populate` reads it into RAM at once. The file must never change
    /// while it is mapped.
    pub fn open(path: &Path, populate: bool) -> Result<Self, StorageError> {
        let failed = |source| StorageError::File {
            path: path.to_path_buf(),
            source,
        };
        let file = std::fs::File::open(path).map_err(failed)?;
        let on_tmpfs = super::local::is_tmpfs_file(&file);
        if file.metadata().map_err(failed)?.len() == 0 {
            return Ok(Self {
                map: None,
                in_ram: on_tmpfs,
            });
        }
        let mut options = memmap2::MmapOptions::new();
        if populate {
            options.populate();
        }
        // SAFETY: the files are written once under another name, then renamed, and never changed.
        let map = unsafe { options.map(&file).map_err(failed)? };
        advise_huge_page(&map);
        Ok(Self {
            map: Some(map),
            in_ram: on_tmpfs,
        })
    }

    /// Copies all bytes of `source` into anonymous memory, in large reads on all threads.
    pub fn read_from(source: &dyn ReadAt) -> io::Result<Self> {
        let size = usize::try_from(source.size()).map_err(io::Error::other)?;
        if size == 0 {
            return Ok(Self {
                map: None,
                in_ram: true,
            });
        }
        let mut map = memmap2::MmapMut::map_anon(size)?;
        advise_huge_page_mut(&map);
        let copy = |(index, chunk): (usize, &mut [u8])| {
            source.read_exact_at((index * COPY_CHUNK) as u64, chunk)
        };
        if rayon::current_thread_index().is_some() {
            map.par_chunks_mut(COPY_CHUNK)
                .enumerate()
                .try_for_each(copy)?;
        } else {
            map.chunks_mut(COPY_CHUNK).enumerate().try_for_each(copy)?;
        }
        Ok(Self {
            map: Some(map.make_read_only()?),
            in_ram: true,
        })
    }

    /// All bytes of the file.
    pub fn bytes(&self) -> &[u8] {
        self.map.as_deref().unwrap_or_default()
    }

    /// Consumes this handle and returns the underlying read-only memory mapping, if non-empty.
    pub fn into_mmap(self) -> Option<memmap2::Mmap> {
        self.map
    }
}

fn advise_huge_page(map: &memmap2::Mmap) {
    #[cfg(target_os = "linux")]
    if map.len() >= HUGE_PAGE_MIN {
        let _ = map.advise(memmap2::Advice::HugePage);
    }
    #[cfg(not(target_os = "linux"))]
    let _ = map;
}

fn advise_huge_page_mut(map: &memmap2::MmapMut) {
    #[cfg(target_os = "linux")]
    if map.len() >= HUGE_PAGE_MIN {
        let _ = map.advise(memmap2::Advice::HugePage);
    }
    #[cfg(not(target_os = "linux"))]
    let _ = map;
}

impl ReadAt for MappedFile {
    fn read_exact_at(&self, offset: u64, buffer: &mut [u8]) -> io::Result<()> {
        if buffer.len() >= LARGE_READ {
            self.will_need(offset, buffer.len() as u64);
        }
        read_slice(self.bytes(), offset, buffer)
    }

    fn size(&self) -> u64 {
        self.bytes().len() as u64
    }

    fn with_mapped(&self, offset: u64, length: u64, visit: &mut dyn FnMut(&[u8])) -> bool {
        slice_at(self.bytes(), offset, length).map(visit).is_some()
    }

    fn is_memory_backed(&self) -> bool {
        true
    }

    /// Asks the kernel for the pages of a mapped file. Bytes already in RAM (anonymous memory or
    /// tmpfs) skip the hint, which saves a system call per read.
    fn will_need(&self, offset: u64, length: u64) {
        let Some(map) = self.map.as_ref().filter(|_| !self.in_ram) else {
            return;
        };
        let (Ok(offset), Ok(length)) = (usize::try_from(offset), usize::try_from(length)) else {
            return;
        };
        let length = length.min(map.len().saturating_sub(offset));
        if length > 0 {
            // A hint only: a failed one leaves the pages to be read when they are touched.
            let _ = map.advise_range(memmap2::Advice::WillNeed, offset, length);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hints_keep_bytes() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("data");
        let data: Vec<u8> = (0..=255).cycle().take(LARGE_READ + 5_000).collect();
        std::fs::write(&path, &data).unwrap();
        let file = MappedFile::open(&path, false).unwrap();
        file.will_need(0, 100);
        file.will_need(u64::MAX, u64::MAX);
        file.will_need(4_000, u64::MAX);
        let mut buffer = vec![0; LARGE_READ + 1_000];
        file.read_exact_at(3_000, &mut buffer).unwrap();
        assert_eq!(buffer, data[3_000..LARGE_READ + 4_000]);
        assert!(file.read_exact_at(5_000, &mut buffer).is_err());
        let copy = MappedFile::read_from(&data).unwrap();
        assert_eq!(copy.bytes(), data);
        assert!(
            MappedFile::read_from(&Vec::new())
                .unwrap()
                .bytes()
                .is_empty()
        );
    }

    #[test]
    fn huge_page_mapping_keeps_bytes() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("large");
        let size = (2 << 20) + 123;
        let data: Vec<u8> = (0..=251).cycle().take(size).collect();
        std::fs::write(&path, &data).unwrap();
        let mapped = MappedFile::open(&path, false).unwrap();
        assert_eq!(mapped.bytes(), data);
        assert!(mapped.is_memory_backed());
        let copied = MappedFile::read_from(&data).unwrap();
        assert_eq!(copied.bytes(), data);
        assert!(copied.in_ram);
        assert!(copied.is_memory_backed());
    }
}
