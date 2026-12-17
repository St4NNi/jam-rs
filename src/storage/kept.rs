//! Byte ranges of S3 objects kept in a cache directory under the ETag they were read with, so a
//! later run reads the manifests of unchanged shards locally.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use sha2::{Digest, Sha256};
use std::fs::File;
use std::io::{self, Read, Write};
use std::ops::Range;
use std::path::{Path, PathBuf};

/// The directory of the kept ranges in the cache directory.
const RANGES_DIRECTORY: &str = "ranges";
const MAGIC: [u8; 8] = *b"jamrange";

/// Ranges of objects in one directory, one file per object and range. A file holds the ETag the
/// bytes were read under and their CRC-32, so a replaced object or damaged bytes are not used.
pub(crate) struct KeptRanges {
    directory: PathBuf,
    /// The endpoint of the store, else its region, so stores never share files.
    origin: String,
}

impl KeptRanges {
    /// Ranges kept in `directory` for the store at `origin`.
    pub(crate) fn open(directory: &Path, origin: &str) -> io::Result<Self> {
        let directory = directory.join(RANGES_DIRECTORY);
        std::fs::create_dir_all(&directory)?;
        Ok(Self {
            directory,
            origin: origin.to_string(),
        })
    }

    /// The bytes `range` of the object at `location` while it has `etag`, if they were kept.
    pub(crate) fn get(&self, location: &str, etag: &str, range: Range<u64>) -> Option<Vec<u8>> {
        let mut file = File::open(self.path(location, &range)).ok()?;
        let (kept, crc) = read_head(&mut file).ok()?;
        let mut bytes = Vec::with_capacity(usize::try_from(range.end - range.start).ok()?);
        file.read_to_end(&mut bytes).ok()?;
        let whole = bytes.len() as u64 == range.end - range.start;
        (kept == etag && whole && crc32fast::hash(&bytes) == crc).then_some(bytes)
    }

    /// Keeps `bytes`, the range `range` of the object at `location` read under `etag`. Ranges
    /// of the object under another ETag are removed. Best effort: a failure keeps nothing.
    pub(crate) fn put(&self, location: &str, etag: &str, range: Range<u64>, bytes: &[u8]) {
        let path = self.path(location, &range);
        let written = tempfile::NamedTempFile::new_in(&self.directory).and_then(|mut file| {
            file.write_all(&MAGIC)?;
            file.write_all(&(etag.len() as u32).to_le_bytes())?;
            file.write_all(etag.as_bytes())?;
            file.write_all(&crc32fast::hash(bytes).to_le_bytes())?;
            file.write_all(bytes)?;
            file.persist(&path).map_err(|error| error.error)
        });
        if written.is_ok() {
            self.remove_stale(location, etag);
        }
    }

    /// Removes the ranges of the object at `location` that were read under another ETag.
    fn remove_stale(&self, location: &str, etag: &str) {
        let prefix = format!("{}-", self.name(location));
        let Ok(files) = std::fs::read_dir(&self.directory) else {
            return;
        };
        for file in files.flatten() {
            let path = file.path();
            let ours = (path.file_name())
                .is_some_and(|name| name.to_str().is_some_and(|name| name.starts_with(&prefix)));
            let stale = ours
                && File::open(&path)
                    .and_then(|mut file| read_head(&mut file))
                    .is_ok_and(|(kept, _)| kept != etag);
            if stale {
                let _ = std::fs::remove_file(&path);
            }
        }
    }

    fn path(&self, location: &str, range: &Range<u64>) -> PathBuf {
        let name = format!("{}-{}-{}", self.name(location), range.start, range.end);
        self.directory.join(name)
    }

    /// The name of an object in this store: a digest of the origin and its location.
    fn name(&self, location: &str) -> String {
        let digest = Sha256::new()
            .chain_update(self.origin.as_bytes())
            .chain_update([0u8])
            .chain_update(location.as_bytes())
            .finalize();
        hex::encode(&digest[..16])
    }
}

/// The ETag and the CRC-32 at the start of a kept file.
fn read_head(file: &mut File) -> io::Result<(String, u32)> {
    let mut start = [0u8; 12];
    file.read_exact(&mut start)?;
    let (magic, length) = start.split_at(8);
    let damaged = || io::Error::new(io::ErrorKind::InvalidData, "damaged kept range");
    if magic != MAGIC {
        return Err(damaged());
    }
    let length = u32::from_le_bytes(length.try_into().map_err(|_| damaged())?);
    if length > 1024 {
        return Err(damaged());
    }
    let mut etag = vec![0u8; length as usize];
    file.read_exact(&mut etag)?;
    let mut crc = [0u8; 4];
    file.read_exact(&mut crc)?;
    let etag = String::from_utf8(etag).map_err(|_| damaged())?;
    Ok((etag, u32::from_le_bytes(crc)))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A kept range is found under its ETag only, whole and undamaged, and a new ETag removes
    /// the ranges of the old one.
    #[test]
    fn ranges_kept_by_etag() {
        let directory = tempfile::tempdir().unwrap();
        let kept = KeptRanges::open(directory.path(), "http://store").unwrap();
        let other = KeptRanges::open(directory.path(), "http://elsewhere").unwrap();
        let bytes: Vec<u8> = (0..5000u32).map(|at| at as u8).collect();
        let location = "s3://bucket/shard.jam";
        kept.put(location, "\"one\"", 100..5100, &bytes);
        assert_eq!(
            kept.get(location, "\"one\"", 100..5100),
            Some(bytes.clone())
        );
        assert_eq!(kept.get(location, "\"two\"", 100..5100), None);
        assert_eq!(kept.get(location, "\"one\"", 100..5000), None);
        assert_eq!(other.get(location, "\"one\"", 100..5100), None);
        // Damaged bytes fail their CRC.
        let path = kept.path(location, &(100..5100));
        let mut file = std::fs::read(&path).unwrap();
        let last = file.len() - 1;
        file[last] ^= 1;
        std::fs::write(&path, &file).unwrap();
        assert_eq!(kept.get(location, "\"one\"", 100..5100), None);
        // A range read under a new ETag replaces the ranges of the old one.
        kept.put(location, "\"one\"", 0..10, &bytes[..10]);
        kept.put(location, "\"two\"", 100..5100, &bytes);
        assert_eq!(kept.get(location, "\"two\"", 100..5100), Some(bytes));
        assert!(!kept.path(location, &(0..10)).exists());
    }
}
