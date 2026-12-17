//! The index of the disk level's packs: the pack of each block, saved in the disk level
//! directory from one process to the next.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::cache::BlockKey;
use super::{StorageError, lock};
use crate::FastMap;
use std::fs::File;
use std::io::{self, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::Mutex;

/// The file in the disk level directory that keeps the index from one process to the next.
const INDEX_FILE: &str = "pack-index";
const INDEX_MAGIC: [u8; 8] = *b"jampacks";
const INDEX_FORMAT: u32 = 1;
/// Shards of the index, so that parallel lookups seldom wait for one another.
const SHARDS: usize = 64;

/// The pack of each written block, by a hash of its key. A pack holds the whole keys of its
/// blocks, so two keys of one hash never mix up their bytes.
pub(super) struct PackIndex {
    shards: Box<[Mutex<FastMap<u64, u32>>]>,
    file: PathBuf,
}

impl PackIndex {
    /// The index that the last process saved in `directory`, and the number of the next pack.
    /// It is empty when none was saved, or the saved one is of another format or damaged.
    pub(super) fn open(directory: &Path) -> (Self, u32) {
        let index = Self {
            shards: (0..SHARDS).map(|_| Mutex::default()).collect(),
            file: directory.join(INDEX_FILE),
        };
        let next = index.read().unwrap_or_else(|_| {
            index.shards.iter().for_each(|shard| lock(shard).clear());
            0
        });
        (index, next)
    }

    /// The pack that holds `key`, if one was written.
    pub(super) fn get(&self, key: &BlockKey) -> Option<u32> {
        let hash = index_hash(key);
        lock(self.shard(hash)).get(&hash).copied()
    }

    pub(super) fn insert(&self, key: &BlockKey, pack: u32) {
        let hash = index_hash(key);
        lock(self.shard(hash)).insert(hash, pack);
    }

    pub(super) fn remove(&self, key: &BlockKey) {
        let hash = index_hash(key);
        lock(self.shard(hash)).remove(&hash);
    }

    /// Keeps the blocks whose pack `keep` accepts.
    pub(super) fn retain(&self, mut keep: impl FnMut(u32) -> bool) {
        for shard in &self.shards {
            lock(shard).retain(|_, pack| keep(*pack));
        }
    }

    /// Saves the index with the number of the next pack: a header, a record of hash and pack
    /// per block, then a CRC-32 of all of it. It is written aside first, so a crash never leaves
    /// half an index.
    pub(super) fn save(&self, next: u32) -> Result<(), StorageError> {
        let aside = self.file.with_extension("new");
        let write = || -> io::Result<()> {
            let file = BufWriter::new(File::create(&aside)?);
            let mut out = Crc(file, crc32fast::Hasher::new());
            let count: usize = self.shards.iter().map(|shard| lock(shard).len()).sum();
            out.write_all(&INDEX_MAGIC)?;
            out.write_all(&INDEX_FORMAT.to_le_bytes())?;
            out.write_all(&next.to_le_bytes())?;
            out.write_all(&(count as u64).to_le_bytes())?;
            for shard in &self.shards {
                for (hash, pack) in lock(shard).iter() {
                    out.write_all(&hash.to_le_bytes())?;
                    out.write_all(&pack.to_le_bytes())?;
                }
            }
            let Crc(mut writer, crc) = out;
            writer.write_all(&crc.finalize().to_le_bytes())?;
            writer
                .into_inner()
                .map_err(io::IntoInnerError::into_error)?;
            std::fs::rename(&aside, &self.file)
        };
        write().map_err(|source| StorageError::File {
            path: self.file.clone(),
            source,
        })
    }

    /// Reads the saved index and returns the number of the next pack.
    fn read(&self) -> io::Result<u32> {
        let file = BufReader::new(File::open(&self.file)?);
        let mut input = Crc(file, crc32fast::Hasher::new());
        let mut header = [0u8; 24];
        input.read_exact(&mut header)?;
        let damaged = || io::Error::new(io::ErrorKind::InvalidData, "the pack index is damaged");
        let (magic, rest) = header.split_at(8);
        let word =
            |at: usize| u32::from_le_bytes([rest[at], rest[at + 1], rest[at + 2], rest[at + 3]]);
        if magic != INDEX_MAGIC || word(0) != INDEX_FORMAT {
            return Err(damaged());
        }
        let next = word(4);
        let count = u64::from(word(8)) | u64::from(word(12)) << 32;
        let mut record = [0u8; 12];
        for _ in 0..count {
            input.read_exact(&mut record)?;
            let (hash, pack) = record.split_at(8);
            let hash = u64::from_le_bytes(hash.try_into().map_err(|_| damaged())?);
            let pack = u32::from_le_bytes(pack.try_into().map_err(|_| damaged())?);
            lock(self.shard(hash)).insert(hash, pack);
        }
        let Crc(mut reader, crc) = input;
        let mut stored = [0u8; 4];
        reader.read_exact(&mut stored)?;
        if u32::from_le_bytes(stored) != crc.finalize() {
            return Err(damaged());
        }
        Ok(next)
    }

    fn shard(&self, hash: u64) -> &Mutex<FastMap<u64, u32>> {
        &self.shards[(hash % SHARDS as u64) as usize]
    }
}

/// A hash of a block key that stays the same from one build to the next, as the index keeps it.
fn index_hash(key: &BlockKey) -> u64 {
    let [a, b, c, d, e, f, g, h, ..] = key.file;
    let file = u64::from_le_bytes([a, b, c, d, e, f, g, h]);
    mix(file ^ mix(key.version ^ mix(key.block_bytes ^ mix(key.block))))
}

/// The finalizer of splitmix64.
fn mix(mut x: u64) -> u64 {
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

/// A reader or writer that adds the bytes passing through to a CRC-32.
struct Crc<T>(T, crc32fast::Hasher);

impl<W: Write> Write for Crc<W> {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        let written = self.0.write(bytes)?;
        self.1.update(&bytes[..written]);
        Ok(written)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.0.flush()
    }
}

impl<R: Read> Read for Crc<R> {
    fn read(&mut self, bytes: &mut [u8]) -> io::Result<usize> {
        let read = self.0.read(bytes)?;
        self.1.update(&bytes[..read]);
        Ok(read)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn key(block: u64) -> BlockKey {
        BlockKey {
            file: [7; 32],
            version: 3,
            block_bytes: 4096,
            block,
        }
    }

    /// The index survives a save and an open, and a damaged one is not used.
    #[test]
    fn index_round_trips() {
        let directory = tempfile::tempdir().unwrap();
        let (index, next) = PackIndex::open(directory.path());
        assert_eq!(next, 0);
        for block in 0..1000 {
            index.insert(&key(block), block as u32 / 31);
        }
        index.remove(&key(999));
        index.save(33).unwrap();
        let (read, next) = PackIndex::open(directory.path());
        assert_eq!(next, 33);
        for block in 0..999 {
            assert_eq!(read.get(&key(block)), Some(block as u32 / 31));
        }
        assert_eq!(read.get(&key(999)), None);
        read.retain(|pack| pack > 0);
        assert_eq!((read.get(&key(0)), read.get(&key(31))), (None, Some(1)));
        let mut bytes = std::fs::read(&index.file).unwrap();
        bytes[100] ^= 1;
        std::fs::write(&index.file, &bytes).unwrap();
        let (damaged, next) = PackIndex::open(directory.path());
        assert_eq!((damaged.get(&key(1)), next), (None, 0));
        assert_ne!(index_hash(&key(1)), index_hash(&key(2)));
    }
}
