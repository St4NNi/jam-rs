//! Pack each chunk with a contiguous metadata prefix and aligned base slices, or write clusters
//! of entries as split-tile reference-delta files.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::delta::{
    ClusterSequence, DecodedCache, DeltaOptions, EncodedCluster, EntryContigs, Members,
    encode_cluster,
};
use super::manifest::{ClusterRecord, FileRecord};
use super::packed::BLOCK_BYTES;
use super::{AtPath, IndexError};
use crate::seeds::Seeder;
use crate::storage::{ReadAt, SliceSource};
use sha2::{Digest, Sha256};
use std::cmp::Reverse;
use std::collections::BinaryHeap;
use std::io::{Read, Seek, SeekFrom, Write};
use std::ops::Range;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};

/// The extension of an index file.
pub(crate) const INDEX_EXTENSION: &str = "jam";
/// The extension of a sequence file.
pub(crate) const SEQUENCE_EXTENSION: &str = "jamseq";
/// Chunks written at once.
const WRITERS: usize = 8;
static ZERO_BLOCK: [u8; BLOCK_BYTES as usize] = [0; BLOCK_BYTES as usize];

/// The names of the sequence files of the index `name`: `NAME.jamseq` for one chunk, else
/// `NAME.1.jamseq` to `NAME.N.jamseq`.
pub(crate) fn sequence_file_names(name: &str, chunks: usize) -> Vec<String> {
    match chunks {
        1 => vec![format!("{name}.{SEQUENCE_EXTENSION}")],
        _ => (1..=chunks)
            .map(|chunk| format!("{name}.{chunk}.{SEQUENCE_EXTENSION}"))
            .collect(),
    }
}

/// Where one entry lies: its chunk and its offset there.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Place {
    pub(crate) chunk: usize,
    pub(crate) meta_offset: u64,
    pub(crate) offset: u64,
}

/// Places entries of these sizes into chunks, the largest first (the first on ties), each into
/// the chunk with the fewest bytes so far (the first on ties); in a chunk they keep their order,
/// each on a 4 KiB boundary. Also gives the size of each chunk.
pub(crate) fn place_entries(
    sizes: &[(u64, u64)],
    chunks: usize,
) -> Result<(Vec<Place>, Vec<u64>), IndexError> {
    if chunks == 0 || chunks > sizes.len().max(1) {
        return Err(IndexError::Input(format!(
            "the chunks must be 1 to {}, the entries",
            sizes.len().max(1)
        )));
    }
    let mut order: Vec<usize> = (0..sizes.len()).collect();
    let weight = |entry: usize| sizes[entry].0 + aligned(sizes[entry].1);
    order.sort_by_key(|&entry| (Reverse(weight(entry)), entry));
    let mut smallest: BinaryHeap<Reverse<(u64, usize)>> =
        (0..chunks).map(|chunk| Reverse((0, chunk))).collect();
    let mut chunk_of = vec![0; sizes.len()];
    let mut ends = vec![0u64; chunks];
    for entry in order {
        let Some(Reverse((bytes, chunk))) = smallest.pop() else {
            break;
        };
        chunk_of[entry] = chunk;
        ends[chunk] += sizes[entry].0;
        smallest.push(Reverse((bytes + weight(entry), chunk)));
    }
    let mut meta = vec![0u64; chunks];
    let places = (sizes.iter().zip(&chunk_of))
        .map(|(&(header, size), &chunk)| {
            let meta_offset = meta[chunk];
            meta[chunk] += header;
            let offset = aligned(ends[chunk]);
            ends[chunk] = offset + size;
            Place {
                chunk,
                meta_offset,
                offset,
            }
        })
        .collect();
    Ok((places, ends))
}

/// `bytes` rounded up to the next 4 KiB boundary.
fn aligned(bytes: u64) -> u64 {
    bytes.next_multiple_of(BLOCK_BYTES)
}

/// The two source ranges of one entry, either in a temporary piece or in an input chunk.
#[derive(Clone, Debug)]
pub(crate) struct Piece<T = PathBuf> {
    pub(crate) path: T,
    pub(crate) meta: Range<u64>,
    pub(crate) bases: Range<u64>,
}

impl<T> Piece<T> {
    pub(crate) fn sizes(&self) -> (u64, u64) {
        (
            self.meta.end - self.meta.start,
            self.bases.end - self.bases.start,
        )
    }
}

pub(crate) fn regions<'a, T: 'a>(
    members: impl Iterator<Item = (&'a Piece<T>, &'a Place)> + Clone,
) -> impl Iterator<Item = (&'a Piece<T>, Range<u64>, u64, bool)> {
    let meta = members
        .clone()
        .map(|(p, at)| (p, p.meta.clone(), at.meta_offset, false));
    meta.chain(members.map(|(p, at)| (p, p.bases.clone(), at.offset, true)))
}

/// Writes the chunk files `paths` from `pieces` placed by `places`, and returns the record of
/// each chunk under the names `names`. Each chunk is hashed while it is written. With `remove`,
/// each piece's file is removed once it is copied, so the disk holds each byte about once.
pub(crate) fn write_sequence_files(
    paths: &[PathBuf],
    names: &[String],
    pieces: &[Piece],
    places: &[Place],
    remove: bool,
) -> Result<Vec<FileRecord>, IndexError> {
    let next = AtomicUsize::new(0);
    let records = Mutex::new(vec![None; paths.len()]);
    let write = || -> Result<(), IndexError> {
        loop {
            let chunk = next.fetch_add(1, Ordering::Relaxed);
            let Some(path) = paths.get(chunk) else {
                return Ok(());
            };
            let members = (pieces.iter().zip(places)).filter(|(_, place)| place.chunk == chunk);
            let record = write_chunk(path, names[chunk].clone(), members, remove)?;
            crate::storage::lock(&records)[chunk] = Some(record);
        }
    };
    std::thread::scope(|scope| {
        let writers: Vec<_> = (0..WRITERS.min(paths.len()))
            .map(|_| scope.spawn(write))
            .collect();
        (writers.into_iter())
            .map(|writer| {
                writer
                    .join()
                    .unwrap_or_else(|panic| std::panic::resume_unwind(panic))
            })
            .collect::<Result<Vec<()>, IndexError>>()
    })?;
    let records = records.into_inner().unwrap_or_else(|e| e.into_inner());
    Ok(records.into_iter().flatten().collect())
}

/// Encodes the cluster of `rep` and `members` into a new file at `path`. Gives its record, placed
/// at the start of the file until the chunks are written.
pub(crate) fn write_cluster<M: Members + ?Sized>(
    path: &Path,
    rep: EntryContigs<'_>,
    members: &M,
    seeder: &Seeder,
    options: &DeltaOptions,
) -> Result<ClusterRecord, IndexError> {
    let encoded = encode_cluster(rep, members, seeder, options)?;
    write_encoded(path, &encoded, members.count() as u32 + 1)
}

/// Writes an encoded cluster or slot pack of `entries` entries or slots into a new file at
/// `path`. Gives its record, placed at the start of the file until the chunks are written.
pub(crate) fn write_encoded(
    path: &Path,
    encoded: &EncodedCluster,
    entries: u32,
) -> Result<ClusterRecord, IndexError> {
    let mut file = std::fs::File::create_new(path).at(path)?;
    file.write_all(&encoded.bytes).at(path)?;
    Ok(ClusterRecord {
        file: 0,
        offset: 0,
        bytes: encoded.bytes.len() as u64,
        meta_bytes: encoded.stats.directory_bytes,
        entries,
        sha256: hex::encode(Sha256::digest(&encoded.bytes)),
    })
}

/// Opens the cluster of `record` in its sequence file `file` with the shared fallback cache.
#[cfg(test)]
pub(crate) fn open_cluster(
    file: Arc<dyn ReadAt>,
    record: &ClusterRecord,
) -> Result<ClusterSequence, IndexError> {
    open_cluster_in(
        file,
        record,
        ClusterSequence::next_id(),
        DecodedCache::shared(),
    )
}

/// Opens the cluster of `record` in its sequence file `file` under a caller-chosen cache key,
/// storing decoded cluster blocks in `decoded`. The header and directory come in one read.
pub(crate) fn open_cluster_in(
    file: Arc<dyn ReadAt>,
    record: &ClusterRecord,
    id: u64,
    decoded: Arc<DecodedCache>,
) -> Result<ClusterSequence, IndexError> {
    let slice = SliceSource::new(file, record.range())?;
    let cluster = ClusterSequence::open_in(Arc::new(slice), record.meta_bytes, id, decoded)?;
    checked_cluster(cluster, record)
}

/// Opens the cluster of `record` in `file` from `meta`, its header and directory read already,
/// as a batch of opens reads them together, storing decoded blocks in `decoded`.
pub(crate) fn cluster_meta_in(
    file: Arc<dyn ReadAt>,
    record: &ClusterRecord,
    meta: &[u8],
    id: u64,
    decoded: Arc<DecodedCache>,
) -> Result<ClusterSequence, IndexError> {
    if meta.len() as u64 != record.meta_bytes {
        return Err(IndexError::format("the cluster differs from the manifest"));
    }
    let slice = SliceSource::new(file, record.range())?;
    checked_cluster(
        ClusterSequence::from_meta_in(Arc::new(slice), meta, id, decoded)?,
        record,
    )
}

/// The cluster when its entries and directory bytes are those of `record`.
fn checked_cluster(
    cluster: ClusterSequence,
    record: &ClusterRecord,
) -> Result<ClusterSequence, IndexError> {
    if cluster.entry_count() != record.entries as usize || cluster.meta_bytes() != record.meta_bytes
    {
        return Err(IndexError::format("the cluster differs from the manifest"));
    }
    Ok(cluster)
}

/// Writes the pieces of one chunk at their places into a new file at `path`; gives its size
/// and SHA-256 digest.
fn write_chunk<'a>(
    path: &Path,
    name: String,
    members: impl Iterator<Item = (&'a Piece, &'a Place)> + Clone,
    remove: bool,
) -> Result<FileRecord, IndexError> {
    use std::os::unix::fs::FileExt;
    let file = std::fs::File::create_new(path).at(path)?;
    let mut out = std::io::BufWriter::with_capacity(1 << 20, file);
    let mut digest = Sha256::new();
    let mut buffer = vec![0u8; 1 << 20];
    let mut written = 0u64;
    let mut prefix = None;
    let mut open_files: crate::FastMap<&Path, std::fs::File> = crate::FastMap::default();
    for (piece, range, offset, bases) in regions(members) {
        let padding = &ZERO_BLOCK[..(offset - written) as usize];
        digest.update(padding);
        out.write_all(padding).at(path)?;
        if bases && prefix.is_none() {
            prefix = Some((offset, hex::encode(digest.clone().finalize())));
        }
        let mut left = range.end - range.start;
        if left > 0 {
            if !remove {
                if open_files.len() >= 64 && !open_files.contains_key(piece.path.as_path()) {
                    open_files.clear();
                }
                let source = match open_files.entry(piece.path.as_path()) {
                    hashbrown::hash_map::Entry::Occupied(entry) => entry.into_mut(),
                    hashbrown::hash_map::Entry::Vacant(slot) => {
                        slot.insert(std::fs::File::open(&piece.path).at(&piece.path)?)
                    }
                };
                let mut at = range.start;
                while left > 0 {
                    let length = left.min(buffer.len() as u64) as usize;
                    source
                        .read_exact_at(&mut buffer[..length], at)
                        .at(&piece.path)?;
                    digest.update(&buffer[..length]);
                    out.write_all(&buffer[..length]).at(path)?;
                    at += length as u64;
                    left -= length as u64;
                }
            } else {
                let mut source = std::fs::File::open(&piece.path).at(&piece.path)?;
                if range.start > 0 {
                    source.seek(SeekFrom::Start(range.start)).at(&piece.path)?;
                }
                while left > 0 {
                    let length = left.min(buffer.len() as u64) as usize;
                    source.read_exact(&mut buffer[..length]).at(&piece.path)?;
                    digest.update(&buffer[..length]);
                    out.write_all(&buffer[..length]).at(path)?;
                    left -= length as u64;
                }
            }
        }
        written = offset + (range.end - range.start);
        if remove && bases {
            std::fs::remove_file(&piece.path).at(&piece.path)?;
        }
    }
    let file = (out.into_inner())
        .map_err(|error| error.into_error())
        .at(path)?;
    file.sync_all().at(path)?;
    let (meta_bytes, meta_sha256) = prefix.unwrap_or_default();
    Ok(FileRecord {
        path: name,
        meta_bytes,
        meta_sha256,
        bytes: written,
        sha256: hex::encode(digest.finalize()),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::index::manifest::sha256_range;
    use crate::storage::LocalFile;

    #[test]
    fn chunk_names() {
        assert_eq!(sequence_file_names("a", 1), ["a.jamseq"]);
        assert_eq!(
            sequence_file_names("a", 3),
            ["a.1.jamseq", "a.2.jamseq", "a.3.jamseq"]
        );
    }

    /// Chunks differ by at most one entry, each entry lies in one chunk, and entries keep their
    /// order on 4 KiB boundaries without overlap, whatever the input order.
    #[test]
    fn chunks_balanced() {
        let mut rng = crate::test_support::rng(5);
        for chunks in [1, 2, 3, 7] {
            let sizes: Vec<_> = (0..40)
                .map(|_| (100, rand::RngExt::random_range(&mut rng, 1..2_000_000)))
                .collect();
            let (places, ends) = place_entries(&sizes, chunks).unwrap();
            let largest = sizes.iter().map(|s| s.0 + s.1).max().unwrap() + BLOCK_BYTES;
            let (low, high) = (ends.iter().min().unwrap(), ends.iter().max().unwrap());
            assert!(high - low <= largest, "{chunks}: {ends:?}");
            for (chunk, &chunk_end) in ends.iter().enumerate() {
                let mut meta = 0;
                let mut end = 0;
                for (place, &(header, size)) in places.iter().zip(&sizes) {
                    if place.chunk == chunk {
                        assert_eq!(place.meta_offset, meta);
                        meta += header;
                        assert!(place.offset >= end && place.offset % BLOCK_BYTES == 0);
                        end = place.offset + size;
                    }
                }
                assert!(meta <= BLOCK_BYTES);
                assert_eq!(end, chunk_end);
            }
        }
        let (places, _) =
            place_entries(&[10_000, 30_000, 20_000, 5_000].map(|n| (100, n)), 2).unwrap();
        let chunks: Vec<usize> = places.iter().map(|place| place.chunk).collect();
        assert_eq!(chunks, [1, 0, 1, 0]);
        assert!(place_entries(&[(1, 2); 2], 3).is_err());
        assert!(place_entries(&[(1, 2); 2], 0).is_err());
    }

    #[test]
    fn chunks_written() {
        let directory = tempfile::tempdir().unwrap();
        let sizes = [5_000u64, 100, 9_000].map(|n| (20, n));
        let pieces: Vec<Piece> = (sizes.iter().enumerate())
            .map(|(entry, &(meta, bytes))| {
                let path = directory.path().join(format!("piece{entry}"));
                std::fs::write(&path, vec![entry as u8 + 1; (meta + bytes) as usize]).unwrap();
                Piece {
                    path,
                    meta: 0..meta,
                    bases: meta..meta + bytes,
                }
            })
            .collect();
        let (places, ends) = place_entries(&sizes, 2).unwrap();
        let names = sequence_file_names("x", 2);
        let paths: Vec<PathBuf> = names.iter().map(|n| directory.path().join(n)).collect();
        let records = write_sequence_files(&paths, &names, &pieces, &places, true).unwrap();
        for (chunk, record) in records.iter().enumerate() {
            let file = LocalFile::open(&paths[chunk]).unwrap();
            let digest = sha256_range(&file, 0..ends[chunk]).unwrap();
            assert_eq!((record.bytes, &record.sha256), (ends[chunk], &digest));
            assert_eq!(record.path, names[chunk]);
            assert_eq!(record.meta_bytes, BLOCK_BYTES);
            assert_eq!(
                record.meta_sha256,
                sha256_range(&file, 0..BLOCK_BYTES).unwrap()
            );
        }
        let first = std::fs::read(&paths[places[1].chunk]).unwrap();
        let at = places[1].offset as usize;
        assert_eq!(first[at..at + 100], [2; 100]);
        assert_eq!(first[..20], [1; 20]);
        assert_eq!(first[20..40], [2; 20]);
        assert!(first[40..BLOCK_BYTES as usize].iter().all(|&b| b == 0));
        assert!(pieces.iter().all(|piece| !piece.path.exists()));
    }

    /// Cluster files placed as pieces without metadata lie on 4 KiB boundaries after the packed
    /// metadata, keep their digests, and open from their records to read their entries exactly.
    #[test]
    fn clusters_written() {
        let directory = tempfile::tempdir().unwrap();
        let mut rng = crate::test_support::rng(19);
        let rep = crate::test_support::random_bases(&mut rng, 50_000);
        let mut member = rep.clone();
        member[25_000] = if member[25_000] == b'A' { b'C' } else { b'A' };
        let alone = crate::test_support::random_bases(&mut rng, 9_000);
        let seeder = Seeder::new(crate::seeds::SeedScheme::default()).unwrap();
        let options = DeltaOptions::default();
        let rep_contigs = [(&b"rep"[..], &rep[..])];
        let member_contigs = [(&b"member"[..], &member[..])];
        let members = [&member_contigs[..], &member_contigs[..]];
        let mut records = Vec::new();
        let mut pieces = Vec::new();
        for (index, (rep, members)) in [(&rep_contigs[..], &members[..]), (&rep_contigs, &[])]
            .into_iter()
            .enumerate()
        {
            let path = directory.path().join(format!("cluster{index}"));
            let record = write_cluster(&path, rep, members, &seeder, &options).unwrap();
            pieces.push(Piece {
                path,
                meta: 0..0,
                bases: 0..record.bytes,
            });
            records.push(record);
        }
        let packed = directory.path().join("alone");
        let mut writer = crate::index::packed::PackedWriter::new();
        writer.add_contig(b"alone", &alone).unwrap();
        let written = writer.finish().unwrap();
        std::fs::write(&packed, written.parts().concat()).unwrap();
        let meta = written.meta.len() as u64;
        let size = std::fs::metadata(&packed).unwrap().len();
        pieces.insert(
            1,
            Piece {
                path: packed,
                meta: 0..meta,
                bases: meta..size,
            },
        );
        let sizes: Vec<_> = pieces.iter().map(Piece::sizes).collect();
        let (places, _) = place_entries(&sizes, 1).unwrap();
        let names = sequence_file_names("x", 1);
        let paths = [directory.path().join(&names[0])];
        let file = write_sequence_files(&paths, &names, &pieces, &places, true).unwrap();
        let source: Arc<dyn ReadAt> = Arc::new(LocalFile::open(&paths[0]).unwrap());
        assert_eq!(file[0].meta_bytes, BLOCK_BYTES);
        assert_eq!(places[1].meta_offset, 0);
        let mut out = Vec::new();
        for (record, place) in records.iter_mut().zip([places[0], places[2]]) {
            record.offset = place.offset;
            assert!(record.offset >= file[0].meta_bytes && record.offset % BLOCK_BYTES == 0);
            let digest = sha256_range(source.as_ref(), record.range()).unwrap();
            assert_eq!(digest, record.sha256);
            let cluster = open_cluster(source.clone(), record).unwrap();
            cluster.read(0, 0, 0..50_000, &mut out).unwrap();
            assert!(out == rep);
        }
        assert_eq!(records[0].entries, 3);
        let first = open_cluster(source.clone(), &records[0]).unwrap();
        first.read(2, 0, 0..50_000, &mut out).unwrap();
        assert!(out == member);
        // The representative and the members cost about one copy of the representative.
        assert!(records[0].bytes < 50_000 / 4 + 1_024, "{:?}", records[0]);
        let mut wrong = records[1].clone();
        wrong.entries = 2;
        assert!(open_cluster(source, &wrong).is_err());
    }
}
