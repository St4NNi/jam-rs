//! The manifest at the end of the seeds file of a shard (postcard): parameters, entries, where
//! each packed sequence lies, and the size and SHA-256 digest of every sequence file.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::IndexError;
use super::order::{EntryOrder, OrderPlan};
use super::packed::BLOCK_BYTES;
use super::seed_file::{
    EXACT_REVERSIBLE, FILTER_BITS, HEADER_BYTES, PAGE_BITS, SPLIT_BLOOM, check_parameters,
    header_manifest, header_sections,
};
use super::seed_file::{Metadata, add_chunks};
use super::{MAX_BUCKET_BITS, MIN_BUCKET_BITS};
use crate::seeds::{KeyWidths, SeedScheme};
use crate::storage::{ReadAt, ReadCost};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::ops::Range;
/// The format version that this code reads and writes.
pub(crate) const FORMAT_VERSION: u32 = 3;

/// The parameters of a shard.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Parameters {
    /// How seeds are chosen: k, w, the entropy limit and the rank gate.
    pub scheme: SeedScheme,
    /// Bases per bin, as a power of two.
    pub bin_bits: u8,
    /// Sketch buckets, as a power of two; the build chooses them from the shard size.
    pub bucket_bits: u8,
    /// Bytes per sketch or color page, as a power of two.
    pub page_bits: u8,
    /// Bytes per locator page, as a power of two.
    pub locator_page_bits: u8,
    /// How seed keys are built from k-mers (`EXACT_REVERSIBLE`).
    pub key_kind: u8,
    /// The kind of the overflow filter (`SPLIT_BLOOM`).
    pub filter_kind: u8,
    /// Bits of the overflow filter per overflow seed (`FILTER_BITS`).
    pub filter_bits: u8,
    /// How the build orders the entries.
    pub order: EntryOrder,
}

impl Default for Parameters {
    fn default() -> Self {
        Self {
            scheme: SeedScheme::default(),
            bin_bits: 14,
            bucket_bits: 24,
            page_bits: 12,
            locator_page_bits: 14,
            key_kind: EXACT_REVERSIBLE,
            filter_kind: SPLIT_BLOOM,
            filter_bits: FILTER_BITS,
            order: EntryOrder::default(),
        }
    }
}

impl Parameters {
    pub(crate) const BIN_BITS_RANGE: std::ops::RangeInclusive<i64> = 4..=20;

    /// Checks that every value lies in its range.
    pub fn validate(&self) -> Result<(), IndexError> {
        self.scheme.validate()?;
        if !Self::BIN_BITS_RANGE.contains(&i64::from(self.bin_bits)) {
            return Err(IndexError::Input(format!(
                "bin bits must be {} to {}",
                Self::BIN_BITS_RANGE.start(),
                Self::BIN_BITS_RANGE.end()
            )));
        }
        if !(MIN_BUCKET_BITS..=MAX_BUCKET_BITS).contains(&self.bucket_bits) {
            return Err(IndexError::Input(format!(
                "bucket bits must be {MIN_BUCKET_BITS} to {MAX_BUCKET_BITS}"
            )));
        }
        if !PAGE_BITS.contains(&u32::from(self.page_bits))
            || !PAGE_BITS.contains(&u32::from(self.locator_page_bits))
        {
            return Err(IndexError::Input("pages must be 64 bytes to 64 KiB".into()));
        }
        let encoding = (self.key_kind, self.filter_kind, self.filter_bits);
        if encoding != (EXACT_REVERSIBLE, SPLIT_BLOOM, FILTER_BITS) {
            return Err(IndexError::Input("unknown key or filter encoding".into()));
        }
        Ok(())
    }

    /// The bits of the stored keys of each tier, as the seed scheme gives them.
    pub fn key_widths(&self) -> KeyWidths {
        self.scheme.tier_widths()
    }
}

/// A sequence file with its size and digest.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct FileRecord {
    /// Path relative to the shard directory.
    pub path: String,
    /// Aligned size and digest of the metadata prefix.
    pub meta_bytes: u64,
    pub meta_sha256: String,
    /// Size in bytes.
    pub bytes: u64,
    /// SHA-256 digest, lower case hex.
    pub sha256: String,
}

/// One entry of a shard.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct EntryRecord {
    /// Entry name, unique in the shard.
    pub name: String,
    /// Contigs of the entry.
    pub contigs: u64,
    /// Bases of all contigs.
    pub bases: u64,
    /// Bases of the shortest contig of the entry (0 when the entry has no contigs).
    pub shortest_contig: u64,
    /// Seed locations of the entry: its distinct pairs of seed and seed location.
    pub seed_locations: u64,
    /// Where the packed sequence lies; none in a shard built with the sketch part only or for an
    /// entry stored in a cluster.
    pub sequence: Option<SequenceRecord>,
    /// The cluster that stores the entry, if one does.
    pub cluster: Option<ClusterRef>,
    /// Where a sample lies whose contigs are partly in slot packs, if it is one.
    pub mixed: Option<Box<MixedRecord>>,
}

impl EntryRecord {
    /// The packed sequence of a standalone entry or the own region of a mixed sample.
    pub(crate) fn stored(&self) -> Option<&SequenceRecord> {
        (self.sequence.as_ref()).or(self.mixed.as_ref().map(|mixed| &mixed.sequence))
    }

    pub(crate) fn stored_mut(&mut self) -> Option<&mut SequenceRecord> {
        match (&mut self.sequence, &mut self.mixed) {
            (Some(sequence), _) => Some(sequence),
            (None, Some(mixed)) => Some(&mut mixed.sequence),
            (None, None) => None,
        }
    }
}

/// A sample whose contigs lie partly in slot packs that it shares with other samples. Its own
/// region is a packed sequence of its input contig table and names whose frames hold only its
/// other contigs, followed by its placement map.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct MixedRecord {
    pub sequence: SequenceRecord,
    /// Bases of its own frames.
    pub local_bases: u64,
    /// Contigs that slot packs hold.
    pub clustered: u64,
    /// The cluster of each pack that its placement map names, by the pack's place there.
    pub packs: Vec<u32>,
}

impl MixedRecord {
    /// Bytes of its placement map at the end of its own region.
    pub(crate) fn placement_bytes(&self, contigs: u64) -> u64 {
        super::placement::Placement::size(contigs, self.clustered)
    }
}

/// An entry stored in a cluster: the cluster, by its place in the manifest, and the entry there.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct ClusterRef {
    pub cluster: u32,
    /// The entry in the cluster, the representative 0.
    pub local: u32,
}

/// Where a cluster lies: one split-tile reference-delta file in a sequence file.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct ClusterRecord {
    /// The sequence file, by its place in the list of sequence files.
    pub file: usize,
    /// First byte, on a 4 KiB boundary.
    pub offset: u64,
    pub bytes: u64,
    /// Bytes of the header and directory at its start.
    pub meta_bytes: u64,
    /// Entries of the cluster, the representative first.
    pub entries: u32,
    /// SHA-256 of its bytes, lower case hex.
    pub sha256: String,
}

impl ClusterRecord {
    /// The bytes of the cluster in the sequence file.
    pub fn range(&self) -> Range<u64> {
        self.offset..self.offset + self.bytes
    }
}

/// Where the packed sequence of an entry lies.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct SequenceRecord {
    /// The sequence file, by its place in the list of sequence files.
    pub file: usize,
    /// Exact metadata record in the file prefix.
    pub meta_offset: u64,
    pub meta_bytes: u64,
    /// First base frame, on a 4 KiB boundary.
    pub offset: u64,
    /// Bytes of the base frames and any trailing names.
    pub bytes: u64,
    /// Bytes of the block-indexed contig table stored after the name-block ends.
    pub table_bytes: u64,
    /// SHA-256 of the metadata followed by the base slice, lower case hex.
    pub sha256: String,
}

impl SequenceRecord {
    pub fn meta_range(&self) -> Range<u64> {
        self.meta_offset..self.meta_offset + self.meta_bytes
    }

    /// The base frames and any trailing names in the sequence file.
    pub fn range(&self) -> Range<u64> {
        self.offset..self.offset + self.bytes
    }
}

/// The manifest of a shard.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Manifest {
    /// Format version of the shard files.
    pub format_version: u32,
    /// Parameters of the shard.
    pub parameters: Parameters,
    /// Entries in entry id order.
    pub entries: Vec<EntryRecord>,
    /// The sequence files that hold the packed sequences.
    pub sequence_files: Vec<FileRecord>,
    /// SHA-256 digest of the seeds: the bytes of the seeds file from its header to the manifest.
    pub seeds_sha256: String,
    /// The bytes of the sketch part in the seeds file.
    pub sketch_part: Range<u64>,
    /// The bytes of the locator part in the seeds file, if it has one.
    pub locator_part: Option<Range<u64>>,
    /// Stored seeds of the seeds file: distinct seed keys.
    pub stored_seeds: u64,
    /// Distinct color sets of the seeds file.
    pub color_sets: u64,
    /// Seed locations of all entries.
    pub seed_locations: u64,
    /// The input order and clusters of the entries, which are in their physical order; none when
    /// they keep the input order, each entry its own cluster.
    pub order: Option<OrderPlan>,
    /// The clusters that store entries in the sequence files.
    pub clusters: Vec<ClusterRecord>,
}

impl Manifest {
    /// Parses and checks the bytes of a manifest.
    pub fn parse(bytes: &[u8]) -> Result<Self, IndexError> {
        let mut manifest: Self = postcard::from_bytes(bytes)
            .map_err(|error| IndexError::format(format!("manifest: {error}")))?;
        if manifest.format_version != FORMAT_VERSION {
            return Err(IndexError::format(format!(
                "manifest format version {} is not {FORMAT_VERSION}",
                manifest.format_version
            )));
        }
        manifest.parameters.validate()?;
        check_names(manifest.entries.iter().map(|entry| entry.name.as_str()))?;
        if let Some(plan) = &mut manifest.order {
            plan.restore(manifest.entries.len())?;
        }
        let files = &manifest.sequence_files;
        let placed = |sequence: &SequenceRecord| {
            (files.get(sequence.file)).is_some_and(|file| {
                sequence.offset.is_multiple_of(BLOCK_BYTES)
                    && sequence.offset >= file.meta_bytes
                    && sequence.meta_bytes >= super::packed::HEADER_BYTES
                    && sequence
                        .meta_offset
                        .checked_add(sequence.meta_bytes)
                        .is_some_and(|end| end <= file.meta_bytes)
                    && (sequence.offset.checked_add(sequence.bytes))
                        .is_some_and(|e| e <= file.bytes)
            })
        };
        let plain = |file: &FileRecord| {
            !file.path.is_empty()
                && !file.path.starts_with('/')
                && file.meta_bytes.is_multiple_of(BLOCK_BYTES)
                && file.meta_bytes <= file.bytes
        };
        let entries = manifest.entries.iter();
        if !files.iter().all(plain) || !entries.filter_map(EntryRecord::stored).all(placed) {
            return Err(IndexError::format("manifest sequence files"));
        }
        let clusters = &manifest.clusters;
        let stored = |cluster: &ClusterRecord| {
            (files.get(cluster.file)).is_some_and(|file| {
                cluster.offset.is_multiple_of(BLOCK_BYTES)
                    && cluster.offset >= file.meta_bytes
                    && cluster.meta_bytes <= cluster.bytes
                    && (cluster.offset.checked_add(cluster.bytes)).is_some_and(|e| e <= file.bytes)
            })
        };
        let member = |entry: &EntryRecord| match (entry.cluster, &entry.mixed) {
            (Some(at), None) => {
                let cluster = clusters.get(at.cluster as usize);
                entry.sequence.is_none() && cluster.is_some_and(|c| at.local < c.entries)
            }
            (None, Some(mixed)) => {
                let packs = &mixed.packs;
                let room = mixed.placement_bytes(entry.contigs) <= mixed.sequence.bytes;
                entry.sequence.is_none()
                    && room
                    && mixed.local_bases <= entry.bases
                    && mixed.clustered <= entry.contigs
                    && packs.len() <= super::placement::MAX_PACKS
                    && packs.iter().all(|&pack| (pack as usize) < clusters.len())
            }
            (None, None) => true,
            (Some(_), Some(_)) => false,
        };
        if !clusters.iter().all(stored) || !manifest.entries.iter().all(member) {
            return Err(IndexError::format("manifest clusters"));
        }
        Ok(manifest)
    }

    /// The bytes of the manifest.
    pub fn to_bytes(&self) -> Result<Vec<u8>, IndexError> {
        postcard::to_allocvec(self)
            .map_err(|error| IndexError::format(format!("manifest: {error}")))
    }

    /// Reads the manifest at the end of the seeds file `source`, checks it, and gives the
    /// SHA-256 digest of its bytes, which names the shard, and the size of the seeds file.
    pub fn read_from(source: &dyn ReadAt) -> Result<(Self, String, u64), IndexError> {
        let mut header = [0u8; HEADER_BYTES as usize];
        Self::read_head(source, &mut header, None)
    }

    pub(crate) fn read_head(
        source: &dyn ReadAt,
        header: &mut [u8; HEADER_BYTES as usize],
        metadata: Option<&mut Option<Metadata>>,
    ) -> Result<(Self, String, u64), IndexError> {
        source.read_exact_at(0, header)?;
        header_sections(header)?;
        let (range, crc) = header_manifest(header);
        let length = usize::try_from(range.end - range.start)
            .map_err(|_| IndexError::format("seeds file manifest"))?;
        let mut bytes = vec![0u8; length];
        if let Some(slot) = metadata {
            *slot = Some(Metadata::load(source, header, &mut bytes)?);
        } else if source.read_cost() == ReadCost::Request
            && length as u64 > ReadCost::Request.part_bytes()
        {
            let mut reads = Vec::new();
            add_chunks(&mut reads, range.start, &mut bytes);
            source.read_ranges_at(&mut reads)?;
        } else {
            source.read_exact_at(range.start, &mut bytes)?;
        }
        if length == 0 || crc32fast::hash(&bytes) != crc {
            return Err(IndexError::Checksum("seeds file manifest".into()));
        }
        let manifest = Self::parse(&bytes)?;
        check_parameters(header, &manifest.parameters)?;
        Ok((manifest, sha256_hex(&[&bytes]), range.end))
    }
}

/// Target at most 256 keys per bucket on average within the supported range.
/// The remaining key bits distinguish every key in the bucket.
pub(crate) fn choose_bucket_bits(seeds: u64) -> u8 {
    (MIN_BUCKET_BITS..MAX_BUCKET_BITS)
        .find(|bits| seeds <= 256 << bits)
        .unwrap_or(MAX_BUCKET_BITS)
}

/// Checks that entry names are valid file names and distinct.
pub(crate) fn check_names<'a>(names: impl Iterator<Item = &'a str>) -> Result<(), IndexError> {
    let mut seen = crate::RandomSet::new();
    for name in names {
        let valid = !name.is_empty()
            && name != "."
            && name != ".."
            && !name
                .bytes()
                .any(|byte| matches!(byte, b'/' | b'\\' | 0) || byte.is_ascii_whitespace());
        if !valid {
            return Err(IndexError::Input(format!(
                "{name:?} is not a valid entry name: it must not be empty or hold a slash or white space"
            )));
        }
        if !seen.insert(name) {
            return Err(IndexError::Input(format!(
                "the entry name {name} is used twice"
            )));
        }
    }
    Ok(())
}

/// The SHA-256 digest of `parts` one after the other, lower case hex.
pub(crate) fn sha256_hex(parts: &[&[u8]]) -> String {
    let mut digest = Sha256::new();
    for part in parts {
        digest.update(part);
    }
    hex::encode(digest.finalize())
}

/// Checks a file read from `source` against its record, for files that may not be local.
#[cfg(test)]
pub(crate) fn verify_source(source: &dyn ReadAt, record: &FileRecord) -> Result<(), IndexError> {
    let size = source.size();
    if size != record.bytes || sha256_range(source, 0..size)? != record.sha256 {
        return Err(IndexError::Checksum(format!(
            "{} differs from its manifest record",
            record.path
        )));
    }
    Ok(())
}

/// The SHA-256 digest of the bytes `range` of `source`, lower case hex.
pub(crate) fn sha256_range(source: &dyn ReadAt, range: Range<u64>) -> Result<String, IndexError> {
    sha256_ranges(source, [range])
}

pub(super) fn sha256_ranges(
    source: &dyn ReadAt,
    ranges: impl IntoIterator<Item = Range<u64>>,
) -> Result<String, IndexError> {
    let mut digest = Sha256::new();
    let mut buffer = vec![0u8; 1 << 20];
    for range in ranges {
        let mut offset = range.start;
        while offset < range.end {
            let length = (range.end - offset).min(buffer.len() as u64) as usize;
            source.read_exact_at(offset, &mut buffer[..length])?;
            digest.update(&buffer[..length]);
            offset += length as u64;
        }
    }
    Ok(hex::encode(digest.finalize()))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::index::SeedFile;
    use crate::index::seed_file::{GATE_RANKS_AT, HEADER_CRC_AT};
    use crate::seeds::DEFAULT_GATE;
    use crate::test_support::{gated_shard, random_bases, rng};
    use std::sync::Arc;

    fn file(path: &str) -> FileRecord {
        FileRecord {
            path: path.into(),
            meta_bytes: 0,
            meta_sha256: String::new(),
            bytes: 3,
            sha256: sha256_hex(&[b"abc"]),
        }
    }

    #[test]
    fn manifest_round_trip() {
        let sequence = SequenceRecord {
            file: 0,
            meta_offset: 0,
            meta_bytes: 100,
            offset: 4096,
            bytes: 3,
            table_bytes: 0,
            sha256: sha256_hex(&[b"abc"]),
        };
        let mut manifest = Manifest {
            format_version: FORMAT_VERSION,
            parameters: Parameters {
                scheme: SeedScheme {
                    min_entropy: 1.1,
                    gate_ranks: 640,
                    ..SeedScheme::default()
                },
                ..Parameters::default()
            },
            entries: vec![EntryRecord {
                name: "entry_1".into(),
                contigs: 2,
                bases: 1000,
                shortest_contig: 400,
                seed_locations: 90,
                sequence: Some(sequence),
                cluster: None,
                mixed: None,
            }],
            sequence_files: vec![FileRecord {
                meta_bytes: 4096,
                bytes: 4099,
                ..file("x.jamseq")
            }],
            seeds_sha256: sha256_hex(&[b""]),
            sketch_part: 4096..8192,
            locator_part: None,
            stored_seeds: 10,
            color_sets: 1,
            seed_locations: 11,
            order: Some(OrderPlan::identity(1)),
            clusters: Vec::new(),
        };
        let bytes = manifest.to_bytes().unwrap();
        assert_eq!(Manifest::parse(&bytes).unwrap(), manifest);
        // A plan must cover the entries exactly.
        let mut wrong = manifest.clone();
        wrong.order = Some(OrderPlan::identity(2));
        assert!(Manifest::parse(&wrong.to_bytes().unwrap()).is_err());
        assert_eq!(Parameters::default().bin_bits, 14);
        assert!(bytes.len() < serde_json::to_vec(&manifest).unwrap().len());
        let record = file("abc");
        assert_eq!(
            record.sha256,
            "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
        );
        verify_source(&b"abc".to_vec(), &record).unwrap();
        assert!(verify_source(&b"abd".to_vec(), &record).is_err());
        // An entry must lie within its file, on a 4 KiB boundary.
        manifest.sequence_files[0].bytes = 4098;
        assert!(Manifest::parse(&manifest.to_bytes().unwrap()).is_err());
        manifest.sequence_files[0].bytes = 8192;
        manifest.entries[0].sequence.as_mut().unwrap().offset = 100;
        assert!(Manifest::parse(&manifest.to_bytes().unwrap()).is_err());
        manifest.entries[0].sequence.as_mut().unwrap().offset = 4096;
        for offset in [4090, u64::MAX] {
            manifest.entries[0].sequence.as_mut().unwrap().meta_offset = offset;
            assert!(Manifest::parse(&manifest.to_bytes().unwrap()).is_err());
        }
        manifest.entries[0].sequence.as_mut().unwrap().meta_offset = 0;
        // An entry lies in a cluster within its file, on a 4 KiB boundary, or in a packed file.
        let mut clustered = manifest.clone();
        clustered.sequence_files[0].bytes = 16_384;
        clustered.clusters.push(ClusterRecord {
            file: 0,
            offset: 8_192,
            bytes: 8_192,
            meta_bytes: 100,
            entries: 2,
            sha256: sha256_hex(&[b""]),
        });
        let member = ClusterRef {
            cluster: 0,
            local: 1,
        };
        clustered.entries[0].cluster = Some(member);
        assert!(Manifest::parse(&clustered.to_bytes().unwrap()).is_err());
        clustered.entries[0].sequence = None;
        assert_eq!(
            Manifest::parse(&clustered.to_bytes().unwrap()).unwrap(),
            clustered
        );
        for wrong in [(0, 2, 8_192), (1, 1, 8_192), (0, 1, 4_000), (0, 1, 12_288)] {
            let mut damaged = clustered.clone();
            let (cluster, local, offset) = wrong;
            damaged.entries[0].cluster = Some(ClusterRef { cluster, local });
            damaged.clusters[0].offset = offset;
            assert!(Manifest::parse(&damaged.to_bytes().unwrap()).is_err());
        }
        // Unknown key and filter encodings are refused.
        assert!(Manifest::parse(&manifest.to_bytes().unwrap()).is_ok());
        let parameters = manifest.parameters;
        for (key_kind, filter_kind, filter_bits) in [(1, 1, 14), (2, 0, 14), (2, 1, 13)] {
            manifest.parameters = Parameters {
                key_kind,
                filter_kind,
                filter_bits,
                ..parameters
            };
            assert!(Manifest::parse(&manifest.to_bytes().unwrap()).is_err());
        }
    }

    /// Files of an older magic, or whose header encodings differ from the manifest, are refused.
    #[test]
    fn rejects_old_magic() {
        let directory = tempfile::tempdir().unwrap();
        let entries = [vec![random_bases(&mut rng(5), 5_000)]];
        gated_shard(directory.path(), &entries);
        let bytes = std::fs::read(directory.path().join("shard.jam")).unwrap();
        let header_crc = |bytes: &mut Vec<u8>| {
            let crc = crc32fast::hash(&bytes[..HEADER_CRC_AT]);
            bytes[HEADER_CRC_AT..HEADER_BYTES as usize].copy_from_slice(&crc.to_le_bytes());
        };
        let (manifest, _, _) = Manifest::read_from(&bytes).unwrap();
        assert_eq!(manifest.parameters.scheme.gate_ranks, DEFAULT_GATE);
        let mut old = bytes.clone();
        old[..16].copy_from_slice(b"jam seeds\0\0\0\0\0\0\0");
        header_crc(&mut old);
        assert!(Manifest::read_from(&old).is_err());
        assert!(SeedFile::open(Arc::new(old)).is_err());
        // Another gate is a valid header that no longer fits the manifest.
        let mut other = bytes.clone();
        other[GATE_RANKS_AT..GATE_RANKS_AT + 2].copy_from_slice(&512u16.to_le_bytes());
        header_crc(&mut other);
        assert!(Manifest::read_from(&other).is_err());
        let file = SeedFile::open(Arc::new(other)).unwrap();
        assert!(check_parameters(file.header(), &manifest.parameters).is_err());
    }

    #[test]
    fn remote_metadata_batch() {
        use crate::index::seed_file::MANIFEST_AT;
        use std::sync::atomic::{AtomicUsize, Ordering};

        struct Remote(Vec<u8>, AtomicUsize);

        impl ReadAt for Remote {
            fn read_exact_at(&self, offset: u64, buffer: &mut [u8]) -> std::io::Result<()> {
                assert_eq!((offset, buffer.len() as u64), (0, HEADER_BYTES));
                assert_eq!(self.1.fetch_add(1, Ordering::Relaxed), 0);
                self.0.read_exact_at(offset, buffer)
            }
            fn size(&self) -> u64 {
                self.0.size()
            }
            fn read_cost(&self) -> ReadCost {
                ReadCost::Request
            }
            fn read_ranges_at(&self, ranges: &mut [(u64, &mut [u8])]) -> std::io::Result<()> {
                assert_eq!(self.1.fetch_add(1, Ordering::Relaxed), 1);
                assert!(ranges.len() >= 4);
                assert!(
                    ranges
                        .iter()
                        .all(|(at, bytes)| *at > 0 && bytes.len() <= 4 << 20)
                );
                self.0.read_ranges_at(ranges)
            }
        }

        let directory = tempfile::tempdir().unwrap();
        let shard = gated_shard(directory.path(), &[vec![random_bases(&mut rng(2), 20_000)]]);
        let mut bytes = std::fs::read(directory.path().join("shard.jam")).unwrap();
        let mut manifest = shard.manifest().clone();
        manifest.entries[0].name = "a".repeat(4 << 20);
        let encoded = manifest.to_bytes().unwrap();
        let start = shard.seed_file().manifest_range().start as usize;
        bytes.truncate(start);
        bytes.extend_from_slice(&encoded);
        bytes[MANIFEST_AT + 8..MANIFEST_AT + 16]
            .copy_from_slice(&(encoded.len() as u64).to_le_bytes());
        bytes[MANIFEST_AT + 16..MANIFEST_AT + 20]
            .copy_from_slice(&crc32fast::hash(&encoded).to_le_bytes());
        let crc = crc32fast::hash(&bytes[..HEADER_CRC_AT]);
        bytes[HEADER_CRC_AT..HEADER_BYTES as usize].copy_from_slice(&crc.to_le_bytes());
        let open = |bytes| {
            let source = Arc::new(Remote(bytes, AtomicUsize::new(0)));
            let mut header = [0; HEADER_BYTES as usize];
            let mut metadata = None;
            let (read, _, _) =
                Manifest::read_head(source.as_ref(), &mut header, Some(&mut metadata))?;
            assert!(read == manifest);
            SeedFile::open_header(source, header, metadata)
        };
        let file = open(bytes.clone()).unwrap();
        let (sections, _) = header_sections(file.header()).unwrap();
        for range in [
            &sections[2],
            &sections[5],
            &sections[8],
            &file.manifest_range(),
        ] {
            if !range.is_empty() {
                let mut damaged = bytes.clone();
                damaged[range.end as usize - 1] ^= 1;
                assert!(matches!(open(damaged), Err(IndexError::Checksum(_))));
            }
        }
    }

    #[test]
    fn names_parameters_checked() {
        assert!(check_names(["a", "b"].into_iter()).is_ok());
        for bad in [&["a", "a"][..], &[""], &["a b"], &["a/b"], &[".."]] {
            assert!(check_names(bad.iter().copied()).is_err(), "{bad:?}");
        }
        let parameters = Parameters::default();
        assert!(parameters.validate().is_ok());
        assert_eq!(choose_bucket_bits(0), 8);
        assert_eq!(choose_bucket_bits(256 << 8), 8);
        assert_eq!(choose_bucket_bits((256 << 8) + 1), 9);
        assert_eq!(choose_bucket_bits(17_000_000_000), 26);
        assert_eq!(choose_bucket_bits(u64::MAX), 28);
        for bad in [
            Parameters {
                bin_bits: 3,
                ..parameters
            },
            Parameters {
                bucket_bits: 29,
                ..parameters
            },
            Parameters {
                locator_page_bits: 5,
                ..parameters
            },
            Parameters {
                page_bits: 17,
                ..parameters
            },
            Parameters {
                scheme: SeedScheme {
                    k: 33,
                    ..parameters.scheme
                },
                ..parameters
            },
            Parameters {
                scheme: SeedScheme {
                    gate_ranks: 0,
                    ..parameters.scheme
                },
                ..parameters
            },
            Parameters {
                filter_bits: 15,
                ..parameters
            },
        ] {
            assert!(bad.validate().is_err());
        }
    }
}
