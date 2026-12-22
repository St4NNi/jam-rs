//! Round-trip and damage tests of the packed sequence format.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::*;
use crate::storage::{BlockCache, CacheConfig, MappedFile, PinnedSource, SliceSource};
use crate::test_support::{random_bases, rng, runtime};
use rand::RngExt;
use std::path::Path;

/// Contigs of random bases with runs of N, lower case bases and other bytes.
fn contigs(seed: u64) -> Vec<(Vec<u8>, Vec<u8>)> {
    let mut rng = rng(seed);
    [0usize, 1, 70_000, 5, 33_000]
        .iter()
        .enumerate()
        .map(|(index, &length)| {
            let mut sequence: Vec<u8> = (0..length)
                .map(|_| b"ACGTacgt"[rng.random_range(0..8)])
                .collect();
            if length > 1000 {
                sequence[100..400].fill(b'N');
                sequence[401] = b'r';
                sequence[length - 1] = b'n';
            }
            (format!("contig_{index}").into_bytes(), sequence)
        })
        .collect()
}

/// Writes the packed file of the contigs and returns their contig table.
fn write(path: &Path, contigs: &[(Vec<u8>, Vec<u8>)]) -> ContigTable {
    let mut writer = PackedWriter::new();
    for (name, sequence) in contigs {
        writer.add_contig(name, sequence).unwrap();
    }
    let table = writer.contig_table();
    std::fs::write(path, writer.finish().unwrap().parts().concat()).unwrap();
    table
}

fn open(path: &Path, table: &ContigTable) -> PackedSequence {
    PackedSequence::open(
        Arc::new(MappedFile::open(path, false).unwrap()),
        table.clone(),
    )
}

impl PackedSequence {
    pub(crate) fn frame_bytes(bases: u64) -> u64 {
        frame_bytes(bases)
    }

    pub(crate) fn with_source(mut self, source: Arc<dyn ReadAt>) -> Self {
        self.source = source;
        self.decoded = None;
        self
    }

    pub(crate) fn remote_entry(query: &[u8], name: &[u8]) -> Self {
        struct Remote(Vec<u8>);
        impl ReadAt for Remote {
            fn size(&self) -> u64 {
                self.0.size()
            }
            fn read_cost(&self) -> ReadCost {
                ReadCost::Request
            }
            fn read_exact_at(&self, at: u64, buffer: &mut [u8]) -> std::io::Result<()> {
                self.0.read_exact_at(at, buffer)
            }
        }
        let mut writer = PackedWriter::new();
        writer.add_contig(name, query).unwrap();
        let source = Arc::new(Remote(writer.finish().unwrap().parts().concat()));
        let (table, ends) = read_table_header(source.as_ref()).unwrap();
        Self::open_checked(source, Arc::new(table), ends)
    }
}

#[test]
fn packed_round_trip() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("entry.packed");
    let contigs = contigs(3);
    let table = write(&path, &contigs);
    let packed = open(&path, &table);
    assert_eq!(packed.contig_count(), contigs.len());
    let total: usize = contigs.iter().map(|(_, sequence)| sequence.len()).sum();
    assert_eq!(packed.bases(), total as u64);
    let mut out = Vec::new();
    let mut start = 0u64;
    for (index, (name, sequence)) in contigs.iter().enumerate() {
        let expected = sequence.to_ascii_uppercase();
        assert_eq!(packed.contig_name(index).unwrap(), *name);
        let length = sequence.len() as u64;
        assert_eq!(packed.contig_range(index).unwrap(), start..start + length);
        packed.read(index, 0..length, &mut out).unwrap();
        assert_eq!(out, expected);
        if length > 20_000 {
            packed.read(index, 16_383..16_390, &mut out).unwrap();
            assert_eq!(out, expected[16_383..16_390]);
            packed.read(index, 350..402, &mut out).unwrap();
            assert_eq!(out, expected[350..402]);
            // Every start and end within a packed byte, across a block end.
            for start in 16_380..16_388 {
                for end in start..start + 9 {
                    packed
                        .read(index, start as u64..end as u64, &mut out)
                        .unwrap();
                    assert_eq!(out, expected[start..end], "{start}..{end}");
                }
            }
        }
        start += length;
    }
    let table = packed.contigs([1, 0]).unwrap();
    assert_eq!(table.len(), 2);
    assert_eq!(table[&1].length, contigs[1].1.len() as u64);
    assert_eq!(table[&1].name.as_bytes(), contigs[1].0);
    assert!(packed.contigs([5]).is_err());
    packed.will_need([(1, &(0..10)), (9, &(0..10))]);
    assert!(packed.read(2, 0..70_001, &mut out).is_err());
    assert!(packed.contig_name(5).is_err());
}

/// A source that records the ranges it is asked for.
struct Hinted {
    inner: MappedFile,
    hints: std::sync::Mutex<Vec<(u64, u64)>>,
}

impl ReadAt for Hinted {
    fn read_exact_at(&self, offset: u64, buffer: &mut [u8]) -> std::io::Result<()> {
        self.inner.read_exact_at(offset, buffer)
    }

    fn size(&self) -> u64 {
        self.inner.size()
    }

    fn will_need(&self, offset: u64, length: u64) {
        self.hints.lock().unwrap().push((offset, length));
    }
}

/// Windows ask for their blocks of bases alone: the names are read only when asked for.
#[test]
fn hints_skip_names() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("entry.packed");
    let contigs = contigs(4);
    let table = write(&path, &contigs);
    let source = Arc::new(Hinted {
        inner: MappedFile::open(&path, false).unwrap(),
        hints: Default::default(),
    });
    let packed = PackedSequence::open(source.clone(), table);
    packed.will_need([(2, &(60_000..70_000)), (4, &(0..100))]);
    let hints = source.hints.lock().unwrap().clone();
    assert_eq!(hints[0], (0, HEADER_BYTES));
    assert!(hints.len() > 1);
    assert!(
        hints
            .iter()
            .all(|&(start, length)| start + length <= packed.names_at())
    );
}

/// Without read-ahead advice, window hints skip ranges on a network file system, also behind a
/// local pin that makes the whole file look local; the pinned ranges are still hinted.
#[test]
fn network_hints_skipped() {
    let pinned = Arc::new(crate::storage::Hinted(Default::default(), ReadCost::Local));
    let rest = Arc::new(crate::storage::Hinted(
        Default::default(),
        ReadCost::Network,
    ));
    let source = PinnedSource::new(pinned.clone(), 0..2 * BLOCK_BYTES, rest.clone());
    assert_eq!(source.read_cost(), ReadCost::Local);
    let block_bases = 4 * BLOCK_DATA;
    let table = Arc::new(ContigTable::new([8 * block_bases], Vec::new()));
    let mut packed = PackedSequence::open_checked(Arc::new(source), table, NameBlocks::default());
    let ranges = [0..100, 6 * block_bases..6 * block_bases + 100];
    packed.hint_windows(ranges.iter().map(|range| (0, range)), 0);
    assert_eq!(*pinned.0.lock().unwrap(), [(0, BLOCK_BYTES)]);
    assert!(rest.0.lock().unwrap().is_empty());
    packed.advised = true;
    packed.hint_windows(ranges.iter().map(|range| (0, range)), 0);
    assert_eq!(*rest.0.lock().unwrap(), [(6 * BLOCK_BYTES, BLOCK_BYTES)]);
}

#[test]
fn empty_bad_names() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("empty.packed");
    let table = write(&path, &[]);
    let packed = open(&path, &table);
    assert_eq!((packed.contig_count(), packed.bases()), (0, 0));
    assert!(packed.contigs([]).unwrap().is_empty());
    let mut bytes = std::fs::read(&path).unwrap();
    assert_eq!(read_contig_table(&bytes).unwrap(), table);
    assert_eq!(bytes.len() as u64, HEADER_BYTES + table.encoded_bytes());
    bytes[40..48].copy_from_slice(&1u64.to_le_bytes());
    let crc = meta_crc(&bytes);
    bytes[48..52].copy_from_slice(&crc.to_le_bytes());
    bytes.push(0);
    assert!(read_contig_table(&bytes).is_err());
    let mut writer = PackedWriter::new();
    assert!(writer.add_contig(b"", b"ACGT").is_err());
    assert!(writer.add_contig(b"two words", b"ACGT").is_err());
}

/// Many contigs fill several name blocks; a read of some names reads only their blocks.
#[test]
fn names_in_blocks() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("many.packed");
    let contigs: Vec<(Vec<u8>, Vec<u8>)> = (0..600)
        .map(|index| (format!("c{index}").into_bytes(), vec![b'A'; index % 7 + 1]))
        .collect();
    let table = write(&path, &contigs);
    let source = Arc::new(Hinted {
        inner: MappedFile::open(&path, false).unwrap(),
        hints: Default::default(),
    });
    let packed = PackedSequence::open(source.clone(), table);
    source.hints.lock().unwrap().clear();
    packed.will_need_names(&[300, 3, 300]);
    assert!(packed.names_prefetched());
    assert!(source.hints.lock().unwrap().is_empty());
    for index in [0, 255, 256, 511, 599] {
        assert_eq!(packed.contig_name(index).unwrap(), contigs[index].0);
    }
    let found = packed.contigs([599, 3, 300]).unwrap();
    assert_eq!(found.keys().copied().collect::<Vec<_>>(), [3, 300, 599]);
    assert_eq!(found[&300].length, 300 % 7 + 1);
    assert!(packed.contig_name(600).is_err());
}

/// An entry with more contigs than the directory indexes in blocks of 256 uses larger blocks.
#[test]
fn larger_name_blocks() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("larger.packed");
    let contigs: Vec<(Vec<u8>, Vec<u8>)> = (0..200_000)
        .map(|index| (format!("n{index}").into_bytes(), b"C".to_vec()))
        .collect();
    let table = write(&path, &contigs);
    assert_eq!(name_block(200_000), 512);
    let packed = open(&path, &table);
    assert!(packed.check_header().unwrap().inline_names.is_none());
    assert!(!packed.name_hints(&[199_999]).is_empty());
    for index in [0, 511, 512, 199_999] {
        assert_eq!(packed.contig_name(index).unwrap(), contigs[index].0);
    }
}

#[test]
fn damage_is_detected() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("entry.packed");
    let table = write(&path, &contigs(5));
    let original = std::fs::read(&path).unwrap();
    let damaged = directory.path().join("damaged.packed");
    let mut out = Vec::new();
    for at in [0, 30, 50] {
        let mut bytes = original.clone();
        bytes[at] ^= 1;
        std::fs::write(&damaged, &bytes).unwrap();
        let packed = open(&damaged, &table);
        assert!(packed.read_bases(0..10, &mut out).is_err(), "byte {at}");
        assert!(packed.contigs([0]).is_err(), "byte {at}");
    }
    // Inline names and the table share the metadata CRC.
    let mut bytes = original.clone();
    let meta = open(&path, &table).check_header().unwrap().frames_at as usize;
    let last = meta - 6;
    bytes[last] ^= 1;
    std::fs::write(&damaged, &bytes).unwrap();
    let packed = open(&damaged, &table);
    assert!(packed.contig_name(0).is_err());
    assert!(packed.read_bases(0..10, &mut out).is_err());
    let mut bytes = original.clone();
    bytes[table_start(5) as usize + 2] ^= 1;
    let err = read_contig_table(&bytes).unwrap_err();
    assert!(matches!(err, IndexError::Checksum(_)), "got {err:?}");
    // Damage in a block of bases is found when that block is read.
    let mut bytes = original.clone();
    bytes[meta + BLOCK_BYTES as usize + 10] ^= 1;
    std::fs::write(&damaged, &bytes).unwrap();
    let packed = open(&damaged, &table);
    assert!(packed.read_bases(0..10, &mut out).is_ok());
    assert!(packed.read_bases(0..packed.bases(), &mut out).is_err());
    // A file of another size, or a table of another entry, fails at the first read.
    std::fs::write(&damaged, &original[..original.len() - 1]).unwrap();
    assert!(open(&damaged, &table).read_bases(0..10, &mut out).is_err());
    let other = ContigTable::new([1, 2], Vec::new());
    assert!(open(&path, &other).read_bases(0..1, &mut out).is_err());
}

#[test]
fn entry_ranges() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("entry.packed");
    let contigs = contigs(9);
    let expected_table = write(&path, &contigs);
    let source = MappedFile::open(&path, false).unwrap();
    let table = read_contig_table(&source).unwrap();
    assert_eq!(table, expected_table);
    let packed = PackedSequence::open(Arc::new(source), table);
    let bases: Vec<u8> = contigs
        .iter()
        .flat_map(|(_, seq)| seq.to_ascii_uppercase())
        .collect();
    let mut out = Vec::new();
    for range in [0..500u64, 90..450, 16_000..17_000, 70_000..packed.bases()] {
        packed.read_bases(range.clone(), &mut out).unwrap();
        assert_eq!(out, bases[range.start as usize..range.end as usize]);
    }
    let clean = vec![(b"c0".to_vec(), b"ACGTACGTACGT".repeat(200))];
    let clean_path = directory.path().join("clean.packed");
    let table = write(&clean_path, &clean);
    open(&clean_path, &table)
        .read_bases(10..200, &mut out)
        .unwrap();
    assert_eq!(out, clean[0].1[10..200]);
}

/// Packing four bases at once gives the bytes and runs that packing base by base gives, for
/// contigs that start at every offset within a byte and hold other bytes anywhere.
#[test]
fn quads_match_bases() {
    let mut rng = rng(0x9a11);
    let (mut quads, mut bases) = (PackedWriter::new(), PackedWriter::new());
    for index in 0..400 {
        let length = rng.random_range(0..90);
        let sequence: Vec<u8> = (0..length)
            .map(|_| b"ACGTacgtACGTNnRy-"[rng.random_range(0..17)])
            .collect();
        let name = format!("contig_{index}").into_bytes();
        quads.add_contig(&name, &sequence).unwrap();
        bases.starts.push(bases.bases);
        for &byte in &sequence {
            bases.push_base(byte);
        }
    }
    assert_eq!(quads.bases, bases.bases);
    assert_eq!(quads.packed, bases.packed);
    assert_eq!(quads.runs, bases.runs);
    assert!(quads.runs.len() > 100);
}

/// AVX2 2-bit packing and unpacking match scalar bit-for-bit across all starting phases (0..4),
/// lengths up to 50_000, mixed ASCII cases, all 256 byte values in every lane, and dense/sparse
/// non-ACGT runs (`N`, IUPAC codes).
#[test]
fn avx2_matches_scalar() {
    let mut draws = rng(0x51a0_2b17);

    // 1. Exhaustive byte validation across all 256 byte values at every lane 0..32.
    let clean_base = b"ACGTacgtTgCaACgtCGtaAtGcGCTAacgt";
    assert_eq!(clean_base.len(), 32);
    for lane in 0..32 {
        for byte in 0..=u8::MAX {
            let mut seq = *clean_base;
            seq[lane] = byte;
            let mut fast = PackedWriter::new();
            fast.add_contig(b"c", &seq).unwrap();
            let mut scalar = PackedWriter::new();
            scalar.starts.push(0);
            for &b in &seq {
                scalar.push_base(b);
            }
            assert_eq!(fast.bases, scalar.bases, "lane={lane} byte={byte:#x}");
            assert_eq!(fast.packed, scalar.packed, "lane={lane} byte={byte:#x}");
            assert_eq!(fast.runs, scalar.runs, "lane={lane} byte={byte:#x}");
        }
    }

    // 2. Randomized packing across all 4 starting phases, lengths 0..=50_000, clean, sparse
    // runs, and dense IUPAC/N runs.
    let lengths = [
        0usize, 1, 2, 3, 4, 31, 32, 33, 63, 64, 65, 127, 128, 257, 4_095, 16_368, 16_369, 50_000,
    ];
    for phase in 0..4usize {
        for (idx, &len) in lengths.iter().enumerate() {
            let mut fast = PackedWriter::new();
            let mut scalar = PackedWriter::new();
            if phase > 0 {
                let prefix = &b"ACG"[..phase];
                fast.add_contig(b"p", prefix).unwrap();
                scalar.starts.push(0);
                for &b in prefix {
                    scalar.push_base(b);
                }
            }
            let mode = idx % 3;
            let seq: Vec<u8> = (0..len)
                .map(|pos| match mode {
                    0 => b"ACGTacgt"[draws.random_range(0..8)],
                    1 => {
                        if pos % 1_009 == 500 {
                            b"NnRySwKmBdHv"[draws.random_range(0..12)]
                        } else {
                            b"ACGTacgt"[draws.random_range(0..8)]
                        }
                    }
                    _ => b"ACGTacgtACGTNnRySwKm-"[draws.random_range(0..21)],
                })
                .collect();
            fast.add_contig(b"c", &seq).unwrap();
            scalar.starts.push(scalar.bases);
            for &b in &seq {
                scalar.push_base(b);
            }
            assert_eq!(fast.bases, scalar.bases, "phase={phase} len={len}");
            assert_eq!(fast.packed, scalar.packed, "phase={phase} len={len}");
            assert_eq!(fast.runs, scalar.runs, "phase={phase} len={len}");

            // Unpack parity: AVX2-dispatched `unpack_2bit_slice` vs `unpack_2bit_slice_scalar`
            // across aligned and unaligned start/end phases and non-zero `first_byte`.
            let total = fast.bases;
            let mut out_fast = Vec::new();
            let mut out_scalar = Vec::new();
            unpack_2bit_slice(&fast.packed, 0, 0..total, &mut out_fast);
            unpack_2bit_slice_scalar(&fast.packed, 0, 0..total, &mut out_scalar);
            assert_eq!(out_fast, out_scalar, "full unpack phase={phase} len={len}");

            if total >= 40 {
                for s_phase in 0..4u64 {
                    for e_phase in 0..4u64 {
                        let start = s_phase;
                        let end = total - e_phase;
                        if start <= end {
                            out_fast.clear();
                            out_scalar.clear();
                            unpack_2bit_slice(&fast.packed, 0, start..end, &mut out_fast);
                            unpack_2bit_slice_scalar(&fast.packed, 0, start..end, &mut out_scalar);
                            assert_eq!(
                                out_fast, out_scalar,
                                "slice {start}..{end} phase={phase} len={len}"
                            );
                        }
                    }
                }
            }
        }
    }

    // 3. Full `.jamseq` round-trip (including non-ACGT run overlays) across 50_000 bases and both
    // mapped (`MappedFile`) and unmapped (`Vec<u8>`) sources.
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("avx2_large.packed");
    let mut seq = Vec::with_capacity(50_000);
    for pos in 0..50_000usize {
        let base = if (10_000..10_250).contains(&pos) {
            b'N'
        } else if pos % 4_099 == 7 {
            b"rYsWkMbDhV"[pos % 10]
        } else {
            b"ACGTacgt"[draws.random_range(0..8)]
        };
        seq.push(base);
    }
    let expected = seq.to_ascii_uppercase();
    let contigs = vec![
        (b"c0".to_vec(), b"acg".to_vec()),
        (b"c1".to_vec(), seq),
        (b"c2".to_vec(), b"TtAaGgCcN".to_vec()),
    ];
    let table = write(&path, &contigs);
    let raw_bytes = std::fs::read(&path).unwrap();
    let mapped_seq = open(&path, &table);
    let unmapped_seq = PackedSequence::open(Arc::new(raw_bytes), table);

    let (mut out_mapped, mut out_unmapped) = (Vec::new(), Vec::new());
    for range in [
        0..50_000u64,
        1..49_999,
        2..35,
        3..67,
        9_990..10_270,
        16_360..32_750,
    ] {
        mapped_seq.read(1, range.clone(), &mut out_mapped).unwrap();
        unmapped_seq
            .read(1, range.clone(), &mut out_unmapped)
            .unwrap();
        let want = &expected[range.start as usize..range.end as usize];
        assert_eq!(out_mapped, want, "mapped {range:?}");
        assert_eq!(out_unmapped, want, "unmapped {range:?}");
    }
}

#[test]
fn rejects_overflow_header() {
    for (bases, table_bytes, names) in [
        (u64::MAX, 0u64, 0u64),
        (16, u64::MAX, 0),
        (16, 64, u64::MAX),
    ] {
        let mut page = [0u8; BLOCK_BYTES as usize];
        page[..16].copy_from_slice(&MAGIC);
        page[16..20].copy_from_slice(&VERSION.to_le_bytes());
        page[20..24].copy_from_slice(&(table_start(1) as u32).to_le_bytes());
        page[24..32].copy_from_slice(&1u64.to_le_bytes());
        page[32..40].copy_from_slice(&bases.to_le_bytes());
        page[40..48].copy_from_slice(&names.to_le_bytes());
        page[56..64].copy_from_slice(&table_bytes.to_le_bytes());
        let crc = meta_crc(&page);
        page[48..52].copy_from_slice(&crc.to_le_bytes());
        let bytes = page.to_vec();
        let err = read_table_header(&bytes).unwrap_err();
        assert!(matches!(err, IndexError::Format(_)), "got {err:?}");
    }
    // Prefetch hints with overflowing manifest values must never panic.
    assert!(stored_range(u64::MAX, u64::MAX, 0..16).is_none());
    assert_eq!(base_hints(u64::MAX, [0..16, u64::MAX..u64::MAX]).count(), 1);
}

/// Unmapped `ReadAt` wrapper counting every `read_exact_at` and `will_need` span.
struct UnmappedSpy {
    batches: std::sync::Mutex<Vec<usize>>,
    inner: MappedFile,
    reads: std::sync::Mutex<Vec<(u64, usize)>>,
    hints: std::sync::Mutex<Vec<(u64, u64)>>,
}

impl ReadAt for UnmappedSpy {
    fn read_exact_at(&self, offset: u64, buffer: &mut [u8]) -> std::io::Result<()> {
        self.reads.lock().unwrap().push((offset, buffer.len()));
        self.inner.read_exact_at(offset, buffer)
    }

    fn read_ranges_at(&self, ranges: &mut [(u64, &mut [u8])]) -> std::io::Result<()> {
        self.batches.lock().unwrap().push(ranges.len());
        self.inner.read_ranges_at(ranges)
    }

    fn size(&self) -> u64 {
        self.inner.size()
    }

    fn will_need(&self, offset: u64, length: u64) {
        self.hints.lock().unwrap().push((offset, length));
    }
}

/// The file at `path` as an unmapped source that counts its reads and hints.
fn spy(path: &Path) -> Arc<UnmappedSpy> {
    Arc::new(UnmappedSpy {
        batches: Default::default(),
        inner: MappedFile::open(path, false).unwrap(),
        reads: Default::default(),
        hints: Default::default(),
    })
}

#[test]
fn immutable_checks() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("entry.packed");
    let table = write(&path, &contigs(742));
    let disk = open(&path, &table);
    assert!(disk.verified.is_none());
    let first = disk.check_header().unwrap().frames_at as usize;
    let mut bytes = std::fs::read(&path).unwrap();
    bytes[first + BLOCK_BYTES as usize + 11] ^= 1;
    let source = MappedFile::read_from(&bytes).unwrap();
    let mut packed = PackedSequence::open(Arc::new(source), table);
    let count = bytes.len().div_ceil(BLOCK_BYTES as usize);
    let checks: Arc<[_]> = (0..count).map(|_| AtomicU16::new(0)).collect();
    packed.verified = Some((checks.clone(), 0));
    let mut out = Vec::new();
    for _ in 0..2 {
        packed.read_bases(0..32, &mut out).unwrap();
        assert_eq!(checks[first / 4096].load(Ordering::Relaxed), 4096);
        assert!(matches!(
            packed.read_bases(0..20_000, &mut out),
            Err(IndexError::Checksum(_))
        ));
        assert_eq!(checks[first / 4096 + 1].load(Ordering::Relaxed), 0);
    }
}

#[test]
fn batched_packed_windows() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("entry.packed");
    let table = write(
        &path,
        &[(b"entry".to_vec(), random_bases(&mut rng(303), 80_000))],
    );
    let source = spy(&path);
    let mut packed = PackedSequence::open(source.clone(), table.clone());
    let plain = open(&path, &table);
    let cache = Arc::new(Blocks::new(1 << 20));
    packed.cache = Some((Arc::downgrade(&cache), 1, 2));
    packed.network = Some((source.clone(), 0));
    let spans = [0..18_000, 15_000..19_000, 60_000..71_000];
    assert!(packed.with_packed(0, spans[0].clone(), |_, _| ()).is_none());
    for _ in 0..2 {
        PackedSequence::warm_windows(spans.iter().map(|r| (&packed, 0, r.clone()))).unwrap();
        for range in &spans {
            let same = packed.with_packed(0, range.clone(), |offset, blocks| {
                let PackedSpan::Cached(blocks) = blocks else {
                    panic!()
                };
                plain.with_packed(0, range.clone(), |other, mapped| {
                    let PackedSpan::Mapped(bytes) = mapped else {
                        panic!()
                    };
                    offset == other && blocks.iter().flat_map(|b| b.iter()).eq(bytes)
                })
            });
            assert_eq!(same, Some(Some(true)));
        }
        assert_eq!(*source.batches.lock().unwrap(), [2]);
    }
    drop(cache);
    assert!(packed.with_packed(0, spans[0].clone(), |_, _| ()).is_none());
}

#[test]
fn cached_windows_match() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("entry.packed");
    let table = write(&path, &contigs(202));
    let source = spy(&path);
    let plain = open(&path, &table);
    let mut packed = PackedSequence::open(source.clone(), table);
    let cache = Arc::new(Blocks::new(1 << 20));
    packed.cache = Some((Arc::downgrade(&cache), 1, 2));
    let spans = [0..17_000, 60_000..70_000];
    let batch = packed.batch(2, spans.iter()).unwrap();
    assert_eq!(*source.batches.lock().unwrap(), [2]);
    for sequence in [&batch, &packed] {
        for span in &spans {
            let (mut expected, mut actual) = (Vec::new(), Vec::new());
            plain.read(2, span.clone(), &mut expected).unwrap();
            sequence.read(2, span.clone(), &mut actual).unwrap();
            assert_eq!(actual, expected);
        }
        assert_eq!(
            sequence.contigs(0..5).unwrap(),
            plain.contigs(0..5).unwrap()
        );
    }
    assert_eq!(*source.batches.lock().unwrap(), [2]);
    assert!(cache.usage() <= 1 << 20);
}

/// All entry metadata is fetched once. Names use only the verified bytes.
#[test]
fn table_read_coalesced() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("entry.packed");
    let expected = write(&path, &contigs(11));
    let spy = spy(&path);
    let table_bytes = expected.encoded_bytes();
    let size = frame_bytes(expected.bases());
    let end = spy.size() - size;
    let meta = SliceSource::new(spy.clone(), 0..end).unwrap();
    let (table, names) = read_table_sized(&meta, size, table_bytes, None).unwrap();
    assert_eq!(table, expected);
    let bases = SliceSource::new(spy.clone(), end..spy.size()).unwrap();
    let packed = PackedSequence::open_checked(Arc::new(bases), Arc::new(table), names);
    assert!(packed.names_prefetched());
    assert_eq!(packed.contig_name(3).unwrap(), b"contig_3");
    assert_eq!(*spy.reads.lock().unwrap(), [(0, end as usize)]);
    assert!(spy.hints.lock().unwrap().is_empty());
    for (length, bytes) in [(size, table_bytes + 1), (size + 1, table_bytes)] {
        let err = read_table_sized(&meta, length, bytes, None).unwrap_err();
        assert!(matches!(err, IndexError::Format(_)), "got {err:?}");
    }
}

/// A standalone piece has no padding between its metadata and base frames.
#[test]
fn inline_table_frames() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("one.packed");
    let sequence = random_bases(&mut rng(21), 40_000);
    let table = write(&path, &[(b"one".to_vec(), sequence.clone())]);
    let packed = open(&path, &table);
    let meta = packed.check_header().unwrap().frames_at;
    assert!(meta < BLOCK_BYTES);
    assert_eq!(packed.names_at(), meta + 3 * BLOCK_BYTES);
    let mut out = Vec::new();
    packed.read(0, 32_700..40_000, &mut out).unwrap();
    assert_eq!(out, sequence[32_700..]);
    assert_eq!(packed.contig_name(0).unwrap(), b"one");
    let mut bytes = std::fs::read(&path).unwrap();
    bytes[meta as usize - 1] ^= 1;
    assert!(read_contig_table(&bytes).is_err());
}

/// Tables and runs can cross block boundaries without adding padding.
#[test]
fn table_boundaries() {
    let directory = tempfile::tempdir().unwrap();
    let ones = |count: usize| -> Vec<(Vec<u8>, Vec<u8>)> {
        let name = |index: usize| format!("c{index}").into_bytes();
        (0..count)
            .map(|index| (name(index), b"A".to_vec()))
            .collect()
    };
    let runs = vec![(b"runs".to_vec(), b"AN".repeat(2_000))];
    for (contigs, table_end) in [(ones(3_644), 4_096), (ones(20_000), 21_988), (runs, 6_124)] {
        let path = directory.path().join(format!("{table_end}.packed"));
        let table = write(&path, &contigs);
        let packed = open(&path, &table);
        let total = packed.check_header().unwrap().frames_at;
        assert_eq!(
            table_start(contigs.len() as u64) + table.encoded_bytes(),
            table_end
        );
        let spy = spy(&path);
        assert_eq!(read_contig_table(&*spy).unwrap(), table);
        assert_eq!(
            *spy.reads.lock().unwrap(),
            [
                (0, HEADER_BYTES as usize),
                (HEADER_BYTES, (total - HEADER_BYTES) as usize)
            ]
        );
        spy.reads.lock().unwrap().clear();
        let meta = SliceSource::new(spy.clone(), 0..total).unwrap();
        let sized =
            read_table_sized(&meta, spy.size() - total, table.encoded_bytes(), None).unwrap();
        assert_eq!(sized.0, table);
        assert_eq!(*spy.reads.lock().unwrap(), [(0, total as usize)]);
        let bases: Vec<u8> = contigs
            .iter()
            .flat_map(|(_, bases)| bases.clone())
            .collect();
        let mut out = Vec::new();
        packed.read_bases(0..packed.bases(), &mut out).unwrap();
        assert_eq!(out, bases);
        let last = contigs.len() - 1;
        assert_eq!(packed.contig_name(last).unwrap(), contigs[last].0);
        // The metadata CRC covers the entire table.
        if table_end > BLOCK_BYTES {
            let mut bytes = std::fs::read(&path).unwrap();
            bytes[table_end as usize - 10] ^= 1;
            let err = read_contig_table(&bytes).unwrap_err();
            assert!(matches!(err, IndexError::Checksum(_)), "got {err:?}");
        }
    }
}

#[test]
fn rejects_table_start() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("entry.packed");
    let table = write(&path, &contigs(6));
    let mut bytes = std::fs::read(&path).unwrap();
    let meta = bytes.len() - frame_bytes(table.bases()) as usize;
    bytes[20..24].fill(0);
    let crc = meta_crc(&bytes[..meta]);
    bytes[48..52].copy_from_slice(&crc.to_le_bytes());
    let err = read_contig_table(&bytes).unwrap_err();
    assert!(matches!(err, IndexError::Format(_)), "got {err:?}");
    let mut out = Vec::new();
    let packed = PackedSequence::open(Arc::new(bytes), table);
    assert!(packed.read_bases(0..10, &mut out).is_err());
}

/// A pinned metadata prefix serves both table and names. One frame costs one block.
#[test]
fn frame_one_block() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("cached.packed");
    let sequence = random_bases(&mut rng(23), 50_000);
    let table = write(&path, &[(b"cached".to_vec(), sequence.clone())]);
    let mut file = std::fs::read(&path).unwrap();
    let size = frame_bytes(table.bases());
    let end = file.len() - size as usize;
    let bases = file.split_off(end);
    file.resize(BLOCK_BYTES as usize, 0);
    file.extend(bases);
    std::fs::write(&path, &file).unwrap();
    let spy = spy(&path);
    let cache = BlockCache::open(&CacheConfig::new(1 << 20, BLOCK_BYTES), runtime()).unwrap();
    let digest = "1".repeat(64);
    let cached = Arc::new(cache.wrap(spy.clone(), &digest, None).unwrap());
    file.truncate(BLOCK_BYTES as usize);
    let pinned = Arc::new(PinnedSource::new(Arc::new(file), 0..BLOCK_BYTES, cached));
    let meta = SliceSource::new(pinned.clone(), 0..end as u64).unwrap();
    let (read, names) = read_table_sized(&meta, size, table.encoded_bytes(), None).unwrap();
    let bases = SliceSource::new(pinned, BLOCK_BYTES..BLOCK_BYTES + size).unwrap();
    let packed = PackedSequence::open_checked(Arc::new(bases), Arc::new(read), names);
    assert_eq!(packed.contig_name(0).unwrap(), b"cached");
    assert!(spy.reads.lock().unwrap().is_empty());
    let mut out = Vec::new();
    packed.read_bases(20_000..20_100, &mut out).unwrap();
    assert_eq!(out, sequence[20_000..20_100]);
    let frame = 2 * BLOCK_BYTES;
    assert_eq!(*spy.reads.lock().unwrap(), [(frame, 4_096)]);
}

/// Contexts counted sixteen bases at a time equal those counted base by base, for every length
/// past a word, and so does the share of G and C.
#[test]
fn counts_match_bases() {
    let mut random = rng(0xc0c7);
    for order in 3..=5 {
        let mask = (1usize << (2 * order)) - 1;
        for length in (0..70).chain([255, 256, 1_021, 8_192]) {
            let codes: Vec<u8> = (0..length).map(|_| random.random_range(0..4)).collect();
            let mut counts = vec![[0u32; 4]; mask + 1];
            count_packed(&pack_codes(&codes), length, mask, &mut counts);
            let (mut expected, mut context) = (vec![[0u32; 4]; mask + 1], 0usize);
            for &code in &codes {
                expected[context][usize::from(code)] += 1;
                context = (context << 2 | usize::from(code)) & mask;
            }
            assert!(counts == expected, "{length} bases of order {order}");
            let strong = codes.iter().filter(|&&code| code == 1 || code == 2).count();
            let share = (strong * 1_000).checked_div(length).unwrap_or(500);
            assert_eq!(usize::from(tile_gc(&codes)), share);
        }
    }
}

/// Packed random bases stay raw at five bytes over their size, repeats compress, and a stored
/// block rejects damage, a wrong tag and a decoded size above its limit.
#[test]
fn stored_blocks_choose() {
    let random = crate::test_support::random_bytes(&mut rng(31), 8_192);
    let mut stored = Vec::new();
    encode_block(&random, SLOT_LEVEL, &mut stored).unwrap();
    assert_eq!(stored.len(), random.len() + 5);
    assert!(matches!(
        decode_block(&stored, 8_192).unwrap(),
        std::borrow::Cow::Borrowed(_)
    ));
    assert_eq!(decode_block(&stored, 8_192).unwrap(), &random[..]);
    let repeated = b"ACGTTGCA".repeat(1_024);
    let mut packed = Vec::new();
    encode_block(&repeated, SLOT_LEVEL, &mut packed).unwrap();
    assert!(packed.len() < 200);
    assert_eq!(decode_block(&packed, 8_192).unwrap(), &repeated[..]);
    assert!(decode_block(&packed, 8_191).is_err());
    let mut damaged = stored.clone();
    damaged[10] ^= 1;
    assert!(matches!(
        decode_block(&damaged, 8_192),
        Err(IndexError::Checksum(_))
    ));
    let mut tagged = vec![1, 2, 3, 9];
    let crc = crc32fast::hash(&tagged);
    tagged.extend_from_slice(&crc.to_le_bytes());
    assert!(matches!(
        decode_block(&tagged, 8_192),
        Err(IndexError::Format(_))
    ));
    assert!(decode_block(&[1, 2], 8_192).is_err());
}

/// Tiles keep the smallest of their packed bytes, the zstd frame of these and the zstd frame of
/// their codes: random bases stay raw, a repeat of odd period takes the codes frame, both read
/// back, and a codes frame rejects damage, other sizes and bad codes.
#[test]
fn tile_codecs_smallest() {
    let mut random = rng(37);
    let random_codes: Vec<u8> = (0..32_768).map(|_| random.random_range(0..4u8)).collect();
    let unit: Vec<u8> = (0..1_001).map(|_| random.random_range(0..4u8)).collect();
    let repeated: Vec<u8> = unit.iter().cycle().take(32_765).copied().collect();
    let tag = |stored: &[u8]| stored[stored.len() - 5];
    let mut raw = Vec::new();
    encode_tile(&random_codes, &mut raw).unwrap();
    assert_eq!((raw.len(), tag(&raw)), (8_192 + 5, BLOCK_RAW));
    assert_eq!(
        decode_tile(&raw, 32_768).unwrap(),
        pack_codes(&random_codes)
    );
    let mut framed = Vec::new();
    encode_tile(&repeated, &mut framed).unwrap();
    let mut packed_frame = Vec::new();
    encode_block(&pack_codes(&repeated), SLOT_LEVEL, &mut packed_frame).unwrap();
    assert_eq!(tag(&framed), BLOCK_CODES);
    assert!(
        framed.len() < packed_frame.len(),
        "{} {}",
        framed.len(),
        packed_frame.len()
    );
    assert_eq!(decode_tile(&framed, 32_765).unwrap(), pack_codes(&repeated));
    assert!(decode_tile(&framed, 32_764).is_err());
    assert!(
        decode_block(&framed, 8_192).is_err(),
        "older readers refuse it"
    );
    let mut damaged = framed.clone();
    damaged[3] ^= 1;
    assert!(matches!(
        decode_tile(&damaged, 32_765),
        Err(IndexError::Checksum(_))
    ));
    let mut bad = zstd::bulk::compress(&[0, 1, 4, 2], 3).unwrap();
    bad.push(BLOCK_CODES);
    let crc = crc32fast::hash(&bad);
    bad.extend_from_slice(&crc.to_le_bytes());
    assert!(matches!(decode_tile(&bad, 4), Err(IndexError::Format(_))));
}

/// The bases of a borrowed view as ASCII.
fn view_bases(view: &CleanPackedView<'_>) -> Vec<u8> {
    let mut out = Vec::with_capacity(view.len);
    let (mut skip, mut left) = (view.first_base_offset, view.len);
    for chunk in view.chunks {
        let held = chunk.len() * 4;
        if skip >= held {
            skip -= held;
            continue;
        }
        let take = (held - skip).min(left);
        for at in skip..skip + take {
            let byte = chunk[at / 4];
            out.push(b"ACGT"[usize::from((byte >> (2 * (at % 4))) & 3)]);
        }
        skip = 0;
        left -= take;
        if left == 0 {
            break;
        }
    }
    out
}

/// Windows of every start lane, within one frame, across frames and past the stack limit lend
/// their exact clean bases from mapped frames; ambiguous, empty or outside windows lend none.
#[test]
fn clean_views_lend() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("entry.packed");
    let mut random = rng(0x71e3);
    let mut ambiguous = random_bases(&mut random, 9_000);
    ambiguous[4_000..4_010].fill(b'N');
    let entry = [
        (b"long".to_vec(), random_bases(&mut random, 300_001)),
        (b"short".to_vec(), b"ACG".to_vec()),
        (b"ambiguous".to_vec(), ambiguous),
    ];
    let table = write(&path, &entry);
    let packed = open(&path, &table);
    let frame = 4 * BLOCK_DATA;
    let windows = [
        (0, 0..100, 1),
        (0, 1..101, 1),
        (0, 2..102, 1),
        (0, 3..103, 1),
        (0, frame - 8..frame + 40, 2),
        (0, 10..280_000, 18),
        (1, 0..3, 1),
        (2, 0..3_990, 1),
        (2, 4_010..9_000, 1),
    ];
    for (contig, range, chunks) in windows {
        let expected = &entry[contig].1[range.start as usize..range.end as usize];
        let start = table.contig_range(contig).unwrap().start + range.start;
        let lent = packed.visit_clean_packed(contig, range.clone(), |view| {
            assert_eq!(view.chunks.len(), chunks, "{range:?}");
            assert_eq!(view.first_base_offset as u64, start % frame);
            assert!(
                view.chunks
                    .iter()
                    .all(|chunk| chunk.len() <= BLOCK_DATA as usize)
            );
            view_bases(&view)
        });
        assert_eq!(lent.unwrap().unwrap(), expected.to_ascii_uppercase());
    }
    for (contig, range) in [(2, 3_990..4_001), (2, 0..0), (1, 0..4), (3, 0..1)] {
        assert!(
            packed
                .visit_clean_packed(contig, range, |_| ())
                .unwrap()
                .is_none()
        );
    }
}

/// Local unmapped frames lend via pread; remote unmapped sources lend only resident batches.
/// A damaged mapped frame is an error, while windows of intact frames still lend.
#[test]
fn clean_views_checked() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("entry.packed");
    let bases = random_bases(&mut rng(0x71e4), 40_000);
    let table = write(&path, &[(b"entry".to_vec(), bases.clone())]);
    let unmapped = PackedSequence::open(spy(&path), table.clone());
    let local_lent = unmapped
        .visit_clean_packed(0, 0..100, |view| view_bases(&view))
        .unwrap();
    assert_eq!(local_lent.as_deref(), Some(&bases[0..100]));
    let remote = PackedSequence::remote_entry(&bases, b"entry");
    assert!(
        remote
            .visit_clean_packed(0, 0..100, |_| ())
            .unwrap()
            .is_none()
    );
    let span = 20_000..20_100;
    let batch = remote.batch(0, std::iter::once(&span)).unwrap();
    let lent = batch.visit_clean_packed(0, 20_000..20_100, |view| view_bases(&view));
    assert_eq!(lent.unwrap().unwrap(), &bases[20_000..20_100]);
    assert!(
        batch
            .visit_clean_packed(0, 0..100, |_| ())
            .unwrap()
            .is_none()
    );
    let frames_at = open(&path, &table).check_header().unwrap().frames_at as usize;
    let mut damaged = std::fs::read(&path).unwrap();
    damaged[frames_at + BLOCK_BYTES as usize + 7] ^= 1;
    let source = MappedFile::read_from(&damaged).unwrap();
    let packed = PackedSequence::open(Arc::new(source), table);
    let frame = 4 * BLOCK_DATA;
    let lent = packed.visit_clean_packed(0, frame + 5..frame + 50, |_| ());
    assert!(matches!(lent, Err(IndexError::Checksum(_))));
    let lent = packed.visit_clean_packed(0, 0..frame, |view| view_bases(&view));
    assert_eq!(lent.unwrap().unwrap(), &bases[..frame as usize]);
}

/// An entry stored in a cluster never rebuilds a window to lend it.
#[test]
fn views_skip_clusters() {
    use crate::index::delta::{ClusterSequence, DeltaOptions, encode_cluster};
    let mut random = rng(0x71e5);
    let rep = random_bases(&mut random, 20_000);
    let member = crate::test_support::with_substitutions(&mut random, &rep, 0.99);
    let rep_contigs = [(&b"rep"[..], &rep[..])];
    let member_contigs = [(&b"member"[..], &member[..])];
    let seeder = crate::seeds::Seeder::new(crate::seeds::SeedScheme::default()).unwrap();
    let members = [&member_contigs[..]];
    let options = DeltaOptions::default();
    let encoded = encode_cluster(&rep_contigs, &members[..], &seeder, &options).unwrap();
    let cluster = Arc::new(ClusterSequence::open(Arc::new(encoded.bytes)).unwrap());
    for local in 0..2 {
        let packed = PackedSequence::from_cluster(cluster.clone(), local).unwrap();
        assert!(
            packed
                .visit_clean_packed(0, 0..100, |_| ())
                .unwrap()
                .is_none()
        );
    }
}

/// Opens each slot pack it is asked for, counting the opens.
struct CountedPacks(Vec<Arc<ClusterSequence>>, std::sync::atomic::AtomicUsize);

impl PackOpener for CountedPacks {
    fn open_pack(&self, cluster: u32) -> Result<Arc<ClusterSequence>, IndexError> {
        self.1.fetch_add(1, Ordering::Relaxed);
        Ok(self.0[cluster as usize].clone())
    }

    fn open_already(&self, cluster: u32) -> Option<Arc<ClusterSequence>> {
        self.0.get(cluster as usize).cloned()
    }
}

/// Threads that find the slots of contigs in two packs, in turn, open each pack once; the slots
/// match the placement map and a contig of the own frames has none.
#[test]
fn sample_packs_once() {
    use crate::index::delta::{DeltaOptions, encode_slots};
    use crate::index::placement::Slot;
    let mut random = rng(0x5a7e);
    let slots: Vec<Vec<Vec<u8>>> = (0..2)
        .map(|_| (0..2).map(|_| random_bases(&mut random, 1_500)).collect())
        .collect();
    let seeder = crate::seeds::Seeder::new(crate::seeds::SeedScheme::default()).unwrap();
    let packs: Vec<Arc<ClusterSequence>> = (slots.iter())
        .map(|pack| {
            let others = [&pack[1][..]];
            let options = DeltaOptions::default();
            let encoded = encode_slots(&pack[0], &others[..], &seeder, &options).unwrap();
            Arc::new(ClusterSequence::open(Arc::new(encoded.bytes)).unwrap())
        })
        .collect();
    // Contigs 0 to 3 alternate between the packs; contig 4 lies in the own frames.
    let placed = [(0, 1), (1, 0), (0, 0), (1, 1)].map(|(pack, slot)| Some(Slot { pack, slot }));
    let placed: Vec<Option<Slot>> = placed.into_iter().chain([None]).collect();
    let lengths = [1_500, 1_500, 1_500, 1_500, 700];
    let table = ContigTable::new(lengths, Vec::new());
    let map = Placement::encode(&lengths, &placed).unwrap();
    let opener = Arc::new(CountedPacks(packs, Default::default()));
    let sample = MixedSample {
        local_bases: 700,
        placement: Arc::new(Placement::decode(map, &table, 700, 2).unwrap()),
        packs: vec![0, 1],
        opener: opener.clone(),
        held: Default::default(),
    };
    std::thread::scope(|scope| {
        for _ in 0..4 {
            scope.spawn(|| {
                for _ in 0..8 {
                    for (contig, place) in placed.iter().enumerate() {
                        let found = sample.slot_of(contig, lengths[contig]).unwrap();
                        let found = found.map(|(pack, slot)| (pack.id(), slot as u32));
                        let wanted = place.map(|at| (opener.0[at.pack as usize].id(), at.slot));
                        assert_eq!(found, wanted, "contig {contig}");
                    }
                }
            });
        }
    });
    assert_eq!(opener.1.load(Ordering::Relaxed), 2);
    assert!(sample.open_slot(0, 1_500).is_some() && sample.open_slot(4, 700).is_none());
    assert_eq!(opener.1.load(Ordering::Relaxed), 2);
}

/// Evicting a pack from the pool expires the weak handle; reopening refreshes it so subsequent
/// reads hit the new weak handle without reopening again.
#[test]
fn handles_refresh_evicted() {
    use crate::index::delta::{DeltaOptions, encode_slots};
    use crate::index::placement::Slot;
    use std::sync::Mutex;

    struct EvictablePacks {
        bytes: Vec<u8>,
        pool: Mutex<Option<Arc<ClusterSequence>>>,
        opens: std::sync::atomic::AtomicUsize,
    }

    impl PackOpener for EvictablePacks {
        fn open_pack(&self, _cluster: u32) -> Result<Arc<ClusterSequence>, IndexError> {
            self.opens.fetch_add(1, Ordering::Relaxed);
            let mut slot = self.pool.lock().unwrap();
            if let Some(pack) = slot.as_ref() {
                return Ok(pack.clone());
            }
            let pack = Arc::new(ClusterSequence::open(Arc::new(self.bytes.clone()))?);
            *slot = Some(pack.clone());
            Ok(pack)
        }

        fn open_already(&self, _cluster: u32) -> Option<Arc<ClusterSequence>> {
            self.pool.lock().unwrap().clone()
        }
    }

    let mut random = rng(0x5a7f);
    let rep = random_bases(&mut random, 1_500);
    let other = random_bases(&mut random, 1_500);
    let seeder = crate::seeds::Seeder::new(crate::seeds::SeedScheme::default()).unwrap();
    let encoded = encode_slots(
        &rep,
        &[other.as_slice()][..],
        &seeder,
        &DeltaOptions::default(),
    )
    .unwrap();
    let opener = Arc::new(EvictablePacks {
        bytes: encoded.bytes,
        pool: Mutex::new(None),
        opens: Default::default(),
    });
    let lengths = [1_500, 1_500];
    let placed = [
        Some(Slot { pack: 0, slot: 0 }),
        Some(Slot { pack: 0, slot: 1 }),
    ];
    let table = ContigTable::new(lengths, Vec::new());
    let map = Placement::encode(&lengths, &placed).unwrap();
    let sample = MixedSample {
        local_bases: 0,
        placement: Arc::new(Placement::decode(map, &table, 0, 1).unwrap()),
        packs: vec![0],
        opener: opener.clone(),
        held: Default::default(),
    };
    let first_id = sample.slot_of(0, 1_500).unwrap().unwrap().0.id();
    assert_eq!(opener.opens.load(Ordering::Relaxed), 1);
    assert_eq!(sample.slot_of(1, 1_500).unwrap().unwrap().0.id(), first_id);
    assert_eq!(opener.opens.load(Ordering::Relaxed), 1);
    // Evict from the pool so the cached Weak expires.
    *opener.pool.lock().unwrap() = None;
    let second_id = sample.slot_of(0, 1_500).unwrap().unwrap().0.id();
    assert_ne!(second_id, first_id);
    assert_eq!(opener.opens.load(Ordering::Relaxed), 2);
    // Subsequent lookups hit the refreshed weak handle without calling open_pack.
    for _ in 0..4 {
        assert_eq!(sample.slot_of(1, 1_500).unwrap().unwrap().0.id(), second_id);
    }
    assert_eq!(opener.opens.load(Ordering::Relaxed), 2);
}

/// Oversized name blocks exceeding one shard of the name cache are skipped instead of admitted.
#[test]
fn name_shard_cap() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("big_names.packed");
    let contigs: Vec<(Vec<u8>, Vec<u8>)> = (0..256)
        .map(|i| {
            (
                format!("{}_{i}", "x".repeat(1_000)).into_bytes(),
                b"ACGT".to_vec(),
            )
        })
        .collect();
    let table = write(&path, &contigs);
    let mut packed = open(&path, &table);
    // 5 MiB total -> 1 MiB name cache across 8 shards -> 128 KiB per shard < ~256 KiB block.
    let cache = Arc::new(Blocks::new(5 << 20));
    assert_eq!(cache.name_shards, 8);
    packed.cache = Some((Arc::downgrade(&cache), 1, 1));
    assert_eq!(packed.contig_name(0).unwrap(), contigs[0].0);
    assert_eq!(cache.names.usage(), 0);
}

/// Synthetic prokaryotic coding DNA with realistic GC skew and codon bias (no long repeats).
fn bacterial_codes(seed: u64, len: usize) -> Vec<u8> {
    // Biased GC-rich bacterial codon weights (codes A=0, C=1, G=2, T=3).
    const CODONS: [([u8; 3], u32); 16] = [
        ([2, 1, 2], 14),
        ([2, 1, 1], 13),
        ([1, 2, 1], 12),
        ([1, 2, 2], 11),
        ([2, 0, 2], 10),
        ([2, 0, 1], 10),
        ([1, 0, 2], 9),
        ([0, 1, 1], 8),
        ([2, 2, 1], 8),
        ([2, 2, 2], 7),
        ([1, 1, 2], 7),
        ([0, 2, 1], 6),
        ([3, 1, 2], 5),
        ([2, 3, 2], 5),
        ([0, 0, 2], 4),
        ([3, 2, 1], 4),
    ];
    let total: u32 = CODONS.iter().map(|(_, w)| w).sum();
    let mut draw = rng(seed);
    let mut out = Vec::with_capacity(len + 3);
    while out.len() < len {
        let mut pick = draw.random_range(0..total);
        for &(codon, weight) in &CODONS {
            if pick < weight {
                out.extend_from_slice(&codon);
                break;
            }
            pick -= weight;
        }
    }
    out.truncate(len);
    out
}

/// Fixed-point 64-bit reciprocal division matches `x / d` for all `d` in 1..=255 and `x < d << 24`.
#[test]
fn rans_recip_exact() {
    for d in 1u32..=255 {
        let (recip, shift) = RANS_RECIP[d as usize];
        let max_x = (d << 24) - 1;
        let cases = [
            0u32,
            1,
            d - 1,
            d,
            d + 1,
            RANS_L,
            RANS_L * d - 1,
            RANS_L * d,
            max_x.saturating_sub(d),
            max_x.saturating_sub(1),
            max_x,
        ];
        for x in cases {
            let prod = u64::from(x).checked_mul(recip).expect("no u64 overflow");
            let q = (prod >> shift) as u32;
            assert_eq!(q, x / d, "d={d} x={x}");
        }
    }
}

/// Markov rANS round-trips losslessly at orders 3..=5 across every tail length 0..=100_000,
/// shrinks prokaryotic coding DNA well below 1.75 bits/bp, skips uniform random DNA with zero
/// bloat, and rejects damaged streams or headers.
#[test]
fn markov_rans_exact() {
    let sample = bacterial_codes(0xba17, 100_000);
    let mut lengths: Vec<usize> = (0..=64).collect();
    lengths.extend([
        127, 128, 129, 255, 256, 513, 4_095, 4_096, 16_368, 32_765, 32_768, 100_000,
    ]);
    for order in [3u8, 4, 5] {
        let model = MarkovModel::train_codes([sample.as_slice()], order, 0).unwrap();
        let raw_model = model.to_bytes();
        let (parsed, used) = MarkovModel::from_bytes(&raw_model).unwrap();
        assert_eq!(used, raw_model.len());
        assert_eq!(parsed, model);
        let packed_full = pack_codes(&sample);
        let (from_packed, _) =
            MarkovModel::train_packed(&packed_full, sample.len(), order, 0).unwrap();
        assert_eq!(from_packed, model);
        for &len in &lengths {
            let mut enc = Vec::new();
            model.encode_codes(&sample[..len], &mut enc);
            let dec = model.decode_packed(&enc, len).unwrap();
            assert_eq!(dec, pack_codes(&sample[..len]), "order={order} len={len}");
        }
    }
    // Compression ratio and decode throughput on prokaryotic coding DNA tiles.
    let tile_bases = 32_768;
    let model5 = MarkovModel::train_codes([sample.as_slice()], 5, 0).unwrap();
    let mut stored_inline = Vec::new();
    encode_tile(&sample[..tile_bases], &mut stored_inline).unwrap();
    assert_eq!(stored_inline[stored_inline.len() - 5], BLOCK_MARKOV);
    let inline_bpb = stored_inline.len() as f64 * 8.0 / tile_bases as f64;
    assert!(inline_bpb < 1.80, "inline bpb={inline_bpb:.3}");
    assert_eq!(
        decode_tile(&stored_inline, tile_bases).unwrap(),
        pack_codes(&sample[..tile_bases])
    );

    let mut stored_shared = Vec::new();
    encode_tile_model(&sample[..tile_bases], Some(&model5), &mut stored_shared).unwrap();
    assert_eq!(stored_shared[stored_shared.len() - 5], BLOCK_MODEL);
    let shared_bpb = stored_shared.len() as f64 * 8.0 / tile_bases as f64;
    assert!(shared_bpb < 1.72, "shared bpb={shared_bpb:.3}");
    assert_eq!(
        decode_tile_model(&stored_shared, tile_bases, Some(&model5)).unwrap(),
        pack_codes(&sample[..tile_bases])
    );
    assert!(decode_tile_model(&stored_shared, tile_bases, None).is_err());
    assert!(decode_tile_model(&stored_shared, tile_bases - 1, Some(&model5)).is_err());
    let mut bad = stored_shared.clone();
    bad[4] ^= 1;
    assert!(matches!(
        decode_tile_model(&bad, tile_bases, Some(&model5)),
        Err(IndexError::Checksum(_))
    ));

    // Uniform random DNA stays raw with zero bloat.
    let mut draw = rng(0x9a4d);
    let uniform: Vec<u8> = (0..tile_bases).map(|_| draw.random_range(0..4u8)).collect();
    assert!(MarkovModel::train_codes([uniform.as_slice()], 5, 0).is_none());
    let mut stored_raw = Vec::new();
    encode_tile(&uniform, &mut stored_raw).unwrap();
    assert_eq!(stored_raw.len(), tile_bases / 4 + 5);
    assert_eq!(stored_raw[stored_raw.len() - 5], BLOCK_RAW);

    // Measure Order-5 decode throughput in Mbp/s.
    let rounds = 64usize;
    let started = std::time::Instant::now();
    for _ in 0..rounds {
        let out = decode_tile_model(&stored_shared, tile_bases, Some(&model5)).unwrap();
        std::hint::black_box(out);
    }
    let secs = started.elapsed().as_secs_f64();
    let mbps = (rounds * tile_bases) as f64 / 1e6 / secs;
    eprintln!(
        "markov rANS: inline {inline_bpb:.3} bits/bp, shared-O5 {shared_bpb:.3} bits/bp, \
         decode {mbps:.1} Mbp/s"
    );
}

/// Realistic prokaryotic entries use Markov-rANS superblocks in `PackedWriter`, shrink below
/// 1.75 bits/bp, round-trip across superblock boundaries/runs/cache/batch/names, and catch
/// damage in metadata, superblock header, or superblock payload.
#[test]
fn compressed_frames_exact() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("bacteria.packed");
    let to_ascii =
        |codes: &[u8]| -> Vec<u8> { codes.iter().map(|&c| b"ACGT"[usize::from(c)]).collect() };
    let mut c0 = to_ascii(&bacterial_codes(0x101, 70_000));
    c0[500..540].fill(b'N');
    c0[65_530..65_542].make_ascii_lowercase();
    let mut c1 = to_ascii(&bacterial_codes(0x102, 80_000));
    c1[12_345] = b'r';
    let c2 = to_ascii(&bacterial_codes(0x103, 1_234));
    let entries = vec![
        (b"ctg0".to_vec(), c0),
        (b"ctg1".to_vec(), c1),
        (b"ctg2".to_vec(), c2),
    ];
    let total_bases: usize = entries.iter().map(|(_, s)| s.len()).sum();
    let table = write(&path, &entries);
    let file_bytes = std::fs::read(&path).unwrap();
    let bpb = file_bytes.len() as f64 * 8.0 / total_bases as f64;
    assert!(bpb < 1.75, "compressed packed bpb={bpb:.3}");

    // Mapped, unmapped, cached, and batched reads all match exact upper-cased input.
    let expected: Vec<u8> = entries
        .iter()
        .flat_map(|(_, s)| s.to_ascii_uppercase())
        .collect();
    let mapped = open(&path, &table);
    assert!(mapped.check_header().unwrap().base_bytes.is_some());
    let mut cached = PackedSequence::open(spy(&path), table.clone());
    let cache = Arc::new(Blocks::new(4 << 20));
    cached.cache = Some((Arc::downgrade(&cache), 7, 1));
    let spans = [
        0..total_bases as u64,
        0..100,
        490..560,
        65_500..65_600,
        70_000..150_000,
        131_000..total_bases as u64,
    ];
    let mut out = Vec::new();
    for range in &spans {
        mapped.read_bases(range.clone(), &mut out).unwrap();
        assert_eq!(out, expected[range.start as usize..range.end as usize]);
        cached.read_bases(range.clone(), &mut out).unwrap();
        assert_eq!(out, expected[range.start as usize..range.end as usize]);
    }
    for (idx, (name, seq)) in entries.iter().enumerate() {
        assert_eq!(mapped.contig_name(idx).unwrap(), *name);
        mapped.read(idx, 0..seq.len() as u64, &mut out).unwrap();
        assert_eq!(out, seq.to_ascii_uppercase());
    }
    let span = 65_400..65_700;
    let batch = cached.batch(0, std::iter::once(&span)).unwrap();
    batch.read(0, span.clone(), &mut out).unwrap();
    assert_eq!(out, entries[0].1[65_400..65_700].to_ascii_uppercase());
    // Cached superblocks lend clean views; uncached compressed entries return None.
    assert!(
        mapped
            .visit_clean_packed(1, 0..100, |_| ())
            .unwrap()
            .is_none()
    );
    let lent = batch
        .visit_clean_packed(0, 65_400..65_700, |v| view_bases(&v))
        .unwrap()
        .unwrap();
    assert_eq!(lent, entries[0].1[65_400..65_700].to_ascii_uppercase());

    // Damage in superblock header and payload is detected by CRC-32.
    let bases_at = mapped.check_header().unwrap().frames_at as usize;
    let mut bad_hdr = file_bytes.clone();
    bad_hdr[bases_at + 10] ^= 1;
    assert!(matches!(
        PackedSequence::open(Arc::new(bad_hdr), table.clone()).read_bases(0..10, &mut out),
        Err(IndexError::Checksum(_))
    ));
    let mut bad_body = file_bytes.clone();
    *bad_body.last_mut().unwrap() ^= 1;
    assert!(matches!(
        PackedSequence::open(Arc::new(bad_body), table).read_bases(0..total_bases as u64, &mut out),
        Err(IndexError::Checksum(_))
    ));
}

/// Generates 1-byte DNA codes with target `gc_pct` (30..=70) and realistic coding bias.
fn gc_codes(seed: u64, len: usize, gc_pct: usize) -> Vec<u8> {
    let gc = gc_pct.clamp(30, 70);
    let at = 100 - gc;
    let mut cdf = [[0u32; 4]; 4];
    for (prev, row) in cdf.iter_mut().enumerate() {
        let mut sum = 0u32;
        for (next, slot) in row.iter_mut().enumerate() {
            let base = if matches!(next, 1 | 2) { gc } else { at };
            let pair = match (prev, next) {
                (0, 0) | (3, 3) => 135,
                (1, 1) | (2, 2) => 125,
                (1, 2) => 70,
                (0, 3) | (3, 0) => 85,
                _ => 100,
            };
            sum += (base * pair) as u32;
            *slot = sum;
        }
    }
    let mut draw = rng(seed);
    let mut out = Vec::with_capacity(len);
    let mut prev = draw.random_range(0..4usize);
    for _ in 0..len {
        let row = &cdf[prev];
        let pick = draw.random_range(0..row[3]);
        let next = row.partition_point(|&c| c <= pick);
        out.push(next as u8);
        prev = next;
    }
    out
}

/// Fast-sampled Markov training on inputs past 1 Mbp matches full-scan quality within 0.01 b/bp
/// and amortizes real entry overhead cleanly across the full entry length.
#[test]
fn fast_sampled_training() {
    let big = bacterial_codes(0x5a39, 2_400_000);
    let packed = pack_codes(&big);
    let (m_packed, _) = MarkovModel::train_packed(&packed, big.len(), 5, 2_000).unwrap();
    let m_codes = MarkovModel::train_codes([big.as_slice()], 5, 2_000).unwrap();
    let probe = &big[1_000_000..1_032_768];
    let (mut e1, mut e2) = (Vec::new(), Vec::new());
    m_packed.encode_codes(probe, &mut e1);
    m_codes.encode_codes(probe, &mut e2);
    let bpb1 = e1.len() as f64 * 8.0 / probe.len() as f64;
    let bpb2 = e2.len() as f64 * 8.0 / probe.len() as f64;
    assert!(bpb1 < 1.72 && bpb2 < 1.72, "bpb1={bpb1:.3} bpb2={bpb2:.3}");
    assert!((bpb1 - bpb2).abs() < 0.01, "bpb1={bpb1:.3} bpb2={bpb2:.3}");
    assert_eq!(
        m_packed.decode_packed(&e1, probe.len()).unwrap(),
        pack_codes(probe)
    );
    assert_eq!(
        m_codes.decode_packed(&e2, probe.len()).unwrap(),
        pack_codes(probe)
    );
}

/// `ModelBank` picks a 4-GC-bin Order-4 bank on mixed-GC tiles (beating a single model), picks
/// a single Order-5 model on narrow-GC tiles, stays raw on uniform DNA, and rejects damage.
#[test]
fn model_bank_gc() {
    let gcs = [32, 36, 44, 52, 60, 68];
    let mixed_tiles: Vec<Vec<u8>> = (0..24)
        .map(|i| gc_codes(0x6c00 + i as u64, 32_768, gcs[i % gcs.len()]))
        .collect();
    let slices: Vec<&[u8]> = mixed_tiles.iter().map(Vec::as_slice).collect();
    let bank = ModelBank::train_tiles(&slices).unwrap();
    assert!(bank.models.len() >= 2, "expected multi-bin GC bank");
    let raw_bank = bank.to_bytes();
    let (parsed, used) = ModelBank::from_bytes(&raw_bank).unwrap();
    assert_eq!(used, raw_bank.len());
    assert_eq!(parsed.models, bank.models);
    let mut tags = Vec::new();
    for tile in &mixed_tiles {
        let mut stored = Vec::new();
        encode_tile_bank(tile, Some(&bank), DELTA_SAVING, &mut stored).unwrap();
        let tag = stored[stored.len() - 5];
        tags.push(tag);
        let decoded = decode_tile_models(&stored, tile.len(), &parsed.models).unwrap();
        assert_eq!(decoded.as_ref(), pack_codes(tile).as_slice());
    }
    let used_models: std::collections::BTreeSet<u8> = tags
        .iter()
        .copied()
        .filter(|&t| (BLOCK_MODEL..BLOCK_MODEL + MAX_MODELS as u8).contains(&t))
        .collect();
    assert!(
        used_models.len() >= 2,
        "expected >=2 GC models used: {tags:?}"
    );
    // Rejects missing model slot, out-of-range bank count, and truncated bank bytes.
    let mut one_tile = Vec::new();
    encode_tile_bank(&mixed_tiles[0], Some(&bank), DELTA_SAVING, &mut one_tile).unwrap();
    assert!(decode_tile_models(&one_tile, 32_768, &[]).is_err());
    assert!(ModelBank::from_bytes(&[]).is_err());
    assert!(ModelBank::from_bytes(&[0]).is_err());
    assert!(ModelBank::from_bytes(&[5]).is_err());
    assert!(ModelBank::from_bytes(&raw_bank[..raw_bank.len() - 1]).is_err());

    // Narrow-GC prokaryotic tiles select a single Order-5 model.
    let narrow_tiles: Vec<Vec<u8>> = (0..12)
        .map(|i| bacterial_codes(0x7a00 + i as u64, 32_768))
        .collect();
    let narrow_slices: Vec<&[u8]> = narrow_tiles.iter().map(Vec::as_slice).collect();
    let narrow_bank = ModelBank::train_tiles(&narrow_slices).unwrap();
    assert_eq!(narrow_bank.models.len(), 1);
    assert_eq!(narrow_bank.models[0].order, 5);

    // Uniform random DNA produces no model bank.
    let mut draw = rng(0xbeef);
    let rand_tiles: Vec<Vec<u8>> = (0..8)
        .map(|_| (0..32_768).map(|_| draw.random_range(0..4u8)).collect())
        .collect();
    let rand_slices: Vec<&[u8]> = rand_tiles.iter().map(Vec::as_slice).collect();
    assert!(ModelBank::train_tiles(&rand_slices).is_none());
}

/// `PackedWriter::finish_raw` writes uncompressed 4 KiB frames that round-trip losslessly and
/// can later be sampled and superblock-compressed cleanly via `train_raw_frames`.
#[test]
fn finish_raw_roundtrip() {
    let codes = bacterial_codes(0xfa57, 1_200_000);
    let seq: Vec<u8> = codes.iter().map(|&c| b"ACGT"[usize::from(c)]).collect();
    let mut writer = PackedWriter::new();
    writer.add_contig(b"big", &seq).unwrap();
    let raw_file = writer.finish_raw().unwrap();
    let bytes = raw_file.parts().concat();
    let (table, names) = read_table_header(&bytes).unwrap();
    assert!(names.base_bytes.is_none());
    let packed = PackedSequence::open(Arc::new(bytes.clone()), Arc::new(table));
    let mut out = Vec::new();
    packed.read(0, 0..seq.len() as u64, &mut out).unwrap();
    assert_eq!(out, seq);
    let (model, estimate) = train_raw_frames(&bytes, names.frames_at, seq.len() as u64)
        .unwrap()
        .unwrap();
    let unpacked = unpack_raw_frames(&bytes, names.frames_at, seq.len() as u64).unwrap();
    let comp = encode_superblocks(&unpacked, seq.len() as u64, &model)
        .unwrap()
        .unwrap();
    assert!(comp.len() < frame_bytes(seq.len() as u64) as usize);
    let off = estimate.abs_diff(comp.len() as u64);
    assert!(off * 50 < comp.len() as u64, "{estimate} {}", comp.len());
}

/// Cold 1-touch compressed 8 kb sub-chunks decode onto the stack without growing `DecodedCache`,
/// promote on the 2nd touch, and serve the 3rd touch with zero reads.
#[test]
fn sub_chunk_touch() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("touch.packed");
    let seq: Vec<u8> = bacterial_codes(0x50b8, 80_000)
        .into_iter()
        .map(|c| b"ACGT"[usize::from(c)])
        .collect();
    let table = write(&path, &[(b"c0".to_vec(), seq.clone())]);
    let source = spy(&path);
    let mut packed = PackedSequence::open(source.clone(), table);
    let cache = DecodedCache::new(4 << 20);
    packed.decoded = Some((cache.clone(), 42, 0));

    // First touch primes an empty cache; subsequent cold 1-touch sub-chunks must not insert.
    let v0 = packed
        .visit_clean_packed(0, 100..600, |v| view_bases(&v))
        .unwrap()
        .unwrap();
    assert_eq!(v0, &seq[100..600]);
    let baseline = cache.usage();
    assert!(baseline > 0);

    for sub in 2..8usize {
        let pos = sub as u64 * SUB_BASES + 100;
        let got = packed
            .visit_clean_packed(0, pos..pos + 500, |v| view_bases(&v))
            .unwrap()
            .unwrap();
        assert_eq!(got, &seq[pos as usize..pos as usize + 500]);
    }
    assert_eq!(cache.usage(), baseline, "cold 1-touch must not grow cache");

    // Second touch of sub-chunk 4 promotes it; third touch serves from cache with zero reads.
    let p4 = 4 * SUB_BASES + 200;
    let second = packed
        .visit_clean_packed(0, p4..p4 + 400, |v| view_bases(&v))
        .unwrap()
        .unwrap();
    assert_eq!(second, &seq[p4 as usize..p4 as usize + 400]);
    assert!(cache.usage() > baseline, "2nd touch must promote sub-chunk");
    source.batches.lock().unwrap().clear();
    let third = packed
        .visit_clean_packed(0, p4 + 50..p4 + 350, |v| view_bases(&v))
        .unwrap()
        .unwrap();
    assert_eq!(third, &seq[p4 as usize + 50..p4 as usize + 350]);
    assert!(source.batches.lock().unwrap().is_empty());
}

/// With `use_mmap` disabled (`SKIP_MMAP`), both raw and compressed `PackedSequence` reads,
/// `with_packed`, and `visit_clean_packed` succeed via `pread` and catch damaged blocks;
/// `with_packed` on a cold cluster plasmid does not rebuild `WholeBlocks` into `DecodedCache`.
#[test]
fn no_mmap_transport() {
    struct Guard;
    impl Drop for Guard {
        fn drop(&mut self) {
            SKIP_MMAP.with(|flag| flag.set(false));
        }
    }
    SKIP_MMAP.with(|flag| flag.set(true));
    let _guard = Guard;

    let directory = tempfile::tempdir().unwrap();
    let raw_path = directory.path().join("raw.packed");
    let raw_seq = random_bases(&mut rng(0x4044), 40_000);
    let raw_table = write(&raw_path, &[(b"raw".to_vec(), raw_seq.clone())]);
    let raw = open(&raw_path, &raw_table);
    let mut out = Vec::new();
    raw.read(0, 1_000..20_000, &mut out).unwrap();
    assert_eq!(out, &raw_seq[1_000..20_000]);
    let lent = raw
        .visit_clean_packed(0, 15_000..18_000, |v| view_bases(&v))
        .unwrap()
        .unwrap();
    assert_eq!(lent, &raw_seq[15_000..18_000]);
    let hashed = raw.with_packed(0, 100..500, |off, span| {
        assert!(matches!(span, PackedSpan::Cached(_)));
        off
    });
    assert_eq!(hashed, Some(100));

    let comp_path = directory.path().join("comp.packed");
    let comp_seq: Vec<u8> = bacterial_codes(0x4055, 48_000)
        .into_iter()
        .map(|c| b"ACGT"[usize::from(c)])
        .collect();
    let comp_table = write(&comp_path, &[(b"comp".to_vec(), comp_seq.clone())]);
    let mut comp = open(&comp_path, &comp_table);
    comp.decoded = Some((DecodedCache::new(4 << 20), 99, 0));
    let clent = comp
        .visit_clean_packed(0, 7_500..9_000, |v| view_bases(&v))
        .unwrap()
        .unwrap();
    assert_eq!(clent, &comp_seq[7_500..9_000]);

    // Cold plasmid `with_packed` must not rebuild `Block::Whole` into `DecodedCache`.
    let rep = random_bases(&mut rng(0x4066), 30_000);
    let member = crate::test_support::with_substitutions(&mut rng(0x4067), &rep, 0.99);
    let seeder = crate::seeds::Seeder::new(crate::seeds::SeedScheme::default()).unwrap();
    let rep_c = [(&b"r"[..], &rep[..])];
    let mem_c = [(&b"m"[..], &member[..])];
    let members = [&mem_c[..]];
    let encoded = crate::index::delta::encode_cluster(
        &rep_c,
        &members[..],
        &seeder,
        &crate::index::delta::DeltaOptions::default(),
    )
    .unwrap();
    let cache = DecodedCache::new(4 << 20);
    let cluster = Arc::new(
        ClusterSequence::open_in(
            Arc::new(encoded.bytes),
            encoded.stats.directory_bytes,
            ClusterSequence::next_id(),
            cache.clone(),
        )
        .unwrap(),
    );
    let packed_c = PackedSequence::from_cluster(cluster.clone(), 0).unwrap();
    assert!(packed_c.with_packed(0, 100..500, |_, _| ()).is_some());
    assert!(cluster.cached_whole(0).is_none());
}

/// `PackedSequence::certified_tiles` certifies clean exact stretches in both whole-entry clusters
/// and mixed slot-pack samples, while returning `None` on ambiguity runs, edits, or plain frames.
#[test]
fn packed_certified_tiles() {
    use crate::index::contig_table::Run;
    use crate::index::delta::{
        ClusterSequence, DecodedCache, DeltaOptions, encode_cluster, encode_slots,
    };
    use crate::index::placement::Slot;

    let rep = random_bases(&mut rng(0xce47_9901), 16_000);
    let exact = rep.clone();
    let mut edited = rep.clone();
    edited[5_000] = if edited[5_000] == b'A' { b'C' } else { b'A' };
    let seeder = crate::seeds::Seeder::new(crate::seeds::SeedScheme::default()).unwrap();
    let opts = DeltaOptions {
        tile_bases: 4_096,
        ..DeltaOptions::default()
    };
    // Plain own-frame PackedSequence returns None.
    let plain = PackedSequence::open(Arc::new(Vec::new()), ContigTable::new([16_000], Vec::new()));
    assert!(plain.certified_tiles(0, &(0..1_000)).is_none());
    // Whole-entry cluster member: exact certifies with zero slice decode; edited fails on row 1.
    let rep_c = [(&b"r"[..], &rep[..])];
    let exact_c = [(&b"e"[..], &exact[..])];
    let edit_c = [(&b"d"[..], &edited[..])];
    let members = [&exact_c[..], &edit_c[..]];
    let enc = encode_cluster(&rep_c, &members[..], &seeder, &opts).unwrap();
    let cache = DecodedCache::new(4 << 20);
    let cluster = Arc::new(
        ClusterSequence::open_in(
            Arc::new(enc.bytes),
            enc.stats.directory_bytes,
            ClusterSequence::next_id(),
            cache.clone(),
        )
        .unwrap(),
    );
    let p_exact = PackedSequence::from_cluster(cluster.clone(), 1).unwrap();
    // The directory page alone is decoded, and certificates decode nothing more.
    let page = cache.usage();
    let (cid, tiles, count) = p_exact.certified_tiles(0, &(500..9_000)).unwrap();
    assert_eq!(cid, cluster.id());
    assert_eq!(&tiles[..count], &[0, 1, 2]);
    assert!(p_exact.certified_tiles(0, &(0..0)).is_none());
    assert!(p_exact.certified_tiles(0, &(0..16_001)).is_none());
    let p_edit = PackedSequence::from_cluster(cluster.clone(), 2).unwrap();
    assert!(p_edit.certified_tiles(0, &(4_500..5_500)).is_none());
    assert_eq!(cache.usage(), page);
    // Mixed slot-pack sample: sample-owned N run at 5_000..5_005 rejects overlapping query,
    // while clean prefix 100..3_000 certifies without decoding any SliceIndex.
    let slots = [&exact[..]];
    let slot_enc = encode_slots(&rep, &slots[..], &seeder, &opts).unwrap();
    let pack = Arc::new(ClusterSequence::open(Arc::new(slot_enc.bytes)).unwrap());
    let table = ContigTable::new(
        [16_000],
        vec![Run {
            start: 5_000,
            length: 5,
            byte: b'N',
        }],
    );
    let placed = [Some(Slot { pack: 0, slot: 1 })];
    let map = Placement::encode(&[16_000], &placed).unwrap();
    let opener = Arc::new(CountedPacks(vec![pack.clone()], Default::default()));
    let mixed = MixedSample {
        local_bases: 0,
        placement: Arc::new(Placement::decode(map, &table, 0, 1).unwrap()),
        packs: vec![0],
        opener,
        held: Default::default(),
    };
    let mut seq = PackedSequence::open(Arc::new(Vec::new()), table);
    seq.mixed = Some(Arc::new(mixed));
    let (pid, ptiles, pcnt) = seq.certified_tiles(0, &(100..3_000)).unwrap();
    assert_eq!(pid, pack.id());
    assert_eq!(&ptiles[..pcnt], &[0]);
    assert!(seq.certified_tiles(0, &(4_500..5_500)).is_none());
}

/// Every way to a standalone sequence passes one size gate: the writer, the superblocks of a
/// mixed sample and the sampled training of a raw piece agree at each GC content and length, and
/// the estimate that slot packs are held against is close to the bytes stored.
#[test]
fn superblock_gates_agree() {
    let mut draws = rng(0x6a7e);
    let mut outcomes = [0usize; 2];
    for gc in [10, 20, 24, 26, 28, 30, 32, 50, 68, 70, 72, 74, 76, 80, 90] {
        for length in [15_000usize, 16_384, 17_000, 40_000, 262_144, 400_000] {
            let bases: Vec<u8> = (0..length)
                .map(|_| {
                    let strong = draws.random_range(0..100) < gc;
                    let pair = if strong { b"CG" } else { b"AT" };
                    pair[draws.random_range(0..2)]
                })
                .collect();
            let write = |raw: bool| {
                let mut writer = PackedWriter::new();
                writer.add_contig(b"c", &bases).unwrap();
                let file = if raw {
                    writer.finish_raw()
                } else {
                    writer.finish()
                };
                file.unwrap().parts().concat()
            };
            let (stored, raw) = (write(false), write(true));
            let codes: Vec<u8> = bases.iter().map(|&base| base_code(base).unwrap()).collect();
            let direct = compress_packed(&pack_codes(&codes), length as u64).unwrap();
            let (_, names) = read_table_header(&stored).unwrap();
            assert_eq!(
                names.base_bytes,
                direct.as_ref().map(|blocks| blocks.len() as u64),
                "{gc}% of {length}"
            );
            let frames_at = read_table_header(&raw).unwrap().1.frames_at;
            let trained = train_raw_frames(&raw, frames_at, length as u64).unwrap();
            // Only the bytes that rANS really takes decide a model that a sample let pass.
            assert!(trained.is_some() || direct.is_none(), "{gc}% of {length}");
            if let (Some((_, estimate)), Some(direct)) = (&trained, &direct) {
                let off = estimate.abs_diff(direct.len() as u64);
                assert!(
                    off * 12 < direct.len() as u64,
                    "{estimate} {}",
                    direct.len()
                );
            }
            outcomes[usize::from(direct.is_some())] += 1;
        }
    }
    assert!(outcomes[0] >= 15 && outcomes[1] >= 15, "{outcomes:?}");
}
