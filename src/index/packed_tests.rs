//! Round-trip and damage tests of the packed sequence format.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::*;
use crate::storage::{BlockCache, CacheConfig, MappedFile, PinnedPages};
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
    assert_eq!(hints[0], (0, HEADER_PAGE));
    assert!(hints.len() > 1);
    assert!(
        hints
            .iter()
            .all(|&(start, length)| start + length <= packed.names_at())
    );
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
    assert_eq!(bytes.len(), HEADER_PAGE as usize);
    bytes[40..48].copy_from_slice(&1u64.to_le_bytes());
    let crc = page_crc(&bytes);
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
    let end = packed.check_header().unwrap()[1];
    assert_eq!(*source.hints.lock().unwrap(), [(packed.names_at(), end)]);
    for index in [0, 255, 256, 511, 599] {
        assert_eq!(packed.contig_name(index).unwrap(), contigs[index].0);
    }
    let found = packed.contigs([599, 3, 300]).unwrap();
    assert_eq!(found.keys().copied().collect::<Vec<_>>(), [3, 300, 599]);
    assert_eq!(found[&300].length, 300 % 7 + 1);
    assert!(packed.contig_name(600).is_err());
}

/// An entry with more contigs than the header page indexes in blocks of 256 uses larger blocks.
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
    // Damage in the names is found when their block is read.
    let mut bytes = original.clone();
    let last = bytes.len() - 6;
    bytes[last] ^= 1;
    std::fs::write(&damaged, &bytes).unwrap();
    let packed = open(&damaged, &table);
    assert!(packed.contig_name(0).is_err());
    assert!(packed.read_bases(0..10, &mut out).is_ok());
    // Damage to the table in the header page fails the page CRC, also of a pinned page.
    let mut bytes = original.clone();
    bytes[table_start(5) as usize + 2] ^= 1;
    assert!(!header_page_intact(&bytes[..HEADER_PAGE as usize]));
    let err = read_contig_table(&bytes).unwrap_err();
    assert!(matches!(err, IndexError::Checksum(_)), "got {err:?}");
    // Damage in a block of bases is found when that block is read.
    let mut bytes = original.clone();
    bytes[open(&path, &table).bases_at() as usize + BLOCK_BYTES as usize + 10] ^= 1;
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
        let mut page = [0u8; HEADER_PAGE as usize];
        page[..16].copy_from_slice(&MAGIC);
        page[16..20].copy_from_slice(&VERSION.to_le_bytes());
        page[20..24].copy_from_slice(&(table_start(1) as u32).to_le_bytes());
        page[24..32].copy_from_slice(&1u64.to_le_bytes());
        page[32..40].copy_from_slice(&bases.to_le_bytes());
        page[40..48].copy_from_slice(&names.to_le_bytes());
        page[56..64].copy_from_slice(&table_bytes.to_le_bytes());
        let crc = page_crc(&page);
        page[48..52].copy_from_slice(&crc.to_le_bytes());
        let bytes = page.to_vec();
        let err = read_table_header(&bytes).unwrap_err();
        assert!(matches!(err, IndexError::Format(_)), "got {err:?}");
    }
    // Prefetch hints with overflowing manifest values must never panic.
    let dummy = vec![0u8; HEADER_PAGE as usize];
    assert!(stored_range(u64::MAX, u64::MAX, 0..16).is_none());
    let max = u64::MAX;
    base_hints(
        Some(dummy.size()),
        max,
        max,
        max,
        std::iter::once(0..16),
        true,
    );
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
    let first = disk.bases_at() as usize;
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
    assert_eq!(*source.batches.lock().unwrap(), [2, 1]);
    assert!(cache.usage() <= 1 << 20);
}

/// On unmapped/remote sources, `will_need_bases` hints header + contig table and
/// `read_table_sized` reads both in one `read_exact_at` call.
#[test]
fn table_read_coalesced() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("entry.packed");
    let expected = write(&path, &contigs(11));
    let spy = spy(&path);
    let table_bytes = expected.encoded_bytes();
    let size = Some(spy.size());
    let mut stored = base_hints(
        size,
        5,
        expected.bases(),
        table_bytes,
        std::iter::empty(),
        false,
    );
    let named = base_hints(
        size,
        5,
        expected.bases(),
        table_bytes,
        std::iter::empty(),
        true,
    );
    let frames = PackedSequence::frame_range(5, expected.bases(), table_bytes);
    assert_eq!(named, [(0, HEADER_PAGE), (frames.end, spy.size())]);
    will_need_ranges(&*spy, &mut stored);
    let hints = spy.hints.lock().unwrap().clone();
    assert_eq!(hints, vec![(0, HEADER_PAGE)]);

    let (table, ends) = read_table_sized(&*spy, 5, table_bytes).unwrap();
    assert_eq!(table, expected);
    assert!(!ends.is_empty());
    for bytes in [MAX_HINT_NAMES, MAX_HINT_NAMES + 1] {
        let packed =
            PackedSequence::open_checked(spy.clone(), Arc::new(table.clone()), Arc::from([bytes]));
        assert_eq!(packed.names_prefetched(), bytes == MAX_HINT_NAMES);
    }
    let reads = spy.reads.lock().unwrap().clone();
    assert_eq!(reads, vec![(0, HEADER_PAGE as usize)]);

    // A manifest table size or contig count of another entry is rejected cleanly.
    for (contigs, bytes) in [(5, table_bytes + 1), (4, table_bytes)] {
        let err = read_table_sized(&*spy, contigs, bytes).unwrap_err();
        assert!(matches!(err, IndexError::Format(_)), "got {err:?}");
    }
}

/// A singleton's table shares the header page: its frames start at byte 4096, the table needs no
/// read past the page, and the final frame holds only the last bases.
#[test]
fn inline_table_frames() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("one.packed");
    let sequence = random_bases(&mut rng(21), 40_000);
    let table = write(&path, &[(b"one".to_vec(), sequence.clone())]);
    let spy = spy(&path);
    assert_eq!(
        read_table_sized(&*spy, 1, table.encoded_bytes()).unwrap().0,
        table
    );
    assert_eq!(read_contig_table(&*spy).unwrap(), table);
    assert_eq!(*spy.reads.lock().unwrap(), [(0, 4_096), (0, 4_096)]);
    let packed = open(&path, &table);
    assert_eq!(packed.table_end(), table_start(1) + table.encoded_bytes());
    assert_eq!(packed.bases_at(), 4_096);
    // 10,000 packed bytes fill two frames of 4,092 and 1,816 of the last, then its CRC-32.
    assert_eq!(packed.names_at(), 4_096 + 2 * BLOCK_BYTES + 1_820);
    let mut out = Vec::new();
    packed.read(0, 32_700..40_000, &mut out).unwrap();
    assert_eq!(out, sequence[32_700..]);
    assert_eq!(packed.contig_name(0).unwrap(), b"one");
    let mut bytes = std::fs::read(&path).unwrap();
    bytes[packed.table_end() as usize] = 1;
    let crc = page_crc(&bytes[..HEADER_PAGE as usize]);
    bytes[48..52].copy_from_slice(&crc.to_le_bytes());
    assert!(read_contig_table(&bytes).is_err());
}

/// Tables that end exactly at the page end, pages after it, or with runs across the page end:
/// frames start on the next block boundary, the unsized read fetches only the bytes past the
/// page, and bases, runs and names read back.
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
        assert_eq!(packed.table_end(), table_end);
        assert_eq!(packed.bases_at(), table_end.next_multiple_of(BLOCK_BYTES));
        let spy = spy(&path);
        assert_eq!(read_contig_table(&*spy).unwrap(), table);
        let mut expected = vec![(0, 4_096)];
        if table_end > HEADER_PAGE {
            expected.push((HEADER_PAGE, (table_end - HEADER_PAGE) as usize));
        }
        assert_eq!(*spy.reads.lock().unwrap(), expected);
        spy.reads.lock().unwrap().clear();
        let count = contigs.len() as u64;
        let sized = read_table_sized(&*spy, count, table.encoded_bytes()).unwrap();
        assert_eq!(sized.0, table);
        let whole = table_end.max(HEADER_PAGE) as usize;
        assert_eq!(*spy.reads.lock().unwrap(), [(0, whole)]);
        // The runs of the third entry start in the header page and end past it.
        let header = parse_header(&*spy).unwrap();
        if header.runs_offset < header.table_bytes {
            assert!(header.table_at + header.runs_offset < HEADER_PAGE);
        }
        let bases: Vec<u8> = contigs
            .iter()
            .flat_map(|(_, bases)| bases.clone())
            .collect();
        let mut out = Vec::new();
        packed.read_bases(0..packed.bases(), &mut out).unwrap();
        assert_eq!(out, bases);
        let last = contigs.len() - 1;
        assert_eq!(packed.contig_name(last).unwrap(), contigs[last].0);
        // Damage to the table past the header page fails the CRC-32 of the table.
        if table_end > HEADER_PAGE {
            let mut bytes = std::fs::read(&path).unwrap();
            bytes[table_end as usize - 10] ^= 1;
            let err = read_contig_table(&bytes).unwrap_err();
            assert!(matches!(err, IndexError::Checksum(_)), "got {err:?}");
        }
    }
}

/// A header page without the table start, as the layout before aligned frames wrote it, fails
/// as a layout error even with an intact CRC.
#[test]
fn old_header_rejected() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("entry.packed");
    let table = write(&path, &contigs(6));
    let mut bytes = std::fs::read(&path).unwrap();
    bytes[20..24].fill(0);
    let crc = page_crc(&bytes[..HEADER_PAGE as usize]);
    bytes[48..52].copy_from_slice(&crc.to_le_bytes());
    assert!(header_page_intact(&bytes[..HEADER_PAGE as usize]));
    let err = read_contig_table(&bytes).unwrap_err();
    assert!(matches!(err, IndexError::Format(_)), "got {err:?}");
    let mut out = Vec::new();
    let packed = PackedSequence::open(Arc::new(bytes), table);
    assert!(packed.read_bases(0..10, &mut out).is_err());
}

/// Through a block cache of 4 KiB blocks, a pinned header page serves a singleton's table with
/// no read, and a cold read of bases in one frame fetches exactly that frame's block.
#[test]
fn frame_one_block() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("cached.packed");
    let sequence = random_bases(&mut rng(23), 50_000);
    let table = write(&path, &[(b"cached".to_vec(), sequence.clone())]);
    let page = std::fs::read(&path).unwrap()[..HEADER_PAGE as usize].to_vec();
    let spy = spy(&path);
    let cache = BlockCache::open(&CacheConfig::new(1 << 20, BLOCK_BYTES), runtime()).unwrap();
    let digest = "1".repeat(64);
    let cached = Arc::new(cache.wrap(spy.clone(), &digest, None).unwrap());
    let pinned = PinnedPages::new(Arc::new(page), vec![0], HEADER_PAGE, cached);
    let (read, ends) = read_table_sized(&pinned, 1, table.encoded_bytes()).unwrap();
    assert!(spy.reads.lock().unwrap().is_empty());
    let packed = PackedSequence::open_checked(Arc::new(pinned), Arc::new(read), ends);
    let mut out = Vec::new();
    packed.read_bases(20_000..20_100, &mut out).unwrap();
    assert_eq!(out, sequence[20_000..20_100]);
    let frame = packed.bases_at() + BLOCK_BYTES;
    assert_eq!(*spy.reads.lock().unwrap(), [(frame, 4_096)]);
}
