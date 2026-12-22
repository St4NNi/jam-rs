//! Round-trip, layout and read-size tests of split-tile reference-delta cluster files.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::super::edit_slice::{Placed, put};
use super::super::packed::pack_codes;
use super::super::scratch::SKIP_MMAP;
use super::*;
use crate::seeds::{SeedScheme, reverse_complement};
use crate::test_support::{random_bases, rng};
use rand::RngExt;
use rand::rngs::StdRng;
use std::sync::atomic::{AtomicBool, AtomicUsize};

/// One entry: its contigs as names and bases.
type Entry = Vec<(Vec<u8>, Vec<u8>)>;

fn seeder() -> Seeder {
    Seeder::new(SeedScheme::default()).unwrap()
}

fn borrowed(entry: &Entry) -> Vec<(&[u8], &[u8])> {
    entry
        .iter()
        .map(|(n, b)| (n.as_slice(), b.as_slice()))
        .collect()
}

/// Encodes `rep` and `members`, opens the file and checks that every contig of every entry reads
/// back exactly, whole and in parts, with its name.
fn round_trip(rep: &Entry, members: &[Entry], options: &DeltaOptions) -> ClusterStats {
    let rep_view = borrowed(rep);
    let views: Vec<Vec<(&[u8], &[u8])>> = members.iter().map(borrowed).collect();
    let member_views: Vec<EntryContigs<'_>> = views.iter().map(Vec::as_slice).collect();
    let encoded = encode_cluster(&rep_view, &member_views[..], &seeder(), options).unwrap();
    let total = encoded.bytes.len() as u64;
    let stats = encoded.stats;
    let parts = stats.directory_bytes
        + stats.aux_bytes
        + stats.rep_bytes
        + stats.slice_bytes
        + stats.literal_bytes;
    assert_eq!(parts, total);
    let cluster = ClusterSequence::open(Arc::new(encoded.bytes)).unwrap();
    assert_eq!(cluster.entry_count(), members.len() + 1);
    let mut random = rng(17);
    let mut out = Vec::new();
    for (entry, contigs) in std::iter::once(rep).chain(members).enumerate() {
        let names: Vec<Vec<u8>> = contigs.iter().map(|(name, _)| name.clone()).collect();
        assert_eq!(cluster.contig_names(entry).unwrap(), names, "entry {entry}");
        for (contig, (_, bases)) in contigs.iter().enumerate() {
            let expected = bases.to_ascii_uppercase();
            let length = bases.len() as u64;
            cluster.read(entry, contig, 0..length, &mut out).unwrap();
            assert!(out == expected, "entry {entry} contig {contig} differs");
            for _ in 0..4 {
                let start = random.random_range(0..=length);
                let end = random.random_range(start..=length);
                cluster.read(entry, contig, start..end, &mut out).unwrap();
                assert!(out[..] == expected[start as usize..end as usize]);
            }
        }
    }
    stats
}

/// Single-entry contig list.
fn one_contig(name: &str, bases: Vec<u8>) -> Entry {
    vec![(name.as_bytes().to_vec(), bases)]
}

/// Substitutes about `rate` of the bases with another base.
fn substitute(bases: &mut [u8], rate: f64, random: &mut StdRng) {
    for base in bases.iter_mut() {
        if random.random_bool(rate) {
            let others: Vec<u8> = b"ACGT".iter().copied().filter(|b| b != base).collect();
            *base = others[random.random_range(0..3)];
        }
    }
}

/// Inserts and deletes a few short stretches.
fn indels(bases: &[u8], count: usize, random: &mut StdRng) -> Vec<u8> {
    let mut out = bases.to_vec();
    for _ in 0..count {
        let at = random.random_range(100..out.len() - 100);
        let length = random.random_range(1..40);
        if random.random_bool(0.5) {
            out.splice(at..at, random_bases(random, length));
        } else {
            out.drain(at..at + length);
        }
    }
    out
}

/// A representative with N runs and other ambiguity codes, lower case and upper case.
fn representative(seed: u64, length: usize) -> Vec<u8> {
    let mut bases = random_bases(&mut rng(seed), length);
    bases[1_000..1_300].fill(b'N');
    bases[5_000] = b'R';
    bases[5_001] = b'y';
    bases[40_000..40_100].make_ascii_lowercase();
    bases
}

#[test]
fn clonal_members_exact() {
    let rep_bases = representative(1, 120_000);
    let rep = one_contig("rep", rep_bases.clone());
    let mut random = rng(2);
    let mut members = Vec::new();
    for index in 0..20 {
        let mut bases = rep_bases.clone();
        if index % 4 != 0 {
            substitute(&mut bases, 0.001, &mut random);
        }
        if index % 3 == 1 {
            bases = indels(&bases, 6, &mut random);
        }
        // Every ambiguity code, at mapped positions and over the representative's run of N.
        let codes = b"NRYKMSWBDHVnryk";
        for (at, &code) in codes.iter().enumerate() {
            bases[20_000 + 7 * at] = code;
        }
        bases[1_100..1_150].fill(b'A');
        members.push(one_contig(&format!("member_{index}"), bases));
    }
    let stats = round_trip(&rep, &members, &DeltaOptions::default());
    assert!(stats.pieces > 0 && stats.exact_pieces > 0, "{stats:?}");
    let raw = 21 * 120_000 / 4;
    let stored = stats.rep_bytes + stats.slice_bytes + stats.literal_bytes;
    assert!(stored * 5 < raw, "{stats:?}");
}

#[test]
fn reverse_contigs_exact() {
    let rep_bases = representative(3, 90_000);
    let rep = one_contig("rep", rep_bases.clone());
    let mut random = rng(4);
    let mut flipped = reverse_complement(&rep_bases);
    substitute(&mut flipped, 0.002, &mut random);
    let half = [
        reverse_complement(&rep_bases[..45_000]),
        rep_bases[45_000..].to_vec(),
    ]
    .concat();
    let members = vec![one_contig("flipped", flipped), one_contig("half", half)];
    let stats = round_trip(&rep, &members, &DeltaOptions::default());
    assert!(stats.literal_bases < 2_000, "{stats:?}");
}

#[test]
fn fragmented_drafts_exact() {
    let rep_bases = representative(5, 150_000);
    let rep = vec![
        (b"rep_a".to_vec(), rep_bases[..100_000].to_vec()),
        (b"rep_b".to_vec(), rep_bases[100_000..].to_vec()),
    ];
    let mut random = rng(6);
    let mut members = Vec::new();
    for index in 0..6 {
        let mut bases = rep_bases.clone();
        substitute(&mut bases, 0.0005, &mut random);
        let mut contigs = Vec::new();
        let mut at = 0;
        // Contig breaks fall anywhere inside tiles, and some contigs are reversed.
        while at < bases.len() {
            let end = (at + random.random_range(3_000..17_000)).min(bases.len());
            let mut piece = bases[at..end].to_vec();
            if random.random_bool(0.3) {
                piece = reverse_complement(&piece);
            }
            contigs.push((format!("m{index}_c{}", contigs.len()).into_bytes(), piece));
            at = end;
        }
        contigs.push((format!("m{index}_empty").into_bytes(), Vec::new()));
        members.push(contigs);
    }
    let stats = round_trip(&rep, &members, &DeltaOptions::default());
    assert!(stats.literal_bases * 20 < 6 * 150_000, "{stats:?}");
}

#[test]
fn repeats_literals_exact() {
    let mut random = rng(7);
    let unit = random_bases(&mut random, 3_000);
    let rep_bases = [
        random_bases(&mut random, 30_000),
        unit.clone(),
        random_bases(&mut random, 20_000),
        unit.clone(),
        random_bases(&mut random, 30_000),
    ]
    .concat();
    let rep = one_contig("rep", rep_bases.clone());
    let novel = random_bases(&mut random, 20_000);
    let duplicated = [
        &rep_bases[..60_000],
        &novel[..],
        &rep_bases[10_000..25_000],
        &rep_bases[60_000..],
    ]
    .concat();
    let unrelated = random_bases(&mut random, 15_000);
    let members = vec![
        one_contig("duplicated", duplicated),
        one_contig("unrelated", unrelated),
    ];
    let literal = DeltaOptions {
        min_novel: u32::MAX,
        ..DeltaOptions::default()
    };
    let stats = round_trip(&rep, &members, &literal);
    // The novel and unrelated bases are literal, but for bases an extension matches by chance.
    assert!(stats.literal_bases >= 34_900, "{stats:?}");
    assert!(stats.literal_bases <= 40_000, "{stats:?}");
    assert_eq!(stats.novel_bases, 0);
    // Uncopied novel stretches are pruned from the reference into pooled literals, avoiding
    // piece/slice overhead while shared novel stretches stay in the reference.
    let shared = round_trip(&rep, &members, &DeltaOptions::default());
    assert_eq!(shared.novel_bases, 0, "{shared:?}");
    assert!(shared.literal_bases >= 34_900, "{shared:?}");
    let with_copy = vec![
        members[0].clone(),
        members[1].clone(),
        one_contig("novel_copy", novel),
    ];
    let kept = round_trip(&rep, &with_copy, &DeltaOptions::default());
    assert!((19_000..=21_000).contains(&kept.novel_bases), "{kept:?}");
    assert!(kept.literal_bases >= 14_900, "{kept:?}");
}

#[test]
fn slice_cap_escapes() {
    let rep_bases = representative(9, 70_000);
    let rep = one_contig("rep", rep_bases.clone());
    let mut random = rng(10);
    let members: Vec<Entry> = (0..8)
        .map(|index| {
            let mut bases = rep_bases.clone();
            substitute(&mut bases, 0.02, &mut random);
            one_contig(&format!("diverged_{index}"), bases)
        })
        .collect();
    let options = DeltaOptions {
        slice_cap: 1_024,
        ..DeltaOptions::default()
    };
    let capped = round_trip(&rep, &members, &options);
    let open = round_trip(&rep, &members, &DeltaOptions::default());
    assert!(
        capped.literal_bases > open.literal_bases,
        "{capped:?} {open:?}"
    );
}

#[test]
fn singleton_tiles_compact() {
    let random_rep = one_contig("random", random_bases(&mut rng(11), 100_000));
    let stats = round_trip(&random_rep, &[], &DeltaOptions::default());
    let raw = 100_000u64 / 4;
    // Random bases stay raw: five bytes per tile and a small directory.
    assert!(stats.rep_bytes <= raw + 5 * 4, "{stats:?}");
    assert!(stats.directory_bytes < 128, "{stats:?}");
    let repeat = b"ACGTTGCAAC".repeat(10_000);
    let low = round_trip(&one_contig("low", repeat), &[], &DeltaOptions::default());
    assert!(low.rep_bytes * 10 < raw, "{low:?}");
}

/// A pack of 128 unrelated plasmids of 10 kb keeps their bases at 2 bits each, its directory
/// and slices under 2% of these, and its tiles at full size.
#[test]
fn pack_directory_lean() {
    let mut random = rng(23);
    let plasmids: Vec<Entry> = (0..128)
        .map(|at| {
            let name = format!("NZ_CP{:06}.1", 120_000 + at);
            one_contig(&name, random_bases(&mut random, 10_000))
        })
        .collect();
    let stats = round_trip(&plasmids[0], &plasmids[1..], &DeltaOptions::default());
    let packed = 128 * 10_000 / 4;
    eprintln!("{stats:?}");
    assert!(
        stats.rep_bytes + stats.literal_bytes <= packed + 5 * 40,
        "{stats:?}"
    );
    assert!(
        (stats.directory_bytes + stats.slice_bytes) * 50 < packed,
        "{stats:?}"
    );
    assert_eq!(stats.novel_bases, 0);
    assert_eq!(stats.slice_bytes, 0);
    assert_eq!(stats.literal_bases, 127 * 10_000);
}

/// Short windows of shuffled draft members read only the reference tiles of the pieces near
/// them, and a window inside a literal contig reads no reference tile or slice.
#[test]
fn short_window_tiles() {
    let mut random = rng(29);
    let rep_bases = random_bases(&mut random, 1_000_000);
    let rep = one_contig("rep", rep_bases.clone());
    let members: Vec<Entry> = (0..16)
        .map(|index| {
            let mut bases = rep_bases.clone();
            substitute(&mut bases, 0.002, &mut random);
            let mut contigs = Vec::new();
            let mut at = 0;
            while at < bases.len() {
                let end = (at + random.random_range(1_000..8_000)).min(bases.len());
                let piece = match random.random_bool(0.4) {
                    true => reverse_complement(&bases[at..end]),
                    false => bases[at..end].to_vec(),
                };
                contigs.push((format!("m{index}_c{}", contigs.len()).into_bytes(), piece));
                at = end;
            }
            for at in (1..contigs.len()).rev() {
                contigs.swap(at, random.random_range(0..=at));
            }
            contigs.push((b"alone".to_vec(), random_bases(&mut random, 20_000)));
            contigs
        })
        .collect();
    let literal = DeltaOptions {
        min_novel: u32::MAX,
        ..DeltaOptions::default()
    };
    let stats = round_trip(&rep, &members, &literal);
    let views: Vec<Vec<(&[u8], &[u8])>> = members.iter().map(borrowed).collect();
    let member_views: Vec<EntryContigs<'_>> = views.iter().map(Vec::as_slice).collect();
    let encoded = encode_cluster(&borrowed(&rep), &member_views[..], &seeder(), &literal).unwrap();
    let cluster = ClusterSequence::open(Arc::new(encoded.bytes)).unwrap();
    let (mut windows, mut tiles) = (0, 0);
    for entry in 1..=16 {
        let table = cluster.table(entry).unwrap().clone();
        let mapped = table.bases() - 20_000;
        for _ in 0..50 {
            let start = random.random_range(0..mapped - 1_500);
            let blocks = cluster.blocks(entry, &(start..start + 1_500));
            tiles += blocks.iter().filter(|b| matches!(b, Block::Rep(_))).count();
            windows += 1;
        }
        let alone = mapped + 5_000..mapped + 6_500;
        let blocks = cluster.blocks(entry, &alone);
        assert!(
            blocks.iter().all(|b| matches!(b, Block::Literal(..))),
            "{blocks:?}"
        );
    }
    let mean = tiles as f64 / windows as f64;
    eprintln!("{mean:.2} reference tiles per window, {stats:?}");
    assert!(mean <= 2.5, "{mean:.2} reference tiles per window");
}

#[test]
fn damage_detected() {
    let rep_bases = representative(12, 60_000);
    let mut member = rep_bases.clone();
    substitute(&mut member, 0.001, &mut rng(13));
    let rep = one_contig("rep", rep_bases);
    let member = one_contig("member", member);
    let (rep_view, member_view) = (borrowed(&rep), borrowed(&member));
    let options = DeltaOptions::default();
    let encoded = encode_cluster(&rep_view, &[&member_view[..]][..], &seeder(), &options).unwrap();
    let mut bytes = encoded.bytes;
    let at = encoded.stats.directory_bytes as usize + 100;
    bytes[at] ^= 1;
    let cluster = ClusterSequence::open(Arc::new(bytes)).unwrap();
    let mut out = Vec::new();
    let error = cluster.read(1, 0, 0..1_000, &mut out).unwrap_err();
    assert!(matches!(error, IndexError::Checksum(_)), "{error}");
    let mut header = encode_cluster(&rep_view, &[][..], &seeder(), &options)
        .unwrap()
        .bytes;
    header[40] ^= 1;
    assert!(ClusterSequence::open(Arc::new(header)).is_err());
}

/// Builds `count` strains of a clonal tree: each strain copies an earlier one and adds a few
/// private substitutions, so many tiles stay identical across strains.
fn clonal_strains(rep: &[u8], count: usize, random: &mut StdRng) -> Vec<Entry> {
    let mut strains: Vec<Vec<u8>> = Vec::with_capacity(count);
    for index in 0..count {
        let mut bases = match index {
            0 => rep.to_vec(),
            _ => strains[random.random_range(0..index)].clone(),
        };
        for _ in 0..random.random_range(0..4) {
            let at = random.random_range(0..bases.len());
            bases[at] = b"ACGT"[(base_code(bases[at]).unwrap_or(0) as usize + 1) % 4];
        }
        strains.push(bases);
    }
    (strains.into_iter().enumerate())
        .map(|(index, bases)| one_contig(&format!("strain_{index}"), bases))
        .collect()
}

#[test]
fn clonal_cluster_ratio() {
    let rep_bases = random_bases(&mut rng(14), 64_000);
    let rep = one_contig("rep", rep_bases.clone());
    let members = clonal_strains(&rep_bases, 256, &mut rng(15));
    let stats = round_trip(&rep, &members, &DeltaOptions::default());
    let raw = 257 * 64_000 / 4;
    let total = stats.directory_bytes + stats.rep_bytes + stats.slice_bytes + stats.literal_bytes;
    let ratio = raw as f64 / total as f64;
    eprintln!("clonal 256 x 64 kb: raw {raw} B, stored {total} B, ratio {ratio:.1}, {stats:?}");
    assert!(ratio >= 20.0, "ratio {ratio:.1}: {stats:?}");
}

#[test]
fn sparse_dense_reads() {
    let rep_bases = random_bases(&mut rng(16), 200_000);
    let rep = one_contig("rep", rep_bases.clone());
    let members = clonal_strains(&rep_bases, 256, &mut rng(18));
    let rep_view = borrowed(&rep);
    let views: Vec<Vec<(&[u8], &[u8])>> = members.iter().map(borrowed).collect();
    let member_views: Vec<EntryContigs<'_>> = views.iter().map(Vec::as_slice).collect();
    let options = DeltaOptions::default();
    let encoded = encode_cluster(&rep_view, &member_views[..], &seeder(), &options).unwrap();
    let cluster = ClusterSequence::open(Arc::new(encoded.bytes)).unwrap();
    let locus = 70_000..71_000;
    let bytes = |ranges: &[Range<u64>]| ranges.iter().map(|r| r.end - r.start).sum::<u64>();
    // One member touches one representative tile and one slice: about one 8 KiB tile.
    let sparse = cluster.plan_reads(&[(37, locus.clone())]);
    let sparse_bytes = bytes(&sparse);
    assert!(
        sparse.len() <= 2 && sparse_bytes <= 8_192 + 5 + 2_048,
        "{sparse:?}"
    );
    // All members of the locus share the tile and read the slices of one tile column at once.
    let all: Vec<(usize, Range<u64>)> = (1..=256).map(|m| (m, locus.clone())).collect();
    let dense = cluster.plan_reads(&all);
    let dense_bytes = bytes(&dense);
    let baseline = 256 * (locus.end - locus.start).div_ceil(16_368) * 4_096;
    eprintln!(
        "locus reads: sparse {sparse_bytes} B in {} ranges, dense {dense_bytes} B in {} ranges, \
         0.11 page baseline {baseline} B",
        sparse.len(),
        dense.len()
    );
    assert!(dense.len() <= 2, "{dense:?}");
    assert!(dense_bytes * 10 < baseline, "{dense_bytes} vs {baseline}");
    let mut out = Vec::new();
    for (member, range) in &all {
        cluster
            .read_bases(*member, range.clone(), &mut out)
            .unwrap();
        let (_, expected) = &members[member - 1][0];
        assert!(out[..] == expected[range.start as usize..range.end as usize]);
    }
}

fn script_of(edits: &[Edit<'_>]) -> Script {
    let mut script = Script::default();
    edits.iter().for_each(|&edit| script.push(edit));
    script
}

#[test]
fn edits_rebuild_exactly() {
    let oriented = [0u8, 1, 2, 3, 0, 1, 2, 3];
    let mut script = script_of(&[
        Edit::Snp { skip: 1, xor: 2 },
        Edit::Del { skip: 1, length: 2 },
    ]);
    script.insert(1, &[2, 2, 1, 0, 3]);
    let mut out = Vec::new();
    rebuild(&oriented, &script, &mut out).unwrap();
    assert_eq!(out, [0, 3, 2, 1, 2, 2, 1, 0, 3, 2, 3]);
    // The check of a new piece accepts these codes and no others.
    assert!(makes(&oriented, &script, &out));
    assert!(!makes(&oriented, &script, &out[..10]) && !makes(&oriented[..7], &script, &out));
    for at in 0..out.len() {
        let mut other = out.clone();
        other[at] ^= 1;
        assert!(!makes(&oriented, &script, &other), "base {at}");
    }
    // Transversions (xor 1 and 3).
    let tv = script_of(&[Edit::Snp { skip: 0, xor: 1 }, Edit::Snp { skip: 0, xor: 3 }]);
    rebuild(&[0, 1, 2], &tv, &mut out).unwrap();
    assert_eq!(out, [1, 2, 2]);
    let past = script_of(&[Edit::Del { skip: 7, length: 2 }]);
    assert!(rebuild(&oriented, &past, &mut out).is_err());
    assert!(!makes(&oriented, &past, &oriented[..7]));
    assert_eq!(
        literal_spans(vec![5..9, 0..2, 9..12], 20),
        [(2, 3), (12, 8)]
    );
    assert_eq!(
        unpack_codes(&pack_codes(&[3, 1, 0, 2, 1]), 5),
        [3, 1, 0, 2, 1]
    );
}

/// Hints pad windows past the entry end: planning cuts them there instead of asking for a tile
/// past the last one, for the representative and for members.
#[test]
fn plan_past_end() {
    let rep_bases = representative(19, 60_000);
    let rep = one_contig("rep", rep_bases.clone());
    let mut member = rep_bases.clone();
    substitute(&mut member, 0.001, &mut rng(20));
    let members = [one_contig("member", member)];
    let rep_view = borrowed(&rep);
    let views: Vec<Vec<(&[u8], &[u8])>> = members.iter().map(borrowed).collect();
    let member_views: Vec<EntryContigs<'_>> = views.iter().map(Vec::as_slice).collect();
    let options = DeltaOptions::default();
    let encoded = encode_cluster(&rep_view, &member_views[..], &seeder(), &options).unwrap();
    let cluster = ClusterSequence::open(Arc::new(encoded.bytes)).unwrap();
    for entry in 0..2 {
        let whole = cluster.plan_reads(&[(entry, 0..60_000)]);
        assert!(!cluster.plan_reads(&[(entry, 50_000..120_000)]).is_empty());
        assert_eq!(cluster.plan_reads(&[(entry, 0..u64::MAX)]), whole);
        assert!(cluster.plan_reads(&[(entry, 60_000..90_000)]).is_empty());
        assert!(cluster.plan_reads(&[(entry, 70_000..80_000)]).is_empty());
    }
    assert!(cluster.plan_reads(&[(2, 0..10)]).is_empty());
}

/// Literal streams of exact tile multiples, single bases at every tile edge, empty ranges and the
/// last base of the entry read back exactly.
#[test]
fn tile_multiple_literals() {
    for min_novel in [u32::MAX, 256] {
        multiple_literals(min_novel);
    }
}

fn multiple_literals(min_novel: u32) {
    let tile = 1_024u64;
    let options = DeltaOptions {
        tile_bases: tile as u32,
        min_novel,
        ..DeltaOptions::default()
    };
    let mut random = rng(21);
    let rep_bases = random_bases(&mut random, 3 * tile as usize);
    let rep = one_contig("rep", rep_bases.clone());
    let unrelated = random_bases(&mut random, 2 * tile as usize);
    let draft = vec![
        (b"a".to_vec(), random_bases(&mut random, tile as usize)),
        (b"b".to_vec(), rep_bases[..2 * tile as usize].to_vec()),
        (b"c".to_vec(), random_bases(&mut random, tile as usize - 1)),
        (b"d".to_vec(), Vec::new()),
    ];
    let members = vec![one_contig("unrelated", unrelated.clone()), draft.clone()];
    let stats = round_trip(&rep, &members, &options);
    let stored = stats.literal_bases + stats.novel_bases;
    assert!(stored >= 4 * tile - 1, "{stats:?}");
    let rep_view = borrowed(&rep);
    let views: Vec<Vec<(&[u8], &[u8])>> = members.iter().map(borrowed).collect();
    let member_views: Vec<EntryContigs<'_>> = views.iter().map(Vec::as_slice).collect();
    let encoded = encode_cluster(&rep_view, &member_views[..], &seeder(), &options).unwrap();
    let cluster = ClusterSequence::open(Arc::new(encoded.bytes)).unwrap();
    let mut out = Vec::new();
    let joined: Vec<u8> = draft.iter().flat_map(|(_, bases)| bases.clone()).collect();
    let expected = [rep_bases.clone(), unrelated, joined];
    for (entry, bases) in expected.iter().enumerate() {
        let length = bases.len() as u64;
        let edges = (0..=length / tile).map(|k| k * tile);
        for at in edges.flat_map(|edge| [edge.saturating_sub(1), edge]) {
            let range = at.min(length)..(at + 1).min(length);
            cluster.read_bases(entry, range.clone(), &mut out).unwrap();
            assert!(out[..] == bases[range.start as usize..range.end as usize]);
        }
        cluster.read_bases(entry, length..length, &mut out).unwrap();
        assert!(out.is_empty());
        assert!(cluster.read_bases(entry, 0..length + 1, &mut out).is_err());
    }
}

/// Accessory contigs that the representative lacks and many members share, in one batch and
/// across batches, join the shared reference once: later members copy them.
#[test]
fn shared_accessory_once() {
    let mut random = rng(22);
    let core = random_bases(&mut random, 30_000);
    let rep = one_contig("rep", core.clone());
    let plasmid = random_bases(&mut random, 12_000);
    let members: Vec<Entry> = (0..40)
        .map(|index| {
            let mut bases = core.clone();
            substitute(&mut bases, 0.0005, &mut random);
            let mut carried = plasmid.clone();
            substitute(&mut carried, 0.0005, &mut random);
            if index % 2 == 1 {
                carried = reverse_complement(&carried);
            }
            vec![
                (format!("m{index}").into_bytes(), bases),
                (format!("p{index}").into_bytes(), carried),
            ]
        })
        .collect();
    let shared = round_trip(&rep, &members, &DeltaOptions::default());
    let literal = DeltaOptions {
        min_novel: u32::MAX,
        ..DeltaOptions::default()
    };
    let separate = round_trip(&rep, &members, &literal);
    let total = |s: &ClusterStats| {
        s.directory_bytes + s.aux_bytes + s.rep_bytes + s.slice_bytes + s.literal_bytes
    };
    eprintln!("accessory: shared {shared:?}, literal {separate:?}");
    assert!(shared.novel_bases <= 13_000, "{shared:?}");
    assert!(shared.literal_bases < 2_000, "{shared:?}");
    assert!(
        total(&shared) * 5 < total(&separate),
        "{shared:?} {separate:?}"
    );
}

/// Circular plasmids cut at other places map both parts onto the representative.
#[test]
fn rotated_plasmids_exact() {
    let mut random = rng(23);
    let ring = random_bases(&mut random, 9_700);
    let rep = one_contig("rep", ring.clone());
    let members: Vec<Entry> = (0..12)
        .map(|index| {
            let cut = random.random_range(100..9_600);
            let mut rotated = [&ring[cut..], &ring[..cut]].concat();
            substitute(&mut rotated, 0.001, &mut random);
            if index % 3 == 0 {
                rotated = reverse_complement(&rotated);
            }
            one_contig(&format!("rotated_{index}"), rotated)
        })
        .collect();
    let stats = round_trip(&rep, &members, &DeltaOptions::default());
    assert!(
        stats.literal_bases + stats.novel_bases < 12 * 200,
        "{stats:?}"
    );
    let raw = 13 * 9_700 / 4;
    let stored = stats.rep_bytes + stats.slice_bytes + stats.literal_bytes;
    assert!(stored * 6 < raw, "{stats:?}");
}

/// Windows of exact clones, forward and reverse complemented and across a tile edge, copy the
/// reference and equal keys read equal bases; windows with a change or an N run copy nothing.
#[test]
fn exact_spans_copy() {
    let tile = 4_096u64;
    let options = DeltaOptions {
        tile_bases: tile as u32,
        ..DeltaOptions::default()
    };
    let mut random = rng(24);
    let rep_bases = random_bases(&mut random, 20_000);
    let rep = one_contig("rep", rep_bases.clone());
    let mut changed = rep_bases.clone();
    changed[9_000] = if changed[9_000] == b'A' { b'C' } else { b'A' };
    let mut gapped = rep_bases.clone();
    gapped[2_000..2_010].fill(b'N');
    let members = [
        one_contig("clone", rep_bases.clone()),
        one_contig("flipped", reverse_complement(&rep_bases)),
        one_contig("changed", changed),
        one_contig("gapped", gapped),
    ];
    let rep_view = borrowed(&rep);
    let views: Vec<Vec<(&[u8], &[u8])>> = members.iter().map(borrowed).collect();
    let member_views: Vec<EntryContigs<'_>> = views.iter().map(Vec::as_slice).collect();
    let encoded = encode_cluster(&rep_view, &member_views[..], &seeder(), &options).unwrap();
    let cluster = ClusterSequence::open(Arc::new(encoded.bytes)).unwrap();
    let span = |entry: usize, range: Range<u64>| cluster.exact_span(entry, range).unwrap();
    let forward = |start, end| {
        let reverse = false;
        Some(ExactSpan {
            reverse,
            start,
            end,
        })
    };
    for window in [1_000..3_000, 3_000..9_500, 0..20_000, 19_999..20_000] {
        let expected = forward(window.start, window.end);
        assert_eq!(span(0, window.clone()), expected);
        assert_eq!(span(1, window.clone()), expected, "{window:?}");
        let flipped = 20_000 - window.end..20_000 - window.start;
        let reverse = span(2, flipped.clone()).unwrap();
        assert!(reverse.reverse && reverse.start == window.start && reverse.end == window.end);
        let mut bases = Vec::new();
        cluster.read_bases(2, flipped, &mut bases).unwrap();
        assert!(
            bases == reverse_complement(&rep_bases[window.start as usize..window.end as usize])
        );
    }
    assert_eq!(span(3, 8_000..10_000), None);
    assert_eq!(span(3, 1_000..3_000), forward(1_000, 3_000));
    assert_eq!(span(4, 1_000..3_000), None);
    // The N run changes the first tile's piece, but not the windows of it that lie past the run.
    assert_eq!(span(4, 2_005..5_000), None);
    assert_eq!(span(4, 2_010..5_000), forward(2_010, 5_000));
    assert_eq!(span(4, 5_000..7_000), forward(5_000, 7_000));
    assert_eq!(span(1, 5..5), None);
}

/// Encodes `rep` and `members` as a whole-entry cluster.
fn encode_entries(rep: &Entry, members: &[Entry], options: &DeltaOptions) -> EncodedCluster {
    let views: Vec<Vec<(&[u8], &[u8])>> = members.iter().map(borrowed).collect();
    let member_views: Vec<EntryContigs<'_>> = views.iter().map(Vec::as_slice).collect();
    encode_cluster(&borrowed(rep), &member_views[..], &seeder(), options).unwrap()
}

/// Stored bytes of a cluster file.
fn total(stats: &ClusterStats) -> u64 {
    stats.directory_bytes
        + stats.aux_bytes
        + stats.rep_bytes
        + stats.slice_bytes
        + stats.literal_bytes
}

/// The nonempty slices of an open cluster in file order: tile, group and stored bytes.
fn listed(cluster: &ClusterSequence) -> Vec<(usize, usize, u32)> {
    let mut slices = Vec::new();
    for p in 0..cluster.page_at.len() {
        let page = cluster.dir_page(p).unwrap();
        let keys = page.slices.keys.iter().zip(&page.slices.lengths);
        slices.extend(keys.map(|(&(t, group), &length)| (t as usize, group as usize, length)));
    }
    slices.sort_unstable();
    slices
}

/// A cluster file with its header, or directory page `page` of it, changed by `edit`, and with
/// the body bytes `cut` (file offsets) left out, so a test damages both consistently.
fn rewrite(bytes: &[u8], edit: impl FnOnce(&mut PackHeader), cut: Range<u64>) -> Vec<u8> {
    let recode = |encoded: &mut Vec<u8>| {
        let mut header: PackHeader = postcard::from_bytes(&encoded[1..]).unwrap();
        edit(&mut header);
        encoded.truncate(1);
        postcard::to_io(&header, encoded).unwrap();
    };
    rewrite_block(bytes, recode, cut)
}

/// A cluster file with the encoded bytes of its directory changed by `edit` and the body bytes
/// `cut` (file offsets) left out.
fn rewrite_block(bytes: &[u8], edit: impl FnOnce(&mut Vec<u8>), cut: Range<u64>) -> Vec<u8> {
    let stored = u64::from_le_bytes(bytes[20..28].try_into().unwrap()) as usize;
    let mut encoded = decode_block(&bytes[32..32 + stored], BLOCK_LIMIT)
        .unwrap()
        .to_vec();
    edit(&mut encoded);
    let mut out = bytes[..32].to_vec();
    encode_block(&encoded, ENTRY_LEVEL, &mut out).unwrap();
    let written = (out.len() - 32) as u64;
    out[20..28].copy_from_slice(&written.to_le_bytes());
    let mut body = bytes[32 + stored..].to_vec();
    let body_at = (32 + stored) as u64;
    if !cut.is_empty() {
        body.drain((cut.start - body_at) as usize..(cut.end - body_at) as usize);
    }
    out.extend_from_slice(&body);
    out
}

/// A cluster file with directory page `page` changed by `edit`.
fn rewrite_page(bytes: &[u8], page: usize, edit: impl FnOnce(&mut StoredPage)) -> Vec<u8> {
    let cluster = ClusterSequence::open(Arc::new(bytes.to_vec())).unwrap();
    let at = cluster.page_at.get(page);
    let at = at.start as usize..at.end as usize;
    let raw = decode_block(&bytes[at.clone()], BLOCK_LIMIT).unwrap();
    let mut stored: StoredPage = postcard::from_bytes(&raw).unwrap();
    edit(&mut stored);
    let mut block = Vec::new();
    let raw = postcard::to_allocvec(&stored).unwrap();
    encode_block(&raw, ENTRY_LEVEL, &mut block).unwrap();
    let length = block.len() as u32;
    let body = [&bytes[..at.start], &block, &bytes[at.end..]].concat();
    rewrite(&body, |header| header.page_sizes[page] = length, 0..0)
}

/// A pack of unrelated plasmids and clones of its representative, in small tiles and groups,
/// lists few of its pairs of tile and group and reads back exactly. Opening fails when a slice
/// a member needs is missing, when a record names a wrong group or length, or counts are off.
#[test]
fn sparse_slices_checked() {
    let mut random = rng(25);
    let rep_bases = random_bases(&mut random, 6_000);
    // Secondary families each appear in 2 of 24 groups so they stay in reference with sparse slices.
    let families: Vec<Vec<u8>> = (0..10).map(|_| random_bases(&mut random, 6_000)).collect();
    let plasmids: Vec<Entry> = (0..48)
        .map(|at| match at {
            0 => one_contig("rep", rep_bases.clone()),
            _ if at % 2 == 1 => {
                let mut bases = rep_bases.clone();
                substitute(&mut bases, 0.002, &mut random);
                one_contig(&format!("clone_{at}"), bases)
            }
            2..=20 => {
                let mut bases = families[(at / 2) - 1].clone();
                substitute(&mut bases, 0.002, &mut random);
                one_contig(&format!("fam_{at}"), bases)
            }
            22..=40 => {
                let mut bases = families[(at / 2) - 11].clone();
                substitute(&mut bases, 0.002, &mut random);
                one_contig(&format!("fam_{at}"), bases)
            }
            _ => one_contig(&format!("p{at}"), random_bases(&mut random, 6_000)),
        })
        .collect();
    let options = DeltaOptions {
        tile_bases: 4_096,
        group: 2,
        ..DeltaOptions::default()
    };
    let stats = round_trip(&plasmids[0], &plasmids[1..], &options);
    let groups = 47usize.div_ceil(2);
    eprintln!(
        "sparse slices: {} of {} pairs, {stats:?}",
        stats.slices,
        stats.tiles * groups as u64
    );
    assert!(stats.slices * 4 < stats.tiles * groups as u64, "{stats:?}");
    let bytes = encode_entries(&plasmids[0], &plasmids[1..], &options).bytes;
    let cluster = ClusterSequence::open(Arc::new(bytes.clone())).unwrap();
    let slices = listed(&cluster);
    assert_eq!(slices.len() as u64, stats.slices);
    assert_eq!(cluster.page_at.len(), 1);
    // The page round trips, and clones fill every group of tile 0.
    assert_eq!(rewrite_page(&bytes, 0, |_| {}), bytes);
    assert_eq!(slices.iter().filter(|slice| slice.0 == 0).count(), groups);
    let open = |bytes: Vec<u8>| {
        ClusterSequence::open(Arc::new(bytes))
            .and_then(|c| c.verify_slices().map(|()| c))
            .err()
            .map(|e| e.to_string())
    };
    assert_eq!(open(bytes.clone()), None);
    // A slice of a tile that lacks some group, in a group that is not the last.
    let partial = (slices.iter().position(|s| s.1 + 1 < groups && s.0 > 1)).unwrap();
    let damaged = |edit: &dyn Fn(&mut StoredPage)| open(rewrite_page(&bytes, 0, edit));
    // A missing slice that a member's tiles need is damage.
    let missing = damaged(&|page| {
        page.slice_tiles[partial + 1] += page.slice_tiles[partial];
        page.slice_offs[partial + 1] +=
            page.slice_offs[partial] + u64::from(page.slice_lens[partial]);
        page.slice_tiles.remove(partial);
        page.slice_groups.remove(partial);
        page.slice_offs.remove(partial);
        page.slice_lens.remove(partial);
    });
    assert!(missing.unwrap().contains("cluster sequence slices"));
    // A record of a slice in another group, past the last group, or without bytes.
    let group = slices[partial].1 as u32;
    for wrong in [groups as u32, group + 1] {
        assert!(damaged(&|page| page.slice_groups[partial] = wrong).is_some());
    }
    assert!(damaged(&|page| page.slice_lens[partial] = 0).is_some());
    // A slice in the bytes of another tile, one of a tile past the last, and a list too long.
    assert!(damaged(&|page| page.slice_offs[partial] += 9_000).is_some());
    assert!(damaged(&|page| page.slice_tiles[partial] += 1_000).is_some());
    assert!(damaged(&|page| page.slice_lens.push(1)).is_some());
    // A member's tile list that names a tile past the reference.
    let tiles = cluster.rep_at.len() as i64;
    assert!(damaged(&|page| page.tile_steps[0] = zigzag(tiles) as u32).is_some());
}

/// Structure that block checksums cannot vouch for is checked: reserved header bytes, empty
/// tile extents, contig orders that are no permutation, trailing directory or slice bytes, a cut
/// last name, unknown piece flags, empty pieces and pieces of a member that overlap.
#[test]
fn structure_damage_refused() {
    let rep_bases = random_bases(&mut rng(32), 40_000);
    let rep = vec![
        (b"r0".to_vec(), rep_bases[..20_000].to_vec()),
        (b"r1".to_vec(), rep_bases[20_000..].to_vec()),
    ];
    let mut copy = rep_bases.clone();
    substitute(&mut copy, 0.002, &mut rng(33));
    let member = vec![
        (b"m0".to_vec(), copy[..15_000].to_vec()),
        (b"m1".to_vec(), copy[15_000..30_000].to_vec()),
        (b"m2".to_vec(), random_bases(&mut rng(34), 2_000)),
    ];
    let options = DeltaOptions {
        tile_bases: 4_096,
        min_novel: u32::MAX,
        ..DeltaOptions::default()
    };
    let bytes = encode_entries(&rep, &[member], &options).bytes;
    let open = |bytes: Vec<u8>| ClusterSequence::open(Arc::new(bytes));
    let cluster = open(bytes.clone()).unwrap();
    let page = cluster.dir_page(0).unwrap();
    let mut flagged = bytes.clone();
    flagged[28] = 1;
    assert!(open(flagged).is_err());
    // Extents of a reference tile and a literal tile of zero bytes, their bytes cut.
    let tile = cluster.rep_at.get(1);
    assert!(open(rewrite(&bytes, |d| d.rep_tiles[1] = 0, tile)).is_err());
    let literal = cluster.lit_tiles.get(0);
    let empty = |d: &mut PackHeader| d.literal_tiles[0] = 0;
    assert!(
        open(rewrite(&bytes, empty, literal))
            .and_then(|c| c.read_bases(1, 0..c.slot_len(1)?, &mut Vec::new()))
            .is_err()
    );
    // A corrupt shared Markov model is refused when a tile needs it.
    let corrupt = open(rewrite(&bytes, |d| d.model_zstd = vec![9], 0..0)).unwrap();
    assert!(corrupt.models().is_err());
    // A contig order must name each contig once.
    let table = |bytes: Vec<u8>| open(bytes).and_then(|cluster| cluster.table(1));
    let order = |order: Vec<u32>| move |page: &mut StoredPage| page.metas[1].input_order = order;
    assert!(table(rewrite_page(&bytes, 0, order(vec![2, 0, 1]))).is_ok());
    assert!(table(rewrite_page(&bytes, 0, order(vec![0, 0, 1]))).is_err());
    assert!(table(rewrite_page(&bytes, 0, order(vec![0, 1]))).is_err());
    // A page names as many entries as it has members, and the representative of the header.
    assert!(table(rewrite_page(&bytes, 0, |page| drop(page.metas.pop()))).is_err());
    assert!(table(rewrite_page(&bytes, 0, |page| page.metas.swap(0, 1))).is_err());
    assert!(open(rewrite_block(&bytes, |encoded| encoded.push(0), 0..0)).is_err());
    // The last name in a trailing name chunk keeps its newline.
    let replace_chunk = |lines: &'static [u8]| {
        let mut stored = Vec::new();
        encode_block(lines, ENTRY_LEVEL, &mut stored).unwrap();
        let old = {
            let page = cluster.dir_page(0).unwrap();
            let contigs = page.contigs.as_ref().unwrap();
            contigs.name_at.get(contigs.name_firsts[1] as usize)
        };
        // The chunk of the member is the last of the file.
        assert_eq!(old.end, bytes.len() as u64);
        let out = rewrite_page(&bytes, 0, |page| page.name_chunks[1] = stored.len() as u32);
        let names = |header: &mut PackHeader| {
            header.names_bytes = header.names_bytes + stored.len() as u64 - (old.end - old.start);
        };
        let mut out = rewrite(&out, names, 0..0);
        out.truncate(out.len() - (old.end - old.start) as usize);
        out.extend_from_slice(&stored);
        out
    };
    let named = open(replace_chunk(b"m0\nm1\nm2\n")).unwrap();
    assert_eq!(named.contig_names(1).unwrap(), [&b"m0"[..], b"m1", b"m2"]);
    let cut = open(replace_chunk(b"m0\nm1\nm2")).unwrap();
    assert!(cut.contig_names(1).is_err());
    // Slices: a stored slice decodes alone, and not cut, longer or as one of another group.
    let t = (0..cluster.rep_at.len())
        .find(|&t| {
            let slice = cluster.decode_slice(Block::Slice(t, 0), Some(&page));
            slice.is_ok_and(|slice| slice.pieces().len() >= 2)
        })
        .unwrap();
    let stored = cluster.stored(Block::Slice(t, 0));
    let raw = decode_block(
        &bytes[stored.start as usize..stored.end as usize],
        BLOCK_LIMIT,
    )
    .unwrap();
    let restored = |encoded: &[u8], group: usize| {
        let mut block = Vec::new();
        encode_block(encoded, ENTRY_LEVEL, &mut block).unwrap();
        cluster
            .decode_slice_block((t, group), &block, Some(&page))
            .is_ok()
    };
    assert!(restored(&raw, 0));
    assert!(!restored(&raw, 1), "a member of another group is refused");
    assert!(
        !restored(&raw[..raw.len() - 1], 0),
        "a cut slice is refused"
    );
    assert!(!restored(&[&raw[..], &[0]].concat(), 0));
    assert!(
        cluster
            .decode_slice_block((t, 0), &[], Some(&page))
            .is_err()
    );
}

/// An open cluster holds its header alone, whatever its members, and a decoded page counts the
/// capacity of every table of its members.
#[test]
fn resident_directory_bytes() {
    let rep_bases = random_bases(&mut rng(35), 64_000);
    let rep = one_contig("rep", rep_bases.clone());
    let open = |count: u64| {
        let members: Vec<Entry> = (0..count)
            .map(|index| {
                let mut bases = rep_bases.clone();
                substitute(&mut bases, 0.001, &mut rng(100 + index));
                (bases.chunks(1_000).enumerate())
                    .map(|(at, piece)| (format!("m{index}_{at}").into_bytes(), piece.to_vec()))
                    .collect()
            })
            .collect();
        let options = DeltaOptions {
            tile_bases: 4_096,
            ..DeltaOptions::default()
        };
        let encoded = encode_entries(&rep, &members, &options);
        let meta = encoded.stats.directory_bytes;
        (
            ClusterSequence::open(Arc::new(encoded.bytes)).unwrap(),
            meta,
        )
    };
    let (mut resident, mut decoded) = (Vec::new(), Vec::new());
    for count in [8, 32, 96] {
        let (cluster, meta) = open(count);
        assert_eq!(cluster.meta_bytes(), meta);
        let page = cluster.dir_page(0).unwrap();
        let tables = &page.contigs.as_ref().unwrap().tables;
        let floor = tables.iter().map(|t| t.memory_bytes()).sum::<usize>()
            + 4 * page.lengths.len()
            + 2 * (page.index.tiles.len() + page.index.bounds.len());
        assert!(page.bytes >= floor, "{} {floor}", page.bytes);
        resident.push(cluster.resident_bytes() - cluster.held_pages.len());
        decoded.push(page.bytes);
    }
    eprintln!("open {resident:?} B, first page {decoded:?} B");
    assert!(resident[2] < resident[0] + 256, "{resident:?}");
    assert!(decoded[1] > 2 * decoded[0], "{decoded:?}");
    assert!(
        decoded[2] < 2 * decoded[1],
        "a page holds one group: {decoded:?}"
    );
}

/// A window of one member of a large cluster decodes the page of its group alone, a page that
/// the decoded cache cannot keep stays while its entry is open, and both read the same bases.
#[test]
fn entry_pages_lazy() {
    let mut random = rng(0x1a27);
    let rep = random_bases(&mut random, 60_000);
    let members = clonal_strains(&rep, 200, &mut random);
    let encoded = encode_entries(&one_contig("rep", rep), &members, &DeltaOptions::default());
    let (bytes, meta) = (Arc::new(encoded.bytes), encoded.stats.directory_bytes);
    for budget in [CACHE_BYTES, 0] {
        let id = ClusterSequence::next_id();
        let cache = DecodedCache::new(budget);
        let cluster =
            Arc::new(ClusterSequence::open_in(bytes.clone(), meta, id, cache.clone()).unwrap());
        assert_eq!(cluster.page_at.len(), 200usize.div_ceil(ENTRY_PAGE));
        assert!((0..5).all(|p| cluster.cached_page(p).is_none()));
        let entry = 1 + 2 * ENTRY_PAGE;
        let packed = crate::index::PackedSequence::from_cluster(cluster.clone(), entry).unwrap();
        let decoded: Vec<usize> = (0..5)
            .filter(|&p| cluster.cached_page(p).is_some())
            .collect();
        assert_eq!(decoded, [2], "budget {budget}");
        let mut out = Vec::new();
        packed.read(0, 20_000..24_000, &mut out).unwrap();
        assert!(out == members[entry - 1][0].1[20_000..24_000]);
        drop(packed);
        assert_eq!(cluster.cached_page(2).is_some(), budget > 0);
    }
}

/// A pack of 1,024 unrelated short plasmids, the largest pack of small entries, lists only its
/// nonempty slices: directory and resident slice table grow with them, not with all pairs.
#[test]
fn pack_directory_sparse() {
    let mut random = rng(30);
    let plasmids: Vec<Entry> = (0..1_024)
        .map(|at| {
            let name = format!("NZ_CP{:06}.1", 200_000 + at);
            one_contig(&name, random_bases(&mut random, 8_000))
        })
        .collect();
    let encoded = encode_entries(&plasmids[0], &plasmids[1..], &DeltaOptions::default());
    let stats = encoded.stats;
    let cluster = ClusterSequence::open(Arc::new(encoded.bytes)).unwrap();
    let (tiles, groups) = (stats.tiles, 1_023u64.div_ceil(48));
    let pages = (0..cluster.page_at.len()).map(|p| cluster.dir_page(p).unwrap());
    let resident: usize = pages.map(|page| page.slices.resident_bytes()).sum();
    eprintln!(
        "1,024 plasmids: {} tiles, {} of {} pairs stored, slice table {resident} B, \
         directory {} B, {stats:?}",
        tiles,
        stats.slices,
        tiles * groups,
        stats.directory_bytes
    );
    assert_eq!(resident as u64, 20 * stats.slices);
    assert!(stats.slices < 2 * tiles + groups, "{stats:?}");
    assert!(
        stats.directory_bytes + stats.aux_bytes < 64 * 1_024,
        "{stats:?}"
    );
    let mut out = Vec::new();
    for entry in [0, 1, 511, 1_023] {
        cluster.read(entry, 0, 0..8_000, &mut out).unwrap();
        assert!(out == plasmids[entry][0].1);
    }
}

/// A slot pack stores clean sequences without names or ambiguity runs: slots read back in upper
/// case with ambiguity bytes as A, clones copy the reference exactly, and plans cover reads.
#[test]
fn slot_pack_exact() {
    let mut random = rng(26);
    let rep = random_bases(&mut random, 30_000);
    let mut changed = rep.clone();
    substitute(&mut changed, 0.002, &mut random);
    let mut ambiguous = changed.clone();
    ambiguous[3_000..3_200].fill(b'N');
    ambiguous[9_000] = b'R';
    ambiguous[12_000..14_000].make_ascii_lowercase();
    let shared_novel = random_bases(&mut random, 7_000);
    let slots = [
        rep.clone(),
        changed,
        reverse_complement(&rep),
        shared_novel.clone(),
        ambiguous,
        Vec::new(),
        [&rep[20_000..], &random_bases(&mut random, 3_000)[..]].concat(),
        shared_novel,
    ];
    let views: Vec<&[u8]> = slots.iter().map(Vec::as_slice).collect();
    let options = DeltaOptions::default();
    let encoded = encode_slots(&rep, &views[..], &seeder(), &options).unwrap();
    let stats = encoded.stats;
    let entries: Vec<Entry> = (slots.iter().enumerate())
        .map(|(at, bases)| one_contig(&format!("contig_{at}"), bases.clone()))
        .collect();
    let whole = encode_entries(&one_contig("rep", rep.clone()), &entries, &options).stats;
    eprintln!("slot pack {stats:?}, whole entries {whole:?}");
    assert!(
        stats.directory_bytes < whole.directory_bytes,
        "{stats:?} {whole:?}"
    );
    let cluster = ClusterSequence::open(Arc::new(encoded.bytes)).unwrap();
    assert!(cluster.slot_pack() && cluster.entry_count() == slots.len() + 1);
    for slot in 0..=slots.len() {
        let all = 0..cluster.slot_len(slot).unwrap();
        let plan = cluster.plan_slot_reads(&[(slot, all.clone())]);
        assert!(plan.is_empty() == all.is_empty(), "slot {slot}");
        assert_eq!(plan, cluster.plan_reads(&[(slot, all)]));
    }
    assert!(cluster.table(1).is_err() && cluster.contig_names(0).is_err());
    assert!(matches!(cluster.table(10), Err(IndexError::NoEntry(10))));
    assert!(cluster.open_entry(1).is_err());
    let (mut out, mut bases_read) = (Vec::new(), Vec::new());
    for (slot, bases) in std::iter::once(&rep).chain(&slots).enumerate() {
        let clean: Vec<u8> = (bases.iter())
            .map(|&byte| b"ACGT"[usize::from(base_code(byte).unwrap_or(0))])
            .collect();
        let length = bases.len() as u64;
        assert_eq!(cluster.slot_len(slot).unwrap(), length);
        cluster.read_slot(slot, 0..length, &mut out).unwrap();
        assert!(out == clean, "slot {slot} differs");
        for _ in 0..6 {
            let start = random.random_range(0..=length);
            let end = random.random_range(start..=length);
            cluster.read_slot(slot, start..end, &mut out).unwrap();
            assert!(out[..] == clean[start as usize..end as usize]);
            cluster
                .read_bases(slot, start..end, &mut bases_read)
                .unwrap();
            assert_eq!(out, bases_read);
        }
        assert!(cluster.read_slot(slot, 0..length + 1, &mut out).is_err());
        let whole = cluster.whole_blocks(slot).unwrap().unwrap();
        let mut unpacked = Vec::new();
        unpack_blocks(&whole, 0..length, &mut unpacked);
        assert!(unpacked == clean);
    }
    let forward = |start, end| {
        let reverse = false;
        Some(ExactSpan {
            reverse,
            start,
            end,
        })
    };
    assert_eq!(
        cluster.exact_slot_span(1, 1_000..9_000).unwrap(),
        forward(1_000, 9_000)
    );
    let flipped = cluster.exact_slot_span(3, 1_000..9_000).unwrap().unwrap();
    assert!(flipped.reverse && (flipped.start, flipped.end) == (21_000, 29_000));
    assert_eq!(
        cluster.exact_slot_span(7, 0..10_000).unwrap(),
        forward(20_000, 30_000)
    );
    assert_eq!(cluster.exact_slot_span(5, 3_000..3_200).unwrap(), None);
    // Shared novel bases join the reference after the representative and copy it exactly,
    // while lone uncopied tails (slot 7 after 10,000) move to pooled literals.
    assert_eq!(
        cluster.exact_slot_span(4, 0..7_000).unwrap(),
        forward(30_000, 37_000)
    );
    assert_eq!(
        cluster.exact_slot_span(8, 0..7_000).unwrap(),
        forward(30_000, 37_000)
    );
    assert_eq!(cluster.exact_slot_span(7, 10_000..13_000).unwrap(), None);
    assert!(cluster.exact_slot_span(10, 0..1).is_err());
}

/// Plasmids of shared backbones with inserts of mobile elements, which the representative
/// carries twice, and cargo genes. Each one is built of `bases` and inserted copies.
fn mosaic_plasmids(seed: u64) -> (Entry, Vec<Entry>) {
    let mut random = rng(seed);
    let elements: Vec<Vec<u8>> = [1_300, 800, 1_500, 3_000, 2_500]
        .iter()
        .map(|&length| random_bases(&mut random, length))
        .collect();
    let families: Vec<Vec<u8>> = (0..4).map(|_| random_bases(&mut random, 20_000)).collect();
    let rep_bases = [
        &families[0][..10_000],
        &elements[0][..],
        &elements[3][..],
        &elements[0][..],
        &families[0][10_000..],
        &elements[1][..],
        &reverse_complement(&elements[1])[..],
    ]
    .concat();
    let rep = one_contig("rep", rep_bases);
    let members: Vec<Entry> = (0..40)
        .map(|index| {
            let mut backbone = families[random.random_range(0..4)].clone();
            substitute(&mut backbone, 0.002, &mut random);
            let mut cuts: Vec<usize> = (0..random.random_range(2..5))
                .map(|_| random.random_range(500..19_500))
                .collect();
            cuts.sort_unstable();
            let mut bases = Vec::new();
            let mut at = 0;
            for cut in cuts {
                bases.extend_from_slice(&backbone[at..cut]);
                let mut insert = elements[random.random_range(0..5)].clone();
                substitute(&mut insert, 0.001, &mut random);
                if random.random_bool(0.5) {
                    insert = reverse_complement(&insert);
                }
                bases.extend_from_slice(&insert);
                at = cut;
            }
            bases.extend_from_slice(&backbone[at..]);
            one_contig(&format!("mosaic_{index}"), bases)
        })
        .collect();
    (rep, members)
}

/// Repeat rescue maps the inserts of mobile elements onto the copies of the representative
/// instead of adding them again, stores fewer bytes and rebuilds every plasmid exactly. Without
/// repeated seeds it changes no byte.
#[test]
fn repeat_rescue_mosaic() {
    let (rep, members) = mosaic_plasmids(31);
    let rescue = DeltaOptions {
        repeat_rescue: true,
        ..DeltaOptions::default()
    };
    let plain = round_trip(&rep, &members, &DeltaOptions::default());
    let rescued = round_trip(&rep, &members, &rescue);
    let raw = (std::iter::once(&rep).chain(&members))
        .map(|entry| entry[0].1.len() as u64)
        .sum::<u64>()
        / 4;
    let ratio = |stats: &ClusterStats| raw as f64 / total(stats) as f64;
    eprintln!(
        "mosaic: raw {raw} B, plain {} B ratio {:.2}, rescue {} B ratio {:.2}\n{plain:?}\n{rescued:?}",
        total(&plain),
        ratio(&plain),
        total(&rescued),
        ratio(&rescued)
    );
    assert!(
        total(&rescued) * 10 < total(&plain) * 9,
        "{plain:?} {rescued:?}"
    );
    assert!(
        (rescued.novel_bases + rescued.literal_bases) * 10
            < (plain.novel_bases + plain.literal_bases) * 8,
        "{plain:?} {rescued:?}"
    );
    let small = DeltaOptions {
        tile_bases: 4_096,
        group: 4,
        ..rescue
    };
    round_trip(&rep, &members, &small);
    let rep_bases = random_bases(&mut rng(14), 64_000);
    let strains = clonal_strains(&rep_bases, 40, &mut rng(15));
    let rep = one_contig("rep", rep_bases);
    let off = encode_entries(&rep, &strains, &DeltaOptions::default()).bytes;
    assert!(encode_entries(&rep, &strains, &rescue).bytes == off);
}

/// A seed seen again keeps its first places and strands in reference order, also across a
/// stretch absorbed later, up to `MAX_COPIES`, and stays repeated past them.
#[test]
fn repeat_copies_kept() {
    let seeder = seeder();
    let mut random = rng(27);
    let unit = random_bases(&mut random, 600);
    let flank = random_bases(&mut random, 2_000);
    let rep_bases = [
        &flank[..],
        &unit[..],
        &flank[1_000..],
        &reverse_complement(&unit)[..],
    ]
    .concat();
    let rep = [(&b"rep"[..], &rep_bases[..])];
    let mut reference = Reference::new(&rep, &seeder, true).unwrap();
    assert!(
        Reference::new(&rep, &seeder, false)
            .unwrap()
            .copies
            .is_none()
    );
    let rep_length = reference.length();
    let mut fresh = Reference::after(&reference);
    let mut unit_seeds = Vec::new();
    seeder.seeds(&unit, |kmer| {
        if let Some(seed) = Seed::from_kmer(kmer) {
            unit_seeds.push(seed);
        }
    });
    let codes: Vec<u8> = unit.iter().map(|&b| base_code(b).unwrap()).collect();
    for _ in 0..MAX_COPIES {
        fresh.append(&codes, &unit_seeds).unwrap();
    }
    fresh.orient();
    reference.absorb(fresh).unwrap();
    let k = reference.k;
    let kmer = unit_seeds[unit_seeds.len() / 2];
    let copies = &reference.copies.as_ref().unwrap()[&kmer.hash()];
    assert_eq!(reference.seeds[&kmer.hash()].0, REPEATED);
    assert_eq!(copies.len(), MAX_COPIES);
    assert_eq!(copies[0], (2_000 + kmer.position() as u32, kmer.reverse()));
    let codes_at = |at: u64| &reference.forward[at as usize..(at + k) as usize];
    let seed = &codes[kmer.position() as usize..(kmer.position() + k) as usize];
    for pair in copies.windows(2) {
        assert!(pair[0].0 < pair[1].0, "{copies:?}");
    }
    for &(position, flipped) in copies {
        let position = u64::from(position);
        let expected = match flipped == kmer.reverse() {
            true => seed.to_vec(),
            false => seed.iter().rev().map(|&code| 3 - code).collect(),
        };
        assert_eq!(codes_at(position), &expected[..], "{position} {flipped}");
        if position >= rep_length {
            assert_eq!((position - rep_length - kmer.position()) % 600, 0);
        }
    }
    let last = u64::from(copies[MAX_COPIES - 1].0);
    assert!(
        last < rep_length + (MAX_COPIES as u64 - 1) * 600,
        "{copies:?}"
    );
}

/// Counts the rounds of reads of a source and the ranges each reads.
struct Counted {
    bytes: Vec<u8>,
    cost: ReadCost,
    rounds: std::sync::Mutex<Vec<Vec<Range<u64>>>>,
}

impl Counted {
    fn new(bytes: &[u8], cost: ReadCost) -> Arc<Self> {
        Arc::new(Self {
            bytes: bytes.to_vec(),
            cost,
            rounds: Default::default(),
        })
    }

    /// The rounds of reads since the last call and the bytes they fetched.
    fn take(&self) -> (usize, u64) {
        let rounds = std::mem::take(&mut *self.rounds.lock().unwrap());
        let bytes = rounds.iter().flatten().map(|r| r.end - r.start).sum();
        (rounds.len(), bytes)
    }
}

impl ReadAt for Counted {
    fn read_exact_at(&self, offset: u64, buffer: &mut [u8]) -> std::io::Result<()> {
        self.rounds
            .lock()
            .unwrap()
            .push(std::iter::once(offset..offset + buffer.len() as u64).collect());
        self.bytes.read_exact_at(offset, buffer)
    }

    fn size(&self) -> u64 {
        self.bytes.len() as u64
    }

    fn read_cost(&self) -> ReadCost {
        self.cost
    }

    /// A file on CephFS takes advice, which must not replace its joined reads.
    fn kernel_advice(&self) -> bool {
        self.cost == ReadCost::Network
    }

    fn read_ranges_at(&self, ranges: &mut [(u64, &mut [u8])]) -> std::io::Result<()> {
        let round = (ranges.iter()).map(|(at, buffer)| *at..*at + buffer.len() as u64);
        self.rounds.lock().unwrap().push(round.collect());
        for (offset, buffer) in ranges {
            self.bytes.read_exact_at(*offset, buffer)?;
        }
        Ok(())
    }
}

/// A source whose first round of reads fails if `fail` is set, and that holds every round back
/// until all `threads` asked for bases.
struct Gated {
    inner: Arc<Counted>,
    asked: AtomicUsize,
    threads: usize,
    fail: AtomicBool,
}

impl ReadAt for Gated {
    fn read_exact_at(&self, offset: u64, buffer: &mut [u8]) -> std::io::Result<()> {
        self.inner.read_exact_at(offset, buffer)
    }

    fn size(&self) -> u64 {
        self.inner.size()
    }

    fn read_cost(&self) -> ReadCost {
        self.inner.read_cost()
    }

    fn read_ranges_at(&self, ranges: &mut [(u64, &mut [u8])]) -> std::io::Result<()> {
        while self.asked.load(Ordering::SeqCst) < self.threads {
            std::thread::yield_now();
        }
        match self.fail.swap(false, Ordering::SeqCst) {
            true => Err(std::io::Error::other("transient")),
            false => self.inner.read_ranges_at(ranges),
        }
    }
}

/// Threads that read members of one group at once read each stored block once, and a failed
/// read fails its own thread only: the threads that waited for it read for themselves.
#[test]
fn threads_share_blocks() {
    const THREADS: usize = 8;
    let mut random = rng(0xf11);
    let rep = random_bases(&mut random, 20_000);
    let members = clonal_strains(&rep, THREADS, &mut random);
    let options = DeltaOptions::default();
    let encoded = encode_entries(&one_contig("rep", rep), &members, &options);
    let read_all = |fail: bool| {
        let inner = Counted::new(&encoded.bytes, ReadCost::Request);
        let source = Arc::new(Gated {
            inner: inner.clone(),
            asked: AtomicUsize::new(0),
            threads: THREADS,
            fail: AtomicBool::new(fail),
        });
        let cluster = ClusterSequence::open(source.clone()).unwrap();
        inner.take();
        let failed = std::thread::scope(|scope| {
            let threads: Vec<_> = (1..=THREADS)
                .map(|entry| {
                    let (cluster, source) = (&cluster, &source);
                    scope.spawn(move || {
                        source.asked.fetch_add(1, Ordering::SeqCst);
                        let mut out = Vec::new();
                        let read = cluster.read_bases(
                            entry,
                            0..cluster.slot_len(entry).unwrap(),
                            &mut out,
                        );
                        (entry, read.map(|()| out))
                    })
                })
                .collect();
            let reads = threads.into_iter().map(|thread| thread.join().unwrap());
            reads
                .filter(|(entry, read)| match read {
                    Ok(bases) => {
                        let contigs = members[entry - 1].iter().map(|(_, bases)| &bases[..]);
                        assert!(*bases == contigs.collect::<Vec<_>>().concat(), "{entry}");
                        false
                    }
                    Err(_) => true,
                })
                .count()
        });
        assert!(lock(&cluster.flights).is_empty());
        (failed, inner.take().1)
    };
    let body = encoded.stats.rep_bytes + encoded.stats.slice_bytes + encoded.stats.literal_bytes;
    let (failed, bytes) = read_all(false);
    assert!(failed == 0 && bytes <= body, "{bytes} of {body}");
    assert_eq!(read_all(true).0, 1);
}

/// How a cluster that follows `OTHER_BYTES` of another sequence in its file is stored: on one
/// source of a cost, or over a remote rest with a local pin of its header, of other bytes (as
/// a range or as pages) or of all of it.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum Backing {
    Uniform(ReadCost),
    Header,
    Unrelated,
    Pages,
    Complete,
}

const OTHER_BYTES: usize = 8_192;

/// The cluster file `bytes` in a slice of its file as `backing` stores it, and the counted
/// sources below: the rest, then the pin.
fn backed(bytes: &[u8], header: u64, backing: Backing) -> (Arc<dyn ReadAt>, Vec<Arc<Counted>>) {
    use crate::storage::{PinnedPages, PinnedSource, SliceSource};
    let mut file = random_bases(&mut rng(31), OTHER_BYTES);
    file.extend_from_slice(bytes);
    let cluster = OTHER_BYTES as u64..file.len() as u64;
    let cost = match backing {
        Backing::Uniform(cost) => cost,
        _ => ReadCost::Request,
    };
    let rest = Counted::new(&file, cost);
    let part = |range: &Range<u64>| &file[range.start as usize..range.end as usize];
    let pinned = |range: Range<u64>| {
        let pin = Counted::new(part(&range), ReadCost::Local);
        let source = PinnedSource::new(pin.clone(), range, rest.clone());
        (Arc::new(source) as Arc<dyn ReadAt>, pin)
    };
    let (top, pin) = match backing {
        Backing::Uniform(_) => (rest.clone() as Arc<dyn ReadAt>, None),
        Backing::Header => {
            let (top, pin) = pinned(cluster.start..cluster.start + header);
            (top, Some(pin))
        }
        Backing::Unrelated => {
            let (top, pin) = pinned(0..4_096);
            (top, Some(pin))
        }
        Backing::Pages => {
            let pages = [part(&(0..1_024)), part(&(4_096..5_120))].concat();
            let pin = Counted::new(&pages, ReadCost::Local);
            let source = PinnedPages::new(pin.clone(), vec![0, 4_096], 1_024, rest.clone());
            (Arc::new(source) as Arc<dyn ReadAt>, Some(pin))
        }
        Backing::Complete => {
            let (top, pin) = pinned(cluster.clone());
            (top, Some(pin))
        }
    };
    let source = Arc::new(SliceSource::new(top, cluster).unwrap());
    (source, std::iter::once(rest).chain(pin).collect())
}

/// A short window of a member of short contigs from far apart in the representative reads the
/// reference tile its pieces copy in a second round only when all cluster bytes are local.
/// Other backings, even with a local header or other pin, read every candidate in one round.
#[test]
fn local_reps_lazy() {
    let options = DeltaOptions {
        tile_bases: 4_096,
        ..DeltaOptions::default()
    };
    let rep_bases = random_bases(&mut rng(28), 80_000);
    let rep = one_contig("rep", rep_bases.clone());
    let member: Entry = (0..8)
        .map(|at| {
            let start = at * 9_000 + 500;
            (
                format!("c{at}").into_bytes(),
                rep_bases[start..start + 900].to_vec(),
            )
        })
        .collect();
    let encoded = encode_entries(&rep, &[member], &options);
    let (bytes, header) = (encoded.bytes, encoded.stats.directory_bytes);
    let window = 1_000..1_400;
    let expected = &rep_bases[9_600..10_000];
    let mut out = Vec::new();
    for backing in [
        Backing::Uniform(ReadCost::Local),
        Backing::Uniform(ReadCost::Network),
        Backing::Uniform(ReadCost::Request),
        Backing::Header,
        Backing::Unrelated,
        Backing::Pages,
        Backing::Complete,
    ] {
        let lazy = matches!(
            backing,
            Backing::Uniform(ReadCost::Local) | Backing::Complete
        );
        // The source that serves body reads; the others must read nothing.
        let serving = usize::from(backing == Backing::Complete);
        let (source, counters) = backed(&bytes, header, backing);
        let take = || -> Vec<(usize, u64)> { counters.iter().map(|c| c.take()).collect() };
        let alone = |rounds: usize, fetched: u64| -> Vec<(usize, u64)> {
            let mut all = vec![(0, 0); counters.len()];
            all[serving] = (rounds, fetched);
            all
        };
        let cluster = ClusterSequence::open(source.clone()).unwrap();
        assert_eq!(cluster.local, lazy, "{backing:?}");
        let blocks = cluster.blocks(1, &window);
        let size = |block: &Block| {
            let stored = cluster.stored(*block);
            stored.end - stored.start
        };
        let candidates: Vec<usize> = (blocks.iter())
            .filter_map(|block| match block {
                Block::Rep(t) => Some(*t),
                _ => None,
            })
            .collect();
        assert!(candidates.len() >= 4, "{candidates:?}");
        let others: u64 = (blocks.iter())
            .filter(|block| !matches!(block, Block::Rep(_)))
            .map(size)
            .sum();
        let all: u64 = blocks.iter().map(size).sum();
        let planned = cluster.plan_reads(&[(1, window.clone())]);
        let covered = |t: &usize| {
            let tile = cluster.rep_at.get(*t);
            (planned.iter()).any(|r| r.start <= tile.start && tile.end <= r.end)
        };
        assert!(candidates.iter().all(covered), "plans stay one round");
        // Cold: two rounds of the slices and one tile, or one round of every candidate.
        take();
        cluster.read_bases(1, window.clone(), &mut out).unwrap();
        assert!(out == expected, "{backing:?}");
        let cold = match lazy {
            true => alone(2, others + size(&Block::Rep(2))),
            false => alone(1, all),
        };
        assert_eq!(take(), cold, "{backing:?}");
        // Warm: both local and remote rep tiles hit DecodedCache with zero reads.
        cluster.read_bases(1, window.clone(), &mut out).unwrap();
        assert!(out == expected);
        assert_eq!(take(), alone(0, 0), "{backing:?}");
        // After reading entry 0: cached rep tiles serve member 1 in one slice round.
        let cluster = ClusterSequence::open(source).unwrap();
        cluster.read_bases(0, 0..80_000, &mut out).unwrap();
        take();
        cluster.read_bases(1, window.clone(), &mut out).unwrap();
        assert!(out == expected);
        assert_eq!(take(), alone(1, others), "{backing:?}");
    }
}

/// A source that keeps the range of every read, single or batched.
struct Reads {
    bytes: Vec<u8>,
    reads: std::sync::Mutex<Vec<Range<u64>>>,
}

impl ReadAt for Reads {
    fn read_exact_at(&self, offset: u64, buffer: &mut [u8]) -> std::io::Result<()> {
        let end = offset + buffer.len() as u64;
        self.reads.lock().unwrap().push(offset..end);
        self.bytes.read_exact_at(offset, buffer)
    }

    fn size(&self) -> u64 {
        self.bytes.len() as u64
    }

    fn read_ranges_at(&self, ranges: &mut [(u64, &mut [u8])]) -> std::io::Result<()> {
        for (offset, buffer) in ranges {
            self.read_exact_at(*offset, buffer)?;
        }
        Ok(())
    }
}

/// A cluster opens from the length its record gives with one read of its header and directory,
/// reads exactly, and refuses any other length or a damaged directory block.
#[test]
fn open_reads_once() {
    let mut random = rng(0x0e1);
    let rep = random_bases(&mut random, 30_000);
    let members = clonal_strains(&rep, 4, &mut random);
    let encoded = encode_entries(&one_contig("rep", rep), &members, &DeltaOptions::default());
    let meta = encoded.stats.directory_bytes;
    let source = Arc::new(Reads {
        bytes: encoded.bytes.clone(),
        reads: Default::default(),
    });
    let cluster =
        ClusterSequence::open_with_id(source.clone(), meta, ClusterSequence::next_id()).unwrap();
    let reads = source.reads.lock().unwrap().clone();
    assert!(reads.len() == 1 && reads[0] == (0..meta), "{reads:?}");
    assert_eq!(cluster.meta_bytes(), meta);
    let mut out = Vec::new();
    cluster
        .read_bases(2, 0..cluster.slot_len(2).unwrap(), &mut out)
        .unwrap();
    assert!(
        out == members[1]
            .iter()
            .map(|(_, b)| &b[..])
            .collect::<Vec<_>>()
            .concat()
    );
    for wrong in [
        0,
        HEADER_BYTES - 1,
        HEADER_BYTES,
        meta - 1,
        meta + 1,
        u64::MAX,
    ] {
        assert!(
            ClusterSequence::open_with_id(source.clone(), wrong, 0).is_err(),
            "{wrong}"
        );
    }
    let mut damaged = encoded.bytes[..meta as usize].to_vec();
    damaged[HEADER_BYTES as usize + 3] ^= 1;
    let body = Arc::new(encoded.bytes.clone());
    let Err(error) = ClusterSequence::from_meta(body.clone(), &damaged, 0) else {
        panic!("a damaged directory block opens");
    };
    assert!(matches!(error, IndexError::Checksum(_)), "{error}");
    assert!(ClusterSequence::from_meta(body, &encoded.bytes[..meta as usize - 1], 0).is_err());
}

/// Bases of a 2-bit view of one or more lent tiles, as upper case ASCII.
fn unpacked(view: CleanPackedView<'_>) -> Vec<u8> {
    let mut out = Vec::with_capacity(view.len);
    let mut left = view.len;
    let mut offset = view.first_base_offset;
    for &codes in view.chunks {
        let cap = codes.len() * 4;
        let take = left.min(cap.saturating_sub(offset));
        for base in offset..offset + take {
            out.push(b"ACGT"[usize::from((codes[base / 4] >> (2 * (base % 4))) & 3)]);
        }
        left -= take;
        offset = 0;
    }
    out
}

/// Windows copying up to 4 contiguous reference tiles without edits lend directly (including cold
/// mapped `BLOCK_RAW` tiles without caching and both strands via `lend_copy_oriented`). Unmapped
/// cold tiles, edited/ambiguous windows, and >4-tile spans lend nothing; `lend_copy` stays forward.
#[test]
fn copies_lend_tiles() {
    let tile = 4_096u64;
    let options = DeltaOptions {
        tile_bases: tile as u32,
        ..DeltaOptions::default()
    };
    let mut random = rng(0x1e4d);
    let rep_bases = random_bases(&mut random, 20_000);
    let mut changed = rep_bases.clone();
    changed[9_000] = if changed[9_000] == b'A' { b'C' } else { b'A' };
    let mut gapped = rep_bases.clone();
    gapped[2_000..2_010].fill(b'N');
    let members = [
        one_contig("clone", rep_bases.clone()),
        one_contig("flipped", reverse_complement(&rep_bases)),
        one_contig("changed", changed),
        one_contig("gapped", gapped),
    ];
    let encoded = encode_entries(&one_contig("rep", rep_bases.clone()), &members, &options);
    let meta = encoded.stats.directory_bytes;
    let cache = DecodedCache::new(CACHE_BYTES);
    let cluster = Arc::new(
        ClusterSequence::open_in(
            Arc::new(encoded.bytes.clone()),
            meta,
            ClusterSequence::next_id(),
            cache.clone(),
        )
        .unwrap(),
    );
    // Cold BLOCK_RAW mmap tiles lend immediately with zero Rep tile insertion into DecodedCache.
    let cold_raw = cluster.lend_copy(0, 1_000..3_000, unpacked).unwrap();
    assert_eq!(cold_raw.unwrap(), &rep_bases[1_000..3_000]);
    assert_eq!(cache.usage(), 0);
    // Corrupting a mapped BLOCK_RAW tile fails CRC-32 verification on first lend.
    let mut bad_bytes = encoded.bytes.clone();
    let t0 = cluster.rep_at.get(0);
    bad_bytes[t0.start as usize] ^= 1;
    let bad_cluster = ClusterSequence::open_in(
        Arc::new(bad_bytes),
        meta,
        ClusterSequence::next_id(),
        DecodedCache::new(CACHE_BYTES),
    )
    .unwrap();
    let err = bad_cluster.lend_copy(0, 0..100, unpacked).unwrap_err();
    assert!(matches!(err, IndexError::Checksum(_)), "{err}");
    // Local unmapped source lends via pread without caching; remote unmapped lends nothing.
    let unmapped = Arc::new(Reads {
        bytes: encoded.bytes.clone(),
        reads: Default::default(),
    });
    let unmapped_cluster = ClusterSequence::open_in(
        unmapped,
        meta,
        ClusterSequence::next_id(),
        DecodedCache::new(CACHE_BYTES),
    )
    .unwrap();
    assert_eq!(
        unmapped_cluster
            .lend_copy(1, 1_000..3_000, unpacked)
            .unwrap()
            .as_deref(),
        Some(&rep_bases[1_000..3_000])
    );
    let remote_cluster = ClusterSequence::open_in(
        Counted::new(&encoded.bytes, ReadCost::Request),
        meta,
        ClusterSequence::next_id(),
        DecodedCache::new(CACHE_BYTES),
    )
    .unwrap();
    assert!(
        remote_cluster
            .lend_copy(1, 1_000..3_000, unpacked)
            .unwrap()
            .is_none()
    );
    let mut out = Vec::new();
    cluster.read_bases(0, 0..20_000, &mut out).unwrap();
    // Local BLOCK_RAW entry 0 reads leave no tile in the cache, only the directory page.
    for t in 0..cluster.rep_at.len() {
        assert!(!cache.contains(cluster.id(), Block::Rep(t)));
    }
    let lent = |entry: usize, range: Range<u64>| {
        let lent = cluster.lend_copy(entry, range.clone(), unpacked).unwrap();
        if let Some(bases) = &lent {
            assert!(bases[..] == rep_bases[range.start as usize..range.end as usize]);
        }
        lent.is_some()
    };
    assert!(lent(0, 5_000..7_000) && lent(1, 1_000..3_000) && lent(1, 4_096..8_192));
    assert!(lent(3, 1_000..3_000) && lent(4, 5_000..7_000));
    // Cross-tile spans up to 4 tiles lend; 5 tiles return None.
    assert!(lent(1, 3_000..5_000), "2-tile cross-tile span lends");
    assert!(lent(1, 3_000..13_000), "4-tile cross-tile span lends");
    assert!(!lent(1, 3_000..17_000), ">4 tiles returns None");
    assert!(
        !lent(2, 1_000..3_000),
        "forward-only lend_copy skips reverse"
    );
    assert!(!lent(3, 8_500..9_500), "a changed window is read");
    assert!(!lent(4, 1_000..3_000), "an edited tile is read");
    // Reverse strand lends through lend_copy_oriented and visit_copied_oriented, including known.
    let rev_range = 3_000..5_500;
    let span = cluster.exact_span(2, rev_range.clone()).unwrap().unwrap();
    assert!(span.reverse);
    let (rev_bases, rev_flag) = cluster
        .lend_copy_oriented(2, rev_range.clone(), Some(span), |v, rev| {
            (unpacked(v), rev)
        })
        .unwrap()
        .unwrap();
    assert!(rev_flag);
    cluster.read_bases(2, rev_range.clone(), &mut out).unwrap();
    assert_eq!(reverse_complement(&rev_bases), out);
    let packed_rev = crate::index::PackedSequence::from_cluster(cluster.clone(), 2).unwrap();
    let (v_bases, v_rev) = packed_rev
        .visit_copied_oriented(0, rev_range.clone(), |v, rev| (unpacked(v), rev))
        .unwrap();
    assert!(v_rev && reverse_complement(&v_bases) == out);
    let view = |entry: usize, range: Range<u64>| {
        let packed = crate::index::PackedSequence::from_cluster(cluster.clone(), entry).unwrap();
        packed.visit_copied(0, range, unpacked)
    };
    assert!(view(1, 1_000..3_000).unwrap() == rep_bases[1_000..3_000]);
    assert_eq!(view(4, 1_990..2_020), None, "an ambiguous window is read");
    assert_eq!(view(2, 1_000..3_000), None);

    // Local literal reads (both raw and compressed) never insert Block::Literal into DecodedCache.
    let rep_lit = random_bases(&mut random, 16_000);
    let lit_only = one_contig("lit", b"AAAATTTT".repeat(4_000));
    let lit_enc = encode_entries(
        &one_contig("rep", rep_lit),
        std::slice::from_ref(&lit_only),
        &options,
    );
    let lit_cache = DecodedCache::new(CACHE_BYTES);
    let lit_cluster = ClusterSequence::open_in(
        Arc::new(lit_enc.bytes),
        lit_enc.stats.directory_bytes,
        ClusterSequence::next_id(),
        lit_cache.clone(),
    )
    .unwrap();
    lit_cluster.read_bases(1, 0..32_000, &mut out).unwrap();
    assert_eq!(out, lit_only[0].1);
    assert!(lit_cluster.lit_tiles.len() > 0);
    for t in 0..lit_cluster.lit_tiles.len() {
        assert!(!lit_cache.contains(lit_cluster.id(), Block::Literal(t)));
    }
}

/// Bytes of encoded clusters by part, summed over files, and how their pieces use the shared
/// reference: an audit of where the bytes of slot packs and clusters go.
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Anatomy {
    pub files: u64,
    pub bytes: u64,
    /// Bytes to the next 4 KiB boundary after each file, as a chunk aligns its pieces.
    pub padding: u64,
    /// Header and stored directory, resident decoded directory, and raw directory by part.
    pub directory: u64,
    pub resident: u64,
    pub directory_raw: u64,
    /// Trailing 64-contig name chunk bytes (whole-entry clusters) or slot pages (slot packs).
    pub aux_bytes: u64,
    pub tile_lists: u64,
    pub placements: u64,
    pub shapes: u64,
    pub rep_tiles: u64,
    pub rep_bytes: u64,
    /// Bases of the shared reference and of entry 0.
    pub reference: u64,
    pub first: u64,
    pub slices: u64,
    pub slice_bytes: u64,
    /// Slices before zstd and once decoded, their pieces, those that hold bases of their own,
    /// distinct sites, and the edits of all pieces.
    pub slice_raw: u64,
    pub slice_held: u64,
    pub pieces: u64,
    pub exact: u64,
    pub inline: u64,
    pub inline_bases: u64,
    pub sites: u64,
    pub snps: u64,
    pub dels: u64,
    pub inserts: u64,
    pub inserted: u64,
    pub literal_tiles: u64,
    pub literal_bytes: u64,
    pub literal_bases: u64,
    pub literal_spans: u64,
    pub entries: u64,
    pub bases: u64,
    /// New reference bases that pieces of two members or more copy, those of one member, and
    /// the runs of the latter.
    pub copied_novel: u64,
    pub lone_novel: u64,
    pub lone_runs: u64,
    /// Member bases and edits of pieces by edits per base: none, below 0.5%, 1%, 2%, 4%, more.
    pub divergence: [(u64, u64); 6],
}

impl Anatomy {
    /// Adds the parts of the cluster file `bytes`.
    pub(crate) fn add(&mut self, bytes: &[u8]) {
        let cluster = ClusterSequence::open(Arc::new(bytes.to_vec())).unwrap();
        let stored = u64::from_le_bytes(bytes[20..28].try_into().unwrap()) as usize;
        let raw = decode_block(&bytes[32..32 + stored], BLOCK_LIMIT).unwrap();
        self.files += 1;
        self.bytes += bytes.len() as u64;
        self.padding += (bytes.len() as u64).next_multiple_of(4_096) - bytes.len() as u64;
        self.directory += (32 + stored) as u64;
        self.resident += cluster.resident_bytes() as u64;
        self.directory_raw += raw.len() as u64;
        self.rep_tiles += cluster.rep_at.len() as u64;
        self.rep_bytes += (0..cluster.rep_at.len())
            .map(|t| {
                let r = cluster.rep_at.get(t);
                r.end - r.start
            })
            .sum::<u64>();
        self.reference += cluster.reference;
        let first_len = cluster.slot_len(0).unwrap();
        self.first += first_len;
        let mut events = Vec::new();
        let header: PackHeader = postcard::from_bytes(&raw[1..]).unwrap();
        self.aux_bytes +=
            header.names_bytes + header.page_sizes.iter().map(|&n| u64::from(n)).sum::<u64>();
        self.tile_lists += size(&(
            &header.page_sizes,
            &header.rep_tiles,
            &header.rep_slice_bytes,
            &header.raw_rep_bits,
            &header.literal_tiles,
            &header.model_zstd,
        ));
        self.entries += 1;
        self.bases += first_len;
        for p in 0..cluster.page_at.len() {
            let page = cluster.dir_page(p).unwrap();
            let range = cluster.page_at.get(p);
            let block = &bytes[range.start as usize..range.end as usize];
            let raw = decode_block(block, BLOCK_LIMIT).unwrap();
            let stored: StoredPage = postcard::from_bytes(&raw).unwrap();
            self.placements += size(&(
                &stored.row_counts,
                &stored.tile_steps,
                &stored.row_certs,
                &stored.lit_counts,
                &stored.lit_lens,
                &stored.lit_pos,
            ));
            self.shapes += size(&(&stored.metas, &stored.lengths, &stored.name_chunks));
            for (&(t, group), &start) in page.slices.keys.iter().zip(&page.slices.starts) {
                let range = page.slices.find(t as usize, group as usize).unwrap();
                assert_eq!(range.start, start);
                self.add_slice(
                    &cluster,
                    (t as usize, group as usize),
                    &page,
                    bytes,
                    &mut events,
                );
            }
            for local in 0..page.count {
                self.entries += 1;
                self.bases += page.lengths.at(local);
                let spans = page.literals.spans_of(local);
                self.literal_spans += spans.len() as u64;
                for at in 0..spans.len() {
                    self.literal_bases += spans.at(at).1;
                }
            }
        }
        self.literal_tiles += cluster.lit_tiles.len() as u64;
        self.literal_bytes += (0..cluster.lit_tiles.len())
            .map(|t| {
                let r = cluster.lit_tiles.get(t);
                r.end - r.start
            })
            .sum::<u64>();
        events.sort_unstable();
        let (mut depth, mut at, mut lone) = (0i64, first_len, false);
        for (place, step) in events {
            let from = at.max(first_len);
            if place > from {
                let run = place - from;
                match depth {
                    0 => {}
                    1 => {
                        self.lone_novel += run;
                        self.lone_runs += u64::from(!lone);
                    }
                    _ => self.copied_novel += run,
                }
                lone = depth == 1;
            }
            (depth, at) = (depth + step, at.max(place));
        }
    }

    /// Adds the slice of a tile and group, and where its pieces lie on the reference to `events`.
    fn add_slice(
        &mut self,
        cluster: &ClusterSequence,
        (t, group): (usize, usize),
        page: &DirPage,
        bytes: &[u8],
        events: &mut Vec<(u64, i64)>,
    ) {
        let range = page.slices.find(t, group).unwrap();
        let block = &bytes[range.start as usize..range.end as usize];
        let slice = (cluster.decode_slice_block((t, group), block, Some(page))).unwrap();
        self.slices += 1;
        self.slice_bytes += block.len() as u64;
        self.slice_raw += decode_block(block, BLOCK_LIMIT).unwrap().len() as u64;
        self.slice_held += slice.bytes as u64;
        let (sites, inserted) = slice.part_counts();
        (self.sites, self.inserted) = (self.sites + sites as u64, self.inserted + inserted as u64);
        for (index, piece) in slice.pieces().iter().enumerate() {
            let &Placed {
                rep_start,
                rep_length,
                length,
                ..
            } = piece;
            if rep_length == 0 {
                (self.inline, self.inline_bases) =
                    (self.inline + 1, self.inline_bases + u64::from(length));
                continue;
            }
            let (snps, dels, inserts) = slice.edit_counts(index);
            let edits = snps + dels + inserts;
            (self.snps, self.dels) = (self.snps + snps, self.dels + dels);
            self.inserts += inserts;
            let rate = edits as f64 / f64::from(length);
            let bucket = [0.0, 0.005, 0.01, 0.02, 0.04].partition_point(|&r| rate > r);
            self.divergence[bucket].0 += u64::from(length);
            self.divergence[bucket].1 += edits;
            self.pieces += 1;
            self.exact += u64::from(edits == 0);
            let start = t as u64 * cluster.tile + u64::from(rep_start);
            events.push((start, 1i64));
            events.push((start + u64::from(rep_length), -1));
        }
    }

    /// The stored bytes of all files.
    pub(crate) fn stored(&self) -> u64 {
        self.directory + self.aux_bytes + self.rep_bytes + self.slice_bytes + self.literal_bytes
    }

    /// Prints the parts, each with its share of the stored bytes, under `label`.
    pub(crate) fn print(&self, label: &str) {
        let total = self.stored().max(1) as f64;
        let share = |bytes: u64| 100.0 * bytes as f64 / total;
        let raw = self.bases.div_ceil(4);
        eprintln!(
            "{label}: {} files, {} entries, {} bases ({raw} B at 2 bits), stored {} B ({:.3} B/bp, \
             {:.2}x), padding {} B",
            self.files,
            self.entries,
            self.bases,
            self.stored(),
            self.stored() as f64 / self.bases.max(1) as f64,
            raw as f64 / total,
            self.padding
        );
        eprintln!(
            "  directory {} B ({:.1}%), resident {} B ({:.2}x dir), raw {} B: tile lists {} \
             placements {} shapes {}",
            self.directory,
            share(self.directory),
            self.resident,
            self.resident as f64 / self.directory.max(1) as f64,
            self.directory_raw,
            self.tile_lists,
            self.placements,
            self.shapes
        );
        eprintln!(
            "  reference {} B ({:.1}%) in {} tiles: {} bases, entry 0 {}, new {} (copied {}, \
             lone {} in {} runs)",
            self.rep_bytes,
            share(self.rep_bytes),
            self.rep_tiles,
            self.reference,
            self.first,
            self.reference - self.first,
            self.copied_novel,
            self.lone_novel,
            self.lone_runs
        );
        eprintln!(
            "  slices {} B ({:.1}%) in {}, raw {} B, decoded {} B; {} pieces ({} exact), {} \
             inline of {} bases, {} sites of {} snps, {} dels, {} inserts, {} B inserted",
            self.slice_bytes,
            share(self.slice_bytes),
            self.slices,
            self.slice_raw,
            self.slice_held,
            self.pieces,
            self.exact,
            self.inline,
            self.inline_bases,
            self.sites,
            self.snps,
            self.dels,
            self.inserts,
            self.inserted
        );
        eprintln!(
            "  literals {} B ({:.1}%) in {} tiles: {} bases in {} spans",
            self.literal_bytes,
            share(self.literal_bytes),
            self.literal_tiles,
            self.literal_bases,
            self.literal_spans
        );
        eprintln!(
            "  piece bases (edits) at 0, <0.5, <1, <2, <4, >=4%: {:?}",
            self.divergence
        );
    }
}

/// Postcard bytes of a directory or slice part.
fn size<T: Serialize + ?Sized>(value: &T) -> u64 {
    postcard::to_allocvec(value).unwrap().len() as u64
}

/// Bytes of the header, directory and held pages of a cluster file.
fn meta_len(bytes: &[u8]) -> usize {
    let cluster = ClusterSequence::open(Arc::new(bytes.to_vec())).unwrap();
    cluster.meta_bytes() as usize
}

/// Best per-window times, in nanoseconds, of reading `windows` of a cluster file: its open from
/// the directory, a first read of each window on a fresh open and a second read of each.
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct ReadTimes {
    pub open: f64,
    pub cold: f64,
    pub warm: f64,
    pub span: f64,
    /// Best mean times of decoding one stored slice and one reference tile.
    pub slice: f64,
    pub tile: f64,
}

/// Times reads of `windows` (slot, range) with their `expected` bases over `rounds` rounds,
/// keeping the best round of each kind, and checks every base read.
pub(crate) fn read_times(
    bytes: &[u8],
    windows: &[(usize, Range<u64>)],
    expected: &[Vec<u8>],
    rounds: usize,
) -> ReadTimes {
    let source: Arc<dyn ReadAt> = Arc::new(bytes.to_vec());
    let meta = &bytes[..meta_len(bytes)];
    let mut best = [f64::MAX; 6];
    let mut out = Vec::new();
    let each = windows.len().max(1) as f64;
    for _ in 0..rounds {
        let started = std::time::Instant::now();
        let cluster =
            ClusterSequence::from_meta(source.clone(), meta, ClusterSequence::next_id()).unwrap();
        best[0] = best[0].min(started.elapsed().as_nanos() as f64);
        for (kind, slot) in best[1..3].iter_mut().enumerate() {
            let started = std::time::Instant::now();
            for (at, (entry, range)) in windows.iter().enumerate() {
                cluster.read_slot(*entry, range.clone(), &mut out).unwrap();
                if kind == 0 {
                    assert!(out == expected[at], "window {at} differs");
                }
            }
            *slot = slot.min(started.elapsed().as_nanos() as f64 / each);
        }
        let started = std::time::Instant::now();
        for (entry, range) in windows {
            std::hint::black_box(cluster.exact_slot_span(*entry, range.clone()).unwrap());
        }
        best[3] = best[3].min(started.elapsed().as_nanos() as f64 / each);
        let mut blocks: Vec<(Block, Option<Arc<DirPage>>)> = Vec::new();
        for p in 0..cluster.page_at.len() {
            let page = cluster.dir_page(p).unwrap();
            let slices = page.slices.keys.iter();
            blocks.extend(slices.map(|&(t, group)| {
                let block = Block::Slice(t as usize, group as usize);
                (block, Some(page.clone()))
            }));
        }
        for (kind, slot) in best[4..].iter_mut().enumerate() {
            let started = std::time::Instant::now();
            let mut count = 0;
            for (block, page) in &blocks {
                let block = match (kind, *block) {
                    (0, block) => block,
                    (_, Block::Slice(t, _)) => Block::Rep(t),
                    (_, block) => block,
                };
                let range = cluster.stored_in(block, page.as_deref());
                let stored = &bytes[range.start as usize..range.end as usize];
                std::hint::black_box(
                    cluster
                        .decode_block_with(block, stored, page.as_deref())
                        .unwrap(),
                );
                count += 1;
            }
            *slot = slot.min(started.elapsed().as_nanos() as f64 / f64::from(count.max(1)));
        }
    }
    ReadTimes {
        open: best[0],
        cold: best[1],
        warm: best[2],
        span: best[3],
        slice: best[4],
        tile: best[5],
    }
}

/// The anchor seeder of packs of small entries and slot packs, as builds make it.
fn dense_seeder() -> Seeder {
    let scheme = SeedScheme {
        min_entropy: 0.0,
        ..SeedScheme::for_window(19, 8)
    };
    Seeder::new(scheme).unwrap()
}

/// `count` mosaic plasmids of `families` backbones with cassettes, mobile elements in either
/// strand and unique cargo, rotated at random, one in eight unrelated, as in a pack.
fn plasmid_pack(count: usize, families: usize, seed: u64) -> Vec<Entry> {
    let mut random = rng(seed);
    let mut pool = |count: usize, sizes: Range<usize>| -> Vec<Vec<u8>> {
        (0..count)
            .map(|_| {
                let size = random.random_range(sizes.clone());
                random_bases(&mut random, size)
            })
            .collect()
    };
    let backbones = pool(families, 3_000..10_000);
    let cassettes = pool(families * 3 / 4, 2_000..8_000);
    let elements = pool(4, 800..1_500);
    let mut random = rng(seed + 1);
    let oriented = |bases: &[u8], random: &mut StdRng| match random.random::<bool>() {
        true => reverse_complement(bases),
        false => bases.to_vec(),
    };
    (0..count)
        .map(|index| {
            let name = format!("plasmid_{index}");
            if random.random_range(0..8) == 0 {
                let size = random.random_range(5_000..30_000);
                return one_contig(&name, random_bases(&mut random, size));
            }
            let mut backbone = backbones[random.random_range(0..backbones.len())].clone();
            substitute(&mut backbone, 0.005, &mut random);
            let mut parts = vec![backbone];
            for _ in 0..random.random_range(1..4) {
                let cassette = &cassettes[random.random_range(0..cassettes.len())];
                parts.push(oriented(cassette, &mut random));
            }
            for _ in 0..random.random_range(0..3) {
                let element = &elements[random.random_range(0..elements.len())];
                parts.push(oriented(element, &mut random));
            }
            if random.random::<bool>() {
                let size = random.random_range(200..3_000);
                parts.push(random_bases(&mut random, size));
            }
            for at in (1..parts.len()).rev() {
                parts.swap(at, random.random_range(0..=at));
            }
            let mut plasmid = parts.concat();
            let turn = random.random_range(0..plasmid.len());
            plasmid.rotate_left(turn);
            one_contig(&name, plasmid)
        })
        .collect()
}

/// `count` draft assemblies of clonal isolates of one `length` genome: each a few SNPs and
/// indels from another, cut into 20 to 80 contigs at its own places, some reversed.
fn clonal_drafts(count: usize, length: usize, seed: u64) -> Vec<Entry> {
    let mut random = rng(seed);
    let rep = random_bases(&mut random, length);
    let strains = clonal_strains(&rep, count, &mut random);
    (strains.into_iter().enumerate())
        .map(|(index, strain)| {
            let mut genome = strain[0].1.clone();
            if index > 0 {
                genome = indels(&genome, random.random_range(0..4), &mut random);
            }
            let pieces = random.random_range(20..80);
            let mut cuts: Vec<usize> = (0..pieces)
                .map(|_| random.random_range(1..genome.len()))
                .collect();
            cuts.extend([0, genome.len()]);
            cuts.sort_unstable();
            cuts.dedup();
            (cuts.windows(2).enumerate())
                .map(|(at, pair)| {
                    let contig = &genome[pair[0]..pair[1]];
                    let bases = match random.random_range(0..3) {
                        0 => reverse_complement(contig),
                        _ => contig.to_vec(),
                    };
                    (format!("isolate_{index}_{at}").into_bytes(), bases)
                })
                .collect()
        })
        .collect()
}

/// Encodes one cluster, prints its anatomy, encode time and read times of random windows, and
/// checks every window read.
fn audit_cluster(label: &str, entries: &[Entry], seeder: &Seeder, options: &DeltaOptions) {
    let views: Vec<Vec<(&[u8], &[u8])>> = entries.iter().map(borrowed).collect();
    let member_views: Vec<EntryContigs<'_>> = views[1..].iter().map(Vec::as_slice).collect();
    let started = std::time::Instant::now();
    let encoded = encode_cluster(&views[0], &member_views[..], seeder, options).unwrap();
    let took = started.elapsed();
    let mut anatomy = Anatomy::default();
    anatomy.add(&encoded.bytes);
    anatomy.print(label);
    if let Ok(directory) = std::env::var("JAM_PACK_SAVE") {
        let path = std::path::Path::new(&directory).join(label.replace(' ', "-"));
        std::fs::create_dir_all(&path).unwrap();
        std::fs::write(path.join("cluster"), &encoded.bytes).unwrap();
    }
    let mut random = rng(0xa0d1);
    let (mut windows, mut expected) = (Vec::new(), Vec::new());
    for _ in 0..256 {
        let entry = random.random_range(0..entries.len());
        let whole: Vec<u8> = (entries[entry].iter())
            .flat_map(|(_, bases)| bases.iter())
            .map(|&byte| b"ACGT"[usize::from(base_code(byte).unwrap_or(0))])
            .collect();
        let width = random.random_range(150..2_000).min(whole.len());
        let start = random.random_range(0..=whole.len() - width);
        windows.push((entry, start as u64..(start + width) as u64));
        expected.push(whole[start..start + width].to_vec());
    }
    let times = read_times(&encoded.bytes, &windows, &expected, 7);
    eprintln!(
        "  encode {took:?}; open {:.0} ns, cold {:.0} ns, warm {:.0} ns, exact span {:.0} ns per \
         window; decode {:.0} ns per slice, {:.0} ns per tile",
        times.open, times.cold, times.warm, times.span, times.slice, times.tile
    );
}

/// Prints where the bytes of a pack of mosaic plasmids and a cluster of clonal isolate drafts
/// go, with encode and read times; every window read is checked.
#[test]
#[ignore = "benchmark"]
fn cluster_anatomy() {
    let rescue = DeltaOptions {
        repeat_rescue: true,
        ..DeltaOptions::default()
    };
    let plasmids = plasmid_pack(1_024, 300, 0x91a5);
    audit_cluster("mosaic plasmids", &plasmids, &dense_seeder(), &rescue);
    let isolates = clonal_drafts(48, 1_000_000, 0x15c1);
    audit_cluster(
        "clonal isolates",
        &isolates,
        &seeder(),
        &DeltaOptions::default(),
    );
}

/// Reads windows of the cluster files in `JAM_PACK_DIR` for `JAM_READ_ROUNDS` rounds under
/// `perf stat`, in mode `JAM_READ_MODE`: `open` opens only, `cold` reads 64 windows per fresh
/// open, `warm` rereads them on one open, `span` asks for their exact spans.
#[test]
#[ignore = "benchmark"]
fn pack_reads() {
    let directory = std::env::var("JAM_PACK_DIR").unwrap();
    let rounds: usize = std::env::var("JAM_READ_ROUNDS").map_or(20, |n| n.parse().unwrap());
    let mode = std::env::var("JAM_READ_MODE").unwrap_or_else(|_| "cold".into());
    let mut paths: Vec<_> = (std::fs::read_dir(directory).unwrap())
        .map(|entry| entry.unwrap().path())
        .collect();
    paths.sort();
    let mut out = Vec::new();
    let started = std::time::Instant::now();
    let mut reads = 0u64;
    for path in paths {
        let bytes = std::fs::read(&path).unwrap();
        let source: Arc<dyn ReadAt> = Arc::new(bytes.clone());
        let meta = &bytes[..meta_len(&bytes)];
        let open = || ClusterSequence::from_meta(source.clone(), meta, ClusterSequence::next_id());
        let cluster = open().unwrap();
        let mut random = rng(0x7ead);
        let windows: Vec<(usize, Range<u64>)> = (0..64)
            .map(|_| {
                let slot = random.random_range(0..cluster.entry_count());
                let length = cluster.slot_len(slot).unwrap();
                let width = random.random_range(150..2_000).min(length);
                let start = random.random_range(0..=length - width);
                (slot, start..start + width)
            })
            .collect();
        for (slot, range) in &windows {
            cluster.read_slot(*slot, range.clone(), &mut out).unwrap();
        }
        for _ in 0..rounds {
            match mode.as_str() {
                "open" => {
                    std::hint::black_box(open().unwrap());
                }
                "cold" => {
                    let fresh = open().unwrap();
                    for (slot, range) in &windows {
                        fresh.read_slot(*slot, range.clone(), &mut out).unwrap();
                    }
                }
                "warm" => {
                    for (slot, range) in &windows {
                        cluster.read_slot(*slot, range.clone(), &mut out).unwrap();
                    }
                }
                _ => {
                    for (slot, range) in &windows {
                        let span = cluster.exact_slot_span(*slot, range.clone()).unwrap();
                        std::hint::black_box(span);
                    }
                }
            }
            reads += windows.len() as u64;
        }
    }
    eprintln!("{mode}: {reads} windows in {:?}", started.elapsed());
}

/// The decoded block cache keeps a new budget both ways: a smaller one evicts the blocks past
/// it at once, and a larger one holds more again.
#[test]
fn decoded_cache_resized() {
    let cache = decoded_with(1 << 20);
    let fill = |range: Range<usize>| {
        for at in range {
            let tile = Decoded::Tile(TileBytes::from(vec![0u8; 4 << 10]));
            cache.insert((7, Block::Rep(at)), tile);
        }
    };
    fill(0..512);
    assert!(cache.usage() <= 1 << 20, "{}", cache.usage());
    cache.resize(256 << 10).unwrap();
    assert!(cache.usage() <= 256 << 10, "{}", cache.usage());
    cache.resize(4 << 20).unwrap();
    fill(512..2_560);
    let usage = cache.usage();
    assert!(usage > 1 << 20 && usage <= 4 << 20, "{usage}");
}

/// A zero-cap decoded cache retains no blocks after reading a cluster, and shrinking a normal
/// cache bounds its resident bytes.
#[test]
fn decoded_zero_empty() {
    let mut random = rng(0xdec0);
    let rep = random_bases(&mut random, 40_000);
    let member = crate::test_support::with_substitutions(&mut random, &rep, 0.99);
    let rep_entry: Entry = vec![(b"r".to_vec(), rep)];
    let mem_entry: Entry = vec![(b"m".to_vec(), member.clone())];
    let rep_view = borrowed(&rep_entry);
    let mem_view = borrowed(&mem_entry);
    let encoded = encode_cluster(
        &rep_view,
        &[mem_view.as_slice()][..],
        &seeder(),
        &DeltaOptions::default(),
    )
    .unwrap();
    let zero = DecodedCache::new(0);
    let source: Arc<dyn ReadAt> = Arc::new(encoded.bytes);
    let cluster = ClusterSequence::open_in(
        source,
        encoded.stats.directory_bytes,
        ClusterSequence::next_id(),
        zero.clone(),
    )
    .unwrap();
    let mut out = Vec::new();
    cluster
        .read_bases(1, 0..member.len() as u64, &mut out)
        .unwrap();
    assert!(out == member);
    assert_eq!(zero.usage(), 0);
}

/// A source that lends every range mapped and counts the reads it serves besides.
struct Mapped {
    bytes: Vec<u8>,
    reads: AtomicUsize,
}

impl ReadAt for Mapped {
    fn read_exact_at(&self, offset: u64, buffer: &mut [u8]) -> std::io::Result<()> {
        self.reads.fetch_add(1, Ordering::Relaxed);
        self.bytes.read_exact_at(offset, buffer)
    }

    fn size(&self) -> u64 {
        self.bytes.len() as u64
    }

    fn is_memory_backed(&self) -> bool {
        true
    }

    fn with_mapped(&self, offset: u64, length: u64, visit: &mut dyn FnMut(&[u8])) -> bool {
        self.bytes.with_mapped(offset, length, visit)
    }
}

/// A mapped source lends the directory and every block without a read, and gives the bases and
/// names that a source which only reads gives.
#[test]
fn mapped_blocks_lent() {
    let mut random = rng(0x3a9);
    let rep = random_bases(&mut random, 70_000);
    let members = clonal_strains(&rep, 6, &mut random);
    let encoded = encode_entries(&one_contig("rep", rep), &members, &DeltaOptions::default());
    let meta = encoded.stats.directory_bytes;
    let mapped = Arc::new(Mapped {
        bytes: encoded.bytes.clone(),
        reads: AtomicUsize::new(0),
    });
    let read = Arc::new(Reads {
        bytes: encoded.bytes.clone(),
        reads: Default::default(),
    });
    let open = |source: Arc<dyn ReadAt>| {
        let id = ClusterSequence::next_id();
        ClusterSequence::open_in(source, meta, id, DecodedCache::new(CACHE_BYTES)).unwrap()
    };
    let (lent, copied) = (open(mapped.clone()), open(read.clone()));
    let (mut from_map, mut from_reads) = (Vec::new(), Vec::new());
    for entry in 0..lent.entry_count() {
        let bases = lent.slot_len(entry).unwrap();
        for range in [0..bases, bases / 3..bases / 2] {
            lent.read_bases(entry, range.clone(), &mut from_map)
                .unwrap();
            copied.read_bases(entry, range, &mut from_reads).unwrap();
            assert!(from_map == from_reads, "entry {entry}");
        }
        let names = lent.contig_names(entry).unwrap();
        assert_eq!(names, copied.contig_names(entry).unwrap());
    }
    assert_eq!(mapped.reads.load(Ordering::Relaxed), 0);
    assert!(read.reads.lock().unwrap().len() > 1);
}

/// The names of some contigs of an entry, asked in any order and more than once, are those that
/// all its names list; a contig past the entry is refused.
#[test]
fn names_of_wanted() {
    let mut random = rng(0x4a1);
    let rep = random_bases(&mut random, 20_000);
    let member: Entry = (0..5)
        .map(|at| {
            let name = format!("piece_{at}").into_bytes();
            (name, rep[at * 4_000..(at + 1) * 4_000].to_vec())
        })
        .collect();
    let encoded = encode_entries(&one_contig("rep", rep), &[member], &DeltaOptions::default());
    let cluster = ClusterSequence::open(Arc::new(encoded.bytes)).unwrap();
    let all = cluster.contig_names(1).unwrap();
    let picked = cluster.contig_names_of(1, &[3, 0, 3]).unwrap();
    assert_eq!(
        picked,
        vec![
            (3, all[3].clone()),
            (0, all[0].clone()),
            (3, all[3].clone())
        ]
    );
    assert!(cluster.contig_names_of(1, &[]).unwrap().is_empty());
    assert!(cluster.contig_names_of(1, &[5]).is_err());
    assert!(cluster.contig_names_of(9, &[0]).is_err());
}

/// 64-contig trailing name chunks read only the chunks touched by `contig_names_of`, and
/// compact `u16` contig orders round-trip losslessly.
#[test]
fn chunked_names_selective() {
    let mut random = rng(0x64ca);
    let rep = random_bases(&mut random, 30_000);
    let member: Entry = (0..200)
        .map(|at| {
            let start = (at * 150) % (rep.len() - 150);
            (
                format!("contig_{at:04}").into_bytes(),
                rep[start..start + 150].to_vec(),
            )
        })
        .collect();
    struct Ordered<'a>(&'a [EntryContigs<'a>], Vec<u32>);
    impl Members for Ordered<'_> {
        fn count(&self) -> usize {
            self.0.len()
        }
        fn bases(&self) -> u64 {
            self.0.bases()
        }
        fn with_member<T>(
            &self,
            index: usize,
            visit: impl FnOnce(EntryContigs<'_>) -> Result<T, IndexError>,
        ) -> Result<T, IndexError> {
            self.0.with_member(index, visit)
        }
        fn member_order(&self, _index: usize) -> &[u32] {
            &self.1
        }
    }
    let rep_entry = one_contig("rep", rep);
    let rep_view = borrowed(&rep_entry);
    let mem_view = borrowed(&member);
    let list = [mem_view.as_slice()];
    let perm: Vec<u32> = (0..200u32).rev().collect();
    let encoded = encode_cluster(
        &rep_view,
        &Ordered(&list, perm.clone()),
        &seeder(),
        &DeltaOptions::default(),
    )
    .unwrap();
    let reads = Arc::new(Reads {
        bytes: encoded.bytes.clone(),
        reads: Default::default(),
    });
    let cluster = ClusterSequence::open_in(
        reads.clone(),
        encoded.stats.directory_bytes,
        ClusterSequence::next_id(),
        DecodedCache::new(CACHE_BYTES),
    )
    .unwrap();
    let (_, order, _page) = cluster.open_entry(1).unwrap();
    assert!(*order == *perm);
    reads.reads.lock().unwrap().clear();
    // Asking for contigs in chunk 2 only reads chunk 2 (1 range read, not all 4 chunks).
    let picked = cluster.contig_names_of(1, &[191, 130, 191]).unwrap();
    assert_eq!(
        picked,
        vec![
            (191, b"contig_0191".to_vec()),
            (130, b"contig_0130".to_vec()),
            (191, b"contig_0191".to_vec()),
        ]
    );
    let read_bytes: u64 = reads
        .reads
        .lock()
        .unwrap()
        .iter()
        .map(|r| r.end - r.start)
        .sum();
    let page = cluster.dir_page(0).unwrap();
    let contigs = page.contigs.as_ref().unwrap();
    let ch2 = contigs.name_at.get(contigs.name_firsts[1] as usize + 2);
    assert_eq!(read_bytes, ch2.end - ch2.start);
}

/// With `use_mmap` disabled (`SKIP_MMAP`), `open_in`, `read_bases`, `lend_copy_oriented` (single
/// and multi-tile), `decode_lit_direct`, and `contig_names_of` all succeed via `pread`.
#[test]
fn delta_no_mmap() {
    struct Guard;
    impl Drop for Guard {
        fn drop(&mut self) {
            SKIP_MMAP.with(|flag| flag.set(false));
        }
    }
    SKIP_MMAP.with(|flag| flag.set(true));
    let _guard = Guard;

    let mut random = rng(0x51a9);
    let rep = random_bases(&mut random, 40_000);
    let mut changed = rep.clone();
    substitute(&mut changed, 0.005, &mut random);
    let lit = b"AAAATTTT".repeat(2_000);
    let members = [
        one_contig("clone", rep.clone()),
        one_contig("rev", reverse_complement(&rep)),
        one_contig("changed", changed.clone()),
        one_contig("lit", lit.clone()),
    ];
    let options = DeltaOptions {
        tile_bases: 4_096,
        min_novel: u32::MAX,
        ..DeltaOptions::default()
    };
    let encoded = encode_entries(&one_contig("rep", rep.clone()), &members, &options);
    let cache = DecodedCache::new(CACHE_BYTES);
    let cluster = ClusterSequence::open_in(
        Arc::new(encoded.bytes),
        encoded.stats.directory_bytes,
        ClusterSequence::next_id(),
        cache.clone(),
    )
    .unwrap();
    let unpacked = |view: CleanPackedView<'_>| {
        let mut out = Vec::with_capacity(view.len);
        let mut left = view.len;
        let mut off = view.first_base_offset;
        for &chunk in view.chunks {
            let take = left.min((chunk.len() * 4).saturating_sub(off));
            unpack_2bit_slice(chunk, 0, off as u64..(off + take) as u64, &mut out);
            left -= take;
            off = 0;
        }
        out
    };
    // Single-tile and 3-tile raw rep lends work via pread without inserting Rep tiles into cache.
    let s1 = cluster
        .lend_copy_oriented(0, 1_000..3_000, None, |v, rev| (unpacked(v), rev))
        .unwrap()
        .unwrap();
    assert!(!s1.1 && s1.0 == rep[1_000..3_000]);
    let s3 = cluster
        .lend_copy_oriented(2, 3_000..11_000, None, |v, rev| (unpacked(v), rev))
        .unwrap()
        .unwrap();
    assert!(s3.1 && reverse_complement(&s3.0) == reverse_complement(&rep)[3_000..11_000]);
    let mut out = Vec::new();
    cluster
        .read_bases(3, 0..changed.len() as u64, &mut out)
        .unwrap();
    assert_eq!(out, changed);
    cluster
        .read_bases(4, 0..lit.len() as u64, &mut out)
        .unwrap();
    assert_eq!(out, lit);
    assert_eq!(cluster.contig_names(3).unwrap(), [b"changed".to_vec()]);
}

/// `rep_tile_packed` returns decoded 2-bit bytes of each reference tile matching `read_bases`
/// and rejects out-of-range tiles; `tile_bases_const` reports the configured tile width.
#[test]
fn rep_tile_helper() {
    let mut random = rng(0x71e9);
    let rep = random_bases(&mut random, 10_000);
    let member = crate::test_support::with_substitutions(&mut random, &rep, 0.99);
    let options = DeltaOptions {
        tile_bases: 4_096,
        ..DeltaOptions::default()
    };
    let encoded = encode_entries(
        &one_contig("rep", rep.clone()),
        &[one_contig("m", member)],
        &options,
    );
    let cluster = ClusterSequence::open(Arc::new(encoded.bytes)).unwrap();
    assert_eq!(cluster.tile_bases_const(), 4_096);
    let mut unpacked = Vec::new();
    for t in 0..3 {
        let tile = cluster.rep_tile_packed(t).unwrap();
        let start = t * 4_096;
        let end = (start + 4_096).min(rep.len());
        unpacked.clear();
        unpack_2bit_slice(&tile, 0, 0..(end - start) as u64, &mut unpacked);
        assert_eq!(unpacked, &rep[start..end], "tile {t}");
    }
    assert!(cluster.rep_tile_packed(99).is_err());
}

/// Pruning lone novel stretches compacts the reference to zero lone runs and splits pieces
/// cleanly across tile boundaries on both strands, including straddling deletions and inserts.
#[test]
fn prune_lone_split() {
    let mut random = rng(99);
    let rep_bases = random_bases(&mut random, 4_000);
    let lone_a = random_bases(&mut random, 3_500);
    let shared_b = random_bases(&mut random, 6_000);
    let lone_c = random_bases(&mut random, 2_500);
    let mut shared_fwd = shared_b.clone();
    substitute(&mut shared_fwd, 0.01, &mut random);
    // Put an indel right near where compaction shifts shared_b across a 4096 tile boundary.
    shared_fwd.drain(120..126);
    shared_fwd.splice(300..300, b"ACGTAC".iter().copied());
    let mut shared_rev = reverse_complement(&shared_b);
    substitute(&mut shared_rev, 0.01, &mut random);
    shared_rev.drain(5_850..5_858);
    let rep = one_contig("rep", rep_bases);
    let members = vec![
        vec![
            (b"m1_lone_a".to_vec(), lone_a),
            (b"m1_shared".to_vec(), shared_b.clone()),
            (b"m1_lone_c".to_vec(), lone_c),
        ],
        one_contig("m2_fwd", shared_fwd),
        one_contig("m3_rev", shared_rev),
    ];
    let options = DeltaOptions {
        tile_bases: 4_096,
        min_novel: 256,
        ..DeltaOptions::default()
    };
    let encoded = encode_entries(&rep, &members, &options);
    round_trip(&rep, &members, &options);
    let mut anatomy = Anatomy::default();
    anatomy.add(&encoded.bytes);
    assert_eq!(anatomy.lone_novel, 0, "no lone novel bases should remain");
    assert_eq!(anatomy.lone_runs, 0, "no lone novel runs should remain");
    assert!(anatomy.copied_novel >= 5_800, "{anatomy:?}");

    // Direct unit check of split_piece with straddling deletion and all-deleted half.
    let old_fwd: Vec<u8> = (0..32u8).map(|i| i & 3).collect();
    let new_fwd = old_fwd.clone();
    for reverse in [false, true] {
        // Piece covering rep 10..22 shifted to new_start 10 with tile=16 (cut at 16).
        let piece = Drafted {
            record: Piece {
                member: 1,
                contig: 0,
                offset: 5,
                length: 10,
                rep_start: 10,
                rep_length: 12,
                reverse,
            },
            script: script_of(&[
                Edit::Snp { skip: 1, xor: 2 },
                Edit::Del { skip: 2, length: 4 },
                Edit::Ins {
                    skip: 1,
                    length: 2,
                    packed: &pack_codes(&[3, 1]),
                },
            ]),
            literal: false,
            novel_owner: false,
        };
        let expected = rebuild_from(&old_fwd, &piece).unwrap();
        assert_eq!(expected.len(), 10);
        let parts = split_piece(&piece, 10, 16, (&old_fwd, &new_fwd))
            .ok()
            .unwrap();
        assert_eq!(parts.len(), 2);
        let mut got = Vec::new();
        for part in &parts {
            let start = u64::from(part.record.rep_start);
            let end = start + u64::from(part.record.rep_length);
            assert_eq!(start / 16, (end - 1) / 16);
            got.extend_from_slice(&rebuild_from(&new_fwd, part).unwrap());
        }
        assert_eq!(got, expected);

        // Edge case: entire first half deleted (mem1 == 0) emits only second half.
        let all_del = Drafted {
            record: Piece {
                member: 1,
                contig: 0,
                offset: 0,
                length: 6,
                rep_start: 10,
                rep_length: 12,
                reverse,
            },
            script: script_of(&[Edit::Del { skip: 0, length: 6 }]),
            literal: false,
            novel_owner: false,
        };
        let exp_del = rebuild_from(&old_fwd, &all_del).unwrap();
        let del_parts = split_piece(&all_del, 10, 16, (&old_fwd, &new_fwd))
            .ok()
            .unwrap();
        assert_eq!(del_parts.len(), 1);
        assert_eq!(rebuild_from(&new_fwd, &del_parts[0]).unwrap(), exp_del);
        // Parts that would not rebuild the member give its codes back, in every build profile.
        let mut other = new_fwd.clone();
        other[12] ^= 1;
        assert_eq!(
            split_piece(&piece, 10, 16, (&old_fwd, &other)).err(),
            Some(expected)
        );
    }
}

/// Slot packs with >= 64 divergent 90-95% ANI strain contigs keep their mapped delta pieces
/// instead of dumping them into literals, shrink far below 2-bit raw, and round-trip losslessly.
#[test]
fn divergent_strains_packed() {
    let mut random = rng(0x9095);
    let rep = random_bases(&mut random, 12_000);
    let slots: Vec<Vec<u8>> = (0..64)
        .map(|i| {
            let mut copy = rep.clone();
            let rate = 0.05 + 0.05 * (i % 5) as f64 / 4.0;
            substitute(&mut copy, rate, &mut random);
            if i % 2 == 1 {
                copy = reverse_complement(&copy);
            }
            copy
        })
        .collect();
    let slot_refs: Vec<&[u8]> = slots.iter().map(Vec::as_slice).collect();
    let dense = Seeder::new(crate::seeds::SeedScheme {
        min_entropy: 0.0,
        ..crate::seeds::SeedScheme::for_window(17, 8)
    })
    .unwrap();
    let options = DeltaOptions {
        repeat_rescue: true,
        group: 24,
        ..DeltaOptions::default()
    };
    let encoded = encode_slots(&rep, slot_refs.as_slice(), &dense, &options).unwrap();
    let total_bases: u64 = rep.len() as u64 + slots.iter().map(|s| s.len() as u64).sum::<u64>();
    let raw_bytes = total_bases.div_ceil(4);
    assert!(
        encoded.stats.literal_bases * 5 < total_bases,
        "divergent strains dumped to literals: {} / {total_bases}",
        encoded.stats.literal_bases
    );
    assert!(
        (encoded.bytes.len() as u64) * 2 < raw_bytes,
        "divergent slot pack failed to shrink 2x: {} vs {raw_bytes}",
        encoded.bytes.len()
    );
    let cluster = ClusterSequence::open(Arc::new(encoded.bytes)).unwrap();
    let mut out = Vec::new();
    cluster.read_slot(0, 0..rep.len() as u64, &mut out).unwrap();
    assert_eq!(out, rep);
    for (idx, expected) in slots.iter().enumerate() {
        cluster
            .read_slot(idx + 1, 0..expected.len() as u64, &mut out)
            .unwrap();
        assert_eq!(out, *expected, "slot {}", idx + 1);
    }
}

/// Compact directory tables handle both small (`u16`/`u32`) and large (`u32`/`u64`) modes,
/// including `LiteralTable` pool-offset checkpoints across multiple `SPAN_BLOCK` boundaries.
#[test]
fn compact_tables_fallback() {
    let big = u64::from(u32::MAX) + 77;
    let mut lengths = Lengths::with_capacity(2);
    lengths.push(1_000);
    assert!(matches!(lengths, Lengths::Small(_)));
    lengths.push(big);
    assert!(matches!(lengths, Lengths::Large(_)));
    assert_eq!(
        (lengths.at(0), lengths.at(1), lengths.len()),
        (1_000, big, 2)
    );

    let mut ids = CompactU32::with_capacity(2);
    ids.push(12);
    assert!(matches!(ids, CompactU32::Small(_)));
    ids.push(u32::from(u16::MAX) + 5);
    assert!(matches!(ids, CompactU32::Large(_)));
    assert_eq!((ids.at(0), ids.at(1)), (12, u32::from(u16::MAX) + 5));

    let base = 1_024u64;
    for compact in [true, false] {
        let mut reps = RepRanges::with_capacity(2, base, compact);
        reps.push(base..base + 500).unwrap();
        reps.push(base + 900..base + 1_400).unwrap();
        assert_eq!(reps.get(0), base..base + 500);
        assert_eq!(reps.get(1), base + 900..base + 1_400);
    }

    // LiteralTable checkpoints across 40 spans (> 2 * SPAN_BLOCK) in both Small and Large modes.
    for extra in [0u64, u64::from(u32::MAX) + 1_000] {
        let mut lens = Lengths::with_capacity(1);
        lens.push(extra + 10_000);
        let mut raw = Vec::new();
        put(&mut raw, 1); // lit_counts: 1 member
        put(&mut raw, 40); // 40 spans for member 1
        put(&mut raw, 40); // lit_lens count
        for i in 0..40u64 {
            put(&mut raw, 10 + i);
        }
        put(&mut raw, 40); // lit_pos count
        put(&mut raw, 0); // first span at 0
        for _ in 1..39 {
            put(&mut raw, 2 + 5); // gap of 5 after previous span
        }
        put(&mut raw, 1); // last span anchored at entry end
        let mut values = Values(&raw);
        let table = LiteralTable::decode(&mut values, &lens, 0).unwrap();
        assert!(values.0.is_empty());
        let expected_small = extra == 0;
        assert_eq!(
            matches!(table.spans, LiteralSpans::Small(_)),
            expected_small
        );
        let mut acc = 0u64;
        for i in 0..40usize {
            assert_eq!(table.pool_start(0, i), acc, "extra={extra} span={i}");
            acc += 10 + i as u64;
        }
        let last = table.spans_of(0).at(39);
        assert_eq!(last.0 + last.1, extra + 10_000);
        let mut at = 2_000u64;
        let lit_tiles = TileRanges::from_sizes(&[500], &mut at).unwrap();
        assert_eq!(lit_tiles.get(0), 2_000..2_500);
    }
}

/// Real-scale 8,192-slot / ~16 Mbp strain slot pack stays at or below 6 KiB `resident_bytes()`
/// (~48x smaller than monolithic directories) and reconstructs sampled slots identically.
#[test]
fn slot_resident_ratio() {
    let mut random = rng(0x8192_5107);
    let cores: Vec<Vec<u8>> = (0..64).map(|_| random_bases(&mut random, 12_000)).collect();
    let rep = cores[0][..2_400].to_vec();
    let mut slots: Vec<Vec<u8>> = Vec::with_capacity(8_191);
    for (c, core) in cores.iter().enumerate() {
        let count = 8_191 / cores.len() + usize::from(c < 8_191 % cores.len());
        for _ in 0..count {
            let len = random.random_range(700..3_300);
            let start = random.random_range(0..=core.len() - len);
            let mut copy = core[start..start + len].to_vec();
            let rate = random.random_range(0.005..0.04);
            substitute(&mut copy, rate, &mut random);
            if random.random_bool(0.5) {
                copy = reverse_complement(&copy);
            }
            slots.push(copy);
        }
    }
    let slot_refs: Vec<&[u8]> = slots.iter().map(Vec::as_slice).collect();
    let dense = Seeder::new(crate::seeds::SeedScheme {
        min_entropy: 0.0,
        ..crate::seeds::SeedScheme::for_window(17, 8)
    })
    .unwrap();
    let options = DeltaOptions {
        repeat_rescue: true,
        group: 48,
        ..DeltaOptions::default()
    };
    let encoded = encode_slots(&rep, slot_refs.as_slice(), &dense, &options).unwrap();
    let cluster = ClusterSequence::open(Arc::new(encoded.bytes)).unwrap();
    let meta = cluster.meta_bytes();
    let resident = cluster.resident_bytes() as u64;
    let ratio = resident as f64 / meta.max(1) as f64;
    eprintln!("8,192-slot pack (~16 Mbp): meta {meta} B, resident {resident} B, ratio {ratio:.2}x");
    assert!(
        resident <= 6 * 1_024,
        "chunked 8,192-slot PackHeader must stay <= 6 KiB resident: {resident} B (meta {meta} B)"
    );
    cluster.verify_slices().unwrap();
    let mut out = Vec::new();
    for slot in [0usize, 1, 256, 257, 1_000, 4_096, 8_191] {
        let expected = if slot == 0 { &rep } else { &slots[slot - 1] };
        cluster
            .read_slot(slot, 0..expected.len() as u64, &mut out)
            .unwrap();
        assert_eq!(out, *expected, "slot {slot}");
    }
}

/// Multi-page slot packs, whose pages hold whole slice groups, decode each page independently
/// without cross-page loads and refuse damaged headers or pages.
#[test]
fn slot_page_boundaries() {
    let mut random = rng(0x5107_0256);
    let rep = random_bases(&mut random, 16_000);
    let mut slots: Vec<Vec<u8>> = Vec::with_capacity(600);
    for i in 0..600 {
        if i % 19 == 0 {
            slots.push(random_bases(&mut random, 500));
        } else {
            let start = random.random_range(0..10_000);
            let len = random.random_range(600..2_000);
            let mut copy = rep[start..start + len].to_vec();
            substitute(&mut copy, 0.01, &mut random);
            slots.push(copy);
        }
    }
    let refs: Vec<&[u8]> = slots.iter().map(Vec::as_slice).collect();
    let options = DeltaOptions {
        group: 24,
        ..DeltaOptions::default()
    };
    let encoded = encode_slots(&rep, refs.as_slice(), &dense_seeder(), &options).unwrap();
    // Fresh open per boundary slot checks self-contained pages with zero cross-page fetches.
    let page_len = page_len(Form::Slots, 24);
    assert_eq!(page_len, 240);
    for slot in [0usize, 1, 240, 241, 256, 264, 480, 481, 600] {
        let cache = DecodedCache::new(CACHE_BYTES);
        let cluster = ClusterSequence::open_in(
            Arc::new(encoded.bytes.clone()),
            encoded.stats.directory_bytes,
            ClusterSequence::next_id(),
            cache,
        )
        .unwrap();
        let expected = if slot == 0 { &rep } else { &slots[slot - 1] };
        let mut out = Vec::new();
        cluster
            .read_slot(slot, 0..expected.len() as u64, &mut out)
            .unwrap();
        assert_eq!(out, *expected, "slot {slot}");
        if slot > 0 {
            let p = (slot - 1) / page_len;
            assert!(cluster.cached_page(p).is_some());
            for other in 0..3 {
                if other != p {
                    assert!(
                        cluster.cached_page(other).is_none(),
                        "cross-page load {p}->{other}"
                    );
                }
            }
        }
    }
    // Single-slot pack (rep only, zero SlotPages) round-trips cleanly.
    let single = encode_slots(&rep, &[][..], &dense_seeder(), &options).unwrap();
    let one = ClusterSequence::open(Arc::new(single.bytes)).unwrap();
    assert_eq!(one.entry_count(), 1);
    assert_eq!(one.slot_len(0).unwrap(), rep.len() as u64);
    one.verify_slices().unwrap();
    let mut out = Vec::new();
    one.read_slot(0, 0..rep.len() as u64, &mut out).unwrap();
    assert_eq!(out, rep);
    // Corrupt SlotPage bytes are refused on demand.
    let mut damaged = encoded.bytes.clone();
    let pack = ClusterSequence::open(Arc::new(encoded.bytes)).unwrap();
    damaged[pack.page_at.get(0).start as usize + 1] ^= 0xff;
    let bad = ClusterSequence::open(Arc::new(damaged)).unwrap();
    assert!(bad.read_slot(1, 0..10, &mut out).is_err());
}

/// Direct piece-level tests verifying `member_tiles` sets and clears `CERT_EXACT` and `CERT_CONT`
/// accurately for forward/reverse tile seams, contig boundaries, edits, literals, jumps, flips,
/// and deletion junctions inside rows and at `4096*k` row boundaries.
#[test]
fn cert_bits_adversarial() {
    let mk = |contig: u32,
              offset: u64,
              length: u32,
              rep_start: u32,
              rep_length: u32,
              reverse: bool,
              script: Script| Drafted {
        record: Piece {
            member: 1,
            contig,
            offset,
            length,
            rep_start,
            rep_length,
            reverse,
        },
        script,
        literal: false,
        novel_owner: false,
    };
    let table_12k = ContigTable::new([12_288], Vec::new());
    let table_split = ContigTable::new([4_096, 4_096], Vec::new());
    // Single exact forward piece across 3 rows: row 0 has CERT_CONT=0, rows 1..2 have both bits.
    let (_, _, certs) = member_tiles(
        &[mk(0, 0, 12_288, 0, 12_288, false, Script::default())],
        &table_12k,
        16_384,
    );
    assert_eq!(
        certs,
        [CERT_EXACT, CERT_EXACT | CERT_CONT, CERT_EXACT | CERT_CONT]
    );
    // Seamless forward tile seam at row boundary 4096 (tile 0 -> tile 1).
    let (_, _, certs) = member_tiles(
        &[
            mk(0, 0, 4_096, 0, 4_096, false, Script::default()),
            mk(0, 4_096, 4_096, 4_096, 4_096, false, Script::default()),
        ],
        &ContigTable::new([8_192], Vec::new()),
        4_096,
    );
    assert_eq!(certs, [CERT_EXACT, CERT_EXACT | CERT_CONT]);
    // Seamless reverse tile seam at row boundary 4096 (tile 1 -> tile 0).
    let (_, _, certs) = member_tiles(
        &[
            mk(0, 0, 4_096, 4_096, 4_096, true, Script::default()),
            mk(0, 4_096, 4_096, 0, 4_096, true, Script::default()),
        ],
        &ContigTable::new([8_192], Vec::new()),
        4_096,
    );
    assert_eq!(certs, [CERT_EXACT, CERT_EXACT | CERT_CONT]);
    // 1-bp deletion junction at row boundary 4096 clears CERT_CONT on row 1.
    let (_, _, certs) = member_tiles(
        &[
            mk(0, 0, 4_096, 0, 4_096, false, Script::default()),
            mk(0, 4_096, 4_096, 4_097, 4_096, false, Script::default()),
        ],
        &ContigTable::new([8_192], Vec::new()),
        16_384,
    );
    assert_eq!(certs, [CERT_EXACT, CERT_EXACT]);
    // 1-bp deletion junction inside row 0 clears CERT_EXACT on row 0.
    let (_, _, certs) = member_tiles(
        &[
            mk(0, 0, 2_000, 0, 2_000, false, Script::default()),
            mk(0, 2_000, 2_096, 2_001, 2_096, false, Script::default()),
        ],
        &ContigTable::new([4_096], Vec::new()),
        16_384,
    );
    assert_eq!(certs, [0]);
    // Reverse strand flip at row boundary 4096 clears CERT_CONT; flip inside row clears CERT_EXACT.
    let (_, _, certs) = member_tiles(
        &[
            mk(0, 0, 4_096, 0, 4_096, false, Script::default()),
            mk(0, 4_096, 4_096, 4_096, 4_096, true, Script::default()),
        ],
        &ContigTable::new([8_192], Vec::new()),
        4_096,
    );
    assert_eq!(certs, [CERT_EXACT, CERT_EXACT]);
    let (_, _, certs) = member_tiles(
        &[
            mk(0, 0, 2_000, 0, 2_000, false, Script::default()),
            mk(0, 2_000, 2_096, 2_000, 2_096, true, Script::default()),
        ],
        &ContigTable::new([4_096], Vec::new()),
        16_384,
    );
    assert_eq!(certs, [0]);
    // Non-adjacent reference jump across tiles at boundary clears CERT_CONT.
    let (_, _, certs) = member_tiles(
        &[
            mk(0, 0, 4_096, 0, 4_096, false, Script::default()),
            mk(0, 4_096, 4_096, 8_192, 4_096, false, Script::default()),
        ],
        &ContigTable::new([8_192], Vec::new()),
        4_096,
    );
    assert_eq!(certs, [CERT_EXACT, CERT_EXACT]);
    // 1 SNP in a piece over rows 0..2 clears CERT_EXACT on its own row alone.
    let (_, _, certs) = member_tiles(
        &[mk(
            0,
            0,
            12_288,
            0,
            12_288,
            false,
            script_of(&[Edit::Snp {
                skip: 5_000,
                xor: 2,
            }]),
        )],
        &table_12k,
        16_384,
    );
    assert_eq!(certs, [CERT_EXACT, CERT_CONT, CERT_EXACT | CERT_CONT]);
    // A deletion at base 4096 clears CERT_CONT of row 1 alone, an insertion in it both bits.
    let whole = |edit: Edit<'_>, rep_length: u32| {
        let piece = mk(0, 0, 12_288, 0, rep_length, false, script_of(&[edit]));
        member_tiles(&[piece], &table_12k, 16_384).2
    };
    let del = Edit::Del {
        skip: 4_096,
        length: 3,
    };
    assert_eq!(
        whole(del, 12_291),
        [CERT_EXACT, CERT_EXACT, CERT_EXACT | CERT_CONT]
    );
    assert_eq!(
        whole(
            Edit::Ins {
                skip: 4_100,
                length: 2,
                packed: &pack_codes(&[1, 2]),
            },
            12_286
        ),
        [CERT_EXACT, CERT_CONT, CERT_EXACT | CERT_CONT]
    );
    // 1-bp literal gap right before boundary 4096 clears row 0 CERT_EXACT and row 1 CERT_CONT.
    let (_, _, certs) = member_tiles(
        &[
            mk(0, 0, 4_095, 0, 4_095, false, Script::default()),
            mk(0, 4_096, 4_096, 4_096, 4_096, false, Script::default()),
        ],
        &ContigTable::new([8_192], Vec::new()),
        16_384,
    );
    assert_eq!(certs, [0, CERT_EXACT]);
    // Contig boundary landing exactly at 4096 sets CERT_CONT=1 on row 1 (no straddling contig).
    let (_, _, certs) = member_tiles(
        &[
            mk(0, 0, 4_096, 0, 4_096, false, Script::default()),
            mk(1, 0, 4_096, 8_192, 4_096, false, Script::default()),
        ],
        &table_split,
        4_096,
    );
    assert_eq!(certs, [CERT_EXACT, CERT_EXACT | CERT_CONT]);
}

/// End-to-end tests of `ClusterSequence::certified_tiles` across whole-entry clusters and slot
/// packs: verifies exact forward/reverse/multi-tile certification with zero `SliceIndex` decodes,
/// rejection of SNPs, indels, literals, ambiguity runs, >4-tile spans, and corrupt cert padding.
#[test]
fn certified_tiles_sound() {
    let mut random = rng(0xce47_0001);
    let rep_bases = random_bases(&mut random, 30_000);
    let rep = one_contig("rep", rep_bases.clone());
    let exact_fwd = one_contig("fwd", rep_bases.clone());
    let exact_rev = one_contig("rev", reverse_complement(&rep_bases));
    let mut with_snp = rep_bases.clone();
    with_snp[6_000] = if with_snp[6_000] == b'A' { b'C' } else { b'A' };
    let mut with_del = rep_bases.clone();
    with_del.remove(6_000);
    let mut with_ins = rep_bases.clone();
    with_ins.insert(6_000, b'G');
    let mut with_n = rep_bases.clone();
    with_n[6_000..6_010].fill(b'N');
    let mut with_lit = rep_bases.clone();
    let cargo = random_bases(&mut random, 1_500);
    with_lit[5_000..6_500].copy_from_slice(&cargo);
    let members = vec![
        exact_fwd,
        exact_rev,
        one_contig("snp", with_snp),
        one_contig("del", with_del),
        one_contig("ins", with_ins),
        one_contig("amb", with_n),
        one_contig("lit", with_lit),
    ];
    let options = DeltaOptions {
        tile_bases: 4_096,
        min_novel: u32::MAX,
        ..DeltaOptions::default()
    };
    let encoded = encode_entries(&rep, &members, &options);
    let cache = DecodedCache::new(CACHE_BYTES);
    let cluster = ClusterSequence::open_in(
        Arc::new(encoded.bytes.clone()),
        encoded.stats.directory_bytes,
        ClusterSequence::next_id(),
        cache.clone(),
    )
    .unwrap();
    // Entry 0 certifies <= 4 tiles and refuses > 4 tiles.
    let (id, tiles, count) = cluster.certified_tiles((0, None), 100..12_000).unwrap();
    assert_eq!(id, cluster.id());
    assert_eq!(&tiles[..count], &[0, 1, 2]);
    assert!(cluster.certified_tiles((0, None), 0..20_000).is_none());
    // Member 1 (exact fwd) and Member 2 (exact rev) certify <= 4 tiles with ZERO slice decodes!
    let (id1, t1, c1) = cluster.certified_tiles((1, None), 100..12_000).unwrap();
    assert_eq!(id1, cluster.id());
    assert_eq!(&t1[..c1], &[0, 1, 2]);
    assert!(cluster.certified_tiles((1, None), 0..20_000).is_none());
    let (id2, t2, c2) = cluster.certified_tiles((2, None), 100..12_000).unwrap();
    assert_eq!(id2, cluster.id());
    assert!((1..=4).contains(&c2) && t2[c2 - 1] - t2[0] + 1 == c2);
    // SNP (3), deletion (4), insertion (5), ambiguity run (6), and literal (7) around offset 6000
    // MUST return None for any window touching row 1 (4096..8192).
    for m in 3..=7 {
        assert!(
            cluster.certified_tiles((m, None), 5_500..6_500).is_none(),
            "member {m} must not certify edited/literal/ambiguous row"
        );
        assert!(
            cluster.certified_tiles((m, None), 1_000..10_000).is_none(),
            "member {m} spanning edited/literal/ambiguous row must fail"
        );
    }
    // Ambiguous member (6) still certifies clean row 0 (0..4096).
    assert!(cluster.certified_tiles((6, None), 100..3_000).is_some());
    // No slice was decoded during any certified_tiles call.
    for t in 0..cluster.rep_at.len() {
        assert!(cluster.cached_slice(Block::Slice(t, 0)).is_none());
    }
    assert!(cache.usage() > 0, "the page is decoded");
    // Corrupt trailing non-zero padding bits in row_certs are refused on open.
    let bad_pad = rewrite_page(&encoded.bytes, 0, |page| {
        if page.row_counts.len() & 3 != 0 {
            *page.row_certs.last_mut().unwrap() |= 0x80;
        } else {
            page.row_certs.push(0);
        }
    });
    let bad = ClusterSequence::open(Arc::new(bad_pad)).unwrap();
    assert!(bad.table(1).is_err());
    // Slot packs certify exact forward/reverse slots and reject edited slots without SliceIndex.
    let mut edited_slot = rep_bases[..10_000].to_vec();
    edited_slot[5_000] = if edited_slot[5_000] == b'A' {
        b'T'
    } else {
        b'A'
    };
    let rev_slot = reverse_complement(&rep_bases[..10_000]);
    let slots = [
        &rep_bases[..10_000],
        rev_slot.as_slice(),
        edited_slot.as_slice(),
    ];
    let slot_enc = encode_slots(&rep_bases, &slots[..], &dense_seeder(), &options).unwrap();
    let slot_cache = DecodedCache::new(CACHE_BYTES);
    let pack = ClusterSequence::open_in(
        Arc::new(slot_enc.bytes),
        slot_enc.stats.directory_bytes,
        ClusterSequence::next_id(),
        slot_cache,
    )
    .unwrap();
    assert!(pack.certified_tiles((0, None), 0..8_000).is_some());
    assert!(pack.certified_tiles((1, None), 0..8_000).is_some());
    assert!(pack.certified_tiles((2, None), 0..8_000).is_some());
    assert!(pack.certified_tiles((3, None), 4_500..5_500).is_none());
    // No Block::Slice was decoded for slot pack certification.
    for t in 0..pack.rep_at.len() {
        assert!(pack.cached_slice(Block::Slice(t, 0)).is_none());
    }
}

/// `encode_slots_with` honors shared `stash_left` budgets (including zero/tiny budgets triggering
/// refund + Pass B fallback) and `leader_count` while reconstructing every slot identically.
#[test]
fn slots_with_budget() {
    let mut random = rng(0x51a5_0001);
    let unit = random_bases(&mut random, 1_000);
    let rep = [&unit[..], &unit[..], &random_bases(&mut random, 2_000)].concat();
    let mut slots: Vec<Vec<u8>> = Vec::new();
    for i in 0..24 {
        if i % 3 == 0 {
            slots.push(random_bases(&mut random, 900));
        } else {
            let mut copy = unit.clone();
            substitute(&mut copy, 0.01, &mut random);
            slots.push(copy);
        }
    }
    let refs: Vec<&[u8]> = slots.iter().map(Vec::as_slice).collect();
    let options = DeltaOptions {
        repeat_rescue: true,
        min_novel: 600,
        ..DeltaOptions::default()
    };
    for (budget, leaders) in [(0usize, 0usize), (1_200, 4), (1 << 20, 8)] {
        let stash = AtomicUsize::new(budget);
        let encoded = encode_slots_with(
            &rep,
            refs.as_slice(),
            &dense_seeder(),
            &options,
            Some(&stash),
            leaders,
        )
        .unwrap();
        assert_eq!(
            stash.load(Ordering::Relaxed),
            budget,
            "every charge is refunded"
        );
        let pack = ClusterSequence::open(Arc::new(encoded.bytes)).unwrap();
        pack.verify_slices().unwrap();
        let mut out = Vec::new();
        for (slot, expected) in std::iter::once(&rep).chain(&slots).enumerate() {
            pack.read_slot(slot, 0..expected.len() as u64, &mut out)
                .unwrap();
            assert_eq!(
                out, *expected,
                "budget={budget} leaders={leaders} slot={slot}"
            );
        }
    }
}

/// Zero-alloc `segment_gain` matches `rescue_gain(&cut_segment(...))` bit-for-bit across forward
/// and reverse segments with SNPs, insertions, tile-straddling deletions, and multi-tile fanout.
#[test]
fn segment_gain_parity() {
    let mut random = rng(0x9a1a_5e90);
    let rep_bases = random_bases(&mut random, 20_000);
    let rep_c = [(&b"r"[..], &rep_bases[..])];
    let reference = Reference::new(&rep_c, &dense_seeder(), true).unwrap();
    let tile = 4_096u64;
    for case in 0..80 {
        let reverse = case % 2 == 1;
        let oriented = reference.strand(reverse);
        let rep_start = random.random_range(0..8_000u64);
        let rep_len = random.random_range(1_200..9_000u64);
        let rep_end = (rep_start + rep_len).min(oriented.len() as u64);
        let mem_start = random.random_range(0..500u64);
        let covered = random.random_range(0..=mem_start);
        let mut changes = Vec::new();
        let mut codes = vec![0u8; mem_start as usize];
        let mut pos = rep_start;
        while pos < rep_end {
            let step = random.random_range(8..180u64).min(rep_end - pos);
            codes.extend_from_slice(&oriented[pos as usize..(pos + step) as usize]);
            pos += step;
            if pos >= rep_end {
                break;
            }
            match random.random_range(0..6) {
                0..=2 => {
                    let xor = random.random_range(1..=3u8);
                    let alt = oriented[pos as usize] ^ xor;
                    changes.push(Change {
                        at: pos,
                        kind: ChangeKind::Snp(alt),
                    });
                    codes.push(alt);
                    pos += 1;
                }
                3 => {
                    let del = random.random_range(1..=200u64).min(rep_end - pos);
                    changes.push(Change {
                        at: pos,
                        kind: ChangeKind::Del(del),
                    });
                    pos += del;
                }
                _ => {
                    let ins_len = random.random_range(1..=20usize);
                    let ins: Vec<u8> = (0..ins_len).map(|_| random.random_range(0..4u8)).collect();
                    codes.extend_from_slice(&ins);
                    changes.push(Change {
                        at: pos,
                        kind: ChangeKind::Ins(ins),
                    });
                }
            }
        }
        let seg = Segment {
            member: mem_start..codes.len() as u64,
            rep: rep_start..rep_end,
            reverse,
            changes,
        };
        let mut tiles = vec![0u64, 2];
        tiles.sort_unstable();
        let fast = segment_gain(&reference, &seg, covered, &tiles, tile, MIN_SLOT_PIECE);
        let cut = cut_segment(&reference, seg, tile, MIN_SLOT_PIECE, &codes);
        let ref_gain = rescue_gain(&cut, covered, &tiles, tile);
        assert_eq!(fast, ref_gain, "case={case} reverse={reverse}");
    }
}

/// 8-byte `u64` word-wise `extend_left`, `extend_right`, `match_prefix`, and `match_suffix` match
/// byte-by-byte reference implementations across all alignments, mismatch rates, and X-drop cutoffs.
#[test]
fn word_extend_parity() {
    let mut random = rng(0xe17e_8008);
    let naive_right = |ori: &[u8], codes: &[u8], member: u64, rep: u64| {
        let reach = (codes.len() as u64 - member).min(ori.len() as u64 - rep);
        let (mut score, mut best, mut taken) = (0i64, 0i64, 0u64);
        let mut changes = Vec::new();
        for step in 0..reach {
            let (m, r) = ((member + step) as usize, (rep + step) as usize);
            if codes[m] == ori[r] {
                score += 1;
            } else {
                score -= MISMATCH;
                changes.push(Change {
                    at: r as u64,
                    kind: ChangeKind::Snp(codes[m]),
                });
            }
            if score > best {
                (best, taken) = (score, step + 1);
            } else if score < best - X_DROP {
                break;
            }
        }
        let end = rep + taken;
        changes.retain(|c| c.at < end);
        (member + taken, end, changes)
    };
    let naive_left = |ori: &[u8], codes: &[u8], member: u64, rep: u64, floor: u64| {
        let reach = (member - floor).min(rep);
        let (mut score, mut best, mut taken) = (0i64, 0i64, 0u64);
        let mut seen = Vec::new();
        for step in 1..=reach {
            let (m, r) = ((member - step) as usize, (rep - step) as usize);
            if codes[m] == ori[r] {
                score += 1;
            } else {
                score -= MISMATCH;
                seen.push(Change {
                    at: r as u64,
                    kind: ChangeKind::Snp(codes[m]),
                });
            }
            if score > best {
                (best, taken) = (score, step);
            } else if score < best - X_DROP {
                break;
            }
        }
        seen.retain(|c| c.at >= rep - taken);
        seen.reverse();
        (taken, seen)
    };
    for case in 0..100 {
        let len = random.random_range(1..160usize);
        let ori: Vec<u8> = (0..len).map(|_| random.random_range(0..4u8)).collect();
        let mut codes = ori.clone();
        let p = [0.0, 0.02, 0.12, 0.35, 0.8][case % 5];
        for c in &mut codes {
            if random.random_bool(p) {
                *c ^= random.random_range(1..=3u8);
            }
        }
        let m_off = random.random_range(0..=len as u64);
        let r_off = random.random_range(0..=len as u64);
        let floor = random.random_range(0..=m_off);
        let mut got_r = Vec::new();
        let (gm, gr) = extend_right(&ori, &codes, m_off, r_off, &mut got_r);
        let (em, er, exp_r) = naive_right(&ori, &codes, m_off, r_off);
        assert_eq!((gm, gr, got_r), (em, er, exp_r), "right case={case}");
        let (gl, got_l) = extend_left(&ori, &codes, m_off, r_off, floor);
        let (el, exp_l) = naive_left(&ori, &codes, m_off, r_off, floor);
        assert_eq!((gl, got_l), (el, exp_l), "left case={case}");
        let mp = match_prefix(&codes, &ori);
        let ep = codes.iter().zip(&ori).take_while(|(a, b)| a == b).count();
        assert_eq!(mp, ep, "prefix case={case}");
        let lim = random.random_range(0..=len);
        let ms = match_suffix(&codes, &ori, lim);
        let es = (0..lim)
            .take_while(|&i| codes[len - 1 - i] == ori[len - 1 - i])
            .count();
        assert_eq!(ms, es, "suffix case={case}");
    }
}

#[test]
fn delta_seeds_avx2() {
    let mut random = rng(0x9182);
    for &k in &[15usize, 21, 25, 31] {
        let mask = (1u64 << (2 * k)) - 1;
        let shift = 2 * (k - 1);
        let hom_mask = (1u64 << (2 * (k - 1))) - 1;
        let di_mask = (1u64 << (2 * (k - 2))) - 1;
        for &len in &[256usize, 257, 300, 1023, 1024, 2051] {
            let codes: Vec<u8> = (0..len).map(|_| random.random_range(0u8..4)).collect();
            for &cut in &[u64::MAX / 64, u64::MAX / 16, u64::MAX / 4, u64::MAX] {
                let mut got = Vec::new();
                scan_delta_seeds(&codes, k, cut, &mut got);
                let mut exp = Vec::new();
                let (mut fwd, mut rev) = seed_prefix(&codes[..k - 1], shift);
                for (pos, &c) in codes[k - 1..].iter().enumerate() {
                    let b = u64::from(c);
                    fwd = ((fwd << 2) | b) & mask;
                    rev = (rev >> 2) | ((3 ^ b) << shift);
                    let canon = fwd.min(rev);
                    let h = mix_delta(canon);
                    if h <= cut {
                        push_delta_seed(h, canon, pos, rev < fwd, hom_mask, di_mask, &mut exp);
                    }
                }
                if exp.is_empty() {
                    scan_delta_min(&codes, k, 0, &mut exp);
                }
                assert_eq!(got, exp, "k={k} len={len} cut={cut:#x}");
            }
        }
    }
}

/// A lazy scan maps a member onto the same segments as one of all its seeds, and gives the same
/// seeds within every gap that the mapper asks for later, whether it skipped them or not.
#[test]
fn lazy_scan_exact() {
    let mut random = rng(0x1a27);
    let genome = random_bases(&mut random, 60_000);
    let seeder = Seeder::new(SeedScheme::default()).unwrap();
    let rep = [(&b"rep"[..], &genome[..])];
    let reference = Reference::new_with_cut(
        &rep,
        &seeder,
        delta_cut(&seeder, Form::Contigs),
        (true, REFERENCE_CAP),
    )
    .unwrap();
    let (k, cut) = (reference.k as usize, reference.cut);
    let mut skipped = 0;
    for case in 0..60 {
        let from = random.random_range(0..40_000);
        let mut bases = genome[from..from + random.random_range(200..20_000)].to_vec();
        substitute(&mut bases, [0.0, 0.001, 0.02, 0.2][case % 4], &mut random);
        bases = indels(&bases, case % 7, &mut random);
        if case % 3 == 0 {
            let at = random.random_range(0..bases.len());
            let length = random.random_range(100..5_000);
            bases.splice(at..at, random_bases(&mut random, length));
        }
        let codes = bytes_to_codes(&bases);
        let mut seeds = Vec::new();
        scan_delta_seeds(&codes, k, cut, &mut seeds);
        let mut all = SeedScan::known(&codes, k, seeds);
        let mut lazy = SeedScan::new(&codes, (k, cut), Vec::new());
        let shape = |segment: Segment| {
            let Segment { member, rep, .. } = segment;
            (member, rep, segment.reverse, segment.changes)
        };
        let mapped = |scan: &mut SeedScan<'_>| -> Vec<_> {
            let segments = build_lazy(&reference, scan, MIN_PIECE);
            segments.into_iter().map(shape).collect()
        };
        assert_eq!(mapped(&mut lazy), mapped(&mut all), "case {case}");
        skipped += lazy.holes.iter().map(Range::len).sum::<usize>();
        for _ in 0..8 {
            let start = random.random_range(0..codes.len() as u64);
            let gap = start..random.random_range(start..=codes.len() as u64);
            lazy.fill(&gap);
            let within = |seeds: &[Seed]| seeds_within(seeds, &gap, k as u64);
            assert_eq!(within(&lazy.seeds), within(&all.seeds), "case {case}");
        }
    }
    assert!(skipped > 100_000, "{skipped}");
}

/// Two pages of drafts that use every part of the format: lineages with SNPs and indels, either
/// strand, own breakpoints, ambiguity codes, short insertions of one member, long ones of one
/// member that the reference drops again, and long ones that lineages share.
fn varied_drafts(random: &mut StdRng) -> (Entry, Vec<Entry>) {
    let genome = random_bases(random, 70_000);
    let shared: Vec<Vec<u8>> = (0..4).map(|_| random_bases(random, 5_300)).collect();
    let lineages: Vec<Vec<u8>> = (0..4)
        .map(|_| {
            let mut bases = genome.clone();
            substitute(&mut bases, 0.004, random);
            indels(&bases, 8, random)
        })
        .collect();
    let members = (0..70)
        .map(|index| {
            let mut bases = lineages[index % 4].clone();
            substitute(&mut bases, 0.0006, random);
            for length in [random.random_range(12..200), random.random_range(12..60)] {
                let at = random.random_range(500..bases.len() - 500);
                bases.splice(at..at, random_bases(random, length));
            }
            if index % 9 == 0 {
                let at = random.random_range(500..bases.len() - 500);
                bases.splice(at..at, random_bases(random, 1_700));
            }
            if index % 5 < 2 {
                bases.splice(9_000..9_000, shared[index % 4].iter().copied());
            }
            bases[30_000 + index * 7..30_040 + index * 7].fill(b'N');
            bases[45_000..45_200].make_ascii_lowercase();
            let mut cuts: Vec<usize> = (0..6)
                .map(|_| random.random_range(1..bases.len()))
                .collect();
            cuts.extend([0, bases.len()]);
            cuts.sort_unstable();
            cuts.dedup();
            (cuts.windows(2).enumerate())
                .map(|(at, pair)| {
                    let contig = &bases[pair[0]..pair[1]];
                    let turned = random.random::<bool>();
                    let contig = match turned {
                        true => reverse_complement(contig),
                        false => contig.to_vec(),
                    };
                    (format!("m{index}_{at}").into_bytes(), contig)
                })
                .collect()
        })
        .collect();
    let rep = vec![
        (b"r0".to_vec(), genome[..41_000].to_vec()),
        (b"r1".to_vec(), genome[41_000..].to_vec()),
    ];
    (rep, members)
}

/// Encodes `rep` and `members` with `stash` bytes for literals, and gives back what they left.
fn encode_stashed(
    rep: &Entry,
    members: &[Entry],
    options: &DeltaOptions,
    stash: usize,
) -> (EncodedCluster, usize) {
    let views: Vec<Vec<(&[u8], &[u8])>> = members.iter().map(borrowed).collect();
    let member_views: Vec<EntryContigs<'_>> = views.iter().map(Vec::as_slice).collect();
    let left = AtomicUsize::new(stash);
    let rep = borrowed(rep);
    let encoded = encode(
        RepInput::Ascii(&rep),
        &member_views[..],
        &seeder(),
        options,
        Form::Contigs,
        Some(&left),
        0,
        None,
    );
    let (encoded, _) = encoded.unwrap().unwrap();
    (encoded, left.into_inner())
}

/// Checks that hold in every build profile: a cluster with pruned and split pieces, slices past
/// their cap, inline and pooled literals and lazy pages reads back exactly; its bytes do not
/// depend on the literal stash, which gets back exactly what it lent.
#[test]
fn verified_round_trip() {
    let mut random = rng(0x7e51);
    let (rep, members) = varied_drafts(&mut random);
    let open = DeltaOptions {
        tile_bases: 8_192,
        ..DeltaOptions::default()
    };
    let capped = DeltaOptions {
        slice_cap: 900,
        ..open
    };
    let free = round_trip(&rep, &members, &open);
    let tight = round_trip(&rep, &members, &capped);
    assert!(free.inline_bases > 1_000, "{free:?}");
    assert!(free.literal_bases > 7 * 1_700, "{free:?}");
    assert!(free.novel_bases >= 4 * 5_200, "{free:?}");
    assert!(
        tight.literal_bases > 2 * free.literal_bases,
        "{tight:?} {free:?}"
    );
    for options in [&open, &capped] {
        let (whole, left) = encode_stashed(&rep, &members, options, STASH_CAP);
        assert_eq!(left, STASH_CAP);
        for stash in [0, 700, 40_000] {
            let (encoded, left) = encode_stashed(&rep, &members, options, stash);
            assert!(encoded.bytes == whole.bytes, "stash {stash}");
            assert_eq!(left, stash);
        }
    }
    let (encoded, _) = encode_stashed(&rep, &members, &open, STASH_CAP);
    let mut anatomy = Anatomy::default();
    anatomy.add(&encoded.bytes);
    assert_eq!(anatomy.lone_novel, 0);
    assert!(anatomy.exact > 0 && anatomy.dels > 0 && anatomy.inserts > 0);
    let cluster = ClusterSequence::open(Arc::new(encoded.bytes)).unwrap();
    assert_eq!(cluster.page_at.len(), 2);
    let reversed = |t: usize| {
        let page = cluster.dir_page(0).unwrap();
        let slice = cluster.decode_slice(Block::Slice(t, 0), Some(&page));
        slice.is_ok_and(|slice| slice.pieces().iter().any(|piece| piece.reverse))
    };
    assert!((0..cluster.rep_at.len()).any(reversed));
}

/// The read back of a fresh cluster refuses one whose bases, contigs, names or entries are not
/// those that went in, in every build profile.
#[test]
fn wrong_entries_refused() {
    let mut random = rng(0x7e52);
    let (rep, members) = varied_drafts(&mut random);
    let views: Vec<Vec<(&[u8], &[u8])>> = (std::iter::once(&rep).chain(&members))
        .map(borrowed)
        .collect();
    let checks: Vec<Check> = (views.iter())
        .map(|contigs| {
            let (shape, _) = Form::Contigs.describe(contigs).unwrap();
            Check::new(digest_codes(&codes_of(contigs)), &shape)
        })
        .collect();
    let encoded = || encode_entries(&rep, &members, &DeltaOptions::default());
    let verify = |checks: &[Check]| verify_encoded(encoded(), checks).map(|_| ());
    verify(&checks).unwrap();
    for entry in [0, 1, 47, 48, 49, 70] {
        let mut other = checks.clone();
        other[entry].codes ^= 1;
        let error = verify(&other).unwrap_err().to_string();
        assert!(error.contains(&format!("another entry {entry}")), "{error}");
        let mut other = checks.clone();
        other[entry].shape ^= 1;
        assert!(verify(&other).is_err(), "contigs of entry {entry}");
    }
    let mut swapped = checks.clone();
    swapped.swap(3, 7);
    assert!(verify(&swapped).is_err());
    assert!(verify(&checks[..70]).is_err());
}

/// Past the room of the shared reference new bases stay literal: the cluster or pack still
/// encodes, reads back exactly, and its reference never passes the cap beyond its lead.
#[test]
fn full_reference_literal() {
    let mut random = rng(0x4ef);
    let rep_bases = random_bases(&mut random, 20_000);
    let novel: Vec<Vec<u8>> = (0..12).map(|_| random_bases(&mut random, 6_000)).collect();
    // Each new stretch occurs in two members, so an open reference takes all of them.
    let members: Vec<Entry> = (0..24)
        .map(|at| {
            let own = &novel[at % 12];
            one_contig(
                &format!("m{at}"),
                [&rep_bases[..9_000], own, &rep_bases[9_000..]].concat(),
            )
        })
        .collect();
    let rep = one_contig("rep", rep_bases.clone());
    let capped = |max_reference: u64| DeltaOptions {
        max_reference,
        ..DeltaOptions::default()
    };
    let open = round_trip(&rep, &members, &DeltaOptions::default());
    // A few bases at the ends may match the representative by chance.
    assert!(
        (12 * 5_950..=12 * 6_000).contains(&open.novel_bases),
        "{open:?}"
    );
    let part = round_trip(&rep, &members, &capped(45_000));
    assert!((6_000..=25_000).contains(&part.novel_bases), "{part:?}");
    assert!(part.literal_bases >= 2 * 8 * 5_900, "{part:?}");
    // A representative longer than the cap opens the reference alone.
    let none = round_trip(&rep, &members, &capped(10_000));
    assert_eq!(none.novel_bases, 0);
    assert!(none.literal_bases >= 24 * 5_900, "{none:?}");
    // Leaders of a slot pack past the room lose their copies and turn literal with them.
    let slots: Vec<&[u8]> = novel.iter().chain(&novel).map(Vec::as_slice).collect();
    for max_reference in [u64::MAX, 45_000, 1] {
        let options = capped(max_reference);
        let leaders = 13;
        let encoded = encode_slots_with(
            &rep_bases,
            &slots[..],
            &dense_seeder(),
            &options,
            None,
            leaders,
        )
        .unwrap();
        let pack = ClusterSequence::open(Arc::new(encoded.bytes)).unwrap();
        assert!(pack.reference_bases() <= max_reference.max(20_000));
        let mut out = Vec::new();
        for (slot, expected) in slots.iter().enumerate() {
            pack.read_slot(slot + 1, 0..6_000, &mut out).unwrap();
            assert!(out == *expected, "slot {slot} within {max_reference}");
        }
    }
}

/// Short literals lie with the piece beside them: windows over them read no literal tile, and
/// members that share one store it once.
#[test]
fn short_literals_inline() {
    let mut random = rng(0x111e);
    let rep_bases = random_bases(&mut random, 30_000);
    let insert = random_bases(&mut random, 120);
    let members: Vec<Entry> = (0..40)
        .map(|at| {
            let bases = [&rep_bases[1_000..12_000], &insert, &rep_bases[20_000..]].concat();
            let bases = match at % 2 {
                0 => bases,
                _ => reverse_complement(&bases),
            };
            one_contig(&format!("m{at}"), bases)
        })
        .collect();
    let rep = one_contig("rep", rep_bases);
    let stats = round_trip(&rep, &members, &DeltaOptions::default());
    // The ends of the pieces may take a few bases of the insert that match by chance.
    assert_eq!(stats.literal_bases, 0, "{stats:?}");
    assert!(
        (40 * 100..=40 * 120).contains(&stats.inline_bases),
        "{stats:?}"
    );
    assert!(stats.slice_bytes < 1_500, "{stats:?}");
    let pooled = DeltaOptions {
        max_inline: 0,
        ..DeltaOptions::default()
    };
    let stats = round_trip(&rep, &members, &pooled);
    assert_eq!(stats.inline_bases, 0);
    assert!(stats.literal_bases >= 40 * 100, "{stats:?}");
}

/// An inline gap that its slice has no room for turns literal without a second copy of its codes
/// in the stash: a cluster encoded from the stash equals one that reads its members again.
#[test]
fn dropped_gap_literal() {
    let mut random = rng(0x1d0e);
    let rep = one_contig("rep", random_bases(&mut random, 4_096));
    let novel = random_bases(&mut random, 1_134);
    let next = random_bases(&mut random, 1_000);
    // Others copy the new bases but for 974..1124 and the ten after them, a copy too short to
    // keep, so the stash holds the gap 974..1134 in three spans that the tile end and it cut.
    let mut members = vec![
        vec![
            (b"novel".to_vec(), novel.clone()),
            (b"alone".to_vec(), random_bases(&mut random, 50)),
            (b"next".to_vec(), next.clone()),
        ],
        one_contig("head", novel[..974].to_vec()),
        one_contig("tail", [&novel[1_124..], &next].concat()),
    ];
    // Copies of the first tile with substitutions of their own, which take more than its slice may.
    for at in 0..36 {
        let mut bases = novel[..974].to_vec();
        for start in (30..930).step_by(55) {
            let site = start + random.random_range(0..20);
            substitute(&mut bases[site..=site], 1.0, &mut random);
        }
        members.push(one_contig(&format!("copy_{at}"), bases));
    }
    let open = DeltaOptions {
        tile_bases: 1_024,
        ..DeltaOptions::default()
    };
    let capped = DeltaOptions {
        slice_cap: 256,
        ..open
    };
    let free = round_trip(&rep, &members, &open);
    assert_eq!(
        (free.inline_bases, free.literal_bases),
        (160, 50),
        "{free:?}"
    );
    let tight = round_trip(&rep, &members, &capped);
    // The gap is the largest piece of the slice, so it goes before any copy of the reference.
    assert_eq!(tight.inline_bases, 0, "{tight:?}");
    let copies = tight.literal_bases - (160 + 50);
    assert!(copies > 0 && copies.is_multiple_of(974), "{tight:?}");
    let entries: Vec<&Entry> = std::iter::once(&rep).chain(&members).collect();
    let decoded = [STASH_CAP, 0].map(|stash| {
        let (encoded, left) = encode_stashed(&rep, &members, &capped, stash);
        assert_eq!(left, stash);
        let cluster = ClusterSequence::open(Arc::new(encoded.bytes)).unwrap();
        let mut decoded = Vec::new();
        for (entry, contigs) in entries.iter().enumerate() {
            let table = cluster.table(entry).unwrap();
            assert_eq!(table.contig_count(), contigs.len());
            let mut bases = Vec::new();
            cluster
                .read_bases(entry, 0..table.bases(), &mut bases)
                .unwrap();
            let expected: Vec<&[u8]> = contigs.iter().map(|(_, own)| own.as_slice()).collect();
            assert!(
                bases == expected.concat(),
                "entry {entry} with stash {stash}"
            );
            let mut lengths = Vec::new();
            table.encode(&mut lengths);
            decoded.push((lengths, bases));
        }
        decoded
    });
    assert!(decoded[0] == decoded[1]);
}

/// A weak handle to a decoded tile, as the thread-local cache keeps many, holds the counts and a
/// pointer once the tile is evicted, never its bases.
#[test]
fn evicted_tiles_freed() {
    let tile = TileBytes::from(vec![7u8; 8_192]);
    assert_eq!(size_of_val(&*tile.0), size_of::<&[u8]>());
    let weak = WeakDecoded::from_decoded(&Decoded::Tile(tile.clone()));
    assert!(weak.alive() && weak.upgrade().is_some());
    drop(tile);
    assert!(!weak.alive() && weak.upgrade().is_none());
}

/// A released cluster leaves no decoded block of its own in the cache it shares, keeps those of
/// other clusters, and reads the same again; its list of kept blocks stays bounded.
#[test]
fn release_drops_blocks() {
    let mut random = rng(0x4e1e);
    let (rep, members) = varied_drafts(&mut random);
    let encoded = encode_entries(&rep, &members, &DeltaOptions::default());
    let cache = DecodedCache::new(CACHE_BYTES);
    let bytes = Arc::new(encoded.bytes);
    let open = || {
        let (id, meta) = (ClusterSequence::next_id(), encoded.stats.directory_bytes);
        ClusterSequence::open_in(bytes.clone(), meta, id, cache.clone()).unwrap()
    };
    let (one, other) = (open(), open());
    let read_all = |cluster: &ClusterSequence| -> Vec<Vec<u8>> {
        (0..cluster.entry_count())
            .map(|entry| {
                let mut out = Vec::new();
                let bases = cluster.slot_len(entry).unwrap();
                cluster.read_bases(entry, 0..bases, &mut out).unwrap();
                out
            })
            .collect()
    };
    let all = read_all(&one);
    let own = cache.usage();
    assert!(own > 0);
    assert!(read_all(&other) == all);
    assert_eq!(cache.usage(), 2 * own);
    one.release();
    assert_eq!(cache.usage(), own);
    assert!(read_all(&one) == all);
    other.release();
    one.release();
    assert_eq!(cache.usage(), 0);
    for _ in 0..4 * KEPT_BLOCKS {
        one.keep(Block::Rep(0), Decoded::Tile(TileBytes::from(vec![0u8; 8])));
    }
    assert!(lock(&one.kept).len() <= 2 * KEPT_BLOCKS);
}

/// Read-ahead on a slow source takes one round of reads per wave, for pages, slices and tiles,
/// however many entries share a cluster; the windows then read exactly without another round.
#[test]
fn waves_read_once() {
    use super::super::read_waves::{PackReads, warm_blocks, warm_pages};
    let mut random = rng(0x3a7e);
    let rep = representative(0x3a7f, 150_000);
    let members = clonal_strains(&rep, 300, &mut random);
    let rep = one_contig("rep", rep);
    let encoded = encode_entries(&rep, &members, &DeltaOptions::default());
    let source = Counted::new(&encoded.bytes, ReadCost::Network);
    let open = || Arc::new(ClusterSequence::open(source.clone()).unwrap());
    let windows: Vec<(usize, Range<u64>)> = (0..301).map(|e| (e, 40_000..43_000)).collect();
    let read = |pack: &ClusterSequence| -> Vec<Vec<u8>> {
        (windows.iter())
            .map(|(entry, range)| {
                let mut out = Vec::new();
                pack.read_bases(*entry, range.clone(), &mut out).unwrap();
                out
            })
            .collect()
    };
    let plain = open();
    source.take();
    let expected = read(&plain);
    let (demand, _) = source.take();
    let pack = open();
    source.take();
    let reads = [PackReads {
        pack: pack.clone(),
        base: 0,
        requests: windows.clone(),
    }];
    warm_pages(source.as_ref(), &reads, 64 << 20);
    warm_blocks(source.as_ref(), &reads, (64 << 20, true));
    let (waves, _) = source.take();
    assert!(waves <= 3 && demand > 3 * waves, "{waves} of {demand}");
    assert!(read(&pack) == expected);
    assert_eq!(source.take(), (0, 0));
}
