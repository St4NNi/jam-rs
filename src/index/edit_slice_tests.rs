//! Round-trip, window and damage tests of edit slices against a direct replay of their scripts.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::*;
use crate::test_support::rng;
use rand::RngExt;
use rand::rngs::StdRng;

const TILE: u32 = 4_096;

/// One piece with the member codes that its script makes, base by base.
struct Case {
    member: u32,
    start: u64,
    rep_start: u32,
    rep_length: u32,
    reverse: bool,
    script: Script,
    codes: Vec<u8>,
    /// The tile base that each member base copies without a change.
    copies: Vec<Option<u32>>,
}

/// Replays `script` over tile bases `rep_start..rep_start + rep_length` of `tile`.
fn replay(tile: &[u8], case: &mut Case) {
    let place = |oriented: u32| match case.reverse {
        true => case.rep_start + case.rep_length - 1 - oriented,
        false => case.rep_start + oriented,
    };
    let code = |oriented: u32| {
        let code = tile[place(oriented) as usize];
        if case.reverse { 3 - code } else { code }
    };
    let (mut codes, mut copies, mut at) = (Vec::new(), Vec::new(), 0u32);
    let copy = |at: &mut u32, count: u32, codes: &mut Vec<u8>, copies: &mut Vec<_>| {
        for _ in 0..count {
            codes.push(code(*at));
            copies.push(Some(place(*at)));
            *at += 1;
        }
    };
    for edit in case.script.edits() {
        match edit {
            Edit::Snp { skip, xor } => {
                copy(&mut at, skip, &mut codes, &mut copies);
                codes.push(code(at) ^ xor);
                copies.push(None);
                at += 1;
            }
            Edit::Del { skip, length } => {
                copy(&mut at, skip, &mut codes, &mut copies);
                at += length;
            }
            Edit::Ins {
                skip,
                length,
                packed,
            } => {
                copy(&mut at, skip, &mut codes, &mut copies);
                for base in 0..length as usize {
                    codes.push(packed[base / 4] >> (2 * (base % 4)) & 3);
                    copies.push(None);
                }
            }
        }
    }
    let left = case.rep_length - at;
    copy(&mut at, left, &mut codes, &mut copies);
    (case.codes, case.copies) = (codes, copies);
}

/// A script of `edits` edits over `rep_length` bases, some of them side by side.
fn script(random: &mut StdRng, rep_length: u32, edits: usize) -> Script {
    let (mut script, mut left) = (Script::default(), rep_length);
    for _ in 0..edits {
        let skip = match random.random_range(0..4) {
            0 => 0,
            _ => random.random_range(0..=(2 * rep_length / edits as u32).min(left)),
        };
        left -= skip.min(left);
        match random.random_range(0..6) {
            0 if left > 0 => {
                let length = random.random_range(1..=left.min(40));
                script.push(Edit::Del { skip, length });
                left -= length;
            }
            1 => {
                let length = random.random_range(1..60usize);
                let codes: Vec<u8> = (0..length).map(|_| random.random_range(0..4)).collect();
                script.insert(skip, &codes);
            }
            _ if left > 0 => {
                let xor = random.random_range(1..4);
                script.push(Edit::Snp { skip, xor });
                left -= 1;
            }
            _ => break,
        }
    }
    script
}

/// Pieces of members 1 to 48: whole copies, pieces at either tile edge or within, on both
/// strands, with none to many edits, and literal pieces between them.
fn cases(tile: &[u8], seed: u64) -> Vec<Case> {
    let mut random = rng(seed);
    let mut cases = Vec::new();
    // Lineages share scripts, so sites have several takers.
    let shared: Vec<Script> = (0..4).map(|_| script(&mut random, TILE, 30)).collect();
    for member in (1..49).filter(|member| member % 7 != 0) {
        let mut start = random.random_range(0..5_000_000u64);
        for _ in 0..random.random_range(1..4) {
            let reverse = random.random::<bool>();
            let mut case = Case {
                member,
                start,
                rep_start: 0,
                rep_length: TILE,
                reverse,
                script: Script::default(),
                codes: Vec::new(),
                copies: Vec::new(),
            };
            match random.random_range(0..6) {
                0 => {}
                1 => {
                    case.rep_length = 0;
                    let length = random.random_range(1..256usize);
                    let codes: Vec<u8> = (0..length).map(|_| random.random_range(0..4)).collect();
                    case.script.insert(0, &codes);
                }
                2 => case.script = shared[random.random_range(0..4)].clone(),
                kind => {
                    let length = random.random_range(20..TILE);
                    case.rep_length = length;
                    case.rep_start = match kind {
                        3 => 0,
                        4 => TILE - length,
                        _ => random.random_range(0..=TILE - length),
                    };
                    let edits = random.random_range(0..12);
                    case.script = script(&mut random, length, edits);
                }
            }
            replay(tile, &mut case);
            if case.codes.is_empty() {
                continue;
            }
            start += case.codes.len() as u64 + random.random_range(0..3) * 500;
            cases.push(case);
        }
    }
    cases
}

fn stored(cases: &[Case]) -> Vec<SlicePiece<'_>> {
    (cases.iter())
        .map(|case| SlicePiece {
            member: case.member,
            start: case.start,
            length: case.codes.len() as u32,
            rep_start: case.rep_start,
            rep_length: case.rep_length,
            reverse: case.reverse,
            script: &case.script,
        })
        .collect()
}

fn tile_codes() -> Vec<u8> {
    let mut random = rng(0x711e);
    (0..TILE).map(|_| random.random_range(0..4)).collect()
}

fn members(member: u32) -> Result<u64, IndexError> {
    match member < 49 {
        true => Ok(6_000_000),
        false => Err(slice_wrong()),
    }
}

/// Every window of every piece reads the bases that its script makes, and reports the tile
/// bases it copies exactly when no edit lies within it.
#[test]
fn windows_match_scripts() {
    let tile = tile_codes();
    let packed = pack_codes(&tile);
    let mut random = rng(0x51ce);
    for seed in 0..12 {
        let cases = cases(&tile, seed);
        let mut pieces = stored(&cases);
        // The order of the pieces given does not change the slice.
        let bytes = encode_slice(&pieces, u64::from(TILE));
        pieces.reverse();
        assert!(encode_slice(&pieces, u64::from(TILE)) == bytes);
        let slice = SliceIndex::decode(&bytes, u64::from(TILE), members).unwrap();
        assert_eq!(slice.pieces().len(), cases.len());
        for case in &cases {
            let whole = case.start..case.start + case.codes.len() as u64;
            let (index, placed) = (slice.pieces_of(case.member as usize, &whole))
                .find(|(_, placed)| placed.start == case.start)
                .unwrap();
            assert_eq!(placed.end(), whole.end);
            let mut windows: Vec<_> = (0..40)
                .map(|_| {
                    let from = random.random_range(0..case.codes.len());
                    let to = random.random_range(from + 1..=(from + 300).min(case.codes.len()));
                    from..to
                })
                .collect();
            windows.push(0..case.codes.len());
            for window in windows {
                let range = case.start + window.start as u64..case.start + window.end as u64;
                let mut out = Vec::new();
                slice.append(&packed, index, &range, &mut out);
                let expected: Vec<u8> = (case.codes[window.clone()].iter())
                    .map(|&code| b"ACGT"[usize::from(code)])
                    .collect();
                assert!(
                    out == expected,
                    "seed {seed} piece {index} window {window:?}"
                );
                let copies = &case.copies[window];
                let step = |pair: &[Option<u32>]| match (pair[0], pair[1]) {
                    (Some(a), Some(b)) if case.reverse => a == b + 1,
                    (Some(a), Some(b)) => a + 1 == b,
                    _ => false,
                };
                let exact = copies[0].is_some() && copies.windows(2).all(step);
                let expected = exact.then(|| {
                    let (a, b) = (copies[0].unwrap(), copies[copies.len() - 1].unwrap());
                    a.min(b)..a.max(b) + 1
                });
                assert_eq!(slice.copied(index, range), expected, "seed {seed} {index}");
            }
        }
    }
}

/// A script gives back its edits in order, with insertions of every length up to five words, and
/// a turned square of bits swaps rows and columns.
#[test]
fn packed_words_exact() {
    let mut random = rng(0x51d0);
    let codes: Vec<u8> = (0..80).map(|_| random.random_range(0..4)).collect();
    let packed: Vec<Vec<u8>> = (1..=80)
        .map(|length| pack_codes(&codes[..length]))
        .collect();
    let mut expected = Vec::new();
    for (skip, packed) in packed.iter().enumerate() {
        let (skip, length) = (skip as u32 * 13_001, skip as u32 + 1);
        let xor = random.random_range(1..4);
        expected.extend([
            Edit::Snp { skip, xor },
            Edit::Ins {
                skip,
                length,
                packed,
            },
            Edit::Del { skip, length },
        ]);
    }
    let mut script = Script::default();
    expected.iter().for_each(|&edit| script.push(edit));
    let finished = script.finish();
    assert!(script.is_empty() && finished.edits().eq(expected));
    let words: [u64; 64] = std::array::from_fn(|_| random.random());
    let mut turned = words;
    turn_bits(&mut turned);
    for (row, word) in words.iter().enumerate() {
        for (column, turned) in turned.iter().enumerate() {
            assert_eq!(word >> column & 1, turned >> row & 1, "{row} {column}");
        }
    }
}

/// A site that many members take is stored once, so clones of one strain cost far less than
/// their scripts alone.
#[test]
fn shared_sites_once() {
    let mut random = rng(0x51cf);
    let mut strain = Script::default();
    for _ in 0..60 {
        let (skip, xor) = (random.random_range(0..60), random.random_range(1..4));
        strain.push(Edit::Snp { skip, xor });
    }
    let size = |count: u32| {
        let pieces: Vec<SlicePiece<'_>> = (1..=count)
            .map(|member| SlicePiece {
                member,
                start: 0,
                length: 1,
                rep_start: 0,
                rep_length: TILE,
                reverse: member % 2 == 0,
                script: &strain,
            })
            .collect();
        encode_slice(&pieces, u64::from(TILE)).len()
    };
    assert!(size(48) * 6 < 48 * size(1), "{} {}", size(48), size(1));
}

/// Varints of every width store seven bits a byte, lowest first, with the high bit set on all but
/// the last byte, behind what the buffer held, and read back.
#[test]
fn varint_bytes_fixed() {
    let mut out = vec![7u8];
    for (value, bytes) in [
        (0, &[0][..]),
        (127, &[0x7f]),
        (128, &[0x80, 0x01]),
        (300, &[0xac, 0x02]),
        (u64::from(u32::MAX), &[0xff, 0xff, 0xff, 0xff, 0x0f]),
        (u64::MAX, &[255, 255, 255, 255, 255, 255, 255, 255, 255, 1]),
    ] {
        out.truncate(1);
        put(&mut out, value);
        assert_eq!(out[1..], *bytes, "{value}");
    }
    let values: Vec<u64> = (0..64).flat_map(|bit| [(1 << bit) - 1, 1 << bit]).collect();
    let (mut stored, mut expected) = (Vec::new(), Vec::new());
    for &value in &values {
        put(&mut stored, value);
        let last = (0..10).rev().find(|at| value >> (7 * at) != 0).unwrap_or(0);
        expected.extend((0..last).map(|at| (value >> (7 * at)) as u8 | 0x80));
        expected.push((value >> (7 * last)) as u8);
    }
    assert_eq!(stored, expected);
    let mut read = Values(&stored);
    assert!(values.iter().all(|&value| read.long().unwrap() == value));
    assert!(read.0.is_empty());
}

/// Cut, extended or altered slices are refused or decode to pieces within their members, never
/// past the tile, and a member of another group is refused.
#[test]
fn damage_refused() {
    let tile = tile_codes();
    let packed = pack_codes(&tile);
    let cases = cases(&tile, 3);
    let bytes = encode_slice(&stored(&cases), u64::from(TILE));
    let decode = |bytes: &[u8]| SliceIndex::decode(bytes, u64::from(TILE), members);
    assert!(decode(&bytes).is_ok());
    assert!(SliceIndex::decode(&bytes, u64::from(TILE) / 2, members).is_err());
    assert!(SliceIndex::decode(&bytes, u64::from(TILE), |_| Ok(100)).is_err());
    assert!(SliceIndex::decode(&bytes, u64::from(TILE), |_| Err(slice_wrong())).is_err());
    for cut in 0..bytes.len() {
        assert!(decode(&bytes[..cut]).is_err(), "cut at {cut}");
    }
    assert!(decode(&[&bytes[..], &[0]].concat()).is_err());
    let mut random = rng(0x51d0);
    let mut out = Vec::new();
    for _ in 0..4_000 {
        let mut changed = bytes.clone();
        let at = random.random_range(0..changed.len());
        changed[at] ^= 1 << random.random_range(0..8);
        let Ok(slice) = decode(&changed) else {
            continue;
        };
        for (index, piece) in slice.pieces().iter().enumerate() {
            out.clear();
            slice.append(&packed, index, &(piece.start..piece.end()), &mut out);
            assert_eq!(out.len(), piece.length as usize);
        }
    }
}
