//! Tests of the page table and the in-page start tables of a seeds part.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::*;
use crate::test_support::rng;
use rand::RngExt;

/// Lays out buckets of these lengths with distinct bytes and checks that every bucket slices
/// back from the written part, and that the table survives an encode and decode.
fn check_layout(lengths: &[u64], page_bits: u32) {
    let mut layout = PartLayout::new(page_bits);
    let mut part = Vec::new();
    let mut emit = |bytes: &[u8]| -> Result<(), ()> {
        part.extend_from_slice(bytes);
        Ok(())
    };
    let mut expected = Vec::new();
    for (bucket, &length) in lengths.iter().enumerate() {
        layout.place(length, &mut emit).unwrap();
        let bytes: Vec<u8> = (0..length)
            .map(|at| (bucket as u64 + at) as u8 | 1)
            .collect();
        emit(&bytes).unwrap();
        expected.push(bytes);
    }
    let table = layout.finish(&mut emit).unwrap();
    let page_bytes = 1u64 << page_bits;
    assert!((part.len() as u64).is_multiple_of(page_bytes));
    let mut encoded = Vec::new();
    table.encode(&mut encoded);
    let pages = table.page_count();
    assert_eq!(encoded.len(), PartTable::encoded_bytes(pages));
    assert_eq!(pages as u64 * page_bytes, part.len() as u64);
    let part_bytes = part.len() as u64;
    let decoded = PartTable::decode(&encoded, page_bits, lengths.len(), pages, part_bytes).unwrap();
    assert_eq!(decoded, table);
    let mut cursor = 0;
    for (bucket, bytes) in expected.iter().enumerate() {
        let slot = decoded.locate(bucket).unwrap();
        assert_eq!(decoded.locate_from(bucket, &mut cursor).unwrap(), slot);
        let fits = bytes.len() as u64 <= page_bytes;
        if fits && !slot.pages.is_empty() {
            assert_eq!(
                slot.pages.end - slot.pages.start,
                page_bytes,
                "bucket {bucket}"
            );
        }
        let range = slot.pages.start as usize..slot.pages.end as usize;
        assert_eq!(
            slot.slice(&part[range]).unwrap(),
            &bytes[..],
            "bucket {bucket}"
        );
    }
    assert_eq!(decoded.locate(lengths.len()), None);
    let other = PartTable::decode(&encoded, page_bits, lengths.len(), pages, part_bytes + 1);
    assert!(other.is_err());
}

#[test]
fn buckets_fit_pages() {
    let mut draws = rng(11);
    for page_bits in [6, 8, 16] {
        let page = 1u64 << page_bits;
        let lengths: Vec<u64> = (0..2_000)
            .map(|_| match draws.random_range(0..10) {
                0 => 0,
                1 => draws.random_range(page..4 * page),
                2 => page,
                3 => page - 1,
                _ => draws.random_range(1..page / 2),
            })
            .collect();
        check_layout(&lengths, page_bits);
    }
}

#[test]
fn empty_buckets_exact() {
    check_layout(&[], 6);
    check_layout(&[0], 6);
    check_layout(&[0; 100], 6);
    check_layout(&[64, 0, 64, 64, 0], 6);
    check_layout(&[200, 0, 10, 54, 10], 6);
    check_layout(&[128, 0, 0], 6);
    check_layout(&[62, 0], 6);
    check_layout(&[60, 0, 0], 6);
}

#[test]
fn large_buckets_paged() {
    let mut layout = PartLayout::new(6);
    let mut part = Vec::new();
    let mut emit = |bytes: &[u8]| -> Result<(), ()> {
        part.extend_from_slice(bytes);
        Ok(())
    };
    for length in [10u64, 130, 5] {
        layout.place(length, &mut emit).unwrap();
        emit(&vec![7; length as usize]).unwrap();
    }
    let table = layout.finish(&mut emit).unwrap();
    assert_eq!(table.locate(0).unwrap().pages, 0..64);
    assert_eq!(table.locate(1).unwrap().pages, 64..256);
    assert_eq!(table.locate(2).unwrap().pages, 256..320);
}

#[test]
fn damaged_table_refused() {
    let mut layout = PartLayout::new(6);
    let mut written = 0u64;
    let mut emit = |bytes: &[u8]| -> Result<(), ()> {
        written += bytes.len() as u64;
        Ok(())
    };
    for length in [10, 60, 100, 5] {
        layout.place(length, &mut emit).unwrap();
        emit(&vec![0; length as usize]).unwrap();
    }
    let table = layout.finish(&mut emit).unwrap();
    let mut encoded = Vec::new();
    table.encode(&mut encoded);
    let pages = table.page_count();
    assert!(PartTable::decode(&encoded[..encoded.len() - 1], 6, 4, pages, written).is_err());
    let mut bad = encoded.clone();
    bad[0] = 1;
    assert!(PartTable::decode(&bad, 6, 4, pages, written).is_err());
    let mut full = encoded.clone();
    full[4] = 65;
    assert!(PartTable::decode(&full, 6, 4, pages, written).is_err());
}

#[test]
fn damaged_starts_refused() {
    let slot = BucketSlot {
        pages: 0..64,
        index: 1,
        count: 3,
        data_end: 20,
    };
    let mut page = vec![0u8; 64];
    page[20..22].copy_from_slice(&30u16.to_le_bytes());
    page[22..24].copy_from_slice(&10u16.to_le_bytes());
    assert_eq!(slot.slice(&page), None);
    page[22..24].copy_from_slice(&20u16.to_le_bytes());
    assert_eq!(slot.slice(&page), None);
    page[20..22].copy_from_slice(&12u16.to_le_bytes());
    assert_eq!(slot.slice(&page).unwrap().len(), 8);
    assert!(slot.check_trailer(&page));
    // Non-monotonic starts (10, 5, 15) must fail full trailer validation.
    let four = BucketSlot {
        pages: 0..64,
        index: 2,
        count: 4,
        data_end: 20,
    };
    let mut bad = vec![0u8; 64];
    bad[20..22].copy_from_slice(&10u16.to_le_bytes());
    bad[22..24].copy_from_slice(&5u16.to_le_bytes());
    bad[24..26].copy_from_slice(&15u16.to_le_bytes());
    assert!(!four.check_trailer(&bad));
}
