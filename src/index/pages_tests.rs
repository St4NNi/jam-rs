//! Tests of the page table and the contiguous bucket layout of a seeds part.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::*;
use crate::test_support::rng;
use rand::RngExt;

/// A written part: its bytes, its table and the bytes of each bucket.
struct Laid {
    part: Vec<u8>,
    table: PartTable,
    buckets: Vec<Vec<u8>>,
}

/// Lays out buckets of these lengths, each with its own nonzero bytes.
fn lay_out(lengths: &[u64], page_bits: u32) -> Laid {
    let mut layout = PartLayout::new(page_bits);
    let mut part = Vec::new();
    let mut buckets = Vec::with_capacity(lengths.len());
    for (bucket, &length) in lengths.iter().enumerate() {
        let bytes: Vec<u8> = (0..length)
            .map(|at| (bucket as u64 * 7 + at) as u8 | 1)
            .collect();
        let emit = |chunk: &[u8]| -> Result<(), ()> {
            part.extend_from_slice(chunk);
            Ok(())
        };
        layout.push(&bytes, emit).unwrap();
        buckets.push(bytes);
    }
    let table = layout
        .finish(|chunk: &[u8]| -> Result<(), ()> {
            part.extend_from_slice(chunk);
            Ok(())
        })
        .unwrap();
    Laid {
        part,
        table,
        buckets,
    }
}

/// Lays out buckets of these lengths and checks that every bucket slices back as one borrowed
/// slice of exactly the pages it touches, that every page passes its own check, that only a
/// part's last page pads more than two bytes, and that the table survives an encode and decode.
fn check_layout(lengths: &[u64], page_bits: u32) -> Laid {
    let laid = lay_out(lengths, page_bits);
    let page_bytes = 1u64 << page_bits;
    let pages = laid.table.page_count();
    assert_eq!(pages as u64 * page_bytes, laid.part.len() as u64);
    assert_eq!(pages == 0, lengths.is_empty());
    let mut encoded = Vec::new();
    laid.table.encode(&mut encoded);
    assert_eq!(encoded.len(), PartTable::encoded_bytes(pages));
    let mut streamed = Vec::new();
    laid.table
        .write_with(|bytes| -> Result<(), ()> {
            streamed.extend_from_slice(bytes);
            Ok(())
        })
        .unwrap();
    assert_eq!(streamed, encoded);
    let part_bytes = laid.part.len() as u64;
    let decoded = PartTable::decode(&encoded, page_bits, lengths.len(), pages, part_bytes).unwrap();
    assert_eq!(decoded, laid.table);
    let other = PartTable::decode(&encoded, page_bits, lengths.len(), pages, part_bytes + 1);
    assert!(other.is_err());
    for (page, bytes) in laid.part.chunks(page_bytes as usize).enumerate() {
        assert!(
            decoded.check_page(page, bytes),
            "page {page} of {lengths:?}"
        );
        let shape = decoded.shape(page);
        let padding = page_bytes - u64::from(shape.payload + shape.starts());
        assert!(
            padding <= 2 || page + 1 == pages,
            "page {page} pads {padding}"
        );
    }
    let mut cursor = 0;
    for (bucket, bytes) in laid.buckets.iter().enumerate() {
        let slot = decoded.locate(bucket).unwrap();
        assert_eq!(decoded.locate_from(bucket, &mut cursor).unwrap(), slot);
        let range = slot.pages.start as usize..slot.pages.end as usize;
        let slice = slot.slice(&laid.part[range.clone()]).unwrap();
        assert_eq!(slice, &bytes[..], "bucket {bucket} of {lengths:?}");
        if !bytes.is_empty() {
            let start = slice.as_ptr() as usize - laid.part.as_ptr() as usize;
            let end = start + bytes.len();
            assert_eq!(
                range.start,
                start / page_bytes as usize * page_bytes as usize
            );
            assert_eq!(
                range.end,
                end.div_ceil(page_bytes as usize) * page_bytes as usize
            );
        }
    }
    assert_eq!(decoded.locate(lengths.len()), None);
    laid
}

/// Lengths around the page size `page`: empty, tiny, near and past one or more pages.
fn edge_lengths(page: u64) -> Vec<u64> {
    vec![
        0,
        1,
        2,
        3,
        page - 4,
        page - 3,
        page - 2,
        page - 1,
        page,
        page + 1,
        2 * page - 1,
        2 * page,
        3 * page + 5,
        55_939,
    ]
}

#[test]
fn buckets_fit_pages() {
    let mut draws = rng(11);
    for page_bits in 6..=16 {
        let page = 1u64 << page_bits;
        let lengths: Vec<u64> = (0..400)
            .map(|_| match draws.random_range(0..12) {
                0 | 1 => 0,
                2 => draws.random_range(page..4 * page),
                3 => page,
                4 => page - 1,
                5 => page + 1,
                6 => 55_939,
                _ => draws.random_range(1..page / 2),
            })
            .collect();
        check_layout(&lengths, page_bits);
    }
}

#[test]
fn edge_tuples_exact() {
    // Every ordered tuple of edge lengths, as many as each page size allows in reasonable time.
    for (page_bits, width) in [(6, 4), (12, 3), (14, 2), (16, 2)] {
        let page = 1u64 << page_bits;
        let edges = edge_lengths(page);
        let values: Vec<u64> = match page_bits {
            6 => edges.iter().copied().filter(|&l| l != 55_939).collect(),
            _ => edges,
        };
        let mut tuple = vec![0usize; width];
        loop {
            let lengths: Vec<u64> = tuple.iter().map(|&at| values[at]).collect();
            check_layout(&lengths, page_bits);
            let Some(place) = tuple.iter().rposition(|&at| at + 1 < values.len()) else {
                break;
            };
            tuple[place] += 1;
            tuple[place + 1..].fill(0);
        }
    }
}

#[test]
fn empty_buckets_exact() {
    for page_bits in [6, 12] {
        let page = 1u64 << page_bits;
        check_layout(&[], page_bits);
        check_layout(&[0], page_bits);
        check_layout(&vec![0; 65_540], page_bits);
        check_layout(&[page, 0, page, page, 0], page_bits);
        check_layout(&[200, 0, 10, 54, 10], page_bits);
        check_layout(&[2 * page, 0, 0], page_bits);
        check_layout(&[page - 2, 0], page_bits);
        check_layout(&[page - 4, 0, 0], page_bits);
        check_layout(&[page - 1, 0, page, page + 2, 0], page_bits);
        check_layout(&[page - 2, 0, 0, 0, 5], page_bits);
        check_layout(&[page + 1, 0, 0, page - 1, 0], page_bits);
        let mut trailing = vec![page + 7, 3];
        trailing.extend(std::iter::repeat_n(0, 3 * page as usize));
        check_layout(&trailing, page_bits);
    }
}

#[test]
fn exact_fills_packed() {
    for page_bits in 6..=16 {
        let page = 1u64 << page_bits;
        // A bucket that fills its page ends it, and the next bucket starts the next page.
        let laid = check_layout(&[page, page, 1], page_bits);
        assert_eq!(laid.table.page_count(), 3);
        // Two buckets share a page when the second start fits: P - 2 - 2 + 2 bytes of start.
        let laid = check_layout(&[page - 4, 2], page_bits);
        assert_eq!(laid.table.page_count(), 1);
        // A bucket continues where one byte and its start still fit.
        let laid = check_layout(&[page - 3, 3], page_bits);
        assert_eq!(laid.table.page_count(), 2);
        assert_eq!(laid.table.locate(1).unwrap().pages, 0..2 * page);
        // Two spare bytes cannot hold a start and a byte, so they stay padding.
        let laid = check_layout(&[page - 2, 1], page_bits);
        assert_eq!(laid.table.locate(1).unwrap().pages, page..2 * page);
    }
}

#[test]
fn large_buckets_straddle() {
    for page_bits in [12, 14, 16] {
        let page = 1u64 << page_bits;
        for lead in [0, 1, 100, page / 2, page - 3, page + 9] {
            let laid = check_layout(&[lead, 55_939, 55_939, 17, 55_939], page_bits);
            let total: u64 = [lead, 55_939, 55_939, 17, 55_939].iter().sum();
            // Only one start entry per extra bucket of a page, and at most two padding bytes.
            let slack = laid.part.len() as u64 - total;
            assert!(slack < page + 16, "slack {slack} at {page_bits}");
        }
    }
    let laid = check_layout(&[10, 130, 5], 6);
    assert_eq!(laid.table.locate(0).unwrap().pages, 0..64);
    assert_eq!(laid.table.locate(1).unwrap().pages, 0..192);
    assert_eq!(laid.table.locate(2).unwrap().pages, 128..192);
}

#[test]
fn overlap_chains_bounded() {
    for page_bits in [6, 12, 16] {
        let page = 1u64 << page_bits;
        let laid = check_layout(&vec![page + 1; 33], page_bits);
        let mut end = 0;
        for bucket in 0..33 {
            let pages = laid.table.locate(bucket).unwrap().pages;
            assert!(pages.end - pages.start <= 3 * page);
            assert!(pages.start + page >= end, "bucket {bucket}");
            end = pages.end;
        }
        assert_eq!(end, laid.part.len() as u64);
    }
}

#[test]
fn slack_shrinks() {
    /// Pages of the former layout: a trailer after the data of each page, and whole pages for
    /// a bucket larger than one page.
    fn former_pages(lengths: &[u64], page_bits: u32) -> u64 {
        let page = 1u64 << page_bits;
        let (mut pages, mut used, mut starts, mut open) = (0u64, 0u64, 0u64, false);
        for &length in lengths {
            if open && used + length + 2 * (starts + 1) <= page {
                (used, starts) = (used + length, starts + 1);
                continue;
            }
            let count = length.div_ceil(page).max(1);
            (pages, used, starts) = (pages + count, length - (count - 1) * page, 0);
            open = length <= page;
        }
        pages
    }
    let mut draws = rng(5);
    for (page_bits, mean) in [(12, 600.0), (12, 2_500.0), (14, 4_000.0), (14, 13_313.0)] {
        let lengths: Vec<u64> = (0..4_000)
            .map(|_| match draws.random_range(0..10) {
                0 => 0,
                _ => (-mean * (1.0 - draws.random::<f64>()).ln()) as u64 + 1,
            })
            .collect();
        let payload: u64 = lengths.iter().sum();
        let former = former_pages(&lengths, page_bits) << page_bits;
        let laid = check_layout(&lengths, page_bits);
        let packed = laid.part.len() as u64;
        eprintln!(
            "page 2^{page_bits}, mean {mean}: payload {payload}, slack {} -> {} bytes",
            former - payload,
            packed - payload
        );
        assert!(packed <= former);
    }
}

/// Rows of a valid part of four buckets at 64-byte pages: `[10, 130, 0, 5]`.
fn sample_rows() -> (Vec<u8>, Laid) {
    let laid = lay_out(&[10, 130, 0, 5], 6);
    let mut encoded = Vec::new();
    laid.table.encode(&mut encoded);
    (encoded, laid)
}

fn set_row(encoded: &mut [u8], page: usize, row: (u32, u16, u16)) {
    let at = page * PAGE_ROW_BYTES;
    encoded[at..at + 4].copy_from_slice(&row.0.to_le_bytes());
    encoded[at + 4..at + 6].copy_from_slice(&row.1.to_le_bytes());
    encoded[at + 6..at + 8].copy_from_slice(&row.2.to_le_bytes());
}

#[test]
fn damaged_table_refused() {
    let (encoded, laid) = sample_rows();
    let pages = laid.table.page_count();
    let bytes = laid.part.len() as u64;
    let decode = |rows: &[u8]| PartTable::decode(rows, 6, 4, pages, bytes);
    decode(&encoded).unwrap();
    assert!(decode(&encoded[..encoded.len() - 1]).is_err());
    assert!(PartTable::decode(&encoded, 6, 0, pages, bytes).is_err());
    assert!(PartTable::decode(&[], 6, 4, 0, 0).is_err());
    let cases: [(usize, (u32, u16, u16)); 10] = [
        // The first page must start the first bucket and take no prefix.
        (0, (1, 0, 63)),
        (0, (0, 3, 63)),
        // Start counts never fall, and never pass the bucket count.
        (1, (0, 0, 63)),
        (2, (5, 0, 63)),
        // A page without starts stores no prefix, and only a full page continues.
        (1, (2, 7, 63)),
        (1, (2, 0, 9)),
        // The no-payload pair needs starts; other prefixes stay inside their payload.
        (1, (2, NO_PAYLOAD, 0)),
        (2, (2, 40, 20)),
        // A prefix of a whole page holds no start, and starts and payload fit their page.
        (2, (2, 64, 63)),
        (0, (0, 0, 62)),
    ];
    for (page, row) in cases {
        let mut bad = encoded.clone();
        set_row(&mut bad, page, row);
        assert!(decode(&bad).is_err(), "page {page} row {row:?}");
    }
}

#[test]
fn damaged_continuation_refused() {
    // Three pages at 64 bytes: a full first bucket, a page of starts, then a continuation.
    let decode = |first: (u32, u16, u16), second: (u32, u16, u16), buckets: usize| {
        let mut encoded = vec![0u8; 3 * PAGE_ROW_BYTES];
        set_row(&mut encoded, 0, first);
        set_row(&mut encoded, 1, second);
        set_row(&mut encoded, 2, (buckets as u32, 0, 5));
        PartTable::decode(&encoded, 6, buckets, 3, 192)
    };
    // 27 starts after a prefix of 10 bytes fill the page with two payload bytes.
    assert!(decode((0, 0, 63), (1, 10, 11), 28).is_ok());
    // Empty last starts that fill a page with their starts may not continue.
    assert!(decode((0, 0, 63), (1, 10, 9), 29).is_err());
    assert!(decode((0, 0, 63), (1, NO_PAYLOAD, 0), 34).is_err());
    // A continuation after a page that ends with padding is an orphan.
    assert!(decode((0, 0, 61), (1, 10, 11), 28).is_err());
}

#[test]
fn damaged_starts_refused() {
    // Three buckets in one page after a prefix of 20 bytes: starts at 20 + 4 + {0, 8, 16}.
    let mut encoded = Vec::new();
    let laid = lay_out(&[84, 8, 8, 4], 6);
    laid.table.encode(&mut encoded);
    let table = &laid.table;
    let page = &laid.part[64..128];
    assert!(table.check_page(1, page));
    let slot = table.locate(2).unwrap();
    assert_eq!(slot.slice(page).unwrap(), &laid.buckets[2][..]);
    let mut bad = page.to_vec();
    let entry = |bad: &mut Vec<u8>, slot: usize, value: u16| {
        let at = 20 + 2 * (slot - 1);
        bad[at..at + 2].copy_from_slice(&value.to_le_bytes());
    };
    // Starts that fall, or pass the payload of the page, fail the page check.
    entry(&mut bad, 1, 17);
    assert!(!table.check_page(1, &bad));
    entry(&mut bad, 1, 8);
    entry(&mut bad, 2, 7);
    assert!(!table.check_page(1, &bad));
    entry(&mut bad, 2, 21);
    assert!(!table.check_page(1, &bad));
    entry(&mut bad, 2, 20);
    assert!(table.check_page(1, &bad));
    assert!(!table.check_page(9, &bad));
    // An empty last start may not take a continuation into the next page.
    let continued = lay_out(&[10, 10, 60], 6);
    let shape = continued.table.shape(0);
    assert_eq!((shape.count, shape.payload + shape.starts()), (3, 64));
    assert!(continued.table.continues(0));
    let mut last = continued.part[..64].to_vec();
    assert!(continued.table.check_page(0, &last));
    last[2..4].copy_from_slice(&59u16.to_le_bytes());
    assert!(continued.table.check_page(0, &last));
    last[2..4].copy_from_slice(&60u16.to_le_bytes());
    assert!(!continued.table.check_page(0, &last));
}
