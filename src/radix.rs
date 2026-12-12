//! Parallel radix sorting of seed keys and their positions.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use rayon::prelude::*;

const PARALLEL_FROM: usize = 1 << 16;
const RADIX_FROM: usize = 512;
const WIDE_RADIX_FROM: usize = 4_096;

pub(crate) fn sort_u64(keys: &mut [u64]) {
    parallel(keys, |&key| key, |_| {});
}

pub(crate) fn sort_pairs(pairs: &mut [(u64, u32)]) {
    parallel(pairs, |pair| pair.0, sort_positions);
}

fn parallel<T: Copy + Ord + Send + Sync>(
    records: &mut [T],
    key: impl Fn(&T) -> u64 + Sync,
    ties: impl Fn(&mut [T]) + Sync,
) {
    if records.len() < PARALLEL_FROM {
        records.sort_unstable();
        return;
    }
    let first = key(&records[0]);
    let varying = records
        .par_iter()
        .map(|record| key(record) ^ first)
        .reduce(|| 0, |left, right| left | right);
    if varying == 0 {
        ties(records);
        return;
    }

    // The tier tag may be separated from the payload by many constant bits.
    let tagged = varying >> 63 != 0;
    let bits = 64 - (varying & (u64::MAX >> 1)).leading_zeros();
    let shift = bits.saturating_sub(if tagged { 7 } else { 8 });
    let digit = |record: &T| {
        let value = key(record);
        if tagged {
            (((value >> 56) & 128) | ((value >> shift) & 127)) as usize
        } else {
            ((value >> shift) & 255) as usize
        }
    };
    let mut counts = [0usize; 256];
    for record in records.iter() {
        counts[digit(record)] += 1;
    }
    let mut offset = 0;
    let mut next = counts.map(|count| {
        let start = offset;
        offset += count;
        start
    });
    let mut end = 0;
    for (bucket, count) in counts.iter().enumerate() {
        end += count;
        while next[bucket] < end {
            let at = next[bucket];
            let destination = digit(&records[at]);
            records.swap(at, next[destination]);
            next[destination] += 1;
        }
    }

    let mut buckets = Vec::with_capacity(256);
    let mut rest = records;
    for count in counts.into_iter().filter(|&count| count > 0) {
        let (bucket, tail) = rest.split_at_mut(count);
        buckets.push(bucket);
        rest = tail;
    }
    buckets.into_par_iter().for_each(|bucket| {
        let mut scratch = Vec::new();
        if bucket.len() < RADIX_FROM
            || bucket.len() >= u32::MAX as usize
            || scratch.try_reserve_exact(bucket.len()).is_err()
        {
            bucket.sort_unstable();
        } else {
            sort_keys(bucket, &mut scratch, &key);
            ties(bucket);
        }
    });
}

pub(crate) fn sort_positions(records: &mut [(u64, u32)]) {
    for run in records.chunk_by_mut(|left, right| left.0 == right.0) {
        if run.len() > 1 {
            run.sort_unstable_by_key(|record| record.1);
        }
    }
}

/// Wider digits save passes on large partitions. Keep small histograms for shorter runs.
pub(crate) fn sort_keys<T: Copy>(records: &mut [T], scratch: &mut Vec<T>, key: impl Fn(&T) -> u64) {
    if records.len() >= WIDE_RADIX_FROM {
        sort_digits::<_, 2048, 6>(records, scratch, key);
    } else {
        sort_digits::<_, 256, 8>(records, scratch, key);
    }
}

// Inlining makes each recursive Rayon split reserve the 48 KiB histogram, even before a leaf.
#[inline(never)]
fn sort_digits<T: Copy, const BUCKETS: usize, const PASSES: usize>(
    records: &mut [T],
    scratch: &mut Vec<T>,
    key: impl Fn(&T) -> u64,
) {
    let bits = BUCKETS.ilog2();
    let mask = (BUCKETS - 1) as u64;
    let first = key(&records[0]);
    let mut varying = 0u64;
    let mut histograms = [[0u32; BUCKETS]; PASSES];
    for record in records.iter() {
        let value = key(record);
        varying |= value ^ first;
        for (digit, counts) in histograms.iter_mut().enumerate() {
            counts[((value >> (digit as u32 * bits)) & mask) as usize] += 1;
        }
    }
    if varying == 0 {
        return;
    }
    if scratch.len() < records.len() {
        scratch.resize(records.len(), records[0]);
    }
    let buffer = &mut scratch[..records.len()];
    let mut in_scratch = false;
    for (digit, offsets) in histograms.iter_mut().enumerate() {
        let shift = digit as u32 * bits;
        if (varying >> shift) & mask == 0 {
            continue;
        }
        let mut sum = 0u32;
        for slot in offsets.iter_mut() {
            let count = *slot;
            *slot = sum;
            sum += count;
        }
        let (source, destination): (&[T], &mut [T]) = if in_scratch {
            (buffer, records)
        } else {
            (records, buffer)
        };
        for record in source {
            let bucket = ((key(record) >> shift) & mask) as usize;
            destination[offsets[bucket] as usize] = *record;
            offsets[bucket] += 1;
        }
        in_scratch = !in_scratch;
    }
    if in_scratch {
        records.copy_from_slice(buffer);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_support::rng;
    use rand::RngExt;

    #[test]
    fn radix_matches_order() {
        let mut draws = rng(0x5eed);
        for size in [0, 1, PARALLEL_FROM - 1, PARALLEL_FROM, 3 * PARALLEL_FROM] {
            for mask in [0, 255, (1 << 46) - 1, (1 << 63) | ((1 << 49) - 1), u64::MAX] {
                let mut pairs: Vec<_> = (0..size)
                    .map(|index| {
                        let key = if index % 7 == 0 {
                            0
                        } else {
                            draws.random::<u64>() & mask
                        };
                        (key, draws.random::<u32>())
                    })
                    .collect();
                if size > 1 {
                    pairs[1] = pairs[0];
                }
                let mut keys: Vec<_> = pairs.iter().map(|pair| pair.0).collect();
                let mut expected = pairs.clone();
                expected.sort_unstable();
                sort_pairs(&mut pairs);
                sort_u64(&mut keys);
                assert!(pairs == expected);
                assert!(keys.into_iter().eq(expected.iter().map(|pair| pair.0)));
            }
        }
    }
}
