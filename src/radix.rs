//! Parallel radix sorting of seed keys and their positions.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use rayon::prelude::*;

const PARALLEL_FROM: usize = 1 << 16;
const RADIX_FROM: usize = 512;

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

/// Stable least-significant-byte passes over the varying bytes of each key.
pub(crate) fn sort_keys<T: Copy>(records: &mut [T], scratch: &mut Vec<T>, key: impl Fn(&T) -> u64) {
    let first = key(&records[0]);
    let mut key_diff = 0u64;
    for record in &records[1..] {
        key_diff |= key(record) ^ first;
    }
    if key_diff == 0 {
        return;
    }

    let mut shifts = [0; 8];
    let mut passes = 0;
    for shift in (0..64).step_by(8) {
        if (key_diff >> shift) & 0xff != 0 {
            shifts[passes] = shift;
            passes += 1;
        }
    }
    let shifts = &shifts[..passes];
    let mut histograms = [[0u32; 256]; 8];
    for record in records.iter() {
        let value = key(record);
        for (index, &shift) in shifts.iter().enumerate() {
            histograms[index][((value >> shift) & 0xff) as usize] += 1;
        }
    }
    if scratch.len() < records.len() {
        scratch.resize(records.len(), records[0]);
    }
    let buffer = &mut scratch[..records.len()];
    let mut in_scratch = false;
    for (&shift, offsets) in shifts.iter().zip(&mut histograms) {
        prefix_sum_256(offsets);
        let (source, destination): (&[T], &mut [T]) = if in_scratch {
            (buffer, records)
        } else {
            (records, buffer)
        };
        for record in source {
            let bucket = ((key(record) >> shift) & 0xff) as usize;
            destination[offsets[bucket] as usize] = *record;
            offsets[bucket] += 1;
        }
        in_scratch = !in_scratch;
    }
    if in_scratch {
        records.copy_from_slice(buffer);
    }
}

/// Converts a 256-bucket frequency histogram into exclusive prefix sums in place.
#[inline]
fn prefix_sum_256(hist: &mut [u32; 256]) {
    let mut sum = 0u32;
    for slot in hist.iter_mut() {
        let count = *slot;
        *slot = sum;
        sum += count;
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
