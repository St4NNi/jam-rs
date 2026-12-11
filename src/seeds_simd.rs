//! Runtime-dispatched AVX2 and portable 8-byte SWAR helpers for DNA base scanning and 2-bit
//! encoding in `seeds`.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

/// Proof token witnessing whether the running CPU supports AVX2.
/// Constructible only via `has_avx2()`, so callers cannot pass an unchecked flag to SIMD paths.
#[derive(Clone, Copy, Debug)]
pub(super) struct Avx2Flag(bool);

/// Detects whether this CPU supports AVX2 at runtime and returns a witness token.
#[inline(always)]
pub(super) fn has_avx2() -> Avx2Flag {
    #[cfg(target_arch = "x86_64")]
    {
        Avx2Flag(std::arch::is_x86_feature_detected!("avx2"))
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        Avx2Flag(false)
    }
}

/// Whether `byte` is an ASCII DNA base (`ACGTacgt`).
#[inline(always)]
pub(super) fn is_acgt(byte: u8) -> bool {
    let upper = byte & !0x20;
    upper == b'A' || upper == b'C' || upper == b'G' || upper == b'T'
}

/// Branchless 2-bit code (A 0, C 1, G 2, T 3) for a byte already known to be in `ACGTacgt`.
#[inline(always)]
pub(super) fn clean_base_code(byte: u8) -> u64 {
    let shifted = (byte >> 1) & 3;
    u64::from(shifted ^ (shifted >> 1))
}

/// Returns the index of the first byte in `bytes` that is not `ACGTacgt`, or `bytes.len()`.
#[cfg(test)]
#[inline]
pub(super) fn find_non_acgt(bytes: &[u8]) -> usize {
    find_non_acgt_with(bytes, has_avx2())
}

/// As `find_non_acgt`, using a hoisted runtime AVX2 witness token.
#[inline]
pub(super) fn find_non_acgt_with(bytes: &[u8], use_avx2: Avx2Flag) -> usize {
    #[cfg(target_arch = "x86_64")]
    if use_avx2.0 && bytes.len() >= 32 {
        // SAFETY: `Avx2Flag` is only constructed by `has_avx2()`, which checks
        // `is_x86_feature_detected!("avx2")`.
        return unsafe { find_non_acgt_avx2(bytes) };
    }
    #[cfg(not(target_arch = "x86_64"))]
    let _ = use_avx2.0;
    find_non_acgt_swar(bytes)
}

/// Portable 8-byte SWAR scan for the first byte in `bytes` that is not `ACGTacgt`.
#[inline]
pub(super) fn find_non_acgt_swar(bytes: &[u8]) -> usize {
    let mut offset = 0;
    let (chunks, tail) = bytes.as_chunks::<8>();
    for chunk in chunks {
        let word = u64::from_le_bytes(*chunk);
        let upper = word & 0xDFDF_DFDF_DFDF_DFDF;
        let valid = eq_byte_swar(upper, b'A')
            | eq_byte_swar(upper, b'C')
            | eq_byte_swar(upper, b'G')
            | eq_byte_swar(upper, b'T');
        let invalid = valid ^ 0x8080_8080_8080_8080;
        if invalid != 0 {
            return offset + ((invalid.trailing_zeros() as usize) >> 3);
        }
        offset += 8;
    }
    for (index, &byte) in tail.iter().enumerate() {
        if !is_acgt(byte) {
            return offset + index;
        }
    }
    bytes.len()
}

/// Carry-free SWAR lane equality: sets bit 7 of lane `i` iff byte `i` of `word` equals `target`.
#[inline(always)]
fn eq_byte_swar(word: u64, target: u8) -> u64 {
    let diff = word ^ (0x0101_0101_0101_0101u64 * u64::from(target));
    !((diff & 0x7F7F_7F7F_7F7F_7F7F).wrapping_add(0x7F7F_7F7F_7F7F_7F7F) | diff)
        & 0x8080_8080_8080_8080
}

/// AVX2 scan for the first non-ACGT byte using `vpshufb` low-nibble classification at 64 bytes per
/// loop iteration.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn find_non_acgt_avx2(bytes: &[u8]) -> usize {
    use std::arch::x86_64::*;

    let mask_df = _mm256_set1_epi8(!0x20u8 as i8);
    // Uppercased valid bases have distinct low nibbles: 'A' (0x41 -> 1), 'C' (0x43 -> 3),
    // 'T' (0x54 -> 4), 'G' (0x47 -> 7). All other nibbles map to 0xFF, which can never equal
    // `byte & 0xDF` (bit 5 is cleared). Bytes with bit 7 set cause `vpshufb` to output 0x00,
    // which can never equal a byte with bit 7 set.
    let lut = _mm256_setr_epi8(
        -1, b'A' as i8, -1, b'C' as i8, b'T' as i8, -1, -1, b'G' as i8, -1, -1, -1, -1, -1, -1, -1,
        -1, -1, b'A' as i8, -1, b'C' as i8, b'T' as i8, -1, -1, b'G' as i8, -1, -1, -1, -1, -1, -1,
        -1, -1,
    );
    let mut offset = 0;
    let len = bytes.len();
    let ptr = bytes.as_ptr();
    while offset + 64 <= len {
        // SAFETY: `offset + 64 <= len`.
        let (v0, v1) = unsafe {
            (
                _mm256_loadu_si256(ptr.add(offset).cast()),
                _mm256_loadu_si256(ptr.add(offset + 32).cast()),
            )
        };
        let u0 = _mm256_and_si256(v0, mask_df);
        let u1 = _mm256_and_si256(v1, mask_df);
        let eq0 = _mm256_cmpeq_epi8(u0, _mm256_shuffle_epi8(lut, u0));
        let eq1 = _mm256_cmpeq_epi8(u1, _mm256_shuffle_epi8(lut, u1));
        let both = _mm256_and_si256(eq0, eq1);
        if _mm256_movemask_epi8(both) as u32 != u32::MAX {
            let m0 = _mm256_movemask_epi8(eq0) as u32;
            if m0 != u32::MAX {
                return offset + (!m0).trailing_zeros() as usize;
            }
            let m1 = _mm256_movemask_epi8(eq1) as u32;
            return offset + 32 + (!m1).trailing_zeros() as usize;
        }
        offset += 64;
    }
    while offset + 32 <= len {
        // SAFETY: `offset + 32 <= len`.
        let v = unsafe { _mm256_loadu_si256(ptr.add(offset).cast()) };
        let u = _mm256_and_si256(v, mask_df);
        let eq = _mm256_cmpeq_epi8(u, _mm256_shuffle_epi8(lut, u));
        let m = _mm256_movemask_epi8(eq) as u32;
        if m != u32::MAX {
            return offset + (!m).trailing_zeros() as usize;
        }
        offset += 32;
    }
    offset + find_non_acgt_swar(&bytes[offset..])
}

/// Converts a slice `src` of clean ASCII bases (`ACGTacgt`) into 2-bit codes (A 0, C 1, G 2, T 3)
/// stored in `dst`, using a hoisted runtime AVX2 witness token.
#[inline]
pub(super) fn ascii_to_2bit_with(src: &[u8], dst: &mut [u8], use_avx2: Avx2Flag) {
    assert_eq!(src.len(), dst.len());
    #[cfg(target_arch = "x86_64")]
    if use_avx2.0 && src.len() >= 32 {
        // SAFETY: `Avx2Flag` is only constructed by `has_avx2()`, and `src.len() == dst.len()`
        // is enforced above.
        unsafe { ascii_to_2bit_avx2(src, dst) };
        return;
    }
    #[cfg(not(target_arch = "x86_64"))]
    let _ = use_avx2.0;
    ascii_to_2bit_swar(src, dst);
}

/// Portable 8-byte SWAR conversion of clean `ACGTacgt` bytes to 2-bit codes.
#[inline]
pub(super) fn ascii_to_2bit_swar(src: &[u8], dst: &mut [u8]) {
    assert_eq!(src.len(), dst.len());
    let (src_chunks, src_tail) = src.as_chunks::<8>();
    let (dst_chunks, dst_tail) = dst.as_chunks_mut::<8>();
    for (s, d) in src_chunks.iter().zip(dst_chunks.iter_mut()) {
        let word = u64::from_le_bytes(*s);
        let shifted = (word >> 1) & 0x0303_0303_0303_0303;
        let codes = shifted ^ ((shifted >> 1) & 0x0101_0101_0101_0101);
        *d = codes.to_le_bytes();
    }
    for (&byte, out) in src_tail.iter().zip(dst_tail.iter_mut()) {
        *out = clean_base_code(byte) as u8;
    }
}

/// AVX2 conversion of clean `ACGTacgt` bytes to 2-bit codes via a single `vpshufb` per 32 bytes.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn ascii_to_2bit_avx2(src: &[u8], dst: &mut [u8]) {
    use std::arch::x86_64::*;

    assert_eq!(src.len(), dst.len());
    // Low nibble of ACGTacgt: A/a -> 1 (code 0), C/c -> 3 (code 1), T/t -> 4 (code 3),
    // G/g -> 7 (code 2). Bit 7 is 0 for all ASCII bases, so `vpshufb` uses the low nibble.
    let lut = _mm256_setr_epi8(
        0, 0, 0, 1, 3, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 3, 0, 0, 2, 0, 0, 0, 0, 0, 0,
        0, 0,
    );
    let len = src.len();
    let src_ptr = src.as_ptr();
    let dst_ptr = dst.as_mut_ptr();
    let mut i = 0;
    while i + 32 <= len {
        // SAFETY: `i + 32 <= len == src.len() == dst.len()`.
        let v = unsafe { _mm256_loadu_si256(src_ptr.add(i).cast()) };
        let codes = _mm256_shuffle_epi8(lut, v);
        unsafe { _mm256_storeu_si256(dst_ptr.add(i).cast(), codes) };
        i += 32;
    }
    if i < len {
        ascii_to_2bit_swar(&src[i..], &mut dst[i..]);
    }
}

/// Counts ASCII DNA bases (`ACGTacgt`) in `bytes`, using a hoisted runtime AVX2 witness token.
#[inline]
pub(super) fn count_acgt_with(bytes: &[u8], use_avx2: Avx2Flag) -> usize {
    #[cfg(target_arch = "x86_64")]
    if use_avx2.0 && bytes.len() >= 32 {
        // SAFETY: `Avx2Flag` is only constructed by `has_avx2()`, which checks
        // `is_x86_feature_detected!("avx2")`.
        return unsafe { count_acgt_avx2(bytes) };
    }
    #[cfg(not(target_arch = "x86_64"))]
    let _ = use_avx2.0;
    count_acgt_swar(bytes)
}

/// Portable 8-byte SWAR count of ASCII DNA bases (`ACGTacgt`) in `bytes`.
#[inline]
pub(super) fn count_acgt_swar(bytes: &[u8]) -> usize {
    let mut total = 0usize;
    let (chunks, tail) = bytes.as_chunks::<8>();
    for chunk in chunks {
        let word = u64::from_le_bytes(*chunk);
        let upper = word & 0xDFDF_DFDF_DFDF_DFDF;
        let valid = eq_byte_swar(upper, b'A')
            | eq_byte_swar(upper, b'C')
            | eq_byte_swar(upper, b'G')
            | eq_byte_swar(upper, b'T');
        // Each byte of `valid` is either 0x80 or 0x00, so `valid >> 7` has 0x01 or 0x00 per lane
        // and multiplying by 0x0101... places their sum (0..=8) in the top byte.
        total += (((valid >> 7).wrapping_mul(0x0101_0101_0101_0101)) >> 56) as usize;
    }
    for &byte in tail {
        total += usize::from(is_acgt(byte));
    }
    total
}

/// AVX2 count of ASCII DNA bases (`ACGTacgt`) using `vpshufb` classification and batched `vpsadbw`
/// accumulation at 64 bytes per iteration without relying on `popcnt`.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn count_acgt_avx2(bytes: &[u8]) -> usize {
    use std::arch::x86_64::*;

    let mask_df = _mm256_set1_epi8(!0x20u8 as i8);
    let lut = _mm256_setr_epi8(
        -1, b'A' as i8, -1, b'C' as i8, b'T' as i8, -1, -1, b'G' as i8, -1, -1, -1, -1, -1, -1, -1,
        -1, -1, b'A' as i8, -1, b'C' as i8, b'T' as i8, -1, -1, b'G' as i8, -1, -1, -1, -1, -1, -1,
        -1, -1,
    );
    let zero = _mm256_setzero_si256();
    let mut vsum = zero;
    let mut offset = 0usize;
    let len = bytes.len();
    let ptr = bytes.as_ptr();

    // Process 64 bytes per inner step, flushing every 120 steps (at most 240 <= 255 per byte lane).
    const INNER_LIMIT: usize = 120;
    while offset + 64 <= len {
        let mut acc = zero;
        let steps = ((len - offset) / 64).min(INNER_LIMIT);
        for _ in 0..steps {
            // SAFETY: `offset + 64 <= len`.
            let (v0, v1) = unsafe {
                (
                    _mm256_loadu_si256(ptr.add(offset).cast()),
                    _mm256_loadu_si256(ptr.add(offset + 32).cast()),
                )
            };
            let u0 = _mm256_and_si256(v0, mask_df);
            let u1 = _mm256_and_si256(v1, mask_df);
            let eq0 = _mm256_cmpeq_epi8(u0, _mm256_shuffle_epi8(lut, u0));
            let eq1 = _mm256_cmpeq_epi8(u1, _mm256_shuffle_epi8(lut, u1));
            acc = _mm256_sub_epi8(acc, eq0);
            acc = _mm256_sub_epi8(acc, eq1);
            offset += 64;
        }
        vsum = _mm256_add_epi64(vsum, _mm256_sad_epu8(acc, zero));
    }
    if offset + 32 <= len {
        // SAFETY: `offset + 32 <= len`.
        let v = unsafe { _mm256_loadu_si256(ptr.add(offset).cast()) };
        let u = _mm256_and_si256(v, mask_df);
        let eq = _mm256_cmpeq_epi8(u, _mm256_shuffle_epi8(lut, u));
        let ones = _mm256_sub_epi8(zero, eq);
        vsum = _mm256_add_epi64(vsum, _mm256_sad_epu8(ones, zero));
        offset += 32;
    }

    let mut lanes = [0u64; 4];
    // SAFETY: `lanes` is 32 bytes writable.
    unsafe { _mm256_storeu_si256(lanes.as_mut_ptr().cast(), vsum) };
    let total = (lanes[0] + lanes[1] + lanes[2] + lanes[3]) as usize;
    total + count_acgt_swar(&bytes[offset..])
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::seeds::{Kmer, KmerCode, SeedScheme, Seeder, base_code, kmers};
    use crate::test_support::{random_bases, rng};
    use rand::RngExt;

    fn scalar_find_non_acgt(bytes: &[u8]) -> usize {
        bytes
            .iter()
            .position(|&b| base_code(b).is_none())
            .unwrap_or(bytes.len())
    }

    #[test]
    fn find_non_acgt_swar_and_avx2_exhaustive_bytes_and_lanes() {
        // Test every byte value 0..=255 at every lane position 0..=71 across lengths up to 135.
        let mut buf = vec![b'A'; 135];
        for (i, b) in buf.iter_mut().enumerate() {
            *b = b"ACGTacgt"[i & 7];
        }
        assert_eq!(find_non_acgt_swar(&buf), buf.len());
        assert_eq!(find_non_acgt(&buf), buf.len());

        for len in 0..=135 {
            let slice = &buf[..len];
            assert_eq!(find_non_acgt_swar(slice), len);
            assert_eq!(find_non_acgt(slice), len);
        }

        // Every byte value 0..=255 placed at every position in a 72-byte buffer (covers
        // 64-byte unrolled AVX2, 32-byte AVX2, 8-byte SWAR, and scalar tail).
        for pos in 0..72 {
            let orig = buf[pos];
            for byte in 0..=u8::MAX {
                buf[pos] = byte;
                let expected = scalar_find_non_acgt(&buf[..72]);
                assert_eq!(
                    find_non_acgt_swar(&buf[..72]),
                    expected,
                    "swar pos={pos} byte={byte:#04x}"
                );
                assert_eq!(
                    find_non_acgt(&buf[..72]),
                    expected,
                    "dispatch pos={pos} byte={byte:#04x}"
                );
            }
            buf[pos] = orig;
        }

        // Adjacent tricky bytes (0x00 followed by 0x01, 0x41 followed by 0x42, etc.) to catch any
        // cross-lane SWAR carry/borrow bugs.
        for a in [0x00u8, 0x01, 0x20, 0x40, 0x41, 0x42, 0x61, 0x7f, 0x80, 0xff] {
            for b in [0x00u8, 0x01, 0x20, 0x40, 0x41, 0x42, 0x61, 0x7f, 0x80, 0xff] {
                let mut pair_buf = *b"ACGTacgtACGTacgt";
                for at in 0..15 {
                    pair_buf[at] = a;
                    pair_buf[at + 1] = b;
                    let expected = scalar_find_non_acgt(&pair_buf);
                    assert_eq!(find_non_acgt_swar(&pair_buf), expected);
                    assert_eq!(find_non_acgt(&pair_buf), expected);
                    pair_buf[at] = b'A';
                    pair_buf[at + 1] = b'C';
                }
            }
        }
    }

    #[test]
    fn ascii_to_2bit_swar_and_avx2_match_scalar() {
        let mut r = rng(0x51a0);
        for len in 0..=270 {
            let seq: Vec<u8> = (0..len)
                .map(|_| b"ACGTacgt"[r.random_range(0..8)])
                .collect();
            let expected: Vec<u8> = seq.iter().map(|&b| base_code(b).unwrap()).collect();

            let mut out_swar = vec![0xFFu8; len];
            ascii_to_2bit_swar(&seq, &mut out_swar);
            assert_eq!(out_swar, expected, "swar len={len}");

            let mut out_dispatch = vec![0xFFu8; len];
            ascii_to_2bit_with(&seq, &mut out_dispatch, has_avx2());
            assert_eq!(out_dispatch, expected, "avx2/dispatch len={len}");
        }
    }

    fn scalar_kmers_ref(sequence: &[u8], k: u8) -> Vec<KmerCode> {
        let k_u32 = u32::from(k);
        let mask = if k_u32 == 32 {
            u64::MAX
        } else {
            (1u64 << (2 * k_u32)) - 1
        };
        let (mut forward, mut reverse, mut bases) = (0u64, 0u64, 0u32);
        let mut out = Vec::new();
        for (index, &byte) in sequence.iter().enumerate() {
            let Some(code) = base_code(byte) else {
                bases = 0;
                continue;
            };
            let code = u64::from(code);
            forward = ((forward << 2) | code) & mask;
            reverse = (reverse >> 2) | ((3 - code) << (2 * (k_u32 - 1)));
            bases = (bases + 1).min(k_u32);
            if bases == k_u32 {
                out.push(KmerCode {
                    position: index + 1 - k_u32 as usize,
                    forward,
                    reverse,
                });
            }
        }
        out
    }

    fn scalar_query_kmers_ref(seeder: &Seeder, query: &[u8]) -> Vec<Kmer> {
        let k = seeder.scheme().k;
        let min_entropy = seeder.scheme().min_entropy;
        let k_usize = usize::from(k);
        scalar_kmers_ref(query, k)
            .into_iter()
            .map(|code| {
                let canonical = code.canonical();
                let mut hash = jamhash::jamhash_u64(canonical);
                let mut counts = [0usize; 4];
                for shift in 0..k_usize {
                    counts[((canonical >> (2 * shift)) & 3) as usize] += 1;
                }
                let entropy: f64 = counts
                    .iter()
                    .filter(|&&c| c > 0)
                    .map(|&c| {
                        let p = c as f64 / k_usize as f64;
                        -p * p.log2()
                    })
                    .sum();
                if entropy < min_entropy {
                    hash ^= 0x6c6f_7720_636f_6d70;
                }
                Kmer {
                    hash: seeder.tier_hash(hash),
                    position: code.position as u64,
                    reverse: code.reverse < code.forward,
                }
            })
            .collect()
    }

    #[test]
    fn vectorized_kmers_and_query_kmers_match_scalar_bit_for_bit() {
        let mut r = rng(0x5eed_1234);
        let mut mixed = Vec::new();
        mixed.extend(random_bases(&mut r, 300));
        mixed.extend(random_bases(&mut r, 100).to_ascii_lowercase());
        mixed.extend(b"NNNN");
        mixed.extend(vec![b'A'; 120]);
        mixed.extend(b"atAT".repeat(40));
        mixed.push(b'R');
        mixed.extend(random_bases(&mut r, 25));
        mixed.push(b'\n');
        mixed.extend(random_bases(&mut r, 600));
        mixed.push(0xFF);
        mixed.extend(random_bases(&mut r, 40));

        let edge_seqs: Vec<Vec<u8>> = vec![
            vec![],
            b"A".to_vec(),
            b"N".to_vec(),
            b"ACGTacgt".to_vec(),
            vec![b'C'; 32],
            b"ACGT".repeat(8),
            mixed,
        ];

        for k in [1u8, 2, 3, 7, 15, 16, 21, 25, 31, 32] {
            for seq in &edge_seqs {
                let mut got_codes = Vec::new();
                kmers(seq, k, |code| got_codes.push(code));
                let exp_codes = scalar_kmers_ref(seq, k);
                assert_eq!(got_codes, exp_codes, "kmers k={k} len={}", seq.len());

                for min_entropy in [0.0, 1.0, 1.5, 2.0] {
                    let seeder = Seeder::new(SeedScheme {
                        k,
                        w: 50,
                        min_entropy,
                        ..SeedScheme::default()
                    })
                    .unwrap();
                    let mut got_qk = Vec::new();
                    seeder.query_kmers(seq, |kmer| got_qk.push(kmer));
                    let exp_qk = scalar_query_kmers_ref(&seeder, seq);
                    assert_eq!(
                        got_qk,
                        exp_qk,
                        "query_kmers k={k} min_entropy={min_entropy} len={}",
                        seq.len()
                    );
                    let mut got_hashes = Vec::new();
                    seeder.query_kmer_hashes(seq, |chunk| {
                        assert!(!chunk.is_empty() && chunk.len() <= 64);
                        got_hashes.extend_from_slice(chunk);
                    });
                    let exp_hashes: Vec<u64> = exp_qk.iter().map(|km| km.hash).collect();
                    assert_eq!(
                        got_hashes,
                        exp_hashes,
                        "query_kmer_hashes k={k} min_entropy={min_entropy} len={}",
                        seq.len()
                    );
                }
            }
        }
    }

    #[test]
    fn count_acgt_swar_and_avx2_match_scalar_exhaustively() {
        let scalar = |bytes: &[u8]| -> usize {
            bytes
                .iter()
                .filter(|b| matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T'))
                .count()
        };

        // Every single byte value 0..=255 individually and together.
        let all_bytes: Vec<u8> = (0..=u8::MAX).collect();
        for b in 0..=u8::MAX {
            let expected = scalar(&[b]);
            assert_eq!(count_acgt_swar(&[b]), expected, "swar byte={b:#04x}");
            assert_eq!(
                count_acgt_with(&[b], has_avx2()),
                expected,
                "dispatch byte={b:#04x}"
            );
        }
        assert_eq!(count_acgt_swar(&all_bytes), 8);
        assert_eq!(count_acgt_with(&all_bytes, has_avx2()), 8);
        assert_eq!(crate::seeds::count_acgt(&all_bytes), 8);

        // Every length 0..=260 with mixed ACGT, lowercase, IUPAC, N, and high-bit bytes.
        let mut r = rng(0xac67_0001);
        for len in 0..=260 {
            let seq: Vec<u8> = (0..len)
                .map(|i| match i % 5 {
                    0 => b"ACGTacgt"[r.random_range(0..8)],
                    1 => b"NRYSWKMBDHV-.\n "[r.random_range(0..15)],
                    _ => r.random::<u8>(),
                })
                .collect();
            let expected = scalar(&seq);
            assert_eq!(count_acgt_swar(&seq), expected, "swar len={len}");
            assert_eq!(
                count_acgt_with(&seq, has_avx2()),
                expected,
                "avx2/dispatch len={len}"
            );
        }

        // Large sequences crossing multiple 120 * 64 = 7_680-byte accumulator flushes (all valid,
        // all invalid, and random mixtures) to verify zero u8-lane overflow.
        for len in [7_679usize, 7_680, 7_681, 7_712, 15_360, 20_003] {
            let all_a = vec![b'A'; len];
            assert_eq!(count_acgt_swar(&all_a), len);
            assert_eq!(count_acgt_with(&all_a, has_avx2()), len);

            let all_n = vec![b'N'; len];
            assert_eq!(count_acgt_swar(&all_n), 0);
            assert_eq!(count_acgt_with(&all_n, has_avx2()), 0);

            let mixed: Vec<u8> = (0..len)
                .map(|_| {
                    if r.random_range(0..4) == 0 {
                        r.random::<u8>()
                    } else {
                        b"ACGTacgt"[r.random_range(0..8)]
                    }
                })
                .collect();
            let expected = scalar(&mixed);
            assert_eq!(count_acgt_swar(&mixed), expected, "swar large len={len}");
            assert_eq!(
                count_acgt_with(&mixed, has_avx2()),
                expected,
                "avx2 large len={len}"
            );
        }
    }

    #[test]
    fn all_seeder_neighbour_methods_match_scalar_kmers() {
        let mut r = rng(0x5eed_5678);
        let mut query = random_bases(&mut r, 80);
        query[30] = b'N';
        query[50..60].make_ascii_lowercase();
        let k = 15usize;
        let seeder = Seeder::new(SeedScheme {
            k: k as u8,
            w: 10,
            min_entropy: 1.0,
            ..SeedScheme::default()
        })
        .unwrap();

        let ref_kmer = |forward: u64, reverse: u64, position: usize| -> Kmer {
            let canonical = forward.min(reverse);
            let mut hash = jamhash::jamhash_u64(canonical);
            let mut counts = [0usize; 4];
            for shift in 0..k {
                counts[((canonical >> (2 * shift)) & 3) as usize] += 1;
            }
            let entropy: f64 = counts
                .iter()
                .filter(|&&c| c > 0)
                .map(|&c| {
                    let p = c as f64 / k as f64;
                    -p * p.log2()
                })
                .sum();
            if entropy < 1.0 {
                hash ^= 0x6c6f_7720_636f_6d70;
            }
            Kmer {
                hash: seeder.tier_hash(hash),
                position: position as u64,
                reverse: reverse < forward,
            }
        };

        let base_codes = scalar_kmers_ref(&query, k as u8);
        let mut exp_n1 = Vec::new();
        let mut exp_n2 = Vec::new();
        for code in &base_codes {
            for base in 0..k {
                for change in 1..4u64 {
                    exp_n1.push(ref_kmer(
                        code.forward ^ (change << (2 * (k - 1 - base))),
                        code.reverse ^ (change << (2 * base)),
                        code.position,
                    ));
                }
            }
            for first in 0..k {
                for second in first + 1..k {
                    for a in 1..4u64 {
                        for b in 1..4u64 {
                            let fwd = (a << (2 * (k - 1 - first))) ^ (b << (2 * (k - 1 - second)));
                            let rev = (a << (2 * first)) ^ (b << (2 * second));
                            exp_n2.push(ref_kmer(
                                code.forward ^ fwd,
                                code.reverse ^ rev,
                                code.position,
                            ));
                        }
                    }
                }
            }
        }

        let mut got_n1 = Vec::new();
        seeder.query_neighbours(&query, |km| got_n1.push(km));
        assert_eq!(got_n1, exp_n1);

        let mut got_n2 = Vec::new();
        seeder.query_neighbours_two(&query, |km| got_n2.push(km));
        assert_eq!(got_n2, exp_n2);

        let mut got_indel = Vec::new();
        seeder.query_neighbours_indel(&query, false, |km| got_indel.push(km));
        let mut got_indel_at = Vec::new();
        seeder.query_neighbours_indel_at(&query, false, |km| got_indel_at.push(km));
        assert!(!got_indel.is_empty());
        assert_eq!(
            &got_indel[..got_indel_at.len()],
            got_indel_at.as_slice(),
            "indel_at must match prefix of indel neighbours at position 0"
        );

        let mut got_indel_sub = Vec::new();
        seeder.query_neighbours_indel(&query, true, |km| got_indel_sub.push(km));
        assert_eq!(got_indel_sub.len(), got_indel.len() * (1 + k * 3));
    }
}
