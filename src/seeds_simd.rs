//! AVX2 and portable kernels of `seeds`: base scanning, 2-bit codes, and the 7-mer ranks, anchor
//! orders and sliding minima of the open-closed scanner.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

/// Proof token witnessing whether the running CPU supports AVX2.
/// Constructible only via `has_avx2()`, so callers cannot pass an unchecked flag to SIMD paths.
#[derive(Clone, Copy, Debug)]
pub(super) struct Avx2Flag(bool);

/// The token of the portable paths, for tests that compare them with AVX2.
#[cfg(test)]
pub(super) fn portable() -> Avx2Flag {
    Avx2Flag(false)
}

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

/// Return the length of the initial ACGT run with the selected CPU path.
#[inline]
pub(super) fn scan_bases(bytes: &[u8], use_avx2: Avx2Flag) -> usize {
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
pub(super) fn encode_bases(src: &[u8], dst: &mut [u8], use_avx2: Avx2Flag) {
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

/// Ranks of the 7-mers of `codes` (at least 7) from the rank table, through packs of 4 bases in
/// `quads`, so that every rank looks up its 14-bit code without a chain of shifts.
pub(super) fn rank_sevenmers(
    codes: &[u8],
    table: &[u16; 1 << 14],
    quads: &mut Vec<u8>,
    ranks: &mut Vec<u16>,
    use_avx2: Avx2Flag,
) {
    let packs = codes.len() - 3;
    quads.resize(packs, 0);
    let quads = &mut quads[..packs];
    #[cfg(target_arch = "x86_64")]
    if use_avx2.0 {
        // SAFETY: The flag records runtime AVX2 support.
        unsafe { pack_quads_avx2(codes, quads) };
    } else {
        pack_quads(codes, quads);
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        let _ = use_avx2;
        pack_quads(codes, quads);
    }
    let count = packs - 3;
    ranks.resize(count, 0);
    let (heads, tails, ranks) = (&quads[..count], &quads[3..count + 3], &mut ranks[..count]);
    for at in 0..count {
        let code = (usize::from(heads[at]) << 6) | usize::from(tails[at] & 0x3f);
        ranks[at] = table[code];
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn pack_quads_avx2(codes: &[u8], quads: &mut [u8]) {
    pack_quads(codes, quads);
}

#[inline(always)]
fn pack_quads(codes: &[u8], quads: &mut [u8]) {
    let packs = quads.len();
    let (first, second) = (&codes[..packs], &codes[1..packs + 1]);
    let (third, fourth) = (&codes[2..packs + 2], &codes[3..packs + 3]);
    for at in 0..packs {
        quads[at] = (first[at] << 6) | (second[at] << 4) | (third[at] << 2) | fourth[at];
    }
}

/// Returns the number of leading k-mers in `codes` (values in `0..=3`) that pass the entropy
/// bitset `passes` (indexed by `(a * (k + 1) + c) * (k + 1) + g`), scanning 32 windows at a time.
pub(super) fn safe_kmer_prefix(
    codes: &[u8],
    k: usize,
    safe_max: u8,
    passes: &[u64],
    use_avx2: Avx2Flag,
) -> usize {
    #[cfg(target_arch = "x86_64")]
    if use_avx2.0 && k > 0 && k <= 63 && safe_max < 127 && codes.len() >= k + 32 {
        // SAFETY: `Avx2Flag` is only constructed by `has_avx2()`.
        return unsafe { safe_prefix_avx2(codes, k, safe_max, passes) };
    }
    #[cfg(not(target_arch = "x86_64"))]
    let _ = (use_avx2.0, passes);
    0
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn safe_prefix_avx2(codes: &[u8], k: usize, safe_max: u8, passes: &[u64]) -> usize {
    use std::arch::x86_64::*;

    let side = k + 1;
    let passes_at = |a: usize, c: usize, g: usize| -> bool {
        let idx = (a * side + c) * side + g;
        (passes[idx >> 6] >> (idx & 63)) & 1 != 0
    };
    let mut counts = [0i8; 4];
    for &code in &codes[..k] {
        counts[usize::from(code & 3)] += 1;
    }
    let limit = safe_max as i8;
    if counts.iter().any(|&c| c > limit)
        && !passes_at(counts[0] as usize, counts[1] as usize, counts[2] as usize)
    {
        return 0;
    }
    let (mut p0, mut p1, mut p2) = (
        _mm256_set1_epi8(counts[0]),
        _mm256_set1_epi8(counts[1]),
        _mm256_set1_epi8(counts[2]),
    );
    let (v0, v1, v2) = (
        _mm256_set1_epi8(0),
        _mm256_set1_epi8(1),
        _mm256_set1_epi8(2),
    );
    let vk = _mm256_set1_epi8(k as i8);
    let shuf15 = _mm256_set1_epi8(15);
    let safe = _mm256_set1_epi8(limit);
    let ptr = codes.as_ptr();
    let end = codes.len() + 1 - k;
    let mut at = 1usize;
    while at + 32 <= end {
        // SAFETY: `at >= 1` and `at + 32 <= codes.len() + 1 - k`, so both 32-byte loads stay in
        // `codes`.
        let (inc, out) = unsafe {
            (
                _mm256_loadu_si256(ptr.add(at + k - 1).cast()),
                _mm256_loadu_si256(ptr.add(at - 1).cast()),
            )
        };
        let step = |prev: __m256i, target: __m256i| -> (__m256i, __m256i) {
            let d = _mm256_sub_epi8(
                _mm256_cmpeq_epi8(out, target),
                _mm256_cmpeq_epi8(inc, target),
            );
            let d = _mm256_add_epi8(d, _mm256_slli_si256::<1>(d));
            let d = _mm256_add_epi8(d, _mm256_slli_si256::<2>(d));
            let d = _mm256_add_epi8(d, _mm256_slli_si256::<4>(d));
            let d = _mm256_add_epi8(d, _mm256_slli_si256::<8>(d));
            let lo = _mm256_shuffle_epi8(_mm256_permute2x128_si256::<0x08>(d, d), shuf15);
            let cnt = _mm256_add_epi8(_mm256_add_epi8(d, lo), prev);
            let hi = _mm256_permute2x128_si256::<0x11>(cnt, cnt);
            (cnt, _mm256_shuffle_epi8(hi, shuf15))
        };
        let (c0, n0) = step(p0, v0);
        let (c1, n1) = step(p1, v1);
        let (c2, n2) = step(p2, v2);
        let c3 = _mm256_sub_epi8(vk, _mm256_add_epi8(_mm256_add_epi8(c0, c1), c2));
        let mx = _mm256_max_epi8(_mm256_max_epi8(c0, c1), _mm256_max_epi8(c2, c3));
        let mut mask = _mm256_movemask_epi8(_mm256_cmpgt_epi8(mx, safe)) as u32;
        if mask != 0 {
            let (mut a0, mut a1, mut a2) = ([0u8; 32], [0u8; 32], [0u8; 32]);
            // SAFETY: stack arrays are 32 bytes each.
            unsafe {
                _mm256_storeu_si256(a0.as_mut_ptr().cast(), c0);
                _mm256_storeu_si256(a1.as_mut_ptr().cast(), c1);
                _mm256_storeu_si256(a2.as_mut_ptr().cast(), c2);
            }
            while mask != 0 {
                let lane = mask.trailing_zeros() as usize;
                mask &= mask - 1;
                if !passes_at(
                    usize::from(a0[lane]),
                    usize::from(a1[lane]),
                    usize::from(a2[lane]),
                ) {
                    return at + lane;
                }
            }
        }
        (p0, p1, p2) = (n0, n1, n2);
        at += 32;
    }
    at
}

/// Read the first pass directly from ranks, which anchor ordering still needs intact.
pub(super) fn sliding_least_from<'a>(
    ranks: &'a [u16],
    width: usize,
    sides: &'a mut Vec<u16>,
    spare: &mut Vec<u16>,
    use_avx2: Avx2Flag,
) -> &'a [u16] {
    if width == 1 {
        return ranks;
    }
    sides.resize(ranks.len() - 1, 0);
    least_pass_with(sides, ranks, 1, use_avx2);
    least_remaining(sides, width, spare, use_avx2, 2);
    sides
}

/// Replaces `values` by the least of each run of `width` (at least 1) values, by doubling the
/// runs and joining two overlapping ones; `spare` is scratch.
pub(super) fn sliding_least<T: Copy + Ord + Default>(
    values: &mut Vec<T>,
    width: usize,
    spare: &mut Vec<T>,
    use_avx2: Avx2Flag,
) {
    least_remaining(values, width, spare, use_avx2, 1);
}

fn least_remaining<T: Copy + Ord + Default>(
    values: &mut Vec<T>,
    width: usize,
    spare: &mut Vec<T>,
    use_avx2: Avx2Flag,
    mut step: usize,
) {
    while step < width {
        let reach = (2 * step).min(width) - step;
        let len = values.len() - reach;
        spare.resize(len, T::default());
        least_pass_with(&mut spare[..len], values, reach, use_avx2);
        std::mem::swap(values, spare);
        step += reach;
    }
}

/// `out[i] = min(values[i], values[i + reach])` over `out`.
#[inline]
fn least_pass_with<T: Copy + Ord>(out: &mut [T], values: &[T], reach: usize, use_avx2: Avx2Flag) {
    #[cfg(target_arch = "x86_64")]
    if use_avx2.0 {
        // SAFETY: `Avx2Flag` is only constructed by `has_avx2()`, which checks
        // `is_x86_feature_detected!("avx2")`.
        return unsafe { least_pass_avx2(out, values, reach) };
    }
    #[cfg(not(target_arch = "x86_64"))]
    let _ = use_avx2.0;
    least_pass(out, values, reach);
}

/// The portable pass of `sliding_least`, compiled once more with AVX2 by `least_pass_avx2`.
#[inline(always)]
fn least_pass<T: Copy + Ord>(out: &mut [T], values: &[T], reach: usize) {
    let len = out.len();
    let (near, far) = (&values[..len], &values[reach..reach + len]);
    for at in 0..len {
        out[at] = near[at].min(far[at]);
    }
}

/// `least_pass` with AVX2 (`vpminuw`, `vpminud`).
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn least_pass_avx2<T: Copy + Ord>(out: &mut [T], values: &[T], reach: usize) {
    least_pass(out, values, reach);
}

/// High bit in `scan_min_u16` output marking a tied window index `at` (else unique `best`).
pub(super) const TIE_MARK: u32 = 1 << 31;

/// Scans `mins[..count]` against `orders` (`len >= count + span - 1`) in one pass, appending
/// unique minimum positions (`best`) or tied window indices (`at | TIE_MARK`) into `out`.
pub(super) fn scan_min_u16(
    orders: &[u16],
    mins: &[u16],
    span: usize,
    low_order: u16,
    out: &mut Vec<u32>,
    use_avx2: Avx2Flag,
) {
    out.clear();
    assert!(
        span > 0 && orders.len() >= mins.len() + span - 1,
        "each of the {} windows of {span} needs all its orders",
        mins.len()
    );
    #[cfg(target_arch = "x86_64")]
    if use_avx2.0 {
        // SAFETY: `Avx2Flag` is only constructed by `has_avx2()`, and the assertion above keeps
        // every window `at..at + span` with `at < mins.len()` within `orders`.
        unsafe { scan_min_avx2(orders, mins, span, low_order, out) };
        return;
    }
    #[cfg(not(target_arch = "x86_64"))]
    let _ = use_avx2.0;
    scan_min_scalar(orders, mins, span, low_order, out);
}

fn scan_min_scalar(orders: &[u16], mins: &[u16], span: usize, low_order: u16, out: &mut Vec<u32>) {
    let count = mins.len();
    let mut at = 0usize;
    let mut unique: Option<(usize, u16)> = None;
    while at < count {
        let least = mins[at];
        if least == low_order {
            unique = None;
            at += mins[at..].iter().take_while(|&&v| v == low_order).count();
            continue;
        }
        if let Some((best, prev_ord)) = unique {
            if at <= best {
                if least < prev_ord {
                    let next_best = at + span - 1;
                    unique = Some((next_best, least));
                    out.push(next_best as u32);
                    let limit = count.min(next_best + 1);
                    let mut i = at + 1;
                    while i < limit && mins[i] == least && orders[i + span - 1] != least {
                        i += 1;
                    }
                    at = i;
                    continue;
                }
                if orders[at + span - 1] != least {
                    let limit = count.min(best + 1);
                    let mut i = at;
                    while i < limit && mins[i] == least && orders[i + span - 1] != least {
                        i += 1;
                    }
                    at = i.max(at + 1);
                    continue;
                }
                unique = None;
                out.push((at as u32) | TIE_MARK);
                at += 1;
                continue;
            }
            unique = None;
        }
        let win = &orders[at..at + span];
        let rel_first = win.iter().position(|&v| v == least).unwrap_or(0);
        let rel_last = win.iter().rposition(|&v| v == least).unwrap_or(rel_first);
        if rel_first == rel_last {
            let left = at + rel_first;
            unique = Some((left, least));
            out.push(left as u32);
            let limit = count.min(left + 1);
            let mut i = at + 1;
            while i < limit && mins[i] == least && orders[i + span - 1] != least {
                i += 1;
            }
            at = i;
        } else {
            out.push((at as u32) | TIE_MARK);
            at += 1;
        }
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn scan_min_avx2(
    orders: &[u16],
    mins: &[u16],
    span: usize,
    low_order: u16,
    out: &mut Vec<u32>,
) {
    use std::arch::x86_64::*;

    let count = mins.len();
    let po = orders.as_ptr();
    let pm = mins.as_ptr();
    let vlow = _mm256_set1_epi16(low_order as i16);
    let mut at = 0usize;
    let mut unique: Option<(usize, u16)> = None;
    while at < count {
        let least = mins[at];
        if least == low_order {
            unique = None;
            while at + 16 <= count {
                // SAFETY: `at + 16 <= count == mins.len()`.
                let v = unsafe { _mm256_loadu_si256(pm.add(at).cast()) };
                let mask = _mm256_movemask_epi8(_mm256_cmpeq_epi16(v, vlow)) as u32;
                if mask != u32::MAX {
                    at += ((!mask).trailing_zeros() >> 1) as usize;
                    break;
                }
                at += 16;
            }
            while at < count && mins[at] == low_order {
                at += 1;
            }
            continue;
        }
        if let Some((best, prev_ord)) = unique {
            if at <= best {
                if least < prev_ord {
                    let next_best = at + span - 1;
                    unique = Some((next_best, least));
                    out.push(next_best as u32);
                    let limit = count.min(next_best + 1);
                    let vt = _mm256_set1_epi16(least as i16);
                    let mut i = at + 1;
                    while i + 16 <= limit {
                        // SAFETY: `i + 16 <= limit <= count`, `i + span - 1 + 16 <= orders.len()`.
                        let (vm, ve) = unsafe {
                            (
                                _mm256_loadu_si256(pm.add(i).cast()),
                                _mm256_loadu_si256(po.add(i + span - 1).cast()),
                            )
                        };
                        let ok = _mm256_andnot_si256(
                            _mm256_cmpeq_epi16(ve, vt),
                            _mm256_cmpeq_epi16(vm, vt),
                        );
                        let mask = _mm256_movemask_epi8(ok) as u32;
                        if mask != u32::MAX {
                            i += ((!mask).trailing_zeros() >> 1) as usize;
                            break;
                        }
                        i += 16;
                    }
                    while i < limit && mins[i] == least && orders[i + span - 1] != least {
                        i += 1;
                    }
                    at = i;
                    continue;
                }
                if orders[at + span - 1] != least {
                    let limit = count.min(best + 1);
                    let vt = _mm256_set1_epi16(least as i16);
                    let mut i = at;
                    while i + 16 <= limit {
                        // SAFETY: `i + 16 <= limit <= count`, `i + span - 1 + 16 <= orders.len()`.
                        let (vm, ve) = unsafe {
                            (
                                _mm256_loadu_si256(pm.add(i).cast()),
                                _mm256_loadu_si256(po.add(i + span - 1).cast()),
                            )
                        };
                        let ok = _mm256_andnot_si256(
                            _mm256_cmpeq_epi16(ve, vt),
                            _mm256_cmpeq_epi16(vm, vt),
                        );
                        let mask = _mm256_movemask_epi8(ok) as u32;
                        if mask != u32::MAX {
                            i += ((!mask).trailing_zeros() >> 1) as usize;
                            break;
                        }
                        i += 16;
                    }
                    while i < limit && mins[i] == least && orders[i + span - 1] != least {
                        i += 1;
                    }
                    at = i.max(at + 1);
                    continue;
                }
                unique = None;
                out.push((at as u32) | TIE_MARK);
                at += 1;
                continue;
            }
            unique = None;
        }
        let vt = _mm256_set1_epi16(least as i16);
        let mut rel_first = usize::MAX;
        let mut rel_last = 0usize;
        let mut j = 0usize;
        // SAFETY: `at + span <= orders.len()`.
        let base = unsafe { po.add(at) };
        while j + 16 <= span {
            let v = unsafe { _mm256_loadu_si256(base.add(j).cast()) };
            let mask = _mm256_movemask_epi8(_mm256_cmpeq_epi16(v, vt)) as u32;
            if mask != 0 {
                if rel_first == usize::MAX {
                    rel_first = j + (mask.trailing_zeros() >> 1) as usize;
                }
                rel_last = j + ((31 - mask.leading_zeros()) >> 1) as usize;
            }
            j += 16;
        }
        while j < span {
            if orders[at + j] == least {
                if rel_first == usize::MAX {
                    rel_first = j;
                }
                rel_last = j;
            }
            j += 1;
        }
        if rel_first == rel_last {
            let left = at + rel_first;
            unique = Some((left, least));
            out.push(left as u32);
            let limit = count.min(left + 1);
            let mut i = at + 1;
            while i + 16 <= limit {
                // SAFETY: `i + 16 <= limit <= count`, `i + span - 1 + 16 <= orders.len()`.
                let (vm, ve) = unsafe {
                    (
                        _mm256_loadu_si256(pm.add(i).cast()),
                        _mm256_loadu_si256(po.add(i + span - 1).cast()),
                    )
                };
                let ok =
                    _mm256_andnot_si256(_mm256_cmpeq_epi16(ve, vt), _mm256_cmpeq_epi16(vm, vt));
                let mask = _mm256_movemask_epi8(ok) as u32;
                if mask != u32::MAX {
                    i += ((!mask).trailing_zeros() >> 1) as usize;
                    break;
                }
                i += 16;
            }
            while i < limit && mins[i] == least && orders[i + span - 1] != least {
                i += 1;
            }
            at = i;
        } else {
            out.push((at as u32) | TIE_MARK);
            at += 1;
        }
    }
}

/// The order of every anchor of `half` 7-mers on each side of its middle one, from the 7-mer
/// ranks and their least over `half` 7-mers in `sides`: its least rank, with bit 13 set when the
/// anchor is closed (the least at an end, not alone at the middle) and bit 14 when neither.
#[inline]
pub(super) fn anchor_orders(
    ranks: &[u16],
    sides: &[u16],
    half: usize,
    orders: &mut [u16],
    use_avx2: Avx2Flag,
) {
    let len = orders.len();
    let mut done = 0;
    #[cfg(target_arch = "x86_64")]
    if use_avx2.0 {
        // SAFETY: `Avx2Flag` is only constructed by `has_avx2()`, which checks
        // `is_x86_feature_detected!("avx2")`.
        done = unsafe { anchor_orders_avx2(ranks, sides, half, orders) };
    }
    #[cfg(not(target_arch = "x86_64"))]
    let _ = use_avx2.0;
    let (ranks, sides, rest) = (&ranks[done..], &sides[done..], len - done);
    let (lefts, rights) = (&sides[..rest], &sides[half + 1..half + 1 + rest]);
    let firsts = &ranks[..rest];
    let (mids, lasts) = (&ranks[half..half + rest], &ranks[2 * half..2 * half + rest]);
    for (at, order) in orders[done..].iter_mut().enumerate() {
        let (side, mid) = (lefts[at].min(rights[at]), mids[at]);
        let least = side.min(mid);
        let (open, closed) = (mid < side, firsts[at] == least || lasts[at] == least);
        *order = least | (u16::from(!open & closed) << 13) | (u16::from(!open & !closed) << 14);
    }
}

/// `anchor_orders` on 16 anchors per step with AVX2; returns the anchors done. Ranks lie below
/// 8192, so the signed `vpcmpgtw` compares them exactly.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn anchor_orders_avx2(
    ranks: &[u16],
    sides: &[u16],
    half: usize,
    orders: &mut [u16],
) -> usize {
    use std::arch::x86_64::*;

    let len = orders.len();
    let side_room = sides.len().checked_sub(len).is_some_and(|rest| rest > half);
    let rank_room = ranks
        .len()
        .checked_sub(len)
        .is_some_and(|rest| rest >= 2 * half);
    assert!(side_room && rank_room);
    let (closed_bit, other_bit) = (_mm256_set1_epi16(1 << 13), _mm256_set1_epi16(1 << 14));
    let (side_ptr, rank_ptr) = (sides.as_ptr(), ranks.as_ptr());
    let mut at = 0;
    while at + 16 <= len {
        // SAFETY: the loads end below `len + half + 1` in `sides` and below `len + 2 * half` in
        // `ranks`, as asserted above.
        let (left, right, mid, first, last) = unsafe {
            (
                _mm256_loadu_si256(side_ptr.add(at).cast()),
                _mm256_loadu_si256(side_ptr.add(at + half + 1).cast()),
                _mm256_loadu_si256(rank_ptr.add(at + half).cast()),
                _mm256_loadu_si256(rank_ptr.add(at).cast()),
                _mm256_loadu_si256(rank_ptr.add(at + 2 * half).cast()),
            )
        };
        let side = _mm256_min_epu16(left, right);
        let least = _mm256_min_epu16(side, mid);
        let open = _mm256_cmpgt_epi16(side, mid);
        let closed = _mm256_or_si256(
            _mm256_cmpeq_epi16(first, least),
            _mm256_cmpeq_epi16(last, least),
        );
        let closed_only = _mm256_andnot_si256(open, closed);
        let neither = _mm256_andnot_si256(_mm256_or_si256(open, closed), other_bit);
        let class = _mm256_or_si256(_mm256_and_si256(closed_only, closed_bit), neither);
        let order = _mm256_or_si256(least, class);
        // SAFETY: `at + 16 <= len == orders.len()`.
        unsafe { _mm256_storeu_si256(orders.as_mut_ptr().add(at).cast(), order) };
        at += 16;
    }
    at
}

/// Even bits mark endpoint winners. An order fits in 15 bits, including the class.
pub(super) fn endpoint_mask(
    left: &[u16],
    right: &[u16],
    interior: &[u16],
    vector: Avx2Flag,
) -> u32 {
    #[cfg(target_arch = "x86_64")]
    if vector.0
        && let (Some(left), Some(right), Some(middle)) = (
            left.first_chunk::<16>(),
            right.first_chunk::<16>(),
            interior.first_chunk::<16>(),
        )
    {
        // SAFETY: Runtime detection selects AVX2 and each argument holds 16 orders.
        return unsafe { winners_avx2(left, right, middle) };
    }
    #[cfg(not(target_arch = "x86_64"))]
    let _ = vector;
    let mut mask = 0;
    for i in 0..interior.len().min(16) {
        mask |= u32::from(left[i].min(right[i]) <= interior[i]) << (2 * i);
    }
    mask
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn winners_avx2(left: &[u16; 16], right: &[u16; 16], middle: &[u16; 16]) -> u32 {
    use std::arch::x86_64::*;
    // SAFETY: Each unaligned load reads exactly one 32-byte array.
    let load = |v: &[u16; 16]| unsafe { _mm256_loadu_si256(v.as_ptr().cast()) };
    let ends = _mm256_min_epu16(load(left), load(right));
    let lost = _mm256_cmpgt_epi16(ends, load(middle));
    !_mm256_movemask_epi8(lost) as u32 & 0x5555_5555
}

/// The keys of the window minima: each anchor's order above its index in `lefts`, and above
/// the index counted from the end in `rights`, so the least key is the leftmost and the
/// rightmost anchor of the least order.
#[inline]
pub(super) fn pack_keys(
    orders: &[u16],
    lefts: &mut Vec<u32>,
    rights: &mut Vec<u32>,
    use_avx2: Avx2Flag,
) {
    #[cfg(target_arch = "x86_64")]
    if use_avx2.0 {
        // SAFETY: The flag records runtime AVX2 support.
        return unsafe { pack_keys_avx2(orders, lefts, rights) };
    }
    #[cfg(not(target_arch = "x86_64"))]
    let _ = use_avx2;
    pack_orders(orders, lefts, rights);
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn pack_keys_avx2(orders: &[u16], lefts: &mut Vec<u32>, rights: &mut Vec<u32>) {
    pack_orders(orders, lefts, rights);
}

#[inline(always)]
fn pack_orders(orders: &[u16], lefts: &mut Vec<u32>, rights: &mut Vec<u32>) {
    let len = orders.len();
    lefts.resize(len, 0);
    rights.resize(len, 0);
    let (lefts, rights) = (&mut lefts[..len], &mut rights[..len]);
    debug_assert!(len <= INDEX_MASK as usize);
    for at in 0..len {
        let order = u32::from(orders[at]) << INDEX_BITS;
        lefts[at] = order | at as u32;
        rights[at] = order | (INDEX_MASK - at as u32);
    }
}

/// Low bits of the window keys that hold the anchor of a key in its block.
pub(super) const INDEX_BITS: u32 = 17;
/// The anchor bits of a window key.
pub(super) const INDEX_MASK: u32 = (1 << INDEX_BITS) - 1;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::seeds::{Kmer, KmerCode, SeedScheme, Seeder, base_code, find_non_acgt, kmers};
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
            encode_bases(&seq, &mut out_dispatch, has_avx2());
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
                let mut counts = [0usize; 4];
                for shift in 0..k_usize {
                    counts[((canonical >> (2 * shift)) & 3) as usize] += 1;
                }
                counts.sort_unstable();
                let entropy: f64 = counts
                    .iter()
                    .filter(|&&c| c > 0)
                    .map(|&c| {
                        let p = c as f64 / k_usize as f64;
                        -p * p.log2()
                    })
                    .sum();
                Kmer {
                    hash: seeder.seed_key(code.forward, code.reverse, entropy >= min_entropy),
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
            }
        }
        // Seeders take odd k of at least 9 with k <= w.
        for k in [9u8, 15, 21, 25, 31] {
            for seq in &edge_seqs {
                for min_entropy in [0.0, 1.0, 1.5, 2.0] {
                    let seeder = Seeder::new(SeedScheme {
                        min_entropy,
                        ..SeedScheme::for_window(k, 50)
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
                    seeder.query_key_batches::<64>(seq, |chunk| {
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
        let seeder = Seeder::new(SeedScheme::for_window(k as u8, 10)).unwrap();

        let ref_kmer = |forward: u64, reverse: u64, position: usize| -> Kmer {
            let canonical = forward.min(reverse);
            let mut counts = [0usize; 4];
            for shift in 0..k {
                counts[((canonical >> (2 * shift)) & 3) as usize] += 1;
            }
            counts.sort_unstable();
            let entropy: f64 = counts
                .iter()
                .filter(|&&c| c > 0)
                .map(|&c| {
                    let p = c as f64 / k as f64;
                    -p * p.log2()
                })
                .sum();
            Kmer {
                hash: seeder.seed_key(forward, reverse, entropy >= 1.0),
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

    /// The AVX2 and the portable passes of the open-closed scanner agree on random ranks and
    /// orders, also on tails shorter than one vector and on runs of equal values.
    #[test]
    fn scanner_passes_agree() {
        let mut draws = rng(0xa5a5);
        let portable = Avx2Flag(false);
        for len in [3usize, 15, 16, 17, 100, 1_000, 4_200] {
            let mut ranks: Vec<u16> = (0..len).map(|_| draws.random_range(0..8192)).collect();
            ranks[len / 2..]
                .iter_mut()
                .step_by(3)
                .for_each(|rank| *rank = 7);
            for half in [1usize, 2, 4, 9, 12] {
                if len < 2 * half + 1 {
                    continue;
                }
                let mut sides = (ranks.clone(), ranks.clone());
                let mut spare = Vec::new();
                sliding_least(&mut sides.0, half, &mut spare, has_avx2());
                sliding_least(&mut sides.1, half, &mut spare, portable);
                let direct: Vec<u16> = ranks
                    .windows(half)
                    .map(|run| *run.iter().min().unwrap())
                    .collect();
                assert_eq!((&sides.0, &sides.1), (&direct, &direct), "{len} {half}");
                let anchors = len - 2 * half;
                let mut orders = (vec![0u16; anchors], vec![0u16; anchors]);
                anchor_orders(&ranks, &sides.0, half, &mut orders.0, has_avx2());
                anchor_orders(&ranks, &sides.0, half, &mut orders.1, portable);
                let expected: Vec<u16> = ranks
                    .windows(2 * half + 1)
                    .map(|anchor| {
                        let least = *anchor.iter().min().unwrap();
                        let alone = anchor.iter().filter(|&&rank| rank == least).count() == 1;
                        let class = match (
                            anchor[half] == least && alone,
                            anchor[0] == least || anchor[2 * half] == least,
                        ) {
                            (true, _) => 0,
                            (false, true) => 1,
                            (false, false) => 2,
                        };
                        (class << 13) | least
                    })
                    .collect();
                assert_eq!(
                    (&orders.0, &orders.1),
                    (&expected, &expected),
                    "{len} {half}"
                );
                let mut keys = (Vec::new(), Vec::new());
                pack_keys(&orders.0, &mut keys.0, &mut keys.1, has_avx2());
                let mut lefts = (keys.0.clone(), keys.0.clone());
                let mut spare = Vec::new();
                let width = anchors.min(90);
                sliding_least(&mut lefts.0, width, &mut spare, has_avx2());
                sliding_least(&mut lefts.1, width, &mut spare, portable);
                let direct: Vec<u32> = keys
                    .0
                    .windows(width)
                    .map(|run| *run.iter().min().unwrap())
                    .collect();
                assert_eq!((&lefts.0, &lefts.1), (&direct, &direct), "{len} {half}");
            }
        }
    }

    #[test]
    fn safe_prefix_matches_scalar() {
        let mut draws = rng(0x5a5a);
        for &k in &[15usize, 21, 25, 31] {
            let side = k + 1;
            for &min_entropy in &[1.0f64, 1.4] {
                let mut passes = vec![0u64; (side * side * side).div_ceil(64)];
                let mut true_safe = k as u8;
                for a in 0..=k {
                    for c in 0..=k - a {
                        for g in 0..=k - a - c {
                            let t = k - a - c - g;
                            if crate::seeds::shannon_entropy([a, c, g, t], k) >= min_entropy {
                                let idx = (a * side + c) * side + g;
                                passes[idx >> 6] |= 1u64 << (idx & 63);
                            } else {
                                let largest = a.max(c).max(g).max(t);
                                true_safe = true_safe.min(largest as u8 - 1);
                            }
                        }
                    }
                }
                let passes_at = |a: usize, c: usize, g: usize| {
                    let idx = (a * side + c) * side + g;
                    (passes[idx >> 6] >> (idx & 63)) & 1 != 0
                };
                for &safe_max in &[true_safe, true_safe.saturating_sub(2), 0] {
                    for &len in &[k, k + 1, k + 31, k + 32, k + 33, k + 100, k + 260] {
                        let mut codes: Vec<u8> =
                            (0..len).map(|_| draws.random_range(0u8..4u8)).collect();
                        for mode in 0..3 {
                            if mode == 1 {
                                let start = (len / 2).min(len.saturating_sub(k));
                                for b in &mut codes[start..len.min(start + k)] {
                                    *b = 2;
                                }
                            } else if mode == 2 {
                                codes[..k].fill(3);
                            }
                            let prefix = safe_kmer_prefix(&codes, k, safe_max, &passes, has_avx2());
                            let total = len + 1 - k;
                            assert!(prefix <= total);
                            for at in 0..prefix {
                                let mut counts = [0usize; 4];
                                for &b in &codes[at..at + k] {
                                    counts[usize::from(b)] += 1;
                                }
                                assert!(
                                    passes_at(counts[0], counts[1], counts[2]),
                                    "k={k} e={min_entropy} safe={safe_max} len={len} mode={mode} at={at}"
                                );
                            }
                            let first_bad = (0..total).position(|at| {
                                let mut counts = [0usize; 4];
                                for &b in &codes[at..at + k] {
                                    counts[usize::from(b)] += 1;
                                }
                                !passes_at(counts[0], counts[1], counts[2])
                            });
                            if let Some(bad) = first_bad {
                                assert!(prefix <= bad);
                            } else if has_avx2().0 && len >= k + 32 {
                                assert!(prefix + 31 >= total);
                            }
                        }
                    }
                }
            }
        }
    }

    /// A window past the orders is refused before any vector load reads there.
    #[test]
    #[should_panic(expected = "needs all its orders")]
    fn short_orders_refused() {
        scan_min_u16(&[1; 40], &[1; 34], 8, u16::MAX, &mut Vec::new(), has_avx2());
    }

    #[test]
    fn scan_min_matches_scalar() {
        let mut draws = rng(0x7711);
        for &span in &[1usize, 7, 16, 32, 64] {
            for &count in &[1usize, 15, 16, 17, 64, 200] {
                let mut orders: Vec<u16> = (0..count + span - 1)
                    .map(|_| draws.random_range(0u16..32))
                    .collect();
                if count > 40 {
                    orders[10..10 + span + 5].fill(u16::MAX);
                }
                let mut mins = Vec::new();
                let mut spare = Vec::new();
                let mins_slice = if span == 1 {
                    &orders[..count]
                } else {
                    sliding_least_from(&orders, span, &mut mins, &mut spare, has_avx2())
                };
                let mut fast = Vec::new();
                let mut slow = Vec::new();
                scan_min_u16(&orders, mins_slice, span, u16::MAX, &mut fast, has_avx2());
                scan_min_scalar(&orders, mins_slice, span, u16::MAX, &mut slow);
                assert_eq!(fast, slow, "span={span} count={count}");
            }
        }
    }
}
