//! Exact affine-gap Wavefront Alignment (WFA) for fixed-end global pieces.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::endpoints::{AffinePath, EndpointWorkspace, PathEnd, affine_path, narrow_path};
use super::{AlignmentConfig, AlignmentWorkspace, RawAlignment, band_contig_span};
use crate::align::cigar::{MAX_RUN_LENGTH, append_runs, push_run_len};
use crate::align::{AlignmentError, EditOperation, EditRun, known_bases};
use std::mem::size_of;

const UNSET: i32 = i32::MIN;
const QUERY_UNKNOWN: u8 = 0;
const CONTIG_UNKNOWN: u8 = 5;
/// Sequence length and penalty cap keeping all `i32` diagonal and span arithmetic overflow-free.
const MAX_WFA_LEN: usize = (i32::MAX / 4) as usize;
const MAX_WFA_PENALTY: i32 = i32::MAX / 4;

/// Minimum wavefront diagonal span to dispatch the 8-lane AVX2 transition loops.
#[cfg(target_arch = "x86_64")]
const AVX2_WFA_MIN_SPAN: usize = 16;

#[cfg(test)]
thread_local! {
    /// Test hook forcing scalar WFA transitions so tests can verify bit-identical AVX2 parity.
    static FORCE_SCALAR_WFA: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

#[cfg(test)]
pub(super) fn set_force_scalar_wfa(force: bool) {
    FORCE_SCALAR_WFA.with(|flag| flag.set(force));
}

/// Runtime check for AVX2 WFA transitions (respecting `FORCE_SCALAR_WFA` in tests).
#[inline(always)]
fn use_avx2_wfa() -> bool {
    #[cfg(test)]
    if FORCE_SCALAR_WFA.with(std::cell::Cell::get) {
        return false;
    }
    #[cfg(target_arch = "x86_64")]
    {
        is_x86_feature_detected!("avx2")
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        false
    }
}

#[derive(Clone, Copy, Debug)]
struct WfSlice(i32, i32, u32);

impl WfSlice {
    const EMPTY: Self = Self(1, 0, 0);

    #[inline(always)]
    fn get(self, pool: &[i32], k: i32) -> i32 {
        if k < self.0 || k > self.1 {
            UNSET
        } else {
            pool[self.2 as usize + (k - self.0) as usize]
        }
    }
}

#[inline(always)]
fn wf_at(wf: &[WfSlice], s: i32, delta: i32) -> WfSlice {
    if s >= delta {
        wf[(s - delta) as usize]
    } else {
        WfSlice::EMPTY
    }
}

#[derive(Debug, Default)]
struct WfaTables {
    pool: Vec<i32>,
    m_wf: Vec<WfSlice>,
    i_wf: Vec<WfSlice>,
    d_wf: Vec<WfSlice>,
}

impl WfaTables {
    fn clear(&mut self) {
        self.pool.clear();
        self.m_wf.clear();
        self.i_wf.clear();
        self.d_wf.clear();
    }

    fn push_wfs(&mut self, m: WfSlice, i: WfSlice, d: WfSlice, cap: usize) {
        for (wf, slice) in [
            (&mut self.m_wf, m),
            (&mut self.i_wf, i),
            (&mut self.d_wf, d),
        ] {
            if wf.len() == wf.capacity() {
                let grow = wf.capacity().saturating_mul(2).max(64).min(cap);
                wf.reserve_exact(grow.saturating_sub(wf.len()));
            }
            wf.push(slice);
        }
    }

    #[inline(always)]
    fn push_pool(&mut self, val: i32, max_pool: usize) -> Option<()> {
        let len = self.pool.len();
        if len >= max_pool {
            return None;
        }
        if len == self.pool.capacity() {
            let grow = self
                .pool
                .capacity()
                .saturating_mul(2)
                .max(256)
                .min(max_pool);
            self.pool.reserve_exact(grow - len);
        }
        self.pool.push(val);
        Some(())
    }

    #[inline(always)]
    fn extend_pool(&mut self, vals: &[i32], max_pool: usize) -> Option<u32> {
        let off = self.pool.len();
        let needed = off.checked_add(vals.len())?;
        if needed > max_pool {
            return None;
        }
        if needed > self.pool.capacity() {
            let grow = self
                .pool
                .capacity()
                .saturating_mul(2)
                .max(needed)
                .max(256)
                .min(max_pool);
            self.pool.reserve_exact(grow - off);
        }
        self.pool.extend_from_slice(vals);
        Some(off as u32)
    }
}

/// Stack buffer size for disjoint wavefront construction before appending to `WfaTables::pool`.
const STACK_SPAN: usize = 512;

/// Reusable wavefront buffers for exact WFA alignment.
#[derive(Debug, Default)]
pub(in crate::align) struct WfaWorkspace {
    folded: Vec<u8>,
    tables: WfaTables,
}

impl WfaWorkspace {
    /// Upper bound on bytes held for sequences up to `max_side` bases, `max_pen` levels and
    /// `max_pool` wavefront entries.
    pub(in crate::align) fn budget_bytes(max_side: usize, max_pen: i32, max_pool: usize) -> usize {
        2 * max_side
            + max_pool * size_of::<i32>()
            + 3 * (max_pen as usize + 1) * size_of::<WfSlice>()
    }

    /// Frees all held buffers so a new window starts within its memory budget.
    pub(in crate::align) fn reset(&mut self) {
        *self = Self::default();
    }

    #[cfg(test)]
    pub(in crate::align) fn held_bytes(&self) -> usize {
        let t = &self.tables;
        self.folded.capacity()
            + t.pool.capacity() * size_of::<i32>()
            + (t.m_wf.capacity() + t.i_wf.capacity() + t.d_wf.capacity()) * size_of::<WfSlice>()
    }
}

/// Scaled positive penalties: `2 * score = match_score * (m + n) - scale * penalty`.
#[derive(Clone, Copy)]
struct GlobalPenalties {
    match_score: i64,
    scale: i64,
    mismatch: i32,
    gap_open: i32,
    gap_extend: i32,
    gap_first: i32,
}

impl GlobalPenalties {
    fn from_config(c: AlignmentConfig) -> Option<Self> {
        let m = i64::from(c.match_score);
        let raw_x = 2i64.checked_mul(m.checked_sub(i64::from(c.mismatch_score))?)?;
        let raw_o = (-2i64).checked_mul(i64::from(c.gap_open_score))?;
        let raw_e = m.checked_sub(2i64.checked_mul(i64::from(c.gap_extend_score))?)?;
        if raw_x <= 0 || raw_o < 0 || raw_e <= 0 {
            return None;
        }
        let scale = gcd(raw_x, gcd(raw_o, raw_e));
        let (mismatch, gap_open, gap_extend) = (
            i32::try_from(raw_x / scale).ok()?,
            i32::try_from(raw_o / scale).ok()?,
            i32::try_from(raw_e / scale).ok()?,
        );
        let gap_first = gap_open.checked_add(gap_extend)?;
        Some(Self {
            match_score: m,
            scale,
            mismatch,
            gap_open,
            gap_extend,
            gap_first,
        })
    }

    fn score(self, m: usize, n: usize, penalty: i32) -> Result<i32, AlignmentError> {
        let d = (|| {
            let b = self.match_score.checked_mul(m as i64 + n as i64)?;
            b.checked_sub(self.scale.checked_mul(i64::from(penalty))?)
        })()
        .ok_or(AlignmentError::LengthOverflow)?;
        debug_assert_eq!(d % 2, 0);
        i32::try_from(d / 2).map_err(|_| AlignmentError::LengthOverflow)
    }
}

fn gcd(mut a: i64, mut b: i64) -> i64 {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a.max(1)
}

#[inline(always)]
fn fold_base_scalar<const COMPLEMENT: bool>(b: u8, unknown: u8) -> u8 {
    match b & !0x20 {
        b'A' => {
            if COMPLEMENT {
                4
            } else {
                1
            }
        }
        b'C' => {
            if COMPLEMENT {
                3
            } else {
                2
            }
        }
        b'G' => {
            if COMPLEMENT {
                2
            } else {
                3
            }
        }
        b'T' => {
            if COMPLEMENT {
                1
            } else {
                4
            }
        }
        b'U' if COMPLEMENT => 1,
        _ => unknown,
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
pub(super) fn expected_bases() -> std::arch::x86_64::__m256i {
    use std::arch::x86_64::*;
    // Low nibbles of uppercase A(0x41), C(0x43), T(0x54), G(0x47) are distinct (1, 3, 4, 7).
    // `upper = b & 0xDF` clears bit 5, so 0xFF can never match; high-bit bytes (bit 7 = 1)
    // zero out under `pshufb`, which also never equals a high-bit `upper`.
    const XX: i8 = -1;
    _mm256_setr_epi8(
        XX, b'A' as i8, XX, b'C' as i8, b'T' as i8, XX, XX, b'G' as i8, XX, XX, XX, XX, XX, XX, XX,
        XX, XX, b'A' as i8, XX, b'C' as i8, b'T' as i8, XX, XX, b'G' as i8, XX, XX, XX, XX, XX, XX,
        XX, XX,
    )
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn fold_slice_avx2<const REVERSE: bool, const COMPLEMENT: bool>(
    src: &[u8],
    dst: *mut u8,
    unknown: u8,
) {
    use std::arch::x86_64::*;
    let len = src.len();
    let sp = src.as_ptr();
    let mut i = 0usize;
    if len >= 32 {
        let v_upper_mask = _mm256_set1_epi8(!0x20u8 as i8);
        let v_unknown = _mm256_set1_epi8(unknown as i8);
        let v_expect_lut = if COMPLEMENT {
            const XX: i8 = -1;
            _mm256_setr_epi8(
                XX, b'A' as i8, XX, b'C' as i8, b'T' as i8, b'U' as i8, XX, b'G' as i8, XX, XX, XX,
                XX, XX, XX, XX, XX, XX, b'A' as i8, XX, b'C' as i8, b'T' as i8, b'U' as i8, XX,
                b'G' as i8, XX, XX, XX, XX, XX, XX, XX, XX,
            )
        } else {
            expected_bases()
        };
        let v_code_lut = if COMPLEMENT {
            _mm256_setr_epi8(
                0, 4, 0, 3, 1, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 4, 0, 3, 1, 1, 0, 2, 0, 0, 0, 0,
                0, 0, 0, 0,
            )
        } else {
            _mm256_setr_epi8(
                0, 1, 0, 2, 4, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 2, 4, 0, 0, 3, 0, 0, 0, 0,
                0, 0, 0, 0,
            )
        };
        while i + 32 <= len {
            // SAFETY: `i + 32 <= len == src.len()` and caller guarantees `dst` has `len` writable bytes.
            let v = unsafe { _mm256_loadu_si256(sp.add(i).cast()) };
            let upper = _mm256_and_si256(v, v_upper_mask);
            let expected = _mm256_shuffle_epi8(v_expect_lut, upper);
            let is_valid = _mm256_cmpeq_epi8(upper, expected);
            let code = _mm256_shuffle_epi8(v_code_lut, upper);
            let out = _mm256_blendv_epi8(v_unknown, code, is_valid);
            let (at, out) = if REVERSE {
                (len - i - 32, super::reverse_block(out))
            } else {
                (i, out)
            };
            unsafe { _mm256_storeu_si256(dst.add(at).cast(), out) };
            i += 32;
        }
    }
    while i < len {
        let at = if REVERSE { len - i - 1 } else { i };
        // SAFETY: `i < len` and `dst` has `len` writable bytes.
        unsafe { *dst.add(at) = fold_base_scalar::<COMPLEMENT>(*sp.add(i), unknown) };
        i += 1;
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn fold_pair_avx2<const REV_QUERY: bool, const REV_CONTIG: bool>(
    query: &[u8],
    contig: &[u8],
    output: &mut Vec<u8>,
) {
    let qlen = query.len();
    let total = qlen + contig.len();
    debug_assert!(output.capacity() >= total);
    let dst = output.as_mut_ptr();
    // SAFETY: `output` has capacity >= `qlen + contig.len()`; both ranges are disjoint and cover `0..total`.
    unsafe {
        fold_slice_avx2::<REV_QUERY, false>(query, dst, QUERY_UNKNOWN);
        fold_slice_avx2::<REV_CONTIG, false>(contig, dst.add(qlen), CONTIG_UNKNOWN);
        output.set_len(total);
    }
}

/// Folds `query` forward and `contig` complemented in forward order (for reverse-strand DP).
pub(super) fn fold_complement(query: &[u8], contig: &[u8], output: &mut Vec<u8>, use_avx2: bool) {
    output.clear();
    let total = query.len() + contig.len();
    if total > output.capacity() {
        output.reserve_exact(total);
    }
    #[cfg(target_arch = "x86_64")]
    if use_avx2 {
        let dst = output.as_mut_ptr();
        // SAFETY: `use_avx2` verified AVX2 and `output` has capacity >= `total`.
        unsafe {
            fold_slice_avx2::<false, false>(query, dst, QUERY_UNKNOWN);
            fold_slice_avx2::<false, true>(contig, dst.add(query.len()), CONTIG_UNKNOWN);
            output.set_len(total);
        }
        return;
    }
    #[cfg(not(target_arch = "x86_64"))]
    let _ = use_avx2;
    output.extend(
        query
            .iter()
            .map(|&b| fold_base_scalar::<false>(b, QUERY_UNKNOWN)),
    );
    output.extend(
        contig
            .iter()
            .map(|&b| fold_base_scalar::<true>(b, CONTIG_UNKNOWN)),
    );
}

fn fold_pair(query: &[u8], contig: &[u8], output: &mut Vec<u8>, use_avx2: bool) {
    fold_ordered::<false, false>(query, contig, output, use_avx2);
}

pub(super) fn fold_ordered<const REV_QUERY: bool, const REV_CONTIG: bool>(
    query: &[u8],
    contig: &[u8],
    output: &mut Vec<u8>,
    use_avx2: bool,
) {
    output.clear();
    let total = query.len() + contig.len();
    if total > output.capacity() {
        output.reserve_exact(total);
    }
    #[cfg(target_arch = "x86_64")]
    if use_avx2 {
        // SAFETY: `use_avx2` verified AVX2 support at runtime.
        unsafe { fold_pair_avx2::<REV_QUERY, REV_CONTIG>(query, contig, output) };
        return;
    }
    #[cfg(not(target_arch = "x86_64"))]
    let _ = use_avx2;
    let q_bases = query
        .iter()
        .map(|&b| fold_base_scalar::<false>(b, QUERY_UNKNOWN));
    if REV_QUERY {
        output.extend(q_bases.rev());
    } else {
        output.extend(q_bases);
    }
    let c_bases = contig
        .iter()
        .map(|&b| fold_base_scalar::<false>(b, CONTIG_UNKNOWN));
    if REV_CONTIG {
        output.extend(c_bases.rev());
    } else {
        output.extend(c_bases);
    }
}

#[inline(always)]
fn extend_lcp_scalar(fq: &[u8], fc: &[u8], qi: usize, ci: usize) -> usize {
    let limit = (fq.len() - qi).min(fc.len() - ci);
    let a = &fq[qi..qi + limit];
    let b = &fc[ci..ci + limit];
    let mut i = 0usize;
    while i + 8 <= limit {
        let diff = u64::from_ne_bytes(a[i..i + 8].try_into().unwrap())
            ^ u64::from_ne_bytes(b[i..i + 8].try_into().unwrap());
        if diff != 0 {
            #[cfg(target_endian = "little")]
            return i + (diff.trailing_zeros() >> 3) as usize;
            #[cfg(target_endian = "big")]
            return i + (diff.leading_zeros() >> 3) as usize;
        }
        i += 8;
    }
    while i < limit && a[i] == b[i] {
        i += 1;
    }
    i
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
unsafe fn extend_lcp_with_avx2(fq: &[u8], fc: &[u8], qi: usize, ci: usize) -> usize {
    use std::arch::x86_64::*;
    let limit = (fq.len() - qi).min(fc.len() - ci);
    let a = &fq[qi..qi + limit];
    let b = &fc[ci..ci + limit];
    let ap = a.as_ptr();
    let bp = b.as_ptr();
    let mut i = 0usize;
    if limit >= 8 {
        // SAFETY: `limit >= 8` guarantees 8 readable bytes at `ap` and `bp`.
        let diff = unsafe {
            std::ptr::read_unaligned(ap.cast::<u64>()) ^ std::ptr::read_unaligned(bp.cast::<u64>())
        };
        if diff != 0 {
            return (diff.trailing_zeros() >> 3) as usize;
        }
        i = 8;
        while i + 32 <= limit {
            // SAFETY: `i + 32 <= limit == a.len() == b.len()`.
            let va = unsafe { _mm256_loadu_si256(ap.add(i).cast()) };
            let vb = unsafe { _mm256_loadu_si256(bp.add(i).cast()) };
            let eq = _mm256_movemask_epi8(_mm256_cmpeq_epi8(va, vb)) as u32;
            if eq != u32::MAX {
                return i + (!eq).trailing_zeros() as usize;
            }
            i += 32;
        }
        while i + 8 <= limit {
            // SAFETY: `i + 8 <= limit == a.len() == b.len()`.
            let diff = unsafe {
                std::ptr::read_unaligned(ap.add(i).cast::<u64>())
                    ^ std::ptr::read_unaligned(bp.add(i).cast::<u64>())
            };
            if diff != 0 {
                return i + (diff.trailing_zeros() >> 3) as usize;
            }
            i += 8;
        }
    }
    while i < limit {
        // SAFETY: `i < limit == a.len() == b.len()`.
        if unsafe { *ap.add(i) != *bp.add(i) } {
            break;
        }
        i += 1;
    }
    i
}

/// Loads 8 consecutive diagonals `k..k + 8` from `wf`, filling out-of-slice lanes with `UNSET`.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
unsafe fn load_wf_8(wf: WfSlice, pool: &[i32], k: i32) -> std::arch::x86_64::__m256i {
    use std::arch::x86_64::*;
    if wf.0 <= wf.1 {
        if k >= wf.0 && k + 7 <= wf.1 {
            let off = wf.2 as usize + (k - wf.0) as usize;
            // SAFETY: `k >= wf.0` and `k + 7 <= wf.1` guarantee all 8 elements lie in `wf`'s slice.
            return unsafe { _mm256_loadu_si256(pool.as_ptr().add(off).cast()) };
        }
        if k + 7 >= wf.0 && k <= wf.1 {
            let mut tmp = [UNSET; 8];
            let lo = k.max(wf.0);
            let hi = (k + 7).min(wf.1);
            let dst_off = (lo - k) as usize;
            let src_off = wf.2 as usize + (lo - wf.0) as usize;
            let count = (hi - lo + 1) as usize;
            tmp[dst_off..dst_off + count].copy_from_slice(&pool[src_off..src_off + count]);
            // SAFETY: `tmp` has 8 initialized `i32` elements.
            return unsafe { _mm256_loadu_si256(tmp.as_ptr().cast()) };
        }
    }
    _mm256_set1_epi32(UNSET)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[allow(clippy::too_many_arguments)]
unsafe fn fill_gap_avx2(
    pool: &[i32],
    from_m: WfSlice,
    from_g: WfSlice,
    m: i32,
    n: i32,
    lo: i32,
    hi: i32,
    ins: bool,
    buf: &mut [i32],
) -> (usize, usize) {
    use std::arch::x86_64::*;
    let shift = if ins { -1 } else { 1 };
    let span_len = (hi - lo + 1) as usize;
    let v_unset = _mm256_set1_epi32(UNSET);
    let v_m = _mm256_set1_epi32(m);
    let v_n = _mm256_set1_epi32(n);
    let v_one = _mm256_set1_epi32(1);
    let v_eight = _mm256_set1_epi32(8);
    let mut k_vec = _mm256_add_epi32(
        _mm256_set1_epi32(lo),
        _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7),
    );
    let (mut first_idx, mut last_idx) = (usize::MAX, 0usize);
    let mut idx = 0usize;
    let mut k = lo;
    let buf_ptr = buf.as_mut_ptr();
    while idx + 8 <= span_len {
        let pk = k - shift;
        // SAFETY: `load_wf_8` checks slice bounds against `pool`.
        let vm = unsafe { load_wf_8(from_m, pool, pk) };
        let vg = unsafe { load_wf_8(from_g, pool, pk) };
        let best = if ins {
            let lim = _mm256_add_epi32(v_m, k_vec);
            let vm_ok =
                _mm256_andnot_si256(_mm256_cmpgt_epi32(vm, lim), _mm256_cmpgt_epi32(vm, v_unset));
            let vg_ok =
                _mm256_andnot_si256(_mm256_cmpgt_epi32(vg, lim), _mm256_cmpgt_epi32(vg, v_unset));
            let vm_f = _mm256_blendv_epi8(v_unset, vm, vm_ok);
            let vg_f = _mm256_blendv_epi8(v_unset, vg, vg_ok);
            _mm256_max_epi32(vm_f, vg_f)
        } else {
            let vm_ok =
                _mm256_and_si256(_mm256_cmpgt_epi32(vm, v_unset), _mm256_cmpgt_epi32(v_n, vm));
            let vg_ok =
                _mm256_and_si256(_mm256_cmpgt_epi32(vg, v_unset), _mm256_cmpgt_epi32(v_n, vg));
            let vm_f = _mm256_blendv_epi8(v_unset, _mm256_add_epi32(vm, v_one), vm_ok);
            let vg_f = _mm256_blendv_epi8(v_unset, _mm256_add_epi32(vg, v_one), vg_ok);
            _mm256_max_epi32(vm_f, vg_f)
        };
        // SAFETY: `idx + 8 <= span_len == buf.len()`.
        unsafe { _mm256_storeu_si256(buf_ptr.add(idx).cast(), best) };
        let mask =
            _mm256_movemask_ps(_mm256_castsi256_ps(_mm256_cmpgt_epi32(best, v_unset))) as u32;
        if mask != 0 {
            if first_idx == usize::MAX {
                first_idx = idx + mask.trailing_zeros() as usize;
            }
            last_idx = idx + (31 - mask.leading_zeros()) as usize;
        }
        idx += 8;
        k += 8;
        k_vec = _mm256_add_epi32(k_vec, v_eight);
    }
    while idx < span_len {
        let pk = k - shift;
        let mut best = UNSET;
        let vm = from_m.get(pool, pk);
        if vm != UNSET && ((ins && vm - k <= m) || (!ins && vm < n)) {
            best = vm + i32::from(!ins);
        }
        let vg = from_g.get(pool, pk);
        if vg != UNSET && ((ins && vg - k <= m) || (!ins && vg < n)) {
            best = best.max(vg + i32::from(!ins));
        }
        if best != UNSET {
            buf[idx] = best;
            if first_idx == usize::MAX {
                first_idx = idx;
            }
            last_idx = idx;
        }
        idx += 1;
        k += 1;
    }
    (first_idx, last_idx)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[allow(clippy::too_many_arguments)]
unsafe fn fill_match_avx2(
    pool: &[i32],
    fq: &[u8],
    fc: &[u8],
    from_sub: WfSlice,
    from_i: WfSlice,
    from_d: WfSlice,
    lo: i32,
    hi: i32,
    buf: &mut [i32],
) -> (usize, usize, bool) {
    use std::arch::x86_64::*;
    let (m, n) = (fq.len() as i32, fc.len() as i32);
    let target_k = n - m;
    let span_len = (hi - lo + 1) as usize;
    let v_unset = _mm256_set1_epi32(UNSET);
    let v_m = _mm256_set1_epi32(m);
    let v_n = _mm256_set1_epi32(n);
    let v_one = _mm256_set1_epi32(1);
    let v_eight = _mm256_set1_epi32(8);
    let mut k_vec = _mm256_add_epi32(
        _mm256_set1_epi32(lo),
        _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7),
    );
    let (mut first_idx, mut last_idx) = (usize::MAX, 0usize);
    let mut idx = 0usize;
    let mut k = lo;
    while idx + 8 <= span_len {
        // SAFETY: `load_wf_8` checks slice bounds against `pool`.
        let vs = unsafe { load_wf_8(from_sub, pool, k) };
        let lim = _mm256_min_epi32(v_n, _mm256_add_epi32(v_m, k_vec));
        let sub_ok = _mm256_and_si256(_mm256_cmpgt_epi32(vs, v_unset), _mm256_cmpgt_epi32(lim, vs));
        let sub = _mm256_blendv_epi8(v_unset, _mm256_add_epi32(vs, v_one), sub_ok);
        let vd = unsafe { load_wf_8(from_d, pool, k) };
        let vi = unsafe { load_wf_8(from_i, pool, k) };
        let raw = _mm256_max_epi32(_mm256_max_epi32(sub, vd), vi);
        let mut mask =
            _mm256_movemask_ps(_mm256_castsi256_ps(_mm256_cmpgt_epi32(raw, v_unset))) as u32;
        if mask != 0 {
            let mut lanes = [UNSET; 8];
            // SAFETY: `lanes` has 8 `i32` slots.
            unsafe { _mm256_storeu_si256(lanes.as_mut_ptr().cast(), raw) };
            while mask != 0 {
                let lane = mask.trailing_zeros() as usize;
                mask &= mask - 1;
                let r = lanes[lane];
                let kl = k + lane as i32;
                let j = r + unsafe { extend_lcp_with_avx2(fq, fc, (r - kl) as usize, r as usize) }
                    as i32;
                let pos = idx + lane;
                buf[pos] = j;
                if first_idx == usize::MAX {
                    first_idx = pos;
                }
                last_idx = pos;
                if kl == target_k && j == n {
                    return (first_idx, last_idx, true);
                }
            }
        }
        idx += 8;
        k += 8;
        k_vec = _mm256_add_epi32(k_vec, v_eight);
    }
    while idx < span_len {
        let vs = from_sub.get(pool, k);
        let sub = if vs != UNSET && vs < n && vs + 1 - k <= m {
            vs + 1
        } else {
            UNSET
        };
        let raw = sub.max(from_d.get(pool, k)).max(from_i.get(pool, k));
        if raw != UNSET {
            let j = raw
                + unsafe { extend_lcp_with_avx2(fq, fc, (raw - k) as usize, raw as usize) } as i32;
            buf[idx] = j;
            if first_idx == usize::MAX {
                first_idx = idx;
            }
            last_idx = idx;
            if k == target_k && j == n {
                return (first_idx, last_idx, true);
            }
        }
        idx += 1;
        k += 1;
    }
    (first_idx, last_idx, false)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[allow(clippy::too_many_arguments)]
unsafe fn fill_local_gap_avx2(
    pool: &[i32],
    from_m: WfSlice,
    from_g: WfSlice,
    m: i32,
    n: i32,
    min_i: i32,
    lo: i32,
    hi: i32,
    ins: bool,
    buf: &mut [i32],
) -> (usize, usize) {
    use std::arch::x86_64::*;
    let shift = if ins { -1 } else { 1 };
    let span_len = (hi - lo + 1) as usize;
    let v_unset = _mm256_set1_epi32(UNSET);
    let v_m = _mm256_set1_epi32(m);
    let v_n = _mm256_set1_epi32(n);
    let v_min_m1 = _mm256_set1_epi32(min_i - 1);
    let v_add = _mm256_set1_epi32(i32::from(ins));
    let v_eight = _mm256_set1_epi32(8);
    let mut k_vec = _mm256_add_epi32(
        _mm256_set1_epi32(lo),
        _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7),
    );
    let (mut first_idx, mut last_idx) = (usize::MAX, 0usize);
    let mut idx = 0usize;
    let mut k = lo;
    let buf_ptr = buf.as_mut_ptr();
    while idx + 8 <= span_len {
        let pk = k - shift;
        let i_max = _mm256_min_epi32(v_m, _mm256_sub_epi32(v_n, k_vec));
        // SAFETY: `load_wf_8` checks slice bounds against `pool`.
        let vm = unsafe { load_wf_8(from_m, pool, pk) };
        let vg = unsafe { load_wf_8(from_g, pool, pk) };
        let next_m = _mm256_add_epi32(vm, v_add);
        let ok_m = _mm256_andnot_si256(
            _mm256_cmpgt_epi32(next_m, i_max),
            _mm256_and_si256(
                _mm256_cmpgt_epi32(vm, v_unset),
                _mm256_cmpgt_epi32(next_m, v_min_m1),
            ),
        );
        let cand_m = _mm256_blendv_epi8(v_unset, next_m, ok_m);
        let next_g = _mm256_add_epi32(vg, v_add);
        let ok_g = _mm256_andnot_si256(
            _mm256_cmpgt_epi32(next_g, i_max),
            _mm256_and_si256(
                _mm256_cmpgt_epi32(vg, v_unset),
                _mm256_cmpgt_epi32(next_g, v_min_m1),
            ),
        );
        let cand_g = _mm256_blendv_epi8(v_unset, next_g, ok_g);
        let best = _mm256_max_epi32(cand_m, cand_g);
        // SAFETY: `idx + 8 <= span_len == buf.len()`.
        unsafe { _mm256_storeu_si256(buf_ptr.add(idx).cast(), best) };
        let mask =
            _mm256_movemask_ps(_mm256_castsi256_ps(_mm256_cmpgt_epi32(best, v_unset))) as u32;
        if mask != 0 {
            if first_idx == usize::MAX {
                first_idx = idx + mask.trailing_zeros() as usize;
            }
            last_idx = idx + (31 - mask.leading_zeros()) as usize;
        }
        idx += 8;
        k += 8;
        k_vec = _mm256_add_epi32(k_vec, v_eight);
    }
    while idx < span_len {
        let pk = k - shift;
        let i_max = m.min(n - k);
        let mut best = UNSET;
        let vm = from_m.get(pool, pk);
        if vm != UNSET {
            let next = vm + i32::from(ins);
            if next >= min_i && next <= i_max {
                best = next;
            }
        }
        let vg = from_g.get(pool, pk);
        if vg != UNSET {
            let next = vg + i32::from(ins);
            if next >= min_i && next <= i_max && next > best {
                best = next;
            }
        }
        if best != UNSET {
            buf[idx] = best;
            if first_idx == usize::MAX {
                first_idx = idx;
            }
            last_idx = idx;
        }
        idx += 1;
        k += 1;
    }
    (first_idx, last_idx)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[allow(clippy::too_many_arguments)]
unsafe fn fill_local_match_avx2(
    pool: &[i32],
    fq: &[u8],
    fc: &[u8],
    sm: i32,
    s: i32,
    min_i: i32,
    start_row: Option<i32>,
    from_sub: WfSlice,
    from_i: WfSlice,
    from_d: WfSlice,
    lo: i32,
    hi: i32,
    buf: &mut [i32],
    best: &mut LocalBest,
) -> (usize, usize) {
    use std::arch::x86_64::*;
    let (m, n) = (fq.len() as i32, fc.len() as i32);
    let span_len = (hi - lo + 1) as usize;
    let v_unset = _mm256_set1_epi32(UNSET);
    let v_m = _mm256_set1_epi32(m);
    let v_n = _mm256_set1_epi32(n);
    let v_one = _mm256_set1_epi32(1);
    let v_min_m1 = _mm256_set1_epi32(min_i - 1);
    let v_eight = _mm256_set1_epi32(8);
    let mut k_vec = _mm256_add_epi32(
        _mm256_set1_epi32(lo),
        _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7),
    );
    let (mut first_idx, mut last_idx) = (usize::MAX, 0usize);
    let mut idx = 0usize;
    let mut k = lo;
    while idx + 8 <= span_len {
        let i_max = _mm256_min_epi32(v_m, _mm256_sub_epi32(v_n, k_vec));
        // SAFETY: `load_wf_8` checks slice bounds against `pool`.
        let vs = unsafe { load_wf_8(from_sub, pool, k) };
        let vs1 = _mm256_add_epi32(vs, v_one);
        let sub_ok = _mm256_and_si256(
            _mm256_cmpgt_epi32(vs, v_unset),
            _mm256_and_si256(
                _mm256_cmpgt_epi32(vs1, v_min_m1),
                _mm256_cmpgt_epi32(i_max, vs),
            ),
        );
        let sub = _mm256_blendv_epi8(v_unset, vs1, sub_ok);
        let vd = unsafe { load_wf_8(from_d, pool, k) };
        let vi = unsafe { load_wf_8(from_i, pool, k) };
        let raw = _mm256_max_epi32(_mm256_max_epi32(sub, vd), vi);
        let raw_mask =
            _mm256_movemask_ps(_mm256_castsi256_ps(_mm256_cmpgt_epi32(raw, v_unset))) as u32;
        let fresh_mask = if let Some(i_start) = start_row {
            let col0 = i_start + k;
            if col0 >= 0 && col0 + 8 <= n {
                let qv = _mm_set1_epi8(fq[i_start as usize] as i8);
                // SAFETY: `0 <= col0` and `col0 + 8 <= n == fc.len()`.
                let cv = unsafe { _mm_loadl_epi64(fc.as_ptr().add(col0 as usize).cast()) };
                (_mm_movemask_epi8(_mm_cmpeq_epi8(qv, cv)) as u32) & 0xFF
            } else {
                let q_byte = fq[i_start as usize];
                let mut fm = 0u32;
                for lane in 0..8i32 {
                    let col = col0 + lane;
                    if col >= 0 && col < n && fc[col as usize] == q_byte {
                        fm |= 1u32 << lane;
                    }
                }
                fm
            }
        } else {
            0
        };
        let mut active = raw_mask | fresh_mask;
        if active != 0 {
            let mut lanes = [UNSET; 8];
            if raw_mask != 0 {
                // SAFETY: `lanes` has 8 `i32` slots.
                unsafe { _mm256_storeu_si256(lanes.as_mut_ptr().cast(), raw) };
            }
            while active != 0 {
                let lane = active.trailing_zeros() as usize;
                active &= active - 1;
                let kl = k + lane as i32;
                let r = lanes[lane];
                let i_end = if r != UNSET {
                    r + unsafe { extend_lcp_with_avx2(fq, fc, r as usize, (r + kl) as usize) }
                        as i32
                } else {
                    let i_start = start_row.unwrap();
                    i_start
                        + 1
                        + unsafe {
                            extend_lcp_with_avx2(
                                fq,
                                fc,
                                i_start as usize + 1,
                                (i_start + kl) as usize + 1,
                            )
                        } as i32
                };
                let pos = idx + lane;
                buf[pos] = i_end;
                if first_idx == usize::MAX {
                    first_idx = pos;
                }
                last_idx = pos;
                let score = sm * i_end - s;
                best.consider(score, i_end, i_end + kl, s, kl);
            }
        }
        idx += 8;
        k += 8;
        k_vec = _mm256_add_epi32(k_vec, v_eight);
    }
    while idx < span_len {
        let i_max = m.min(n - k);
        let vs = from_sub.get(pool, k);
        let sub = if vs != UNSET && vs + 1 >= min_i && vs < i_max {
            vs + 1
        } else {
            UNSET
        };
        let raw = sub.max(from_d.get(pool, k)).max(from_i.get(pool, k));
        let i_end = if raw != UNSET {
            raw + unsafe { extend_lcp_with_avx2(fq, fc, raw as usize, (raw + k) as usize) } as i32
        } else if let Some(i_start) = start_row
            && i_start >= (-k).max(0)
            && i_start < i_max
            && fq[i_start as usize] == fc[(i_start + k) as usize]
        {
            i_start
                + 1
                + unsafe {
                    extend_lcp_with_avx2(fq, fc, i_start as usize + 1, (i_start + k) as usize + 1)
                } as i32
        } else {
            UNSET
        };
        if i_end != UNSET {
            buf[idx] = i_end;
            if first_idx == usize::MAX {
                first_idx = idx;
            }
            last_idx = idx;
            let score = sm * i_end - s;
            best.consider(score, i_end, i_end + k, s, k);
        }
        idx += 1;
        k += 1;
    }
    (first_idx, last_idx)
}

#[inline(always)]
fn push_run_rev(runs: &mut Vec<EditRun>, operation: EditOperation, length: u32) {
    push_run_len(runs, operation, u64::from(length));
}

fn diagonal_span(slices: &[WfSlice], shift: i32, (b_lo, b_hi): (i32, i32)) -> Option<(i32, i32)> {
    let (mut lo, mut hi) = (i32::MAX, i32::MIN);
    for &WfSlice(s_lo, s_hi, _) in slices {
        if s_lo <= s_hi {
            (lo, hi) = (lo.min(s_lo + shift), hi.max(s_hi + shift));
        }
    }
    (lo, hi) = (lo.max(b_lo), hi.min(b_hi));
    (lo <= hi).then_some((lo, hi))
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
unsafe fn fill_gap_in_avx2(
    t: &mut WfaTables,
    p: GlobalPenalties,
    (m, n, max_pool): (i32, i32, usize),
    (s, ins, b): (i32, bool, (i32, i32)),
) -> Option<WfSlice> {
    let from_m = wf_at(&t.m_wf, s, p.gap_first);
    let from_g = wf_at(if ins { &t.i_wf } else { &t.d_wf }, s, p.gap_extend);
    let shift = if ins { -1 } else { 1 };
    let Some((lo, hi)) = diagonal_span(&[from_m, from_g], shift, b) else {
        return Some(WfSlice::EMPTY);
    };
    let span_len = (hi - lo + 1) as usize;
    let mut stack = [UNSET; STACK_SPAN];
    let mut heap = Vec::new();
    let buf: &mut [i32] = if span_len <= STACK_SPAN {
        &mut stack[..span_len]
    } else {
        heap.resize(span_len, UNSET);
        &mut heap
    };
    let pool = &t.pool;
    let (first_idx, last_idx) = if span_len >= AVX2_WFA_MIN_SPAN {
        // SAFETY: caller enables AVX2.
        unsafe { fill_gap_avx2(pool, from_m, from_g, m, n, lo, hi, ins, buf) }
    } else {
        fill_gap_scalar(pool, from_m, from_g, m, n, lo, hi, ins, buf)
    };
    if first_idx == usize::MAX {
        return Some(WfSlice::EMPTY);
    }
    let off = t.extend_pool(&buf[first_idx..=last_idx], max_pool)?;
    Some(WfSlice(lo + first_idx as i32, lo + last_idx as i32, off))
}

fn fill_gap_in_scalar(
    t: &mut WfaTables,
    p: GlobalPenalties,
    (m, n, max_pool): (i32, i32, usize),
    (s, ins, b): (i32, bool, (i32, i32)),
) -> Option<WfSlice> {
    let from_m = wf_at(&t.m_wf, s, p.gap_first);
    let from_g = wf_at(if ins { &t.i_wf } else { &t.d_wf }, s, p.gap_extend);
    let shift = if ins { -1 } else { 1 };
    let Some((lo, hi)) = diagonal_span(&[from_m, from_g], shift, b) else {
        return Some(WfSlice::EMPTY);
    };
    let span_len = (hi - lo + 1) as usize;
    let mut stack = [UNSET; STACK_SPAN];
    let mut heap = Vec::new();
    let buf: &mut [i32] = if span_len <= STACK_SPAN {
        &mut stack[..span_len]
    } else {
        heap.resize(span_len, UNSET);
        &mut heap
    };
    let (first_idx, last_idx) = fill_gap_scalar(&t.pool, from_m, from_g, m, n, lo, hi, ins, buf);
    if first_idx == usize::MAX {
        return Some(WfSlice::EMPTY);
    }
    let off = t.extend_pool(&buf[first_idx..=last_idx], max_pool)?;
    Some(WfSlice(lo + first_idx as i32, lo + last_idx as i32, off))
}

#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn fill_gap_scalar(
    pool: &[i32],
    from_m: WfSlice,
    from_g: WfSlice,
    m: i32,
    n: i32,
    lo: i32,
    hi: i32,
    ins: bool,
    buf: &mut [i32],
) -> (usize, usize) {
    let shift = if ins { -1 } else { 1 };
    let (mut first_idx, mut last_idx) = (usize::MAX, 0usize);
    for (idx, k) in (lo..=hi).enumerate() {
        let pk = k - shift;
        let mut best = UNSET;
        let vm = from_m.get(pool, pk);
        if vm != UNSET && ((ins && vm - k <= m) || (!ins && vm < n)) {
            best = vm + i32::from(!ins);
        }
        let vg = from_g.get(pool, pk);
        if vg != UNSET && ((ins && vg - k <= m) || (!ins && vg < n)) {
            best = best.max(vg + i32::from(!ins));
        }
        if best != UNSET {
            buf[idx] = best;
            if first_idx == usize::MAX {
                first_idx = idx;
            }
            last_idx = idx;
        }
    }
    (first_idx, last_idx)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
#[allow(clippy::too_many_arguments)]
unsafe fn fill_match_narrow_avx2(
    pool: &[i32],
    fq: &[u8],
    fc: &[u8],
    from_sub: WfSlice,
    from_i: WfSlice,
    from_d: WfSlice,
    lo: i32,
    hi: i32,
    buf: &mut [i32],
) -> (usize, usize, bool) {
    let (m, n) = (fq.len() as i32, fc.len() as i32);
    let (mut first_idx, mut last_idx, mut reached) = (usize::MAX, 0usize, false);
    for (idx, k) in (lo..=hi).enumerate() {
        let vs = from_sub.get(pool, k);
        let sub = if vs != UNSET && vs < n && vs + 1 - k <= m {
            vs + 1
        } else {
            UNSET
        };
        let raw = sub.max(from_d.get(pool, k)).max(from_i.get(pool, k));
        if raw != UNSET {
            // SAFETY: caller enables AVX2.
            let j = raw
                + unsafe { extend_lcp_with_avx2(fq, fc, (raw - k) as usize, raw as usize) } as i32;
            buf[idx] = j;
            if first_idx == usize::MAX {
                first_idx = idx;
            }
            last_idx = idx;
            if k == n - m && j == n {
                reached = true;
                break;
            }
        }
    }
    (first_idx, last_idx, reached)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
unsafe fn fill_match_in_avx2(
    t: &mut WfaTables,
    (fq, fc): (&[u8], &[u8]),
    (p, max_pool): (GlobalPenalties, usize),
    (s, from_i, from_d, b): (i32, WfSlice, WfSlice, (i32, i32)),
) -> Option<(WfSlice, bool)> {
    let from_sub = wf_at(&t.m_wf, s, p.mismatch);
    let Some((lo, hi)) = diagonal_span(&[from_sub, from_i, from_d], 0, b) else {
        return Some((WfSlice::EMPTY, false));
    };
    let span_len = (hi - lo + 1) as usize;
    let mut stack = [UNSET; STACK_SPAN];
    let mut heap = Vec::new();
    let buf: &mut [i32] = if span_len <= STACK_SPAN {
        &mut stack[..span_len]
    } else {
        heap.resize(span_len, UNSET);
        &mut heap
    };
    let pool = &t.pool;
    let (first_idx, last_idx, reached) = if span_len >= AVX2_WFA_MIN_SPAN {
        // SAFETY: caller enables AVX2.
        unsafe { fill_match_avx2(pool, fq, fc, from_sub, from_i, from_d, lo, hi, buf) }
    } else {
        // SAFETY: caller enables AVX2.
        unsafe { fill_match_narrow_avx2(pool, fq, fc, from_sub, from_i, from_d, lo, hi, buf) }
    };
    if first_idx == usize::MAX {
        return Some((WfSlice::EMPTY, false));
    }
    let off = t.extend_pool(&buf[first_idx..=last_idx], max_pool)?;
    Some((
        WfSlice(lo + first_idx as i32, lo + last_idx as i32, off),
        reached,
    ))
}

fn fill_match_in_scalar(
    t: &mut WfaTables,
    (fq, fc): (&[u8], &[u8]),
    (p, max_pool): (GlobalPenalties, usize),
    (s, from_i, from_d, b): (i32, WfSlice, WfSlice, (i32, i32)),
) -> Option<(WfSlice, bool)> {
    let from_sub = wf_at(&t.m_wf, s, p.mismatch);
    let Some((lo, hi)) = diagonal_span(&[from_sub, from_i, from_d], 0, b) else {
        return Some((WfSlice::EMPTY, false));
    };
    let span_len = (hi - lo + 1) as usize;
    let mut stack = [UNSET; STACK_SPAN];
    let mut heap = Vec::new();
    let buf: &mut [i32] = if span_len <= STACK_SPAN {
        &mut stack[..span_len]
    } else {
        heap.resize(span_len, UNSET);
        &mut heap
    };
    let (first_idx, last_idx, reached) =
        fill_match_scalar(&t.pool, fq, fc, from_sub, from_i, from_d, lo, hi, buf);
    if first_idx == usize::MAX {
        return Some((WfSlice::EMPTY, false));
    }
    let off = t.extend_pool(&buf[first_idx..=last_idx], max_pool)?;
    Some((
        WfSlice(lo + first_idx as i32, lo + last_idx as i32, off),
        reached,
    ))
}

#[allow(clippy::too_many_arguments)]
fn fill_match_scalar(
    pool: &[i32],
    fq: &[u8],
    fc: &[u8],
    from_sub: WfSlice,
    from_i: WfSlice,
    from_d: WfSlice,
    lo: i32,
    hi: i32,
    buf: &mut [i32],
) -> (usize, usize, bool) {
    let (m, n) = (fq.len() as i32, fc.len() as i32);
    let (mut first_idx, mut last_idx, mut reached) = (usize::MAX, 0usize, false);
    for (idx, k) in (lo..=hi).enumerate() {
        let vs = from_sub.get(pool, k);
        let sub = if vs != UNSET && vs < n && vs + 1 - k <= m {
            vs + 1
        } else {
            UNSET
        };
        let raw = sub.max(from_d.get(pool, k)).max(from_i.get(pool, k));
        if raw != UNSET {
            let j = raw + extend_lcp_scalar(fq, fc, (raw - k) as usize, raw as usize) as i32;
            buf[idx] = j;
            if first_idx == usize::MAX {
                first_idx = idx;
            }
            last_idx = idx;
            if k == n - m && j == n {
                reached = true;
                break;
            }
        }
    }
    (first_idx, last_idx, reached)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn expand_global_avx2(
    t: &mut WfaTables,
    fq: &[u8],
    fc: &[u8],
    p: GlobalPenalties,
    max_pen: i32,
    max_pool: usize,
) -> Option<i32> {
    let (m, n) = (fq.len() as i32, fc.len() as i32);
    let target_k = n - m;
    t.clear();
    // SAFETY: caller enables AVX2.
    let j0 = unsafe { extend_lcp_with_avx2(fq, fc, 0, 0) } as i32;
    if target_k == 0 && j0 == n {
        return Some(0);
    }
    let wf_cap = max_pen as usize + 1;
    if max_pen <= 0 {
        return None;
    }
    t.push_pool(j0, max_pool)?;
    t.push_wfs(WfSlice(0, 0, 0), WfSlice::EMPTY, WfSlice::EMPTY, wf_cap);
    for s in 1..=max_pen {
        let dist = (max_pen - s) / p.gap_extend;
        let b = ((target_k - dist).max(-m), (target_k + dist).min(n));
        // SAFETY: caller enables AVX2.
        let i_s = unsafe { fill_gap_in_avx2(t, p, (m, n, max_pool), (s, true, b)) }?;
        let d_s = unsafe { fill_gap_in_avx2(t, p, (m, n, max_pool), (s, false, b)) }?;
        let (m_s, reached) =
            unsafe { fill_match_in_avx2(t, (fq, fc), (p, max_pool), (s, i_s, d_s, b)) }?;
        t.push_wfs(m_s, i_s, d_s, wf_cap);
        if reached {
            return Some(s);
        }
    }
    None
}

fn expand_global_scalar(
    t: &mut WfaTables,
    fq: &[u8],
    fc: &[u8],
    p: GlobalPenalties,
    max_pen: i32,
    max_pool: usize,
) -> Option<i32> {
    let (m, n) = (fq.len() as i32, fc.len() as i32);
    let target_k = n - m;
    t.clear();
    let j0 = extend_lcp_scalar(fq, fc, 0, 0) as i32;
    if target_k == 0 && j0 == n {
        return Some(0);
    }
    let wf_cap = max_pen as usize + 1;
    if max_pen <= 0 {
        return None;
    }
    t.push_pool(j0, max_pool)?;
    t.push_wfs(WfSlice(0, 0, 0), WfSlice::EMPTY, WfSlice::EMPTY, wf_cap);
    for s in 1..=max_pen {
        let dist = (max_pen - s) / p.gap_extend;
        let b = ((target_k - dist).max(-m), (target_k + dist).min(n));
        let i_s = fill_gap_in_scalar(t, p, (m, n, max_pool), (s, true, b))?;
        let d_s = fill_gap_in_scalar(t, p, (m, n, max_pool), (s, false, b))?;
        let (m_s, reached) = fill_match_in_scalar(t, (fq, fc), (p, max_pool), (s, i_s, d_s, b))?;
        t.push_wfs(m_s, i_s, d_s, wf_cap);
        if reached {
            return Some(s);
        }
    }
    None
}

/// Computes the exact fixed-end global affine alignment of `query` and `contig` (matching
/// `affine_path` with `PathEnd::Corner`), or `Ok(None)` when the optimal penalty or wavefront
/// storage exceeds `max_penalty` or `max_pool_cells`.
pub(in crate::align) fn wfa_global(
    workspace: &mut WfaWorkspace,
    query: &[u8],
    contig: &[u8],
    config: AlignmentConfig,
    max_penalty: i32,
    max_pool_cells: usize,
) -> Result<Option<AffinePath>, AlignmentError> {
    let limits = (max_penalty, max_pool_cells);
    global_path::<false, false>(workspace, query, contig, config, limits)
}

/// Only split probes may take an arbitrary optimal traceback. A separate certificate must
/// bound all competitors and reconstruct the canonical traceback before accepting one.
fn global_path<const PROPOSAL: bool, const CLEAN: bool>(
    workspace: &mut WfaWorkspace,
    query: &[u8],
    contig: &[u8],
    config: AlignmentConfig,
    (max_penalty, max_pool_cells): (i32, usize),
) -> Result<Option<AffinePath>, AlignmentError> {
    config.validate()?;
    let (m, n) = (query.len(), contig.len());
    if m == 0 && n == 0 {
        return Ok(Some(AffinePath::new(Vec::new(), 0, 0, 0)));
    }
    if m == 0 || n == 0 {
        let (operation, bases) = if m == 0 {
            (EditOperation::Deletion, n)
        } else {
            (EditOperation::Insertion, m)
        };
        let ext = config
            .gap_extend_score
            .saturating_mul(i32::try_from(bases).unwrap_or(i32::MAX));
        let chunks = (bases as u64).div_ceil(u64::from(MAX_RUN_LENGTH)) as usize;
        let mut runs = Vec::with_capacity(chunks);
        push_run_len(&mut runs, operation, bases as u64);
        return Ok(Some(AffinePath::new(
            runs,
            config.gap_open_score.saturating_add(ext),
            m,
            n,
        )));
    }
    let Some(p) = ((0..=MAX_WFA_PENALTY).contains(&max_penalty) && max_pool_cells > 0)
        .then(|| GlobalPenalties::from_config(config))
        .flatten()
    else {
        return Ok(None);
    };
    if m > MAX_WFA_LEN || n > MAX_WFA_LEN {
        return Ok(None);
    }
    let (m_i32, n_i32) = (m as i32, n as i32);
    let diff = m.abs_diff(n) as i64;
    if diff > 0 && i64::from(p.gap_open) + diff * i64::from(p.gap_extend) > i64::from(max_penalty) {
        return Ok(None);
    }
    let use_avx2 = use_avx2_wfa();
    let (fq, fc): (&[u8], &[u8]) = if CLEAN || (known_bases(query) && known_bases(contig)) {
        (query, contig)
    } else {
        fold_pair(query, contig, &mut workspace.folded, use_avx2);
        workspace.folded.split_at(m)
    };
    let max_pool_cells = max_pool_cells.min(u32::MAX as usize);
    #[cfg(target_arch = "x86_64")]
    let opt_s = if use_avx2 {
        // SAFETY: `use_avx2` verified AVX2 support once at entry.
        unsafe {
            expand_global_avx2(
                &mut workspace.tables,
                fq,
                fc,
                p,
                max_penalty,
                max_pool_cells,
            )
        }
    } else {
        expand_global_scalar(
            &mut workspace.tables,
            fq,
            fc,
            p,
            max_penalty,
            max_pool_cells,
        )
    };
    #[cfg(not(target_arch = "x86_64"))]
    let opt_s = expand_global_scalar(
        &mut workspace.tables,
        fq,
        fc,
        p,
        max_penalty,
        max_pool_cells,
    );
    let Some(opt_s) = opt_s else {
        return Ok(None);
    };
    let runs = if opt_s == 0 {
        let chunks = (n as u64).div_ceil(u64::from(MAX_RUN_LENGTH)) as usize;
        let mut runs = Vec::with_capacity(chunks);
        push_run_len(&mut runs, EditOperation::Match, n as u64);
        runs
    } else {
        let tables = &workspace.tables;
        let diagonal = n_i32 - m_i32;
        #[cfg(target_arch = "x86_64")]
        let traced = if use_avx2 {
            // SAFETY: `use_avx2` verified AVX2 support once at entry.
            unsafe {
                traceback_global_avx2::<PROPOSAL>(tables, (fq, fc), p, opt_s, diagonal, n_i32)
            }
        } else {
            traceback_global_scalar::<PROPOSAL>(tables, (fq, fc), p, opt_s, diagonal, n_i32)
        };
        #[cfg(not(target_arch = "x86_64"))]
        let traced =
            traceback_global_scalar::<PROPOSAL>(tables, (fq, fc), p, opt_s, diagonal, n_i32);
        let Some(runs) = traced else {
            return Ok(None);
        };
        runs
    };
    Ok(Some(AffinePath::new(runs, p.score(m, n, opt_s)?, m, n)))
}

macro_rules! traceback_global_body {
    ($lcp:ident, $t:expr, $fq:expr, $fc:expr, $p:expr, $opt_s:expr, $tk:expr, $n:expr) => {{
        let (t, fq, fc, p) = ($t, $fq, $fc, $p);
        let (pool, mut runs) = (&t.pool, Vec::new());
        let (mut s, mut k, mut j, mut state) = ($opt_s, $tk, $n, 0u8);
        loop {
            if state == 0 {
                if s == 0 {
                    push_run_rev(&mut runs, EditOperation::Match, j as u32);
                    break;
                }
                let sub = wf_at(&t.m_wf, s, p.mismatch).get(pool, k);
                let sub_j = if sub != UNSET && sub < j {
                    sub + 1
                } else {
                    UNSET
                };
                let d_val = t.d_wf[s as usize].get(pool, k);
                let d_j = if d_val != UNSET && d_val <= j {
                    d_val
                } else {
                    UNSET
                };
                let i_val = t.i_wf[s as usize].get(pool, k);
                let i_j = if i_val != UNSET && i_val <= j {
                    i_val
                } else {
                    UNSET
                };
                let sub_ok = sub_j != UNSET
                    && (sub_j == j
                        || (sub_j < j
                            && sub_j + $lcp!(fq, fc, (sub_j - k) as usize, sub_j as usize) as i32
                                >= j));
                let d_ok = d_j != UNSET
                    && (d_j == j
                        || (d_j < j
                            && d_j + $lcp!(fq, fc, (d_j - k) as usize, d_j as usize) as i32 >= j));
                let i_ok = i_j != UNSET
                    && (i_j == j
                        || (i_j < j
                            && i_j + $lcp!(fq, fc, (i_j - k) as usize, i_j as usize) as i32 >= j));
                let choices = usize::from(sub_ok) + usize::from(d_ok) + usize::from(i_ok);
                if choices == 0 || (!PROPOSAL && choices > 1) {
                    return None;
                }
                let raw = if sub_ok {
                    sub_j
                } else if d_ok {
                    d_j
                } else {
                    i_j
                };
                push_run_rev(&mut runs, EditOperation::Match, (j - raw) as u32);
                j = raw;
                if sub_ok {
                    push_run_rev(&mut runs, EditOperation::Substitution, 1);
                    (s, j) = (s - p.mismatch, j - 1);
                } else {
                    state = if d_ok { 1 } else { 2 };
                }
            } else {
                let (op, pk, pj, wf) = if state == 1 {
                    (EditOperation::Deletion, k - 1, j - 1, &t.d_wf)
                } else {
                    (EditOperation::Insertion, k + 1, j, &t.i_wf)
                };
                let m_val = wf_at(&t.m_wf, s, p.gap_first).get(pool, pk);
                let g_val = wf_at(wf, s, p.gap_extend).get(pool, pk);
                let from_m = m_val == pj;
                let from_g = g_val == pj;
                let alt_val = if from_g { m_val } else { g_val };
                let alt_reaches = if alt_val == UNSET {
                    false
                } else {
                    let next = alt_val + i32::from(state == 1);
                    next >= j
                        || (next >= k.max(0)
                            && next < j
                            && next + $lcp!(fq, fc, (next - k) as usize, next as usize) as i32 >= j)
                };
                if (!from_m && !from_g) || (!PROPOSAL && (from_m == from_g || alt_reaches)) {
                    return None;
                }
                push_run_rev(&mut runs, op, 1);
                if from_m {
                    (s, k, j, state) = (s - p.gap_first, pk, pj, 0);
                } else {
                    (s, k, j) = (s - p.gap_extend, pk, pj);
                }
            }
        }
        runs.reverse();
        (PROPOSAL || global_runs_unambiguous(fq, fc, &runs)).then_some(runs)
    }};
}

#[cfg(target_arch = "x86_64")]
macro_rules! call_lcp_avx2 {
    ($fq:expr, $fc:expr, $qi:expr, $ci:expr) => {
        // SAFETY: invoked only inside `#[target_feature(enable = "avx2")]` functions.
        unsafe { extend_lcp_with_avx2($fq, $fc, $qi, $ci) }
    };
}

macro_rules! call_lcp_scalar {
    ($fq:expr, $fc:expr, $qi:expr, $ci:expr) => {
        extend_lcp_scalar($fq, $fc, $qi, $ci)
    };
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn traceback_global_avx2<const PROPOSAL: bool>(
    t: &WfaTables,
    (fq, fc): (&[u8], &[u8]),
    p: GlobalPenalties,
    opt_s: i32,
    tk: i32,
    n: i32,
) -> Option<Vec<EditRun>> {
    traceback_global_body!(call_lcp_avx2, t, fq, fc, p, opt_s, tk, n)
}

fn traceback_global_scalar<const PROPOSAL: bool>(
    t: &WfaTables,
    (fq, fc): (&[u8], &[u8]),
    p: GlobalPenalties,
    opt_s: i32,
    tk: i32,
    n: i32,
) -> Option<Vec<EditRun>> {
    traceback_global_body!(call_lcp_scalar, t, fq, fc, p, opt_s, tk, n)
}

/// Checks that a traced global path has no adjacent non-match runs or shiftable indels where
/// `affine_path` tie-breaking could choose a different equal-score run sequence.
fn global_runs_unambiguous(fq: &[u8], fc: &[u8], runs: &[EditRun]) -> bool {
    if runs.iter().all(|r| r.operation() == EditOperation::Match) {
        return true;
    }
    if runs.windows(2).any(|w| {
        w[0].operation() != EditOperation::Match && w[1].operation() != EditOperation::Match
    }) {
        return false;
    }
    let (mut q, mut c) = (0usize, 0usize);
    for &run in runs {
        let len = run.length() as usize;
        match run.operation() {
            EditOperation::Match | EditOperation::Substitution => {
                (q, c) = (q + len, c + len);
            }
            EditOperation::Insertion => {
                if (q > 0 && fq[q - 1] == fq[q + len - 1])
                    || (q + len < fq.len() && fq[q] == fq[q + len])
                {
                    return false;
                }
                q += len;
            }
            EditOperation::Deletion => {
                if (c > 0 && fc[c - 1] == fc[c + len - 1])
                    || (c + len < fc.len() && fc[c] == fc[c + len])
                {
                    return false;
                }
                c += len;
            }
        }
    }
    true
}

/// Scaled positive penalties for local banded alignment using query-row deficit
/// `s = scaled_match * i - scaled_score`.
#[derive(Clone, Copy)]
struct LocalPenalties {
    scale: i32,
    sm: i32,
    sub: i32,
    del_ext: i32,
    del_first: i32,
    ins_ext: i32,
    ins_first: i32,
}

impl LocalPenalties {
    fn from_config(c: AlignmentConfig) -> Option<Self> {
        if c.match_score <= 0
            || c.mismatch_score > 0
            || c.gap_open_score > 0
            || c.gap_extend_score >= 0
        {
            return None;
        }
        let m = i64::from(c.match_score);
        let x = i64::from(c.mismatch_score);
        let o = i64::from(c.gap_open_score);
        let e = i64::from(c.gap_extend_score);
        let scale = gcd(m, gcd(-x, gcd(-o, -e)));
        let sm = i32::try_from(m / scale).ok()?;
        let sub = i32::try_from(m.checked_sub(x)? / scale).ok()?;
        let del_ext = i32::try_from((-e) / scale).ok()?;
        let del_open = i32::try_from((-o) / scale).ok()?;
        let del_first = del_open.checked_add(del_ext)?;
        let ins_ext = sm.checked_add(del_ext)?;
        let ins_first = sm.checked_add(del_first)?;
        Some(Self {
            scale: i32::try_from(scale).ok()?,
            sm,
            sub,
            del_ext,
            del_first,
            ins_ext,
            ins_first,
        })
    }
}

#[derive(Clone, Copy, Default)]
struct LocalBest {
    score: i32,
    i: i32,
    j: i32,
    s: i32,
    k: i32,
}

impl LocalBest {
    #[inline(always)]
    fn consider(&mut self, score: i32, i: i32, j: i32, s: i32, k: i32) {
        if score > self.score || (score == self.score && score > 0 && (i, j) < (self.i, self.j)) {
            *self = Self { score, i, j, s, k };
        }
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
unsafe fn fill_local_gap_in_avx2(
    t: &mut WfaTables,
    p: LocalPenalties,
    (m, n, max_pool): (i32, i32, usize),
    (s, ins, b): (i32, bool, (i32, i32)),
) -> Option<WfSlice> {
    let (first_cost, ext_cost, shift) = if ins {
        (p.ins_first, p.ins_ext, -1)
    } else {
        (p.del_first, p.del_ext, 1)
    };
    let from_m = wf_at(&t.m_wf, s, first_cost);
    let from_g = wf_at(if ins { &t.i_wf } else { &t.d_wf }, s, ext_cost);
    let Some((lo, hi)) = diagonal_span(&[from_m, from_g], shift, b) else {
        return Some(WfSlice::EMPTY);
    };
    let span_len = (hi - lo + 1) as usize;
    let mut stack = [UNSET; STACK_SPAN];
    let mut heap = Vec::new();
    let buf: &mut [i32] = if span_len <= STACK_SPAN {
        &mut stack[..span_len]
    } else {
        heap.resize(span_len, UNSET);
        &mut heap
    };
    let pool = &t.pool;
    let min_i = s / p.sm + 1;
    let (first_idx, last_idx) = if span_len >= AVX2_WFA_MIN_SPAN {
        // SAFETY: caller enables AVX2.
        unsafe { fill_local_gap_avx2(pool, from_m, from_g, m, n, min_i, lo, hi, ins, buf) }
    } else {
        fill_local_gap_scalar(pool, from_m, from_g, m, n, min_i, lo, hi, ins, buf)
    };
    if first_idx == usize::MAX {
        return Some(WfSlice::EMPTY);
    }
    let off = t.extend_pool(&buf[first_idx..=last_idx], max_pool)?;
    Some(WfSlice(lo + first_idx as i32, lo + last_idx as i32, off))
}

fn fill_local_gap_in_scalar(
    t: &mut WfaTables,
    p: LocalPenalties,
    (m, n, max_pool): (i32, i32, usize),
    (s, ins, b): (i32, bool, (i32, i32)),
) -> Option<WfSlice> {
    let (first_cost, ext_cost, shift) = if ins {
        (p.ins_first, p.ins_ext, -1)
    } else {
        (p.del_first, p.del_ext, 1)
    };
    let from_m = wf_at(&t.m_wf, s, first_cost);
    let from_g = wf_at(if ins { &t.i_wf } else { &t.d_wf }, s, ext_cost);
    let Some((lo, hi)) = diagonal_span(&[from_m, from_g], shift, b) else {
        return Some(WfSlice::EMPTY);
    };
    let span_len = (hi - lo + 1) as usize;
    let mut stack = [UNSET; STACK_SPAN];
    let mut heap = Vec::new();
    let buf: &mut [i32] = if span_len <= STACK_SPAN {
        &mut stack[..span_len]
    } else {
        heap.resize(span_len, UNSET);
        &mut heap
    };
    let min_i = s / p.sm + 1;
    let (first_idx, last_idx) =
        fill_local_gap_scalar(&t.pool, from_m, from_g, m, n, min_i, lo, hi, ins, buf);
    if first_idx == usize::MAX {
        return Some(WfSlice::EMPTY);
    }
    let off = t.extend_pool(&buf[first_idx..=last_idx], max_pool)?;
    Some(WfSlice(lo + first_idx as i32, lo + last_idx as i32, off))
}

#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn fill_local_gap_scalar(
    pool: &[i32],
    from_m: WfSlice,
    from_g: WfSlice,
    m: i32,
    n: i32,
    min_i: i32,
    lo: i32,
    hi: i32,
    ins: bool,
    buf: &mut [i32],
) -> (usize, usize) {
    let shift = if ins { -1 } else { 1 };
    let (mut first_idx, mut last_idx) = (usize::MAX, 0usize);
    for (idx, k) in (lo..=hi).enumerate() {
        let pk = k - shift;
        let i_max = m.min(n - k);
        let mut best = UNSET;
        let vm = from_m.get(pool, pk);
        if vm != UNSET {
            let next = vm + i32::from(ins);
            if next >= min_i && next <= i_max {
                best = next;
            }
        }
        let vg = from_g.get(pool, pk);
        if vg != UNSET {
            let next = vg + i32::from(ins);
            if next >= min_i && next <= i_max && next > best {
                best = next;
            }
        }
        if best != UNSET {
            buf[idx] = best;
            if first_idx == usize::MAX {
                first_idx = idx;
            }
            last_idx = idx;
        }
    }
    (first_idx, last_idx)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
#[allow(clippy::too_many_arguments)]
unsafe fn fill_local_match_narrow_avx2(
    pool: &[i32],
    fq: &[u8],
    fc: &[u8],
    sm: i32,
    s: i32,
    min_i: i32,
    start_row: Option<i32>,
    from_sub: WfSlice,
    from_i: WfSlice,
    from_d: WfSlice,
    lo: i32,
    hi: i32,
    buf: &mut [i32],
    best: &mut LocalBest,
) -> (usize, usize) {
    let (m, n) = (fq.len() as i32, fc.len() as i32);
    let (mut first_idx, mut last_idx) = (usize::MAX, 0usize);
    for (idx, k) in (lo..=hi).enumerate() {
        let i_max = m.min(n - k);
        let vs = from_sub.get(pool, k);
        let sub = if vs != UNSET && vs + 1 >= min_i && vs < i_max {
            vs + 1
        } else {
            UNSET
        };
        let raw = sub.max(from_d.get(pool, k)).max(from_i.get(pool, k));
        let i_end = if raw != UNSET {
            // SAFETY: caller enables AVX2.
            raw + unsafe { extend_lcp_with_avx2(fq, fc, raw as usize, (raw + k) as usize) } as i32
        } else if let Some(i_start) = start_row
            && i_start >= (-k).max(0)
            && i_start < i_max
            && fq[i_start as usize] == fc[(i_start + k) as usize]
        {
            // SAFETY: caller enables AVX2.
            i_start
                + 1
                + unsafe {
                    extend_lcp_with_avx2(fq, fc, i_start as usize + 1, (i_start + k) as usize + 1)
                } as i32
        } else {
            UNSET
        };
        if i_end != UNSET {
            buf[idx] = i_end;
            if first_idx == usize::MAX {
                first_idx = idx;
            }
            last_idx = idx;
            let score = sm * i_end - s;
            best.consider(score, i_end, i_end + k, s, k);
        }
    }
    (first_idx, last_idx)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
#[allow(clippy::too_many_arguments)]
unsafe fn fill_local_match_in_avx2(
    t: &mut WfaTables,
    (fq, fc): (&[u8], &[u8]),
    p: LocalPenalties,
    max_pool: usize,
    s: i32,
    (from_i, from_d): (WfSlice, WfSlice),
    b: (i32, i32),
    best: &mut LocalBest,
) -> Option<WfSlice> {
    let (m, n) = (fq.len() as i32, fc.len() as i32);
    let from_sub = wf_at(&t.m_wf, s, p.sub);
    let start_row = (s % p.sm == 0).then_some(s / p.sm).filter(|&row| row < m);
    let mut span = diagonal_span(&[from_sub, from_i, from_d], 0, b);
    if let Some(i_start) = start_row {
        let s_lo = b.0.max(-i_start);
        let s_hi = b.1.min(n - i_start - 1);
        if s_lo <= s_hi {
            span = Some(match span {
                Some((lo, hi)) => (lo.min(s_lo), hi.max(s_hi)),
                None => (s_lo, s_hi),
            });
        }
    }
    let Some((lo, hi)) = span else {
        return Some(WfSlice::EMPTY);
    };
    let span_len = (hi - lo + 1) as usize;
    let mut stack = [UNSET; STACK_SPAN];
    let mut heap = Vec::new();
    let buf: &mut [i32] = if span_len <= STACK_SPAN {
        &mut stack[..span_len]
    } else {
        heap.resize(span_len, UNSET);
        &mut heap
    };
    let pool = &t.pool;
    let min_i = s / p.sm + 1;
    let (first_idx, last_idx) = if span_len >= AVX2_WFA_MIN_SPAN {
        // SAFETY: caller enables AVX2.
        unsafe {
            fill_local_match_avx2(
                pool, fq, fc, p.sm, s, min_i, start_row, from_sub, from_i, from_d, lo, hi, buf,
                best,
            )
        }
    } else {
        // SAFETY: caller enables AVX2.
        unsafe {
            fill_local_match_narrow_avx2(
                pool, fq, fc, p.sm, s, min_i, start_row, from_sub, from_i, from_d, lo, hi, buf,
                best,
            )
        }
    };
    if first_idx == usize::MAX {
        return Some(WfSlice::EMPTY);
    }
    let off = t.extend_pool(&buf[first_idx..=last_idx], max_pool)?;
    Some(WfSlice(lo + first_idx as i32, lo + last_idx as i32, off))
}

#[allow(clippy::too_many_arguments)]
fn fill_local_match_in_scalar(
    t: &mut WfaTables,
    (fq, fc): (&[u8], &[u8]),
    p: LocalPenalties,
    max_pool: usize,
    s: i32,
    (from_i, from_d): (WfSlice, WfSlice),
    b: (i32, i32),
    best: &mut LocalBest,
) -> Option<WfSlice> {
    let (m, n) = (fq.len() as i32, fc.len() as i32);
    let from_sub = wf_at(&t.m_wf, s, p.sub);
    let start_row = (s % p.sm == 0).then_some(s / p.sm).filter(|&row| row < m);
    let mut span = diagonal_span(&[from_sub, from_i, from_d], 0, b);
    if let Some(i_start) = start_row {
        let s_lo = b.0.max(-i_start);
        let s_hi = b.1.min(n - i_start - 1);
        if s_lo <= s_hi {
            span = Some(match span {
                Some((lo, hi)) => (lo.min(s_lo), hi.max(s_hi)),
                None => (s_lo, s_hi),
            });
        }
    }
    let Some((lo, hi)) = span else {
        return Some(WfSlice::EMPTY);
    };
    let span_len = (hi - lo + 1) as usize;
    let mut stack = [UNSET; STACK_SPAN];
    let mut heap = Vec::new();
    let buf: &mut [i32] = if span_len <= STACK_SPAN {
        &mut stack[..span_len]
    } else {
        heap.resize(span_len, UNSET);
        &mut heap
    };
    let min_i = s / p.sm + 1;
    let (first_idx, last_idx) = fill_local_match_scalar(
        &t.pool, fq, fc, p.sm, s, min_i, start_row, from_sub, from_i, from_d, lo, hi, buf, best,
    );
    if first_idx == usize::MAX {
        return Some(WfSlice::EMPTY);
    }
    let off = t.extend_pool(&buf[first_idx..=last_idx], max_pool)?;
    Some(WfSlice(lo + first_idx as i32, lo + last_idx as i32, off))
}

#[allow(clippy::too_many_arguments)]
fn fill_local_match_scalar(
    pool: &[i32],
    fq: &[u8],
    fc: &[u8],
    sm: i32,
    s: i32,
    min_i: i32,
    start_row: Option<i32>,
    from_sub: WfSlice,
    from_i: WfSlice,
    from_d: WfSlice,
    lo: i32,
    hi: i32,
    buf: &mut [i32],
    best: &mut LocalBest,
) -> (usize, usize) {
    let (m, n) = (fq.len() as i32, fc.len() as i32);
    let (mut first_idx, mut last_idx) = (usize::MAX, 0usize);
    for (idx, k) in (lo..=hi).enumerate() {
        let i_max = m.min(n - k);
        let vs = from_sub.get(pool, k);
        let sub = if vs != UNSET && vs + 1 >= min_i && vs < i_max {
            vs + 1
        } else {
            UNSET
        };
        let raw = sub.max(from_d.get(pool, k)).max(from_i.get(pool, k));
        let i_end = if raw != UNSET {
            raw + extend_lcp_scalar(fq, fc, raw as usize, (raw + k) as usize) as i32
        } else if let Some(i_start) = start_row
            && i_start >= (-k).max(0)
            && i_start < i_max
            && fq[i_start as usize] == fc[(i_start + k) as usize]
        {
            i_start
                + 1
                + extend_lcp_scalar(fq, fc, i_start as usize + 1, (i_start + k) as usize + 1) as i32
        } else {
            UNSET
        };
        if i_end != UNSET {
            buf[idx] = i_end;
            if first_idx == usize::MAX {
                first_idx = idx;
            }
            last_idx = idx;
            let score = sm * i_end - s;
            best.consider(score, i_end, i_end + k, s, k);
        }
    }
    (first_idx, last_idx)
}

macro_rules! expand_local_body {
    (
        $fill_gap:ident,
        $fill_match:ident,
        $t:expr,
        $fq:expr,
        $fc:expr,
        $p:expr,
        $k_lo:expr,
        $k_hi:expr,
        $max_pen:expr,
        $max_pool:expr,
        $early_abort:expr
    ) => {{
        let (t, fq, fc, p, k_lo, k_hi, max_pen, max_pool, early_abort) = (
            $t,
            $fq,
            $fc,
            $p,
            $k_lo,
            $k_hi,
            $max_pen,
            $max_pool,
            $early_abort,
        );
        let (m, n) = (fq.len() as i32, fc.len() as i32);
        if k_hi < 0 && i64::from(max_pen) < i64::from(p.sm) * i64::from(-k_hi) {
            return None;
        }
        t.clear();
        let wf_cap = max_pen as usize + 1;
        let probe_1 = if early_abort && m >= 256 && max_pen >= 24 {
            12.min(max_pen / 2)
        } else {
            -1
        };
        let probe_2 = if early_abort && m >= 256 && max_pen >= 56 {
            28.min(max_pen / 2)
        } else {
            -1
        };
        let probe_3 = if early_abort && m >= 256 && max_pen >= 48 {
            max_pen / 2
        } else {
            -1
        };
        let target_score = (i64::from(p.sm) * i64::from(m) - i64::from(max_pen)).max(0);
        let (mut best, mut proven, mut last_progress_s) = (LocalBest::default(), false, 0i32);
        for s in 0..=max_pen {
            if i64::from(p.sm) * i64::from(m) - i64::from(s) < i64::from(best.score) {
                proven = best.score > 0;
                break;
            }
            if best.score == 0 && i64::from(s) >= i64::from(p.sm) * i64::from(m) {
                break;
            }
            let b_lo = k_lo.max(-(s / p.sm));
            let b_hi = if best.score > 0 {
                let need =
                    (i64::from(best.score) + i64::from(s) + i64::from(p.sm) - 1) / i64::from(p.sm);
                k_hi.min((i64::from(n) - need).max(i64::from(k_lo) - 1) as i32)
            } else {
                k_hi
            };
            if best.score > 0 && k_lo > b_hi {
                proven = true;
                break;
            }
            if b_lo > b_hi {
                t.push_wfs(WfSlice::EMPTY, WfSlice::EMPTY, WfSlice::EMPTY, wf_cap);
                continue;
            }
            let b = (b_lo, b_hi);
            let (i_s, d_s) = if s == 0 {
                (WfSlice::EMPTY, WfSlice::EMPTY)
            } else {
                (
                    $fill_gap!(t, p, (m, n, max_pool), (s, true, b))?,
                    $fill_gap!(t, p, (m, n, max_pool), (s, false, b))?,
                )
            };
            let prev_best_score = best.score;
            let m_s = $fill_match!(t, (fq, fc), p, max_pool, s, (i_s, d_s), b, &mut best)?;
            if best.score > prev_best_score {
                last_progress_s = s;
            }
            t.push_wfs(m_s, i_s, d_s, wf_cap);
            if early_abort {
                // Zero-loss stall check: if an unaligned right flank caps `best.score` below
                // `target_score` and `20` consecutive penalty units produce zero score gain, hand
                // off to banded DP immediately instead of expanding all remaining waves.
                if best.score > 0
                    && i64::from(best.score) < target_score
                    && s >= last_progress_s + 20
                {
                    return None;
                }
                if best.score == 0 && s == 16 && max_pen >= 32 {
                    return None;
                }
            }
            if s == probe_1 || s == probe_2 || s == probe_3 {
                // Zero-loss pace check: if the best alignment after `s` deficit lags behind the rate
                // required to finish within `max_pen`, abort early and let banded DP handle it.
                let (num, den) = if s == probe_1 {
                    (1, 2)
                } else if s == probe_2 {
                    (3, 5)
                } else {
                    (3, 4)
                };
                if i64::from(best.score) * i64::from(max_pen) * den
                    < target_score * i64::from(s) * num
                {
                    return None;
                }
            }
        }
        let complete = proven
            || (best.score > 0
                && i64::from(p.sm) * i64::from(m) - i64::from(max_pen) - 1 < i64::from(best.score));
        (complete && best.score > 0).then_some(best)
    }};
}

#[cfg(target_arch = "x86_64")]
macro_rules! call_local_gap_avx2 {
    ($t:expr, $p:expr, $dims:expr, $args:expr) => {
        // SAFETY: invoked only inside `#[target_feature(enable = "avx2")]` functions.
        unsafe { fill_local_gap_in_avx2($t, $p, $dims, $args) }
    };
}

#[cfg(target_arch = "x86_64")]
macro_rules! call_local_match_avx2 {
    ($t:expr, $seqs:expr, $p:expr, $max_pool:expr, $s:expr, $gaps:expr, $b:expr, $best:expr) => {
        // SAFETY: invoked only inside `#[target_feature(enable = "avx2")]` functions.
        unsafe { fill_local_match_in_avx2($t, $seqs, $p, $max_pool, $s, $gaps, $b, $best) }
    };
}

macro_rules! call_local_gap_scalar {
    ($t:expr, $p:expr, $dims:expr, $args:expr) => {
        fill_local_gap_in_scalar($t, $p, $dims, $args)
    };
}

macro_rules! call_local_match_scalar {
    ($t:expr, $seqs:expr, $p:expr, $max_pool:expr, $s:expr, $gaps:expr, $b:expr, $best:expr) => {
        fill_local_match_in_scalar($t, $seqs, $p, $max_pool, $s, $gaps, $b, $best)
    };
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn expand_local_avx2(
    t: &mut WfaTables,
    (fq, fc): (&[u8], &[u8]),
    p: LocalPenalties,
    (k_lo, k_hi): (i32, i32),
    max_pen: i32,
    max_pool: usize,
    early_abort: bool,
) -> Option<LocalBest> {
    expand_local_body!(
        call_local_gap_avx2,
        call_local_match_avx2,
        t,
        fq,
        fc,
        p,
        k_lo,
        k_hi,
        max_pen,
        max_pool,
        early_abort
    )
}

fn expand_local_scalar(
    t: &mut WfaTables,
    (fq, fc): (&[u8], &[u8]),
    p: LocalPenalties,
    (k_lo, k_hi): (i32, i32),
    max_pen: i32,
    max_pool: usize,
    early_abort: bool,
) -> Option<LocalBest> {
    expand_local_body!(
        call_local_gap_scalar,
        call_local_match_scalar,
        t,
        fq,
        fc,
        p,
        k_lo,
        k_hi,
        max_pen,
        max_pool,
        early_abort
    )
}

/// A chain can restrict the probe without changing the exact fallback.
#[derive(Clone, Copy)]
pub(in crate::align) struct WfaProbe<'a> {
    pub(in crate::align) cap: i32,
    pub(in crate::align) left: usize,
    pub(in crate::align) right: usize,
    pub(in crate::align) anchor: Option<&'a [(usize, usize)]>,
    pub(in crate::align) guide: &'a [(usize, usize)],
}

impl<'a> WfaProbe<'a> {
    pub(super) fn guide_points(self) -> &'a [(usize, usize)] {
        if !self.guide.is_empty() {
            self.guide
        } else {
            self.anchor.unwrap_or_default()
        }
    }

    pub(super) fn trimmed(self, prefix: usize, suffix: usize) -> Self {
        Self {
            left: self.left.saturating_sub(prefix),
            right: self.right.saturating_sub(suffix),
            anchor: None,
            guide: &[],
            ..self
        }
    }

    pub(super) fn penalty(self, length: usize, config: AlignmentConfig) -> i32 {
        if self.cap == 0 || length < 64 {
            return 0;
        }
        let Some(costs) = LocalPenalties::from_config(config) else {
            return 0;
        };
        let divisor = if self.cap > 160 { 80 } else { 70 };
        (length as u64)
            .saturating_mul(costs.sub as u64)
            .div_ceil(divisor)
            .clamp(18, self.cap as u64) as i32
    }
}

impl AlignmentWorkspace {
    /// Split at confirmed chain anchors. The three disjoint query pieces each supply an
    /// upper bound, so the two joins must attain all three bounds without a gap.
    pub(super) fn split_alignment(
        &mut self,
        query: &[u8],
        contig: &[u8],
        config: AlignmentConfig,
        probe: WfaProbe,
    ) -> Option<RawAlignment> {
        let points = probe.anchor?;
        if (
            config.match_score,
            config.mismatch_score,
            config.gap_open_score,
            config.gap_extend_score,
        ) != (2, -3, -5, -1)
            || config.max_cells <= config.band_width as usize
            || query.len().max(contig.len()) > MAX_WFA_LEN
            || probe.left.max(probe.right) > 2_048
        {
            return None;
        }
        for &(row, column) in points {
            let diagonal = column as i64 - row as i64;
            if diagonal.abs_diff(config.diagonal_offset) > u64::from(config.band_width)
                || query.get(row..row + 8)? != contig.get(column..column + 8)?
            {
                return None;
            }
        }
        let &(row, column) = points.first()?;
        let before = column as isize - row as isize;
        let &(row, column) = points.last()?;
        let after = column as isize - row as isize;
        // Put both cuts in matching runs. A substitution beside a fixed cut can make the
        // flank end early even when joining across it is optimal.
        let matches = |at: usize, length: usize, diagonal: isize| {
            let Some(word) = query.get(at..at + length) else {
                return false;
            };
            let Some(offset) = at.checked_add_signed(diagonal) else {
                return false;
            };
            contig.get(offset..offset + length) == Some(word)
        };
        let start = (probe.left + 24..(probe.left + 320).min(query.len()))
            .find(|&at| matches(at - 8, 26, before))?;
        let limit = query.len().checked_sub(probe.right + 24)?;
        let end = (limit.saturating_sub(300).max(16)..=limit)
            .rev()
            .find(|&at| matches(at - 16, 24, after))?;
        if start + 32 > end {
            return None;
        }
        let first = start.checked_add_signed(before)?;
        let last = end.checked_add_signed(after)?;
        let middle = &query[start..end];
        let target = contig.get(first..last)?;
        if !known_bases(middle) || !known_bases(target) {
            return None;
        }
        let interior = Interior::new(query, contig, config, (start, end), (first, last))?;
        let mut cand_runs = Vec::new();
        if before == after && middle == target {
            push_run_len(&mut cand_runs, EditOperation::Match, middle.len() as u64);
        } else {
            let mut previous = (start, first);
            let mut segment = Vec::new();
            let points = points
                .iter()
                .copied()
                .filter(|&(at, _)| start < at && at < end);
            let mut seen_edit = false;
            for (at, offset) in points.chain([(end, last)]) {
                let part = query.get(previous.0..at)?;
                let bases = contig.get(previous.1..offset)?;
                if part.len().max(bases.len()) > 1536 {
                    return None;
                }
                let leading = if !seen_edit {
                    usize::MAX
                } else {
                    cand_runs
                        .last()
                        .filter(|r| r.operation() == EditOperation::Match)
                        .map_or(0, |r| r.length() as usize)
                };
                segment.clear();
                let scanned = part.len() == bases.len()
                    && scan_isolated_mismatches(part, bases, leading, &mut segment);
                if scanned {
                    seen_edit |= segment
                        .iter()
                        .any(|r| r.operation() != EditOperation::Match);
                    append_runs(&mut cand_runs, segment.drain(..)).ok()?;
                } else {
                    let limit = ((part.len() * 2) / 5).clamp(25, 140) as i32;
                    let path = global_path::<true, true>(
                        &mut self.wfa,
                        part,
                        bases,
                        config,
                        (limit, 196_608),
                    )
                    .ok()??;
                    seen_edit |= path
                        .runs
                        .iter()
                        .any(|r| r.operation() != EditOperation::Match);
                    append_runs(&mut cand_runs, path.runs).ok()?;
                }
                previous = (at, offset);
            }
        }
        let (score, runs) = interior.certify_runs(&mut self.endpoint, &mut self.wfa, &cand_runs)?;
        let mut left = self.flank_trace(query, contig, 0, start, config, before)?;
        let right = self.flank_trace(query, contig, end, query.len(), config, after)?;
        if (left.query_interval.1, left.contig_interval.1) != (start, first)
            || (right.query_interval.0, right.contig_interval.0) != (end, last)
        {
            return None;
        }
        // A zero-score prefix in the right piece could restart locally and change traceback.
        // Exclude every such tie. Both remaining flanks use the original DP state order.
        if self.flank_max_score(
            query,
            contig,
            end + 1,
            query.len(),
            config,
            i64::from(right.score),
        )? >= right.score
        {
            return None;
        }
        left.score += score + right.score;
        left.query_interval.1 = right.query_interval.1;
        left.contig_interval.1 = right.contig_interval.1;
        append_runs(&mut left.runs, runs).ok()?;
        append_runs(&mut left.runs, right.runs).ok()?;
        joined_path(&left, config).then_some(left)
    }

    fn flank_trace(
        &mut self,
        query: &[u8],
        contig: &[u8],
        start: usize,
        end: usize,
        mut config: AlignmentConfig,
        diag: isize,
    ) -> Option<RawAlignment> {
        let (low, high, diagonal) = band_contig_span(start, end, contig.len(), config)?;
        config.diagonal_offset = diagonal;
        let mut g_buf = [(0usize, 0usize); 1];
        let guide = if start == 0 {
            end.checked_sub(1)
                .and_then(|r| r.checked_add_signed(diag)?.checked_sub(low).map(|c| (r, c)))
                .filter(|&(r, c)| r < end && c < high - low)
                .map_or(&[][..], |pt| {
                    g_buf[0] = pt;
                    &g_buf[..]
                })
        } else {
            start
                .checked_add_signed(diag)
                .and_then(|c| c.checked_sub(low))
                .filter(|&c| c < high - low)
                .map_or(&[][..], |c| {
                    g_buf[0] = (0, c);
                    &g_buf[..]
                })
        };
        let mut raw = self
            .align_narrow(
                &query[start..end],
                &contig[low..high],
                config,
                false,
                false,
                guide,
            )
            .ok()?;
        raw.query_interval = (raw.query_interval.0 + start, raw.query_interval.1 + start);
        raw.contig_interval = (raw.contig_interval.0 + low, raw.contig_interval.1 + low);
        Some(raw)
    }
}

#[derive(Clone, Copy)]
struct CommitMark {
    is_box: bool,
    q0: usize,
    c_lo: usize,
    out_len: usize,
    copied: usize,
    score: i32,
    reserved: usize,
    floor: usize,
}

#[derive(Clone, Copy)]
struct RunPos {
    op: EditOperation,
    len: usize,
    q0: usize,
    c0: usize,
    def: usize,
}

struct Interior<'a> {
    query: &'a [u8],
    contig: &'a [u8],
    config: AlignmentConfig,
    first: usize,
    last: usize,
    start: usize,
    end: usize,
}

/// Maximum deficit certified inside one surplus-pin box (strictly dominated by 23 pins: 5*23=115).
const MAX_BOX_DEF: usize = 110;
/// Maximum query span of one surplus-pin box, leaving room for 23 disjoint 16-bp pins per side.
const MAX_BOX_SPAN: usize = 1_024;

impl<'a> Interior<'a> {
    fn new(
        query: &'a [u8],
        contig: &'a [u8],
        config: AlignmentConfig,
        (start, end): (usize, usize),
        (first, last): (usize, usize),
    ) -> Option<Self> {
        let interior = Self {
            query,
            contig,
            config,
            first,
            last,
            start,
            end,
        };
        (interior.occurrences(start)? == 1).then_some(interior)
    }

    /// Certifies all candidate runs using disjoint isolated-SNP checks and surplus-pin boxes.
    /// Every box guarantees strict deficit dominance over any path missing its outer pins.
    fn certify_runs(
        self,
        workspace: &mut EndpointWorkspace,
        wfa: &mut WfaWorkspace,
        runs: &[EditRun],
    ) -> Option<(i32, Vec<EditRun>)> {
        let mut entries = Vec::with_capacity(runs.len());
        let (mut q, mut c) = (self.start, self.first);
        for &run in runs {
            let op = run.operation();
            let len = run.length() as usize;
            let def = match op {
                EditOperation::Match => {
                    if (c as i64 - q as i64).abs_diff(self.config.diagonal_offset)
                        > u64::from(self.config.band_width)
                        || self.query.get(q..q + len)? != self.contig.get(c..c + len)?
                    {
                        return None;
                    }
                    0
                }
                EditOperation::Substitution => 5 * len,
                EditOperation::Insertion => 5 + 3 * len,
                EditOperation::Deletion => 5 + len,
            };
            entries.push(RunPos {
                op,
                len,
                q0: q,
                c0: c,
                def,
            });
            if op != EditOperation::Deletion {
                q += len;
            }
            if op != EditOperation::Insertion {
                c += len;
            }
        }
        if (q, c) != (self.end, self.last) || entries.first()?.op != EditOperation::Match {
            return None;
        }
        let mut output = Vec::new();
        let mut score = 2 * (self.end - self.start) as i32;
        let (mut copied, mut reserved, mut box_floor) = (self.start, self.start, self.start);
        // Undo stack for committed isolated SNPs and pinned boxes so adjacent edits can merge.
        let mut marks: Vec<CommitMark> = Vec::new();
        let mut idx = 0usize;
        while idx < entries.len() {
            if entries[idx].op == EditOperation::Match {
                idx += 1;
                continue;
            }
            let e = entries[idx];
            if e.op == EditOperation::Substitution
                && e.len == 1
                && e.q0 >= self.start + 18
                && e.q0 >= reserved + 8
                && entries
                    .get(idx + 1)
                    .is_some_and(|r| r.op == EditOperation::Match && r.len >= 15)
                && self.occurrences(e.q0 - 6)? == 0
            {
                marks.push(CommitMark {
                    is_box: false,
                    q0: e.q0,
                    c_lo: idx,
                    out_len: output.len(),
                    copied,
                    score,
                    reserved,
                    floor: box_floor,
                });
                push_run_len(&mut output, EditOperation::Match, (e.q0 - copied) as u64);
                push_run_len(&mut output, EditOperation::Substitution, 1);
                score -= 5;
                copied = e.q0 + 1;
                reserved = e.q0 + 8;
                idx += 1;
                continue;
            }
            let mut c_lo = idx;
            let mut c_hi = idx;
            let mut core_def = e.def;
            while c_hi + 1 < entries.len() {
                let next = entries[c_hi + 1];
                if next.op == EditOperation::Match && next.len >= 15 {
                    break;
                }
                c_hi += 1;
                core_def += next.def;
                if core_def >= MAX_BOX_DEF {
                    return None;
                }
            }
            if c_hi + 1 >= entries.len() {
                return None;
            }
            let (begin_q, begin_c, finish_q, finish_c, total_def, r_idx) = {
                let mut merged = None;
                for _ in 0..3 {
                    let mut target_def = core_def;
                    let mut left_blocked = false;
                    let mut solved = None;
                    for _ in 0..4 {
                        let Some((bq, bc, pins_l, d_l)) =
                            self.left_zone(&entries, c_lo, box_floor, target_def)
                        else {
                            left_blocked = true;
                            break;
                        };
                        let max_q = (bq + MAX_BOX_SPAN).min(self.end);
                        let (ri, fq, fc, pins_r, d_r) =
                            self.right_zone(&entries, c_hi, max_q, core_def + d_l)?;
                        let total = d_l + core_def + d_r;
                        if total >= MAX_BOX_DEF || fq - bq > MAX_BOX_SPAN {
                            return None;
                        }
                        if 5 * pins_l > total && 5 * pins_r > total {
                            solved = Some((bq, bc, fq, fc, total, ri));
                            break;
                        }
                        target_def = core_def + d_r;
                    }
                    if let Some(s) = solved {
                        merged = Some(s);
                        break;
                    }
                    if !left_blocked {
                        return None;
                    }
                    // Roll back the previous box and merge both clusters into one pinned box.
                    let pos = marks.iter().rposition(|m| m.is_box)?;
                    let prev = marks[pos];
                    let next_def: usize = entries[prev.c_lo..=c_hi].iter().map(|r| r.def).sum();
                    if next_def >= MAX_BOX_DEF || entries[c_hi].q0 - entries[prev.c_lo].q0 > 768 {
                        return None;
                    }
                    marks.truncate(pos);
                    output.truncate(prev.out_len);
                    copied = prev.copied;
                    score = prev.score;
                    reserved = prev.reserved;
                    box_floor = prev.floor;
                    c_lo = prev.c_lo;
                    core_def = next_def;
                }
                merged?
            };
            let mut box_c_lo = c_lo;
            if let Some(pos) = marks.iter().position(|m| !m.is_box && m.q0 >= begin_q) {
                let prev = marks[pos];
                box_c_lo = prev.c_lo.min(box_c_lo);
                marks.truncate(pos);
                output.truncate(prev.out_len);
                copied = prev.copied;
                score = prev.score;
                reserved = prev.reserved;
            }
            let part = self.query.get(begin_q..finish_q)?;
            let bases = self.contig.get(begin_c..finish_c)?;
            let path = narrow_path(workspace, part, bases, self.config)
                .or_else(|| {
                    let max_pen =
                        (total_def as isize + (bases.len() as isize - part.len() as isize))
                            .clamp(0, MAX_WFA_PENALTY as isize) as i32;
                    global_path::<false, true>(wfa, part, bases, self.config, (max_pen, 196_608))
                        .ok()
                        .flatten()
                })
                .or_else(|| {
                    (part.len().max(bases.len()) <= 512)
                        .then(|| {
                            affine_path(workspace, part, bases, self.config, PathEnd::Corner).ok()
                        })
                        .flatten()
                })?;
            if 2 * part.len() as i32 - path.score != total_def as i32 {
                return None;
            }
            marks.push(CommitMark {
                is_box: true,
                q0: finish_q,
                c_lo: box_c_lo,
                out_len: output.len(),
                copied,
                score,
                reserved,
                floor: box_floor,
            });
            push_run_len(&mut output, EditOperation::Match, (begin_q - copied) as u64);
            append_runs(&mut output, path.runs).ok()?;
            score -= total_def as i32;
            copied = finish_q;
            reserved = finish_q;
            box_floor = finish_q;
            idx = r_idx + 1;
        }
        push_run_len(
            &mut output,
            EditOperation::Match,
            (self.end - copied) as u64,
        );
        Some((score, output))
    }

    /// Finds the tightest surplus-pin left zone ending at `entries[c_lo].q0`.
    fn left_zone(
        &self,
        entries: &[RunPos],
        c_lo: usize,
        floor_q: usize,
        need_def: usize,
    ) -> Option<(usize, usize, usize, usize)> {
        let edge_q = entries[c_lo].q0;
        let min_q = floor_q.max(edge_q.saturating_sub(512));
        let mut d_between = 0usize;
        let mut cached_pins = [0usize; 48];
        let mut l_idx = c_lo;
        while l_idx > 0 {
            l_idx -= 1;
            let run = entries[l_idx];
            if run.op != EditOperation::Match {
                if run.q0 < min_q {
                    break;
                }
                d_between += run.def;
                if need_def + d_between >= MAX_BOX_DEF {
                    return None;
                }
                continue;
            }
            let run_end = run.q0 + run.len;
            if run_end <= min_q {
                break;
            }
            // Keep disjoint from any earlier committed isolated SNP's absent-word window.
            let snp_guard = if l_idx > 0
                && entries[l_idx - 1].op == EditOperation::Substitution
                && entries[l_idx - 1].len == 1
            {
                run.q0 + 7
            } else {
                run.q0
            };
            let q_lo = snp_guard.max(min_q);
            // Compute exact minimum pins needed here to satisfy all forward surplus checks.
            let (mut min_first, mut inner, mut d_so_far) = (1usize, 0usize, 0usize);
            for t in (l_idx + 1)..c_lo {
                let r = entries[t];
                if r.op != EditOperation::Match {
                    d_so_far += r.def;
                    min_first = min_first.max((d_so_far / 5 + 1).saturating_sub(inner));
                } else {
                    inner += cached_pins[c_lo - 1 - t];
                }
            }
            min_first = min_first.max(((need_def + d_between) / 5 + 1).saturating_sub(inner));
            let (p_first, begin_q) = self.scan_pins(q_lo, run_end, min_first, true)?;
            if p_first >= min_first {
                let begin_c = run.c0 + (begin_q - run.q0);
                return Some((begin_q, begin_c, p_first + inner, d_between));
            }
            let slot = c_lo - 1 - l_idx;
            if run.q0 < min_q || slot >= cached_pins.len() {
                break;
            }
            cached_pins[slot] = if q_lo == run.q0 {
                p_first
            } else {
                self.scan_pins(run.q0, run_end, 24, true)?.0
            };
        }
        None
    }

    /// Finds the tightest surplus-pin right zone starting after `entries[c_hi]`.
    fn right_zone(
        &self,
        entries: &[RunPos],
        c_hi: usize,
        max_q: usize,
        need_def: usize,
    ) -> Option<(usize, usize, usize, usize, usize)> {
        let mut d_between = 0usize;
        let mut cached_pins = [0usize; 48];
        let mut r_idx = c_hi + 1;
        while r_idx < entries.len() {
            let run = entries[r_idx];
            if run.q0 >= max_q {
                break;
            }
            if run.op != EditOperation::Match {
                d_between += run.def;
                if need_def + d_between >= MAX_BOX_DEF {
                    return None;
                }
                r_idx += 1;
                continue;
            }
            let q_hi = (run.q0 + run.len).min(max_q);
            // Compute exact minimum pins needed here to satisfy all backward surplus checks.
            let (mut min_last, mut inner, mut d_so_far) = (1usize, 0usize, 0usize);
            for t in ((c_hi + 1)..r_idx).rev() {
                let r = entries[t];
                if r.op != EditOperation::Match {
                    d_so_far += r.def;
                    min_last = min_last.max((d_so_far / 5 + 1).saturating_sub(inner));
                } else {
                    inner += cached_pins[t - (c_hi + 1)];
                }
            }
            min_last = min_last.max(((need_def + d_between) / 5 + 1).saturating_sub(inner));
            let (p_last, finish_q) = self.scan_pins(run.q0, q_hi, min_last, false)?;
            if p_last >= min_last {
                let finish_c = run.c0 + (finish_q - run.q0);
                return Some((r_idx, finish_q, finish_c, p_last + inner, d_between));
            }
            let slot = r_idx - (c_hi + 1);
            if q_hi >= max_q || slot >= cached_pins.len() {
                break;
            }
            cached_pins[slot] = p_last;
            r_idx += 1;
        }
        None
    }

    /// Scans up to `limit` disjoint unique 12-mer pins in `[q_lo .. q_hi)`.
    /// Returns `(count, outer_edge)`: leftmost pin start when `from_right`, else rightmost pin end.
    fn scan_pins(
        &self,
        q_lo: usize,
        q_hi: usize,
        limit: usize,
        from_right: bool,
    ) -> Option<(usize, usize)> {
        let room = q_hi.saturating_sub(q_lo);
        let (mut span, mut found, mut edge) = (0usize, 0usize, 0usize);
        while found < limit && span + 16 <= room {
            let at = if from_right {
                q_hi - span - 16
            } else {
                q_lo + span
            };
            if self.occurrences(at + 2)? == 1 {
                found += 1;
                edge = if from_right { at } else { at + 16 };
                span += 16;
            } else {
                span += 4;
            }
        }
        Some((found, edge))
    }

    fn occurrences(&self, start: usize) -> Option<usize> {
        let word = self.query.get(start..)?.first_chunk::<12>()?;
        debug_assert!(known_bases(word));
        let (low, high, _) = band_contig_span(start, start + 12, self.contig.len(), self.config)?;
        let span = &self.contig[low..high];
        let clean = low >= self.first && high <= self.last || known_bases(span);
        Some(count_word(span, word, clean))
    }
}

pub(in crate::align) fn count_word(span: &[u8], word: &[u8; 12], clean: bool) -> usize {
    #[cfg(target_arch = "x86_64")]
    if span.len() >= 44 && use_avx2_wfa() {
        // SAFETY: `use_avx2_wfa` verified AVX2 support and `span.len() >= 44`.
        return unsafe { occurrences_avx2(span, word, clean) };
    }
    occurrences_scalar(span, word, clean)
}

fn scan_isolated_mismatches(
    part: &[u8],
    bases: &[u8],
    leading_matches: usize,
    output: &mut Vec<EditRun>,
) -> bool {
    let mut min_next = 15usize.saturating_sub(leading_matches);
    let mut last_end = 0usize;
    let mut offset = 0usize;
    #[cfg(target_arch = "x86_64")]
    if part.len() >= 32 && use_avx2_wfa() {
        // SAFETY: `use_avx2_wfa` verified AVX2 support and slices have equal length.
        let Some(done) =
            (unsafe { scan_isolated_avx2(part, bases, &mut last_end, &mut min_next, output) })
        else {
            return false;
        };
        offset = done;
    }
    for at in offset..part.len() {
        if part[at] != bases[at] {
            if at < min_next {
                return false;
            }
            if at > last_end {
                push_run_len(output, EditOperation::Match, (at - last_end) as u64);
            }
            push_run_len(output, EditOperation::Substitution, 1);
            (last_end, min_next) = (at + 1, at + 16);
        }
    }
    if part.len() > last_end {
        push_run_len(output, EditOperation::Match, (part.len() - last_end) as u64);
    }
    true
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn scan_isolated_avx2(
    part: &[u8],
    bases: &[u8],
    last_end: &mut usize,
    min_next: &mut usize,
    output: &mut Vec<EditRun>,
) -> Option<usize> {
    use std::arch::x86_64::*;
    let (len, qp, cp) = (part.len(), part.as_ptr(), bases.as_ptr());
    let mut offset = 0usize;
    while offset + 32 <= len {
        // SAFETY: `offset + 32 <= len == part.len() == bases.len()`.
        let (qv, cv) = unsafe {
            (
                _mm256_loadu_si256(qp.add(offset).cast()),
                _mm256_loadu_si256(cp.add(offset).cast()),
            )
        };
        let mut diff = !(_mm256_movemask_epi8(_mm256_cmpeq_epi8(qv, cv)) as u32);
        while diff != 0 {
            let at = offset + diff.trailing_zeros() as usize;
            diff &= diff - 1;
            if at < *min_next {
                return None;
            }
            if at > *last_end {
                push_run_len(output, EditOperation::Match, (at - *last_end) as u64);
            }
            push_run_len(output, EditOperation::Substitution, 1);
            (*last_end, *min_next) = (at + 1, at + 16);
        }
        offset += 32;
    }
    Some(offset)
}

fn occurrences_scalar(span: &[u8], word: &[u8; 12], clean: bool) -> usize {
    let windows = span.array_windows::<12>();
    if clean {
        windows.filter(|&other| other == word).take(2).count()
    } else {
        windows
            .filter(|other| other.eq_ignore_ascii_case(word))
            .take(2)
            .count()
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn occurrences_avx2(span: &[u8], word: &[u8; 12], clean: bool) -> usize {
    use std::arch::x86_64::*;
    let limit = span.len() - 12;
    let first = _mm256_set1_epi8(word[0] as i8);
    let last = _mm256_set1_epi8(word[11] as i8);
    let upper_mask = _mm256_set1_epi8(!0x20u8 as i8);
    let ptr = span.as_ptr();
    let mut count = 0usize;
    let mut offset = 0usize;
    while offset + 32 <= limit + 1 {
        // SAFETY: `offset + 31 + 11 <= span.len() - 1` keeps both 32-byte loads in bounds.
        let (mut head, mut tail) = unsafe {
            (
                _mm256_loadu_si256(ptr.add(offset).cast()),
                _mm256_loadu_si256(ptr.add(offset + 11).cast()),
            )
        };
        if !clean {
            head = _mm256_and_si256(head, upper_mask);
            tail = _mm256_and_si256(tail, upper_mask);
        }
        let both = _mm256_and_si256(
            _mm256_cmpeq_epi8(head, first),
            _mm256_cmpeq_epi8(tail, last),
        );
        let mut mask = _mm256_movemask_epi8(both) as u32;
        while mask != 0 {
            let at = offset + mask.trailing_zeros() as usize;
            mask &= mask - 1;
            let slice = &span[at..at + 12];
            let matched = if clean {
                slice == word
            } else {
                slice.eq_ignore_ascii_case(word)
            };
            if matched {
                count += 1;
                if count == 2 {
                    return 2;
                }
            }
        }
        offset += 32;
    }
    if offset <= limit {
        count += occurrences_scalar(&span[offset..], word, clean);
    }
    count.min(2)
}

/// Within a run, both the score and the diagonal are monotone. Strictly positive proper
/// prefixes and suffixes exclude a tying local restart or an earlier endpoint.
fn joined_path(raw: &RawAlignment, config: AlignmentConfig) -> bool {
    let mut diagonal = raw.contig_interval.0 as i64 - raw.query_interval.0 as i64;
    let mut score = 0;
    for (index, run) in raw.runs.iter().enumerate() {
        let length = i64::from(run.length());
        score += match run.operation() {
            EditOperation::Match => 2 * length,
            EditOperation::Substitution => -3 * length,
            EditOperation::Insertion => {
                diagonal -= length;
                -5 - length
            }
            EditOperation::Deletion => {
                diagonal += length;
                -5 - length
            }
        };
        if diagonal.abs_diff(config.diagonal_offset) > u64::from(config.band_width)
            || score <= 0
            || (index + 1 < raw.runs.len() && score >= i64::from(raw.score))
        {
            return false;
        }
    }
    score == i64::from(raw.score)
}

/// Computes the exact banded local affine alignment matching the DP kernel, or returns `Ok(None)`
/// when edits exceed `max_penalty`, wavefront storage exceeds `max_pool_cells`, or an ambiguous
/// traceback tie asks the banded DP kernel to decide.
#[cfg(test)]
pub(in crate::align) fn wfa_local(
    workspace: &mut WfaWorkspace,
    query: &[u8],
    contig: &[u8],
    config: AlignmentConfig,
    max_penalty: i32,
    max_pool_cells: usize,
) -> Result<Option<RawAlignment>, AlignmentError> {
    let mut folded = Vec::new();
    let (query, contig) = if known_bases(query) && known_bases(contig) {
        (query, contig)
    } else {
        fold_pair(query, contig, &mut folded, use_avx2_wfa());
        folded.split_at(query.len())
    };
    wfa_local_fast(
        workspace,
        query,
        contig,
        config,
        max_penalty,
        max_pool_cells,
        false,
    )
}

/// The lowest score, in alignment units, at which `wfa_local_fast` accepts a hit on query and
/// contig slices of `m` and `n` bases: a complete hit, or one no longer diagonal could beat.
pub(super) fn local_floor(
    m: usize,
    n: usize,
    config: AlignmentConfig,
    max_penalty: i32,
) -> Option<i64> {
    let p = LocalPenalties::from_config(config)?;
    let (m, n) = (i64::try_from(m).ok()?, i64::try_from(n).ok()?);
    let k_lo = (config.diagonal_offset)
        .saturating_sub(i64::from(config.band_width))
        .max(-m);
    if k_lo > n {
        return None;
    }
    let score =
        (i64::from(p.sm).checked_mul(m.min(n - k_lo))?).checked_sub(i64::from(max_penalty))?;
    i64::from(p.scale).checked_mul(score)
}

/// Exact necessary condition for `wfa_local_fast` to return `Ok(Some(_))` on clean inputs:
/// at least one of `max_edits + 1` disjoint 12-mers in the mandatory interior must hit in band.
pub(super) fn may_reach_floor(
    query: &[u8],
    contig: &[u8],
    config: AlignmentConfig,
    max_penalty: i32,
    clean: bool,
) -> bool {
    if !clean {
        return true;
    }
    let Some(p) = LocalPenalties::from_config(config) else {
        return true;
    };
    let (m, n) = (query.len(), contig.len());
    let k_lo = config
        .diagonal_offset
        .saturating_sub(i64::from(config.band_width))
        .max(-(m as i64));
    if k_lo > n as i64 {
        return false;
    }
    let aligned_cap = m.min((n as i64 - k_lo) as usize);
    let max_skip = (m - aligned_cap).saturating_add((max_penalty / p.sm) as usize);
    let min_edit = p.sub.min(p.del_first).min(p.ins_ext);
    if min_edit <= 0 {
        return true;
    }
    let probes = (max_penalty / min_edit) as usize + 1;
    let Some(interior) = m.checked_sub(2 * max_skip) else {
        return true;
    };
    if interior < probes.saturating_mul(12) {
        return true;
    }
    let step = interior / probes;
    for idx in 0..probes {
        let pos = max_skip + idx * step;
        let Some(word) = query.get(pos..).and_then(|s| s.first_chunk::<12>()) else {
            return true;
        };
        let Some((c_lo, c_hi, _)) = band_contig_span(pos, pos + 12, n, config) else {
            return true;
        };
        if c_lo < c_hi && count_word(&contig[c_lo..c_hi], word, true) > 0 {
            return true;
        }
    }
    false
}

/// Both inputs already compare by byte equality. Ambiguous traces still fall back to DP.
pub(super) fn wfa_local_fast(
    workspace: &mut WfaWorkspace,
    query: &[u8],
    contig: &[u8],
    config: AlignmentConfig,
    max_penalty: i32,
    max_pool_cells: usize,
    early_abort: bool,
) -> Result<Option<RawAlignment>, AlignmentError> {
    if config.validate().is_err()
        || query.is_empty()
        || contig.is_empty()
        || !(0..=MAX_WFA_PENALTY).contains(&max_penalty)
        || max_pool_cells == 0
        || config.max_cells <= config.band_width as usize
    {
        return Ok(None);
    }
    let max_pool_cells = max_pool_cells.min(u32::MAX as usize);
    let Some(p) = LocalPenalties::from_config(config) else {
        return Ok(None);
    };
    let (m, n) = (query.len(), contig.len());
    if m > MAX_WFA_LEN || n > MAX_WFA_LEN {
        return Ok(None);
    }
    let m_i32 = m as i32;
    if i64::from(p.sm) * i64::from(m_i32) > i64::from(i32::MAX / 2)
        || i64::from(p.scale) * i64::from(p.sm) * i64::from(m_i32) > i64::from(i32::MAX)
    {
        return Ok(None);
    }
    let band = i64::from(config.band_width);
    let (Ok(k_lo), Ok(k_hi)) = (
        i32::try_from(config.diagonal_offset.saturating_sub(band).max(-(m as i64))),
        i32::try_from(config.diagonal_offset.saturating_add(band).min(n as i64)),
    ) else {
        return Ok(None);
    };
    if k_lo > k_hi {
        return Ok(None);
    }
    let use_avx2 = use_avx2_wfa();
    let tables = &mut workspace.tables;
    let (fq, fc) = (query, contig);
    #[cfg(target_arch = "x86_64")]
    let best = if use_avx2 {
        // SAFETY: `use_avx2` verified AVX2 support once at entry.
        unsafe {
            expand_local_avx2(
                tables,
                (fq, fc),
                p,
                (k_lo, k_hi),
                max_penalty,
                max_pool_cells,
                early_abort,
            )
        }
    } else {
        expand_local_scalar(
            tables,
            (fq, fc),
            p,
            (k_lo, k_hi),
            max_penalty,
            max_pool_cells,
            early_abort,
        )
    };
    #[cfg(not(target_arch = "x86_64"))]
    let best = expand_local_scalar(
        tables,
        (fq, fc),
        p,
        (k_lo, k_hi),
        max_penalty,
        max_pool_cells,
        early_abort,
    );
    let Some(best) = best else {
        return Ok(None);
    };
    #[cfg(target_arch = "x86_64")]
    let traced = if use_avx2 {
        // SAFETY: `use_avx2` verified AVX2 support once at entry.
        unsafe { traceback_local_avx2(tables, (fq, fc), p, best) }
    } else {
        traceback_local_scalar(tables, (fq, fc), p, best)
    };
    #[cfg(not(target_arch = "x86_64"))]
    let traced = traceback_local_scalar(tables, (fq, fc), p, best);
    let Some((start_i, start_j, runs)) = traced else {
        return Ok(None);
    };
    let Some(runs) = normalize_local_runs(fq, fc, start_i, start_j, &runs, config) else {
        return Ok(None);
    };
    let score = best
        .score
        .checked_mul(p.scale)
        .ok_or(AlignmentError::LengthOverflow)?;
    Ok(Some(RawAlignment {
        score,
        query_interval: (start_i, best.i as usize),
        contig_interval: (start_j, best.j as usize),
        runs,
        dead_sides: 0,
    }))
}

macro_rules! traceback_local_body {
    ($lcp:ident, $t:expr, $fq:expr, $fc:expr, $p:expr, $best:expr) => {{
        let (t, fq, fc, p, best) = ($t, $fq, $fc, $p, $best);
        let (pool, mut runs) = (&t.pool, Vec::new());
        let (mut s, mut k, mut i, mut state) = (best.s, best.k, best.i, 0u8);
        loop {
            if state == 0 {
                let min_i = s / p.sm + 1;
                let sub = wf_at(&t.m_wf, s, p.sub).get(pool, k);
                let sub_i = if sub != UNSET && sub + 1 >= min_i && sub < i {
                    sub + 1
                } else {
                    UNSET
                };
                let d_val = t.d_wf[s as usize].get(pool, k);
                let d_i = if d_val != UNSET && d_val <= i {
                    d_val
                } else {
                    UNSET
                };
                let i_val = t.i_wf[s as usize].get(pool, k);
                let i_i = if i_val != UNSET && i_val <= i {
                    i_val
                } else {
                    UNSET
                };
                let sub_ok = sub_i != UNSET
                    && (sub_i == i
                        || (sub_i < i
                            && sub_i + $lcp!(fq, fc, sub_i as usize, (sub_i + k) as usize) as i32
                                >= i));
                let d_ok = d_i != UNSET
                    && (d_i == i
                        || (d_i < i
                            && d_i + $lcp!(fq, fc, d_i as usize, (d_i + k) as usize) as i32 >= i));
                let i_ok = i_i != UNSET
                    && (i_i == i
                        || (i_i < i
                            && i_i + $lcp!(fq, fc, i_i as usize, (i_i + k) as usize) as i32 >= i));
                let fresh_reaches = s % p.sm == 0 && {
                    let st = s / p.sm;
                    st >= (-k).max(0)
                        && st < i
                        && st + $lcp!(fq, fc, st as usize, (st + k) as usize) as i32 >= i
                };
                let ways = usize::from(sub_ok)
                    + usize::from(d_ok)
                    + usize::from(i_ok)
                    + usize::from(fresh_reaches);
                if ways != 1 {
                    return None;
                }
                if fresh_reaches {
                    let st = s / p.sm;
                    push_run_rev(&mut runs, EditOperation::Match, (i - st) as u32);
                    runs.reverse();
                    return Some((st as usize, (st + k) as usize, runs));
                }
                let raw = if sub_ok {
                    sub_i
                } else if d_ok {
                    d_i
                } else {
                    i_i
                };
                push_run_rev(&mut runs, EditOperation::Match, (i - raw) as u32);
                i = raw;
                if sub_ok {
                    push_run_rev(&mut runs, EditOperation::Substitution, 1);
                    (s, i) = (s - p.sub, i - 1);
                } else {
                    state = if d_ok { 1 } else { 2 };
                }
            } else {
                let (op, pk, pi, first_cost, ext_cost, wf) = if state == 1 {
                    (
                        EditOperation::Deletion,
                        k - 1,
                        i,
                        p.del_first,
                        p.del_ext,
                        &t.d_wf,
                    )
                } else {
                    (
                        EditOperation::Insertion,
                        k + 1,
                        i - 1,
                        p.ins_first,
                        p.ins_ext,
                        &t.i_wf,
                    )
                };
                let m_val = wf_at(&t.m_wf, s, first_cost).get(pool, pk);
                let g_val = wf_at(wf, s, ext_cost).get(pool, pk);
                let from_m = m_val == pi;
                let from_g = g_val == pi;
                let alt_val = if from_g { m_val } else { g_val };
                let alt_reaches = if alt_val == UNSET {
                    false
                } else {
                    let next = alt_val + i32::from(state == 2);
                    next >= i
                        || (next >= (-k).max(0)
                            && next < i
                            && next + $lcp!(fq, fc, next as usize, (next + k) as usize) as i32 >= i)
                };
                if from_m == from_g || alt_reaches {
                    return None;
                }
                push_run_rev(&mut runs, op, 1);
                if from_m {
                    (s, k, i, state) = (s - first_cost, pk, pi, 0);
                } else {
                    (s, k, i) = (s - ext_cost, pk, pi);
                }
            }
        }
    }};
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn traceback_local_avx2(
    t: &WfaTables,
    (fq, fc): (&[u8], &[u8]),
    p: LocalPenalties,
    best: LocalBest,
) -> Option<(usize, usize, Vec<EditRun>)> {
    traceback_local_body!(call_lcp_avx2, t, fq, fc, p, best)
}

fn traceback_local_scalar(
    t: &WfaTables,
    (fq, fc): (&[u8], &[u8]),
    p: LocalPenalties,
    best: LocalBest,
) -> Option<(usize, usize, Vec<EditRun>)> {
    traceback_local_body!(call_lcp_scalar, t, fq, fc, p, best)
}

/// Validates that a local WFA path has strictly positive prefix scores, no adjacent non-match
/// runs, and no shiftable indels where the banded DP kernel could select a different equal-score
/// transition or fresh-start path.
fn normalize_local_runs(
    fq: &[u8],
    fc: &[u8],
    start_i: usize,
    start_j: usize,
    runs: &[EditRun],
    config: AlignmentConfig,
) -> Option<Vec<EditRun>> {
    if runs.iter().all(|r| r.operation() == EditOperation::Match) {
        return Some(runs.to_vec());
    }
    if runs.windows(2).any(|w| {
        w[0].operation() != EditOperation::Match && w[1].operation() != EditOperation::Match
    }) {
        return None;
    }
    let m_score = i64::from(config.match_score);
    let x_score = i64::from(config.mismatch_score);
    let o_score = i64::from(config.gap_open_score);
    let e_score = i64::from(config.gap_extend_score);
    let (mut q, mut c, mut score) = (start_i, start_j, 0i64);
    let mut prev_match = false;
    for &run in runs {
        let operation = run.operation();
        let len = run.length() as usize;
        match operation {
            EditOperation::Match => {
                score += len as i64 * m_score;
                (q, c, prev_match) = (q + len, c + len, true);
            }
            EditOperation::Substitution => {
                score += len as i64 * x_score;
                if score <= 0 {
                    return None;
                }
                (q, c, prev_match) = (q + len, c + len, false);
            }
            EditOperation::Insertion | EditOperation::Deletion => {
                let is_ins = operation == EditOperation::Insertion;
                if prev_match {
                    let same = if is_ins {
                        fq[q - 1] == fq[q + len - 1]
                    } else {
                        fc[c - 1] == fc[c + len - 1]
                    };
                    if same {
                        return None;
                    }
                }
                score += o_score + len as i64 * e_score;
                if score <= 0 {
                    return None;
                }
                if is_ins {
                    q += len;
                } else {
                    c += len;
                }
                prev_match = false;
            }
        }
    }
    Some(runs.to_vec())
}

#[cfg(test)]
#[path = "wfa_tests.rs"]
mod tests;

#[cfg(test)]
mod split_tests {
    use super::*;
    use crate::align::Strand;
    use crate::align::kernel::AlignmentInput;
    use crate::test_support::{random_bases, rng, with_substitutions};

    /// Verifies bit-exact parity of `split_alignment` and `align_fast` against DP across 80-100%
    /// identity, indels, repeats, tie-breaks, and `70..110` deficit boxes.
    #[test]
    fn split_parity_spectrum() {
        let mut random = rng(0x5917_9395);
        let mut fast = AlignmentWorkspace::default();
        let mut oracle = AlignmentWorkspace::scalar();
        let config = AlignmentConfig::default();
        let mut mid_id_hits = 0usize;
        let mut deep_box_hits = 0usize;

        for &identity in &[0.80, 0.85, 0.90, 0.93, 0.94, 0.95, 0.97, 0.99, 1.0] {
            for trial in 0..8usize {
                let len = if trial < 4 {
                    900 + trial * 150
                } else {
                    2_400 + (trial - 4) * 150
                };
                let query = random_bases(&mut random, len);
                let mut contig = if trial % 4 == 0 && (0.93..=0.955).contains(&identity) {
                    // Realistic 93-95% identity: isolated SNPs (>=20 bp apart) plus SNP clusters
                    // with conserved 260-bp flanks (matching conserved + hypervariable gene blocks).
                    let mut out = query.clone();
                    let flip = |b: u8| match b {
                        b'A' => b'C',
                        b'C' => b'G',
                        b'G' => b'T',
                        _ => b'A',
                    };
                    if len >= 2_400 {
                        for c in 0..4usize {
                            let base = 360 + c * 520;
                            let per = if identity <= 0.935 { 15 } else { 12 };
                            for step in 0..per {
                                let pos = base + step * 3;
                                out[pos] = flip(out[pos]);
                            }
                        }
                        let mut pos = 56usize;
                        while pos + 56 < len {
                            let near_cluster = (0..4usize).any(|c| {
                                let base = 360 + c * 520;
                                pos >= base.saturating_sub(260) && pos <= base + 310
                            });
                            if !near_cluster {
                                out[pos] = flip(out[pos]);
                                pos += 20;
                            } else {
                                pos += 20;
                            }
                        }
                    } else {
                        for pos in (48..len - 48).step_by(20) {
                            out[pos] = flip(out[pos]);
                        }
                        let mid = len / 2;
                        for step in 0..6usize {
                            out[mid + step * 3] = flip(out[mid + step * 3]);
                        }
                    }
                    out
                } else {
                    with_substitutions(&mut random, &query, identity)
                };
                // Inject 1..8 bp indels and homopolymer / dinucleotide tie-break traps.
                let mut shift = 0isize;
                if trial % 2 == 1 {
                    let at = (len / 3).min(600);
                    let k = 1 + (trial % 7);
                    contig.splice(at..at, random_bases(&mut random, k));
                    shift += k as isize;
                }
                if trial % 3 == 2 {
                    let at = ((2 * len / 3).min(1_400) as isize + shift) as usize;
                    let k = 1 + (trial % 5);
                    if at + k < contig.len() {
                        contig.drain(at..at + k);
                    }
                }
                // Build anchor points spaced every 256 bp where exact 15-mers align.
                let mut points = Vec::new();
                let mut next = 0usize;
                for row in (0..len.saturating_sub(15)).step_by(4) {
                    if row < next {
                        continue;
                    }
                    let lo = row.saturating_sub(24);
                    let hi = (row + 24).min(contig.len().saturating_sub(15));
                    if let Some(col) =
                        (lo..=hi).find(|&c| contig[c..c + 15] == query[row..row + 15])
                    {
                        points.push((row, col));
                        next = row + 256;
                    }
                }
                let (left, right) = if points.len() >= 2 {
                    (
                        points[0].0,
                        len.saturating_sub(points[points.len() - 1].0 + 15),
                    )
                } else {
                    (0, 0)
                };
                let probe = WfaProbe {
                    cap: 512,
                    left,
                    right,
                    anchor: (points.len() >= 2).then_some(points.as_slice()),
                    guide: &points,
                };
                let input = AlignmentInput {
                    query: &query,
                    query_offset: 0,
                    contig: &contig,
                    contig_offset: 0,
                };
                if let Some(split) = fast.split_alignment(&query, &contig, config, probe) {
                    let exp = oracle.align_raw(&query, &contig, config).unwrap();
                    assert_eq!(
                        (
                            split.score,
                            split.query_interval,
                            split.contig_interval,
                            &split.runs
                        ),
                        (
                            exp.score,
                            exp.query_interval,
                            exp.contig_interval,
                            &exp.runs
                        ),
                        "split mismatch at id={identity} trial={trial}"
                    );
                    if (0.93..=0.955).contains(&identity) {
                        mid_id_hits += 1;
                    }
                }
                let got = fast
                    .align_probed(input, Strand::Forward, config, probe)
                    .unwrap();
                let exp = oracle.align(input, Strand::Forward, config).unwrap();
                assert_eq!(got, exp, "probed mismatch at id={identity} trial={trial}");
            }
        }
        assert!(
            mid_id_hits > 0,
            "expected split_alignment to fire at 93-95% identity"
        );

        // Explicitly exercise boxes with deficit in 70..110 (e.g. 16-bp cluster + 10-bp indel).
        for case in 0..24usize {
            let mut query = random_bases(&mut random, 2_400);
            let mut contig = query.clone();
            // Plant a 15-bp dense substitution cluster (deficit 75) or 12-bp indel + nearby SNPs.
            let mid = 1_100usize;
            if case % 2 == 0 {
                for off in 0..16 {
                    contig[mid + off] = match contig[mid + off] {
                        b'A' => b'C',
                        b'C' => b'G',
                        b'G' => b'T',
                        _ => b'A',
                    };
                }
            } else {
                // Homopolymer tie-break trap beside a 14-bp insertion (deficit 47) + 6 SNPs (30).
                query[mid..mid + 12].fill(b'A');
                contig[mid..mid + 12].fill(b'A');
                let ins = random_bases(&mut random, 10 + (case % 6));
                contig.splice(mid + 6..mid + 6, ins);
                for off in (20..50).step_by(5) {
                    let p = mid + off + 10 + (case % 6);
                    contig[p] = if contig[p] == b'T' { b'G' } else { b'T' };
                }
            }
            let shift = contig.len() as isize - query.len() as isize;
            let points = [
                (64usize, 64usize),
                (512, 512),
                (1_000, 1_000),
                (1_600, (1_600isize + shift) as usize),
                (2_300, (2_300isize + shift) as usize),
            ];
            let probe = WfaProbe {
                cap: 512,
                left: 64,
                right: 64,
                anchor: Some(&points),
                guide: &points,
            };
            if let Some(split) = fast.split_alignment(&query, &contig, config, probe) {
                let exp = oracle.align_raw(&query, &contig, config).unwrap();
                assert_eq!(
                    (
                        split.score,
                        split.query_interval,
                        split.contig_interval,
                        &split.runs
                    ),
                    (
                        exp.score,
                        exp.query_interval,
                        exp.contig_interval,
                        &exp.runs
                    ),
                    "deep box mismatch case={case}"
                );
                deep_box_hits += 1;
            }
        }
        assert!(
            deep_box_hits > 0,
            "expected boxes with 70..110 deficit to certify"
        );

        // Exercise spacer-bounded 1,200-bp flanks (`left.max(right) <= 2048`).
        let flank = 1_200usize;
        let core = random_bases(&mut random, 1_200);
        let mut query = random_bases(&mut random, flank + core.len() + flank);
        query[flank - 64..flank].fill(b'N');
        query[flank..flank + core.len()].copy_from_slice(&core);
        query[flank + core.len()..flank + core.len() + 64].fill(b'N');
        let mut contig = random_bases(&mut random, query.len());
        contig[flank..flank + core.len()].copy_from_slice(&with_substitutions(
            &mut random,
            &core,
            0.96,
        ));
        let mut points = Vec::new();
        for off in (0..core.len() - 15).step_by(256) {
            if query[flank + off..flank + off + 15] == contig[flank + off..flank + off + 15] {
                points.push((flank + off, flank + off));
            }
        }
        if points.len() >= 2 {
            let probe = WfaProbe {
                cap: 512,
                left: flank,
                right: flank,
                anchor: Some(&points),
                guide: &points,
            };
            let input = AlignmentInput {
                query: &query,
                query_offset: 0,
                contig: &contig,
                contig_offset: 0,
            };
            let got = fast
                .align_probed(input, Strand::Forward, config, probe)
                .unwrap();
            let exp = oracle.align(input, Strand::Forward, config).unwrap();
            assert_eq!(got, exp);
        }
    }
}
