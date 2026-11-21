//! Exact affine-gap Wavefront Alignment (WFA) for fixed-end global pieces.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::endpoints::AffinePath;
use super::{AlignmentConfig, RawAlignment};
use crate::align::cigar::{MAX_RUN_LENGTH, push_run_len};
use crate::align::{AlignmentError, EditOperation, EditRun};
use std::mem::size_of;

const UNSET: i32 = i32::MIN;
const QUERY_UNKNOWN: u8 = 0;
const CONTIG_UNKNOWN: u8 = 5;
/// Sequence length and penalty cap keeping all `i32` diagonal and span arithmetic overflow-free.
const MAX_WFA_LEN: usize = (i32::MAX / 4) as usize;
const MAX_WFA_PENALTY: i32 = i32::MAX / 4;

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

    fn alloc_slice(&mut self, len: usize, max_pool: usize) -> Option<usize> {
        let off = self.pool.len();
        let needed = off.checked_add(len).filter(|&n| n <= max_pool)?;
        if needed > self.pool.capacity() {
            let cap = self
                .pool
                .capacity()
                .saturating_mul(2)
                .max(needed)
                .min(max_pool);
            self.pool.reserve_exact(cap - off);
        }
        self.pool.resize(needed, UNSET);
        Some(off)
    }

    fn trim_slice(&mut self, off: usize, lo: i32, first: Option<usize>, last: usize) -> WfSlice {
        let Some(first) = first else {
            self.pool.truncate(off);
            return WfSlice::EMPTY;
        };
        if first > 0 {
            self.pool.copy_within(off + first..=off + last, off);
        }
        self.pool.truncate(off + last - first + 1);
        WfSlice(lo + first as i32, lo + last as i32, off as u32)
    }
}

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

fn fold_pair(query: &[u8], contig: &[u8], output: &mut Vec<u8>) {
    let fold = |b: u8, u: u8| match b {
        b'A' | b'a' => 1,
        b'C' | b'c' => 2,
        b'G' | b'g' => 3,
        b'T' | b't' => 4,
        _ => u,
    };
    output.clear();
    let total = query.len() + contig.len();
    if total > output.capacity() {
        output.reserve_exact(total - output.len());
    }
    output.extend(query.iter().map(|&b| fold(b, QUERY_UNKNOWN)));
    output.extend(contig.iter().map(|&b| fold(b, CONTIG_UNKNOWN)));
}

#[inline(always)]
fn extend_lcp(fq: &[u8], fc: &[u8], mut qi: usize, mut ci: usize) -> usize {
    let (start, end) = (qi, qi + (fq.len() - qi).min(fc.len() - ci));
    while let (Some(&a_bytes), Some(&b_bytes)) = (
        fq.get(qi..end).and_then(<[u8]>::first_chunk::<8>),
        fc.get(ci..).and_then(<[u8]>::first_chunk::<8>),
    ) {
        let diff = u64::from_ne_bytes(a_bytes) ^ u64::from_ne_bytes(b_bytes);
        if diff != 0 {
            #[cfg(target_endian = "little")]
            return (qi - start) + (diff.trailing_zeros() / 8) as usize;
            #[cfg(target_endian = "big")]
            return (qi - start) + (diff.leading_zeros() / 8) as usize;
        }
        (qi, ci) = (qi + 8, ci + 8);
    }
    while qi < end && fq[qi] == fc[ci] {
        (qi, ci) = (qi + 1, ci + 1);
    }
    qi - start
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

fn fill_gap(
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
    let len = (hi - lo + 1) as usize;
    let off = t.alloc_slice(len, max_pool)?;
    let (mut first, mut last) = (None, 0usize);
    for idx in 0..len {
        let (k, pk) = (lo + idx as i32, lo + idx as i32 - shift);
        let mut best = UNSET;
        for val in [from_m.get(&t.pool, pk), from_g.get(&t.pool, pk)] {
            if val != UNSET && ((ins && val - k <= m) || (!ins && val < n)) {
                best = best.max(val + i32::from(!ins));
            }
        }
        if best != UNSET {
            t.pool[off + idx] = best;
            first.get_or_insert(idx);
            last = idx;
        }
    }
    Some(t.trim_slice(off, lo, first, last))
}

fn fill_match(
    t: &mut WfaTables,
    (fq, fc): (&[u8], &[u8]),
    (p, max_pool): (GlobalPenalties, usize),
    (s, from_i, from_d, b): (i32, WfSlice, WfSlice, (i32, i32)),
) -> Option<(WfSlice, bool)> {
    let (m, n) = (fq.len() as i32, fc.len() as i32);
    let from_sub = wf_at(&t.m_wf, s, p.mismatch);
    let Some((lo, hi)) = diagonal_span(&[from_sub, from_i, from_d], 0, b) else {
        return Some((WfSlice::EMPTY, false));
    };
    let len = (hi - lo + 1) as usize;
    let off = t.alloc_slice(len, max_pool)?;
    let (mut first, mut last, mut reached) = (None, 0usize, false);
    for idx in 0..len {
        let k = lo + idx as i32;
        let vs = from_sub.get(&t.pool, k);
        let sub = if vs != UNSET && vs < n && vs + 1 - k <= m {
            vs + 1
        } else {
            UNSET
        };
        let raw = sub.max(from_d.get(&t.pool, k)).max(from_i.get(&t.pool, k));
        if raw != UNSET {
            let j = raw + extend_lcp(fq, fc, (raw - k) as usize, raw as usize) as i32;
            t.pool[off + idx] = j;
            first.get_or_insert(idx);
            last = idx;
            if k == n - m && j == n {
                reached = true;
                break;
            }
        }
    }
    Some((t.trim_slice(off, lo, first, last), reached))
}

fn expand_global(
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
    let j0 = extend_lcp(fq, fc, 0, 0) as i32;
    if target_k == 0 && j0 == n {
        return Some(0);
    }
    let wf_cap = max_pen as usize + 1;
    let off0 = (max_pen > 0)
        .then(|| t.alloc_slice(1, max_pool))
        .flatten()?;
    t.pool[off0] = j0;
    t.push_wfs(WfSlice(0, 0, 0), WfSlice::EMPTY, WfSlice::EMPTY, wf_cap);
    for s in 1..=max_pen {
        let dist = (max_pen - s) / p.gap_extend;
        let b = ((target_k - dist).max(-m), (target_k + dist).min(n));
        let i_s = fill_gap(t, p, (m, n, max_pool), (s, true, b))?;
        let d_s = fill_gap(t, p, (m, n, max_pool), (s, false, b))?;
        let (m_s, reached) = fill_match(t, (fq, fc), (p, max_pool), (s, i_s, d_s, b))?;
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
    fold_pair(query, contig, &mut workspace.folded);
    let (fq, fc) = workspace.folded.split_at(m);
    let max_pool_cells = max_pool_cells.min(u32::MAX as usize);
    let Some(opt_s) = expand_global(
        &mut workspace.tables,
        fq,
        fc,
        p,
        max_penalty,
        max_pool_cells,
    ) else {
        return Ok(None);
    };
    let runs = if opt_s == 0 {
        let chunks = (n as u64).div_ceil(u64::from(MAX_RUN_LENGTH)) as usize;
        let mut runs = Vec::with_capacity(chunks);
        push_run_len(&mut runs, EditOperation::Match, n as u64);
        runs
    } else {
        let Some(runs) =
            traceback_global(&workspace.tables, (fq, fc), p, opt_s, n_i32 - m_i32, n_i32)
        else {
            return Ok(None);
        };
        runs
    };
    Ok(Some(AffinePath::new(runs, p.score(m, n, opt_s)?, m, n)))
}

fn traceback_global(
    t: &WfaTables,
    (fq, fc): (&[u8], &[u8]),
    p: GlobalPenalties,
    opt_s: i32,
    tk: i32,
    n: i32,
) -> Option<Vec<EditRun>> {
    let (pool, mut runs) = (&t.pool, Vec::new());
    let (mut s, mut k, mut j, mut state) = (opt_s, tk, n, 0u8);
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
            let reaches_j = |v: i32| {
                v != UNSET
                    && (v == j
                        || (v < j
                            && v + extend_lcp(fq, fc, (v - k) as usize, v as usize) as i32 >= j))
            };
            let (sub_ok, d_ok, i_ok) = (reaches_j(sub_j), reaches_j(d_j), reaches_j(i_j));
            if usize::from(sub_ok) + usize::from(d_ok) + usize::from(i_ok) != 1 {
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
            let alt_reaches = |val: i32| {
                if val == UNSET {
                    return false;
                }
                let next = val + i32::from(state == 1);
                next >= j
                    || (next >= k.max(0)
                        && next < j
                        && next + extend_lcp(fq, fc, (next - k) as usize, next as usize) as i32
                            >= j)
            };
            if from_m == from_g || (from_g && alt_reaches(m_val)) || (from_m && alt_reaches(g_val))
            {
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
    global_runs_unambiguous(fq, fc, &runs).then_some(runs)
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

fn fill_local_gap(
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
    let len = (hi - lo + 1) as usize;
    let off = t.alloc_slice(len, max_pool)?;
    let (mut first, mut last) = (None, 0usize);
    let min_i = s / p.sm + 1;
    for idx in 0..len {
        let k = lo + idx as i32;
        let pk = k - shift;
        let i_max = m.min(n - k);
        let mut best = UNSET;
        for val in [from_m.get(&t.pool, pk), from_g.get(&t.pool, pk)] {
            if val != UNSET {
                let next = val + i32::from(ins);
                if next >= min_i && next <= i_max {
                    best = best.max(next);
                }
            }
        }
        if best != UNSET {
            t.pool[off + idx] = best;
            first.get_or_insert(idx);
            last = idx;
        }
    }
    Some(t.trim_slice(off, lo, first, last))
}

#[allow(clippy::too_many_arguments)]
fn fill_local_match(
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
    let len = (hi - lo + 1) as usize;
    let off = t.alloc_slice(len, max_pool)?;
    let (mut first, mut last) = (None, 0usize);
    let min_i = s / p.sm + 1;
    for idx in 0..len {
        let k = lo + idx as i32;
        let i_max = m.min(n - k);
        let vs = from_sub.get(&t.pool, k);
        let sub = if vs != UNSET && vs + 1 >= min_i && vs < i_max {
            vs + 1
        } else {
            UNSET
        };
        let raw = sub.max(from_d.get(&t.pool, k)).max(from_i.get(&t.pool, k));
        let i_end = if raw != UNSET {
            raw + extend_lcp(fq, fc, raw as usize, (raw + k) as usize) as i32
        } else if let Some(i_start) = start_row
            && i_start >= (-k).max(0)
            && i_start < i_max
            && fq[i_start as usize] == fc[(i_start + k) as usize]
        {
            i_start + extend_lcp(fq, fc, i_start as usize, (i_start + k) as usize) as i32
        } else {
            UNSET
        };
        if i_end != UNSET {
            t.pool[off + idx] = i_end;
            first.get_or_insert(idx);
            last = idx;
            let score = p.sm * i_end - s;
            best.consider(score, i_end, i_end + k, s, k);
        }
    }
    Some(t.trim_slice(off, lo, first, last))
}

fn expand_local(
    t: &mut WfaTables,
    (fq, fc): (&[u8], &[u8]),
    p: LocalPenalties,
    (k_lo, k_hi): (i32, i32),
    max_pen: i32,
    max_pool: usize,
) -> Option<LocalBest> {
    let (m, n) = (fq.len() as i32, fc.len() as i32);
    if k_hi < 0 && i64::from(max_pen) < i64::from(p.sm) * i64::from(-k_hi) {
        return None;
    }
    t.clear();
    let wf_cap = max_pen as usize + 1;
    let (mut best, mut proven) = (LocalBest::default(), false);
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
                fill_local_gap(t, p, (m, n, max_pool), (s, true, b))?,
                fill_local_gap(t, p, (m, n, max_pool), (s, false, b))?,
            )
        };
        let m_s = fill_local_match(t, (fq, fc), p, max_pool, s, (i_s, d_s), b, &mut best)?;
        t.push_wfs(m_s, i_s, d_s, wf_cap);
    }
    let complete = proven
        || (best.score > 0
            && i64::from(p.sm) * i64::from(m) - i64::from(max_pen) - 1 < i64::from(best.score));
    (complete && best.score > 0).then_some(best)
}

/// Computes the exact banded local affine alignment matching the DP kernel, or returns `Ok(None)`
/// when edits exceed `max_penalty`, wavefront storage exceeds `max_pool_cells`, or an ambiguous
/// traceback tie asks the banded DP kernel to decide.
pub(in crate::align) fn wfa_local(
    workspace: &mut WfaWorkspace,
    query: &[u8],
    contig: &[u8],
    config: AlignmentConfig,
    max_penalty: i32,
    max_pool_cells: usize,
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
    fold_pair(query, contig, &mut workspace.folded);
    let (fq, fc) = workspace.folded.split_at(m);
    let Some(best) = expand_local(
        &mut workspace.tables,
        (fq, fc),
        p,
        (k_lo, k_hi),
        max_penalty,
        max_pool_cells,
    ) else {
        return Ok(None);
    };
    let Some((start_i, start_j, runs)) = traceback_local(&workspace.tables, (fq, fc), p, best)
    else {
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
    }))
}

fn traceback_local(
    t: &WfaTables,
    (fq, fc): (&[u8], &[u8]),
    p: LocalPenalties,
    best: LocalBest,
) -> Option<(usize, usize, Vec<EditRun>)> {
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
            let reaches_i = |v: i32| {
                v != UNSET
                    && (v == i
                        || (v < i
                            && v + extend_lcp(fq, fc, v as usize, (v + k) as usize) as i32 >= i))
            };
            let fresh_reaches = s % p.sm == 0 && {
                let st = s / p.sm;
                st >= (-k).max(0)
                    && st < i
                    && st + extend_lcp(fq, fc, st as usize, (st + k) as usize) as i32 >= i
            };
            let (sub_ok, d_ok, i_ok) = (reaches_i(sub_i), reaches_i(d_i), reaches_i(i_i));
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
            let alt_reaches = |val: i32| {
                if val == UNSET {
                    return false;
                }
                let next = val + i32::from(state == 2);
                next >= i
                    || (next >= (-k).max(0)
                        && next < i
                        && next + extend_lcp(fq, fc, next as usize, (next + k) as usize) as i32
                            >= i)
            };
            if from_m == from_g || (from_g && alt_reaches(m_val)) || (from_m && alt_reaches(g_val))
            {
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
