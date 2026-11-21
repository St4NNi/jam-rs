//! Exact affine-gap Wavefront Alignment (WFA) for fixed-end global pieces.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::AlignmentConfig;
use super::endpoints::AffinePath;
use crate::align::{AlignmentError, EditOperation, EditRun};
use std::mem::size_of;

const UNSET: i32 = i32::MIN;
const QUERY_UNKNOWN: u8 = 0;
const CONTIG_UNKNOWN: u8 = 5;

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
    (s >= delta)
        .then(|| wf[(s - delta) as usize])
        .unwrap_or(WfSlice::EMPTY)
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
    while qi + 8 <= end {
        let a = u64::from_ne_bytes(fq[qi..qi + 8].try_into().unwrap());
        let b = u64::from_ne_bytes(fc[ci..ci + 8].try_into().unwrap());
        let diff = a ^ b;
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
    if length == 0 {
        return;
    }
    if let Some(last) = runs.last_mut()
        && last.operation == operation
    {
        last.length += length;
    } else {
        runs.push(EditRun { operation, length });
    }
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
            if val != UNSET && ((ins && val - k <= m) || (!ins && val + 1 <= n)) {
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
        let sub = if vs != UNSET && vs + 1 <= n && vs + 1 - k <= m {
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
        let length = u32::try_from(bases).map_err(|_| AlignmentError::RunTooLong)?;
        let ext = config
            .gap_extend_score
            .saturating_mul(i32::try_from(bases).unwrap_or(i32::MAX));
        let runs = vec![EditRun { operation, length }];
        return Ok(Some(AffinePath::new(
            runs,
            config.gap_open_score.saturating_add(ext),
            m,
            n,
        )));
    }
    let Some(p) = (max_penalty >= 0 && max_pool_cells > 0)
        .then(|| GlobalPenalties::from_config(config))
        .flatten()
    else {
        return Ok(None);
    };
    let (Ok(m_i32), Ok(n_i32)) = (i32::try_from(m), i32::try_from(n)) else {
        return Ok(None);
    };
    let diff = m.abs_diff(n) as i64;
    if diff > 0 && i64::from(p.gap_open) + diff * i64::from(p.gap_extend) > i64::from(max_penalty) {
        return Ok(None);
    }
    fold_pair(query, contig, &mut workspace.folded);
    let (fq, fc) = workspace.folded.split_at(m);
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
        let length = u32::try_from(n).map_err(|_| AlignmentError::RunTooLong)?;
        vec![EditRun {
            operation: EditOperation::Match,
            length,
        }]
    } else {
        traceback_global(&workspace.tables, p, opt_s, n_i32 - m_i32, n_i32)?
    };
    Ok(Some(AffinePath::new(runs, p.score(m, n, opt_s)?, m, n)))
}

fn traceback_global(
    t: &WfaTables,
    p: GlobalPenalties,
    opt_s: i32,
    tk: i32,
    n: i32,
) -> Result<Vec<EditRun>, AlignmentError> {
    let (pool, mut runs) = (&t.pool, Vec::new());
    let (mut s, mut k, mut j, mut state) = (opt_s, tk, n, 0u8);
    loop {
        if state == 0 {
            if s == 0 {
                push_run_rev(&mut runs, EditOperation::Match, j as u32);
                break;
            }
            let sub = wf_at(&t.m_wf, s, p.mismatch).get(pool, k);
            let sub_j = if sub != UNSET && sub + 1 <= j {
                sub + 1
            } else {
                UNSET
            };
            let (d_j, i_j) = (
                t.d_wf[s as usize].get(pool, k),
                t.i_wf[s as usize].get(pool, k),
            );
            let raw = sub_j.max(d_j).max(i_j);
            if raw == UNSET || raw > j {
                return Err(AlignmentError::InvalidTraceback);
            }
            push_run_rev(&mut runs, EditOperation::Match, (j - raw) as u32);
            j = raw;
            if sub_j == j {
                push_run_rev(&mut runs, EditOperation::Substitution, 1);
                (s, j) = (s - p.mismatch, j - 1);
            } else {
                state = if d_j == j { 1 } else { 2 };
            }
        } else {
            let (op, pk, pj, wf) = if state == 1 {
                (EditOperation::Deletion, k - 1, j - 1, &t.d_wf)
            } else {
                (EditOperation::Insertion, k + 1, j, &t.i_wf)
            };
            push_run_rev(&mut runs, op, 1);
            if wf_at(&t.m_wf, s, p.gap_first).get(pool, pk) == pj {
                (s, k, j, state) = (s - p.gap_first, pk, pj, 0);
            } else if wf_at(wf, s, p.gap_extend).get(pool, pk) == pj {
                (s, k, j) = (s - p.gap_extend, pk, pj);
            } else {
                return Err(AlignmentError::InvalidTraceback);
            }
        }
    }
    runs.reverse();
    Ok(runs)
}

#[cfg(test)]
#[path = "wfa_tests.rs"]
mod tests;
