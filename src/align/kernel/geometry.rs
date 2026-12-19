//! The shape of the band in anti-diagonal waves, and the cell states of the local recurrence.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

// Wave `w` holds the cells with `row + column = w` (row: query, column: contig); a cell lies in
// the band when `|column - row - diagonal_offset| <= band_width`.

use super::AlignmentConfig;

/// The state of a cell that pairs a query base with a contig base.
pub(super) const MATCH: u8 = 0;
/// The state of a cell that ends in contig bases only (CIGAR `D`).
pub(super) const DELETION: u8 = 1;
/// The state of a cell that ends in query bases only (CIGAR `I`).
pub(super) const INSERTION: u8 = 2;
/// The traceback mark of a cell where a local alignment starts.
pub(super) const START: u8 = 3;
/// The state of no candidate; it loses every tie.
pub(super) const UNREACHABLE: u8 = 4;

/// Gotoh-H traceback bitflags: H winning state and gap extension/opening comparisons.
pub(super) const GOTOH_D_WIN: u8 = 1 << 0;
pub(super) const GOTOH_I_WIN: u8 = 1 << 1;
pub(super) const GOTOH_ZERO: u8 = 1 << 2;
pub(super) const GOTOH_D_EXT: u8 = 1 << 3;
pub(super) const GOTOH_D_OPEN: u8 = 1 << 4;
pub(super) const GOTOH_I_EXT: u8 = 1 << 5;

/// Score wave ranges carried into the next wave, saved at each resident chunk start.
#[derive(Clone, Copy, Debug, Default)]
pub(super) struct WaveCarry {
    pub(super) older: Option<WaveRange>,
    pub(super) previous: Option<WaveRange>,
    /// Base of the rebased i16 planes: a stored offset `o` is the score `o + base`. Zero for the
    /// other element types.
    pub(super) base: i32,
    /// Whether plane 0 of `older` / `previous` holds `H = max(M, D, I)` rather than `M`.
    pub(super) older_h: bool,
    pub(super) prev_h: bool,
}

/// The inclusive rows of one wave inside the band.
#[derive(Clone, Copy, Debug)]
pub(super) struct WaveRange {
    pub(super) start: usize,
    pub(super) end: usize,
}

impl WaveRange {
    /// The number of rows.
    pub(super) fn width(self) -> usize {
        self.end - self.start + 1
    }

    pub(super) fn contains(self, row: usize) -> bool {
        row >= self.start && row <= self.end
    }
}

/// The first and last wave with a cell in the band, if any.
pub(super) fn wave_bounds(
    query_len: usize,
    contig_len: usize,
    config: AlignmentConfig,
) -> Option<(usize, usize)> {
    // For 0<=i<=m, 0<=j<=n and d-b<=j-i<=d+b, extrema of i+j are these
    // clipped bounds. Interior waves can still be empty, notably for a zero-width band.
    let m = i128::try_from(query_len).ok()?;
    let n = i128::try_from(contig_len).ok()?;
    let d = i128::from(config.diagonal_offset);
    let b = i128::from(config.band_width);
    let low = d.checked_sub(b)?;
    let high = d.checked_add(b)?;
    let first = 0.max(low).max(high.checked_neg()?);
    let last = m
        .checked_add(n)?
        .min(m.checked_mul(2)?.checked_add(high)?)
        .min(n.checked_mul(2)?.checked_sub(low)?);
    (first <= last).then_some((usize::try_from(first).ok()?, usize::try_from(last).ok()?))
}

const SMALL: u64 = 1 << 60;

/// Cell count and widest anti-diagonal, including the zero row and column.
pub(super) fn band_shape(
    query_len: usize,
    contig_len: usize,
    config: AlignmentConfig,
) -> Option<(usize, usize)> {
    let m = query_len as i128;
    let n = contig_len as i128;
    let d = i128::from(config.diagonal_offset);
    let b = i128::from(config.band_width);
    let low = (d - b).max(-m);
    let high = (d + b).min(n);
    if low > high || m.max(n).max(d.abs()) >= i128::from(SMALL) {
        return Some((0, 0));
    }
    // Reflect the row so j-i <= k becomes x+y <= m+k. Subtract the triangles
    // beyond either edge. The two excluded corners cannot overlap for k <= n.
    let triangle = |t: i128| t.max(0) * (t + 1).max(0) / 2;
    let through = |k| triangle(m + k + 1) - triangle(k) - triangle(m + k - n);
    let total = through(high) - through(low - 1);
    // Each step along a wave consumes one row, one column and two diagonals.
    let width = 1 + m.min(n).min((high - low) / 2);
    Some((usize::try_from(total).ok()?, width as usize))
}

/// Exact narrowed band from any legal alignment score `score` inside `config`'s band.
/// Every path scoring `>= score` pairs at least `ceil(score / match_score)` bases, so it stays
/// inside `[p - m, n - p]`. Preserves even span inside the original band to exclude outer cells.
pub(super) fn narrow_band(
    query_len: usize,
    contig_len: usize,
    config: AlignmentConfig,
    score: i32,
) -> AlignmentConfig {
    if score <= 0
        || config.match_score <= 0
        || config.mismatch_score > 0
        || config.gap_open_score > 0
        || config.gap_extend_score > 0
        || (query_len as u64) >= SMALL
        || (contig_len as u64) >= SMALL
    {
        return config;
    }
    let m = query_len as i64;
    let n = contig_len as i64;
    let b = i64::from(config.band_width);
    let (Some(band_lo), Some(band_hi)) = (
        config.diagonal_offset.checked_sub(b),
        config.diagonal_offset.checked_add(b),
    ) else {
        return config;
    };
    let reward = i64::from(config.match_score);
    let paired = (i64::from(score) + reward - 1) / reward;
    let mut lo = band_lo.max(-m).max(paired - m);
    let mut hi = band_hi.min(n).min(n - paired);
    if lo > hi {
        return config;
    }
    if ((hi - lo) & 1) != 0 {
        if hi < band_hi {
            hi += 1;
        } else if lo > band_lo {
            lo -= 1;
        } else {
            return config;
        }
    }
    let half = (hi - lo) / 2;
    if half < b {
        AlignmentConfig {
            band_width: half as u32,
            diagonal_offset: lo + half,
            ..config
        }
    } else {
        config
    }
}

/// The rows of `wave` inside the band, if any.
#[inline]
pub(super) fn wave_range(
    query_len: usize,
    contig_len: usize,
    config: AlignmentConfig,
    wave: usize,
) -> Option<WaveRange> {
    // Below this every intermediate value fits i64. No slice in memory comes near it, and a
    // diagonal this far off holds no cell of a slice that does fit.
    let diagonal = config.diagonal_offset;
    if (query_len as u64) >= SMALL
        || (contig_len as u64) >= SMALL
        || (wave as u64) >= SMALL
        || diagonal.unsigned_abs() >= SMALL
    {
        return None;
    }
    let (query_len, contig_len, wave) = (query_len as i64, contig_len as i64, wave as i64);
    let band = i64::from(config.band_width);
    // ceil(x / 2) is -floor(-x / 2), and an arithmetic shift floors.
    let lower = 0
        .max(wave - contig_len)
        .max(-((diagonal + band - wave) >> 1));
    let upper = query_len.min(wave).min((wave - (diagonal - band)) >> 1);
    (lower <= upper).then_some(WaveRange {
        start: lower as usize,
        end: upper as usize,
    })
}

/// The three state scores of one cell and the state each came from.
#[derive(Clone, Copy, Debug, Default)]
pub(super) struct Cell {
    pub(super) scores: [i32; 3],
    pub(super) previous: [u8; 3],
}

/// The best cell so far: the highest score, then the smallest (row, column), so the
/// result does not depend on the order the cells are visited in.
#[derive(Clone, Copy, Debug, Default)]
pub(super) struct BestCell {
    pub(super) score: i32,
    pub(super) query_index: usize,
    pub(super) contig_index: usize,
    pub(super) state: u8,
    /// Maximum `(M, D, I)` scores reached on the final query row during score-only passes.
    pub(super) exit_scores: [i32; 3],
}

impl BestCell {
    // A gap never beats its predecessor, which also wins a tie by its earlier coordinates.
    #[inline(always)]
    pub(super) fn consider_match(&mut self, query_index: usize, contig_index: usize, score: i32) {
        if score > self.score
            || (score == self.score
                && score > 0
                && (query_index, contig_index) < (self.query_index, self.contig_index))
        {
            self.score = score;
            self.query_index = query_index;
            self.contig_index = contig_index;
            self.state = MATCH;
        }
    }
}

/// The highest positive candidate, ties going to the smaller state; `(0, UNREACHABLE)` if none
/// is positive.
pub(super) fn choose<const N: usize>(values: [(i32, u8); N]) -> (i32, u8) {
    values.into_iter().fold((0, UNREACHABLE), |best, value| {
        if value.0 > best.0 || (value.0 == best.0 && value.1 < best.1) {
            value
        } else {
            best
        }
    })
}

/// The best of the three state scores of a cell.
pub(super) fn best_score(scores: [i32; 3]) -> (i32, u8) {
    choose([
        (scores[MATCH as usize], MATCH),
        (scores[DELETION as usize], DELETION),
        (scores[INSERTION as usize], INSERTION),
    ])
}

/// Positive gaps come from positive scores. A match from zero records START, so the
/// traceback only needs the two predecessor bits of each state.
pub(super) fn encode_traceback(cell: Cell) -> u8 {
    let [matched, deleted, inserted] = cell.previous;
    matched | (deleted << 2) | (inserted << 4)
}

/// The state that `state` of a traceback cell came from.
pub(super) fn traceback_previous(traceback: u8, state: u8) -> u8 {
    (traceback >> (2 * state)) & 3
}

/// Decodes the winning state of `H = max(M, D, I)` (or `START` when `H == 0`) from Gotoh-H flags.
#[inline(always)]
pub(super) fn gotoh_h_state(flags: u8) -> u8 {
    if flags & GOTOH_ZERO != 0 {
        START
    } else if flags & GOTOH_I_WIN != 0 {
        INSERTION
    } else if flags & GOTOH_D_WIN != 0 {
        DELETION
    } else {
        MATCH
    }
}
