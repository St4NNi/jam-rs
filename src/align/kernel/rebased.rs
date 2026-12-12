//! The rebased i16 score representation: offsets from a moving base, and when to move it.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::AlignmentConfig;
use super::geometry::{Cell, WaveRange};
use super::waves::WAVE_PAD;

/// Switches and counters that let tests reach the rare paths of the rebased kernel.
#[cfg(test)]
#[derive(Clone, Copy, Debug)]
pub(super) struct TestHooks {
    /// Runs every pass with i32 scores, so tests can compare both widths.
    pub(super) force_i32: bool,
    /// Replaces the rebase limits, so short inputs rebase often.
    pub(super) limits: Option<RebaseLimits>,
    /// Makes a rebased pass report a violation from this wave on.
    pub(super) violation_wave: Option<usize>,
    /// The largest base, shifts and i32 reruns of the passes on this thread.
    pub(super) highest_base: i32,
    pub(super) shifts_up: usize,
    pub(super) shifts_down: usize,
    pub(super) reruns: usize,
}

#[cfg(test)]
impl TestHooks {
    pub(super) const NONE: Self = Self {
        force_i32: false,
        limits: None,
        violation_wave: None,
        highest_base: 0,
        shifts_up: 0,
        shifts_down: 0,
        reruns: 0,
    };
}

#[cfg(test)]
thread_local! {
    pub(super) static TEST_HOOKS: std::cell::Cell<TestHooks> =
        const { std::cell::Cell::new(TestHooks::NONE) };
}

/// Changes the test hooks of this thread.
#[cfg(test)]
pub(super) fn update_hooks(change: impl FnOnce(&mut TestHooks)) {
    let mut hooks = TEST_HOOKS.get();
    change(&mut hooks);
    TEST_HOOKS.set(hooks);
}

/// Largest per-wave score spread the rebased kernel accepts a configuration for.
/// Keeps `low (4_000) - spread >= -12_000 >> LOW_VIOLATION (-30_000)` and `match_score <= 8_000`
/// so `high (24_000) + match_score <= 32_000 < i16::MAX`.
const REBASE_MAX_SPREAD: i64 = 16_000;

/// Sentinel offset of a stored score that is zero, or too far below the base to represent.
pub(super) const OFFSET_FLOOR: i16 = i16::MIN;
/// Bases above this cannot store a zero score exactly, so zero states use `OFFSET_FLOOR`.
pub(super) const SENTINEL_BASE: i32 = 32_768;
/// A winning candidate below this offset, under a sentinel-range base, is not representable.
const LOW_VIOLATION: i32 = -30_000;
/// Wave maxima above `high` move the base up so the maximum lands on `settle`; with a nonzero
/// base, maxima below `low` move it down.
#[derive(Clone, Copy, Debug)]
pub(super) struct RebaseLimits {
    pub(super) high: i32,
    pub(super) settle: i32,
    pub(super) low: i32,
}

const LIMITS: RebaseLimits = RebaseLimits {
    high: 24_000,
    settle: 8_000,
    low: 4_000,
};

/// An i16 offset from a per-pass base. The best scores of a wave lie within the spread that
/// `rebased_local_scores` bounds; a winner outside it sets `RebaseState::violation`.
/// A stored zero is `-base` or `OFFSET_FLOOR`; near high scores only band-edge gap states are zero.
#[derive(Clone, Copy, Debug, bytemuck::Pod, bytemuck::Zeroable)]
#[repr(transparent)]
pub(super) struct Offset16(pub(super) i16);

impl super::waves::WaveScore for Offset16 {
    const LANES: usize = 16;
    const REBASED: bool = true;

    fn read(self, base: i32) -> i32 {
        if self.0 == OFFSET_FLOOR {
            0
        } else {
            i32::from(self.0) + base
        }
    }

    fn write(score: i32, base: i32) -> Self {
        if score <= 0 {
            Self(zero_offset(base))
        } else {
            Self((score - base).clamp(-32_767, 32_767) as i16)
        }
    }

    #[cfg(target_arch = "x86_64")]
    #[inline(always)]
    unsafe fn fill_blocks<const TRACEBACK: bool, const BEST: bool>(
        query: &[u8],
        contig: &[u8],
        config: AlignmentConfig,
        gap_open_score: i32,
        wave: usize,
        span: (usize, usize),
        current_range: WaveRange,
        stride: usize,
        older: super::waves::ScoreWave<'_, Self>,
        previous: super::waves::ScoreWave<'_, Self>,
        current: &mut [Self],
        traceback: &mut [u8],
        wave_base: usize,
        best: &mut super::geometry::BestCell,
        rebase: &mut RebaseState,
    ) -> usize {
        let blocks = super::rebased_avx2::Span {
            query,
            contig,
            config,
            gap_open_score,
            wave,
            span,
            current_range,
            stride,
            older,
            previous,
            wave_base,
        };
        // SAFETY: forwarded from this function's contract.
        unsafe {
            super::rebased_avx2::fill_span16_rebased::<TRACEBACK, BEST>(
                blocks, current, traceback, best, rebase,
            )
        }
    }
}

/// Whether the i16 kernel is exact for this configuration on any window: the scores fit i16 and
/// a wave's spread stays below the bound. Two cells of a wave join through a gap of at most
/// `2 * band + 1` positions, costing at most `open + extend * (2 * band + 1)` plus `match` each.
pub(super) fn rebased_local_scores(config: AlignmentConfig) -> bool {
    let positions = 2 * i64::from(config.band_width) + 2;
    let spread = positions
        .checked_mul(i64::from(config.match_score) + i64::from(config.gap_extend_score).abs())
        .and_then(|spread| {
            spread.checked_add(
                i64::from(config.gap_open_score).abs()
                    + i64::from(config.gap_extend_score).abs()
                    + i64::from(config.mismatch_score).abs(),
            )
        });
    config.validate().is_ok()
        && spread.is_some_and(|spread| spread <= REBASE_MAX_SPREAD)
        && [
            config.match_score,
            config.mismatch_score,
            config.gap_open(),
            config.gap_extend_score,
        ]
        .iter()
        .all(|&score| i16::try_from(score).is_ok())
}

/// The offset that stores a zero score under `base`.
pub(super) fn zero_offset(base: i32) -> i16 {
    (-base).max(i32::from(i16::MIN)) as i16
}

/// Per-pass state of the rebased kernel: the base, and what the current wave shows about it.
pub(super) struct RebaseState {
    pub(super) base: i32,
    /// Largest stored best-state offset and smallest winning raw offset of the vector blocks of
    /// the current wave, as `i16::MIN` and `i16::MAX` when there were none.
    pub(super) vector_max: i32,
    pub(super) vector_low: i32,
    /// The same for scalar cells: largest best-state offset (`i32::MIN` if none).
    scalar_max: i32,
    /// Set when a value is not representable; the pass result must be discarded.
    pub(super) violation: bool,
    /// Whether the current wave tracks its smallest winning candidate: only a base in the
    /// sentinel range can meet an unrepresentable one.
    pub(super) check_low: bool,
    #[cfg(test)]
    limits: RebaseLimits,
}

impl RebaseState {
    pub(super) fn new(base: i32) -> Self {
        Self {
            base,
            vector_max: i32::from(i16::MIN),
            vector_low: i32::from(i16::MAX),
            scalar_max: i32::MIN,
            violation: false,
            check_low: false,
            #[cfg(test)]
            limits: TEST_HOOKS.get().limits.unwrap_or(LIMITS),
        }
    }

    #[inline(always)]
    pub(super) fn limits(&self) -> RebaseLimits {
        #[cfg(test)]
        {
            self.limits
        }
        #[cfg(not(test))]
        {
            LIMITS
        }
    }

    pub(super) fn start_wave(&mut self) {
        self.vector_max = i32::from(i16::MIN);
        self.vector_low = i32::from(i16::MAX);
        self.scalar_max = i32::MIN;
        self.check_low = self.base > SENTINEL_BASE;
    }

    /// Records a scalar cell, whose scores are `cell.scores` in the score domain.
    pub(super) fn scalar_cell(&mut self, cell: &Cell) {
        let best = cell.scores.into_iter().max().unwrap_or(0);
        if best > 0 {
            self.scalar_max = self.scalar_max.max(best - self.base);
        }
        for score in cell.scores {
            if score > 0 {
                let offset = score - self.base;
                if offset > i32::from(i16::MAX)
                    || (self.base > SENTINEL_BASE && offset < LOW_VIOLATION)
                {
                    self.violation = true;
                }
            }
        }
    }

    /// Ends a wave: checks representability and moves the base to keep the wave maximum in range.
    /// `current` and `previous` are the two waves the next wave reads.
    #[inline(always)]
    pub(super) fn finish_wave(
        &mut self,
        current: &mut [Offset16],
        current_range: WaveRange,
        previous: &mut [Offset16],
        previous_range: Option<WaveRange>,
        stride: usize,
    ) {
        let wave_max = if self.vector_max > i32::from(i16::MIN) {
            self.vector_max.max(self.scalar_max)
        } else {
            self.scalar_max
        };
        if self.base > SENTINEL_BASE && self.vector_low < LOW_VIOLATION {
            self.violation = true;
        }
        if self.violation || wave_max == i32::MIN {
            return;
        }
        let limits = self.limits();
        let delta = if wave_max > limits.high {
            wave_max - limits.settle
        } else if self.base > 0 && wave_max < limits.low {
            -(limits.settle - wave_max).min(self.base)
        } else {
            return;
        };
        self.shift(
            current,
            current_range,
            previous,
            previous_range,
            stride,
            delta,
        );
        self.base += delta;
        self.write_pads(current, current_range, stride);
        #[cfg(test)]
        update_hooks(|hooks| {
            hooks.highest_base = hooks.highest_base.max(self.base);
            hooks.shifts_up += usize::from(delta > 0);
            hooks.shifts_down += usize::from(delta < 0);
        });
    }

    /// Sets the spare cells around each plane of `wave` to zero under the current base. The next
    /// wave reads them as its neighbours outside this wave, so they act as absent cells.
    #[inline(always)]
    pub(super) fn write_pads(&self, wave: &mut [Offset16], range: WaveRange, stride: usize) {
        let zero = Offset16(zero_offset(self.base));
        for state in 0..3 {
            wave[state * stride + WAVE_PAD - 1] = zero;
            wave[state * stride + WAVE_PAD + range.width()] = zero;
        }
    }

    /// Re-expresses both waves under a base moved by `delta`: scores stay, offsets move by
    /// `-delta`. Rebases are rare, so this stays out of the inlined wave loop.
    #[cold]
    fn shift(
        &self,
        current: &mut [Offset16],
        current_range: WaveRange,
        previous: &mut [Offset16],
        previous_range: Option<WaveRange>,
        stride: usize,
        delta: i32,
    ) {
        // A zero stored at the floor stays there while the base rises.
        let floor = if delta > 0 {
            OFFSET_FLOOR
        } else {
            zero_offset(self.base + delta)
        };
        for (wave, range) in [(current, Some(current_range)), (previous, previous_range)] {
            let Some(range) = range else { continue };
            for state in 0..3 {
                let first = state * stride + WAVE_PAD;
                for element in &mut wave[first..first + range.width()] {
                    element.0 = if element.0 == OFFSET_FLOOR {
                        floor
                    } else {
                        (i32::from(element.0) - delta)
                            .clamp(i32::from(i16::MIN), i32::from(i16::MAX))
                            as i16
                    };
                }
            }
        }
    }
}
