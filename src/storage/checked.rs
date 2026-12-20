//! A source whose S3 object is checked once per process, and that fails after a change.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::etags::{Start, changed_error};
use super::{ReadAt, ReadCost, S3Object};
use std::io;
use std::ops::Range;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};

/// A source that reads `object` through other layers (pins, the block cache). Those can answer
/// without a request, so the first read also checks the object with one byte, beside its own
/// work. After any object was found replaced, every read fails: open the shard again.
pub struct Checked {
    inner: Arc<dyn ReadAt>,
    object: Arc<S3Object>,
    changes: u64,
    passed: AtomicBool,
}

impl Checked {
    /// Reads `inner`, which reads `object`.
    pub fn new(inner: Arc<dyn ReadAt>, object: Arc<S3Object>) -> Self {
        let changes = object.bound().unwrap_or_else(|| object.changes());
        Self {
            inner,
            object,
            changes,
            passed: AtomicBool::new(false),
        }
    }
}

impl ReadAt for Checked {
    fn read_exact_at(&self, offset: u64, buffer: &mut [u8]) -> io::Result<()> {
        if self.object.changes() != self.changes {
            return Err(changed_error());
        }
        if self.passed.load(Ordering::Acquire) {
            return self.inner.read_exact_at(offset, buffer);
        }
        let latch = match self.object.begin_check() {
            Start::Passed => {
                self.passed.store(true, Ordering::Release);
                return self.inner.read_exact_at(offset, buffer);
            }
            Start::Run(latch) => {
                self.object.run_check(&latch);
                latch
            }
            Start::Wait(latch) => {
                // Without a known ETag the block keys are not known yet.
                if !self.object.is_known() {
                    latch.wait()?;
                }
                latch
            }
        };
        let read = self.inner.read_exact_at(offset, buffer);
        latch.wait()?;
        self.passed.store(true, Ordering::Release);
        read
    }

    fn size(&self) -> u64 {
        self.inner.size()
    }

    fn version(&self) -> io::Result<u64> {
        if self.object.changes() != self.changes {
            return Err(changed_error());
        }
        self.inner.version()
    }

    fn will_need(&self, offset: u64, length: u64) {
        self.inner.will_need(offset, length);
    }

    fn will_need_kept(&self, offset: u64, length: u64, keep: &[Range<u64>]) {
        self.inner.will_need_kept(offset, length, keep);
    }

    fn kernel_advice(&self) -> bool {
        self.inner.kernel_advice()
    }

    fn read_cost(&self) -> ReadCost {
        self.inner.read_cost()
    }

    fn with_mapped(&self, offset: u64, length: u64, visit: &mut dyn FnMut(&[u8])) -> bool {
        if self.object.changes() != self.changes || !self.passed.load(Ordering::Acquire) {
            return false;
        }
        self.inner.with_mapped(offset, length, visit)
    }

    fn read_cost_at(&self, offset: u64, length: u64) -> ReadCost {
        self.inner.read_cost_at(offset, length)
    }

    fn with_warm_mapped(&self, offset: u64, length: u64, visit: &mut dyn FnMut(&[u8])) -> bool {
        if self.object.changes() != self.changes || !self.passed.load(Ordering::Acquire) {
            return false;
        }
        self.inner.with_warm_mapped(offset, length, visit)
    }

    fn read_ranges_at(&self, ranges: &mut [(u64, &mut [u8])]) -> io::Result<()> {
        if self.object.changes() != self.changes {
            return Err(changed_error());
        }
        if self.passed.load(Ordering::Acquire) {
            return self.inner.read_ranges_at(ranges);
        }
        let latch = match self.object.begin_check() {
            Start::Passed => {
                self.passed.store(true, Ordering::Release);
                return self.inner.read_ranges_at(ranges);
            }
            Start::Run(latch) => {
                self.object.run_check(&latch);
                latch
            }
            Start::Wait(latch) => {
                if !self.object.is_known() {
                    latch.wait()?;
                }
                latch
            }
        };
        let read = self.inner.read_ranges_at(ranges);
        latch.wait()?;
        self.passed.store(true, Ordering::Release);
        read
    }

    fn prefers_batched_reads(&self, offset: u64, length: u64) -> bool {
        if self.object.changes() != self.changes || !self.passed.load(Ordering::Acquire) {
            return false;
        }
        self.inner.prefers_batched_reads(offset, length)
    }

    fn is_memory_backed(&self) -> bool {
        self.inner.is_memory_backed()
    }

    fn memory_backed_at(&self, offset: u64, length: u64) -> bool {
        self.inner.memory_backed_at(offset, length)
    }
}
