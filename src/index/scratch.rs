//! Borrowed reads of index sources: the bytes that a mapped source lends, else one read into a
//! buffer of the calling thread.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::IndexError;
use crate::storage::{ReadAt, ReadCost};
use std::cell::RefCell;
use std::ops::Range;

/// Reads up to this long go through the stack instead of the buffer of the thread.
const STACK_BYTES: usize = 16 << 10;

thread_local! {
    static BUFFER: RefCell<Vec<u8>> = const { RefCell::new(Vec::new()) };
}

#[cfg(test)]
thread_local! {
    /// Set by tests that read a mapped source as one that does not map.
    pub(super) static SKIP_MMAP: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Whether `source` may lend its bytes by `with_mapped` instead of copying them into a buffer.
pub(super) fn use_mmap(source: &dyn ReadAt) -> bool {
    #[cfg(test)]
    if SKIP_MMAP.with(std::cell::Cell::get) {
        return false;
    }
    source.read_cost() == ReadCost::Local
}

/// Gives the bytes `range` of `source` to `visit`: lent when the source maps them, else read
/// once, where `prefix` holds those at the start that the caller read before.
pub(super) fn with_bytes<T>(
    source: &dyn ReadAt,
    range: Range<u64>,
    prefix: &[u8],
    mut visit: impl FnMut(&[u8]) -> Result<T, IndexError>,
) -> Result<T, IndexError> {
    let length = range.end - range.start;
    if use_mmap(source) {
        let mut mapped = None;
        if source.with_mapped(range.start, length, &mut |bytes| {
            mapped = Some(visit(bytes));
        }) && let Some(result) = mapped
        {
            return result;
        }
    }
    let damaged = || IndexError::format("stored range");
    let length = usize::try_from(length).map_err(|_| damaged())?;
    let mut fill = |bytes: &mut [u8]| {
        bytes[..prefix.len()].copy_from_slice(prefix);
        let left = &mut bytes[prefix.len()..];
        source.read_exact_at(range.start + prefix.len() as u64, left)?;
        visit(bytes)
    };
    if length <= STACK_BYTES {
        return fill(&mut [0u8; STACK_BYTES][..length]);
    }
    let grow = |buffer: &mut Vec<u8>| {
        let more = length.saturating_sub(buffer.len());
        buffer.try_reserve_exact(more).map_err(|_| damaged())?;
        buffer.resize(length.max(buffer.len()), 0);
        Ok::<_, IndexError>(())
    };
    BUFFER.with(|cell| match cell.try_borrow_mut() {
        Ok(mut buffer) => {
            grow(&mut buffer)?;
            fill(&mut buffer[..length])
        }
        // A read within a visit takes a buffer of its own.
        Err(_) => {
            let mut buffer = Vec::new();
            grow(&mut buffer)?;
            fill(&mut buffer)
        }
    })
}
