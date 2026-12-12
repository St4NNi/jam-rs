//! Searches of several shards at the same time, whose results are written in shard order.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use std::collections::BTreeMap;
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::mpsc;
use std::thread;

/// Runs `run(index)` for each index of `0..count` on a thread of its own, at most `at_once` at
/// the same time, and calls `write(index, result)` in index order. A run that panicked gives
/// `write` an error. The first error of `write` is returned once the running ones end.
pub fn in_order<T: Send, E>(
    count: usize,
    at_once: usize,
    run: impl Fn(usize) -> T + Sync,
    mut write: impl FnMut(usize, thread::Result<T>) -> Result<(), E>,
) -> Result<(), E> {
    let run = &run;
    let cursor = AtomicUsize::new(0);
    thread::scope(|scope| {
        let (done, results) = mpsc::channel();
        for _ in 0..at_once.max(1).min(count) {
            let done = done.clone();
            let cursor = &cursor;
            scope.spawn(move || {
                loop {
                    let index = cursor.fetch_add(1, Ordering::Relaxed);
                    if index >= count {
                        break;
                    }
                    let result = catch_unwind(AssertUnwindSafe(|| run(index)));
                    if done.send((index, result)).is_err() {
                        break;
                    }
                }
            });
        }
        drop(done);
        let mut ready = BTreeMap::new();
        let mut next = 0;
        for (index, result) in results {
            ready.insert(index, result);
            while let Some(result) = ready.remove(&next) {
                write(next, result)?;
                next += 1;
            }
        }
        Ok(())
    })
}

/// Runs `work` on `pool` when given, else on the current thread pool.
pub fn install<T: Send>(pool: Option<&rayon::ThreadPool>, work: impl FnOnce() -> T + Send) -> T {
    match pool {
        Some(pool) => pool.install(work),
        None => work(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::time::Duration;

    #[test]
    fn completion_starts_next() {
        let together = std::sync::Barrier::new(2);
        let mut written = Vec::new();
        in_order(
            4,
            2,
            |index| {
                if index == 0 || index == 2 {
                    together.wait();
                }
                if index == 3 {
                    panic!("shard failed");
                }
                index
            },
            |index, result| {
                assert_eq!(written.len(), index);
                written.push(result.ok());
                Ok::<_, ()>(())
            },
        )
        .unwrap();
        assert_eq!(written, [Some(0), Some(1), Some(2), None]);
    }

    /// Later runs end first, yet the results come in order, and at most `at_once` run at once.
    #[test]
    fn results_in_order() {
        let (active, peak) = (AtomicUsize::new(0), AtomicUsize::new(0));
        let mut seen = Vec::new();
        let run = |index: usize| {
            let now = active.fetch_add(1, Ordering::SeqCst) + 1;
            peak.fetch_max(now, Ordering::SeqCst);
            thread::sleep(Duration::from_millis(20 - 2 * index as u64));
            active.fetch_sub(1, Ordering::SeqCst);
            index * 10
        };
        let write = |index, result: thread::Result<usize>| {
            seen.push((index, result.unwrap()));
            Ok::<_, ()>(())
        };
        in_order(8, 3, run, write).unwrap();
        let expected: Vec<(usize, usize)> = (0..8).map(|index| (index, index * 10)).collect();
        assert_eq!(seen, expected);
        assert_eq!(peak.load(Ordering::SeqCst), 3);
        let failed = in_order(4, 2, |index| index, |index, _| Err(index));
        assert_eq!(failed, Err(0));
    }
}
