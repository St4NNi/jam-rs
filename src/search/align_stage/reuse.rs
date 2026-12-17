//! Exact-input reuse of stage 3 across the entries of one search: contigs whose complete window
//! input is equal byte for byte are aligned once, and the others take that result.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::AlignWork;
use crate::align::Interval;
use crate::decide::Fragment;
use crate::storage::lock;
use std::hash::BuildHasher;
use std::ops::Range;
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};

/// The complete input of one contig of an entry that its alignment depends on within one
/// search, which fixes the query, settings and rule: the merged window spans, whether each ends
/// at the contig end, and the window bases as read, ambiguity bytes included.
#[derive(Debug, Eq, Hash, PartialEq)]
pub(super) struct ContigInput {
    pub spans: Vec<Range<u64>>,
    pub at_end: Vec<bool>,
    pub bases: Vec<Vec<u8>>,
}

impl ContigInput {
    /// The bases read for `span`, when it is one of the spans.
    pub fn bases_of(&self, span: &Range<u64>) -> Option<&[u8]> {
        let at = self.spans.iter().position(|known| known == span)?;
        Some(&self.bases[at])
    }

    fn bytes(&self) -> usize {
        self.bases.iter().map(Vec::len).sum::<usize>() + 32 * self.spans.len()
    }
}

/// What aligning one contig gave, with everything the entry takes from it: the work and reach
/// of its preparation, its fragments (on the contig of the one that aligned it), the work of
/// aligning and the bytes its fragments needed.
#[derive(Debug)]
pub(super) struct Reused {
    pub prepare_work: AlignWork,
    pub reach: Option<Vec<Interval>>,
    pub prepared_bytes: usize,
    pub fragments: Vec<Fragment>,
    pub finish_work: AlignWork,
    pub needed: usize,
}

impl Reused {
    /// The fragments on contig `contig` of the entry that takes them.
    pub fn fragments_on(&self, contig: u32) -> Vec<Fragment> {
        let mut fragments = self.fragments.clone();
        for fragment in &mut fragments {
            fragment.contig_index = contig;
        }
        fragments
    }
}

/// The results of contigs aligned in one search by their complete input. A hash only nominates
/// a class: every claim compares the input itself. Only closed contigs, which neither grew a
/// window nor failed, are kept, as their alignment examined nothing beyond the input.
pub(crate) struct ExactReuse {
    classes: Mutex<crate::FastMap<u64, Vec<Class>>>,
    /// Bytes of inputs and fragments that the classes may hold.
    budget: usize,
    held: AtomicUsize,
    counts: [AtomicU64; 4],
}

/// One class of equal inputs: aligned by its leader now, or done.
struct Class {
    input: Arc<ContigInput>,
    done: Option<Arc<Reused>>,
}

/// How often claims led, hit a done class, found a class being aligned, or went their own way
/// as the budget was spent.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub(crate) struct ReuseCounts {
    pub leads: u64,
    pub hits: u64,
    pub busy: u64,
    pub own: u64,
}

impl ReuseCounts {
    /// Adds the counts of another search.
    pub(crate) fn add(&mut self, other: &Self) {
        self.leads += other.leads;
        self.hits += other.hits;
        self.busy += other.busy;
        self.own += other.own;
    }
}

impl ExactReuse {
    /// Reuse within `budget` bytes of kept inputs and fragments.
    pub(crate) fn new(budget: usize) -> Self {
        Self {
            classes: Mutex::default(),
            budget,
            held: AtomicUsize::new(0),
            counts: Default::default(),
        }
    }

    /// The reuse of a search with a stage 3 memory budget of `memory` bytes.
    pub(crate) fn for_search(memory: u64) -> Self {
        let budget = (memory / 16).clamp(16 << 20, 256 << 20);
        Self::new(usize::try_from(budget).unwrap_or(256 << 20))
    }

    pub(crate) fn counts(&self) -> ReuseCounts {
        let [leads, hits, busy, own] = self.counts.each_ref().map(|c| c.load(Ordering::Relaxed));
        ReuseCounts {
            leads,
            hits,
            busy,
            own,
        }
    }

    /// Claims the class of `input`: its result when done, the lead when new, else nothing.
    pub(super) fn claim(&self, input: ContigInput) -> Claim<'_> {
        let key = foldhash::fast::FixedState::default().hash_one(&input);
        let input = Arc::new(input);
        let mut classes = lock(&self.classes);
        let found = classes.get(&key).and_then(|list| {
            list.iter()
                .find(|class| *class.input == *input)
                .map(|class| class.done.clone())
        });
        let kind = match found {
            Some(Some(done)) => ClaimKind::Hit(done),
            Some(None) => ClaimKind::Busy,
            None if self.held.load(Ordering::Relaxed) + input.bytes() > self.budget => {
                ClaimKind::Own
            }
            None => {
                self.held.fetch_add(input.bytes(), Ordering::Relaxed);
                let class = Class {
                    input: input.clone(),
                    done: None,
                };
                classes.entry(key).or_default().push(class);
                ClaimKind::Lead(Lead {
                    reuse: self,
                    key,
                    input: input.clone(),
                    filled: false,
                })
            }
        };
        let slot = match kind {
            ClaimKind::Lead(_) => 0,
            ClaimKind::Hit(_) => 1,
            ClaimKind::Busy => 2,
            ClaimKind::Own => 3,
        };
        self.counts[slot].fetch_add(1, Ordering::Relaxed);
        Claim {
            input: Some(input),
            kind,
        }
    }

    /// Removes the class of a lead that gave no result, so a later contig can lead it.
    fn forget(&self, key: u64, input: &Arc<ContigInput>) {
        let mut classes = lock(&self.classes);
        if let Some(list) = classes.get_mut(&key) {
            let before = list.len();
            list.retain(|class| !Arc::ptr_eq(&class.input, input));
            if list.len() < before {
                self.held.fetch_sub(input.bytes(), Ordering::Relaxed);
            }
            if list.is_empty() {
                classes.remove(&key);
            }
        }
    }
}

/// A contig's place in the reuse of its search, with the bases read for its key so they are
/// not read again.
pub(super) struct Claim<'r> {
    pub input: Option<Arc<ContigInput>>,
    pub kind: ClaimKind<'r>,
}

impl Claim<'_> {
    /// A contig that does not take part in reuse.
    pub fn own() -> Self {
        Self {
            input: None,
            kind: ClaimKind::Own,
        }
    }
}

pub(super) enum ClaimKind<'r> {
    /// Another contig with this input was aligned: its result.
    Hit(Arc<Reused>),
    /// This contig aligns the class and gives its result to the others.
    Lead(Lead<'r>),
    /// Another contig aligns this input now; this one may wait for it.
    Busy,
    /// This contig is aligned on its own.
    Own,
}

/// The duty to align a class. A lead dropped without a result frees the class.
pub(super) struct Lead<'r> {
    reuse: &'r ExactReuse,
    key: u64,
    input: Arc<ContigInput>,
    filled: bool,
}

impl Lead<'_> {
    /// Keeps the result of a closed contig for its class, within the budget.
    pub fn fill(mut self, reused: Reused) {
        let bytes: usize = reused
            .fragments
            .iter()
            .map(super::place::fragment_bytes)
            .sum();
        let reuse = self.reuse;
        if reuse.held.fetch_add(bytes, Ordering::Relaxed) + bytes > reuse.budget {
            reuse.held.fetch_sub(bytes, Ordering::Relaxed);
            return;
        }
        let mut classes = lock(&reuse.classes);
        let list = classes.get_mut(&self.key);
        let class = list.and_then(|list| {
            (list.iter_mut()).find(|class| Arc::ptr_eq(&class.input, &self.input))
        });
        if let Some(class) = class {
            class.done = Some(Arc::new(reused));
            self.filled = true;
        } else {
            reuse.held.fetch_sub(bytes, Ordering::Relaxed);
        }
    }
}

impl Drop for Lead<'_> {
    fn drop(&mut self) {
        if !self.filled {
            self.reuse.forget(self.key, &self.input);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn input(bases: &[u8]) -> ContigInput {
        let span = 10..10 + bases.len() as u64;
        ContigInput {
            spans: vec![span],
            at_end: vec![false],
            bases: vec![bases.to_vec()],
        }
    }

    fn reused() -> Reused {
        Reused {
            prepare_work: AlignWork::default(),
            reach: None,
            prepared_bytes: 0,
            fragments: Vec::new(),
            finish_work: AlignWork::default(),
            needed: 0,
        }
    }

    /// The first claim leads, an equal input waits while it runs and hits once it is done; a
    /// dropped lead frees its class, and a different input never shares one.
    #[test]
    fn claims_exact_classes() {
        let reuse = ExactReuse::new(1 << 20);
        let ClaimKind::Lead(lead) = reuse.claim(input(b"ACGT")).kind else {
            panic!("the first claim leads");
        };
        assert!(matches!(reuse.claim(input(b"ACGT")).kind, ClaimKind::Busy));
        assert!(matches!(
            reuse.claim(input(b"ACGA")).kind,
            ClaimKind::Lead(_)
        ));
        let ending = ContigInput {
            at_end: vec![true],
            ..input(b"ACGT")
        };
        assert!(matches!(reuse.claim(ending).kind, ClaimKind::Lead(_)));
        lead.fill(reused());
        assert!(matches!(
            reuse.claim(input(b"ACGT")).kind,
            ClaimKind::Hit(_)
        ));
        let ClaimKind::Lead(dropped) = reuse.claim(input(b"TTTT")).kind else {
            panic!("a new input leads");
        };
        drop(dropped);
        assert!(matches!(
            reuse.claim(input(b"TTTT")).kind,
            ClaimKind::Lead(_)
        ));
        let full = ExactReuse::new(8);
        assert!(matches!(full.claim(input(b"ACGT")).kind, ClaimKind::Own));
        let counts = reuse.counts();
        assert_eq!((counts.leads, counts.hits, counts.busy), (5, 1, 1));
    }
}
