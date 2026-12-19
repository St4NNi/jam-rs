//! Exact-input reuse of stage 3 across the entries of one search: contigs whose complete window
//! input is equal byte for byte are aligned once, and the others take that result.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::AlignWork;
use crate::align::Interval;
use crate::decide::Fragment;
use crate::index::ExactKey;
use crate::storage::lock;
use hashbrown::HashTable;
use std::hash::BuildHasher;
use std::ops::Range;
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex, Weak};

/// The complete input that aligning one contig depends on within a search: merged window spans
/// shifted to start at zero, whether the first starts at zero, whether each ends at the contig
/// end, and the bases as read; a keyed input holds no bases but the reference copies instead.
#[derive(Debug, Eq, Hash, PartialEq)]
pub(super) struct ContigInput {
    pub at_start: bool,
    pub spans: Vec<Range<u64>>,
    pub at_end: Vec<bool>,
    pub bases: Vec<Vec<u8>>,
    pub copied: Option<ExactKey>,
}

impl ContigInput {
    /// The input that a copy key fixes, without its bases: it equals only inputs of equal keys.
    pub fn keyed(copy: CopyInput) -> Self {
        Self {
            at_start: copy.at_start,
            spans: copy.spans,
            at_end: copy.at_end,
            bases: Vec::new(),
            copied: Some(copy.key),
        }
    }

    /// The bases read for `span` (contig coordinates) when shifted by `base` it matches a kept
    /// window and its bases are held.
    pub fn bases_of(&self, span: &Range<u64>, base: u64) -> Option<&[u8]> {
        let rel = span.start.checked_sub(base)?..span.end.checked_sub(base)?;
        let at = self.spans.iter().position(|known| *known == rel)?;
        self.bases.get(at).map(Vec::as_slice)
    }

    /// Bytes charged for keeping the input: the capacity of its vectors, of the bases of each
    /// window and of its copy key.
    fn bytes(&self) -> usize {
        let copied = (self.copied.as_ref()).map_or(0, |key| capacity_bytes(&key.copies));
        let bases = self.bases.iter().map(Vec::capacity).sum::<usize>();
        let vectors = capacity_bytes(&self.spans) + capacity_bytes(&self.at_end);
        vectors + capacity_bytes(&self.bases) + bases + copied
    }
}

/// Bytes charged for a class besides its input bytes: the shared allocation of the input, its
/// place in a list of classes, which holds four at first, and five slots of the class map.
const CLASS_BYTES: usize = ARC_BYTES
    + size_of::<ContigInput>()
    + 4 * size_of::<Class>()
    + 5 * (size_of::<(u64, Vec<Class>)>() + 1);

/// Bytes of the counts beside the value of an `Arc`.
const ARC_BYTES: usize = 2 * size_of::<usize>();

/// Bytes charged for a class of `input`.
fn class_bytes(input: &ContigInput) -> usize {
    CLASS_BYTES + input.bytes()
}

/// What fixes the input of a contig without its bases: its merged window spans shifted to start
/// at zero, whether the first starts at zero, whether each ends at the contig end, and the
/// cluster reference bases each window copies.
#[derive(Debug, Eq, Hash, PartialEq)]
pub(super) struct CopyInput {
    pub at_start: bool,
    pub spans: Vec<Range<u64>>,
    pub at_end: Vec<bool>,
    pub key: ExactKey,
}

impl CopyInput {
    /// Bytes charged for keeping the key: its vectors, its hash in its class, and five table
    /// slots with their control bytes, as a hash table keeps at most four buckets per item and a
    /// group of control bytes more. Lists of hashes keep at most four slots per hash.
    fn bytes(&self) -> usize {
        let vectors = capacity_bytes(&self.spans)
            + capacity_bytes(&self.at_end)
            + capacity_bytes(&self.key.copies);
        vectors + 4 * size_of::<u64>() + 5 * (size_of::<Learned>() + 1)
    }
}

/// What aligning one contig gave, with everything the entry takes from it: the work and reach
/// of its preparation, its fragments (on the contig of the one that aligned it), the work of
/// aligning and the bytes its fragments needed.
#[derive(Debug)]
pub(super) struct Reused {
    pub base: u64,
    pub prepare_work: AlignWork,
    pub reach: Option<Vec<Interval>>,
    pub prepared_bytes: usize,
    pub fragments: Vec<Fragment>,
    /// Original `fragment_bytes` of each fragment before cloning shrank its vectors.
    pub charges: Vec<usize>,
    pub finish_work: AlignWork,
    pub needed: usize,
}

impl Reused {
    /// Bytes charged for keeping the result: its shared allocation, the capacity of its reach,
    /// charges and fragment list, and what each fragment holds.
    fn bytes(&self) -> usize {
        let reach = self.reach.as_ref().map_or(0, capacity_bytes);
        let charges = capacity_bytes(&self.charges);
        let fragments: usize = (self.fragments.iter())
            .map(super::place::fragment_bytes)
            .sum();
        let spare = self.fragments.capacity() - self.fragments.len();
        ARC_BYTES + size_of::<Self>() + reach + charges + fragments + spare * size_of::<Fragment>()
    }

    /// The fragments on contig `contig` shifted from the leader's window start to `base`.
    pub fn fragments_on(&self, contig: u32, base: u64) -> Vec<Fragment> {
        let mut fragments = self.fragments.clone();
        for fragment in &mut fragments {
            fragment.contig_index = contig;
            if base != self.base {
                let interval = fragment.alignment.contig_interval;
                let start = interval.start - self.base + base;
                let end = interval.end - self.base + base;
                fragment.alignment.contig_interval = Interval { start, end };
            }
        }
        fragments
    }
}

/// The results of contigs aligned in one search by their complete input. A hash only nominates
/// a class: every claim compares the input itself. Only closed contigs, which neither grew a
/// window nor failed, are kept, as their alignment examined nothing beyond the input.
pub(crate) struct ExactReuse {
    classes: Mutex<crate::FastMap<u64, Vec<Class>>>,
    /// The copy keys of the classes: equal keys hold equal bases, so a later claim with the key
    /// finds that class without reading its bases.
    copies: Mutex<HashTable<Learned>>,
    /// Bytes of inputs, fragments and copy keys that the classes may hold.
    budget: usize,
    /// Bytes held, which change only while `classes` is locked; `copies` is locked after it.
    held: AtomicUsize,
    counts: [AtomicU64; 4],
    /// Whether contigs claim only by copy keys found without a read past local or decoded
    /// bytes, as for a short query, whose windows align about as fast as they are read.
    selective: bool,
}

/// One class of equal inputs: aligned by its leader now, or done, with the hashes of the copy
/// keys that lead to it, so that forgetting the class removes them.
struct Class {
    input: Arc<ContigInput>,
    done: Option<Arc<Reused>>,
    copies: Vec<u64>,
}

/// A copy key of a class, with the hash of the key, the input hash and the input of the class.
struct Learned {
    copy: CopyInput,
    hash: u64,
    key: u64,
    input: Weak<ContigInput>,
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
            copies: Mutex::new(HashTable::new()),
            budget,
            held: AtomicUsize::new(0),
            counts: Default::default(),
            selective: false,
        }
    }

    /// The reuse of a search with a stage 3 memory budget of `memory` bytes.
    pub(crate) fn for_search(memory: u64) -> Self {
        let budget = (memory / 16).clamp(16 << 20, 256 << 20);
        Self::new(usize::try_from(budget).unwrap_or(256 << 20))
    }

    /// As `for_search`, where contigs claim only by copy keys: see `selective`.
    pub(crate) fn selective(memory: u64) -> Self {
        Self {
            selective: true,
            ..Self::for_search(memory)
        }
    }

    /// Whether contigs claim only by copy keys found without a read past local or decoded bytes.
    pub(crate) fn is_selective(&self) -> bool {
        self.selective
    }

    /// The bytes that the classes and copy keys hold.
    #[cfg(test)]
    pub(super) fn held_bytes(&self) -> usize {
        self.held.load(Ordering::Relaxed)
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

    /// Lets go of every class and copy key, so that their memory goes before a retry raises its
    /// limits; the counts stay. Leads and claims still held find no class later.
    pub(crate) fn release(&self) {
        let mut classes = lock(&self.classes);
        let copies = std::mem::take(&mut *lock(&self.copies));
        let released = std::mem::take(&mut *classes);
        self.held.store(0, Ordering::Relaxed);
        drop(classes);
        drop((copies, released));
    }

    /// Claims the class of `input`: its result when done, the lead when new, else nothing.
    pub(super) fn claim(&self, input: ContigInput) -> Claim<'_> {
        let key = hash_of(&input);
        self.claim_hashed(key, Arc::new(input)).0
    }

    /// The input hash and the input of the class that `copy` leads to, when known.
    fn known(&self, copy: &CopyInput) -> Option<(u64, Arc<ContigInput>)> {
        let copies = lock(&self.copies);
        let learned = copies.find(hash_of(copy), |learned| learned.copy == *copy)?;
        Some((learned.key, learned.input.upgrade()?))
    }

    /// Whether a claim of `copy` finds its class by the key alone.
    pub(super) fn knows(&self, copy: &CopyInput) -> bool {
        self.known(copy).is_some()
    }

    /// Claims as `claim` does for a contig whose windows copy a cluster reference: by its key
    /// when a class of the key is known, else by `input` or the input `read` gives, which then
    /// teaches the key. The outcome is the one its bases would give.
    pub(super) fn claim_copy(
        &self,
        copy: CopyInput,
        input: Option<ContigInput>,
        read: impl FnOnce() -> Option<ContigInput>,
    ) -> Claim<'_> {
        if let Some((key, input)) = self.known(&copy) {
            return self.claim_hashed(key, input).0;
        }
        let Some(input) = input.or_else(read) else {
            return Claim::own();
        };
        let key = hash_of(&input);
        let (claim, class) = self.claim_hashed(key, Arc::new(input));
        if let Some(class) = class {
            self.learn(copy, key, &class);
        }
        claim
    }

    /// Claims by `copy` alone, reading nothing: its class holds the contigs of an equal key,
    /// whose bases are equal, and never one claimed by its bases.
    pub(super) fn claim_key(&self, copy: CopyInput) -> Claim<'_> {
        self.claim(ContigInput::keyed(copy))
    }

    /// Keeps that `copy` leads to the class of `input` with hash `key`, while that class lasts
    /// and the key fits the budget.
    fn learn(&self, copy: CopyInput, key: u64, input: &Arc<ContigInput>) {
        let bytes = copy.bytes();
        let mut classes = lock(&self.classes);
        let list = classes.get_mut(&key);
        let Some(class) =
            list.and_then(|list| (list.iter_mut()).find(|class| Arc::ptr_eq(&class.input, input)))
        else {
            return;
        };
        if self.held.load(Ordering::Relaxed) + bytes > self.budget {
            return;
        }
        let hash = hash_of(&copy);
        let mut copies = lock(&self.copies);
        if copies.find(hash, |learned| learned.copy == copy).is_some() {
            return;
        }
        let learned = Learned {
            copy,
            hash,
            key,
            input: Arc::downgrade(input),
        };
        copies.insert_unique(hash, learned, |learned| learned.hash);
        class.copies.push(hash);
        self.held.fetch_add(bytes, Ordering::Relaxed);
    }

    /// Claims the class of `input` with hash `key`, and gives the input that the class keeps.
    fn claim_hashed(
        &self,
        key: u64,
        input: Arc<ContigInput>,
    ) -> (Claim<'_>, Option<Arc<ContigInput>>) {
        let mut classes = lock(&self.classes);
        let found = classes.get(&key).and_then(|list| {
            list.iter()
                .find(|class| Arc::ptr_eq(&class.input, &input) || *class.input == *input)
                .map(|class| (class.input.clone(), class.done.clone()))
        });
        let (kind, class) = match found {
            Some((class, Some(done))) => (ClaimKind::Hit(done), Some(class)),
            Some((class, None)) => (ClaimKind::Busy, Some(class)),
            None if self.held.load(Ordering::Relaxed) + class_bytes(&input) > self.budget => {
                (ClaimKind::Own, None)
            }
            None => {
                self.held.fetch_add(class_bytes(&input), Ordering::Relaxed);
                let class = Class {
                    input: input.clone(),
                    done: None,
                    copies: Vec::new(),
                };
                classes.entry(key).or_default().push(class);
                let lead = ClaimKind::Lead(Lead {
                    reuse: self,
                    key,
                    input: input.clone(),
                    filled: false,
                });
                (lead, Some(input.clone()))
            }
        };
        let slot = match kind {
            ClaimKind::Lead(_) => 0,
            ClaimKind::Hit(_) => 1,
            ClaimKind::Busy => 2,
            ClaimKind::Own => 3,
        };
        self.counts[slot].fetch_add(1, Ordering::Relaxed);
        let claim = Claim {
            input: Some(input),
            kind,
            base: 0,
            empty: None,
            length: None,
        };
        (claim, class)
    }

    /// Removes the class of a lead that gave no result with its copy keys, so a later contig can
    /// lead it.
    fn forget(&self, key: u64, input: &Arc<ContigInput>) {
        let mut classes = lock(&self.classes);
        let Some(list) = classes.get_mut(&key) else {
            return;
        };
        let Some(at) = list
            .iter()
            .position(|class| Arc::ptr_eq(&class.input, input))
        else {
            return;
        };
        let class = list.remove(at);
        if list.is_empty() {
            classes.remove(&key);
        }
        let mut freed = class_bytes(input);
        let mut copies = lock(&self.copies);
        for hash in class.copies {
            let found = copies.find_entry(hash, |learned| {
                learned.key == key && std::ptr::eq(learned.input.as_ptr(), Arc::as_ptr(input))
            });
            if let Ok(found) = found {
                freed += found.remove().0.copy.bytes();
            }
        }
        self.held.fetch_sub(freed, Ordering::Relaxed);
    }
}

/// The hash that nominates a class of inputs or finds a copy key.
fn hash_of(value: &impl std::hash::Hash) -> u64 {
    foldhash::fast::FixedState::default().hash_one(value)
}

/// Bytes of the capacity of `items`.
fn capacity_bytes<T>(items: &Vec<T>) -> usize {
    items.capacity() * size_of::<T>()
}

/// A contig's place in the reuse of its search, with the bases read for its key so they are
/// not read again, or the anchors of its windows once all of them were proven empty, and the
/// bases of the contig once its claim looked them up.
pub(super) struct Claim<'r> {
    pub input: Option<Arc<ContigInput>>,
    pub kind: ClaimKind<'r>,
    pub base: u64,
    pub empty: Option<Vec<(Range<u64>, usize)>>,
    pub length: Option<u64>,
}

impl Claim<'_> {
    /// A contig that does not take part in reuse.
    pub fn own() -> Self {
        Self {
            input: None,
            kind: ClaimKind::Own,
            base: 0,
            empty: None,
            length: None,
        }
    }

    /// A contig whose windows `empty` were all proven empty, with their anchors, before any
    /// read: it aligns on its own, as fast as any reuse, and its windows are not proven again.
    pub fn proven(empty: Vec<(Range<u64>, usize)>) -> Self {
        Self {
            empty: Some(empty),
            ..Self::own()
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
        let bytes = reused.bytes();
        let reuse = self.reuse;
        let mut classes = lock(&reuse.classes);
        let fits = reuse.held.load(Ordering::Relaxed) + bytes <= reuse.budget;
        let list = classes.get_mut(&self.key);
        let class = list.and_then(|list| {
            (list.iter_mut()).find(|class| Arc::ptr_eq(&class.input, &self.input))
        });
        if let Some(class) = class.filter(|_| fits) {
            reuse.held.fetch_add(bytes, Ordering::Relaxed);
            class.done = Some(Arc::new(reused));
            self.filled = true;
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
        let span = 0..bases.len() as u64;
        ContigInput {
            at_start: false,
            spans: vec![span],
            at_end: vec![false],
            bases: vec![bases.to_vec()],
            copied: None,
        }
    }

    fn reused() -> Reused {
        Reused {
            base: 10,
            prepare_work: AlignWork::default(),
            reach: None,
            prepared_bytes: 0,
            fragments: Vec::new(),
            charges: Vec::new(),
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

    /// A copy key of its own for each `cluster`.
    fn copy(cluster: u64) -> CopyInput {
        CopyInput {
            at_start: false,
            spans: std::iter::once(0..4).collect(),
            at_end: vec![false],
            key: ExactKey {
                cluster,
                copies: Vec::new(),
            },
        }
    }

    /// A new copy key claims by its bases and learns its class; a later claim of the key takes
    /// that class without reading, also once the lead dropped it, and the counts match bases.
    #[test]
    fn keys_skip_reads() {
        let reuse = ExactReuse::new(1 << 20);
        let unread = || -> Option<ContigInput> { panic!("a known key reads no bases") };
        let first = reuse.claim_copy(copy(7), Some(input(b"ACGT")), unread);
        let ClaimKind::Lead(lead) = first.kind else {
            panic!("the first claim leads");
        };
        assert!(reuse.knows(&copy(7)) && !reuse.knows(&copy(8)));
        let busy = reuse.claim_copy(copy(7), None, unread);
        assert!(matches!(busy.kind, ClaimKind::Busy));
        assert_eq!(busy.input.as_deref(), Some(&input(b"ACGT")));
        lead.fill(reused());
        assert!(matches!(
            reuse.claim_copy(copy(7), None, unread).kind,
            ClaimKind::Hit(_)
        ));
        assert!(matches!(
            reuse.claim(input(b"ACGT")).kind,
            ClaimKind::Hit(_)
        ));
        // Another key with equal bases finds the class by its bases.
        let read = || Some(input(b"ACGT"));
        assert!(matches!(
            reuse.claim_copy(copy(8), None, read).kind,
            ClaimKind::Hit(_)
        ));
        let ClaimKind::Lead(dropped) = reuse.claim_copy(copy(9), Some(input(b"TTTT")), unread).kind
        else {
            panic!("a new input leads");
        };
        drop(dropped);
        let held = reuse.claim_copy(copy(9), None, || Some(input(b"TTTT")));
        assert!(
            matches!(held.kind, ClaimKind::Lead(_)),
            "a freed class is led again"
        );
        let counts = reuse.counts();
        assert_eq!((counts.leads, counts.hits, counts.busy), (3, 3, 1));
    }

    /// A dropped lead takes the copy keys of its class along and gives back every byte.
    #[test]
    fn forgotten_keys_pruned() {
        let reuse = ExactReuse::new(1 << 20);
        let ClaimKind::Lead(lead) = reuse
            .claim_copy(copy(7), Some(input(b"ACGT")), || None)
            .kind
        else {
            panic!("the first claim leads");
        };
        let busy = reuse.claim_copy(copy(8), None, || Some(input(b"ACGT")));
        assert!(matches!(busy.kind, ClaimKind::Busy));
        assert!(reuse.knows(&copy(7)) && reuse.knows(&copy(8)));
        let bytes = class_bytes(&input(b"ACGT")) + 2 * copy(7).bytes();
        assert_eq!(reuse.held.load(Ordering::Relaxed), bytes);
        drop((busy, lead));
        assert!(lock(&reuse.copies).is_empty() && lock(&reuse.classes).is_empty());
        assert_eq!(reuse.held.load(Ordering::Relaxed), 0);
        assert!(!reuse.knows(&copy(7)));
    }

    /// Copy keys are kept only while they fit the budget, which the reuse never passes, and
    /// a key not kept still claims its class by the bases.
    #[test]
    fn keys_within_budget() {
        let budget = class_bytes(&input(b"ACGT")) + reused().bytes() + 3 * copy(0).bytes();
        let reuse = ExactReuse::new(budget);
        let read = || Some(input(b"ACGT"));
        let ClaimKind::Lead(lead) = reuse.claim_copy(copy(0), None, read).kind else {
            panic!("the first claim leads");
        };
        lead.fill(reused());
        for cluster in 1..100 {
            let claim = reuse.claim_copy(copy(cluster), None, read);
            assert!(matches!(claim.kind, ClaimKind::Hit(_)));
            assert!(reuse.held.load(Ordering::Relaxed) <= budget);
        }
        assert_eq!(lock(&reuse.copies).len(), 3);
        assert_eq!(reuse.held.load(Ordering::Relaxed), budget);
        assert!(reuse.knows(&copy(2)) && !reuse.knows(&copy(3)));
        let late = reuse.claim_copy(copy(50), None, read);
        assert!(matches!(late.kind, ClaimKind::Hit(_)));
    }

    /// A release lets go of every class and copy key and keeps the counts; a lead from before
    /// it ends without effect, and the next claim leads again.
    #[test]
    fn release_keeps_counts() {
        let reuse = ExactReuse::new(1 << 20);
        let ClaimKind::Lead(lead) = reuse
            .claim_copy(copy(7), Some(input(b"ACGT")), || None)
            .kind
        else {
            panic!("the first claim leads");
        };
        lead.fill(reused());
        assert!(matches!(
            reuse.claim(input(b"ACGT")).kind,
            ClaimKind::Hit(_)
        ));
        let ClaimKind::Lead(open) = reuse.claim(input(b"TTTT")).kind else {
            panic!("a new input leads");
        };
        let counts = reuse.counts();
        reuse.release();
        assert_eq!(reuse.counts(), counts);
        assert!(lock(&reuse.classes).is_empty() && lock(&reuse.copies).is_empty());
        assert_eq!(reuse.held.load(Ordering::Relaxed), 0);
        assert!(!reuse.knows(&copy(7)));
        open.fill(reused());
        assert_eq!(reuse.held.load(Ordering::Relaxed), 0);
        assert!(matches!(
            reuse.claim(input(b"ACGT")).kind,
            ClaimKind::Lead(_)
        ));
    }
}
