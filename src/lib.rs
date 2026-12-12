//! jam-rs (just another minimizer) finds small sequences in very large sets of assemblies and aligns
//! them with CIGAR strings.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

pub mod align;
pub mod cli;
pub mod decide;
pub mod index;
pub mod loss;
mod radix;
pub mod report;
pub mod screen;
pub mod search;
pub mod seeds;
pub mod service;
pub mod storage;

pub use cli::run;

/// Fast SwissTable map backed by `foldhash::fast::FixedState` for internal keys.
pub type FastMap<K, V> = hashbrown::HashMap<K, V, foldhash::fast::FixedState>;
/// Fast SwissTable set backed by `foldhash::fast::FixedState` for internal keys.
pub type FastSet<K> = hashbrown::HashSet<K, foldhash::fast::FixedState>;
/// Fast SwissTable map backed by `foldhash::fast::RandomState` for external keys.
pub(crate) type RandomMap<K, V> = hashbrown::HashMap<K, V>;
/// Fast SwissTable set backed by `foldhash::fast::RandomState` for external keys.
pub(crate) type RandomSet<K> = hashbrown::HashSet<K>;
/// Fast non-cryptographic `foldhash` hasher for bulk byte-slice and struct fingerprinting.
pub(crate) type FastHasher = <foldhash::fast::FixedState as std::hash::BuildHasher>::Hasher;

/// Creates a deterministic `foldhash::fast` hasher for internal fingerprinting.
#[inline(always)]
pub(crate) fn fast_hasher() -> FastHasher {
    std::hash::BuildHasher::build_hasher(&foldhash::fast::FixedState::default())
}

#[cfg(test)]
mod test_support;
