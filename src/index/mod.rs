//! The on-disk index: per shard its manifest, seeds file and packed sequences; building shards,
//! and resharding them into an index of several shards.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

mod bits;
mod buckets;
mod build;
mod color_offsets;
mod color_table;
mod contig_table;
mod copy;
mod delta;
mod edit_slice;
mod index_file;
mod locator_sets;
mod manifest;
pub mod order;
mod packed;
mod pages;
mod partition;
mod placement;
mod plan;
mod read_waves;
mod reshard;
mod router;
mod scratch;
mod seed_file;
mod seed_writer;
mod sequence_file;
mod shard;
mod sources;
mod spill;
mod warm;

use crate::seeds::SeedError;
use crate::storage::StorageError;
use std::io;
use std::path::{Path, PathBuf};
use thiserror::Error;

pub use buckets::{LocatorBucket, SketchBucket};
pub use build::{BuildOptions, EntryInput, build_shard, index_file_path};
pub use contig_table::ContigTable;
pub use copy::{CopySummary, copy_index};
pub(crate) use delta::{ClusterSequence, CopyRuns, ExactKey, TileBytes};
pub use index_file::{IndexFile, ShardRecord};
pub use manifest::{
    ClusterRecord, ClusterRef, EntryRecord, FileRecord, Manifest, Parameters, SequenceRecord,
};
pub use packed::{Contig, PackedSequence};
pub use partition::{
    Partition, PartitionOptions, PartitionSplit, partition, partition_profiles, write_profiles,
};
pub use plan::{Part, Pin, Place, Plan, part_pins};
pub use reshard::{ReshardOptions, Split, reshard};
#[cfg(target_arch = "x86_64")]
pub(crate) use seed_file::{
    BLOOM_SALTS, bloom_hash, bloom_mask, bloom_ones_avx2, bloom_salts_avx2, test_block_avx2,
};
pub(crate) use seed_file::{
    BloomBlock, OverflowFilter, bloom_bits, bloom_block, bloom_mix, bloom_place, test_block,
};
pub use seed_file::{
    ColorSetId, ColorSets, SEED_HEADER_BYTES, SeedFile, SeedLocation, StoredSeed, tagged_key,
};
pub use shard::{ContigTables, Shard, ShardStats};
pub use sources::{IndexHead, LoadPlan, Location, SeedLoad, ShardOptions};
pub use warm::warm;

/// Errors of the index module.
#[derive(Debug, Error)]
pub enum IndexError {
    /// Reading a shard file through its source failed.
    #[error("reading the index failed: {0}")]
    Io(#[from] io::Error),
    /// A file or directory of the index could not be read, written or created.
    #[error("{}: {source}", path.display())]
    File {
        /// The file or directory.
        path: PathBuf,
        /// What went wrong.
        #[source]
        source: io::Error,
    },
    /// The thread pool of a build could not start.
    #[error("cannot start the build threads: {0}")]
    Threads(#[from] rayon::ThreadPoolBuildError),
    /// A file is not in the expected format, or is damaged.
    #[error("bad index file: {0}")]
    Format(String),
    /// A checksum or digest does not match the data.
    #[error("checksum mismatch: {0}")]
    Checksum(String),
    /// The caller gave input that cannot be indexed.
    #[error("{0}")]
    Input(String),
    /// The shard has no locator part or packed sequences.
    #[error("the shard was built with the sketch part only")]
    SketchOnly,
    /// The entry number is not one of the shard's.
    #[error("entry {0} is not in this shard")]
    NoEntry(u32),
    /// The seed scheme is not valid.
    #[error(transparent)]
    Seeds(#[from] SeedError),
    /// A packed sequence source could not be opened.
    #[error(transparent)]
    Storage(#[from] StorageError),
}

impl IndexError {
    fn format(message: impl Into<String>) -> Self {
        Self::Format(message.into())
    }
}

/// Names the file of a failed file operation.
pub(crate) trait AtPath<T> {
    /// The result, with an error that names `path`.
    fn at(self, path: &Path) -> Result<T, IndexError>;
}

impl<T> AtPath<T> for io::Result<T> {
    fn at(self, path: &Path) -> Result<T, IndexError> {
        self.map_err(|source| IndexError::File {
            path: path.to_path_buf(),
            source,
        })
    }
}

/// The most bucket bits a shard may use. A 41-bit key then has 13 check bits.
pub const MAX_BUCKET_BITS: u8 = 28;

/// The fewest bucket bits a shard uses.
pub const MIN_BUCKET_BITS: u8 = 8;

#[cfg(test)]
mod tests;

#[cfg(test)]
mod etag_tests;
