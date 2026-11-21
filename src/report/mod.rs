//! The output records of a search: JSON lines for every entry event and the summary, and PAF
//! lines with the CIGAR in the `cg:Z` tag. The command line and the network use the same records.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

pub mod binary;
mod binary_codec;
mod binary_reader;
mod compact;
mod decision;
mod event;
pub mod hit_input;
mod hit_merge;
pub mod hit_store;
mod paf;
pub mod pgcopy;

pub use binary::{
    BinaryError, BinaryScreenReader, BinaryScreenWriter, BlockIndexEntry, BlockKind,
    FRAGMENT_HEADER_BYTES, PAIR_HEADER_BYTES, ScreenRecord,
};
pub use binary_codec::{decode_binary_cigar, encode_binary_cigar};
pub use compact::{QueryTotals, TSV_HEADER, result_line, tsv_line};
pub use decision::{DecisionRecord, FragmentRecord};
pub use event::{
    Confirmed, Dropped, LimitedRecord, Located, Possible, Reason, Record, ShardRecord, Status,
    Summary, Unfinished, Window,
};
pub use hit_input::stream_screen_entries;
pub use hit_store::{
    HitTableCensus, HitTableConfig, PlasmidBlockRange, PostgresMode, build_hit_table,
    read_lookup_index,
};
pub use paf::paf_lines;
pub use pgcopy::{
    DEFAULT_PAGE_SIZE, ORIENTATION_BY_PLASMID, ORIENTATION_BY_SAMPLE, PACKED_PAIR_BYTES,
    PackedPageEntry, PgCopyWriter, decode_packed_page, decode_pgcopy_rows, encode_packed_page,
    postgres_schema_sql,
};

use thiserror::Error;

/// What can go wrong while building a record.
#[derive(Clone, Debug, Eq, Error, PartialEq)]
pub enum ReportError {
    /// A fragment names a contig that the contig table does not hold.
    #[error("contig {0} is not in the contig table of the entry")]
    UnknownContig(u32),
    /// An event names an entry that the shard does not hold.
    #[error("entry {0} is not in the shard")]
    UnknownEntry(u32),
}
