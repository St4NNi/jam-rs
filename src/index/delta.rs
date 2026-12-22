//! Split-tile reference-delta sequences of one cluster or slot pack: a shared reference, edit
//! slices per tile and member group, pooled literals, and a directory in lazy member pages.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::IndexError;
use super::contig_table::{CONTIG_BLOCK, ContigTable, Run};
use super::edit_slice::{
    Edit, Script, SliceIndex, SlicePiece, Values, add_zigzag, encode_slice, zigzag,
};
use super::packed::{
    BLOCK_RAW, CleanPackedView, DELTA_SAVING, ENTRY_LEVEL, MarkovModel, ModelBank, SLOT_LEVEL,
    decode_block, decode_tile_models, encode_block, encode_tile_bank, packed_blocks,
    raw_tile_payload, unpack_2bit_slice, unpack_blocks, uses_model, zstd_compress, zstd_decompress,
};
use super::scratch::{use_mmap, with_bytes};
use crate::FastMap;
use crate::seeds::Seeder;
#[cfg(test)]
use crate::seeds::{Kmer, SeedScratch, base_code};
use crate::storage::{ReadAt, ReadCost, lock};
use hashbrown::hash_map::Entry;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::cell::RefCell;
use std::cmp::Reverse;
use std::hash::{BuildHasher, Hasher};
use std::ops::Range;
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex, OnceLock, Weak};

const MAGIC: [u8; 16] = *b"jam-rs delta seq";
const VERSION: u32 = 1;
/// Member bases that one list of the tile index covers: a short window reads the reference tiles
/// of the pieces near it, not of all pieces in its tile.
const INDEX_BASES: u64 = 4_096;
/// Magic, version, the stored bytes of the directory block and four reserved bytes.
const HEADER_BYTES: u64 = 32;
/// Contig names packed per independently checked trailing chunk in whole-entry clusters.
const NAME_CHUNK: usize = 64;
/// Leading byte of the directory block: whole entries with contig tables, or slots of a pack.
const HEAD_CONTIGS: u8 = 0;
const HEAD_SLOTS: u8 = 1;
/// Members of a directory page at most, in whole groups: a page of whole entries holds their
/// contig tables, so it covers one group, and a slot takes only a few bytes of its page.
const ENTRY_PAGE: usize = 48;
const SLOT_PAGE: usize = 256;
/// Kept blocks from which a cluster forgets those that the shared cache dropped.
const KEPT_BLOCKS: usize = 1_024;
/// Stored bytes of all directory pages up to which a cluster opens with them in one read.
const HELD_PAGES: usize = 16 << 10;
/// Per-row 2-bit slice-free certificate flags inside `TileIndex::certs`.
const CERT_EXACT: u8 = 1;
const CERT_CONT: u8 = 2;

/// Mapped pieces shorter than this are literal: their record costs about as much as the bases.
const MIN_PIECE: u64 = 32;
/// Higher piece floor for slot packs where directory, tile-index and slice records outweigh short copies.
const MIN_SLOT_PIECE: u64 = 80;
/// Member bases at most that a bridge between two anchors replaces: a longer stretch of its own
/// ends the segment, so that it can join the shared reference.
const MAX_REPLACED: u64 = 255;
/// Maximum estimated follower byte cost as a percent of 2-bit raw size before pruning from a pack.
const PRUNE_PCT: u64 = 85;
/// Most member or representative bases between two anchors that one segment bridges.
const MAX_GAP: u64 = 2_048;
/// Most diagonal shift (one indel) between two anchors that one segment bridges.
const MAX_SHIFT: u64 = 256;
/// Score drop that ends an ungapped extension, at +1 per match and -3 per mismatch.
const X_DROP: i64 = 30;
const MISMATCH: i64 = 3;
/// Upper bound of a decoded directory or slice; stored blocks above it are damaged.
const BLOCK_LIMIT: usize = 1 << 30;
/// Members mapped at once on all threads against one state of the shared reference. A fixed
/// count keeps the output independent of the thread count.
pub(crate) const BATCH: usize = 32;
/// Larger fixed batch for small-contig slot packs and clonal clusters once novel bases drop.
const SLOT_BATCH: usize = 128;
/// The smallest tile of a short representative, in bases.
const MIN_TILE: u32 = 4_096;
/// Bytes of decoded tiles and slices that all clusters of a process keep: hot reads of a cluster
/// decode each block once, and the cap bounds memory over many clusters. A run budget may set less.
pub(crate) const CACHE_BYTES: usize = 256 << 20;
/// Bases of an entry at most that the decoded cache keeps whole as packed blocks: windows of a
/// plasmid compared again and again read at memory speed, while a large entry decodes windows.
const WHOLE_BASES: u64 = 256_000;
/// Unmapped member stretches at least this long try the copies of repeated seeds.
const RESCUE_GAP: u64 = 256;
/// Places that a repeated seed keeps for repeat rescue: the first ones in reference order.
const MAX_COPIES: usize = 16;
/// Member bases that repeat rescue may extend over per gap base, which bounds its work.
const RESCUE_WORK: u64 = 16;
/// Stored bytes of one more piece or literal stretch, and what one more reference tile of a
/// member costs repeat rescue: it prefers fewer tiles per read.
const PIECE_BYTES: u64 = 16;
const FANOUT_BYTES: u64 = 32;
/// The zstd level of the slices of whole entries at most.
const SLICE_LEVEL: i32 = 6;
/// Most contiguous reference tiles lent at once in a zero-copy borrowed view.
const LEND_TILES: usize = 4;
/// Shared packed codes of a decoded tile or block. They lie behind a pointer of their own, so a
/// weak handle to an evicted tile keeps the two counts of the `Arc` and not the bases.
#[derive(Clone, Debug, Eq, Hash, PartialEq)]
pub(crate) struct TileBytes(Arc<TileCodes>);

#[derive(Debug, Eq, Hash, PartialEq)]
struct TileCodes(Box<[u8]>);

impl<T: Into<Box<[u8]>>> From<T> for TileBytes {
    fn from(codes: T) -> Self {
        Self(Arc::new(TileCodes(codes.into())))
    }
}

impl std::ops::Deref for TileBytes {
    type Target = [u8];

    fn deref(&self) -> &[u8] {
        &self.0.0
    }
}

/// Temporary per-entry decoded literal tiles `(cluster_id, tile_index)` populated by network batch
/// prefetch so one-shot CephFS reads avoid serial RPCs without polluting `DecodedCache::tiles`.
pub(crate) type LitTiles = FastMap<(u64, usize), TileBytes>;
/// Maximum RAM spent stashing unmapped literal codes across Pass A to skip Pass B disk rereads.
pub(crate) const STASH_CAP: usize = 64 << 20;
/// Bases that the shared reference grows to at most: an encode holds both strands at a byte per
/// base, so past this the new bases of members stay literal.
const REFERENCE_CAP: u64 = 1 << 30;
/// Bases of the largest entry that a cluster takes, so its representative fits any reference.
pub(crate) const MAX_ENTRY: u64 = REFERENCE_CAP;
/// Whether each fresh cluster is read back and compared with its input. That decodes every base
/// once more, so only tests and debug builds do it.
const READ_BACK: bool = cfg!(any(test, debug_assertions));
/// Decoded bytes kept while a fresh cluster is read back to verify it.
const VERIFY_BYTES: usize = 64 << 20;
/// Codes hashed at a time, so digests of the same bases match however they were read.
const DIGEST_STEP: usize = 1 << 20;

/// Settings of the split-tile layout.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) struct DeltaOptions {
    /// Bases of one reference or literal tile: 32,768 bases are 8 KiB packed.
    pub tile_bases: u32,
    /// Members whose pieces share one delta slice.
    pub group: u32,
    /// Most stored bytes of one delta slice; the largest pieces of a fuller slice turn literal.
    pub slice_cap: u32,
    /// Unmapped member stretches this long or longer join the shared reference, so later
    /// members copy them; shorter ones stay literal.
    pub min_novel: u32,
    /// Literal stretches shorter than this lie in the edit slice of the piece next to them, so a
    /// window over one reads no literal tile.
    pub max_inline: u32,
    /// Bases that the shared reference grows to at most.
    pub max_reference: u64,
    /// Maps long unmapped member stretches onto copies of repeated seeds where that stores
    /// fewer bytes. Whole-entry clusters keep it off; packs of small entries turn it on.
    pub repeat_rescue: bool,
}

impl Default for DeltaOptions {
    fn default() -> Self {
        Self {
            tile_bases: 32_768,
            group: 48,
            slice_cap: 24 << 10,
            min_novel: 256,
            max_inline: 256,
            max_reference: REFERENCE_CAP,
            repeat_rescue: false,
        }
    }
}

impl DeltaOptions {
    fn validate(&self) -> Result<(), IndexError> {
        let tile_ok =
            (1_024..=1 << 20).contains(&self.tile_bases) && self.tile_bases.is_multiple_of(4);
        if !tile_ok || self.group == 0 || self.slice_cap < 256 {
            return Err(IndexError::Input(format!("invalid delta options {self:?}")));
        }
        Ok(())
    }

    /// The tile of a cluster whose entries have `bases` bases: a short one takes a smaller tile,
    /// so a read does not decode bases far past it. Packs of short entries take full tiles.
    fn tile_for(&self, bases: u64) -> u64 {
        let fitted = bases.max(1).next_power_of_two().max(u64::from(MIN_TILE));
        u64::from(self.tile_bases).min(fitted)
    }
}

/// The contigs of one entry, each a name and its bases.
pub(crate) type EntryContigs<'a> = &'a [(&'a [u8], &'a [u8])];

/// Pre-unpacked entry passed into delta encoding without an ASCII round-trip.
pub(crate) struct RawMember {
    pub table: ContigTable,
    pub names: Vec<Vec<u8>>,
    pub codes: Vec<u8>,
}

/// Representative input: ASCII contigs, a pre-unpacked whole entry, or pre-unpacked slot codes.
enum RepInput<'a> {
    Ascii(EntryContigs<'a>),
    Raw(&'a RawMember),
    SlotCodes(&'a [u8]),
}

/// The members of a cluster after its representative, read when an encode needs them: a batch
/// at a time while it maps them and once more for their literal spans, so it never holds the
/// bases of all of them.
pub(crate) trait Members: Sync {
    /// Members of the cluster after its representative.
    fn count(&self) -> usize;
    /// Bases of all members.
    fn bases(&self) -> u64;
    /// Calls `visit` with the contigs of member `index`.
    fn with_member<T>(
        &self,
        index: usize,
        visit: impl FnOnce(EntryContigs<'_>) -> Result<T, IndexError>,
    ) -> Result<T, IndexError>;
    /// Optional fast path supplying pre-unpacked 0..=3 codes, contig table, and names.
    fn with_codes<T>(
        &self,
        _index: usize,
        _visit: impl FnOnce(&RawMember) -> Result<T, IndexError>,
    ) -> Result<Option<T>, IndexError> {
        Ok(None)
    }
    /// True when `with_member` yields 0..=3 base codes instead of ASCII bytes (for slot packs).
    fn is_codes(&self) -> bool {
        false
    }
    /// Input contig index of each stored contig of the representative, when reordered.
    fn rep_order(&self) -> &[u32] {
        &[]
    }
    /// Input contig index of each stored contig of member `index`, when reordered.
    fn member_order(&self, _index: usize) -> &[u32] {
        &[]
    }
}

impl Members for [EntryContigs<'_>] {
    fn count(&self) -> usize {
        self.len()
    }

    fn bases(&self) -> u64 {
        (self.iter().flat_map(|contigs| contigs.iter()))
            .map(|(_, bases)| bases.len() as u64)
            .sum()
    }

    fn with_member<T>(
        &self,
        index: usize,
        visit: impl FnOnce(EntryContigs<'_>) -> Result<T, IndexError>,
    ) -> Result<T, IndexError> {
        visit(self[index])
    }
}

/// The slots of a slot pack after its representative slot, each one clean sequence, read when an
/// encode needs them.
pub(crate) trait Slots: Sync {
    /// Slots after the representative slot.
    fn count(&self) -> usize;
    /// Bases of all these slots.
    fn bases(&self) -> u64;
    /// Calls `visit` with the bases of slot `index + 1`.
    fn with_slot<T>(
        &self,
        index: usize,
        visit: impl FnOnce(&[u8]) -> Result<T, IndexError>,
    ) -> Result<T, IndexError>;
    /// True when `with_slot` supplies pre-unpacked 0..=3 base codes rather than ASCII bytes.
    fn is_codes(&self) -> bool {
        false
    }
}

/// Slot slice whose sequences are already unpacked 0..=3 base codes.
pub(crate) struct CodeSlots<'a>(pub &'a [&'a [u8]]);

impl Slots for CodeSlots<'_> {
    fn count(&self) -> usize {
        self.0.len()
    }

    fn bases(&self) -> u64 {
        self.0.iter().map(|codes| codes.len() as u64).sum()
    }

    fn with_slot<T>(
        &self,
        index: usize,
        visit: impl FnOnce(&[u8]) -> Result<T, IndexError>,
    ) -> Result<T, IndexError> {
        visit(self.0[index])
    }

    fn is_codes(&self) -> bool {
        true
    }
}

impl Slots for [&[u8]] {
    fn count(&self) -> usize {
        self.len()
    }

    fn bases(&self) -> u64 {
        self.iter().map(|bases| bases.len() as u64).sum()
    }

    fn with_slot<T>(
        &self,
        index: usize,
        visit: impl FnOnce(&[u8]) -> Result<T, IndexError>,
    ) -> Result<T, IndexError> {
        visit(self[index])
    }
}

/// Slots read as members of one unnamed contig each.
struct SlotMembers<'a, S: ?Sized>(&'a S);

impl<S: Slots + ?Sized> Members for SlotMembers<'_, S> {
    fn count(&self) -> usize {
        self.0.count()
    }

    fn bases(&self) -> u64 {
        self.0.bases()
    }

    fn with_member<T>(
        &self,
        index: usize,
        visit: impl FnOnce(EntryContigs<'_>) -> Result<T, IndexError>,
    ) -> Result<T, IndexError> {
        self.0.with_slot(index, |bases| visit(&[(&[][..], bases)]))
    }

    fn is_codes(&self) -> bool {
        self.0.is_codes()
    }
}

/// A cluster file and what its bytes hold.
pub(crate) struct EncodedCluster {
    pub bytes: Vec<u8>,
    pub stats: ClusterStats,
}

/// Stored bytes and pieces of one cluster file.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub(crate) struct ClusterStats {
    /// Header, directory block and the pages held with them.
    pub directory_bytes: u64,
    /// Directory pages read on demand, and the name chunks of whole entries.
    pub aux_bytes: u64,
    pub rep_bytes: u64,
    pub slice_bytes: u64,
    pub literal_bytes: u64,
    /// Mapped member pieces, and those that copy the reference without edits.
    pub pieces: u64,
    pub exact_pieces: u64,
    /// Member bases stored as literal tiles, and those stored in edit slices.
    pub literal_bases: u64,
    pub inline_bases: u64,
    /// Member bases added to the shared reference after the representative.
    pub novel_bases: u64,
    /// Reference tiles, and the nonempty slices that the directory lists.
    pub tiles: u64,
    pub slices: u64,
}

impl std::ops::AddAssign for ClusterStats {
    fn add_assign(&mut self, other: Self) {
        self.directory_bytes += other.directory_bytes;
        self.aux_bytes += other.aux_bytes;
        self.rep_bytes += other.rep_bytes;
        self.slice_bytes += other.slice_bytes;
        self.literal_bytes += other.literal_bytes;
        self.pieces += other.pieces;
        self.exact_pieces += other.exact_pieces;
        self.literal_bases += other.literal_bases;
        self.inline_bases += other.inline_bases;
        self.novel_bases += other.novel_bases;
        self.tiles += other.tiles;
        self.slices += other.slices;
    }
}

/// Encodes a cluster: the representative `rep` (entry 0) opens the shared reference, and each of
/// `members` (entry 1 on) is stored as edit pieces against it. Member stretches that map nowhere
/// join the reference for later members.
pub(crate) fn encode_cluster<M: Members + ?Sized>(
    rep: EntryContigs<'_>,
    members: &M,
    seeder: &Seeder,
    options: &DeltaOptions,
) -> Result<EncodedCluster, IndexError> {
    encode(
        RepInput::Ascii(rep),
        members,
        seeder,
        options,
        Form::Contigs,
        None,
        0,
        None,
    )?
    .map(|(encoded, _)| encoded)
    .ok_or_else(layout_wrong)
}

/// Encodes a whole-entry cluster whose representative is already unpacked to 0..=3 base codes.
pub(crate) fn encode_raw<M: Members + ?Sized>(
    rep: &RawMember,
    members: &M,
    seeder: &Seeder,
    options: &DeltaOptions,
) -> Result<EncodedCluster, IndexError> {
    encode(
        RepInput::Raw(rep),
        members,
        seeder,
        options,
        Form::Contigs,
        None,
        0,
        None,
    )?
    .map(|(encoded, _)| encoded)
    .ok_or_else(layout_wrong)
}

/// Encodes a slot pack of clean sequences: slot 0 is `rep`, then `slots` in order. It stores no
/// names and no ambiguity runs; the samples that own the slots keep them once.
#[cfg(test)]
pub(crate) fn encode_slots<S: Slots + ?Sized>(
    rep: &[u8],
    slots: &S,
    seeder: &Seeder,
    options: &DeltaOptions,
) -> Result<EncodedCluster, IndexError> {
    encode_slots_with(rep, slots, seeder, options, None, 0)
}

/// Encodes a slot pack with an optional shared literal-stash budget across concurrent builds and
/// `leader_count` leading slots whose repeat rescue is skipped.
#[cfg(test)]
pub(crate) fn encode_slots_with<S: Slots + ?Sized>(
    rep: &[u8],
    slots: &S,
    seeder: &Seeder,
    options: &DeltaOptions,
    stash_left: Option<&AtomicUsize>,
    leader_count: usize,
) -> Result<EncodedCluster, IndexError> {
    encode_slots_guarded(rep, slots, seeder, options, stash_left, leader_count, None)?
        .map(|(encoded, _)| encoded)
        .ok_or_else(layout_wrong)
}

/// Encodes a slot pack, pruning non-compressing slots when `pack_share` is given and aborting
/// early when the post-prune lower bound exceeds that share; returns `(encoded, kept_slots)`.
pub(crate) fn encode_slots_guarded<S: Slots + ?Sized>(
    rep: &[u8],
    slots: &S,
    seeder: &Seeder,
    options: &DeltaOptions,
    stash_left: Option<&AtomicUsize>,
    leader_count: usize,
    pack_share: Option<(u64, u64)>,
) -> Result<Option<(EncodedCluster, Vec<usize>)>, IndexError> {
    let members = SlotMembers(slots);
    let rep_in = if slots.is_codes() {
        RepInput::SlotCodes(rep)
    } else {
        RepInput::Ascii(&[(&[][..], rep)])
    };
    encode(
        rep_in,
        &members,
        seeder,
        options,
        Form::Slots,
        stash_left,
        leader_count,
        pack_share,
    )
}

/// Encodes the entries of either form into one file: the header, the directory block and its
/// pages, the reference tiles each followed by its slices, the literal tiles, then the names.
/// With `READ_BACK` it reads the file back before it gives it, and fails when an entry differs.
#[allow(clippy::too_many_arguments)]
fn encode<M: Members + ?Sized>(
    rep: RepInput<'_>,
    members: &M,
    seeder: &Seeder,
    options: &DeltaOptions,
    form: Form,
    stash_budget: Option<&AtomicUsize>,
    leader_count: usize,
    pack_share: Option<(u64, u64)>,
) -> Result<Option<(EncodedCluster, Vec<usize>)>, IndexError> {
    options.validate()?;
    let cut = delta_cut(seeder, form);
    let limits = (options.repeat_rescue, options.max_reference);
    let (mut rep_shape, mut reference) = match rep {
        RepInput::Ascii(contigs) => {
            let (shape, _) = form.describe(contigs)?;
            (
                shape,
                Reference::new_with_cut(contigs, seeder, cut, limits)?,
            )
        }
        RepInput::Raw(raw) => {
            let (meta, chunks) = pack_raw_meta(&raw.table, &raw.names)?;
            let reference = Reference::from_raw(raw, seeder, cut, limits)?;
            (Shape::Contigs(meta, chunks), reference)
        }
        RepInput::SlotCodes(codes) => {
            let reference = Reference::from_codes(codes, seeder, cut, limits)?;
            (Shape::Slot(codes.len() as u64), reference)
        }
    };
    rep_shape.set_order(members.rep_order());
    let mut checks = Vec::new();
    if READ_BACK {
        checks.push(Check::new(digest_codes(&reference.forward), &rep_shape));
    }
    let rep_bases = reference.length();
    let tile = options.tile_for(rep_bases + members.bases());
    let count = members.count();
    let mut drafts: Vec<Draft> = Vec::with_capacity(count);
    let local_stash = AtomicUsize::new(STASH_CAP);
    let stash_left = stash_budget.unwrap_or(&local_stash);
    let mut step = BATCH;
    let least = u64::from(options.min_novel);
    let min_piece = match form {
        Form::Contigs => MIN_PIECE,
        Form::Slots => MIN_SLOT_PIECE,
    };
    let raw_slots = members.is_codes();
    if form == Form::Slots && leader_count > 1 && count > 0 {
        // Multi-leader slot pack: seed all distinct router leaders into the reference in one
        // pass, orient once, then map all followers in one parallel pass; `prune_lone` drops
        // any uncopied leader stretches automatically.
        let leaders_after = (leader_count - 1).min(count);
        let k = reference.k as usize;
        let prepared = (0..leaders_after)
            .into_par_iter()
            .map(|at| {
                members.with_member(at, |contigs| {
                    let bases = contigs.first().map_or(&[][..], |&(_, b)| b);
                    let codes = if raw_slots {
                        bases.to_vec()
                    } else {
                        bytes_to_codes(bases)
                    };
                    let mut seeds = Vec::new();
                    if bases.len() as u64 >= least {
                        scan_delta_seeds(&codes, k, cut, &mut seeds);
                    }
                    Ok((codes, seeds))
                })
            })
            .collect::<Result<Vec<_>, _>>()?;
        for (at, (codes, seeds)) in prepared.into_iter().enumerate() {
            let member = at as u32 + 1;
            let len = codes.len() as u64;
            // A leader past the room of the reference maps nowhere, so the pack drops its slot.
            let start = match len >= least {
                true => reference.append(&codes, &seeds),
                false => None,
            };
            let mut pieces = start.map_or_else(Vec::new, |start| {
                exact_pieces(start, 0..len, tile, true, min_piece)
            });
            for piece in &mut pieces {
                piece.place(member, 0, 0);
            }
            drafts.push(Draft {
                member,
                placement: Placement::default(),
                shape: Shape::Slot(len),
                table: ContigTable::new([len], Vec::new()),
                digest: digest_codes(&codes),
                pieces,
                pending: Vec::new(),
                stash: None,
            });
        }
        reference.orient();
        if leaders_after < count {
            let mapper = Mapper {
                reference: &reference,
                tile,
                min_piece,
            };
            let followers = (leaders_after..count)
                .into_par_iter()
                .map(|at| {
                    let member = at as u32 + 1;
                    members.with_member(at, |contigs| {
                        if raw_slots {
                            let codes = contigs.first().map_or(&[][..], |&(_, b)| b);
                            mapper.slot_codes(codes, member, u64::MAX, true, stash_left)
                        } else {
                            mapper.member(contigs, member, form, u64::MAX, true, stash_left)
                        }
                    })
                })
                .collect::<Result<Vec<_>, _>>()?;
            drafts.extend(followers);
        }
    } else {
        let mut first = 0usize;
        while first < count {
            let end = (first + step).min(count);
            let mapper = Mapper {
                reference: &reference,
                tile,
                min_piece,
            };
            let mapped = (first..end)
                .into_par_iter()
                .map(|at| {
                    let member = at as u32 + 1;
                    let allow_rescue = (member as usize) >= leader_count;
                    if form == Form::Contigs
                        && let Some(draft) = members.with_codes(at, |raw| {
                            mapper.member_raw(raw, member, least, allow_rescue, stash_left)
                        })?
                    {
                        return Ok(draft);
                    }
                    members.with_member(at, |contigs| {
                        if raw_slots {
                            let codes = contigs.first().map_or(&[][..], |&(_, b)| b);
                            mapper.slot_codes(codes, member, least, allow_rescue, stash_left)
                        } else {
                            mapper.member(contigs, member, form, least, allow_rescue, stash_left)
                        }
                    })
                })
                .collect::<Result<Vec<_>, _>>()?;
            let mut fresh = Reference::after(&reference);
            let mut fresh_dirty = false;
            for mut draft in mapped {
                if !draft.pending.is_empty() {
                    if fresh_dirty && fresh.length() > 0 {
                        fresh.orient();
                        fresh_dirty = false;
                    }
                    let allow_rescue = (draft.member as usize) >= leader_count;
                    if draft.add_novel(
                        &mut fresh,
                        tile,
                        (least, min_piece),
                        allow_rescue,
                        stash_left,
                    )? {
                        fresh_dirty = true;
                    }
                }
                drafts.push(draft);
            }
            let added = fresh.length();
            if added > 0 {
                reference.absorb(fresh)?;
            }
            first = end;
            step = if added < 8_192 {
                (step * 2).min(SLOT_BATCH)
            } else {
                BATCH
            };
        }
    }
    let mut keep_flags = Vec::new();
    if form == Form::Slots && pack_share.is_some() {
        keep_flags.resize(drafts.len(), true);
        for (at, draft) in drafts.iter_mut().enumerate() {
            if draft.pieces.iter().any(|p| p.novel_owner) {
                continue;
            }
            let len = draft.table.bases();
            let mut mapped = 0u64;
            let mut edit_bytes = 0u64;
            for piece in &draft.pieces {
                if !piece.literal {
                    mapped += u64::from(piece.record.length);
                    edit_bytes += piece.weight() as u64;
                }
            }
            let raw = len.div_ceil(4);
            let cost = len.saturating_sub(mapped).div_ceil(4) + edit_bytes + 10;
            if mapped == 0 || cost * 100 > raw * PRUNE_PCT {
                keep_flags[at] = false;
                draft.pieces.clear();
                Stash::release(&mut draft.stash, stash_left);
            }
        }
    }
    prune_lone(
        &mut drafts,
        &mut reference,
        rep_bases,
        (tile, min_piece),
        stash_left,
    );
    // Free mapping hash tables immediately before slice and tile encoding to cut peak build RAM.
    (reference.reverse, reference.reverse_at) = (Vec::new(), 0);
    let _ = std::mem::take(&mut reference.seeds);
    reference.copies = None;
    let mut kept_slots: Option<Vec<usize>> = None;
    if form == Form::Slots
        && let Some((share, whole)) = pack_share
    {
        let mut orig = Vec::with_capacity(drafts.len());
        let mut next = Vec::with_capacity(drafts.len());
        for (at, mut draft) in drafts.into_iter().enumerate() {
            let mapped: u64 = draft
                .pieces
                .iter()
                .filter(|p| !p.literal)
                .map(|p| u64::from(p.record.length))
                .sum();
            if !keep_flags[at] || mapped < 64 {
                Stash::release(&mut draft.stash, stash_left);
                continue;
            }
            let member = (next.len() + 1) as u32;
            draft.member = member;
            for piece in &mut draft.pieces {
                piece.record.member = member;
            }
            orig.push(at);
            next.push(draft);
        }
        drafts = next;
        if drafts.is_empty() {
            return Ok(None);
        }
        let mut mapped_bases = 0u64;
        let mut piece_count = 0u64;
        let mut kept_bases = 0u64;
        let mut kept_raw = rep_bases.div_ceil(4);
        for draft in &drafts {
            let len = draft.table.bases();
            kept_bases += len;
            kept_raw += len.div_ceil(4);
            for piece in &draft.pieces {
                if !piece.literal {
                    mapped_bases += u64::from(piece.record.length);
                    piece_count += 1;
                }
            }
        }
        let overhead = 4 * (1 + drafts.len() as u64) + super::packed::BLOCK_BYTES;
        let cap = (kept_raw * share / whole).saturating_sub(overhead);
        let lit_bases = kept_bases.saturating_sub(mapped_bases);
        let floor = (reference.length() + lit_bases).div_ceil(4) * 74 / 100 + piece_count * 6;
        if floor > cap {
            for draft in &mut drafts {
                Stash::release(&mut draft.stash, stash_left);
            }
            return Ok(None);
        }
        kept_slots = Some(orig);
    }
    let origin = |at: usize| kept_slots.as_ref().map_or(at, |orig| orig[at]);
    (drafts.par_iter_mut().enumerate())
        .try_for_each(|(at, draft)| draft.inline_gaps(members, origin(at), options.max_inline))?;
    let slices = slice_drafts(&mut drafts, &reference, tile, options, (form, stash_left))?;
    let collected = (drafts.par_iter_mut().enumerate())
        .map(|(at, draft)| {
            let taken = draft.take_literals(members, origin(at), tile);
            Stash::release(&mut draft.stash, stash_left);
            taken
        })
        .collect::<Result<Vec<_>, _>>()?;
    let lit_total: usize = collected.iter().map(|(codes, _)| codes.len()).sum();
    let mut pooled_lit = Vec::with_capacity(lit_total);
    let mut stats = ClusterStats {
        novel_bases: reference.length() - rep_bases,
        slices: slices.len() as u64,
        ..ClusterStats::default()
    };
    for (codes, member_stats) in collected {
        pooled_lit.extend_from_slice(&codes);
        stats.pieces += member_stats.pieces;
        stats.exact_pieces += member_stats.exact_pieces;
        stats.literal_bases += member_stats.literal_bases;
        stats.inline_bases += member_stats.inline_bases;
    }
    let bank = train_pack_bank(&reference.forward, &pooled_lit, tile as usize);
    let encode_tiles = |codes: &[u8]| {
        (codes.par_chunks(tile as usize))
            .map(|codes| {
                let mut block = Vec::new();
                encode_tile_bank(codes, bank.as_ref(), DELTA_SAVING, &mut block).map(|()| block)
            })
            .collect::<Result<Vec<_>, _>>()
    };
    let rep_blocks = encode_tiles(&reference.forward)?;
    let lit_blocks = encode_tiles(&pooled_lit)?;
    stats.tiles = rep_blocks.len() as u64;
    let used_model = rep_blocks.iter().chain(&lit_blocks).any(|b| uses_model(b));
    let models = match (used_model, &bank) {
        (true, Some(bank)) => bank.to_bytes(),
        _ => Vec::new(),
    };
    for (at, draft) in drafts.iter_mut().enumerate() {
        draft.shape.set_order(members.member_order(origin(at)));
        if READ_BACK {
            checks.push(Check::new(draft.digest, &draft.shape));
        }
    }
    let blocks = StoredBlocks {
        form,
        tile,
        group: options.group as usize,
        reference: reference.length(),
        rep_bases,
        lit_total: lit_total as u64,
        rep_tiles: &rep_blocks,
        slices: &slices,
        literals: &lit_blocks,
        models: &models,
    };
    let mut encoded = blocks.finish(rep_shape, drafts, stats)?;
    if READ_BACK {
        encoded = verify_encoded(encoded, &checks)?;
    }
    let slots = match form {
        Form::Slots => kept_slots.unwrap_or_else(|| (0..count).collect()),
        Form::Contigs => Vec::new(),
    };
    Ok(Some((encoded, slots)))
}

/// Calls `visit` with the base codes of member `at`, read again from where the encode takes it.
fn with_member_codes<M: Members + ?Sized, T>(
    members: &M,
    at: usize,
    visit: impl FnOnce(&[u8]) -> Result<T, IndexError>,
) -> Result<T, IndexError> {
    let mut visit = Some(visit);
    let mut once = |codes: &[u8]| visit.take().ok_or_else(layout_wrong)?(codes);
    if let Some(done) = members.with_codes(at, |raw| once(&raw.codes))? {
        return Ok(done);
    }
    let raw_slots = members.is_codes();
    members.with_member(at, |contigs| match raw_slots {
        true => once(contigs.first().map_or(&[][..], |&(_, codes)| codes)),
        false => once(&codes_of(contigs)),
    })
}

/// A digest of base codes, equal for the same codes whether whole or read in parts; zero without
/// `READ_BACK`.
fn digest_codes(codes: &[u8]) -> u64 {
    if !READ_BACK {
        return 0;
    }
    let mut digest = foldhash::quality::FixedState::default().build_hasher();
    for step in codes.chunks(DIGEST_STEP) {
        digest.write(step);
    }
    digest.finish()
}

/// What an entry must read back as: digests of its base codes, and of its contig table, contig
/// order and stored names.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct Check {
    codes: u64,
    shape: u64,
}

impl Check {
    fn new(codes: u64, shape: &Shape) -> Self {
        let shape = match shape {
            Shape::Contigs(meta, names) => Self::digest_shape(
                &meta.table,
                &meta.input_order,
                names.iter().map(Vec::as_slice),
            ),
            Shape::Slot(bases) => *bases,
        };
        Self { codes, shape }
    }

    fn digest_shape<'a>(table: &[u8], order: &[u32], names: impl Iterator<Item = &'a [u8]>) -> u64 {
        let mut digest = foldhash::quality::FixedState::default().build_hasher();
        digest.write(table);
        order.iter().for_each(|&at| digest.write_u32(at));
        names.for_each(|chunk| digest.write(chunk));
        digest.finish()
    }
}

/// Opens the fresh file `encoded` and reads every entry as a search does; an error unless each
/// gives the bases, contigs and names of its place in `checks`.
fn verify_encoded(encoded: EncodedCluster, checks: &[Check]) -> Result<EncodedCluster, IndexError> {
    let EncodedCluster { bytes, stats } = encoded;
    let source = Arc::new(bytes);
    let (id, decoded) = (ClusterSequence::next_id(), DecodedCache::new(VERIFY_BYTES));
    let cluster = ClusterSequence::open_in(source.clone(), stats.directory_bytes, id, decoded)?;
    let wrong = |entry: usize| {
        IndexError::format(format!(
            "an encoded cluster reads back another entry {entry}"
        ))
    };
    if cluster.entry_count() != checks.len() {
        return Err(wrong(checks.len()));
    }
    (checks.par_iter().enumerate()).try_for_each_init(
        || (Vec::new(), Vec::new()),
        |(bases, codes), (entry, check)| {
            let mut digest = foldhash::quality::FixedState::default().build_hasher();
            let length = cluster.slot_len(entry)?;
            for start in (0..length).step_by(DIGEST_STEP) {
                let end = (start + DIGEST_STEP as u64).min(length);
                cluster.read_slot_lits((entry, None), start..end, None, bases)?;
                fill_base_codes(bases, codes);
                digest.write(codes);
            }
            let shape = match cluster.slot_pack() {
                true => length,
                false => cluster.digest_shape(entry)?,
            };
            let codes = digest.finish();
            (Check { codes, shape } == *check)
                .then_some(())
                .ok_or_else(|| wrong(entry))
        },
    )?;
    drop(cluster);
    let bytes = Arc::try_unwrap(source).unwrap_or_else(|shared| (*shared).clone());
    Ok(EncodedCluster { bytes, stats })
}

/// Members of one directory page: as many whole groups as fit, so no slice is of two pages.
fn page_len(form: Form, group: usize) -> usize {
    let most = match form {
        Form::Contigs => ENTRY_PAGE,
        Form::Slots => SLOT_PAGE,
    };
    (most / group).max(1) * group
}

/// The encoded blocks of a cluster, in the order of the file after its directory.
struct StoredBlocks<'a> {
    form: Form,
    tile: u64,
    group: usize,
    /// Bases of the shared reference and of its representative.
    reference: u64,
    rep_bases: u64,
    lit_total: u64,
    rep_tiles: &'a [Vec<u8>],
    slices: &'a [StoredSlice],
    literals: &'a [Vec<u8>],
    /// The serialized model bank of the tiles, empty without one.
    models: &'a [u8],
}

impl StoredBlocks<'_> {
    /// Writes the file: the header, the directory block, a page for every `page_len` members,
    /// each reference tile and its slices, the literal tiles, and the names of whole entries.
    fn finish(
        &self,
        rep_shape: Shape,
        drafts: Vec<Draft>,
        mut stats: ClusterStats,
    ) -> Result<EncodedCluster, IndexError> {
        let page_len = page_len(self.form, self.group);
        let least = usize::from(self.form == Form::Contigs);
        let mut pages: Vec<PageParts> = (0..drafts.len().div_ceil(page_len).max(least))
            .map(|_| PageParts::default())
            .collect();
        let tiles = self.rep_tiles.len();
        let mut header = PackHeader {
            tile_bases: self.tile as u32,
            group: self.group as u32,
            reference: self.reference,
            rep_bases: self.rep_bases,
            entry_count: u32::try_from(drafts.len() + 1).map_err(|_| layout_wrong())?,
            lit_total: self.lit_total,
            page_sizes: Vec::with_capacity(pages.len()),
            rep_tiles: Vec::with_capacity(tiles),
            rep_slice_bytes: vec![0; tiles],
            raw_rep_bits: vec![0; tiles.div_ceil(8)],
            literal_tiles: Vec::with_capacity(self.literals.len()),
            names_bytes: 0,
            model_zstd: match self.models {
                [] => Vec::new(),
                models => zstd_compress(models, self.form.level())?,
            },
        };
        let stored_len = |block: &[u8]| u32::try_from(block.len()).map_err(|_| layout_wrong());
        let mut at = 0u64;
        let mut slices = self.slices.iter().peekable();
        for (t, block) in self.rep_tiles.iter().enumerate() {
            if block.len() >= 5 && block[block.len() - 5] == BLOCK_RAW {
                header.raw_rep_bits[t / 8] |= 1 << (t & 7);
            }
            header.rep_tiles.push(stored_len(block)?);
            stats.rep_bytes += block.len() as u64;
            at += block.len() as u64;
            while let Some(slice) = slices.next_if(|slice| slice.tile == t) {
                let page = &mut pages[slice.group * self.group / page_len];
                page.push_slice(slice, at, page_len / self.group)?;
                let length = stored_len(&slice.stored)?;
                stats.slice_bytes += u64::from(length);
                at += u64::from(length);
                header.rep_slice_bytes[t] =
                    (header.rep_slice_bytes[t].checked_add(length)).ok_or_else(layout_wrong)?;
            }
        }
        for block in self.literals {
            header.literal_tiles.push(stored_len(block)?);
            stats.literal_bytes += block.len() as u64;
        }
        let mut names = Vec::new();
        if self.form == Form::Contigs {
            pages[0].push_shape(rep_shape, &mut names);
        }
        let mut pooled = 0u64;
        for (index, draft) in drafts.into_iter().enumerate() {
            let page = &mut pages[index / page_len];
            // The names of page 0 start with those of the representative.
            if index > 0 && index.is_multiple_of(page_len) {
                (page.stored.pool_base, page.stored.name_base) = (pooled, names.len() as u64);
            }
            pooled += (draft.placement.literals.iter())
                .map(|&(_, length)| length)
                .sum::<u64>();
            page.push_member(draft, &mut names);
        }
        header.names_bytes = names.len() as u64;
        let pages = (pages.into_par_iter())
            .map(|page| {
                let raw = postcard::to_allocvec(&page.finish()).map_err(layout_error)?;
                let mut block = Vec::new();
                encode_block(&raw, self.form.level(), &mut block).map(|()| block)
            })
            .collect::<Result<Vec<_>, IndexError>>()?;
        for page in &pages {
            header.page_sizes.push(stored_len(page)?);
        }
        let mut encoded = vec![match self.form {
            Form::Contigs => HEAD_CONTIGS,
            Form::Slots => HEAD_SLOTS,
        }];
        postcard::to_io(&header, &mut encoded).map_err(layout_error)?;
        let mut directory = Vec::new();
        encode_block(&encoded, self.form.level(), &mut directory)?;
        let page_bytes: usize = pages.iter().map(Vec::len).sum();
        let body = (at + stats.literal_bytes) as usize + names.len() + page_bytes;
        let mut bytes = Vec::with_capacity(HEADER_BYTES as usize + directory.len() + body);
        bytes.extend_from_slice(&MAGIC);
        bytes.extend_from_slice(&VERSION.to_le_bytes());
        bytes.extend_from_slice(&(directory.len() as u64).to_le_bytes());
        bytes.extend_from_slice(&[0; 4]);
        bytes.extend_from_slice(&directory);
        stats.directory_bytes = bytes.len() as u64;
        stats.aux_bytes = names.len() as u64;
        match page_bytes <= HELD_PAGES {
            true => stats.directory_bytes += page_bytes as u64,
            false => stats.aux_bytes += page_bytes as u64,
        }
        for page in &pages {
            bytes.extend_from_slice(page);
        }
        let mut slices = self.slices.iter().peekable();
        for (t, block) in self.rep_tiles.iter().enumerate() {
            bytes.extend_from_slice(block);
            while let Some(slice) = slices.next_if(|slice| slice.tile == t) {
                bytes.extend_from_slice(&slice.stored);
            }
        }
        for block in self.literals {
            bytes.extend_from_slice(block);
        }
        bytes.extend_from_slice(&names);
        Ok(EncodedCluster { bytes, stats })
    }
}

/// A directory page while it is written, with what its next lists are steps from.
#[derive(Default)]
struct PageParts {
    stored: StoredPage,
    certs: Vec<u8>,
    first_tile: u32,
    slice_tile: u32,
    slice_end: u64,
}

impl PageParts {
    /// Lists a slice stored at `at` after the start of the first tile.
    fn push_slice(
        &mut self,
        slice: &StoredSlice,
        at: u64,
        groups: usize,
    ) -> Result<(), IndexError> {
        let tile = u32::try_from(slice.tile).map_err(|_| layout_wrong())?;
        let length = u32::try_from(slice.stored.len()).map_err(|_| layout_wrong())?;
        self.stored.slice_tiles.push(tile - self.slice_tile);
        self.stored.slice_groups.push((slice.group % groups) as u32);
        self.stored.slice_offs.push(at - self.slice_end);
        self.stored.slice_lens.push(length);
        (self.slice_tile, self.slice_end) = (tile, at + u64::from(length));
        Ok(())
    }

    /// Adds the description of the next entry; its stored names go to `names`.
    fn push_shape(&mut self, shape: Shape, names: &mut Vec<u8>) {
        match shape {
            Shape::Contigs(meta, chunks) => {
                self.stored.metas.push(meta);
                for chunk in chunks {
                    self.stored.name_chunks.push(chunk.len() as u32);
                    names.extend_from_slice(&chunk);
                }
            }
            Shape::Slot(bases) => self.stored.lengths.push(bases),
        }
    }

    /// Adds the next member: its description, the tiles of its rows and its literal spans.
    fn push_member(&mut self, draft: Draft, names: &mut Vec<u8>) {
        let bases = draft.table.bases();
        self.push_shape(draft.shape, names);
        let stored = &mut self.stored;
        let mut tiles = draft.placement.row_tiles.as_slice();
        for &count in &draft.placement.row_counts {
            stored.row_counts.push(count);
            let (row, rest) = tiles.split_at(count as usize);
            tiles = rest;
            if let Some(&first) = row.first() {
                let step = i64::from(first) - i64::from(self.first_tile);
                stored.tile_steps.push(zigzag(step) as u32);
                self.first_tile = first;
            }
            (stored.tile_steps).extend(row.windows(2).map(|pair| pair[1] - pair[0]));
        }
        self.certs.extend_from_slice(&draft.placement.row_certs);
        stored
            .lit_counts
            .push(draft.placement.literals.len() as u32);
        let mut before = 0u64;
        for (start, length) in draft.placement.literals {
            stored.lit_lens.push(length);
            stored.lit_pos.push(match start {
                0 => 0,
                _ if start + length == bases => 1,
                _ => 2 + (start - before),
            });
            before = start + length;
        }
    }

    fn finish(self) -> StoredPage {
        StoredPage {
            row_certs: pack_row_certs(&self.certs),
            ..self.stored
        }
    }
}

/// One stored slice while a cluster is encoded: its reference tile, member group and bytes.
struct StoredSlice {
    tile: usize,
    group: usize,
    stored: Vec<u8>,
}

/// Trains a shared Markov model bank (either one narrow-GC model or a 4-GC-bin Order-4 bank)
/// on all reference and literal tiles of the pack.
fn train_pack_bank(reference: &[u8], pooled_lit: &[u8], tile: usize) -> Option<ModelBank> {
    let tiles: Vec<&[u8]> = reference
        .chunks(tile)
        .chain(pooled_lit.chunks(tile))
        .collect();
    ModelBank::train_tiles(&tiles)
}

/// The nonempty slices of all drafts in tile and group order, each capped: pieces that do not
/// fit turn literal. Only pairs of tile and group that hold a piece are visited.
fn slice_drafts(
    drafts: &mut [Draft],
    reference: &Reference,
    tile: u64,
    options: &DeltaOptions,
    (form, stash_left): (Form, &AtomicUsize),
) -> Result<Vec<StoredSlice>, IndexError> {
    let group = options.group as usize;
    let mut cells = Vec::new();
    for (index, draft) in drafts.iter().enumerate() {
        for (at, piece) in draft.pieces.iter().enumerate() {
            if !piece.literal {
                let t = (u64::from(piece.record.rep_start) / tile) as usize;
                cells.push((t, index / group, index, at));
            }
        }
    }
    cells.sort_unstable();
    let runs: Vec<_> = cells.chunk_by(|a, b| (a.0, a.1) == (b.0, b.1)).collect();
    let starts: Vec<Vec<u64>> = if form == Form::Slots {
        Vec::new()
    } else {
        (drafts.par_iter())
            .map(|draft| {
                let mut out = Vec::with_capacity(draft.table.contig_count());
                for block in 0..draft.table.contig_count().div_ceil(CONTIG_BLOCK) {
                    draft.table.block_contigs(block, |_, r| out.push(r.start))?;
                }
                Ok(out)
            })
            .collect::<Result<Vec<_>, IndexError>>()?
    };
    let view: &[Draft] = drafts;
    let tile_bases = |t: usize| (reference.length() - t as u64 * tile).min(tile);
    let capped = (runs.par_iter())
        .map(|run| {
            let pieces: Vec<(usize, usize)> = run.iter().map(|cell| (cell.2, cell.3)).collect();
            let bounds = (tile, tile_bases(run[0].0));
            cap_slice(
                &pieces,
                view,
                &starts,
                bounds,
                (options.slice_cap, form.slice_level()),
            )
        })
        .collect::<Result<Vec<_>, _>>()?;
    let mut slices = Vec::with_capacity(capped.len());
    for (run, capped) in runs.iter().zip(capped) {
        for (index, at) in capped.dropped {
            let draft = &mut drafts[index];
            draft.pieces[at].literal = true;
            // An inline gap came from the stash, which still holds its codes.
            if draft.pieces[at].record.rep_length == 0 {
                continue;
            }
            let span = draft.pieces[at].entry_span(&draft.table);
            let codes = rebuild_piece(reference, &draft.pieces[at])?;
            Stash::keep(&mut draft.stash, span, &codes, stash_left);
        }
        if !capped.stored.is_empty() {
            let (tile, group) = (run[0].0, run[0].1);
            let stored = capped.stored;
            slices.push(StoredSlice {
                tile,
                group,
                stored,
            });
        }
    }
    Ok(slices)
}

/// The slices of the member groups of a directory page, ascending by tile and group.
struct PageSlices {
    keys: Vec<(u32, u32)>,
    starts: Vec<u64>,
    lengths: Vec<u32>,
}

impl PageSlices {
    fn find(&self, tile: usize, group: usize) -> Option<Range<u64>> {
        let key = (u32::try_from(tile).ok()?, u32::try_from(group).ok()?);
        let at = self.keys.binary_search(&key).ok()?;
        let start = self.starts[at];
        Some(start..start + u64::from(self.lengths[at]))
    }

    fn shrink(&mut self) {
        self.keys.shrink_to_fit();
        self.starts.shrink_to_fit();
        self.lengths.shrink_to_fit();
    }

    fn resident_bytes(&self) -> usize {
        capacity_bytes(&self.keys) + capacity_bytes(&self.starts) + capacity_bytes(&self.lengths)
    }
}

/// The contig tables, orders and name chunks of the whole entries of one directory page. Page 0
/// holds the representative before its members.
struct PageContigs {
    tables: Vec<Arc<ContigTable>>,
    /// The first name chunk of each entry among `name_at`, and past the last.
    name_firsts: Vec<u32>,
    name_at: TileRanges,
    orders: Vec<Box<[u32]>>,
}

impl PageContigs {
    fn resident_bytes(&self) -> usize {
        // An `Arc` keeps two counts before its value.
        let tables =
            (self.tables.iter()).map(|table| 2 * size_of::<usize>() + table.memory_bytes());
        capacity_bytes(&self.tables)
            + tables.sum::<usize>()
            + capacity_bytes(&self.name_firsts)
            + self.name_at.resident_bytes()
            + capacity_bytes(&self.orders)
            + (self.orders.iter())
                .map(|order| size_of_val(&**order))
                .sum::<usize>()
    }
}

/// What `ClusterSequence::open_entry` gives.
pub(crate) type OpenEntry = (Arc<ContigTable>, Box<[u32]>, Arc<DirPage>);

/// A decoded directory page: the tables of `count` members from `first_member` on. A cluster
/// opens without its pages, so a read of one window decodes the page of its member alone.
pub(crate) struct DirPage {
    first_member: usize,
    count: usize,
    lengths: Lengths,
    index: TileIndex,
    literals: LiteralTable,
    slices: PageSlices,
    contigs: Option<PageContigs>,
    bytes: usize,
}

/// A directory page that an open entry holds, or one from the decoded cache.
enum NearPage<'a> {
    Held(&'a DirPage),
    Kept(Arc<DirPage>),
}

impl std::ops::Deref for NearPage<'_> {
    type Target = DirPage;

    fn deref(&self) -> &DirPage {
        match self {
            Self::Held(page) => page,
            Self::Kept(page) => page,
        }
    }
}

impl DirPage {
    /// The place of `member` in the lists of this page.
    fn local(&self, member: usize) -> Result<usize, IndexError> {
        (member.checked_sub(self.first_member))
            .filter(|&local| local < self.count)
            .ok_or_else(layout_wrong)
    }

    /// Bases of one of the members of this page.
    fn member_len(&self, member: usize) -> Result<u64, IndexError> {
        Ok(self.lengths.at(self.local(member)?))
    }

    /// The place of whole entry `entry` among `contigs`, where page 0 leads with entry 0.
    fn shape_at(&self, entry: usize) -> usize {
        entry + usize::from(self.first_member == 1) - self.first_member
    }
}

/// An open cluster file: the place of every shared block and directory page. A read asks for the
/// blocks it lacks at once and keeps them decoded in a cache that all clusters share.
pub(crate) struct ClusterSequence {
    source: Arc<dyn ReadAt>,
    /// Whether every byte of the cluster is on a local source or pin, so a second read is cheap.
    local: bool,
    meta_bytes: u64,
    tile: u64,
    group: usize,
    form: Form,
    page_len: usize,
    /// Bases of the shared reference and of the representative that starts it.
    reference: u64,
    rep_bases: u64,
    /// Entries of the cluster (representative first), or slots of a slot pack.
    entry_count: usize,
    /// Stored ranges of the directory pages, and their bytes when the cluster opened with them.
    page_at: TileRanges,
    held_pages: Box<[u8]>,
    /// Pages that a reader still holds, also when they do not fit the decoded cache.
    live_pages: Box<[Mutex<Weak<DirPage>>]>,
    /// Stored ranges of the reference tiles, from `tiles_at` on, and of pooled literal tiles.
    tiles_at: u64,
    rep_at: RepRanges,
    /// Bitset (1 bit/rep tile) recording `BLOCK_RAW` rep tiles without probing mmap.
    raw_rep: Box<[u64]>,
    lit_tiles: TileRanges,
    lit_total: u64,
    /// Where the name chunks of whole entries start.
    names_at: u64,
    /// Serialized zstd `ModelBank` parsed lazily on first compressed tile decode.
    model_bytes: Box<[u8]>,
    models: OnceLock<Vec<MarkovModel>>,
    /// Per-tile CRC verification bitsets for raw mapped reference and literal tiles.
    verified_rep: Box<[AtomicU64]>,
    verified_lit: Box<[AtomicU64]>,
    /// The key of this open cluster in the decoded cache.
    id: u64,
    /// Decoded block cache shared by the reader that opened this cluster.
    decoded: Arc<DecodedCache>,
    /// The blocks that some thread reads and decodes now.
    flights: Mutex<FastMap<Block, Flight>>,
    /// The blocks put into the shared cache, some of which it may have dropped since.
    kept: Mutex<Vec<Block>>,
}

/// Global literal spans between cumulative pool-offset checkpoints (0.5 B/span overhead).
const SPAN_BLOCK: usize = 16;

/// Entry or slot base counts, stored as `u32` whenever all entries fit below 4 Gbp.
enum Lengths {
    Small(Vec<u32>),
    Large(Vec<u64>),
}

impl Lengths {
    fn with_capacity(count: usize) -> Self {
        Self::Small(Vec::with_capacity(count))
    }

    fn push(&mut self, value: u64) {
        match self {
            Self::Small(items) => match u32::try_from(value) {
                Ok(short) => items.push(short),
                Err(_) => {
                    let mut wide = Vec::with_capacity(items.capacity().max(items.len() + 1));
                    wide.extend(items.iter().map(|&n| u64::from(n)));
                    wide.push(value);
                    *self = Self::Large(wide);
                }
            },
            Self::Large(items) => items.push(value),
        }
    }

    fn len(&self) -> usize {
        match self {
            Self::Small(items) => items.len(),
            Self::Large(items) => items.len(),
        }
    }

    fn at(&self, at: usize) -> u64 {
        match self {
            Self::Small(items) => u64::from(items[at]),
            Self::Large(items) => items[at],
        }
    }

    fn shrink(&mut self) {
        match self {
            Self::Small(items) => items.shrink_to_fit(),
            Self::Large(items) => items.shrink_to_fit(),
        }
    }

    fn resident_bytes(&self) -> usize {
        match self {
            Self::Small(items) => capacity_bytes(items),
            Self::Large(items) => capacity_bytes(items),
        }
    }
}

/// Stored byte ranges of reference tiles, relative to `base` when the body fits `u32`.
enum RepRanges {
    Small {
        base: u64,
        starts: Vec<u32>,
        lengths: Vec<u32>,
    },
    Large(Vec<Range<u64>>),
}

impl RepRanges {
    fn with_capacity(tiles: usize, base: u64, compact: bool) -> Self {
        if compact {
            Self::Small {
                base,
                starts: Vec::with_capacity(tiles),
                lengths: Vec::with_capacity(tiles),
            }
        } else {
            Self::Large(Vec::with_capacity(tiles))
        }
    }

    fn push(&mut self, range: Range<u64>) -> Result<(), IndexError> {
        match self {
            Self::Small {
                base,
                starts,
                lengths,
            } => {
                let rel = range
                    .start
                    .checked_sub(*base)
                    .and_then(|d| u32::try_from(d).ok())
                    .ok_or_else(layout_wrong)?;
                let len = u32::try_from(range.end.saturating_sub(range.start))
                    .map_err(|_| layout_wrong())?;
                starts.push(rel);
                lengths.push(len);
            }
            Self::Large(ranges) => ranges.push(range),
        }
        Ok(())
    }

    fn len(&self) -> usize {
        match self {
            Self::Small { starts, .. } => starts.len(),
            Self::Large(ranges) => ranges.len(),
        }
    }

    fn get(&self, at: usize) -> Range<u64> {
        match self {
            Self::Small {
                base,
                starts,
                lengths,
            } => {
                let start = *base + u64::from(starts[at]);
                start..start + u64::from(lengths[at])
            }
            Self::Large(ranges) => ranges[at].clone(),
        }
    }

    fn shrink(&mut self) {
        match self {
            Self::Small {
                starts, lengths, ..
            } => {
                starts.shrink_to_fit();
                lengths.shrink_to_fit();
            }
            Self::Large(ranges) => ranges.shrink_to_fit(),
        }
    }

    fn resident_bytes(&self) -> usize {
        match self {
            Self::Small {
                starts, lengths, ..
            } => capacity_bytes(starts) + capacity_bytes(lengths),
            Self::Large(ranges) => capacity_bytes(ranges),
        }
    }
}

/// Contiguous stored byte ranges of pooled literal tiles, as cumulative `u32` ends when small.
enum TileRanges {
    Small { base: u64, ends: Vec<u32> },
    Large(Vec<Range<u64>>),
}

impl TileRanges {
    fn from_sizes(sizes: &[u32], at: &mut u64) -> Result<Self, IndexError> {
        if sizes.contains(&0) {
            return Err(layout_wrong());
        }
        let base = *at;
        let total = sizes
            .iter()
            .try_fold(0u64, |acc, &bytes| acc.checked_add(u64::from(bytes)))
            .ok_or_else(layout_wrong)?;
        *at = base.checked_add(total).ok_or_else(layout_wrong)?;
        if total <= u64::from(u32::MAX) {
            let mut ends = Vec::with_capacity(sizes.len());
            let mut acc = 0u32;
            for &bytes in sizes {
                acc += bytes;
                ends.push(acc);
            }
            Ok(Self::Small { base, ends })
        } else {
            let mut ranges = Vec::with_capacity(sizes.len());
            let mut cursor = base;
            for &bytes in sizes {
                let end = cursor + u64::from(bytes);
                ranges.push(cursor..end);
                cursor = end;
            }
            Ok(Self::Large(ranges))
        }
    }

    fn len(&self) -> usize {
        match self {
            Self::Small { ends, .. } => ends.len(),
            Self::Large(ranges) => ranges.len(),
        }
    }

    fn get(&self, at: usize) -> Range<u64> {
        match self {
            Self::Small { base, ends } => {
                let start = if at == 0 { 0 } else { u64::from(ends[at - 1]) };
                *base + start..*base + u64::from(ends[at])
            }
            Self::Large(ranges) => ranges[at].clone(),
        }
    }

    fn shrink(&mut self) {
        match self {
            Self::Small { ends, .. } => ends.shrink_to_fit(),
            Self::Large(ranges) => ranges.shrink_to_fit(),
        }
    }

    fn resident_bytes(&self) -> usize {
        match self {
            Self::Small { ends, .. } => capacity_bytes(ends),
            Self::Large(ranges) => capacity_bytes(ranges),
        }
    }
}

/// Entry-local literal `(start, length)` spans, stored as `u32` pairs when all fit below 4 Gbp.
enum LiteralSpans {
    Small(Vec<(u32, u32)>),
    Large(Vec<(u64, u64)>),
}

impl LiteralSpans {
    fn with_capacity(count: usize, compact: bool) -> Self {
        if compact {
            Self::Small(Vec::with_capacity(count))
        } else {
            Self::Large(Vec::with_capacity(count))
        }
    }

    #[inline]
    fn push_checked(&mut self, start: u64, length: u64) -> Result<(), IndexError> {
        match self {
            Self::Small(items) => {
                let s = u32::try_from(start).map_err(|_| layout_wrong())?;
                let l = u32::try_from(length).map_err(|_| layout_wrong())?;
                items.push((s, l));
            }
            Self::Large(items) => items.push((start, length)),
        }
        Ok(())
    }

    #[inline]
    fn len_at(&self, idx: usize) -> u64 {
        match self {
            Self::Small(items) => u64::from(items[idx].1),
            Self::Large(items) => items[idx].1,
        }
    }

    #[inline]
    fn set_start(&mut self, idx: usize, start: u64) -> Result<(), IndexError> {
        match self {
            Self::Small(items) => {
                items[idx].0 = u32::try_from(start).map_err(|_| layout_wrong())?
            }
            Self::Large(items) => items[idx].0 = start,
        }
        Ok(())
    }

    fn slice(&self, range: Range<usize>) -> SpanSlice<'_> {
        match self {
            Self::Small(items) => SpanSlice::Small(&items[range]),
            Self::Large(items) => SpanSlice::Large(&items[range]),
        }
    }

    fn sum_lengths(&self, range: Range<usize>) -> u64 {
        match self {
            Self::Small(items) => items[range].iter().map(|&(_, len)| u64::from(len)).sum(),
            Self::Large(items) => items[range].iter().map(|&(_, len)| len).sum(),
        }
    }

    fn shrink(&mut self) {
        match self {
            Self::Small(items) => items.shrink_to_fit(),
            Self::Large(items) => items.shrink_to_fit(),
        }
    }

    fn resident_bytes(&self) -> usize {
        match self {
            Self::Small(items) => capacity_bytes(items),
            Self::Large(items) => capacity_bytes(items),
        }
    }
}

/// Borrowed slice of one entry's literal `(start, length)` spans.
#[derive(Clone, Copy)]
enum SpanSlice<'a> {
    Small(&'a [(u32, u32)]),
    Large(&'a [(u64, u64)]),
}

impl SpanSlice<'_> {
    fn len(self) -> usize {
        match self {
            Self::Small(items) => items.len(),
            Self::Large(items) => items.len(),
        }
    }

    fn at(self, at: usize) -> (u64, u64) {
        match self {
            Self::Small(items) => {
                let (s, l) = items[at];
                (u64::from(s), u64::from(l))
            }
            Self::Large(items) => items[at],
        }
    }

    fn get(self, at: usize) -> Option<(u64, u64)> {
        match self {
            Self::Small(items) => items.get(at).map(|&(s, l)| (u64::from(s), u64::from(l))),
            Self::Large(items) => items.get(at).copied(),
        }
    }

    /// Index of the first span ending strictly after `pos`.
    fn first_after(self, pos: u64) -> usize {
        match self {
            Self::Small(items) => {
                items.partition_point(|&(start, len)| u64::from(start) + u64::from(len) <= pos)
            }
            Self::Large(items) => items.partition_point(|&(start, len)| start + len <= pos),
        }
    }
}

/// Flat CSR storage of member literal spans relative to `pool_base` in the pooled literal stream.
struct LiteralTable {
    pool_base: u64,
    total_bases: u64,
    span_rows: CompactU32,
    spans: LiteralSpans,
    /// Cumulative literal pool offset relative to `pool_base` every `SPAN_BLOCK` spans.
    checkpoints: Vec<u64>,
}

impl LiteralTable {
    /// Decodes the literal counts, lengths, and positions of the members with `lengths`.
    fn decode(
        values: &mut Values<'_>,
        lengths: &Lengths,
        pool_base: u64,
    ) -> Result<Self, IndexError> {
        let wrong = layout_wrong;
        let entries = lengths.len();
        if values.count()? != entries {
            return Err(wrong());
        }
        let mut span_rows = CompactU32::with_capacity(entries + 1);
        span_rows.push(0);
        let mut total_spans = 0u32;
        for _ in 0..entries {
            total_spans = total_spans.checked_add(values.short()?).ok_or_else(wrong)?;
            span_rows.push(total_spans);
        }
        let count = total_spans as usize;
        if values.count()? != count {
            return Err(wrong());
        }
        let compact = matches!(lengths, Lengths::Small(_));
        let mut spans = LiteralSpans::with_capacity(count, compact);
        let mut checkpoints = Vec::with_capacity(count.div_ceil(SPAN_BLOCK));
        let mut total_bases = 0u64;
        for idx in 0..count {
            let len = values.long()?;
            if len == 0 {
                return Err(wrong());
            }
            if idx.is_multiple_of(SPAN_BLOCK) {
                checkpoints.push(total_bases);
            }
            spans.push_checked(0, len)?;
            total_bases = total_bases.checked_add(len).ok_or_else(wrong)?;
        }
        if values.count()? != count {
            return Err(wrong());
        }
        for entry in 0..entries {
            let entry_len = lengths.at(entry);
            let (a, b) = (
                span_rows.at(entry) as usize,
                span_rows.at(entry + 1) as usize,
            );
            let mut prev_end = 0u64;
            for idx in a..b {
                let len = spans.len_at(idx);
                let start = match values.long()? {
                    0 => 0,
                    1 => entry_len.checked_sub(len).ok_or_else(wrong)?,
                    gap => prev_end.checked_add(gap - 2).ok_or_else(wrong)?,
                };
                let end = start.checked_add(len).ok_or_else(wrong)?;
                if start < prev_end || end > entry_len {
                    return Err(wrong());
                }
                spans.set_start(idx, start)?;
                prev_end = end;
            }
        }
        Ok(Self {
            pool_base,
            total_bases,
            span_rows,
            spans,
            checkpoints,
        })
    }

    fn spans_of(&self, entry: usize) -> SpanSlice<'_> {
        let (a, b) = (
            self.span_rows.at(entry) as usize,
            self.span_rows.at(entry + 1) as usize,
        );
        self.spans.slice(a..b)
    }

    /// Pool base offset of the `at`-th literal span of `entry` via checkpoints (<= 15 adds).
    fn pool_start(&self, entry: usize, at: usize) -> u64 {
        let idx = self.span_rows.at(entry) as usize + at;
        let block = idx / SPAN_BLOCK;
        self.pool_base + self.checkpoints[block] + self.spans.sum_lengths(block * SPAN_BLOCK..idx)
    }

    fn shrink(&mut self) {
        self.span_rows.shrink();
        self.spans.shrink();
        self.checkpoints.shrink_to_fit();
    }

    fn resident_bytes(&self) -> usize {
        self.span_rows.resident_bytes()
            + self.spans.resident_bytes()
            + capacity_bytes(&self.checkpoints)
    }
}

/// One stored block a read needs, or the whole packed bases of a small entry. A slice is named
/// by its reference tile and member group, never by its place in the sparse directory.
#[derive(Clone, Copy, Debug, Eq, Hash, Ord, PartialEq, PartialOrd)]
enum Block {
    Page(usize),
    Rep(usize),
    Slice(usize, usize),
    Literal(usize),
    Whole(usize),
    Super(u32, usize),
}

/// A decoded block: a directory page, packed codes of a reference or literal tile, a slice, or
/// the bases of a small entry.
#[derive(Clone)]
enum Decoded {
    Page(Arc<DirPage>),
    Tile(TileBytes),
    Slice(Arc<SliceIndex>),
    #[cfg_attr(not(test), allow(dead_code))]
    Whole(WholeBlocks),
}

/// A tile that a read-ahead reads for some windows: whether it is literal, its place, whether
/// reads borrow it from the mapped file, and how many of the windows need it.
pub(crate) struct TileRead {
    pub literal: bool,
    pub tile: usize,
    pub range: Range<u64>,
    pub lent: bool,
    pub windows: usize,
}

/// A block that one thread reads while others wait for it: `None` when that thread failed. Reads
/// and decodes run no rayon jobs, so that thread never takes on work that waits for itself.
type Flight = Arc<OnceLock<Option<Decoded>>>;

/// The blocks that a thread reads for all. Dropped, it ends their flights, also after an error.
struct Claim<'a> {
    cluster: &'a ClusterSequence,
    blocks: Vec<Block>,
}

impl Drop for Claim<'_> {
    fn drop(&mut self) {
        if self.blocks.is_empty() {
            return;
        }
        let mut flights = lock(&self.cluster.flights);
        for block in &self.blocks {
            if let Some(flight) = flights.remove(block) {
                let _ = flight.set(None);
            }
        }
    }
}

/// The bases of a whole entry in the blocks of a packed sequence, each with its CRC-32.
pub(crate) type WholeBlocks = Arc<[TileBytes]>;

/// Where member bases copy the shared reference without a change: the strand and the reference
/// bases, read reverse complemented on the reverse strand.
#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub(crate) struct ExactSpan {
    pub reverse: bool,
    pub start: u64,
    pub end: u64,
}

/// Windows of one open cluster known equal without reading them: per window, the reference bases
/// it copies. Equal keys of one process hold equal bases.
#[derive(Clone, Debug, Eq, Hash, PartialEq)]
pub(crate) struct ExactKey {
    pub cluster: u64,
    pub copies: Vec<ExactSpan>,
}

/// Bases of a window that copy bases `bases` of reference tile `tile` but for substitutions.
#[derive(Clone, Debug)]
pub(crate) struct CopyRun {
    /// The first base of the run within the window.
    pub start: u64,
    pub tile: usize,
    pub bases: Range<u32>,
    pub reverse: bool,
    /// Where its substitutions lie among those of the window.
    pub sites: Range<usize>,
}

/// The runs of a window that copy the reference, in order, and their substitutions: `position <<
/// 2 | xor` with the place in the tile and what turns its 2-bit code, ascending in each run.
#[derive(Debug, Default)]
pub(crate) struct CopyRuns {
    pub runs: Vec<CopyRun>,
    pub sites: Vec<u32>,
    /// The tiles looked at, kept for its room.
    tiles: Vec<usize>,
}

impl CopyRuns {
    /// The key of a window of `length` bases of `cluster`, if the runs copy one stretch of the
    /// reference without a change.
    pub(crate) fn exact_key(&self, cluster: &ClusterSequence, length: u64) -> Option<ExactKey> {
        let place = |run: &CopyRun| {
            let start = run.tile as u64 * cluster.tile;
            start + u64::from(run.bases.start)..start + u64::from(run.bases.end)
        };
        let first = self.runs.first().filter(|_| self.sites.is_empty())?;
        let (reverse, mut span, mut end) = (first.reverse, place(first), 0);
        for (index, run) in self.runs.iter().enumerate() {
            let next = place(run);
            if run.start != end || run.reverse != reverse {
                return None;
            }
            end += next.end - next.start;
            match (index, reverse) {
                (0, _) => {}
                (_, false) if next.start == span.end => span.end = next.end,
                (_, true) if next.end == span.start => span.start = next.start,
                _ => return None,
            }
        }
        let copy = ExactSpan {
            reverse,
            start: span.start,
            end: span.end,
        };
        (end == length).then(|| ExactKey {
            cluster: cluster.id,
            copies: vec![copy],
        })
    }
}

impl ClusterSequence {
    /// Allocates a fresh process-unique decoded-cache key for a cluster or slot pack.
    pub(crate) fn next_id() -> u64 {
        static OPENED: AtomicU64 = AtomicU64::new(0);
        OPENED.fetch_add(1, Ordering::Relaxed)
    }

    /// Opens a cluster file and checks its header, directory and block layout.
    #[cfg(test)]
    pub(crate) fn open(source: Arc<dyn ReadAt>) -> Result<Self, IndexError> {
        let mut header = [0u8; HEADER_BYTES as usize];
        source.read_exact_at(0, &mut header)?;
        let stored = header.get(20..28).and_then(|bytes| bytes.try_into().ok());
        let stored = u64::from_le_bytes(stored.ok_or_else(layout_wrong)?);
        let mut meta_bytes = HEADER_BYTES.checked_add(stored).ok_or_else(layout_wrong)?;
        if meta_bytes > source.size() {
            return Err(layout_wrong());
        }
        // A manifest records whether the pages come with the header; here the header tells.
        with_bytes(source.as_ref(), HEADER_BYTES..meta_bytes, &[], |block| {
            let directory = decode_block(block, BLOCK_LIMIT)?;
            if let Ok(header) =
                postcard::from_bytes::<PackHeader>(directory.get(1..).unwrap_or(&[]))
            {
                let pages: usize = header.page_sizes.iter().map(|&size| size as usize).sum();
                meta_bytes += if pages <= HELD_PAGES { pages as u64 } else { 0 };
            }
            Ok(())
        })?;
        Self::open_with_id(source, meta_bytes, Self::next_id())
    }

    /// Opens a cluster file whose header and directory take its first `meta_bytes`, as its
    /// record says, in one read, under a caller-chosen cache key, so a reopen reuses cached tiles.
    #[cfg(test)]
    pub(crate) fn open_with_id(
        source: Arc<dyn ReadAt>,
        meta_bytes: u64,
        id: u64,
    ) -> Result<Self, IndexError> {
        Self::open_in(source, meta_bytes, id, DecodedCache::shared())
    }

    /// As `open_with_id`, storing decoded blocks in `decoded`.
    pub(crate) fn open_in(
        source: Arc<dyn ReadAt>,
        meta_bytes: u64,
        id: u64,
        decoded: Arc<DecodedCache>,
    ) -> Result<Self, IndexError> {
        let stored = meta_bytes
            .checked_sub(HEADER_BYTES)
            .ok_or_else(layout_wrong)?;
        if meta_bytes > source.size() || stored > BLOCK_LIMIT as u64 {
            return Err(layout_wrong());
        }
        with_bytes(source.as_ref(), 0..meta_bytes, &[], |meta| {
            Self::from_meta_in(source.clone(), meta, id, decoded.clone())
        })
    }

    /// Opens a cluster file from `meta`, its header and directory block read already: checks the
    /// header, that the block takes all of `meta`, its CRC-32, the directory and the layout.
    #[cfg(test)]
    #[allow(dead_code)]
    pub(crate) fn from_meta(
        source: Arc<dyn ReadAt>,
        meta: &[u8],
        id: u64,
    ) -> Result<Self, IndexError> {
        Self::from_meta_in(source, meta, id, DecodedCache::shared())
    }

    /// As `from_meta`, storing decoded blocks in `decoded`.
    pub(crate) fn from_meta_in(
        source: Arc<dyn ReadAt>,
        meta: &[u8],
        id: u64,
        decoded: Arc<DecodedCache>,
    ) -> Result<Self, IndexError> {
        let wrong = layout_wrong;
        let (header, rest) = (meta.split_at_checked(HEADER_BYTES as usize)).ok_or_else(wrong)?;
        if header[..16] != MAGIC || header[16..20] != VERSION.to_le_bytes() {
            return Err(IndexError::format("not a cluster sequence of this version"));
        }
        let stored = u64::from_le_bytes(header[20..28].try_into().map_err(|_| wrong())?);
        let (block, pages) = (usize::try_from(stored).ok())
            .and_then(|stored| rest.split_at_checked(stored))
            .ok_or_else(wrong)?;
        // This version sets no header flags, so reserved bytes are zero.
        if meta.len() as u64 > source.size() || header[28..] != [0; 4] {
            return Err(wrong());
        }
        let directory = decode_block(block, BLOCK_LIMIT)?;
        let (&tag, rest) = directory.split_first().ok_or_else(wrong)?;
        let form = match tag {
            HEAD_CONTIGS => Form::Contigs,
            HEAD_SLOTS => Form::Slots,
            _ => return Err(wrong()),
        };
        let body_at = HEADER_BYTES + stored;
        Self::layout(source, (form, Values(rest)), (body_at, pages), id, decoded)
    }

    /// Reads the `PackHeader` in `values` and places every stored block from `body_at` on: the
    /// pages, where `held` has their bytes or none, each reference tile and its slices, literal
    /// tiles and names.
    fn layout(
        source: Arc<dyn ReadAt>,
        (form, mut values): (Form, Values<'_>),
        (body_at, held): (u64, &[u8]),
        id: u64,
        decoded: Arc<DecodedCache>,
    ) -> Result<Self, IndexError> {
        let wrong = layout_wrong;
        let options = DeltaOptions {
            tile_bases: values.short()?,
            group: values.short()?,
            ..DeltaOptions::default()
        };
        options.validate()?;
        let (tile, group) = (u64::from(options.tile_bases), options.group as usize);
        let reference = values.long()?;
        let rep_bases = values.long()?;
        let entry_count = values.short()? as usize;
        let lit_total = values.long()?;
        let (page_sizes, rep_tiles, rep_slice_bytes) =
            (values.list()?, values.list()?, values.list()?);
        let (raw_rep_bytes, literal_tiles) = (values.bytes()?, values.list()?);
        let (names_bytes, model_zstd) = (values.long()?, values.bytes()?);
        let page_len = page_len(form, group);
        let least = usize::from(form == Form::Contigs);
        let pages = (entry_count.saturating_sub(1).div_ceil(page_len)).max(least);
        let tiles = reference.div_ceil(tile) as usize;
        if !values.0.is_empty()
            || entry_count == 0
            || reference >= u64::from(REPEATED)
            || reference < rep_bases
            || page_sizes.len() != pages
            || rep_tiles.len() != tiles
            || rep_slice_bytes.len() != tiles
            || raw_rep_bytes.len() != tiles.div_ceil(8)
            || rep_tiles.contains(&0)
            || literal_tiles.len() as u64 != lit_total.div_ceil(tile)
            || (form == Form::Slots && names_bytes > 0)
        {
            return Err(wrong());
        }
        let raw_rep = unpack_bits(raw_rep_bytes, tiles)?;
        let page_bytes: u64 = page_sizes.iter().map(|&size| u64::from(size)).sum();
        // The writer holds the pages with the header whenever they are few.
        if held.len() as u64 != page_bytes && (!held.is_empty() || page_bytes <= HELD_PAGES as u64)
        {
            return Err(wrong());
        }
        let size = source.size();
        let tile_bytes = (rep_tiles
            .iter()
            .chain(&rep_slice_bytes)
            .chain(&literal_tiles))
        .map(|&bytes| u64::from(bytes))
        .sum::<u64>();
        // All blocks together take the file exactly, so no place below passes its end.
        let taken = [body_at, page_bytes, tile_bytes, names_bytes];
        if taken
            .iter()
            .try_fold(0u64, |sum, &part| sum.checked_add(part))
            != Some(size)
        {
            return Err(wrong());
        }
        let mut at = body_at;
        let meta_bytes = body_at + held.len() as u64;
        let mut page_at = TileRanges::from_sizes(&page_sizes, &mut at)?;
        let tiles_at = at;
        let compact = size - tiles_at <= u64::from(u32::MAX);
        let mut rep_at = RepRanges::with_capacity(tiles, at, compact);
        for (&bytes, &slices) in rep_tiles.iter().zip(&rep_slice_bytes) {
            let rep_end = at + u64::from(bytes);
            rep_at.push(at..rep_end)?;
            at = rep_end + u64::from(slices);
        }
        let mut lit_tiles = TileRanges::from_sizes(&literal_tiles, &mut at)?;
        let local = source.read_cost_at(0, size) == ReadCost::Local;
        page_at.shrink();
        rep_at.shrink();
        lit_tiles.shrink();
        Ok(Self {
            source,
            local,
            meta_bytes,
            tile,
            group,
            form,
            page_len,
            reference,
            rep_bases,
            entry_count,
            page_at,
            held_pages: held.into(),
            live_pages: (0..pages).map(|_| Mutex::default()).collect(),
            verified_rep: verified_bits(rep_at.len()),
            verified_lit: verified_bits(lit_tiles.len()),
            rep_at,
            raw_rep,
            lit_tiles,
            lit_total,
            tiles_at,
            names_at: at,
            model_bytes: model_zstd.into(),
            models: OnceLock::new(),
            id,
            decoded,
            flights: Mutex::default(),
            kept: Mutex::default(),
        })
    }

    /// Returns parsed Markov tile models, decompressing and parsing `model_bytes` once lazily.
    fn models(&self) -> Result<&[MarkovModel], IndexError> {
        if let Some(models) = self.models.get() {
            return Ok(models);
        }
        if self.model_bytes.is_empty() {
            return Ok(&[]);
        }
        let mut parsed = parse_model_bytes(&self.model_bytes)?;
        parsed.shrink_to_fit();
        Ok(self.models.get_or_init(|| parsed))
    }

    /// Upper file-offset bound of the slice region immediately following reference tile `t`.
    fn tile_slice_end(&self, t: usize) -> u64 {
        if t + 1 < self.rep_at.len() {
            self.rep_at.get(t + 1).start
        } else if self.lit_tiles.len() > 0 {
            self.lit_tiles.get(0).start
        } else {
            self.names_at
        }
    }

    /// Decodes directory page `page_idx` and checks its tables and the places of its slices.
    fn decode_page(&self, page_idx: usize, stored: &[u8]) -> Result<Arc<DirPage>, IndexError> {
        let wrong = layout_wrong;
        if page_idx >= self.page_at.len() || stored.is_empty() {
            return Err(wrong());
        }
        let raw = decode_block(stored, BLOCK_LIMIT)?;
        let mut values = Values(&raw);
        let first_member = 1 + page_idx * self.page_len;
        let count = self.page_len.min(self.entry_count - first_member);
        let first_group = page_idx * (self.page_len / self.group);
        let (pool_base, name_base) = (values.long()?, values.long()?);
        let metas = values.count()?;
        let whole = self.form == Form::Contigs;
        let lead = usize::from(whole && page_idx == 0);
        if metas != if whole { count + lead } else { 0 } {
            return Err(wrong());
        }
        let mut lengths = Lengths::with_capacity(count);
        let (mut tables, mut orders) = (Vec::with_capacity(metas), Vec::with_capacity(metas));
        let mut name_firsts = Vec::with_capacity(metas + 1);
        let mut chunks = 0u32;
        name_firsts.push(chunks);
        for at in 0..metas {
            let (table, runs_offset) = (values.bytes()?, values.long()?);
            // Directory block already passed CRC-32; skip redundant inner table CRCs.
            let table = ContigTable::decode_trusted(table, runs_offset)?;
            let order = values.list()?;
            if !permutes(&order, table.contig_count()) {
                return Err(wrong());
            }
            chunks = u32::try_from(table.contig_count().div_ceil(NAME_CHUNK))
                .ok()
                .and_then(|more| chunks.checked_add(more))
                .ok_or_else(wrong)?;
            name_firsts.push(chunks);
            match at < lead {
                true if table.bases() != self.rep_bases => return Err(wrong()),
                true => {}
                false => lengths.push(table.bases()),
            }
            tables.push(Arc::new(table));
            orders.push(order.into_boxed_slice());
        }
        let name_sizes = values.list()?;
        if name_sizes.len() != chunks as usize {
            return Err(wrong());
        }
        let mut names_end = self.names_at.checked_add(name_base).ok_or_else(wrong)?;
        let mut name_at = TileRanges::from_sizes(&name_sizes, &mut names_end)?;
        if names_end > self.source.size() {
            return Err(wrong());
        }
        if values.count()? != if whole { 0 } else { count } {
            return Err(wrong());
        }
        while lengths.len() < count {
            lengths.push(values.long()?);
        }
        let tiles = self.rep_at.len();
        let mut index = TileIndex::decode(&mut values, &lengths, tiles)?;
        let mut literals = LiteralTable::decode(&mut values, &lengths, pool_base)?;
        if pool_base
            .checked_add(literals.total_bases)
            .is_none_or(|end| end > self.lit_total)
        {
            return Err(wrong());
        }
        let mut slices = self.decode_slices(&mut values, (first_group, count))?;
        if !values.0.is_empty() {
            return Err(wrong());
        }
        lengths.shrink();
        index.shrink();
        literals.shrink();
        slices.shrink();
        name_at.shrink();
        let contigs = whole.then_some(PageContigs {
            tables,
            name_firsts,
            name_at,
            orders,
        });
        let bytes = size_of::<DirPage>()
            + 2 * size_of::<usize>()
            + lengths.resident_bytes()
            + index.resident_bytes()
            + literals.resident_bytes()
            + slices.resident_bytes()
            + contigs.as_ref().map_or(0, PageContigs::resident_bytes);
        let page = Arc::new(DirPage {
            first_member,
            count,
            lengths,
            index,
            literals,
            slices,
            contigs,
            bytes,
        });
        *lock(&self.live_pages[page_idx]) = Arc::downgrade(&page);
        Ok(page)
    }

    /// Reads the slice list of a page of `count` members from group `first_group` on: each lies
    /// among the slices of its tile, tiles and groups ascend, and none is empty.
    fn decode_slices(
        &self,
        values: &mut Values<'_>,
        (first_group, count): (usize, usize),
    ) -> Result<PageSlices, IndexError> {
        let wrong = layout_wrong;
        let groups = count.div_ceil(self.group);
        let (tile_steps, places) = (values.list()?, values.list()?);
        let listed = tile_steps.len();
        if places.len() != listed || values.count()? != listed {
            return Err(wrong());
        }
        let mut steps = Vec::with_capacity(listed);
        for _ in 0..listed {
            steps.push(values.long()?);
        }
        let lengths = values.list()?;
        if lengths.len() != listed || lengths.contains(&0) {
            return Err(wrong());
        }
        let base = self.tiles_at;
        let (mut keys, mut starts) = (Vec::with_capacity(listed), Vec::with_capacity(listed));
        let (mut tile, mut end) = (0u32, 0u64);
        for at in 0..listed {
            tile = tile.checked_add(tile_steps[at]).ok_or_else(wrong)?;
            let key = (tile, first_group as u32 + places[at]);
            let start = end.checked_add(steps[at]).ok_or_else(wrong)?;
            end = (start.checked_add(u64::from(lengths[at]))).ok_or_else(wrong)?;
            let t = tile as usize;
            let sound = t < self.rep_at.len()
                && (places[at] as usize) < groups
                && keys.last().is_none_or(|&last| last < key)
                && base + start >= self.rep_at.get(t).end
                && base + end <= self.tile_slice_end(t);
            if !sound {
                return Err(wrong());
            }
            keys.push(key);
            starts.push(base + start);
        }
        Ok(PageSlices {
            keys,
            starts,
            lengths,
        })
    }

    fn cached_page(&self, page: usize) -> Option<Arc<DirPage>> {
        match self.decoded.get_block(self.id, Block::Page(page)) {
            Some(Decoded::Page(page)) => Some(page),
            _ => lock(self.live_pages.get(page)?).upgrade(),
        }
    }

    fn dir_page(&self, page: usize) -> Result<Arc<DirPage>, IndexError> {
        if let Some(cached) = self.cached_page(page) {
            return Ok(cached);
        }
        let decoded = self.decode_with(&[Block::Page(page)], None)?;
        match decoded.into_iter().next() {
            Some(Decoded::Page(page)) => Ok(page),
            _ => Err(layout_wrong()),
        }
    }

    /// The directory page of `entry`, if it has one: the representative of a slot pack has none.
    fn page_of(&self, entry: usize) -> Option<usize> {
        match entry {
            0 => (self.form == Form::Contigs).then_some(0),
            entry => Some((entry - 1) / self.page_len),
        }
    }

    /// As `page_for`, from page `held` of an open entry when it is that one, which takes neither a
    /// lookup nor a count that other threads share.
    fn page_near<'a>(
        &self,
        slot: usize,
        read: bool,
        held: Option<&'a DirPage>,
    ) -> Result<Option<NearPage<'a>>, IndexError> {
        match held.filter(|page| slot > 0 && page.local(slot).is_ok()) {
            Some(page) => Ok(Some(NearPage::Held(page))),
            None => Ok(self.page_for(slot, read)?.map(NearPage::Kept)),
        }
    }

    /// The page of member `slot`, read when `read` is set; `None` for the representative, whose
    /// bases need none, and for a page that is not decoded otherwise.
    fn page_for(&self, slot: usize, read: bool) -> Result<Option<Arc<DirPage>>, IndexError> {
        match self.page_of(slot).filter(|_| slot > 0) {
            Some(page) if read => self.dir_page(page).map(Some),
            Some(page) => Ok(self.cached_page(page)),
            None => Ok(None),
        }
    }

    fn slot_bases(&self, slot: usize, page: Option<&DirPage>) -> Result<u64, IndexError> {
        match page {
            _ if slot == 0 => Ok(self.rep_bases),
            Some(page) => page.member_len(slot),
            None => Err(layout_wrong()),
        }
    }

    fn member_tables<'a>(
        &self,
        entry: usize,
        page: Option<&'a DirPage>,
    ) -> Result<(&'a TileIndex, &'a LiteralTable, usize), IndexError> {
        let page = page.ok_or_else(layout_wrong)?;
        Ok((&page.index, &page.literals, page.local(entry)?))
    }

    /// Verifies that every slice referenced by member tile lists exists and no orphan slices exist.
    #[cfg(test)]
    pub(crate) fn verify_slices(&self) -> Result<(), IndexError> {
        let _ = self.models()?;
        for p in 0..self.page_at.len() {
            let page = self.dir_page(p)?;
            let mut needed = std::collections::BTreeSet::new();
            for local in 0..page.count {
                let group = ((page.first_member + local - 1) / self.group) as u32;
                needed.extend(page.index.all(local).iter().map(|t| (t, group)));
            }
            if !needed.iter().eq(&page.slices.keys) {
                return Err(slices_wrong());
            }
        }
        Ok(())
    }

    /// Bytes read to open the cluster, which a manifest records as `meta_bytes`: the header, the
    /// directory block and the pages held with them.
    pub(crate) fn meta_bytes(&self) -> u64 {
        self.meta_bytes
    }

    /// Bytes this open cluster holds: itself and the capacity of every vector of its directory.
    /// Decoded blocks and pages live in the shared cache instead.
    pub(crate) fn resident_bytes(&self) -> usize {
        let models = self.models.get().map_or(0, |m| {
            capacity_bytes(m) + m.iter().map(MarkovModel::memory_bytes).sum::<usize>()
        });
        size_of::<Self>()
            + self.page_at.resident_bytes()
            + self.held_pages.len()
            + size_of_val(&*self.live_pages)
            + self.rep_at.resident_bytes()
            + self.raw_rep.len() * size_of::<u64>()
            + self.lit_tiles.resident_bytes()
            + self.model_bytes.len()
            + models
            + self.verified_rep.len() * size_of::<AtomicU64>()
            + self.verified_lit.len() * size_of::<AtomicU64>()
    }

    /// Entries of the cluster, the representative first; slots of a slot pack.
    pub(crate) fn entry_count(&self) -> usize {
        self.entry_count
    }

    /// Whether the cluster is a slot pack of clean sequences, without contig tables or names.
    pub(crate) fn slot_pack(&self) -> bool {
        self.form == Form::Slots
    }

    /// The page of whole entry `entry` and the place of the entry among its contig tables.
    fn shape_page(&self, entry: usize) -> Result<(Arc<DirPage>, usize), IndexError> {
        if entry >= self.entry_count {
            return Err(IndexError::NoEntry(entry as u32));
        }
        let page = match self.page_of(entry).filter(|_| self.form == Form::Contigs) {
            Some(page) => self.dir_page(page)?,
            None => {
                return Err(IndexError::Input(
                    "a slot pack keeps no contig tables".into(),
                ));
            }
        };
        let at = page.shape_at(entry);
        Ok((page, at))
    }

    /// The contig table of an entry; a slot pack has none.
    pub(crate) fn table(&self, entry: usize) -> Result<Arc<ContigTable>, IndexError> {
        let (page, at) = self.shape_page(entry)?;
        let contigs = page.contigs.as_ref().ok_or_else(layout_wrong)?;
        Ok(contigs.tables[at].clone())
    }

    /// The contig table of an entry, the input contig index of each stored contig when they are
    /// reordered, and the page that holds both.
    pub(crate) fn open_entry(&self, entry: usize) -> Result<OpenEntry, IndexError> {
        let (page, at) = self.shape_page(entry)?;
        let contigs = page.contigs.as_ref().ok_or_else(layout_wrong)?;
        Ok((contigs.tables[at].clone(), contigs.orders[at].clone(), page))
    }

    /// The digest of the contig table, order and stored names of an entry, as `Check` has it.
    fn digest_shape(&self, entry: usize) -> Result<u64, IndexError> {
        let mut table = Vec::new();
        self.table(entry)?.encode(&mut table);
        let (page, at) = self.shape_page(entry)?;
        let contigs = page.contigs.as_ref().ok_or_else(layout_wrong)?;
        let chunks = contigs.name_firsts[at] as usize..contigs.name_firsts[at + 1] as usize;
        let mut names = Vec::with_capacity(chunks.len());
        for chunk in chunks {
            let range = contigs.name_at.get(chunk);
            let read = |bytes: &[u8]| Ok(bytes.to_vec());
            names.push(with_bytes(self.source.as_ref(), range, &[], read)?);
        }
        let names = names.iter().map(Vec::as_slice);
        Ok(Check::digest_shape(&table, &contigs.orders[at], names))
    }

    /// The source of the cluster file, which its stored ranges are offsets into.
    pub(crate) fn source(&self) -> &Arc<dyn ReadAt> {
        &self.source
    }

    /// The contig names of an entry, in contig order.
    #[cfg(test)]
    pub(crate) fn contig_names(&self, entry: usize) -> Result<Vec<Vec<u8>>, IndexError> {
        let count = self.table(entry)?.contig_count();
        let all: Vec<u32> = (0..count as u32).collect();
        Ok(self
            .contig_names_of(entry, &all)?
            .into_iter()
            .map(|(_, name)| name)
            .collect())
    }

    /// The names of contigs `wanted` of an entry, in the order asked, each with its contig.
    /// Reads and decompresses only the 64-contig trailing name chunks holding `wanted`.
    pub(crate) fn contig_names_of(
        &self,
        entry: usize,
        wanted: &[u32],
    ) -> Result<Vec<(u32, Vec<u8>)>, IndexError> {
        let (page, at) = self.shape_page(entry)?;
        let contigs = page.contigs.as_ref().ok_or_else(layout_wrong)?;
        let count = contigs.tables[at].contig_count();
        if wanted.is_empty() {
            return Ok(Vec::new());
        }
        let mut order: Vec<usize> = (0..wanted.len()).collect();
        order.sort_unstable_by_key(|&at| wanted[at]);
        if let Some(&last_at) = order.last() {
            let contig = wanted[last_at];
            if contig as usize >= count {
                return Err(IndexError::Input(format!(
                    "contig {contig} is not in this entry"
                )));
            }
        }
        let first_chunk = contigs.name_firsts[at] as usize;
        let mut chunks: Vec<usize> = order
            .iter()
            .map(|&at| wanted[at] as usize / NAME_CHUNK)
            .collect();
        chunks.dedup();
        let mut names = vec![Vec::new(); wanted.len()];
        let mut pos = 0usize;
        let mut extract = |local_ch: usize, stored: &[u8]| -> Result<(), IndexError> {
            let expected = (count - local_ch * NAME_CHUNK).min(NAME_CHUNK);
            let base = local_ch * NAME_CHUNK;
            let end_idx = base + expected;
            let start_pos = pos;
            while pos < order.len() && (wanted[order[pos]] as usize) < end_idx {
                pos += 1;
            }
            extract_chunk_names(
                stored,
                expected,
                base,
                wanted,
                &order[start_pos..pos],
                &mut names,
            )
        };
        if use_mmap(self.source.as_ref()) {
            let mut done = 0usize;
            for &ch in &chunks {
                let range = contigs.name_at.get(first_chunk + ch);
                let mut res = None;
                let mapped =
                    self.source
                        .with_mapped(range.start, range.end - range.start, &mut |bytes| {
                            res = Some(extract(ch, bytes))
                        });
                if !mapped {
                    break;
                }
                res.ok_or_else(layout_wrong)??;
                done += 1;
            }
            if done == chunks.len() {
                return Ok(wanted.iter().copied().zip(names).collect());
            }
            chunks.drain(..done);
        }
        let ranges: Vec<Range<u64>> = chunks
            .iter()
            .map(|&ch| contigs.name_at.get(first_chunk + ch))
            .collect();
        let joined = join_ranges(ranges.clone());
        let mut buffers: Vec<Vec<u8>> = joined
            .iter()
            .map(|r| vec![0u8; (r.end - r.start) as usize])
            .collect();
        {
            let mut reads: Vec<(u64, &mut [u8])> = joined
                .iter()
                .zip(&mut buffers)
                .map(|(r, buf)| (r.start, buf.as_mut_slice()))
                .collect();
            self.source.read_ranges_at(&mut reads)?;
        }
        let fetched = Fetched {
            ranges,
            joined,
            buffers,
        };
        for (at, &ch) in chunks.iter().enumerate() {
            extract(ch, fetched.bytes(at))?;
        }
        Ok(wanted.iter().copied().zip(names).collect())
    }

    /// Replaces `out` with bases `range` of a contig of an entry (contig coordinates) as upper
    /// case ASCII, as `PackedSequence::read` does.
    #[cfg(test)]
    pub(crate) fn read(
        &self,
        entry: usize,
        contig: usize,
        range: Range<u64>,
        out: &mut Vec<u8>,
    ) -> Result<(), IndexError> {
        let bounds = self.table(entry)?.contig_range(contig)?;
        if range.start > range.end || range.end > bounds.end - bounds.start {
            return Err(IndexError::Input(format!(
                "bases {range:?} lie outside contig {contig}"
            )));
        }
        self.read_bases(
            entry,
            bounds.start + range.start..bounds.start + range.end,
            out,
        )
    }

    /// Replaces `out` with bases `range` of an entry (entry coordinates) as upper case ASCII.
    /// Every block is checked against its CRC-32, and every base must be rebuilt.
    #[cfg(test)]
    pub(crate) fn read_bases(
        &self,
        entry: usize,
        range: Range<u64>,
        out: &mut Vec<u8>,
    ) -> Result<(), IndexError> {
        self.read_bases_lits((entry, None), range, None, out)
    }

    /// As `read_bases`, consulting optional per-entry prefetched literal tiles before I/O.
    pub(crate) fn read_bases_lits(
        &self,
        (entry, held): (usize, Option<&DirPage>),
        range: Range<u64>,
        lits: Option<&LitTiles>,
        out: &mut Vec<u8>,
    ) -> Result<(), IndexError> {
        self.read_slot_lits((entry, held), range.clone(), lits, out)?;
        if self.form == Form::Contigs {
            let near =
                held.and_then(|page| page.contigs.as_ref()?.tables.get(page.shape_at(entry)));
            let table = match near {
                Some(table) => table,
                None => &self.table(entry)?,
            };
            for run in table.runs_in(range.clone()) {
                let from = run.start.max(range.start) - range.start;
                let to = (run.start + u64::from(run.length)).min(range.end) - range.start;
                out[from as usize..to as usize].fill(run.byte);
            }
        }
        Ok(())
    }

    /// Bases of a slot of a slot pack, or of an entry.
    pub(crate) fn slot_len(&self, slot: usize) -> Result<u64, IndexError> {
        if slot >= self.entry_count {
            return Err(IndexError::NoEntry(slot as u32));
        }
        let page = self.page_for(slot, true)?;
        self.slot_bases(slot, page.as_deref())
    }

    /// Resident bases of `slot` without remote I/O: on local storage loads the
    /// directory page, on remote storage gives `None` when that is not decoded.
    pub(crate) fn slot_len_resident(&self, slot: usize) -> Option<u64> {
        if slot >= self.entry_count {
            return None;
        }
        let page = self.page_for(slot, self.local).ok()?;
        self.slot_bases(slot, page.as_deref()).ok()
    }

    /// Replaces `out` with the clean bases `range` of a slot (from zero in the slot) as upper
    /// case ASCII. Bytes of ambiguity runs read as A: the sample that owns a slot overlays its
    /// runs once. Every block is checked against its CRC-32, and every base must be rebuilt.
    #[cfg(test)]
    pub(crate) fn read_slot(
        &self,
        slot: usize,
        range: Range<u64>,
        out: &mut Vec<u8>,
    ) -> Result<(), IndexError> {
        self.read_slot_lits((slot, None), range, None, out)
    }

    /// As `read_slot`, consulting optional per-entry prefetched literal tiles before I/O.
    pub(crate) fn read_slot_lits(
        &self,
        (slot, held): (usize, Option<&DirPage>),
        range: Range<u64>,
        lits: Option<&LitTiles>,
        out: &mut Vec<u8>,
    ) -> Result<(), IndexError> {
        out.clear();
        if slot >= self.entry_count {
            return Err(IndexError::NoEntry(slot as u32));
        }
        let page = self.page_near(slot, true, held)?;
        let bases = self.slot_bases(slot, page.as_deref())?;
        if range.start > range.end || range.end > bases {
            return Err(IndexError::Input(format!(
                "bases {range:?} lie outside the entry"
            )));
        }
        if range.is_empty() {
            return Ok(());
        }
        // Only entries up to `WHOLE_BASES` are ever cached whole.
        let whole = (bases <= WHOLE_BASES)
            .then(|| self.decoded.get_block(self.id, Block::Whole(slot)))
            .flatten();
        if let Some(Decoded::Whole(blocks)) = whole {
            unpack_blocks(&blocks, range.clone(), out);
        } else {
            self.rebuild_with(slot, page.as_deref(), &range, lits, out)?;
        }
        if out.len() as u64 != range.end - range.start {
            return Err(coverage_wrong());
        }
        Ok(())
    }

    /// The packed bases of a small entry in the blocks of a packed sequence, each with its
    /// CRC-32, from the decoded cache or rebuilt once; `None` for a large entry.
    #[cfg(test)]
    pub(crate) fn whole_blocks(&self, entry: usize) -> Result<Option<WholeBlocks>, IndexError> {
        if entry >= self.entry_count {
            return Err(IndexError::NoEntry(entry as u32));
        }
        let page = self.page_for(entry, true)?;
        let bases = self.slot_bases(entry, page.as_deref())?;
        if bases > WHOLE_BASES {
            return Ok(None);
        }
        let key = (self.id, Block::Whole(entry));
        if let Some(Decoded::Whole(blocks)) = self.decoded.get_block(key.0, key.1) {
            return Ok(Some(blocks));
        }
        let mut bases_read = Vec::with_capacity(bases as usize);
        self.rebuild(entry, page.as_deref(), &(0..bases), &mut bases_read)?;
        let blocks: WholeBlocks = packed_blocks(&bases_read).into();
        self.keep(key.1, Decoded::Whole(blocks.clone()));
        Ok(Some(blocks))
    }

    /// Returns cached whole-entry packed blocks if already resident in `DecodedCache`, never
    /// rebuilding a cold entry.
    pub(crate) fn cached_whole(&self, entry: usize) -> Option<WholeBlocks> {
        match self.decoded.get_block(self.id, Block::Whole(entry))? {
            Decoded::Whole(blocks) => Some(blocks),
            _ => None,
        }
    }

    /// Warms whole-entry 2-bit blocks for a hot small clustered entry on its 2nd+ screen touch,
    /// returning `true` when `Block::Whole(entry)` is resident in `DecodedCache`.
    pub(crate) fn warm_whole(&self, entry: usize) -> bool {
        if !self.local || entry >= self.entry_count || self.slot_pack() {
            return false;
        }
        let Ok(page) = self.page_for(entry, true) else {
            return false;
        };
        let Ok(bases) = self.slot_bases(entry, page.as_deref()) else {
            return false;
        };
        if bases > WHOLE_BASES {
            return false;
        }
        let key = (self.id, Block::Whole(entry));
        if self.decoded.contains(key.0, key.1) {
            return true;
        }
        if !self.decoded.touch_super(self.id, 0, entry) {
            return false;
        }
        let mut full = Vec::with_capacity(bases as usize);
        if self
            .rebuild(entry, page.as_deref(), &(0..bases), &mut full)
            .is_err()
        {
            return false;
        }
        let blocks: WholeBlocks = packed_blocks(&full).into();
        self.keep(key.1, Decoded::Whole(blocks));
        self.decoded.contains(key.0, key.1)
    }

    /// Appends bases `range` of an entry, rebuilt from its stored blocks, with the bytes of its
    /// ambiguity runs as A.
    fn rebuild(
        &self,
        entry: usize,
        page: Option<&DirPage>,
        range: &Range<u64>,
        out: &mut Vec<u8>,
    ) -> Result<(), IndexError> {
        self.rebuild_with(entry, page, range, None, out)
    }

    fn rebuild_with(
        &self,
        entry: usize,
        page: Option<&DirPage>,
        range: &Range<u64>,
        lits: Option<&LitTiles>,
        out: &mut Vec<u8>,
    ) -> Result<(), IndexError> {
        if range.is_empty() {
            return Ok(());
        }
        out.reserve((range.end - range.start) as usize);
        if self.local {
            return self.rebuild_local(entry, page, range, out);
        }
        if entry == 0 {
            let (first, last) = (range.start / self.tile, (range.end - 1) / self.tile);
            let blocks: Vec<Block> = (first..=last).map(|t| Block::Rep(t as usize)).collect();
            let decoded = self.decode_with(&blocks, None)?;
            for (block, data) in blocks.iter().zip(&decoded) {
                if let (Block::Rep(t), Decoded::Tile(packed)) = (block, data) {
                    let start = *t as u64 * self.tile;
                    let from = range.start.max(start) - start;
                    let to = range.end.min(start + self.tile_bases(*t)) - start;
                    unpack_2bit_slice(packed, 0, from..to, out);
                }
            }
            return Ok(());
        }
        let (index, literals, local) = self.member_tables(entry, page)?;
        // When every slice for `range` is already cached (e.g. after network batch prefetch),
        // load only the exact referenced `Rep` and `Literal` tiles instead of all row candidates.
        let slices = self.slice_blocks_in(index, literals, local, entry, range);
        let cached_slices: Option<Vec<Arc<SliceIndex>>> = slices
            .iter()
            .map(|&block| self.cached_slice(block))
            .collect();
        if let Some(decoded_slices) = cached_slices {
            let mut blocks = Vec::with_capacity(slices.len() + 4);
            let mut found = Vec::with_capacity(slices.len() + 4);
            let mut need_rep = Vec::new();
            for (&block, slice) in slices.iter().zip(decoded_slices) {
                if let Block::Slice(t, _) = block
                    && slice.copies_tile(entry, range)
                {
                    need_rep.push(t);
                }
                blocks.push(block);
                found.push(Some(Decoded::Slice(slice)));
            }
            need_rep.sort_unstable();
            need_rep.dedup();
            for t in need_rep {
                let block = Block::Rep(t);
                blocks.push(block);
                found.push(self.decoded.get_block(self.id, block));
            }
            for t in self.literal_tiles_in(literals, local, range) {
                let block = Block::Literal(t);
                let hit = lits
                    .and_then(|map| map.get(&(self.id, t)).cloned().map(Decoded::Tile))
                    .or_else(|| self.decoded.get_block(self.id, block));
                blocks.push(block);
                found.push(hit);
            }
            let mut order: Vec<usize> = (0..blocks.len()).collect();
            order.sort_unstable_by_key(|&i| blocks[i]);
            let blocks: Vec<Block> = order.iter().map(|&i| blocks[i]).collect();
            let mut found: Vec<Option<Decoded>> = order.iter().map(|&i| found[i].take()).collect();
            if found.iter().any(Option::is_none) {
                self.fill_with(&blocks, &mut found, page, |_| true)?;
            }
            let decoded: Vec<Decoded> = found
                .into_iter()
                .map(|d| d.ok_or_else(layout_wrong))
                .collect::<Result<_, _>>()?;
            return self.copy_parts(literals, local, entry, range, &blocks, &decoded, out);
        }
        let blocks = self.blocks_in(index, literals, local, entry, range);
        let (blocks, decoded) = self.decode_member_lits(entry, page, range, blocks, lits)?;
        self.copy_parts(literals, local, entry, range, &blocks, &decoded, out)
    }

    /// Local rebuild fast path: borrows `BLOCK_RAW` tiles directly from mmap without caching or
    /// allocating, and never inserts one-off `Block::Literal` tiles into `DecodedCache`.
    fn rebuild_local(
        &self,
        entry: usize,
        page: Option<&DirPage>,
        range: &Range<u64>,
        out: &mut Vec<u8>,
    ) -> Result<(), IndexError> {
        if entry == 0 {
            let (first, last) = (
                (range.start / self.tile) as usize,
                ((range.end - 1) / self.tile) as usize,
            );
            for t in first..=last {
                let start = t as u64 * self.tile;
                let from = range.start.max(start) - start;
                let to = range.end.min(start + self.tile_bases(t)) - start;
                if self.with_raw_rep(t, |tile| unpack_2bit_slice(tile, 0, from..to, out))? {
                    continue;
                }
                let tile = self.rep_tile_decoded(t)?;
                unpack_2bit_slice(&tile, 0, from..to, out);
            }
            return Ok(());
        }
        let (index, literals, local) = self.member_tables(entry, page)?;
        let slices = self.slice_blocks_in(index, literals, local, entry, range);
        let decoded = if slices.is_empty() {
            Vec::new()
        } else {
            self.decode_with(&slices, page)?
        };
        let mut parts = Vec::new();
        for (idx, data) in decoded.iter().enumerate() {
            if let Decoded::Slice(slice) = data {
                let pieces = slice.pieces_of(entry, range);
                parts
                    .extend(pieces.map(|(at, p)| (p.start.max(range.start), Part::Piece(idx, at))));
            }
        }
        let spans = literals.spans_of(local);
        let first = spans.first_after(range.start);
        for at in first..spans.len() {
            let (start, _) = spans.at(at);
            if start >= range.end {
                break;
            }
            parts.push((start.max(range.start), Part::Literal(at)));
        }
        parts.sort_unstable_by_key(|(start, _)| *start);
        let mut last_rep: Option<(usize, TileBytes)> = None;
        let mut last_lit: Option<(usize, Vec<u8>)> = None;
        for (start, part) in parts {
            if start != range.start + out.len() as u64 {
                return Err(coverage_wrong());
            }
            match part {
                Part::Piece(idx, at) => {
                    let (Block::Slice(t, _), Decoded::Slice(slice)) = (slices[idx], &decoded[idx])
                    else {
                        return Err(layout_wrong());
                    };
                    let (window, copies) = slice.window_of(at, range);
                    if !copies {
                        slice.append(&[], at, &window, out);
                        continue;
                    }
                    let lent = self.with_raw_rep(t, |tile| slice.append(tile, at, &window, out))?;
                    if !lent {
                        let tile = match &last_rep {
                            Some((cached, packed)) if *cached == t => packed,
                            _ => {
                                let packed = self.rep_tile_decoded(t)?;
                                &last_rep.insert((t, packed)).1
                            }
                        };
                        slice.append(tile, at, &window, out);
                    }
                }
                Part::Literal(at) => {
                    self.append_local_lit(literals, local, at, range, &mut last_lit, out)?;
                }
            }
        }
        Ok(())
    }

    /// Appends literal span `at` on local storage directly from mmap when raw, else via a local
    /// temporary decode buffer so literals never pollute `DecodedCache`.
    fn append_local_lit(
        &self,
        literals: &LiteralTable,
        local: usize,
        at: usize,
        range: &Range<u64>,
        last_lit: &mut Option<(usize, Vec<u8>)>,
        out: &mut Vec<u8>,
    ) -> Result<(), IndexError> {
        let (start, length) = literals.spans_of(local).at(at);
        let (mut base, to) = (range.start.max(start), range.end.min(start + length));
        let mut position = literals.pool_start(local, at) + base - start;
        while base < to {
            let tile = (position / self.tile) as usize;
            let offset = position % self.tile;
            let tile_bases = (self.lit_total - tile as u64 * self.tile).min(self.tile);
            let count = (to - base).min(tile_bases.saturating_sub(offset));
            if count == 0 {
                return Err(layout_wrong());
            }
            let lent = self.with_raw_lit(tile, |packed| {
                unpack_2bit_slice(packed, 0, offset..offset + count, out);
            })?;
            if !lent {
                if let Some((cached, bytes)) = last_lit.as_ref()
                    && *cached == tile
                {
                    unpack_2bit_slice(bytes, 0, offset..offset + count, out);
                } else if let Some(Decoded::Tile(packed)) =
                    self.decoded.get_block(self.id, Block::Literal(tile))
                {
                    unpack_2bit_slice(&packed, 0, offset..offset + count, out);
                } else {
                    let bytes = self.decode_lit_direct(tile, tile_bases)?;
                    if self.decoded.touch_super(self.id, 1, tile) {
                        let cached = TileBytes::from(bytes.as_slice());
                        self.keep(Block::Literal(tile), Decoded::Tile(cached));
                    }
                    let packed = last_lit.insert((tile, bytes)).1.as_slice();
                    unpack_2bit_slice(packed, 0, offset..offset + count, out);
                }
            }
            (base, position) = (base + count, position + count);
        }
        Ok(())
    }

    /// Reads and decodes literal tile `tile` without inserting into `DecodedCache`.
    fn decode_lit_direct(&self, tile: usize, bases: u64) -> Result<Vec<u8>, IndexError> {
        let models = self.models()?;
        with_bytes(
            self.source.as_ref(),
            self.lit_tiles.get(tile),
            &[],
            |stored| {
                let packed = decode_tile_models(stored, bases as usize, models)?;
                match packed.len() as u64 == bases.div_ceil(4) {
                    true => Ok(packed.into_owned()),
                    false => Err(layout_wrong()),
                }
            },
        )
    }

    /// Decodes reference tile `t` through `DecodedCache` (used for compressed or unmapped tiles).
    fn rep_tile_decoded(&self, t: usize) -> Result<TileBytes, IndexError> {
        let block = Block::Rep(t);
        if let Some(Decoded::Tile(packed)) = self.decoded.get_block(self.id, block) {
            return Ok(packed);
        }
        let decoded = self.decode_with(&[block], None)?;
        match decoded.into_iter().next() {
            Some(Decoded::Tile(packed)) => Ok(packed),
            _ => Err(layout_wrong()),
        }
    }

    /// Borrows `BLOCK_RAW` reference tile `t` (mmap or cached `pread`), verifying CRC-32 once.
    fn with_raw_rep(&self, tile: usize, visit: impl FnOnce(&[u8])) -> Result<bool, IndexError> {
        if !self.is_raw_rep(tile) {
            return Ok(false);
        }
        let range = self.rep_at.get(tile);
        let bases = self.tile_bases(tile) as usize;
        let mut visit = Some(visit);
        if let Some(hit) =
            self.with_raw_mapped(range.clone(), bases, &self.verified_rep, tile, &mut visit)?
        {
            return Ok(hit);
        }
        if let Some(Decoded::Tile(packed)) = self.decoded.get_block(self.id, Block::Rep(tile)) {
            if let Some(f) = visit.take() {
                f(&packed);
            }
            return Ok(true);
        }
        let mut cached: Option<TileBytes> = None;
        let ok = self.with_raw_pread(range, bases, &self.verified_rep, tile, |payload| {
            cached = Some(TileBytes::from(payload));
            if let Some(f) = visit.take() {
                f(payload);
            }
        })?;
        if let Some(packed) = cached {
            self.keep(Block::Rep(tile), Decoded::Tile(packed));
        }
        Ok(ok)
    }

    /// Borrows `BLOCK_RAW` literal tile `t` (mmap or `pread` scratch), verifying CRC-32 once.
    fn with_raw_lit(&self, tile: usize, visit: impl FnOnce(&[u8])) -> Result<bool, IndexError> {
        let range = self.lit_tiles.get(tile);
        let bases = (self.lit_total - tile as u64 * self.tile).min(self.tile) as usize;
        if range.end - range.start != bases.div_ceil(4) as u64 + 5 {
            return Ok(false);
        }
        let mut visit = Some(visit);
        if let Some(hit) =
            self.with_raw_mapped(range.clone(), bases, &self.verified_lit, tile, &mut visit)?
        {
            return Ok(hit);
        }
        self.with_raw_pread(range, bases, &self.verified_lit, tile, |payload| {
            if let Some(f) = visit.take() {
                f(payload);
            }
        })
    }

    /// Tries to lend a mapped `BLOCK_RAW` tile; returns `None` when the source does not map.
    fn with_raw_mapped<F: FnOnce(&[u8])>(
        &self,
        range: Range<u64>,
        bases: usize,
        bits: &[AtomicU64],
        idx: usize,
        visit: &mut Option<F>,
    ) -> Result<Option<bool>, IndexError> {
        if !self.local || !use_mmap(self.source.as_ref()) {
            return Ok(None);
        }
        let len = range.end - range.start;
        if len < 5 {
            return Ok(Some(false));
        }
        let verified = is_verified(bits, idx);
        let mut outcome: Option<Result<bool, IndexError>> = None;
        self.source.with_mapped(range.start, len, &mut |bytes| {
            outcome = Some(match raw_tile_payload(bytes, bases, verified) {
                Ok(Some(payload)) => {
                    if !verified {
                        mark_verified(bits, idx);
                    }
                    if let Some(f) = visit.take() {
                        f(payload);
                    }
                    Ok(true)
                }
                Ok(None) => Ok(false),
                Err(err) => Err(err),
            });
        });
        outcome.transpose()
    }

    fn with_raw_pread<F: FnOnce(&[u8])>(
        &self,
        range: Range<u64>,
        bases: usize,
        bits: &[AtomicU64],
        idx: usize,
        visit: F,
    ) -> Result<bool, IndexError> {
        if !self.local {
            return Ok(false);
        }
        let len = range.end - range.start;
        if len < 5 {
            return Ok(false);
        }
        let verified = is_verified(bits, idx);
        let mut visit = Some(visit);
        with_bytes(self.source.as_ref(), range, &[], |bytes| {
            let Some(payload) = raw_tile_payload(bytes, bases, verified)? else {
                return Ok(false);
            };
            if !verified {
                mark_verified(bits, idx);
            }
            if let Some(visit) = visit.take() {
                visit(payload);
            }
            Ok(true)
        })
    }

    /// Whether reference tile `t` is stored raw (`BLOCK_RAW`), from the resident bitset.
    fn is_raw_rep(&self, t: usize) -> bool {
        self.local
            && t < self.rep_at.len()
            && self
                .raw_rep
                .get(t / 64)
                .is_some_and(|&w| (w >> (t & 63)) & 1 != 0)
    }

    /// Whether reference tile `t` can be lent without decompressing: raw in mmap or cached.
    fn tile_lendable(&self, t: usize) -> bool {
        self.is_raw_rep(t) || self.decoded.contains(self.id, Block::Rep(t))
    }

    /// The blocks of a member read with their data, in block order, from one lookup in the
    /// cache. Only when all cluster bytes are local and a candidate tile is not decoded, it reads
    /// the slices first, then the tiles their pieces copy. Other reads stay one round.
    fn decode_member_lits(
        &self,
        entry: usize,
        page: Option<&DirPage>,
        range: &Range<u64>,
        blocks: Vec<Block>,
        lits: Option<&LitTiles>,
    ) -> Result<(Vec<Block>, Vec<Decoded>), IndexError> {
        let mut found: Vec<Option<Decoded>> = (blocks.iter())
            .map(|&block| {
                if let (Block::Literal(t), Some(map)) = (block, lits)
                    && let Some(tile) = map.get(&(self.id, t))
                {
                    return Some(Decoded::Tile(tile.clone()));
                }
                self.decoded.get_block(self.id, block)
            })
            .collect();
        let rep = |block: &Block| matches!(block, Block::Rep(_));
        let missing = (blocks.iter().zip(&found)).any(|(block, data)| rep(block) && data.is_none());
        if !(self.local && missing) {
            self.fill_with(&blocks, &mut found, page, |_| true)?;
        } else {
            self.fill_with(&blocks, &mut found, page, |block| !rep(block))?;
            let mut needed = Vec::new();
            for (block, data) in blocks.iter().zip(&found) {
                if let (Block::Slice(t, _), Some(Decoded::Slice(slice))) = (block, data)
                    && slice.copies_tile(entry, range)
                {
                    needed.push(*t);
                }
            }
            needed.sort_unstable();
            needed.dedup();
            let copied =
                |block: &Block| matches!(block, Block::Rep(t) if needed.binary_search(t).is_ok());
            self.fill_with(&blocks, &mut found, page, copied)?;
        }
        // Tiles that no piece in the range copies stay undecoded and leave the read.
        Ok((blocks.into_iter().zip(found))
            .filter_map(|(block, data)| data.map(|data| (block, data)))
            .unzip())
    }

    /// Where bases `range` of an entry copy the shared reference without a change, if one chain
    /// of exact pieces on one strand covers them and they hold no ambiguity run. Only slices are
    /// read, never bases.
    pub(crate) fn exact_span(
        &self,
        entry: usize,
        range: Range<u64>,
    ) -> Result<Option<ExactSpan>, IndexError> {
        let ambiguous = self.form == Form::Contigs
            && self.table(entry)?.runs_in(range.clone()).next().is_some();
        match ambiguous {
            true => Ok(None),
            false => self.exact_slot_span(entry, range),
        }
    }

    /// Where clean bases `range` of a slot copy the shared reference without a change, if one
    /// chain of exact pieces on one strand covers them. The sample that owns the slot checks its
    /// own ambiguity runs. Only slices are read, never bases.
    pub(crate) fn exact_slot_span(
        &self,
        slot: usize,
        range: Range<u64>,
    ) -> Result<Option<ExactSpan>, IndexError> {
        self.copied_span((slot, None), range, true)
    }

    /// As `exact_slot_span`, from local bytes or decoded slices alone: `None` when a slice it
    /// needs is neither, or on any failure, which a read of the bases then reports.
    pub(crate) fn resident_span(
        &self,
        slot: (usize, Option<&DirPage>),
        range: Range<u64>,
    ) -> Option<ExactSpan> {
        self.copied_span(slot, range, self.local).ok().flatten()
    }

    /// Slice-free certificate for `range` (entry or slot coordinates): `(cluster_id, tiles, count)`
    /// with 1 to 4 consecutive reference tiles, only when no ambiguity run overlaps it, all its
    /// rows have `CERT_EXACT` and all but the first `CERT_CONT`.
    pub(crate) fn certified_tiles(
        &self,
        (entry, held): (usize, Option<&DirPage>),
        range: Range<u64>,
    ) -> Option<(u64, [usize; 4], usize)> {
        if range.is_empty() || entry >= self.entry_count {
            return None;
        }
        // A remote cluster gives no certificate for a page that it would have to read.
        let page = match (held, self.page_of(entry)) {
            (Some(page), _) => Some(NearPage::Held(page)),
            (_, Some(page)) if self.local => Some(NearPage::Kept(self.dir_page(page).ok()?)),
            (_, Some(page)) => Some(NearPage::Kept(self.cached_page(page)?)),
            (_, None) => None,
        };
        let contigs = page.as_ref().and_then(|page| {
            let tables = &page.contigs.as_ref()?.tables;
            tables.get(page.shape_at(entry))
        });
        if contigs.is_some_and(|table| table.runs_in(range.clone()).next().is_some()) {
            return None;
        }
        let bases = self.slot_bases(entry, page.as_deref()).ok()?;
        if range.end > bases {
            return None;
        }
        if entry == 0 {
            let t0 = (range.start / self.tile) as usize;
            let t1 = ((range.end - 1) / self.tile) as usize;
            let count = t1 - t0 + 1;
            if count > LEND_TILES || t1 >= self.rep_at.len() {
                return None;
            }
            let mut tiles = [0usize; 4];
            for (i, slot) in tiles[..count].iter_mut().enumerate() {
                *slot = t0 + i;
            }
            return Some((self.id, tiles, count));
        }
        let (index, _, local) = self.member_tables(entry, page.as_deref()).ok()?;
        let (k0, k1) = (range.start / INDEX_BASES, (range.end - 1) / INDEX_BASES);
        let mut tiles = [0usize; 4];
        let mut count = 0usize;
        for k in k0..=k1 {
            let cert = index.cert(local, k);
            if cert & CERT_EXACT == 0 || (k > k0 && cert & CERT_CONT == 0) {
                return None;
            }
            let mut any = false;
            for t in index.list(local, k).iter() {
                any = true;
                let t = t as usize;
                let mut pos = 0;
                while pos < count && tiles[pos] < t {
                    pos += 1;
                }
                if pos < count && tiles[pos] == t {
                    continue;
                }
                if count == LEND_TILES {
                    return None;
                }
                tiles.copy_within(pos..count, pos + 1);
                tiles[pos] = t;
                count += 1;
            }
            if !any {
                return None;
            }
        }
        if count == 0 || tiles[count - 1] - tiles[0] + 1 != count {
            return None;
        }
        Some((self.id, tiles, count))
    }

    /// As `exact_slot_span`; with `read` unset, slices missing from the decoded cache give `None`.
    fn copied_span(
        &self,
        (slot, held): (usize, Option<&DirPage>),
        range: Range<u64>,
        read: bool,
    ) -> Result<Option<ExactSpan>, IndexError> {
        if slot >= self.entry_count {
            return Err(IndexError::NoEntry(slot as u32));
        }
        let page = self.page_near(slot, read, held)?;
        if slot > 0 && page.is_none() {
            return Ok(None);
        }
        let bases = self.slot_bases(slot, page.as_deref())?;
        if range.is_empty() || range.end > bases {
            return Ok(None);
        }
        if slot == 0 {
            return Ok(Some(ExactSpan {
                reverse: false,
                start: range.start,
                end: range.end,
            }));
        }
        let (index, literals, local) = self.member_tables(slot, page.as_deref())?;
        let lit_spans = literals.spans_of(local);
        let first = lit_spans.first_after(range.start);
        if lit_spans
            .get(first)
            .is_some_and(|(start, _)| start < range.end)
        {
            return Ok(None);
        }
        let mut single: Option<u32> = None;
        let mut multi = false;
        'scan: for k in range.start / INDEX_BASES..=(range.end - 1) / INDEX_BASES {
            for t in index.list(local, k).iter() {
                match single {
                    None => single = Some(t),
                    Some(prev) if prev == t => {}
                    Some(_) => {
                        multi = true;
                        break 'scan;
                    }
                }
            }
        }
        if !multi {
            let Some(tile) = single else {
                return Ok(None);
            };
            let t = tile as usize;
            let block = Block::Slice(t, (slot - 1) / self.group);
            let slice = match self.cached_slice(block) {
                Some(slice) => slice,
                None if !read => return Ok(None),
                None => self.decode_slice(block, page.as_deref())?,
            };
            let mut chain = CopyChain::default();
            let copied = (slice.pieces_of(slot, &range))
                .all(|(at, _)| chain.push(&slice, at, t as u64 * self.tile, &range));
            return Ok(chain.span_of(&range).filter(|_| copied));
        }
        let blocks = self.slice_blocks_in(index, literals, local, slot, &range);
        let decoded = match read {
            true => self.decode_with(&blocks, page.as_deref())?,
            false => match self.cached(&blocks).into_iter().collect() {
                Some(decoded) => decoded,
                None => return Ok(None),
            },
        };
        let mut links = Vec::new();
        for (block, data) in blocks.iter().zip(&decoded) {
            if let (Block::Slice(t, _), Decoded::Slice(slice)) = (block, data) {
                let pieces = slice.pieces_of(slot, &range);
                links.extend(pieces.map(|(at, piece)| (piece.start, slice, at, *t)));
            }
        }
        links.sort_unstable_by_key(|&(start, ..)| start);
        let mut chain = CopyChain::default();
        let copied = (links.into_iter())
            .all(|(_, slice, at, t)| chain.push(slice, at, t as u64 * self.tile, &range));
        Ok(chain.span_of(&range).filter(|_| copied))
    }

    /// Replaces `found` with what bases `range` of member `slot` copy, reading slices and never
    /// bases. `None` for the representative and when the cluster is not local.
    pub(crate) fn copy_runs(
        &self,
        (slot, held): (usize, Option<&DirPage>),
        range: &Range<u64>,
        found: &mut CopyRuns,
    ) -> Option<()> {
        found.runs.clear();
        found.sites.clear();
        found.tiles.clear();
        if !self.local || slot == 0 || slot >= self.entry_count || range.is_empty() {
            return None;
        }
        let page = self.page_near(slot, true, held).ok()??;
        if range.end > page.member_len(slot).ok()? {
            return None;
        }
        let local = page.local(slot).ok()?;
        for k in range.start / INDEX_BASES..=(range.end - 1) / INDEX_BASES {
            let part = range.start.max(k * INDEX_BASES)..range.end.min((k + 1) * INDEX_BASES);
            if literal_holds_in(&page.literals, local, &part) {
                continue;
            }
            for tile in page.index.list(local, k).iter().map(|tile| tile as usize) {
                if !found.tiles.contains(&tile) {
                    found.tiles.push(tile);
                }
            }
        }
        for &tile in &found.tiles {
            let block = Block::Slice(tile, (slot - 1) / self.group);
            let slice = match self.cached_slice(block) {
                Some(slice) => slice,
                None => self.decode_slice(block, Some(&page)).ok()?,
            };
            for (at, _) in slice.pieces_of(slot, range) {
                let reverse = slice.reversed(at);
                slice.copied_runs(at, range, &mut found.sites, |start, bases, sites| {
                    found.runs.push(CopyRun {
                        start: start - range.start,
                        tile,
                        bases,
                        reverse,
                        sites,
                    });
                });
            }
        }
        if found.tiles.len() > 1 {
            found.runs.sort_unstable_by_key(|run| run.start);
        }
        Some(())
    }

    /// Lends the packed bases of reference tile `t`, mapped or decoded.
    pub(crate) fn with_rep<T>(&self, t: usize, visit: impl FnOnce(&[u8]) -> T) -> Option<T> {
        let (mut visit, mut seen) = (Some(visit), None);
        let lent = self.with_raw_rep(t, |tile| seen = visit.take().map(|visit| visit(tile)));
        match lent.ok()? {
            true => seen,
            false => visit
                .take()
                .zip(self.rep_tile_decoded(t).ok())
                .map(|(v, tile)| v(&tile)),
        }
    }

    /// Lends the clean bases `range` of a slot or entry to `visit` as 2-bit codes when they copy
    /// contiguous reference tiles forward without a change, reading no tile and slices only when
    /// local. `None` for reverse, edited, literal, undecoded, or >4-tile spans.
    #[allow(dead_code)]
    pub(crate) fn lend_copy<T>(
        &self,
        slot: usize,
        range: Range<u64>,
        visit: impl FnOnce(CleanPackedView<'_>) -> T,
    ) -> Result<Option<T>, IndexError> {
        let mut visit = Some(visit);
        let out = self.lend_copy_oriented(slot, range, None, |view, reverse| {
            if reverse {
                return None;
            }
            visit.take().map(|f| f(view))
        })?;
        Ok(out.flatten())
    }

    /// Lends the clean bases `range` of a slot or entry to `visit(view, reverse)` when they copy
    /// up to four contiguous reference tiles on either strand without edits. Reuses `known` when
    /// supplied and borrows local `BLOCK_RAW` tiles directly from mmap without caching.
    pub(crate) fn lend_copy_oriented<T>(
        &self,
        slot: usize,
        range: Range<u64>,
        known: Option<ExactSpan>,
        visit: impl FnOnce(CleanPackedView<'_>, bool) -> T,
    ) -> Result<Option<T>, IndexError> {
        if slot >= self.entry_count {
            return Err(IndexError::NoEntry(slot as u32));
        }
        let page = self.page_for(slot, self.local)?;
        if slot > 0 && page.is_none() {
            return Ok(None);
        }
        let bases = self.slot_bases(slot, page.as_deref())?;
        if range.is_empty() || range.end > bases {
            return Ok(None);
        }
        let span = match known {
            Some(span) => {
                if span.end <= span.start
                    || span.end > self.reference
                    || span.end - span.start != range.end - range.start
                {
                    return Ok(None);
                }
                span
            }
            None => {
                let can_lend = match slot {
                    0 => self.tile_lendable((range.start / self.tile) as usize),
                    _ => {
                        let (index, _, local) = self.member_tables(slot, page.as_deref())?;
                        index
                            .list(local, range.start / INDEX_BASES)
                            .iter()
                            .any(|t| self.tile_lendable(t as usize))
                    }
                };
                if !can_lend {
                    return Ok(None);
                }
                let Some(span) = self.copied_span((slot, None), range, self.local)? else {
                    return Ok(None);
                };
                span
            }
        };
        self.lend_span(span, visit)
    }

    /// Lends clean 2-bit bases `range` of `slot` to `visit` directly from mapped raw or cached
    /// literal tiles when one literal span holds all of `range` across at most `LEND_TILES` tiles.
    pub(crate) fn lend_literal<T>(
        &self,
        (slot, held): (usize, Option<&DirPage>),
        range: Range<u64>,
        visit: impl FnOnce(CleanPackedView<'_>) -> T,
    ) -> Result<Option<T>, IndexError> {
        if slot == 0 || slot >= self.entry_count || range.is_empty() {
            return Ok(None);
        }
        let page = self.page_near(slot, self.local, held)?;
        if page.is_none() {
            return Ok(None);
        }
        let bases = self.slot_bases(slot, page.as_deref())?;
        if range.end > bases {
            return Ok(None);
        }
        let (_, literals, local) = self.member_tables(slot, page.as_deref())?;
        let spans = literals.spans_of(local);
        let at = spans.first_after(range.start);
        let Some((start, length)) = spans.get(at) else {
            return Ok(None);
        };
        if start > range.start || range.end > start + length {
            return Ok(None);
        }
        let pool_start = literals.pool_start(local, at) + (range.start - start);
        let pool_end = pool_start + (range.end - range.start);
        if pool_end > self.lit_total {
            return Err(layout_wrong());
        }
        let first_tile = (pool_start / self.tile) as usize;
        let last_tile = ((pool_end - 1) / self.tile) as usize;
        let count = last_tile - first_tile + 1;
        if count > LEND_TILES || last_tile >= self.lit_tiles.len() {
            return Ok(None);
        }
        let first = (pool_start - first_tile as u64 * self.tile) as usize;
        let len = (range.end - range.start) as usize;
        let mut visit = Some(visit);
        if count == 1 {
            let mut out = None;
            let lent = self.with_raw_lit(first_tile, |payload| {
                let view = CleanPackedView {
                    first_base_offset: first,
                    len,
                    chunks: &[payload],
                };
                out = visit.take().map(|f| f(view));
            })?;
            if lent {
                return Ok(out);
            }
            let Some(Decoded::Tile(tile)) =
                self.decoded.get_block(self.id, Block::Literal(first_tile))
            else {
                return Ok(None);
            };
            if (first + len).div_ceil(4) > tile.len() {
                return Err(layout_wrong());
            }
            return Ok(visit.take().map(|f| {
                f(CleanPackedView {
                    first_base_offset: first,
                    len,
                    chunks: &[&tile[..]],
                })
            }));
        }
        let span_start = self.lit_tiles.get(first_tile).start;
        let span_end = self.lit_tiles.get(last_tile).end;
        let mut lend_multi = |mapped: Option<&[u8]>| -> Result<Option<T>, IndexError> {
            let mut raw_spans: [Option<Range<usize>>; LEND_TILES] = Default::default();
            let mut held: [Option<TileBytes>; LEND_TILES] = Default::default();
            for i in 0..count {
                let t = first_tile + i;
                if let Some(buf) = mapped {
                    let r = self.lit_tiles.get(t);
                    let tile_bases =
                        (self.lit_total - t as u64 * self.tile).min(self.tile) as usize;
                    if r.end - r.start == tile_bases.div_ceil(4) as u64 + 5 {
                        let rel_start = (r.start - span_start) as usize;
                        let rel_end = (r.end - span_start) as usize;
                        let verified = is_verified(&self.verified_lit, t);
                        if let Some(payload) =
                            raw_tile_payload(&buf[rel_start..rel_end], tile_bases, verified)?
                        {
                            if !verified {
                                mark_verified(&self.verified_lit, t);
                            }
                            raw_spans[i] = Some(rel_start..rel_start + payload.len());
                            continue;
                        }
                    }
                }
                let Some(Decoded::Tile(tile)) = self.decoded.get_block(self.id, Block::Literal(t))
                else {
                    return Ok(None);
                };
                held[i] = Some(tile);
            }
            let tile_bytes = (self.tile / 4) as usize;
            let mut chunks: [&[u8]; LEND_TILES] = [&[]; LEND_TILES];
            for i in 0..count {
                chunks[i] = match (&raw_spans[i], &held[i]) {
                    (Some(r), _) => &mapped.ok_or_else(layout_wrong)?[r.clone()],
                    (_, Some(tile)) => &tile[..],
                    _ => return Ok(None),
                };
                if i + 1 < count && chunks[i].len() != tile_bytes {
                    return Err(layout_wrong());
                }
            }
            let last_end = (pool_end - last_tile as u64 * self.tile) as usize;
            if last_end.div_ceil(4) > chunks[count - 1].len() {
                return Err(layout_wrong());
            }
            Ok(visit.take().map(|f| {
                f(CleanPackedView {
                    first_base_offset: first,
                    len,
                    chunks: &chunks[..count],
                })
            }))
        };
        if self.local && span_end >= span_start && use_mmap(self.source.as_ref()) {
            let mut mapped_out = None;
            if self
                .source
                .with_mapped(span_start, span_end - span_start, &mut |buf| {
                    mapped_out = Some(lend_multi(Some(buf)));
                })
                && let Some(res) = mapped_out
            {
                return res;
            }
        }
        lend_multi(None)
    }

    /// Lends reference `span` (up to `LEND_TILES` contiguous tiles) from local raw mmap or
    /// already-decoded cache to `visit(view, reverse)` without allocating or caching raw tiles.
    pub(crate) fn lend_span<T>(
        &self,
        span: ExactSpan,
        visit: impl FnOnce(CleanPackedView<'_>, bool) -> T,
    ) -> Result<Option<T>, IndexError> {
        if span.end <= span.start || span.end > self.reference {
            return Ok(None);
        }
        let first_tile = (span.start / self.tile) as usize;
        let last_tile = ((span.end - 1) / self.tile) as usize;
        let count = last_tile - first_tile + 1;
        if count > LEND_TILES || last_tile >= self.rep_at.len() {
            return Ok(None);
        }
        let first = (span.start - first_tile as u64 * self.tile) as usize;
        let len = (span.end - span.start) as usize;
        let mut visit = Some(visit);
        if count == 1 {
            let mut out = None;
            let lent = self.with_raw_rep(first_tile, |payload| {
                let view = CleanPackedView {
                    first_base_offset: first,
                    len,
                    chunks: &[payload],
                };
                out = visit.take().map(|f| f(view, span.reverse));
            })?;
            if lent {
                return Ok(out);
            }
            let Some(Decoded::Tile(tile)) = self.decoded.get_block(self.id, Block::Rep(first_tile))
            else {
                return Ok(None);
            };
            if (first + len).div_ceil(4) > tile.len() {
                return Err(layout_wrong());
            }
            return Ok(visit.take().map(|f| {
                f(
                    CleanPackedView {
                        first_base_offset: first,
                        len,
                        chunks: &[&tile[..]],
                    },
                    span.reverse,
                )
            }));
        }
        let span_start = self.rep_at.get(first_tile).start;
        let span_end = self.rep_at.get(last_tile).end;
        let mut lend_multi = |mapped: Option<&[u8]>| -> Result<Option<T>, IndexError> {
            let mut raw_spans: [Option<Range<usize>>; LEND_TILES] = Default::default();
            let mut held: [Option<TileBytes>; LEND_TILES] = Default::default();
            for i in 0..count {
                let t = first_tile + i;
                if let Some(buf) = mapped {
                    let r = self.rep_at.get(t);
                    let rel_start = (r.start - span_start) as usize;
                    let rel_end = (r.end - span_start) as usize;
                    let verified = is_verified(&self.verified_rep, t);
                    if let Some(payload) = raw_tile_payload(
                        &buf[rel_start..rel_end],
                        self.tile_bases(t) as usize,
                        verified,
                    )? {
                        if !verified {
                            mark_verified(&self.verified_rep, t);
                        }
                        raw_spans[i] = Some(rel_start..rel_start + payload.len());
                        continue;
                    }
                }
                let Some(Decoded::Tile(tile)) = self.decoded.get_block(self.id, Block::Rep(t))
                else {
                    return Ok(None);
                };
                held[i] = Some(tile);
            }
            let tile_bytes = (self.tile / 4) as usize;
            let mut chunks: [&[u8]; LEND_TILES] = [&[]; LEND_TILES];
            for i in 0..count {
                chunks[i] = match (&raw_spans[i], &held[i]) {
                    (Some(r), _) => &mapped.ok_or_else(layout_wrong)?[r.clone()],
                    (_, Some(tile)) => &tile[..],
                    _ => return Ok(None),
                };
                if i + 1 < count && chunks[i].len() != tile_bytes {
                    return Err(layout_wrong());
                }
            }
            let last_end = (span.end - last_tile as u64 * self.tile) as usize;
            if last_end.div_ceil(4) > chunks[count - 1].len() {
                return Err(layout_wrong());
            }
            Ok(visit.take().map(|f| {
                f(
                    CleanPackedView {
                        first_base_offset: first,
                        len,
                        chunks: &chunks[..count],
                    },
                    span.reverse,
                )
            }))
        };
        if self.local && span_end >= span_start {
            if use_mmap(self.source.as_ref()) {
                let mut mapped_out = None;
                if self
                    .source
                    .with_mapped(span_start, span_end - span_start, &mut |buf| {
                        mapped_out = Some(lend_multi(Some(buf)));
                    })
                    && let Some(res) = mapped_out
                {
                    return res;
                }
            }
            return self.lend_multi_pread(span, first_tile, count, first, len, visit);
        }
        lend_multi(None)
    }

    /// Multi-tile `lend_span` fallback when `!use_mmap`: batches only needed raw rep tiles via
    /// `read_ranges_at` without reading intervening slices or inserting raw tiles into cache.
    fn lend_multi_pread<T>(
        &self,
        span: ExactSpan,
        first_tile: usize,
        count: usize,
        first: usize,
        len: usize,
        visit: Option<impl FnOnce(CleanPackedView<'_>, bool) -> T>,
    ) -> Result<Option<T>, IndexError> {
        let mut held: [Option<TileBytes>; LEND_TILES] = Default::default();
        let mut to_read = [(0usize, 0u64, 0usize); LEND_TILES];
        let mut read_n = 0usize;
        let mut total_bytes = 0usize;
        for (i, slot) in held.iter_mut().enumerate().take(count) {
            let t = first_tile + i;
            if let Some(Decoded::Tile(tile)) = self.decoded.get_block(self.id, Block::Rep(t)) {
                *slot = Some(tile);
                continue;
            }
            if !self.is_raw_rep(t) {
                return Ok(None);
            }
            let r = self.rep_at.get(t);
            let rlen = (r.end - r.start) as usize;
            to_read[read_n] = (i, r.start, rlen);
            total_bytes += rlen;
            read_n += 1;
        }
        let mut raw_buf = vec![0u8; total_bytes];
        let mut raw_spans: [Option<Range<usize>>; LEND_TILES] = Default::default();
        if read_n > 0 {
            let mut io: Vec<(u64, &mut [u8])> = Vec::with_capacity(read_n);
            let mut rest = raw_buf.as_mut_slice();
            for &(slot_i, off, rlen) in &to_read[..read_n] {
                let (part, tail) = rest.split_at_mut(rlen);
                rest = tail;
                io.push((off, part));
                let _ = slot_i;
            }
            self.source.read_ranges_at(&mut io)?;
            let mut cursor = 0usize;
            for &(slot_i, _, rlen) in &to_read[..read_n] {
                let t = first_tile + slot_i;
                let verified = is_verified(&self.verified_rep, t);
                let Some(payload) = raw_tile_payload(
                    &raw_buf[cursor..cursor + rlen],
                    self.tile_bases(t) as usize,
                    verified,
                )?
                else {
                    return Ok(None);
                };
                if !verified {
                    mark_verified(&self.verified_rep, t);
                }
                self.keep(Block::Rep(t), Decoded::Tile(TileBytes::from(payload)));
                raw_spans[slot_i] = Some(cursor..cursor + payload.len());
                cursor += rlen;
            }
        }
        let tile_bytes = (self.tile / 4) as usize;
        let mut chunks: [&[u8]; LEND_TILES] = [&[]; LEND_TILES];
        for i in 0..count {
            chunks[i] = match (&raw_spans[i], &held[i]) {
                (Some(r), _) => &raw_buf[r.clone()],
                (_, Some(tile)) => &tile[..],
                _ => return Ok(None),
            };
            if i + 1 < count && chunks[i].len() != tile_bytes {
                return Err(layout_wrong());
            }
        }
        let last_tile = first_tile + count - 1;
        let last_end = (span.end - last_tile as u64 * self.tile) as usize;
        if last_end.div_ceil(4) > chunks[count - 1].len() {
            return Err(layout_wrong());
        }
        Ok(visit.map(|f| {
            f(
                CleanPackedView {
                    first_base_offset: first,
                    len,
                    chunks: &chunks[..count],
                },
                span.reverse,
            )
        }))
    }

    /// The key of this open cluster in the decoded cache, unique within the process.
    pub(crate) fn id(&self) -> u64 {
        self.id
    }

    /// Decoded packed 2-bit bytes of reference tile `t`, from cache or decoded once.
    #[allow(dead_code)]
    pub(crate) fn rep_tile_packed(&self, t: usize) -> Result<TileBytes, IndexError> {
        if t >= self.rep_at.len() {
            return Err(layout_wrong());
        }
        let decoded = self.decode_with(&[Block::Rep(t)], None)?;
        match decoded.into_iter().next() {
            Some(Decoded::Tile(packed)) => Ok(packed),
            _ => Err(layout_wrong()),
        }
    }

    /// Configured bases per reference tile of this cluster.
    #[allow(dead_code)]
    pub(crate) fn tile_bases_const(&self) -> u64 {
        self.tile
    }

    /// Total bases in the shared reference of this cluster.
    #[allow(dead_code)]
    pub(crate) fn reference_bases(&self) -> u64 {
        self.reference
    }

    /// The stored byte ranges that reads of these entry ranges need and the decoded cache lacks,
    /// in file order with adjacent blocks joined: members of one group share slices, and one
    /// tile's slices lie together. A member whose page is not decoded asks for the page alone.
    pub(crate) fn plan_reads(&self, requests: &[(usize, Range<u64>)]) -> Vec<Range<u64>> {
        let mut blocks = Vec::new();
        let mut pages: Vec<Arc<DirPage>> = Vec::new();
        for &(entry, ref range) in requests {
            if entry >= self.entry_count || range.is_empty() {
                continue;
            }
            // A page that came with the header takes a decode and no read.
            let page = match self.page_for(entry, !self.held_pages.is_empty()) {
                Ok(page) if page.is_some() || entry == 0 => page,
                _ => {
                    blocks.extend(self.page_of(entry).map(Block::Page));
                    continue;
                }
            };
            let Ok(bases) = self.slot_bases(entry, page.as_deref()) else {
                continue;
            };
            // Hints pad their windows, so ranges are cut at the entry end.
            let range = range.start..range.end.min(bases);
            let whole = bases <= WHOLE_BASES && self.decoded.contains(self.id, Block::Whole(entry));
            if range.is_empty() || whole {
                continue;
            }
            let Some(page) = page else {
                blocks.extend(self.rep_blocks(&range));
                continue;
            };
            blocks.extend(self.missing_blocks(entry, &page, &range));
            if pages.last().is_none_or(|last| !Arc::ptr_eq(last, &page)) {
                pages.push(page);
            }
        }
        blocks.sort_unstable();
        blocks.dedup();
        let stored = (blocks.into_iter())
            .filter(|&block| !self.decoded.contains(self.id, block))
            .map(|block| match block {
                Block::Slice(t, group) => (pages.iter())
                    .find_map(|page| page.slices.find(t, group))
                    .unwrap_or(0..0),
                block => self.stored_in(block, None),
            });
        join_ranges(stored.collect())
    }

    /// The blocks that a read of bases `range` of member `entry` needs, as far as decoded slices
    /// tell: another slice may copy any tile that its rows list, so that one round asks for all.
    fn missing_blocks(&self, entry: usize, page: &DirPage, range: &Range<u64>) -> Vec<Block> {
        let Ok((index, literals, local)) = self.member_tables(entry, Some(page)) else {
            return Vec::new();
        };
        let mut blocks = self.blocks_in(index, literals, local, entry, range);
        let slices: Vec<(usize, Arc<SliceIndex>)> = (blocks.iter())
            .filter_map(|&block| match block {
                Block::Slice(t, _) => Some((t, self.cached_slice(block)?)),
                _ => None,
            })
            .collect();
        blocks.retain(|block| match block {
            Block::Rep(t) => (slices.iter())
                .find(|(tile, _)| tile == t)
                .is_none_or(|(_, slice)| slice.copies_tile(entry, range)),
            _ => true,
        });
        blocks
    }

    /// The reference tiles that hold bases `range` of the representative.
    fn rep_blocks(&self, range: &Range<u64>) -> impl Iterator<Item = Block> + use<> {
        let tiles = range.start / self.tile..=(range.end - 1) / self.tile;
        tiles.map(|t| Block::Rep(t as usize))
    }

    /// The stored byte ranges that `read_slot` of these slot ranges needs, as for entries.
    pub(crate) fn plan_slot_reads(&self, requests: &[(usize, Range<u64>)]) -> Vec<Range<u64>> {
        self.plan_reads(requests)
    }

    /// The directory pages that `requests` touch and that are not decoded, with their places. Those
    /// that came with the header are decoded at once.
    pub(crate) fn missing_pages(
        &self,
        requests: &[(usize, Range<u64>)],
    ) -> Vec<(usize, Range<u64>)> {
        let mut pages: Vec<usize> = (requests.iter())
            .filter(|(entry, range)| *entry < self.entry_count && !range.is_empty())
            .filter_map(|&(entry, _)| self.page_of(entry))
            .collect();
        pages.sort_unstable();
        pages.dedup();
        pages.retain(|&page| match self.held_pages.is_empty() {
            true => self.cached_page(page).is_none(),
            false => self.dir_page(page).is_err(),
        });
        let place = |page: usize| (page, self.page_at.get(page));
        pages.into_iter().map(place).collect()
    }

    /// Decodes a pre-fetched directory page into the cache; ignores errors for demand reads.
    pub(crate) fn install_page(&self, page: usize, stored: &[u8]) {
        if self.cached_page(page).is_some() {
            return;
        }
        if let Ok(decoded) = self.decode_page(page, stored) {
            self.keep(Block::Page(page), Decoded::Page(decoded));
        }
    }

    /// Uncached slice blocks touched by `requests`: `(tile, group, page_idx, stored_range)`.
    pub(crate) fn missing_slices(
        &self,
        requests: &[(usize, Range<u64>)],
    ) -> Vec<(usize, usize, usize, Range<u64>)> {
        let mut items = Vec::new();
        for &(entry, ref range) in requests {
            if entry == 0 || entry >= self.entry_count || range.is_empty() {
                continue;
            }
            let Some(page_idx) = self.page_of(entry) else {
                continue;
            };
            let Some(page) = self.cached_page(page_idx) else {
                continue;
            };
            let page = Some(page);
            let Ok(bases) = self.slot_bases(entry, page.as_deref()) else {
                continue;
            };
            let range = range.start..range.end.min(bases);
            if range.is_empty() {
                continue;
            }
            let Ok((index, literals, local)) = self.member_tables(entry, page.as_deref()) else {
                continue;
            };
            for block in self.slice_blocks_in(index, literals, local, entry, &range) {
                if let Block::Slice(t, g) = block
                    && self.cached_slice(block).is_none()
                {
                    let stored = self.stored_in(block, page.as_deref());
                    if !stored.is_empty() {
                        items.push((t, g, page_idx, stored));
                    }
                }
            }
        }
        items.sort_unstable_by_key(|&(t, g, _, _)| (t, g));
        items.dedup_by_key(|item| (item.0, item.1));
        items
    }

    /// Decodes a pre-fetched slice, whose members lie on page `page_idx`, into the cache; leaves
    /// errors to demand reads.
    pub(crate) fn install_slice(
        &self,
        (tile, group): (usize, usize),
        page_idx: usize,
        stored: &[u8],
    ) {
        let block = Block::Slice(tile, group);
        if self.cached_slice(block).is_some() {
            return;
        }
        let Some(page) = self.cached_page(page_idx) else {
            return;
        };
        if let Ok(slice) = self.decode_block_with(block, stored, Some(&page)) {
            self.keep(block, slice);
        }
    }

    /// The tiles that `requests` read and that are not decoded, as far as decoded pages and
    /// slices tell, each once with the windows that read it.
    pub(crate) fn needed_tiles(&self, requests: &[(usize, Range<u64>)]) -> Vec<TileRead> {
        let mut blocks = Vec::new();
        for &(entry, ref range) in requests {
            if entry >= self.entry_count || range.is_empty() {
                continue;
            }
            let page = match self.page_for(entry, false) {
                Ok(page) if page.is_some() || entry == 0 => page,
                _ => continue,
            };
            let Ok(bases) = self.slot_bases(entry, page.as_deref()) else {
                continue;
            };
            let range = range.start..range.end.min(bases);
            if range.is_empty() {
                continue;
            }
            let Ok((index, literals, local)) = self.member_tables(entry, page.as_deref()) else {
                blocks.extend(self.rep_blocks(&range));
                continue;
            };
            for block in self.slice_blocks_in(index, literals, local, entry, &range) {
                if let (Block::Slice(t, _), Some(slice)) = (block, self.cached_slice(block))
                    && slice.copies_tile(entry, &range)
                {
                    blocks.push(Block::Rep(t));
                }
            }
            let tiles = self.literal_tiles_in(literals, local, &range);
            blocks.extend(tiles.into_iter().map(Block::Literal));
        }
        blocks.sort_unstable();
        (blocks.chunk_by(|a, b| a == b))
            .filter(|same| !self.decoded.contains(self.id, same[0]))
            .filter_map(|same| self.tile_read(same[0], same.len()))
            .collect()
    }

    /// How a read-ahead reads tile `block`, which `windows` windows need.
    fn tile_read(&self, block: Block, windows: usize) -> Option<TileRead> {
        let range = self.stored_in(block, None);
        let (literal, tile, raw) = match block {
            Block::Rep(tile) => (false, tile, self.is_raw_rep(tile)),
            Block::Literal(tile) => {
                let raw = self.lit_bases(tile).div_ceil(4) + 5;
                (true, tile, range.end - range.start == raw)
            }
            _ => return None,
        };
        Some(TileRead {
            literal,
            tile,
            range,
            lent: raw && self.local && use_mmap(self.source.as_ref()),
            windows,
        })
    }

    /// Bases of pooled literal tile `tile`.
    fn lit_bases(&self, tile: usize) -> u64 {
        (self.lit_total - tile as u64 * self.tile).min(self.tile)
    }

    /// Whether every byte of the cluster is on a local source.
    pub(crate) fn is_local(&self) -> bool {
        self.local
    }

    /// Decodes a pre-fetched tile, literal or of the reference. Reference tiles stay in the
    /// cache, as do literal ones with `keep` or when read again; others are given back.
    pub(crate) fn install_tile(
        &self,
        (literal, tile): (bool, usize),
        stored: &[u8],
        keep: bool,
    ) -> Option<TileBytes> {
        let block = match literal {
            true => Block::Literal(tile),
            false => Block::Rep(tile),
        };
        let codes = match self.decoded.get_block(self.id, block) {
            Some(Decoded::Tile(codes)) => codes,
            _ => {
                let Ok(Decoded::Tile(codes)) = self.decode_block_with(block, stored, None) else {
                    return None;
                };
                if !literal || keep || self.decoded.touch_super(self.id, 1, tile) {
                    self.keep(block, Decoded::Tile(codes.clone()));
                }
                codes
            }
        };
        (literal && !keep).then_some(codes)
    }

    /// Keeps a decoded block of this cluster in the shared cache until the cache drops it or
    /// `release` does.
    fn keep(&self, block: Block, data: Decoded) {
        self.decoded.insert((self.id, block), data);
        let mut kept = lock(&self.kept);
        if kept.len() >= KEPT_BLOCKS && kept.len() == kept.capacity() {
            kept.sort_unstable();
            kept.dedup();
            kept.retain(|&block| self.decoded.contains(self.id, block));
        }
        kept.push(block);
    }

    /// Drops every decoded block of this cluster from the shared cache: a search that is done
    /// with all its windows will not read them again.
    pub(crate) fn release(&self) {
        for block in std::mem::take(&mut *lock(&self.kept)) {
            self.decoded.remove(self.id, block);
        }
    }

    /// The blocks of one entry range, sorted.
    #[cfg(test)]
    fn blocks(&self, entry: usize, range: &Range<u64>) -> Vec<Block> {
        let page = self.page_for(entry, true).unwrap();
        match self.member_tables(entry, page.as_deref()) {
            Ok((index, literals, local)) => self.blocks_in(index, literals, local, entry, range),
            Err(_) => self.rep_blocks(range).collect(),
        }
    }

    /// The blocks of one member range, sorted, found in its tile index and literal table alone.
    fn blocks_in(
        &self,
        index: &TileIndex,
        literals: &LiteralTable,
        local: usize,
        member: usize,
        range: &Range<u64>,
    ) -> Vec<Block> {
        let mut blocks = Vec::new();
        let group = (member - 1) / self.group;
        for k in range.start / INDEX_BASES..=(range.end - 1) / INDEX_BASES {
            let part = range.start.max(k * INDEX_BASES)..range.end.min((k + 1) * INDEX_BASES);
            if literal_holds_in(literals, local, &part) {
                continue;
            }
            for t in index.list(local, k).iter() {
                blocks.push(Block::Rep(t as usize));
                blocks.push(Block::Slice(t as usize, group));
            }
        }
        let lit_tiles = self.literal_tiles_in(literals, local, range);
        blocks.extend(lit_tiles.into_iter().map(Block::Literal));
        blocks.sort_unstable();
        blocks.dedup();
        blocks
    }

    /// The slices of the pieces of a member within `range`, sorted, as `blocks_in` lists them.
    fn slice_blocks_in(
        &self,
        index: &TileIndex,
        literals: &LiteralTable,
        local: usize,
        member: usize,
        range: &Range<u64>,
    ) -> Vec<Block> {
        let group = (member - 1) / self.group;
        let mut blocks = Vec::new();
        for k in range.start / INDEX_BASES..=(range.end - 1) / INDEX_BASES {
            let part = range.start.max(k * INDEX_BASES)..range.end.min((k + 1) * INDEX_BASES);
            if !literal_holds_in(literals, local, &part) {
                let tiles = index.list(local, k).iter();
                blocks.extend(tiles.map(|t| Block::Slice(t as usize, group)));
            }
        }
        blocks.sort_unstable();
        blocks.dedup();
        blocks
    }

    /// Literal tiles of the literal spans of an entry that overlap `range`.
    fn literal_tiles_in(
        &self,
        literals: &LiteralTable,
        local: usize,
        range: &Range<u64>,
    ) -> Vec<usize> {
        let spans = literals.spans_of(local);
        let first = spans.first_after(range.start);
        let mut tiles = Vec::new();
        if first >= spans.len() {
            return tiles;
        }
        let mut pool_pos = literals.pool_start(local, first);
        for at in first..spans.len() {
            let (start, length) = spans.at(at);
            if start >= range.end {
                break;
            }
            let from = pool_pos + range.start.max(start) - start;
            let to = pool_pos + range.end.min(start + length) - start;
            for tile in from / self.tile..=(to - 1) / self.tile {
                if tiles.last() != Some(&(tile as usize)) {
                    tiles.push(tile as usize);
                }
            }
            pool_pos += length;
        }
        tiles
    }

    /// The stored range of a block; slices are found in the page of their group.
    #[cfg(test)]
    fn stored(&self, block: Block) -> Range<u64> {
        let page = match block {
            Block::Slice(_, group) => self.dir_page(group * self.group / self.page_len).ok(),
            _ => None,
        };
        self.stored_in(block, page.as_deref())
    }

    fn stored_in(&self, block: Block, page: Option<&DirPage>) -> Range<u64> {
        match block {
            Block::Page(page) if page < self.page_at.len() => self.page_at.get(page),
            Block::Page(_) => 0..0,
            Block::Rep(t) => self.rep_at.get(t),
            Block::Slice(t, group) => {
                (page.and_then(|page| page.slices.find(t, group))).unwrap_or(0..0)
            }
            Block::Literal(at) => self.lit_tiles.get(at),
            Block::Whole(_) | Block::Super(_, _) => 0..0,
        }
    }

    /// Bases of reference tile `t`.
    fn tile_bases(&self, t: usize) -> u64 {
        (self.reference - t as u64 * self.tile).min(self.tile)
    }

    /// Looks up one decoded slice directly without allocating.
    fn cached_slice(&self, block: Block) -> Option<Arc<SliceIndex>> {
        match self.decoded.get_block(self.id, block)? {
            Decoded::Slice(slice) => Some(slice),
            _ => None,
        }
    }

    /// Decodes one missing slice through `flights` and `DecodedCache`.
    fn decode_slice(
        &self,
        block: Block,
        page: Option<&DirPage>,
    ) -> Result<Arc<SliceIndex>, IndexError> {
        let decoded = self.decode_with(&[block], page)?;
        match decoded.into_iter().next() {
            Some(Decoded::Slice(slice)) => Ok(slice),
            _ => Err(layout_wrong()),
        }
    }

    /// The decoded blocks, from the cache or read in one request of joined ranges and decoded.
    fn decode_with(
        &self,
        blocks: &[Block],
        page: Option<&DirPage>,
    ) -> Result<Vec<Decoded>, IndexError> {
        let mut found = self.cached(blocks);
        self.fill_with(blocks, &mut found, page, |_| true)?;
        found
            .into_iter()
            .map(|d| d.ok_or_else(layout_wrong))
            .collect()
    }

    /// The decoded blocks that the cache holds, `None` for the others.
    fn cached(&self, blocks: &[Block]) -> Vec<Option<Decoded>> {
        (blocks.iter())
            .map(|&block| self.decoded.get_block(self.id, block))
            .collect()
    }

    /// Reads in one request and decodes the blocks that `found` lacks and `wanted` selects. The
    /// entries of a cluster are searched together, so a block that another thread reads now is
    /// waited for instead of read and decoded again.
    fn fill_with(
        &self,
        blocks: &[Block],
        found: &mut [Option<Decoded>],
        page: Option<&DirPage>,
        wanted: impl Fn(&Block) -> bool,
    ) -> Result<(), IndexError> {
        let missing = (found.iter_mut().zip(blocks))
            .filter(|(slot, block)| slot.is_none() && wanted(block))
            .collect::<Vec<_>>();
        if missing.is_empty() {
            return Ok(());
        }
        let mut claim = Claim {
            cluster: self,
            blocks: Vec::new(),
        };
        let (mut own, mut waits) = (Vec::new(), Vec::new());
        let mut flights = lock(&self.flights);
        for (slot, &block) in missing {
            match flights.entry(block) {
                Entry::Occupied(flight) => waits.push((slot, block, flight.get().clone())),
                // A flight ends only once the cache got its block.
                Entry::Vacant(free) => match self.decoded.get_block(self.id, block) {
                    Some(done) => *slot = Some(done),
                    None => {
                        claim.blocks.push(block);
                        own.push((slot, free.insert(Flight::default()).clone()));
                    }
                },
            }
        }
        drop(flights);
        let mut own = own.into_iter();
        self.read_each_with(&claim.blocks, page, |block, data| {
            if let Some((slot, flight)) = own.next() {
                self.keep(block, data.clone());
                let _ = flight.set(Some(data.clone()));
                *slot = Some(data);
            }
        })?;
        // Own flights end before any wait, so no two threads wait for each other.
        drop(claim);
        for (slot, block, flight) in waits {
            *slot = match flight.wait() {
                Some(data) => Some(data.clone()),
                None => {
                    let mut read = None;
                    self.read_each_with(&[block], page, |_, data| read = Some(data))?;
                    read
                }
            };
        }
        Ok(())
    }

    /// Decodes `blocks` in order and gives each to `put`: from the bytes a mapped source lends,
    /// without a read or a copy, else from one request of joined ranges for those left.
    fn read_each_with(
        &self,
        blocks: &[Block],
        page: Option<&DirPage>,
        mut put: impl FnMut(Block, Decoded),
    ) -> Result<(), IndexError> {
        let mut lent = 0;
        // Pages come first in block order, so a held one never waits for a read.
        while let Some(&Block::Page(at)) = blocks.get(lent)
            && !self.held_pages.is_empty()
        {
            let range = self.page_at.get(at);
            let from = (range.start - self.page_at.get(0).start) as usize;
            let held = &self.held_pages[from..from + (range.end - range.start) as usize];
            put(
                blocks[lent],
                self.decode_block_with(blocks[lent], held, None)?,
            );
            lent += 1;
        }
        if use_mmap(self.source.as_ref()) {
            for &block in &blocks[lent..] {
                let range = self.stored_in(block, page);
                let mut data = None;
                let mut decode =
                    |bytes: &[u8]| data = Some(self.decode_block_with(block, bytes, page));
                let length = range.end - range.start;
                if length == 0 || !self.source.with_mapped(range.start, length, &mut decode) {
                    break;
                }
                put(block, data.ok_or_else(layout_wrong)??);
                lent += 1;
            }
        }
        let left = &blocks[lent..];
        if left.is_empty() {
            return Ok(());
        }
        let fetched = self.fetch_with(left, page)?;
        for (at, &block) in left.iter().enumerate() {
            put(
                block,
                self.decode_block_with(block, fetched.bytes(at), page)?,
            );
        }
        Ok(())
    }

    fn decode_block_with(
        &self,
        block: Block,
        stored: &[u8],
        page: Option<&DirPage>,
    ) -> Result<Decoded, IndexError> {
        let bases = match block {
            Block::Page(p) => return self.decode_page(p, stored).map(Decoded::Page),
            Block::Slice(t, group) => {
                return self
                    .decode_slice_block((t, group), stored, page)
                    .map(Decoded::Slice);
            }
            Block::Whole(_) | Block::Super(_, _) => return Err(layout_wrong()),
            Block::Rep(t) => self.tile_bases(t),
            Block::Literal(at) => self.lit_bases(at),
        };
        let models = self.models()?;
        let packed = decode_tile_models(stored, bases as usize, models)?;
        if packed.len() as u64 != bases.div_ceil(4) {
            return Err(layout_wrong());
        }
        Ok(Decoded::Tile(TileBytes::from(packed)))
    }

    /// Decodes the slice of a tile and member group, whose members all lie on `page`.
    fn decode_slice_block(
        &self,
        (t, group): (usize, usize),
        stored: &[u8],
        page: Option<&DirPage>,
    ) -> Result<Arc<SliceIndex>, IndexError> {
        if stored.is_empty() {
            return Err(slices_wrong());
        }
        let page = page.ok_or_else(layout_wrong)?;
        let bases_of = |member: u32| {
            let member = member as usize;
            match member > 0 && (member - 1) / self.group == group {
                true => page.member_len(member),
                false => Err(layout_wrong()),
            }
        };
        let bytes = decode_block(stored, BLOCK_LIMIT)?;
        SliceIndex::decode(&bytes, self.tile_bases(t), bases_of).map(Arc::new)
    }

    /// Reads all blocks in one request of joined ranges, so they arrive in one round trip.
    fn fetch_with(&self, blocks: &[Block], page: Option<&DirPage>) -> Result<Fetched, IndexError> {
        let ranges: Vec<Range<u64>> = blocks
            .iter()
            .map(|&block| self.stored_in(block, page))
            .collect();
        let joined = join_ranges(ranges.clone());
        let mut buffers: Vec<Vec<u8>> = (joined.iter())
            .map(|range| vec![0u8; (range.end - range.start) as usize])
            .collect();
        let mut reads: Vec<(u64, &mut [u8])> = (joined.iter().zip(&mut buffers))
            .map(|(range, buffer)| (range.start, buffer.as_mut_slice()))
            .collect();
        self.source.read_ranges_at(&mut reads)?;
        Ok(Fetched {
            ranges,
            joined,
            buffers,
        })
    }

    /// Appends the pieces and literal spans of `entry` within `range` in entry order; each must
    /// start where the one before ends.
    #[allow(clippy::too_many_arguments)]
    fn copy_parts(
        &self,
        literals: &LiteralTable,
        local: usize,
        entry: usize,
        range: &Range<u64>,
        blocks: &[Block],
        decoded: &[Decoded],
        out: &mut Vec<u8>,
    ) -> Result<(), IndexError> {
        let mut parts = Vec::new();
        for (index, data) in decoded.iter().enumerate() {
            if let Decoded::Slice(slice) = data {
                let pieces = slice.pieces_of(entry, range);
                parts.extend(
                    pieces.map(|(at, p)| (p.start.max(range.start), Part::Piece(index, at))),
                );
            }
        }
        let spans = literals.spans_of(local);
        let first = spans.first_after(range.start);
        for at in first..spans.len() {
            let (start, _) = spans.at(at);
            if start >= range.end {
                break;
            }
            parts.push((start.max(range.start), Part::Literal(at)));
        }
        parts.sort_unstable_by_key(|(start, _)| *start);
        for (start, part) in parts {
            if start != range.start + out.len() as u64 {
                return Err(coverage_wrong());
            }
            match part {
                Part::Piece(index, at) => {
                    let (Block::Slice(t, _), Decoded::Slice(slice)) =
                        (blocks[index], &decoded[index])
                    else {
                        return Err(layout_wrong());
                    };
                    let (window, copies) = slice.window_of(at, range);
                    let found = blocks.binary_search(&Block::Rep(t));
                    let tile = match found.ok().map(|index| &decoded[index]) {
                        Some(Decoded::Tile(tile)) => &tile[..],
                        _ if !copies => &[],
                        _ => return Err(layout_wrong()),
                    };
                    slice.append(tile, at, &window, out);
                }
                Part::Literal(at) => {
                    self.append_literal(literals, local, at, range, blocks, decoded, out)?;
                }
            }
        }
        Ok(())
    }

    /// Appends the bases of literal span `at` of `entry` within `range`.
    #[allow(clippy::too_many_arguments)]
    fn append_literal(
        &self,
        literals: &LiteralTable,
        local: usize,
        at: usize,
        range: &Range<u64>,
        blocks: &[Block],
        decoded: &[Decoded],
        out: &mut Vec<u8>,
    ) -> Result<(), IndexError> {
        let (start, length) = literals.spans_of(local).at(at);
        let (mut base, to) = (range.start.max(start), range.end.min(start + length));
        let mut position = literals.pool_start(local, at) + base - start;
        while base < to {
            let tile = (position / self.tile) as usize;
            let found = blocks.binary_search(&Block::Literal(tile));
            let Some(Decoded::Tile(packed)) = found.ok().map(|index| &decoded[index]) else {
                return Err(layout_wrong());
            };
            let offset = position % self.tile;
            let tile_bases = (self.lit_total - tile as u64 * self.tile).min(self.tile);
            let count = (to - base).min(tile_bases.saturating_sub(offset));
            if count == 0 {
                return Err(layout_wrong());
            }
            unpack_2bit_slice(packed, 0, offset..offset + count, out);
            (base, position) = (base + count, position + count);
        }
        Ok(())
    }
}

/// Whether one literal span of `local` in `literals` holds all of `range`.
fn literal_holds_in(literals: &LiteralTable, local: usize, range: &Range<u64>) -> bool {
    let spans = literals.spans_of(local);
    let at = spans.first_after(range.start);
    spans
        .get(at)
        .is_some_and(|(start, length)| start <= range.start && range.end <= start + length)
}

/// Allocates a zeroed per-tile atomic CRC verification bitset for `tiles` tiles.
fn verified_bits(tiles: usize) -> Box<[AtomicU64]> {
    (0..tiles.div_ceil(64))
        .map(|_| AtomicU64::new(0))
        .collect::<Vec<_>>()
        .into_boxed_slice()
}

/// Decodes a zstd-compressed serialized `ModelBank` into its tile models.
fn parse_model_bytes(bytes: &[u8]) -> Result<Vec<MarkovModel>, IndexError> {
    let raw = zstd_decompress(bytes, 16 << 10).map_err(|_| layout_wrong())?;
    let (bank, used) = ModelBank::from_bytes(&raw).map_err(|_| layout_wrong())?;
    match used == raw.len() {
        true => Ok(bank.into_models()),
        false => Err(layout_wrong()),
    }
}

/// The stored bytes of blocks read together: the range of each block, and the joined reads
/// that hold them, which lend each block its bytes without a copy.
struct Fetched {
    ranges: Vec<Range<u64>>,
    joined: Vec<Range<u64>>,
    buffers: Vec<Vec<u8>>,
}

impl Fetched {
    /// The stored bytes of block `at` of the fetch.
    fn bytes(&self, at: usize) -> &[u8] {
        let range = &self.ranges[at];
        if range.is_empty() {
            return &[];
        }
        let read = self
            .joined
            .partition_point(|joined| joined.end <= range.start);
        let start = (range.start - self.joined[read].start) as usize;
        &self.buffers[read][start..start + (range.end - range.start) as usize]
    }
}

/// One part of a member read: the slice at a block index and its piece, or a literal span.
enum Part {
    Piece(usize, usize),
    Literal(usize),
}

/// Shards of a decoded block cache; inserts past one shard cap are skipped.
const DECODED_SHARDS: usize = 16;
/// 64-bit words in the lazy 2-touch sketch (`65,536` bits = 8 KiB) gating compressed sub-chunk admission.
const TOUCH_WORDS: usize = 1_024;
const L0_SLOTS: usize = 64;

/// Weak reference mirror of `Decoded` for the lock-free thread-local L0 cache. A weak handle keeps
/// the allocation of its `Arc`, so each kind holds its bulk behind a pointer that eviction frees.
enum WeakDecoded {
    Page(Weak<DirPage>),
    Tile(Weak<TileCodes>),
    Slice(Weak<SliceIndex>),
    Whole(Weak<[TileBytes]>),
}

impl WeakDecoded {
    fn from_decoded(data: &Decoded) -> Self {
        match data {
            Decoded::Page(p) => Self::Page(Arc::downgrade(p)),
            Decoded::Tile(t) => Self::Tile(Arc::downgrade(&t.0)),
            Decoded::Slice(s) => Self::Slice(Arc::downgrade(s)),
            Decoded::Whole(w) => Self::Whole(Arc::downgrade(w)),
        }
    }

    fn upgrade(&self) -> Option<Decoded> {
        match self {
            Self::Page(p) => p.upgrade().map(Decoded::Page),
            Self::Tile(t) => t.upgrade().map(|codes| Decoded::Tile(TileBytes(codes))),
            Self::Slice(s) => s.upgrade().map(Decoded::Slice),
            Self::Whole(w) => w.upgrade().map(Decoded::Whole),
        }
    }

    fn alive(&self) -> bool {
        match self {
            Self::Page(p) => p.strong_count() > 0,
            Self::Tile(t) => t.strong_count() > 0,
            Self::Slice(s) => s.strong_count() > 0,
            Self::Whole(w) => w.strong_count() > 0,
        }
    }
}

type L0Entry = Option<(u64, u64, Block, WeakDecoded)>;

thread_local! {
    static L0_CACHE: RefCell<Box<[L0Entry]>> =
        RefCell::new((0..L0_SLOTS).map(|_| None).collect::<Vec<_>>().into_boxed_slice());
}

#[inline]
fn l0_slot(cache_id: u64, id: u64, block: Block) -> usize {
    let tag = match block {
        Block::Page(p) => (p as u64) << 3,
        Block::Rep(t) => ((t as u64) << 3) | 1,
        Block::Slice(t, g) => (((t as u64) ^ ((g as u64).rotate_left(23))) << 3) | 2,
        Block::Literal(t) => ((t as u64) << 3) | 3,
        Block::Whole(e) => ((e as u64) << 3) | 4,
        Block::Super(e, s) => (((u64::from(e) << 24) ^ (s as u64)) << 3) | 5,
    };
    let h = cache_id
        .wrapping_mul(0x9e37_79b9_7f4a_7c15)
        .wrapping_add(id.wrapping_mul(0xbf58_476d_1ce4_e5b9))
        .wrapping_add(tag.wrapping_mul(0x94d0_49bb_1331_11eb));
    ((h ^ (h >> 32)) as usize) & (L0_SLOTS - 1)
}

/// Decoded cluster blocks partitioned between metadata (`Page`/`Slice`) and sequence tiles so
/// hot tile traffic cannot evict `DirPage` or `SliceIndex` tables within one shared budget.
pub(crate) struct DecodedCache {
    cache_id: u64,
    meta: OnceLock<foyer::Cache<(u64, Block), Decoded>>,
    tiles: OnceLock<foyer::Cache<(u64, Block), Decoded>>,
    bytes: Mutex<usize>,
    /// True logical byte cap (may be zero; each pool takes half, at least 1 for foyer).
    limit: AtomicUsize,
    /// Lazy 1-bit-per-bucket sketch marking sub-chunks seen at least once so 1-touch scans skip foyer.
    touched: OnceLock<Box<[AtomicU64]>>,
}

impl DecodedCache {
    pub(crate) fn new(bytes: usize) -> Arc<Self> {
        static NEXT_ID: AtomicU64 = AtomicU64::new(1);
        Arc::new(Self {
            cache_id: NEXT_ID.fetch_add(1, Ordering::Relaxed),
            meta: OnceLock::new(),
            tiles: OnceLock::new(),
            bytes: Mutex::new(bytes),
            limit: AtomicUsize::new(bytes),
            touched: OnceLock::new(),
        })
    }

    pub(crate) fn shared() -> Arc<Self> {
        static SHARED: OnceLock<Arc<DecodedCache>> = OnceLock::new();
        Arc::clone(SHARED.get_or_init(|| Self::new(CACHE_BYTES)))
    }

    /// Sets the byte cap of this cache; a search that reads no cluster builds none.
    pub(crate) fn set_bytes(&self, bytes: usize) {
        self.limit.store(bytes, Ordering::Relaxed);
        let mut held = lock(&self.bytes);
        if *held != bytes {
            *held = bytes;
            let (meta_cap, tile_cap) = Self::pool_caps(bytes);
            if let Some(cache) = self.meta.get() {
                let _ = cache.resize(meta_cap.max(1));
            }
            if let Some(cache) = self.tiles.get() {
                let _ = cache.resize(tile_cap.max(1));
            }
        }
    }

    fn pool_caps(bytes: usize) -> (usize, usize) {
        let meta = bytes / 2;
        (meta, bytes - meta)
    }

    fn is_meta(block: Block) -> bool {
        matches!(block, Block::Page(_) | Block::Slice(_, _))
    }

    fn pool_get(&self, meta: bool) -> Option<&foyer::Cache<(u64, Block), Decoded>> {
        if meta {
            self.meta.get()
        } else {
            self.tiles.get()
        }
    }

    fn pool_init(&self, meta: bool) -> &foyer::Cache<(u64, Block), Decoded> {
        let slot = if meta { &self.meta } else { &self.tiles };
        slot.get_or_init(|| {
            let (meta_cap, tile_cap) = Self::pool_caps(*lock(&self.bytes));
            decoded_with((if meta { meta_cap } else { tile_cap }).max(1))
        })
    }

    fn get_block(&self, id: u64, block: Block) -> Option<Decoded> {
        if self.limit.load(Ordering::Relaxed) == 0 {
            return None;
        }
        let slot = l0_slot(self.cache_id, id, block);
        let hit = L0_CACHE.with(|cell| {
            let mut table = cell.borrow_mut();
            if let Some((cid, bid, blk, weak)) = &table[slot]
                && *cid == self.cache_id
                && *bid == id
                && *blk == block
            {
                if let Some(decoded) = weak.upgrade() {
                    return Some(decoded);
                }
                table[slot] = None;
            }
            None
        });
        if hit.is_some() {
            return hit;
        }
        let found = self.pool_get(Self::is_meta(block))?.get(&(id, block))?;
        let decoded = found.value().clone();
        L0_CACHE.with(|cell| {
            cell.borrow_mut()[slot] = Some((
                self.cache_id,
                id,
                block,
                WeakDecoded::from_decoded(&decoded),
            ));
        });
        Some(decoded)
    }

    fn contains(&self, id: u64, block: Block) -> bool {
        if self.limit.load(Ordering::Relaxed) == 0 {
            return false;
        }
        let slot = l0_slot(self.cache_id, id, block);
        let alive = L0_CACHE.with(|cell| {
            let table = cell.borrow();
            if let Some((cid, bid, blk, weak)) = &table[slot]
                && *cid == self.cache_id
                && *bid == id
                && *blk == block
            {
                return weak.alive();
            }
            false
        });
        if alive {
            return true;
        }
        self.pool_get(Self::is_meta(block))
            .is_some_and(|cache| cache.contains(&(id, block)))
    }

    /// Returns a cached decoded superblock of `entry` on `shard`, if resident.
    pub(super) fn get_super(&self, shard: u64, entry: u32, sb: usize) -> Option<TileBytes> {
        let found = self.tiles.get()?.get(&(shard, Block::Super(entry, sb)))?;
        match found.value() {
            Decoded::Tile(packed) => Some(packed.clone()),
            _ => None,
        }
    }

    /// Records a sub-chunk touch in the lock-free sketch and returns `true` on 2nd+ touch.
    pub(super) fn touch_super(&self, shard: u64, entry: u32, sub: usize) -> bool {
        let bits = self.touched.get_or_init(|| {
            (0..TOUCH_WORDS)
                .map(|_| AtomicU64::new(0))
                .collect::<Vec<_>>()
                .into_boxed_slice()
        });
        let mut h = shard
            .wrapping_mul(0x9e37_79b9_7f4a_7c15)
            .wrapping_add(u64::from(entry).wrapping_mul(0xbf58_476d_1ce4_e5b9))
            .wrapping_add((sub as u64).wrapping_mul(0x94d0_49bb_1331_11eb));
        h ^= h >> 30;
        h = h.wrapping_mul(0xbf58_476d_1ce4_e5b9);
        let idx = ((h >> 32) as usize) & (TOUCH_WORDS * 64 - 1);
        let mask = 1u64 << (idx & 63);
        (bits[idx / 64].fetch_or(mask, Ordering::Relaxed) & mask) != 0
    }

    /// Whether the tile cache has a non-zero budget and holds no entries yet.
    pub(super) fn is_cold_empty(&self) -> bool {
        self.limit.load(Ordering::Relaxed) > 0 && self.tiles.get().is_none_or(|c| c.usage() == 0)
    }

    /// Inserts a decoded superblock of `entry` on `shard` into the cache if it fits.
    pub(super) fn put_super(&self, shard: u64, entry: u32, sb: usize, data: TileBytes) {
        self.insert((shard, Block::Super(entry, sb)), Decoded::Tile(data));
    }

    fn insert(&self, key: (u64, Block), data: Decoded) {
        let limit = self.limit.load(Ordering::Relaxed);
        let meta = Self::is_meta(key.1);
        let (meta_cap, tile_cap) = Self::pool_caps(limit);
        let cap = if meta { meta_cap } else { tile_cap };
        if cap == 0 || decoded_weight(&data) > cap / DECODED_SHARDS {
            return;
        }
        self.pool_init(meta).insert(key, data);
    }

    fn remove(&self, id: u64, block: Block) {
        if let Some(cache) = self.pool_get(Self::is_meta(block)) {
            cache.remove(&(id, block));
        }
    }

    pub(crate) fn limit_bytes(&self) -> usize {
        self.limit.load(Ordering::Relaxed)
    }

    #[cfg(test)]
    pub(crate) fn bytes(&self) -> usize {
        self.limit_bytes()
    }

    #[cfg(test)]
    pub(crate) fn usage(&self) -> usize {
        self.meta.get().map_or(0, foyer::Cache::usage)
            + self.tiles.get().map_or(0, foyer::Cache::usage)
    }
}

fn decoded_weight(data: &Decoded) -> usize {
    match data {
        Decoded::Page(page) => page.bytes,
        Decoded::Tile(packed) => packed.len() + 64,
        Decoded::Slice(slice) => slice.bytes,
        Decoded::Whole(blocks) => 64 + blocks.iter().map(|b| b.len() + 64).sum::<usize>(),
    }
}

/// A cache of decoded blocks of `bytes` bytes, weighed by their decoded size.
fn decoded_with(bytes: usize) -> foyer::Cache<(u64, Block), Decoded> {
    foyer::CacheBuilder::new(bytes)
        .with_shards(DECODED_SHARDS)
        .with_weighter(|_: &(u64, Block), data: &Decoded| decoded_weight(data))
        .build()
}

/// The reference bases that pieces of a member copy without a change, one after the other.
#[derive(Default)]
struct CopyChain {
    span: Option<ExactSpan>,
    /// Member position past the last copied base.
    end: u64,
}

impl CopyChain {
    /// Adds what piece `at` of `slice`, whose tile starts at `tile_start`, has of member bases
    /// `range`. False when it changes any, or copies bases that do not follow those before.
    fn push(&mut self, slice: &SliceIndex, at: usize, tile_start: u64, range: &Range<u64>) -> bool {
        let (window, _) = slice.window_of(at, range);
        let start = self.span.map_or(range.start, |_| self.end);
        let Some(copied) = slice
            .copied(at, window.clone())
            .filter(|_| window.start == start)
        else {
            return false;
        };
        let (from, to) = (
            tile_start + u64::from(copied.start),
            tile_start + u64::from(copied.end),
        );
        let reverse = slice.reversed(at);
        self.end = window.end;
        match &mut self.span {
            None => {
                self.span = Some(ExactSpan {
                    reverse,
                    start: from,
                    end: to,
                });
            }
            Some(span) if span.reverse != reverse => return false,
            Some(span) if reverse && to == span.start => span.start = from,
            Some(span) if !reverse && from == span.end => span.end = to,
            Some(_) => return false,
        }
        true
    }

    /// The copied reference bases, if they make all of `range`.
    fn span_of(&self, range: &Range<u64>) -> Option<ExactSpan> {
        self.span.filter(|_| self.end == range.end)
    }
}

/// Where the bases of one entry are stored while encoding: per-row reference tiles, 2-bit
/// slice-free certificates, and literal spans.
#[derive(Clone, Debug, Default)]
struct Placement {
    /// Reference tile counts per `INDEX_BASES` row of this member.
    row_counts: Vec<u32>,
    /// Ascending reference tile ids concatenated across rows.
    row_tiles: Vec<u32>,
    /// 2-bit certificate flags (`CERT_EXACT`, `CERT_CONT`) per `INDEX_BASES` row.
    row_certs: Vec<u8>,
    /// Literal spans in entry coordinates, ascending and disjoint: start and length.
    literals: Vec<(u64, u64)>,
}

/// The contig table and input contig order (empty in input order) of a whole entry.
#[derive(Clone, Debug, Serialize, Deserialize)]
struct ContigMeta {
    table: Vec<u8>,
    runs_offset: u64,
    input_order: Vec<u32>,
}

/// The shape of one entry while a cluster is encoded.
enum Shape {
    Contigs(ContigMeta, Vec<Vec<u8>>),
    Slot(u64),
}

impl Shape {
    /// Keeps the input contig index of each stored contig of a whole entry, when reordered.
    fn set_order(&mut self, order: &[u32]) {
        if let Self::Contigs(meta, _) = self {
            meta.input_order = order.to_vec();
        }
    }
}

/// How an encode describes its entries: whole entries with contig tables and names, or the clean
/// sequences of a slot pack, whose samples keep names and ambiguity runs.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum Form {
    Contigs,
    Slots,
}

impl Form {
    /// The zstd level of the directory and names.
    fn level(self) -> i32 {
        match self {
            Self::Contigs => ENTRY_LEVEL,
            Self::Slots => SLOT_LEVEL,
        }
    }

    /// The zstd level of slices, whose patterns lie apart so that higher levels gain next to nothing.
    fn slice_level(self) -> i32 {
        self.level().min(SLICE_LEVEL)
    }

    /// The stored description of one entry and its contig table.
    fn describe(self, contigs: EntryContigs<'_>) -> Result<(Shape, ContigTable), IndexError> {
        match self {
            Self::Contigs => pack_meta(contigs)
                .map(|(meta, chunks, table)| (Shape::Contigs(meta, chunks), table)),
            Self::Slots => {
                let bases = contigs.iter().map(|(_, bases)| bases.len() as u64).sum();
                Ok((Shape::Slot(bases), ContigTable::new([bases], Vec::new())))
            }
        }
    }
}

/// The directory block: layout settings and the stored bytes of every shared block and page.
#[derive(Serialize, Deserialize)]
struct PackHeader {
    tile_bases: u32,
    group: u32,
    /// Bases of the shared reference: the representative, then the new bases of members.
    reference: u64,
    rep_bases: u64,
    entry_count: u32,
    lit_total: u64,
    page_sizes: Vec<u32>,
    /// Per reference tile: its stored bytes, those of all its slices, and whether it is raw.
    rep_tiles: Vec<u32>,
    rep_slice_bytes: Vec<u32>,
    raw_rep_bits: Vec<u8>,
    literal_tiles: Vec<u32>,
    /// Bytes of all name chunks, which end the file of whole entries.
    names_bytes: u64,
    model_zstd: Vec<u8>,
}

/// The stored form of a directory page: the members of whole slice groups, and in page 0 of
/// whole entries first the contigs of the representative.
#[derive(Default, Serialize, Deserialize)]
struct StoredPage {
    /// Where the literals and the names of the page start in the pool and the name chunks.
    pool_base: u64,
    name_base: u64,
    /// Whole entries: their contigs, and the stored bytes of their 64-contig name chunks.
    metas: Vec<ContigMeta>,
    name_chunks: Vec<u32>,
    /// Slots: their bases.
    lengths: Vec<u64>,
    /// Per `INDEX_BASES` row of each member: the number of reference tiles.
    row_counts: Vec<u32>,
    /// Flattened reference tile ids: row firsts are zigzag-delta from previous row; rest are steps.
    tile_steps: Vec<u32>,
    /// Packed 2-bit slice-free certificate per `INDEX_BASES` row (`total_rows.div_ceil(4)` bytes).
    row_certs: Vec<u8>,
    lit_counts: Vec<u32>,
    lit_lens: Vec<u64>,
    /// Per literal span: 0 = at 0, 1 = ends at entry length, 2+gap = gap after previous span.
    lit_pos: Vec<u64>,
    /// Per slice: its tile as a step, its group in the page, the bytes between it and the one
    /// before, and its stored bytes.
    slice_tiles: Vec<u32>,
    slice_groups: Vec<u32>,
    slice_offs: Vec<u64>,
    slice_lens: Vec<u32>,
}

/// Compact `u32` sequence stored as `u16` while all values fit, promoting to `u32` on demand.
enum CompactU32 {
    Small(Vec<u16>),
    Large(Vec<u32>),
}

impl CompactU32 {
    fn with_capacity(count: usize) -> Self {
        Self::Small(Vec::with_capacity(count))
    }

    fn with_capacity_for(count: usize, max_val: usize) -> Self {
        if max_val <= usize::from(u16::MAX) {
            Self::Small(Vec::with_capacity(count))
        } else {
            Self::Large(Vec::with_capacity(count))
        }
    }

    #[inline]
    fn push(&mut self, value: u32) {
        match self {
            Self::Small(items) => match u16::try_from(value) {
                Ok(short) => items.push(short),
                Err(_) => {
                    let mut wide = Vec::with_capacity(items.capacity().max(items.len() + 1));
                    wide.extend(items.iter().map(|&n| u32::from(n)));
                    wide.push(value);
                    *self = Self::Large(wide);
                }
            },
            Self::Large(items) => items.push(value),
        }
    }

    #[cfg(test)]
    fn len(&self) -> usize {
        match self {
            Self::Small(items) => items.len(),
            Self::Large(items) => items.len(),
        }
    }

    fn at(&self, at: usize) -> u32 {
        match self {
            Self::Small(items) => u32::from(items[at]),
            Self::Large(items) => items[at],
        }
    }

    fn get(&self, at: usize) -> Option<u32> {
        match self {
            Self::Small(items) => items.get(at).map(|&n| u32::from(n)),
            Self::Large(items) => items.get(at).copied(),
        }
    }

    fn slice(&self, range: Range<usize>) -> TileSlice<'_> {
        match self {
            Self::Small(items) => TileSlice::Small(&items[range]),
            Self::Large(items) => TileSlice::Large(&items[range]),
        }
    }

    fn shrink(&mut self) {
        match self {
            Self::Small(items) => items.shrink_to_fit(),
            Self::Large(items) => items.shrink_to_fit(),
        }
    }

    fn resident_bytes(&self) -> usize {
        match self {
            Self::Small(items) => capacity_bytes(items),
            Self::Large(items) => capacity_bytes(items),
        }
    }
}

/// Borrowed slice of reference tile ids from `TileIndex`.
#[derive(Clone, Copy)]
enum TileSlice<'a> {
    Small(&'a [u16]),
    Large(&'a [u32]),
}

impl<'a> TileSlice<'a> {
    fn iter(self) -> TileIter<'a> {
        match self {
            Self::Small(items) => TileIter::Small(items.iter()),
            Self::Large(items) => TileIter::Large(items.iter()),
        }
    }
}

/// Iterator over a `TileSlice` yielding tile ids as `u32`.
enum TileIter<'a> {
    Small(std::slice::Iter<'a, u16>),
    Large(std::slice::Iter<'a, u32>),
}

impl Iterator for TileIter<'_> {
    type Item = u32;

    fn next(&mut self) -> Option<u32> {
        match self {
            Self::Small(iter) => iter.next().copied().map(u32::from),
            Self::Large(iter) => iter.next().copied(),
        }
    }
}

/// Flat lists of the reference tiles that the pieces of members use: list `firsts[e] + k` holds
/// those of bases `k * INDEX_BASES..` of entry e, as `tiles[bounds[list]..bounds[list + 1]]`.
struct TileIndex {
    firsts: CompactU32,
    bounds: CompactU32,
    tiles: CompactU32,
    /// Packed 2-bit slice-free certificates per row (4 rows per byte, unused trailing bits 0).
    certs: Vec<u8>,
}

impl TileIndex {
    /// Decodes the row tile counts, tile steps, and certificates of the members with `lengths`.
    fn decode(
        values: &mut Values<'_>,
        lengths: &Lengths,
        tiles: usize,
    ) -> Result<Self, IndexError> {
        let wrong = layout_wrong;
        let mut firsts = CompactU32::with_capacity(lengths.len() + 1);
        let mut total_rows = 0u64;
        for entry in 0..lengths.len() {
            firsts.push(u32::try_from(total_rows).map_err(|_| wrong())?);
            total_rows = total_rows
                .checked_add(lengths.at(entry).div_ceil(INDEX_BASES))
                .ok_or_else(wrong)?;
        }
        firsts.push(u32::try_from(total_rows).map_err(|_| wrong())?);
        let rc_len = values.count()?;
        if rc_len as u64 != total_rows {
            return Err(wrong());
        }
        let mut bounds = CompactU32::with_capacity(rc_len + 1);
        bounds.push(0);
        let mut total_tiles = 0u32;
        for _ in 0..rc_len {
            total_tiles = total_tiles.checked_add(values.short()?).ok_or_else(wrong)?;
            bounds.push(total_tiles);
        }
        let ts_len = values.count()?;
        if ts_len != total_tiles as usize {
            return Err(wrong());
        }
        let mut tile_ids = CompactU32::with_capacity_for(ts_len, tiles);
        let mut last_first = 0u32;
        for row in 0..rc_len {
            let count = (bounds.at(row + 1) - bounds.at(row)) as usize;
            if count == 0 {
                continue;
            }
            let first = add_zigzag(u64::from(last_first), u64::from(values.short()?))
                .and_then(|v| u32::try_from(v).ok())
                .filter(|&t| (t as usize) < tiles)
                .ok_or_else(wrong)?;
            tile_ids.push(first);
            last_first = first;
            let mut prev = first;
            for _ in 1..count {
                let next = (prev.checked_add(values.short()?))
                    .filter(|&t| t > prev && (t as usize) < tiles)
                    .ok_or_else(wrong)?;
                tile_ids.push(next);
                prev = next;
            }
        }
        let cert_bytes = values.bytes()?;
        if cert_bytes.len() != rc_len.div_ceil(4) {
            return Err(wrong());
        }
        let rem = rc_len & 3;
        if rem != 0 && (cert_bytes[cert_bytes.len() - 1] >> (2 * rem)) != 0 {
            return Err(wrong());
        }
        Ok(Self {
            firsts,
            bounds,
            tiles: tile_ids,
            certs: cert_bytes.to_vec(),
        })
    }

    /// 2-bit slice-free certificate (`CERT_EXACT`, `CERT_CONT`) of row `k` of `entry`.
    #[inline]
    fn cert(&self, entry: usize, k: u64) -> u8 {
        let (Some(first), Some(next)) = (self.firsts.get(entry), self.firsts.get(entry + 1)) else {
            return 0;
        };
        let row = u64::from(first) + k;
        if row >= u64::from(next) {
            return 0;
        }
        let r = row as usize;
        (self.certs[r / 4] >> (2 * (r & 3))) & 3
    }

    /// The tiles of list `k` of `entry`, none past its lists.
    fn list(&self, entry: usize, k: u64) -> TileSlice<'_> {
        let (Some(first), Some(next)) = (self.firsts.get(entry), self.firsts.get(entry + 1)) else {
            return TileSlice::Small(&[]);
        };
        match u64::from(first) + k < u64::from(next) {
            true => {
                let list = (u64::from(first) + k) as usize;
                self.tiles
                    .slice(self.bounds.at(list) as usize..self.bounds.at(list + 1) as usize)
            }
            false => TileSlice::Small(&[]),
        }
    }

    /// The tiles of all lists of `entry`.
    #[cfg(test)]
    fn all(&self, entry: usize) -> TileSlice<'_> {
        let (first, next) = (
            self.firsts.at(entry) as usize,
            self.firsts.at(entry + 1) as usize,
        );
        self.tiles
            .slice(self.bounds.at(first) as usize..self.bounds.at(next) as usize)
    }

    fn shrink(&mut self) {
        self.firsts.shrink();
        self.bounds.shrink();
        self.tiles.shrink();
        self.certs.shrink_to_fit();
    }

    fn resident_bytes(&self) -> usize {
        self.firsts.resident_bytes()
            + self.bounds.resident_bytes()
            + self.tiles.resident_bytes()
            + capacity_bytes(&self.certs)
    }
}

/// One member stretch within one contig that copies bases of one reference tile, or that holds
/// bases of its own beside a stretch that does, with no reference bases.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
struct Piece {
    member: u32,
    contig: u32,
    /// Contig position of the first member base.
    offset: u64,
    /// Member bases.
    length: u32,
    /// Reference bases `rep_start..rep_start + rep_length` within the tile.
    rep_start: u32,
    rep_length: u32,
    reverse: bool,
}

/// A piece while a cluster is encoded: its record with the reference start in reference
/// coordinates, its script, and whether it moved to literals or originated a novel stretch.
struct Drafted {
    record: Piece,
    script: Script,
    literal: bool,
    novel_owner: bool,
}

impl Drafted {
    fn entry_span(&self, table: &ContigTable) -> Range<u64> {
        let start = table
            .contig_range(self.record.contig as usize)
            .map_or(0, |r| r.start);
        let start = start + self.record.offset;
        start..start + u64::from(self.record.length)
    }

    /// Bytes the script adds to its slice, roughly, to choose which pieces turn literal.
    fn weight(&self) -> usize {
        8 + (self.script.edits())
            .map(|edit| match edit {
                Edit::Snp { skip, xor } => {
                    let one_byte = (xor == 2 && skip < 64) || (xor != 2 && skip < 16);
                    if one_byte { 1 } else { 2 }
                }
                Edit::Del { .. } => 2,
                Edit::Ins { packed, .. } => 2 + packed.len(),
            })
            .sum::<usize>()
    }

    /// Places a piece found at offset `shift` of contig `contig` of member `member`.
    fn place(&mut self, member: u32, contig: usize, shift: u64) {
        let record = &mut self.record;
        (record.member, record.contig) = (member, contig as u32);
        record.offset += shift;
    }
}

/// Compact 12-byte internal seed (half of 24-byte `Kmer`): 64-bit hash split into two `u32`s
/// for 4-byte alignment, plus 31-bit contig-local position and 1-bit strand flag.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct Seed {
    hash_lo: u32,
    hash_hi: u32,
    pos_rev: u32,
}

const _: () = assert!(size_of::<Seed>() == 12);

const SEED_REV_BIT: u32 = 1 << 31;
const SEED_POS_MASK: u32 = !SEED_REV_BIT;

impl Seed {
    #[cfg(test)]
    #[inline]
    fn from_kmer(kmer: Kmer) -> Option<Self> {
        Self::from_parts(kmer.hash, kmer.position as usize, kmer.reverse)
    }

    #[inline]
    fn from_parts(hash: u64, pos: usize, reverse: bool) -> Option<Self> {
        let pos = u32::try_from(pos).ok()?;
        if pos & SEED_REV_BIT != 0 {
            return None;
        }
        Some(Self {
            hash_lo: hash as u32,
            hash_hi: (hash >> 32) as u32,
            pos_rev: pos | if reverse { SEED_REV_BIT } else { 0 },
        })
    }

    #[inline]
    fn hash(self) -> u64 {
        u64::from(self.hash_lo) | (u64::from(self.hash_hi) << 32)
    }

    #[inline]
    fn position(self) -> u64 {
        u64::from(self.pos_rev & SEED_POS_MASK)
    }

    #[inline]
    fn reverse(self) -> bool {
        (self.pos_rev & SEED_REV_BIT) != 0
    }

    #[inline]
    /// The seed `more` bases further on.
    fn moved(self, more: u32) -> Self {
        let pos_rev = self.pos_rev + more;
        Self { pos_rev, ..self }
    }

    #[inline]
    fn shifted(self, delta: u64) -> Self {
        let pos = (self.pos_rev & SEED_POS_MASK) - delta as u32;
        Self {
            hash_lo: self.hash_lo,
            hash_hi: self.hash_hi,
            pos_rev: pos | (self.pos_rev & SEED_REV_BIT),
        }
    }
}

/// One unmapped gap `>= min_novel` retained after trimming full `codes` and `seeds` in Pass A.
struct PendingGap {
    contig: usize,
    gap: Range<u64>,
    codes: Vec<u8>,
    seeds: Vec<Seed>,
}

/// A member while its cluster is encoded: its placement, shape, table, mapped pieces, only the
/// trimmed `pending` gaps awaiting `add_novel`, and already-final `stashed` literal spans.
struct Draft {
    member: u32,
    placement: Placement,
    shape: Shape,
    table: ContigTable,
    pieces: Vec<Drafted>,
    pending: Vec<PendingGap>,
    /// The digest of all base codes of the member as it was mapped.
    digest: u64,
    /// Codes of the unmapped spans kept since Pass A, avoiding a Pass B disk reread.
    stash: Option<Stash>,
}

/// Codes of unmapped spans of one member (entry coordinates), and the bytes that they took from
/// the shared budget, which are the bytes that a release gives back.
#[derive(Default)]
struct Stash {
    spans: Vec<(Range<u64>, Vec<u8>)>,
    charged: usize,
}

impl Stash {
    /// Keeps the codes of `span` while `left` has room. Without room the stash of the member is
    /// dropped and refunded whole, so its literals are read again.
    fn keep(slot: &mut Option<Self>, span: Range<u64>, codes: &[u8], left: &AtomicUsize) {
        let Some(stash) = slot else {
            return;
        };
        if codes.is_empty() {
            return;
        }
        let took = left
            .try_update(Ordering::Relaxed, Ordering::Relaxed, |left| {
                left.checked_sub(codes.len())
            })
            .is_ok();
        if took {
            stash.charged += codes.len();
            stash.spans.push((span, codes.to_vec()));
        } else {
            Self::release(slot, left);
        }
    }

    /// Drops the stash of a member and refunds what it took.
    fn release(slot: &mut Option<Self>, left: &AtomicUsize) {
        if let Some(stash) = slot.take() {
            left.fetch_add(stash.charged, Ordering::Relaxed);
        }
    }

    /// Appends the codes of `range` from the kept spans, sorted by start and without overlaps;
    /// false when they lack any.
    fn copy(&self, range: Range<u64>, out: &mut Vec<u8>) -> bool {
        let mut at = range.start;
        let first = self
            .spans
            .partition_point(|(span, _)| span.end <= range.start);
        for (span, codes) in &self.spans[first..] {
            if at >= range.end || span.start > at {
                break;
            }
            let end = span.end.min(range.end);
            out.extend_from_slice(&codes[(at - span.start) as usize..(end - span.start) as usize]);
            at = end;
        }
        at >= range.end
    }
}

/// A short unmapped stretch of a contig beside a mapped piece, and a place in that piece's tile.
struct Gap {
    contig: u32,
    offset: u64,
    length: u64,
    /// Where the stretch starts in the entry.
    start: u64,
    rep_start: u32,
}

/// What one member adds to the cluster statistics.
#[derive(Default)]
struct MemberStats {
    pieces: u64,
    exact_pieces: u64,
    literal_bases: u64,
    inline_bases: u64,
}

impl Draft {
    /// Maps all trimmed pending gaps of the member against the already-oriented `fresh` batch
    /// reference first, then appends stretches still unmapped (`>= least`) to `fresh` as exact
    /// pieces (leaving `fresh.orient()` deferred until a later draft with pending gaps runs).
    fn add_novel(
        &mut self,
        fresh: &mut Reference,
        tile: u64,
        (least, min_piece): (u64, u64),
        allow_rescue: bool,
        stash_left: &AtomicUsize,
    ) -> Result<bool, IndexError> {
        let pending = std::mem::take(&mut self.pending);
        let mut mapped = Vec::with_capacity(pending.len());
        for mut pg in pending {
            let range = self.table.contig_range(pg.contig)?;
            let mapper = Mapper {
                reference: &*fresh,
                tile,
                min_piece,
            };
            let mut found = Vec::new();
            if fresh.length() > 0 {
                let seeds = std::mem::take(&mut pg.seeds);
                let mut scan = SeedScan::known(&pg.codes, fresh.k as usize, seeds);
                found = mapper.span(&mut scan, allow_rescue);
                pg.seeds = scan.seeds;
            }
            let mut sub_gaps = Vec::new();
            let mut covered = 0u64;
            for mut piece in found.into_iter().filter(|piece| !piece.literal) {
                let rel_start = piece.record.offset;
                let rel_end = rel_start + u64::from(piece.record.length);
                if rel_start > covered {
                    sub_gaps.push(covered..rel_start);
                }
                covered = rel_end;
                piece.place(self.member, pg.contig, pg.gap.start);
                self.pieces.push(piece);
            }
            let gap_len = pg.codes.len() as u64;
            if gap_len > covered {
                sub_gaps.push(covered..gap_len);
            }
            mapped.push((pg, range.start, sub_gaps));
        }
        let mut added = false;
        for (pg, contig_start, sub_gaps) in mapped {
            for sub in sub_gaps {
                let sub_codes = &pg.codes[sub.start as usize..sub.end as usize];
                let stretch = pg.gap.start + sub.start..pg.gap.start + sub.end;
                let entry_span = contig_start + stretch.start..contig_start + stretch.end;
                let seeds = seeds_within(&pg.seeds, &sub, fresh.k);
                // Short stretches, and those past the room of the reference, stay literal.
                let place = match sub.end - sub.start < least {
                    true => None,
                    false => fresh.append(sub_codes, &seeds),
                };
                let Some(at) = place else {
                    Stash::keep(&mut self.stash, entry_span, sub_codes, stash_left);
                    continue;
                };
                added = true;
                for mut piece in exact_pieces(at, stretch, tile, true, min_piece) {
                    piece.place(self.member, pg.contig, 0);
                    if piece.literal {
                        let rel = (piece.record.offset - pg.gap.start) as usize;
                        let len = piece.record.length as usize;
                        let entry_start = contig_start + piece.record.offset;
                        Stash::keep(
                            &mut self.stash,
                            entry_start..entry_start + len as u64,
                            &pg.codes[rel..rel + len],
                            stash_left,
                        );
                    }
                    self.pieces.push(piece);
                }
            }
        }
        Ok(added)
    }

    /// Stores the unmapped stretches of fewer than `most` bases beside a mapped piece with that
    /// piece, so a window over them reads the slice it reads anyway and no literal tile.
    fn inline_gaps<M: Members + ?Sized>(
        &mut self,
        members: &M,
        at: usize,
        most: u32,
    ) -> Result<(), IndexError> {
        let gaps = self.short_gaps(u64::from(most))?;
        let mut script = Script::default();
        if gaps.is_empty() {
            return Ok(());
        }
        let spans = gaps.iter().map(|gap| gap.start..gap.start + gap.length);
        let codes = self.codes_of_spans(members, at, spans)?;
        let mut codes = codes.as_slice();
        for gap in gaps {
            let (own, rest) = codes.split_at(gap.length as usize);
            codes = rest;
            script.insert(0, own);
            self.pieces.push(Drafted {
                record: Piece {
                    member: self.member,
                    contig: gap.contig,
                    offset: gap.offset,
                    length: gap.length as u32,
                    rep_start: gap.rep_start,
                    rep_length: 0,
                    reverse: false,
                },
                script: script.finish(),
                literal: false,
                novel_owner: false,
            });
        }
        Ok(())
    }

    /// The stretches of fewer than `most` bases that no kept piece holds, in contigs that have
    /// one, each with a place in the tile of a piece beside it, best one of the same index row.
    fn short_gaps(&self, most: u64) -> Result<Vec<Gap>, IndexError> {
        let mut kept: Vec<Piece> = (self.pieces.iter())
            .filter(|piece| !piece.literal)
            .map(|piece| piece.record)
            .collect();
        kept.sort_unstable_by_key(|piece| (piece.contig, piece.offset));
        let mut gaps = Vec::new();
        for pieces in kept.chunk_by(|a, b| a.contig == b.contig) {
            let contig = self.table.contig_range(pieces[0].contig as usize)?;
            let mut covered = 0u64;
            let mut before: Option<&Piece> = None;
            for next in pieces.iter().map(Some).chain([None]) {
                let end = next.map_or(contig.end - contig.start, |piece| piece.offset);
                let row = |at: u64| (contig.start + at) / INDEX_BASES;
                let beside = match before {
                    Some(_) if next.is_some() && row(covered.max(1) - 1) < row(covered) => next,
                    Some(before) => Some(before),
                    None => next,
                };
                if let Some(beside) = beside
                    && covered < end
                    && end - covered < most
                {
                    gaps.push(Gap {
                        contig: pieces[0].contig,
                        offset: covered,
                        length: end - covered,
                        start: contig.start + covered,
                        rep_start: beside.rep_start,
                    });
                }
                if let Some(piece) = next {
                    covered = piece.offset + u64::from(piece.length);
                    before = next;
                }
            }
        }
        Ok(gaps)
    }

    /// The codes of `spans` (entry coordinates) one after the other, from the stash or, without
    /// one, from member `at` read again.
    fn codes_of_spans<M: Members + ?Sized>(
        &mut self,
        members: &M,
        at: usize,
        mut spans: impl Iterator<Item = Range<u64>>,
    ) -> Result<Vec<u8>, IndexError> {
        let mut out = Vec::new();
        if let Some(stash) = &mut self.stash {
            stash.spans.sort_unstable_by_key(|(span, _)| span.start);
            return match spans.all(|span| stash.copy(span, &mut out)) {
                true => Ok(out),
                false => Err(IndexError::format(
                    "the stash of a member lacks literal bases",
                )),
            };
        }
        with_member_codes(members, at, |codes| {
            for span in spans {
                let own = codes.get(span.start as usize..span.end as usize);
                out.extend_from_slice(own.ok_or_else(layout_wrong)?);
            }
            Ok(())
        })?;
        Ok(out)
    }

    /// Sets the tiles and literal spans of the member, `at` among `members`, and returns its
    /// literal base codes and stats.
    fn take_literals<M: Members + ?Sized>(
        &mut self,
        members: &M,
        at: usize,
        tile: u64,
    ) -> Result<(Vec<u8>, MemberStats), IndexError> {
        let mut stats = MemberStats::default();
        let mut spans = Vec::new();
        for piece in self.pieces.iter().filter(|piece| !piece.literal) {
            spans.push(piece.entry_span(&self.table));
            if piece.record.rep_length == 0 {
                stats.inline_bases += u64::from(piece.record.length);
            } else {
                stats.pieces += 1;
                stats.exact_pieces += u64::from(piece.script.is_empty());
            }
        }
        (
            self.placement.row_counts,
            self.placement.row_tiles,
            self.placement.row_certs,
        ) = member_tiles(&self.pieces, &self.table, tile);
        self.placement.literals = literal_spans(spans, self.table.bases());
        let literals = self.placement.literals.clone();
        if literals.is_empty() {
            return Ok((Vec::new(), stats));
        }
        let spans = (literals.iter()).map(|&(start, length)| start..start + length);
        let codes = self.codes_of_spans(members, at, spans)?;
        stats.literal_bases = codes.len() as u64;
        Ok((codes, stats))
    }
}

/// The seeds of a contig (by position) whose k-mers lie in `range`, by position from its start.
fn seeds_within(seeds: &[Seed], range: &Range<u64>, k: u64) -> Vec<Seed> {
    let first = seeds.partition_point(|seed| seed.position() < range.start);
    (seeds[first..].iter())
        .take_while(|seed| seed.position() + k <= range.end)
        .map(|seed| seed.shifted(range.start))
        .collect()
}

/// Exact pieces of member stretch `stretch` (contig coordinates) that was added to the reference
/// at `at`, cut at reference tile boundaries.
fn exact_pieces(
    at: u64,
    stretch: Range<u64>,
    tile: u64,
    novel_owner: bool,
    min_piece: u64,
) -> Vec<Drafted> {
    let mut pieces = Vec::new();
    let (mut member, mut rep) = (stretch.start, at);
    while member < stretch.end {
        let length = (stretch.end - member).min((rep / tile + 1) * tile - rep);
        let record = Piece {
            member: 0,
            contig: 0,
            offset: member,
            length: length as u32,
            rep_start: rep as u32,
            rep_length: length as u32,
            reverse: false,
        };
        let literal = length < min_piece;
        let script = Script::default();
        pieces.push(Drafted {
            record,
            script,
            literal,
            novel_owner,
        });
        (member, rep) = (member + length, rep + length);
    }
    pieces
}

/// Drops novel reference stretches that no later member ever copied, demoting their owner pieces
/// to pooled literals and compacting `reference.forward` while keeping every piece within one tile.
fn prune_lone(
    drafts: &mut [Draft],
    reference: &mut Reference,
    rep_bases: u64,
    (tile, min_piece): (u64, u64),
    stash_left: &AtomicUsize,
) {
    let mut kept = Vec::new();
    if rep_bases > 0 {
        kept.push(0..rep_bases);
    }
    for draft in drafts.iter() {
        for piece in &draft.pieces {
            if !piece.literal && !piece.novel_owner {
                let start = u64::from(piece.record.rep_start);
                let end = start + u64::from(piece.record.rep_length);
                if end > rep_bases {
                    kept.push(start.max(rep_bases)..end);
                }
            }
        }
    }
    let kept = join_ranges(kept);
    let new_len: u64 = kept.iter().map(|r| r.end - r.start).sum();
    if new_len == reference.length() {
        return;
    }
    let mut new_forward = Vec::with_capacity(new_len as usize);
    let mut runs: Vec<(u64, u64, u64)> = Vec::with_capacity(kept.len());
    for range in kept {
        let new_start = new_forward.len() as u64;
        new_forward.extend_from_slice(&reference.forward[range.start as usize..range.end as usize]);
        runs.push((range.start, range.end, new_start));
    }
    let old_forward = std::mem::replace(&mut reference.forward, new_forward);
    let new_forward = &reference.forward;
    drafts.par_iter_mut().for_each(|draft| {
        let old_pieces = std::mem::take(&mut draft.pieces);
        let mut rebuilt = Vec::with_capacity(old_pieces.len());
        for mut piece in old_pieces {
            if piece.literal {
                continue;
            }
            let old_start = u64::from(piece.record.rep_start);
            let rep_len = u64::from(piece.record.rep_length);
            let old_end = old_start + rep_len;
            if piece.novel_owner {
                let contig = piece.record.contig as usize;
                let contig_start = draft.table.contig_range(contig).map_or(0, |r| r.start);
                let mut keep_codes = |a: u64, b: u64| {
                    let off = contig_start + piece.record.offset + (a - old_start);
                    let codes = &old_forward[a as usize..b.max(a) as usize];
                    let span = off..off + codes.len() as u64;
                    Stash::keep(&mut draft.stash, span, codes, stash_left);
                };
                let mut at = runs.partition_point(|r| r.1 <= old_start);
                let mut cursor = old_start;
                while let Some(&(r_start, r_end, new_base)) = runs.get(at) {
                    if r_start >= old_end {
                        break;
                    }
                    let ov_start = old_start.max(r_start);
                    let ov_end = old_end.min(r_end);
                    keep_codes(cursor, ov_start);
                    if ov_end - ov_start < min_piece {
                        keep_codes(ov_start, ov_end);
                    } else {
                        let new_rep = new_base + (ov_start - r_start);
                        let sub_off = piece.record.offset + (ov_start - old_start);
                        for mut sub in exact_pieces(
                            new_rep,
                            sub_off..sub_off + (ov_end - ov_start),
                            tile,
                            false,
                            0,
                        ) {
                            sub.place(draft.member, contig, 0);
                            rebuilt.push(sub);
                        }
                    }
                    cursor = ov_end;
                    at += 1;
                }
                keep_codes(cursor, old_end);
                continue;
            }
            let idx = runs.partition_point(|r| r.1 <= old_start);
            let (r_start, r_end, new_base) = runs[idx];
            debug_assert!(old_start >= r_start && old_end <= r_end);
            let new_start = new_base + (old_start - r_start);
            if new_start / tile == (new_start + rep_len - 1) / tile {
                piece.record.rep_start = new_start as u32;
                rebuilt.push(piece);
            } else {
                let span = piece.entry_span(&draft.table);
                match split_piece(&piece, new_start, tile, (&old_forward, new_forward)) {
                    Ok(parts) => rebuilt.extend(parts),
                    // Its bases turn literal: the check of the finished file finds none missing.
                    Err(codes) => Stash::keep(&mut draft.stash, span, &codes, stash_left),
                }
            }
        }
        draft.pieces = rebuilt;
    });
}

/// Splits a non-owner piece whose compacted reference span crosses one tile boundary into one or
/// two tile-aligned pieces, without a half whose reference bases are all deleted. Gives the
/// member codes instead when the parts would not rebuild them.
fn split_piece(
    piece: &Drafted,
    new_start: u64,
    tile: u64,
    (old_forward, new_forward): (&[u8], &[u8]),
) -> Result<Vec<Drafted>, Vec<u8>> {
    let expected = rebuild_from(old_forward, piece).unwrap_or_default();
    let parts = split_parts(piece, new_start, tile);
    let mut rebuilt = Vec::with_capacity(expected.len());
    for part in &parts {
        match rebuild_from(new_forward, part) {
            Ok(codes) => rebuilt.extend_from_slice(&codes),
            Err(_) => return Err(expected),
        }
    }
    match rebuilt == expected {
        true => Ok(parts),
        false => Err(expected),
    }
}

/// The parts of `piece`, moved to reference place `new_start`, before and after the tile boundary.
fn split_parts(piece: &Drafted, new_start: u64, tile: u64) -> Vec<Drafted> {
    let rep_len = u64::from(piece.record.rep_length);
    let reverse = piece.record.reverse;
    let cut = (new_start / tile + 1) * tile;
    let left_rep = cut - new_start;
    let right_rep = new_start + rep_len - cut;
    let split_at = if reverse { right_rep } else { left_rep };
    let (mut ori, mut mem1, mut last2) = (0u64, 0u64, split_at);
    let (mut script1, mut script2) = (Script::default(), Script::default());
    for edit in piece.script.edits() {
        let (Edit::Snp { skip, .. } | Edit::Del { skip, .. } | Edit::Ins { skip, .. }) = edit;
        let skip = u64::from(skip);
        if ori + skip < split_at {
            mem1 += skip;
            ori += skip;
            match edit {
                Edit::Snp { skip, xor } => {
                    script1.push(Edit::Snp { skip, xor });
                    ori += 1;
                    mem1 += 1;
                }
                Edit::Ins {
                    skip,
                    length,
                    packed,
                } => {
                    script1.push(Edit::Ins {
                        skip,
                        length,
                        packed,
                    });
                    mem1 += u64::from(length);
                }
                Edit::Del { skip, length } => {
                    if ori + u64::from(length) <= split_at {
                        script1.push(Edit::Del { skip, length });
                        ori += u64::from(length);
                    } else {
                        let here = (split_at - ori) as u32;
                        let rest = length - here;
                        script1.push(Edit::Del { skip, length: here });
                        script2.push(Edit::Del {
                            skip: 0,
                            length: rest,
                        });
                        ori += u64::from(length);
                        last2 = ori;
                    }
                }
            }
        } else {
            if ori < split_at {
                mem1 += split_at - ori;
            }
            let new_skip = (ori + skip - last2) as u32;
            ori += skip;
            match edit {
                Edit::Snp { xor, .. } => {
                    script2.push(Edit::Snp {
                        skip: new_skip,
                        xor,
                    });
                    ori += 1;
                }
                Edit::Del { length, .. } => {
                    script2.push(Edit::Del {
                        skip: new_skip,
                        length,
                    });
                    ori += u64::from(length);
                }
                Edit::Ins { length, packed, .. } => {
                    script2.push(Edit::Ins {
                        skip: new_skip,
                        length,
                        packed,
                    });
                }
            }
            last2 = ori;
        }
    }
    if ori < split_at {
        mem1 += split_at - ori;
    }
    let mem2 = u64::from(piece.record.length) - mem1;
    let (rep1, len1, rep2, len2) = if reverse {
        (cut, right_rep, new_start, left_rep)
    } else {
        (new_start, left_rep, cut, right_rep)
    };
    let part = |offset: u64, length: u64, rep_start: u64, rep_length: u64, script| Drafted {
        record: Piece {
            offset: piece.record.offset + offset,
            length: length as u32,
            rep_start: rep_start as u32,
            rep_length: rep_length as u32,
            ..piece.record
        },
        script,
        literal: false,
        novel_owner: false,
    };
    let mut parts = Vec::with_capacity(2);
    if mem1 > 0 {
        parts.push(part(0, mem1, rep1, len1, script1));
    }
    if mem2 > 0 {
        parts.push(part(mem1, mem2, rep2, len2, script2));
    }
    parts
}

/// A stretch of the shared reference prepared for mapping: its codes on both strands from
/// reference position `offset` on, and the position (from `offset`) and strand of each unique
/// seed, or `REPEATED` when a seed appears more than once.
struct Reference {
    forward: Vec<u8>,
    /// The reverse strand ends this buffer from `reverse_at` on: added bases prepend their
    /// reverse complement into the room before it, so a member adds only its own bases.
    reverse: Vec<u8>,
    reverse_at: usize,
    seeds: FastMap<u64, (u32, bool)>,
    /// With repeat rescue, the first `MAX_COPIES` positions and strands of each repeated seed.
    copies: Option<FastMap<u64, Vec<(u32, bool)>>>,
    k: u64,
    cut: u64,
    offset: u64,
    /// Bases that the whole reference may reach.
    most: u64,
}

/// Bases from which a scan runs in four stripes; a shorter contig takes twice the seeds.
const STRIPED_BASES: usize = 256;
/// Steps of a striped scan whose hits are taken together, a bit for each of four lanes and step.
const SCAN_BATCH: usize = 16;
/// K-mers that a lazy scan of a contig hashes at first and after each stretch that it skips.
const SCAN_BLOCK: usize = 512;
/// Bases of a contig from which its scan is lazy: a shorter one is hashed at once for less.
const LAZY_BASES: usize = 16 << 10;

/// Sentinel position for seeds that appear more than once in the shared reference; below it
/// reference positions fit 32 bits.
const REPEATED: u32 = u32::MAX;

/// FracMinHash threshold for internal delta anchors, scaled solely from the seeder window so
/// toggling `repeat_rescue` keeps identical anchors when no repeats are rescued.
fn delta_cut(seeder: &Seeder, form: Form) -> u64 {
    let w = u64::from(seeder.scheme().w);
    let div = if form == Form::Slots || w <= 16 {
        w.saturating_mul(2).clamp(2, 16)
    } else {
        (w / 2).clamp(8, 32)
    };
    u64::MAX / div
}

#[inline(always)]
fn mix_delta(v: u64) -> u64 {
    let x = v ^ (v >> 23);
    let lo = (x & 0xffff_ffff).wrapping_mul(0x9e37_79b1);
    let hi = (x >> 32).wrapping_mul(0x85eb_ca77);
    let h = lo ^ hi.rotate_left(32);
    h ^ (h >> 31)
}

#[inline(always)]
fn delta_low_complexity(canon: u64, hom_mask: u64, di_mask: u64) -> bool {
    ((canon ^ (canon >> 2)) & hom_mask) == 0 || ((canon ^ (canon >> 4)) & di_mask) == 0
}

/// Adds the k-mer of `codes` with the least hash from `least` on.
fn scan_delta_min(codes: &[u8], k: usize, least: u64, out: &mut Vec<Seed>) {
    let mask = (1u64 << (2 * k)) - 1;
    let shift = 2 * (k - 1);
    let mut fwd = 0u64;
    let mut rev = 0u64;
    for &c in &codes[..k - 1] {
        let code = u64::from(c);
        fwd = (fwd << 2) | code;
        rev = (rev >> 2) | ((3 ^ code) << shift);
    }
    let (mut best_h, mut best_pos, mut best_rev) = (u64::MAX, 0usize, false);
    for (pos, &c) in codes[k - 1..].iter().enumerate() {
        let code = u64::from(c);
        fwd = ((fwd << 2) | code) & mask;
        rev = (rev >> 2) | ((3 ^ code) << shift);
        let canon = fwd.min(rev);
        let h = mix_delta(canon);
        if h >= least && h < best_h {
            (best_h, best_pos, best_rev) = (h, pos, rev < fwd);
        }
    }
    if best_h != u64::MAX
        && let Some(seed) = Seed::from_parts(best_h, best_pos, best_rev)
    {
        out.push(seed);
    }
}

#[inline(always)]
fn seed_prefix(codes: &[u8], shift: usize) -> (u64, u64) {
    let (mut fwd, mut rev) = (0u64, 0u64);
    for &c in codes {
        let code = u64::from(c);
        fwd = (fwd << 2) | code;
        rev = (rev >> 2) | ((3 ^ code) << shift);
    }
    (fwd, rev)
}

#[inline(always)]
fn push_delta_seed(
    h: u64,
    canon: u64,
    pos: usize,
    rev_lt: bool,
    hom_mask: u64,
    di_mask: u64,
    out: &mut Vec<Seed>,
) {
    if hom_mask != 0 && delta_low_complexity(canon, hom_mask, di_mask) {
        return;
    }
    if let Some(seed) = Seed::from_parts(h, pos, rev_lt) {
        out.push(seed);
    }
}

thread_local! {
    static STRIPE_SEEDS: RefCell<[Vec<Seed>; 4]> = const { RefCell::new([const { Vec::new() }; 4]) };
}

/// 4-stripe AVX2 FracMinHash scanner matching `mix_delta` bit for bit across all 4 `u64` lanes.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[allow(clippy::too_many_arguments)]
unsafe fn scan_delta_avx2(
    codes: &[u8],
    k: usize,
    cut: u64,
    mask: u64,
    shift: usize,
    hom_mask: u64,
    di_mask: u64,
    out: &mut Vec<Seed>,
) {
    use std::arch::x86_64::*;

    let total = codes.len() + 1 - k;
    let step = total / 4;
    let (f0, r0) = seed_prefix(&codes[..k - 1], shift);
    let (f1, r1) = seed_prefix(&codes[step..step + k - 1], shift);
    let (f2, r2) = seed_prefix(&codes[2 * step..2 * step + k - 1], shift);
    let (f3, r3) = seed_prefix(&codes[3 * step..3 * step + k - 1], shift);
    let c0 = &codes[k - 1..k - 1 + step];
    let c1 = &codes[step + k - 1..step + k - 1 + step];
    let c2 = &codes[2 * step + k - 1..2 * step + k - 1 + step];
    let c3 = &codes[3 * step + k - 1..3 * step + k - 1 + step];
    let mut fwd = _mm256_setr_epi64x(f0 as i64, f1 as i64, f2 as i64, f3 as i64);
    let mut rev = _mm256_setr_epi64x(r0 as i64, r1 as i64, r2 as i64, r3 as i64);
    let vmask = _mm256_set1_epi64x(mask as i64);
    let vthree = _mm256_set1_epi64x(3);
    let vshift = _mm_cvtsi64_si128(shift as i64);
    let vc1 = _mm256_set1_epi64x(0x9e37_79b1u64 as i64);
    let vc2 = _mm256_set1_epi64x(0x85eb_ca77u64 as i64);
    let vsign = _mm256_set1_epi64x(i64::MIN);
    let vcut = _mm256_set1_epi64x((cut ^ (1u64 << 63)) as i64);
    // The next four bases of a stripe, fewer at its end.
    let load = |stripe: &[u8], j: usize| -> i64 {
        let mut bytes = [0u8; 4];
        match stripe.get(j..j + 4) {
            Some(next) => bytes.copy_from_slice(next),
            None => bytes[..step - j].copy_from_slice(&stripe[j..]),
        }
        i64::from(u32::from_le_bytes(bytes))
    };
    // Taken out of the thread rather than borrowed in a closure, which would keep the state of
    // every step in memory instead of in registers.
    let mut stripes = STRIPE_SEEDS.take();
    stripes.iter_mut().for_each(Vec::clear);
    // Hits are rare and come at random, so the steps of a batch only mark them: a branch at each
    // step would cost more than its hash.
    let mut kept = [[_mm256_setzero_si256(); 2]; SCAN_BATCH];
    for from in (0..step).step_by(SCAN_BATCH) {
        let count = (step - from).min(SCAN_BATCH);
        let (mut w, mut hits) = (_mm256_setzero_si256(), 0u64);
        for (at, kept) in kept[..count].iter_mut().enumerate() {
            let j = from + at;
            w = match at % 4 {
                0 => _mm256_setr_epi64x(load(c0, j), load(c1, j), load(c2, j), load(c3, j)),
                _ => _mm256_srli_epi64::<8>(w),
            };
            let b = _mm256_and_si256(w, vthree);
            fwd = _mm256_and_si256(_mm256_or_si256(_mm256_slli_epi64::<2>(fwd), b), vmask);
            let comp = _mm256_sll_epi64(_mm256_xor_si256(vthree, b), vshift);
            rev = _mm256_or_si256(_mm256_srli_epi64::<2>(rev), comp);
            // `k <= 31` keeps bit 63 clear, so signed comparison equals unsigned.
            let rev_lt = _mm256_cmpgt_epi64(fwd, rev);
            let canon = _mm256_blendv_epi8(fwd, rev, rev_lt);
            let x = _mm256_xor_si256(canon, _mm256_srli_epi64::<23>(canon));
            let lo = _mm256_mul_epu32(x, vc1);
            let hi = _mm256_mul_epu32(_mm256_srli_epi64::<32>(x), vc2);
            let h = _mm256_xor_si256(lo, _mm256_shuffle_epi32::<0xB1>(hi));
            let h = _mm256_xor_si256(h, _mm256_srli_epi64::<31>(h));
            let gt = _mm256_cmpgt_epi64(_mm256_xor_si256(h, vsign), vcut);
            let over = _mm256_movemask_pd(_mm256_castsi256_pd(gt)) as u32;
            hits |= u64::from(!over & 0xf) << (4 * at);
            // The strand goes with the k-mer in its free bit 63.
            *kept = [h, _mm256_or_si256(canon, _mm256_and_si256(rev_lt, vsign))];
        }
        while hits != 0 {
            let (at, lane) = (
                hits.trailing_zeros() as usize / 4,
                hits.trailing_zeros() % 4,
            );
            hits &= hits - 1;
            let [h, canon] = kept[at].map(|vector| {
                let mut lanes = [0u64; 4];
                // SAFETY: the array is 32 bytes writable.
                unsafe { _mm256_storeu_si256(lanes.as_mut_ptr().cast(), vector) };
                lanes[lane as usize]
            });
            let (pos, reverse) = (lane as usize * step + from + at, canon >> 63 != 0);
            let (canon, stripe) = (canon & !(1 << 63), &mut stripes[lane as usize]);
            push_delta_seed(h, canon, pos, reverse, hom_mask, di_mask, stripe);
        }
    }
    out.reserve(stripes.iter().map(Vec::len).sum::<usize>() + total % 4);
    stripes.iter_mut().for_each(|stripe| out.append(stripe));
    STRIPE_SEEDS.set(stripes);
    let mut f_arr = [0u64; 4];
    let mut r_arr = [0u64; 4];
    // SAFETY: each array is 32 bytes writable.
    unsafe {
        _mm256_storeu_si256(f_arr.as_mut_ptr().cast(), fwd);
        _mm256_storeu_si256(r_arr.as_mut_ptr().cast(), rev);
    }
    let (mut fwd3, mut rev3) = (f_arr[3], r_arr[3]);
    let tail_start = 4 * step;
    for (off, &c) in codes[tail_start + k - 1..].iter().enumerate() {
        let b = u64::from(c);
        fwd3 = ((fwd3 << 2) | b) & mask;
        rev3 = (rev3 >> 2) | ((3 ^ b) << shift);
        let canon = fwd3.min(rev3);
        let h = mix_delta(canon);
        if h <= cut {
            push_delta_seed(
                h,
                canon,
                tail_start + off,
                rev3 < fwd3,
                hom_mask,
                di_mask,
                out,
            );
        }
    }
}

/// Rolling canonical 2-bit FracMinHash scanner on 1-byte codes; emits anchors in ascending order.
fn scan_delta_seeds(codes: &[u8], k: usize, cut: u64, out: &mut Vec<Seed>) {
    // A short contig takes twice the seeds; one without any takes its least k-mer, a short one
    // the least past the cut, as those below are of low complexity.
    let (cut, least) = match codes.len() < STRIPED_BASES {
        true => (
            cut.saturating_mul(2),
            cut.saturating_mul(2).saturating_add(1),
        ),
        false => (cut, 0),
    };
    scan_delta_cut(codes, k, cut, out);
    if out.is_empty() && codes.len() >= k && (1..=31).contains(&k) {
        scan_delta_min(codes, k, least, out);
    }
}

/// Emits every k-mer up to `cut` that is not of low complexity, whatever lies around it.
fn scan_delta_cut(codes: &[u8], k: usize, cut: u64, out: &mut Vec<Seed>) {
    out.clear();
    if codes.len() < k || k == 0 || k > 31 {
        return;
    }
    let mask = (1u64 << (2 * k)) - 1;
    let shift = 2 * (k - 1);
    let hom_mask = if k >= 5 {
        (1u64 << (2 * (k - 1))) - 1
    } else {
        0
    };
    let di_mask = if k >= 5 {
        (1u64 << (2 * (k - 2))) - 1
    } else {
        0
    };
    if codes.len() >= STRIPED_BASES {
        #[cfg(target_arch = "x86_64")]
        if std::arch::is_x86_feature_detected!("avx2") {
            // SAFETY: runtime AVX2 check passed and `codes.len() >= STRIPED_BASES > k`.
            unsafe { scan_delta_avx2(codes, k, cut, mask, shift, hom_mask, di_mask, out) };
            return;
        }
        let total = codes.len() + 1 - k;
        let step = total / 4;
        let (mut fwd0, mut rev0) = seed_prefix(&codes[..k - 1], shift);
        let (mut fwd1, mut rev1) = seed_prefix(&codes[step..step + k - 1], shift);
        let (mut fwd2, mut rev2) = seed_prefix(&codes[2 * step..2 * step + k - 1], shift);
        let (mut fwd3, mut rev3) = seed_prefix(&codes[3 * step..3 * step + k - 1], shift);
        let c0 = &codes[k - 1..k - 1 + step];
        let c1 = &codes[step + k - 1..step + k - 1 + step];
        let c2 = &codes[2 * step + k - 1..2 * step + k - 1 + step];
        let c3 = &codes[3 * step + k - 1..3 * step + k - 1 + step];
        STRIPE_SEEDS.with_borrow_mut(|[s1, s2, s3, _]| {
            s1.clear();
            s2.clear();
            s3.clear();
            for j in 0..step {
                let b0 = u64::from(c0[j]);
                let b1 = u64::from(c1[j]);
                let b2 = u64::from(c2[j]);
                let b3 = u64::from(c3[j]);
                fwd0 = ((fwd0 << 2) | b0) & mask;
                rev0 = (rev0 >> 2) | ((3 ^ b0) << shift);
                fwd1 = ((fwd1 << 2) | b1) & mask;
                rev1 = (rev1 >> 2) | ((3 ^ b1) << shift);
                fwd2 = ((fwd2 << 2) | b2) & mask;
                rev2 = (rev2 >> 2) | ((3 ^ b2) << shift);
                fwd3 = ((fwd3 << 2) | b3) & mask;
                rev3 = (rev3 >> 2) | ((3 ^ b3) << shift);
                let k0 = fwd0.min(rev0);
                let k1 = fwd1.min(rev1);
                let k2 = fwd2.min(rev2);
                let k3 = fwd3.min(rev3);
                let h0 = mix_delta(k0);
                let h1 = mix_delta(k1);
                let h2 = mix_delta(k2);
                let h3 = mix_delta(k3);
                if (h0 <= cut) | (h1 <= cut) | (h2 <= cut) | (h3 <= cut) {
                    if h0 <= cut {
                        push_delta_seed(h0, k0, j, rev0 < fwd0, hom_mask, di_mask, out);
                    }
                    if h1 <= cut {
                        push_delta_seed(h1, k1, step + j, rev1 < fwd1, hom_mask, di_mask, s1);
                    }
                    if h2 <= cut {
                        push_delta_seed(h2, k2, 2 * step + j, rev2 < fwd2, hom_mask, di_mask, s2);
                    }
                    if h3 <= cut {
                        push_delta_seed(h3, k3, 3 * step + j, rev3 < fwd3, hom_mask, di_mask, s3);
                    }
                }
            }
            out.extend_from_slice(s1);
            out.extend_from_slice(s2);
            out.extend_from_slice(s3);
        });
        let tail_start = 4 * step;
        for (off, &c) in codes[tail_start + k - 1..].iter().enumerate() {
            let b = u64::from(c);
            fwd3 = ((fwd3 << 2) | b) & mask;
            rev3 = (rev3 >> 2) | ((3 ^ b) << shift);
            let canon = fwd3.min(rev3);
            let h = mix_delta(canon);
            if h <= cut {
                push_delta_seed(
                    h,
                    canon,
                    tail_start + off,
                    rev3 < fwd3,
                    hom_mask,
                    di_mask,
                    out,
                );
            }
        }
        return;
    }
    let (mut fwd, mut rev) = seed_prefix(&codes[..k - 1], shift);
    for (pos, &c) in codes[k - 1..].iter().enumerate() {
        let code = u64::from(c);
        fwd = ((fwd << 2) | code) & mask;
        rev = (rev >> 2) | ((3 ^ code) << shift);
        let canon = fwd.min(rev);
        let h = mix_delta(canon);
        if h <= cut {
            push_delta_seed(h, canon, pos, rev < fwd, hom_mask, di_mask, out);
        }
    }
}

/// The delta seeds of one contig by position, scanned a block at a time as the mapper asks for
/// them: a long stretch that a segment covers needs none, so clonal members hash few bases.
struct SeedScan<'a> {
    codes: &'a [u8],
    k: usize,
    cut: u64,
    seeds: Vec<Seed>,
    block: Vec<Seed>,
    /// K-mers of the next block, the first one not scanned yet, and those skipped before it.
    step: usize,
    next: usize,
    holes: Vec<Range<usize>>,
}

impl<'a> SeedScan<'a> {
    /// The seeds of contig `codes`, as `scan_delta_seeds` finds them, kept in `buffer`.
    fn new(codes: &'a [u8], (k, cut): (usize, u64), mut buffer: Vec<Seed>) -> Self {
        let lazy = codes.len() >= LAZY_BASES && (1..=31).contains(&k);
        buffer.clear();
        if !lazy {
            scan_delta_seeds(codes, k, cut, &mut buffer);
        }
        Self {
            next: if lazy { 0 } else { codes.len() },
            cut,
            ..Self::known(codes, k, buffer)
        }
    }

    /// The contig `codes` with all its `seeds`.
    fn known(codes: &'a [u8], k: usize, seeds: Vec<Seed>) -> Self {
        Self {
            codes,
            k,
            cut: 0,
            seeds,
            block: Vec::new(),
            step: SCAN_BLOCK,
            next: codes.len(),
            holes: Vec::new(),
        }
    }

    /// Adds the seeds of the next block from `from` on, or false at the end of the contig. It
    /// skips only whole blocks, which lie within a segment too long to be dropped again.
    fn advance(&mut self, from: u64) -> bool {
        let kmers = (self.codes.len() + 1).saturating_sub(self.k);
        if self.next >= kmers {
            return false;
        }
        let from = (from as usize).min(kmers);
        if from >= self.next + SCAN_BLOCK {
            self.holes.push(self.next..from);
            (self.next, self.step) = (from, SCAN_BLOCK);
        }
        let end = (self.next + self.step).min(kmers);
        self.scan(self.next..end);
        // A stretch that maps nowhere is scanned in full, so its blocks grow.
        (self.next, self.step) = (end, (2 * self.step).min(16 * SCAN_BLOCK));
        if end == kmers && self.seeds.is_empty() {
            scan_delta_min(self.codes, self.k, 0, &mut self.seeds);
        }
        true
    }

    /// Appends the seeds of the k-mers `range`.
    fn scan(&mut self, range: Range<usize>) {
        if range.is_empty() {
            return;
        }
        let bases = &self.codes[range.start..range.end + self.k - 1];
        scan_delta_cut(bases, self.k, self.cut, &mut self.block);
        let at = range.start as u32;
        (self.seeds).extend(self.block.iter().map(|seed| seed.moved(at)));
    }

    /// Scans the skipped k-mers within bases `gap`, so that `seeds` holds all that lie there.
    fn fill(&mut self, gap: &Range<u64>) {
        let end = (gap.end as usize + 1).saturating_sub(self.k);
        let held = self.seeds.len();
        for hole in std::mem::take(&mut self.holes) {
            let part = hole.start.max(gap.start as usize)..hole.end.min(end);
            if part.is_empty() {
                self.holes.push(hole);
                continue;
            }
            let left = [hole.start..part.start, part.end..hole.end];
            self.holes
                .extend(left.into_iter().filter(|left| !left.is_empty()));
            self.scan(part);
        }
        if self.seeds.len() > held {
            self.seeds.sort_unstable_by_key(|seed| seed.position());
        }
    }
}

impl Reference {
    /// A reference without bases, with room for `bases`, that `append` grows to `most` bases at
    /// most; `rescue` keeps the copies of repeated seeds.
    fn empty(seeder: &Seeder, cut: u64, (rescue, most): (bool, u64), bases: usize) -> Self {
        let seeds = (bases / 32).min(1 << 20);
        Self {
            forward: Vec::with_capacity(bases),
            reverse: Vec::new(),
            reverse_at: 0,
            seeds: FastMap::with_capacity_and_hasher(seeds, Default::default()),
            copies: rescue.then(FastMap::default),
            k: u64::from(seeder.scheme().k.clamp(1, 31)),
            cut,
            offset: 0,
            most,
        }
    }

    #[cfg(test)]
    fn new(rep: EntryContigs<'_>, seeder: &Seeder, rescue: bool) -> Result<Self, IndexError> {
        let cut = delta_cut(seeder, Form::Contigs);
        let mut reference = Self::empty(seeder, cut, (rescue, REFERENCE_CAP), 0);
        let mut scratch = SeedScratch::new(seeder.scheme());
        let mut codes = Vec::new();
        let mut seeds = Vec::new();
        for &(_, bases) in rep {
            fill_base_codes(bases, &mut codes);
            seeds.clear();
            seeder.seeds_into(bases, &mut scratch, |kmer| {
                if let Some(seed) = Seed::from_kmer(kmer) {
                    seeds.push(seed);
                }
            });
            reference.lead(&codes, &seeds)?;
        }
        reference.orient();
        Ok(reference)
    }

    fn new_with_cut(
        rep: EntryContigs<'_>,
        seeder: &Seeder,
        cut: u64,
        limits: (bool, u64),
    ) -> Result<Self, IndexError> {
        let total = rep.iter().map(|(_, b)| b.len()).sum();
        let mut reference = Self::empty(seeder, cut, limits, total);
        let (mut codes, mut seeds) = (Vec::new(), Vec::new());
        for &(_, bases) in rep {
            fill_base_codes(bases, &mut codes);
            scan_delta_seeds(&codes, reference.k as usize, cut, &mut seeds);
            reference.lead(&codes, &seeds)?;
        }
        reference.orient();
        Ok(reference)
    }

    fn from_raw(
        rep: &RawMember,
        seeder: &Seeder,
        cut: u64,
        limits: (bool, u64),
    ) -> Result<Self, IndexError> {
        let mut reference = Self::empty(seeder, cut, limits, rep.codes.len());
        let mut seeds = Vec::new();
        let mut ranges = Vec::with_capacity(CONTIG_BLOCK);
        for block in 0..rep.table.contig_count().div_ceil(CONTIG_BLOCK) {
            rep.table
                .block_contigs(block, |_, range| ranges.push(range))?;
            for range in ranges.drain(..) {
                let slice = &rep.codes[range.start as usize..range.end as usize];
                scan_delta_seeds(slice, reference.k as usize, cut, &mut seeds);
                reference.lead(slice, &seeds)?;
            }
        }
        reference.orient();
        Ok(reference)
    }

    fn from_codes(
        codes: &[u8],
        seeder: &Seeder,
        cut: u64,
        limits: (bool, u64),
    ) -> Result<Self, IndexError> {
        let mut reference = Self::empty(seeder, cut, limits, codes.len());
        let mut seeds = Vec::new();
        scan_delta_seeds(codes, reference.k as usize, cut, &mut seeds);
        reference.lead(codes, &seeds)?;
        reference.orient();
        Ok(reference)
    }

    /// An empty stretch that starts where `before` ends.
    fn after(before: &Self) -> Self {
        Self {
            forward: Vec::new(),
            reverse: Vec::new(),
            reverse_at: 0,
            seeds: FastMap::default(),
            copies: before.copies.as_ref().map(|_| FastMap::default()),
            k: before.k,
            cut: before.cut,
            offset: before.offset + before.length(),
            most: before.most,
        }
    }

    fn length(&self) -> u64 {
        self.forward.len() as u64
    }

    /// Adds bases of the representative, which the reference holds whole whatever its limit.
    fn lead(&mut self, codes: &[u8], seeds: &[Seed]) -> Result<(), IndexError> {
        if self.length() + codes.len() as u64 >= u64::from(REPEATED) {
            return Err(IndexError::Input(
                "a cluster representative needs fewer than 4 Gbp".into(),
            ));
        }
        self.extend(codes, seeds);
        Ok(())
    }

    /// Adds new bases of a member and gives the reference position of the first; `None` when the
    /// reference has no room for them, so they stay literal and the cluster still encodes.
    fn append(&mut self, codes: &[u8], seeds: &[Seed]) -> Option<u64> {
        let start = self.offset + self.length();
        let end = start + codes.len() as u64;
        if end >= u64::from(REPEATED) || end > self.most {
            return None;
        }
        self.extend(codes, seeds);
        Some(start)
    }

    /// Adds bases with codes `codes` and their seeds `seeds` (by position in them) after the last
    /// base; the reverse strand follows at `orient`.
    fn extend(&mut self, codes: &[u8], seeds: &[Seed]) {
        let start = self.length();
        self.forward.extend_from_slice(codes);
        for &seed in seeds {
            let hash = seed.hash();
            let site = ((start + seed.position()) as u32, seed.reverse());
            let Some(copies) = &mut self.copies else {
                (self.seeds.entry(hash))
                    .and_modify(|seen| seen.0 = REPEATED)
                    .or_insert(site);
                continue;
            };
            match self.seeds.entry(hash) {
                Entry::Vacant(slot) => {
                    slot.insert(site);
                }
                Entry::Occupied(mut slot) => {
                    let list = copies.entry(hash).or_default();
                    keep_copies(list, *slot.get(), [site]);
                    slot.get_mut().0 = REPEATED;
                }
            }
        }
    }

    /// Extends the reverse strand by the bases added since the last call.
    fn orient(&mut self) {
        let oriented = self.reverse.len() - self.reverse_at;
        let added = &self.forward[oriented..];
        if added.len() > self.reverse_at {
            let room = added.len().max(oriented);
            let mut buffer = vec![0; room + oriented];
            buffer[room..].copy_from_slice(&self.reverse[self.reverse_at..]);
            (self.reverse, self.reverse_at) = (buffer, room);
        }
        let start = self.reverse_at - added.len();
        let front = &mut self.reverse[start..self.reverse_at];
        for (slot, &code) in front.iter_mut().zip(added.iter().rev()) {
            *slot = 3 - code;
        }
        self.reverse_at = start;
    }

    /// Appends the stretch that started at this one's end, with its seeds and their copies.
    fn absorb(&mut self, after: Self) -> Result<(), IndexError> {
        if after.offset != self.offset + self.length() {
            return Err(layout_wrong());
        }
        let shift = self.length() as u32;
        let mut later_copies = after.copies.unwrap_or_default();
        for (hash, (position, flipped)) in after.seeds {
            let moved = if position == REPEATED {
                REPEATED
            } else {
                position + shift
            };
            let Some(copies) = &mut self.copies else {
                (self.seeds.entry(hash))
                    .and_modify(|seen| seen.0 = REPEATED)
                    .or_insert((moved, flipped));
                continue;
            };
            let later = match later_copies.remove(&hash) {
                Some(list) => list,
                None if position != REPEATED => vec![(position, flipped)],
                None => Vec::new(),
            };
            let later = later.into_iter().map(|(at, flipped)| (at + shift, flipped));
            match self.seeds.entry(hash) {
                Entry::Vacant(slot) => {
                    slot.insert((moved, flipped));
                    if moved == REPEATED {
                        copies.insert(hash, later.collect());
                    }
                }
                Entry::Occupied(mut slot) => {
                    let list = copies.entry(hash).or_default();
                    keep_copies(list, *slot.get(), later);
                    slot.get_mut().0 = REPEATED;
                }
            }
        }
        self.forward.extend_from_slice(&after.forward);
        self.orient();
        Ok(())
    }

    fn strand(&self, reverse: bool) -> &[u8] {
        if reverse {
            debug_assert_eq!(self.reverse.len() - self.reverse_at, self.forward.len());
            &self.reverse[self.reverse_at..]
        } else {
            &self.forward
        }
    }
}

/// Adds the copies of a seed seen again: its first unique place `first`, unless it was repeated
/// before, then `later` ones, keeping the first `MAX_COPIES` in reference order.
fn keep_copies(
    list: &mut Vec<(u32, bool)>,
    first: (u32, bool),
    later: impl IntoIterator<Item = (u32, bool)>,
) {
    if first.0 != REPEATED {
        list.push(first);
    }
    list.extend(
        later
            .into_iter()
            .take(MAX_COPIES.saturating_sub(list.len())),
    );
}

/// A verified seed match: member contig position, oriented reference position, strand.
#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
struct Anchor {
    member: u64,
    reverse: bool,
    rep: u64,
}

/// One difference at oriented reference position `at` while a segment is built.
#[derive(Clone, Debug, Eq, PartialEq)]
struct Change {
    at: u64,
    kind: ChangeKind,
}

#[derive(Clone, Debug, Eq, PartialEq)]
enum ChangeKind {
    Snp(u8),
    Del(u64),
    Ins(Vec<u8>),
}

/// Member bases `member` that copy oriented reference bases `rep` with `changes`.
struct Segment {
    member: Range<u64>,
    rep: Range<u64>,
    reverse: bool,
    changes: Vec<Change>,
}

/// Maps member bases onto one stretch of the reference with rolling FracMinHash anchors.
struct Mapper<'a> {
    reference: &'a Reference,
    tile: u64,
    min_piece: u64,
}

impl Mapper<'_> {
    /// The draft of one member: maps every contig onto `reference`, immediately trims full
    /// `codes`/`seeds` down to only `pending` (`>= least`) gaps, and stashes already-final
    /// literal spans within `stash_left`.
    fn member(
        &self,
        contigs: EntryContigs<'_>,
        member: u32,
        form: Form,
        least: u64,
        allow_rescue: bool,
        stash_left: &AtomicUsize,
    ) -> Result<Draft, IndexError> {
        let (shape, table, codes) = describe_codes(form, contigs)?;
        self.map_codes(
            shape,
            table,
            &codes,
            member,
            least,
            allow_rescue,
            stash_left,
        )
    }

    fn member_raw(
        &self,
        raw: &RawMember,
        member: u32,
        least: u64,
        allow_rescue: bool,
        stash_left: &AtomicUsize,
    ) -> Result<Draft, IndexError> {
        let (meta, chunks) = pack_raw_meta(&raw.table, &raw.names)?;
        self.map_codes(
            Shape::Contigs(meta, chunks),
            raw.table.clone(),
            &raw.codes,
            member,
            least,
            allow_rescue,
            stash_left,
        )
    }

    fn slot_codes(
        &self,
        codes: &[u8],
        member: u32,
        least: u64,
        allow_rescue: bool,
        stash_left: &AtomicUsize,
    ) -> Result<Draft, IndexError> {
        let len = codes.len() as u64;
        self.map_codes(
            Shape::Slot(len),
            ContigTable::new([len], Vec::new()),
            codes,
            member,
            least,
            allow_rescue,
            stash_left,
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn map_codes(
        &self,
        shape: Shape,
        table: ContigTable,
        codes: &[u8],
        member: u32,
        least: u64,
        allow_rescue: bool,
        stash_left: &AtomicUsize,
    ) -> Result<Draft, IndexError> {
        let (mut pieces, mut pending) = (Vec::new(), Vec::new());
        let mut final_lits: Vec<Range<u64>> = Vec::new();
        let mut found = Vec::new();
        let mut ranges = Vec::with_capacity(CONTIG_BLOCK);
        let k = self.reference.k;
        let cut = self.reference.cut;
        for block in 0..table.contig_count().div_ceil(CONTIG_BLOCK) {
            table.block_contigs(block, |contig, range| ranges.push((contig, range)))?;
            for (contig, range) in ranges.drain(..) {
                let contig_len = range.end - range.start;
                let contig_codes = &codes[range.start as usize..range.end as usize];
                let mut scan = SeedScan::new(contig_codes, (k as usize, cut), found);
                let mark = pieces.len();
                for mut piece in self.span(&mut scan, allow_rescue) {
                    piece.place(member, contig, 0);
                    pieces.push(piece);
                }
                let kept: Vec<Range<u64>> = pieces[mark..]
                    .iter()
                    .filter(|p| !p.literal)
                    .map(|p| p.record.offset..p.record.offset + u64::from(p.record.length))
                    .collect();
                for (g_start, g_len) in literal_spans(kept, contig_len) {
                    let gap = g_start..g_start + g_len;
                    if g_len >= least {
                        scan.fill(&gap);
                        pending.push(PendingGap {
                            contig,
                            codes: contig_codes[gap.start as usize..gap.end as usize].to_vec(),
                            seeds: seeds_within(&scan.seeds, &gap, k),
                            gap,
                        });
                    } else {
                        let abs = range.start + g_start;
                        final_lits.push(abs..abs + g_len);
                    }
                }
                found = scan.seeds;
            }
        }
        let mut stash = Some(Stash::default());
        for span in final_lits {
            let own = &codes[span.start as usize..span.end as usize];
            Stash::keep(&mut stash, span, own, stash_left);
        }
        Ok(Draft {
            member,
            placement: Placement::default(),
            shape,
            table,
            digest: digest_codes(codes),
            pieces,
            pending,
            stash,
        })
    }

    /// The pieces of the member bases that `scan` finds the seeds of, at offsets within them.
    fn span(&self, scan: &mut SeedScan<'_>, allow_rescue: bool) -> Vec<Drafted> {
        let (mut pieces, codes) = (Vec::new(), scan.codes);
        for segment in build_lazy(self.reference, scan, self.min_piece) {
            pieces.extend(cut_segment(
                self.reference,
                segment,
                self.tile,
                self.min_piece,
                codes,
            ));
        }
        if allow_rescue && let Some(copies) = &self.reference.copies {
            self.rescue(copies, scan, &mut pieces);
        }
        pieces
    }

    /// Maps the gaps of `RESCUE_GAP` bases or more between the kept pieces of the member bases of
    /// `scan` onto copies of repeated seeds, after unique seeds placed all they could. Keeps the
    /// pieces in member order.
    fn rescue(
        &self,
        copies: &FastMap<u64, Vec<(u32, bool)>>,
        scan: &mut SeedScan<'_>,
        pieces: &mut Vec<Drafted>,
    ) {
        let codes = scan.codes;
        let kept: Vec<&Drafted> = pieces.iter().filter(|piece| !piece.literal).collect();
        let spans = (kept.iter()).map(|piece| {
            let record = &piece.record;
            record.offset..record.offset + u64::from(record.length)
        });
        let gaps = literal_spans(spans.collect(), codes.len() as u64);
        let mut tiles: Vec<u64> = (kept.iter())
            .map(|piece| u64::from(piece.record.rep_start) / self.tile)
            .collect();
        tiles.sort_unstable();
        tiles.dedup();
        let mut found = Vec::new();
        for (start, length) in gaps.into_iter().filter(|gap| gap.1 >= RESCUE_GAP) {
            let gap = start..start + length;
            scan.fill(&gap);
            found.extend(self.rescue_gap(copies, &scan.seeds, codes, gap, &mut tiles));
        }
        if !found.is_empty() {
            pieces.extend(found);
            pieces.sort_by_key(|piece| piece.record.offset);
        }
    }

    /// Rescue within one gap: at each member place with copy anchors in turn, the segment of
    /// the copy that saves the most bytes, kept only if it saves any; ties keep the first copy
    /// in anchor order. Segments stay inside the gap, and the work per gap is bounded.
    fn rescue_gap(
        &self,
        copies: &FastMap<u64, Vec<(u32, bool)>>,
        seeds: &[Seed],
        codes: &[u8],
        gap: Range<u64>,
        tiles: &mut Vec<u64>,
    ) -> Vec<Drafted> {
        let window = &codes[gap.start as usize..gap.end as usize];
        let anchors = self.copy_anchors(copies, seeds, window, &gap);
        let mut budget = RESCUE_WORK * (gap.end - gap.start);
        let (mut covered, mut next) = (0u64, 0usize);
        let mut rescued = Vec::new();
        while next < anchors.len() && budget > 0 {
            let member = anchors[next].member;
            let same = next + anchors[next..].partition_point(|anchor| anchor.member == member);
            let mut best: Option<(u64, Segment)> = None;
            let max_gain = (window.len() as u64 - covered) / 4;
            for index in next..same {
                let segment = extend_anchor(self.reference, window, &anchors, index, covered);
                // A failed extension still scans past its end, so each costs a short piece.
                let spent = segment.member.end - segment.member.start + self.min_piece;
                budget = budget.saturating_sub(spent);
                let exact_full = segment.changes.is_empty()
                    && segment.member.start == covered
                    && segment.member.end == window.len() as u64;
                let gain = segment_gain(
                    self.reference,
                    &segment,
                    covered,
                    tiles,
                    self.tile,
                    self.min_piece,
                );
                if gain > best.as_ref().map_or(0, |best| best.0) {
                    best = Some((gain, segment));
                }
                if (exact_full && gain + 8 >= max_gain) || budget == 0 {
                    break;
                }
            }
            let Some((_, winner)) = best else {
                next = same;
                continue;
            };
            let cut = cut_segment(self.reference, winner, self.tile, self.min_piece, window);
            for piece in cut.into_iter().filter(|piece| !piece.literal) {
                let t = u64::from(piece.record.rep_start) / self.tile;
                if let Err(at) = tiles.binary_search(&t) {
                    tiles.insert(at, t);
                }
                covered = piece.record.offset + u64::from(piece.record.length);
                rescued.push(piece);
            }
            next = (anchors.partition_point(|anchor| anchor.member < covered)).max(same);
        }
        for piece in &mut rescued {
            piece.record.offset += gap.start;
        }
        rescued
    }

    /// Anchors of the member seeds within `gap` on each kept copy of a repeated seed, checked
    /// base by base, at places within `window`, the gap's codes. Sorted, so equal member places
    /// list their copies by strand and reference position.
    fn copy_anchors(
        &self,
        copies: &FastMap<u64, Vec<(u32, bool)>>,
        seeds: &[Seed],
        window: &[u8],
        gap: &Range<u64>,
    ) -> Vec<Anchor> {
        let reference = self.reference;
        let (k, length) = (reference.k, reference.length());
        let first = seeds.partition_point(|seed| seed.position() < gap.start);
        let mut anchors = Vec::new();
        for &seed in seeds[first..]
            .iter()
            .take_while(|seed| seed.position() + k <= gap.end)
        {
            let Some(sites) = copies.get(&seed.hash()) else {
                continue;
            };
            let member = seed.position() - gap.start;
            let kmer_bytes = window.get(member as usize..(member + k) as usize);
            for &(position, flipped) in sites {
                let reverse = seed.reverse() != flipped;
                let rep = match reverse {
                    true => length - u64::from(position) - k,
                    false => u64::from(position),
                };
                let oriented = reference.strand(reverse);
                if kmer_bytes.is_some()
                    && kmer_bytes == oriented.get(rep as usize..(rep + k) as usize)
                {
                    anchors.push(Anchor {
                        member,
                        reverse,
                        rep,
                    });
                }
            }
        }
        anchors.sort_unstable();
        anchors.dedup();
        anchors
    }
}

/// Resolves one sorted member seed against unique reference seeds and verifies its `k` bases.
#[inline(always)]
fn resolve_unique(reference: &Reference, seed: Seed, codes: &[u8]) -> Option<Anchor> {
    let &(position, flipped) = reference.seeds.get(&seed.hash())?;
    if position == REPEATED {
        return None;
    }
    let (k, length) = (reference.k, reference.length());
    let reverse = seed.reverse() != flipped;
    let rep = if reverse {
        length - u64::from(position) - k
    } else {
        u64::from(position)
    };
    let member = seed.position();
    let oriented = reference.strand(reverse);
    let kmer_bytes = codes.get(member as usize..(member + k) as usize)?;
    if kmer_bytes == oriented.get(rep as usize..(rep + k) as usize)? {
        Some(Anchor {
            member,
            reverse,
            rep,
        })
    } else {
        None
    }
}

/// Demand-driven segment builder: only scans, probes and verifies seeds past `covered` (and
/// within `MAX_GAP` when bridging), so long ungapped match runs cost neither hashes nor probes.
fn build_lazy(reference: &Reference, scan: &mut SeedScan<'_>, min_piece: u64) -> Vec<Segment> {
    let mut segments = Vec::new();
    let mut covered = 0u64;
    let mut next = 0usize;
    loop {
        let Some(&seed) = scan.seeds.get(next) else {
            match scan.advance(covered) {
                true => continue,
                false => break,
            }
        };
        if seed.position() < covered {
            next += 1;
            continue;
        }
        let Some(anchor) = resolve_unique(reference, seed, scan.codes) else {
            next += 1;
            continue;
        };
        let segment = extend_lazy(reference, scan, anchor, next, covered);
        if segment.member.end - segment.member.start < min_piece {
            next += 1;
            continue;
        }
        covered = segment.member.end;
        segments.push(segment);
        next = (scan.seeds).partition_point(|seed| seed.position() < covered);
    }
    segments
}

/// Grows one segment from resolved `first` anchor, resolving bridge candidates lazily on demand.
fn extend_lazy(
    reference: &Reference,
    scan: &mut SeedScan<'_>,
    first: Anchor,
    first_idx: usize,
    floor: u64,
) -> Segment {
    let (oriented, codes) = (reference.strand(first.reverse), scan.codes);
    let (left, mut changes) = extend_left(oriented, codes, first.member, first.rep, floor);
    let (mut member, mut rep, mut index) = (first.member, first.rep, first_idx);
    loop {
        let (end_member, end_rep) = extend_right(oriented, codes, member, rep, &mut changes);
        match bridge_lazy(reference, scan, index, end_member, end_rep, first.reverse) {
            Some((next, target)) => {
                if !bridge_gap(
                    oriented,
                    codes,
                    (end_member, end_rep),
                    (target.member, target.rep),
                    &mut changes,
                ) {
                    let start = first.member - left;
                    return Segment {
                        member: start..end_member,
                        rep: first.rep - left..end_rep,
                        reverse: first.reverse,
                        changes,
                    };
                }
                (member, rep, index) = (target.member, target.rep, next);
            }
            None => {
                let start = first.member - left;
                return Segment {
                    member: start..end_member,
                    rep: first.rep - left..end_rep,
                    reverse: first.reverse,
                    changes,
                };
            }
        }
    }
}

/// Finds the first unique-seed anchor past `index` within `MAX_GAP` and `MAX_SHIFT` lazily.
fn bridge_lazy(
    reference: &Reference,
    scan: &mut SeedScan<'_>,
    index: usize,
    member: u64,
    rep: u64,
    reverse: bool,
) -> Option<(usize, Anchor)> {
    let mut at = (scan.seeds)
        .partition_point(|seed| seed.position() < member)
        .max(index + 1);
    loop {
        let Some(&seed) = scan.seeds.get(at) else {
            if scan.next as u64 > member + MAX_GAP || !scan.advance(member) {
                return None;
            }
            continue;
        };
        if seed.position() > member + MAX_GAP {
            return None;
        }
        if seed.position() >= member
            && let Some(anchor) = resolve_unique(reference, seed, scan.codes)
        {
            let shift = (anchor.rep as i64 - rep as i64) - (anchor.member as i64 - member as i64);
            if anchor.reverse == reverse
                && anchor.rep >= rep
                && anchor.rep - rep <= MAX_GAP
                && shift.unsigned_abs() <= MAX_SHIFT
            {
                return Some((at, anchor));
            }
        }
        at += 1;
    }
}

/// The segment grown from anchor `first`: left of it down to `floor`, right of it through every
/// anchor it can bridge.
fn extend_anchor(
    reference: &Reference,
    codes: &[u8],
    anchors: &[Anchor],
    first: usize,
    floor: u64,
) -> Segment {
    let anchor = anchors[first];
    let oriented = reference.strand(anchor.reverse);
    let (left, mut changes) = extend_left(oriented, codes, anchor.member, anchor.rep, floor);
    let (mut member, mut rep, mut index) = (anchor.member, anchor.rep, first);
    loop {
        let (end_member, end_rep) = extend_right(oriented, codes, member, rep, &mut changes);
        match bridge(anchors, index, end_member, end_rep, anchor.reverse) {
            Some(next) => {
                let target = anchors[next];
                if !bridge_gap(
                    oriented,
                    codes,
                    (end_member, end_rep),
                    (target.member, target.rep),
                    &mut changes,
                ) {
                    let start = anchor.member - left;
                    return Segment {
                        member: start..end_member,
                        rep: anchor.rep - left..end_rep,
                        reverse: anchor.reverse,
                        changes,
                    };
                }
                (member, rep, index) = (target.member, target.rep, next);
            }
            None => {
                let start = anchor.member - left;
                return Segment {
                    member: start..end_member,
                    rep: anchor.rep - left..end_rep,
                    reverse: anchor.reverse,
                    changes,
                };
            }
        }
    }
}

/// Extends left of member `member` and oriented reference `rep` without gaps in 8-byte words,
/// not below member `floor`. Returns the bases taken and their substitutions, ascending.
fn extend_left(
    oriented: &[u8],
    codes: &[u8],
    member: u64,
    rep: u64,
    floor: u64,
) -> (u64, Vec<Change>) {
    let reach = (member - floor).min(rep);
    let (mut score, mut best, mut taken) = (0i64, 0i64, 0u64);
    // Most segments change more than the few that a list first has room for.
    let mut seen = Vec::with_capacity(16);
    let mut step = 0u64;
    while step < reach {
        if step + 8 <= reach {
            let (m_lo, r_lo) = ((member - step - 8) as usize, (rep - step - 8) as usize);
            let mw = u64::from_le_bytes(codes[m_lo..m_lo + 8].try_into().unwrap());
            let rw = u64::from_le_bytes(oriented[r_lo..r_lo + 8].try_into().unwrap());
            let diff = mw ^ rw;
            if diff == 0 {
                score += 8;
                step += 8;
                if score > best {
                    (best, taken) = (score, step);
                }
                continue;
            }
            let run = u64::from(diff.leading_zeros() / 8);
            if run > 0 {
                score += run as i64;
                step += run;
                if score > best {
                    (best, taken) = (score, step);
                }
            }
            step += 1;
            score -= MISMATCH;
            let (m, r) = ((member - step) as usize, (rep - step) as usize);
            seen.push(Change {
                at: r as u64,
                kind: ChangeKind::Snp(codes[m]),
            });
            if score < best - X_DROP {
                break;
            }
            continue;
        }
        step += 1;
        let (m, r) = ((member - step) as usize, (rep - step) as usize);
        if codes[m] == oriented[r] {
            score += 1;
            if score > best {
                (best, taken) = (score, step);
            }
        } else {
            score -= MISMATCH;
            seen.push(Change {
                at: r as u64,
                kind: ChangeKind::Snp(codes[m]),
            });
            if score < best - X_DROP {
                break;
            }
        }
    }
    seen.retain(|change| change.at >= rep - taken);
    seen.reverse();
    (taken, seen)
}

/// Extends right of a matched start without gaps in 8-byte words and adds kept substitutions.
/// Returns the member and reference ends.
fn extend_right(
    oriented: &[u8],
    codes: &[u8],
    member: u64,
    rep: u64,
    changes: &mut Vec<Change>,
) -> (u64, u64) {
    let reach = (codes.len() as u64 - member).min(oriented.len() as u64 - rep);
    let (mut score, mut best, mut taken) = (0i64, 0i64, 0u64);
    let mark = changes.len();
    let mut step = 0u64;
    while step < reach {
        if step + 8 <= reach {
            let (m, r) = ((member + step) as usize, (rep + step) as usize);
            let mw = u64::from_le_bytes(codes[m..m + 8].try_into().unwrap());
            let rw = u64::from_le_bytes(oriented[r..r + 8].try_into().unwrap());
            let diff = mw ^ rw;
            if diff == 0 {
                score += 8;
                step += 8;
                if score > best {
                    (best, taken) = (score, step);
                }
                continue;
            }
            let run = u64::from(diff.trailing_zeros() / 8);
            if run > 0 {
                score += run as i64;
                step += run;
                if score > best {
                    (best, taken) = (score, step);
                }
            }
            let (m, r) = ((member + step) as usize, (rep + step) as usize);
            score -= MISMATCH;
            changes.push(Change {
                at: r as u64,
                kind: ChangeKind::Snp(codes[m]),
            });
            step += 1;
            if score < best - X_DROP {
                break;
            }
            continue;
        }
        let (m, r) = ((member + step) as usize, (rep + step) as usize);
        if codes[m] == oriented[r] {
            score += 1;
            step += 1;
            if score > best {
                (best, taken) = (score, step);
            }
        } else {
            score -= MISMATCH;
            changes.push(Change {
                at: r as u64,
                kind: ChangeKind::Snp(codes[m]),
            });
            step += 1;
            if score < best - X_DROP {
                break;
            }
        }
    }
    let end = rep + taken;
    let kept = changes[mark..].iter().take_while(|c| c.at < end).count();
    changes.truncate(mark + kept);
    (member + taken, end)
}

/// Longest common prefix length of `a` and `b` using 8-byte `u64` word comparisons.
#[inline]
fn match_prefix(a: &[u8], b: &[u8]) -> usize {
    let n = a.len().min(b.len());
    let mut at = 0usize;
    while at + 8 <= n {
        let wa = u64::from_le_bytes(a[at..at + 8].try_into().unwrap());
        let wb = u64::from_le_bytes(b[at..at + 8].try_into().unwrap());
        let diff = wa ^ wb;
        if diff != 0 {
            return at + (diff.trailing_zeros() / 8) as usize;
        }
        at += 8;
    }
    while at < n && a[at] == b[at] {
        at += 1;
    }
    at
}

/// Longest common suffix length of `a` and `b` up to `limit` using 8-byte `u64` word comparisons.
#[inline]
fn match_suffix(a: &[u8], b: &[u8], limit: usize) -> usize {
    let mut at = 0usize;
    let (alen, blen) = (a.len(), b.len());
    while at + 8 <= limit {
        let wa = u64::from_le_bytes(a[alen - at - 8..alen - at].try_into().unwrap());
        let wb = u64::from_le_bytes(b[blen - at - 8..blen - at].try_into().unwrap());
        let diff = wa ^ wb;
        if diff != 0 {
            return at + (diff.leading_zeros() / 8) as usize;
        }
        at += 8;
    }
    while at < limit && a[alen - 1 - at] == b[blen - 1 - at] {
        at += 1;
    }
    at
}

/// The first anchor after `index` on the same strand that one gap and at most one indel away
/// from the ends reaches.
fn bridge(anchors: &[Anchor], index: usize, member: u64, rep: u64, reverse: bool) -> Option<usize> {
    let from = anchors.partition_point(|anchor| anchor.member < member);
    (from.max(index + 1)..anchors.len())
        .take_while(|&at| anchors[at].member - member <= MAX_GAP)
        .find(|&at| {
            let anchor = anchors[at];
            let shift = (anchor.rep as i64 - rep as i64) - (anchor.member as i64 - member as i64);
            anchor.reverse == reverse
                && anchor.rep >= rep
                && anchor.rep - rep <= MAX_GAP
                && shift.unsigned_abs() <= MAX_SHIFT
        })
}

/// Adds the changes that turn reference bases `from.1..to.1` into member bases `from.0..to.0`:
/// matches kept on both diagonals, then substitutions and one indel, or the whole inner stretch
/// replaced where that takes fewer bytes. `false`, without changes, when it replaces a long one.
fn bridge_gap(
    oriented: &[u8],
    codes: &[u8],
    from: (u64, u64),
    to: (u64, u64),
    changes: &mut Vec<Change>,
) -> bool {
    let (member, rep) = ((to.0 - from.0) as usize, (to.1 - from.1) as usize);
    let (m, r) = (from.0 as usize, from.1 as usize);
    let common = member.min(rep);
    let prefix = match_prefix(&codes[m..m + common], &oriented[r..r + common]);
    let suffix = match_suffix(
        &codes[m..m + member],
        &oriented[r..r + rep],
        common - prefix,
    );
    let (inner_member, inner_rep) = (member - prefix - suffix, rep - prefix - suffix);
    let paired = inner_member.min(inner_rep);
    let mark = changes.len();
    for at in prefix..prefix + paired {
        if codes[m + at] != oriented[r + at] {
            changes.push(Change {
                at: (r + at) as u64,
                kind: ChangeKind::Snp(codes[m + at]),
            });
        }
    }
    let (mut same, mut replaced) = (paired, 0);
    // A substitution takes about a byte, as do four replaced bases, which add an indel record.
    if (changes.len() - mark) > paired / 4 + 4 {
        changes.truncate(mark);
        if inner_member as u64 > MAX_REPLACED {
            return false;
        }
        (same, replaced) = (0, inner_rep);
    }
    let deleted = replaced.max(inner_rep - same);
    let at = (r + prefix + same) as u64;
    if deleted > 0 {
        changes.push(Change {
            at,
            kind: ChangeKind::Del(deleted as u64),
        });
    }
    if inner_member > same {
        let inserted = codes[m + prefix + same..m + prefix + inner_member].to_vec();
        changes.push(Change {
            at: at + deleted as u64,
            kind: ChangeKind::Ins(inserted),
        });
    }
    true
}

/// Cuts a segment at the reference tile boundaries into pieces with block-local scripts. Each
/// piece is rebuilt and compared with its member bases; one that differs, which no input should
/// cause, or that costs too much stays literal.
fn cut_segment(
    reference: &Reference,
    segment: Segment,
    tile: u64,
    min_piece: u64,
    codes: &[u8],
) -> Vec<Drafted> {
    let Segment {
        member,
        rep,
        reverse,
        mut changes,
    } = segment;
    let (length, offset) = (reference.length(), reference.offset);
    let oriented = reference.strand(reverse);
    let mut pieces = Vec::new();
    let (mut cursor, mut next) = (member.start, 0usize);
    let mut start = rep.start;
    let mut script = Script::default();
    while start < rep.end {
        let cut = if reverse {
            // Oriented position o is reference position offset + length - 1 - o.
            let rest = (offset + length - start) % tile;
            start + if rest == 0 { tile } else { rest }
        } else {
            ((offset + start) / tile + 1) * tile - offset
        };
        let end = cut.min(rep.end);
        let (piece_start, mut last) = (cursor, start);
        while let Some(change) = changes.get(next).cloned() {
            let inside = change.at < end
                || (change.at == end
                    && end == rep.end
                    && matches!(change.kind, ChangeKind::Ins(_)));
            if !inside {
                break;
            }
            let skip = (change.at - last) as u32;
            cursor += change.at - last;
            match &change.kind {
                ChangeKind::Snp(code) => {
                    let xor = *code ^ oriented[change.at as usize];
                    script.push(Edit::Snp { skip, xor });
                    (last, cursor) = (change.at + 1, cursor + 1);
                }
                ChangeKind::Del(deleted) => {
                    let here = (*deleted).min(end - change.at);
                    script.push(Edit::Del {
                        skip,
                        length: here as u32,
                    });
                    last = change.at + here;
                    if here < *deleted {
                        changes[next] = Change {
                            at: end,
                            kind: ChangeKind::Del(deleted - here),
                        };
                        break;
                    }
                }
                ChangeKind::Ins(bases) => {
                    script.insert(skip, bases);
                    (last, cursor) = (change.at, cursor + bases.len() as u64);
                }
            }
            next += 1;
        }
        cursor += end - last;
        let member_bases = cursor - piece_start;
        let rep_start = offset + if reverse { length - end } else { start };
        let mut drafted = Drafted {
            record: Piece {
                member: 0,
                contig: 0,
                offset: piece_start,
                length: member_bases as u32,
                rep_start: rep_start as u32,
                rep_length: (end - start) as u32,
                reverse,
            },
            script: script.finish(),
            literal: false,
            novel_owner: false,
        };
        let expected = &codes[piece_start as usize..cursor as usize];
        let copied = &oriented[start as usize..end as usize];
        let exact = makes(copied, &drafted.script, expected);
        debug_assert!(exact, "a delta piece must rebuild its member bases");
        let costly = drafted.weight() as u64 * 4 > member_bases;
        drafted.literal = !exact || costly || member_bases < min_piece;
        if member_bases > 0 {
            pieces.push(drafted);
        }
        start = end;
    }
    pieces
}

/// Zero-allocation rescue gain scored directly from `segment` without calling `cut_segment`,
/// matching `rescue_gain(&cut_segment(...))` bit-for-bit across all tile splits and edits.
fn segment_gain(
    reference: &Reference,
    segment: &Segment,
    covered: u64,
    tiles: &[u64],
    tile: u64,
    min_piece: u64,
) -> u64 {
    let (length, offset) = (reference.length(), reference.offset);
    let oriented = reference.strand(segment.reverse);
    let (mut saved, mut cost, mut at) = (0u64, 0u64, covered);
    let (mut cursor, mut next, mut start) = (segment.member.start, 0usize, segment.rep.start);
    let mut pending_del: Option<(u64, u64)> = None;
    let mut added = [0u64; 16];
    let mut added_n = 0usize;
    let mut added_more: Vec<u64> = Vec::new();
    while start < segment.rep.end {
        let cut = if segment.reverse {
            let rest = (offset + length - start) % tile;
            start + if rest == 0 { tile } else { rest }
        } else {
            ((offset + start) / tile + 1) * tile - offset
        };
        let end = cut.min(segment.rep.end);
        let (piece_start, mut last) = (cursor, start);
        let mut weight = 8usize;
        if let Some((del_at, del_rem)) = pending_del.take() {
            let here = del_rem.min(end - del_at);
            weight += 2;
            last = del_at + here;
            if here < del_rem {
                pending_del = Some((end, del_rem - here));
            }
        }
        if pending_del.is_none() {
            while let Some(change) = segment.changes.get(next) {
                let inside = change.at < end
                    || (change.at == end
                        && end == segment.rep.end
                        && matches!(change.kind, ChangeKind::Ins(_)));
                if !inside {
                    break;
                }
                let skip = (change.at - last) as u32;
                cursor += change.at - last;
                match &change.kind {
                    ChangeKind::Snp(code) => {
                        let xor = *code ^ oriented[change.at as usize];
                        let one_byte = (xor == 2 && skip < 64) || (xor != 2 && skip < 16);
                        weight += if one_byte { 1 } else { 2 };
                        (last, cursor) = (change.at + 1, cursor + 1);
                    }
                    ChangeKind::Del(deleted) => {
                        let here = (*deleted).min(end - change.at);
                        weight += 2;
                        last = change.at + here;
                        if here < *deleted {
                            pending_del = Some((end, deleted - here));
                            next += 1;
                            break;
                        }
                    }
                    ChangeKind::Ins(bases) => {
                        weight += 2 + bases.len().div_ceil(4);
                        (last, cursor) = (change.at, cursor + bases.len() as u64);
                    }
                }
                next += 1;
            }
        }
        cursor += end - last;
        let member_bases = cursor - piece_start;
        let kept =
            member_bases >= min_piece && member_bases > 0 && weight as u64 * 4 <= member_bases;
        if kept {
            saved += member_bases / 4;
            cost += weight as u64;
            if piece_start > at {
                cost += PIECE_BYTES;
            }
            at = piece_start + member_bases;
            let rep_start = offset + if segment.reverse { length - end } else { start };
            let t = rep_start / tile;
            if tiles.binary_search(&t).is_err()
                && !added[..added_n].contains(&t)
                && !added_more.contains(&t)
            {
                if added_n < added.len() {
                    added[added_n] = t;
                    added_n += 1;
                } else {
                    added_more.push(t);
                }
                cost += FANOUT_BYTES;
            }
        }
        start = end;
    }
    saved.saturating_sub(cost)
}

/// Bytes that the kept pieces of a rescued segment save against storing their member bases at
/// two bits each, less their records and edits, one record per stretch they split off after
/// `covered` and `FANOUT_BYTES` per reference tile not in `tiles`; zero when they save nothing.
#[cfg(test)]
fn rescue_gain(pieces: &[Drafted], covered: u64, tiles: &[u64], tile: u64) -> u64 {
    let (mut saved, mut cost, mut at) = (0u64, 0u64, covered);
    let mut added: Vec<u64> = Vec::new();
    for piece in pieces.iter().filter(|piece| !piece.literal) {
        let record = &piece.record;
        saved += u64::from(record.length) / 4;
        cost += piece.weight() as u64;
        if record.offset > at {
            cost += PIECE_BYTES;
        }
        at = record.offset + u64::from(record.length);
        let t = u64::from(record.rep_start) / tile;
        if tiles.binary_search(&t).is_err() && !added.contains(&t) {
            added.push(t);
            cost += FANOUT_BYTES;
        }
    }
    saved.saturating_sub(cost)
}

/// One slice that fits its cap: its stored bytes, none for a slice without pieces, and the
/// pieces (member index, piece index) that must turn literal.
struct Capped {
    stored: Vec<u8>,
    dropped: Vec<(usize, usize)>,
}

/// Caps one slice by trying the already-sorted original order first, only sorting by piece
/// weight when the full slice exceeds `cap`.
fn cap_slice(
    pieces: &[(usize, usize)],
    drafts: &[Draft],
    starts: &[Vec<u64>],
    (tile, tile_bases): (u64, u64),
    (cap, level): (u32, i32),
) -> Result<Capped, IndexError> {
    // No bytes for no pieces, and none at all past the cap.
    let encode_kept = |kept: &[(usize, usize)]| -> Result<Option<Vec<u8>>, IndexError> {
        if kept.is_empty() {
            return Ok(Some(Vec::new()));
        }
        let stored: Vec<SlicePiece<'_>> = (kept.iter())
            .map(|&(index, at)| {
                let Drafted { record, script, .. } = &drafts[index].pieces[at];
                let contig = (starts.get(index)).map_or(0, |starts| starts[record.contig as usize]);
                SlicePiece {
                    member: record.member,
                    start: contig + record.offset,
                    length: record.length,
                    rep_start: (u64::from(record.rep_start) % tile) as u32,
                    rep_length: record.rep_length,
                    reverse: record.reverse,
                    script,
                }
            })
            .collect();
        let mut block = Vec::new();
        encode_block(&encode_slice(&stored, tile_bases), level, &mut block)?;
        Ok(Some(block).filter(|block| block.len() <= cap as usize))
    };
    if let Some(stored) = encode_kept(pieces)? {
        return Ok(Capped {
            stored,
            dropped: Vec::new(),
        });
    }
    let mut order = pieces.to_vec();
    order.sort_unstable_by_key(|&(index, at)| {
        (Reverse(drafts[index].pieces[at].weight()), index, at)
    });
    let encode_drop = |dropped: usize| {
        let mut kept = order[dropped..].to_vec();
        kept.sort_unstable();
        encode_kept(&kept)
    };
    // Fewer pieces give smaller slices: find few drops that fit.
    let (mut low, mut high) = (1, order.len());
    while low < high {
        let middle = (low + high) / 2;
        match encode_drop(middle)?.is_some() {
            true => high = middle,
            false => low = middle + 1,
        }
    }
    let dropped = order[..low].to_vec();
    Ok(Capped {
        stored: encode_drop(low)?.unwrap_or_default(),
        dropped,
    })
}

/// Packs 2-bit certificate flags (0..=3 per row) into 4 rows per byte, unused trailing bits 0.
fn pack_row_certs(raw: &[u8]) -> Vec<u8> {
    let mut out = vec![0u8; raw.len().div_ceil(4)];
    for (r, &bits) in raw.iter().enumerate() {
        out[r / 4] |= (bits & 3) << (2 * (r & 3));
    }
    out
}

/// Final post-prune, post-cap kept piece summary used to derive 2-bit row certificates.
struct KeptSpan {
    start: u64,
    end: u64,
    contig: u32,
    rep_start: u64,
    rep_len: u64,
    reverse: bool,
}

/// Whether two adjacent pieces in the same contig are contiguous in reference coordinates on
/// the same strand (no deletion junction, reference jump, or strand flip).
fn seamless(a: &KeptSpan, b: &KeptSpan) -> bool {
    a.contig == b.contig
        && a.end == b.start
        && a.reverse == b.reverse
        && if !a.reverse {
            a.rep_start + a.rep_len == b.rep_start
        } else {
            b.rep_start + b.rep_len == a.rep_start
        }
}

/// Where the pieces of a member (entry coordinates) do not copy the reference: the bases that
/// they change or insert, and the places between two bases where they skip reference bases.
struct Breaks {
    changed: Vec<Range<u64>>,
    skips: Vec<u64>,
}

impl Breaks {
    fn add(&mut self, piece: &Drafted, start: u64) {
        let mut at = start;
        for edit in piece.script.edits() {
            match edit {
                Edit::Snp { skip, .. } => {
                    at += u64::from(skip) + 1;
                    self.changed.push(at - 1..at);
                }
                Edit::Del { skip, .. } => {
                    at += u64::from(skip);
                    self.skips.push(at);
                }
                Edit::Ins { skip, length, .. } => {
                    at += u64::from(skip) + u64::from(length);
                    self.changed.push(at - u64::from(length)..at);
                }
            }
        }
    }

    fn sort(&mut self) {
        self.changed.sort_unstable_by_key(|range| range.start);
        self.skips.sort_unstable();
    }

    /// Whether a change or skip lies within `row`; a skip at its start is of the row before.
    fn within(&self, row: &Range<u64>) -> bool {
        let changed = self.changed.partition_point(|range| range.end <= row.start);
        let skip = self.skips.partition_point(|&at| at <= row.start);
        (self.changed.get(changed)).is_some_and(|range| range.start < row.end)
            || self.skips.get(skip).is_some_and(|&at| at < row.end)
    }

    fn skips_at(&self, at: u64) -> bool {
        self.skips.binary_search(&at).is_ok()
    }
}

/// For each `INDEX_BASES` member bases, how many reference tiles (of `tile` bases) its kept
/// pieces use, the ascending reference tile ids concatenated across rows, and 2-bit slice-free
/// certificates (`CERT_EXACT`, `CERT_CONT`): a row copies as a whole though its pieces do not.
fn member_tiles(
    pieces: &[Drafted],
    table: &ContigTable,
    tile: u64,
) -> (Vec<u32>, Vec<u32>, Vec<u8>) {
    let mut cells = Vec::with_capacity(2 * pieces.len());
    let mut kept = Vec::with_capacity(pieces.len());
    let mut breaks = Breaks {
        changed: Vec::with_capacity(pieces.iter().map(|piece| piece.script.words()).sum()),
        skips: Vec::new(),
    };
    for piece in pieces.iter().filter(|piece| !piece.literal) {
        let span = piece.entry_span(table);
        if span.is_empty() {
            continue;
        }
        let rep_start = u64::from(piece.record.rep_start);
        let t = (rep_start / tile) as u32;
        let rows = span.start / INDEX_BASES..=(span.end - 1) / INDEX_BASES;
        cells.extend(rows.map(|k| (k, t)));
        breaks.add(piece, span.start);
        if piece.record.rep_length > 0 {
            kept.push(KeptSpan {
                start: span.start,
                end: span.end,
                contig: piece.record.contig,
                rep_start,
                rep_len: u64::from(piece.record.rep_length),
                reverse: piece.record.reverse,
            });
        }
    }
    cells.sort_unstable();
    cells.dedup();
    kept.sort_unstable_by_key(|p| p.start);
    breaks.sort();
    let bases = table.bases();
    let rows = bases.div_ceil(INDEX_BASES) as usize;
    let mut counts = Vec::with_capacity(rows);
    let mut tiles = Vec::with_capacity(cells.len());
    let mut certs = Vec::with_capacity(rows);
    let mut cells = cells.into_iter().peekable();
    let mut idx = 0usize;
    for k in 0..rows as u64 {
        let mark = tiles.len();
        while let Some((_, t)) = cells.next_if(|cell| cell.0 == k) {
            tiles.push(t);
        }
        let row_tiles = &tiles[mark..];
        counts.push(row_tiles.len() as u32);
        let row_start = k * INDEX_BASES;
        let row_end = (row_start + INDEX_BASES).min(bases);
        while idx < kept.len() && kept[idx].end <= row_start {
            idx += 1;
        }
        let mut exact_ok = !row_tiles.is_empty()
            && row_tiles.len() <= LEND_TILES
            && row_tiles.windows(2).all(|w| w[1] == w[0] + 1)
            && !breaks.within(&(row_start..row_end));
        if exact_ok {
            let mut cursor = row_start;
            let mut prev: Option<&KeptSpan> = None;
            for cur in kept[idx..].iter().take_while(|cur| cur.start < row_end) {
                if cur.start > cursor
                    || (prev.is_some() && cur.start != cursor)
                    || prev.is_some_and(|p| p.contig == cur.contig && !seamless(p, cur))
                {
                    break;
                }
                cursor = cur.end.min(row_end);
                prev = Some(cur);
            }
            exact_ok = cursor == row_end;
        }
        let cont_ok = if k == 0 {
            false
        } else if table
            .contig_at(row_start)
            .is_some_and(|(_, r)| r.start == row_start)
        {
            true
        } else if let Some(right) = kept.get(idx) {
            !breaks.skips_at(row_start)
                && (right.start < row_start
                    || (right.start == row_start && idx > 0 && seamless(&kept[idx - 1], right)))
        } else {
            false
        };
        let mut bits = 0u8;
        if exact_ok {
            bits |= CERT_EXACT;
        }
        if cont_ok {
            bits |= CERT_CONT;
        }
        certs.push(bits);
    }
    (counts, tiles, certs)
}

/// The parts of `0..bases` that no mapped span covers, ascending.
fn literal_spans(mut mapped: Vec<Range<u64>>, bases: u64) -> Vec<(u64, u64)> {
    mapped.sort_unstable_by_key(|span| span.start);
    let mut spans = Vec::new();
    let mut at = 0u64;
    for span in mapped {
        if span.start > at {
            spans.push((at, span.start - at));
        }
        at = at.max(span.end);
    }
    if bases > at {
        spans.push((at, bases - at));
    }
    spans
}

/// Whether `script` makes codes `made` of oriented reference codes `oriented`, as `rebuild` would.
fn makes(oriented: &[u8], script: &Script, made: &[u8]) -> bool {
    let (mut from, mut to) = (oriented, made);
    for edit in script.edits() {
        let (Edit::Snp { skip, .. } | Edit::Del { skip, .. } | Edit::Ins { skip, .. }) = edit;
        let skip = skip as usize;
        let parts = from.split_at_checked(skip).zip(to.split_at_checked(skip));
        let Some(((_, rest), (_, left))) = parts.filter(|((a, _), (b, _))| a == b) else {
            return false;
        };
        (from, to) = (rest, left);
        let next = match edit {
            Edit::Snp { xor, .. } => (from.split_first().zip(to.split_first()))
                .filter(|((a, _), (b, _))| **a ^ xor == **b)
                .map(|((_, rest), (_, left))| (rest, left)),
            Edit::Del { length, .. } => from.get(length as usize..).map(|rest| (rest, to)),
            Edit::Ins { length, packed, .. } => (to.split_at_checked(length as usize))
                .filter(|(own, _)| *own == unpack_codes(packed, own.len()))
                .map(|(_, left)| (from, left)),
        };
        let Some(next) = next else {
            return false;
        };
        (from, to) = next;
    }
    from == to
}

/// Rebuilds member codes from oriented reference codes and a piece script.
fn rebuild(oriented: &[u8], script: &Script, out: &mut Vec<u8>) -> Result<(), IndexError> {
    out.clear();
    let mut at = 0usize;
    let take = |at: usize, skip: u32| {
        let end = at
            .checked_add(skip as usize)
            .filter(|&end| end <= oriented.len());
        end.ok_or_else(layout_wrong)
    };
    for edit in script.edits() {
        match edit {
            Edit::Snp { skip, xor } => {
                let end = take(at, skip)?;
                out.extend_from_slice(&oriented[at..end]);
                if end >= oriented.len() {
                    return Err(layout_wrong());
                }
                out.push(oriented[end] ^ xor);
                at = end + 1;
            }
            Edit::Del { skip, length } => {
                let end = take(at, skip)?;
                out.extend_from_slice(&oriented[at..end]);
                at = take(end, length)?;
            }
            Edit::Ins {
                skip,
                length,
                packed,
            } => {
                let end = take(at, skip)?;
                out.extend_from_slice(&oriented[at..end]);
                out.extend_from_slice(&unpack_codes(packed, length as usize));
                at = end;
            }
        }
    }
    out.extend_from_slice(&oriented[at..]);
    Ok(())
}

/// Sorts ranges, drops empty ones and joins those that touch or overlap.
fn join_ranges(mut ranges: Vec<Range<u64>>) -> Vec<Range<u64>> {
    ranges.sort_unstable_by_key(|range| range.start);
    let mut joined: Vec<Range<u64>> = Vec::with_capacity(ranges.len());
    for range in ranges.into_iter().filter(|range| !range.is_empty()) {
        match joined.last_mut() {
            Some(last) if last.end >= range.start => last.end = last.end.max(range.end),
            _ => joined.push(range),
        }
    }
    joined
}

/// Rebuilds one drafted piece's member codes from `reference.forward` and its script.
fn rebuild_piece(reference: &Reference, piece: &Drafted) -> Result<Vec<u8>, IndexError> {
    rebuild_from(&reference.forward, piece)
}

/// Rebuilds one drafted piece's member codes from forward reference codes and its script.
fn rebuild_from(forward: &[u8], piece: &Drafted) -> Result<Vec<u8>, IndexError> {
    let start = piece.record.rep_start as usize;
    let end = start + piece.record.rep_length as usize;
    let raw = forward.get(start..end).ok_or_else(layout_wrong)?;
    let mut out = Vec::with_capacity(piece.record.length as usize);
    if !piece.record.reverse {
        rebuild(raw, &piece.script, &mut out)?;
    } else {
        let rev: Vec<u8> = raw.iter().rev().map(|&c| 3 - c).collect();
        rebuild(&rev, &piece.script, &mut out)?;
    }
    Ok(out)
}

/// Builds the metadata, contig table, and 1-byte base codes of `contigs` in one linear pass.
fn describe_codes(
    form: Form,
    contigs: EntryContigs<'_>,
) -> Result<(Shape, ContigTable, Vec<u8>), IndexError> {
    match form {
        Form::Slots => {
            let codes = codes_of(contigs);
            let bases = codes.len() as u64;
            Ok((
                Shape::Slot(bases),
                ContigTable::new([bases], Vec::new()),
                codes,
            ))
        }
        Form::Contigs => {
            let (meta, chunks, table, codes) = pack_meta_codes(contigs, true)?;
            Ok((Shape::Contigs(meta, chunks), table, codes))
        }
    }
}

/// Encodes `table` and `names` into cluster metadata without rescanning base bytes.
fn pack_raw_meta(
    table: &ContigTable,
    names: &[Vec<u8>],
) -> Result<(ContigMeta, Vec<Vec<u8>>), IndexError> {
    let mut name_chunks = Vec::with_capacity(names.len().div_ceil(NAME_CHUNK));
    let mut chunk_buf = Vec::new();
    let mut in_chunk = 0usize;
    for name in names {
        if name.is_empty() || name.iter().any(u8::is_ascii_whitespace) {
            return Err(IndexError::Input(format!(
                "contig name {:?} is empty or holds white space",
                String::from_utf8_lossy(name)
            )));
        }
        chunk_buf.extend_from_slice(name);
        chunk_buf.push(b'\n');
        in_chunk += 1;
        if in_chunk == NAME_CHUNK {
            let mut stored = Vec::new();
            encode_block(&chunk_buf, ENTRY_LEVEL, &mut stored)?;
            name_chunks.push(stored);
            chunk_buf.clear();
            in_chunk = 0;
        }
    }
    if in_chunk > 0 {
        let mut stored = Vec::new();
        encode_block(&chunk_buf, ENTRY_LEVEL, &mut stored)?;
        name_chunks.push(stored);
    }
    let mut encoded = Vec::new();
    let runs_offset = table.encode(&mut encoded);
    let meta = ContigMeta {
        table: encoded,
        runs_offset,
        input_order: Vec::new(),
    };
    Ok((meta, name_chunks))
}

/// The stored contig table and chunked zstd names of one whole entry, built without 2-bit packing.
fn pack_meta(
    contigs: EntryContigs<'_>,
) -> Result<(ContigMeta, Vec<Vec<u8>>, ContigTable), IndexError> {
    let (meta, chunks, table, _) = pack_meta_codes(contigs, false)?;
    Ok((meta, chunks, table))
}

type PackedMeta = (ContigMeta, Vec<Vec<u8>>, ContigTable, Vec<u8>);

fn pack_meta_codes(contigs: EntryContigs<'_>, keep_codes: bool) -> Result<PackedMeta, IndexError> {
    let total_bases: usize = contigs.iter().map(|(_, b)| b.len()).sum();
    let mut name_chunks = Vec::with_capacity(contigs.len().div_ceil(NAME_CHUNK));
    let mut chunk_buf = Vec::new();
    let mut in_chunk = 0usize;
    let mut lengths = Vec::with_capacity(contigs.len());
    let mut runs: Vec<Run> = Vec::new();
    let mut codes = if keep_codes {
        Vec::with_capacity(total_bases)
    } else {
        Vec::new()
    };
    let mut pos = 0u64;
    for &(name, bases) in contigs {
        if name.is_empty() || name.iter().any(u8::is_ascii_whitespace) {
            return Err(IndexError::Input(format!(
                "contig name {:?} is empty or holds white space",
                String::from_utf8_lossy(name)
            )));
        }
        chunk_buf.extend_from_slice(name);
        chunk_buf.push(b'\n');
        in_chunk += 1;
        if in_chunk == NAME_CHUNK {
            let mut stored = Vec::new();
            encode_block(&chunk_buf, ENTRY_LEVEL, &mut stored)?;
            name_chunks.push(stored);
            chunk_buf.clear();
            in_chunk = 0;
        }
        lengths.push(bases.len() as u64);
        if keep_codes {
            let dst_start = codes.len();
            codes.resize(dst_start + bases.len(), 0);
            let dst = &mut codes[dst_start..];
            let mut i = 0usize;
            while i + 8 <= bases.len() {
                let c0 = CODE_LUT[bases[i] as usize];
                let c1 = CODE_LUT[bases[i + 1] as usize];
                let c2 = CODE_LUT[bases[i + 2] as usize];
                let c3 = CODE_LUT[bases[i + 3] as usize];
                let c4 = CODE_LUT[bases[i + 4] as usize];
                let c5 = CODE_LUT[bases[i + 5] as usize];
                let c6 = CODE_LUT[bases[i + 6] as usize];
                let c7 = CODE_LUT[bases[i + 7] as usize];
                if (c0 | c1 | c2 | c3 | c4 | c5 | c6 | c7) < 4 {
                    dst[i] = c0;
                    dst[i + 1] = c1;
                    dst[i + 2] = c2;
                    dst[i + 3] = c3;
                    dst[i + 4] = c4;
                    dst[i + 5] = c5;
                    dst[i + 6] = c6;
                    dst[i + 7] = c7;
                } else {
                    for k in 0..8 {
                        let byte = bases[i + k];
                        let code = CODE_LUT[byte as usize];
                        if code < 4 {
                            dst[i + k] = code;
                        } else {
                            push_run(&mut runs, pos + k as u64, byte);
                        }
                    }
                }
                i += 8;
                pos += 8;
            }
            while i < bases.len() {
                let byte = bases[i];
                let code = CODE_LUT[byte as usize];
                if code < 4 {
                    dst[i] = code;
                } else {
                    push_run(&mut runs, pos, byte);
                }
                i += 1;
                pos += 1;
            }
        } else {
            let mut i = 0usize;
            while i + 8 <= bases.len() {
                let acc = CODE_LUT[bases[i] as usize]
                    | CODE_LUT[bases[i + 1] as usize]
                    | CODE_LUT[bases[i + 2] as usize]
                    | CODE_LUT[bases[i + 3] as usize]
                    | CODE_LUT[bases[i + 4] as usize]
                    | CODE_LUT[bases[i + 5] as usize]
                    | CODE_LUT[bases[i + 6] as usize]
                    | CODE_LUT[bases[i + 7] as usize];
                if acc >= 4 {
                    for k in 0..8 {
                        let byte = bases[i + k];
                        if CODE_LUT[byte as usize] >= 4 {
                            push_run(&mut runs, pos + k as u64, byte);
                        }
                    }
                }
                i += 8;
                pos += 8;
            }
            while i < bases.len() {
                let byte = bases[i];
                if CODE_LUT[byte as usize] >= 4 {
                    push_run(&mut runs, pos, byte);
                }
                i += 1;
                pos += 1;
            }
        }
    }
    if in_chunk > 0 {
        let mut stored = Vec::new();
        encode_block(&chunk_buf, ENTRY_LEVEL, &mut stored)?;
        name_chunks.push(stored);
    }
    let contig_table = ContigTable::new(lengths, runs);
    let mut table = Vec::new();
    let runs_offset = contig_table.encode(&mut table);
    let meta = ContigMeta {
        table,
        runs_offset,
        input_order: Vec::new(),
    };
    Ok((meta, name_chunks, contig_table, codes))
}

/// Decodes one trailing 64-contig name chunk and copies requested names in a single SWAR scan.
fn extract_chunk_names(
    stored: &[u8],
    expected: usize,
    base: usize,
    wanted: &[u32],
    order: &[usize],
    out: &mut [Vec<u8>],
) -> Result<(), IndexError> {
    let wrong = || IndexError::format("cluster sequence names");
    let lines = decode_block(stored, BLOCK_LIMIT).map_err(|_| wrong())?;
    if lines.is_empty() || *lines.last().unwrap_or(&0) != b'\n' {
        return Err(wrong());
    }
    let mut pos = 0usize;
    let mut next_ord = 0usize;
    let mut count = 0usize;
    while pos < lines.len() {
        let nl = find_nl(&lines[pos..]).ok_or_else(wrong)?;
        let contig = base + count;
        while next_ord < order.len() && wanted[order[next_ord]] as usize == contig {
            out[order[next_ord]] = lines[pos..pos + nl].to_vec();
            next_ord += 1;
        }
        pos += nl + 1;
        count += 1;
    }
    if count != expected || next_ord != order.len() {
        return Err(wrong());
    }
    Ok(())
}

/// Returns the byte offset of the first `b'\n'` in `bytes` using 8-byte SWAR scanning.
#[inline]
fn find_nl(bytes: &[u8]) -> Option<usize> {
    const NL_MASK: u64 = 0x0A0A_0A0A_0A0A_0A0A;
    const LO_MASK: u64 = 0x0101_0101_0101_0101;
    const HI_MASK: u64 = 0x8080_8080_8080_8080;
    let mut pos = 0usize;
    while pos + 8 <= bytes.len() {
        let word = u64::from_ne_bytes(bytes[pos..pos + 8].try_into().unwrap());
        let x = word ^ NL_MASK;
        let hit = x.wrapping_sub(LO_MASK) & !x & HI_MASK;
        if hit != 0 {
            #[cfg(target_endian = "little")]
            return Some(pos + (hit.trailing_zeros() / 8) as usize);
            #[cfg(target_endian = "big")]
            return Some(pos + (hit.leading_zeros() / 8) as usize);
        }
        pos += 8;
    }
    bytes[pos..]
        .iter()
        .position(|&b| b == b'\n')
        .map(|i| pos + i)
}

/// Unpacks a little-endian bitset of `bits` flags into `u64` words, rejecting non-zero tail bits.
fn unpack_bits(bytes: &[u8], bits: usize) -> Result<Box<[u64]>, IndexError> {
    if !bits.is_multiple_of(8) {
        let used = bits % 8;
        if bytes.last().is_some_and(|&b| (b >> used) != 0) {
            return Err(layout_wrong());
        }
    }
    let mut words = vec![0u64; bits.div_ceil(64)];
    for (i, chunk) in bytes.chunks(8).enumerate() {
        let mut raw = [0u8; 8];
        raw[..chunk.len()].copy_from_slice(chunk);
        words[i] = u64::from_le_bytes(raw);
    }
    Ok(words.into_boxed_slice())
}

/// Lookup table mapping ASCII DNA bases to 0..3 and any ambiguity byte to 4.
const CODE_LUT: [u8; 256] = {
    let mut table = [4u8; 256];
    table[b'A' as usize] = 0;
    table[b'a' as usize] = 0;
    table[b'C' as usize] = 1;
    table[b'c' as usize] = 1;
    table[b'G' as usize] = 2;
    table[b'g' as usize] = 2;
    table[b'T' as usize] = 3;
    table[b't' as usize] = 3;
    table
};

#[inline]
fn push_run(runs: &mut Vec<Run>, pos: u64, byte: u8) {
    let upper = byte.to_ascii_uppercase();
    if let Some(run) = runs.last_mut()
        && run.byte == upper
        && run.start + u64::from(run.length) == pos
        && run.length < u32::MAX
    {
        run.length += 1;
    } else {
        runs.push(Run {
            start: pos,
            length: 1,
            byte: upper,
        });
    }
}

fn fill_base_codes(bases: &[u8], out: &mut Vec<u8>) {
    out.clear();
    out.resize(bases.len(), 0);
    for (dst, &byte) in out.iter_mut().zip(bases) {
        let code = CODE_LUT[byte as usize];
        *dst = if code < 4 { code } else { 0 };
    }
}

fn bytes_to_codes(bases: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    fill_base_codes(bases, &mut out);
    out
}

/// Per-base codes (A for bytes other than A, C, G, T) of all contigs.
fn codes_of(contigs: EntryContigs<'_>) -> Vec<u8> {
    let total: usize = contigs.iter().map(|(_, b)| b.len()).sum();
    let mut out = vec![0u8; total];
    let mut at = 0usize;
    for &(_, bases) in contigs {
        for &byte in bases {
            let code = CODE_LUT[byte as usize];
            out[at] = if code < 4 { code } else { 0 };
            at += 1;
        }
    }
    out
}

/// The first `bases` codes of packed bytes.
fn unpack_codes(packed: &[u8], bases: usize) -> Vec<u8> {
    let mut codes = Vec::with_capacity(bases);
    for &byte in packed {
        for at in 0..4 {
            if codes.len() < bases {
                codes.push((byte >> (2 * at)) & 3);
            }
        }
    }
    codes
}

/// Whether tile `idx` already passed its CRC-32 check on this open cluster.
fn is_verified(bits: &[AtomicU64], idx: usize) -> bool {
    bits.get(idx / 64)
        .is_some_and(|word| (word.load(Ordering::Relaxed) >> (idx & 63)) & 1 != 0)
}

/// Records that tile `idx` passed its CRC-32 check on this open cluster.
fn mark_verified(bits: &[AtomicU64], idx: usize) {
    if let Some(word) = bits.get(idx / 64) {
        word.fetch_or(1u64 << (idx & 63), Ordering::Relaxed);
    }
}

/// Bytes that the buffer of a vector takes, its spare room included.
fn capacity_bytes<T>(items: &Vec<T>) -> usize {
    items.capacity() * size_of::<T>()
}

/// Whether `order` is empty or names each of `count` contigs exactly once.
fn permutes(order: &[u32], count: usize) -> bool {
    if order.is_empty() {
        return true;
    }
    let mut seen = vec![false; count];
    for &at in order {
        match seen.get_mut(at as usize) {
            Some(slot) if !*slot => *slot = true,
            _ => return false,
        }
    }
    order.len() == count
}

fn layout_error(_: postcard::Error) -> IndexError {
    layout_wrong()
}

fn layout_wrong() -> IndexError {
    IndexError::format("cluster sequence layout")
}

fn coverage_wrong() -> IndexError {
    IndexError::format("cluster sequence coverage")
}

fn slices_wrong() -> IndexError {
    IndexError::format("cluster sequence slices")
}

#[cfg(test)]
#[path = "delta_tests.rs"]
pub(crate) mod tests;
