//! Split-tile reference-delta sequences of one cluster or slot pack: a shared reference, edit
//! slices per tile and member group in a sparse directory, and short literals.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::IndexError;
use super::contig_table::{CONTIG_BLOCK, ContigTable, Run};
use super::packed::{
    BLOCK_RAW, CleanPackedView, DELTA_SAVING, MarkovModel, ModelBank, decode_block,
    decode_tile_models, encode_block, encode_tile_bank, pack_codes, packed_blocks,
    raw_tile_payload, unpack_2bit_slice, unpack_blocks, uses_model, zstd_compress, zstd_decompress,
};
use crate::FastMap;
use crate::seeds::Seeder;
#[cfg(test)]
use crate::seeds::{Kmer, SeedScratch, base_code};
use crate::storage::{ReadAt, ReadCost, lock};
use hashbrown::hash_map::Entry;
use integer_encoding::VarInt;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::cell::RefCell;
use std::cmp::Reverse;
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
/// Leading byte inside the decoded metadata block distinguishing whole-entry clusters from slot packs.
const HEAD_CONTIGS: u8 = 0;
const HEAD_SLOTS: u8 = 1;
/// Non-representative slots stored per lazy `SlotPage` block in a slot pack.
const SLOT_PAGE: usize = 256;
/// Per-row 2-bit slice-free certificate flags inside `TileIndex::certs`.
const CERT_EXACT: u8 = 1;
const CERT_CONT: u8 = 2;

#[cfg(test)]
thread_local! {
    static SKIP_MMAP: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

thread_local! {
    static IO_SCRATCH: RefCell<Vec<u8>> = const { RefCell::new(Vec::new()) };
}

/// Whether `source` may serve bytes via `with_mapped` instead of `pread` scratch buffers.
fn use_mmap(source: &dyn ReadAt) -> bool {
    #[cfg(test)]
    let allow = !SKIP_MMAP.with(std::cell::Cell::get);
    #[cfg(not(test))]
    let allow = true;
    allow && source.read_cost() == ReadCost::Local
}
/// Mapped pieces shorter than this are literal: their record costs about as much as the bases.
const MIN_PIECE: u64 = 48;
/// Higher piece floor for slot packs where directory, tile-index and slice records outweigh short copies.
const MIN_SLOT_PIECE: u64 = 80;
/// Most member or representative bases between two anchors that one segment bridges.
const MAX_GAP: u64 = 2_048;
/// Most diagonal shift (one indel) between two anchors that one segment bridges.
const MAX_SHIFT: u64 = 256;
/// Score drop that ends an ungapped extension, at +1 per match and -3 per mismatch.
const X_DROP: i64 = 30;
const MISMATCH: i64 = 3;
/// Upper bound of a decoded directory or slice; stored blocks above it are damaged.
const BLOCK_LIMIT: usize = 1 << 30;
/// Piece flags: the member reads the reference on the reverse strand; the piece starts at its
/// contig start; it ends at its contig end.
const REVERSE: u8 = 1;
const LEFT_EDGE: u8 = 2;
const RIGHT_EDGE: u8 = 4;
/// All piece flags this version knows; a stored piece with another bit is damage.
const FLAGS: u8 = REVERSE | LEFT_EDGE | RIGHT_EDGE;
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
/// Most contiguous reference tiles lent at once in a zero-copy borrowed view.
const LEND_TILES: usize = 4;
/// Temporary per-entry decoded literal tiles `(cluster_id, tile_index)` populated by network batch
/// prefetch so one-shot CephFS reads avoid serial RPCs without polluting `DecodedCache::tiles`.
pub(crate) type LitTiles = FastMap<(u64, usize), Arc<[u8]>>;
/// Maximum RAM spent stashing unmapped literal codes across Pass A to skip Pass B disk rereads.
pub(crate) const STASH_CAP: usize = 64 << 20;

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
    /// Maps long unmapped member stretches onto copies of repeated seeds where that stores
    /// fewer bytes. Whole-entry clusters keep it off; packs of small entries turn it on.
    pub repeat_rescue: bool,
}

impl Default for DeltaOptions {
    fn default() -> Self {
        Self {
            tile_bases: 32_768,
            group: 24,
            slice_cap: 24 << 10,
            min_novel: 256,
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
    /// Header and directory block.
    pub directory_bytes: u64,
    /// Trailing name-chunk blocks (whole-entry clusters) or slot-page blocks (slot packs).
    pub aux_bytes: u64,
    pub rep_bytes: u64,
    pub slice_bytes: u64,
    pub literal_bytes: u64,
    /// Mapped member pieces, and those that copy the reference without edits.
    pub pieces: u64,
    pub exact_pieces: u64,
    /// Member bases stored as literal tiles.
    pub literal_bases: u64,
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
        self.novel_bases += other.novel_bases;
        self.tiles += other.tiles;
        self.slices += other.slices;
    }
}

/// Encodes a cluster: the representative `rep` (entry 0) opens the shared reference, and each of
/// `members` (entry 1 on) is stored as edit pieces against it. Member stretches that map nowhere
/// join the reference for later members. Every piece is rebuilt and compared before it is kept.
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
        .ok_or_else(layout_wrong)
}

/// Encodes a slot pack, aborting early before slicing and tile coding when the post-prune
/// lower bound on packed bytes already exceeds `max_bytes`.
pub(crate) fn encode_slots_guarded<S: Slots + ?Sized>(
    rep: &[u8],
    slots: &S,
    seeder: &Seeder,
    options: &DeltaOptions,
    stash_left: Option<&AtomicUsize>,
    leader_count: usize,
    max_bytes: Option<u64>,
) -> Result<Option<EncodedCluster>, IndexError> {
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
        max_bytes,
    )
}

/// Encodes the entries of either form into one file: the header, the directory block, then the
/// reference tiles each followed by its nonempty slices, then the literal tiles of each entry.
#[allow(clippy::too_many_arguments)]
fn encode<M: Members + ?Sized>(
    rep: RepInput<'_>,
    members: &M,
    seeder: &Seeder,
    options: &DeltaOptions,
    form: Form,
    stash_budget: Option<&AtomicUsize>,
    leader_count: usize,
    max_bytes: Option<u64>,
) -> Result<Option<EncodedCluster>, IndexError> {
    options.validate()?;
    let cut = delta_cut(seeder, form);
    let (mut rep_shape, mut reference) = match rep {
        RepInput::Ascii(contigs) => {
            let (shape, _) = form.describe(contigs)?;
            let reference = Reference::new_with_cut(contigs, seeder, cut, options.repeat_rescue)?;
            (shape, reference)
        }
        RepInput::Raw(raw) => {
            let (meta, chunks) = pack_raw_meta(&raw.table, &raw.names)?;
            let reference = Reference::from_raw(raw, seeder, cut, options.repeat_rescue)?;
            (Shape::Contigs(meta, chunks), reference)
        }
        RepInput::SlotCodes(codes) => {
            let reference = Reference::from_codes(codes, seeder, cut, options.repeat_rescue)?;
            (Shape::Slot(codes.len() as u64), reference)
        }
    };
    rep_shape.set_order(members.rep_order());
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
            let shape = Shape::Slot(len);
            let table = ContigTable::new([len], Vec::new());
            let pieces = if len >= least {
                let start = reference.append(&codes, &seeds)?;
                let mut pieces = exact_pieces(start, 0..len, tile, true, min_piece);
                for piece in &mut pieces {
                    piece.place(member, 0, 0, len);
                }
                pieces
            } else {
                Vec::new()
            };
            drafts.push(Draft {
                member,
                placement: Placement::default(),
                shape,
                table,
                pieces,
                pending: Vec::new(),
                stashed: None,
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
    prune_lone(&mut drafts, &mut reference, rep_bases, tile, min_piece);
    // Free mapping hash tables immediately before slice and tile encoding to cut peak build RAM.
    (reference.reverse, reference.reverse_at) = (Vec::new(), 0);
    let _ = std::mem::take(&mut reference.seeds);
    reference.copies = None;
    if let Some(cap) = max_bytes {
        let mut mapped_bases = 0u64;
        let mut piece_count = 0u64;
        for draft in &drafts {
            for piece in &draft.pieces {
                if !piece.literal {
                    mapped_bases += u64::from(piece.record.length);
                    piece_count += 1;
                }
            }
        }
        let lit_bases = members.bases().saturating_sub(mapped_bases);
        let floor = (reference.length() + lit_bases).div_ceil(4) * 74 / 100 + piece_count * 6;
        if floor > cap {
            for draft in &mut drafts {
                if let Some(stashed) = draft.stashed.take() {
                    let held: usize = stashed.iter().map(|(_, b)| b.len()).sum();
                    stash_left.fetch_add(held, Ordering::Relaxed);
                }
            }
            return Ok(None);
        }
    }
    let slot_pack = form == Form::Slots;
    let slices = slice_drafts(&mut drafts, &reference, tile, options, slot_pack)?;
    let collected = (drafts.par_iter_mut().enumerate())
        .map(|(at, draft)| {
            if let Some(stashed) = &draft.stashed {
                let held: usize = stashed.iter().map(|(_, b)| b.len()).sum();
                stash_left.fetch_add(held, Ordering::Relaxed);
                Ok(draft.take_stashed(tile))
            } else if form == Form::Contigs
                && let Some(res) =
                    members.with_codes(at, |raw| Ok(draft.take_raw_codes(&raw.codes, tile)))?
            {
                Ok(res)
            } else {
                members.with_member(at, |contigs| {
                    if raw_slots {
                        let codes = contigs.first().map_or(&[][..], |&(_, b)| b);
                        Ok(draft.take_raw_codes(codes, tile))
                    } else {
                        Ok(draft.take_codes(contigs, tile))
                    }
                })
            }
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
    }
    let bank = train_pack_bank(&reference.forward, &pooled_lit, tile as usize);
    let rep_blocks = (reference.forward.par_chunks(tile as usize))
        .map(|codes| {
            let mut block = Vec::new();
            encode_tile_bank(codes, bank.as_ref(), DELTA_SAVING, &mut block).map(|()| block)
        })
        .collect::<Result<Vec<_>, _>>()?;
    let lit_blocks = (pooled_lit.par_chunks(tile as usize))
        .map(|codes| {
            let mut block = Vec::new();
            encode_tile_bank(codes, bank.as_ref(), DELTA_SAVING, &mut block).map(|()| block)
        })
        .collect::<Result<Vec<_>, _>>()?;
    stats.tiles = rep_blocks.len() as u64;
    let used_model = rep_blocks.iter().chain(&lit_blocks).any(|b| uses_model(b));
    let markov_model = match (used_model, &bank) {
        (true, Some(bank)) => bank.to_bytes(),
        _ => Vec::new(),
    };
    if form == Form::Slots {
        return finish_slots(
            tile,
            options.group,
            reference.length(),
            rep_bases,
            lit_total as u64,
            &rep_blocks,
            &slices,
            &lit_blocks,
            &markov_model,
            &drafts,
            stats,
        )
        .map(Some);
    }
    let mut rep_tiles = Vec::with_capacity(rep_blocks.len());
    let mut raw_rep_bits = vec![0u8; rep_blocks.len().div_ceil(8)];
    let mut listed = Vec::with_capacity(slices.len());
    let mut stored = slices.iter().peekable();
    for (t, block) in rep_blocks.iter().enumerate() {
        if block.len() >= 5 && block[block.len() - 5] == BLOCK_RAW {
            raw_rep_bits[t / 8] |= 1 << (t & 7);
        }
        rep_tiles.push(block.len() as u32);
        stats.rep_bytes += block.len() as u64;
        while let Some(slice) = stored.next_if(|slice| slice.tile == t) {
            stats.slice_bytes += slice.stored.len() as u64;
            listed.push((t, slice.group, slice.stored.len() as u32));
        }
    }
    let mut literal_tiles = Vec::with_capacity(lit_blocks.len());
    for block in &lit_blocks {
        literal_tiles.push(block.len() as u32);
        stats.literal_bytes += block.len() as u64;
    }
    let groups = count.div_ceil(options.group as usize);
    let (slice_counts, slice_groups, slice_bytes) = slice_lists(&listed, rep_tiles.len(), groups);
    let mut shapes = Shapes::new(form);
    let mut name_chunks = Vec::new();
    let mut name_blocks = Vec::new();
    let mut push_shape = |shape: Shape| -> Result<(), IndexError> {
        let (shape, chunks) = shape.split_names();
        for chunk in chunks {
            name_chunks.push(chunk.len() as u32);
            stats.aux_bytes += chunk.len() as u64;
            name_blocks.push(chunk);
        }
        shapes.push(shape)
    };
    push_shape(rep_shape)?;
    let mut row_counts = Vec::new();
    let mut tile_steps = Vec::new();
    let mut raw_certs = Vec::new();
    let mut lit_counts = Vec::with_capacity(drafts.len());
    let mut lit_lens = Vec::new();
    let mut lit_pos = Vec::new();
    let mut last_first = 0u32;
    for (at, mut draft) in drafts.into_iter().enumerate() {
        let entry_len = draft.table.bases();
        draft.shape.set_order(members.member_order(at));
        push_shape(draft.shape)?;
        let mut cursor = 0usize;
        for count in draft.placement.row_counts {
            row_counts.push(count);
            let row = &draft.placement.row_tiles[cursor..cursor + count as usize];
            cursor += count as usize;
            if let Some((&first, rest)) = row.split_first() {
                tile_steps.push(zigzag(i64::from(first) - i64::from(last_first)) as u32);
                last_first = first;
                let mut prev = first;
                for &t in rest {
                    tile_steps.push(t - prev);
                    prev = t;
                }
            }
        }
        raw_certs.extend_from_slice(&draft.placement.row_certs);
        lit_counts.push(draft.placement.literals.len() as u32);
        let mut prev_end = 0u64;
        for (start, len) in draft.placement.literals {
            lit_lens.push(len);
            let pos = if start == 0 {
                0
            } else if start + len == entry_len {
                1
            } else {
                2 + (start - prev_end)
            };
            lit_pos.push(pos);
            prev_end = start + len;
        }
    }
    let directory = Directory {
        tile_bases: tile as u32,
        group: options.group,
        reference: reference.length(),
        rep_tiles,
        raw_rep_bits,
        slice_counts,
        slice_groups,
        slice_bytes,
        literal_tiles,
        name_chunks,
        markov_model,
        shapes,
        row_counts,
        tile_steps,
        row_certs: pack_row_certs(&raw_certs),
        lit_counts,
        lit_lens,
        lit_pos,
    };
    let mut encoded = vec![HEAD_CONTIGS];
    postcard::to_io(&directory, &mut encoded).map_err(layout_error)?;
    let mut meta_block = Vec::new();
    encode_block(&encoded, &mut meta_block)?;
    let stored = meta_block.len() as u64;
    let body_bytes =
        (stats.rep_bytes + stats.slice_bytes + stats.literal_bytes + stats.aux_bytes) as usize;
    let mut bytes = Vec::with_capacity(HEADER_BYTES as usize + meta_block.len() + body_bytes);
    bytes.extend_from_slice(&MAGIC);
    bytes.extend_from_slice(&VERSION.to_le_bytes());
    bytes.extend_from_slice(&stored.to_le_bytes());
    bytes.extend_from_slice(&[0; 4]);
    bytes.extend_from_slice(&meta_block);
    stats.directory_bytes = bytes.len() as u64;
    let mut slice_iter = slices.iter().peekable();
    for (t, block) in rep_blocks.iter().enumerate() {
        bytes.extend_from_slice(block);
        while let Some(slice) = slice_iter.next_if(|slice| slice.tile == t) {
            bytes.extend_from_slice(&slice.stored);
        }
    }
    for block in &lit_blocks {
        bytes.extend_from_slice(block);
    }
    for chunk in &name_blocks {
        bytes.extend_from_slice(chunk);
    }
    Ok(Some(EncodedCluster { bytes, stats }))
}

/// Serializes a `Form::Slots` pack as a tiny `PackHeader` plus lazy 256-slot `SlotPage` blocks,
/// followed by interleaved reference tiles/slices and pooled literal tiles in a single pass.
#[allow(clippy::too_many_arguments)]
fn finish_slots(
    tile: u64,
    group: u32,
    reference: u64,
    rep_bases: u64,
    lit_total: u64,
    rep_blocks: &[Vec<u8>],
    slices: &[StoredSlice],
    lit_blocks: &[Vec<u8>],
    markov_model: &[u8],
    drafts: &[Draft],
    mut stats: ClusterStats,
) -> Result<EncodedCluster, IndexError> {
    let mut rep_tiles = Vec::with_capacity(rep_blocks.len());
    let mut rep_slice_bytes = vec![0u32; rep_blocks.len()];
    let mut raw_rep_bits = vec![0u8; rep_blocks.len().div_ceil(8)];
    let mut slice_locs = Vec::with_capacity(slices.len());
    let mut rel_at = 0u64;
    let mut stored = slices.iter().peekable();
    for (t, block) in rep_blocks.iter().enumerate() {
        if block.len() >= 5 && block[block.len() - 5] == BLOCK_RAW {
            raw_rep_bits[t / 8] |= 1 << (t & 7);
        }
        let b_len = u32::try_from(block.len()).map_err(|_| layout_wrong())?;
        rep_tiles.push(b_len);
        stats.rep_bytes += u64::from(b_len);
        rel_at += u64::from(b_len);
        let mut s_total = 0u32;
        while let Some(slice) = stored.next_if(|slice| slice.tile == t) {
            let s_len = u32::try_from(slice.stored.len()).map_err(|_| layout_wrong())?;
            slice_locs.push((t as u32, slice.group as u32, rel_at, s_len));
            stats.slice_bytes += u64::from(s_len);
            s_total = s_total.checked_add(s_len).ok_or_else(layout_wrong)?;
            rel_at += u64::from(s_len);
        }
        rep_slice_bytes[t] = s_total;
    }
    let mut literal_tiles = Vec::with_capacity(lit_blocks.len());
    for block in lit_blocks {
        let len = u32::try_from(block.len()).map_err(|_| layout_wrong())?;
        literal_tiles.push(len);
        stats.literal_bytes += u64::from(len);
    }
    let pages = drafts.len().div_ceil(SLOT_PAGE);
    let grp = group as usize;
    let mut page_slices: Vec<Vec<(u32, u32, u64, u32)>> = vec![Vec::new(); pages];
    for &(t, g, rel_off, s_len) in &slice_locs {
        let g_first = g as usize * grp;
        let g_end = (g_first + grp).min(drafts.len());
        if g_first < g_end {
            let p_lo = g_first / SLOT_PAGE;
            let p_hi = (g_end - 1) / SLOT_PAGE;
            for bucket in &mut page_slices[p_lo..=p_hi] {
                bucket.push((t, g, rel_off, s_len));
            }
        }
    }
    let mut page_pools = Vec::with_capacity(pages);
    let mut pool_acc = 0u64;
    for chunk in drafts.chunks(SLOT_PAGE) {
        page_pools.push(pool_acc);
        for draft in chunk {
            for &(_, len) in &draft.placement.literals {
                pool_acc += len;
            }
        }
    }
    let page_blocks: Vec<Vec<u8>> = (0..pages)
        .into_par_iter()
        .map(|p| {
            let first = p * SLOT_PAGE;
            let end = (first + SLOT_PAGE).min(drafts.len());
            let g_lo = first / grp;
            let g_hi = (end - 1) / grp;
            let lens_from = g_lo * grp;
            let lens_to = ((g_hi + 1) * grp).min(drafts.len());
            let lengths = (lens_from..lens_to)
                .map(|i| drafts[i].table.bases())
                .collect();
            let mut row_counts = Vec::new();
            let mut tile_steps = Vec::new();
            let mut raw_certs = Vec::new();
            let mut lit_counts = Vec::with_capacity(end - first);
            let mut lit_lens = Vec::new();
            let mut lit_pos = Vec::new();
            let mut last_first = 0u32;
            for draft in &drafts[first..end] {
                let entry_len = draft.table.bases();
                let mut cursor = 0usize;
                for &rc in &draft.placement.row_counts {
                    row_counts.push(rc);
                    let row = &draft.placement.row_tiles[cursor..cursor + rc as usize];
                    cursor += rc as usize;
                    if let Some((&f, rest)) = row.split_first() {
                        tile_steps.push(zigzag(i64::from(f) - i64::from(last_first)) as u32);
                        last_first = f;
                        let mut prev = f;
                        for &t in rest {
                            tile_steps.push(t - prev);
                            prev = t;
                        }
                    }
                }
                raw_certs.extend_from_slice(&draft.placement.row_certs);
                lit_counts.push(draft.placement.literals.len() as u32);
                let mut prev_end = 0u64;
                for &(start, len) in &draft.placement.literals {
                    lit_lens.push(len);
                    let pos = if start == 0 {
                        0
                    } else if start + len == entry_len {
                        1
                    } else {
                        2 + (start - prev_end)
                    };
                    lit_pos.push(pos);
                    prev_end = start + len;
                }
            }
            let ps = &page_slices[p];
            let mut slice_tiles = Vec::with_capacity(ps.len());
            let mut slice_groups = Vec::with_capacity(ps.len());
            let mut slice_offs = Vec::with_capacity(ps.len());
            let mut slice_lens = Vec::with_capacity(ps.len());
            let mut prev_t = 0u32;
            let mut prev_end = 0u64;
            for &(t, g, rel_off, s_len) in ps {
                slice_tiles.push(t - prev_t);
                slice_groups.push(g - g_lo as u32);
                slice_offs.push(rel_off - prev_end);
                slice_lens.push(s_len);
                prev_t = t;
                prev_end = rel_off + u64::from(s_len);
            }
            let page_ser = SlotPageSer {
                pool_base: page_pools[p],
                lengths,
                row_counts,
                tile_steps,
                row_certs: pack_row_certs(&raw_certs),
                lit_counts,
                lit_lens,
                lit_pos,
                slice_tiles,
                slice_groups,
                slice_offs,
                slice_lens,
            };
            let raw = postcard::to_allocvec(&page_ser).map_err(layout_error)?;
            let mut out = Vec::new();
            encode_block(&raw, &mut out)?;
            Ok(out)
        })
        .collect::<Result<Vec<_>, IndexError>>()?;
    let mut page_sizes = Vec::with_capacity(page_blocks.len());
    let mut pages_bytes = 0u64;
    for block in &page_blocks {
        let len = u32::try_from(block.len()).map_err(|_| layout_wrong())?;
        page_sizes.push(len);
        pages_bytes += u64::from(len);
    }
    stats.slice_bytes += pages_bytes;
    let model_zstd = if markov_model.is_empty() {
        Vec::new()
    } else {
        zstd_compress(markov_model, 3)?
    };
    let entry_count = u32::try_from(drafts.len() + 1).map_err(|_| layout_wrong())?;
    let header = PackHeader {
        tile_bases: tile as u32,
        group,
        reference,
        rep_bases,
        entry_count,
        lit_total,
        page_sizes,
        rep_tiles,
        rep_slice_bytes,
        raw_rep_bits,
        literal_tiles,
        model_zstd,
    };
    let mut encoded = vec![HEAD_SLOTS];
    postcard::to_io(&header, &mut encoded).map_err(layout_error)?;
    let mut meta_block = Vec::new();
    encode_block(&encoded, &mut meta_block)?;
    let stored = meta_block.len() as u64;
    let total_bytes = HEADER_BYTES as usize
        + meta_block.len()
        + pages_bytes as usize
        + rel_at as usize
        + stats.literal_bytes as usize;
    let mut bytes = Vec::with_capacity(total_bytes);
    bytes.extend_from_slice(&MAGIC);
    bytes.extend_from_slice(&VERSION.to_le_bytes());
    bytes.extend_from_slice(&stored.to_le_bytes());
    bytes.extend_from_slice(&[0; 4]);
    bytes.extend_from_slice(&meta_block);
    stats.directory_bytes = bytes.len() as u64;
    for block in &page_blocks {
        bytes.extend_from_slice(block);
    }
    let mut slice_iter = slices.iter().peekable();
    for (t, block) in rep_blocks.iter().enumerate() {
        bytes.extend_from_slice(block);
        while let Some(slice) = slice_iter.next_if(|slice| slice.tile == t) {
            bytes.extend_from_slice(&slice.stored);
        }
    }
    for block in lit_blocks {
        bytes.extend_from_slice(block);
    }
    Ok(EncodedCluster { bytes, stats })
}

/// The slice lists of a directory from its nonempty slices `(tile, group, stored bytes)` in tile
/// and group order: the count of each tile, the group steps of each tile that lacks some group,
/// and the stored bytes. A tile with a slice of every group needs no steps.
fn slice_lists(
    slices: &[(usize, usize, u32)],
    tiles: usize,
    groups: usize,
) -> (Vec<u32>, Vec<u32>, Vec<u32>) {
    let mut counts = vec![0u32; tiles];
    let (mut steps, mut bytes) = (Vec::new(), Vec::with_capacity(slices.len()));
    for tile in slices.chunk_by(|a, b| a.0 == b.0) {
        counts[tile[0].0] = tile.len() as u32;
        if tile.len() < groups {
            let mut last = 0;
            for &(_, group, _) in tile {
                steps.push((group - last) as u32);
                last = group;
            }
        }
        bytes.extend(tile.iter().map(|slice| slice.2));
    }
    (counts, steps, bytes)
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
    slot_pack: bool,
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
    let starts: Vec<Vec<u64>> = if slot_pack {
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
    let capped = (runs.par_iter())
        .map(|run| {
            let pieces: Vec<(usize, usize)> = run.iter().map(|cell| (cell.2, cell.3)).collect();
            cap_slice(&pieces, view, &starts, tile, options.slice_cap)
        })
        .collect::<Result<Vec<_>, _>>()?;
    let mut slices = Vec::with_capacity(capped.len());
    for (run, capped) in runs.iter().zip(capped) {
        for (index, at) in capped.dropped {
            let draft = &mut drafts[index];
            draft.pieces[at].literal = true;
            if let Some(stashed) = &mut draft.stashed {
                let span = draft.pieces[at].entry_span(&draft.table);
                let codes = rebuild_piece(reference, &draft.pieces[at])?;
                stashed.push((span, codes));
            }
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

/// Whole-entry cluster resident tables (tables, trailing name ranges, compact orders, tile index,
/// slice table, and literal spans). Boxed inside `ClusterDir` so slot packs pay zero overhead.
struct ContigsDir {
    lengths: Lengths,
    tables: Vec<Arc<ContigTable>>,
    name_firsts: CompactU32,
    name_at: TileRanges,
    order_firsts: CompactU32,
    order_vals: CompactU32,
    index: TileIndex,
    slices: SliceTable,
    literals: LiteralTable,
}

impl ContigsDir {
    fn resident_bytes(&self) -> usize {
        // An `Arc` keeps two counts before its value.
        let tables =
            (self.tables.iter()).map(|table| 2 * size_of::<usize>() + table.memory_bytes());
        size_of::<Self>()
            + self.lengths.resident_bytes()
            + capacity_bytes(&self.tables)
            + tables.sum::<usize>()
            + self.name_firsts.resident_bytes()
            + self.name_at.resident_bytes()
            + self.order_firsts.resident_bytes()
            + self.order_vals.resident_bytes()
            + self.index.resident_bytes()
            + self.slices.resident_bytes()
            + self.literals.resident_bytes()
    }
}

/// Compact slot-pack header resident in `ClusterSequence`: slot-0 length, body start, and
/// byte ranges of lazy 256-slot `SlotPage` blocks.
struct SlotHeader {
    rep_bases: u64,
    rep_base: u64,
    page_at: TileRanges,
}

/// Slice byte ranges for the ~10-12 member groups intersecting one 256-slot `SlotPage`.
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

/// Lazy 256-slot directory page cached in `DecodedCache` under `Block::Page(p)`.
struct SlotPage {
    first_member: usize,
    page_count: usize,
    lens_base: usize,
    lengths: Lengths,
    index: TileIndex,
    literals: LiteralTable,
    slices: PageSlices,
    bytes: usize,
}

impl SlotPage {
    /// Length of any member in the slice groups intersecting this page (`g_lo..=g_hi`).
    fn member_len(&self, member: usize) -> Result<u64, IndexError> {
        let idx = member
            .checked_sub(self.lens_base)
            .ok_or_else(layout_wrong)?;
        self.lengths.get(idx).ok_or_else(layout_wrong)
    }

    /// Length of one of this page's own `page_count` slots.
    fn slot_len(&self, slot: usize) -> Result<u64, IndexError> {
        let local = slot
            .checked_sub(self.first_member)
            .ok_or_else(layout_wrong)?;
        if local >= self.page_count {
            return Err(layout_wrong());
        }
        self.lengths
            .get(slot - self.lens_base)
            .ok_or_else(layout_wrong)
    }
}

/// Directory backing an open cluster or slot pack.
enum ClusterDir {
    Contigs(Box<ContigsDir>),
    Slots(SlotHeader),
}

/// An open cluster file: the directory and the place of every stored block. A read asks for the
/// blocks it lacks at once and keeps them decoded in a cache that all clusters share.
pub(crate) struct ClusterSequence {
    source: Arc<dyn ReadAt>,
    /// Whether every byte of the cluster is on a local source or pin, so a second read is cheap.
    local: bool,
    meta_bytes: u64,
    tile: u64,
    group: usize,
    /// Bases of the shared reference.
    reference: u64,
    /// Entries of the cluster (representative first), or slots of a slot pack.
    entry_count: usize,
    /// Stored ranges of the reference tiles and pooled literal tiles.
    rep_at: RepRanges,
    /// Bitset (1 bit/rep tile) recording `BLOCK_RAW` rep tiles without probing mmap.
    raw_rep: Box<[u64]>,
    lit_tiles: TileRanges,
    lit_total: u64,
    /// Serialized `ModelBank` (raw or zstd) parsed lazily on first compressed tile decode.
    model_bytes: Box<[u8]>,
    model_zstd: bool,
    models: OnceLock<Vec<MarkovModel>>,
    /// Per-tile CRC verification bitsets for raw mapped reference and literal tiles.
    verified_rep: Box<[AtomicU64]>,
    verified_lit: Box<[AtomicU64]>,
    dir: ClusterDir,
    /// The key of this open cluster in the decoded cache.
    id: u64,
    /// Decoded block cache shared by the reader that opened this cluster.
    decoded: Arc<DecodedCache>,
    /// The blocks that some thread reads and decodes now.
    flights: Mutex<FastMap<Block, Flight>>,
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

    fn get(&self, at: usize) -> Option<u64> {
        match self {
            Self::Small(items) => items.get(at).map(|&n| u64::from(n)),
            Self::Large(items) => items.get(at).copied(),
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

    #[cfg(test)]
    fn len(&self) -> usize {
        match self {
            Self::Small(items) => items.len(),
            Self::Large(items) => items.len(),
        }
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
    /// Decodes columnar literal counts, lengths, and positions for `lengths[len_range]` with
    /// `pad_zero` leading empty entries (1 for whole-entry clusters, 0 for slot pages).
    fn decode_from(
        values: &mut Values<'_>,
        lengths: &Lengths,
        len_range: Range<usize>,
        pad_zero: usize,
        pool_base: u64,
    ) -> Result<Self, IndexError> {
        let wrong = layout_wrong;
        let expected = len_range
            .end
            .checked_sub(len_range.start)
            .ok_or_else(wrong)?;
        let entries = pad_zero + expected;
        let lc_len = values.count()?;
        if lc_len != expected {
            return Err(wrong());
        }
        let mut span_rows = CompactU32::with_capacity(entries + 1);
        for _ in 0..=pad_zero {
            span_rows.push(0);
        }
        let mut total_spans = 0u32;
        for _ in 0..lc_len {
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
        for (i, len_idx) in len_range.enumerate() {
            let entry = pad_zero + i;
            let entry_len = lengths.at(len_idx);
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

    fn decode(values: &mut Values<'_>, lengths: &Lengths) -> Result<Self, IndexError> {
        Self::decode_from(values, lengths, 1..lengths.len(), 1, 0)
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

/// A decoded block: a lazy slot page, packed codes of a reference or literal tile, a slice, or
/// the bases of a small entry.
#[derive(Clone)]
enum Decoded {
    Page(Arc<SlotPage>),
    Tile(Arc<[u8]>),
    Slice(Arc<SliceIndex>),
    #[cfg_attr(not(test), allow(dead_code))]
    Whole(WholeBlocks),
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

/// Owns in-flight warming claims on one cluster; finishes unfinished flights on drop.
pub(crate) struct WarmClaim {
    cluster: Arc<ClusterSequence>,
    blocks: Vec<Block>,
}

impl Drop for WarmClaim {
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

/// Handle for waiting on a block already being warmed or read by another thread.
pub(crate) struct WarmWait(Flight);

impl WarmWait {
    /// Blocks until the owning thread finishes decoding or drops its claim.
    pub(crate) fn wait(&self) {
        let _ = self.0.wait();
    }

    /// Waits for an in-flight tile decode and returns its packed 2-bit bytes if present.
    pub(crate) fn wait_tile(&self) -> Option<Arc<[u8]>> {
        match self.0.wait() {
            Some(Decoded::Tile(tile)) => Some(Arc::clone(tile)),
            _ => None,
        }
    }
}

/// The bases of a whole entry in the blocks of a packed sequence, each with its CRC-32.
pub(crate) type WholeBlocks = Arc<[Arc<[u8]>]>;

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
        let meta_bytes = HEADER_BYTES.checked_add(stored).ok_or_else(layout_wrong)?;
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
        // A mapped source lends the header and directory without a read or a copy.
        if use_mmap(source.as_ref()) {
            let (mut opened, mapped) = (None, source.clone());
            let lend = &mut |meta: &[u8]| {
                opened = Some(Self::from_meta_in(
                    mapped.clone(),
                    meta,
                    id,
                    decoded.clone(),
                ));
            };
            if source.with_mapped(0, meta_bytes, lend)
                && let Some(opened) = opened
            {
                return opened;
            }
        }
        let len = meta_bytes as usize;
        if len <= 16_384 {
            let mut stack = [0u8; 16_384];
            source.read_exact_at(0, &mut stack[..len])?;
            return Self::from_meta_in(source, &stack[..len], id, decoded);
        }
        IO_SCRATCH.with(|cell| {
            if let Ok(mut buf) = cell.try_borrow_mut() {
                if buf.len() < len {
                    buf.resize(len, 0);
                }
                source.read_exact_at(0, &mut buf[..len])?;
                return Self::from_meta_in(source, &buf[..len], id, decoded);
            }
            let mut meta = vec![0u8; len];
            source.read_exact_at(0, &mut meta)?;
            Self::from_meta_in(source, &meta, id, decoded)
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
        let (header, block) = (meta.split_at_checked(HEADER_BYTES as usize)).ok_or_else(wrong)?;
        if header[..16] != MAGIC || header[16..20] != VERSION.to_le_bytes() {
            return Err(IndexError::format("not a cluster sequence of this version"));
        }
        let stored = u64::from_le_bytes(header[20..28].try_into().map_err(|_| wrong())?);
        let body_at = meta.len() as u64;
        // This version sets no header flags, so reserved bytes are zero.
        if stored != block.len() as u64 || body_at > source.size() || header[28..] != [0; 4] {
            return Err(wrong());
        }
        let directory = decode_block(block, BLOCK_LIMIT)?;
        let (&tag, rest) = directory.split_first().ok_or_else(wrong)?;
        match tag {
            HEAD_CONTIGS => Self::layout(source, Values(rest), body_at, id, decoded),
            HEAD_SLOTS => Self::layout_slots(source, Values(rest), body_at, id, decoded),
            _ => Err(wrong()),
        }
    }

    /// Reads the `Directory` in `values` and places every stored block after `body_at`: each
    /// reference tile, then its nonempty slices, then the literal tiles of each entry. Packs open
    /// again and again in a search, so the values go into flat tables without a vector per entry.
    fn layout(
        source: Arc<dyn ReadAt>,
        mut values: Values<'_>,
        body_at: u64,
        id: u64,
        decoded: Arc<DecodedCache>,
    ) -> Result<Self, IndexError> {
        let wrong = layout_wrong;
        let options = DeltaOptions {
            tile_bases: values.short()?,
            group: values.short()?,
            slice_cap: u32::MAX,
            min_novel: u32::MAX,
            repeat_rescue: false,
        };
        options.validate()?;
        let (tile, group) = (u64::from(options.tile_bases), options.group as usize);
        let reference = values.long()?;
        let rep_tiles = values.list()?;
        let raw_rep_bytes = values.bytes()?;
        let slice_counts = values.list()?;
        let (slice_groups, slice_bytes) = (values.list()?, values.list()?);
        let literal_tiles = values.list()?;
        let name_chunk_sizes = values.list()?;
        let model_bytes = values.bytes()?;
        let mut parsed_models = parse_model_bytes(model_bytes, false)?;
        let mut tables = Vec::new();
        let mut order_vals = CompactU32::with_capacity(0);
        let mut total_name_chunks = 0u32;
        if values.short()? != SHAPES_CONTIGS {
            return Err(wrong());
        }
        let count = values.count()?;
        let mut lengths = Lengths::with_capacity(count);
        let mut name_firsts = CompactU32::with_capacity(count + 1);
        name_firsts.push(0);
        let mut order_firsts = CompactU32::with_capacity(count + 1);
        order_firsts.push(0);
        let mut total_order = 0u32;
        for _ in 0..count {
            let (table, runs_offset) = (values.bytes()?, values.long()?);
            // Directory block already passed CRC-32; skip redundant inner table CRCs.
            let table = ContigTable::decode_trusted(table, runs_offset)?;
            let order = values.list()?;
            if !permutes(&order, table.contig_count()) {
                return Err(wrong());
            }
            let chunks =
                u32::try_from(table.contig_count().div_ceil(NAME_CHUNK)).map_err(|_| wrong())?;
            total_name_chunks = total_name_chunks.checked_add(chunks).ok_or_else(wrong)?;
            name_firsts.push(total_name_chunks);
            for v in order {
                order_vals.push(v);
                total_order = total_order.checked_add(1).ok_or_else(wrong)?;
            }
            order_firsts.push(total_order);
            lengths.push(table.bases());
            tables.push(Arc::new(table));
        }
        let entries = lengths.len();
        if entries == 0 || reference >= u64::from(REPEATED) || reference < lengths.at(0) {
            return Err(wrong());
        }
        let tiles = reference.div_ceil(tile) as usize;
        let groups = (entries - 1).div_ceil(group);
        // Every stored tile holds bases, so it takes bytes.
        if rep_tiles.len() != tiles
            || raw_rep_bytes.len() != tiles.div_ceil(8)
            || slice_counts.len() != tiles
            || rep_tiles.contains(&0)
            || name_chunk_sizes.len() != total_name_chunks as usize
        {
            return Err(wrong());
        }
        let raw_rep = unpack_bits(raw_rep_bytes, tiles)?;
        let body_bytes = source.size().saturating_sub(body_at);
        let compact_body = body_bytes <= u64::from(u32::MAX);
        let compact_slices = compact_body && groups <= usize::from(u16::MAX);
        let mut at = body_at;
        let mut rep_at = RepRanges::with_capacity(tiles, body_at, compact_body);
        let mut slices =
            SliceTable::with_capacity(tiles, slice_bytes.len(), body_at, compact_slices);
        let (mut steps, mut sizes) = (slice_groups.iter(), slice_bytes.iter());
        for (t, &count) in slice_counts.iter().enumerate() {
            let rep_end = at.checked_add(u64::from(rep_tiles[t])).ok_or_else(wrong)?;
            rep_at.push(at..rep_end)?;
            at = rep_end;
            let full = count as usize == groups;
            let mut last = None;
            for listed in 0..count {
                let next = match full {
                    true => Some(listed),
                    false => ascending(last, *steps.next().ok_or_else(wrong)?),
                };
                let next = (next.filter(|&g| (g as usize) < groups)).ok_or_else(wrong)?;
                let bytes = *sizes.next().filter(|&&bytes| bytes > 0).ok_or_else(wrong)?;
                let slice_end = at.checked_add(u64::from(bytes)).ok_or_else(wrong)?;
                slices.push(next, at, bytes)?;
                at = slice_end;
                last = Some(next);
            }
            slices.close_tile();
        }
        if steps.next().is_some() || sizes.next().is_some() {
            return Err(wrong());
        }
        let mut index = TileIndex::decode(&mut values, &lengths, tiles)?;
        let mut literals = LiteralTable::decode(&mut values, &lengths)?;
        if !values.0.is_empty() {
            return Err(wrong());
        }
        let lit_total = literals.total_bases;
        if literal_tiles.len() as u64 != lit_total.div_ceil(tile) {
            return Err(wrong());
        }
        let mut lit_tiles = TileRanges::from_sizes(&literal_tiles, &mut at)?;
        let mut name_at = TileRanges::from_sizes(&name_chunk_sizes, &mut at)?;
        if at != source.size() {
            return Err(wrong());
        }
        // A local pin of only some bytes, such as the header, leaves body reads remote.
        let local = source.read_cost_at(0, source.size()) == ReadCost::Local;
        // The directory stays open as long as its shard: it keeps no growth room.
        lengths.shrink();
        tables.shrink_to_fit();
        name_firsts.shrink();
        name_at.shrink();
        order_firsts.shrink();
        order_vals.shrink();
        index.shrink();
        rep_at.shrink();
        slices.shrink();
        literals.shrink();
        lit_tiles.shrink();
        parsed_models.shrink_to_fit();
        let models = OnceLock::new();
        let _ = models.set(parsed_models);
        let verified_rep = verified_bits(rep_at.len());
        let verified_lit = verified_bits(lit_tiles.len());
        let dir = ClusterDir::Contigs(Box::new(ContigsDir {
            lengths,
            tables,
            name_firsts,
            name_at,
            order_firsts,
            order_vals,
            index,
            slices,
            literals,
        }));
        Ok(Self {
            source,
            local,
            meta_bytes: body_at,
            tile,
            group,
            reference,
            entry_count: entries,
            rep_at,
            raw_rep,
            lit_tiles,
            lit_total,
            model_bytes: Box::default(),
            model_zstd: false,
            models,
            verified_rep,
            verified_lit,
            dir,
            id,
            decoded,
            flights: Mutex::default(),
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
        let mut parsed = parse_model_bytes(&self.model_bytes, self.model_zstd)?;
        parsed.shrink_to_fit();
        Ok(self.models.get_or_init(|| parsed))
    }

    /// Reads a compact `PackHeader` in `values` for a slot pack; 256-slot `SlotPage` blocks and
    /// Markov models stay lazy until first read.
    fn layout_slots(
        source: Arc<dyn ReadAt>,
        mut values: Values<'_>,
        body_at: u64,
        id: u64,
        decoded: Arc<DecodedCache>,
    ) -> Result<Self, IndexError> {
        let wrong = layout_wrong;
        let options = DeltaOptions {
            tile_bases: values.short()?,
            group: values.short()?,
            slice_cap: u32::MAX,
            min_novel: u32::MAX,
            repeat_rescue: false,
        };
        options.validate()?;
        let (tile, group) = (u64::from(options.tile_bases), options.group as usize);
        let reference = values.long()?;
        let rep_bases = values.long()?;
        let entry_count = values.short()? as usize;
        let lit_total = values.long()?;
        let (page_sizes, rep_tiles, rep_slice_bytes) =
            (values.list()?, values.list()?, values.list()?);
        let (raw_rep_bytes, literal_tiles, model_zstd) =
            (values.bytes()?, values.list()?, values.bytes()?);
        let pages = entry_count.saturating_sub(1).div_ceil(SLOT_PAGE);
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
        {
            return Err(wrong());
        }
        let raw_rep = unpack_bits(raw_rep_bytes, tiles)?;
        let mut at = body_at;
        let mut page_at = TileRanges::from_sizes(&page_sizes, &mut at)?;
        let rep_base = at;
        let compact = source.size().saturating_sub(rep_base) <= u64::from(u32::MAX);
        let mut rep_at = RepRanges::with_capacity(tiles, rep_base, compact);
        for t in 0..tiles {
            let rep_end = at.checked_add(u64::from(rep_tiles[t])).ok_or_else(wrong)?;
            rep_at.push(at..rep_end)?;
            at = rep_end
                .checked_add(u64::from(rep_slice_bytes[t]))
                .ok_or_else(wrong)?;
        }
        let mut lit_tiles = TileRanges::from_sizes(&literal_tiles, &mut at)?;
        if at != source.size() {
            return Err(wrong());
        }
        let local = source.read_cost_at(0, source.size()) == ReadCost::Local;
        page_at.shrink();
        rep_at.shrink();
        lit_tiles.shrink();
        Ok(Self {
            source,
            local,
            meta_bytes: body_at,
            tile,
            group,
            reference,
            entry_count,
            verified_rep: verified_bits(rep_at.len()),
            verified_lit: verified_bits(lit_tiles.len()),
            rep_at,
            raw_rep,
            lit_tiles,
            lit_total,
            model_bytes: model_zstd.to_vec().into_boxed_slice(),
            model_zstd: true,
            models: OnceLock::new(),
            dir: ClusterDir::Slots(SlotHeader {
                rep_bases,
                rep_base,
                page_at,
            }),
            id,
            decoded,
            flights: Mutex::default(),
        })
    }

    /// Upper file-offset bound of the slice region immediately following reference tile `t`.
    fn tile_slice_end(&self, t: usize) -> u64 {
        if t + 1 < self.rep_at.len() {
            self.rep_at.get(t + 1).start
        } else if self.lit_tiles.len() > 0 {
            self.lit_tiles.get(0).start
        } else {
            self.source.size()
        }
    }

    /// Decodes one lazy 256-slot `SlotPage` block and validates its tables and slice ranges.
    fn decode_page(&self, page_idx: usize, stored: &[u8]) -> Result<Arc<SlotPage>, IndexError> {
        let wrong = layout_wrong;
        let ClusterDir::Slots(s) = &self.dir else {
            return Err(wrong());
        };
        if page_idx >= s.page_at.len() || stored.is_empty() {
            return Err(wrong());
        }
        let raw = decode_block(stored, BLOCK_LIMIT)?;
        let mut values = Values(&raw);
        let first_member = 1 + page_idx * SLOT_PAGE;
        let end_member = (first_member + SLOT_PAGE).min(self.entry_count);
        let page_count = end_member - first_member;
        let g_lo = (first_member - 1) / self.group;
        let g_hi = (end_member - 2) / self.group;
        let lens_base = 1 + g_lo * self.group;
        let lens_end = (1 + (g_hi + 1) * self.group).min(self.entry_count);
        let lead = first_member - lens_base;
        let pool_base = values.long()?;
        let len_count = values.count()?;
        if len_count != lens_end - lens_base {
            return Err(wrong());
        }
        let mut lengths = Lengths::with_capacity(len_count);
        for _ in 0..len_count {
            lengths.push(values.long()?);
        }
        let tiles = self.rep_at.len();
        let mut index =
            TileIndex::decode_from(&mut values, &lengths, lead..lead + page_count, 0, tiles)?;
        let mut literals = LiteralTable::decode_from(
            &mut values,
            &lengths,
            lead..lead + page_count,
            0,
            pool_base,
        )?;
        if pool_base
            .checked_add(literals.total_bases)
            .is_none_or(|end| end > self.lit_total)
        {
            return Err(wrong());
        }
        let (t_steps, g_offs) = (values.list()?, values.list()?);
        let st_len = t_steps.len();
        if g_offs.len() != st_len || values.count()? != st_len {
            return Err(wrong());
        }
        let mut off_steps = Vec::with_capacity(st_len);
        for _ in 0..st_len {
            off_steps.push(values.long()?);
        }
        let s_lens = values.list()?;
        if s_lens.len() != st_len || s_lens.contains(&0) || !values.0.is_empty() {
            return Err(wrong());
        }
        let (mut keys, mut starts) = (Vec::with_capacity(st_len), Vec::with_capacity(st_len));
        let (mut prev_t, mut prev_key, mut prev_end) = (0u32, None::<(u32, u32)>, 0u64);
        for i in 0..st_len {
            let t = prev_t.checked_add(t_steps[i]).ok_or_else(wrong)?;
            let g = (g_lo as u32).checked_add(g_offs[i]).ok_or_else(wrong)?;
            if t as usize >= tiles || g as usize > g_hi || prev_key.is_some_and(|p| (t, g) <= p) {
                return Err(wrong());
            }
            let rel_off = prev_end.checked_add(off_steps[i]).ok_or_else(wrong)?;
            let abs_start = s.rep_base.checked_add(rel_off).ok_or_else(wrong)?;
            let abs_end = abs_start
                .checked_add(u64::from(s_lens[i]))
                .ok_or_else(wrong)?;
            if abs_start < self.rep_at.get(t as usize).end
                || abs_end > self.tile_slice_end(t as usize)
            {
                return Err(wrong());
            }
            keys.push((t, g));
            starts.push(abs_start);
            (prev_t, prev_key, prev_end) = (t, Some((t, g)), rel_off + u64::from(s_lens[i]));
        }
        let mut slices = PageSlices {
            keys,
            starts,
            lengths: s_lens,
        };
        lengths.shrink();
        index.shrink();
        literals.shrink();
        slices.shrink();
        let bytes = size_of::<SlotPage>()
            + 64
            + lengths.resident_bytes()
            + index.resident_bytes()
            + literals.resident_bytes()
            + slices.resident_bytes();
        Ok(Arc::new(SlotPage {
            first_member,
            page_count,
            lens_base,
            lengths,
            index,
            literals,
            slices,
            bytes,
        }))
    }

    fn cached_page(&self, page: usize) -> Option<Arc<SlotPage>> {
        match self.decoded.get_block(self.id, Block::Page(page))? {
            Decoded::Page(p) => Some(p),
            _ => None,
        }
    }

    fn slot_page(&self, page: usize) -> Result<Arc<SlotPage>, IndexError> {
        if let Some(cached) = self.cached_page(page) {
            return Ok(cached);
        }
        let decoded = self.decode_with(&[Block::Page(page)], None)?;
        match decoded.into_iter().next() {
            Some(Decoded::Page(p)) => Ok(p),
            _ => Err(layout_wrong()),
        }
    }

    /// Loads or retrieves the `SlotPage` for `slot` (when a non-rep slot-pack entry).
    fn page_for(&self, slot: usize, read: bool) -> Result<Option<Arc<SlotPage>>, IndexError> {
        match &self.dir {
            ClusterDir::Slots(_) if slot > 0 => {
                let p = (slot - 1) / SLOT_PAGE;
                if read {
                    Ok(Some(self.slot_page(p)?))
                } else {
                    Ok(self.cached_page(p))
                }
            }
            _ => Ok(None),
        }
    }

    fn slot_bases(&self, slot: usize, page: Option<&SlotPage>) -> Result<u64, IndexError> {
        match (&self.dir, page) {
            (ClusterDir::Contigs(c), _) => Ok(c.lengths.at(slot)),
            (ClusterDir::Slots(s), None) if slot == 0 => Ok(s.rep_bases),
            (ClusterDir::Slots(_), Some(p)) => p.slot_len(slot),
            (ClusterDir::Slots(_), None) => Err(layout_wrong()),
        }
    }

    fn member_tables<'a>(
        &'a self,
        entry: usize,
        page: Option<&'a SlotPage>,
    ) -> Result<(&'a TileIndex, &'a LiteralTable, usize), IndexError> {
        match (&self.dir, page) {
            (ClusterDir::Contigs(c), _) => Ok((&c.index, &c.literals, entry)),
            (ClusterDir::Slots(_), Some(p)) => {
                let local = entry
                    .checked_sub(p.first_member)
                    .filter(|&i| i < p.page_count)
                    .ok_or_else(layout_wrong)?;
                Ok((&p.index, &p.literals, local))
            }
            (ClusterDir::Slots(_), None) => Err(layout_wrong()),
        }
    }

    /// Verifies that every slice referenced by member tile lists exists and no orphan slices exist.
    #[cfg(test)]
    pub(crate) fn verify_slices(&self) -> Result<(), IndexError> {
        let _ = self.models()?;
        match &self.dir {
            ClusterDir::Contigs(c) => c.slices.check_required(&c.index, self.group),
            ClusterDir::Slots(s) => {
                let mut needed = std::collections::HashSet::new();
                let mut present = std::collections::HashSet::new();
                for p in 0..s.page_at.len() {
                    let page = self.slot_page(p)?;
                    present.extend(page.slices.keys.iter().copied());
                    for local in 0..page.page_count {
                        let group = ((page.first_member + local - 1) / self.group) as u32;
                        for t in page.index.all(local).iter() {
                            if page.slices.find(t as usize, group as usize).is_none() {
                                return Err(slices_wrong());
                            }
                            needed.insert((t, group));
                        }
                    }
                }
                if needed != present {
                    return Err(slices_wrong());
                }
                Ok(())
            }
        }
    }

    /// Bytes of the header and directory block, which a manifest records as `meta_bytes`.
    pub(crate) fn meta_bytes(&self) -> u64 {
        self.meta_bytes
    }

    /// Bytes this open cluster holds: itself and the capacity of every vector of its decoded
    /// directory, contig tables included. Decoded blocks live in the shared cache instead.
    pub(crate) fn resident_bytes(&self) -> usize {
        let dir = match &self.dir {
            ClusterDir::Contigs(c) => c.resident_bytes(),
            ClusterDir::Slots(s) => s.page_at.resident_bytes(),
        };
        let models = self.models.get().map_or(0, |m| {
            capacity_bytes(m) + m.iter().map(MarkovModel::memory_bytes).sum::<usize>()
        });
        size_of::<Self>()
            + dir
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
        match &self.dir {
            ClusterDir::Contigs(c) => c.tables.is_empty(),
            ClusterDir::Slots(_) => true,
        }
    }

    #[cfg(test)]
    fn contigs_dir(&self) -> &ContigsDir {
        match &self.dir {
            ClusterDir::Contigs(c) => c,
            ClusterDir::Slots(_) => panic!("expected whole-entry cluster"),
        }
    }

    /// The contig table of an entry; a slot pack has none.
    pub(crate) fn table(&self, entry: usize) -> Result<&Arc<ContigTable>, IndexError> {
        match &self.dir {
            ClusterDir::Contigs(c) => match c.tables.get(entry) {
                Some(table) => Ok(table),
                None if entry < self.entry_count => Err(IndexError::Input(
                    "a slot pack keeps no contig tables".into(),
                )),
                None => Err(IndexError::NoEntry(entry as u32)),
            },
            ClusterDir::Slots(_) if entry < self.entry_count => Err(IndexError::Input(
                "a slot pack keeps no contig tables".into(),
            )),
            ClusterDir::Slots(_) => Err(IndexError::NoEntry(entry as u32)),
        }
    }

    /// Whether `entry` stores a non-empty input contig permutation.
    pub(crate) fn has_order(&self, entry: usize) -> bool {
        let ClusterDir::Contigs(c) = &self.dir else {
            return false;
        };
        let (Some(a), Some(b)) = (c.order_firsts.get(entry), c.order_firsts.get(entry + 1)) else {
            return false;
        };
        a < b
    }

    /// Input contig index of each stored contig of `entry` when reordered; empty otherwise.
    pub(crate) fn contig_order(&self, entry: usize) -> Vec<u32> {
        let ClusterDir::Contigs(c) = &self.dir else {
            return Vec::new();
        };
        let (Some(a), Some(b)) = (c.order_firsts.get(entry), c.order_firsts.get(entry + 1)) else {
            return Vec::new();
        };
        c.order_vals.slice(a as usize..b as usize).iter().collect()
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
        let count = self.table(entry)?.contig_count();
        let ClusterDir::Contigs(c) = &self.dir else {
            return Err(layout_wrong());
        };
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
        let first_chunk = c.name_firsts.at(entry) as usize;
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
                let range = c.name_at.get(first_chunk + ch);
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
            .map(|&ch| c.name_at.get(first_chunk + ch))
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
        self.read_bases_lits(entry, range, None, out)
    }

    /// As `read_bases`, consulting optional per-entry prefetched literal tiles before I/O.
    pub(crate) fn read_bases_lits(
        &self,
        entry: usize,
        range: Range<u64>,
        lits: Option<&LitTiles>,
        out: &mut Vec<u8>,
    ) -> Result<(), IndexError> {
        self.read_slot_lits(entry, range.clone(), lits, out)?;
        if let ClusterDir::Contigs(c) = &self.dir
            && let Some(table) = c.tables.get(entry)
        {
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

    /// Resident bases of `slot` without remote I/O: on local storage loads/hits the `SlotPage`,
    /// on remote storage returns `None` when the `SlotPage` is not cached.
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
        self.read_slot_lits(slot, range, None, out)
    }

    /// As `read_slot`, consulting optional per-entry prefetched literal tiles before I/O.
    pub(crate) fn read_slot_lits(
        &self,
        slot: usize,
        range: Range<u64>,
        lits: Option<&LitTiles>,
        out: &mut Vec<u8>,
    ) -> Result<(), IndexError> {
        out.clear();
        if slot >= self.entry_count {
            return Err(IndexError::NoEntry(slot as u32));
        }
        let page = self.page_for(slot, true)?;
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
        self.decoded.insert(key, Decoded::Whole(blocks.clone()));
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
        if !self.local || entry >= self.entry_count || !matches!(self.dir, ClusterDir::Contigs(_)) {
            return false;
        }
        let Ok(bases) = self.slot_bases(entry, None) else {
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
        if self.rebuild(entry, None, &(0..bases), &mut full).is_err() {
            return false;
        }
        let blocks: WholeBlocks = packed_blocks(&full).into();
        self.decoded.insert(key, Decoded::Whole(blocks));
        self.decoded.contains(key.0, key.1)
    }

    /// Appends bases `range` of an entry, rebuilt from its stored blocks, with the bytes of its
    /// ambiguity runs as A.
    fn rebuild(
        &self,
        entry: usize,
        page: Option<&SlotPage>,
        range: &Range<u64>,
        out: &mut Vec<u8>,
    ) -> Result<(), IndexError> {
        self.rebuild_with(entry, page, range, None, out)
    }

    fn rebuild_with(
        &self,
        entry: usize,
        page: Option<&SlotPage>,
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
                    && slice.pieces_of(entry, range).next().is_some()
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
        page: Option<&SlotPage>,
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
                parts.extend(pieces.map(|p| (p.start.max(range.start), Part::Piece(idx, *p))));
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
        let mut last_rep: Option<(usize, Arc<[u8]>)> = None;
        let mut last_lit: Option<(usize, Vec<u8>)> = None;
        for (start, part) in parts {
            if start != range.start + out.len() as u64 {
                return Err(coverage_wrong());
            }
            match part {
                Part::Piece(idx, piece) => {
                    let (Block::Slice(t, _), Decoded::Slice(slice)) = (slices[idx], &decoded[idx])
                    else {
                        return Err(layout_wrong());
                    };
                    let end = range.end.min(piece.start + u64::from(piece.length));
                    let window = start - piece.start..end - piece.start;
                    let script = (slice.script(&piece), &slice.inserted[..]);
                    let lent = self.with_raw_rep(t, |tile| {
                        append_piece(tile, &piece, script, window.clone(), out);
                    })?;
                    if !lent {
                        let tile = match &last_rep {
                            Some((cached, packed)) if *cached == t => packed,
                            _ => {
                                let packed = self.rep_tile_decoded(t)?;
                                &last_rep.insert((t, packed)).1
                            }
                        };
                        append_piece(tile, &piece, script, window, out);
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
                        let cached: Arc<[u8]> = Arc::from(bytes.as_slice());
                        self.decoded
                            .insert((self.id, Block::Literal(tile)), Decoded::Tile(cached));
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
        let range = self.lit_tiles.get(tile);
        let len = (range.end - range.start) as usize;
        if len == 0 {
            return Err(layout_wrong());
        }
        let models = self.models()?;
        if use_mmap(self.source.as_ref()) {
            let mut mapped_res = None;
            if self
                .source
                .with_mapped(range.start, range.end - range.start, &mut |bytes| {
                    mapped_res = Some(
                        decode_tile_models(bytes, bases as usize, models)
                            .map(std::borrow::Cow::into_owned),
                    );
                })
            {
                let packed = mapped_res.ok_or_else(layout_wrong)??;
                if packed.len() as u64 != bases.div_ceil(4) {
                    return Err(layout_wrong());
                }
                return Ok(packed);
            }
        }
        let packed = IO_SCRATCH.with(|cell| {
            if let Ok(mut buf) = cell.try_borrow_mut() {
                if buf.len() < len {
                    buf.resize(len, 0);
                }
                self.source.read_exact_at(range.start, &mut buf[..len])?;
                return decode_tile_models(&buf[..len], bases as usize, models)
                    .map(std::borrow::Cow::into_owned);
            }
            let mut buf = vec![0u8; len];
            self.source.read_exact_at(range.start, &mut buf)?;
            decode_tile_models(&buf, bases as usize, models).map(std::borrow::Cow::into_owned)
        })?;
        if packed.len() as u64 != bases.div_ceil(4) {
            return Err(layout_wrong());
        }
        Ok(packed)
    }

    /// Decodes reference tile `t` through `DecodedCache` (used for compressed or unmapped tiles).
    fn rep_tile_decoded(&self, t: usize) -> Result<Arc<[u8]>, IndexError> {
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
        let mut cached: Option<Arc<[u8]>> = None;
        let ok = self.with_raw_pread(range, bases, &self.verified_rep, tile, |payload| {
            cached = Some(Arc::from(payload));
            if let Some(f) = visit.take() {
                f(payload);
            }
        })?;
        if let Some(packed) = cached {
            self.decoded
                .insert((self.id, Block::Rep(tile)), Decoded::Tile(packed));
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
        let len_usize = len as usize;
        let check_and_visit = |bytes: &[u8], visit: &mut Option<F>| -> Result<bool, IndexError> {
            match raw_tile_payload(bytes, bases, verified)? {
                Some(payload) => {
                    if !verified {
                        mark_verified(bits, idx);
                    }
                    if let Some(f) = visit.take() {
                        f(payload);
                    }
                    Ok(true)
                }
                None => Ok(false),
            }
        };
        if len_usize <= 8_200 {
            let mut stack = [0u8; 8_200];
            self.source
                .read_exact_at(range.start, &mut stack[..len_usize])?;
            return check_and_visit(&stack[..len_usize], &mut visit);
        }
        IO_SCRATCH.with(|cell| {
            if let Ok(mut buf) = cell.try_borrow_mut() {
                if buf.len() < len_usize {
                    buf.resize(len_usize, 0);
                }
                self.source
                    .read_exact_at(range.start, &mut buf[..len_usize])?;
                return check_and_visit(&buf[..len_usize], &mut visit);
            }
            let mut buf = vec![0u8; len_usize];
            self.source.read_exact_at(range.start, &mut buf)?;
            check_and_visit(&buf, &mut visit)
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
        page: Option<&SlotPage>,
        range: &Range<u64>,
        blocks: Vec<Block>,
        lits: Option<&LitTiles>,
    ) -> Result<(Vec<Block>, Vec<Decoded>), IndexError> {
        let mut found: Vec<Option<Decoded>> = (blocks.iter())
            .map(|&block| {
                if let (Block::Literal(t), Some(map)) = (block, lits)
                    && let Some(tile) = map.get(&(self.id, t))
                {
                    return Some(Decoded::Tile(Arc::clone(tile)));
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
                    && slice.pieces_of(entry, range).next().is_some()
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
        let ambiguous = match &self.dir {
            ClusterDir::Contigs(c) => c
                .tables
                .get(entry)
                .is_some_and(|table| table.runs_in(range.clone()).next().is_some()),
            ClusterDir::Slots(_) => false,
        };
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
        self.copied_span(slot, range, true)
    }

    /// As `exact_slot_span`, from local bytes or decoded slices alone: `None` when a slice it
    /// needs is neither, or on any failure, which a read of the bases then reports.
    pub(crate) fn resident_span(&self, slot: usize, range: Range<u64>) -> Option<ExactSpan> {
        self.copied_span(slot, range, self.local).ok().flatten()
    }

    /// Slice-free certificate for `range` (entry or slot coordinates): returns
    /// `(cluster_id, tiles, count)` with `1 <= count <= 4` consecutive reference tiles ONLY when
    /// no ambiguity run overlaps `range`, every row `k0..=k1` has `CERT_EXACT`, and every internal
    /// boundary `k0+1..=k1` has `CERT_CONT`. Never decodes any `SliceIndex`.
    pub(crate) fn certified_tiles(
        &self,
        entry: usize,
        range: Range<u64>,
    ) -> Option<(u64, [usize; 4], usize)> {
        if range.is_empty() || entry >= self.entry_count {
            return None;
        }
        if let ClusterDir::Contigs(c) = &self.dir
            && c.tables
                .get(entry)
                .is_some_and(|t| t.runs_in(range.clone()).next().is_some())
        {
            return None;
        }
        let page = self.page_for(entry, self.local).ok()?;
        if matches!(self.dir, ClusterDir::Slots(_)) && entry > 0 && page.is_none() {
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
        slot: usize,
        range: Range<u64>,
        read: bool,
    ) -> Result<Option<ExactSpan>, IndexError> {
        if slot >= self.entry_count {
            return Err(IndexError::NoEntry(slot as u32));
        }
        let page = self.page_for(slot, read)?;
        if matches!(self.dir, ClusterDir::Slots(_)) && slot > 0 && page.is_none() {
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
            let pieces = slice.pieces_of(slot, &range);
            return Ok(exact_tile_span(pieces, t as u64 * self.tile, &range));
        }
        let blocks = self.slice_blocks_in(index, literals, local, slot, &range);
        let decoded = match read {
            true => self.decode_with(&blocks, page.as_deref())?,
            false => match self.cached(&blocks).into_iter().collect() {
                Some(decoded) => decoded,
                None => return Ok(None),
            },
        };
        let mut chain = Vec::new();
        for (block, data) in blocks.iter().zip(&decoded) {
            if let (Block::Slice(t, _), Decoded::Slice(slice)) = (block, data) {
                let tile_start = *t as u64 * self.tile;
                chain.extend(slice.pieces_of(slot, &range).map(|p| (*p, tile_start)));
            }
        }
        chain.sort_unstable_by_key(|(piece, _)| piece.start);
        Ok(exact_chain(&chain, &range))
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
        if matches!(self.dir, ClusterDir::Slots(_)) && slot > 0 && page.is_none() {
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
                let Some(span) = self.copied_span(slot, range, self.local)? else {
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
        slot: usize,
        range: Range<u64>,
        visit: impl FnOnce(CleanPackedView<'_>) -> T,
    ) -> Result<Option<T>, IndexError> {
        if slot == 0 || slot >= self.entry_count || range.is_empty() {
            return Ok(None);
        }
        let page = self.page_for(slot, self.local)?;
        if matches!(self.dir, ClusterDir::Slots(_)) && page.is_none() {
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
            let mut held: [Option<Arc<[u8]>>; LEND_TILES] = Default::default();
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
            let mut held: [Option<Arc<[u8]>>; LEND_TILES] = Default::default();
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
        let mut held: [Option<Arc<[u8]>>; LEND_TILES] = Default::default();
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
                self.decoded
                    .insert((self.id, Block::Rep(t)), Decoded::Tile(Arc::from(payload)));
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
    pub(crate) fn rep_tile_packed(&self, t: usize) -> Result<Arc<[u8]>, IndexError> {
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
    /// tile's slices lie together. Hints pad their windows, so ranges are cut at the entry end.
    pub(crate) fn plan_reads(&self, requests: &[(usize, Range<u64>)]) -> Vec<Range<u64>> {
        match &self.dir {
            ClusterDir::Contigs(c) => {
                let mut blocks = Vec::new();
                for &(entry, ref range) in requests {
                    let Some(bases) = c.lengths.get(entry) else {
                        continue;
                    };
                    let range = range.start..range.end.min(bases);
                    let whole =
                        bases <= WHOLE_BASES && self.decoded.contains(self.id, Block::Whole(entry));
                    if !range.is_empty() && !whole {
                        if entry == 0 {
                            let (first, last) =
                                (range.start / self.tile, (range.end - 1) / self.tile);
                            blocks.extend((first..=last).map(|t| Block::Rep(t as usize)));
                        } else {
                            blocks.extend(self.blocks_in(
                                &c.index,
                                &c.literals,
                                entry,
                                entry,
                                &range,
                            ));
                        }
                    }
                }
                blocks.sort_unstable();
                blocks.dedup();
                let stored = (blocks.into_iter())
                    .filter(|block| !self.decoded.contains(self.id, *block))
                    .map(|block| self.stored_in(block, None));
                join_ranges(stored.collect())
            }
            ClusterDir::Slots(s) => {
                let mut stored = Vec::new();
                for &(entry, ref range) in requests {
                    if entry >= self.entry_count || range.is_empty() {
                        continue;
                    }
                    if entry == 0 {
                        let range = range.start..range.end.min(s.rep_bases);
                        let whole = s.rep_bases <= WHOLE_BASES
                            && self.decoded.contains(self.id, Block::Whole(0));
                        if !range.is_empty() && !whole {
                            for t in range.start / self.tile..=(range.end - 1) / self.tile {
                                if !self.decoded.contains(self.id, Block::Rep(t as usize)) {
                                    stored.push(self.rep_at.get(t as usize));
                                }
                            }
                        }
                        continue;
                    }
                    let p = (entry - 1) / SLOT_PAGE;
                    let Some(page) = self.cached_page(p) else {
                        if p < s.page_at.len() {
                            stored.push(s.page_at.get(p));
                        }
                        continue;
                    };
                    let Ok(bases) = page.slot_len(entry) else {
                        continue;
                    };
                    let range = range.start..range.end.min(bases);
                    let whole =
                        bases <= WHOLE_BASES && self.decoded.contains(self.id, Block::Whole(entry));
                    if !range.is_empty() && !whole {
                        let local = entry - page.first_member;
                        if self.local {
                            let slices = self.slice_blocks_in(
                                &page.index,
                                &page.literals,
                                local,
                                entry,
                                &range,
                            );
                            let single = slices.len() == 1;
                            for &block in &slices {
                                if let Block::Slice(t, _) = block {
                                    if let Some(slice) = self.cached_slice(block) {
                                        if slice.pieces_of(entry, &range).next().is_some()
                                            && !self.decoded.contains(self.id, Block::Rep(t))
                                        {
                                            stored.push(self.rep_at.get(t));
                                        }
                                    } else {
                                        stored.push(self.stored_in(block, Some(&page)));
                                        if single && !self.decoded.contains(self.id, Block::Rep(t))
                                        {
                                            stored.push(self.rep_at.get(t));
                                        }
                                    }
                                }
                            }
                            for t in self.literal_tiles_in(&page.literals, local, &range) {
                                let block = Block::Literal(t);
                                if !self.decoded.contains(self.id, block) {
                                    stored.push(self.stored_in(block, Some(&page)));
                                }
                            }
                        } else {
                            for block in
                                self.blocks_in(&page.index, &page.literals, local, entry, &range)
                            {
                                if !self.decoded.contains(self.id, block) {
                                    stored.push(self.stored_in(block, Some(&page)));
                                }
                            }
                        }
                    }
                }
                join_ranges(stored)
            }
        }
    }

    /// The stored byte ranges that `read_slot` of these slot ranges needs, as for entries.
    pub(crate) fn plan_slot_reads(&self, requests: &[(usize, Range<u64>)]) -> Vec<Range<u64>> {
        self.plan_reads(requests)
    }

    /// Uncached `SlotPage` indices and stored pack-relative ranges touched by `requests`.
    pub(crate) fn missing_pages(
        &self,
        requests: &[(usize, Range<u64>)],
    ) -> Vec<(usize, Range<u64>)> {
        let ClusterDir::Slots(s) = &self.dir else {
            return Vec::new();
        };
        let mut pages = Vec::new();
        for &(entry, ref range) in requests {
            if entry == 0 || entry >= self.entry_count || range.is_empty() {
                continue;
            }
            let p = (entry - 1) / SLOT_PAGE;
            if p < s.page_at.len() && self.cached_page(p).is_none() {
                pages.push(p);
            }
        }
        pages.sort_unstable();
        pages.dedup();
        pages.into_iter().map(|p| (p, s.page_at.get(p))).collect()
    }

    /// Removes `block` from `self.flights` and publishes `decoded` to any waiting threads.
    fn resolve_flight(&self, block: Block, decoded: Decoded) {
        let flight = lock(&self.flights).remove(&block);
        if let Some(flight) = flight {
            let _ = flight.set(Some(decoded));
        }
    }

    /// Claims uncached `SlotPage`s for single-flight warming up to `budget`.
    #[allow(clippy::type_complexity)]
    pub(crate) fn claim_pages(
        self: &Arc<Self>,
        requests: &[(usize, Range<u64>)],
        used: &mut usize,
        budget: usize,
    ) -> (Vec<(usize, Range<u64>)>, WarmClaim, Vec<WarmWait>) {
        let missing = self.missing_pages(requests);
        let mut claim = WarmClaim {
            cluster: Arc::clone(self),
            blocks: Vec::new(),
        };
        let mut waits = Vec::new();
        if missing.is_empty() {
            return (missing, claim, waits);
        }
        let mut owned = Vec::with_capacity(missing.len());
        let mut flights = lock(&self.flights);
        for (page, range) in missing {
            let block = Block::Page(page);
            match flights.entry(block) {
                Entry::Occupied(entry) => waits.push(WarmWait(entry.get().clone())),
                Entry::Vacant(free) => {
                    if self.cached_page(page).is_some() {
                        continue;
                    }
                    let est = ((range.end - range.start) as usize)
                        .saturating_mul(2)
                        .max(4 << 10);
                    if used.saturating_add(est) > budget {
                        break;
                    }
                    *used += est;
                    free.insert(Flight::default());
                    claim.blocks.push(block);
                    owned.push((page, range));
                }
            }
        }
        (owned, claim, waits)
    }

    /// Decodes a pre-fetched `SlotPage` into `DecodedCache` and resolves any flight for it.
    pub(crate) fn install_page(&self, page: usize, stored: &[u8]) {
        if let Some(decoded) = self.cached_page(page) {
            self.resolve_flight(Block::Page(page), Decoded::Page(decoded));
            return;
        }
        if let Ok(decoded) = self.decode_page(page, stored) {
            self.decoded.insert(
                (self.id, Block::Page(page)),
                Decoded::Page(Arc::clone(&decoded)),
            );
            self.resolve_flight(Block::Page(page), Decoded::Page(decoded));
        }
    }

    /// Reads and caches `SlotPage` `page` via one positional read and resolves any flight.
    pub(crate) fn warm_page(&self, page: usize) {
        let ClusterDir::Slots(s) = &self.dir else {
            return;
        };
        if page >= s.page_at.len() {
            return;
        }
        if let Some(decoded) = self.cached_page(page) {
            self.resolve_flight(Block::Page(page), Decoded::Page(decoded));
            return;
        }
        let range = s.page_at.get(page);
        let mut buf = vec![0u8; (range.end - range.start) as usize];
        if self.source.read_exact_at(range.start, &mut buf).is_ok() {
            self.install_page(page, &buf);
        }
    }

    /// Uncached slice blocks touched by `requests`: `(tile, group, page_idx, stored_range)`.
    pub(crate) fn missing_slices(
        &self,
        requests: &[(usize, Range<u64>)],
    ) -> Vec<(usize, usize, Option<usize>, Range<u64>)> {
        let mut items = Vec::new();
        for &(entry, ref range) in requests {
            if entry == 0 || entry >= self.entry_count || range.is_empty() {
                continue;
            }
            let (page_idx, page) = match &self.dir {
                ClusterDir::Contigs(_) => (None, None),
                ClusterDir::Slots(_) => {
                    let p = (entry - 1) / SLOT_PAGE;
                    let Some(page) = self.cached_page(p) else {
                        continue;
                    };
                    (Some(p), Some(page))
                }
            };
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

    /// Claims uncached slices for single-flight warming up to `budget`.
    #[allow(clippy::type_complexity)]
    pub(crate) fn claim_slices(
        self: &Arc<Self>,
        requests: &[(usize, Range<u64>)],
        used: &mut usize,
        budget: usize,
    ) -> (
        Vec<(usize, usize, Option<usize>, Range<u64>)>,
        WarmClaim,
        Vec<WarmWait>,
    ) {
        let missing = self.missing_slices(requests);
        let mut claim = WarmClaim {
            cluster: Arc::clone(self),
            blocks: Vec::new(),
        };
        let mut waits = Vec::new();
        if missing.is_empty() {
            return (missing, claim, waits);
        }
        let mut owned = Vec::with_capacity(missing.len());
        let mut flights = lock(&self.flights);
        for (tile, group, page_idx, range) in missing {
            let block = Block::Slice(tile, group);
            match flights.entry(block) {
                Entry::Occupied(entry) => waits.push(WarmWait(entry.get().clone())),
                Entry::Vacant(free) => {
                    if self.cached_slice(block).is_some() {
                        continue;
                    }
                    let est = ((range.end - range.start) as usize)
                        .saturating_mul(2)
                        .max(2 << 10);
                    if used.saturating_add(est) > budget {
                        break;
                    }
                    *used += est;
                    free.insert(Flight::default());
                    claim.blocks.push(block);
                    owned.push((tile, group, page_idx, range));
                }
            }
        }
        (owned, claim, waits)
    }

    /// Decodes a pre-fetched slice block into `DecodedCache::meta` and resolves any flight.
    pub(crate) fn install_slice(
        &self,
        tile: usize,
        group: usize,
        page_idx: Option<usize>,
        stored: &[u8],
    ) {
        let block = Block::Slice(tile, group);
        if let Some(slice) = self.cached_slice(block) {
            self.resolve_flight(block, Decoded::Slice(slice));
            return;
        }
        let page = match page_idx {
            Some(p) => match self.cached_page(p) {
                Some(page) => Some(page),
                None => return,
            },
            None => None,
        };
        if let Ok(slice) = SliceIndex::decode(self, (tile, group), stored, page.as_deref()) {
            self.decoded
                .insert((self.id, block), Decoded::Slice(Arc::clone(&slice)));
            self.resolve_flight(block, Decoded::Slice(slice));
        }
    }

    /// Exact uncached `Rep` (`is_lit == false`) and `Literal` (`is_lit == true`) tiles referenced
    /// by `requests` from resident `SlotPage` and `SliceIndex` metadata: `(is_lit, tile, range)`.
    pub(crate) fn needed_tiles(
        &self,
        requests: &[(usize, Range<u64>)],
    ) -> Vec<(bool, usize, Range<u64>)> {
        let mut tiles = Vec::new();
        for &(entry, ref range) in requests {
            if entry >= self.entry_count || range.is_empty() {
                continue;
            }
            let page = match &self.dir {
                ClusterDir::Contigs(_) => None,
                ClusterDir::Slots(_) if entry == 0 => None,
                ClusterDir::Slots(_) => match self.cached_page((entry - 1) / SLOT_PAGE) {
                    Some(page) => Some(page),
                    None => continue,
                },
            };
            let Ok(bases) = self.slot_bases(entry, page.as_deref()) else {
                continue;
            };
            let range = range.start..range.end.min(bases);
            if range.is_empty() {
                continue;
            }
            if entry == 0 {
                for t in range.start / self.tile..=(range.end - 1) / self.tile {
                    let t = t as usize;
                    if !self.decoded.contains(self.id, Block::Rep(t)) {
                        tiles.push((false, t, self.rep_at.get(t)));
                    }
                }
                continue;
            }
            let Ok((index, literals, local)) = self.member_tables(entry, page.as_deref()) else {
                continue;
            };
            for block in self.slice_blocks_in(index, literals, local, entry, &range) {
                if let (Block::Slice(t, _), Some(slice)) = (block, self.cached_slice(block))
                    && slice.pieces_of(entry, &range).next().is_some()
                    && !self.decoded.contains(self.id, Block::Rep(t))
                {
                    tiles.push((false, t, self.rep_at.get(t)));
                }
            }
            for t in self.literal_tiles_in(literals, local, &range) {
                if !self.decoded.contains(self.id, Block::Literal(t)) {
                    tiles.push((true, t, self.lit_tiles.get(t)));
                }
            }
        }
        tiles.sort_unstable_by_key(|&(is_lit, t, _)| (is_lit, t));
        tiles.dedup_by_key(|item| (item.0, item.1));
        tiles
    }

    /// Claims uncached `Rep` and `Literal` tiles for single-flight warming up to `lit_cap`.
    #[allow(clippy::type_complexity)]
    pub(crate) fn claim_tiles(
        self: &Arc<Self>,
        requests: &[(usize, Range<u64>)],
        lit_budget: &mut usize,
        lit_cap: usize,
    ) -> (
        Vec<(bool, usize, Range<u64>)>,
        WarmClaim,
        Vec<(bool, usize, WarmWait)>,
    ) {
        let needed = self.needed_tiles(requests);
        let mut claim = WarmClaim {
            cluster: Arc::clone(self),
            blocks: Vec::new(),
        };
        let mut waits = Vec::new();
        if needed.is_empty() {
            return (needed, claim, waits);
        }
        let mut owned = Vec::with_capacity(needed.len());
        let mut flights = lock(&self.flights);
        for (is_lit, tile, range) in needed {
            let block = if is_lit {
                Block::Literal(tile)
            } else {
                Block::Rep(tile)
            };
            match flights.entry(block) {
                Entry::Occupied(entry) => waits.push((is_lit, tile, WarmWait(entry.get().clone()))),
                Entry::Vacant(free) => {
                    if self.decoded.contains(self.id, block) {
                        continue;
                    }
                    if is_lit {
                        let est = ((range.end - range.start) as usize).max(8 << 10);
                        if lit_budget.saturating_add(est) > lit_cap {
                            continue;
                        }
                        *lit_budget += est;
                    }
                    free.insert(Flight::default());
                    claim.blocks.push(block);
                    owned.push((is_lit, tile, range));
                }
            }
        }
        (owned, claim, waits)
    }

    /// Decodes one pre-fetched `Rep` or `Literal` tile; caches `Rep` (and repeat `Literal`) tiles
    /// in `DecodedCache::tiles`, returning decoded `Literal` tiles for temporary entry holding.
    pub(crate) fn decode_tile_block(
        &self,
        is_lit: bool,
        tile: usize,
        stored: &[u8],
    ) -> Option<Arc<[u8]>> {
        let block = if is_lit {
            Block::Literal(tile)
        } else {
            Block::Rep(tile)
        };
        if let Some(Decoded::Tile(packed)) = self.decoded.get_block(self.id, block) {
            self.resolve_flight(block, Decoded::Tile(Arc::clone(&packed)));
            return is_lit.then_some(packed);
        }
        let bases = if is_lit {
            (self.lit_total - tile as u64 * self.tile).min(self.tile)
        } else {
            self.tile_bases(tile)
        };
        let models = self.models().ok()?;
        let packed = decode_tile_models(stored, bases as usize, models).ok()?;
        if packed.len() as u64 != bases.div_ceil(4) {
            return None;
        }
        let arc: Arc<[u8]> = packed.into();
        if !is_lit || self.decoded.touch_super(self.id, 1, tile) {
            self.decoded
                .insert((self.id, block), Decoded::Tile(Arc::clone(&arc)));
        }
        self.resolve_flight(block, Decoded::Tile(Arc::clone(&arc)));
        is_lit.then_some(arc)
    }

    /// The blocks of one entry range, sorted, found in the resident directory alone.
    #[cfg(test)]
    fn blocks(&self, entry: usize, range: &Range<u64>) -> Vec<Block> {
        if entry == 0 {
            let (first, last) = (range.start / self.tile, (range.end - 1) / self.tile);
            return (first..=last).map(|t| Block::Rep(t as usize)).collect();
        }
        let dir = self.contigs_dir();
        self.blocks_in(&dir.index, &dir.literals, entry, entry, range)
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

    /// The stored range of a block, consulting `page` for slices of a slot pack.
    #[cfg(test)]
    fn stored(&self, block: Block) -> Range<u64> {
        self.stored_in(block, None)
    }

    fn stored_in(&self, block: Block, page: Option<&SlotPage>) -> Range<u64> {
        match block {
            Block::Page(p) => match &self.dir {
                ClusterDir::Slots(s) if p < s.page_at.len() => s.page_at.get(p),
                _ => 0..0,
            },
            Block::Rep(t) => self.rep_at.get(t),
            Block::Slice(t, group) => match (&self.dir, page) {
                (ClusterDir::Contigs(c), _) => c
                    .slices
                    .find(t, group)
                    .map_or(0..0, |at| c.slices.stored(at)),
                (ClusterDir::Slots(_), Some(p)) => p.slices.find(t, group).unwrap_or(0..0),
                (ClusterDir::Slots(_), None) => 0..0,
            },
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
        page: Option<&SlotPage>,
    ) -> Result<Arc<SliceIndex>, IndexError> {
        let decoded = self.decode_with(&[block], page)?;
        match decoded.into_iter().next() {
            Some(Decoded::Slice(slice)) => Ok(slice),
            _ => Err(layout_wrong()),
        }
    }

    /// The decoded blocks, from the cache or read in one request of joined ranges and decoded.
    #[cfg(test)]
    fn decode(&self, blocks: &[Block]) -> Result<Vec<Decoded>, IndexError> {
        self.decode_with(blocks, None)
    }

    fn decode_with(
        &self,
        blocks: &[Block],
        page: Option<&SlotPage>,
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
        page: Option<&SlotPage>,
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
                self.decoded.insert((self.id, block), data.clone());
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
        page: Option<&SlotPage>,
        mut put: impl FnMut(Block, Decoded),
    ) -> Result<(), IndexError> {
        let mut lent = 0;
        if use_mmap(self.source.as_ref()) {
            for &block in blocks {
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
        page: Option<&SlotPage>,
    ) -> Result<Decoded, IndexError> {
        let bases = match block {
            Block::Page(p) => return self.decode_page(p, stored).map(Decoded::Page),
            Block::Slice(t, group) => {
                return SliceIndex::decode(self, (t, group), stored, page).map(Decoded::Slice);
            }
            Block::Whole(_) | Block::Super(_, _) => return Err(layout_wrong()),
            Block::Rep(t) => self.tile_bases(t),
            Block::Literal(at) => (self.lit_total - at as u64 * self.tile).min(self.tile),
        };
        let models = self.models()?;
        let packed = decode_tile_models(stored, bases as usize, models)?;
        if packed.len() as u64 != bases.div_ceil(4) {
            return Err(layout_wrong());
        }
        Ok(Decoded::Tile(packed.into()))
    }

    /// Reads all blocks in one request of joined ranges, so they arrive in one round trip.
    fn fetch_with(&self, blocks: &[Block], page: Option<&SlotPage>) -> Result<Fetched, IndexError> {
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
                parts.extend(pieces.map(|p| (p.start.max(range.start), Part::Piece(index, *p))));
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
                Part::Piece(index, piece) => {
                    let (Block::Slice(t, _), Decoded::Slice(slice)) =
                        (blocks[index], &decoded[index])
                    else {
                        return Err(layout_wrong());
                    };
                    let found = blocks.binary_search(&Block::Rep(t));
                    let Some(Decoded::Tile(tile)) = found.ok().map(|index| &decoded[index]) else {
                        return Err(layout_wrong());
                    };
                    let end = range.end.min(piece.start + u64::from(piece.length));
                    let window = start - piece.start..end - piece.start;
                    let script = (slice.script(&piece), &slice.inserted[..]);
                    append_piece(tile, &piece, script, window, out);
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

/// Decodes a raw or zstd-compressed serialized `ModelBank` into its tile models.
fn parse_model_bytes(bytes: &[u8], compressed: bool) -> Result<Vec<MarkovModel>, IndexError> {
    if bytes.is_empty() {
        return Ok(Vec::new());
    }
    let wrong = layout_wrong;
    let raw = if compressed {
        std::borrow::Cow::Owned(zstd_decompress(bytes, 16 << 10).map_err(|_| wrong())?)
    } else {
        std::borrow::Cow::Borrowed(bytes)
    };
    let (bank, used) = ModelBank::from_bytes(&raw).map_err(|_| wrong())?;
    if used != raw.len() {
        return Err(wrong());
    }
    Ok(bank.into_models())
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

/// One part of a member read: a piece of the slice at a block index, or a literal span.
enum Part {
    Piece(usize, Placed),
    Literal(usize),
}

/// Shards of a decoded block cache; inserts past one shard cap are skipped.
const DECODED_SHARDS: usize = 16;
/// 64-bit words in the lazy 2-touch sketch (`65,536` bits = 8 KiB) gating compressed sub-chunk admission.
const TOUCH_WORDS: usize = 1_024;
const L0_SLOTS: usize = 64;

/// Weak reference mirror of `Decoded` for the lock-free thread-local L0 cache; never pins memory.
enum WeakDecoded {
    Page(Weak<SlotPage>),
    Tile(Weak<[u8]>),
    Slice(Weak<SliceIndex>),
    Whole(Weak<[Arc<[u8]>]>),
}

impl WeakDecoded {
    fn from_decoded(data: &Decoded) -> Self {
        match data {
            Decoded::Page(p) => Self::Page(Arc::downgrade(p)),
            Decoded::Tile(t) => Self::Tile(Arc::downgrade(t)),
            Decoded::Slice(s) => Self::Slice(Arc::downgrade(s)),
            Decoded::Whole(w) => Self::Whole(Arc::downgrade(w)),
        }
    }

    fn upgrade(&self) -> Option<Decoded> {
        match self {
            Self::Page(p) => p.upgrade().map(Decoded::Page),
            Self::Tile(t) => t.upgrade().map(Decoded::Tile),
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
/// hot tile traffic cannot evict `SlotPage` or `SliceIndex` tables within one shared budget.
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
    pub(super) fn get_super(&self, shard: u64, entry: u32, sb: usize) -> Option<Arc<[u8]>> {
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
    pub(super) fn put_super(&self, shard: u64, entry: u32, sb: usize, data: Arc<[u8]>) {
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

/// Like `exact_chain`, over sorted pieces of one reference tile starting at `tile_start`.
fn exact_tile_span<'a>(
    mut pieces: impl Iterator<Item = &'a Placed>,
    tile_start: u64,
    range: &Range<u64>,
) -> Option<ExactSpan> {
    let first = pieces.next()?;
    if first.script != 0 || first.start > range.start {
        return None;
    }
    let reverse = first.flags & REVERSE != 0;
    let pos = |piece: &Placed, at: u64| {
        let rep = tile_start + u64::from(piece.rep_start);
        match reverse {
            true => rep + u64::from(piece.rep_length) - 1 - (at - piece.start),
            false => rep + (at - piece.start),
        }
    };
    let start_rep = pos(first, range.start);
    let end = (first.start + u64::from(first.length)).min(range.end);
    let mut expect = end;
    let mut last = pos(first, end - 1);
    if expect != range.end {
        for piece in pieces {
            let p_end = piece.start + u64::from(piece.length);
            let ends = (piece.start.max(range.start), p_end.min(range.end));
            if piece.script != 0 || (piece.flags & REVERSE != 0) != reverse || ends.0 != expect {
                return None;
            }
            let here = pos(piece, ends.0);
            let next = if reverse {
                last.wrapping_sub(1)
            } else {
                last + 1
            };
            if next != here {
                return None;
            }
            (expect, last) = (ends.1, pos(piece, ends.1 - 1));
        }
        if expect != range.end {
            return None;
        }
    }
    Some(match reverse {
        true => ExactSpan {
            reverse,
            start: last,
            end: start_rep + 1,
        },
        false => ExactSpan {
            reverse,
            start: start_rep,
            end: last + 1,
        },
    })
}

/// The reference bases that a chain of pieces (sorted, with the start of their tile) copies
/// for member bases `range`, if they are exact, on one strand and follow each other.
fn exact_chain(chain: &[(Placed, u64)], range: &Range<u64>) -> Option<ExactSpan> {
    let (first, _) = chain.first()?;
    let reverse = first.flags & REVERSE != 0;
    // The reference position of a member base inside a piece.
    let position = |(piece, tile): &(Placed, u64), at: u64| {
        let rep = tile + u64::from(piece.rep_start);
        match reverse {
            true => rep + u64::from(piece.rep_length) - 1 - (at - piece.start),
            false => rep + (at - piece.start),
        }
    };
    let mut expect = range.start;
    let mut last: Option<u64> = None;
    for link in chain {
        let piece = &link.0;
        let end = piece.start + u64::from(piece.length);
        let ends = (piece.start.max(range.start), end.min(range.end));
        if piece.script != 0 || (piece.flags & REVERSE != 0) != reverse || ends.0 != expect {
            return None;
        }
        let here = position(link, ends.0);
        let next = last.map(|at| if reverse { at.wrapping_sub(1) } else { at + 1 });
        if next.is_some_and(|next| next != here) {
            return None;
        }
        (expect, last) = (ends.1, Some(position(link, ends.1 - 1)));
    }
    if expect != range.end {
        return None;
    }
    let (start, end) = (position(&chain[0], range.start), last?);
    Some(match reverse {
        true => ExactSpan {
            reverse,
            start: end,
            end: start + 1,
        },
        false => ExactSpan {
            reverse,
            start,
            end: end + 1,
        },
    })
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

/// What describes the entries of a cluster beyond their placement, one kind for all of them:
/// the contigs of whole entries, or the bases of each clean sequence of a slot pack.
#[derive(Serialize, Deserialize)]
enum Shapes {
    Contigs(Vec<ContigMeta>),
    Slots(Vec<u64>),
}

impl Shapes {
    fn new(form: Form) -> Self {
        match form {
            Form::Contigs => Self::Contigs(Vec::new()),
            Form::Slots => Self::Slots(Vec::new()),
        }
    }

    fn push(&mut self, shape: Shape) -> Result<(), IndexError> {
        match (self, shape) {
            (Self::Contigs(metas), Shape::Contigs(meta, _)) => metas.push(meta),
            (Self::Slots(bases), Shape::Slot(length)) => bases.push(length),
            _ => return Err(layout_wrong()),
        }
        Ok(())
    }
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

    fn split_names(self) -> (Self, Vec<Vec<u8>>) {
        match self {
            Self::Contigs(meta, chunks) => (Self::Contigs(meta, Vec::new()), chunks),
            Self::Slot(len) => (Self::Slot(len), Vec::new()),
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

/// The directory block: layout settings, stored bytes of every block, and the entries.
#[derive(Serialize, Deserialize)]
struct Directory {
    tile_bases: u32,
    group: u32,
    /// Bases of the shared reference: the representative, then the new bases of members.
    reference: u64,
    /// Per reference tile: its stored bytes, raw-tile bitset, and nonempty slice count.
    rep_tiles: Vec<u32>,
    raw_rep_bits: Vec<u8>,
    slice_counts: Vec<u32>,
    /// The member groups of the nonempty slices of each tile that lacks some group: the first
    /// absolute, then positive steps. Then the stored bytes of every slice, never zero.
    slice_groups: Vec<u32>,
    slice_bytes: Vec<u32>,
    /// Stored bytes of every pooled literal tile after all reference tiles and slices.
    literal_tiles: Vec<u32>,
    /// Stored bytes of trailing 64-contig name chunks after literal tiles (empty in slot packs).
    name_chunks: Vec<u32>,
    /// Optional serialized shared `MarkovModel` for reference and literal tiles.
    markov_model: Vec<u8>,
    /// Entry shapes first so lengths are known before decoding columnar tile and literal streams.
    shapes: Shapes,
    /// Per `INDEX_BASES` row of entries 1..N: number of reference tiles.
    row_counts: Vec<u32>,
    /// Flattened reference tile ids: row firsts are zigzag-delta from previous row; rest are steps.
    tile_steps: Vec<u32>,
    /// Packed 2-bit slice-free certificate per `INDEX_BASES` row (`total_rows.div_ceil(4)` bytes).
    row_certs: Vec<u8>,
    /// Per entry 1..N: number of literal spans (entry 0 always has 0).
    lit_counts: Vec<u32>,
    /// Per literal span: length in bases.
    lit_lens: Vec<u64>,
    /// Per literal span: 0 = at 0, 1 = ends at entry length, 2+gap = gap after previous span.
    lit_pos: Vec<u64>,
}

/// Compact root header of a `Form::Slots` pack (~1-4 KiB resident); 256-slot pages stay lazy.
#[derive(Serialize, Deserialize)]
struct PackHeader {
    tile_bases: u32,
    group: u32,
    reference: u64,
    rep_bases: u64,
    entry_count: u32,
    lit_total: u64,
    page_sizes: Vec<u32>,
    rep_tiles: Vec<u32>,
    rep_slice_bytes: Vec<u32>,
    raw_rep_bits: Vec<u8>,
    literal_tiles: Vec<u32>,
    model_zstd: Vec<u8>,
}

/// Serialized body of one lazy 256-slot `SlotPage` block.
#[derive(Serialize, Deserialize)]
struct SlotPageSer {
    pool_base: u64,
    lengths: Vec<u64>,
    row_counts: Vec<u32>,
    tile_steps: Vec<u32>,
    row_certs: Vec<u8>,
    lit_counts: Vec<u32>,
    lit_lens: Vec<u64>,
    lit_pos: Vec<u64>,
    slice_tiles: Vec<u32>,
    slice_groups: Vec<u32>,
    slice_offs: Vec<u64>,
    slice_lens: Vec<u32>,
}

/// The postcard variant of `Shapes::Contigs`.
const SHAPES_CONTIGS: u32 = 0;

/// The postcard values of a directory that are not read yet, taken in the order of its fields.
struct Values<'a>(&'a [u8]);

impl<'a> Values<'a> {
    #[inline(always)]
    fn long(&mut self) -> Result<u64, IndexError> {
        // Most values are tile steps and counts of one or two bytes.
        let (value, used) = match *self.0 {
            [low, ..] if low < 0x80 => (u64::from(low), 1),
            [low, high, ..] if high < 0x80 => (u64::from(low & 0x7f) | u64::from(high) << 7, 2),
            _ => u64::decode_var(self.0).ok_or_else(layout_wrong)?,
        };
        self.0 = &self.0[used..];
        Ok(value)
    }

    #[inline(always)]
    fn short(&mut self) -> Result<u32, IndexError> {
        u32::try_from(self.long()?).map_err(|_| layout_wrong())
    }

    /// The length of a list. Each item takes a byte at least, so damage reserves no more.
    fn count(&mut self) -> Result<usize, IndexError> {
        let count = self.long()?;
        match count <= self.0.len() as u64 {
            true => Ok(count as usize),
            false => Err(layout_wrong()),
        }
    }

    fn list(&mut self) -> Result<Vec<u32>, IndexError> {
        let count = self.count()?;
        let mut items = Vec::with_capacity(count);
        for _ in 0..count {
            items.push(self.short()?);
        }
        Ok(items)
    }

    fn bytes(&mut self) -> Result<&'a [u8], IndexError> {
        let count = self.count()?;
        self.take(count)
    }

    /// The next `length` bytes.
    fn take(&mut self, length: usize) -> Result<&'a [u8], IndexError> {
        let (bytes, rest) = self.0.split_at_checked(length).ok_or_else(layout_wrong)?;
        self.0 = rest;
        Ok(bytes)
    }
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
    /// Decodes columnar `row_counts`, `tile_steps`, and `row_certs` for `lengths[len_range]` with
    /// `pad_zero` leading empty entries (1 for whole-entry clusters, 0 for slot pages).
    fn decode_from(
        values: &mut Values<'_>,
        lengths: &Lengths,
        len_range: Range<usize>,
        pad_zero: usize,
        tiles: usize,
    ) -> Result<Self, IndexError> {
        let wrong = layout_wrong;
        let expected = len_range
            .end
            .checked_sub(len_range.start)
            .ok_or_else(wrong)?;
        let entries = pad_zero + expected;
        let mut firsts = CompactU32::with_capacity(entries + 1);
        for _ in 0..pad_zero {
            firsts.push(0);
        }
        let mut total_rows = 0u64;
        for len_idx in len_range {
            firsts.push(u32::try_from(total_rows).map_err(|_| wrong())?);
            total_rows = total_rows
                .checked_add(lengths.at(len_idx).div_ceil(INDEX_BASES))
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
                let next = ascending(Some(prev), values.short()?)
                    .filter(|&t| (t as usize) < tiles)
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

    fn decode(
        values: &mut Values<'_>,
        lengths: &Lengths,
        tiles: usize,
    ) -> Result<Self, IndexError> {
        Self::decode_from(values, lengths, 1..lengths.len(), 1, tiles)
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

/// Compact (`u16` group + `u32` offset relative to `base`) or wide storage of slice entries.
enum SliceEntries {
    Small {
        base: u64,
        groups: Vec<u16>,
        starts: Vec<u32>,
        lengths: Vec<u32>,
    },
    Large {
        groups: Vec<u32>,
        starts: Vec<u64>,
        lengths: Vec<u32>,
    },
}

/// The nonempty slices of each reference tile: tile t holds `rows[t]..rows[t + 1]`, with their
/// member groups ascending, stored starts and stored lengths.
struct SliceTable {
    rows: Vec<u32>,
    entries: SliceEntries,
}

impl SliceTable {
    fn with_capacity(tiles: usize, slices: usize, base: u64, compact: bool) -> Self {
        let mut rows = Vec::with_capacity(tiles + 1);
        rows.push(0);
        let entries = if compact {
            SliceEntries::Small {
                base,
                groups: Vec::with_capacity(slices),
                starts: Vec::with_capacity(slices),
                lengths: Vec::with_capacity(slices),
            }
        } else {
            SliceEntries::Large {
                groups: Vec::with_capacity(slices),
                starts: Vec::with_capacity(slices),
                lengths: Vec::with_capacity(slices),
            }
        };
        Self { rows, entries }
    }

    /// Adds a slice of the current tile.
    fn push(&mut self, group: u32, start: u64, length: u32) -> Result<(), IndexError> {
        match &mut self.entries {
            SliceEntries::Small {
                base,
                groups,
                starts,
                lengths,
            } => {
                let g = u16::try_from(group).map_err(|_| layout_wrong())?;
                let rel = start
                    .checked_sub(*base)
                    .and_then(|d| u32::try_from(d).ok())
                    .ok_or_else(layout_wrong)?;
                groups.push(g);
                starts.push(rel);
                lengths.push(length);
            }
            SliceEntries::Large {
                groups,
                starts,
                lengths,
            } => {
                groups.push(group);
                starts.push(start);
                lengths.push(length);
            }
        }
        Ok(())
    }

    fn len(&self) -> usize {
        match &self.entries {
            SliceEntries::Small { groups, .. } => groups.len(),
            SliceEntries::Large { groups, .. } => groups.len(),
        }
    }

    #[cfg(test)]
    fn group_at(&self, at: usize) -> u32 {
        match &self.entries {
            SliceEntries::Small { groups, .. } => u32::from(groups[at]),
            SliceEntries::Large { groups, .. } => groups[at],
        }
    }

    #[cfg(test)]
    fn length_at(&self, at: usize) -> u32 {
        match &self.entries {
            SliceEntries::Small { lengths, .. } => lengths[at],
            SliceEntries::Large { lengths, .. } => lengths[at],
        }
    }

    /// Ends the slices of the current tile.
    fn close_tile(&mut self) {
        self.rows.push(self.len() as u32);
    }

    /// The place in the directory of the slice of tile `t` and member group `group`, if stored.
    fn find(&self, t: usize, group: usize) -> Option<usize> {
        let (from, to) = (*self.rows.get(t)? as usize, *self.rows.get(t + 1)? as usize);
        match &self.entries {
            SliceEntries::Small { groups, .. } => {
                let g = u16::try_from(group).ok()?;
                groups[from..to].binary_search(&g).ok().map(|at| from + at)
            }
            SliceEntries::Large { groups, .. } => {
                let g = u32::try_from(group).ok()?;
                groups[from..to].binary_search(&g).ok().map(|at| from + at)
            }
        }
    }

    fn stored(&self, at: usize) -> Range<u64> {
        match &self.entries {
            SliceEntries::Small {
                base,
                starts,
                lengths,
                ..
            } => {
                let start = *base + u64::from(starts[at]);
                start..start + u64::from(lengths[at])
            }
            SliceEntries::Large {
                starts, lengths, ..
            } => starts[at]..starts[at] + u64::from(lengths[at]),
        }
    }

    fn shrink(&mut self) {
        self.rows.shrink_to_fit();
        match &mut self.entries {
            SliceEntries::Small {
                groups,
                starts,
                lengths,
                ..
            } => {
                groups.shrink_to_fit();
                starts.shrink_to_fit();
                lengths.shrink_to_fit();
            }
            SliceEntries::Large {
                groups,
                starts,
                lengths,
            } => {
                groups.shrink_to_fit();
                starts.shrink_to_fit();
                lengths.shrink_to_fit();
            }
        }
    }

    fn resident_bytes(&self) -> usize {
        let entries = match &self.entries {
            SliceEntries::Small {
                groups,
                starts,
                lengths,
                ..
            } => capacity_bytes(groups) + capacity_bytes(starts) + capacity_bytes(lengths),
            SliceEntries::Large {
                groups,
                starts,
                lengths,
            } => capacity_bytes(groups) + capacity_bytes(starts) + capacity_bytes(lengths),
        };
        capacity_bytes(&self.rows) + entries
    }

    /// Checks that every slice a member's tile lists need is stored, and that every stored
    /// slice is needed: a missing slice would lose pieces, an extra one is damage.
    #[cfg(test)]
    fn check_required(&self, index: &TileIndex, group: usize) -> Result<(), IndexError> {
        let mut used = vec![false; self.len()];
        // Entries ascend by group as do the slices of a tile, so each tile keeps its place.
        let mut next = self.rows.clone();
        for entry in 1..index.firsts.len().saturating_sub(1) {
            let group = ((entry - 1) / group) as u32;
            for t in index.all(entry).iter() {
                let (at, end) = (&mut next[t as usize], self.rows[t as usize + 1]);
                while *at < end && self.group_at(*at as usize) < group {
                    *at += 1;
                }
                if *at == end || self.group_at(*at as usize) != group {
                    return Err(slices_wrong());
                }
                used[*at as usize] = true;
            }
        }
        match used.contains(&false) {
            true => Err(slices_wrong()),
            false => Ok(()),
        }
    }
}

/// The next value of an ascending list stored as its first value, then positive steps.
fn ascending(last: Option<u32>, step: u32) -> Option<u32> {
    match last {
        None => Some(step),
        Some(last) if step > 0 => last.checked_add(step),
        Some(_) => None,
    }
}

/// The pieces of one reference tile and one member group, with their deduplicated edit scripts.
/// Script 0 is the exact copy and is not stored.
#[derive(Default)]
struct Slice {
    scripts: Vec<Vec<Edit>>,
    pieces: Vec<Piece>,
}

/// Piece tags above the flags: an exact copy, a script stored after its piece, or the script
/// stored with an earlier piece, by its number plus this.
const TAG_SHIFT: u32 = 3;
const TAG_EXACT: u64 = 0;
const TAG_INLINE: u64 = 1;

impl Slice {
    /// The stored form before the block codec: the piece count, then per piece the steps of
    /// its member, its entry offset, length, reference start step, reference length less length
    /// and a tag of flags and script.
    fn encode(&self) -> Vec<u8> {
        let mut out = Vec::with_capacity(16 * self.pieces.len());
        put(&mut out, self.pieces.len() as u64);
        let mut stored = vec![0u64; self.scripts.len()];
        let (mut written, mut last) = (0u64, Piece::default());
        for piece in &self.pieces {
            put(
                &mut out,
                zigzag(i64::from(piece.member) - i64::from(last.member)),
            );
            let same = piece.member == last.member;
            let end = last.offset + u64::from(last.length);
            match same {
                true => put(&mut out, zigzag(piece.offset as i64 - end as i64)),
                false => put(&mut out, piece.offset),
            }
            put(&mut out, u64::from(piece.length));
            put(
                &mut out,
                zigzag(i64::from(piece.rep_start) - i64::from(last.rep_start)),
            );
            put(
                &mut out,
                zigzag(i64::from(piece.rep_length) - i64::from(piece.length)),
            );
            let flags = u64::from(piece.flags);
            let id = piece.script as usize;
            let kind = match id {
                0 => TAG_EXACT,
                _ if stored[id - 1] > 0 => TAG_INLINE + stored[id - 1],
                _ => {
                    written += 1;
                    stored[id - 1] = written;
                    TAG_INLINE
                }
            };
            put(&mut out, kind << TAG_SHIFT | flags);
            if kind == TAG_INLINE {
                put_script(&mut out, &self.scripts[id - 1]);
            }
            last = piece.clone();
        }
        out
    }
}

/// Edit heads: transitions (`xor == 2`) use bit 0 clear (`skip << 1`, 1 byte for skip 0..64);
/// other edits set bit 0 and use bits 1..3 for transversion xor (1/5), Del (3), and Ins (7).
const HEAD_TV1: u64 = 1;
const HEAD_DEL: u64 = 3;
const HEAD_TV3: u64 = 5;
const HEAD_INS: u64 = 7;

/// Appends the edit count of a script, then each edit as one head and, for a deletion or an
/// insertion, its length and inserted bases at two bits each.
fn put_script(out: &mut Vec<u8>, script: &[Edit]) {
    put(out, script.len() as u64);
    for edit in script {
        match edit {
            Edit::Snp { skip, xor: 2 } => put(out, u64::from(*skip) << 1),
            Edit::Snp { skip, xor: 1 } => put(out, u64::from(*skip) << 3 | HEAD_TV1),
            Edit::Snp { skip, xor: 3 } => put(out, u64::from(*skip) << 3 | HEAD_TV3),
            Edit::Snp { skip, xor } => {
                debug_assert!((1..=3).contains(xor), "invalid snp xor {xor}");
                put(out, u64::from(*skip) << 1);
            }
            Edit::Del { skip, length } => {
                put(out, u64::from(*skip) << 3 | HEAD_DEL);
                put(out, u64::from(*length));
            }
            Edit::Ins {
                skip,
                length,
                packed,
            } => {
                put(out, u64::from(*skip) << 3 | HEAD_INS);
                put(out, u64::from(*length));
                out.extend_from_slice(packed);
            }
        }
    }
}

/// The parts of a stored slice: its pieces (in tests), the steps of its scripts in order of
/// first use, where each script ends among them, and the inserted bases at two bits each.
#[derive(Default)]
struct Parsed {
    #[cfg(test)]
    pieces: Vec<Piece>,
    steps: Vec<Step>,
    ends: Vec<u32>,
    sums: Vec<(u64, u64)>,
    inserted: Vec<u8>,
}

/// Compact 8-byte decoded edit step stored in `SliceIndex::steps`. Top 2 bits of `head` encode
/// kind (`0` = Snp, `1` = Del, `2` = compact Ins with 20b skip/10b len, `3` = 2-word wide Ins).
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct Step {
    head: u32,
    val: u32,
}

const STEP_SNP: u32 = 0 << 30;
const STEP_DEL: u32 = 1 << 30;
const STEP_INS: u32 = 2 << 30;
const STEP_WIDE: u32 = 3 << 30;
const STEP_KIND: u32 = 3 << 30;
const STEP_SKIP_MAX: u32 = (1 << 30) - 1;
const INS_SKIP_MAX: u32 = (1 << 20) - 1;
const INS_LEN_MAX: u32 = (1 << 10) - 1;

/// Unpacked edit operation yielded by iterating compact `Step` records.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum StepOp {
    Snp { skip: u32, xor: u8 },
    Del { skip: u32, length: u32 },
    Ins { skip: u32, length: u32, at: u32 },
}

impl Step {
    fn push_snp(out: &mut Vec<Self>, skip: u32, xor: u8) -> Result<(), IndexError> {
        if skip > STEP_SKIP_MAX {
            return Err(layout_wrong());
        }
        out.push(Self {
            head: STEP_SNP | skip,
            val: u32::from(xor),
        });
        Ok(())
    }

    fn push_del(out: &mut Vec<Self>, skip: u32, length: u32) -> Result<(), IndexError> {
        if skip > STEP_SKIP_MAX {
            return Err(layout_wrong());
        }
        out.push(Self {
            head: STEP_DEL | skip,
            val: length,
        });
        Ok(())
    }

    fn push_ins(out: &mut Vec<Self>, skip: u32, length: u32, at: u32) -> Result<(), IndexError> {
        if skip > STEP_SKIP_MAX {
            return Err(layout_wrong());
        }
        if skip <= INS_SKIP_MAX && length <= INS_LEN_MAX {
            out.push(Self {
                head: STEP_INS | (length << 20) | skip,
                val: at,
            });
        } else {
            out.push(Self {
                head: STEP_WIDE | skip,
                val: length,
            });
            out.push(Self { head: 0, val: at });
        }
        Ok(())
    }
}

/// Iterator decoding 8-byte `Step` records into `StepOp` values.
struct StepIter<'a> {
    steps: &'a [Step],
    at: usize,
}

impl Iterator for StepIter<'_> {
    type Item = StepOp;

    #[inline]
    fn next(&mut self) -> Option<StepOp> {
        let step = *self.steps.get(self.at)?;
        self.at += 1;
        Some(match step.head & STEP_KIND {
            STEP_SNP => StepOp::Snp {
                skip: step.head & STEP_SKIP_MAX,
                xor: step.val as u8,
            },
            STEP_DEL => StepOp::Del {
                skip: step.head & STEP_SKIP_MAX,
                length: step.val,
            },
            STEP_INS => StepOp::Ins {
                skip: step.head & INS_SKIP_MAX,
                length: (step.head >> 20) & INS_LEN_MAX,
                at: step.val,
            },
            _ => {
                let next = self
                    .steps
                    .get(self.at)
                    .copied()
                    .unwrap_or(Step { head: 0, val: 0 });
                self.at += 1;
                StepOp::Ins {
                    skip: step.head & STEP_SKIP_MAX,
                    length: step.val,
                    at: next.val,
                }
            }
        })
    }
}

fn step_ops(steps: &[Step]) -> StepIter<'_> {
    StepIter { steps, at: 0 }
}

/// Reads the stored form of `Slice::encode`, all of its bytes, into its pieces and flat parts.
#[cfg(test)]
fn parse_slice(bytes: &[u8]) -> Result<Parsed, IndexError> {
    let mut pieces = Vec::new();
    let mut parsed = read_slice(bytes, |piece, _| {
        pieces.push(piece.clone());
        Ok(())
    })?;
    parsed.pieces = pieces;
    Ok(parsed)
}

/// Reads the stored form of `Slice::encode`, all of its bytes: gives each piece to `take` with
/// the count of pieces, and keeps the steps of all scripts and their inserted bases in one
/// buffer each.
fn read_slice(
    bytes: &[u8],
    mut take: impl FnMut(&Piece, usize) -> Result<(), IndexError>,
) -> Result<Parsed, IndexError> {
    let wrong = layout_wrong;
    let mut values = Values(bytes);
    let count = values.count()?;
    let mut parsed = Parsed {
        sums: vec![(0, 0)],
        ..Parsed::default()
    };
    let mut last = Piece::default();
    for _ in 0..count {
        let member = add_zigzag(u64::from(last.member), values.long()?);
        let member = member
            .and_then(|m| u32::try_from(m).ok())
            .ok_or_else(wrong)?;
        let offset = match member == last.member {
            true => add_zigzag(last.offset + u64::from(last.length), values.long()?),
            false => Some(values.long()?),
        };
        let length = values.short()?;
        let rep_start = add_zigzag(u64::from(last.rep_start), values.long()?);
        let rep_length = add_zigzag(u64::from(length), values.long()?);
        let tag = values.long()?;
        let scripts = parsed.ends.len() as u64;
        let script = match tag >> TAG_SHIFT {
            TAG_EXACT => 0,
            TAG_INLINE => {
                read_steps(&mut values, &mut parsed)?;
                parsed.ends.len() as u32
            }
            id if id - TAG_INLINE <= scripts => (id - TAG_INLINE) as u32,
            _ => return Err(wrong()),
        };
        let short = |value: Option<u64>| value.and_then(|v| u32::try_from(v).ok());
        last = Piece {
            member,
            contig: 0,
            offset: offset.ok_or_else(wrong)?,
            length,
            rep_start: short(rep_start).ok_or_else(wrong)?,
            rep_length: short(rep_length).ok_or_else(wrong)?,
            flags: (tag & ((1 << TAG_SHIFT) - 1)) as u8,
            script,
        };
        take(&last, count)?;
    }
    match values.0.is_empty() {
        true => Ok(parsed),
        false => Err(wrong()),
    }
}

/// Reads one script that `put_script` stored into the steps and inserted bytes of `parsed`,
/// recording its `(passed, made)` totals in the same pass.
fn read_steps(values: &mut Values<'_>, parsed: &mut Parsed) -> Result<(), IndexError> {
    let count = values.count()?;
    parsed.steps.reserve(count);
    let short = |value: u64| u32::try_from(value).map_err(|_| layout_wrong());
    let (mut passed, mut made) = (0u64, 0u64);
    for _ in 0..count {
        let head = values.long()?;
        if head & 1 == 0 {
            let skip = short(head >> 1)?;
            let step = u64::from(skip) + 1;
            passed += step;
            made += step;
            Step::push_snp(&mut parsed.steps, skip, 2)?;
            continue;
        }
        let skip = short(head >> 3)?;
        let skip_u64 = u64::from(skip);
        match head & 7 {
            HEAD_TV1 => {
                passed += skip_u64 + 1;
                made += skip_u64 + 1;
                Step::push_snp(&mut parsed.steps, skip, 1)?;
            }
            HEAD_TV3 => {
                passed += skip_u64 + 1;
                made += skip_u64 + 1;
                Step::push_snp(&mut parsed.steps, skip, 3)?;
            }
            HEAD_DEL => {
                let length = values.short()?;
                passed += skip_u64 + u64::from(length);
                made += skip_u64;
                Step::push_del(&mut parsed.steps, skip, length)?;
            }
            _ => {
                let length = values.short()?;
                passed += skip_u64;
                made += skip_u64 + u64::from(length);
                let at = short(parsed.inserted.len() as u64)?;
                let packed = values.take((length as usize).div_ceil(4))?;
                parsed.inserted.extend_from_slice(packed);
                Step::push_ins(&mut parsed.steps, skip, length, at)?;
            }
        }
    }
    parsed.ends.push(short(parsed.steps.len() as u64)?);
    parsed.sums.push((passed, made));
    Ok(())
}

/// Appends `value` as a LEB128 varint.
fn put(out: &mut Vec<u8>, mut value: u64) {
    while value >= 0x80 {
        out.push(value as u8 | 0x80);
        value >>= 7;
    }
    out.push(value as u8);
}

/// A signed step as an unsigned varint value: small steps either way stay small.
fn zigzag(step: i64) -> u64 {
    ((step << 1) ^ (step >> 63)) as u64
}

/// `base` moved by the step that `zigzag` gave as `value`, if it stays within `u64`.
fn add_zigzag(base: u64, value: u64) -> Option<u64> {
    let step = (value >> 1) as i64 ^ -((value & 1) as i64);
    base.checked_add_signed(step)
}

/// A decoded slice: its checked pieces in entry coordinates, by member and start, the steps,
/// script ends and inserted bases of its scripts, and the bytes they take in memory.
struct SliceIndex {
    pieces: Vec<Placed>,
    steps: Vec<Step>,
    ends: Vec<u32>,
    inserted: Vec<u8>,
    bytes: usize,
}

/// A checked piece of a decoded slice: member bases `start..start + length` (entry coordinates).
#[derive(Clone, Copy, Debug)]
struct Placed {
    member: u32,
    start: u64,
    length: u32,
    rep_start: u32,
    rep_length: u32,
    flags: u8,
    script: u32,
}

impl SliceIndex {
    /// Decodes the slice of a tile and member group and checks every piece: its member is of
    /// the group, it lies in its contig and in its tile, and its script rebuilds its length.
    /// A stored slice holds pieces and uses every script; a missing one stores no bytes.
    fn decode(
        cluster: &ClusterSequence,
        (t, group): (usize, usize),
        stored: &[u8],
        page: Option<&SlotPage>,
    ) -> Result<Arc<Self>, IndexError> {
        if stored.is_empty() {
            return Err(slices_wrong());
        }
        let tile_bases = cluster.tile_bases(t);
        let mut pieces: Vec<Placed> = Vec::new();
        let place = |piece: &Piece, count: usize| {
            let member = piece.member as usize;
            if member == 0 || member >= cluster.entry_count || (member - 1) / cluster.group != group
            {
                return Err(layout_wrong());
            }
            let member_bases = match (&cluster.dir, page) {
                (ClusterDir::Contigs(c), _) => c.lengths.at(member),
                (ClusterDir::Slots(_), Some(p)) => p.member_len(member)?,
                (ClusterDir::Slots(_), None) => return Err(layout_wrong()),
            };
            let start = piece.offset;
            let end = start.checked_add(u64::from(piece.length));
            let rep_end = u64::from(piece.rep_start) + u64::from(piece.rep_length);
            if end.is_none_or(|end| end > member_bases)
                || rep_end > tile_bases
                || piece.length == 0
                || piece.flags & !FLAGS != 0
            {
                return Err(layout_wrong());
            }
            if pieces.capacity() == 0 {
                pieces.reserve_exact(count);
            }
            pieces.push(Placed {
                member: piece.member,
                start,
                length: piece.length,
                rep_start: piece.rep_start,
                rep_length: piece.rep_length,
                flags: piece.flags,
                script: piece.script,
            });
            Ok(())
        };
        let slice = read_slice(&decode_block(stored, BLOCK_LIMIT)?, place)?;
        // Each script must rebuild the length of every piece that names it.
        let rebuilt = |piece: &Placed| {
            let (passed, made) = slice.sums[piece.script as usize];
            let rep_length = u64::from(piece.rep_length);
            passed <= rep_length && made + rep_length - passed == u64::from(piece.length)
        };
        if pieces.is_empty() || !pieces.iter().all(rebuilt) {
            return Err(layout_wrong());
        }
        // Members store their pieces in order, so most slices need no sort.
        if !pieces.is_sorted_by_key(|piece| (piece.member, piece.start)) {
            pieces.sort_unstable_by_key(|piece| (piece.member, piece.start));
        }
        // Pieces of a member must not overlap, so their ends ascend as `pieces_of` searches.
        let overlap = |pair: &[Placed]| {
            let (a, b) = (&pair[0], &pair[1]);
            a.member == b.member && a.start + u64::from(a.length) > b.start
        };
        if pieces.windows(2).any(overlap) {
            return Err(layout_wrong());
        }
        let Parsed {
            steps,
            ends,
            inserted,
            ..
        } = slice;
        let bytes = 64
            + capacity_bytes(&pieces)
            + capacity_bytes(&steps)
            + capacity_bytes(&ends)
            + capacity_bytes(&inserted);
        Ok(Arc::new(Self {
            pieces,
            steps,
            ends,
            inserted,
            bytes,
        }))
    }

    /// The pieces of a member that overlap `range`, in member order.
    fn pieces_of(&self, member: usize, range: &Range<u64>) -> impl Iterator<Item = &Placed> {
        let member = member as u32;
        let first = self.pieces.partition_point(|p| {
            p.member < member
                || (p.member == member && p.start + u64::from(p.length) <= range.start)
        });
        let end = range.end;
        (self.pieces[first..].iter()).take_while(move |p| p.member == member && p.start < end)
    }

    fn script(&self, piece: &Placed) -> &[Step] {
        script_steps(&self.steps, &self.ends, piece.script)
    }
}

/// The steps of script `id` among `steps` that end at `ends`; none for the exact copy, id 0.
/// A parsed slice names only scripts stored before.
fn script_steps<'a>(steps: &'a [Step], ends: &[u32], id: u32) -> &'a [Step] {
    match id as usize {
        0 => &[],
        1 => &steps[..ends[0] as usize],
        id => &steps[ends[id - 2] as usize..ends[id - 1] as usize],
    }
}

/// What each script of a slice passes and makes, the exact copy (script 0) first: the oriented
/// reference bases its edits pass, and the member bases they make. A script fits `rep_length`
/// bases when it passes no more, and then makes `made + rep_length - passed` member bases.
#[cfg(test)]
fn script_sums(steps: &[Step], ends: &[u32]) -> Vec<(u64, u64)> {
    let mut sums = Vec::with_capacity(ends.len() + 1);
    sums.push((0, 0));
    let mut from = 0;
    for &end in ends {
        let (mut passed, mut made) = (0u64, 0u64);
        for op in step_ops(&steps[from..end as usize]) {
            match op {
                StepOp::Snp { skip, .. } => {
                    let skip = u64::from(skip);
                    (passed, made) = (passed + skip + 1, made + skip + 1);
                }
                StepOp::Del { skip, length } => {
                    let skip = u64::from(skip);
                    (passed, made) = (passed + skip + u64::from(length), made + skip);
                }
                StepOp::Ins { skip, length, .. } => {
                    let skip = u64::from(skip);
                    (passed, made) = (passed + skip, made + skip + u64::from(length));
                }
            }
        }
        sums.push((passed, made));
        from = end as usize;
    }
    sums
}

/// Appends member bases `window` (piece coordinates) of a checked piece as ASCII, from the packed
/// codes of its reference tile, its script and the inserted bases of its slice.
fn append_piece(
    tile: &[u8],
    piece: &Placed,
    (script, inserted): (&[Step], &[u8]),
    window: Range<u64>,
    out: &mut Vec<u8>,
) {
    let (mut member, mut oriented) = (0u64, 0u64);
    for op in step_ops(script) {
        if member >= window.end {
            return;
        }
        let skip = match op {
            StepOp::Snp { skip, .. } | StepOp::Del { skip, .. } | StepOp::Ins { skip, .. } => {
                u64::from(skip)
            }
        };
        // A window deep in a long piece passes many edits before it: they only move on.
        if member + skip > window.start {
            append_oriented(tile, piece, (member, oriented, skip), &window, out);
        }
        (member, oriented) = (member + skip, oriented + skip);
        match op {
            StepOp::Snp { xor, .. } => {
                if window.contains(&member) {
                    let rep_start = u64::from(piece.rep_start);
                    let pos = if piece.flags & REVERSE == 0 {
                        rep_start + oriented
                    } else {
                        rep_start + u64::from(piece.rep_length) - 1 - oriented
                    };
                    let raw = (tile[(pos / 4) as usize] >> (2 * (pos % 4))) & 3;
                    let ref_code = if piece.flags & REVERSE == 0 {
                        raw
                    } else {
                        3 - raw
                    };
                    let alt_code = ref_code ^ xor;
                    out.push(b"ACGT"[alt_code as usize]);
                }
                (member, oriented) = (member + 1, oriented + 1);
            }
            StepOp::Del { length, .. } => oriented += u64::from(length),
            StepOp::Ins { length, at, .. } => {
                let end = member + u64::from(length);
                let (from, to) = (member.max(window.start), end.min(window.end));
                if from < to {
                    let packed = &inserted[at as usize..];
                    unpack_2bit_slice(packed, 0, from - member..to - member, out);
                }
                member = end;
            }
        }
    }
    let rest = u64::from(piece.rep_length) - oriented;
    append_oriented(tile, piece, (member, oriented, rest), &window, out);
}

/// Appends the part within `window` of `count` member bases at `member` that copy oriented
/// reference bases at `oriented` of a piece.
fn append_oriented(
    tile: &[u8],
    piece: &Placed,
    run: (u64, u64, u64),
    window: &Range<u64>,
    out: &mut Vec<u8>,
) {
    let (member, oriented, count) = run;
    let (start, end) = (member.max(window.start), (member + count).min(window.end));
    if start >= end {
        return;
    }
    let first = oriented + (start - member);
    let last = first + (end - start);
    let rep_start = u64::from(piece.rep_start);
    if piece.flags & REVERSE == 0 {
        unpack_2bit_slice(tile, 0, rep_start + first..rep_start + last, out);
    } else {
        // Oriented base o is reference base rep_start + rep_length - 1 - o, complemented.
        let rep_end = rep_start + u64::from(piece.rep_length);
        let mark = out.len();
        unpack_2bit_slice(tile, 0, rep_end - last..rep_end - first, out);
        let flipped = &mut out[mark..];
        flipped.reverse();
        for base in flipped {
            *base = COMPLEMENT[usize::from(*base)];
        }
    }
}

/// One difference of a member piece from its oriented reference bases, `skip` bases after the
/// previous one.
#[derive(Clone, Debug, Eq, Hash, PartialEq)]
enum Edit {
    /// One base replaced by `oriented ^ xor` (`xor` in `1..=3`; `2` is a transition).
    Snp { skip: u32, xor: u8 },
    /// Reference bases left out.
    Del { skip: u32, length: u32 },
    /// Member bases (two bits each) put in before the next reference base.
    Ins {
        skip: u32,
        length: u32,
        packed: Vec<u8>,
    },
}

/// One member stretch within one contig that copies bases of one reference tile.
#[derive(Clone, Debug, Default)]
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
    flags: u8,
    script: u32,
}

/// A piece while a cluster is encoded: its record with the reference start in reference
/// coordinates, its script, and whether it moved to literals or originated a novel stretch.
struct Drafted {
    record: Piece,
    script: Vec<Edit>,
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
        8 + (self.script.iter())
            .map(|edit| match edit {
                Edit::Snp { skip, xor } => {
                    let one_byte = (*xor == 2 && *skip < 64) || (*xor != 2 && *skip < 16);
                    if one_byte { 1 } else { 2 }
                }
                Edit::Del { .. } => 2,
                Edit::Ins { packed, .. } => 2 + packed.len(),
            })
            .sum::<usize>()
    }

    /// Places a piece found at offset `shift` of a contig of `length` bases of member `member`.
    fn place(&mut self, member: u32, contig: usize, shift: u64, length: u64) {
        let record = &mut self.record;
        (record.member, record.contig) = (member, contig as u32);
        record.offset += shift;
        let end = record.offset + u64::from(record.length);
        record.flags |= if record.offset == 0 { LEFT_EDGE } else { 0 };
        record.flags |= if end == length { RIGHT_EDGE } else { 0 };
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
    /// Unmapped literal spans with their codes stashed in Pass A, avoiding a Pass B disk reread.
    stashed: Option<Vec<(Range<u64>, Vec<u8>)>>,
}

/// What one member adds to the cluster statistics.
#[derive(Default)]
struct MemberStats {
    pieces: u64,
    exact_pieces: u64,
    literal_bases: u64,
}

impl Draft {
    /// Appends one final literal slice to `self.stashed` if within `stash_left`; on budget
    /// exhaustion drops `self.stashed` and refunds its held bytes so Pass B rereads cleanly.
    fn stash_span(&mut self, span: Range<u64>, codes: &[u8], stash_left: &AtomicUsize) {
        let Some(chunks) = &mut self.stashed else {
            return;
        };
        let len = codes.len();
        if len == 0 {
            return;
        }
        let took = stash_left
            .try_update(Ordering::Relaxed, Ordering::Relaxed, |left| {
                left.checked_sub(len)
            })
            .is_ok();
        if took {
            chunks.push((span, codes.to_vec()));
        } else {
            let held: usize = chunks.iter().map(|(_, b)| b.len()).sum();
            stash_left.fetch_add(held, Ordering::Relaxed);
            self.stashed = None;
        }
    }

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
        for pg in pending {
            let range = self.table.contig_range(pg.contig)?;
            let (contig_start, contig_len) = (range.start, range.end - range.start);
            let mapper = Mapper {
                reference: &*fresh,
                tile,
                min_piece,
            };
            let found = match fresh.length() {
                0 => Vec::new(),
                _ => mapper.span(&pg.seeds, &pg.codes, allow_rescue),
            };
            let mut sub_gaps = Vec::new();
            let mut covered = 0u64;
            for mut piece in found.into_iter().filter(|piece| !piece.literal) {
                let rel_start = piece.record.offset;
                let rel_end = rel_start + u64::from(piece.record.length);
                if rel_start > covered {
                    sub_gaps.push(covered..rel_start);
                }
                covered = rel_end;
                piece.place(self.member, pg.contig, pg.gap.start, contig_len);
                self.pieces.push(piece);
            }
            let gap_len = pg.codes.len() as u64;
            if gap_len > covered {
                sub_gaps.push(covered..gap_len);
            }
            mapped.push((pg, contig_start, contig_len, sub_gaps));
        }
        let mut added = false;
        for (pg, contig_start, contig_len, sub_gaps) in mapped {
            for sub in sub_gaps {
                let sub_codes = &pg.codes[sub.start as usize..sub.end as usize];
                let stretch = pg.gap.start + sub.start..pg.gap.start + sub.end;
                if sub.end - sub.start < least {
                    let entry_start = contig_start + stretch.start;
                    self.stash_span(
                        entry_start..entry_start + (sub.end - sub.start),
                        sub_codes,
                        stash_left,
                    );
                    continue;
                }
                let seeds = seeds_within(&pg.seeds, &sub, fresh.k);
                let at = fresh.append(sub_codes, &seeds)?;
                added = true;
                for mut piece in exact_pieces(at, stretch, tile, true, min_piece) {
                    piece.place(self.member, pg.contig, 0, contig_len);
                    if piece.literal {
                        let rel = (piece.record.offset - pg.gap.start) as usize;
                        let len = piece.record.length as usize;
                        let entry_start = contig_start + piece.record.offset;
                        self.stash_span(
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

    /// Sets the tiles and literal spans of the member and returns its literal base codes and stats.
    fn take_codes(&mut self, contigs: EntryContigs<'_>, tile: u64) -> (Vec<u8>, MemberStats) {
        let codes = codes_of(contigs);
        self.take_raw_codes(&codes, tile)
    }

    fn take_raw_codes(&mut self, codes: &[u8], tile: u64) -> (Vec<u8>, MemberStats) {
        let (mut stats, mut literal) = self.collect_meta(tile);
        for &(start, length) in &self.placement.literals {
            literal.extend_from_slice(&codes[start as usize..(start + length) as usize]);
        }
        stats.literal_bases = literal.len() as u64;
        (literal, stats)
    }

    /// As `take_codes`, using codes stashed in Pass A instead of rereading the member from disk.
    fn take_stashed(&mut self, tile: u64) -> (Vec<u8>, MemberStats) {
        let (mut stats, mut literal) = self.collect_meta(tile);
        let mut stashed = self.stashed.take().unwrap_or_default();
        stashed.sort_unstable_by_key(|(span, _)| span.start);
        for (_, chunk) in stashed {
            literal.extend_from_slice(&chunk);
        }
        debug_assert_eq!(
            literal.len() as u64,
            self.placement.literals.iter().map(|&(_, l)| l).sum::<u64>()
        );
        stats.literal_bases = literal.len() as u64;
        (literal, stats)
    }

    fn collect_meta(&mut self, tile: u64) -> (MemberStats, Vec<u8>) {
        let kept = self.pieces.iter().filter(|piece| !piece.literal);
        let stats = MemberStats {
            pieces: kept.clone().count() as u64,
            exact_pieces: kept.clone().filter(|piece| piece.script.is_empty()).count() as u64,
            literal_bases: 0,
        };
        let spans: Vec<Range<u64>> = kept.map(|piece| piece.entry_span(&self.table)).collect();
        (
            self.placement.row_counts,
            self.placement.row_tiles,
            self.placement.row_certs,
        ) = member_tiles(&self.pieces, &self.table, tile);
        self.placement.literals = literal_spans(spans, self.table.bases());
        let total: usize = self
            .placement
            .literals
            .iter()
            .map(|&(_, l)| l as usize)
            .sum();
        (stats, Vec::with_capacity(total))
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
            flags: 0,
            script: 0,
        };
        let literal = length < min_piece;
        let script = Vec::new();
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
    tile: u64,
    min_piece: u64,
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
                let contig_range = draft.table.contig_range(contig).unwrap_or(0..0);
                let contig_len = contig_range.end - contig_range.start;
                let stash_sub =
                    |stashed: &mut Option<Vec<(Range<u64>, Vec<u8>)>>, a: u64, b: u64| {
                        if let Some(stashed) = stashed
                            && b > a
                        {
                            let off = contig_range.start + piece.record.offset + (a - old_start);
                            stashed.push((
                                off..off + (b - a),
                                old_forward[a as usize..b as usize].to_vec(),
                            ));
                        }
                    };
                let mut at = runs.partition_point(|r| r.1 <= old_start);
                let mut cursor = old_start;
                while let Some(&(r_start, r_end, new_base)) = runs.get(at) {
                    if r_start >= old_end {
                        break;
                    }
                    let ov_start = old_start.max(r_start);
                    let ov_end = old_end.min(r_end);
                    stash_sub(&mut draft.stashed, cursor, ov_start);
                    if ov_end - ov_start < min_piece {
                        stash_sub(&mut draft.stashed, ov_start, ov_end);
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
                            sub.place(draft.member, contig, 0, contig_len);
                            rebuilt.push(sub);
                        }
                    }
                    cursor = ov_end;
                    at += 1;
                }
                stash_sub(&mut draft.stashed, cursor, old_end);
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
                split_piece(
                    piece,
                    new_start,
                    tile,
                    &old_forward,
                    new_forward,
                    &mut rebuilt,
                );
            }
        }
        draft.pieces = rebuilt;
    });
}

/// Splits a non-owner piece whose compacted reference span crosses one tile boundary into one or
/// two tile-aligned pieces, dropping either half if all its reference bases are deleted.
fn split_piece(
    piece: Drafted,
    new_start: u64,
    tile: u64,
    _old_forward: &[u8],
    _new_forward: &[u8],
    out: &mut Vec<Drafted>,
) {
    #[cfg(debug_assertions)]
    let expected = rebuild_from(_old_forward, &piece).expect("valid piece before split");
    let rep_len = u64::from(piece.record.rep_length);
    let reverse = piece.record.flags & REVERSE != 0;
    let cut = (new_start / tile + 1) * tile;
    let left_rep = cut - new_start;
    let right_rep = new_start + rep_len - cut;
    let split_at = if reverse { right_rep } else { left_rep };
    let (mut ori, mut mem1, mut last2) = (0u64, 0u64, split_at);
    let (mut script1, mut script2) = (Vec::new(), Vec::new());
    for edit in piece.script {
        let skip = match &edit {
            Edit::Snp { skip, .. } | Edit::Del { skip, .. } | Edit::Ins { skip, .. } => {
                u64::from(*skip)
            }
        };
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
    #[cfg(debug_assertions)]
    let mark = out.len();
    let base_flags = piece.record.flags & REVERSE;
    if mem1 > 0 {
        let mut flags = base_flags | (piece.record.flags & LEFT_EDGE);
        if mem2 == 0 {
            flags |= piece.record.flags & RIGHT_EDGE;
        }
        out.push(Drafted {
            record: Piece {
                length: mem1 as u32,
                rep_start: rep1 as u32,
                rep_length: len1 as u32,
                flags,
                ..piece.record
            },
            script: script1,
            literal: false,
            novel_owner: false,
        });
    }
    if mem2 > 0 {
        let mut flags = base_flags | (piece.record.flags & RIGHT_EDGE);
        if mem1 == 0 {
            flags |= piece.record.flags & LEFT_EDGE;
        }
        out.push(Drafted {
            record: Piece {
                offset: piece.record.offset + mem1,
                length: mem2 as u32,
                rep_start: rep2 as u32,
                rep_length: len2 as u32,
                flags,
                ..piece.record
            },
            script: script2,
            literal: false,
            novel_owner: false,
        });
    }
    #[cfg(debug_assertions)]
    {
        let mut got = Vec::with_capacity(expected.len());
        for part in &out[mark..] {
            got.extend_from_slice(&rebuild_from(_new_forward, part).expect("valid split part"));
        }
        debug_assert_eq!(got, expected, "split_piece must preserve member bases");
    }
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
}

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

fn scan_delta_min(codes: &[u8], k: usize, out: &mut Vec<Seed>) {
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
        if h < best_h {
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
    static STRIPE_SEEDS: RefCell<(Vec<Seed>, Vec<Seed>, Vec<Seed>)> =
        const { RefCell::new((Vec::new(), Vec::new(), Vec::new())) };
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
    STRIPE_SEEDS.with_borrow_mut(|(s1, s2, s3)| {
        s1.clear();
        s2.clear();
        s3.clear();
        let mut step_one = |j: usize, b: __m256i| {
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
            if _mm256_movemask_epi8(gt) != -1 {
                let (mut hs, mut ks, mut rl) = ([0u64; 4], [0u64; 4], [0u64; 4]);
                // SAFETY: each array is 32 bytes writable.
                unsafe {
                    _mm256_storeu_si256(hs.as_mut_ptr().cast(), h);
                    _mm256_storeu_si256(ks.as_mut_ptr().cast(), canon);
                    _mm256_storeu_si256(rl.as_mut_ptr().cast(), rev_lt);
                }
                if hs[0] <= cut {
                    push_delta_seed(hs[0], ks[0], j, rl[0] != 0, hom_mask, di_mask, out);
                }
                if hs[1] <= cut {
                    push_delta_seed(hs[1], ks[1], step + j, rl[1] != 0, hom_mask, di_mask, s1);
                }
                if hs[2] <= cut {
                    push_delta_seed(
                        hs[2],
                        ks[2],
                        2 * step + j,
                        rl[2] != 0,
                        hom_mask,
                        di_mask,
                        s2,
                    );
                }
                if hs[3] <= cut {
                    push_delta_seed(
                        hs[3],
                        ks[3],
                        3 * step + j,
                        rl[3] != 0,
                        hom_mask,
                        di_mask,
                        s3,
                    );
                }
            }
        };
        let mut j = 0usize;
        let (p0, p1, p2, p3) = (c0.as_ptr(), c1.as_ptr(), c2.as_ptr(), c3.as_ptr());
        while j + 4 <= step {
            // SAFETY: `j + 4 <= step == c0.len() == c1.len() == c2.len() == c3.len()`.
            let (w0, w1, w2, w3) = unsafe {
                (
                    p0.add(j).cast::<u32>().read_unaligned(),
                    p1.add(j).cast::<u32>().read_unaligned(),
                    p2.add(j).cast::<u32>().read_unaligned(),
                    p3.add(j).cast::<u32>().read_unaligned(),
                )
            };
            let mut w = _mm256_setr_epi64x(w0 as i64, w1 as i64, w2 as i64, w3 as i64);
            for sub in 0..4 {
                step_one(j + sub, _mm256_and_si256(w, vthree));
                w = _mm256_srli_epi64::<8>(w);
            }
            j += 4;
        }
        while j < step {
            let b = _mm256_setr_epi64x(c0[j] as i64, c1[j] as i64, c2[j] as i64, c3[j] as i64);
            step_one(j, b);
            j += 1;
        }
        out.extend_from_slice(s1);
        out.extend_from_slice(s2);
        out.extend_from_slice(s3);
    });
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
    if codes.len() >= 256 {
        #[cfg(target_arch = "x86_64")]
        if std::arch::is_x86_feature_detected!("avx2") {
            // SAFETY: runtime AVX2 check passed and `codes.len() >= 256 > k`.
            unsafe { scan_delta_avx2(codes, k, cut, mask, shift, hom_mask, di_mask, out) };
            if out.is_empty() {
                scan_delta_min(codes, k, out);
            }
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
        STRIPE_SEEDS.with_borrow_mut(|(s1, s2, s3)| {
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
        if out.is_empty() {
            scan_delta_min(codes, k, out);
        }
        return;
    }
    let (mut fwd, mut rev) = seed_prefix(&codes[..k - 1], shift);
    let eff_cut = cut.saturating_mul(2);
    let (mut best_h, mut best_pos, mut best_rev) = (u64::MAX, 0usize, false);
    for (pos, &c) in codes[k - 1..].iter().enumerate() {
        let code = u64::from(c);
        fwd = ((fwd << 2) | code) & mask;
        rev = (rev >> 2) | ((3 ^ code) << shift);
        let canon = fwd.min(rev);
        let h = mix_delta(canon);
        if h <= eff_cut {
            if hom_mask != 0 && delta_low_complexity(canon, hom_mask, di_mask) {
                continue;
            }
            if let Some(seed) = Seed::from_parts(h, pos, rev < fwd) {
                out.push(seed);
            }
        } else if out.is_empty() && h < best_h {
            (best_h, best_pos, best_rev) = (h, pos, rev < fwd);
        }
    }
    if out.is_empty()
        && best_h != u64::MAX
        && let Some(seed) = Seed::from_parts(best_h, best_pos, best_rev)
    {
        out.push(seed);
    }
}

impl Reference {
    #[cfg(test)]
    fn new(rep: EntryContigs<'_>, seeder: &Seeder, rescue: bool) -> Result<Self, IndexError> {
        let mut reference = Self {
            forward: Vec::new(),
            reverse: Vec::new(),
            reverse_at: 0,
            seeds: FastMap::default(),
            copies: rescue.then(FastMap::default),
            k: u64::from(seeder.scheme().k),
            cut: delta_cut(seeder, Form::Contigs),
            offset: 0,
        };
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
            reference.append(&codes, &seeds)?;
        }
        reference.orient();
        Ok(reference)
    }

    fn new_with_cut(
        rep: EntryContigs<'_>,
        seeder: &Seeder,
        cut: u64,
        rescue: bool,
    ) -> Result<Self, IndexError> {
        let k = usize::from(seeder.scheme().k).clamp(1, 31);
        let total: usize = rep.iter().map(|(_, b)| b.len()).sum();
        let est = (total / 32).min(1 << 20);
        let mut reference = Self {
            forward: Vec::with_capacity(total),
            reverse: Vec::new(),
            reverse_at: 0,
            seeds: FastMap::with_capacity_and_hasher(est, Default::default()),
            copies: rescue.then(FastMap::default),
            k: k as u64,
            cut,
            offset: 0,
        };
        let mut codes = Vec::new();
        let mut seeds = Vec::new();
        for &(_, bases) in rep {
            fill_base_codes(bases, &mut codes);
            scan_delta_seeds(&codes, k, cut, &mut seeds);
            reference.append(&codes, &seeds)?;
        }
        reference.orient();
        Ok(reference)
    }

    fn from_raw(
        rep: &RawMember,
        seeder: &Seeder,
        cut: u64,
        rescue: bool,
    ) -> Result<Self, IndexError> {
        let k = usize::from(seeder.scheme().k).clamp(1, 31);
        let total = rep.codes.len();
        let est = (total / 32).min(1 << 20);
        let mut reference = Self {
            forward: Vec::with_capacity(total),
            reverse: Vec::new(),
            reverse_at: 0,
            seeds: FastMap::with_capacity_and_hasher(est, Default::default()),
            copies: rescue.then(FastMap::default),
            k: k as u64,
            cut,
            offset: 0,
        };
        let mut seeds = Vec::new();
        let mut ranges = Vec::with_capacity(CONTIG_BLOCK);
        for block in 0..rep.table.contig_count().div_ceil(CONTIG_BLOCK) {
            rep.table
                .block_contigs(block, |_, range| ranges.push(range))?;
            for range in ranges.drain(..) {
                let slice = &rep.codes[range.start as usize..range.end as usize];
                scan_delta_seeds(slice, k, cut, &mut seeds);
                reference.append(slice, &seeds)?;
            }
        }
        reference.orient();
        Ok(reference)
    }

    fn from_codes(
        codes: &[u8],
        seeder: &Seeder,
        cut: u64,
        rescue: bool,
    ) -> Result<Self, IndexError> {
        let k = usize::from(seeder.scheme().k).clamp(1, 31);
        let est = (codes.len() / 16).min(1 << 20);
        let mut reference = Self {
            forward: Vec::with_capacity(codes.len()),
            reverse: Vec::new(),
            reverse_at: 0,
            seeds: FastMap::with_capacity_and_hasher(est, Default::default()),
            copies: rescue.then(FastMap::default),
            k: k as u64,
            cut,
            offset: 0,
        };
        let mut seeds = Vec::new();
        scan_delta_seeds(codes, k, cut, &mut seeds);
        reference.append(codes, &seeds)?;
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
        }
    }

    fn length(&self) -> u64 {
        self.forward.len() as u64
    }

    /// Adds bases with codes `codes` and their seeds `seeds` (by position in them) after the last
    /// base; the reverse strand follows at `orient`. Gives the reference position of the first.
    fn append(&mut self, codes: &[u8], seeds: &[Seed]) -> Result<u64, IndexError> {
        let start = self.length();
        if self.offset + start + codes.len() as u64 >= u64::from(REPEATED) {
            return Err(IndexError::Input(
                "a cluster reference needs fewer than 4 Gbp".into(),
            ));
        }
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
        Ok(self.offset + start)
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
        let mut final_bytes = 0usize;
        let mut found = Vec::new();
        let mut ranges = Vec::with_capacity(CONTIG_BLOCK);
        let k = self.reference.k;
        let cut = self.reference.cut;
        for block in 0..table.contig_count().div_ceil(CONTIG_BLOCK) {
            table.block_contigs(block, |contig, range| ranges.push((contig, range)))?;
            for (contig, range) in ranges.drain(..) {
                let contig_len = range.end - range.start;
                let contig_codes = &codes[range.start as usize..range.end as usize];
                scan_delta_seeds(contig_codes, k as usize, cut, &mut found);
                let mark = pieces.len();
                for mut piece in self.span(&found, contig_codes, allow_rescue) {
                    piece.place(member, contig, 0, contig_len);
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
                        pending.push(PendingGap {
                            contig,
                            codes: contig_codes[gap.start as usize..gap.end as usize].to_vec(),
                            seeds: seeds_within(&found, &gap, k),
                            gap,
                        });
                    } else {
                        let abs = range.start + g_start;
                        final_lits.push(abs..abs + g_len);
                        final_bytes += g_len as usize;
                    }
                }
            }
        }
        let took = final_bytes == 0
            || stash_left
                .try_update(Ordering::Relaxed, Ordering::Relaxed, |left| {
                    left.checked_sub(final_bytes)
                })
                .is_ok();
        let stashed = took.then(|| {
            final_lits
                .into_iter()
                .map(|span| {
                    let chunk = codes[span.start as usize..span.end as usize].to_vec();
                    (span, chunk)
                })
                .collect()
        });
        Ok(Draft {
            member,
            placement: Placement::default(),
            shape,
            table,
            pieces,
            pending,
            stashed,
        })
    }

    /// The pieces of member bases with codes `codes` and seeds `seeds`, at offsets within them.
    fn span(&self, seeds: &[Seed], codes: &[u8], allow_rescue: bool) -> Vec<Drafted> {
        let mut pieces = Vec::new();
        for segment in build_lazy(self.reference, seeds, codes, self.min_piece) {
            pieces.extend(cut_segment(
                self.reference,
                segment,
                self.tile,
                self.min_piece,
                codes,
            ));
        }
        if allow_rescue && let Some(copies) = &self.reference.copies {
            self.rescue(copies, seeds, codes, &mut pieces);
        }
        pieces
    }

    /// Maps the gaps of `RESCUE_GAP` bases or more between the kept pieces of member bases
    /// `codes` onto copies of repeated seeds, after unique seeds placed all they could. Keeps
    /// the pieces in member order.
    fn rescue(
        &self,
        copies: &FastMap<u64, Vec<(u32, bool)>>,
        seeds: &[Seed],
        codes: &[u8],
        pieces: &mut Vec<Drafted>,
    ) {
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
            found.extend(self.rescue_gap(copies, seeds, codes, gap, &mut tiles));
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
#[inline]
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

/// Demand-driven segment builder: only probes and verifies seeds past `covered` (and within
/// `MAX_GAP` when bridging), avoiding upfront hash probes inside long ungapped match runs.
fn build_lazy(reference: &Reference, seeds: &[Seed], codes: &[u8], min_piece: u64) -> Vec<Segment> {
    let mut segments = Vec::new();
    let mut covered = 0u64;
    let mut next = 0usize;
    while next < seeds.len() {
        if seeds[next].position() < covered {
            next += 1;
            continue;
        }
        let Some(anchor) = resolve_unique(reference, seeds[next], codes) else {
            next += 1;
            continue;
        };
        let segment = extend_lazy(reference, seeds, codes, anchor, next, covered);
        if segment.member.end - segment.member.start < min_piece {
            next += 1;
            continue;
        }
        covered = segment.member.end;
        segments.push(segment);
        next = seeds.partition_point(|seed| seed.position() < covered);
    }
    segments
}

/// Grows one segment from resolved `first` anchor, resolving bridge candidates lazily on demand.
fn extend_lazy(
    reference: &Reference,
    seeds: &[Seed],
    codes: &[u8],
    first: Anchor,
    first_idx: usize,
    floor: u64,
) -> Segment {
    let oriented = reference.strand(first.reverse);
    let (left, mut changes) = extend_left(oriented, codes, first.member, first.rep, floor);
    let (mut member, mut rep, mut index) = (first.member, first.rep, first_idx);
    loop {
        let (end_member, end_rep) = extend_right(oriented, codes, member, rep, &mut changes);
        match bridge_lazy(
            reference,
            seeds,
            codes,
            index,
            end_member,
            end_rep,
            first.reverse,
        ) {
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
    seeds: &[Seed],
    codes: &[u8],
    index: usize,
    member: u64,
    rep: u64,
    reverse: bool,
) -> Option<(usize, Anchor)> {
    let from = seeds
        .partition_point(|seed| seed.position() < member)
        .max(index + 1);
    for (offset, &seed) in seeds[from..].iter().enumerate() {
        if seed.position() - member > MAX_GAP {
            break;
        }
        let Some(anchor) = resolve_unique(reference, seed, codes) else {
            continue;
        };
        let shift = (anchor.rep as i64 - rep as i64) - (anchor.member as i64 - member as i64);
        if anchor.reverse == reverse
            && anchor.rep >= rep
            && anchor.rep - rep <= MAX_GAP
            && shift.unsigned_abs() <= MAX_SHIFT
        {
            return Some((from + offset, anchor));
        }
    }
    None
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
    let mut seen = Vec::new();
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
/// matches kept on both diagonals, substitutions, then one indel. Returns `false` if the inner
/// gap is frame-shifted (>25% mismatches over >=32 bp), leaving `changes` unchanged.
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
    if paired >= 32 && (changes.len() - mark) * 4 > paired {
        changes.truncate(mark);
        return false;
    }
    let at = (r + prefix + paired) as u64;
    if inner_rep > paired {
        changes.push(Change {
            at,
            kind: ChangeKind::Del((inner_rep - paired) as u64),
        });
    } else if inner_member > paired {
        let inserted = codes[m + prefix + paired..m + prefix + inner_member].to_vec();
        changes.push(Change {
            at,
            kind: ChangeKind::Ins(inserted),
        });
    }
    true
}

/// Cuts a segment at the reference tile boundaries into pieces with block-local scripts. Each
/// piece is rebuilt and compared in debug builds; one that costs too much stays literal.
fn cut_segment(
    reference: &Reference,
    segment: Segment,
    tile: u64,
    min_piece: u64,
    _codes: &[u8],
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
    #[cfg(debug_assertions)]
    let mut rebuilt = Vec::new();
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
        let mut script = Vec::new();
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
                    script.push(Edit::Ins {
                        skip,
                        length: bases.len() as u32,
                        packed: pack_codes(bases),
                    });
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
                flags: if reverse { REVERSE } else { 0 },
                script: 0,
            },
            script,
            literal: false,
            novel_owner: false,
        };
        #[cfg(debug_assertions)]
        let exact = {
            let expected = &_codes[piece_start as usize..cursor as usize];
            let ok = rebuild(
                &oriented[start as usize..end as usize],
                &drafted.script,
                &mut rebuilt,
            )
            .is_ok_and(|()| rebuilt == expected);
            debug_assert!(ok, "a delta piece must rebuild its member bases");
            ok
        };
        #[cfg(not(debug_assertions))]
        let exact = true;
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
    tile: u64,
    cap: u32,
) -> Result<Capped, IndexError> {
    let encode_kept = |kept: &[(usize, usize)]| -> Result<Vec<u8>, IndexError> {
        if kept.is_empty() {
            return Ok(Vec::new());
        }
        let mut slice = Slice::default();
        let mut ids: FastMap<&[Edit], u32> = FastMap::default();
        for &(index, at) in kept {
            let piece = &drafts[index].pieces[at];
            let mut record = piece.record.clone();
            if let Some(member_starts) = starts.get(index) {
                record.offset += member_starts[record.contig as usize];
            }
            record.contig = 0;
            record.rep_start = (u64::from(record.rep_start) % tile) as u32;
            record.script = match piece.script.is_empty() {
                true => 0,
                false => *ids.entry(piece.script.as_slice()).or_insert_with(|| {
                    slice.scripts.push(piece.script.clone());
                    slice.scripts.len() as u32
                }),
            };
            slice.pieces.push(record);
        }
        let encoded = slice.encode();
        let mut stored = Vec::new();
        encode_block(&encoded, &mut stored)?;
        Ok(stored)
    };
    let whole = encode_kept(pieces)?;
    if whole.len() <= cap as usize {
        return Ok(Capped {
            stored: whole,
            dropped: Vec::new(),
        });
    }
    let mut order = pieces.to_vec();
    order.sort_unstable_by_key(|&(index, at)| {
        (Reverse(drafts[index].pieces[at].weight()), index, at)
    });
    let encode_drop = |dropped: usize| -> Result<Vec<u8>, IndexError> {
        let mut kept = order[dropped..].to_vec();
        kept.sort_unstable();
        encode_kept(&kept)
    };
    // Fewer pieces give smaller slices: find few drops that fit.
    let (mut low, mut high) = (1, order.len());
    while low < high {
        let middle = (low + high) / 2;
        match encode_drop(middle)?.len() <= cap as usize {
            true => high = middle,
            false => low = middle + 1,
        }
    }
    let dropped = order[..low].to_vec();
    Ok(Capped {
        stored: encode_drop(low)?,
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
    exact: bool,
}

/// Whether two adjacent exact pieces in the same contig are contiguous in reference coordinates
/// on the same strand (no deletion junction, reference jump, or strand flip).
fn seamless(a: &KeptSpan, b: &KeptSpan) -> bool {
    a.exact
        && b.exact
        && a.contig == b.contig
        && a.end == b.start
        && a.reverse == b.reverse
        && if !a.reverse {
            a.rep_start + a.rep_len == b.rep_start
        } else {
            b.rep_start + b.rep_len == a.rep_start
        }
}

/// For each `INDEX_BASES` member bases, how many reference tiles (of `tile` bases) its kept
/// pieces use, the ascending reference tile ids concatenated across rows, and 2-bit slice-free
/// certificates (`CERT_EXACT`, `CERT_CONT`) derived strictly from final kept pieces.
fn member_tiles(
    pieces: &[Drafted],
    table: &ContigTable,
    tile: u64,
) -> (Vec<u32>, Vec<u32>, Vec<u8>) {
    let mut cells = Vec::new();
    let mut kept = Vec::new();
    for piece in pieces.iter().filter(|piece| !piece.literal) {
        let span = piece.entry_span(table);
        if span.is_empty() {
            continue;
        }
        let rep_start = u64::from(piece.record.rep_start);
        let rep_len = u64::from(piece.record.rep_length);
        let t = (rep_start / tile) as u32;
        let rows = span.start / INDEX_BASES..=(span.end - 1) / INDEX_BASES;
        cells.extend(rows.map(|k| (k, t)));
        kept.push(KeptSpan {
            start: span.start,
            end: span.end,
            contig: piece.record.contig,
            rep_start,
            rep_len,
            reverse: piece.record.flags & REVERSE != 0,
            exact: piece.script.is_empty() && piece.record.length == piece.record.rep_length,
        });
    }
    cells.sort_unstable();
    cells.dedup();
    kept.sort_unstable_by_key(|p| p.start);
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
            && row_tiles.windows(2).all(|w| w[1] == w[0] + 1);
        if exact_ok {
            let mut cursor = row_start;
            let mut prev: Option<&KeptSpan> = None;
            let mut j = idx;
            while j < kept.len() && kept[j].start < row_end {
                let cur = &kept[j];
                if !cur.exact
                    || cur.start > cursor
                    || (prev.is_some() && cur.start != cursor)
                    || prev.is_some_and(|p| p.contig == cur.contig && !seamless(p, cur))
                {
                    exact_ok = false;
                    break;
                }
                cursor = cur.end.min(row_end);
                prev = Some(cur);
                j += 1;
            }
            if cursor != row_end {
                exact_ok = false;
            }
        }
        let cont_ok = if k == 0 {
            false
        } else if table
            .contig_at(row_start)
            .is_some_and(|(_, r)| r.start == row_start)
        {
            true
        } else if let Some(right) = kept.get(idx) {
            if right.start < row_start {
                right.exact
            } else if right.start == row_start {
                idx > 0 && seamless(&kept[idx - 1], right)
            } else {
                false
            }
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

/// Rebuilds member codes from oriented reference codes and a piece script.
fn rebuild(oriented: &[u8], script: &[Edit], out: &mut Vec<u8>) -> Result<(), IndexError> {
    out.clear();
    let mut at = 0usize;
    let take = |at: usize, skip: u32| {
        let end = at
            .checked_add(skip as usize)
            .filter(|&end| end <= oriented.len());
        end.ok_or_else(layout_wrong)
    };
    for edit in script {
        match edit {
            Edit::Snp { skip, xor } => {
                let end = take(at, *skip)?;
                out.extend_from_slice(&oriented[at..end]);
                if end >= oriented.len() || !(1..=3).contains(xor) {
                    return Err(layout_wrong());
                }
                out.push(oriented[end] ^ *xor);
                at = end + 1;
            }
            Edit::Del { skip, length } => {
                let end = take(at, *skip)?;
                out.extend_from_slice(&oriented[at..end]);
                at = take(end, *length)?;
            }
            Edit::Ins {
                skip,
                length,
                packed,
            } => {
                let end = take(at, *skip)?;
                out.extend_from_slice(&oriented[at..end]);
                if packed.len() != (*length as usize).div_ceil(4) {
                    return Err(layout_wrong());
                }
                out.extend_from_slice(&unpack_codes(packed, *length as usize));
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

/// The complement of each upper case ASCII base.
const COMPLEMENT: [u8; 256] = {
    let mut table = [0u8; 256];
    (table[b'A' as usize], table[b'C' as usize]) = (b'T', b'G');
    (table[b'G' as usize], table[b'T' as usize]) = (b'C', b'A');
    table
};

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
    if piece.record.flags & REVERSE == 0 {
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
            encode_block(&chunk_buf, &mut stored)?;
            name_chunks.push(stored);
            chunk_buf.clear();
            in_chunk = 0;
        }
    }
    if in_chunk > 0 {
        let mut stored = Vec::new();
        encode_block(&chunk_buf, &mut stored)?;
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
            encode_block(&chunk_buf, &mut stored)?;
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
        encode_block(&chunk_buf, &mut stored)?;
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
