//! The edit slice of one reference tile and member group: which bases of the tile each member
//! piece copies, the substitutions of all pieces as shared sites, and their indels.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::IndexError;
use super::packed::{pack_codes, unpack_2bit_slice};
use integer_encoding::VarInt;
use std::ops::Range;

/// Piece tags: the member reads the tile on the reverse strand; the piece starts at the first
/// base of the tile; it ends at the last one; it has indels.
const REVERSE: u8 = 1;
const FROM_START: u8 = 2;
const TO_END: u8 = 4;
const INDELS: u8 = 8;
/// The piece is of the member before; it holds bases of its own and copies none.
const SAME: u8 = 16;
const LITERAL: u8 = 32;
const TAGS: u8 = 63;
/// Indel kinds below the step of an indel: deleted bases, inserted bases, or both in this order.
const DELETES: u64 = 1;
const INSERTS: u64 = 2;

/// The base that `xor` makes of each upper case base, by `xor - 1` and the low bits of the base.
const MUTATED: [[u8; 32]; 3] = {
    let mut table = [[0u8; 32]; 3];
    let mut xor = 1;
    while xor < 4 {
        let mut code = 0;
        while code < 4 {
            table[xor - 1][(b"ACGT"[code] & 31) as usize] = b"ACGT"[code ^ xor];
            code += 1;
        }
        xor += 1;
    }
    table
};

/// One difference of a member piece from its oriented reference bases, `skip` bases after the
/// previous one.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(super) enum Edit<'a> {
    /// A substitution: the member code is the oriented reference code xor `xor` (1 to 3).
    Snp { skip: u32, xor: u8 },
    /// `length` oriented reference bases that the member lacks.
    Del { skip: u32, length: u32 },
    /// `length` member bases that the reference lacks, at two bits each.
    Ins {
        skip: u32,
        length: u32,
        packed: &'a [u8],
    },
}

/// The edits of a member piece as words, since a cluster holds millions while it is encoded:
/// `skip << 2 | xor` for a substitution, else `skip << 2`, then `length << 1`, whose lowest bit
/// marks an insertion with its packed bases in the words after it.
#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub(super) struct Script(Vec<u32>);

impl Script {
    pub(super) fn push(&mut self, edit: Edit<'_>) {
        match edit {
            Edit::Snp { skip, xor } => {
                debug_assert!((1..=3).contains(&xor));
                self.0.push(skip << 2 | u32::from(xor));
            }
            Edit::Del { skip, length } => self.0.extend([skip << 2, length << 1]),
            Edit::Ins {
                skip,
                length,
                packed,
            } => {
                self.0.extend([skip << 2, length << 1 | 1]);
                self.0.extend(packed.chunks(4).map(|part| {
                    let mut word = [0; 4];
                    word[..part.len()].copy_from_slice(part);
                    u32::from_ne_bytes(word)
                }));
            }
        }
    }

    /// Adds the insertion of the bases with codes `codes` after `skip` reference bases.
    pub(super) fn insert(&mut self, skip: u32, codes: &[u8]) {
        self.push(Edit::Ins {
            skip,
            length: codes.len() as u32,
            packed: &pack_codes(codes),
        });
    }

    pub(super) fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    /// Gives back the room for more edits.
    pub(super) fn shrink(&mut self) {
        self.0.shrink_to_fit();
    }

    pub(super) fn edits(&self) -> impl Iterator<Item = Edit<'_>> {
        let mut words = self.0.as_slice();
        std::iter::from_fn(move || {
            let (&head, rest) = words.split_first()?;
            let (skip, xor) = (head >> 2, (head & 3) as u8);
            if xor != 0 {
                words = rest;
                return Some(Edit::Snp { skip, xor });
            }
            let (&tail, rest) = rest.split_first()?;
            let length = tail >> 1;
            if tail & 1 == 0 {
                words = rest;
                return Some(Edit::Del { skip, length });
            }
            let (own, rest) = rest.split_at_checked(length.div_ceil(16) as usize)?;
            words = rest;
            Some(Edit::Ins {
                skip,
                length,
                packed: &bytemuck::cast_slice(own)[..length.div_ceil(4) as usize],
            })
        })
    }
}

/// One member piece to store: member bases `start..start + length` (entry coordinates) that
/// `script` makes of tile bases `rep_start..rep_start + rep_length`. One of no tile bases holds
/// the bases that its script inserts.
#[derive(Clone, Copy, Debug)]
pub(super) struct SlicePiece<'a> {
    pub member: u32,
    pub start: u64,
    pub length: u32,
    pub rep_start: u32,
    pub rep_length: u32,
    pub reverse: bool,
    pub script: &'a Script,
}

/// An indel of a piece `at` oriented tile bases from its start: it skips `deleted` tile bases,
/// then adds `inserted` bases, which lie at byte `from` of the inserted bases of the slice.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct Indel {
    at: u32,
    deleted: u32,
    inserted: u32,
    from: u32,
}

/// Encodes `pieces` of one tile of `tile_bases` bases as columns: tags, members, starts, tile
/// places, indels, the ascending sites, the pieces that take each site, and inserted bases.
pub(super) fn encode_slice(pieces: &[SlicePiece<'_>], tile_bases: u64) -> Vec<u8> {
    let mut order: Vec<&SlicePiece<'_>> = pieces.iter().collect();
    order.sort_unstable_by_key(|piece| (piece.member, piece.start));
    // Each taken site above the piece that takes it, so that both sort as one number.
    let mut taken: Vec<u64> = Vec::new();
    let room = 2 * pieces.len();
    let [mut tags, mut members, mut starts, mut lengths, mut places] =
        [(); 5].map(|()| Vec::with_capacity(room));
    let [mut indels, mut inserted] = [const { Vec::new() }; 2];
    let (mut member, mut end, mut edge) = (0u32, 0u64, 0..0u32);
    for (index, &piece) in order.iter().enumerate() {
        let rep_end = piece.rep_start + piece.rep_length;
        let mut tag = if piece.reverse { REVERSE } else { 0 };
        if index > 0 && piece.member == member {
            tag |= SAME;
        } else {
            put(&mut members, u64::from(piece.member - member));
            (member, end, edge) = (piece.member, 0, 0..0);
        }
        put(&mut starts, piece.start - end);
        end = piece.start + u64::from(piece.length);
        if piece.rep_length == 0 {
            put(&mut lengths, u64::from(piece.length));
            for edit in piece.script.edits() {
                if let Edit::Ins { packed, .. } = edit {
                    inserted.extend_from_slice(packed);
                }
            }
            tags.push(tag | LITERAL);
            continue;
        }
        if piece.rep_start == 0 {
            tag |= FROM_START;
        }
        if u64::from(rep_end) == tile_bases {
            tag |= TO_END;
        }
        if tag & (FROM_START | TO_END) != FROM_START | TO_END {
            put(&mut lengths, u64::from(piece.rep_length));
        }
        if tag & (FROM_START | TO_END) == 0 {
            // The next piece of a member mostly goes on where the one before left the tile.
            let step = match piece.reverse {
                true => i64::from(edge.start) - i64::from(rep_end),
                false => i64::from(piece.rep_start) - i64::from(edge.end),
            };
            put(&mut places, zigzag(step));
        }
        edge = piece.rep_start..rep_end;
        let changes = split_script(piece, index as u32, &mut taken, &mut inserted);
        if !changes.is_empty() {
            tag |= INDELS;
            put(&mut indels, changes.len() as u64);
            let mut passed = 0;
            for change in changes {
                let kind = u64::from(change.deleted > 0) * DELETES
                    + u64::from(change.inserted > 0) * INSERTS;
                put(&mut indels, u64::from(change.at - passed) << 2 | kind);
                for length in [change.deleted, change.inserted] {
                    if length > 0 {
                        put(&mut indels, u64::from(length));
                    }
                }
                passed = change.at + change.deleted;
            }
        }
        tags.push(tag);
    }
    taken.sort_unstable();
    let (mut sites, mut marks) = (Vec::new(), Vec::new());
    let mut cover = Cover::new(order.iter().map(|p| (p.rep_start, p.rep_length)));
    let (mut count, mut before) = (0usize, 0u32);
    for takers in taken.chunk_by(|a, b| a >> 32 == b >> 32) {
        let site = (takers[0] >> 32) as u32;
        let position = site >> 2;
        put(
            &mut sites,
            u64::from(position - before) << 2 | u64::from(site & 3),
        );
        (before, count) = (position, count + 1);
        let covering = cover.at(position);
        let mark = marks.len();
        marks.resize(mark + covering.len().div_ceil(8), 0u8);
        for &taker in takers {
            if let Ok(bit) = covering.binary_search(&(taker as u32)) {
                marks[mark + bit / 8] |= 1 << (bit % 8);
            }
        }
    }
    let mut out = Vec::with_capacity(8 + tags.len() + sites.len() + marks.len() + inserted.len());
    put(&mut out, order.len() as u64);
    put(&mut out, count as u64);
    for column in [
        tags, members, starts, lengths, places, indels, sites, marks, inserted,
    ] {
        out.extend_from_slice(&column);
    }
    out
}

/// Splits the script of piece `index` into its indels, in order, and the sites it takes, added
/// to `taken`; inserted bases go to `inserted`, each insertion from a byte of its own.
fn split_script(
    piece: &SlicePiece<'_>,
    index: u32,
    taken: &mut Vec<u64>,
    inserted: &mut Vec<u8>,
) -> Vec<Indel> {
    let mut indels: Vec<Indel> = Vec::new();
    let mut oriented = 0u32;
    // An edit right after an indel, with no base between, belongs to the same change.
    let mut open = false;
    for edit in piece.script.edits() {
        let (skip, deleted, added) = match edit {
            Edit::Snp { skip, xor } => {
                oriented += skip;
                let position = match piece.reverse {
                    true => piece.rep_start + piece.rep_length - 1 - oriented,
                    false => piece.rep_start + oriented,
                };
                let site = position << 2 | u32::from(xor);
                taken.push(u64::from(site) << 32 | u64::from(index));
                (oriented, open) = (oriented + 1, false);
                continue;
            }
            Edit::Del { skip, length } => (skip, length, None),
            Edit::Ins {
                skip,
                length,
                packed,
            } => (skip, 0, Some((length, packed))),
        };
        if skip > 0 {
            (oriented, open) = (oriented + skip, false);
        }
        let joined = open
            && indels
                .last()
                .is_some_and(|last| added.is_none() || last.inserted == 0);
        if !joined {
            indels.push(Indel {
                at: oriented,
                deleted: 0,
                inserted: 0,
                from: 0,
            });
        }
        if let Some(last) = indels.last_mut() {
            last.deleted += deleted;
            if let Some((length, packed)) = added {
                last.inserted = length;
                inserted.extend_from_slice(packed);
            }
        }
        (oriented, open) = (oriented + deleted, true);
    }
    indels
}

/// The pieces that cover a tile position, ascending, as the position moves up over the tile.
struct Cover {
    /// The first tile base of each piece that copies any above the piece, ascending.
    starts: Vec<u64>,
    next: usize,
    active: Vec<u32>,
    /// The first past-the-last base among the active pieces, and the position up to which none
    /// of them ends and no other one starts.
    least_end: u32,
    same_until: u32,
    ends: Vec<u32>,
}

impl Cover {
    fn new(pieces: impl Iterator<Item = (u32, u32)>) -> Self {
        let mut ends = Vec::new();
        let mut starts: Vec<u64> = Vec::new();
        for (index, (start, length)) in pieces.enumerate() {
            ends.push(start + length);
            if length > 0 {
                starts.push(u64::from(start) << 32 | index as u64);
            }
        }
        starts.sort_unstable();
        Self {
            starts,
            next: 0,
            active: Vec::new(),
            least_end: u32::MAX,
            same_until: 0,
            ends,
        }
    }

    /// The pieces that cover `position`, which must not descend between calls.
    #[inline]
    fn at(&mut self, position: u32) -> &[u32] {
        if position >= self.same_until {
            self.advance(position);
        }
        &self.active
    }

    fn advance(&mut self, position: u32) {
        if self.least_end <= position {
            let ends = &self.ends;
            self.active.retain(|&piece| ends[piece as usize] > position);
            self.least_end =
                (self.active.iter().map(|&piece| ends[piece as usize]).min()).unwrap_or(u32::MAX);
        }
        let start_of = |entry: u64| (entry >> 32) as u32;
        while let Some(&entry) = self.starts.get(self.next) {
            if start_of(entry) > position {
                break;
            }
            let (piece, end) = (entry as u32, self.ends[entry as u32 as usize]);
            self.next += 1;
            if end > position {
                if let Err(at) = self.active.binary_search(&piece) {
                    self.active.insert(at, piece);
                }
                self.least_end = self.least_end.min(end);
            }
        }
        let start = (self.starts.get(self.next)).map_or(u32::MAX, |&entry| start_of(entry));
        self.same_until = self.least_end.min(start);
    }
}

/// A checked piece of a decoded slice: member bases `start..start + length` (entry coordinates).
#[derive(Clone, Copy, Debug)]
pub(super) struct Placed {
    pub member: u32,
    pub length: u32,
    pub start: u64,
    pub rep_start: u32,
    pub rep_length: u32,
    /// Where the indels of the piece end among those of the slice.
    indels_end: u32,
    /// Where the site words of the piece end among those of the slice, and the first site word
    /// that they stand for. A piece without substitutions has none.
    words_end: u32,
    first_word: u32,
    pub reverse: bool,
}

impl Placed {
    pub(super) fn end(&self) -> u64 {
        self.start + u64::from(self.length)
    }
}

/// A decoded slice: its checked pieces by member and start, and their edits. The stored marks are
/// turned by piece, so a window tests 64 sites at once and an exact piece tests none.
#[derive(Debug)]
pub(super) struct SliceIndex {
    pieces: Vec<Placed>,
    /// Tile position and xor of each site, ascending: `position << 2 | xor`.
    sites: Vec<u32>,
    /// Per piece the words from its first to its last taken site, a bit for each site.
    words: Vec<u64>,
    indels: Vec<Indel>,
    inserted: Vec<u8>,
    /// Bytes the slice takes in memory.
    pub bytes: usize,
}

impl SliceIndex {
    /// Decodes a slice of a tile of `tile_bases` bases from its uncompressed `bytes` and checks
    /// it: `bases_of` gives the bases of a member and refuses one of another group; each piece
    /// lies in its member and tile, none overlap, and every byte has its use.
    pub(super) fn decode(
        bytes: &[u8],
        tile_bases: u64,
        bases_of: impl Fn(u32) -> Result<u64, IndexError>,
    ) -> Result<Self, IndexError> {
        let wrong = slice_wrong;
        let mut values = Values(bytes);
        let (count, site_count) = (values.count()?, values.count()?);
        if count == 0 {
            return Err(wrong());
        }
        let tags = values.take(count)?;
        if tags.iter().any(|tag| tag & !TAGS != 0) || tags[0] & SAME != 0 {
            return Err(wrong());
        }
        let mut pieces = Vec::with_capacity(count);
        let mut member = 0u32;
        for &tag in tags {
            if tag & SAME == 0 {
                let step = values.short()?;
                member = (member.checked_add(step))
                    .filter(|_| step > 0)
                    .ok_or_else(wrong)?;
            }
            pieces.push(Placed {
                member,
                length: 0,
                start: 0,
                rep_start: 0,
                rep_length: 0,
                indels_end: 0,
                words_end: 0,
                first_word: 0,
                reverse: tag & REVERSE != 0,
            });
        }
        for piece in &mut pieces {
            piece.start = values.long()?;
        }
        let tile = u32::try_from(tile_bases).map_err(|_| wrong())?;
        const WHOLE: u8 = FROM_START | TO_END;
        for (piece, &tag) in pieces.iter_mut().zip(tags) {
            if tag & LITERAL != 0 {
                (piece.length, piece.rep_length) = (values.short()?, 0);
                continue;
            }
            piece.rep_length = match tag & WHOLE {
                WHOLE => tile,
                _ => values.short()?,
            };
            if piece.rep_length == 0 || piece.rep_length > tile {
                return Err(wrong());
            }
        }
        let mut edge = 0..0u32;
        for (piece, &tag) in pieces.iter_mut().zip(tags) {
            if tag & SAME == 0 {
                edge = 0..0;
            }
            if tag & LITERAL != 0 {
                if tag & (WHOLE | INDELS) != 0 {
                    return Err(wrong());
                }
                continue;
            }
            piece.rep_start = match tag & WHOLE {
                TO_END => tile - piece.rep_length,
                0 => {
                    let step = zigzag_step(values.long()?);
                    let start = match piece.reverse {
                        true => i64::from(edge.start)
                            .checked_sub(step)
                            .and_then(|end| end.checked_sub(i64::from(piece.rep_length))),
                        false => i64::from(edge.end).checked_add(step),
                    };
                    (start.and_then(|start| u32::try_from(start).ok())).ok_or_else(wrong)?
                }
                _ => 0,
            };
            let end = (piece.rep_start.checked_add(piece.rep_length))
                .filter(|&end| end <= tile)
                .ok_or_else(wrong)?;
            edge = piece.rep_start..end;
        }
        let mut indels = Vec::new();
        let mut from = 0u32;
        let bytes_of = |bases: u32| bases.div_ceil(4);
        for (piece, &tag) in pieces.iter_mut().zip(tags) {
            if tag & LITERAL != 0 {
                indels.push(Indel {
                    at: 0,
                    deleted: 0,
                    inserted: piece.length,
                    from,
                });
                from = from.checked_add(bytes_of(piece.length)).ok_or_else(wrong)?;
            } else {
                let mut length = u64::from(piece.rep_length);
                let mut passed = 0u32;
                let listed = match tag & INDELS {
                    0 => 0,
                    _ => values.count()?,
                };
                if tag & INDELS != 0 && listed == 0 {
                    return Err(wrong());
                }
                for _ in 0..listed {
                    let head = values.long()?;
                    let step = u32::try_from(head >> 2).map_err(|_| wrong())?;
                    let mut read = |kind: u64| match head & kind {
                        0 => Ok(0),
                        _ => values.short().and_then(|length| match length {
                            0 => Err(wrong()),
                            length => Ok(length),
                        }),
                    };
                    let (deleted, inserted) = (read(DELETES)?, read(INSERTS)?);
                    let at = passed.checked_add(step).ok_or_else(wrong)?;
                    passed = (at.checked_add(deleted))
                        .filter(|&end| end <= piece.rep_length && head & 3 != 0)
                        .ok_or_else(wrong)?;
                    length = length - u64::from(deleted) + u64::from(inserted);
                    indels.push(Indel {
                        at,
                        deleted,
                        inserted,
                        from,
                    });
                    from = from.checked_add(bytes_of(inserted)).ok_or_else(wrong)?;
                }
                piece.length = u32::try_from(length).map_err(|_| wrong())?;
            }
            piece.indels_end = u32::try_from(indels.len()).map_err(|_| wrong())?;
        }
        check_places(&mut pieces, tags, bases_of)?;
        let mut sites = Vec::with_capacity(site_count);
        let mut position = 0u32;
        for _ in 0..site_count {
            let step = values.long()?;
            position = u32::try_from(step >> 2)
                .ok()
                .and_then(|step| position.checked_add(step))
                .filter(|&position| position < tile && step & 3 != 0)
                .ok_or_else(wrong)?;
            let site = position << 2 | (step & 3) as u32;
            if sites.last().is_some_and(|&last| last >= site) {
                return Err(wrong());
            }
            sites.push(site);
        }
        let words = read_marks(&mut values, &sites, &mut pieces)?;
        if values.0.len() != from as usize {
            return Err(wrong());
        }
        let inserted = values.0.to_vec();
        indels.shrink_to_fit();
        let bytes = 64
            + pieces.capacity() * size_of::<Placed>()
            + sites.capacity() * size_of::<u32>()
            + words.capacity() * size_of::<u64>()
            + indels.capacity() * size_of::<Indel>()
            + inserted.capacity();
        Ok(Self {
            pieces,
            sites,
            words,
            indels,
            inserted,
            bytes,
        })
    }

    /// The pieces of a member that overlap `range`, in member order, each with its index.
    pub(super) fn pieces_of(
        &self,
        member: usize,
        range: &Range<u64>,
    ) -> impl Iterator<Item = (usize, &Placed)> {
        let member = member as u32;
        let first = self.pieces.partition_point(|piece| {
            piece.member < member || (piece.member == member && piece.end() <= range.start)
        });
        let end = range.end;
        (self.pieces.iter().enumerate().skip(first))
            .take_while(move |(_, piece)| piece.member == member && piece.start < end)
    }

    /// Whether a piece of `member` in `range` copies bases of the tile, so a read needs them.
    pub(super) fn copies_tile(&self, member: usize, range: &Range<u64>) -> bool {
        self.pieces_of(member, range)
            .any(|(_, piece)| piece.rep_length > 0)
    }

    /// The part of `range` that piece `index` makes, and whether it copies tile bases for it.
    pub(super) fn window_of(&self, index: usize, range: &Range<u64>) -> (Range<u64>, bool) {
        let piece = &self.pieces[index];
        let window = piece.start.max(range.start)..piece.end().min(range.end);
        (window, piece.rep_length > 0)
    }

    /// Whether piece `index` reads the tile on the reverse strand.
    pub(super) fn reversed(&self, index: usize) -> bool {
        self.pieces[index].reverse
    }

    fn indels_of(&self, index: usize) -> &[Indel] {
        let from = index
            .checked_sub(1)
            .map_or(0, |before| self.pieces[before].indels_end);
        &self.indels[from as usize..self.pieces[index].indels_end as usize]
    }

    /// Calls `visit` with each site that piece `index` takes within tile bases `range` of its own,
    /// ascending, until `visit` returns false. Gives whether it never did.
    #[inline]
    fn each_site(
        &self,
        index: usize,
        range: Range<u32>,
        mut visit: impl FnMut(u32) -> bool,
    ) -> bool {
        let from = index
            .checked_sub(1)
            .map_or(0, |before| self.pieces[before].words_end) as usize;
        let piece = &self.pieces[index];
        let words = &self.words[from..piece.words_end as usize];
        if words.is_empty() {
            return true;
        }
        let first = self.sites.partition_point(|site| site >> 2 < range.start);
        let last = first + self.sites[first..].partition_point(|site| site >> 2 < range.end);
        let base = piece.first_word as usize;
        for word in (first / 64).max(base)..last.div_ceil(64).min(base + words.len()) {
            let mut taken = words[word - base];
            if word == first / 64 {
                taken &= u64::MAX << (first % 64);
            }
            if last < (word + 1) * 64 {
                taken &= (1 << (last % 64)) - 1;
            }
            while taken != 0 {
                if !visit(self.sites[word * 64 + taken.trailing_zeros() as usize]) {
                    return false;
                }
                taken &= taken - 1;
            }
        }
        true
    }

    /// The tile bases that `window` of piece `index` (entry coordinates, within the piece) copies
    /// without a change, if it does.
    pub(super) fn copied(&self, index: usize, window: Range<u64>) -> Option<Range<u32>> {
        let piece = &self.pieces[index];
        let window = window.start - piece.start..window.end - piece.start;
        let (mut member, mut oriented) = (0u64, 0u64);
        // The oriented end of the run between two indels that holds the window's first base.
        let mut run_end = u64::from(piece.rep_length);
        for indel in self.indels_of(index) {
            let end = member + u64::from(indel.at) - oriented;
            if window.start < end {
                run_end = u64::from(indel.at);
                break;
            }
            member = end + u64::from(indel.inserted);
            oriented = u64::from(indel.at + indel.deleted);
            if window.start < member {
                return None;
            }
        }
        let from = oriented + (window.start - member);
        let to = from + (window.end - window.start);
        if to > run_end {
            return None;
        }
        let range = tile_range(piece, from, to);
        self.each_site(index, range.clone(), |_| false)
            .then_some(range)
    }

    /// Calls `visit` with each run of bases of piece `index` in `range` (entry coordinates) that
    /// copies tile bases without an indel: its first base, its tile bases, and where the sites
    /// that it takes, ascending, lie among those added to `sites`.
    pub(super) fn copied_runs(
        &self,
        index: usize,
        range: &Range<u64>,
        sites: &mut Vec<u32>,
        mut visit: impl FnMut(u64, Range<u32>, Range<usize>),
    ) {
        let piece = &self.pieces[index];
        let (window, copies) = self.window_of(index, range);
        if !copies {
            return;
        }
        let window = window.start - piece.start..window.end - piece.start;
        let (mut member, mut oriented) = (0u64, 0u64);
        let changes = self.indels_of(index).iter();
        let changes = changes.map(|indel| (indel.at, indel.deleted, indel.inserted));
        for (at, deleted, inserted) in changes.chain([(piece.rep_length, 0, 0)]) {
            let end = member + u64::from(at) - oriented;
            let (from, to) = (member.max(window.start), end.min(window.end));
            if from < to {
                let first = oriented + (from - member);
                let tile = tile_range(piece, first, first + (to - from));
                let taken = sites.len();
                self.each_site(index, tile.clone(), |site| {
                    sites.push(site);
                    true
                });
                visit(piece.start + from, tile, taken..sites.len());
            }
            member = end + u64::from(inserted);
            oriented = u64::from(at + deleted);
            if member >= window.end {
                return;
            }
        }
    }

    /// Appends the bases of `window` of piece `index` (entry coordinates, within the piece) as
    /// ASCII, from the packed codes of its tile. A piece that copies no tile bases reads none.
    pub(super) fn append(&self, tile: &[u8], index: usize, window: &Range<u64>, out: &mut Vec<u8>) {
        let piece = &self.pieces[index];
        let window = window.start - piece.start..window.end - piece.start;
        let (mut member, mut oriented) = (0u64, 0u64);
        for indel in self.indels_of(index) {
            let run = u64::from(indel.at) - oriented;
            self.append_run(tile, index, (member, oriented, run), &window, out);
            member += run;
            oriented = u64::from(indel.at + indel.deleted);
            let end = member + u64::from(indel.inserted);
            let (from, to) = (member.max(window.start), end.min(window.end));
            if from < to {
                let packed = &self.inserted[indel.from as usize..];
                unpack_2bit_slice(packed, 0, from - member..to - member, out);
            }
            member = end;
            if member >= window.end {
                return;
            }
        }
        let rest = u64::from(piece.rep_length) - oriented;
        self.append_run(tile, index, (member, oriented, rest), &window, out);
    }

    /// Appends the part within `window` of `count` member bases at `member` that copy the
    /// oriented tile bases at `oriented` of piece `index`, with its substitutions.
    fn append_run(
        &self,
        tile: &[u8],
        index: usize,
        (member, oriented, count): (u64, u64, u64),
        window: &Range<u64>,
        out: &mut Vec<u8>,
    ) {
        let (start, end) = (member.max(window.start), (member + count).min(window.end));
        if start >= end {
            return;
        }
        let piece = &self.pieces[index];
        let first = oriented + (start - member);
        let range = tile_range(piece, first, first + (end - start));
        let mark = out.len();
        let packed = u64::from(range.start)..u64::from(range.end);
        unpack_2bit_slice(tile, 0, packed, out);
        let bases = &mut out[mark..];
        self.each_site(index, range.clone(), |site| {
            let base = &mut bases[((site >> 2) - range.start) as usize];
            *base = MUTATED[(site & 3) as usize - 1][usize::from(*base & 31)];
            true
        });
        if piece.reverse {
            bases.reverse();
            for base in bases {
                // A and T differ in the bits 0x15, C and G, which alone have bit 1, in 0x04.
                *base ^= 0x15 ^ (0x11 & (*base >> 1 & 1).wrapping_neg());
            }
        }
    }

    #[cfg(test)]
    pub(super) fn pieces(&self) -> &[Placed] {
        &self.pieces
    }

    /// Substitutions, deletions and insertions of piece `index`, to audit stored slices.
    #[cfg(test)]
    pub(super) fn edit_counts(&self, index: usize) -> (u64, u64, u64) {
        let piece = &self.pieces[index];
        let mut snps = 0;
        let own = piece.rep_start..piece.rep_start + piece.rep_length;
        self.each_site(index, own, |_| {
            snps += 1;
            true
        });
        let indels = self.indels_of(index);
        let count = |kind: fn(&Indel) -> u32| indels.iter().filter(|i| kind(i) > 0).count() as u64;
        (snps, count(|i| i.deleted), count(|i| i.inserted))
    }

    #[cfg(test)]
    pub(super) fn part_counts(&self) -> (usize, usize) {
        (self.sites.len(), self.inserted.len())
    }
}

/// The tile bases of oriented bases `from..to` of `piece`.
fn tile_range(piece: &Placed, from: u64, to: u64) -> Range<u32> {
    match piece.reverse {
        true => {
            let end = piece.rep_start + piece.rep_length;
            end - to as u32..end - from as u32
        }
        false => piece.rep_start + from as u32..piece.rep_start + to as u32,
    }
}

/// Turns the stored starts of `pieces`, steps within a member, into entry coordinates and checks
/// that every piece holds bases and ends within its member.
fn check_places(
    pieces: &mut [Placed],
    tags: &[u8],
    bases_of: impl Fn(u32) -> Result<u64, IndexError>,
) -> Result<(), IndexError> {
    let (mut before, mut bases) = (0u64, 0u64);
    for (piece, &tag) in pieces.iter_mut().zip(tags) {
        if tag & SAME == 0 {
            (before, bases) = (0, bases_of(piece.member)?);
        }
        piece.start = piece.start.checked_add(before).ok_or_else(slice_wrong)?;
        before = (piece.start.checked_add(u64::from(piece.length)))
            .filter(|&end| end <= bases && piece.length > 0)
            .ok_or_else(slice_wrong)?;
    }
    Ok(())
}

/// Takes the marks of all `sites` from `values`, a bit per site for each piece that covers it, and
/// gives them as words by piece; bits past the last covering piece are damage.
fn read_marks(
    values: &mut Values<'_>,
    sites: &[u32],
    pieces: &mut [Placed],
) -> Result<Vec<u64>, IndexError> {
    let stride = sites.len().div_ceil(64);
    let mut table = vec![0u64; stride * pieces.len()];
    let mut cover = Cover::new((pieces.iter()).map(|piece| (piece.rep_start, piece.rep_length)));
    for (site, position) in sites.iter().map(|site| site >> 2).enumerate() {
        let covering = cover.at(position);
        if covering.is_empty() {
            return Err(slice_wrong());
        }
        let rest = values.0;
        let marks = values.take(covering.len().div_ceil(8))?;
        let spare = covering.len() % 8;
        if spare != 0 && marks.last().is_some_and(|last| last >> spare != 0) {
            return Err(slice_wrong());
        }
        for (word, covering) in covering.chunks(64).enumerate() {
            // Whole words are read past the marks where the slice goes on, then cut to them.
            let mut left = match rest[8 * word..].first_chunk() {
                Some(bytes) => u64::from_le_bytes(*bytes),
                None => (marks[8 * word..].iter().rev())
                    .fold(0, |all, &byte| all << 8 | u64::from(byte)),
            } & u64::MAX >> (64 - covering.len());
            while left != 0 {
                let piece = covering[left.trailing_zeros() as usize] as usize;
                table[piece * stride + site / 64] |= 1 << (site % 64);
                left &= left - 1;
            }
        }
    }
    let mut words = Vec::new();
    for (index, piece) in pieces.iter_mut().enumerate() {
        let row = &table[index * stride..][..stride];
        if let Some(first) = row.iter().position(|&word| word != 0) {
            let last = row.iter().rposition(|&word| word != 0).unwrap_or(first);
            words.extend_from_slice(&row[first..=last]);
            piece.first_word = first as u32;
        }
        piece.words_end = u32::try_from(words.len()).map_err(|_| slice_wrong())?;
    }
    words.shrink_to_fit();
    Ok(words)
}

/// Reads the varints and byte strings of an encoded directory or slice in order.
pub(super) struct Values<'a>(pub &'a [u8]);

impl<'a> Values<'a> {
    /// The next varint; one byte in most cases, which takes no loop.
    #[inline(always)]
    pub(super) fn long(&mut self) -> Result<u64, IndexError> {
        match self.0.split_first() {
            Some((&byte, rest)) if byte < 0x80 => {
                self.0 = rest;
                Ok(u64::from(byte))
            }
            _ => self.wide(),
        }
    }

    /// The next varint, of any length.
    fn wide(&mut self) -> Result<u64, IndexError> {
        let (value, used) = u64::decode_var(self.0).ok_or_else(slice_wrong)?;
        self.0 = &self.0[used..];
        Ok(value)
    }

    #[inline(always)]
    pub(super) fn short(&mut self) -> Result<u32, IndexError> {
        u32::try_from(self.long()?).map_err(|_| slice_wrong())
    }

    /// A count of values that each take a byte at least, so it never reserves past the input.
    pub(super) fn count(&mut self) -> Result<usize, IndexError> {
        let count = self.long()?;
        match count <= self.0.len() as u64 {
            true => Ok(count as usize),
            false => Err(slice_wrong()),
        }
    }

    pub(super) fn list(&mut self) -> Result<Vec<u32>, IndexError> {
        let count = self.count()?;
        let mut list = Vec::with_capacity(count);
        for _ in 0..count {
            list.push(self.short()?);
        }
        Ok(list)
    }

    pub(super) fn bytes(&mut self) -> Result<&'a [u8], IndexError> {
        let length = self.count()?;
        self.take(length)
    }

    /// The next `length` bytes.
    pub(super) fn take(&mut self, length: usize) -> Result<&'a [u8], IndexError> {
        let (bytes, rest) = (self.0.split_at_checked(length)).ok_or_else(slice_wrong)?;
        self.0 = rest;
        Ok(bytes)
    }
}

/// Appends `value` as a LEB128 varint; one byte in most cases, which takes no loop.
#[inline]
pub(super) fn put(out: &mut Vec<u8>, value: u64) {
    if value < 0x80 {
        out.push(value as u8);
        return;
    }
    // Encoded in place, as copying a buffer of varying length takes longer than the encoding.
    let at = out.len();
    out.extend_from_slice(&[0; 10]);
    let used = value.encode_var(&mut out[at..]);
    out.truncate(at + used);
}

/// A signed step as an unsigned varint value: small steps either way stay small.
pub(super) fn zigzag(step: i64) -> u64 {
    ((step << 1) ^ (step >> 63)) as u64
}

/// The step that `zigzag` gave as `value`.
fn zigzag_step(value: u64) -> i64 {
    (value >> 1) as i64 ^ -((value & 1) as i64)
}

/// `base` moved by the step that `zigzag` gave as `value`, if it stays within `u64`.
pub(super) fn add_zigzag(base: u64, value: u64) -> Option<u64> {
    base.checked_add_signed(zigzag_step(value))
}

fn slice_wrong() -> IndexError {
    IndexError::format("cluster sequence layout")
}

#[cfg(test)]
#[path = "edit_slice_tests.rs"]
mod tests;
