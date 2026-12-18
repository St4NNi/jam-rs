//! Routes contigs of multi-contig samples into slot packs of shared contigs: FracMinHash samples
//! of canonical k-mers per contig, external sorts of key postings and votes, and leader groups.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

// Routing only proposes groups. A pack keeps its contigs only once its encode stores fewer
// bytes than they do, and every slot is rebuilt and compared while it is encoded.

use super::{AtPath, IndexError};
use crate::seeds::base_code;
use rayon::prelude::*;
use std::cmp::Reverse;
use std::collections::BinaryHeap;
use std::io::{BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::Mutex;

/// Contigs shorter than this stay in their sample: the delta coder keeps shorter novel stretches
/// as literals, so they would share no reference.
pub(crate) const MIN_CONTIG: u64 = 256;
/// Contigs longer than this stay in their sample, so a pack holds many of them.
pub(crate) const MAX_CONTIG: u64 = 4_000_000;
/// Bases of one key, a canonical k-mer: 21, or 25 once the routed samples hold more than
/// `WIDE_BASES` bases, where a 21-mer of one contig often occurs by chance in another.
const KEY_BASES: u32 = 21;
const WIDE_KEY: u32 = 25;
const WIDE_BASES: u64 = 120_000_000_000;
/// Mixed values below this, one in 256, are the keys of a contig (FracMinHash): a short contig
/// and a long one that holds it keep the same keys of their shared stretch.
const KEY_LIMIT: u64 = 1 << 56;
/// Contigs shorter than this keep three keys at least, longer ones eight, topped up with their
/// smallest values past `KEY_LIMIT`: each contig keeps its former bottom sketch, so two copies
/// of one span share a key as often as before.
const SHORT_CONTIG: u64 = 1_024;
const SHORT_FLOOR: usize = 3;
const LONG_FLOOR: usize = 8;
/// Bytes of postings or votes sorted in memory before they go to disk as one run: two buffers
/// with the sort scratch keep routing within 512 MiB.
const RUN_BYTES: usize = 128 << 20;
/// Postings a thread gathers before it adds them to the shared run.
const LOCAL_RECORDS: usize = 1 << 16;
/// Owners of one key at most: keys of more, such as repeats, vote for nothing, so no key costs
/// quadratic work.
const HOT_OWNERS: usize = 1_024;
/// Runs that one merge reads at once at most, each through a 64 KiB buffer and a descriptor:
/// more runs merge in groups into longer runs first.
const MERGE_RUNS: usize = 64;
/// Followers kept at most, 16 bytes each, held twice while their chains flatten.
const MAX_FOLLOWERS: usize = 16 << 20;
/// Steps at most from a follower up its chain of leaders.
const MAX_HOPS: usize = 16;
/// Slots and bases of one slot pack at most; a placement names slots below 8,192.
pub(crate) const PACK_SLOTS: usize = 4_096;
pub(crate) const PACK_BASES: u64 = 32_000_000;

/// A contig of a routed sample: the sample, by its place among them, in the upper 32 bits and the
/// contig in the lower ones. Its order breaks every tie.
pub(crate) type Owner = u64;

/// The owner of `contig` of `sample`.
pub(crate) fn owner(sample: usize, contig: usize) -> Owner {
    (sample as u64) << 32 | contig as u64
}

/// The sample and contig of an owner.
pub(crate) fn parts(owner: Owner) -> (usize, usize) {
    (
        (owner >> 32) as usize,
        (owner & u64::from(u32::MAX)) as usize,
    )
}

/// A visitor of the contigs of a sample: their place and ASCII bases.
pub(crate) type ContigVisit<'a> = dyn FnMut(usize, &[u8]) -> Result<(), IndexError> + 'a;

/// The contigs and bases of a sample.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub(crate) struct Extent {
    pub contigs: u64,
    pub bases: u64,
}

/// The samples to route, read one contig at a time.
pub(crate) trait Samples: Sync {
    fn count(&self) -> usize;
    /// The contigs and bases of `sample`, without reading its bases.
    fn extent(&self, sample: usize) -> Result<Extent, IndexError>;
    /// Calls `visit(contig, bases)` for every contig of `sample` in order, bases as ASCII.
    fn with_contigs(&self, sample: usize, visit: &mut ContigVisit<'_>) -> Result<(), IndexError>;
}

/// Groups of related contigs, each led by its longest member, and the bases of every contig.
pub(crate) struct Routes {
    pub groups: Vec<Vec<Owner>>,
    pub lengths: Vec<Vec<u32>>,
}

impl Routes {
    /// Bases of the contig of `owner`.
    pub(crate) fn length(&self, owner: Owner) -> u64 {
        let (sample, contig) = parts(owner);
        u64::from(self.lengths[sample][contig])
    }

    /// Takes the contigs of the samples that `dropped` marks out of their groups, and drops the
    /// groups left with one contig; the next member leads a group whose leader left.
    pub(crate) fn drop_samples(&mut self, dropped: &[bool]) {
        for group in &mut self.groups {
            group.retain(|&owner| !dropped[parts(owner).0]);
        }
        self.groups.retain(|group| group.len() > 1);
    }
}

/// Routes the contigs of `samples`, with sorted runs in a temporary directory below `scratch`
/// that is gone when this returns. Contigs that share a key with a longer contig of another
/// sample vote for it as their leader; each follows the leader of most votes, flattened.
pub(crate) fn route(samples: &impl Samples, scratch: &Path) -> Result<Routes, IndexError> {
    let directory = tempfile::Builder::new()
        .prefix("jam-route")
        .tempdir_in(scratch)
        .at(scratch)?;
    let extents = (0..samples.count())
        .into_par_iter()
        .map(|sample| samples.extent(sample))
        .collect::<Result<Vec<_>, IndexError>>()?;
    let k = match extents.iter().map(|extent| extent.bases).sum::<u64>() > WIDE_BASES {
        true => WIDE_KEY,
        false => KEY_BASES,
    };
    let limit = RUN_BYTES / 16;
    let keys = Runs::new(directory.path().join("keys"), limit);
    let (postings, lengths) = sketch_samples(samples, &extents, k, keys)?;
    let mut votes = Runs::new(directory.path().join("votes"), limit);
    let length = |owner: Owner| {
        let (sample, contig) = parts(owner);
        lengths[sample][contig]
    };
    let mut owners = Vec::with_capacity(HOT_OWNERS);
    let mut current = None;
    for posting in postings.merge()? {
        let [key, owner] = posting?;
        if current != Some(key) {
            vote(&owners, &length, &mut votes)?;
            (current, owners) = (Some(key), Vec::with_capacity(HOT_OWNERS));
        }
        if owners.len() <= HOT_OWNERS {
            owners.push(owner);
        }
    }
    vote(&owners, &length, &mut votes)?;
    let mut leaders: Vec<(Owner, Owner)> = Vec::new();
    let mut tally: Vec<(Owner, u32)> = Vec::new();
    let mut follower = None;
    for record in votes.merge()? {
        let [from, to] = record?;
        if follower != Some(from) {
            elect(follower, &tally, &length, &mut leaders);
            (follower, tally) = (Some(from), Vec::new());
            if leaders.len() >= MAX_FOLLOWERS {
                break;
            }
        }
        match tally.last_mut() {
            Some((leader, count)) if *leader == to => *count += 1,
            _ => tally.push((to, 1)),
        }
    }
    elect(follower, &tally, &length, &mut leaders);
    drop(directory);
    Ok(Routes {
        groups: flattened_groups(leaders),
        lengths,
    })
}

/// Packs the groups of `routes` in order into slot packs of at most `PACK_SLOTS` slots and
/// `PACK_BASES` bases, each led by the leader of its first group; a group past either cap is
/// cut into parts, each led by its first member.
pub(crate) fn pack_groups(routes: &Routes) -> Vec<Vec<Owner>> {
    let mut packs = Vec::new();
    let (mut pack, mut bases) = (Vec::new(), 0u64);
    let mut close = |pack: &mut Vec<Owner>, bases: &mut u64| {
        if pack.len() > 1 {
            packs.push(std::mem::take(pack));
        }
        pack.clear();
        *bases = 0;
    };
    for group in &routes.groups {
        let mut part = Vec::new();
        let mut part_bases = 0;
        let mut parts = Vec::new();
        for &member in group {
            let length = routes.length(member);
            if !part.is_empty() && (part.len() == PACK_SLOTS || part_bases + length > PACK_BASES) {
                parts.push((std::mem::take(&mut part), part_bases));
                part_bases = 0;
            }
            part.push(member);
            part_bases += length;
        }
        parts.push((part, part_bases));
        for (part, part_bases) in parts {
            if pack.len() + part.len() > PACK_SLOTS || bases + part_bases > PACK_BASES {
                close(&mut pack, &mut bases);
            }
            pack.extend(part);
            bases += part_bases;
        }
    }
    close(&mut pack, &mut bases);
    packs
}

/// Sketches every contig of `samples` in parallel into the runs `postings` with keys of `k`
/// bases, and gives these with the bases of every contig, which must match their `extents`.
fn sketch_samples(
    samples: &impl Samples,
    extents: &[Extent],
    k: u32,
    postings: Runs,
) -> Result<(Runs, Vec<Vec<u32>>), IndexError> {
    let shared = Mutex::new(postings);
    let lengths = (0..samples.count())
        .into_par_iter()
        .map(|sample| {
            let (mut lengths, mut bases) = (Vec::new(), 0u64);
            let mut local = Vec::with_capacity(LOCAL_RECORDS);
            let mut keys = Vec::new();
            samples.with_contigs(sample, &mut |contig, sequence| {
                lengths.push(u32::try_from(sequence.len()).unwrap_or(u32::MAX));
                let length = sequence.len() as u64;
                bases += length;
                if (MIN_CONTIG..=MAX_CONTIG).contains(&length) {
                    let floor = if length < SHORT_CONTIG {
                        SHORT_FLOOR
                    } else {
                        LONG_FLOOR
                    };
                    sampled_keys(sequence, k, floor, &mut keys);
                    let owner = owner(sample, contig);
                    local.extend(keys.iter().map(|&key| [key, owner]));
                }
                if local.len() >= LOCAL_RECORDS {
                    crate::storage::lock(&shared).extend(&mut local)?;
                }
                Ok(())
            })?;
            crate::storage::lock(&shared).extend(&mut local)?;
            let extent = Extent {
                contigs: lengths.len() as u64,
                bases,
            };
            match extent == extents[sample] {
                true => Ok(lengths),
                false => Err(IndexError::format("routed sample extent")),
            }
        })
        .collect::<Result<Vec<_>, IndexError>>()?;
    let postings = shared.into_inner().unwrap_or_else(|e| e.into_inner());
    Ok((postings, lengths))
}

/// Fills `keys` with the distinct mixed values below `KEY_LIMIT` of the canonical `k`-mers of
/// `bases`, sorted, then with their smallest other values until it holds `floor`. K-mers with a
/// byte other than A, C, G or T have no value; a sequence without a clean k-mer has no key.
fn sampled_keys(bases: &[u8], k: u32, floor: usize, keys: &mut Vec<u64>) {
    keys.clear();
    let mask = (1u64 << (2 * k)) - 1;
    let mut spare = [u64::MAX; LONG_FLOOR];
    let floor = floor.clamp(1, LONG_FLOOR);
    let (mut forward, mut reverse, mut valid) = (0u64, 0u64, 0u32);
    for &byte in bases {
        let Some(code) = base_code(byte) else {
            valid = 0;
            continue;
        };
        let code = u64::from(code);
        forward = ((forward << 2) | code) & mask;
        reverse = (reverse >> 2) | ((3 - code) << (2 * (k - 1)));
        valid = valid.saturating_add(1);
        if valid < k {
            continue;
        }
        let key = mix(forward.min(reverse));
        if key < KEY_LIMIT {
            keys.push(key);
        } else if key < spare[floor - 1] && !spare[..floor].contains(&key) {
            let at = spare[..floor].partition_point(|&k| k < key);
            spare.copy_within(at..floor - 1, at + 1);
            spare[at] = key;
        }
    }
    keys.sort_unstable();
    keys.dedup();
    let wanted = floor.saturating_sub(keys.len());
    keys.extend(
        spare
            .into_iter()
            .take(wanted)
            .filter(|&key| key != u64::MAX),
    );
}

/// A strong 64-bit mix of a k-mer, so the keys are a fair sample.
fn mix(mut value: u64) -> u64 {
    value ^= value >> 30;
    value = value.wrapping_mul(0xbf58_476d_1ce4_e5b9);
    value ^= value >> 27;
    value = value.wrapping_mul(0x94d0_49bb_1331_11eb);
    value ^ (value >> 31)
}

/// Adds the votes of the contigs of one key, sorted: each votes for the longest of them, the
/// lowest owner on ties, when they come from two samples at least and are not too many.
fn vote(
    owners: &[Owner],
    length: &impl Fn(Owner) -> u32,
    votes: &mut Runs,
) -> Result<(), IndexError> {
    let samples = owners
        .windows(2)
        .filter(|pair| pair[0] >> 32 != pair[1] >> 32)
        .count()
        + 1;
    if owners.len() < 2 || owners.len() > HOT_OWNERS || samples < 2 {
        return Ok(());
    }
    let leader = (owners.iter().copied())
        .max_by_key(|&owner| (length(owner), Reverse(owner)))
        .unwrap_or_default();
    for &owner in owners.iter().filter(|&&owner| owner != leader) {
        votes.push([owner, leader])?;
    }
    Ok(())
}

/// Keeps the leader of most votes of `follower`, the longest and then the lowest on ties.
fn elect(
    follower: Option<Owner>,
    tally: &[(Owner, u32)],
    length: &impl Fn(Owner) -> u32,
    leaders: &mut Vec<(Owner, Owner)>,
) {
    let best =
        (tally.iter()).max_by_key(|&&(leader, count)| (count, length(leader), Reverse(leader)));
    if let (Some(follower), Some(&(leader, _))) = (follower, best) {
        leaders.push((follower, leader));
    }
}

/// The groups of followers sorted by follower, each led by the leader at the end of its chain:
/// a leader is always longer, or as long and lower, so chains end. A follower whose chain is
/// longer than `MAX_HOPS` stays alone, so no contig leads and follows at once.
fn flattened_groups(mut leaders: Vec<(Owner, Owner)>) -> Vec<Vec<Owner>> {
    for at in 0..leaders.len() {
        let mut root = leaders[at].1;
        for _ in 0..MAX_HOPS {
            match leaders.binary_search_by_key(&root, |&(follower, _)| follower) {
                Ok(next) => root = leaders[next].1,
                Err(_) => break,
            }
        }
        leaders[at].1 = root;
    }
    let follows = |owner: Owner| leaders.binary_search_by_key(&owner, |&(f, _)| f).is_ok();
    let mut pairs: Vec<(Owner, Owner)> = (leaders.iter())
        .filter(|&&(_, root)| !follows(root))
        .map(|&(follower, root)| (root, follower))
        .collect();
    pairs.sort_unstable();
    (pairs.chunk_by(|a, b| a.0 == b.0))
        .map(|group| {
            std::iter::once(group[0].0)
                .chain(group.iter().map(|p| p.1))
                .collect()
        })
        .collect()
}

/// Records of two words sorted on disk in runs of at most `limit` records, then merged in
/// order.
struct Runs {
    stem: PathBuf,
    limit: usize,
    files: Vec<PathBuf>,
    buffer: Vec<[u64; 2]>,
}

impl Runs {
    fn new(stem: PathBuf, limit: usize) -> Self {
        Self {
            stem,
            limit,
            files: Vec::new(),
            buffer: Vec::new(),
        }
    }

    fn push(&mut self, record: [u64; 2]) -> Result<(), IndexError> {
        self.buffer.push(record);
        self.flush_full()
    }

    /// Takes the records of `records`, which is left empty.
    fn extend(&mut self, records: &mut Vec<[u64; 2]>) -> Result<(), IndexError> {
        self.buffer.append(records);
        self.flush_full()
    }

    fn flush_full(&mut self) -> Result<(), IndexError> {
        if self.buffer.len() < self.limit {
            return Ok(());
        }
        self.buffer.sort_unstable();
        let path = PathBuf::from(format!("{}.{}", self.stem.display(), self.files.len()));
        let mut out =
            BufWriter::with_capacity(1 << 20, std::fs::File::create_new(&path).at(&path)?);
        for record in self.buffer.drain(..) {
            out.write_all(&record[0].to_le_bytes()).at(&path)?;
            out.write_all(&record[1].to_le_bytes()).at(&path)?;
        }
        out.flush().at(&path)?;
        self.files.push(path);
        Ok(())
    }

    /// All records in sorted order: the last run from memory, the others from disk.
    fn merge(self) -> Result<Merged, IndexError> {
        self.merged(MERGE_RUNS)
    }

    /// As `merge`, reading at most `width` runs from disk at once: while there are more, each
    /// group of `width` runs merges into one new run, and the runs it read are removed.
    fn merged(mut self, width: usize) -> Result<Merged, IndexError> {
        let (width, mut pass) = (width.max(2), 0);
        while self.files.len() > width {
            let mut longer = Vec::with_capacity(self.files.len().div_ceil(width));
            for (at, group) in self.files.chunks(width).enumerate() {
                if let [single] = group {
                    longer.push(single.clone());
                    continue;
                }
                let path = PathBuf::from(format!("{}.{pass}-{at}", self.stem.display()));
                let file = std::fs::File::create_new(&path).at(&path)?;
                let mut out = BufWriter::with_capacity(1 << 20, file);
                for record in Merged::open(group, Vec::new())? {
                    let record = record?;
                    out.write_all(&record[0].to_le_bytes()).at(&path)?;
                    out.write_all(&record[1].to_le_bytes()).at(&path)?;
                }
                out.flush().at(&path)?;
                for read in group {
                    std::fs::remove_file(read).at(read)?;
                }
                longer.push(path);
            }
            (self.files, pass) = (longer, pass + 1);
        }
        self.buffer.sort_unstable();
        Merged::open(&self.files, std::mem::take(&mut self.buffer))
    }
}

/// A k-way merge of sorted runs; the source past the files is the run in memory.
struct Merged {
    readers: Vec<(BufReader<std::fs::File>, PathBuf)>,
    memory: std::vec::IntoIter<[u64; 2]>,
    heap: BinaryHeap<Reverse<([u64; 2], usize)>>,
}

impl Merged {
    /// The merge of the sorted runs at `files` and the sorted run `memory`.
    fn open(files: &[PathBuf], memory: Vec<[u64; 2]>) -> Result<Self, IndexError> {
        let mut readers = Vec::with_capacity(files.len());
        for path in files {
            let file = std::fs::File::open(path).at(path)?;
            readers.push((BufReader::with_capacity(64 << 10, file), path.clone()));
        }
        let mut merged = Self {
            readers,
            memory: memory.into_iter(),
            heap: BinaryHeap::new(),
        };
        for source in 0..=merged.readers.len() {
            if let Some(record) = merged.next_of(source)? {
                merged.heap.push(Reverse((record, source)));
            }
        }
        Ok(merged)
    }

    fn next_of(&mut self, source: usize) -> Result<Option<[u64; 2]>, IndexError> {
        let Some((reader, path)) = self.readers.get_mut(source) else {
            return Ok(self.memory.next());
        };
        let mut bytes = [0u8; 16];
        match reader.read_exact(&mut bytes) {
            Ok(()) => {
                let word = |at: usize| {
                    u64::from_le_bytes(bytes[at..at + 8].try_into().unwrap_or_default())
                };
                Ok(Some([word(0), word(8)]))
            }
            Err(error) if error.kind() == std::io::ErrorKind::UnexpectedEof => Ok(None),
            Err(error) => Err(error).at(path),
        }
    }
}

impl Iterator for Merged {
    type Item = Result<[u64; 2], IndexError>;

    fn next(&mut self) -> Option<Self::Item> {
        let Reverse((record, source)) = self.heap.pop()?;
        match self.next_of(source) {
            Ok(Some(next)) => self.heap.push(Reverse((next, source))),
            Ok(None) => {}
            Err(error) => return Some(Err(error)),
        }
        Some(Ok(record))
    }
}

#[cfg(test)]
#[path = "router_tests.rs"]
mod tests;

#[cfg(test)]
mod merge_tests {
    use super::*;
    use rand::RngExt;

    /// More runs than one merge reads at once merge in passes into the records of one merge
    /// of all of them, and each pass removes the runs it read.
    #[test]
    fn passes_merge_alike() {
        let directory = tempfile::tempdir().unwrap();
        let mut random = crate::test_support::rng(0x3e26);
        let records: Vec<[u64; 2]> = (0..301)
            .map(|_| [random.random_range(0..64), random.random()])
            .collect();
        let runs = |name: &str| {
            let mut runs = Runs::new(directory.path().join(name), 2);
            for &record in &records {
                runs.push(record).unwrap();
            }
            runs
        };
        let single = runs("single");
        assert_eq!(single.files.len(), 150);
        let merged = single.merged(usize::MAX).unwrap();
        let expected: Vec<[u64; 2]> = merged.map(Result::unwrap).collect();
        let mut sorted = records.clone();
        sorted.sort_unstable();
        assert_eq!(expected, sorted);
        let merged = runs("passes").merge().unwrap();
        let left = std::fs::read_dir(directory.path())
            .unwrap()
            .filter(|entry| {
                let name = entry.as_ref().unwrap().file_name();
                name.to_string_lossy().starts_with("passes")
            });
        assert_eq!(left.count(), 150usize.div_ceil(MERGE_RUNS));
        assert_eq!(merged.map(Result::unwrap).collect::<Vec<_>>(), expected);
    }
}
