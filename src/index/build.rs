//! Builds an index file and its sequence files from FASTA files, one entry per file or per
//! record, with entries indexed in parallel and ordered by similarity or input.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

//! The output never depends on the thread count. Entries take their physical order from an
//! order plan once all are spilled, which the manifest keeps with their input order.

use super::contig_table::{CONTIG_BLOCK, ContigTable};
#[cfg(test)]
use super::delta::encode_slots;
use super::delta::{
    BATCH, ClusterStats, CodeSlots, DeltaOptions, EntryContigs, MAX_ENTRY, Members, RawMember,
    STASH_CAP, encode_raw, encode_slots_guarded,
};
use super::manifest::{
    ClusterRecord, ClusterRef, EntryRecord, FORMAT_VERSION, FileRecord, Manifest, MixedRecord,
    Parameters, SequenceRecord, check_names,
};
use super::order::{
    ContigMaps, EntryOrder, OrderPlan, Profile, contig_n50, plan_layouts, plan_order,
};
use super::packed::{
    BLOCK_BYTES, MIN_COMPRESSED, PackedSequence, PackedWriter, compress_packed, encode_superblocks,
    frame_bytes, pack_codes, patch_meta_frames, read_table_header, train_raw_frames,
    unpack_2bit_codes, unpack_2bit_slice, unpack_raw_frames,
};
use super::placement::{MAX_PACKS, MAX_SLOTS, Placement, Slot};
use super::router::{
    ContigVisit, Extent, KeysVisit, MIN_GROUP, Owner, PACK_CAPS, PackCaps, PackedVisit,
    RouteCounts, RoutePick, Routes, Samples, owner, pack_group_lists, parts, route,
};
use super::seed_writer::WrittenSeeds;
use super::sequence_file::{
    INDEX_EXTENSION, Piece, Place, place_entries, sequence_file_names, write_cluster,
    write_encoded, write_sequence_files,
};
use super::spill::{COARSE, SeedSpill, SeedTotals, SpillScratch};
use super::{AtPath, IndexError};
use crate::seeds::{SeedScheme, SeedScratch, Seeder};
use crate::storage::{LocalFile, ReadAt, SliceSource, lock};
use rayon::prelude::*;
use sha2::{Digest, Sha256};
use std::cell::RefCell;
use std::collections::BTreeMap;
use std::io::{Read, Seek, SeekFrom, Write};
use std::ops::Range;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicU64, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex, OnceLock, PoisonError};

/// Sequence bytes collected before a parallel round, in singleton mode.
const RECORD_ROUND_BYTES: usize = 256 << 20;
/// Bases an entry seeds on its own thread; its later contigs go to other threads in batches of
/// about this many bases, so a large entry does not keep one thread busy alone.
const SEED_BATCH: u64 = 16 << 20;
/// Most bases of all entries waiting in batches; beyond that an entry's thread seeds its batch
/// itself, so fast readers cannot fill the memory.
const WAITING_BASES: u64 = 256 << 20;
/// Files read ahead of the next file to index, at most.
const READ_AHEAD: usize = 64;
/// Files larger than this are not read ahead: their own thread reads them as a stream.
const READ_AHEAD_BYTES: u64 = 64 << 20;
/// Bases that the clusters encoded at once hold as bytes: each reads its representative and one
/// batch of members at a time. A cluster that holds more is encoded alone.
const CLUSTER_BASES: u64 = 256 << 20;
/// Entries of at most this many bases, plasmids and small genomes, are packed; larger ones, such
/// as metagenome assemblies, keep a file of their own, as do the clusters they lead.
const SMALL_BASES: u64 = 256_000;
/// Entries of one contig, whole plasmids, are packed up to this many bases; multi-contig drafts
/// of isolates above `SMALL_BASES` keep their own clusters.
const SINGLE_BASES: u64 = 4_000_000;
/// Bases and entries of one pack at most. Its entries share one reference and one file, so a
/// read opens a bounded directory and an encode holds a few tens of megabases.
const PACK_BASES: u64 = 32_000_000;
const PACK_ENTRIES: usize = 1_024;
/// Whether cluster members store their contigs in the order of their representative. Off: a
/// moved contig changes which unseeded neighbours share a bin with a hit, so a search would
/// align other contigs than in input order. Bins and sequences keep the input contig order.
const CONTIG_LAYOUT: bool = false;

/// One input file and the name of its entry.
#[derive(Clone, Debug)]
pub struct EntryInput {
    /// Entry name.
    pub name: String,
    /// FASTA or FASTQ file, plain or compressed.
    pub path: PathBuf,
}

impl EntryInput {
    /// An input named after its file, without the usual FASTA and compression extensions.
    pub fn from_path(path: PathBuf) -> Self {
        let mut name = path
            .file_name()
            .map(|name| name.to_string_lossy().into_owned())
            .unwrap_or_default();
        for extension in [".gz", ".bgz", ".xz", ".bz2", ".zst"] {
            name = name.strip_suffix(extension).unwrap_or(&name).to_string();
        }
        for extension in [".fasta", ".fna", ".fa", ".fastq", ".fq"] {
            name = name.strip_suffix(extension).unwrap_or(&name).to_string();
        }
        Self { name, path }
    }
}

/// How a shard is built.
#[derive(Clone, Debug)]
pub struct BuildOptions {
    /// Parameters of the shard; the build chooses its bucket bits.
    pub parameters: Parameters,
    /// Bucket bits to use instead of the ones chosen from the shard size, so that tests can give a
    /// small shard the buckets of a large one.
    pub bucket_bits: Option<u8>,
    /// Threads that index entries and write the seeds file.
    pub threads: usize,
    /// Directory for temporary files.
    pub temporary_directory: PathBuf,
    /// Make each FASTA record an entry, named by its first word, instead of each file; the names
    /// of the inputs are then not used.
    pub singleton: bool,
    /// Write only the sketch part of the seeds file and no packed sequences, so the shard
    /// answers stage 1 only.
    pub sketch_only: bool,
    /// Sequence files to split the packed sequences into, of about equal size.
    pub chunks: usize,
}

/// The index file of the output `NAME` or `NAME.jam`: `NAME.jam`.
pub fn index_file_path(output: &Path) -> PathBuf {
    let extension = output.extension().and_then(|e| e.to_str());
    match extension {
        Some(INDEX_EXTENSION) => output.to_path_buf(),
        _ => PathBuf::from(format!("{}.{INDEX_EXTENSION}", output.display())),
    }
}

/// Builds the index file `NAME.jam` of the output `NAME` (or `NAME.jam`) and its sequence files
/// from `inputs`, and returns its manifest.
pub fn build_shard(
    inputs: &[EntryInput],
    output: &Path,
    options: &BuildOptions,
) -> Result<Manifest, IndexError> {
    options.parameters.validate()?;
    if options.threads == 0 {
        return Err(IndexError::Input("at least one thread is needed".into()));
    }
    if !options.singleton {
        check_names(inputs.iter().map(|input| input.name.as_str()))?;
    }
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(options.threads)
        .build()?;
    let temporary = &options.temporary_directory;
    let pieces = (!options.sketch_only)
        .then(|| {
            tempfile::Builder::new()
                .prefix("jam-packed")
                .tempdir_in(temporary)
        })
        .transpose()
        .at(temporary)?;
    let index = index_file_path(output);
    let name = (index.file_stem().and_then(|name| name.to_str()))
        .filter(|name| !name.is_empty())
        .ok_or_else(|| IndexError::Input(format!("{} needs a file name", index.display())))?;
    let chunks = if options.sketch_only {
        0
    } else {
        options.chunks
    };
    let names = sequence_file_names(name, chunks.max(1));
    let mut outputs: Vec<PathBuf> = (names.iter().take(chunks))
        .map(|name| index.with_file_name(name))
        .collect();
    outputs.push(index.clone());
    in_partial_files(&outputs, |partial| {
        let similar = options.parameters.order == EntryOrder::Similarity;
        // Pass-1 pieces stay raw when clustering or slot packing will read and rewrite them.
        let compress_pass1 = !similar || (!options.singleton && inputs.len() <= 1);
        // Extract contig router keys during Pass 1 for multi-contig similarity builds.
        let route_keys = similar
            && !options.singleton
            && !options.sketch_only
            && inputs.len() > 1
            && options.parameters.scheme.w <= 128
            && options.parameters.scheme.k <= 27;
        // A contig layout keeps positions in the records until the stored order is known.
        let positions = CONTIG_LAYOUT && similar && !options.singleton && !options.sketch_only;
        let widths = options.parameters.key_widths();
        let slabs = (options.singleton && !options.sketch_only)
            .then(|| {
                let dir = pieces.as_ref().expect("pieces tempdir").path();
                SlabStore::create(dir, "slab", options.threads.clamp(1, 32))
            })
            .transpose()?;
        let mut context = Context {
            seeder: Seeder::new(options.parameters.scheme)?,
            parameters: options.parameters,
            packed: pieces.as_ref().map(|pieces| pieces.path().to_path_buf()),
            slabs,
            spill: SeedSpill::create(temporary, widths, similar, positions)?,
            positions,
            compress_pass1,
            route_keys,
            waiting: AtomicU64::new(0),
        };
        pool.install(|| {
            let built = if options.singleton {
                index_records(inputs, &context)?
            } else {
                index_files(inputs, &context)?
            };
            if let Some(slabs) = &context.slabs {
                slabs.flush()?;
            }
            rayon::broadcast(|_| SCANNER.with_borrow_mut(|slot| *slot = None));
            context.spill.flush_writers()?;
            check_names(built.iter().map(|entry| entry.record.name.as_str()))?;
            // Each chunk holds an entry at least, whatever clusters store them.
            let most = built.len().max(1);
            if chunks > most {
                return Err(IndexError::Input(format!(
                    "the chunks must be 1 to {most}, the entries"
                )));
            }
            let plan =
                similar.then(|| order_plan(&built, context.spill.take_sketches(built.len())));
            let pieces = context.packed.as_deref().unwrap_or(Path::new(""));
            let anchors = context.spill.take_anchors();
            let maps = match (&plan, positions) {
                (Some(plan), true) => {
                    let ranges = |input: u32| piece_ranges(&pieces.join(input.to_string()));
                    Some(plan_layouts(plan, &anchors, &ranges)?)
                }
                _ => None,
            };
            drop(anchors);
            let mut entries = physical_entries(built, plan.as_ref());
            let (index, chunk_paths) = partial.split_last().unwrap_or((&partial[0], &[]));
            let locators = !options.sketch_only;
            let names = &names[..chunk_paths.len()];
            let output = Output {
                pieces,
                slabs: context.slabs.as_ref(),
                paths: chunk_paths,
                maps: maps.as_ref(),
            };
            // Encode clusters and slot packs first so their working sets drop before seed
            // spilling runs; overlap write_seeds only with sequential sequence-file disk copy.
            let stored = store_sequences(
                &entries,
                plan.as_ref(),
                &output,
                &context.seeder,
                !context.compress_pass1,
            )?;
            let remove_inputs = output.slabs.is_none();
            let (spill, slabs) = (context.spill, context.slabs);
            // The raw pieces of singletons leave the disk before the chunks take their place.
            if let Some(slabs) = slabs.filter(|_| stored.settled) {
                slabs.remove()?;
            }
            let parameters = options.parameters;
            let (seeds, copied) = std::thread::scope(|scope| {
                let copying = scope.spawn(move || {
                    let (pieces, places) = (&stored.pieces, &stored.places);
                    let files =
                        write_sequence_files(chunk_paths, names, pieces, places, remove_inputs)?;
                    Ok::<_, IndexError>((files, stored))
                });
                let remap = (plan.as_ref())
                    .filter(|plan| !plan.is_identity())
                    .map(|plan| plan.to_physical.as_slice());
                let bucket_bits = options.bucket_bits;
                let kind = (locators, remap, maps.as_ref());
                let seeds = write_seeds(index, parameters, &entries, spill, bucket_bits, kind);
                let copied = copying
                    .join()
                    .unwrap_or_else(|panic| std::panic::resume_unwind(panic));
                (seeds, copied)
            });
            let (files, stored) = copied?;
            let places = (stored.sequences.into_iter().zip(stored.refs)).zip(stored.mixed);
            for (entry, ((sequence, cluster), mixed)) in entries.iter_mut().zip(places) {
                (entry.sequence, entry.cluster, entry.mixed) = (sequence, cluster, mixed);
            }
            finish_index(seeds?, entries, (files, stored.clusters), plan)
        })
    })
}

/// The order plan of the built entries from their sketches.
fn order_plan(built: &[BuiltEntry], sketches: Vec<Vec<u64>>) -> OrderPlan {
    let profiles: Vec<Profile> = (built.iter().zip(sketches))
        .map(|(entry, sketch)| Profile {
            sketch,
            n50: entry.n50,
            bases: entry.record.bases,
        })
        .collect();
    plan_order(&profiles)
}

/// The records of the built entries in their physical order.
fn physical_entries(built: Vec<BuiltEntry>, plan: Option<&OrderPlan>) -> Vec<EntryRecord> {
    let mut records: Vec<Option<EntryRecord>> =
        built.into_iter().map(|entry| Some(entry.record)).collect();
    match plan {
        Some(plan) => (plan.to_logical.iter())
            .filter_map(|&logical| records[logical as usize].take())
            .collect(),
        None => records.into_iter().flatten().collect(),
    }
}

/// Where the chunks of a build are written from and to: the directory of the packed sequences
/// of Pass 1, the path and name of each chunk, and the contig maps of cluster members by input
/// entry.
struct Output<'a> {
    pieces: &'a Path,
    slabs: Option<&'a SlabStore>,
    paths: &'a [PathBuf],
    maps: Option<&'a ContigMaps>,
}

/// Where the sequence of each entry lies once the chunks are written: its packed sequence or
/// its place in a cluster, with the pieces of the chunks, their places and the clusters.
struct Stored {
    pieces: Vec<Piece>,
    places: Vec<Place>,
    sequences: Vec<Option<SequenceRecord>>,
    refs: Vec<Option<ClusterRef>>,
    mixed: Vec<Option<Box<MixedRecord>>>,
    clusters: Vec<ClusterRecord>,
    /// Whether no piece lies in the slabs of Pass 1 any more.
    settled: bool,
}

/// Encodes each group of several entries that `stored_groups` forms into one cluster file, then
/// places these files and the packed sequences of the other entries in the chunks, in physical
/// order.
fn store_sequences(
    entries: &[EntryRecord],
    plan: Option<&OrderPlan>,
    output: &Output<'_>,
    seeder: &Seeder,
    raw_pieces: bool,
) -> Result<Stored, IndexError> {
    let mut sequences: Vec<_> = entries.iter().map(|entry| entry.sequence.clone()).collect();
    let mut refs = vec![None; entries.len()];
    let input = |physical: usize| plan.map_or(physical, |plan| plan.to_logical[physical] as usize);
    let piece_path = |physical: usize| output.pieces.join(input(physical).to_string());
    let mut groups: Vec<StoredGroup> = (plan.map(|plan| stored_groups(plan, entries)))
        .into_iter()
        .flatten()
        .collect();
    if !output.paths.is_empty() {
        keep_pieces(&mut groups, entries.len(), output.paths.len());
    }
    groups.retain(|group| {
        let members = &group.members;
        members.len() > 1 && members.iter().all(|&e| sequences[e as usize].is_some())
    });
    let dense = delta_seeder()?;
    let mut clusters = Vec::with_capacity(groups.len());
    let order_of = |physical: usize| {
        let map = output.maps?.get(&(input(physical) as u32))?;
        Some(map.order())
    };
    let encode = |index: usize| {
        let StoredGroup {
            members, rescue, ..
        } = &groups[index];
        let bases = members.iter().map(|&e| entries[e as usize].bases).sum();
        let path = output.pieces.join(format!("cluster{index}"));
        let options = DeltaOptions {
            repeat_rescue: *rescue,
            ..DeltaOptions::default()
        };
        let used = if *rescue { &dense } else { seeder };
        let record = match output.slabs {
            Some(slabs) => {
                let recs: Vec<&SequenceRecord> = members
                    .iter()
                    .map(|&e| sequences[e as usize].as_ref().ok_or(IndexError::SketchOnly))
                    .collect::<Result<_, _>>()?;
                encode_slab_members(&path, (slabs, &recs, bases), (used, &options))?
            }
            None => {
                let paths: (&dyn Fn(usize) -> PathBuf, &ContigOrder<'_>) = (&piece_path, &order_of);
                encode_members(&path, (members, bases), paths, (used, &options))?
            }
        };
        Ok::<_, IndexError>((record, path, members))
    };
    let weights: Vec<u64> = (groups.iter())
        .map(|group| held_bases(&group.members, entries))
        .collect();
    for (record, path, members) in take_turns(&weights, CLUSTER_BASES, &encode)? {
        for (local, &entry) in members.iter().enumerate() {
            let cluster = clusters.len() as u32;
            let local = local as u32;
            refs[entry as usize] = Some(ClusterRef { cluster, local });
            sequences[entry as usize] = None;
        }
        let first = members.iter().copied().min().unwrap_or(0) as usize;
        clusters.push((record, path, first));
    }
    // Multi-contig samples left alone share their common contigs in slot packs, which follow
    // the whole-entry clusters; selected only for a similarity order with sequence files.
    let mut mixed = vec![None; entries.len()];
    let mut mixed_paths = vec![None; entries.len()];
    if plan.is_some() && !output.paths.is_empty() {
        let samples: Vec<usize> = (0..entries.len())
            .filter(|&e| refs[e].is_none() && sequences[e].is_some() && entries[e].contigs > 1)
            .collect();
        let pieces = (&piece_path as &dyn Fn(usize) -> PathBuf, output.pieces);
        let caps = (clusters.len(), &dense, PACK_CAPS);
        let shared = share_contigs(&samples, &sequences, pieces, caps)?;
        for (physical, record, path) in shared.samples {
            sequences[physical] = None;
            (mixed[physical], mixed_paths[physical]) = (Some(record), Some(path));
        }
        clusters.extend(shared.packs);
    }
    // Compress remaining final standalone raw pieces only when Markov-rANS passes the 1/16 gate,
    // and compute the canonical SHA-256 on surviving raw pieces whose Pass-1 digest was skipped.
    let settled = raw_pieces && !output.paths.is_empty();
    let kept = match output.slabs.filter(|_| settled) {
        Some(slabs) => Some(SlabStore::create(output.pieces, "kept", slabs.paths.len())?),
        None => None,
    };
    if settled {
        let updated = (0..entries.len())
            .into_par_iter()
            .filter(|&e| refs[e].is_none() && mixed[e].is_none() && sequences[e].is_some())
            .map(|e| {
                let record = sequences[e].as_ref().ok_or(IndexError::SketchOnly)?;
                if let (Some(slabs), Some(kept)) = (output.slabs, &kept) {
                    return Ok((e, Some(settle_slab_piece((slabs, kept), e, record)?)));
                }
                let path = piece_path(e);
                if let Some(compressed) = compress_piece(&path, record)? {
                    return Ok((e, Some(compressed)));
                }
                if record.sha256.is_empty() {
                    let mut next = record.clone();
                    next.sha256 = sha256_file(&path)?;
                    return Ok((e, Some(next)));
                }
                Ok((e, None))
            })
            .collect::<Result<Vec<_>, IndexError>>()?;
        if let Some(kept) = &kept {
            kept.flush()?;
        }
        for (e, next) in updated {
            if let Some(record) = next {
                sequences[e] = Some(record);
            }
        }
    }
    // Each cluster lies where its first entry does, and each slot pack after the first sample
    // that names it.
    let mut anchored = BTreeMap::<usize, Vec<usize>>::new();
    for (cluster, &(_, _, first)) in clusters.iter().enumerate() {
        if refs[first].is_none_or(|at| at.cluster as usize != cluster) {
            anchored.entry(first).or_default().push(cluster);
        }
    }
    let mut pieces = Vec::new();
    let mut owners = Vec::new();
    for physical in 0..entries.len() {
        let stored = match (refs[physical], &sequences[physical], &mixed[physical]) {
            (Some(at), ..) if clusters[at.cluster as usize].2 == physical => {
                let (record, path, _) = &clusters[at.cluster as usize];
                let bases = 0..record.bytes;
                Some((path.clone(), 0..0, bases, Err(at.cluster as usize)))
            }
            (None, Some(sequence), _) => {
                let path = match kept.as_ref().or(output.slabs) {
                    Some(slabs) => slabs.paths[sequence.file].clone(),
                    None => piece_path(physical),
                };
                Some((path, sequence.meta_range(), sequence.range(), Ok(physical)))
            }
            (None, None, Some(record)) => {
                let path = mixed_paths[physical].clone().unwrap_or_default();
                let sequence = &record.sequence;
                Some((path, sequence.meta_range(), sequence.range(), Ok(physical)))
            }
            _ => None,
        };
        let packs = anchored
            .get(&physical)
            .into_iter()
            .flatten()
            .map(|&cluster| {
                let (record, path, _) = &clusters[cluster];
                (path.clone(), 0..0, 0..record.bytes, Err(cluster))
            });
        for (path, meta, bases, owner) in stored.into_iter().chain(packs) {
            pieces.push(Piece { path, meta, bases });
            owners.push(owner);
        }
    }
    if output.paths.is_empty() {
        pieces.clear();
    }
    let sizes: Vec<_> = pieces.iter().map(Piece::sizes).collect();
    let places = match output.paths.len() {
        0 => Vec::new(),
        chunks => place_entries(&sizes, chunks)?.0,
    };
    for (owner, place) in owners.iter().zip(&places) {
        match *owner {
            Ok(physical) => {
                let own = mixed[physical].as_mut().map(|record| &mut record.sequence);
                let sequence =
                    (sequences[physical].as_mut().or(own)).ok_or(IndexError::SketchOnly)?;
                sequence.meta_offset = place.meta_offset;
                (sequence.file, sequence.offset) = (place.chunk, place.offset);
            }
            Err(cluster) => {
                let record = &mut clusters[cluster].0;
                (record.file, record.offset) = (place.chunk, place.offset);
            }
        }
    }
    let clusters = clusters.into_iter().map(|(record, ..)| record).collect();
    Ok(Stored {
        pieces,
        places,
        sequences,
        refs,
        mixed,
        clusters,
        settled,
    })
}

/// The slot packs and mixed samples of `share_contigs`: each pack with its file and the first
/// sample that names it, each sample with its record and the file of its own region, and the
/// counts of the routing and its packs.
#[derive(Default)]
struct Shared {
    packs: Vec<(ClusterRecord, PathBuf, usize)>,
    samples: Vec<(usize, Box<MixedRecord>, PathBuf)>,
    counts: ShareCounts,
}

/// Exact counts of the routing and the slot packs of one build, to log and to test.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
struct ShareCounts {
    route: RouteCounts,
    /// Packs formed, encodes run, packs encoded again after a sample left, and packs kept.
    packs: u64,
    encodes: u64,
    repairs: u64,
    kept: u64,
    /// Packs that their guard, a repair or their cohort dropped, and those of the guard with
    /// their stored bytes and the bytes that their contigs take on their own.
    declined_packs: u64,
    guard_packs: u64,
    guard_bytes: u64,
    guard_alone: u64,
    /// Bases of the contigs of the kept packs, and where their stored bytes go.
    packed_bases: u64,
    packed: ClusterStats,
    /// Samples that could not shrink however their contigs packed, that declined after an
    /// encode, that left with their cohort, and that keep contigs in packs.
    hopeless: u64,
    declined_samples: u64,
    cohort_samples: u64,
    mixed: u64,
}

impl ShareCounts {
    /// Writes the counts on one line of standard error when `JAM_ROUTE_LOG` is set.
    fn log(&self) {
        if std::env::var_os("JAM_ROUTE_LOG").is_none() {
            return;
        }
        let route = &self.route;
        eprintln!(
            "jam: routing: units {} contigs {} postings {} hot_keys {} votes {} weak {} \
             followers {} deep {} groups {} links {}; packs {} encodes {} repairs {} kept {} \
             declined_packs {} packed_bases {}; samples hopeless {} declined {} cohort {} \
             mixed {}; guard declined {} packs of {} bytes for {} alone; kept packs \
             directory {} reference {} slices {} literals {} bytes, novel {} literal {} bases, \
             pieces {} exact {}",
            route.units,
            route.contigs,
            route.postings,
            route.hot_keys,
            route.votes,
            route.weak,
            route.followers,
            route.deep,
            route.groups,
            route.links,
            self.packs,
            self.encodes,
            self.repairs,
            self.kept,
            self.declined_packs,
            self.packed_bases,
            self.hopeless,
            self.declined_samples,
            self.cohort_samples,
            self.mixed,
            self.guard_packs,
            self.guard_bytes,
            self.guard_alone,
            self.packed.directory_bytes,
            self.packed.rep_bytes,
            self.packed.slice_bytes,
            self.packed.literal_bytes,
            self.packed.novel_bases,
            self.packed.literal_bases,
            self.packed.pieces,
            self.packed.exact_pieces
        );
    }
}

/// Dense internal anchor seeder for short-contig and small-entry delta packs.
fn delta_seeder() -> Result<Seeder, IndexError> {
    Ok(Seeder::new(SeedScheme {
        min_entropy: 0.0,
        ..SeedScheme::for_window(17, 8)
    })?)
}

/// Rounds at most in which declined samples leave the packs that held them and these packs are
/// encoded again; later rounds drop such packs instead, so that repairs end.
const REPAIR_ROUNDS: usize = 4;
/// Manifest bytes of the record of a slot pack and of a mixed sample beyond its sequence record,
/// at most: varints and a 64-character digest. A sample adds five for each pack it names.
const PACK_RECORD_BYTES: u64 = 128;
const MIXED_RECORD_BYTES: u64 = 32;
/// Share of the bytes that its contigs take on their own that a slot pack stores at most, with 4
/// placement bytes per slot and a block of padding: a pack of low return would cost each cold
/// search that reads it more than it saves.
const PACK_SHARE: (u64, u64) = (19, 20);
/// Bytes of the contig tables of pieces that the encodes keep in memory at most.
const TABLE_BYTES: u64 = 256 << 20;
/// Slots whose pieces share one delta slice; keeps slice decode fast and slice RAM lean.
const SLOT_GROUP: u32 = 48;

/// A slot pack that its encode kept: its record, file, contigs (leaders first), and leader count.
struct KeptPack {
    record: ClusterRecord,
    stats: ClusterStats,
    path: PathBuf,
    owners: Vec<Owner>,
    leaders: usize,
}

/// What the encodes of slot packs read: the routes, the pieces, what each sample stores without
/// packs, and the seeder of anchors.
type Sources<'a> = (&'a Routes, &'a Pieces<'a>, &'a [Alone], &'a Seeder);

/// What a sample stores without packs, which packing has to beat: its bases as superblocks where
/// these save enough, by an estimate from a sample of them, else as raw frames.
#[derive(Clone, Copy, Debug)]
struct Alone {
    bases: u64,
    base_bytes: u64,
    /// The names and all else that the sample stores whatever its bases take.
    name_bytes: u64,
}

impl Alone {
    /// Stored bytes past the metadata.
    fn bytes(&self) -> u64 {
        self.base_bytes + self.name_bytes
    }

    /// What `bases` of its bases take on their own, at the rate of the sample.
    fn share(&self, bases: u64) -> u64 {
        let raw = bases.div_ceil(4);
        match frame_bytes(self.bases) {
            0 => raw,
            whole => (u128::from(raw) * u128::from(self.base_bytes) / u128::from(whole)) as u64,
        }
    }

    /// What the frames of `bases` of its bases take once packs hold the others.
    fn frames(&self, bases: u64) -> u64 {
        let raw = frame_bytes(bases);
        match bases < MIN_COMPRESSED || self.base_bytes >= frame_bytes(self.bases) {
            true => raw,
            false => raw.min((self.base_bytes * bases).div_ceil(self.bases)),
        }
    }
}

/// Routes the contigs of the multi-contig `samples` into slot packs within `caps`, from the
/// pieces that `piece_path` gives. A pack is kept only when every sample with a contig in it, and
/// its cohort of samples that packs join, store fewer bytes; packs take cluster ids from `first`.
fn share_contigs(
    samples: &[usize],
    sequences: &[Option<SequenceRecord>],
    (piece_path, directory): (&dyn Fn(usize) -> PathBuf, &Path),
    (first, dense, caps): (usize, &Seeder, PackCaps),
) -> Result<Shared, IndexError> {
    if samples.len() < 2 {
        return Ok(Shared::default());
    }
    let paths: Vec<PathBuf> = samples.iter().map(|&e| piece_path(e)).collect();
    let records = (samples.iter())
        .map(|&e| sequences[e].as_ref().ok_or(IndexError::SketchOnly))
        .collect::<Result<Vec<_>, _>>()?;
    let pieces = Pieces::new(&paths);
    let mut routes = route(&pieces, directory)?;
    let mut counts = ShareCounts {
        route: routes.counts,
        ..ShareCounts::default()
    };
    let mut out = vec![false; samples.len()];
    let alone = (records.par_iter().enumerate())
        .map(|(sample, record)| pieces.alone(sample, record))
        .collect::<Result<Vec<_>, _>>()?;
    counts.hopeless = drop_hopeless(&mut routes, &alone, &mut out);
    let groups = pack_group_lists(&routes, caps);
    counts.packs = groups.len() as u64;
    let sources = (&routes, &pieces, &alone[..], dense);
    let mut packs: Vec<Option<KeptPack>> = (0..groups.len()).map(|_| None).collect();
    let all = groups
        .into_iter()
        .enumerate()
        .map(|(at, g)| (at, PackInput::Grouped(g)))
        .collect();
    for (at, pack) in encode_packs(all, sources, (directory, 0), &mut counts)? {
        packs[at] = pack;
    }
    let sizes = settle_samples(&mut packs, sources, &mut out, directory, &mut counts)?;
    drop(pieces);
    drop_cohorts(&mut packs, &sizes, &alone, &mut counts)?;
    let sources = (&paths[..], &records[..], &alone[..], &routes);
    let commit = ((packs, &sizes[..]), (first, directory));
    let mut shared = commit_mixed(samples, commit.0, sources, commit.1, &mut counts)?;
    shared.counts = counts;
    counts.log();
    Ok(shared)
}

/// Drops from `routes` the samples that could not shrink even if every packable routed contig
/// of theirs went into one pack: as others leave, groups shrink too, so this repeats until none
/// is left. Marks them `out` and gives their number.
fn drop_hopeless(routes: &mut Routes, alone: &[Alone], out: &mut [bool]) -> u64 {
    let mut dropped = 0;
    loop {
        let mut routed = vec![(0u64, 0usize); alone.len()];
        for group in routes.groups().filter(|g| g.len() >= MIN_GROUP) {
            for &member in group {
                let sample = parts(member).0;
                routed[sample].0 += routes.length(member);
                routed[sample].1 += 1;
            }
        }
        let mut hopeless = false;
        for (sample, &(bases, contigs)) in routed.iter().enumerate() {
            if bases == 0 {
                continue;
            }
            let best = own_size(sample, (bases, contigs, 1), routes, &alone[sample]);
            if !shrinks(&best, &alone[sample]) {
                (out[sample], hopeless, dropped) = (true, true, dropped + 1);
            }
        }
        if !hopeless {
            return dropped;
        }
        routes.drop_samples(out);
    }
}

/// Settles the encoded `packs`: while a sample with contigs in them would not shrink, it leaves
/// them, and only the packs that held it are encoded again, led by their longest contig when
/// their leader left, or dropped past `REPAIR_ROUNDS`. Gives each sample's size with its packs.
fn settle_samples(
    packs: &mut [Option<KeptPack>],
    sources: Sources<'_>,
    out: &mut [bool],
    directory: &Path,
    counts: &mut ShareCounts,
) -> Result<Vec<Option<MixedSize>>, IndexError> {
    let (routes, alone) = (sources.0, sources.2);
    let mut round = 0;
    loop {
        let placed = placements(packs, alone.len());
        let mut sizes = Vec::with_capacity(alone.len());
        let mut declined = Vec::new();
        for (sample, placed) in placed.iter().enumerate() {
            if placed.is_empty() {
                sizes.push(None);
                continue;
            }
            let size = mixed_size(sample, placed, routes, &alone[sample]);
            if !size
                .as_ref()
                .is_some_and(|size| shrinks(size, &alone[sample]))
            {
                declined.push(sample);
            }
            sizes.push(size);
        }
        if declined.is_empty() {
            return Ok(sizes);
        }
        counts.declined_samples += declined.len() as u64;
        let mut affected: Vec<usize> = (declined.iter())
            .flat_map(|&sample| placed[sample].iter().map(|&(_, pack, _)| pack as usize))
            .collect();
        affected.sort_unstable();
        affected.dedup();
        for &sample in &declined {
            out[sample] = true;
        }
        round += 1;
        let mut again = Vec::new();
        for at in affected {
            let Some(pack) = packs[at].take() else {
                continue;
            };
            std::fs::remove_file(&pack.path).at(&pack.path)?;
            let mut owners = pack.owners;
            let orig_leaders = pack.leaders.min(owners.len());
            let leader = owners[0];
            let mut leaders = 0usize;
            let mut write = 0usize;
            for read in 0..owners.len() {
                let owner = owners[read];
                if !out[parts(owner).0] {
                    owners[write] = owner;
                    write += 1;
                    if read < orig_leaders {
                        leaders += 1;
                    }
                }
            }
            owners.truncate(write);
            if owners.len() < 2 || round > REPAIR_ROUNDS {
                counts.declined_packs += 1;
                continue;
            }
            if owners[0] != leader {
                let promoted = lead_longest(&mut owners, routes);
                if promoted >= leaders && leaders > 0 {
                    leaders += 1;
                }
            }
            again.push((at, PackInput::Ordered(owners, leaders)));
        }
        counts.repairs += again.len() as u64;
        for (at, pack) in encode_packs(again, sources, (directory, round), counts)? {
            packs[at] = pack;
        }
    }
}

/// Moves the longest of `owners`, the lowest on ties, to the front, keeping the others' order,
/// and returns its prior index.
fn lead_longest(owners: &mut [Owner], routes: &Routes) -> usize {
    let longest = (0..owners.len())
        .max_by_key(|&at| (routes.length(owners[at]), std::cmp::Reverse(owners[at])))
        .unwrap_or(0);
    owners[..=longest].rotate_right(1);
    longest
}

/// The contigs that `packs` place, by sample of `samples`: (contig, pack, slot), sorted.
fn placements(packs: &[Option<KeptPack>], samples: usize) -> Vec<Vec<(usize, u32, u32)>> {
    let mut placed = vec![Vec::new(); samples];
    for (at, pack) in packs.iter().enumerate() {
        for (slot, &owner) in pack.iter().flat_map(|pack| &pack.owners).enumerate() {
            let (sample, contig) = parts(owner);
            placed[sample].push((contig, at as u32, slot as u32));
        }
    }
    for placed in &mut placed {
        placed.sort_unstable();
    }
    placed
}

/// Drops the packs of each cohort, the samples that packs join and their packs, that would not
/// store fewer bytes with its packs than without, counting each pack and sample record and the
/// 4 KiB alignment of every piece; other cohorts keep theirs.
fn drop_cohorts(
    packs: &mut [Option<KeptPack>],
    sizes: &[Option<MixedSize>],
    alone: &[Alone],
    counts: &mut ShareCounts,
) -> Result<(), IndexError> {
    let mut parent: Vec<usize> = (0..alone.len()).collect();
    for pack in packs.iter().flatten() {
        let first = parts(pack.owners[0]).0;
        for &owner in &pack.owners[1..] {
            let (one, other) = (
                cohort_of(&mut parent, first),
                cohort_of(&mut parent, parts(owner).0),
            );
            parent[one.max(other)] = one.min(other);
        }
    }
    let (mut before, mut after) = (vec![0u64; alone.len()], vec![0u64; alone.len()]);
    for pack in packs.iter().flatten() {
        let cohort = cohort_of(&mut parent, parts(pack.owners[0]).0);
        after[cohort] += aligned(pack.record.bytes) + PACK_RECORD_BYTES;
    }
    for (sample, size) in sizes.iter().enumerate() {
        if let Some(size) = size {
            let cohort = cohort_of(&mut parent, sample);
            before[cohort] += aligned(alone[sample].bytes());
            after[cohort] += aligned(size.bytes) + MIXED_RECORD_BYTES + 5 * size.packs as u64;
        }
    }
    let loses = |cohort: usize| after[cohort] >= before[cohort];
    for slot in packs.iter_mut() {
        let Some(pack) = slot else {
            continue;
        };
        if loses(cohort_of(&mut parent, parts(pack.owners[0]).0)) {
            std::fs::remove_file(&pack.path).at(&pack.path)?;
            (*slot, counts.declined_packs) = (None, counts.declined_packs + 1);
        }
    }
    for (sample, size) in sizes.iter().enumerate() {
        if size.is_some() && loses(cohort_of(&mut parent, sample)) {
            counts.cohort_samples += 1;
        }
    }
    Ok(())
}

/// The cohort of `sample`: the root of its tree in `parent`, which this flattens on the way.
fn cohort_of(parent: &mut [usize], mut sample: usize) -> usize {
    while parent[sample] != sample {
        parent[sample] = parent[parent[sample]];
        sample = parent[sample];
    }
    sample
}

/// `bytes` rounded up to whole 4 KiB blocks, as a chunk starts each piece on a block boundary.
fn aligned(bytes: u64) -> u64 {
    bytes.next_multiple_of(BLOCK_BYTES)
}

/// Whether a mixed sample of `size` stores fewer bytes than the sample `alone` does, counting
/// the 4 KiB alignment and its manifest record.
fn shrinks(size: &MixedSize, alone: &Alone) -> bool {
    aligned(size.bytes) + MIXED_RECORD_BYTES + 5 * (size.packs as u64) < aligned(alone.bytes())
}

/// Removes the files of encoded slot packs that no sample takes.
fn remove_packs(kept: &[KeptPack]) -> Result<(), IndexError> {
    for pack in kept {
        std::fs::remove_file(&pack.path).at(&pack.path)?;
    }
    Ok(())
}

/// One pack queued for encoding: constituent leader groups on round 0 or an ordered slot list
/// with its leading leader count on repair rounds.
enum PackInput {
    Grouped(Vec<Vec<Owner>>),
    Ordered(Vec<Owner>, usize),
}

impl PackInput {
    fn bases(&self, routes: &Routes) -> u64 {
        match self {
            Self::Grouped(groups) => groups.iter().flatten().map(|&o| routes.length(o)).sum(),
            Self::Ordered(owners, _) => owners.iter().map(|&o| routes.length(o)).sum(),
        }
    }

    fn extend_owners(&self, out: &mut Vec<Owner>) {
        match self {
            Self::Grouped(groups) => out.extend(groups.iter().flatten().copied()),
            Self::Ordered(owners, _) => out.extend_from_slice(owners),
        }
    }
}

/// Orders `groups` leader-first and follower-grouped, clustering leaders and followers into four
/// pure-GC bands when leader GC varies by at least 4% so 32 KiB tiles stay GC-pure.
fn order_gc_pack(groups: &[Vec<Owner>], held: &HeldBatch, routes: &Routes) -> Vec<Owner> {
    if groups.len() <= 1 {
        return groups.first().cloned().unwrap_or_default();
    }
    let total: usize = groups.iter().map(Vec::len).sum();
    let top_group = (0..groups.len())
        .max_by_key(|&i| (routes.length(groups[i][0]), std::cmp::Reverse(groups[i][0])))
        .unwrap_or(0);
    let mut bins = vec![0u8; groups.len()];
    if groups.len() >= 8 {
        let mut gcs: Vec<(u16, usize)> = groups
            .iter()
            .enumerate()
            .map(|(i, group)| {
                let gc = (held.codes(group[0])).map_or(500, |codes| bases_gc(&codes));
                (gc, i)
            })
            .collect();
        gcs.sort_unstable();
        let n = gcs.len();
        let spread = gcs[(n * 9) / 10].0.saturating_sub(gcs[n / 10].0);
        if spread >= 40 {
            for (rank, &(_, idx)) in gcs.iter().enumerate() {
                bins[idx] = ((rank * 4) / n) as u8;
            }
            let shift = 4 - bins[top_group];
            for bin in &mut bins {
                *bin = (*bin + shift) & 3;
            }
        }
    }
    let mut leaders: Vec<(u8, std::cmp::Reverse<u64>, Owner)> = groups
        .iter()
        .enumerate()
        .filter(|&(i, _)| i != top_group)
        .map(|(i, group)| {
            (
                bins[i],
                std::cmp::Reverse(routes.length(group[0])),
                group[0],
            )
        })
        .collect();
    leaders.sort_unstable();
    let mut group_order: Vec<(u8, usize)> = (0..groups.len()).map(|i| (bins[i], i)).collect();
    group_order.sort_unstable();
    let mut pack = Vec::with_capacity(total);
    pack.push(groups[top_group][0]);
    pack.extend(leaders.into_iter().map(|(_, _, owner)| owner));
    for (_, i) in group_order {
        pack.extend_from_slice(&groups[i][1..]);
    }
    pack
}

/// GC content of 0..=3 base `codes` in permille (`0..=1000`).
fn bases_gc(codes: &[u8]) -> u16 {
    if codes.is_empty() {
        return 500;
    }
    let gc = codes.iter().filter(|&&c| c == 1 || c == 2).count();
    ((gc * 1_000) / codes.len()) as u16
}

/// Maximum open batch files kept at once when partitioning routed contigs sequentially.
const GATHER_FILES: usize = 256;

/// Splits `packs` into contiguous ranges each totaling at least `CLUSTER_BASES` bases.
fn pack_batches(packs: &[(usize, PackInput)], routes: &Routes) -> Vec<Range<usize>> {
    let mut batches = Vec::new();
    let mut start = 0;
    while start < packs.len() {
        let mut end = start;
        let mut bases = 0;
        while end < packs.len() && (end == start || bases < CLUSTER_BASES) {
            bases += packs[end].1.bases(routes);
            end += 1;
        }
        batches.push(start..end);
        start = end;
    }
    batches
}

/// Writes all routed contigs of `batches` in one sequential pass per sample into per-batch 2-bit
/// temp files under `dir`, eliminating repeated random seeks across batches.
fn partition_batches(
    packs: &[(usize, PackInput)],
    batches: &[Range<usize>],
    pieces: &Pieces<'_>,
    dir: &Path,
) -> Result<Vec<PathBuf>, IndexError> {
    let mut per_sample: Vec<Vec<(usize, u16)>> = vec![Vec::new(); pieces.paths.len()];
    let mut owners = Vec::new();
    for (batch_idx, range) in batches.iter().enumerate() {
        let batch_id = batch_idx as u16;
        owners.clear();
        for (_, input) in &packs[range.clone()] {
            input.extend_owners(&mut owners);
        }
        for &own in &owners {
            let (sample, contig) = parts(own);
            per_sample[sample].push((contig, batch_id));
        }
    }
    let paths: Vec<PathBuf> = (0..batches.len())
        .map(|i| dir.join(format!("b{i}.bin")))
        .collect();
    let files: Vec<Mutex<std::fs::File>> = paths
        .iter()
        .map(|p| std::fs::File::create_new(p).at(p).map(Mutex::new))
        .collect::<Result<_, _>>()?;
    let active: Vec<(usize, Vec<(usize, u16)>)> = per_sample
        .into_iter()
        .enumerate()
        .filter(|(_, list)| !list.is_empty())
        .collect();
    active.into_par_iter().try_for_each(|(sample, mut list)| {
        list.sort_unstable();
        list.dedup();
        let (table, frames_at, compressed) = pieces.table_info(sample)?;
        let mut bufs: Vec<Vec<u8>> = (0..batches.len()).map(|_| Vec::new()).collect();
        let flush = |batch_id: usize, buf: &mut Vec<u8>| -> Result<(), IndexError> {
            if buf.is_empty() {
                return Ok(());
            }
            lock(&files[batch_id]).write_all(buf).at(&paths[batch_id])?;
            buf.clear();
            Ok(())
        };
        let mut push_packed = |contig: usize, batch_id: u16, len: u32, bytes: &[u8]| {
            let b = batch_id as usize;
            let buf = &mut bufs[b];
            buf.extend_from_slice(&owner(sample, contig).to_le_bytes());
            buf.extend_from_slice(&len.to_le_bytes());
            buf.extend_from_slice(bytes);
            if buf.len() >= 64 << 10 {
                flush(b, buf)?;
            }
            Ok::<_, IndexError>(())
        };
        if !compressed {
            let mut reader = RawFrameReader::open(&pieces.paths[sample], frames_at, table.bases())?;
            let mut cursor = 0usize;
            let mut packed = Vec::new();
            for block in 0..table.contig_count().div_ceil(CONTIG_BLOCK) {
                if cursor >= list.len() {
                    break;
                }
                let block_end = (block + 1) * CONTIG_BLOCK;
                if list[cursor].0 >= block_end {
                    continue;
                }
                let mut ranges = Vec::new();
                table.block_contigs(block, |contig, range| {
                    if cursor < list.len() && list[cursor].0 == contig {
                        ranges.push((contig, range));
                        while cursor < list.len() && list[cursor].0 == contig {
                            cursor += 1;
                        }
                    }
                })?;
                let mut item_at = list.partition_point(|&(c, _)| c < block * CONTIG_BLOCK);
                for (contig, range) in ranges {
                    let len = (range.end - range.start) as u32;
                    packed.clear();
                    let mut bits = 0u64;
                    reader.visit_span(range, |data, off, take| {
                        append_packed_bits(&mut packed, &mut bits, data, off, take);
                    })?;
                    while item_at < list.len() && list[item_at].0 < contig {
                        item_at += 1;
                    }
                    while item_at < list.len() && list[item_at].0 == contig {
                        push_packed(contig, list[item_at].1, len, &packed)?;
                        item_at += 1;
                    }
                }
            }
        } else {
            let mut contigs: Vec<usize> = list.iter().map(|&(c, _)| c).collect();
            contigs.dedup();
            let mut item_at = 0usize;
            let mut packed = Vec::new();
            pieces.read(sample, Some(&contigs), &mut |contig, bases| {
                packed.clear();
                packed.resize(bases.len().div_ceil(4), 0);
                for (i, &b) in bases.iter().enumerate() {
                    let code = crate::seeds::base_code(b).unwrap_or(0);
                    packed[i >> 2] |= code << (2 * (i & 3));
                }
                while item_at < list.len() && list[item_at].0 < contig {
                    item_at += 1;
                }
                while item_at < list.len() && list[item_at].0 == contig {
                    push_packed(contig, list[item_at].1, bases.len() as u32, &packed)?;
                    item_at += 1;
                }
                Ok(())
            })?;
        }
        for (b, buf) in bufs.iter_mut().enumerate() {
            flush(b, buf)?;
        }
        Ok::<_, IndexError>(())
    })?;
    Ok(paths)
}

/// The contigs of a batch of packs, two bits a base as in their pieces.
struct HeldBatch {
    bytes: Vec<u8>,
    /// The owner, the first byte and the bases of each contig, by owner.
    contigs: Vec<(Owner, usize, usize)>,
}

impl HeldBatch {
    /// The base codes of a contig of the batch.
    fn codes(&self, owner: Owner) -> Result<Vec<u8>, IndexError> {
        let at = (self.contigs)
            .binary_search_by_key(&owner, |&(own, ..)| own)
            .map_err(|_| IndexError::format("slot pack bases"))?;
        let (_, start, bases) = self.contigs[at];
        let mut codes = Vec::with_capacity(bases);
        unpack_2bit_codes(&self.bytes[start..], 0, 0..bases as u64, &mut codes);
        Ok(codes)
    }
}

/// Reads and deletes one partitioned 2-bit batch file.
fn load_batch_file(path: &Path) -> Result<HeldBatch, IndexError> {
    let bytes = std::fs::read(path).at(path)?;
    let _ = std::fs::remove_file(path);
    let mut contigs = Vec::new();
    let mut at = 0usize;
    while at < bytes.len() {
        if at + 12 > bytes.len() {
            return Err(IndexError::format("batch file header"));
        }
        let own = u64::from_le_bytes(bytes[at..at + 8].try_into().unwrap());
        let len = u32::from_le_bytes(bytes[at + 8..at + 12].try_into().unwrap()) as usize;
        at += 12;
        contigs.push((own, at, len));
        at += len.div_ceil(4);
        if at > bytes.len() {
            return Err(IndexError::format("batch file payload"));
        }
    }
    contigs.sort_unstable_by_key(|&(own, ..)| own);
    Ok(HeldBatch { bytes, contigs })
}

/// Items that run in order on all threads, a few at once.
struct Turns<'a, T> {
    /// What each item weighs, and how much must run for no other to start.
    weights: &'a [u64],
    most: u64,
    work: &'a (dyn Fn(usize) -> Result<T, IndexError> + Sync),
    /// The next item to start, and the weight of those that run.
    state: Mutex<(usize, u64)>,
    results: Vec<Mutex<Option<Result<T, IndexError>>>>,
}

impl<T: Send> Turns<'_, T> {
    /// Starts the next items while adding the next weight stays within `most`; an item heavier
    /// than `most` runs alone once active work drains.
    fn start<'s>(&'s self, scope: &rayon::ScopeFifo<'s>) {
        let mut state = lock(&self.state);
        while let Some(&weight) = self.weights.get(state.0)
            && (state.1 == 0 || state.1.saturating_add(weight.max(1)) <= self.most)
        {
            let (at, weight) = (state.0, weight.max(1));
            *state = (at + 1, state.1 + weight);
            scope.spawn_fifo(move |scope| {
                let result = (self.work)(at);
                let failed = result.is_err();
                *lock(&self.results[at]) = Some(result);
                let mut state = lock(&self.state);
                state.1 -= weight;
                if failed {
                    state.0 = self.weights.len();
                }
                drop(state);
                self.start(scope);
            });
        }
    }
}

/// Gives what `work` makes of each item of these `weights`, in order. Items start in order while
/// those at work weigh less than `most`, so that no thread waits for the last one of a batch.
fn take_turns<T: Send>(
    weights: &[u64],
    most: u64,
    work: &(dyn Fn(usize) -> Result<T, IndexError> + Sync),
) -> Result<Vec<T>, IndexError> {
    let turns = Turns {
        weights,
        most,
        work,
        state: Mutex::default(),
        results: weights.iter().map(|_| Mutex::new(None)).collect(),
    };
    rayon::scope_fifo(|scope| turns.start(scope));
    let results = turns.results.into_iter().filter_map(|result| {
        let result = result.into_inner();
        result.unwrap_or_else(PoisonError::into_inner)
    });
    results.collect()
}

/// Lifecycle of one pack batch slot so a late prefetch never reloads a deleted batch file.
enum BatchSlot {
    Pending,
    Loaded(Arc<HeldBatch>),
    Done,
}

/// The batches of packs that are read and not yet done with.
struct HeldBatches<'a> {
    batches: &'a [Range<usize>],
    held: Vec<Mutex<BatchSlot>>,
    /// The packs of each batch that did not take their contigs yet, and its room for stashes.
    left: Vec<AtomicUsize>,
    stashes: Vec<AtomicUsize>,
    load: &'a (dyn Fn(usize) -> Result<HeldBatch, IndexError> + Sync),
}

impl<'a> HeldBatches<'a> {
    /// The `batches` that `load` reads by their place. It reads the first one now, on all
    /// threads if it can, and others while threads may wait for them, on one.
    fn new(
        batches: &'a [Range<usize>],
        load: &'a (dyn Fn(usize) -> Result<HeldBatch, IndexError> + Sync),
    ) -> Result<Self, IndexError> {
        let new = Self {
            batches,
            held: batches
                .iter()
                .map(|_| Mutex::new(BatchSlot::Pending))
                .collect(),
            left: (batches.iter().map(|batch| AtomicUsize::new(batch.len()))).collect(),
            stashes: (batches.iter().map(|_| AtomicUsize::new(STASH_CAP))).collect(),
            load,
        };
        new.fetch(0)?;
        Ok(new)
    }

    fn fetch(&self, place: usize) -> Result<Arc<HeldBatch>, IndexError> {
        let mut slot = lock(&self.held[place]);
        match &*slot {
            BatchSlot::Loaded(batch) => Ok(Arc::clone(batch)),
            BatchSlot::Pending => {
                let batch = Arc::new((self.load)(place)?);
                *slot = BatchSlot::Loaded(Arc::clone(&batch));
                Ok(batch)
            }
            BatchSlot::Done => Err(IndexError::format("pack batch already released")),
        }
    }

    /// Loads `place` only if no consumer has loaded or retired it yet.
    fn prefetch(&self, place: usize) -> Result<(), IndexError> {
        let mut slot = lock(&self.held[place]);
        if matches!(&*slot, BatchSlot::Pending) {
            let batch = Arc::new((self.load)(place)?);
            *slot = BatchSlot::Loaded(batch);
        }
        Ok(())
    }

    /// The batch of pack `at` and its room for stashes. The pack halfway through a batch reads
    /// the next one if it is still pending, and the last to take a batch retires it.
    fn take(&self, at: usize) -> Result<(Arc<HeldBatch>, &AtomicUsize), IndexError> {
        let place = self.batches.partition_point(|batch| batch.end <= at);
        let batch = &self.batches[place];
        if at == batch.start + batch.len() / 2 && place + 1 < self.batches.len() {
            self.prefetch(place + 1)?;
        }
        let contigs = self.fetch(place)?;
        if self.left[place].fetch_sub(1, Ordering::AcqRel) == 1 {
            *lock(&self.held[place]) = BatchSlot::Done;
        }
        Ok((contigs, &self.stashes[place]))
    }
}

/// Encodes the slot packs `packs` (place, contigs) in batches of about `CLUSTER_BASES` bases
/// from the pieces of `sources`, into files in `directory` named by their place and `round`, and
/// gives each the pack that the guard of `encode_pack` keeps.
fn encode_packs(
    packs: Vec<(usize, PackInput)>,
    sources: Sources<'_>,
    (directory, round): (&Path, usize),
    counts: &mut ShareCounts,
) -> Result<Vec<(usize, Option<KeptPack>)>, IndexError> {
    let (routes, pieces, alone, dense) = sources;
    let batches = pack_batches(&packs, routes);
    let mut encoded = Vec::with_capacity(packs.len());
    let encode_one = |at: usize, held: &HeldBatches<'_>| {
        let (held, stash_left) = held.take(at)?;
        let (at, input) = &packs[at];
        let path = match round {
            0 => directory.join(format!("slots{at}")),
            _ => directory.join(format!("slots{at}-{round}")),
        };
        let (owners, leaders) = match input {
            PackInput::Grouped(groups) => (order_gc_pack(groups, &held, routes), groups.len()),
            PackInput::Ordered(owners, leaders) => (owners.clone(), *leaders),
        };
        encode_pack(&owners, &held, (alone, &path), dense, stash_left, leaders)
            .map(|guard| (guard, path))
    };
    // The packs at work hold their bases in full, about as many as a batch has.
    let weights: Vec<u64> = packs.iter().map(|(_, input)| input.bases(routes)).collect();
    for chunk in batches.chunks(GATHER_FILES) {
        let start = chunk[0].start;
        let weights = &weights[start..chunk[chunk.len() - 1].end];
        let mut encode_chunk = |load: &(dyn Fn(usize) -> Result<HeldBatch, IndexError> + Sync)| {
            let held = HeldBatches::new(chunk, load)?;
            let encode = |at: usize| encode_one(start + at, &held);
            encoded.extend(take_turns(weights, CLUSTER_BASES, &encode)?);
            Ok::<_, IndexError>(())
        };
        if batches.len() == 1 {
            encode_chunk(&|_| gather_contigs(&packs, pieces))?;
            continue;
        }
        let gather_dir = tempfile::Builder::new()
            .prefix("gather")
            .tempdir_in(directory)
            .at(directory)?;
        let paths = partition_batches(&packs, chunk, pieces, gather_dir.path())?;
        encode_chunk(&|place| load_batch_file(&paths[place]))?;
    }
    counts.encodes += packs.len() as u64;
    for (guard, _) in encoded.iter().filter(|(guard, _)| guard.kept.is_none()) {
        counts.declined_packs += 1;
        counts.guard_packs += 1;
        (counts.guard_bytes, counts.guard_alone) = (
            counts.guard_bytes + guard.bytes,
            counts.guard_alone + guard.alone,
        );
    }
    let kept = (packs.into_iter().zip(encoded)).map(|((at, _), (guard, path))| {
        let pack = guard.kept.map(|(record, stats, owners, leaders)| KeptPack {
            record,
            stats,
            path,
            owners,
            leaders,
        });
        (at, pack)
    });
    Ok(kept.collect())
}

/// Writes the own region of every sample with contigs in the kept `packs`, with cluster ids from
/// `first`, and removes its piece; each pack follows its first sample. Keeps no pack and every
/// piece unless the mixed samples of `sizes` and the packs store fewer bytes than the pieces.
fn commit_mixed(
    samples: &[usize],
    (packs, sizes): (Vec<Option<KeptPack>>, &[Option<MixedSize>]),
    (paths, records, alone, routes): (&[PathBuf], &[&SequenceRecord], &[Alone], &Routes),
    (first, directory): (usize, &Path),
    counts: &mut ShareCounts,
) -> Result<Shared, IndexError> {
    let mut placed = placements(&packs, samples.len());
    let mut ids = vec![0u32; packs.len()];
    let mut kept = Vec::new();
    for (at, pack) in packs.into_iter().enumerate() {
        if let Some(pack) = pack {
            ids[at] = (first + kept.len()) as u32;
            kept.push(pack);
        }
    }
    let mut after: u64 = (kept.iter())
        .map(|pack| aligned(pack.record.bytes) + PACK_RECORD_BYTES)
        .sum();
    let mut before = 0;
    for (sample, size) in sizes.iter().enumerate() {
        if let Some(size) = size.as_ref().filter(|_| !placed[sample].is_empty()) {
            before += aligned(alone[sample].bytes());
            after += aligned(size.bytes) + MIXED_RECORD_BYTES + 5 * size.packs as u64;
        }
    }
    if kept.is_empty() || after >= before {
        counts.declined_packs += kept.len() as u64;
        remove_packs(&kept)?;
        return Ok(Shared::default());
    }
    for placed in &mut placed {
        for (_, pack, _) in placed.iter_mut() {
            *pack = ids[*pack as usize];
        }
    }
    let mut shared = Shared::default();
    counts.kept = kept.len() as u64;
    for pack in kept {
        counts.packed_bases += (pack.owners.iter()).map(|&o| routes.length(o)).sum::<u64>();
        counts.packed += pack.stats;
        let anchor = pack
            .owners
            .iter()
            .map(|&owner| samples[parts(owner).0])
            .min();
        (shared.packs).push((pack.record, pack.path, anchor.unwrap_or(0)));
    }
    let written = (placed.into_par_iter().enumerate())
        .filter(|(_, placed)| !placed.is_empty())
        .map(|(sample, placed)| {
            let physical = samples[sample];
            let output = directory.join(format!("mixed{physical}"));
            let mixed = write_mixed(&paths[sample], &output, &placed, records[sample])?;
            std::fs::remove_file(&paths[sample]).at(&paths[sample])?;
            Ok((physical, mixed, output))
        })
        .collect::<Result<Vec<_>, IndexError>>()?;
    counts.mixed = written.len() as u64;
    shared.samples = written;
    Ok(shared)
}

/// The bytes that the own region of a mixed sample stores past its metadata, and the packs that
/// it names.
struct MixedSize {
    bytes: u64,
    packs: usize,
}

/// The size of the own region of `sample` whose contigs `placed` (contig, pack, slot) lie in
/// slot packs, from the lengths of `routes` and what it stores `alone`. `None` when its placement
/// map cannot name the slots.
fn mixed_size(
    sample: usize,
    placed: &[(usize, u32, u32)],
    routes: &Routes,
    alone: &Alone,
) -> Option<MixedSize> {
    let mut packs: Vec<u32> = placed.iter().map(|&(_, pack, _)| pack).collect();
    packs.sort_unstable();
    packs.dedup();
    if packs.len() > MAX_PACKS || placed.iter().any(|&(.., slot)| slot as usize >= MAX_SLOTS) {
        return None;
    }
    let clustered = (placed.iter())
        .map(|&(contig, ..)| routes.length(owner(sample, contig)))
        .sum();
    let placements = (clustered, placed.len(), packs.len());
    Some(own_size(sample, placements, routes, alone))
}

/// The size of the own region of `sample` with `clustered` bases in `placements` slots of
/// `packs` packs: the frames of its other contigs, its names and its placement map.
fn own_size(
    sample: usize,
    (clustered, placements, packs): (u64, usize, usize),
    routes: &Routes,
    alone: &Alone,
) -> MixedSize {
    let frames = alone.frames(alone.bases.saturating_sub(clustered));
    let map = Placement::encoded_size(routes.contigs(sample) as usize, placements) as u64;
    let bytes = frames + alone.name_bytes + map;
    MixedSize { bytes, packs }
}

/// The bases of every contig of `packs` (place, contigs), read from `pieces` one sample at a
/// time in contig order, sorted by owner.
fn gather_contigs(
    packs: &[(usize, PackInput)],
    pieces: &Pieces<'_>,
) -> Result<HeldBatch, IndexError> {
    let mut owners = Vec::new();
    for (_, input) in packs {
        input.extend_owners(&mut owners);
    }
    owners.sort_unstable();
    let samples: Vec<&[Owner]> = owners.chunk_by(|a, b| parts(*a).0 == parts(*b).0).collect();
    let read = (samples.into_par_iter())
        .map(|wanted| {
            let sample = parts(wanted[0]).0;
            let contigs: Vec<usize> = wanted.iter().map(|&owner| parts(owner).1).collect();
            let mut held = Vec::with_capacity(wanted.len());
            pieces.read_codes(sample, Some(&contigs), &mut |contig, codes| {
                held.push((owner(sample, contig), pack_codes(codes), codes.len()));
                Ok(())
            })?;
            Ok(held)
        })
        .collect::<Result<Vec<_>, IndexError>>()?;
    let mut held = HeldBatch {
        bytes: Vec::with_capacity(
            read.iter()
                .flatten()
                .map(|(_, packed, _)| packed.len())
                .sum(),
        ),
        contigs: Vec::with_capacity(owners.len()),
    };
    for (own, packed, bases) in read.into_iter().flatten() {
        held.contigs.push((own, held.bytes.len(), bases));
        held.bytes.extend_from_slice(&packed);
    }
    Ok(held)
}

/// What the guard of `encode_pack` made of one pack: its record and stats when kept, the bytes
/// it would store and the bytes that its contigs take on their own.
struct Guarded {
    kept: Option<(ClusterRecord, ClusterStats, Vec<Owner>, usize)>,
    bytes: u64,
    alone: u64,
}

/// Encodes the slot pack of the contigs `pack`, its leader first, from their bases `held`, into
/// a file at `path`; no file unless it stores at most `PACK_SHARE` of what they take in their
/// samples `alone`, counting 4 placement bytes per slot and a block of padding.
fn encode_pack(
    pack: &[Owner],
    held: &HeldBatch,
    (alone, path): (&[Alone], &Path),
    seeder: &Seeder,
    stash_left: &AtomicUsize,
    leaders: usize,
) -> Result<Guarded, IndexError> {
    let codes = (pack.iter().map(|&owner| held.codes(owner))).collect::<Result<Vec<_>, _>>()?;
    let slots: Vec<&[u8]> = codes[1..].iter().map(Vec::as_slice).collect();
    let options = DeltaOptions {
        repeat_rescue: true,
        group: SLOT_GROUP,
        ..DeltaOptions::default()
    };
    let sizes: Vec<_> = (pack.iter().zip(&codes))
        .map(|(&owner, codes)| {
            let bases = codes.len() as u64;
            (bases.div_ceil(4), alone[parts(owner).0].share(bases))
        })
        .collect();
    let (raw_all, alone_all) =
        (sizes.iter()).fold((0, 0), |sum, size| (sum.0 + size.0, sum.1 + size.1));
    // The encoder sums raw bytes, so its share scales by what all contigs take of theirs.
    let (share, whole) = PACK_SHARE;
    let guard = (share * alone_all.max(1), whole * raw_all.max(1));
    let Some((encoded, kept_slots)) = encode_slots_guarded(
        &codes[0],
        &CodeSlots(&slots),
        seeder,
        &options,
        Some(stash_left),
        leaders,
        Some(guard),
    )?
    else {
        return Ok(Guarded {
            kept: None,
            bytes: alone_all,
            alone: alone_all,
        });
    };
    let mut kept_owners = Vec::with_capacity(1 + kept_slots.len());
    kept_owners.push(pack[0]);
    let mut kept_leaders = usize::from(leaders > 0);
    let mut kept_alone = sizes[0].1;
    for idx in kept_slots {
        kept_owners.push(pack[1 + idx]);
        kept_alone += sizes[1 + idx].1;
        if idx + 1 < leaders {
            kept_leaders += 1;
        }
    }
    let overhead = 4 * kept_owners.len() as u64 + BLOCK_BYTES;
    let bytes = encoded.bytes.len() as u64;
    let cost = bytes + overhead;
    let kept = match cost * whole > kept_alone * share {
        true => None,
        false => Some((
            write_encoded(path, &encoded, kept_owners.len() as u32)?,
            encoded.stats,
            kept_owners,
            kept_leaders,
        )),
    };
    Ok(Guarded {
        kept,
        bytes,
        alone: kept_alone,
    })
}

/// Appends `len` LSB-first 2-bit bases starting at base offset `src_off` in `src` onto `dst`,
/// which holds `dst_bases` bases with unused high bits of its last byte zeroed.
fn append_packed_bits(
    dst: &mut Vec<u8>,
    dst_bases: &mut u64,
    src: &[u8],
    src_off: usize,
    len: usize,
) {
    if len == 0 {
        return;
    }
    let mut s_pos = src_off;
    let s_end = src_off + len;
    while s_pos < s_end && (*dst_bases & 3) != 0 {
        let code = (src[s_pos >> 2] >> (2 * (s_pos & 3))) & 3;
        let slot = (*dst_bases & 3) as u32;
        if let Some(last) = dst.last_mut() {
            *last |= code << (2 * slot);
        }
        *dst_bases += 1;
        s_pos += 1;
    }
    let whole_bytes = (s_end - s_pos) / 4;
    if whole_bytes > 0 {
        let shift = (s_pos & 3) * 2;
        let at = s_pos >> 2;
        if shift == 0 {
            dst.extend_from_slice(&src[at..at + whole_bytes]);
        } else {
            let lshift = 8 - shift;
            let old_len = dst.len();
            dst.resize(old_len + whole_bytes, 0);
            let out = &mut dst[old_len..];
            let mut i = 0usize;
            while i + 8 <= whole_bytes {
                let lo = u64::from_le_bytes(src[at + i..at + i + 8].try_into().unwrap());
                let hi = u64::from(src[at + i + 8]);
                let shifted = (lo >> shift) | (hi << (64 - shift));
                out[i..i + 8].copy_from_slice(&shifted.to_le_bytes());
                i += 8;
            }
            while i < whole_bytes {
                out[i] = (src[at + i] >> shift) | (src[at + i + 1] << lshift);
                i += 1;
            }
        }
        s_pos += whole_bytes * 4;
        *dst_bases += (whole_bytes * 4) as u64;
    }
    if s_pos < s_end {
        let mut byte = 0u8;
        let mut slot = 0u32;
        while s_pos < s_end {
            let code = (src[s_pos >> 2] >> (2 * (s_pos & 3))) & 3;
            byte |= code << (2 * slot);
            slot += 1;
            s_pos += 1;
            *dst_bases += 1;
        }
        dst.push(byte);
    }
}

/// Streams contiguous 2-bit `packed` bytes as 4 KiB CRC-checked frames into `out` and `digest`
/// without allocating a second frame buffer; returns bytes written.
fn write_raw_frames(
    packed: &[u8],
    out: &mut impl Write,
    digest: &mut Sha256,
    path: &Path,
) -> Result<u64, IndexError> {
    let data = BLOCK_DATA as usize;
    let mut pad = [0u8; BLOCK_DATA as usize];
    let mut written = 0u64;
    for chunk in packed.chunks(data) {
        let block = if chunk.len() == data {
            chunk
        } else {
            pad[..chunk.len()].copy_from_slice(chunk);
            pad[chunk.len()..].fill(0);
            &pad[..]
        };
        let crc = crc32fast::hash(block).to_le_bytes();
        out.write_all(block).at(path)?;
        out.write_all(&crc).at(path)?;
        digest.update(block);
        digest.update(crc);
        written += BLOCK_BYTES;
    }
    Ok(written)
}

/// Writes the own region of a mixed sample from its piece at `input` to `output`: the metadata
/// of all its contigs, the frames of those not `placed` (contig, cluster, slot), the names and
/// the placement map.
fn write_mixed(
    input: &Path,
    output: &Path,
    placed: &[(usize, u32, u32)],
    record: &SequenceRecord,
) -> Result<Box<MixedRecord>, IndexError> {
    let mut packs: Vec<u32> = placed.iter().map(|&(_, cluster, _)| cluster).collect();
    packs.sort_unstable();
    packs.dedup();
    let source: Arc<dyn ReadAt> = Arc::new(LocalFile::open(input)?);
    let (table, header_names) = read_table_header(source.as_ref())?;
    let table = Arc::new(table);
    let mut slots = vec![None; table.contig_count()];
    for &(contig, cluster, slot) in placed {
        let pack = packs.partition_point(|&p| p < cluster) as u32;
        slots[contig] = Some(Slot { pack, slot });
    }
    let mut lengths = Vec::with_capacity(table.contig_count());
    let mut own_ranges: Vec<Range<u64>> = Vec::new();
    let mut own_bases = 0u64;
    for block in 0..table.contig_count().div_ceil(CONTIG_BLOCK) {
        table.block_contigs(block, |contig, range| {
            let len = range.end - range.start;
            lengths.push(len);
            if slots[contig].is_none() {
                own_bases += len;
                if len > 0 {
                    if let Some(last) = own_ranges.last_mut()
                        && last.end == range.start
                    {
                        last.end = range.end;
                    } else {
                        own_ranges.push(range);
                    }
                }
            }
        })?;
    }
    let map = Placement::encode(&lengths, &slots)?;
    let bases_at = record.meta_bytes + header_names.stored_base_bytes(table.bases());
    let mut meta = vec![0; record.meta_bytes as usize];
    source.read_exact_at(0, &mut meta).at(input)?;
    let mut names = vec![0; (source.size() - bases_at) as usize];
    if !names.is_empty() {
        source.read_exact_at(bases_at, &mut names).at(input)?;
    }
    let mut digest = Sha256::new();
    let est = (record.meta_bytes + frame_bytes(own_bases) + (names.len() + map.len()) as u64)
        .clamp(4_096, 1 << 20) as usize;
    let mut out =
        std::io::BufWriter::with_capacity(est, std::fs::File::create_new(output).at(output)?);
    let (meta, frame_len, local_bases) = if header_names.base_bytes.is_none() {
        // Copy unrouted 2-bit bases directly from Pass-1 raw frames, skipping ASCII unpack.
        let mut packed = Vec::with_capacity(own_bases.div_ceil(4) as usize);
        let mut copied = 0u64;
        if own_bases > 0 {
            let mut reader = RawFrameReader::open(input, record.meta_bytes, table.bases())?;
            for range in own_ranges {
                reader.visit_span(range, |data, off, len| {
                    append_packed_bits(&mut packed, &mut copied, data, off, len);
                })?;
            }
        }
        debug_assert_eq!(copied, own_bases);
        if let Some(comp) = compress_packed(&packed, copied)? {
            drop(packed);
            let meta = patch_meta_frames(&meta, true, comp.len() as u64)?;
            out.write_all(&meta).at(output)?;
            digest.update(&meta);
            out.write_all(&comp).at(output)?;
            digest.update(&comp);
            (meta, comp.len() as u64, copied)
        } else {
            let frame_len = frame_bytes(copied);
            let meta = patch_meta_frames(&meta, false, frame_len)?;
            out.write_all(&meta).at(output)?;
            digest.update(&meta);
            let written = write_raw_frames(&packed, &mut out, &mut digest, output)?;
            debug_assert_eq!(written, frame_len);
            (meta, written, copied)
        }
    } else {
        let own: Vec<usize> = (0..slots.len()).filter(|&c| slots[c].is_none()).collect();
        let mut writer = PackedWriter::new();
        read_contigs(source.clone(), table, Some(&own), &mut |_, bases| {
            writer.add_contig(b"own", bases)
        })?;
        let local_bases = writer.bases();
        let (frames, compressed) = writer.into_frames()?;
        let meta = patch_meta_frames(&meta, compressed, frames.len() as u64)?;
        out.write_all(&meta).at(output)?;
        digest.update(&meta);
        out.write_all(&frames).at(output)?;
        digest.update(&frames);
        (meta, frames.len() as u64, local_bases)
    };
    for part in [&names, &map] {
        out.write_all(part).at(output)?;
        digest.update(part);
    }
    out.flush().at(output)?;
    let meta_bytes = meta.len() as u64;
    let sequence = SequenceRecord {
        meta_bytes,
        offset: meta_bytes,
        bytes: frame_len + (names.len() + map.len()) as u64,
        sha256: hex::encode(digest.finalize()),
        ..record.clone()
    };
    let clustered = placed.len() as u64;
    Ok(Box::new(MixedRecord {
        sequence,
        local_bases,
        clustered,
        packs,
    }))
}

/// Packed base bytes per raw 4 KiB frame (excluding the trailing CRC-32) and bases per frame.
const BLOCK_DATA: u64 = BLOCK_BYTES - 4;
const FRAME_BASES: u64 = 4 * BLOCK_DATA;
/// Raw 4 KiB frames buffered per sequential read (256 KiB per reader).
const READER_FRAMES: usize = 64;
/// High bit marking a compressed piece in `Pieces::frames_at`.
const COMP_BIT: u64 = 1 << 63;

/// Computes the byte offset where base frames begin in a standalone piece file.
fn piece_frames_at(source: &dyn ReadAt) -> Result<u64, IndexError> {
    let mut head = [0u8; 72];
    source.read_exact_at(0, &mut head)?;
    let table_at = u64::from(u32::from_le_bytes(head[20..24].try_into().unwrap()));
    let raw_inline = u32::from_le_bytes(head[52..56].try_into().unwrap());
    let inline = u64::from(raw_inline & !(1 << 31));
    let extra = if (raw_inline & (1 << 31)) != 0 { 8 } else { 0 };
    let table_bytes = u64::from_le_bytes(head[56..64].try_into().unwrap());
    table_at
        .checked_add(table_bytes)
        .and_then(|end| end.checked_add(inline))
        .and_then(|end| end.checked_add(extra))
        .filter(|&end| end <= source.size())
        .ok_or_else(|| IndexError::format("packed sequence layout"))
}

/// Sequential reader over raw 4 KiB base frames of a self-written Pass-1 piece, skipping
/// redundant per-frame CRC-32 checks and per-contig `pread` syscalls.
struct RawFrameReader {
    file: std::fs::File,
    path: PathBuf,
    frames_at: u64,
    total_frames: u64,
    file_pos: u64,
    buf: Vec<u8>,
    first_frame: u64,
    loaded: usize,
    sparse: bool,
}

impl RawFrameReader {
    fn open(path: &Path, frames_at: u64, bases: u64) -> Result<Self, IndexError> {
        Self::open_mode(path, frames_at, bases, false)
    }

    fn open_sparse(path: &Path, frames_at: u64, bases: u64) -> Result<Self, IndexError> {
        Self::open_mode(path, frames_at, bases, true)
    }

    fn open_mode(
        path: &Path,
        frames_at: u64,
        bases: u64,
        sparse: bool,
    ) -> Result<Self, IndexError> {
        let mut file = std::fs::File::open(path).at(path)?;
        let total_frames = bases.div_ceil(FRAME_BASES);
        if total_frames > 0 && !sparse {
            file.seek(SeekFrom::Start(frames_at)).at(path)?;
        }
        let cap_frames = if sparse {
            (total_frames as usize).min(1)
        } else {
            (total_frames as usize).min(READER_FRAMES)
        };
        Ok(Self {
            file,
            path: path.to_path_buf(),
            frames_at,
            total_frames,
            file_pos: if total_frames > 0 && !sparse {
                frames_at
            } else {
                0
            },
            buf: vec![0u8; cap_frames * BLOCK_BYTES as usize],
            first_frame: 0,
            loaded: 0,
            sparse,
        })
    }

    fn frame(&mut self, frame_idx: u64, span_end: u64) -> Result<&[u8], IndexError> {
        if frame_idx >= self.first_frame && (frame_idx - self.first_frame) < self.loaded as u64 {
            let off = (frame_idx - self.first_frame) as usize * BLOCK_BYTES as usize;
            return Ok(&self.buf[off..off + BLOCK_DATA as usize]);
        }
        let want = if self.sparse {
            span_end.saturating_sub(frame_idx).max(1)
        } else {
            READER_FRAMES as u64
        };
        let count = (self.total_frames - frame_idx)
            .min(want)
            .min(READER_FRAMES as u64) as usize;
        let bytes = count * BLOCK_BYTES as usize;
        if self.buf.len() < bytes {
            self.buf.resize(bytes, 0);
        }
        let offset = self.frames_at + frame_idx * BLOCK_BYTES;
        if self.file_pos != offset {
            self.file.seek(SeekFrom::Start(offset)).at(&self.path)?;
            self.file_pos = offset;
        }
        self.file
            .read_exact(&mut self.buf[..bytes])
            .at(&self.path)?;
        self.file_pos += bytes as u64;
        self.first_frame = frame_idx;
        self.loaded = count;
        Ok(&self.buf[..BLOCK_DATA as usize])
    }

    fn visit_span(
        &mut self,
        range: Range<u64>,
        mut visit: impl FnMut(&[u8], usize, usize),
    ) -> Result<(), IndexError> {
        if range.is_empty() {
            return Ok(());
        }
        let span_end = (range.end - 1) / FRAME_BASES + 1;
        let mut pos = range.start;
        while pos < range.end {
            let frame_idx = pos / FRAME_BASES;
            let in_frame = (pos % FRAME_BASES) as usize;
            let take = ((range.end - pos).min(FRAME_BASES - in_frame as u64)) as usize;
            let data = self.frame(frame_idx, span_end)?;
            visit(data, in_frame, take);
            pos += take as u64;
        }
        Ok(())
    }

    fn unpack_codes(&mut self, range: Range<u64>, out: &mut Vec<u8>) -> Result<(), IndexError> {
        out.clear();
        out.reserve((range.end - range.start) as usize);
        self.visit_span(range, |data, in_frame, take| {
            unpack_2bit_codes(data, 0, in_frame as u64..(in_frame + take) as u64, out);
        })
    }

    fn unpack_contig(
        &mut self,
        table: &ContigTable,
        range: Range<u64>,
        out: &mut Vec<u8>,
    ) -> Result<(), IndexError> {
        out.clear();
        out.reserve((range.end - range.start) as usize);
        self.visit_span(range.clone(), |data, in_frame, take| {
            unpack_2bit_slice(data, 0, in_frame as u64..(in_frame + take) as u64, out);
        })?;
        for run in table.runs_in(range.clone()) {
            let from = (run.start.max(range.start) - range.start) as usize;
            let to = ((run.start + u64::from(run.length)).min(range.end) - range.start) as usize;
            out[from..to].fill(run.byte);
        }
        Ok(())
    }
}

/// The pieces of Pass 1 of routed samples, read one contig at a time, with the contig tables
/// that fit `TABLE_BYTES` kept once read.
struct Pieces<'a> {
    paths: &'a [PathBuf],
    tables: Vec<OnceLock<Arc<ContigTable>>>,
    base_bytes: Vec<AtomicU64>,
    frames_at: Vec<AtomicU64>,
    held: AtomicU64,
}

impl<'a> Pieces<'a> {
    fn new(paths: &'a [PathBuf]) -> Self {
        Self {
            paths,
            tables: (0..paths.len()).map(|_| OnceLock::new()).collect(),
            base_bytes: (0..paths.len()).map(|_| AtomicU64::new(u64::MAX)).collect(),
            frames_at: (0..paths.len()).map(|_| AtomicU64::new(u64::MAX)).collect(),
            held: AtomicU64::new(0),
        }
    }

    /// The contig table and `(frames_at, compressed)` of `sample`, avoiding `LocalFile::open`
    /// when the table is already cached.
    fn table_info(&self, sample: usize) -> Result<(Arc<ContigTable>, u64, bool), IndexError> {
        if let Some(table) = self.tables[sample].get() {
            let tagged = self.frames_at[sample].load(Ordering::Acquire);
            return Ok((table.clone(), tagged & !COMP_BIT, (tagged & COMP_BIT) != 0));
        }
        let source = LocalFile::open(&self.paths[sample])?;
        let (table, header_names) = read_table_header(&source)?;
        let stored = header_names.stored_base_bytes(table.bases());
        let frames_at = piece_frames_at(&source)?;
        let compressed = header_names.base_bytes.is_some();
        let tagged = frames_at | if compressed { COMP_BIT } else { 0 };
        self.base_bytes[sample].store(stored, Ordering::Release);
        self.frames_at[sample].store(tagged, Ordering::Release);
        let table = Arc::new(table);
        let bytes = table.memory_bytes() as u64;
        let fits = self.held.fetch_add(bytes, Ordering::Relaxed) + bytes <= TABLE_BYTES;
        if !(fits && self.tables[sample].set(table.clone()).is_ok()) {
            self.held.fetch_sub(bytes, Ordering::Relaxed);
        }
        Ok((table, frames_at, compressed))
    }

    /// What `sample` stores without packs, where the final pass compresses a raw piece.
    fn alone(&self, sample: usize, record: &SequenceRecord) -> Result<Alone, IndexError> {
        let (table, frames_at, compressed) = self.table_info(sample)?;
        let (stored, bases) = (self.base_bytes(sample)?, table.bases());
        let estimate = match compressed {
            true => None,
            false => train_raw_frames(&LocalFile::open(&self.paths[sample])?, frames_at, bases)?,
        };
        Ok(Alone {
            bases,
            base_bytes: estimate.map_or(stored, |(_, bytes)| bytes.min(stored)),
            name_bytes: (record.bytes.checked_sub(stored))
                .ok_or_else(|| IndexError::format("piece layout"))?,
        })
    }

    /// Stored base-frame bytes of the Pass 1 piece of `sample`.
    fn base_bytes(&self, sample: usize) -> Result<u64, IndexError> {
        let cached = self.base_bytes[sample].load(Ordering::Acquire);
        if cached != u64::MAX {
            return Ok(cached);
        }
        self.table_info(sample)?;
        Ok(self.base_bytes[sample].load(Ordering::Acquire))
    }

    /// Calls `visit(contig, codes)` with unpacked 0..=3 base codes for `wanted` contigs.
    fn read_codes(
        &self,
        sample: usize,
        wanted: Option<&[usize]>,
        visit: &mut ContigVisit<'_>,
    ) -> Result<(), IndexError> {
        let (table, frames_at, compressed) = self.table_info(sample)?;
        if !compressed {
            let sparse = wanted.is_some_and(|w| w.len().saturating_mul(16) < table.contig_count());
            let mut reader = if sparse {
                RawFrameReader::open_sparse(&self.paths[sample], frames_at, table.bases())?
            } else {
                RawFrameReader::open(&self.paths[sample], frames_at, table.bases())?
            };
            let blocks = table.contig_count().div_ceil(CONTIG_BLOCK);
            let (mut ranges, mut codes) = (Vec::with_capacity(CONTIG_BLOCK), Vec::new());
            let (mut block, mut next) = (0, 0);
            while block < blocks {
                if let Some(wanted) = wanted {
                    let Some(&contig) = wanted.get(next) else {
                        break;
                    };
                    block = block.max(contig / CONTIG_BLOCK);
                }
                table.block_contigs(block, |contig, range| ranges.push((contig, range)))?;
                for (contig, range) in ranges.drain(..) {
                    if let Some(wanted) = wanted {
                        if wanted.get(next) != Some(&contig) {
                            continue;
                        }
                        next += 1;
                    }
                    reader.unpack_codes(range, &mut codes)?;
                    visit(contig, &codes)?;
                }
                block += 1;
            }
            return Ok(());
        }
        let mut codes = Vec::new();
        let source: Arc<dyn ReadAt> = Arc::new(LocalFile::open(&self.paths[sample])?);
        read_contigs(source, table, wanted, &mut |contig, bases| {
            codes.clear();
            codes.extend(
                bases
                    .iter()
                    .map(|&b| crate::seeds::base_code(b).unwrap_or(0)),
            );
            visit(contig, &codes)
        })
    }

    /// Calls `visit(contig, bases)` for the contigs `wanted`, sorted, of the piece of `sample`,
    /// or for all of them, in contig order.
    fn read(
        &self,
        sample: usize,
        wanted: Option<&[usize]>,
        visit: &mut ContigVisit<'_>,
    ) -> Result<(), IndexError> {
        let (table, frames_at, compressed) = self.table_info(sample)?;
        if !compressed {
            let sparse = wanted.is_some_and(|w| w.len().saturating_mul(16) < table.contig_count());
            let mut reader = if sparse {
                RawFrameReader::open_sparse(&self.paths[sample], frames_at, table.bases())?
            } else {
                RawFrameReader::open(&self.paths[sample], frames_at, table.bases())?
            };
            let blocks = table.contig_count().div_ceil(CONTIG_BLOCK);
            let (mut ranges, mut bases) = (Vec::with_capacity(CONTIG_BLOCK), Vec::new());
            let (mut block, mut next) = (0, 0);
            while block < blocks {
                if let Some(wanted) = wanted {
                    let Some(&contig) = wanted.get(next) else {
                        break;
                    };
                    block = block.max(contig / CONTIG_BLOCK);
                }
                table.block_contigs(block, |contig, range| ranges.push((contig, range)))?;
                for (contig, range) in ranges.drain(..) {
                    if let Some(wanted) = wanted {
                        if wanted.get(next) != Some(&contig) {
                            continue;
                        }
                        next += 1;
                    }
                    reader.unpack_contig(&table, range, &mut bases)?;
                    visit(contig, &bases)?;
                }
                block += 1;
            }
            return Ok(());
        }
        let source: Arc<dyn ReadAt> = Arc::new(LocalFile::open(&self.paths[sample])?);
        read_contigs(source, table, wanted, visit)
    }
}

impl Samples for Pieces<'_> {
    fn count(&self) -> usize {
        self.paths.len()
    }

    fn extent(&self, sample: usize) -> Result<Extent, IndexError> {
        let (table, _, _) = self.table_info(sample)?;
        let contigs = table.contig_count() as u64;
        Ok(Extent {
            contigs,
            bases: table.bases(),
        })
    }

    fn with_contigs(&self, sample: usize, visit: &mut ContigVisit<'_>) -> Result<(), IndexError> {
        self.read(sample, None, visit)
    }

    fn with_keys(
        &self,
        sample: usize,
        lengths: &mut Vec<u32>,
        visit: &mut KeysVisit<'_>,
    ) -> Result<bool, IndexError> {
        let rpath = route_path(&self.paths[sample]);
        let file = match std::fs::File::open(&rpath) {
            Ok(file) => file,
            Err(err) if err.kind() == std::io::ErrorKind::NotFound => return Ok(false),
            Err(err) => return Err(err).at(&rpath),
        };
        let (table, _, _) = self.table_info(sample)?;
        lengths.clear();
        lengths.reserve(table.contig_count());
        for block in 0..table.contig_count().div_ceil(CONTIG_BLOCK) {
            table.block_contigs(block, |_, range| {
                let len = range.end - range.start;
                lengths.push(u32::try_from(len).unwrap_or(u32::MAX));
            })?;
        }
        let mut reader = std::io::BufReader::with_capacity(256 << 10, file);
        let mut head = [0u8; 8];
        let mut raw = Vec::new();
        let mut keys = Vec::new();
        loop {
            match reader.read(&mut head).at(&rpath)? {
                0 => break,
                mut got => {
                    while got < 8 {
                        let n = reader.read(&mut head[got..]).at(&rpath)?;
                        if n == 0 {
                            return Err(IndexError::format("truncated route key header"));
                        }
                        got += n;
                    }
                }
            }
            let contig = u32::from_le_bytes(head[..4].try_into().unwrap()) as usize;
            let count = u32::from_le_bytes(head[4..8].try_into().unwrap()) as usize;
            raw.resize(count * 8, 0);
            reader.read_exact(&mut raw).at(&rpath)?;
            keys.clear();
            keys.extend(
                raw.as_chunks::<8>()
                    .0
                    .iter()
                    .map(|chunk| u64::from_le_bytes(*chunk)),
            );
            visit(contig, &keys)?;
        }
        drop(reader);
        let _ = std::fs::remove_file(&rpath);
        Ok(true)
    }

    fn with_packed(&self, sample: usize, visit: &mut PackedVisit<'_>) -> Result<bool, IndexError> {
        let (table, frames_at, compressed) = self.table_info(sample)?;
        if compressed {
            return Ok(false);
        }
        let mut reader = RawFrameReader::open(&self.paths[sample], frames_at, table.bases())?;
        let blocks = table.contig_count().div_ceil(CONTIG_BLOCK);
        let mut ranges = Vec::with_capacity(CONTIG_BLOCK);
        for block in 0..blocks {
            table.block_contigs(block, |contig, range| ranges.push((contig, range)))?;
            for (contig, range) in ranges.drain(..) {
                let len = range.end - range.start;
                let mut feed = |hasher: &mut super::router::ContigHasher<'_>| {
                    let mut pos = range.start;
                    for run in table.runs_in(range.clone()) {
                        let run_start = run.start.max(range.start);
                        let run_end = (run.start + u64::from(run.length)).min(range.end);
                        if run_start > pos {
                            reader.visit_span(pos..run_start, |data, off, take| {
                                hasher.push_packed(data, off, take);
                            })?;
                        }
                        hasher.reset();
                        pos = pos.max(run_end);
                    }
                    if pos < range.end {
                        reader.visit_span(pos..range.end, |data, off, take| {
                            hasher.push_packed(data, off, take);
                        })?;
                    }
                    Ok(())
                };
                visit(contig, len, &mut feed)?;
            }
        }
        Ok(true)
    }
}

/// Calls `visit(contig, bases)` with the ASCII bases of the contigs `wanted`, sorted, of the
/// piece of Pass 1 in `source` with `table`, or of all its contigs, in contig order. It decodes
/// only the blocks of the table that hold them, one at a time.
fn read_contigs(
    source: Arc<dyn ReadAt>,
    table: Arc<ContigTable>,
    wanted: Option<&[usize]>,
    visit: &mut ContigVisit<'_>,
) -> Result<(), IndexError> {
    let blocks = table.contig_count().div_ceil(CONTIG_BLOCK);
    let packed = PackedSequence::open(source, table.clone());
    let (mut ranges, mut bases) = (Vec::with_capacity(CONTIG_BLOCK), Vec::new());
    let (mut block, mut next) = (0, 0);
    while block < blocks {
        if let Some(wanted) = wanted {
            let Some(&contig) = wanted.get(next) else {
                break;
            };
            block = block.max(contig / CONTIG_BLOCK);
        }
        table.block_contigs(block, |contig, range| ranges.push((contig, range)))?;
        for (contig, range) in ranges.drain(..) {
            if let Some(wanted) = wanted {
                if wanted.get(next) != Some(&contig) {
                    continue;
                }
                next += 1;
            }
            packed.read_bases(range, &mut bases)?;
            visit(contig, &bases)?;
        }
        block += 1;
    }
    Ok(())
}

/// The bases that the encode of `group` holds at most: its representative and its largest batch
/// of members.
fn held_bases(group: &[u32], entries: &[EntryRecord]) -> u64 {
    let mut sizes: Vec<u64> = group.iter().map(|&e| entries[e as usize].bases).collect();
    sizes[1..].sort_unstable_by(|a, b| b.cmp(a));
    sizes.iter().take(BATCH + 1).sum()
}

/// The entries that one cluster file stores, the representative first, where each logical
/// cluster of the plan starts in them, and whether its encode tries repeat rescue.
#[derive(Clone, Debug, Default, Eq, PartialEq)]
struct StoredGroup {
    members: Vec<u32>,
    spans: Vec<usize>,
    rescue: bool,
}

/// The entries that each cluster file stores: every cluster of `plan`, where small clusters and
/// singletons form packs of at most `PACK_BASES` and `PACK_ENTRIES`, so they share one reference
/// and pay no padding each. A larger cluster between them leaves the open pack open.
fn stored_groups(plan: &OrderPlan, entries: &[EntryRecord]) -> Vec<StoredGroup> {
    let mut groups = Vec::new();
    let (mut pack, mut pack_bases) = (StoredGroup::default(), 0u64);
    for (span, &rep) in plan.cluster_spans.iter().zip(&plan.rep_of) {
        let members = std::iter::once(rep).chain(span.clone().filter(|&entry| entry != rep));
        let sizes = span.clone().map(|entry| entries[entry as usize].bases);
        let (bases, largest) = (sizes.clone().sum::<u64>(), sizes.max().unwrap_or(0));
        let single = span
            .clone()
            .all(|entry| entries[entry as usize].contigs <= 1);
        let plasmids = single && largest <= SINGLE_BASES;
        let small = bases <= PACK_BASES
            && span.len() <= PACK_ENTRIES
            && (largest <= SMALL_BASES || plasmids);
        if largest > MAX_ENTRY {
            // No shared reference holds such an entry, so its cluster stores each one alone.
            groups.extend(members.map(|entry| StoredGroup {
                members: vec![entry],
                spans: vec![0],
                rescue: false,
            }));
            continue;
        }
        if !small {
            let members = members.collect();
            let (spans, rescue) = (vec![0], plasmids);
            groups.push(StoredGroup {
                members,
                spans,
                rescue,
            });
            continue;
        }
        if pack_bases + bases > PACK_BASES || pack.members.len() + span.len() > PACK_ENTRIES {
            groups.push(std::mem::take(&mut pack));
            pack_bases = 0;
        }
        pack.spans.push(pack.members.len());
        pack.members.extend(members);
        pack.rescue = true;
        pack_bases += bases;
    }
    groups.push(pack);
    groups.retain(|group| !group.members.is_empty());
    groups
}

/// Splits stored groups while the files of `entries` entries are fewer than `chunks`, as each
/// chunk needs one: the largest pack at the boundaries of its logical clusters, then, once no
/// pack has several, the largest cluster in half, its second half led by its first entry.
fn keep_pieces(groups: &mut Vec<StoredGroup>, entries: usize, chunks: usize) {
    let pieces = |groups: &[StoredGroup]| {
        let joined: usize = (groups.iter().filter(|group| group.members.len() > 1))
            .map(|group| group.members.len() - 1)
            .sum();
        entries - joined
    };
    while pieces(groups) < chunks {
        let largest = |packs: bool| {
            (groups.iter().enumerate())
                .filter(|(_, group)| group.members.len() > 1 && (!packs || group.spans.len() > 1))
                .max_by_key(|&(at, group)| (group.members.len(), std::cmp::Reverse(at)))
                .map(|(at, _)| at)
        };
        let Some(at) = largest(true).or_else(|| largest(false)) else {
            return;
        };
        let group = &mut groups[at];
        let first = match group.spans.len() {
            1 => group.members.len() / 2,
            spans => group.spans[spans / 2],
        };
        let cut = group.spans.partition_point(|&start| start < first);
        let mut spans: Vec<usize> = (group.spans.split_off(cut).iter())
            .map(|&start| start - first)
            .collect();
        if spans.is_empty() {
            spans.push(0);
        }
        let members = group.members.split_off(first);
        let rescue = group.rescue;
        groups.insert(
            at + 1,
            StoredGroup {
                members,
                spans,
                rescue,
            },
        );
    }
}

/// The input contigs of a physical entry in their stored order, when they move.
type ContigOrder<'a> = dyn Fn(usize) -> Option<&'a [u32]> + 'a;

/// Append-only slab files of singleton packed sequences, which take no file per entry: one set
/// for the raw pieces of Pass 1, another for those that no cluster stores.
struct SlabStore {
    paths: Vec<PathBuf>,
    writers: Vec<Mutex<(std::io::BufWriter<std::fs::File>, u64)>>,
    readers: Vec<OnceLock<Arc<LocalFile>>>,
}

impl SlabStore {
    fn create(dir: &Path, name: &str, count: usize) -> Result<Self, IndexError> {
        let mut paths = Vec::with_capacity(count);
        let mut writers = Vec::with_capacity(count);
        let mut readers = Vec::with_capacity(count);
        for i in 0..count {
            let path = dir.join(format!("{name}{i}"));
            let file = std::fs::File::create_new(&path).at(&path)?;
            writers.push(Mutex::new((
                std::io::BufWriter::with_capacity(1 << 20, file),
                0u64,
            )));
            paths.push(path);
            readers.push(OnceLock::new());
        }
        Ok(Self {
            paths,
            writers,
            readers,
        })
    }

    fn write_packed(
        &self,
        entry: usize,
        writer: PackedWriter,
        compress: bool,
    ) -> Result<SequenceRecord, IndexError> {
        let packed = if compress {
            writer.finish()?
        } else {
            writer.finish_raw()?
        };
        let table_bytes = packed.table_bytes();
        let meta_bytes = packed.meta.len() as u64;
        let parts = packed.parts();
        let total: usize = parts.iter().map(|part| part.len()).sum();
        let sha256 = if compress {
            let mut digest = Sha256::new();
            for part in &parts {
                digest.update(part);
            }
            hex::encode(digest.finalize())
        } else {
            String::new()
        };
        let slab = entry % self.writers.len();
        let offset = self.append_parts(slab, &parts)?;
        Ok(SequenceRecord {
            file: slab,
            meta_offset: offset,
            meta_bytes,
            offset: offset + meta_bytes,
            bytes: total as u64 - meta_bytes,
            table_bytes,
            sha256,
        })
    }

    fn append_parts(&self, slab: usize, parts: &[&[u8]]) -> Result<u64, IndexError> {
        let mut guard = lock(&self.writers[slab]);
        let start = guard.1;
        let path = &self.paths[slab];
        for part in parts {
            guard.0.write_all(part).at(path)?;
            guard.1 += part.len() as u64;
        }
        Ok(start)
    }

    fn flush(&self) -> Result<(), IndexError> {
        for (i, writer) in self.writers.iter().enumerate() {
            lock(writer).0.flush().at(&self.paths[i])?;
        }
        Ok(())
    }

    /// Removes the files and closes them, which gives back their disk space.
    fn remove(self) -> Result<(), IndexError> {
        for path in &self.paths {
            std::fs::remove_file(path).at(path)?;
        }
        Ok(())
    }

    fn reader(&self, slab: usize) -> Result<Arc<LocalFile>, IndexError> {
        if let Some(file) = self.readers[slab].get() {
            return Ok(Arc::clone(file));
        }
        let file = Arc::new(LocalFile::open(&self.paths[slab])?);
        let _ = self.readers[slab].set(Arc::clone(&file));
        Ok(Arc::clone(self.readers[slab].get().unwrap()))
    }

    fn slice(&self, record: &SequenceRecord) -> Result<Arc<dyn ReadAt>, IndexError> {
        let file = self.reader(record.file)?;
        let end = record.offset + record.bytes;
        Ok(Arc::new(SliceSource::new(file, record.meta_offset..end)?))
    }
}

/// Encodes a cluster whose Pass-1 singleton members live inside `slabs`.
fn encode_slab_members(
    path: &Path,
    (slabs, records, bases): (&SlabStore, &[&SequenceRecord], u64),
    (seeder, options): (&Seeder, &DeltaOptions),
) -> Result<ClusterRecord, IndexError> {
    let rep = PieceContigs::read_source_codes(slabs.slice(records[0])?)?;
    let rep_bases = rep.codes.len() as u64;
    let others = SlabMembers {
        slabs,
        records: &records[1..],
        bases: bases - rep_bases,
    };
    let encoded = encode_raw(&rep, &others, seeder, options)?;
    write_encoded(path, &encoded, records.len() as u32)
}

struct SlabMembers<'a> {
    slabs: &'a SlabStore,
    records: &'a [&'a SequenceRecord],
    bases: u64,
}

impl Members for SlabMembers<'_> {
    fn count(&self) -> usize {
        self.records.len()
    }

    fn bases(&self) -> u64 {
        self.bases
    }

    fn with_member<T>(
        &self,
        index: usize,
        visit: impl FnOnce(EntryContigs<'_>) -> Result<T, IndexError>,
    ) -> Result<T, IndexError> {
        let piece = PieceContigs::read_source(self.slabs.slice(self.records[index])?)?;
        visit(&piece.contigs())
    }

    fn with_codes<T>(
        &self,
        index: usize,
        visit: impl FnOnce(&RawMember) -> Result<T, IndexError>,
    ) -> Result<Option<T>, IndexError> {
        let raw = PieceContigs::read_source_codes(self.slabs.slice(self.records[index])?)?;
        visit(&raw).map(Some)
    }
}

/// Encodes the cluster of `members`, the representative first, into a cluster file at `path`
/// from their packed sequences of Pass 1, so no input is read again, and removes these. Each
/// member stores its contigs in the order that `order_of` gives; `bases` are those of all.
fn encode_members<'a>(
    path: &Path,
    (members, bases): (&[u32], u64),
    (piece_path, order_of): (&dyn Fn(usize) -> PathBuf, &ContigOrder<'a>),
    (seeder, options): (&Seeder, &DeltaOptions),
) -> Result<ClusterRecord, IndexError> {
    let paths: Vec<PathBuf> = members.iter().map(|&e| piece_path(e as usize)).collect();
    let orders: Vec<_> = members.iter().map(|&e| order_of(e as usize)).collect();
    let record = if orders[0].is_none() {
        let rep = PieceContigs::read_codes(&paths[0])?;
        let rep_bases = rep.codes.len() as u64;
        let others = PieceMembers {
            paths: &paths[1..],
            rep_order: None,
            orders: &orders[1..],
            bases: bases - rep_bases,
        };
        let encoded = encode_raw(&rep, &others, seeder, options)?;
        write_encoded(path, &encoded, members.len() as u32)?
    } else {
        let rep = PieceContigs::read(&paths[0])?;
        let rep_bases = rep.bases.len() as u64;
        let others = PieceMembers {
            paths: &paths[1..],
            rep_order: orders[0],
            orders: &orders[1..],
            bases: bases - rep_bases,
        };
        let view = ordered(rep.contigs(), orders[0]);
        write_cluster(path, &view, &others, seeder, options)?
    };
    for piece in &paths {
        std::fs::remove_file(piece).at(piece)?;
        let _ = std::fs::remove_file(route_path(piece));
    }
    Ok(record)
}

/// The contigs of an entry in the stored `order`, when they move.
fn ordered<'a>(
    contigs: Vec<(&'a [u8], &'a [u8])>,
    order: Option<&[u32]>,
) -> Vec<(&'a [u8], &'a [u8])> {
    match order {
        Some(order) => order.iter().map(|&at| contigs[at as usize]).collect(),
        None => contigs,
    }
}

/// The members of a cluster after its representative, read from their packed sequences of
/// Pass 1 when the encode asks for them, with their stored contig orders and their bases.
struct PieceMembers<'a> {
    paths: &'a [PathBuf],
    rep_order: Option<&'a [u32]>,
    orders: &'a [Option<&'a [u32]>],
    bases: u64,
}

impl Members for PieceMembers<'_> {
    fn count(&self) -> usize {
        self.paths.len()
    }

    fn bases(&self) -> u64 {
        self.bases
    }

    fn with_member<T>(
        &self,
        index: usize,
        visit: impl FnOnce(EntryContigs<'_>) -> Result<T, IndexError>,
    ) -> Result<T, IndexError> {
        let piece = PieceContigs::read(&self.paths[index])?;
        visit(&ordered(piece.contigs(), self.orders[index]))
    }

    fn with_codes<T>(
        &self,
        index: usize,
        visit: impl FnOnce(&RawMember) -> Result<T, IndexError>,
    ) -> Result<Option<T>, IndexError> {
        if self.orders[index].is_some() {
            return Ok(None);
        }
        let raw = PieceContigs::read_codes(&self.paths[index])?;
        visit(&raw).map(Some)
    }

    fn rep_order(&self) -> &[u32] {
        self.rep_order.unwrap_or_default()
    }

    fn member_order(&self, index: usize) -> &[u32] {
        self.orders[index].unwrap_or_default()
    }
}

/// The contig ranges of the packed sequence that Pass 1 wrote for an entry at `path`.
fn piece_ranges(path: &Path) -> Result<Vec<Range<u64>>, IndexError> {
    let source: Arc<dyn ReadAt> = Arc::new(LocalFile::open(path)?);
    let table = PackedSequence::read_contig_table(source.as_ref())?;
    let packed = PackedSequence::open(source, table);
    (0..packed.contig_count())
        .map(|contig| packed.contig_range(contig))
        .collect()
}

/// The contig names and bases of the packed sequence that Pass 1 wrote for an entry.
struct PieceContigs {
    names: Vec<Vec<u8>>,
    bases: Vec<u8>,
    ranges: Vec<Range<u64>>,
}

impl PieceContigs {
    fn read_source_codes(source: Arc<dyn ReadAt>) -> Result<RawMember, IndexError> {
        let (table, header_names) = read_table_header(source.as_ref())?;
        let bases = table.bases();
        let raw = header_names.base_bytes.is_none();
        let frames_at = if raw {
            Some(piece_frames_at(source.as_ref())?)
        } else {
            None
        };
        let table = Arc::new(table);
        let packed = PackedSequence::open_checked(source.clone(), table.clone(), header_names);
        let mut codes = Vec::with_capacity(bases as usize);
        if let Some(frames_at) = frames_at {
            let total_frames = bases.div_ceil(FRAME_BASES);
            if total_frames > 0 {
                let mut buf = vec![0u8; (total_frames * BLOCK_BYTES) as usize];
                source.read_exact_at(frames_at, &mut buf)?;
                let mut left = bases;
                for frame in buf.as_chunks::<{ BLOCK_BYTES as usize }>().0 {
                    let take = left.min(FRAME_BASES);
                    unpack_2bit_codes(&frame[..BLOCK_DATA as usize], 0, 0..take, &mut codes);
                    left -= take;
                }
            }
        } else {
            let mut ascii = Vec::new();
            packed.read_bases(0..bases, &mut ascii)?;
            codes.extend(
                ascii
                    .iter()
                    .map(|&b| crate::seeds::base_code(b).unwrap_or(0)),
            );
        }
        let names = packed.contig_names()?;
        let table = Arc::try_unwrap(table).unwrap_or_else(|t| (*t).clone());
        Ok(RawMember {
            table,
            names,
            codes,
        })
    }

    fn read_codes(path: &Path) -> Result<RawMember, IndexError> {
        let source: Arc<dyn ReadAt> = Arc::new(LocalFile::open(path)?);
        let (table, header_names) = read_table_header(source.as_ref())?;
        let bases = table.bases();
        let raw = header_names.base_bytes.is_none();
        let frames_at = if raw {
            Some(piece_frames_at(source.as_ref())?)
        } else {
            None
        };
        let table = Arc::new(table);
        let packed = PackedSequence::open_checked(source, table.clone(), header_names);
        let mut codes = Vec::with_capacity(bases as usize);
        if let Some(frames_at) = frames_at {
            let mut reader = RawFrameReader::open(path, frames_at, bases)?;
            reader.unpack_codes(0..bases, &mut codes)?;
        } else {
            let mut ascii = Vec::new();
            packed.read_bases(0..bases, &mut ascii)?;
            codes.extend(
                ascii
                    .iter()
                    .map(|&b| crate::seeds::base_code(b).unwrap_or(0)),
            );
        }
        let names = packed.contig_names()?;
        let table = Arc::try_unwrap(table).unwrap_or_else(|t| (*t).clone());
        Ok(RawMember {
            table,
            names,
            codes,
        })
    }

    fn read_source(source: Arc<dyn ReadAt>) -> Result<Self, IndexError> {
        let (table, header_names) = read_table_header(source.as_ref())?;
        let table = Arc::new(table);
        let mut ranges = Vec::with_capacity(table.contig_count());
        for block in 0..table.contig_count().div_ceil(CONTIG_BLOCK) {
            table.block_contigs(block, |_, range| ranges.push(range))?;
        }
        let mut bases = Vec::new();
        let packed = PackedSequence::open_checked(source, table, header_names);
        packed.read_bases(0..packed.bases(), &mut bases)?;
        let names = packed.contig_names()?;
        Ok(Self {
            names,
            bases,
            ranges,
        })
    }

    fn read(path: &Path) -> Result<Self, IndexError> {
        let source: Arc<dyn ReadAt> = Arc::new(LocalFile::open(path)?);
        let (table, header_names) = read_table_header(source.as_ref())?;
        let table = Arc::new(table);
        let mut ranges = Vec::with_capacity(table.contig_count());
        for block in 0..table.contig_count().div_ceil(CONTIG_BLOCK) {
            table.block_contigs(block, |_, range| ranges.push(range))?;
        }
        let mut bases = Vec::new();
        let raw = header_names.base_bytes.is_none();
        let frames_at = if raw {
            Some(piece_frames_at(source.as_ref())?)
        } else {
            None
        };
        let packed = PackedSequence::open_checked(source, table.clone(), header_names);
        if let Some(frames_at) = frames_at {
            let mut reader = RawFrameReader::open(path, frames_at, table.bases())?;
            reader.unpack_contig(&table, 0..table.bases(), &mut bases)?;
        } else {
            packed.read_bases(0..packed.bases(), &mut bases)?;
        }
        let names = packed.contig_names()?;
        Ok(Self {
            names,
            bases,
            ranges,
        })
    }

    fn contigs(&self) -> Vec<(&[u8], &[u8])> {
        (self.names.iter().zip(&self.ranges))
            .map(|(name, range)| {
                (
                    &name[..],
                    &self.bases[range.start as usize..range.end as usize],
                )
            })
            .collect()
    }
}

/// Runs `build` on fresh partial files next to `outputs`, and moves them to `outputs` in order
/// when it succeeds, so the index file, given last, comes last; a failed build leaves nothing
/// behind.
fn in_partial_files<T>(
    outputs: &[PathBuf],
    build: impl FnOnce(&[PathBuf]) -> Result<T, IndexError>,
) -> Result<T, IndexError> {
    if let Some(output) = outputs.iter().find(|output| output.exists()) {
        return Err(IndexError::Input(format!(
            "{} already exists: remove it or choose another output",
            output.display()
        )));
    }
    let parent = outputs
        .first()
        .and_then(|path| path.parent())
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    let partial_dir = tempfile::Builder::new()
        .prefix(".jam-build-")
        .tempdir_in(parent)
        .at(parent)?;
    let partial: Vec<PathBuf> = outputs
        .iter()
        .enumerate()
        .map(|(index, output)| {
            let name = output
                .file_name()
                .map(|name| name.to_string_lossy().into_owned())
                .unwrap_or_else(|| format!("out-{index}"));
            partial_dir.path().join(name)
        })
        .collect();
    let built = build(&partial)?;
    for (from, to) in partial.iter().zip(outputs) {
        std::fs::rename(from, to).at(to)?;
    }
    Ok(built)
}

/// The seeds of an index file, written up to the manifest.
struct Seeds {
    written: WrittenSeeds,
    totals: SeedTotals,
    parameters: Parameters,
}

/// Writes the seeds of the index file `path` from the seed records in `spill`, with locators when
/// asked, entry ids taken through `remap` and bins through the contig maps `maps`, up to the
/// manifest that `finish_index` adds.
fn write_seeds(
    path: &Path,
    parameters: Parameters,
    entries: &[EntryRecord],
    spill: SeedSpill,
    bucket_bits: Option<u8>,
    (locators, remap, maps): (bool, Option<&[u32]>, Option<&ContigMaps>),
) -> Result<Seeds, IndexError> {
    if u32::try_from(entries.len()).is_err() {
        return Err(IndexError::Input(
            "a shard holds at most 2^32 - 1 entries".into(),
        ));
    }
    if let Some(bits) = bucket_bits {
        Parameters {
            bucket_bits: bits,
            ..parameters
        }
        .validate()?;
        let key_bits = parameters.key_widths().main;
        if u32::from(bits) > key_bits {
            return Err(IndexError::Input(format!(
                "bucket bits must not pass the {key_bits} bits of a main-tier key"
            )));
        }
    }
    let (totals, written) = spill.write(
        path,
        bucket_bits,
        &parameters,
        entries.len() as u64,
        locators,
        (remap, maps),
    )?;
    let parameters = Parameters {
        bucket_bits: totals.bucket_bits,
        ..parameters
    };
    Ok(Seeds {
        written,
        totals,
        parameters,
    })
}

/// Appends the manifest of these entries, their order and the sequence files to the seeds of an
/// index file.
fn finish_index(
    seeds: Seeds,
    mut entries: Vec<EntryRecord>,
    (sequence_files, clusters): (Vec<FileRecord>, Vec<ClusterRecord>),
    order: Option<OrderPlan>,
) -> Result<Manifest, IndexError> {
    let written = seeds.written;
    let mut seed_locations = 0u64;
    for (entry, &count) in entries.iter_mut().zip(&seeds.totals.entry_seed_locations) {
        entry.seed_locations = count;
        seed_locations += count;
    }
    let manifest = Manifest {
        format_version: FORMAT_VERSION,
        parameters: seeds.parameters,
        entries,
        sequence_files,
        seeds_sha256: written.sha256.clone(),
        sketch_part: written.sketch_part.clone(),
        locator_part: written.locator_part.clone(),
        stored_seeds: seeds.totals.seeds,
        color_sets: seeds.totals.color_sets,
        seed_locations,
        order,
        clusters,
    };
    written.append_manifest(&manifest.to_bytes()?)?;
    Ok(manifest)
}

/// What every entry job needs.
struct Context {
    seeder: Seeder,
    parameters: Parameters,
    /// The directory of each entry's packed sequence until the sequence file is written; none
    /// when they are not written.
    packed: Option<PathBuf>,
    /// Optional slab store replacing per-entry temp files in `--singleton` mode.
    slabs: Option<SlabStore>,
    spill: SeedSpill,
    /// Whether seed records hold positions in the entry instead of bins.
    positions: bool,
    /// Whether Pass 1 writes compressed superblocks directly (true when Pass 1 is final).
    compress_pass1: bool,
    /// Whether Pass 1 emits per-contig router keys alongside packed sequences.
    route_keys: bool,
    /// Bases in batches handed to other threads and not seeded yet.
    waiting: AtomicU64,
}

impl Context {
    /// The bits that a record drops of a seed's position: none while records hold positions.
    fn shift(&self, coarse: bool) -> u32 {
        match self.positions && !coarse {
            true => 0,
            false => u32::from(self.parameters.bin_bits),
        }
    }
}

/// An entry's manifest record and what its order needs besides its seeds.
struct BuiltEntry {
    record: EntryRecord,
    n50: u64,
}

/// One entry per file: files run in parallel, in the order of `spread_by_size`. Threads read files
/// ahead of the ones that index them, so these find small files in the page cache.
fn index_files(inputs: &[EntryInput], context: &Context) -> Result<Vec<BuiltEntry>, IndexError> {
    let sizes: Vec<Result<u64, IndexError>> = (inputs.par_iter())
        .map(|input| Ok(std::fs::metadata(&input.path).at(&input.path)?.len()))
        .collect();
    let mut order = Vec::with_capacity(inputs.len());
    for (index, size) in sizes.into_iter().enumerate() {
        order.push((size?, index));
    }
    let threads = rayon::current_num_threads();
    let order = spread_by_size(order, threads);
    let next = AtomicUsize::new(0);
    let failed = AtomicBool::new(false);
    let built = Mutex::new(Vec::with_capacity(inputs.len()));
    let error = Mutex::new(None);
    let work = || {
        let mut spill_scratch = SpillScratch::default();
        while !failed.load(Ordering::Relaxed) {
            let Some(&(_, index)) = order.get(next.fetch_add(1, Ordering::Relaxed)) else {
                return;
            };
            match index_file(&inputs[index], index, context, &mut spill_scratch) {
                Ok(entry) => lock(&built).push((index, entry)),
                Err(failure) => {
                    failed.store(true, Ordering::Relaxed);
                    lock(&error).get_or_insert(failure);
                }
            }
        }
    };
    std::thread::scope(|reading| {
        for reader in 0..threads {
            let (order, next, failed) = (&order, &next, &failed);
            reading.spawn(move || read_ahead(inputs, order, reader, threads, next, failed));
        }
        let _taken = AllTaken(&next, order.len());
        rayon::scope(|scope| {
            for _ in 0..threads {
                scope.spawn(|_| work());
            }
        });
    });
    if let Some(failure) = error.into_inner().unwrap_or_else(PoisonError::into_inner) {
        return Err(failure);
    }
    let mut built = built.into_inner().unwrap_or_else(PoisonError::into_inner);
    built.sort_unstable_by_key(|(index, _)| *index);
    Ok(built.into_iter().map(|(_, entry)| entry).collect())
}

/// Sorts files by size, largest first, cuts the list into one part per thread, and takes the next
/// file of each part in turn: the largest files do not all run at once, which would hold the most
/// memory.
fn spread_by_size(mut order: Vec<(u64, usize)>, threads: usize) -> Vec<(u64, usize)> {
    order.sort_unstable_by(|a, b| b.cmp(a));
    let part = order.len().div_ceil(threads.max(1)).max(1);
    let parts: Vec<&[(u64, usize)]> = order.chunks(part).collect();
    (0..part)
        .flat_map(|at| parts.iter().filter_map(move |files| files.get(at).copied()))
        .collect()
}

/// Marks every file as taken when dropped, also when a thread panics, so the readers stop.
struct AllTaken<'a>(&'a AtomicUsize, usize);

impl Drop for AllTaken<'_> {
    fn drop(&mut self) {
        self.0.fetch_add(self.1, Ordering::Relaxed);
    }
}

/// The entry of one file: streams 16 Mbp batches directly to the spill without accumulating
/// per-entry seed arrays in RAM.
fn index_file(
    input: &EntryInput,
    index: usize,
    context: &Context,
    spill_scratch: &mut SpillScratch,
) -> Result<BuiltEntry, IndexError> {
    let mut entry = EntryBuilder::new(context, index);
    let batch_error = BatchError::default();
    rayon::in_place_scope(|scope| {
        for_each_record(&input.path, |name, sequence| {
            if let Some(batch) = entry.add_contig(name, sequence)? {
                entry.hand_off(batch, scope, &batch_error, spill_scratch)?;
            }
            Ok(())
        })?;
        let last = std::mem::take(&mut entry.batch);
        entry.seed_batch(&last);
        entry.flush_records(spill_scratch)?;
        Ok::<_, IndexError>(())
    })?;
    if let Some(error) = batch_error
        .0
        .into_inner()
        .unwrap_or_else(PoisonError::into_inner)
    {
        return Err(error);
    }
    entry.finish(input.name.clone(), spill_scratch)
}

/// Reads the files of `order` that reader `reader` of `readers` takes, up to `READ_AHEAD` files
/// ahead and `READ_AHEAD_BYTES` large, and drops the bytes: the page cache keeps them for the
/// thread that indexes the file, which also reports any error.
fn read_ahead(
    inputs: &[EntryInput],
    order: &[(u64, usize)],
    reader: usize,
    readers: usize,
    next: &AtomicUsize,
    failed: &AtomicBool,
) {
    let mut buffer = vec![0u8; 1 << 20];
    for (at, &(size, index)) in order.iter().enumerate().skip(reader).step_by(readers) {
        if size > READ_AHEAD_BYTES {
            continue;
        }
        while at >= next.load(Ordering::Relaxed) + READ_AHEAD {
            if failed.load(Ordering::Relaxed) {
                return;
            }
            std::thread::sleep(std::time::Duration::from_millis(1));
        }
        if at < next.load(Ordering::Relaxed) {
            continue;
        }
        if let Ok(mut file) = std::fs::File::open(&inputs[index].path) {
            while matches!(file.read(&mut buffer), Ok(read) if read > 0) {}
        }
    }
}

/// One entry per record: records are read in order and indexed in parallel rounds.
fn index_records(inputs: &[EntryInput], context: &Context) -> Result<Vec<BuiltEntry>, IndexError> {
    let mut built = Vec::new();
    let mut round: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
    let mut round_bytes = 0usize;
    let run_round = |round: &mut Vec<(Vec<u8>, Vec<u8>)>, built: &mut Vec<BuiltEntry>| {
        let first = built.len();
        let entries = round
            .par_iter()
            .enumerate()
            .map_init(
                SpillScratch::default,
                |spill_scratch, (offset, (name, sequence))| {
                    let mut entry = EntryBuilder::new(context, first + offset);
                    if let Some(batch) = entry.add_contig(name, sequence)? {
                        entry.seed_batch(&batch);
                    }
                    entry.finish(String::from_utf8_lossy(name).into_owned(), spill_scratch)
                },
            )
            .collect::<Result<Vec<_>, IndexError>>()?;
        built.extend(entries);
        round.clear();
        Ok::<_, IndexError>(())
    };
    for input in inputs {
        for_each_record(&input.path, |name, sequence| {
            round.push((name.to_vec(), sequence.to_vec()));
            round_bytes += sequence.len();
            if round_bytes >= RECORD_ROUND_BYTES {
                round_bytes = 0;
                run_round(&mut round, &mut built)?;
            }
            Ok(())
        })?;
    }
    run_round(&mut round, &mut built)?;
    Ok(built)
}

/// Sidecar path storing Pass-1 router keys next to a Pass-1 packed piece.
fn route_path(piece: &Path) -> PathBuf {
    let mut name = std::ffi::OsString::from("r");
    if let Some(stem) = piece.file_name() {
        name.push(stem);
    }
    piece.with_file_name(name)
}

/// Shared buffered writer for one entry's Pass-1 router keys across handed-off batches.
struct RouteSink {
    path: PathBuf,
    writer: Mutex<Option<std::io::BufWriter<std::fs::File>>>,
}

impl RouteSink {
    fn new(path: PathBuf) -> Self {
        Self {
            path,
            writer: Mutex::new(None),
        }
    }

    fn write_buf(&self, bytes: &[u8]) -> Result<(), IndexError> {
        if bytes.is_empty() {
            return Ok(());
        }
        let mut guard = lock(&self.writer);
        if guard.is_none() {
            let file = std::fs::File::create_new(&self.path).at(&self.path)?;
            *guard = Some(std::io::BufWriter::with_capacity(256 << 10, file));
        }
        guard.as_mut().unwrap().write_all(bytes).at(&self.path)
    }

    fn finish_entry(&self, contigs: u64, tail: &[u8]) -> Result<(), IndexError> {
        let mut guard = lock(&self.writer);
        if contigs <= 1 {
            let created = guard.take().is_some();
            if created {
                let _ = std::fs::remove_file(&self.path);
            }
            return Ok(());
        }
        if guard.is_none() {
            let file = std::fs::File::create_new(&self.path).at(&self.path)?;
            *guard = Some(std::io::BufWriter::with_capacity(256 << 10, file));
        }
        let writer = guard.as_mut().unwrap();
        if !tail.is_empty() {
            writer.write_all(tail).at(&self.path)?;
        }
        writer.flush().at(&self.path)
    }
}

/// Contigs of one entry not seeded yet: their bases one after another, and the contig index,
/// base start and length of each.
#[derive(Default)]
struct Batch {
    bases: Vec<u8>,
    contigs: Vec<(u32, u64, usize)>,
}

/// First spill error seen by a handed-off batch worker.
#[derive(Default)]
struct BatchError(Mutex<Option<IndexError>>);

/// Collects the contigs of one entry: its packed sequence and its current seed batch.
struct EntryBuilder<'a> {
    context: &'a Context,
    entry: u32,
    packed: PackedWriter,
    records: Vec<(u64, u32)>,
    batch: Batch,
    route_sink: Option<Arc<RouteSink>>,
    route_buf: Vec<u8>,
    /// Lengths of the contigs, for the N50 that ranks cluster leaders.
    lengths: Vec<u64>,
    /// Whether its records are bins although they would be positions: positions past 2^32
    /// bases do not fit a record.
    coarse: bool,
}

impl<'a> EntryBuilder<'a> {
    fn new(context: &'a Context, entry: usize) -> Self {
        let route_sink = context.route_keys.then(|| {
            let dir = context.packed.as_deref().unwrap_or(Path::new(""));
            Arc::new(RouteSink::new(route_path(&dir.join(entry.to_string()))))
        });
        Self {
            context,
            entry: entry as u32,
            packed: PackedWriter::new(),
            records: Vec::new(),
            batch: Batch::default(),
            route_sink,
            route_buf: Vec::new(),
            lengths: Vec::new(),
            coarse: false,
        }
    }

    /// The entry id its records spill under, marked when they are coarse.
    fn spilled(&self) -> u32 {
        match self.coarse {
            true => self.entry | COARSE,
            false => self.entry,
        }
    }

    /// Packs a contig and seeds it, or keeps it for a batch once the entry has `SEED_BATCH`
    /// bases; gives the batch when it is full.
    fn add_contig(&mut self, name: &[u8], sequence: &[u8]) -> Result<Option<Batch>, IndexError> {
        let start = self.packed.bases();
        if self.context.positions && self.entry >= COARSE {
            return Err(IndexError::Input(
                "a shard in similarity order holds below 2^31 entries".into(),
            ));
        }
        self.packed.add_contig(name, sequence)?;
        let contig_idx = self.lengths.len() as u32;
        self.lengths.push(sequence.len() as u64);
        let bin_bits = self.context.parameters.bin_bits;
        if u32::try_from(self.packed.bases() >> bin_bits).is_err() {
            return Err(IndexError::Input(
                "an entry has too many bases for its bins".into(),
            ));
        }
        if self.context.positions && !self.coarse && self.packed.bases() > 1 << 32 {
            for record in &mut self.records {
                record.1 >>= bin_bits;
            }
            self.coarse = true;
        }
        if start < SEED_BATCH {
            let shift = self.context.shift(self.coarse);
            let route_out = self
                .route_sink
                .is_some()
                .then_some((contig_idx, &mut self.route_buf));
            seed_contig(
                self.context,
                start,
                sequence,
                &mut self.records,
                shift,
                route_out,
            );
            if self.route_buf.len() >= 256 << 10
                && let Some(sink) = &self.route_sink
            {
                sink.write_buf(&self.route_buf)?;
                self.route_buf.clear();
            }
            return Ok(None);
        }
        self.batch.bases.extend_from_slice(sequence);
        self.batch.contigs.push((contig_idx, start, sequence.len()));
        Ok((self.batch.bases.len() as u64 >= SEED_BATCH).then(|| std::mem::take(&mut self.batch)))
    }

    /// Spills any buffered inline seed records of this entry and frees their buffer.
    fn flush_records(&mut self, spill_scratch: &mut SpillScratch) -> Result<(), IndexError> {
        self.context
            .spill
            .push_buffered(self.spilled(), &mut self.records, spill_scratch)
    }

    /// Seeds and spills a batch on another thread of `scope`, or on this one when too many bases
    /// wait.
    fn hand_off<'s>(
        &mut self,
        batch: Batch,
        scope: &rayon::Scope<'s>,
        error: &'s BatchError,
        spill_scratch: &mut SpillScratch,
    ) -> Result<(), IndexError>
    where
        'a: 's,
    {
        if !self.records.is_empty() {
            self.flush_records(spill_scratch)?;
        }
        let bases = batch.bases.len() as u64;
        let waiting = &self.context.waiting;
        if waiting.fetch_add(bases, Ordering::Relaxed) + bases > WAITING_BASES {
            waiting.fetch_sub(bases, Ordering::Relaxed);
            self.seed_batch(&batch);
            return self.flush_records(spill_scratch);
        }
        let (context, entry) = (self.context, self.spilled());
        let shift = context.shift(self.coarse);
        let route_sink = self.route_sink.clone();
        scope.spawn(move |_| {
            let mut records = Vec::new();
            let mut route_buf = Vec::new();
            let out = route_sink.is_some().then_some(&mut route_buf);
            seed_batch(context, &batch, &mut records, shift, out);
            if let Some(sink) = route_sink
                && let Err(failure) = sink.write_buf(&route_buf)
            {
                lock(&error.0).get_or_insert(failure);
            }
            if let Err(failure) = context.spill.push_entry(entry, &mut records) {
                lock(&error.0).get_or_insert(failure);
            }
            context.waiting.fetch_sub(bases, Ordering::Relaxed);
        });
        Ok(())
    }

    /// Seeds a batch on this thread.
    fn seed_batch(&mut self, batch: &Batch) {
        let shift = self.context.shift(self.coarse);
        let out = self.route_sink.is_some().then_some(&mut self.route_buf);
        seed_batch(self.context, batch, &mut self.records, shift, out);
    }

    /// Flushes any remaining seed records and writes the packed sequence of the entry.
    /// Exact globally deduplicated `seed_locations` are filled in after Pass 1 of the spill.
    fn finish(
        mut self,
        name: String,
        spill_scratch: &mut SpillScratch,
    ) -> Result<BuiltEntry, IndexError> {
        self.flush_records(spill_scratch)?;
        self.records = Vec::new();
        let (contigs, bases, shortest_contig) = (
            self.packed.contig_count(),
            self.packed.bases(),
            self.packed.shortest_contig(),
        );
        if let Some(sink) = &self.route_sink {
            sink.finish_entry(contigs, &self.route_buf)?;
            self.route_buf = Vec::new();
        }
        let sequence = match (&self.context.slabs, &self.context.packed) {
            (Some(slabs), _) => Some(slabs.write_packed(
                self.entry as usize,
                self.packed,
                self.context.compress_pass1,
            )?),
            (None, Some(pieces)) => {
                let path = pieces.join(self.entry.to_string());
                Some(write_packed(
                    self.packed,
                    &path,
                    self.context.compress_pass1,
                )?)
            }
            (None, None) => None,
        };
        let record = EntryRecord {
            name,
            contigs,
            bases,
            shortest_contig,
            sequence,
            cluster: None,
            mixed: None,
            seed_locations: 0,
        };
        let n50 = contig_n50(&mut self.lengths);
        Ok(BuiltEntry { record, n50 })
    }
}

/// Adds the seed records of the contigs of a batch, their positions shifted by `shift`.
fn seed_batch(
    context: &Context,
    batch: &Batch,
    records: &mut Vec<(u64, u32)>,
    shift: u32,
    mut route_buf: Option<&mut Vec<u8>>,
) {
    let mut at = 0;
    for &(contig_idx, start, length) in &batch.contigs {
        let sequence = &batch.bases[at..at + length];
        let route_out = route_buf.as_deref_mut().map(|buf| (contig_idx, buf));
        seed_contig(context, start, sequence, records, shift, route_out);
        at += length;
    }
}

// A build owns its Rayon pool. File, record and handed-off batches use the same
// scheme, and no scanner borrow spans a Rayon scheduling point.
thread_local! {
    static SCANNER: RefCell<Option<(SeedScheme, SeedScratch, Vec<u64>)>> = const { RefCell::new(None) };
}

/// Adds the seed records of a contig that starts at `start` in the entry: its seed positions in
/// the entry shifted by `shift`, so bins or positions.
fn seed_contig(
    context: &Context,
    start: u64,
    sequence: &[u8],
    records: &mut Vec<(u64, u32)>,
    shift: u32,
    route_out: Option<(u32, &mut Vec<u8>)>,
) {
    SCANNER.with_borrow_mut(|slot| {
        let scheme = context.parameters.scheme;
        let (cached, scratch, route_keys) =
            slot.get_or_insert_with(|| (scheme, SeedScratch::new(scheme), Vec::new()));
        debug_assert_eq!(*cached, scheme);
        if let Some((contig_idx, out_buf)) = route_out
            && let Some(mut pick) = RoutePick::new(sequence.len() as u64, scheme.w)
        {
            route_keys.clear();
            context.seeder.seeds_into(sequence, scratch, |seed| {
                let location = ((start + seed.position) >> shift) as u32;
                records.push((seed.hash, location));
                pick.push(seed.hash, seed.position, route_keys);
            });
            pick.finish(route_keys);
            if !route_keys.is_empty() {
                out_buf.reserve(8 + route_keys.len() * 8);
                out_buf.extend_from_slice(&contig_idx.to_le_bytes());
                out_buf.extend_from_slice(&(route_keys.len() as u32).to_le_bytes());
                for &key in route_keys.iter() {
                    out_buf.extend_from_slice(&key.to_le_bytes());
                }
            }
            return;
        }
        context.seeder.seeds_into(sequence, scratch, |seed| {
            let location = ((start + seed.position) >> shift) as u32;
            records.push((seed.hash, location));
        });
    });
}

/// Writes the packed sequence of an entry to `path`; its record has its size and digest (or an
/// empty digest when `!compress` defers hashing to surviving standalone pieces).
fn write_packed(
    writer: PackedWriter,
    path: &Path,
    compress: bool,
) -> Result<SequenceRecord, IndexError> {
    let packed = if compress {
        writer.finish()?
    } else {
        writer.finish_raw()?
    };
    let table_bytes = packed.table_bytes();
    let meta_bytes = packed.meta.len() as u64;
    let parts = packed.parts();
    let total: usize = parts.iter().map(|part| part.len()).sum();
    let file = std::fs::File::create_new(path).at(path)?;
    let mut digest = compress.then(Sha256::new);
    let mut out = std::io::BufWriter::with_capacity(total.clamp(4_096, 1 << 20), file);
    for part in parts {
        out.write_all(part).at(path)?;
        if let Some(digest) = &mut digest {
            digest.update(part);
        }
    }
    out.flush().at(path)?;
    let bytes = total as u64;
    Ok(SequenceRecord {
        file: 0,
        meta_offset: 0,
        meta_bytes,
        offset: meta_bytes,
        bytes: bytes - meta_bytes,
        table_bytes,
        sha256: digest.map_or_else(String::new, |d| hex::encode(d.finalize())),
    })
}

/// Moves a singleton piece that no cluster stores from the raw slabs to those kept for the
/// chunks: as superblocks if Markov-rANS saves at least `1/16`, else as it is.
fn settle_slab_piece(
    (raw, kept): (&SlabStore, &SlabStore),
    entry: usize,
    record: &SequenceRecord,
) -> Result<SequenceRecord, IndexError> {
    let source = raw.slice(record)?;
    let meta_bytes = record.meta_bytes;
    let read = |at: u64, length: u64| {
        let mut bytes = vec![0; length as usize];
        source.read_exact_at(at, &mut bytes).map(|()| bytes)
    };
    let mut meta = read(0, meta_bytes)?;
    let (table, header_names) = read_table_header(source.as_ref())?;
    let bases = table.bases();
    let trained = match header_names.base_bytes {
        Some(_) => None,
        None => train_raw_frames(source.as_ref(), meta_bytes, bases)?,
    };
    let compressed = match trained {
        Some((model, _)) => {
            let packed = unpack_raw_frames(source.as_ref(), meta_bytes, bases)?;
            encode_superblocks(&packed, bases, &model)?
        }
        None => None,
    };
    let mut names_at = meta_bytes;
    let body = compressed.unwrap_or_default();
    if !body.is_empty() {
        meta = patch_meta_frames(&meta, true, body.len() as u64)?;
        names_at += frame_bytes(bases);
    }
    let rest = read(names_at, source.size() - names_at)?;
    let parts = [&meta[..], &body[..], &rest[..]];
    let mut digest = Sha256::new();
    parts.iter().for_each(|part| digest.update(part));
    let slab = entry % kept.writers.len();
    let offset = kept.append_parts(slab, &parts)?;
    Ok(SequenceRecord {
        file: slab,
        meta_offset: offset,
        meta_bytes: meta.len() as u64,
        offset: offset + meta.len() as u64,
        bytes: (body.len() + rest.len()) as u64,
        sha256: hex::encode(digest.finalize()),
        ..record.clone()
    })
}

/// Streams the full file at `path` into SHA-256 and returns the lowercase hex digest.
fn sha256_file(path: &Path) -> Result<String, IndexError> {
    let mut file = std::fs::File::open(path).at(path)?;
    let mut digest = Sha256::new();
    let mut buffer = vec![0u8; 256 << 10];
    loop {
        let read = file.read(&mut buffer).at(path)?;
        if read == 0 {
            break;
        }
        digest.update(&buffer[..read]);
    }
    Ok(hex::encode(digest.finalize()))
}

/// Compresses a final standalone raw piece at `path` in place when Markov-rANS saves at least
/// `1/16`; fast-samples at most 1 Mbp first so incompressible entries return without a rewrite.
fn compress_piece(
    path: &Path,
    record: &SequenceRecord,
) -> Result<Option<SequenceRecord>, IndexError> {
    let source = LocalFile::open(path)?;
    let (table, header_names) = read_table_header(&source)?;
    if header_names.base_bytes.is_some() {
        return Ok(None);
    }
    let bases = table.bases();
    let Some((model, _)) = train_raw_frames(&source, record.meta_bytes, bases)? else {
        return Ok(None);
    };
    let packed = unpack_raw_frames(&source, record.meta_bytes, bases)?;
    let Some(comp_bytes) = encode_superblocks(&packed, bases, &model)? else {
        return Ok(None);
    };
    let mut meta = vec![0; record.meta_bytes as usize];
    source.read_exact_at(0, &mut meta).at(path)?;
    let meta = patch_meta_frames(&meta, true, comp_bytes.len() as u64)?;
    let names_at = record.meta_bytes + frame_bytes(bases);
    let mut names = vec![0; (source.size() - names_at) as usize];
    if !names.is_empty() {
        source.read_exact_at(names_at, &mut names).at(path)?;
    }
    drop(source);
    let temp = path.with_extension("comp");
    let mut digest = Sha256::new();
    let file = std::fs::File::create_new(&temp).at(&temp)?;
    let mut out = std::io::BufWriter::with_capacity(1 << 20, file);
    for part in [&meta[..], &comp_bytes[..], &names[..]] {
        out.write_all(part).at(&temp)?;
        digest.update(part);
    }
    out.flush().at(&temp)?;
    drop(out);
    std::fs::rename(&temp, path).at(path)?;
    let meta_bytes = meta.len() as u64;
    Ok(Some(SequenceRecord {
        meta_bytes,
        offset: meta_bytes,
        bytes: (comp_bytes.len() + names.len()) as u64,
        sha256: hex::encode(digest.finalize()),
        ..record.clone()
    }))
}

/// Calls `visit(name, sequence)` for every record of a FASTA or FASTQ file.
fn for_each_record(
    path: &Path,
    mut visit: impl FnMut(&[u8], &[u8]) -> Result<(), IndexError>,
) -> Result<(), IndexError> {
    let failed =
        |error: &dyn std::fmt::Display| IndexError::Input(format!("{}: {error}", path.display()));
    let mut reader = match needletail::parse_fastx_file(path) {
        Ok(reader) => reader,
        Err(error) if error.kind == needletail::errors::ParseErrorKind::EmptyFile => {
            return Ok(());
        }
        Err(error) => return Err(failed(&error)),
    };
    while let Some(record) = reader.next() {
        let record = record.map_err(|error| failed(&error))?;
        let name = record.id().split(u8::is_ascii_whitespace).next();
        visit(name.unwrap_or_default(), &record.seq())?;
    }
    Ok(())
}

#[cfg(test)]
#[path = "build_tests.rs"]
mod tests;
