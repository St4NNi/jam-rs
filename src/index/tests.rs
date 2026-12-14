//! End-to-end tests: build shards from generated entries, find every seed, reshard.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::plan::{Part, Place, Plan, part_pins};
use super::*;
use crate::screen::{ScreenConfig, Screener};
use crate::seeds::{SeedScheme, Seeder};
use crate::test_support::{
    build_options, fasta_text, no_stop, random_bases, rng, runtime, search_config, search_events,
    test_shard, with_substitutions, without_times, write_entries,
};
use rand::RngExt;
use std::path::{Path, PathBuf};
use std::sync::Arc;

/// Entries of a few contigs each. They share stretches of one common sequence, so many seeds
/// belong to several entries, and hold runs of N, lower case bases and a low-complexity run.
fn generated_entries(count: usize) -> Vec<Vec<Vec<u8>>> {
    let mut rng = rng(0x1dea);
    let shared = random_bases(&mut rng, 30_000);
    (0..count)
        .map(|entry| {
            (0..1 + entry % 3)
                .map(|contig| {
                    let mut sequence = random_bases(&mut rng, 2_000 + 3_000 * contig);
                    let from = rng.random_range(0..20_000);
                    sequence.extend_from_slice(&shared[from..from + 5_000]);
                    sequence.extend(std::iter::repeat_n(b'A', 300));
                    sequence[100..140].fill(b'N');
                    sequence[500..600].make_ascii_lowercase();
                    sequence
                })
                .collect()
        })
        .collect()
}

fn options(directory: &Path, threads: usize) -> BuildOptions {
    let mut options = build_options(directory, threads);
    options.parameters.bin_bits = 6;
    options
}

/// Checks that every seed of every entry is found in the seeds file at its seed location, and
/// that the packed sequences give back the contigs.
fn check_every_seed(shard: &Shard, entries: &[Vec<Vec<u8>>]) {
    let parameters = shard.manifest().parameters;
    let seeder = Seeder::new(parameters.scheme).unwrap();
    let mut bases = Vec::new();
    for (entry, contigs) in entries.iter().enumerate() {
        let entry = entry as u32;
        let packed = shard.packed(entry).unwrap();
        let mut start = 0u64;
        for (index, sequence) in contigs.iter().enumerate() {
            packed
                .read(index, 0..sequence.len() as u64, &mut bases)
                .unwrap();
            assert_eq!(bases, sequence.to_ascii_uppercase());
            let mut seeds = 0;
            seeder.seeds(sequence, |seed| {
                seeds += 1;
                let expected = SeedLocation {
                    bin: ((start + seed.position) >> parameters.bin_bits) as u32,
                };
                check_seed_file(shard.seed_file(), seed.hash, entry, expected);
            });
            assert!(seeds > 100);
            start += sequence.len() as u64;
        }
        let lengths = contigs.iter().map(|sequence| sequence.len() as u64);
        let bounds: Vec<u64> = std::iter::once(0)
            .chain(lengths.scan(0, |end, length| {
                *end += length;
                Some(*end)
            }))
            .collect();
        assert_eq!(shard.contig_table(entry).unwrap().starts(), bounds);
    }
}

/// Checks that the seeds file holds a seed in an entry at a seed location.
fn check_seed_file(file: &SeedFile, hash: u64, entry: u32, expected: SeedLocation) {
    let stored = file
        .find_key(hash)
        .unwrap()
        .expect("seed in the seeds file");
    assert_eq!(stored.overflow, file.widths().is_overflow(hash));
    let sets = file.read_color_sets([stored.color_set]).unwrap();
    let set = sets.entries(stored.color_set).unwrap();
    let rank = set.binary_search(&entry).expect("entry in the color set") as u32;
    let mut values = Vec::new();
    let mut visit =
        |_, bucket: buckets::LocatorBucket<'_>| bucket.locations(stored.place, rank, &mut values);
    if stored.overflow {
        file.read_overflow_locator_buckets(&[stored.bucket], &mut visit)
            .unwrap();
    } else {
        file.read_locator_buckets(&[stored.bucket], &mut visit)
            .unwrap();
    }
    assert!(values.contains(&expected.value()));
}

#[test]
fn every_seed_found() {
    let directory = tempfile::tempdir().unwrap();
    let entries = generated_entries(7);
    let inputs = write_entries(directory.path(), &entries);
    let output = directory.path().join("shard");
    let options = BuildOptions {
        chunks: 3,
        ..options(directory.path(), 3)
    };
    let manifest = build_shard(&inputs, &output, &options).unwrap();
    assert_eq!(manifest.entries[2].name, "entry2");
    assert_eq!(manifest.entries[2].contigs, 3);
    // Each entry lies in one of the three chunks, which differ by at most one entry.
    let files: Vec<&str> = manifest
        .sequence_files
        .iter()
        .map(|f| f.path.as_str())
        .collect();
    assert_eq!(
        files,
        ["shard.1.jamseq", "shard.2.jamseq", "shard.3.jamseq"]
    );
    let sizes: Vec<u64> = manifest
        .sequence_files
        .iter()
        .map(|file| file.bytes)
        .collect();
    let largest = manifest
        .entries
        .iter()
        .map(|e| e.sequence.as_ref().unwrap().bytes)
        .max();
    let spread = sizes.iter().max().unwrap() - sizes.iter().min().unwrap();
    assert!(spread <= largest.unwrap() + 4096, "{sizes:?}");
    let shard = Shard::open(&directory.path().join("shard.jam")).unwrap();
    let packed = shard.packed(2).unwrap();
    assert_eq!(packed.contig_name(1).unwrap(), b"entry2_contig1");
    shard.verify().unwrap();
    check_every_seed(&shard, &entries);
    let stats = shard.stats();
    assert_eq!(stats.entries, 7);
    assert!(stats.color_sets > 7 && stats.seeds > 1000 && stats.seed_locations >= stats.seeds);
    // Seeds of shared stretches have color sets of several entries.
    let ids = (0..stats.color_sets as u32).map(ColorSetId);
    let sets = shard.seed_file().read_color_sets(ids.clone()).unwrap();
    let largest = ids.map(|id| sets.entries(id).unwrap().len()).max();
    assert!(largest > Some(2));
}

/// Bins of 2,048, 4,096 and 16,384 bases keep every seed in the bin of its start, also where a
/// bin spans two contigs and for seeds that start on the first base of a bin.
#[test]
fn bin_sizes_kept() {
    let directory = tempfile::tempdir().unwrap();
    let entries = generated_entries(4);
    let inputs = write_entries(directory.path(), &entries);
    let mut on_bin_start = 0;
    for bin_bits in [11, 12, 14] {
        let output = directory.path().join(format!("bins{bin_bits}"));
        let mut options = options(directory.path(), 2);
        options.parameters.bin_bits = bin_bits;
        build_shard(&inputs, &output, &options).unwrap();
        let shard = Shard::open(&output.with_extension("jam")).unwrap();
        assert_eq!(shard.manifest().parameters.bin_bits, bin_bits);
        check_every_seed(&shard, &entries);
        let seeder = Seeder::new(options.parameters.scheme).unwrap();
        for contigs in &entries {
            let mut start = 0u64;
            for sequence in contigs {
                seeder.seeds(sequence, |seed| {
                    on_bin_start +=
                        usize::from((start + seed.position).is_multiple_of(1 << bin_bits));
                });
                start += sequence.len() as u64;
            }
        }
    }
    assert!(on_bin_start > 0);
}

#[test]
fn threads_keep_output() {
    let directory = tempfile::tempdir().unwrap();
    let entries = generated_entries(5);
    let inputs = write_entries(directory.path(), &entries);
    let [one, four] = ["one", "four"].map(|name| directory.path().join(name));
    for (output, threads) in [(&one, 1), (&four, 4)] {
        std::fs::create_dir(output).unwrap();
        let options = options(directory.path(), threads);
        build_shard(&inputs, &output.join("shard"), &options).unwrap();
    }
    for file in ["shard.jam", "shard.jamseq"] {
        let read = |output: &PathBuf| std::fs::read(output.join(file)).unwrap();
        assert!(read(&one) == read(&four), "{file}");
    }
}

fn reshard_options(directory: &Path, split: Split, copy_sequences: bool) -> ReshardOptions {
    ReshardOptions {
        split,
        copy_sequences,
        threads: 3,
        temporary_directory: directory.to_path_buf(),
    }
}

/// Checks that two shards hold the same seeds and entries, wherever their packed sequences lie.
fn assert_same_shard(one: &Path, other: &Path) {
    let [one, other] = [one, other].map(|path| Location::File(path.into()).head().unwrap());
    let placed = |manifest: &Manifest| {
        let mut manifest = manifest.clone();
        manifest.sequence_files.clear();
        for sequence in manifest
            .entries
            .iter_mut()
            .filter_map(|e| e.sequence.as_mut())
        {
            (sequence.file, sequence.meta_offset, sequence.offset) = (0, 0, 0);
        }
        manifest
    };
    assert_eq!(placed(&one.manifest), placed(&other.manifest));
}

#[test]
fn merged_equals_whole() {
    let directory = tempfile::tempdir().unwrap();
    let entries = generated_entries(6);
    let inputs = write_entries(directory.path(), &entries);
    let options = options(directory.path(), 2);
    let whole = directory.path().join("whole.jam");
    let whole_manifest = build_shard(&inputs, &whole, &options).unwrap();
    let parts: Vec<PathBuf> = [0..2, 2..3, 3..6]
        .into_iter()
        .enumerate()
        .map(|(index, range)| {
            let part = directory.path().join(format!("part{index}.jam"));
            build_shard(&inputs[range], &part, &options).unwrap();
            part
        })
        .collect();
    for copy in [false, true] {
        let merged = directory.path().join(format!("merged-{copy}"));
        let options = reshard_options(directory.path(), Split::Shards(1), copy);
        let index = reshard(&parts, &merged, &options).unwrap();
        assert_eq!(index, IndexFile::read(&merged).unwrap());
        assert_eq!(index.shards.len(), 1);
        assert_eq!(index.shards[0].entries, 6);
        let path = merged.join(&index.shards[0].file);
        assert_same_shard(&whole, &path);
        // By default the index points into the sequence files of its inputs; a copy is one new
        // file, the same as the one of a direct build.
        let shard = Shard::open(&path).unwrap();
        let files = &shard.manifest().sequence_files;
        let paths: Vec<&str> = files.iter().map(|file| file.path.as_str()).collect();
        if copy {
            assert_eq!(paths, ["shard-0000.jamseq"]);
            assert_eq!(files[0].sha256, whole_manifest.sequence_files[0].sha256);
        } else {
            assert_eq!(
                paths,
                ["../part0.jamseq", "../part1.jamseq", "../part2.jamseq"]
            );
            assert_eq!(std::fs::read_dir(&merged).unwrap().count(), 2);
        }
        shard.verify().unwrap();
        check_every_seed(&shard, &entries);
    }
}

#[test]
fn splits_equal_direct() {
    let directory = tempfile::tempdir().unwrap();
    let entries = generated_entries(7);
    let inputs = write_entries(directory.path(), &entries);
    let options = options(directory.path(), 2);
    let whole = directory.path().join("whole.jam");
    build_shard(&inputs, &whole, &options).unwrap();
    let merged = directory.path().join("merged");
    reshard(
        std::slice::from_ref(&whole),
        &merged,
        &reshard_options(directory.path(), Split::Shards(1), false),
    )
    .unwrap();
    let total = Shard::open(&whole).unwrap().manifest().seed_locations;
    for split in [Split::Shards(3), Split::MaxSeedLocations(total / 4)] {
        let output = directory.path().join(format!("split-{split:?}"));
        // The merged index is given as an index directory, so its shards are read in order.
        let options_of = reshard_options(directory.path(), split, false);
        let index = reshard(std::slice::from_ref(&merged), &output, &options_of).unwrap();
        let mut names = Vec::new();
        for (number, record) in index.shards.iter().enumerate() {
            let range = record.first_entry as usize..(record.first_entry + record.entries) as usize;
            let direct = directory
                .path()
                .join(format!("direct-{split:?}-{number}.jam"));
            build_shard(&inputs[range.clone()], &direct, &options).unwrap();
            let shard_directory = output.join(&record.file);
            assert_same_shard(&direct, &shard_directory);
            let shard = Shard::open(&shard_directory).unwrap();
            // A split of a reshard points through it into the file of the first build.
            let files = &shard.manifest().sequence_files;
            assert!(files.iter().all(|file| file.path == "../whole.jamseq"));
            check_every_seed(&shard, &entries[range]);
            let manifest = shard.manifest();
            assert_eq!(manifest.seed_locations, record.seed_locations);
            names.extend(manifest.entries.iter().map(|entry| entry.name.clone()));
            if let Split::MaxSeedLocations(limit) = split {
                assert!(record.seed_locations <= limit || record.entries == 1);
            }
        }
        let expected: Vec<_> = (0..7).map(|index| format!("entry{index}")).collect();
        assert_eq!(names, expected);
        if split == Split::Shards(3) {
            assert_eq!(index.shards.len(), 3);
            let most = index.shards.iter().map(|shard| shard.seed_locations).max();
            assert!(most.unwrap() < total / 2, "groups are balanced");
        }
    }
    let error = reshard(
        &[whole.clone(), whole.clone()],
        &directory.path().join("twice"),
        &reshard_options(directory.path(), Split::Shards(1), false),
    );
    assert!(error.unwrap_err().to_string().contains("used twice"));
}

/// Color sets switch between gaps and bitmaps with the entries of their shard: parts of 8
/// entries hold bitmaps only, a whole of 24 both. Merged parts and a split whole equal direct
/// builds, and pinned and ordinary reads of every set of the whole agree.
#[test]
fn dense_sets_resharded() {
    let directory = tempfile::tempdir().unwrap();
    let entries = generated_entries(24);
    let inputs = write_entries(directory.path(), &entries);
    let options = options(directory.path(), 2);
    let whole = directory.path().join("whole.jam");
    build_shard(&inputs, &whole, &options).unwrap();
    let parts: Vec<PathBuf> = (0..3)
        .map(|part| {
            let path = directory.path().join(format!("part{part}.jam"));
            build_shard(&inputs[8 * part..8 * part + 8], &path, &options).unwrap();
            path
        })
        .collect();
    let merged = directory.path().join("merged");
    let options_of = |split| reshard_options(directory.path(), split, false);
    let index = reshard(&parts, &merged, &options_of(Split::Shards(1))).unwrap();
    assert_same_shard(&whole, &merged.join(&index.shards[0].file));
    let split = directory.path().join("split");
    let index = reshard(
        std::slice::from_ref(&whole),
        &split,
        &options_of(Split::Shards(3)),
    );
    for (number, record) in index.unwrap().shards.iter().enumerate() {
        let range = record.first_entry as usize..(record.first_entry + record.entries) as usize;
        let direct = directory.path().join(format!("direct{number}.jam"));
        build_shard(&inputs[range], &direct, &options).unwrap();
        assert_same_shard(&direct, &split.join(&record.file));
    }
    assert_colors_agree(&Shard::open(&whole).unwrap());
}

/// Checks that pinned and ordinary reads of every multi-entry color set of `shard` agree, and
/// that the shard holds sets of both encodings, gaps and bitmaps.
fn assert_colors_agree(shard: &Shard) {
    let entries = shard.manifest().entries.len() as u32;
    let ids: Vec<ColorSetId> = (entries..shard.manifest().color_sets as u32)
        .map(ColorSetId)
        .collect();
    let read = shard.seed_file().read_color_sets(ids.clone()).unwrap();
    let pinned = shard.seed_file().extract_pinned_colors().unwrap();
    let (mut members, mut bytes, mut dense) = (Vec::new(), Vec::new(), 0);
    for (rank, &id) in ids.iter().enumerate() {
        members.clear();
        pinned.decode_into(id, &mut members).unwrap();
        assert_eq!(read.entries(id), Some(&members[..]));
        bytes.clear();
        seed_file::encode_color_set(&members, entries, &mut bytes);
        let stored = pinned.shared_bytes(rank).unwrap();
        assert_eq!(stored, bytes);
        dense += usize::from(stored[0] == 0);
    }
    assert!(dense > 0 && dense < ids.len(), "{dense} of {}", ids.len());
}

#[test]
fn forced_bucket_bits() {
    let directory = tempfile::tempdir().unwrap();
    let entries = generated_entries(3);
    let inputs = write_entries(directory.path(), &entries);
    let output = directory.path().join("shard.jam");
    let options = BuildOptions {
        bucket_bits: Some(12),
        ..options(directory.path(), 2)
    };
    let manifest = build_shard(&inputs, &output, &options).unwrap();
    assert_eq!(manifest.parameters.bucket_bits, 12);
    let shard = Shard::open(&output).unwrap();
    assert_eq!(shard.seed_file().bucket_bits(), 12);
    check_every_seed(&shard, &entries);
    let options = BuildOptions {
        bucket_bits: Some(29),
        ..options
    };
    assert!(build_shard(&inputs, &directory.path().join("bad"), &options).is_err());
}

#[test]
fn records_as_entries() {
    let directory = tempfile::tempdir().unwrap();
    let entries = generated_entries(4);
    let records: Vec<Vec<Vec<u8>>> = entries
        .iter()
        .flatten()
        .map(|contig| vec![contig.clone()])
        .collect();
    let path = directory.path().join("all.fa");
    let text = entries
        .iter()
        .enumerate()
        .map(|(entry, contigs)| fasta_text(entry, contigs));
    std::fs::write(&path, text.collect::<Vec<_>>().concat()).unwrap();
    let output = directory.path().join("shard.jam");
    let options = BuildOptions {
        singleton: true,
        ..options(directory.path(), 3)
    };
    let manifest = build_shard(&[EntryInput::from_path(path)], &output, &options).unwrap();
    assert_eq!(manifest.entries.len(), records.len());
    assert_eq!(manifest.entries[1].name, "entry1_contig0");
    check_every_seed(&Shard::open(&output).unwrap(), &records);
    let twice = directory.path().join("twice.fa");
    std::fs::write(&twice, fasta_text(0, &[records[0][0].clone()]).repeat(2)).unwrap();
    let error = build_shard(
        &[EntryInput::from_path(twice)],
        &output.with_file_name("x"),
        &options,
    );
    assert!(error.unwrap_err().to_string().contains("used twice"));
}

#[test]
fn bad_builds_cleaned() {
    let directory = tempfile::tempdir().unwrap();
    let entries = generated_entries(2);
    let mut inputs = write_entries(directory.path(), &entries);
    let output = directory.path().join("shard");
    inputs[1].name = inputs[0].name.clone();
    assert!(build_shard(&inputs, &output, &options(directory.path(), 2)).is_err());
    inputs[1].name = "other".into();
    inputs[1].path = directory.path().join("missing.fa");
    assert!(build_shard(&inputs, &output, &options(directory.path(), 2)).is_err());
    assert_eq!(std::fs::read_dir(directory.path()).unwrap().count(), 2);
    assert_eq!(
        EntryInput::from_path("x/GCF_1.2.fna.gz".into()).name,
        "GCF_1.2"
    );
}

#[test]
fn sequences_read_cached() {
    use crate::storage::{BlockCache, CacheConfig};
    let directory = tempfile::tempdir().unwrap();
    let entries = generated_entries(4);
    test_shard(directory.path(), &entries);
    let local = Location::File(directory.path().join("shard.jam"));
    let cache = BlockCache::open(&CacheConfig::new(1 << 20, 4096), runtime()).unwrap();
    let options = ShardOptions {
        cache: Some(Arc::clone(&cache)),
        ..ShardOptions::default()
    };
    let shard = Shard::open_with(&local, &options).unwrap();
    shard.verify().unwrap();
    check_every_seed(&shard, &entries);
    check_every_seed(&shard, &entries);
    let sequences = shard.sequence_path(0).unwrap();
    std::fs::rename(&sequences, directory.path().join("moved")).unwrap();
    assert!(
        Shard::open_with(&local, &options)
            .unwrap()
            .packed(0)
            .is_err()
    );
}

#[test]
fn shard_on_s3() {
    use crate::storage::{BlockCache, CacheConfig, S3Config, S3Limits};
    use crate::test_support::serve_directory;
    let directory = tempfile::tempdir().unwrap();
    let entries = generated_entries(3);
    test_shard(directory.path(), &entries);
    let (server, _) = serve_directory(directory.path());
    let endpoint = Some(server.address.as_str());
    let limits = S3Limits::default();
    let config = S3Config::new("local", endpoint, true, limits, runtime()).unwrap();
    let config = config.unsigned();
    assert!(Location::s3("s3:///shard", &config).is_err());
    assert!(Location::s3("/local/shard", &config).is_err());
    let location = Location::s3("s3://bucket/shard.jam", &config).unwrap();
    let cache = BlockCache::open(&CacheConfig::new(1 << 20, 4096), runtime()).unwrap();
    let shard = Shard::open_with(&location, &ShardOptions::default()).unwrap();
    assert!(shard.sequence_path(0).is_err());
    shard.verify().unwrap();
    let local = Shard::open(&directory.path().join("shard.jam")).unwrap();
    assert_eq!(shard.digest(), local.digest());
    // Each seed lookup is a small read, so the check reads through the cache.
    let options = ShardOptions {
        cache: Some(cache),
        ..ShardOptions::default()
    };
    let shard = Shard::open_with(&location, &options).unwrap();
    check_every_seed(&shard, &entries);
    let missing = Location::s3("s3://bucket/missing", &config).unwrap();
    assert!(Shard::open_with(&missing, &ShardOptions::default()).is_err());
}

#[test]
fn pins_read_locally() {
    use crate::storage::{S3Config, S3Limits};
    use crate::test_support::serve_directory;
    let directory = tempfile::tempdir().unwrap();
    let entries = generated_entries(3);
    let local = test_shard(directory.path(), &entries);
    let (server, asked) = serve_directory(directory.path());
    let endpoint = Some(server.address.as_str());
    let config = S3Config::new("local", endpoint, true, S3Limits::default(), runtime());
    let location = Location::s3("s3://bucket/shard.jam", &config.unwrap().unsigned()).unwrap();
    let head = local.head();
    let mut pins = part_pins(head, &Part::Sketch, Place::Ram).unwrap();
    pins.extend(part_pins(head, &Part::Locators, Place::Ssd).unwrap());
    let named = Part::Packed(Some(vec!["entry1".into()]));
    pins.extend(part_pins(head, &named, Place::Ram).unwrap());
    let plan = Plan {
        shard: local.digest().to_string(),
        memory: 0,
        disk: 0,
        pins,
    };
    let cache = directory.path().join("cache");
    plan.write(&cache).unwrap();
    for pin in &plan.pins {
        let path = plan.pin_path(&cache, pin);
        std::fs::create_dir_all(path.parent().unwrap()).unwrap();
        let bytes = std::fs::read(directory.path().join(&pin.file)).unwrap();
        let meta = pin.meta.clone().unwrap_or_default();
        let data = [
            &bytes[meta.start as usize..meta.end as usize],
            &bytes[pin.start as usize..pin.end as usize],
        ];
        std::fs::write(&path, data.concat()).unwrap();
        let etag = crate::test_support::etag_of(&bytes);
        std::fs::write(super::plan::etag_file(&path), etag).unwrap();
    }
    let options = ShardOptions {
        pins: Some(cache),
        ..ShardOptions::default()
    };
    // The head read to find the plan also opens the shard: two requests, which also check the
    // seeds file for this process, so its pins need no check read.
    let head = location.head().unwrap();
    let shard = Shard::open_with_head(&location, &options, head).unwrap();
    check_every_seed(&shard, &entries);
    let asked = asked.lock().unwrap().clone();
    assert_eq!(asked.iter().filter(|key| *key == "shard.jam").count(), 2);
    assert!(asked.contains(&"shard.jamseq".to_string()));
}

/// A shard with more buckets than partitions holds several bucket blocks per partition, and its
/// many color sets give rare ids that blocks store as escapes. Every seed must still find its
/// entry.
#[test]
fn escaped_sets_found() {
    let mut rng = rng(0xe5c);
    let shared = random_bases(&mut rng, 40_000);
    let entries: Vec<Vec<Vec<u8>>> = (0..60)
        .map(|_| {
            let mut sequence = random_bases(&mut rng, 40_000);
            for _ in 0..4 {
                let from = rng.random_range(0..38_000);
                sequence.extend_from_slice(&shared[from..from + 2_000]);
            }
            vec![sequence]
        })
        .collect();
    let directory = tempfile::tempdir().unwrap();
    let inputs = write_entries(directory.path(), &entries);
    let output = directory.path().join("shard.jam");
    let options = BuildOptions {
        bucket_bits: Some(13),
        ..options(directory.path(), 2)
    };
    build_shard(&inputs, &output, &options).unwrap();
    let shard = Shard::open(&output).unwrap();
    check_every_seed(&shard, &entries);
}

#[test]
fn sketch_only_shards() {
    let directory = tempfile::tempdir().unwrap();
    let entries = generated_entries(5);
    let inputs = write_entries(directory.path(), &entries);
    let sketch_only = |name: &str, range: std::ops::Range<usize>| {
        let output = directory.path().join(format!("{name}.jam"));
        let options = BuildOptions {
            sketch_only: true,
            ..options(directory.path(), 2)
        };
        build_shard(&inputs[range], &output, &options).unwrap();
        output
    };
    let whole = sketch_only("whole", 0..5);
    assert!(!directory.path().join("whole.jamseq").exists());
    assert!(
        Shard::open(&whole)
            .unwrap()
            .manifest()
            .sequence_files
            .is_empty()
    );
    let shard = Shard::open(&whole).unwrap();
    shard.verify().unwrap();
    assert!(!shard.seed_file().has_locators());
    assert_eq!(shard.stats().locator_bytes, 0);
    assert_eq!(shard.stats().packed_bytes, 0);
    assert!(shard.packed(0).is_err() && shard.contig_table(0).is_err());
    let full = directory.path().join("full.jam");
    build_shard(&inputs, &full, &options(directory.path(), 2)).unwrap();
    let full_sketch = Shard::open(&full).unwrap().manifest().sketch_part.clone();
    let full_bytes = std::fs::read(&full).unwrap();
    let whole_bytes = std::fs::read(&whole).unwrap();
    // The sketch part is the same as in a full shard; only the header and table differ.
    let sketch = shard.manifest().sketch_part.clone();
    assert_eq!(
        whole_bytes[sketch.start as usize..sketch.end as usize],
        full_bytes[full_sketch.start as usize..full_sketch.end as usize]
    );
    let output = directory.path().join("split");
    let options = reshard_options(directory.path(), Split::Shards(2), false);
    let index = reshard(std::slice::from_ref(&whole), &output, &options).unwrap();
    for record in &index.shards {
        let range = record.first_entry as usize..(record.first_entry + record.entries) as usize;
        let direct = sketch_only(&format!("direct-{}", record.first_entry), range);
        assert_same_shard(&direct, &output.join(&record.file));
    }
    let mixed = [whole, full];
    assert!(reshard(&mixed, &directory.path().join("mixed"), &options).is_err());
}

/// Two shards keep their contig tables within one shared budget: together they never hold more,
/// a table of each is found again, and a table larger than the budget is never kept.
#[test]
fn tables_share_budget() {
    let directory = tempfile::tempdir().unwrap();
    let entries = generated_entries(6);
    let shard = test_shard(directory.path(), &entries);
    let path = shard.sequence_path(0).unwrap().with_extension("jam");
    let bytes: Vec<usize> = (0..6)
        .map(|e| shard.contig_table(e).unwrap().memory_bytes())
        .collect();
    let open = |tables: &Arc<ContigTables>| {
        let options = ShardOptions {
            tables: Some(Arc::clone(tables)),
            ..ShardOptions::default()
        };
        Shard::open_with(&Location::File(path.clone()), &options).unwrap()
    };
    // Room for three tables of the six of each shard.
    let budget = bytes.iter().take(3).sum::<usize>() + 1;
    let tables = Arc::new(ContigTables::new(budget));
    let (one, two) = (open(&tables), open(&tables));
    for entry in 0..6 {
        for shard in [&one, &two] {
            let packed = shard.packed(entry).unwrap();
            assert_eq!(
                packed.contig_starts(),
                shard.contig_table(entry).unwrap().starts()
            );
            assert!(tables.usage() <= budget, "{} of {budget}", tables.usage());
        }
    }
    assert!(tables.usage() >= bytes[5].min(bytes[4]));
    // Each table alone takes more than this budget.
    let small = Arc::new(ContigTables::new(bytes.iter().min().unwrap() - 1));
    let shard = open(&small);
    for entry in 0..6 {
        shard.packed(entry).unwrap();
    }
    assert_eq!(small.usage(), 0);
}

#[test]
fn hit_checks_header() {
    let directory = tempfile::tempdir().unwrap();
    let entries = generated_entries(2);
    let shard = test_shard(directory.path(), &entries);
    let jam_path = shard.sequence_path(0).unwrap().with_extension("jam");
    let seq_path = shard.sequence_path(0).unwrap();
    let tables = Arc::new(ContigTables::new(8 << 20));
    let options = ShardOptions {
        tables: Some(Arc::clone(&tables)),
        ..ShardOptions::default()
    };
    let cached = Shard::open_with(&Location::File(jam_path), &options).unwrap();
    let first = cached.packed(0).unwrap();
    let mut buf = Vec::new();
    first.read(0, 0..16, &mut buf).unwrap();
    assert_eq!(buf.len(), 16);

    // Corrupt a byte in entry 0's header page while leaving its base blocks intact.
    let mut raw = std::fs::read(&seq_path).unwrap();
    raw[24] ^= 0xff;
    std::fs::write(&seq_path, &raw).unwrap();

    let err = cached
        .packed(0)
        .and_then(|packed| packed.read(0, 0..16, &mut buf))
        .unwrap_err();
    assert!(matches!(err, IndexError::Checksum(_)), "got {err:?}");
}

/// The default scheme preserves both tiers, including low-complexity and short runs.
#[test]
fn both_tiers_found() {
    let directory = tempfile::tempdir().unwrap();
    let mut random = rng(0x271e);
    let mut seq = random_bases(&mut random, 40_000);
    // Low-complexity homopolymer and dinucleotide runs produce seeds of the overflow tier.
    seq.extend(std::iter::repeat_n(b'A', 600));
    seq.extend(b"AT".repeat(200));
    // Short clean runs separated by N produce seeds, many of them in the overflow tier.
    for _ in 0..40 {
        seq.push(b'N');
        seq.extend(random_bases(&mut random, 28));
    }
    let entries = vec![vec![seq]];
    let inputs = write_entries(directory.path(), &entries);
    let output = directory.path().join("default.jam");
    let options = BuildOptions {
        parameters: Parameters::default(),
        bucket_bits: None,
        threads: 2,
        temporary_directory: directory.path().to_path_buf(),
        singleton: false,
        sketch_only: false,
        chunks: 1,
    };
    build_shard(&inputs, &output, &options).unwrap();
    let shard = Shard::open(&output).unwrap();
    shard.verify().unwrap();
    let file = shard.seed_file();
    assert!(file.main_seed_count() > 0 && file.overflow_seed_count() > 0);
    check_every_seed(&shard, &entries);
}

/// Resharding merges inputs with different bucket bits using zero spill files and matches a
/// direct single-shard build bit-for-bit.
#[test]
fn reshard_merges_mismatched_bucket_bits_without_spill() {
    let directory = tempfile::tempdir().unwrap();
    let entries = generated_entries(6);
    let inputs = write_entries(directory.path(), &entries);
    let base_opts = options(directory.path(), 2);
    let whole = directory.path().join("whole.jam");
    build_shard(&inputs, &whole, &base_opts).unwrap();
    let part_a = directory.path().join("part_a.jam");
    let part_b = directory.path().join("part_b.jam");
    build_shard(
        &inputs[0..3],
        &part_a,
        &BuildOptions {
            bucket_bits: Some(8),
            ..base_opts.clone()
        },
    )
    .unwrap();
    build_shard(
        &inputs[3..6],
        &part_b,
        &BuildOptions {
            bucket_bits: Some(12),
            ..base_opts
        },
    )
    .unwrap();
    let temp = directory.path().join("reshard-tmp");
    std::fs::create_dir(&temp).unwrap();
    let merged = directory.path().join("merged");
    let index = reshard(
        &[part_a, part_b],
        &merged,
        &reshard_options(&temp, Split::Shards(1), false),
    )
    .unwrap();
    let path = merged.join(&index.shards[0].file);
    assert_same_shard(&whole, &path);
    let shard = Shard::open(&path).unwrap();
    shard.verify().unwrap();
    check_every_seed(&shard, &entries);
    assert_eq!(std::fs::read_dir(&temp).unwrap().count(), 0);
}

/// Resharding merges inputs of different bucket bits into a direct build for a gated scheme, a
/// screen scheme and 32-mers, whose keys differ in width and tiers.
#[test]
fn reshard_merges_widths() {
    let directory = tempfile::tempdir().unwrap();
    let entries = generated_entries(4);
    let inputs = write_entries(directory.path(), &entries);
    let schemes = [
        (crate::seeds::SeedScheme::default(), (46, 49)),
        (crate::seeds::SeedScheme::for_window(21, 8), (41, 0)),
        (crate::seeds::SeedScheme::for_window(32, 7), (64, 0)),
    ];
    for (case, (scheme, (main, overflow))) in schemes.into_iter().enumerate() {
        let mut options = options(directory.path(), 2);
        options.parameters.scheme = scheme;
        let build = |name: &str, range: std::ops::Range<usize>, bucket_bits| {
            let path = directory.path().join(format!("{name}-{case}.jam"));
            let options = BuildOptions {
                bucket_bits,
                ..options.clone()
            };
            build_shard(&inputs[range], &path, &options).unwrap();
            path
        };
        let whole = build("whole", 0..4, None);
        let parts = [
            build("narrow", 0..2, Some(8)),
            build("wide", 2..4, Some(12)),
        ];
        let temp = directory.path().join(format!("reshard-tmp-{case}"));
        std::fs::create_dir(&temp).unwrap();
        let merged = directory.path().join(format!("merged-{case}"));
        let options = reshard_options(&temp, Split::Shards(1), false);
        let index = reshard(&parts, &merged, &options).unwrap();
        let path = merged.join(&index.shards[0].file);
        assert_same_shard(&whole, &path);
        let shard = Shard::open(&path).unwrap();
        let widths = shard.seed_file().widths();
        assert_eq!((widths.main, widths.overflow), (main, overflow));
        check_every_seed(&shard, &entries);
    }
}

/// Every stored key of either tier decodes to a canonical k-mer of the entries, for a gated scheme,
/// a screen scheme of 41-bit keys and 32-mers of 64-bit keys.
#[test]
fn stored_keys_decode() {
    use crate::seeds::{SeedScheme, kmers, rank_word, strand_word, unmix_key};
    let directory = tempfile::tempdir().unwrap();
    let entries = generated_entries(3);
    let inputs = write_entries(directory.path(), &entries);
    let schemes = [
        SeedScheme::default(),
        SeedScheme::for_window(21, 8),
        SeedScheme::for_window(32, 7),
    ];
    for (case, scheme) in schemes.into_iter().enumerate() {
        let (k, widths) = (usize::from(scheme.k), scheme.tier_widths());
        let mut canonical = std::collections::HashSet::new();
        for sequence in entries.iter().flatten() {
            kmers(sequence, scheme.k, |code| {
                canonical.insert(code.canonical());
            });
        }
        let mut options = options(directory.path(), 2);
        options.parameters.scheme = scheme;
        let path = directory.path().join(format!("decode-{case}.jam"));
        build_shard(&inputs, &path, &options).unwrap();
        let shard = Shard::open(&path).unwrap();
        let file = shard.seed_file();
        let mut decoded = 0;
        for overflow in [false, true] {
            let bucket_bits = match overflow {
                false => file.bucket_bits(),
                true => file.overflow_bucket_bits(),
            };
            let key_bits = widths.bits(overflow);
            let buckets: Vec<u32> = (0..1 << bucket_bits).collect();
            let mut visit = |bucket: u32, part: SketchBucket<'_>| {
                part.for_each_check(|_, check| {
                    let mixed = (u64::from(bucket) << (key_bits - bucket_bits)) | check;
                    let key = unmix_key(mixed, key_bits);
                    let word = match overflow || scheme.gate_ranks == 0 {
                        true => strand_word(key, k),
                        false => rank_word(key, k),
                    };
                    assert!(canonical.contains(&word), "{scheme:?} {word:#x}");
                    decoded += 1;
                });
                Ok(())
            };
            match (overflow, bucket_bits) {
                (_, 0) => Ok(()),
                (false, _) => file.read_sketch_buckets(&buckets, &mut visit),
                (true, _) => file.read_overflow_sketch_buckets(&buckets, &mut visit),
            }
            .unwrap();
        }
        assert_eq!(decoded, file.seed_count(), "{scheme:?}");
        assert_eq!(file.overflow_seed_count() > 0, scheme.gate_ranks > 0);
    }
}

/// Shards of different gates are not resharded together; equal gates merge across bucket widths
/// and match a direct build, overflow tier included.
#[test]
fn rejects_mixed_gates() {
    let directory = tempfile::tempdir().unwrap();
    let entries = generated_entries(4);
    let inputs = write_entries(directory.path(), &entries);
    let gated = |gate_ranks, bucket_bits| {
        let mut options = options(directory.path(), 2);
        options.parameters.scheme = crate::seeds::SeedScheme {
            gate_ranks,
            ..crate::seeds::SeedScheme::for_window(21, 25)
        };
        BuildOptions {
            bucket_bits,
            ..options
        }
    };
    let build = |name: &str, range: std::ops::Range<usize>, options: &BuildOptions| {
        let path = directory.path().join(name);
        build_shard(&inputs[range], &path, options).unwrap();
        path
    };
    let whole = build("whole.jam", 0..4, &gated(640, None));
    let low = build("low.jam", 0..2, &gated(512, Some(8)));
    let narrow = build("narrow.jam", 0..2, &gated(640, Some(8)));
    let wide = build("wide.jam", 2..4, &gated(640, Some(12)));
    let temp = directory.path().join("reshard-tmp");
    std::fs::create_dir(&temp).unwrap();
    let merge = |parts: &[PathBuf], name: &str| {
        let options = reshard_options(&temp, Split::Shards(1), false);
        reshard(parts, &directory.path().join(name), &options)
    };
    let mixed = merge(&[low, wide.clone()], "mixed");
    assert!(matches!(mixed, Err(IndexError::Input(_))), "{mixed:?}");
    let index = merge(&[narrow, wide], "merged").unwrap();
    let path = directory.path().join("merged").join(&index.shards[0].file);
    assert_same_shard(&whole, &path);
    let shard = Shard::open(&path).unwrap();
    assert_eq!(shard.manifest().parameters.scheme.gate_ranks, 640);
    assert!(shard.seed_file().overflow_seed_count() > 0);
    check_every_seed(&shard, &entries);
}

/// Resharding splits mismatched-bucket-bits inputs across multiple shards with copied sequences
/// and publishes outputs whose permissions match normal umask creation rather than 0700/0600.
#[test]
fn reshard_splits_mismatched_bucket_bits_and_honors_umask() {
    let directory = tempfile::tempdir().unwrap();
    let entries = generated_entries(6);
    let inputs = write_entries(directory.path(), &entries);
    let base_opts = options(directory.path(), 2);
    let part_a = directory.path().join("part_a.jam");
    let part_b = directory.path().join("part_b.jam");
    build_shard(
        &inputs[0..3],
        &part_a,
        &BuildOptions {
            bucket_bits: Some(8),
            ..base_opts.clone()
        },
    )
    .unwrap();
    build_shard(
        &inputs[3..6],
        &part_b,
        &BuildOptions {
            bucket_bits: Some(12),
            ..base_opts
        },
    )
    .unwrap();
    let temp = directory.path().join("reshard-split-tmp");
    std::fs::create_dir(&temp).unwrap();
    let split_dir = directory.path().join("split");
    let index = reshard(
        &[part_a, part_b],
        &split_dir,
        &reshard_options(&temp, Split::Shards(2), true),
    )
    .unwrap();
    assert_eq!(index.shards.len(), 2);
    let mut covered = 0usize;
    for record in &index.shards {
        let shard_path = split_dir.join(&record.file);
        let shard = Shard::open(&shard_path).unwrap();
        shard.verify().unwrap();
        let start = record.first_entry as usize;
        let end = start + record.entries as usize;
        check_every_seed(&shard, &entries[start..end]);
        covered += record.entries as usize;
    }
    assert_eq!(covered, entries.len());
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        let probe = directory.path().join("umask-probe-dir");
        std::fs::create_dir(&probe).unwrap();
        let expected_mode = std::fs::metadata(&probe).unwrap().permissions().mode() & 0o777;
        let actual_mode = std::fs::metadata(&split_dir).unwrap().permissions().mode() & 0o777;
        assert_eq!(actual_mode, expected_mode);
    }
}

/// Seed schemes of every key width: gates of 768 and 512 ranks (main keys of 46 and 45 bits,
/// overflow keys of 49), the screen scheme (41 bits) and ungated 32-mers (64 bits).
fn width_schemes() -> [(SeedScheme, (u32, u32)); 4] {
    let gated = |gate_ranks| SeedScheme {
        gate_ranks,
        ..SeedScheme::default()
    };
    [
        (gated(768), (46, 49)),
        (gated(512), (45, 49)),
        (SeedScheme::for_window(21, 8), (41, 0)),
        (SeedScheme::for_window(32, 7), (64, 0)),
    ]
}

/// At every key width, merging and splitting match direct builds with both color encodings.
/// Searches, screens and pinned color reads agree with ordinary reads.
#[test]
fn formats_agree() {
    let directory = tempfile::tempdir().unwrap();
    let entries = generated_entries(12);
    let inputs = write_entries(directory.path(), &entries);
    let contig = &entries[7][1];
    let query = contig[1_000..9_000].to_vec();
    let assembly = directory.path().join("assembly.fa");
    let copy = with_substitutions(&mut rng(7), contig, 0.995);
    std::fs::write(&assembly, [&b">copy\n"[..], &copy, b"\n"].concat()).unwrap();
    for (case, (scheme, (main, overflow))) in width_schemes().into_iter().enumerate() {
        for sketch_only in [false, true] {
            let mut options = options(directory.path(), 2);
            options.parameters.scheme = scheme;
            options.parameters.bin_bits = 12;
            options.sketch_only = sketch_only;
            let path = |name: &str| {
                directory
                    .path()
                    .join(format!("{name}-{case}-{sketch_only}"))
            };
            let build = |name: &str, range: std::ops::Range<usize>, bucket_bits| {
                let options = BuildOptions {
                    bucket_bits,
                    ..options.clone()
                };
                build_shard(&inputs[range], &path(name), &options).unwrap();
                path(name).with_extension("jam")
            };
            let whole = build("whole", 0..12, None);
            let parts = [
                build("narrow", 0..5, Some(8)),
                build("wide", 5..12, Some(12)),
            ];
            let resharded = |inputs: &[PathBuf], name: &str, shards| {
                let options = reshard_options(directory.path(), Split::Shards(shards), false);
                let index = reshard(inputs, &path(name), &options).unwrap();
                let shard = |record: &ShardRecord| path(name).join(&record.file);
                (index.shards.iter())
                    .map(|record| (shard(record), record.first_entry as usize, record.entries))
                    .collect::<Vec<_>>()
            };
            let merged = resharded(&parts, "merged", 1).remove(0).0;
            assert_same_shard(&whole, &merged);
            for (split, first, count) in resharded(std::slice::from_ref(&whole), "split", 2) {
                let direct = build(
                    &format!("direct{first}"),
                    first..first + count as usize,
                    None,
                );
                assert_same_shard(&direct, &split);
            }
            let [whole, merged] = [whole, merged].map(|path| Shard::open(&path).unwrap());
            let widths = whole.seed_file().widths();
            assert_eq!((widths.main, widths.overflow), (main, overflow));
            assert_colors_agree(&whole);
            if sketch_only {
                continue;
            }
            let searched = |shard: &Shard| {
                let (summary, events) =
                    search_events(shard, &query, false, &search_config(2), false);
                assert!(events.contains_key(&7), "{case}: {events:?}");
                (without_times(summary), format!("{events:?}"))
            };
            assert_eq!(searched(&merged), searched(&whole), "{case}");
            let screened = |shard: &Shard| {
                let screener = Screener::new(shard, ScreenConfig::default()).unwrap();
                let mut reported = Vec::new();
                let sink = &mut |report| {
                    reported.push(report);
                    Ok(())
                };
                screener
                    .screen_assembly(&assembly, "assembly", no_stop(), sink)
                    .unwrap();
                assert!(!reported.is_empty(), "{case}");
                serde_json::to_string(&reported).unwrap()
            };
            assert_eq!(screened(&merged), screened(&whole), "{case}");
            options.parameters.page_bits = 16;
            options.parameters.locator_page_bits = 16;
            let uniform = path("uniform");
            build_shard(&inputs, &uniform, &options).unwrap();
            let uniform = Shard::open(&uniform.with_extension("jam")).unwrap();
            assert_eq!(screened(&uniform), screened(&whole), "{case}");
            assert_eq!(searched(&uniform), searched(&whole), "{case}");
        }
    }
}

/// Damage in the manifest, packed metadata or color sets is detected on read.
#[test]
fn shard_damage_found() {
    let directory = tempfile::tempdir().unwrap();
    let mut entries = generated_entries(12);
    // The runs push the contig table past 4 KiB.
    entries[0][0].extend(b"AN".repeat(2_000));
    let inputs = write_entries(directory.path(), &entries);
    let mut options = options(directory.path(), 2);
    options.parameters.bin_bits = 12;
    let path = directory.path().join("shard.jam");
    build_shard(&inputs, &path, &options).unwrap();
    let opened = || Shard::open(&path);
    let shard = opened().unwrap();
    let packed = shard.sequence_path(0).unwrap();
    let offset = shard.manifest().entries[0]
        .sequence
        .as_ref()
        .unwrap()
        .meta_offset;
    let manifest = shard.seed_file().manifest_range();
    let colors = shard.seed_file().color_set_bytes().unwrap();
    let ids: Vec<ColorSetId> = (12..shard.manifest().color_sets as u32)
        .map(ColorSetId)
        .collect();
    drop(shard);
    let damaged = |file: &Path, at: u64, found: &dyn Fn() -> bool| {
        let original = std::fs::read(file).unwrap();
        let mut bytes = original.clone();
        bytes[at as usize] ^= 1;
        std::fs::write(file, &bytes).unwrap();
        assert!(found(), "{} byte {at}", file.display());
        std::fs::write(file, &original).unwrap();
    };
    damaged(&path, manifest.start + 5, &|| opened().is_err());
    damaged(&packed, offset + 30, &|| {
        opened().unwrap().packed(0).is_err()
    });
    damaged(&packed, offset + 4_200, &|| {
        opened().unwrap().packed(0).is_err()
    });
    damaged(&path, colors.end - 1, &|| {
        let shard = opened().unwrap();
        shard.seed_file().read_color_sets(ids.clone()).is_err()
    });
    let shard = opened().unwrap();
    assert!(shard.packed(0).is_ok());
    assert!(shard.seed_file().read_color_sets(ids.clone()).is_ok());
}
