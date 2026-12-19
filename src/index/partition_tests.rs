//! Tests of sequence-only shard plans: profiles, inverted lists, invariance under names and
//! input order, mosaic neighbours, and minimax cuts on two loads.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::*;
use crate::seeds::reverse_complement;
use crate::test_support::{random_bases, rng, with_substitutions};
use rand::RngExt;
use rand::rngs::StdRng;
use std::collections::{BTreeMap, BTreeSet};

/// Every canonical k-mer hash of `sequences`, one entry, with its first window.
fn brute_hashes(sequences: &[&[u8]]) -> (BTreeMap<u64, u32>, u64) {
    let (mut hashes, mut offset, mut kmers) = (BTreeMap::new(), 0u64, 0u64);
    for sequence in sequences {
        let k = KEY_BASES as usize;
        for start in 0..sequence.len().saturating_sub(k - 1) {
            let word = &sequence[start..start + k];
            if !word.iter().all(|&base| base_code(base).is_some()) {
                continue;
            }
            let code = |bases: &[u8]| {
                (bases.iter()).fold(0u64, |code, &base| {
                    code << 2 | u64::from(base_code(base).unwrap())
                })
            };
            let hash = mix_key(code(word).min(code(&reverse_complement(word))));
            let window = ((offset + start as u64) >> WINDOW_BITS) as u32;
            hashes.entry(hash).or_insert(window);
            kmers += 1;
        }
        offset += sequence.len() as u64;
    }
    (hashes, kmers)
}

/// The profile of these records as one entry.
fn profile_of(sequences: &[&[u8]], records: bool) -> Profile {
    let mut profiler = Profiler::new(records);
    for sequence in sequences {
        profiler.add(sequence);
    }
    profiler.finish()
}

/// Profiles hold the bottom sketch and the witnesses of all canonical k-mers, ambiguous ones
/// left out, and a digest that names, record order and strands do not change.
#[test]
fn profiles_hash_exact() {
    let mut random = rng(0x9a01);
    let mut first = random_bases(&mut random, 40_000);
    first[1_000..1_010].copy_from_slice(b"NNNNNNNNNN");
    let second = random_bases(&mut random, 9_000).to_ascii_lowercase();
    for records in [false, true] {
        let profile = profile_of(&[&first, &second], records);
        let (hashes, kmers) = brute_hashes(&[&first, &second]);
        let capacity = if records {
            RECORD_HASHES
        } else {
            SAMPLE_HASHES
        };
        let bottom: Vec<u64> = hashes.keys().copied().take(capacity).collect();
        assert_eq!(profile.sketch, bottom);
        assert_eq!(
            (profile.kmers, profile.bases, profile.contigs),
            (kmers, 49_000, 2)
        );
        if records {
            let witnesses: Vec<(u64, u32)> = (hashes.iter())
                .filter(|&(&hash, _)| hash < WITNESS_LIMIT)
                .map(|(&hash, &window)| (hash, window))
                .collect();
            let found: Vec<(u64, u32)> = (profile.witnesses.iter().copied())
                .zip(profile.windows.iter().copied())
                .collect();
            assert_eq!(found, witnesses);
        }
    }
    let digest = |sequences: &[&[u8]]| profile_of(sequences, false).digest;
    let reversed = reverse_complement(&first);
    assert_eq!(digest(&[&first, &second]), digest(&[&second, &reversed]));
    assert_ne!(digest(&[&first, &second]), digest(&[&first]));
    let short = profile_of(&[b"ACGTACGTACGTACGTACGTACGT"], true);
    assert_eq!(
        short.witnesses.len(),
        1,
        "a record without witnesses keeps one"
    );
}

/// Inverted lists hold each key's owners once, ascending, whatever repeats an owner has.
#[test]
fn inverted_runs_exact() {
    let mut random = rng(0x9a02);
    let pool: Vec<u64> = (0..300).map(|_| random.random()).collect();
    let keys: Vec<Vec<u64>> = (0..500)
        .map(|_| {
            let count = random.random_range(0..40);
            (0..count)
                .map(|_| pool[random.random_range(0..pool.len())])
                .collect()
        })
        .collect();
    let index = Inverted::new(keys.len(), |owner| &keys[owner][..]).unwrap();
    for &hash in &pool {
        let owners: Vec<u32> = index.postings[index.run(hash)]
            .iter()
            .map(|&posting| owner_of(posting))
            .collect();
        let expected: Vec<u32> = (0..keys.len() as u32)
            .filter(|&owner| keys[owner as usize].contains(&hash))
            .collect();
        assert_eq!(owners, expected);
    }
    assert!(index.run(random.random()).is_empty());
}

/// Samples of eight communities: each draws most of its contigs from the genomes of its
/// community, so samples of one community share much of their sequence.
fn community_samples(random: &mut StdRng, samples: usize) -> Vec<Vec<Vec<u8>>> {
    let communities: Vec<Vec<Vec<u8>>> = (0..8)
        .map(|_| (0..6).map(|_| random_bases(random, 30_000)).collect())
        .collect();
    (0..samples)
        .map(|_| {
            let community = &communities[random.random_range(0..communities.len())];
            let mut contigs = Vec::new();
            for genome in community {
                if random.random_range(0..3) > 0 {
                    contigs.push(with_substitutions(random, genome, 0.99));
                }
            }
            let novel = random.random_range(5_000..80_000);
            contigs.push(random_bases(random, novel));
            contigs
        })
        .collect()
}

/// Named records of one FASTA file, and the file name with its records.
type Records = Vec<(String, Vec<u8>)>;
type FastaFile = (String, Records);

/// Writes each file under `directory` and returns their paths.
fn write_files(directory: &Path, entries: &[FastaFile]) -> Vec<PathBuf> {
    (entries.iter())
        .map(|(file, records)| {
            let mut text = Vec::new();
            for (name, bases) in records {
                text.extend(format!(">{name} sample\n").bytes());
                text.extend_from_slice(bases);
                text.push(b'\n');
            }
            let path = directory.join(file);
            std::fs::write(&path, text).unwrap();
            path
        })
        .collect()
}

/// A random permutation of `0..count`.
fn shuffled(random: &mut StdRng, count: usize) -> Vec<usize> {
    let mut order: Vec<usize> = (0..count).collect();
    for at in (1..count).rev() {
        order.swap(at, random.random_range(0..=at));
    }
    order
}

/// The content of each planned shard, as the ids that `content` gives each entry's source.
fn shard_contents(plan: &Partition, content: impl Fn(&Source) -> usize) -> Vec<Vec<usize>> {
    let mut shards = vec![Vec::new(); plan.summary.shards];
    for entry in &plan.entries {
        shards[entry.shard].push(content(&entry.source));
    }
    shards
}

/// Plans depend on sequences alone: shuffled input files under other names, or shuffled records
/// under other names, give the same groups in the same order and the same cuts.
#[test]
fn shuffled_names_invariant() {
    let mut random = rng(0x9a03);
    let directory = tempfile::tempdir().unwrap();
    let samples = community_samples(&mut random, 36);
    let options = PartitionOptions {
        records: false,
        split: PartitionSplit::Shards(4),
        threads: 2,
    };
    let mut planned = Vec::new();
    for (run, prefix) in ["sample", "renamed"].into_iter().enumerate() {
        let order = match run {
            0 => (0..samples.len()).collect(),
            _ => shuffled(&mut random, samples.len()),
        };
        let entries: Vec<FastaFile> = (order.iter())
            .map(|&content| {
                let file = format!("{prefix}{}.fa", random.random::<u32>());
                let records = (samples[content].iter().enumerate())
                    .map(|(at, bases)| (format!("{prefix}{content}_{at}"), bases.clone()))
                    .collect();
                (file, records)
            })
            .collect();
        let paths = write_files(directory.path(), &entries);
        let plan = partition(&paths, &options).unwrap();
        assert!(plan.summary.edges > 0 && plan.summary.groups < samples.len());
        planned.push(shard_contents(&plan, |source| order[source.file]));
        let output = directory.path().join(format!("plan{run}"));
        plan.write(&output).unwrap();
        let listed = std::fs::read_to_string(output.join("shard-000.list")).unwrap();
        assert_eq!(listed.lines().count(), plan.summary.per_shard[0].entries);
        assert!(output.join("partition.json").exists());
        assert!(plan.write(&output).is_err(), "an existing plan stays");
    }
    assert_eq!(planned[0], planned[1]);
    let records: Records = (samples.iter().flatten().enumerate())
        .map(|(at, bases)| (format!("record{at}"), bases.clone()))
        .collect();
    let options = PartitionOptions {
        records: true,
        ..options
    };
    let mut assigned = Vec::new();
    for run in 0..2 {
        let order = match run {
            0 => (0..records.len()).collect(),
            _ => shuffled(&mut random, records.len()),
        };
        let renamed: Records = (order.iter())
            .map(|&content| {
                (
                    format!("x{run}_{}", random.random::<u16>()),
                    records[content].1.clone(),
                )
            })
            .collect();
        let paths = write_files(directory.path(), &[(format!("all{run}.fa"), renamed)]);
        let plan = partition(&paths, &options).unwrap();
        assigned.push(shard_contents(&plan, |source| order[source.record]));
    }
    assert_eq!(assigned[0], assigned[1]);
}

/// Plasmids of 50 to 200 kb with random backbones, and cassettes of 2 to 10 kb that each sit in
/// three or four of them, some reversed: the plasmids and the carriers of each cassette.
fn mosaic_plasmids(random: &mut StdRng, plasmids: usize) -> (Vec<Vec<u8>>, Vec<Vec<usize>>) {
    let mut sequences: Vec<Vec<u8>> = (0..plasmids)
        .map(|_| {
            let length = random.random_range(50_000..200_000);
            random_bases(random, length)
        })
        .collect();
    let mut families = Vec::new();
    let mut free: Vec<usize> = shuffled(random, plasmids);
    while free.len() >= 4 && families.len() < plasmids / 5 {
        let length = random.random_range(2_000..10_000);
        let cassette = random_bases(random, length);
        let carriers: Vec<usize> = free.split_off(free.len() - random.random_range(3..=4));
        for &carrier in &carriers {
            let copy = match random.random_range(0..2) {
                0 => reverse_complement(&cassette),
                _ => cassette.clone(),
            };
            let at = random.random_range(0..sequences[carrier].len());
            sequences[carrier].splice(at..at, copy);
        }
        families.push(carriers);
    }
    (sequences, families)
}

/// Whether the carriers of a family lie within one stretch of the order no longer than the
/// family and one entry more.
fn together(place: &[usize], family: &[usize]) -> bool {
    let spots: Vec<usize> = family.iter().map(|&entry| place[entry]).collect();
    let span = spots.iter().max().unwrap() - spots.iter().min().unwrap();
    span <= family.len()
}

/// Carriers of a cassette of 2 to 10 kb inside plasmids of 50 to 200 kb lie side by side in the
/// plan, though their whole-plasmid sketches barely overlap.
#[test]
fn cassettes_sit_together() {
    let mut random = rng(0x9a04);
    let (sequences, families) = mosaic_plasmids(&mut random, 120);
    let profiles: Vec<Profile> = (sequences.par_iter())
        .map(|sequence| profile_of(&[sequence], true))
        .collect();
    let plan = plan_profiles(&profiles, true, PartitionSplit::Shards(3)).unwrap();
    let mut place = vec![0usize; profiles.len()];
    for (at, &entry) in plan.order.iter().enumerate() {
        place[entry as usize] = at;
    }
    let near = families
        .iter()
        .filter(|family| together(&place, family))
        .count();
    let input: Vec<usize> = (0..profiles.len()).collect();
    let near_input = families
        .iter()
        .filter(|family| together(&input, family))
        .count();
    eprintln!(
        "cassette families side by side: {near} of {} planned, {near_input} in input order, {} \
         edges",
        families.len(),
        plan.edges
    );
    assert!(
        near * 10 >= families.len() * 9,
        "{near} of {}",
        families.len()
    );
    let shard_of = |entry: usize| {
        plan.shards
            .iter()
            .position(|range| range.contains(&place[entry]))
    };
    let split = (families.iter())
        .filter(|family| {
            family
                .iter()
                .any(|&entry| shard_of(entry) != shard_of(family[0]))
        })
        .count();
    assert!(split <= 2, "{split} families split over shards");
}

/// Gut-like small samples and soil-like large samples with denser seeds, in two blocks: the cut
/// keeps every shard within 10% of the mean in both bytes and seed locations.
#[test]
fn dual_cut_balanced() {
    let mut random = rng(0x9a05);
    let mut loads: Vec<Load> = Vec::new();
    for _ in 0..240 {
        let bytes = random.random_range(40_000_000..120_000_000u64);
        let density = random.random_range(95..105u64);
        loads.push([bytes, bytes / 10 * density / 100]);
    }
    for _ in 0..60 {
        let bytes = random.random_range(200_000_000..700_000_000u64);
        let density = random.random_range(103..113u64);
        loads.push([bytes, bytes / 10 * density / 100]);
    }
    let links = vec![0u64; loads.len()];
    for shards in [4, 8] {
        let ranges = balanced_cut(&loads, &links, shards, [u64::MAX; 2]);
        assert_eq!(ranges.len(), shards);
        assert_eq!((ranges[0].start, ranges[shards - 1].end), (0, loads.len()));
        for side in 0..2 {
            let sums: Vec<u64> = (ranges.iter())
                .map(|range| loads[range.clone()].iter().map(|load| load[side]).sum())
                .collect();
            let mean = sums.iter().sum::<u64>() as f64 / shards as f64;
            let worst = (sums.iter())
                .map(|&sum| (sum as f64 / mean - 1.0).abs())
                .fold(0.0, f64::max);
            eprintln!("{shards} shards, load {side}: largest deviation {worst:.4} of the mean");
            assert!(worst <= 0.10, "{shards} shards, load {side}: {sums:?}");
        }
    }
}

/// With one load, the cut reaches the same smallest maximum as the minimax cut of a reshard.
#[test]
fn single_load_minimax() {
    let mut random = rng(0x9a06);
    for round in 0..40 {
        let count = random.random_range(1..60);
        let weights: Vec<u64> = (0..count)
            .map(|_| match random.random_range(0..4) {
                0 => random.random_range(1..100_000),
                _ => random.random_range(1..1_000),
            })
            .collect();
        let loads: Vec<Load> = weights.iter().map(|&weight| [0, weight]).collect();
        let links = vec![0u64; count];
        for shards in [1, 2, 3, 7, 16]
            .into_iter()
            .filter(|&shards| shards <= count)
        {
            let split =
                super::super::reshard::split_groups(&weights, crate::index::Split::Shards(shards));
            let largest = |ranges: &[Range<usize>]| {
                (ranges.iter())
                    .map(|range| weights[range.clone()].iter().sum::<u64>())
                    .max()
                    .unwrap()
            };
            let ranges = balanced_cut(&loads, &links, shards, [u64::MAX; 2]);
            assert_eq!(ranges.len(), shards, "round {round}");
            assert!(ranges.iter().all(|range| !range.is_empty()));
            assert_eq!(largest(&ranges), largest(&split.unwrap()), "round {round}");
        }
    }
}

/// Where several cuts are about as even, the cut falls at the weakest link; a weak link far from
/// the even share does not pull it.
#[test]
fn cut_prefers_weak() {
    // A heavy first entry leaves two cuts with the smallest maximum, 17 and 18.
    let mut loads = vec![[10u64, 10u64]; 40];
    loads[0] = [60, 60];
    for (weak, expected) in [(17, 17), (18, 18), (10, 17)] {
        let mut links = vec![100u64; 40];
        links[weak] = 1;
        let ranges = balanced_cut(&loads, &links, 2, [u64::MAX; 2]);
        assert_eq!(ranges, [0..expected, expected..40], "weak link at {weak}");
    }
}

/// A byte cap bounds every shard but the one of a larger entry, with as few shards as it takes.
#[test]
fn byte_cap_holds() {
    let mut random = rng(0x9a07);
    let mut loads: Vec<Load> = (0..200)
        .map(|_| [random.random_range(1..1_000), random.random_range(1..1_000)])
        .collect();
    loads[77] = [9_000, 10];
    let cap = 5_000;
    let shards = greedy_shards(&loads, cap);
    let ranges = balanced_cut(&loads, &vec![0; loads.len()], shards, [cap, u64::MAX]);
    assert_eq!(ranges.len(), shards);
    for range in ranges {
        let bytes: u64 = loads[range.clone()].iter().map(|load| load[0]).sum();
        assert!(bytes <= cap || range == (77..78), "{range:?} holds {bytes}");
    }
    let total: u64 = loads.iter().map(|load| load[0]).sum();
    assert!(shards as u64 <= total.div_ceil(cap) + 2);
}

/// Grown groups keep within their caps, start fresh where no link leads on, and place every
/// owner once; the seeds order fresh starts.
#[test]
fn groups_grow_capped() {
    // Owners 0-3 form a chain of links, owner 4 links to 3 only, 5 and 6 stand alone.
    let pairs = [(0u32, 1u32, 50u64), (1, 2, 40), (2, 3, 30), (3, 4, 20)];
    let keys: Vec<Vec<u64>> = (0..7u64)
        .map(|owner| {
            let linked = pairs
                .iter()
                .filter(|&&(low, high, _)| u64::from(low) == owner || u64::from(high) == owner);
            linked
                .flat_map(|&(low, high, _)| {
                    [
                        u64::from(low) << 32 | u64::from(high),
                        u64::from(low) << 40 | u64::from(high),
                    ]
                })
                .collect()
        })
        .collect();
    let score = |low: u32, high: u32| {
        (pairs.iter())
            .find(|&&(a, b, _)| (a, b) == (low, high))
            .map_or(0, |&(.., score)| score)
    };
    let links = link_owners(7, |owner| &keys[owner][..], |_| None, score);
    assert_eq!(links.edges.len(), 2 * pairs.len());
    let sizes = vec![(10u64, 1u64); 7];
    let wide = GroupCaps {
        bases: 1_000,
        entries: 100,
    };
    let order = grow_groups(&links, &sizes, [6, 5, 4, 3, 2, 1, 0], wide);
    assert_eq!(
        order,
        [(6, 0), (5, 0), (4, 0), (3, 20), (2, 30), (1, 40), (0, 50)]
    );
    let narrow = GroupCaps {
        bases: 20,
        entries: 100,
    };
    let Grown { order, groups } = grow_counted(&links, &sizes, 0..7, narrow);
    assert_eq!(
        order,
        [(0, 0), (1, 50), (2, 40), (3, 30), (4, 20), (5, 0), (6, 0)]
    );
    assert_eq!(
        groups, 5,
        "two groups start past full ones, on links 40 and 20"
    );
    let wide_groups = grow_counted(&links, &sizes, [6, 5, 4, 3, 2, 1, 0], wide).groups;
    assert_eq!(wide_groups, 3);
    let placed: BTreeSet<u32> = order.iter().map(|&(owner, _)| owner).collect();
    assert_eq!(placed.len(), 7);
}

/// Splitting inputs across saved profile files and merging them gives the exact same shard plan
/// as partitioning the inputs directly, in both sample and record modes.
#[test]
fn profiles_match_direct() {
    let dir = tempfile::tempdir().unwrap();
    let mut random = rng(0x5a7e);
    let mut paths = Vec::new();
    let base_a = random_bases(&mut random, 4_000);
    let base_b = random_bases(&mut random, 4_000);
    for index in 0..6 {
        let root = if index % 2 == 0 { &base_a } else { &base_b };
        let path = dir.path().join(format!("s{index}.fa"));
        let seq = with_substitutions(&mut random, root, 0.99);
        std::fs::write(
            &path,
            format!(">c{index}\n{}\n", std::str::from_utf8(&seq).unwrap()),
        )
        .unwrap();
        paths.push(path);
    }
    for records in [false, true] {
        let options = PartitionOptions {
            records,
            split: PartitionSplit::Shards(2),
            threads: 2,
        };
        let direct = partition(&paths, &options).unwrap();
        let part_a = dir.path().join(format!("a-{records}.jamp"));
        let part_b = dir.path().join(format!("b-{records}.jamp"));
        write_profiles(&paths[..3], records, 2, &part_a).unwrap();
        write_profiles(&paths[3..], records, 2, &part_b).unwrap();
        let merged = partition_profiles(&[part_a, part_b], &options).unwrap();
        assert_eq!(merged.paths, direct.paths);
        assert_eq!(merged.entries, direct.entries);
        assert_eq!(merged.summary.groups, direct.summary.groups);
        assert_eq!(merged.summary.edges, direct.summary.edges);
        assert_eq!(merged.summary.cut_links, direct.summary.cut_links);
    }
}

/// Batches saved in two directories that each hold their own `sample.fa` keep both files apart
/// when a third directory merges them, in sample and record plans alike.
#[test]
fn profile_paths_absolute() {
    let root = tempfile::tempdir().unwrap();
    let mut random = rng(0x9a08);
    let sides = [root.path().join("a"), root.path().join("b")];
    let merge = root.path().join("c");
    let mut contents = Vec::new();
    for side in &sides {
        std::fs::create_dir(side).unwrap();
        let records: Records = (0..3)
            .map(|at| (format!("r{at}"), random_bases(&mut random, 3_000)))
            .collect();
        write_files(side, &[("sample.fa".into(), records.clone())]);
        contents.push(records);
    }
    std::fs::create_dir(&merge).unwrap();
    let relative = [PathBuf::from("sample.fa")];
    for records in [false, true] {
        let saved: Vec<PathBuf> = (sides.iter().enumerate())
            .map(|(at, side)| {
                let output = merge.join(format!("{at}-{records}.jamp"));
                save_profiles(side, &relative, records, 2, &output).unwrap();
                output
            })
            .collect();
        let options = PartitionOptions {
            records,
            split: PartitionSplit::Shards(2),
            threads: 2,
        };
        let plan = partition_profiles(&saved, &options).unwrap();
        let absolute: Vec<PathBuf> = sides.iter().map(|side| side.join("sample.fa")).collect();
        assert_eq!(plan.paths, absolute);
        let output = merge.join(format!("plan-{records}"));
        plan.write(&output).unwrap();
        let mut listed: Vec<(PathBuf, usize)> = Vec::new();
        if records {
            let text = std::fs::read_to_string(output.join("assignments.tsv")).unwrap();
            for line in text.lines().skip(1) {
                let fields: Vec<&str> = line.split('\t').collect();
                let (file, record) = (
                    PathBuf::from(fields[2]),
                    fields[3].parse::<usize>().unwrap(),
                );
                let side = absolute.iter().position(|path| *path == file).unwrap();
                assert_eq!(fields[4], contents[side][record].0);
                listed.push((file, record));
            }
        } else {
            for shard in 0..plan.summary.shards {
                let list = output.join(format!("shard-{shard:03}.list"));
                let text = std::fs::read_to_string(list).unwrap();
                listed.extend(text.lines().map(|line| (PathBuf::from(line), 0)));
            }
        }
        listed.sort_unstable();
        let per_file = if records { 3 } else { 1 };
        let expected: Vec<(PathBuf, usize)> = (absolute.iter())
            .flat_map(|path| (0..per_file).map(move |record| (path.clone(), record)))
            .collect();
        assert_eq!(listed, expected, "each source once, records {records}");
    }
    let tabbed = [PathBuf::from("bad\tname.fa")];
    let refused = save_profiles(&sides[0], &tabbed, false, 1, &merge.join("bad.jamp"));
    assert!(matches!(refused, Err(IndexError::Input(_))));
    assert!(!merge.join("bad.jamp").exists());
    let options = PartitionOptions {
        records: false,
        split: PartitionSplit::Shards(1),
        threads: 1,
    };
    let broken = [root.path().join("line\nbreak.fa")];
    assert!(matches!(
        partition(&broken, &options),
        Err(IndexError::Input(_))
    ));
}

/// Saved profiles decode within a byte bound: a smaller bound, a cut file, a count past
/// `MAX_OWNERS` and another mode fail, and a save never replaces a file or leaves one behind.
#[test]
fn profile_files_bounded() {
    let directory = tempfile::tempdir().unwrap();
    let mut random = rng(0x9a09);
    let entries: Vec<FastaFile> = (0..4)
        .map(|at| {
            let records = vec![(format!("c{at}"), random_bases(&mut random, 5_000))];
            (format!("s{at}.fa"), records)
        })
        .collect();
    let paths = write_files(directory.path(), &entries);
    let saved = directory.path().join("batch.jamp");
    assert_eq!(
        save_profiles(directory.path(), &paths, false, 2, &saved).unwrap(),
        4
    );
    let mut full = Loaded::default();
    let mut left = MAX_PROFILE_BYTES;
    full.read(&saved, false, &mut left).unwrap();
    assert_eq!((&full.paths, full.sources.len()), (&paths, 4));
    let bytes = std::fs::read(&saved).unwrap();
    let decoded = zstd::stream::decode_all(&bytes[4..]).unwrap().len() as u64;
    let mut exact = decoded;
    Loaded::default().read(&saved, false, &mut exact).unwrap();
    assert_eq!(exact, 0);
    // Cumulative limit across two files: one fits, a second pushes past `2 * decoded - 1`.
    let mut both = Loaded::default();
    let mut cum = decoded * 2 - 1;
    both.read(&saved, false, &mut cum).unwrap();
    let second = both.read(&saved, false, &mut cum);
    assert!(matches!(second, Err(IndexError::Format(_))), "{second:?}");
    let mut short = decoded - 1;
    let over = Loaded::default().read(&saved, false, &mut short);
    assert!(matches!(over, Err(IndexError::Format(_))), "{over:?}");
    let cut = directory.path().join("cut.jamp");
    std::fs::write(&cut, &bytes[..bytes.len() - 8]).unwrap();
    let mut left = MAX_PROFILE_BYTES;
    assert!(Loaded::default().read(&cut, false, &mut left).is_err());
    let mut left = MAX_PROFILE_BYTES;
    let other = Loaded::default().read(&saved, true, &mut left);
    assert!(matches!(other, Err(IndexError::Input(_))));
    // Relative paths inside a profile file are refused on import.
    let rel_head = ProfileHead {
        records: false,
        paths: vec![PathBuf::from("relative.fa")],
        entries: 0,
    };
    let mut rel_bytes = PROFILE_MAGIC.to_vec();
    let mut rel_stream = zstd::stream::Encoder::new(&mut rel_bytes, 3).unwrap();
    let mut save_left = MAX_PROFILE_BYTES;
    write_frame(&mut rel_stream, &rel_head, &saved, &mut save_left).unwrap();
    rel_stream.finish().unwrap();
    let rel_file = directory.path().join("rel.jamp");
    std::fs::write(&rel_file, &rel_bytes).unwrap();
    let mut left = MAX_PROFILE_BYTES;
    let rel_err = Loaded::default().read(&rel_file, false, &mut left);
    assert!(matches!(rel_err, Err(IndexError::Input(_))), "{rel_err:?}");
    let head = ProfileHead {
        records: false,
        paths: paths.clone(),
        entries: MAX_OWNERS as u64 + 1,
    };
    let mut crafted = PROFILE_MAGIC.to_vec();
    let mut stream = zstd::stream::Encoder::new(&mut crafted, 3).unwrap();
    let mut save_left = MAX_PROFILE_BYTES;
    write_frame(&mut stream, &head, &saved, &mut save_left).unwrap();
    stream.finish().unwrap();
    let many = directory.path().join("many.jamp");
    std::fs::write(&many, &crafted).unwrap();
    let mut left = MAX_PROFILE_BYTES;
    let refused = Loaded::default().read(&many, false, &mut left);
    assert!(matches!(refused, Err(IndexError::Input(_))), "{refused:?}");
    assert!(save_profiles(directory.path(), &paths[..1], false, 1, &saved).is_err());
    assert_eq!(
        std::fs::read(&saved).unwrap(),
        bytes,
        "an existing file stays"
    );
    let staged = (std::fs::read_dir(directory.path()).unwrap())
        .map(|entry| entry.unwrap().file_name().to_string_lossy().into_owned())
        .filter(|name| name.starts_with(".jam-profiles-"))
        .count();
    assert_eq!(staged, 0);
}

/// Keys past the postings of one inverted index fail before a posting is held: a plan reports
/// it, and only build orders fall back to no links.
#[test]
fn postings_preflight() {
    let (keys, owners) = (vec![7u64; (1 << 16) + 1], 1 << 16);
    let refused = Inverted::new(owners, |_| &keys[..]);
    assert!(matches!(refused, Err(IndexError::Input(_))));
    let linked = try_link_owners(owners, |_| &keys[..], |_| None, |_, _| 1);
    assert!(matches!(linked, Err(IndexError::Input(_))));
    let hints = link_owners(owners, |_| &keys[..], |_| None, |_, _| 1);
    assert_eq!((hints.edges.len(), hints.starts.len()), (0, owners + 1));
}

/// Distinct records shorter than a key hold no k-mer and still rank by content: shuffled
/// records, files and saved batches with repeated copies plan alike on 1 and 4 threads.
#[test]
fn short_records_ranked() {
    let directory = tempfile::tempdir().unwrap();
    let mut random = rng(0x9a0a);
    let mut distinct: Vec<Vec<u8>> = (0..12).map(|_| random_bases(&mut random, 20)).collect();
    distinct[3][7] = b'N';
    distinct[9] = random_bases(&mut random, 14);
    let copies: Vec<usize> = (0..12).chain([2, 5, 5, 11]).collect();
    let samples = [
        [0, 1],
        [2, 3],
        [4, 5],
        [6, 7],
        [8, 9],
        [10, 11],
        [2, 5],
        [2, 3],
    ];
    for records in [true, false] {
        let mut planned = Vec::new();
        for (run, threads) in [1, 4, 1, 4].into_iter().enumerate() {
            let count = if records { copies.len() } else { samples.len() };
            let place = match run {
                0 => (0..count).collect(),
                _ => shuffled(&mut random, count),
            };
            // Records lie in one file or files of 4, samples reverse their records when shuffled.
            let chunks: Vec<Vec<usize>> = match records {
                true => {
                    let order: Vec<usize> = place.iter().map(|&at| copies[at]).collect();
                    let size = if run < 2 { order.len() } else { 4 };
                    order.chunks(size).map(<[_]>::to_vec).collect()
                }
                false => (place.iter())
                    .map(|&at| match run {
                        0 => samples[at].to_vec(),
                        _ => samples[at].iter().rev().copied().collect(),
                    })
                    .collect(),
            };
            let entries: Vec<FastaFile> = (chunks.iter().enumerate())
                .map(|(at, chunk)| {
                    let named = (chunk.iter().enumerate())
                        .map(|(spot, &id)| (format!("n{run}_{spot}"), distinct[id].clone()))
                        .collect();
                    (format!("{records}-{run}-{at}.fa"), named)
                })
                .collect();
            let paths = write_files(directory.path(), &entries);
            let options = PartitionOptions {
                records,
                split: PartitionSplit::Shards(4),
                threads,
            };
            let plan = match run {
                0 | 1 => partition(&paths, &options).unwrap(),
                _ => {
                    let saved: Vec<PathBuf> = (shuffled(&mut random, paths.len()).into_iter())
                        .map(|at| {
                            let output = directory.path().join(format!("{records}-{run}-{at}.p"));
                            save_profiles(directory.path(), &paths[at..=at], records, 2, &output)
                                .unwrap();
                            output
                        })
                        .collect();
                    partition_profiles(&saved, &options).unwrap()
                }
            };
            let content = |source: &Source| {
                let file = paths
                    .iter()
                    .position(|path| *path == plan.paths[source.file]);
                let chunk = &chunks[file.unwrap()];
                match records {
                    true => chunk[source.record],
                    false => chunk.iter().map(|&id| 1 << (2 * id)).sum(),
                }
            };
            planned.push(shard_contents(&plan, content));
        }
        assert!(
            planned.iter().all(|plan| *plan == planned[0]),
            "{planned:?}"
        );
    }
}

/// A plan of 1,100 shards writes its lists one after another into a staged directory; an
/// existing output or a path that no list holds fails and leaves nothing behind.
#[test]
fn many_shards_written() {
    let directory = tempfile::tempdir().unwrap();
    let count = 1_100;
    let paths: Vec<PathBuf> = (0..count)
        .map(|at| directory.path().join(format!("s{at}.fa")))
        .collect();
    let profiles: Vec<Profile> = (0..count as u64)
        .map(|at| Profile {
            bases: 1_000 + at,
            contigs: 1,
            ..Profile::default()
        })
        .collect();
    let sources = (0..count).map(|file| Source {
        file,
        record: 0,
        name: String::new(),
    });
    let plan = ShardPlan {
        order: (0..count as u32).rev().collect(),
        links: vec![0; count],
        loads: vec![[1, 1]; count],
        shards: (0..count).map(|at| at..at + 1).collect(),
        edges: 0,
        groups: count,
    };
    let seconds = Timing {
        profile: 0.0,
        plan: 0.0,
        total: 0.0,
    };
    let mut written = Partition::new(&paths, false, sources.collect(), &profiles, &plan, seconds);
    let output = directory.path().join("plan");
    written.write(&output).unwrap();
    assert_eq!(written.summary.groups, count);
    assert_eq!(std::fs::read_dir(&output).unwrap().count(), count + 1);
    for shard in [0, 1, 999, 1_099] {
        let list = output.join(format!("shard-{shard:04}.list"));
        let text = std::fs::read_to_string(list).unwrap();
        assert_eq!(text, format!("{}\n", paths[count - 1 - shard].display()));
    }
    let staged = || {
        (std::fs::read_dir(directory.path()).unwrap())
            .map(|entry| entry.unwrap().file_name().to_string_lossy().into_owned())
            .filter(|name| name.starts_with(".jam-partition-"))
            .count()
    };
    assert!(written.write(&output).is_err(), "an existing plan stays");
    assert_eq!(std::fs::read_dir(&output).unwrap().count(), count + 1);
    written.paths[500] = directory.path().join("line\nbreak.fa");
    let failed = directory.path().join("failed");
    assert!(matches!(written.write(&failed), Err(IndexError::Input(_))));
    assert!(!failed.exists());
    assert_eq!(staged(), 0);
}
