//! Tests of the similarity order: sketches, leader clusters, chains and plan maps.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::*;
use crate::index::partition::shared_count;
use crate::test_support::rng;
use rand::RngExt;
use rand::rngs::StdRng;

/// The profile of an entry with these distinct seed keys.
fn profile_of(keys: &[u64], n50: u64) -> Profile {
    let mut sketch = Vec::new();
    for &key in keys {
        add_hash(&mut sketch, mix_key(key));
    }
    Profile {
        sketch,
        n50,
        bases: keys.len() as u64 * 10,
    }
}

/// `count` keys of a species, of which each member changes about `changed` of every 1,000.
fn members(random: &mut StdRng, count: usize, size: usize, changed: u32) -> Vec<Vec<u64>> {
    let base: Vec<u64> = (0..size).map(|_| random.random()).collect();
    (0..count)
        .map(|_| {
            (base.iter())
                .map(|&key| match random.random_range(0..1_000) < changed {
                    true => random.random(),
                    false => key,
                })
                .collect()
        })
        .collect()
}

/// The cluster of every logical entry.
fn clusters_by_logical(plan: &OrderPlan) -> Vec<u32> {
    (0..plan.entries())
        .map(|logical| plan.cluster_of[plan.to_physical[logical] as usize])
        .collect()
}

/// A plan is a permutation with inverse maps and clusters that tile the physical order.
fn assert_consistent(plan: &OrderPlan) {
    let mut copy = plan.clone();
    copy.restore(plan.entries()).unwrap();
    assert_eq!(&copy, plan);
    for (physical, &logical) in plan.to_logical.iter().enumerate() {
        assert_eq!(plan.to_physical[logical as usize] as usize, physical);
    }
    for (cluster, span) in plan.cluster_spans.iter().enumerate() {
        assert_eq!(plan.rep_of[cluster], span.start, "representatives lead");
        assert!(span.len() <= MAX_MEMBERS as usize);
    }
}

/// Sketches keep the distinct mixed keys below the scaled limit, at least the smallest few and
/// at most a full sketch, and the witnesses up to their cap, whatever the batches and their
/// order; the scoring part is the sketch of the scaled keys alone.
#[test]
fn sketch_scaled_exact() {
    let mut random = rng(0x0de1);
    for (draws, distinct) in [(5_000, 20), (5_000, 200), (5_000, 3_000), (60_000, 50_000)]
        .into_iter()
        .chain([(300_000, 1_000_000)])
    {
        let keys: Vec<u64> = (0..draws)
            .map(|_| random.random_range(0..distinct))
            .collect();
        let mut expected: Vec<u64> = keys.iter().map(|&key| mix_key(key)).collect();
        expected.sort_unstable();
        expected.dedup();
        let below = expected.partition_point(|&hash| hash < SCALED_LIMIT);
        let witnesses = expected.partition_point(|&hash| hash < WITNESS_LIMIT);
        let scored = below.clamp(MIN_HASHES, SKETCH_SIZE).min(expected.len());
        let scaled = expected[..scored].to_vec();
        expected.truncate(scored.max(witnesses.min(MAX_WITNESSES)));
        for batch in [1, 7, 500, 5_000] {
            let store = SketchStore::new();
            let mut scratch = Vec::new();
            for chunk in keys.chunks(batch).rev() {
                store.add_keys(3, chunk.iter().copied(), &mut scratch);
            }
            let sketches = store.take(5);
            assert_eq!(
                sketches[3], expected,
                "{distinct} keys in batches of {batch}"
            );
            assert_eq!(score_sketch(&sketches[3]), scaled);
            assert!(sketches[4].is_empty());
        }
    }
    let mut short = vec![4, 9];
    merge_sketch(&mut short, &[1, 4]);
    assert_eq!(short, [1, 4, 9]);
}

/// Unrelated entries stay alone and keep the input order: diverse inputs pay nothing.
#[test]
fn diverse_keeps_order() {
    let mut random = rng(0x0de2);
    let profiles: Vec<Profile> = (0..200)
        .map(|entry| {
            let keys: Vec<u64> = (0..random.random_range(0..2_000))
                .map(|_| random.random())
                .collect();
            profile_of(&keys, entry % 7)
        })
        .collect();
    let plan = plan_order(&profiles);
    assert_consistent(&plan);
    assert!(plan.is_identity());
    assert_eq!(plan.cluster_spans.len(), 200);
    assert_eq!(plan_order(&profiles[..1]), OrderPlan::identity(1));
    assert_eq!(plan_order(&[]), OrderPlan::identity(0));
}

/// Interleaved members of three species gather into three contiguous clusters, led by the
/// entry with the largest N50, with the same plan every time.
#[test]
fn species_gather() {
    let mut random = rng(0x0de3);
    let species: Vec<Vec<Vec<u64>>> = (0..3).map(|_| members(&mut random, 12, 3_000, 5)).collect();
    let mut profiles = Vec::new();
    for member in 0..12 {
        for kind in &species {
            profiles.push(profile_of(&kind[member], 100 + member as u64));
        }
    }
    let plan = plan_order(&profiles);
    assert_consistent(&plan);
    assert_eq!(plan.cluster_spans.len(), 3);
    let clusters = clusters_by_logical(&plan);
    for (logical, &cluster) in clusters.iter().enumerate() {
        assert_eq!(cluster, clusters[logical % 3], "entry {logical}");
    }
    for span in &plan.cluster_spans {
        let rep = plan.to_logical[span.start as usize] as usize;
        assert_eq!(rep / 3, 11, "the largest N50 leads");
    }
    assert_eq!(plan_order(&profiles), plan);
}

/// Identical entries fill clusters of at most `MAX_MEMBERS`, and later ones start new clusters
/// instead of turning into singletons.
#[test]
fn full_leaders_retire() {
    let mut random = rng(0x0de4);
    let keys: Vec<u64> = (0..1_000).map(|_| random.random()).collect();
    let profiles: Vec<Profile> = (0..600).map(|_| profile_of(&keys, 50)).collect();
    let plan = plan_order(&profiles);
    assert_consistent(&plan);
    let sizes: Vec<usize> = plan.cluster_spans.iter().map(|span| span.len()).collect();
    assert_eq!(sizes, [256, 256, 88]);
    // Ties of identical content fall to the input order.
    assert!(plan.is_identity());
}

/// Short and seedless entries stay alone; a small entry inside a large one joins it, as plasmids
/// inside larger ones do, and so does a mosaic that shares half of its keys.
#[test]
fn contained_entries_join() {
    let mut random = rng(0x0de5);
    let large: Vec<u64> = (0..20_000).map(|_| random.random()).collect();
    let mut profiles = vec![profile_of(&large, 1_000), profile_of(&large, 999)];
    profiles.push(profile_of(&large[..10], 5));
    profiles.push(profile_of(&[], 0));
    profiles.push(profile_of(&large[..2_000], 4));
    profiles.push(profile_of(&large[..19_000], 998));
    let mut mosaic: Vec<u64> = large[..1_000].to_vec();
    mosaic.extend((0..1_000).map(|_| random.random::<u64>()));
    profiles.push(profile_of(&mosaic, 3));
    let unrelated: Vec<u64> = (0..2_000).map(|_| random.random()).collect();
    profiles.push(profile_of(&unrelated, 2));
    let plan = plan_order(&profiles);
    assert_consistent(&plan);
    let clusters = clusters_by_logical(&plan);
    for member in [1, 4, 5, 6] {
        assert_eq!(clusters[member], clusters[0], "entry {member}");
    }
    let alone = |logical: usize| {
        let span = &plan.cluster_spans[clusters[logical] as usize];
        span.len() == 1
    };
    assert!(alone(2) && alone(3) && alone(7));
}

/// Related clusters follow each other in the chain even when the input separates them.
#[test]
fn neighbours_follow() {
    let mut random = rng(0x0de6);
    let genus: Vec<u64> = (0..5_100).map(|_| random.random()).collect();
    // Two species share 30% of their keys, too few to join; unrelated entries lie between them.
    let first: Vec<u64> = genus[..3_000].to_vec();
    let second: Vec<u64> = genus[2_100..].to_vec();
    let mut profiles = vec![profile_of(&first, 10), profile_of(&first, 9)];
    for _ in 0..5 {
        let keys: Vec<u64> = (0..3_000).map(|_| random.random()).collect();
        profiles.push(profile_of(&keys, 8));
    }
    profiles.push(profile_of(&second, 7));
    profiles.push(profile_of(&second, 6));
    let plan = plan_order(&profiles);
    assert_consistent(&plan);
    let physical: Vec<u32> = plan.to_logical.clone();
    assert_eq!(&physical[..4], &[0, 1, 7, 8]);
    assert_eq!(&physical[4..], &[2, 3, 4, 5, 6]);
}

/// The member anchors of a genome of four pieces of 1,000 bases that a representative lists as
/// its pieces 2, 0, 3 and 1: one every 50 bases of the given genome spans, as (member position,
/// representative position). A reversed span runs backwards in the member.
fn pieces_matched(spans: &[(Range<u64>, bool)]) -> Matched {
    let place = |genome: u64| [1_000, 3_000, 0, 2_000][(genome / 1_000) as usize] + genome % 1_000;
    let (mut ranges, mut pairs, mut start) = (Vec::new(), Vec::new(), 0);
    for (span, reversed) in spans {
        for genome in span.clone().step_by(50) {
            let offset = match reversed {
                true => span.end - 1 - genome,
                false => genome - span.start,
            };
            pairs.push((start + offset, place(genome)));
        }
        ranges.push(start..start + span.end - span.start);
        start += span.end - span.start;
    }
    pairs.sort_unstable();
    Matched {
        entry: 1,
        ranges,
        pairs,
    }
}

/// A representative's contigs take the genome order that member contigs bridge, and members
/// place their contigs by where their anchors lie in that order, reversed ones included, with
/// contigs that share no anchor last.
#[test]
fn contigs_follow_bridges() {
    let pieces: Vec<Range<u64>> = (0..4)
        .map(|piece| piece * 1_000..(piece + 1) * 1_000)
        .collect();
    let first = pieces_matched(&[(1_500..4_000, false), (0..1_500, false)]);
    let second = pieces_matched(&[(2_500..4_000, true), (0..2_500, false)]);
    let order = bridged_order(&pieces, &[first, second]);
    assert_eq!(order, [1, 3, 0, 2]);
    let rep = ContigMap::new(&pieces, order);
    let member = pieces_matched(&[(2_500..4_000, true), (300..2_500, false), (0..300, false)]);
    let genome_pairs: Vec<(u64, u64)> = (member.pairs.iter())
        .map(|&(position, place)| (position, rep.moved_to(place)))
        .collect();
    assert_eq!(placed_order(&member.ranges, &genome_pairs), [2, 1, 0]);
    let mut ranges = member.ranges.clone();
    ranges.push(ranges[2].end..ranges[2].end + 500);
    assert_eq!(placed_order(&ranges, &genome_pairs), [2, 1, 0, 3]);
    assert_eq!(rep.bin_of(3_999, 8), 1_999 >> 8);
}

/// Damaged plans are refused; the manifest keeps only the maps it cannot rebuild.
#[test]
fn plan_restore_checks() {
    let mut random = rng(0x0de7);
    let species = members(&mut random, 6, 2_000, 3);
    let mut profiles: Vec<Profile> = species.iter().map(|keys| profile_of(keys, 3)).collect();
    profiles.insert(2, profile_of(&[1, 2, 3], 1));
    let plan = plan_order(&profiles);
    let bytes = postcard::to_allocvec(&plan).unwrap();
    let mut read: OrderPlan = postcard::from_bytes(&bytes).unwrap();
    assert!(read.to_physical.is_empty() && read.cluster_of.is_empty());
    read.restore(profiles.len()).unwrap();
    assert_eq!(read, plan);
    let damaged = |change: &dyn Fn(&mut OrderPlan)| {
        let mut copy = plan.clone();
        change(&mut copy);
        copy.restore(profiles.len()).is_err()
    };
    assert!(damaged(&|plan| plan.to_logical[0] = plan.to_logical[1]));
    assert!(damaged(&|plan| plan.to_logical.push(7)));
    assert!(damaged(&|plan| plan.cluster_spans[0].end += 1));
    assert!(damaged(&|plan| plan.rep_of[0] = 99));
    assert!(damaged(&|plan| {
        plan.cluster_spans.pop();
        plan.rep_of.pop();
    }));
    assert!(plan.clone().restore(profiles.len() + 1).is_err());
}

/// Entries taken from planned shards keep their clusters and their input order.
#[test]
fn composed_plans_keep() {
    let mut random = rng(0x0de8);
    let species = members(&mut random, 4, 2_000, 3);
    let mut profiles = vec![profile_of(&[5; 1], 0)];
    profiles.extend(
        species
            .iter()
            .rev()
            .enumerate()
            .map(|(n50, keys)| profile_of(keys, n50 as u64)),
    );
    let planned = plan_order(&profiles);
    assert_eq!(planned.cluster_spans.len(), 2);
    let sources: Vec<(usize, u32)> = [(1, 0), (1, 1)]
        .into_iter()
        .chain((1..5).map(|entry| (0, entry)))
        .collect();
    let composed = OrderPlan::compose(&[Some(&planned), None], &sources);
    assert_consistent(&composed);
    // The planned shard comes first in the input, so its entries take the first logical ids.
    assert_eq!(&composed.to_logical[..2], &[4, 5]);
    let kept: Vec<u32> = composed.to_logical[2..].to_vec();
    let mut by_input: Vec<u32> = (1..5).map(|entry| planned.to_logical[entry]).collect();
    let rank = |logical: u32| by_input.iter().filter(|&&other| other < logical).count() as u32;
    by_input = by_input.iter().map(|&logical| rank(logical)).collect();
    assert_eq!(kept, by_input);
    assert_eq!(composed.cluster_spans.len(), 3);
}

/// Members of `species` species, each a variant of its own two-contig genome, between unrelated
/// genomes, in an input order that interleaves all of them.
fn interleaved_entries(species: usize, members: usize, length: usize) -> Vec<Vec<Vec<u8>>> {
    use crate::test_support::{random_bases, with_substitutions};
    let mut random = rng(0x0de9);
    let genomes: Vec<Vec<u8>> = (0..species)
        .map(|_| random_bases(&mut random, length))
        .collect();
    let mut entries = Vec::new();
    for _ in 0..members {
        for genome in &genomes {
            let variant = with_substitutions(&mut random, genome, 0.995);
            let cut = random.random_range(length / 4..length * 3 / 4);
            entries.push(vec![variant[..cut].to_vec(), variant[cut..].to_vec()]);
        }
        entries.push(vec![random_bases(&mut random, length)]);
    }
    entries
}

/// Checks that a shard holds each entry, given by its physical id and contigs: its packed
/// contigs, and for every seed a color set with the entry and exactly the seed's bins in it.
fn check_entries(shard: &crate::index::Shard, entries: &[(u32, &[Vec<u8>])]) {
    use crate::index::LocatorBucket;
    use std::collections::{BTreeMap, BTreeSet};
    let parameters = shard.manifest().parameters;
    let seeder = crate::seeds::Seeder::new(parameters.scheme).unwrap();
    let file = shard.seed_file();
    let mut bases = Vec::new();
    for &(physical, contigs) in entries {
        let packed = shard.packed(physical).unwrap();
        let named = packed.contigs(0..packed.contig_count() as u32).unwrap();
        assert_eq!(named.len(), contigs.len());
        let mut bins: BTreeMap<u64, BTreeSet<u32>> = BTreeMap::new();
        let mut start = 0u64;
        // Cluster members store their contigs in the order of their representative.
        for (&stored, contig) in &named {
            let index: usize = contig
                .name
                .rsplit("_contig")
                .next()
                .unwrap()
                .parse()
                .unwrap();
            let sequence = &contigs[index];
            packed
                .read(stored as usize, 0..sequence.len() as u64, &mut bases)
                .unwrap();
            assert_eq!(bases, sequence.to_ascii_uppercase());
            seeder.seeds(sequence, |seed| {
                let bin = ((start + seed.position) >> parameters.bin_bits) as u32;
                bins.entry(seed.hash).or_default().insert(bin);
            });
            start += sequence.len() as u64;
        }
        assert!(bins.len() > 100);
        let keys: Vec<u64> = bins.keys().copied().collect();
        let found = file.find_seeds(&keys).unwrap();
        let ids = found
            .iter()
            .map(|stored| stored.expect("every seed stored").color_set);
        let sets = file.read_color_sets(ids).unwrap();
        for (stored, wanted) in found.iter().flatten().zip(bins.values()) {
            let set = sets.entries(stored.color_set).unwrap();
            let rank = set
                .binary_search(&physical)
                .expect("the entry in the color set") as u32;
            let mut values = Vec::new();
            let mut visit =
                |_, bucket: LocatorBucket<'_>| bucket.locations(stored.place, rank, &mut values);
            match stored.overflow {
                true => file.read_overflow_locator_buckets(&[stored.bucket], &mut visit),
                false => file.read_locator_buckets(&[stored.bucket], &mut visit),
            }
            .unwrap();
            assert!(values.iter().eq(wanted.iter()), "entry {physical}");
        }
    }
}

/// The input entry of each physical entry of a shard, by its name `entry{index}`.
fn input_entries(shard: &crate::index::Shard) -> Vec<usize> {
    (shard.manifest().entries.iter())
        .map(|entry| entry.name.strip_prefix("entry").unwrap().parse().unwrap())
        .collect()
}

/// A build in similarity order keeps every entry exactly under its physical id, records the input
/// order, does not depend on threads, and is smaller than the build in input order.
#[test]
fn similar_build_exact() {
    use crate::index::{Shard, build_shard};
    use crate::test_support::{build_options, write_entries};
    let directory = tempfile::tempdir().unwrap();
    let entries = interleaved_entries(3, 20, 12_000);
    let inputs = write_entries(directory.path(), &entries);
    let mut options = build_options(directory.path(), 3);
    options.parameters.order = EntryOrder::Similarity;
    let path = |name: &str| directory.path().join(name);
    // Sequence file names are in the manifest, so both builds name their output alike.
    for (output, threads) in [("three", 3), ("one", 1)] {
        std::fs::create_dir(path(output)).unwrap();
        options.threads = threads;
        build_shard(&inputs, &path(output).join("ordered"), &options).unwrap();
    }
    for file in ["ordered.jam", "ordered.jamseq"] {
        let read = |output: &str| std::fs::read(path(output).join(file)).unwrap();
        assert!(read("three") == read("one"), "{file} depends on threads");
    }
    std::fs::rename(path("three/ordered.jam"), path("ordered.jam")).unwrap();
    std::fs::rename(path("three/ordered.jamseq"), path("ordered.jamseq")).unwrap();
    options.parameters.order = EntryOrder::Input;
    build_shard(&inputs, &path("plain"), &options).unwrap();
    let shard = Shard::open(&path("ordered.jam")).unwrap();
    let plan = shard.manifest().order.as_ref().expect("an order plan");
    assert_consistent(plan);
    assert!(!plan.is_identity());
    assert_eq!(plan.cluster_spans.len(), 3 + 20);
    let inputs_of = input_entries(&shard);
    assert!(
        inputs_of
            .iter()
            .map(|&input| input as u32)
            .eq(plan.to_logical.iter().copied())
    );
    for span in plan.cluster_spans.iter().filter(|span| span.len() > 1) {
        let kinds: Vec<usize> = (span.clone())
            .map(|at| inputs_of[at as usize] % 4)
            .collect();
        assert!(
            kinds.iter().all(|&kind| kind == kinds[0] && kind < 3),
            "{kinds:?}"
        );
    }
    let held: Vec<(u32, &[Vec<u8>])> = (0..entries.len())
        .map(|input| (plan.to_physical[input], &entries[input][..]))
        .collect();
    check_entries(&shard, &held);
    let plain = Shard::open(&path("plain.jam")).unwrap();
    assert!(plain.manifest().order.is_none());
    let held: Vec<(u32, &[Vec<u8>])> = (0..entries.len())
        .map(|input| (input as u32, &entries[input][..]))
        .collect();
    check_entries(&plain, &held);
    // The manifest grows by the plan; the color sets shrink, and the seeds before the manifest
    // shrink once the saving passes the page padding of the next section.
    let sizes = |shard: &Shard| {
        let file = shard.seed_file();
        let colors = file
            .color_set_bytes()
            .map_or(0, |range| range.end - range.start);
        (file.manifest_range().start, colors)
    };
    let ((ordered, ordered_colors), (input, input_colors)) = (sizes(&shard), sizes(&plain));
    eprintln!(
        "similarity order: seeds {input} -> {ordered} bytes, color sets {input_colors} -> \
         {ordered_colors} bytes"
    );
    assert!(ordered <= input && ordered_colors < input_colors);
}

/// A reshard keeps the order of its input: one output repeats it, and splits keep the kept members
/// of each cluster together and their input order.
#[test]
fn similar_reshard_keeps() {
    use crate::index::{IndexFile, ReshardOptions, Shard, Split, build_shard, reshard};
    use crate::test_support::{build_options, write_entries};
    let directory = tempfile::tempdir().unwrap();
    let entries = interleaved_entries(2, 6, 8_000);
    let inputs = write_entries(directory.path(), &entries);
    let mut options = build_options(directory.path(), 2);
    options.parameters.order = EntryOrder::Similarity;
    let whole = directory.path().join("whole.jam");
    build_shard(&inputs, &whole, &options).unwrap();
    let source = Shard::open(&whole).unwrap();
    let source_plan = source.manifest().order.clone().unwrap();
    let source_inputs = input_entries(&source);
    for shards in [1, 3] {
        let output = directory.path().join(format!("split-{shards}"));
        let reshard_options = ReshardOptions {
            split: Split::Shards(shards),
            copy_sequences: false,
            threads: 2,
            temporary_directory: directory.path().to_path_buf(),
        };
        let index: IndexFile =
            reshard(std::slice::from_ref(&whole), &output, &reshard_options).unwrap();
        assert_eq!(index.shards.len(), shards);
        for record in &index.shards {
            let shard = Shard::open(&output.join(&record.file)).unwrap();
            let plan = shard.manifest().order.as_ref().expect("a kept order");
            assert_consistent(plan);
            if shards == 1 {
                assert_eq!(plan, &source_plan);
                let seeds = |shard: &Shard| shard.manifest().seeds_sha256.clone();
                assert_eq!(seeds(&shard), seeds(&source));
            }
            let inputs_of = input_entries(&shard);
            let mut by_logical: Vec<usize> = vec![0; inputs_of.len()];
            for (physical, &logical) in plan.to_logical.iter().enumerate() {
                by_logical[logical as usize] = inputs_of[physical];
            }
            assert!(by_logical.is_sorted(), "logical ids follow the input");
            for span in &plan.cluster_spans {
                let source_cluster = |at: u32| {
                    let input = inputs_of[at as usize];
                    let physical = source_inputs
                        .iter()
                        .position(|&other| other == input)
                        .unwrap();
                    source_plan.cluster_of[physical]
                };
                assert!(
                    span.clone()
                        .all(|at| source_cluster(at) == source_cluster(span.start))
                );
            }
            let held: Vec<(u32, &[Vec<u8>])> = (inputs_of.iter().enumerate())
                .map(|(physical, &input)| (physical as u32, &entries[input][..]))
                .collect();
            check_entries(&shard, &held);
        }
    }
}

/// Seed keys of plasmids of 50 to 200 kb at one seed per 4.5 bases, with random backbones, and
/// cassettes of 2 to 10 kb that each sit in three or four of them: the profiles and families.
fn mosaic_profiles(random: &mut StdRng, plasmids: usize) -> (Vec<Profile>, Vec<Vec<usize>>) {
    let mut keys: Vec<Vec<u64>> = Vec::new();
    let mut bases = Vec::new();
    for _ in 0..plasmids {
        let length = random.random_range(50_000..200_000u64);
        keys.push((0..length * 2 / 9).map(|_| random.random()).collect());
        bases.push(length);
    }
    let mut free: Vec<usize> = (0..plasmids).collect();
    for at in (1..plasmids).rev() {
        free.swap(at, random.random_range(0..=at));
    }
    let mut families = Vec::new();
    while free.len() >= 4 && families.len() < plasmids / 5 {
        let length = random.random_range(2_000..10_000u64);
        let cassette: Vec<u64> = (0..length * 2 / 9).map(|_| random.random()).collect();
        let carriers = free.split_off(free.len() - random.random_range(3..=4));
        for &carrier in &carriers {
            keys[carrier].extend_from_slice(&cassette);
            bases[carrier] += length;
        }
        families.push(carriers);
    }
    let profiles = (keys.iter().zip(bases))
        .map(|(keys, bases)| Profile {
            bases,
            n50: bases,
            ..profile_of(keys, bases)
        })
        .collect();
    (profiles, families)
}

/// Whether the members of a family lie within a stretch no longer than the family and one more.
fn together(place: &[usize], family: &[usize]) -> bool {
    let spots: Vec<usize> = family.iter().map(|&entry| place[entry]).collect();
    spots.iter().max().unwrap() - spots.iter().min().unwrap() <= family.len()
}

/// Plasmids that share a cassette of 2 to 10 kb but too little to cluster follow each other, so
/// they share a pack; 32 probes of their sketches would link few of them.
#[test]
fn cassettes_chain_together() {
    let mut random = rng(0x0dea);
    let (profiles, families) = mosaic_profiles(&mut random, 150);
    let plan = plan_order(&profiles);
    assert_consistent(&plan);
    assert_eq!(
        plan.cluster_spans.len(),
        profiles.len(),
        "cassettes alone do not cluster"
    );
    let place: Vec<usize> = (0..profiles.len())
        .map(|logical| plan.to_physical[logical] as usize)
        .collect();
    let near = families
        .iter()
        .filter(|family| together(&place, family))
        .count();
    let input: Vec<usize> = (0..profiles.len()).collect();
    let near_input = families
        .iter()
        .filter(|family| together(&input, family))
        .count();
    let probes = |entry: usize| {
        let sketch = score_sketch(&profiles[entry].sketch);
        &sketch[..PROBES.min(sketch.len())]
    };
    let (mut pairs, mut probed) = (0, 0);
    for family in &families {
        for (at, &a) in family.iter().enumerate() {
            for &b in &family[at + 1..] {
                pairs += 1;
                probed += usize::from(shared_count(probes(a), probes(b)) >= MIN_LINK);
            }
        }
    }
    eprintln!(
        "cassette families side by side: {near} of {} chained, {near_input} in input order; \
         {probed} of {pairs} carrier pairs share two of 32 probes",
        families.len()
    );
    assert!(
        near * 10 >= families.len() * 9,
        "{near} of {}",
        families.len()
    );
    assert!(
        probed * 4 < pairs,
        "32 probes link {probed} of {pairs} pairs"
    );
}

/// Mosaic plasmids, one record each, built in similarity order put carriers of a cassette side
/// by side and search and screen exactly as in input order.
#[test]
fn mosaic_build_parity() {
    use crate::index::{EntryInput, Shard, build_shard};
    use crate::screen::{ScreenConfig, Screener};
    use crate::search::EntryEvent;
    use crate::seeds::{SeedScheme, reverse_complement};
    use crate::test_support::{build_options, no_stop, random_bases, search_config, search_events};
    let directory = tempfile::tempdir().unwrap();
    let mut random = rng(0x0deb);
    let mut plasmids: Vec<Vec<u8>> = (0..30)
        .map(|_| {
            let length = random.random_range(20_000..60_000);
            random_bases(&mut random, length)
        })
        .collect();
    let mut cassettes = Vec::new();
    for family in 0..5 {
        let length = random.random_range(3_000..6_000);
        let cassette = random_bases(&mut random, length);
        let carriers = [family, family + 10, family + 20];
        for (copy, &carrier) in carriers.iter().enumerate() {
            let bases = match copy {
                1 => reverse_complement(&cassette),
                _ => cassette.clone(),
            };
            let at = random.random_range(0..plasmids[carrier].len());
            plasmids[carrier].splice(at..at, bases);
        }
        cassettes.push((cassette, carriers));
    }
    let mut fasta = Vec::new();
    for (at, bases) in plasmids.iter().enumerate() {
        fasta.extend(format!(">plasmid{at}\n").bytes());
        fasta.extend_from_slice(bases);
        fasta.push(b'\n');
    }
    let path = directory.path().join("plasmids.fa");
    std::fs::write(&path, fasta).unwrap();
    let build = |name: &str, order: EntryOrder| {
        let mut options = build_options(directory.path(), 2);
        options.singleton = true;
        options.parameters.scheme = SeedScheme::for_window(21, 8);
        options.parameters.order = order;
        let output = directory.path().join(name);
        build_shard(&[EntryInput::from_path(path.clone())], &output, &options).unwrap();
        Shard::open(&directory.path().join(format!("{name}.jam"))).unwrap()
    };
    let (input, similar) = (
        build("input", EntryOrder::Input),
        build("similar", EntryOrder::Similarity),
    );
    let plan = similar.manifest().order.clone().expect("an order plan");
    for (_, carriers) in &cassettes {
        let spots: Vec<usize> = (carriers.iter())
            .map(|&carrier| plan.to_physical[carrier] as usize)
            .collect();
        let span = spots.iter().max().unwrap() - spots.iter().min().unwrap();
        assert!(span <= 3, "carriers {carriers:?} at {spots:?}");
    }
    let events = |shard: &Shard, query: &[u8]| {
        let (_, found) = search_events(shard, query, false, &search_config(2), false);
        let mut named = std::collections::BTreeMap::new();
        for (entry, events) in found {
            let texts: Vec<String> = (events.into_iter())
                .map(|mut event| {
                    match &mut event {
                        EntryEvent::Possible { entry, .. }
                        | EntryEvent::Dropped { entry, .. }
                        | EntryEvent::Unfinished { entry, .. } => *entry = 0,
                        EntryEvent::Located(located, _) => located.entry = 0,
                        EntryEvent::Confirmed { aligned, .. } => aligned.entry = 0,
                    }
                    format!("{event:?}")
                })
                .collect();
            named.insert(shard.manifest().entries[entry as usize].name.clone(), texts);
        }
        named
    };
    let mut queries: Vec<Vec<u8>> = cassettes
        .iter()
        .map(|(cassette, _)| cassette.clone())
        .collect();
    queries.push(plasmids[7][1_000..4_000].to_vec());
    queries.push(random_bases(&mut random, 2_000));
    for (at, query) in queries.iter().enumerate() {
        let wanted = events(&input, query);
        if let Some((_, carriers)) = cassettes.get(at) {
            let confirmed = (wanted.iter())
                .filter(|(_, texts)| texts.iter().any(|text| text.starts_with("Confirmed")))
                .count();
            assert_eq!(confirmed, carriers.len(), "query {at}");
        }
        assert!(events(&similar, query) == wanted, "query {at}");
    }
    let mut assembly = Vec::new();
    for (at, plasmid) in [&plasmids[3], &plasmids[8]].into_iter().enumerate() {
        assembly.extend(format!(">assembly_{at}\n").bytes());
        assembly.extend_from_slice(plasmid);
        assembly.push(b'\n');
    }
    let assembly_path = directory.path().join("assembly.fa");
    std::fs::write(&assembly_path, assembly).unwrap();
    let screened = |shard: &Shard| {
        let screener = Screener::new(shard, ScreenConfig::default()).unwrap();
        let mut reported = Vec::new();
        let summary = screener
            .screen_assembly(&assembly_path, "assembly", no_stop(), &mut |report| {
                reported.push(format!("{report:?}"));
                Ok(())
            })
            .unwrap();
        reported.sort();
        (
            reported,
            summary.surveyed_entries,
            summary.reported_entries,
            summary.fragments,
        )
    };
    let screen = screened(&input);
    assert!(screen.0.iter().any(|report| report.contains("plasmid3")));
    assert!(screened(&similar) == screen);
}
