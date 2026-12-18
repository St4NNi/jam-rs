//! Bucket codec audits on synthetic plasmid, metagenome and isolate shards: lookup and decode
//! speed.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::*;
use crate::index::{BuildOptions, Parameters, SeedFile, Shard, build_shard};
use crate::seeds::reverse_complement;
use crate::test_support::{random_bases, rng, with_substitutions, write_entries};
use rand::RngExt;
use rand::rngs::StdRng;
use std::path::PathBuf;
use std::time::Instant;

/// The synthetic shards of the audit.
#[derive(Clone, Copy, Debug)]
enum Fixture {
    /// Plasmid families, short and long, with shared modules, as in PLSDB.
    Plasmids,
    /// Metagenome samples of fragmented strains and novel contigs, as in SPIRE.
    Samples,
    /// Isolates of one species, fragmented and reoriented, as in ATB.
    Isolates,
}

impl Fixture {
    fn name(self) -> &'static str {
        match self {
            Self::Plasmids => "plasmids",
            Self::Samples => "samples",
            Self::Isolates => "isolates",
        }
    }

    fn entries(self) -> Vec<Vec<Vec<u8>>> {
        let mut draws = rng(0x7a4d_0001 + self as u64);
        match self {
            Self::Plasmids => plasmid_entries(&mut draws),
            Self::Samples => sample_entries(&mut draws),
            Self::Isolates => isolate_entries(&mut draws),
        }
    }
}

/// A length between `low` and `high`, uniform in its logarithm.
fn spread_length(draws: &mut StdRng, low: usize, high: usize) -> usize {
    let (low, high) = ((low as f64).ln(), (high as f64).ln());
    draws.random_range(low..high).exp() as usize
}

/// A family index with chances falling like a power law.
fn skewed_pick(draws: &mut StdRng, count: usize) -> usize {
    ((count as f64 * draws.random::<f64>().powi(2)) as usize).min(count - 1)
}

fn plasmid_entries(draws: &mut StdRng) -> Vec<Vec<Vec<u8>>> {
    let modules: Vec<Vec<u8>> = (0..150)
        .map(|_| {
            let length = draws.random_range(800..6_000);
            random_bases(draws, length)
        })
        .collect();
    let families: Vec<Vec<u8>> = (0..80)
        .map(|_| {
            let length = match draws.random_bool(0.45) {
                true => draws.random_range(2_000..16_000),
                false => spread_length(draws, 30_000, 250_000),
            };
            random_bases(draws, length)
        })
        .collect();
    (0..1_200)
        .map(|_| {
            let family = &families[skewed_pick(draws, families.len())];
            let identity = draws.random_range(0.97..0.999);
            let mut bases = with_substitutions(draws, family, identity);
            if bases.len() > 20_000 && draws.random_bool(0.5) {
                let cut = draws.random_range(bases.len() / 20..bases.len() / 4);
                let at = draws.random_range(0..bases.len() - cut);
                bases.drain(at..at + cut);
            }
            for _ in 0..draws.random_range(0..4) {
                let module = &modules[skewed_pick(draws, modules.len())];
                let copy = with_substitutions(draws, module, 0.995);
                let at = draws.random_range(0..bases.len());
                bases.splice(at..at, copy);
            }
            if draws.random_bool(0.3) {
                let at = draws.random_range(0..bases.len());
                bases.rotate_left(at);
            }
            vec![bases]
        })
        .collect()
}

fn sample_entries(draws: &mut StdRng) -> Vec<Vec<Vec<u8>>> {
    let species: Vec<Vec<u8>> = (0..150).map(|_| random_bases(draws, 200_000)).collect();
    (0..24)
        .map(|_| {
            let mut contigs = Vec::new();
            for _ in 0..15 {
                let genome = &species[skewed_pick(draws, species.len())];
                let identity = draws.random_range(0.97..0.995);
                let strain = with_substitutions(draws, genome, identity);
                let mut at = 0;
                while at < strain.len() {
                    let length = spread_length(draws, 1_000, 60_000).min(strain.len() - at);
                    if draws.random_bool(0.6) {
                        let contig = &strain[at..at + length];
                        contigs.push(match draws.random_bool(0.5) {
                            true => reverse_complement(contig),
                            false => contig.to_vec(),
                        });
                    }
                    at += length + draws.random_range(0..2_000);
                }
            }
            let mut novel = contigs.iter().map(Vec::len).sum::<usize>() * 2 / 5;
            while novel > 1_000 {
                let length = spread_length(draws, 1_000, 30_000).min(novel);
                contigs.push(random_bases(draws, length));
                novel -= length;
            }
            contigs.sort_by_key(|contig| std::cmp::Reverse(contig.len() / 4_096));
            contigs
        })
        .collect()
}

fn isolate_entries(draws: &mut StdRng) -> Vec<Vec<Vec<u8>>> {
    let ancestor = random_bases(draws, 1_500_000);
    let accessory: Vec<Vec<u8>> = (0..30)
        .map(|_| {
            let length = spread_length(draws, 5_000, 40_000);
            random_bases(draws, length)
        })
        .collect();
    (0..40)
        .map(|_| {
            let identity = draws.random_range(0.998..0.9999);
            let mut genome = with_substitutions(draws, &ancestor, identity);
            for _ in 0..draws.random_range(0..6) {
                let element = accessory[draws.random_range(0..accessory.len())].clone();
                let at = draws.random_range(0..genome.len());
                genome.splice(at..at, element);
            }
            let mut contigs = Vec::new();
            let mut at = 0;
            while at < genome.len() {
                let length = spread_length(draws, 5_000, 200_000).min(genome.len() - at);
                let contig = &genome[at..at + length];
                contigs.push(match draws.random_bool(0.5) {
                    true => reverse_complement(contig),
                    false => contig.to_vec(),
                });
                at += length;
            }
            contigs.sort_by_key(|contig| std::cmp::Reverse(contig.len()));
            contigs
        })
        .collect()
}

/// The audit directory: `JAM_AUDIT_DIR`, else one below `TMPDIR`.
fn audit_root() -> PathBuf {
    match std::env::var_os("JAM_AUDIT_DIR") {
        Some(directory) => PathBuf::from(directory),
        None => std::env::temp_dir().join("jam-audit"),
    }
}

/// The shard of a fixture, built once per `JAM_AUDIT_TAG` with the default parameters from
/// FASTA files that later runs reuse.
fn fixture_shard(fixture: Fixture) -> (Shard, PathBuf) {
    let root = audit_root().join(fixture.name());
    let tag = std::env::var("JAM_AUDIT_TAG").unwrap_or_else(|_| "current".into());
    let output = root.join(&tag).join("shard.jam");
    if !output.exists() {
        let fasta = root.join("fasta");
        let inputs = match fasta.join("done").exists() {
            true => (0..)
                .map(|index| fasta.join(format!("entry{index}.fa")))
                .take_while(|path| path.exists())
                .map(crate::index::EntryInput::from_path)
                .collect(),
            false => {
                std::fs::create_dir_all(&fasta).unwrap();
                let inputs = write_entries(&fasta, &fixture.entries());
                std::fs::write(fasta.join("done"), b"").unwrap();
                inputs
            }
        };
        let work = root.join(format!("{tag}-work"));
        std::fs::create_dir_all(&work).unwrap();
        std::fs::create_dir_all(output.parent().unwrap()).unwrap();
        let options = BuildOptions {
            parameters: Parameters::default(),
            bucket_bits: None,
            threads: 4,
            temporary_directory: work.clone(),
            singleton: false,
            sketch_only: false,
            chunks: 1,
        };
        build_shard(&inputs, &output, &options).unwrap();
        std::fs::remove_dir_all(&work).unwrap();
    }
    (Shard::open(&output).unwrap(), output)
}

/// The decoded seeds of one bucket: check value and color set id, and the bin lists of the
/// pairs of each seed.
#[derive(Clone, Debug, Default)]
struct Content {
    seeds: Vec<(u64, u32)>,
    lists: Vec<Vec<Vec<u32>>>,
}

impl Content {
    fn flat(&self) -> (Vec<u32>, Vec<u32>, Vec<u32>) {
        let seed_pairs = self.lists.iter().map(|pairs| pairs.len() as u32).collect();
        let pair_locations = (self.lists.iter().flatten())
            .map(|list| list.len() as u32)
            .collect();
        let values = self.lists.iter().flatten().flatten().copied().collect();
        (seed_pairs, pair_locations, values)
    }
}

/// The buckets of one tier of `file`, decoded.
fn tier_content(file: &SeedFile, overflow: bool) -> Vec<Content> {
    let bits = match overflow {
        true => file.overflow_bucket_bits(),
        false => file.bucket_bits(),
    };
    if overflow && file.overflow_seed_count() == 0 {
        return Vec::new();
    }
    let buckets: Vec<u32> = (0..1u32 << bits).collect();
    let mut contents = vec![Content::default(); buckets.len()];
    let sketch = |bucket: u32, part: SketchBucket<'_>| {
        let content = &mut contents[bucket as usize];
        part.for_each_seed(|_, check, id| content.seeds.push((check, id)));
        content.lists = vec![Vec::new(); content.seeds.len()];
        Ok(())
    };
    match overflow {
        true => file.read_overflow_sketch_buckets(&buckets, sketch).unwrap(),
        false => file.read_sketch_buckets(&buckets, sketch).unwrap(),
    }
    let locator = |bucket: u32, part: LocatorBucket<'_>| {
        let lists = &mut contents[bucket as usize].lists;
        part.for_each(|place, rank, value| {
            let pairs = &mut lists[place as usize];
            if pairs.len() <= rank as usize {
                pairs.push(Vec::new());
            }
            pairs[rank as usize].push(value);
            Ok(())
        })
    };
    match overflow {
        true => file
            .read_overflow_locator_buckets(&buckets, locator)
            .unwrap(),
        false => file.read_locator_buckets(&buckets, locator).unwrap(),
    }
    contents
}

/// The encoded sketch and locator buckets of one tier and their check bits.
struct Encoded {
    check_bits: u32,
    sketches: Vec<Vec<u8>>,
    locators: Vec<Vec<u8>>,
}

fn encode_tier(contents: &[Content], check_bits: u32) -> Encoded {
    let mut scratch = Vec::new();
    let mut encoded = Encoded {
        check_bits,
        sketches: Vec::new(),
        locators: Vec::new(),
    };
    for content in contents {
        let mut sketch = Vec::new();
        encode_sketch_bucket(&content.seeds, check_bits, &mut sketch, &mut scratch);
        let (seed_pairs, pair_locations, values) = content.flat();
        let mut locator = Vec::new();
        if !seed_pairs.is_empty() {
            encode_locator_bucket(
                &seed_pairs,
                &pair_locations,
                &values,
                &mut locator,
                &mut scratch,
            );
        }
        encoded.sketches.push(sketch);
        encoded.locators.push(locator);
    }
    encoded
}

/// The fastest of five rounds of `work`, in nanoseconds per one of `count` operations.
fn fastest(count: usize, mut work: impl FnMut() -> u64) -> f64 {
    let mut best = f64::MAX;
    let mut sink = 0u64;
    for _ in 0..5 {
        let started = Instant::now();
        sink = sink.wrapping_add(work());
        best = best.min(started.elapsed().as_nanos() as f64 / count.max(1) as f64);
    }
    std::hint::black_box(sink);
    best
}

/// Lookup and decode times of one tier: sketch hits and misses, the locations of every pair of
/// a seed, of one rank of a seed, and whole bucket walks.
fn bench_tier(name: &str, contents: &[Content], encoded: &Encoded) {
    let mut draws = rng(0xbe4c);
    let check_bits = encoded.check_bits;
    let mask = (1u64 << check_bits) - 1;
    let mut hits = Vec::new();
    for (bucket, content) in contents.iter().enumerate() {
        for (place, &(check, _)) in content.seeds.iter().enumerate() {
            if draws.random_bool(0.25) {
                let ranks = content.lists[place].len() as u32;
                hits.push((bucket, check, place as u32, draws.random_range(0..ranks)));
            }
        }
    }
    let shuffled = |draws: &mut StdRng, mut items: Vec<_>| {
        for at in (1..items.len()).rev() {
            items.swap(at, draws.random_range(0..=at));
        }
        items
    };
    let hits = shuffled(&mut draws, hits);
    let misses: Vec<(usize, u64)> = (0..hits.len())
        .map(|_| {
            let bucket = draws.random_range(0..contents.len());
            (bucket, draws.random::<u64>() & mask)
        })
        .collect();
    let sketches = &encoded.sketches;
    let found = fastest(hits.len(), || {
        let mut sum = 0u64;
        for &(bucket, check, _, _) in &hits {
            let part = SketchBucket::decode(&sketches[bucket], check_bits).unwrap();
            let (place, id) = part.find(check).unwrap();
            sum += u64::from(place ^ id);
        }
        sum
    });
    let missed = fastest(misses.len(), || {
        let mut sum = 0u64;
        for &(bucket, check) in &misses {
            let part = SketchBucket::decode(&sketches[bucket], check_bits).unwrap();
            sum += part.find(check).map_or(1, |(place, _)| u64::from(place));
        }
        sum
    });
    let locators = &encoded.locators;
    let every_rank = fastest(hits.len(), || {
        let mut sum = 0u64;
        for &(bucket, _, place, _) in &hits {
            let ranks = contents[bucket].lists[place as usize].len() as u32;
            LocatorBucket::lend(&locators[bucket], |part| {
                part.location_ranges(place, 0..ranks, |_, range| {
                    for index in range {
                        sum += u64::from(part.location_at(index));
                    }
                })
            })
            .unwrap();
        }
        sum
    });
    let one_rank = fastest(hits.len(), || {
        let mut sum = 0u64;
        for &(bucket, _, place, rank) in &hits {
            LocatorBucket::lend(&locators[bucket], |part| {
                part.location_ranges(place, [rank], |_, range| {
                    for index in range {
                        sum += u64::from(part.location_at(index));
                    }
                })
            })
            .unwrap();
        }
        sum
    });
    let decoded = fastest(hits.len(), || {
        let (mut pairs, mut offsets, mut values) = (Vec::new(), Vec::new(), Vec::new());
        for (bucket, content) in contents.iter().enumerate() {
            if content.seeds.is_empty() {
                continue;
            }
            let seeds = content.seeds.len() as u32;
            LocatorBucket::lend(&locators[bucket], |part| {
                pairs.clear();
                offsets.clear();
                values.clear();
                part.decode_all_range(0, seeds, &mut pairs, &mut offsets, &mut values)
            })
            .unwrap();
        }
        values.len() as u64
    });
    let values: usize = contents
        .iter()
        .map(|content| content.lists.iter().flatten().flatten().count())
        .sum();
    let walked = fastest(values, || {
        let mut sum = 0u64;
        for bytes in locators.iter().filter(|bytes| !bytes.is_empty()) {
            LocatorBucket::lend(bytes, |part| {
                part.for_each(|place, rank, value| {
                    sum += u64::from(place ^ rank ^ value);
                    Ok(())
                })
            })
            .unwrap();
        }
        sum
    });
    println!(
        "{name}: sketch hit {found:.1} ns miss {missed:.1} ns; locate all ranks {every_rank:.1} \
         ns one rank {one_rank:.1} ns per seed; walk {walked:.2} ns per value; decode all \
         {:.2} ns per seed ({} lookups)",
        decoded * hits.len() as f64 / contents.iter().map(|c| c.seeds.len()).sum::<usize>() as f64,
        hits.len()
    );
}

/// Prints lookup and decode times on each synthetic shard; run with `--ignored --nocapture`.
#[test]
#[ignore = "builds synthetic shards and times decoding"]
fn audit_speed() {
    for fixture in [Fixture::Plasmids, Fixture::Samples, Fixture::Isolates] {
        let (shard, _) = fixture_shard(fixture);
        let file = shard.seed_file();
        for overflow in [false, true] {
            let contents = tier_content(file, overflow);
            if contents.is_empty() {
                continue;
            }
            let check_bits = match overflow {
                true => file.widths().overflow - file.overflow_bucket_bits(),
                false => file.widths().main - file.bucket_bits(),
            };
            let encoded = encode_tier(&contents, check_bits);
            let tier = if overflow { "overflow" } else { "main" };
            bench_tier(&format!("{} {tier}", fixture.name()), &contents, &encoded);
        }
    }
}
