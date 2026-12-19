//! Bucket codec audits on synthetic plasmid, metagenome and isolate shards: byte anatomy,
//! candidate code sizes and decode speed.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::*;
use crate::index::{BuildOptions, Parameters, SeedFile, Shard, build_shard};
use crate::seeds::reverse_complement;
use crate::test_support::{random_bases, rng, with_substitutions, write_entries};
use rand::RngExt;
use rand::rngs::StdRng;
use std::path::{Path, PathBuf};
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
    /// Many more isolates of one smaller species, as in a large ATB shard.
    Clones,
    /// Longitudinal samples of a few hosts that keep their strains, as in a SPIRE gut cohort.
    Cohort,
    /// 250 skewed-size high-diversity metagenome samples, as in a SPIRE shard.
    Meta250,
    /// 500 clonal isolates of one species, as in a large ATB shard.
    Clonal500,
}

impl Fixture {
    fn name(self) -> &'static str {
        match self {
            Self::Plasmids => "plasmids",
            Self::Samples => "samples",
            Self::Isolates => "isolates",
            Self::Clones => "clones",
            Self::Cohort => "cohort",
            Self::Meta250 => "meta250",
            Self::Clonal500 => "clonal500",
        }
    }

    fn entries(self) -> Vec<Vec<Vec<u8>>> {
        let mut draws = rng(0x7a4d_0001 + self as u64);
        match self {
            Self::Plasmids => plasmid_entries(&mut draws),
            Self::Samples => sample_entries(&mut draws),
            Self::Isolates => isolate_entries(&mut draws, 40, 1_500_000),
            Self::Clones => isolate_entries(&mut draws, 240, 400_000),
            Self::Cohort => cohort_entries(&mut draws),
            Self::Meta250 => meta_entries(&mut draws),
            Self::Clonal500 => isolate_entries(&mut draws, 500, 180_000),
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

fn isolate_entries(draws: &mut StdRng, count: usize, length: usize) -> Vec<Vec<Vec<u8>>> {
    let ancestor = random_bases(draws, length);
    let accessory: Vec<Vec<u8>> = (0..30)
        .map(|_| {
            let length = spread_length(draws, 5_000, 40_000);
            random_bases(draws, length)
        })
        .collect();
    (0..count)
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

/// Contigs of `genome` in pieces of 1 to 60 kbp, each kept at `keep` and reoriented at random.
fn assembled(draws: &mut StdRng, genome: &[u8], keep: f64, contigs: &mut Vec<Vec<u8>>) {
    let mut at = 0;
    while at < genome.len() {
        let length = spread_length(draws, 1_000, 60_000).min(genome.len() - at);
        if draws.random_bool(keep) {
            let contig = &genome[at..at + length];
            contigs.push(match draws.random_bool(0.5) {
                true => reverse_complement(contig),
                false => contig.to_vec(),
            });
        }
        at += length + draws.random_range(0..2_000);
    }
}

fn cohort_entries(draws: &mut StdRng) -> Vec<Vec<Vec<u8>>> {
    let species: Vec<Vec<u8>> = (0..60).map(|_| random_bases(draws, 200_000)).collect();
    let hosts: Vec<Vec<Vec<u8>>> = (0..8)
        .map(|_| {
            (0..12)
                .map(|_| {
                    let genome = &species[skewed_pick(draws, species.len())];
                    let identity = draws.random_range(0.97..0.995);
                    with_substitutions(draws, genome, identity)
                })
                .collect()
        })
        .collect();
    (0..48)
        .map(|sample| {
            let mut contigs = Vec::new();
            for strain in &hosts[sample % hosts.len()] {
                if draws.random_bool(0.8) {
                    let drifted = with_substitutions(draws, strain, 0.9995);
                    assembled(draws, &drifted, 0.6, &mut contigs);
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

/// 250 metagenome samples with skewed sizes (16 Kbp to 3 Mbp) and high strain diversity.
fn meta_entries(draws: &mut StdRng) -> Vec<Vec<Vec<u8>>> {
    let species: Vec<Vec<u8>> = (0..320).map(|_| random_bases(draws, 120_000)).collect();
    (0..250)
        .map(|sample| {
            // Power-law size skew: many tiny samples, moderate medium samples, a few huge ones.
            let target = match sample % 25 {
                0 => spread_length(draws, 1_200_000, 3_000_000),
                1..=4 => spread_length(draws, 300_000, 900_000),
                _ => spread_length(draws, 16_000, 180_000),
            };
            let mut contigs = Vec::new();
            let mut bases = 0usize;
            while bases < target * 2 / 3 {
                let genome = &species[skewed_pick(draws, species.len())];
                let identity = draws.random_range(0.96..0.996);
                let span = spread_length(draws, 2_000, 50_000)
                    .min(genome.len())
                    .min(target - bases);
                let start = draws.random_range(0..=genome.len() - span);
                let piece = with_substitutions(draws, &genome[start..start + span], identity);
                let contig = if draws.random_bool(0.5) {
                    reverse_complement(&piece)
                } else {
                    piece
                };
                bases += contig.len();
                contigs.push(contig);
            }
            while bases < target {
                let len = spread_length(draws, 1_500, 32_000).min(target - bases);
                contigs.push(random_bases(draws, len));
                bases += len;
            }
            contigs.sort_by_key(|contig| std::cmp::Reverse(contig.len() / 4_096));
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

/// Byte and count totals of one tier.
#[derive(Debug, Default)]
struct Anatomy {
    buckets: u64,
    seeds: u64,
    singletons: u64,
    pairs: u64,
    values: u64,
    single_pairs: u64,
    single_values: u64,
    zero_lists: u64,
    /// Seeds of one pair with one bin, those of bin zero, and seeds of several pairs whose
    /// lists repeat those of an earlier seed of the bucket.
    simple: u64,
    simple_zero: u64,
    repeated: u64,
    sketch_bytes: u64,
    check_bits: u64,
    id_bits: u64,
    class_bits: u64,
    locator_bytes: u64,
    /// Bytes and buckets of each locator mode: raw, runs, modal, packed, wrapped, layered.
    modes: [(u64, u64); 6],
    /// Smallest bytes with each candidate code where it is smaller.
    candidates: [u64; 6],
}

const CANDIDATES: [&str; 6] = [
    "default-list flag per pair on raw",
    "redundant share bits skipped",
    "two-width values on raw",
    "simple-seed layer over current modes",
    "simple layer with zero flags",
    "best of all",
];

fn audit(contents: &[Content], entries: u64) -> Anatomy {
    let mut sum = Anatomy::default();
    let mut scratch = Vec::new();
    for content in contents {
        sum.buckets += 1;
        let n = content.seeds.len() as u64;
        sum.seeds += n;
        let ids: Vec<u32> = content.seeds.iter().map(|&(_, id)| id).collect();
        let (width, escapes, esc_bits) = choose_width_in(&mut ids.clone());
        sum.id_bits += n * u64::from(width) + escapes as u64 * u64::from(esc_bits);
        sum.singletons += ids.iter().filter(|&&id| u64::from(id) < entries).count() as u64;
        sum.class_bits += class_bits(&ids);
        if n == 0 {
            continue;
        }
        let (seed_pairs, pair_locations, values) = content.flat();
        sum.pairs += pair_locations.len() as u64;
        sum.values += values.len() as u64;
        sum.single_pairs += seed_pairs.iter().filter(|&&count| count == 1).count() as u64;
        sum.single_values += pair_locations.iter().filter(|&&count| count == 1).count() as u64;
        let lists = content.lists.iter().flatten();
        sum.zero_lists += lists.filter(|list| list.as_slice() == [0]).count() as u64;
        let simple = |pairs: &Vec<Vec<u32>>| pairs.len() == 1 && pairs[0].len() == 1;
        for pairs in &content.lists {
            if simple(pairs) {
                sum.simple += 1;
                sum.simple_zero += u64::from(pairs[0][0] == 0);
            }
        }
        let mut seen = crate::FastSet::default();
        for pairs in content.lists.iter().filter(|pairs| pairs.len() > 1) {
            sum.repeated += u64::from(!seen.insert(pairs));
        }
        let mut bytes = Vec::new();
        encode_locator_bucket(
            &seed_pairs,
            &pair_locations,
            &values,
            &[],
            &mut bytes,
            &mut scratch,
        );
        sum.locator_bytes += bytes.len() as u64;
        let layered = LocatorBucket::lend(&bytes, |bucket| Ok(bucket.layer.is_some()));
        let mode = match (layered.unwrap(), is_wrapped(&bytes)) {
            (true, _) => 5,
            (false, true) => 4,
            (false, false) => LocatorBucket::decode(&bytes).unwrap().lists as usize,
        };
        sum.modes[mode].0 += bytes.len() as u64;
        sum.modes[mode].1 += 1;
        let current = bytes.len() as u64;
        let estimates = estimate_lists(&content.lists, &values, mode, current);
        for (slot, estimate) in estimates.into_iter().enumerate() {
            sum.candidates[slot] += estimate.min(current);
        }
    }
    sum
}

/// Id bits of the smaller of the current code and a two-class code: one class bit per seed,
/// ids below a power of two at its width, the others above it at the best width with byte
/// escapes, and four more header bytes.
fn class_bits(ids: &[u32]) -> u64 {
    let width_cost = |values: &[u32]| {
        let (width, escapes, esc_bits) = choose_width_in(&mut values.to_vec());
        values.len() as u64 * u64::from(width) + escapes as u64 * u64::from(esc_bits)
    };
    let mut best = width_cost(ids);
    for split in 0..32 {
        let (low, high): (Vec<u32>, Vec<u32>) = ids.iter().partition(|&&id| id >> split == 0);
        let high: Vec<u32> = high.iter().map(|&id| id - (1 << split)).collect();
        let bits = ids.len() as u64 + low.len() as u64 * split as u64 + width_cost(&high);
        best = best.min(32 + bits);
    }
    best
}

/// Bits of `values` at their best width with byte escapes, without end flags.
fn width_bits(values: &[u32]) -> u64 {
    let (width, escapes, esc_bits) = choose_width_in(&mut values.to_vec());
    values.len() as u64 * u64::from(width) + escapes as u64 * u64::from(esc_bits)
}

/// Estimated bytes of each candidate locator code for these lists.
fn estimate_lists(lists: &[Vec<Vec<u32>>], values: &[u32], mode: usize, current: u64) -> [u64; 6] {
    let pairs: u64 = lists.iter().map(|pairs| pairs.len() as u64).sum();
    let seeds = lists.len() as u64;
    let shape_bits = |values: &[u32]| values.len() as u64 + width_bits(values);
    let bytes = |header: u64, bits: u64| header + bits.div_ceil(8);
    let mut counts: crate::FastMap<&[u32], u64> = crate::FastMap::default();
    for list in lists.iter().flatten() {
        *counts.entry(list).or_default() += 1;
    }
    let default = (counts.iter())
        .max_by_key(|&(list, count)| (*count, std::cmp::Reverse(*list)))
        .map_or(&[][..], |(list, _)| *list);
    let rest: Vec<u32> = (lists.iter().flatten())
        .filter(|list| list.as_slice() != default)
        .flatten()
        .copied()
        .collect();
    let flagged = bytes(16 + 4 * default.len() as u64, 2 * pairs + shape_bits(&rest));
    let single = lists.iter().filter(|pairs| pairs.len() == 1).count() as u64;
    let skipped = match mode {
        1 => current - seeds / 8,
        2 => current - single / 8,
        _ => u64::MAX,
    };
    let mut two = shape_bits(values);
    for small in 0..8u32 {
        let large: Vec<u32> = (values.iter().copied())
            .filter(|&value| value >= 1 << small)
            .collect();
        let count = values.len() as u64;
        let bits = 2 * count + (count - large.len() as u64) * u64::from(small);
        two = two.min(bits + width_bits(&large));
    }
    let two = bytes(12, pairs + two);
    let is_simple = |pairs: &&Vec<Vec<u32>>| pairs.len() == 1 && pairs[0].len() == 1;
    let simple: Vec<u32> = (lists.iter().filter(is_simple))
        .map(|pairs| pairs[0][0])
        .collect();
    let complex: Vec<Vec<Vec<u32>>> = (lists.iter())
        .filter(|pairs| !is_simple(pairs))
        .cloned()
        .collect();
    let inner = match complex.is_empty() {
        true => 0,
        false => {
            let content = Content {
                seeds: Vec::new(),
                lists: complex,
            };
            let (seed_pairs, pair_locations, values) = content.flat();
            let mut out = Vec::new();
            let mut scratch = Vec::new();
            encode_locator_bucket(
                &seed_pairs,
                &pair_locations,
                &values,
                &[],
                &mut out,
                &mut scratch,
            );
            out.len() as u64
        }
    };
    let layered = bytes(8, seeds + width_bits(&simple)) + inner;
    let nonzero: Vec<u32> = simple.iter().copied().filter(|&value| value > 0).collect();
    let zeros = bytes(8, seeds + simple.len() as u64 + width_bits(&nonzero)) + inner;
    let all = flagged.min(skipped).min(two).min(layered).min(zeros);
    [flagged, skipped, two, layered, zeros, all]
}

fn report(fixture: Fixture, path: &Path, file: &SeedFile) {
    let total = std::fs::metadata(path).unwrap().len();
    println!(
        "== {} ({} entries, {total} bytes)",
        fixture.name(),
        file.entry_count()
    );
    let names = [
        "main sketch",
        "overflow sketch",
        "overflow filter",
        "color offsets",
        "color sets",
        "sketch directory",
        "main locators",
        "overflow locators",
        "locator directory",
    ];
    for (index, name) in names.iter().enumerate() {
        let range = file.section_range(index);
        println!("section {index} {name}: {} bytes", range.end - range.start);
    }
    for overflow in [false, true] {
        let contents = tier_content(file, overflow);
        if contents.is_empty() {
            continue;
        }
        let mut anatomy = audit(&contents, file.entry_count());
        let check_bits = match overflow {
            true => file.widths().overflow - file.overflow_bucket_bits(),
            false => file.widths().main - file.bucket_bits(),
        };
        let mut sketch = 0u64;
        let mut scratch = Vec::new();
        for content in &contents {
            let mut bytes = Vec::new();
            encode_sketch_bucket(&content.seeds, check_bits, &mut bytes, &mut scratch);
            sketch += bytes.len() as u64;
            let n = content.seeds.len() as u64;
            if n > 0 {
                let (high, low) = check_split(n, check_bits);
                anatomy.check_bits += (1 << high) + n * u64::from(1 + low);
            }
        }
        anatomy.sketch_bytes = sketch;
        let a = &anatomy;
        let per = |bits: u64| bits as f64 / a.seeds.max(1) as f64;
        println!(
            "tier {}: buckets {} seeds {} singletons {:.1}% pairs {} values {}",
            if overflow { "overflow" } else { "main" },
            a.buckets,
            a.seeds,
            100.0 * a.singletons as f64 / a.seeds.max(1) as f64,
            a.pairs,
            a.values
        );
        let share = |part: u64, whole: u64| 100.0 * part as f64 / whole.max(1) as f64;
        println!(
            "  single-pair seeds {:.1}% single-value pairs {:.1}% [0] lists {:.1}%",
            share(a.single_pairs, a.seeds),
            share(a.single_values, a.pairs),
            share(a.zero_lists, a.pairs)
        );
        println!(
            "  simple seeds {:.1}% (bin 0: {:.1}% of them) repeated multi-pair seeds {:.2}%",
            share(a.simple, a.seeds),
            share(a.simple_zero, a.simple),
            share(a.repeated, a.seeds - a.single_pairs)
        );
        println!(
            "  sketch {} B: checks {:.2} b/seed ids {:.2} b/seed two-class ids {:.2} b/seed",
            a.sketch_bytes,
            per(a.check_bits),
            per(a.id_bits),
            per(a.class_bits)
        );
        println!("  locators {} B", a.locator_bytes);
        for (mode, name) in ["raw", "runs", "modal", "packed", "wrapped", "layered"]
            .iter()
            .enumerate()
        {
            let (bytes, buckets) = a.modes[mode];
            println!("    {name}: {buckets} buckets {bytes} B");
        }
        for (slot, name) in CANDIDATES.iter().enumerate() {
            let bytes = a.candidates[slot];
            let saved = a.locator_bytes as f64 - bytes as f64;
            println!(
                "    candidate {name}: {bytes} B ({:+.2}%)",
                -100.0 * saved / a.locator_bytes.max(1) as f64
            );
        }
    }
}

/// Prints the byte anatomy of each synthetic shard; run with `--ignored --nocapture`.
#[test]
#[ignore = "builds synthetic shards of about 60 to 70 Mbp each"]
fn audit_anatomy() {
    for fixture in [Fixture::Plasmids, Fixture::Samples, Fixture::Isolates] {
        let started = Instant::now();
        let (shard, path) = fixture_shard(fixture);
        println!("built {} in {:?}", fixture.name(), started.elapsed());
        report(fixture, &path, shard.seed_file());
    }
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
                &[],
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

/// The table bytes of one posting: its pair count, the length of each list, then its bins as
/// `push_deltas` codes them, all as varints.
fn posting_bytes(lists: &[Vec<u32>], out: &mut Vec<u8>) {
    let mut buffer = [0u8; 5];
    let mut push = |out: &mut Vec<u8>, value: u32| {
        let used = value.encode_var(&mut buffer);
        out.extend_from_slice(&buffer[..used]);
    };
    out.clear();
    push(out, lists.len() as u32);
    for list in lists {
        push(out, list.len() as u32);
    }
    let (mut values, mut before) = (Vec::new(), None);
    for list in lists {
        push_deltas(list, before, &mut values);
        before = Some(list.as_slice());
    }
    for value in values {
        push(out, value);
    }
}

/// Stored bytes of `stream` in blocks of `block` bytes, each zstd-3 when that saves a sixteenth.
fn block_bytes(stream: &[u8], block: usize, compress: bool) -> u64 {
    let mut total = 0u64;
    for piece in stream.chunks(block) {
        let size = match compress {
            true => zstd::bulk::compress(piece, 3).unwrap().len(),
            false => piece.len(),
        };
        total += size.min(piece.len()) as u64 + 8;
    }
    total
}

/// Bytes of a pilot layout of one bucket: simple seeds and their bins as now, a flag per other
/// seed, the table ids of the referenced ones at one width, and the plain bucket of the rest.
fn referencing_bytes(lists: &[Vec<Vec<u32>>], ids: &[Option<u32>]) -> u64 {
    let simple = |pairs: &Vec<Vec<u32>>| pairs.len() == 1 && pairs[0].len() == 1;
    let bins: Vec<u32> = (lists.iter().filter(|p| simple(p)))
        .map(|p| p[0][0])
        .collect();
    let others = lists.len() - bins.len();
    let referenced: Vec<u32> = ids.iter().flatten().copied().collect();
    let inline: Vec<Vec<Vec<u32>>> = (lists.iter().zip(ids))
        .filter(|(pairs, id)| !simple(pairs) && id.is_none())
        .map(|(pairs, _)| pairs.clone())
        .collect();
    let mut bits = lists.len() as u64 + width_bits(&bins) + others as u64;
    let mut bytes = 8u64;
    if !referenced.is_empty() {
        bytes += 4;
        bits += width_bits(&referenced);
    }
    if !inline.is_empty() {
        let content = Content {
            seeds: Vec::new(),
            lists: inline,
        };
        let (seed_pairs, pair_locations, values) = content.flat();
        let (mut out, mut scratch) = (Vec::new(), Vec::new());
        encode_locator_bucket(
            &seed_pairs,
            &pair_locations,
            &values,
            &[],
            &mut out,
            &mut scratch,
        );
        bytes += out.len() as u64;
    }
    bytes + bits.div_ceil(8)
}

/// Global repeats of the postings of seeds that are not simple, and the projected bytes of
/// deduplicating them into a table, for one tier.
fn audit_tier_postings(name: &str, contents: &[Content]) {
    let simple = |pairs: &Vec<Vec<u32>>| pairs.len() == 1 && pairs[0].len() == 1;
    let mut counts: crate::FastMap<Vec<u8>, (u64, u32)> = crate::FastMap::default();
    let mut key = Vec::new();
    let (mut seeds, mut others, mut simple_seeds) = (0u64, 0u64, 0u64);
    let mut by_pairs = [0u64; 6];
    for content in contents {
        for pairs in &content.lists {
            seeds += 1;
            if simple(pairs) {
                simple_seeds += 1;
                continue;
            }
            others += 1;
            by_pairs[pairs.len().min(5)] += 1;
            posting_bytes(pairs, &mut key);
            let next = counts.len() as u32;
            counts.entry(key.clone()).or_insert((0, next)).0 += 1;
        }
    }
    let mut current = 0u64;
    let mut scratch = Vec::new();
    for content in contents.iter().filter(|content| !content.lists.is_empty()) {
        let (seed_pairs, pair_locations, values) = content.flat();
        let mut out = Vec::new();
        encode_locator_bucket(
            &seed_pairs,
            &pair_locations,
            &values,
            &[],
            &mut out,
            &mut scratch,
        );
        current += out.len() as u64;
    }
    let repeated: u64 = counts
        .values()
        .filter(|(count, _)| *count >= 2)
        .map(|c| c.0)
        .sum();
    let mut histogram = [0u64; 8];
    for &(count, _) in counts.values() {
        histogram[(64 - count.leading_zeros() as usize).min(7)] += count;
    }
    println!(
        "{name}: seeds {seeds} simple {simple_seeds} other {others} distinct postings {} \
         repeated seeds {:.1}% of others; locators now {current} B",
        counts.len(),
        100.0 * repeated as f64 / others.max(1) as f64
    );
    println!(
        "  others by pairs 1..5+: {:?}; seeds by posting count 1,2-3,4-7,..: {:?}",
        &by_pairs[1..],
        &histogram[1..]
    );
    let decoded: crate::FastMap<&Vec<u8>, Vec<Vec<u32>>> = crate::FastMap::default();
    let _ = decoded;
    let mut lists_of: crate::FastMap<Vec<u8>, Vec<Vec<u32>>> = crate::FastMap::default();
    for content in contents {
        for pairs in content.lists.iter().filter(|pairs| !simple(pairs)) {
            posting_bytes(pairs, &mut key);
            lists_of.entry(key.clone()).or_insert_with(|| pairs.clone());
        }
    }
    for (least, large) in [
        (1u64, 0usize),
        (2, 0),
        (2, 32),
        (8, 0),
        (u64::MAX, 32),
        (u64::MAX, 64),
        (8, 32),
    ] {
        let mut admitted: Vec<(&Vec<u8>, u64, u32)> = (counts.iter())
            .filter(|(bytes, (count, _))| *count >= least || large > 0 && bytes.len() >= large)
            .map(|(bytes, &(count, first))| (bytes, count, first))
            .collect();
        let orders = ["content"];
        for order in orders {
            match order {
                "frequency" => admitted.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(b.0))),
                "content" => admitted.sort_by(|a, b| a.0.cmp(b.0)),
                _ => admitted.sort_by(|a, b| {
                    let (x, y) = (&lists_of[a.0], &lists_of[b.0]);
                    x.len().cmp(&y.len()).then_with(|| x.cmp(y))
                }),
            }
            let ids: crate::FastMap<&Vec<u8>, u32> = (admitted.iter().enumerate())
                .map(|(id, item)| (item.0, id as u32))
                .collect();
            let stream: Vec<u8> = admitted
                .iter()
                .flat_map(|item| item.0.iter().copied())
                .collect();
            let sets = admitted.len() as u64;
            let mean = stream.len() as u64 / sets.max(1);
            let offsets = (sets * (2 + u64::from(64 - mean.leading_zeros()))).div_ceil(8)
                + 16 * sets.div_ceil(256);
            let zstd =
                [4usize << 10, 16 << 10, 64 << 10].map(|size| block_bytes(&stream, size, true));
            let raw = block_bytes(&stream, 16 << 10, false);
            let mut buckets = 0u64;
            for content in contents.iter().filter(|content| !content.lists.is_empty()) {
                let bucket_ids: Vec<Option<u32>> = (content.lists.iter())
                    .map(|pairs| {
                        if simple(pairs) {
                            return None;
                        }
                        posting_bytes(pairs, &mut key);
                        ids.get(&key).copied()
                    })
                    .collect();
                let (seed_pairs, pair_locations, values) = content.flat();
                let mut out = Vec::new();
                encode_locator_bucket(
                    &seed_pairs,
                    &pair_locations,
                    &values,
                    &[],
                    &mut out,
                    &mut scratch,
                );
                let referencing = referencing_bytes(&content.lists, &bucket_ids);
                buckets += referencing.min(out.len() as u64);
            }
            let share = |bytes: u64| 100.0 * (bytes as f64 / current.max(1) as f64 - 1.0);
            println!(
                "  >={least}|{large}B {order}: sets {sets} stream {} B zstd4/16/64K {:?} raw {raw} \
                 offsets {offsets} buckets {buckets}; total zstd4 {:+.2}% zstd16 {:+.2}% \
                 zstd64 {:+.2}% raw {:+.2}%",
                stream.len(),
                zstd,
                share(buckets + zstd[0] + offsets),
                share(buckets + zstd[1] + offsets),
                share(buckets + zstd[2] + offsets),
                share(buckets + raw + offsets)
            );
        }
    }
}

/// Prints global repeats of locator postings and projected table bytes on each synthetic shard;
/// run with `--ignored --nocapture`.
#[test]
#[ignore = "builds synthetic shards and audits their postings"]
fn audit_postings() {
    let all = [
        Fixture::Plasmids,
        Fixture::Samples,
        Fixture::Isolates,
        Fixture::Clones,
        Fixture::Cohort,
    ];
    for fixture in all {
        let (shard, path) = fixture_shard(fixture);
        let file = shard.seed_file();
        let total = std::fs::metadata(&path).unwrap().len();
        let locators: u64 = (6..9)
            .map(|index| {
                let range = file.section_range(index);
                range.end - range.start
            })
            .sum();
        println!(
            "== {} file {total} B locator part {locators} B",
            fixture.name()
        );
        for overflow in [false, true] {
            let contents = tier_content(file, overflow);
            if !contents.is_empty() {
                let tier = if overflow { "overflow" } else { "main" };
                audit_tier_postings(&format!("{} {tier}", fixture.name()), &contents);
            }
        }
    }
}

/// A CRC-32 and count of every `(tier, key, entry, bin)` of a shard, with the entries of each
/// seed's color set in rank order.
fn tuple_digest(file: &SeedFile) -> (u32, u64) {
    let mut hasher = crc32fast::Hasher::new();
    let mut tuples = 0u64;
    for overflow in [false, true] {
        let contents = tier_content(file, overflow);
        let ids = contents.iter().flat_map(|content| content.seeds.iter());
        let sets = file
            .read_color_sets(ids.map(|&(_, id)| crate::index::ColorSetId(id)))
            .unwrap();
        for (bucket, content) in contents.iter().enumerate() {
            for (&(check, id), pairs) in content.seeds.iter().zip(&content.lists) {
                let entries = sets.entries(crate::index::ColorSetId(id)).unwrap();
                assert_eq!(entries.len(), pairs.len());
                for (&entry, list) in entries.iter().zip(pairs) {
                    for &bin in list {
                        let words = [u64::from(overflow), bucket as u64, check];
                        for word in words.into_iter().chain([u64::from(entry), u64::from(bin)]) {
                            hasher.update(&word.to_le_bytes());
                        }
                        tuples += 1;
                    }
                }
            }
        }
    }
    (hasher.finalize(), tuples)
}

/// Seconds of Stage 2 style lookups of `seeds` (bucket, place, ranks), sorted, through the
/// seeds file in chunks of 1,024 seeds; `all` reads every rank, else the first given one.
fn lookup_pass(file: &SeedFile, seeds: &[(u32, u32, u32, u32)], all: bool) -> (f64, u64) {
    let started = Instant::now();
    let mut sum = 0u64;
    for chunk in seeds.chunks(1_024) {
        let mut buckets: Vec<u32> = chunk.iter().map(|seed| seed.0).collect();
        buckets.dedup();
        let mut next = 0;
        file.read_locator_buckets(&buckets, |bucket, part| {
            while let Some(&(_, place, ranks, rank)) =
                chunk.get(next).filter(|seed| seed.0 == bucket)
            {
                next += 1;
                let mut take = |_, range: std::ops::Range<u64>| {
                    for index in range {
                        sum = sum.wrapping_add(u64::from(part.location_at(index)));
                    }
                };
                match all {
                    true => part.location_ranges(place, 0..ranks, &mut take)?,
                    false => part.location_ranges(place, [rank], &mut take)?,
                }
            }
            Ok(())
        })
        .unwrap();
    }
    (started.elapsed().as_secs_f64(), sum)
}

/// Prints the tuple digest of each synthetic shard of `JAM_AUDIT_TAG`, and Stage 2 lookup and
/// whole-tier decode times through the seeds file: the first pass of a freshly opened shard
/// (cold) and the fastest of five more (warm); run with `--ignored --nocapture`.
#[test]
#[ignore = "builds synthetic shards and times locator reads"]
fn audit_lookups() {
    let all = [
        Fixture::Plasmids,
        Fixture::Samples,
        Fixture::Isolates,
        Fixture::Clones,
        Fixture::Cohort,
    ];
    let only = std::env::var("JAM_AUDIT_ONLY").ok();
    for fixture in all {
        if only.as_deref().is_some_and(|name| name != fixture.name()) {
            continue;
        }
        let (shard, path) = fixture_shard(fixture);
        let file = shard.seed_file();
        let (digest, tuples) = tuple_digest(file);
        let total = std::fs::metadata(&path).unwrap().len();
        let locators = file.locator_part().map_or(0, |part| part.end - part.start);
        println!(
            "== {} file {total} B locator part {locators} B tuples {tuples} digest {digest:08x}",
            fixture.name()
        );
        let contents = tier_content(file, false);
        let mut draws = rng(0xbe4d);
        let mut seeds = Vec::new();
        for (bucket, content) in contents.iter().enumerate() {
            for (place, pairs) in content.lists.iter().enumerate() {
                if draws.random_bool(0.25) {
                    let ranks = pairs.len() as u32;
                    let rank = draws.random_range(0..ranks);
                    seeds.push((bucket as u32, place as u32, ranks, rank));
                }
            }
        }
        let values: u64 = (contents.iter())
            .map(|content| content.lists.iter().flatten().flatten().count() as u64)
            .sum();
        drop(shard);
        for all in [false, true] {
            let shard = Shard::open(&path).unwrap();
            let (cold, sum) = lookup_pass(shard.seed_file(), &seeds, all);
            let mut warm = f64::MAX;
            for _ in 0..5 {
                let (seconds, again) = lookup_pass(shard.seed_file(), &seeds, all);
                assert_eq!(again, sum);
                warm = warm.min(seconds);
            }
            let per = |seconds: f64| seconds * 1e9 / seeds.len().max(1) as f64;
            println!(
                "  {} rank(s): cold {:.1} ns warm {:.1} ns per seed ({} seeds, sum {sum})",
                if all { "all" } else { "one" },
                per(cold),
                per(warm),
                seeds.len()
            );
        }
        let shard = Shard::open(&path).unwrap();
        let file = shard.seed_file();
        let buckets: Vec<u32> = (0..1u32 << file.bucket_bits()).collect();
        let mut walks = Vec::new();
        for _ in 0..4 {
            let started = Instant::now();
            let mut sum = 0u64;
            file.read_locator_buckets(&buckets, |_, part| {
                part.for_each(|place, rank, value| {
                    sum = sum.wrapping_add(u64::from(place ^ rank ^ value));
                    Ok(())
                })
            })
            .unwrap();
            let walked = started.elapsed().as_secs_f64();
            let started = Instant::now();
            let (mut pairs, mut offsets, mut decoded) = (Vec::new(), Vec::new(), Vec::new());
            file.read_locator_buckets(&buckets, |bucket, part| {
                let seeds = contents[bucket as usize].seeds.len() as u32;
                part.decode_all_range(0, seeds, &mut pairs, &mut offsets, &mut decoded)
            })
            .unwrap();
            assert_eq!(decoded.len() as u64, values);
            walks.push((walked, started.elapsed().as_secs_f64(), sum));
        }
        let per = |seconds: f64| seconds * 1e9 / values.max(1) as f64;
        let cold = walks[0];
        let warm = (walks.iter().skip(1)).fold((f64::MAX, f64::MAX), |best, walk| {
            (best.0.min(walk.0), best.1.min(walk.1))
        });
        println!(
            "  walk cold {:.2} warm {:.2} ns per value; range decode cold {:.2} warm {:.2} ns \
             per value ({values} values)",
            per(cold.0),
            per(warm.0),
            per(cold.1),
            per(warm.1)
        );
    }
}

/// Process user+system CPU seconds from `/proc/self/stat`.
fn cpu_seconds() -> f64 {
    let Ok(text) = std::fs::read_to_string("/proc/self/stat") else {
        return 0.0;
    };
    let Some(end) = text.rfind(')') else {
        return 0.0;
    };
    let mut fields = text[end + 2..].split_whitespace();
    let utime: f64 = fields.nth(11).and_then(|s| s.parse().ok()).unwrap_or(0.0);
    let stime: f64 = fields.next().and_then(|s| s.parse().ok()).unwrap_or(0.0);
    (utime + stime) / 100.0
}

/// Builds and benchmarks the 250-sample metagenome and 500-genome clonal fixtures end to end.
#[test]
#[ignore = "benchmarks metagenome and clonal shard build, size, and lookup latency"]
fn audit_release() {
    let tag = std::env::var("JAM_AUDIT_TAG").unwrap_or_else(|_| "current".into());
    for fixture in [Fixture::Meta250, Fixture::Clonal500] {
        let root = audit_root().join(fixture.name());
        let fasta = root.join("fasta");
        let inputs: Vec<_> = match fasta.join("done").exists() {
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
        let output = root.join(&tag).join("shard.jam");
        let _ = std::fs::remove_file(&output);
        let work = root.join(format!("{tag}-work"));
        let _ = std::fs::remove_dir_all(&work);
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
        let cpu0 = cpu_seconds();
        let wall0 = Instant::now();
        build_shard(&inputs, &output, &options).unwrap();
        let wall = wall0.elapsed().as_secs_f64();
        let cpu = cpu_seconds() - cpu0;
        std::fs::remove_dir_all(&work).unwrap();

        let shard = Shard::open(&output).unwrap();
        let file = shard.seed_file();
        let total = std::fs::metadata(&output).unwrap().len();
        let sec = |i: usize| {
            let r = file.section_range(i);
            r.end - r.start
        };
        let sketch_bytes = sec(0) + sec(1);
        let color_bytes = sec(3) + sec(4);
        let loc_bucket_bytes = sec(6) + sec(7);
        let posting_bytes = file.posting_section_bytes();
        let loc_part = file.locator_part().map_or(0, |r| r.end - r.start);
        let (digest, tuples) = tuple_digest(file);
        // Count how many Section 9 postings are actually referenced by buckets.
        let total_postings =
            super::super::bits::u64_at(file.header(), super::super::seed_file::POSTINGS_AT)
                .unwrap_or(0);
        let mut used_ids = crate::FastSet::default();
        let mut id_buf = Vec::new();
        let main_buckets: Vec<u32> = (0..1u32 << file.bucket_bits()).collect();
        file.read_locator_buckets(&main_buckets, |_, part| {
            id_buf.clear();
            part.named_ids(&mut id_buf);
            used_ids.extend(id_buf.iter().copied());
            Ok(())
        })
        .unwrap();
        if file.overflow_bucket_bits() > 0 {
            let ov_buckets: Vec<u32> = (0..1u32 << file.overflow_bucket_bits()).collect();
            file.read_overflow_locator_buckets(&ov_buckets, |_, part| {
                id_buf.clear();
                part.named_ids(&mut id_buf);
                used_ids.extend(id_buf.iter().copied());
                Ok(())
            })
            .unwrap();
        }
        println!(
            "== {} [{tag}] build wall={wall:.3}s cpu={cpu:.3}s total={total} B \
             sketch={sketch_bytes} color={color_bytes} loc_buckets={loc_bucket_bytes} \
             postings={posting_bytes} loc_part={loc_part} dir={}+{} \
             posting_ids={}/{total_postings} tuples={tuples} digest={digest:08x}",
            fixture.name(),
            sec(5),
            sec(8),
            used_ids.len()
        );
        let contents = tier_content(file, false);
        let check_bits = file.widths().main - file.bucket_bits();
        let enc_cpu0 = cpu_seconds();
        let enc_wall0 = Instant::now();
        let encoded = encode_tier(&contents, check_bits);
        let enc_wall = enc_wall0.elapsed().as_secs_f64();
        let enc_cpu = cpu_seconds() - enc_cpu0;
        let sk_raw: usize = encoded.sketches.iter().map(Vec::len).sum();
        let loc_raw: usize = encoded.locators.iter().map(Vec::len).sum();
        println!(
            "  encode_tier wall={enc_wall:.3}s cpu={enc_cpu:.3}s sketch_raw={sk_raw} \
             loc_raw={loc_raw} (no postings)"
        );
        bench_tier(&format!("{} main", fixture.name()), &contents, &encoded);
    }
}

/// Benchmarks SPIRE-scale sketch (E=2000, C_multi=25M) and skewed locator buckets directly.
#[test]
#[ignore = "benchmarks SPIRE-scale bucket size, encode speed, and lookup speed"]
fn spire_bench() {
    let mut draws = rng(0x5b12e);
    let buckets = 2_000usize;
    let check_bits = 24u32;
    let entries = 2_000u32;
    let max_multi = 25_000_000u32;

    // 1. SPIRE-scale sketch buckets: 65% singletons (0..2000), 35% Zipfian multi-entry (2000..25M).
    let mut sketch_inputs: Vec<Vec<(u64, u32)>> = Vec::with_capacity(buckets);
    for _ in 0..buckets {
        let count = draws.random_range(160..240);
        let mut checks: Vec<u64> = (0..count)
            .map(|_| draws.random::<u64>() & ((1 << check_bits) - 1))
            .collect();
        checks.sort_unstable();
        checks.dedup();
        let seeds = checks
            .into_iter()
            .map(|c| {
                let u: f64 = draws.random();
                let id = if u < 0.65 {
                    draws.random_range(0..entries)
                } else if u < 0.77 {
                    entries + draws.random_range(0..2_048)
                } else if u < 0.87 {
                    entries + draws.random_range(2_048..65_536)
                } else {
                    entries + draws.random_range(65_536..max_multi)
                };
                (c, id)
            })
            .collect();
        sketch_inputs.push(seeds);
    }

    let mut sketches = Vec::with_capacity(buckets);
    let mut scratch = Vec::new();
    let t0 = Instant::now();
    for seeds in &sketch_inputs {
        let mut out = Vec::new();
        encode_sketch_bucket(seeds, check_bits, &mut out, &mut scratch);
        sketches.push(out);
    }
    let sk_enc_ms = t0.elapsed().as_secs_f64() * 1e3;
    let total_seeds: usize = sketch_inputs.iter().map(Vec::len).sum();
    let sk_bytes: usize = sketches.iter().map(Vec::len).sum();
    let mut hits = Vec::new();
    for (b, seeds) in sketch_inputs.iter().enumerate() {
        for &(c, id) in seeds.iter().step_by(2) {
            hits.push((b, c, id));
        }
    }
    let hit_ns = fastest(hits.len(), || {
        let mut sum = 0u64;
        for &(b, c, expected) in &hits {
            let bucket = SketchBucket::decode(&sketches[b], check_bits).unwrap();
            let (place, id) = bucket.find(c).unwrap();
            debug_assert_eq!(id, expected);
            sum += u64::from(place ^ id);
        }
        sum
    });
    let miss_ns = fastest(hits.len(), || {
        let mut sum = 0u64;
        for &(b, c, _) in &hits {
            let bucket = SketchBucket::decode(&sketches[b], check_bits).unwrap();
            sum += bucket.find(c ^ 1).map_or(1, |(p, id)| u64::from(p ^ id));
        }
        sum
    });
    println!(
        "SPIRE sketch ({total_seeds} seeds): {sk_bytes} B ({:.2} b/seed), encode {sk_enc_ms:.1} \
         ms, hit {hit_ns:.1} ns, miss {miss_ns:.1} ns",
        sk_bytes as f64 * 8.0 / total_seeds as f64
    );

    // 2. SPIRE-scale skewed metagenome locator buckets: 70% simple (skewed 10..18-bit bins),
    // 30% multi-entry (2..12 entries with uncorrelated random 10..18-bit bins).
    let sample_max: Vec<u32> = (0..250)
        .map(|s| match s % 25 {
            0 => 220_000,
            1..=4 => 50_000,
            5..=12 => 10_000,
            _ => 1_500,
        })
        .collect();
    let mut loc_inputs = Vec::with_capacity(buckets);
    for _ in 0..buckets {
        let n = draws.random_range(160..240);
        let (mut sp, mut pl, mut vals) = (Vec::with_capacity(n), Vec::new(), Vec::new());
        for _ in 0..n {
            if draws.random_bool(0.70) {
                let s = draws.random_range(0..sample_max.len());
                sp.push(1);
                pl.push(1);
                vals.push(draws.random_range(0..sample_max[s]));
            } else {
                let pairs = draws.random_range(2..10);
                sp.push(pairs);
                for _ in 0..pairs {
                    let s = draws.random_range(0..sample_max.len());
                    pl.push(1);
                    vals.push(draws.random_range(0..sample_max[s]));
                }
            }
        }
        loc_inputs.push((sp, pl, vals));
    }
    let mut locators = Vec::with_capacity(buckets);
    let t0 = Instant::now();
    for (sp, pl, vals) in &loc_inputs {
        let mut out = Vec::new();
        encode_locator_bucket(sp, pl, vals, &[], &mut out, &mut scratch);
        locators.push(out);
    }
    let loc_enc_ms = t0.elapsed().as_secs_f64() * 1e3;
    let loc_bytes: usize = locators.iter().map(Vec::len).sum();
    let loc_vals: usize = loc_inputs.iter().map(|(_, _, v)| v.len()).sum();
    let loc_lookup_ns = fastest(buckets * 40, || {
        let mut sum = 0u64;
        for (b, bytes) in locators.iter().enumerate() {
            let n = loc_inputs[b].0.len() as u32;
            LocatorBucket::lend(bytes, |part| {
                for place in (0..n).step_by(5).take(40) {
                    part.location_ranges(place, [0], |_, range| {
                        for i in range {
                            sum += u64::from(part.location_at(i));
                        }
                    })?;
                }
                Ok(())
            })
            .unwrap();
        }
        sum
    });
    println!(
        "SPIRE locator ({loc_vals} vals): {loc_bytes} B ({:.2} b/val), encode {loc_enc_ms:.1} \
         ms, lookup {loc_lookup_ns:.1} ns",
        loc_bytes as f64 * 8.0 / loc_vals as f64
    );
}
