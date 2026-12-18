//! End-to-end tests of shards built in similarity order with clustered sequences: sizes, exact
//! reads, search and screen parity with the input order, reshards and warmed pins.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::*;
use crate::index::{
    IndexFile, Location, Part, Plan, ReshardOptions, Shard, ShardOptions, Split, reshard, warm,
};
use crate::screen::{ScreenConfig, Screener};
use crate::search::EntryEvent;
use crate::seeds::reverse_complement;
use crate::test_support::{
    build_options, no_stop, random_bases, rng, search_config, search_events, with_substitutions,
    write_entries,
};
use rand::RngExt;
use std::collections::BTreeMap;

/// Genomes of three clonal clusters of ten members and five unrelated genomes, interleaved in
/// input order, with the entries of each cluster and the four queries of the searches.
struct Clustered {
    entries: Vec<Vec<Vec<u8>>>,
    members: [Vec<usize>; 3],
    carriers: Vec<usize>,
    queries: [Vec<u8>; 4],
}

/// Members are variants of their ancestor cut into draft contigs at their own places, some
/// reverse complemented, with a run of N and R codes past base 6,000. The even members of
/// cluster 1 carry its accessory contig.
fn clustered() -> Clustered {
    let mut random = rng(0xc105);
    let ancestors: [Vec<u8>; 3] = std::array::from_fn(|_| random_bases(&mut random, 24_000));
    let accessory = random_bases(&mut random, 3_000);
    let mut entries = Vec::new();
    let mut members: [Vec<usize>; 3] = Default::default();
    let mut carriers = Vec::new();
    for member in 0..10 {
        for (cluster, ancestor) in ancestors.iter().enumerate() {
            let mut genome = with_substitutions(&mut random, ancestor, 0.997);
            let gap = random.random_range(8_000..20_000);
            genome[gap..gap + 40].fill(b'N');
            for _ in 0..3 {
                let at = random.random_range(6_000..genome.len());
                genome[at] = b'R';
            }
            let cuts = [
                0,
                random.random_range(6_000..12_000),
                random.random_range(14_000..20_000),
                genome.len(),
            ];
            let mut contigs: Vec<Vec<u8>> = (cuts.windows(2))
                .map(|pair| {
                    let contig = &genome[pair[0]..pair[1]];
                    match random.random_range(0..3) {
                        0 => reverse_complement(contig),
                        _ => contig.to_vec(),
                    }
                })
                .collect();
            if cluster == 1 && member % 2 == 0 {
                contigs.push(accessory.clone());
                carriers.push(entries.len());
            }
            members[cluster].push(entries.len());
            entries.push(contigs);
        }
        if member < 5 {
            let genome = random_bases(&mut random, 20_000);
            entries.push(vec![genome[..9_000].to_vec(), genome[9_000..].to_vec()]);
        }
    }
    let queries = [
        ancestors[0][2_000..4_000].to_vec(),
        accessory[500..2_500].to_vec(),
        random_bases(&mut random, 2_000),
        reverse_complement(&ancestors[2][3_000..5_000]),
    ];
    Clustered {
        entries,
        members,
        carriers,
        queries,
    }
}

/// Builds `directory/NAME.jam` of `inputs` in `order` and opens it.
fn built(directory: &Path, name: &str, inputs: &[EntryInput], order: EntryOrder) -> Shard {
    let mut options = build_options(directory, 2);
    options.parameters.order = order;
    let output = directory.join(format!("{name}.jam"));
    build_shard(inputs, &output, &options).unwrap();
    Shard::open(&output).unwrap()
}

/// Checks that every entry of `shards`, found by its name `entry{index}`, holds its contigs,
/// each by its name `entry{index}_contig{contig}` in any stored order.
fn assert_exact(shards: &[&Shard], entries: &[Vec<Vec<u8>>]) {
    let mut bases = Vec::new();
    let mut seen = 0;
    for shard in shards {
        for (id, record) in shard.manifest().entries.iter().enumerate() {
            let input: usize = record.name.strip_prefix("entry").unwrap().parse().unwrap();
            let packed = shard.packed(id as u32).unwrap();
            let named = packed.contigs(0..packed.contig_count() as u32).unwrap();
            assert_eq!(named.len(), entries[input].len());
            for (&stored, contig) in &named {
                let name = contig
                    .name
                    .strip_prefix(&format!("entry{input}_contig"))
                    .unwrap();
                let sequence = &entries[input][name.parse::<usize>().unwrap()];
                assert_eq!(contig.length, sequence.len() as u64);
                packed
                    .read(stored as usize, 0..sequence.len() as u64, &mut bases)
                    .unwrap();
                assert!(
                    bases == sequence.to_ascii_uppercase(),
                    "{} differs",
                    contig.name
                );
            }
            seen += 1;
        }
    }
    assert_eq!(seen, entries.len());
}

/// The events of a search of `query` in `shards`, by entry name, with their entry ids cleared.
fn named_events(shards: &[&Shard], query: &[u8]) -> BTreeMap<String, Vec<String>> {
    let mut named = BTreeMap::new();
    for shard in shards {
        let (_, events) = search_events(shard, query, false, &search_config(2), false);
        for (entry, events) in events {
            let texts = (events.into_iter())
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
            let name = shard.manifest().entries[entry as usize].name.clone();
            assert!(named.insert(name, texts).is_none());
        }
    }
    named
}

/// The names of the entries with a confirmed event.
fn confirmed(events: &BTreeMap<String, Vec<String>>) -> Vec<String> {
    let found = events
        .iter()
        .filter(|(_, texts)| (texts.iter()).any(|text| text.starts_with("Confirmed")));
    found.map(|(name, _)| name.clone()).collect()
}

fn names_of(indexes: &[usize]) -> Vec<String> {
    let mut names: Vec<String> = indexes.iter().map(|at| format!("entry{at}")).collect();
    names.sort();
    names
}

/// Builds in input and in similarity order agree on every entry, search and screen, while one
/// pack of the clusters and the unrelated genomes makes the sequence file far smaller and the
/// color sets smaller.
#[test]
fn clustered_search_parity() {
    let directory = tempfile::tempdir().unwrap();
    let data = clustered();
    let inputs = write_entries(directory.path(), &data.entries);
    let input = built(directory.path(), "input", &inputs, EntryOrder::Input);
    let similar = built(directory.path(), "similar", &inputs, EntryOrder::Similarity);
    let manifest = similar.manifest();
    assert!(input.manifest().clusters.is_empty());
    assert_eq!(manifest.clusters.len(), 1);
    assert_eq!(manifest.clusters[0].entries, 35);
    let stats = similar.stats();
    assert_eq!((stats.clusters, stats.clustered_entries), (1, 35));
    let clusters: u64 = manifest.clusters.iter().map(|c| c.bytes).sum();
    assert_eq!(stats.delta_bytes, clusters);
    let file_bytes = |shard: &Shard, name: &str| {
        let sequences: u64 = shard
            .manifest()
            .sequence_files
            .iter()
            .map(|f| f.bytes)
            .sum();
        let index = std::fs::metadata(directory.path().join(format!("{name}.jam"))).unwrap();
        let file = shard.seed_file();
        let colors = file
            .color_set_bytes()
            .map_or(0, |range| range.end - range.start);
        (index.len(), file.manifest_range().start, colors, sequences)
    };
    let (input_jam, input_seeds, input_colors, input_seq) = file_bytes(&input, "input");
    let (similar_jam, similar_seeds, similar_colors, similar_seq) = file_bytes(&similar, "similar");
    eprintln!(
        "jam {input_jam} -> {similar_jam} bytes (seeds {input_seeds} -> {similar_seeds}, color \
         sets {input_colors} -> {similar_colors}), jamseq {input_seq} -> {similar_seq} bytes"
    );
    assert!(similar_seeds <= input_seeds && similar_colors < input_colors);
    assert!(similar_jam < input_jam);
    assert!(similar_seq * 3 < input_seq);
    assert_exact(&[&input], &data.entries);
    assert_exact(&[&similar], &data.entries);
    let expected = [
        names_of(&data.members[0]),
        names_of(&data.carriers),
        Vec::new(),
        names_of(&data.members[2]),
    ];
    for (query, wanted) in data.queries.iter().zip(expected) {
        let events = named_events(&[&input], query);
        assert_eq!(confirmed(&events), wanted);
        assert!(named_events(&[&similar], query) == events);
    }
    // An assembly that holds one member of cluster 0 and one unrelated genome.
    let held = [data.members[0][3], 4];
    let assembly = write_assembly(
        directory.path(),
        held.iter().flat_map(|&e| &data.entries[e]),
    );
    let screen = screened(&input, &assembly);
    assert!(screen.0.iter().any(|report| report.contains("entry4/")));
    let member = format!("entry{}/", data.members[0][3]);
    assert!(screen.0.iter().any(|report| report.contains(&member)));
    assert!(screened(&similar, &assembly) == screen);
}

/// Writes `directory/assembly.fa` of these contigs, named `assembly_{index}`.
fn write_assembly<'a>(directory: &Path, contigs: impl Iterator<Item = &'a Vec<u8>>) -> PathBuf {
    let mut fasta = Vec::new();
    for (at, contig) in contigs.enumerate() {
        fasta.extend(format!(">assembly_{at}\n").bytes());
        fasta.extend_from_slice(contig);
        fasta.push(b'\n');
    }
    let assembly = directory.join("assembly.fa");
    std::fs::write(&assembly, fasta).unwrap();
    assembly
}

/// The sorted reports of a screen of `assembly` against `shard`, with its entry counts,
/// fragments and alignments.
fn screened(shard: &Shard, assembly: &Path) -> (Vec<String>, (u64, u64), u64, u64) {
    let screener = Screener::new(shard, ScreenConfig::default()).unwrap();
    let mut reported = Vec::new();
    let summary = screener
        .screen_assembly(assembly, "assembly", no_stop(), &mut |report| {
            reported.push(format!("{report:?}"));
            Ok(())
        })
        .unwrap();
    reported.sort();
    let counts = (summary.surveyed_entries, summary.reported_entries);
    (reported, counts, summary.fragments, summary.alignments)
}

/// Reshards of a clustered shard, pointing into its sequence file or copying the clusters of
/// their entries, keep every entry exactly and search alike.
#[test]
fn clustered_reshard_exact() {
    let directory = tempfile::tempdir().unwrap();
    let data = clustered();
    let inputs = write_entries(directory.path(), &data.entries);
    let similar = built(directory.path(), "similar", &inputs, EntryOrder::Similarity);
    let source = directory.path().join("similar.jam");
    let expected: Vec<_> = (data.queries.iter())
        .map(|query| named_events(&[&similar], query))
        .collect();
    for copy_sequences in [false, true] {
        let output = directory.path().join(format!("split-{copy_sequences}"));
        let options = ReshardOptions {
            split: Split::Shards(2),
            copy_sequences,
            threads: 2,
            temporary_directory: directory.path().to_path_buf(),
        };
        let index: IndexFile = reshard(std::slice::from_ref(&source), &output, &options).unwrap();
        let shards: Vec<Shard> = (index.shards.iter())
            .map(|record| Shard::open(&output.join(&record.file)).unwrap())
            .collect();
        let shards: Vec<&Shard> = shards.iter().collect();
        assert!(
            shards
                .iter()
                .any(|shard| !shard.manifest().clusters.is_empty())
        );
        for shard in &shards {
            let files = &shard.manifest().sequence_files;
            assert!(files.len() == 1 && files[0].path.ends_with(".jamseq"));
            assert_eq!(files[0].path.starts_with(".."), !copy_sequences);
            shard.verify().unwrap();
        }
        assert_exact(&shards, &data.entries);
        for (query, events) in data.queries.iter().zip(&expected) {
            assert!(
                named_events(&shards, query) == *events,
                "copied {copy_sequences}"
            );
        }
    }
}

/// Warmed pins of named entries pin their pack once for all its members, pins of all packed
/// sequences cover the whole sequence file, and entries read exactly from either.
#[test]
fn clustered_warm_exact() {
    use crate::storage::{S3Config, S3Limits};
    use crate::test_support::{runtime, serve_directory};
    let directory = tempfile::tempdir().unwrap();
    let data = clustered();
    let inputs = write_entries(directory.path(), &data.entries);
    let similar = built(directory.path(), "shard", &inputs, EntryOrder::Similarity);
    let (server, _) = serve_directory(directory.path());
    let endpoint = Some(server.address.as_str());
    let config = S3Config::new("local", endpoint, true, S3Limits::default(), runtime());
    let location = Location::s3("s3://bucket/shard.jam", &config.unwrap().unsigned()).unwrap();
    let head = location.head().unwrap();
    let [first, second] = [data.members[1][0], data.members[1][7]].map(|at| format!("entry{at}"));
    let named = Part::Packed(Some(vec![first, second, "entry4".into()]));
    let file = &similar.manifest().sequence_files[0];
    for (index, (parts, whole)) in [
        (vec![Part::Sketch, named], false),
        (vec![Part::Packed(None)], true),
    ]
    .into_iter()
    .enumerate()
    {
        let cache = directory.path().join(format!("cache-{index}"));
        let plan = Plan::choose(&head, 1 << 30, 1 << 30, &parts).unwrap();
        let pins: Vec<_> = plan
            .pins
            .iter()
            .filter(|pin| pin.part == "packed")
            .collect();
        assert_eq!(pins.len(), 1);
        if whole {
            assert_eq!(
                (pins[0].start, pins[0].end, &pins[0].meta),
                (0, file.bytes, &None)
            );
        }
        warm(&location, &head, &plan, &cache).unwrap();
        let options = ShardOptions {
            pins: Some(cache),
            ..ShardOptions::default()
        };
        let shard = Shard::open_with(&location, &options).unwrap();
        assert_exact(&[&shard], &data.entries);
        assert!(
            named_events(&[&shard], &data.queries[1])
                == named_events(&[&similar], &data.queries[1])
        );
    }
}

/// Draft assemblies of two clonal lineages, interleaved: each member has SNPs and indels of 1
/// to 5 kb, breaks into 30 to 60 contigs, mostly at sites its lineage shares as repeats do and at
/// three places of its own, and lists them shuffled.
fn shuffled_drafts(members: usize, length: usize) -> Vec<Vec<Vec<u8>>> {
    let mut random = rng(0xd4af);
    let ancestors: [Vec<u8>; 2] = std::array::from_fn(|_| random_bases(&mut random, length));
    let sites: Vec<f64> = (0..80).map(|_| random.random::<f64>()).collect();
    let mut entries = Vec::new();
    for _ in 0..members {
        for ancestor in &ancestors {
            let mut genome = with_substitutions(&mut random, ancestor, 0.999);
            for _ in 0..random.random_range(2..6) {
                let at = random.random_range(0..genome.len() - 6_000);
                let size = random.random_range(1_000..5_000);
                match random.random::<bool>() {
                    true => drop(genome.drain(at..at + size)),
                    false => {
                        let inserted = random_bases(&mut random, size);
                        genome.splice(at..at, inserted);
                    }
                }
            }
            let scale = genome.len() as f64;
            let mut cuts: Vec<usize> = (1..random.random_range(30..61))
                .map(|piece| match piece <= 3 {
                    true => random.random_range(1..genome.len()),
                    false => (sites[random.random_range(0..sites.len())] * scale) as usize,
                })
                .collect();
            cuts.extend([0, genome.len()]);
            cuts.sort_unstable();
            cuts.dedup();
            let mut contigs: Vec<Vec<u8>> = (cuts.windows(2))
                .map(|pair| genome[pair[0]..pair[1]].to_vec())
                .collect();
            for at in (1..contigs.len()).rev() {
                contigs.swap(at, random.random_range(0..=at));
            }
            entries.push(contigs);
        }
    }
    entries
}

/// The bins of every seed of each entry of `shard` in its stored contig order, by entry and key.
fn stored_bins(shard: &Shard) -> Vec<BTreeMap<u64, Vec<u32>>> {
    let parameters = shard.manifest().parameters;
    let seeder = crate::seeds::Seeder::new(parameters.scheme).unwrap();
    let mut bases = Vec::new();
    (0..shard.manifest().entries.len() as u32)
        .map(|entry| {
            let packed = shard.packed(entry).unwrap();
            let mut bins: BTreeMap<u64, Vec<u32>> = BTreeMap::new();
            let mut start = 0u64;
            for contig in 0..packed.contig_count() {
                let range = packed.contig_range(contig).unwrap();
                assert_eq!(range.start, start, "contigs lie one after another");
                packed
                    .read(contig, 0..range.end - range.start, &mut bases)
                    .unwrap();
                seeder.seeds(&bases, |seed| {
                    let bin = ((start + seed.position) >> parameters.bin_bits) as u32;
                    bins.entry(seed.hash).or_default().push(bin);
                });
                start = range.end;
            }
            for list in bins.values_mut() {
                list.sort_unstable();
                list.dedup();
            }
            bins
        })
        .collect()
}

/// Checks that the locators of `shard` hold exactly the bins of every seed in every entry as
/// its stored contigs give them, and no other pair.
fn assert_locators(shard: &Shard) {
    use crate::index::LocatorBucket;
    use std::collections::HashMap;
    let file = shard.seed_file();
    let expected = stored_bins(shard);
    let mut stored: HashMap<(bool, u32, u32, u32), Vec<u32>> = HashMap::new();
    for overflow in [false, true] {
        let bits = match overflow {
            true => file.overflow_bucket_bits(),
            false => file.bucket_bits(),
        };
        if overflow && bits == 0 {
            continue;
        }
        let buckets: Vec<u32> = (0..1u32 << bits).collect();
        let mut visit = |bucket, part: LocatorBucket<'_>| {
            part.for_each(|place, rank, bin| {
                stored
                    .entry((overflow, bucket, place, rank))
                    .or_default()
                    .push(bin);
                Ok(())
            })
        };
        match overflow {
            true => file.read_overflow_locator_buckets(&buckets, &mut visit),
            false => file.read_locator_buckets(&buckets, &mut visit),
        }
        .unwrap();
    }
    let mut pairs = 0;
    for (entry, bins) in expected.iter().enumerate() {
        let keys: Vec<u64> = bins.keys().copied().collect();
        let found = file.find_seeds(&keys).unwrap();
        let ids = found
            .iter()
            .map(|seed| seed.expect("every seed stored").color_set);
        let sets = file.read_color_sets(ids).unwrap();
        for (seed, wanted) in found.iter().flatten().zip(bins.values()) {
            let set = sets.entries(seed.color_set).unwrap();
            let rank = set
                .binary_search(&(entry as u32))
                .expect("the entry in its set") as u32;
            let at = (seed.overflow, seed.bucket, seed.place, rank);
            assert_eq!(stored.get(&at), Some(wanted), "entry {entry}");
            pairs += 1;
        }
    }
    assert_eq!(pairs, stored.len(), "no pair beyond the entries' seeds");
}

/// The reported alignments of a search of `query` in `shard`, by entry name, with contigs by name.
fn named_decisions(shard: &Shard, query: &[u8]) -> BTreeMap<String, String> {
    use crate::report::DecisionRecord;
    let (_, events) = search_events(shard, query, false, &search_config(2), false);
    let mut named = BTreeMap::new();
    for (entry, events) in events {
        for event in events {
            if let EntryEvent::Confirmed { aligned, contigs } = event {
                let record = DecisionRecord::new(&aligned.decision, &contigs).unwrap();
                let name = shard.manifest().entries[entry as usize].name.clone();
                named.insert(name, format!("{record:?}"));
            }
        }
    }
    named
}

/// Shuffled draft assemblies of clonal lineages, interleaved in the input, keep exact seeds, bins
/// and search results in similarity order, while their locators shrink at least 2.5 times.
#[test]
fn shuffled_drafts_shrink() {
    let directory = tempfile::tempdir().unwrap();
    let entries = shuffled_drafts(25, 2_000_000);
    let inputs = write_entries(directory.path(), &entries);
    let build = |name: &str, order: EntryOrder| {
        let mut options = build_options(directory.path(), 4);
        options.parameters = Parameters {
            order,
            ..Parameters::default()
        };
        let output = directory.path().join(format!("{name}.jam"));
        build_shard(&inputs, &output, &options).unwrap();
        let shard = Shard::open(&output).unwrap();
        let (stats, bytes) = (shard.stats(), std::fs::metadata(&output).unwrap().len());
        let bits = stats.locator_bytes as f64 * 8.0 / shard.manifest().seed_locations as f64;
        eprintln!(
            "{name}: jam {bytes} bytes, locators {} bytes ({bits:.2} bits per seed location)",
            stats.locator_bytes
        );
        (shard, stats.locator_bytes, bytes)
    };
    let (input, input_locators, input_bytes) = build("input", EntryOrder::Input);
    let (similar, similar_locators, similar_bytes) = build("similar", EntryOrder::Similarity);
    let ratio = input_locators as f64 / similar_locators as f64;
    eprintln!(
        "locators {ratio:.2}x smaller, jam {:.2}x smaller",
        input_bytes as f64 / similar_bytes as f64
    );
    assert!(ratio >= 2.5, "{ratio:.2}x");
    assert_eq!(similar.manifest().clusters.len(), 2);
    assert_exact(&[&input], &entries);
    assert_exact(&[&similar], &entries);
    assert_locators(&similar);
    let mut random = rng(0xd4b0);
    for (lineage, contigs) in entries.iter().take(2).enumerate() {
        let long = contigs.iter().max_by_key(|contig| contig.len()).unwrap();
        let at = random.random_range(0..long.len() - 3_000);
        let query = &long[at..at + 3_000];
        let found = named_decisions(&input, query);
        assert!(found.len() >= 10, "lineage {lineage}: {}", found.len());
        assert!(
            named_decisions(&similar, query) == found,
            "lineage {lineage}"
        );
    }
}

/// Mosaic plasmids of `families` backbones: each joins a backbone of its family with SNPs to one
/// to three cassettes and up to two insertion elements, each in either strand, and bases of its
/// own, rotated at random; one in eight is unrelated to all others.
fn mosaic_plasmids(count: usize, families: usize) -> Vec<Vec<Vec<u8>>> {
    let mut random = rng(0x9a5d);
    let mut pool = |count: usize, sizes: Range<usize>| -> Vec<Vec<u8>> {
        (0..count)
            .map(|_| {
                let size = random.random_range(sizes.clone());
                random_bases(&mut random, size)
            })
            .collect()
    };
    let backbones = pool(families, 3_000..10_000);
    let cassettes = pool(families * 3 / 4, 2_000..8_000);
    let elements = pool(4, 800..1_500);
    let mut random = rng(0x9a5e);
    let oriented = |bases: &[u8], random: &mut rand::rngs::StdRng| match random.random::<bool>() {
        true => reverse_complement(bases),
        false => bases.to_vec(),
    };
    (0..count)
        .map(|_| {
            if random.random_range(0..8) == 0 {
                let size = random.random_range(5_000..30_000);
                return vec![random_bases(&mut random, size)];
            }
            let backbone = &backbones[random.random_range(0..backbones.len())];
            let mut parts = vec![with_substitutions(&mut random, backbone, 0.995)];
            for _ in 0..random.random_range(1..4) {
                let cassette = &cassettes[random.random_range(0..cassettes.len())];
                parts.push(oriented(cassette, &mut random));
            }
            for _ in 0..random.random_range(0..3) {
                let element = &elements[random.random_range(0..elements.len())];
                parts.push(oriented(element, &mut random));
            }
            if random.random::<bool>() {
                let size = random.random_range(200..3_000);
                parts.push(random_bases(&mut random, size));
            }
            for at in (1..parts.len()).rev() {
                parts.swap(at, random.random_range(0..=at));
            }
            let mut plasmid = parts.concat();
            let turn = random.random_range(0..plasmid.len());
            plasmid.rotate_left(turn);
            vec![plasmid]
        })
        .collect()
}

/// The bytes of the sequence files of a shard.
fn sequence_bytes(shard: &Shard) -> u64 {
    let files = shard.manifest().sequence_files.iter();
    files.map(|file| file.bytes).sum()
}

/// Mosaic plasmids, two in five of them without a cluster, pack in similarity order into files
/// that share their backbones, cassettes and elements: the sequence file shrinks at least twice
/// against the input order, while entries, searches, a screen and reshards stay exact.
#[test]
fn mosaic_packs_shrink() {
    let directory = tempfile::tempdir().unwrap();
    let entries = mosaic_plasmids(500, 200);
    let inputs = write_entries(directory.path(), &entries);
    let input = built(directory.path(), "input", &inputs, EntryOrder::Input);
    let similar = built(directory.path(), "similar", &inputs, EntryOrder::Similarity);
    let (input_bytes, similar_bytes) = (sequence_bytes(&input), sequence_bytes(&similar));
    let stats = similar.stats();
    eprintln!(
        "jamseq {input_bytes} -> {similar_bytes} bytes ({:.2}x), {} packs of {} entries",
        input_bytes as f64 / similar_bytes as f64,
        stats.clusters,
        stats.clustered_entries
    );
    assert!(similar_bytes * 2 <= input_bytes);
    assert_eq!(stats.clustered_entries, 500);
    assert_eq!(stats.packed_bytes, stats.delta_bytes);
    assert_exact(&[&input], &entries);
    assert_exact(&[&similar], &entries);
    let mut random = rng(0x9a5f);
    let mut queries: Vec<Vec<u8>> = (0..4)
        .map(|at| {
            let plasmid = &entries[at * 97][0];
            let start = random.random_range(0..plasmid.len() - 2_000);
            plasmid[start..start + 2_000].to_vec()
        })
        .collect();
    queries[1] = reverse_complement(&queries[1]);
    queries.push(random_bases(&mut random, 2_000));
    let expected: Vec<_> = (queries.iter())
        .map(|query| named_events(&[&input], query))
        .collect();
    assert!(
        expected[..4]
            .iter()
            .all(|events| !confirmed(events).is_empty())
    );
    for (query, events) in queries.iter().zip(&expected) {
        assert!(named_events(&[&similar], query) == *events);
    }
    let held = [
        &entries[10][0],
        &entries[250][0],
        &random_bases(&mut random, 40_000),
    ];
    let assembly = write_assembly(directory.path(), held.into_iter());
    let screen = screened(&input, &assembly);
    assert!(screen.1.1 >= 2, "{:?}", screen.1);
    assert!(screened(&similar, &assembly) == screen);
    let source = directory.path().join("similar.jam");
    for (parts, copy_sequences) in [(3, false), (1, true)] {
        let output = directory.path().join(format!("split-{parts}"));
        let options = ReshardOptions {
            split: Split::Shards(parts),
            copy_sequences,
            threads: 2,
            temporary_directory: directory.path().to_path_buf(),
        };
        let index = reshard(std::slice::from_ref(&source), &output, &options).unwrap();
        let shards: Vec<Shard> = (index.shards.iter())
            .map(|record| Shard::open(&output.join(&record.file)).unwrap())
            .collect();
        let shards: Vec<&Shard> = shards.iter().collect();
        shards.iter().for_each(|shard| shard.verify().unwrap());
        assert_exact(&shards, &entries);
        for (query, events) in queries.iter().zip(&expected) {
            assert!(named_events(&shards, query) == *events, "{parts} parts");
        }
        if let [whole] = shards[..] {
            assert!(screened(whole, &assembly) == screen);
        }
    }
}

/// Prints the sequence bytes of mosaic plasmids in input and in similarity order, of
/// `MOSAIC_COUNT` plasmids of `MOSAIC_FAMILIES` backbones.
#[test]
#[ignore = "benchmark"]
fn mosaic_pack_sizes() {
    let directory = tempfile::tempdir().unwrap();
    let knob =
        |name: &str, default: usize| std::env::var(name).map_or(default, |n| n.parse().unwrap());
    let count = knob("MOSAIC_COUNT", 500);
    let entries = mosaic_plasmids(count, knob("MOSAIC_FAMILIES", 200));
    let bases: usize = entries.iter().flatten().map(Vec::len).sum();
    let inputs = write_entries(directory.path(), &entries);
    let build = |name: &str, order: EntryOrder| {
        let mut options = build_options(directory.path(), 4);
        options.parameters = Parameters {
            order,
            ..Parameters::default()
        };
        let output = directory.path().join(format!("{name}.jam"));
        let started = std::time::Instant::now();
        build_shard(&inputs, &output, &options).unwrap();
        let took = started.elapsed();
        let shard = Shard::open(&output).unwrap();
        let stats = shard.stats();
        eprintln!(
            "{name}: jamseq {} bytes, packed {} delta {} clusters {} clustered {} in {took:?}",
            sequence_bytes(&shard),
            stats.packed_bytes,
            stats.delta_bytes,
            stats.clusters,
            stats.clustered_entries
        );
        shard
    };
    let input = build("input", EntryOrder::Input);
    let similar = build("similar", EntryOrder::Similarity);
    eprintln!(
        "{count} plasmids, {bases} bases ({} bytes at 2 bits): {:.2}x smaller",
        bases / 4,
        sequence_bytes(&input) as f64 / sequence_bytes(&similar) as f64
    );
    assert_exact(&[&input], &entries);
    assert_exact(&[&similar], &entries);
}

/// Manifest records of entries of these contig counts and bases, for packing decisions.
fn sized_records(sizes: &[(u64, u64)]) -> Vec<EntryRecord> {
    (sizes.iter().enumerate())
        .map(|(at, &(contigs, bases))| EntryRecord {
            name: format!("entry{at}"),
            contigs,
            bases,
            shortest_contig: 1,
            seed_locations: 0,
            sequence: None,
            cluster: None,
            mixed: None,
        })
        .collect()
}

/// The plan of clusters of these sizes in physical order, each led by its first entry.
fn spans_plan(sizes: &[usize]) -> OrderPlan {
    let total = sizes.iter().sum::<usize>() as u32;
    let mut start = 0;
    let (mut cluster_spans, mut rep_of) = (Vec::new(), Vec::new());
    for &size in sizes {
        cluster_spans.push(start..start + size as u32);
        rep_of.push(start);
        start += size as u32;
    }
    let mut plan = OrderPlan {
        to_logical: (0..total).collect(),
        to_physical: Vec::new(),
        cluster_of: Vec::new(),
        rep_of,
        cluster_spans,
    };
    plan.restore(total as usize).unwrap();
    plan
}

/// Members and rescue flags of the stored groups of these entries, each its own cluster.
fn singles(sizes: &[(u64, u64)]) -> Vec<(Vec<u32>, bool)> {
    let plan = spans_plan(&vec![1; sizes.len()]);
    (stored_groups(&plan, &sized_records(sizes)).into_iter())
        .map(|group| (group.members, group.rescue))
        .collect()
}

/// A large or multi-contig entry between small ones is stored alone without closing the open
/// pack; single-contig entries up to 4 Mbp join packs with repeat rescue, isolate drafts do not.
#[test]
fn packs_skip_large() {
    let sizes = [
        (1, 5_000),
        (2, 300_000),
        (1, 6_000),
        (1, 3_000_000),
        (3, 300_000),
        (1, 4_000_001),
        (1, 7_000),
    ];
    let groups = singles(&sizes);
    let expected = [
        (vec![1], false),
        (vec![4], false),
        (vec![5], false),
        (vec![0, 2, 3, 6], true),
    ];
    assert_eq!(groups, expected);
    // A multi-contig cluster of small drafts still packs; one of large drafts stays apart.
    let plan = spans_plan(&[2, 3, 1]);
    let records = sized_records(&[
        (2, 100_000),
        (3, 90_000),
        (40, 2_000_000),
        (38, 2_100_000),
        (41, 1_900_000),
        (1, 9_000),
    ]);
    let groups = stored_groups(&plan, &records);
    assert_eq!(groups.len(), 2);
    assert_eq!(
        (&groups[0].members, groups[0].rescue),
        (&vec![2, 3, 4], false)
    );
    assert_eq!(groups[1].members, [0, 1, 5]);
    assert_eq!(
        (groups[1].spans.as_slice(), groups[1].rescue),
        (&[0, 2][..], true)
    );
}

/// Packs hold at most 1,024 entries and 32,000,000 bases, checked before each cluster joins.
#[test]
fn pack_caps_hold() {
    let counts: Vec<usize> = (singles(&vec![(1, 10_000); 1_100]).iter())
        .map(|(members, rescue)| {
            assert!(rescue);
            members.len()
        })
        .collect();
    assert_eq!(counts, [1_024, 76]);
    let counts: Vec<usize> = (singles(&[(1, 3_000_000); 12]).iter())
        .map(|(members, _)| members.len())
        .collect();
    assert_eq!(counts, [10, 2]);
    // A cluster that alone passes the cap is stored as it is.
    let plan = spans_plan(&[1, 11, 1]);
    let groups = stored_groups(&plan, &sized_records(&vec![(1, 3_000_000); 13]));
    let shapes: Vec<_> = (groups.iter())
        .map(|group| (group.members.len(), group.rescue))
        .collect();
    assert_eq!(shapes, [(11, true), (2, true)]);
}

/// Packs split at the boundaries of their logical clusters, the largest first, until each chunk
/// gets a file; a single cluster is never split.
#[test]
fn chunks_split_packs() {
    let plan = spans_plan(&[1, 1, 1, 1, 1, 1, 3]);
    let records = sized_records(&[(1, 10_000); 9]);
    let pieces = |groups: &[StoredGroup]| {
        let joined: usize = groups.iter().map(|group| group.members.len() - 1).sum();
        9 - joined
    };
    let mut groups = stored_groups(&plan, &records);
    assert_eq!(pieces(&groups), 1);
    keep_pieces(&mut groups, 9, 4);
    let members: Vec<&[u32]> = groups.iter().map(|group| &group.members[..]).collect();
    assert_eq!(members, [&[0, 1, 2][..], &[3, 4], &[5], &[6, 7, 8]]);
    assert_eq!(pieces(&groups), 4);
    assert!(groups.iter().all(|group| group.rescue));
    keep_pieces(&mut groups, 9, 9);
    assert_eq!(groups.last().unwrap().members, [6, 7, 8]);
    assert_eq!(pieces(&groups), 7);
}
