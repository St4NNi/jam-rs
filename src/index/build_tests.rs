//! End-to-end tests of shards built in similarity order with clustered sequences: sizes, exact
//! reads, search and screen parity with the input order, reshards and warmed pins.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::*;
use crate::index::delta::{ClusterSequence, encode_cluster};
use crate::index::packed::{MixedSample, PackOpener};
use crate::index::shard::checked_table;
use crate::index::{
    IndexFile, Location, Part, Plan, ReshardOptions, Shard, ShardOptions, Split, reshard, warm,
};
use crate::screen::{ScreenConfig, Screener};
use crate::search::{EntryEvent, SearchConfig, SearchStage};
use crate::seeds::reverse_complement;
use crate::storage::SliceSource;
use crate::test_support::{
    build_options, no_stop, random_bases, rng, search_config, search_events, with_substitutions,
    write_entries,
};
use rand::RngExt;
use std::collections::BTreeMap;
use std::sync::atomic::{AtomicUsize, Ordering};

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

/// The bins of every seed of each entry of `shard` in the input contig order of `entries`,
/// which its name `entry{index}` gives, by entry and key. The entry stores its contigs in that
/// order, one after another.
fn input_bins(shard: &Shard, entries: &[Vec<Vec<u8>>]) -> Vec<BTreeMap<u64, Vec<u32>>> {
    let parameters = shard.manifest().parameters;
    let seeder = crate::seeds::Seeder::new(parameters.scheme).unwrap();
    (shard.manifest().entries.iter().enumerate())
        .map(|(id, record)| {
            let input: usize = record.name.strip_prefix("entry").unwrap().parse().unwrap();
            let packed = shard.packed(id as u32).unwrap();
            let named = packed.contigs(0..packed.contig_count() as u32).unwrap();
            let mut bins: BTreeMap<u64, Vec<u32>> = BTreeMap::new();
            let mut start = 0u64;
            for (at, contig) in entries[input].iter().enumerate() {
                let range = packed.contig_range(at).unwrap();
                assert_eq!(range, start..start + contig.len() as u64, "{}", record.name);
                let name = format!("entry{input}_contig{at}");
                assert_eq!(named[&(at as u32)].name, name, "stored in input order");
                seeder.seeds(contig, |seed| {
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
/// its input contigs `entries` give them, and no other pair.
fn assert_locators(shard: &Shard, entries: &[Vec<Vec<u8>>]) {
    use crate::index::LocatorBucket;
    use std::collections::HashMap;
    let file = shard.seed_file();
    let expected = input_bins(shard, entries);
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
            true => file.load_overflow_locators(&buckets, &mut visit),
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

/// Shuffled draft assemblies of clonal lineages, interleaved in the input, keep their input
/// contig order, exact seeds, bins and search results in similarity order, while delta storage
/// shrinks their sequence files at least 12 times and the color sets shrink.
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
        let colors =
            (shard.seed_file().color_set_bytes()).map_or(0, |range| range.end - range.start);
        let jam = std::fs::metadata(&output).unwrap().len();
        let sizes = [
            shard.stats().locator_bytes,
            colors,
            jam,
            sequence_bytes(&shard),
        ];
        eprintln!("{name}: locators, color sets, jam and jamseq {sizes:?} bytes");
        (shard, sizes)
    };
    let (input, input_sizes) = build("input", EntryOrder::Input);
    let (similar, similar_sizes) = build("similar", EntryOrder::Similarity);
    let ratios: Vec<f64> = (input_sizes.iter().zip(similar_sizes))
        .map(|(&input, similar)| input as f64 / similar as f64)
        .collect();
    eprintln!("smaller in similarity order: {ratios:.2?}");
    // Input-order bins keep the locators; the clusters delta-code both lineages.
    assert!(
        ratios[0] >= 1.0 && ratios[1] > 1.0 && ratios[2] >= 1.0,
        "{ratios:.2?}"
    );
    assert!(ratios[3] >= 12.0, "{ratios:.2?}");
    assert_eq!(similar.manifest().clusters.len(), 2);
    assert_exact(&[&input], &entries);
    assert_exact(&[&similar], &entries);
    assert_locators(&input, &entries);
    assert_locators(&similar, &entries);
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

/// A genome with a segment at two places, whole, then two members of a seeded contig, a seedless
/// tip 160 bases before or right at the end of the first bin, and the rest, later part first,
/// then two unrelated genomes; with the queries ending on each tip and the copied segment.
fn boundary_entries() -> (Vec<Vec<Vec<u8>>>, [Vec<u8>; 3]) {
    let mut random = rng(0xb1a5);
    let seeder = Seeder::new(Parameters::default().scheme).unwrap();
    let copy = random_bases(&mut random, 1_500);
    let mut genome = random_bases(&mut random, 48_000);
    genome.splice(36_000..36_000, copy.iter().copied());
    genome.splice(24_000..24_000, copy.iter().copied());
    // Runs of 23 bases between the N codes are shorter than a seed.
    let mut tip = random_bases(&mut random, 96);
    for at in (23..tip.len()).step_by(24) {
        tip[at] = b'N';
    }
    let mut seeds = 0;
    seeder.seeds(&tip, |_| seeds += 1);
    assert_eq!(seeds, 0);
    let bin = 1 << Parameters::default().bin_bits;
    let mut entries = vec![vec![genome.clone()]];
    let mut queries = Vec::new();
    for cut in [bin - 160, bin] {
        let middle = 34_000;
        let contigs = [
            &genome[..cut],
            &tip,
            &genome[middle..],
            &genome[cut..middle],
        ];
        entries.push(contigs.map(<[u8]>::to_vec).to_vec());
        queries.push([&genome[cut - 1_500..cut], &tip[..]].concat());
    }
    entries.extend((0..2).map(|_| vec![random_bases(&mut random, 20_000)]));
    let tie = copy.clone();
    (entries, [queries.remove(0), queries.remove(0), tie])
}

/// The names of the contigs of the alignment windows of each entry for a search of `query` in
/// `shard` up to stage 2.
fn window_contigs(shard: &Shard, query: &[u8]) -> BTreeMap<String, Vec<String>> {
    let config = SearchConfig {
        last_stage: SearchStage::Locate,
        ..search_config(2)
    };
    let (_, events) = search_events(shard, query, false, &config, false);
    let mut named = BTreeMap::new();
    for (entry, events) in events {
        for event in events {
            if let EntryEvent::Located(_, contigs) = event {
                let names = contigs.into_values().map(|contig| contig.name).collect();
                named.insert(shard.manifest().entries[entry as usize].name.clone(), names);
            }
        }
    }
    named
}

/// A seedless tip next to a seeded contig is aligned exactly when it shares the hit's bin in
/// the input, and similarity order and its reshards keep every window, fragment, alternative,
/// CIGAR and decision of the input order, also for a segment with two equal copies.
#[test]
fn bin_boundary_parity() {
    let directory = tempfile::tempdir().unwrap();
    let (entries, queries) = boundary_entries();
    let inputs = write_entries(directory.path(), &entries);
    let build = |name: &str, order: EntryOrder| {
        let mut options = build_options(directory.path(), 2);
        options.parameters = Parameters {
            order,
            ..Parameters::default()
        };
        let output = directory.path().join(format!("{name}.jam"));
        build_shard(&inputs, &output, &options).unwrap();
        Shard::open(&output).unwrap()
    };
    let input = build("input", EntryOrder::Input);
    let similar = build("similar", EntryOrder::Similarity);
    let plan = similar.manifest().order.as_ref().unwrap();
    assert!(plan.cluster_spans.iter().any(|span| span.len() == 3));
    assert_eq!(similar.manifest().clusters.len(), 1);
    for shard in [&input, &similar] {
        assert_exact(&[shard], &entries);
        assert_locators(shard, &entries);
    }
    let windows = window_contigs(&input, &queries[0]);
    assert!(windows["entry1"].contains(&"entry1_contig1".to_string()));
    let windows = window_contigs(&input, &queries[1]);
    assert!(!windows["entry2"].contains(&"entry2_contig1".to_string()));
    let tied = named_decisions(&input, &queries[2]);
    assert!(
        tied.values()
            .all(|record| record.contains("alternatives: [FragmentRecord"))
    );
    let expected: Vec<_> = (queries.iter())
        .map(|query| {
            let events = named_events(&[&input], query);
            assert!(!confirmed(&events).is_empty());
            let found = (
                named_decisions(&input, query),
                window_contigs(&input, query),
            );
            assert!(named_events(&[&similar], query) == events);
            assert!(
                (
                    named_decisions(&similar, query),
                    window_contigs(&similar, query)
                ) == found
            );
            events
        })
        .collect();
    let source = directory.path().join("similar.jam");
    for (parts, copy_sequences) in [(2, false), (1, true)] {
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
        for shard in &shards {
            assert_locators(shard, &entries);
        }
        for (query, events) in queries.iter().zip(&expected) {
            assert!(named_events(&shards, query) == *events, "{parts} parts");
        }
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

/// A cluster with an entry too long for a shared reference stores every entry alone, and the
/// open pack stays open past it.
#[test]
fn giants_stored_alone() {
    let plan = spans_plan(&[1, 3, 1, 2]);
    let sizes = [
        (1, 5_000),
        (4, 9_000_000),
        (9, MAX_ENTRY + 1),
        (4, 9_000_000),
        (1, 6_000),
        (9, MAX_ENTRY),
        (4, 9_000_000),
    ];
    let groups = stored_groups(&plan, &sized_records(&sizes));
    let members: Vec<&[u32]> = groups.iter().map(|g| g.members.as_slice()).collect();
    assert_eq!(members, [&[1][..], &[2], &[3], &[5, 6], &[0, 4]]);
}

/// Pieces that no cluster stores move from the raw slabs into their own, packed smaller where
/// that pays and byte for byte otherwise, and read back once the raw slabs are gone.
#[test]
fn settled_slabs_exact() {
    let dir = tempfile::tempdir().unwrap();
    let mut random = rng(0x51ab);
    let entries: Vec<Vec<u8>> = vec![
        at_coding_dna(&mut random, 90_000),
        random_bases(&mut random, 40_000),
        random_bases(&mut random, 300),
        at_coding_dna(&mut random, 150_001),
    ];
    let raw = SlabStore::create(dir.path(), "raw", 2).unwrap();
    let kept = SlabStore::create(dir.path(), "kept", 2).unwrap();
    let mut records = Vec::new();
    for (at, bases) in entries.iter().enumerate() {
        let mut writer = PackedWriter::new();
        writer
            .add_contig(format!("c{at}").as_bytes(), bases)
            .unwrap();
        records.push(raw.write_packed(at, writer, false).unwrap());
    }
    raw.flush().unwrap();
    let settled: Vec<SequenceRecord> = (records.iter().enumerate())
        .map(|(at, record)| settle_slab_piece((&raw, &kept), at, record).unwrap())
        .collect();
    let files = |name: &str| {
        (std::fs::read_dir(dir.path()).unwrap())
            .map(|file| file.unwrap().file_name().into_string().unwrap())
            .filter(|file| file.starts_with(name))
            .count()
    };
    assert_eq!((files("raw"), files("kept")), (2, 2));
    raw.remove().unwrap();
    kept.flush().unwrap();
    assert_eq!((files("raw"), files("kept")), (0, 2));
    for (at, (record, bases)) in settled.iter().zip(&entries).enumerate() {
        let smaller = record.bytes < records[at].bytes;
        assert_eq!(smaller, at % 3 == 0, "entry {at}");
        let source = kept.slice(record).unwrap();
        let mut bytes = vec![0; source.size() as usize];
        source.read_exact_at(0, &mut bytes).unwrap();
        assert_eq!(hex::encode(Sha256::digest(&bytes)), record.sha256);
        let (table, names) = read_table_header(source.as_ref()).unwrap();
        let packed = PackedSequence::open_checked(source, Arc::new(table), names);
        let mut out = Vec::new();
        packed.read_bases(0..bases.len() as u64, &mut out).unwrap();
        assert!(out == *bases, "entry {at}");
    }
}

/// Packs split at the boundaries of their logical clusters, the largest first, until each chunk
/// gets a file; only then a cluster splits in half, until every entry may stand alone.
#[test]
fn chunks_split_packs() {
    let plan = spans_plan(&[1, 1, 1, 1, 1, 1, 3]);
    let records = sized_records(&[(1, 10_000); 9]);
    let pieces = |groups: &[StoredGroup]| {
        let joined: usize = groups.iter().map(|group| group.members.len() - 1).sum();
        9 - joined
    };
    let members = |groups: &[StoredGroup]| -> Vec<Vec<u32>> {
        groups.iter().map(|group| group.members.clone()).collect()
    };
    let mut groups = stored_groups(&plan, &records);
    assert_eq!(pieces(&groups), 1);
    keep_pieces(&mut groups, 9, 4);
    assert_eq!(
        members(&groups),
        [vec![0, 1, 2], vec![3, 4], vec![5], vec![6, 7, 8]]
    );
    assert_eq!(pieces(&groups), 4);
    assert!(groups.iter().all(|group| group.rescue));
    keep_pieces(&mut groups, 9, 7);
    assert_eq!(groups.last().unwrap().members, [6, 7, 8]);
    assert_eq!(pieces(&groups), 7);
    keep_pieces(&mut groups, 9, 9);
    let alone: Vec<Vec<u32>> = (0..9).map(|entry| vec![entry]).collect();
    assert_eq!(members(&groups), alone);
    assert!(
        groups
            .iter()
            .all(|group| group.spans == [0] && group.rescue)
    );
    // A single cluster of two keeps its representative and leaves its member alone.
    let mut groups = stored_groups(&spans_plan(&[2]), &sized_records(&[(1, 10_000); 2]));
    keep_pieces(&mut groups, 2, 2);
    assert_eq!(members(&groups), [vec![0], vec![1]]);
}

/// Builds `NAME.jam` of `inputs` in similarity order into `chunks` sequence files, checks that
/// every file holds bytes and every entry reads exactly, and opens it.
fn chunked(directory: &Path, name: &str, inputs: &[EntryInput], chunks: usize) -> Shard {
    let mut options = build_options(directory, 2);
    options.parameters.order = EntryOrder::Similarity;
    options.chunks = chunks;
    let output = directory.join(format!("{name}.jam"));
    build_shard(inputs, &output, &options).unwrap();
    let shard = Shard::open(&output).unwrap();
    let files = &shard.manifest().sequence_files;
    assert_eq!(files.len(), chunks, "{name}");
    for file in files {
        let bytes = std::fs::metadata(directory.join(&file.path)).unwrap().len();
        assert!(
            file.bytes > 0 && bytes == file.bytes,
            "{name}: {}",
            file.path
        );
    }
    shard.verify().unwrap();
    shard
}

/// Similarity order keeps every valid chunk count, also when its clusters would leave fewer
/// files than chunks, and refuses more chunks than entries before writing anything.
#[test]
fn chunk_counts_kept() {
    let directory = tempfile::tempdir().unwrap();
    let path = |name: &str| {
        let path = directory.path().join(name);
        std::fs::create_dir(&path).unwrap();
        path
    };
    let mut random = rng(0xc4a2);
    let genome = random_bases(&mut random, 20_000);
    let pair: Vec<Vec<Vec<u8>>> = (0..2)
        .map(|_| vec![with_substitutions(&mut random, &genome, 0.998)])
        .collect();
    let similar = path("pair");
    let inputs = write_entries(&similar, &pair);
    for chunks in [1, 2] {
        let shard = chunked(&similar, &format!("pair{chunks}"), &inputs, chunks);
        assert_eq!(shard.manifest().clusters.len(), 2 - chunks);
        assert_exact(&[&shard], &pair);
    }
    let mut options = build_options(&similar, 2);
    options.parameters.order = EntryOrder::Similarity;
    options.chunks = 3;
    let error = build_shard(&inputs, &similar.join("three.jam"), &options).unwrap_err();
    assert!(
        error.to_string().contains("the chunks must be 1 to 2"),
        "{error}"
    );
    let left = std::fs::read_dir(&similar).unwrap().filter_map(Result::ok);
    let names: Vec<String> = left
        .map(|entry| entry.file_name().to_string_lossy().into_owned())
        .collect();
    assert!(
        names.iter().all(|name| !name.starts_with("three")),
        "{names:?}"
    );
    let nine = path("nine");
    let plasmids = mosaic_plasmids(9, 2);
    let inputs = write_entries(&nine, &plasmids);
    let shard = chunked(&nine, "nine", &inputs, 9);
    assert_exact(&[&shard], &plasmids);
    let mixed = path("mixed");
    let samples = metagenomes(6, true);
    let inputs = write_entries(&mixed, &samples);
    let shard = chunked(&mixed, "mixed", &inputs, 4);
    let records = &shard.manifest().entries;
    assert!(records.iter().any(|record| record.mixed.is_some()));
    assert_exact(&[&shard], &samples);
    assert_slices(&shard, &samples);
}

/// Metagenomes, each a list of contigs: with `shared`, the contigs of 12 of 24 species cut alike
/// in every sample, with SNPs and strands of its own and a run of N; then unique contigs, one
/// of 260 kbp, so that no sample is small enough to pack whole.
fn metagenomes(samples: usize, shared: bool) -> Vec<Vec<Vec<u8>>> {
    let mut random = rng(0x3e7a);
    let species: Vec<Vec<Vec<u8>>> = (0..24)
        .map(|_| {
            let genome = random_bases(&mut random, 16_000);
            let mut cuts = vec![0];
            while *cuts.last().unwrap() < genome.len() {
                let next = cuts.last().unwrap() + random.random_range(300..4_000);
                cuts.push(next.min(genome.len()));
            }
            (cuts.windows(2))
                .map(|pair| genome[pair[0]..pair[1]].to_vec())
                .collect()
        })
        .collect();
    (0..samples)
        .map(|_| {
            let mut contigs = Vec::new();
            for _ in 0..if shared { 12 } else { 0 } {
                for contig in &species[random.random_range(0..species.len())] {
                    let variant = with_substitutions(&mut random, contig, 0.995);
                    contigs.push(match random.random::<bool>() {
                        true => reverse_complement(&variant),
                        false => variant,
                    });
                }
            }
            if let Some(contig) = contigs.first_mut() {
                contig[100..120].fill(b'N');
            }
            for _ in 0..12 {
                let size = random.random_range(200..6_000);
                contigs.push(random_bases(&mut random, size));
            }
            contigs.push(random_bases(&mut random, 260_000));
            let last = contigs.last_mut().unwrap();
            last[50..80].fill(b'N');
            last[100..110].make_ascii_lowercase();
            for at in (1..contigs.len()).rev() {
                contigs.swap(at, random.random_range(0..=at));
            }
            contigs
        })
        .collect()
}

/// Checks whole-entry reads and random slices across contigs of every entry of `shard`.
fn assert_slices(shard: &Shard, entries: &[Vec<Vec<u8>>]) {
    let mut random = rng(0x3e7b);
    let mut out = Vec::new();
    for (id, record) in shard.manifest().entries.iter().enumerate() {
        let input: usize = record.name.strip_prefix("entry").unwrap().parse().unwrap();
        let whole: Vec<u8> = entries[input].concat().to_ascii_uppercase();
        let packed = shard.packed(id as u32).unwrap();
        packed.read_bases(0..whole.len() as u64, &mut out).unwrap();
        assert!(out == whole, "{}", record.name);
        for _ in 0..40 {
            let start = random.random_range(0..whole.len());
            let end = random.random_range(start..=whole.len().min(start + 9_000));
            packed
                .read_bases(start as u64..end as u64, &mut out)
                .unwrap();
            assert!(out == whole[start..end], "{} {start}..{end}", record.name);
        }
    }
}

/// Metagenomes that share species contigs keep their own entries, contig tables, names and
/// runs, while slot packs store the shared contigs once: the sequence files shrink, reads stay
/// exact, searches match the input order, and reshards remap the packs that samples name.
#[test]
fn metagenome_contigs_shared() {
    let directory = tempfile::tempdir().unwrap();
    let entries = metagenomes(8, true);
    let inputs = write_entries(directory.path(), &entries);
    let input = built(directory.path(), "input", &inputs, EntryOrder::Input);
    let similar = built(directory.path(), "similar", &inputs, EntryOrder::Similarity);
    let bases: usize = entries.iter().flatten().map(Vec::len).sum();
    let (input_bytes, similar_bytes) = (sequence_bytes(&input), sequence_bytes(&similar));
    let records = &similar.manifest().entries;
    let mixed: Vec<&MixedRecord> = records.iter().filter_map(|e| e.mixed.as_deref()).collect();
    let clustered: u64 = mixed.iter().map(|record| record.clustered).sum();
    let shared_bases: u64 = (records.iter())
        .filter_map(|e| Some(e.bases - e.mixed.as_ref()?.local_bases))
        .sum();
    let stats = similar.stats();
    eprintln!(
        "{bases} bases ({} bytes at 2 bits): jamseq {input_bytes} -> {similar_bytes} bytes \
         ({:.2}x), {} mixed samples; {clustered} shared contigs of {shared_bases} bases \
         ({} bytes at 2 bits) in {} packs of {} bytes ({:.2}x)",
        bases / 4,
        input_bytes as f64 / similar_bytes as f64,
        mixed.len(),
        shared_bases / 4,
        stats.clusters,
        stats.delta_bytes,
        shared_bases as f64 / 4.0 / stats.delta_bytes as f64
    );
    assert!(mixed.len() >= 6 && records.iter().all(|e| e.cluster.is_none()));
    assert!(stats.delta_bytes * 8 < shared_bases, "{stats:?}");
    assert!(
        similar_bytes * 5 < input_bytes * 4,
        "{similar_bytes} {input_bytes}"
    );
    similar.verify().unwrap();
    assert_exact(&[&similar], &entries);
    assert_slices(&similar, &entries);
    let mut random = rng(0x3e7c);
    let queries: Vec<Vec<u8>> = (0..4)
        .map(|at| {
            let contig = entries[at]
                .iter()
                .max_by_key(|contig| contig.len())
                .unwrap();
            let start = random.random_range(0..contig.len() - 600);
            contig[start..start + 600].to_vec()
        })
        .collect();
    let expected: Vec<_> = (queries.iter())
        .map(|query| named_events(&[&input], query))
        .collect();
    let found: Vec<usize> = expected
        .iter()
        .map(|events| confirmed(events).len())
        .collect();
    assert!(found.iter().all(|&found| found > 0), "{found:?}");
    for (query, events) in queries.iter().zip(&expected) {
        assert!(named_events(&[&similar], query) == *events);
    }
    let source = directory.path().join("similar.jam");
    for (parts, copy_sequences) in [(3, false), (2, true)] {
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
        for shard in &shards {
            shard.verify().unwrap();
            let manifest = shard.manifest();
            let named = (manifest.entries.iter()).filter_map(|e| e.mixed.as_deref());
            assert!(
                named
                    .flat_map(|m| &m.packs)
                    .all(|&p| (p as usize) < manifest.clusters.len())
            );
            assert_slices(shard, &entries);
        }
        assert_exact(&shards, &entries);
        for (query, events) in queries.iter().zip(&expected) {
            assert!(named_events(&shards, query) == *events, "{parts} parts");
        }
    }
}

/// Metagenomes that share nothing stay standalone: no pack, no mixed sample, no added byte.
#[test]
fn unique_metagenomes_alone() {
    let directory = tempfile::tempdir().unwrap();
    let entries = metagenomes(6, false);
    let inputs = write_entries(directory.path(), &entries);
    let input = built(directory.path(), "input", &inputs, EntryOrder::Input);
    let similar = built(directory.path(), "similar", &inputs, EntryOrder::Similarity);
    let manifest = similar.manifest();
    assert!(manifest.clusters.is_empty());
    assert!(
        manifest
            .entries
            .iter()
            .all(|e| e.mixed.is_none() && e.sequence.is_some())
    );
    assert_eq!(similar.stats().packed_bytes, input.stats().packed_bytes);
    let (input_bytes, similar_bytes) = (sequence_bytes(&input), sequence_bytes(&similar));
    assert!(similar_bytes.abs_diff(input_bytes) < 4_096);
    assert_exact(&[&similar], &entries);
    let pieces = std::fs::read_dir(directory.path()).unwrap();
    let left = pieces.filter(|e| {
        e.as_ref()
            .unwrap()
            .file_name()
            .to_string_lossy()
            .starts_with("jam-")
    });
    assert_eq!(left.count(), 0);
}

/// Samples of a shared contig of 20,000 bases and a unique one keep a slot pack of the shared
/// contigs only when it frees two frames in each sample, as its placement map takes a block
/// where one frame was: else every sample stays standalone and no pack is written.
#[test]
fn sparse_packs_declined() {
    let directory = tempfile::tempdir().unwrap();
    let mut random = rng(0x5a7e);
    let shared = random_bases(&mut random, 20_000);
    // Bases of one frame of a packed sequence.
    let frame = 4 * (BLOCK_BYTES - 4);
    for (past, kept) in [(6_000, false), (2_000, true)] {
        // A sample holds 17 frames and `past` bases, its unique contig 20,000 bases less.
        let unique = (17 * frame + past - 20_000) as usize;
        let entries: Vec<Vec<Vec<u8>>> = (0..24)
            .map(|_| {
                let variant = with_substitutions(&mut random, &shared, 0.995);
                vec![variant, random_bases(&mut random, unique)]
            })
            .collect();
        let path = directory.path().join(format!("past{past}"));
        std::fs::create_dir(&path).unwrap();
        let inputs = write_entries(&path, &entries);
        let input = built(&path, "input", &inputs, EntryOrder::Input);
        let similar = built(&path, "similar", &inputs, EntryOrder::Similarity);
        let manifest = similar.manifest();
        let mixed = (manifest.entries.iter())
            .filter(|e| e.mixed.is_some())
            .count();
        let (input_bytes, similar_bytes) = (sequence_bytes(&input), sequence_bytes(&similar));
        eprintln!(
            "{past} bases past the frames: {mixed} mixed samples, {} packs, jamseq \
             {input_bytes} -> {similar_bytes} bytes",
            manifest.clusters.len()
        );
        assert_eq!(mixed >= 12, kept, "{mixed} mixed");
        assert_eq!(manifest.clusters.is_empty(), !kept);
        match kept {
            true => assert!(similar_bytes < input_bytes),
            false => assert_eq!(similar_bytes, input_bytes),
        }
        similar.verify().unwrap();
        assert_exact(&[&similar], &entries);
        let left = std::fs::read_dir(&path).unwrap().filter(|entry| {
            let name = entry.as_ref().unwrap().file_name();
            name.to_string_lossy().starts_with("jam-")
        });
        assert_eq!(left.count(), 0);
    }
}

/// Writes the piece of Pass 1 of each sample of `samples` into `directory`, named by its place,
/// with contig names that `name` gives, and gives their records.
fn write_pieces(
    directory: &Path,
    samples: &[Vec<Vec<u8>>],
    name: impl Fn(usize, usize) -> String,
) -> Vec<Option<SequenceRecord>> {
    let pieces = samples.iter().enumerate().map(|(sample, contigs)| {
        let mut writer = PackedWriter::new();
        for (at, contig) in contigs.iter().enumerate() {
            writer
                .add_contig(name(sample, at).as_bytes(), contig)
                .unwrap();
        }
        Some(write_packed(writer, &directory.join(sample.to_string()), false).unwrap())
    });
    pieces.collect()
}

/// A sample that counted on two packs declines once one fails its guard, as its placement map
/// then takes the one block that its other pack frees: it leaves only the pack that held it,
/// which is encoded again, while the packs of other samples keep the files of their first encode.
#[test]
fn declined_sample_repaired() {
    let directory = tempfile::tempdir().unwrap();
    let mut random = rng(0x5e7);
    let frame = 4 * (BLOCK_BYTES as usize - 4);
    let [x, y, z]: [Vec<u8>; 3] = std::array::from_fn(|_| random_bases(&mut random, 20_000));
    let mut others: [Vec<u8>; 2] = std::array::from_fn(|_| random_bases(&mut random, 20_000));
    for other in &mut others {
        other[5_000..6_500].copy_from_slice(&z[5_000..6_500]);
    }
    let mut samples: Vec<Vec<Vec<u8>>> = Vec::new();
    for shared in [&x, &x, &x, &x, &x, &x, &x, &x, &y, &y, &y] {
        let variant = with_substitutions(&mut random, shared, 0.995);
        samples.push(vec![variant, random_bases(&mut random, 30_000)]);
    }
    // The sample that declines: its unique contig leaves 10,000 bases past four frames.
    let variant = with_substitutions(&mut random, &y, 0.995);
    let unique = random_bases(&mut random, 4 * frame + 10_000 - 40_000);
    samples.push(vec![variant, z.clone(), unique]);
    for other in others {
        samples.push(vec![other, random_bases(&mut random, 30_000)]);
    }
    let declining = 11;
    let pieces = directory.path().join("pieces");
    std::fs::create_dir(&pieces).unwrap();
    let records = write_pieces(&pieces, &samples, |sample, contig| {
        format!("s{sample}_{contig}")
    });
    let piece_path = |sample: usize| pieces.join(sample.to_string());
    let physical: Vec<usize> = (0..samples.len()).collect();
    let caps = PackCaps {
        slots: 4,
        bases: PACK_CAPS.bases,
    };
    let dense = delta_seeder().unwrap();
    let output = directory.path().join("output");
    std::fs::create_dir(&output).unwrap();
    let parts = (&piece_path as &dyn Fn(usize) -> PathBuf, output.as_path());
    let shared = share_contigs(&physical, &records, parts, (0, &dense, caps)).unwrap();
    let counts = shared.counts;
    eprintln!("{counts:?}");
    assert_eq!((counts.packs, counts.encodes, counts.repairs), (4, 5, 1));
    assert_eq!((counts.kept, counts.declined_packs), (3, 1));
    assert_eq!((counts.hopeless, counts.declined_samples), (0, 1));
    assert_eq!((counts.cohort_samples, counts.mixed), (0, 11));
    assert!(counts.guard_packs == 1 && counts.guard_alone > 0 && counts.guard_bytes > 0);
    let packed = &counts.packed;
    let stored = packed.directory_bytes + packed.rep_bytes + packed.slice_bytes;
    let records: u64 = shared.packs.iter().map(|(record, ..)| record.bytes).sum();
    assert_eq!(stored + packed.literal_bytes, records, "{packed:?}");
    let files: Vec<String> = (shared.packs.iter())
        .map(|(_, path, _)| path.file_name().unwrap().to_string_lossy().into_owned())
        .collect();
    assert_eq!(files, ["slots0", "slots1", "slots2-1"]);
    let mixed: Vec<usize> = shared.samples.iter().map(|(sample, ..)| *sample).collect();
    assert_eq!(mixed, (0..11).collect::<Vec<_>>());
    assert!(piece_path(declining).exists() && piece_path(12).exists() && piece_path(13).exists());
    assert!(!piece_path(0).exists());
    let anchors: Vec<usize> = shared.packs.iter().map(|(.., first)| *first).collect();
    assert_eq!(anchors, [0, 4, 8]);
}

/// Metagenomes in which the genomes of 8 species are long contigs in some samples and pieces of
/// 300 to 1,000 bases at 97 to 100% identity in either strand in others, with an exact copy of
/// one stretch in each sample, runs of N and lower case, unique contigs and one of 260 kbp.
fn contained_metagenomes(samples: usize) -> (Vec<Vec<Vec<u8>>>, Vec<Vec<u8>>) {
    let mut random = rng(0x3e80);
    let species: Vec<Vec<u8>> = (0..8).map(|_| random_bases(&mut random, 50_000)).collect();
    let entries = (0..samples)
        .map(|sample| {
            let mut contigs: Vec<Vec<u8>> = [sample % 8, (sample + 3) % 8]
                .iter()
                .map(|&at| with_substitutions(&mut random, &species[at], 0.995))
                .collect();
            for _ in 0..40 {
                let genome = &species[random.random_range(0..8)];
                let span = random.random_range(300..1_000);
                let start = random.random_range(0..genome.len() - span);
                let identity = [1.0, 0.99, 0.97][random.random_range(0..3)];
                let piece = with_substitutions(&mut random, &genome[start..start + span], identity);
                contigs.push(match random.random::<bool>() {
                    true => reverse_complement(&piece),
                    false => piece,
                });
            }
            contigs.push(species[0][10_000..12_000].to_vec());
            for _ in 0..6 {
                let size = random.random_range(500..5_000);
                contigs.push(random_bases(&mut random, size));
            }
            contigs.push(random_bases(&mut random, 260_000));
            contigs[0][100..130].fill(b'N');
            contigs[2][20..40].make_ascii_lowercase();
            for at in (1..contigs.len()).rev() {
                contigs.swap(at, random.random_range(0..=at));
            }
            contigs
        })
        .collect();
    (entries, species)
}

/// Pieces of species genomes inside long contigs of other samples go into slot packs with
/// them: the sequence files shrink, reads stay exact, and searches in either strand, across
/// runs of N and of exact copies match the input order, also after reshards.
#[test]
fn contained_contigs_parity() {
    let directory = tempfile::tempdir().unwrap();
    let (entries, species) = contained_metagenomes(8);
    let inputs = write_entries(directory.path(), &entries);
    let input = built(directory.path(), "input", &inputs, EntryOrder::Input);
    let similar = built(directory.path(), "similar", &inputs, EntryOrder::Similarity);
    let (input_bytes, similar_bytes) = (sequence_bytes(&input), sequence_bytes(&similar));
    let records = &similar.manifest().entries;
    let mixed: Vec<&MixedRecord> = records.iter().filter_map(|e| e.mixed.as_deref()).collect();
    let clustered: u64 = mixed.iter().map(|record| record.clustered).sum();
    let shared_bases: u64 = (records.iter())
        .filter_map(|e| Some(e.bases - e.mixed.as_ref()?.local_bases))
        .sum();
    eprintln!(
        "contained: jamseq {input_bytes} -> {similar_bytes} bytes ({:.3}x), {} mixed samples, \
         {clustered} contigs of {shared_bases} bases in {} packs of {} bytes",
        input_bytes as f64 / similar_bytes as f64,
        mixed.len(),
        similar.stats().clusters,
        similar.stats().delta_bytes
    );
    assert!(mixed.len() >= 6 && similar_bytes < input_bytes);
    similar.verify().unwrap();
    assert_exact(&[&similar], &entries);
    assert_slices(&similar, &entries);
    let gapped = (entries[0].iter())
        .find(|contig| contig.len() == 50_000 && contig.contains(&b'N'))
        .unwrap();
    let queries = [
        species[1][20_000..20_600].to_vec(),
        reverse_complement(&species[5][30_000..30_400]),
        species[0][10_500..11_100].to_vec(),
        gapped[..1_500].to_vec(),
    ];
    let expected: Vec<_> = (queries.iter())
        .map(|query| named_events(&[&input], query))
        .collect();
    let found: Vec<usize> = expected
        .iter()
        .map(|events| confirmed(events).len())
        .collect();
    assert!(found.iter().all(|&found| found > 0), "{found:?}");
    for (query, events) in queries.iter().zip(&expected) {
        assert!(named_events(&[&similar], query) == *events);
    }
    let source = directory.path().join("similar.jam");
    for (parts, copy_sequences) in [(3, false), (2, true)] {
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
        for shard in &shards {
            shard.verify().unwrap();
        }
        assert_exact(&shards, &entries);
        for (query, events) in queries.iter().zip(&expected) {
            assert!(named_events(&shards, query) == *events, "{parts} parts");
        }
    }
}

/// Packs that tests hold in memory, counting their opens.
struct HeldPacks(Vec<Arc<ClusterSequence>>, AtomicUsize);

impl PackOpener for HeldPacks {
    fn open_pack(&self, cluster: u32) -> Result<Arc<ClusterSequence>, IndexError> {
        self.1.fetch_add(1, Ordering::Relaxed);
        Ok(self.0[cluster as usize].clone())
    }

    fn open_already(&self, cluster: u32) -> Option<Arc<ClusterSequence>> {
        self.0.get(cluster as usize).cloned()
    }
}

/// The contigs of a mixed sample and the piece of Pass 1 they came from.
struct MixedFixture {
    contigs: Vec<Vec<u8>>,
    piece: PathBuf,
    mixed: PathBuf,
    record: EntryRecord,
}

impl MixedFixture {
    /// A sample whose contigs `clustered` lie in one slot pack in that order, the others in its
    /// own frames, written by `write_mixed` into `directory`.
    fn new(
        directory: &Path,
        contigs: Vec<Vec<u8>>,
        clustered: &[usize],
    ) -> (Self, Arc<ClusterSequence>) {
        let piece = directory.join("piece");
        let mut writer = PackedWriter::new();
        for (at, contig) in contigs.iter().enumerate() {
            writer
                .add_contig(format!("c{at}").as_bytes(), contig)
                .unwrap();
        }
        let shortest_contig = writer.shortest_contig();
        let sequence = write_packed(writer, &piece, false).unwrap();
        let slots: Vec<Vec<u8>> = clustered
            .iter()
            .map(|&contig| contigs[contig].to_ascii_uppercase())
            .collect();
        let pack = slot_pack(&slots);
        let mut placed: Vec<(usize, u32, u32)> = (clustered.iter().enumerate())
            .map(|(slot, &contig)| (contig, 0, slot as u32))
            .collect();
        placed.sort_unstable();
        let mixed = directory.join("mixed");
        let record = write_mixed(&piece, &mixed, &placed, &sequence).unwrap();
        let record = EntryRecord {
            name: "sample".into(),
            contigs: contigs.len() as u64,
            bases: contigs.iter().map(|c| c.len() as u64).sum(),
            shortest_contig,
            seed_locations: 0,
            sequence: None,
            cluster: None,
            mixed: Some(record),
        };
        let fixture = Self {
            contigs,
            piece,
            mixed,
            record,
        };
        (fixture, pack)
    }

    /// The sample opened with `pack` as its only pack, and the opener that counts its opens.
    fn open(
        &self,
        pack: Arc<ClusterSequence>,
    ) -> Result<(PackedSequence, Arc<HeldPacks>), IndexError> {
        let mixed = self.record.mixed.as_deref().unwrap();
        let file: Arc<dyn ReadAt> = Arc::new(LocalFile::open(&self.mixed)?);
        let (table, names) = checked_table(file.clone(), &self.record, &mixed.sequence)?;
        let opener = Arc::new(HeldPacks(vec![pack], AtomicUsize::new(0)));
        let sample = MixedSample {
            local_bases: mixed.local_bases,
            placement: names.placement.clone().unwrap(),
            packs: mixed.packs.clone(),
            opener: opener.clone(),
            held: Default::default(),
        };
        let source = SliceSource::new(file, mixed.sequence.range())?;
        let mut packed = PackedSequence::open_checked(Arc::new(source), Arc::new(table), names);
        packed.mixed = Some(Arc::new(sample));
        Ok((packed, opener))
    }
}

/// The slot pack of these clean sequences, the first the representative.
fn slot_pack(slots: &[Vec<u8>]) -> Arc<ClusterSequence> {
    let seeder = Seeder::new(crate::seeds::SeedScheme::default()).unwrap();
    let others: Vec<&[u8]> = slots[1..].iter().map(Vec::as_slice).collect();
    let options = DeltaOptions {
        repeat_rescue: true,
        ..DeltaOptions::default()
    };
    let encoded = encode_slots(&slots[0], &others[..], &seeder, &options).unwrap();
    Arc::new(ClusterSequence::open(Arc::new(encoded.bytes)).unwrap())
}

/// Contigs of a sample: a representative, a local one with a run of N, its variant with a run of
/// N and lower case, an empty one, a long local one across frames and a reversed piece.
fn fixture_contigs() -> Vec<Vec<u8>> {
    let mut random = rng(0x3e7d);
    let rep = random_bases(&mut random, 3_000);
    let mut local = random_bases(&mut random, 700);
    local[100..130].fill(b'N');
    let mut variant = with_substitutions(&mut random, &rep, 0.995);
    variant[50..60].fill(b'N');
    variant[200..210].make_ascii_lowercase();
    let long = random_bases(&mut random, 20_000);
    let piece = reverse_complement(&rep[500..2_000]);
    vec![rep, local, variant, Vec::new(), long, piece]
}

/// A mixed sample reads every contig, slice and name exactly, opens its pack once, lends clean
/// views and packed windows of its own contigs, and keys exact copies only of clean clustered
/// windows.
#[test]
fn mixed_sample_reads() {
    let directory = tempfile::tempdir().unwrap();
    let (fixture, pack) = MixedFixture::new(directory.path(), fixture_contigs(), &[0, 2, 5]);
    let (packed, opener) = fixture.open(pack).unwrap();
    let contigs = &fixture.contigs;
    let mut out = Vec::new();
    for (contig, bases) in contigs.iter().enumerate() {
        packed
            .read(contig, 0..bases.len() as u64, &mut out)
            .unwrap();
        assert!(out == bases.to_ascii_uppercase(), "contig {contig}");
    }
    let whole = contigs.concat().to_ascii_uppercase();
    let mut random = rng(0x3e7e);
    for _ in 0..200 {
        let start = random.random_range(0..whole.len());
        let end = random.random_range(start..=whole.len());
        packed
            .read_bases(start as u64..end as u64, &mut out)
            .unwrap();
        assert!(out == whole[start..end], "{start}..{end}");
    }
    let names: Vec<String> = (packed.contigs(0..6).unwrap().into_values())
        .map(|c| c.name)
        .collect();
    assert_eq!(names, ["c0", "c1", "c2", "c3", "c4", "c5"]);
    assert_eq!(opener.1.load(Ordering::Relaxed), 1);
    assert!(packed.exact_key(0, &[0..100, 2_000..2_900]).is_some());
    assert!(
        packed
            .exact_key(2, std::slice::from_ref(&(45..70)))
            .is_none()
    );
    assert!(
        packed
            .exact_key(1, std::slice::from_ref(&(0..50)))
            .is_none()
    );
    let plain = PackedSequence::open(Arc::new(LocalFile::open(&fixture.piece).unwrap()), {
        let source = LocalFile::open(&fixture.piece).unwrap();
        PackedSequence::read_contig_table(&source).unwrap()
    });
    for (contig, range) in [(0, 0..64), (2, 300..900), (4, 15_000..16_000), (1, 0..90)] {
        let hash = |packed: &PackedSequence| packed.packed_window_hash(contig, range.clone());
        assert_eq!(hash(&packed), hash(&plain), "{contig} {range:?}");
        assert!(hash(&packed).is_some());
    }
    for (contig, range) in [(1, 0..90), (4, 15_000..16_000)] {
        let expected = &contigs[contig][range.start as usize..range.end as usize];
        let lent = packed.visit_clean_packed(contig, range.clone(), |view| {
            let frame = 4 * crate::index::packed::BLOCK_BYTES as usize - 16;
            (view.first_base_offset..view.first_base_offset + view.len)
                .map(|at| {
                    let byte = view.chunks[at / frame][(at % frame) / 4];
                    b"ACGT"[usize::from((byte >> (2 * (at % 4))) & 3)]
                })
                .collect::<Vec<u8>>()
        });
        assert_eq!(lent.unwrap().unwrap(), expected);
    }
    assert!(
        packed
            .visit_clean_packed(0, 0..100, |_| ())
            .unwrap()
            .is_none()
    );
    assert!(
        packed
            .visit_clean_packed(1, 90..140, |_| ())
            .unwrap()
            .is_none()
    );
    packed.will_need([(0, &(0..100)), (4, &(0..20_000))]);
    let span = 15_000..16_000;
    let batch = packed.batch(4, std::iter::once(&span)).unwrap();
    batch.read(4, span.clone(), &mut out).unwrap();
    assert!(out == contigs[4][15_000..16_000]);
    batch.read(2, 0..3_000, &mut out).unwrap();
    assert!(out == contigs[2].to_ascii_uppercase());
}

/// A slot of another length, a pack that is no slot pack and a damaged placement map are all
/// refused, never read as other bases.
#[test]
fn mixed_slots_checked() {
    let directory = tempfile::tempdir().unwrap();
    let contigs = fixture_contigs();
    let (fixture, _) = MixedFixture::new(directory.path(), contigs.clone(), &[0, 2, 5]);
    let mut shorter = contigs[2].to_ascii_uppercase();
    shorter.pop();
    let wrong = slot_pack(&[contigs[0].clone(), shorter, contigs[5].clone()]);
    let (packed, _) = fixture.open(wrong).unwrap();
    let mut out = Vec::new();
    packed.read(0, 0..100, &mut out).unwrap();
    assert!(matches!(
        packed.read(2, 0..100, &mut out),
        Err(IndexError::Format(_))
    ));
    let seeder = Seeder::new(crate::seeds::SeedScheme::default()).unwrap();
    let rep = [(&b"rep"[..], &contigs[0][..])];
    let whole = encode_cluster(
        &rep,
        &[][..] as &[EntryContigs<'_>],
        &seeder,
        &DeltaOptions::default(),
    );
    let whole = Arc::new(ClusterSequence::open(Arc::new(whole.unwrap().bytes)).unwrap());
    let (packed, _) = fixture.open(whole).unwrap();
    assert!(packed.read(0, 0..100, &mut out).is_err());
    let mut bytes = std::fs::read(&fixture.mixed).unwrap();
    *bytes.last_mut().unwrap() ^= 1;
    std::fs::write(&fixture.mixed, &bytes).unwrap();
    let pack = slot_pack(&[contigs[0].clone(), contigs[2].clone(), contigs[5].clone()]);
    assert!(matches!(fixture.open(pack), Err(IndexError::Checksum(_))));
}

/// Substitutes about `rate` of `bases`, two in three as transitions, and puts in or leaves out
/// 1 to 12 bases at about `indel` of the places, as strains of one species differ.
fn mutated(bases: &[u8], (rate, indel): (f64, f64), random: &mut rand::rngs::StdRng) -> Vec<u8> {
    let mut out = Vec::with_capacity(bases.len() + 64);
    let mut at = 0;
    while at < bases.len() {
        let base = bases[at];
        at += 1;
        if random.random::<f64>() < indel {
            let length = random.random_range(1..=12);
            match random.random::<bool>() {
                true => out.extend(random_bases(random, length)),
                false => at = (at + length).min(bases.len()),
            }
            continue;
        }
        if random.random::<f64>() >= rate {
            out.push(base);
            continue;
        }
        let transition = match base {
            b'A' => b'G',
            b'G' => b'A',
            b'C' => b'T',
            _ => b'C',
        };
        let others: Vec<u8> = (b"ACGT".iter().copied())
            .filter(|&other| other != base && other != transition)
            .collect();
        out.push(match random.random_range(0..3) {
            0 => others[random.random_range(0..2)],
            _ => transition,
        });
    }
    out
}

/// Gut metagenomes of `hosts` hosts at `points` time points: strains of 60% of `species` species
/// from four clades 0.5 to 4% off the core (93-99.8% between hosts, 99.97% within one), with
/// mobile elements, repeats, N runs and unique contigs, cut into 300 to 5,000 base contigs.
fn strain_metagenomes(hosts: usize, points: usize, species: usize, genome: usize) -> Strains {
    let mut random = rng(0x5e7a);
    let elements: Vec<Vec<u8>> = (0..6)
        .map(|_| {
            let length = random.random_range(800..2_500);
            random_bases(&mut random, length)
        })
        .collect();
    let clades: Vec<Vec<Vec<u8>>> = (0..species)
        .map(|_| {
            let mut core = random_bases(&mut random, genome);
            for _ in 0..3 {
                let unit = random.random_range(20..150);
                let unit = random_bases(&mut random, unit);
                let at = random.random_range(0..core.len());
                let copies = random.random_range(4..15);
                core.splice(at..at, unit.repeat(copies));
            }
            [0.005, 0.015, 0.025, 0.04]
                .iter()
                .map(|&rate| {
                    let mut clade = mutated(&core, (rate, rate / 20.0), &mut random);
                    for _ in 0..random.random_range(2..6) {
                        let element = &elements[random.random_range(0..elements.len())];
                        let element = mutated(element, (0.002, 0.0), &mut random);
                        let at = random.random_range(0..clade.len());
                        clade.splice(at..at, element);
                    }
                    clade
                })
                .collect()
        })
        .collect();
    let mut samples = Vec::with_capacity(hosts * points);
    let mut shared = 0;
    for _ in 0..hosts {
        let mut strains = Vec::new();
        for clades in &clades {
            if random.random_bool(0.6) {
                let clade = &clades[random.random_range(0..4)];
                strains.push(mutated(clade, (0.001, 0.0001), &mut random));
            }
        }
        for _ in 0..points {
            let mut contigs = Vec::new();
            for strain in &strains {
                let strain = mutated(strain, (0.0003, 0.0), &mut random);
                let mut at = random.random_range(0..2_000);
                while at + 300 < strain.len() {
                    let length = (random.random_range(300f64.ln()..5_000f64.ln())).exp() as usize;
                    let end = (at + length).min(strain.len());
                    let mut contig = strain[at..end].to_vec();
                    shared += contig.len();
                    if random.random_range(0..8) == 0 {
                        let flank = random.random_range(100..600);
                        let flank = random_bases(&mut random, flank);
                        contig.extend(flank);
                    }
                    if random.random_range(0..50) == 0 {
                        let start = random.random_range(0..contig.len() - 60);
                        contig[start..start + random.random_range(10..50)].fill(b'N');
                    }
                    if random.random::<bool>() {
                        contig = reverse_complement(&contig);
                    }
                    contigs.push(contig);
                    at = end + random.random_range(20..1_500);
                }
            }
            let unique: usize = contigs.iter().map(Vec::len).sum::<usize>() / 5;
            let mut added = 0;
            while added < unique {
                let length = (random.random_range(300f64.ln()..5_000f64.ln())).exp() as usize;
                contigs.push(random_bases(&mut random, length));
                added += length;
            }
            for at in (1..contigs.len()).rev() {
                contigs.swap(at, random.random_range(0..=at));
            }
            samples.push(contigs);
        }
    }
    Strains { samples, shared }
}

/// Samples of `strain_metagenomes` and the bases of their strain contigs.
struct Strains {
    samples: Vec<Vec<Vec<u8>>>,
    shared: usize,
}

/// Prints where slot pack bytes of strain metagenomes go, sample bytes before and after packing,
/// encode and window read times, and checks every window reads back exactly. Sizes come from
/// `STRAIN_HOSTS`, `STRAIN_POINTS`, `STRAIN_SPECIES` and `STRAIN_GENOME`.
#[test]
#[ignore = "benchmark"]
fn slot_pack_anatomy() {
    let knob =
        |name: &str, default: usize| std::env::var(name).map_or(default, |n| n.parse().unwrap());
    let started = std::time::Instant::now();
    let strains = strain_metagenomes(
        knob("STRAIN_HOSTS", 20),
        knob("STRAIN_POINTS", 4),
        knob("STRAIN_SPECIES", 24),
        knob("STRAIN_GENOME", 120_000),
    );
    let samples = &strains.samples;
    let bases: usize = samples.iter().flatten().map(Vec::len).sum();
    let contigs: usize = samples.iter().map(Vec::len).sum();
    eprintln!(
        "fixture: {} samples, {contigs} contigs, {bases} bases ({} strain) in {:?}",
        samples.len(),
        strains.shared,
        started.elapsed()
    );
    let directory = tempfile::tempdir().unwrap();
    let pieces = directory.path().join("pieces");
    let output = directory.path().join("output");
    std::fs::create_dir(&pieces).unwrap();
    std::fs::create_dir(&output).unwrap();
    let records = write_pieces(&pieces, samples, |sample, contig| {
        format!("s{sample}_{contig}")
    });
    let before: u64 = (records.iter().flatten()).map(|r| aligned(r.bytes)).sum();
    let piece_path = |sample: usize| pieces.join(sample.to_string());
    let physical: Vec<usize> = (0..samples.len()).collect();
    let dense = delta_seeder().unwrap();
    let parts = (&piece_path as &dyn Fn(usize) -> PathBuf, output.as_path());
    let started = std::time::Instant::now();
    let shared = share_contigs(&physical, &records, parts, (0, &dense, PACK_CAPS)).unwrap();
    let took = started.elapsed();
    eprintln!("{:?}\nshare_contigs in {took:?}", shared.counts);
    let mut mixed = vec![None; samples.len()];
    for (sample, record, _) in &shared.samples {
        mixed[*sample] = Some(aligned(record.sequence.bytes));
    }
    let own: u64 = (records.iter().zip(&mixed))
        .map(|(record, mixed)| mixed.unwrap_or_else(|| aligned(record.as_ref().unwrap().bytes)))
        .sum();
    let packs: u64 = (shared.packs.iter()).map(|(r, ..)| aligned(r.bytes)).sum();
    let records_bytes = PACK_RECORD_BYTES * shared.packs.len() as u64;
    eprintln!(
        "sequence bytes {before} ({:.4} B/bp) -> own {own} + packs {packs} = {} ({:.4} B/bp), \
         {:.2}% of before; {} pack records",
        before as f64 / bases as f64,
        own + packs,
        (own + packs) as f64 / bases as f64,
        100.0 * (own + packs) as f64 / before as f64,
        records_bytes
    );
    let mut anatomy = crate::index::delta::tests::Anatomy::default();
    let mut random = rng(0x5e7b);
    let (mut times, mut windows_read) = (Vec::new(), 0);
    for (at, (_, path, _)) in shared.packs.iter().enumerate() {
        let bytes = std::fs::read(path).unwrap();
        anatomy.add(&bytes);
        if let Ok(directory) = std::env::var("JAM_PACK_SAVE") {
            let directory = Path::new(&directory).join("strain-metagenomes");
            std::fs::create_dir_all(&directory).unwrap();
            std::fs::write(directory.join(format!("pack{at:03}")), &bytes).unwrap();
        }
        let cluster = ClusterSequence::open(Arc::new(bytes.clone())).unwrap();
        let mut windows = Vec::new();
        let mut expected = Vec::new();
        let mut out = Vec::new();
        for _ in 0..64 {
            let slot = random.random_range(0..cluster.entry_count());
            let length = cluster.slot_len(slot).unwrap();
            let width = random.random_range(150..2_000).min(length);
            let start = random.random_range(0..=length - width);
            cluster
                .read_slot(slot, start..start + width, &mut out)
                .unwrap();
            windows.push((slot, start..start + width));
            expected.push(out.clone());
        }
        let rounds = knob("STRAIN_ROUNDS", 5);
        times.push(crate::index::delta::tests::read_times(
            &bytes, &windows, &expected, rounds,
        ));
        windows_read += windows.len();
    }
    anatomy.print("slot packs");
    let mean = |pick: fn(&crate::index::delta::tests::ReadTimes) -> f64| {
        times.iter().map(pick).sum::<f64>() / times.len().max(1) as f64
    };
    eprintln!(
        "reads of {windows_read} windows: open {:.0} ns/pack, cold {:.0} ns, warm {:.0} ns, \
         exact span {:.0} ns per window; decode {:.0} ns per slice, {:.0} ns per tile",
        mean(|t| t.open),
        mean(|t| t.cold),
        mean(|t| t.warm),
        mean(|t| t.span),
        mean(|t| t.slice),
        mean(|t| t.tile)
    );
}

/// Generates realistic prokaryotic coding DNA of `len` bases with target `gc_pct` (30..=70)
/// and species-specific synonymous codon usage plus short AT-rich intergenic spacers.
fn bacterial_dna(random: &mut rand::rngs::StdRng, len: usize, gc_pct: usize) -> Vec<u8> {
    let gc = gc_pct.clamp(30, 70);
    let gc3 = (gc * 2).saturating_sub(50).clamp(15, 88);
    let mut cdf = [0u32; 64];
    let mut total = 0u32;
    for (codon, slot) in cdf.iter_mut().enumerate() {
        // Stop codons TAA (48), TAG (50), TGA (56) stay out of coding frames.
        let w = if matches!(codon, 48 | 50 | 56) {
            0
        } else {
            let (b0, b1, b2) = ((codon >> 4) & 3, (codon >> 2) & 3, codon & 3);
            let w0 = if matches!(b0, 1 | 2) { gc } else { 100 - gc };
            let w1 = if matches!(b1, 1 | 2) { 42 } else { 58 };
            let w2 = if matches!(b2, 1 | 2) { gc3 } else { 100 - gc3 };
            let bias = if (codon ^ gc).is_multiple_of(3) { 3 } else { 1 };
            ((w0 * w1 * w2 * bias) / 1_000).max(1) as u32
        };
        total += w;
        *slot = total;
    }
    let mut out = Vec::with_capacity(len + 3);
    let mut orf_left: usize = random.random_range(600..1_400);
    while out.len() < len {
        if orf_left == 0 {
            let gap = random.random_range(60..140).min(len - out.len());
            for _ in 0..gap {
                let p = random.random_range(0..100);
                out.push(if p < 34 {
                    b'A'
                } else if p < 68 {
                    b'T'
                } else if p < 84 {
                    b'C'
                } else {
                    b'G'
                });
            }
            orf_left = random.random_range(600..1_400);
            continue;
        }
        let pick = random.random_range(0..total);
        let codon = cdf.partition_point(|&c| c <= pick);
        out.push(b"ACGT"[(codon >> 4) & 3]);
        out.push(b"ACGT"[(codon >> 2) & 3]);
        out.push(b"ACGT"[codon & 3]);
        orf_left = orf_left.saturating_sub(3);
    }
    out.truncate(len);
    out
}

/// Builds realistic bacterial metagenomes with skewed GC (32-68%), codon bias, shared strain
/// contigs (3 clades per species at 94-99.8% ANI), short contigs (350-1500 bp), and N runs.
fn bacterial_strains(
    hosts: usize,
    points: usize,
    species: usize,
    genome: usize,
) -> Vec<Vec<Vec<u8>>> {
    let mut random = rng(0xbac7);
    let gcs = [32, 36, 40, 44, 48, 51, 56, 60, 64, 68];
    let clades: Vec<Vec<(usize, Vec<u8>)>> = (0..species)
        .map(|sp| {
            let gc = gcs[sp % gcs.len()];
            let core = bacterial_dna(&mut random, genome, gc);
            [0.005, 0.015, 0.03]
                .iter()
                .map(|&rate| (gc, mutated(&core, (rate, rate / 25.0), &mut random)))
                .collect()
        })
        .collect();
    let mut samples = Vec::with_capacity(hosts * points);
    for _ in 0..hosts {
        let mut strains = Vec::new();
        for sp in &clades {
            if random.random_bool(0.6) {
                let (gc, clade) = &sp[random.random_range(0..sp.len())];
                strains.push((*gc, mutated(clade, (0.001, 0.0001), &mut random)));
            }
        }
        for _ in 0..points {
            let mut contigs = Vec::new();
            for (_, strain) in &strains {
                let strain = mutated(strain, (0.0003, 0.0), &mut random);
                let mut at = random.random_range(0..1_200);
                while at + 350 < strain.len() {
                    let len = (random.random_range(350f64.ln()..2_400f64.ln())).exp() as usize;
                    let end = (at + len).min(strain.len());
                    let mut contig = strain[at..end].to_vec();
                    if random.random_range(0..40) == 0 && contig.len() > 80 {
                        let s = random.random_range(10..contig.len() - 50);
                        contig[s..s + random.random_range(8..32)].fill(b'N');
                    }
                    if random.random::<bool>() {
                        contig = reverse_complement(&contig);
                    }
                    contigs.push(contig);
                    at = end + random.random_range(10..600);
                }
            }
            let unique_target: usize = contigs.iter().map(Vec::len).sum::<usize>() / 4;
            let mut added = 0;
            while added < unique_target {
                let len = (random.random_range(350f64.ln()..2_400f64.ln())).exp() as usize;
                let gc = gcs[random.random_range(0..gcs.len())];
                contigs.push(bacterial_dna(&mut random, len, gc));
                added += len;
            }
            samples.push(contigs);
        }
    }
    samples
}

/// End-to-end build and 100% lossless roundtrip on realistic skewed-GC bacterial metagenomes,
/// checking Markov-rANS compression on own frames and slot-pack dedup together.
#[test]
fn bacterial_round_trip() {
    let entries = bacterial_strains(5, 2, 6, 40_000);
    let bases: u64 = entries.iter().flatten().map(|c| c.len() as u64).sum();
    let dir = tempfile::tempdir().unwrap();
    let inputs = write_entries(dir.path(), &entries);
    let shard = built(dir.path(), "bac", &inputs, EntryOrder::Similarity);
    shard.verify().unwrap();
    assert_exact(&[&shard], &entries);
    let jamseq_bytes = sequence_bytes(&shard);
    assert!(
        jamseq_bytes * 100 < bases * 16,
        "bacterial metagenome .jamseq should shrink well below 0.16 B/bp: \
         {jamseq_bytes} B / {bases} bp = {:.4} B/bp",
        jamseq_bytes as f64 / bases as f64
    );
}

/// Benchmarks realistic bacterial metagenomes (skewed GC, codon bias, shared strains, 10k+ short
/// contigs) and mosaic bacterial plasmids: reports .jamseq B/bp, build time, decode Mbp/s, and
/// verifies 100% lossless reconstruction of every base, contig name, and ambiguity run.
#[test]
#[ignore = "benchmark"]
fn spire_bench() {
    // Fixture A: 40 bacterial metagenomes, 16 species (32-68% GC), >10k short contigs.
    let entries = bacterial_strains(10, 4, 16, 100_000);
    let total_bases: u64 = entries.iter().flatten().map(|c| c.len() as u64).sum();
    let total_contigs: usize = entries.iter().map(Vec::len).sum();
    let short_contigs: usize = entries
        .iter()
        .flatten()
        .filter(|c| c.len() <= 1_500)
        .count();
    let dir = tempfile::tempdir().unwrap();
    let inputs = write_entries(dir.path(), &entries);
    let mut options = build_options(dir.path(), 8);
    options.parameters.order = EntryOrder::Similarity;
    let out = dir.path().join("meta.jam");
    let t0 = std::time::Instant::now();
    build_shard(&inputs, &out, &options).unwrap();
    let build_secs = t0.elapsed().as_secs_f64();
    let shard = Shard::open(&out).unwrap();
    shard.verify().unwrap();
    let jamseq_bytes = sequence_bytes(&shard);
    let t_read = std::time::Instant::now();
    assert_exact(&[&shard], &entries);
    let read_secs = t_read.elapsed().as_secs_f64();
    eprintln!(
        "SPIRE bacterial metagenomes: {} samples, {total_contigs} contigs ({short_contigs} <=1.5kb), \
         {total_bases} bp -> .jamseq {jamseq_bytes} B ({:.4} B/bp, {:.2}x vs 2-bit), \
         build {:.3}s, full lossless verify+decode {:.1} Mbp/s",
        entries.len(),
        jamseq_bytes as f64 / total_bases as f64,
        (total_bases as f64 / 4.0) / jamseq_bytes as f64,
        build_secs,
        (total_bases as f64 / 1e6) / read_secs,
    );

    // Fixture B: 256 mosaic bacterial plasmids with skewed GC + codon bias + shared IS elements.
    let mut random = rng(0x91a5);
    let gcs = [38, 45, 52, 60];
    let backbones: Vec<Vec<u8>> = gcs
        .iter()
        .map(|&gc| bacterial_dna(&mut random, 18_000, gc))
        .collect();
    let elements: Vec<Vec<u8>> = (0..6)
        .map(|i| bacterial_dna(&mut random, 1_400 + i * 250, 50))
        .collect();
    let plasmids: Vec<Vec<Vec<u8>>> = (0..256)
        .map(|i| {
            let mut seq = mutated(
                &backbones[i % backbones.len()],
                (0.008, 0.0005),
                &mut random,
            );
            for _ in 0..random.random_range(1..4) {
                let el = mutated(
                    &elements[random.random_range(0..elements.len())],
                    (0.002, 0.0),
                    &mut random,
                );
                let at = random.random_range(200..seq.len() - 200);
                seq.splice(at..at, el);
            }
            if random.random_bool(0.25) {
                seq.extend(bacterial_dna(&mut random, 2_500, gcs[i % gcs.len()]));
            }
            vec![seq]
        })
        .collect();
    let p_bases: u64 = plasmids.iter().flatten().map(|c| c.len() as u64).sum();
    let p_dir = dir.path().join("plas");
    std::fs::create_dir(&p_dir).unwrap();
    let p_inputs = write_entries(&p_dir, &plasmids);
    let mut p_opts = build_options(&p_dir, 8);
    p_opts.parameters.order = EntryOrder::Similarity;
    let p_out = p_dir.join("plas.jam");
    let t1 = std::time::Instant::now();
    build_shard(&p_inputs, &p_out, &p_opts).unwrap();
    let p_build = t1.elapsed().as_secs_f64();
    let p_shard = Shard::open(&p_out).unwrap();
    p_shard.verify().unwrap();
    let p_jamseq = sequence_bytes(&p_shard);
    let t_pread = std::time::Instant::now();
    assert_exact(&[&p_shard], &plasmids);
    let p_read = t_pread.elapsed().as_secs_f64();
    eprintln!(
        "Bacterial plasmids: 256 entries, {p_bases} bp -> .jamseq {p_jamseq} B ({:.4} B/bp, \
         {:.2}x vs 2-bit), build {:.3}s, full lossless verify+decode {:.1} Mbp/s",
        p_jamseq as f64 / p_bases as f64,
        (p_bases as f64 / 4.0) / p_jamseq as f64,
        p_build,
        (p_bases as f64 / 1e6) / p_read,
    );
}

/// Process user+sys CPU seconds on Linux from `/proc/self/stat` (0.0 elsewhere).
fn cpu_secs() -> f64 {
    let Ok(stat) = std::fs::read_to_string("/proc/self/stat") else {
        return 0.0;
    };
    let Some((_, rest)) = stat.rsplit_once(')') else {
        return 0.0;
    };
    let fields: Vec<&str> = rest.split_whitespace().collect();
    let utime: f64 = fields.get(11).and_then(|s| s.parse().ok()).unwrap_or(0.0);
    let stime: f64 = fields.get(12).and_then(|s| s.parse().ok()).unwrap_or(0.0);
    (utime + stime) / 100.0
}

/// Realistic prokaryotic DNA with target `gc_pct` (32..=68) and moderate dinucleotide/codon
/// structure (~1.84-1.95 b/bp per species, ~1.92-1.95 b/bp globally across mixed GC).
fn spire_dna(random: &mut rand::rngs::StdRng, len: usize, gc_pct: usize) -> Vec<u8> {
    let gc = gc_pct.clamp(32, 68);
    let at = 100 - gc;
    let mut cdf = [[0u32; 4]; 4];
    for (prev, row) in cdf.iter_mut().enumerate() {
        let mut sum = 0u32;
        for (next, slot) in row.iter_mut().enumerate() {
            let base = if matches!(next, 1 | 2) { gc } else { at };
            // Mild CpG / homopolymer / purine-pyrimidine correlation seen in real genomes.
            let pair = match (prev, next) {
                (1, 2) => 85,
                (0, 0) | (3, 3) => 115,
                (1, 1) | (2, 2) => 108,
                (0, 3) | (3, 0) => 92,
                _ => 100,
            };
            sum += (base * pair) as u32;
            *slot = sum;
        }
    }
    let mut out = Vec::with_capacity(len);
    let mut prev = random.random_range(0..4usize);
    for _ in 0..len {
        let row = &cdf[prev];
        let pick = random.random_range(0..row[3]);
        let next = row.partition_point(|&c| c <= pick);
        out.push(b"ACGT"[next]);
        prev = next;
    }
    out
}

/// Builds a mixed-GC (32-68%) 88-96% ANI cross-host strain metagenome fixture with dense
/// multi-strain groups, 2-contig pairs, and unique contigs matching real SPIRE `n25` regimes.
fn spire_strains() -> Vec<Vec<Vec<u8>>> {
    let mut random = rng(0x5a1e);
    let hosts = 32usize;
    let gcs = [32, 36, 40, 44, 48, 52, 56, 60, 64, 68];
    let mut samples: Vec<Vec<Vec<u8>>> = (0..hosts).map(|_| Vec::new()).collect();
    // 20 abundant species present across 6-16 distinct hosts at 90-96% pairwise ANI.
    for sp in 0..20 {
        let gc = gcs[sp % gcs.len()];
        let core = spire_dna(&mut random, 120_000, gc);
        let carriers: Vec<usize> = (0..hosts).filter(|_| random.random_bool(0.35)).collect();
        for host in carriers {
            // Half close (~94-96% ANI to core), half divergent (~91-94% ANI).
            let rate = random.random_range(0.025..0.055);
            let strain = mutated(&core, (rate, rate / 25.0), &mut random);
            let mut at = random.random_range(0..1_200);
            while at + 400 < strain.len() {
                let len = (random.random_range(400f64.ln()..6_000f64.ln())).exp() as usize;
                let end = (at + len).min(strain.len());
                let mut contig = strain[at..end].to_vec();
                if random.random_range(0..40) == 0 && contig.len() > 80 {
                    let s = random.random_range(10..contig.len() - 50);
                    contig[s..s + random.random_range(8..32)].fill(b'N');
                }
                if random.random::<bool>() {
                    contig = reverse_complement(&contig);
                }
                samples[host].push(contig);
                at = end + random.random_range(20..800);
            }
        }
    }
    // 80 rare species present in exactly 2 hosts each (2-contig pairs at 92-96.5% ANI).
    for sp in 0..80 {
        let gc = gcs[sp % gcs.len()];
        let core = spire_dna(&mut random, 45_000, gc);
        let h1 = random.random_range(0..hosts);
        let h2 = (h1 + random.random_range(1..hosts)) % hosts;
        for host in [h1, h2] {
            let rate = random.random_range(0.020..0.045);
            let strain = mutated(&core, (rate, rate / 25.0), &mut random);
            let mut at = random.random_range(0..800);
            while at + 400 < strain.len() {
                let len = (random.random_range(400f64.ln()..4_000f64.ln())).exp() as usize;
                let end = (at + len).min(strain.len());
                let mut contig = strain[at..end].to_vec();
                if random.random::<bool>() {
                    contig = reverse_complement(&contig);
                }
                samples[host].push(contig);
                at = end + random.random_range(20..600);
            }
        }
    }
    // Add ~35% unique mixed-GC contigs per host and shuffle contig order.
    for contigs in &mut samples {
        let target: usize = contigs.iter().map(Vec::len).sum::<usize>() / 2;
        let mut added = 0;
        while added < target {
            let len = (random.random_range(400f64.ln()..5_000f64.ln())).exp() as usize;
            let gc = gcs[random.random_range(0..gcs.len())];
            contigs.push(spire_dna(&mut random, len, gc));
            added += len;
        }
        for at in (1..contigs.len()).rev() {
            contigs.swap(at, random.random_range(0..=at));
        }
    }
    samples
}

/// Benchmarks mixed-GC 88-96% ANI cross-host strain metagenomes (dense groups + 2-contig pairs +
/// unique contigs): reports pack bytes, kept-pack rate, literal bases, wall/CPU build time, cold
/// read latency, and verifies 100% lossless round-trip.
#[test]
#[ignore = "benchmark"]
fn spire_strain_bench() {
    let samples = spire_strains();
    let total_bases: u64 = samples.iter().flatten().map(|c| c.len() as u64).sum();
    let total_contigs: usize = samples.iter().map(Vec::len).sum();
    eprintln!(
        "spire_strain fixture: {} samples, {total_contigs} contigs, {total_bases} bp",
        samples.len()
    );
    let dir = tempfile::tempdir().unwrap();
    let pieces = dir.path().join("pieces");
    let output = dir.path().join("output");
    std::fs::create_dir(&pieces).unwrap();
    std::fs::create_dir(&output).unwrap();
    let records = write_pieces(&pieces, &samples, |s, c| format!("s{s}_{c}"));
    let before: u64 = records.iter().flatten().map(|r| aligned(r.bytes)).sum();
    let piece_path = |s: usize| pieces.join(s.to_string());
    let physical: Vec<usize> = (0..samples.len()).collect();
    let dense = delta_seeder().unwrap();
    let parts = (&piece_path as &dyn Fn(usize) -> PathBuf, output.as_path());
    let t0 = std::time::Instant::now();
    let c0 = cpu_secs();
    let shared = share_contigs(&physical, &records, parts, (0, &dense, PACK_CAPS)).unwrap();
    let pack_wall = t0.elapsed().as_secs_f64();
    let pack_cpu = cpu_secs() - c0;
    let c = shared.counts;
    let mut mixed = vec![None; samples.len()];
    for (s, rec, _) in &shared.samples {
        mixed[*s] = Some(aligned(rec.sequence.bytes));
    }
    let own: u64 = (records.iter().zip(&mixed))
        .map(|(r, m)| m.unwrap_or_else(|| aligned(r.as_ref().unwrap().bytes)))
        .sum();
    let pack_bytes: u64 = shared.packs.iter().map(|(r, ..)| aligned(r.bytes)).sum();
    let total_seq = own + pack_bytes;
    let (mut resident_total, mut meta_total, mut max_ratio) = (0u64, 0u64, 0.0f64);
    let mut open_ns = 0.0f64;
    for (_, path, _) in &shared.packs {
        let bytes = std::fs::read(path).unwrap();
        let source: Arc<dyn ReadAt> = Arc::new(bytes.clone());
        let stored = u64::from_le_bytes(bytes[20..28].try_into().unwrap()) as usize;
        let meta = &bytes[..32 + stored];
        let mut best_ns = f64::MAX;
        let mut pack = None;
        for _ in 0..5 {
            let t = std::time::Instant::now();
            let opened =
                ClusterSequence::from_meta(source.clone(), meta, ClusterSequence::next_id())
                    .unwrap();
            best_ns = best_ns.min(t.elapsed().as_nanos() as f64);
            pack = Some(opened);
        }
        let pack = pack.unwrap();
        let res = pack.resident_bytes() as u64;
        let mb = pack.meta_bytes();
        resident_total += res;
        meta_total += mb;
        max_ratio = max_ratio.max(res as f64 / mb.max(1) as f64);
        open_ns += best_ns;
    }
    eprintln!(
        "share_contigs: wall {pack_wall:.3}s cpu {pack_cpu:.3}s | packs {} kept {} \
         guard_declined {} (guard {} B / {} raw) | packed_bases {} literal_bases {} \
         novel_bases {} | dir {} rep {} slice {} lit {} B | resident {} B ({:.2}x dir, max \
         {:.2}x) open {:.0} ns/pack | total {total_seq} B ({:.4} B/bp, {:.2}% of raw {before} B)",
        c.packs,
        c.kept,
        c.guard_packs,
        c.guard_bytes,
        c.guard_alone,
        c.packed_bases,
        c.packed.literal_bases,
        c.packed.novel_bases,
        c.packed.directory_bytes,
        c.packed.rep_bytes,
        c.packed.slice_bytes,
        c.packed.literal_bytes,
        resident_total,
        resident_total as f64 / meta_total.max(1) as f64,
        max_ratio,
        open_ns / shared.packs.len().max(1) as f64,
        total_seq as f64 / total_bases as f64,
        100.0 * total_seq as f64 / before as f64,
    );
    // Full end-to-end build_shard timing and lossless verification.
    let fdir = dir.path().join("full");
    std::fs::create_dir(&fdir).unwrap();
    let inputs = write_entries(&fdir, &samples);
    let mut opts = build_options(&fdir, 8);
    opts.parameters.order = EntryOrder::Similarity;
    let out = fdir.join("spire.jam");
    let bt0 = std::time::Instant::now();
    let bc0 = cpu_secs();
    build_shard(&inputs, &out, &opts).unwrap();
    let build_wall = bt0.elapsed().as_secs_f64();
    let build_cpu = cpu_secs() - bc0;
    let shard = Shard::open(&out).unwrap();
    shard.verify().unwrap();
    assert_exact(&[&shard], &samples);
    let jamseq = sequence_bytes(&shard);
    eprintln!(
        "build_shard: wall {build_wall:.3}s cpu {build_cpu:.3}s | .jamseq {jamseq} B \
         ({:.4} B/bp, {:.2}x vs 2-bit)",
        jamseq as f64 / total_bases as f64,
        (total_bases as f64 / 4.0) / jamseq as f64,
    );
}

/// Generates AT-rich prokaryotic coding DNA (~1.65 b/bp) for standalone superblock tests.
fn at_coding_dna(random: &mut rand::rngs::StdRng, len: usize) -> Vec<u8> {
    const CODONS: &[(&[u8; 3], u32)] = &[
        (b"AAA", 48),
        (b"AAT", 42),
        (b"ATA", 38),
        (b"ATT", 36),
        (b"TTT", 35),
        (b"TTA", 32),
        (b"TAT", 30),
        (b"GAA", 28),
        (b"GAT", 26),
        (b"AAG", 22),
        (b"ACA", 20),
        (b"CAA", 18),
        (b"GTT", 16),
        (b"GTA", 14),
        (b"ACT", 12),
        (b"CAT", 10),
        (b"GCT", 8),
        (b"CCT", 6),
        (b"GGT", 6),
        (b"CGT", 4),
    ];
    let total: u32 = CODONS.iter().map(|(_, w)| *w).sum();
    let mut out = Vec::with_capacity(len + 3);
    while out.len() < len {
        let mut pick = random.random_range(0..total);
        for &(codon, weight) in CODONS {
            if pick < weight {
                out.extend_from_slice(codon);
                break;
            }
            pick -= weight;
        }
    }
    out.truncate(len);
    out
}

/// `compress_piece` compresses final standalone raw Pass-1 pieces with inline or trailing names,
/// skips incompressible random pieces without rewriting them, and round-trips through `build_shard`.
#[test]
fn compress_piece_standalone() {
    let dir = tempfile::tempdir().unwrap();
    let mut random = rng(0xc0a1);
    // Inline-names skewed bacterial piece (both <256 kb Order-4 and >256 kb Order-5) compresses.
    let inline_path = dir.path().join("inline");
    let seq_a = at_coding_dna(&mut random, 300_000);
    let mut w = PackedWriter::new();
    w.add_contig(b"ctg0", &seq_a).unwrap();
    let raw_rec = write_packed(w, &inline_path, false).unwrap();
    let comp_rec = compress_piece(&inline_path, &raw_rec).unwrap().unwrap();
    assert!(comp_rec.bytes < raw_rec.bytes);
    let file = Arc::new(LocalFile::open(&inline_path).unwrap());
    let (table, names) = read_table_header(file.as_ref()).unwrap();
    assert!(names.base_bytes.is_some());
    let packed = PackedSequence::open(file, Arc::new(table));
    let mut out = Vec::new();
    packed.read(0, 0..seq_a.len() as u64, &mut out).unwrap();
    assert_eq!(out, seq_a);

    // Trailing-names (>64 KiB compressed names) piece preserves all names and bases.
    let trail_path = dir.path().join("trailing");
    let mut w = PackedWriter::new();
    let mut expected_names = Vec::new();
    for i in 0..6_000usize {
        let name = format!(
            "c{i:05}_{:016x}{:016x}",
            random.random::<u64>(),
            random.random::<u64>()
        )
        .into_bytes();
        let bases = at_coding_dna(&mut random, 32);
        w.add_contig(&name, &bases).unwrap();
        expected_names.push((name, bases));
    }
    let raw_trail = write_packed(w, &trail_path, false).unwrap();
    let comp_trail = compress_piece(&trail_path, &raw_trail).unwrap().unwrap();
    assert!(comp_trail.bytes < raw_trail.bytes);
    let file = Arc::new(LocalFile::open(&trail_path).unwrap());
    let (table, names) = read_table_header(file.as_ref()).unwrap();
    assert!(names.inline_names.is_none() && names.base_bytes.is_some());
    let packed = PackedSequence::open(file, Arc::new(table));
    for idx in [0, 2_345, 5_999] {
        assert_eq!(packed.contig_name(idx).unwrap(), expected_names[idx].0);
        packed
            .read(idx, 0..expected_names[idx].1.len() as u64, &mut out)
            .unwrap();
        assert_eq!(out, expected_names[idx].1);
    }

    // Incompressible uniform random piece returns None and leaves file untouched.
    let rand_path = dir.path().join("rand");
    let rand_seq = random_bases(&mut random, 80_000);
    let mut w = PackedWriter::new();
    w.add_contig(b"r0", &rand_seq).unwrap();
    let raw_rand = write_packed(w, &rand_path, false).unwrap();
    assert!(compress_piece(&rand_path, &raw_rand).unwrap().is_none());

    // End-to-end build_shard in Similarity order with two unrelated standalone bacterial entries.
    let entries = vec![
        vec![at_coding_dna(&mut random, 120_000)],
        vec![at_coding_dna(&mut random, 120_000)],
    ];
    let inputs = write_entries(dir.path(), &entries);
    let shard = built(dir.path(), "alone", &inputs, EntryOrder::Similarity);
    shard.verify().unwrap();
    assert_exact(&[&shard], &entries);
    let bases = 240_000u64;
    let jamseq = sequence_bytes(&shard);
    assert!(
        jamseq * 100 < bases * 23,
        "standalone bacterial entries should compress below 0.23 B/bp: {jamseq} / {bases}"
    );
}

/// Similarity builds skip Pass-1 SHA-256 on raw pieces, yet surviving standalone raw entries
/// receive the exact canonical manifest digest matching an Input-order build.
#[test]
fn deferred_raw_digests() {
    let dir = tempfile::tempdir().unwrap();
    let mut random = rng(0x5a25);
    let entries = vec![
        vec![
            random_bases(&mut random, 260_000),
            random_bases(&mut random, 40_000),
        ],
        vec![
            random_bases(&mut random, 260_000),
            random_bases(&mut random, 40_000),
        ],
    ];
    let inputs = write_entries(dir.path(), &entries);
    let input = built(dir.path(), "input", &inputs, EntryOrder::Input);
    let similar = built(dir.path(), "similar", &inputs, EntryOrder::Similarity);
    similar.verify().unwrap();
    assert_exact(&[&similar], &entries);
    let digests = |shard: &Shard| -> BTreeMap<String, String> {
        shard
            .manifest()
            .entries
            .iter()
            .map(|e| (e.name.clone(), e.sequence.as_ref().unwrap().sha256.clone()))
            .collect()
    };
    let expected = digests(&input);
    let got = digests(&similar);
    assert!(got.values().all(|hex| hex.len() == 64));
    assert_eq!(got, expected);
}

/// Direct 2-bit bit-copy and streaming raw frames match `PackedWriter::add_contig` + `into_frames`
/// byte for byte across all bit alignments, frame boundaries, and ambiguity runs.
#[test]
fn packed_copy_exact() {
    let dir = tempfile::tempdir().unwrap();
    let mut random = rng(0x2b17_c091);
    let mut contigs = Vec::new();
    for len in [0, 1, 2, 3, 4, 5, 7, 13, 64, 16_367, 16_368, 16_369, 25_001] {
        let mut seq = random_bases(&mut random, len);
        if len >= 20 {
            seq[5..9].fill(b'N');
        }
        contigs.push(seq);
    }
    let piece = dir.path().join("piece");
    let mut writer = PackedWriter::new();
    for (i, seq) in contigs.iter().enumerate() {
        writer.add_contig(format!("c{i}").as_bytes(), seq).unwrap();
    }
    let rec = write_packed(writer, &piece, false).unwrap();
    let keep = [1, 3, 5, 6, 8, 9, 11, 12];
    let mut ref_writer = PackedWriter::new();
    for &idx in &keep {
        ref_writer.add_contig(b"own", &contigs[idx]).unwrap();
    }
    let (want_frames, want_comp) = ref_writer.into_frames().unwrap();
    assert!(!want_comp);
    let source = LocalFile::open(&piece).unwrap();
    let (table, _) = read_table_header(&source).unwrap();
    let mut reader = RawFrameReader::open(&piece, rec.meta_bytes, table.bases()).unwrap();
    let mut packed = Vec::new();
    let mut copied = 0u64;
    for &idx in &keep {
        let range = table.contig_range(idx).unwrap();
        reader
            .visit_span(range, |data, off, len| {
                append_packed_bits(&mut packed, &mut copied, data, off, len);
            })
            .unwrap();
    }
    let mut got_frames = Vec::new();
    let mut digest = Sha256::new();
    let written = write_raw_frames(&packed, &mut got_frames, &mut digest, &piece).unwrap();
    assert_eq!(written as usize, want_frames.len());
    assert_eq!(got_frames, want_frames);
    assert_eq!(
        hex::encode(digest.finalize()),
        hex::encode(Sha256::digest(&want_frames))
    );
}

/// Unchecked Pass-1 `PieceContigs::read` and `Pieces::read` match `PackedSequence::read_bases`
/// across multi-block (>256 contigs) raw pieces with N runs.
#[test]
fn piece_read_exact() {
    let dir = tempfile::tempdir().unwrap();
    let mut random = rng(0x91ec_e101);
    let contigs: Vec<Vec<u8>> = (0..320)
        .map(|i| {
            let len = if i % 29 == 0 {
                0
            } else {
                random.random_range(10..400)
            };
            let mut seq = random_bases(&mut random, len);
            if len > 25 && i % 7 == 0 {
                seq[10..18].fill(b'N');
            }
            seq
        })
        .collect();
    let path = dir.path().join("p0");
    let mut writer = PackedWriter::new();
    for (i, seq) in contigs.iter().enumerate() {
        writer.add_contig(format!("k{i}").as_bytes(), seq).unwrap();
    }
    let _rec = write_packed(writer, &path, false).unwrap();
    let whole = PieceContigs::read(&path).unwrap();
    assert_eq!(whole.contigs().len(), contigs.len());
    for (i, (name, bases)) in whole.contigs().into_iter().enumerate() {
        assert_eq!(name, format!("k{i}").as_bytes());
        assert_eq!(bases, contigs[i].as_slice());
    }
    let paths = [path];
    let pieces = Pieces::new(&paths);
    let wanted = [0, 7, 128, 255, 256, 257, 319];
    let mut got = Vec::new();
    pieces
        .read(0, Some(&wanted), &mut |c, b| {
            got.push((c, b.to_vec()));
            Ok(())
        })
        .unwrap();
    assert_eq!(got.len(), wanted.len());
    for ((c, b), &idx) in got.into_iter().zip(&wanted) {
        assert_eq!(c, idx);
        assert_eq!(b, contigs[idx]);
    }
}

/// Items start in order and give their results in order while those at work stay below the
/// limit, a heavy one runs alone, and the first failure starts no more.
#[test]
fn turns_in_order() {
    let mut random = rng(0x7u64);
    let weights: Vec<u64> = (0..300).map(|_| random.random_range(0..60)).collect();
    let (started, busy) = (AtomicUsize::new(0), Mutex::new((0u64, 0usize)));
    let work = |at: usize| {
        started.fetch_add(1, Ordering::Relaxed);
        let mut state = lock(&busy);
        (state.0, state.1) = (state.0 + weights[at], state.1 + 1);
        assert!(state.1 == 1 || state.0 < 100 + 60, "{state:?}");
        drop(state);
        std::thread::yield_now();
        let mut state = lock(&busy);
        (state.0, state.1) = (state.0 - weights[at], state.1 - 1);
        match at {
            280 => Err(IndexError::format("item 280")),
            _ => Ok(at),
        }
    };
    let done = take_turns(&weights[..280], 100, &work).unwrap();
    assert!(done.into_iter().eq(0..280));
    assert_eq!(started.swap(0, Ordering::Relaxed), 280);
    let failed = take_turns(&weights, 1, &work).unwrap_err();
    assert!(failed.to_string().contains("item 280"));
    assert!(started.load(Ordering::Relaxed) < 300);
    let none = take_turns(&[], 100, &work).unwrap();
    assert!(none.is_empty());
}

/// Taking the sole pack of batch 1 before the midpoint of batch 0 retires batch 1; the late
/// midpoint prefetch sees it retired and never calls the single-use loader a second time.
#[test]
fn late_prefetch_skips() {
    let batches = [0..17, 17..18];
    let loads = [AtomicUsize::new(0), AtomicUsize::new(0)];
    let load = |place: usize| {
        if loads[place].fetch_add(1, Ordering::AcqRel) > 0 {
            return Err(IndexError::format("batch loaded twice"));
        }
        Ok(HeldBatch {
            bytes: Vec::new(),
            contigs: Vec::new(),
        })
    };
    let held = HeldBatches::new(&batches, &load).unwrap();
    let _ = held.take(17).unwrap();
    let _ = held.take(8).unwrap();
    assert_eq!(loads[0].load(Ordering::Acquire), 1);
    assert_eq!(loads[1].load(Ordering::Acquire), 1);
}

/// An item heavier than the rolling weight cap waits until all prior active work completes so
/// it never overlaps with another item.
#[test]
fn heavy_turn_alone() {
    use std::sync::Barrier;
    let weights = [120u64, 120, 300];
    let busy = Mutex::new((0u64, 0usize));
    let both = Barrier::new(2);
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(4)
        .build()
        .unwrap();
    let work = |at: usize| {
        let mut state = lock(&busy);
        (state.0, state.1) = (state.0 + weights[at], state.1 + 1);
        if at == 2 {
            assert_eq!(*state, (300, 1));
        } else {
            assert!(state.1 == 1 || state.0 <= 256, "{state:?}");
        }
        drop(state);
        if at < 2 {
            both.wait();
            if at == 1 {
                std::thread::sleep(std::time::Duration::from_millis(10));
            }
        }
        let mut state = lock(&busy);
        (state.0, state.1) = (state.0 - weights[at], state.1 - 1);
        Ok(at)
    };
    let done = pool.install(|| take_turns(&weights, 256, &work)).unwrap();
    assert_eq!(done, vec![0, 1, 2]);
}
