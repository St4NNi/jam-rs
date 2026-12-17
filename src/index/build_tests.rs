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

/// Builds in input and in similarity order agree on every entry, search and screen, while the
/// clusters make the sequence file far smaller and the color sets smaller.
#[test]
fn clustered_search_parity() {
    let directory = tempfile::tempdir().unwrap();
    let data = clustered();
    let inputs = write_entries(directory.path(), &data.entries);
    let input = built(directory.path(), "input", &inputs, EntryOrder::Input);
    let similar = built(directory.path(), "similar", &inputs, EntryOrder::Similarity);
    let manifest = similar.manifest();
    assert!(input.manifest().clusters.is_empty());
    assert_eq!(manifest.clusters.len(), 3);
    assert!(
        manifest
            .clusters
            .iter()
            .all(|cluster| cluster.entries == 10)
    );
    let stats = similar.stats();
    assert_eq!((stats.clusters, stats.clustered_entries), (3, 30));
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
    let mut fasta = Vec::new();
    let held = [data.members[0][3], 4];
    for (at, contig) in held.iter().flat_map(|&e| &data.entries[e]).enumerate() {
        fasta.extend(format!(">assembly_{at}\n").bytes());
        fasta.extend_from_slice(contig);
        fasta.push(b'\n');
    }
    let assembly = directory.path().join("assembly.fa");
    std::fs::write(&assembly, fasta).unwrap();
    let screened = |shard: &Shard| {
        let screener = Screener::new(shard, ScreenConfig::default()).unwrap();
        let mut reported = Vec::new();
        let summary = screener
            .screen_assembly(&assembly, "assembly", no_stop(), &mut |report| {
                reported.push(format!("{report:?}"));
                Ok(())
            })
            .unwrap();
        reported.sort();
        let counts = (summary.surveyed_entries, summary.reported_entries);
        (reported, counts, summary.fragments, summary.alignments)
    };
    let screen = screened(&input);
    assert!(screen.0.iter().any(|report| report.contains("entry4/")));
    let member = format!("entry{}/", data.members[0][3]);
    assert!(screen.0.iter().any(|report| report.contains(&member)));
    assert!(screened(&similar) == screen);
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

/// Warmed pins of named entries pin a cluster once for all its members, pins of all packed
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
    for (parts, packed_pins) in [
        (vec![Part::Sketch, named], 2),
        (vec![Part::Packed(None)], 1),
    ] {
        let cache = directory.path().join(format!("cache-{packed_pins}"));
        let plan = Plan::choose(&head, 1 << 30, 1 << 30, &parts).unwrap();
        let pins: Vec<_> = plan
            .pins
            .iter()
            .filter(|pin| pin.part == "packed")
            .collect();
        assert_eq!(pins.len(), packed_pins);
        if packed_pins == 1 {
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
