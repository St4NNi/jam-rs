//! Parity of whole searches with and without exact-input reuse of stage 3 across entries.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::ReuseCounts;
use crate::index::order::EntryOrder;
use crate::index::{Shard, build_shard};
use crate::search::{DropReason, EntryEvent, SearchConfig, SearchStage, Searcher};
use crate::seeds::reverse_complement;
use crate::test_support::{
    build_options, diverged, random_bases, rng, search_config, search_with, test_shard,
    with_substitutions, without_times, write_entries,
};
use rand::RngExt;
use std::collections::BTreeMap;
use std::ops::Range;

/// Stage 3 on four threads with `flank` bases around each candidate bin.
fn config(flank: u64) -> SearchConfig {
    SearchConfig {
        last_stage: SearchStage::Align,
        flank,
        ..search_config(4)
    }
}

/// Searches with and without reuse, checks that every event of every entry (decisions,
/// fragments, CIGARs, coordinates, scores, alternatives, work) and the summary are equal, and
/// returns the reuse counts.
fn parity(shard: &Shard, query: &[u8], config: &SearchConfig) -> (ReuseCounts, Events) {
    let reused = Searcher::new(shard).unwrap().with_reuse(true);
    let (summary, events) = search_with(&reused, query, false, config, false);
    let plain = Searcher::new(shard).unwrap().with_reuse(false);
    let (plain_summary, plain_events) = search_with(&plain, query, false, config, false);
    assert_eq!(events, plain_events);
    assert_eq!(without_times(summary), without_times(plain_summary));
    assert_eq!(plain.reuse_counts(), ReuseCounts::default());
    let counts = reused.reuse_counts();
    eprintln!("reuse claims: {counts:?}");
    (counts, events)
}

type Events = BTreeMap<u32, Vec<EntryEvent>>;

fn confirmed(events: &Events) -> usize {
    (events.values())
        .filter(|list| matches!(list.last(), Some(EntryEvent::Confirmed { .. })))
        .count()
}

/// One genome copied into many entries: exact clones, a change outside the windows, a change
/// inside them, an extra contig before it, reverse complements and a shifted copy. Clones share
/// classes, and every result equals the search without reuse, also without the first clone.
#[test]
fn clonal_entries_parity() {
    let directory = tempfile::tempdir().unwrap();
    let mut random = rng(71);
    let genome = random_bases(&mut random, 40_000);
    let mut entries: Vec<Vec<Vec<u8>>> = (0..10).map(|_| vec![genome.clone()]).collect();
    let mut outside = genome.clone();
    outside[1_000] = if outside[1_000] == b'A' { b'C' } else { b'A' };
    let mut inside = genome.clone();
    inside[19_500] = if inside[19_500] == b'A' { b'C' } else { b'A' };
    entries.push(vec![outside]);
    entries.push(vec![inside]);
    entries.push(vec![random_bases(&mut random, 700), genome.clone()]);
    entries.push(vec![reverse_complement(&genome)]);
    entries.push(vec![reverse_complement(&genome)]);
    let shifted = [
        &genome[..5_000],
        &random_bases(&mut random, 50)[..],
        &genome[5_000..],
    ]
    .concat();
    entries.push(vec![shifted]);
    for _ in 0..4 {
        entries.push(vec![random_bases(&mut random, 30_000)]);
    }
    let shard = test_shard(directory.path(), &entries);
    let query = diverged(&mut random, &genome[18_000..21_000], 0.99);
    let (counts, events) = parity(&shard, &query, &config(8_192));
    assert_eq!(confirmed(&events), 16, "{counts:?}");
    // Ten clones and the copy changed outside its windows share one forward class, the two
    // reverse complements another: at most seven distinct inputs lead.
    assert!(counts.hits + counts.busy >= 10, "{counts:?}");
    assert!(counts.leads <= 7, "{counts:?}");
    let skipped = SearchConfig {
        skip_entry: Some(0),
        ..config(8_192)
    };
    let (counts, events) = parity(&shard, &query, &skipped);
    assert_eq!(confirmed(&events), 15);
    assert!(counts.hits + counts.busy >= 9, "{counts:?}");
}

/// Short contigs read whole, so their windows end at both contig ends, with ambiguity bytes:
/// clones of a contig the query aligns to but that fails the identity rule share their exact
/// negative, and clones it qualifies on share their hit.
#[test]
fn negatives_edges_parity() {
    let directory = tempfile::tempdir().unwrap();
    let mut random = rng(72);
    let mut near = random_bases(&mut random, 6_000);
    near[100..140].fill(b'N');
    near[5_900] = b'R';
    let query = near[1_000..4_000].to_vec();
    let far = [
        &near[..1_000],
        &diverged(&mut random, &near[1_000..4_000], 0.96)[..],
        &near[4_000..],
    ]
    .concat();
    let mut entries: Vec<Vec<Vec<u8>>> = Vec::new();
    for _ in 0..6 {
        entries.push(vec![near.clone()]);
        entries.push(vec![far.clone()]);
    }
    let shard = test_shard(directory.path(), &entries);
    let mut config = config(8_192);
    config.rule.min_identity = 0.97;
    let (counts, events) = parity(&shard, &query, &config);
    assert_eq!(confirmed(&events), 6, "{events:?}");
    let negatives = (events.values())
        .filter(|list| {
            matches!(
                list.last(),
                Some(EntryEvent::Dropped {
                    stage: SearchStage::Align,
                    reason: DropReason::Decision,
                    ..
                })
            )
        })
        .count();
    assert_eq!(negatives, 6, "{events:?}");
    assert!(counts.hits + counts.busy >= 8, "{counts:?}");
}

/// Narrow flanks make windows grow while they align: a grown contig examined bases beyond its
/// input, so it gives nothing to reuse, and the results still equal the search without reuse.
#[test]
fn growing_windows_parity() {
    let directory = tempfile::tempdir().unwrap();
    let mut random = rng(73);
    let genome = random_bases(&mut random, 60_000);
    let entries: Vec<Vec<Vec<u8>>> = (0..6).map(|_| vec![genome.clone()]).collect();
    let shard = test_shard(directory.path(), &entries);
    let query = diverged(&mut random, &genome[25_000..29_000], 0.99);
    let (counts, events) = parity(&shard, &query, &config(500));
    assert_eq!(confirmed(&events), 6);
    assert_eq!(counts.hits, 0, "{counts:?}");
}

/// Clonal draft genomes with seven copies of a 16S-like operon, some of six shared accessory
/// contigs and a few unique ones, cut at their own places and partly reverse complemented.
fn operon_drafts(count: usize, length: usize) -> (Vec<Vec<Vec<u8>>>, Vec<u8>) {
    let mut random = rng(74);
    let operon = random_bases(&mut random, 1_500);
    let mut ancestor = random_bases(&mut random, length);
    for copy in 1..=7 {
        let at = copy * length / 8;
        ancestor[at..at + operon.len()].copy_from_slice(&operon);
    }
    let accessory: Vec<Vec<u8>> = (0..6)
        .map(|_| {
            let length = random.random_range(4_000..12_000);
            random_bases(&mut random, length)
        })
        .collect();
    let mut entries = Vec::with_capacity(count);
    for member in 0..count {
        let mut genome = match member % 4 {
            0 => ancestor.clone(),
            _ => with_substitutions(&mut random, &ancestor, 0.999),
        };
        for copy in 1..=7 {
            let at = copy * length / 8;
            genome[at..at + operon.len()].copy_from_slice(&operon);
        }
        let mut cuts: Vec<usize> = (0..random.random_range(2..8))
            .map(|_| random.random_range(1..length))
            .collect();
        cuts.extend([0, length]);
        cuts.sort_unstable();
        cuts.dedup();
        let mut contigs: Vec<Vec<u8>> = (cuts.windows(2))
            .map(|pair| match random.random_bool(0.3) {
                true => reverse_complement(&genome[pair[0]..pair[1]]),
                false => genome[pair[0]..pair[1]].to_vec(),
            })
            .collect();
        for element in &accessory {
            if random.random_bool(0.4) {
                contigs.push(element.clone());
            }
        }
        if member % 5 == 0 {
            contigs.push(random_bases(&mut random, 1_000));
        }
        entries.push(contigs);
    }
    (entries, operon)
}

/// The reported alignments of a search by entry name (with contigs by name), the seconds it took
/// and the reuse counts.
fn named_search(shard: &Shard, query: &[u8]) -> (BTreeMap<String, String>, f64, ReuseCounts) {
    use crate::report::DecisionRecord;
    let searcher = Searcher::new(shard).unwrap().with_reuse(true);
    let started = std::time::Instant::now();
    let (_, events) = search_with(&searcher, query, false, &search_config(4), false);
    let seconds = started.elapsed().as_secs_f64();
    let mut named = BTreeMap::new();
    for (entry, list) in events {
        for event in list {
            if let EntryEvent::Confirmed { aligned, contigs } = event {
                let record = DecisionRecord::new(&aligned.decision, &contigs).unwrap();
                let name = shard.manifest().entries[entry as usize].name.clone();
                named.insert(name, format!("{record:?}"));
            }
        }
    }
    (named, seconds, searcher.reuse_counts())
}

/// Builds the operon drafts in input and in similarity order: searches of the operon agree by
/// entry name, and the times, reuse counts and sequence bytes of both are printed.
fn drafts_compare(count: usize, length: usize) {
    let directory = tempfile::tempdir().unwrap();
    let (entries, operon) = operon_drafts(count, length);
    let inputs = write_entries(directory.path(), &entries);
    let built = |name: &str, order: EntryOrder| {
        let mut options = build_options(directory.path(), 4);
        options.parameters.order = order;
        let output = directory.path().join(format!("{name}.jam"));
        let started = std::time::Instant::now();
        build_shard(&inputs, &output, &options).unwrap();
        let seconds = started.elapsed().as_secs_f64();
        let shard = Shard::open(&output).unwrap();
        let files = shard.manifest().sequence_files.iter();
        let sequences: u64 = files.map(|file| file.bytes).sum();
        eprintln!("{name}: build {seconds:.2} s, {sequences} sequence bytes");
        output
    };
    let input = built("input", EntryOrder::Input);
    let similar = built("similar", EntryOrder::Similarity);
    let input_shard = Shard::open(&input).unwrap();
    let similar_shard = Shard::open(&similar).unwrap();
    assert!(!similar_shard.manifest().clusters.is_empty());
    let repeats: usize = std::env::var("JAM_TIMING_REPEATS").map_or(1, |n| n.parse().unwrap());
    for query in [operon.clone(), reverse_complement(&operon)] {
        let (expected, mut plain, plain_counts) = named_search(&input_shard, &query);
        let (events, mut clustered, counts) = named_search(&Shard::open(&similar).unwrap(), &query);
        // Repeats take the fastest of each, a fresh open of the clustered shard every time.
        for _ in 1..repeats {
            plain = plain.min(named_search(&input_shard, &query).1);
            clustered = clustered.min(named_search(&Shard::open(&similar).unwrap(), &query).1);
        }
        let found = events.len();
        eprintln!(
            "operon search: input order {plain:.3} s {plain_counts:?}, clustered {clustered:.3} \
             s {counts:?}, {found} confirmed"
        );
        assert_eq!(found, count);
        assert!(events == expected);
    }
}

#[test]
fn clustered_drafts_parity() {
    drafts_compare(24, 40_000);
}

/// The 256-entry timing run: `cargo test --release -- --ignored clustered_drafts_timing`.
#[test]
#[ignore = "timing run of 256 draft genomes"]
fn clustered_drafts_timing() {
    drafts_compare(256, 200_000);
}

/// Entries with the same two contigs in either order, each contig with one copy of a gene: a
/// cluster stores them in one contig order, yet the copy that wins the tie and the order of the
/// alternatives stay those of the input order, as names follow it.
#[test]
fn swapped_copies_named() {
    let directory = tempfile::tempdir().unwrap();
    let mut random = rng(76);
    let gene = random_bases(&mut random, 1_500);
    let contig = |random: &mut _, at: usize| {
        let mut bases = random_bases(random, 20_000);
        bases[at..at + gene.len()].copy_from_slice(&gene);
        bases
    };
    let (first, second) = (contig(&mut random, 6_000), contig(&mut random, 11_000));
    let entries: Vec<Vec<Vec<u8>>> = (0..8)
        .map(|entry| match entry % 2 {
            0 => vec![first.clone(), second.clone()],
            _ => vec![second.clone(), first.clone()],
        })
        .collect();
    let inputs = write_entries(directory.path(), &entries);
    let built = |name: &str, order: EntryOrder| {
        let mut options = build_options(directory.path(), 2);
        options.parameters.order = order;
        let output = directory.path().join(format!("{name}.jam"));
        build_shard(&inputs, &output, &options).unwrap();
        Shard::open(&output).unwrap()
    };
    let (input, similar) = (
        built("input", EntryOrder::Input),
        built("similar", EntryOrder::Similarity),
    );
    let (expected, _, _) = named_search(&input, &gene);
    let (found, _, _) = named_search(&similar, &gene);
    assert_eq!(expected.len(), entries.len());
    assert!(
        expected
            .values()
            .all(|record| record.contains("alternatives: [Fragment"))
    );
    assert!(found == expected);
}

/// Clones in a shard built in similarity order are stored as clusters: windows that copy the
/// cluster reference claim by key, and every result equals the search without reuse.
#[test]
fn clustered_clones_parity() {
    let directory = tempfile::tempdir().unwrap();
    let mut random = rng(75);
    let genome = random_bases(&mut random, 40_000);
    let mut entries: Vec<Vec<Vec<u8>>> = (0..12).map(|_| vec![genome.clone()]).collect();
    let mut inside = genome.clone();
    inside[19_500] = if inside[19_500] == b'A' { b'C' } else { b'A' };
    entries.push(vec![inside]);
    for _ in 0..3 {
        entries.push(vec![reverse_complement(&genome)]);
    }
    let inputs = write_entries(directory.path(), &entries);
    let mut options = build_options(directory.path(), 2);
    options.parameters.order = EntryOrder::Similarity;
    let output = directory.path().join("clustered.jam");
    build_shard(&inputs, &output, &options).unwrap();
    let shard = Shard::open(&output).unwrap();
    assert!(!shard.manifest().clusters.is_empty());
    let keyed = (0..entries.len() as u32)
        .filter(|&entry| {
            let packed = shard.packed(entry).unwrap();
            let window = 18_000..21_000;
            packed.exact_key(0, std::slice::from_ref(&window)).is_some()
        })
        .count();
    assert_eq!(
        keyed, 15,
        "every clone but the changed one copies the reference"
    );
    let query = diverged(&mut random, &genome[18_000..21_000], 0.99);
    let (counts, events) = parity(&shard, &query, &config(8_192));
    assert_eq!(confirmed(&events), 16, "{counts:?}");
    assert!(counts.hits + counts.busy >= 13, "{counts:?}");
    assert!(counts.leads <= 3, "{counts:?}");
}

/// Builds `directory/clustered.jam` of `entries` in similarity order, so clones are stored as
/// clusters, and opens it.
fn clustered(directory: &std::path::Path, entries: &[Vec<Vec<u8>>]) -> Shard {
    let inputs = write_entries(directory, entries);
    let mut options = build_options(directory, 2);
    options.parameters.order = EntryOrder::Similarity;
    let output = directory.join("clustered.jam");
    build_shard(&inputs, &output, &options).unwrap();
    let shard = Shard::open(&output).unwrap();
    assert!(!shard.manifest().clusters.is_empty());
    shard
}

/// The input index of each entry of a shard built by `write_entries`.
fn inputs(shard: &Shard) -> Vec<usize> {
    let names = shard.manifest().entries.iter();
    names
        .map(|record| record.name.strip_prefix("entry").unwrap().parse().unwrap())
        .collect()
}

/// Forward and reverse clean copies in a cluster prove their empty windows without reading them,
/// changed and ambiguous copies read theirs, and every entry decides alike with and without the
/// proofs, work included.
#[test]
fn clustered_proofs_parity() {
    use super::tests::{align_located, proven_windows, rule};
    use crate::search::{ContigWindows, LocatedEntry};
    let directory = tempfile::tempdir().unwrap();
    let mut random = rng(0x7e4);
    let genome = random_bases(&mut random, 40_000);
    let mut changed = genome.clone();
    changed[1_400] = if changed[1_400] == b'A' { b'C' } else { b'A' };
    let mut gapped = genome.clone();
    gapped[14_400..14_420].fill(b'N');
    let mut entries: Vec<Vec<Vec<u8>>> = (0..4).map(|_| vec![genome.clone()]).collect();
    entries.extend([
        vec![changed],
        vec![gapped],
        vec![reverse_complement(&genome)],
    ]);
    let shard = clustered(directory.path(), &entries);
    let query = diverged(&mut random, &genome[30_000..31_500], 0.99);
    let located = |entry: u32| LocatedEntry {
        entry,
        coverage_bound: query.len() as u64,
        containment_estimate: 1.0,
        alignment_windows: vec![ContigWindows {
            contig: 0,
            ranges: vec![1_000..1_800, 14_000..14_900, 29_000..32_000],
        }],
    };
    let mut proven = 0;
    for (entry, input) in inputs(&shard).into_iter().enumerate() {
        let located = located(entry as u32);
        let (with, without) = super::window::with_and_without(|| {
            let aligned = align_located(&shard, &query, false, &located, &rule("0.5"));
            (aligned, proven_windows(&shard, &located, &query))
        });
        assert_eq!(with.0, without.0, "entry {input}");
        assert_eq!(with.0.decision.qualifies, input != 6, "entry {input}");
        assert_eq!(without.1, 0);
        if shard.manifest().entries[entry].cluster.is_none() {
            continue;
        }
        // Clean copies (both strands) prove via packed, and changed/N-gapped empty windows prove
        // via `ascii_empty` before `PreparedWindow` allocation.
        let empty = match input {
            6 => &located.alignment_windows[0].ranges[..],
            _ => &located.alignment_windows[0].ranges[..2],
        };
        assert_eq!(with.1, empty.len(), "{input}");
        if input == 6 {
            assert_eq!(with.1, 3, "a reverse copy proves its empty windows too");
        }
        proven += with.1;
    }
    assert!(proven >= 4, "{proven} windows proven");
}

/// A short query reuses by copy keys alone: clones stored as cluster members take the result
/// of one aligned contig, and every result equals the search without reuse. The changed clone
/// aligns on its own.
#[test]
fn selective_reuse_parity() {
    let directory = tempfile::tempdir().unwrap();
    let mut random = rng(0x5e1);
    let genome = random_bases(&mut random, 40_000);
    let mut entries: Vec<Vec<Vec<u8>>> = (0..12).map(|_| vec![genome.clone()]).collect();
    let mut inside = genome.clone();
    inside[19_500] = if inside[19_500] == b'A' { b'C' } else { b'A' };
    entries.push(vec![inside]);
    for _ in 0..3 {
        entries.push(vec![reverse_complement(&genome)]);
    }
    let shard = clustered(directory.path(), &entries);
    // One thread claims in turn, so each class is done before its next claim.
    let config = SearchConfig {
        last_stage: SearchStage::Align,
        flank: 8_192,
        ..search_config(1)
    };
    for query in [
        diverged(&mut random, &genome[18_500..20_000], 0.99),
        reverse_complement(&genome[5_000..6_400]),
    ] {
        let selective = Searcher::new(&shard).unwrap().with_selective();
        let (summary, events) = search_with(&selective, &query, false, &config, false);
        let plain = Searcher::new(&shard).unwrap().with_reuse(false);
        let (plain_summary, plain_events) = search_with(&plain, &query, false, &config, false);
        assert_eq!(events, plain_events);
        assert_eq!(without_times(summary), without_times(plain_summary));
        assert_eq!(confirmed(&events), 16);
        let counts = selective.reuse_counts();
        eprintln!("selective claims: {counts:?}");
        assert!(counts.hits >= 12 && counts.leads <= 3, "{counts:?}");
        assert_eq!(counts.busy, 0, "{counts:?}");
    }
}

/// Many distinct inputs with empty results, as a short query claims by copy keys, never hold
/// more than the reuse budget: each kept class charges what its input, reach and result hold.
#[test]
fn empty_results_bounded() {
    use super::reuse::{ClaimKind, ContigInput, CopyInput, ExactReuse, Reused};
    use crate::align::Interval;
    let budget = 64 << 10;
    let reuse = ExactReuse::new(budget);
    let keyed = |cluster: u64| {
        ContigInput::keyed(CopyInput {
            at_start: true,
            spans: std::iter::once(0..100).collect(),
            at_end: vec![false],
            key: crate::index::ExactKey {
                cluster,
                copies: Vec::new(),
            },
        })
    };
    let empty = || Reused {
        base: 0,
        prepare_work: Default::default(),
        reach: Some(Vec::<Interval>::with_capacity(16)),
        prepared_bytes: 0,
        fragments: Vec::new(),
        charges: Vec::new(),
        finish_work: Default::default(),
        needed: 0,
    };
    for cluster in 0..10_000 {
        match reuse.claim(keyed(cluster)).kind {
            ClaimKind::Lead(lead) => lead.fill(empty()),
            ClaimKind::Own => {}
            _ => panic!("distinct inputs share no class"),
        }
        assert!(reuse.held_bytes() <= budget);
    }
    let kept = (0..10_000)
        .filter(|&cluster| matches!(reuse.claim(keyed(cluster)).kind, ClaimKind::Hit(_)))
        .count();
    // The least that a kept class holds: its input, its spans, its result and its reach.
    let least = size_of::<ContigInput>()
        + size_of::<Range<u64>>()
        + size_of::<Reused>()
        + 16 * size_of::<Interval>();
    assert!(
        kept > 0 && kept * least <= budget,
        "{kept} classes of {least} bytes"
    );
}

/// A class that goes with a decided cluster, as it aligned nothing or held a part of a contig,
/// takes the copy keys of other clusters along, so these give every byte back and learn anew.
#[test]
fn shared_keys_forgotten() {
    use super::reuse::{ClaimKind, ContigInput, CopyInput, ExactReuse, Reused};
    use crate::test_support::fragment;
    let copy = |cluster: u64| CopyInput {
        at_start: false,
        spans: std::iter::once(0..4).collect(),
        at_end: vec![false],
        key: crate::index::ExactKey {
            cluster,
            copies: Vec::new(),
        },
    };
    let read = || {
        Some(ContigInput {
            at_start: false,
            spans: std::iter::once(0..4).collect(),
            at_end: vec![false],
            copied: None,
            proven: Vec::new(),
            bases: vec![b"ACGT".to_vec()],
        })
    };
    for fragments in [Vec::new(), vec![fragment(0, &[(0, 4)], "4=")]] {
        let reuse = ExactReuse::new(1 << 20);
        let align = |cluster: u64| {
            let ClaimKind::Lead(mut lead) = reuse.claim_copy(copy(cluster), None, read).kind else {
                panic!("cluster {cluster} leads the class");
            };
            lead.tie(Some(cluster));
            lead.fill(Reused {
                base: 0,
                prepare_work: Default::default(),
                reach: None,
                prepared_bytes: 0,
                fragments: fragments.clone(),
                charges: Vec::new(),
                finish_work: Default::default(),
                needed: 0,
            });
        };
        align(1);
        let shared = reuse.claim_copy(copy(2), None, read);
        assert!(matches!(shared.kind, ClaimKind::Hit(_)));
        assert!(reuse.knows(&copy(1)) && reuse.knows(&copy(2)));
        reuse.forget_cluster(1);
        assert_eq!(reuse.held_bytes(), 0);
        align(2);
        assert!(reuse.knows(&copy(2)));
        let known = reuse.claim_copy(copy(2), None, || panic!("a known key reads no bases"));
        assert!(matches!(known.kind, ClaimKind::Hit(_)));
        reuse.forget_cluster(2);
        assert_eq!(reuse.held_bytes(), 0);
    }
}

/// Clonal entries of one contig that the query aligns to, each between bystander contigs of its
/// own that the flanks reach: the bystanders are proven empty and claim nothing, while the
/// clonal contigs still share their result, and every result equals the search without reuse.
#[test]
fn bystanders_never_claimed() {
    let directory = tempfile::tempdir().unwrap();
    let mut random = rng(0xb75);
    let hit = random_bases(&mut random, 3_000);
    let entries: Vec<Vec<Vec<u8>>> = (0..10)
        .map(|_| {
            let mut contigs: Vec<Vec<u8>> =
                (0..12).map(|_| random_bases(&mut random, 600)).collect();
            contigs.insert(6, hit.clone());
            contigs
        })
        .collect();
    let inputs = write_entries(directory.path(), &entries);
    let mut options = build_options(directory.path(), 2);
    options.parameters.order = EntryOrder::Input;
    let output = directory.path().join("input.jam");
    build_shard(&inputs, &output, &options).unwrap();
    let shard = Shard::open(&output).unwrap();
    let query = diverged(&mut random, &hit[500..2_500], 0.99);
    let (counts, events) = parity(&shard, &query, &config(8_192));
    assert_eq!(confirmed(&events), entries.len(), "{counts:?}");
    // Each entry claims for its clonal contig once, and once more for each time it waited.
    assert!(
        counts.leads + counts.hits + counts.own <= entries.len() as u64,
        "{counts:?}"
    );
    assert!(counts.hits + 1 >= entries.len() as u64, "{counts:?}");
}

/// Members of a cluster that share one change inside their windows copy no reference there, yet
/// a short query claims them by their bases: they share one class, the unchanged clones another,
/// and every result equals the search without reuse.
#[test]
fn shared_changes_reused() {
    let directory = tempfile::tempdir().unwrap();
    let mut random = rng(0x5c4);
    let genome = random_bases(&mut random, 40_000);
    let mut changed = genome.clone();
    changed[19_500] = if changed[19_500] == b'A' { b'C' } else { b'A' };
    let mut entries: Vec<Vec<Vec<u8>>> = (0..10).map(|_| vec![genome.clone()]).collect();
    entries.extend((0..5).map(|_| vec![changed.clone()]));
    let shard = clustered(directory.path(), &entries);
    // One thread claims in turn, so each class is done before its next claim.
    let config = SearchConfig {
        last_stage: SearchStage::Align,
        flank: 8_192,
        ..search_config(1)
    };
    let query = diverged(&mut random, &genome[18_500..20_000], 0.99);
    let searcher = Searcher::new(&shard).unwrap();
    let (summary, events) = search_with(&searcher, &query, false, &config, false);
    let plain = Searcher::new(&shard).unwrap().with_reuse(false);
    let (plain_summary, plain_events) = search_with(&plain, &query, false, &config, false);
    assert_eq!(events, plain_events);
    assert_eq!(without_times(summary), without_times(plain_summary));
    assert_eq!(confirmed(&events), entries.len());
    let counts = searcher.reuse_counts();
    assert!(counts.leads <= 2 && counts.hits >= 13, "{counts:?}");
}

/// Identical windows placed at different bin-aligned positions inside long contigs share one
/// reuse class and shift their fragment coordinates to match the un-reused search exactly.
#[test]
fn shifted_windows_reused() {
    let directory = tempfile::tempdir().unwrap();
    let mut random = rng(0x541f);
    let locus = random_bases(&mut random, 40_960);
    let backbone = random_bases(&mut random, 80_000);
    // Keep the entire flanked bin of `locus[16_384..17_884]` inside `locus` at four distinct
    // 16 KiB-aligned contig offsets while sharing `backbone` so all entries form one cluster.
    let entries: Vec<Vec<Vec<u8>>> = [16_384usize, 32_768, 49_152, 65_536]
        .into_iter()
        .map(|prefix| {
            let mut contig = backbone[..prefix].to_vec();
            contig.extend_from_slice(&locus);
            contig.extend_from_slice(&backbone[prefix..]);
            vec![contig]
        })
        .collect();
    let shard = clustered(directory.path(), &entries);
    let config = SearchConfig {
        last_stage: SearchStage::Align,
        flank: 8_192,
        ..search_config(1)
    };
    let query = diverged(&mut random, &locus[16_384..17_884], 0.99);
    let searcher = Searcher::new(&shard).unwrap();
    let (summary, events) = search_with(&searcher, &query, false, &config, false);
    let plain = Searcher::new(&shard).unwrap().with_reuse(false);
    let (plain_summary, plain_events) = search_with(&plain, &query, false, &config, false);
    assert_eq!(events, plain_events);
    assert_eq!(without_times(summary), without_times(plain_summary));
    assert_eq!(confirmed(&events), entries.len());
    let counts = searcher.reuse_counts();
    assert!(counts.leads == 1 && counts.hits >= 3, "{counts:?}");
}

/// Reused fragments charge their original capacity bytes in `Collected`, matching fresh runs at
/// exact / -1 / +1 byte boundaries in both normal and `keep_within_limits` modes.
#[test]
fn fragment_limit_parity() {
    let directory = tempfile::tempdir().unwrap();
    let mut random = rng(0xf1a9);
    let first = random_bases(&mut random, 1_500);
    let second = random_bases(&mut random, 1_500);
    let query = [first.clone(), second.clone()].concat();
    // Substitutions produce multiple CIGAR edit runs so fresh `runs.capacity() > runs.len()`.
    let mutate = |bases: &[u8], seed: u64| {
        let mut out = bases.to_vec();
        let mut r = rng(seed);
        for pos in (120..out.len() - 120).step_by(200) {
            out[pos] = if out[pos] == b'A' { b'C' } else { b'A' };
        }
        [
            random_bases(&mut r, 2_000),
            out,
            random_bases(&mut r, 2_000),
        ]
        .concat()
    };
    let c0 = mutate(&first, 11);
    let c1 = mutate(&second, 12);
    let entries: Vec<Vec<Vec<u8>>> = (0..6).map(|_| vec![c0.clone(), c1.clone()]).collect();
    let shard = test_shard(directory.path(), &entries);
    // Measure exact fresh fragment bytes on entry 0 via `entry_fragments` (no cloning).
    let defaults = super::AlignStageConfig::default();
    let prepared = super::PreparedQuery::new(&query, false, &defaults).unwrap();
    let packed = shard.packed(0).unwrap();
    let located = super::tests::located(&shard, 0, &query, 8_192);
    let (fresh, _, _) = super::entry_fragments(&super::EntryRequest {
        packed: &packed,
        query: &prepared,
        located: &located,
        config: &defaults,
        rule: &SearchConfig::default().rule,
        workspace: &super::AlignStageWorkspace::default(),
        control: crate::test_support::no_stop(),
    })
    .unwrap();
    let exact: usize = fresh.iter().map(super::fragment_bytes).sum();
    let shrunk: usize = fresh
        .iter()
        .map(|f| super::fragment_bytes(&f.clone()))
        .sum();
    assert!(
        exact > shrunk,
        "expected spare run capacity: exact={exact}, shrunk={shrunk}"
    );
    // Test exact, exact - 1, exact + 1, and mid-capacity boundaries with reuse ON vs OFF.
    for limit in [shrunk, exact - 1, exact, exact + 1] {
        for within in [false, true] {
            let mut cfg = SearchConfig {
                last_stage: SearchStage::Align,
                flank: 8_192,
                ..search_config(1)
            };
            cfg.align.max_fragment_bytes = limit;
            cfg.align.memory_budget = 0;
            cfg.align.keep_within_limits = within;
            let (counts, _) = parity(&shard, &query, &cfg);
            assert!(counts.hits > 0, "limit={limit} within={within} {counts:?}");
        }
    }
}

/// Under `keep_within_limits`, equal-score ties across contigs of a reordered cluster must break
/// in original input contig order (not stored order) before `reorder_contigs`.
#[test]
fn limited_tie_order() {
    use super::{AlignStageConfig, ContigList, collect_ordered, fragment_bytes, reorder_contigs};
    use crate::align::{Alignment, Interval, Strand, parse_cigar};
    use crate::decide::Fragment;
    use crate::search::ContigWindows;

    let make_frag = |contig: u32, score: i32| {
        let aln = Alignment {
            score,
            strand: Strand::Forward,
            query_interval: Interval::new(0, 500).unwrap(),
            contig_interval: Interval::new(0, 500).unwrap(),
            runs: parse_cigar("500=").unwrap(),
        };
        Fragment::place(contig, aln, 500, false).unwrap().clone()
    };
    let one = fragment_bytes(&make_frag(0, 100));
    let windows: Vec<ContigWindows> = (0..3u32)
        .map(|contig| ContigWindows {
            contig,
            ranges: std::iter::once(0..500).collect(),
        })
        .collect();
    let results = |charges: bool| {
        (0..3u32)
            .map(|c| {
                let frag = make_frag(c, 100);
                let list = ContigList {
                    charges: if charges { vec![one] } else { Vec::new() },
                    fragments: vec![frag],
                };
                Some(Ok(list))
            })
            .collect::<Vec<_>>()
    };
    // Room for 1 fragment of 3 equal-score contigs: stored 0 -> input 2, stored 1 -> input 0,
    // stored 2 -> input 1. Stored contig 1 (original input contig 0) must win the tie.
    let mut cfg = AlignStageConfig {
        max_fragment_bytes: one + one / 2,
        keep_within_limits: true,
        ..AlignStageConfig::default()
    };
    let order = [2u32, 0, 1];
    for replayed in [false, true] {
        let (mut kept, limited) =
            collect_ordered(&cfg, &order, &windows, results(replayed), vec![one; 3]).unwrap();
        assert_eq!(kept.len(), 1);
        assert_eq!(kept[0].contig_index, 1, "input contig 0 must win");
        assert!(limited.is_some());
        assert!(reorder_contigs(&order, &mut kept).is_empty());
        // Without reordering (empty input_order), stored contig 0 wins.
        let (plain, _) =
            collect_ordered(&cfg, &[], &windows, results(replayed), vec![one; 3]).unwrap();
        assert_eq!(plain.len(), 1);
        assert_eq!(plain[0].contig_index, 0);
    }
    // Room for 2 of 3 equal-score contigs: input contigs 0 (stored 1) and 1 (stored 2) stay.
    cfg.max_fragment_bytes = (2 * (one + 48)) * 8 / 7 + 16;
    let (mut kept, limited) =
        collect_ordered(&cfg, &order, &windows, results(false), vec![one; 3]).unwrap();
    let stored_ids: Vec<u32> = kept.iter().map(|f| f.contig_index).collect();
    assert_eq!(stored_ids, [1, 2]);
    assert!(limited.is_some());
    // `reorder_contigs` maps kept stored contigs [1, 2] to input ranks [0, 1].
    let map = reorder_contigs(&order, &mut kept);
    assert_eq!(map, [1, 2]);
    let ranks: Vec<u32> = kept.iter().map(|f| f.contig_index).collect();
    assert_eq!(ranks, [0, 1]);
}

/// Multi-window contigs with both empty and hit windows keep per-window empty proofs, cache
/// copied empty spans across cluster members, and match reuse-off results across 4 threads.
#[test]
fn partial_proofs_parity() {
    let directory = tempfile::tempdir().unwrap();
    let mut random = rng(0x9a47);
    let query = random_bases(&mut random, 1_542);
    // One long contig with a query copy near the end and an isolated 21-mer far upstream so the
    // contig gets two windows (one empty, one hit), plus empty bystander contigs beside it.
    let mut entries: Vec<Vec<Vec<u8>>> = Vec::new();
    for cluster in 0..4usize {
        let mut main = random_bases(&mut random, 50_000);
        main[4_000..4_021].copy_from_slice(&query[200..221]);
        main[42_000..42_000 + query.len()].copy_from_slice(&query);
        let mut ancestor = vec![main];
        for _ in 0..8 {
            ancestor.push(random_bases(&mut random, 900));
        }
        for member in 0..10usize {
            let mut contigs = ancestor.clone();
            if member >= 7 {
                let flip = |b: u8| if b == b'A' { b'C' } else { b'A' };
                let pos = 42_500 + cluster * 31;
                contigs[0][pos] = flip(contigs[0][pos]);
            }
            entries.push(contigs);
        }
    }
    let shard = clustered(directory.path(), &entries);
    for threads in [1, 4] {
        let cfg = SearchConfig {
            last_stage: SearchStage::Align,
            ..search_config(threads)
        };
        let default = Searcher::new(&shard).unwrap();
        let (sum_def, ev_def) = search_with(&default, &query, false, &cfg, false);
        let plain = Searcher::new(&shard).unwrap().with_reuse(false);
        let (sum_off, ev_off) = search_with(&plain, &query, false, &cfg, false);
        assert_eq!(ev_def, ev_off, "threads={threads}");
        assert_eq!(without_times(sum_def), without_times(sum_off));
        assert_eq!(confirmed(&ev_def), entries.len());
        let counts = default.reuse_counts();
        assert_eq!(counts.leads, 8, "threads={threads} {counts:?}");
        assert_eq!(counts.own, 0, "threads={threads} {counts:?}");
        assert_eq!(
            counts.hits + counts.busy,
            32,
            "threads={threads} {counts:?}"
        );
        if threads == 1 {
            assert_eq!(counts.busy, 0, "{counts:?}");
            assert_eq!(counts.hits, 32, "{counts:?}");
        } else {
            assert!(counts.hits >= 20, "threads={threads} {counts:?}");
        }
    }
}

/// Shifted clustered draft contigs with forward/reverse single-tile copies, cross-tile copies,
/// unique 1-SNP empty windows, multi-window contigs, and exact/edited hits match reuse-off and
/// proof-off searches exactly while never inserting unique empty windows into reuse classes.
#[test]
fn shifted_cluster_parity() {
    let directory = tempfile::tempdir().unwrap();
    let mut random = rng(0x541f_7e57);
    let plain_q = random_bases(&mut random, 1_542);
    let low_q = [
        plain_q[..700].to_vec(),
        vec![b'A'; 48],
        plain_q[748..].to_vec(),
    ]
    .concat();
    let flip = |b: u8| if b == b'A' { b'C' } else { b'A' };
    // 115-bp decoy mutated every 13 bp: every 25-mer has <= 2 mismatches (guaranteed Stage-2
    // minimizer hit), while every clean run is <= 12 bp (0 15-mer anchors -> empty window).
    let decoy = |src: &[u8], off: usize| {
        let mut s = src[off..off + 115].to_vec();
        for pos in (12..s.len()).step_by(13) {
            s[pos] = flip(s[pos]);
        }
        s
    };
    let mut entries: Vec<Vec<Vec<u8>>> = Vec::new();
    for cluster in 0..4usize {
        // 40 kb contig spans a 32,768-bp tile boundary with decoys near 4,000 and 32,720 and a
        // query copy near 36,000.
        let mut long = random_bases(&mut random, 40_000);
        long[4_000..4_115].copy_from_slice(&decoy(&plain_q, 120));
        long[32_720..32_835].copy_from_slice(&decoy(&low_q, 300));
        long[36_000..36_000 + plain_q.len()].copy_from_slice(&plain_q);
        let mut hit_rc = random_bases(&mut random, 2_600);
        hit_rc[450..450 + low_q.len()].copy_from_slice(&reverse_complement(&low_q));
        let mut ancestor = vec![long, hit_rc];
        for b in 0..10usize {
            let mut by = random_bases(&mut random, 900 + (b * 137) % 500);
            if b % 2 == 0 {
                by[300..415].copy_from_slice(&decoy(&plain_q, 500));
                by[500..615].copy_from_slice(&decoy(&low_q, 900));
            }
            if b == 3 {
                by[200..260].fill(b'T');
            }
            ancestor.push(by);
        }
        for member in 0..12usize {
            let mut contigs = ancestor.clone();
            if member > 0 {
                // Shift long contig start so tile offsets differ per member.
                let trim = (member * 19 + cluster * 7) % 120;
                contigs[0] = contigs[0][trim..].to_vec();
                // Clade-shared 1-SNP edited hit on contig 1.
                if member % 3 == 1 {
                    let at = 900 + cluster * 23;
                    contigs[1][at] = flip(contigs[1][at]);
                }
                for (b, contig) in contigs.iter_mut().enumerate().skip(2) {
                    let shift = (member * 11 + b * 5) % 48;
                    *contig = contig[shift..contig.len() - (shift / 2)].to_vec();
                    match (member + b) % 4 {
                        0 => {
                            // Unique 1-SNP empty bystander: must NOT pollute ExactReuse::classes.
                            let p = 120 + (member * 31 + b * 17) % (contig.len() - 240);
                            contig[p] = flip(contig[p]);
                        }
                        1 => *contig = reverse_complement(contig),
                        _ => {}
                    }
                }
            }
            entries.push(contigs);
        }
    }
    let inputs = write_entries(directory.path(), &entries);
    let mut options = build_options(directory.path(), 2);
    options.parameters.order = EntryOrder::Similarity;
    // Production 16 KiB bins let hit bins spill into adjacent short shifted/edited bystanders.
    options.parameters.bin_bits = 14;
    let output = directory.path().join("shifted.jam");
    build_shard(&inputs, &output, &options).unwrap();
    let shard = Shard::open(&output).unwrap();
    assert!(!shard.manifest().clusters.is_empty());
    for (label, query) in [("plain", &plain_q), ("low", &low_q)] {
        for threads in [1, 4] {
            let cfg = SearchConfig {
                last_stage: SearchStage::Align,
                ..search_config(threads)
            };
            let (with, without) = super::window::with_and_without(|| {
                let def = Searcher::new(&shard).unwrap();
                let (sum, ev) = search_with(&def, query, false, &cfg, false);
                (without_times(sum), ev, def.reuse_counts())
            });
            let plain = Searcher::new(&shard).unwrap().with_reuse(false);
            let (sum_off, ev_off) = search_with(&plain, query, false, &cfg, false);
            assert_eq!(with.1, ev_off, "{label} t={threads} def vs off");
            assert_eq!(with.0, without_times(sum_off), "{label} t={threads} sum");
            assert_eq!(with.1, without.1, "{label} t={threads} proofs on vs off");
            assert_eq!(with.0, without.0, "{label} t={threads} proofs sum");
            assert_eq!(confirmed(&with.1), entries.len(), "{label} t={threads}");
            // Hot-tile `TileAnchors` proves shifted empty windows; reference-coordinate lifting
            // additionally reuses phase-matched shifted contig 0 hits beyond the 40 exact hits.
            let (max_leads, ratio) = if label == "low" { (160, 2) } else { (96, 3) };
            assert!(
                with.2.leads <= max_leads && with.2.leads * ratio < without.2.leads,
                "{label} t={threads} with={:?} without={:?}",
                with.2,
                without.2
            );
            assert!(
                with.2.hits + with.2.busy >= 40,
                "{label} t={threads} {:?}",
                with.2
            );
            if threads == 1 {
                assert!(with.2.hits >= 40, "{label} {:?}", with.2);
                if label == "plain" {
                    assert!(
                        with.2.hits > 40,
                        "expected reference-coordinate lifting on shifted contig 0: {:?}",
                        with.2
                    );
                }
            } else {
                assert!(with.2.hits >= 16, "{label} t={threads} {:?}", with.2);
            }
        }
    }
}

/// Synthetic ATB-like clonal benchmark: 400 entries of 200 contigs in 4 delta clusters with a
/// 1,542-bp query and ~92% empty windows, measuring `-t 1` and `-t 8` wall, CPU, ctxsw and parity.
#[test]
#[ignore = "synthetic clonal ATB benchmark"]
fn clonal_atb_benchmark() {
    let bench_dir = std::path::PathBuf::from("/tmp/jam-n1-tmp/atb_bench_v4");
    std::fs::create_dir_all(&bench_dir).unwrap();
    let shard_path = bench_dir.join("atb_4x100.jam");
    let mut random = rng(0xa7b0);
    let query = random_bases(&mut random, 1_542);
    if !shard_path.exists() {
        let mut entries = Vec::with_capacity(400);
        for cluster_idx in 0..4usize {
            let mut ancestor: Vec<Vec<u8>> = Vec::with_capacity(200);
            for _ in 0..100usize {
                ancestor.push(random_bases(&mut random, 6_000));
            }
            for block in 0..6usize {
                for b in 0..6usize {
                    let len = 600 + ((cluster_idx * 131 + block * 53 + b * 277) % 1_200);
                    ancestor.push(random_bases(&mut random, len));
                }
                let mut hit = random_bases(&mut random, 2_400);
                let copy = match block % 2 {
                    0 => query.clone(),
                    _ => reverse_complement(&query),
                };
                hit[400..400 + query.len()].copy_from_slice(&copy);
                ancestor.push(hit);
                for b in 0..6usize {
                    let len = 600 + ((cluster_idx * 197 + block * 71 + b * 311) % 1_200);
                    ancestor.push(random_bases(&mut random, len));
                }
            }
            while ancestor.len() < 200 {
                let len = 500 + (ancestor.len() * 173) % 1_000;
                ancestor.push(random_bases(&mut random, len));
            }
            let flip = |base: u8| if base == b'A' { b'C' } else { b'A' };
            for member in 0..100usize {
                let mut contigs = ancestor.clone();
                if member > 0 {
                    let clade = member % 4;
                    for (idx, contig) in contigs.iter_mut().enumerate().skip(100) {
                        let roll = (member * 31 + idx * 17 + cluster_idx * 13) % 100;
                        if roll < 25 {
                            let pos = 100 + (clade * 137 + idx * 29) % (contig.len() - 200);
                            contig[pos] = flip(contig[pos]);
                        } else if roll < 40 {
                            let pos = 100 + (member * 97 + idx * 53) % (contig.len() - 200);
                            contig[pos] = flip(contig[pos]);
                        }
                    }
                }
                entries.push(contigs);
            }
        }
        let inputs = write_entries(&bench_dir, &entries);
        let mut options = build_options(&bench_dir, 8);
        options.parameters = crate::index::Parameters {
            order: EntryOrder::Similarity,
            ..Default::default()
        };
        build_shard(&inputs, &shard_path, &options).unwrap();
    }
    let usage = || {
        let mut ru = std::mem::MaybeUninit::<libc::rusage>::zeroed();
        // SAFETY: getrusage writes into the provided rusage struct.
        let ru = unsafe {
            libc::getrusage(libc::RUSAGE_SELF, ru.as_mut_ptr());
            ru.assume_init()
        };
        let sec = |t: libc::timeval| t.tv_sec as f64 + t.tv_usec as f64 / 1_000_000.0;
        (
            sec(ru.ru_utime),
            sec(ru.ru_stime),
            ru.ru_nvcsw,
            ru.ru_nivcsw,
        )
    };
    let run_once = |threads: usize, reuse_on: Option<bool>| {
        let shard = Shard::open(&shard_path).unwrap();
        let searcher = match reuse_on {
            Some(on) => Searcher::new(&shard).unwrap().with_reuse(on),
            None => Searcher::new(&shard).unwrap(),
        };
        let cfg = SearchConfig {
            last_stage: SearchStage::Align,
            ..search_config(threads)
        };
        let before = usage();
        let started = std::time::Instant::now();
        let (summary, events) = search_with(&searcher, &query, false, &cfg, false);
        let wall = started.elapsed().as_secs_f64();
        let after = usage();
        let (user, sys) = (after.0 - before.0, after.1 - before.1);
        let (vcsw, ivcsw) = (after.2 - before.2, after.3 - before.3);
        let counts = searcher.reuse_counts();
        let label = match reuse_on {
            Some(false) => "reuse=OFF",
            Some(true) => "reuse=ALL",
            None => "reuse=DEF",
        };
        eprintln!(
            "ATB-4x100 t={threads} {label}: wall={wall:.3}s user={user:.3}s sys={sys:.3}s \
             vcsw={vcsw} ivcsw={ivcsw} windows={} chains={} alns={} confirmed={} {counts:?}",
            summary.align.counts.windows,
            summary.align.counts.chains,
            summary.align.counts.alignments,
            confirmed(&events),
        );
        (without_times(summary), events)
    };
    let (plain1_sum, plain1_ev) = run_once(1, Some(false));
    let (def1_sum, def1_ev) = run_once(1, None);
    assert_eq!(def1_ev, plain1_ev, "t=1 events parity");
    assert_eq!(def1_sum, plain1_sum, "t=1 summary parity");
    let (plain8_sum, plain8_ev) = run_once(8, Some(false));
    let (def8_sum, def8_ev) = run_once(8, None);
    assert_eq!(def8_ev, plain8_ev, "t=8 events parity");
    assert_eq!(def8_sum, plain8_sum, "t=8 summary parity");
}

/// The anchors that a window has by the copies of its reference are those that a scan of its bases
/// finds, for substitutions close together, indels, foreign bases, both strands and tile edges.
#[test]
fn copied_proofs_exact() {
    use super::window::{CopyProof, WindowBuffers, find_copies, prove_bases, prove_copied};
    use super::{AlignStageConfig, ExactReuse, PreparedQuery};
    let directory = tempfile::tempdir().unwrap();
    let mut random = rng(0xc0_91ed);
    let mut query = random_bases(&mut random, 1_542);
    query[700..748].fill(b'A');
    let mut genome = random_bases(&mut random, 90_000);
    // Pieces of the query below and above the fewest anchors of a chain, some of low complexity.
    for (index, start) in (500..89_000).step_by(1_100).enumerate() {
        let length = 15 + index % 24;
        let from = if index % 7 == 0 {
            705
        } else {
            index * 17 % 1_500
        };
        genome[start..start + length].copy_from_slice(&query[from..from + length]);
    }
    let mut entries = vec![vec![genome.clone()]];
    for member in 0..9usize {
        let mut copy = Vec::new();
        let (mut at, mut close) = (member * 37, 0);
        while at < genome.len() {
            close = if random.random_ratio(1, 400) {
                40
            } else {
                close
            };
            let odds = if close > 0 { 8 } else { 900 };
            close = usize::saturating_sub(close, 1);
            match random.random_range(0..odds * 8) {
                0..8 => copy.push(b"ACGT"[random.random_range(0..4)]),
                8 => at += random.random_range(1..30),
                9 => {
                    let more = random.random_range(1..20);
                    copy.extend(random_bases(&mut random, more));
                }
                10 if close == 0 => copy.extend(random_bases(&mut random, 700)),
                _ => copy.push(genome[at]),
            }
            at += 1;
        }
        entries.push(vec![match member % 2 {
            0 => copy,
            _ => reverse_complement(&copy),
        }]);
    }
    let shard = clustered(directory.path(), &entries);
    let config = AlignStageConfig::default();
    let (mut empty, mut anchored, mut unknown) = (0, 0, 0);
    for query in [query, random_bases(&mut random, 900)] {
        let prepared = PreparedQuery::new(&query, false, &config).unwrap();
        let (reuse, mut buffers) = (ExactReuse::new(64 << 20), WindowBuffers::default());
        for entry in 0..shard.manifest().entries.len() as u32 {
            let packed = shard.packed(entry).unwrap();
            let bases = packed.contig_range(0).unwrap().end;
            for _ in 0..400 {
                let start = random.random_range(0..bases - 20);
                let end = (start + random.random_range(1..9_000)).min(bases);
                let range = start..end;
                let Some((cluster, key)) = find_copies(&packed, 0, &range, &mut buffers) else {
                    continue;
                };
                assert_eq!(key, packed.exact_key(0, std::slice::from_ref(&range)));
                let (query, reads) = (&prepared, &mut buffers);
                let found =
                    prove_copied(cluster, &packed, 0, &range, query, &config, &reuse, reads);
                let mut read = Vec::new();
                packed.read(0, range.clone(), &mut read).unwrap();
                let scanned = prove_bases(&read, &prepared, &config);
                match found {
                    CopyProof::Empty(anchors) => {
                        assert_eq!(scanned, Some(anchors), "{entry} {range:?}");
                        empty += 1;
                    }
                    CopyProof::Anchored => {
                        assert_eq!(scanned, None, "{entry} {range:?}");
                        anchored += 1;
                    }
                    CopyProof::Unknown => unknown += 1,
                }
            }
        }
    }
    eprintln!("{empty} empty, {anchored} anchored, {unknown} unknown");
    assert!(
        empty > 1_000 && anchored > 1_000,
        "{empty} {anchored} {unknown}"
    );
}

/// Cold reverse-strand and cross-tile exact copies prove empty directly from `Rep(t)` without
/// claiming reuse classes, matching reuse-off and proof-off searches on plain and low queries.
#[test]
fn oriented_copy_parity() {
    let directory = tempfile::tempdir().unwrap();
    let mut random = rng(0x01e4_c097);
    let plain_q = random_bases(&mut random, 1_542);
    let low_q = [
        plain_q[..650].to_vec(),
        vec![b'A'; 48],
        plain_q[698..].to_vec(),
    ]
    .concat();
    let flip = |b: u8| if b == b'A' { b'C' } else { b'A' };
    // Decoy mutated every 13 bp triggers Stage-2 bins while staying 0-anchor empty in Stage 3.
    let decoy = |src: &[u8], off: usize| {
        let mut s = src[off..off + 115].to_vec();
        for pos in (12..s.len()).step_by(13) {
            s[pos] = flip(s[pos]);
        }
        s
    };
    let mut entries = Vec::new();
    for cluster in 0..2usize {
        // 40 kb contig crosses a 32,768-bp tile boundary with decoys on both sides and a hit.
        let mut cross = random_bases(&mut random, 40_000);
        cross[32_710..32_825].copy_from_slice(&decoy(&plain_q, 100));
        cross[36_000..36_000 + plain_q.len()].copy_from_slice(&plain_q);
        let mut hit_rc = random_bases(&mut random, 2_400);
        hit_rc[400..400 + low_q.len()].copy_from_slice(&reverse_complement(&low_q));
        let mut rev_by = random_bases(&mut random, 1_400);
        rev_by[200..315].copy_from_slice(&decoy(&plain_q, 400));
        rev_by[600..715].copy_from_slice(&decoy(&low_q, 800));
        let ancestor = vec![cross, hit_rc, rev_by];
        // Only 3 members per cluster: stays strictly below `TILE_HOT_THRESHOLD = 4`, so every
        // shifted reverse and cross-tile exact copy exercises direct `prove_copy_packed`.
        for member in 0..3usize {
            let mut contigs = ancestor.clone();
            if member > 0 {
                let trim = member * 17 + cluster * 5;
                contigs[0] = contigs[0][trim..].to_vec();
                contigs[2] = reverse_complement(&contigs[2][trim..contigs[2].len() - trim / 2]);
            }
            entries.push(contigs);
        }
    }
    let inputs = write_entries(directory.path(), &entries);
    let mut options = build_options(directory.path(), 2);
    options.parameters.order = EntryOrder::Similarity;
    options.parameters.bin_bits = 14;
    let output = directory.path().join("oriented.jam");
    build_shard(&inputs, &output, &options).unwrap();
    let shard = Shard::open(&output).unwrap();
    assert!(!shard.manifest().clusters.is_empty());
    for (label, query) in [("plain", &plain_q), ("low", &low_q)] {
        for threads in [1, 4] {
            let cfg = SearchConfig {
                last_stage: SearchStage::Align,
                ..search_config(threads)
            };
            let (with, without) = super::window::with_and_without(|| {
                let def = Searcher::new(&shard).unwrap();
                let (sum, ev) = search_with(&def, query, false, &cfg, false);
                (without_times(sum), ev, def.reuse_counts())
            });
            let plain = Searcher::new(&shard).unwrap().with_reuse(false);
            let (sum_off, ev_off) = search_with(&plain, query, false, &cfg, false);
            assert_eq!(with.1, ev_off, "{label} t={threads} def vs off");
            assert_eq!(with.0, without_times(sum_off), "{label} t={threads} sum");
            assert_eq!(with.1, without.1, "{label} t={threads} proofs on vs off");
            assert_eq!(with.0, without.0, "{label} t={threads} proofs sum");
            assert_eq!(confirmed(&with.1), entries.len(), "{label} t={threads}");
            // Cold reverse bystanders prove empty directly without ever entering `classes`.
            assert!(
                with.2.leads < without.2.leads,
                "{label} t={threads} with={:?} without={:?}",
                with.2,
                without.2
            );
        }
    }
}

/// ATB-like clonal draft benchmark: 300 bacterial drafts in 3 delta clusters (~250 kb each,
/// ~70 false-positive bystander windows + 5 conserved 1,542-bp rRNA copies with 0-3 SNPs, half
/// reverse-complemented and shifted), comparing `align_shared_entry` vs `align_packed_entry`.
#[test]
#[ignore = "ATB-like clonal draft benchmark"]
fn atb_oriented_benchmark() {
    let directory = tempfile::tempdir().unwrap();
    let shard_path = directory.path().join("atb_3x100.jam");
    let mut random = rng(0xa7b2);
    let query = random_bases(&mut random, 1_542);
    let flip = |base: u8| if base == b'A' { b'C' } else { b'A' };
    let mut entries = Vec::with_capacity(300);
    for cluster_idx in 0..3usize {
        let mut ancestor: Vec<Vec<u8>> = Vec::with_capacity(210);
        for _ in 0..80usize {
            ancestor.push(random_bases(&mut random, 2_000));
        }
        for block in 0..5usize {
            for b in 0..7usize {
                let len = 500 + ((cluster_idx * 131 + block * 53 + b * 277) % 800);
                ancestor.push(random_bases(&mut random, len));
            }
            let mut hit = random_bases(&mut random, 2_200);
            let copy = if block % 2 == 0 {
                query.clone()
            } else {
                reverse_complement(&query)
            };
            hit[320..320 + query.len()].copy_from_slice(&copy);
            ancestor.push(hit);
            for b in 0..7usize {
                let len = 500 + ((cluster_idx * 197 + block * 71 + b * 311) % 800);
                ancestor.push(random_bases(&mut random, len));
            }
        }
        while ancestor.len() < 210 {
            let len = 500 + (ancestor.len() * 173) % 900;
            ancestor.push(random_bases(&mut random, len));
        }
        for member in 0..100usize {
            let mut contigs = ancestor.clone();
            if member > 0 {
                let clade = member % 4;
                for (idx, contig) in contigs.iter_mut().enumerate().skip(80) {
                    let is_hit = idx < 155 && (idx - 80) % 15 == 7;
                    let roll = (member * 31 + idx * 17 + cluster_idx * 13) % 100;
                    if is_hit {
                        if roll < 30 {
                            let snps = 1 + (roll % 3);
                            for s in 0..snps {
                                let pos = 400 + (clade * 137 + s * 311 + idx * 29) % 1_200;
                                contig[pos] = flip(contig[pos]);
                            }
                        }
                    } else if roll < 25 {
                        let pos = 80 + (clade * 137 + idx * 29) % (contig.len() - 160);
                        contig[pos] = flip(contig[pos]);
                    } else if roll < 40 {
                        let pos = 80 + (member * 97 + idx * 53) % (contig.len() - 160);
                        contig[pos] = flip(contig[pos]);
                    }
                    if !is_hit && (member + idx) % 3 == 0 && contig.len() > 240 {
                        let trim = (member * 7 + idx * 3) % 32;
                        *contig = contig[trim..contig.len() - trim / 2].to_vec();
                    }
                    if (member + idx) % 2 == 1 {
                        *contig = reverse_complement(contig);
                    }
                }
            }
            entries.push(contigs);
        }
    }
    let inputs = write_entries(directory.path(), &entries);
    let mut options = build_options(directory.path(), 8);
    options.parameters = crate::index::Parameters {
        order: EntryOrder::Similarity,
        ..Default::default()
    };
    build_shard(&inputs, &shard_path, &options).unwrap();
    let run_once = |threads: usize, reuse_on: Option<bool>| {
        let shard = Shard::open(&shard_path).unwrap();
        let searcher = match reuse_on {
            Some(on) => Searcher::new(&shard).unwrap().with_reuse(on),
            None => Searcher::new(&shard).unwrap(),
        };
        let cfg = SearchConfig {
            last_stage: SearchStage::Align,
            ..search_config(threads)
        };
        let started = std::time::Instant::now();
        let (summary, events) = search_with(&searcher, &query, false, &cfg, false);
        let wall = started.elapsed().as_secs_f64();
        let counts = searcher.reuse_counts();
        let label = match reuse_on {
            Some(false) => "reuse=OFF",
            Some(true) => "reuse=ALL",
            None => "reuse=DEF",
        };
        eprintln!(
            "ATB-3x100 t={threads} {label}: wall={wall:.3}s align_cpu={:.3}s windows={} \
             chains={} alns={} confirmed={} {counts:?}",
            summary.align.seconds,
            summary.align.counts.windows,
            summary.align.counts.chains,
            summary.align.counts.alignments,
            confirmed(&events),
        );
        (without_times(summary), events)
    };
    let (plain1_sum, plain1_ev) = run_once(1, Some(false));
    let (def1_sum, def1_ev) = run_once(1, None);
    assert_eq!(def1_ev, plain1_ev, "t=1 events parity");
    assert_eq!(def1_sum, plain1_sum, "t=1 summary parity");
    let (plain8_sum, plain8_ev) = run_once(8, Some(false));
    let (def8_sum, def8_ev) = run_once(8, None);
    assert_eq!(def8_ev, plain8_ev, "t=8 events parity");
    assert_eq!(def8_sum, plain8_sum, "t=8 summary parity");
}

/// Exhaustive adversarial parity test for 4-phase reference-coordinate fragment lifting:
/// shifted contig breaks across tile boundaries, clipped edges, near-edge anchors, reverse-strand
/// unequal lengths, all 4 stride phases, low-complexity hits & diff traps, and exact vs SNP hits.
#[test]
fn lifting_adversarial_parity() {
    let directory = tempfile::tempdir().unwrap();
    let mut random = rng(0x11f7_ad7e);
    let exact_q = random_bases(&mut random, 1_400);
    let low_q = [
        exact_q[..600].to_vec(),
        vec![b'A'; 48],
        exact_q[648..].to_vec(),
    ]
    .concat();
    let snp_q = diverged(&mut random, &exact_q, 0.992);
    // 72 KiB ancestor spanning 3 x 32 KiB tiles: exact_q straddles the 32 KiB seam, with a stray
    // query anchor at 8_300 and a 19-A low-complexity trap at 57_460 (<21-bp seed, >=15-bp low).
    let mut ancestor = random_bases(&mut random, 72_000);
    ancestor[8_300..8_320].copy_from_slice(&exact_q[100..120]);
    ancestor[32_100..32_100 + exact_q.len()].copy_from_slice(&exact_q);
    ancestor[57_460..57_479].fill(b'A');
    let mut entries: Vec<Vec<Vec<u8>>> = Vec::new();
    // Leader + 16 shifted members exercising all 4 stride phases, unequal right trims, reverse
    // strand, clipped edges (M = 0 exact vs non-exact), near-edge anchors, and diff traps.
    entries.push(vec![ancestor.clone()]);
    for phase in 0..4usize {
        for copy in 0..4usize {
            let l_trim = 40 + copy * 64 + phase;
            let r_trim = 20 + copy * 52 + ((phase * 3) % 17);
            let mut slice = ancestor[l_trim..ancestor.len() - r_trim].to_vec();
            if copy >= 2 {
                slice = reverse_complement(&slice);
            }
            entries.push(vec![slice]);
        }
    }
    // Clipped right at hit boundary (`M = 0` lifts for exact_q, must reject for snp_q).
    entries.push(vec![ancestor[32_100..32_100 + exact_q.len()].to_vec()]);
    entries.push(vec![reverse_complement(
        &ancestor[32_100..32_100 + exact_q.len()],
    )]);
    // Diff-trap slices straddling 8_300 (anchor diff) and 57_400 (low-complexity diff).
    entries.push(vec![ancestor[200..66_000].to_vec()]);
    entries.push(vec![ancestor[204..66_100].to_vec()]);
    entries.push(vec![reverse_complement(&ancestor[200..66_000])]);
    entries.push(vec![reverse_complement(&ancestor[204..66_100])]);
    let inputs = write_entries(directory.path(), &entries);
    let mut options = build_options(directory.path(), 2);
    options.parameters.order = EntryOrder::Similarity;
    options.parameters.bin_bits = 14;
    let output = directory.path().join("lift.jam");
    build_shard(&inputs, &output, &options).unwrap();
    let shard = Shard::open(&output).unwrap();
    assert!(!shard.manifest().clusters.is_empty());
    for (label, query) in [("exact", &exact_q), ("snp", &snp_q), ("low", &low_q)] {
        for flank in [8_192u64, 4_096] {
            for threads in [1, 4] {
                let cfg = SearchConfig {
                    last_stage: SearchStage::Align,
                    flank,
                    ..search_config(threads)
                };
                let (with, without) = super::window::with_and_without(|| {
                    let def = Searcher::new(&shard).unwrap();
                    let (sum, ev) = search_with(&def, query, false, &cfg, false);
                    (without_times(sum), ev, def.reuse_counts())
                });
                let plain = Searcher::new(&shard).unwrap().with_reuse(false);
                let (sum_off, ev_off) = search_with(&plain, query, false, &cfg, false);
                assert_eq!(with.1, ev_off, "{label} f={flank} t={threads} vs off");
                assert_eq!(with.0, without_times(sum_off), "{label} f={flank} sum");
                assert_eq!(with.1, without.1, "{label} f={flank} t={threads} proofs");
                assert_eq!(with.0, without.0, "{label} f={flank} t={threads} psum");
                assert_eq!(confirmed(&with.1), entries.len(), "{label} f={flank}");
                if threads == 1 && flank == 8_192 {
                    assert!(
                        with.2.hits >= 6,
                        "expected reference-coordinate lifting hits for {label}: {:?}",
                        with.2
                    );
                }
            }
        }
    }
}
