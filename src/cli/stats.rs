//! `jam stats`: what a shard holds.
// Copyright (c) 2023-2026 Sebastian Beyvers
// SPDX-License-Identifier: MIT

use super::CliError;
use super::storage::ShardStorage;
use crate::index::{Parameters, Shard, ShardOptions, ShardStats};
use clap::Args;
use serde::Serialize;
use std::path::PathBuf;

/// The options of `jam stats`.
#[derive(Debug, Args)]
pub struct StatsArgs {
    /// The shard: NAME.jam or s3://bucket/prefix/NAME.jam
    shard: PathBuf,
    /// Print JSON instead of a short table
    #[arg(long)]
    json: bool,
}

/// The parameters and the counts of a shard, as one JSON object.
#[derive(Serialize)]
struct StatsRecord {
    parameters: Parameters,
    #[serde(flatten)]
    stats: ShardStats,
}

/// Prints the stats of the shard.
pub fn run(args: &StatsArgs) -> Result<(), CliError> {
    let storage = ShardStorage::new()?;
    let location = storage.location(&args.shard)?;
    let options = ShardOptions::default();
    let shard = Shard::open_with(&location, &options).map_err(|source| CliError::Shard {
        path: args.shard.clone(),
        source,
    })?;
    let record = StatsRecord {
        parameters: shard.manifest().parameters,
        stats: shard.stats(),
    };
    if args.json {
        println!("{}", serde_json::to_string(&record)?);
    } else {
        print!("{}", table(&record));
    }
    Ok(())
}

fn table(record: &StatsRecord) -> String {
    let parameters = &record.parameters;
    let rows = [
        ("k", parameters.scheme.k.to_string()),
        ("minimizer window", parameters.scheme.w.to_string()),
        ("gate ranks", parameters.scheme.gate_ranks.to_string()),
        ("key kind", parameters.key_kind.to_string()),
        ("filter kind", parameters.filter_kind.to_string()),
        ("filter bits", parameters.filter_bits.to_string()),
        ("bin bases", (1u64 << parameters.bin_bits).to_string()),
        ("entries", record.stats.entries.to_string()),
        ("contigs", record.stats.contigs.to_string()),
        ("bases", record.stats.bases.to_string()),
        ("seeds", record.stats.seeds.to_string()),
        ("main seeds", record.stats.main_seeds.to_string()),
        ("overflow seeds", record.stats.overflow_seeds.to_string()),
        ("color sets", record.stats.color_sets.to_string()),
        ("seed locations", record.stats.seed_locations.to_string()),
        ("sketch bytes", record.stats.sketch_bytes.to_string()),
        ("locator bytes", record.stats.locator_bytes.to_string()),
        ("posting bytes", record.stats.posting_bytes.to_string()),
        ("packed bytes", record.stats.packed_bytes.to_string()),
        ("clusters", record.stats.clusters.to_string()),
        (
            "clustered entries",
            record.stats.clustered_entries.to_string(),
        ),
        ("slot packs", record.stats.slot_packs.to_string()),
        ("mixed entries", record.stats.mixed_entries.to_string()),
        ("delta bytes", record.stats.delta_bytes.to_string()),
        ("table RAM bytes", record.stats.table_bytes.to_string()),
        ("filter RAM bytes", record.stats.filter_bytes.to_string()),
    ];
    rows.iter()
        .map(|(name, value)| format!("{name:<18}{value}\n"))
        .collect()
}
