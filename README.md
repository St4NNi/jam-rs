<!-- What jam-rs does and how to use its commands. -->
<!-- Copyright (c) 2023-2026 Sebastian Beyvers -->
<!-- SPDX-License-Identifier: MIT -->

<div align="center">
  <br>
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="logo/stacked-dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="logo/stacked-light.svg">
    <img alt="jam-rs" src="logo/stacked-light.svg" width="200">
  </picture>
  <br><br>
  <p>
    <a href="https://crates.io/crates/jam-rs"><img src="https://img.shields.io/crates/v/jam-rs?style=flat-square&amp;logo=rust&amp;logoColor=F8FAFC&amp;label=crates.io&amp;labelColor=1E293B&amp;color=FF7A1A" alt="Crates.io"></a>
    <a href="https://github.com/St4NNi/jam-rs/actions/workflows/push.yaml"><img src="https://img.shields.io/github/actions/workflow/status/St4NNi/jam-rs/push.yaml?branch=main&amp;style=flat-square&amp;logo=githubactions&amp;logoColor=F8FAFC&amp;label=CI&amp;labelColor=1E293B" alt="CI"></a>
    <a href="https://codecov.io/gh/St4NNi/jam-rs"><img src="https://img.shields.io/codecov/c/github/St4NNi/jam-rs/main?style=flat-square&amp;logo=codecov&amp;logoColor=F8FAFC&amp;label=coverage&amp;labelColor=1E293B" alt="Codecov"></a>
    <a href="https://docs.rs/jam-rs"><img src="https://img.shields.io/docsrs/jam-rs?style=flat-square&amp;logo=docsdotrs&amp;logoColor=F8FAFC&amp;label=docs.rs&amp;labelColor=1E293B" alt="Docs.rs"></a>
    <a href="LICENSE"><img src="https://img.shields.io/badge/license-MIT-FF7A1A?style=flat-square&amp;labelColor=1E293B" alt="License: MIT"></a>
  </p>
  <br>
</div>

**jam-rs** (*just another minimizer*) finds and aligns query sequences (plasmids, genes, contigs; roughly 1 kb to a few Mb) across hundreds of thousands of genome and metagenome assemblies, returning full base-level alignments with CIGAR strings and coverage/identity decisions.

Earlier versions of `jam` stood for "just another minhasher", because they focused on fast MinHash sketching. Since most real workflows needed base-level alignment right after sketching, `jam` moved to window-sampled seeds: open-closed mod-minimizers that order each window of k-mers by the ranks of their 7-mers, with a rank gate (1,024 of the 8,192 ranks by default) that puts most seeds in a main tier that most query k-mers skip. Like minimizers (essentially MinHash applied over a rolling fixed-size window), they let `--level sketch` and `--level locate` still work as accurate MinHash alternatives while anchoring full alignment directly.

It also runs the reverse workflow (`jam screen`) to stream assemblies past an indexed catalog of small sequences, reads indexes straight from S3 byte ranges, and serves sharded indexes across clusters over [iroh](https://www.iroh.computer).

[Architecture & Algorithms](ARCHITECTURE.md) | [Benchmarks](BENCHMARKS.md) | [Distributed Servers](#distributed-search-servers) | [Commands](#commands)

## Install

jam-rs is written in Rust (edition 2024) and needs a recent stable toolchain ([rustup](https://rustup.rs)):

```sh
cargo build --release --locked
```

This puts the binary at `target/release/jam`. Run `jam --help` or `jam <command> --help` for full usage.

The block cache uses a patched copy of `foyer` pulled from GitHub (`[patch.crates-io]` in `Cargo.toml`), so the first build needs network access. For offline builds, run `cargo vendor` on a connected machine and then build with `cargo build --release --locked --offline`. The included `Dockerfile` builds the same binary into a small container image.

## Quick start

Search query sequences against a collection of assemblies (one entry per FASTA file, plain or compressed):

```sh
jam index build -o assemblies -t 8 assemblies/*.fa.gz
jam search assemblies.jam plasmid.fa > hits.jsonl
```

Or flip the workflow around to screen streamed assemblies against an index of small sequences such as plasmids or AMR genes (one entry per FASTA record):

```sh
jam index build --singleton --filter -o plasmids plasmids.fa
jam screen plasmids.jam --assemblies assemblies.txt -c 0.8 -o screen.jsonl
```

### Which workflow should I use?

| Goal | Command | Typical use case |
| --- | --- | --- |
| Search a few queries against many assemblies | `jam search` | Batch lookups of genes, plasmids, or contigs in local or S3 shards. |
| Interactive low-latency searches over a shared collection | `jam serve` + `jam search --server` | Web backends, shared lab services, or multi-terabyte collections spread across nodes. |
| Screen thousands of assemblies against a catalog of small targets | `jam screen` (+ `jam hit-table`) | Plasmid, AMR, or marker detection across large metagenome collections. |
| Merge batch builds or split an index for parallel serving | `jam index reshard` | Rebalancing hundreds of batch `.jam` files into balanced local or `s3://` shards. |

## Working with S3

Any shard path in `jam search`, `jam serve`, `jam stats`, `jam index reshard`, `jam index warm`, or `jam index copy` can be an `s3://bucket/prefix/NAME.jam` URL. jam-rs never sends `HEAD` requests (which some institutional S3 gateways reject with `403`) and locks every object to its ETag via `If-Match`. Bucket starts live inside pages. By default, sketch and color pages are 4 KiB and locator pages are 16 KiB. Opening an S3 shard loads the manifest, 8-byte bucket page rows, page CRCs and the overflow Bloom filter into memory.

Configure credentials and custom endpoints through standard environment variables:

```sh
export AWS_ACCESS_KEY_ID="..."
export AWS_SECRET_ACCESS_KEY="..."
export AWS_REGION="us-east-1"
export AWS_ENDPOINT_URL="https://s3.example.org" # omit for AWS S3
```

Common S3 tasks:

```sh
# 1. Merge many S3 batch builds directly into an S3 shard (zero local temp files)
JAM_S3_UPLOAD_CONCURRENCY=16 \
  jam index reshard --shards 1 -o s3://bucket/shards/s00 -t 16 \
  s3://bucket/batches/b0000/b0000.jam s3://bucket/batches/b0001/b0001.jam

# 2. Optional: warm small index parts locally for fast repeat searches
jam index warm s3://bucket/shards/s00/shard-0000.jam --cache /data/cache --disk 100GiB

# 3. Search multiple S3 shards in one command (colliding file stems auto-prefix parent dirs)
jam search --cache /data/cache \
  s3://bucket/shards/s00/shard-0000.jam \
  s3://bucket/shards/s01/shard-0000.jam \
  plasmid.fa > hits.jsonl
```

When many shards share the same filename (such as `s00/shard-0000.jam` and `s01/shard-0000.jam`), `jam search` automatically includes the shortest parent path needed to keep record names distinct (`s00/shard-0000`, `s01/shard-0000`). If you run many concurrent `jam search` jobs against a shared S3 gateway, lower `--s3-requests` (default `256`) so pods do not saturate the proxy.

## Overview

Each indexed unit is called an *entry*: one FASTA file by default, or one FASTA record with `--singleton`. `jam search` calls indexed entries *assemblies*; `jam screen` calls indexed sequences *entries* and the streamed input files *assemblies*.

A `jam search` runs as a three-stage funnel, reading more data at each stage and only working on assemblies that survived the previous cut:

```text
Query FASTA --> [ 1. Sketch ] --> [ 2. Locate ] --> [ 3. Align & Decide ] --> Matches
                k-mer/neighbor    16 kb bin hits,    15-mer anchors + chains,
                lookups, pruning  merged windows     WFA / banded DP, mosaic
                                                     coverage & identity
```

Use `--level sketch` (fast containment estimates, similar to `sourmash search --containment`), `--level locate` (candidate contig windows), or `--level align` (default: full alignments and coverage/identity decisions).

**Seeds and `--max-miss`.** Mutations can disrupt seeds and cause a search to miss a true match. jam-rs uses `--max-miss` (default `0.001`) to choose which query k-mers and mismatch or indel neighbors to look up. It also uses the target to limit pruning.

The model assumes one continuous match without indels and independent substitutions at rate `1 - identity`. Repeats, indels and clustered changes can increase the miss rate. With `--max-miss 0.001`, `-c 0.5` and the default assembly index (`k = 25, w = 90`), the planner meets the bound from 1,139 bases at 95% identity, 2,963 at 90%, 21,887 at 85% and 75,923 at 80%. When it cannot prove the bound, it plans lookups by the expected number of seed hits.

For the full technical story (why seeds split into main and overflow tiers, alignment and DUST masking internals, `.jam`/`.jamseq`/`.jamfilter` file formats, S3 caching, streaming resharding, and literature credits), see [ARCHITECTURE.md](ARCHITECTURE.md).

## Distributed search servers

Running `jam search` directly from the CLI works well for batch jobs, but each invocation has to open the shard and warm its caches. For interactive queries (web backends, lab services, or shared multi-terabyte collections), run `jam serve` instead.

A search server keeps one shard open in memory/disk cache and answers remote `jam search --server` queries over QUIC using [iroh](https://www.iroh.computer) (authenticated by an Ed25519 key pair in `--key`). When the index does not fit comfortably on one machine, split it into shards and spread it across servers:

```sh
# 1. Split an index (or merge many batch builds) into balanced shards
jam index reshard -o shards --shards 3 raw/*.jam

# 2. On worker machines, warm (optional for S3) and start one server per shard.
#    Each prints its NODE_ID@ADDRESS on stdout.
jam serve shards/shard-0001.jam --key peer1.key --bind 0.0.0.0:4100
jam serve shards/shard-0002.jam --key peer2.key --bind 0.0.0.0:4100

# 3. On the coordinator machine, serve shard-0000 and wire in the peers
jam serve shards/shard-0000.jam --key coord.key --bind 0.0.0.0:4100 \
  --peer PEER1_ID@host1:4100 \
  --peer PEER2_ID@host2:4100

# 4. Clients talk only to the coordinator; all search flags and outputs are identical
jam search --server COORD_ID@coord-host:4100 plasmid.fa
```

Under the hood, a coordinator does more than simple fan-out:

- **Streaming merge and fault isolation**: Searches run concurrently on the coordinator's shard and all peers, streaming matches back as they arrive with backpressure. If a peer fails or times out, only its shard reports an error.
- **Cluster-wide Stage-3 work stealing**: If a query has heavy alignment work in one shard while other peers finish early, idle peers automatically steal Stage-3 alignment tasks from the busy shard through the coordinator.
- With `--searches >= 2`, the server reserves one slot for queries up to `250 kb`. **Fast-lane isolation** also requires at least four worker threads so the server can give these queries a dedicated thread pool.
- **Automatic S3 refresh**: Serving directly from `s3://` automatically reopens a shard when its object is updated on S3 (ETag change).

See [ARCHITECTURE.md](ARCHITECTURE.md#distributed-search-servers-jam-serve) for protocol details.

## Benchmarks at a glance

Measured on **8 physical cores and a 16 GiB cgroup** (cold cache, common segment-rule CIGAR scorer at half-query coverage; recorded on earlier 0.11 minimizer RC builds prior to the unified open-closed mod-minimizer and in-page bucket-table overhaul, with per-table revisions in [BENCHMARKS.md](BENCHMARKS.md); full tables will be refreshed on the rebuilt shards):

| Collection | Workload | jam-rs 0.11 | Comparator | Notes |
| --- | --- | ---: | ---: | --- |
| 1,000 SPIRE metagenomes (242 Gbp, Ceph) | `SecY` / `CP115019.1` (`-i 0.95`) | **3.8 s / 1.6 s** (<= 0.6 GiB RSS) | LexicMap 86.0 s / 449.0 s; megablast 334.5 s / 396.7 s; minimap2 2,872 s / 2,821 s | Identical 28 and 2 pairs at 0.95; index 87.4 GB vs. 257.7 GB (LexicMap) |
| GTDB (401,883 genomes, Ceph) | Index build (48 threads) | **34 min 56 s** (499.7 GB) | LexicMap 10 h 21 min (970.8 GB) | **17.8x faster** build, **1.94x smaller** index |
| GTDB (401,883 genomes, Ceph) | `SecY` / `Plasmid` / `16S` (`-i 0.95`) | **9.6 s / 52.0 s / 115.3 s** | LexicMap defaults 238.2 s / 859.0 s / 849.7 s | **7.4x to 24.8x faster**; matches LexicMap defaults within 0.03% at 0.95 |
| AllTheBacteria (2.76 M assemblies, 3.67 TB on S3) | `SecY` (`-i 0.95`, 12,083 hits) | **208.5 s** cold / **30.4 s** warm | Published LexicMap S3: 750 s (48 vCPU AWS, cross-machine) | Zero local pins on cold S3; 11.1 GiB peak RSS |
| `jam serve` over S3 (`n1000`, warm pins) | 300 plasmid queries (5 to 300 kb) | **0.29 to 1.12 s** median | p90 <= 2.53 s, max 5.73 s | Packed sequences stay on S3; includes client startup |

Full tables (including GTDB 1,033-gene AMR batch, independent `blastn` discordance validation, 48-core controls, and short-read limitations) are in [BENCHMARKS.md](BENCHMARKS.md).

## Commands

| Command | Purpose |
| --- | --- |
| `jam index build` | Build `NAME.jam` and `.jamseq` (plus optional `.jamfilter`) from FASTA files. |
| `jam index partition` | Plan metadata-free balanced shards that group similar inputs together before building. |
| `jam index reshard` | Merge and rebalance shards into a local directory or `s3://` prefix. |
| `jam index warm` | Pin index sections into a local cache directory for S3 searches or servers. |
| `jam index copy` | Copy an index and its sequence files between local storage and S3. |
| `jam index filter` | Build `NAME.jamfilter` for an existing local singleton index. |
| `jam stats` | Show parameters, entry/seed counts, and section byte sizes. |
| `jam search` | Search and align query FASTA records against shards or a server. |
| `jam serve` | Serve a shard over iroh, optionally coordinating peer servers. |
| `jam screen` | Stream assemblies past a singleton index of small sequences. |
| `jam hit-table` | External-merge screen outputs into seekable binary alignments and PostgreSQL `COPY BINARY` files. |

> **Size syntax:** `--memory` and `--disk` accept bytes or case-insensitive units: decimal `K`/`KB`..`E`/`EB` (powers of 1000) and binary `Ki`/`KiB`..`Ei`/`EiB` (powers of 1024), such as `16GiB` or `200 GB`.

### jam index build

```sh
jam index build -o NAME [OPTIONS] FASTA...
```

Builds `NAME.jam` and `NAME.jamseq` (neither file may already exist).

- `-o, --output NAME`: base path of the index to create.
- `-l, --list FILE`: text file with one FASTA path per line (in addition to positional paths).
- `--singleton`: index each FASTA record as its own entry instead of each file (defaults to `-k 21 -w 8`).
- `--filter` (requires `--singleton`): also write `NAME.jamfilter` for `jam screen` (warns above `8 GiB`).
- `-t, --threads N`: worker threads (default: all cores).
- `-k, --k K`: k-mer length, 9 to 32 (default: `25`, or `21` with `--singleton`).
- `-w, --window W`: k-mers per window (default: `90`, or `8` with `--singleton`). Seeds are open-closed mod-minimizers by 7-mer ranks; the anchor of `k` bases (`k <= w`) or `7 + (k - 7) mod w` bases (`k > w`) must be odd and at least 9.
- `--gate-ranks N` sets the number of ranks in the main tier from 1 to 8192. The default is `1024` when `k <= w`. With `k > w`, the gate is disabled and this option is unavailable.
- `--bin-bits B`: bases per seed bin as a power of two, 4 to 20 (default: `14`, bins of 16 kb). Smaller bins such as `12` store more seed locations but narrow the windows that stage 3 aligns, which helps fragmented metagenome assemblies.
- `--page-bits B` sets the sketch and color page size to 2^B bytes. The range is 6 to 16 and the default is 12.
- `--locator-page-bits B` sets the locator page size to 2^B bytes. The range is 6 to 16 and the default is 14. Resharding preserves both page sizes and requires matching values across inputs.
- `--sketch-only`: write only the sketch part and no `.jamseq` (supports `--level sketch` only; ignores `--chunks`).
- `--chunks N`: split packed sequences into `NAME.1.jamseq`..`NAME.N.jamseq` (default: `1`; entries stay whole).
- `--order ORDER`: `similarity` (default) puts similar entries next to each other and stores each cluster of them in the `.jamseq` as deltas to one representative; runs of small clusters and singletons (entries up to 256 kb, or single-contig entries up to 4 Mb, such as plasmids) share one pack of up to 1,024 entries and 32 Mbp, while multi-contig samples route shared contigs into shared slot packs (up to 8,192 slots and 16 Mbp per pack) while keeping unshared contigs in their own frames; `input` keeps the input order and packs every entry on its own.
- `--temp-dir DIR`: directory for temporary spill files (default: output directory).

### jam index partition

```sh
jam index partition -o DIR (--shards N | --shard-bytes SIZE) [OPTIONS] FASTA...
jam index partition --save-profiles -o PROFILES.zst [OPTIONS] FASTA...
jam index partition --from-profiles -o DIR (--shards N | --shard-bytes SIZE) PROFILES...
```

Plans metadata-free similarity-grouped shards balanced by predicted index bytes and seed locations. Sample mode writes per-shard build lists (`shard-NNN.list`) and `partition.json` into the new directory `-o DIR`; `--singleton` mode writes `assignments.tsv` (with zero-based record ordinals per source file) and `partition.json`. An entry larger than `--shard-bytes` takes its own shard. With `--save-profiles`, `-o` is a new profile file (not a directory) and relative input paths are stored resolved against the producer's working directory; `--from-profiles` merges those profile files from any machine sharing the same path namespace (paths containing tabs, line breaks, or control characters are refused).

- `-o, --output TARGET`: new plan directory (`shard-NNN.list` or `assignments.tsv` plus `partition.json`), or new profile file with `--save-profiles`.
- `-l, --list FILE`: text file with one FASTA path per line (added to positional inputs).
- `--singleton`: plan each FASTA record as its own entry instead of each file (emits `assignments.tsv` with zero-based record ordinals).
- `--shards N`: exact number of output shards (mutually exclusive with `--shard-bytes` and `--save-profiles`).
- `--shard-bytes SIZE`: target upper bound on predicted bytes per shard, such as `64GB` (mutually exclusive with `--shards` and `--save-profiles`).
- `--save-profiles`: write streaming zstd sequence profiles to the file `-o` instead of planning shards.
- `--from-profiles`: read profile files produced by `--save-profiles` and write the shard plan to directory `-o`.
- `-t, --threads N`: worker threads (default: all cores).

### jam index reshard

```sh
jam index reshard -o DIR_OR_S3 (--shards N | --max-seed-locations N) [OPTIONS] INDEX...
```

Merges and splits `.jam` files, earlier reshard directories, or `s3://` prefixes into balanced shards (`shard-0000.jam`, ...) preserving input entry order, in a streaming two-pass merge without external sort files. Local output is staged beside the target and renamed once complete. Pass the shard `.jam` files (not the directory) to `jam search`.

- `-o, --output TARGET`: new local directory or `s3://bucket/prefix` for streaming multipart upload (set `JAM_S3_UPLOAD_CONCURRENCY` in `1..=64`, default `4`, to tune parallel 64 MiB upload parts).
- `--shards N`: exact number of output shards (mutually exclusive with `--max-seed-locations`).
- `--max-seed-locations N`: upper bound on seed locations per output shard.
- `--copy-sequences`: write new `.jamseq` files per shard instead of referencing original sequence files (local output only).
- `--sequence-base S3_PREFIX`: target S3 prefix used to compute relative sequence paths for `s3://` inputs when `--copy-sequences` is unset.
- `-t, --threads N`: worker threads (default: all cores).
- `--temp-dir DIR`: directory for the unlinked spill file of a merge from local inputs into local output, used once its compressed locator data fill their RAM allowance (default: the directory of the output).

### jam index warm

```sh
jam index warm INDEX --cache DIR --disk SIZE [--memory SIZE] [--pin PARTS]
```

Downloads and pins selected byte ranges of an S3 shard into `--cache DIR`. The `headers` pin covers one contiguous prefix per `.jamseq` file. It includes the contig tables and each entry's compressed names when its name blocks total at most 64 KiB.

- `--cache DIR`: local cache directory shared with `jam search` and `jam serve`.
- `--disk SIZE`: local disk budget for pins and persistent block cache.
- `--memory SIZE`: RAM budget for RAM pins and block cache (default: half of available cgroup/system RAM minus process overhead, minimum `1 GiB`).
- `--pin PARTS`: override default pin plan (`headers`, `sketch`, `locators`). Comma-separated list of `sketch`, `locators`, `headers`, `packed`, or `packed=NAME,NAME` (must appear last in a value; flag may repeat).

### jam index copy

```sh
jam index copy SOURCE TARGET [--cache DIR]
```

Copies `NAME.jam` and its sequence files between local paths and/or `s3://bucket/prefix`. Uploads sequences first and `.jam` last; verifies downloads against manifest sizes and SHA-256 digests.

- `--cache DIR`: save uploaded S3 ETags in this cache directory so searches verify object versions from their first read.

### jam index filter

```sh
jam index filter NAME.jam [-t N]
```

Builds `NAME.jamfilter` for an existing local singleton index.

- `-t, --threads N`: worker threads (default: all cores).

### jam stats

```sh
jam stats INDEX [--json]
```

Prints shard parameters (`k`, `w`, bin size), entry/contig/base/seed/color-set/location counts (seeds also by main and overflow tier), section byte sizes (`locator bytes` includes the section-9 `posting bytes`), cluster/pack counts (`clusters` includes `slot packs`; `clustered entries` counts whole-cluster entries beside `mixed entries`), and the RAM that the page tables and the overflow filter of the seeds take.

- `--json`: write machine-readable JSON instead of a table.

### jam search

```sh
jam search [OPTIONS] INDEX... QUERY
```

Searches each record of FASTA `QUERY` across all given shards (with `--server`, pass only `QUERY`). When multiple shards share a file stem (such as `s00/shard-0000.jam` and `s01/shard-0000.jam`), record names automatically include enough parent path segments to stay unique (`s00/shard-0000`, `s01/shard-0000`).

Core options:

- `-o, --output FILE`: write matches to `FILE` instead of stdout.
- `--format json|tsv|paf`: output format (default: `json`; `tsv` and `paf` require `--level align`).
- `-t, --threads N`: worker threads (default: all cores).
- `-c, --coverage C`: minimum query coverage, as a fraction `0..1` (default: `0.5`) or base count (e.g., `800bp`).
- `-i, --identity I`: minimum sequence identity across covered query bases (default: `0.95`).
- `--circular`: treat queries as circular (wrapping fragments report `query_end > query_length`).
- `--skip-self`: skip the entry whose name matches the query record (local shards only).
- `-v, --verbose`: write one summary line per query to stderr; `-vv` adds per-assembly JSON debug events.

Decision, sensitivity, and runtime options:

- `--stretch-identity I`: minimum identity for a local alignment stretch to count toward coverage (default: `--identity`).
- `--stretch-length N`: minimum alignment columns for a local stretch to count (default: `40`).
- `--contig-coverage C`: minimum aligned share of a contig for that contig to count (default: `0`, off).
- `--contig-identity I`: minimum identity on a contig for that contig to count (default: `0`, off).
- `--level sketch|locate|align`: stop after the chosen stage (default: `align`).
- `--max-miss P`: target upper bound on combined seed and pruning miss probability (default: `0.001`).
- `--deadline SECONDS` sets one deadline per query across all shards. A query that runs out of time reports `stopped (deadline)` on stderr and causes a non-zero exit.
- `--server NODE_ID@ADDRESS`: run the search against a `jam serve` server instead of local shards.
- `--cache DIR`, `--memory SIZE`, `--disk SIZE`: local cache directory and RAM/disk budgets for S3 shards (default to warmed plan budgets when present).
- `--s3-requests N` limits concurrent S3 requests to `N` (default `256`, maximum `4096`, capped by the open-file limit).
- `--shards-at-once N` searches up to `N` shards concurrently and writes output in shard order. The default is `4` for cold S3, `8` with cached S3 header, sketch or locator pins, and `1` for local files. Concurrency never exceeds the shard count. If later shards exceed their output memory budget, jam-rs temporarily stores their lines in anonymous files.

### jam serve

```sh
jam serve INDEX --key FILE [OPTIONS]
```

Keeps a shard open and answers remote `jam search --server` requests over iroh.

- `--key FILE`: 32-byte secret key file (created with mode `0600` on first start); its public key is the server's `NODE_ID`.
- `--bind ADDRESS`: UDP listen address (default: `0.0.0.0:4100`; repeat to add IPv6).
- `--peer NODE_ID@ADDRESS`: peer server to fan out searches to and merge results from (repeat for multiple peers).
- `--searches N`: maximum concurrent searches (default: `4`).
- `--queue N`: maximum queued searches before rejecting as busy (default: `32`).
- `-t, --threads N`: threads per search (default: all cores).
- `--cache DIR`, `--memory SIZE`, `--disk SIZE`, `--s3-requests N`: same as `jam search`.

### jam screen

```sh
_RJEM_MALLOC_CONF=oversize_threshold:0 \
  jam screen INDEX --assemblies LIST [OPTIONS]
```

Streams assemblies listed in `LIST` (one plain or gzipped FASTA path per line, named by file name) past an index of small sequences. Setting `_RJEM_MALLOC_CONF=oversize_threshold:0` is recommended for large screening runs so jemalloc reuses large batch buffers instead of repeatedly unmapping them (see [ARCHITECTURE.md](ARCHITECTURE.md#flipping-the-index-for-jam-screen)).

Core options:

- `--assemblies LIST`: text file of assembly FASTA paths.
- `-c, --coverage C`, `-i, --identity I`: minimum coverage and identity per indexed sequence.
- `-t, --threads N`: threads in the shared screening pool (default: all cores).
- `-o, --output FILE`: output file (default: stdout).
- `--format json|compact|bin`: `json` (full `entry` lines, default), `compact` (`pair` lines without CIGAR/gaps), or `bin` (lossless zstd-framed seekable binary with binary CIGARs).
- `--compact`: alias for `--format compact`.

Filtering and batching options:

- `--stretch-identity`, `--stretch-length`, `--contig-coverage`, `--contig-identity`: same as `jam search`.
- `--closest-margin M`: score each matching `(contig, entry)` as `aligned_contig_share * identity`; credit a contig only to entries within `M` (absolute difference, `0..1`) of its best score.
- `--min-fragment-identity I`: post-decision filter requiring each kept primary fragment to reach identity `I` (`0..1`) before re-evaluating coverage and identity.
- `--min-pooled-identity I`: post-decision filter requiring pooled identity (`matches / columns`) >= `I` per counted contig and overall.
- `--min-contig-share S`: post-decision filter requiring each counted contig's union aligned share >= `S` (`0..1`). When any post-decision filter is set, `assembly` summaries also include `raw_reported_entries` and `filtered_entries`.
- `--batch-bases N`: contig bases grouped per batch (default: `500000`).
- `--contig-dir DIR`: write matching contigs per assembly as gzipped FASTA files in `DIR`.
- `--survey-only` (requires `--contig-dir`): stop after the survey pass; align nothing and report no entries.
- `--low-complexity`: enable low-complexity seed walks as in `jam search` (off by default to prevent runaway repeats).

### jam hit-table

```sh
jam hit-table -o DIR [OPTIONS] INPUT...
```

Streams `jam screen` outputs (`.jambin`, `.jsonl`, or `.jsonl.gz`) through a memory-bounded external merge sort to write a closeness-ordered seekable binary alignment store (`alignments.jambin`, `lookup.idx`), PostgreSQL `COPY BINARY` files (`*.pgbin`), `schema.sql`, and `census.json`.

- `-o, --output-dir DIR`: output directory to create.
- `--memory SIZE`: in-memory sort buffer budget before spilling runs (default: `2GiB`).
- `--page-size N`: pairs packed per immutable PostgreSQL `bytea` page in forward (plasmid) and reverse (sample) orientations (default: `64`).
- `--block-records N`: pairs per zstd-seekable block in `alignments.jambin` (default: `--page-size`).
- `--postgres-mode both|packed|narrow`: write packed `bytea` page tables, narrow row tables, or both (default: `both`).

## Output formats

### `jam search` output

Standard output contains only matching records; queries with no hit write nothing. Coordinates are 0-based half-open, CIGAR strings use SAM `=`, `X`, `I`, `D` with the contig as reference ordered along the contig, and ratios round to 4 decimal places.

Choose the format that fits your downstream step:

- **JSON lines (`--format json`, default)**: richest machine-readable record; works at all `--level` stages (`s`: `1`, `2`, or `3`) with query (`q`) and assembly (`a`) (`-vv` debug events also carry the shard name):
  - Stage 1 (`--level sketch`): `{"q":"plasmid1","a":"SAMN0001","s":1,"c":0.83}` (`c` = seed containment estimate).
  - Stage 2 (`--level locate`): `{"q":"plasmid1","a":"SAMN0001","s":2,"c":0.81,"w":[["contig_7",120000,148000]]}` (`c` from located seeds; `w` = candidate windows).
  - Stage 3 (`--level align`): `{"q":"plasmid1","a":"SAMN0001","s":3,"cov":0.982,"id":0.9953,"bases":8243,"f":[["contig_7",0,8243,123456,131710,"+","4000=1X4242="]]}` (`f` = primary fragments ordered best-first, optional `alt` = redundant copies, optional `limited` if memory-capped).
- **TSV (`--format tsv`)**: compact spreadsheet summary (`query\tassembly\tcoverage\tidentity\tbases\tfragments`), one row per confirmed assembly (`fragments` counts primary `f` only).
- **PAF (`--format paf`)**: `minimap2`-compatible alignment table with one line per fragment (columns 1..12 with MAPQ `255`), plus `tp:A:P` (`tp:A:S` for alternatives), `NM:i:<edits>`, and `cg:Z:<cigar>`.
- **Diagnostics on stderr** include a problem line for each incomplete query. The command prints `<query>: <status> (<reason>)` (`incomplete`/`resource_limit`, `stopped`/`deadline`, `stopped`/`asked`, `failed`/`error`) and exits with a non-zero status after flushing remaining output. `-v` prints one summary line per query (candidate counts, `miss`, stage timings, and `pruning off` when active). `-vv` adds per-entry JSON events (`possible`, `located`, `dropped`, `unfinished`, `summary`). Settings below `0.8` identity print a one-time unvalidated-regime note on stderr.

For local searches, both `-v` and `-vv` end with a `jam: storage` line on stderr. It covers the whole process, including shard opening and background reads. `s3_requests` counts all GET attempts, including retries. `s3_succeeded` and `s3_retried` count successful GETs and retry attempts. `s3_bytes` counts bytes from successful GETs. `max_in_flight` measures peak active GETs. The line also reports `cache_hits`, `cache_misses` and `pinned_reads`.

### `jam screen` output

`--format json` writes typed JSON lines (`type` field):

- `entry`: confirmed `(entry, assembly)` hit with `entry_length`, `covered_bases`, `query_coverage`, `identity`, edit counts, `contigs` (with `score`, `best_score`, `entries`), `primary`, `alternatives`, and `gaps`.
- `pair` (`--format compact` / `--compact`): same counts with contigs and fragments packed as arrays, without CIGARs or gaps.
- `assembly`: per-assembly summary (contig/base/work counts, `survey_seconds`, `align_seconds`, plus `limited_entries` and filter counts when active).
- `failed`: unreadable assembly with `error`; screening continues on remaining assemblies and exits non-zero at the end.

`--format bin` writes the same data losslessly as zstd-framed seekable blocks with binary CIGARs and a footer index.

## License

jam-rs is released under the MIT license. See `LICENSE`.
