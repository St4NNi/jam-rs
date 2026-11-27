<!-- Algorithms, sensitivity model, file formats, S3 caching, distributed serving, and streaming resharding in jam-rs. -->
<!-- Copyright (c) 2023-2026 Sebastian Beyvers -->
<!-- SPDX-License-Identifier: MIT -->

# jam-rs Architecture and Algorithms

This document explains the design behind **jam-rs** (*just another minimizer*): why seeds are split into two tiers, how searches narrow hundreds of thousands of assemblies down to exact alignments, how `--max-miss` models sensitivity, and how the on-disk, S3, and distributed server layers stay fast without reading whole genomes.

See [README.md](README.md) for installation and CLI reference, and [BENCHMARKS.md](BENCHMARKS.md) for measured performance and accuracy data.

## Contents

- [How it fits together](#how-it-fits-together)
- [Seeding and the overflow tier](#seeding-and-the-overflow-tier)
- [The three stages of `jam search`](#the-three-stages-of-jam-search)
- [Flipping the index for `jam screen`](#flipping-the-index-for-jam-screen)
- [Sensitivity and `--max-miss`](#sensitivity-and---max-miss)
- [On-disk index format (`.jam`)](#on-disk-index-format-jam)
- [Packed sequences (`.jamseq`) and screen filters (`.jamfilter`)](#packed-sequences-jamseq-and-screen-filters-jamfilter)
- [S3 storage, caching, and warming](#s3-storage-caching-and-warming)
- [Distributed search servers (`jam serve`)](#distributed-search-servers-jam-serve)
- [Streaming resharding (`jam index reshard`)](#streaming-resharding-jam-index-reshard)
- [Inspirations and references](#inspirations-and-references)

---

## How it fits together

If you only read one section, this is the mental model behind jam-rs:

1. **Index once as compact, random-access pages.** Each assembly is sampled with canonical minimizers (`k = 25, w = 100` by default) and stored in two compact files: `NAME.jam` (seed sketch, compressed color sets, and 16 kb bin locators) and `NAME.jamseq` (2-bit packed sequences split into 4 KiB CRC-checked blocks).
2. **Reject 99%+ of non-matching work early.** Because minimizers sit in the bottom 1/16 of the 64-bit hash space (`99.84%` have top 4 bits equal to zero), splitting rare high-hash seeds into a Bloom-filtered overflow tier lets `jam search` discard ~15/16 of query probes in RAM without touching disk or S3.
3. **Narrow candidates in three stages.** Stage 1 estimates containment from seeds and drops assemblies that cannot reach `-c` under `--max-miss`. Stage 2 fetches only the 16 kb bin coordinates of survivors and checks weak hits for hash collisions. Stage 3 fetches only those exact contig windows from `.jamseq`, runs anchor chaining + exact affine-gap WFA/DP alignment, and decides coverage and identity on a non-overlapping mosaic.
4. **Scale cleanly from laptop to S3 and clusters.** Every local file and `s3://` object implements the same byte-range `ReadAt` trait, backed by coalesced HTTP/1.1 range reads, an optional `foyer` RAM/disk block cache, and peer-to-peer `jam serve` nodes over QUIC (`iroh`) with Stage-3 work stealing.

---

## Seeding and the overflow tier

Each indexed unit in jam-rs is called an *entry*: one FASTA file by default, or one FASTA record with `--singleton`. `jam search` calls indexed entries *assemblies*; `jam screen` calls indexed sequences *entries* and the streamed input files *assemblies*.

### Canonical minimizers and entropy salting

To avoid scanning terabases of assemblies, jam-rs indexes **minimizers** (introduced by Schleimer et al. and Roberts et al., and popularized in genomics by `minimap2`). Clean `A/C/G/T` runs are encoded at 2 bits per base, canonicalized against their reverse complement, and hashed to 64 bits with `jamhash`. A two-stack streaming queue picks the k-mer with the smallest hash (leftmost on ties) in every sliding window of `w` k-mers. Assembly indexes default to `k = 25, w = 100`; `--singleton` indexes default to denser seeds (`k = 21, w = 10`) suited to `jam screen`.

Low-complexity DNA (homopolymers, dinucleotide repeats) is a classic nuisance for minimizers: if a simple repeat happens to hash low, it wins every surrounding window and floods one index bucket with millions of hits. jam-rs avoids this by keeping k-mers with Shannon entropy below `1.0` bit out of ordinary windows. Contiguous low-complexity runs instead select their own minimizers and XOR them with a fixed low-complexity salt. On the query side, any k-mer below `1.0` bit gets the same salt, so low-complexity stretches can still match each other without polluting normal buckets.

### Why the overflow tier exists

Every stored seed is split into one of two 44-bit tiers based on the top 4 bits of its 64-bit `jamhash` (`hash >> 60`). Understanding *why* starts with a simple probability calculation.

When you take the minimum of `w = 100` uniform 64-bit hashes, the winning value is almost always small. The probability that its top 4 bits are all zero (`hash >> 60 == 0`) is:

```text
1 - (15 / 16)^100 = 99.84%
```

That creates a huge asymmetry between indexing and querying:

- **Indexed seeds** are window minima, so `99.84%` of ordinary seeds sit in the bottom 1/16 of the 64-bit hash space (`hash >> 60 == 0`).
- **Query lookups** do *not* take minimizers. To stay sensitive under substitutions and indels, `jam search` looks up every query k-mer (plus mismatch and indel neighbors). Uniform query k-mers land evenly across the full 64-bit space, so **15 out of 16 (93.75%)** have `hash >> 60 != 0`.

Threshold-based sketches such as FracMinHash (`sourmash`) take advantage of a similar property by discarding everything above a hash ceiling. jam-rs cannot simply discard `hash >> 60 != 0` seeds, because its worst-case `--max-miss` bound depends on the minimizer guarantee that every `w + k - 1` bp span contains at least one indexed seed. Short clean runs between `N`s (shorter than `w`), occasional unlucky windows whose minimum happens to exceed `2^60`, and salted low-complexity minimizers all legitimately produce `hash >> 60 != 0`.

Putting those two facts together gives the two-tier split:

1. **Main tier (`hash >> 60 == 0`, tag bit `0`)**: drops the guaranteed-zero top 4 bits and stores bits `59..16` (44 informative bits, rotated so uniform bits select buckets). Because the 4 leading zeros are known implicitly, the main tier delivers **48 effective bits of hash precision** while paying for only 44 bits on disk, and only **1 in 16** query k-mer probes ever touch it.
2. **Overflow tier (`hash >> 60 != 0`, tag bit `1`)**: stores bits `63..20` for that rare ~0.16% tail of high-hash minimizers (short runs, high-minimum windows, and salted low-complexity seeds). Because the overflow tier holds so few seeds, jam-rs guards it with a tiny in-RAM split-block Bloom filter (`14` bits per overflow seed = `1.75` bytes/seed). Almost all of the 93.75% of query probes that land in the overflow tier are rejected in RAM without touching disk or S3, while every true high-hash seed is still preserved.

## The three stages of `jam search`

Searching an index runs as a three-stage funnel. Each stage reads more bytes than the one before it and only processes assemblies that survived the earlier filter:

```text
Query FASTA --> [ 1. Sketch ] --> [ 2. Locate ] --> [ 3. Align & Decide ] --> Matches
                k-mer/neighbor    16 kb bin hits,    15-mer anchors + chains,
                lookups, pruning  collision check,   WFA / banded DP, mosaic
                                  merged windows     coverage & identity
```

Use `--level sketch`, `--level locate`, or `--level align` (default) to stop after any stage. `--level sketch` answers containment queries similar to `sourmash search --containment`, reading only the index file without aligning.

### Stage 1: Sketch scoring and loss-bounded pruning

jam-rs extracts all query k-mers (wrapping across the origin when `--circular` is set) and generates lookup keys according to an adaptive mismatch/indel plan chosen from `--max-miss`, `--identity`, and `--coverage` (see [Sensitivity and `--max-miss`](#sensitivity-and---max-miss)).

Lookups run in batches and absent keys are discarded immediately so RAM stays bounded even when level-2 neighbor expansion produces millions of probes. Surviving hits resolve their color sets to entry IDs. Seeds shared by too many assemblies (more than 1% of entries with a minimum of 32, or exceeding the seed-hit memory cap) are deferred as *frequent seeds* rather than expanded across the whole shard.

Every candidate entry gets a containment estimate and a `CoverageBound`: the maximum number of query bases that entry could still cover if every unseeded gap turned out to hold matching bases up to the modeled gap allowance. Entries that cannot reach `-c` are dropped before reading locators or sequences. When the lookup plan proves a 2-hit-start bound and a shard has more than 16 candidates, entries with only one query hit start are dropped here too (with 16 or fewer candidates, all are kept because checking them is cheap).

### Stage 2: Locator windowing and weak-hit verification

For entries surviving Stage 1, jam-rs reads bin coordinates (`16,384` bp bins by default, `bin_bits = 14`) from the locator buckets, folding deferred frequent seeds back in.

`CoverageBound` is recomputed strictly from located hits, which removes Stage 1 candidates that only passed through 44-bit key collisions. Any weak candidate (at most 8 distinct query hit starts) gets a sequence check before alignment: jam-rs reads each hit bin (`+/- k` bp) from `.jamseq` and verifies that at least one looked-up k-mer actually occurs on either strand. Pure hash collisions are dropped as `no_seed_hits`.

Each surviving bin is padded by `8,192` bp on each side, merged per contig into non-overlapping alignment windows, and submitted as coalesced read-ahead hints for Stage 3.

### Stage 3: Exact alignment and mosaic decision

jam-rs reads only the located contig windows from `.jamseq`, builds a query anchor table (`15`-mers, window lookup stride `4`, entropy >= `1.0` bit, plus a separate low-complexity table), and locates exact anchors on both strands.

- **Chaining and dense walks**: Colinear anchors are chained (`max_gap = 5,000` bp, `min_anchors = 3`, or single-anchor chains on queries up to `1,000` bp), following the seed-and-chain approach popularized by `minimap2`. When repeats or low-complexity tracts exceed chaining budgets, diagonal walks recover matching copies without quadratic blowup.
- **Base-level alignment**: Drifting chains (`max_drift = 1,024`) are split and aligned through an exact-match fast path or banded affine-gap dynamic programming (`+2` match, `-3` mismatch, `-5` gap open, `-1` gap extend, AVX2-accelerated). Fixed-end global segments use exact affine-gap **Wavefront Alignment** (WFA, adapted from Marco-Sola et al.) with checkpointed traceback to keep memory bounded. Whenever a chain or alignment hits the cut edge of a window with query sequence left to align, jam-rs doubles the window outward in rounds until nothing is truncated.
- **Circular queries and fragmented copies**: With `--circular`, seeds and anchors wrap across the query origin, chains track offsets modulo query length, and wrapping fragments report `query_end > query_length`. Copies broken across contig boundaries (such as a circular plasmid split in a draft assembly) are stitched across contigs into one coverage mosaic.
- **Decision rule and DUST masking**: Alignments are trimmed to maximal local stretches meeting `--stretch-identity` (default: `--identity`) and `--stretch-length` (default `40` columns). Optional `--contig-coverage` and `--contig-identity` drop contigs sharing only a short gene or mobile repeat. Surviving fragments are assembled greedily into a non-overlapping mosaic (each query base counted once, ordered best-first into `primary` fragments with redundant copies kept in `alt`) and checked against `-c` and `-i`. Low-complexity query stretches are detected with **DUST** masking (Morgulis et al., using the 64-bp window and score limit `20` from `BLAST` and `minimap2`'s `sdust`); masked bases count toward coverage and identity, but at least half of required coverage must come from unmasked normal bases.
- **Memory-bounded retries**: If a repeat-heavy assembly hits a Stage 3 work or memory limit, jam-rs retries it alone on all threads with raised limits up to available RAM (respecting cgroup `memory.max` and `memory.high`). Only when RAM cannot fit the retry does jam-rs fall back to a score-prioritized `limited` decision.

## Flipping the index for `jam screen`

When screening hundreds of thousands of metagenome assemblies against a catalog of thousands of plasmids or AMR genes, querying one sequence at a time repeats assembly decompression and scanning over and over. `jam screen` flips the index around: small targets are indexed once with `--singleton` (`k = 21, w = 10`), and assemblies stream past in two passes through a shared thread pool (`min(threads/2, 8)` concurrent assembly feeders so even a single slow tail assembly keeps all cores busy):

1. **Survey pass**: Contigs are grouped into overlapping batches (`--batch-bases`, default `500,000` bp). Batch k-mers check the split-block Bloom filter first (`.jamfilter` if present, otherwise built in RAM on startup) so non-indexed k-mers never touch sketch buckets. Targets sharing enough expected seeds with a contig piece survive to Pass 2, and matched batch pieces stay in RAM (up to `128` MiB per assembly) to avoid decompressing files twice. `--survey-only` stops here and writes matching contigs to `--contig-dir`.
2. **Align and decide pass**: jam-rs locates and aligns surviving batch-entry pairs using zero-loss speedups (fused window anchor extraction, N-spacer WFA trimming, cached entry headers, bounded anchor cache storage, and deduplication of byte-identical located windows within a batch) while leaving low-complexity walks off by default (`--low-complexity` re-enables them). Optional `--closest-margin` scores each `(contig, entry)` as `aligned_contig_share * identity` and credits a contig only to targets within `M` of its best score. Optional `--min-fragment-identity`, `--min-pooled-identity`, and `--min-contig-share` filter accepted hits afterward.

For large screening runs, set `_RJEM_MALLOC_CONF=oversize_threshold:0` in the environment of `jam screen` so large freed buffers remain in jemalloc arenas instead of being unmapped and remapped repeatedly. The binary does not set this globally because it adds roughly 6 GiB of startup RSS when opening large `jam search` indexes.

## Sensitivity and `--max-miss`

Every seed-based search and alignment tool (`BLAST`, `minimap2`, `LexicMap`, `MMseqs2`, and others) has a non-zero probability of missing a true match when mutations knock out seeds or break heuristic chains. Most tools leave that trade-off implicit inside fixed seed sizes, minimizer densities, or chaining cutoffs.

In practice, jam-rs is not less sensitive than those tools (see [BENCHMARKS.md](BENCHMARKS.md)). The difference is that jam-rs models the miss chance openly through `--max-miss` (default `0.001`), adapts how hard it looks up neighbor k-mers to each query, and lets you lower `--max-miss` whenever stricter sensitivity is needed.

### How the miss budget splits

Under independent uniform substitutions on a continuous indel-free match of the required length (`coverage * query_length`) at `--identity`, a qualifying copy can be missed in two ways:

1. **Seed loss (`U`)**: Every disjoint block of `w + k - 1` bases spans a full minimizer window and therefore contains at least one indexed seed. jam-rs computes a proven upper bound `U` on the probability that all (or all but one, when two hit starts are required) of those block seeds suffer more mismatches than the lookup level allows.
2. **Pruning loss (`--max-miss - U`)**: Any remaining budget goes to Stage 1/2 pruning. jam-rs picks the tightest seedless-gap allowance whose union-bounded miss probability fits inside `--max-miss - U`. When `U` alone reaches `--max-miss`, pruning shuts off automatically (`pruning off` in `-v` output).

### Adaptive lookup levels

For each query, jam-rs chooses the cheapest plan across four lookup levels:

- **Level 0**: exact query k-mers only.
- **Level 1**: exact k-mers plus all 1-mismatch neighbors (`3k` extra keys per k-mer).
- **Level 2**: level 1 plus 2-mismatch neighbors (on every k-mer up to 8,226 k-mers, or distributed across 32-base strata by deterministic position hash so the same query always picks the same positions without periodic aliasing).
- **Level 3**: level 2 plus 1-indel neighbors on queries of at most 1,100 k-mers.

jam-rs first checks whether levels 0, 1, or (up to 8,226 k-mers) level 2 prove the miss bound within `--max-miss`. A 1-hit-start plan must meet one-tenth of `--max-miss`, while a proven 2-hit-start plan may use the full `--max-miss` (the 2-hit filter activates only when a shard has more than 16 candidates). When no cheap level proves the bound (for example, short queries at lower identity), jam-rs switches to expected-hit planning and picks the cheapest plan expected to yield `4` seed hits on the required span at 90% identity and above, or `8` hits below 90%.

With default `--max-miss 0.001` and `-c 0.5` (`k = 25, w = 100`), the worst-case bound is proven from:

| `--identity` | Proven from query length |
| --- | --- |
| 95% | 1.24 kb |
| 90% | 3.22 kb |
| 85% | 23.6 kb (and 8.18 to 8.25 kb) |
| 80% | 82.6 kb |

Below those lengths jam-rs still searches normally via expected-hit planning and finds most true matches in practice; only the proven worst-case bound is higher (`-v` reports it per query, and stderr prints a summary note if any query exceeds `--max-miss`). Repeats, indels, or clustered mutations can raise real miss rates above the uniform-substitution bound.

## On-disk index format (`.jam`)

An index consists of one or more shards. Each shard has a `.jam` seed index, one or more `.jamseq` packed sequence files (omitted for `--sketch-only`), and an optional `.jamfilter` file for `jam screen`. Multi-shard directories created by `jam index reshard` also contain an `index.json` catalog.

```text
NAME.jam (CRC-32 verified per page and per section)
+-------------------------------------------------------------------------------+
| 384 B Header (magic, version, bucket/page bits, counts, section ranges + CRCs)|
+-------------------------------------------------------------------------------+
| Sec 0: Main sketch buckets      (Elias-Fano checks + bit-packed color-set IDs)|
| Sec 1: Overflow sketch buckets  (same layout for hash >> 60 != 0)             |
| Sec 2: Overflow Bloom filter    (256-bit split-block, 14 bits/seed, in RAM)   |
| Sec 3: Color-set EF offsets     (block-partitioned Elias-Fano, 256 sets/block)|
| Sec 4: Multi-entry color sets   (frequency-ranked, varint-delta entry lists)  |
| Sec 5: Sketch directory         (PartTable bucket offsets + page CRC-32s)     |
+-------------------------------------------------------------------------------+
| Sec 6: Main locator buckets     (unary multiplicity + bit-packed 16 kb bins)  |
| Sec 7: Overflow locator buckets (same layout for overflow tier)               |
| Sec 8: Locator directory        (PartTable bucket offsets + page CRC-32s)     |
+-------------------------------------------------------------------------------+
| Trailing Manifest (postcard: parameters, entries, sequence file SHA-256/sizes)|
+-------------------------------------------------------------------------------+
```

- **Two-tier bucketed pages**: Both tiers partition their 44-bit keys into `2^bucket_bits` buckets (`8 <= bucket_bits <= 28`), leaving at least 16 check bits per seed. Buckets are packed onto fixed pages (default `64 KiB`) and stay within one page unless a single bucket exceeds a page.
- **Elias-Fano sketch buckets (Sections 0 and 1)**: Within each bucket, ascending check values are stored with **Elias-Fano coding** (unary high bits + fixed-width low bits) for compact size and fast lookup. Color-set IDs are bit-packed at the minimum optimal width paired with a compact 1-to-4-byte escape table for outlier IDs.
- **Split-block overflow Bloom filter (Section 2)**: Follows the cache-line-friendly 256-bit split-block Bloom filter design (Putze et al. / Apache Parquet: `8 x u32` words, `14` bits per overflow seed), loaded into RAM on open.
- **Compressed color sets (Sections 3 and 4)**: Following colored k-mer index ideas used in tools like `Fulgor` and `Themisto`, color-set IDs `0..entries` represent single-entry sets `{id}` implicitly with zero bytes stored. Multi-entry sets (`entries..`) are deduplicated and sorted by descending frequency so common sets get small IDs (narrow bit widths in sketch buckets), varint-delta encoded in Section 4, and indexed by block-partitioned Elias-Fano offsets in Section 3 (256 sets per block with a 16-byte directory per block, so lookups decode only touched blocks).
- **Page-level CRC-32 directories (Sections 5 and 8)**: Each part ends with a compact `PartTable` (8-byte page rows plus 16-bit in-page bucket starts) followed by one CRC-32 per page. Pages are verified lazily on first read and tracked so repeat reads skip rehashing.
- **Locator buckets (Sections 6 and 7)**: Mirror sketch bucket order one-to-one, storing unary multiplicity bitmaps paired with bit-packed `16,384`-bp bin indices and an escape table.

## Packed sequences (`.jamseq`) and screen filters (`.jamfilter`)

```text
NAME.jamseq (or NAME.1.jamseq .. NAME.N.jamseq)
+-------------------------------------------------------------------------------+
| Per entry (4 KiB aligned):                                                    |
|   [4 KiB Header Page + name-block index + CRC]                                |
|   [256-contig checkpointed varint table + non-ACGT IUPAC runs + CRC]          |
|   [2-bit packed bases in 4 KiB blocks (16,368 bases + 4 B CRC-32 each)]       |
|   [zstd-3 compressed contig-name blocks (256+ contigs/block + CRC-32)]        |
+-------------------------------------------------------------------------------+
```

`.jamseq` packs `A/C/G/T` at 2 bits per base (AVX2-accelerated) into `4 KiB` blocks (`4,092` data bytes = `16,368` bases plus a 4-byte CRC-32). Ambiguous IUPAC bases are stored as run-length spans beside a 256-contig checkpointed varint contig table, and contig names live in independent zstd (level 3) CRC-checked blocks. Aligning every entry to a `4 KiB` boundary with its own `4 KiB` header page lets Stage 3 fetch only the exact blocks overlapping located alignment windows. With `--chunks N`, whole entries are distributed across `NAME.1.jamseq` through `NAME.N.jamseq`.

`.jamfilter` is an optional companion file for `jam screen` (`jam index build --singleton --filter` or `jam index filter`). It splits stored seed keys into page-aligned ~`64 MiB` split-block Bloom filters (12 bits per seed, ~`1.5` bytes/seed, ~1-in-185 false positive rate) bound to the exact 384-byte `.jam` header. `jam screen` maps it read-only (`mmap`) so processes on the same host share one copy in RAM; `jam search` never opens it.

## S3 storage, caching, and warming

Any shard path may be `s3://bucket/prefix/NAME.jam`. jam-rs reads credentials from standard `AWS_*` variables and custom endpoints from `AWS_ENDPOINT_URL`, routing local files and S3 objects (via `OpenDAL`) through the same `ReadAt` interface.

- **Zero `HEAD` requests, ETag locking, and resilient transport**: Some S3 gateways reject `HEAD` requests with `403`, so jam-rs never sends them; object sizes come directly from the `.jam` header and manifest. On the first ranged `GET` of each object, jam-rs records its ETag and sends `If-Match` on every subsequent request. If an object is replaced mid-search, jam-rs stops immediately (`the index changed in S3 while it was read; retry`); `jam serve` reopens automatically. Pooled HTTP/1.1 connections use a `30 s` connect timeout (bounded by request timeout), `30 s` TCP keepalive, `30 s` idle pool timeout, `7` default attempts with exponential backoff and jitter, and preserve the full nested transport error chain on failure.
- **Range coalescing, multi-shard naming, and `foyer` hybrid block cache**: Nearby byte ranges are merged according to storage latency (`8 KiB` gap on local disk, `64 KiB` on network filesystems, `256 KiB` on S3; coalesced prefetch hints up to `2 MiB` locally or `8 MiB` on S3) and fetched over pooled HTTP/1.1 connections (up to `--s3-requests`, default `512`). Unpinned ranges pass through a `foyer` hybrid cache (`64 KiB` blocks keyed by file SHA-256 and block index) in RAM and optionally on local disk across runs. When `jam search` opens multiple shards that share a file stem (for example `shards/s00/shard-0000.jam` and `shards/s01/shard-0000.jam`), it automatically prefixes the fewest parent segments needed to keep shard record names distinct (`s00/shard-0000`, `s01/shard-0000`).
- **Pinning with `jam index warm`**: Copies chosen immutable byte ranges into `--cache DIR` so they are never evicted. Default pinning order maximizes requests saved per byte: `headers` first (the `4 KiB` header page of each packed entry, roughly `1.1 GB` per 270k entries), then `sketch`, then `locators`. Parts stay in RAM if they fit `--memory` with at least `96 MiB` reserved for the block cache and working buffers, falling back to local disk otherwise; `packed` sequences always pin on disk. `jam index copy` uploads sequence files before `.jam` so readers never observe a dangling index, and `--cache` saves uploaded ETags up front.

## Distributed search servers (`jam serve`)

`jam serve` turns one or more shards into a persistent low-latency search service over QUIC using [iroh](https://www.iroh.computer). Each server keeps its shard open, its overflow Bloom filter and warmed pins resident, and its `foyer` block cache warm across queries.

```text
                       +-----------------------+
                       | jam search --server   |
                       +-----------+-----------+
                                   | QUIC (iroh)
                                   v
                    +--------------+--------------+
                    | Coordinator (jam serve)     |
                    | owns shard-0000 + --peer ...|
                    +------+---------------+------+
                           |               |
            fan-out +      |               |      fan-out +
       Stage-3 work steal  v               v  Stage-3 work steal
               +-----------+---+       +---+-----------+
               | Peer 1        |       | Peer 2        |
               | shard-0001    |       | shard-0002    |
               +---------------+       +---------------+
```

- **Sharding across machines**: Split a large collection into `N` shards with `jam index reshard --shards N`, run one `jam serve` instance per shard/machine (with its own `--key` file), and pass `--peer NODE_ID@ADDRESS` on one server to make it the coordinator. Clients talk only to the coordinator and receive identical output to a local search.
- **Streaming fan-out and fault isolation**: The coordinator runs every search on its own shard and all peers concurrently, forwarding matches as they arrive through a bounded queue (`256` replies) so a slow client applies backpressure instead of filling server RAM. A failing or timed-out peer produces a failed summary only for its own shard rather than blocking healthy shards.
- **Cluster-wide Stage-3 work stealing**: When a query produces many hits inside one shard while other peers have already finished, the busy shard offers Stage-3 alignment tasks back through the coordinator to idle peers. Peers execute stolen alignments on a dedicated `steal_pool` with a small cache of `PreparedQuery` tables so work balances smoothly across the cluster.
- **Interactive fast-lane isolation**: When `--searches >= 2`, jam-rs reserves a fast lane and dedicated Rayon thread pool for queries up to `250 kb` so a large megabase query cannot starve short interactive gene or plasmid searches. Stage-3 memory budgets adjust dynamically based on the number of active searches and live cgroup/host memory headroom.
- **Live S3 refresh**: If a served S3 shard is replaced with a newer object (ETag mismatch), `jam serve` automatically reopens the new version without restarting the process.

## Streaming resharding (`jam index reshard`)

`jam index reshard` merges and rebalances input shards (local files, earlier reshard directories, or `s3://` prefixes) into contiguous entry groups balanced by seed-location count, with zero temporary files.

- **Parallel two-pass streaming key-order merge**: Sliding-slice OS workers (kept off Rayon to avoid nested work-stealing deadlocks) merge sorted input buckets in key order across Pass 1 (color counting), Pass 2A (streaming Sections `0..5`), and Pass 2B (streaming Sections `6..8` and the trailing manifest). Output is byte-identical regardless of `--threads` or output target.
- **Bounded S3 prefetching with clean shutdown**: On S3 inputs, a `4 MiB` aligned single-flight prefetch reader avoids duplicate fetches (`1.00x` per-pass S3 read amplification). All input seed readers and `--copy-sequences` readers share one `PrefetchGate` capped at `16` concurrent background fetches per process, and an entry-point RAII guard drains every in-flight fetch before returning so the Tokio runtime never shuts down under active S3 timers.
- **Compact in-place color tables**: Pass 1 accumulates distinct color sets in 256 chunked stripe arenas that stay in place through finalization (avoiding a full copy peak), paired with compact 12-byte entries, 6-byte locators, non-power-of-two Lemire table slots, and streaming Elias-Fano offset encoding. Lookup tables and pinned color sets drop right before Pass 2B, keeping peak RAM around ~133 GiB even when merging ~430 GB shards from 85 input batches.
- **Direct `-o s3://` multipart upload**: When writing directly to S3, jam-rs buffers only Part 1 (`64 MiB`) in RAM while streaming Parts `2..N` concurrently (controlled by `JAM_S3_UPLOAD_CONCURRENCY`, default `4`, range `1..=64`, with zero-copy `Bytes` retries and redacted retry logs). Once all sections and the manifest finish, the completed 384-byte header (with final section offsets and CRCs) is patched at offset `0` of Part 1, Part 1 is uploaded last, and S3 commits the object atomically. Without `--copy-sequences`, output shards keep pointing to the original `.jamseq` files via relative paths (computed against `--sequence-base` for S3 prefixes).

## Inspirations and references

jam-rs builds on ideas from across bioinformatics and compressed data structures:

- **Minimizers**: Schleimer, Wilkerson, and Aiken (2003); Roberts et al. (2004); `minimap2` (Li, 2018), which also inspired jam-rs's colinear anchor chaining and PAF output format.
- **Containment sketches**: `sourmash` (Irber et al., 2022) and FracMinHash (`--level sketch` plays a similar role, and jam-rs's two-tier split borrows the query-side speed advantage of low-hash filtering without discarding high-hash minimizers).
- **Compressed colored k-mer indexes**: `Fulgor` (Fan et al., 2024), `Themisto` (Alanko et al., 2023), and Elias-Fano inverted index encodings (Elias, 1974; Fano, 1971; Pibiri & Venturini, 2021).
- **Split-block Bloom filters**: Putze, Sanders, and Singler (2009) and Apache Parquet's 256-bit SIMD block layout.
- **Exact alignment & low-complexity masking**: Wavefront Alignment (`WFA`, Marco-Sola et al., 2021), banded Gotoh affine-gap DP (Gotoh, 1982), and `DUST` (`sdust`, Morgulis et al., 2006, using the `BLAST` / `minimap2` defaults).
- **Large-scale microbial sequence search**: `LexicMap` (Shen et al., 2024), `BLAST`, and `MMseqs2` for problem framing and sensitivity context.
- **Rust infrastructure**: `jamhash`, `foyer` (hybrid block cache), `OpenDAL` (S3 storage), and `iroh` (peer-to-peer QUIC serving).
