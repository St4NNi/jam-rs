<!-- Design decisions, algorithms, file formats, S3 caching, serving, and resharding in jam-rs. -->
<!-- Copyright (c) 2023-2026 Sebastian Beyvers -->
<!-- SPDX-License-Identifier: MIT -->

# jam-rs Architecture and Algorithms

Searching hundreds of thousands of genome or metagenome assemblies is an I/O problem before it is an alignment problem. Reading full assemblies from disk, network storage, or S3 does not fit on ordinary hardware (8 cores, 16 GiB RAM), and indexing every k-mer explodes storage.

**jam-rs** (*just another minimizer*) is designed around a single goal: read as few bytes as possible while still returning exact base-level alignments with controlled miss probability. Every layer below, from two-tier minimizer hashing to 4 KiB sequence blocks and S3 range coalescing, exists to reject non-matching work early.

See [README.md](README.md) for installation and CLI usage, and [BENCHMARKS.md](BENCHMARKS.md) for measured performance and accuracy.

## Contents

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

## Seeding and the overflow tier

Each indexed unit in jam-rs is called an *entry*: one FASTA file by default, or one FASTA record with `--singleton`. `jam search` refers to indexed entries as *assemblies*; `jam screen` refers to indexed targets as *entries* and the streamed input files as *assemblies*.

### Canonical minimizers and entropy salting

Indexing every k-mer across 400,000+ assemblies would require tens of terabytes. Instead, jam-rs samples canonical **minimizers**: clean `A/C/G/T` runs are 2-bit encoded, canonicalized against their reverse complement, and hashed to 64 bits with `jamhash`. A two-stack queue picks the k-mer with the smallest hash (leftmost on ties) in every sliding window of `w` k-mers.

Assembly indexes default to `k = 25, w = 100`. That cuts seed count by ~50x while still guaranteeing at least one seed in every `w + k - 1 = 124` bp match.

Singleton indexes for `jam screen` default to denser seeds (`k = 21, w = 10`). Because the target catalog is small, denser seeds stay affordable and improve sensitivity on short genes.

Low-complexity stretches (homopolymers, dinucleotide repeats) create a well-known problem for minimizers. If a simple repeat happens to hash low, it wins every surrounding window and floods a single index bucket with millions of locations. Dropping low-complexity k-mers altogether is also unsatisfactory, because repeat-rich queries would lose all seeds across those regions.

jam-rs handles both issues with **entropy salting**. K-mers with Shannon entropy below `1.0` bit are excluded from normal windows. Contiguous low-complexity runs instead choose their own minimizers and XOR them with a fixed salt. On the query side, any k-mer below `1.0` bit receives the same salt, so low-complexity stretches still match each other without polluting ordinary buckets.

### Why the overflow tier exists

Every stored seed is placed into one of two 44-bit tiers based on the top 4 bits of its 64-bit `jamhash` (`hash >> 60`).

When a minimizer takes the smallest of `w = 100` uniform 64-bit hashes, the winner is almost always small. The probability that its top 4 bits are all zero (`hash >> 60 == 0`) is:

```text
1 - (15 / 16)^100 = 99.84%
```

Query lookups behave the opposite way. To stay sensitive under substitutions and indels, `jam search` cannot take minimizers of the query; it looks up every query k-mer plus mismatch and indel neighbors. Those k-mers are uniform over the full 64-bit space, so **15 out of 16 (93.75%)** have `hash >> 60 != 0`.

Threshold sketches such as FracMinHash (`sourmash`) exploit this by discarding every seed above a hash cutoff. jam-rs cannot drop `hash >> 60 != 0` seeds without breaking its worst-case `--max-miss` guarantee, which depends on having at least one indexed seed per `w + k - 1` bp span.

High-hash minimizers arise legitimately in three places: short clean runs between `N`s, rare windows whose minimum exceeds `2^60`, and salted low-complexity runs.

Splitting the index into two tiers keeps full minimizer coverage while preserving FracMinHash-style query filtering:

- **Main tier (`hash >> 60 == 0`, tag bit `0`)**: Stores bits `59..16` (44 bits, rotated so uniform bits pick buckets) and drops the four guaranteed zero bits. Those implicit zeros give **48 effective bits of precision** for 44 bits on disk, and only **1 in 16** query probes ever reach this tier.
- **Overflow tier (`hash >> 60 != 0`, tag bit `1`)**: Stores bits `63..20` for the ~0.16% high-hash tail. Because the tier is tiny, an in-RAM split-block Bloom filter (`14` bits/seed, `1.75` bytes/seed) guards it, rejecting nearly all of the remaining 93.75% of query probes without touching disk or S3.

---

## The three stages of `jam search`

Fetching sequence blocks or even bin coordinates for every assembly that shares one seed causes thousands of wasted random reads. To avoid that, `jam search` runs as a three-stage funnel. Each stage touches a larger data structure, but only for candidates that survived the cheaper filter before it:

```text
Query FASTA --> [ 1. Sketch ] --> [ 2. Locate ] --> [ 3. Align & Decide ] --> Matches
                k-mer/neighbor    16 kb bin hits,    15-mer anchors + chains,
                lookups, pruning  collision check,   WFA / banded DP, mosaic
                                  merged windows     coverage & identity
```

Pass `--level sketch`, `--level locate`, or `--level align` (default) to stop after any stage. `--level sketch` answers containment queries similar to `sourmash search --containment`, reading only `.jam` without touching sequences.

### Stage 1: Sketch scoring and loss-bounded pruning

jam-rs extracts all query k-mers (wrapping around the origin with `--circular`) and builds lookup keys according to an adaptive mismatch/indel plan chosen from `--max-miss`, `--identity`, and `--coverage`.

Lookups run in batches and absent keys are discarded immediately. That keeps memory bounded even when level-2 neighbor expansion produces millions of probes.

Matching keys resolve their color sets to entry IDs. Seeds present in many assemblies (more than 1% of entries with a minimum of 32, or above the seed-hit memory cap) are deferred as *frequent seeds*.

Expanding a universal motif across tens of thousands of assemblies upfront wastes work on genomes that share nothing else with the query. Deferring those seeds and folding them back in only for survivors gives identical results at a fraction of the cost.

Each candidate gets a containment estimate and a `CoverageBound`: the most query bases it could still cover if every unseeded gap held matching sequence up to the modeled gap allowance. Entries that cannot reach `-c` are dropped before reading locators.

When the lookup plan proves a 2-hit-start bound and more than 16 candidates survive, single-hit entries are dropped too. With 16 or fewer candidates, all are kept because checking them directly is cheap.

### Stage 2: Locator windowing and weak-hit verification

For Stage-1 survivors, jam-rs reads bin coordinates (`16,384` bp bins by default, `bin_bits = 14`) from the locator buckets and folds deferred frequent seeds back in. Storing 16 kb bin indices instead of exact base offsets cuts locator size roughly in half while still pinning each hit to a narrow contig slice.

`CoverageBound` is then recomputed strictly from located hits, which eliminates candidates that only passed Stage 1 through 44-bit hash collisions.

Any remaining weak candidate (at most 8 distinct query hit starts) goes through a quick sequence check before alignment. jam-rs reads each hit bin (`+/- k` bp) from `.jamseq` and verifies that at least one looked-up k-mer actually occurs on either strand. Reading one small block to discard a hash collision (`no_seed_hits`) is much cheaper than building anchor tables and running alignment on unrelated DNA.

Surviving bins are padded by `8,192` bp on each side to cover flanking sequence up to the nearest seed, merged per contig into non-overlapping windows, and queued as coalesced read-ahead hints for Stage 3.

### Stage 3: Exact alignment and mosaic decision

Stage 3 reads only the located contig windows from `.jamseq`. It builds a query anchor table of `15`-mers (window lookup stride `4`, entropy >= `1.0` bit, plus a separate low-complexity table) and finds exact anchors on both strands. 15-mers are denser than the 25-mer index seeds, which is needed to anchor divergent (~80% identity) regions tightly enough for banded alignment.

- **Chaining and diagonal walks**: Colinear anchors are chained (`max_gap = 5,000` bp, `min_anchors = 3`, or single-anchor chains on queries up to `1,000` bp), following `minimap2`'s seed-and-chain design. Tandem repeats can generate quadratic anchor pairs that stall standard chaining; when chaining budgets are exceeded, diagonal walks recover repeat copies in bounded time.
- **Base-level alignment**: Drifting chains (`max_drift = 1,024`) split and align through an exact-match fast path or AVX2-accelerated banded affine-gap DP (`+2` match, `-3` mismatch, `-5` gap open, `-1` gap extend). Fixed-end global segments use exact affine-gap **Wavefront Alignment** (WFA) with checkpointed traceback to keep memory bounded.
- **Iterative window expansion**: Fetching full megabase contigs upfront would defeat windowing, yet fixed margins can clip long hits. Whenever a chain or alignment reaches a window cut edge with query bases left, jam-rs doubles the window outward in rounds until nothing is truncated.
- **Circular queries and fragmented assemblies**: With `--circular`, seeds and anchors wrap across the query origin, chains track coordinates modulo query length, and wrapping fragments report `query_end > query_length`. Copies broken across draft contig boundaries stitch into one coverage mosaic across contigs.
- **Stretch trimming and mosaic decision**: Alignments trim to maximal local stretches meeting `--stretch-identity` (default: `--identity`) and `--stretch-length` (default `40` columns); optional `--contig-coverage` and `--contig-identity` drop contigs sharing only a short mobile element. Surviving fragments enter a greedy non-overlapping mosaic (best-first in `primary`, redundant copies in `alt`) so duplicated regions cannot inflate query coverage.
- **DUST low-complexity masking**: **DUST** masking (64-bp window, score limit `20`) stops simple repeats from passing on their own. Masked bases still count toward coverage and identity inside real hits, but at least half of required coverage must come from unmasked bases.
- **Memory-bounded retries**: Sizing every worker thread for worst-case repetitive genomes would waste RAM on normal assemblies. Instead, if a repeat-heavy entry hits a Stage-3 work or memory cap, jam-rs retries that entry alone across all threads using available cgroup/host RAM (`memory.max` and `memory.high`). Only when even the solo retry exceeds available RAM does it emit a score-prioritized `limited` decision.

---

## Flipping the index for `jam screen`

When screening thousands of metagenomes against a catalog of small targets (plasmids, AMR genes), running `jam search` per target would decompress and scan the same assemblies over and over. `jam screen` inverts the workflow: the small target catalog is indexed once with `--singleton` (`k = 21, w = 10`), and assemblies stream past it once.

Each assembly runs in two passes:

1. **Survey pass**: Contigs are grouped into overlapping batches (`--batch-bases`, default `500,000` bp). Because most metagenome k-mers do not exist in a plasmid or AMR catalog, k-mers probe a split-block Bloom filter first (`.jamfilter` if present, else built in RAM at startup) so misses skip sketch buckets.
   Matched batch pieces stay in RAM (up to `128` MiB per assembly) so Pass 2 avoids decompressing large gzipped files twice. `--survey-only` stops here and writes matching contigs to `--contig-dir`.
2. **Align and decide pass**: Surviving batch-entry pairs run through the Stage 2/3 aligner, deduplicating byte-identical windows within a batch and caching entry headers. Low-complexity walks stay off by default (`--low-complexity` re-enables them) because repeat-heavy metagenome contigs can otherwise trigger runaway walks across thousands of targets.

Related plasmids often share conserved backbones or mobile elements, letting one contig align to dozens of entries. Optional `--closest-margin` scores each `(contig, entry)` as `aligned_contig_share * identity` and credits a contig only to targets within `M` of its best score. Optional `--min-fragment-identity`, `--min-pooled-identity`, and `--min-contig-share` apply post-decision cuts.

**Thread scaling**: Beyond 16 threads, a single Rayon pool suffers cross-core work-stealing contention across assemblies. When screening multiple assemblies above 16 threads, `jam screen` splits into independent 16-thread pools (up to 3 concurrent feeders per pool).

**Scratch reuse and jemalloc**: Per-worker anchor and k-mer scratch tables are reused across batches to avoid kernel `mmap`/`munmap` churn. On very large runs, `_RJEM_MALLOC_CONF=oversize_threshold:0` lets jemalloc keep remaining large buffers in its arenas; it is not enabled globally because it adds ~6 GiB of startup RSS to large `jam search` runs.

---

## Sensitivity and `--max-miss`

Every seed-based aligner (`BLAST`, `minimap2`, `LexicMap`, `MMseqs2`) has a non-zero chance of missing a true match when mutations disrupt seeds or break chains. Most tools hide that trade-off inside fixed heuristics, which behave very differently on a 1 kb gene than on a 100 kb plasmid.

jam-rs is not less sensitive than those tools in practice (see [BENCHMARKS.md](BENCHMARKS.md)), but it models the miss probability explicitly through `--max-miss` (default `0.001`). Modeling it lets jam-rs do minimal exact lookups on easy or long queries and automatically spend extra neighbor-lookup work only when a short or divergent query needs it.

### Seed loss and pruning loss

Under independent uniform substitutions across a continuous indel-free match of length `coverage * query_length` at `--identity`, a qualifying copy can be missed in two ways:

1. **Seed loss (`U`)**: Every disjoint span of `w + k - 1` bases covers a full minimizer window and therefore contains at least one indexed seed. jam-rs computes an upper bound `U` on the probability that all (or all but one, when two hit starts are required) of those seeds take more mismatches than the chosen lookup level tolerates.
2. **Pruning loss (`--max-miss - U`)**: Whatever budget remains goes to Stage 1/2 pruning. jam-rs chooses the tightest seedless-gap allowance whose union-bounded miss probability stays inside `--max-miss - U`. If `U` alone already reaches `--max-miss`, pruning shuts off automatically (`pruning off` in `-v` output).

### Adaptive lookup levels

For each query, jam-rs picks the cheapest lookup level that satisfies the miss budget:

- **Level 0**: exact query k-mers only.
- **Level 1**: exact k-mers plus all 1-mismatch neighbors (`3k` extra keys per k-mer).
- **Level 2**: level 1 plus 2-mismatch neighbors. Queries up to 8,226 k-mers expand every k-mer; longer queries sample across 32-base strata by deterministic position hash so results stay reproducible without periodic aliasing against coding frames or repeats.
- **Level 3**: level 2 plus 1-indel neighbors on queries of at most 1,100 k-mers.

A 1-hit-start plan must stay within one-tenth of `--max-miss`, while a 2-hit-start plan may use the full budget (activating the 2-hit filter only when a shard has more than 16 candidates).

When no cheap level proves the worst-case bound, such as short queries at low identity, jam-rs falls back to expected-hit planning. It picks the cheapest plan expected to yield `4` seed hits at 90%+ identity, or `8` hits below 90%.

With default `--max-miss 0.001` and `-c 0.5` (`k = 25, w = 100`), the worst-case bound is proven from:

| `--identity` | Proven from query length |
| --- | --- |
| 95% | 1.24 kb |
| 90% | 3.22 kb |
| 85% | 23.6 kb (and 8.18 to 8.25 kb) |
| 80% | 82.6 kb |

Below these lengths jam-rs still searches via expected-hit planning and recovers most true matches (`-v` reports the bound per query, and stderr notes when any query exceeds `--max-miss`). Clustered mutations, indels, or repeats can raise real miss rates above the uniform-substitution model.

---

## On-disk index format (`.jam`)

An index consists of one or more shards. Each shard pairs a `.jam` seed index with one or more `.jamseq` sequence files (omitted under `--sketch-only`) and an optional `.jamfilter` file for `jam screen`. Multi-shard directories written by `jam index reshard` also include an `index.json` catalog.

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

Every section layout targets small range reads and compact memory:

- **Fixed-size bucketed pages**: Both tiers split 44-bit keys across `2^bucket_bits` buckets (`8 <= bucket_bits <= 28`), leaving at least 16 check bits per seed. Packing buckets onto fixed `64 KiB` pages means a single range read fetches a whole bucket without spilling across adjacent pages.
- **Elias-Fano checks and escaped color IDs (Sections 0 and 1)**: Sorted check values use Elias-Fano coding (unary high bits + fixed-width low bits) for compact storage and fast scans. Color-set IDs are bit-packed at the minimum optimal width with a 1-to-4-byte escape table so a handful of large outlier IDs do not widen every normal entry in a bucket.
- **Split-block overflow Bloom filter (Section 2)**: Uses a 256-bit cache-line-aligned split-block layout (`8 x u32` words, `14` bits per overflow seed) loaded into RAM on open so each probe touches at most one CPU cache line.
- **Implicit singleton colors (Sections 3 and 4)**: Following colored k-mer indexes like `Fulgor` and `Themisto`, IDs `0..entries` represent single-entry sets `{id}` in zero bytes because most minimizers appear in only one assembly.
- **Frequency-ranked multi-entry colors**: Shared color sets are deduplicated and sorted by descending frequency so common sets get the narrowest IDs in sketch buckets. They are varint-delta encoded in Section 4 and indexed by 256-set Elias-Fano blocks in Section 3 so lookups decode only touched blocks.
- **Lazy page-level CRC-32 directories (Sections 5 and 8)**: Each part ends with a `PartTable` (8-byte page rows, 16-bit in-page bucket starts) and one CRC-32 per page. Verifying pages lazily on first read catches silent corruption without hashing unread pages at startup.
- **Mirrored locator buckets (Sections 6 and 7)**: Locators mirror sketch bucket order one-to-one, storing unary multiplicity bitmaps and bit-packed `16,384`-bp bin indices without duplicating seed keys a second time.

---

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

`.jamseq` packs `A/C/G/T` at 2 bits per base (AVX2-accelerated) into `4 KiB` blocks (`4,092` data bytes = `16,368` bases plus a 4-byte CRC-32). Matching the OS and filesystem page size lets Stage 3 fetch only the blocks overlapping a located window instead of reading whole genomes.

Each entry starts on a `4 KiB` boundary with its own header page. Because the manifest records each entry's contig-table size, jam-rs reads the header page and contig table (`<= 4 MiB`) in one coalesced request, cutting remote round trips in half on Ceph and S3.

Draft metagenomes often contain hundreds of thousands of short contigs. Storing contig lengths in a 256-contig checkpointed varint table allows fast seeking without scanning from contig zero, while ambiguous IUPAC bases sit alongside as run-length spans. Contig names are stored separately in independent zstd-3 blocks so headers are only decompressed for contigs that actually match. With `--chunks N`, whole entries split across `NAME.1.jamseq`..`NAME.N.jamseq`.

`.jamfilter` is an optional companion file built for `jam screen` (`jam index build --singleton --filter` or `jam index filter`). It stores seed keys in page-aligned ~`64 MiB` split-block Bloom filters (12 bits/seed, ~`1.5` bytes/seed, ~1-in-185 false positive rate) bound to the exact 384-byte `.jam` header.

Keeping it separate avoids bloating `.jam` for `jam search` (which never opens it) and lets multiple `jam screen` processes share one read-only `mmap` in RAM.

---

## S3 storage, caching, and warming

Any shard path may be an `s3://bucket/prefix/NAME.jam` URL. Local files and S3 objects (via `OpenDAL`) share the same byte-range `ReadAt` trait, reading credentials from standard `AWS_*` variables and custom gateways from `AWS_ENDPOINT_URL`.

- **No `HEAD` requests**: Institutional S3 gateways frequently reject `HEAD` with `403`. jam-rs never sends `HEAD`; all object sizes come directly from the `.jam` header and manifest.
- **ETag locking**: Indexes on S3 may be overwritten during a search. On the first ranged `GET` of each object, jam-rs records its ETag and sends `If-Match` on every later read. Shard handles bind to the store's change count, so any replacement fails all in-flight and cached reads immediately (`the index changed in S3 while it was read; retry`) without mixing versions or poisoning the cache.
- **Pooled HTTP/1.1 transport**: Range reads run over pooled HTTP/1.1 connections (up to `--s3-requests`, default `512`) rather than HTTP/2, avoiding single-connection head-of-line blocking under throttling or packet loss. Connections use `30 s` connect timeout, `30 s` TCP keepalive, `30 s` idle timeout, and `7` jittered exponential retries with full nested transport error chains.
- **Latency-aware range coalescing**: On remote storage, round-trip latency dominates small transfers. Nearby byte ranges are merged up to `8 KiB` apart on local disk, `64 KiB` on network filesystems, and `256 KiB` on S3 (with coalesced prefetch hints up to `2 MiB` locally or `8 MiB` on S3) to trade a few extra transferred bytes for far fewer requests.
- **Hybrid `foyer` block cache**: Unpinned ranges pass through a `foyer` cache (`64 KiB` blocks keyed by file SHA-256 and ETag version) backed by RAM and optionally local disk across runs.
- **Selective warming (`jam index warm`)**: Pins immutable byte ranges into `--cache DIR` so they are never evicted. The default order maximizes requests saved per byte: `headers` first (~`1.1 GB` per 270k entries, saving a random fetch per candidate), then `sketch`, then `locators`.
- **RAM vs. disk placement and safe uploads**: Warmed parts stay in RAM while leaving at least `96 MiB` for working buffers and spill to local disk otherwise; bulky `packed` sequences stay on S3 or pin only to disk. `jam index copy` uploads sequence files before `.jam` so readers never observe a manifest referencing missing objects.

---

## Distributed search servers (`jam serve`)

Running `jam search` from the CLI works well for batch jobs, but each invocation opens the shard and warms caches from scratch. `jam serve` keeps shards open persistently over QUIC using [iroh](https://www.iroh.computer) (authenticated by an Ed25519 `--key`), holding overflow Bloom filters, warmed pins, and the `foyer` block cache warm across queries.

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

- **Sharding across machines**: Split large collections with `jam index reshard --shards N`, start one `jam serve` process per shard, and pass `--peer NODE_ID@ADDRESS` to one coordinator. Clients talk only to the coordinator and get the exact same output formats as local search.
- **Bounded streaming fan-out and fault isolation**: The coordinator searches its own shard and all peers concurrently, forwarding hits through a bounded `256`-reply queue so a slow client applies backpressure instead of filling server RAM. If one peer times out or fails, only its shard reports an error while healthy shards complete normally.
- **Cluster-wide Stage-3 work stealing**: Biological queries often cluster in one taxonomic shard (for example, all genomes of one species landing on one peer), leaving other nodes idle. Busy shards offer Stage-3 alignment tasks through the coordinator to idle peers, which run them on a dedicated `steal_pool` with cached `PreparedQuery` tables so tail latency scales across the cluster.
- **Fast-lane isolation for interactive queries**: With `--searches >= 2`, queries up to `250 kb` get a reserved fast lane and dedicated Rayon pool so a long megabase search cannot stall short gene or plasmid lookups. Stage-3 memory budgets scale dynamically with active search count and live cgroup headroom.
- **Live S3 refresh**: When a served S3 shard is replaced in place (ETag mismatch), `jam serve` reopens the new version automatically without restarting the process.

---

## Streaming resharding (`jam index reshard`)

Merging hundreds of batch builds or rebalancing multi-terabyte shards through temporary sort files doubles disk space and write traffic. Because every input `.jam` shard already stores its buckets in sorted key order, `jam index reshard` merges them in two streaming passes with zero temporary files, balancing output shards by seed-location count while preserving entry order.

- **Two-pass key-order merge off Rayon**: Pass 1 counts distinct color sets across sorted input buckets; Pass 2A streams sketch sections (`0..5`), and Pass 2B streams locator sections (`6..8`) and the manifest. Sliding-slice OS worker threads run outside Rayon so blocking disk or S3 reads cannot deadlock work-stealing queues. Output is byte-identical regardless of thread count or destination.
- **Bounded single-flight S3 prefetching**: On S3 inputs, a `4 MiB` aligned single-flight reader eliminates duplicate fetches (`1.00x` read amplification per pass). All input readers share one `PrefetchGate` capped at `16` concurrent background fetches, and an entry-point RAII guard drains in-flight reads before return so the Tokio runtime never shuts down with active timers.
- **In-place color arenas dropped before Pass 2B**: Pass 1 collects multi-entry color sets in 256 chunked stripe arenas that finalize in place instead of doubling RAM with a copy. Because Pass 2B writes only bin locators, all color tables free before Pass 2B starts, keeping peak RAM near ~133 GiB when merging ~430 GB shards from 85 batches.
- **Direct `-o s3://` multipart upload**: The 384-byte `.jam` header at offset `0` stores section offsets and CRCs that are unknown until writing finishes. jam-rs holds only Part 1 (`64 MiB`) in RAM while streaming Parts `2..N` concurrently (`JAM_S3_UPLOAD_CONCURRENCY`, default `4`, range `1..=64`), then patches and uploads Part 1 last so S3 commits the shard atomically with zero temp files.

---

## Inspirations and references

jam-rs builds on ideas from across bioinformatics and compressed data structures:

- **Minimizers**: Schleimer, Wilkerson, and Aiken (2003); Roberts et al. (2004); `minimap2` (Li, 2018), which also inspired jam-rs's colinear anchor chaining and PAF output format.
- **Containment sketches**: `sourmash` (Irber et al., 2022) and FracMinHash (`--level sketch` plays a similar role, and jam-rs's two-tier split borrows low-hash query filtering without discarding high-hash minimizers).
- **Compressed colored k-mer indexes**: `Fulgor` (Fan et al., 2024), `Themisto` (Alanko et al., 2023), and Elias-Fano inverted index encodings (Elias, 1974; Fano, 1971; Pibiri & Venturini, 2021).
- **Split-block Bloom filters**: Putze, Sanders, and Singler (2009) and Apache Parquet's 256-bit SIMD block layout.
- **Exact alignment & low-complexity masking**: Wavefront Alignment (`WFA`, Marco-Sola et al., 2021), banded Gotoh affine-gap DP (Gotoh, 1982), and `DUST` (`sdust`, Morgulis et al., 2006, using the `BLAST` / `minimap2` defaults).
- **Large-scale microbial sequence search**: `LexicMap` (Shen et al., 2024), `BLAST`, and `MMseqs2` for problem framing and sensitivity context.
- **Rust infrastructure**: `jamhash`, `foyer` (hybrid block cache), `OpenDAL` (S3 storage), and `iroh` (peer-to-peer QUIC serving).
