<!-- Design decisions, algorithms, file formats, S3 caching, serving, and resharding in jam-rs. -->
<!-- Copyright (c) 2023-2026 Sebastian Beyvers -->
<!-- SPDX-License-Identifier: MIT -->

# jam-rs Architecture and Algorithms

Searching hundreds of thousands of genome or metagenome assemblies is an I/O problem before it is an alignment problem. Reading full assemblies from disk, network storage, or S3 does not fit on ordinary hardware (8 cores, 16 GiB RAM), and indexing every k-mer explodes storage.

**jam-rs** (*just another minimizer*) is built around one goal: read as few bytes as possible while returning exact base-level alignments with a controlled miss probability. Every layer below, from two-tier minimizer hashing to 4 KiB sequence blocks and S3 range coalescing, exists to reject non-matching work early.

See [README.md](README.md) for installation and CLI usage, and [BENCHMARKS.md](BENCHMARKS.md) for measured performance and accuracy.

## Contents

- [Seeding and the overflow tier](#seeding-and-the-overflow-tier)
- [The three stages of `jam search`](#the-three-stages-of-jam-search)
- [Stage 3 alignment and decision algorithms](#stage-3-alignment-and-decision-algorithms)
- [Flipping the index for `jam screen`](#flipping-the-index-for-jam-screen)
- [Sensitivity and `--max-miss`](#sensitivity-and---max-miss)
- [On-disk index format (`.jam`)](#on-disk-index-format-jam)
- [Packed sequences (`.jamseq`) and screen filters (`.jamfilter`)](#packed-sequences-jamseq-and-screen-filters-jamfilter)
- [S3 storage, caching, and warming](#s3-storage-caching-and-warming)
- [Distributed search servers (`jam serve`)](#distributed-search-servers-jam-serve)
- [Streaming resharding (`jam index reshard`)](#streaming-resharding-jam-index-reshard)
- [Inspirations, tradeoffs, and references](#inspirations-tradeoffs-and-references)

---

## Seeding and the overflow tier

Each indexed unit in jam-rs is called an *entry*: one FASTA file by default, or one FASTA record with `--singleton`. `jam search` refers to indexed entries as *assemblies*; `jam screen` refers to indexed targets as *entries* and the streamed input files as *assemblies*.

### Canonical minimizers and two-stack windowing

Indexing every k-mer across 400,000+ assemblies would require tens of terabytes. Instead, jam-rs samples canonical **minimizers**, the sliding-window fingerprinting technique introduced by `Winnowing` (Schleimer et al., 2003) and Roberts et al. (2004) and widely used across genomics tools such as `minimap2`, `Kraken 2`, and `MashMap`.

Input contigs are first scanned in 32-byte AVX2 chunks to isolate clean `A/C/G/T` runs. Each k-mer is 2-bit encoded, canonicalized against its reverse complement, and hashed to 64 bits with `jamhash`.

To pick the smallest hash (leftmost on ties) in every sliding window of `w` k-mers, jam-rs uses a **two-stack monotonic queue** (`StreamingMinimizer`), a classic streaming-window trick also used in high-throughput minimizer extractors and stream databases:

1. New hashes push onto an `incoming` stack, keeping a running minimum `in_min`.
2. When the window advances, the oldest entry pops from an `outgoing` stack, where each slot already stores the suffix minimum from that slot to the bottom of `outgoing`.
3. When `outgoing` empties, `incoming` is reversed onto `outgoing` in one linear sweep, recomputing suffix minima.

Every window minimum is then `min(in_min, outgoing.top_min)`: amortized `O(1)` per base with sequential memory access, no heap allocations, and predictable branches.

Assembly indexes default to `k = 25, w = 100`. That cuts seed count by ~50x while guaranteeing at least one seed inside every continuous `w + k - 1 = 124` bp match.

Singleton indexes for `jam screen` default to denser seeds (`k = 21, w = 10`). Because a plasmid or AMR catalog is small compared to 400,000 genomes, denser seeds stay compact and raise sensitivity on short genes.

### Entropy salting for low-complexity DNA

Homopolymers and dinucleotide repeats break naive minimizers. If a simple repeat happens to hash low, it wins every surrounding window and dumps millions of locations into a single index bucket.

Simply discarding low-complexity k-mers has its own flaw: repeat-rich queries would lose all seeds across those regions.

jam-rs handles both issues with **entropy salting**. Rather than computing floating-point logarithms per k-mer, `Seeder` precomputes a `(k + 1)^3` bitset at startup. During indexing, bit-parallel `count_ones` on the 2-bit k-mer extracts `(count_A, count_C, count_G)` in a few integer instructions and looks up whether Shannon entropy reaches `1.0` bit in `O(1)`.

K-mers below `1.0` bit never enter normal minimizer windows. Instead, contiguous low-complexity runs feed into a separate `StreamingMinimizer` whose emitted hashes are XORed with a fixed salt. On the query side, any k-mer below `1.0` bit gets the same salt, so low-complexity tracts still match each other without polluting ordinary buckets.

### Why the overflow tier exists

Every stored seed is placed into one of two 44-bit tiers based on the top 4 bits of its 64-bit `jamhash` (`hash >> 60`).

When a minimizer picks the smallest of `w = 100` uniform 64-bit hashes, the winner is almost always small. The probability that its top 4 bits are all zero (`hash >> 60 == 0`) is:

```text
1 - (15 / 16)^100 = 99.84%
```

Query lookups behave the opposite way. To stay sensitive under substitutions and indels, `jam search` looks up every query k-mer plus mismatch and indel neighbors rather than taking minimizers. Those probes land uniformly across the 64-bit space, so **15 out of 16 (93.75%)** have `hash >> 60 != 0`.

Threshold sketches such as FracMinHash (`sourmash`) and bottom-k sketches (`Mash`) exploit this asymmetry by keeping only hashes below a cutoff. jam-rs cannot simply drop `hash >> 60 != 0` seeds, because its worst-case `--max-miss` guarantee requires at least one indexed seed in every `w + k - 1` bp span.

High-hash minimizers legitimately occur in three places: short clean runs between `N`s, rare windows whose minimum exceeds `2^60`, and salted low-complexity runs. Splitting stored seeds into two tiers keeps both the minimizer coverage guarantee and FracMinHash-style query rejection:

```text
Query k-mer hash (64-bit)
  |-- hash >> 60 == 0  (6.25% of probes) --> Main tier buckets (48 effective bits in 44 stored)
  `-- hash >> 60 != 0 (93.75% of probes) --> In-RAM Overflow Bloom filter (14 bits/seed)
                                               |-- miss (~99.9%) --> rejected in RAM (0 I/O)
                                               `-- hit  (~0.1%)  --> Overflow tier buckets
```

- **Main tier (`hash >> 60 == 0`, tag bit `0`)**: Stores bits `59..16` (44 bits, rotated so uniform bits pick buckets) and omits the four guaranteed zero bits. Those implicit zeros yield **48 effective bits of hash precision** for 44 bits on disk, and only **1 in 16** query probes ever touch this tier.
- **Overflow tier (`hash >> 60 != 0`, tag bit `1`)**: Stores bits `63..20` for the ~0.16% tail of high-hash minimizers. Because this tier is tiny, a split-block Bloom filter (`14` bits/seed, `1.75` bytes/seed) stays resident in RAM and rejects nearly all high-hash query probes without touching disk or S3.

---

## The three stages of `jam search`

Fetching sequence blocks or even bin coordinates for every assembly that shares one seed causes thousands of wasted random reads. `jam search` therefore runs as a three-stage funnel. Each stage touches a larger structure, but only for candidates that survived the cheaper filter before it:

```text
Query FASTA --> [ 1. Sketch ] --> [ 2. Locate ] --> [ 3. Align & Decide ] --> Matches
                k-mer/neighbor    16 kb bin hits,    15-mer anchors + chains,
                lookups, pruning  collision check,   WFA / banded DP, mosaic
                                  merged windows     coverage & identity
```

Pass `--level sketch`, `--level locate`, or `--level align` (default) to stop after any stage. `--level sketch` answers containment queries similar to `sourmash search --containment`, reading only `.jam` without touching sequences.

### Stage 1: Sketch scoring and frequent-seed deferral

jam-rs extracts all query k-mers (wrapping around the origin with `--circular`) and generates lookup keys according to an adaptive mismatch/indel plan chosen from `--max-miss`, `--identity`, and `--coverage`.

Lookups run in batches and absent keys are discarded immediately. That keeps RAM bounded even when level-2 neighbor expansion produces millions of probes.

Matching keys resolve their color sets to entry IDs. Seeds shared by many assemblies (more than 1% of entries with a minimum of 32, or above the seed-hit memory cap) are deferred as *frequent seeds*.

This follows the same selective posting-list deferral principle used in web search engines (such as `Lucene` / WAND) and `minimap2`'s `-f` high-frequency minimizer filter. Unlike `minimap2`, which drops the most frequent seeds outright, jam-rs defers them and folds them back in for Stage-1 survivors so conserved regions never lose seed counts.

Each candidate gets a containment estimate and a `CoverageBound`: the most query bases it could still cover if every unseeded gap held matching sequence up to the modeled gap allowance. Entries that cannot reach `-c` are dropped before reading locators.

When the lookup plan proves a 2-hit-start bound and more than 16 candidates survive, single-hit entries are dropped too. With 16 or fewer candidates, all are kept because checking them directly is cheap.

### Stage 2: Locator windowing and weak-hit verification

For Stage-1 survivors, jam-rs reads bin coordinates (`16,384` bp bins by default, `bin_bits = 14`) from the locator buckets and folds deferred frequent seeds back in. Storing 16 kb bin indices instead of exact base coordinates cuts locator size roughly in half while still pinning each hit to a narrow contig slice.

`CoverageBound` is recomputed strictly from located hits, removing candidates that only passed Stage 1 through 44-bit hash collisions.

Any remaining weak candidate (at most 8 distinct query hit starts) goes through a sequence check before alignment. jam-rs reads each hit bin (`+/- k` bp) from `.jamseq` and verifies that at least one looked-up k-mer actually occurs on either strand. Reading one 4 KiB block to discard a hash collision (`no_seed_hits`) is far cheaper than building anchor tables and running alignment on unrelated DNA.

Surviving bins are padded by `8,192` bp on each side to cover flanking sequence up to the nearest seed, merged per contig into non-overlapping windows, and queued as coalesced read-ahead hints for Stage 3.

---

## Stage 3 alignment and decision algorithms

Stage 3 reads only the located contig windows from `.jamseq` and builds a query anchor table of `15`-mers (`stride = 4`, entropy >= `1.0` bit, plus a separate low-complexity table).

Looking up every 4th window position cuts hash probes by 4x while guaranteeing an anchor inside every exact stretch of `a + stride - 1 = 18` bases. 15-mers are much denser than 25-mer index seeds, which is needed to anchor ~80%-identity regions tightly enough for banded alignment.

### Colinear chaining and X-drop diagonal walks

Normal k-mers pass into dynamic-programming colinear chaining (`max_gap = 5,000` bp, `min_anchors = 3`, or single-anchor chains on queries up to `1,000` bp). This follows the seed-and-chain formulation popularized by `minimap2` (Li, 2018) and shared by long-read aligners such as `Winnowmap` and `Unimap`. Chaining buffers cap at `64 MiB` per window so repetitive windows cannot explode memory.

When a k-mer occurs too often in the query (above the per-window `anchor_budget` cutoff) or a circular repeat lands on many diagonals at once, anchor pairs grow quadratically and stall chaining. Those k-mers bypass chaining and run through **dense diagonal walks**:

1. **Match-start filtering**: Only positions where the immediately preceding base differs from the query start a walk. Long identical runs therefore emit one start instead of thousands.
2. **X-drop ungapped extension**: Starts sort by `(strand, diagonal)` (modulo `query_length` for `--circular`) and extend ungapped with **X-drop**, the hit-extension technique from `BLAST` (Altschul et al., 1990, 1997), also used in `LAST` and `MMseqs2`. Each copy of a repeat becomes one walk on its own diagonal.
3. **Nearest-neighbor gap joining**: Short walks separated by divergent sequence link to their nearest walk on each side. Only the divergent gaps between linked walks are aligned, sharing results through a bounded 32-shard lock-striped gap cache.
4. **Envelope containment pruning (`StrandBoxes`)**: When walks require gapped re-alignment, previously solved optimal DP boxes (`DenseOptimum`) are indexed in 32-box bounding envelopes with monotonic prefix maxima. Any later walk whose search box falls inside an already-solved optimum skips redundant alignment in `O(log K)`.

### Dual SIMD alignment kernels and checkpointed traceback

Base-level alignment uses exact affine-gap scoring (`+2` match, `-3` mismatch, `-5` gap open, `-1` gap extend) split across two complementary kernels depending on whether the endpoints are free or fixed.

#### Rebased 16-lane AVX2 Gotoh DP

Local chain extensions and drifting chains (`max_drift = 1,024`) run banded 3-state affine-gap DP (Gotoh, 1982), the standard recurrence behind `BLAST`, `minimap2` (`ksw2`), and `Parasail`.

Like anti-diagonal SIMD implementations in `ksw2` (Suzuki & Kasahara, 2018) and `Farrar` (2007), jam-rs evaluates cells along anti-diagonal wavefronts so all cells in a wave are independent. Where `ksw2` packs narrow `i8` *cell-to-cell differences*, jam-rs packs 16 `i16` *offsets* per 256-bit AVX2 register (`Offset16`) relative to a moving scalar `base`:

```text
true_score(cell) = base + offset_i16(cell)   (16 lanes per AVX2 register = 2x i32 width)

Wave max > +24,000  --> shift base UP   so max settles at +8,000
Wave max <  +4,000  --> shift base DOWN (while base > 0)
Offset   < -30,000  --> mark violation  --> rerun pass in exact 8-lane i32 AVX2
```

Unreachable or zeroed cells far below the base saturate to `i16::MIN`. Because any violation triggers an automatic 8-lane `i32` rerun, the `i16` fast path is guaranteed bit-identical to scalar `i32` DP while running at twice the SIMD width.

#### Checkpointed traceback

Holding full traceback tables for long windows would allocate gigabytes. jam-rs caps resident traceback cells at `4,000,000` per pass and stores periodic wave checkpoints.

During traceback, segments beyond the resident window recompute forward from the nearest checkpoint. This is the classic space-time tradeoff introduced by Hirschberg (1975) and Myers & Miller (1988) (also used in memory-bounded aligners such as `BiWFA`), keeping peak alignment RAM flat regardless of contig length.

#### Exact AVX2 Wavefront Alignment (WFA)

For fixed-end global gaps between anchors or joined walks, sequences are usually very similar. Running banded Gotoh DP still visits `O(n * band)` cells even when only a handful of edits separate the two sides.

jam-rs therefore uses exact affine-gap **Wavefront Alignment** (Marco-Sola et al., 2021, `WFA2-lib`), now widely adopted in pangenome aligners (`pggb`, `vg`). WFA advances wavefronts indexed by edit penalty `s` using longest-common-prefix jumps along diagonals, taking `O(n * s)` time instead of `O(n * m)`.

Wavefronts with diagonal span `>= 16` dispatch 8-lane AVX2 transition loops. When a gap is heavily diverged and exceeds penalty `512`, jam-rs switches back to banded DP so worst-case runtime stays bounded.

#### Iterative window expansion

Fetching full megabase contigs upfront would defeat Stage-2 windowing, yet fixed window padding can clip long matches. Whenever a chain or alignment hits a window cut edge with query bases still unaligned, jam-rs doubles the window outward in rounds until nothing is truncated.

### Ruzzo-Tompa stretch trimming and four-tier mosaic decision

#### Exact maximal-scoring segments (Ruzzo & Tompa, 1999)

Alignments often extend a few noisy bases past a true boundary or bridge two conserved domains across an unrelated insertion. Naive end-trimming or fixed sliding windows miss nested high-identity stretches.

To trim alignments to maximal local stretches meeting `--stretch-identity` `I` (default: `--identity`) and `--stretch-length` (default `40`), jam-rs uses the linear-time maximal-scoring segment algorithm of **Ruzzo and Tompa (1999)**, widely used in sequence homology scoring and CpG-island/compositional segmentation:

1. Each CIGAR run converts into exact fixed-point `i128` scores scaled by `10^9` (`+(1 - I)` per match column, `-I` per mismatch or indel). Integer scaling eliminates floating-point drift on boundary ties.
2. A single pass over match runs maintains a stack of candidate segments with `left`-pointer jumps pointing to the rightmost earlier candidate with a lower prefix score.
3. Merging adjacent improving candidates yields every non-overlapping maximal segment with identity `>= I` in `O(R)` time (where `R` is the number of CIGAR runs).

```text
Prefix score (match = +(1 - I), edit = -I):
     /\
    /  \    /\    <-- maximal segments where net rise >= 0
___/    \__/  \___    (found in one O(R) pass via left-pointer jumps)
```

#### Four-tier mosaic selection and DUST masking

Optional `--contig-coverage` and `--contig-identity` first drop contigs that share only a short gene or mobile element. Circular queries wrap across the origin (`query_end > query_length`), and copies split across draft contig boundaries combine across contigs.

Surviving fragments assemble into a non-overlapping **mosaic** where every query base is counted at most once (`primary` fragments cover new bases; redundant copies go to `alt`). Pure greedy ordering by highest identity can occasionally fail when a short 100%-identical repeat shadows part of a full-length 96%-identical copy.

`build_mosaic` resolves that with four deterministic tiers, taking the first one that satisfies coverage and identity:

1. **All fragments, highest identity first**: greedily credit each fragment only for query bases not spanned by a better fragment.
2. **Marginal filter**: if pooled identity falls below `-i`, drop fragments whose newly added bases fall below `-i`.
3. **Best single fragment**: if coverage is now short, test the highest-coverage single fragment that qualifies on its own (rescuing full slightly diverged copies shadowed by a short repeat).
4. **Best single contig**: otherwise test the qualifying fragments of the single highest-coverage contig.

Low-complexity query stretches are flagged with **DUST** masking (`sdust`, Morgulis et al., 2006), using the same 64-bp window and score limit `20` as `NCBI BLAST` and `minimap2`. Masked bases still count toward coverage and identity inside real matches, but at least half of required coverage must come from unmasked normal bases so simple repeats cannot pass on their own.

#### Memory-bounded solo retries

Sizing every worker thread for worst-case repetitive genomes would waste RAM on normal assemblies. When a repeat-heavy entry hits a Stage-3 work or memory limit, jam-rs retries that entry alone across all threads using available cgroup/host RAM (`memory.max` and `memory.high`). Only when even the solo retry cannot fit does it emit a score-prioritized `limited` decision.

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

jam-rs is not less sensitive than those tools in practice (see [BENCHMARKS.md](BENCHMARKS.md)), but it models the miss probability explicitly through `--max-miss` (default `0.001`). Modeling it lets jam-rs do minimal exact lookups on easy or long queries and automatically expand to mismatch or indel neighbors only when a short or divergent query needs them.

### Seed loss and pruning loss

Consider a continuous indel-free match of required length `R = coverage * query_length` at identity `p`. At most `(1 - p) R` substitutions occur, which changes each seed base with probability at most `p* = 1 - (1 - p) R / (R - k + 1)`.

A qualifying copy can be missed in two ways:

1. **Seed loss (`U`)**: Every disjoint span of `w + k - 1` bases contains a full minimizer window and therefore at least one indexed seed. Over `n = floor(L / (w + k - 1))` disjoint blocks and `s = floor((1 - p) L)` uniform substitutions, `MissModel` bounds the chance that fewer than `h` seeds keep `<= m` mismatches.
   For small block counts, it evaluates the **exact hypergeometric probability** via seed-by-seed dynamic programming with log-factorials; for larger block counts, it uses the disjoint-block union bound `C(n, h - 1) * f^(n - h + 1)`. It maximizes over `L in [R, 2R - 1]`, because any copy of length `>= 2R` splits into two pieces of length `>= R`, one of which qualifies on its own.
2. **Pruning loss (`--max-miss - U`)**: Whatever budget remains goes to Stage 1/2 pruning. `CoverageBound` binary-searches the shortest seedless-gap allowance `a` satisfying `starts(a) * U(a + 1) <= pruning_share`. Because `a` depends only on the query and never on observed hits, adding another seed hit can only raise an entry's bound. If `U` alone reaches `--max-miss`, pruning turns off automatically (`pruning off` in `-v` output).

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

Every section layout targets small range reads and compact memory, drawing heavily on inverted-index compression from search engines and colored k-mer indexes:

- **Fixed-size bucketed pages**: Both tiers split 44-bit keys across `2^bucket_bits` buckets (`8 <= bucket_bits <= 28`), leaving at least 16 check bits per seed. Packing buckets onto fixed `64 KiB` pages means a single range read fetches a whole bucket without spilling across adjacent pages.
- **Hybrid Elias-Fano checks (Sections 0 and 1)**: Sorted check values use **Elias-Fano coding** (Elias, 1974; Fano, 1971), the monotone list encoding used in search engines (`PISA`), graph compressors (`WebGraph`), and k-mer indexes (`Fulgor`, `SSHash`). Each check splits into unary high bits and fixed-width low bits; lookups jump directly to the target high-bit group, scanning linearly for `< 8` items and switching to binary search at `>= 8`.
- **Escape-patched color IDs**: Bucket color-set IDs borrow exception patching from **PForDelta** (Zukowski et al., 2006), widely used in columnar engines (`Apache Parquet`, `DuckDB`, `ClickHouse`) and posting lists. Each bucket chooses the space-optimal bit width `w` jointly with `escapes` outliers: values below `(1 << w) - escapes` pack inline in `w` bits, while rare large IDs index into a compact 1-to-4-byte little-endian escape table so outliers never widen normal seeds.
- **Split-block overflow Bloom filter (Section 2)**: Uses the 256-bit cache-line-aligned split-block Bloom filter of Putze, Sanders, and Singler (2009), standardized in `Apache Parquet` and used in `RocksDB` and `DuckDB` (`8 x u32` words, `14` bits/seed). Every negative probe touches at most one 64-byte CPU cache line.
- **Implicit singleton colors (Sections 3 and 4)**: Following colored k-mer indexes such as `Fulgor` (Fan et al., 2024) and `Themisto` (Alanko et al., 2023), IDs `0..entries` represent single-entry sets `{id}` in zero bytes because most minimizers occur in only one assembly.
- **Block-partitioned color offsets**: Shared color sets are deduplicated and sorted by descending frequency so common sets get the narrowest IDs, then varint-delta encoded in Section 4. Their offsets in Section 3 use 256-set **partitioned Elias-Fano** blocks (Ottaviano & Venturini, 2014) with 16-byte directory entries `(base_offset, block_start)`, so lookups decode only touched blocks.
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

`.jamseq` packs `A/C/G/T` at 2 bits per base (AVX2-accelerated), similar to UCSC's `.2bit` format, into `4 KiB` CRC-checked blocks (`4,092` data bytes = `16,368` bases plus 4-byte CRC-32). Like `BGZF`/`BAM` block indexing, aligning blocks to filesystem pages lets Stage 3 fetch only the exact blocks overlapping a located window instead of whole genomes.

Each entry starts on a `4 KiB` boundary with its own header page. Because the manifest records each entry's contig-table size, jam-rs reads the header page and contig table (`<= 4 MiB`) in one coalesced request, cutting remote round trips in half on Ceph and S3.

Draft metagenomes often contain hundreds of thousands of short contigs. Storing contig lengths in a 256-contig checkpointed varint table allows fast seeking without scanning from contig zero, while ambiguous IUPAC bases sit alongside as run-length spans. Contig names live in independent zstd-3 blocks so headers are only decompressed for contigs that actually match. With `--chunks N`, whole entries split across `NAME.1.jamseq`..`NAME.N.jamseq`.

`.jamfilter` is an optional companion file built for `jam screen` (`jam index build --singleton --filter` or `jam index filter`). It stores seed keys in page-aligned ~`64 MiB` split-block Bloom filters (12 bits/seed, ~`1.5` bytes/seed, ~1-in-185 false positive rate) bound to the exact 384-byte `.jam` header.

Keeping it separate avoids bloating `.jam` for `jam search` (which never opens it) and lets multiple `jam screen` processes share one read-only `mmap` in RAM.

---

## S3 storage, caching, and warming

Any shard path may be an `s3://bucket/prefix/NAME.jam` URL. Local files and S3 objects (via `OpenDAL`) share the same byte-range `ReadAt` trait, reading credentials from standard `AWS_*` variables and custom gateways from `AWS_ENDPOINT_URL`.

- **No `HEAD` requests**: Institutional S3 gateways frequently reject `HEAD` with `403`. jam-rs never sends `HEAD`; all object sizes come directly from the `.jam` header and manifest.
- **ETag optimistic locking**: Indexes on S3 may be overwritten during a search. Using standard HTTP conditional-read concurrency control, jam-rs records each object's ETag on its first ranged `GET` and sends `If-Match` on every later read. Shard handles bind to the store's change count, so any replacement fails all in-flight and cached reads immediately (`the index changed in S3 while it was read; retry`) without mixing versions or poisoning the cache.
- **Pooled HTTP/1.1 transport**: Range reads run over pooled HTTP/1.1 connections (up to `--s3-requests`, default `512`) rather than HTTP/2, avoiding single-connection head-of-line blocking under throttling or packet loss. Connections use `30 s` connect timeout, `30 s` TCP keepalive, `30 s` idle timeout, and `7` jittered exponential retries with full nested transport error chains.
- **Latency-aware range coalescing**: Following the remote-read coalescing pattern used in `DuckDB`, `ClickHouse`, and `Apache Parquet` S3 readers, nearby byte ranges merge up to `8 KiB` apart on local disk, `64 KiB` on network filesystems, and `256 KiB` on S3 (with prefetch hints up to `2 MiB` locally or `8 MiB` on S3) to trade a few extra bytes for far fewer round trips.
- **Hybrid `foyer` block cache**: Unpinned ranges pass through a `foyer` hybrid cache (`64 KiB` blocks keyed by file SHA-256 and ETag version), inspired by hybrid RAM/NVMe engines like Meta's `CacheLib`, persisting across runs on local disk.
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
- **Cluster-wide Stage-3 work stealing**: Biological queries often cluster in one taxonomic shard (for example, all genomes of one species landing on one peer), creating straggler skew much like skewed partitions in distributed SQL engines (`Trino`, `Spark`). Extending Cilk/Rayon-style work stealing across peers, busy shards offer Stage-3 alignment tasks through the coordinator to idle nodes, which run them on a dedicated `steal_pool` with cached `PreparedQuery` tables.
- **Fast-lane isolation for interactive queries**: With `--searches >= 2`, queries up to `250 kb` get a reserved fast lane and dedicated Rayon pool so a long megabase search cannot stall short gene or plasmid lookups. Stage-3 memory budgets scale dynamically with active search count and live cgroup headroom.
- **Live S3 refresh**: When a served S3 shard is replaced in place (ETag mismatch), `jam serve` reopens the new version automatically without restarting the process.

---

## Streaming resharding (`jam index reshard`)

Merging hundreds of batch builds or rebalancing multi-terabyte shards through temporary sort files doubles disk space and write traffic. Because every input `.jam` shard already stores its buckets in sorted key order, `jam index reshard` runs an external k-way streaming merge in two passes with zero temporary files, balancing output shards by seed-location count while preserving entry order.

- **Two-pass key-order merge off Rayon**: Pass 1 counts distinct color sets across sorted input buckets; Pass 2A streams sketch sections (`0..5`), and Pass 2B streams locator sections (`6..8`) and the manifest. Sliding-slice OS worker threads run outside Rayon so blocking disk or S3 reads cannot deadlock work-stealing queues. Output is byte-identical regardless of thread count or destination.
- **Bounded single-flight S3 prefetching**: On S3 inputs, a `4 MiB` aligned single-flight reader eliminates duplicate fetches (`1.00x` read amplification per pass). All input readers share one `PrefetchGate` capped at `16` concurrent background fetches, and an entry-point RAII guard drains in-flight reads before return so the Tokio runtime never shuts down with active timers.
- **In-place color arenas dropped before Pass 2B**: Pass 1 collects multi-entry color sets in 256 chunked stripe arenas that finalize in place instead of doubling RAM with a copy. Because Pass 2B writes only bin locators, all color tables free before Pass 2B starts, keeping peak RAM near ~133 GiB when merging ~430 GB shards from 85 batches.
- **Direct `-o s3://` multipart upload**: The 384-byte `.jam` header at offset `0` stores section offsets and CRCs that are unknown until writing finishes. Exploiting S3's out-of-order multipart upload semantics, jam-rs buffers only Part 1 (`64 MiB`) in RAM while streaming Parts `2..N` concurrently (`JAM_S3_UPLOAD_CONCURRENCY`, default `4`, range `1..=64`), then patches and uploads Part 1 last so S3 commits the shard atomically with zero temp files.

---

## Inspirations, tradeoffs, and references

jam-rs combines techniques from bioinformatics, search engines, and columnar storage engines, adapting each for cold network I/O and bounded RAM.

### Seeding, sketching, and hash-space filtering

- **Minimizers (`Winnowing`, `minimap2`, `Kraken 2`)**: Schleimer, Wilkerson, and Aiken (2003) and Roberts et al. (2004) introduced sliding-window minimizers; Li (2018, `minimap2`) established canonical minimizers for fast genomic mapping. jam-rs adds O(1) bitset entropy checks and low-complexity salting (`< 1.0` bit) so repeats neither flood normal buckets nor vanish from the index.
- **FracMinHash and threshold sketches (`sourmash`, `Mash`)**: Irber et al. (2022) showed how keeping only hashes below a ceiling enables fast containment queries without touching high-hash query k-mers. Pure threshold sketches lack a worst-case gap bound, so jam-rs splits minimizers into a Main tier (`hash >> 60 == 0`) and a Bloom-guarded Overflow tier to keep both 15/16 query rejection and the guaranteed `w + k - 1` window bound.

### Seed-and-chain, alignment kernels, and decision rules

- **Ungapped X-drop and seed-and-chain (`BLAST`, `minimap2`, `LAST`, `MMseqs2`)**: Ungapped X-drop extension comes from `BLAST` (Altschul et al., 1990, 1997), used here for dense repeat walks where quadratic chaining stalls. Colinear anchor chaining and PAF output follow `minimap2` (Li, 2018).
- **Affine-gap DP, SIMD wavefronts, and checkpointing (`ksw2`, `Parasail`, `BiWFA`)**: Banded 3-state affine-gap alignment follows Gotoh (1982) with anti-diagonal SIMD vectorization (Farrar, 2007; Suzuki & Kasahara, 2018) and checkpointed traceback (Hirschberg, 1975; Myers & Miller, 1988). Instead of `ksw2`'s `i8` difference encoding, jam-rs uses `i16` offsets from a moving scalar base (`Offset16`) with automatic `i32` fallback for bit-identical scores.
- **Wavefront Alignment (`WFA2-lib`, `pggb`, `vg`)**: Exact `O(n * s)` affine-gap alignment for fixed-end global gaps is adapted from Marco-Sola et al. (2021), vectorized across 8 diagonals with AVX2 and paired with banded DP fallback above penalty `512`.
- **Maximal-scoring segments and DUST masking (`BLAST`, `minimap2`)**: Exact identity stretch trimming implements Ruzzo and Tompa (1999) in `10^9`-scaled `i128` integers so boundary ties never drift. Low-complexity detection uses `DUST` (`sdust`, Morgulis et al., 2006) with the 64-bp, score-20 defaults, enforced as a >= 50% unmasked coverage rule rather than hard-masking bases out of alignments.

### Compressed colored indexes and storage systems

- **Elias-Fano and partitioned Elias-Fano (`PISA`, `WebGraph`, `Fulgor`, `SSHash`)**: Monotone integer list coding comes from Elias (1974) and Fano (1971), with 256-set block-partitioned color offsets following Ottaviano and Venturini (2014) and inverted-index compression techniques surveyed by Pibiri and Venturini (2021).
- **Escape-patched bit packing (`PForDelta`, `Apache Parquet`, `DuckDB`, `ClickHouse`)**: Bucket color-set IDs borrow exception patching from Zukowski et al. (2006), choosing the narrowest bit width per bucket and placing rare outliers in a compact 1-to-4-byte escape table.
- **Colored k-mer indexes (`Fulgor`, `Themisto`)**: Implicit singletons (`0..entries`) and frequency-ranked, deduplicated multi-entry color sets follow Fan et al. (2024) and Alanko et al. (2023), laid out on fixed 64 KiB CRC-checked pages for single-request remote reads.
- **Split-block Bloom filters (`Apache Parquet`, `RocksDB`, `DuckDB`)**: Both the in-RAM overflow filter (`14` bits/seed) and memory-mapped `.jamfilter` files (`12` bits/seed) use the 256-bit cache-line-aligned layout of Putze, Sanders, and Singler (2009).
- **Remote object-store reading and caching (`DuckDB`, `ClickHouse`, `CacheLib`, `Trino`)**: Latency-tiered range coalescing, `foyer` hybrid RAM/disk block caching, ETag `If-Match` optimistic locking, and peer-to-peer Stage-3 work stealing draw on established patterns from cloud analytics and distributed query engines.

### Microbial search context and Rust stack

- **Large-scale sequence search (`LexicMap`, `BLAST`, `MMseqs2`)**: `LexicMap` (Shen et al., 2024), `BLAST`, and `MMseqs2` (Steinegger and Söding, 2017) shaped the benchmark queries and sensitivity targets. jam-rs diverges by modeling miss probability explicitly (`--max-miss`) instead of fixing seed cutoffs, and by treating byte-range S3 and distributed QUIC serving as first-class storage layers.
- **Rust infrastructure**: `jamhash` (64-bit bijective k-mer hashing), `foyer` (hybrid RAM/disk block cache), `OpenDAL` (S3 byte-range I/O), and `iroh` (Ed25519-authenticated peer-to-peer QUIC networking).
