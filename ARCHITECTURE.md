<!-- Design decisions, algorithms, file formats, S3 caching, serving, and resharding in jam-rs. -->
<!-- Copyright (c) 2023-2026 Sebastian Beyvers -->
<!-- SPDX-License-Identifier: MIT -->

# jam-rs Architecture and Algorithms

Searching hundreds of thousands of genome or metagenome assemblies is an I/O problem before it is an alignment problem. Reading full assemblies from disk, network storage, or S3 does not fit on ordinary hardware (8 cores, 16 GiB RAM), and indexing every k-mer explodes storage.

**jam-rs** (*just another minimizer*) is built around one goal: read as few bytes as possible while returning exact base-level alignments with a controlled miss probability. Every layer below, from two-tier minimizer hashing to 4 KiB sequence blocks and S3 range coalescing, exists to reject non-matching work early.

See [README.md](README.md) for installation and CLI usage, and [BENCHMARKS.md](BENCHMARKS.md) for measured performance and accuracy.

## Contents

- [Why jam-rs is faster than other tools](#why-jam-rs-is-faster-than-other-tools)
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
- [What is established, adapted, or new](#what-is-established-adapted-or-new)
- [References](#references)

---

## Why jam-rs is faster than other tools

On 8 physical cores and 16 GiB RAM with cold network storage, jam-rs builds indexes 20x to 45x faster than `LexicMap` and searches 3x to 950x faster than `LexicMap`, `megablast`, and `minimap2` at matched accuracy (see [BENCHMARKS.md](BENCHMARKS.md)). That gap is not one micro-optimization; it comes from avoiding work that other index designs have to perform.

- **Why `minimap2` slows down at database scale**: `minimap2` builds an uncolored flat minimizer table designed for RAM-resident reference genomes. Across 1,000+ assemblies inside a 16 GiB budget, it must split into multipart indexes (`-I 1500M`, ~793 GB on `n1000`) and stream hundreds of gigabytes off storage on every query.
- **Why `megablast` slows down**: `BLAST` scans dense lookup tables and large sequence volumes without a colored minimizer funnel, reading gigabytes of index and database blocks and saturating OS page cache on cold storage.
- **Why `LexicMap` builds larger and reads more**: `LexicMap` (Shen et al., 2025) indexes variable-length prefixes across 20,000 lexicographic masks, producing a ~971 GB GTDB index in 10 h 21 min (~258 GB on `n1000` in 3 h 38 min). Queries must probe across mask partitions and materialize larger candidate sets (`5.5-6.5 GiB` RSS on GTDB `Plasmid` and `16S`).

jam-rs compounds five reductions on top of each other:

1. **16x query-probe rejection in RAM**: Because 99.84% of indexed minimizers have `hash >> 60 == 0` while 93.75% of uniform query probes have `hash >> 60 != 0`, the tiny in-RAM overflow Bloom filter discards ~15 out of 16 query probes with zero disk or S3 I/O.
2. **Compact single-pass indexes**: Canonical minimizers (`k = 25, w = 100`), Elias-Fano buckets, escape-patched color IDs, and implicit singletons shrink GTDB to 472 GB (built in 31 min, `42.1 GiB` peak RSS) with no multi-mask suffix sorting.
3. **Megabytes read instead of gigabytes**: The three-stage funnel drops >99% of entries in Stage 1 (Sketch), filters hash collisions in Stage 2 (Locate), and reads only touched 4 KiB `.jamseq` blocks in Stage 3 (coalescing header + contig table into one read). Searching `SecY` across 401,883 GTDB genomes reads only `~0.45 GB` from a `472 GB` index (< 0.1%).
4. **Adaptive lookup depth (`--max-miss`)**: High-identity or long queries run cheap exact lookups (Level 0) and only pay for mismatch or indel neighbors when a short or divergent query mathematically needs them.
5. **Dual SIMD alignment kernels and inverted screening**: Rebased 16-lane AVX2 Gotoh DP (`Offset16`), 8-lane AVX2 WFA (`O(n * s)` on near-identical gaps), and X-drop repeat walks keep Stage-3 CPU low even on 80,000+ hits (`16S`), while `jam screen` flips the index completely for metagenome-vs-catalog screening.

---

## Seeding and the overflow tier

Each indexed unit in jam-rs is called an *entry*: one FASTA file by default, or one FASTA record with `--singleton`. `jam search` refers to indexed entries as *assemblies*; `jam screen` refers to indexed targets as *entries* and the streamed input files as *assemblies*.

### Canonical minimizers and block prefix/suffix windowing

Indexing every k-mer across 400,000+ assemblies would require tens of terabytes. Instead, jam-rs samples canonical **minimizers**, the sliding-window fingerprinting scheme introduced in `Winnowing` (Schleimer et al., 2003) and Roberts et al. (2004), and widely used in `minimap2` (Li, 2018), `Kraken 2` (Wood et al., 2019), and `MashMap`.

Input contigs are scanned in 32-byte AVX2 chunks to isolate clean `A/C/G/T` runs. Each k-mer is 2-bit encoded, canonicalized against its reverse complement, and hashed to 64 bits with `jamhash`.

To find the leftmost minimum hash in every sliding window of `w` k-mers, `StreamingMinimizer` uses the **fixed-block prefix/suffix (two-stack) sliding-window minimum** algorithm. This technique originated in image filtering (van Herk, 1992; Gil & Werman, 1993), was formalized for general stream aggregation as Two-Stacks (Tangwongsan et al., 2015), and was recently popularized for high-speed genomic minimizers by `simd-minimizers` (Groot Koerkamp & Martayan, 2025):

1. Incoming hashes fill a fixed `w`-element buffer `ring[0..w]` while updating a running `prefix_min`.
2. Once every `w` items (`start_block`, marked `#[cold]`), a backward sweep computes `suffix_min[s] = min(ring[s..w])`.
3. For every window straddling the block boundary, the minimum is `min(suffix_min[next_slot], prefix_min)`: one comparison per k-mer, L1-resident, with zero per-run allocations and no deque pointer branches.

Assembly indexes default to `k = 25, w = 100`. That cuts seed count by ~50x while guaranteeing at least one seed inside every continuous `w + k - 1 = 124` bp match.

Singleton indexes for `jam screen` default to denser seeds (`k = 21, w = 10`). Because a plasmid or AMR catalog is small compared to 400,000 genomes, denser seeds stay compact and raise sensitivity on short genes.

### Entropy salting for low-complexity DNA

Homopolymers and dinucleotide repeats distort ordinary minimizers. If a simple repeat hashes low, it wins every surrounding window and dumps millions of locations into one index bucket.

Shannon entropy (Shannon, 1948) is widely used to filter low-complexity k-mers in tools such as `BBDuk`, `KrakenUniq`, and `Kmask`, which typically discard or hard-mask low-entropy k-mers. Simply dropping them has a drawback: repeat-rich queries lose all seeds across those regions.

jam-rs adapts entropy filtering into **entropy salting** (a jam-rs-specific design). Rather than computing floating-point logarithms per k-mer, `Seeder` precomputes a `(k + 1)^3` bitset at startup. During indexing, bit-parallel `count_ones` on the 2-bit k-mer extracts `(count_A, count_C, count_G)` in a few integer instructions and checks the `1.0`-bit Shannon entropy threshold in `O(1)`.

K-mers below `1.0` bit never enter normal minimizer windows. Instead, contiguous low-complexity runs feed a second `StreamingMinimizer` whose emitted hashes are XORed with a fixed salt. On the query side, any k-mer below `1.0` bit gets the same salt, so low-complexity tracts still match each other in a separate hash namespace without polluting normal buckets.

### Why the overflow tier exists

Every stored seed is placed into one of two 44-bit tiers based on the top 4 bits of its 64-bit `jamhash` (`hash >> 60`).

When a minimizer picks the smallest of `w = 100` uniform 64-bit hashes, the winner is almost always small. The probability that its top 4 bits are all zero (`hash >> 60 == 0`) is:

```text
1 - (15 / 16)^100 = 99.84%
```

Query lookups behave the opposite way. To stay sensitive under substitutions and indels, `jam search` looks up every query k-mer plus mismatch and indel neighbors rather than taking minimizers. Those probes land uniformly across the 64-bit space, so **15 out of 16 (93.75%)** have `hash >> 60 != 0`.

Threshold sketches such as FracMinHash (`sourmash`, Irber et al., 2022) and bottom-k sketches (`Mash`, Ondov et al., 2016) exploit hash ceilings by discarding hashes above a threshold. jam-rs cannot simply drop `hash >> 60 != 0` seeds, because its worst-case `--max-miss` guarantee requires at least one indexed seed in every `w + k - 1` bp span.

High-hash minimizers legitimately occur in short clean runs between `N`s, rare windows whose minimum exceeds `2^60`, and salted low-complexity runs. Splitting stored seeds into two tiers (a core jam-rs design) bridges minimizers and FracMinHash, keeping both the window guarantee and 15/16 query rejection:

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

Skipping high-frequency terms early is standard in web search engines (`Lucene`, WAND; Broder et al., 2003) and in `minimap2`'s `-f` high-occurrence minimizer filter. jam-rs adapts this by *deferring* rather than discarding frequent seeds and folding them back in for Stage-1 survivors, so conserved loci never lose seed support.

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

Normal k-mers pass into dynamic-programming colinear chaining (`max_gap = 5,000` bp, `min_anchors = 3`, or single-anchor chains on queries up to `1,000` bp). This adopts the seed-and-chain formulation of `minimap2` (Li, 2018), also used in `Winnowmap` and `Unimap`. Chaining buffers cap at `64 MiB` per window so repetitive windows cannot explode memory.

When a k-mer occurs too often in the query (above the per-window `anchor_budget` cutoff) or a circular repeat lands on many diagonals at once, anchor pairs grow quadratically and stall chaining. Those k-mers bypass chaining and run through **dense diagonal walks**:

1. **Match-start filtering**: Only positions where the immediately preceding base differs from the query start a walk. Long identical runs therefore emit one start instead of thousands.
2. **X-drop ungapped extension**: Starts sort by `(strand, diagonal)` (modulo `query_length` for `--circular`) and extend ungapped with **X-drop**, the classic hit-extension technique from `BLAST` (Altschul et al., 1990, 1997), also used in `LAST` and `MMseqs2`. Each copy of a repeat becomes one walk on its own diagonal.
3. **Nearest-neighbor gap joining**: Short walks separated by divergent sequence link to their nearest walk on each side. Only the divergent gaps between linked walks are aligned, sharing results through a bounded 32-shard lock-striped gap cache.
4. **Envelope containment pruning (`StrandBoxes`)**: When walks require gapped re-alignment, previously solved optimal DP boxes (`DenseOptimum`) are indexed in 32-box bounding envelopes with monotonic prefix maxima. Any later walk whose search box falls inside an already-solved optimum skips redundant alignment in `O(log K)`.

### Dual SIMD alignment kernels and checkpointed traceback

Base-level alignment uses exact affine-gap scoring (`+2` match, `-3` mismatch, `-5` gap open, `-1` gap extend) split across two complementary kernels depending on whether the endpoints are free or fixed.

#### Rebased 16-lane AVX2 Gotoh DP

Local chain extensions and drifting chains (`max_drift = 1,024`) run banded 3-state affine-gap DP (Gotoh, 1982), the standard recurrence behind `BLAST`, `minimap2` (`ksw2`), and `Parasail`.

Like anti-diagonal SIMD implementations in `Farrar` (2007) and `libgaba`/`ksw2` (Suzuki & Kasahara, 2018), jam-rs evaluates cells along anti-diagonal wavefronts so all cells in a wave are independent. Where `ksw2` packs narrow `i8` *cell-to-cell differences*, jam-rs adapts the approach with 16 `i16` *offsets* per 256-bit AVX2 register (`Offset16`) relative to a moving scalar `base`:

```text
true_score(cell) = base + offset_i16(cell)   (16 lanes per AVX2 register = 2x i32 width)

Wave max > +24,000  --> shift base UP   so max settles at +8,000
Wave max <  +4,000  --> shift base DOWN (while base > 0)
Offset   < -30,000  --> mark violation  --> rerun pass in exact 8-lane i32 AVX2
```

Unreachable or zeroed cells far below the base saturate to `i16::MIN`. Because any violation triggers an automatic 8-lane `i32` rerun, the `i16` fast path is guaranteed bit-identical to scalar `i32` DP while running at twice the SIMD width.

#### Checkpointed traceback

Holding full traceback tables for long windows would allocate gigabytes. jam-rs caps resident traceback cells at `4,000,000` per pass and stores periodic wave checkpoints.

During traceback, segments beyond the resident window recompute forward from the nearest checkpoint. This uses the space-time divide-and-conquer principle of Hirschberg (1975) and Myers & Miller (1988) (also used in memory-bounded aligners such as `BiWFA`; Marco-Sola et al., 2023), keeping peak alignment RAM flat regardless of contig length.

#### Exact AVX2 Wavefront Alignment (WFA)

For fixed-end global gaps between anchors or joined walks, sequences are usually very similar. Running banded Gotoh DP still visits `O(n * band)` cells even when only a handful of edits separate the two sides.

jam-rs therefore adopts exact affine-gap **Wavefront Alignment** (Marco-Sola et al., 2021, `WFA2-lib`), widely used in pangenome aligners (`pggb`, `vg`). WFA advances wavefronts indexed by edit penalty `s` using longest-common-prefix jumps along diagonals, taking `O(n * s)` time instead of `O(n * m)`.

Wavefronts with diagonal span `>= 16` dispatch 8-lane AVX2 transition loops. When a gap is heavily diverged and exceeds penalty `512`, jam-rs switches back to banded DP so worst-case runtime stays bounded.

#### Iterative window expansion

Fetching full megabase contigs upfront would defeat Stage-2 windowing, yet fixed window padding can clip long matches. Whenever a chain or alignment hits a window cut edge with query bases still unaligned, jam-rs doubles the window outward in rounds until nothing is truncated.

### Ruzzo-Tompa stretch trimming and four-tier mosaic decision

#### Exact maximal-scoring segments (Ruzzo & Tompa, 1999)

Alignments often extend a few noisy bases past a true boundary or bridge two conserved domains across an unrelated insertion. Naive end-trimming or fixed sliding windows miss nested high-identity stretches.

To trim alignments to maximal local stretches meeting `--stretch-identity` `I` (default: `--identity`) and `--stretch-length` (default `40`), jam-rs adapts the linear-time maximal-scoring segment algorithm of **Ruzzo and Tompa (1999)**, used in compositional segmentation and homology scoring:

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

Low-complexity query stretches are flagged with **DUST** masking (`sdust`, Morgulis et al., 2006), using the same 64-bp window and score limit `20` as `NCBI BLAST` and `minimap2`. Instead of hard-masking seeds out of alignments, jam-rs counts masked bases toward coverage and identity inside real hits while requiring at least half of required coverage from unmasked normal bases.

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

Every section layout targets small range reads and compact memory, drawing on inverted-index compression from search engines and colored k-mer indexes:

- **Fixed-size bucketed pages**: Both tiers split 44-bit keys across `2^bucket_bits` buckets (`8 <= bucket_bits <= 28`), leaving at least 16 check bits per seed. Packing buckets onto fixed `64 KiB` pages means a single range read fetches a whole bucket without spilling across adjacent pages.
- **Hybrid Elias-Fano checks (Sections 0 and 1)**: Sorted check values use **Elias-Fano coding** (Fano, 1971; Elias, 1974), the monotone list encoding used in search engines (`PISA`), graph compressors (`WebGraph`), and k-mer indexes (`Fulgor`, `SSHash`). Each check splits into unary high bits and fixed-width low bits; lookups jump directly to the target high-bit group, scanning linearly for `< 8` items and switching to binary search at `>= 8`.
- **Escape-patched color IDs**: Bucket color-set IDs adapt exception patching from **PForDelta** (Zukowski et al., 2006), widely used in columnar engines (`Apache Parquet`, `DuckDB`, `ClickHouse`) and posting lists. Each bucket chooses the space-optimal bit width `w` jointly with `escapes` outliers: values below `(1 << w) - escapes` pack inline in `w` bits, while rare large IDs index into a compact 1-to-4-byte little-endian escape table so outliers never widen normal seeds.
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
- **Cluster-wide Stage-3 work stealing**: Biological queries often cluster in one taxonomic shard (for example, all genomes of one species landing on one peer), creating straggler skew much like skewed partitions in distributed SQL engines (`Trino`, `Spark`). Extending work stealing (Blumofe & Leiserson, 1999) across network peers, busy shards offer Stage-3 alignment tasks through the coordinator to idle nodes, which run them on a dedicated `steal_pool` with cached `PreparedQuery` tables.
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

## What is established, adapted, or new

Most components in jam-rs build on well-tested ideas from bioinformatics, search engines, and storage systems. The table below separates established algorithms, jam-rs adaptations, and parts that are specific to jam-rs:

| Component | Status | Lineage / Used elsewhere | What jam-rs changes or adds |
| --- | --- | --- | --- |
| Canonical minimizers + block prefix/suffix queue | Established | `Winnowing`, `minimap2`, `Kraken 2`, `simd-minimizers`, Two-Stacks | Fixed L1-resident `ring`/`suffix_min` buffers with AVX2 ACGT scanning |
| Entropy salting (`< 1.0` bit) | Adapted / jam-rs | Shannon entropy filtering (`BBDuk`, `KrakenUniq`, `Kmask`) | O(1) `(k+1)^3` bitset lookup; salts low-complexity minimizers into a separate namespace instead of dropping them |
| Two-tier Main + Bloom-guarded Overflow split | New in jam-rs | Bridges minimizers (`minimap2`) and FracMinHash (`sourmash`) | Exploits `1 - (15/16)^100 = 99.84%` to reject 15/16 query probes in RAM while keeping the `w + k - 1` gap bound and 48 effective bits in 44 stored bits |
| Explicit `--max-miss` model + `CoverageBound` | New in jam-rs | Probabilistic sensitivity planning | Exact hypergeometric DP over disjoint blocks (`[R, 2R - 1]`), 4-level adaptive neighbor lookup, and monotonic query-only gap pruning |
| Frequent-seed deferral | Adapted | `Lucene`/WAND posting skipping, `minimap2 -f` | Defers rather than drops high-frequency seeds, folding them back in for Stage-1 survivors |
| Colinear chaining + X-drop repeat walks | Adapted | `minimap2` chaining, `BLAST`/`LAST`/`MMseqs2` X-drop | Match-start filtering, nearest-neighbor gap joining with 32-shard cache, and `StrandBoxes` `O(log K)` containment pruning |
| Rebased 16-lane `i16` AVX2 Gotoh DP | Adapted | Gotoh (1982), Farrar (2007), `ksw2` difference DP | Uses `i16` offsets from a moving scalar wave base (`Offset16`) with automatic exact `i32` fallback, plus 4M-cell checkpointed traceback |
| 8-lane AVX2 Wavefront Alignment (WFA) | Established | `WFA2-lib`, `pggb`, `vg` | Dispatched on fixed-end gaps with banded-DP fallback above penalty `512` |
| Exact Ruzzo-Tompa cuts + 4-tier mosaic + DUST | Adapted | Ruzzo & Tompa (1999), `BLAST`/`minimap2` `sdust` | `10^9`-scaled `i128` exact identity cuts, 4-tier fallback rescuing shadowed full copies, >= 50% unmasked coverage rule |
| Elias-Fano, PForDelta escapes, colored sets, split-block Bloom | Established | `PISA`, `Fulgor`, `Themisto`, `Parquet`, `DuckDB`, `RocksDB` | Combined onto fixed 64 KiB lazily CRC-checked pages for single-request remote reads |
| S3 engine, Part-1-last resharding, peer Stage-3 work stealing | Adapted / jam-rs | `DuckDB`/`ClickHouse` S3 coalescing, `CacheLib`/`foyer`, Cilk work stealing | Zero-`HEAD` ETag-bound handles, header-first warming, zero-temp-file multipart resharding, QUIC (`iroh`) peer stealing |
| Inverted `jam screen` + `.jamfilter` | New in jam-rs | Reverse catalog screening over the same Stage 2/3 engine | Shared `mmap` split-block Bloom filter, multi-pool 16-thread scaling, reusable scratch tables, `--closest-margin` attribution |

---

## References

### Seeding, sketching, and sliding-window algorithms

- **Shannon, C. E. (1948).** A mathematical theory of communication. *The Bell System Technical Journal*, 27(3), 379-423. [doi:10.1002/j.1538-7305.1948.tb01338.x](https://doi.org/10.1002/j.1538-7305.1948.tb01338.x)
- **Schleimer, S., Wilkerson, D. S., & Aiken, A. (2003).** Winnowing: Local algorithms for document fingerprinting. *Proceedings of ACM SIGMOD 2003*, 76-85. [doi:10.1145/872757.872770](https://doi.org/10.1145/872757.872770)
- **Roberts, M., Hayes, W., Hunt, B. R., Mount, S. M., & Yorke, J. A. (2004).** Reducing storage requirements for biological sequence comparison. *Bioinformatics*, 20(18), 3363-3369. [doi:10.1093/bioinformatics/bth408](https://doi.org/10.1093/bioinformatics/bth408)
- **van Herk, M. (1992).** A fast algorithm for local minimum and maximum filters on rectangular and octagonal kernels. *Pattern Recognition Letters*, 13(7), 517-521. [doi:10.1016/0167-8655(92)90069-C](https://doi.org/10.1016/0167-8655(92)90069-C)
- **Gil, J., & Werman, M. (1993).** Computing 2-D min, median, and max filters. *IEEE Transactions on Pattern Analysis and Machine Intelligence*, 15(5), 504-507. [doi:10.1109/34.211471](https://doi.org/10.1109/34.211471)
- **Tangwongsan, K., Hirzel, M., Schneider, S., & Wu, K.-L. (2015).** General incremental sliding-window aggregation. *Proceedings of the VLDB Endowment*, 8(7), 702-713. [doi:10.14778/2752939.2752940](https://doi.org/10.14778/2752939.2752940)
- **Ondov, B. D., Treangen, T. J., Melsted, P., Mallonee, A. B., Bergman, N. H., Koren, S., & Phillippy, A. M. (2016).** Mash: fast genome and metagenome distance estimation using MinHash. *Genome Biology*, 17, 132. [doi:10.1186/s13059-016-0997-x](https://doi.org/10.1186/s13059-016-0997-x)
- **Wood, D. E., Lu, J., & Langmead, B. (2019).** Improved metagenomic analysis with Kraken 2. *Genome Biology*, 20, 257. [doi:10.1186/s13059-019-1891-0](https://doi.org/10.1186/s13059-019-1891-0)
- **Irber, L., Brooks, P. T., Reiter, T., Pierce-Ward, N. T., Hera, M. R., Koslicki, D., & Brown, C. T. (2022).** Lightweight compositional analysis of metagenomes with FracMinHash and minimum metagenome covers. *bioRxiv*. [doi:10.1101/2022.01.11.475838](https://doi.org/10.1101/2022.01.11.475838)
- **Groot Koerkamp, R., & Martayan, I. (2025).** SimdMinimizers: Computing random minimizers, fast. *Symposium on Experimental Algorithms (SEA 2025)*, LIPIcs. [doi:10.4230/LIPIcs.SEA.2025.20](https://doi.org/10.4230/LIPIcs.SEA.2025.20)

### Sequence alignment, segmentation, and masking

- **Altschul, S. F., Gish, W., Miller, W., Myers, E. W., & Lipman, D. J. (1990).** Basic local alignment search tool. *Journal of Molecular Biology*, 215(3), 403-410. [doi:10.1016/S0022-2836(05)80360-2](https://doi.org/10.1016/S0022-2836(05)80360-2)
- **Altschul, S. F., Madden, T. L., Schäffer, A. A., Zhang, J., Zhang, Z., Miller, W., & Lipman, D. J. (1997).** Gapped BLAST and PSI-BLAST: a new generation of protein database search programs. *Nucleic Acids Research*, 25(17), 3389-3402. [doi:10.1093/nar/25.17.3389](https://doi.org/10.1093/nar/25.17.3389)
- **Gotoh, O. (1982).** An improved algorithm for matching biological sequences. *Journal of Molecular Biology*, 162(3), 705-708. [doi:10.1016/0022-2836(82)90398-9](https://doi.org/10.1016/0022-2836(82)90398-9)
- **Hirschberg, D. S. (1975).** A linear space algorithm for computing maximal common subsequences. *Communications of the ACM*, 18(6), 341-343. [doi:10.1145/360825.360861](https://doi.org/10.1145/360825.360861)
- **Myers, E. W., & Miller, W. (1988).** Optimal alignments in linear space. *CABIOS (Bioinformatics)*, 4(1), 11-17. [doi:10.1093/bioinformatics/4.1.11](https://doi.org/10.1093/bioinformatics/4.1.11)
- **Farrar, M. (2007).** Striped Smith-Waterman speeds database searches six times over other SIMD implementations. *Bioinformatics*, 23(2), 156-161. [doi:10.1093/bioinformatics/btl582](https://doi.org/10.1093/bioinformatics/btl582)
- **Suzuki, H., & Kasahara, M. (2018).** Introducing difference recurrence relations for faster semi-global alignment of long sequences. *BMC Bioinformatics*, 19(Suppl 1), 45. [doi:10.1186/s12859-018-2014-8](https://doi.org/10.1186/s12859-018-2014-8)
- **Li, H. (2018).** Minimap2: pairwise alignment for nucleotide sequences. *Bioinformatics*, 34(18), 3094-3100. [doi:10.1093/bioinformatics/bty191](https://doi.org/10.1093/bioinformatics/bty191)
- **Marco-Sola, S., Moure, J. C., Moreto, M., & Espinosa, A. (2021).** Fast gap-affine pairwise alignment using the wavefront algorithm. *Bioinformatics*, 37(4), 456-463. [doi:10.1093/bioinformatics/btaa777](https://doi.org/10.1093/bioinformatics/btaa777)
- **Marco-Sola, S., Eizenga, J. M., Guarracino, A., Paten, B., Garrison, E., & Moreto, M. (2023).** Optimal gap-affine alignment in O(s) space. *Bioinformatics*, 39(2), btad074. [doi:10.1093/bioinformatics/btad074](https://doi.org/10.1093/bioinformatics/btad074)
- **Ruzzo, W. L., & Tompa, M. (1999).** A linear time algorithm for finding all maximal scoring subsequences. *Proceedings of ISMB 1999*, 234-241.
- **Morgulis, A., Gertz, E. M., Schäffer, A. A., & Agarwala, R. (2006).** A fast and symmetric DUST implementation to mask low-complexity DNA sequences. *Journal of Computational Biology*, 13(5), 1028-1040. [doi:10.1089/cmb.2006.13.1028](https://doi.org/10.1089/cmb.2006.13.1028)

### Compressed indexes, Bloom filters, and search systems

- **Fano, R. M. (1971).** On the number of bits required to implement an associative memory. *MIT Project MAC Memorandum 61*.
- **Elias, P. (1974).** Efficient storage and retrieval by content and address of static files. *Journal of the ACM*, 21(2), 246-260. [doi:10.1145/321812.321820](https://doi.org/10.1145/321812.321820)
- **Broder, A. Z., Carmel, D., Herscovici, M., Soffer, A., & Zien, J. (2003).** Efficient query evaluation using a two-level retrieval process (`WAND`). *Proceedings of ACM CIKM 2003*, 426-434. [doi:10.1145/956863.956944](https://doi.org/10.1145/956863.956944)
- **Zukowski, M., Héman, S., Nes, N., & Boncz, P. (2006).** Super-scalar RAM-CPU cache compression (`PForDelta`). *Proceedings of IEEE ICDE 2006*, 59. [doi:10.1109/ICDE.2006.150](https://doi.org/10.1109/ICDE.2006.150)
- **Putze, F., Sanders, P., & Singler, J. (2009).** Cache-, hash-, and space-efficient Bloom filters. *ACM Journal of Experimental Algorithmics*, 14, Article 4. [doi:10.1145/1498698.1594230](https://doi.org/10.1145/1498698.1594230)
- **Ottaviano, G., & Venturini, R. (2014).** Partitioned Elias-Fano indexes. *Proceedings of ACM SIGIR 2014*, 273-282. [doi:10.1145/2600428.2609615](https://doi.org/10.1145/2600428.2609615)
- **Pibiri, G. E., & Venturini, R. (2021).** Techniques for inverted index compression. *ACM Computing Surveys*, 53(6), 125. [doi:10.1145/3415148](https://doi.org/10.1145/3415148)
- **Alanko, J. N., Vuohtoniemi, J., Mäklin, T., & Puglisi, S. J. (2023).** Themisto: a scalable colored k-mer index for sensitive pseudoalignment against hundreds of thousands of bacterial genomes. *Bioinformatics*, 39(Suppl 1), i260-i269. [doi:10.1093/bioinformatics/btad233](https://doi.org/10.1093/bioinformatics/btad233)
- **Fan, J., Khan, J., Singh, N. P., Pibiri, G. E., & Patro, R. (2024).** Fulgor: a fast and compact k-mer index for large-scale matching and color queries. *Algorithms for Molecular Biology*, 19, 3. [doi:10.1186/s13015-024-00251-9](https://doi.org/10.1186/s13015-024-00251-9)
- **Steinegger, M., & Söding, J. (2017).** MMseqs2 enables sensitive protein sequence searching for the analysis of massive data sets. *Nature Biotechnology*, 35(11), 1026-1028. [doi:10.1038/nbt.3988](https://doi.org/10.1038/nbt.3988)
- **Shen, W., Lees, J. A., & Iqbal, Z. (2025).** Efficient sequence alignment against millions of prokaryotic genomes with LexicMap. *Nature Biotechnology*. [doi:10.1038/s41587-025-02812-8](https://doi.org/10.1038/s41587-025-02812-8)
- **Blumofe, R. D., & Leiserson, C. E. (1999).** Scheduling multithreaded computations by work stealing. *Journal of the ACM*, 46(5), 720-748. [doi:10.1145/324133.324234](https://doi.org/10.1145/324133.324234)
- **Rust infrastructure**: `jamhash` (64-bit bijective k-mer hashing), `foyer` (hybrid RAM/disk block cache), `OpenDAL` (S3 byte-range I/O), and `iroh` (Ed25519-authenticated peer-to-peer QUIC networking).
