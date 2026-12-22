<!-- Design decisions, algorithms, file formats, S3 caching, serving, and resharding in jam-rs. -->
<!-- Copyright (c) 2023-2026 Sebastian Beyvers -->
<!-- SPDX-License-Identifier: MIT -->

# jam-rs Architecture and Algorithms

When searching hundreds of thousands of genome or metagenome assemblies, storage I/O dominates runtime long before alignment does. Reading full assemblies from disk, network storage, or S3 does not fit on ordinary hardware (8 cores, 16 GiB RAM), and indexing every k-mer explodes storage.

**jam-rs** (*just another minimizer*) is built around one goal: read as few bytes as possible while returning exact base-level alignments with a controlled miss probability. Each layer below cuts disk reads and CPU work early before base-level alignment runs.

See [README.md](README.md) for installation and CLI usage, and [BENCHMARKS.md](BENCHMARKS.md) for measured performance and accuracy.

## Contents

- [Why jam-rs is faster than other tools](#why-jam-rs-is-faster-than-other-tools)
- [Seeding and the overflow tier](#seeding-and-the-overflow-tier)
- [The three stages of `jam search`](#the-three-stages-of-jam-search)
- [Stage 3 alignment and decision algorithms](#stage-3-alignment-and-decision-algorithms)
- [Flipping the index for `jam screen`](#flipping-the-index-for-jam-screen)
- [Sensitivity and `--max-miss`](#sensitivity-and---max-miss)
- [Similarity ordering and cross-shard partitioning](#similarity-ordering-and-cross-shard-partitioning)
- [On-disk index format (`.jam`)](#on-disk-index-format-jam)
- [Packed sequences, delta clusters, slot packs, and screen filters](#packed-sequences-delta-clusters-slot-packs-and-screen-filters)
- [S3 storage, caching, and warming](#s3-storage-caching-and-warming)
- [Distributed search servers (`jam serve`)](#distributed-search-servers-jam-serve)
- [Streaming resharding (`jam index reshard`)](#streaming-resharding-jam-index-reshard)
- [Algorithmic lineage and novelty](#algorithmic-lineage-and-novelty)
- [References](#references)

---

## Why jam-rs is faster than other tools

On 8 physical cores and 16 GiB RAM with cold network storage, jam-rs builds indexes 20x to 45x faster than `LexicMap` and searches 3x to 950x faster than `LexicMap`, `megablast`, and `minimap2` at matched accuracy (see [BENCHMARKS.md](BENCHMARKS.md)). Each comparator spends most of its time reading index and sequence data that jam-rs never touches:

- **Why `minimap2` slows down at database scale**: `minimap2` builds an uncolored flat minimizer table designed for RAM-resident reference genomes. Across 1,000+ assemblies inside a 16 GiB budget, it must split into multipart indexes (`-I 1500M`, ~793 GB on `n1000`) and stream hundreds of gigabytes off storage on every query.
- **Why `megablast` slows down**: `BLAST` scans dense lookup tables and large sequence volumes without a colored minimizer funnel, reading gigabytes of index and database blocks and saturating OS page cache on cold storage.
- **Why `LexicMap` builds larger and reads more**: `LexicMap` (Shen et al., 2025) indexes variable-length prefixes across 20,000 lexicographic masks, producing a ~971 GB GTDB index in 10 h 21 min (~258 GB on `n1000` in 3 h 38 min). Queries must probe across mask partitions and materialize larger candidate sets (`5.5-6.5 GiB` RSS on GTDB `Plasmid` and `16S`).

jam-rs avoids that overhead through six design choices:

1. **Query filtering in RAM**. The rank gate (`--gate-ranks`, default `1024` of 8,192 ranks) sends most selected seeds to the Main tier. Most query k-mers instead go through the in-memory Bloom filter for Overflow, which can reject them before any disk or S3 read.
2. **Compact similarity-ordered indexes**: Open-closed mod-minimizers (`k = 25, w = 90`), automatic similarity ordering (`--order similarity`), compressed sorted seed buckets on pages with trailing bucket-start tables, escape-patched color IDs, implicit singletons, and deduplicated zstd-6 `locator_sets` (Section 9) build compact single-pass indexes with no multi-mask suffix sorting.
3. **Reference-delta, slot-pack, and Markov-rANS sequence storage**: Whole-entry split-tile delta clusters compress clonal bacterial isolates and related plasmids (7.52x smaller total index on 5,000 AllTheBacteria assemblies and 1.48x smaller on 100k plasmids vs. `0.11.0`), multi-contig metagenome slot packs deduplicate conserved contigs across samples, and gated Markov-rANS coding shrinks standalone sequences whenever it saves at least 1/16. On 100 SPIRE metagenomes, seed and sequence compression together save 666 MB vs. `0.11.0` (about 257 MB of `.jam` and 409 MB of `.jamseq`).
4. **Megabytes read instead of gigabytes**: The three-stage funnel drops >99% of entries in Stage 1 (Sketch), narrows the rest to located seed bins in Stage 2 (Locate), and reads only touched 4 KiB frames, 32,768-base delta tiles (8 KiB at 2 bits per base), or lazy directory pages in Stage 3. On local disk, cold `.jam` reads go through batched `io_uring` without an eager `mmap`, while Stage-3 `.jamseq` reads borrow from a lazy `MADV_RANDOM` mapping whose ranges `posix_fadvise` requests first (on Linux ZFS, `.jamseq` skips `mmap` too and reads through `io_uring` or `pread`); Ceph and S3 use latency-tiered coalescing.
5. **Adaptive lookup depth (`--max-miss`)**: High-identity or long queries run cheap exact lookups (Level 0) and only pay for mismatch or indel neighbors when a short or divergent query mathematically needs them.
6. **Dual SIMD alignment kernels and inverted screening**: Rebased 16-lane AVX2 Gotoh DP (`Offset16`), 8-lane AVX2 WFA (`O(n * s)` on near-identical gaps), and X-drop repeat walks keep Stage-3 CPU low even on 80,000+ hits (`16S`), while `jam screen` flips the index completely for metagenome-vs-catalog screening.

---

## Seeding and the overflow tier

Each indexed unit in jam-rs is called an *entry*: one FASTA file by default, or one FASTA record with `--singleton`. `jam search` refers to indexed entries as *assemblies*; `jam screen` refers to indexed targets as *entries* and the streamed input files as *assemblies*.

### Open-closed mod-minimizers and the block scanner

Indexing every k-mer across 400,000+ assemblies would require tens of terabytes. Instead, jam-rs samples canonical k-mers with a window scheme: in every window of `w` consecutive k-mers at least one is a seed, as with the **minimizers** of `Winnowing` (Schleimer et al., 2003) and Roberts et al. (2004) used in `minimap2` (Li, 2018) and `Kraken 2` (Wood et al., 2019). The order inside a window follows the **open-closed mod-minimizer** (Groot Koerkamp & Pibiri, 2024; Groot Koerkamp, Liu, & Pibiri, 2025) built on open and closed syncmers (Edgar, 2021), which gives fewer seeds than random minimizers at the same window guarantee.

Input contigs are scanned in 32-byte AVX2 chunks to isolate clean `A/C/G/T` runs, and each clean block is converted to 2-bit base codes. Every canonical 7-mer gets a rank (7-mers ordered by `jamhash`), shared by its reverse complement so both strands select alike; full k-mers are hashed with `jamhash` lazily, only where an order needs it (exact ties, low-complexity k-mers), and every seed is keyed by its exact canonical k-mer (see below).

A window is ordered by its **anchors**: the whole k-mer when `k <= w`, else its `7 + (k - 7) mod w` bases at a multiple of `w` from the k-mer start, so the anchor that wins a window lies inside the k-mer it selects. An anchor is *open* when its least 7-mer rank lies alone at its middle, *closed* when it lies at either end, and otherwise neither; it orders by that class, then by its least rank, its `jamhash` and its canonical code. The scanner works on blocks of 4,096 windows: it ranks the 7-mers through a lookup table, finds the least rank around each anchor and the least anchor of each window with doubling sliding minima (the van Herk/Gil-Werman idea, as in `simd-minimizers`, Groot Koerkamp & Martayan, 2025), and classifies 16 anchors per AVX2 step. Exact ties fall back to a short queue by `jamhash` and position. K-mers below the entropy limit yield to the others in a window (see below).

Assembly indexes default to `k = 25, w = 90`. On the fixed random sequence used for planning, this selects about one seed per 50 bases, close to the density of standard minimizers with a window of 100. Every run of `w + k - 1 = 114` unambiguous bases contains at least one seed.

Singleton indexes for `jam screen` default to `k = 21, w = 8`. This gives short targets a denser set of seeds, with at least one in every 28 unambiguous bases.

### Low-complexity DNA and the entropy limit

Homopolymers and dinucleotide repeats distort ordinary minimizers. If a simple repeat hashes low, it wins every surrounding window and dumps millions of locations into one index bucket.

Shannon entropy (Shannon, 1948) is widely used to filter low-complexity k-mers in tools such as `BBDuk`, `KrakenUniq`, and `Kmask`, which typically discard or hard-mask low-entropy k-mers. Simply dropping them has a drawback: repeat-rich queries lose all seeds across those regions.

jam-rs keeps such k-mers but moves them aside (a jam-rs-specific design). Rather than computing floating-point logarithms per k-mer, `Seeder` precomputes a `(k + 1)^3` bitset at startup. During indexing, rolling base counts packed in one 32-bit word track `(count_A, count_C, count_G)` in two additions per base and check the `1.0`-bit Shannon entropy threshold in `O(1)` without hashing the k-mer (queries use bit-parallel `count_ones` on each 2-bit k-mer).

K-mers below `1.0` bit yield to the others: a window that holds any k-mer above the limit selects one of those (when the anchor is the whole k-mer, low k-mers take an anchor order above every other). Only a full window of `w` low k-mers, or a clean run of only low k-mers shorter than one window, gets a seed of its own from a second `StreamingMinimizer` (a two-stack prefix/suffix minimum). A k-mer below `1.0` bit never opens the rank gate, on the index and the query side alike, so with a gate these seeds always lie in the Overflow tier: low-complexity tracts still match each other by their exact keys without crowding Main buckets, and every `w + k - 1` bp window keeps a seed.

### Why the two-tier Main and Bloom-guarded Overflow architecture exists

The reference stores sparse minimizers to keep the index compact. A single substitution in a window of 90 k-mers can change which k-mer wins. Looking up only query minimizers could therefore miss an unchanged reference seed.

Instead, `jam search` probes **every** valid 25-mer start along the query. When a gene is short or diverged from the reference, exact 25-mers can all contain mutations, so `jam search` also probes **mismatch neighbors** of each query 25-mer:

- **1-mismatch neighbors (Level 1)**: every 25-mer formed by changing any single position of the query 25-mer to one of the other 3 DNA bases (`A/C/G/T`), giving `3 * 25 = 75` single-substitution variants plus the original exact 25-mer (`76` probes per query position).
- **2-mismatch neighbors (Level 2)**: Level 1 plus every 25-mer formed by changing any pair of positions to other bases (`C(25, 2) * 3^2 = 300 * 9 = 2,700` two-substitution variants), giving `1 + 75 + 2,700 = 2,776` probes per query position.

For a single 1,300 bp gene (`SecY`) under Level 2, probing every position with all 2-mismatch neighbors generates ~3.5 million probe keys. In a standard single-tier hash table, almost all 3.5 million probes do not exist in the index, yet every one maps to a random bucket across tens of gigabytes of cold sketch pages and triggers massive wasted I/O.

Putting a Bloom filter in front of the entire index does not solve this at archive scale: guarding billions of unique minimizers across GTDB or tens of billions across AllTheBacteria at 14 bits/seed would require tens of gigabytes of RAM before a single query runs.

jam-rs avoids both costs with a **rank gate** of `T` ranks (`--gate-ranks`, default `T = 1024` of the 8,192 ranks). With `k <= w`, a k-mer opens the gate when it passes the entropy limit and its anchor is open with a least 7-mer rank below `T`. That splits the index into **two tiers**, told apart by a tag in bit 63 of each seed key.

- **Main tier** holds the seeds that open the gate. The window order favors open anchors with low ranks, so most windows select one.
- **Overflow tier (tag bit set)**: Holds the remaining seeds (windows without an open anchor below the gate) and every seed below the entropy limit, which takes the Overflow tier first even when its anchor would open the gate.

A query probes every k-mer and any requested neighbors. A probe reaches the Main tier only if its middle 7-mer ranks below the gate and the k-mer meets the anchor and entropy conditions.

The default `T = 1024` is the largest gate that fits a 10-bit rank. Raising the gate from 768 to 1024 moves more seeds into Main and reduces the size of the Overflow Bloom filter. The selected positions and strands stay the same. A larger gate also sends more queries to Main. Set `--gate-ranks` from 1 to 8,192 at build time. With `k > w` (the `w = 8` singleton default) there is no gate and every key lies in Main.

Why not discard the Overflow seeds, as threshold sketches like FracMinHash (`sourmash`, Irber et al., 2022) or bottom-k MinHash (`Mash`, Ondov et al., 2016) do? Dropping them would break the worst-case `w + k - 1` window guarantee behind `--max-miss`. They appear in three real places: short clean DNA runs bounded by `N` bases in draft assemblies (where fewer than `w` k-mers compete), the small tail of full `w = 90` windows without an open anchor below the gate (still millions of real loci across 400,000+ genomes), and low-complexity seeds below the entropy limit.

Keeping that tail in a separate **Bloom-guarded Overflow tier** preserves the window bound while keeping RAM low. Because Overflow holds a small share of the seeds, a resident 14-bit/seed (`1.75` bytes/seed) split-block Bloom filter fits in a small fraction of the RAM a filter over the whole index would need and rejects ~99.9% of the probes outside the Main tier in one CPU cache line with zero storage I/O:

```text
Query k-mer key (exact canonical k-mer)
  |-- opens the gate    --> Main tier buckets (46-bit keys at k = 25)
  `-- does not open it --> In-RAM Overflow Bloom filter (14 bits/seed)
                               |-- miss (~99.9%) --> rejected in RAM (0 I/O)
                               `-- hit  (~0.1%)  --> Overflow tier buckets
```

Seed keys are exact and reversible (`key_kind = 2` in the header and the manifest). Two different canonical k-mers never share a key. Stage 2 needs no check for hash collisions.

- **Main tier keys** encode the middle 7-mer rank in the bits needed for `T - 1` and both flanks of the strand whose middle 7-mer is canonical in `2 (k - 7)` bits. At `k = 25`, the default gate uses 10 rank bits and 36 flank bits for a 46-bit key.
- **Overflow and ungated keys**: the whole canonical k-mer, `2k - 1` bits for odd `k` (the strand whose middle base is `A` or `C` stores that base in one bit) or `2k` bits for even `k`: 49 bits at `k = 25`, 41 bits for the `k = 21` screen scheme, and 64 bits at `k = 32`.
- **Even buckets**: each key is spread over all values of its width by the invertible steps of `splitmix64`, so its top bits pick evenly filled buckets while every stored key still decodes to its k-mer.

---

## The three stages of `jam search`

Fetching sequence blocks or even bin coordinates for every assembly that shares one seed causes thousands of wasted random reads. `jam search` therefore runs in three stages. Each stage reads a larger part of the index, but only for entries that passed the previous stage:

```text
Query FASTA --> [ 1. Sketch ] --> [ 2. Locate ] --> [ 3. Align & Decide ] --> Matches
                k-mer/neighbor    16 kb bin hits,    15-mer anchors + chains,
                lookups, pruning  merged windows     WFA / banded DP, mosaic
                                                     coverage & identity
```

Pass `--level sketch`, `--level locate`, or `--level align` (default) to stop after any stage. `--level sketch` answers containment queries similar to `sourmash search --containment`, reading only `.jam` without touching sequences.

### Stage 1: Sketch scoring and frequent-seed deferral

jam-rs extracts all query k-mers (wrapping around the origin with `--circular`) and generates lookup keys according to an adaptive mismatch/indel plan chosen from `--max-miss`, `--identity`, and `--coverage`.

Lookups run in parallel chunks with **inline fused filtering**: as neighbor probes are generated, overflow keys rejected by the resident Bloom filter (or, on multi-query batches, any key absent from the L2-resident batch `HeldBits` table) are dropped immediately before buffering. That avoids materializing large transient lookup arrays and keeps query peak heap low even when level-2 neighbor expansion produces billions of probes.

Matching keys resolve their color sets to entry IDs. Seeds shared by many assemblies (more than 1% of entries with a minimum of 32, or above the seed-hit memory cap) are deferred as *frequent seeds*.

Skipping high-frequency terms early is standard in web search engines (`Lucene`, WAND; Broder et al., 2003) and in `minimap2`'s `-f` high-occurrence minimizer filter. jam-rs adapts this by *deferring* rather than discarding frequent seeds and folding them back in for Stage-1 survivors, so conserved loci never lose seed support.

Each candidate gets a containment estimate and a `CoverageBound`: the most query bases it could still cover if every unseeded gap held matching sequence up to the modeled gap allowance. Entries that cannot reach `-c` are dropped before reading locators.

Every shard applies the lookup plan's minimum number of hit starts. When the plan requires two, the sketch stage drops each entry with fewer than two hit starts, regardless of the candidate count.

### Stage 2: Locator windowing

For Stage-1 survivors, jam-rs reads bin coordinates (`16,384` bp bins by default, `bin_bits = 14`) from the locator buckets and folds deferred frequent seeds back in. Storing 16 kb bin indices instead of exact base coordinates cuts locator size roughly in half while still pinning each hit to a narrow contig slice. `jam index build --bin-bits B` sets bins of `2^B` bp at build time: smaller bins such as `12` store more locations but narrow the windows of fragmented metagenome assemblies.

`CoverageBound` is recomputed strictly from located hits. Because seed keys are exact, a located hit is a real occurrence of a looked-up k-mer, so Stage 2 reads no sequence to check hits before alignment.

Surviving bins are padded by `8,192` bp on each side to cover flanking sequence up to the nearest seed, merged per contig into non-overlapping windows, and queued as coalesced read-ahead hints for Stage 3.

---

## Stage 3 alignment and decision algorithms

Stage 3 reads only the located contig windows from `.jamseq` and builds a query anchor table of `15`-mers (`stride = 4`, entropy >= `1.0` bit, plus a separate low-complexity table).

Looking up every 4th window position cuts hash probes by 4x while guaranteeing an anchor inside every exact stretch of `a + stride - 1 = 18` bases. 15-mers are much denser than 25-mer index seeds, which is needed to anchor ~80%-identity regions tightly enough for banded alignment.

Most windows of a clustered entry hold flanking sequence with too few anchors for a chain. jam-rs indexes the anchors of each reference tile once per query. It counts the anchors of a member window from that index, and looks up only the k-mers that span a substitution, an indel, or the seam of two copied runs. A window proven empty this way is never rebuilt or scanned, and any other window is read as before.

### Colinear chaining and X-drop diagonal walks

Normal k-mers pass into dynamic-programming colinear chaining (`max_gap = 5,000` bp, `min_anchors = 3`, or single-anchor chains on queries up to `1,000` bp). This adopts the seed-and-chain formulation of `minimap2` (Li, 2018), also used in `Winnowmap` and `Unimap`. Chaining buffers cap at `64 MiB` per window so repetitive windows cannot explode memory.

When a k-mer occurs too often in the query (above the per-window `anchor_budget` cutoff) or a circular repeat lands on many diagonals at once, anchor pairs grow quadratically and stall chaining. Those k-mers bypass chaining and run through **dense diagonal walks**:

1. **Match-start filtering**: Only positions where the immediately preceding base differs from the query start a walk. Long identical runs therefore emit one start instead of thousands.
2. **X-drop ungapped extension**: Starts sort by `(strand, diagonal)` (modulo `query_length` for `--circular`) and extend ungapped with **X-drop**, the classic hit-extension technique from `BLAST` (Altschul et al., 1990, 1997), also used in `LAST` and `MMseqs2`. Each copy of a repeat becomes one walk on its own diagonal.
3. **Nearest-neighbor gap joining**: Short walks separated by divergent sequence link to their nearest walk on each side. Only the divergent gaps between linked walks are aligned, sharing results through a bounded 32-shard lock-striped gap cache.
4. **Envelope containment pruning (`StrandBoxes`)**: When walks require gapped re-alignment, previously solved optimal DP boxes (`DenseOptimum`) are indexed in 32-box bounding envelopes with monotonic prefix maxima. Any later walk whose search box falls inside an already-solved optimum skips redundant alignment in `O(log K)`.

### Dual SIMD alignment kernels and checkpointed traceback

Base-level alignment uses exact affine-gap scoring (`+2` match, `-3` mismatch, `-5` gap open, `-1` gap extend, so a gap of length `n` scores `-5 - n`). jam-rs switches between two vectorized alignment kernels depending on whether the alignment endpoints are free or fixed.

#### Why anti-diagonal SIMD and rebased 16-lane Gotoh DP (`Offset16`)

Local chain extensions and drifting chains (`max_drift = 1,024`) run banded 3-state affine-gap dynamic programming (Gotoh, 1982), the standard recurrence behind `BLAST`, `minimap2` (`ksw2`), and `Parasail`.

In a normal 2D alignment table (query position `i` by reference position `j`), each cell `(i, j)` depends on three earlier neighbors: diagonal `(i-1, j-1)`, above `(i-1, j)`, and left `(i, j-1)`. Because neighboring cells in the same row depend on each other, a CPU cannot compute 16 cells across one row in parallel with a single SIMD instruction.

Following anti-diagonal SIMD aligners (`Farrar`, 2007; `libgaba`/`ksw2`, Suzuki & Kasahara, 2018), jam-rs sweeps the table along **anti-diagonals** (waves where `i + j = d` is constant, running from top-right to bottom-left across the band):

```text
           reference j -->
        0   1   2   3   4
  q  0  .   .   .   .   .
  u  1  .   .   d-2 d-1 .      Every cell on wave d (i + j = d)
  e  2  .   d-2 d-1 [d] .      reads ONLY finished waves d-1 and d-2.
  r  3  d-2 d-1 [d] .   .      Cells on wave d do not depend on each other,
  y  4  d-1 [d] .   .   .      so one AVX2 instruction computes 16 at once.
```

Because no cell on wave `d` depends on another cell on wave `d`, a single 256-bit AVX2 vector instruction can compute all lanes along the wave in parallel.

A 256-bit AVX2 register holds either **8** 32-bit integers (`i32`) or **16** 16-bit integers (`i16`). Using `i16` doubles throughput, computing 16 cells per instruction instead of 8. The catch is that signed `i16` tops out at `+32,767`: at `+2` per matching base, any alignment longer than `16,383` bp (such as a 50 kb plasmid) would overflow plain `i16` scores.

Where `ksw2` handles this by packing narrow `i8` differences between adjacent cells, jam-rs keeps exact wave scores using **rebased `i16` offsets (`Offset16`)**. Instead of storing the full score in every cell, jam-rs keeps one 32-bit scalar `base` for the current wave and stores only each cell's small offset from `base` (`true_score = base + offset_i16`). For example, when scores along a wave sit near `80,000`, `base` is `72,000` and the 16 `i16` lanes hold values near `+8,000`, comfortably inside `i16` range:

```text
true_score(cell) = base + offset_i16(cell)   (16 lanes per AVX2 register = 2x i32 width)

Wave max > +24,000  --> shift base UP   so max settles at +8,000
Wave max <  +4,000  --> shift base DOWN (while base > 0)
Offset   < -30,000  --> mark violation  --> rerun pass in exact 8-lane i32 AVX2
```

Zero or unreachable cells far below `base` store the sentinel `i16::MIN` (decoded as `0` once `base > 32,768`). If a single wave ever has a score spread wide enough that a live winning offset dips below `-30,000`, jam-rs flags a violation and automatically reruns that pass in exact 8-lane `i32` AVX2. Output is therefore guaranteed bit-identical to scalar `i32` DP while running at 16-lane speed on typical alignments.

#### Checkpointed traceback

Reconstructing a CIGAR string normally requires keeping the entire 2D traceback matrix in memory, which would take gigabytes on long bacterial contigs. jam-rs caps the resident traceback buffer at `4,000,000` cells per pass (`2^22` in Stage 3) and saves periodic wave checkpoints along the way.

During traceback, whenever the path steps before the retained buffer, jam-rs recomputes just that short slice forward from the nearest checkpoint. This uses the space-time divide-and-conquer method of Hirschberg (1975) and Myers & Miller (1988) (also used in memory-bounded aligners such as `BiWFA`; Marco-Sola et al., 2023), keeping alignment memory flat regardless of contig length.

#### Exact AVX2 Wavefront Alignment (WFA)

For fixed-end global gaps between anchors or joined walks, the two sequences are usually >90% identical. Banded Gotoh DP still fills every cell inside the band (`O(n * band)` work) even when only a handful of edits separate the two sides.

For these gaps, jam-rs uses exact affine-gap **Wavefront Alignment** (Marco-Sola et al., 2021, `WFA2-lib`), also used in pangenome aligners (`pggb`, `vg`). Instead of filling a full grid, WFA advances by edit penalty `s = 0, 1, 2, ...` and jumps straight across identical matching bases along each diagonal (longest-common-prefix extension), taking `O(n * s)` time instead of `O(n * m)`.

Whenever a wavefront spans at least `16` diagonals, jam-rs updates 8 diagonals at a time using AVX2 instructions. If a gap is heavily diverged and exceeds edit penalty `512`, jam-rs switches back to banded Gotoh DP so worst-case runtime stays bounded.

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

When screening thousands of metagenomes against a catalog of small targets (plasmids, AMR genes), running `jam search` per target would decompress and scan the same assemblies over and over. `jam screen` inverts the workflow: the small target catalog is indexed once with `--singleton` (`k = 21, w = 8`), and assemblies stream past it once.

Each assembly runs in two passes:

1. **Survey pass**: Contigs are grouped into overlapping batches (`--batch-bases`, default `500,000` bp). Because most metagenome k-mers do not exist in a plasmid or AMR catalog, k-mers probe a split-block Bloom filter first (`.jamfilter` if present, else built in RAM at startup) so misses skip sketch buckets.
   Matched batch pieces stay in RAM (up to `128` MiB per assembly) so Pass 2 avoids decompressing large gzipped files twice. `--survey-only` stops here and writes matching contigs to `--contig-dir`.
2. **Align and decide pass**: Surviving batch-entry pairs run through the Stage 2/3 aligner, deduplicating byte-identical windows within a batch and caching entry headers. Low-complexity walks stay off by default (`--low-complexity` re-enables them) because repeat-heavy metagenome contigs can otherwise trigger runaway walks across thousands of targets.

Related plasmids often share conserved backbones or mobile elements, letting one contig align to dozens of entries. Optional `--closest-margin` scores each `(contig, entry)` as `aligned_contig_share * identity` and credits a contig only to targets within `M` of its best score. Optional `--min-fragment-identity`, `--min-pooled-identity`, and `--min-contig-share` apply post-decision cuts.

**Thread scaling**: Beyond 16 threads, a single Rayon pool suffers cross-core work-stealing contention across assemblies. When screening multiple assemblies above 16 threads, `jam screen` splits into independent 16-thread pools (up to 3 concurrent feeders per pool).

**Scratch reuse and jemalloc**: Per-worker anchor and k-mer scratch tables are reused across batches to avoid kernel `mmap`/`munmap` churn. On very large runs, `_RJEM_MALLOC_CONF=oversize_threshold:0` lets jemalloc keep remaining large buffers in its arenas; it is not enabled globally because it adds ~6 GiB of startup RSS to large `jam search` runs.

---

## Sensitivity and `--max-miss`

Mutations can disrupt seeds or break chains. The chance of missing a match depends on the query length and identity.

jam-rs uses `--max-miss` (default `0.001`) to plan lookups and pruning. A long query may need only exact lookups. A short or divergent query can also need mismatch or indel neighbors.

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
- **Level 2** adds 2-mismatch neighbors. With the default assembly index, the planner considers full level 2 for the proof up to 8,064 query k-mers. When planning by expected hits, it can sample positions across 32-base strata by deterministic position hash.
- **Level 3**: level 2 plus 1-indel neighbors on queries of at most 1,100 k-mers.

A 1-hit-start plan must stay within one-tenth of `--max-miss`. A 2-hit-start plan may use the full budget and applies to every shard.

When no cheap level proves the worst-case bound, such as short queries at low identity, jam-rs falls back to expected-hit planning. It picks the cheapest plan expected to yield `4` seed hits at 90%+ identity, or `8` hits below 90%.

With `--max-miss 0.001`, `-c 0.5` and the default assembly index (`k = 25, w = 90`), the planner reports these thresholds for linear queries.

| `--identity` | Proven from query length |
| --- | --- |
| 95% | 1,139 bases |
| 90% | 2,963 bases |
| 85% | 21,887 bases (also 7,523 to 8,088 bases) |
| 80% | 75,923 bases |

At 85% identity, full level 2 meets the bound over the shorter interval. Above 8,088 bases the query has more than 8,064 k-mers, so the proof must use level 1 or 0. When the planner cannot prove the bound, it uses expected hits. `-v` reports the bound per query. Clustered mutations, indels or repeats can raise the actual miss rate.

---

## Similarity ordering and cross-shard partitioning

Related bacterial isolates, plasmids, and metagenomes share large runs of identical k-mers, bin positions, and sequence stretches. Storing entries in arbitrary input order scatters those relatives across entry IDs and sequence chunks, preventing delta compression and widening varint gaps in color sets and locator lists.

### Within-shard similarity ordering (`--order similarity`)

`jam index build` defaults to `--order similarity` (`--order input` disables reordering). During Pass 1, each entry emits a compact scaled sketch (mixed keys below `u64::MAX / 8`, keeping between `32` and `256` smallest keys) plus sparse witness keys (`1/64` of seeds, up to `1,024`, so a 2 kb shared cassette inside a larger plasmid still shares witnesses with other carriers).

Once Pass 1 finishes, `plan_order` groups entries deterministically independent of thread count:

1. **N50-first greedy leader clustering**: Entries with at least `16` distinct seeds rank by descending contig N50 and total bases (breaking ties by content digest and input order). Each entry probes an inverted table of its smallest `32` sketch keys (capped at `64` postings per key) and joins its best open leader (`<= 256` members) when mutual containment reaches `>= 35%` or one-sided containment reaches `>= 40%`.
2. **Nearest-neighbor cluster walk**: Resulting clusters link through shared sketch/witness keys (`>= 2` shared keys) so closely related clusters sit consecutively in physical entry ID order.
3. **Reversible manifest plan**: The manifest stores an `OrderPlan` mapping physical entry IDs back to logical input order and recording each cluster's span and representative, so search results stay independent of physical layout while color sets, `locator_sets`, and `.jamseq` clusters exploit physical adjacency.

### Sequence-only cross-shard planning (`jam index partition`)

When an archive spans millions of genomes across multiple shards, building each shard in arbitrary accession order splits clonal species across shards. `jam index partition` plans balanced, similarity-grouped shards from sequence content alone (no filenames, labels, or taxonomy metadata):

- **Bounded global neighbor graph**: Indexes up to `2^24` (`16.7 million`) entries in a packed inverted index (`40`-bit key + `24`-bit owner, probing up to `64` rarest shared keys, visiting at most `64` owners per key, ignoring universal keys above `32,768` owners).
- **Shared-base grouping and minimax cuts**: Grows related groups by shared bases and partitions them into contiguous balanced shards by predicted bytes and seed locations (`--shards N` or `--shard-bytes SIZE`), emitting `shard-NNN.list` and `partition.json`.
- **Distributed two-stage workflow**: For cluster-scale collections (such as 2.76M AllTheBacteria assemblies), parallel workers run `jam index partition --save-profiles` on input batches, a single planning step merges all `.prof` files via `jam index partition --from-profiles`, and parallel `jam index build -l shard-NNN.list` jobs then apply within-shard similarity ordering and delta compression.

---

## On-disk index format (`.jam`)

An index consists of one or more shards (format version `3` in the manifest, seed header version `2`). Each shard pairs a `.jam` seed index with one or more `.jamseq` sequence files (omitted under `--sketch-only`) and an optional `.jamfilter` file for `jam screen`. Multi-shard directories written by `jam index reshard` also include an `index.json` catalog.

```text
NAME.jam (CRC-32 verified per page and per section; FILE_ORDER = [0..5, 9, 6..8])
+-------------------------------------------------------------------------------+
| 384 B Header (magic, version, bucket/page bits, counts, section ranges + CRCs)|
+-------------------------------------------------------------------------------+
| Sec 0: Main sketch buckets      (Elias-Fano checks + bit-packed color-set IDs)|
| Sec 1: Overflow sketch buckets  (same layout for the overflow tier keys)      |
| Sec 2: Overflow Bloom filter    (256-bit split-block, 14 bits/seed, in RAM)   |
| Sec 3: Color-set EF offsets     (block-partitioned Elias-Fano, 256 sets/block)|
| Sec 4: Multi-entry color sets   (frequency-ranked, varint gaps or bitmaps)    |
| Sec 5: Sketch directory         (PartTable 8 B page rows + page CRC-32s)      |
+-------------------------------------------------------------------------------+
| Sec 9: Locator posting table    (deduplicated bin lists in zstd-6 16 KiB blks)|
| Sec 6: Main locator buckets     (inline bins or Section-9 posting IDs)        |
| Sec 7: Overflow locator buckets (same layout for overflow tier)               |
| Sec 8: Locator directory        (PartTable page rows, page & posting CRCs)    |
+-------------------------------------------------------------------------------+
| Trailing Manifest (postcard: parameters, OrderPlan, entries, clusters, SHAs)  |
+-------------------------------------------------------------------------------+
```

The section layouts keep range reads small and memory low, using inverted-index compression from search engines and colored k-mer indexes:

- **Fixed-size bucketed pages**: Rather than storing billions of exact keys (`K` bits per tier, such as 46 and 49 at `k = 25`) in one giant sorted array, each tier splits seeds into `2^b` small sorted buckets (`8 <= b <= 28`) using the top `b` bits of the key as the bucket number. Every seed inside a bucket shares those top `b` bits, so the bucket only needs to store the remaining `c = K - b` ascending **check bits**. Buckets are packed onto fixed-size pages, by default `4 KiB` for sketch and color pages (`page_bits = 12`) and `16 KiB` for locator pages (`locator_page_bits = 14`), each configurable up to `64 KiB`. A bucket can continue onto the pages after it, and a single range read still fetches all of them. These page sizes are independent of the `64 KiB` blocks in which the storage cache keeps `.jam` files.
- **What an Elias-Fano bucket is (Sections 0 and 1)**: Within each bucket, the `n` sorted `c`-bit check values are compressed with **Elias-Fano coding** (Fano, 1971; Elias, 1974), also used in search engines (`PISA`), graph compressors (`WebGraph`), and k-mer indexes (`Fulgor`, `SSHash`). Suppose a bucket holds `n = 64` sorted 20-bit check integers. Instead of writing 20 bits per integer, Elias-Fano splits every integer into its top `h = ceil(log2 n) = 6` bits (defining 64 small groups `0..63`) and its bottom `14` bits. The top 6 bits are written in unary into a tiny bitmap (`1` for each seed in the current group, `0` to step to the next group: `n + 2^h = 128` bits total, or 2 bits/seed instead of 6), followed by the bottom `14` bits packed flat. That shrinks every 20-bit check down to 16 bits while letting queries search the bucket without decompressing it: split the target check into group `g` and low bits `l`, jump directly to the `g`-th zero bit in the bitmap, and compare `l` across only the handful of seeds in group `g` (linear scan for `< 8` items, binary search at `>= 8`).
- **Escape-patched color IDs**: Right beside each seed's check value sits its color-set ID (which assembly or shared set of assemblies holds that seed). Most seeds occur in only a few assemblies and have small IDs (say fitting in 10 bits), while one rare seed in the same bucket might belong to a large shared set with a 19-bit ID. Storing every ID at 19 bits would waste 9 bits on every ordinary seed. Bringing **PForDelta** exception patching (Zukowski et al., 2006) from columnar databases (`Apache Parquet`, `DuckDB`, `ClickHouse`) into sequence indexing, each bucket picks the space-optimal bit width `w` together with a small number of outlier slots (`escapes`): IDs below `2^w - escapes` pack inline in `w` bits, while rare large IDs store an escape index into a compact 1-to-4-byte side table at the end of the bucket.
- **Split-block overflow Bloom filter (Section 2)**: Uses the 256-bit cache-line-aligned split-block Bloom filter of Putze, Sanders, and Singler (2009), standardized in `Apache Parquet` and used in `RocksDB` and `DuckDB` (`8 x u32` words, `14` bits/seed). Every negative probe touches at most one 64-byte CPU cache line.
- **Implicit singleton colors (Sections 3 and 4)**: Following colored k-mer indexes such as `Fulgor` (Fan et al., 2024) and `Themisto` (Alanko et al., 2023), IDs `0..entries` represent single-entry sets `{id}` in zero bytes because most seeds occur in only one assembly.
- **Block-partitioned color offsets**: Shared color sets are deduplicated and sorted by descending frequency so common sets get the narrowest IDs. Section 4 stores each set as a varint count and the varint gaps between its entries, or as a zero byte and a bitmap of one bit per entry of the shard when that is strictly shorter, so dense sets of small shards shrink while sparse sets keep their gaps. Their offsets in Section 3 use 256-set **partitioned Elias-Fano** blocks (Ottaviano & Venturini, 2014) with 16-byte directory entries `(base_offset, block_start)`, so lookups decode only touched blocks.
- **Lazy page-level CRC-32 directories (Sections 5 and 8)**: Each part ends with a `PartTable` (one 8-byte `PageRow` per page) and one CRC-32 per page. Every page shared by multiple buckets ends its data with a trailing table of 16-bit in-page bucket starts, replacing per-bucket offset arrays with that one row per page; lookups read the whole pages of a bucket and slice it out. Verifying pages lazily on first read catches silent corruption without hashing unread pages at startup.
- **Deduplicated locator posting table (Section 9) and mirrored locator buckets (Sections 6 and 7)**: Under similarity ordering, clonal strains share identical sequences of `(entry, bin)` locations across thousands of conserved seeds. Before writing locator buckets, `SetCounter` counts the encoded bin lists. Repeated lists (`count >= 3`, or `count == 2` with `>= 6` bytes) and every list of `>= 64` bytes are eligible for the table: sorted by content, a long list that one seed holds lies next to similar ones and compresses far better than inside its bucket. The table is compressed into zstd-6 blocks in Section 9 (written ahead of Sections 6 and 7 in file order) that hold `16 KiB` of lists each, or one longer list, with `16`-byte block directory rows in Section 8. The counters have fixed budgets (`384 MiB`, plus `512 MiB` that only single-use lists fill, so these never displace repeated ones). Once a budget is full, new lists can be declined and stay in their buckets. For the same inputs and plan, neither the RAM of the host nor the thread count changes the bytes of a shard. Locator buckets mirror sketch bucket order one-to-one without duplicating seed keys, either embedding inline unary-multiplicity bin lists (`16,384` bp default bins, `bin_bits = 14`) or referencing a compact Section-9 posting ID. On clonal isolate collections (5,000 ATB genomes), similarity ordering plus Section 9 shrinks `.jam` nearly in half (`1.23 GB` to `0.62 GB`).

---

## Packed sequences, delta clusters, slot packs, and screen filters

```text
NAME.jamseq (4 KiB aligned records; split across NAME.1..N.jamseq with --chunks)
+-------------------------------------------------------------------------------+
| 1. Standalone entry:                                                          |
|    [Header + name-block ends (4 KiB CRC checked) + 256-contig varint table]   |
|    [Raw 4 KiB 2-bit frames (16,368 bp + CRC) OR Markov-rANS 8,192 bp chunks]  |
|    [zstd-1 compressed contig-name blocks (256+ contigs/block + CRC-32)]       |
|                                                                               |
| 2. Whole-entry delta cluster (plasmids and clonal bacterial clusters):        |
|    [32 B header + lazy 48-entry directory pages + Markov-rANS model bank]     |
|    [32,768 bp reference tiles interleaved with 48-member edit slices + certs] |
|    [Pooled literal tiles + lazy 64-contig name chunks]                        |
|                                                                               |
| 3. Metagenome slot pack + mixed samples (shared contigs across assemblies):   |
|    [Slot pack: PackHeader + lazy 240-slot pages + 32,768 bp GC-banded tiles]  |
|    [Mixed sample: own unrouted frames + zstd names + 256-contig Placement map]|
+-------------------------------------------------------------------------------+
```

### Standalone packed entries and Markov-rANS chunks

Standalone entries pack `A/C/G/T` at 2 bits per base (AVX2-accelerated), similar to UCSC's `.2bit` format, into `4 KiB` CRC-checked frames (`4,092` data bytes = `16,368` bases plus 4-byte CRC-32). Like `BGZF`/`BAM` block indexing, aligning frames to 4 KiB pages lets Stage 3 fetch only the exact frames overlapping a located window. Each entry starts on a `4 KiB` boundary, placing its 256-contig checkpointed varint table and IUPAC run-length spans right after the header so small entries fit in one page and larger tables (`<= 4 MiB`) join the header in a single coalesced read. Contig names live in independent zstd-1 blocks decoded only for matching contigs.

For standalone pieces of at least `16,384` bases, jam-rs tests a context-adaptive **Markov-rANS** entropy coder (Duda, 2013): order-4 below `262,144` bases and order-5 from there up. A coded sequence stores its model and a directory of independently encoded `8,192`-base chunks (`2 KiB` raw each), so random window reads decode only the chunks they touch. An entropy precheck skips the encoding of sequences that cannot save `1/16`, and the finished size must pass the same limit. All others stay in raw 4 KiB frames.

### Whole-entry split-tile delta clusters (`ClusterSequence`)

Under `--order similarity`, clusters of related plasmids (single-contig entries up to `4 Mbp`) and small or clonal bacterial genomes (`<= 256 kb` or multi-entry similarity clusters) are encoded as **split-tile reference-delta clusters** (`src/index/delta.rs`):

- **Shared tiled reference and edit slices**: The cluster representative seeds a shared reference partitioned into tiles of `32,768` bases (`8 KiB` at 2 bits per base), or down to `4,096` bases when all entries of the cluster together have fewer. Later members map onto the reference using AVX2-accelerated internal anchors (`k = 17, w = 8` for small-entry packs, shard seeder for large clonal genomes), copying matching stretches (`>= 32` bp) as compact edits and appending novel stretches (`>= 256` bp) to the shared reference for subsequent members. Uncopied novel stretches are compacted away by `prune_lone`. The reference grows to at most `2^30` bases: later novel stretches of a cluster turn literal, and clusters with a longer entry store each entry alone.
- **Site-by-member slices and slice-free certificates**: The edits of `48` members per tile form one slice (`src/index/edit_slice.rs`, capped at `24 KiB`; overflows demote to pooled literals), so decoding one member window never decompresses the entire cluster. A slice stores its ascending substitution sites, a table of distinct member-lane patterns, and one pattern index per site, so clades sharing many variants pay one table entry instead of repeating bitmaps. Readers decode those patterns into words per lane once per slice, so a window tests `64` sites at a time and an exact piece tests none. Literal stretches below `256` bases lie in the slice of the piece next to them, so windows over small insertions read no literal tile. A 2-bit certificate per `4,096`-base row of an entry (`CERT_EXACT`, `CERT_CONT`) and the tile list of the row identify the one to four reference tiles that an exact-copy window copies, so a proof that the window is empty can skip slice decoding. They leave the position within the tiles open: reads that borrow reference bases zero-copy resolve their copy spans from the slices.
- **Lazy directory pages**: Contig tables, certificates, tile rows, and literal spans lie in zstd pages behind a small header, so opening one member of a large cluster decodes one page. A page of a whole-entry cluster holds `48` members, and page 0 also holds the contig table of the representative. A page of a slot pack holds complete groups of `48` slots, at most `240` under its cap of `256`, and the representative slot needs no page. Pages that take at most `16 KiB` together are read with the header in a single request. In whole-entry clusters, directories, pages, and names use zstd level 12 while slices use level 6; in slot packs, metadata and slices use level 3, and any block that zstd does not shrink enough stays raw. Reference and literal tiles for both forms use a shared Markov-rANS tile bank, zstd level 1 for repetitive tiles, or raw 2-bit storage.
- **Exact verification and lazy metadata**: Every build compares what the edits of each copied piece make with its input bases (a mismatch falls back to a literal). Tests and debug builds also reopen each finished cluster or slot pack from its stored bytes and decode it in full: an entry whose bases, contig table, or names differ from its input by their 64-bit digests fails the build. Release builds skip that second decode of every base. Reference and literal tiles use a shared Markov-rANS tile bank when beneficial; contig names sit in trailing `64`-contig `NAME_CHUNK` blocks, and decoded tiles/slices share a process-wide bounded `256 MiB` LRU cache. `jam search` with a single query drops the decoded blocks of a cluster once its last candidate is aligned. On 5,000 AllTheBacteria genomes, whole-entry delta clusters shrink `.jamseq` **15.74x** (`6.53 GB` to `0.42 GB`).

### Multi-contig metagenome slot packs and mixed samples

Metagenomes rarely share an entire assembly, but conserved species contigs and mobile elements recur across many samples. Multi-contig entries left outside whole-entry clusters enter **contig routing** (`src/index/router.rs`) during similarity builds:

- **Pass-1 minimizer routing**: Contigs in `MIN_CONTIG..=MAX_CONTIG` (`768` bp to `4 Mbp`) extract containment-preserving canonical 21-mer keys during Pass 1 and vote across `64` deterministic hash buckets with IDF-weighted votes (`VoteCache` pre-aggregation, hot-key stratification past `PACK_SLOTS = 8,192`). Flattened leader chains keep dense groups of at least `MIN_GROUP = 3` contigs (skipping 2-contig pairs, which rarely repay cold-search fan-out).
- **GC-banded slot packs and pruning**: Dense groups pack into slot packs of at most `8,192` slots and `16 Mbp`, ordering all group leaders first in four GC-pure bands (when leader GC spread reaches `>= 4%`) so `32,768`-base tiles stay GC-homogeneous for Markov-rANS. Non-compressing followers (`cost > 85%` of 2-bit raw, `PRUNE_PCT = 85`) and unreferenced leaders (`mapped < 64` bp after `prune_lone`) drop before slice encoding. Metadata uses the same `PackHeader` and lazy directory pages as whole-entry clusters.
- **Size-reduction guards and mixed samples**: The guards require estimated savings. `drop_hopeless` eliminates samples whose packable contigs cannot pay for their placement map before round-0 encoding; every pack must fit within `PACK_SHARE = 19/20` of what its contigs take on their own, estimated with the Markov-rANS model of their sample where that beats raw 2-bit frames (including placement and padding overhead); `settle_samples` removes any sample that the estimates still do not show to shrink and repairs affected packs while preserving surviving leader counts so repairs stay on the fast single-pass multi-leader encoder; and union-find `drop_cohorts` rejects any connected cohort whose estimated total does not shrink. Surviving mixed samples are encoded after these decisions: they coalesce consecutive unrouted contigs into compact local frames (Markov-rANS where it passes its limit, else raw) and append a CRC-checked `256`-contig-blocked `Placement` map (`20 + 44 * ceil(contigs / 256) + 4 * placements` bytes).

### Screen membership filters (`.jamfilter`)

`.jamfilter` is an optional companion file built for `jam screen` (`jam index build --singleton --filter` or `jam index filter`). It stores seed keys in page-aligned ~`64 MiB` split-block Bloom filters (12 bits/seed, ~`1.5` bytes/seed, ~1-in-185 false positive rate) bound to the exact 384-byte `.jam` header.

Keeping it separate avoids bloating `.jam` for `jam search` (which never opens it) and lets multiple `jam screen` processes share one read-only `mmap` in RAM.

---

## S3 storage, caching, and warming

Any shard path may be an `s3://bucket/prefix/NAME.jam` URL. Local files and S3 objects (via `OpenDAL`) share the same byte-range `ReadAt` trait, reading credentials from standard `AWS_*` variables and custom gateways from `AWS_ENDPOINT_URL`.

- **No `HEAD` requests**: Institutional S3 gateways frequently reject `HEAD` with `403`. jam-rs never sends `HEAD`; all object sizes come directly from the `.jam` header and manifest.
- **ETag optimistic locking**: Indexes on S3 may be overwritten during a search. Using standard HTTP conditional-read concurrency control, jam-rs records each object's ETag on its first ranged `GET` and sends `If-Match` on every later read. Shard handles bind to the store's change count, so any replacement fails all in-flight and cached reads immediately (`the index changed in S3 while it was read; retry`) without mixing versions or poisoning the cache.
- Range reads use pooled HTTP/1.1 connections. `--s3-requests` defaults to `256`. The client uses a `30 s` connect timeout, `30 s` TCP keepalive and `90 s` idle timeout. A GET can make up to seven attempts with jittered exponential backoff.
- **Latency-aware range coalescing and local `io_uring` batching**: Following the remote-read coalescing pattern used in `DuckDB`, `ClickHouse`, and `Apache Parquet` S3 readers, nearby byte ranges merge up to `8 KiB` apart on local disk, `64 KiB` on network filesystems, and `256 KiB` on S3 (with prefetch hints up to `2 MiB` locally or `8 MiB` on S3) to trade a few extra bytes for far fewer round trips. On Linux local disks, batched reads use `io_uring` (`IO_BATCH_GROUPS = 64`, up to `16 MiB` scratch), and cold local `.jam` files avoid eager `mmap` to prevent major page-fault overhead. Local `.jamseq` reads instead borrow bytes from one lazy `MADV_RANDOM` mapping, after `posix_fadvise(WILLNEED)` has requested the pages, slices, and tiles of the next candidates (files on ZFS skip `mmap` too and read through `io_uring` or `pread`); CephFS skips both `mmap` and `io_uring` and runs parallel coalesced `pread` batches.
- **Read-ahead in waves**: For the windows of the next candidates, Stage 3 reads directory pages, then edit slices, then the tiles that these copy, each wave in one batch per file (`src/index/read_waves.rs`). A block that many members share is read and decoded once. Local files and command line searches on CephFS decode only the pages ahead and advise the kernel of the rest, so alignment starts while the bytes arrive. On CephFS each candidate then reads what its windows still lack, again in waves. Servers on a network file system send no advice and decode each wave ahead.
- **Hybrid `foyer` block cache**: Unpinned ranges pass through a `foyer` hybrid cache (`64 KiB` blocks for `.jam` and `4 KiB` blocks for `.jamseq`, keyed by file SHA-256 and ETag version), inspired by hybrid RAM/NVMe engines like Meta's `CacheLib`, persisting across runs on local disk.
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
- The owner includes the sequence object's ETag in each offer. A peer with a different version declines the task so the owner can align it locally. Clients and servers must all use the `jam/4` protocol.
- With `--searches >= 2`, the server reserves one slot for queries up to `250 kb`. **Fast-lane isolation** also requires at least four worker threads so the server can give these queries a dedicated thread pool. Each running slot reserves a share of the Stage 3 retry budget. Available memory can reduce that share.
- **Live S3 refresh**: When a served S3 shard is replaced in place (ETag mismatch), `jam serve` reopens the new version automatically without restarting the process.

---

## Streaming resharding (`jam index reshard`)

Merging hundreds of batch builds or rebalancing multi-terabyte shards through temporary sort files doubles disk space and write traffic. Because every input `.jam` shard already stores its buckets in sorted key order, `jam index reshard` runs a streaming two-pass k-way merge without external sort files, balancing output shards by seed-location count while preserving entry order. Every merge keeps compressed locator chunks for replay within a fixed RAM allowance. Once it fills, a merge of local inputs into local output spills the rest to an unlinked file in `--temp-dir`, and other merges stream those slices again. Local output is staged in a directory beside the target and renamed once complete.

- **Two-pass key-order merge**: Pass 1 counts distinct color sets across sorted input buckets, encoding each again for the entries of its output shard, so a set may turn from gaps into a bitmap or back; Pass 2A streams sketch sections (`0..5`), and Pass 2B rebuilds Section 9 (`locator_sets`) by the admission rules of a build, so merged shards stay as compact, and streams locator sections (`6..8`) plus the manifest. Resharding preserves each input shard's `OrderPlan`, whole-entry delta clusters, slot packs, and mixed-sample placements (`composed_order`) under both referenced-sequence and `--copy-sequences` modes. Concurrent sliding slices use dedicated OS worker threads, single-slice reads can run on Rayon, ordered posting merges run on Rayon, and fan-out also writes replay chunks there while ordinary merges write replay chunks on the consumer or caller. For the same inputs, plan, and destination, output is byte-identical regardless of thread count.
- **Bounded single-flight S3 prefetching**: On S3 inputs, a `4 MiB` aligned single-flight reader eliminates duplicate fetches (`1.00x` read amplification per pass). All input readers share one `PrefetchGate` capped at `16` concurrent background fetches, and an entry-point RAII guard drains in-flight reads before return so the Tokio runtime never shuts down with active timers.
- **In-place color arenas dropped before Pass 2B**: Pass 1 collects multi-entry color sets in 256 chunked stripe arenas that finalize in place instead of doubling RAM with a copy. Because Pass 2B writes only bin locators, all color tables free before Pass 2B starts, keeping peak RAM near ~133 GiB when merging ~430 GB shards from 85 batches.
- **Direct `-o s3://` multipart upload**: The 384-byte `.jam` header at offset `0` stores section offsets and CRCs that are unknown until writing finishes. Because S3 multipart uploads accept parts in any order, jam-rs buffers only Part 1 (`64 MiB`) in RAM while streaming Parts `2..N` concurrently (`JAM_S3_UPLOAD_CONCURRENCY`, default `4`, range `1..=64`), then patches and uploads Part 1 last so S3 commits the shard atomically with zero temp files.

---

## Algorithmic lineage and novelty

We separate jam-rs's components into four categories:

- **Established (bioinformatics)**: techniques already standard in sequence search, alignment, or colored k-mer indexing.
- **Adapted (bioinformatics)**: existing bioinformatics algorithms modified for jam-rs.
- **New in jam-rs (adapted from another domain)**: techniques brought in from outside bioinformatics (columnar databases, cloud storage systems, or distributed runtimes) and tailored to genomic search.
- **New in jam-rs**: original algorithmic and architectural designs introduced here.

| Component | Status | Lineage / Used elsewhere | What jam-rs changes or adds |
| --- | --- | --- | --- |
| Open-closed mod-minimizers + vectorized block scanner | Adapted (bioinformatics) | Open-closed mod-minimizers (Groot Koerkamp & Pibiri, 2024; Groot Koerkamp, Liu, & Pibiri, 2025), syncmers (Edgar, 2021), `simd-minimizers`, van Herk/Gil-Werman | Strand-symmetric 7-mer ranks, blocks of 4,096 windows with AVX2 anchor classes and doubling sliding minima, lazy `jamhash` only to order ties and low-entropy k-mers, and inline fused lookup filtering |
| Entropy limit (`< 1.0` bit) | Adapted (bioinformatics) | Shannon entropy filtering (`BBDuk`, `KrakenUniq`, `Kmask`) | O(1) `(k+1)^3` bitset lookup over rolling base counts; low-entropy k-mers yield to the others in mixed windows, and full low-complexity windows or all-low clean runs get seeds of their own in the Overflow tier instead of being dropped |
| Two-tier Main + Bloom-guarded Overflow split | New in jam-rs | Combines minimizers (`minimap2`) with FracMinHash-style filtering (`sourmash`) | The default gate of 1,024 ranks keeps the 46-bit Main keys at `k = 25`. The Overflow filter rejects most other probes in RAM while preserving the `w + k - 1` gap bound and exact reversible keys. |
| Explicit `--max-miss` model + `CoverageBound` | New in jam-rs | Combinatorial seed-loss certification | Exact hypergeometric DP over disjoint blocks (`[R, 2R - 1]`), 4-level adaptive neighbor lookup, and monotonic query-only gap pruning |
| Frequent-seed deferral | Adapted (bioinformatics) | `minimap2 -f` high-frequency filtering (paralleling `Lucene`/WAND in IR) | Defers rather than drops high-frequency seeds, folding them back in for Stage-1 survivors |
| Colinear chaining + X-drop repeat walks | Adapted (bioinformatics) | `minimap2` chaining, `BLAST`/`LAST`/`MMseqs2` X-drop | Match-start filtering, nearest-neighbor gap joining with 32-shard cache, and `StrandBoxes` `O(log K)` containment pruning |
| Rebased 16-lane `i16` AVX2 Gotoh DP | Adapted (bioinformatics) | Gotoh (1982), Farrar (2007), `ksw2` difference DP, Hirschberg / Myers-Miller | Uses `i16` offsets from a moving scalar wave base (`Offset16`) with automatic exact `i32` fallback, plus 4M-cell checkpointed traceback |
| 8-lane AVX2 Wavefront Alignment (WFA) | Established (bioinformatics) | `WFA2-lib`, `BiWFA`, `pggb`, `vg` | Dispatched on fixed-end global gaps with banded-DP fallback above penalty `512` |
| Exact Ruzzo-Tompa cuts + 4-tier mosaic + DUST | Adapted (bioinformatics) | Ruzzo & Tompa (ISMB 1999), `BLAST`/`minimap2` `sdust` | `10^9`-scaled `i128` exact identity cuts, 4-tier mosaic fallback rescuing shadowed full copies, >= 50% unmasked coverage rule |
| Elias-Fano bucket checks + implicit singleton colored sets | Established (bioinformatics) | `Fulgor`, `Themisto`, `SSHash` (partitioned Elias-Fano from `PISA`) | Hybrid group search (`< 8` linear, `>= 8` binary) and 256-set block-partitioned offsets on lazily CRC-checked pages (4 KiB sketch and 16 KiB locator pages by default) |
| Escape-patched bucket color IDs + 256-bit split-block Bloom guards | New in jam-rs (adapted from databases) | `PForDelta` exception patching (`Parquet`, `DuckDB`, `ClickHouse`); 256-bit split-block Bloom (`Parquet`, `RocksDB`, `DuckDB`) | Jointly optimizes per-bucket bit width `w` with 1-to-4-byte escape tables so outlier color IDs never widen normal seeds, paired with single-cache-line negative filtering |
| Deduplicated locator posting table (Section 9) | New in jam-rs | Inverted-list deduplication + zstd block compression | Deduplicates shared `(entry, bin)` lists across similarity-ordered strains into zstd-6 blocks (16 KiB logical target) with a split-block Bloom gate |
| Similarity ordering + sequence-only `jam index partition` | Adapted (bioinformatics) | Scaled MinHash clustering, bounded inverted neighbor search | N50-first greedy leader clusters + witness keys + reversible `OrderPlan` within shards; distributed `--save-profiles`/`--from-profiles` minimax cuts up to 16.7M entries across shards |
| Split-tile delta clusters, metagenome slot packs, and Markov-rANS chunks | New in jam-rs | Reference-delta genome compression (`AGC`, `MBGC`), rANS (Duda, 2013) | Clusters of 32,768-base tiles with 48-member site-by-member slices, lazy directory pages, and slice-free certificates for empty-window proofs; GC-banded metagenome slot packs (`MIN_CONTIG = 768`, `MIN_GROUP = 3`, `PRUNE_PCT = 85`, `Placement` maps); 1/16-gated order-4/5 Markov-rANS coding in 8,192-base chunks |
| Native S3 range engine, hybrid caching, local `io_uring`, and Part-1-last resharding | New in jam-rs (adapted from storage systems) | `DuckDB`/`ClickHouse`/`Parquet` remote range coalescing, `CacheLib`/`foyer`, HTTP ETag locking, `io_uring`, S3 multipart uploads | Zero-`HEAD` ETag-bound handles, latency-tiered coalescing, direct `io_uring` local batches, header-first selective warming, and streaming Part-1-last multipart resharding |
| Distributed QUIC serving (`jam serve`) + peer Stage-3 work stealing | New in jam-rs (adapted from distributed systems) | `Cilk` work stealing, `Trino`/`Spark` skewed-partition balancing, `iroh` QUIC | Cross-peer Stage-3 alignment work stealing for taxonomic skew, interactive fast-lane isolation (`<= 250 kb`), and live ETag shard refresh |
| Inverted `jam screen` + `.jamfilter` | Adapted (bioinformatics) | `Mash screen` (Ondov et al., 2019), `KMA` (Clausen et al., 2018), catalog-indexed `BLAST`/`minimap2` | Reverse catalog screening over the same Stage 2/3 engine with a shared `mmap` split-block Bloom filter, multi-pool 16-thread scaling, reusable scratch tables, and `--closest-margin` attribution |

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
- **Edgar, R. (2021).** Syncmers are more sensitive than minimizers for selecting conserved k-mers in biological sequences. *PeerJ*, 9, e10805. [doi:10.7717/peerj.10805](https://doi.org/10.7717/peerj.10805)
- **Irber, L., Brooks, P. T., Reiter, T., Pierce-Ward, N. T., Hera, M. R., Koslicki, D., & Brown, C. T. (2022).** Lightweight compositional analysis of metagenomes with FracMinHash and minimum metagenome covers. *bioRxiv*. [doi:10.1101/2022.01.11.475838](https://doi.org/10.1101/2022.01.11.475838)
- **Groot Koerkamp, R., & Pibiri, G. E. (2024).** The mod-minimizer: A simple and efficient sampling algorithm for long k-mers. *24th International Workshop on Algorithms in Bioinformatics (WABI 2024)*, LIPIcs 312, 11:1-11:23. [doi:10.4230/LIPIcs.WABI.2024.11](https://doi.org/10.4230/LIPIcs.WABI.2024.11)
- **Groot Koerkamp, R., Liu, D., & Pibiri, G. E. (2025).** The open-closed mod-minimizer algorithm. *Algorithms for Molecular Biology*, 20, 4. [doi:10.1186/s13015-025-00270-0](https://doi.org/10.1186/s13015-025-00270-0)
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
- **Duda, J. (2013).** Asymmetric numeral systems: entropy coding combining speed of Huffman coding with compression rate of arithmetic coding. *arXiv:1311.2540*. [doi:10.48550/arXiv.1311.2540](https://doi.org/10.48550/arXiv.1311.2540)
- **Ottaviano, G., & Venturini, R. (2014).** Partitioned Elias-Fano indexes. *Proceedings of ACM SIGIR 2014*, 273-282. [doi:10.1145/2600428.2609615](https://doi.org/10.1145/2600428.2609615)
- **Pibiri, G. E., & Venturini, R. (2021).** Techniques for inverted index compression. *ACM Computing Surveys*, 53(6), 125. [doi:10.1145/3415148](https://doi.org/10.1145/3415148)
- **Alanko, J. N., Vuohtoniemi, J., Mäklin, T., & Puglisi, S. J. (2023).** Themisto: a scalable colored k-mer index for sensitive pseudoalignment against hundreds of thousands of bacterial genomes. *Bioinformatics*, 39(Suppl 1), i260-i269. [doi:10.1093/bioinformatics/btad233](https://doi.org/10.1093/bioinformatics/btad233)
- **Fan, J., Khan, J., Singh, N. P., Pibiri, G. E., & Patro, R. (2024).** Fulgor: a fast and compact k-mer index for large-scale matching and color queries. *Algorithms for Molecular Biology*, 19, 3. [doi:10.1186/s13015-024-00251-9](https://doi.org/10.1186/s13015-024-00251-9)
- **Steinegger, M., & Söding, J. (2017).** MMseqs2 enables sensitive protein sequence searching for the analysis of massive data sets. *Nature Biotechnology*, 35(11), 1026-1028. [doi:10.1038/nbt.3988](https://doi.org/10.1038/nbt.3988)
- **Shen, W., Lees, J. A., & Iqbal, Z. (2025).** Efficient sequence alignment against millions of prokaryotic genomes with LexicMap. *Nature Biotechnology*. [doi:10.1038/s41587-025-02812-8](https://doi.org/10.1038/s41587-025-02812-8)
- **Blumofe, R. D., & Leiserson, C. E. (1999).** Scheduling multithreaded computations by work stealing. *Journal of the ACM*, 46(5), 720-748. [doi:10.1145/324133.324234](https://doi.org/10.1145/324133.324234)
- **Rust infrastructure**: `jamhash` (64-bit bijective k-mer hashing), `foyer` (hybrid RAM/disk block cache), `OpenDAL` (S3 byte-range I/O), and `iroh` (Ed25519-authenticated peer-to-peer QUIC networking).
