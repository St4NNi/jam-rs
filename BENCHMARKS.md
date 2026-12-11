<!-- Measured speed, memory, index size, and accuracy benchmarks for jam-rs. -->
<!-- Copyright (c) 2023-2026 Sebastian Beyvers -->
<!-- SPDX-License-Identifier: MIT -->

# jam-rs Benchmarks

This document collects measured index build, search speed, memory, accuracy, and server latency results for **jam-rs 0.11** alongside `LexicMap v0.10.0`, `megablast` (`BLAST 2.17.0+`), and `minimap2 2.31-r1302`.

> **Revision note:** The multi-collection tables below (`n1000`, GTDB, AllTheBacteria, and `jam serve`) were recorded on earlier pre-unification 0.11 minimizer builds (see the exact commit revision noted beside each table) prior to switching to unified open-closed mod-minimizers, trailing in-page bucket tables, and inline fused lookup filtering. Those tables will be re-measured once the benchmark shards are rebuilt in place.

All numbers below come from recorded runs with exact binary revisions, storage regimes, repeat counts, and caveats stated next to each table. No cross-scale extrapolations are mixed into measured tables.

### Key takeaways

- **Fast and compact on everyday hardware (8 cores, 16 GiB RAM, cold cache):** On 1,000 SPIRE metagenomes (`242 Gbp`), `jam-rs` (`-i 0.95`) answers `SecY` in **3.8 s** and a plasmid query in **1.6 s** at `<= 0.60 GiB` RSS (**22.6x to 281x faster** than `LexicMap`, **88x to 248x faster** than `megablast`) with identical 95%-identity hits.
- **17.8x faster index build at half the disk size:** On GTDB (`401,883` genomes, 48 threads), jam-rs builds a **499.7 GB** index in **34 min 56 s** vs. `LexicMap`'s **970.8 GB** in **10 h 21 min**, and searches `SecY`, `16S`, and `Plasmid` **7.4x to 24.8x faster** while matching `LexicMap` defaults within `0.03%` at 0.95 identity (and finding extra `blastn`-confirmed hits at 0.80).
- **Direct S3 search and sub-second serving:** Across AllTheBacteria (`2.76 M` assemblies, `3.67 TB` on S3), `jam-rs` searches `SecY` cold in **208.5 s** (warm **30.4 s**) on 8 cores / 16 GiB. With `jam serve` over S3 (`n1000`, warm pins), 5 to 300 kb plasmid queries return in **0.29 to 1.12 s** median.
- **Know the limit:** Default `k = 25, w = 100` is built for genes, plasmids, and contigs (`~1 kb+`), not noisy short reads (`<= 500 bp` below 95% identity).

## Contents

- [Benchmark setup and scoring rules](#benchmark-setup-and-scoring-rules)
- [1,000 SPIRE metagenomes (`n1000`, 242 Gbp)](#1000-spire-metagenomes-n1000-242-gbp)
- [GTDB (401,883 genomes)](#gtdb-401883-genomes)
- [AllTheBacteria (2,763,297 assemblies on S3)](#allthebacteria-2763297-assemblies-on-s3)
- [Interactive search server (`jam serve` over S3)](#interactive-search-server-jam-serve-over-s3)
- [Where jam-rs is not the best fit](#where-jam-rs-is-not-the-best-fit)

---

## Benchmark setup and scoring rules

Every comparator run targets realistic everyday hardware rather than a giant RAM machine:

- **Resources**: 8 physical CPU cores (`--hint=nomultithread`) and a **16 GiB** cgroup memory limit (including OS page cache), with 48-core / 96 GiB controls included where noted.
- **Cold cache**: Before each cold search, index and sequence files are evicted from the OS page cache (`fadvise`) and verified with a residency census (0% resident). Ceph server-side caches are not controlled (client-cold).
- **Equal hit scoring**: All tools are evaluated from their raw base-level alignments using a single common segment-rule scorer (`score_cigar`, half-query coverage, maximal local stretches of >= 40 columns at or above the identity limit). Comparators are run permissively (`LexicMap --align-min-match-pident 80`, `megablast -perc_identity 80 -dust no`, `minimap2 -x asm20 -c --eqx -N 100000 -p 0.1`) so no tool loses 95%-identity stretches nested inside lower-identity rows.
- **Binaries**: Unless noted otherwise, `jam-rs` rows use the 0.11 release-candidate line (`d2faf3e` on `n1000`; `d7994ff`, matching `3f5a086`, on GTDB, AllTheBacteria, and `jam serve`), `LexicMap v0.10.0`, `BLAST 2.17.0+`, and `minimap2 2.31-r1302`.

---

## 1,000 SPIRE metagenomes (`n1000`, 242 Gbp)

### Matched search speed and accuracy (Ceph, cold cache, 8 cores, 16 GiB)

Three cold repeats per tool on shared AMD EPYC cluster nodes reading directly from Ceph network storage (no local NVMe copy). Queries are `SecY` (*E. faecalis*, 1,299 bp) and plasmid `CP115019.1` (*Serratia nevei*).

| Query | Tool and setting | Median wall | Min to max | Median CPU | Peak RSS | Pairs at 0.95 | Pairs at 0.80 |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: |
| `SecY` | **jam-rs `-i 0.95`** | **3.8 s** | 3.8 to 6.6 s | 13 s | **0.60 GiB** | **28** | 28 |
| `SecY` | **jam-rs `-i 0.8`** | **4.6 s** | 4.5 to 5.1 s | 14 s | **0.57 GiB** | **28** | **42** |
| `SecY` | LexicMap v0.10.0 | 86.0 s | 85.7 to 87.3 s | 106 s | 1.93 GiB | 28 | 28 |
| `SecY` | megablast 2.17.0+ | 334.5 s | 327.8 to 342.3 s | 317 s | 15.88 GiB | 28 | 28 |
| `SecY` | minimap2 (`-I 1500M`) | 2,872.2 s | 2,771.2 to 3,109.4 s | 2,649 s | 10.24 GiB | 28 | 28 |
| `CP115019.1` | **jam-rs `-i 0.95`** | **1.6 s** | 1.6 to 2.0 s | 5 s | **0.43 GiB** | **2** | 2 |
| `CP115019.1` | **jam-rs `-i 0.8`** | **6.1 s** | 6.1 to 7.2 s | 15 s | **0.62 GiB** | **2** | **2** |
| `CP115019.1` | megablast 2.17.0+ | 396.7 s | 396.7 to 398.1 s | 383 s | 15.88 GiB | 2 | 2 |
| `CP115019.1` | LexicMap v0.10.0 | 449.0 s | 448.8 to 488.2 s | 385 s | 1.98 GiB | 2 | 2 |
| `CP115019.1` | minimap2 (`-I 1500M`) | 2,821.3 s | 2,715.7 to 2,845.0 s | 2,633 s | 10.23 GiB | 2 | 2 |

- At **0.95 identity**, all tools report the exact same 28 `SecY` pairs and 2 plasmid pairs. `jam-rs` (`-i 0.95`) is **22.6x faster than LexicMap**, **88x faster than megablast**, and **756x faster than minimap2** on `SecY` (and **281x / 248x / 1,763x faster** on the plasmid) while staying at **0.43 to 0.60 GiB** peak RSS.
- At **0.80 identity**, `jam-rs` (`-i 0.8`) finds 14 additional `SecY` pairs missed by the other tools. An independent per-assembly validation with sensitive `blastn -word_size 7` confirmed **14 of 14** extra pairs under the same segment scorer.
- `minimap2` requires a `-I 1500M` multipart index to stay inside the 16 GiB cgroup (a `-I 3G` index was OOM-killed at 16.7 GiB), so it streams all 793 GB of index parts on every query.

### Index size and build cost (`n1000`, 242 Gbp)

| Tool | Index size | Build wall | Peak RSS | Threads | Notes |
| --- | ---: | ---: | ---: | ---: | --- |
| **jam-rs 0.11** | **87.4 GB** | **10 min 13 s** (613 s) | **18.5 GB** | 32 | Packed sequences 61.2 GB, sketch + locators 25.7 GB (`5c90296` build; `9d2199a` searched size 87.4 GB) |
| megablast (`makeblastdb`) | 109.9 GB | 120 min (sum of 100 parts) | 3.8 GB | 1 / part | 100 parts of 10 assemblies; wall is sum over parts, not parallel elapsed time |
| LexicMap v0.10.0 | 257.7 GB | 3 h 38 min (13,109 s) | 58.8 GB | 16 | 32-thread trial took 3 h 29 min at 59.8 GB RSS |
| minimap2 2.31 (`-I 1500M`) | 793.2 GB | 1 h 39 min (5,928 s) | 16.0 GB | 64 | Plus 474 s FASTA rename step before indexing |

*Note:* The `n1000` index builds used different thread counts and cluster nodes, so treat build wall times above as indicative rather than a strictly matched build benchmark. See the GTDB build below for a 48-thread comparison at 401,883 genomes.

---

## GTDB (401,883 genomes)

Same-hardware comparison between `jam-rs` (`d7994ff`, code of `3f5a086`) and `LexicMap v0.10.0` (both default settings and documented README settings, with `-a` to output CIGARs for scoring). Both indexes live on Ceph and are evicted before each run. Queries come directly from LexicMap's own benchmark set (`SecY`, `16S`, plasmid `pCUVET18-1784.4`, and a 1,033-gene `AMR` batch).

### GTDB index build (48 threads)

| Tool | Index size | Build wall | CPU time | Peak RSS |
| --- | ---: | ---: | ---: | ---: |
| **jam-rs 0.11** (`bd3c74f`) | **499.7 GB** | **34 min 56 s** | 64,595 s | 59.7 GiB |
| LexicMap v0.10.0 | 970.8 GB | 10 h 20 min 50 s | 1,520,964 s | 53.5 GiB |

`jam-rs` builds the 401,883-genome GTDB index **17.8x faster** (23.5x less CPU) and produces a **1.94x smaller** index.

### GTDB search speed (cold Ceph, 8 cores / 16 GiB)

| Query | jam-rs `-i 0.95` | jam-rs `-i 0.8` | LexicMap defaults (`-a`) | LexicMap README (`-a`) | Speedup (`jam-rs` 0.95 vs. LexicMap defaults) |
| --- | ---: | ---: | ---: | ---: | ---: |
| `SecY` | **9.6 s** (3 runs, 1.26 GB RSS) | 12.7 s (3 runs) | 238.2 s (3 runs, 1.8 GB RSS) | 235.2 s (3 runs) | **24.8x** |
| `16S` | **115.3 s** (3 runs, 1.26 GB RSS) | 371.7 s (1 run) | 849.7 s (1 run, 6.8 GB RSS) | 822.6 s (1 run) | **7.4x** |
| `Plasmid` | **52.0 s** (3 runs, 1.26 GB RSS) | 75.1 s (3 runs) | 859.0 s (1 run, 5.7 GB RSS) | 822.8 s (1 run) | **16.5x** |
| `AMR` (1,033 queries) | **40 min 27 s** (2,427 s, local out) | 2 h 17 min (8,271 s) | > 4 h 30 min (cancelled unfinished) | not run | **>= 6.7x** |

**48-core / 96 GiB control runs (median of 3 repeats each):**
- `SecY`: `jam-rs` (`-i 0.95`) **7.2 s** vs. LexicMap **52.3 s** defaults / **49.1 s** README (**7.2x / 6.8x faster**).
- `16S`: `jam-rs` (`-i 0.95`) **63.7 s** vs. LexicMap **193.7 s** defaults / **188.1 s** README (**3.0x faster**).
- `Plasmid`: `jam-rs` (`-i 0.95`) **23.2 s** vs. LexicMap **224.7 s** defaults / **217.2 s** README (**9.7x / 9.4x faster**).

*(Note on `AMR`: an initial `jam-rs` AMR attempt writing output directly to Ceph hit a transient OS error 11 while a LexicMap AMR job was writing to the same Ceph share; both the Ceph retry in 2,677.2 s and the local-output run in 2,426.9 s completed all 1,033 queries with identical 1,323,341 segment pairs.)*

### GTDB pair agreement and independent `blastn` validation

All GTDB discordant pairs at 0.95 (16,070 distinct pairs) and seeded samples at 0.80 were independently aligned with `blastn -word_size 7 -dust no -soft_masking false` under a conservative confirmation rule (+2% coverage margin).

| Query | Segment pairs at 0.95 (`jam-rs` / Lex defaults / Lex README) | Segment pairs at 0.80 (`jam-rs` / Lex defaults / Lex README) |
| --- | --- | --- |
| `SecY` | **2,313** / 2,313 / 2,311 | **5,426** / 4,825 / 2,356 |
| `16S` | **82,506** / 82,412 / 66,575 | **260,812** / 258,974 / 117,413 |
| `Plasmid` | **3,193** / 3,192 / 3,088 | **3,234** / 3,229 / 3,213 |

Overall, `jam-rs` **matches the pair set of LexicMap defaults within 0.03% at 0.95 and finds additional validated pairs at 0.8**:

- At **0.95 vs. LexicMap defaults**: `SecY` sets are identical (2,313 shared). On `16S`, independent `blastn` confirmed 20 jam-rs-only hits (0.024% LexicMap miss share) and 12 LexicMap-only hits (0.015% jam-rs miss share) out of ~82,400 pairs (all 12 jam-rs misses reached Stage 3 alignment on one 1,542 bp query and fell a few bases below the 771-base half-query cutoff rather than being missed by seeds). On `Plasmid`, 0 confirmed misses occurred.
- At **0.95 vs. LexicMap README settings**: `jam-rs` recovered **15,659** independently confirmed extra `16S` pairs, **80** extra plasmid pairs, and **2** extra `SecY` pairs.
- At **0.80 vs. LexicMap defaults**: sampled `blastn` validation estimated **~439** extra true `SecY` pairs missed by LexicMap (95% CI 399 to 473) and **~1,362** extra `16S` pairs missed by LexicMap vs. **~646** missed by `jam-rs`.

---

## AllTheBacteria (2,763,297 assemblies on S3)

Full 2.76-million-genome AllTheBacteria index (**3.67 TB** across 10 shards stored on Giessen S3), searched directly over S3 byte ranges with `jam-rs` (`d7994ff`, code of `3f5a086`) at `-i 0.95` on **8 physical cores and a 16 GiB cgroup**.

- **Cold S3**: empty cache directory, zero local pins, default flags.
- **Warm S3**: header, sketch, and locator pins staged once on local disk (`842.6 GB` total in 53 min 50 s; all packed sequences stay on S3), run with `--memory 1GiB --disk 850GiB`. "Cleared" clears the transient block cache before the query; "filled" reuses warmed blocks on repeat queries.

| Query | Hits | Cold S3 (8 cores) | Warm S3, cleared cache (8 cores) | Warm S3, filled cache (8 cores) | Cold Peak RSS | Cold-to-warm speedup |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `SecY` | 12,083 | **208.5 s** (2 runs) | **64.9 s** (3 runs) | **30.4 s** (3 runs) | 11.1 GiB | **3.2x / 6.9x** |
| `16S` | 1,381,456 | **2,211 s** (36.9 min, 2 runs) | **1,840 s** (30.7 min, 1 run) | **1,850 s** (30.8 min, 1 run) | 11.4 to 11.7 GiB | **1.2x** |
| `Plasmid` | 17,119 | **781 s** (13.0 min, 1 run) | 838.5 s (3 runs) | 850.5 s (3 runs) | 11.1 GiB | ~0.9x (compute-bound) |

- Every warm run produced the exact same hit set as the corresponding cold S3 run.
- **Why warming helps `SecY` by 6.9x but `16S` and `Plasmid` much less**: `SecY` is I/O- and latency-bound (441 s CPU in 208 s cold wall), whereas `16S` (~7,100 to 8,100 CPU s) and `Plasmid` (~4,000 to 6,500 CPU s) are dominated by Stage 3 base-level alignment across tens of thousands to 1.38 million matching genomes.
- On 48 cores (96 GiB), filled-warm `SecY` ran in **27.9 s** (median of 3 repeats).
- *Cross-machine context only:* Published `LexicMap` S3 times on AllTheBacteria (AWS, 48 vCPU, different hardware and ATB snapshot) are 750 s for `SecY` and 6,840 s for `16S`; `jam-rs` completed cold S3 on 8 physical cores in 208.5 s and 2,211 s, and warm `SecY` in 30.4 s.

---

## Interactive search server (`jam serve` over S3)

End-to-end client latency for 312 sequential queries against a warm `jam serve` instance backed by `s3://` (`n1000`, 1,000 SPIRE metagenomes, 87.4 GB index) on **8 physical cores and a 16 GiB cgroup** (`jam-rs` `d7994ff`). `jam index warm` staged headers (`3.9 MiB` in RAM), sketch (`10.5 GiB` on disk), and locators (`13.9 GiB` on disk) in 70.2 s; all packed sequences remained on S3 and were fetched on demand through the `foyer` block cache (`6 GiB` RAM / `125.6 GiB` disk budget).

| Query length class | Runs | Median wall | p90 wall | Max wall | Hits per run |
| --- | ---: | ---: | ---: | ---: | ---: |
| Plasmid, 5 kb | 60 (20 queries x 3) | **0.92 s** | 1.47 s | 3.02 s | 0 to 144 |
| Plasmid, 20 kb | 60 (20 queries x 3) | **0.29 s** | 0.92 s | 5.73 s | 0 to 14 |
| Plasmid, 50 kb | 60 (20 queries x 3) | **0.82 s** | 1.72 s | 3.02 s | 0 to 99 |
| Plasmid, 100 kb | 60 (20 queries x 3) | **0.82 s** | 2.08 s | 3.33 s | 0 to 65 |
| Plasmid, 300 kb | 60 (20 queries x 3) | **1.12 s** | 2.53 s | 4.49 s | 0 to 28 |
| Long control, 0.5 Mb | 3 | **1.02 s** | 1.77 s | 1.77 s | 0 |
| Long control, 1 Mb | 3 | **1.57 s** | 2.83 s | 2.83 s | 0 |
| Long control, 2 Mb | 3 | **5.54 s** | 8.54 s | 8.54 s | 0 |
| Long control, 5 Mb | 3 | **38.99 s** | 47.05 s | 47.05 s | 4 |

All 312 searches succeeded (wall time includes client startup and QUIC round-trip). Typical 5 to 300 kb plasmid searches answer in **0.3 to 1.1 s** median (p90 <= 2.5 s) even with packed sequences remaining on S3.

---

## Where jam-rs is not the best fit

jam-rs's default assembly index (`k = 25, w = 100`) is built for **genes, plasmids, and contigs (~1 kb to several Mb)**, not noisy short-read mapping. On very short, divergent reads, a 25-mer window (`w + k - 1 = 124` bp) only fits a few windows inside the entire read, so sensitivity drops below dedicated read mappers or denser seed indexes.

Simulated Badread recovery (2,000 reads per cell across 10 genomes, scored at 0.80 identity, half-read coverage; measured on preview `9d2199a`):

| Read length | Simulated identity | jam-rs `-i 0.8` | LexicMap | megablast | minimap2 `map-ont` |
| --- | ---: | ---: | ---: | ---: | ---: |
| 250 bp | 85% | 362 | 719 | 383 | 430 |
| 250 bp | 90% | 1,245 | 1,622 | 1,409 | 1,793 |
| 250 bp | 95% | 1,863 | 1,987 | 1,999 | 2,000 |
| 500 bp | 90% | 1,800 | 1,955 | 1,894 | 1,999 |
| 1,000 bp | 90% | 1,975 | 2,000 | 1,994 | 2,000 |
| 1,000 bp | 95% | 2,000 | 2,000 | 2,000 | 2,000 |
| 2,000 bp | 95% | 2,000 | 2,000 | 2,000 | 2,000 |

For noisy short reads (<= 500 bp below 95% identity), use a dedicated read aligner such as `minimap2`, `bowtie2`, or `bwa-mem2`, or build a denser jam-rs index (`-k 21 -w 10` or smaller) if searching a small catalog.
