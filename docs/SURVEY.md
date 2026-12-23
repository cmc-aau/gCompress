# Survey: compressing large collections of genome assemblies

Compiled 2026-12-18 for gCompress. Numbers are as reported by the cited sources unless marked
"(unverified)"; our own measurements are in `bench/` and `docs/DESIGN.md`.

## Tools installed in `third_party/`

| Tool | Version / commit | Build | Approach | Access granularity |
|---|---|---|---|---|
| AGC | v3.2.5 (`9ec6cfa`, 2026-10-16) | `make agc libagc` with gcc-toolset-14 (the Python bindings target fails against system Python 3.6 and is skipped) | Splits genomes at splitter k-mers, groups homologous segments, ZSTD with in-group references | Per-sample, per-contig, per-range |
| MBGC | v2.1.6 "MBGC2" (`fef6376`, 2026-08-29) | CMake, gcc-toolset-14 | Minimizer-based matching against all previously compressed genomes (incl. reverse complement), literals to a backend coder | Per-file extraction (pattern filter), but decodes the stream sequentially |
| Hecate | 1.0 (`76b4836`, 2026-09-02), arXiv:2603.15390 (Szewczyk & Rahmann) | `cargo build --release` | Stream separation (CTRL/NUC/CASE/HDR/EXTRA) + pluggable codecs (zstd, xz, BWT, order-k Markov mix, rANS); referential mode via diff against a reference `.he` | Per-sequence / range slicing with `--index` |
| MiniPhy | `fbc293c` (2026-06-19) | Snakemake 7.32 driver env in `third_party/envs/miniphy`; per-rule envs in `miniphy/.conda` (create with `make conda CONDA_FRONTEND=conda`; the mamba-2 frontend fails silently with Snakemake 7) | Phylogenetic batching (species → batches ≤ N genomes, "dustbin" for small species), tree-ordered `tar` + `xz -9` (or MBGC back-end) | Per batch only |

| PhyloPack | 0.1.0 (`af7959f`, 2026-10-05); [github](https://github.com/tam-km-truong/PhyloPack) | conda env `third_party/envs/phylopack` (python 3.11 + attotree) + `pip install`; `bin/phylopack` is a wrapper that puts attotree on PATH | **Ordering only, no compression.** Builds a skeleton tree (attotree/NJ) on a subset of genomes, places the rest onto it, outputs a global order that can be cut into batches. README reports ATB 2024-08 (~2.4 M genomes; "major species", ~93%) → < 15 GB with MBGC (~7 KB/genome), ~33 GB with AGC | n/a |
| genopack | `e55ebc7` (2026-12-03); [github](https://github.com/genomewalker/genopack) | CMake with gcc-toolset-14, against a static zstd 1.5.7 built in `genopack/_deps_zstd` (the system zstd 1.4.4 is too old) | One block per genome: 2-bit packing + zstd, and in genus shards a delta of exact matches against 5 reference genomes. Also sketches, taxonomy and quality scoring. Measured below | Per genome, per range |

Binaries are linked in `third_party/bin/`.

### PhyloPack publications (Truong, Lavenier, Peterlongo, Břinda; Univ. Rennes/Inria/IRISA)

There is no journal paper or preprint yet. The work appears as posters and an abstract, all CC BY 4.0, with PDFs in `docs/refs/`:
* **RECOMB 2026 poster**, "PhyloPack: scalable phylogenetic ordering for million-genome compression" (May 2026). [hal-05668000](https://hal.science/hal-05668000v1)
* **ECCB 2026 poster**, "PhyloPack: phylogenetic ordering for better compression of million-genome bacterial collections" (Aug 2026). [hal-05852316](https://hal.science/hal-05852316v1)
* **DSB 2026 abstract**, "Phylogenetic ordering and batching of million-genome collections for reduced storage and faster retrieval" (Feb 2026). [hal-05584462](https://hal.science/hal-05584462v1)
* Earlier: SeqBIM 2025, "Optimized phylogenetic batching of million-genome collections…". [hal-05448733](https://inria.hal.science/hal-05448733v1)

**Method.** Genomes are clustered by species. Within each cluster: (1) randomly sample *r* skeleton genomes; (2) build a skeleton tree with attotree/NJ; (3) place the remaining genomes at their nearest skeleton neighbour using Mash; (4) refine locally with attotree. The result is one global order, cut into batches whose size suits the application.

**Reported results (posters):**
| Collection | Method | Size |
|---|---|---|
| ATB v0.3, 2.44 M genomes | MiniPhy + xz | 103.3 GB (major spp. 56.8 + remainder 46.6) |
| | PhyloPack + xz | 74.6 GB (34.9 + 39.6) |
| | PhyloPack + AGC | 89.7 GB (32.8 + 56.8) |
| | **PhyloPack + MBGC** | **41.3 GB** (major spp. 14.3 GB ≈ 7 KB/genome; remainder 158k genomes 27.1 GB ≈ **171 KB/genome**) |
| 661k | PhyloPack + AGC | 44.6 KB/genome, **0.42 s** per-genome access, vs AGC default 42.2 KB/genome and 8.9 s |
| **GTDB R226 (715k, incl. MAGs)** | PhyloPack (compressor not stated; presumably MBGC) | **193 GB** |

Two points matter most for gCompress. First, GTDB R226 → 193 GB is the closest published baseline to our target. Second, the ATB "remainder" (mixed or rare species) costs ~25× more per genome than major species. That matches our finding that GTDB's diverse fraction dominates archive size. The authors also report that PhyloPack + AGC is now used in the ATB CLI.

## genopack measured against gCompress (2026-12-21)

genopack (C++20, MIT) is the storage layer of a larger toolkit: OPH sketches, tetranucleotide profiles, a contig
index, a taxonomy tree with NCBI taxdump export, CheckM-like quality scoring, and dereplication views for the
author's `geodesic`. Its changelog describes GTDB R232 builds of 5–9.5 million genomes. Compression is one part
of it, and the codec is simple (`src/shard.cpp`, `src/mem_delta.cpp`):

- **Shards** hold one genus each, up to 512 MB of FASTA. Every genome is a block of its own.
- **Default codec:** the first 5 genomes of a shard are packed to 2 bits per base and compressed with zstd -6.
  Every other genome is coded as exact matches against those 5 (seeds of 31 bases every 16), with the bases left
  over stored as text and compressed with zstd -3. The delta is kept only if it is at most 70% of the size of
  the genome compressed on its own; otherwise the genome is stored as 2-bit + zstd.
- **One genome** decodes from its own block plus at most the 5 reference genomes of its shard; ranges decode only
  the 64 kb pieces they cover.
- **Output** keeps headers and sequence but not line breaks: lines are rewritten at a fixed width.

**Method.** Both tools at 16 threads with their defaults, on the sparse set and Campylobacterales of DESIGN §20,
with the gCompress of `main` (a89549f). genopack was built twice: as it comes, and with the sketches and quality
indexes off (`--no-sketch --no-gstx --no-pcore`) to isolate sequence storage. Queries used the same 30 genomes and
10 genera as DESIGN §20.2, with the two tools run alternately. The host was loaded throughout by other work (load
about 220 on 96 cores), which inflates wall times more than CPU times. Script and raw numbers:
`bench/review/genopack_vs_gcompress_*`.

| | Sparse: gCompress | Sparse: genopack | Campylobacterales: gCompress | Campylobacterales: genopack |
|---|---|---|---|---|
| Genomes, sequence | 738, 2.45 Gbp | | 14,392, 25.4 Gbp | |
| Archive | **305.6 MB** (1.00 bits per base) | sequence only 609.4 MB (1.99 bits per base), **2.0x**; default 918.7 MB, 3.0x | **725.6 MB** (0.23 bits per base) | sequence only 4,816 MB (1.51 bits per base), **6.6x**; default 5,953 MB, 8.2x |
| Build: CPU time, wall time, peak memory | 664 s, 126 s, 6.9 GB | sequence only 146 s, 27 s, 3.7 GB; default 259 s, 52 s, 2.1 GB | 2,460 s, 293 s, 28.8 GB | sequence only 1,376 s, 89 s, 5.6 GB; default 2,462 s, 279 s, 2.7 GB |
| One genome, mean (slowest) | 1.80 s (3.45 s) | **0.08 s** (0.14 s) | 0.61 s (1.52 s) | **0.07 s** (0.09 s) |
| One genus, mean (slowest) | 1.90 s (4.58 s) | **0.12 s** (0.14 s) | 0.89 s (1.94 s) | **0.04 s** (0.05 s) |
| Every genome as one stream: wall, CPU, peak memory | **4.7 s**, 45 s, 2.2 GB | 7.8 s, 8 s, 5.8 GB | **9.9 s**, 112 s, 7.3 GB | 56.6 s, 56 s, 34 GB |
| Every genome to its own file: wall, CPU | | | 9.2–12.4 s, 124–145 s | **4.2–4.3 s**, 54–55 s |

Every genome genopack returned had the same headers and sequence as its source, case included (738 of 738 and
14,392 of 14,392); none was byte-identical, because of the rewritten lines. gCompress returns the original bytes
and checks them against stored MD5s.

**What this shows.** On diverse genomes genopack stays at the 2 bits per base of its packing, twice gCompress's
size. Where genomes are related it captures much less of the redundancy: only exact matches against 5 genomes
per genus, against gCompress's matches to every earlier genome in a pack plus its literal model. Scaled by
pack class, R232 would take very roughly 500 GB in genopack against 133 GB in gCompress (an extrapolation, not
measured). In return, single-genome and genus queries are 10–25x faster, since a genome never waits on the ones
before it, and full decoding takes about half the CPU time. gCompress's single-genome cost is the price of its
size: a genome deep in a pooled pack decodes everything ahead of it (REVIEW §4).

Ideas from genopack that would cost gCompress's codec nothing: a contig-accession → genome lookup, archives in
several parts built on several nodes and read as one, deleting genomes by tombstone, and NCBI taxdump export.

## Other tools — maximum compression

| Tool | Ref | Approach | Reported result | Random access |
|---|---|---|---|---|
| Phylogenetic compression (MiniPhy, protocol 1) | Břinda et al., *Nat Methods* 22:692 (2025); [github](https://github.com/karel-brinda/miniphy) | Species clusters, tree order, xz | 661k collection: gzip 805 GB → 29.0 GB (xz) / **20.7 GB (MBGC back-end)**, ≈31 KB/genome; accession order is ~4.2× worse | Batch |
| AllTheBacteria distribution | Hunt et al. 2024, [bioRxiv](https://www.biorxiv.org/content/10.1101/2024.03.08.584059); [docs](https://main--allthebacteria.netlify.app/docs/assemblies/) | MiniPhy batches (≤~4,000 genomes, `tar.xz`) | r0.2: ~3.1 TB `.fa.gz` → 89 GB | Batch |
| GDC 2 | Deorowicz et al., *Sci Rep* 2015; [github](https://github.com/refresh-bio/GDC2) | Two-level LZ vs references | ~9,500× on 1,092 human genomes; not tuned for bacteria | Per genome |
| NAF | Kryukov et al., *Bioinformatics* 2019; [github](https://github.com/KirillKryukov/naf) | 4-bit packing + zstd, separate header/seq/mask streams | Close to MFCompress ratio on single files, much faster | None (whole-file) |
| MFCompress | Pinho & Pratas 2014 | Finite-context models + arithmetic coding | Strong per file, no long-range cross-genome matching | None |
| RLZ / relative LZ | Kuruppu et al. 2010; Deorowicz & Grabowski [arXiv:1103.2351](https://arxiv.org/abs/1103.2351) | LZ parse of each genome against a reference | Excellent within species | Per genome / range |
| Logan | [github](https://github.com/IndexThePlanet/Logan) | One `.fa.zst` per SRA run | 0.31 PB contigs | Per file |

## Other tools — query / random access oriented

| Tool | Ref | Approach | Notes |
|---|---|---|---|
| BGZF + faidx | [htslib](https://github.com/samtools/htslib) | 64 KB gzip blocks + index | gzip ratio only; parallel decode |
| zstd seekable format | [zstd contrib](https://github.com/facebook/zstd/tree/dev/contrib/seekable_format) | Independent frames + seek table | Frame size trades ratio vs access |
| sfasta | [github](https://github.com/jguhlin/sfasta) | Rust; per-stream codecs + ID index | Stale since 2022; useful design reference |
| FASTAFS | *BMC Bioinf* 2021 | 2/4-bit + zstd, FUSE mount | Per-range |
| Phylign (MiniPhy + COBS) | [github](https://github.com/AllTheBacteria/Phylign) | Batch archives + COBS k-mer index → minimap2 | 661k: 29 GB seqs + 73 GB index |
| LexicMap | *Nat Biotech* 2025; [github](https://github.com/shenwei356/LexicMap) | Probe k-mer seed index storing sequences | Alignment-oriented; TB-scale index (unverified) |
| Themisto / SBWT, Fulgor, GGCAT, MetaGraph | various (2023–2025) | Coloured (compacted) de Bruijn graphs | k-mer → genome queries; not lossless assembly storage |
| r-index / Movi | Movi 2 (2025) | Run-length BWT | Pattern search; extraction slow |

## How data are distributed today

* **GTDB R232**: 901,341 genomes in 199,923 species. Only species representatives are shipped as
  sequence (`gtdb_genomes_reps.tar.gz`, ~179 GB); other genomes come from NCBI as individual `.fna.gz`.
* **AllTheBacteria**: MiniPhy `tar.xz` batches (batch-level access only), plus individual `.fa.gz` on AWS/ENA.

## Takeaways for gCompress

1. **Grouping/ordering dominates.** Species-level grouping gives 28–39× over gzip on 661k; accession order is ~4× worse. GTDB taxonomy supplies the grouping for free.
2. **Long-range matching with reverse complements** is what separates MBGC from xz (20.7 vs 29.0 GB on 661k).
3. **GTDB is far more diverse than 661k/ATB.** 15.5% of R232 genomes are singleton species and the 199,923 species representatives hold ~700 Gbp of largely non-redundant sequence. That sequence, not the within-species redundancy, will set the archive size (see `DESIGN.md`).
4. **Independent blocks** (taxon-sized) give parallel full decode (req. 2), taxon extraction (req. 3) and bounded single-genome extraction (req. 4) simultaneously.
5. **Keep headers/contig structure in separate streams** (NAF, Hecate, sfasta) so catalogue queries never touch sequence.
6. k-mer indexes (COBS, Themisto, LexicMap…) solve *search*, not storage; they could be optional add-ons later.
