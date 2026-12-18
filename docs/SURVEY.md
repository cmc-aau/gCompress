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
