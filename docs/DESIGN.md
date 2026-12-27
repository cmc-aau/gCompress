# gCompress — design proposal (draft v0.1, 2026-12-18)

gCompress is a lightweight **Rust** command-line tool and library, with its own storage format,
for compressing every genome assembly in GTDB. Third-party compressors in `third_party/`
(AGC, MBGC, MiniPhy in C++/Python; Hecate in Rust) are used only as benchmarks. No code is copied from
them, which also avoids licence entanglement (Hecate is GPL/AGPL; AGC and MBGC are MIT-like).

## 1. Requirements

| # | Requirement | Target |
|---|---|---|
| R1 | High compression | Beat the best published GTDB number (PhyloPack: 193 GB for R226, 715k genomes) on R232 (901k); stretch goal ≤ 150 GB |
| R2 | Decode **all** genomes, any order, as fast as reading the original files from disk | Wall time ≤ `zcat` of the NCBI `.fna.gz` files with the same thread count; output-bound, not CPU-bound |
| R3 | Decode all genomes of a GTDB taxon | Touches only the packs holding that taxon; minutes, not hours, for the largest species |
| R4 | Decode one genome or a list | Seconds per genome is acceptable |
| — | Lossless | Byte-identical FASTA to the decompressed NCBI file (headers, line width, case, IUPAC) |

## 2. What the data look like (GTDB R232)

* 901,341 genomes, 3.23 Tbp, mean 3.58 Mb, mean 153 contigs (138 M contigs total).
* 199,923 species. **15.5% of genomes are singleton species**; species with ≥ 100 genomes hold
  46.7% of genomes; the 53 species with ≥ 1,000 genomes hold 27.6%.
* Format profile from 2,000 random genomes (`bench/random2000_profile.tsv`):
  all files use 80-column lines with no irregular lines, no lowercase, no CRLF;
  39% contain N (4×10⁻⁴ of bases); 2% contain other IUPAC codes (2×10⁻⁶ of bases);
  headers average 125 B/contig ≈ 16.5 KB/genome (≈ 15 GB raw for R232).
* Paths: `/srv/db/gtdb/genomes/ncbi/release232/genome_dirs.tsv`; the taxonomy join is in
  `data/gtdb_r232/gtdb_r232_genomes.tsv` (accession, fna.gz path, GTDB taxonomy).

**Implication.** Within-species redundancy compresses to ~30 KB/genome (see §3), so the ~700k
non-representative genomes cost only tens of GB. The ~200k species representatives (~700 Gbp of
largely novel sequence) cannot be matched against anything closer than a congener. At ~1.9 bits/base
they alone are ~160 GB. **That novel sequence, not the redundancy, sets the archive size.** Two levers
matter most:
(a) a good entropy coder for unmatched bases, and (b) grouping congeneric species so that partial
matches at 80–95% ANI are exploited.

## 3. Smoke-test benchmark (16 threads; `scripts/bench_tools.sh`, results in `bench/results_*.tsv`)

Full tables are in §9. Findings:

1. **Within a species, MBGC wins by a wide margin.** *E. albertii* (298 genomes, 1.47 GB): MBGC `-m3` 9.7 MB (152×, 32.6 KB/genome; 7 s to compress, 3 s to decompress). MiniPhy (tree order, xz) 21.5 MB, AGC `-a` 79 MB, AGC default 110 MB, Hecate-markov 34 MB, xz-9 54 MB, zstd-19-long 96 MB.
2. **Across unrelated species nothing helps much.** 300 random species reps (0.94 GB): every tool lands at **1.86–2.0 bits/base**. MBGC 215 MB, Hecate-bwt 223 MB, MiniPhy-xz 225 MB, Hecate-zstd 226 MB, Hecate-markov 233 MB, AGC 244 MB, NCBI gzip 271 MB. Heavier context models (Hecate-markov) do not help here.
3. **Congeneric grouping helps a lot.** The 376 *Novosphingobium* species reps (1.38 GB) compress to **227 MB with MBGC (1.35 bits/base)**, versus zstd-19 359 MB and gzip 395 MB. GTDB species within a genus share enough sequence for long-range matching to pay off. Packing small species by genus is therefore a first-order design decision.
4. **Ordering matters for windowed coders, not for MBGC.** xz on *E. albertii*: random 59.2 MB, accession 53.8 MB, PhyloPack 43.7 MB. MBGC: 9.57 / 9.71 / 9.56 MB, flat because it matches against every earlier genome in the batch. Ordering will matter again for gCompress's random-access mode (anchors) and for where packs are cut.
5. **Line breaks hurt LZ coders.** MiniPhy runs `seqtk seq -U` (one line per sequence, uppercase), so its output is *not* byte-exact. That accounts for most of its 2× xz advantage over our raw-FASTA xz runs. gCompress strips layout into its own stream (§4.3).
6. **Decode speed.** MBGC decodes *E. albertii* at ~490 MB/s (redundant sequence is cheap) but the diverse reps at only ~30 MB/s (literal coding dominates). Parallel `zcat` of the original files, warm cache, 16 threads: 1.95 s for 1.47 GB. So R2 will be won or lost on the diverse fraction, and it needs parallelism across packs.

**Size estimate for R232 (rough).** Species reps: 654.7 Gbp. At 1.86 bpb (random grouping) that is ~152 GB; at 1.35 bpb (genus grouping, if *Novosphingobium* is typical) ~110 GB. Non-reps: 701k genomes at ~30–60 KB each is ~20–40 GB. Headers: <1 GB. **Expected total ≈ 130–190 GB, against PhyloPack's reported 193 GB for R226 (715k genomes).** Beating that needs (a) genus- and family-aware packing and (b) a literal coder at least as good as MBGC's. Hecate's results suggest high-order CM alone buys little.

So an **MBGC-style matcher** (minimizer index over everything already encoded in a pack, with
reverse-complement matches) is the right core. Wins over the state of the art should come from
**packing by GTDB taxonomy**, **byte-exact but layout-free sequence streams**, and **pack-parallel decoding**.

## 4. Archive format (`.gcz`)

A single file, append-friendly (zip-like footer), made of independent **packs** plus a **catalogue**.

```
┌ superblock: magic "GCZ1", format version, flags
├ pack 0 ┐
├ pack 1 │  each independently decodable (except an optional dependency on one reference pack)
├ …      ┘
├ table blobs (optional): per-genome metadata, one zstd frame per column (§23, docs/METADATA.md)
├ catalogue (zstd): genome table, taxonomy table, pack table, string pools, table directory
└ footer: catalogue offset/len, xxh3 checksum, version
```

### 4.1 Catalogue (always loaded; ~tens of MB for 900k genomes)
* **genomes**: accession, pack id, index within pack, #contigs, length, md5 of decompressed FASTA, GTDB taxon id, flags (species rep).
* **taxonomy**: GTDB taxon string → id; per-rank tables, so a taxon query becomes a set of genome ids and then a set of packs.
* **packs**: file offset, length, #genomes, raw bases, codec id/params, optional reference-pack id.
* Taxon queries never rely on packs lining up with taxa. A new GTDB release can remap the taxonomy in the catalogue without rewriting packs.

### 4.2 Pack = a group of related genomes
* **Grouping**: by GTDB species. A large species is split into chunks of ≤ `max_pack_bases` (default ~2 Gbp ≈ 500 genomes). Small and singleton species are pooled up the taxonomy (genus → family → order) until a pack reaches a minimum size, keeping congeners adjacent. This is MiniPhy's "dustbin" idea, guided by GTDB taxonomy instead of a fresh tree.
* **Order within a pack**: species representative first, then genomes in a tree or nearest-neighbour order. Candidates:
  (a) GTDB taxonomy, then accession (free; baseline);
  (b) the GTDB bac120/ar53 trees, which contain only species reps, so they order *between* species but not within;
  (c) **PhyloPack** (skeleton tree plus placement; its authors report ~7 KB/genome with MBGC on ATB);
  (d) an in-house MinHash nearest-neighbour or greedy-TSP order in Rust.
  The order is computed at build time and stored in the catalogue, so it can be swapped without a format change. (c) is the reference ordering to beat; see §9.
* ~1,500–3,000 packs for R232, giving ample parallelism for R2.

### 4.3 Streams inside a pack (separately coded, NAF/Hecate-style)
| Stream | Content | Coding |
|---|---|---|
| directory | per-genome: #contigs, line width, offsets into the other streams | varint + zstd |
| headers | contig header lines, tokenised (accession prefix + numeric suffix delta, description remainder) | field-wise + zstd with a per-pack dictionary |
| lengths | contig lengths | varint + zstd |
| exceptions | runs of N / other IUPAC / lowercase (position, length, symbol) | varint + zstd |
| sequence | ACGT as 2-bit symbols, all contigs of all genomes concatenated | **gseq codec** (below) |

### 4.4 `gseq` sequence codec (M3, extended in M4: `gcompress/src/gseq/`)
The pack's SEQ stream (all residues of all genomes, in pack order) is one gseq payload, codec id 2, magic `GSQ5` (`GSQ3` before the
literal model of §19.4 replaced the mixing model; container version 3 marks archives that use it).
1. **Split** (`mod.rs`, in place): ACGT/acgt become a 2-bit symbol stream. Runs of any other byte (N, IUPAC, `*`, …) are
   removed and stored as (gap, run length, byte). Lowercase acgt is stored as case runs. Both lists are zstd-19 compressed.
2. **Matcher** (`matcher.rs`, encoder only): every 8th position of the already-parsed prefix is indexed by a
   **spaced seed**: span 20, every third position ignored, weight 14. The pattern is palindromic, so the same key serves
   reverse-complement lookups, and it tolerates codon-wobble substitutions. The table is bucketed, 8 slots, newest first,
   with a 32-bit fingerprint per entry. At each position the parser considers
   (a) **rep** matches on the 4 most recently used alignment diagonals (SNPs; alternation between references);
   (b) forward and **reverse-complement** seed hits, extended exactly forwards and backwards into the pending literal run;
   (c) M4: **jumps**, length-0 matches that only move the literal predictor to a new diagonal. A jump is tried when the current
   diagonal predicted < 12 of the last 16 literals. It is taken if a seed's diagonal (or an older cached one, re-tested every
   16th position) agrees with ≥ 44 of the next 64 bases and beats the current diagonal by ≥ 8. This is how
   70–90%-identity homologues from congeners are used: k-mer matchers never find exact matches there.
   Matches are classified as *rep j*, *near* (shift of the last diagonal by ≤ 64 kb) or *far*, and scored as
   2 × bases − estimated bits. Minimum lengths are 12 (rep), 12 (near) and 24 (far).
3. **Token coding**: carry-less range coder (Subbotin; 32-bit, 12-bit frequencies; bits are two-symbol cases). For each token:
   literal-run length (3 contexts); jump flag; kind (rep / near / far; rep index in unary); near shift or far distance;
   length (log-bucket plus mantissa number coder per kind; none for jumps).
4. **Literal model** (`lit.rs`): one adaptive frequency table of the four bases, indexed by the previous six bases (rate
   about 1/128, floor 2/4096). Where the **diagonal predictor** offers a base (the base aligned on the newest diagonal), a
   hit flag is coded first, in the context of the last 12 hits and misses and of the table's probability for the predicted
   base (16 logit buckets); after a miss the base is coded among the other three. A base is one step of the range coder (two
   after a miss), and the tables (32 KB and 128 KB) stay in cache. The predictor switches itself off at chance level (≤ 4 of
   the last 16 right) until the next match or jump. Until §19.4 the model was a logistic mix of order-8, hashed order-12 and
   order-4 contexts with the predictor, two binary decisions per base: as small, and half the speed.
5. **Blocks and anchor mode** (M4, R4): the symbol stream is a list of blocks, each with its own coder state. By default a
   pack is one block. With `build --anchors N`, block 0 holds the first N genomes and every later genome is its own block that
   may reference only the anchors and itself: matches, rep/near geometry and predictor references are all confined to that
   scope. A genome then decodes from the anchors plus itself.
6. **Decoder** = token decoding plus copies; no index. `GseqStream::decode_ranges` decodes only what a set of residue
   ranges needs: with anchors, the anchors plus the wanted blocks; otherwise the single block, stopping right after the last
   wanted symbol. `extract` uses it automatically when fewer than half of a pack's genomes are requested.

### 4.5 Reference packs (implemented in M5 for `append`)
A pack may name one **reference pack**. Its sequence stream then matches against that pack's 2-bit symbols, which form a
prefix that is indexed but never coded (gseq `GSQ6`, formerly `GSQ4`, stores the prefix length and its xxh3). A reference pack never has a
reference itself (depth 1, checked when the catalogue is read). Decoding a pack decodes its reference first. Full
extraction runs one task per reference root, decoding the root once and its dependants in parallel. `append` uses them so
that new genomes are coded against their old relatives (§13.3), and `build` with `--shared-reference` (§34).

## 5. CLI sketch

```
gcompress build   --genomes genomes.tsv --taxonomy gtdb_taxonomy.tsv -o gtdb_r232.gcz [--threads 64]
gcompress append  gtdb_r232.gcz --genomes new.tsv          # new packs + new catalogue
gcompress extract gtdb_r232.gcz --all       -O out_dir/  [--gzip] [--threads 64]
gcompress extract gtdb_r232.gcz --taxon "g__Escherichia" -O out_dir/
gcompress extract gtdb_r232.gcz --genome GCF_000005845.2 [--genome …] [--list ids.txt] [-o -]
gcompress stream  gtdb_r232.gcz [--taxon …]  > all.fna     # concatenated stream, any order
gcompress list    gtdb_r232.gcz [--taxon …] [--long]
gcompress verify  gtdb_r232.gcz                            # md5 of every genome vs catalogue
gcompress stats   gtdb_r232.gcz
```
The library crate exposes `Archive::open`, `par_iter_genomes()` and `genomes_in_taxon()`, so
downstream Rust tools can consume all genomes in memory without writing 3 TB of files. That is the fastest way to meet R2.

## 6. Crate layout and dependencies
* Workspace: `gcompress-core` (format, catalogue, codecs), `gcompress` (CLI).
* Dependencies: `clap`, `rayon`, `zstd`, `memmap2`, `xxhash-rust`, `flate2` (zlib-ng backend) or `libdeflater` for gz input/output, `md-5`, `anyhow`/`thiserror`, `serde` + `bincode` (or hand-rolled) for the catalogue. The FASTA parser is our own, for speed and exact layout capture.
* The CM/arithmetic coder and minimizer matcher will be written in-house; Hecate's ideas are acceptable to borrow, its code is not (licence).

## 7. Milestones
| M | Deliverable | Exit criterion |
|---|---|---|
| M0 ✔ | third-party tools built; survey; smoke benchmark | this document |
| M1 ◐ | Stratified benchmark subset (~20k genomes: big species, mid species, singleton-rich genera); baselines for all tools incl. MiniPhy and PhyloPack+MBGC; **packing experiment** (species vs genus vs family pooling of reps, pack-size sweep); cold-cache `zcat` baseline for R2 | reproducible `bench/` targets; chosen packing rule |
| M2 ✔ | Rust skeleton (`gcompress/`): container, catalogue, packing by taxonomy, exact FASTA round-trip, **zstd-long sequence codec** as a placeholder | R2–R4 working end-to-end; byte-exact verify on the subset |
| M3 ✔ | `gseq` codec: matcher (fwd/RC/rep/near), arithmetic-coded tokens, CM literal coder with diagonal predictor | within 10% of MBGC on species packs → **1–8% smaller than MBGC** on every test set (§11) |
| M4 ✔ | Divergent-homologue matching (spaced seeds, jumps, transition-aware predictor); blocks + anchor mode + partial decode for R4; build memory halved | **10–12% smaller than MBGC** on the pooled rep packs; 9.6% smaller than MiniPhy and 5.4% smaller than MBGC on reps300 (§12); R2 met (§12.4) |
| M5 ✔ | Full R232 build; tuning of pack size and ordering; `append` for R233 | **R232: 901,341 genomes, 3.28 TB → 133.4 GB (24.6×), verified** (§13); 132.9 GB (24.7×) since §22; R226 updated to R232 by `append` (§26) |

## 8. Open questions for the user
1. **Losslessness**: byte-identical to the NCBI `.fna` (recommended; cheap given §2), or is canonical FASTA plus headers enough?
2. **R2 definition**: is the target "write every genome as an individual `.fna(.gz)` file", or "stream/iterate all genomes into a program"? Writing 3.2 TB of files will be I/O-bound whatever the codec.
3. **Incremental releases**: should R233 be appendable to an R232 archive, or is a full rebuild per release fine? Appendable: §26.
4. **Scope**: genomic FASTA only, or also proteins/genes (`prodigal/` outputs) later?
5. **Pack size versus single-genome latency** (R4): is ~1–5 s per genome acceptable?

## 9. Benchmark tables
Setup: 96-core host, 16 threads unless noted, inputs on NFS (`/srv/projects1`), page cache warm.
"ok" means a byte-exact round trip; AGC was checked on sequence content only.
Sources: `bench/results_*.tsv`, `bench/order_results_ealbertii.tsv`, MiniPhy `third_party/miniphy/output/asm/`.

**E. albertii (species, 298 genomes, 1,474 MB raw)**

| Tool | Size (MB) | × vs raw | KB/genome | Compress (s) | Decompress (s) | Exact |
|---|---|---|---|---|---|---|
| NCBI gzip (as distributed) | 433.7 | 3.4 | 1,455 | – | 8.6 serial / 1.95 ×16 zcat | – |
| MBGC 2.1.6 `-m 3` | **9.7** | **152** | **32.6** | 6.9 | 3.0 | yes |
| MBGC 2.1.6 `-m 1` | 11.8 | 125 | 39.5 | 2.9 | 3.0 | yes |
| MiniPhy (attotree order, seqtk-normalised, xz -9) | 21.5 | 69 | 72.2 | 1,432 (whole run, both sets) | – | no (layout) |
| Hecate 1.0 `-M markov` (concatenated) | 33.9 | 43 | 114 | 298 | 282 | yes |
| xz -9, PhyloPack order | 43.7 | 34 | 147 | ~1,600 | – | yes |
| xz -9, accession order | 53.8 | 27 | 181 | 1,608 | 5.6 | yes |
| xz -9, random order | 59.2 | 25 | 199 | ~1,600 | – | yes |
| AGC 3.2.5 `-a` (adaptive) | 78.9 | 19 | 265 | 36.8 | 6.2 | seq |
| zstd -19 --long=31 | 96.2 | 15 | 323 | 249 | 2.7 | yes |
| AGC 3.2.5 default | 110.0 | 13 | 369 | 78.4 | 5.9 | seq |
| Hecate 1.0 `-M zstd:19` | 177.9 | 8.3 | 597 | 46.4 | 4.2 | yes |
| Hecate 1.0 `-M bwt` | 231.2 | 6.4 | 776 | 173.5 | 36.6 | yes |

MBGC `-m 3` with different orders: accession 9.71 MB, PhyloPack 9.56 MB, random 9.57 MB.

**300 random species representatives (939 MB raw)**

| Tool | Size (MB) | bits/base | Compress (s) | Decompress (s) | Exact |
|---|---|---|---|---|---|
| MBGC `-m 3` | **215.3** | 1.86 | 145.7 | 31.5 | yes |
| MBGC `-m 1` | 216.8 | 1.87 | 87.7 | 31.6 | yes |
| Hecate `-M bwt` | 222.9 | 1.92 | 42.0 | 27.2 | yes |
| MiniPhy (xz -9, normalised) | 225.3 | 1.94 | – | – | no (layout) |
| Hecate `-M zstd:19` | 225.9 | 1.95 | 50.8 | 2.8 | yes |
| Hecate `-M markov` | 232.8 | 2.01 | 193.4 | 149.4 | yes |
| AGC default | 243.7 | 2.10 | 237.1 | 5.9 | seq |
| xz -9 (raw FASTA) | 244.4 | 2.11 | 1,378 | 14.7 | yes |
| zstd -19 --long=31 | 247.7 | 2.14 | 290.5 | 2.1 | yes |
| NCBI gzip | 270.6 | 2.33 | – | 5.6 serial / 1.2 ×16 zcat | – |

**376 *Novosphingobium* species representatives (1,384 MB raw)**: MBGC `-m 3` 226.9 MB (**1.35 bits/base**, 148 s); zstd -19 358.6 MB; NCBI gzip 395.3 MB.

## 10. M1 results (2026-12-18)

Scripts: `scripts/m1_partitions.py` (generates partitions), `scripts/m1_run_packs.sh` (MBGC `-m 3` per pack, sizes summed).
Results: `bench/m1/*/results.tsv`. MBGC stands in for the eventual gseq codec: it is the best existing
matcher, so these numbers rank packing rules, not gCompress itself.

### 10.1 Packing the diverse fraction (species representatives of one GTDB order)

Every strategy covers the same genomes. Pooling uses a 200 Mbp minimum; family/order packs are capped at 2 Gbp.

| Strategy | o__Campylobacterales (1,516 reps, 3.02 Gbp) | | o__Cytophagales (1,916 reps, 9.16 Gbp) | |
|---|---|---|---|---|
| | packs / MB | bits/base | packs / MB | bits/base |
| each genome alone | 1,516 / 711.8 | 1.89 | 1,916 / 2,223.5 | 1.94 |
| random order, pooled | 15 / 622.1 | 1.65 | 45 / 2,177.1 | 1.90 |
| one pack per genus | 137 / 488.8 | 1.30 | 321 / 1,782.5 | 1.56 |
| genera pooled (taxonomy order) | 12 / 484.2 | 1.28 | 30 / 1,774.9 | 1.55 |
| one pack per family | 26 / 481.3 | 1.28 | 25 / 1,779.2 | 1.55 |
| whole order | 2 / 481.5 | 1.28 | 5 / 1,774.8 | 1.55 |
| **GTDB-tree leaf order, pooled** | 15 / **478.7** | **1.27** | 45 / **1,772.5** | **1.55** |

* Taxonomic grouping cuts the diverse fraction by **33% (Campylobacterales) and 20% (Cytophagales)** compared with storing genomes independently. Random pooling recovers only a small part of that.
* **Nearly all the gain comes from putting congeners together.** Family- or order-level packs add < 1%. Packs can therefore stay small, which is good for R4, as long as they never split a genus without need.
* GTDB-tree leaf order is marginally best (0.1–1%); taxonomy order is a fine default.

### 10.2 Pack size and order inside a big species (2,000 random *E. coli*, ≈ 10 Gbp)

| Genomes per pack | accession order: MB (KB/genome) | PhyloPack order: MB (KB/genome) | PhyloPack saving |
|---|---|---|---|
| 50 | 226.0 (113) | 138.5 (69) | 39% |
| 200 | 114.7 (57) | 78.1 (39) | 32% |
| 1,000 | 60.4 (30) | 51.1 (26) | 15% |
| 2,000 | 49.6 (25) | 46.6 (23) | 6% |

* For big species, **both pack size and order matter.** Shrinking packs from 2,000 to 200 genomes costs 2.3× in accession order but only 1.7× in PhyloPack order.
* This sets R4's trade-off: smaller packs mean faster single-genome access. Phylogenetic ordering within species is needed to make small packs affordable. Two routes: feed PhyloPack output through `gcompress build --order`, or later build an in-house MinHash nearest-neighbour ordering in Rust.

### 10.3 Revised size estimate for R232 (MBGC-class sequence coder)

* Species reps: 654.7 Gbp × 1.27–1.55 bpb ≈ **104–127 GB** (vs 152 GB with no grouping).
* Non-representatives: 701k genomes × ~23–40 KB (depending on pack size/order) ≈ **16–28 GB**.
* Headers, layout and catalogue: ~1 GB.
* **Total ≈ 120–155 GB**, below PhyloPack's 193 GB for R226. This rests on two orders and one species, so the stratified full-GTDB sample planned for M1 is still needed to confirm it.

### 10.4 Packing rule adopted for the skeleton

`gcompress build` sorts genomes by GTDB taxonomy string, then by the optional `--order`, then by
accession. A species ≥ `--min-pack-bases` (200 Mbp) gets its own pack(s), split evenly at
`--max-pack-bases` (2 Gbp). Smaller species are pooled in taxonomy order until 200 Mbp.
This is the "genera pooled" row above. Planned refinements:
(a) never close a pool in the middle of a genus when the genus fits under the cap;
(b) apply the order file globally (tree order across species, PhyloPack inside species);
(c) choose max pack size from the R4 latency target once gseq exists.

### 10.5 R2 throughput: 5,000 random R232 genomes not read before (`scripts/r2_throughput.sh`, `bench/r2/`)

20.13 GB FASTA; NCBI `.fna.gz` total 5.86 GB; gcompress skeleton archive **1.79 GB** (zstd placeholder codec,
11.3× vs FASTA, 3.3× smaller than the gzip files). 64 threads; inputs and outputs on NFS (`/srv/projects1`).

| Operation | Time (s) | Throughput (FASTA MB/s) |
|---|---|---|
| zcat of original `.fna.gz`, **cold** (first read) | 140.1 | 143 |
| zcat of original `.fna.gz`, warm page cache | 2.18 | 9,229 |
| zcat originals → 5,000 `.fna` files | 28.5 | 705 |
| gcompress build | 178.1 | 113 |
| **gcompress decode all (`--null`, warm)** | **1.68** | **11,998** |
| gcompress decode all → one stdout pipe (`| wc -c`) | 13.3 | 1,516 (single pipe is the bottleneck) |
| **gcompress extract → 5,000 `.fna` files** | **29.2** | **689** |

Reading the archive with O_DIRECT (page cache bypassed; the NFS server may still have cached it)
takes 1.49 s (1.2 GB/s, one sequential file). Reading 200 of the original `.gz` files the same way runs
at ~120 MB/s because of per-file latency.

**Conclusion.** With warm caches, decoding beats `zcat` of the originals, and writing files is
output-bound for both (689 vs 705 MB/s). When cold, the originals are dominated by small-file reads (143 MB/s),
whereas the archive is one large sequential file 3.3× smaller, so R2 is met with margin. The real
risk to R2 is M3/M4: the gseq literal coder must keep aggregate decoding well above output bandwidth
(≥ 1–2 GB/s across 64 threads). MBGC's 30 MB/s single-stream literal decoding on diverse genomes
must not be copied. Pack-level parallelism gives ~64× on top, but the per-thread budget is
≥ 20–30 MB/s on the worst (all-literal) packs.

## 11. M3 results: the `gseq` codec (2026-12-18)

All numbers are byte-exact round trips. `gcompress codec-bench` codes one list as a single pack (seq stream only,
headers reported separately), `scripts/m3_packs.sh` runs it over M1 pack lists, and raw logs are in `bench/m3/`.
MBGC means `mbgc c -m 3`, including headers (≈0.3% of its output).

### 11.1 Size vs MBGC

| Set | Bases | MBGC -m 3 | gseq (seq + zstd headers) | Δ |
|---|---|---|---|---|
| *E. albertii*, 298 genomes (one species) | 1.45 Gbp | 9.70 MB | **8.91 + ~0.1 MB** | −7% |
| reps300 (300 unrelated species reps) | 0.94 Gbp | 215 MB | **211.7 MB** + hdr | −1.5% |
| first 20 of reps300 | 53 Mbp | 12.67 MB | 12.49 MB + hdr | −1.4% |
| Campylobacterales reps, tree_pooled (15 packs) | 3.02 Gbp | 478.7 MB | **468.7 MB** | −2.1% |
| Cytophagales reps, tree_pooled (45 packs) | 9.16 Gbp | 1,772.5 MB | **1,742.6 MB** | −1.7% |

Bit budget, *E. albertii* (8.9 MB). Literals: 1.17% of bases, 4.0 MB (≈1.9 bits/literal). Far distances: 1.8 MB.
Rep lengths: 1.6 MB. Other lengths: 0.6 MB. Match kinds: 0.36 MB. Literal-run lengths: 0.4 MB. Of 1.93 M matches, 74% are rep matches and 47% are RC.
The rep cache (4 diagonals) and the near/far split were the largest single gains: 11.8 → 9.0 MB.
In reps300, 97.6% of bases are literals at ≈1.84 bpb. The species-rep fraction is effectively literal coding.

### 11.2 Literal model: table size doesn't matter, speed does
Size sweep on reps300, as (direct order / hashed order / hashed table bits):
8/16/16 → 211.69 MB, 10/16/20 → 211.69, 11/16/22 → 211.78, 12/20/24 → 211.72, 11/24/24 → 211.78.
All within 0.05%. Decoding, however, drops from 22 to 12 MB/s/thread with the large (cache-missing) tables.
The default is 8/12/18, which keeps tables at ~3 MB, L2/L3-resident.
Speed work: bucketed tables with next-base prefetch (6.5 → 11.5 MB/s), small tables (→ 20.7), and literal-run
tokens instead of a per-base match flag (→ 21.4).

### 11.3 Whole archive (`gcompress build`, default `--seq-codec gseq`)

| Set | zstd placeholder (size, build) | **gseq** (size, build) | gseq decode `--null` | gseq extract → files |
|---|---|---|---|---|
| combo (974 genomes, 3.80 GB, 13 packs) | 615 MB, 150 s | **474 MB**, 43 s (16 t) | 13.0 s (13 packs → ≤13-way parallel) | 12.9 s |
| R2 sample (5,000 random genomes, 20.13 GB, 58 packs) | 1,787 MB, 178 s | **1,276 MB** (15.8×, 0.516 bpb), 73 s (32 t) | 1 t: 357 s (56 MB/s); 32 t: 18.9 s (1.07 GB/s); 58 t: 14.8 s (1.36 GB/s) | **26.6 s** (vs zcat→files 28.5 s) |

* An independent check (gcompress extract vs `zcat` of each original, MD5) gave 974/974 identical; `verify` passed on both archives.
* **R2:** decoding the whole R2 sample is 7× faster than reading the original `.gz` files cold (140 s), and extracting to
  files matches `zcat`→files: both are output-bound. Per-thread decoding is 20–25 MB/s on all-literal packs and
  ~350 MB/s on redundant species packs.
* **R4:** a single genome currently costs a whole-pack decode, ≈10 s for a 2 Gbp literal-heavy pack. This is the target for anchor mode.
* **Build memory** is the main operational issue: 58 GB peak RSS at 32 threads on the R2 sample, i.e. up to ~6–8 GB per
  2 Gbp pack (FASTA, residues, symbols, index). For M4: free the FASTA after parsing, and use u32 symbols-to-index slots.

### 11.4 What this means for R232
The archive cost is dominated by the species representatives: 654.7 Gbp at the M1 genus/tree-pooled rate of 1.24–1.52 bpb
gives ≈ 100–125 GB. Redundant species add only ≈ 20–40 KB per extra genome (≈ 15–28 GB). The estimate stays at
**≈ 120–150 GB**, versus 193 GB reported for PhyloPack+MBGC on R226. The remaining big lever is better use of
*divergent* homologues (70–90% identity) within a genus. k = 24 exact seeds barely touch them, and pooling plus the diagonal
predictor recovered only ~2% so far. Candidates for M4: spaced or shorter seeds restricted to the genus anchor,
alignment-guided "near" chains, and a second diagonal predictor.

## 12. M4 results: divergent homologues, anchor mode, memory (2026-12-18)

Same harness as §11, using `codec-bench`, `scripts/m3_packs.sh` and `gcompress build`. Logs are in `bench/m3/m4*.txt`. All results are byte-exact.

### 12.1 Size

| Set | MBGC -m 3 | MiniPhy | gseq M3 | **gseq M4** | M4 vs MBGC |
|---|---|---|---|---|---|
| *E. albertii*, 298 genomes | 9.70 MB | 21.5 MB | 8.91 MB | **8.86 MB** | −8.6% |
| reps300 (unrelated reps) | 215 MB | 225 MB | 211.7 MB | **203.4 MB** | −5.4% |
| Campylobacterales reps, tree_pooled | 478.7 MB | – | 468.7 MB | **428.3 MB** | −10.5% |
| Cytophagales reps, tree_pooled | 1,772.5 MB | – | 1,742.6 MB | **1,556.1 MB** | −12.2% |
| combo archive (974 genomes) | – | – | 474.1 MB | **447.5 MB** | |
| R2 archive (5,000 random genomes) | – | – | 1,275.9 MB | **1,210.4 MB** (16.6×, 0.49 bpb) | |

Gains are largest where congeners share a pack (pooled reps: −9 to −11% vs M3). They are smaller in the sparse R2 sample
and in single-species packs, where exact matches already dominate.

### 12.2 What each step bought (Campylobacterales pack 3, 90 reps, 200 Mbp; M3 = 34.81 MB)

| Step | Size | Encode |
|---|---|---|
| M3 (k = 24 contiguous, no jumps) | 34.81 MB | 32 s |
| + jumps with k = 24 seeds | 34.87 | 71 s (seeds too rare: no gain) |
| k = 16 seeds, no jumps | 33.62 | 32 s |
| k = 16 + jumps | 32.82 | 62 s |
| k = 14 + jumps, min_rep 12 | 32.12 | 81 s |
| + transition-aware second bit | 31.93 | 81 s |
| contiguous k = 12 | 31.61 | 162 s |
| **spaced span 20 / weight 14** (default) | **31.38** | 75 s |
| spaced span 20, step 4 (2× index memory) | 31.23 | 87 s |
| rate-limited cached-diagonal jump tests | 31.41 | 49 s |
| predictor off-switch at chance level | **31.24** | 47 s |

* Minimum rep length 12 beat 6. With the predictor running, short rep tokens (~10 bits each) cost more than predicted literals.
* Packing strategy re-checked with the M4 codec (Campylobacterales): tree_pooled 430.5 MB, family 433.0, genus_pooled 433.0,
  order (2 packs of 1.5 Gbp) 435.7. Bigger pools don't help, so the packing rule stays.

### 12.3 Anchor mode (R4) — implemented, off by default

| Set | anchors | size | single-genome decode (middle / last) |
|---|---|---|---|
| *E. albertii* 298 genomes | off | 8.80 MB | 1.85 / 2.53 s (early stop) |
| | 64 | 13.98 MB (+59%) | 1.25 s |
| | 32 | 17.92 MB (+104%) | 0.90 s |
| | 4 | 44.33 MB (5×) | 0.46 s |
| Campylobacterales pack 3 | off | 31.38 MB | 4.7 / 9.5 s |
| | 64 | 33.27 MB (+6%) | 4.8 / 6.6 s |
| | 16 | 40.48 MB (+29%) | 1.7 s |

In a species pack each genome compresses against its nearest relatives, and a fixed anchor set cannot stand in for them.
Latency gains of 2–5× cost 1.6–5× in size, so anchor mode stays an option (`build --anchors N`) for latency-critical
deployments. **Early stop** is the default R4 path instead: a single-block pack decodes only up to the requested genome. On the R2
archive this gives 0.9–2.3 s per genome, down from ~10 s for a whole-pack decode. Better options for M5 are smaller packs with
phylogenetic order, or anchors chosen as pack medoids.

### 12.4 Throughput and memory (R2 sample, 20.13 GB)

| | M3 | **M4** |
|---|---|---|
| build (32 threads) | 73 s, 58 GB peak RSS | 97–109 s, **32.5 GB** peak RSS |
| decode `--null`, 32 / 64 threads | 18.9 s / 14.8 s | **16.5 s (1.22 GB/s) / 12.0 s (1.68 GB/s)** |
| extract → 5,000 files, 32 threads | 26.6 s | 29.7 s (zcat → files: 28.5 s; output-bound) |
| verify | 20.3 s | 26.1 s |
| per-thread literal decode (all-literal) | 21.4 MB/s | 19.2–20.0 MB/s |
| single genome (`extract --genome`) | ~10 s | 0.9–2.3 s |

* **Memory:** genomes are now streamed into the pack and dropped after parsing, residues are converted to symbols in place,
  and residues are joined in place on decode. Peak build memory is ≈ 2.2 bytes per residue of each pack in flight
  (symbols 1 + index ≈ 1.07 + tokens). Decoding needs one buffer of the pack's residues.
* **Encode speed** on literal-heavy data is 2.4–4.3 MB/s per thread (6.8 in M3), and 37 MB/s on species packs. At R232 scale that
  is roughly 655 Gbp of reps / 3 MB/s ≈ 60 core-hours plus the redundant species (fast), so a full build takes a few hours on 64 cores.
* Independent check: all 974 combo genomes extracted with M4 match `zcat` of the originals (MD5); `verify` passed on both archives.

### 12.5 Revised R232 estimate
Species reps at the pooled-pack rates of 1.13–1.36 bpb (Campylobacterales, Cytophagales) give 654.7 Gbp → **93–111 GB**.
Non-representatives add ≈ 14–28 GB, and headers/layout/catalogue ≈ 1 GB. **Total ≈ 110–140 GB**, against 193 GB reported for
PhyloPack+MBGC on R226. The next steps are M5's stratified full-GTDB sample, which tests this on all phyla, then the full build.

## 13. M5: full-GTDB ordering, pack-size tuning, append, full R232 build (2026-12-18)

Logs are in `bench/m5/`. The input is the R232 genome table with GTDB genome sizes
(`data/gtdb_r232/gtdb_r232_genomes_sized.tsv`): 901,341 genomes, 3,226.8 Gbp, 199,923 species.

### 13.1 Ordering (`gcompress order`)
`order` writes an accession list for `build --order`:
* **Species** are written in leaf order of their genomes in the GTDB bac120 and ar53 trees (i.e. by their representative).
  The planner places each species at its first listed genome, so pooled packs hold phylogenetic neighbours rather than
  alphabetical genera.
* **Genomes within a species** are written in leaf order of an average-linkage tree on MinHash distances
  (k = 21, 1,000-hash bottom sketches, canonical k-mers; FracMinHash since §32). Species with more than 1,500 genomes were first split by recursive
  bisection around two distant pivots (until §35). At each merge the two subtrees are flipped so the closest leaves meet.
  `--min-group-bases` (`--min-species-bases` until §31) limits sketching to species that will be split across packs, where ordering matters.

| Test | accession order | MinHash order | PhyloPack order |
|---|---|---|---|
| *E. coli* 2,000 genomes, packs of 400 | 80.4 MB | 59.4 MB (−26%) | 59.1 MB |
| *E. coli* 2,000 genomes, packs of 200 | 109.7 MB | 75.0 MB (−32%) | 73.7 MB |

| Campylobacterales, all 14,392 genomes (25.9 GB) | archive |
|---|---|
| taxonomy (alphabetical) + accession | 753.1 MB |
| + MinHash order within every species | 747.0 MB (−0.8%) |
| + MinHash order within species > 2 Gbp only | 748.2 MB (−0.7%) |
| **+ tree order of species** + MinHash (all species) | **724.9 MB (−3.7%)** |

The *E. coli* gains are large because big species are split across packs, and the order decides which genomes share a pack.
In the Campylobacterales test, tree order of species is what counts. Taxon queries are unaffected: *Helicobacter*
(2,903 genomes) took 7.0 s against 7.4 s, and Arcobacteraceae 6.8 s against 6.0 s.
Cost on full R232: 33 min and 4.2 GB RAM (sketching species > 2 Gbp: 1.23 Tbp at 620 MB/s from NFS).

### 13.2 Pack size (Campylobacterales, tree order)

| min_pack_bases / max_pack_bases | packs | size | build (32 threads, shared machine) |
|---|---|---|---|
| 100 M / 2 G | 113 | 734.6 MB | 147 s |
| **200 M / 2 G** (default) | 67 | 724.9 MB | 63 s (64 threads) |
| 400 M / 2 G | 41 | 719.5 MB (−0.7%) | 148 s |
| 1 G / 2 G | 23 | 712.4 MB (−1.7%) | 383 s |
| 200 M / 1 G | 74 | 728.5 MB | 126 s |
| 200 M / 4 G | 64 | 721.4 MB (−0.5%) | 228 s |

Larger pools gain up to 1.7%, but build more slowly (big pooled rep packs are a long single-thread tail) and make single
genomes slower to reach (R4). Larger maximum packs need proportionally more build memory. The defaults stay.

### 13.3 `append` (R233 updates)
`gcompress append ARCHIVE -g NEW_RELEASE.tsv [--prune] [--remove LIST]` updates an archive in place:
* Genomes whose accession is not yet in the archive are planned (same packing rules) and encoded into **new packs**,
  written after the current end of the file and followed by a new catalogue and footer. Existing packs are not touched.
  On any error the file is truncated back to its old length. If the process is killed instead, the old footer is still
  in the file: `open` finds the last complete footer, ignores the unfinished tail with a warning, and the next `append`
  or `gcompress repair` removes it (§14). The archive is locked while an append runs.
* Genomes already in the archive take the taxonomy given in the TSV (reclassification is a catalogue edit).
* `--prune` drops archive genomes that are absent from the TSV, and `--remove` drops listed ones. Only their catalogue
  entries go; their bytes stay in their packs until a rebuild. Unused taxonomy strings are dropped.

**Reference packs.** Each new genome gets a *home*: the existing pack of its nearest old relative, i.e. the nearest old
genome of the same species in the order file from `gcompress order` run on the new release. Without one, or for a new
species, the home is the old pack holding most of its species, failing that genus, then family. Genomes sharing a home form
new packs that reference that pack. Genomes with no old relative in their family are planned as in `build`.
`--no-reference` keeps every pack independent.

Simulated update: build Campylobacterales from the oldest 85% of accessions (12,233 genomes), then append the newest 15%
(2,159 genomes, 3.8 Gbp; 86% of the bases are in species already present):

| | size | append time (32 threads, shared machine) |
|---|---|---|
| base archive (85%) | 622.6 MB | |
| append, no references (20 new packs) | 782.6 MB (+8.0% vs fresh) | 105 s |
| append, one reference per pooled pack (20 packs) | 765.8 MB (+5.6%) | 176 s |
| **append, packs grouped by home pack** (54 packs, 53 with a reference) | **726.3 MB (+0.2%)** | 118 s, 48 GB peak |
| fresh build of 100% | 724.9 MB | |

Cost of references: extracting everything took 19.7 s against 15.3 s for the fresh archive, because each of the 53 referenced
packs is decoded before its dependants. A single new genome took up to 7.6 s, since its home pack is decoded in full.
Removed genomes still take space until a rebuild, so `append` serves between releases. A periodic full rebuild keeps
packs balanced and drops the dead bytes.

### 13.4 Full GTDB R232 build

`bench/m5/run_r232.sh` runs `order` (species in tree order; MinHash order within species > 2 Gbp), then `build -t 48`, then
`verify -t 48`. The machine was shared (load 45–105 of 96 cores).

| | |
|---|---|
| genomes / species / packs | 901,341 / 199,923 / 8,946 |
| FASTA (uncompressed) | 3,284.1 GB (3,226.8 Gbp) |
| **archive** | **133.43 GB: 24.6×, 0.331 bits per base, 148 KB per genome** |
| sequence / headers / lengths+layout | 132.38 GB / 0.765 GB / 0.254 GB |
| order | 33 min, 4.2 GB RAM |
| build | 2 h 18 min wall, 106 GB peak RSS (48 threads, 395 MB/s input) |
| verify: decode all + MD5 | **17.4 min = 3.14 GB/s** (48 threads), 26.8 GB peak; all 901,341 genomes OK |
| single genome (`extract --genome`) | 0.9 / 1.8 / 4.7 s (three genomes) |
| taxon (`g__Campylobacter_D`, 6,734 genomes, 11.6 GB) | 6.8 s (1.7 GB/s) |
| open + list a species | 0.38 s |

Where the bytes go:

| packs | count | FASTA | archive | ratio |
|---|---|---|---|---|
| pooled small species (< 200 Mbp each; hold 660.7 GB of species representatives) | 6,914 | 1,423.8 GB | 121.21 GB | 11.7× |
| single-species packs (200 Mbp – 2 Gbp) | 2,032 | 1,860.3 GB | 12.19 GB | 152.6× |
| (subset: packs with > 80% representative bytes) | 818 | 149.1 GB | 22.52 GB | 6.6× |

91% of the archive is the pooled packs, i.e. the ~200k species representatives and their few relatives. The 280k genomes of
the 105 largest species (1.23 Tbp) cost only a few GB. The total is at the low end of the M4 estimate (110–140 GB) and well
below the 193 GB reported for PhyloPack+MBGC on the smaller R226. Requirements:
* R1: 24.6× overall.
* R2: the whole release decodes at 3.1 GB/s on 48 threads, faster than reading 3.3 TB of FASTA from this NFS.
* R3: whole genera in seconds.
* R4: single genomes in 1–5 s.

Further gains must come from the representatives (§12.2). Options: larger pools (−1.7% at min 1 Gbp, §13.2), and
stronger divergent-homologue modelling.

## 14. Review fixes (2026-12-18)

A full review ([REVIEW.md](REVIEW.md)) found no codec asymmetry but several ways to lose or lock out an archive, and two
cheap decode speedups. This section records what was changed. No format change: archives written before these fixes
read as before, and old binaries read new archives.

### 14.1 Safety

| Problem (REVIEW id) | Fix |
|---|---|
| `build --anchors` wrote packs the decoder rejected when a pack had more non-anchor genomes than ACGT symbols (B1) | The decoder's block-count bound is now the size of the block table, so empty blocks are legal. Archives hit by the bug become readable. |
| A killed `append` left an archive that would not open (B2) | `open` validates the footer (the catalogue must end where the footer begins) and, if the file does not end in one, searches backwards for the last complete footer. The stale tail is ignored with a warning and removed by the next `append` or by the new `gcompress repair`. |
| Two concurrent appends interleaved (B4) | `append` takes an exclusive lock on the archive before reading its catalogue, and refuses genomes that are already present. |
| `build` truncated an existing archive first and left partial files (B3) | Output goes to `<out>.tmp`, is fsynced and renamed. `build` refuses an existing output without `--force`. |
| Missing inputs found hours in (B7) | `build` and `append` stat every input before encoding and list up to ten problems. |
| A failed write did not stop the encoders (B6) | Any error in the writer loop sets the abort flag. With a 4 MB file-size limit a 360-genome build stopped after 14.7 CPU-s instead of 30.5. |
| Nothing checked that a written pack decodes | `build --verify` / `append --verify` decode each pack after encoding it and compare every genome's size and MD5 with its input. |
| Accessions used as file names unchecked (B5) | Rejected at `build` and at `extract -O` unless usable as one path component. |
| Footer bit flip aborted with a 2^62-byte allocation (B14) | Covered by the footer validation: every flipped bit in the 36 meaningful footer bytes is now an error. |
| Partial decode could index out of range on a corrupt exception list (B19) | Same residue-count check as full decode, and a checked slice. |
| `--gzip 12`, `order --sketch 0`, `-k 32`, `--leaf-max 0` panicked (B15–B17) | Range-checked by the argument parser. |

`extract -c --gzip N` now works (one gzip member per genome) instead of ignoring `--gzip`.

### 14.2 Speed

| Change | Effect |
|---|---|
| Symbols to ASCII by arithmetic instead of a table lookup, so the loop vectorises | That stage 1.98 s → 0.43 s on a 2 GB pack |
| Genomes of a pack rendered, hashed, gzipped and written in parallel, when the query has fewer packs than threads | MD5 and gzip no longer run on one thread per pack in taxon and list queries |
| `--stdout` served by one writer thread behind a bounded queue | Needed with the line above: rendering threads queueing on a stdout lock made piped output slower (25 s against 19 s) |
| Symbol buffer zeroed by the allocator, not by `resize` | A partial decode no longer touches pages it does not reach |

| Measurement | Before | After |
|---|---|---|
| Pack 592 of R232 (427 *E. coli*, 2.02 GB), extract, 1 thread | 4.13 s | 2.51 s |
| Same pack, extract with MD5 check, 16 threads | 7.93 s | 2.61 s |
| First genome of that pack (single-genome query) | 0.80 s, 2.11 GB resident | 0.59 s, 0.23 GB |
| *E. coli* K-12 (genome 37 of 427) | 0.87 s, 2.11 GB | 0.68 s, 0.33 GB |
| Last genome of that pack | 2.03 s, 2.11 GB | 1.91 s, 2.11 GB |
| *Helicobacter* (2,903 genomes, 4.8 GB) to gzip-1 files, 32 threads | 13.39 s | 6.63 s |
| Campylobacterales (14,392 genomes, 25.9 GB) into a pipe, 32 threads | 18.2–22.2 s over six runs | 14.9–16.4 s over two runs; five later runs at the default thread count gave 15.8–23.8 s (§15.3), so over all seven the median is 16.2 s |
| Campylobacterales verify (67 packs), 32 threads | 11.5–14.5 s over five runs | 12.8–14.6 s over four runs |
| Full R232 verify (901,341 genomes), 48 threads | 1,046 s, 45,507 CPU-s, 26.8 GB peak | 1,030 s, 43,132 CPU-s, 32.3 GB peak |

The whole-archive figure barely moves: wall time is within run-to-run noise and CPU time is 5% lower. Streaming
everything is bound by literal decoding in the pooled packs (§13.4), which these changes do not touch. The gains are in
taxon and single-genome queries on species packs and in gzip output.

Parallel rendering is limited to queries with fewer packs than threads because a first version that always rendered in
parallel raised the full-verify peak from 26.8 GB to 45.2 GB with no gain in time (1,085 s): a thread waiting on its
pack's render starts decoding another pack. With the limit the peak is 32.3 GB. Whether the remaining 5.5 GB over the
M5 run is scheduling variation or an effect of these changes was not established.

Both full verifies passed for all 901,341 genomes with the changed decode path (`bench/review/r232_verify_after_fixes.log`
for the final binary, `r232_verify_parallel_render_everywhere.log` for the first version).

## 15. `info` and framed output (2026-12-18)

Two quality-of-life items from the review. Neither changes the format or the decode path.

### 15.1 `gcompress info`

One screen about an archive, computed from the catalogue alone; no pack is read. On R232 it takes 0.44 s and 231 MB,
which is the cost of opening the catalogue. The documentation shows the output.

| Line | Source |
|---|---|
| Created, tool, versions | catalogue strings, superblock version, catalogue version |
| Build, Append | the `params` string, one line per append; the codec's tuning constants are shown as `{…}` (`stats` prints them in full) |
| Genomes, Taxa, Largest | genome table and the taxonomy strings still in use; ranks are counted by their `d__` … `s__` prefixes |
| Sequence, FASTA, Archive | sums over the genome table; genomes stored verbatim have no base or contig counts and are reported on their own line |
| Packs | packs that still hold genomes, split into packs of one species and pooled packs |
| Unused | see below |

Space that only a rebuild reclaims has three parts. Packs whose genomes were all removed are counted exactly (unless
another pack still references them; those are listed separately as kept). For a pack that lost some genomes, the
removed genomes' share is estimated by FASTA size, and the line then says "about". The catalogues and footers of
earlier versions are exact: archive size minus superblock, packs, current catalogue and footer.

New archives store `created` and the time of each append as ISO 8601 UTC. Earlier builds stored the debug form of
`SystemTime`; `info` converts it, so old archives show the same thing.

### 15.2 `extract --tar` and `--tag-headers`

`extract -c` gave no way to tell which genome a contig came from.

`--tar` writes a ustar stream to stdout: per genome a 512-byte header (name `<accession>.fna[.gz]`, mode 0644, owner
0, modification time = the archive's creation time), the genome's bytes, and zero padding to 512 bytes. The stream
ends with two zero blocks and is padded to a multiple of 10,240 bytes, as tar writers do. Sizes of 8 GiB and over use
the GNU base-256 size field. The overhead on Campylobacterales is 11 MB in 25.86 GB (0.04%). Member order is the
order in which packs finish decoding, as for `-c`. It uses the same writer thread as `-c`, with no dependency added
(the header writer is 60 lines in `src/tar.rs`).

Tar readers treat end of input between two members as a normal end of archive, so a stream cut short by a decode
error would be accepted as complete by `tar -x` in a shell without `pipefail`. When a genome fails, the writer
therefore ends the stream with a header for a member `EXTRACT_FAILED` and none of its bytes. GNU tar then exits 2
with "Unexpected EOF in archive" and Python's `tarfile` raises `ReadError`; `gcompress` itself exits 1 as before.

`--tag-headers[=SEP]` inserts the accession and a separator (default `|`) after the `>` of every header line, for any
output mode. The separator may not contain whitespace, so the accession stays part of the sequence name.

### 15.3 Checks and cost

| Check | Result |
|---|---|
| `--tar` against `-O` (19 *Arcobacter* genomes), read by GNU tar | identical files |
| Same, read by Python `tarfile` in stream mode | 19 members, identical |
| `--tar --gzip 1` | members decompress to the `-O` files |
| `--tag-headers`, tags removed again | identical to the `-O` files; 2,015 headers tagged |
| Corrupt pack, `--tar \| tar -x` | `gcompress` exits 1, `tar` exits 2 |
| `--tar \| head -c 2000` | exits 0 (closed pipe) |
| All of Campylobacterales through `--tar \| tar -t` | 14,392 members |
| `tests/cli.rs` | builds, appends with a removal, and checks `info`, `--tar`, `--tar --gzip`, `--tag-headers` and the failed stream through the binary |

Campylobacterales from R232 (14,392 genomes, 25.86 GB), default thread count (96 cores):

| Output | To `/dev/null` | Into a pipe (`\| wc -c`) |
|---|---|---|
| `-c`, binary before this section | 10.3–11.0 s (3 runs) | 15.8–23.8 s (5 runs) |
| `-c` | 10.0–10.6 s (5 runs) | 17.9–22.3 s (7 runs) |
| `--tar` | 9.7–10.1 s (2 runs) | 15.2–24.6 s (7 runs) |
| `-c --tag-headers` | 10.4–11.2 s (2 runs) | not timed |
| `--tar --gzip 1` | 11.1–11.6 s (2 runs) | not timed |

Tar framing costs nothing measurable. Pipe times on this shared host spread over 9 s for the same binary and
command, which is more than any difference between the rows; the two-run "after" figure first recorded in §14.2
(14.9–16.4 s) understated that spread, and the row there now says so.

**A larger pipe buffer does not help** (measured 2026-12-19). Linux gives a pipe 64 KiB; a process may raise it to
1 MiB. Writing 25.9 GB from memory into a pipe took 11.6–14.0 s with 1 MiB and 12.0–12.9 s with 64 KiB, with
`cat`, `wc -c` or `dd bs=1M` reading (two runs each). A build of gCompress that raised its stdout pipe to 1 MiB
streamed Campylobacterales into `cat` in 18.5–25.9 s against 15.7–23.9 s without (four runs each, alternating,
host load 20–27), so the change was not kept. An earlier comparison that seemed to show 17 s against 12 s had
used `dd if=/dev/zero` as the writer for one and an in-memory buffer for the other: the writer differed, not
the pipe. A pipe takes about 12 s for this data whatever its size, against 7–8 s for gCompress into
`/dev/null`; the rest of the gap is the host load these runs shared.

### 15.4 Three small fixes (B8, B9, B11)

| Problem | Now |
|---|---|
| A `--taxon` that matched nothing gave a warning and exit code 0 (B8) | It counts like a missing accession: exit code 1. `extract` still writes what the other selections matched. |
| `extract --list` read `#` lines as accessions (B9) | `--list`, `append --remove` and `--order` share one reader: first tab-separated field, blank lines and `#` lines skipped. |
| `append --remove` of an unknown accession was silent, and an append with nothing to do wrote a new catalogue, 31 MB each time on R232 (B11) | Unknown removals are named in a warning (exit code stays 0). An append that adds, removes and reclassifies nothing leaves the file untouched. |

41 tests pass (32 unit, 9 integration) and clippy is clean.

## 16. Hardened readers, pack limits, nested output and `append --dry-run` (2026-12-18)

No format change. Archives written before read as before (checked on archives with the zstd sequence codec, with
anchors, with reference packs, and on R232; §16.4).

### 16.1 Readers (REVIEW B18, B19)

Every length a reader takes from a file is now treated as untrusted. Checksums catch accidental damage before a
reader sees it, so this matters for a file made to mislead and for the library entry points that take bytes directly.

| Reader | Before | Now |
|---|---|---|
| Varint reader | `pos + n` could wrap; an over-long varint lost its top bits | Lengths are compared with the bytes left; a varint over 64 bits is an error; `u32()` refuses values over 32 bits; `count(min)` refuses a count the remaining bytes cannot hold |
| Catalogue | Counts drove `reserve`; 64-bit ids were truncated to 32 bits | Taxon, pack and genome counts go through `count`; ids through `u32()` |
| Archive open | A pack's offset and length were used as read | Every pack must lie between the superblock and the catalogue, so its length is safe to allocate |
| Pack header and streams | `off + comp_len` could wrap | Stream payloads are split off the remaining bytes one by one |
| zstd streams | The buffer was sized from the length field beside the stream | Sized from the frame's own content size, which must not exceed that field, with a fallible allocation |
| Pack directory | Genome and exception counts drove `with_capacity`; sums of record lengths could wrap; the check that the directory matches its streams ran after a partial decode had sliced by it | Counts are bounded by the directory's size; sums are checked; the directory must match the streams before anything is sliced |
| gseq header | Block table sums could wrap; the exception list buffer was `24 * n_res + 1024` bytes whatever the file held | 32-bit fields are read as such; the residue count must be under the format limit; block sizes are bounded by the stream |
| gseq exception and case runs | Four copies of a loop with unchecked `+ 1` and `pos + len` | One checked `next_run` |
| gseq matches | A corrupt stream decodes numbers up to 2^64 - 1; adding the minimum length or 1 could wrap, and a wrapped length passed the bounds check | Lengths, distances and diagonal shifts are checked before use |

`tests/hostile.rs` keeps this in place: 20 hand-made length fields that must each give an error, five catalogues with
valid checksums that place a pack inside or outside the file, and a mutation fuzz (1 to 3 flipped bytes, sometimes
a truncation) over packs coded with gseq, gseq in anchor mode, gseq with a reference pack and zstd, through full
decode, single-genome decode and symbol extraction, plus mutated catalogues.

| Run | Before these changes | After |
|---|---|---|
| 20 hand-made length fields | the test process aborted on a 2^60-byte allocation | 20 errors |
| Fuzz, debug build, 3,000 mutations per input (18,000 packs, 15,000 catalogues) | 13 panics, all arithmetic overflow | none |
| Fuzz, debug build, 20,000 per input (120,000 packs, 100,000 catalogues), default seed | not run | none |
| Fuzz, release build, 60,000 per input (360,000 packs, 300,000 catalogues), seed 7 | not run | none |
| Fuzz, debug build, 20,000 per input (120,000 packs, 100,000 catalogues), seed 99 | not run | none |

The review's B19 (10 panics in 80,000 mutated packs, in the single-genome path) was fixed in §14 without rerunning
the fuzz that found it. These runs are that rerun: 600,000 mutated packs and 500,000 mutated catalogues after the
fix, each pack through all three decoders, with no panic in the single-genome path or anywhere else. The debug
builds matter here: they trap arithmetic overflow, which a release build lets wrap. Log:
`bench/review/fuzz_after_b18.log`.

### 16.2 Pack limits before encoding (REVIEW B13)

A pack's sequence is one gseq stream with 32-bit positions: at most 4,294,967,294 residues, the reference pack's
symbols included. A plan that broke the limit used to fail when that pack was reached, possibly hours into a build.

- `--max-pack-bases` is capped at 4,000,000,000 by the argument parser (7% below the limit, for size estimates).
- `build` and `append` check every planned pack against the limit before reading any input and list up to ten that
  do not fit. With the cap, that can only be a single genome over the limit.
- `append` drops the reference of a new pack that would not fit together with it (the reference's FASTA size bounds
  its symbols) and says how many packs that affected.
- Without a size column, a `.gz` input's size was `3.4 x` its length. It is now the uncompressed length in the gzip
  trailer, unless that is smaller than the file (block gzip, several members, over 4 GiB), in which case the old
  guess is kept. With a size column, as in the GTDB tables used here, nothing changes.

### 16.3 `extract --nested` and `append --dry-run`

`extract -O dir --nested` files each genome under `PREFIX/ddd/ddd/ddd/` taken from its accession, the layout of the
NCBI genomes FTP site, so a directory holds at most a thousand assemblies. Directories are made once, before
decoding starts. An accession that is not three capitals, an underscore and nine digits stays at the top.
With `--tar`, the same path becomes the member name.

`append --dry-run` runs the planning of a real append (new genomes, removals, reclassification, packs, reference
packs, input and size checks), opens the archive read-only, and prints one line per genome: `add` with taxonomy, new
pack id and reference pack; `remove` with taxonomy; `reclassify` with old and new taxonomy. The library function is
`archive::preview_append`. In the test, the pack ids it names are the packs the genomes are then appended to.

### 16.4 Checks

| Check | Result |
|---|---|
| `cargo test --release` | 48 tests pass (35 unit, 13 integration); clippy clean |
| Campylobacterales archive with 20 reference packs, verify | OK, 14,392 genomes |
| 974-genome archives, zstd sequence codec and M3-era gseq, verify | OK |
| Anchor-mode archives from the B1 reproduction, verify | OK |
| Full R232 verify, 48 threads | OK: 901,341 genomes, 3,284 GB in 1,039 s (1,030 s before the changes); `bench/review/r232_verify_hardened_readers.log` |
| `extract --taxon g__Arcobacter -O out --nested --verify` | 19 files under `GCA/…` and `GCF/…`, none at the top |
| The same through `--tar --nested` and GNU tar | identical tree (`diff -r`) |
| Decode speed, `extract --all --null` on 14,392 genomes, 8 threads, three alternating runs | before 32.8–37.0 s, after 32.3–36.4 s: no measurable cost from the checks |
| `append --dry-run` of the 12,233 to 14,392 genome update | 2,159 `add` lines, 2,157 of them with a reference pack (53 of 54 packs); archive untouched |

## 17. Restoring removed genomes and atomic `extract` output (2026-12-19)

No format change.

### 17.1 A removed genome that is added again (REVIEW B12)

`append --remove` and `--prune` drop a genome from the catalogue and leave its bytes in its pack. Adding the same
genome later encoded it a second time, so a prune with the wrong table could only be undone by storing every
pruned genome twice.

The current catalogue no longer names a removed genome, so nothing in it says which accession sits in which unused
place of a pack. The earlier catalogues do, and they are all still in the file: an append never overwrites, it
writes its packs, a catalogue and a footer after the previous footer. `Archive::removed_genomes` walks back from the
current catalogue: step over the packs that end there, and the 40 bytes before them are the footer of the state
that append started from, which gives that state's catalogue; repeat until the superblock. Each earlier catalogue
supplies the last entry (accession, pack, index, length, MD5) of genomes that are in no later one. Footers are
validated by magic, bounds and catalogue checksum as on open, and the walk stops at the first one that fails, so the
worst case is that a genome is encoded again as before. Nothing is read when the catalogue accounts for every genome
of every pack, which is the case for an archive without removals.

`append` then reads only the inputs whose accession matches a removed genome and compares length and MD5 with the
stored entry (`Archive::restorable`). A match is restored: its old entry goes back into the catalogue with the
taxonomy of the new table. Anything else is planned and encoded as new. Under the append lock the place is checked
again (still unused, accession still absent). `--verify` decodes each restored genome from its pack and compares
it with the entry first. `--dry-run` lists these genomes as `restore` with the pack they are in.

Campylobacterales archive with reference packs (14,392 genomes, 766 MB), 1,000 random genomes pruned and the full
table appended again:

| | Before | Now |
|---|---|---|
| Genomes encoded | 1,000 in 53 new packs | none; 1,000 restored |
| Time | 86 s | 5 s (dry run, same work); 15 s with `--verify` |
| Archive growth | 16.8 MB, with the 1,000 old copies left unused | 0.44 MB (one catalogue) |
| Listing compared with the one before the prune | genomes in new packs | identical |

`verify` of the restored archive: OK, 14,392 genomes. `append --verify` peaked at 21.8 GB here, because the
restored genomes were spread over nearly every pack and the packs are decoded in parallel.

### 17.2 `extract -O` writes to a temporary name

Each file is written as `.<name>.<pid>.tmp` in its final directory and renamed when complete. A file that has its
final name is therefore complete; before, a killed run left truncated FASTA files that looked like any other. The
temporary name is hidden and does not end in `.fna`, so globs over the output skip it, and it carries the process
id, so two runs into one directory cannot rename each other's unfinished file. A failed write removes its
temporary file and the error now names the output path.

`extract --all -O` of 14,392 genomes (25.9 GB), 32 threads, killed with SIGKILL:

| Killed after | Before: files, incomplete | Now: files, incomplete, temporary |
|---|---|---|
| 3 s | 2,722, 1 | 2,384, 0, 1 |
| 5 s | 4,500, 2 | 6,598, 0, 3 |

The same extraction run to completion, alternating binaries: 12.4 s and 13.2 s before, 12.0 s and 12.7 s now, with
identical output (`diff -r`). The rename costs nothing measurable.

### 17.3 Checks

49 tests pass (35 unit, 14 integration) and clippy is clean. `removed_genomes_are_restored_and_extract_renames`
in `tests/cli.rs` runs removals over two appends (one of which adds packs), then restores an unchanged genome, a
reclassified one and re-encodes a changed one, through `--dry-run`, `--verify` and `verify`; it also checks that
extraction leaves no temporary file, including after a write that fails.

## 18. Q4, Q7, `list --contigs` and region extraction (2026-12-19)

No format change. Q7 changes the order in which a new archive is packed; existing archives are read as before.

### 18.1 Stop decoding at the last wanted genome (REVIEW Q4)

A pack's sequence is decoded from its start (§12), so everything after the last wanted genome is wasted work. A
partial decode existed, but only for queries that wanted fewer than half of a pack's genomes: it returns each
wanted range as its own copy, which costs two extra copies of the residues and was not worth it for larger
requests, so those decoded the whole pack.

`GseqStream::decode_prefix_ref` decodes residues `[0, end)` in one piece: tokens up to the symbol that `end` falls
on, then the same in-place expansion as a full decode, with exception and case runs clipped at `end`. It needs no
second copy. `decode_pack_ref` now takes the wanted genomes for every query that does not want the whole pack and
picks by what is wanted:

| Wanted, as a share of the residues up to the last wanted genome | Path |
|---|---|
| under half | ranges: only the wanted residues are produced; in anchor mode the other genomes' blocks are skipped too |
| half or more | prefix: that stretch is decoded and expanded in place |
| the whole pack | full decode, as before |

One thread, old against new binary:

| Query | Before | After |
|---|---|---|
| R232, first 60% of pack 592 (427 *E. coli*) | 2.45 s, 2.10 GB | 1.49 s, 1.32 GB |
| R232, `--taxon "s__Serratia quinivorans"` (first 31 of 61 genomes of a pooled pack) | 2.07 s, 483 MB | 1.46 s, 326 MB |
| Campylobacterales, first 60% of a 1,031-genome pack | 2.13 s, 1.75 GB | 1.54 s, 1.07 GB |
| Campylobacterales, first 60% of a 740-genome pack | 6.03 s, 1.20 GB | 3.75 s, 0.74 GB |
| Campylobacterales, all but the last genome of the 1,031-genome pack | 2.19 s | 2.19 s |

On R232, 153 pooled packs start with a species that holds between half and 80% of the pack's genomes; a taxon query
for such a species is the second row. Tests: `prefix_decode_matches_full_decode` (62 prefix lengths on plain,
anchor-mode and reference streams, with exception and case runs at both ends) and `any_subset_decodes` (all 128
subsets of a 7-genome pack on the same three kinds of stream).

### 18.2 Representatives first (REVIEW Q7)

`build --representatives FILE` and `append --representatives FILE` take a list of accessions
(`PlanOptions::representatives`). The rule is the same for every pack: its representatives come first, in their
order, and the other genomes follow in theirs. Until §33 the planner sorted each species with its representative ahead of
the `--order` rank, so the representative of a species with packs of its own was the first genome of the species'
first pack. Once the packs are formed it moves the representatives of each pack to the front, which in a
pooled pack is one per species.

Where the representatives are in the R232 archive as built (from `r232_list.tsv` and GTDB's list), as the sequence
that must be decoded to reach the end of the representative:

| Packs | Representatives | Now, mean (median, 90th percentile) | Representatives first |
|---|---|---|---|
| one species | 1,463 | 207 Mbp (79, 589) | 4.5 Mbp (4.2, 7.5) |
| pooled | 198,460 | 99 Mbp (98, 183) | 62 Mbp (54, 125) |

Only 252 of the 1,463 are first in their pack today. Campylobacterales (14,392 genomes, 1,516 species), built
with and without the list:

| | Without | With `--representatives` |
|---|---|---|
| Archive | 724,894,030 bytes | 725,389,757 bytes (+0.07%) |
| One-species packs (18) | 157.18 MB | 157.24 MB |
| Pooled packs (49) | 567.27 MB | 567.71 MB (+0.08%) |
| The 14 representatives of species with their own packs, one thread | 0.13–5.48 s each, 15.5 s together; 36–1,158 MB | 0.09–0.13 s each, 1.5 s together; 14–51 MB |
| 80 random representatives (nearly all in pooled packs), one thread | 196 s | 180 s |
| All 1,516 representatives, 32 threads | 180 s CPU, 9.7–10.6 s, 4.2–4.7 GB | 134 s CPU, 8.6–8.9 s, 1.9–2.0 GB |

The archive verifies, and in none of its 67 packs is a representative behind another genome.

The two kinds of pack gain differently. In a pack of one species the representative costs what a first genome
costs, and the archive does not grow: with the representative first only within its species, and the pooled packs
left alone, the archive was 9 kB smaller than without the list. In a pooled pack a representative gains 8% on
average for 38% less sequence ahead of it, because that sequence is now the other representatives: mostly
literals, which are the slow part to decode, where the genomes moved behind them were mostly cheap copies. The
pooled packs also pay the 0.08%. The pooled packs were first left out for that reason and then included, so that
the option does one thing in every pack: representatives first. Making a single genome of a pooled pack fast
needs random access within the pack (anchor mode, at its size cost, §12), not a different order.

The R232 archive was built without the list. It gains from Q7 only when it is rebuilt; by the pooled-pack figure
above that would add about 0.1 GB to its 133 GB.

### 18.3 `list --contigs`

A pack stores its directory, header and length streams before its sequence. `Archive::read_pack_index` reads the
pack header and those three streams only and returns a `PackIndex`, from which `contigs(i)` gives each record's
header line, length, line width and position in the sequence stream. `list --contigs` prints accession, sequence
name, length and description for the selected genomes, pack by pack in parallel and in catalogue order. A genome
stored verbatim has no records; the command says how many there were.

| R232 | Time | Peak memory |
|---|---|---|
| one genome | 0.36 s (the catalogue is 0.34 s of it) | 230 MB |
| `g__Escherichia`, 6,759,310 contigs | 1.29 s | 2.19 GB |
| all 901,341 genomes, 128,195,961 contigs, 19.4 GB of text | 14.9 s | 4.47 GB |

The count equals the contig count `info` reports. The directory parser is now one function shared with the full
decoder (`parse_index`), with the checks of §16.1.

### 18.4 `extract --region`

`ACCESSION:CONTIG` or `ACCESSION:CONTIG:FROM-TO`, positions from 1, both ends included (as `samtools faidx`).
`Archive::fetch_regions` groups the regions by pack, finds each contig in the pack index, and decodes the residue
ranges with `decode_ranges_ref`, which stops at the last range and in anchor mode skips the blocks of other
genomes. A whole contig is written with its original header and line width, so it equals the record in the file;
a range goes under `>CONTIG:FROM-TO`. Results keep the order of the request. A contig name may contain colons: only
a trailing `:digits-digits` is taken as a range.

| R232, one thread | Time | Peak memory |
|---|---|---|
| `GCF_000005845.2:NC_000913.3:1000001-1001000` | 0.68 s | 335 MB |
| `GCF_000005845.2:NC_000913.3` (the whole chromosome) | 0.69 s | 343 MB |
| the genome, `--genome GCF_000005845.2` | 0.68 s | 328 MB |
| 500 bp of the third contig of the first genome of a pooled pack | 0.42 s | 231 MB |
| that genome | 0.69 s | 232 MB |

A region costs what reaching it costs: the catalogue (0.34 s) and the sequence ahead of it in the pack. It saves
output, not decoding, except where the region is early in a genome that is early in its pack. Both regions were
compared with the same positions of the extracted genome.

### 18.5 Checks

54 tests pass (38 unit, 16 integration) and clippy is clean. `representatives_lead_their_packs` builds pooled and
one-species packs with the list, appends with one, and checks the order of every pack. `contigs_and_regions` in `tests/cli.rs` runs both
commands on gseq, anchor-mode and zstd archives and on packs with a reference: whole contigs against the file's
records, ranges at both ends of a contig, lower case and N runs, two line widths, an empty contig, a contig name
with a colon, a regions file, and eight kinds of bad region. The mutation fuzz now also reads the pack index and
decodes residue ranges from it: no panic in 24,000 mutated packs in a debug build. Full R232 verify with the final
binary: OK, 901,341 genomes in 1,191 s (`bench/review/r232_verify_q4_index.log`). That is slower than the 1,039 s
of §16.4, on a host that was carrying other load (load average about 60 without this job). The whole-pack path
is not changed by this work, and the previous commit and this binary alternated on the Campylobacterales archive
(verify, 16 threads) overlap: 19.4, 22.7 and 23.2 s against 20.7, 21.5 and 19.7 s.

## 19. Catalogue layout, faster MD5, and the remaining features (2026-12-19)

REVIEW items Q5, Q6, S4 and S5 were investigated, and the open features of its section 6 were added. The container
is now version 2: the catalogue has a new layout (§19.1). Packs are unchanged, and version 1 archives are read as
before.

### 19.1 Catalogue access (REVIEW Q5)

Where the time went when the R232 archive was opened for one genome (901,341 genomes; catalogue 31.0 MB stored,
67.2 MB as a record stream), measured in a loop so that memory was warm:

| Stage | Time |
|---|---|
| Read 31 MB and check its xxh3 | 13 ms |
| zstd, one frame | 104 ms |
| Parse the record stream | 118 ms |
| Build the accession hash map | 87 ms |
| Free the catalogue at exit | 18 ms |

Three changes:

1. **Lookup without a map.** `Catalog::lookup` resolves accessions in one pass over the genome table, keyed on the
   accessions asked for: 0.6 ms for one accession. `extract --genome`, `--list`, `--region` and `list` use it.
   No format change.
2. **A sectioned catalogue (version 3).** A table of sections, then the sections, each its own zstd frame: a
   head (tool version, time, parameters, metadata, counts), the pack table, the taxonomy strings in chunks of
   16,384 and the genome table in chunks of 32,768. A genome chunk is laid out by column (accession lengths,
   accessions, taxon, pack, index, FASTA bytes, bases, contigs, flags, MD5). The chunks are decompressed and parsed
   in parallel, and each parsing thread writes its stretch of the genome table in place, because touching that
   table (72 MB) for the first time on one thread took 36 ms of a 55 ms load. R232: 27.0 MB stored (13% less),
   loaded in 19 ms on 96 threads, 30 ms on 8 and 176 ms on one (222 ms for zstd and parsing before).
3. **The command-line tool does not free the catalogue** at exit; the process ends instead.

A lazily read catalogue with a sorted accession table was the alternative in the review. It would let a point
lookup skip the genome table, at the cost of every `catalog.genomes[...]` in the code going through an accessor,
and it would not help `info`, `list` or `taxa`. The parallel layout helps all of them and leaves a load of a few
tens of milliseconds, of which first-touch page faults (about 240 MB resident) are now the larger part.

R232, median of seven runs. "New layout" was first measured on a sparse stand-in file with R232's catalogue in
version 3 and only the packs the queries need; §19.7 repeats it on the R232 archive after its catalogue was
rewritten, with the same results to within 0.03 s except `extract --genome`, which was faster there.

| Command (16 threads) | Before | Now, version 1 archive | Now, new layout |
|---|---|---|---|
| `list --genome` (lookup only) | 0.35 s | 0.25 s | 0.12 s |
| `list --contigs --genome` | 0.45 s | 0.33 s | 0.15 s |
| `extract --genome` (*E. coli* K-12) | 0.68 s | 0.58 s | 0.44 s |
| `extract --region` (1 kb of it) | 0.69 s | 0.57 s | 0.46 s |
| `info` | 0.46 s | 0.46 s | 0.35 s |
| `taxa -r g` | 0.59 s | 0.58 s | 0.40 s |

On one thread the layout gains little (`extract --genome` 0.86, 0.75 and 0.71 s), since the work is the same and
only its spread over threads changed. With all 96 threads of the host the lookup took 0.20 s against 0.12 s with
16: starting and stopping that many threads costs more than they save on a query this small.

The old layout is still read (`Catalog::from_stored` tells the two apart by their first bytes), and an `append`
or `compact` writes the new one, with footer version 2 so that an older build reports an unsupported version.
`Catalog::serialize`, the old writer, is kept for the tests of that path. The reader treats section sizes and
counts as untrusted: a count is checked against the decompressed bytes that hold its entries before the table is
allocated, a section may not decompress to more than 2 GiB, and the sections must add up to the counts in the head.

### 19.2 Emitting genomes while a pack is decoded (REVIEW Q6): measured, not done

What Q6 could save is the time between the end of a pack's decoding and the end of its output. Campylobacterales,
32 threads:

| Query | Decode only (`--null`) | With MD5 check | To files, gzip level 1 |
|---|---|---|---|
| *H. pylori_C*: one pack, 740 genomes | 6.08 s | 6.16 s | 6.29 s |
| g__Helicobacter: 12 packs, 2,903 genomes | 6.16–6.20 s | 6.21–6.35 s | 6.46–6.47 s |
| *C. jejuni*: four packs, 3,868 genomes | 2.71 s | 3.03 s | 3.24 s |

The largest pack sets the time, and it is decoded by one thread; rendering, hashing and compressing already run
on the idle threads afterwards (Q2) and add 1–3% on the first two queries. On the third, at 8 threads, the MD5
check added 1.5 s to 2.8 s; with the faster MD5 of §19.3 it adds 0.1 s. Memory would not fall either: a later
genome's matches point into the sequence of the earlier ones, so the whole decoded pack stays in memory until its
last genome is done. Q6 was therefore left out. What would shorten these queries is decoding one pack on several
threads, which the codec does not allow outside anchor mode.

### 19.3 MD5, eight genomes at a time (REVIEW S5)

The review proposed storing an xxh3 per genome, because MD5 ran at 540 MB/s on one core and took about half the
CPU time of `verify` on packs of one species. That needs a format change and would help only archives built
after it. MD5's dependency chain is per message, though, so eight messages can share one AVX2 register:
`md5mb::md5_many` hashes a batch of buffers eight at a time, and a lane that finishes its buffer takes the next,
longest first, so the lanes stay busy. The digests are the same MD5s; without AVX2 the buffers are hashed one by
one. Nothing in the format changes, and the existing R232 archive benefits.

| One core, 64 buffers of 1.5–6.3 MB | MB/s |
|---|---|
| `md-5` crate, one buffer at a time | 538 |
| `md5_many` | 3,662 |

`par_for_each` with `verify` renders up to 64 genomes or 64 MB of FASTA, then checks them together.
Campylobacterales (25.9 GB of FASTA), 16 threads:

| | CPU time | Wall |
|---|---|---|
| `extract --all --null` (no MD5) | 187 s | 15.5 s |
| `verify` before | 232–234 s | 17.6–20.2 s |
| `verify` now | 194 s | 16.7–17.2 s |

MD5 went from 46 s of CPU time to 7 s. `extract --verify` of *C. jejuni* at 8 threads went from 3.83 s to 2.90 s
(20.2 s to 10.3 s of CPU time). The full R232 verify is in §19.6.

`verify --quick` (§19.5) is the other answer to "is the file intact": it checks stored checksums and decodes
nothing.

### 19.4 Faster literal decoding (REVIEW S4)

Profile first, on one thread. In a pooled pack (pack 50 of the Campylobacterales archive) 59% of the symbols are
literals and the literal loop takes 92% of the decoding cycles; match and run-length coding take 6% and copying
2%. A literal cost 175 cycles, 404 instructions and 1.3 mispredicted branches. Cache misses are not the limit:
the same loop with tiny tables was no faster. A pack of one species has 1.6% literals and decodes at about
800 MB/s already.

The decoder now has its own copy of the literal model. `LitModel::code` stays as the definition, generic over
the coder and used by the encoder; `LitModel::decode_run` decodes a run of literals with the same arithmetic on
the same state, so the probabilities are the same and the format does not change. Cycles per literal on pack 50,
one run each:

| Step | Cycles | Kept |
|---|---|---|
| Before | 175 | |
| Decoder state in locals; no branch on a decoded bit; both candidates for the second decision mixed before the first is decoded (they read other nodes, weight sets and predictor levels than the first one updates); separate loop bodies with and without a diagonal prediction | 125 | yes |
| The same without mixing ahead | 138 | no |
| Probability updates without a branch, values read again after the decode | 119 | yes |
| Small tables behind one pointer | 118 | no: within noise |
| Second-bit update deferred into the next base | 129 | no |
| SSE2 weight update | 118–121 | no: within noise |
| `Decoder::bit` and `Bm::update` without a branch (match and length coding) | 119; a mixed pack (37) took 29% fewer cycles | yes |

The decoded bit of a literal is close to random, which is why a branch on it mispredicts; `select_unpredictable`
(Rust 1.88) tells the compiler so. With every model update removed the loop still costs 67 cycles a literal
(90 with them), so two mixed binary decisions per base leave little more to take without changing the model.

| One thread, old and new alternating, three runs each | Before | Now |
|---|---|---|
| Pooled pack 50 | 26.1 MB/s | 37.5 MB/s |
| Mixed pack 37 | 111 MB/s | 147 MB/s |
| Species pack 12 | no change within noise | |

| Campylobacterales (25.9 GB), 16 threads | Before | Now |
|---|---|---|
| `extract --all --null`, two runs each | 21.2 and 21.5 s; 256 s of CPU time | 16.9 and 16.1 s; 202 and 203 s |
| `verify` | 23.2 s; 258 s | 18.7 s; 216 s |

A 48-thread job was running during the second table, so its wall times are higher than those of §19.3 and it
should be read on its own: a whole-archive stream takes 21% less CPU time. On R232, where pooled packs take
most of the CPU time, a full verify went from 41,512 to 30,462 CPU-seconds (§19.6).

The loop first worked through raw pointers into the model's tables; it is now safe code, at a cost of 2–3%
(§19.8), so the numbers above are slightly better than what is in the code. `decode_run_matches_code` holds the two copies
together: seven cases (no diagonal, forward and reverse-complement diagonals, diagonals that run out of the
sequence or out of scope, and bytes that no encoder wrote) are decoded literal by literal with `code` and run by
run with `decode_run`, and the symbols, the decoder's state and every model table must be equal afterwards. Two
more tests check the branch-free updates against their definitions for every 16-bit value.

Packs written by the binaries before and after the change are byte-identical (a species pack of 250 genomes and
a pooled pack of 60, built on one thread), and each binary verifies the other's archives.

**The format-changing part: its size was measured, its speed was not.** The idea is a model that decodes one
four-way symbol per base from a single table, with the diagonal prediction as a binary hit flag (a hit decodes
nothing more; a miss decodes the base from the table, the predicted base excluded). Its cost in size can be
measured without writing it: the decoder, under a probe (`bench/review/s4_literal_model_probe.patch`), scores
candidate models on every literal it decodes, next to the ideal cost of the current model, which matches the real
streams to 0.02%. The probe ran on the 49 pooled packs of Campylobacterales (2.05 billion literals, 68% of their
bytes) and on 12 pooled packs of R232 chosen across their compression ratios (730 million literals, 79% of their
bytes); pooled packs hold 91% of R232's bytes. All numbers are in `bench/review/s4_literal_model_probe.log`.

Change in the size of the packs' sequence streams against the current model:

| Model | Campylobacterales pooled | R232 sample |
|---|---|---|
| Order-11 table, prediction ignored | +21.2% | +19.2% |
| Order-11 table, hit flag in the context of the last 8 outcomes | +3.9% | +3.2% |
| Best of orders 4–16, flag in the context of the last 8 outcomes and the table's probability of the predicted base: order 6, slow adaptation | +1.3% | +0.7% |
| Order 6 (4,096 contexts, 32 KB), flag in the context of the last 12 outcomes and the table's probability of the predicted base | −0.1% | −0.6% |

Lower orders with slower adaptation did better than higher ones, and averaging two tables gained little: in
pooled packs the matches take the repeated sequence, and what remains is close to random but for its short-range
composition. Most of what the current model gains over a plain table comes from the diagonal prediction, and a
longer outcome history in the flag's context recovers the rest.

That history would help the current model too. Encoded with its predictor in the context of the last 12 outcomes
instead of 8 (`bench/review/s4_predictor_history12.patch`, encoder only), the current model's pooled packs are
1.31% smaller on Campylobacterales and 1.20% smaller on the R232 sample genomes (rebuilt into 11 packs); packs of
one species are 0.28% smaller. Against that, the single table is 1.2% and 0.6% larger on the same packs. The
three context models and the mixer are therefore worth 0.6–1.2% of a pooled pack: of the order of 1 GB on R232,
extrapolated from 12 packs.

So size is not what decides it: the single-table model is as small as the model in use, and 0.6–1.2% larger than
the best mixed model. What decides it is the speed.

**Speed, from a prototype.** The prototype (`bench/review/s4_literal_model_prototype.patch`, `src/bin/litbench.rs`)
has the measured model's order-6 table and hit flag, with a carry-less range coder that decodes the four-way symbol
in one step. It encodes the literal runs of real pooled packs, dumped from the decoder with each run's starting
state and each literal's diagonal prediction, and decodes them next to the committed literal decoder on the same
runs. Both must give the literals back, and both read the predictions from the dump. Best of five, each pack on its
own core of a shared host (`bench/review/s4_literal_model_prototype.log`):

| Pack | Literals | Current decoder | Prototype | Literal bytes |
|---|---|---|---|---|
| Campylobacterales pack 50 | 117.8 M | 36.7 ns | 18.5 ns (1.98x) | −0.51% |
| R232 pack 1627 (12.7x) | 61.7 M | 36.6 ns | 17.8 ns (2.06x) | −1.03% |
| R232 pack 3166 (6.8x) | 136.7 M | 34.7 ns | 16.5 ns (2.10x) | −0.41% |

Literals decode about twice as fast, not three to four times. The prototype's loop is bound by its chain of
dependent steps (the previous base selects the table row, the row the flag's probability, the arithmetic decoder's
state each next step), not by memory: prefetching the flag's line, an order-5 table and reading the next base's
four rows ahead were no faster. Taking the table's probability out of the flag's context saves another 1–1.5 ns per
literal (about 8%), at 0.15–0.55% in size. The prototype's encoder is also 2–3x faster on literals.

Literals are 59–81% of these packs' decode time on one thread, so a whole pack gains less: 1.41x for
Campylobacterales pack 50, 1.45x for R232 pack 1627 (near the median compression of R232's pooled packs) and 1.73x
for R232 pack 3166 (among the least compressible tenth). These are estimates: each pack's measured decode time less
the literal time saved. Pooled packs take most of a full verify's CPU time; if they take 85–90% of it and gain
1.4–1.5x, a full R232 verify would take 25–30% less CPU time (758 s would become roughly 530–575 s at 48 threads).
That too is an estimate.

**Species packs.** The same probe on Campylobacterales' 18 species packs: literals are 0.84% of their bases and 17%
of their bits, and the single table codes them in 4.2% more bits, so species packs grow by 0.7%; they gain no
speed, since literals are a small part of their decoding. Pooled packs take 73% of the CPU time of decoding all of
Campylobacterales (122–134 s of 164–182 s at 32 threads), so streaming the whole archive would take about 20% less
CPU time.

**Verdict.** As a change to a format with archives to keep, it was not worth it: a new codec version, two literal
models, and rebuilds. With no archives to keep (the project is in development), those costs go, and the comparison
is with the model in use: pooled packs the same size or smaller and faster to decode, species packs 0.7% larger.
The alternative, the mixing model with the longer history, would be about 1% smaller again at today's speed. One
model for all packs is simpler than choosing per pack. So it was adopted.

**Adopted.** The literal model is now the single table (`lit.rs`), and the whole gseq stream moved to a carry-less
range coder (`coder.rs`, Subbotin's: 32-bit, 12-bit frequencies, the last symbol of a distribution taking the rest
of the range), which codes the binary token decisions as two-symbol cases. The stream is `GSQ5` (`GSQ6` with a
reference prefix), with no literal-model sizes in its header, and the container is version 3; older archives are
refused with a request to rebuild. Match finding, token models, the container and the catalogue are unchanged. Both
codecs built the same Campylobacterales and R232-sample archives (same packs), each decoded three times,
alternating, on a shared host (`bench/review/s4_literal_model_adopted.log`):

| | Previous model | Single table | Change |
|---|---|---|---|
| Campylobacterales, 49 pooled packs | 567.27 MB | 566.94 MB | −0.06% |
| Campylobacterales, 18 species packs | 157.18 MB | 158.31 MB | +0.72% |
| R232 sample, 11 pooled packs | 186.46 MB | 185.39 MB | −0.57% |
| R232 sample, decode on 1 thread | 35.5 s (69 MB/s) | 22.4 s (109 MB/s) | 1.59x |
| Campylobacterales pack 50, decode on 1 thread | 5.29 s | 3.47 s | 1.52x |
| Campylobacterales pooled packs, 32 threads (wall; CPU) | 7.1 s; 123–134 s | 4.6 s; 84–89 s | 1.55x; 1.47x |
| Campylobacterales species packs, 32 threads (CPU) | 39–43 s | 36 s | 1.1x |

Sizes are what the probe predicted. Decoding is faster than the 1.4x estimated from the literal benchmark. Species
packs, where literals are a small part, also decode about 10% faster, so the range coder's token decisions and the
smaller model state (160 KB against 2.5 MB, set up afresh for every block) probably account for the rest. Decoding
all of Campylobacterales takes about 28% less CPU time. The R232 archive has not been rebuilt, so the R232 figures
elsewhere in this document are for the previous model.

### 19.5 The remaining features of REVIEW section 6

**`list --long`, `--columns`, header rows.** `--columns` takes any of `accession`, `pack`, `index`, `fasta_bytes`,
`contigs`, `bases`, `md5`, `verbatim`, `taxonomy` and the seven ranks (`domain` to `species`, without their
prefix). `--long` is a fixed choice of six. Both, and `list --contigs`, now print a header row, as `stats --packs`
and `append --dry-run` already did; `--no-header` leaves it out. A plain `list` has no header, since its output
is what `--list` reads.

**Metadata.** `build --meta KEY=VALUE` and `append --meta KEY=VALUE` (an empty value removes the key) store
free-form pairs in the catalogue head; `info` and `stats` print them. `append` no longer needs `-g` when only
`--meta` or `--remove` is given, which is also the cheap way to give an old archive the new catalogue layout
(one catalogue of dead space: 0.4 MB on Campylobacterales, 27 MB on R232).

**`verify --quick`.** Reads every pack and compares its xxh3 with the catalogue (the catalogue's own checksum is
checked on open). Campylobacterales: 0.09 s from the page cache. R232: 8,946 packs (133.4 GB) in 6.4 s at 48 threads, also from
the page cache, against about 13 minutes for a full verify (`bench/review/r232_verify_quick.log`).

**`subset` and `compact`.** `Archive::copy_to` writes a new archive holding a selection of genomes: packs are
read, checked against their xxh3 and written as they are, renumbered, with reference packs carried along and
taxonomy strings pruned. `subset` selects like `extract`; `compact` selects everything, which drops packs with
no genome left and the catalogues of earlier appends. `subset --taxon g__Helicobacter` of Campylobacterales:
2,903 genomes, 12 packs, 153 MB of 725 MB in 0.6 s, verified. `compact` of the archive that had been updated by
`append`: 436 kB reclaimed in 2.9 s, same genomes, MD5s and taxonomy, verified. Packs are copied whole, so a
subset that takes part of a pooled pack carries the rest of that pack unlisted; the command says how many
genomes that is.

**Memory budget.** Encoding a pack on one thread peaked at 0.99 GB for 0.42 Gbp and 3.80 GB for 1.64 Gbp of one
species (2.3 bytes per base), and at 4.17 GB for a pack pooled from 600 species (1.20 Gbp; 3.5 bytes per base).
Decoding takes the pack's FASTA size plus its compressed bytes. `par_budgeted` starts a pack (when building) or
a group of packs that share a reference (when extracting) only while the estimates of those in progress fit the
budget: `--max-memory`, else 80% of the smaller of `MemAvailable` and the control group's limit. A pack larger
than the budget runs alone. The estimates are conservative for packs of one species and the budget is a plan,
not a limit that is enforced. When rendering in parallel would take more than a quarter of the budget in per-thread
buffers, the genomes of a pack are rendered one after another.

Campylobacterales, 32 threads (the host has 520 GB free, so the default budget does not bind here):

| | No limit | `--max-memory 12G` | `8G` | `4G` |
|---|---|---|---|---|
| `build`: time, peak memory | 110 s, 44.0 GB | 340 s, 9.7 GB | | |
| `verify`: peak memory | 15.3–15.5 GB | 8.1–10.0 GB | 6.7 GB | 4.2–4.3 GB |
| `verify`: time | 13.0 s | 14.6 s | 25–28 s | 31–41 s |

The two builds give archives of the same size (three bytes apart, from the order the packs were written in), and
both verify. The verify times were taken while other jobs ran and are rough. A budget below the largest pack
cannot be met: at `1G`, verify peaked at 3.7 GB, one pack at a time.

**Library.** `Archive::stream` returns an iterator of decoded genomes fed by the thread pool through a bounded
channel; `Archive::genome` reads one; `Archive::ids_in_taxon`, `resolve_accessions`, `read_pack_index`,
`fetch_regions` and `copy_to` cover the rest. The crate documentation has a compiled example. `python/` is a PyO3
module over it (`Archive.get`, `.genomes`, `.entries`, `.contigs`, `.fetch`), built with maturin; decoding
releases the interpreter lock. Streaming g__Helicobacter (2,903 genomes, 4.79 GB) through Python took 7.0 s
against 6.2 s for the command-line tool. `python/tests/test_gcompress.py` compares the module with the tool on
any archive; it passed on a 250-genome archive and on the Campylobacterales archive with reference packs, with
the module installed by `pip` in a fresh environment (Python 3.12).

**Shell completions.** `gcompress completions bash|zsh|fish|elvish|powershell`, from `clap_complete`.

### 19.6 Checks

| Check | Result |
|---|---|
| `cargo test --release` | 64 tests pass (44 unit, 19 integration, 1 documentation example); clippy is clean |
| Mutation fuzz, now also over the sections of a catalogue and over a stored catalogue | no panic in 4,000 iterations in debug mode or 30,000 in release mode. The first debug run failed on an overflow in the test's own mutation code, which was fixed |
| Codec unit tests with overflow checks on (debug mode) | 17 pass |
| Old catalogue layout | a test rewrites a new archive in the version 1 layout, then lists, verifies, appends to, subsets and compacts it; the R232 and Campylobacterales archives are version 1 and were used throughout |
| Packs written before and after §19.4 | byte-identical (§19.4) |
| Campylobacterales archives, with and without reference packs | verify OK (14,392 genomes each) |
| Python module, built from the final sources | its test passes on a 60-genome archive and on the Campylobacterales archive with reference packs |

Full R232 verify (901,341 genomes, 3,284 GB), 48 threads:

| Binary | Time | CPU time | Peak memory | Log in `bench/review/` |
|---|---|---|---|---|
| Before this section | 1,030 s | 43,132 s | 32.3 GB | `r232_verify_after_fixes.log` |
| MD5 eight at a time; packs taken in archive order | 1,091 s | 42,129 s | 84.3 GB | `r232_verify_md5mb_in_order.log` |
| The same, with the pool scheduling the packs | 959 s | 41,512 s | 28.5 GB | `r232_verify_md5mb.log` |
| With the decoder of §19.4: the final binary | 758 s | 30,462 s | 32.1 GB | `r232_verify_s4.log` |

The second row is a fault that the first full run showed and the Campylobacterales runs had not: with a
budget set, which it is by default, `par_budgeted` started packs in archive order. R232's pooled packs sit
together, so all 48 threads held one at the same time, and peak memory was 84 GB where earlier runs had
27–45 GB. The budget (80% of 520 GB here) did not bind, so nothing was held back. `par_budgeted` now leaves
the scheduling to the thread pool whenever the largest packs, one per thread, fit in the budget together, and
takes packs in order only when it has to hold some back.

Other jobs of this work (tests, the fuzz runs) shared the host during the last three runs. Against the binary
before this section, a full verify takes 26% less time and 29% less CPU time: 4.3 GB of FASTA per second.

### 19.7 The R232 archive in the new catalogue layout

`append --meta release=R232` on `bench/m5/r232.gcz` wrote a catalogue in version 3 after the old one, with
footer version 2: 28.5 s, 1.8 GB peak, and 27.0 MB more in the file (133,428,376,064 to 133,455,390,572
bytes). The 31.0 MB catalogue it replaced is now unused space, which `compact` would reclaim. No pack was
touched.

| Check | Result |
|---|---|
| `list` with every column (accession, pack, index, FASTA bytes, contigs, bases, MD5, verbatim flag, taxonomy), 901,341 rows | identical before and after |
| `taxa -r s` | identical |
| `verify --quick` | all 8,946 packs and the catalogue match their checksums |
| *E. coli* K-12 extracted with `--verify` | MD5 matches the catalogue |

`verify --quick` took 111 s this time against 6.4 s before: the archive was no longer in the page cache, so
this was the speed of the network file system (1.2 GB/s), not of the check.

Median of seven runs at 16 threads, on the R232 archive itself:

| Command | Before §19 | Version 1 catalogue, new binary | Version 3 catalogue |
|---|---|---|---|
| `list --genome` | 0.35 s | 0.25 s | 0.12 s |
| `list --contigs --genome` | 0.45 s | 0.33 s | 0.12 s |
| `extract --genome` (*E. coli* K-12) | 0.68 s | 0.58 s | 0.37 s |
| `info` | 0.46 s | 0.46 s | 0.33 s |
| `taxa -r g` | 0.59 s | 0.58 s | 0.36 s |

A build of gCompress from before this work cannot open the archive now: it reports an unsupported container
version.

### 19.8 Safe code

§19.1, §19.3 and §19.4 brought `unsafe` into gCompress: raw pointers and unchecked indexing in the literal
decoder, uninitialised memory in the catalogue reader, and pointer loads in the AVX2 MD5. Each was replaced by
safe code, and the crate now has `#![deny(unsafe_code)]` (the binary `#![forbid(unsafe_code)]`) with
few exceptions, one line each, marked with `#[allow(unsafe_code)]`:

- **`hint::prefetch`**, which asks the CPU to load a table entry before it is needed. Stable Rust has no safe
  prefetch. A prefetch cannot fault, whatever the address, and changes nothing the program sees, so the helper
  takes a table and an index and needs no range check: the encoder runs the same instructions as before.
- **The call into the AVX2 MD5 after the CPU is found to have AVX2.** Rust requires `unsafe` to call code
  compiled for a CPU feature the build does not assume. The code it calls is safe: since Rust 1.87 the AVX2
  intrinsics that take no pointer are safe inside a function compiled for AVX2, and the message words are read
  from slices. The AVX2 k-mer hashing of `order` (§32) starts in the same way.

A third place came with the metadata tables (§23): **`src/sql.rs`**, which has `#![allow(unsafe_code)]` for the
whole file. `rusqlite`'s virtual-table interface declares two of its traits `unsafe` (`VTab` and
`VTabCursor`), because SQLite holds the table and cursor structs behind raw pointers and the
implementation must keep their layout (`#[repr(C)]`, the SQLite base struct first). The file also declares the
table `Send`, which `rusqlite` requires of a module's data; the connection is used on one thread. No raw pointer
is dereferenced in gCompress's own code: values go to SQLite through `rusqlite`'s safe `Context::set_result`.
One call there is to SQLite directly, `sqlite3_hard_heap_limit64` with a number: the pragma for it can only lower
the limit, for the whole process (third review, B68).
Without the virtual table, SQL would need the table loaded into SQLite first, which §3 of `docs/METADATA.md`
measured at 3.3 s and 1.2 GB per query.

A fourth came with packs in pieces (§36): **`src/gseq/shared.rs`**, the buffer that several threads decode one pack into. Each
writes to a block of its own and reads what the others have finished, which are overlapping borrows that safe Rust cannot
express. The rules that make it sound are checked in that file at every read and write, and not left to the decoder, so a
damaged stream cannot break them: only one thread ever writes to a block, front to back, and another reads from it only what the block's
progress, stored with `Release` after the write and loaded with `Acquire`, has passed. Atomic bytes would be safe code, but copies could not use `memcpy`.

The first two could go only at a price. Without prefetching, or with an ordinary read in its place, decoding a pooled
pack took 16% longer (one thread, five runs: 5.22 s against 6.08 s and 6.05 s), a mixed pack 13% and a pack of
one species 5%; building 40 genomes of a pooled pack took 13.2 s against 19.8 s (+50%), and of a mixed pack
4.4 s against 5.8 s (+31%), with byte-identical packs. Without the AVX2 call, MD5 would be either the plain
version written with arrays of eight lanes, which the compiler does not vectorise well (812 MB/s on one core
against 3,750 MB/s, and 878 MB/s compiled for AVX2), or the AVX2 version with the whole program built for AVX2
(`-C target-cpu=x86-64-v3`), which then does not run on processors without it (Intel before 2013, AMD before
2015).

What the safe versions cost, one thread unless stated, medians, the old and new builds alternating (the
literal decoder measured here has since been replaced by the single-table model of §19.4, safe code from the start):

| | Unsafe | Safe | Change |
|---|---|---|---|
| Literal decoder: pooled pack 50 of Campylobacterales (207 MB), four series | 5.22, 5.37, 5.42, 5.21 s | 5.37, 5.47, 5.61, 5.38 s | +2.0% to +3.5% |
| Mixed pack 37 (206 MB), four series | 1.26, 1.33, 1.37, 1.43 s | 1.30, 1.38, 1.41, 1.31 s | +2.9% to +3.2%; the fourth series too noisy to read (1.29–1.71 s) |
| Pack 12, one species (1.80 GB), three series | 1.86, 2.09, 1.93 s | 1.87, 2.14, 1.96 s | +0.5% to +2.4% |
| `extract --all --null` of Campylobacterales (25.9 GB), 16 threads, CPU time, four runs | 154.6 s | 155.5 s | +0.6%; runs spread over 141–187 s |
| MD5 of 75 buffers (0.25 GB), best of five, two runs | 3,737–3,766 MB/s | 3,654–3,664 MB/s | −2.5% |
| `verify` of Campylobacterales, 16 threads, CPU time, three runs | 196 s | 200 s | +1.7%, within the spread of the runs |
| Catalogue of R232: `list --genome`, nine runs | 114 ms (16 threads), 160 ms (96) | 113 ms, 170 ms | none measurable |
| Build of 40 genomes, one thread, four runs: pooled pack 50, mixed pack 37 | 12.81 s, 4.22 s | 13.13 s, 4.43 s | same instructions; the runs spread over 12.2–14.2 s and 3.9–4.8 s |

The decoder's 2–3% is in the bounds checks on the two context tables and the weight sets, whose sizes the
compiler cannot know; the tables of fixed size (stretch, squash, order-4, predictor) need none. Masking the
indexes with the tables' power-of-two sizes and recomputing the confidence count where the compiler can bound it
did not recover it (+2.6% and +3.7% against +2.0% and +3.0%). The host was shared during these runs (load 15–86
on 96 cores), so single runs vary by more than the differences; the medians agree across series. On a full R232
verify, where pooled packs take most of the CPU time, the expected cost is 2–3% of the CPU time, about 20 s of
758 s; that full run was not made.

The catalogue is now allocated by a parallel collect of empty entries, which touches its memory from many threads
as the uninitialised fill did, and then filled in place. MD5 keeps its runtime choice between AVX2 and one buffer
at a time.

Checks: 64 tests pass, clippy is clean, and the documentation builds without warnings. The mutation fuzz ran 30,000
iterations in release mode and 4,000 in debug mode with no panic. The debug-mode unit tests, which this work ran
for the whole library for the first time, failed on two overflows in the test catalogue's sample data (an eager
`then_some(i - 1)` at `i = 0` and an unwrapped multiplication); both were fixed in the test. The packs written by
the old and new builds are byte-identical (everything before the catalogue in the 40-genome builds above, built
twice), the FASTA extracted from pack 50 on one thread is identical, the full R232 listing with MD5s is identical,
both Campylobacterales archives verify, R232 passes `verify --quick`, and *E. coli* K-12 extracted from R232 with
`--verify` matches its MD5.

## 20. Compression ideas measured for size and query cost (2026-12-19)

REVIEW §3 listed ideas for smaller archives, most of them unmeasured, against the literal model of the review.
Since then the literal model has become the single table of §19.4, so each idea was measured again against the
codec of `main` (f4a5153), for what it saves and for what it costs queries. Raw numbers are in
`bench/review/compression_reprofile.log`; the experimental code is `bench/review/compression_reprofile_experiments.patch`
(applies to f4a5153; features `probe`, `lit2`, `lit2_norate`, `lit2_noapm`, `lit2_noagree`).

Test sets:

- **Sparse**: the 738 genomes of R232's pooled packs 1328–1339, consecutive packs with 1.3–1.8 genomes per species
  (2.46 Gbp). Pooled packs with fewer than two genomes per species hold 78 GB of R232's 133 GB.
- **Campylobacterales**: 14,392 genomes, 49 pooled and 18 species packs, as in §19.4.
- **15 R232 pooled packs**, each encoded on its own by the hidden `codec-bench` command: the 12 of §19.4 and three
  of the sparse set.

The host was shared throughout. An R232 rebuild ran at 48 threads and the load average reached 93 on 96 threads,
so timings compare CPU time, with the variants run alternately. R232 estimates apply a test set's percentage to
R232's pooled packs (121 GB, measured with the previous model).

### 20.1 Header stream

Every tenth pack of R232 (895 packs, 12.2 million headers, 1.59 GB of header text) was taken from `list --contigs`
and recompressed per pack (`bench/review/compression_reprofile_headers.py`):

| Header stream | Bytes | Change |
|---|---|---|
| As stored (zstd 19) | 74.7 MB | |
| Accession as shared prefix and rest, descriptions apart (zstd 19) | 58.7 MB | −21.4% |
| Each header as tokens against the previous one: same, numeric delta or literal (zstd 19) | 53.9 MB | −27.8% |
| As stored, xz −9e | 59.1 MB | −20.8% |
| Tokens, xz −9e | 48.9 MB | −34.5% |

Tokens with zstd would save about 0.21 GB on R232 (0.16%). xz would save 0.05 GB more, but it decompresses about
10x more slowly (0.75–0.78 s against 0.08 s for 168 MB of headers). Every query reads the header stream of each
pack it touches, so xz would add about 8 ms per pooled pack and make `list --contigs` 10x more costly in CPU time.
Turning tokens back into headers is a single pass that was not timed; at about 1.8 MB of headers per pooled pack, it
should cost a few milliseconds per pack. Either form changes the pack format.

### 20.2 Larger pooled packs

| `--min-pack-bases` | 200 Mbp (default) | 400 Mbp | 1 Gbp |
|---|---|---|---|
| Sparse: archive | 305.6 MB (12 packs) | −0.56% (7) | −1.00% (3) |
| Campylobacterales: archive | 725.6 MB (67 packs) | −0.80% (41) | −1.84% (23) |
| Sparse: one genome of a pooled pack, 30 genomes, mean (median, slowest) | 1.70 s (1.44, 3.13) | 3.11 s (3.06, 7.66) | 5.89 s (4.98, 15.97) |
| Campylobacterales: the same | 0.71 s (0.67, 1.68) | 1.35 s (1.17, 4.31) | 2.84 s (2.29, 10.22) |
| Resident memory of one such query (sparse) | 0.15 GB | 0.26 GB | 0.49 GB |
| Sparse: one genus of pooled packs, 10 genera, mean | 1.70 s | 3.00 s | 5.37 s |
| Campylobacterales: the same | 0.99 s | 2.49 s | 6.44 s |
| Whole archive, 16 threads, CPU time (sparse; Campylobacterales) | 39.0 s; 113 s | 38.8 s; 112 s | 37.7 s; 112 s |
| Campylobacterales whole archive, resident memory | 7.9 GB | 9.4 GB | 12.6 GB |
| Build, 16 threads, CPU time (sparse; Campylobacterales) | 378 s; 1,575 s | 424 s; 1,932 s | 624 s; 2,142 s |
| Campylobacterales build, resident memory | 22.0 GB | 32.5 GB | 45.9 GB |

On R232 that would be 0.7–1.0 GB smaller at 400 Mbp and 1.2–2.2 GB smaller at 1 Gbp. Single-genome and genus
queries on pooled packs take 1.8–2.5x as long at 400 Mbp and 3.5–6.5x as long at 1 Gbp, with memory rising in step.
Streaming everything costs the same CPU time. Its wall time rose on these small sets only because they have fewer
packs than threads, which R232 does not. Building costs 12–23% more CPU time at 400 Mbp and 36–65% more at 1 Gbp.

### 20.3 A more sensitive seed index

The match finder indexes every eighth position by a spaced seed of span 20 (weight 14), with eight slots per
bucket. Changing these is an encoder change only: the stream format stays the same and every decoder reads the
result. Each of the 15 packs was encoded by `codec-bench` with each setting, one process per pack:

| Setting | Size | Sparse packs | Encode time | Decode time | Encoder memory |
|---|---|---|---|---|---|
| Span 20 (weight 14), every 8th position, 8 slots (default) | 264.76 MB | | 1.00x | 1.00x | 2.0 GB |
| 16 slots | +0.02% | +0.01% | 1.16x | 1.00x | 1.7 GB |
| Span 17 (weight 12) | −0.40% | −0.41% | 2.02x | 1.00x | 1.7 GB |
| Every 4th position | −0.47% | −0.60% | 1.31x | 1.01x | 2.3 GB |
| Span 14 (weight 10) | −0.89% | −0.92% | 5.15x | 1.07x | 1.9 GB |
| Span 17, every 4th position | −0.91% | −1.01% | 2.68x | 1.07x | 2.3 GB |
| Span 17, every 4th, minimum match 20 instead of 24 | +1.56% | +0.92% | 2.81x | 1.06x | 2.3 GB |
| Span 17, every 4th, jump identity 40 instead of 44 | −0.47% | −0.82% | 2.91x | 1.09x | 2.4 GB |
| Span 17, every 2nd position | −1.30% | −1.42% | 4.07x | 1.09x | 3.3 GB |
| Span 14, every 4th position | −1.35% | −1.41% | 5.05x | 0.99x | 2.3 GB |

The rows for span 14 alone, minimum match 20, jump identity 40 and every 2nd position ran in a second batch under
different load, so their time ratios are rougher than the others. The decode column is the sum of 15 single-pack decodes run alongside other
work. Repeated on its own, one after another (packs 1328, 2579 and 8866), decoding took 8.74 s with the default
seeds, 8.61 s with span 17 every 4th position and 8.97 s with span 14 every 4th: no measurable change. More
sensitive seeds find more and shorter alignments for the matches and the literal predictor. Admitting shorter far
matches costs more than it gains. Extra slots per bucket make no difference.

On R232's pooled packs this is about 0.57 GB for every 4th position, 1.1 GB with span 17 added, and 1.6 GB for the
two most sensitive settings, at no cost to queries. Species packs were not measured; their matches are long and
easy to find, so they should gain less. The cost is build time. The last R232 build took 2 h 18 min at 48 threads,
mostly encoding, so it would take roughly 1.3x, 2.7x or 4–5x as long. `append` would also be slower, by the same
factors on the packs it writes.

**Not adopted.** Against the whole 133 GB archive these are 0.4%, 0.8% and 1.2%. That is too little for builds
that take 40 minutes, about 4 hours or 7–9 hours longer. The defaults stay as they are. If build time ever stops
mattering, every 4th position (0.4% for 1.3x) is the cheapest of the three.

**Measured again after E2 (2026-12-21).** The faster encoder of the second review (REVIEW §9.2, E2) made every 4th
position cost about what every 8th cost before it, so the setting was measured again, with E1 and E2 in (fadcc80).
It was built three ways, alternately, at 16 threads with no memory budget: every 8th position, every 4th, and every
4th with the index sized to its entries rather than rounded up to a power of two (REVIEW E11). Raw numbers are in
`bench/review/review2/e3_seed_step.log`.

| Test set | Every 8th | Every 4th | Every 4th, sized index | Build CPU, sized index | Peak memory, sized index |
|---|---|---|---|---|---|
| Sparse, 738 genomes | 305.49 MB | −0.58% | −0.59% | 275 → 336 s (+22%) | 6.8 → 8.4 GB |
| Campylobacterales, 14,392 genomes | 725.63 MB | −0.89% | −0.89% | 972 → 1,241 s (+28%) | 24–28 → 37 GB |
| … its 18 species packs | 158.31 MB | −3.02% | −2.97% | | |
| … its 49 pooled packs | 566.94 MB | −0.29% | −0.31% | | |
| One species pack, 400 *C. jejuni* genomes (`codec-bench`) | 4.56 MB | −4.28% | −3.97% | | 2.94 → 3.36 GB (every 4th: 4.03 GB) |

Every archive verified with the every-8th binary, and decoding took the same CPU time (25.4–25.7 s and 82.8–83.8 s).
Species packs gain far more than guessed above: 3–4%, not less than pooled packs. R232's species packs hold
12.2 GB, its pooled packs with two or more genomes per species 43.1 GB and those with fewer 77.6 GB, so every 4th
position would save about 0.37–0.49 + 0.13 + 0.46, about 1.0 GB (0.75%). Against the code with E2, builds take
22–28% more CPU and 25–40% more memory; the R232 build, already held back by its memory budget (§22), would take
about 50 minutes longer or more. The sized index gives the same size within 0.05% and half the extra memory.

**Not adopted again.** 0.75% of the archive does not pay for a quarter more build time and memory. E2's gain is kept
as faster builds.

### 20.4 The literal model

**A probe first.** The `probe` feature scores candidate literal models on every literal the decoder decodes, next
to the model in use. All see the same symbols, contexts and diagonal predictions, and are costed with the coder's
12-bit probabilities. Change in literal bytes:

| Candidate | Sparse (1.30 billion literals) | Campylobacterales (2.18 billion) |
|---|---|---|
| F1: hit flag as the average of a fast and a slow counter | −0.08% | −0.09% |
| F2: an APM (secondary estimation) after the hit flag, in the context of the last four bases | −0.20% | −0.24% |
| F3: the hit flag's context also says whether the second diagonal predicts the same base | −0.19% | −0.38% |
| E1: a second expert: after a miss, a hit flag for the second diagonal's base | +0.01% | −0.16% |
| T1: frequency rows as the average of two rates | +0.33% | +0.23% |
| F1 and F2 | −0.24% | −0.30% |
| All five | −0.11% | −0.62% |

The second expert fails because the decoder has no second homologue to offer. After a miss, the second most recent
diagonal holds the right base for 27–28% of misses, and any of the other three for 56–59%. Guessing among the three
remaining bases would score 33% and 70%. Those diagonals are older positions on the same alignment (before an indel)
or alignments that stopped matching, not other copies. An expert in the sense of XM would need the encoder to find
a second homologue and send its diagonal, which was not tried. In sparse packs only 47% of literals have a
prediction at all.

**Then built.** The flag refinements were written into the encoder and decoder (feature `lit2`, with features that
leave out each part), the test sets built with them, and decoding timed alternately with the current codec (three
runs each):

| Variant | Sparse archive | Campylobacterales archive | Decode, sparse, one thread, CPU time | Campylobacterales, 16 threads, CPU time |
|---|---|---|---|---|
| Current | 305.6 MB | 725.6 MB | 36.4–41.1 s | 132–151 s |
| F3 alone | −0.16% | | 39.8–41.8 s (+6.5%) | |
| F2 alone (APM on the current flag) | −0.18% | | 47.5–48.8 s (+26%) | |
| F1, F2 and F3 | −0.36% | −0.38% | 51.0–56.6 s (+43%) | 190–203 s (+38%) |

F3 is the only one cheap enough to consider: about 0.19 GB on R232 for 6–7% more CPU time on every pooled-pack
decode. The APM and the two-rate counters would give back a third of what S4 gained in decode speed, for about 0.25
GB more. For comparison, §19.4 found that the previous mixing model, with a longer predictor history, would make
pooled packs 0.6–1.2% smaller, about 1 GB, at about 1.5x the decode time of the single table.

### 20.5 Ranking

| Change | R232 saving (estimate) | Cost to queries | Other cost | Format |
|---|---|---|---|---|
| More sensitive seeds: every 4th position, span 17 | 0.57 GB (every 4th only), 1.1 GB (both); every 4th measured again with species packs: about 1.0 GB | none measurable | build 1.3x or 2.7x; encoder memory +15%. After E2, every 4th: build CPU +22–28%, memory +25–40% | unchanged |
| The same at span 17 every 2nd, or span 14 every 4th | 1.6 GB | none measurable | build 4–5x | unchanged |
| Header tokens (zstd) | 0.21 GB | a few ms per pack touched (estimate) | | new header coding |
| F3: second-diagonal agreement in the flag's context | 0.19 GB | +6.5% CPU time on pooled packs | | new literal model |
| APM and two-rate counters on top of F3 | 0.25 GB more | +43% CPU time on pooled packs in all | | new literal model |
| Larger pooled packs, 400 Mbp | 0.7–1.0 GB | pooled single-genome and genus queries 1.8–2.5x; memory 1.7x | build +12–23% CPU | option exists |
| Larger pooled packs, 1 Gbp | 1.2–2.2 GB | the same 3.5–6.5x; memory 3.2x | build +36–65% CPU, 2x memory | option exists |
| Second expert from the decoder's diagonals | none | | | |
| Back to the mixing model with a longer history | about 1 GB | pooled decode about 1.5x slower | | new literal model |

None of these is worth much. Each saves at most 1.7% of the 133 GB archive, and each costs build time or query
time. The more sensitive seed index costs queries nothing and needs no format change, but it buys 0.4–1.2% with
builds 1.3–5x as long, so it was not adopted (§20.3). The header transform is small, 0.16%, but nearly free. F3
trades a little decode speed for a little size. Larger pooled packs and the heavier literal models buy size
directly with query time. The savings were measured one at a time; whether they add up when combined was not
measured. The current defaults are a reasonable place to stop.

## 21. Rust 1.100 (2026-12-19)

gCompress now builds with Rust 1.100.1, the latest stable release, instead of 1.91.0: `rust-version = "1.100"`
in `Cargo.toml`, and `gcompress/rust-toolchain.toml` pins 1.100.1, which rustup installs on first use. No source
change was needed: the code compiles without warnings, clippy (`--all-targets`) reports nothing, and the 64 tests
pass. The edition stays 2021. (Later, after the second review's U14, `rust-version` went back to `"1.91"`: it is a
minimum, and 1.91.0 still builds the code; the toolchain file still selects 1.100.1.)

Both compilers built commit 115d7fc. Each test ran the two binaries alternately, in random order, on the sparse
set of §20 (738 genomes, 2.46 Gbp, 12 pooled packs), on a host with a load of 7–30 from other work. Raw timings:
`bench/review/rust_1.100_bench.tsv`.

| Test | Runs each | Rust 1.91.0 | Rust 1.100.1 | Change |
|---|---|---|---|---|
| `build -t 16`: CPU time | 3 | 380–385 s | 366–372 s | −3.2% |
| `build -t 16`: wall time | 3 | 37.5–40.2 s | 36.4–43.9 s | within noise |
| `build -t 16`: peak memory | 3 | 6.6 GB | 6.6 GB | none |
| `extract --all --null -t 1`: CPU time | 6 | 34.07–34.38 s | 34.20–34.40 s | +0.2% (median), within the spread |
| `extract --all --null -t 16`: CPU time | 9 | 34.6–36.0 s | 34.7–36.0 s | +0.6% (median), within the spread |
| `verify -t 16`: CPU time | 2 | 35.2–35.4 s | 35.4–35.7 s | +0.6% |
| `extract --genome --null -t 4`, 10 pooled genomes: total wall | 1 | 14.39 s | 14.44 s | +0.3% |
| `extract --taxon g__… --null -t 16`, 5 genera: total wall | 1 | 9.30 s | 9.34 s | +0.4% |
| `list --genome`, 10 genomes: total wall | 1 | 0.10 s | 0.10 s | none |
| Compiling gCompress (`cargo build --release`, 16 jobs) | 1 | 19.1 s | 17.1 s | −10% |
| Binary | | 5.10 MB | 5.13 MB | +0.6% |

The archives are the same: every stream has the same size to the byte, and the genomes and MD5s listed match.
The files differ in byte order from 42 MB on, as two builds with the same compiler do (packs are written as they
finish), and in one byte of the catalogue, which holds the build time. Encoding takes 3% less CPU time with the
new compiler; decoding is as fast as before, within the spread of repeated runs.

### 21.1 Repeated on the current code (2026-12-22)

The comparison above predates the faster decoder and match finder (REVIEW E1, E2), the metadata tables (§23) and
the genes (§24), so it was repeated on commit 740c286. Both compilers built the same exported copy of that commit.
Under each, the code compiles without warnings, clippy (`--all-targets`) reports nothing, and the 101 tests pass.
Test sets: the sparse set of §20 and Campylobacterales (14,392 genomes, 49 pooled and 18 species packs, built with
`--representatives`), the latter also with GTDB's Prodigal genes and with GTDB's metadata as a table. Each test ran
the two binaries alternately, in random order, with the inputs in the page cache, on a host with a load of 5–22
from other work. Raw timings and scripts: `bench/review/rust_1.100_recheck_*`.

**The results are the same.**

- Built at one thread, the two sparse archives have the same size (305,587,775 bytes) and the same first
  305,559,249 bytes, which is all of the pack data. 209 bytes differ, all in the catalogue at the end of the file,
  which holds the build time.
- At 16 and 32 threads every stream has the same size to the byte, for both sets, with genes and with the table.
  The files differ by up to 6 bytes in size, as much between two builds with one compiler as between compilers.
- `list` with pack, index, sizes and MD5, `list --contigs` (1,052,847 lines), `stats`, the table's export and
  schema, an SQL query with `GROUP BY` and averages, `list --where` and `order` print the same output.
- Each binary verifies the archives the other built, with and without genes.
- Each binary, reading the other's archive, writes the same FASTA for the 738 sparse genomes, with the MD5s of the
  catalogue; the same gzip tar stream for one genus; and the same genome, GFF, gene and protein files for one genus
  (1,800 files).

**Speed.** CPU time (user and system), as the range over the runs; the change is between the medians.

| Test | Runs each | Rust 1.91.0 | Rust 1.100.1 | Change |
|---|---|---|---|---|
| `build -t 16`, sparse | 3 | 308–327 s | 286–301 s | −4.4% |
| `build -t 32`, Campylobacterales | 2 | 1,215–1,216 s | 1,128–1,208 s | −3.9% |
| `extract --all --null -t 1`, sparse | 5 | 25.6–27.3 s | 25.5–27.3 s | −1.2% |
| `extract --all --null -t 16`, sparse | 5 | 26.5–27.3 s | 26.3–26.9 s | −0.3% |
| `extract --all --null -t 1`, Campylobacterales | 2 | 85.0–85.6 s | 84.9–85.0 s | −0.4% |
| `extract --all --null -t 16`, Campylobacterales | 4 | 95.5–99.6 s | 94.8–97.5 s | −1.9% |
| `verify -t 1`, sparse | 3 | 26.8–27.0 s | 26.7–26.9 s | −0.4% |
| `verify -t 1`, Campylobacterales | 2 | 95.1 s | 94.4–94.5 s | −0.6% |
| `verify -t 16`, Campylobacterales | 9 | 104.9–110.8 s | 106.6–113.5 s | +2.9% |
| `extract --taxon g__Helicobacter --verify --null -t 1` | 3 | 21.4 s | 21.3–21.4 s | −0.3% |
| `extract --taxon g__Helicobacter --gzip 6 --tar -t 16` | 2 | 333–336 s | 331–332 s | −0.9% |
| `extract --genome --null -t 4`, 10 pooled genomes: total wall | 1 | 10.20 s | 10.22 s | +0.2% |
| `extract --taxon g__… --null -t 16`, 5 genera: total wall | 1 | 10.53 s | 10.48 s | −0.5% |
| `genes add -t 32`, Campylobacterales | 2 | 1,188–1,215 s | 958–960 s | −20% |
| `extract --taxon g__Helicobacter --files gff,genes,proteins --null -t 16` | 3 | 125–126 s | 96–99 s | −22% |
| `verify -t 16` with genes, Campylobacterales | 2 | 666–668 s | 522–533 s | −21% |
| `table add`, GTDB metadata | 2 | 10.3–10.4 s | 9.7 s | −6% |
| `sql` with `GROUP BY`; `list --where`: wall | 5 | 0.03 s; 0.02 s | 0.03 s; 0.02 s | none |
| `order -t 16`, Campylobacterales | 3 | 171.5 s | 178.8–179.4 s | +4.4% |
| `order -t 16`, sparse | 10 | 4.9–5.7 s | 5.1–6.2 s | +4.0% |
| `order -t 16`, sparse as uncompressed FASTA | 6 | 3.3–3.6 s | 3.5–3.7 s | +2.0% |
| Compiling gCompress (`cargo build --release`, 16 jobs): CPU time | 1 | 184 s | 173 s | −6% |
| Binary | | 8.95 MB | 8.85 MB | −1.1% |

Peak memory is the same within the spread of repeated runs (sparse build 5.9 GB with both).

With the new compiler, encoding takes 4% less CPU time, decoding is as fast as before, and everything that renders
genes (the GFF, gene and protein text, and their checksums in `verify`) takes about 20% less. Two tests are slower:

- **`order`**, by about 4%. The runs barely vary, so this is real. Most of it is in reading the gzipped input
  (inflate is zlib-rs, which is Rust): on uncompressed FASTA the difference is 2%. `build` reads the same files and
  is faster overall, and `order` runs once per archive.
- **`verify` at 16 threads on Campylobacterales**, by about 3% (2.6% in wall time). It is not in the decoder or the
  MD5: at one thread `verify` and decoding with the MD5 check are 0.3–0.6% faster. The ranges of the two compilers
  overlap, so it may be how the threads were scheduled on a shared host.

Not covered: the Python module and a full R232 build.

## 22. R232 rebuilt with representatives first (2026-12-19)

The R232 archive was rebuilt with the codec of commit 2ca0c0d (the single-table literal model of §19.4,
container version 3) and `--representatives` (§18.2), in the same genome order as the M5 build, so that one-genome
queries for species representatives get the benefit of Q7. The archive built in M5 (`r232.gcz`, container version
2) can no longer be read by this version. Script `bench/m5/run_r232_reps.sh`; logs `bench/m5/r232_reps_build.log`
and `bench/m5/r232_reps_verify.log`, each ending with the output of `/usr/bin/time -v`.

    gcompress build -g gtdb_r232_genomes_sized.tsv --order r232_order.txt \
        --representatives gtdb_r232_reps.txt -o r232_reps.gcz -t 64

| | M5 build (`r232.gcz`), 48 threads | This build (`r232_reps.gcz`), 64 threads |
|---|---|---|
| Archive | 133,428,376,064 bytes (24.6x) | 132,946,716,940 bytes (24.7x), −0.36% |
| Sequence stream | 132.38 GB | 131.90 GB |
| Header stream | 0.765 GB | 0.766 GB |
| Wall time | 2 h 18 min 31 s | 3 h 19 min 52 s |
| Before the first pack: input check and plan | under a minute | about 39 min |
| Encoding | about 2 h 18 min (397 MB/s of FASTA) | about 2 h 41 min (340 MB/s) |
| CPU time (user and system) | 91.8 h | 89.2 h |
| Average threads busy | 39.7 | 26.8 |
| Peak memory (resident) | 106 GB | 248 GB |

The verify that followed passed: 901,341 genomes, 3,284 GB in 12 min 40 s at 64 threads (4.3 GB/s), 57 GB peak.

The new build used less CPU time but took an hour longer, for three reasons:

- **The input check.** `build` now checks that every input file exists before encoding (REVIEW B7, `check_inputs`).
  The genomes are on NFS, and each lookup of a path took about 140 ms, with the server answering each directory
  step in about 25 ms. At 64 threads in parallel that was about 460 files a second, 32–39 minutes for 901,341
  files, with the CPUs idle. The M5 build predates the check.
- **The memory budget.** The log reported that the 64 largest packs would need about 452 GB at once, over the
  budget of 421 GB (80% of the memory available), so at times fewer packs than threads were encoded.
- **A shared host.** Other work was compiling and testing on the same machine during the build. Encoding ran at
  340 MB/s against 397 MB/s for the M5 build, for about the same CPU time.

Peak memory rose from 106 GB to 248 GB because 64 packs, not 48, could be in memory at once, and the budget allowed
it. `--max-memory` caps it, at the cost of build time.

## 23. Metadata tables and SQL selection (2026-12-20)

Built to the design in `docs/METADATA.md`, which gives the details, the measurements and where the build differs
from the draft. In short:

- **Tables in the archive.** `build --table NAME=FILE…`, `append --table`, `table add`, `table drop`,
  `table export`, `table schema [--summary]`. TSV or CSV, plain, gzip or zstd; several files stacked by column
  name; types inferred (integer, real, boolean, date, text) or set with `--types`. The user names every table;
  nothing knows GTDB's columns. Each table is a blob between the packs and the catalogue, one zstd-19 frame per
  column, typed (byte planes for integers, scaled decimals for reals, dictionaries for repetitive text).
- **Catalogue version 4** adds a last section, the table directory (name, place, checksum, rows, column names,
  types and missing counts, source). An archive without tables is still written as version 3, so older builds
  read it.
- **SQL.** SQLite (`rusqlite` 0.44, bundled; cargo feature `sql`, on by default) reads the catalogue and the
  tables through virtual tables, decoding only the columns a query names. `genomes` has a row per genome with
  the catalogue's columns and every table's. `--where EXPR` narrows `--taxon`, `--genome`, `--list` and `--sql`,
  or filters all genomes; `--sql QUERY` selects the accessions a query returns; `gcompress sql` prints a query's
  result. The connection is locked down: no `ATTACH`, defensive mode, and an authorizer that allows only reads.
- **`subset`, `compact`, `verify`, `info`, `list --columns`** know about tables; replaced or dropped tables are
  unused space that `compact` reclaims, and the removed-genome walk of §17.1 steps over table blobs.
- **Python.** `Archive.tables`, `Archive.table(name)`, `Archive.sql(query)`, `Archive.accessions(where=…)` and
  `Archive.genomes(where=…)`.

On R232's metadata (901,341 rows, 113 columns, 1.19 GB of TSV): stored in 138.5 MB (Parquet 121.5 MB), added in
30.5 s with 4.4 GB peak memory; a `--where` filter takes 0.4–0.65 s for the whole process, of which 0.2 s is
opening the catalogue; a window function over all genomes 2.5 s. Binary 3.9 → 6.4 MB stripped.

## 24. Genes stored as coordinates (2026-12-21)

Built to the design in `docs/GENES.md`, step 1 (the Prodigal profile); GENES.md §11 has the details. In short:

- **Gene sets.** `genes add ARCHIVE SET genes.tsv`, `genes drop`, and `--genes SET=FILE` on `build` and
  `append`. A genes table lists accession and Prodigal GFF, and optionally the translation table and the gene and
  protein FASTA files to check against. A gene is stored as its left end, strand and partial bits, RBS field and,
  on the − strand, which start codon it uses; its right end, start type, ID and GC are worked out from the genome.
  Scores are kept only with `--gene-scores`.
- **Checked before anything is written.** Every genome's GFF is parsed, rebuilt from what would be stored and
  compared with the input; a genome whose contigs, coordinates, starts or stops do not fit the stored genome, or
  that states no translation table, is refused, and one refusal means nothing is written.
- **Gene blobs**, one per pack per `genes add`, between the packs and the catalogue: a genome directory with an
  xxh3 of the three files gCompress writes, then 17 zstd-19 columns. **Catalogue version 5** adds the gene set
  directory; an archive without genes is written as version 3 or 4, so older builds read it.
- **`extract --files genome,gff,genes,proteins`** writes `<acc>_protein.gff`, `.fna` and `.faa`, GTDB's names and
  Prodigal's format byte for byte, apart from gene GC (computed from the gene) and the scores when not kept.
  `info`, `verify`, `subset`, `compact`, `list --columns genes` and SQL (`genes` column) know about genes; Python
  has `Archive.gene_file`.

On the 2,300-genome sample: 1.57 bytes per gene without scores, 6.59 with; the rebuilt files of every genome match
GTDB's apart from gene GC (27.2% of genes) and, without `--gene-scores`, the scores.

**R232.** The genes of every genome were added to `bench/m5/r232_reps.gcz` in place, without scores. Script
`bench/genes_coords/run_r232_genes_add.sh`; logs `bench/genes_coords/r232_genes_add.log` and `.time`.

    gcompress genes add -t 64 r232_reps.gcz prodigal r232_genes.tsv --refused r232_genes_refused.tsv

| | |
|---|---|
| Genomes with genes | 901,340 of 901,341 |
| Genes | 3,040,851,745 |
| Stored | 2.87 GB in 8,946 gene blobs: **0.95 bytes per gene** |
| Archive | 132.95 → 135.85 GB (+2.2%) |
| Wall time | 1 h 26 min 45 s (reading 901,340 gzipped GFF files from NFS, about 109 GB) |
| CPU time | 36.2 h; 25 threads busy on average |
| Peak memory (resident) | 80 GB |

Per gene the cost is 40% below the sample's: a pack's genomes are close relatives, so its blob's columns repeat,
while the sample's blobs held a few unrelated genomes each. The design's estimate was 5–6 GB.

The first run refused one genome, so it wrote nothing (log `r232_genes_add_run1.log`): GTDB's GFF for
GCA_934854595.1 is empty (0 bytes), though its gene and protein files hold 2,464 genes. It is listed in
`bench/genes_coords/r232_genes_excluded.txt` and has no genes. Every other genome passed every check: each GFF
matches the genome as stored and states its translation table.

`verify -t 64` passed (log `bench/genes_coords/r232_genes_verify.log`): the 8,946 gene blobs match their checksums
and the directory, the 901,341 genomes their MD5s, and the gene files rebuilt for 901,340 genomes their checksums.
It took 1 h 6 min with 70 GB peak memory, against 12 min 40 s without genes (§22): rebuilding and hashing the
three files of every genome is 5.35 TB of text. `verify --quick` checks the gene blobs' checksums only.

Queries on the R232 archive:

| | Time | Peak memory |
|---|---|---|
| One genome's proteins, `extract --genome GCF_000005845.2 --files proteins -c` (4,319 proteins) | 1.2 s | 0.5 GB |
| A genus's proteins, `extract --taxon g__Escherichia --files proteins -O`, 64 threads (37,464 files, 76 GB) | 171 s | 129 GB (20 GB since §25, E17) |

The E. coli K-12 file is GTDB's byte for byte once `gc_cont` is set aside.

An archive with genes has catalogue version 5, which builds from before this change refuse. `truncate -s
132946716940 r232_reps.gcz` returns the archive to its state before the add, since `genes add` only appends.

**Other gene callers** (GENES.md §5.5, §12 and §13). `genes add --profile` chooses how a set's GFF files are read,
when the set is created:

- `prodigal`: Prodigal's files, and Pyrodigal's and Prodigal-gv's, whose few differences are per-genome flags (gene
  blob version 3 when a genome uses one; 1.93 bytes per gene on 15 genomes). A fifth flag marks a genome stored with
  CRLF line ends, whose `seqhdr`s keep the `\r` (gene blob version 5, only when a genome uses it).
- `ncbi`: NCBI's and PGAP's files. Any GFF3 is stored line by line in columns and comes back exactly; the gene and
  protein FASTA are rebuilt by NCBI's rules (gene blob version 2; 13.8 bytes per gene for PGAP, 26.1 for NCBI).
- `gff`: any other caller's (Bakta, Prokka, FragGeneScan, Balrog, converted Glimmer3, MetaGeneAnnotator and
  GeneMarkS-2), with the gene and protein FASTA in the caller's own form, a `##FASTA` section checked against and
  rebuilt from the genome, and FragGeneScan's frame in column 8 (gene blob version 4; 1.9–14 bytes per gene).
  Files are named `<acc>.gff`, `.ffn` and `.faa`.

## 25. Third review applied (2026-12-22)

The third review ([REVIEW.md](REVIEW.md) §10) came with tested patches. All of them are in the code; the container
format is the same, and binaries from before and after read each other's archives. What each fixes is in REVIEW.md;
this section has what changed on the way in and what was measured with all of them together.

**Changed from the prototypes.**

- *gzip (E14).* The encoder writes literals with a Huffman code per 128 kB block and matches only for runs of one
  byte. Repeated headers are then not shortened, which the review had not tested: over 197 genomes of R232, the 80
  with the most contigs among them, files were 2–12% smaller than zlib's level 6 where headers are under 2% of the
  FASTA, even at 2–3%, and up to 21% larger beyond. Genomes over 2% go to zlib at the level asked for.
- *Replacing an archive (B51).* The output is opened for its lock only if it is a regular file (a named pipe would
  have waited for a reader), and the path is checked again once locked.
- *`list` with missing accessions (U18)* prints nothing, rather than a header row, when none was found.

**Measured** (before is commit 9e6d736; 12 threads, warm page cache):

| | Before | After |
|---|---|---|
| Build, 298 genomes of pooled packs | 38.6 s, 203 CPU-s | 32.3 s, 174 CPU-s |
| `extract --all --tar --gzip 6`, the same | 10.8 s, 378 MB | 4.8 s, 365 MB (3.9 s without gzip) |
| Proteins of 2,903 Helicobacter, `--null` | 10.4 s, 41 CPU-s | 8.5 s, 34 CPU-s |
| `verify` of the same, with genes | 12.3 s, 45 CPU-s | 10.6 s, 40 CPU-s |
| `table add` of 1,000 rows, R232's catalogue, 9 threads | 6.2 s, 30 CPU-s | 2.2 s, 2 CPU-s |

**Checked.**

- The rebuilt pooled packs hold the same files as before, and each binary verifies the other's archive. The
  Helicobacter gene files (8,709) are the same bytes from both.
- The GFF files of eight gene callers for 15 genomes are stored, or refused, for the same genomes as before.
- Each bug has a test that fails on 9e6d736, except B51 and B54 (`tests/locks.rs`, which needs the new library
  calls) and B64 and B70 (unit and fuzz tests); B68 is in the Python module's test. All tests pass, clippy is clean,
  and the fuzz tests pass with overflow checks.
- `verify -t 64` of the R232 archive with genes passed: the MD5s of 901,341 genomes, and the gene files of 901,340
  rebuilt and matching their checksums, in 16 min 58 s with 85 GB peak (`bench/review/review3/r232_verify.log`). §24's
  1 h 6 min was with the code before the second review's E5 as well, so the two do not measure this review alone.

**The bugs that had no patch** (the rest of B50, B60, B69 and the smaller ones of REVIEW.md §10.1) were fixed after
that verify. No format changes, and the archive's files come out the same: 1,800 gene files of 600 random genomes of
R232 are identical, and extracting 400 Salmonella takes the same time.

- *Booleans (B60)* are refused, not translated. SQLite passes a virtual table only the simplest comparisons, so a
  translation would work in `WHERE rep = 't'` and not inside an `OR` or a `CASE`. The query's own words are checked
  instead (`compared_with_text` in `sql.rs`), before any column is decoded.
- *Gene bases (B69)* are capped at 16 times the genome's. Genes cover a genome about once, and the check is made
  before any sequence is copied.
- *Another genome's FASTA* is told by comparing sequences position by position. Counting every difference named
  three good genomes, whose proteins differed only by their final `*`, and comparing the differing stretch named two
  that Prodigal-gv translated with another code.

**Damaged archives (U15).** `par_for_each_or` is `par_for_each` with a function that is told of each pack or genome
that cannot be read, and decides whether the work goes on; `par_for_each` stops at the first, as before. An error of
the caller's own function, such as a full disk, always stops it. When a reference pack is lost, the packs that need it
are read all the same, so damage of their own is named too.

- 60 random genomes of R232 with their genes (51 packs, 516 MB), with a byte changed in five places: `verify` and
  `verify --quick` both name the four packs and the gene blob, and list the same genomes. `extract --keep-going`
  writes 111 of the 120 genome and protein files, all identical to those of the intact archive. Before, `verify` named
  one of the five.
- On the intact archive, `verify` and `extract` take the same time as before.

**Empty taxonomy fields (U16)** change nothing. A dry run on R232 with an empty column for its 2,903 Helicobacter
reclassified them all before, and now none.

**Memory for genes (E17, E18).** `Each` tells `par_for_each_or` what its work is like: slow per genome, how much it
keeps until a pack is done, and how much it needs while it works on a genome.

- *Fewer packs at once.* For slow work, 4 packs and one more for every ten threads are open, not one per thread.
- *No thread waits for a pack.* A pack is decoded by one task, which puts its genomes in a queue and ends; the last
  genome frees it. With a parallel loop over the genomes, a thread waiting at the end of the loop took up the next
  pack, and its own stayed in memory and in the budget until that was done: the genus below took 65 s with 10 or 20
  packs open. A pack's genes are also loaded before its genomes are queued; otherwise all threads waited for the first.
- *Genes are packed as soon as they are checked.* `genes add` held each genome of a pack as parsed lines, about 20 MB
  for *E. coli*. It now holds its columns, compressed, and joins them when the pack is complete. The blobs are the same
  bytes.
- *Columns of a blob are compressed side by side*, which was one thread's work.
- *All of it is in the budget:* the genes held, the genomes being checked (about 25 times their FASTA size for the
  `ncbi` and `gff` profiles) and the columns being compressed (100 MB each).

| R232 | Before | After |
|---|---|---|
| Proteins of *Escherichia* (37,464 genomes), 64 threads, `--null` | 50 s, 129 GB | 52–54 s, 18–22 GB |
| `verify` of 1,831 genomes with genes, 32 threads | 16–17 s, 49–55 GB | 17–19 s, 13–15 GB |
| the same with `--max-memory 8G` | 30–38 s, 5.8 GB | 22–27 s, 7.7 GB |
| `genes add --profile ncbi`, 120 *E. coli* of one pack, 24 threads | 56–58 s, 4.2 GB | 8–9 s, 4.3 GB |
| the same with `--max-memory 1500M` | 57 s, 4.2 GB | 26 s, 1.8 GB |
| the same on 1 thread | 92 s, 2.7 GB | 88 s, 1.3 GB |
| `genes add` (Prodigal), 305 genomes in 32 packs, 32 threads | 10 s, 46 GB | 11 s, 12 GB |

**All of R232, and the allocator.** `verify -t 64` with genes (the MD5s of 901,341 genomes, the gene files of 901,340):

| | Time | Peak memory | User, system CPU | Thread switches |
|---|---|---|---|---|
| Before E17 (`r232_verify.log`) | 16 min 58 s | 85 GB | 35,500 s, 4,500 s | not recorded |
| E17 as first committed (`r232_verify_e17.log`) | 29 min 11 s | 32 GB | 37,700 s, 42,300 s | 411 million |
| E17 with the fix below (`r232_verify_fixed.log`) | 14 min 31 s | 30 GB | 34,400 s, 2,800 s | 8 million |

E17 first made this much slower, which the samples in the table above, mostly *E. coli*, did not show. In stacks taken
while it ran, most threads were in the lock of glibc's allocator. To rebuild a gene on the minus strand, its possible
start codons were listed in a new `Vec`, which grew with `realloc`; R232 has 3 billion genes. `realloc` locks the
arena that a block came from, whichever thread has the block. Since E17 a pack's memory is freed by another thread
than the one that allocated it, so each thread's cache of small blocks filled with blocks of other threads' arenas,
and the threads waited for each other.

- The list of start codons, and the buffers for a gene's bases, header and protein, are now used again for every gene.
- Each thread keeps its own buffers for FASTA. They were taken from a common pool, with the same effect.
- Gene files and contigs get their full size at the start, and do not grow.

On every 24th pack of R232 (139 GB of FASTA) this takes 37–38 s and 20 GB, against 46 s and 56 GB with the scheduling
from before E17; on its first 260 packs, 41–43 s and 20 GB against 49 s and 79 GB. More open packs than 4 + threads/10 did
not help: 16 and 24 at 64 threads took as long, with 28 and 38–47 GB.

A full `genes add` of R232 was not run again.

**Catalogue version 6 (U17)** adds a last section with a bit per genome, set for species representatives. It is
written only when a genome is marked, so other archives stay readable by older builds. The column is called
`species_representative` so that it does not rename a `representative` column of a table.

**File names, not paths (U20).** An archive keeps the names of its order file and genes table without their
directories. `info` and `stats` cut the paths that older archives hold, but the bytes stay in those files, also after
`subset` and `compact`.

## 26. A release update at full size: R226 to R232 (2026-12-23)

An archive of R226 was built and brought to R232 with `append`, as a user would at a new GTDB release. Script
`bench/r226_update/run.sh` (its output, in `out/`, is not in the repository); 64 threads, commit 2cd5f3a, one run of
each step, on a shared machine. Of R226's 732,475 genomes 725,524 are in R232, 95,477 of them with another taxonomy;
6,951 were withdrawn and 175,817 are new.

| Step | Time | CPU time | Peak memory | Archive |
|---|---|---|---|---|
| `order` of R226 | 22 min 27 s | 2.9 h | 3.1 GB | |
| `build` of R226, representatives first | 1 h 1 min 10 s | 43.4 h | 206 GB | 97.40 GB |
| `table add`, R226 metadata | 22 s | 86 s | 3.3 GB | 97.51 GB |
| `append --dry-run` | 9 min 14 s | 57 s | 0.9 GB | |
| **`append --prune --verify`**, with the R232 metadata | **1 h 1 min 15 s** | 39.0 h | 206 GB | **133.34 GB** |
| `verify` | 23 min 52 s | 11.3 h | 100 GB | |
| `extract --all --null` | 22 min 11 s | 10.8 h | 87 GB | |
| `compact` | 4 min 6 s | 288 s | 2.8 GB | 133.20 GB |

**Contents.** Every genome passes `verify`. Accessions, taxonomy and representatives are the same as in the archive of
R232 built afresh (§22), and `compact` changes none of them. The MD5s of 6,318 kept genomes (0.87%) differ from the fresh
archive's, because NCBI changed those files without a new accession version and `append` keeps the FASTA it has. All
6,318 were extracted from both archives and compared: the header lines differ in all, nine also have their contigs in
another order, and the sequence of every contig is the same.

**Size.** The fresh archive is 132.95 GB, and the metadata table takes 0.11 GB. Leaving the table out, the updated archive
is 0.21% larger, and 0.11% after `compact`. About 1.16 GB of it belongs to withdrawn genomes in packs that hold others,
which only a rebuild reclaims.

**Reading after an update** was much slower than from a fresh archive, and most of that is fixed (REVIEW P3). 64 threads
unless noted; `--null` throughout:

| | Updated, commit 2cd5f3a | Updated, with P3 | Fresh R232, with P3 |
|---|---|---|---|
| `extract --all` | 22 min 11 s, 87 GB | 10 min 38 s, 42 GB | 8 min 26 s, 41 GB |
| its CPU time: user, system | 19,600 s, 19,300 s | 20,300 s, 3,800 s | 19,100 s, 2,400 s |
| `extract --taxon c__Bacilli` (2 runs) | 135–137 s, 133–148 GB | 59 s, 56–57 GB | 51–54 s, 47–52 GB (before the last change) |
| its page faults | 204–207 million | 70–71 million (before the last change) | 68–71 million |
| one genome new in R232, 4 threads (median of 15) | 2.03–2.19 s | 2.05 s (before the last change) | 1.10 s |

The two full runs with P3 followed each other while other programs used 27 and 35 cores; without them the fresh archive takes
7 min 51 s to 8 min 6 s. Other full runs of the updated archive with P3 took 10 min 45 s to 12 min 43 s, the slower ones
with other jobs on the machine. `verify` of it passes (901,341 genomes, 11 min 39 s and 12 min 49 s, against 23 min 52 s).

The update added 6,796 packs with a reference pack. Each copied its reference's symbols into a new buffer, 387 MB on average
and 2.6 TB together, after another copy when the reference pack itself was turned into symbols; the packs hold only 674 GB.
Half of the CPU time went to the kernel, for the new memory. Now:

- A reference that is not needed afterwards is handed over (`Cow` in `GseqStream::sym_buf`): the pack is decoded in its
  buffer, which grows in place, and the reference's part is given back at once. The last pack that needs a reference
  takes it, the others still copy. Of the 6,506 references here, 6,283 are needed by one pack only.
- `DecodedPack::into_symbols` turns a decoded pack into symbols in its own memory.
- `split_in_place` converts 64 uppercase ACGT at a time instead of one residue. That takes 23% off the CPU time of decoding
  Bacilli, and 15% off that of every eighth group of packs.

Archives are written as before: the packs of a build and of an append are identical byte for byte. What remains is decoding: a
new genome needs its reference pack decoded first, and a rebuild avoids that.

## 27. Match choice by the real cost of a literal (2026-12-23)

The encoder weighs each candidate match against coding its bases as literals. It priced a literal at 2 bits everywhere, but
the literal model predicts most bases from the most recent alignment, and a well-predicted base costs a small fraction of a
bit. Matches on other alignments therefore looked better than they were, and the encoder changed alignment too often. A
literal is now priced by how many of the last 16 bases the alignment predicted (`LITERAL_COST` in `gseq/matcher.rs`): from 2
bits at three or fewer down to 1/16 bit at all 16. A match that goes on along the same alignment is still priced at 2 bits per base.
The idea came from an outside review (its item C2). **The format is unchanged**: earlier builds read the new archives.

Ten sets of prices were compared on 15 packs of R232. The chosen one has the best mean for both kinds of pack:

| Prices, by hits among the last 16 | Pooled packs (10), mean | Species packs (5), mean |
|---|---|---|
| close to the model's own cost (0.25 bits at 16 hits) | −0.75% | −2.91% |
| lower from 8 hits on (0.125 bits at 16) | −0.83% | −3.85% |
| **the same, 1/16 bit at 16 hits** | **−0.85%** | **−4.22%** |
| lower still from 3 hits on (0.125 bits at 15 and 16) | −0.77% | −3.60% |
| the same prices for the current alignment's matches too | −0.27% | −3.95% |

Shorter matches mean more positions to search, and the 16 positions after a match were looked up without prefetching. Their
buckets are now asked for when the match is chosen, and the sequence at the first eight positions' candidates once the match is
indexed. The output is the same. Seconds to encode one pack, median of five runs, the variants rotated over fixed cores:

| Pack | Before | New prices | New prices, prefetching |
|---|---|---|---|
| 300 *Helicobacter pylori_C* genomes | 14.3 | 25.7 | 21.1 |
| 55 genomes, pooled | 23.9 | 25.1 | 23.3 |
| 89 *Aquipseudomonas chlororaphis* genomes | 11.0 | 13.2 | 12.6 |

Searching only some positions where the alignment does well was tried as well: it is faster, but gives
back up to 10 points on species packs, some of which then end up larger than before.

Whole archives, 64 threads, other programs running:

| | Before | Now |
|---|---|---|
| Every 45th pack of R232 (19,001 genomes) | 2,934.3 MB | 2,894.2 MB (−1.37%) |
| – its 156 pooled packs | 2,691.6 MB | 2,662.6 MB (−1.08%) |
| – its 38 species packs | 242.2 MB | 231.1 MB (−4.58%) |
| – build | 5,027 CPU-seconds | 4,897 CPU-seconds |
| – extract, no output (3 runs) | 9.3–9.8 s | 8.7–9.2 s |
| Campylobacterales (14,392 genomes) | 728.1 MB | 682.2 MB (−6.30%) |
| – build (2 runs) | 51–54 s, 1,170 CPU-seconds | 73–84 s, 1,280 CPU-seconds |
| Append of 1,500 genomes to 3,000 | 14.60 MB added | 13.45 MB added (−7.9%) |

No pack of the sample grew. By these shares R232 would become about 1.8 GB smaller (132.9 to 131.1 GB); it has not been rebuilt.
A build whose longest pack is a large, varied species takes longer, as the Campylobacterales do: the packs of *H. pylori_C* and
*H. pylori* (1.2 and 1.0 Gbp, each encoded on one thread) shrink by a quarter. The sample verifies with the new build and with the one before, and so does
the append; an archive with anchors verifies with the new build.

## 28. Holding a match back for one that reaches farther (2026-12-23)

The encoder took the best match at the first position that had one. The index holds only every 8th position of what was
coded before, so an alignment is found where one of its indexed k-mers turns up, and the first match found is often not the
longest. A match is now held back while up to 8 more positions (`step` in `MatchParams`) are searched, and gives way to one that
reaches farther. A match that goes on along the current alignment is taken at once. This is the second half of the outside
review's item C2. **The format is unchanged**: the build before this one verifies the new archives.

Variants, against §27. The rows down to the one marked "group of 8" were measured on 7 packs of R232 (4 of one species, 3
pooled), that row and those below it on 8 (4 and 4; five packs are in both groups):

| Variant | Size, mean | Encoding time |
|---|---|---|
| hold only matches under 64 bases, 1 or 8 positions | 0 to −0.3% per pack | about the same |
| replace if the bits saved are more, at the price of the literals between, 8 positions | −2.05% | x1.27 |
| the same, 4 positions | −1.67% | x1.10 |
| replace if it reaches farther or saves more | −1.80% | x1.38 |
| **replace if it reaches farther**, 8 positions | **−2.84%** | x1.22 |
| the same, 6 positions | −2.66% | x1.12 |
| *group of 8:* farther, 8 positions | −2.08% | x1.24 |
| farther, 12, 16 or 24 positions | −2.06%, −1.47%, −1.06% | x1.34 to x1.66 |
| farther by more than 8, 16 or 32 bases | −2.02%, −1.95%, −1.84% | x1.2 |
| **farther, but take what goes on along the current alignment at once** (chosen) | −1.77% | **x1.01** |

The chosen rule gives up a seventh of the gain for nearly all of the time.

Whole archives, 64 threads, other programs running (sizes against §27):

| | Before | Now |
|---|---|---|
| Every 45th pack of R232 (20,451 genomes) | 2,990.8 MB | 2,975.2 MB (−0.52%) |
| – its 162 pooled packs | 2,737.0 MB | 2,730.6 MB (−0.24%) |
| – its 42 species packs | 253.2 MB | 244.1 MB (−3.61%) |
| – build (3 runs each) | 4,853–5,286 CPU-seconds | 5,397–5,643 CPU-seconds |
| – extract, no output (3 runs each) | 8.2–9.9 s | 8.4–9.1 s |
| Campylobacterales (14,392 genomes) | 682.2 MB | 671.5 MB (−1.57%) |
| – build (2 runs each) | 74–75 s, 1,220 CPU-seconds | 88–94 s, 1,330 CPU-seconds |
| Append of 1,500 genomes to 3,000 | 48.7 MB added | 47.3 MB added (−2.8%) |

No pack of the sample grew. By these shares R232 would become about 0.7 GB smaller, on top of the 1.8 GB of §27; it has not
been rebuilt.

**A bug in reading archives with anchors** came up in these checks. The first genome after the anchors follows them directly,
and a reverse-complement copy may run from one into the other. The scope check that §27's build added to the decoder (B4 in
[REVIEW.md](REVIEW.md) §12.1) refused such copies, so that build could not read some packs of `--anchors` archives, its own
or older ones, and reported them as damaged. The archives themselves are sound, and are read again
(`Scope::rc_cap`; test `copies_across_the_end_of_the_anchors`). Archives without anchors, the default, were not affected. With
anchors, holding matches back saves 0.01% to 0.15%.

## 29. Second outside review applied (2026-12-23)

The findings and what became of them are in [REVIEW.md](REVIEW.md) §13. What they changed here:

**`build --genes` in one step.** The genes used to be added to the finished archive, after `--force` had replaced the old one.
They now go into the temporary file, where they and the final catalogue take the place of the catalogue written with the
genomes, and the file is renamed after that. A new archive with genes therefore has no unused bytes (300 genomes of R232 with
870,297 Prodigal genes: 9,419 before, 0 now; the extracted files are the same). If the genes are refused, the first catalogue
is written back and the file is kept as `NAME.without-genes.gcz`.

**Shared reference symbols** (`gseq::Reference`). Packs with the same reference pack are decoded at the same time, each behind
its own copy of the reference's symbols. The shared symbols were held until the last of them was done; now each pack lets go
once it has copied them, and the last one takes them over. The estimate for `--max-memory` counts every copy.

**Partial decoding of a pack with a reference** reserves and zeroes memory for what is decoded, not for the whole pack. The decoder
cuts a copy or a run of literals at the end of the wanted part.

R226 updated to R232 (`update.gcz`), 8 threads:

| | Before | Now |
|---|---|---|
| First genome of a pack with a reference (1.1 GB of FASTA), 3 runs each | 2.34–2.39 s, 2.9 GB | 2.20–2.25 s, 1.8 GB |
| Nine packs with one reference, 2 runs each | 6.5 s, 3.05–3.07 GB | 6.4–6.6 s, 2.87–3.01 GB |

**Format.** Two additions, neither of which changes how existing archives are read. Builds before this one refuse them:

- Bit 2 of `trailer_how` in a gene blob: the `##FASTA` section has each sequence on one line, longer than 255 letters.
- The section of representatives (catalogue version 6) may have no bit set. `subset` writes it so when the source marks
  representatives and none is selected; the archive then says "none of these" rather than nothing.

**Limits.** The sections of a catalogue may take 4 GiB together when decompressed (R232's take 46 MB); before, each could take
2 GiB, however many there were.

## 30. Fourth review applied (2026-12-24)

The findings are in [REVIEW.md](REVIEW.md) §14. What they changed here:

**A merge and the columns of each file.** `table add --merge` reads its files into one table, in which a row has an empty
cell for a column that only another file has. The merge took that for a value. The table now records the columns of each
file, and a row's value in a column its file lacks is the stored one.

**A merge and the type of a stored column.** A column keeps the type it is stored with. Text stays text. Numbers stay numbers:
integers become real with a number that is none, and a warning names a spelling that a number does not keep. A boolean, a date
or a number column that gets a value of another kind is refused, with the file and line of the value, and `--types COLUMN=text`
is the way to make it text. Before, the column became text without a word, and a filter such as `is_rep = 1` found nothing.

**The memory budget inside a reference group.** Packs that share a reference pack are one item of the budget, because the
reference is decoded once for all of them. A group larger than the budget ran alone, as any item does, and then decoded all its
packs at once. Such a group still runs alone, and each of its packs now waits for its own share of the budget: its sequence, its
bytes and its copy of the reference's symbols. R226 updated to R232 (`update.gcz`), nine packs on one reference, 8 threads:

| `--max-memory` | Before | Now |
|---|---|---|
| 1 GB | 6.7 s, 2.85 GB | 22.5 s, 0.98 GB |
| none | 6.7 s, 2.89 GB | 6.8 s, 2.92 GB |

A group within the budget is decoded as before.

**Matches in a pack with anchors.** Since §27 a match is worth what the literals in its place would cost, and literals that
the current alignment predicts well cost little. That price was chosen on packs in which a genome may copy from every genome
before it. With `--anchors N` it may copy from N genomes only, and a match that moves to the anchor that fits better was then
often passed over. In a pack with anchors every match is now priced in full, 2 bits a base, as before §27; matches are still
held back (§28). 20 species of R232, 120 genomes each, sizes against the build before §27 (ffd37fd):

| Anchors | §27 and §28 | Full price with anchors | Largest gain and loss before | Now |
|---|---|---|---|---|
| 1 | −0.09% | −0.24% | −1.2% to +0.2% | −1.5% to −0.1% |
| 3 | −0.37% | −1.57% | −3.7% to +4.5% | −3.9% to −0.4% |
| 8 | −1.57% | −2.75% | −7.0% to +2.2% | −8.0% to −0.8% |

The loss was that of *Helicobacter pylori*, whose genomes differ most from one another: 4.5% larger with 3 anchors, now 2.3%
smaller. Clonal species (*M. tuberculosis*, *B. pertussis*) are the same either way. Other prices are worse: 1.75 bits a base
by 0.06%, 2.5 bits by 0.6%, 3 bits by 1.1%, and every table between the one of §27 and the full price lies between the two.
Building and extracting take the same time, and a pack without anchors has the same bytes as before.

**Genes checked before the build.** `build --genes` and `append --genes` check that no genome is listed twice, in any
spelling, and read the genes of the first genome with the profile, before a genome is encoded and in `--dry-run`. The wrong
profile fails for every genome, so for the first; it used to be found once all genomes were encoded.
`archive::check_build_genes` does the same for `build_archive`.

**Format.** Two additions; existing archives are read as before:

- Bit 3 of `trailer_how` in a gene blob: the last line of the `##FASTA` section has no newline. Builds before this one refuse
  a blob that has it.
- The gene step of `build --genes` is recorded in the parameters as `genes build SET`, not `genes add SET`: it leaves no
  earlier catalogue in the file, and `info` no longer counts it as a change that did.

## 31. Not tied to GTDB (2026-12-24)

gCompress was developed on the GTDB and had taken on some of its habits. A survey found them in five places:
accessions, ranks, the name of the representatives' column, the placement of appended genomes, and wording. The archive
format had none, and needed no change.

**Accessions are kept as given.** `normalize_accession` used to cut a leading `RS_` or `GB_`, the prefixes GTDB writes
in its taxonomy, metadata and tree files, wherever an accession was read: the genome table, lists, tables, genes
tables, tree leaves and the library's lookups. A genome named `RS_7` or `GB_sample1` by its owner was therefore stored
as `7` or `sample1`. It now only trims spaces. The other choice considered was to cut the prefix only before `GCA_` or
`GCF_`; it was not taken, since a rule about one project's names is what this section removes, and a user who gives
consistent files loses nothing. What is kept is a hint and never a change of data: where an accession is not found and
would be without its prefix, the message says so (`--genome`, `--list`, `--order`, `--representatives`, tables, genes
tables and trees), and a table's rows left out for that reason are counted apart. Archives already built are read as
before; only lookups written with a prefix no longer find their genome.

**Ranks.** The columns `domain` to `species` and `taxa -r` knew the seven prefixes `d__` to `s__`. Three ways to serve
other lineages were weighed: columns `rank1` to `rankN` by position, guessing ranks from prefixes, and letting the
archive name its ranks. The last was chosen: `build --ranks NAME,NAME,...` (and `append --ranks`) names the ranks by
their place in the lineage, and each is a column of the genome table and a rank for `taxa -r`; a prefix on a name is
taken off the value. Without it nothing changes: lineages written with GTDB's prefixes have their seven columns, by
prefix and not by place, so a lineage that skips a rank still fills the right columns. `taxa` lists the last name of
each lineage unless told a rank (the species, for GTDB), and `-r` also takes any prefix the archive's lineages are
written with and a place counted from 1. `info` counts the names per rank under whatever the ranks are called, and the
genomes without a taxonomy.

**Where the names live.** The rank names and the name of the representatives' column are two keys of the catalogue's
free-form metadata, `ranks` and `representative_column` ([FORMAT.md](FORMAT.md)). No catalogue version was needed, an
older build reads such an archive and shows the keys as metadata, and `subset` and `compact` carry them along. The
names are checked when they are set: letters, digits and `_`, no two alike, and none that of another catalogue
column. A value that fails the check, written by hand with an older build, counts as not given.

**Representatives.** Which genomes are representatives was always the user's to say; only the column was called
`species_representative`. It is `representative` now, `--representative-column` names it otherwise, and a query that
still uses the old name is told the new one.

**Names that a table shares.** `genomes`, the view behind `--where`, `list --columns` and SQL, holds the catalogue's
columns and every table's side by side, so a table's `genus` is `own_genus` there: the plain name has to mean the same
in every archive. That rule is older than this section, but it was silent, and `representative` is a likelier name in
a user's table than `species_representative` was. A table's column of that name used to answer `--where
representative`; now the catalogue's does, and finds nothing where no genome is marked. Refusing such a table was
considered and not chosen, since any table with a `genus` or `taxonomy` column would then need an option to load.
Instead every command that gives a column another name says so: `table add`, `build --table`, `append --table`, and also
`append --ranks` and `genes add` when a new column of the archive takes the name of one stored earlier. A query that
finds nothing after reading the archive's column names the table's, and a plain name that two tables share, which is
no column at all, is answered with the names of both.

**Appended genomes.** `append` looked for the pack of a new genome's species, then its genus, then its family, by
searching the lineage for `;s__` and `;g__`. It now takes the whole lineage, then the lineage without its last name,
then without its last two, which is the same thing for GTDB and works for any lineage. The first name alone (a domain
or kingdom) is never used: it is too wide to say where a genome belongs.

**Genomes without a taxonomy** have always been stored, in one group, in the order of their accessions. Measured on
3,000 random R232 genomes of 1,978 species (10.8 GB of FASTA; 24 threads to build, 4 to read one genome, mean of 12):

| Genome table | Packs | Archive | Build | One genome | All genomes, 32 threads |
|---|---|---|---|---|---|
| GTDB taxonomy | default | 1,332 MB | 76 s | 0.9 s | 6.1 s |
| no taxonomy | default (2 Gbp) | 1,544 MB (+16%) | 602 s | 10.3 s | 24.9 s |
| no taxonomy, `order` | default (2 Gbp) | 1,372 MB (+3%) | 564 s | 8.2 s | 24.7 s |
| no taxonomy | 250 Mbp | 1,852 MB (+39%) | 109 s | 1.5 s | 7.1 s |
| no taxonomy, `order` | 250 Mbp | 1,415 MB (+6%) | 112 s | 1.8 s | 6.6 s |

`order` took 23 s (19 s of it reading the genomes) and 0.5 GB for the 3,000 genomes, and 83 s (78 s reading) and 0.6 GB for 12,000 random genomes in one group, on 32 threads:
the time is that of reading the files. So an order made
from the genomes themselves stands in for a taxonomy at a cost of 3 to 6% in size. The pack size matters more than it
does with a taxonomy: one group of mixed genomes is cut into six packs of 2 Gbp, each built on one thread and read from
its start, where the same genomes by taxonomy make many small packs. `build` therefore says so when no genome has a
taxonomy and no order is given, and the documentation recommends `order` with `--max-pack-bases 250000000`. Choosing a
smaller pack size by itself for such input was left out: it would change what an unchanged command line builds.

**Options of `order`.** `--min-species` and `--min-species-bases` are `--min-group` and `--min-group-bases`: `order`
works on the genomes that share a taxonomy, which is a species only where lineages end with one. The old names were
removed, not kept as aliases: no version has been released, so nothing depends on them yet.

**Left as it is.** Gene files keep the names GTDB gives them (`<acc>_protein.gff`, `.fna`, `.faa`); the profile decides
the names, and other profiles have their own. The suggestions for a misspelt taxon still know GTDB's suffixes (`_A`),
which costs other collections nothing.

**Checks.** A test builds an archive from names such as `RS_7`, `GB_sample-1` and `mouse.gut.bin.12` with lineages
without prefixes, with other prefixes and with none, and goes through `list`, `extract`, `taxa`, `info`, SQL, `--ranks`,
`--representative-column`, `append`, tables, trees and the hints. On `r232_reps.gcz`, `list --long`, `taxa` at each of
the seven ranks, and a set of `--where` and SQL queries print what they printed before, byte for byte; `info` and the
schema differ only in the wording of the representatives and in the column's name.

## 32. FracMinHash sketches in `order` (2026-12-24)

`order` sketched each genome as the 1,000 smallest hashes of its 21-mers (§13.1). It now keeps every hash up to a cutoff
that is the same for all genomes compared: a FracMinHash sketch (Irber *et al.* 2022), one in 1,000 of the k-mers by
default (`--scaled`). The estimate then has no size to choose that suits only one genome length, two sketches are compared
by plain set operations, and a finer sketch holds every coarser one, so that a cutoff can be chosen for each group.

**Small genomes.** At one in 1,000 the smallest genome of R232 (142 kbp) would keep about 140 hashes, and a virus a handful.
A genome is therefore sketched at `min(scaled, bases / 1000)`, and a group is compared at the coarsest factor among its
genomes: that of its largest genome. In a group of very different sizes, the small genomes are still compared by few hashes.

**Hashing.** Without a size to keep, a hash is compared with the cutoff and dropped, with no heap and no hash set. Eight parts
of a sequence are hashed side by side with AVX2 (skani does this with four): 11 ms for an *E. coli* genome instead of 22 ms,
to which reading and decompressing add 14 to 15 ms. Other processors run the plain loop, which finds the same hashes.

**Distances.** Hashes of one genome alone are shared by no pair and are left out. The rest are counted in one of two ways,
whichever touches less memory: relatives have few different hashes between them, and each genome is a set of bits (0.7 us a
pair for *E. coli*, 0.1 us for *M. tuberculosis*); among distant genomes each hash is in few of them, and an index from
hash to genomes is quicker, as in skani. Both run on all threads.

**Memory.** A sketch is about 5,000 hashes for *E. coli*, 40 KB. Groups are sketched and ordered in batches of about 2 GB of
sketches, or one group, instead of all being held.

| Archive, same groups and codec | 1,000 smallest hashes | FracMinHash 1/1,000 | FracMinHash 1/5,000 |
|---|---|---|---|
| 7,759 *E. coli*, one tree | 176.4 MB | 176.0 MB | 176.2 MB |
| 7,759 *E. coli*, split at 1,500 (default) | 184.6 MB | 187.0 MB | |
| 7,759 *M. tuberculosis*, one tree | 40.9 MB | 40.6 MB | 40.9 MB |
| 7,759 *M. tuberculosis*, split at 1,500 (default) | 41.40 MB | 41.38 MB | |
| 14,392 Campylobacterales, one tree per species, species by the GTDB tree | 669.0 MB | 668.9 MB | 669.2 MB |
| 7,811 Rhodobacterales, the same | 2,204.7 MB | 2,204.7 MB | 2,204.6 MB |

Containment (shared hashes over the smaller sketch) in place of Jaccard was not better throughout: 176.0 and 40.9 MB for the
two species, 668.8 and 2,204.8 MB for the two orders. What decides the size is the split at 1,500 genomes, not the sketch.

## 33. Representatives stay with their relatives (2026-12-24)

The planner sorted the representatives of each taxon ahead of its other genomes, then cut the taxon into packs. That was
meant for a species with one representative. Without a taxonomy the whole collection is one taxon, so all representatives
went into the first packs and their relatives into later ones. Now the order alone decides which pack a genome is in, and
representatives move to the front of that pack.

| No taxonomy, one FracMinHash tree over all genomes | Before | Now | Without `--representatives` |
|---|---|---|---|
| Campylobacterales, packs of 2 Gbp | 769.4 MB | 637.7 MB | 636.2 MB |
| Campylobacterales, packs of 250 Mbp | 832.1 MB | 703.5 MB | 702.3 MB |
| Rhodobacterales, packs of 2 Gbp | 2,637.2 MB | 2,118.6 MB | 2,115.4 MB |
| Rhodobacterales, packs of 250 Mbp | 2,754.4 MB | 2,235.9 MB | 2,233.6 MB |

With a taxonomy the two sets keep their size (668.9 and 2,204.7 MB). The archives verify.

## 34. Shared reference packs in `build` (2026-12-25)

Matches do not reach beyond a pack, so what the genomes of a species have in common is stored in every pack of that species.
One pack for a whole species would avoid that, but it is decoded by one thread from its start: with a test program without the
32-bit limit, 7,759 *E. coli* genomes in one pack took 81.9 MB instead of 176.0 MB, and one genome took 20 s to read on
average instead of 0.8 s. A reference pack (§4.5) gives most of that saving and leaves the other packs to be decoded in parallel.

`build --shared-reference [BASES]` (500 Mbp if no number is given) applies to each taxonomy larger than `--max-pack-bases`.
Genomes for the reference pack are taken out of the order; the rest is split as before, at most 4 Gbp less the reference. The
packs without a reference are encoded first. The others follow, and read their reference back from the file being written.
Nothing changes in the format, and `append` finds the shared reference as the home of new genomes without being told: 1,940
genomes added to 1,939 made 21 packs that all refer to it.

**Which genomes.** Three ways were compared, with the reference built by `build` and the rest added by `append`:

| 7,759 *E. coli*, 176.0 MB without | 50 genomes | 100 | 200 | 400 |
|---|---|---|---|---|
| evenly spaced in the order | 120.1 MB | 113.6 MB | 104.2 MB | 98.6 MB |
| each the farthest from those taken | | 109.3 MB | 100.3 MB | |
| covering the most shared k-mers | 111.0 MB | 102.9 MB | 95.4 MB | 89.4 MB |
| the same, k-mers taken once worth half | | 104.0 MB | 96.7 MB | |

`order::covering` does the third, greedily, on the sketches of `order`. It considers up to 10,000 genomes of a group, evenly
spaced in the order, which bounds the reading and holds 400 MB of sketches for a genome of 5 Mbp. Representatives are taken
first, and lead their pack: they need no other pack to be decoded. Genomes larger than the reference pack are left aside.

**Sizes and times**, 48 threads; one genome on 8 threads, the mean of 24:

| 7,759 *E. coli* | Archive | Build | Build memory | Read all | Memory | Read one |
|---|---|---|---|---|---|---|
| without | 176.0 MB | 71 s | 78 GB | 6.3 s | 35 GB | 0.8 s |
| 500 Mbp | 104.1 MB | 96 s | 97 GB | 10.3 s | 44 GB | 1.8 s |
| 1 Gbp | 96.1 MB | 132 s | 115 GB | 13.6 s | 47 GB | 2.4 s |
| 2 Gbp | 89.9 MB | 199 s | 151 GB | 17.3 s | 66 GB | 3.6 s |
| 500 Mbp, packs of 500 Mbp | 112.3 MB | | | 9.5 s | 40 GB | 1.3 s |
| 1 Gbp, packs of 1 Gbp | 98.3 MB | | | 14.0 s | 65 GB | 2.2 s |

| Other sets | Without | 500 Mbp | 1 Gbp |
|---|---|---|---|
| 484 *E. coli*, two packs | 19.5 MB | 16.1 MB | 15.8 MB |
| 969 *E. coli*, three packs | 31.6 MB | 23.8 MB | 23.0 MB |
| 1,939 *E. coli* | 58.1 MB | 38.2 MB | |
| 36,408 *E. coli* | 629.8 MB | 339.9 MB | 312.7 MB |
| 7,759 *M. tuberculosis* | 40.6 MB | 23.1 MB | |
| 14,392 Campylobacterales with taxonomy | 668.9 MB | 665.1 MB | |

It gains from the second pack on, so there is no other threshold. It is off by default: in R232 the 105 species with two packs or
more take 4.9 GB of 135.9 GB, so little is gained there, reading their genomes takes twice as long, and a damaged reference
pack loses a whole group instead of one pack.

## 35. One tree per species, a backbone for the largest, and species ordered level by level (2026-12-25)

`order` divided species of more than 1,500 genomes around pairs of distant genomes before it made trees, and left the order of
species to a tree given with `--tree`, or else to the alphabet. Tests of other ways gave three changes.

**One tree up to 50,000 genomes** (`--leaf-max`, 1,500 before), cut into packs along its leaves. No order tried was clearly better:

| Archive | 7,759 *E. coli* | 7,759 *M. tuberculosis* | 36,408 *E. coli* |
|---|---|---|---|
| one average-linkage tree | 176.0 MB | 40.6 MB | 629.8 MB |
| PhyloPack (neighbour joining) | 175.9 MB | 40.1 MB | |
| divided at 1,500 genomes | 187.0 MB | 41.4 MB | |
| packs filled outwards from a representative | 192.5 MB | 41.0 MB | |
| order of the accessions | 273.4 MB | 43.3 MB | |

**A backbone above that.** The backbone is `leaf_max` genomes, each the farthest from those taken before it. It gets a tree. Every
other genome goes to the nearest of the backbone, and the genomes around each are ordered in the same way, at most eight levels
deep: the genomes most different from each other leave uneven groups (5,644 of 7,759 *M. tuberculosis* around one of 129), which
are divided again. Each group is turned so that its nearer end follows the one before. With a random backbone the archives were 1 to 3% larger.

| Backbone, as `order` makes it | 7,759 *E. coli* | 7,759 *M. tuberculosis* | 36,408 *E. coli* |
|---|---|---|---|
| all: one tree | 176.0 MB | 40.6 MB | 629.8 MB |
| 1 in 15 | | 40.7 MB | 631.4 MB |
| 1 in 60 | 176.8 MB | 40.8 MB | 639.5 MB |

A group above the limit: the 139,599 Enterobacteriaceae of R232 (712 Gbp), given without taxonomy, so that `order` sees one group.

| Backbone | Archive | Ordering, 80 threads | Memory |
|---|---|---|---|
| all: one tree | 3,118.3 MB | 428 s | 87.5 GB |
| **50,000, the default** | 3,128.5 MB (+0.3%) | 618 s | 20.8 GB |
| 10,000 | 3,134.0 MB (+0.5%) | 144 s | 20.6 GB |

The backbone saves memory, not time: choosing 50,000 genomes compares each with all others, which took 553 s of the 618. A backbone of 10,000
is four times as fast for 0.2% more, so `--leaf-max 10000` is the way to order a million genomes sooner. These genomes are of
many species; one species of this size has not been tested.

With `--shared-reference` the order matters less: 339.9 MB for one tree of the 36,408, 339.8 MB for a backbone of the most different
1 in 15 (made by the prototype), and 348.0 MB for a random one of 1 in 60.

A backbone has to hold the species of a mixed group. Without taxonomy, in packs of 250 Mbp, 1 genome in 5 gives 702.7 MB for the
Campylobacterales (702.3 MB with one tree) and 2,263 MB for the Rhodobacterales (2,234 MB), whose 7,811 genomes are of 3,232 species.

**Species level by level**, where no tree is given (`order::order_lineages`). One genome of each species is sketched, the one of
middle size. The species of a genus get a tree from their distances, the genera of a family one from the mean distances between up
to eight species of each, and so on for whatever levels the lineages have. No rank has to be chosen, the trees are small (the most
siblings in R232 are the 2,311 species of *Streptomyces*), and every taxon stays in one piece, which one tree over a whole order
does not give: it cut the 137 genera of the Campylobacterales into 214 pieces.

| Order of the species, one tree within each | 14,392 Campylobacterales | 7,811 Rhodobacterales |
|---|---|---|
| alphabet | 691.2 MB | 2,299.6 MB |
| one tree of all genomes of a genus | 668.8 MB | 2,227.7 MB |
| of a family | 667.6 MB | 2,214.7 MB |
| of the order | 667.8 MB | 2,213.0 MB |
| **level by level** | **667.3 MB** | **2,209.9 MB** |
| GTDB's tree | 668.9 MB | 2,204.7 MB |

The genome that stands for a species matters little: the largest gives 668.0 and 2,208.8 MB, that of the upper quartile 669.1 and
2,209.1 MB.

**Time and memory.** The 36,408 *E. coli* genomes take 37 s to order after sketching, on 48 threads, and 7.8 GB in all, for the same order that took
535 s (44 threads, with another run beside it) and 12.6 GB. Distances between leaves are computed again from the sketches when a branch is turned, in place of a second
matrix. The matrix is closed up each time half of its rows have been merged. Bit sets hold only hashes that more than 1 genome
in 16 has, and the index the others, which are many and rare. The backbone uses the same two. Groups are ordered at the same time only while
their matrices take about 4 GB together.

All of R232 without a tree (901,341 genomes, `--min-group-bases 2000000000`, 64 threads) took 67 minutes and 10 GB: 65 minutes to read and
sketch 479,427 genomes over NFS, 199,818 of them only to place their species, and 78 s to order. Each of the 199,923 species, and every
genus, family, order, class and phylum, is in one piece. An archive has not been built from this order.

## 36. One pack on several threads (2026-12-27)

A pack was one block, and one thread coded or decoded it, so an archive of one pack took 39 s to build on any number of threads. `--pieces
[BASES]` (600,000 if no number is given) cuts it into blocks that threads work on side by side. It is off by default, and packs made without it
are byte for byte what they were.

**Pieces.** Each genome is cut into pieces of about the same size, and small genomes are put together until they fill one. A piece
copies from everything before its genome and from itself. The pieces of a genome (at most 16 at a time: a *step*) are parsed side by
side against one index, which then takes them in, also on several threads. More genomes in a step would lose the copies between them, which
is where most of the compression is.

**Shared statistics.** Blocks that start their statistics from nothing cost 2.5 to 4.4% in all. Those of step *s* start from the final
statistics of the first block of step 2^⌊log2(s−1)⌋ (step 1 from those of step 0). That block is long done when a decoder needs it, and a
stream has only about log2 of its steps as sources, so few statistics are kept.

**Decoding.** Threads take blocks in order, all writing to one buffer. Each publishes how far it is, and one that copies from beyond that waits.
A block only ever waits for earlier ones, and blocks are taken in order, so they cannot wait for each other in a circle, whatever is
in the file. The same code decodes the blocks of `--anchors` side by side.

**Sharing the work out.** rayon's own parallel loops were not usable for this: a thread that waits at the end of one takes up other work of
the pool, such as a part of another pack, and its own pack lies still at each of its hundreds of steps. The 7,759 *E. coli* genomes took 81 s
that way, no less than the 83 s without pieces. In `src/share.rs` a thread works on its own loop only and then waits for its helpers, at most 15.
That took 56 s (51 s in another run, below). A build works on one pack for every four threads:

| Threads for each pack, 48 in all | Build | Memory |
|---|---|---|
| 2 | 49 s | 80 GB |
| **4** | 51 s | 48 GB |
| 6 | 65 s | 33 GB |

One pack of 388 *E. coli* genomes (2 Gbp) on 1, 8 and 16 threads takes 47, 12 and 12 s to build, and 3.5, 0.9 and 0.8 s to read. A genome of 5
Mbp has eight pieces, so more than eight threads have little to do. Pieces take more processor time: 21% more on one thread, 39% for the build
of the 9,366 genomes below, and 53% for that of the 7,759.

**Tried and left out.** Pieces of 1,200 kbp cost 0.4 to 1.3% instead of 0.7 to 2.2%, and decode more slowly. Searching for copies in pieces but coding
one stream costs 0.4 to 1.1%, and only speeds up building.

**Whole archives.** Building and reading are compared in [Building an archive](src/using/building.md). With many packs and enough memory there is
nothing to gain: 9,366 genomes of many species in 89 packs took 89 s on 48 threads instead of 78 s, with 22 GB instead of 31 GB. With
16 threads and a budget of 16 GB, the 7,759 *E. coli* genomes took 139 s instead of 426 s.

**Checked.** Archives do not depend on the number of threads. The mutation fuzz and the hand-made damaged headers of `tests/hostile.rs`
have cases in pieces, and eight seeds of 2,500 rounds per case found nothing, nor did eight of 1,000 in a debug build, which also catches overflow. The unsafe buffer (§19.8) was not run under Miri or a thread sanitizer,
which need a nightly toolchain.
