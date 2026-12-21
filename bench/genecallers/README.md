# Gene callers: what their GFF files hold (2026-12-21)

The question: what does gCompress's generic gene reader (the "generic profile" of
[GENES.md §5.5](../../docs/GENES.md)) have to understand to take genes from callers other than
Prodigal, store them as coordinates, and give back the GFF, gene FASTA and protein FASTA?

Eleven callers were run on 15 genomes, and their output was compared with GTDB's Prodigal files and
NCBI's own annotation. The full generated report is [compare.md](compare.md), made by
[compare_gff.py](compare_gff.py).

## The genomes

| Accession | Organism | Domain | Table | Why |
|---|---|---|---|---|
| GCA_000503875.1 | Absconditabacterales (SR1) sp000503875 | Bacteria | 25 | UGA = Gly |
| GCA_002761215.1 | Gracilibacteria BD1-5 sp002761215 | Bacteria | 25 | UGA = Gly |
| GCF_001272835.1 | *Mycoplasmoides pneumoniae* FH | Bacteria | 4 | UGA = Trp |
| GCF_000008305.1 | *Mesoplasma florum* L1 | Bacteria | 4 | UGA = Trp |
| GCF_000005845.2 | *Escherichia coli* K-12 MG1655 | Bacteria | 11 | 3 Sec genes; ribosomal slippage (*prfB*, *dnaX*, …) |
| GCF_000009045.1 | *Bacillus subtilis* 168 | Bacteria | 11 | low GC |
| GCF_000006765.1 | *Pseudomonas aeruginosa* PAO1 | Bacteria | 11 | 66% GC |
| GCA_031258195.1 | Bacteroidales MAG (61 contigs) | Bacteria | 11 | draft: genes cut by contig ends |
| GCF_000091665.1 | *Methanocaldococcus jannaschii* DSM 2661 | Archaea | 11 | 3 replicons; 8 Sec genes |
| GCF_000025685.1 | *Haloferax volcanii* DS2 | Archaea | 11 | 5 replicons; 65% GC |
| GCF_000007345.1 | *Methanosarcina acetivorans* C2A | Archaea | 11 | Pyl genes; 38 slippage CDS parts |
| GCF_000300255.2 | *Ca.* Methanomethylophilus alvi Mx1201 | Archaea | 11 | Pyl genes |
| GCF_000011585.1 | *Methanococcus maripaludis* S2 | Archaea | 11 | 10 Sec genes |
| GCF_000014965.1 | *Syntrophobacter fumaroxidans* MPOB | Bacteria | 11 | 34 Sec genes |
| GCF_000010045.1 | *Desulfitobacterium hafniense* Y51 | Bacteria | 11 | bacterial Pyl; 3 Sec genes; 12 slippage CDS parts |

The last five were chosen by counting translation exceptions in NCBI's GFFs of complete RefSeq genomes.
Over the 15 genomes NCBI records 61 Sec codons (selenocysteine, the 21st amino acid, read from UGA) and
34 genes with programmed ribosomal frameshifts. NCBI records **no** Pyl codon (pyrrolysine, the 22nd, read
from UAG): PGAP writes the methylamine methyltransferase genes that carry it (*mtmB*, *mttB*, *mtbB*) as
pseudogenes with an internal stop. Eight such genes are in the set.

## The callers and how they were run

| Caller | Version | Run | Notes |
|---|---|---|---|
| Prodigal (GTDB) | 2.6.3 | as shipped in GTDB R232 | reference |
| NCBI annotation | PGAP or submitter | the assembly's own `_genomic.gff.gz` | reference |
| NCBI PGAP | 2026-06-18 build 8602 | [run_pgap.sh](run_pgap.sh), Apptainer, debug mode | organism from NCBI; PGAP picks the table from taxonomy |
| GeneMarkS-2 | 1.14_1.25 (inside PGAP) | its LST output from PGAP's debug files, via [gms2_lst_to_gff.py](gms2_lst_to_gff.py) | standalone GeneMarkS-2 needs a licence key; inside PGAP it runs with protein hints ("GeneMarkS-2+") |
| Bakta | 1.12.2, light DB v6.0 | [run_callers.sh](run_callers.sh) `--translation-table`, `--complete` for finished genomes | |
| Prokka | 1.15.6 | `--gcode`, `--kingdom` | no "Prokka 3" exists; 1.15.6 is the newest on Bioconda |
| Balrog | 0.5.1 | `--table`; table 4 stands in for 25 | refuses table 25; needs PyTorch 1.x, NumPy 1.x |
| Glimmer3 | 3.02 | [run_glimmer.sh](run_glimmer.sh): long-orfs → ICM → glimmer3; [glimmer_to_gff.py](glimmer_to_gff.py) | no GFF; table 25 given as stop codons `-Z taa,tag` |
| Pyrodigal | 3.7.1 | single mode, `-g` table | |
| Prodigal-gv | 2.11.0 | `-p meta` (as geNomad runs it) | picks its own code |
| FragGeneScan | 1.32 | `-complete=1 -train=complete` | standard code only |
| MetaGeneAnnotator | 1.0 | `-s` (single species); [mga_to_gff.py](mga_to_gff.py) | no GFF; no table option |

## What each GFF holds

| Caller | GFF of its own | CDS `ID` | Translation table stated | Partial genes marked | Start codon / type | Scores | Other features | `##FASTA` appended | Gene / protein FASTA |
|---|---|---|---|---|---|---|---|---|---|
| Prodigal | yes (`##gff-version  3`, two spaces) | `seqnum_n` | `Model Data` comment per contig | `partial=10/01/11` | `start_type` | 8 (column 6 + 7 attributes) | none | no | `.fna`/`.faa`, header `>seqid_n # start # end # ±1 # ID=…`, 70/60 wide, proteins end `*` |
| Pyrodigal | as Prodigal | `seqid_n` (FASTA header still `ID=seqnum_n`) | as Prodigal | as Prodigal | as Prodigal | as Prodigal | none | no | as Prodigal |
| Prodigal-gv | as Prodigal | `seqnum_n` | `Model Data` per contig, and `genetic_code` on each CDS | as Prodigal | as Prodigal | as Prodigal | none | no | as Prodigal |
| NCBI / PGAP | yes, `#!processor NCBI annotwriter`, `##species` | `cds-<locus_tag>`; `gene` parent | `transl_table` on every CDS | `partial=true` + `start_range=.,N` / `end_range=N,.`; column 8 phase ≠ 0 | no | none | gene, exon, tRNA, rRNA, ncRNA kinds, pseudogene, region, repeats, binding sites | separate file `annot_with_genomic_fasta.gff` | `annot_cds_from_genomic.fna`, `annot_translated_cds.faa`, header `>lcl|seqid_prot_<locus>_n [gene=] [locus_tag=] [protein=] [protein_id=] [location=] [gbkey=CDS]`, 70 wide |
| GeneMarkS-2 | LST text (GFF only standalone, untested) | index | header comment `# translation table: N` | `<` / `>` on a coordinate | RBS motif and spacer; `native`/`atypical` | none in LST | none | no | none here |
| Bakta | yes, `##feature-ontology`, comment block with version and DB | locus tag | **no** | **no**: edge genes are dropped; with `--partial` they are kept as `pseudo=True` | no | none | tRNA, tmRNA, rRNA, ncRNA, regulatory_region, CRISPR (+ repeat, spacer), oriC, gap, region (`Is_circular`) | yes | `.ffn`/`.faa` one line per record, header `>locus product`; Sec as `U` |
| Prokka | yes | locus tag | **no** | **no**: Prodigal is run with `-c -m` (closed ends, no genes across Ns) | no | none | tRNA, tmRNA, rRNA, repeat_region | yes | `.ffn` (includes RNA genes) / `.faa`, header `>locus product`, 60 wide |
| Balrog | yes | **none** | **no** | **no** | no | none | none | no | none |
| Glimmer3 | **no** (`.predict`: orf, start, stop, frame, score) | orf number | no (given on the command line) | no; genes may wrap the origin (start > stop) | no | 1 | none | no | none |
| FragGeneScan | yes, minimal: `ID=seqid_start_end_strand;product=predicted protein` | coordinates | **no** (standard code only) | no | no | none | none | no | `.ffn`/`.faa` one line, header = ID; `.out` lists corrected indels |
| MetaGeneAnnotator | **no** (tab text: id, start, end, strand, frame, complete flags, score, model, RBS) | `gene_n` | **no** (no option) | complete flags `11/10/01/00` | no | gene score, RBS score | none | no | none |

Every caller names sequences by the first word of the FASTA header. Prodigal's `seqhdr` keeps the whole
header line, Pyrodigal's only the first word.

## Agreement with GTDB's Prodigal

Share of GTDB Prodigal CDS that the caller also calls with the same 3' end, and with both ends
(all 15 genomes):

| Caller | Same 3' end | Same both ends |
|---|---|---|
| Pyrodigal | 100.0% | 100.0% |
| Bakta | 99.7% | 99.7% |
| Prokka | 99.7% | 99.6% |
| Prodigal-gv (meta) | 98.2% | 93.1% |
| GeneMarkS-2 (in PGAP) | 97.4% | 88.1% |
| Glimmer3 | 96.8% | 70.8% |
| PGAP (run here) | 96.3% | 86.0% |
| Balrog | 96.2% | 71.6% |
| NCBI (own annotation) | 95.9% | 85.5% |
| MetaGeneAnnotator | 92.5% | 80.7% |
| FragGeneScan | 90.8% | 73.5% |

Pyrodigal's GFF lines are identical to Prodigal's in all fields once four are normalised: source
(`pyrodigal_v3.7.1`), the ID prefix (`seqid_` instead of `seqnum_`), `seqhdr` and the `Model Data` version.

## Can the proteins be rebuilt from the GFF and the genome?

Each CDS was translated with the genome's table (first codon as M unless 5'-partial) and compared with
the caller's own protein FASTA.

| Caller | Proteins | Identical | Why the rest differ |
|---|---|---|---|
| Pyrodigal | 44,317 | 44,317 | — |
| Prokka | 44,181 | 44,181 | — (Sec genes are cut at UGA, so the protein matches the cut gene) |
| Bakta | 44,204 | 44,200 | 4 Sec proteins: Bakta writes `U` where UGA is listed in `transl_except` |
| PGAP | 43,376 | 43,203 | 173, all explained: 108 CDS lines of the 32 frameshifted genes PGAP writes as one `ID` over several lines (the protein is the joined gene's); 59 Sec CDS (`transl_except`, `U` in the protein); 6 incomplete codons at contig edges in the draft MAG. Its 905 `pseudo=true` CDS have no protein and were skipped |
| Prodigal-gv | 44,325 | 42,388 | 1,937, all in the two table-25 genomes: it chose table 4 and wrote W for UGA, which is Gly there |
| FragGeneScan | 48,572 | 44,412 | all 4,160 in the table-4 and table-25 genomes: it reads UGA as stop; on the 11 table-11 genomes all 42,561 match |

So the rebuild needs, beyond the table: `transl_except` (Sec as `U`, Pyl as `O`), CDS that span several
GFF lines, and NCBI's rule for an incomplete codon at a contig edge (translated when the first two bases
fix the amino acid, e.g. `GC?` → A).

## Recoded codons and frameshifts

What each caller did at the 61 Sec codons, 8 Pyl genes and 34 frameshifted genes NCBI records
(full definitions in [compare.md](compare.md)):

| Caller | Sec codon (61) | Pyl gene (8) | Frameshift gene (34) |
|---|---|---|---|
| PGAP | through 61 (`transl_except`) | whole 8, but as `pseudo=true` CDS with `Note=internal stop` | joined 32 (one CDS `ID` over several lines), whole 2 |
| GeneMarkS-2 (in PGAP) | stops 51, none 10 | split 8 | split 26, part 6, whole 2 |
| Bakta | through 4, stops 46, none 11 | split 8 | split 26, part 6, whole 2 |
| Prodigal, Pyrodigal, Prokka | stops 50, none 11 | split 8 | split 26, part 6, whole 2 |
| Prodigal-gv | stops 49, none 12 | split 8 | split 26, part 6, whole 2 |
| Balrog | stops 46, none 15 | split 8 | split 26, part 6, whole 2 |
| Glimmer3 | stops 48, none 13 | split 8 | part 21, split 11, whole 2 |
| MetaGeneAnnotator | stops 48, none 13 | split 8 | split 25, part 7, whole 2 |
| FragGeneScan | stops 46, none 15 | split 8 | split 25, part 7, whole 2 |

"Stops" means a CDS ends at the Sec codon, read as a stop; "none" means no CDS covers it (the short
upstream part was not called). Only PGAP and Bakta keep Sec in the protein; no caller keeps Pyl.

## What this means for gCompress's generic profile

1. **The translation table is rarely in the GFF.** Only NCBI/PGAP (on each CDS) and the Prodigal family
   (per contig) state it. Bakta, Prokka, Balrog, FragGeneScan, MetaGeneAnnotator and GeneMarkS-2's LST do
   not, so for them the genes table must give it (as GENES.md already requires).
2. **A stated table can be wrong.** Prodigal-gv stated table 4 for both table-25 genomes. Where the genes
   table also gives a table, the "must agree" rule of GENES.md §5.4 catches this.
3. **CDS can span several lines.** NCBI and PGAP write a frameshifted gene as several `CDS` lines with
   one `ID` (`exception=ribosomal slippage`); the protein is the translation of the joined parts. The
   reader must group CDS lines by `ID`.
4. **`transl_except`** (NCBI, PGAP, Bakta) must be applied when rebuilding proteins: Sec → `U`.
   Pyl → `O` would follow the same path, though no caller writes it: PGAP writes the 8 Pyl genes as
   `pseudo=true` CDS with `Note=internal stop` and no protein. Pseudo CDS (905 in PGAP's output) must be
   kept in the GFF but left out of the protein FASTA.
5. **Partial genes are marked five different ways**: Prodigal `partial=xy`; NCBI `partial=true` with
   `start_range`/`end_range`; GeneMark `<`/`>`; MetaGeneAnnotator complete flags; Bakta `pseudo=True`
   (only with `--partial`; real pseudogenes use the same flag). Prokka, Balrog and FragGeneScan mark none.
   A gene that touches a contig end without a start or stop codon is partial whatever the GFF says, so
   gCompress can derive the flag instead of trusting it.
6. **Column 8 is not always phase.** FragGeneScan writes its reading frame (0–2) there: all 48,572 of its
   CDS are whole codons, yet a third each have 0, 1 and 2.
7. **Genes can cross the origin.** NCBI writes an end beyond the sequence length on circular replicons
   (3 CDS here; PGAP run here wrote none); Glimmer writes start > stop.
8. **Non-CDS features** (tRNA, rRNA, ncRNA, CRISPR arrays, regions, repeats, oriC, gaps) are in the
   PGAP, Bakta and Prokka GFFs; the generic profile must store them to give the GFF back exactly.
9. **`##FASTA` trailers** (Bakta, Prokka) hold the genome itself. gCompress can drop the trailer, check it
   equals the archived genome (a stronger same-FASTA check than coordinates allow), and write it back.
10. **Gene and protein FASTA headers** differ by caller; most are rebuildable from GFF attributes:
    Prokka and Bakta `>locus product`; PGAP from `gene`, `locus_tag`, `product`, `protein_id` and the
    location; FragGeneScan from the ID. GENES.md §5.5 now says so (it used to say these tools write no FASTA).
11. **Two callers write no GFF** (Glimmer3, MetaGeneAnnotator) and GeneMarkS-2 inside PGAP writes LST;
    converters are small, but each is a separate input profile.
12. **Pyrodigal fits the Prodigal profile** with four small differences (source, ID prefix, `seqhdr`,
    version string).

## Files

- `genomes.tsv`: the 15 genomes; `genomes/`: their FASTA; `ref/`: GTDB Prodigal and NCBI GFFs.
- Not tracked in git (`.gitignore`): `genomes/` and `ref/prodigal_gtdb/` (copied from the GTDB genome directories
  listed in `genome_dirs.tsv`), `ref/ncbi/` (each assembly's `_genomic.gff.gz` from NCBI), `out/` (32 GB, mostly
  PGAP's debug files), `logs/`, and the genome copies in `pgap_in/`. The `logs_*.txt` files keep each run's exit
  status.
- `out/<caller>/`: each caller's output; `logs/`: one log per run.
- `compare.md`: the generated comparison; `compare_gff.py`: makes it.
- Tools and environments are in `third_party/envs/` (bakta, prokka, balrog, glimmer, pyrodigal, prodigalgv,
  fraggenescan, mga), `third_party/bakta_db/` and `third_party/pgap/`.
