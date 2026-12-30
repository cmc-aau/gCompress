# Genes stored as coordinates (design 2026-12-20, revised and built 2026-12-21; §5.5 revised from eleven callers and built for NCBI and PGAP 2026-12-21, and for every caller 2026-12-22)

The Prodigal profile is built (step 1 of §8); §11 has what was measured. The generic profile (§5.5) is built for
NCBI's and PGAP's files (step 2); §12 has what was measured. It was extended to every other caller on 2026-12-22,
and the Prodigal profile to Pyrodigal and Prodigal-gv; §13 has what was measured. This document describes how gCompress can keep the gene calls of a genome (a GFF file) in an
archive without keeping the genes themselves, and give back the GFF file, the gene sequences and the protein
sequences on request. The numbers come from a prototype run on 2,300 random GTDB R232 genomes (§9). §10 lists the
decisions taken on 2026-12-21.

**In short.**

- A gene is stored as its position on a contig, its strand, and the other fields of its GFF line. Its sequence is
  cut from the genome the archive already holds, and its protein is translated on the fly with the translation
  table the GFF or the genes table states, with any `transl_except` the GFF gives (selenocysteine as `U`).
- For GTDB's Prodigal files, gCompress gives back the three files under their GTDB names, `<acc>_protein.gff`,
  `_protein.fna` and `_protein.faa`. They match Prodigal's files except in two deliberate ways:
  - **Gene GC is computed from the gene.** Prodigal's `gc_cont` is wrong on the − strand, and gCompress does not
    copy the error. 27% of genes get a different value, mostly by 0.001–0.002.
  - **Prodigal's scores are left out by default.** `--gene-scores` keeps them.
- With Prodigal's own GC rule, the prototype rebuilt all three files byte for byte for all 2,300 genomes (7.4
  million genes), scores included. So nothing else is lost.
- By default genes take **1.57 bytes per gene** on the 2,300-genome sample (§11): **about 4.8 GB for R232's 3.04
  billion genes, under 4% on top of the 133 GB archive**. With scores it is 6.59 bytes per gene, about 20 GB (15%). For comparison, GTDB's three
  gzipped files take about 1.67 TB. An archive of the gene FASTA files alone, built with gCompress as if they were
  genomes, took 151.9 GB.
- Genes must come from the same genomic FASTA the archive holds, and the translation table must be stated. A
  genome that fails either is refused.
- Genes are optional, genome by genome. R232's genes will be added to the current archive without rebuilding it.
- NCBI's and PGAP's files are kept with `--profile ncbi` (§12). The GFF comes back exactly, and the gene and protein
  FASTA files are rebuilt from it byte for byte: every record of 15 PGAP runs and of NCBI's own files for the same 15
  assemblies. That costs 12.7 bytes per gene for PGAP and 18.3 for NCBI's RefSeq files (§17), against 33 and 44 for the
  GFF alone under `xz -9e`, and about 640 for the three files gzipped.
- Eukaryotes' genes are kept too, with their introns and transcripts (§16): all 673 annotated fungi of RefSeq, at 21.3 bytes per gene.
- Every other caller's files are kept (§13). Pyrodigal's and Prodigal-gv's go in the Prodigal profile at 1.93 bytes
  per gene. Bakta's, Prokka's, FragGeneScan's, Balrog's and the converted Glimmer3, MetaGeneAnnotator and
  GeneMarkS-2 files go in `--profile gff`, at 1.9–14 bytes per gene. The GFF comes back exactly, and the gene and
  protein FASTA come back in the caller's own form, byte for byte where the caller wrote them.

## 1. What is wanted

1. Store genes **implicitly**: genome coordinates and strand, not the gene sequences.
2. Translate to proteins **on the fly**, with the translation table stated for each genome, contig or gene. The
   table is **never assumed**.
3. Take the genes as a **GFF file**, and keep the information in it. Prodigal's scores are kept only when asked
   for.
4. Give back, for a set of genomes, the **GFF files** or **FASTA files of genes** (nucleotide or protein).
5. For GTDB's Prodigal results, recreate the **three files** (GFF, gene nucleotide FASTA, protein FASTA) from the
   stored genes and the genome alone. They are named as GTDB names them, and gene GC is computed correctly.
6. Storing genes is **optional**, and not every genome needs them.
7. Genes called on a **different genomic FASTA** from the one in the archive are an error.

## 2. The data

Every R232 genome directory has a `prodigal/` folder with Prodigal 2.6.3's output: `<acc>_protein.gff.gz`,
`<acc>_protein.fna.gz` and `<acc>_protein.faa.gz`, plus `prodigal_translation_table.tsv` (the table GTDB chose and
why) and Pfam and TIGRFAM hits. All 901,341 genomes have a gene file. R232 has 3,040,851,745 genes (the metadata's
`protein_count`), 3,374 per genome on average.

```
##gff-version  3
# Sequence Data: seqnum=1;seqlen=48338;seqhdr="JBLINR010000001.1"
# Model Data: version=Prodigal.v2.6.3;run_type=Single;model="Ab initio";gc_cont=34.92;transl_table=11;uses_sd=1
JBLINR010000001.1	Prodigal_v2.6.3	CDS	3	416	37.3	+	0	ID=1_1;partial=10;start_type=Edge;rbs_motif=None;rbs_spacer=None;gc_cont=0.331;conf=99.98;score=37.29;cscore=34.07;sscore=3.22;rscore=0.00;uscore=0.00;tscore=3.22;
```
```
>JBLINR010000001.1_1 # 3 # 416 # 1 # ID=1_1;partial=10;start_type=Edge;rbs_motif=None;rbs_spacer=None;gc_cont=0.331
CAATTAGATGAAACGCGATGGACAGAACAAGAAATCCTTCATATGCAAGATGTTGCTATATTGTATGAAA
```

The protein file has the same headers, with 60 residues per line where the gene file has 70 bases.

Size per gene, measured on 300 random genomes (991,137 genes), and the R232 totals that implies:

| File | Text, bytes per gene | gzip as GTDB stores it, bytes per gene | R232, gzip |
|---|---|---|---|
| GFF | 243 | 36.0 | about 109 GB |
| Gene FASTA (`.fna`) | 1,072 | 299.9 | 919.2 GB (measured over all of R232) |
| Protein FASTA (`.faa`) | 444 | 210.9 | about 641 GB |
| All three | 1,759 | 546.8 | about 1.67 TB (5.35 TB as text) |

Plain-text GFF compresses to 28.6 bytes per gene with `zstd -19 --long` and 25.9 with `xz -9e`.

## 3. What the GFF holds, and what gCompress stores

A Prodigal GFF line has nine columns and 13 attributes. Most can be rebuilt from the genome and from the other
fields. "Derived" means no bytes are stored: when a rule fails for a gene, a small correction is stored instead.
The percentages are from the 300-genome sample.

| Field | How it is rebuilt | Rule held for |
|---|---|---|
| Sequence Data line | `seqnum` is the contig's position, `seqlen` its length, `seqhdr` the first word of its header line, or the whole line (one choice per genome) | every contig: same contigs, same order, same lengths |
| Model Data line | stored, once per genome (one line per contig when they differ); its `transl_table` gives the translation table | one distinct line per genome |
| seqid, `CDS`, phase `0` | contig name; constant; constant | all genes |
| source | stored once per genome (`Prodigal_v2.6.3`) | all genes |
| start, end | **stored**: the left end as the gap from the previous gene; the right end derived (below) | |
| strand, `partial` | **stored**: 3 bits | |
| `ID` | `<seqnum>_<n>`, n counting the contig's genes | all genes |
| `start_type` | the start codon from the sequence; `Edge` when the 5' end is partial | all genes |
| `rbs_motif`, `rbs_spacer` | **stored**, as one dictionary-coded value | |
| `gc_cont` | **computed** from the gene's own bases (§4); Prodigal's value is not kept | not stored |
| column 6 (score, one decimal) | from `score` with `--gene-scores`; `.` (GFF's empty value) without | 95%; corrections 0.05 bytes per gene |
| `conf`, `cscore`, `uscore` | **stored** with `--gene-scores`; left out without | |
| `score` | `cscore` + `sscore` | 76%; corrections 0.15 bytes per gene |
| `sscore` | **stored** as the difference from `rscore` + `uscore` + `tscore` | 27% (Prodigal adjusts it further) |
| `rscore` | the value of the last gene with the same motif and spacer | 83% |
| `tscore` | the value of the last gene with the same start type | 87% |

With `--gene-scores`, scores are stored as integers in hundredths, so `-12.04` comes back exactly. Prodigal
sometimes prints `-0.00`; one flag per gene marks those.

**The right end is derived too.** A gene with a complete 3' end on the + strand ends at its first in-frame stop
codon, by the translation table: TAA, TAG, and TGA except on tables 4 and 25. A gene whose 3' end runs off the
contig ends at the last whole codon. On the − strand the left end is the stop side, so the stored coordinate is
the stop. The start is then stored as which candidate start codon (ATG, GTG or TTG, in frame) it is, counted from
the far end of its open reading frame: 0 for 62% of genes. This held for every gene of all 2,300 genomes. It
replaces a gene length (0.93–1.05 bytes per gene) with a start index on half the genes (0.11 bytes per gene). It
is also a check that the genes fit the genome (§5.4).

## 4. Rebuilding the three files

**The sequence Prodigal saw.** Prodigal reads A, C, G and T in either case, and every other letter as N. The gene
sequence is that view of the contig from start to end, reverse-complemented on the − strand. The genome archive
keeps case and IUPAC codes exactly, so this view is always available.

**Gene GC.** `gc_cont` is the share of G and C among the gene's bases, start to stop, printed with three decimals.
That is what Prodigal computes on the + strand. On the − strand, Prodigal's routine (`calc_orf_gc`) counts the
stop codon and then bases shifted two positions to the right, so its value is wrong. gCompress prints the correct
value and stores nothing for it; `extract --caller-gc` prints Prodigal's instead (§14). Across the 2,300 genomes:

| | Genes | Same as Prodigal's |
|---|---|---|
| + strand | 3,705,044 | 99.6% |
| − strand | 3,711,955 | 46.0% |
| All | 7,416,999 | 72.8% |

Of the 27.2% that differ, 12.4 points differ by 0.001, 6.8 by 0.002, 3.2 by 0.003, 1.7 by 0.004 and 3.1 by 0.005
or more. The value appears in the GFF and in the header of every gene and protein record.

**Gene FASTA.** For each gene, in GFF order:
`>{contig name}_{n} # {start} # {end} # {1 or -1} # ID=…;partial=…;start_type=…;rbs_motif=…;rbs_spacer=…;gc_cont=…`,
which is the first six attributes of the GFF line. Then the sequence, in lines of 70.

**Protein FASTA.** Same header, then the translation in lines of 60:

- codon by codon, with the NCBI table the contig's Model Data line states (`transl_table=`);
- a codon with an N becomes `X`;
- the first codon becomes `M` when the 5' end is complete (start type ATG, GTG or TTG);
- the stop codon becomes `*`, so complete genes end in `*`.

**GFF.** `##gff-version  3` (two spaces, as Prodigal writes it), then for each contig its Sequence Data and Model
Data lines and its genes. Attributes come in Prodigal's fixed order with a trailing `;`. Without `--gene-scores`,
column 6 is `.` and the attributes stop after `gc_cont`. Contigs with no genes still get their two comment lines.

**Checked at build.** For every genome, gCompress rebuilds the GFF from what it is about to store, and compares it
with the input line by line. Every field must match exactly, except two:
- `gc_cont`, which is recomputed;
- the score fields when `--gene-scores` is off, which must still parse as numbers.

When the genes table also names the gene and protein files, those are compared the same way, `gc_cont` aside. Any
other difference is an error (§5.4). A checksum (xxh3) of the three files gCompress writes is stored for each
genome, so `verify` and `extract --verify` can check the output later. It is of gCompress's output, not of GTDB's
files, which differ in `gc_cont`.

## 5. Storing genes in the archive

### 5.1 Layout

A **gene set** is the genes of some or all of the archive's genomes. An archive can hold several, each with a name
(`prodigal`, or `pgap` for NCBI's annotation). Whether a set keeps scores is decided when it is created. Genes are
stored as **gene blobs**, one per pack and gene set, between the packs and the catalogue, the way metadata tables
are (METADATA.md §4.1). Each `genes add` writes one blob for each pack whose genomes it adds genes to:

```
superblock
pack 0 … pack N
table blobs
gene blob (set "prodigal", pack 0) … gene blob (set "prodigal", pack N)    ← new
catalogue (sections)                                                       ← new section: the gene set directory
footer
```

One blob per pack keeps genes next to the sequence they need. A query that wants one genome's genes decodes that
genome's pack, as `extract` does today, and the blob that holds its genes.

```
"GCZG" | u8 version | u8 flags (bit 0: scores kept) | genomes
genome directory: index in the pack, contigs, genes, xxh3 of the GFF, gene and protein files gCompress writes
column directory: name, raw length, stored length
columns: one zstd frame each (level 19); integers as byte planes, text as is
```

The 17 columns are those of §3:

- per genome: its text (version line, source, Model Data lines, Sequence Data header choice, translation table),
  the RBS dictionary, which Model Data line each contig uses, and each contig's gene count;
- per gene: the left-end gap, the strand and partial bits, the RBS index and the start index;
- with `--gene-scores`: the `-0.00` flags and eight score columns (§3).

The catalogue gets one section, the **gene set directory**. For each set it records the name, profile, whether
scores are kept, the source files and the time; for each of the set's blobs its pack, offset, length, xxh3 and
slots; and for each blob the genomes whose genes it holds now (index in the pack, slot, gene count). A genome is
in at most one blob of a set. An archive without genes is written exactly as before (catalogue version 3 or 4),
so older builds still read it; one with genes is catalogue version 5, which older builds refuse with "unsupported
catalogue version".

### 5.2 Optional, genome by genome

A genome with no row in the genes table has no genes, and no blob lists it. A pack with no genes has no blob. `extract --files gff` on a genome without genes warns and skips it, and counts it in the
summary; `--require-genes` makes that an error.

### 5.3 Adding, replacing and dropping

`genes add` writes new blobs for the packs that hold the genomes it adds, then a new catalogue and footer after
the current footer, like `append` and `table add`. It is therefore crash-safe in the same way: an error truncates
the file back, and a killed run leaves the previous state, which `repair` restores. A pack that already has a blob
in the set gets a second one; the old blob keeps the genes of its other genomes. `--replace` replaces a genome's
genes, and the old ones become unused space that `info` reports and `compact` removes; without it, genes for a
genome that already has them are an error. `genes drop` removes a set, or the genes of listed genomes.

`build` and `append` with `--genes` add genes once the genomes are stored (`build` checks first that every
accession of the genes table is in its genome table). `--gene-profile` says what the files are, as `--profile` of
`genes add` does. The genes of a genome that `append` removes are no longer
listed or counted; they come back if the genome is restored. `subset` and `compact` copy the blobs of the genomes they keep, as they are; a blob that still holds some
removed genomes is copied whole, and `compact` does not rewrite it.

### 5.4 Refused: genes from another FASTA, or no translation table

The genes must have been called on the same genomic FASTA the archive holds. gCompress checks this for each genome
before writing anything:

- the Sequence Data lines name the archive's contigs, in the archive's order, with the archive's lengths;
- every gene lies within its contig;
- every gene's start codon is the one its `start_type` names;
- every complete gene ends at its first in-frame stop codon;
- the rebuilt GFF matches the input as §4 describes.

Every contig's Model Data line must state `transl_table`. A table may also be given in the genes table; if both are
given they must agree (in the generic profile, the one given is for CDS that state none: §16). A genome with no stated table is refused; gCompress never assumes 11.

If any genome fails, the command stops with an error and writes nothing, so the archive is left as it was. The
error lists the first ten genomes and why each failed, and counts the rest, as `build` does for unreadable inputs;
`--refused FILE` writes them all. None of the 2,300 genomes tested is refused.

### 5.5 Other gene callers: the generic profile

Eleven gene callers were run on 15 genomes and their files compared (`bench/genecallers/README.md`, 2026-12-21).
The genomes cover tables 4, 11 and 25, a 61-contig draft, selenocysteine (Sec, the 21st amino acid, read from UGA),
pyrrolysine (Pyl, the 22nd, read from UAG) and programmed ribosomal frameshifts. What follows is what that showed
gCompress must handle.

**Which profile each caller needs.**

| Caller | Profile |
|---|---|
| Prodigal | Prodigal |
| Pyrodigal | Prodigal, with two variants: a CDS `ID` of `<contig name>_<n>` where Prodigal writes `<seqnum>_<n>` (its FASTA headers keep `ID=<seqnum>_<n>`), and `##gff-version  3` repeated before each contig. `seqhdr` holds the first word, already one of §3's two choices. The source (`pyrodigal.v3.7.1`) is kept as text. |
| Prodigal-gv | Prodigal, with a `genetic_code` attribute on each CDS, which must equal its contig's `transl_table` |
| NCBI and PGAP | generic, `--profile ncbi` |
| Bakta, Prokka, Balrog, FragGeneScan | generic, `--profile gff` |
| Glimmer3, MetaGeneAnnotator, GeneMarkS-2 as PGAP runs it | none: they write no GFF (`.predict`, tab text, LST) |

gCompress reads GFF3 only. The three formats without GFF are converted first. `bench/genecallers` has a converter
for each (`glimmer_to_gff.py`, `mga_to_gff.py`, `gms2_lst_to_gff.py`), and the converted GFF is what comes back.

**What the generic profile stores:**

- seqid as a contig index;
- start and end as gaps;
- strand and column 8 as bits;
- source, type and score as dictionary-coded text;
- the attributes as key and value columns.

The order of lines, comments and directives is stored too, and so are lines that are not CDS: gene, exon, tRNA,
rRNA, ncRNA, CRISPR arrays, repeats, regions, oriC and gaps (PGAP, Bakta, Prokka). So the GFF comes back exactly.

**What the reader must understand.**

- **The translation table is rarely stated.**
  - NCBI and PGAP give `transl_table` on every CDS, and the Prodigal family gives it per contig.
  - Bakta, Prokka, Balrog, FragGeneScan and the three converted formats give none, so for them the genes table
    must.
  - A stated table can be wrong: Prodigal-gv stated table 4 for both table-25 genomes. Where the genes table also
    gives one, the "must agree" rule of §5.4 refuses the genome.
- **One gene can span several CDS lines.**
  - NCBI and PGAP write a gene with a programmed frameshift as several CDS lines with one `ID` and
    `exception=ribosomal slippage`. PGAP did this for 32 of the 34 such genes here.
  - CDS lines are grouped by `ID`, in file order, and the protein is the translation of the joined parts.
- **`transl_except` is applied when translating.**
  - NCBI, PGAP and Bakta write `transl_except=(pos:…,aa:Sec)`, and gCompress translates that codon as `U`. Pyl
    would be `O`.
  - PGAP gave all 61 Sec codons; Bakta gave 4. Every other caller ends the gene at the UGA, or misses the short
    part before it.
  - No caller states a Pyl codon: PGAP writes the eight Pyl genes as pseudo CDS.
- **Pseudo CDS have no protein.** `pseudo=true` (NCBI, PGAP: 905 lines here) and Bakta's `pseudo=True` are kept in
  the GFF and in the gene FASTA, which PGAP's `annot_cds_from_genomic.fna` also does, but not in the protein FASTA.
  - A pseudo CDS may hold an internal stop.
  - It is not held to the stop-codon check.
- **Partial genes are marked five ways, or not at all.**
  - Prodigal writes `partial=xy`.
  - NCBI writes `partial=true` with `start_range` or `end_range`.
  - GeneMarkS-2 writes `<` or `>`, and MetaGeneAnnotator complete flags.
  - Bakta keeps edge genes only with `--partial`, and marks them `pseudo=True`, like real pseudogenes.
  - Prokka runs Prodigal with closed ends, so it calls no partial genes. Balrog and FragGeneScan mark none.
  - gCompress therefore derives the flag: a CDS that reaches a contig end with no start codon (or no stop codon)
    at that end is partial, whatever the attributes say. The attributes still come back as written.
- **Column 8 is not always the phase.** FragGeneScan writes its reading frame there: all 48,572 of its CDS are
  whole codons, yet 0, 1 and 2 each fill a third. As built, column 8 is read as the phase first. If the genome's
  CDS then fail the stop-codon check, and pass it with column 8 used only for a CDS partial at its 5' end, the
  genome is marked as writing a frame there (one bit). In NCBI's and PGAP's files a non-zero phase appears only on
  a CDS partial at its 5' end, on a later line of a joined gene, or on a pseudo CDS.
- **A CDS can cross the origin.** NCBI writes an end beyond the contig's length on a circular replicon (3 CDS
  here); the gene is the contig's tail followed by its head. Glimmer writes start > stop, which its converter
  turns into the same form.
- **`##FASTA` trailers** (Bakta, Prokka) hold the genome itself. gCompress does not store the trailer. It checks it
  base for base against the archived genome, a stronger same-FASTA check than coordinates allow. It stores the
  line width, whether headers are names or whole lines, and whether IUPAC codes other than N are written as N
  (Prokka does this), and writes the trailer back from the genome.

**Gene and protein FASTA.** PGAP, Bakta, Prokka and FragGeneScan write their own, and their headers can be rebuilt
from the GFF:

| Caller | Header | Line width | Holds |
|---|---|---|---|
| PGAP | `>lcl|<seqid>_cds_<locus_tag>_<n> [gene=…] [locus_tag=…] [protein=…] [protein_id=…] [location=…] [gbkey=CDS]`; proteins `_prot_` | 70 | CDS, pseudo CDS in the gene file |
| Bakta | `>locus_tag product` | one line | CDS and other features in `.ffn`, Sec as `U` in `.faa` |
| Prokka | `>locus_tag product` | 60 | CDS and RNA genes in `.ffn` |
| FragGeneScan | `>ID` | one line | CDS |

Each of these is a small header template per caller, recorded with the gene set. Callers that write no FASTA
(Balrog, and the three converted formats) get the Prodigal-style header `>{seqid}_{n} # start # end # strand #
ID=…`.

Proteins translated from the GFF and the genome, with the rules above, against the callers' own files:

| Caller | Proteins | Identical by plain translation | The rest |
|---|---|---|---|
| Prokka | 44,181 | all | |
| Bakta | 44,204 | 44,200 | 4 Sec proteins, identical once `transl_except` is applied |
| PGAP | 43,376 | 43,203 | 173, each explained by one rule below |
| FragGeneScan | 48,572 | 44,412 | all in table-4 and table-25 genomes |

PGAP's 173 differences:

- 108 are CDS lines of a joined frameshifted gene;
- 59 are Sec CDS with `transl_except`;
- 6 have an incomplete codon at a contig edge. NCBI translates such a codon when its first two bases fix the amino
  acid (`GC?` → A), and gCompress must do the same.

FragGeneScan knows only the standard code. In table-4 and table-25 genomes its genes end at UGA, which is not a
stop there, so the check below refuses those genomes: their genes were called with the wrong code.

As for the Prodigal profile (§4), when the genes table names the caller's FASTA files, gCompress compares them with
the files it rebuilds and refuses the genome on any difference.

**The same-FASTA check** is what such a GFF allows:

- seqids name the archive's contigs, by the first word of each FASTA header (every caller uses that);
- `##sequence-region` lengths, where given, match;
- coordinates lie within contigs, apart from the origin-crossing end above;
- a complete CDS ends in a stop codon of its table, except a pseudo CDS and a CDS line that is not the last part
  of its gene;
- a `##FASTA` trailer equals the genome.

The CDS's `transl_table` gives its table, or else the genes table. A CDS with neither is refused.

Built for NCBI's and PGAP's files on 2026-12-21 (§12), and for every other caller on 2026-12-22 (§13).

## 6. Commands

```
gcompress build  -g genomes.tsv --genes prodigal=genes.tsv [--gene-scores] -o r232.gcz
gcompress append r232.gcz -g new.tsv --genes prodigal=new_genes.tsv
gcompress build  -g genomes.tsv --genes ncbi=ncbi_genes.tsv --gene-profile ncbi -o r232.gcz
gcompress genes add  r232.gcz prodigal genes.tsv [--gene-scores] [--replace] [--refused FILE]
gcompress genes add  r232.gcz ncbi ncbi_genes.tsv --profile ncbi
gcompress genes drop r232.gcz prodigal [--list FILE]
gcompress extract r232.gcz --taxon g__Escherichia --files gff,genes,proteins -O out/
gcompress extract r232.gcz --genome GCF_000005845.2 --files proteins -c > ecoli.faa
```

- **Genes table**: tab-separated columns.
  - Required: accession and GFF path.
  - Optional: the translation table, and the gene and protein FASTA paths for the build check (§4); a sixth column
    for the transcripts (§16).
  - gzip and zstd inputs are read directly.
  - For GTDB, the table is made from `genome_dirs.tsv` (`<dir>/prodigal/<acc>_protein.gff.gz`), as
    `bench/genes/make_genes_table.py` does for the gene files.
- **`--profile`** says whose files a new set holds: `prodigal` (the default) or `ncbi` (§12). A set keeps the
  profile it was created with; adding files of another profile to it is refused.
- **`--gene-scores`** keeps Prodigal's scores. It applies when a set is created; adding to a set uses the set's
  choice, and giving the flag against a set without scores is an error.
- **`extract --files`** chooses what is written for each selected genome: `genome` (the default, as today), `gff`,
  `genes`, `proteins` and `transcripts` (§16), in any combination.
  - Gene files take GTDB's names: `<acc>_protein.gff`, `<acc>_protein.fna` and `<acc>_protein.faa`. A set of the
    `ncbi` profile takes NCBI's: `<acc>_genomic.gff`, `<acc>_cds_from_genomic.fna` and
    `<acc>_translated_cds.faa`. The genome stays `<acc>.fna`, as before.
  - `-O`, `--nested`, `--tar`, `-c`, `--gzip` and `--verify` work as they do for genomes; `-c` takes one kind
    of file at a time, and `--tag-headers` applies to the genome only.
  - So do the selections: `--taxon`, `--genome`, `--list`, `--where`, `--sql`.
- **`--set NAME`** picks the gene set when an archive has more than one.
- **`info`** lists the gene sets: genomes covered, genes, stored size, and whose files they are ("Prodigal's GFF,
  without its scores", "NCBI's GFF").
- **`list --columns`** and SQL gain `genes` (the count, or null; `genes_SET` when there are several sets).
- **`verify`** decodes every blob, checks it against the directory, rebuilds every genome's files and checks
  their checksum; `verify --quick` checks the blob checksums only.
- **Python**: `Archive.gene_sets`, and `Archive.gene_file(acc, "gff" | "genes" | "proteins", set=None)` returns a
  file's text. `Archive.genes(acc)`, one record per gene, is not built.

Selecting genes by content (one gene by ID, or genes by Pfam hit) is left for later. A single gene is cheap to
rebuild, since `extract --region` already decodes only up to a position.

## 7. Costs

### 7.1 Size

Stored bytes per gene from typed columns. The first table is the 2,000-genome sample (6,425,862 genes), each
column compressed separately, before the two refinements below:

| Part | xz -9e | zstd -19 |
|---|---|---|
| Coordinates: left-end gap, gene length, strand and partial, contig change | 1.96 | 2.21 |
| RBS motif and spacer | 0.52 | 0.64 |
| Scores, with `--gene-scores` (xz: `cscore` 2.08, `uscore` 1.23, `sscore` 0.66, `conf` 0.39, `rscore` 0.28, `tscore` 0.17, `score` 0.15, column 6 0.05) | 5.02 | 5.54 |
| Per genome (Model Data line, flags) | under 0.01 | under 0.01 |

Two refinements were measured on the 300-genome sample:

- Deriving the right end (§3) replaces the gene length with a start index on half the genes, which saves 0.8–0.9
  bytes per gene.
- Predicting `cscore` from gene length, with a slope fitted per genome, saves 0.30 bytes per gene when scores are
  kept.

With both applied:

| What is kept | Bytes per gene | R232 | On top of the 133 GB archive |
|---|---|---|---|
| **Default: coordinates, strands, RBS fields** | **1.7–1.9** | **5.1–5.8 GB** | **about 4%** |
| With `--gene-scores` | 6.4–7.2 | 19–22 GB | 15–16% |
| *As built (§11), 2,300 genomes:* | | | |
| Default | 1.57 | about 4.8 GB | 3.6% |
| With `--gene-scores` | 6.59 | about 20 GB | 15% |
| *For comparison:* | | | |
| GFF text, xz -9e | 25.9 | about 79 GB | |
| The gene FASTA files as a gCompress archive of their own (`bench/genes/`, 2026-12-20) | 50 | 151.9 GB | |
| The three gzipped files, as GTDB stores them | 547 | about 1.67 TB | |

The lower figure in each range is for an xz-class coder, the higher for zstd. The totals combine measured columns
with refinements measured on the smaller sample, so they are estimates.

With scores, the scores are three-quarters of the size. `cscore` and `uscore` look like noise to a general coder. A
context-mixing coder over the score columns, or predicting `conf` from `score` with a start weight fitted per
genome (exact for 72% of genes, within 0.01 for 99%), could take off a little more.

### 7.2 Time (estimates)

- **Adding R232's genes.**
  - Reading 901,341 GFF files (109 GB gzipped) from the NFS share takes about 1–2 hours. The other session's table
    of gene files needed 65 minutes just to look the files up.
  - Parsing and encoding the 0.74 TB of GFF text takes minutes on 64 threads.
  - The check of §5.4 also decodes each genome, which costs what `verify` does: 13 minutes.
  - In all, about 1.5–2.5 hours, almost all of it on NFS.
- **One genome's genes.** Decoding the genome, as `extract` does today: 0.1 s for a representative at the front of
  its pack, up to about 3 s at the end of a pooled pack. Then the gene blob (milliseconds to tens of milliseconds),
  and writing about 6 MB of text (milliseconds). GFF alone costs the same, since `start_type` and `gc_cont` come
  from the sequence.
- **Everything.** `extract --all --files proteins` writes 1.35 TB; with gene FASTA and GFF it is 5.35 TB. Like
  streaming all genomes, it is limited by writing, not by gCompress.

Storing `start_type` and `gc_cont` instead of deriving them (about 1 byte per gene more, 3 GB on R232) would let a
GFF-only query skip the genome. That is worth it only if GFF-only queries become common.

## 8. Building it

1. **Prodigal profile.** Built 2026-12-21 (§11).
   - Code: gene blobs, the gene set directory, `build`/`append --genes`, `genes add`/`drop`, `--gene-scores`,
     `extract --files`, `info`, `verify`, `subset` and `compact`.
   - R232: add the genes to the current archive, `bench/m5/r232_reps.gcz`, with `genes add` and no rebuild.
     Scores are left out, as by default. Record sizes and times in DESIGN.md.
2. **Generic profile** (§5.5). Built 2026-12-21 for NCBI's and PGAP's files (§12), tested on the 15 genomes of
   `bench/genecallers`. Still to build: FASTA header templates for Bakta, Prokka and FragGeneScan, `##FASTA`
   trailers, and the Prodigal profile's variants for Pyrodigal and Prodigal-gv (§5.5).
3. **Coder tuning** for the score columns, if they come into use.

Tests:

- the round trip on the 2,300 genomes of §9, with and without scores;
- hand-made GFFs for each rule's edge:
  - a gene at both contig ends, and a contig with no genes;
  - `-0.00`, tables 4 and 25, codons with N and IUPAC codes;
  - a whole-header `seqhdr`;
- each refusal of §5.4:
  - a contig renamed, removed or shortened;
  - a gene moved by one base;
  - a missing `transl_table`, and tables that disagree;
- `hostile.rs` mutations of gene blobs;
- `genes add` interrupted at each write.

Built: the round trip with and without scores, unit tests of the hand-made cases (a gene at a contig end, a minus
strand start index, `-0.00`, tables, a moved gene, no table, tables that disagree, a short contig), the refusals on
real files (a GFF of another genome, a GFF without `transl_table`), and `hostile.rs` mutations of gene blobs and
GFF text. Not built: a test that interrupts `genes add` at each write; the code shares `append`'s truncate-back
path.

Built for the generic profile:

- unit tests:
  - a hand-made genome with a Sec `transl_except`, a pseudo minus-strand CDS and an edited FASTA, which gives one
    correction;
  - NCBI's header habits;
  - a CDS across the origin, and two exceptions in one CDS;
  - each refusal of §12;
  - a line with more than ten attributes;
- `hostile.rs` mutations of generic gene blobs and of NCBI GFF text;
- a command-line test: `genes add --profile ncbi`, NCBI's file names on extract, and the refusals of
  `--gene-scores`, of a set's other profile, and of a CDS that does not end in a stop codon;
- the 45 files of the 15 PGAP runs, and the 45 of NCBI's own files, compared byte for byte, also after `subset` and
  `compact`.

## 9. Probes behind the numbers

Scripts and results are in `bench/genes_coords/`:

- `fetch.sh` copies a genome and its Prodigal files.
- `proto.py` checks which fields derive.
- `proto2.py` encodes to columns, rebuilds the three files with Prodigal's GC rule and compares them.
- `probe6.py` derives gene ends.
- `probe7.py` predicts `cscore` from length.
- `gcdiff.py` compares the gene's own GC with Prodigal's.
- `sizes.sh` compresses each column.
- `results.txt` holds every count and size quoted here.

Samples:

- 300 genomes drawn from `genome_dirs.tsv` with seed 7 (`sample300.txt`, 991,137 genes);
- 2,000 more with seed 11 (`sample2000.txt`, 6,425,862 genes).

The generic profile (§5.5) rests on `bench/genecallers/`: eleven callers on 15 genomes chosen for tables 4, 11
and 25, a draft, Sec, Pyl and frameshifts. Its `README.md` has the findings and `compare.md` the full counts.

All 2,300 run Prodigal in single mode: 2,285 on table 11, 14 on table 4 and one on table 25. Every contig's Model
Data line states its table. 554 genomes have ambiguous codons (46,135 protein lines with `X`), and 8% of genes are
partial. With Prodigal's GC rule, the GFF, gene FASTA and protein FASTA rebuilt from the columns and the genome
matched the originals byte for byte in every genome. That shows the only differences in the design's output are
the two deliberate ones: `gc_cont`, and scores when they are not kept.

## 10. Decisions (2026-12-21)

1. **Scores** are not stored by default. `--gene-scores` stores them.
2. **File names** are GTDB's: `<acc>_protein.gff`, `<acc>_protein.fna`, `<acc>_protein.faa`.
3. **Genes that don't fit the genome are refused.** No verbatim fallback, and no `--strict-genes` flag: matching
   the archive's genomic FASTA is a requirement. One failing genome stops the whole command, which writes nothing
   (later, `--skip-refused` stores the others instead: §14).
4. **The R232 archive.** Genes are added to the current archive.
5. **Gene GC** is computed from the gene, not copied from Prodigal (later, `extract --caller-gc` writes the
   caller's: §14).
6. **The translation table** must be stated in the GFF or in the genes table; gCompress never assumes one.

## 11. As built (2026-12-21)

On the 2,300 genomes of §9 (7,416,999 genes), in an archive of 1.10 GB built from them, on 64 threads:

| | Without scores | With `--gene-scores` |
|---|---|---|
| Stored | 11.65 MB in 35 blobs | 48.89 MB in 35 blobs |
| Bytes per gene | **1.57** | **6.59** |
| `genes add` (reading three gzipped files per genome from NFS, checking all three) | 21 s, 11.4 GB peak | 25 s |
| Rebuilt files that differ from GTDB's, `gc_cont` aside | 0 of 6,900 | 0 of 6,900 |

- `gc_cont` differs for 2,016,765 genes (27.2%), as §4 predicts.
- `extract --all --files gff,genes,proteins` writes 6,900 files, 12.3 GB, in 18.7 s with `--verify`.
- `verify` rebuilds the genes of all 2,300 genomes and checks their checksums in 18.5 s.
- A genes add of 20 genomes, which hits 15 packs, costs 2.02 bytes per gene: small blobs compress less well. Adding
  genes for a whole pack at once is best, as for R232.
- The R232 run is recorded in DESIGN.md §24.

## 12. The generic profile as built, for NCBI and PGAP (2026-12-21)

`genes add --profile ncbi` (code `gff.rs`, gene blob version 2, profile 2) keeps any GFF3 file and rebuilds NCBI's
gene and protein FASTA files from it.

**The GFF** is stored line by line, so it comes back exactly.

- A line with 9 tab-separated fields whose first is a contig name is a feature; any other line (comments,
  directives, `###`) is kept as text.
- Each feature is split into columns, each compressed with zstd -19 (what they hold was changed in §17):
  - the contig, as a change from the line before;
  - the start, as a gap from the line before on the same contig;
  - a shape: source, type, strand, phase and the attribute keys in order, coded as an index into a dictionary;
  - the score, as text;
  - one column per attribute key for the values.
- The end of a gene, CDS or pseudogene line is predicted from the genome where it can be: on the plus strand, the
  k-th in-frame stop codon after the start; on the minus strand, the k-th in-frame start codon before the next
  stop. Only k is stored, else the length. This saves 1.4 bytes per gene for PGAP.
- A value is replaced by a one-byte marker when it is:
  - the line's locus tag (or contains it), or the coordinates `seqid:start..end`;
  - the locus tag after or equal to the one before (`_00005`, `_00010`, …);
  - equal to an earlier value on the same line (`Name` and `protein_id`), or to the last value of the same key;
  - an `Ontology_term` that lists the GO IDs of the line's `go_process`, `go_function` and `go_component`, in that
    order (held for all 35,500 lines checked).

  These markers took PGAP from 17.6 to 13.8 bytes per gene.

**The FASTA files** follow NCBI's rules, checked on every record of the 30 sets of files:

- one record per CDS `ID`, in order of the first line, except that a CDS across the origin comes first on its
  contig. NCBI orders by the lowest base.
- The header is `lcl|<seqid>_cds_<protein_id or locus tag>_<n>` followed by:
  - `[gene=]`, `[locus_tag=]`, `[db_xref=]`, `[protein=product]`;
  - `[pseudo=true]`, `[partial=]`;
  - `[exception=]`;
  - `[transl_except=(pos:…,aa:…)]`, with positions counted from the CDS's 5' end;
  - `[frame=]` when the phase is not 0;
  - `[protein_id=]`;
  - `[location=]`, with `<`, `>`, `join` and `complement`;
  - `[gbkey=CDS]`.

  Values are percent-decoded. The protein file has `_prot_` for `_cds_`.
- Three habits differ between PGAP's own output and NCBI's published files. They are one byte per genome, chosen at
  `genes add` as the choice that fits the FASTA files given (PGAP's when none are given):
  - `db_xref`: the CDS's own cross-references, that is its `Dbxref` without GenBank and NCBI_GP and without its
    gene's; failing that, those it shares with its gene;
  - `partial=5'`, `3'` or `5',3'` on partial pseudo CDS;
  - an empty key for a pseudo CDS without `protein_id` in GenBank (GCA) files.
- The gene sequence is the joined parts, reverse-complemented on the minus strand (IUPAC codes too), without the
  bases the phase skips.
- The protein:
  - an ambiguous codon is the amino acid all its readings share, else X;
  - a last incomplete codon is translated when its two bases fix the amino acid;
  - the first residue of a CDS complete at its 5' end is M; for a pseudo CDS, only if its codon is a start codon
    of the table, else `-`;
  - `transl_except` gives U (Sec), O (Pyl) and others;
  - one stop at the end is dropped.
- Pseudo CDS are in both files. Lines are 70 wide, as stored per genome.

Where a record does not follow the rules, its difference is stored as a correction (prefix length, suffix length,
middle bytes). None were needed on these 30 sets of files.

**Refused**:

- a seqid that is not a contig of the genome;
- a `##sequence-region` of another length;
- coordinates outside the contig, apart from an end beyond it on a CDS across the origin, or parts beyond it where the
  GFF says `Is_circular=true` (§16);
- a CDS whose lines lie on different contigs or strands;
- a CDS without a translation table (one that states another than the genes table was refused until §16);
- a CDS that does not end in a stop codon of its table, unless it is a pseudo CDS, partial at its 3' end
  (`end_range`, or a 3' end within two codons of the contig's end, §13), or not the last part of its gene;
- a `##FASTA` section that is not the genome (supported since §13);
- gene or protein FASTA files with another number of records than the GFF has CDS.

**Measured** on the 15 genomes of `bench/genecallers`:

| Files | Genes | Stored | Bytes per gene | GFF alone, xz -9e | The three files gzipped (PGAP: gzip -9; NCBI: as downloaded) |
|---|---|---|---|---|---|
| PGAP 2026-06-18 build 8602, run here | 44,227 | 609.6 kB | **13.78** | 33.2 | 632 |
| NCBI's own, downloaded 2026-12-21 (RefSeq and GenBank) | 43,904 | 1.14 MB | **26.02** | 43.6 | 650 |

- All 45 files of each set came back byte for byte after `extract --files gff,genes,proteins`, and again after
  `subset` and `compact`. `verify` passed.
- Every one of the 87,808 FASTA records in NCBI's own files was rebuilt by rule.
- Adding a set of 15 genomes takes 6–10 s on 16 threads, most of it spent reading and checking the FASTA files.
- NCBI's files cost more than PGAP's for their extra attributes. `Dbxref` takes 6.5 bytes per gene: it repeats the
  protein ID and the gene's `GeneID`, which markers could take out.

**Other callers' GFF files** stored with this profile, to check that any GFF3 comes back:

| Caller | Result |
|---|---|
| GeneMarkS-2 (converted), Glimmer3 (converted), Prodigal-gv, Pyrodigal | stored, every GFF back byte for byte: 5.0, 5.3, 16.5 and 17.0 bytes per gene, against 10.7, 9.5, 26.3 and 26.4 for `xz -9e` |
| MetaGeneAnnotator (converted), FragGeneScan | refused in table-4 and table-25 genomes: their genes end at UGA, which is not a stop there |
| Balrog | refused in one genome: a gene ends 2 bases past its contig |
| Bakta, Prokka | refused: `##FASTA` section |

Their FASTA files would come back in NCBI's form, not the caller's; the header templates of §5.5 are not built.
The Prodigal profile stays the one for Prodigal's own files: it keeps them in 1.57 bytes per gene. §13 replaces
this table.

## 13. Every caller (2026-12-22)

**Pyrodigal and Prodigal-gv** go in the Prodigal profile, with the variants of §5.5 as per-genome flags. A gene blob
that has a genome using one is version 3, which older builds refuse; blobs without them stay version 1, so R232's
are unchanged. One more flag (bit 4) marks a genome stored with CRLF line ends: Prodigal keeps the `\r` of each
header line in `seqhdr` (not in the sequence name), and a blob with such a genome is version 5. A contig whose header
line has no name is `Prodigal_Seq_<n>` to Prodigal and Prodigal-gv and empty to Pyrodigal; the source tells them
apart, so it needs no flag.

**Genetic codes and gene GC (2026-12-22).** gCompress translates with all 27 of NCBI's tables, with their start and
stop codons, pinned by a test against NCBI's page. Prodigal 2.6.3 differs from NCBI in three: table 10 (TGA is W, NCBI
C), 16 (TAG a stop, NCBI L) and 24 (AGA and AGG R, NCBI S and K; TGA ends a gene, NCBI W); gCompress follows NCBI and
says so when Prodigal's files for these tables are added. Each gene's `gc_cont` is checked against the stored genome
as its caller computes it: Prodigal 2.6.3 and Pyrodigal count a minus-strand gene's GC from its stop codon and each
later codon's bases two positions on (past the contig's end as A or T), and N or IUPAC letters as G or C; Prodigal-gv
counts the gene's own bases. This matched every one of 991,137 genes of 300 R232 genomes. The files gCompress writes
still give each gene its own GC, as before, so stored checksums are unchanged. Neither caller states a table that the genes table must supply: Prodigal-gv's per-contig
`transl_table` and `genetic_code` are both checked.

**`--profile gff`** (gene blob version 4, profile 3) keeps any other caller's files. The GFF is stored as in §12, and
the gene and protein FASTA are rebuilt in one of four forms, one byte per genome:

| Form | Header | Gene FASTA holds | Protein | Line width |
|---|---|---|---|---|
| NCBI | §12 | CDS | §12 | 70 |
| locus (Bakta, Prokka) | `>locus_tag product`, or `ID` where there is no locus tag; product percent-decoded | CDS and the feature types the caller's file holds (tRNA, rRNA, ncRNA, …), in GFF order | first residue M when its codon is ATG, GTG or TTG; `transl_except` applied; final stop dropped | stored per genome |
| ID (FragGeneScan) | `>ID` | CDS | as locus | stored |
| Prodigal-style (callers with no FASTA) | `>{seqid}_{n} # start # end # strand # attributes` | CDS | as locus, final stop kept | 70 and 60 |

- With the caller's FASTA files, gCompress tries every form and keeps the one whose headers miss the fewest records;
  the feature types of the locus form are read from the given gene FASTA. Without them, the form is guessed from
  the GFF: Bakta's `# Annotated with Bakta` comment, Prokka's `Prodigal:` source on every CDS with a locus tag,
  FragGeneScan's `FGS` source, else Prodigal-style.
- Records in another order than the rule's (FragGeneScan writes them across contigs out of order) store the order
  as a permutation, one column for the whole blob.
- Records that still differ store a correction, as in §12.
- A 3' end within two codons of the contig's end counts as cut off: FragGeneScan ends such a gene one codon short.
  A gene that runs 1 or 2 bases past its contig is refused with that reason.

**Measured** on the 15 genomes of `bench/genecallers`, each caller's files with its FASTA files given where it
writes them, the table given where the GFF states none:

| Caller | Genomes stored | Genes | Bytes per gene | GFF alone, xz -9e | Corrections |
|---|---|---|---|---|---|
| Pyrodigal (Prodigal profile) | 15 | 44,317 | **1.93** (7.20 with scores) | | |
| Prodigal-gv (Prodigal profile) | 15 | 44,325 | **1.93** (7.58 with scores) | | |
| Bakta | 15 | 44,211 | **9.99** | 19.7 | 1 of 88,422 records |
| Prokka | 15 | 44,181 | **9.25** | 16.2 | 7 of 88,362 |
| FragGeneScan | 11 (table 11 only) | 42,561 | **7.10** | 8.3 | 3 of 85,122 |
| Balrog | 14 | 42,684 | **1.87** | 4.4 | |
| Glimmer3 (converted) | 15 | 47,316 | **5.26** | 9.5 | |
| MetaGeneAnnotator (converted) | 11 (table 11 only) | 40,856 | **14.16** | 19.6 | |
| GeneMarkS-2 (converted) | 15 | 44,108 | **5.08** | 10.7 | |
| PGAP (`--profile ncbi`) | 15 | 44,227 | 13.81 | 33.2 | 0 |
| NCBI (`--profile ncbi`) | 15 | 43,897 | 26.07 | 43.6 | 0 |

- `extract --files gff,genes,proteins --verify` gave back every file given, byte for byte: GFF (with its `##FASTA`
  section), gene and protein FASTA. `verify` passed on every archive.
- Bakta's and Prokka's GFF sizes leave out the genome in their `##FASTA` section, which gCompress does not store.
- Without the caller's FASTA files, the guessed form gave back 29 of Bakta's 30 FASTA files, 27 of Prokka's 30 and
  15 of FragGeneScan's 22: what differs is the records the corrections and the stored order fix.
- Refused, as they should be: FragGeneScan and MetaGeneAnnotator in the 4 table-4 and table-25 genomes (their genes
  end at UGA, which is not a stop there), and Balrog in one genome, whose gene ends 2 bases past its contig.
- Blobs written by the previous build (version 2, `--profile ncbi`) read and verify unchanged; that build refuses
  the new profile ("unknown profile 3").

## 14. Second review: faster genes, the caller's GC, skipping refused genomes (2026-12-22)

**Faster genes (review E5).** Codons are read through 256-entry tables: a base's index in TCAG order, its
complement, and each byte as Prodigal reads it (`contigs_of`). A minus-strand codon is indexed without building
it, since in TCAG order a base's complement is its index with bit 1 flipped. The stored format and every file
written are unchanged: all 8,709 files of the subset below are the same as before, and the format fixture
(`tests/format.rs`) still decodes to its MD5s.

Measured on the 2,903 Helicobacter genomes of `r232_reps.gcz` (`subset --taxon g__Helicobacter`, 12 packs, 4.55
million genes without scores), 16 threads, the two binaries run alternately, 2–4 runs each:

| | CPU before | CPU after | Wall before | Wall after |
|---|---|---|---|---|
| `verify` | 96–99 s | 46–47 s | 8.2–9.1 s | 6.8–7.1 s |
| `extract --files gff,genes,proteins --tar` | 96 s | 43–45 s | 7.2–7.6 s | 6.2–6.5 s |
| `extract --files gff` | 68–72 s | 38–40 s | 5.7–7.0 s | 6.1–6.2 s |
| `extract --files proteins` | 95–97 s | 41–43 s | 7.3–8.2 s | 6.0–6.4 s |
| `genes add` (GFF only, from NFS) | 168 s | 90–91 s | 13.7–13.9 s | 9.9–10.0 s |
| for comparison: `extract --null` (genomes only) | 20–21 s | 20 s | 5.6–5.8 s | 5.7 s |

The genes' own share of CPU time fell 2.3–2.9 times. Wall times are now within 0.5–1.4 s of decoding the genomes
alone, which bounds them.

**The caller's gene GC (U3).** `extract --caller-gc` (and `gene_file(..., caller_gc=True)` in Python) writes each
gene's `gc_cont` by the caller's rule (`caller_gc`, the one `genes add` checks against): Prodigal's and
Pyrodigal's window on the − strand, the gene's own bases for Prodigal-gv. Nothing more is stored. With
`--verify`, the files are first rebuilt as stored and checked, then written again with the caller's GC.
- For the 2,903 Helicobacter genomes, kept without scores, all 2,903 gene FASTA and protein files are GTDB's byte
  for byte, and so are the GFF files once GTDB's scores are taken out.
- For one genome kept with `--gene-scores`, the three files are those of Prodigal 2.6.3, Pyrodigal 3.7.1 and
  Prodigal-gv 2.11.0 byte for byte. Without the option, Prodigal's and Pyrodigal's GFF differ (in `gc_cont`) and
  Prodigal-gv's does not, as its rule is gCompress's.

**Skipping refused genomes (U2).** `genes add --skip-refused` stores the genes of the genomes that fit and skips
the others, which are listed (`--refused` writes them all with their reasons). A pack whose genomes are all
refused gets no blob; a run in which every genome is refused writes nothing, as before. With `--replace`, a
refused genome keeps its old genes. Without the option, the first refusal is now logged when it happens, not only
at the end, and the error says the genes were "refused" with each reason (a missing file, for example) rather
than that they "do not fit". On the Helicobacter subset with one empty GFF and one missing file: without the
option, both are reported and the archive is unchanged; with it, 2,901 genomes' genes are stored in 9.2 s and
`verify` passes.

## 15. Third review: GFF files that gave wrong genes (2026-12-22)

Six kinds of GFF that were stored without a word are now refused by the `gff` and `ncbi` profiles, and one that
was refused is taken ([REVIEW.md](REVIEW.md) §10.1). No stored set changes, and the stored format is the same.

- **A wrong translation table (B58).** Only the last codon of a CDS was checked. A genome is now refused when at
  least 5 of its CDS, and more than 5% of them, have a stop codon inside (`transl_except` and pseudogenes aside).
  Bakta's genes for the four genomes of `bench/genecallers` that use tables 4 and 25, given table 11, had one in
  3,022 of 3,621 proteins. With the right tables, the files of Bakta, Prokka, PGAP, Balrog, Glimmer3, GeneMarkS-2,
  FragGeneScan and MetaGeneAnnotator give the same number of genes as before the check. It cannot tell for the last
  two in such genomes, whose genes end at UGA.
- **A CDS across the origin written as two lines (B59).** Its parts were joined in ascending order, tail first. It
  is refused, with the advice to write it as one line that ends past the sequence's end, which was always right.
- **A feature line that does not have 9 columns (B63)** was kept as a comment, and its gene lost.
- **Complete genes that share an ID.** Lines of one ID are the parts of one CDS, so two genes given the same ID became
  one. They are refused when every part is a gene by itself, from start codon to stop codon. An ID used again on
  another sequence or strand (a caller that numbers genes anew on each contig) was refused already; the error now
  says that the ID is reused, and where. IDs are compared within a genome only: two genomes may both have a
  `contig_1_1`. `extract -c` with the genes or proteins of several genomes warns that names may repeat, unless
  `--tag-headers` is given.
- **Genes that add up to more than 16 times the genome (B69)** are refused, in the Prodigal profile too: written out,
  they would take memory without bound.
- **CRLF line ends** were refused already and are now named as the reason, where the error was about the translation table.
- **gCompress's own Prodigal GFF from a set without scores (B62)** can be added to a set without scores: column 6
  is `.` and the attributes end at `gc_cont`. The three files come back as they were extracted.

A gene or protein FASTA whose sequences are mostly not those of the genes, as another genome's would be, is still
stored as corrections, and `genes add` now warns and names the genomes.

Rendering is faster in all profiles (E16): GFF alone no longer copies each gene, proteins are translated in place
on either strand, and the generic profile uses the Prodigal profile's codon table.

## 16. Eukaryotes: introns, transcripts and two genetic codes in one genome (2026-12-30)

Tested on the RefSeq fungi of NCBI release 237: 674 assemblies, of which 673 have a GFF. NCBI's `_genomic.gff`,
`_cds_from_genomic.fna`, `_translated_cds.faa` and `_rna_from_genomic.fna` were compared with what gCompress writes.

**What did not work before, and does now:**

- **Two genetic codes in one genome.** NCBI states `transl_table` only where it is not 1, as on mitochondrial genes, and a table
  given in the genes table was refused if a CDS stated another. The table given is now for CDS that state none. No table is ever assumed.
- **Transcripts.** `--files transcripts` writes what NCBI calls `rna_from_genomic.fna`: the joined exons of each transcript.
  A sixth column of the genes table gives the file to check against. mRNAs with neither `transcript_id`, `product` nor a partial
  end are left out, as NCBI does.
- **The headers of the files NCBI publishes**, which differ from PGAP's (`STYLE_SITE`): `[partial=]` on any CDS cut off anywhere but at its
  sequence's end, `[frame=]` where the phase is not 0, `[pseudogene=]`, and `db_xref` with the GeneID last. Records are ordered by contig, start,
  and longest first. Lines are 80 wide. The residues B, Z and J stand for codons with two readings, and no start is looked for in a
  CDS whose phase is not 0.
- **A CDS partial at a sequence's first base** could be taken for one written in two lines across the origin (GCF_002117355.1).
- **An exon wholly past the end of a circular sequence** (GCF_015533775.1, a mitochondrion) was refused. It is accepted if the GFF has
  `Is_circular=true` for that sequence.

Where NCBI's own order or records follow no rule, the order is stored, or a correction, but only if its files are given.
PGAP's own output keeps its form.

**Result**:

| | From the GFF alone | With NCBI's three FASTA files given |
|---|---|---|
| Genomes stored | 673 of 673 | 673 of 673 |
| CDS | 7,024,297 | 7,024,297 |
| Stored, before §17 | 440.86 MB, 62.76 bytes per CDS | 440.92 MB, 62.77 |
| Stored, with §17 | 149.88 MB, 21.34 bytes per CDS | 149.94 MB, 21.35 |
| GFF byte for byte | 673 | 673 |
| Gene and protein files byte for byte | 456 | 673 |
| CDS or protein sequences that differ | 0 | 0 |
| CDS headers that differ | 5,735 (0.08%) | 0 |
| Transcript file byte for byte | 399 | 673 |
| Transcripts that differ, or that are missing | 14,967 and 327 of 7.09 million | 0 |

Of the differing headers, 5,158 (and 7,528 of the transcripts') are of *S. pombe*, whose `db_xref` also shows the references a CDS shares with
its gene. Most others are a product name that ends in a blank, or partial ends of one base, which NCBI writes in two ways.
The 19,910 corrections of the second set are of these.

On the 15 genomes of §12 nothing changed for PGAP's files (all 45 byte for byte).

## 17. What the lines of a gene say of each other (2026-12-30)

Of the 62.75 bytes per CDS of the fungi, `Dbxref` took 12.5, `ID` 9.1, starts 9.0, lengths 9.0, `Name` 4.3, `start_range` and
`end_range` 3.6, `Parent` 2.7. Most of it was said twice or more: the parts of a CDS are its exons, bar the untranslated
ends; an accession is in the `ID`, `Parent`, `Name` and `Dbxref` of up to a dozen lines; the ranges repeat the coordinates;
exons are numbered in order. Blobs of version 6 store what the lines before do not tell. `Relations` in `gff.rs` holds what
they tell, and the encoder and the decoder take the same steps through it, the coordinates by one function for both.

- **Coordinates.** A line whose `Parent` has been seen on its sequence goes by the parent's; any other goes by the end of the
  line without a parent before it.
  - An exon, a UTR or an intron: the gap to the part of its type before it, and whether it goes on to the parent's end, or else its
    length. On the minus strand the parts may run either way, and the direction of the last gene is taken.
  - A CDS part, if the parent has exons: how many exons on from the last part's, and what it leaves out of the exon at each end.
  - Any other line: its distance from the parent's two ends.
- **Strand and phase**, in the shape, have a mark for "the parent's" and "as follows from the part before".
- **Values** have markers for the accession of the last transcript and of the last protein, the last GeneID, the line's start and
  end, the digits of its locus tag, and its count among its siblings.
- **New accessions, GeneIDs and locus tags** are steps from the last number after the same text, if the step is below 2^20. A
  protein's step is stored as what it differs from its transcript's. The WP_ accessions of prokaryotes have no order and stay
  text, which the related genomes in a pack repeat.
- **A value formed as on the last line of its kind** (type and key; the later parts of a CDS are a kind of their own) is one byte,
  whatever form that is.

Each genome's head states how many values it has in the columns whose use depends on this. Every genome is read back from its columns
when it is added, and compared, as before.

| Files | Genomes | Before | Now | |
|---|---|---|---|---|
| RefSeq fungi | 673 | 62.76 | **21.34** | −66% |
| NCBI, *E. coli* (100 RefSeq, 100 GenBank) in one pack | 200 | 8.93 | **5.37** | −40% |
| NCBI, §12 | 15 | 26.10 | **18.25** | −30% |
| PGAP | 15 | 13.78 | **12.73** | −8% |
| Glimmer3 | 15 | 5.27 | 4.04 | −23% |
| Balrog | 14 | 1.87 | 1.54 | −18% |
| GeneMarkS-2 | 15 | 5.01 | 4.29 | −14% |
| MetaGeneAnnotator, FragGeneScan, Pyrodigal | 11–15 | 14.16, 7.11, 16.98 | 13.47, 6.78, 16.19 | −5% |
| Bakta, Prokka, Prodigal-gv | 15 | 10.01, 9.25, 16.45 | 9.67, 8.91, 16.03 | −3 to −4% |

(Bytes per CDS. Pyrodigal and Prodigal-gv with `--profile gff`; the `prodigal` profile, which is not touched, stores them in 1.93.)

Adding the fungi takes 106 s instead of 153 s, as there is less to compress, in the same memory. Writing the GFF files takes as long as
before for the fungi and less for *E. coli* (14.5 s instead of 17.4 s on one thread).

Blobs of versions 2 and 4 are still read; `tests/data/genes_v4.gcz` holds one, and `genes_v6.gcz` one of the new form. Damaged blobs
were tried 720,000 times (`fuzz_gff`, 48 seeds) without a panic. That found a line whose end lies before its start past the end of a
circular sequence, which the parser now refuses too.

What is left of the fungi's 21.3 bytes is mostly what a gene has of its own: exon lengths 2.7 and introns 2.3, `product` 2.2, `Dbxref`
1.9 (InterPro and the like), `Note` 1.8, the genes' starts and lengths 2.8, the shapes 1.1, and the four kinds of steps 2.5.
