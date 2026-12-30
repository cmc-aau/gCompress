# Genes

An archive can hold the genes called on its genomes. They are stored as coordinates: the gene and protein sequences are
cut from the genome and translated when asked for. The 3.04 billion genes that Prodigal predicts in GTDB R232 take
2.87 GB, or 0.95 bytes per gene, which adds 2.2% to the archive.

## Adding genes

```bash
gcompress genes add collection.gcz prodigal genes.tsv
gcompress build -g genomes.tsv -o collection.gcz --genes prodigal=genes.tsv
```

`prodigal` is the name of the *gene set*, which is your choice. An archive can hold several sets, and not every genome
needs genes. The genes table is tab-separated:

| Column | Contents |
|---|---|
| 1 | the genome's name |
| 2 | its GFF file: plain, gzip or zstd |
| 3 | optional: the translation table, for coding sequences whose GFF line states none |
| 4, 5 | optional: the gene and the protein FASTA files, which are then checked against what gCompress would write |
| 6 | optional: the transcript FASTA file, checked likewise (not for the `prodigal` profile) |

`--profile` (`--gene-profile` of `build` and `append`) says what the GFF files are:

| Profile | For |
|---|---|
| `prodigal` | Prodigal, Pyrodigal and Prodigal-gv (the default) |
| `ncbi` | GFF files from NCBI: RefSeq, GenBank and PGAP |
| `gff` | any other GFF3, such as from Bakta, Prokka or FragGeneScan |

Genes must have been called on the genome as it is stored. Every contig, start and stop is checked, and so is the GC
content of each gene. If the genes of any genome do not fit, nothing is written, and `--refused FILE` lists them all
with the reason. `--skip-refused` stores the others.

If genes are given to `build` and refused, the new archive is kept without them as `NAME.without-genes.gcz`, and an archive that was
at the output path is left as it was. Correct the genes, and add them with `genes add`. With `append --genes`, the genomes are
added and the genes are not.

### Translation tables

Proteins are translated with [NCBI's genetic codes](https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi), tables 1–6, 9–16
and 21–33. The table must be stated, by the GFF file as Prodigal does, or by the third column; gCompress never assumes one. A
coding sequence that states its own table keeps it, whatever the third column says. So for a fungus, give table 1 (or 12 or
26 for the yeasts that use them): NCBI's GFF files state a table only where it is not 1, as for the genes of mitochondria.

Prodigal 2.6.3 has three tables wrong: TGA is W in its table 10 (NCBI: C), TAG is a stop in its table 16 (NCBI: L), and its table 24
reads AGA and AGG as R (NCBI: S and K) and TGA as a stop (NCBI: W). For tables 10 and 16, a GFF file is stored with a warning, and
Prodigal's protein file is refused. Its genes of table 24 are refused. GFF files of
versions before 2.6.3 are stored with a warning, as a few proteins of genes cut off at their start may differ.

### Eukaryotes

Genes with introns, several transcripts of one gene, exons and non-coding RNAs are stored from GFF files of NCBI
(`--profile ncbi`) or any other source (`--profile gff`). The coding sequence is joined from its parts, and so is each transcript from
its exons. This was tested on all 673 fungal genomes of RefSeq with an annotation (7.0 million coding sequences):

* every GFF file came back byte for byte;
* every coding sequence and protein sequence was written from the GFF file and the genome alone as in NCBI's files;
* with NCBI's `cds_from_genomic`, `translated_cds` and `rna_from_genomic` files in columns 4 to 6 of the genes table, these came
  back byte for byte too. Without them, 456 of the 673 genomes still give NCBI's gene and protein files exactly. In the others, 0.08% of
  the headers differ, nearly all in the cross-references of one genome (*Schizosaccharomyces pombe*), or a few records come in another
  order. Of the transcripts, 0.2% differ or are missing.

They took 21 bytes per gene. Prokaryotic genes from NCBI take 18 for unrelated genomes, and 5 for 200 of *E. coli*.

## Extracting genes

```bash
gcompress extract collection.gcz --taxon g__Escherichia --files gff,proteins -O out/
gcompress extract collection.gcz --genome GCF_000005845.2 --files proteins -c > ecoli.faa
```

`--files` takes any of `genome`, `gff`, `genes`, `proteins` and `transcripts`. For the `prodigal` profile the files are named
`NAME_protein.gff`, `NAME_protein.fna` and `NAME_protein.faa`, as GTDB names them.

For the other two profiles:

| `--files` | `ncbi` | `gff` |
|---|---|---|
| `gff` | `NAME_genomic.gff` | `NAME.gff` |
| `genes` | `NAME_cds_from_genomic.fna` | `NAME.ffn` |
| `proteins` | `NAME_translated_cds.faa` | `NAME.faa` |
| `transcripts` | `NAME_rna_from_genomic.fna` | `NAME.transcripts.fna` |

`transcripts` writes the sequence of every mRNA, tRNA, rRNA and other RNA of the GFF file, with its introns removed. Prodigal
predicts no transcripts, so its gene sets have none.

The files of the `prodigal` profile are Prodigal's byte for byte, with two differences:

* `gc_cont` is the GC content of the gene itself, where Prodigal reports that of a neighbouring window.
  `--caller-gc` writes Prodigal's value.
* The scores are left out, unless the set was created with `--gene-scores`. Keeping them takes four times the space.

`list --columns accession,genes` shows the number of genes of each genome, and `genes` is a column for `--where` and
SQL. Genomes without genes are skipped and counted; `--require-genes` makes that an error. `--set NAME` picks a gene set if the
archive has several.

With `-c`, several genomes follow each other in one stream. Names of genes are unique only within a genome (`contig_1_1` may be in
many), so use `--tar` or `--tag-headers` to keep them apart.

## Removing genes

```bash
gcompress genes drop collection.gcz prodigal                          # the whole set
gcompress genes drop collection.gcz prodigal --list accessions.txt    # those of some genomes
```

The space is reclaimed by [`compact`](updating.md#compact-and-subset).
