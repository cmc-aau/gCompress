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
| 3 | optional: the translation table |
| 4, 5 | optional: the gene and the protein FASTA files, which are then checked against what gCompress would write |

`--profile` (`--gene-profile` of `build` and `append`) says what the GFF files are:

| Profile | For |
|---|---|
| `prodigal` | Prodigal, Pyrodigal and Prodigal-gv (the default) |
| `ncbi` | GFF files from NCBI: RefSeq, GenBank and PGAP |
| `gff` | any other GFF3, such as from Bakta, Prokka or FragGeneScan |

Genes must have been called on the genome as it is stored. Every contig, start and stop is checked, and so is the GC
content of each gene. If the genes of any genome do not fit, nothing is written, and `--refused FILE` lists them all
with the reason. `--skip-refused` stores the others.

## Extracting genes

```bash
gcompress extract collection.gcz --taxon g__Escherichia --files gff,proteins -O out/
gcompress extract collection.gcz --genome GCF_000005845.2 --files proteins -c > ecoli.faa
```

`--files` takes any of `genome`, `gff`, `genes` and `proteins`. For the `prodigal` profile the files are named
`NAME_protein.gff`, `NAME_protein.fna` and `NAME_protein.faa`, as GTDB names them.

They are Prodigal's files byte for byte, with two differences:

* `gc_cont` is the GC content of the gene itself, where Prodigal reports that of a neighbouring window.
  `--caller-gc` writes Prodigal's value.
* The scores are left out, unless the set was created with `--gene-scores`. Keeping them takes four times the space.

`list --columns accession,genes` shows the number of genes of each genome, and `genes` is a column for `--where` and
SQL.

## Removing genes

```bash
gcompress genes drop collection.gcz prodigal                          # the whole set
gcompress genes drop collection.gcz prodigal --list accessions.txt    # those of some genomes
```

The space is reclaimed by [`compact`](updating.md#compact-and-subset).
