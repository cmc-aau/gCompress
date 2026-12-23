# Your own genomes

## The genome table

`build` reads a tab-separated table with one genome per line:

| Column | Contents |
|---|---|
| 1 | Accession, or any other unique name without spaces or slashes |
| 2 | Path of the FASTA file: plain, gzip or zstd |
| 3 | Taxonomy: a lineage with `;` between its names, or empty |
| 4 | Optional: genome size in bases, which saves looking it up in the file |

For example:

```text
accession	path	taxonomy
GCF_000005845.2	/data/GCF_000005845.2_genomic.fna.gz	d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;f__Enterobacteriaceae;g__Escherichia;s__Escherichia coli
mouse-gut.bin.12	/data/bins/mouse-gut.bin.12.fna	d__Bacteria;p__Bacteroidota
sample7	/data/sample7.fna.zst	
```

A header row is skipped if its first column is `accession`. Blank lines and lines that start with `#` are skipped too.

**Names** are stored as given, and every other file given to gCompress (orders, lists, metadata, genes, trees) must
name the genome the same way.

**Taxonomy** decides which genomes are compressed together. Genomes with the same lineage share a pack, and small groups
share one with their neighbours in lineage order. Any lineage works, with rank prefixes or without. See
[](../using/taxonomy.md).

## Genomes without a taxonomy

Leave the third column empty. Similar genomes are then stored together only if an order says so, and `order` works one
out from the genomes themselves:

```bash
gcompress order -g genomes.tsv -o order.txt
gcompress build -g genomes.tsv --order order.txt --max-pack-bases 250000000 -o mine.gcz
```

Without a taxonomy all genomes form one group, which is cut into packs of 2 billion bases unless `--max-pack-bases`
says otherwise. Packs that large are slow to build and to read single genomes from when their genomes are mixed.

What this costs, on 3,000 random GTDB genomes of 1,978 species (10.8 GB of FASTA), built with 24 threads:

| Genome table | Archive | Build | Reading one genome |
|---|---|---|---|
| with GTDB's taxonomy | 1.33 GB | 76 s | 0.9 s |
| no taxonomy, as above (`order`, packs of 250 Mbp) | 1.42 GB | 23 s to order, 112 s | 1.8 s |
| no taxonomy, `order`, default packs | 1.37 GB | 23 s to order, 9 min | 8 s |
| no taxonomy, no order, packs of 250 Mbp | 1.85 GB | 109 s | 1.5 s |
| no taxonomy, no order, default packs | 1.54 GB | 10 min | 10 s |

## Check first, build later

For a large collection, let gCompress check everything it can before it starts:

```bash
gcompress build -g genomes.tsv -o collection.gcz --dry-run > plan.tsv
```

This opens every input file, reads the tables and genes if any are given, reports all problems it finds, and prints which
genomes would be packed together. Nothing is written.
