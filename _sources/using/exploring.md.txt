# Looking into an archive

| Command | Shows |
|---|---|
| `info` | a one-screen summary |
| `list` | the genomes, their names or a table |
| `taxa` | the number of genomes and packs of each taxon |
| `stats` | sizes and settings as key/value lines, for scripts |
| `sql` | the result of any query ([](metadata.md)) |

None of them decodes sequence. `info` takes 0.4 s for all of GTDB R232.

## info

For all of GTDB R232, with genes:

```text
Archive        r232_reps.gcz
Created        2026-12-19T05:50:32Z, by gcompress 0.1.0 (container v3, catalogue v6)
...
Genomes        901,341 (Archaea 22,343, Bacteria 878,998)
Taxa           2 domains, 197 phyla, 645 classes, 2,351 orders, 6,747 families, 37,503 genera, 199,923 species
               199,923 representative genomes (--representatives selects them)
Largest        s__Escherichia coli (36,408), s__Klebsiella pneumoniae (28,487), s__Salmonella enterica (21,527)
Sequence       3.23 Tbp (128,195,961 contigs)
FASTA          3.28 TB
Archive        135.88 GB (24.2x smaller, 0.337 bits per base, 150.75 kB per genome)
Genes          prodigal: 901,340 genomes of 901,341, 3,040,851,745 genes, 2.87 GB (0.95 bytes per gene), ...

Packs          8,946 (median 13.54 MB, largest 43.11 MB)
  one lineage  2,032 packs, 452,813 genomes, 1.86 TB -> 12.23 GB (152.1x)
  pooled       6,914 packs, 448,528 genomes, 1.42 TB -> 120.69 GB (11.8x)

Unused         55.85 MB (0.04% of the archive); `gcompress compact` reclaims it (55.85 MB)
  catalogues   55.85 MB of earlier catalogues, from 2 changes
```

* **Archive** includes tables, genes and unused space.
* **Packs** are the groups in which genomes are [compressed together](../how_it_works/compression.md): *one lineage* for packs
  of a single species, *pooled* for those of several.
* **Unused** is what updates left behind: earlier catalogues, replaced tables, and removed genomes. The share of removed genomes
  in packs that still hold others is an estimate, and only a new build reclaims it.

After an update, `info` also has a line per change, the number of packs that refer to another pack, and whether an interrupted
change left something at the end of the file.

## list

```bash
gcompress list collection.gcz --taxon g__Escherichia                               # names, one per line
gcompress list collection.gcz --taxon g__Escherichia --long                        # a table with a header row
gcompress list collection.gcz --columns accession,species,bases,md5 --no-header    # the columns you name
gcompress list collection.gcz --genome GCF_000005845.2 --contigs                   # names and lengths of contigs
```

`list` takes the [selections](extracting.md#selecting) of `extract`. Its columns are:

| Column | Contents |
|---|---|
| `accession` | the genome's name, as in the genome table |
| `pack`, `index` | the pack that holds the genome, and its place in it |
| `fasta_bytes` | size of the FASTA file, decompressed |
| `contigs`, `bases` | number of sequences and of residues |
| `md5` | MD5 of the decompressed FASTA file |
| `verbatim` | `yes` for a file that is not regular FASTA and is stored as it is |
| `representative` | `yes` for a representative genome |
| `taxonomy` | the lineage, as given |
| `domain` ... `species` | one rank of the lineage, or the [ranks the archive names](taxonomy.md#ranks) |
| `genes` | the number of genes, if the archive has any |

`--long` is short for `--columns accession,pack,fasta_bytes,contigs,bases,taxonomy`. `--contigs` reads only the start of each
pack: the 128 million contigs of GTDB R232 take 15 s.

The columns of the archive's own [tables](metadata.md) can be named as well. `gcompress table schema ARCHIVE genomes`
lists every column there is.

## taxa

```bash
gcompress taxa collection.gcz                                      # the last name of every lineage
gcompress taxa collection.gcz -r g                                 # genera
gcompress taxa collection.gcz -r species --taxon f__Enterobacteriaceae
```

`-r` takes the name of a rank, the letter of its prefix, or its place in the lineage, counted from 1. `taxa` takes the
selections of `extract` too, to count the genomes of each taxon among those selected.

## stats

`stats` prints a key and a value per line, separated by a tab: the sizes of each stream, of tables and genes, unused space, and
all settings of the build. `stats --packs` prints a table of the packs.
