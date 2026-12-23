# Looking into an archive

| Command | Shows |
|---|---|
| `info` | a one-screen summary |
| `list` | the genomes, their names or a table |
| `taxa` | the number of genomes and packs of each taxon |
| `stats` | sizes and settings as key/value lines, for scripts |
| `sql` | the result of any query ([](metadata.md)) |

None of them decodes sequence. `info` takes 0.4 s for all of GTDB R232.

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

The columns of the archive's own [tables](metadata.md) can be named as well. `gcompress table schema ARCHIVE genomes`
lists every column there is.

## taxa

```bash
gcompress taxa collection.gcz                                      # the last name of every lineage
gcompress taxa collection.gcz -r g                                 # genera
gcompress taxa collection.gcz -r species --taxon f__Enterobacteriaceae
```

`-r` takes the name of a rank, the letter of its prefix, or its place in the lineage, counted from 1.
