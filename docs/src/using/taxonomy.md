# Names, taxonomy and ranks

## Names

A genome is known by the name in the first column of the genome table (`GCF_000005845.2`, `sample7`,
`mouse-gut.bin.12`). gCompress stores it as given and never changes it. Every other file must use the same name.

GTDB writes accessions as `RS_GCF_...` and `GB_GCA_...` in its taxonomy, metadata and tree files. Take the prefix off
first, or keep it everywhere:

```bash
gunzip -c bac120_metadata_r232.tsv.gz | sed -E 's/^(RS|GB)_//' > bac120_metadata.tsv   # taxonomy files alike
gunzip -c bac120_r232.tree.gz | sed -E 's/(RS|GB)_(GC[AF]_)/\2/g' > bac120.tree
```

If a genome is not found, but would be without such a prefix, the message says so.

## Taxonomy

The taxonomy is a lineage, its names separated by `;`, from the widest group to the narrowest. All of these work:

```text
d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;f__Enterobacteriaceae;g__Escherichia;s__Escherichia coli
Bacteria;Bacillota;Bacillus;Bacillus subtilis
Eukaryota;Fungi;Ascomycota
```

It may also be empty. `--taxon` matches any one of the names exactly, or a lineage from its start.

## Ranks

For lineages written with GTDB's prefixes, `list --columns`, `--where` and `sql` have the columns `domain`, `phylum`,
`class`, `order`, `family`, `genus` and `species`. They hold names without the prefix.

For other lineages, name the ranks yourself, when building or later:

```bash
gcompress build -g genomes.tsv -o mine.gcz --ranks kingdom,phylum,genus,species
gcompress list mine.gcz --where "genus = 'Bacillus'" --columns accession,species
gcompress append mine.gcz --ranks kingdom,phylum,genus,species,strain
```

Each becomes a column that holds the name at that place in the lineage. Names of ranks consist of letters, digits and
`_`. A prefix such as `g__` is left out of the column, and the column is empty where a lineage is shorter. `info` shows the names
of the ranks under `Metadata`.

## Representatives

`--representatives FILE` of `build` or `append` marks any genomes you choose. The column that says so is
`representative`. `--representative-column type_strain` gives it another name.

`append --representatives FILE` replaces the whole list, so the file names the representatives of the whole archive, not
only the new ones. Without new genomes it only marks them.
