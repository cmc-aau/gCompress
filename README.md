# gCompress

> [!WARNING]
> gCompress is in active development and should not be used at this time. The archive format
> still changes without notice, and archives written by one version may not be readable by the
> next.

A Rust command-line tool and storage format for compressing collections of genome assemblies, such
as all of the [GTDB](https://gtdb.ecogenomic.org). An archive can be read back as a whole (in any
order), by taxon, or one genome at a time, and every FASTA file is restored byte for byte.

gCompress was developed on the GTDB, which is the example and the benchmark here, but it is not
specific to the GTDB: genomes keep the names you give them, and a taxonomy is any lineage, or none
([other collections](#other-collections)).

On GTDB R232 (901,341 genomes) it stores 3,284 GB of FASTA in 132.9 GB (24.7×), or 135.9 GB with the
coordinates of all 3.04 billion genes that Prodigal predicts.

## Quick start

### Install

There is no release yet, so gCompress has to be built from source. That takes
[Rust](https://rustup.rs) and a C compiler, on Linux or macOS (x86-64 or 64-bit ARM):

```bash
git clone https://github.com/cmc-aau/gCompress.git
cd gCompress/gcompress
cargo build --release
export PATH="$PWD/target/release:$PATH"
```

### Try it on 25 genomes

In an empty directory, download GTDB's taxonomy (10 MB) and, from NCBI, 25 genomes of two *Helicobacter*
species (12 MB):

```bash
curl -LO https://data.gtdb.ecogenomic.org/releases/release232/232.0/bac120_taxonomy_r232.tsv.gz
gunzip -c bac120_taxonomy_r232.tsv.gz | sed -E 's/^(RS|GB)_//' > taxonomy.tsv

grep -m 20 's__Helicobacter pylori$' taxonomy.tsv | cut -f1 > accessions.txt
grep -m 5 's__Helicobacter acinonychis$' taxonomy.tsv | cut -f1 >> accessions.txt
curl -L -o ncbi.zip "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/$(paste -s -d , accessions.txt)/download?include_annotation_type=GENOME_FASTA"
unzip -q ncbi.zip -d genomes
```

Make the genome table, which gives each genome's accession, FASTA file and taxonomy:

```bash
find "$PWD/genomes" -name '*_genomic.fna*' ! -name '*_from_genomic*' |
  awk -F/ '{split($NF, a, "_"); print a[1] "_" a[2] "\t" $0}' > files.tsv
awk -F'\t' -v OFS='\t' 'BEGIN {print "accession", "path", "taxonomy"}
  NR == FNR {tax[$1] = $2; next} $1 in tax {print $1, $2, tax[$1]}' taxonomy.tsv files.tsv > genomes.tsv
```

Build an archive, checking every genome as it is written, and read from it:

```bash
gcompress build -g genomes.tsv -o helicobacter.gcz --verify      # 41 MB of FASTA becomes 1.6 MB
gcompress info helicobacter.gcz                                  # what is in it
gcompress extract helicobacter.gcz --all -O all/                 # every genome, one file each
gcompress extract helicobacter.gcz --taxon "s__Helicobacter acinonychis" -O acinonychis/
gcompress extract helicobacter.gcz --genome GCF_000307795.1 -c > genome.fna
```

### Your own genomes

`build` needs only the genome table, with tab-separated columns:

| Column | Contents |
|---|---|
| 1 | accession, or any other unique name without spaces or slashes. It is stored as given, and every other file given to gCompress must name the genome the same way |
| 2 | path of the FASTA file: plain, gzip or zstd |
| 3 | taxonomy: a lineage with `;` between its names, such as GTDB's `d__Bacteria;p__...;s__...`, or empty. Genomes with the same taxonomy are compressed together |
| 4 | optional: genome size in bases, which saves looking it up in the file |

A header row is skipped if its first column is `accession`, as are blank lines and lines that start with `#`.

The two commands above that made `genomes.tsv` work on any directory tree of files named as NCBI names them
(`GCF_000005845.2_ASM584v2_genomic.fna.gz`). That includes GTDB's own package of species representatives,
`gtdb_genomes_reps_r232.tar.gz` (179 GB). For archaea, add `ar53_taxonomy_r232.tsv.gz` to `taxonomy.tsv`.

### All of GTDB

For a whole release, first work out an order that puts similar genomes next to each other, from GTDB's trees and
the genomes themselves:

```bash
for t in bac120 ar53; do     # the leaves of GTDB's trees are RS_GCF_... and GB_GCA_...: take the prefix off
  gunzip -c ${t}_r232.tree.gz | sed -E 's/(RS|GB)_(GC[AF]_)/\2/g' > $t.tree
done
gcompress order -g genomes.tsv -o order.txt --tree bac120.tree --tree ar53.tree \
    --min-group-bases 2000000000
gcompress build -g genomes.tsv --order order.txt -o gtdb_r232.gcz --verify
```

With 64 threads, R226 (732,475 genomes) took 22 minutes to order and an hour to build, without `--verify`, and up to 206 GB of
memory. `--max-memory 64G` makes do with less and takes longer.

### Other collections

Nothing above is specific to GTDB. For any set of genome assemblies:

- **Names.** A genome is known by the name in the first column of the genome table, whatever it looks like
  (`GCF_000005845.2`, `sample7`, `mouse-gut.bin.12`). gCompress stores the name as given and never changes it, so
  every other file has to use the same one. GTDB's own files write `RS_GCF_...` and `GB_GCA_...`, which is why the
  commands above take that prefix off.
- **Taxonomy.** Any lineage works, with rank prefixes or without: `Bacteria;Bacillota;Bacillus;Bacillus subtilis`.
  `--taxon` selects by any of its names, or by a lineage from its start. Genomes with the same lineage are
  compressed together, and small groups with their neighbours in lineage order.
- **Ranks.** For lineages written as GTDB writes them, `list`, `--where` and `sql` have the columns `domain` to
  `species`. For others, `build --ranks kingdom,phylum,genus,species` names the ranks, and each becomes a column.
- **Representatives.** `--representatives FILE` marks any genomes you choose, such as type strains. They are stored
  where they are quickest to read, and `--representatives` selects them.
- **No taxonomy.** The third column may be empty. Similar genomes are then only stored together if an order says
  so, and `order` works one out from the genomes themselves:

```bash
gcompress order -g genomes.tsv -o order.txt
gcompress build -g genomes.tsv --order order.txt --max-pack-bases 250000000 -o mine.gcz
```

On 3,000 random GTDB genomes of 1,978 species (10.8 GB of FASTA), built with 24 threads:

| Genome table | Archive | Build | Reading one genome |
|---|---|---|---|
| with GTDB's taxonomy | 1.33 GB | 76 s | 0.9 s |
| no taxonomy, as above (`order`, packs of 250 Mbp) | 1.42 GB | 23 s to order, 112 s | 1.8 s |
| no taxonomy, `order`, default packs | 1.37 GB | 23 s to order, 9 min | 8 s |
| no taxonomy, no order, packs of 250 Mbp | 1.85 GB | 109 s | 1.5 s |
| no taxonomy, no order, default packs | 1.54 GB | 10 min | 10 s |

Without a taxonomy all genomes form one group, which is cut into packs of 2 Gbp unless `--max-pack-bases` says
otherwise. Packs that large are slow to build and to read single genomes from when their genomes are mixed, so
smaller packs are the better choice, and with them the order matters more. `order` took 23 s for these 3,000
genomes and 83 s for 12,000 (32 threads), nearly all of it reading the files.

The [usage guide](gcompress/README.md#names-taxonomy-and-ranks) has the details.

## Documentation

| | |
|---|---|
| [Documentation](https://cmc-aau.github.io/gCompress/) | the website: getting started, using gCompress, and how it works |
| [Usage guide](gcompress/README.md) | every command: extracting, updating to a new release, metadata and SQL, genes, checking an archive; the Rust and Python libraries |
| [Python module](gcompress/python/README.md) | reading archives from Python |
| [Archive format](docs/FORMAT.md) | the layout of a `.gcz` file |
| [Changelog](CHANGELOG.md) | what changed between versions |
| [Development](docs/DEVELOPMENT.md) | the repository, tests, releases, and the design and review documents |

## Licence

MIT; see [LICENSE](LICENSE). The licences of the packages compiled into the binaries are in
[THIRD_PARTY_LICENSES.txt](gcompress/THIRD_PARTY_LICENSES.txt).
