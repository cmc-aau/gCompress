# gCompress usage guide

This guide covers every command. For installing gCompress and a first archive, see the
[quick start](../README.md#quick-start). `gcompress COMMAND --help` lists all options of a command.

- [Commands by example](#commands-by-example)
- [Selecting genomes](#selecting-genomes), [names, taxonomy and ranks](#names-taxonomy-and-ranks), [removing and restoring](#removing-and-restoring-genomes),
  [output files](#output-files), [updating the taxonomy](#updating-the-taxonomy)
- [Logging and progress](#logging-and-progress), [tables](#tables), [metadata](#metadata)
- [Metadata tables and SQL](#metadata-tables-and-sql), [genes](#genes)
- [Subset and compact](#subset-and-compact), [contigs and regions](#contigs-and-regions)
- [Query speed and pack order](#query-speed-and-pack-order), [compression options](#compression-options), [memory](#memory)
- [Checking an archive](#checking-an-archive), [what is in an archive](#what-is-in-an-archive)
- [Keeping genomes apart in a stream](#keeping-genomes-apart-in-a-stream), [safety of files](#safety-of-files)
- [Rust library](#library), [Python module](#python)

## Commands by example

```bash
# genomes.tsv: accession <TAB> path/to/genome.fna[.gz] <TAB> taxonomy [<TAB> genome size bp]; a header row is skipped
# the examples are of GTDB; see "Names, taxonomy and ranks" below for other collections
# recommended: order species by the GTDB trees and genomes of big species by MinHash similarity
gcompress order -g genomes.tsv -o order.txt --tree bac120.tree --tree ar53.tree \
    --min-group-bases 2000000000
gcompress -t 48 build -g genomes.tsv --order order.txt -o gtdb.gcz --verify   # --verify: decode each pack after encoding it
gcompress build -g genomes.tsv --order order.txt --representatives reps.txt -o gtdb.gcz   # representatives at the front of their packs
gcompress build -g genomes.tsv -o gtdb.gcz --meta release=R232 --meta source=GTDB   # free-form metadata, shown by info
gcompress build -g genomes.tsv -o gtdb.gcz --dry-run          # check inputs, tables, genes and output; print the plan; write nothing
gcompress build -g genomes.tsv -o gtdb.gcz --keep-going       # leave out unreadable inputs, list them in gtdb.gcz.failed.tsv, exit 1
gcompress --max-memory 64G -t 48 build -g genomes.tsv -o gtdb.gcz   # plan for 64 GB: fewer packs at once if needed

# update to a new release in place: add new genomes, take the new taxonomy, drop withdrawn genomes.
# New packs reference the old pack of their nearest relatives (order.txt from `order` on the new
# release); R226 updated to R232 is 0.2% larger than a fresh build of R232 (0.1% after `compact`).
gcompress -t 48 append gtdb.gcz -g r233_genomes.tsv --order order.txt --prune --verify
gcompress append gtdb.gcz -g r233_genomes.tsv --prune --dry-run > changes.tsv  # list what would change; writes nothing
gcompress append gtdb.gcz --meta release=R233                  # set metadata only (`KEY=` removes a key)
gcompress repair gtdb.gcz                                      # only after a killed append: drop its unfinished tail
gcompress compact gtdb.gcz -o gtdb.compact.gcz                 # new archive without the space appends left unused
gcompress subset gtdb.gcz --taxon g__Escherichia -o esch.gcz   # new archive with a selection; packs are copied, not re-encoded

gcompress -t 64 extract gtdb.gcz --all -O out/                 # one <accession>.fna per genome
gcompress extract gtdb.gcz --all --gzip 6 -O out/              # ... as .fna.gz
gcompress extract gtdb.gcz --all -O out/ --nested              # out/GCF/000/005/845/GCF_000005845.2.fna
gcompress extract gtdb.gcz --all -O out/ --skip-existing       # resume: only genomes whose files are missing
gcompress extract gtdb.gcz --taxon g__Escherichia -c > esch.fna
gcompress extract gtdb.gcz --taxon g__Escherichia -c --gzip 6 > esch.fna.gz   # one gzip member per genome
gcompress extract gtdb.gcz --taxon g__Escherichia --tar | tar -xf - -C out/   # tar stream, one member per genome
gcompress extract gtdb.gcz --taxon g__Escherichia -c --tag-headers > esch.fna # ">GCF_000005845.2|NC_000913.3 ..."
gcompress extract gtdb.gcz --genome GCF_000005845.2 -c
gcompress extract gtdb.gcz --list accessions.txt -O out/ --verify
gcompress extract gtdb.gcz --all --null                        # decode throughput test

# tables of per-genome metadata (see "Metadata tables and SQL" below); the user names each table
# (GTDB's metadata files name genomes RS_GCF_... and GB_GCA_...: take the prefix off first, see "Names, taxonomy and ranks")
gcompress build -g genomes.tsv -o gtdb.gcz --table metadata=bac120_metadata.tsv,ar53_metadata.tsv
gcompress table add gtdb.gcz checkm checkm.csv --key genome_id  # add another table, keyed by its genome_id column
gcompress table schema gtdb.gcz metadata --summary             # columns, types, missing values, ranges
gcompress extract gtdb.gcz --taxon g__Escherichia -O out/ \
    --where "checkm2_completeness >= 95 AND checkm2_contamination < 5 AND ncbi_country LIKE 'Denmark%'"
gcompress list  gtdb.gcz --where "gtdb_representative AND ssu_length >= 1400" --columns accession,species,ssu_length
gcompress sql   gtdb.gcz "SELECT genus, count(*) AS n FROM genomes GROUP BY genus ORDER BY n DESC LIMIT 20"
csvtk filter2 -t -f '$checkm2_completeness >= 95' metadata.tsv | cut -f1 | gcompress extract gtdb.gcz --list - -O out/

# genes called by Prodigal, stored as coordinates (see "Genes" below); genes.tsv: accession <TAB> GFF
gcompress -t 64 genes add gtdb.gcz prodigal genes.tsv           # add to an archive in place
gcompress build -g genomes.tsv -o gtdb.gcz --genes prodigal=genes.tsv   # or while building (append takes it too)
gcompress build -g genomes.tsv -o gtdb.gcz --genes ncbi=ncbi.tsv --gene-profile ncbi   # NCBI's genes; gff for Bakta, Prokka and others
gcompress extract gtdb.gcz --taxon g__Escherichia --files gff,proteins -O out/   # <acc>_protein.gff and .faa
gcompress extract gtdb.gcz --genome GCF_000005845.2 --files proteins -c > ecoli.faa

gcompress info  gtdb.gcz                                       # one-screen summary (below)
gcompress list  gtdb.gcz --taxon "s__Escherichia coli" --long  # table with a header row
gcompress list  gtdb.gcz --columns accession,species,bases,md5 --no-header
gcompress list  gtdb.gcz --genome GCF_000005845.2 --contigs    # accession, sequence name, length, description
gcompress extract gtdb.gcz --region GCF_000005845.2:NC_000913.3:1000001-1001000   # part of a contig, as FASTA
gcompress extract gtdb.gcz --region GCF_000005845.2:NC_000913.3 --regions more.txt --tag-headers
gcompress taxa  gtdb.gcz -r g                                  # genomes and packs per genus
gcompress taxa  gtdb.gcz -r species --taxon f__Enterobacteriaceae   # of one family; a rank by its letter, its name or its place
gcompress build -g genomes.tsv -o mine.gcz --ranks kingdom,phylum,genus,species   # name the ranks of lineages without d__ ... s__
gcompress extract gtdb.gcz --representatives --taxon g__Escherichia -O out/   # only the representative genomes
gcompress append gtdb.gcz --representatives reps.txt           # tell an archive which genomes these are
gcompress stats gtdb.gcz                                       # key/value lines: sizes per stream, tables, genes, unused space, full parameters
gcompress verify gtdb.gcz                                      # decode everything, check MD5s
gcompress verify gtdb.gcz --quick                              # checksums of packs and catalogue only; decodes nothing
gcompress verify gtdb.gcz --damaged lost.tsv                   # if it is damaged, list every genome that is lost
gcompress extract gtdb.gcz --all -O out/ --keep-going          # from a damaged archive: extract what is intact, exit 1
gcompress completions bash > ~/.local/share/bash-completion/completions/gcompress   # also zsh, fish, elvish, powershell
```

### Selecting genomes

Taxon queries match one rank exactly (`g__Escherichia`, `s__Escherichia coli`) or a `;`-separated
prefix of the full taxonomy string. An accession is asked for as the archive has it: only spaces
around it are ignored.
A requested accession that is missing, or a taxon with no genomes, gives a warning and exit code 1;
whatever else was selected is still extracted. The warning says what may have been meant: the
taxon in another case, with its rank prefix or a GTDB suffix (`s__Helicobacter pylori_C` for
`s__Helicobacter pylori`), or a few letters away; the accession with another version, as its
GenBank/RefSeq twin, or without a leading `RS_` or `GB_`. Ten missing accessions are named, and a count stands for the rest. A `--sql`
query none of whose first-column values is an accession is an error. List files (`--list`, `--remove`, `--order`) hold
one accession per line in the first tab-separated column; blank lines, lines starting with `#`
and a header row whose first column is `accession` are skipped. `--list` and `--regions` also read a
pipe, such as the shell's `<(...)`. An empty `--list` or an empty accession is an error. An `append` with nothing to add, remove, reclassify or set leaves the archive untouched.

### Removing and restoring genomes

Removing a genome only drops it from the catalogue; its bytes stay in its pack. If the genome is
in a later `append` table again and its file still has the same content (length and MD5),
`append` restores it: it is listed again in its old pack and nothing is encoded. So a `--prune`
with the wrong table is undone by an `append` with the right one, at the cost of one catalogue.
A genome whose file has changed is encoded as new. With `--verify`, each restored genome is
decoded from its pack and checked first.

### Output files

`extract -O` puts every file in one directory, which is 901,341 files for all of GTDB R232.
`--nested` files each genome under directories made from its accession, as on the NCBI genomes
FTP site (`GCF_000005845.2` goes to `GCF/000/005/845/`), so no directory has more than a
thousand entries; the last level holds the versions of one assembly. A directory is made when
its first file is written. An accession of any other form stays at the top of the output
directory. With `--tar`, `--nested` gives the members the same paths, so `tar -x` recreates the
layout.

Each file is written under a temporary name in a directory of the writing thread's own
(`OUT/.gcompress-PID.tmp/`, removed at the end, and on Ctrl-C) and renamed into place when
complete, so a file with its final name is always whole, and writers do not queue on one
directory: 200,000 small genomes take 8.1 s into one directory and 4.3 s with `--nested` (22.0
and 8.9 s with the temporary files beside their final ones). An output directory that already
has files gets a warning, as files of the same names are replaced. `--skip-existing` keeps
them instead and extracts only the genomes whose files (all those `--files` asks for) are not
all there, which resumes a stopped extract; a pack with nothing to write is not decoded.

### Names, taxonomy and ranks

gCompress was developed on the GTDB, and its examples are of the GTDB, but nothing in it is specific to
the GTDB.

**Names.** A genome is known by the name in the first column of the genome table (`GCF_000005845.2`,
`sample7`, `mouse-gut.bin.12`), and that name is stored as it is given. Every other file must use
the same name: `--order`, `--representatives`, `--list` and `--remove` files, tables, genes tables and
the leaves of trees. GTDB writes accessions as `RS_GCF_...` and `GB_GCA_...` in its taxonomy, metadata
and tree files. gCompress does not take the prefix off, so do that first, or keep it everywhere:

```bash
gunzip -c bac120_metadata_r232.tsv.gz | sed -E 's/^(RS|GB)_//' > bac120_metadata.tsv   # taxonomy files alike
gunzip -c bac120_r232.tree.gz | sed -E 's/(RS|GB)_(GC[AF]_)/\2/g' > bac120.tree
```

Where an accession is not found and would be without its prefix, the warning or error says so.

**Taxonomy.** The third column is a lineage, its names separated by `;`, from the widest group to the
narrowest: `d__Bacteria;p__Pseudomonadota;...;s__Escherichia coli` as GTDB writes it, or
`Bacteria;Bacillota;Bacillus;Bacillus subtilis`, or anything else. It may be empty. `--taxon` matches
any one name exactly, or a lineage from its start. Genomes with the same lineage are packed together
and small groups are pooled with their neighbours in lineage order, so a good lineage is what makes an
archive small. For genomes without a taxonomy, [`order`](#query-speed-and-pack-order) does that work
(see [the quick start](../README.md#other-collections) for what it gains).

**Ranks.** For lineages written with GTDB's prefixes, `list --columns`, `--where` and `sql` have the
columns `domain`, `phylum`, `class`, `order`, `family`, `genus` and `species`, each holding the name
written with `d__` to `s__`, without the prefix. For other lineages, name the ranks:

```bash
gcompress build -g genomes.tsv -o mine.gcz --ranks kingdom,phylum,genus,species
gcompress list mine.gcz --where "genus = 'Bacillus'" --columns accession,species
gcompress append mine.gcz --ranks kingdom,phylum,genus,species,strain    # name them anew, later
```

Each name becomes a column that holds the name at that place of a genome's lineage (the first name is
the kingdom here), without a prefix if it has one, and empty where the lineage is shorter. The names are
letters, digits and `_`, and `info` shows them as the metadata value `ranks`.

`taxa` lists the last name of every lineage with its genomes and packs. `taxa -r` takes a rank the
archive names, a prefix its lineages are written with (`-r g`; `domain` to `species` stand for `d` to
`s`), or a place in the lineage counted from 1 (`-r 2`). An unknown rank is answered with those the
archive has.

**Representatives.** `--representatives FILE` marks any genomes you choose: GTDB's species
representatives, type strains, one genome of each cluster. They are stored at the front of their packs
and selected with `--representatives`
([query speed and pack order](#query-speed-and-pack-order)). The column that says so is `representative`;
`--representative-column type_strain` of `build` or `append` gives it another name.

### Updating the taxonomy

`append -g` gives the genomes already in the archive the taxonomy of the table. An empty taxonomy
field changes nothing: the genome keeps the taxonomy stored, as does a removed genome that comes
back. A table that would change more than half of the genomes it shares with the archive gets a
warning with an example, as when it holds species names instead of full lineages.

`append --dry-run` plans the update and stops. It prints one tab-separated line per genome:
`add` with its taxonomy, the pack it would go to and that pack's reference pack; `restore` with
its taxonomy and the pack it is still in; `remove` with its taxonomy; `reclassify` with the old
and the new taxonomy; `metadata` with the key and its new value. The input files and pack sizes are
checked as for a real run, and the archive is opened read-only.

### Logging and progress

Messages go to stderr as timestamped log lines, in the style of gDecorate:

```
[2026-12-19 13:20:19] INFO: gcompress v0.1.0
[2026-12-19 13:20:19] INFO: gcompress -t 16 build -g genomes.tsv -o gtdb.gcz
[2026-12-19 13:20:19] INFO: Using 16 threads.
[2026-12-19 13:20:19] INFO: Reading genome table from file:
[2026-12-19 13:20:19] INFO:  - 2,000 genomes, ~7.15 Gbp
...
[2026-12-19 13:22:59] INFO: Execution time: 159.90 seconds
[2026-12-19 13:22:59] INFO: Done.
```

Commands that can run for long (`build`, `append`, `extract`, `verify`, `subset`, `compact`,
`order`, `repair`) start with the version, the command line and the number of threads, and end with
the time taken. `list`, `taxa`, `info` and `stats` log only warnings and errors. Long steps show a
progress bar when stderr is a terminal: checking that every input file can be read (`append
--dry-run`), encoding packs, verifying, extracting, copying packs, sketching genomes. When stderr is not a terminal (a
build logged to a file), the same steps write a progress line every 30 seconds instead, with
the elapsed and remaining time. `-q`/`--quiet`, before or after the command, logs only warnings
and errors and shows no progress.

### Tables

`list` prints accessions, one per line, which is the form `--list` takes. `--long` and `--columns`
print a tab-separated table with a header row (`--no-header` leaves it out):

| Column | Contents |
|---|---|
| `accession` | as in the genome table |
| `pack`, `index` | the pack that holds the genome and its position in it |
| `fasta_bytes` | size of the FASTA file, decompressed |
| `contigs`, `bases` | number of records and of residues |
| `md5` | MD5 of the FASTA file as it was added (decompressed), as `md5sum` prints it |
| `verbatim` | `yes` for a file that is not regular FASTA, or has CRLF line ends, and is stored as it is |
| `representative` | `yes` for a representative genome; empty if the archive was not told which these are. `--representative-column` gives it another name |
| `taxonomy` | the lineage, as given |
| `domain` ... `species` | one rank, without its `d__` ... `s__` prefix; in an archive that names its ranks (`build --ranks`), those instead |

`--long` is `--columns accession,pack,fasta_bytes,contigs,bases,taxonomy`. `list --contigs` and
`stats --packs` print header rows too.

### Metadata

`build --meta KEY=VALUE` (repeatable) records free-form values in the catalogue, such as the
release an archive was built from. `info` shows them as `Metadata` lines and `stats` as
`meta.KEY`. `append --meta KEY=VALUE` sets or replaces a value and `append --meta KEY=` removes
one; `-g` may be left out when only metadata or `--remove` is given. Metadata needs the current
catalogue layout, which any append writes.

### Metadata tables and SQL

An archive can hold tables of per-genome metadata, each with a name the user chooses: GTDB's
metadata, a table of one's own, or several, added over time. Nothing in gCompress knows any
column; [`docs/METADATA.md`](../docs/METADATA.md) has the design and the measurements.

```bash
gcompress table add    gtdb.gcz NAME FILE...  [--key COLUMN] [--types col=TYPE,...] [--null VALUE] [--replace | --merge]
gcompress table drop   gtdb.gcz NAME
gcompress table export gtdb.gcz NAME [-o FILE] [--columns a,b,...] [--no-header]   # TSV
gcompress table schema gtdb.gcz [NAME | genomes] [--summary]   # also `table list` and `table describe`
```

- A table is read from TSV, or CSV when the file name says so (`.csv`, `.csv.gz`), plain, gzip
  or zstd. Several files are stacked by column name, so GTDB's bacterial and archaeal files
  become one table. One row per genome, keyed by the column `--key` names (default `accession`,
  else the first column), which must hold the accessions as the archive has them
  ([names](#names-taxonomy-and-ranks)). Rows for genomes not in the archive
  are left out with a warning; duplicate keys are an error. Rows are stored in the catalogue's
  order of genomes, whatever the file's, which makes R232's metadata 22% smaller than in GTDB's
  order; `table export` writes them in that order.
- Types are inferred: integer, real, boolean (`t`/`f`, `true`/`false`, `yes`/`no`, ...), date
  (`YYYY-MM-DD`), else text; `table add` logs the columns of each type. Empty cells, `NA`,
  `N/A`, `na` and `n/a` (GTDB writes `na`), and `none` and `null` in any case (`None`, `NULL`)
  are missing values, and
  `--null VALUE` adds another spelling (e.g. `--null unknown`). `--types col=TYPE` sets a
  column's type. A real column whose values all have the same number of decimals (`0.10`,
  `2.50`) is exported with them; otherwise each number in its shortest form. Booleans keep
  their spelling in exports and are 1 and 0 in SQL, where comparing one with text
  (`gtdb_representative = 't'`) is an error. A number with a leading `+` is text, and numbers that a 64-bit float would round
  (more than about 15 significant digits) keep the column as text, so no value is changed. The
  spelling of a real can be: in a column of `1.9` and `1.10`, the second is exported as `1.1`
  (`--types version=text` keeps it), and `1E5` as `100000`; a warning names such a column. A
  warning also names a column that is text because of its digits, or because a few of its values are not numbers: a text
  column compares as text (`"100" < "95"`).
- `table add` refuses a name already in the archive unless `--replace` (swap it) or `--merge`
  is given. `--merge` takes the new file's values for the genomes and columns it has, and keeps
  every other value: a file with `accession` and one new column adds that column. With several files, each
  changes only the columns it has, for the genomes it lists. An empty cell
  in the new file does replace the old value. `--null VALUE` applies to the new files only. A column keeps the type it is
  stored with, so `--types` need not be repeated: text stays text, and numbers stay numbers (integers become real with a
  number that is none, and a warning says when new ones are rounded). A new value that does not fit, such as `true` in a
  column of `t` and `f`, a date written another way or a word among numbers, is refused with its file and line, and
  nothing is written; `--types col=text` makes the column text, and `--types col=TYPE` changes it otherwise. `build --table NAME=FILE[,FILE...]` and `append --table` add or replace one. Like an
  `append`, a table write goes after the last footer, so an interrupted one changes nothing.
- `append` leaves tables alone: bringing them up to a new release is the user's job. The row of
  a genome that an append removes is hidden from queries and `table export`, and is back if
  the genome is restored (unless a `--merge` in between left it out). A replaced
  or dropped table is unused space that `info` reports and `compact` reclaims. `subset` and
  `compact` keep the rows of the genomes they keep; `verify` decodes every table (`--quick`
  checks their checksums).

**Selecting genomes with SQL.** Every command that selects genomes (`extract`, `list`, `subset`)
also takes:

| Option | Selects |
|---|---|
| `--where EXPR` | the genomes for which the SQL expression is true; with `--taxon`, `--genome`, `--list` or `--sql`, only among those. One expression: its parentheses must balance, and comments and `;` are refused |
| `--sql QUERY` | the accessions in the first column of the query's result |
| `--list -` | accessions read from stdin, e.g. from another tool |

`taxa` takes the same selections, to count the genomes of each taxon among those selected.
Whichever way genomes are selected, finding none is an error with exit status 1. The columns of
ranks hold names without their prefix (`species = 'Helicobacter pylori'`), while `--taxon` takes
it (`s__Helicobacter pylori`); a query that finds nothing because of a prefix says so.

`gcompress sql ARCHIVE QUERY [--csv] [--no-header]` prints any query's result. Queries see the
table `genomes`, a row per genome with the catalogue's columns (those of `list --columns`, below;
`order` and `index` must be written `"order"` and `"index"`) and every table's columns; and each table by its own name. `table schema ARCHIVE genomes`
lists them all, and `list --columns` takes any of them. In `genomes` a name can stand for one column only.
A table's column whose name the archive uses itself (`genus`, `taxonomy`, `representative`, ...), or that
another table has too, is therefore called `TABLE_COLUMN` there: the column `genus` of table `own` is
`own_genus`. Nothing stored is renamed: `SELECT genus FROM own` and `table export` have the table's own
names. `table add`, `build` and `append` say which columns this concerns, and a query that finds nothing
because it read the archive's column says what the table's is called. SQL is SQLite's, with joins, grouping and
window functions. Double quotes are for names only: text goes in single quotes, and a name that is no
column is an error, quoted or not.

```bash
# the best genome of each genus by CheckM2 quality, as a tar stream
gcompress extract gtdb.gcz --tar -c --sql "
  SELECT accession FROM (
    SELECT accession, row_number() OVER (PARTITION BY genus
             ORDER BY checkm2_completeness - 5 * checkm2_contamination DESC) AS r
    FROM genomes) WHERE r = 1" > best_per_genus.tar
```

A query can only read: it cannot attach or write a file, change a setting or load an
extension. Its sorts and temporary tables are held in memory, within the memory budget
(`--max-memory`), and `sql --timeout SECONDS` stops one that runs too long. Only the columns a
query names are read and decoded (all of them, in parallel, for `SELECT *`). `accession = ...`
is looked up in an index, in `genomes` and in every table, so a join on the accession takes
about a second over all of R232. On GTDB R232 (901,341 genomes, a 113-column table of 109 MB)
a `--where` takes 0.4–0.65 s for the whole command, and a window function over every genome
2.5 s. The SQL support can be left out of a build with
`cargo build --release --no-default-features` (tables still work; `--where`, `--sql` and `sql`
do not).

### Genes

An archive can also hold the genes Prodigal called on its genomes, as coordinates rather than
sequences: a gene costs 1.6 bytes, and its GFF line, gene and protein are rebuilt from the stored
genome when asked for. [`docs/GENES.md`](../docs/GENES.md) has the design and the measurements.

```bash
gcompress genes add  gtdb.gcz SET genes.tsv [--gene-scores] [--replace] [--refused refused.tsv]
gcompress genes drop gtdb.gcz SET [--list accessions.txt]
gcompress extract    gtdb.gcz ... --files genome,gff,genes,proteins [--set SET] [--require-genes]
```

- `genes.tsv` is tab-separated: accession, Prodigal's GFF, and optionally the translation table
  and the gene and protein FASTA files, which are then checked against what gCompress writes.
  Files may be plain, gzip or zstd. Genes are kept in a *gene set* named by the user
  (`prodigal`); not every genome needs genes, and an archive may hold several sets.
- Genes must have been called on the genome as stored: every contig's name and length, every
  gene's ends, start and stop must fit, and the translation table must be stated, by the GFF's
  Model Data lines or by the table's third column. Each gene's `gc_cont` must be the GC of its
  bases in the stored genome, as the caller computes it, which catches most genes called on a
  slightly different sequence even from a GFF alone. If any genome's genes are refused, the
  first is reported at once, every genome is still checked, the first ten are reported at the
  end (`--refused` writes them all, to a new file or over an earlier such list), and nothing is written. With `--skip-refused`, the genes of
  the other genomes are stored and the refused genomes are skipped (with `--replace`, they keep
  their old genes).
- `build --genes SET=genes.tsv` stores the genes with the genomes. The genes table, and the genes of its first
  genome, are checked before any genome is encoded (and by `--dry-run`): a genome listed twice or the wrong
  `--gene-profile` is told at the start. The archive gets its name only once both are in it. If the genes are refused, an archive already at the output path stays as it is, even with
  `--force`, and the new one is kept without genes as `NAME.without-genes.gcz`, for `genes add` once
  they are corrected. With `append --genes`, the append stands if the genes are refused, without genes.
- Proteins are translated with NCBI's genetic codes, all 27 of them (tables 1–6, 9–16 and
  21–33), with each table's start and stop codons. Prodigal 2.6.3 has three tables wrong: TGA
  is W in its table 10 (NCBI: C), TAG a stop in its table 16 (NCBI: L), and in its table 24 AGA
  and AGG are R (NCBI: S and K) and TGA ends a gene (NCBI: W). For tables 10 and 16 a GFF alone
  is stored with a warning, and Prodigal's protein file is refused with a note that says why;
  Prodigal's table-24 genes are refused. A GFF from a Prodigal older than 2.6.3 is stored with a
  warning that its proteins may differ at a few 5′-partial genes.
- Genomes stored with CRLF line ends, and contigs whose header line has no name (Prodigal calls
  them `Prodigal_Seq_<n>`), are handled as Prodigal and Pyrodigal write them.
- `extract --files` writes, beside or instead of `<acc>.fna`, Prodigal's GFF, gene FASTA and
  protein FASTA as `<acc>_protein.gff`, `.fna` and `.faa`. They are Prodigal's files byte for
  byte with two differences: a gene's `gc_cont` is the GC of the gene itself (Prodigal reports
  that of a neighbouring window), and the scores (`conf`, `score`, `cscore`, `sscore`, `rscore`,
  `uscore`, `tscore` and column 6) are left out unless the set was created with
  `--gene-scores` (4 times the space: 6.6 bytes per gene). `--tar` and `-c` take them too.
  `--caller-gc` writes the caller's own `gc_cont` instead, so that with a set kept with scores
  the files are Prodigal's (or Pyrodigal's, or Prodigal-gv's) byte for byte and can be checked
  against their MD5s; without scores, the gene and protein FASTA files are. In Python:
  `gene_file(acc, kind, caller_gc=True)`.
- A genome selected without genes is skipped and counted (`--require-genes` makes it an
  error). `list --columns genes` and SQL see a `genes` column: the number of genes, or null.
- Like `table add`, `genes add` writes after the last footer, so an interrupted one changes
  nothing. Replaced (`--replace`) and dropped genes are unused space that `compact` reclaims;
  `subset` and `compact` keep the genes of the genomes they keep; `verify` rebuilds every
  genome's gene files and checks them against the checksum taken when they were added
  (`--quick` checks the stored bytes only).

### Subset and compact

`subset` writes a new archive with the selected genomes (`--taxon`, `--genome`, `--list`,
`--all`). `compact` writes a new archive with every genome but without what appends left
behind: earlier catalogues and packs whose genomes were all removed. Both copy packs as they are,
checking each against its checksum, so nothing is decoded or encoded and the speed is that of
the disk. The source is not changed; the output is written under a temporary name and renamed
when complete.

Packs are copied whole. A pack is taken when any of its genomes is selected, and so is the
pack it references. A subset therefore also holds the unselected genomes of the packs it took;
they are not listed and cannot be extracted, and `info` counts their space as unused. For the
smallest possible archive of a selection, extract it and build anew.

### Contigs and regions

`list --contigs` prints one tab-separated line per contig of the selected genomes: accession,
sequence name (the header line up to its first space or tab), length, and the rest of the header
line. It reads only the start of each pack and decodes no sequence: 128 million contigs for all
of GTDB R232 take 15 s.

`extract --region ACCESSION:CONTIG` writes one contig to stdout exactly as it is in the genome's
file, and `ACCESSION:CONTIG:FROM-TO` a part of one, counted from 1 with both ends included, under
the header `>CONTIG:FROM-TO` and wrapped at the file's line width. `--region` may be repeated and
`--regions FILE` holds one region per line; the output keeps the order asked for, and
`--tag-headers` puts the accession in front of each name. A region that cannot be found
(unknown accession or contig, a range outside the contig) is reported, the others are still
written, and the exit code is 1. A region costs about what extracting its genome costs: the
sequence before it in the pack has to be decoded either way, and only the output is smaller.

### Query speed and pack order

A genome is decoded by decoding its pack from the start up to the genome's end, so genomes at the
front of a pack are the fastest to fetch, and a query for several genomes of a pack stops at the
last of them. `build --representatives FILE` (and `append`) takes the accessions of the
representative genomes and puts them at the front of their packs: a representative leads the pack of
its own taxon, and all the representatives of a pooled pack come before its other genomes.
Which genomes these are is up to you. GTDB lists its species representatives in its metadata files
(`gtdb_representative`).

The archive also remembers which genomes these are: `--representatives` (or `--reps`), without a
file, selects them in `extract`, `list`, `subset` and `taxa`, alone or among the genomes selected
otherwise, and the column `representative` holds them for `--where`, `sql` and `list
--columns` (`--representative-column NAME` of `build` or `append` names it otherwise). `append --representatives FILE` replaces the list, so FILE names the representatives
of the whole archive, not only the new ones; without new genomes it only marks them, which is
how an older archive learns them. An archive with this list has catalogue version 6, which
earlier builds of gCompress refuse.

On a 14,392-genome test archive this made the file 0.07% larger. A representative of a species
with packs of its own went from 0.13–5.5 s to 0.09–0.13 s. A representative in a pooled pack
gains little (8% on average), because what is ahead of it is now the other representatives,
which are the slow part of such a pack to decode. Extracting all 1,516 representatives took a
quarter less CPU time and half the memory.

When `list` or `extract` selects genomes only by accession (`--genome`, `--list FILE`,
`--region`), only those genomes are built from the catalogue: on GTDB R232's representatives
archive (901,341 genomes) `list --genome` takes 0.11 s and 145 MB rather than 0.14 s and 253 MB,
and `extract --genome` 0.30 s and 225 MB rather than 0.34 s and 383 MB. An accession that is
not in the archive makes it read the whole catalogue, for the suggestions of what was meant;
so does a column of a stored table in `list --columns`.

### Compression options

Sequence is compressed with gCompress's own codec, `gseq` ([format](../docs/FORMAT.md#packs)), which decodes at about
110 MB/s per thread for packs of many species and at several hundred MB/s for packs of one species.

`build --seq-codec zstd` uses zstd instead, which is faster and makes archives about 45% larger. `build --anchors N` makes
each genome decodable from the first N genomes of its pack plus itself: single genomes are faster to fetch, but packs of
one species become much larger.

### Memory

A pack is encoded and decoded in memory, and one pack is in progress on every thread. Encoding
takes about 2.3 bytes per base for a pack of one species and 3.5 for a pooled pack, so a
2 Gbp pack needs 5 to 7 GB; decoding takes a little over the size of the pack's FASTA text.
gCompress estimates this for each pack and starts a pack only while the estimates of the packs
in progress fit in a budget: 80% of the memory available when it starts (the smaller of the
kernel's `MemAvailable` and what is left under the memory limits of the process's control group and the
groups above it: a Slurm job's or a systemd unit's limit, cgroup v1 or v2, less what other programs in
it use; on macOS, half of the installed memory counts as available), or `--max-memory SIZE`
(`64G`, `800M`; `0` for no limit). A pack that exceeds the budget on its own still runs, alone.
Packs that share a reference pack are decoded together; where they exceed the budget together, they run
alone and a few at a time, as they fit.
The budget is a plan, not an enforced limit: the estimates are measured averages.

Writing, checking and adding genes takes much longer per genome than decoding, so a few packs at
a time are open (4, and one more for every ten threads). `verify` of GTDB R232
with genes takes 15 minutes and 30 GB on 64 threads. `genes add` also counts the
memory of the genes it is checking.

### Checking an archive

`verify` decodes every genome and compares its size and MD5 with the catalogue. MD5 is hashed
eight genomes at a time (AVX2), which makes it a small part of the work: 3.7 GB/s on one core
against 0.54 GB/s one genome at a time. `extract --verify` checks the same way.
`verify` checks the whole archive before it fails: each damaged pack, gene blob and table is
reported with the genomes lost with it (a pack whose reference pack is damaged is lost too), and
`--damaged FILE` writes them all as a table: accession, pack, what is lost (`genome`, or `genes`
and the set) and the problem. `extract` stops at the first damage, unless `--keep-going` is given:
it then writes every genome and gene file that can be read, reports the rest in the same way
(`--damaged` works there too), and exits with status 1.

`verify --quick` reads every pack and compares its xxh3 checksum with the catalogue, without
decoding. It finds damaged bytes at the speed of the disk; it does not show that a genome
decodes to what was put in, which is what `verify` and `build --verify` are for.

### What is in an archive

`gcompress info` reads only the catalogue (0.4 s for all of GTDB R232):

```text
Archive        r232_reps.gcz
Created        2026-12-19T05:50:32Z, by gcompress 0.1.0 (container v3, catalogue v5)
Build          min_pack_bases=200000000 max_pack_bases=2000000000 seq_codec=gseq anchors=0 MatchParams {…} order=r232_order.txt representatives=first | genes add prodigal 2026-12-20T19:05:00Z: r232_genes.tsv

Genomes        901,341 (Archaea 22,343, Bacteria 878,998)
Taxa           2 domains, 197 phyla, 645 classes, 2,351 orders, 6,747 families, 37,503 genera, 199,923 species
Largest        s__Escherichia coli (36,408), s__Klebsiella pneumoniae (28,487), s__Salmonella enterica (21,527)
Sequence       3.23 Tbp (128,195,961 contigs)
FASTA          3.28 TB
Archive        135.85 GB (24.2x smaller, 0.337 bits per base, 150.72 kB per genome)
Genes          prodigal: 901,340 genomes of 901,341, 3,040,851,745 genes, 2.87 GB (0.95 bytes per gene), Prodigal's GFF, without scores; from r232_genes.tsv, 2026-12-20T19:05:00Z

Packs          8,946 (median 13.54 MB, largest 43.11 MB)
  one species  2,032 packs, 452,813 genomes, 1.86 TB -> 12.23 GB (152.1x)
  pooled       6,914 packs, 448,528 genomes, 1.42 TB -> 120.69 GB (11.8x)

Unused         27.09 MB (0.02% of the archive); `gcompress compact` reclaims it (27.09 MB)
  catalogues   27.09 MB of earlier catalogues, from 0 appends
```

The archive's size includes the genes; the earlier catalogue is the one `genes add` replaced.

After `append`, it adds one `Append` line per update, the number of packs that reference another
pack, and what `Unused` is made of: packs whose genomes were all removed (exact), the removed
genomes' share of packs that still hold others (an estimate, by FASTA size), and the catalogues of
earlier versions (exact). It also reports a stale tail left by an interrupted append.

### Keeping genomes apart in a stream

`extract -c` concatenates genomes, in no fixed order, with nothing to mark where one ends. Two
options keep them apart:

* `--tar` writes a tar stream to stdout with one `<accession>.fna` member per genome
  (`<accession>.fna.gz` with `--gzip`), byte for byte what `-O` would write. (`--gzip` writes most genomes
  with an encoder for DNA that costs little time and usually makes smaller files than zlib does; the
  level counts for gene files and for genomes in very many contigs.) Any tar reader can
  consume it as it arrives:

  ```python
  import subprocess, tarfile
  p = subprocess.Popen(["gcompress", "extract", "gtdb.gcz", "--taxon", "g__Escherichia", "--tar"], stdout=subprocess.PIPE)
  with tarfile.open(fileobj=p.stdout, mode="r|") as tar:
      for member in tar:                       # member.name is "<accession>.fna"
          fasta = tar.extractfile(member).read()
  if p.wait() != 0:
      raise RuntimeError("gcompress failed")
  ```

  If a genome cannot be decoded, the stream ends with a member named `EXTRACT_FAILED` whose bytes
  are missing, so `tar` and `tarfile` fail with an unexpected-end-of-archive error instead of
  returning some of the genomes as if they were all.
* `--tag-headers[=SEP]` puts the accession and a separator (default `|`) in front of every
  sequence name, for tools that read FASTA: `>NC_000913.3 ...` becomes
  `>GCF_000005845.2|NC_000913.3 ...`. It applies to `-c`, `--tar` and `-O` alike. The output is
  then no longer the stored file byte for byte (`--verify` still checks the stored bytes).
  Gene names are only unique within a genome (`contig_1_1` may be in many), so `-c` with the
  genes or proteins of several genomes warns when this option is not given.

## Safety of files

* `build` writes to `<output>.tmp` and renames it when complete, refuses to replace an existing
  archive without `--force`, and checks that the output can be written before it starts. Every
  input file is checked (found, opened, its first bytes read) by eight threads that go through
  the files in pack order ahead of the encoders, so the check costs no time of its own: a file
  that cannot be read stops the encoding, the other files are still checked, and the error lists
  them all. `append` does the same. With `build --keep-going`, a genome whose file cannot be
  read (missing, unreadable, or a gzip, bzip2 or xz file that turns out to be truncated or
  corrupt while it is encoded) is left out instead: its pack is encoded without it, a pack left
  with no genomes is not written, and the archive holds the rest. The genomes left out are
  logged and written to `<output>.failed.tsv` in the genome table's format, and the exit status
  is 1; once their files are fixed, `gcompress append <output> -g <output>.failed.tsv` adds them.
  `build --dry-run` makes every check a build makes before it writes (the output path, the
  tables, the genes table, the pack sizes and every input file), reports all the problems it
  finds rather than the first, and prints the packing plan. A failed build leaves no partial archive and never damages
  an earlier one. The `.tmp` is locked while it is written, so a second build to the same
  output fails at once; one left by a build that was stopped is replaced only with `--force`.
  `subset` and `compact` work the same way.
* Ctrl-C, SIGTERM and SIGHUP remove the temporary files of the command running (a build's
  `.tmp`, the hidden files of `extract -O`) and exit with 128 + the signal number.
* `build --verify` and `append --verify` decode every pack right after encoding it and compare
  each genome's size and MD5 with its input.
* `append` locks the archive, so a second concurrent append fails instead of interleaving. A
  catalogue always ends where its footer begins, and the old footer stays in the file, so an append
  that is killed leaves an archive that still opens (with a warning) as it was before; the next
  `append` or `gcompress repair` removes the unfinished tail. While it writes, an append (or a
  table or genes change) keeps the archive's previous end in `<archive>.appending` (beside the file itself when the
  archive is named by a symbolic link), removed when
  it finishes, so that opening the archive meanwhile, or after a killed append, finds the
  footer in use at once rather than by reading back through the tail (0.01 s against 2 s
  behind a 4 GiB tail; a side file that names no complete footer is ignored). Only readers use it: a change and
  `repair`, which cut off what follows the footer, find the footer themselves, and a side file
  that can be neither replaced nor removed stops the change.
  A change planned on a state of the archive that another process has since changed writes nothing,
  and `build`, `subset` and `compact --force` do not replace an archive that is being changed. The appended data is synced
  before the new footer is written, and renames are synced to their directory, so a power
  loss cannot leave a footer in front of data that is not on disk. If only the first bytes of
  the last footer are damaged and its catalogue is intact, the archive is refused rather than
  read as an interrupted append, and `repair` writes those bytes again instead of truncating.
* `extract -O` writes each file as `.<name>.<pid>.tmp` and renames it when complete, so a file
  with its final name is never partial, even if the run is killed. Only a run killed with
  SIGKILL leaves the hidden temporary files that were being written (at most one per thread).
* Tar members of any name length are written, with a ustar prefix or a PAX header.
* Accessions are used as output file names and must not contain `/`, `\`, whitespace or control
  characters; `build` and `extract -O` reject any that do.
* A pack holds fewer than 2^32 bases (its sequence is one stream with 32-bit positions), so
  `--max-pack-bases` is capped at 4,000,000,000 and `build` and `append` refuse, before reading
  any input, a plan with a pack over the limit: in practice a single genome of more than
  4.29 Gbp. Genome sizes come from the fourth column of the table, else from the file size, else
  for gzip from the length in its trailer (zstd: estimated from the file size).
* Genome files may be plain, gzip or zstd, recognised by their first bytes whatever their names.
  The input check refuses bzip2 and xz files.
* The readers treat every length in a file as untrusted: a damaged or hand-made archive gives an
  error, not a panic or a huge allocation.

## Library

The crate is a library as well as a tool; `cargo doc --open` has the overview. The API may
change between 0.x releases.

```rust
let ar = std::sync::Arc::new(gcompress::archive::Archive::open(path)?);
let fasta: Vec<u8> = ar.genome("GCF_000005845.2")?;           // one genome, byte for byte
let ids = ar.ids_in_taxon("g__Escherichia");
// an iterator: genomes are decoded on the thread pool and arrive in no particular order
for genome in ar.stream(ids.clone(), /*verify=*/false) {
    let genome = genome?;                                     // .accession, .taxonomy, .fasta
}
// the callback runs on many threads, in no particular order; `fasta_bytes` is a `&mut Vec<u8>`
// that may be taken (`std::mem::take`) to pass it on without a copy
ar.par_for_each(&ids, /*verify=*/false, |genome, fasta_bytes| { /* ... */ Ok(()) })?;

// contig names and lengths of one genome, without decoding sequence
let g = &ar.catalog.genomes[ids[0] as usize];
let index = ar.read_pack_index(g.pack)?;
for contig in index.contigs(g.index as usize)?.unwrap_or_default() { /* contig.name(), contig.len */ }
// parts of contigs; one result per region
let regions = ["GCF_000005845.2:NC_000913.3:1000001-1001000".parse()?];
for r in ar.fetch_regions(&regions) { let seq = r?.seq; }
```

### Python

[`python/`](python/) is a Python module over the library (PyO3; Python 3.8 or later):

```bash
pip install ./gcompress/python
```

```python
import gcompress
ar = gcompress.Archive("gtdb.gcz")
fasta = ar.get("GCF_000005845.2")                             # bytes
for accession, taxonomy, fasta in ar.genomes(taxon="g__Escherichia"):
    ...
ar.contigs("GCF_000005845.2")                                 # [(name, length, description), ...]
ar.gene_file("GCF_000005845.2", "proteins")                   # str; "gff", "genes" or "proteins"
ar.fetch("GCF_000005845.2", "NC_000913.3", 1001, 2000)        # str
```

Decoding releases the interpreter lock. Each `genomes()` iterator decodes on threads of its
own, so other calls, another iterator included, work inside its loop; one that stops early
raises an exception instead of ending quietly. [`python/README.md`](python/README.md) lists the
rest.
