# Metadata and SQL

An archive can hold tables with a row per genome: GTDB's metadata, quality estimates, where samples came from. Genomes
can then be selected by any of it.

## Adding a table

```bash
gcompress table add collection.gcz checkm checkm.csv --key genome_id
gcompress table add collection.gcz metadata bac120_metadata.tsv ar53_metadata.tsv
gcompress build -g genomes.tsv -o collection.gcz --table metadata=bac120_metadata.tsv,ar53_metadata.tsv
```

The name (`checkm`, `metadata`) is your choice. A table is read from TSV, or from CSV if the file name ends in `.csv` or
`.csv.gz`; plain, gzip or zstd. Several files are stacked by the names of their columns. Rows are matched to genomes by the
column `accession`, else by the first column, or by the one `--key` names. Rows of genomes that are not in the archive
are left out, with a warning.

| Command | Does |
|---|---|
| `table schema ARCHIVE [NAME]` | lists the tables, or the columns of one; `--summary` adds ranges and missing values |
| `table add ... --replace` | puts a new table in place of the old one |
| `table add ... --merge` | takes over the values of the new file, and keeps all others: this adds a column |
| `table export ARCHIVE NAME` | writes the table as TSV |
| `table drop ARCHIVE NAME` | removes it |

**Types** are worked out from the values: integer, real, boolean, date (`YYYY-MM-DD`) or text. `table add` prints them, and
`--types column=text` sets one. Empty cells, `NA`, `N/A`, `none` and `null` are missing values; `--null unknown` adds
another spelling.

### Details

* **Numbers** come back as they were written if all values of a column have the same number of decimals, else in their shortest
  form: `1.10` in a column with `1.9` becomes `1.1`. A warning names such columns, and `--types version=text` keeps them as they
  are. A column stays text if a number in it has more than about 15 digits or a leading `+`.
* **Booleans** are `t`/`f`, `true`/`false` or `yes`/`no`. They keep their spelling in exports, and are 1 and 0 in SQL:
  `--where gtdb_representative`, not `gtdb_representative = 't'`, which is an error.
* **A name used twice** in a file is an error, and so is adding a table that is there already, without `--replace` or `--merge`.
* **`--merge`** replaces values also with empty cells of the new file. A column keeps its type, except that integers become real
  numbers if a new value is one. Any other value that does not fit is refused with its file and line, and nothing is written;
  `--types column=text` makes the column text.
* **Genomes that are removed** from the archive are hidden from the table too, and come back with it if they are restored. Tables
  are not changed by `append`, so bring them up to a new release yourself. `subset` and `compact` keep the rows of the genomes
  they keep.

## Selecting genomes

`--where` takes an SQL expression, and works with every command that selects genomes:

```bash
gcompress extract collection.gcz --taxon g__Escherichia -O out/ \
    --where "checkm2_completeness >= 95 AND checkm2_contamination < 5"
gcompress list collection.gcz --where "contigs = 1 AND bases > 5000000" --columns accession,species,bases
```

`--sql` takes a whole query and uses the first column of its result. This streams the best genome of each genus:

```bash
gcompress extract collection.gcz --tar --sql "
  SELECT accession FROM (
    SELECT accession, row_number() OVER (PARTITION BY genus
             ORDER BY checkm2_completeness - 5 * checkm2_contamination DESC) AS r
    FROM genomes) WHERE r = 1" > best_per_genus.tar
```

Any other tool can choose the genomes too: `--list -` reads their names from a pipe.

## Queries

```bash
gcompress sql collection.gcz "SELECT genus, count(*) AS n FROM genomes GROUP BY genus ORDER BY n DESC LIMIT 20"
```

The result is TSV, or CSV with `--csv`. The SQL is that of SQLite, with joins and window functions. Queries see:

* **`genomes`**, a row per genome, with the [archive's own columns](exploring.md#list) and those of every table;
* **each table** by its own name, with the columns it was stored with.

Things to know:

* Columns of ranks hold names without a prefix: `species = 'Helicobacter pylori'`, where `--taxon` takes
  `s__Helicobacter pylori`.
* `order` and `index` are words of SQL. Write the columns as `"order"` and `"index"`.
* Text goes in single quotes. Double quotes are for names only.
* Queries can only read. They cannot write files or change the archive.
* Sorts and temporary tables are held in memory, within `--max-memory`. `sql --timeout SECONDS` stops a query that takes too
  long.
* A query that finds nothing because of a prefix, or because it read another column of the same name, says so.

Only the columns that a query names are read. On GTDB R232, with a table of 113 columns, `--where` takes about half a second, and a
window function over every genome 2.5 s.

### Columns with the same name

In `genomes`, a name can stand for one column only. A table's column that has the name of one of the archive's own
(`genus`, `taxonomy`, `representative`), or of a column in another table, is called `TABLE_COLUMN` there: the column
`genus` of the table `own` is `own_genus`. gCompress says so when the table is added:

```text
WARN: Table own: 1 column has another name in --where, `list --columns` and SQL's genomes, where the archive has its own column of the same name: genus is own_genus.
```

Nothing stored is renamed: `SELECT genus FROM own` and `table export` use the table's own names.

## Free-form values

`build --meta release=R232` and `append --meta release=R232` record values about the archive as a whole, which `info`
shows. `append --meta release=` removes one.
