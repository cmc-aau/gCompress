# Genome metadata tables and SQL selection (design 2026-12-19, built 2026-12-20)

Built. This document describes how gCompress stores tables of per-genome metadata in an archive, and how a set
of genomes is then chosen with SQL over them. It was written as a design, measured with probes (§8), and then
built; §10 lists where the build differs from the draft, with your answers to its questions, and §5.5 and §6
give the numbers measured with the built code on R232's metadata. Every number is from R232 on this host.

**In short.** Two layers.

1. **For people with their own tools**: tables are stored in the archive, exported as TSV, readable from the
   Python module, and any list of accessions can be piped into `extract --list -`. No query engine is involved.
2. **For people who don't program**: a filter or query written on the command line (`--where`, `--sql`,
   `gcompress sql`), run by SQLite compiled into gCompress (2.7 MB more binary, no new compiler) through a
   virtual table, so nothing is loaded into SQLite first and only the columns a query names are decoded.

Tables are stored in a column format of gCompress's own. Nothing in the design knows about GTDB's columns:
GTDB's metadata is the example, not a special case. DuckDB, Polars, DataFusion, a Parquet-based filter engine
and CEL, a filter language, were measured as alternatives (§3).

## 1. What is wanted

- **Any per-genome table.** The GTDB metadata (113 columns: CheckM2 completeness and contamination, assembly
  statistics, NCBI fields, 16S hits), or a user's own table. Several tables in one archive, each with a name.
- **Selection by criteria.** "Complete, uncontaminated genomes of *Escherichia* isolated in Denmark" should be
  one command that feeds the same `extract`, `list` and `subset` paths as `--taxon` and `--list`.
- **Two kinds of user.** People who program want the table in their own tools (Python, R, DuckDB, `csvtk`) and
  to hand gCompress a list of accessions. People who don't need to say what they want on the gCompress command
  line, in a language they may already know from a spreadsheet or database course: SQL's `WHERE`.
- **Not tied to GTDB.** Any table keyed by the archive's accessions works; no column name or meaning is built
  in. The same archive format serves a collection of genomes that has nothing to do with GTDB.
- **No cost to what works now.** Looking up one genome in R232 takes 0.12 s, mostly the catalogue load
  (DESIGN §19.1). A metadata table must not be read unless a query uses it. The tool should stay small and
  build with the system compiler.
- **Releases.** `append` updates an archive to the next GTDB release; the metadata changes for old genomes too
  (new CheckM2 version, new NCBI fields), so a table must be replaceable without rewriting packs.

## 2. The data

R232's two GTDB metadata files (bacteria and archaea), joined:

| | |
|---|---|
| Rows | 901,341, one per genome, keyed by `accession` (`RS_GCF_…`, `GB_GCA_…`; the prefixes are taken off before the files are given to gCompress, §4) |
| Columns | 113. Inferred types: 55 integer, 16 floating point, 5 boolean (`t`/`f`), 2 date, 35 text; missing values written `none` |
| Plain TSV | 1.19 GB |
| TSV, zstd −19 | 168 MB |
| Parquet, typed, zstd 19 | 121.5 MB |
| Probe column store (typed columns, zstd 19 per column, no dictionaries) | 163.6 MB |
| **gCompress table as built** (§4.1: dictionaries, byte planes, decimal reals) | **138.5 MB** |
| Share of the 133 GB archive | 0.10% |

The archive's catalogue already holds, per genome: accession, taxonomy, pack and index, FASTA bytes, bases,
contigs, MD5 and whether it is stored verbatim. Those are available to SQL without any table (§5.2). Since the
third review it can also record which genomes are representatives (the column `representative`, or the name
`--representative-column` gives it; set by `--representatives FILE` of `build` or `append`); the GTDB table has its
species representatives as `gtdb_representative`.

## 3. Choice of engine

Measured on R232's metadata (§8). Query times are whole processes, warm page cache. The DuckDB, Polars,
DataFusion and WHERE-only probes read the Parquet file; the SQLite probes read their own storage.

| Engine | Binary (stripped; a bare probe is 0.8 MB) | Crates | Compiling it | Filter of §8 | Text search | Best per species (window) | SQL |
|---|---|---|---|---|---|---|---|
| **SQLite 3** (`rusqlite` 0.44, bundled) through a **virtual table** over a column store | **3.5 MB** | **14** | 1–2 min; the system GCC 8.5 is enough | 0.35–0.37 s, 124 MB | 0.60 s | 2.4 s, 337 MB | full (joins, window functions, aggregates); one thread |
| SQLite 3, a stored database file | 2.9 MB | 14 | 66 s | 3.3 s, 1.2 GB (decompressing 1.04 GB first) | | | full |
| WHERE-only: `parquet` + `arrow` kernels + `sqlparser` | 19.8 MB | 83 | about 2 min | 0.05–0.06 s, 18 MB | 0.17 s | not possible | conditions only |
| DuckDB 2.0.1 | 51 MB | 86 | 5.5 min, 43 CPU min; GCC 13 (system GCC 8.5 fails) | 0.14 s, 134 MB | 0.14 s | 0.30 s (per genus), 530 MB | full; parallel |
| Polars 0.53 (`lazy`, `sql`, `parquet`) | 74.6 MB | 351 | 10.8 min | 0.06 s, 75 MB | 0.07 s | 0.66 s, 247 MB | most of SELECT |
| DataFusion 54 | 94.8 MB | 288 | 7.5 min, 37 CPU min | 0.06–0.07 s, 88–100 MB | 0.08 s | 0.66 s, 643 MB | full; parallel |
| CEL (`cel` 0.16, defaults: regex, dates) over the column store | 6.6 MB | 51 | 22 s | 0.24 s on 16 threads, 0.88 s on one; 81 MB | 0.53 s case-sensitive; 9.0 s case-insensitive (`matches`) | not possible | filter expressions only |
| CEL, no default features | 2.8 MB | 36 | 16 s | the same | case-sensitive only | not possible | filter expressions only |

gCompress is 3.9 MB stripped today, with 9 direct dependencies, and builds in under a minute with the system
compiler.

- **Polars and DataFusion are heavier than DuckDB, not lighter.** The probes were built with Rust 1.91, which
  their newest releases (Polars 0.54–0.55, DataFusion 55–56) do not support, so older releases were measured.
  gCompress now builds with Rust 1.100 (DESIGN §21), where the newest would build; there is no reason to expect
  them to be smaller.
- **CEL is no smaller than SQLite and does less.** CEL (Google's Common Expression Language) is made for
  filters, and is safe by design: it cannot loop, call out or touch files. Its expressions are evaluated per
  genome, so they spread over threads: the filter took 0.24 s on 16 threads, against SQLite's 0.35 s on one.
  But without its default features it is 2.0 MB against SQLite's 2.7 MB; it can filter but not count, group
  or rank; its syntax (`&&`, `.startsWith("Denmark")`) is a programmer's; a missing value turns an expression
  into an error, which has to be read as "no match" (331,674 rows did so in the filter above); and
  case-insensitive search goes through a regular expression that this implementation compiles again for every
  genome (9.0 s). SQL's `WHERE` reads more like plain English (`AND`, `LIKE 'Denmark%'`) and is the one query
  language many scientists have met.
- **SQLite is the only light engine with full SQL.** It needs no newer compiler, and it is the most heavily
  tested SQL engine there is. Two ways to feed it were measured. A stored SQLite database file is 1.04 GB for
  this table (184 MB compressed) and has to be decompressed before every query: 3.3 s and 1.2 GB of memory.
  Through a **virtual table**, SQLite asks gCompress for the values of each row as it scans, so nothing is
  loaded into SQLite first; only the columns the query uses are decoded. That is the design here.
- **The WHERE-only engine** is the fastest and leanest per query, but it is six times SQLite's size and can do
  no joins, aggregates or window functions, so "best genome per genus" or a count by genus would be impossible.
- **The cost of SQLite** is speed on whole-table work. Filters take 0.2–0.6 s against 0.06–0.14 s, and a
  window function over all 900,000 rows takes 2.4 s against 0.3–0.7 s, on one thread. In the probe, decoding
  the columns took more than half of a filter's time (0.21 s of 0.35 s), and most of that was building one
  string object per accession, which a real decoder would not do. (As built, a filter takes 0.4–0.65 s for
  the whole process, of which 0.2 s is opening R232's catalogue, which the probe did not do; §5.5.)
- **What is given up** is a standard file format inside the archive. Tables are exported as TSV, which any of
  the engines above converts to Parquet in one command (§5.1).

SQLite is built in, not optional: 2.7 MB and about a minute of compile time do not need a feature flag. It is
still behind a cargo feature, `sql`, on by default, for anyone who wants it out.

## 4. Storing tables in the archive

### 4.1 Layout

A table is stored as a **blob** between the packs and the catalogue, the way a pack is.

```
superblock
pack 0 … pack N
table blob "metadata"    ← new
catalogue (sections)     ← new section kind 5: the table directory
footer
```

The blob is a column store:

```
"GCZT" | version | rows | columns
column directory: name, type, null count, offset, length, xxh3   (one entry per column)
column 0 (always the accession): one zstd frame
column 1 … column N: one zstd frame each
```

Every frame starts with a flag byte and, when some values are missing, a presence bitmap (one bit per row);
then come the present values:

| Type | Encoding inside the zstd frame |
|---|---|
| integer (also boolean, as 0/1) | zigzag, in **byte planes**: the width (bytes the largest value needs), then the lowest byte of every value, then the next byte of every value, and so on |
| real | when every value is a decimal of at most 15 digits after the point (as numbers read from text are), the number of digits k and the values times 10^k as integers in byte planes; otherwise the IEEE 754 bits in byte planes. Mode 2 (REVIEW.md U10) is the decimal form for a column whose every value was written with the same k digits in plain notation: it is read back, and exported, with those k digits (`0.10` stays `0.10`); mode 1 drops trailing zeros (`0.1`). Readers before U10 refuse mode 2 |
| text | either the strings' lengths and then their bytes, or, when fewer than a quarter of the values are distinct, a dictionary and the dictionary index of every value |
| date | as integer: days since 1970-01-01, shown as `YYYY-MM-DD` |

Each column is its own zstd frame (level 17; 19 until REVIEW.md E10, which took a table's encoding from
20.5 s to 8.0 s on R232 for 1.5% more bytes), so a query reads and decodes only the columns it names. Byte
planes put bytes of like entropy together, which zstd compresses better than varints; the decimal form stores
`54.71225475460901` as an integer rather than as the double nearest to it. On R232's metadata, against the
probe's 163.6 MB: dictionaries and byte planes gave 146.8 MB, and the decimal reals 138.5 MB (Parquet:
121.5 MB). By type: text 57.1 MB, integers 58.1 MB, reals 20.2 MB, dates 2.7 MB, booleans 0.4 MB. The largest
columns are `gc_percentage` and `coding_density` (6.0 and 5.6 MB, 15 significant digits each) and text that
differs on every row (`ncbi_strain_identifiers`, `ncbi_assembly_name`, `accession`: 3–4.5 MB each).

The reader follows the rules of DESIGN §19.1: every count and length is checked against the bytes that hold
it before anything is allocated, and each frame's xxh3 is checked before it is decompressed.

The catalogue gets one new section, the **table directory**, with one entry per table:

| Field | Example |
|---|---|
| name | `metadata` (lowercase letters, digits, `_`, at most 64; a valid SQL identifier, not `genomes`, not starting `sqlite_`) |
| offset, length, xxh3 | where the blob is in the file, and its checksum |
| rows, columns | 901,341; 113 |
| schema | column names, types and missing counts, so `table schema` and `info` need not read the blob |
| source, added | the input files' names (and, after `--merge`, both tables'), and when it was added |

The directory is a few kilobytes, so opening the archive costs the same as today. The blob is read only when
a query names the table.

**Versioning.** The reader today accepts exactly head, packs, taxonomy and genome sections (`catalog.rs`,
`from_stored`). The table directory makes the catalogue version 4. An archive without tables is still written
as version 3, so archives that don't use metadata stay readable by older builds; an older build given a
version 4 catalogue says "unsupported catalogue version 4". The footer and pack formats do not change.

### 4.2 The key

Column 0 holds accessions, taken from the column `--key` names. On import the spaces around them are trimmed, as
`--list` does, and the column is named `accession`. Nothing else is taken off: since gCompress is not tied to GTDB
([DESIGN.md](DESIGN.md) §31), a key must be the accession as the archive has it. GTDB's metadata files write
`RS_GCF_…` and `GB_GCA_…`, so the prefix is removed first (`sed -E 's/^(RS|GB)_//'`). Rows left out because of it are
counted in a warning of their own, and a table none of whose keys match is refused with that hint.

- Rows whose accession is not in the archive, and rows with no accession, are dropped, with a count in a
  warning.
- Genomes with no row are allowed; they read as NULLs.
- Duplicate keys are an error, naming both lines.
- A column other than the key may not be named `accession`.
- Rows are stored in the catalogue's order of genomes (the order of the packs; for `append`, the archive's
  genomes, then the new ones in the genome table's order). The draft proposed this and the first build stored
  input order, since a query reads a whole column either way; the second review (REVIEW.md E10) measured
  catalogue order 22% smaller on R232's metadata (138.5 to 107.5 MB at zstd 19), as neighbouring genomes
  have similar values.

### 4.3 Types

gCompress infers each column's type from all its values: integer if every value parses as one, then real,
then boolean (`t`/`f`, `true`/`false`), then date (`YYYY-MM-DD`), else text. `''`, `NA`, `N/A`, `na`,
`n/a`, and `none` and `null` in any case (`None`, `NULL`) are read as NULL (GTDB writes `na`: `ncbi_isolate` has 425,586 of them in R232).
`--types col=TYPE,…` overrides a column. No other library is needed for this. `table add` (and `build` and
`append` with `--table`) logs the inferred types, a line per type with the column names; `table list` and
`table describe` are other names for `table schema`. A boolean reads as 1 and 0 in SQL; `--summary` says so, and comparing one with text (`= 't'`) is an error.

### 4.4 Commands that write tables

```
gcompress build  -g genomes.tsv -o r232.gcz --table metadata=bac120_metadata_r232.tsv.gz,ar53_metadata_r232.tsv.gz
gcompress append r232.gcz -g new.tsv --table metadata=bac120_metadata_r233.tsv.gz,ar53_metadata_r233.tsv.gz
gcompress table add    r232.gcz metadata FILE…   [--key accession] [--types col=TYPE,…] [--replace | --merge]
gcompress table drop   r232.gcz metadata
gcompress table export r232.gcz metadata [-o metadata.tsv] [--columns …] [--no-header]   # TSV
gcompress table schema r232.gcz [metadata | genomes] [--summary]   # without --summary, from the directory alone
```

Every table is named by the user: an archive can hold several, added over time, and nothing in gCompress
gives one name a meaning. `metadata` is used for GTDB's table in these examples.

- `--key COLUMN` names the column of accessions (default: `accession`, else the first column).
- `--table NAME=FILE[,FILE…]` takes TSV or CSV (by extension), plain, gzip or zstd. Several files are stacked
  by column name (columns missing from a file are NULL for its rows), which is how GTDB's separate bacterial
  and archaeal files become one table.
- The name `--table` is chosen so as not to collide with the existing `--meta KEY=VALUE`, which records
  archive-wide values in the catalogue head.
- `table add` and `table drop` are an `append` with no new genomes: the new blob, a new catalogue and a new
  footer go after the current footer, so they are crash-safe in the same way (an interrupted write leaves the
  previous state, and `repair` trims it).
- A replaced or dropped table's old blob becomes unused space, which `info` reports and `compact` removes, as
  for old catalogues.
- `table add` refuses a name that is already in the archive unless `--replace` or `--merge` is given.
  `--replace` swaps the table. `--merge` keeps the old rows for genomes the new file does not mention, takes
  the new file's values for the rest, and has the union of the columns. A column the new file lacks keeps its
  old values (before the third review, B57, the genomes in the new file lost them); with several new files, that holds
  for each file and its rows. A column keeps its stored type, and a new value that does not fit is refused unless `--types`
  changes the type (REVIEW §14, B73 and B74). With GTDB, where every release ships a full
  table, `--replace` is the right choice. `append --table` and `build --table` replace.
- `append` leaves tables as they are. Keeping a table in step with a new release is the user's job (`append
  --table`, or `table add --replace`); rows for genomes the append removes read as nothing, since `genomes`
  holds only the genomes in the catalogue.

### 4.5 Other commands

- `subset` and `compact` rewrite each table to the genomes they keep (decode, filter, encode; seconds).
- `verify` checks each blob's xxh3 and each column's and decodes every column; `verify --quick` checks the
  checksums only.
- `info` lists the tables (name, rows, columns, stored size, source, when added), and counts the blobs of
  replaced and dropped tables as unused space that `compact` reclaims.
- `list --columns` gains every column of `genomes`, e.g. `--columns accession,species,checkm2_completeness`;
  tables are read only when one of their columns is named.

## 5. Querying

### 5.1 Layer 1: the table in other tools

Everything a programmer needs, with no query engine in gCompress:

```
gcompress table export r232.gcz metadata > metadata.tsv            # TSV, header included
gcompress table export r232.gcz metadata --columns accession,checkm2_completeness,ncbi_country
gcompress extract r232.gcz --list - -O out/ < accessions.txt   # any list, from any tool
```

```python
import gcompress
ar = gcompress.Archive("r232.gcz")
ar.tables                                 # ['metadata']
t = ar.table("metadata")                  # t.columns, t["checkm2_completeness"], t.to_dict(), t.to_pandas(), t.to_polars()
keep = [a for a, c in zip(t["accession"], t["checkm2_completeness"]) if c is not None and c >= 95]
for accession, taxonomy, fasta in ar.genomes(accessions=keep): ...
# or with SQL, as on the command line
keep = ar.accessions(where="checkm2_completeness >= 95", taxon="g__Escherichia")
for accession, taxonomy, fasta in ar.genomes(where="checkm2_completeness >= 95"): ...
ar.sql("SELECT genus, count(*) AS n FROM genomes GROUP BY genus").to_pandas()
```

```
duckdb -noheader -list -c "SELECT accession FROM read_csv('metadata.tsv') WHERE checkm2_completeness >= 95" \
  | gcompress extract r232.gcz --list - -O out/
csvtk filter2 -t -f '$checkm2_completeness >= 95' metadata.tsv | cut -f1 | gcompress extract r232.gcz --list - -O out/
```

- `--list -` reads accessions from stdin.
- `Archive.table` and `Archive.sql` in the Python module (`python/`, PyO3) return a `Table` of decoded columns
  (integers, floats, booleans, and dates as `YYYY-MM-DD` strings; `None` where missing); `to_pandas()` and
  `to_polars()` convert when those packages are installed, so the module itself gains no dependency.
- Export writes the values as stored (NULL as an empty cell; a tab or line break inside a value as a space),
  so a table goes out as it came in, but for the spelling of missing values.
  On R232's metadata every other cell matched the input, but for 24 e-values written `1.44e-7` instead of
  `1.44e-07`. A real column written with a fixed number of decimals keeps them (mode 2, §4.1). CSV comes from `gcompress sql --csv`.

### 5.2 Layer 2: what SQL sees

On a query, gCompress opens an in-memory SQLite connection and registers virtual tables. A virtual table is
SQLite's interface for data held by the program: SQLite asks for one row and column at a time, and gCompress
answers from its own arrays. Nothing is copied into SQLite.

- **`genomes`**: one row per genome in the archive, in catalogue order, with
  - the catalogue's columns, named as in `list --columns`: `accession, pack, index, fasta_bytes, contigs, bases,
    md5, verbatim, taxonomy, domain, phylum, class, order, family, genus, species` (`order` is a reserved word
    in SQL and has to be written `"order"`, and so is `index`; a name in double quotes that is no column is an
    error, not text as SQLite would have it);
  - every column of every table, under its own name, or `TABLE_COLUMN` where the catalogue or another table
    has a column of that name (the commands that store a table say which). A genome
    with no row in a table reads NULL there.
- **one virtual table per stored table**, by its name (`metadata`), with `accession` and its own columns, for
  queries that want only that table.

`gcompress table schema ARCHIVE genomes` lists every column of `genomes` with its type and where it comes from.

Because a table's rows are matched to genomes by accession when it is opened, `genomes` already is the
catalogue joined with every table: `--where` needs no SQL join, and `IS NULL` finds genomes that have no row.

Columns are decoded before SQLite reads them, in parallel, when the query's text names them, and otherwise the
first time SQLite asks for one; so a query pays only for the columns it uses. Removed genomes are not in
`genomes`.

### 5.3 Selecting genomes

The shared `Selection` options (`--all`, `--taxon`, `--genome`, `--list`) gain two:

```
--where EXPR     genomes for which EXPR is true; any column of `genomes`
--sql QUERY      any query; its first column is taken as accessions
```

`--where EXPR` runs `SELECT rowid FROM genomes WHERE (EXPR)`. When it is given with `--taxon`, `--genome`,
`--list` or `--sql`, it **narrows** them: the result is the genomes they select for which EXPR is also true.
(Those four add to each other; `--where` is a filter, not another source.) The virtual table then scans only
those genomes, so a `--where` inside one genus looks at a few thousand rows, not 900,000. Alone, or with
`--all`, it filters all genomes. `--where` and `--sql` cannot be combined with `--region`.

```
# complete, clean E. coli from Denmark
gcompress extract r232.gcz --taxon "s__Escherichia coli" \
    --where "checkm2_completeness >= 95 AND checkm2_contamination < 5 AND ncbi_country LIKE 'Denmark%'" -O out/

# all species representatives with a 16S rRNA gene of at least 1,400 bp
gcompress list r232.gcz --where "gtdb_representative AND ssu_length >= 1400" --columns accession,species,ssu_length

# the best genome of each genus, by CheckM2 quality
gcompress extract r232.gcz --tar -c --sql "
  SELECT accession FROM (
    SELECT accession, row_number() OVER (PARTITION BY genus
             ORDER BY checkm2_completeness - 5 * checkm2_contamination DESC) AS r
    FROM genomes) WHERE r = 1" > best_per_genus.tar

# a subset archive of MIMAG high-quality genomes
gcompress subset r232.gcz --where "mimag_high_quality" -o r232_hq.gcz
```

With `--sql`, an accession the query returns that the archive lacks is reported the way `--list` reports one.
A query that returns no genomes is a warning ("No genomes match --where.", "The query returned no genomes."),
as an empty `--taxon` is, and `subset` refuses it ("no genomes selected").

### 5.4 Exploring

```
gcompress sql r232.gcz "SELECT genus, count(*) AS n, avg(checkm2_completeness) FROM genomes
                        GROUP BY genus ORDER BY n DESC LIMIT 20"
gcompress sql r232.gcz --csv "…" > out.csv
```

`gcompress sql` prints any query's result as TSV (header included), for counting and checking a filter
before extracting. It is the same connection as `--sql`, so a query can be tried here and then passed to
`extract`.

To help someone write a filter without knowing the table, `gcompress table schema r232.gcz metadata --summary`
lists each column with its type, how many values are missing, and its range (numbers, dates) or the number of
distinct values and the most common ones (text, booleans); `table schema r232.gcz genomes --summary` does the
same for every column of `genomes`. `--help` for `--where` shows three examples. A misspelt column name gets
the closest names in the error message, and points to `table schema ARCHIVE genomes`.

### 5.5 How a query runs

1. Open the archive as today (catalogue only).
2. For each table, read its directory (the start of the blob) and check it against the catalogue's entry;
   decode the accession column and match each row to a genome id (an array of 901,341 row numbers, none where
   a genome has no row), through a hash map of the table's keys probed in parallel. The rest of the blob is
   read a column at a time, when a column is decoded, so a query reads only the frames it uses; each frame's
   own xxh3 is checked then. (The draft read the whole blob and checked its xxh3: 0.12 s for 138 MB.)
3. Register the virtual tables; restrict `genomes` to the genomes `--taxon`, `--genome`, `--list` or `--sql`
   selected, if any.
4. Lock the connection down (§5.6), decode the columns the query names in parallel, then run the query.
5. Continue down the existing path (`extract`, `list`, `subset`) with the genome ids `--where` returns, or
   with the accessions `--sql` returns, resolved as `--list` resolves them.

Steps 2–4 are skipped when no `--where`, `--sql` or table column is used, so other commands are unchanged.

Measured with the built code on R232 (901,341 genomes, the 113-column table), the whole process, warm page
cache, median of three; for comparison, the SQLite probe of §8:

| Query | As built | Resident memory | Probe |
|---|---|---|---|
| Open only (`list` without tables) | 0.21 s | 242 MB | |
| CheckM2 and country filter (4 columns), 3,176 genomes | 0.65 s | 249 MB | 0.35–0.37 s, 124 MB |
| Text search over two text columns (`LIKE '%soil%'`), 17,387 genomes | 0.61 s | 249 MB | 0.60 s, 174 MB |
| One accession, every column (`sql "SELECT * FROM metadata WHERE accession = …"`) | 0.45 s | 240 MB | 0.19 s, 70 MB |
| Representatives with a long 16S gene, 68,578 genomes | 0.48 s | 244 MB | 0.24 s, 97 MB |
| `--taxon f__Enterobacteriaceae --where "checkm2_completeness >= 99"`, 136,253 genomes | 0.42 s | 241 MB | |
| Best genome per species (window function over all rows), 199,924 genomes | 2.48 s | 306 MB | 2.4 s, 337 MB |
| `sql` count and mean by genus over all genomes | 1.08 s | 236 MB | |
| `list --columns accession,species,checkm2_completeness,ncbi_country`, all genomes | 0.97 s | 242 MB | |
| `table export` (all 113 columns, 1.19 GB of TSV) | 2.05 s | 2.8 GB | |
| `table schema metadata --summary` | 2.56 s | 3.0 GB | |
| Python: `Archive(…)`, then `accessions(where=…)` for the filter above | 0.14 s, then 0.38 s | | |

The probe opened no catalogue; as built, 0.2 s of every query is opening R232's (genome table, taxonomy,
packs), and matching the table's 901,341 keys to genomes takes about 0.1 s. So `--where` adds 0.2–0.45 s to
the open, less within a taxon. Against what usually follows (`extract` of the 3,176 genomes is minutes of
decoding) that is small; for `list` and `gcompress sql` it is the whole cost. Export and the summary decode
every column and so hold the whole table (2.8–3.0 GB); they format and summarise in parallel.

### 5.6 Safety

- **Untrusted archives.** The blob is read by gCompress's own decoder, under the same rules as the catalogue
  and pack readers (REVIEW B18, B19): no third-party parser sees archive bytes. SQLite sees only values.
- **What SQL can reach.** SQLite has no functions that read files, but `ATTACH` creates and writes database
  files and `load_extension` loads code. The connection is in memory; extension loading stays off (the
  `rusqlite` default); `SQLITE_LIMIT_ATTACHED` is set to 0; `SQLITE_DBCONFIG_DEFENSIVE` is on; and an
  authorizer refuses `ATTACH`, `PRAGMA` and any write. That makes `--sql` safe to pass through scripts that
  build queries from other people's input.
- **Runaway queries.** Ctrl-C ends a query as it ends any command; nothing is written by one.
- **Query errors** are SQLite's messages, with the closest column names for a misspelt one and a hint to use
  `gcompress table schema ARCHIVE genomes`; a refused statement says that queries may only read.
- **Unsafe code.** The `rusqlite` virtual-table interface requires `unsafe impl` of its traits; `sql.rs` is
  the third place in gCompress that allows `unsafe` (DESIGN §19.8).

## 6. Costs, summarised

| | Cost |
|---|---|
| Archive size | 109.1 MB for R232's GTDB metadata (0.08% of the archive), against 121.5 MB as Parquet; 138.5 MB in input order at zstd 19, as first built |
| Opening an archive, all commands that do not use tables | none: the directory is a few kB of the catalogue |
| A `--where` query on R232 | 0.2–0.45 s on top of the 0.2 s open; less inside a taxon; 2.5 s for a window function over all genomes |
| `table add` with R232's metadata (1.19 GB TSV) | 18.7 s and 3.6 GB peak since REVIEW.md E10 (zstd 17, rows in catalogue order; 35.0 s and 4.2 GB before, on the same 96-thread machine and archive). As first built: 30.5 s, 191 CPU s, 4.4 GB peak memory: about 2 GB holds the text as read, and each of at most 16 threads holds one typed column and a zstd-19 context (on 96 threads it was 33 s and 7.0 GB; on 8, 44 s and 3.2 GB) |
| Binary, stripped | 3.9 MB → 6.4 MB |
| Compiling gCompress | about a minute more (SQLite's C), with the system compiler |

## 7. Alternatives considered

| Alternative | Why not |
|---|---|
| DuckDB, embedded, over Parquet stored in the archive | The fastest (0.14 s per filter, parallel window functions) and keeps Parquet inside, but 51 MB of binary, 86 crates, 5.5 min to compile and GCC 13. An earlier draft of this design used it. It stays the choice if query speed on whole-table work turns out to matter more than size. |
| Polars or DataFusion over Parquet | Heavier than DuckDB (75 and 95 MB, 351 and 288 crates). |
| CEL, a filter language (`cel` crate) | 2.0–5.8 MB, parallel and safe by design, but filters only (no counts, grouping or ranking), a programmer's syntax, missing values as errors, and 9 s for a case-insensitive search (§3). |
| A WHERE-only engine over Parquet (`parquet`, `arrow`, `sqlparser`) | Fastest and leanest per filter, but 20 MB, and no joins, aggregates or window functions. |
| A stored SQLite database file | 3.3 s and 1.2 GB per query to decompress 1.04 GB first. |
| Metadata columns inside the catalogue | Loaded on every open. R232's table is 121–168 MB compressed and 1.19 GB as text, against 27 MB and 67 MB for the whole catalogue, so every one-genome lookup would pay several times today's 0.12 s. |
| A sidecar file next to the archive | Simplest to build, but the archive is no longer one file, the two can drift apart, and `subset`, `compact` and `verify` would have to know about it. |
| Our own filter language (`--filter "checkm2_completeness>=95"`) | Less to depend on, but it grows into a poor SQL: joins, window functions ("best per genus") and aggregates are what make the table useful. |
| Built-in options for common GTDB filters (`--min-completeness`, `--representatives-only`) | Would tie gCompress to the columns of one table from one project. A `--where` covers them in one line. |
| Limbo / Turso (SQLite rewritten in Rust) | Not measured; still in beta. |

## 8. Probes behind the numbers

Throwaway Rust crates in the session scratch directory, each built with `--release`, thin LTO and 16 jobs, on
the host while an R232 rebuild ran at 48 threads (so compile times are rough). The table is R232's
`bac120_metadata_r232.tsv.gz` and `ar53_metadata_r232.tsv.gz` joined (901,341 rows).

| Probe | What it does |
|---|---|
| `base` | `anyhow` and `zstd` only, for the size of a bare program: 0.8 MB stripped, 5 crates |
| `litev` | SQLite (`rusqlite` 0.44, bundled, with `vtab` and `window`). Stores the table as one zstd-19 frame per column, typed (presence byte and fixed-width value, or length and bytes for text), then answers queries through a virtual table, decoding only the columns the query names |
| `lite2` | SQLite with the table as a typed database file, compressed with zstd −19; a query decompresses it to `/dev/shm` and opens it read-only |
| `pqs` | The `parquet` crate reads only the columns an expression names; `sqlparser` parses the expression; `arrow` kernels evaluate it (comparisons, AND/OR/NOT, LIKE/ILIKE, IS NULL) |
| `duckp` | DuckDB with Parquet and Arrow support; also tested the lockdown settings of an embedded DuckDB |
| `pol` | Polars SQL over `read_parquet` |
| `df` | DataFusion over a registered Parquet file |
| `cel`, `celmin` | CEL (`cel` 0.16, with and without its default features) over the `litev` column store: decodes the columns the expression names, binds them per genome and evaluates, on 1 or 16 threads. CEL forms of the queries: `checkm2_completeness >= 95.0 && checkm2_contamination < 5.0 && ncbi_country.startsWith("Denmark")`; `ncbi_isolation_source.contains("soil") \|\| ncbi_organism_name.contains("soil")` (16,678, case-sensitive) or with `.matches("(?i)soil")` (17,387) |

Queries: the filter is `checkm2_completeness >= 95 AND checkm2_contamination < 5 AND ncbi_country LIKE
'Denmark%'` (3,176 genomes); the text search is `ncbi_isolation_source LIKE '%soil%' OR ncbi_organism_name
LIKE '%soil%'` (17,387); the window is `row_number() OVER (PARTITION BY gtdb_taxonomy ORDER BY
checkm2_completeness - 5 * checkm2_contamination DESC) = 1`.

The probes lived in the session's scratch directory and are not kept.

## 9. Implementation

All built, in `src/table.rs` (column store, reading TSV and CSV, `GenomeView`), `src/sql.rs` (the SQLite
virtual tables), `src/catalog.rs` (version 4, the table directory), `src/archive.rs` (writing tables in
`build`, `append`, `subset`, `compact`; `verify`; unused space) and `src/main.rs` (commands), and in the
Python module.

1. `--list -` (stdin).
2. Layer 1, the column store: writer with type inference, dictionaries, byte planes and decimal reals,
   hardened reader; catalogue version 4 with the table directory; `--table`, `table add`, `table drop`,
   `table export`, `table schema [--summary]`; `Archive.table` in the Python module; `info`, `verify`,
   `compact`, `subset`. Tests: round trip of every type and NULL, both real encodings, version 3 still written
   without tables, every single-byte change to a blob caught, and the table directory in the catalogue fuzz
   (`tests/hostile.rs`).
3. Layer 2, SQLite: the `genomes` and per-table virtual tables, `--where`, `--sql`, `gcompress sql`, the
   lockdown of §5.6, `list --columns` with table columns; `Archive.accessions(where=…)`, `Archive.sql` and
   `Archive.genomes(where=…)` in the Python module. `tests/cli.rs` covers the lifecycle: build with a table,
   queries, `table add` from CSV with `--key`, `--merge`, `--replace --types`, subset, compact, removal, drop,
   restore past a dropped blob, `append --table`, and a damaged blob.
4. R232: measured on a copy of the R232 catalogue with sparse packs (§5.5, §6). The table is not yet in the
   shared R232 archives, which are read-only here; adding it is one command:
   `gcompress table add r232.gcz metadata bac120_metadata_r232.tsv.gz ar53_metadata_r232.tsv.gz`.

## 10. Decisions, and where the build differs from the draft

Your answers to the draft's questions:

1. **SQLite's speed** on whole-table work (2.5 s for a window function over all genomes, against 0.3 s with
   DuckDB) is acceptable for a 2.7 MB engine instead of a 50 MB one.
2. **TSV export** is enough; no Parquet export. (`gcompress sql --csv` writes CSV.)
3. **`--where` narrows** `--taxon`, `--genome` and `--list` (and `--sql`).
4. **Nothing GTDB-specific, and the user names every table.** An archive can hold several tables, added over
   time, so there is no default name; GTDB's table is called `metadata` in the examples.
5. **`append` does not require a new table.** Keeping metadata in step with a release is the user's job.

Where the build differs from the draft:

- `table add` refuses an existing name unless `--replace` or `--merge` is given (the draft made `--replace`
  the default).
- Rows were stored in input order at first; since REVIEW.md E10 they are in catalogue order, as the draft had
  it (§4.2).
- Integers and reals are stored in byte planes, reals as scaled decimals where exact (§4.1): 138.5 MB, not
  the hoped-for "near Parquet's 122 MB".
- A query reads the table's directory and then only the frames it decodes, each checked by its own xxh3,
  instead of reading and checking the whole blob (§5.5).
- `table schema genomes` lists the columns of `genomes`; `table export` takes `--columns` and `--no-header`.
- There is no progress handler: Ctrl-C ends a query as it ends any command.
