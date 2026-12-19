# Genome metadata tables and SQL selection: design (draft, 2026-12-19)

Not built yet. This document proposes how gCompress stores tables of per-genome metadata in an archive, and how
a set of genomes is then chosen with SQL over them. Every number is from R232 on this host; the probes behind
them are described in §8.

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
| Rows | 901,341, one per genome, keyed by `accession` (`RS_GCF_…`, `GB_GCA_…`) |
| Columns | 113. Inferred types: 55 integer, 16 floating point, 5 boolean (`t`/`f`), 2 date, 35 text; missing values written `none` |
| Plain TSV | 1.19 GB |
| TSV, zstd −19 | 168 MB |
| Parquet, typed, zstd 19 | 121.5 MB |
| Probe column store (typed columns, zstd 19 per column, no dictionaries) | 163.6 MB |
| Share of the 133 GB archive | 0.09–0.12% |

The archive's catalogue already holds, per genome: accession, taxonomy, pack and index, FASTA bytes, bases,
contigs, MD5 and whether it is stored verbatim. Those are available to SQL without any table (§5.2). It does
not record which genomes are species representatives (`build --representatives` uses the list to order packs
but does not store it); the GTDB table has that as `gtdb_representative`.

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
  string object per accession, which a real decoder would not do.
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
table blob "gtdb"        ← new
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

| Type | Encoding inside the zstd frame |
|---|---|
| integer (also boolean, as 0/1) | null bitmap, then the values as zigzag varints |
| real | null bitmap, then IEEE 754 doubles |
| text | null bitmap, then either the strings with their lengths, or, when fewer than a quarter of the values are distinct, a dictionary and indexes into it |
| date | as integer: days since 1970-01-01, shown as `YYYY-MM-DD` |

Each column is its own zstd frame, so a query reads and decodes only the columns it names. Dictionaries
should bring the size from the probe's 164 MB down to near Parquet's 122 MB, since many text columns repeat
(taxonomy strings, CheckM models, countries). The reader follows the rules of DESIGN §19.1: every count and
length is checked against the bytes that hold it before anything is allocated.

The catalogue gets one new section, the **table directory**, with one entry per table:

| Field | Example |
|---|---|
| name | `gtdb` (lowercase letters, digits, `_`; a valid SQL identifier) |
| offset, length, xxh3 | where the blob is in the file, and its checksum |
| rows, columns | 901,341; 113 |
| schema | column names and types, so `table schema` and `info` need not read the blob |
| source | the input file's name, size and time, and when it was added |

The directory is a few kilobytes, so opening the archive costs the same as today. The blob is read only when
a query names the table.

**Versioning.** The reader today accepts exactly head, packs, taxonomy and genome sections (`catalog.rs`,
`from_stored`). The table directory makes the catalogue version 4. An archive without tables is still written
as version 3, so archives that don't use metadata stay readable by older builds; an older build given a
version 4 catalogue says "unsupported catalogue version 4". The footer and pack formats do not change.

### 4.2 The key

Column 0 holds accessions, taken from the column `--key` names. On import they are normalised the way `--list`
already normalises them (`normalize_accession` trims spaces and drops a leading `RS_` or `GB_`, the prefixes GTDB
adds; other accessions pass unchanged), and the column is named `accession`.

- Rows whose accession is not in the archive are dropped, with a count in the warning.
- Genomes with no row are allowed; they read as NULLs.
- Duplicate keys are an error.
- Rows are stored in catalogue order (pack, then index), so the rows of one taxon sit together.

### 4.3 Types

gCompress infers each column's type from all its values: integer if every value parses as one, then real,
then boolean (`t`/`f`, `true`/`false`), then date (`YYYY-MM-DD`), else text. `''`, `none`, `NA` and `N/A`
are read as NULL. `--types col=TYPE,…` overrides a column. No other library is needed for this.

### 4.4 Commands that write tables

```
gcompress build  -g genomes.tsv -o r232.gcz --table gtdb=bac120_metadata_r232.tsv.gz,ar53_metadata_r232.tsv.gz
gcompress append r232.gcz -g new.tsv --table gtdb=bac120_metadata_r233.tsv.gz,ar53_metadata_r233.tsv.gz
gcompress table add    r232.gcz gtdb FILE…   [--key accession] [--types …] [--replace | --merge]
gcompress table drop   r232.gcz gtdb
gcompress table export r232.gcz gtdb [-o gtdb.tsv]       # TSV, header included
gcompress table schema r232.gcz [gtdb]                    # from the directory; no blob read
```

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
- `--replace` (the default) swaps the table. `--merge` keeps the old rows for genomes the new file does not
  mention and takes the new rows for the rest, with the union of the columns. With GTDB, where every release
  ships a full table, `--replace` is the right choice.

### 4.5 Other commands

- `subset` and `compact` rewrite each table to the genomes they keep (decode, filter, encode; seconds).
- `verify` checks each blob's xxh3 and each column's, decodes every column, and checks the keys are unique.
- `info` lists the tables: name, rows, columns, stored size.
- `list --columns` gains table columns, e.g. `--columns accession,species,checkm2_completeness`.

## 5. Querying

### 5.1 Layer 1: the table in other tools

Everything a programmer needs, with no query engine in gCompress:

```
gcompress table export r232.gcz gtdb > gtdb.tsv            # TSV, header included
gcompress table export r232.gcz gtdb --columns accession,checkm2_completeness,ncbi_country
gcompress extract r232.gcz --list - -O out/ < accessions.txt   # any list, from any tool
```

```python
import gcompress
ar = gcompress.Archive("r232.gcz")
t = ar.table("gtdb")                      # dict of column name -> list; t.to_pandas() / t.to_polars() if installed
keep = [a for a, c in zip(t["accession"], t["checkm2_completeness"]) if c is not None and c >= 95]
for accession, taxonomy, fasta in ar.genomes(accessions=keep): ...
```

```
duckdb -noheader -list -c "SELECT accession FROM read_csv('gtdb.tsv') WHERE checkm2_completeness >= 95" \
  | gcompress extract r232.gcz --list - -O out/
csvtk filter2 -t -f '$checkm2_completeness >= 95' gtdb.tsv | cut -f1 | gcompress extract r232.gcz --list - -O out/
```

- `--list -` (accessions from stdin) is new: today `--list` opens its argument as a file, so `/dev/stdin`
  works on Linux but `-` does not.
- `Archive.table` in the Python module (`python/`, PyO3) returns the decoded columns; `to_pandas()` and
  `to_polars()` convert when those packages are installed, so the module itself gains no dependency.
- Export writes the values as stored (NULL as an empty cell), so a table goes out as it came in.

### 5.2 Layer 2: what SQL sees

On a query, gCompress opens an in-memory SQLite connection and registers virtual tables. A virtual table is
SQLite's interface for data held by the program: SQLite asks for one row and column at a time, and gCompress
answers from its own arrays. Nothing is copied into SQLite.

- **`genomes`**: one row per genome in the archive, in catalogue order, with
  - the catalogue's columns, named as in `list --columns`: `accession, pack, index, fasta_bytes, contigs, bases,
    md5, verbatim, taxonomy, domain, phylum, class, order, family, genus, species` (`order` is a reserved word
    in SQL and has to be written `"order"`);
  - every column of every table, under its own name, or `TABLE_COLUMN` where two tables share a name. A genome
    with no row in a table reads NULL there.
- **one virtual table per stored table**, by its name (`gtdb`), with `accession` and its own columns, for
  queries that want only that table.

Because a table's rows are matched to genomes by accession when it is opened, `genomes` already is the
catalogue joined with every table: `--where` needs no SQL join, and `IS NULL` finds genomes that have no row.

Columns are decoded the first time SQLite asks for one, so a query pays only for the columns it uses. Removed
genomes are not in `genomes`.

### 5.3 Selecting genomes

The shared `Selection` options (`--all`, `--taxon`, `--genome`, `--list`) gain two:

```
--where EXPR     genomes for which EXPR is true; any column of `genomes`
--sql QUERY      any query; its first column is taken as accessions
```

`--where EXPR` runs `SELECT accession FROM genomes WHERE (EXPR)`. When it is given with `--taxon`, `--genome`
or `--list`, it **narrows** them: the result is the genomes they select for which EXPR is also true. (Those
three add to each other today; `--where` is a filter, not another source.) The virtual table then scans only
those genomes, so a `--where` inside one genus looks at a few thousand rows, not 900,000. Alone, it filters all
genomes.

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
A query that returns no genomes is a warning, as an empty `--taxon` is today, and `subset` refuses it ("no
genomes selected").

### 5.4 Exploring

```
gcompress sql r232.gcz "SELECT genus, count(*) AS n, avg(checkm2_completeness) FROM genomes
                        GROUP BY genus ORDER BY n DESC LIMIT 20"
gcompress sql r232.gcz --csv "…" > out.csv
```

`gcompress sql` prints any query's result as TSV (header included), for counting and checking a filter
before extracting. It is the same connection as `--sql`, so a query can be tried here and then passed to
`extract`.

To help someone write a filter without knowing the table, `gcompress table schema r232.gcz gtdb --summary`
lists each column with its type, how many values are missing, and its range (numbers, dates) or most common
values (text). `--help` for `--where` shows three examples. A misspelt column name gets the closest names in
the error message.

### 5.5 How a query runs

1. Open the archive as today (catalogue only: 0.12 s for R232).
2. For each table, read its blob with one positioned read, check its xxh3, decode the accession column, and
   match each row to a genome id (an array of 901,341 row numbers, NULL where a genome has no row).
3. Register the virtual tables; restrict `genomes` to the genomes `--taxon`, `--genome` or `--list` selected,
   if any.
4. Lock the connection down (§5.6), then run the query. A column is decoded the first time SQLite reads it.
5. Turn the returned accessions into genome ids with `Catalog::lookup`, which already serves `--list`, and
   continue down the existing path (`extract`, `list`, `subset`).

Steps 2–4 are skipped when no `--where`, `--sql` or table column is used, so other commands are unchanged.

Measured in the SQLite probe (§8), the whole process, warm page cache:

| Query | Time | Of which decoding columns | Resident memory |
|---|---|---|---|
| CheckM2 and country filter (4 columns), 3,176 genomes | 0.35–0.37 s | 0.21 s | 124 MB |
| Text search over two text columns (`LIKE '%soil%'`), 17,387 genomes | 0.60 s | 0.35 s | 174 MB |
| One accession | 0.19 s | 0.10 s | 70 MB |
| Representatives with a long 16S gene, 68,578 genomes | 0.24 s | 0.16 s | 97 MB |
| Best genome per species (window function over all rows) | 2.4 s | 0.53 s | 337 MB |

So a `--where` on R232 should add about 0.3–0.6 s to today's 0.12 s open, less within a taxon. Against what
usually follows (`extract` of the 3,176 genomes is minutes of decoding) that is small; for `list` and
`gcompress sql` it is the whole cost. The probe decoded one string object per accession; a decoder that keeps
strings in one buffer should take most of the decoding time away.

### 5.6 Safety

- **Untrusted archives.** The blob is read by gCompress's own decoder, under the same rules as the catalogue
  and pack readers (REVIEW B18, B19): no third-party parser sees archive bytes. SQLite sees only values.
- **What SQL can reach.** SQLite has no functions that read files, but `ATTACH` creates and writes database
  files and `load_extension` loads code. The connection is in memory; extension loading stays off (the
  `rusqlite` default); `SQLITE_LIMIT_ATTACHED` is set to 0; `SQLITE_DBCONFIG_DEFENSIVE` is on; and an
  authorizer refuses `ATTACH`, `PRAGMA` and any write. That makes `--sql` safe to pass through scripts that
  build queries from other people's input.
- **Runaway queries.** A progress handler lets Ctrl-C interrupt a long query.
- **Query errors** are SQLite's messages, with a hint to use `gcompress table schema` for column names.

## 6. Costs, summarised

| | Cost |
|---|---|
| Archive size | about 120–165 MB for R232's GTDB metadata (0.09–0.12%); measured 163.6 MB without dictionaries |
| Opening an archive, all commands that do not use tables | none: the directory is a few kB of the catalogue |
| A `--where` query on R232 | about 0.3–0.6 s on top of today's 0.12 s open; less inside a taxon; a few seconds for window functions over all genomes |
| `build`/`append`/`table add` with R232's metadata | tens of seconds to parse 1.19 GB of TSV and compress 113 columns, in parallel (not measured as such; the probe took 245 s with 16 threads at zstd 19, and level 19 can be lowered with little loss) |
| Binary, stripped | 3.9 MB → about 6.6 MB |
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

## 9. Implementation steps

1. `--list -` (stdin). Useful now, with any external tool.
2. Layer 1, the column store: writer with type inference and dictionaries, hardened reader; catalogue version
   4 with the table directory; `--table`, `table add`, `table drop`, `table export`, `table schema
   [--summary]`; `Archive.table` in the Python module; `info`, `verify`, `compact`, `subset`. Tests: round
   trip of every type and NULL, crash during a table write, version 3 still written without tables, hostile
   blobs and directory entries.
3. Layer 2, SQLite: the `genomes` and per-table virtual tables, `--where`, `--sql`, `gcompress sql`, the
   lockdown of §5.6, `list --columns` with table columns.
4. R232: add the GTDB metadata as table `gtdb` to the rebuilt archive with `table add`, and measure §5.5 and §6
   again on the real thing.

## 10. Questions for you

1. Is SQLite's speed on whole-table work (2.4 s for a window function over all genomes, against 0.3 s with
   DuckDB) acceptable for a 2.7 MB engine instead of a 50 MB one?
2. Is TSV export enough for layer 1, now that the table inside is no longer Parquet? (Parquet export would add
   the `parquet` crate: about 10–20 MB, estimated from the 19.8 MB probe that also held `arrow` kernels and `sqlparser`.)
3. `--where` together with `--taxon` narrows the selection (§5.3). Is that the reading you expect?
4. Name of the GTDB table in the R232 archive: `gtdb` (proposed), `meta` or `metadata`? Nothing in gCompress
   depends on the name.
5. Should `append` to a new release require a new table when the archive has one, so that metadata cannot
   silently go stale against the new taxonomy?
