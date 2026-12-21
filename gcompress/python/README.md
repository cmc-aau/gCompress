# gcompress for Python

Read-only access to gCompress archives from Python (3.8 or later), built on the `gcompress`
Rust library with [PyO3](https://pyo3.rs). Decoding runs on gCompress's thread pool with the
interpreter lock released.

```bash
pip install ./gcompress/python
```

That needs a Rust toolchain; pip fetches [maturin](https://www.maturin.rs) to do the build.

```python
import gcompress

ar = gcompress.Archive("gtdb.gcz")
len(ar)                                    # number of genomes
"GCF_000005845.2" in ar
ar.metadata                                # {"release": "R232", ...} from build --meta

fasta = ar.get("GCF_000005845.2")          # bytes: the FASTA file as it was added

# genomes of a taxon, of a list of accessions, or all of them; they arrive in no particular order
for accession, taxonomy, fasta in ar.genomes(taxon="g__Escherichia"):
    ...
for accession, taxonomy, fasta in ar.genomes(accessions=["GCF_000005845.2", "GCF_000006945.2"], verify=True):
    ...

ar.accessions(taxon="s__Escherichia coli") # list of accessions
ar.entries()                               # (accession, taxonomy, fasta_bytes, contigs, bases, md5) per genome
ar.taxonomy("GCF_000005845.2")

ar.contigs("GCF_000005845.2")              # [(name, length, description), ...]; no sequence is decoded
ar.fetch("GCF_000005845.2", "NC_000913.3", 1001, 2000)   # str; positions from 1, both ends included
ar.fetch("GCF_000005845.2", "NC_000913.3")               # the whole contig
ar.fetch_regions([("GCF_000005845.2", "NC_000913.3", 1001, 2000), ("GCF_000006945.2", "NC_003197.2")])
                                           # [str, ...] in the same order; each pack decoded once
```

`get`, `gene_file` and `fetch` decode the genome's pack on every call, which can take seconds
for a genome late in a large pack. For several genomes, the batch calls decode each pack once:
`genomes(accessions=[...])`, `gene_files` and `fetch_regions`.

Genes (`gcompress genes add`), rebuilt from the stored genes and the genome:

```python
ar.gene_sets                               # ["prodigal"]
ar.gene_file("GCF_000005845.2", "proteins")        # str: "gff", "genes" or "proteins"; set="..." picks a set
ar.gene_file("GCF_000005845.2", "gff", caller_gc=True)   # gc_cont as Prodigal wrote it (its files byte for byte)
ar.gene_files(ar.accessions(taxon="g__Escherichia"), "proteins")   # {accession: str}; without genes, left out
```

Tables of per-genome metadata (`gcompress table add`, `build --table`) and SQL over them, as on
the command line (`--where`, `gcompress sql`):

```python
ar.tables                                  # ["metadata"]
t = ar.table("metadata")                   # a Table; columns are decoded when first used
t.columns                                  # ["accession", "checkm2_completeness", ...]
t["checkm2_completeness"]                  # list: int, float, bool, str (dates as "YYYY-MM-DD"), None if missing
t.to_dict(), t.to_pandas(), t.to_polars()  # all, or columns=[...]; pandas or polars if installed

ar.accessions(where="checkm2_completeness >= 95 AND ncbi_country LIKE 'Denmark%'")
ar.accessions(taxon="g__Escherichia", where="contigs = 1")   # `where` narrows `taxon`
for accession, taxonomy, fasta in ar.genomes(taxon="g__Escherichia", where="checkm2_completeness >= 99"):
    ...
ar.sql("SELECT genus, count(*) AS n FROM genomes GROUP BY genus ORDER BY n DESC").to_pandas()
```

`where` and `sql` see the table `genomes`, a row per genome with the catalogue's columns
(`accession`, `bases`, `contigs`, `genus`, ...) and every table's, and each table by its own name.
A bad query raises `ValueError`.

A missing accession raises `KeyError`, a bad region `ValueError`, a file that cannot be opened
`OSError`, and damage found while decoding `RuntimeError`.

`gcompress.set_threads(n)` sets the number of decoding threads, from the next call on. The
module keeps its own thread pool and makes a new one in a child process, so it works after
`fork` (the default start method of `multiprocessing` on Linux before Python 3.14).
`Archive()` takes a `str` or a `pathlib.Path`.
`gcompress.Archive(path, max_memory=64 * 2**30)` limits how many packs are decoded at once by
their estimated memory.

`tests/test_gcompress.py ARCHIVE GCOMPRESS_BINARY` checks the module against the command-line
tool on any archive.
