# Python module

The module reads archives; building and changing them is left to the command line. It needs Python 3.8 or later, and a
[Rust toolchain](https://rustup.rs) to install:

```bash
pip install ./gcompress/python      # from the top of the repository
```

## Genomes

```python
import gcompress

ar = gcompress.Archive("collection.gcz")
len(ar)                                    # number of genomes
"GCF_000005845.2" in ar
fasta = ar.get("GCF_000005845.2")          # bytes: the FASTA file as it was added

# the genomes of a taxon, of a list, or all of them; they arrive in no particular order
for accession, taxonomy, fasta in ar.genomes(taxon="g__Escherichia"):
    ...
for accession, taxonomy, fasta in ar.genomes(accessions=["GCF_000005845.2", "GCF_000006945.2"], verify=True):
    ...
```

`get` decodes the genome's pack on every call. For several genomes, `genomes(accessions=[...])` decodes each pack once and
uses all threads. Decoding releases the interpreter lock.

```python
ar.accessions(taxon="s__Escherichia coli")               # list of names
ar.accessions(taxon="g__Escherichia", representatives=True)
ar.entries()                                             # (accession, taxonomy, fasta_bytes, contigs, bases, md5) per genome
ar.taxonomy("GCF_000005845.2")
ar.metadata                                              # {"release": "R232", ...}
```

## Contigs and regions

```python
ar.contigs("GCF_000005845.2")                            # [(name, length, description), ...]
ar.fetch("GCF_000005845.2", "NC_000913.3", 1001, 2000)   # str; from 1, both ends included
ar.fetch_regions([("GCF_000005845.2", "NC_000913.3", 1001, 2000), ("GCF_000006945.2", "NC_003197.2")])
```

## Genes

```python
ar.gene_sets                                             # ["prodigal"]
ar.gene_file("GCF_000005845.2", "proteins")              # str: "gff", "genes" or "proteins"
for accession, text in ar.iter_gene_files(kind="proteins", taxon="c__Bacilli"):
    ...
```

## Metadata and SQL

```python
ar.tables                                                # ["metadata"]
t = ar.table("metadata")
t.columns
t["checkm2_completeness"]                                # a list, with None for missing values
t.to_pandas(), t.to_polars()                             # if they are installed

ar.accessions(where="checkm2_completeness >= 95 AND contigs = 1")
ar.sql("SELECT genus, count(*) AS n FROM genomes GROUP BY genus ORDER BY n DESC").to_pandas()
```

## Threads, memory and errors

`gcompress.set_threads(n)` sets the number of threads. `gcompress.Archive(path, max_memory=64 * 2**30)` sets the memory to
plan for.

| Exception | Raised for |
|---|---|
| `KeyError` | a genome that is not in the archive, or a taxon with no genomes |
| `ValueError` | a bad region or query, or an archive that is closed |
| `OSError` | a file that cannot be opened |
| `RuntimeError` | damage found while decoding |

The module comes with type hints, for editors and for tools such as mypy. The
[module's README](https://github.com/cmc-aau/gCompress/blob/main/gcompress/python/README.md) has further details.
