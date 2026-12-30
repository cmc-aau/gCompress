# Python module

The module reads archives. Building and changing them is left to the [command line](../using/building.md).

## Installing

It needs Python 3.8 or later, and a [Rust toolchain](https://rustup.rs) to build it:

```bash
pip install "gcompress @ git+https://github.com/cmc-aau/gCompress.git#subdirectory=gcompress/python"
```

or, from a copy of the repository, `pip install ./gcompress/python`.

## Opening an archive

```python
import gcompress

ar = gcompress.Archive("collection.gcz")   # a str or a pathlib.Path
len(ar)                                    # number of genomes
"GCF_000005845.2" in ar                    # is this genome in it?
ar.metadata                                # {"release": "R232", ...}, from build --meta
ar.close()
```

`with gcompress.Archive("collection.gcz") as ar:` closes the archive at the end of the block.

## Reading genomes

```python
fasta = ar.get("GCF_000005845.2")          # bytes: the FASTA file as it was added

for accession, taxonomy, fasta in ar.genomes(taxon="g__Escherichia"):
    ...
```

`genomes()` takes these selections, alone or together. Without any, it gives every genome.

| Argument | Selects |
|---|---|
| `taxon="g__Escherichia"` | the genomes of a taxon |
| `accessions=["GCF_000005845.2", ...]` | the genomes named: a list, a set, a pandas column or any other iterable of `str` |
| `where="contigs = 1"` | those for which an [SQL expression](../using/metadata.md#selecting-genomes) is true |
| `representatives=True` | the representative genomes |

With `verify=True`, each genome is checked against its MD5.

`get` decodes the genome's pack on every call, which can take seconds for a genome late in a large pack. For several
genomes, `genomes(accessions=[...])` decodes each pack once and uses all threads.

## Looking up genomes

```python
ar.accessions(taxon="s__Escherichia coli")                     # list of names
ar.accessions(taxon="g__Escherichia", representatives=True)
ar.accessions(where="checkm2_completeness >= 95 AND contigs = 1")
ar.taxonomy("GCF_000005845.2")                                 # the lineage, as given
ar.has_representatives                                         # does the archive say which genomes these are?

for accession, taxonomy, fasta_bytes, contigs, bases, md5 in ar.entries(taxon="g__Escherichia"):
    ...
```

## Contigs and regions

```python
ar.contigs("GCF_000005845.2")                            # [(name, length, description), ...]
ar.fetch("GCF_000005845.2", "NC_000913.3")               # str: a whole contig
ar.fetch("GCF_000005845.2", "NC_000913.3", 1001, 2000)   # part of it

ar.fetch_regions([                                       # many at once, in the order asked for
    ("GCF_000005845.2", "NC_000913.3", 1001, 2000),
    ("GCF_000006945.2", "NC_003197.2"),
])
```

Positions count from 1, and both ends are included. `contigs` decodes no sequence.

## Genes

```python
ar.gene_sets                                                       # ["prodigal"]
ar.gene_file("GCF_000005845.2", "proteins")                        # str: "gff", "genes", "proteins" or "transcripts"
ar.gene_files(ar.accessions(taxon="g__Escherichia"), "proteins")   # {accession: str}, all in memory

for accession, text in ar.iter_gene_files(kind="proteins", taxon="c__Bacilli"):   # one at a time
    ...
```

`iter_gene_files` takes the selections of `genomes`, and suits any number of genomes. `set="..."` picks a gene set if the
archive has several. `caller_gc=True` gives `gc_cont` as Prodigal wrote it. Genomes without genes are left out.

## Metadata and SQL

```python
ar.tables                                  # ["metadata"]
t = ar.table("metadata")
t.columns                                  # ["accession", "checkm2_completeness", ...]
t["checkm2_completeness"]                  # a list: int, float, bool, str (dates too), and None if missing
t.to_dict(columns=["accession", "checkm2_completeness"])
t.to_pandas()                              # or t.to_polars(), if they are installed

ar.sql("SELECT genus, count(*) AS n FROM genomes GROUP BY genus ORDER BY n DESC").to_pandas()
ar.sql("SELECT ...", timeout=60)           # stop a query after 60 seconds; Ctrl-C stops one too
```

Columns are decoded when first used. If a result has several columns of one name, they become `name`, `name_2` and so on. Queries see the [same tables](../using/metadata.md#queries) as on the command line.

## Threads

Decoding runs on gCompress's own threads, with the interpreter lock released, so other Python threads go on meanwhile.
`gcompress.set_threads(8)` sets their number, from the next call on; the default is one per core.

Each `genomes()` iterator decodes on threads of its own, so other calls, and other iterators, work inside its loop. The module
works after a `fork`, as in `multiprocessing`: a child process makes new threads.

## Memory

```python
ar = gcompress.Archive("collection.gcz", max_memory=64 * 2**30)
```

This limits how many packs are decoded at once, by their estimated memory. The default is 80% of the memory available to the
process, and `0` sets no limit. Sorts and temporary tables of queries are held to it too. SQLite has one such limit for the
whole process, so with several archives open, that of the archive queried last applies.

## Errors

| Exception | Raised for |
|---|---|
| `KeyError` | a genome that is not in the archive, or a taxon with no genomes; the message says what may have been meant |
| `ValueError` | a bad region or query, a query past its `timeout` or its memory, an option that does not suit the archive, or an archive that is closed |
| `OSError` | a file that cannot be opened |
| `RuntimeError` | damage found while decoding |

An iterator that has to stop early raises an exception, so a loop that ends normally has seen every genome.

The module comes with type hints, for editors and for tools such as mypy, and `help(gcompress.Archive)` describes every call.
