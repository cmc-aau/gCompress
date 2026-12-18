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
```

A missing accession raises `KeyError`, a bad region `ValueError`, a file that cannot be opened
`OSError`, and damage found while decoding `RuntimeError`.

`gcompress.set_threads(n)` sets the number of decoding threads; call it before the first read.
`gcompress.Archive(path, max_memory=64 * 2**30)` limits how many packs are decoded at once by
their estimated memory.

`tests/test_gcompress.py ARCHIVE GCOMPRESS_BINARY` checks the module against the command-line
tool on any archive.
