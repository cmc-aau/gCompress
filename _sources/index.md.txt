# gCompress

:::{warning}
gCompress is in active development and should not be used at this time. The archive format still changes
without notice, and archives written by one version may not be readable by the next.
:::

**gCompress** compresses collections of genome assemblies into a single archive that can still be read quickly: all
genomes at once, the genomes of a taxon, a list of genomes, or part of one contig. Every FASTA file is restored byte
for byte. It is a command-line tool, a Rust library, a Python module and a file format (`.gcz`).

All 901,341 genomes of [GTDB](https://gtdb.ecogenomic.org) R232 take 132.9 GB instead of 3,284 GB of FASTA, which is
24.7 times smaller.

gCompress can:

* **compress** genomes against their relatives, using a taxonomy where there is one and the genomes themselves where
  there is not ([](using/building.md));
* **extract** all genomes, a taxon, a list, or a region of a contig, to files or as a stream
  ([](using/extracting.md));
* **select** genomes with SQL over tables of metadata kept in the archive ([](using/metadata.md));
* **store genes** as coordinates, and write their GFF, gene and protein files on request ([](using/genes.md));
* **update** an archive in place when the collection has a new release ([](using/updating.md));
* **check** every genome against its MD5 ([](using/checking.md)).

gCompress was developed on the GTDB, and most examples here are of the GTDB, but it is not specific to it: genomes
keep the names you give them, and a taxonomy is any lineage, or none.

```bash
gcompress build -g genomes.tsv -o collection.gcz --verify
gcompress info collection.gcz
gcompress extract collection.gcz --taxon g__Escherichia -O escherichia/
```

New here? [Install gCompress](getting_started/installing.md), then follow the
[quick start](getting_started/quick_start.md), which takes 25 genomes from download to archive.

Writing a program? gCompress is also a [Rust and Python library](library/overview.md):

```python
import gcompress

ar = gcompress.Archive("collection.gcz")
for accession, taxonomy, fasta in ar.genomes(taxon="g__Escherichia"):
    ...
```

```{toctree}
:caption: Getting Started
:hidden:

Home <self>
getting_started/installing
getting_started/quick_start
getting_started/your_genomes
```

```{toctree}
:caption: Using gCompress
:hidden:

using/building
using/extracting
using/exploring
using/taxonomy
using/metadata
using/genes
using/updating
using/checking
using/resources
using/commands
```

```{toctree}
:caption: Using gCompress as a Library
:hidden:

library/overview
library/python
library/rust
```

```{toctree}
:caption: How gCompress Works
:hidden:

how_it_works/file_format
how_it_works/compression
```

```{toctree}
:caption: Validation
:hidden:

validation
```

```{toctree}
:caption: About
:hidden:

about/about
about/changelog
```
