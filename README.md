# gCompress

> [!WARNING]
> gCompress is in active development and should not be used at this time. The archive format
> still changes without notice, and archives written by one version may not be readable by the
> next.

gCompress stores collections of genome assemblies in one small archive that can be read back as a whole, by taxon, or
one genome at a time. Every FASTA file is restored byte for byte. It is a command-line program, and a library for
[Rust](https://cmc-aau.github.io/gCompress/library/rust.html) and
[Python](https://cmc-aau.github.io/gCompress/library/python.html).

All 901,341 genomes of [GTDB](https://gtdb.ecogenomic.org) R232, 3,284 GB of FASTA, take 132.9 GB (24.7× smaller).
gCompress works on any other collection too, with any taxonomy or none.

## Documentation

### **➜ [cmc-aau.github.io/gCompress](https://cmc-aau.github.io/gCompress/)**

| | |
|---|---|
| [Installing](https://cmc-aau.github.io/gCompress/getting_started/installing.html) | requirements, and building from source |
| [Quick start](https://cmc-aau.github.io/gCompress/getting_started/quick_start.html) | from download to archive with 25 genomes |
| [Using gCompress](https://cmc-aau.github.io/gCompress/using/building.html) | building, extracting, updating, metadata and SQL, genes |
| [Using gCompress as a library](https://cmc-aau.github.io/gCompress/library/overview.html) | the Rust crate and the Python module |
| [How gCompress works](https://cmc-aau.github.io/gCompress/how_it_works/file_format.html) | the file format and the compression |

## In short

On the command line:

```bash
gcompress build -g genomes.tsv -o collection.gcz                           # name, FASTA file and taxonomy of each genome
gcompress extract collection.gcz --taxon g__Escherichia -O escherichia/
gcompress extract collection.gcz --genome GCF_000005845.2 -c > ecoli.fna
```

In Python:

```python
import gcompress

ar = gcompress.Archive("collection.gcz")
for accession, taxonomy, fasta in ar.genomes(taxon="g__Escherichia"):
    ...
```

In Rust:

```rust
let ar = Arc::new(gcompress::archive::Archive::open("collection.gcz".as_ref())?);
for genome in ar.stream(ar.ids_in_taxon("g__Escherichia"), false) {
    let genome = genome?;    // .accession, .taxonomy, .fasta
}
```

## Contributing

[docs/DEVELOPMENT.md](docs/DEVELOPMENT.md) describes the repository, the tests and the design documents.
[CHANGELOG.md](CHANGELOG.md) lists what changed.

## Licence

MIT; see [LICENSE](LICENSE). The licences of the packages compiled into the binaries are in
[THIRD_PARTY_LICENSES.txt](gcompress/THIRD_PARTY_LICENSES.txt).
