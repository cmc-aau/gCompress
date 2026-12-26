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

## Methods it is built on

Related genomes are compressed together: species by species, with small species pooled, and in the order of a phylogenetic tree
if there is one. This follows the phylogenetic compression of MiniPhy:

> Břinda K, *et al.* (2025). Efficient and robust search of microbial genomes via phylogenetic compression. *Nature Methods*
> 22:692–697. <https://doi.org/10.1038/s41592-025-02625-2>

Within a group, each genome is described by copies from all genomes before it, on either strand, as in MBGC2:

> Kowalski TM (2026). MBGC2: Boosting compression via efficient encoding of approximate matches in genome collections.
> *GigaScience* 15:giag008. <https://doi.org/10.1093/gigascience/giag008>

The copies are found with spaced seeds, which PatternHunter introduced. The bases in between are predicted from the closest
relative, much as the copy experts of XM do:

> Ma B, Tromp J, Li M (2002). PatternHunter: faster and more sensitive homology search. *Bioinformatics* 18(3):440–445.
> <https://doi.org/10.1093/bioinformatics/18.3.440>
>
> Cao MD, Dix TI, Allison L, Mears C (2007). A simple statistical algorithm for biological sequence compression. *2007 Data
> Compression Conference (DCC'07)*, 43–52. <https://doi.org/10.1109/DCC.2007.7>

Headers, lengths and sequence are stored in separate streams, as in NAF and Hecate:

> Kryukov K, Ueda MT, Nakagawa S, Imanishi T (2019). Nucleotide Archival Format (NAF) enables efficient lossless
> reference-free compression of DNA sequences. *Bioinformatics* 35(19):3826–3828.
> <https://doi.org/10.1093/bioinformatics/btz144>
>
> Szewczyk K, Rahmann S (2026). Hecate: A Modular Genomic Compressor. *arXiv* 2603.15390. <https://arxiv.org/abs/2603.15390>

`gcompress order` puts similar genomes, and similar species, next to each other. It estimates their similarity from FracMinHash
sketches, and makes and compares them in the way skani does, hashing several parts of a genome side by side on each core:

> Irber L, *et al.* (2022). Lightweight compositional analysis of metagenomes with FracMinHash and minimum metagenome covers.
> *bioRxiv* 2022.01.11.475838. <https://doi.org/10.1101/2022.01.11.475838>
>
> Shaw J, Yu YW (2023). Fast and robust metagenomic sequence comparison through sparse chaining with skani. *Nature Methods*
> 20:1661–1665. <https://doi.org/10.1038/s41592-023-02018-3>

The code is gCompress's own: none was taken from these programs.

## Contributing

[docs/DEVELOPMENT.md](docs/DEVELOPMENT.md) describes the repository, the tests and the design documents.
[CHANGELOG.md](CHANGELOG.md) lists what changed.

## Licence

MIT; see [LICENSE](LICENSE). The licences of the packages compiled into the binaries are in
[THIRD_PARTY_LICENSES.txt](gcompress/THIRD_PARTY_LICENSES.txt).
