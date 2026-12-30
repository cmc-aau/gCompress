# File format

A `.gcz` file is one self-contained archive. This page describes container version 3, which gCompress writes now.

:::{warning}
Until the first release the format may change without notice. Archives of container versions 1 and 2 can no longer be read.
:::

## Layout

```{image} ../_static/file_layout.svg
:alt: "From start to end: superblock, packs, tables, gene blobs, catalogue and footer. The footer points to the catalogue, and the catalogue to everything else."
:width: 820px
```

| Part | Size | Contents |
|---|---|---|
| Superblock | 16 bytes | `GCZARCH1`, then the container version and a reserved field, 4 bytes each |
| Packs | most of the file | the genomes, in groups that are compressed together |
| Tables | optional | tables of per-genome metadata |
| Gene blobs | optional | genes, as coordinates |
| Catalogue | 27 MB for 901,341 genomes | what is in the archive, and where |
| Footer | 40 bytes | `GCZFOOT1`, then the catalogue's offset, length and xxh3 checksum (8 bytes each), the container version and a reserved field (4 bytes each) |

A reader starts at the end: the footer gives the place of the catalogue, and the catalogue that of everything else.
Nothing has to be scanned, so opening an archive takes the same steps whatever its size.

Integers of fixed size are little-endian. All others are variable-length (LEB128): 7 bits to a byte, lowest first. A
string is its length, then its bytes. The order of tables, gene blobs and packs is not fixed, since an update adds new ones
after the old catalogue.

## Changing an archive

Changes only ever add to the end of the file: new packs, tables or genes, then a complete new catalogue, then a new footer.
What was there before stays, including the old catalogue and footer. An update that is interrupted therefore leaves the
previous state intact, and it is found again by looking for the last valid footer.

What a change leaves unused (old catalogues, replaced tables, packs whose genomes were all removed) is reclaimed by
`gcompress compact`.

## Packs

A pack holds the genomes that were compressed together. It can be decoded on its own or, if `append` added it, after the
one pack it refers to. It starts with a short header:

```text
"GCZP" | version (1 byte) | number of genomes | number of streams (1 byte)
per stream: codec (1 byte) | length before compression | length after
the streams, one after the other
```

The genomes' FASTA files are taken apart into five streams, which are compressed separately:

| Stream | Contents | Codec |
|---|---|---|
| `dir` | for each genome: how it is stored, its number of records, line width, lines that are an exception to that width, and whether the file ends with a newline | zstd |
| `hdr` | the header lines | zstd |
| `len` | the length of each record | zstd |
| `seq` | the residues of all genomes, without newlines; lowercase and ambiguity codes are kept | `gseq`, or zstd with `--seq-codec zstd` |
| `raw` | whole files that are not regular FASTA, or that have Windows line ends | zstd |

### The gseq stream

`gseq` is gCompress's own codec for sequence. [](compression.md) explains how it works. Its stream is laid out as:

```text
"GSQ5" | number of residues | number of A, C, G and T
smallest lengths of a match (far, repeated, near) | end of the anchors | number of blocks
per block: number of bases | coded length
exceptions: length | runs of other characters and of lowercase, compressed with zstd
the coded blocks
```

`GSQ6` is the same, with the length and checksum of a reference added after the number of bases. It is used in packs that
refer to another pack. A pack that is referred to never refers to another one itself.

`GSQ7` is a stream in pieces, made with `--pieces`:

```text
"GSQ7" | number of residues | number of A, C, G and T
length of the reference, or 0 | its checksum, if there is one
smallest lengths of a match (far, repeated, near) | number of blocks
per block: number of bases | coded length
number of runs
per run: number of blocks | the block whose statistics they start from + 1, or 0 for none
exceptions: length | runs of other characters and of lowercase, compressed with zstd
the coded blocks
```

There is normally one block. With `--pieces`, each piece is one. With `--anchors N`, the first N genomes are a block, and each later genome is a block of its
own.

## Catalogue

The catalogue is a set of sections, each compressed with zstd on its own so that they can be read in parallel. That of all
901,341 genomes of GTDB R232 loads in 0.02–0.03 s.

```text
"GCZC" | catalogue version (1 byte) | number of sections
per section: kind (1 byte) | number of entries | compressed length
the sections
```

| Kind | Section | Contents |
|---|---|---|
| 1 | Head | version of gCompress, time of creation, settings, free-form metadata, and the numbers of taxa, packs and genomes |
| 2 | Packs | for each pack: offset, length, number of genomes, size of its FASTA, checksum, and the pack it refers to, if any |
| 3 | Taxonomy | the lineages, 16,384 to a section |
| 4 | Genomes | 32,768 to a section, column by column: name, lineage, pack, place in the pack, FASTA bytes, bases, contigs, flags and MD5 |
| 5 | Tables | the name, place, checksum and columns of each table |
| 6 | Gene sets | the name, source and gene blobs of each set |
| 7 | Representatives | one bit per genome |

An archive gets the lowest catalogue version that can hold what is in it:

| Catalogue version | Written when the archive has |
|---|---|
| 3 | none of what follows |
| 4 | tables |
| 5 | genes |
| 6 | marked representatives |

Two keys of the free-form metadata have a meaning for gCompress: `ranks` names the ranks of the taxonomy, and
`representative_column` the column that marks representatives.

## Tables

```text
"GCZT" | version (1 byte) | number of rows | number of columns
per column: name | type (1 byte) | missing values | compressed length | checksum
the columns, each compressed with zstd
```

Rows are in the order of the genomes in the catalogue. Numbers, dates and booleans are stored as byte planes: first the
lowest byte of every value, then the next byte of every value, and so on, which compresses better than whole values. Text
is stored as it is or, where values repeat, as a dictionary and an index per row. A query reads only the columns it names.

## Gene blobs

```text
"GCZG" | version (1 byte) | flags (1 byte) | number of genomes
per genome: its place in the pack | contigs | genes | checksum of its files
number of columns; per column: name | length | compressed length
the columns, each compressed with zstd
```

A blob holds the genes of the genomes of one pack. [](compression.md#genes) says what is stored of a gene. The version
depends on where the genes came from: 1, 3 and 5 for Prodigal and its relatives, and 6 for other
GFF3 files. Versions 2 and 4 are earlier forms of the latter, which are still read.

## Checksums

| Checksum | Covers | Checked by |
|---|---|---|
| MD5 | each genome's FASTA file, decompressed | `verify`, `extract --verify`, `build --verify` |
| xxh3 | each pack, table column, gene blob and the catalogue, as stored | `verify --quick`; the catalogue whenever an archive is opened |
| xxh3 | each genome's rebuilt gene files | `verify` |

## Limits

* A pack holds fewer than 2³² bases (about 4.29 billion), since positions in it take 32 bits. That is also the limit for a
  single genome.
* Names of genomes cannot contain `/`, `\`, spaces or control characters, since they become file names.

## More detail

[`docs/FORMAT.md`](https://github.com/cmc-aau/gCompress/blob/main/docs/FORMAT.md) in the repository is the short reference
for developers. The exact encoding is in the source:
[`archive.rs`](https://github.com/cmc-aau/gCompress/blob/main/gcompress/src/archive.rs) (container),
[`catalog.rs`](https://github.com/cmc-aau/gCompress/blob/main/gcompress/src/catalog.rs),
[`pack.rs`](https://github.com/cmc-aau/gCompress/blob/main/gcompress/src/pack.rs),
[`gseq/`](https://github.com/cmc-aau/gCompress/tree/main/gcompress/src/gseq),
[`table.rs`](https://github.com/cmc-aau/gCompress/blob/main/gcompress/src/table.rs) and
[`genes.rs`](https://github.com/cmc-aau/gCompress/blob/main/gcompress/src/genes.rs).
