# The `.gcz` archive format

This describes container version 3, which gCompress writes now. The reasons behind it, and its measurements, are in
[DESIGN.md](DESIGN.md).

## Layout

```
superblock 16 B  "GCZARCH1" | u32 version | u32 reserved
packs            decodable on their own, or after one reference pack; offsets in the catalogue
tables           optional: "GCZT" | u8 1 | rows | columns | column directory | one zstd frame per column
gene blobs       optional: "GCZG" | u8 1, 3, 5 (Prodigal) or 2, 4 (other GFF) | flags | genome directory | column directory | one zstd frame per column
catalogue        "GCZC" | u8 3, 4, 5 or 6 | section table | sections, each a zstd frame
footer 40 B      "GCZFOOT1" | catalogue offset | length | xxh3 | u32 version | u32 reserved
```

## Catalogue

The **catalogue** (version 3) has a head (tool version, time, build parameters, metadata and the
three counts), the pack table, the taxonomy strings in chunks of 16,384 and the genome table in
chunks of 32,768. A genome chunk is laid out by column: accession lengths, accessions, taxon,
pack, index in pack, FASTA bytes, bases, contigs, flags, MD5. Each section is compressed on its
own, so the chunks are decompressed and parsed in parallel: the catalogue of GTDB R232
(901,341 genomes, 27 MB) loads in 0.02 s on 96 threads and 0.03 s on 8, against 0.24 s for the
layout before it, and is 13% smaller.

An archive gets the lowest catalogue version that can hold what is in it, so that older builds
can read as many archives as possible. Each version adds one section, and a later version may be
without those of the versions before it:

| version | written when the archive has | section added |
|---|---|---|
| 3 | nothing of the below | |
| 4 | tables | the tables' directory: name, place, checksum, rows, column names, types and missing counts |
| 5 | genes | the gene sets' directory: name, profile, scores, source; per set the gene blobs, each with its pack, place, checksum and the genomes it holds |
| 6 | marked representatives | one bit per genome, set for the representative genomes |

Two keys of the metadata are read by gCompress itself, and both are optional: `ranks` names the ranks of the
taxonomy, first to last and separated by commas (`build --ranks`), and `representative_column` names the column that
says which genomes are representatives (`representative` without it). They only name columns of the genome table as
`list`, `--where` and SQL show it; nothing stored depends on them, and a reader that does not know them shows them as
metadata.

Container version 3 marks the sequence codec of the single-table literal model ([DESIGN.md](DESIGN.md) §19.4).
Archives of containers 1 and 2 hold packs of the earlier codec, which this version does not
decode: it says so and asks for a rebuild. (Their catalogue versions 1 and 2, one zstd frame
over a single record stream, are still parsed.)

## Packs

A **pack** holds the genomes of one species, or of several small, taxonomically adjacent species
(pooled until `--min-pack-bases`; large species are split at `--max-pack-bases`; a pack that `append` adds with a reference pack is
split at the size of that pack, or at 250 Mbp if it is smaller, unless `--max-pack-bases` is given; with `build --shared-reference`,
large species also have a pack that their others refer to, and these come after all packs without a reference). Each pack stores
five separately compressed streams:

| stream | contents |
|---|---|
| `dir` | per genome: mode, record count, line width, width exceptions, final-newline flag |
| `hdr` | header lines |
| `len` | record lengths |
| `seq` | residues with newlines removed (case and IUPAC kept); codec `gseq` (id 2) or zstd (id 1) |
| `raw` | files that are not regular FASTA, or have CRLF line ends, stored verbatim (`build` and `append` warn about the latter) |

`gseq` is a reference matcher with spaced seeds (forward and reverse-complement matches over everything earlier in the
pack), *jumps* that align the literal predictor to divergent homologues, range-coded tokens, and a literal model that codes
whether the base the alignment predicts is right, then the base from an order-6 table. [DESIGN.md](DESIGN.md) §4.4
describes it in full.

`gseq` payload: `"GSQ5"`, residue/symbol counts, minimum match lengths, anchor end,
block table (symbols and coded bytes per block), zstd(exception runs + lowercase runs), then one range-coded
token stream per block. Decoding needs no index. `"GSQ6"` adds the length and xxh3 of a reference prefix:
the symbols of another pack that matches may point into, used by packs added with `append`.
`"GSQ7"` is a stream in pieces (`--pieces`): after the counts come the length of the reference prefix (0 for none) and, if there is one,
its xxh3, then the minimum match lengths, the block table, and a list of runs (number of blocks, 0 or 1 + the block whose final
statistics they start from), whose block numbers add up to that of the table. There is no anchor end: a block may copy from everything before it.
`append` writes new packs, a new catalogue and footer after the old end of file.

## Checksums

Every genome is checked with `render(parse(x)) == x` before it is stored structurally, and its MD5
is kept in the catalogue. Packs and the catalogue carry xxh3 checksums.
