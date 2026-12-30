# Changelog

The changes in each version of gCompress that matter to its users. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow
[Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## Unreleased

No version has been released yet. Until one is, the archive format may change without notice.

### Added

- `build`: compress genome assemblies into one archive (`.gcz`), by species and in an order made by
  `order`. Every FASTA file is restored byte for byte, and its MD5 is stored.
- `extract`: all genomes, a GTDB taxon, single genomes, lists, contigs or regions; to files, to standard
  output or as a tar stream, optionally compressed with gzip.
- `append`: bring an archive to a new GTDB release in place: add genomes, take over the new taxonomy and
  drop withdrawn genomes. `--dry-run` lists the changes; `repair` undoes one that was interrupted.
- `list`, `taxa`, `info` and `stats`: what an archive holds. `verify`: check every genome against its MD5.
- `subset` and `compact`: a new archive from part of another, or without its unused space.
- Tables of per-genome metadata in the archive, selection with `--where`, and SQL queries with `sql`.
- Genes stored as coordinates, from Prodigal, NCBI, PGAP and other callers. The GFF, gene and protein
  files are written from them on request; `--gene-scores` also keeps Prodigal's scores.
- Genes of eukaryotes: `--files transcripts` (Python: `"transcripts"`) writes the mRNA, tRNA, rRNA and other transcripts of a GFF file, as
  NCBI's `rna_from_genomic.fna`, and a sixth column of the genes table gives a transcript file to check against. The
  files of the 673 annotated fungal genomes of RefSeq come back byte for byte.
- `build --shared-reference [BASES]`: a species larger than one pack gets a reference pack that its other packs copy from,
  so that what its genomes have in common is stored once. For collections with very many genomes of a species: 7,759
  *E. coli* genomes take 104 MB instead of 176 MB, and one of them takes 1.8 s to read instead of 0.8 s. The plan that
  `build --dry-run` prints has a new last column, the pack that each copies from (`-`: none).
- `build --pieces [BASES]` and `append --pieces`: cut genomes into pieces, so that several threads encode and decode one pack.
  Archives are 1–2% larger. With 8 threads, one pack of 388 *E. coli* genomes is built in 12 s instead of 39 s, and the last genome of
  such a pack is read in 0.4 s instead of 2.3 s. Off by default. Archives made with it cannot be read by earlier builds of gCompress.
- `--representatives`: put species representatives at the front of their packs, and select them.
- `build --genes` and `append --genes` take genes of any supported caller with `--gene-profile`. A build
  whose genes are refused leaves an archive at the output path alone, and keeps the new one, without
  genes, as `NAME.without-genes.gcz`.
- `stats` prints the number and size of tables and gene sets, and the unused space.
- A Python module for reading archives, with type hints. `representatives=True` selects the species
  representatives, and `iter_gene_files` reads the genes of any number of genomes, one at a time.
- Binaries for Linux and macOS, and a Bioconda recipe (neither published yet).

### Changed

- The translation table given in the genes table is for coding sequences that state none in a GFF file of the `ncbi` and `gff`
  profiles. One that states another, as in mitochondria, keeps it; it used to be refused.
- The gene and protein files of GFF files published by NCBI follow NCBI's own: their headers, order and line width.
- Genes from GFF files other than Prodigal's take less space: 21 bytes per gene instead of 63 for RefSeq's fungi, 5 instead of 9 for 200
  *E. coli* genomes from NCBI, 13 instead of 14 for PGAP. Earlier builds cannot read such genes added by this version; this version reads theirs.
- `genes add --refused FILE` empties a list left by an earlier run if no genome is refused.
- gCompress is no longer tied to GTDB. What that changes for GTDB's own files:
  - Accessions are kept exactly as given. A leading `RS_` or `GB_` is no longer removed, from the genome table or from
    lists, tables, genes tables and trees, so GTDB's taxonomy, metadata and tree files need it taken off first
    (`sed -E 's/^(RS|GB)_//'`; for a tree, `sed -E 's/(RS|GB)_(GC[AF]_)/\2/g'`). Where an accession is not found
    and would be without its prefix, the message says so.
  - The column that says which genomes are representatives is `representative`, not `species_representative`.
    `--representative-column NAME` of `build` and `append` gives it another name.
  - `taxa` lists the last name of each lineage unless `-r` names a rank. For GTDB's lineages that is the species, as
    before.
- A taxonomy is any lineage with `;` between its names, with rank prefixes or without, or empty. `build --ranks
  NAME,NAME,...` names its ranks, which are then columns for `list --columns`, `--where` and `sql` and ranks for
  `taxa -r`; `append --ranks` names them later. Without it, lineages written `d__...;s__...` have the columns
  `domain` to `species`, as before.
- `taxa -r` also takes any prefix the lineages are written with and a place in the lineage (`-r 2`), and an unknown
  rank is answered with those the archive has. `info` counts the names of every rank, whatever it is called, and
  the genomes without a taxonomy.
- `order --min-species` and `--min-species-bases` are now `--min-group` and `--min-group-bases`. The old names are
  gone.
- `order` compares genomes by FracMinHash sketches, which keep one in 1,000 of a genome's k-mers, instead of the 1,000
  smallest hashes of each. `--scaled` sets the share and replaces `--sketch`. The order it writes is another one, and large
  species are ordered many times faster.
- `order` orders species too, not only the genomes within them: the species of each genus by similarity, the genera of each
  family, and so on, from one genome of each species. That takes the place of the alphabet when no `--tree` is given, and
  makes an archive of many species about 4% smaller.
- `order` makes one tree of up to 50,000 genomes of a species (`--leaf-max`), where it divided species of more than 1,500 first: 176 MB
  instead of 187 MB for 7,759 *E. coli* genomes. Larger species are ordered around their 50,000 most different genomes.
- `build --representatives` puts each representative at the front of the pack its relatives are in. Without a taxonomy,
  all of them went into the first packs, away from their relatives, and archives were 18 to 25% larger for it.
- A table's column that shares its name with one of the archive (`genus`, `representative`) or of another table is
  called `TABLE_COLUMN` in `--where`, `list --columns` and SQL's `genomes`. `table add`, `build`, `append` and
  `genes add` now say so, and a query that finds nothing because of it gives the name to use.
- `append` finds the pack for a genome of a new taxon by the lineage above it, whatever its names look like.
- `build` says so when no genome has a taxonomy and no order is given: `order` then decides how small the archive is.

- New packs that `append` adds with a reference pack are split at that pack's size, but not below
  250 Mbp, unless `--max-pack-bases` is given: appending 750 genomes takes 37 s instead of 61 s, for
  0.2% in size.
- Archives updated with `append` are extracted in about half the time and memory: R226 updated to R232 in 11 min
  and 42 GB instead of 22 min and 87 GB.
- Archives are smaller: about 1.9% on a sample of R232, and more for species with many varied genomes (8% for
  the Campylobacterales). The format is the same. Building takes about 5 to 15% more CPU time, and a pack of a large, varied
  species takes up to three quarters longer.
- Archives built with `--anchors` are smaller: 1.6% with 3 anchors and 2.8% with 8, on 20 species.
- `table add --merge` keeps the type of every column stored, so `--types` need not be repeated. A new value that
  does not fit the type is refused, with its file and line; `--types COLUMN=text` makes the column text. With several
  files, each changes only the columns it has.
- `--max-memory` also holds among packs that share a reference pack, as in an archive updated with `append`: nine
  such packs under a budget of 1 GB take 1.0 GB instead of 2.9 GB, and 22 s instead of 7 s.
- `build --genes` and `append --genes` check the genes table, and the genes of its first genome, before any genome is
  encoded, and with `--dry-run`: a genome listed twice or the wrong `--gene-profile` is told at the start.
- A GFF file whose `##FASTA` section ends without a newline can be stored.
- The default memory budget leaves out what other programs in the same Slurm job or control group use.
- `build --genes` and `append --genes` check their gene files on all threads, which saves hours for all of GTDB on a
  network file system.
- Listing the MD5s of all of GTDB takes 0.4 s instead of 1.2 s, and the names suggested for a misspelt taxon are
  found in half the time.
- Tables and gene files compressed with bzip2 or xz are refused by name, not as "not UTF-8".
- A header row in the genome table of `build`, `append` and `order` is skipped if its first column is
  `accession`, as in the other tables and lists.
- On macOS, half of the installed memory is taken as available when `--max-memory` is not given. There
  was no limit before.

### Known limitations

- `append` keeps the stored FASTA of a genome that is already in the archive, even if its file has changed
  since. NCBI at times rewrites header lines, mostly when it renames an organism, or puts the contigs in
  another order, without a new accession version: 6,318 of the 725,524 genomes in both R226 and R232.
  Their sequences are the same.
- An archive updated with `append` is somewhat slower to read than a fresh one: R226 updated to R232 takes about
  a quarter longer to extract as a whole, and a single new genome 2 s instead of 1 s.
- Archives of containers 1 and 2, from early development, must be rebuilt.
