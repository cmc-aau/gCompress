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
- `--representatives`: put species representatives at the front of their packs, and select them.
- `build --genes` and `append --genes` take genes of any supported caller with `--gene-profile`. A build
  whose genes are refused leaves an archive at the output path alone, and keeps the new one, without
  genes, as `NAME.without-genes.gcz`.
- `stats` prints the number and size of tables and gene sets, and the unused space.
- A Python module for reading archives, with type hints. `representatives=True` selects the species
  representatives, and `iter_gene_files` reads the genes of any number of genomes, one at a time.
- Binaries for Linux and macOS, and a Bioconda recipe (neither published yet).

### Changed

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
