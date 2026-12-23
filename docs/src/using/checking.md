# Checking an archive

```bash
gcompress verify collection.gcz                       # decode everything, and compare every MD5
gcompress verify collection.gcz --quick               # only check that the stored bytes are intact
gcompress verify collection.gcz --damaged lost.tsv    # list every genome that is lost
```

`verify` decodes every genome and compares its size and MD5 with those of the file that went in. It also rebuilds the gene
files and decodes the tables. All of GTDB R232 with its genes takes 15 minutes and 30 GB on 64 threads.

`--quick` reads every pack and compares its checksum, at the speed of the disk. It finds damage to the file. It does not
show that a genome decodes to what was put in, which is what `verify` and `build --verify` are for.

## When to check

* **While building:** `build --verify` and `append --verify` decode each pack right after encoding it.
* **After copying an archive:** `verify --quick`.
* **While extracting:** `extract --verify` checks each genome before it is written.

## A damaged archive

Packs are independent of each other, apart from those of an update, which need the pack they refer to. Damage therefore
costs the genomes of one pack, not the archive. `verify` lists all of them, and `extract --keep-going` writes all others:

```bash
gcompress extract collection.gcz --all -O out/ --keep-going --damaged lost.tsv
```

The file of `--damaged` has the columns accession, pack, what is lost (`genome`, or `genes` and the set) and the problem.

## How files are kept safe

**New archives.** `build`, `subset` and `compact` write to `OUTPUT.tmp`, and rename it when it is complete. A failed build leaves no
partial archive, and never damages an earlier one. The temporary file is locked, so a second build to the same output stops at once.
One left behind by a build that was killed is replaced only with `--force`.

**Changes.** `append` and the other commands that change an archive lock it, and only add to its end. The data is on disk before the
new catalogue counts, so not even a power loss leaves a catalogue without its data. While a change runs, a small file
`ARCHIVE.appending` beside the archive says where its previous state ends, so that others can go on reading it.

**Stopping.** Ctrl-C and SIGTERM remove temporary files. Only SIGKILL leaves them.

**Contents.** Every genome is taken apart and put together again before it is stored in parts. If that does not give the same bytes,
the file is stored as it is.

**Reading.** Lengths and positions in an archive are never trusted, so a damaged or hand-made archive gives an error, not a crash.
Names of genomes become names of files, so those with `/`, `\`, spaces or control characters are refused.
