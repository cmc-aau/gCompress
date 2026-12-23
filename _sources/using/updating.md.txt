# Updating an archive

`append` changes an archive in place. It can add genomes, take over a new taxonomy, and drop genomes that were
withdrawn, all in one step.

## A new release

```bash
gcompress append gtdb.gcz -g r233_genomes.tsv --prune --dry-run > changes.tsv    # what would change
gcompress append gtdb.gcz -g r233_genomes.tsv --order order.txt --prune --verify
```

* **New genomes** are compressed against the pack of their nearest relatives already in the archive.
* **Genomes already there** get the taxonomy of the new table. An empty taxonomy changes nothing. Their sequences are
  kept, even if the file has changed.
* **Genomes missing from the table** are removed with `--prune`. `--remove FILE` removes the ones listed instead.

`--dry-run` checks the input files as a real update does, and prints a table with a line per change:

| `action` | `accession` | `taxonomy` | `new_taxonomy_or_pack` | `reference_pack` |
|---|---|---|---|---|
| `add` | name | taxonomy | pack it would go to | pack that one refers to |
| `restore` | name | taxonomy | pack it is still in | |
| `remove` | name | taxonomy | | |
| `reclassify` | name | old taxonomy | new taxonomy | |
| `metadata` | key | | new value | |
| `table` | name of the table | | number of rows | |

Fields that do not apply hold `-`.

If the table would give more than half of the genomes another taxonomy, a warning shows an example: it may be the wrong table.

Bringing an archive of GTDB R226 to R232 (175,817 new genomes, 6,951 withdrawn, 95,477 reclassified) took an hour on 64
threads with `--verify`. The result is 0.2% larger than an archive of R232 built afresh. Reading all of it takes about a
quarter longer, since a pack of new genomes is decoded together with the pack it refers to.

`append` also takes `--representatives`, `--ranks`, `--meta`, `--table` and `--genes`. Tables and genes that are already in
the archive are left as they are.

## Removed genomes

Removing a genome takes it off the list; its bytes stay in its pack. If it is in a later genome table again, with the same
content, it is listed again and nothing is encoded. A `--prune` with the wrong table is therefore undone by an `append`
with the right one. With `--verify`, restored genomes are decoded and checked first.

(compact-and-subset)=
## compact and subset

```bash
gcompress compact gtdb.gcz -o gtdb.compact.gcz
gcompress subset gtdb.gcz --taxon g__Escherichia -o escherichia.gcz
```

`compact` writes a new archive without what updates left behind: packs whose genomes were all removed, replaced tables and
genes, and earlier catalogues. `info` says how much that is.

`subset` writes a new archive with a selection of genomes. Both copy packs as they are, at the speed of the disk. A pack is
copied whole if any of its genomes is wanted, so a subset also holds the other genomes of those packs. They are not listed and
cannot be extracted, and `info` counts them as unused. For the smallest possible archive of a selection, extract it and build it
anew.

## If an update is interrupted

An archive is only ever added to at its end, so an interrupted `append`, `table add` or `genes add` leaves it as it was
before. It still opens, with a warning, and the next change cleans it up. To do that at once:

```bash
gcompress repair gtdb.gcz
```

Two changes at the same time are not possible: the second one stops with an error.
