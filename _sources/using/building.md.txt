# Building an archive

```bash
gcompress build -g genomes.tsv -o collection.gcz --verify
```

`build` reads the [genome table](../getting_started/your_genomes.md), decides which genomes to compress together, and
writes the archive. The archive appears under its name only when it is complete. An existing archive is not replaced
without `--force`.

Every input file is checked before it is needed: a file that is missing or cannot be read stops the build, and the message
lists all of them. FASTA files may be plain, gzip or zstd, which is recognised by their contents and not their names. bzip2 and
xz are not supported.

| Option | Does |
|---|---|
| `--verify` | decodes each pack right after encoding it, and compares every genome with its input |
| `--dry-run` | checks everything and prints the packing plan, and writes nothing |
| `--keep-going` | leaves out genomes whose files cannot be read, instead of stopping |
| `--order FILE` | the order of the genomes, from `order` or your own; one name per line |
| `--shared-reference` | stores what the genomes of a very large species have in common [only once](shared-reference) |
| `--representatives FILE` | genomes to put at the front of their packs, and to mark |
| `--ranks NAME,NAME,...` | names the ranks of the taxonomy |
| `--meta KEY=VALUE` | records a value, such as `release=R232`, that `info` shows |
| `--table NAME=FILE` | stores a [table of metadata](metadata.md) |
| `--genes SET=FILE` | stores [genes](genes.md) |

With `--keep-going`, a pack is stored without the genomes that cannot be read. They are listed in `OUTPUT.failed.tsv`, in the
format of the genome table, and the exit status is 1. Once their files are repaired, `gcompress append OUTPUT -g OUTPUT.failed.tsv` adds them.

## Ordering genomes

Similar genomes compress best when they share a pack, close to each other. Within one species of a few hundred genomes
any order will do. An order helps with species too large for one pack, with many small species, and with genomes that
have no taxonomy. `order` works one out:

```bash
gcompress order -g genomes.tsv -o order.txt
gcompress build -g genomes.tsv --order order.txt -o collection.gcz
```

It estimates how similar genomes are from FracMinHash sketches, and uses that twice:

* **Within a species** (genomes with the same taxonomy), genomes that resemble each other are written side by side. That
  means reading all of them, so `--min-group-bases 2000000000` limits it to the species that will be cut into several
  packs, where it matters most.
* **Between species**, the species of a genus are ordered by similarity among themselves, then the genera of a family, and so on
  up the lineage, whatever its levels are. One genome of each species is read for that. Every genus and family stays in one
  piece, so reading a taxon touches few packs.

There is no rank to choose. If you have a phylogenetic tree whose leaves are genome names, `--tree` places the species in
its order instead, and none are read for their place. It may be repeated.

| Archive | 14,392 Campylobacterales | 7,811 Rhodobacterales |
|---|---|---|
| no order: by taxonomy, then accession | 696.6 MB | 2,300 MB |
| `order` | 667.3 MB | 2,210 MB |
| `order --tree` with the trees of GTDB | 668.9 MB | 2,205 MB |

For a species in many packs the order matters more: 7,759 *E. coli* genomes take 176 MB instead of 273 MB in the order of their
accessions.

(shared-reference)=
## Species with very many genomes

A pack holds about 400 genomes of a species like *E. coli*. A species with thousands of genomes takes many packs, and what
all its genomes have in common is stored again in each. `--shared-reference` stores it once:

```bash
gcompress order -g genomes.tsv -o order.txt
gcompress build -g genomes.tsv --order order.txt --shared-reference -o collection.gcz
```

Every group of genomes with the same taxonomy that is larger than one pack then gets a *shared reference pack*: genomes
that together hold as much as possible of the sequence that many of them have. The other packs of the group copy from it. `build`
reads up to 10,000 genomes of each such group once more to choose them.

| 7,759 *E. coli* genomes | Archive | Build, 48 threads | Read all, 48 threads | Read one, 8 threads |
|---|---|---|---|---|
| without | 176.0 MB | 71 s | 6.3 s | 0.8 s |
| `--shared-reference` | 104.1 MB | 96 s | 10 s | 1.8 s |
| `--shared-reference 1000000000` | 96.1 MB | 132 s | 14 s | 2.4 s |
| `--shared-reference 2000000000` | 89.9 MB | 199 s | 17 s | 3.6 s |

The number is the size of the reference pack in bases, 500 million if none is given. A larger one makes the archive
smaller and slower to read, because it is decoded before any other pack of the group. The more genomes a species has, the
more is saved: all 36,408 *E. coli* genomes of GTDB R232 take 340 MB instead of 630 MB.

`order` compares all genomes of a species with each other up to 50,000 of them, which takes about 14 GB of memory; for the 36,408
of *E. coli* it takes 8 GB, and about half a minute once the genomes are read. Of a larger species it takes the 50,000 genomes that differ the most,
orders those, and places every other genome beside the nearest of them. `--leaf-max` sets another number: with 2,427 instead
of all 36,408, the archive is 0.3% larger. In a test with 139,599 genomes in one group, ordering took 10 minutes and 21 GB with
the default, and 2.5 minutes with `--leaf-max 10000`, for an archive 0.2% larger: use that if a species of hundreds of thousands
of genomes takes too long. `--scaled 5000` makes the sketches five times smaller, at a cost in size of 0.5% or less.

This is for collections in which a few species have very many genomes, such as AllTheBacteria. In a collection of many species,
such as GTDB, most of the space goes to the small ones, and little is gained: 0.6% for the Campylobacterales. If a
reference pack is damaged, all genomes of its group are lost, and not only those of one pack.

(pieces-option)=
## Several threads for one pack

A pack is encoded and decoded by one thread, so an archive of a single pack is built and read no faster with more of
them. `--pieces` cuts genomes into pieces that threads work on side by side:

```bash
gcompress build -g genomes.tsv --order order.txt --pieces -o collection.gcz
```

The archive becomes 1–2% larger. All commands read it like any other, and `append` has the option too. Use it if

* the archive has fewer packs than you have threads,
* you often read single genomes, or a taxon that lies in a few packs, or
* there is not enough memory for a pack on every thread. `--pieces` works on a quarter as many packs at a time.

| | Without | `--pieces` |
|---|---|---|
| **388 *E. coli* genomes, one pack** | 8.90 MB | 9.08 MB |
| Build, 1 thread | 39 s | 47 s |
| Build, 8 threads | 39 s | 12 s |
| Read all, 8 threads | 2.9 s | 0.9 s |
| **7,759 *E. coli* genomes, 20 packs** | 174.4 MB | 178.0 MB |
| Build, 48 threads | 83 s, 78 GB | 56 s, 49 GB |
| Build, 16 threads and `--max-memory 16G` | 426 s | 139 s |
| Read the last genome of a pack, 8 threads | 2.3 s | 0.4 s |
| Read all, 48 threads | 11 s | 9 s |
| **The same with `--shared-reference`** | 103.9 MB | 106.2 MB |
| Build, 48 threads | 104 s, 97 GB | 72 s, 59 GB |
| Read the last genome of a pack, 8 threads | 3.5 s | 1.6 s |
| **9,366 genomes of many species, 89 packs** | 1,222 MB | 1,239 MB |
| Build, 48 threads | 78 s, 31 GB | 89 s, 22 GB |
| Read the last genome of a pack, 8 threads | 2.4 s | 0.6 s |
| Read all, 48 threads | 7.6 s | 8.1 s |

As the last collection shows, there is nothing to gain in building or reading a whole archive of many packs with enough memory: every thread
has a pack of its own anyway, and pieces take more processor time. That is why the option is off unless asked for.

The number is the size of a piece in bases, 600,000 if none is given. Larger pieces compress a little better, and genomes are then cut into
fewer of them.

## All of GTDB

```bash
for t in bac120 ar53; do     # the leaves of GTDB's trees are RS_GCF_... and GB_GCA_...: take the prefix off
  gunzip -c ${t}_r232.tree.gz | sed -E 's/(RS|GB)_(GC[AF]_)/\2/g' > $t.tree
done
gcompress order -g genomes.tsv -o order.txt --tree bac120.tree --tree ar53.tree --min-group-bases 2000000000
gcompress build -g genomes.tsv --order order.txt -o gtdb_r232.gcz --verify
```

With 64 threads, R226 (732,475 genomes) took 22 minutes to order and an hour to build, without `--verify`, and up to
206 GB of memory. Without the trees, `order` also reads one genome of each species it does not sort: for R232 (901,341 genomes) it took 67 minutes,
nearly all of it reading over a network drive, and 10 GB of memory. With less memory for `build`, `--max-memory 64G` for example, fewer packs are encoded at once and it takes longer.

## Representatives

A genome is read by decoding its pack from the start up to that genome, so the genomes at the front of a pack are the
fastest to read. `--representatives FILE` puts the genomes named in a file there. Which genomes these are is up to you:
GTDB's species representatives, type strains, or one genome of each cluster.

```bash
gcompress build -g genomes.tsv --representatives reps.txt -o collection.gcz
gcompress extract collection.gcz --representatives -O reps/
```

The archive remembers them. `--representatives` without a file then selects them in `extract`, `list`, `subset` and
`taxa`. On the test archive of 14,392 genomes, a representative of a species with packs of its own took 0.09–0.13 s
instead of 0.13–5.5 s to read, and the archive grew by 0.07%.

## Size against speed

The defaults suit large collections with a taxonomy. These options trade size for speed:

| Option | Default | Effect |
|---|---|---|
| `--max-pack-bases` | 2,000,000,000 | Smaller packs make single genomes faster to read, need less memory to build, and give a larger archive |
| `--min-pack-bases` | 200,000,000 | Groups smaller than this are pooled with their neighbours. A smaller value reads single genomes faster and compresses less |
| `--shared-reference` | off | [Large species](shared-reference) become much smaller, and take longer to read |
| `--pieces` | off | [Several threads](pieces-option) build and read each pack. The archive is 1–2% larger |
| `--anchors N` | 0 (off) | Genomes refer only to the first N genomes of their pack, so one is read without the genomes in between. Packs of one species become much larger |
| `--seq-codec zstd` | `gseq` | Compresses sequence with zstd: faster, and about 45% larger |

Sequence decodes at about 110 MB/s per thread from packs of many species, and at several hundred MB/s from packs of one.

A pack holds fewer than 2^32 bases, so `--max-pack-bases` goes up to 4,000,000,000, and a single genome of more than 4.29 billion
bases cannot be stored.

What these do is explained in [](../how_it_works/compression.md).
