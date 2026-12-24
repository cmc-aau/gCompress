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

Genomes with the same taxonomy are ordered by their similarity, from FracMinHash sketches. That means reading them, so
`--min-group-bases 2000000000` limits it to the groups that will be cut into several packs, where it matters most.
With `--tree`, groups themselves are written in the order of a phylogenetic tree whose leaves are genome names, so that
neighbours in the tree are pooled. `--tree` may be repeated.

On 14,392 genomes of the Campylobacterales, the order of the trees and of the sketches together made the archive 3.7%
smaller than taxonomy alone. On 2,000 *E. coli* genomes in packs of 400, sketches alone made it 26% smaller than the
order of the accessions.

(shared-reference)=
## Species with very many genomes

A pack holds about 400 genomes of a species like *E. coli*. A species with thousands of genomes takes many packs, and what
all its genomes have in common is stored again in each. `--shared-reference` stores it once:

```bash
gcompress order -g genomes.tsv -o order.txt --leaf-max 20000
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

This is for collections in which a few species have very many genomes, such as AllTheBacteria. In a collection of many species,
such as GTDB, most of the space goes to the small ones, and little is gained: 0.6% for the Campylobacterales. If a
reference pack is damaged, all genomes of its group are lost, and not only those of one pack.

## All of GTDB

```bash
for t in bac120 ar53; do     # the leaves of GTDB's trees are RS_GCF_... and GB_GCA_...: take the prefix off
  gunzip -c ${t}_r232.tree.gz | sed -E 's/(RS|GB)_(GC[AF]_)/\2/g' > $t.tree
done
gcompress order -g genomes.tsv -o order.txt --tree bac120.tree --tree ar53.tree --min-group-bases 2000000000
gcompress build -g genomes.tsv --order order.txt -o gtdb_r232.gcz --verify
```

With 64 threads, R226 (732,475 genomes) took 22 minutes to order and an hour to build, without `--verify`, and up to
206 GB of memory. With less memory, `--max-memory 64G` for example, fewer packs are encoded at once and it takes longer.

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
| `--anchors N` | 0 (off) | Genomes refer only to the first N genomes of their pack, so one is read without the genomes in between. Packs of one species become much larger |
| `--seq-codec zstd` | `gseq` | Compresses sequence with zstd: faster, and about 45% larger |

Sequence decodes at about 110 MB/s per thread from packs of many species, and at several hundred MB/s from packs of one.

A pack holds fewer than 2^32 bases, so `--max-pack-bases` goes up to 4,000,000,000, and a single genome of more than 4.29 billion
bases cannot be stored.

What these do is explained in [](../how_it_works/compression.md).
