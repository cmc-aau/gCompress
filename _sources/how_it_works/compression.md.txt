# Compression methodology

gCompress makes genomes small by describing each as a set of differences from its relatives. It does this in groups, so
that one genome can be read without decoding the whole collection. In short:

1. Genomes are [grouped into packs](#packs-which-genomes-are-compressed-together) of relatives.
2. Each FASTA file is [taken apart](#taking-fasta-apart) into headers, lengths and sequence.
3. The sequence of a pack is written as [copies of earlier sequence](#finding-copies), forward or reverse-complement, and
   the bases in between.
4. Those bases are [predicted](#coding-the-bases-in-between) from the closest relative, and only the surprise is stored.

Everything is lossless: each file comes back byte for byte.

## Where the bytes go

GTDB R232 has two very different halves, as this archive of its 901,341 genomes shows:

| Packs | Genomes | FASTA | Compressed | Ratio |
|---|---|---|---|---|
| of one species (2,032) | 452,813 | 1.86 TB | 12.2 GB | 152× |
| of several species (6,914) | 448,528 | 1.42 TB | 120.7 GB | 12× |

Half of the genomes belong to well-sampled species, and cost almost nothing. The other half, from species with few genomes,
takes nine tenths of the archive. Little can be copied there, so what counts is how well gCompress uses distant relatives,
and how well it codes new sequence.

Sequence is 99% of the archive. Header lines take 0.77 GB (from 16.7 GB), lengths of contigs 0.25 GB.

## Packs: which genomes are compressed together

A pack is a group of genomes compressed together, and the unit that is read and decoded. Its size is a compromise: larger
packs find more to copy, and take longer to decode when only one genome is wanted.

* Genomes with the same lineage, which is a species in GTDB, belong together.
* A species of 200 million bases or more gets packs of its own. One of more than 2 billion bases (about 500 genomes of
  *E. coli*) is split into equal parts.
* Smaller species are pooled with their neighbours in the taxonomy until the pool reaches 200 million bases. A pack may then
  hold a whole genus or family.

The limits are the options `--min-pack-bases` and `--max-pack-bases`.

### The order of genomes

An order made by [`gcompress order`](../using/building.md#ordering-genomes) improves on the taxonomy in two places:

* **Between species**, close species belong in the same pool, where the alphabet would not put them. `order` compares one genome of
  each species, and makes an average-linkage tree of the species in each genus, another of the genera in each family by the mean
  distance between their species, and so on up the lineage. Every taxon stays in one piece. A phylogenetic tree can be given instead.
* **Within a species** that is split, genomes that resemble each other should share a part. `order` makes a
  FracMinHash sketch of each genome: the hashes of its 21-mers that lie below a fixed limit, one in 1,000 of them, or more
  where a genome is too small to have about 1,000 that way. It builds an average-linkage tree from the Jaccard distances
  between sketches, and writes its leaves in order. The tree of a species of more than 50,000 genomes is one of a backbone: 50,000
  genomes, each the farthest from those chosen before it. Every other genome goes to the nearest of the backbone, and the genomes around each are ordered
  by a tree of their own.

Representatives, if there are any, go to the front of the pack they are in, where they are quickest to read. The order
decides which pack that is, so they stay with their relatives.

## Taking FASTA apart

A FASTA file mixes things that compress in different ways. gCompress puts them in separate streams: header lines, lengths
of records, layout (such as the line width) and sequence. All but the sequence are compressed with zstd.

Before a file is stored like this, it is put together again and compared with the original. If a single byte differs, the
file is stored whole instead.

In the sequence, A, C, G and T become 2-bit symbols. Runs of anything else, such as `N` or ambiguity codes, are taken out and
listed with their positions, and so are runs of lowercase. The sequence of all genomes in the pack is then one long string of
bases, which goes to the codec, `gseq`.

## Finding copies

`gseq` goes through the pack from start to end, and describes it as **copies** of what came before, with single bases in
between.

```{image} ../_static/matching.svg
:alt: "A new genome aligned with an earlier one. Stretches that are the same are copied. A base that differs is stored on its own, and the copy goes on along the same alignment."
:width: 820px
```

**Seeds.** To find earlier copies, every eighth position of the sequence so far is kept in an index under the bases that follow
it. The key is a *spaced seed*: of 20 bases, every third is ignored, which leaves 14. In genes the third base of a codon
changes most easily, so such a seed still matches where the proteins are the same and the DNA is not. The pattern reads the
same in both directions, so one index also finds reverse-complement copies.

**Extending.** A seed that is found is extended in both directions for as long as the bases are equal.

**Going on along an alignment.** After a point mutation, the same alignment usually continues. gCompress remembers the last
four alignments and tries these first. A copy along one of them is cheap to store, since only its length is needed, so 12 bases
are enough for it to pay off. A copy from a new place needs 24.

**Choosing.** Several copies are often possible at one position. Each is given a value: the bits that its bases would cost
otherwise, less the bits needed to describe the copy. Bases that the current alignment predicts well cost little anyway, so
gCompress does not leave a good alignment for a slightly longer copy elsewhere. A copy that was found is also held back for up
to 8 bases, in case one that reaches farther starts there.

**Jumps.** Relatives of another species, at 70–90% identity, seldom share 24 bases in a row, but their sequence still says a
great deal. When predictions go badly and an alignment is found that agrees with at least 44 of the next 64 bases, gCompress
moves to it without copying anything. The bases that follow are then predicted from there, as the next section explains.

## Coding the bases in between

A base that is not copied is stored on its own. In random sequence it would take 2 bits. gCompress uses two sources to do
better:

* **The aligned relative.** The most recent alignment says which base is expected next. A flag tells whether that is right.
  How likely it is to be right is learned from the last 12 predictions, so along a close relative the flag costs a small
  fraction of a bit, and along a distant one more.
* **The bases before.** A table that adapts as it goes holds how often each base follows the last six. It is used if there is
  no aligned base, or if that was wrong.

If the alignment is right no more often than chance, it is ignored until the next copy or jump.

All of this, the copies' positions and lengths too, is written by a **range coder**, which spends on each event the number of
bits that its probability calls for: little on what was expected, more on what was not. All probabilities adapt to the pack
as it is coded, and nothing is trained in advance.

This part is deliberately simple. An earlier version mixed the predictions of several longer contexts. Its archives were no
smaller, and it decoded bases at half the speed.

## Reading

Decoding runs the same model and carries out the copies. It needs no index, which makes it many times faster than encoding.

* **All genomes:** packs are independent of each other, so each thread decodes one. All of GTDB R232 takes about 8 minutes on
  64 threads.
* **One genome:** its pack is decoded from the start up to the end of that genome. This is why representatives go first, and
  why smaller packs are faster to read from.
* **Anchors:** with `--anchors N`, genomes may copy only from the first N genomes of their pack and from themselves. One genome
  then needs only those decoded. Packs of one species become much larger, so this is off unless asked for.

(pieces)=
## Several threads on one pack

What a base costs depends on everything before it, so a pack is normally encoded and decoded by one thread. With `--pieces`,
genomes are cut into pieces of about 600,000 bases, and small genomes are put together until they fill one. Each piece is coded on
its own, which changes two things:

* **Copies.** The pieces of one genome are encoded side by side, so they cannot copy from each other. They can copy from all
  genomes before it and from themselves. A thread that decodes a copy from a piece another thread is still working on waits until that
  part is there.
* **Statistics.** A piece would have to learn all probabilities from nothing. Instead it starts with those that an
  earlier piece ended with. That piece is at least half as far from the start of the pack, so it was finished long before.

Packs become 1–2% larger. If each piece did start from nothing, it would be 2.5–4.4%. The archive is the same whatever the
number of threads.

## Adding genomes later

When `append` adds a genome, its relatives are already in a pack, which is not touched. The new genomes go into a new pack that
may copy from the old one, its *reference pack*, as if they followed it. With an order, that is the pack of the nearest
genome of the same lineage in it. Otherwise it is the pack that holds most of the same lineage, then of the lineage without
its last name, and then without its last two: for GTDB, of the same species, genus and family.

To read a new genome, the reference pack is decoded first. A reference pack never has a reference itself, so it is never more
than that one. An archive of GTDB R226 brought to R232 this way is 0.2% larger than one of R232 built afresh.

## Shared reference packs

`build --shared-reference` uses the same mechanism for groups of genomes that fill more than one pack, such as a species with
thousands of genomes. One pack is made of genomes chosen from the whole group, and the others copy from it. What the genomes have
in common is then stored once, and not once in every pack.

The genomes are chosen by their sketches, the ones `order` uses. Each sketched k-mer is worth the number of other genomes that
have it. The genome whose k-mers are worth the most is taken, its k-mers are worth nothing from then on, and so on until the pack
is full. Representatives are taken before all others. For *E. coli* this makes archives about 9% smaller than genomes taken at
even distances from the order do.

(genes)=
## Genes

A gene predicted by Prodigal is described by a line in a GFF file, a gene sequence and a protein sequence. Nearly all of it
follows from the genome. gCompress stores for each gene where it starts, its strand, whether it is cut off by the end of a
contig, and its ribosome binding site. The rest is worked out again from the genome:

* a gene ends at the first stop codon in its reading frame;
* its sequence is cut from the genome, and translated with the genetic code of that genome;
* its GC content and start codon are read from its sequence.

Each field of all genes in a pack is a column, compressed with zstd. Relatives have similar genes, so the columns repeat, and a
gene takes 0.95 bytes on average for GTDB R232. Before genes are stored, the files are rebuilt from what would be stored and
compared with the originals.

A GFF file from elsewhere is stored line by line, each attribute as a column of its own, so that it comes back exactly. Only what the
lines before do not tell is stored: the exons of a gene follow each other, the parts of a coding sequence lie in the exons, and an
accession stands in the attributes of a dozen lines. Coding sequences
and transcripts are joined from their parts on the genome when asked for. A record that these rules do not write as in the
file given is stored as a correction.

## Further reading

The [design notes](https://github.com/cmc-aau/gCompress/blob/main/docs/DESIGN.md) in the repository record how these choices
were made, with the measurements behind them and what was tried and given up. Genes and metadata tables have notes of
[their](https://github.com/cmc-aau/gCompress/blob/main/docs/GENES.md)
[own](https://github.com/cmc-aau/gCompress/blob/main/docs/METADATA.md).
