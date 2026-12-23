# Extracting genomes

`extract` takes a selection of genomes and a place to write them:

```bash
gcompress extract collection.gcz --all -O out/                             # one file per genome
gcompress extract collection.gcz --taxon g__Escherichia -O escherichia/    # the genomes of a taxon
gcompress extract collection.gcz --list accessions.txt -O out/             # a list of names
gcompress extract collection.gcz --genome GCF_000005845.2 -c > ecoli.fna   # one genome, to standard output
```

## Selecting

| Option | Selects |
|---|---|
| `--all` | every genome |
| `--taxon NAME` | a taxon by one of its names (`g__Escherichia`), or by a lineage from its start (`d__Bacteria;p__Bacillota`). May be repeated |
| `--genome NAME` | one genome. May be repeated |
| `--list FILE` | the genomes named in the first column of a file; `-` reads standard input |
| `--representatives` | the genomes marked as representatives, alone or among those selected otherwise |
| `--where EXPR` | the genomes for which an SQL expression is true, alone or among those selected otherwise |
| `--sql QUERY` | the genomes named in the first column of a query's result |

The same options work for `list`, `taxa` and `subset`. `--where` and `--sql` are described in [](metadata.md).

A taxon is matched exactly: `s__Helicobacter pylori` does not select `s__Helicobacter pylori_C`. If a name is not found,
the message suggests what may have been meant (another version of the accession, its GenBank or RefSeq twin, a taxon in
another case), everything else is still extracted, and the exit status is 1.

### Lists of genomes

`--list`, `--remove`, `--order` and `--representatives` read files with one name per line, in the first column if there are
several, separated by tabs. Blank lines, lines that start with `#` and a header row whose first column is `accession` are
skipped. `--list` and `--regions` also read a pipe, such as the shell's `<(...)`.

## Writing files

`-O DIR` writes one `NAME.fna` per genome.

| Option | Does |
|---|---|
| `--gzip LEVEL` | writes `NAME.fna.gz` |
| `--nested` | files genomes under directories made from their accessions, as NCBI does: `GCF/000/005/845/GCF_000005845.2.fna`. Useful from some 100,000 genomes on |
| `--skip-existing` | leaves out genomes whose files are there already, which resumes a stopped extraction |
| `--verify` | checks each genome against its MD5 before writing it |
| `--keep-going` | writes what it can from a damaged archive, and reports the rest |

`--gzip` writes most genomes with an encoder made for DNA, which usually gives smaller files than zlib and costs little time. The
level counts for gene files, and for genomes in very many contigs.

A file with its final name is always complete: each is written under a temporary name and then renamed. If the directory has
files already, a warning says that those of the same names are replaced.

With `--nested`, the last directory holds the versions of one assembly, and no directory has more than a thousand entries.
Names that are not NCBI accessions stay at the top. With `--tar`, the members get the same paths.

## Streaming

`-c` writes genomes to standard output one after the other, in no fixed order. Two options keep them apart:

`--tar`
: writes a tar stream with a member per genome, which any tar reader can take as it arrives:

  ```bash
  gcompress extract collection.gcz --taxon g__Escherichia --tar | tar -xf - -C out/
  ```

`--tag-headers`
: puts the genome's name in front of every sequence name, for tools that read FASTA. `>NC_000913.3 ...` becomes
  `>GCF_000005845.2|NC_000913.3 ...`. `--tag-headers=SEP` uses another separator than `|`. The output is then no longer the
  stored file byte for byte.

From Python, without files in between:

```python
import subprocess, tarfile
p = subprocess.Popen(["gcompress", "extract", "collection.gcz", "--taxon", "g__Escherichia", "--tar"], stdout=subprocess.PIPE)
with tarfile.open(fileobj=p.stdout, mode="r|") as tar:
    for member in tar:                       # member.name is "<accession>.fna"
        fasta = tar.extractfile(member).read()
if p.wait() != 0:
    raise RuntimeError("gcompress failed")
```

If a genome cannot be decoded, the stream ends with an incomplete member named `EXTRACT_FAILED`. That makes `tar` fail, so that
some of the genomes are never taken for all of them. The [Python module](../library/python.md) does the same without a second program.

## Contigs and regions

```bash
gcompress extract collection.gcz --region GCF_000005845.2:NC_000913.3                   # a contig, as it is in the file
gcompress extract collection.gcz --region GCF_000005845.2:NC_000913.3:1000001-1001000   # part of one
gcompress extract collection.gcz --regions regions.txt --tag-headers                    # many, one per line
```

Positions count from 1, and both ends are included. A whole contig is written as it is in the file. A part has the header
`>CONTIG:FROM-TO` and the line width of the file. The output keeps the order asked for. A region that cannot be found is
reported, the others are written, and the exit status is 1. A region takes about as long
as its genome, since the sequence before it has to be decoded either way.

## Speed

A genome is read by decoding its pack from the start up to that genome. For several genomes of a pack, one call reads
the pack once, so one `extract --list` is much faster than a loop over `--genome`. For all of GTDB R232 on 64 threads,
decoding every genome takes about 8 minutes, and reading one genome about a second.
