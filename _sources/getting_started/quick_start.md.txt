# Quick start

This walk-through downloads 25 genomes of two *Helicobacter* species, builds an archive from them and reads genomes
back. It needs `curl` and `unzip`, and downloads about 22 MB. Run it in an empty directory.

## 1. Download genomes and their taxonomy

```bash
curl -LO https://data.gtdb.ecogenomic.org/releases/release232/232.0/bac120_taxonomy_r232.tsv.gz
gunzip -c bac120_taxonomy_r232.tsv.gz | sed -E 's/^(RS|GB)_//' > taxonomy.tsv

grep -m 20 's__Helicobacter pylori$' taxonomy.tsv | cut -f1 > accessions.txt
grep -m 5 's__Helicobacter acinonychis$' taxonomy.tsv | cut -f1 >> accessions.txt
curl -L -o ncbi.zip "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/$(paste -s -d , accessions.txt)/download?include_annotation_type=GENOME_FASTA"
unzip -q ncbi.zip -d genomes
```

The `sed` command removes the `RS_` and `GB_` that GTDB writes in front of accessions, so that they match the names of
the files from NCBI. gCompress keeps names exactly as they are given.

## 2. Make the genome table

The genome table is the only input `build` needs. It gives each genome's name, FASTA file and taxonomy:

```bash
find "$PWD/genomes" -name '*_genomic.fna*' ! -name '*_from_genomic*' |
  awk -F/ '{split($NF, a, "_"); print a[1] "_" a[2] "\t" $0}' > files.tsv
awk -F'\t' -v OFS='\t' 'BEGIN {print "accession", "path", "taxonomy"}
  NR == FNR {tax[$1] = $2; next} $1 in tax {print $1, $2, tax[$1]}' taxonomy.tsv files.tsv > genomes.tsv
```

These two commands work on any directory tree of files named as NCBI names them
(`GCF_000005845.2_ASM584v2_genomic.fna.gz`). That includes GTDB's own package of species representatives,
`gtdb_genomes_reps_r232.tar.gz` (179 GB). For archaea, add `ar53_taxonomy_r232.tsv.gz` to `taxonomy.tsv`.

## 3. Build the archive

```bash
gcompress build -g genomes.tsv -o helicobacter.gcz --verify
```

With `--verify`, each genome is decoded right after it is written and compared with its input.

## 4. See what is in it

```bash
gcompress info helicobacter.gcz
```

```text
Archive        helicobacter.gcz
Created        2026-12-23T17:14:15Z, by gcompress 0.1.0 (container v3, catalogue v3)
Build          min_pack_bases=200000000 max_pack_bases=2000000000 seq_codec=gseq anchors=0 MatchParams {…} order=taxonomy+accession

Genomes        25
Taxa           1 domain, 1 phylum, 1 class, 1 order, 1 family, 1 genus, 2 species
Largest        s__Helicobacter pylori (20), s__Helicobacter acinonychis (5)
Sequence       40.38 Mbp (1,439 contigs)
FASTA          41.04 MB
Archive        1.64 MB (25.0x smaller, 0.325 bits per base, 65.72 kB per genome)

Packs          1 (median 1.64 MB, largest 1.64 MB)
  pooled       1 pack, 25 genomes, 41.04 MB -> 1.64 MB (25.0x)

Unused         none
```

## 5. Read genomes back

```bash
gcompress extract helicobacter.gcz --all -O all/                 # every genome, one file each
gcompress extract helicobacter.gcz --taxon "s__Helicobacter acinonychis" -O acinonychis/
gcompress extract helicobacter.gcz --genome GCF_000307795.1 -c > genome.fna
```

Each file is identical to the FASTA file that went in, once that is decompressed.

## Next

* [](your_genomes.md): the genome table in full, and collections without a taxonomy.
* [](../using/building.md): what to do differently for hundreds of thousands of genomes.
* [](../using/extracting.md): every way to select and write genomes.
