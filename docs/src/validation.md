# Validation

:::{note}
This section is being prepared. The comparison with other tools has not been done yet.
:::

## Compression

What gCompress achieves on GTDB R232, with all of its genomes in one archive:

| Measure | Value |
|---|---|
| Genomes | 901,341, of 199,923 species |
| Sequence | 3.23 Tbp |
| FASTA | 3,284 GB |
| Archive | 132.9 GB |
| Ratio | 24.7× |
| Bits per base | 0.33 |

Every genome of the archive was decoded, and its MD5 agrees with that of its FASTA file. The archive was built on
19 December 2026, by a development version. Later versions compress a little better.

## Comparison with other tools

To be done. This part will compare gCompress with other tools for compressing collections of genomes, on the same genomes
and the same machine:

* size of the archive;
* time and memory to compress;
* time and memory to read all genomes back;
* time to read one genome, and the genomes of one taxon.
