#!/bin/bash
# Full GTDB R232 build: MinHash order of species > 2 Gbp, tree order of species, then build.
set -euo pipefail
cd /srv/projects/donovan/gtdb_compression
G=gcompress/target/release/gcompress
T=data/gtdb_r232
O=bench/m5
cp $G $O/gcompress.bin
/usr/bin/time -v $O/gcompress.bin order -g $T/gtdb_r232_genomes_sized.tsv -o $O/r232_order.txt \
  --tree $T/bac120_r232.tree.gz --tree $T/ar53_r232.tree.gz --min-species-bases 2000000000 > $O/r232_order.log 2>&1
/usr/bin/time -v $O/gcompress.bin build -g $T/gtdb_r232_genomes_sized.tsv --order $O/r232_order.txt \
  -o $O/r232.gcz -t 48 > $O/r232_build.log 2>&1
/usr/bin/time -v $O/gcompress.bin verify $O/r232.gcz -t 48 > $O/r232_verify.log 2>&1
echo done > $O/r232.done
