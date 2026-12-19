#!/bin/bash
# GTDB R232 rebuilt with representatives first (REVIEW Q7), with the single-table literal model (S4,
# container v3), in the same genome order as r232.gcz. 64 threads. Wall time and peak memory of the build
# go to r232_reps_build.time; the archive is then verified, timed separately.
set -euo pipefail
cd /srv/projects/donovan/gtdb_compression
G=gcompress/target/release/gcompress
T=data/gtdb_r232
O=bench/m5
cp $G $O/gcompress_reps.bin
/usr/bin/time -v -o $O/r232_reps_build.time $O/gcompress_reps.bin build \
  -g $T/gtdb_r232_genomes_sized.tsv --order $O/r232_order.txt \
  --representatives $T/gtdb_r232_reps.txt -o $O/r232_reps.gcz -t 64 > $O/r232_reps_build.log 2>&1
/usr/bin/time -v -o $O/r232_reps_verify.time $O/gcompress_reps.bin verify $O/r232_reps.gcz -t 64 \
  > $O/r232_reps_verify.log 2>&1
echo done > $O/r232_reps.done
