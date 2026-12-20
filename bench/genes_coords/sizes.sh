#!/bin/bash
# Compress each column of a column directory with zstd -19 and xz -9e; print bytes per column and the totals.
# Usage: sizes.sh COLDIR GENES
d=$1; genes=$2
tz=0; tx=0
printf "%-16s %12s %10s %10s %8s\n" column raw zstd19 xz9e xz_B/gene
for f in $(ls $d); do
  r=$(stat -c %s $d/$f)
  z=$(zstd -19 -q -c $d/$f | wc -c)
  x=$(xz -9e -c $d/$f | wc -c)
  tz=$((tz+z)); tx=$((tx+x))
  printf "%-16s %12d %10d %10d %8.3f\n" $f $r $z $x $(echo "$x/$genes" | bc -l)
done
printf "%-16s %12s %10d %10d %8.3f\n" TOTAL "" $tz $tx $(echo "$tx/$genes" | bc -l)
