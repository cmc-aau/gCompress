#!/bin/bash
# A round trip through an archive: what goes in must come out byte for byte.
set -euo pipefail
gcompress --version
dir=$(mktemp -d)
trap 'rm -rf "$dir"' EXIT
awk -v dir="$dir" 'BEGIN {
  srand(1)
  for (g = 1; g <= 4; g++) {
    f = dir "/g" g ".fna"
    printf ">contig_%d some description\n", g > f
    for (l = 0; l < 500; l++) { s = ""; for (i = 0; i < 80; i++) s = s substr("ACGT", 1 + int(4 * rand()), 1); print s > f }
    close(f)
    printf "GCF_00000000%d.1\t%s\td__Bacteria;p__P;c__C;o__O;f__F;g__G%d;s__G%d a\n", g, f, g % 2, g % 2 > (dir "/genomes.tsv")
  }
}'
gcompress build -q -t 2 -g "$dir/genomes.tsv" -o "$dir/a.gcz"
gcompress verify -q -t 2 "$dir/a.gcz"
for g in 1 2 3 4; do gcompress extract "$dir/a.gcz" --genome "GCF_00000000$g.1" -c | cmp - "$dir/g$g.fna"; done
[ "$(gcompress list "$dir/a.gcz" --taxon g__G1 | wc -l)" -ge 2 ]
echo "round trip passed"
