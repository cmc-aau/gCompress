#!/usr/bin/env bash
# Compare genome orderings for compression: accession (lexicographic), PhyloPack, random.
# Usage: bench_order.sh <set_name> <threads>
# Needs bench/raw/<set>/*.fna and bench/order/<set>.phylopack.txt (names without .fna)
set -uo pipefail
SET=$1; T=${2:-16}
ROOT=/srv/projects/donovan/gtdb_compression
BIN=$ROOT/third_party/bin
RAW=$ROOT/bench/raw/$SET
OUT=$ROOT/bench/order/$SET
mkdir -p "$OUT"
RES=$ROOT/bench/order_results_$SET.tsv
echo -e "set\torder\ttool\tbytes" > "$RES"

ls "$RAW"/*.fna > "$OUT/accession.txt"
sed "s|^|$RAW/|; s|\$|.fna|" "$ROOT/bench/order/$SET.phylopack.txt" > "$OUT/phylopack.txt"
shuf --random-source=<(yes 7) "$OUT/accession.txt" > "$OUT/random.txt"

for ord in accession phylopack random; do
  [ "$(wc -l < $OUT/$ord.txt)" = "$(ls $RAW/*.fna | wc -l)" ] || { echo "bad list $ord"; exit 1; }
  $BIN/mbgc c -m 3 -t $T -I "$OUT/$ord.txt" "$OUT/$ord.mbgc" > /dev/null 2>&1
  echo -e "$SET\t$ord\tmbgc_m3\t$(stat -c %s $OUT/$ord.mbgc)" >> "$RES"
done
# xz -9 (64 MiB dictionary, ~13 genomes) is order-sensitive; run the three orders in parallel
for ord in accession phylopack random; do
  ( cat $(cat "$OUT/$ord.txt") | xz -9 -T1 > "$OUT/$ord.xz"; echo -e "$SET\t$ord\txz9\t$(stat -c %s $OUT/$ord.xz)" >> "$RES" ) &
done
wait
rm -f "$OUT"/*.mbgc "$OUT"/*.xz
sort -k3,3 -k4,4n "$RES" | column -t
