#!/bin/bash
# A whole GTDB release update, as a user would do it: build R226, then bring the archive to R232 with
# `append --prune`, and check it against R232's own archive and genome files.
#   run.sh OUT_DIR GENOMES_R226 GENOMES_R232 REFERENCE_R232.gcz
# Every step's time and peak memory go to OUT_DIR/STEP.time, its output to OUT_DIR/STEP.log.
set -euo pipefail
cd /srv/projects/donovan/gtdb_compression
O=$1; OLD=$2; NEW=$3; REF=$4; T=${THREADS:-64}
A=data/gtdb_r226; B=data/gtdb_r232
G=$O/gcompress.bin
step() { local n=$1; shift; /usr/bin/time -v -o "$O/$n.time" "$@" > "$O/$n.log" 2>&1
  awk -v n="$n" '/Elapsed/{e=$NF} /Maximum/{m=$NF} /User time/{u=$NF} /System time/{s=$NF} END{printf "%s\t%s\t%.0f CPU s\t%.1f GB\n",n,e,u+s,m/1048576}' "$O/$n.time" >> "$O/steps.tsv"; }
: > "$O/steps.tsv"
# GTDB's trees and metadata without RS_ and GB_ before their accessions
scripts/gtdb_plain.sh $A; scripts/gtdb_plain.sh $B

step order $G order -g "$OLD" -o "$O/r226_order.txt" --tree $A/bac120_r226.plain.tree.gz --tree $A/ar53_r226.plain.tree.gz --min-group-bases 2000000000 -t $T
step build $G build -g "$OLD" --order "$O/r226_order.txt" --representatives "$O/r226_reps.txt" --meta release=R226 -o "$O/update.gcz" -t $T
step table $G table add "$O/update.gcz" metadata $A/bac120_metadata_r226.plain.tsv.gz $A/ar53_metadata_r226.plain.tsv.gz -t $T
stat -c 'R226 archive: %s bytes' "$O/update.gcz" >> "$O/steps.tsv"
step dry_run $G append "$O/update.gcz" -g "$NEW" --order bench/m5/r232_order.txt --representatives "$O/r232_reps.txt" --prune --dry-run -t $T
step append $G append "$O/update.gcz" -g "$NEW" --order bench/m5/r232_order.txt --representatives "$O/r232_reps.txt" --prune --verify --meta release=R232 \
  --table metadata=$B/bac120_metadata_r232.plain.tsv.gz,$B/ar53_metadata_r232.plain.tsv.gz -t $T
stat -c 'after the update: %s bytes' "$O/update.gcz" >> "$O/steps.tsv"
step verify $G verify "$O/update.gcz" -t $T
step extract $G extract "$O/update.gcz" --all --null -t $T
step compact $G compact "$O/update.gcz" -o "$O/compact.gcz" -t $T
stat -c 'compacted: %s bytes' "$O/compact.gcz" >> "$O/steps.tsv"
$G info "$O/update.gcz" > "$O/info.txt" 2>&1
for a in "$O/update.gcz new" "$O/compact.gcz compact" "$REF ref"; do set -- $a; $G list "$1" --columns accession,md5,taxonomy 2> "$O/list_$2.log" | LC_ALL=C sort > "$O/$2.tsv"
  $G list "$1" --representatives 2>> "$O/list_$2.log" | cut -f1 | LC_ALL=C sort > "$O/$2_reps.txt"; done
echo done > "$O/done"
