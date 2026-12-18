#!/usr/bin/env bash
# Compress every pack of every strategy under <expdir> with MBGC -m 3 and report total size.
# Usage: m1_run_packs.sh <expdir> <parallel_jobs> <threads_per_job>
# Writes <expdir>/results.tsv: strategy, packs, genomes, bytes, wall_s
set -uo pipefail
EXP=$1; J=${2:-24}; T=${3:-4}
MBGC=/srv/projects/donovan/gtdb_compression/third_party/bin/mbgc
RES=$EXP/results.tsv
[ -s "$RES" ] || echo -e "strategy\tpacks\tgenomes\tbytes\twall_s" > "$RES"
for sdir in "$EXP"/*/; do
  s=$(basename "$sdir")
  grep -q "^$s	" "$RES" && continue
  start=$(date +%s.%N)
  ls "$sdir"/pack_*.txt | xargs -P "$J" -I{} sh -c '"$0" c -m 3 -t "$1" -I "$2" "${2%.txt}.mbgc" > /dev/null 2>&1 || echo "FAIL $2" >&2' "$MBGC" "$T" {}
  end=$(date +%s.%N)
  bytes=$(cat "$sdir"/pack_*.mbgc 2>/dev/null | wc -c)
  np=$(ls "$sdir"/pack_*.txt | wc -l)
  ng=$(cat "$sdir"/pack_*.txt | wc -l)
  nm=$(ls "$sdir"/pack_*.mbgc 2>/dev/null | wc -l)
  [ "$nm" = "$np" ] || echo "WARNING $s: $nm of $np packs compressed" >&2
  echo -e "$s\t$np\t$ng\t$bytes\t$(echo "$end - $start" | bc)" >> "$RES"
  rm -f "$sdir"/pack_*.mbgc
done
column -t "$RES"
