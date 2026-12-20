#!/bin/bash
# gCompress against genopack on two test sets: build cost and size, then query times.
# Times: wall, user, system (s), peak resident memory (kB), one line per run in times.tsv.
set -uo pipefail
W=/tmp/claude-1146/-srv-projects1-donovan-gtdb-compression/6f1c0c2f-726a-4cba-8e98-3c5d7e4d1647/scratchpad/gp
cd $W
GC=$W/gc.bin
GP=/srv/projects/donovan/gtdb_compression/third_party/genopack/build/genopack
M5=/srv/projects/donovan/gtdb_compression/bench/m5
declare -A ORDER=([sparse]=$M5/r232_order.txt [campy]=$M5/campylo_order_tree.txt)
T=$W/times.tsv
[ -f $T ] || printf 'set\ttool\tstep\titem\trep\twall_s\tuser_s\tsys_s\tmaxrss_kB\n' > $T

run() {  # set tool step item rep -- command...
  local s=$1 tool=$2 step=$3 item=$4 rep=$5; shift 6
  /usr/bin/time -f "%e\t%U\t%S\t%M" -o $W/.t "$@" > $W/.out 2> $W/.err
  local rc=$?
  printf '%s\t%s\t%s\t%s\t%s\t%s\n' $s $tool $step $item $rep "$(cat $W/.t | tail -1)" >> $T
  [ $rc -eq 0 ] || { echo "FAILED rc=$rc: $s $tool $step $item"; tail -5 $W/.err; }
}

for s in sparse campy; do
  # Builds, 16 threads each.
  run $s gcompress build - 1 -- $GC build -q -t 16 -g $s.tsv --order ${ORDER[$s]} -o $s.gcz -f
  rm -f $s.def.gpk $s.sto.gpk
  run $s genopack build_default - 1 -- $GP build -i $s.gp.tsv -o $s.def.gpk -t 16
  cp $W/.err $W/$s.def.build.log
  run $s genopack build_storage - 1 -- $GP build -i $s.gp.tsv -o $s.sto.gpk -t 16 --no-sketch --no-gstx --no-pcore
  cp $W/.err $W/$s.sto.build.log
  $GP stat $s.def.gpk > $s.def.stat 2>&1
  $GP stat $s.sto.gpk > $s.sto.stat 2>&1
done

for s in sparse campy; do
  # One genome, 4 threads, the two tools alternately.
  while read a; do
    run $s gcompress genome $a 1 -- sh -c "$GC extract $s.gcz --genome $a -c -t 4 > /dev/null"
    run $s genopack genome $a 1 -- $GP extract $s.def.gpk --accession $a -o /dev/null -t 4
  done < q_${s}_genome.txt
  # One genus, 16 threads.
  while read g; do
    run $s gcompress genus $g 1 -- sh -c "$GC extract $s.gcz --taxon g__$g -c -t 16 > /dev/null"
    run $s genopack genus $g 1 -- $GP extract $s.def.gpk --accessions-file genus/${s}_$g.acc -o /dev/null -t 16
  done < q_${s}_genus.txt
  # Everything, 16 threads, twice each.
  for rep in 1 2; do
    run $s gcompress all - $rep -- sh -c "$GC extract $s.gcz --all -c -t 16 > /dev/null"
    run $s genopack all - $rep -- $GP extract $s.def.gpk -o /dev/null -t 16
    cp $W/.err $W/$s.gp.all.$rep.log
  done
done
echo done > $W/bench.done
