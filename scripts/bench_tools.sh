#!/usr/bin/env bash
# Smoke-test benchmark of third-party compressors on a directory of uncompressed FASTA files.
# Usage: bench_tools.sh <set_name> <threads>
# Expects bench/raw/<set_name>/*.fna and bench/sets/<set_name>.txt (gz paths)
set -uo pipefail
SET=$1; T=${2:-16}
ROOT=/srv/projects/donovan/gtdb_compression
BIN=$ROOT/third_party/bin
RAW=$ROOT/bench/raw/$SET
OUT=$ROOT/bench/out/$SET
mkdir -p "$OUT"; rm -rf "$OUT"/*
RES=$ROOT/bench/results_$SET.tsv
echo -e "set\ttool\tbytes\tcomp_s\tdecomp_s\tcomp_maxrss_kb\tdecomp_maxrss_kb\tok" > "$RES"
RAWBYTES=$(du -sb "$RAW" | cut -f1)
ls "$RAW"/*.fna > "$OUT/files.txt"
cat "$RAW"/*.fna > "$OUT/concat.fna"
md5_all=$(cat "$RAW"/*.fna | md5sum | cut -d' ' -f1)

timeit() { # outfile cmd...
  local f=$1; shift
  /usr/bin/time -f "%e %M" -o "$f" "$@"
}
record() { # tool bytes ctime dtime ok
  local tool=$1 bytes=$2 c=$3 d=$4 ok=$5
  echo -e "$SET\t$tool\t$bytes\t$(cut -d' ' -f1 $c)\t$(cut -d' ' -f1 $d)\t$(cut -d' ' -f2 $c)\t$(cut -d' ' -f2 $d)\t$ok" >> "$RES"
}

echo -e "$SET\traw\t$RAWBYTES\t\t\t\t\t" >> "$RES"
echo -e "$SET\tgzip_ncbi\t$(du -cbL $(cat $ROOT/bench/sets/$SET.txt) | tail -1 | cut -f1)\t\t\t\t\t" >> "$RES"

# --- AGC
timeit $OUT/agc.c $BIN/agc create -t $T -o $OUT/x.agc $(cat $OUT/files.txt) 2>/dev/null
mkdir -p $OUT/agc_d
timeit $OUT/agc.d $BIN/agc getcol -t $T -o $OUT/agc_d/ $OUT/x.agc
# agc stores sample names without path; compare sequence content (AGC writes uppercase/line-width may differ)
ok=$(cat $OUT/agc_d/* | grep -v '>' | tr -d '\n' | md5sum | cut -d' ' -f1)
ref=$(cat "$RAW"/*.fna | grep -v '>' | tr -d '\n' | md5sum | cut -d' ' -f1)
record agc $(stat -c %s $OUT/x.agc) $OUT/agc.c $OUT/agc.d $([ "$ok" = "$ref" ] && echo seq_ok || echo seq_DIFF)
rm -rf $OUT/agc_d

# --- MBGC (default and max modes)
for m in 1 3; do
  timeit $OUT/mbgc$m.c $BIN/mbgc c -m $m -t $T -I $OUT/files.txt $OUT/x$m.mbgc >/dev/null 2>&1
  mkdir -p $OUT/mbgc_d
  timeit $OUT/mbgc$m.d $BIN/mbgc d -t $T $OUT/x$m.mbgc $OUT/mbgc_d >/dev/null 2>&1
  ok=$(cat $OUT/mbgc_d/*.fna | md5sum | cut -d' ' -f1)
  record mbgc_m$m $(stat -c %s $OUT/x$m.mbgc) $OUT/mbgc$m.c $OUT/mbgc$m.d $([ "$ok" = "$md5_all" ] && echo exact || echo DIFF)
  rm -rf $OUT/mbgc_d
done

# --- Hecate on the concatenated multi-FASTA (no file boundaries)
for meth in "zstd:19" "bwt" "markov"; do
  tag=hecate_$(echo $meth | tr ':' '_')
  timeit $OUT/$tag.c $BIN/hecate encode -f -M "$meth" -o $OUT/$tag.he $OUT/concat.fna >/dev/null 2>&1
  timeit $OUT/$tag.d $BIN/hecate decode -f -o $OUT/$tag.fna $OUT/$tag.he >/dev/null 2>&1
  ok=$(md5sum < $OUT/$tag.fna | cut -d' ' -f1)
  record $tag $(stat -c %s $OUT/$tag.he 2>/dev/null || echo NA) $OUT/$tag.c $OUT/$tag.d $([ "$ok" = "$md5_all" ] && echo exact || echo DIFF)
  rm -f $OUT/$tag.fna
done

# --- Generic: xz -9 (MiniPhy-style back-end, unordered) and zstd long-range
timeit $OUT/xz.c sh -c "xz -9 -T1 -c $OUT/concat.fna > $OUT/concat.xz"
timeit $OUT/xz.d sh -c "xz -dc $OUT/concat.xz | md5sum > $OUT/xz.md5"
record xz9_single_thread $(stat -c %s $OUT/concat.xz) $OUT/xz.c $OUT/xz.d $([ "$(cut -d' ' -f1 $OUT/xz.md5)" = "$md5_all" ] && echo exact || echo DIFF)
timeit $OUT/zst.c sh -c "zstd -q -19 --long=31 -T$T -c $OUT/concat.fna > $OUT/concat.zst"
timeit $OUT/zst.d sh -c "zstd -q -d --long=31 -c $OUT/concat.zst | md5sum > $OUT/zst.md5"
record zstd19_long31 $(stat -c %s $OUT/concat.zst) $OUT/zst.c $OUT/zst.d $([ "$(cut -d' ' -f1 $OUT/zst.md5)" = "$md5_all" ] && echo exact || echo DIFF)

# --- Baseline: decompressing the NCBI .fna.gz files (what "read from disk" means today)
timeit $OUT/gz.d sh -c "cat $ROOT/bench/sets/$SET.txt | xargs -P $T -n 8 zcat | wc -c > /dev/null"
timeit $OUT/gzseq.d sh -c "cat $ROOT/bench/sets/$SET.txt | xargs -n 8 zcat | wc -c > /dev/null"
echo -e "$SET\tzcat_parallel_$T\t\t\t$(cut -d' ' -f1 $OUT/gz.d)\t\t\t" >> "$RES"
echo -e "$SET\tzcat_serial\t\t\t$(cut -d' ' -f1 $OUT/gzseq.d)\t\t\t" >> "$RES"
rm -f $OUT/concat.fna
column -t -s $'\t' "$RES"
