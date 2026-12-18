#!/usr/bin/env bash
# R2 benchmark: time to obtain all genomes from (a) the original NCBI .fna.gz files and
# (b) a gcompress archive of the same genomes.
# Usage: r2_throughput.sh <genomes.tsv (acc, path, taxonomy)> <outdir> <threads>
# Run (a) first on files not read recently, so the first zcat pass is cold.
set -euo pipefail
TSV=$1; OUT=$2; T=${3:-64}
G=/srv/projects/donovan/gtdb_compression/gcompress/target/release/gcompress
mkdir -p "$OUT"
RES=$OUT/r2_results.tsv
echo -e "what\tseconds\tbytes_out\tMB_per_s" > "$RES"
t() { local s e; s=$(date +%s.%N); "$@"; e=$(date +%s.%N); echo "$e - $s" | bc; }
rec() { echo -e "$1\t$2\t$3\t$(echo "scale=0; $3 / $2 / 1000000" | bc)" >> "$RES"; }

cut -f2 "$TSV" > "$OUT/paths.txt"
gzbytes=$(xargs -a "$OUT/paths.txt" stat -L -c %s | paste -sd+ | bc)
echo "input .fna.gz bytes: $gzbytes" >&2

# (a) original files: parallel zcat to /dev/null (cold, then warm)
s=$(t sh -c "xargs -a $OUT/paths.txt -P $T -n 16 zcat | wc -c > $OUT/raw_bytes.txt")
raw=$(cat "$OUT/raw_bytes.txt")
rec "zcat_ncbi_gz_cold_P$T" "$s" "$raw"
s=$(t sh -c "xargs -a $OUT/paths.txt -P $T -n 16 zcat > /dev/null")
rec "zcat_ncbi_gz_warm_P$T" "$s" "$raw"
# reading the compressed bytes only (I/O part of the baseline, warm)
s=$(t sh -c "xargs -a $OUT/paths.txt -P $T -n 16 cat > /dev/null")
rec "cat_ncbi_gz_warm_P$T" "$s" "$gzbytes"
# (a') original files written out as individual .fna files (what extract -O does)
rm -rf "$OUT/zcat_files"; mkdir -p "$OUT/zcat_files"
s=$(t sh -c "awk -F'\t' '{print \$1\"\t\"\$2}' $TSV | xargs -P $T -n 2 sh -c 'zcat \"\$1\" > $OUT/zcat_files/\$0.fna'")
rec "zcat_ncbi_gz_to_files_P$T" "$s" "$raw"
rm -rf "$OUT/zcat_files"

# (b) gcompress
s=$(t "$G" -t "$T" build -q -g "$TSV" -o "$OUT/sample.gcz")
rec "gcompress_build_P$T" "$s" "$raw"
arch=$(stat -c %s "$OUT/sample.gcz")
s=$(t "$G" -t "$T" extract "$OUT/sample.gcz" --all --null)
rec "gcompress_decode_null_P$T" "$s" "$raw"
s=$(t sh -c "$G -t $T extract $OUT/sample.gcz --all -c | wc -c > /dev/null")
rec "gcompress_decode_stdout_P$T" "$s" "$raw"
rm -rf "$OUT/gcz_files"
s=$(t "$G" -t "$T" extract "$OUT/sample.gcz" --all -O "$OUT/gcz_files")
rec "gcompress_extract_to_files_P$T" "$s" "$raw"
rm -rf "$OUT/gcz_files"
echo -e "sizes\traw=$raw\tgz=$gzbytes\tgcz=$arch" >> "$RES"
column -t "$RES"
