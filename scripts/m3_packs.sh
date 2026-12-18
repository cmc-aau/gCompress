#!/usr/bin/env bash
# Run gcompress codec-bench (gseq) on every pack_*.txt in a directory; sum seq + header bytes.
# Usage: m3_packs.sh <packdir> <parallel_jobs> [extra codec-bench args...]
set -uo pipefail
D=$1; J=${2:-16}; shift 2
G=/srv/projects/donovan/gtdb_compression/gcompress/target/release/gcompress
OUT=$(mktemp -d)
ls "$D"/pack_*.txt | xargs -P "$J" -I{} sh -c 'g=$0; f=$1; o=$2; shift 2; "$g" codec-bench "$f" "$@" > "$o/$(basename "$f").out" 2>&1 || echo "FAIL $f" >&2' "$G" {} "$OUT" "$@"
awk '/^codec=/{for(i=1;i<=NF;i++){split($i,a,"="); if(a[1]=="bytes")b+=a[2]; if(a[1]=="hdr_bytes")h+=a[2]; if(a[1]=="dec_s")d+=a[2]; if(a[1]=="enc_s")e+=a[2]}; n++}
     END{printf "packs=%d seq_bytes=%d hdr_bytes=%d total=%d enc_cpu_s=%.0f dec_cpu_s=%.0f\n", n, b, h, b+h, e, d}' "$OUT"/*.out
rm -rf "$OUT"
