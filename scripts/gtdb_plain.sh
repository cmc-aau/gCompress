#!/bin/bash
# GTDB writes accessions as RS_GCF_... and GB_GCA_... in its taxonomy, metadata and tree files.
# gCompress keeps accessions as they are given, so this writes copies of those files without the
# prefix, beside the originals: NAME.tsv.gz -> NAME.plain.tsv.gz, NAME.tree.gz -> NAME.plain.tree.gz.
# A copy that is newer than its original is left alone.
#   gtdb_plain.sh DIR        e.g. data/gtdb_r232
set -euo pipefail
dir=${1:?usage: gtdb_plain.sh DIR}
zip=gzip; command -v pigz > /dev/null && zip=pigz
shopt -s nullglob
for f in "$dir"/*_metadata_r*.tsv.gz "$dir"/*_taxonomy_r*.tsv.gz "$dir"/*.tree.gz; do
  case "$f" in *.plain.*) continue ;; esac
  case "$f" in
    *.tree.gz) out=${f%.tree.gz}.plain.tree.gz; cut='s/(RS|GB)_(GC[AF]_)/\2/g' ;;
    *)         out=${f%.tsv.gz}.plain.tsv.gz;   cut='s/^(RS|GB)_//' ;;
  esac
  [ "$out" -nt "$f" ] && continue
  gunzip -c "$f" | sed -E "$cut" | $zip -c > "$out.tmp.$$"
  mv "$out.tmp.$$" "$out"
  echo "wrote $out" >&2
done
