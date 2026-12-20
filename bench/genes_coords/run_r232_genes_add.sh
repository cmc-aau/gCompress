#!/bin/bash
# Add GTDB R232's Prodigal genes to the R232 archive in place (docs/GENES.md §8, step 1).
# Usage: run_r232_genes_add.sh GCOMPRESS ARCHIVE WORKDIR
# The genes table lists every genome of the archive with <dir>/prodigal/<acc>_protein.gff.gz,
# except those in r232_genes_excluded.txt (GTDB files that cannot be used, with the reason).
# The add only appends: `truncate -s <old size> ARCHIVE` undoes it (the old size is logged).
set -euo pipefail
G=$1; A=$2; W=$3
DIRS=/srv/db/gtdb/genomes/ncbi/release232/genome_dirs.tsv
here=$(dirname "$(readlink -f "$0")")
echo "archive $A: $(stat -c %s "$A") bytes before" > "$here/r232_genes_add.log"
"$G" list "$A" > "$W/r232_accs.txt"
grep -v '^#' "$here/r232_genes_excluded.txt" > "$W/r232_genes_excluded.txt"
awk -F'\t' 'FILENAME==ARGV[1]{skip[$1]=1; next} FILENAME==ARGV[2]{want[$1]=1; next} ($1 in want) && !($1 in skip){print $1"\t"$2"/prodigal/"$1"_protein.gff.gz"}' "$W/r232_genes_excluded.txt" "$W/r232_accs.txt" "$DIRS" > "$W/r232_genes.tsv"
echo "genes table: $(wc -l < "$W/r232_genes.tsv") genomes" >> "$here/r232_genes_add.log"
/usr/bin/time -v -o "$here/r232_genes_add.time" "$G" genes add -t 64 "$A" prodigal "$W/r232_genes.tsv" --refused "$here/r232_genes_refused.tsv" >> "$here/r232_genes_add.log" 2>&1
echo "archive $A: $(stat -c %s "$A") bytes after" >> "$here/r232_genes_add.log"
