#!/bin/bash
# $1 accession, $2 dir, $3 dest root
acc=$1; d=$2; out=$3/$acc; mkdir -p $out
base=$(basename $d)
cp $d/${base}_genomic.fna.gz $out/genome.fna.gz 2>/dev/null || echo "nogenome $acc"
if [ -d $d/prodigal ]; then
  for k in gff fna faa; do cp $d/prodigal/${acc}_protein.$k.gz $out/ 2>/dev/null || echo "no$k $acc"; done
  cp $d/prodigal/prodigal_translation_table.tsv $out/ 2>/dev/null || echo "nott $acc"
else echo "noprodigal $acc"; fi
