#!/bin/bash
# Run one gene caller on the genomes in genomes.tsv, or only on the accessions given.
# Usage: run_callers.sh prokka|bakta|balrog|pyrodigal|prodigalgv|fraggenescan|mga [ACCESSION ...]
set -uo pipefail
cd /srv/projects/donovan/gtdb_compression/bench/genecallers
T=/srv/projects/donovan/gtdb_compression/third_party
tool=$1; shift; export PATH=$T/envs/$tool/bin:$PATH
only=" $* "
mkdir -p out/$tool logs
tail -n +2 genomes.tsv | while IFS=$'\t' read acc org dom table note; do
  [ -n "$*" ] && [[ "$only" != *" $acc "* ]] && continue
  lt=G$(echo $acc | tr -dc '0-9' | cut -c4-9)
  complete=""; [[ "$note" == complete* || "$note" == *replicons* ]] && complete=1
  case $tool in
    prokka) prokka --force --cpus 8 --outdir out/prokka/$acc --prefix $acc --locustag $lt \
              --kingdom $dom --gcode $table genomes/$acc.fna ;;
    bakta)  bakta --force --threads 8 --db $T/bakta_db/db-light --output out/bakta/$acc --prefix $acc \
              --locus-tag $lt --translation-table $table --keep-contig-headers --skip-plot \
              ${complete:+--complete} genomes/$acc.fna ;;
    # Balrog implements tables 11 and 4 only; table 4 has the same stops as 25 (TAA, TAG), so it stands in.
    # Balrog fetches its models with torch.hub into its --temp dir; trusted_list there names its model repo.
    # The temp dir is on local disk: unpacking the model on NFS fails (.nfs files block rmtree).
    balrog) bT=${BALROG_TMP:-${TMPDIR:-/tmp}/balrog_tmp}   # must be local disk: unpacking the model fails on NFS
            mkdir -p $bT out/balrog; echo Markusjsommer_balrog_models > $bT/trusted_list; bt=$table; [ "$table" = 25 ] && bt=4
            balrog --in genomes/$acc.fna --out out/balrog/$acc.gff --temp=$bT/ --table $bt ;;
    # Pyrodigal: single mode with the genome's table, as GTDB runs Prodigal
    pyrodigal) pyrodigal -i genomes/$acc.fna -f gff -o out/pyrodigal/$acc.gff -d out/pyrodigal/$acc.fna \
              -a out/pyrodigal/$acc.faa -g $table ;;
    # Prodigal-gv: metagenome mode, as geNomad runs it; it picks the genetic code itself
    prodigalgv) prodigal-gv -p meta -i genomes/$acc.fna -f gff -o out/prodigalgv/$acc.gff \
              -d out/prodigalgv/$acc.fna -a out/prodigalgv/$acc.faa ;;
    # FragGeneScan: complete-genome mode with its Illumina-free model; it knows only the standard code
    fraggenescan) run_FragGeneScan.pl -genome=genomes/$acc.fna -out=out/fraggenescan/$acc -complete=1 \
              -train=complete -thread=8 ;;
    # MetaGeneAnnotator: single-species mode; native output only
    mga)    mga genomes/$acc.fna -s > out/mga/$acc.mga ;;
  esac < /dev/null > logs/${tool}_$acc.log 2>&1
  echo "$tool $acc exit $?"
done
