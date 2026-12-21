#!/bin/bash
# Glimmer3 on one genome: train an ICM on long ORFs, then predict. Usage: run_glimmer.sh ACCESSION TABLE [linear]
set -euo pipefail
cd /srv/projects/donovan/gtdb_compression/bench/genecallers
acc=$1; table=$2
# Glimmer knows codes 1, 4 and 11 by number; for table 25 (TGA = Gly) give the stop codons instead
code="-z $table"; [ "$table" = 25 ] && code="-Z taa,tag"
G=/srv/projects/donovan/gtdb_compression/third_party/envs/glimmer/bin
o=out/glimmer/$acc; mkdir -p $o
# long-orfs trains on one sequence: join the contigs with a stop-rich spacer
{ echo ">all"; awk '/^>/{if(NR>1) printf "NNNNNNNNNNTTAGTTAGTTAG"; next} {printf "%s", $0}' genomes/$acc.fna; echo; } > $o/all.fna
$G/long-orfs -n -t 1.15 $code $o/all.fna $o/run.longorfs > $o/long-orfs.log 2>&1
$G/extract -t $o/all.fna $o/run.longorfs > $o/run.train
$G/build-icm -r $o/run.icm < $o/run.train
lin=""; [ "${3:-}" = linear ] && lin="-l"   # draft contigs are linear; complete replicons circular
$G/glimmer3 -o50 -g110 -t30 $code $lin genomes/$acc.fna $o/run.icm $o/run > $o/glimmer3.log 2>&1
/usr/bin/python3.12 -I glimmer_to_gff.py genomes/$acc.fna $o/run.predict $table > out/glimmer/$acc.gff
