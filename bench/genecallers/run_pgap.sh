#!/bin/bash
# NCBI PGAP on one genome, in debug mode so intermediate files (GeneMarkS-2's own output) are kept.
# Usage: run_pgap.sh ACCESSION     (inputs in pgap_in/ACCESSION: genome.fna, submol.yaml, input.yaml)
set -uo pipefail
cd /srv/projects/donovan/gtdb_compression/bench/genecallers
P=/srv/projects/donovan/gtdb_compression/third_party/pgap
acc=$1
export PGAP_INPUT_DIR=$P/data APPTAINER_CACHEDIR=$P/cache APPTAINER_TMPDIR=$P/tmp TMPDIR=$P/tmp
mkdir -p out/pgap logs
/usr/bin/python3.12 $P/pgap.py -n --no-self-update -D apptainer -c 16 -d --ignore-all-errors \
    -o out/pgap/$acc pgap_in/$acc/input.yaml > logs/pgap_$acc.log 2>&1
echo "pgap $acc exit $?"
