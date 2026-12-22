#!/bin/bash
# usage: repro.sh BINARY  (in tables/w, with a.gcz)
G=$1; set -- $(sed -n '1,12p' ../../data/small.acc | tr '\n' ' ')
export RAYON_NUM_THREADS=8
q(){ grep -E "WARN|ERROR" | cut -c1-230; }
echo "== rowid column"; cp a.gcz t.gcz; printf "accession\trowid\tx\n$1\t3\t1\n$2\t4\t2\n$3\t5\t3\n" > r.tsv; $G table add t.gcz m r.tsv 2>&1 | q; echo "expect $1; got $($G list t.gcz --where 'x = 1' 2>&1)"
echo "== quoted misspelt column"; cp a.gcz t.gcz; printf "accession\tcountry\tcomp\trep\n$1\tDenmark\t99.5\tt\n$2\tNO\t50\tf\n$3\tFrance\t20\tf\n" > r.tsv; $G table add t.gcz m r.tsv 2>&1 | q; $G list t.gcz --where '"compp" >= 95' 2>&1 | tail -2 | cut -c1-200;  $G list t.gcz --where '"compp" >= 95' 2>/dev/null | wc -l; $G list t.gcz --where 'country = "Denmark"' 2>&1 | cut -c1-200
echo "== boolean against its spelling"; echo "rep = 't': $($G list t.gcz --where "rep = 't'" 2>/dev/null | wc -l); rep != 't': $($G list t.gcz --where "rep != 't'" | wc -l); rep: $($G list t.gcz --where rep | wc -l); not rep: $($G list t.gcz --where 'not rep' | wc -l)"
echo "== header"; cp a.gcz t.gcz; printf "accession,\"a\nb\"\n$1,1\n" > r.csv; $G table add t.gcz m r.csv 2>&1 | q; $G table export t.gcz m | cat -A
echo "== merge"; cp a.gcz t.gcz; printf "accession\tp\tq\n$1\t1\t5\n$2\t2\t6\n$3\t3\t7\n" > r.tsv; printf "accession\tz\n$1\t10\n$2\t20\n" > r2.tsv; $G table add t.gcz m r.tsv >/dev/null 2>&1;  $G table add t.gcz m r2.tsv --merge 2>&1 | q;  $G table export t.gcz m
echo "== csv, unclosed quote"; cp a.gcz t.gcz; /usr/bin/time -f %es $G table add t.gcz m q20000.csv 2>&1 | grep -E "ERR|s$"
echo "== subset of a long value"; cp a.gcz t.gcz; $G table add t.gcz m bigtxt.tsv >/dev/null 2>&1; rm -f s.gcz; $G subset t.gcz --genome $1 -o s.gcz 2>&1 | grep -E "ERR|Done"
echo "== plus signs"; cp a.gcz t.gcz; printf "accession\tp\n$1\t+61412345678\n" > r.tsv; $G table add t.gcz m r.tsv >/dev/null 2>&1; $G table export t.gcz m
echo "== export onto the archive"; $G table export t.gcz m -o t.gcz 2>&1; $G info t.gcz 2>&1 | head -1
