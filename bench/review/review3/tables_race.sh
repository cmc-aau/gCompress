# lost update: two overlapping --merge runs, both exit 0, one is lost
for d in 4 5; do cp big/big.gcz big/x.gcz; ./bin0 -t 5 table add big/x.gcz m w/c1.tsv >/dev/null 2>&1
./bin0 -t 5 table add big/x.gcz m w/ca2.tsv --merge > w/la 2>&1 & p1=$!; sleep $d; ./bin0 -t 5 table add big/x.gcz m w/cb.tsv --merge > w/lb 2>&1 & p2=$!; wait $p1; r1=$?; wait $p2; echo "second started after $d s: exit $r1 $?; columns: $(./bin0 table schema big/x.gcz m | cut -f1 | tail -n +2 | tr '\n' ' ')"; done
