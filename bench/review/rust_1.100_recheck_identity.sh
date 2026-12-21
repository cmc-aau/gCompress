#!/bin/bash
# Are the two compilers' results the same? Run after bench.py. Usage: identity.sh SCRATCH
S=$1; O=$S/out; A=1.91.0; B=1.100.1
P=/srv/projects/donovan/gtdb_compression
say(){ echo "== $*"; }
same(){ if cmp -s "$1" "$2"; then echo "SAME   $3"; else echo "DIFFER $3"; fi; }
say "archive sizes (bytes)"
stat -c '%s %n' $O/*.gcz | sed "s#$O/##"
say "stats, apart from the path and the timestamps"
for set in sparse campy genes table; do
  for tc in $A $B; do $S/gcz_$B stats $O/${set}_${tc}_0.gcz | grep -v '^archive' | sed -E 's/[0-9]{4}-[0-9]{2}-[0-9]{2}T[0-9:]+Z/TIME/g' > $S/id_stats_${set}_$tc.txt; done
  same $S/id_stats_${set}_$A.txt $S/id_stats_${set}_$B.txt "stats $set"
done
say "listings: accession, pack, index, sizes, md5, taxonomy, genes"
for set in sparse campy genes; do
  for tc in $A $B; do $S/gcz_$tc list --columns accession,pack,index,fasta_bytes,contigs,bases,md5,taxonomy,genes $O/${set}_${tc}_0.gcz > $S/id_list_${set}_$tc.txt 2>/dev/null || $S/gcz_$tc list --columns accession,pack,index,fasta_bytes,contigs,bases,md5,taxonomy $O/${set}_${tc}_0.gcz > $S/id_list_${set}_$tc.txt; done
  same $S/id_list_${set}_$A.txt $S/id_list_${set}_$B.txt "list $set ($(wc -l < $S/id_list_${set}_$A.txt) lines)"
done
say "contig listings"
for tc in $A $B; do $S/gcz_$tc list --contigs $O/campy_${tc}_0.gcz > $S/id_contigs_$tc.txt; done
same $S/id_contigs_$A.txt $S/id_contigs_$B.txt "list --contigs campy ($(wc -l < $S/id_contigs_$A.txt) lines)"
say "each binary verifies the other's archive"
for set in sparse campy genes; do
  $S/gcz_$A verify -q -t 32 $O/${set}_${B}_0.gcz > $S/id_verify_${set}_a.log 2>&1; echo "rc=$? $A verifies $set built by $B"
  $S/gcz_$B verify -q -t 32 $O/${set}_${A}_0.gcz > $S/id_verify_${set}_b.log 2>&1; echo "rc=$? $B verifies $set built by $A"
done
say "extracted FASTA, sparse, each binary on the other's archive"
for tc in $A $B; do other=$B; [ $tc = $B ] && other=$A
  rm -rf $S/id_fa_$tc; $S/gcz_$tc extract -q --all -t 16 -O $S/id_fa_$tc $O/sparse_${other}_0.gcz
  (cd $S/id_fa_$tc && find . -type f | sort | xargs md5sum) > $S/id_fa_$tc.md5
done
same $S/id_fa_$A.md5 $S/id_fa_$B.md5 "FASTA of $(wc -l < $S/id_fa_$A.md5) genomes"
awk '{sub("^\\./","",$2); sub("\\.fna$","",$2); print $2"\t"$1}' $S/id_fa_$A.md5 | sort > $S/id_fa_md5.tsv
tail -n +2 $S/id_list_sparse_$A.txt | cut -f1,7 | sort > $S/id_cat_md5.tsv
same $S/id_fa_md5.tsv $S/id_cat_md5.tsv "extracted MD5s against the catalogue's"
rm -rf $S/id_fa_$A $S/id_fa_$B
say "gzip output, one genus, as a tar stream at one thread"
for tc in $A $B; do $S/gcz_$tc extract -q --taxon g__Sulfurovum --gzip 6 --tar -t 1 $O/campy_${A}_0.gcz | md5sum > $S/id_gz_$tc.md5; done
same $S/id_gz_$A.md5 $S/id_gz_$B.md5 "gzip tar of g__Sulfurovum"
say "gene files, one genus, each binary on the other's archive"
for tc in $A $B; do other=$B; [ $tc = $B ] && other=$A
  rm -rf $S/id_gn_$tc; $S/gcz_$tc extract -q --taxon g__Campylobacter --files genome,gff,genes,proteins -t 16 -O $S/id_gn_$tc $O/genes_${other}_0.gcz
  (cd $S/id_gn_$tc && find . -type f | sort | xargs md5sum) > $S/id_gn_$tc.md5
done
same $S/id_gn_$A.md5 $S/id_gn_$B.md5 "genome, GFF, gene and protein files ($(wc -l < $S/id_gn_$A.md5) files)"
rm -rf $S/id_gn_$A $S/id_gn_$B
say "metadata table, SQL and --where"
Q='SELECT genus, count(*) AS n, avg(checkm2_completeness) AS c, sum(gc_percentage) AS g, max(genome_size) AS m FROM genomes GROUP BY genus ORDER BY n DESC, genus'
for tc in $A $B; do
  $S/gcz_$tc table export $O/table_${tc}_0.gcz gtdb -o $S/id_tab_$tc.tsv
  $S/gcz_$tc sql -q $O/table_${tc}_0.gcz "$Q" > $S/id_sql_$tc.tsv
  $S/gcz_$tc list --where "checkm2_completeness >= 95 AND ncbi_country LIKE 'Denmark%'" $O/table_${tc}_0.gcz > $S/id_where_$tc.txt
  $S/gcz_$tc table schema $O/table_${tc}_0.gcz gtdb > $S/id_schema_$tc.txt
done
same $S/id_tab_$A.tsv $S/id_tab_$B.tsv "table export ($(wc -l < $S/id_tab_$A.tsv) lines)"
same $S/id_sql_$A.tsv $S/id_sql_$B.tsv "sql result ($(wc -l < $S/id_sql_$A.tsv) lines)"
same $S/id_where_$A.txt $S/id_where_$B.txt "list --where ($(wc -l < $S/id_where_$A.txt) genomes)"
same $S/id_schema_$A.txt $S/id_schema_$B.txt "table schema"
say "order output"
same $O/order_${A}_0.txt $O/order_${B}_0.txt "order sparse"
say "one-thread builds of sparse: whole files compared"
for tc in $A $B; do $S/gcz_$tc build -q -t 1 --max-memory 0 -g $S/sparse.tsv --order $P/bench/m5/r232_order.txt -o $O/t1_$tc.gcz -f & done; wait
stat -c '%s %n' $O/t1_*.gcz | sed "s#$O/##"
echo "bytes that differ: $(cmp -l $O/t1_$A.gcz $O/t1_$B.gcz | wc -l)"
cmp -l $O/t1_$A.gcz $O/t1_$B.gcz | head -20
echo identity done
