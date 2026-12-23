"""Rust 1.91.0 against 1.100.1 on one commit of gCompress (DESIGN.md §21.1): every test runs both binaries, in random order.
Usage: bench.py SCRATCH PHASE...   (phases: build decode genes table extra extra2)
SCRATCH holds gcz_1.91.0 and gcz_1.100.1 (the two release binaries), out/ (empty), and:
  sparse.tsv        the genome-table rows of the 738 genomes in R232 pooled packs 1328-1339 (bench/m5/r232_list.tsv)
  campy_genes.tsv   accession and <genome dir>/prodigal/<accession>_protein.gff.gz for bench/m5/campylo_all.tsv
  genomes10.txt     ten accessions of sparse.tsv; genera5.txt: its five largest genera (g__...)
Appends to SCRATCH/bench.tsv: test, item, rep, rust, wall_s, user_s, sys_s, maxrss_kB."""
import subprocess, random, sys, os, shutil
S = sys.argv[1]; phases = sys.argv[2:]
P = '/srv/projects/donovan/gtdb_compression'
BINS = {'1.91.0': f'{S}/gcz_1.91.0', '1.100.1': f'{S}/gcz_1.100.1'}
rnd = random.Random(20261222)
out = open(f'{S}/bench.tsv', 'a')
if out.tell() == 0:
    out.write('test\titem\trep\trust\twall_s\tuser_s\tsys_s\tmaxrss_kB\n')
def run(tc, args, test, item, rep, stdout=subprocess.DEVNULL):
    tf = f'{S}/bench.time'
    r = subprocess.run(['/usr/bin/time', '-f', '%e %U %S %M', '-o', tf, BINS[tc]] + args, stdout=stdout, stderr=subprocess.PIPE)
    if r.returncode != 0:
        print(f'FAILED {test} {item} {tc}: {r.stderr.decode()[-400:]}', flush=True); return
    e, u, s, m = open(tf).read().split()[-4:]
    out.write(f'{test}\t{item}\t{rep}\t{tc}\t{e}\t{u}\t{s}\t{m}\n'); out.flush()
def both(test, item, reps, args_of, pre=None):
    for rep in range(reps):
        for tc in rnd.sample(list(BINS), 2):
            if pre: pre(tc, rep)
            run(tc, args_of(tc, rep), test, item, rep)
    print(f'{test} {item} done', flush=True)
SP = f'{S}/sparse.tsv'; CA = f'{P}/bench/m5/campylo_all.tsv'
AS = f'{S}/out/sparse_1.91.0_0.gcz'; AC = f'{S}/out/campy_1.91.0_0.gcz'
if 'build' in phases:
    both('build_t16', 'sparse', 3, lambda tc, rep: ['build', '-q', '-t', '16', '--max-memory', '0', '-g', SP, '--order', f'{P}/bench/m5/r232_order.txt',
                                                   '-o', f'{S}/out/sparse_{tc}_{rep}.gcz', '-f'])
    both('build_t32', 'campy', 2, lambda tc, rep: ['build', '-q', '-t', '32', '--max-memory', '0', '-g', CA, '--order', f'{P}/bench/m5/campylo_order.txt',
                                                  '--representatives', f'{P}/data/gtdb_r232/gtdb_r232_reps.txt', '-o', f'{S}/out/campy_{tc}_{rep}.gcz', '-f'])
    both('order_t16', 'sparse', 2, lambda tc, rep: ['order', '-q', '-t', '16', '-g', SP, '-o', f'{S}/out/order_{tc}_{rep}.txt'])
if 'decode' in phases:
    both('all_t1', 'sparse', 5, lambda tc, rep: ['extract', '-q', '--all', '--null', '-t', '1', AS])
    both('all_t16', 'sparse', 5, lambda tc, rep: ['extract', '-q', '--all', '--null', '-t', '16', AS])
    both('all_t1', 'campy', 2, lambda tc, rep: ['extract', '-q', '--all', '--null', '-t', '1', AC])
    both('all_t16', 'campy', 4, lambda tc, rep: ['extract', '-q', '--all', '--null', '-t', '16', AC])
    both('verify_t16', 'sparse', 2, lambda tc, rep: ['verify', '-q', '-t', '16', AS])
    both('verify_t16', 'campy', 3, lambda tc, rep: ['verify', '-q', '-t', '16', AC])
    both('gzip6_tar_t16', 'g__Helicobacter', 2, lambda tc, rep: ['extract', '-q', '--taxon', 'g__Helicobacter', '--gzip', '6', '--tar', '-t', '16', AC])
    for g in open(f'{S}/genomes10.txt').read().split():
        both('genome_t4', g, 1, lambda tc, rep: ['extract', '-q', '--genome', g, '--null', '-t', '4', AS])
        both('list_genome', g, 1, lambda tc, rep: ['list', '--genome', g, AS])
    for g in open(f'{S}/genera5.txt').read().split():
        both('genus_t16', g, 1, lambda tc, rep: ['extract', '-q', '--taxon', g, '--null', '-t', '16', AS])
    both('list_long', 'campy', 3, lambda tc, rep: ['list', '--long', AC])
if 'genes' in phases:
    def fresh(tc, rep): shutil.copyfile(AC, f'{S}/out/genes_{tc}_{rep}.gcz')
    both('genes_add_t32', 'campy', 2, lambda tc, rep: ['genes', 'add', '-q', '-t', '32', f'{S}/out/genes_{tc}_{rep}.gcz', 'prodigal', f'{S}/campy_genes.tsv'], pre=fresh)
    AG = f'{S}/out/genes_1.91.0_0.gcz'
    both('genes_extract_t16', 'g__Helicobacter', 3, lambda tc, rep: ['extract', '-q', '--taxon', 'g__Helicobacter', '--files', 'gff,genes,proteins', '--null', '-t', '16', AG])
    both('verify_genes_t16', 'campy', 2, lambda tc, rep: ['verify', '-q', '-t', '16', AG])
if 'table' in phases:
    # without RS_ and GB_ before the accessions (scripts/gtdb_plain.sh data/gtdb_r232)
    M = [f'{P}/data/gtdb_r232/bac120_metadata_r232.plain.tsv.gz', f'{P}/data/gtdb_r232/ar53_metadata_r232.plain.tsv.gz']
    def fresh(tc, rep): shutil.copyfile(AC, f'{S}/out/table_{tc}_{rep}.gcz')
    both('table_add', 'campy', 2, lambda tc, rep: ['table', 'add', '-q', f'{S}/out/table_{tc}_{rep}.gcz', 'gtdb'] + M, pre=fresh)
    AT = f'{S}/out/table_1.91.0_0.gcz'
    Q = 'SELECT genus, count(*) AS n, avg(checkm2_completeness) AS c, max(genome_size) AS m FROM genomes GROUP BY genus ORDER BY n DESC, genus'
    both('sql_group', 'campy', 5, lambda tc, rep: ['sql', '-q', AT, Q])
    both('list_where', 'campy', 5, lambda tc, rep: ['list', '--where', "checkm2_completeness >= 95 AND ncbi_country LIKE 'Denmark%'", AT])
if 'extra' in phases:
    both('verify_t16', 'campy', 6, lambda tc, rep: ['verify', '-q', '-t', '16', AC])
    both('verify_t1', 'sparse', 3, lambda tc, rep: ['verify', '-q', '-t', '1', AS])
    both('order_t16', 'sparse', 8, lambda tc, rep: ['order', '-q', '-t', '16', '-g', SP, '-o', f'{S}/out/orderx_{tc}_{rep}.txt'])
    both('order_t16', 'campy', 3, lambda tc, rep: ['order', '-q', '-t', '16', '-g', CA, '-o', f'{S}/out/orderc_{tc}_{rep}.txt'])
if 'extra2' in phases:
    both('taxon_null_t1', 'g__Helicobacter', 3, lambda tc, rep: ['extract', '-q', '--taxon', 'g__Helicobacter', '--null', '-t', '1', AC])
    both('taxon_md5_null_t1', 'g__Helicobacter', 3, lambda tc, rep: ['extract', '-q', '--taxon', 'g__Helicobacter', '--verify', '--null', '-t', '1', AC])
    both('verify_t1', 'campy', 2, lambda tc, rep: ['verify', '-q', '-t', '1', AC])
print('all done', flush=True)
