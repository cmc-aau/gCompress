from bench import *
for v in V: subprocess.run(f'bin/{v} build -g in/half.tsv -o half.{v}.gcz -t 32 -f',shell=True,check=True,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
G=V[2:]
go([dict(op='build 1,500 genomes',vs=V,cmd='{b} build -g in/all.tsv -o own.{v}.gcz -f -t 32'),
    dict(op='append 750 to 750',vs=V,setup='cp half.{v}.gcz x.gcz',cmd='{b} append x.gcz -g in/all.tsv -t 32'),
    dict(op='genes add prodigal 1,500',vs=G,setup='cp own.{v}.gcz x.gcz',cmd='{b} genes add x.gcz prodigal in/genes.tsv -t 32'),
    dict(op='genes add ncbi 119',vs=V[3:],setup='cp own.{v}.gcz x.gcz',cmd='{b} genes add x.gcz n in/ncbi.tsv --profile ncbi -t 32')],3)
go([dict(op='table add R232 metadata',vs=G,setup='cp --sparse=always P.gcz x.gcz',cmd='{b} table add x.gcz metadata in/bac120_metadata_r232.plain.tsv.gz in/ar53_metadata_r232.plain.tsv.gz -t 32')],2)  # scripts/gtdb_plain.sh
os.remove('x.gcz')
show(['build 1,500 genomes','append 750 to 750','genes add prodigal 1,500','genes add ncbi 119','table add R232 metadata'])
