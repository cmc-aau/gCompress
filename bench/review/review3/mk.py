import sys,os,re
src,out=sys.argv[1:]
os.makedirs(out,exist_ok=True)
n=0
for f in sorted(os.listdir(src)):
    if not f.endswith('_protein.gff'): continue
    a=f[:-12]
    seqs={}
    for r in open(src+'/'+a+'.fna').read().split('>')[1:]:
        seqs[r.split(None,1)[0]]='>'+r
    head='##gff-version  3\n'; blocks=[]
    for l in open(src+'/'+f):
        if l.startswith('##gff'): continue
        if l.startswith('# Sequence Data'): blocks.append([l])
        elif l.strip(): blocks[-1].append(l)
    good=[b for b in blocks if len(b)>5 and 4000<int(re.search('seqlen=(\d+)',b[0]).group(1))<30000]
    k=0
    while len(good)>=2 and k<2:
        g=good[:2]; good=good[2:]; k+=1
        fa='';gf=head;gf1=head
        for i,b in enumerate(g,1):
            c=b[2].split('\t')[0]; fa+=seqs[c]
            b=[re.sub('seqnum=\d+','seqnum=%d'%i,b[0]),b[1]]+[re.sub('ID=\d+_','ID=%d_'%i,x) for x in b[2:]]
            b=b[:2]+['\t'.join(l.split('\t')[:5]+['50.0']+l.split('\t')[6:]).rstrip('\n')+'conf=99.99;score=50.00;cscore=40.00;sscore=10.00;rscore=1.00;uscore=1.00;tscore=1.00;\n' for l in b[2:]]
            gf+=''.join(b); gf1+=''.join(b[:-1])
        open('%s/m%d.fna'%(out,n),'w').write(fa); open('%s/m%d.0.gff'%(out,n),'w').write(gf); open('%s/m%d.1.gff'%(out,n),'w').write(gf1); n+=1
print(n)
