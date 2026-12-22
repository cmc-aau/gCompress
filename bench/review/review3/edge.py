import subprocess,os,random,shutil,sys
D=os.path.dirname(os.path.abspath(__file__)); B=D+'/../base.bin'; T=D+'/t'
random.seed(3); os.makedirs(T,exist_ok=True)
def run(*a):
    p=subprocess.run([B,'-t','4',*a],stdout=-1,stderr=-1); return p.returncode,p.stdout,p.stderr.decode(errors='replace')
comp=str.maketrans('ACGT','TGCA')
rc=lambda s:s.translate(comp)[::-1]
cod=[a+b+c for a in 'ACGT' for b in 'ACGT' for c in 'ACGT' if a+b+c not in('TAA','TAG','TGA','ATG','GTG','TTG')]
def orf(n): return 'ATG'+''.join(random.choice(cod) for _ in range(n))+'TAA'
o1,o2,o3=orf(30),orf(40),orf(20)
# c1: circular gene split across origin, forward gene o1, reverse gene o2
split=orf(30); k=45
c1=split[k:]+'CCTTAACCA'+o1+'GGCTAACTAACC'+rc(o2)+'TTAACTAACC'+split[:k]
c2='CC'+o3+'TAACC'
L1,L2=len(c1),len(c2)
p1=c1.index(o1)+1; p2=c1.index(rc(o2))+1
genome=f">c1 first contig\n{c1}\n>c2 second\n{c2}\n"
def feat(c,t,s,e,st,ph,a,src='X',sc='.'): return f"{c}\t{src}\t{t}\t{s}\t{e}\t{sc}\t{st}\t{ph}\t{a}"
G1=feat('c1','CDS',p1,p1+len(o1)-1,'+','0','ID=g1;locus_tag=T_1;product=a b;transl_table=11')
G2=feat('c1','CDS',p2,p2+len(o2)-1,'-','0','ID=g2;locus_tag=T_2;product=c%2C d;transl_table=11')
G3=feat('c2','CDS',3,2+len(o3),'+','0','ID=g3;locus_tag=T_3;product=e;transl_table=11')
base='\n'.join(['##gff-version 3',G1,G2,G3,''])
def build(name,g):
    p=f'{T}/{name}.fna'; open(p,'wb').write(g if isinstance(g,bytes) else g.encode())
    open(f'{T}/{name}.tsv','w').write(f'GCA_000000001.1\t{p}\td__B;p__P;c__C;o__O;f__F;g__G;s__G s\n')
    r=run('build','-g',f'{T}/{name}.tsv','-o',f'{T}/{name}.gcz','--force')
    assert r[0]==0,r[2]
def last(err):
    l=[x for x in err.splitlines() if 'WARN' in x or 'ERROR' in x or 'refused' in x or 'does' in x]
    return ' | '.join(x.split('] ',1)[-1][:230] for x in l[-3:])
def case(name,gff,genome='g',prof='gff',fna=None,faa=None,table='',show=False,scores=False):
    a=f'{T}/x.gcz'; shutil.copy(f'{T}/{genome}.gcz',a)
    b=lambda x:x if isinstance(x,bytes) else x.encode()
    open(f'{T}/x.gff','wb').write(b(gff)); row=['GCA_000000001.1',f'{T}/x.gff',str(table),'','']
    for i,(x,e) in enumerate([(fna,'ffn'),(faa,'faa')]):
        if x is not None: open(f'{T}/x.{e}','wb').write(b(x)); row[3+i]=f'{T}/x.{e}'
    open(f'{T}/genes.tsv','w').write('\t'.join(row)+'\n')
    r=run('genes','add',a,'s',f'{T}/genes.tsv','--profile',prof,*(['--gene-scores'] if scores else []))
    if r[0]: print(f'{name:34s} REFUSED {last(r[2])[:330]}'); return
    v=run('verify',a)[0]
    out={}
    for kk in('gff','genes','proteins'): out[kk]=run('extract',a,'--all','--files',kk,'-c')[1]
    st=['gff '+('same' if out['gff']==b(gff) else 'DIFFERS')]
    if fna is not None: st.append('fna '+('same' if out['genes']==b(fna) else 'DIFFERS'))
    if faa is not None: st.append('faa '+('same' if out['proteins']==b(faa) else 'DIFFERS'))
    ng=[x for x in r[2].splitlines() if 'Stored' in x][0].split('Stored ')[1].split(' of')[0]
    print(f'{name:34s} ok verify={v} {st} {ng} warn={last(r[2])[:200]}')
    if show: print(out['genes'].decode(),out['proteins'].decode())
    return out
if __name__=='__main__':
    build('g',genome)
    o=case('base',base,show=True)
    case('crlf',base.replace('\n','\r\n'))
    case('crlf attrs end ;',base.replace('\n',';\r\n').replace('version 3;','version 3'))
    case('no final newline',base[:-1])
    case('blank lines at end',base+'\n\n')
    case('only newline','\n')
    case('empty','')
    case('comments only','##gff-version 3\n')
    case('8 columns',base.replace('\t.\t+\t0\t','\t.\t+\t'))
    case('10 columns (trailing tab)',base.replace('table=11','table=11\t'))
    case('spaces not tabs',base.replace('\t',' '))
    case('leading zero',base.replace(f'\t{p1}\t',f'\t0{p1}\t'))
    case('plus sign',base.replace(f'\t{p1}\t',f'\t+{p1}\t'))
    case('dup ID diff genes',base.replace('ID=g2','ID=g1'))
    case('dup ID diff genes same strand c1',base.replace(G2+'\n','').replace('ID=g1',"ID=g1")+'\n')
    # same ID on two complete genes on the same strand
    oo=case('dup ID same strand',base.replace(G2,feat('c1','CDS',p1,p1+len(o1)-1,'+','0','ID=g1;locus_tag=T_9;transl_table=11')),show=True)
    # two-line CDS across the origin
    a1=feat('c1','CDS',L1-k+1,L1,'+','0','ID=o;locus_tag=T_4;transl_table=11'); a2=feat('c1','CDS',1,len(split)-k,'+','0','ID=o;locus_tag=T_4;transl_table=11')
    oo=case('origin two lines',base+a1+'\n'+a2+'\n',show=True)
    oo=case('origin one line',base+feat('c1','CDS',L1-k+1,L1+len(split)-k,'+','0','ID=o;locus_tag=T_4;transl_table=11')+'\n',show=True)
    print('expected origin gene',split)
    case('non utf8',base.encode().replace(b'a b',b'a \xe9'))
    case('utf8',base.replace('a b','a é'))
    case('long attr 3MB',base.replace('a b','x'*3000000))
    case('ctrl char',base.replace('a b','a\x01b'))
    case('escape lower %2c',base.replace('%2C','%2c'))
    case('dup key',base.replace('product=a b','product=a b;product=zz;locus_tag=QQ'))
    case('attr with = in value',base.replace('a b','a=b=c'))
    case('empty attr col',base+feat('c1','gene',1,5,'+','.','')+'\n')
    case('start>end gene',base+feat('c1','gene',50,5,'+','.','ID=z')+'\n')
    case('end 0',base+feat('c1','gene',50,0,'+','.','ID=z')+'\n')
    case('big score',base+feat('c1','gene',1,5,'+','.','ID=z',sc='1e-400')+'\n')
    case('contig order',"\n".join(['##gff-version 3',G3,G2,G1,'']))
    case('seq-region bad',base.replace('version 3','version 3\n##sequence-region c1 2 9'))
    case('FASTA',base+'##FASTA\n'+genome)
    case('FASTA names',base+'##FASTA\n'+genome.replace(' first contig','').replace(' second',''))
    case('FASTA lower',base+'##FASTA\n'+genome.lower())
    case('FASTA no newline',base+'##FASTA\n'+genome[:-1])
    case('FASTA empty',base+'##FASTA\n')
    case('FASTA crlf',(base+'##FASTA\n'+genome).replace('\n','\r\n'))
    f,p=o['genes'],o['proteins']
    case('fasta same',base,fna=f,faa=p)
    case('fasta crlf',base,fna=f.replace(b'\n',b'\r\n'),faa=p)
    case('fasta no newline',base,fna=f[:-1],faa=p)
    case('fasta lower',base,fna=f,faa=p.lower())
    case('fasta garbage',base,fna=f,faa=p.replace(b'A',b'W'))
    case('fasta one-line',base,fna=b''.join((b'\n' if x[:1]==b'>' and i else b'')+x+(b'\n' if x[:1]==b'>' else b'') for i,x in enumerate(f.split(b'\n')))+b'\n',faa=p)
    case('fasta missing rec',base,fna=f,faa=p[:p.rfind(b'>')])
    build('low',genome.lower().replace('>c1 first contig','>c1 first contig'))
    case('lowercase genome',base,'low')
    build('crlfg',genome.replace('\n','\r\n'))
    case('crlf genome',base,'crlfg')
    build('dupc',genome+f'>c1 again\n{c2}\n'); case('dup contig names',base,'dupc')
