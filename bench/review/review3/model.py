#!/usr/bin/env python3
"""Random sequences of in-place changes against a model, with kills. usage: model.py BIN INPUTS WORKDIR SEED SECONDS"""
import sys,os,random,subprocess,hashlib,time,copy,signal,resource,shutil,tarfile,io
BIN,IN,WD,SEED,SECS=sys.argv[1],sys.argv[2],sys.argv[3],int(sys.argv[4]),float(sys.argv[5])
rnd=random.Random(SEED); os.makedirs(WD,exist_ok=True); os.chdir(WD)
A='a.gcz'
NV=96; NACC=32   # accession k has contents k, k+32, k+64
TAX=['d__B;p__P;c__C;o__O;f__F;g__G%d;s__G%d %s'%(g,g,s) for g in (1,2) for s in 'abc']
F=open; fna=lambda v:'%s/m%d.fna'%(IN,v); gff=lambda v,k:'%s/m%d.%d.gff'%(IN,v,k)
md5=lambda b:hashlib.md5(b).hexdigest()
MD={v:md5(F(fna(v),'rb').read()) for v in range(NV)}
def run(args,**kw): return subprocess.run([BIN,'-q','-t','3']+args,stdout=subprocess.PIPE,stderr=subprocess.PIPE,**kw)
def strip(g):  # without scores
    out=[]
    for l in g.split('\n'):
        f=l.split('\t')
        if len(f)==9: f[5]='0'; f[8]=f[8].split('conf=')[0]
        out.append('\t'.join(f))
    return '\n'.join(out)
GM={(v,k):md5(strip(F(gff(v,k)).read()).encode()) for v in range(NV) for k in (0,1)}
def fresh(): return {'g':{},'bank':{},'t':{},'sets':set(),'meta':{}}
# g: acc -> (content, taxon); bank: (acc,content) -> {set: variant}; t: name -> {acc: value}
def view(m):
    genes={}
    for a,(v,_) in m['g'].items():
        for s,k in m['bank'][(a,v)].items(): genes[(s,a)]=GM[(v,k)]
    return ({a:(MD[v],t) for a,(v,t) in m['g'].items()},{n:{a:x for a,x in t.items() if a in m['g']} for n,t in m['t'].items()},genes)
def observe(sets,tabs):
    r=run(['list',A,'--all','--columns','accession,md5,taxonomy','--no-header'])
    if r.returncode: return ('ERR list',r.stderr.decode())
    g={}
    for l in r.stdout.decode().splitlines(): a,m,t=l.split('\t'); g[a]=(m,t)
    ts={}
    sch=run(['table','schema',A]).stdout.decode()
    for n in tabs:
        r=run(['table','export',A,n])
        if r.returncode:
            if b'no table' in r.stderr or b'holds no tables' in r.stderr: continue
            return ('ERR table',r.stderr.decode())
        ts[n]=dict(l.split('\t') for l in r.stdout.decode().splitlines()[1:])
    genes={}
    for s in sets:
        r=run(['extract',A,'--all','--tar','--files','gff','--set',s])
        if r.returncode:
            e=r.stderr.decode()
            if 'no gene set' in e or 'holds no genes' in e: continue
            return ('ERR genes',e)
        for x in tarfile.open(fileobj=io.BytesIO(r.stdout)) if r.stdout else []:
            pass
        if r.stdout:
            tf=tarfile.open(fileobj=io.BytesIO(r.stdout))
            for x in tf.getmembers():
                b=tf.extractfile(x).read().decode(); n=x.name.split('_')[0].replace('.gff','')
                genes[(s,n)]=md5(strip(b).encode())
    return (g,ts,genes)
def wr(n,lines): F(n,'w').write(''.join(l+'\n' for l in lines)); return n
def op(m):
    """returns (args, [possible models after, last = complete], ok_expected)"""
    m0=copy.deepcopy(m); x=rnd.random(); have=sorted(m['g'])
    if x<0.55 or not have:
        rows={}
        for k in rnd.sample(range(NACC),rnd.randint(1,10)):
            a='M%d'%k; rows[a]=(k+32*rnd.randrange(3),rnd.choice(TAX))
        keep=[a for a in have if rnd.random()<0.7]
        for a in keep:
            if a not in rows and rnd.random()<.5: rows[a]=(m['g'][a][0],rnd.choice([m['g'][a][1],rnd.choice(TAX)]))
        items=list(rows.items()); rnd.shuffle(items)
        args=['append',A,'-g',wr('g.tsv',['%s\t%s\t%s'%(a,fna(v),t) for a,(v,t) in items])]
        rem=set()
        if rnd.random()<.3 : args.append('--prune'); rem|=set(a for a in have if a not in rows)
        if rnd.random()<.3 :
            r=[a for a in ['M%d'%k for k in range(NACC)] if rnd.random()<.15]
            if r: args+=['--remove',wr('rm.txt',r)]; rem|=set(r)
        if rnd.random()<.3: args.append('--verify')
        if rnd.random()<.3: args+=['--min-pack-bases','1','--max-pack-bases',str(rnd.choice([20000,60000]))]
        if rnd.random()<.2: args.append('--no-reference')
        if rnd.random()<.2: args+=['--order',wr('ord.txt',rnd.sample(['M%d'%k for k in range(NACC)],20))]
        for a in list(m['g']):
            if a in rem: del m['g'][a]
        restored=set()
        for a,(v,t) in items:
            if a in rem: continue
            if a in m['g']: m['g'][a]=(m['g'][a][0],t)
            else:
                if (a,v) in m['bank']: restored.add(a)
                m['bank'].setdefault((a,v),{}); m['g'][a]=(v,t)
        if rnd.random()<.25 and m['g']:
            n=rnd.choice(['t1','t2']); tr={a:str(rnd.randrange(1000)) for a in m['g'] if rnd.random()<.8}
            if tr: args+=['--table','%s=%s'%(n,wr('t.tsv',['accession\tx']+['%s\t%s'%i for i in tr.items()]))]; m['t'][n]=tr
        mids=[copy.deepcopy(m)]
        if rnd.random()<.4:
            s=rnd.choice(['p','q']); gr=[a for a in m['g'] if s not in m['bank'][(a,m['g'][a][0])] and rnd.random()<.6]
            if gr:
                lines=[]
                for a in gr:
                    k=rnd.randrange(2); v=m['g'][a][0]; m['bank'][(a,v)][s]=k; lines.append('%s\t%s'%(a,gff(v,k)))
                m['sets'].add(s); args+=['--genes','%s=%s'%(s,wr('genes.tsv',lines))]; mids.append(copy.deepcopy(m))
        return args,[m0]+mids
    if x<0.67:
        n=rnd.choice(['t1','t2']); tr={a:str(rnd.randrange(1000)) for a in have if rnd.random()<.8}
        if tr:
            f=wr('t.tsv',['accession\tx']+['%s\t%s'%i for i in tr.items()]); m['t'][n]=tr
            return ['table','add',A,n,f,'--replace'],[m0,m]
    if x<0.72 and m['t']:
        n=rnd.choice(sorted(m['t'])); del m['t'][n]; return ['table','drop',A,n],[m0,m]
    if x<0.84:
        s=rnd.choice(['p','q']); gr=[a for a in have if rnd.random()<.5]
        if gr:
            lines=[]
            for a in gr: k=rnd.randrange(2); v=m['g'][a][0]; m['bank'][(a,v)][s]=k; lines.append('%s\t%s'%(a,gff(v,k)))
            m['sets'].add(s); return ['genes','add',A,s,wr('genes.tsv',lines),'--replace'],[m0,m]
    if x<0.90:
        for s in ('p','q'):
            w=[a for a in have if s in m['bank'][(a,m['g'][a][0])]]
            if w and rnd.random()<.7:
                if rnd.random()<.3:
                    for b in m['bank'].values(): b.pop(s,None)
                    return ['genes','drop',A,s],[m0,m]
                w=[a for a in w if rnd.random()<.4]
                if w:
                    for a in w: m['bank'][(a,m['g'][a][0])].pop(s)
                    return ['genes','drop',A,s,'--list',wr('gl.txt',w)],[m0,m]
    if x<0.95:
        sel=[a for a in have if rnd.random()<.6] or have[:1]
        m['g']={a:m['g'][a] for a in sel}
        args=['subset',A,'--list',wr('sel.txt',sel),'-o','b.gcz','--force']
    else: args=['compact',A,'-o','b.gcz','--force']
    m['bank']={(a,v):m['bank'][(a,v)] for a,(v,_) in m['g'].items()}
    m['t']={n:{a:x for a,x in t.items() if a in m['g']} for n,t in m['t'].items()}
    return args,[m0,m]
def fail(msg):
    print('SEED',SEED,'STEP',step,'FAIL',msg); print('\n'.join(log[-12:])); shutil.copy(A,'fail.gcz'); sys.exit(1)
log=[];step=0;kills=0;tails=0;mid=0;done=0
m=fresh(); g0=['M%d'%k for k in range(4)]
for k,a in enumerate(g0): m['g'][a]=(k,TAX[0]); m['bank'][(a,k)]={}
for f in ('b.gcz','b.gcz.tmp',A+'.appending'):
    if os.path.exists(f): os.remove(f)
r=run(['build','-g',wr('g.tsv',['%s\t%s\t%s'%(a,fna(v),t) for a,(v,t) in m['g'].items()]),'-o',A,'--force'])
if r.returncode: print(r.stderr.decode()); sys.exit(1)
dur=0.06; t0=time.time()
while time.time()-t0<SECS:
    step+=1; args,models=op(copy.deepcopy(m)); mode=rnd.choices(['run','kill','term','fsize'],[5,4,1,2])[0]
    size=os.path.getsize(A); pre=None
    if mode=='fsize':
        lim=size+rnd.choice([0,1,100,rnd.randrange(1,60000)])
        if args[0] in('subset','compact'): lim=rnd.randrange(0,size)
        # Python ignores SIGXFSZ and children inherit that: a write past the limit gives EFBIG
        pre=lambda: resource.setrlimit(resource.RLIMIT_FSIZE,(lim,lim))
    log.append('%d %s size=%d %s'%(step,mode,size,' '.join(args))[:400])
    st=time.time()
    p=subprocess.Popen([BIN,'-q','-t','3']+args,stdout=subprocess.DEVNULL,stderr=F("err.txt","wb"),preexec_fn=pre,restore_signals=False)
    if mode in('kill','term'):
        time.sleep(rnd.uniform(0,1.1*dur)); p.send_signal(signal.SIGKILL if mode=='kill' else signal.SIGTERM); kills+=1
    elif rnd.random()<.3:
        rr=run(['list',A,'--all','--columns','accession,md5,taxonomy','--no-header'])
        g=dict((l.split('\t')[0],tuple(l.split('\t')[1:])) for l in rr.stdout.decode().splitlines())
        if rr.returncode or not any(g==view(x)[0] for x in models): fail('reader during the change: %s'%rr.stderr.decode())
    rc=p.wait(); err=F('err.txt').read()
    if mode=='run' or rc==0: dur=.8*dur+.2*(time.time()-st)
    if mode=='run' and rc: fail('unexpected failure %d %s'%(rc,err))
    if args[0] in('subset','compact'):
        if rc==0: os.replace('b.gcz',A)
        elif mode in('fsize',) and os.path.exists('b.gcz.tmp'): fail('tmp left after an error')
        models=[models[-1]] if rc==0 else [models[0]]
        if os.path.exists(A+'.appending') and rc==0: os.remove(A+'.appending')
    elif rc==0: models=[models[-1]]
    if os.path.getsize(A)>size and rc and mode!='fsize': tails+=1
    o=observe(['p','q'],['t1','t2'])
    vs=[view(x) for x in models]
    hit=[i for i,v in enumerate(vs) if v[0]==o[0] and v[1]==o[1] and v[2]==o[2]]
    if not hit:
        d=''
        if not isinstance(o[0],str):
            for i,v in enumerate(vs):
                for j in range(3): d+='model %d part %d: %s\n'%(i,j,[(k,v[j].get(k),o[j].get(k)) for k in set(v[j])|set(o[j]) if v[j].get(k)!=o[j].get(k)][:4])
        fail('state matches no model rc=%s err=%s\n%s%s'%(rc,err[:500],d,o if isinstance(o[0],str) else ''))
    if rc and hit[0]>0: mid+=1
    m=models[hit[0]]; done+=1
    if rnd.random()<.3:
        r=run(['verify',A]); 
        if r.returncode: fail('verify: '+r.stderr.decode())
    if rnd.random()<.2:
        r=run(['repair',A]); 
        if r.returncode: fail('repair: '+r.stderr.decode())
        if os.path.exists(A+'.appending'): fail('mark left by repair')
r=run(['verify',A])
if r.returncode: fail('verify: '+r.stderr.decode())
print('seed',SEED,'ok: steps',done,'kills',kills,'left a tail',tails,'committed though stopped',mid,'size',os.path.getsize(A),'genomes',len(m['g']))
