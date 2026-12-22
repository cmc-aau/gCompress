import sys,os,subprocess,time,json,resource,shlex
S=os.environ['S']+'/v'; os.chdir(S); HZ=os.sysconf('SC_CLK_TCK')
def cpu():
    f=[int(x) for x in open('/proc/stat').readline().split()[1:]]; return (f[0]+f[1]+f[2]+f[5]+f[6])/HZ
def run(op,v,cmd,setup=None,ok=(0,)):
    if setup: subprocess.run(setup.format(v=v,b=f'bin/{v}'),shell=True,check=True,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
    c=cmd.format(v=v,b=f'bin/{v}'); a=cpu(); t=time.time(); tm=f'tm.{os.getpid()}'
    p=subprocess.run(['/usr/bin/time','-o',tm,'-f','%e %U %S %M','bash','-c',c],stdout=subprocess.DEVNULL,stderr=open(f'err.{os.getpid()}','w'))
    el=time.time()-t; b=cpu(); w,u,s,m=[float(x) for x in open(tm).read().split('\n')[-2].split()]
    r=dict(op=op,v=v,s=round(el,3),user=u,sys=s,mb=round(m/1024),others=round(max(0,(b-a-u-s)/el),1),rc=p.returncode)
    if p.returncode not in ok: r['err']=open(f'err.{os.getpid()}').read()[-300:]
    open('res.jsonl','a').write(json.dumps(r)+'\n'); return r
def go(ops,reps):
    for k in range(reps):
        for o in ops:
            vs=o['vs'][k%len(o['vs']):]+o['vs'][:k%len(o['vs'])]
            for v in vs: run(o['op'],v,o['cmd'],o.get('setup'))
V=['v01_first','v02_format','v03_genes','v04_prerev2','v05_rev2','v06_preE17','v07_E17','v08_now']
def show(names):
    import collections,statistics
    d=collections.defaultdict(list)
    for l in open('res.jsonl'): r=json.loads(l); d[r['op'],r['v']].append(r)
    for op in names:
        print(op)
        for v in V:
            r=d.get((op,v))
            if r:
                b=min(r,key=lambda x:x['s']); print(f"  {v:12s} min {b['s']:8.2f}  med {statistics.median(x['s'] for x in r):8.2f} s  cpu {b['user']+b['sys']:8.1f}  {max(x['mb'] for x in r)/1024:6.2f} GB  others {max(x['others'] for x in r):4.1f}  n{len(r)} {'FAILED '+r[-1].get('err','')[-160:] if any(x['rc'] for x in r) else ''}")
