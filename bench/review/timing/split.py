from bench import *
for m in (2000,400,250,120):
    r=run(f'append max {m}M','p1','{b} append w.gcz -g in/all.tsv -t 32 --min-pack-bases %d --max-pack-bases %d'%(min(200,m)*10**6,m*10**6),setup='cp half.v08_now.gcz w.gcz')
    n=os.path.getsize('w.gcz'); e=run(f'read max {m}M','v08_now','{b} extract w.gcz --all --null -t 32')
    print(f"max {m} Mbp: append {r['s']:.1f} s, cpu {r['user']+r['sys']:.0f}, {r['mb']/1024:.1f} GB, archive {n} bytes; extract all {e['s']:.1f} s, cpu {e['user']+e['sys']:.0f}; others {r['others']}", r.get('err',''))
