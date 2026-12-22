from bench import *
for t in (1,8,16,32,64):
    for op,c in (('extract','extract P.gcz --list bulk.txt --null'),('verify+genes','verify VG.gcz')):
        if t==1: c=c.replace('bulk.txt','l200.txt') if op=='extract' else None
        if c:
            r=run(f'scale {op} t{t}','v08_now','{b} '+c+f' -t {t}'); print(f"{op} t{t}: {r['s']:.1f} s, cpu {r['user']+r['sys']:.0f}, {r['mb']/1024:.1f} GB, others {r['others']}")
