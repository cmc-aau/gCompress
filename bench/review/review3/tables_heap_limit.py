import gcompress as g
P='w/p.gcz'; q="SELECT count(*) AS n FROM (SELECT DISTINCT x FROM (WITH RECURSIVE c(x) AS (SELECT 1 UNION ALL SELECT x+1 FROM c WHERE x<3000000) SELECT x FROM c))"
def t(n,a):
    try: print(n,a.sql(q)['n'])
    except Exception as e: print(n,type(e).__name__,str(e)[:140])
a=g.Archive(P,max_memory=0); t('no limit',a)
b=g.Archive(P,max_memory=20_000_000); t('20 MB archive',b); b.close()
t('no-limit archive, after',a); t('new no-limit archive, after',g.Archive(P,max_memory=0)); t('new default archive',g.Archive(P)); t('new 1 TB', g.Archive(P,max_memory=2**40))
