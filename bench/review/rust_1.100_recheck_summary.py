import sys, collections, statistics as st
S = sys.argv[1]
d = collections.defaultdict(lambda: collections.defaultdict(list))
for l in list(open(f'{S}/bench.tsv'))[1:]:
    t, item, rep, tc, e, u, s, m = l.rstrip('\n').split('\t')
    d[(t, item)][tc].append((float(e), float(u) + float(s), int(m)))
agg = collections.defaultdict(lambda: collections.defaultdict(list))
for (t, item), v in d.items():
    key = (t, item) if t not in ('genome_t4', 'list_genome', 'genus_t16') else (t, 'sum of items')
    for tc, rows in v.items(): agg[key][tc].append(rows)
print('test\titem\tn\twall 1.91\twall 1.100\twall%\tcpu 1.91\tcpu 1.100\tcpu% (median)\tcpu range 1.91\tcpu range 1.100\trss 1.91 MB\trss 1.100 MB')
for key, v in agg.items():
    a, b = v['1.91.0'], v['1.100.1']
    if key[1] == 'sum of items':
        wa, wb = sum(r[0][0] for r in a), sum(r[0][0] for r in b); ca, cb = sum(r[0][1] for r in a), sum(r[0][1] for r in b)
        n = len(a); ra = rb = ''; ma = max(r[0][2] for r in a); mb = max(r[0][2] for r in b)
    else:
        a, b = a[0], b[0]; n = len(a)
        wa, wb = st.median(r[0] for r in a), st.median(r[0] for r in b); ca, cb = st.median(r[1] for r in a), st.median(r[1] for r in b)
        ra = f'{min(r[1] for r in a):.2f}-{max(r[1] for r in a):.2f}'; rb = f'{min(r[1] for r in b):.2f}-{max(r[1] for r in b):.2f}'
        ma = max(r[2] for r in a); mb = max(r[2] for r in b)
    pc = lambda x, y: f'{(y / x - 1) * 100:+.1f}%' if x > 0 else 'n/a'
    print(f'{key[0]}\t{key[1]}\t{n}\t{wa:.2f}\t{wb:.2f}\t{pc(wa, wb)}\t{ca:.2f}\t{cb:.2f}\t{pc(ca, cb)}\t{ra}\t{rb}\t{ma / 1024:.0f}\t{mb / 1024:.0f}')
