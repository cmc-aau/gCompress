# Header-stream transforms of REVIEW 3.2, measured per pack on every tenth pack of R232 (DESIGN.md 20.1).
# Input: `gcompress list --contigs --no-header --list ACCESSIONS r232.gcz > hdr_contigs.tsv` in the directory given
# as the first argument; needs bench/m5/r232_list.tsv, zstd and xz.
"""Header-stream transforms, per pack: size with zstd -19 (and xz -9e) against the stream as stored."""
import sys, re, subprocess, collections, time
from multiprocessing import Pool
S = sys.argv[1]
pack_of = {}
for l in open('/srv/projects/donovan/gtdb_compression/bench/m5/r232_list.tsv'):
    f = l.split('\t', 2); pack_of[f[0]] = int(f[1])
packs = collections.defaultdict(list)
for l in open(S + '/hdr_contigs.tsv', encoding='latin-1'):
    acc, contig, _ln, desc = l.rstrip('\n').split('\t', 3)
    packs[pack_of[acc]].append((contig, desc))

def z(b, prog):
    if not b: return 0, 0.0
    cmd = {'zstd': ['zstd', '-19', '-q', '-c'], 'xz': ['xz', '-9e', '-c']}[prog]
    c = subprocess.run(cmd, input=b, capture_output=True, check=True).stdout
    t = time.perf_counter()
    for _ in range(3):
        subprocess.run(['zstd' if prog == 'zstd' else 'xz', '-d', '-c'], input=c, capture_output=True, check=True)
    return len(c) + 4, (time.perf_counter() - t) / 3

def varint(n, out):
    while n >= 128: out.append(n & 127 | 128); n >>= 7
    out.append(n)

TOK = re.compile(rb'\d+|[A-Za-z]+|[^A-Za-z\d]+')
def tokens(line):
    return TOK.findall(line)
def isnum(t):
    return t[:1].isdigit() and (t[:1] != b'0' or len(t) == 1)

def t1(hs):
    # accession (first word) as shared-prefix length + rest, against the previous one; descriptions apart
    acc = bytearray(); desc = bytearray(); prev = b''
    for c, d in hs:
        c = c.encode('latin-1'); k = 0
        while k < min(len(c), len(prev), 255) and c[k] == prev[k]: k += 1
        acc.append(k); acc += c[k:] + b'\n'; prev = c
        desc += d.encode('latin-1') + b'\n'
    return [bytes(acc), bytes(desc)]

def t2(hs):
    ops = bytearray(); dl = bytearray(); lit = bytearray(); full = bytearray(); prev = None
    for c, d in hs:
        line = (c + (' ' + d if d else '')).encode('latin-1')
        tk = tokens(line)
        if prev is not None and len(tk) == len(prev):
            for a, b in zip(tk, prev):
                if a == b: ops.append(0)
                elif isnum(a) and isnum(b) and 0 < int(a) - int(b) < 1 << 20:
                    ops.append(1); varint(int(a) - int(b), dl)
                else:
                    ops.append(2); lit += a + b'\0'
        else:
            ops.append(3); full += line + b'\n'
        prev = tk
    return [bytes(ops), bytes(dl), bytes(lit), bytes(full)]

def one(p):
    hs = packs[p]
    raw = b''.join((c + (' ' + d if d else '')).encode('latin-1') + b'\n' for c, d in hs)
    r = {'raw': len(raw), 'n': len(hs)}
    for prog in ('zstd', 'xz'):
        r['base_' + prog] = z(raw, prog)
        for name, f in (('t1', t1), ('t2', t2)):
            ss = [z(s, prog) for s in f(hs)]
            r[name + '_' + prog] = (sum(x[0] for x in ss), sum(x[1] for x in ss))
    return p, r

if __name__ == '__main__':
    with Pool(16) as pool:
        res = dict(pool.map(one, sorted(packs), chunksize=4))
    tot = collections.Counter(); tt = collections.Counter()
    for p, r in res.items():
        tot['raw'] += r['raw']; tot['n'] += r['n']
        for k, v in r.items():
            if isinstance(v, tuple): tot[k] += v[0]; tt[k] += v[1]
    print('packs', len(res), 'headers', tot['n'], 'raw bytes', tot['raw'])
    b = tot['base_zstd']
    for k in ('base_zstd', 't1_zstd', 't2_zstd', 'base_xz', 't1_xz', 't2_xz'):
        print(f'{k:10s} {tot[k]:>12,d} bytes  {100*(tot[k]/b-1):+6.1f}% vs zstd-19 as stored   decode (process incl.) {tt[k]:7.1f} s')
    with open(S + '/hdr_tx_perpack.tsv', 'w') as o:
        ks = ['base_zstd', 't1_zstd', 't2_zstd', 'base_xz', 't1_xz', 't2_xz']
        o.write('pack\tn\traw\t' + '\t'.join(ks) + '\n')
        for p in sorted(res):
            o.write(f"{p}\t{res[p]['n']}\t{res[p]['raw']}\t" + '\t'.join(str(res[p][k][0]) for k in ks) + '\n')
