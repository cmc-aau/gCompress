import os, sys, lzma
def rv(path):
    b = open(path, "rb").read(); out = []; i = 0
    while i < len(b):
        u = 0; sh = 0
        while True:
            x = b[i]; i += 1; u |= (x & 0x7F) << sh; sh += 7
            if x < 0x80: break
        out.append(u >> 1 if not u & 1 else -((u + 1) >> 1))
    return out
d = sys.argv[1]
cod = rv(f"{d}/codons"); cs = rv(f"{d}/cscore"); ng = rv(f"{d}/g_ngenes")
sp = open(f"{d}/strand_partial", "rb").read()
def vb(vals):
    b = bytearray()
    for x in vals:
        u = (x << 1) if x >= 0 else ((-x) << 1) - 1
        while u >= 0x80: b.append((u & 0x7F) | 0x80); u >>= 7
        b.append(u)
    return lzma.compress(bytes(b), preset=9 | lzma.PRESET_EXTREME)
base = len(vb(cs))
res = []; i = 0
for n in ng:
    c = cod[i:i+n]; s = cs[i:i+n]
    # per-genome slope through the origin, complete genes only, fixed point 1/1000 cent per codon
    num = sum(a*b for a, b, p in zip(c, s, sp[i:i+n]) if p >> 1 == 0); den = sum(a*a for a, p in zip(c, sp[i:i+n]) if p >> 1 == 0) or 1
    beta = round(num / den * 1000)
    res.extend(x - (beta * y) // 1000 for x, y in zip(s, c))
    i += n
print("cscore xz", base, "residual vs length xz", len(vb(res)), "genes", len(cs))
