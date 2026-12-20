#!/usr/bin/python3.12
"""Plain gene GC (the gene's own bases) against the gc_cont Prodigal printed. Usage: gcdiff.py GENOME_DIR..."""
import gzip, os, sys, collections
sys.path.insert(0, "/srv/projects/donovan/gtdb_compression/bench/genes_coords"); import proto
C = collections.Counter()
for d in sys.argv[1:]:
    acc = os.path.basename(d.rstrip("/"))
    names, seqs = proto.read_fasta(os.path.join(d, "genome.fna.gz"))
    pv = [proto.prodigal_view(s) for s in seqs]
    for ln in gzip.open(os.path.join(d, f"{acc}_protein.gff.gz"), "rt"):
        if ln.startswith("#") or not ln.strip(): continue
        f = ln.split("\t"); s, e = int(f[3]), int(f[4])
        a = dict(kv.split("=", 1) for kv in f[8].rstrip(";\n").split(";"))
        nt = pv[int(a["ID"].split("_")[0]) - 1][s-1:e]
        g = round(sum(ch in "GC" for ch in nt) / len(nt) * 1000)
        diff = g - int(a["gc_cont"].replace(".", ""))
        C[f[6] + "genes"] += 1; C[f[6] + "same"] += diff == 0
        C["absdiff_%s" % (min(abs(diff), 5) if abs(diff) < 5 else "5+")] += 1
for k, v in sorted(C.items()): print(k, v, sep="\t")
