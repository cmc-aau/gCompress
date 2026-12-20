#!/usr/bin/python3.12
"""Encode Prodigal GFF into typed columns, decode back to GFF + gene FASTA + protein FASTA, check byte equality,
and write the columns (one file per column, all genomes in sorted order) for the size estimate.

Usage: proto2.py DATA_DIR OUT_DIR [N]
"""
import gzip, os, re, sys, collections, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from proto import read_fasta, prodigal_view, translate, wrap, COMP

KEYS = ("ID", "partial", "start_type", "rbs_motif", "rbs_spacer", "gc_cont", "conf", "score", "cscore", "sscore",
        "rscore", "uscore", "tscore")
SCORE_KEYS = ("conf", "score", "cscore", "sscore", "rscore", "uscore", "tscore")


def gcn(x):
    return sum(ch in "GC" for ch in x)


def prodigal_gc(seq, s, e, strand):
    """GC of a gene as Prodigal's calc_orf_gc counts it (reverse strand: stop codon, then codons shifted by 2)."""
    n = e - s + 1
    g = gcn(seq[s - 1:e]) if strand == "+" else gcn(seq[s - 1:s + 2]) + gcn(seq[s + 4:e + 2])
    return g / n


def fmt2(c, negzero):
    if c == 0 and negzero:
        return "-0.00"
    return f"{c / 100:.2f}"


class Cols:
    def __init__(self):
        self.c = collections.defaultdict(list)

    def put(self, name, v):
        self.c[name].append(v)


def encode(acc, names, pv, gff, cols, stats):
    lines = gff.split("\n")
    assert lines[-1] == "", "GFF must end with a newline"
    lines = lines[:-1]
    head = lines[0]
    cols.put("g_version_line", head)
    i = 1
    contig_seen = []
    models = []
    hdr_mode = None
    genes = []
    while i < len(lines):
        ln = lines[i]
        m = re.match(r'# Sequence Data: seqnum=(\d+);seqlen=(\d+);seqhdr="(.*)"$', ln)
        if m:
            sn, sl, hdr = int(m[1]), int(m[2]), m[3]
            ci = len(contig_seen)
            assert sn == ci + 1 and sl == len(pv[ci]), (acc, ln)
            mode = 0 if hdr == names[ci].split()[0] else 1 if hdr == names[ci] else None
            assert mode is not None, (acc, ln)
            if hdr_mode is None:
                hdr_mode = mode
            elif mode != hdr_mode and hdr != names[ci]:
                raise AssertionError("mixed header modes")
            contig_seen.append(ci)
            models.append(lines[i + 1])
            assert lines[i + 1].startswith("# Model Data:")
            i += 2
            continue
        f = ln.split("\t")
        assert len(f) == 9, (acc, ln)
        genes.append((len(contig_seen) - 1, f))
        i += 1
    assert len(contig_seen) == len(names), (acc, "every contig has a Sequence Data line")
    distinct = list(dict.fromkeys(models))
    cols.put("g_hdr_mode", hdr_mode or 0)
    cols.put("g_models", "\n".join(distinct))
    cols.put("g_model_idx", [distinct.index(m) for m in models] if len(distinct) > 1 else [])
    cols.put("g_ngenes", len(genes))
    source = genes[0][1][1] if genes else "Prodigal_v2.6.3"
    cols.put("g_source", source)
    table = int(re.search(r"transl_table=(\d+)", distinct[0])[1])
    # per-genome dictionaries
    rtab, ttab = {}, {}
    prev_c, prev_end = 0, 0
    per_contig = collections.Counter()
    for ci, f in genes:
        seqid, src, typ, s, e, sc6, strand, phase, attr = f
        s, e = int(s), int(e)
        assert seqid == names[ci].split()[0] and src == source and typ == "CDS" and phase == "0"
        kv = [x.split("=", 1) for x in attr.rstrip(";").split(";")]
        assert attr.endswith(";") and tuple(k for k, _ in kv) == KEYS, (acc, attr)
        a = dict(kv)
        per_contig[ci] += 1
        assert a["ID"] == f"{ci + 1}_{per_contig[ci]}"
        seq = pv[ci]
        nt = seq[s - 1:e] if strand == "+" else seq[s - 1:e].translate(COMP)[::-1]
        p = a["partial"]
        five_edge = (p[0] == "1") if strand == "+" else (p[1] == "1")
        assert a["start_type"] == ("Edge" if five_edge else nt[:3])
        dc = ci - prev_c
        if dc:
            prev_end = 0
        cols.put("contig_delta", dc)
        cols.put("start_gap", s - prev_end)
        cols.put("codons", (e - s + 1) // 3)
        cols.put("len_mod3", (e - s + 1) % 3)
        cols.put("strand_partial", (strand == "-") | (int(p, 2) << 1))
        cols.put("rbs", a["rbs_motif"] + "|" + a["rbs_spacer"])
        gc_pred = round(prodigal_gc(seq, s, e, strand) * 1000)
        gc = int(a["gc_cont"].replace(".", ""))
        assert f"{gc / 1000:.3f}" == a["gc_cont"]
        cols.put("gc_resid", gc - gc_pred)
        c = {k: int(round(float(a[k]) * 100)) for k in SCORE_KEYS}
        nz = 0
        for bit, k in enumerate(SCORE_KEYS):
            assert fmt2(c[k], a[k] == "-0.00") == a[k], (acc, k, a[k])
            if a[k] == "-0.00":
                nz |= 1 << bit
        cols.put("negzero", nz)
        cols.put("conf_from100", 10000 - c["conf"])
        cols.put("cscore", c["cscore"])
        cols.put("uscore", c["uscore"])
        key = a["rbs_motif"] + "|" + a["rbs_spacer"]
        cols.put("rscore_resid", c["rscore"] - rtab.get(key, 0))
        rtab[key] = c["rscore"]
        cols.put("tscore_resid", c["tscore"] - ttab.get(a["start_type"], 0))
        ttab[a["start_type"]] = c["tscore"]
        cols.put("sscore_resid", c["sscore"] - (c["rscore"] + c["uscore"] + c["tscore"]))
        cols.put("score_resid", c["score"] - (c["cscore"] + c["sscore"]))
        sc6v = int(sc6.replace(".", ""))
        pred6 = int(f"{c['score'] / 100:.1f}".replace(".", ""))
        cols.put("col6_resid", sc6v - pred6)
        prev_c, prev_end = ci, e
    return table


def run(data, outdir, n):
    os.makedirs(outdir, exist_ok=True)
    allcols = Cols()
    stats = collections.Counter()
    accs = sorted(os.listdir(data))[:n]
    for acc in accs:
        d = os.path.join(data, acc)
        names, seqs = read_fasta(os.path.join(d, "genome.fna.gz"))
        pv = [prodigal_view(s) for s in seqs]
        gff = gzip.open(os.path.join(d, f"{acc}_protein.gff.gz"), "rt").read()
        fna = gzip.open(os.path.join(d, f"{acc}_protein.fna.gz"), "rt").read()
        faa = gzip.open(os.path.join(d, f"{acc}_protein.faa.gz"), "rt").read()
        cols = Cols()
        table = encode(acc, names, pv, gff, cols, stats)
        r_gff, r_fna, r_faa = rebuild(names, pv, cols)
        stats["genomes"] += 1
        stats["genes"] += len(cols.c["codons"])
        stats["gff_exact"] += r_gff == gff
        stats["fna_exact"] += r_fna == fna
        stats["faa_exact"] += r_faa == faa
        if not (r_gff == gff and r_fna == fna and r_faa == faa):
            print("MISMATCH", acc, r_gff == gff, r_fna == fna, r_faa == faa, file=sys.stderr)
        for k, v in cols.c.items():
            allcols.c[k].extend(v)
    for k, v in sorted(stats.items()):
        print(f"{k}\t{v}")
    dump(allcols, outdir)


def rebuild(names, pv, cols):
    """Decode from the columns of one genome (the per-gene lists in `cols`)."""
    c = cols.c
    g = {k: c[k][0] for k in ("g_version_line", "g_hdr_mode", "g_models", "g_ngenes", "g_source")}
    g["g_model_idx"] = c["g_model_idx"][0]
    models = g["g_models"].split("\n")
    midx = g["g_model_idx"] or [0] * len(names)
    table = int(re.search(r"transl_table=(\d+)", models[0])[1])
    genes = []
    ci, prev_end = 0, 0
    for j in range(g["g_ngenes"]):
        if c["contig_delta"][j]:
            prev_end = 0
        ci += c["contig_delta"][j]
        s = prev_end + c["start_gap"][j]
        e = s + 3 * c["codons"][j] + c["len_mod3"][j] - 1
        prev_end = e
        genes.append((ci, s, e, j))
    rtab, ttab = {}, {}
    per_contig = collections.Counter()
    gene_lines = collections.defaultdict(list)
    fna, faa = [], []
    for ci, s, e, j in genes:
        seq = pv[ci]
        sp = c["strand_partial"][j]
        strand = "-" if sp & 1 else "+"
        p = f"{sp >> 1:02b}"
        nt = seq[s - 1:e] if strand == "+" else seq[s - 1:e].translate(COMP)[::-1]
        five_edge = (p[0] == "1") if strand == "+" else (p[1] == "1")
        st = "Edge" if five_edge else nt[:3]
        motif, spacer = c["rbs"][j].split("|")
        gc = round(prodigal_gc(seq, s, e, strand) * 1000) + c["gc_resid"][j]
        nz = c["negzero"][j]
        sc = {}
        sc["conf"] = 10000 - c["conf_from100"][j]
        sc["cscore"] = c["cscore"][j]
        sc["uscore"] = c["uscore"][j]
        key = c["rbs"][j]
        sc["rscore"] = rtab.get(key, 0) + c["rscore_resid"][j]
        rtab[key] = sc["rscore"]
        sc["tscore"] = ttab.get(st, 0) + c["tscore_resid"][j]
        ttab[st] = sc["tscore"]
        sc["sscore"] = sc["rscore"] + sc["uscore"] + sc["tscore"] + c["sscore_resid"][j]
        sc["score"] = sc["cscore"] + sc["sscore"] + c["score_resid"][j]
        txt = {k: fmt2(sc[k], bool(nz >> b & 1)) for b, k in enumerate(SCORE_KEYS)}
        per_contig[ci] += 1
        k = per_contig[ci]
        attrs = {"ID": f"{ci + 1}_{k}", "partial": p, "start_type": st, "rbs_motif": motif, "rbs_spacer": spacer,
                 "gc_cont": f"{gc / 1000:.3f}"}
        attrs.update(txt)
        col6 = int(f"{sc['score'] / 100:.1f}".replace(".", "")) + c["col6_resid"][j]
        col6s = f"{col6 / 10:.1f}"
        if col6 == 0 and txt["score"].startswith("-"):
            col6s = "-0.0"
        seqid = names[ci].split()[0]
        gene_lines[ci].append("\t".join([seqid, g["g_source"], "CDS", str(s), str(e), col6s, strand, "0",
                                         ";".join(f"{kk}={attrs[kk]}" for kk in KEYS) + ";"]))
        hdr = (f">{seqid}_{k} # {s} # {e} # {1 if strand == '+' else -1} # "
               + ";".join(f"{x}={attrs[x]}" for x in KEYS[:6]))
        fna.append(hdr + "\n" + wrap(nt, 70))
        faa.append(hdr + "\n" + wrap(translate(nt, table, not five_edge), 60))
    out = [g["g_version_line"]]
    for ci, name in enumerate(names):
        hdr = name.split()[0] if g["g_hdr_mode"] == 0 else name
        out.append(f'# Sequence Data: seqnum={ci + 1};seqlen={len(pv[ci])};seqhdr="{hdr}"')
        out.append(models[midx[ci]])
        out.extend(gene_lines[ci])
    return "\n".join(out) + "\n", "".join(fna), "".join(faa)


def zz(v):
    return (v << 1) if v >= 0 else ((-v) << 1) - 1


def dump(cols, outdir):
    for k, v in cols.c.items():
        b = bytearray()
        for x in v:
            if isinstance(x, str):
                b += x.encode() + b"\n"
            elif isinstance(x, list):
                for y in x:
                    b += str(y).encode() + b","
                b += b"\n"
            else:
                u = zz(x)
                while u >= 0x80:
                    b.append((u & 0x7F) | 0x80)
                    u >>= 7
                b.append(u)
        open(os.path.join(outdir, k), "wb").write(b)


if __name__ == "__main__":
    run(sys.argv[1], sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 10 ** 9)
