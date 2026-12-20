#!/usr/bin/python3.12
"""Prototype: rebuild Prodigal's GFF, gene FASTA and protein FASTA from the genome plus a compact gene table.

Usage: proto.py DATA_DIR OUT_DIR
DATA_DIR/<acc>/ holds genome.fna.gz, <acc>_protein.{gff,fna,faa}.gz, prodigal_translation_table.tsv.
Prints per-genome checks and writes the column streams used for the size estimate.
"""
import gzip, math, os, re, sys, collections, struct

CODE = {  # NCBI genetic codes, base order TCAG
    1: "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    4: "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    11: "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    25: "FFLLSSSSYY**CCGWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
}
IDX = {"T": 0, "C": 1, "A": 2, "G": 3}
COMP = str.maketrans("ACGTN", "TGCAN")


def read_fasta(path):
    names, seqs, cur = [], [], []
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith(">"):
                if names:
                    seqs.append("".join(cur))
                names.append(line[1:].rstrip("\n"))
                cur = []
            else:
                cur.append(line.strip())
    if names:
        seqs.append("".join(cur))
    return names, seqs


def prodigal_view(s):
    """Prodigal keeps A, C, G, T (any case) and turns every other letter into N."""
    s = s.upper()
    return re.sub(r"[^ACGT]", "N", s)


def translate(nt, table, init):
    code = CODE[table]
    out = []
    for i in range(0, len(nt) - len(nt) % 3, 3):
        c = nt[i:i + 3]
        if "N" in c:
            out.append("X")
        elif i == 0 and init and c in ("ATG", "GTG", "TTG"):
            out.append("M")
        else:
            out.append(code[IDX[c[0]] * 16 + IDX[c[1]] * 4 + IDX[c[2]]])
    return "".join(out)


def wrap(s, w):
    return "".join(s[i:i + w] + "\n" for i in range(0, len(s), w))


def cents(x):
    return int(round(float(x) * 100))


def zz(v):
    return (v << 1) ^ (v >> 63) if v < 0 else v << 1


def varint(v, out):
    v = zz(v)
    while v >= 0x80:
        out.append((v & 0x7F) | 0x80)
        v >>= 7
    out.append(v)


def main(data, outdir):
    os.makedirs(outdir, exist_ok=True)
    cols = collections.defaultdict(bytearray)   # column streams, all genomes
    stats = collections.Counter()
    tables = collections.Counter()
    for acc in sorted(os.listdir(data)):
        d = os.path.join(data, acc)
        try:
            names, seqs = read_fasta(os.path.join(d, "genome.fna.gz"))
            gff = gzip.open(os.path.join(d, f"{acc}_protein.gff.gz"), "rt").read()
            fna = gzip.open(os.path.join(d, f"{acc}_protein.fna.gz"), "rt").read()
            faa = gzip.open(os.path.join(d, f"{acc}_protein.faa.gz"), "rt").read()
        except FileNotFoundError as e:
            stats["missing"] += 1
            continue
        stats["genomes"] += 1
        stats["raw_gff"] += len(gff); stats["raw_fna"] += len(fna); stats["raw_faa"] += len(faa)
        for k in ("gff", "fna", "faa"):
            stats["gz_" + k] += os.path.getsize(os.path.join(d, f"{acc}_protein.{k}.gz"))
        first = {n.split()[0]: i for i, n in enumerate(names)}
        pv = [prodigal_view(s) for s in seqs]
        lines = gff.split("\n")
        # ---- comment lines: what can be derived
        model_lines = []
        seqnum_to_contig = {}
        genes = []
        version = None
        for ln in lines:
            if ln.startswith("# Sequence Data:"):
                m = re.match(r'# Sequence Data: seqnum=(\d+);seqlen=(\d+);seqhdr="(.*)"$', ln)
                sn, sl, hdr = int(m[1]), int(m[2]), m[3]
                ci = sn - 1
                ok = ci < len(names) and names[ci].split()[0] == hdr.split()[0] and len(seqs[ci]) == sl
                stats["seqdata_lines"] += 1
                stats["seqdata_derivable"] += ok
                stats["seqhdr_is_first_word"] += ok and hdr == names[ci].split()[0]
                stats["seqhdr_is_full_header"] += ok and hdr == names[ci]
                seqnum_to_contig[sn] = ci
            elif ln.startswith("# Model Data:"):
                model_lines.append(ln)
            elif ln.startswith("#") or not ln:
                continue
            else:
                f = ln.split("\t")
                genes.append(f)
        stats["contigs"] += len(names)
        stats["contigs_in_gff"] += len(seqnum_to_contig)
        stats["model_distinct"] += len(set(model_lines))
        mt = re.search(r"transl_table=(\d+)", model_lines[0]) if model_lines else None
        table = int(mt[1]) if mt else 11
        tables[table] += 1
        run_type = re.search(r"run_type=(\w+)", model_lines[0])[1] if model_lines else "?"
        stats["run_" + run_type] += 1
        # ---- genes
        fna_out, faa_out = [], []
        per_contig = collections.Counter()
        rtab, ttab = {}, {}
        prev_c, prev_end = -1, 0
        g = bytearray()
        sw_samples = []
        for f in genes:
            seqid, src, typ, s, e, sc6, strand, phase, attr = f
            s, e = int(s), int(e)
            a = dict(kv.split("=", 1) for kv in attr.rstrip(";").split(";"))
            sn = int(a["ID"].split("_")[0]); ci = seqnum_to_contig[sn]
            per_contig[sn] += 1
            k = per_contig[sn]
            stats["genes"] += 1
            stats["id_derivable"] += a["ID"] == f"{sn}_{k}"
            stats["seqid_derivable"] += seqid == names[ci].split()[0]
            stats["const_cols"] += (typ == "CDS" and phase == "0")
            nt = pv[ci][s - 1:e]
            if strand == "-":
                nt = nt.translate(COMP)[::-1]
            p = a["partial"]
            five_edge = (p[0] == "1") if strand == "+" else (p[1] == "1")
            st = "Edge" if five_edge else nt[:3]
            stats["start_type_derivable"] += st == a["start_type"]
            gc = sum(1 for ch in nt if ch in "GC") / len(nt)
            stats["gc_derivable"] += f"{gc:.3f}" == a["gc_cont"]
            stats["len_mult3"] += (len(nt) % 3 == 0)
            cs, rs, us, ts = cents(a["cscore"]), cents(a["rscore"]), cents(a["uscore"]), cents(a["tscore"])
            ss, sc, cf = cents(a["sscore"]), cents(a["score"]), cents(a["conf"])
            stats["sscore_sum"] += ss == rs + us + ts
            stats["score_sum"] += sc == cs + ss
            stats["col6_from_score"] += f"{sc / 100:.1f}" == sc6
            key = (a["rbs_motif"], a["rbs_spacer"])
            stats["rscore_table_hit"] += rtab.get(key) == rs
            rtab[key] = rs
            stats["tscore_table_hit"] += ttab.get(a["start_type"]) == ts
            ttab[a["start_type"]] = ts
            if 50 < float(a["conf"]) < 99.99:
                q = float(a["conf"]) / 100
                sw_samples.append(float(a["score"]) / math.log(q / (1 - q)))
            # rebuilt FASTA records
            hdr = (f">{seqid}_{k} # {s} # {e} # {1 if strand == '+' else -1} # "
                   + ";".join(f"{x}={a[x]}" for x in ("ID", "partial", "start_type", "rbs_motif", "rbs_spacer", "gc_cont")))
            fna_out.append(hdr + "\n" + wrap(nt, 70))
            init = not five_edge
            faa_out.append(hdr + "\n" + wrap(translate(nt, table, init), 60))
            # columns (the gene table as it would be stored)
            dc = ci - prev_c
            if dc:
                prev_end = 0
            varint(dc, cols["contig_delta"])
            varint(s - prev_end, cols["start_gap"])
            varint((e - s + 1) // 3, cols["codons"])
            varint((e - s + 1) % 3, cols["len_mod3"])
            cols["strand_partial"].append((strand == "-") | (int(p, 2) << 1))
            varint(sc - (cs + ss), cols["score_resid"])
            varint(ss - (rs + us + ts), cols["sscore_resid"])
            varint(cs, cols["cscore"])
            varint(us, cols["uscore"])
            varint(rs, cols["rscore"])
            varint(ts, cols["tscore"])
            cols["rbs"].extend((a["rbs_motif"] + "|" + a["rbs_spacer"] + "\n").encode())
            varint(10000 - cf, cols["conf_from100"])
            prev_c, prev_end = ci, e
        ok_fna = "".join(fna_out) == fna
        ok_faa = "".join(faa_out) == faa
        stats["fna_exact"] += ok_fna
        stats["faa_exact"] += ok_faa
        if not (ok_fna and ok_faa):
            print("MISMATCH", acc, ok_fna, ok_faa, file=sys.stderr)
        # conf prediction from score with a fitted start weight
        if sw_samples:
            sw_samples.sort()
            sw = sw_samples[len(sw_samples) // 2]
        else:
            sw = 4.35
        for f in genes:
            a = dict(kv.split("=", 1) for kv in f[8].rstrip(";").split(";"))
            x = float(a["score"]) / sw
            conf = 100.0 if x >= 41 else max(50.0, math.exp(x) / (math.exp(x) + 1) * 100)
            stats["conf_pred_exact"] += f"{conf:.2f}" == a["conf"]
            stats["conf_pred_within1"] += abs(cents(f"{conf:.2f}") - cents(a["conf"])) <= 1
        cols["model_lines"].extend(("\n".join(sorted(set(model_lines))) + "\n").encode())
    for k, v in sorted(stats.items()):
        print(f"{k}\t{v}")
    for t, n in sorted(tables.items()):
        print(f"table_{t}\t{n}")
    for k, v in cols.items():
        open(os.path.join(outdir, k), "wb").write(v)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
