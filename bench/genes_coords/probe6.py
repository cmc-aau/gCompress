#!/usr/bin/python3.12
"""Can a gene's far end be found from the sequence? + strand: end = first in-frame stop after the start.
- strand: the GFF's left coordinate is the stop side; the right end (the start codon) is then the k-th in-frame
start codon (ATG/GTG/TTG) from the stop, or the k-th from the far end of the open reading frame.
Writes columns: start_gap (as now), end_rule (0 derived, 1 stored), start_k_near, start_k_far, stored_len.
Usage: probe6.py DATA_DIR OUT_DIR
"""
import gzip, os, sys, re, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from proto import read_fasta, prodigal_view, COMP
from proto2 import zz

STOPS = {11: {"TAA", "TAG", "TGA"}, 4: {"TAA", "TAG"}, 25: {"TAA", "TAG"}, 1: {"TAA", "TAG", "TGA"}}
STARTS = {"ATG", "GTG", "TTG"}


def varints(vals):
    b = bytearray()
    for x in vals:
        u = zz(x)
        while u >= 0x80:
            b.append((u & 0x7F) | 0x80); u >>= 7
        b.append(u)
    return b


def main(data, out):
    os.makedirs(out, exist_ok=True)
    C = collections.Counter()
    col = collections.defaultdict(list)
    for acc in sorted(os.listdir(data)):
        d = os.path.join(data, acc)
        names, seqs = read_fasta(os.path.join(d, "genome.fna.gz"))
        pv = [prodigal_view(s) for s in seqs]
        gff = gzip.open(os.path.join(d, f"{acc}_protein.gff.gz"), "rt").read()
        table = int(re.search(r"transl_table=(\d+)", gff)[1])
        stops = STOPS[table]
        prev_c, prev_end = -1, 0
        for ln in gff.split("\n"):
            if not ln or ln.startswith("#"):
                continue
            f = ln.split("\t")
            s, e, strand = int(f[3]), int(f[4]), f[6]
            a = dict(kv.split("=", 1) for kv in f[8].rstrip(";").split(";"))
            ci = int(a["ID"].split("_")[0]) - 1
            seq = pv[ci]; L = len(seq)
            p = a["partial"]
            if ci != prev_c:
                prev_end = 0
            col["start_gap"].append(s - prev_end)
            prev_c, prev_end = ci, e
            C["genes"] += 1
            if strand == "+":
                if p[1] == "1":       # runs off the right edge: end = last whole codon
                    pred = s + 3 * ((L - s + 1) // 3) - 1
                else:
                    j = s - 1
                    pred = None
                    while j + 3 <= L:
                        if seq[j:j + 3] in stops:
                            pred = j + 3; break
                        j += 3
                ok = pred == e
                C["+derived"] += ok; C["+"] += 1
                col["end_rule"].append(0 if ok else 1)
                if not ok:
                    col["stored_len"].append(e - s + 1)
            else:
                rc = seq.translate(COMP)[::-1]          # reverse strand, gene reads left to right in rc
                rs, re_ = L - e + 1, L - s + 1          # gene in rc coordinates: start rs, stop end re_
                if p[0] == "1":       # left edge partial on the genome = 3' end runs off
                    C["-3p_partial"] += 1
                if p[1] == "1":       # right edge partial on the genome = 5' end runs off: start is the edge
                    pred_ok = (rs - 1) < 3
                    C["-derived"] += pred_ok; C["-"] += 1
                    col["end_rule"].append(0 if pred_ok else 1)
                    if not pred_ok:
                        col["stored_len"].append(e - s + 1)
                    continue
                # candidate starts: in-frame ATG/GTG/TTG upstream of the stop, back to the previous in-frame stop
                # walk from the codon before the stop towards the 5' end in rc
                cands = []
                k = re_ - 3 - (0 if p[0] == "1" else 3)
                pos = k
                while pos >= 0:
                    cod = rc[pos:pos + 3]
                    if cod in stops:
                        break
                    if cod in STARTS:
                        cands.append(pos)
                    pos -= 3
                if rs - 1 in cands:
                    i_near = cands.index(rs - 1)
                    i_far = len(cands) - 1 - i_near
                    col["start_k_near"].append(i_near)
                    col["start_k_far"].append(i_far)
                    col["end_rule"].append(0)
                    C["-derived"] += 1
                else:
                    col["end_rule"].append(1)
                    col["stored_len"].append(e - s + 1)
                C["-"] += 1
    for k, v in sorted(C.items()):
        print(k, v)
    for k, v in col.items():
        open(os.path.join(out, k), "wb").write(varints(v))
    kn = collections.Counter(min(x, 9) for x in col["start_k_near"])
    kf = collections.Counter(min(x, 9) for x in col["start_k_far"])
    print("k_near", sorted(kn.items()))
    print("k_far", sorted(kf.items()))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
