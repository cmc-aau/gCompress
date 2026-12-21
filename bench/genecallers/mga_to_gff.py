#!/usr/bin/python3.12
"""Convert MetaGeneAnnotator output to GFF3. MGA writes no GFF of its own.

Usage: mga_to_gff.py RUN.mga > out.gff

MGA writes, per sequence, '# <header>', '# gc = .., rbs = ..', '# self: <b|a|p|->' and then one line per gene:
    gene_id start end strand frame complete score model rbs_start rbs_end rbs_score
frame is the offset (0-2) of the first whole codon from start for a 5'-partial gene; complete is two digits,
5' end then 3' end, 1 = present (11 = complete gene). MGA uses only the standard code; it has no table option.
"""
import sys


def main(path):
    print("##gff-version 3")
    seq = None
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith("# gc") or line.startswith("# self"):
            print(line)
            continue
        if line.startswith("# "):
            seq = line[2:].split()[0]
            print(line)
            continue
        f = line.split("\t")
        if len(f) < 8:
            continue
        gid, s, e, strand, frame, comp, score, model = f[:8]
        rbs = f[8:11]
        partial = f"{1 - int(comp[0])}{1 - int(comp[1])}"     # Prodigal's convention: 1 = open at that end
        attrs = [f"ID={seq}_{gid}", f"partial={partial}", f"model={model}"]
        if rbs and rbs[0] != "-":
            attrs += [f"rbs_start={rbs[0]}", f"rbs_end={rbs[1]}", f"rbs_score={rbs[2]}"]
        print("\t".join([seq, "MetaGeneAnnotator", "CDS", s, e, score, strand, frame, ";".join(attrs)]))


if __name__ == "__main__":
    main(sys.argv[1])
