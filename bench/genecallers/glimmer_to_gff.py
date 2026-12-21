#!/usr/bin/python3.12
"""Convert a Glimmer3 .predict file to GFF3. Glimmer writes no GFF of its own.

Usage: glimmer_to_gff.py GENOME.fna RUN.predict TRANSL_TABLE > out.gff

.predict holds one block per sequence:  >header  then  orfID start stop frame score
On the minus strand start > stop. On a circular sequence a gene may wrap past the end; GFF3 then
gives an end beyond the sequence length, as the GFF3 spec allows for circular regions.
"""
import sys


def lengths(fasta):
    out, name = {}, None
    for line in open(fasta):
        if line.startswith(">"):
            name = line[1:].split()[0]
            out[name] = 0
        else:
            out[name] += len(line.strip())
    return out


def main(fasta, predict, table):
    lens = lengths(fasta)
    print("##gff-version 3")
    for name, n in lens.items():
        print(f"##sequence-region {name} 1 {n}")
    seq = None
    for line in open(predict):
        if line.startswith(">"):
            seq = line[1:].split()[0]
            continue
        orf, a, b, frame, score = line.split()
        a, b = int(a), int(b)
        strand = "+" if frame.startswith("+") else "-"
        lo, hi = (a, b) if strand == "+" else (b, a)
        if lo > hi:                       # wraps the origin of a circular sequence
            hi += lens[seq]
        attrs = f"ID={seq}_{orf};frame={frame};transl_table={table}"
        print("\t".join([seq, "Glimmer3", "CDS", str(lo), str(hi), score, strand, "0", attrs]))


if __name__ == "__main__":
    main(*sys.argv[1:4])
