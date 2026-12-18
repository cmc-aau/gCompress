#!/usr/bin/env python3
"""Profile FASTA formatting features relevant to lossless compression.

Usage: fasta_profile.py <list_of_fna_gz_paths> <threads>
Prints per-genome TSV: path, n_contigs, bases, header_bytes, line_width, irregular_lines,
lowercase_bases, N_bases, other_iupac_bases, non_iupac_bytes, crlf.
"""
import gzip
import sys
from concurrent.futures import ProcessPoolExecutor

IUPAC_OTHER = set(b"RYKMSWBDHVrykmswbdhv")
ACGT = set(b"ACGT")


def profile(path):
    n_ctg = bases = hdr = lower = nn = other = bad = crlf = 0
    widths = {}
    irregular = 0
    with gzip.open(path, "rb") as fh:
        lines = fh.read().split(b"\n")
    cur_lines = []

    def close_contig():
        nonlocal irregular
        # all lines but the last should have the same width
        if len(cur_lines) > 1:
            w = len(cur_lines[0])
            widths[w] = widths.get(w, 0) + 1
            for ln in cur_lines[1:-1]:
                if len(ln) != w:
                    irregular += 1
            if len(cur_lines[-1]) > w:
                irregular += 1

    for ln in lines:
        if ln.endswith(b"\r"):
            crlf += 1
            ln = ln[:-1]
        if ln.startswith(b">"):
            if n_ctg:
                close_contig()
            cur_lines = []
            n_ctg += 1
            hdr += len(ln)
            continue
        if not ln:
            continue
        cur_lines.append(ln)
        bases += len(ln)
        for c in set(ln):
            if c in ACGT:
                continue
            cnt = ln.count(c)
            if 97 <= c <= 122:
                lower += cnt
            if c in b"Nn":
                nn += cnt
            elif c in IUPAC_OTHER:
                other += cnt
            elif c not in b"acgt":
                bad += cnt
    close_contig()
    w = max(widths, key=widths.get) if widths else 0
    return f"{path}\t{n_ctg}\t{bases}\t{hdr}\t{w}\t{irregular}\t{lower}\t{nn}\t{other}\t{bad}\t{crlf}"


def main():
    paths = [p.strip() for p in open(sys.argv[1]) if p.strip()]
    threads = int(sys.argv[2])
    print("path\tn_contigs\tbases\theader_bytes\tline_width\tirregular_lines\tlowercase\tN\tother_iupac\tnon_iupac\tcrlf")
    with ProcessPoolExecutor(threads) as ex:
        for row in ex.map(profile, paths, chunksize=8):
            print(row)


if __name__ == "__main__":
    main()
