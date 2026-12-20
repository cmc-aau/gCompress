"""Compare genomes extracted by genopack (one {accession}.fa per genome) with their source files.

For each genome: byte-identical? If not, are the headers and the sequence of each record the same
once line breaks are removed (case kept)? Usage: compare.py GENOMES_TSV OUT_DIR THREADS
"""
import gzip
import hashlib
import os
import sys
from multiprocessing import Pool


def records(data: bytes):
    """Headers and unwrapped sequences, as two digests, plus the record count."""
    h_hdr, h_seq, n = hashlib.md5(), hashlib.md5(), 0
    for rec in data.split(b">")[1:]:
        head, _, body = rec.partition(b"\n")
        h_hdr.update(head.rstrip(b"\r") + b"\n")
        h_seq.update(body.replace(b"\n", b"").replace(b"\r", b"") + b"\n")
        n += 1
    return h_hdr.hexdigest(), h_seq.hexdigest(), n


def check(args):
    acc, path, out_dir = args
    out = None
    for ext in (".fa", ".fasta", ".fna"):
        p = os.path.join(out_dir, acc + ext)
        if os.path.exists(p):
            out = p
            break
    if out is None:
        return acc, "missing"
    src = gzip.open(path).read() if path.endswith(".gz") else open(path, "rb").read()
    got = open(out, "rb").read()
    if src == got:
        return acc, "identical"
    if records(src) == records(got):
        return acc, "same_after_unwrapping"
    if records(src.upper()) == records(got.upper()):
        return acc, "differs_in_case_only"
    return acc, "DIFFERENT"


def main():
    tsv, out_dir, threads = sys.argv[1], sys.argv[2], int(sys.argv[3])
    jobs = [(l.split("\t")[0], l.split("\t")[1], out_dir) for l in open(tsv) if l.strip()]
    counts = {}
    bad = []
    with Pool(threads) as pool:
        for acc, res in pool.imap_unordered(check, jobs, chunksize=8):
            counts[res] = counts.get(res, 0) + 1
            if res in ("missing", "DIFFERENT"):
                bad.append((acc, res))
    print(len(jobs), "genomes:", counts)
    for acc, res in bad[:10]:
        print(" ", res, acc)


if __name__ == "__main__":
    main()
