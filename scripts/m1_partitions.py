#!/usr/bin/env python3
"""Generate pack partitions for the M1 packing experiments.

Experiment A (diverse fraction): species representatives of one GTDB order, partitioned by
different grouping rules; every rule covers exactly the same genomes so total sizes compare.

Experiment B (redundant fraction): N random genomes of one species, cut into packs of
different sizes after ordering by accession or by a supplied order file (e.g. PhyloPack).

Usage:
  m1_partitions.py reps  <genomes.tsv> <metadata.tsv.gz,...> <tree.gz,...> <order_name> <outdir>
  m1_partitions.py chunk <ordered_paths.txt> <chunk_size> <outdir>

Writes <outdir>/<strategy>/pack_NNNNN.txt (one .fna.gz path per line).
"""
import gzip
import os
import random
import re
import sys
from collections import OrderedDict, defaultdict


def write_packs(outdir, name, packs):
    d = os.path.join(outdir, name)
    os.makedirs(d, exist_ok=True)
    for i, p in enumerate(packs):
        with open(os.path.join(d, f"pack_{i:05d}.txt"), "w") as fh:
            fh.write("\n".join(p) + "\n")
    print(f"{name}\t{len(packs)} packs\t{sum(len(p) for p in packs)} genomes", file=sys.stderr)


def pool(units, min_bp, size):
    """Greedily concatenate consecutive units (lists of accessions) until >= min_bp."""
    packs, cur, cur_bp = [], [], 0
    for u in units:
        cur.extend(u)
        cur_bp += sum(size[a] for a in u)
        if cur_bp >= min_bp:
            packs.append(cur)
            cur, cur_bp = [], 0
    if cur:
        if packs and cur_bp < min_bp / 2:
            packs[-1].extend(cur)
        else:
            packs.append(cur)
    return packs


def split_max(packs, max_bp, size):
    out = []
    for p in packs:
        cur, cur_bp = [], 0
        for a in p:
            if cur and cur_bp + size[a] > max_bp:
                out.append(cur)
                cur, cur_bp = [], 0
            cur.append(a)
            cur_bp += size[a]
        if cur:
            out.append(cur)
    return out


def reps_mode(genomes_tsv, metadata_files, tree_files, order_name, outdir):
    path = {}
    for line in open(genomes_tsv):
        acc, p, _tax = line.rstrip("\n").split("\t")
        path[acc] = p
    tax, size = {}, {}
    for mf in metadata_files.split(","):
        with gzip.open(mf, "rt") as fh:
            header = fh.readline().rstrip("\n").split("\t")
            i_tax = header.index("gtdb_taxonomy")
            i_rep = header.index("gtdb_representative")
            i_size = header.index("genome_size")
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if f[i_rep] != "t":
                    continue
                ranks = f[i_tax].split(";")
                if ranks[3] != order_name:
                    continue
                acc = re.sub(r"^[A-Z][A-Z]_", "", f[0])
                tax[acc] = ranks
                size[acc] = int(f[i_size])
    # tree leaf order (reps only)
    tree_order = []
    for tf in tree_files.split(","):
        with gzip.open(tf, "rt") as fh:
            t = fh.read()
        tree_order += [re.sub(r"^[A-Z][A-Z]_", "", m) for m in re.findall(r"[(,]'?([A-Z][A-Z]_GC[AF]_\d+\.\d+)", t)]
    tree_order = [a for a in tree_order if a in tax]
    assert len(tree_order) == len(tax), (len(tree_order), len(tax))
    accs = sorted(tax, key=lambda a: (tax[a][4], tax[a][5], a))  # family, genus, accession
    total_bp = sum(size.values())
    print(f"{order_name}: {len(accs)} reps, {total_bp/1e9:.2f} Gbp", file=sys.stderr)
    P = lambda packs: [[path[a] for a in p] for p in packs]

    genus = OrderedDict()
    for a in accs:
        genus.setdefault(tax[a][5], []).append(a)
    family = OrderedDict()
    for a in accs:
        family.setdefault(tax[a][4], []).append(a)

    MIN_BP, MAX_BP = 200_000_000, 2_000_000_000
    # 1. each genome alone (no cross-genome redundancy at all)
    write_packs(outdir, "single", P([[a] for a in accs]))
    # 2. one pack per genus
    write_packs(outdir, "genus", P(list(genus.values())))
    # 3. genera pooled (within family order) until >= MIN_BP
    write_packs(outdir, "genus_pooled", P(pool(list(genus.values()), MIN_BP, size)))
    # 4. one pack per family (split at MAX_BP)
    write_packs(outdir, "family", P(split_max(list(family.values()), MAX_BP, size)))
    # 5. whole order, taxonomy order, split at MAX_BP
    write_packs(outdir, "order", P(split_max([accs], MAX_BP, size)))
    # 6. GTDB tree leaf order, pooled to the same MIN_BP
    write_packs(outdir, "tree_pooled", P(pool([[a] for a in tree_order], MIN_BP, size)))
    # 7. random order, pooled to the same MIN_BP (control)
    rnd = accs[:]
    random.Random(42).shuffle(rnd)
    write_packs(outdir, "random_pooled", P(pool([[a] for a in rnd], MIN_BP, size)))
    with open(os.path.join(outdir, "total_bp.txt"), "w") as fh:
        fh.write(f"{total_bp}\n")


def chunk_mode(ordered, chunk, outdir):
    paths = [l.strip() for l in open(ordered) if l.strip()]
    chunk = int(chunk)
    packs = [paths[i:i + chunk] for i in range(0, len(paths), chunk)]
    write_packs(outdir, f"chunk{chunk}", packs)


if __name__ == "__main__":
    if sys.argv[1] == "reps":
        reps_mode(*sys.argv[2:7])
    elif sys.argv[1] == "chunk":
        chunk_mode(*sys.argv[2:5])
    else:
        sys.exit(__doc__)
