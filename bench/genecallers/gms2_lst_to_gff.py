#!/usr/bin/python3.12
"""Convert the GeneMarkS-2 LST file PGAP keeps in debug mode to GFF3, for comparing coordinates.

Usage: gms2_lst_to_gff.py GENOME.fna PGAP_OUT_DIR > out.gff

PGAP runs GeneMarkS-2 (gmsn.pl --prok --ncbi, then gmhmmp with protein-hit hints: "GeneMarkS-2+") and asks for
LST output. The runs with hints are the tmp-outdir/*/fasta.fna.lst whose header names "File with evidence data".
The last of them runs on a copy of the genome with Ns inserted at suspected frameshifts, so its coordinates
are shifted; the newest pass whose fasta.fna is the genome unchanged is used. LST gene lines are
    index strand left right length class rbs_motif rbs_spacer start_flag [ID=hint]
with '<' or '>' before a coordinate marking a gene open at that end. PGAP renames the contigs lcl|constructed_N
and may reorder them; they are mapped back to the genome's own names by sequence.
"""
import glob
import os
import sys


def records(fasta):
    """name -> uppercase sequence, in file order."""
    out, name = {}, None
    for l in open(fasta):
        if l.startswith(">"):
            name = l[1:].split()[0]
            out[name] = []
        else:
            out[name].append(l.strip().upper())
    return {k: "".join(v) for k, v in out.items()}


def main(fasta, pgap_dir):
    # PGAP's later GeneMark pass runs on a copy with Ns inserted at suspected frameshifts, which shifts
    # coordinates; use the newest pass whose input sequence is the genome unchanged.
    genome = records(fasta)
    by_seq = {v: k for k, v in genome.items()}
    lst = [p for p in glob.glob(os.path.join(pgap_dir, "debug/tmp-outdir/*/fasta.fna.lst"))
           if "File with evidence data" in open(p).read(4000)
           and sorted(records(os.path.join(os.path.dirname(p), "fasta.fna")).values()) == sorted(genome.values())]
    if not lst:
        sys.exit(f"no GeneMark LST on the unchanged genome in {pgap_dir}")
    lst.sort(key=os.path.getmtime)
    path = lst[-1]
    # PGAP renames and may reorder the contigs; map its names back by sequence
    pg = records(os.path.join(os.path.dirname(path), "fasta.fna"))
    names = {k: by_seq[v] for k, v in pg.items()}
    head, seqmap, out = [], {}, []
    seq = None
    for line in open(path):
        if line.startswith("#"):
            head.append(line.rstrip("\n"))
            continue
        if line.startswith("SequenceID:"):
            seq = line.split(":", 1)[1].strip()
            seqmap[seq] = names[seq]
            continue
        f = line.split()
        if len(f) < 9 or not f[0].isdigit():
            continue
        idx, strand, left, right, length, cls, motif, spacer, sflag = f[:9]
        open5 = left.startswith("<") if strand == "+" else right.startswith(">")
        open3 = right.startswith(">") if strand == "+" else left.startswith("<")
        lo, hi = left.lstrip("<>"), right.lstrip("<>")
        attrs = [f"ID={seqmap[seq]}_{idx}", f"gene_type={cls}", f"rbs_motif={motif}", f"rbs_spacer={spacer}",
                 f"start_flag={sflag}", f"partial={int(open5)}{int(open3)}"]
        if len(f) > 9:
            attrs.append("hint=" + " ".join(f[9:]).removeprefix("ID="))
        out.append("\t".join([seqmap[seq], "GeneMarkS-2", "CDS", lo, hi, ".", strand, "0", ";".join(attrs)]))
    print("##gff-version 3")
    print(f"# converted from {os.path.relpath(path, pgap_dir)}")
    for h in head:
        print(h)
    print("\n".join(out))


if __name__ == "__main__":
    main(*sys.argv[1:3])
