#!/usr/bin/python3.12
"""Summarise what each gene caller's GFF holds, for the genomes in genomes.tsv.

Usage: compare_gff.py > compare.md

For each caller it reports: header and comment lines, whether a ##FASTA section follows, source
(column 2) values, feature types, how columns 6 (score) and 8 (phase) are used, every attribute key
per feature type with how often it occurs and example values, how sequence names relate to the
FASTA headers, and how CDS coordinates relate to the sequence (length a multiple of 3, start and
stop codons, partial ends, genes past the end of a circular sequence).
Its CDS are also matched against GTDB's Prodigal CDS: same stop (3' end), same start.
"""
import collections
import gzip
import os
import re
import sys
import urllib.parse

HERE = os.path.dirname(os.path.abspath(__file__))

CALLERS = [  # name, path pattern (relative to HERE), what it is
    ("prodigal_gtdb", "ref/prodigal_gtdb/{acc}_protein.gff.gz", "Prodigal 2.6.3, as shipped with GTDB R232"),
    ("ncbi", "ref/ncbi/{acc}.gff.gz", "NCBI's own GFF for the assembly (PGAP for GCF; submitter or PGAP for GCA)"),
    ("pgap", "out/pgap/{acc}/annot.gff", "NCBI PGAP, run here"),
    ("genemarks2", "out/genemarks2/{acc}.gff", "GeneMarkS-2, as run inside PGAP"),
    ("bakta", "out/bakta/{acc}/{acc}.gff3", "Bakta (light database)"),
    ("prokka", "out/prokka/{acc}/{acc}.gff", "Prokka"),
    ("balrog", "out/balrog/{acc}.gff", "Balrog"),
    ("glimmer", "out/glimmer/{acc}.gff", "Glimmer3 (.predict converted to GFF by glimmer_to_gff.py)"),
    ("pyrodigal", "out/pyrodigal/{acc}.gff", "Pyrodigal, single mode with the genome's table"),
    ("prodigalgv", "out/prodigalgv/{acc}.gff", "Prodigal-gv, metagenome mode (picks its own code)"),
    ("fraggenescan", "out/fraggenescan/{acc}.gff", "FragGeneScan, complete-genome model"),
    ("mga", "out/mga/{acc}.gff", "MetaGeneAnnotator (native output converted to GFF by mga_to_gff.py)"),
]

TABLES = {
    11: "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    4: "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    25: "FFLLSSSSYY**CCGWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
}
STOPS = {t: {a + b + c for i, (a, b, c) in enumerate(
    (x, y, z) for x in "TCAG" for y in "TCAG" for z in "TCAG") if TABLES[t][i] == "*"} for t in TABLES}
COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


FASTAS = [  # name, gene FASTA, protein FASTA (relative to HERE); what each caller writes beside its GFF
    ("pgap", "out/pgap/{acc}/annot_cds_from_genomic.fna", "out/pgap/{acc}/annot_translated_cds.faa"),
    ("genemarks2", "out/genemarks2/{acc}.fnn", "out/genemarks2/{acc}.faa"),
    ("bakta", "out/bakta/{acc}/{acc}.ffn", "out/bakta/{acc}/{acc}.faa"),
    ("prokka", "out/prokka/{acc}/{acc}.ffn", "out/prokka/{acc}/{acc}.faa"),
    ("pyrodigal", "out/pyrodigal/{acc}.fna", "out/pyrodigal/{acc}.faa"),
    ("prodigalgv", "out/prodigalgv/{acc}.fna", "out/prodigalgv/{acc}.faa"),
    ("fraggenescan", "out/fraggenescan/{acc}.ffn", "out/fraggenescan/{acc}.faa"),
]


def fasta_report(out, genomes):
    out.write("## Gene and protein FASTA written beside the GFF\n\n"
              "Prodigal's are described in GENES.md §2. Balrog and Glimmer write none; NCBI's are not kept in "
              "GTDB's genome directories.\n\n"
              "| Caller | File | Records | Line width | Ends in `*` | First header |\n|---|---|---|---|---|---|\n")
    for name, gpat, ppat in FASTAS:
        for kind, pat in (("genes", gpat), ("proteins", ppat)):
            recs = widths = stars = 0
            first = ""
            wset = collections.Counter()
            for g in genomes:
                p = os.path.join(HERE, pat.format(acc=g[0]))
                if not os.path.exists(p):
                    continue
                seq_lines = []
                for line in open(p):
                    line = line.rstrip("\n")
                    if line.startswith(">"):
                        if seq_lines:
                            if len(seq_lines) > 1:
                                wset[len(seq_lines[0])] += 1
                            stars += seq_lines[-1].endswith("*")
                        recs += 1
                        seq_lines = []
                        if not first:
                            first = line
                    else:
                        seq_lines.append(line)
                if seq_lines:
                    stars += seq_lines[-1].endswith("*")
            if not recs:
                out.write(f"| {name} | {kind} | no output | | | |\n")
                continue
            w = ", ".join(str(k) for k, _ in wset.most_common(2) if k) or "one line"
            star = f"{stars}/{recs}" if kind == "proteins" else ""
            out.write(f"| {name} | {kind} | {recs} | {w} | {star} | `{short(first, 110)}` |\n")
    out.write("\n")


CODONS = [x + y + z for x in "TCAG" for y in "TCAG" for z in "TCAG"]


def translate(nt, table, five_partial):
    code = dict(zip(CODONS, TABLES[table]))
    aa = "".join(code.get(nt[i:i + 3], "X") for i in range(0, len(nt) - 2, 3))
    if aa and not five_partial:
        aa = "M" + aa[1:]
    return aa


def read_faa(p):
    """Protein FASTA keyed by first word; PGAP's [locus_tag=...] is also used as a key."""
    out, name, buf, lt = {}, None, [], None
    for line in open(p):
        if line.startswith(">"):
            if name is not None:
                out[name] = "".join(buf)
                if lt:
                    out.setdefault(lt, out[name])
            name, buf = line[1:].split()[0], []
            m = re.search(r"\[locus_tag=([^\]]+)\]", line)
            lt = m.group(1) if m else None
        else:
            buf.append(line.strip())
    if name is not None:
        out[name] = "".join(buf)
        if lt:
            out.setdefault(lt, out[name])
    return out


def protein_check(out, genomes, seqs, table):
    global TAB25
    TAB25 = {a for a, t in table.items() if t == 25}
    """Translate each CDS with the genome's table; compare with the caller's own protein FASTA."""
    out.write("## Can the proteins be rebuilt from the GFF and the genome?\n\n"
              "Each CDS is translated with the genome's table (first codon read as M unless the gene is "
              "marked 5'-partial; a trailing `*` ignored) and compared with the caller's protein FASTA, "
              "matched by the CDS `ID` (PGAP: by `protein_id`, else `locus_tag`).\n\n"
              "| Caller | Proteins compared | Identical | Differ only at residue 1 | Differ elsewhere | Of those, in table-25 genomes | Of those, length differs | Not found in FASTA | Example difference |\n|---|---|---|---|---|---|---|---|---|\n")
    for name, gpat, ppat in FASTAS:
        gffpat = dict((c[0], c[1]) for c in CALLERS)[name]
        n = same = first = other = missing = other25 = otherlen = 0
        example = ""
        for g in genomes:
            acc = g[0]
            fp, gp = os.path.join(HERE, ppat.format(acc=acc)), os.path.join(HERE, gffpat.format(acc=acc))
            if not (os.path.exists(fp) and os.path.exists(gp)):
                continue
            faa = read_faa(fp)
            # PGAP headers look like lcl|...|prot_<protein_id>_N or carry the id; index by any |-separated token
            alias = {}
            for k in faa:
                for tok in re.split(r"[|]", k):
                    alias.setdefault(tok, k)
            _, feats, _ = parse_gff(gp)
            for sid, src, typ, s, e, score, strand, phase, attrs, raw in feats:
                if typ != "CDS" or sid not in seqs[acc] or attrs.get("pseudo") in ("True", "true"):
                    continue
                key = None
                # Prodigal-gv's GFF IDs are seqnum_n but its FASTA headers are seqid_n
                for cand in (attrs.get("protein_id"), attrs.get("ID"), attrs.get("locus_tag"),
                             (attrs.get("ID") or "").removeprefix("cds-"),
                             f"{sid}_{(attrs.get('ID') or '').rsplit('_', 1)[-1]}"):
                    if cand and (cand in faa or cand in alias):
                        key = faa.get(cand) is not None and cand or alias[cand]
                        break
                if key is None:
                    missing += 1
                    continue
                n += 1
                nt = cds_seq(seqs[acc][sid], s, e, strand)
                if phase not in (".", "0") and name != "fraggenescan":   # FGS writes its frame in column 8
                    nt = nt[int(phase):]
                five = attrs.get("partial", "00")[:1] == "1" if strand == "+" else attrs.get("partial", "00")[1:2] == "1"
                five = five or ("start_range" in attrs and strand == "+") or ("end_range" in attrs and strand == "-")
                mine = translate(nt, table[acc], five).rstrip("*")
                theirs = faa[key].rstrip("*")
                if mine == theirs:
                    same += 1
                elif mine[1:] == theirs[1:]:
                    first += 1
                else:
                    other += 1
                    other25 += table[acc] == 25
                    otherlen += len(mine) != len(theirs)
                    if not example or (table[acc] != 25 and example.split()[0] in TAB25):
                        i = next((j for j in range(min(len(mine), len(theirs))) if mine[j] != theirs[j]), min(len(mine), len(theirs)))
                        example = f"{acc} {attrs.get('ID')}: pos {i+1} ours `{mine[max(0,i-3):i+4]}` theirs `{theirs[max(0,i-3):i+4]}` (len {len(mine)}/{len(theirs)})"
        if n or missing:
            out.write(f"| {name} | {n} | {same} | {first} | {other} | {other25} | {otherlen} | {missing} | {example} |\n")
    out.write("\n")


def recoding_sites(acc):
    """From NCBI's GFF: Sec/Pyl codons (transl_except), ribosomal-slippage genes and Pyl pseudogenes."""
    sites = []   # (kind, seqid, strand, lo, hi, label); for Sec/Pyl lo..hi is the codon, otherwise the gene
    _, feats, _ = parse_gff(os.path.join(HERE, f"ref/ncbi/{acc}.gff.gz"))
    slip = collections.defaultdict(list)
    for sid, src, typ, s, e, score, strand, phase, attrs, raw in feats:
        te = attrs.get("transl_except", "")
        for m in re.finditer(r"pos:(complement\()?(\d+)\.\.(\d+)\)?,aa:(\w+)", te):
            if typ == "CDS":
                sites.append((m.group(4), sid, strand, int(m.group(2)), int(m.group(3)), attrs.get("gene") or attrs.get("product", "")[:40]))
        if typ == "CDS" and attrs.get("exception") == "ribosomal slippage":
            slip[(attrs.get("ID"), sid, strand)].append((s, e))
        if typ == "pseudogene" and re.search(r"methylamine methyltransferase|mtmB|mttB|mtbB", raw):
            sites.append(("Pyl gene (NCBI pseudogene)", sid, strand, s, e, attrs.get("Name", "")))
    for (cid, sid, strand), parts in slip.items():
        sites.append(("frameshift gene", sid, strand, min(a for a, _ in parts), max(b for _, b in parts),
                      cid.removeprefix("cds-")))
    return sites


def recoding_report(out, genomes):
    """For each Sec/Pyl codon, frameshifted gene and Pyl gene NCBI records: what each caller did there."""
    allsites = {g[0]: recoding_sites(g[0]) for g in genomes}
    kinds = sorted({k for v in allsites.values() for k, *_ in v})
    out.write("## Recoded codons and frameshifts: what each caller did\n\n"
              "Sites come from NCBI's GFF: `transl_except` codons (Sec, the 21st amino acid; Pyl, the 22nd), "
              "genes NCBI writes as several CDS lines with `exception=ribosomal slippage`, and the methylamine "
              "methyltransferase genes that carry Pyl (NCBI writes these as pseudogenes). For a Sec/Pyl codon: "
              "*through* = one CDS on the same strand contains the codon; *stops* = a CDS ends at the codon (read "
              "as a stop); *none* = no CDS touches it. For a gene: *whole* = one CDS covers ≥ 90% of it; *split* = "
              "two or more CDS cover parts; *part* = one CDS covers less than 90%; *none* = nothing.\n\n")
    counts = {k: sum(1 for v in allsites.values() for x in v if x[0] == k) for k in kinds}
    out.write("Sites: " + ", ".join(f"{k} ×{counts[k]}" for k in kinds) + ".\n\n")
    out.write("| Caller | " + " | ".join(kinds) + " |\n|---|" + "---|" * len(kinds) + "\n")
    for name, pat, _ in CALLERS:
        if name == "ncbi":
            continue
        res = {k: collections.Counter() for k in kinds}
        seen = False
        for g in genomes:
            acc = g[0]
            path = os.path.join(HERE, pat.format(acc=acc))
            if not allsites[acc] or not os.path.exists(path):
                continue
            seen = True
            _, feats, _ = parse_gff(path)
            cds = [(sid, strand, s, e) for sid, src, typ, s, e, sc, strand, ph, at, raw in feats if typ == "CDS"]
            for kind, sid, strand, lo, hi, label in allsites[acc]:
                same = [(s, e) for c_sid, c_str, s, e in cds if c_sid == sid and c_str == strand and e >= lo and s <= hi]
                if kind in ("Sec", "Pyl"):
                    if any(s <= lo and hi <= e and not ((strand == "+" and e == hi) or (strand == "-" and s == lo)) for s, e in same):
                        res[kind]["through"] += 1
                    elif any((strand == "+" and e == hi) or (strand == "-" and s == lo) for s, e in same):
                        res[kind]["stops"] += 1
                    else:
                        res[kind]["none"] += 1
                else:
                    L = hi - lo + 1
                    cov = [min(e, hi) - max(s, lo) + 1 for s, e in same]
                    if any(c >= 0.9 * L for c in cov):
                        res[kind]["whole"] += 1
                    elif len(cov) >= 2:
                        res[kind]["split"] += 1
                    elif cov:
                        res[kind]["part"] += 1
                    else:
                        res[kind]["none"] += 1
        if seen:
            out.write(f"| {name} | " + " | ".join(", ".join(f"{k} {v}" for k, v in res[kd].most_common()) for kd in kinds) + " |\n")
    out.write("\n")


def openf(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def read_fasta(p):
    seqs, name, buf = {}, None, []
    for line in open(p):
        if line.startswith(">"):
            if name:
                seqs[name] = "".join(buf).upper()
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    seqs[name] = "".join(buf).upper()
    return seqs


def parse_gff(p):
    head, feats, fasta = [], [], False
    for line in openf(p):
        line = line.rstrip("\n")
        if fasta:
            continue
        if line.startswith("##FASTA"):
            fasta = True
            continue
        if line.startswith("#") or not line.strip():
            head.append(line)
            continue
        f = line.split("\t")
        if len(f) != 9:
            head.append("BAD: " + line[:80])
            continue
        attrs = collections.OrderedDict()
        for kv in f[8].strip().strip(";").split(";"):
            kv = kv.strip()
            if not kv:
                continue
            k, _, v = kv.partition("=")
            attrs[k] = urllib.parse.unquote(v)
        feats.append((f[0], f[1], f[2], int(f[3]), int(f[4]), f[5], f[6], f[7], attrs, f[8]))
    return head, feats, fasta


def cds_seq(seq, s, e, strand):
    n = len(seq)
    if e > n:                       # wraps the origin
        sub = seq[s - 1:] + seq[:e - n]
    else:
        sub = seq[s - 1:e]
    return sub if strand == "+" else sub.translate(COMP)[::-1]


def short(v, n=50):
    v = v.replace("\t", " ")
    return v if len(v) <= n else v[:n - 1] + "…"


def main():
    genomes = [l.rstrip("\n").split("\t") for l in open(os.path.join(HERE, "genomes.tsv"))][1:]
    seqs = {g[0]: read_fasta(os.path.join(HERE, "genomes", g[0] + ".fna")) for g in genomes}
    table = {g[0]: int(g[3]) for g in genomes}

    # reference: GTDB Prodigal CDS keyed by (seqid, strand, 3' end) -> 5' end
    ref = {}
    for g in genomes:
        _, feats, _ = parse_gff(os.path.join(HERE, CALLERS[0][1].format(acc=g[0])))
        d = {}
        for sid, _, typ, s, e, *_r in feats:
            strand = _r[1]
            if typ == "CDS":
                d[(sid, strand, e if strand == "+" else s)] = s if strand == "+" else e
        ref[g[0]] = d

    out = sys.stdout
    out.write("# What each gene caller's GFF holds\n\nGenerated by `compare_gff.py` from the genomes in `genomes.tsv`.\n\n")
    summary = []
    for name, pat, what in CALLERS:
        paths = {g[0]: os.path.join(HERE, pat.format(acc=g[0])) for g in genomes}
        have = {a: p for a, p in paths.items() if os.path.exists(p)}
        out.write(f"## {name}: {what}\n\n")
        if not have:
            out.write("No output.\n\n")
            summary.append((name, 0, "", "", "", "", "", ""))
            continue
        out.write(f"Genomes with output: {len(have)}/{len(genomes)}.\n\n")
        types = collections.Counter()
        sources = collections.Counter()
        keys = collections.defaultdict(collections.Counter)   # type -> key -> count
        examples = collections.defaultdict(dict)               # (type,key) -> set of examples
        score_col = collections.Counter()
        phase_col = collections.Counter()
        pragmas = collections.Counter()
        comments = []
        seqid_mode = collections.Counter()
        fasta_sections = 0
        cds = cds_mod3 = cds_start_ok = cds_stop_ok = wrap = 0
        cds_partial_attr = 0
        match_stop = match_both = ref_total = 0
        first_lines = {}
        per_genome = []
        for acc, p in have.items():
            head, feats, fasta = parse_gff(p)
            fasta_sections += fasta
            for h in head:
                if h.startswith("##"):
                    pragmas[h.split()[0] if h.split() else h] += 1
                elif len(comments) < 12 and h not in comments:
                    comments.append(h)
            if acc == genomes[0][0] or acc not in first_lines:
                first_lines[acc] = [f[9] for f in feats if f[2] == "CDS"][:1]
            sq = seqs[acc]
            names = set(sq)
            tstop = STOPS[table[acc]]
            n_cds = 0
            hit_s = hit_b = 0
            for sid, src, typ, s, e, score, strand, phase, attrs, raw in feats:
                types[typ] += 1
                sources[src] += 1
                score_col[(typ if typ in ("CDS", "gene") else "other", "." if score == "." else "value")] += 1
                phase_col[(typ if typ in ("CDS", "gene") else "other", phase)] += 1
                seqid_mode["FASTA first word" if sid in names else "other"] += 1
                for k, v in attrs.items():
                    keys[typ][k] += 1
                    ex = examples[(typ, k)]
                    if len(ex) < 3 and v not in ex:
                        ex[v] = 1
                if typ != "CDS" or sid not in sq:
                    continue
                cds += 1
                n_cds += 1
                L = len(sq[sid])
                if e > L:
                    wrap += 1
                nt = cds_seq(sq[sid], s, e, strand)
                if len(nt) % 3 == 0:
                    cds_mod3 += 1
                if nt[:3] in ("ATG", "GTG", "TTG", "CTG", "ATT", "ATC", "ATA", "TTA"):
                    cds_start_ok += 1
                if nt[-3:] in tstop:
                    cds_stop_ok += 1
                if (attrs.get("partial", "00") not in ("00", "false")) or "start_range" in attrs or "end_range" in attrs:
                    cds_partial_attr += 1     # Prodigal partial=10/01/11, NCBI/Bakta partial=true or *_range
                key = (sid, strand, e if strand == "+" else s)
                five = s if strand == "+" else e
                if key in ref[acc]:
                    hit_s += 1
                    if ref[acc][key] == five:
                        hit_b += 1
            match_stop += hit_s
            match_both += hit_b
            ref_total += len(ref[acc])
            per_genome.append((acc, n_cds, hit_s, hit_b, len(ref[acc])))

        out.write("**Header pragmas** (lines starting `##`, count over all files): "
                  + ", ".join(f"`{k}` ×{v}" for k, v in pragmas.most_common()) + "\n\n")
        if comments:
            out.write("**Other comment lines** (first distinct ones):\n\n```\n"
                      + "\n".join(short(c, 160) for c in comments) + "\n```\n\n")
        out.write(f"**##FASTA section appended:** {fasta_sections}/{len(have)} files.\n\n")
        out.write("**Column 2 (source):** " + ", ".join(f"`{k}` ×{v}" for k, v in sources.most_common()) + "\n\n")
        out.write("**Column 3 (type):** " + ", ".join(f"`{k}` ×{v}" for k, v in types.most_common()) + "\n\n")
        out.write("**Column 1 (seqid):** " + ", ".join(f"{k} ×{v}" for k, v in seqid_mode.most_common()) + "\n\n")
        out.write("**Column 6 (score):** " + ", ".join(f"{t}: {k} ×{v}" for (t, k), v in sorted(score_col.items())) + "\n\n")
        out.write("**Column 8 (phase):** " + ", ".join(f"{t}: `{k}` ×{v}" for (t, k), v in sorted(phase_col.items())) + "\n\n")
        out.write("**Attributes** by feature type (count, up to 3 example values):\n\n")
        out.write("| Type | Key | Count | Examples |\n|---|---|---|---|\n")
        for typ, _ in types.most_common():
            for k, v in keys[typ].most_common():
                ex = " · ".join(f"`{short(x, 40)}`" for x in examples[(typ, k)])
                out.write(f"| {typ} | `{k}` | {v} | {ex} |\n")
        out.write("\n")
        acc0 = next(iter(have))
        out.write(f"**First CDS attribute column** ({acc0}):\n\n```\n{first_lines.get(acc0, [''])[0] if first_lines.get(acc0) else ''}\n```\n\n")
        if cds:
            out.write(f"**CDS checks:** {cds} CDS; length a multiple of 3: {cds_mod3} ({100*cds_mod3/cds:.1f}%); "
                      f"known start codon: {cds_start_ok} ({100*cds_start_ok/cds:.1f}%); "
                      f"ends in a stop for the genome's table: {cds_stop_ok} ({100*cds_stop_ok/cds:.1f}%); "
                      f"end past the sequence end (wraps origin): {wrap}; marked partial: {cds_partial_attr}.\n\n")
            out.write(f"**Against GTDB Prodigal** ({ref_total} CDS): same 3' end {match_stop} ({100*match_stop/ref_total:.1f}%), "
                      f"same 3' and 5' ends {match_both} ({100*match_both/ref_total:.1f}%).\n\n")
            out.write("| Genome | CDS | Same 3' end as Prodigal | Same both ends | Prodigal CDS |\n|---|---|---|---|---|\n")
            for row in per_genome:
                out.write("| " + " | ".join(str(x) for x in row[:1]) + f" | {row[1]} | {row[2]} | {row[3]} | {row[4]} |\n")
            out.write("\n")
        summary.append((name, len(have), cds, ", ".join(k for k, _ in types.most_common(6)),
                        ", ".join(f"`{k}`" for k, _ in keys["CDS"].most_common()),
                        f"{100*match_stop/ref_total:.1f}%" if cds else "",
                        f"{100*match_both/ref_total:.1f}%" if cds else "",
                        "yes" if fasta_sections else "no"))

    fasta_report(out, genomes)
    protein_check(out, genomes, seqs, table)
    recoding_report(out, genomes)
    out.write("## Summary\n\n| Caller | Genomes | CDS | Feature types (top 6) | CDS attribute keys | Same 3' end as Prodigal | Same both ends | ##FASTA |\n|---|---|---|---|---|---|---|---|\n")
    for row in summary:
        out.write("| " + " | ".join(str(x) for x in row) + " |\n")


if __name__ == "__main__":
    main()
