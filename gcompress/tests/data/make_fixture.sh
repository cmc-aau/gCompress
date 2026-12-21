#!/bin/bash
# Make the format fixture of tests/format.rs: a small archive whose genomes and gene files must
# decode to the digests in fixture.tsv, so that a change to the codec or the container that
# makes existing archives unreadable, or decode differently, fails a test (review U13).
#
# Run from gcompress/ with a release build of the gCompress whose format is to be pinned:
#     bash tests/data/make_fixture.sh
#     GCOMPRESS_FIXTURE_BLESS=1 cargo test --release --test format
# The first writes tests/data/fixture.gcz and tests/data/genes_input/; the second writes
# tests/data/fixture.tsv from what the archive decodes to, after checking each genome against
# its input file. Rerun both only for a deliberate format change.
#
# Inputs are cut from GTDB R232 genomes and edited so that the archive holds what the format
# must keep: a species pack and a pooled pack, a pack that references another (from an append),
# soft-masked bases, runs of N, IUPAC letters, a genome stored verbatim (irregular lines), a
# genome with CRLF line ends, a metadata table of every type with missing values, Prodigal's
# genes with scores (one genome CRLF: gene blob version 5) and Pyrodigal's (version 3).
set -euo pipefail
G=$PWD/target/release/gcompress
R=/srv/db/gtdb/genomes/ncbi/release232
PRODIGAL=../third_party/envs/prokka/bin/prodigal
PYRODIGAL=../third_party/envs/pyrodigal/bin/pyrodigal
D=$PWD/tests/data
W=$(mktemp -d)
P=$PWD
trap 'rm -rf "$W"' EXIT

/usr/bin/python3.12 -I - "$R" "$W" <<'EOF'
import gzip, sys, os
R, W = sys.argv[1], sys.argv[2]
def path(acc, asm):
    p = acc[:3], acc[4:7], acc[7:10], acc[10:13]
    return f"{R}/refseq/{p[0]}/{p[1]}/{p[2]}/{p[3]}/{acc}_{asm}/{acc}_{asm}_genomic.fna.gz"
def records(acc, asm):
    out, name, seq = [], None, []
    for line in gzip.open(path(acc, asm), "rt"):
        line = line.rstrip("\n")
        if line.startswith(">"):
            if name: out.append((name, "".join(seq)))
            name, seq = line[1:], []
        else:
            seq.append(line)
    out.append((name, "".join(seq)))
    return out
def fasta(recs, width=80, eol="\n"):
    s = []
    for name, seq in recs:
        s.append(">" + name + eol)
        s += [seq[i:i + width] + eol for i in range(0, len(seq), width)]
    return "".join(s)
def cut(recs, lens):
    return [(n, s[:l]) for (n, s), l in zip(recs, lens)]
ec = [("GCF_037287565.1", "ASM3728756v1"), ("GCF_029990605.1", "ASM2999060v1"), ("GCF_037094635.1", "ASM3709463v1")]
genomes = {}
for i, (acc, asm) in enumerate(ec):
    recs = cut(records(acc, asm), [60000, 8000])
    if i == 1:
        # soft-masked bases and a run of N
        n, s = recs[0]
        recs[0] = (n, s[:10000] + s[10000:10200].lower() + s[10200:30000] + "N" * 100 + s[30100:])
    genomes[acc] = fasta(recs)
hp = cut(records("GCF_000196755.1", "ASM19675v1"), [50000, 5000])
n, s = hp[0]
hp[0] = (n, s[:5000] + "R" + s[5001:7000] + "Y" + s[7001:9000] + "K" + s[9001:])
genomes["GCF_000196755.1"] = fasta(hp)
# the same bases again with irregular lines: stored verbatim
v = fasta(cut(hp, [20000]), width=61).split("\n")
v.insert(5, "ACGT")
genomes["GCF_900000001.1"] = "\n".join(v)
ms = cut(records("GCF_964307495.1", "EST-A-0026_Methanobrevibacter_A-smithii"), [40000])
genomes["GCF_964307495.1"] = fasta(ms, eol="\r\n")
taxa = {
    "GCF_037287565.1": "d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;f__Enterobacteriaceae;g__Escherichia;s__Escherichia coli",
    "GCF_000196755.1": "d__Bacteria;p__Campylobacterota;c__Campylobacteria;o__Campylobacterales;f__Helicobacteraceae;g__Helicobacter;s__Helicobacter pylori",
    "GCF_964307495.1": "d__Archaea;p__Methanobacteriota;c__Methanobacteria;o__Methanobacteriales;f__Methanobacteriaceae;g__Methanocatella;s__Methanocatella smithii",
}
taxa["GCF_029990605.1"] = taxa["GCF_037094635.1"] = taxa["GCF_037287565.1"]
taxa["GCF_900000001.1"] = taxa["GCF_000196755.1"]
os.makedirs(f"{W}/in")
with open(f"{W}/genomes.tsv", "w") as b, open(f"{W}/append.tsv", "w") as a:
    for acc, text in genomes.items():
        p = f"{W}/in/{acc}.fna"
        open(p, "w", newline="").write(text)
        line = f"{acc}\t{p}\t{taxa[acc]}\n"
        a.write(line)
        if acc != "GCF_037094635.1":
            b.write(line)
open(f"{W}/meta.tsv", "w").write(
    "accession\tcompleteness\tcontigs\tcollected\tis_rep\tcountry\n"
    "GCF_037287565.1\t99.5\t2\t2020-01-02\tt\tDenmark\n"
    "GCF_029990605.1\t97.25\t2\t2019-12-31\tf\t\n"
    "GCF_000196755.1\t100\t2\t\tt\tUSA\n"
    "GCF_900000001.1\tNA\t1\t2001-06-30\tf\tnone\n"
    "GCF_964307495.1\t88\t1\t1999-01-01\tt\tEstonia\n")
EOF

# from the work directory, so that the catalogue records file names, not temporary paths
cd $W
rm -f $D/fixture.gcz
$G build -q -g genomes.tsv -o $D/fixture.gcz --min-pack-bases 100000 --table meta=meta.tsv
$G append -q $D/fixture.gcz -g append.tsv

: > $W/prodigal.tsv
for acc in GCF_037287565.1 GCF_029990605.1 GCF_037094635.1 GCF_000196755.1 GCF_964307495.1; do
    $P/$PRODIGAL -q -i $W/in/$acc.fna -f gff -o $W/$acc.gff -d $W/$acc.ffn -a $W/$acc.faa
    printf '%s\t%s\t\t%s\t%s\n' $acc $W/$acc.gff $W/$acc.ffn $W/$acc.faa >> $W/prodigal.tsv
done
$G genes add -q $D/fixture.gcz prodigal prodigal.tsv --gene-scores
$P/$PYRODIGAL -i $W/in/GCF_000196755.1.fna -f gff -o $W/pyro.gff -d $W/pyro.ffn -a $W/pyro.faa 2>/dev/null
printf 'GCF_000196755.1\t%s\t\t%s\t%s\n' $W/pyro.gff $W/pyro.ffn $W/pyro.faa > $W/pyro.tsv
$G genes add -q $D/fixture.gcz pyrodigal pyro.tsv
$G verify -q $D/fixture.gcz

# inputs of the genes command-line test (tests/cli.rs): one genome and Prodigal's files
mkdir -p $D/genes_input
for f in GCF_037287565.1.fna GCF_037287565.1.gff GCF_037287565.1.ffn GCF_037287565.1.faa; do
    src=$W/$f
    [ -e "$src" ] || src=$W/in/$f
    gzip -9n < "$src" > $D/genes_input/$f.gz
done
# the input files' MD5s, for the bless run to check the archive against
(cd $W/in && md5sum *.fna) > $D/fixture_inputs.md5
$G info $D/fixture.gcz 2>/dev/null | sed -n '2p;/^Packs/,/^$/p'
ls -l $D/fixture.gcz
