"""Checks of the gcompress Python module against the command-line tool.

    python tests/test_gcompress.py ARCHIVE GCOMPRESS_BINARY

ARCHIVE is any gCompress archive; the binary is used to produce the expected output.
"""
import hashlib
import subprocess
import sys

import gcompress


def cli(binary, *args):
    return subprocess.run([binary, *args], check=True, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL).stdout


def main(path, binary):
    ar = gcompress.Archive(path)
    listed = cli(binary, "list", path, "--columns", "accession,taxonomy,fasta_bytes,contigs,bases,md5", "--no-header").decode().splitlines()
    entries = ar.entries()
    assert len(ar) == len(listed) == len(entries)
    assert ["\t".join(map(str, e)) for e in entries] == listed
    assert ar.accessions() == [e[0] for e in entries]
    assert repr(ar).startswith("gcompress.Archive(")
    assert isinstance(ar.metadata, dict)

    first, taxonomy = entries[0][0], entries[0][1]
    assert first in ar and "GCF_999999999.9" not in ar
    assert ar.taxonomy(first) == taxonomy
    fasta = ar.get(first)
    assert hashlib.md5(fasta).hexdigest() == entries[0][5]
    assert fasta == cli(binary, "extract", path, "--genome", first, "-c")
    assert ar.get("RS_" + first) == fasta, "GTDB prefixes are accepted"
    for call in (lambda: ar.get("GCF_999999999.9"), lambda: ar.taxonomy("nope"), lambda: ar.genomes(accessions=["nope"]), lambda: ar.contigs("nope")):
        try:
            call()
        except KeyError:
            pass
        else:
            raise AssertionError("a missing accession must raise KeyError")

    # a taxon: every genome once, each with the MD5 the catalogue records
    species = taxonomy.split(";")[-1]
    in_species = ar.accessions(taxon=species)
    assert in_species == [e[0] for e in ar.entries(taxon=species)] and first in in_species
    md5 = {e[0]: e[5] for e in entries}
    seen = set()
    for accession, tax, data in ar.genomes(taxon=species, verify=True):
        assert tax == taxonomy and hashlib.md5(data).hexdigest() == md5[accession]
        seen.add(accession)
    assert seen == set(in_species)
    some = [e[0] for e in entries[:: max(1, len(entries) // 7)]]
    assert sorted(a for a, _, _ in ar.genomes(accessions=some + some[:1])) == sorted(some)
    it = ar.genomes()  # everything; stop early
    assert next(it)[0] in md5
    del it

    # contigs and regions
    contigs = ar.contigs(first)
    expected = [line.split("\t") for line in cli(binary, "list", path, "--contigs", "--no-header", "--genome", first).decode().splitlines()]
    assert [[first, name, str(length), desc] for name, length, desc in contigs] == expected
    name, length, _ = contigs[0]
    records = fasta.decode().split(">")[1:]
    whole = "".join(records[0].split("\n")[1:])
    assert len(whole) == length and ar.fetch(first, name) == whole
    a, b = max(1, length // 3), max(1, length // 3) + min(99, length - max(1, length // 3))
    assert ar.fetch(first, name, a, b) == whole[a - 1 : b]
    for bad in (lambda: ar.fetch(first, name, 0, 5), lambda: ar.fetch(first, name, 5), lambda: ar.fetch(first, "no such contig"), lambda: ar.fetch(first, name, length, length + 1)):
        try:
            bad()
        except ValueError:
            pass
        else:
            raise AssertionError("a bad region must raise ValueError")
    try:
        gcompress.Archive(path + ".missing")
    except OSError:
        pass
    else:
        raise AssertionError("a missing file must raise OSError")
    print(f"ok: {len(ar)} genomes, {len(in_species)} in {species}, {len(contigs)} contigs in {first}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
