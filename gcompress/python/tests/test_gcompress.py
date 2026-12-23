"""Checks of the gcompress Python module against the command-line tool.

    python tests/test_gcompress.py [ARCHIVE GCOMPRESS_BINARY]

ARCHIVE is any gCompress archive; the binary is used to produce the expected output. Without
arguments the crate's fixture (tests/data/fixture.gcz) and target/release/gcompress are used.
`GCOMPRESS_PYTHON=python cargo test --release --test python` runs this from cargo.
"""
import ast
import hashlib
import inspect
import os
import shutil
import signal
import subprocess
import sys
import tempfile
import threading
import time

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

    # a genome with contigs (one stored verbatim has none), for the contig and region checks
    at = next((i for i, e in enumerate(entries) if e[3] > 0), 0)
    first, taxonomy = entries[at][0], entries[at][1]
    verbatim = [e[0] for e in entries if e[3] == 0]
    if verbatim:
        try:
            ar.contigs(verbatim[0])
        except ValueError:
            pass
        else:
            raise AssertionError("a genome stored verbatim has no contigs")
    assert first in ar and "GCF_999999999.9" not in ar
    assert ar.taxonomy(first) == taxonomy
    fasta = ar.get(first)
    assert hashlib.md5(fasta).hexdigest() == entries[at][5]
    assert fasta == cli(binary, "extract", path, "--genome", first, "-c")
    assert ar.get(" " + first + "\n") == fasta, "spaces around an accession are not part of it"
    assert "RS_" + first not in ar, "an accession is the whole name"
    for call in (lambda: ar.get("GCF_999999999.9"), lambda: ar.taxonomy("nope"), lambda: ar.genomes(accessions=["nope"]), lambda: ar.contigs("nope"), lambda: ar.accessions(taxon="g__No_such_genus"), lambda: ar.genomes(taxon="s__No such")):
        try:
            call()
        except KeyError:
            pass
        else:
            raise AssertionError("a missing accession or taxon must raise KeyError")
    # an empty accession is a miss like any other, not one to pass over
    for call in (lambda: ar.genomes(accessions=[first, ""]), lambda: ar.gene_files([" "]), lambda: ar.iter_gene_files([""], set=next(iter(ar.gene_sets), None)), lambda: ar.fetch_regions([(" ", "c1", 1, 2)])):
        try:
            call()
        except KeyError:
            pass
        else:
            raise AssertionError("an empty accession must raise KeyError")
    # what a miss may have meant: another version of the accession, the taxon in another case
    base = first.rsplit(".", 1)[0]
    try:
        ar.get(base)
    except KeyError as e:
        assert f"did you mean '{first}'" in str(e), e
    else:
        raise AssertionError("an accession without its version is not in the archive")
    try:
        ar.accessions(taxon=taxonomy.split(";")[-1].lower())
    except KeyError as e:
        assert "did you mean" in str(e), e
    else:
        if taxonomy.split(";")[-1] != taxonomy.split(";")[-1].lower():
            raise AssertionError("a taxon in the wrong case matches nothing")
    try:
        ar.genomes(accessions=first)
    except TypeError:
        pass
    else:
        raise AssertionError("accessions= must not take one str")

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
    assert sorted(a for a, _, _ in ar.genomes(accessions=set(some))) == sorted(some)
    assert sorted(a for a, _, _ in ar.genomes(accessions=(a for a in some))) == sorted(some)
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
    # many regions at once: as one at a time, in order
    assert ar.fetch_regions([(first, name, a, b), (first, name)]) == [whole[a - 1 : b], whole]
    for bad in ([(first, name, 0, 5)], [(first, name, 5)], [(first, "no such contig")]):
        try:
            ar.fetch_regions(bad)
        except ValueError:
            pass
        else:
            raise AssertionError("a bad region must raise ValueError")
    for missing in (lambda: ar.fetch("no such accession", name), lambda: ar.fetch_regions([(first, name), ("no such accession", name)])):
        try:
            missing()
        except KeyError:
            pass
        else:
            raise AssertionError("a missing accession must raise KeyError")
    check_genes(ar, path, binary)
    check_tables(ar, path, binary)
    check_representatives(ar, path, binary)
    check_type_hints()
    try:
        gcompress.Archive(path + ".missing")
    except OSError:
        pass
    else:
        raise AssertionError("a missing file must raise OSError")
    check_close(path, first)
    print(f"ok: {len(ar)} genomes, {len(in_species)} in {species}, {len(contigs)} contigs in {first}")


def check_close(path, first):
    """`with` and close(): a closed archive refuses every call; an iterator already made runs on."""
    with gcompress.Archive(path) as ar:
        assert first in ar
        it = ar.genomes()
    assert "closed" in repr(ar)
    for call in (lambda: len(ar), lambda: ar.get(first), lambda: first in ar, lambda: ar.accessions(), lambda: ar.tables, lambda: ar.sql("SELECT 1")):
        try:
            call()
        except ValueError as e:
            assert "closed" in str(e), e
        else:
            raise AssertionError("a closed archive must raise ValueError")
    assert sum(1 for _ in it) > 0
    ar.close()
    try:
        with ar:
            pass
    except ValueError:
        pass
    else:
        raise AssertionError("a closed archive cannot be entered again")


def check_representatives(ar, path, binary):
    """`representatives=True`, on this archive and on a copy that marks some or none."""

    def refused(archive):
        for call in (lambda: archive.accessions(representatives=True), lambda: archive.entries(representatives=True), lambda: archive.genomes(representatives=True)):
            try:
                call()
            except ValueError as e:
                assert "does not say which genomes are representatives" in str(e), e
            else:
                raise AssertionError("an archive that marks no representatives must raise ValueError")

    def selected(archive, reps, taxon):
        assert archive.has_representatives
        assert archive.accessions(representatives=True) == [a for a in archive.accessions() if a in reps]
        assert archive.entries(representatives=True) == [e for e in archive.entries() if e[0] in reps]
        of_taxon = [a for a in archive.accessions(taxon=taxon) if a in reps]
        assert archive.accessions(taxon=taxon, representatives=True) == of_taxon
        assert archive.entries(taxon=taxon, representatives=True) == [e for e in archive.entries(taxon=taxon) if e[0] in reps]
        assert sorted(a for a, _, _ in archive.genomes(taxon=taxon, representatives=True)) == sorted(of_taxon)
        assert sorted(a for a, _, _ in archive.genomes(accessions=reps[:1], where="fasta_bytes > 0", representatives=True)) == reps[:1]
        assert archive.accessions(where="bases < 0", representatives=True) == []

    if ar.has_representatives:
        reps = cli(binary, "list", path, "--representatives").decode().split()
        selected(ar, reps, ar.taxonomy(reps[0]).split(";")[-1])
        return
    refused(ar)
    if len(ar) > 1000:
        return
    with tempfile.TemporaryDirectory() as d:
        copy, listed = os.path.join(d, "copy.gcz"), os.path.join(d, "reps.txt")
        shutil.copyfile(path, copy)
        reps = ar.accessions()[::2]
        with open(listed, "w") as f:
            f.write("\n".join(reps))
        cli(binary, "append", copy, "--representatives", listed)
        with gcompress.Archive(copy) as marked:
            selected(marked, reps, ar.taxonomy(reps[0]).split(";")[-1])


def check_type_hints():
    """gcompress.pyi has the module's classes, methods, properties and arguments, and no others."""
    pyi = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "gcompress.pyi")
    with open(pyi) as f:
        body = ast.parse(f.read()).body

    def arguments(f):
        a = f.args
        names = [x.arg for x in a.posonlyargs + a.args if x.arg not in ("self", "cls")]
        return names, [ast.literal_eval(d) for d in a.defaults]

    def real(obj):
        ps = [p for p in inspect.signature(obj).parameters.values() if p.name != "self" and p.kind != p.VAR_POSITIONAL]
        return [p.name for p in ps], [p.default for p in ps if p.default is not p.empty]

    functions = {f.name: f for f in body if isinstance(f, ast.FunctionDef)}
    classes = {c.name: c for c in body if isinstance(c, ast.ClassDef)}
    public = {n for n in dir(gcompress) if not n.startswith("_") and n != "gcompress"}
    assert public == set(functions) | set(classes), (public, set(functions) | set(classes))
    for name, f in functions.items():
        assert arguments(f) == real(getattr(gcompress, name)), name
    for name, c in classes.items():
        cls = getattr(gcompress, name)
        hinted = {f.name: f for f in c.body if isinstance(f, ast.FunctionDef)}
        own = {n for n in vars(cls) if not n.startswith("__")}
        assert own == {n for n in hinted if not n.startswith("__")}, (name, own, set(hinted))
        for n, f in hinted.items():
            assert hasattr(cls, n), (name, n)
            is_property = any(isinstance(x, ast.Name) and x.id == "property" for x in f.decorator_list)
            assert is_property == inspect.isdatadescriptor(vars(cls).get(n)), (name, n)
            if not is_property and not n.startswith("__"):
                assert arguments(f) == real(getattr(cls, n)), (name, n, arguments(f), real(getattr(cls, n)))
        if "__new__" in hinted:
            assert arguments(hinted["__new__"]) == real(cls), name


def check_genes(ar, path, binary):
    """The batch gene call gives what the single one and the command line give."""
    for gene_set in ar.gene_sets:
        accs = ar.accessions()[:40]
        batch = ar.gene_files(accs, "gff", set=gene_set)
        assert batch, f"no genes among the first genomes of set {gene_set}"
        for acc in list(batch)[:5]:
            assert batch[acc] == ar.gene_file(acc, "gff", set=gene_set)
            out = cli(binary, "extract", path, "--genome", acc, "--set", gene_set, "--files", "gff", "-c", "-q").decode()
            assert batch[acc] == out
        # one at a time: each once, whatever the kind and the selection
        for kind in ("gff", "genes", "proteins"):
            one_by_one = list(ar.iter_gene_files(accs + accs[:1], kind, set=gene_set, verify=True))
            assert len(one_by_one) == len(batch) and dict(one_by_one) == ar.gene_files(accs, kind, set=gene_set)
        acc = next(iter(batch))
        species = ar.taxonomy(acc).split(";")[-1]
        for select in ({"taxon": species}, {"where": f"accession = '{acc}'"}, {"taxon": species, "where": "fasta_bytes < 0"}):
            chosen = ar.accessions(**select)
            if len(chosen) <= 1000:
                assert dict(ar.iter_gene_files(set=gene_set, **select)) == ar.gene_files(chosen, set=gene_set), select
        it = ar.iter_gene_files(set=gene_set)  # everything; stop early
        assert next(it)[1].startswith(">")
        del it
        few = list(batch)[:5]
        if ";gc_cont=" in batch[few[0]]:
            assert set(ar.gene_files(few, "gff", set=gene_set, caller_gc=True)) == set(few)
        else:
            # only Prodigal's files have the caller's GC
            for call in (lambda: ar.gene_files(few, "gff", set=gene_set, caller_gc=True), lambda: ar.gene_file(few[0], "gff", set=gene_set, caller_gc=True), lambda: ar.iter_gene_files(few, "gff", set=gene_set, caller_gc=True)):
                try:
                    call()
                except ValueError:
                    pass
                else:
                    raise AssertionError("caller_gc must raise ValueError for a set that is not Prodigal's")
        for call in (lambda: ar.iter_gene_files(kind="protein", set=gene_set), lambda: ar.gene_files(accs, "protein", set=gene_set), lambda: ar.gene_file(accs[0], "protein", set=gene_set)):
            try:
                call()
            except ValueError:
                pass
            else:
                raise AssertionError("an unknown kind must raise ValueError")
    if not ar.gene_sets:
        try:
            ar.iter_gene_files()
        except RuntimeError as e:
            assert "holds no genes" in str(e), e
        else:
            raise AssertionError("an archive without genes must raise RuntimeError")
        return
    for call in (lambda: ar.gene_files(["no such accession"], set=ar.gene_sets[0]), lambda: ar.iter_gene_files(["no such accession"], set=ar.gene_sets[0])):
        try:
            call()
        except KeyError:
            pass
        else:
            raise AssertionError("a missing accession must raise KeyError")


def check_tables(ar, path, binary):
    """Tables, `where` and `sql` against `table export`, `list --where` and `gcompress sql`."""
    names = cli(binary, "table", "schema", path).decode().splitlines()[1:]
    assert ar.tables == [n.split("\t")[0] for n in names]
    for name in ar.tables:
        t = ar.table(name)
        rows = [line.split("\t") for line in cli(binary, "table", "export", path, name).decode().splitlines()]
        assert t.columns == rows[0] and len(t) == len(rows) - 1
        d = t.to_dict()
        for k, col in enumerate(t.columns):
            values, cells = d[col], [r[k] for r in rows[1:]]
            assert values == t[col]
            for v, c in zip(values, cells):
                if v is None:
                    assert c == "", (col, c)
                elif isinstance(v, bool):
                    assert c in ("t", "f", "true", "false", "True", "False", "TRUE", "FALSE", "yes", "no", "Yes", "No", "YES", "NO"), (col, c)
                elif isinstance(v, (int, float)):
                    assert float(c) == v, (col, c, v)
                else:
                    assert c == v.replace("\t", " ").replace("\n", " ").replace("\r", " "), (col, c, v)
        assert d == t.to_dict(t.columns)
        try:
            t["no such column"]
        except KeyError:
            pass
        else:
            raise AssertionError("a missing column must raise KeyError")
    expr = "bases > 0 AND contigs >= 1"
    want = cli(binary, "list", path, "--where", expr).decode().split()
    assert ar.accessions(where=expr) == want
    assert sorted(a for a, _, _ in ar.genomes(where=expr)) == sorted(want)
    q = "SELECT genus, count(*) AS n, sum(bases) FROM genomes GROUP BY genus ORDER BY n DESC, genus"
    r = ar.sql(q)
    lines = cli(binary, "sql", path, q).decode().splitlines()
    assert r.columns == lines[0].split("\t") and len(r) == len(lines) - 1
    assert ["\t".join(map(str, row)) for row in zip(*(r[c] for c in r.columns))] == lines[1:]
    try:
        ar.sql("WITH RECURSIVE c(x) AS (SELECT 1 UNION ALL SELECT x+1 FROM c) SELECT count(*) FROM c", timeout=0.2)
    except ValueError as e:
        assert "time limit" in str(e), e
    else:
        raise AssertionError("a query past its timeout must raise ValueError")
    for bad in ("SELECT nothing FROM genomes", "DELETE FROM genomes", "SELECT 1; SELECT 2"):
        try:
            ar.sql(bad)
        except ValueError:
            pass
        else:
            raise AssertionError(f"{bad!r} must raise ValueError")
    # columns of one name are told apart, so a dict or a data frame keeps them all
    r = ar.sql("SELECT accession, bases AS accession, genus FROM genomes LIMIT 1")
    assert r.columns == ["accession", "accession_2", "genus"] and len(r.to_dict()) == 3, r.columns
    # the memory limit of one archive does not outlast it
    big = "WITH RECURSIVE c(x) AS (SELECT 1 UNION ALL SELECT x+1 FROM c WHERE x < 400000) SELECT count(DISTINCT x * 7919) FROM c"
    with gcompress.Archive(path, max_memory=4 * 2**20) as small:
        try:
            small.sql(big)
        except ValueError:
            pass
        else:
            raise AssertionError("a query past the memory budget must raise ValueError")
    with gcompress.Archive(path, max_memory=0) as free:
        assert free.sql(big).to_dict() and len(free.sql(big)) == 1
    # an iterator's threads do not follow a fork: the child is told so and does not hang
    it = ar.genomes()
    pid = os.fork()
    if pid == 0:
        try:
            next(it)
        except RuntimeError:
            os._exit(0)
        os._exit(1)
    assert os.waitpid(pid, 0)[1] == 0, "a genomes() iterator used after a fork must raise RuntimeError"
    # Ctrl-C stops a query, and the module works on
    forever = "WITH RECURSIVE c(x) AS (SELECT 1 UNION ALL SELECT x+1 FROM c) SELECT count(*) FROM c"
    # a shell starts background jobs with SIGINT ignored
    signal.signal(signal.SIGINT, signal.default_int_handler)
    timer = threading.Timer(0.3, os.kill, (os.getpid(), signal.SIGINT))
    timer.start()
    try:
        ar.sql(forever, timeout=30)
    except KeyboardInterrupt:
        pass
    else:
        raise AssertionError("Ctrl-C must stop a query")
    timer.join()
    assert ar.accessions(where=expr) == want
    # close() while another thread is in a call: the call ends as it would have
    other, got = gcompress.Archive(path), []

    def slow():
        try:
            other.sql(forever, timeout=1)
        except ValueError as e:
            got.append(str(e))

    thread = threading.Thread(target=slow)
    thread.start()
    time.sleep(0.3)
    other.close()
    try:
        len(other)
    except ValueError:
        pass
    else:
        raise AssertionError("a closed archive must raise ValueError")
    thread.join()
    assert len(got) == 1 and "time limit" in got[0], got
    print(f"ok: tables {', '.join(ar.tables) or '(none)'}; {len(want)} genomes for --where")


if __name__ == "__main__":
    if len(sys.argv) == 3:
        main(sys.argv[1], sys.argv[2])
    else:
        crate = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")
        main(os.path.join(crate, "tests", "data", "fixture.gcz"), os.path.join(crate, "target", "release", "gcompress"))
