# gcompress

A Rust CLI and library for compressing large collections of genome assemblies (GTDB) into a single,
taxonomy-aware archive. The container, catalogue, taxonomy-driven packing, byte-exact FASTA round trip,
parallel extraction and all query paths work. Sequence data is compressed by default with **gseq**: a
reference matcher with spaced seeds (forward, reverse-complement, rep/near/far matches over everything earlier in the
pack), *jumps* that align the literal predictor to divergent homologues, arithmetic-coded tokens and a context-mixing
literal coder. It is 9–12% smaller than MBGC `-m 3` on pooled species representatives and on a single species, and
decodes at ~20 MB/s/thread on all-literal packs and ~370 MB/s/thread on redundant species packs. `--seq-codec zstd`
keeps the fast zstd-long codec (≈ 45% larger). `extract` of a few genomes decodes only as far as needed. `build --anchors N`
makes each genome decodable from the pack's first N genomes plus itself, which is faster for single genomes but much larger
in species packs. The full GTDB R232 (901,341 genomes, 3.28 TB) compresses to 133.4 GB (24.6×) and
decodes at 3.1 GB/s on 48 threads. See `../docs/DESIGN.md` §4.4, §11–§13.

## Build

```bash
cargo build --release      # binary: target/release/gcompress
cargo test --release
```

## Usage

```bash
# genomes.tsv: accession <TAB> path/to/genome.fna[.gz] <TAB> GTDB taxonomy [<TAB> genome size bp]
# recommended: order species by the GTDB tree and genomes of big species by MinHash similarity
gcompress order -g genomes.tsv -o order.txt --tree bac120_r232.tree.gz --tree ar53_r232.tree.gz \
    --min-species-bases 2000000000
gcompress -t 48 build -g genomes.tsv --order order.txt -o gtdb.gcz --verify   # --verify: decode each pack after encoding it
gcompress build -g genomes.tsv --order order.txt --representatives reps.txt -o gtdb.gcz   # representatives at the front of their packs
gcompress build -g genomes.tsv -o gtdb.gcz --dry-run          # print the packing plan only

# update to a new release in place: add new genomes, take the new taxonomy, drop withdrawn genomes.
# New packs reference the old pack of their nearest relatives (order.txt from `order` on the new
# release); the result is within ~0.2% of a fresh build.
gcompress -t 48 append gtdb.gcz -g r233_genomes.tsv --order order.txt --prune --verify
gcompress append gtdb.gcz -g r233_genomes.tsv --prune --dry-run > changes.tsv  # list what would change; writes nothing
gcompress repair gtdb.gcz                                      # only after a killed append: drop its unfinished tail

gcompress -t 64 extract gtdb.gcz --all -O out/                 # one <accession>.fna per genome
gcompress extract gtdb.gcz --all --gzip 6 -O out/              # ... as .fna.gz
gcompress extract gtdb.gcz --all -O out/ --nested              # out/GCF/000/005/845/GCF_000005845.2.fna
gcompress extract gtdb.gcz --taxon g__Escherichia -c > esch.fna
gcompress extract gtdb.gcz --taxon g__Escherichia -c --gzip 6 > esch.fna.gz   # one gzip member per genome
gcompress extract gtdb.gcz --taxon g__Escherichia --tar | tar -xf - -C out/   # tar stream, one member per genome
gcompress extract gtdb.gcz --taxon g__Escherichia -c --tag-headers > esch.fna # ">GCF_000005845.2|NC_000913.3 ..."
gcompress extract gtdb.gcz --genome GCF_000005845.2 -c
gcompress extract gtdb.gcz --list accessions.txt -O out/ --verify
gcompress extract gtdb.gcz --all --null                        # decode throughput test

gcompress info  gtdb.gcz                                       # one-screen summary (below)
gcompress list  gtdb.gcz --taxon "s__Escherichia coli" --long
gcompress list  gtdb.gcz --genome GCF_000005845.2 --contigs    # accession, sequence name, length, description
gcompress extract gtdb.gcz --region GCF_000005845.2:NC_000913.3:1000001-1001000   # part of a contig, as FASTA
gcompress extract gtdb.gcz --region GCF_000005845.2:NC_000913.3 --regions more.txt --tag-headers
gcompress taxa  gtdb.gcz -r g                                  # genomes and packs per genus
gcompress stats gtdb.gcz                                       # key/value lines, per-stream sizes, full parameters
gcompress verify gtdb.gcz                                      # decode everything, check MD5s
```

Taxon queries match one rank exactly (`g__Escherichia`, `s__Escherichia coli`) or a `;`-separated
prefix of the full taxonomy string. Accessions may carry GTDB's `RS_`/`GB_` prefixes.
A requested accession that is missing, or a taxon with no genomes, gives a warning and exit code 1;
whatever else was selected is still extracted. List files (`--list`, `--remove`, `--order`) hold
one accession per line in the first tab-separated column; blank lines and lines starting with `#`
are skipped. An `append` with nothing to add, remove or reclassify leaves the archive untouched.

Removing a genome only drops it from the catalogue; its bytes stay in its pack. If the genome is
in a later `append` table again and its file still has the same content (length and MD5),
`append` restores it: it is listed again in its old pack and nothing is encoded. So a `--prune`
with the wrong table is undone by an `append` with the right one, at the cost of one catalogue.
A genome whose file has changed is encoded as new. With `--verify`, each restored genome is
decoded from its pack and checked first.

`extract -O` puts every file in one directory, which is 901,341 files for all of GTDB R232.
`--nested` files each genome under directories made from its accession, as on the NCBI genomes
FTP site (`GCF_000005845.2` goes to `GCF/000/005/845/`), so no directory holds more than a
thousand assemblies. An accession of any other form stays at the top of the output directory.
With `--tar`, `--nested` gives the members the same paths, so `tar -x` recreates the layout.

`append --dry-run` plans the update and stops. It prints one tab-separated line per genome:
`add` with its taxonomy, the pack it would go to and that pack's reference pack; `restore` with
its taxonomy and the pack it is still in; `remove` with its taxonomy; `reclassify` with the old
and the new taxonomy. The input files and pack sizes are
checked as for a real run, and the archive is opened read-only.

### Contigs and regions

`list --contigs` prints one tab-separated line per contig of the selected genomes: accession,
sequence name (the header line up to its first space or tab), length, and the rest of the header
line. It reads only the start of each pack and decodes no sequence: 128 million contigs for all
of GTDB R232 take 15 s.

`extract --region ACCESSION:CONTIG` writes one contig to stdout exactly as it is in the genome's
file, and `ACCESSION:CONTIG:FROM-TO` a part of one, counted from 1 with both ends included, under
the header `>CONTIG:FROM-TO` and wrapped at the file's line width. `--region` may be repeated and
`--regions FILE` holds one region per line; the output keeps the order asked for, and
`--tag-headers` puts the accession in front of each name. A region that cannot be found
(unknown accession or contig, a range outside the contig) is reported, the others are still
written, and the exit code is 1. A region costs about what extracting its genome costs: the
sequence before it in the pack has to be decoded either way, and only the output is smaller.

### Query speed and pack order

A genome is decoded by decoding its pack from the start up to the genome's end, so genomes at the
front of a pack are the fastest to fetch, and a query for several genomes of a pack stops at the
last of them. `build --representatives FILE` (and `append`) takes the accessions of the species
representatives and puts them at the front of their packs: the representative leads a pack of
its own species, and all the representatives of a pooled pack come before its other genomes.
GTDB lists the representatives in its metadata files (`gtdb_representative`).

On a 14,392-genome test archive this made the file 0.07% larger. A representative of a species
with packs of its own went from 0.13–5.5 s to 0.09–0.13 s. A representative in a pooled pack
gains little (8% on average), because what is ahead of it is now the other representatives,
which are the slow part of such a pack to decode. Extracting all 1,516 representatives took a
quarter less CPU time and half the memory.

### What is in an archive

`gcompress info` reads only the catalogue (0.4 s for all of GTDB R232):

```text
Archive        r232.gcz
Created        2026-12-18T04:00:10Z, by gcompress 0.1.0 (container v1, catalogue v1)
Build          min_pack_bases=200000000 max_pack_bases=2000000000 seq_codec=gseq anchors=0 MatchParams {…} order=r232_order.txt

Genomes        901,341 (Archaea 22,343, Bacteria 878,998)
Taxa           2 domains, 197 phyla, 645 classes, 2,351 orders, 6,747 families, 37,503 genera, 199,923 species
Largest        s__Escherichia coli (36,408), s__Klebsiella pneumoniae (28,487), s__Salmonella enterica (21,527)
Sequence       3.23 Tbp (128,195,961 contigs)
FASTA          3.28 TB
Archive        133.43 GB (24.6x smaller, 0.331 bits per base, 148.03 kB per genome)

Packs          8,946 (median 13.57 MB, largest 43.11 MB)
  one species  2,032 packs, 452,813 genomes, 1.86 TB -> 12.19 GB (152.6x)
  pooled       6,914 packs, 448,528 genomes, 1.42 TB -> 121.21 GB (11.7x)

Unused         none
```

After `append`, it adds one `Append` line per update, the number of packs that reference another
pack, and what `Unused` is made of: packs whose genomes were all removed (exact), the removed
genomes' share of packs that still hold others (an estimate, by FASTA size), and the catalogues of
earlier versions (exact). It also reports a stale tail left by an interrupted append.

### Keeping genomes apart in a stream

`extract -c` concatenates genomes, in no fixed order, with nothing to mark where one ends. Two
options keep them apart:

* `--tar` writes a tar stream to stdout with one `<accession>.fna` member per genome
  (`<accession>.fna.gz` with `--gzip`), byte for byte what `-O` would write. Any tar reader can
  consume it as it arrives:

  ```python
  import subprocess, tarfile
  p = subprocess.Popen(["gcompress", "extract", "gtdb.gcz", "--taxon", "g__Escherichia", "--tar"], stdout=subprocess.PIPE)
  with tarfile.open(fileobj=p.stdout, mode="r|") as tar:
      for member in tar:                       # member.name is "<accession>.fna"
          fasta = tar.extractfile(member).read()
  if p.wait() != 0:
      raise RuntimeError("gcompress failed")
  ```

  If a genome cannot be decoded, the stream ends with a member named `EXTRACT_FAILED` whose bytes
  are missing, so `tar` and `tarfile` fail with an unexpected-end-of-archive error instead of
  returning some of the genomes as if they were all.
* `--tag-headers[=SEP]` puts the accession and a separator (default `|`) in front of every
  sequence name, for tools that read FASTA: `>NC_000913.3 ...` becomes
  `>GCF_000005845.2|NC_000913.3 ...`. It applies to `-c`, `--tar` and `-O` alike. The output is
  then no longer the stored file byte for byte (`--verify` still checks the stored bytes).

## Format (v1)

```
superblock 16 B  "GCZARCH1" | u32 version | u32 reserved
packs            decodable on their own, or after one reference pack; offsets in the catalogue
catalogue        zstd(genome table, taxonomy strings, pack table [+ reference pack per pack: v2])
footer 40 B      "GCZFOOT1" | catalogue offset | length | xxh3 | u32 version | u32 reserved
```

A **pack** holds the genomes of one species, or of several small, taxonomically adjacent species
(pooled until `--min-pack-bases`; large species are split at `--max-pack-bases`). Each pack stores
five separately compressed streams:

| stream | contents |
|---|---|
| `dir` | per genome: mode, record count, line width, width exceptions, final-newline flag |
| `hdr` | header lines |
| `len` | record lengths |
| `seq` | residues with newlines removed (case and IUPAC kept); codec `gseq` (id 2) or zstd (id 1) |
| `raw` | files that are not regular FASTA, stored verbatim |

`gseq` payload: `"GSQ3"`, residue/symbol counts, minimum match lengths, literal-model sizes, anchor end,
block table (symbols and coded bytes per block), zstd(exception runs + lowercase runs), then one arithmetic-coded
token stream per block. Decoding needs no index. `"GSQ4"` adds the length and xxh3 of a reference prefix:
the symbols of another pack that matches may point into, used by packs added with `append`.
`append` writes new packs, a new catalogue and footer after the old end of file; a catalogue that
lists reference packs is version 2, otherwise version 1.
The dev command `gcompress codec-bench <list>` codes a list of FASTA files as one pack and prints
size, speed and a bit budget.

Every genome is checked with `render(parse(x)) == x` before it is stored structurally, and its MD5
is kept in the catalogue. Packs and the catalogue carry xxh3 checksums.

Safety of the files themselves:

* `build` writes to `<output>.tmp` and renames it when complete, refuses to replace an existing
  archive without `--force`, and checks that every input file exists before it starts. A failed
  build leaves no partial archive and never damages an earlier one.
* `build --verify` and `append --verify` decode every pack right after encoding it and compare
  each genome's size and MD5 with its input.
* `append` locks the archive, so a second concurrent append fails instead of interleaving. A
  catalogue always ends where its footer begins, and the old footer stays in the file, so an append
  that is killed leaves an archive that still opens (with a warning) as it was before; the next
  `append` or `gcompress repair` removes the unfinished tail.
* `extract -O` writes each file as `.<name>.<pid>.tmp` and renames it when complete, so a file
  with its final name is never partial, even if the run is killed. A killed run can leave the
  hidden temporary files that were being written (at most one per thread); a failed write
  removes its own.
* Accessions are used as output file names and must not contain `/`, `\`, whitespace or control
  characters; `build` and `extract -O` reject any that do.
* A pack holds fewer than 2^32 bases (its sequence is one stream with 32-bit positions), so
  `--max-pack-bases` is capped at 4,000,000,000 and `build` and `append` refuse, before reading
  any input, a plan with a pack over the limit: in practice a single genome of more than
  4.29 Gbp. Genome sizes come from the fourth column of the table, else from the file size, else
  for `.gz` from the length in the gzip trailer.
* The readers treat every length in a file as untrusted: a damaged or hand-made archive gives an
  error, not a panic or a huge allocation. `tests/hostile.rs` holds the cases and a mutation fuzz;
  for a longer run, `GCOMPRESS_FUZZ_ITERS=20000 cargo test --test hostile mutation_fuzz` (a debug
  build, so that arithmetic overflow is caught too; `GCOMPRESS_FUZZ_SEED` changes the mutations).

## Library

```rust
let ar = gcompress::archive::Archive::open(path)?;
let ids = ar.catalog.genomes_in_taxon("g__Escherichia");
// the callback runs on many threads, in no particular order; `fasta_bytes` is a `&mut Vec<u8>`
// that may be taken (`std::mem::take`) to pass it on without a copy
ar.par_for_each(&ids, /*verify=*/false, |genome, fasta_bytes| { /* ... */ Ok(()) })?;

// contig names and lengths of one genome, without decoding sequence
let g = &ar.catalog.genomes[ids[0] as usize];
let index = ar.read_pack_index(g.pack)?;
for contig in index.contigs(g.index as usize)?.unwrap_or_default() { /* contig.name(), contig.len */ }
// parts of contigs; one result per region
let regions = ["GCF_000005845.2:NC_000913.3:1000001-1001000".parse()?];
for r in ar.fetch_regions(&regions) { let seq = r?.seq; }
```
