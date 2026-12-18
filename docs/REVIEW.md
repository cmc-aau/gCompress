# gCompress review (December 2026)

Scope: all gCompress source (`gcompress/src`, about 5,000 lines), the R232 archive built in M5,
and the sources of AGC, MBGC, Hecate, MiniPhy and PhyloPack. Nothing in the repository was
changed; every experiment ran on a scratch copy.

How to read the status column:

- **confirmed**: I reproduced it with the release binary or measured it.
- **agent**: reproduced by the independent bug-hunt agent in a scratch copy (fuzz or unit test);
  I checked the code path but did not rerun the test.
- **reading**: follows from the code; not run.
- **unmeasured**: an idea with no number behind it yet.

## Status after the review

Fixed on 2026-12-18 (details and before/after timings in [DESIGN.md](DESIGN.md) §14):
B1–B7, B10, B14–B17, B19, Q1–Q3 and S3, plus `build --verify` and `gcompress repair`.

Still open: B8, B9, B11–B13, B18, Q4–Q7, S4, S5, everything in section 3, and the features in
section 6 other than `--verify`, `--force`, temp-and-rename, `repair` and `--gzip` with `--stdout`.

The tables below describe the code as it was reviewed.

## 1. Summary

| Area | Result |
|---|---|
| Data integrity | No encoder/decoder asymmetry found. About 330,000 fuzz iterations and 26 odd FASTA files round-tripped; the full R232 archive verified (901,341 MD5s). |
| Bugs | One real data-loss case with a narrow trigger (`--anchors` with genomes that have no ACGT). Append is not crash-safe. `build` destroys an existing output on failure. Accessions are used as file names unchecked. Several panics on bad input. |
| Compression | The cheap knobs are nearly exhausted: four ideas tested here gave 0.0–0.2%. The remaining headroom is literal coding in pooled packs (91% of the archive). |
| Taxon and genome queries | Two small changes cut a 2 GB species pack from 7.9 s to 2.7 s (verify, 16 threads) and a gzip taxon extract from 13.3 s to 8.4 s. Single-genome queries waste a 2 GB allocation and 0.34 s on the catalogue. |
| Streaming everything | About 80% of CPU time is literal decoding in pooled packs at 38 MB/s per thread. It scales with threads; going faster per thread needs a codec change. |
| Quality of life | The largest gaps are an `info` summary, framing for `--stdout`, contig-level listing, safe overwrite, and a repair path for append. |

## 2. Bugs

Ranked by consequence. None affects an archive that was built without `--anchors` and has
passed `verify`.

### 2.1 Data loss or an unusable archive

| # | Problem | Trigger | Status |
|---|---|---|---|
| B1 | `build --anchors N` can write a pack the decoder rejects (`bad gseq block count`). The encoder makes one block per non-anchor genome, including genomes with no ACGT; the decoder rejects more blocks than symbols plus one ([gseq/mod.rs:660](../gcompress/src/gseq/mod.rs)). | A pack with more non-anchor genomes than ACGT symbols: one species holding `>a\nA\n` plus four non-FASTA files, `--anchors 1`. Real genome packs cannot reach it. | confirmed |
| B2 | `append` is not crash-safe. New packs go after the old footer and `open` only looks for a footer at end of file, so a killed append leaves `archive footer missing`. Old data is intact but the old length is stored nowhere. | SIGKILL, OOM kill, power loss or Ctrl-C during append. Each new pack decodes its reference pack, so OOM is plausible. | confirmed (trailing bytes after the footer make the archive unopenable; the agent also killed a live append) |
| B3 | `build` truncates an existing output file before reading any input, and leaves a partial file on failure. | Any failed build onto an existing archive. A bad path in the TSV left a 16-byte file where a 2.7 MB archive had been. | confirmed |
| B4 | Two appends to one archive at the same time write at the same offset; there is no lock. | Two concurrent `append` runs. | reading |

Suggested fixes:

- **B1**: make the encoder skip empty blocks or relax the decoder bound to the genome count.
  Relaxing the decoder also makes any existing affected archive readable.
- **B2**: let `open` scan backwards for the last valid footer (magic plus catalogue hash) when
  none is at end of file, and have `append` truncate stale bytes before it starts. Add a lock
  file for B4.
- **B3**: write to `<out>.tmp` and rename; refuse to overwrite without `--force`.
- **All builds**: add `build --verify`, which decodes each pack after encoding it. B1 was only
  visible to a later `verify`. Decode is about five times faster than encode, so the cost is
  modest.

### 2.2 Wrong behaviour on valid use

| # | Problem | Status |
|---|---|---|
| B5 | Accessions become output file names unchecked ([main.rs:410](../gcompress/src/main.rs)). An accession `../escaped` wrote outside the target directory; `sub/dir` fails with a bare I/O error; an empty accession gives `.fna`. | confirmed |
| B6 | A write error during `build` does not stop the workers: `w.write_all(..)?` returns without setting `abort` ([archive.rs:181](../gcompress/src/archive.rs)). A full disk is reported only after every remaining pack is encoded, which is hours at GTDB scale. | agent (measured on `/dev/full`); code confirmed |
| B7 | Missing input files are found only when their pack is reached; the size estimate silently uses 0 ([plan.rs:52](../gcompress/src/plan.rs)). With B3 this means a typo costs the old archive. | confirmed |
| B8 | `--taxon` that matches nothing warns and exits 0, so a pipeline cannot tell. | confirmed |
| B9 | `--list` treats `#` lines as accessions, so a header line fails the run; `--remove` skips them. | confirmed |
| B10 | `--gzip` is silently ignored with `--stdout`. | agent |
| B11 | `--remove` of an unknown accession is silent. A no-op `append` still writes a new catalogue, which is 31 MB of dead space each time on R232. | agent |
| B12 | A genome removed with `--prune` and later re-added is compressed again although its bytes are still in the old pack. | agent |
| B13 | Pack limits surface late: a pack of 2^32 residues or more fails only when it is encoded. Sizes are a 3.4x guess for `.gz` inputs when the TSV has no size column. | reading |

### 2.3 Panics and aborts instead of errors

| # | Input | Result | Status |
|---|---|---|---|
| B14 | One flipped byte in the 40-byte footer (it has no checksum) | `memory allocation of 9151314442816849610 bytes failed`, exit 134 | confirmed |
| B15 | `extract --gzip 12` | assertion panic, leaves a 0-byte `.fna.gz` | confirmed |
| B16 | `order --sketch 0`, `-k 0`, `-k 32` | `unwrap` on `None` or assertion | confirmed (`--sketch 0`) |
| B17 | `order --leaf-max 0` | infinite recursion, stack overflow | confirmed |
| B18 | Crafted length fields: `pos + n` wraps in the varint reader, `off + comp_len` wraps in the pack reader, unchecked `with_capacity` in the catalogue and pack directory | slice or capacity panic. Needs a file whose checksums still match, so a hostile archive or library use. | agent |
| B19 | Partial decode lacks the residue-count check that full decode has; 10 of 80,000 mutated packs panicked in the single-genome path | panic | agent |

Fix for the group: checksum the footer, use checked arithmetic and bounded allocation in the
readers, and validate CLI ranges with clap.

### 2.4 Checked and found sound

- Token loop, block ends, jumps, rep cache, scope caps, history reconstruction, early stop and
  the reference-prefix path are symmetric between encoder and decoder.
- The squash table is built with floating point; its closest entry is 1.7e-4 from a rounding
  boundary, so it does not depend on the maths library.
- Byte-exact FASTA for empty files, header-only files, no trailing newline, CRLF, blank lines,
  `>` inside sequence, mixed line widths, NUL and 0xFF bytes, protein, multi-member gzip.
- Taxon matching respects rank boundaries (`g__Escherichia` does not match `g__Escherichia_A`).
- Truncation and single flipped bytes in packs or the catalogue give clean errors.
- `order` output is identical at 1 and 16 threads.

## 3. Compression

### 3.1 Where the bytes are (R232, 133.43 GB)

| Class | Packs | Input | Archive | Bits per base |
|---|---|---|---|---|
| Single-species packs | 2,032 | 1,831 Gbp | 12.2 GB | 0.05 |
| Pooled packs, 5 or more genomes per species | 1,317 | 287 Gbp | 9.6 GB | 0.27 |
| Pooled packs, 2–5 genomes per species | 2,441 | 487 Gbp | 33.6 GB | 0.55 |
| Pooled packs, fewer than 2 genomes per species | 3,156 | 622 Gbp | 78.0 GB | 1.00 |

Streams: sequence 132.38 GB, headers 0.765 GB, lengths 0.253 GB, catalogue 0.031 GB.

In a typical pooled pack (Campylobacterales pack 3, 200 Mbp into 31.2 MB) 69% of bases are
coded as literals, literals take 81% of the bytes at 1.46 bits each, and the average match is
23 bp. So the archive is mostly literal coding of sequence that has only divergent relatives.

### 3.2 Tested in this review

| Idea | Source | Result | Verdict |
|---|---|---|---|
| Reference pack for pooled packs (neighbouring or unrelated pack as an indexed prefix) | AGC, Hecate `-R` | −0.10% to +0.14% | no gain |
| Reverse-complement updates of the order-12 context | Hecate | −0.004%, decode 21% slower | no gain |
| Larger or higher-order literal tables (up to order 24, 2^24 entries) | Hecate, M3 sweeps | within ±0.05%, decode up to 2x slower | no gain |
| Header stream: split accession (delta-coded) from the description | AGC, MBGC | −27% with zstd, −39% with xz, on 145,899 Helicobacter headers | about 0.2–0.3 GB on R232 (0.2%) |
| Larger pooled packs (M5 numbers) | MiniPhy, PhyloPack | −0.7% at 400 Mbp, −1.7% at 1 Gbp on Campylobacterales | real, but pooled single-genome queries slow down in proportion |

### 3.3 Untested, in order of expected value

1. **Several alignment experts for literals.** Today one diagonal predicts each literal. In
   packs with many species per genus (762 Gbp, 61 GB) a second and third homologue often exist.
   Mixing two or three aligned predictions, as the XM expert model does, targets the 81% of
   pooled-pack bytes that are literals. Largest target, unmeasured, and it slows decode.
2. **A second, more sensitive seed index for divergent homologues** (weight 11–12). Average
   match length of 23 bp says the matcher is working at the edge of what weight-14 seeds find.
   Unmeasured; costs build memory.
3. **A final probability-refinement stage and two-rate counters** in the literal model. Typical
   gains in context-mixing coders are 0.5–2%. Unmeasured.
4. **Header transform** from the table above: small but nearly free.
5. **Raise `min_pack_bases` to 400 Mbp** if pooled single-genome latency matters less than 1 GB.

Third-party tools offer nothing further for sequence modelling. AGC and MBGC use exact-match
LZ with general-purpose back ends; Hecate has no cross-genome matcher; MiniPhy and PhyloPack
only order and batch.

## 4. Taxon and single-genome queries

### 4.1 Measured stage costs (one thread)

| Pack | sym buffer | token decode | symbols to ASCII | render | MD5 (verify only) |
|---|---|---|---|---|---|
| 592: 427 *E. coli*, 2.02 GB | 0.21 s | 1.46 s | 1.98 s | 0.19 s | 3.7 s |
| 469: 66 genomes pooled, 260 MB | 0.03 s | 6.46 s | 0.26 s | 0.03 s | 0.4 s |

Single-genome times on R232: first genome of pack 592 0.80 s, last 2.03 s, both with 2.1 GB
resident; first genome of a pooled pack 0.59 s, last 2.99 s. Opening the catalogue takes
0.34 s and 231 MB of every query.

### 4.2 Improvements

| # | Change | Effect | Status |
|---|---|---|---|
| Q1 | Vectorisable symbol-to-ASCII conversion in `join_in_place` (arithmetic instead of a table lookup) | 1.98 s to 0.43 s on pack 592; whole-pack extract 4.2 s to 2.7 s. No format change. | confirmed in prototype, tests pass |
| Q2 | Render, MD5, gzip and write genomes of a pack in parallel (`render_members` is serial today) | Pack 592 verify at 16 threads 7.9 s to 4.3 s, and to 2.7 s with Q1; *Helicobacter* gzip extract (2,903 genomes) 13.3 s to 8.4 s. Plain-file extract is unchanged because it is decode-bound. Must not be applied to `--stdout` as is: see S3. | confirmed in prototype |
| Q3 | Partial decode allocates and zeroes the whole pack's symbol buffer; size it to the last needed position instead | Removes 2.1 GB resident and about 0.3 s of system time per single-genome query in a large pack. | reading; the 2.1 GB and 0.3 s are measured |
| Q4 | Always stop decoding at the last wanted genome, not only when fewer than half the pack is wanted | A species at the front of a pooled pack stops early. | reading |
| Q5 | Catalogue index for point lookups: sorted accession table and lazy sections | Removes most of the 0.34 s, which is 40% of the fastest single-genome query. Needs a catalogue format addition. | unmeasured |
| Q6 | Emit each genome as soon as its symbols are decoded | Lower latency and peak memory for taxon queries; overlaps Q2. | unmeasured |
| Q7 | Put the species representative first in each pack | The commonest single-genome query stops earliest. Compression effect expected near zero. | unmeasured |

The last genome of a pooled pack (3 s) is bound by the literal model, which is sequential.
Only anchor mode or smaller pooled packs change that, and both cost compression.

## 5. Streaming all genomes

Full R232 verify: 1,046 s at 48 threads (3.1 GB/s), 45,507 CPU-seconds. Pooled packs decode
at about 38 MB/s per thread and species packs at about 490 MB/s, so pooled packs take roughly
80% of the CPU time (estimated from those rates) while holding 43% of the data.

| # | Change | Effect | Status |
|---|---|---|---|
| S1 | Use more threads | CPU use was 4,459% of 4,800%; the host has 96 cores. | measured scaling |
| S2 | Q1 and Q2 above | Species packs (57% of the data) decode about 1.5x faster; `verify` gains more because MD5 is half its time on those packs. Whole-archive gain is modest, since pooled packs dominate. | confirmed per pack |
| S3 | A dedicated writer thread with a bounded queue for `--stdout` | Into a pipe, all of Campylobacterales took 18–22 s against 12.9 s to `/dev/null`. With Q2 applied naively it rose to 25 s, because rendering threads queue on the output lock. A 1 MiB pipe buffer was inconclusive (18.9 s and 24.1 s). | bottleneck confirmed; fix unmeasured |
| S4 | Faster literal decoding | The model does two binary decisions per base, each with three table lookups and a five-input mix. Tables fit in L2 and huge pages are already on, so it is compute-bound. A cheaper path for confidently predicted literals needs a format change and may cost 1–3% in size. | unmeasured |
| S5 | A faster content hash than MD5 for `verify` | MD5 runs at about 540 MB/s per thread. A stored xxh3 per genome would make verify decode-bound. Costs 8 bytes per genome. | reading |

## 6. Quality-of-life features

All of these read only the catalogue or small streams, or change only the output path, so they
cost nothing in compression or decode speed.

**Inspecting an archive**

- `info`: one screen with genomes, species, taxa per rank, packs, input and archive size,
  ratio, build date, tool version and parameters, reference packs, and dead space from removed
  genomes. `stats`, `taxa` and `list` hold the pieces today, but none gives the overview and
  none reports dead space.
- `list --contigs`: contig names and lengths from the header and length streams alone.
- `list --long` with a header row, MD5 and a `--columns` choice.
- A human-readable `created` timestamp, and free-form metadata such as
  `build --meta release=R232`.

**Extracting**

- Framing for `--stdout`. Genomes are concatenated with nothing to say where one ends, so a
  consumer cannot assign contigs to genomes. Options: `--tar`, or prefixing each header with
  the accession.
- Nested output directories (`GCF/000/005/845/`). `--all` puts 901,341 files in one directory.
- `--gzip` with `--stdout`; a non-zero exit when a taxon matches nothing; `#` comments in
  `--list`.
- Contig and range extraction (`ACCESSION:contig:from-to`); the range decoder already exists.
- Write to a temporary name and rename, so a killed extract leaves no truncated FASTA.

**Building and maintaining**

- `build --verify`, temp-and-rename output, `--force` to overwrite, and a pre-flight check that
  every input exists.
- `append --dry-run` to report what would be added, removed and reclassified.
- `repair` for an interrupted append (or the backward footer scan in B2), and `compact` to
  drop dead packs and old catalogues.
- `verify --quick`: pack and catalogue checksums only, with no decode.
- `subset`: write a new archive from a selection, copying whole packs without re-encoding.
- A memory-aware thread cap. The R232 build peaked at 106 GB at 48 threads.

**Integration**

- A small library API (Rust, then Python) that iterates genomes, so tools can stream without
  temporary files. AGC ships C, C++ and Python bindings.
- Shell completions.

## 7. Suggested order of work

1. B1, B2, B3 with `build --verify`: the only paths to a lost or unusable archive.
2. Q1, Q2 with the writer thread from S3, and Q3: small, measured, no format change.
3. `info`, `--stdout` framing, nested output directories, B5 and B8–B10.
4. Footer checksum and hardened readers (B14–B19).
5. Header transform and the catalogue index, together, as one format revision.
6. Research: several alignment experts and a more sensitive seed index, measured on the pooled
   packs with fewer than two genomes per species.

## 8. Reproducing

- Pack composition: `bench/m5/r232_list.tsv` and `bench/m5/r232_packs.tsv`.
- Stage timings and prototypes (Q1, Q2, reference-pack and reverse-complement experiments):
  a patched copy of the crate in the session scratch directory. The patches are a few lines
  each and are described above; the scratch directory is not durable.
- Bug reproductions: the commands in section 2 on any small genome table.
