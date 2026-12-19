# gCompress review (December 2026)

Scope: all gCompress source (`gcompress/src`, about 5,000 lines), the R232 archive built in M5,
and the sources of AGC, MBGC, Hecate, MiniPhy and PhyloPack. Nothing in the repository was
changed during the review; every experiment ran on a scratch copy. Work done since then is
recorded in the **Now** column of each table.

Each finding has two markers.

**Evidence** says how the finding was established at review time:

- **confirmed**: I reproduced it with the release binary or measured it.
- **agent**: reproduced by the independent bug-hunt agent in a scratch copy (fuzz or unit test);
  I checked the code path but did not rerun the test.
- **reading**: follows from the code; not run.
- **unmeasured**: an idea with no number behind it yet.

**Now** says where it stands (last updated 2026-12-18 19:28, Vancouver, BC time, UTC−07:00):

- **fixed** or **done**: in the code, with the check that was made.
- **partly**: some of it is in the code; the cell says which part is left.
- **measured**, **dropped** or **not done**: measured, and not built; the cell says why.
- **open**: nothing has been done.

The findings themselves, and the file and line references in them, describe the code as it was
reviewed.

## Status at a glance

| Section | Addressed | Open |
|---|---|---|
| 2. Bugs (19) | 19: B1–B19. All four data-loss cases are among them. | none |
| 3. Compression | all measured again for size and query cost ([DESIGN.md](DESIGN.md) §20) | none built: each saves at most 1.7% of the archive, at a cost to build or query time (§3.3) |
| 4. Queries (7) | 6: Q1–Q5, Q7 | Q6 was measured and dropped |
| 5. Streaming (5) | S3, S4 (with the format change: 1.5–1.6x on pooled packs), S5; S2 in part | a rebuild of R232 with the new literal model (S1 is advice on usage, not a change) |
| 6. Features (24) | all 24 | none |

How far the addressed items were taken:

- **Bug fixes, Q1–Q3 and S3** are finished: 5 regression tests added, 54 tests pass, clippy is
  clean, and the full R232 archive verified with the fixed binary (901,341 genomes). Before
  and after timings are in [DESIGN.md](DESIGN.md) §14 and the README is up to date.
- **`info`, `--tar`, `--tag-headers` and the timestamp** were added later the same day. They
  build, pass the tests and clippy, and were checked by hand on the Campylobacterales archives
  (tar output against GNU tar and Python `tarfile`, byte for byte) and on R232 (`info` in
  0.44 s; all 14,392 Campylobacterales genomes through `--tar | tar -t`). `tests/cli.rs` runs
  them through the binary, and they are described in the README and in
  [DESIGN.md](DESIGN.md) §15.
- **B13, B18, the B19 fuzz rerun, `--nested` and `append --dry-run`** followed. The hardened
  readers were checked on the full R232 archive and on archives with reference packs, anchors
  and the zstd codec; details and the fuzz runs are in [DESIGN.md](DESIGN.md) §16.
- **B12 and temp-and-rename for `extract`** followed ([DESIGN.md](DESIGN.md) §17). Every bug in
  section 2 is now fixed.
- **Q4, Q7, `list --contigs` and `extract --region`** followed ([DESIGN.md](DESIGN.md) §18).
- **Q5, Q6, S4, S5 and the rest of section 6** came last ([DESIGN.md](DESIGN.md) §19): the
  catalogue layout, MD5 eight genomes at a time, `--columns`, `--meta`, `verify --quick`,
  `subset`, `compact`, the memory budget, the library overview, the Python module and shell
  completions. 64 tests pass, clippy is
  clean, and the full R232 verify passes with the final binary.
- **Safe code**: the `unsafe` that this work brought in (the literal decoder's raw pointers,
  the catalogue's uninitialised fill, the MD5's pointer loads) was replaced by safe code, for
  2–3% on pooled-pack decoding. Two one-line exceptions remain, a cache prefetch and the call
  into the AVX2 MD5 ([DESIGN.md](DESIGN.md) §19.8).

## 1. Summary

| Area | Result of the review | Now |
|---|---|---|
| Data integrity | No encoder/decoder asymmetry found. About 330,000 fuzz iterations and 26 odd FASTA files round-tripped; the full R232 archive verified (901,341 MD5s). | Full R232 verify repeated with the fixed binary: OK. |
| Bugs | One real data-loss case with a narrow trigger (`--anchors` with genomes that have no ACGT). Append is not crash-safe. `build` destroys an existing output on failure. Accessions are used as file names unchecked. Several panics on bad input. | All of these are fixed, and so are the six lesser bugs (B8, B9, B11–B13, B18). |
| Compression | The cheap knobs are nearly exhausted: four ideas tested here gave 0.0–0.2%. The remaining headroom is literal coding in pooled packs (91% of the archive). | Not built yet. Every idea was measured against the new literal model, for size and for query cost. A more sensitive seed index saves 0.6–1.6 GB on R232 (0.4–1.2% of 133 GB) with no cost to queries, but builds take 1.3–5x as long, so it was not adopted. The others save 0.2–2.2 GB each, and all but the header transform slow queries (§3.3). |
| Taxon and genome queries | Two small changes cut a 2 GB species pack from 7.9 s to 2.7 s (verify, 16 threads) and a gzip taxon extract from 13.3 s to 8.4 s. Single-genome queries waste a 2 GB allocation and 0.34 s on the catalogue. | Both changes and the allocation fix are in: 7.93 s to 2.61 s, 13.39 s to 6.63 s, and 2.11 GB to 0.23 GB resident. The 0.34 s catalogue load remains (Q5). |
| Streaming everything | About 80% of CPU time is literal decoding in pooled packs at 38 MB/s per thread. It scales with threads; going faster per thread needs a codec change. | Faster without a format change: full verify took 1,046 s before the review and 758 s after S4 and S5 (30,462 CPU-seconds, 4.3 GB/s at 48 threads). Output into a pipe is faster (S3). |
| Quality of life | The largest gaps are an `info` summary, framing for `--stdout`, contig-level listing, safe overwrite, and a repair path for append. | All done except contig-level listing. |

## 2. Bugs

Ranked by consequence. None affects an archive that was built without `--anchors` and has
passed `verify`.

### 2.1 Data loss or an unusable archive

| # | Problem | Trigger | Evidence | Now |
|---|---|---|---|---|
| B1 | `build --anchors N` can write a pack the decoder rejects (`bad gseq block count`). The encoder makes one block per non-anchor genome, including genomes with no ACGT; the decoder rejects more blocks than symbols plus one ([gseq/mod.rs:660](../gcompress/src/gseq/mod.rs)). | A pack with more non-anchor genomes than ACGT symbols: one species holding `>a\nA\n` plus four non-FASTA files, `--anchors 1`. Real genome packs cannot reach it. | confirmed | **fixed**. The decoder's bound now follows the size of the block table, so the archive that was unreadable verifies and extracts. Test `anchors_with_genomes_lacking_acgt`. |
| B2 | `append` is not crash-safe. New packs go after the old footer and `open` only looks for a footer at end of file, so a killed append leaves `archive footer missing`. Old data is intact but the old length is stored nowhere. | SIGKILL, OOM kill, power loss or Ctrl-C during append. Each new pack decodes its reference pack, so OOM is plausible. | confirmed (trailing bytes after the footer make the archive unopenable; the agent also killed a live append) | **fixed**. `open` falls back to the last complete footer and warns; the next `append` or `gcompress repair` removes the tail; a failed append truncates to the old length. Checked with `kill -9` on a live append: the repaired file was byte-identical to the original. Test `interrupted_append_is_recoverable`. |
| B3 | `build` truncates an existing output file before reading any input, and leaves a partial file on failure. | Any failed build onto an existing archive. A bad path in the TSV left a 16-byte file where a 2.7 MB archive had been. | confirmed | **fixed**. `build` writes `<out>.tmp` and renames it, removes it on failure, and refuses an existing output without `--force`. Test `failed_build_keeps_existing_archive`. |
| B4 | Two appends to one archive at the same time write at the same offset; there is no lock. | Two concurrent `append` runs. | reading | **fixed**. `append` takes an exclusive lock before it reads the catalogue; a second append fails with "is being modified by another gcompress process". The lock is advisory: on a file system without lock support it warns and carries on. |

Suggested fixes, all of which are now in:

- **B1**: make the encoder skip empty blocks or relax the decoder bound to the genome count.
  Relaxing the decoder also makes any existing affected archive readable. *(The decoder was
  relaxed.)*
- **B2**: let `open` scan backwards for the last valid footer (magic plus catalogue hash) when
  none is at end of file, and have `append` truncate stale bytes before it starts. Add a lock
  file for B4. *(Done; the lock is on the archive itself, not a separate file.)*
- **B3**: write to `<out>.tmp` and rename; refuse to overwrite without `--force`. *(Done.)*
- **All builds**: add `build --verify`, which decodes each pack after encoding it. B1 was only
  visible to a later `verify`. Decode is about five times faster than encode, so the cost is
  modest. *(Done, for `build` and `append`.)*

### 2.2 Wrong behaviour on valid use

| # | Problem | Evidence | Now |
|---|---|---|---|
| B5 | Accessions become output file names unchecked ([main.rs:410](../gcompress/src/main.rs)). An accession `../escaped` wrote outside the target directory; `sub/dir` fails with a bare I/O error; an empty accession gives `.fna`. | confirmed | **fixed**. Accessions are checked when the genome table is read and again before `extract -O` or `--tar` writes anything. Test `rejects_unsafe_accessions`. |
| B6 | A write error during `build` does not stop the workers: `w.write_all(..)?` returns without setting `abort` ([archive.rs:181](../gcompress/src/archive.rs)). A full disk is reported only after every remaining pack is encoded, which is hours at GTDB scale. | agent (measured on `/dev/full`); code confirmed | **fixed**. Any error in the writer now stops the workers. With a 4 MB file-size limit a build failed after 14.7 CPU-seconds, against 30.5 for the complete build. |
| B7 | Missing input files are found only when their pack is reached; the size estimate silently uses 0 ([plan.rs:52](../gcompress/src/plan.rs)). With B3 this means a typo costs the old archive. | confirmed | **fixed**. `build` and `append` check every input before they start and list up to ten problems. |
| B8 | `--taxon` that matches nothing warns and exits 0, so a pipeline cannot tell. | confirmed | **fixed**. A taxon with no genomes counts like a missing accession: `list` prints nothing and exits 1; `extract` writes what the other selections matched, then exits 1. Checked on R232. Test `empty_matches_list_comments_and_noop_append`. |
| B9 | `--list` treats `#` lines as accessions, so a header line fails the run; `--remove` skips them. | confirmed | **fixed**. `--list`, `--remove` and `--order` share one reader: first tab-separated field, `RS_`/`GB_` prefix dropped, blank lines and lines starting with `#` skipped. A header line without `#` is still read as an accession. Same test. |
| B10 | `--gzip` is silently ignored with `--stdout`. | agent | **fixed**. `--stdout --gzip` writes one gzip member per genome; the decompressed stream equals the plain one. |
| B11 | `--remove` of an unknown accession is silent. A no-op `append` still writes a new catalogue, which is 31 MB of dead space each time on R232. | agent | **fixed**. `append` warns with the accessions to remove that are not in the archive (first ten named) and still exits 0, since a withdrawn genome that was never added is not an error. An append that adds, removes and reclassifies nothing writes nothing: a copy of the 12,233-genome archive stayed byte-identical. Same test. `info` reports the space held by earlier catalogues. |
| B12 | A genome removed with `--prune` and later re-added is compressed again although its bytes are still in the old pack. | agent | **fixed**, with no format change. `append` finds removed genomes in the earlier catalogues that are still in the file and restores any whose input has the same length and MD5: the old entry goes back into the catalogue and nothing is encoded. 1,000 pruned Campylobacterales genomes come back in 5 s and 0.44 MB, against 86 s and 16.8 MB before. [DESIGN.md](DESIGN.md) §17.1. |
| B13 | Pack limits surface late: a pack of 2^32 residues or more fails only when it is encoded. Sizes are a 3.4x guess for `.gz` inputs when the TSV has no size column. | reading | **fixed**. `--max-pack-bases` is capped at 4,000,000,000. `build` and `append` check every planned pack against the limit (4,294,967,294 residues, reference pack included) before reading any input, and `append` drops a reference that would not fit. A `.gz` input without a size column is sized from its gzip trailer. A size that is still wrong (several gzip members and no size column) can fail late as before. Tests `pack_size_limit`, `gzip_length_from_trailer`, `nested_dirs_dry_run_and_size_limits`. |

### 2.3 Panics and aborts instead of errors

| # | Input | Result | Evidence | Now |
|---|---|---|---|---|
| B14 | One flipped byte in the 40-byte footer (it has no checksum) | `memory allocation of 9151314442816849610 bytes failed`, exit 134 | confirmed | **fixed**. The footer's offset and length must agree with its own position before the catalogue is read, and the catalogue hash is then checked: "corrupt archive footer", exit 1. Test `corrupt_footer_is_an_error`. |
| B15 | `extract --gzip 12` | assertion panic, leaves a 0-byte `.fna.gz` | confirmed | **fixed**: range 1–9 is checked when arguments are parsed. |
| B16 | `order --sketch 0`, `-k 0`, `-k 32` | `unwrap` on `None` or assertion | confirmed (`--sketch 0`) | **fixed**: `-k` 1–31 and `--sketch` at least 1 are checked when arguments are parsed. |
| B17 | `order --leaf-max 0` | infinite recursion, stack overflow | confirmed | **fixed**: `--leaf-max` must be at least 2. |
| B18 | Crafted length fields: `pos + n` wraps in the varint reader, `off + comp_len` wraps in the pack reader, unchecked `with_capacity` in the catalogue and pack directory | slice or capacity panic. Needs a file whose checksums still match, so a hostile archive or library use. | agent | **fixed**. All four are closed, and the same treatment was applied to the rest of the readers: zstd buffers are sized from the frame, the gseq header, run lists and match lengths are checked, and `open` requires every pack to lie inside the file. Before the fix the 20 hand-made cases in `tests/hostile.rs` aborted the process on a 2^60-byte allocation; now each returns an error. [DESIGN.md](DESIGN.md) §16.1. |
| B19 | Partial decode lacks the residue-count check that full decode has; 10 of 80,000 mutated packs panicked in the single-genome path | panic | agent | **fixed**, and the fuzz is rerun. The same check and a bounds-checked slice are in the partial path. The mutation fuzz is now `tests/hostile.rs`. In a debug build it first found 13 arithmetic-overflow panics in the gseq and pack readers (none in the single-genome index path the review reported); after B18 it finds none in 600,000 mutated packs (each through full decode, single-genome decode and symbol extraction) and 500,000 mutated catalogues, over two debug runs and one release run with different seeds. [DESIGN.md](DESIGN.md) §16.1. |

Fix for the group: checksum the footer, use checked arithmetic and bounded allocation in the
readers, and validate CLI ranges with clap. *(The ranges are validated. The footer is
validated without a new checksum, so the format is unchanged. Checked arithmetic and bounded
allocation in the readers came with B18, now fixed.)*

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

None of these ideas is built. The literal model has changed since the review (S4), so on 2026-12-19 every idea
was measured again against it, for the space it saves and for what it costs queries (§3.3; [DESIGN.md](DESIGN.md) §20).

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

| Idea | Source | Result | Verdict | Now |
|---|---|---|---|---|
| Reference pack for pooled packs (neighbouring or unrelated pack as an indexed prefix) | AGC, Hecate `-R` | −0.10% to +0.14% | no gain | dropped |
| Reverse-complement updates of the order-12 context | Hecate | −0.004%, decode 21% slower | no gain | dropped |
| Larger or higher-order literal tables (up to order 24, 2^24 entries) | Hecate, M3 sweeps | within ±0.05%, decode up to 2x slower | no gain | dropped |
| Header stream: split accession (delta-coded) from the description | AGC, MBGC | −27% with zstd, −39% with xz, on 145,899 Helicobacter headers | about 0.2–0.3 GB on R232 (0.2%) | **measured**, not built: 0.21 GB with tokens and zstd (§3.3) |
| Larger pooled packs (M5 numbers) | MiniPhy, PhyloPack | −0.7% at 400 Mbp, −1.7% at 1 Gbp on Campylobacterales | real, but pooled single-genome queries slow down in proportion | **measured**, not by default: a `build` option (`--min-pack-bases`), default unchanged; query cost in §3.3 |

### 3.3 Measured for size and query cost

R232 savings are estimates: each test set's percentage applied to R232's pooled packs (121 GB). Test sets: 15
pooled packs of R232; 12 consecutive R232 pooled packs with fewer than two genomes per species (the "sparse" set:
that class holds 78 GB of R232); and Campylobacterales ([DESIGN.md](DESIGN.md) §20).

| Idea | Size | R232 saving | Cost to queries | Other cost | Verdict |
|---|---|---|---|---|---|
| **A more sensitive seed index** (was idea 2): index every 4th position instead of every 8th, and a spaced seed of span 17 (weight 12) instead of 20 | −0.47% every 4th; −0.91% with span 17; −1.30% to −1.35% for the two most sensitive settings tried | 0.57 GB; 1.1 GB; 1.6 GB | none measurable: decode time within −2% and +3% | build 1.3x, 2.7x or 4–5x as long; encoder memory +15% (every 4th) | **not adopted**: 0.4–1.2% of the archive is too little for builds 40 minutes to 9 hours longer. Encoder only, so it can still be taken up at any rebuild; every 4th position alone is the cheapest |
| **Header transform** (was idea 4): each header as tokens against the previous one, zstd | header stream −27.8% | 0.21 GB | a few ms per pack touched (estimate); with xz instead, 0.26 GB but header decoding 10x slower | | **worth doing**, small; changes the pack format |
| **Probability refinement and two-rate counters** (was idea 3): the second diagonal's agreement in the hit flag's context (F3) | −0.16% | 0.19 GB | pooled-pack decode +6.5% CPU time | | marginal; changes the literal model |
| The same, plus an APM after the flag and two-rate counters | −0.36% | 0.44 GB | pooled-pack decode +38% to +43% CPU time | | **not worth it**: gives back a third of S4's speed gain |
| **Several alignment experts** (was idea 1), from the diagonals the decoder already has | none on the sparse packs; −0.16% of literal bytes on Campylobacterales | none | an extra lookup per literal | | **dropped**: after a miss, the other diagonals hold the right base less often than a guess would. Experts in the XM sense need the encoder to find and send a second homologue; not tried |
| **Larger pooled packs** (was idea 5), 400 Mbp | −0.56% to −0.80% | 0.7–1.0 GB | one genome or one genus of a pooled pack 1.8–2.5x as slow (sparse mean 1.70 s to 3.11 s); memory 1.7x | build +12–23% CPU time | **not by default**: buys size directly with query time. `--min-pack-bases` stays available |
| Larger pooled packs, 1 Gbp | −1.00% to −1.84% | 1.2–2.2 GB | 3.5–6.5x as slow (sparse mean 5.89 s, slowest 16 s); memory 3.2x | build +36–65% CPU time, 2x memory | not by default |
| Back to the mixing model, with a longer predictor history ([DESIGN.md](DESIGN.md) §19.4) | pooled packs −0.6% to −1.2% | about 1 GB | pooled-pack decode about 1.5x slower | | not worth it: undoes S4 |

Streaming everything costs the same CPU time with any of these except the literal-model changes. The savings were
measured one at a time; whether they add up was not measured. None saves more than 1.7% of the 133 GB archive,
so the current defaults stay.

Third-party tools offer nothing further for sequence modelling. AGC and MBGC use exact-match
LZ with general-purpose back ends; Hecate has no cross-genome matcher; MiniPhy and PhyloPack
only order and batch.

## 4. Taxon and single-genome queries

### 4.1 Measured stage costs (one thread, as reviewed)

| Pack | sym buffer | token decode | symbols to ASCII | render | MD5 (verify only) |
|---|---|---|---|---|---|
| 592: 427 *E. coli*, 2.02 GB | 0.21 s | 1.46 s | 1.98 s | 0.19 s | 3.7 s |
| 469: 66 genomes pooled, 260 MB | 0.03 s | 6.46 s | 0.26 s | 0.03 s | 0.4 s |

Single-genome times on R232: first genome of pack 592 0.80 s, last 2.03 s, both with 2.1 GB
resident; first genome of a pooled pack 0.59 s, last 2.99 s. Opening the catalogue takes
0.34 s and 231 MB of every query.

After Q1–Q3 (same archive, same host):

| Query | Before | After |
|---|---|---|
| Pack 592, extract, 1 thread | 4.13 s | 2.51 s |
| Pack 592, extract with MD5 check, 16 threads | 7.93 s | 2.61 s |
| First genome of pack 592 | 0.80 s, 2.11 GB | 0.59 s, 0.23 GB |
| *E. coli* K-12 (early in pack 592) | 0.87 s, 2.11 GB | 0.67–0.68 s, 0.33 GB |
| Last genome of pack 592 | 2.03 s, 2.11 GB | 1.91 s, 2.11 GB |
| *Helicobacter*, 2,903 genomes to gzip-1 files, 32 threads | 13.39 s | 6.63 s |
| Campylobacterales verify | 11.5–14.5 s | 12.8–14.6 s (no change) |

### 4.2 Improvements

| # | Change | Effect | Evidence | Now |
|---|---|---|---|---|
| Q1 | Vectorisable symbol-to-ASCII conversion in `join_in_place` (arithmetic instead of a table lookup) | 1.98 s to 0.43 s on pack 592; whole-pack extract 4.2 s to 2.7 s. No format change. | confirmed in prototype, tests pass | **done**. Whole-pack extract 4.13 s to 2.51 s. Unit test `to_ascii_matches_table`. |
| Q2 | Render, MD5, gzip and write genomes of a pack in parallel (`render_members` is serial today) | Pack 592 verify at 16 threads 7.9 s to 4.3 s, and to 2.7 s with Q1; *Helicobacter* gzip extract (2,903 genomes) 13.3 s to 8.4 s. Plain-file extract is unchanged because it is decode-bound. Must not be applied to `--stdout` as is: see S3. | confirmed in prototype | **done**, for queries that touch fewer packs than there are threads. With more packs it is switched off: on all of R232 it raised peak memory from 27 GB to 45 GB for no gain in time. |
| Q3 | Partial decode allocates and zeroes the whole pack's symbol buffer; size it to the last needed position instead | Removes 2.1 GB resident and about 0.3 s of system time per single-genome query in a large pack. | reading; the 2.1 GB and 0.3 s are measured | **done**. First genome of pack 592: 2.11 GB to 0.23 GB resident, 0.80 s to 0.59 s. A genome at the end of a pack still needs the whole buffer. |
| Q4 | Always stop decoding at the last wanted genome, not only when fewer than half the pack is wanted | A species at the front of a pooled pack stops early. | reading | **done**. A query that wants half or more of the sequence up to its last genome decodes that stretch in one piece and expands it in place. First 60% of pack 592: 2.45 s to 1.49 s and 2.10 GB to 1.32 GB; a species leading a pooled pack: 2.07 s to 1.46 s. [DESIGN.md](DESIGN.md) §18.1. |
| Q5 | Catalogue index for point lookups: sorted accession table and lazy sections | Removes most of the 0.34 s, which is 40% of the fastest single-genome query. Needs a catalogue format addition. | unmeasured | **done**, differently: the catalogue is stored in sections that are decompressed and parsed in parallel (catalogue version 3, container version 2), and accessions are looked up in one pass with no hash map. On R232 at 16 threads a lookup went from 0.35 s to 0.25 s on the existing archive and 0.12 s with the new layout; `extract --genome` from 0.68 s to 0.58 s and 0.44 s; `info` from 0.46 s to 0.35 s. Old archives are read as before and take the new layout on their next `append` or `compact`. A lazily read catalogue was not needed. [DESIGN.md](DESIGN.md) §19.1. |
| Q6 | Emit each genome as soon as its symbols are decoded | Lower latency and peak memory for taxon queries; overlaps Q2. | unmeasured | **not done**: measured and found not worth it. Output work after a pack is decoded adds 1–3% to a taxon query (6.08 s decode, 6.16 s with MD5, 6.29 s with gzip for a 740-genome pack), and memory would not fall, because later genomes copy from earlier ones. [DESIGN.md](DESIGN.md) §19.2. |
| Q7 | Put the species representative first in each pack | The commonest single-genome query stops earliest. Compression effect expected near zero. | unmeasured | **done** as `build --representatives FILE` (also `append`): the representatives go to the front of every pack, one-species and pooled alike. Test archive 0.07% larger, all of it in the pooled packs. Representatives of species with their own packs: 0.13–5.48 s to 0.09–0.13 s each; in pooled packs 8% faster on average; extracting all representatives takes a quarter less CPU time and half the memory. The R232 archive needs a rebuild to benefit. [DESIGN.md](DESIGN.md) §18.2. |

The last genome of a pooled pack (3 s) is bound by the literal model, which is sequential.
Only anchor mode or smaller pooled packs change that, and both cost compression.

## 5. Streaming all genomes

Full R232 verify as reviewed: 1,046 s at 48 threads (3.1 GB/s), 45,507 CPU-seconds, 26.8 GB
peak. Pooled packs decode at about 38 MB/s per thread and species packs at about 490 MB/s, so
pooled packs take roughly 80% of the CPU time (estimated from those rates) while holding 43%
of the data.

With the fixed binary: 1,030 s, 43,132 CPU-seconds, 32.3 GB peak
(`bench/review/r232_verify_after_fixes.log`). The time is unchanged within run-to-run noise.
The 5.5 GB rise in peak memory is unexplained: it may be scheduling variation or an effect of
the changes, and that has not been established.

After S4 and S5: 758 s (4.3 GB/s), 30,462 CPU-seconds, 32.1 GB peak
(`bench/review/r232_verify_s4.log`; [DESIGN.md](DESIGN.md) §19.6).

| # | Change | Effect | Evidence | Now |
|---|---|---|---|---|
| S1 | Use more threads | CPU use was 4,459% of 4,800%; the host has 96 cores. | measured scaling | not a code change |
| S2 | Q1 and Q2 above | Species packs (57% of the data) decode about 1.5x faster; `verify` gains more because MD5 is half its time on those packs. Whole-archive gain is modest, since pooled packs dominate. | confirmed per pack | **partly**. Q1 applies to every pack. Q2 is off when streaming everything (see Q2). Measured whole-archive gain: 1,046 s to 1,030 s, 5% less CPU time. |
| S3 | A dedicated writer thread with a bounded queue for `--stdout` | Into a pipe, all of Campylobacterales took 18–22 s against 12.9 s to `/dev/null`. With Q2 applied naively it rose to 25 s, because rendering threads queue on the output lock. A 1 MiB pipe buffer was inconclusive (18.9 s and 24.1 s). | bottleneck confirmed; fix unmeasured | **done**. Campylobacterales into a pipe: 18.2–22.2 s (six runs) to 14.9–16.4 s (two runs). Five later runs of the same binary spread over 15.8–23.8 s, so the gain is smaller and less certain than the first two runs suggested; the median of all seven is 16.2 s. `--tar` uses the same writer and costs nothing measurable ([DESIGN.md](DESIGN.md) §15.3). |
| S4 | Faster literal decoding | The model does two binary decisions per base, each with three table lookups and a five-input mix. Tables fit in L2 and huge pages are already on, so it is compute-bound. A cheaper path for confidently predicted literals needs a format change and may cost 1–3% in size. | unmeasured | **done** for the part that needs no format change: the decoder has its own literal loop with the same arithmetic (state in locals, no branch on decoded bits, the second decision mixed ahead). Pooled packs decode 1.4x faster on one thread (26.1 to 37.5 MB/s), and a whole-archive stream of Campylobacterales takes 21% less CPU time (256 s to 203 s). Full R232 verify: 1,030 s and 43,132 CPU-seconds before, 758 s and 30,462 after (4.3 GB/s at 48 threads). **Then done with the format change too**: a single order-6 table with the diagonal prediction as a hit flag (in the context of the last 12 outcomes), and a range coder for the whole stream (gseq `GSQ5`, container version 3; older archives must be rebuilt). Pooled packs are the same size or smaller (−0.06% on Campylobacterales, −0.57% on an R232 sample), species packs 0.7% larger, and pooled packs decode 1.5–1.6x faster on one thread (R232 sample 69 to 109 MB/s); all of Campylobacterales takes about 28% less CPU time to decode. R232 is not yet rebuilt with it. [DESIGN.md](DESIGN.md) §19.4. |
| S5 | A faster content hash than MD5 for `verify` | MD5 runs at about 540 MB/s per thread. A stored xxh3 per genome would make verify decode-bound. Costs 8 bytes per genome. | reading | **done** without a format change: MD5 is computed eight genomes at a time with AVX2 (3.66 GB/s against 0.54 GB/s on one core, same digests), so it also speeds up archives that already exist. `verify` of Campylobacterales: MD5 from 46 s to 7 s of CPU time (232 s to 194 s in all). `verify --quick` checks stored checksums only. [DESIGN.md](DESIGN.md) §19.3. |

## 6. Quality-of-life features

All of these read only the catalogue or small streams, or change only the output path, so they
cost nothing in compression or decode speed.

**Inspecting an archive**

| Feature | Now |
|---|---|
| `info`: one screen with genomes, species, taxa per rank, packs, input and archive size, ratio, build date, tool version and parameters, reference packs, and dead space from removed genomes. `stats`, `taxa` and `list` hold the pieces, but none gives the overview and none reports dead space. | **done**: `gcompress info <archive>`. It reads the catalogue only (0.06 s on a 14,392-genome archive, 0.44 s on R232) and also reports genomes per domain, the three largest species, one-species against pooled packs, space held by earlier catalogues, and a stale tail from an interrupted append. |
| `list --contigs`: contig names and lengths from the header and length streams alone. | **done**: accession, name, length and description per contig, from the start of each pack. All 128,195,961 contigs of R232 in 14.9 s. [DESIGN.md](DESIGN.md) §18.3. |
| `list --long` with a header row, MD5 and a `--columns` choice. | **done**: `--columns` chooses among 16 columns (with `md5` and one column per rank); `--long`, `--columns` and `--contigs` print a header row, `--no-header` leaves it out. |
| A human-readable `created` timestamp. | **done**: new archives store ISO 8601 UTC, and `info` converts the old form. |
| Free-form metadata such as `build --meta release=R232`. | **done**: `build --meta KEY=VALUE` and `append --meta KEY=VALUE` (also without `-g`); shown by `info` and `stats`. |

**Extracting**

| Feature | Now |
|---|---|
| Framing for `--stdout`. Genomes are concatenated with nothing to say where one ends, so a consumer cannot assign contigs to genomes. Options: `--tar`, or prefixing each header with the accession. | **done**, both ways. `extract --tar` writes one `<accession>.fna[.gz]` member per genome; `--tag-headers[=SEP]` turns `>contig` into `>ACCESSION|contig` for any output. If a genome fails part-way, the tar stream is ended so that the reading `tar` fails too. |
| Nested output directories (`GCF/000/005/845/`). `--all` puts 901,341 files in one directory. | **done**: `extract -O dir --nested` writes `GCF/000/005/845/GCF_000005845.2.fna`. Accessions of another form stay at the top. |
| `--gzip` with `--stdout`. | **done** (B10) |
| A non-zero exit when a taxon matches nothing. | **done** (B8) |
| `#` comments in `--list`. | **done** (B9) |
| Contig and range extraction (`ACCESSION:contig:from-to`); the range decoder already exists. | **done**: `extract --region ACCESSION:CONTIG[:FROM-TO]`, repeatable, and `--regions FILE`. It costs about what its genome costs (0.68 s for 1 kb of *E. coli* K-12 on R232), since the sequence ahead of it must be decoded. [DESIGN.md](DESIGN.md) §18.4. |
| Write to a temporary name and rename, so a killed extract leaves no truncated FASTA. | **done**: `extract -O` writes `.<name>.<pid>.tmp` and renames. Killed part-way, no file with a final name was incomplete (1 or 2 were before); no measurable cost. [DESIGN.md](DESIGN.md) §17.2. |

**Building and maintaining**

| Feature | Now |
|---|---|
| `build --verify`. | **done**, also `append --verify` |
| Temp-and-rename output for `build`. | **done** (B3) |
| `--force` to overwrite. | **done** (B3). Scripts that rebuild onto a fixed path now need it: `scripts/r2_throughput.sh` and `bench/m5/run_r232.sh` have not been updated. |
| A pre-flight check that every input exists. | **done** (B7) |
| `append --dry-run` to report what would be added, removed and reclassified. | **done**: lists every `add` (with its new pack and reference pack), `remove` and `reclassify` on stdout and writes nothing. On the 12,233 to 14,392 genome update it lists 2,159 additions. |
| `repair` for an interrupted append (or the backward footer scan in B2). | **done**, both |
| `compact` to drop dead packs and old catalogues. | **done**: `compact ARCHIVE -o NEW` copies the packs still in use and writes one catalogue. Nothing is re-encoded. |
| `verify --quick`: pack and catalogue checksums only, with no decode. | **done**: 0.09 s for the 725 MB Campylobacterales archive from the page cache; 6.4 s for the 133 GB R232 archive at 48 threads, also from the page cache, against about 13 minutes for a full verify. |
| `subset`: write a new archive from a selection, copying whole packs without re-encoding. | **done**: `subset ARCHIVE --taxon/--genome/--list -o NEW`. g__Helicobacter (2,903 genomes, 153 MB) out of Campylobacterales in 0.6 s. Packs are copied whole, with the pack they reference, so a subset may carry unlisted genomes; the command reports how many. |
| A memory-aware thread cap. The R232 build peaked at 106 GB at 48 threads. | **done** as a memory budget: a pack starts only while the estimated memory of the packs in progress fits in `--max-memory` (default 80% of available memory). Campylobacterales at 32 threads: `build` peaked at 44.0 GB with no limit and 9.7 GB with `--max-memory 12G` (110 s and 340 s); `verify` at 15.3 GB and 4.3 GB with `4G`. It is a plan from measured averages, not an enforced limit. [DESIGN.md](DESIGN.md) §19.5. |

**Integration**

| Feature | Now |
|---|---|
| A small library API (Rust, then Python) that iterates genomes, so tools can stream without temporary files. AGC ships C, C++ and Python bindings. | **done**: `Archive::stream` (an iterator over decoded genomes), `Archive::genome`, and a documented overview with a compiled example; `python/` is a PyO3 module (`Archive.get`, `.genomes`, `.contigs`, `.fetch`) installed with `pip`. No C binding. The API is not declared stable. |
| Shell completions. | **done**: `gcompress completions bash|zsh|fish|elvish|powershell`. |

## 7. Suggested order of work

| Step | Now |
|---|---|
| 1. B1, B2, B3 with `build --verify`: the only paths to a lost or unusable archive. | **done** |
| 2. Q1, Q2 with the writer thread from S3, and Q3: small, measured, no format change. | **done** |
| 3. `info`, `--stdout` framing, nested output directories, B5 and B8–B10. | **done** |
| 4. Footer checksum and hardened readers (B14–B19). | **done**. The footer still has no checksum of its own; it is validated against the catalogue instead (B14). |
| 5. Header transform and the catalogue index, together, as one format revision. | **partly**: the catalogue was revised on its own (Q5, container version 2). The header transform is open; it changes packs, not the catalogue. Measured again: 0.21 GB (§3.3). |
| 6. Research: several alignment experts and a more sensitive seed index, measured on the pooled packs with fewer than two genomes per species. | **measured**, not built (§3.3). A more sensitive seed index saves 0.6–1.6 GB on R232 at no cost to queries, but makes builds 1.3–5x as long; not adopted. Experts from the decoder's own diagonals give nothing. |

What is left, smallest first:

1. Rebuilding the R232 archive with `--representatives`, for Q7 to take effect there. (Its
   catalogue is now in the new layout: one-genome lookups take 0.12 s; [DESIGN.md](DESIGN.md) §19.7.)
   R232 needs a rebuild for the new literal model of S4 anyway (its archive is container version 2, which this
   version no longer reads).
2. The header transform of step 5, and perhaps F3 (§3.3): small format changes, best made together. Optional:
   0.21 GB and 0.19 GB.

## 8. Reproducing

- Pack composition: `bench/m5/r232_list.tsv` and `bench/m5/r232_packs.tsv`.
- Stage timings and prototypes (Q1, Q2, reference-pack and reverse-complement experiments):
  a patched copy of the crate in the session scratch directory. The patches are a few lines
  each and are described above; the scratch directory is not durable.
- Bug reproductions: the commands in section 2 on any small genome table.
- Fixes: regression tests in `gcompress/tests/` (`roundtrip.rs`, `cli.rs` for the command line,
  `hostile.rs` for bad input and the mutation fuzz); before and after timings in
  [DESIGN.md](DESIGN.md) §14; full-archive verify logs in `bench/review/`.
