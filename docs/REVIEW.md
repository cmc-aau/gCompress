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

**Now** says where it stands (last updated 2026-12-23 09:03, Vancouver, BC time, UTC−07:00):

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
| 5. Streaming (5) | S3, S4 (with the format change: 1.5–1.6x on pooled packs), S5; S2 in part | none: R232 is rebuilt with the new literal model ([DESIGN.md](DESIGN.md) §22). S1 is advice on usage, not a change |
| 6. Features (24) | all 24 | none |
| 9. Second review (2026-12-21) | E1, E2: decoding about a quarter and encoding about a fifth faster on pooled packs, same format. E3 and C1 were measured and not adopted. All 29 bugs, B20–B48, are fixed. E4–E12 and U1–U14 are done (R232 plans 2.5–3.8x faster, build memory 12–32% lower, point lookups a quarter faster with 40% less memory) | none |
| 10. Third review (2026-12-22) | all 24 bugs, B49–B72, and the smaller ones of §10.1; E13–E20 (pooled packs encode about 16% faster, gzip output at nearly the speed of plain, a genus's proteins in 20 GB, not 129); U15–U20 | none |
| 11. Timing and size against earlier versions (2026-12-23) | no unexplained loss of speed or size | none: P1 (indexing reference packs), P2 (smaller packs in `append`) and P3 (extracting an updated archive in half the time) are done |
| 12. Outside review (2026-12-23) | 21 of its 22 bugs are fixed or documented and one cannot happen; C2 makes R232 about 1.9% smaller in all, without a format change | the larger and untested items of §12.3 |
| 13. Second outside review (2026-12-23) | all 11 bugs, B1–B11, as far as they were real; the halves of E3 and E6 that measured well | none needed for a release (§13.2) |
| 14. Fourth review (2026-12-24) | all 12 findings fixed (B73–B84), each with a test; five of the six smaller notes | nothing. With `--anchors`, archives of 20 species are now 0.2–2.8% smaller in total than before literals were priced |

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
- **E1 and E2 from the second review** (§9.2): faster literal decoding and match finding, with
  the format unchanged. 88 tests pass, clippy is clean, and archives cross-verify both ways with
  the binary before the change; the R232 archive was not rebuilt or verified again.
- **B20, B22, B24, B25 and B26 from the second review** (§9.1): one command-line test
  (`restore_past_genes_rename_output_errors_and_selection`) reproduces each and passes; 89
  tests pass and clippy is clean.
- **B27, B28, B30, B31 and B33** followed: a unit test for B27, `tests/stream.rs` for B28 (it
  hangs without the fix) and a command-line test for the tables
  (`table_types_and_rows_of_removed_genomes`). 92 tests pass and clippy is clean. From Python,
  on the 57-genome test archive with two threads, a second `genomes()` iterator, another
  `Archive` and `accessions(where=…)` inside a `genomes()` loop finish in 2.3 s (before: hung).
- **B21, B23, B29, B32 and B34–B48**, the rest of §9.1: 101 tests pass, clippy is clean, and the
  column fuzz (`tests/fuzz_columns.rs`) passes in a debug build. New tests pin all 27 NCBI tables
  and their start codons against NCBI's page, the gene GC of each caller, CRLF genomes and
  unnamed contigs, crafted jump streams, the library's argument checks and the table edge cases.
  Checked by hand: Prodigal 2.6.3's own files for tables 10, 16 and 24 (warned or refused with the
  reason), the 40 one-base mutants (16 refused from a GFF alone), Ctrl-C and SIGTERM during
  `build` and `extract -O`, a forked Python child, and `--max-pack-bases`, `-t`, `/dev/full` and
  output-path errors. On `r232_reps.gcz`, the 2,903 *Helicobacter* genomes and their gene files
  verify with the final binary (8.5 s on 32 threads); the whole archive was not verified again.
- **E9, E11 (the index), U5, U7 and U14**: 101 tests pass and clippy is clean, with Rust 1.100.1;
  Rust 1.91.0 builds the binary. R232's plans are the same as before, and both E11 sets verify
  with the binary before the change.
- **U13**: 103 tests pass, with and without default features, and clippy is clean on both. A codec
  constant or the GFF writer changed by hand fails the format test and nothing else.
- **E5, U2 and U3**: 104 tests pass, with and without default features, clippy is clean on both and on the Python
  module, and Rust 1.91.0 builds the binary. The 8,709 gene files of 2,903 Helicobacter genomes are the same
  before and after E5; with `--caller-gc`, they match GTDB's (scores aside: this set keeps none).
- **E4, E7 (in part) and E12**: 105 tests pass, with and without default features, and clippy is clean on both and
  on the Python module; `python/tests/test_gcompress.py` passes on the format fixture and on 2,903 Helicobacter
  genomes, batch calls included; Rust 1.91.0 builds the binary. A new command-line test covers unreadable inputs
  for `build`, `append` and `append --dry-run`.
- **E10, U9, U11, U6, U12, E8 and U4**: 110 tests pass (91 without default features, which leave out SQL and the
  binary's tests), and clippy is clean on both and on the Python module; Rust 1.91.0 builds the binary. New tests:
  the SQL index against scans and table order (`sql_accession_index_and_table_order`), the SQL limits, resuming
  `extract -O` and its temporary directories, the suggestions, control-group limits of both versions, and the
  Python module through `cargo test --test python` (with `GCOMPRESS_PYTHON` set). Tables made before keep their
  input order and are read as before; the format fixture decodes unchanged. Three older tests compared a table's
  rows in input order and now ignore the order.
- **E6, the rest of E7 and E11, U1, U8 and U10, and C1 measured**: 114 tests pass (93 without default features), and
  clippy is clean on both and on the Python module; Rust 1.91.0 builds the binary; the Python test passes on the fixture
  and on the Helicobacter archive. New tests: `keep_going_and_a_dry_run_that_checks`, `the_side_file_of_an_unfinished_change`,
  the partial catalogue, the 20-byte token, and real mode 2. The stream format is unchanged (the format fixture decodes,
  and archives built with 20-byte tokens verify with 0320bc6); a table with a real column at fixed decimals is written
  in mode 2, which 0320bc6 refuses. Timings: `e6_e7_e11_timings.tsv` and `c1_subst_table.tsv`.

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
| Q7 | Put the species representative first in each pack | The commonest single-genome query stops earliest. Compression effect expected near zero. | unmeasured | **done** as `build --representatives FILE` (also `append`): the representatives go to the front of every pack, one-species and pooled alike. Test archive 0.07% larger, all of it in the pooled packs. Representatives of species with their own packs: 0.13–5.48 s to 0.09–0.13 s each; in pooled packs 8% faster on average; extracting all representatives takes a quarter less CPU time and half the memory. The R232 archive is rebuilt with it ([DESIGN.md](DESIGN.md) §22). [DESIGN.md](DESIGN.md) §18.2. |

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

What is left:

1. The header transform of step 5, and perhaps F3 (§3.3): small format changes, best made together. Optional:
   0.21 GB and 0.19 GB.

The R232 archive is rebuilt with `--representatives` and the new literal model of S4: 132.95 GB, built in
3 h 20 min at 64 threads with 248 GB peak memory, and verified ([DESIGN.md](DESIGN.md) §22).

## 8. Reproducing

- Pack composition: `bench/m5/r232_list.tsv` and `bench/m5/r232_packs.tsv`.
- Stage timings and prototypes (Q1, Q2, reference-pack and reverse-complement experiments):
  a patched copy of the crate in the session scratch directory. The patches are a few lines
  each and are described above; the scratch directory is not durable.
- Bug reproductions: the commands in section 2 on any small genome table.
- Fixes: regression tests in `gcompress/tests/` (`roundtrip.rs`, `cli.rs` for the command line,
  `hostile.rs` for bad input and the mutation fuzz); before and after timings in
  [DESIGN.md](DESIGN.md) §14; full-archive verify logs in `bench/review/`.

## 9. Second review (2026-12-21)

Scope: the code at commit ff2eab4, about 18,300 lines with tests and the Python binding. Since the first review
it has gained the single-table literal model, metadata tables with SQL selection, genes stored as coordinates,
logging and the sectioned catalogue. Six reviewers each read one area and reproduced or measured what they
reported; the top findings of each area were then run again by hand. Nothing in the repository was changed.
The evidence labels are those of the top of this file: **confirmed** was run again by hand, **agent** was
reproduced or measured by a reviewer only, **reading** was not run. Every row is **open** except E1 and E2,
which are **done**, E3, which was **measured** and not adopted, and B20, B22, B24–B28, B30, B31 and B33,
which are **fixed**.

Prototype patches, test files and timing logs are in `bench/review/review2/`. The two codec patches
(`decode_speed_d4.patch`, `encode_speed_e3.patch`) are now in the code, with two clippy fixes.

No way was found to lose or silently change a stored genome in normal use. The sequence codec had no bug: no
encoder and decoder asymmetry, panic or wrong output in 15,000 structured fuzz cases and the hand-made edge
cases. The two largest findings are speedups that need no format change (E1, E2).

### 9.1 Bugs

| ID | Finding | Where | Evidence | Effect |
|---|---|---|---|---|
| B20 | A removed genome is not restored once genes were added after the removal. The walk back through earlier catalogues steps over packs and table blobs but stops at a gene blob, and `append --prune --genes` always leaves one there. The returning genome is encoded again as new, and its earlier genes stay with the unlisted copy. | `archive.rs:1110` | confirmed: `add` where the same history without `--genes` gives `restore`. **Fixed**: the walk steps over gene blobs too, of the current catalogue and of every earlier one it reads (`data_ranges`) | undoes B12 for archives with genes; no data lost |
| B21 | A damaged final footer is read as an interrupted append. `list` shows the state before the last append (40 of 57 genomes) with a warning, and the next `append`, `genes add` or `table add` truncates the file to it. A damaged last catalogue gives `checksum mismatch` with no way back to the previous footer. | `archive.rs:964`, `1027` | confirmed: one flipped bit at EOF−40, then `append --meta`. **Fixed**: when only the magic of the last footer is damaged and the catalogue it points to is intact, the archive is refused (`the first bytes of the archive's last footer are damaged, though its catalogue is intact`) rather than read as an interrupted append, and `gcompress repair` writes the magic again instead of truncating; tested in `interrupted_append_is_recoverable` | **data loss**, but only after corruption of 8 particular bytes |
| B22 | `build`, `subset` and `compact` delete the finished temporary archive when the final rename fails, for example when the output path is a directory. | `archive.rs:204-214` | confirmed. **Fixed**: a failed rename keeps `<out>.tmp` and the error names it; a failed write still removes it (`write_then_rename`, used by `build`, `subset` and `compact`) | a finished build is lost (3 h 20 min for R232) |
| B23 | Two builds to the same `-o` share `<out>.tmp`. The first to finish renames the file the other is still writing. A stale `.tmp` is overwritten without `--force`. | `archive.rs:205-217` | agent. **Fixed**: `<out>.tmp` is locked while it is written, so a second build to the same output fails at once (`is being written by another gcompress process`); a `.tmp` left by a stopped write is replaced only with `--force`, and the error says so. Tested in `failed_build_keeps_existing_archive` | wrong archive at the output path |
| B24 | `list`, `taxa` and `stats --packs` exit 0 when their output cannot be written (full disk, file-size limit): the writer is dropped without a checked flush. | `main.rs:1263`, `1613`, `1939` | confirmed with `/dev/full`. **Fixed**: the three flush their output and fail with exit 1 | a truncated accession list, silently |
| B25 | `--all` with `--taxon`, `--genome`, `--list` or `--sql` is ignored; with `--where` added, the other selector is ignored instead. | `main.rs:845-881` | confirmed: 15 genomes, then 34. **Fixed**: `--all` with `--taxon`, `--genome`, `--list` or `--sql` is refused as a usage error; `--all --where` still selects every genome for which the expression is true | wrong selection |
| B26 | The text of `--where` is pasted into `WHERE (…)`, so it can close the parenthesis and add `UNION` or `LIMIT`. An id outside the catalogue then panics; other ids select genomes outside the filter. | `sql.rs:274`, `280`; `main.rs:1264` | confirmed: `--where "1) UNION SELECT 999999 --"` exits 101. **Fixed**: an expression whose parentheses close more than they open, or do not balance, or that has a comment or `;` outside quotes, is refused before SQLite sees it (`check_expression`); a row id outside the catalogue is an error, not a panic. This covers the Python `where=` too | panic or wrong selection from untrusted filter text |
| B27 | When the thread behind `Archive::stream` panics, the stream ends as if it were complete. In Python, `list(ar.genomes(…))` returns fewer genomes and raises nothing. | `archive.rs:1600-1612` | confirmed. **Fixed**: the stream knows whether it finished. When its decoding thread stops without finishing, a panic included, the stream ends with an error (`the genome stream stopped before its last genome`, or the panic's message), which Python raises | a truncated result cannot be told from a finished one |
| B28 | A live `genomes()` iterator blocks pool threads on the consumer. Any other parallel call made inside the loop (a second iterator, `Archive(path)`, `accessions(where=…)`, `sql`) then hangs for good. It needs a selection of more than about three times the thread count. | `archive.rs:1597-1614` | confirmed: killed after 20 s. **Fixed**: each stream decodes on a thread pool of its own, as large as the current one, so its threads that wait for the consumer hold up nothing else. `tests/stream.rs` (two threads, 40 genomes, a second stream and a parallel decode inside the loop) hung before and passes now | hang in ordinary Python use; Ctrl-C does nothing |
| B29 | After `fork` (the default start method of `multiprocessing` before Python 3.14), any parallel call in the child hangs. | Python binding | agent. **Fixed**: the module keeps its own thread pool and builds a new one in a child process, so `fork` no longer hangs (a child read 200 genomes); `set_threads()` now applies at once, and `Archive()` accepts a `pathlib.Path` | hang |
| B30 | One integer beyond 64 bits, or one number of more than 17 digits, turns a whole metadata column into floating point without a warning: `1234567890123456789` comes back as `1.2345678901234568e18`. | `table.rs:377-433` | confirmed. **Fixed**: a column is real only if every value survives a 64-bit float exactly (the same decimal value back; up to 15 significant digits always do), else it stays text with a warning; `--types COLUMN=real` still stores rounded values on request | digits lost in metadata |
| B31 | One stray text value turns a numeric column into text without a warning, and comparisons then go by string: `completeness >= 95` misses 100 and selects `unknown`. | `table.rs:404-433`; `sql.rs:57` | confirmed. **Fixed**: a text column with at least four numbers in five gets a warning naming its other values and how often they occur, and `table add --null VALUE` reads a spelling as missing. Stray values are not dropped silently. No column of R232's metadata changes type or gets a warning | wrong selection |
| B32 | `table add` accepts tables after which every SQL command fails with `vtable constructor failed`: column names that differ only in case, a renamed column that meets an existing name, or more than 1,984 columns in all. | `table.rs:1078`, `1440`; `sql.rs:108` | agent. **Fixed**: `table add` and `build --table` refuse column names that differ only in case, names with NUL, more than 2,000 columns, and a table that would take the `genomes` view past SQLite's 2,000 columns; a renamed column that meets another name gets `_2`, `_3`, …, so every SQL command keeps working | `--where`, `--sql` and `sql` unusable until the table is dropped |
| B33 | After `append --remove` or `--prune`, a table keeps the removed genomes' rows. `--sql "SELECT accession FROM table …"` then fails with "not found in the archive", and `table export` still writes them. | `sql.rs:113`; `main.rs:863` | agent (two reviewers). **Fixed**: a stored table shows only the rows of genomes in the catalogue, in SQL, `table export` and Python, so the `--sql` above works; a restored genome's row comes back. `info` and `table schema` still count the stored rows | failed selection on valid use |
| B34 | `genes add` with a GFF alone accepts genes called on a different sequence: 38 of 40 genomes with one substituted base were accepted. With the gene and protein FASTA also given, the same change is refused. R232's genes were added from GFF alone. | `genes.rs:400`, `538` | agent. **Fixed**: each gene's `gc_cont` is checked against its bases in the stored genome, as the caller computes it (Prodigal 2.6.3 and Pyrodigal count the minus strand's GC two bases off; Prodigal-gv does not: matched on 991,137 genes of 300 R232 genomes and on Pyrodigal and pyrodigal-gv files with N and IUPAC codes). 16 of the 40 one-base mutants are now refused; the rest change no gene's GC (A↔T, G↔C, between genes, or long genes), and no check of a GFF alone can see them | wrong gene and protein FASTA, silently |
| B35 | Translation tables 10, 16 and 24 do not follow Prodigal: wrong residues for 86 of 336 and 31 of 335 proteins, and a valid table-24 file refused. Tables 1–6, 9, 11–15, 21–23 and 25 matched. | `genes.rs:59-102` | agent. **Fixed**: Prodigal 2.6.3 has these tables wrong, not gCompress. Against NCBI's page, Prodigal reads TGA as W in table 10 (NCBI: C) and TAG as a stop in table 16 (NCBI: L), and in table 24 reads AGA and AGG as R (NCBI: S and K) and ends genes at TGA (NCBI: W). gCompress follows NCBI. For tables 10 and 16 a GFF alone is accepted with a warning naming the difference, and Prodigal's protein file is refused with a note that says why; Prodigal's table-24 genes end at TGA, so a table-24 GFF is refused with that note. All 27 of NCBI's tables (1–6, 9–16, 21–33; 26–33 are new), with their start and stop codons, are pinned by a test against NCBI's page | wrong output; none of the three is a prokaryote table |
| B36 | A GFF from Prodigal 2.6.2 or older is accepted, and the proteins are written as 2.6.3 would (3 of 1,822 differed, at 5′-partial genes starting GTG or TTG). | `genes.rs:750` | agent. **Fixed**: a GFF from Prodigal before 2.6.3 is accepted with a warning that its proteins may differ at 5′-partial genes; with the protein FASTA given, a difference is refused with that note | wrong output for old Prodigal files |
| B37 | `extract --region` ignores `--files`, `--set` and `--require-genes` and writes genome bases. | `main.rs:1004-1011` | confirmed. **Fixed**: `--region` with `--files`, `--set` or `--require-genes` is a usage error | confusing |
| B38 | `genes add` with an empty table creates an empty gene set and moves the catalogue to version 5, which older builds refuse. | `archive.rs:1969-1975` | confirmed. **Fixed**: a genes table with no genomes is refused, by `genes add` and by `--genes` | confusing |
| B39 | `append --genes SET=FILE` looks at the genes table only after the append is written. A missing file, or restored genomes that already have genes, gives exit 1 with the archive already changed. `--dry-run` never looks at `--genes`. | `main.rs:2450-2453` | agent (two reviewers). **Fixed**: `append --genes` checks the genes table before anything is written (the set name, every accession, that each file opens, and genomes that already have genes in the set); `--dry-run` checks it too and prints a `genes` line. A failure in the gene step itself now says the append is complete without genes | failure reported after the change |
| B40 | Planning allocates one entry per `species bases / --max-pack-bases` and sums sizes with wrapping arithmetic. A bad size column or `--max-pack-bases 1` aborts or exhausts memory. `--min-pack-bases` above `--max-pack-bases` is accepted. | `plan.rs:231-242` | agent. **Fixed**: `--max-pack-bases` must be at least 1 and `--min-pack-bases` at most `--max-pack-bases`; a size column over 2⁴⁰ bases is refused with its line; the number of chunks is at most the number of genomes, and sums saturate | abort |
| B41 | The pre-flight check stats each input but does not test that it can be read, so an unreadable file fails hours in. A plain FASTA named `.gz` has its size taken from its last four bytes. | `plan.rs:27`, `129` | agent. **Fixed**: the check opens each input and reads two bytes; a file named `.gz` without the gzip magic has its own length taken as its size | late failure; wrong plan |
| B42 | Panics in place of errors: `stats` and `completions` on a closed or full output, a non-UTF-8 argument, and `-t 100000` spawns threads without bound. | `main.rs:1958`, `727`, `708` | confirmed for `stats`; agent. **Fixed**: `stats` and `completions` write through one checked write and flush (exit 1 on `/dev/full`, exit 0 into a closed pipe); a non-UTF-8 argument is logged lossily; `-t` takes 1 to 4,096 | panic |
| B43 | Problems a pre-flight check would catch are found after the costly step: an existing or missing output path (after the 39-minute input check), `order --tree` and `order -o` (after sketching), a tar member name over 100 bytes (mid-stream). | `main.rs:751-776`, `2274`; `tar.rs:18` | agent. **Fixed**: `build`, `subset`, `compact` and `order` check their output first (exists without `--force`, missing directory, not writable), `order --tree` is read before sketching, and tar members of any name length are written with a ustar prefix or a PAX header (read back by GNU tar and Python's tarfile) | wasted time |
| B44 | Ctrl-C or SIGTERM leaves temporary files that nothing removes: `<out>.tmp` from `build` (up to 133 GB) and hidden `.NAME.pid.tmp` files from `extract -O`. | `archive.rs:205`; `main.rs:1135` | agent (two reviewers). **Fixed**: SIGINT, SIGTERM and SIGHUP remove the temporary files of the command running and exit with 128 + the signal: a stopped build removes its `.tmp` (exit 130), a stopped `extract -O` its hidden files (exit 143) | disk space |
| B45 | `append` and `genes add` write the new footer before the appended data is known to be on disk (one sync at the end), and renames do not sync the directory. | `archive.rs:867-880`, `1990` | reading. **Fixed**: `append`, `genes add` and `genes drop` sync the appended data before writing the catalogue and footer, then sync again; the renames of `build`, `subset`, `compact` and `extract -O` are synced to the directory | unusable packs behind a valid footer after power loss; `verify --quick` would find it |
| B46 | Crafted archives can exhaust memory or CPU without a panic: a table frame that expands to 2 GB per column per thread (14 GB at 8 threads), a gene blob that reserves 16 GiB, and zero-length match tokens (2 minutes of CPU per MB of stream). Debug builds overflow at eight places in the gene and table readers. | `table.rs:50`, `817`; `genes.rs:35`, `1037`, `1126`; `gseq/mod.rs:443` | agent. **Fixed**: a table column may expand to 32 bytes a row for numbers and 16 KiB a row for text (enforced when stored too), a numeric gene-blob column to 8 bytes per gene or contig, and nothing is reserved from a stated length; two jumps at one position are refused (`hostile_zero_length_tokens`: 100,002 tokens refused at once); the stored score and date arithmetic wraps or fails instead of overflowing. The review's column fuzz is now `tests/fuzz_columns.rs` and passes in a debug build | hardening; each needs valid checksums |
| B47 | Public library functions panic on out-of-range arguments (`read_pack_bytes`, `decode_pack`, `par_for_each`, `GeneReader::new`, `LoadedTable::column`, `sketch_fasta`, `order_cluster`): the range checks of B16 and B17 are in the command line only. | `archive.rs:1304-1415`, `1640`, `2083`; `order.rs:55`, `227` | agent. **Fixed**: these return an error for a pack, genome, gene set or column out of range, `sketch_fasta` and `order_cluster` check their parameters (`OrderParams::check`; `leaf_max` 0 overflowed the stack), and `build_archive` checks the pack plan; tested in `library_rejects_bad_arguments`. `LoadedTable::column_name` and `Column::cell` panic on an index out of range, as indexing a slice does, and say so | panic for Rust and Python callers |
| B48 | Smaller input cases. An empty genome table builds an empty archive. `taxa -r` accepts any text. A byte-order mark becomes part of the first accession. Duplicate-accession errors give record numbers, not line numbers. A genome stored with CRLF refuses Prodigal's own GFF. A contig with an empty header is refused. A table with no matching accession is stored with 0 rows. CSV with a quote inside an unquoted field is refused. `set_threads()` is ignored after the first `Archive`. `Archive(pathlib.Path)` raises `TypeError`. | several | agent. **Fixed**, all ten: an empty genome table, an empty genes table and a metadata table matching no genome are refused; `taxa -r` takes d, p, c, o, f, g or s; a byte-order mark is dropped; duplicate accessions are named by line; Prodigal's GFF of a CRLF genome is stored (its `seqhdr` keeps the `\r`, a new genome flag in gene blob version 5, written only when needed); a contig with an empty header gets Prodigal's name `Prodigal_Seq_<n>` (Pyrodigal's stays empty); a quote inside an unquoted CSV field is part of the value; and the two Python items under B29 | confusing |

### 9.2 Speed and memory

| ID | Finding | Where | Evidence | Gain |
|---|---|---|---|---|
| E1 | **Literal decoding.** The row update compiles to a branch on the base just decoded (one mispredicted branch per symbol), the coder branches on the last symbol, and its state lives in memory. Updating the row packed in one 64-bit word, selecting bounds without a branch and keeping the coder's state in locals gives the same arithmetic, so the format does not change. | `gseq/lit.rs:82-91`, `189-236`; `gseq/coder.rs:153` | confirmed on R232 data with `decode_speed_d4.patch`, every MD5 checked: 12 sparse pooled packs, one thread, 35.2 s to 26.0 s; Campylobacterales, 16 threads, 113 to 95.5 CPU-seconds; one pack's decode alone 3.15 s to 2.34 s. **Done**, with E2 (see below) | **−26% CPU** on pooled packs including MD5 and rendering, −16% on Campylobacterales, −8% on a species pack |
| E2 | **Encoding.** Index inserts after a match miss the cache one by one, `ident` compares byte by byte, and two values are recomputed at every position. Batched, prefetched inserts into cache-line buckets, a byte-parallel `ident` and a rolling k-mer give the same bytes. | `gseq/matcher.rs:326-347`, `435-448`, `485` | confirmed with `encode_speed_e3.patch`: sparse set at 16 threads 352 to 288 CPU-seconds, every pack the same size and verified by the unpatched binary; 400 *Campylobacter_D jejuni* genomes 19.7 s to 10.2 s, same archive size. **Done**: both patches are in the code; 88 tests pass and clippy is clean. Built with the final binary, the 738-genome pooled set and the 400-genome species pack give the same packs, byte for byte in size, as the binary at ff2eab4, which verifies both; the final binary verifies archives made at ff2eab4, genes included | **−18% CPU** on pooled packs, **−48%** on a species pack |
| E3 | **Seed step 4 at the build time before E2.** With E2, indexing every 4th position costs about what every 8th cost before E2. §3.3 did not adopt it because it made builds 1.3x as long. | as E2 | confirmed on one sparse pack: 32.8 s (before E2), 26.4 s (E2), 32.0 s (E2 with step 4), 0.53% smaller, encoder memory +27%. **Measured** with E2 in, then not adopted ([DESIGN.md](DESIGN.md) §20.3): against the code with E2, builds take 22–28% more CPU and 25–40% more memory, for about 1.0 GB of R232 (0.75%) | about 1.0 GB of R232, for a quarter more build time |
| E4 | **The input check.** The NFS server answers about 330 files a second from 8 threads up to 512, so more threads do not help. The check's lookups are reused by the later read, so running it beside the encoding, in pack order on its own small pool, costs nothing extra. | `plan.rs:22-42` | agent, measured on 21,000 cold files; the gain on a whole build is an estimate | the 39 minutes before R232's first pack. **Done**: the check runs inside `write_packs` on 8 threads of its own, in pack order, for `build` and `append` (`append --dry-run` still checks first). A bad file stops the encoding and the error lists every bad file, as before. On 3,000 random R232 genomes (11 Gbp, 16 threads): cold 97.2 s (17 s of it the check) → 86.5 s, warm 71.7 → 69.2 s; the archives list the same genomes and MD5s. The rest of a cold build's extra time is reading the files' contents |
| E5 | **Genes dominate `verify`.** Campylobacterales with genes: 534 CPU-seconds against 107 for the genomes. `amino()` is the hot spot; a table lookup makes translation 3.7x as fast and all gene work about 1.5x. A GFF-only extract still translates every gene, and `contigs_of` re-parses each rendered FASTA. | `genes.rs:86-102`, `143`; `main.rs:2009` | agent: all three files 3.76 s to 2.58 s, `verify` 3.81 s to 2.56 s, `genes add` 5.38 s to 3.67 s, same 171 files (`genes_amino_table.patch`) | about a third of gene time; more with the other two; `verify --no-genes` for a quick pass. **Done**: codons, complements and Prodigal's view of the contig read through 256-entry tables, and minus-strand codons indexed without being built. On 2,903 Helicobacter genomes with genes, 16 threads: `verify` 97 → 46 CPU-seconds (8.5 → 6.9 s), all three files 96 → 44, GFF alone 70 → 39, `genes add` 168 → 90 (13.8 → 10.0 s); genomes alone take 20. Same files, byte for byte (`docs/GENES.md` §14; `bench/review/review2/e5_genes_speed.tsv`). A GFF-only extract did not translate genes; its cost was rebuilding them |
| E6 | **Opening during or after an unfinished append** reads the whole tail to find the last footer: 0.5 s per GiB from the page cache, a full read on cold NFS, for every reader while an append runs. | `archive.rs:998` | agent: 4.8 s for 8 GiB, 18 s for 32 GiB. **Done**: an in-place change (`append`, `table add`/`drop`, `genes add`/`drop`) writes the archive's end to `<archive>.appending`, synced, before its first byte, and removes it once the new footer is synced or the file is cut back; `repair` removes one a killed change left. Opening reads the footer it names, and searches back only when it names no complete footer. On Helicobacter behind a 4 GiB tail: `info` 0.01 s with the side file, 1.8–2.0 s without; during a real append and after killing it with SIGKILL, 0.01 s; `repair` then cut the 131 MB tail and removed the file. Test `the_side_file_of_an_unfinished_change` (right, wrong and unreadable side files) | constant time with the old length kept in a side file |
| E7 | **Point lookups** build the whole genome table (0.13 s and 264 MB, against 0.05 s and 70 MB when only the accession column is searched), parse the gene directory on every open (16–19% of open), and build a map of every genome's genes for one gene query (75 ms). In the library, an accession lookup is a linear scan: 4.4 ms each among 901,341. | `catalog.rs:214`, `407`, `545`; `archive.rs:2083` | agent | about 2x on lookups, 25% on extracting one representative. **Partly done**: the catalogue is parsed on 8 threads, not all of them (on 96, starting the threads and their memory cost more than the parallel parse saved); a gene query maps only the genes of its genomes' packs; `Archive::lookup` scans for 15 lookups, then builds an accession index (61 ms) and answers in 0.4 µs (a scan: up to 8.4 ms). On R232's representatives archive, 96 threads: `list --genome` 0.19 → 0.13 s, `extract --genome` 0.24 → 0.18 s, with `--files gff` 0.36 → 0.23 s, CPU time 2.6–3.9x less; same output. **Now done**: when `list` or `extract` selects only by accession (`--genome`, `--list FILE`, `--region`), `Archive::open_only` builds only those genomes, and the taxa they use, from the catalogue (`Catalog::from_stored_only`: every chunk is still decompressed and its columns read through, but nothing else is allocated); an accession that is missing, or a stored table's column in `list --columns`, opens the whole catalogue as before. The gene directory is parsed beside the genome table instead of after it. R232 representatives archive, 96 threads, mean of 5 (`e6_e7_e11_timings.tsv`): `list --genome` 0.144 → 0.108 s, 253 → 145 MB; `extract --genome` 0.340 → 0.296 s, 383 → 225 MB; with `--files gff` 0.388 → 0.354 s; `extract --region` 0.086 → 0.070 s; `list --list` of 200 genomes 0.220 → 0.110 s; on one thread `list --genome` 0.29 → 0.21 s. Output the same as 0320bc6's (and the same files for `extract -O` of the 200). Unit test of the partial catalogue across chunk boundaries and for catalogue versions 1 and 2. What is left is decompressing the 64 MB of sections and starting the process |
| E8 | **`extract -O`.** `--nested` makes its directories one by one before decoding (24 of 38 s for 901,341 tiny genomes), and the layout puts every genome in a directory of its own, where the help says at most 1,000 per directory. A flat directory takes two operations per file under one lock: 72.5 s against 28.7 s with temporary files in per-thread directories. | `main.rs:1058-1066`, `1134`; `catalog.rs:604` | agent, local XFS; NFS not measured | matters for metadata-bound extracts. **Done**: each thread writes its temporary files in a directory of its own (`OUT/.gcompress-PID.tmp/N/`, removed at the end and on Ctrl-C; beside the final file if that one is on another file system) and renames them into place, and a `--nested` directory is made when its first file arrives. The layout is kept (it is NCBI's); the help now says no directory has more than 1,000 *entries*, the last level holding the versions of one assembly. 200,000 tiny genomes with R232's accessions, local XFS, 96 threads: flat 22.0 → 8.1 s, `--nested` 8.9 → 4.3 s; the same files. NFS not measured |
| E9 | **Planning** hashes taxonomy and accession strings inside the sort comparison. | `plan.rs:201-215` | agent: `build --dry-run` on R232 5.1 s to 2.4 s, with `--order` and `--representatives` 11.7 s to 3.2 s, same plan (`plan_sort_keys.patch`). **Done**: every sort key is computed once per genome, and a taxonomy is compared by its rank among the sorted strings. On R232, `build --dry-run` 5.2 s to 2.1 s, with `--order` and `--representatives` 10.5 s to 2.8 s; both plans are identical to the old binary's | 3–8 s per build or append |
| E10 | **Metadata tables.** Rows are stored in input order; in catalogue order the R232 table is 22% smaller (138.5 MB to 107.5 MB) and scans are faster. No index serves `accession =`, so a join of `genomes` with a table is quadratic: about 37 hours by extrapolation, 2.1 s with a hash index (`sql_accession_index.patch`). `SELECT *` decodes columns one after another (1.6 s, 0.8 s in parallel). zstd 19 takes twice the time of 17 for 0.5%. | `table.rs:44`, `1258`; `sql.rs:112`, `230` | agent | joins become usable; `table add` 31 s to 19 s. **Done**: rows are stored in catalogue order (`build`: the planned packs; `append`: the archive's genomes, then the new ones); columns at zstd 17; `accession = x` in `genomes` (with or without `--taxon`) and in every table is a hash lookup, under SQLite's default collation only (`COLLATE NOCASE`, `IN`, numbers and NULL give what a scan gives, which a test checks); `SELECT *` and `t.*` decode every column in parallel first. R232's metadata on an archive of R232's 901,340 accessions (tiny genomes), 96 threads: `table add` 35.0 → 18.7 s and 4.2 → 3.6 GB peak, the archive 160.4 → 126.1 MB (the table alone 138.5 → 109.1 MB; 107.5 MB at zstd 19); the same rows, sorted. A join of `genomes` with the table over every genome takes 1.13 s; on `r232_reps.gcz` a self-join of `genomes` on accession 0.65 s; `SELECT *` of one genome 0.40 → 0.27 s |
| E11 | **Encoder memory.** The seed index is rounded up to a power of two (230 MB to 173 MB on a pack of singletons, `index_exact_size_m2.patch`), and every token is held as a 48-byte struct until the pack is parsed (25 MB of an 83 MB peak on a species pack; measured, not built). | `gseq/matcher.rs:74`, `277` | agent. **Partly done**: the seed index has as many buckets as its entries fill (a multiply-shift of the hash in place of its top bits). At seed step 8, 16 threads, two rounds (`e11_index_size.tsv`): the 738-genome pooled set 305,488,999 to 305,459,298 bytes and 6.8 to 6.0 GB peak; Campylobacterales (14,392 genomes) 725,628,939 to 725,511,488 bytes and 28.3–28.8 to 19.6–21.4 GB; CPU time the same within noise; both verify with the binary before the change. **Now done**: a token is 20 bytes, not 48 (32-bit positions, lengths and near shift, and a tag byte; a stream holds fewer than 2^32 symbols), same stream. Smaller than estimated (`e6_e7_e11_timings.tsv`, `--max-memory 0`): at 1 thread, 125 *C. fetus* (one pack) 468 → 463 MB and 400 *C. jejuni* 1.40 → 1.37 GB, archives identical; Campylobacterales at 16 threads 18.0–21.5 GB before and 20.1–22.7 GB after, where which packs run together decides the peak. Both archives verify with 0320bc6 | up to 25% of peak encode memory |
| E12 | **Python.** `get()`, `gene_file()` and `fetch()` decode the pack once per call: 57 genomes of one pack take 42 s one at a time and 1.7 s through `genomes()`. There is no batch call for genes or regions. | `python/src/lib.rs:314`, `387` | agent | about 16x for the genes of a pack. **Done**: `gene_files(accessions, kind)` and `fetch_regions(regions)` decode each pack once (library: `Archive::gene_files_of`); the README points to them and to `genomes(accessions=...)` for several genomes. 60 genomes of one Helicobacter pack, 16 threads: proteins 15.5 s one at a time → 0.54 s, regions 13.5 → 0.44 s, FASTA by `get` 14.0 → 0.51 s by `genomes(accessions=...)`; same results |

Tried and found not worth it: fat LTO, one codegen unit and `target-cpu=x86-64-v3` (within ±5%, inside the run-to-run
spread); largest-pack-first scheduling (no faster, 70% more memory); branch-free renormalisation in the decoder
(slower); reading part of a pack for a one-genome query (4–6 ms of 230 ms).

### 9.3 Compression

| ID | Finding | Evidence | Gain |
|---|---|---|---|
| C1 | After a missed prediction, the base is coded from the order-6 row, which does not know what the predicted base was. In species packs 68–73% of misses are transitions. A small adaptive table of the three other bases, in the context of the predicted base, replaces the row after a miss. It changes the stream format and adds about 2% to decode time. | agent, on 15-genome species packs and pooled test packs (`subst_table_c1_on_d4.patch`); not measured on R232. **Measured, not adopted** (2026-12-22, `c1_subst_table.tsv`; the patch on the current tree, three contexts for the table): 125 *C. fetus* −0.53%, 400 *C. jejuni* −1.04%, 738 pooled genomes −0.49% to −0.70%, and 6,000 random R232 genomes, the nearest to R232's own mix, −0.07% to −0.23%, with decode CPU time +2% to +4% there; all verify. About 0.2% of R232 for a format change and slower streaming | species packs −1.3% to −1.9%; pooled packs −0.07% to −0.25% |
| E3 | Seed step 4, once E2 has paid for it (§9.2). **Measured**, not adopted: build CPU +22–28% against the code with E2. | confirmed on the sparse set and Campylobacterales (`e3_seed_step.log`) | species packs −3.0% to −4.0%, pooled packs −0.3% to −0.6%; about 1.0 GB of R232 (0.75%) |

### 9.4 Quality of life

| ID | Finding | Evidence |
|---|---|---|
| U1 | **A failed build cannot be resumed or salvaged.** One truncated input ends the build and removes the temporary file. `build --keep-going` could finish the other packs, list the failed genomes and exit 1, leaving `append` to add them. | agent. **Done**: with `build --keep-going` each pack checks its own inputs, and a genome whose file is missing, unreadable or found to be corrupt while it is read (a truncated gzip, say) is left out and its pack encoded again without it; a pack with no genome left is not written, and the taxa of left-out genomes are not stored. The archive holds the rest, `<output>.failed.tsv` lists those left out in the genome table's format (the first ten reasons are logged), their genes are left out of `--genes`, and the exit status is 1 with the `append` command that adds them once fixed. Refused with `--dry-run`. Test `keep_going_and_a_dry_run_that_checks`: a missing, a bzip2 and a truncated gzip input, one pack per genome and pooled; the 9 others verify, `append` of the list makes 12, every genome extracts as its input |
| U2 | **`genes add` discards the whole run for one refused genome**, and says so only at the end: one empty GFF among 901,341 cost 1 h 47 min, then 1 h 27 min on the second try. A `--skip-refused` or check-only mode would avoid it. A missing gene file is reported as genes that "do not fit". | agent, from the project's own logs. **Done**: `genes add --skip-refused` stores the genomes that fit and lists those skipped (`--refused` writes them; with `--replace` they keep their old genes); the first refusal is logged when it happens; the error says "refused" and gives each reason, such as a missing file |
| U3 | **`gc_cont` in rebuilt Prodigal files** differs from Prodigal's for 26% of genes, by design; with it masked, all 171 files compared were identical. An extract option that applies Prodigal's own rule would allow checks against GTDB's MD5s and stores nothing. | agent. **Done**: `extract --caller-gc` (Python: `caller_gc=True`). For 2,903 Helicobacter genomes kept without scores, the gene and protein FASTA files are GTDB's byte for byte, and the GFF files too once GTDB's scores are taken out; with `--gene-scores`, Prodigal's, Pyrodigal's and Prodigal-gv's files come back exactly |
| U4 | **`extract -O` overwrites without a word and cannot resume.** `--skip-existing` would skip a pack whose files all exist. | agent. **Done**: an output directory with files in it gets a warning that files of the same names are replaced; `extract -O DIR --skip-existing` leaves out each genome whose files (all those `--files` asks for; no gene files for a genome without genes) exist, so a pack with nothing left to write is not decoded. Files only get their final names when complete, so one that exists is whole. With a tenth of 200,000 files removed: 1.24 s to put them back, 0.25 s when all exist |
| U5 | **`.zst`, `.bz2` and `.xz` inputs are stored as opaque bytes**; the log says only "N genomes stored verbatim". Recognise the magic bytes, decode zstd (already linked) and refuse the others. | agent. **Done**: inputs are recognised by their first bytes, whatever their names; zstd is read like gzip (a zstd genome round-trips with `--verify`), and bzip2 and xz are refused by the input check, before anything is encoded, each named |
| U6 | **A miss gives no help.** `s__Helicobacter pylori` (the archive has `pylori_C`) and an accession without its version get "not found" with no suggestion; 100,000 unknown accessions write 100,000 log lines; `--sql` whose first column is not an accession takes 8 s and prints a line per row. | agent. **Done**: a taxon with no genomes is answered with "did you mean": the name in another case, with its rank prefix, with or without a GTDB suffix (`_C`), else names a few edits away of the same rank; in a lineage, the first rank that matches nothing, among the names under the part that matches. An accession gets its other versions and its GCA/GCF twin. Ten misses are named and a count stands for the rest; a `--sql` none of whose values is an accession is an error naming the first value. On R232: 0.2–0.9 s for a suggestion; 100,000 unknown accessions, 11 log lines in 0.3 s; `--sql "SELECT genus FROM genomes"` 8.1 → 0.74 s, an error. The Python module raises KeyError with the same suggestions |
| U7 | **`--order` and `--representatives` never say how many accessions matched**; a file of unknown accessions is accepted and ignored. | agent. **Done**: `build` and `append` log how many of a file's accessions are genomes to be stored (R232: 901,341 of 901,341 and 199,923 of 199,923); `build` refuses a file none of whose accessions is in the genome table, and `append` warns, since its new genomes may be few |
| U8 | **`build --dry-run` stops after planning** and checks no inputs, output path, tables or genes; `append --dry-run` does more. | agent. **Done**: the dry run makes every check a build makes before it writes (the output path, the tables, the genes table, the pack sizes and every input file), logs each problem, prints the plan and ends with "the dry run found N problems" and exit 1, or "no problems". Same test as U1 (an unwritable output, a missing table and two unreadable inputs: 3 problems, nothing written). A truncated gzip is found only by reading it, which only the build does |
| U9 | **The default memory budget ignores the job's control group**: it reads the root group's limit, so under Slurm or systemd limits it is 80% of the machine. The Python binding has no default budget at all. | reading. **Done**: the budget is 80% of the smaller of MemAvailable and the lowest limit of the process's own control group and every group above it (`/proc/self/cgroup`; version 2 `memory.max` and `memory.high`, version 1 `memory.limit_in_bytes`) (`sysmem.rs`, unit test on a made-up tree of both versions). Python's `Archive()` uses the same default; `max_memory=0` sets no limit. Not tried under a real Slurm job |
| U10 | **Metadata.** The NULL spellings are fixed and miss GTDB's own `na` (`ncbi_isolate` is `"na"` 425,305 times). `table add` shows inferred types only at debug level. `table list` and `table describe` do not exist (`table schema` does). Booleans are 0/1 in SQL but `t`/`f` in the summary. Exported reals are normalised (`0.10` becomes `0.1`). | agent. **Done**: `na` and `n/a` are NULL too (R232: `ncbi_isolate` has 425,586), and so are `none` and `null` in any case (`None`, `NULL`); the inferred types are logged at info, a line per type with up to 12 column names; `table list` and `table describe` are aliases of `table schema`; `--summary` says a boolean is 1 and 0 in SQL; a real column whose every value was written with the same k decimals is stored as real mode 2 and read back and exported with them (readers before U10 refuse mode 2). R232's metadata: 104.0 MB, `table add` 17.5 s. Unit test `reals_keep_their_decimals_and_na_is_missing` |
| U11 | **SQL limits.** A large sort writes temporary files to `/var/tmp` (1.85 GB in the test), although the README says a query cannot write a file. There is no limit on time or memory: a recursive query runs until killed. | agent. **Done**: sorts and temporary tables are held in memory (`temp_store = MEMORY`), with SQLite's heap limited to the memory budget (`--max-memory`; an error says the query needs more); `sql --timeout SECONDS` (Python: `sql(query, timeout=…)`) stops a query, by a progress handler. A 3-million-row `DISTINCT` opened a temporary file before and opens none now (strace); with `--max-memory 50M` it fails with the budget named; an endless recursive query with `--timeout 2` stops after 2.0 s |
| U12 | **Python.** No `with` or `close()`, no batch access to genes, `accessions=` rejects a set, a mistyped taxon returns an empty list, a panic surfaces as `PanicException` (not caught by `except Exception`), and the binding's own test is run by nothing and skips tables and genes. | agent. **Done**: `close()` and `with` (later calls raise ValueError; an iterator already made runs on); `accessions=` takes any iterable of str but not one str; a taxon with no genomes raises KeyError with suggestions (U6), as does a missing accession; a panic inside a call becomes RuntimeError; batch genes are E12's `gene_files`. `tests/test_gcompress.py` covers genes, tables, SQL with its timeout, `close`, sets and the new errors, defaults to the format fixture, and `GCOMPRESS_PYTHON=… cargo test --test python` runs it (it passes on the fixture and on 2,903 Helicobacter genomes) |
| U13 | **Tests.** Nothing pins the on-disk format: with one literal-model constant changed, all 79 tests pass and the binary cannot read existing archives. A small committed archive with expected MD5s would catch it. No command-line test covers genes. `cargo test --no-default-features` fails. The mutation fuzz does not reach the table and gene column parsers (`fuzz_ext.rs` does, and found the overflows of B46). | agent. **Done**: `tests/data/fixture.gcz` (83 kB; made by `tests/data/make_fixture.sh` from six genomes cut from R232, with soft-masked bases, runs of N, IUPAC letters, a genome stored verbatim, CRLF, a pooled pack, a referencing pack from an append, a metadata table, and Prodigal's and Pyrodigal's genes, gene blob versions 1, 3 and 5) must decode to the 26 MD5s of `tests/data/fixture.tsv`: genomes, gene files and table (`tests/format.rs`). With the literal model's `FLAG_RATE` 5 → 4, every other test passes and this one fails; so it does with one word of the GFF writer changed. `prodigal_genes_add_extract_replace_and_drop` (`tests/cli.rs`) runs `genes add` with Prodigal 2.6.3's own files for one genome, extracts them back, and covers a refused GFF, `--refused`, `--replace` and `genes drop`. `cargo test --no-default-features` passes: the two tests that run the binary require the `cli` feature. The column parsers' fuzz is `tests/fuzz_columns.rs` (B46) |
| U14 | **Documentation.** The README says R232 has not been rebuilt with the current literal model, shows "Format (v2)" and a sample `info` with container v1. `rust-version = "1.100"` is a pin, not a minimum: 1.91 builds it. `<ARCHIVE>` has no description in any help text. `clap`, `clap_complete` and `log4rs` are dependencies of the library and of the Python wheel, though only the binary uses them. `sql.rs` allows `unsafe` for the whole module where three items need it. | agent. **Done**: the README gives the rebuilt R232 (132.9 GB, then 135.85 GB with genes, in a current `info` sample) and the container-3 format, with the gene blob versions; `rust-version` is `"1.91"`, which Rust 1.91.0 builds (the toolchain file still selects 1.100.1); every `<ARCHIVE>` has help text; `clap`, `clap_complete` and `log4rs` are the default feature `cli`, which the binary requires and the Python module leaves out (its dependency tree has none of them); `sql.rs` allows `unsafe` on its three `unsafe impl`s only |

### 9.5 Suggested order

1. E1 and E2 (done): the largest gains, no format change. E3 was measured with them and not adopted: 0.75% of R232 for
   a quarter more build time.
2. The bugs that give wrong results or lose work in ordinary use are fixed: B20, B22, B24–B28, B30, B31, B33.
3. The cheap guards are in, and so is the rest of §9.1: B21, B23, B29, B32, B34–B48.
4. U13's format fixture and a genes command-line test, before any further codec change (done).
5. E4, E5 and U2, which together take hours off an R232 build with genes and its verify (all three done, with U3).
6. E10 (usable joins, smaller tables), then U9, U11, U6, U12, E8 and U4 (all done).
7. E6, the rest of E7 and E11, U1, U8 and U10 (all done). C1 was measured on the current codec and not adopted: about
   0.2% on a random sample of R232 for a format change and 2–4% more decode CPU time.

## 10. Third review (2026-12-22)

Scope: the code at commit 9e6d736, with all of the second review's changes in it. Four reviewers each took one
area (container and changes in place; genes and GFF; tables, SQL and Python; command line, planning and FASTA
input and output), and the codec, streaming and point lookups were reviewed directly. The most serious findings were then
run again by hand on an unmodified build. The evidence labels are those of the top of this file. "Prototype"
names the review's patch; they were all applied the same day, with the corrections in [DESIGN.md](DESIGN.md) §25, and
the last words of each row say where it stands.

Patches, tests and scripts are in `bench/review/review3/`. Applied together to a scratch copy (`container_all`,
`genes`, `gff`, `tables_bugs`, `tables_speed`, `cli_all`, `e13_encoder_prefetch`, in that order; the first five and
the last with `-p2` inside `gcompress/`, `cli_all` with `-p1` inside `gcompress/src/`), they build and pass every
existing test and the new `fuzz_gff.rs`. The unmodified binary reads the archives they write. `tables_python.patch`
was tested separately.

Three findings lose stored genomes or a whole archive (B49–B51) and two more can leave one that
cannot be read (B52, B54). Each needs an uncommon combination of commands, but none gives a warning. The sequence codec again
had no bug: 18,000 structured fuzz cases with overflow checks came back exactly, partial decodes included.

### 10.1 Bugs

| ID | Finding | Where | Evidence | Fix |
|---|---|---|---|---|
| B49 | **An old `.appending` file rolls the archive back.** The side file (E6) is believed if it names any complete footer, an older one included, and the next change cuts the file there. It is left behind by a killed append, and is not found again when the archive is reached by another path (a symlink) or cannot be replaced (a directory the user may not write). | `archive.rs:1246`, `1268` | confirmed: an append through `link.gcz` was killed, two appends through `real.gcz` succeeded (30 genomes), and a third was interrupted; `repair link.gcz` left 10 genomes. agent: the unwritable directory, where two later appends exit 0 and two earlier ones are gone | writers and `repair` find the footer by scanning; the side file sits beside the resolved path; a stale one that cannot be removed stops the change. Prototype: `container_all.patch`. **Fixed**, as proposed: test `a_stale_side_file_loses_nothing` |
| B50 | **An output file can overwrite its own input.** `table export A.gcz T -o A.gcz` replaces the archive with a TSV and exits 0. `order -g G -o G` replaces the genome table, and `order -o` and `genes add --refused` write over any file. | `main.rs:1659`, `1868`, `2717`, `1752` | confirmed for `table export` (158 MB became 83 kB); agent for `order`; reading for `--refused` | refuse an output with the device and inode of an input. Prototype: `pipes_and_outputs.patch`, `tables_bugs.patch`. **Fixed**: `order` and `table export` refuse one of their inputs and any gCompress archive, and `genes add --refused` replaces only an earlier list of its own, checked before the genes are read (tests `tables_third_review`, `outputs_booleans_and_options_third_review`) |
| B51 | **`build --force` replaces an archive that is being appended to.** Both commands exit 0 and the appended genomes are gone. `subset` and `compact --force` share the code. | `archive.rs:295` | agent; reading for `subset` and `compact` | hold the existing output's lock until the rename. Prototype: `container_all.patch`. **Fixed**, and the path is checked again once locked: `tests/locks.rs`, for `build`, `subset` and `compact` |
| B52 | **`build --keep-going --table` writes an archive whose table cannot be read.** Rows of the genomes left out stay in the table; when that makes more rows than genomes, `verify`, `sql`, `compact` and `table export` fail. | `archive.rs:367` | confirmed: 6 genomes, one missing, a 6-row table: "table claims 6 rows, more than the archive has genomes" | keep only the rows of stored genomes. Prototype: `container_all.patch`. **Fixed**: test `left_out_and_restored_genomes_with_tables_and_genes` |
| B53 | **`extract --tar` panics for about 1 stream in 20.** The end of the stream can need 10,752 zero bytes and the buffer holds 10,240. | `main.rs:1338`, `1353` | confirmed: 5 of 60 single-genome streams exit 101 with no end marker | one constant. Prototype: `container_all.patch`. **Fixed**: test `tar_streams_of_every_length` |
| B54 | **Changes are planned on a state read before the lock and not checked against it afterwards.** Two overlapping `table add --merge` runs both succeed and one column is lost. If the archive is replaced by a compacted copy while `append` plans, the result cannot be opened or repaired. | `main.rs:1819`, `2744`; `archive.rs:1052` | confirmed for the lost column; agent for the unreadable archive | carry the end and catalogue checksum planned on, and refuse a mismatch; validate `refs`. Prototype: `container_all.patch`. **Fixed**: `tests/locks.rs` |
| B55 | **`--list <(...)` and `--regions <(...)` select nothing.** The point-lookup path (E7) reads the file once and the selection reads it again; a pipe is empty the second time. "Extracting 0 genomes", exit 0. `--genome ""` and an empty list also succeed with nothing. | `main.rs:680`, `1209` | confirmed: 0 files from a pipe, 3 from the same list in a file | read a list once; an empty selection is an error. Prototype: `pipes_and_outputs.patch`. **Fixed**: test `lists_from_pipes_and_tables` |
| B56 | **A misspelt column in double quotes selects every genome.** SQLite reads an unknown `"name"` as text, and text sorts after every number. The README asks for quotes around `"order"`. | `sql.rs:349` | confirmed: with a column `compp`, `"comp" >= 95` returns all 60 genomes | switch that SQLite behaviour off. `country = "Denmark"` then becomes an error that says to use single quotes. Prototype: `tables_bugs.patch`. **Fixed**: test `tables_third_review` |
| B57 | **`table add --merge` blanks the columns the new file does not have**, for every genome in the file, without a warning. The help says "the columns of both are kept". | `table.rs:1361` | confirmed: adding one column emptied the three others in all 60 rows | keep the old value where the file has no such column. This changes documented behaviour, and a unit test pins it. Prototype: `tables_bugs.patch`. **Fixed**; the help, README and METADATA.md say what `--merge` keeps. An empty cell in the new file still replaces the old value |
| B58 | **A wrong translation table is accepted by the `gff` and `ncbi` profiles** and the proteins come out full of stops, without a warning. Only the last codon is checked. | `gff.rs:1292` | confirmed: Bakta GFFs of four genomes that use tables 4 and 25, given 11: 3,022 of 3,621 proteins have a stop inside. With the right tables, none of about 219,000 CDS does (agent) | refuse a genome where 5 or more CDS, and over 5% of them, have one. Prototype: `gff.patch`. **Fixed**: test `gff_files_third_review`; the files of eight callers for 15 genomes give the same genes as before |
| B59 | **A CDS across the origin given as two lines is joined in the wrong order**: the gene and protein extracted are wrong, and nothing is said unless FASTA files are given. The one-line form (end beyond the contig) is right. | `gff.rs:543`, `1312` | confirmed: lines 305..349 and 1..51 give tail before head, no warning | refused with a pointer to the one-line form; joining it correctly needs a new style bit. Prototype: `gff.patch`. **Fixed** by refusing it (same test); joining the two lines correctly is not done |
| B60 | **Comparing a boolean with its own spelling selects wrongly.** GTDB's file and `table export` show `t` and `f`, but `gtdb_representative = 't'` finds nothing and `!= 't'` finds everything. | `sql.rs:75` | confirmed: 0 and 60 of 60, where 20 are true | refuse or warn. No prototype. **Fixed**: refused, with the two values to write instead (`= 1` or `= 0`), for any comparison with text, `IN (…)` and `CASE … WHEN`, in `--where`, `sql` and Python. `= 'yes'` on the catalogue's `verbatim` is too. A name that the query gives to something of its own (`AS`) is left alone |
| B61 | A table column called `rowid` makes `--where` return other genomes. | `sql.rs:439` | confirmed | use a name that is not a column. Prototype: `tables_bugs.patch`. **Fixed**: test `tables_third_review` |
| B62 | gCompress refuses its own extracted Prodigal GFF: "expected attribute conf". The README's advice to extract and build anew therefore loses the genes of a set without scores. | `genes.rs:646` | confirmed on 5 genomes | accept a file without scores when the set keeps none. Prototype: `genes.patch`. **Fixed**: test `gff_files_third_review` |
| B63 | Feature lines without exactly 9 columns are kept as comments: a trailing tab on each line gives "Stored 0 genes", exit 0. | `gff.rs:1154` | confirmed | refuse such a line. Prototype: `gff.patch`. **Fixed**: same test |
| B64 | `order` overflows its stack, or takes quadratic time, on a "species" of unrelated genomes: it peels off one outlier per level. R232's own species are not affected (12 s). | `order.rs:258` | confirmed: 3,000 random genomes take 59 s, and abort with `--sketch 5 --leaf-max 2` | peel in a loop, then halve. 3.3 s for the same set, same order for 2,903 Helicobacter. Prototype: `order_depth.patch`. **Fixed**: unit test with 20,000 unrelated genomes |
| B65 | `pzstd` files are stored as opaque bytes (0 contigs), and `extract` writes compressed data into the `.fna`: they start with a skippable frame, which U5 does not recognise. | `archive.rs:83` | confirmed | accept those magic bytes. Prototype: `lists_and_pzstd.patch`. **Fixed**: test `pzstd_input_and_gzip_output` |
| B66 | An unclosed quote in a CSV takes quadratic time, and the error names the last line rather than the one at fault. | `table.rs:1174` | confirmed: 10,000 lines 1.7 s, 20,000 lines 6.7 s | split again only when a line has a quote. Prototype: `tables_bugs.patch`. **Fixed**: test `tables_third_review` |
| B67 | `append --genes` stops after the genomes are committed when a restored genome already has its genes (rest of B39). | `main.rs:2790` | agent | skip those rows. Prototype: `container_all.patch`. **Fixed**: test `left_out_and_restored_genomes_with_tables_and_genes` |
| B68 | Python: the smallest `max_memory` of any archive limits every later query in the process, even after `close()` (rest of U11). | `sql.rs:346` | agent | set the limit by the C call on each open. Prototype: `tables_bugs.patch`. **Fixed**: checked in `python/tests/test_gcompress.py` |
| B69 | A small hostile gene set can demand unbounded memory: 1.27 kB of genes took 26 GB to add. | `gff.rs:563`, `genes.rs:932` | agent | cap a genome's summed gene bases. No prototype. **Fixed**: refused beyond 16 times the genome's bases (plus 1 MB), when genes are added and when they are read. 400 genes that each cover a 2 Mbp genome took 4.2 GB and 11 s, and are refused in 0.05 s with 16 MB |
| B70 | Overflow in five places of the generic gene column parser, in debug builds only (rest of B46). | `gff.rs:1848-1871`, `genes.rs:371` | agent, found by `fuzz_gff.rs` | Prototype: `genes.patch`, `gff.patch`; add the fuzz test. **Fixed**: `tests/fuzz_gff.rs`, and `fuzz_columns` at 2,000 iterations, pass with overflow checks |
| B71 | `subset` can fail on a valid table: one long text value passes in a table of 40 rows and not in one of 1. | `table.rs:58`, `755` | agent | raise the bound's floor. Prototype: `tables_bugs.patch`. **Fixed**: test `tables_third_review` |
| B72 | A header row in a list counts as a missing accession, so a list cut from GTDB's metadata, or from `list --long`, ends with exit 1. | `plan.rs:206` | confirmed | skip a first `accession`. Prototype: `lists_and_pzstd.patch`. **Fixed**: test `lists_from_pipes_and_tables` |

Smaller ones, all agent. All are fixed, or said where a user meets them:

- `1.10` and `1E5` are still stored as numbers, since a column of numbers is worth more than its spelling; `table
  add` now warns of a column that looks like versions or identifiers and names `--types COLUMN=text`. None of the
  113 columns of GTDB's metadata gets the warning.
- `--null` with `-O`, `-c` or `--tar`, and `--region` with `--skip-existing` or `--caller-gc`, are errors.
- SIGTERM and Ctrl-C leave nothing of an `extract` (4 of 4 runs); only SIGKILL does, which no program can catch, and
  the README says so. A file that a thread was about to make when the signal came is now removed too.
- The order of a tar stream does vary; the comment was wrong, and is corrected.
- Genes that share an ID and are each complete, from start to stop codon, are refused. A gene or protein FASTA whose
  sequences are mostly not those of the genes gets a warning that names the genome. Neither is triggered by the files of
  ten gene callers for 15 genomes, or by NCBI's GFF files of 200 Helicobacter.
- An ID used again on another contig or strand of a genome is named as the reason when its genes are refused, and `extract
  -c` warns that gene names may repeat between genomes unless `--tag-headers` is given.
- In Python, Ctrl-C stops a query, and `close()` works while other threads are in calls, which then finish.

As they were found:

- **Changes in place.** A reader can fail with "failed to fill whole buffer" while a writer cuts the file back.
  With `--keep-going`, refused genes stop the command before `.failed.tsv` is written, and a later clean build
  leaves an old one. A file-size limit (`ulimit -f`) kills the process and leaves `<out>.tmp`.
  All are in `container_all.patch`.
- **Tables.** Type inference respells some values, though the README says it never does: `+61412345678` loses its
  plus, `1.10` in a column of versions becomes `1.1`, and `1E5` becomes `100000`. Column names with a tab break
  the header of `table export` and `table schema`.
- **Python.** `to_dict()` drops one of two columns with the same name; a `genomes()` iterator continued after
  `fork` hangs; `close()` fails while another thread is in a call; Ctrl-C does not stop a query.
- **Command line.** `extract --null -O DIR` writes nothing and exits 0 (confirmed). `--region` ignores
  `--skip-existing` and `--caller-gc`. A killed `extract` leaves an empty `.gcompress-PID.tmp` directory. The
  order of genomes in a tar stream varies between runs, though a comment says it does not.
- **Genes.** A CRLF GFF is refused with a misleading message. Two complete genes that share an ID become one. A
  FASTA that does not match the genome is stored as corrections, with a line at INFO level only.

### 10.2 Speed and memory

| ID | Finding | Where | Evidence | Gain |
|---|---|---|---|---|
| E13 | **Match finding.** Reverse-complement matches are extended a byte at a time, and the first comparison at a candidate waits for memory. Comparing 8 bases at a time, and prefetching the candidates' sequence 8 positions ahead, gives the same bytes. | `gseq/matcher.rs` | confirmed: two pooled packs on one thread, 44.6 to 37.3 s and 30.6 to 25.7 s; a species pack 13.8 to 13.6 s; 150 genomes on 6 threads 103 to 89 CPU-seconds, archives of equal size; the output of 18,000 fuzz cases is identical | about 16% of encoding on pooled packs, next to nothing on species packs. No format change. Prototype: `e13_encoder_prefetch.patch`. **Done**: 298 genomes of pooled packs rebuilt at 12 threads in 32.3 s and 174 CPU-seconds, against 38.6 s and 203 |
| E14 | **`extract --gzip` spends nearly all its time in zlib's match search, which does not pay on DNA.** An encoder that uses Huffman codes and only looks for runs is faster and its files are smaller. | `main.rs:1375`, `1402` | confirmed on 593 genomes (2.5 GB), `--tar --gzip 6`, 12 threads: 18.0–18.8 s to 3.8 s, 739 to 716 MB, against 3.7 s without gzip; every genome's MD5 matches after `gzip -d`. agent: 4.8 GB of Helicobacter 82 to 7.3 s | gzip output at almost the speed of plain output. About 300 lines, no new dependency. Prototype: `dna_gzip.patch`. **Done**, with one change. The encoder takes no matches between headers, so genomes in thousands of short contigs came out up to 21% larger than with zlib: a genome whose headers are more than 2% of the file (about 0.4% of R232, estimated) is left to zlib. The rest of 197 genomes were 2–12% smaller than at level 6. 298 genomes of pooled packs: 10.8 to 4.8 s, 3.5% smaller |
| E15 | **Every small change recompresses the whole catalogue** at zstd level 19. Sections that did not change can be copied. | `catalog.rs:91`, `archive.rs:316` | agent, with R232's catalogue: `table add` 5.4 to 2.2 s (24 to 2 CPU-seconds), `append` of one genome 4.4 to 1.7 s | Prototype: `container_all.patch`. **Done**; run again with R232's catalogue in a stand-in file: `table add` 6.2 to 2.2 s, 30 to 2 CPU-seconds, the same listing |
| E16 | **Rendering genes** copies every gene even for GFF only, reads contigs a byte at a time, and the `gff` and `ncbi` profiles do not use E5's table. | `genes.rs:224`, `932`; `gff.rs:371` | confirmed with all patches together, 2,903 Helicobacter at 12 threads: `verify` 45 to 40 CPU-seconds (12.3 to 10.6 s), proteins 41 to 34 CPU-seconds (10.4 to 8.5 s) | Prototype: `genes.patch`, `gff.patch`. **Done**; the gene files of 2,903 Helicobacter are the same bytes |
| E17 | **The 129 GB for a genus's proteins** ([DESIGN.md](DESIGN.md) §24) is one decoded pack of up to 2 GB for each of 64 threads, not the genes. | `archive.rs:2125-2188` | agent: 24 packs of proteins at 12 threads take 34.7 s and 24.6 GB, or 46.4 s and 4.6 GB with `--max-memory 6G` | start fewer packs and render each in parallel. **Done**: 129 to 20 GB for the genus, 50 to 52–54 s without writing the files; `verify` with genes 49–55 to 13–15 GB on 1,831 genomes ([DESIGN.md](DESIGN.md) §25). All of R232: `verify` with genes 16 min 58 s and 85 GB to 14 min 31 s and 30 GB, after a fix: E17 first made it 29 min 11 s, with threads waiting for the allocator |
| E18 | **`genes add` memory for the `ncbi` and `gff` profiles** grows with the pack and is not in the budget: every genome is held as parsed lines. | `archive.rs:2351-2364`, `2428` | agent: 40 *E. coli* at one thread take 845 MB for PGAP files, 223 MB for Prodigal; about 6 GB a thread for a full pack is an extrapolation | share the repeated strings, and count it. **Done** another way: a genome's genes are turned into compressed columns once checked, and all of it is counted. 120 *E. coli*: 2.7 to 1.3 GB on one thread; at 24 threads with `--max-memory 1500M` 4.2 to 1.8 GB, and 56 to 8 s without a limit, since columns are now compressed in parallel. The stored bytes are the same |
| E19 | **`append --order` is quadratic in the new genomes of a species.** | `archive.rs:946` | agent: 40,000 genomes 19 to 0.03 s, same plans in 3,000 random cases | Prototype: `container_all.patch`. **Done** |
| E20 | **Tables.** `table add` inflates and parses on one thread, `--merge` holds both tables, `schema --summary` keeps every column, and Python makes one string per cell. | `table.rs`, `sql.rs`, `python/src/lib.rs` | agent, 901,341 rows: `table add` 20.0 to 16–18 s, `--merge` 23–25 to 17.7 s, `--summary` 2.0 to 1.3 GB; a Python text column 56 to 6 ms | Prototype: `tables_speed.patch`, `tables_python.patch`. **Done** |

**Point lookups on R232** take 0.1–2 s. The slow ones, and the ones that use 0.9–1.6 GB, are genomes near the end
of a large pack: everything before them in the pack has to be decoded (checked on three: they start 0.85, 1.07
and 1.58 Gb into their packs). This is what `--anchors` avoids, at a cost in size ([DESIGN.md](DESIGN.md) §12.3); it is not a fault.

### 10.3 Quality of life

| ID | Finding | Evidence |
|---|---|---|
| U15 | **One damaged pack hides the rest.** `verify` names only the first bad pack, and `extract --all -O` stops there, losing intact packs that were in progress. `verify` could list every bad pack with its genomes, and `extract --keep-going` could skip them. | confirmed for `verify --quick`, with packs 1 and 5 of 12 damaged; agent for `extract`. **Done**: `verify`, quick or not, checks everything and names each damaged pack, gene blob and table with its genomes; `extract --keep-going` writes the rest and exits 1; `--damaged FILE` lists the genomes for both (test `damage_is_listed_and_the_rest_extracted`) |
| U16 | **`append -g` with an empty taxonomy column erases the stored taxonomy** of the genomes in it; the log says only "N reclassified". Keep the stored one when the field is empty, and warn when most genomes change. | confirmed on 3 of 60 genomes. **Done**: an empty field keeps the stored taxonomy, also of a removed genome that is restored, and a table that changes more than half of the genomes it shares with the archive gets a warning with an example (test `an_empty_taxonomy_keeps_the_stored_one`) |
| U17 | **Representatives cannot be selected** in an archive built with `--representatives` unless it has a metadata table: the flag is not stored. One bit per genome would give `--representatives` for selections and a column. | agent. **Done**: `--representatives` selects them, `species_representative` is a column, and `append --representatives FILE` marks them in an existing archive (catalogue version 6, only where genomes are marked; test `representatives_are_marked_and_selected`) |
| U18 | **`list` prints nothing if one accession is missing**, while `extract` writes what it found. | confirmed. Prototype: `lists_and_pzstd.patch`. **Done**; nothing is printed when nothing was found |
| U19 | **Selections that find nothing.** `species = 's__Helicobacter pylori'` gives no hint that columns have no prefix, while `--taxon` needs one. An empty `--where` exits 0 and an empty `--taxon` exits 1. | agent; the exit code was seen again by hand. **Done**: a query that finds nothing says so when a rank's prefix is the cause, and selecting no genome exits 1 however it was asked (test `hints_and_small_requests`) |
| U20 | **Smaller requests.** `taxa` takes no selection and refuses `-r species`; `--genome A,B` is refused although `--columns` and `--files` take commas; CRLF genomes are reported as "not FASTA"; `info` prints the builder's absolute paths, which a published archive would show. | agent. **Done**, all four. Archives keep file names only from now on; paths already in an archive are not shown, but stay in its bytes |

### 10.4 Checked and found sound

- **Changes in place.** A random test against a model (`model.py`) ran about 15,100 steps with 6,200 kills, with
  readers alongside, and found no lost, wrong or unreadable state. It covers one path and one writer, so not
  B49, B51 or B54. An archive cut at any of 15,566 points opens as the state before the change.
- **Genomes.** 38 odd FASTA files came back byte for byte through every codec and output form. Truncated and
  corrupt gzip and zstd are refused.
- **Genes.** No accepted GFF came back with different bytes; 30,000 damaged gene blobs gave no panic.
- **Tables.** All 901,341 x 113 cells of R232's metadata agree with GTDB's files, apart from the known
  respellings. SQL cannot write, attach or load anything.
- **Memory.** `--max-memory` holds: 431 MB for a 400 MB budget, against 1,035 MB without. No deadlock with a
  1 MB budget on one thread.

Not covered: a real `append` or `compact` of R232, locking on NFS, power loss, `to_pandas` and `to_polars` (not
installed here), and the progress bar on a terminal.

### 10.5 What is left, in suggested order

Nothing: every item of this review is fixed or done. `genes add` was not measured again on all of R232 after E17 and E18.

## 11. Timing and size against earlier versions (2026-12-23)

gCompress has no tagged releases, so eight commits stand for them. All were built with the same compiler (Rust 1.100.1)
and run on the same data with 32 threads, one run at a time, the versions in turn, with the CPU use of other
programs recorded (`bench/review/timing/`: scripts, `results.tsv`). The reads use R232's whole catalogue (901,341
genomes) and every 60th pack (14,539 genomes, 55 GB of FASTA). An operation that a version lacks, or an archive
that it cannot read, is a dash; the runs of the first version on archives of its own are in `results.tsv`.

| Seconds (median) | 1b891b1 first | f4a5153 format | a3fa00b genes | 1226a22 | 9e6d736 2nd review | 402d882 3rd review | a9499aa E17 | e26e398 now |
|---|---|---|---|---|---|---|---|---|
| Build 1,500 genomes (5 Gbp) | 39.0 | 38.4 | 38.1 | 24.4 | 23.9 | 24.4 | 24.0 | 24.8 |
| Append 750 genomes to 750 | 105.9 | 95.3 | 95.3 | 74.8 | 73.6 | 64.1 | 63.6 | 64.4 |
| `genes add`, Prodigal, 1,500 genomes | – | – | 9.24 | 8.98 | 6.47 | 6.62 | 5.03 | 4.92 |
| `genes add`, NCBI, 119 *E. coli* | – | – | – | 33.0 | 32.7 | 33.5 | 9.21 | 8.44 |
| `table add`, R232 metadata | – | – | 33.7 | 33.8 | 24.2 | 19.9 | 19.8 | 19.5 |
| Extract 14,539 genomes, no output | – | – | – | 9.09 | – | 9.66 | – | 8.85 |
| `verify`, 14,539 genomes | – | – | – | 10.2 | – | 10.2 | – | 10.3 |
| `verify` with genes | – | – | 61.4 | 64.8 | 28.6 | 24.4 | 25.5 | 19.0 |
| Proteins of 14,539 genomes | – | – | 63.0 | 57.5 | 23.6 | 19.4 | 21.7 | 16.6 |
| 200 random genomes | – | 3.26 | 3.31 | 2.50 | 2.43 | 2.43 | 2.46 | 2.42 |
| *Helicobacter* to files | – | 5.33 | 5.24 | 4.98 | 4.91 | 4.93 | 4.98 | 5.00 |
| *Helicobacter* to a pipe | – | 5.78 | 5.75 | 5.59 | 5.38 | 5.45 | 5.52 | 5.43 |
| *Helicobacter*, gzip | – | 11.3 | 11.2 | 11.3 | 11.2 | 5.03 | 5.04 | 5.02 |
| One genome, front of its pack | – | 0.29 | 0.29 | 0.25 | 0.17 | 0.17 | 0.17 | 0.17 |
| One genome, end of its pack | – | 0.96 | 0.95 | 0.82 | 0.74 | 0.74 | 0.75 | 0.73 |
| `list` one genome | – | 0.17 | 0.17 | 0.16 | 0.09 | 0.09 | 0.09 | 0.09 |
| `taxa -r g` | – | 0.43 | 0.41 | 0.41 | 0.35 | 0.35 | 0.37 | 0.37 |
| `sql`, genomes per genus | – | – | 0.73 | 0.70 | 0.75 | 0.67 | 0.67 | 0.67 |
| `subset` by genus | – | 0.79 | 0.79 | 0.79 | 0.73 | 0.73 | 0.77 | 0.76 |

**No operation is slower than in an earlier version** by more than the runs of one version differ. The table's
rows for extraction and `verify` without genes are repeats, since another job used about 54 cores during the first
runs. All of R232, `verify` with genes at 64 threads, is in [DESIGN.md](DESIGN.md) §25.

### 11.1 Size

The same 1,500 genomes (three *E. coli* packs, 13 pooled ones):

| Commit | Archive | Reason |
|---|---|---|
| 1b891b1 to 84796f2 | 319.68–319.69 MB | |
| 4786e10 to e81d2f9 | 320.84 MB, +0.36% | the single-table literal model (S4), chosen for decoding speed |
| 740c286 to now | 320.91 MB, +0.02% | the seed index without rounding up to a power of two (E11), chosen for build memory |

Both steps come from changes made on purpose, and nothing else changed the size by more than a few bytes. Two findings
differ from what was recorded then:

- S4 was expected to leave pooled packs the same size or smaller. Here all 13 grew, by 0.14–1.30%; these are
  *Helicobacter*, Lachnospiraceae and Thermoproteota. R232 as a whole became 0.36% smaller between its two builds,
  which also differ in the order of representatives.
- E11 made the archives it was measured on smaller. Here the two large *E. coli* packs grew by 0.28%, and pooled
  packs changed by −0.10% to +0.01%. Packs of one species are 9% of R232.

After an append, the archives show the same steps (308.15, 309.08 and 309.20 MB). Prodigal's genes add 5.69 MB and
the NCBI genes 6.56 MB in every version that has them; the metadata table shrank from 320 to 289 KB.

### 11.2 What can still be faster

| ID | Finding | Measured | Gain |
|---|---|---|---|
| P1 | **Indexing a reference pack** (`gseq/matcher.rs:499-502`) misses the cache at every entry. The loop below it does the same in batches with prefetching (E2), but this one was left out. | confirmed, `index_reference_in_batches.patch`: append 204 to 168 CPU-seconds, 63.9 to 60.1 s, the same packs | 18% less CPU for an append with reference packs. **Done** |
| P2 | **An append lasts as long as its largest pack**, which is encoded on one thread: threads were idle in 80% of samples. Smaller new packs help, and they still refer to the old ones. | confirmed with the option that exists, with P1: `--max-pack-bases` of 2000M, 400M, 250M and 120M takes 61.9, 50.7, 36.3 and 25.0 s, for +0, +0.16, +0.31 and +0.89% in size, 9, 15, 18 and 31 GB, and 177, 186, 193 and 368 CPU-seconds. Extracting all of it takes 7.7, 7.0, 5.7 and 4.8 s | **Done**, but not with 250M for all: see below |
| P3 | **Extracting an updated archive copied each reference pack twice** (`gseq/mod.rs` `sym_buf`, `pack.rs` `symbols`), into new memory each time. | confirmed on R226 updated to R232 ([DESIGN.md](DESIGN.md) §26): all genomes in 22 min 11 s and 87 GB, half of the CPU time in the kernel | 10 min 38 s and 42 GB, against 8 min 26 s for a fresh archive under similar load. **Done**: the buffer is handed on, and symbols are converted 64 at a time |

P2 was first proposed as a default of 250M. On a larger append (3,000 *E. coli* and 600 other genomes to 1,000) that took
the same 59 s as 2000M, with 1,457 against 591 CPU-seconds and an archive 3.1% larger: every new pack indexes its whole
reference again, up to 2 Gbp for *E. coli*. Splitting at an eighth of the new sequence kept the large append as it was, but
saved 3 of 27.5 s on a small one for 63% more CPU. A new pack is now split at the size of its reference pack, but not below
250 Mbp, so that indexing does not outweigh encoding. `--max-pack-bases` is still taken as it is given, and packs without a
reference are split as before (test `check_append_split`). Two runs each, with P1, 32 threads:

| Append | 2000M | New default |
|---|---|---|
| the 750 genomes of the table above | 61 s, 174 CPU-seconds, 9.2 GB, 309.20 MB | 37 s, 178 CPU-seconds, 9.6 GB, 309.83 MB (+0.21%) |
| 300 *E. coli* and 300 others to 1,000 genomes | 28 s, 128 CPU-seconds, 7.3 GB, 341.76 MB | 21–22 s, 137 CPU-seconds, 10–11 GB, 342.35 MB (+0.17%) |
| 3,000 *E. coli* and 600 others to 1,000 genomes | 56–60 s, 507 CPU-seconds, 48 GB, 476.14 MB | 38–48 s, 680 CPU-seconds, 64 GB, 482.19 MB (+1.3%) |

Large species of R232 have reference packs of about 2 Gbp, which are not split any further than before. An append of a whole
release, R226 to R232, was run later: 1 h 1 min, 0.21% larger than a fresh build ([DESIGN.md](DESIGN.md) §26).

Measured and not worth it: reading and hashing the input on other threads (a build 3% faster, an append 3% on top of P1);
counting GC and complementing genes many bases at a time (`verify` with genes 1–3% less CPU, no less time).

Where the rest of the time goes: extraction is 96% sequence decoding (literals 55%, range coder 26%), which E1 and E13
have already worked on. `verify` with genes spends 57% on rebuilding genes, spread over many lines, none above
4%. From 8 to 64 threads, extraction runs 4.4 times as fast and `verify` with genes 4.1 times.

## 12. Outside review (2026-12-23)

Another reviewer (Gemini) went through commit ffd37fd. Each finding was checked here against the code, and the main ones by
running them. The ids are that review's own, and are not those of the sections above.

### 12.1 Bugs

| ID | Finding | Evidence | Now |
|---|---|---|---|
| B1 | `list --genome` of a genome that is no representative left `species_representative` empty instead of `no`. | confirmed | **fixed** |
| B2 | Python's `set_threads` after `fork` dropped a thread pool of the parent. | reading; 200 forks showed no hang | **fixed**, as in `pool()` |
| B3 | SQLite's memory limit is one for the process, so archives with different budgets share it. | reading | documented for Python |
| B4 | In anchor mode the decoder did not check that a far match and a copy's length stay within the anchors and the genome's own block. | reading | **fixed**, test `copies_stay_in_scope`. The check was too strict at first and refused sound `--anchors` archives; corrected the same day ([DESIGN.md](DESIGN.md) §28) |
| B5 | `table add --merge` forgot the types of the stored columns: a version `1.10` became `1.1`, with a warning. | confirmed | **fixed**: text stays text and real stays real (§13, B5) |
| B6 | A catalogue of version 1 or 2 was decompressed without a size limit. | reading | **fixed** |
| B7 | Opening an archive did not check where its gene blobs lie. | reading | **fixed** |
| B8 | A damaged key column of a table might be skipped. | reading | not a bug: loading the table already decodes that column and fails |
| B9 | `order --tree` ignored quoted leaf names. GTDB's trees have none. | confirmed | **fixed** |
| B10 | `extract --files proteins --skip-existing` counted genomes without genes as already there. | confirmed | **fixed** |
| B11 | `append --representatives` did not put representatives first in packs with a reference. | confirmed: some 14,000 in R226 updated to R232 | **fixed** for new appends |
| B12 | A GFF whose `##FASTA` section starts with a contig shorter than the lines was refused. | confirmed | **fixed** |
| B13, B14 | `repair` did not check that the file was not replaced meanwhile, nor `table drop` that the archive had not changed. | reading | **fixed**; no test, as they need a race |
| B15 | `accession = 1.5` in SQL found nothing where a scan does. | reading | **fixed** |
| B16 | The default memory budget ignored what other programs in the same control group use. | reading | **fixed** |
| B17–B19 | Crafted gene blobs and pack directories: an unchecked sum, two line widths for one record, a gene shorter than a codon. | reading | **fixed** |
| B20, B21 | Timestamps with impossible days; a byte order mark followed by a space. | reading | **fixed** |
| B22 | Python's `fetch_regions` raised `ValueError` for a missing accession, not `KeyError`; `caller_gc=True` was ignored for genes that are not Prodigal's. | confirmed; reading | **fixed**: `KeyError`, and `ValueError` |

`info` also showed changes of gene sets as part of the build, and counted only appends among the changes that left old
catalogues: both fixed. The command-line test `outside_review` covers most of these.

### 12.2 Speed and compression

| ID | Finding | Measured | Now |
|---|---|---|---|
| E3 | `build --genes` and `append --genes` opened the gene files one by one. | 45 ms a file on the network file system, 6 ms on 8 threads: about 11 hours against 1.5 for R232's 901,340 | **done**, on all threads; not timed on all of R232 |
| C2 | Matches are chosen as if every literal cost 2 bits. | the R232 sample −1.37%, Campylobacterales −6.30% ([DESIGN.md](DESIGN.md) §27) | **done** |
| C2, second half | A match is taken before the next positions are searched for a better one. | the R232 sample another −0.52% (species packs −3.61%), Campylobacterales −1.57%; 4–16% more CPU time to build, reading unchanged ([DESIGN.md](DESIGN.md) §28) | **done** |
| C5 | Model transitions apart from transversions. | −0.44% on pooled and −0.79% on species packs, but pooled packs decode 6% slower and the format changes | **dropped**: too little for slower reading |
| C1, C6 | Fewer index entries in long matches; literal contexts of 7 or 8 bases, or other rates. | C1 +0.04%; C6 +0.06% to +0.64% | **dropped** |
| E1 | A string is allocated for each gene's GC. | `verify` of 26 million genes: no difference | **dropped** |
| E2 | Genes are translated for each candidate header style. | 15% of the time of `genes add` for *E. coli* with FASTA files, none without | **dropped** |
| E5 | K-mers are hashed twice when indexed. | 2% slower on one pack, 3% faster on another | **dropped** |
| E4 | The names suggested for a misspelt taxon are found slowly. | R232, median of five: a species 1.02 → 0.51 s, a genus 0.65 → 0.43 s (0.17 s of it opens the archive); the same suggestions for 12 names | **done** |
| E8 | A Python iterator waits for its next genome on a thread of the pool, which other calls need. | a `contigs()` beside an iterator with one thread: 0.72 → 0.0006 s; no difference with the default threads | **done** |
| E10 | `, *` inside a text in SQL reads every column. | such a query on R232's 113 columns 0.94 → 0.48 s | **done** |
| E11 | An MD5 is formatted byte by byte. | `list --columns accession,md5` of R232 1.17 → 0.36 s, Python's `entries()` 1.9 → 1.1 s | **done**; the rest of E11 was only read |

C8 (CRLF files) helps nothing in GTDB: R232 has no genome stored byte for byte. C3, C4, C7, C9, E6, E7 and E9 were only read; none
looked worth more than a small gain.

### 12.3 Features it suggests

**Done** (test `outside_review_small_batch`, and `check_representatives` and `check_type_hints` of the Python test):

- `build --genes` and `append --genes` take the genes of NCBI, Bakta, Prokka and others with `--gene-profile`. Scores
  asked for with these are refused before anything is built.
- `stats` prints `tables`, `table_bytes`, `gene_sets`, `genes`, `gene_bytes`, `unused_bytes` and `trailing_bytes`.
- Tables and gene files compressed with bzip2 or xz are refused by name, and those that pzstd wrote are read.
- Python: type hints (`gcompress.pyi`), `representatives=True` and `has_representatives`.
- Python: `iter_gene_files` gives gene files one genome at a time (library: `Archive::stream_gene_files`; test
  `gene_files_as_a_stream`). The proteins of 3,000 Campylobacterales, 2.4 GB, on 16 threads: 2.4 s and 4.6 GB, against 4.0 s
  and 5.4 GB with `gene_files`, whose memory grows with the selection.

**Open**, none of it needed for a release:

- Python: tables to pandas or polars without a Python object for each value. It matters for very large tables.
- `build --table` and `append --table` with the `--types`, `--null` and `--merge` of `table add`.
- Splitting `main.rs`.
- Compression, not tested: C3 and C9 for tables (0.1 GB of R232) and gene coordinates (2.9 GB); C4, species that are not in the tree by GC content.
  C7 and E6 need a new format version for very little.

## 13. Second outside review (2026-12-23)

A second review by the same reviewer (Gemini), of commit 342c427, checked in the same way. The ids are again
that review's own. Tests: `build_with_genes_is_all_or_nothing` and `outside_review_two` (command line),
`library_strips_gtdb_prefixes` (library), `sections_share_a_budget` (unit), and additions to `outside_review`,
`prefix_decode_matches_full_decode` and the Python test. 150 tests, the fuzz runs with overflow checks, the Python test and clippy (1.100.1
and 1.91) pass.

### 13.1 Bugs

| ID | Finding | Evidence | Now |
|---|---|---|---|
| B1 | The library did not take `RS_` and `GB_` off accessions: `add_genes` panicked, and `build_archive` stored genomes that no query finds. The command-line tool was not affected. | confirmed | **fixed** for genomes, genes, representatives and new taxonomies; a genome given under two spellings is refused |
| B2 | `build --genes --force` replaced the old archive before the genes were checked. A refused gene file left an archive without genes in its place. | confirmed | **fixed**: all or nothing, and the new archive is kept as `NAME.without-genes.gcz` ([DESIGN.md](DESIGN.md) §29) |
| B3 | GFF files with a `##FASTA` section: refused if only a later contig has a description, or if sequences are on one line of more than 255 letters; the difference reported could be one that Prokka's `N` explains; CRLF line ends were not named as the cause. | confirmed | **fixed** |
| B4 | Python passed over empty accessions. | confirmed | **fixed**: `KeyError` |
| B5 | `table add --merge --null VALUE` also emptied stored cells that hold that value. A stored column of real numbers could turn into text, one without values lost its type, and a stored value that did not fit was reported as a line of the new file. | confirmed | **fixed**. New numbers with more digits than a real holds are rounded with a warning; until now they turned the column into text or integers |
| B6 | `append --table` ordered the rows as if the new genomes came in the order of the input. | confirmed; costs size only | **fixed** |
| B7 | Packs that share a reference pack held its symbols longer than needed, and `--max-memory` counted them once. | confirmed: nine packs, 3.0 GB on 8 threads | **fixed**: 1–7% less memory in that case, and the estimate is right |
| B8 | SQL: quoted column names with spaces were not loaded ahead; an escaped quote confused the hint about prefixes. | the first confirmed (speed only), the second not: that example works, but an apostrophe in a comment did it | **fixed** |
| B9 | The sections of a catalogue had a size limit each, but none together. | reading | **fixed**: 4 GiB |
| B10 | `genes drop` with an empty list wrote a new catalogue, and named a genome twice; `subset` without representatives forgot that the archive marks them. | confirmed | **fixed** |
| B11 | Two clippy errors with Rust 1.91. | confirmed with 1.91; the pinned toolchain had none | **fixed** |

### 13.2 Speed, compression and features

| ID | Finding | Measured | Now |
|---|---|---|---|
| E3 | Partial decoding reserves memory for the whole pack. | with a reference pack: first genome 2.9 → 1.8 GB and 6% faster; without one, the memory is never touched | **done** for packs with a reference |
| E6 | `extract --files` without `genome` decodes genomes that have no genes. | not timed; it saves the decoding of those genomes | **done**. The other half, `stats`, was only read |
| E1 | `build --genes` decodes the archive again. | 4.5 of 59 s for 300 genomes | **open**, a small gain |
| E2 | One thread encodes a large species. | about 7% less build time, but archives with anchors grow 2–25% | **dropped** |
| E4, E8 | Reading less of the catalogue; one pass fewer in `dnagz`. | no gain | **dropped** |
| E7 | Distances in `order` on more threads. | 12 s of 33 min | **dropped** |
| C1 | A literal's price just after a match. | −0.08% on pooled packs, +0.23% on species packs | **dropped** |
| C2 | Lazy matching. | done before (§12.2) | **done** |
| C6 | A transform for the header stream. | that stream is 766 MB of R232's 135.9 GB: 0.3% at best, with a new format | **dropped** |

E5, E9, C3–C5 and C7 were only read, or are the open items of §12.3 again. Of the features, `iter_gene_files` was done before. `--json` for
`info`, `stats` and `table schema`, and more metadata in the Python wheel, are **open** and optional.

## 14. Fourth review (2026-12-24)

A review of everything the two outside reviews changed (commits 5a4b538, 342c427, cdd8417 and 33434ad; 2,261 lines added in 29
files) and of the code those changes rely on. Three independent reviewers read one part each (the sequence codec and packs; the
archive, catalogue and commands; tables, SQL, genes and Python) and tested what they suspected. Every finding below that is
marked confirmed was then run again here. The review changed nothing; the fixes followed it and are in the last column, with
how they work in [DESIGN.md](DESIGN.md) §30.

### 14.1 Findings

"Since" says whether the outside reviews' changes brought the finding in, or whether it was there before them (checked with the
build of ffd37fd).

| ID | Finding | Evidence | Since | Now |
|---|---|---|---|---|
| B73 | `table add --merge` with several files that have different columns empties stored values: a file's rows get an empty cell for the columns only another file has, and the merge takes that for a value. `table add a.gcz t f1.tsv f2.tsv --merge`, where `f1` has column `x` and `f2` column `y`, loses the stored `y` of `f1`'s genomes and the stored `x` of `f2`'s. No warning. Two commands, one file each, are right. GTDB's two metadata files have the same columns. | confirmed | before | **fixed**: a file changes only the columns it has, for its own rows; the repro keeps every stored value. A column a file lacks is still empty for a genome that is new to the table |
| B74 | A merge turns a stored boolean, date or integer column into text when one new value is spelt another way (`true` where `t` is stored, `2021-3-05`), and says so only in the list of column types. `--where "is_rep = 1"` then finds nothing: 3 genomes before, 0 after. | confirmed | before | **fixed**, as agreed: the column keeps its type and the value is refused, with its file and line and `--types COLUMN=text` as the way to make the column text. Nothing is written. Integers still become real with a number that is none, since no value changes |
| B75 | A merge into a column of real numbers that all had the same decimals writes `0.10` back as `0.1` without the warning that a plain `table add` gives. The values are the same. | confirmed | 33434ad (§13, B5) | **fixed**: the warning is back (`"0.10" is written back as 0.1`) |
| B76 | `--max-memory` does not hold within a group of packs that share a reference pack: all of them are decoded at once, each behind its copy of the reference. Nine packs on one reference of R226 updated to R232, 8 threads: 2.9 GB with a budget of 1 GB and with none. The estimate (§13, B7) is right; nothing acts on it inside the group. | confirmed | before | **fixed**: a group that is over the budget by itself still runs alone, and its packs are then decoded only as they fit. The same nine packs, 8 threads, budget 1 GB: 0.98 GB instead of 2.85 GB, in 22 s instead of 7 s; without a budget as before (2.9 GB, 6.8 s). 109,297 sequences, the same from both |
| B77 | A genes table that lists a genome twice, or `--gene-profile` left at `prodigal` for other GFF files, passes `build --dry-run` ("the dry run found no problems") and is found when the genomes are all encoded. Since §13 B2 the archive is then kept without genes, so the work is not lost. The same for `append --genes`. | confirmed for the duplicate | before | **fixed**: the table is checked for a genome given twice (in any spelling) and the genes of its first genome are read with the profile, before anything is encoded and in `--dry-run`, for `build` and `append`, and by `build_archive` in the library |
| B78 | Library: `plan_packs` and `plan_append` look an order up by the accession without `RS_`/`GB_`, but do not strip the order's own keys, so an order keyed like its genomes is ignored without a word. `plan_append` also reads new taxonomies by the raw key, where `edit_catalog` now strips it. The command-line tool strips both when it reads the files. | a reviewer's test; read here | 33434ad (§13, B1) | **fixed**: both strip the order's keys (of two for one genome the earlier place counts), and `plan_append` the keys of the new taxonomies |
| B79 | With `--anchors`, pricing literals (§12.2, C2) can make an archive larger. 200 *H. pylori*: +3.6% with 3 anchors (+0.1% with 1, +0.6% with 8); 120 *E. coli*: +0.3%; 120 *S. aureus*: −2.8%. Without anchors the same genomes are 6.0%, 3.5% and 6.0% smaller. Holding matches back (§28) is not the cause: it takes 0.05–1.0% off again. Anchors were not measured when C2 was built. | confirmed | 5a4b538 | **fixed**: in a pack with anchors a match is priced in full again (DESIGN.md §30). Measured on 20 species of R232, 120 genomes each, with 1, 3 and 8 anchors, against ffd37fd. The current build is smaller in total (−0.09%, −0.37%, −1.57%) and larger in 6, 4 and 1 species, but only *H. pylori* by more than 0.3%: +4.5% with 3 anchors, +2.2% with 8. Pricing alone (342c427) is larger in 12 species with 3 anchors; held-back matches take most of that off again, but not for *H. pylori*. What pricing costs with anchors grows with the diversity within a species: against the full price, 6.5% for *H. pylori* with 3 anchors and 2.4% for *N. meningitidis*, nothing for the clonal *M. tuberculosis* and *B. pertussis*. Of five other price tables and four flat prices tried for packs with anchors, the full price, 2 bits a base as before C2, is best (1.75 and 2.5 bits are worse by 0.06% and 0.6%, 3 bits by 1.1%). With it, and matches still held back, all 20 species are smaller than with ffd37fd at 1, 3 and 8 anchors: −0.24%, −1.57% and −2.75% in total, *H. pylori* −2.3% and −3.0% (the 200 genomes of the first measurement: −0.15%, −2.1%, −3.0%), and 1.2% below the current build with 3 or 8 anchors. The change is `\|\| anchored` in the price of a match (`matcher.rs`, `consider`), with a test that fails without it. Checked with it: 63 archives verify, also with the builds of ffd37fd and f500b4f; archives without anchors have the same pack bytes as now (11 species); building and extracting take the same time. The default (no anchors) and R232 are not affected either way |
| B80 | A GFF whose `##FASTA` section is wrapped at more than 255 letters is refused as before, but with a line-by-line difference instead of "lines longer than 255". | a reviewer's run; expected from the code | 33434ad (§13, B3) | **fixed**: "the ##FASTA section has lines of 300 letters: a section is stored with lines of up to 255 letters, or with each sequence on one line" |
| B81 | A GFF whose `##FASTA` section ends without a newline is refused, with a message that shows an empty line. | a reviewer's run | before | **fixed**: such a section is stored and comes back without the newline (bit 3 of `trailer_how`; earlier builds refuse a gene blob that has it) |
| B82 | A byte order mark before a quoted CSV header leaves the quotes in the column's name (`"n"`); `--key` then does not find such a column by its name. R's `write.csv` and pandas write such files. | confirmed | before (§12.1 B21 fixed the mark before a space) | **fixed**: the mark is taken off before the header is split |
| B83 | A plain table whose first header starts with `BZh` is refused as bzip2-compressed. | confirmed | 342c427 (§12.3) | **fixed**: bzip2 is `BZh`, a digit 1–9 and the start of a block or of the end of an empty stream |
| B84 | `info` counts the gene step of `build --genes` as a change that left an earlier catalogue: "from 2 changes" after one append. | confirmed | 33434ad (§13, B2) | **fixed**: the step is recorded as `genes build` and not counted. Archives built with genes by 33434ad keep the old count |

Smaller, all read or seen in passing:

- `info` does not say that an archive marks representatives when none of its genomes is one (a subset, §13 B10). **Fixed**: it
  says "no species representatives: the archive marks them, and none of its genomes is one".
- With `--force`, the archive kept as `NAME.without-genes.gcz` replaces a file of that name without checking that no other
  process has it open for change. **Fixed**: the build refuses at its start if another gcompress process is changing that file.
  If the file is locked, or has appeared, by the time the genes fail, the archive is kept as `NAME.without-genes.2.gcz`.
- `build --genes` writes its final catalogue over the first one and relies on the new one being longer; nothing cuts the file
  after the new footer. No way to make it shorter was found. **Fixed**: the file is cut at the new footer.
- The help of `build --genes` and of `table add --null` does not say what §13 changed (all or nothing; the new file only).
  **Fixed**, with the new rules of `--merge`.
- "no such column" cuts a quoted name at a quote inside it. **Fixed.**
- A job whose control group is at its memory limit gets a budget of 0, which decodes one pack at a time. **Left**: with no
  memory to plan with, one pack at a time is the right plan.

### 14.2 Checked and found sound

- **The R232 archive** (`r232_reps.gcz`, built before both reviews) verifies with the current build: 901,341 genomes and the
  genes of 901,340, 64 threads, 15 min 27 s, 28.8 GB. So does R226 updated to R232 (`update.gcz`, 6,506 reference packs):
  901,341 genomes, 12 min 4 s, 54.3 GB.
- **Decoder.** The bounds of copies in anchor mode against their definition, 2,622 cases, both directions. About 70,000
  generated packs (anchors 0–4, with and without a reference, six parameter sets): full, prefix and range decoding agree with
  the input, with the reference borrowed, handed over and shared. 2.8 million damaged streams: no panic, and a partial decode
  never gives other bytes than the full one.
- **Partial decoding on real genomes.** 200–260 *H. pylori* without anchors, with 3 anchors and with an appended pack on a
  reference: 133 single genomes and 2,400 random regions are those of a full extraction.
- **Old and new.** The build of ffd37fd verifies archives written now (plain, anchors, appended, Prodigal genes, and its own
  archive appended to and given genes by the current build), and the current build verifies its archives. Gene files come out
  the same from both.
- **Encoder.** No encoder state gives the decoder something it refuses; 30 Mb of one base, of short repeats or of N take
  0.3–0.9 s. Same plan, sizes without anchors 3.5–6.0% below ffd37fd on three species.
- **`build --genes`.** Refused genes, an I/O error midway and SIGINT, SIGTERM and SIGKILL in the gene step leave an archive at
  the output path as it was; only SIGKILL leaves the temporary file, which the next build replaces. `--keep-going`, `--force`
  and a kept file in the way behave as documented. `genes add` in place is as before, also over an interrupted append.
- **Shared reference packs.** A damaged reference pack reaches each of its dependants with `--keep-going`, at 1 to 96 threads.
- **Accessions** with `RS_`/`GB_` or spaces, in every file the command-line tool reads. **Representatives** through subset,
  append, compact and a partial open. **`extract`** of gene files alone with `--verify`, `--skip-existing`, `--require-genes`,
  `--keep-going` and `--tar`.
- **After the fixes**: the test `fourth_review` (command line) and `library_order_and_gene_rows` (library) hold one case for
  each finding fixed; packs that share a reference come out the same with budgets of 1 byte to 100 MB at 1 to 8 threads. 152 tests, the fuzz tests with overflow checks and
  the Python test pass; clippy 1.100.1 and 1.91 are clean. The builds of ffd37fd and cdd8417 verify an archive with genes
  written now (60 *H. pylori*), and its 240 genome and gene files are those 33434ad writes.
- **Tables.** A randomised merge test (about 2,400 rounds) found no other change to a cell the merge should not touch than
  B75. `--null`, error origins, keys and types as §13 says.
- **SQL.** Preloading, `--where` (nothing escapes its parentheses), accessions compared with numbers.
- **GFF.** Every accepted `##FASTA` layout comes back byte for byte; 12,000 changed GFF files and 300,000 changed blob columns:
  no panic.
- **Python.** `KeyError` for empty and missing accessions, iterators and `set_threads` across `fork`, `close()` during calls,
  `gcompress.pyi` against every real signature.

### 14.3 Suggested order

All five are done.

1. B73 and B74, with B75: decide what a merge may do to a stored column (keep its type and refuse a value that does not fit, or
   warn), and treat a column a file lacks as not given.
2. B77: check the genes table for duplicates and read one GFF with the profile before the build, and in `--dry-run`.
3. B78, B82, B83, B84 and the messages of B80 and B81: small.
4. B76: a pass for each dependant pack, or a limit on how many of a group run at once.
5. B79: measure more species, then price literals as before in anchor mode, or leave it.
