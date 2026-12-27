# Developing gCompress

## The repository

| Path | Contents |
|---|---|
| `gcompress/` | Rust crate: command line and library; `gcompress/python/` is the Python module |
| `docs/src/` | The documentation site, https://cmc-aau.github.io/gCompress ([below](#the-documentation-site)) |
| `docs/FORMAT.md` | Layout of the archive format |
| `docs/DESIGN.md` | Requirements, codec, and benchmark results by milestone |
| `docs/METADATA.md`, `docs/GENES.md` | Design and measurements of metadata tables and of genes |
| `docs/SURVEY.md` | Survey of existing multi-genome compressors and query-oriented formats |
| `docs/REVIEW.md` | Review of bugs, compression ideas and speed, with the status of each item |
| `scripts/` | `release.sh` (packages of a release), `bench_tools.sh` (tool benchmark), `bench_order.sh` (ordering comparison), `fasta_profile.py` (format profiling), `m1_partitions.py` and `m1_run_packs.sh` (packing experiments), `m3_packs.sh` (codec on packs), `r2_throughput.sh` (decode against zcat) |
| `conda/` | Bioconda recipe, and a script that tries it on a working copy |
| `bench/` | Benchmark results, logs and the genome lists of the small test sets |
| `third_party/README.md` | How the comparison tools (AGC, MBGC2, Hecate, MiniPhy, PhyloPack) were fetched and built; they are not part of gCompress and keep their own licences |

Left out by `.gitignore`, so only in the working directory where the measurements were made:

| Path | Contents |
|---|---|
| `third_party/*/` | Sources and builds of the comparison tools |
| `data/` | GTDB taxonomy, metadata and trees from data.gtdb.ecogenomic.org, and the genome tables made from them |
| `docs/refs/` | Downloaded open-access references (PhyloPack posters and abstract) |
| `bench/raw/`, `bench/out/`, `bench/gcz/`, `*.gcz` | Decompressed inputs, tool output and archives |
| `bench/m1/*/`, large tables in `bench/m5/` and `bench/r2/` | Pack lists and genome tables that the scripts regenerate |

The benchmark scripts hold the paths of that directory and need editing to run elsewhere.

## Build and test

```bash
cd gcompress
cargo build --release      # Rust 1.91 or later; rust-toolchain.toml selects 1.100.1
cargo test --release
cargo clippy --release --all-targets
```

* `tests/hostile.rs` holds damaged and hand-made archives, which must give an error rather than a panic or a
  huge allocation, and a mutation fuzz. For a longer run, `GCOMPRESS_FUZZ_ITERS=20000 cargo test --test
  hostile mutation_fuzz` (a debug build, so that arithmetic overflow is caught too; `GCOMPRESS_FUZZ_SEED`
  changes the mutations).
* `tests/format.rs` pins the format: `tests/data/fixture.gcz`, made by an earlier build, must still
  decode to the MD5s in `tests/data/fixture.tsv`. After a deliberate format change, make it again
  with `tests/data/make_fixture.sh` and record the new digests as that script says.
* `gcompress/python/tests/test_gcompress.py ARCHIVE GCOMPRESS_BINARY` checks the Python module against the command
  line on any archive; without arguments it uses the crate's format fixture. From the crate,
  `GCOMPRESS_PYTHON=$VIRTUAL_ENV/bin/python cargo test --release --test python` runs it. Without `GCOMPRESS_PYTHON` that
  test only says that it is skipped.
* `gcompress codec-bench LIST` codes a list of FASTA files as one pack and prints size, speed and a bit budget.

gCompress's own code is safe Rust (`#![deny(unsafe_code)]`) except a few marked places: a cache
prefetch, which stable Rust offers only as `unsafe`, the call into the AVX2 MD5 once the
CPU is known to have AVX2, the buffer that several threads decode one pack into, and SQLite's
virtual-table interface and memory limit
([DESIGN.md](DESIGN.md) §19.8).

## The documentation site

https://cmc-aau.github.io/gCompress is written in Markdown in `docs/src/` and built with Sphinx (Python 3.11 or later):

```bash
cd docs
pip install -r requirements.txt
make html          # writes build/html; a warning, such as a broken link between pages, is an error
make commands      # after a change of the command line: writes the command reference again from `gcompress --help`
./publish.sh       # builds the site, commits it to the branch gh_pages and pushes that
```

GitHub Pages serves the branch `gh_pages`, which holds only the built site. Publish after merging a change to `docs/src/`,
`CHANGELOG.md` (it is a page of the site) or the command line.

Users' documentation belongs there. The `README.md` files only introduce gCompress and point to it.
The section "Methods it is built on" is written in the front `README.md`, and the site's About page includes it from there.

## Releases

`scripts/release.sh OUT_DIR` makes the packages of a release for Linux and macOS, on x86-64 and 64-bit ARM, from
Linux. The Linux binaries need glibc 2.17 or later (any distribution since 2014), the macOS ones macOS 11 or
later. The documentation's page on installing (`docs/src/getting_started/installing.md`), which now says to build from
source, then needs the download and conda commands. `conda/meta.yaml` says what to fill in before the Bioconda recipe is submitted. Neither has been published
yet.
