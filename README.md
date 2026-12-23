# gCompress

> [!WARNING]
> gCompress is in active development and should not be used at this time. The archive format
> still changes without notice, and archives written by one version may not be readable by the
> next.

A Rust command-line tool and storage format for compressing the genome assemblies in the
[GTDB](https://gtdb.ecogenomic.org). An archive can be read back as a whole (in any order), by
GTDB taxon, or one genome at a time, and every FASTA file is restored byte for byte.

On GTDB R232 (901,341 genomes) it stores 3,284 GB of FASTA in 132.9 GB (24.7×), or 135.9 GB with the
coordinates of all 3.04 billion genes that Prodigal predicts.
Usage is in [gcompress/README.md](gcompress/README.md).

| Path | Contents |
|---|---|
| `gcompress/` | Rust crate: CLI and library |
| `docs/DESIGN.md` | Requirements, file format, codec, and benchmark results by milestone |
| `docs/SURVEY.md` | Survey of existing multi-genome compressors and query-oriented formats |
| `docs/REVIEW.md` | Review of bugs, compression ideas and speed, with the status of each item |
| `scripts/` | `bench_tools.sh` (tool benchmark), `bench_order.sh` (ordering comparison), `fasta_profile.py` (format profiling), `m1_partitions.py` + `m1_run_packs.sh` (packing experiments), `m3_packs.sh` (codec on packs), `r2_throughput.sh` (decode vs zcat) |
| `bench/` | Benchmark results, logs and the genome lists of the small test sets |
| `third_party/README.md` | How the comparison tools (AGC, MBGC2, Hecate, MiniPhy, PhyloPack) were fetched and built |

## Not in the repository

These are in the working directory but left out by `.gitignore`:

| Path | Contents |
|---|---|
| `third_party/*/` | Sources and builds of the comparison tools |
| `data/gtdb_r232/` | GTDB R232 taxonomy, metadata and trees from data.gtdb.ecogenomic.org, and `gtdb_r232_genomes.tsv` (accession, `.fna.gz` path, GTDB taxonomy; 901,341 rows) |
| `docs/refs/` | Downloaded open-access references (PhyloPack posters and abstract) |
| `bench/raw/`, `bench/out/`, `bench/gcz/`, `*.gcz` | Decompressed inputs, tool output and archives, including the 133 GB R232 archive `bench/m5/r232.gcz` |
| `bench/m1/*/`, large tables in `bench/m5/` and `bench/r2/` | Pack lists and genome tables that the scripts regenerate |

The test genomes are those listed in `/srv/db/gtdb/genomes/ncbi/release232/genome_dirs.tsv`.

## Licence

MIT; see [LICENSE](LICENSE). The comparison tools under `third_party/` are not part of
gCompress and keep their own licences.
