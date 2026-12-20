# Third-party tools (benchmarks only; not part of gCompress)

Executables are in `bin/` (symlinks or wrappers). Build logs are in `logs/`.
The system GCC is 8.5, so C++ tools are built with `source /opt/rh/gcc-toolset-14/enable` (GCC 14.2).

| Tool | Dir | Commit | Build |
|---|---|---|---|
| AGC 3.2.5 | `agc/` | 9ec6cfa | `make -j32 agc libagc` (the `py_agc_api` target fails against system Python 3.6 and is not needed) |
| MBGC 2.1.6 | `mbgc/` | fef6376 | `mkdir build && cd build && cmake -DCMAKE_BUILD_TYPE=Release .. && make -j32 mbgc` |
| Hecate 1.0 | `hecate/` | 76b4836 | `cargo build --release` (Rust 1.91) |
| MiniPhy | `miniphy/` | fbc293c | Driver env: `mamba create -p envs/miniphy -c conda-forge -c bioconda python=3.11 snakemake-minimal=7.32.4 "pulp<2.8" make xz mamba`. Rule envs: `PATH=$PWD/envs/miniphy/bin:$PATH make -C miniphy conda CONDA_FRONTEND=conda`. The mamba-2 frontend fails silently under Snakemake 7. Run with `make CONDA_FRONTEND=conda THREADS=16` after putting batch lists in `miniphy/input/<batch>.txt`. |
| PhyloPack 0.1.0 | `phylopack/` | af7959f | `mamba create -p envs/phylopack -c conda-forge -c bioconda python=3.11 attotree pip && envs/phylopack/bin/pip install ./phylopack` (`bin/phylopack` wraps it so attotree is on PATH) |
| genopack | `genopack/` | e55ebc7 | Needs zstd ≥ 1.5 (system has 1.4.4): in `_deps_zstd_src/lib` (zstd v1.5.7), `make libzstd.a libzstd.pc` then `make install-static install-includes install-pc PREFIX=../../_deps_zstd`. xxhash headers: `git clone --branch v0.8.3 https://github.com/Cyan4973/xxHash.git _deps_xxhash`. Then `PKG_CONFIG_PATH=$PWD/_deps_zstd/lib/pkgconfig cmake -B build -DCMAKE_BUILD_TYPE=Release -DXxhash_INCLUDE_DIR=$PWD/_deps_xxhash -DCMAKE_EXE_LINKER_FLAGS=-L$PWD/_deps_zstd/lib` and `cmake --build build --parallel 32 --target genopack`. Without the linker flag it links the system `libzstd.so` 1.4.4 at run time. |

Sources:
- AGC: https://github.com/refresh-bio/agc
- MBGC: https://github.com/kowallus/mbgc
- Hecate: https://gitlab.com/rahmannlab/hecate (arXiv:2603.15390)
- MiniPhy: https://github.com/karel-brinda/miniphy
- PhyloPack: https://github.com/tam-km-truong/PhyloPack
- genopack: https://github.com/genomewalker/genopack
