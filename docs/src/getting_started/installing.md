# Installing gCompress

There is no release yet, so gCompress has to be built from source. Ready-made binaries and a Bioconda package are
planned.

## Requirements

* Linux or macOS, on x86-64 or 64-bit ARM. Windows is not supported.
* [Rust](https://rustup.rs) 1.91 or later. With `rustup`, the version gCompress is developed with is installed on the
  first build.
* A C compiler, such as `gcc` or `clang`.

## Building from source

```bash
git clone https://github.com/cmc-aau/gCompress.git
cd gCompress/gcompress
cargo build --release
```

The program is `target/release/gcompress`. Put it on your `PATH`, for this shell:

```bash
export PATH="$PWD/target/release:$PATH"
```

or for good, in `~/.cargo/bin`:

```bash
cargo install --path .
```

Check the installation:

```bash
gcompress --version
```

`--no-default-features --features cli` leaves out SQLite, and with it `--where`, `--sql` and `sql`.

## Tab completion

`gcompress completions` prints a completion script for `bash`, `zsh`, `fish`, `elvish` or `powershell`:

```bash
gcompress completions bash > ~/.local/share/bash-completion/completions/gcompress
```

## Libraries

Programs can read archives through a [Python module or a Rust crate](../library/overview.md). The Python module is
installed on its own, and needs the same Rust toolchain:

```bash
pip install "gcompress @ git+https://github.com/cmc-aau/gCompress.git#subdirectory=gcompress/python"
```

## Hardware

Reading an archive needs little: one genome of the full GTDB takes about a second and a few hundred megabytes.
Building one is another matter. One pack of genomes is encoded on each thread, and a pack of 2 billion bases needs 5 to
7 GB while it is encoded. gCompress plans for the memory that is free, or for what `--max-memory` says, and starts fewer
packs at once if they would not fit. See [](../using/resources.md).
