# About gCompress

gCompress is developed by Donovan Parks at [cmc-aau](https://github.com/cmc-aau). It was made to keep all genomes of the
[Genome Taxonomy Database (GTDB)](https://gtdb.ecogenomic.org) in a file small enough to copy and fast enough to work
from.

## Status

gCompress is in active development, and no version has been released yet. Until one is, the archive format may change without
notice. The [changelog](changelog.md) lists what changed.

## Questions and problems

Please use the [issues](https://github.com/cmc-aau/gCompress/issues) of the GitHub repository. For a problem, include the
command line, the messages it printed, and the output of `gcompress --version`.

## Citing gCompress

gCompress has not been published yet. If you use it, please cite the repository, https://github.com/cmc-aau/gCompress, and
the version you used.

## Licence

gCompress is open source, under the [MIT licence](https://github.com/cmc-aau/gCompress/blob/main/LICENSE). The packages
compiled into it have licences of their own, which are listed in
[THIRD_PARTY_LICENSES.txt](https://github.com/cmc-aau/gCompress/blob/main/gcompress/THIRD_PARTY_LICENSES.txt).

## Methods it is built on

% The text is that of the README, so that there is one list to keep up to date.

```{include} ../../../README.md
:start-after: "## Methods it is built on"
:end-before: "## Contributing"
```

[](../how_it_works/compression.md) explains how gCompress uses these methods.

## Built with

Among others, [zstd](https://facebook.github.io/zstd/) for everything but sequence, [SQLite](https://sqlite.org) for queries,
[rayon](https://github.com/rayon-rs/rayon) for threads, [clap](https://github.com/clap-rs/clap) for the command line and
[PyO3](https://pyo3.rs) for the Python module.
