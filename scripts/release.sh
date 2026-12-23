#!/bin/bash
# The files of a release: one .tar.gz per platform with the binary, its licences, the README, the usage
# guide and shell completions, and SHA256SUMS over them. Made on Linux for all platforms.
#   scripts/release.sh OUT_DIR
# Needs rustup, cargo-about, zig and cargo-zigbuild (conda-forge has the last two), and once:
#   rustup target add x86_64-apple-darwin aarch64-apple-darwin aarch64-unknown-linux-gnu
# JOBS sets the number of compiler processes, CARGO_TARGET_DIR the place of the build.
set -euo pipefail
[ $# = 1 ] || { echo "usage: $0 OUT_DIR" >&2; exit 2; }
mkdir -p "$1"
out=$(cd "$1" && pwd)
root=$(cd "$(dirname "$0")/.." && pwd)
cd "$root/gcompress"
version=$(sed -n 's/^version = "\(.*\)"/\1/p' Cargo.toml | head -1)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

# Licences of the Rust packages, then of the C libraries that two of them compile in.
cargo about generate --all-features --fail about.hbs -o "$work/licences"
src=$(cargo metadata --format-version 1 --locked | python3 -c '
import json, os, sys
for p in json.load(sys.stdin)["packages"]:
    if p["name"] == "zstd-sys":
        print(os.path.dirname(p["manifest_path"]))')
{
  cat "$work/licences"
  printf -- '--------------------------------------------------------------------------------\nzstd (C library, compiled in by zstd-sys)\n\n'
  cat "$src/zstd/LICENSE"
  printf -- '\n--------------------------------------------------------------------------------\nSQLite (C library, compiled in by libsqlite3-sys)\n\nSQLite is in the public domain: https://www.sqlite.org/copyright.html\n'
} > THIRD_PARTY_LICENSES.txt

# The time zone lookup of the logging library uses seven functions of macOS's CoreFoundation. The
# framework is part of every macOS; to link against it from Linux, their names are enough.
mkdir -p "$work/CoreFoundation.framework"
cat > "$work/CoreFoundation.framework/CoreFoundation.tbd" <<'TBD'
--- !tapi-tbd
tbd-version:     4
targets:         [ x86_64-macos, arm64-macos ]
install-name:    '/System/Library/Frameworks/CoreFoundation.framework/Versions/A/CoreFoundation'
current-version: 1971
compatibility-version: 150
exports:
  - targets:     [ x86_64-macos, arm64-macos ]
    symbols:     [ _CFRelease, _CFStringGetBytes, _CFStringGetCStringPtr, _CFStringGetLength, _CFTimeZoneCopySystem, _CFTimeZoneGetName, _CFTimeZoneResetSystem ]
...
TBD

target=${CARGO_TARGET_DIR:-$root/gcompress/target}
for t in x86_64-unknown-linux-gnu aarch64-unknown-linux-gnu x86_64-apple-darwin aarch64-apple-darwin; do
  case $t in
    *linux*) CARGO_TARGET_DIR=$target cargo zigbuild --release --locked -j "${JOBS:-8}" --target "$t.2.17" ;;
    # without a stated version, zig marks the binary as needing the newest macOS
    *) MACOSX_DEPLOYMENT_TARGET=11.0 CARGO_TARGET_DIR=$target RUSTFLAGS="-C link-arg=-F$work" cargo zigbuild --release --locked -j "${JOBS:-8}" --target "$t" ;;
  esac
  name=gcompress-$version-$t
  mkdir -p "$work/$name/completions"
  # links to files that are not in the package go to the repository
  web=https://github.com/cmc-aau/gCompress/blob/v$version
  sed -E -e 's#\]\(gcompress/README\.md#](USAGE.md#; s#\]\(gcompress/THIRD_PARTY#](THIRD_PARTY#' -e "s#\]\((docs|gcompress)/#]($web/\1/#g" ../README.md > "$work/$name/README.md"
  sed -E -e 's#\]\(\.\./README\.md#](README.md#' -e "s#\]\(\.\./docs/#]($web/docs/#g; s#\]\(python/#]($web/gcompress/python/#g" README.md > "$work/$name/USAGE.md"
  cp "$target/$t/release/gcompress" THIRD_PARTY_LICENSES.txt ../LICENSE ../CHANGELOG.md "$work/$name/"
  # the completions are the same for every platform; the first binary built runs here
  [ $t = x86_64-unknown-linux-gnu ] && native="$work/$name/gcompress"
  for s in bash zsh fish; do "$native" completions $s > "$work/$name/completions/gcompress.$s"; done
  tar -C "$work" --owner=0 --group=0 --numeric-owner -czf "$out/$name.tar.gz" "$name"
done
cd "$out" && sha256sum gcompress-"$version"-*.tar.gz > SHA256SUMS && cat SHA256SUMS
