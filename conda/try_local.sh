#!/bin/bash
# Build and test the recipe on the committed and uncommitted files of this working copy, with conda-build.
#   conda/try_local.sh OUT_DIR
set -euo pipefail
[ $# = 1 ] || { echo "usage: $0 OUT_DIR" >&2; exit 2; }
mkdir -p "$1"; out=$(cd "$1" && pwd)
root=$(cd "$(dirname "$0")/.." && pwd)
mkdir -p "$out/src" "$out/recipe"
(cd "$root" && git ls-files -z --cached --others --exclude-standard -- LICENSE CHANGELOG.md gcompress | tar --null -T - -cf - ) | tar -xf - -C "$out/src"
cp "$root"/conda/{build.sh,test.sh} "$out/recipe/"
sed -e "s|^  url: .*|  path: $out/src|" -e '/^  sha256: /d' "$root/conda/meta.yaml" > "$out/recipe/meta.yaml"
conda-build --override-channels -c conda-forge -c bioconda --croot "$out/croot" --output-folder "$out/channel" "$out/recipe"
