#!/usr/bin/env bash
# Build the documentation site and put it on the branch gh_pages, which GitHub Pages serves.
# The checkout, its branch and its index are left alone. DRY_RUN=1 commits nothing and pushes nothing.
set -euo pipefail
cd "$(dirname "$0")"

rm -rf build/html                          # pages that were moved or removed must not stay on the site
make html
touch build/html/.nojekyll                  # GitHub must not leave out _static
rm -rf build/html/.doctrees build/html/.buildinfo build/html/.buildinfo.bak

git fetch -q origin
parent=$(git rev-parse -q --verify refs/remotes/origin/gh_pages || true)
GIT_INDEX_FILE=$(mktemp -u); export GIT_INDEX_FILE
trap 'rm -f "$GIT_INDEX_FILE"' EXIT
GIT_DIR=$(git rev-parse --absolute-git-dir); export GIT_DIR
(cd build/html && GIT_WORK_TREE=$PWD git add -A -f .)
tree=$(git write-tree)
[ -n "$(git ls-tree --name-only "$tree" index.html)" ] || { echo "No index.html in the site: nothing published." >&2; exit 1; }

if [ -n "$parent" ] && [ "$tree" = "$(git rev-parse "$parent^{tree}")" ]; then
  echo "The site on gh_pages is up to date."
  exit
fi
git ls-tree -r --name-only "$tree" | wc -l | sed 's/$/ files in the site/'
[ -z "${DRY_RUN:-}" ] || { echo "Dry run: not committed."; exit; }
commit=$(git commit-tree "$tree" ${parent:+-p "$parent"} -m "${1:-Publish the documentation of $(git rev-parse --short HEAD)}")
git push origin "$commit:refs/heads/gh_pages"
