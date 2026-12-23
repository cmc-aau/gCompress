#!/bin/bash
set -euo pipefail
# conda's compiler, not the version that rust-toolchain.toml asks rustup for
rm -f gcompress/rust-toolchain.toml
cargo install --no-track --locked --root "$PREFIX" --path gcompress
mkdir -p "$PREFIX/share/bash-completion/completions" "$PREFIX/share/zsh/site-functions" "$PREFIX/share/fish/vendor_completions.d"
if [ "${CONDA_BUILD_CROSS_COMPILATION:-0}" != 1 ]; then
  "$PREFIX/bin/gcompress" completions bash > "$PREFIX/share/bash-completion/completions/gcompress"
  "$PREFIX/bin/gcompress" completions zsh > "$PREFIX/share/zsh/site-functions/_gcompress"
  "$PREFIX/bin/gcompress" completions fish > "$PREFIX/share/fish/vendor_completions.d/gcompress.fish"
fi
