#!/usr/bin/env bash
# Build static (musl) release binaries of every ztools tool into dist/.
# Static, so they run on any blade (Ubuntu 24.04/26.04) and inside Apptainer containers.
#
#   ./build.sh            test, then build
#   ./build.sh --no-test  build only
set -euo pipefail
cd "$(dirname "$0")"

TARGET=x86_64-unknown-linux-musl
if ! rustup target list --installed | grep -qx "$TARGET"; then
    rustup target add "$TARGET"
fi
# libdeflate (C) has no musl cross-compiler here; the host gcc works for this leaf library.
export CC_x86_64_unknown_linux_musl="${CC_x86_64_unknown_linux_musl:-gcc}"

if [[ "${1:-}" != "--no-test" ]]; then
    cargo test --workspace --release
fi

cargo build --workspace --release --target "$TARGET" --bins --examples
mkdir -p dist
for f in bedmethyl bamcov; do
    install -m 755 "target/$TARGET/release/$f" dist/
done
install -m 755 "target/$TARGET/release/examples/bwcmp" dist/
( cd dist && sha256sum bedmethyl bamcov bwcmp > SHA256SUMS )
ls -l dist
