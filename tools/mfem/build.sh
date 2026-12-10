#!/usr/bin/env bash
# Optional serial build. Never part of the kernel or WASM build.
set -euo pipefail
root=${MFEM_CACHE:-"$HOME/.cache/solidcraft-trivariate/mfem"}
sha=d9d6526cc1749980a2ba1da16e2c1ca1e07d82ec
mkdir -p "$root"
if [[ ! -d "$root/src/.git" ]]; then
    git clone --depth 1 --branch v4.9 https://github.com/mfem/mfem.git "$root/src"
fi
[[ "$(git -C "$root/src" rev-parse HEAD)" == "$sha" ]] || {
    echo 'Unexpected MFEM source revision' >&2
    exit 1
}
git -C "$root/src" diff --quiet "$sha" -- || {
    echo 'MFEM sources have local changes' >&2
    exit 1
}
cmake -S "$root/src" -B "$root/build" -G Ninja -DCMAKE_BUILD_TYPE=Release \
    -DMFEM_USE_MPI=OFF -DMFEM_USE_METIS=OFF -DMFEM_ENABLE_EXAMPLES=ON
cmake --build "$root/build" --target ex2 -j "${BUILD_JOBS:-2}"
cmake -S "$(dirname "$0")" -B "$root/driver" -G Ninja -DMFEM_DIR="$root/build" \
    -DCMAKE_BUILD_TYPE=Release
cmake --build "$root/driver" -j "${BUILD_JOBS:-2}"
