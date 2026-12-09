#!/usr/bin/env bash
set -euo pipefail

gismo_sha=0cf223f37f1ccb367dd7253937cee01c22ef881e
elasticity_sha=48967e96d7c38ec84df62f6cedae275c11a75570
script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
requested_root="${1:-${TMPDIR:-/tmp}/solidcraft-gismo-s51}"
jobs="${S51_BUILD_JOBS:-4}"

if [[ -d "$requested_root/.git" && -d "$requested_root/optional/gsElasticity/.git" ]]; then
    gismo_source="$requested_root"
    work_root="$requested_root"
else
    work_root="$requested_root"
    gismo_source="$work_root/gismo"
fi
gismo_build="$work_root/build"
install_prefix="$work_root/install"
reader_cache_key="$(printf '%s' "$script_dir" | sha256sum | cut -c 1-16)"
reader_build="$work_root/reader-builds/$reader_cache_key"
elasticity_source="$gismo_source/optional/gsElasticity"

mkdir -p "$work_root"

if [[ ! -d "$gismo_source/.git" ]]; then
    git clone --depth 1 --branch v26.09.0 https://github.com/gismo/gismo.git "$gismo_source"
fi
actual_gismo_sha="$(git -C "$gismo_source" rev-parse HEAD)"
if [[ "$actual_gismo_sha" != "$gismo_sha" ]]; then
    echo "Expected G+Smo $gismo_sha, found $actual_gismo_sha at $gismo_source" >&2
    exit 1
fi

if [[ ! -d "$elasticity_source/.git" ]]; then
    git clone --depth 1 https://github.com/gismo/gsElasticity.git "$elasticity_source"
    git -C "$elasticity_source" fetch --depth 1 origin "$elasticity_sha"
    git -C "$elasticity_source" checkout --detach "$elasticity_sha"
fi
actual_elasticity_sha="$(git -C "$elasticity_source" rev-parse HEAD)"
if [[ "$actual_elasticity_sha" != "$elasticity_sha" ]]; then
    echo "Expected gsElasticity $elasticity_sha, found $actual_elasticity_sha at $elasticity_source" >&2
    exit 1
fi

verify_pins() {
    actual_gismo_sha="$(git -C "$gismo_source" rev-parse HEAD)"
    actual_elasticity_sha="$(git -C "$elasticity_source" rev-parse HEAD)"
    if [[ "$actual_gismo_sha" != "$gismo_sha" || "$actual_elasticity_sha" != "$elasticity_sha" ]]; then
        echo "Pinned source changed during the build:" >&2
        echo "  G+Smo: expected $gismo_sha, found $actual_gismo_sha" >&2
        echo "  gsElasticity: expected $elasticity_sha, found $actual_elasticity_sha" >&2
        exit 1
    fi
}

cmake -S "$gismo_source" -B "$gismo_build" \
    -DCMAKE_BUILD_TYPE=Release \
    -DGISMO_OPTIONAL=gsElasticity \
    -DGISMO_SUBMODULES_HEAD=OFF \
    -DGISMO_BUILD_EXAMPLES=OFF \
    -DGISMO_BUILD_UNITTESTS=OFF \
    -DGISMO_BUILD_LIB=ON \
    -DGISMO_WITH_OPENMP=OFF \
    -DGISMO_WITH_PARDISO=OFF
verify_pins
cmake --build "$gismo_build" --target gismo --parallel "$jobs"
verify_pins
cmake --install "$gismo_build" --prefix "$install_prefix"
verify_pins

pkg_config_paths="$install_prefix/lib/pkgconfig:$install_prefix/lib64/pkgconfig"
PKG_CONFIG_PATH="$pkg_config_paths" cmake \
    -S "$script_dir" \
    -B "$reader_build" \
    -DCMAKE_BUILD_TYPE=Release \
    -DGS_ELASTICITY_SOURCE_DIR="$elasticity_source"
verify_pins
cmake --build "$reader_build" --parallel "$jobs"
verify_pins

if [[ $# -ge 2 ]]; then
    "$reader_build/gismo_xml_audit" "$2"
else
    echo "Built $reader_build/gismo_xml_audit"
    echo "Run it with: $reader_build/gismo_xml_audit /path/to/geometry.xml"
fi
