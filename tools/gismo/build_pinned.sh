#!/usr/bin/env bash
set -euo pipefail

gismo_sha=0cf223f37f1ccb367dd7253937cee01c22ef881e
gismo_tag=v26.09.0
elasticity_sha=48967e96d7c38ec84df62f6cedae275c11a75570
gismo_url=https://github.com/gismo/gismo.git
elasticity_url=https://github.com/gismo/gsElasticity.git
script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
repo_root="$(git -C "$script_dir" rev-parse --show-toplevel)"
repo_sha="$(git -C "$repo_root" rev-parse HEAD)"
jobs="${S51_BUILD_JOBS:-4}"
cmake_bin="${S51_CMAKE_BIN:-cmake}"
generator="${CMAKE_GENERATOR:-Unix Makefiles}"
dry_run=0

usage() {
    cat <<'EOF'
Usage: build_pinned.sh [--dry-run] [WORK_ROOT] [geometry.xml]

WORK_ROOT is scratch space outside the SolidCraft checkout. Pinned upstream
sources are cloned beneath WORK_ROOT/gismo; build, install and reader caches
are separate, SHA-keyed directories. --dry-run fetches/checks the pins and
writes an environment manifest, but does not configure or compile anything.
For a direct G+Smo checkout as WORK_ROOT, outputs are placed beside it in
WORK_ROOT.s51-work. Existing source modifications are never cleaned for you.
EOF
}

positionals=()
while (($#)); do
    case "$1" in
        --dry-run) dry_run=1 ;;
        -h|--help) usage; exit 0 ;;
        --) shift; positionals+=("$@"); break ;;
        -*) echo "Unknown option: $1" >&2; usage >&2; exit 2 ;;
        *) positionals+=("$1") ;;
    esac
    shift
done
if ((${#positionals[@]} > 2)); then
    usage >&2
    exit 2
fi
requested_root="${positionals[0]:-${TMPDIR:-/tmp}/solidcraft-gismo-s51}"
geometry_xml="${positionals[1]:-}"

die() {
    echo "build_pinned.sh: $*" >&2
    exit 1
}

require_tool() {
    command -v "$1" >/dev/null 2>&1 || die "required tool not found: $1"
}

version_line() {
    local output
    output="$("$@" 2>&1)" || return 1
    printf '%s\n' "${output%%$'\n'*}"
}

canonical_path() {
    mkdir -p "$1"
    (cd -- "$1" && pwd -P)
}

is_gismo_checkout() {
    local candidate="$1" remote
    [[ -e "$candidate/.git" ]] || return 1
    [[ -f "$candidate/CMakeLists.txt" && -d "$candidate/optional" ]] || return 1
    remote="$(git -C "$candidate" config --get remote.origin.url 2>/dev/null || true)"
    [[ "$remote" == "$gismo_url" || "$remote" == https://github.com/gismo/gismo || "$remote" == git@github.com:gismo/gismo.git ]]
}

requested_root="$(canonical_path "$requested_root")"
if is_gismo_checkout "$requested_root"; then
    gismo_source="$requested_root"
    work_root="${requested_root}.s51-work"
elif [[ -e "$requested_root/gismo" ]]; then
    is_gismo_checkout "$requested_root/gismo" || die "existing $requested_root/gismo is not the expected G+Smo checkout"
    gismo_source="$requested_root/gismo"
    work_root="$requested_root"
else
    gismo_source="$requested_root/gismo"
    work_root="$requested_root"
fi
work_root="$(canonical_path "$work_root")"
elasticity_source="$gismo_source/optional/gsElasticity"

require_tool git
require_tool sha256sum
require_tool python3
require_tool pkg-config
require_tool "$cmake_bin"
require_tool "${CC:-cc}"
require_tool "${CXX:-c++}"
case "$generator" in
    "Unix Makefiles") require_tool make ;;
    Ninja) require_tool ninja ;;
    *) die "unsupported CMake generator '$generator' (use Unix Makefiles or Ninja)" ;;
esac

cmake_version="$(version_line "$cmake_bin" --version)"
git_version="$(version_line git --version)"
pkg_config_version="$(version_line pkg-config --version)"
if [[ "$generator" == Ninja ]]; then
    make_version="$(version_line ninja --version)"
else
    make_version="$(version_line make --version)"
fi
cc_name="${CC:-cc}"
cxx_name="${CXX:-c++}"
cc_path="$(command -v "$cc_name")"
cxx_path="$(command -v "$cxx_name")"
cc_version="$(version_line "$cc_path" --version)"
cxx_version="$(version_line "$cxx_path" --version)"
zlib_version="$(pkg-config --modversion zlib 2>/dev/null || printf 'unavailable')"
cmake_flags=$'-DCMAKE_BUILD_TYPE=Release\n-DGISMO_OPTIONAL=gsElasticity\n-DGISMO_SUBMODULES_HEAD=OFF\n-DGISMO_BUILD_EXAMPLES=OFF\n-DGISMO_BUILD_UNITTESTS=OFF\n-DGISMO_BUILD_LIB=ON\n-DGISMO_WITH_OPENMP=OFF\n-DGISMO_WITH_PARDISO=OFF'
build_env_key="CC=${CC:-};CXX=${CXX:-};CFLAGS=${CFLAGS:-};CXXFLAGS=${CXXFLAGS:-};LDFLAGS=${LDFLAGS:-};CMAKE_PREFIX_PATH=${CMAKE_PREFIX_PATH:-};PKG_CONFIG_PATH=${PKG_CONFIG_PATH:-}"
toolchain_key="$(printf '%s\n' "$cmake_version" "$cc_path" "$cc_version" "$cxx_path" "$cxx_version" "$zlib_version" "$generator" "$build_env_key" | sha256sum | cut -c1-16)"
config_key="$(printf '%s\n' "$cmake_flags" | sha256sum | cut -c1-16)"
reader_content_key="$(find "$script_dir" -type f -print0 | sort -z | xargs -0 sha256sum | sha256sum | cut -c1-16)"
reader_path_key="$(printf '%s' "$script_dir" | sha256sum | cut -c1-16)"
gismo_path_key="$(printf '%s' "$gismo_source" | sha256sum | cut -c1-16)"
source_cache_key="gismo-$gismo_sha-gselasticity-$elasticity_sha-sourcepath-$gismo_path_key-toolchain-$toolchain_key-config-$config_key"
gismo_build="$work_root/builds/$source_cache_key"
install_prefix="$work_root/installs/$source_cache_key"
reader_cache_key="gismo-$gismo_sha-gselasticity-$elasticity_sha-toolchain-$toolchain_key-source-$reader_content_key-path-$reader_path_key"
reader_build="$work_root/reader-builds/$reader_cache_key"
manifest_path="$work_root/manifests/$source_cache_key.json"

assert_empty_or_absent() {
    local path="$1"
    if [[ -e "$path" ]] && [[ -n "$(find "$path" -mindepth 1 -maxdepth 1 -print -quit)" ]]; then
        die "refusing to overwrite non-empty non-checkout path: $path"
    fi
}

fetch_checkout() {
    local path="$1" url="$2" ref="$3" label="$4" fetch_refspec="$3"
    if [[ -e "$path/.git" ]]; then
        return
    fi
    assert_empty_or_absent "$path"
    mkdir -p "$(dirname -- "$path")"
    git -c init.defaultBranch=solidcraft-pinned init "$path" >/dev/null
    git -C "$path" remote add origin "$url"
    if [[ "$label" == G+Smo ]]; then
        fetch_refspec="$ref:$ref"
    fi
    git -C "$path" fetch --depth 1 origin "$fetch_refspec"
    git -C "$path" checkout --detach FETCH_HEAD
    echo "Fetched $label from pinned ref $ref"
}

verify_head() {
    local path="$1" expected="$2" label="$3" actual
    actual="$(git -C "$path" rev-parse HEAD)"
    [[ "$actual" == "$expected" ]] || die "$label pin mismatch: expected $expected, found $actual ($path)"
}

ensure_gismo_tag_ref() {
    local tag_commit
    tag_commit="$(git -C "$gismo_source" rev-parse --verify --quiet "refs/tags/$gismo_tag^{commit}" 2>/dev/null || true)"
    if [[ -z "$tag_commit" ]]; then
        git -C "$gismo_source" fetch --depth 1 origin "refs/tags/$gismo_tag:refs/tags/$gismo_tag"
        tag_commit="$(git -C "$gismo_source" rev-parse --verify --quiet "refs/tags/$gismo_tag^{commit}" 2>/dev/null || true)"
    fi
    [[ "$tag_commit" == "$gismo_sha" ]] || die "G+Smo tag $gismo_tag does not resolve to the pinned commit (found ${tag_commit:-missing})"
}

verify_clean_tree() {
    local path="$1" label="$2" allow_elasticity_child="${3:-0}" untracked ignored item
    if ! git -C "$path" diff --quiet HEAD --; then
        echo "Tracked source changes in $label ($path):" >&2
        git -C "$path" status --short >&2
        die "refusing dirty pinned checkout"
    fi
    untracked="$(git -C "$path" ls-files --others --exclude-standard)"
    while IFS= read -r item; do
        [[ -z "$item" ]] && continue
        item="${item%/}"
        if [[ "$allow_elasticity_child" == 1 && "$item" == optional/gsElasticity && -e "$elasticity_source/.git" ]]; then
            continue
        fi
        echo "Untracked source path in $label: $item" >&2
        die "refusing pinned checkout with untracked files"
    done <<< "$untracked"
    ignored="$(git -C "$path" ls-files --others --ignored --exclude-standard)"
    if [[ -n "$ignored" ]]; then
        echo "Ignored generated/untracked paths in $label ($path):" >&2
        printf '%s\n' "$ignored" >&2
        die "refusing pinned checkout with ignored files"
    fi
}

verify_sources() {
    verify_head "$gismo_source" "$gismo_sha" G+Smo
    verify_head "$elasticity_source" "$elasticity_sha" gsElasticity
    ensure_gismo_tag_ref
    verify_clean_tree "$gismo_source" G+Smo 1
    verify_clean_tree "$elasticity_source" gsElasticity
}

write_manifest() {
    local stage="$1" eigen_tree="" actual_cc="$cc_path" actual_cxx="$cxx_path"
    local repo_dirty=false
    if ! git -C "$repo_root" diff --quiet HEAD -- || [[ -n "$(git -C "$repo_root" ls-files --others --exclude-standard)" ]]; then
        repo_dirty=true
    fi
    eigen_tree="$(git -C "$gismo_source" rev-parse 'HEAD:external/gsEigen' 2>/dev/null || true)"
    if [[ -f "$gismo_build/CMakeCache.txt" ]]; then
        actual_cc="$(sed -n 's/^CMAKE_C_COMPILER:FILEPATH=//p' "$gismo_build/CMakeCache.txt" | head -n1)"
        actual_cxx="$(sed -n 's/^CMAKE_CXX_COMPILER:FILEPATH=//p' "$gismo_build/CMakeCache.txt" | head -n1)"
        actual_cc="${actual_cc:-$cc_path}"
        actual_cxx="${actual_cxx:-$cxx_path}"
    fi
    mkdir -p "$(dirname -- "$manifest_path")"
    S51_MANIFEST_PATH="$manifest_path" \
    S51_STAGE="$stage" \
    S51_REPO_ROOT="$repo_root" \
    S51_REPO_SHA="$repo_sha" \
    S51_REPO_DIRTY="$repo_dirty" \
    S51_SOURCE_CLEAN=true \
    S51_GISMO_SHA="$gismo_sha" \
    S51_GISMO_TAG="$gismo_tag" \
    S51_GISMO_SOURCE="$gismo_source" \
    S51_ELASTICITY_SHA="$elasticity_sha" \
    S51_ELASTICITY_SOURCE="$elasticity_source" \
    S51_EIGEN_TREE="$eigen_tree" \
    S51_WORK_ROOT="$work_root" \
    S51_GISMO_BUILD="$gismo_build" \
    S51_INSTALL_PREFIX="$install_prefix" \
    S51_READER_BUILD="$reader_build" \
    S51_JOBS="$jobs" \
    S51_DRY_RUN="$dry_run" \
    S51_CMAKE="$cmake_bin" \
    S51_CMAKE_VERSION="$cmake_version" \
    S51_GIT_VERSION="$git_version" \
    S51_PKG_CONFIG_VERSION="$pkg_config_version" \
    S51_MAKE_VERSION="$make_version" \
    S51_CC_NAME="$cc_name" \
    S51_CC_PATH="$actual_cc" \
    S51_CC_VERSION="$cc_version" \
    S51_CXX_NAME="$cxx_name" \
    S51_CXX_PATH="$actual_cxx" \
    S51_CXX_VERSION="$cxx_version" \
    S51_ZLIB_VERSION="$zlib_version" \
    S51_UNAME="$(uname -a)" \
    S51_GENERATOR="$generator" \
    S51_CMAKE_FLAGS="$cmake_flags" \
    S51_BUILD_ENV="$build_env_key" \
    python3 - <<'PY'
import json
import os
import platform

def get(name):
    return os.environ.get("S51_" + name, "")

data = {
    "schema": "solidcraft_gismo_build_environment_v1",
    "stage": get("STAGE"),
    "solidcraft": {
        "root": get("REPO_ROOT"),
        "head": get("REPO_SHA"),
        "working_tree_dirty": get("REPO_DIRTY") == "true",
    },
    "pinned_sources_clean": get("SOURCE_CLEAN") == "true",
    "sources": {
        "gismo": {"url": "https://github.com/gismo/gismo.git", "tag": get("GISMO_TAG"), "sha": get("GISMO_SHA"), "path": get("GISMO_SOURCE"), "eigen_tree": get("EIGEN_TREE")},
        "gsElasticity": {"url": "https://github.com/gismo/gsElasticity.git", "sha": get("ELASTICITY_SHA"), "path": get("ELASTICITY_SOURCE")},
    },
    "paths": {"work_root": get("WORK_ROOT"), "gismo_build": get("GISMO_BUILD"), "install_prefix": get("INSTALL_PREFIX"), "reader_build": get("READER_BUILD")},
    "execution": {"jobs": int(get("JOBS")), "dry_run": get("DRY_RUN") == "1", "cmake_flags": get("CMAKE_FLAGS").splitlines(), "generator": get("GENERATOR")},
    "toolchain": {
        "cmake": {"command": get("CMAKE"), "version": get("CMAKE_VERSION")},
        "git": get("GIT_VERSION"),
        "make": get("MAKE_VERSION"),
        "pkg_config": get("PKG_CONFIG_VERSION"),
        "c": {"requested": get("CC_NAME"), "resolved": get("CC_PATH"), "version": get("CC_VERSION")},
        "cxx": {"requested": get("CXX_NAME"), "resolved": get("CXX_PATH"), "version": get("CXX_VERSION")},
        "zlib": get("ZLIB_VERSION"),
        "build_environment": get("BUILD_ENV"),
    },
    "host": {"uname": get("UNAME"), "platform": platform.platform(), "machine": platform.machine(), "python": platform.python_version(), "logical_cpus": os.cpu_count(), "libc": platform.libc_ver()},
}
with open(get("MANIFEST_PATH"), "w", encoding="utf-8") as output:
    json.dump(data, output, indent=2, sort_keys=True)
    output.write("\n")
PY
}

fetch_checkout "$gismo_source" "$gismo_url" "refs/tags/$gismo_tag" G+Smo
if ! is_gismo_checkout "$gismo_source"; then
    die "not a G+Smo checkout: $gismo_source"
fi
fetch_checkout "$elasticity_source" "$elasticity_url" "$elasticity_sha" gsElasticity
verify_head "$gismo_source" "$gismo_sha" G+Smo
verify_clean_tree "$gismo_source" G+Smo 1
verify_head "$elasticity_source" "$elasticity_sha" gsElasticity
verify_clean_tree "$elasticity_source" gsElasticity
ensure_gismo_tag_ref
verify_sources
write_manifest preflight

echo "Pinned sources are clean: G+Smo $gismo_sha; gsElasticity $elasticity_sha"
echo "Environment manifest: $manifest_path"
echo "G+Smo build: $gismo_build"
echo "Install prefix: $install_prefix"
echo "Reader build: $reader_build"
if ((dry_run)); then
    echo "Dry run: no configure, build, install or reader build was run."
    exit 0
fi

mkdir -p "$gismo_build" "$install_prefix" "$reader_build"
verify_sources
"$cmake_bin" -S "$gismo_source" -B "$gismo_build" \
    -G "$generator" \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_C_COMPILER="$cc_path" \
    -DCMAKE_CXX_COMPILER="$cxx_path" \
    -DGISMO_OPTIONAL=gsElasticity \
    -DGISMO_SUBMODULES_HEAD=OFF \
    -DGISMO_BUILD_EXAMPLES=OFF \
    -DGISMO_BUILD_UNITTESTS=OFF \
    -DGISMO_BUILD_LIB=ON \
    -DGISMO_WITH_OPENMP=OFF \
    -DGISMO_WITH_PARDISO=OFF
verify_sources
write_manifest gismo_configured
"$cmake_bin" --build "$gismo_build" --target gismo --parallel "$jobs"
verify_sources
"$cmake_bin" --install "$gismo_build" --prefix "$install_prefix"
verify_sources

pkg_config_paths="$install_prefix/lib/pkgconfig:$install_prefix/lib64/pkgconfig"
PKG_CONFIG_PATH="$pkg_config_paths" "$cmake_bin" \
    -S "$script_dir" \
    -B "$reader_build" \
    -G "$generator" \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_CXX_COMPILER="$cxx_path" \
    -DGS_ELASTICITY_SOURCE_DIR="$elasticity_source"
verify_sources
PKG_CONFIG_PATH="$pkg_config_paths" "$cmake_bin" --build "$reader_build" --parallel "$jobs"
verify_sources
write_manifest complete

if [[ -n "$geometry_xml" ]]; then
    "$reader_build/gismo_xml_audit" "$geometry_xml"
else
    echo "Built $reader_build/gismo_xml_audit"
    echo "Run it with: $reader_build/gismo_xml_audit /path/to/geometry.xml"
fi
echo "Environment manifest: $manifest_path"
