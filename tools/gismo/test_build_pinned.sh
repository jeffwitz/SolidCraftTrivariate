#!/usr/bin/env bash
set -euo pipefail

repo_root="$(git -C "$(dirname -- "${BASH_SOURCE[0]}")" rev-parse --show-toplevel)"
build_script="$repo_root/tools/gismo/build_pinned.sh"
test_root="$(mktemp -d "${TMPDIR:-/tmp}/s51-build-script-test.XXXXXX")"
keep_root="${S51_TEST_KEEP_ROOT:-0}"
trap 'if [[ "$keep_root" != 1 ]]; then rm -rf -- "$test_root"; else echo "Kept test root: $test_root"; fi' EXIT

fail() {
    echo "test_build_pinned.sh: $*" >&2
    exit 1
}

expect_rejected() {
    local name="$1" needle="$2" log="$test_root/$1.log"
    shift 2
    if "$@" >"$log" 2>&1; then
        fail "$name unexpectedly succeeded"
    fi
    if ! grep -Fq -- "$needle" "$log"; then
        cat "$log" >&2
        fail "$name failed without expected diagnostic: $needle"
    fi
}

work_root="$test_root/work"
"$build_script" --dry-run "$work_root" >"$test_root/clean.log" 2>&1
manifest="$(sed -n 's/^Environment manifest: //p' "$test_root/clean.log" | tail -n1)"
[[ -s "$manifest" ]] || fail "dry-run did not write its environment manifest"
python3 - "$manifest" <<'PY'
import json, sys
with open(sys.argv[1], encoding="utf-8") as source:
    manifest = json.load(source)
assert manifest["schema"] == "solidcraft_gismo_build_environment_v1"
assert manifest["sources"]["gismo"]["sha"] == "0cf223f37f1ccb367dd7253937cee01c22ef881e"
assert manifest["sources"]["gsElasticity"]["sha"] == "48967e96d7c38ec84df62f6cedae275c11a75570"
assert manifest["execution"]["dry_run"] is True
assert manifest["toolchain"]["cxx"]["resolved"]
PY
[[ ! -e "$work_root/builds" ]] || fail "dry-run created a build directory"
[[ ! -e "$work_root/installs" ]] || fail "dry-run created an install directory"
[[ ! -e "$work_root/reader-builds" ]] || fail "dry-run created a reader cache"

gismo_source="$work_root/gismo"
elasticity_source="$gismo_source/optional/gsElasticity"

touch "$gismo_source/.s51-untracked-test"
expect_rejected gismo_untracked "Untracked source path in G+Smo" "$build_script" --dry-run "$work_root"
rm -- "$gismo_source/.s51-untracked-test"

printf '\nS51 tracked-state probe\n' >>"$gismo_source/README.md"
expect_rejected gismo_tracked "Tracked source changes in G+Smo" "$build_script" --dry-run "$work_root"
git -C "$gismo_source" checkout -- README.md

exclude_file="$gismo_source/.git/info/exclude"
exclude_backup="$test_root/gismo-exclude.backup"
cp -- "$exclude_file" "$exclude_backup"
printf '\n.s51-ignored-test\n' >>"$exclude_file"
touch "$gismo_source/.s51-ignored-test"
expect_rejected gismo_ignored "Ignored generated/untracked paths in G+Smo" "$build_script" --dry-run "$work_root"
rm -- "$gismo_source/.s51-ignored-test"
cp -- "$exclude_backup" "$exclude_file"

touch "$elasticity_source/.s51-untracked-test"
expect_rejected elasticity_untracked "Untracked source path in gsElasticity" "$build_script" --dry-run "$work_root"
rm -- "$elasticity_source/.s51-untracked-test"

printf '\nS51 tracked-state probe\n' >>"$elasticity_source/README.md"
expect_rejected elasticity_tracked "Tracked source changes in gsElasticity" "$build_script" --dry-run "$work_root"
git -C "$elasticity_source" checkout -- README.md

"$build_script" --dry-run "$work_root" >"$test_root/final-clean.log" 2>&1
echo "Pinned build script dry-run checks passed."
