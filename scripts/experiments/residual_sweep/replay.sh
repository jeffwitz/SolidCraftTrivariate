#!/usr/bin/env bash
# Build the isolated diagnostic in a fresh directory, never in the CAD tree.
set -euo pipefail
root=$(git rev-parse --show-toplevel)
cd "$root"
scripts="$root/scripts/experiments/residual_sweep"
base=67a526674997ea409fa2cdbaa1c325178a72d5b8
: "${1:?supply a new persistent output directory}"
mkdir -p "$(dirname "$1")"
mkdir "$1"
out=$(realpath "$1")
mkdir "$out/tree"
git archive "$base" src Cargo.toml Cargo.lock | tar -xf - -C "$out/tree"
git show "$base:docs/results/crossed-localization/inputs.zip" >"$out/archive.zip"
unzip -p "$out/archive.zip" feature.json >"$out/cross.json"
python3 - "$out" <<'PY'
from pathlib import Path
import json
import sys
work = Path(sys.argv[1])
part = json.loads((work / 'cross.json').read_text())
assert len(part["edits"]) == 2
part["edits"].pop()
(work / 'plain.json').write_text(json.dumps(part))
PY
cd "$out/tree"
# Only for compile-time include_str! in unrelated kernel modules.
ln -s "$root/tests" tests
ln -s "$root/docs" docs
patch -p1 <"$scripts/diagnostic.patch"
cp "$scripts/probe.rs" src/probe.rs
mv src/lib.rs src/diagnose.rs
printf '\nmod probe;\nfn main(){probe::run().unwrap()}\n' >>src/diagnose.rs
printf '\n[[bin]]\nname="diagnose"\npath="src/diagnose.rs"\n' >>Cargo.toml
export CARGO_TARGET_DIR="$out/target"
CARGO_PROFILE_RELEASE_CODEGEN_UNITS=48 CARGO_PROFILE_RELEASE_OPT_LEVEL=2 \
    cargo build --offline --locked --release --bin diagnose
cd "$out"
unset INTENT GRID PROJECT RETRY
case_run() {
    local name=$1 source=$2
    shift 2
    env "$@" "$CARGO_TARGET_DIR/release/diagnose" "$source.json" >"$name.data" 2>"$name.log"
}
case_run all cross & first=$!
case_run retry cross RETRY=1 & second=$!
case_run plain plain
wait "$first"
wait "$second"
case_run retryplain plain RETRY=1
python3 "$scripts/audit.py" "$out"
